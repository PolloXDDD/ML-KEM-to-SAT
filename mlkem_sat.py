"""
FIPS 203 (ML-KEM) -> SAT (DIMACS CNF) para recuperacion de llave o mensaje
usando unicamente informacion publica (ek y opcionalmente ct).

Analogia con SHA-3 preimage:
  - SHA-3:  CNF(x) = True  sii  SHA3(x) == digest_publico
  - Llave:  CNF(s, e) = True sii  A*s + e == t (mod q, X^n+1),  s,e in [-eta1, eta1]
            donde A y t se derivan SOLO de la llave publica ek = (t_hat, rho).
  - Mensaje: CNF(m, y, e1, e2) = True sii
            Compress_du(A^T*y + e1) == c1  y  Compress_dv(t*y + e2 + 1665*m) == c2
            con y in [-eta1, eta1], e1,e2 in [-eta2, eta2], m in {0,1}^n.
            Resuelto m, el secreto compartido ML-KEM es K = SHA3-512(m || H(ek))[:32].

Uso rapido:
  python mlkem_sat.py demo --mode keygen
  python mlkem_sat.py demo --mode decap
  python mlkem_sat.py keygen --ek ek.hex --out mlkem512_key.cnf --map mlkem512_key.map.json
  kissat mlkem512_key.cnf > model.txt
  python mlkem_sat.py decode --map mlkem512_key.map.json --model model.txt
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from dataclasses import asdict
from typing import Sequence

from cnf_builder import CNFBuilder, Lit
from fips203 import (
    G,
    MLKEM,
    PARAM_SETS,
    Q,
    Params,
    byte_decode,
    byte_encode,
    compress_bucket_intervals,
    decompress,
)


# ---------------------------------------------------------------------------
# Variables secretas pequenas en binario desplazado (offset binary)
# ---------------------------------------------------------------------------

class CenteredVars:
    """Vector de N coeficientes enteros x in [-eta, eta] codificados como u = x + eta.

    u usa w = (2*eta).bit_length() bits sin signo, con restriccion exacta u <= 2*eta.
    Representacion unica por valor (evita las simetrias de la forma CBD a - b).
    """

    def __init__(self, cnf: CNFBuilder, count: int, eta: int, name: str):
        if eta < 1:
            raise ValueError("eta debe ser >= 1")
        self.name = name
        self.count = count
        self.eta = eta
        self.width = (2 * eta).bit_length()
        self.bits: list[list[int]] = [cnf.new_vars(self.width) for _ in range(count)]
        for b in self.bits:
            if eta == 3 and self.width == 3:
                cnf.add_clause(-b[2], -b[1], -b[0])       # prohibe u = 7
            elif eta == 2 and self.width == 3:
                cnf.add_clause(-b[2], -b[1])              # prohibe u in {5, 6, 7}
                cnf.add_clause(-b[2], -b[0])
            elif (1 << self.width) - 1 != 2 * eta:
                cnf.add_unit(cnf.at_most_const(b, 2 * eta))

    def add_scaled(self, terms: list[tuple[Lit, int]], idx: int, coeff: int, q: int = Q) -> int:
        """Agrega coeff * x_idx (mod q) a terms; devuelve el offset constante para RHS."""
        c = coeff % q
        if c == 0:
            return 0
        for r, bit in enumerate(self.bits[idx]):
            w = (c << r) % q
            if w:
                terms.append((bit, w))
        return (c * self.eta) % q

    def decode(self, model_set: set[int]) -> list[int]:
        out = []
        for b in self.bits:
            u = sum((1 << r) for r, v in enumerate(b) if v in model_set)
            out.append(u - self.eta)
        return out


def add_negacyclic_row_terms(
    f_const: Sequence[int],
    g_vars: CenteredVars,
    g_base: int,
    out_idx: int,
    terms: list[tuple[Lit, int]],
    q: int = Q,
) -> int:
    """Agrega a `terms` la forma lineal del coeficiente `out_idx` de f_const * g (mod X^n + 1).

    Devuelve el offset constante sum(c_m * eta) mod q proveniente de x = u - eta.
    """
    n = len(f_const)
    off = 0
    for m in range(n):
        if m <= out_idx:
            j = out_idx - m
            c = f_const[m] % q
        else:
            j = out_idx + n - m
            c = (-f_const[m]) % q
        off = (off + g_vars.add_scaled(terms, g_base + j, c, q)) % q
    return off


def add_unsigned_bitvec_scaled(
    terms: list[tuple[Lit, int]], bits: Sequence[Lit], coeff: int, q: int = Q
) -> None:
    """Agrega coeff * valor(bits) mod q para un residuo sin signo ya en [0, q-1]."""
    c = coeff % q
    if c == 0:
        return
    for r, bit in enumerate(bits):
        w = (c << r) % q
        if w:
            terms.append((bit, w))


def encode_ntt_poly(
    cnf: CNFBuilder, ring, x_vars: CenteredVars, base: int
) -> list[list[Lit]]:
    """Devuelve los bit-vectores de NTT(x) en T_q usando ecuaciones mod q."""
    n, q = ring.n, ring.q
    half = ring.half
    # Precomputar potencias gamma_i^m mod q
    powers = []
    for gamma in ring.gammas:
        row = []
        g = 1
        for _ in range(half):
            row.append(g)
            g = (g * gamma) % q
        powers.append(row)

    out_bits: list[list[Lit]] = []
    for p in range(n):
        i = p // 2
        parity = p % 2
        terms: list[tuple[Lit, int]] = []
        off = 0
        for m in range(half):
            off = (off + x_vars.add_scaled(terms, base + 2 * m + parity, powers[i][m], q)) % q
        r_bits = cnf.constrain_mod_interval(terms, q, [(0, q - 1)], extra_rhs=[(True, off)])
        out_bits.append(r_bits)
    return out_bits


def intt_basis(ring) -> list[list[int]]:
    cached = getattr(ring, "_intt_basis_cache", None)
    if cached is not None:
        return cached
    n = ring.n
    basis = []
    for p in range(n):
        e = [0] * n
        e[p] = 1
        basis.append(ring.intt(e))
    ring._intt_basis_cache = basis
    return basis


def intt_mul_const_matrix(ring, a_hat: Sequence[int]) -> list[list[int]]:
    """Matriz M (n x n) mod q tal que intt(a_hat (*) x_hat)[r] = sum_p M[r][p] * x_hat[p]."""
    n, q = ring.n, ring.q
    B = intt_basis(ring)
    M = [[0] * n for _ in range(n)]
    for i, gamma in enumerate(ring.gammas):
        a0, a1 = a_hat[2 * i] % q, a_hat[2 * i + 1] % q
        ga1 = (gamma * a1) % q
        b0, b1 = B[2 * i], B[2 * i + 1]
        for r in range(n):
            M[r][2 * i] = (a0 * b0[r] + a1 * b1[r]) % q
            M[r][2 * i + 1] = (ga1 * b0[r] + a0 * b1[r]) % q
    return M


# ---------------------------------------------------------------------------
# Parsing de entradas publicas FIPS 203
# ---------------------------------------------------------------------------

def parse_public_inputs(kem: MLKEM, ek: bytes):
    p, R = kem.p, kem.ring
    if len(ek) != p.ek_len:
        raise ValueError(f"Longitud de ek invalida: {len(ek)} != {p.ek_len} para {p.name}")
    t_hat = [byte_decode(ek[i * p.poly12_bytes:(i + 1) * p.poly12_bytes], 12, p.n)
             for i in range(p.k)]
    if any(x >= Q for poly in t_hat for x in poly):
        raise ValueError("ek contiene coeficientes >= q (falla modulus check de FIPS 203)")
    rho = ek[p.poly12_bytes * p.k:p.poly12_bytes * p.k + 32]
    A_hat = kem.expand_a(rho)
    # Pasamos al dominio de coeficientes: t = A * s + e en Z_q[X]/(X^n + 1)
    t = [R.intt(ti) for ti in t_hat]
    A = [[R.intt(A_hat[i][j]) for j in range(p.k)] for i in range(p.k)]
    return rho, t_hat, t, A_hat, A


def parse_ciphertext(kem: MLKEM, ct: bytes) -> tuple[list[list[int]], list[int]]:
    p = kem.p
    if len(ct) != p.ct_len:
        raise ValueError(f"Longitud de ct invalida: {len(ct)} != {p.ct_len}")
    u_bytes = p.n * p.du // 8
    c1 = [byte_decode(ct[i * u_bytes:(i + 1) * u_bytes], p.du, p.n) for i in range(p.k)]
    c2 = byte_decode(ct[p.k * u_bytes:], p.dv, p.n)
    return c1, c2


# ---------------------------------------------------------------------------
# Codificadores -> CNF + mapa de variables
# ---------------------------------------------------------------------------

def encode_key_recovery(
    kem: MLKEM,
    ek: bytes,
    cnf_path: str | None,
    map_path: str | None = None,
    domain: str = "auto",
    stats_only: bool = False,
    progress: bool = True,
) -> dict:
    p, R = kem.p, kem.ring
    if domain == "auto":
        domain = "coeff"
    rho, t_hat, t, A_hat, A = parse_public_inputs(kem, ek)
    cnf = CNFBuilder(
        cnf_path,
        comments=[
            f"FIPS 203 / ML-KEM private-key recovery (Module-LWE) - {p.name}",
            f"params n={p.n} k={p.k} eta1={p.eta1} q={Q} domain={domain}",
            f"ek_sha256={__import__('hashlib').sha256(ek).hexdigest()}",
            "Primary vars: s (k*n coeffs) and e (k*n coeffs), offset-binary u = x + eta1",
        ],
        stats_only=stats_only,
    )

    s_vars = CenteredVars(cnf, p.k * p.n, p.eta1, "s")
    e_vars = CenteredVars(cnf, p.k * p.n, p.eta1, "e")

    t0 = time.time()
    if domain == "coeff":
        for i in range(p.k):
            for coeff_idx in range(p.n):
                terms: list[tuple[Lit, int]] = []
                off = 0
                for j in range(p.k):
                    off = (off + add_negacyclic_row_terms(A[i][j], s_vars, j * p.n, coeff_idx, terms)) % Q
                off = (off + e_vars.add_scaled(terms, i * p.n + coeff_idx, 1, Q)) % Q
                target = (t[i][coeff_idx] + off) % Q
                cnf.constrain_mod_interval(terms, Q, [(target, target)])
            if progress:
                print(f"  [keygen/coeff] fila {i + 1}/{p.k} codificada "
                      f"(vars={cnf.nvars:,}, clausulas={cnf.nclauses:,}, {time.time() - t0:.1f}s)",
                      file=sys.stderr, flush=True)
    elif domain == "ntt":
        s_hat_bits = []
        e_hat_bits = []
        for j in range(p.k):
            s_hat_bits.append(encode_ntt_poly(cnf, R, s_vars, j * p.n))
            e_hat_bits.append(encode_ntt_poly(cnf, R, e_vars, j * p.n))
            if progress:
                print(f"  [keygen/ntt] NTT(s[{j}]), NTT(e[{j}]) listos "
                      f"(vars={cnf.nvars:,}, clausulas={cnf.nclauses:,}, {time.time() - t0:.1f}s)",
                      file=sys.stderr, flush=True)
        for i in range(p.k):
            for pair, gamma in enumerate(R.gammas):
                even_terms: list[tuple[Lit, int]] = []
                odd_terms: list[tuple[Lit, int]] = []
                for j in range(p.k):
                    a0 = A_hat[i][j][2 * pair]
                    a1 = A_hat[i][j][2 * pair + 1]
                    s0 = s_hat_bits[j][2 * pair]
                    s1 = s_hat_bits[j][2 * pair + 1]
                    add_unsigned_bitvec_scaled(even_terms, s0, a0)
                    add_unsigned_bitvec_scaled(even_terms, s1, gamma * a1)
                    add_unsigned_bitvec_scaled(odd_terms, s0, a1)
                    add_unsigned_bitvec_scaled(odd_terms, s1, a0)
                add_unsigned_bitvec_scaled(even_terms, e_hat_bits[i][2 * pair], 1)
                add_unsigned_bitvec_scaled(odd_terms, e_hat_bits[i][2 * pair + 1], 1)
                t0_pub = t_hat[i][2 * pair]
                t1_pub = t_hat[i][2 * pair + 1]
                cnf.constrain_mod_interval(even_terms, Q, [(t0_pub, t0_pub)])
                cnf.constrain_mod_interval(odd_terms, Q, [(t1_pub, t1_pub)])
            if progress:
                print(f"  [keygen/ntt] producto t_hat[{i + 1}/{p.k}] codificado "
                      f"(vars={cnf.nvars:,}, clausulas={cnf.nclauses:,}, {time.time() - t0:.1f}s)",
                      file=sys.stderr, flush=True)
    else:
        raise ValueError(f"Dominio desconocido: {domain}")

    nvars, nclauses = cnf.finish()
    meta = {
        "mode": "keygen",
        "domain": domain,
        "params": asdict(p),
        "q": Q,
        "nvars": nvars,
        "nclauses": nclauses,
        "ek_hex": ek.hex(),
        "vars": {
            "s": {"eta": p.eta1, "shape": [p.k, p.n], "bits": s_vars.bits},
            "e": {"eta": p.eta1, "shape": [p.k, p.n], "bits": e_vars.bits},
        },
    }
    if cnf.clauses is not None:
        meta["_clauses"] = cnf.clauses
    if map_path:
        with open(map_path, "w") as f:
            json.dump(meta, f)
    return meta


def encode_plaintext_recovery(
    kem: MLKEM,
    ek: bytes,
    ct: bytes,
    cnf_path: str | None,
    map_path: str | None = None,
    domain: str = "auto",
    stats_only: bool = False,
    progress: bool = True,
) -> dict:
    p, R = kem.p, kem.ring
    if domain == "auto":
        domain = "coeff"
    rho, t_hat, t, A_hat, A = parse_public_inputs(kem, ek)
    c1, c2 = parse_ciphertext(kem, ct)

    cnf = CNFBuilder(
        cnf_path,
        comments=[
            f"FIPS 203 / ML-KEM plaintext & shared-secret recovery - {p.name}",
            f"params n={p.n} k={p.k} eta1={p.eta1} eta2={p.eta2} du={p.du} dv={p.dv} q={Q} domain={domain}",
            f"ek_sha256={__import__('hashlib').sha256(ek).hexdigest()}",
            f"ct_sha256={__import__('hashlib').sha256(ct).hexdigest()}",
            "Primary vars: m (n bits), y (k*n, eta1), e1 (k*n, eta2), e2 (n, eta2)",
        ],
        stats_only=stats_only,
    )

    m_bits = cnf.new_vars(p.n)
    y_vars = CenteredVars(cnf, p.k * p.n, p.eta1, "y")
    e1_vars = CenteredVars(cnf, p.k * p.n, p.eta2, "e1")
    e2_vars = CenteredVars(cnf, p.n, p.eta2, "e2")

    # Pre-calcular los intervalos exactos de preimagen de Compress_d
    buckets_u = [compress_bucket_intervals(v, p.du, Q) for v in range(1 << p.du)]
    buckets_v = [compress_bucket_intervals(v, p.dv, Q) for v in range(1 << p.dv)]

    t0 = time.time()
    mu_scale = decompress(1, 1, Q)  # 1665 para q = 3329

    if domain == "coeff":
        # u = NTT^-1(A^T * y_hat) + e1  -->  en coeficientes: A^T * y + e1 (mod X^n + 1)
        for i in range(p.k):
            for coeff_idx in range(p.n):
                terms: list[tuple[Lit, int]] = []
                off = 0
                for j in range(p.k):
                    off = (off + add_negacyclic_row_terms(A[j][i], y_vars, j * p.n, coeff_idx, terms)) % Q
                off = (off + e1_vars.add_scaled(terms, i * p.n + coeff_idx, 1, Q)) % Q
                cnf.constrain_mod_interval(
                    terms, Q, buckets_u[c1[i][coeff_idx]], extra_rhs=[(True, off)]
                )
            if progress:
                print(f"  [decap/coeff] bloque u[{i + 1}/{p.k}] codificado "
                      f"(vars={cnf.nvars:,}, clausulas={cnf.nclauses:,}, {time.time() - t0:.1f}s)",
                      file=sys.stderr, flush=True)

        for coeff_idx in range(p.n):
            terms = [(m_bits[coeff_idx], mu_scale)]
            off = 0
            for j in range(p.k):
                off = (off + add_negacyclic_row_terms(t[j], y_vars, j * p.n, coeff_idx, terms)) % Q
            off = (off + e2_vars.add_scaled(terms, coeff_idx, 1, Q)) % Q
            cnf.constrain_mod_interval(
                terms, Q, buckets_v[c2[coeff_idx]], extra_rhs=[(True, off)]
            )
    elif domain == "ntt":
        y_hat_bits = []
        for j in range(p.k):
            y_hat_bits.append(encode_ntt_poly(cnf, R, y_vars, j * p.n))
        Mu = [[intt_mul_const_matrix(R, A_hat[j][i]) for j in range(p.k)] for i in range(p.k)]
        Mv = [intt_mul_const_matrix(R, t_hat[j]) for j in range(p.k)]

        for i in range(p.k):
            for coeff_idx in range(p.n):
                terms = []
                for j in range(p.k):
                    row = Mu[i][j][coeff_idx]
                    for slot in range(p.n):
                        add_unsigned_bitvec_scaled(terms, y_hat_bits[j][slot], row[slot])
                off = e1_vars.add_scaled(terms, i * p.n + coeff_idx, 1, Q)
                cnf.constrain_mod_interval(
                    terms, Q, buckets_u[c1[i][coeff_idx]], extra_rhs=[(True, off)]
                )
            if progress:
                print(f"  [decap/ntt] bloque u[{i + 1}/{p.k}] codificado "
                      f"(vars={cnf.nvars:,}, clausulas={cnf.nclauses:,}, {time.time() - t0:.1f}s)",
                      file=sys.stderr, flush=True)

        for coeff_idx in range(p.n):
            terms = [(m_bits[coeff_idx], mu_scale)]
            for j in range(p.k):
                row = Mv[j][coeff_idx]
                for slot in range(p.n):
                    add_unsigned_bitvec_scaled(terms, y_hat_bits[j][slot], row[slot])
            off = e2_vars.add_scaled(terms, coeff_idx, 1, Q)
            cnf.constrain_mod_interval(
                terms, Q, buckets_v[c2[coeff_idx]], extra_rhs=[(True, off)]
            )
    else:
        raise ValueError(f"Dominio desconocido: {domain}")

    if progress:
        print(f"  [decap/{domain}] bloque v codificado "
              f"(vars={cnf.nvars:,}, clausulas={cnf.nclauses:,}, {time.time() - t0:.1f}s)",
              file=sys.stderr, flush=True)

    nvars, nclauses = cnf.finish()
    meta = {
        "mode": "decap",
        "domain": domain,
        "params": asdict(p),
        "q": Q,
        "nvars": nvars,
        "nclauses": nclauses,
        "ek_hex": ek.hex(),
        "ct_hex": ct.hex(),
        "vars": {
            "m": {"bits": m_bits},
            "y": {"eta": p.eta1, "shape": [p.k, p.n], "bits": y_vars.bits},
            "e1": {"eta": p.eta2, "shape": [p.k, p.n], "bits": e1_vars.bits},
            "e2": {"eta": p.eta2, "shape": [p.n], "bits": e2_vars.bits},
        },
    }
    if cnf.clauses is not None:
        meta["_clauses"] = cnf.clauses
    if map_path:
        with open(map_path, "w") as f:
            json.dump(meta, f)
    return meta


# ---------------------------------------------------------------------------
# Decodificador de modelos SAT + verificacion publica
# ---------------------------------------------------------------------------

def _decode_centered(bits: list[list[int]], eta: int, model_set: set[int]) -> list[int]:
    out = []
    for b in bits:
        u = sum((1 << r) for r, v in enumerate(b) if v in model_set)
        x = u - eta
        if not -eta <= x <= eta:
            raise ValueError(f"Coeficiente fuera de rango en el modelo: {x}")
        out.append(x)
    return out


def decode_and_verify(meta: dict, model_lits: Sequence[int]) -> dict:
    if not model_lits:
        raise ValueError("Modelo vacio (¿el solver devolvio UNSAT o no encontro solucion?)")
    model_set = {l for l in model_lits if l > 0}
    p = Params(**meta["params"])
    kem = MLKEM(p)
    R = kem.ring
    ek = bytes.fromhex(meta["ek_hex"])
    _, _, t_pub, _, A = parse_public_inputs(kem, ek)

    def modq(poly: list[int]) -> list[int]:
        return [x % Q for x in poly]

    if meta["mode"] == "keygen":
        v = meta["vars"]
        s_flat = _decode_centered(v["s"]["bits"], v["s"]["eta"], model_set)
        e_flat = _decode_centered(v["e"]["bits"], v["e"]["eta"], model_set)
        s = [s_flat[i * p.n:(i + 1) * p.n] for i in range(p.k)]
        e = [e_flat[i * p.n:(i + 1) * p.n] for i in range(p.k)]

        # Verificacion matematica independiente: A*s + e == t en R_q
        for i in range(p.k):
            acc = [0] * p.n
            for j in range(p.k):
                prod = R.mul_schoolbook(A[i][j], s[j])
                acc = [(a + b) % Q for a, b in zip(acc, prod)]
            acc = [(a + b) % Q for a, b in zip(acc, e[i])]
            if acc != t_pub[i]:
                raise ValueError(f"El modelo NO satisface A*s + e = t en la fila {i}")

        dk_pke = b"".join(byte_encode(R.ntt(si), 12) for si in s)
        # dk completo de ML-KEM con z = 0*32 (z es independiente de ek y solo afecta rechazo implicito)
        from fips203 import H
        dk_usable = dk_pke + ek + H(ek) + bytes(32)
        return {
            "verified": True,
            "mode": "keygen",
            "dk_pke_hex": dk_pke.hex(),
            "dk_with_zero_z_hex": dk_usable.hex(),
            "s_first8": s[0][:8],
            "e_first8": e[0][:8],
        }

    if meta["mode"] == "decap":
        v = meta["vars"]
        m_bytes = byte_encode([1 if b in model_set else 0 for b in v["m"]["bits"]], 1)
        y_flat = _decode_centered(v["y"]["bits"], v["y"]["eta"], model_set)
        e1_flat = _decode_centered(v["e1"]["bits"], v["e1"]["eta"], model_set)
        e2_flat = _decode_centered(v["e2"]["bits"], v["e2"]["eta"], model_set)
        y = [y_flat[i * p.n:(i + 1) * p.n] for i in range(p.k)]
        e1 = [e1_flat[i * p.n:(i + 1) * p.n] for i in range(p.k)]

        # Verificar re-encriptando algebraicamente con (m, y, e1, e2) contra ct publico
        from fips203 import compress
        ct = bytes.fromhex(meta["ct_hex"])
        c1 = b""
        for i in range(p.k):
            acc = [0] * p.n
            for j in range(p.k):
                prod = R.mul_schoolbook(A[j][i], y[j])
                acc = [(a + b) % Q for a, b in zip(acc, prod)]
            ui = [(a + b) % Q for a, b in zip(acc, e1[i])]
            c1 += byte_encode([compress(x, p.du, Q) for x in ui], p.du)

        mu = [decompress(b, 1, Q) for b in byte_decode(m_bytes, 1, p.n)]
        acc = [0] * p.n
        for j in range(p.k):
            prod = R.mul_schoolbook(t_pub[j], y[j])
            acc = [(a + b) % Q for a, b in zip(acc, prod)]
        vv = [(a + b + c) % Q for a, b, c in zip(acc, e2_flat, mu)]
        c2 = byte_encode([compress(x, p.dv, Q) for x in vv], p.dv)
        if c1 + c2 != ct:
            raise ValueError("El modelo NO reproduce el ciphertext publico ct")

        K, r = G(m_bytes + __import__("hashlib").sha3_256(ek).digest())
        # Comprobar ademas que (y, e1, e2) coinciden con el PRF real de FIPS 203
        ct_fips = kem.kpke_encrypt(ek, m_bytes, r)
        return {
            "verified": True,
            "mode": "decap",
            "m_hex": m_bytes.hex(),
            "shared_secret_hex": K.hex(),
            "kpke_encrypt_matches_ct": ct_fips == ct,
            "y_first8": y[0][:8],
        }

    raise ValueError(f"Modo desconocido: {meta['mode']}")


def parse_model_file(text: str) -> list[int]:
    """Acepta salida de Kissat/CaDiCaL ('s SATISFIABLE', 'v ... 0') y MiniSat ('SAT', ints)."""
    lits: list[int] = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("c"):
            continue
        if line.startswith("s ") or line in ("SAT", "UNSAT"):
            if "UNSAT" in line:
                return []
            continue
        if line.startswith("v "):
            line = line[2:]
        elif line.startswith("v"):
            line = line[1:]
        for tok in line.split():
            try:
                val = int(tok)
            except ValueError:
                continue
            if val != 0:
                lits.append(val)
    return lits


# ---------------------------------------------------------------------------
# Flujo demo end-to-end (genera .cnf en disco, lo resuelve leyendo el archivo,
# decodifica el modelo, verifica y comprueba unicidad con clausula de bloqueo)
# ---------------------------------------------------------------------------

def run_demo(args: argparse.Namespace) -> None:
    if args.toy:
        p = Params(
            name=f"Toy-MLKEM(n={args.n},k={args.k})",
            n=args.n, k=args.k, eta1=args.eta1, eta2=args.eta2, du=args.du, dv=args.dv,
        )
    else:
        p = PARAM_SETS[args.param]
    if not args.stats_only and p.n >= 64 and not args.i_know_its_huge:
        raise SystemExit(
            f"{p.name} genera un DIMACS de ~0.7 a >6 GiB y NO es resoluble en la practica.\n"
            "Usa --stats-only para contar vars/clausulas sin escribir, --toy para una instancia\n"
            "resoluble, o --i-know-its-huge con --out-dir fuera del workspace (ej. /var/tmp)."
        )
    kem = MLKEM(p)
    seed = args.seed
    import random
    rng = random.Random(seed)
    d, z = rng.randbytes(32), rng.randbytes(32)
    ek, dk = kem.keygen_internal(d, z)

    os.makedirs(args.out_dir, exist_ok=True)
    prefix = os.path.join(args.out_dir, f"{args.mode}_{p.name.replace('(', '_').replace(')', '').replace('=', '').replace(',', '_')}")
    cnf_path = prefix + ".cnf"
    map_path = prefix + ".map.json"
    model_path = prefix + ".model.txt"

    print(f"=== Instancia {p.name} | modo={args.mode} | seed={seed} ===")
    ct = None
    m_true = None
    K_true = None
    if args.mode == "decap":
        m_true = rng.randbytes(p.n // 8) if p.n >= 8 else bytes([rng.getrandbits(p.n)])
        K_true, ct = kem.encaps_internal(ek, m_true)

    with open(prefix + ".public.json", "w") as f:
        pub = {"params": asdict(p), "ek_hex": ek.hex()}
        if ct is not None:
            pub["ct_hex"] = ct.hex()
        if args.reveal_secrets:
            pub["_debug_dk_hex"] = dk.hex()
            if m_true is not None:
                pub["_debug_m_hex"] = m_true.hex()
                pub["_debug_K_hex"] = K_true.hex()
        json.dump(pub, f, indent=2)

    t0 = time.time()
    out_cnf = None if args.stats_only else cnf_path
    if args.mode == "keygen":
        meta = encode_key_recovery(kem, ek, out_cnf, map_path, domain=args.domain,
                                   stats_only=args.stats_only, progress=True)
    else:
        assert ct is not None
        meta = encode_plaintext_recovery(kem, ek, ct, out_cnf, map_path, domain=args.domain,
                                         stats_only=args.stats_only, progress=True)
    gen_s = time.time() - t0
    if args.stats_only:
        print(f"[STATS] {meta['nvars']:,} vars, {meta['nclauses']:,} clausulas ({gen_s:.2f}s)")
        return
    size_mb = os.path.getsize(cnf_path) / (1024 * 1024)
    print(f"[CNF] {cnf_path}: {meta['nvars']:,} vars, {meta['nclauses']:,} clausulas, "
          f"{size_mb:.2f} MiB (generado en {gen_s:.2f}s)")

    # Resolver leyendo el archivo .cnf real desde disco
    t1 = time.time()
    solver_bin = args.solver
    if solver_bin and not shutil.which(solver_bin):
        local_bin = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bin", os.path.basename(solver_bin))
        if os.path.isfile(local_bin) and os.access(local_bin, os.X_OK):
            solver_bin = local_bin
    if solver_bin and (shutil.which(solver_bin) or os.path.isfile(solver_bin)):
        print(f"[SAT] Ejecutando solver externo: {solver_bin} {cnf_path}")
        cmd_solver = ([solver_bin, "-q", cnf_path] if "kissat" in os.path.basename(solver_bin)
                      else [solver_bin, cnf_path])
        try:
            with open(model_path, "w") as out:
                proc = subprocess.run(cmd_solver, stdout=out, stderr=subprocess.DEVNULL,
                                      timeout=args.timeout)
        except subprocess.TimeoutExpired:
            print(f"[TIMEOUT] {solver_bin} supero --timeout={args.timeout}s")
            return
        if proc.returncode not in (10, 20):
            raise RuntimeError(f"Solver termino con codigo inesperado {proc.returncode}")
        model_lits = parse_model_file(open(model_path).read())
    else:
        from pysat.formula import CNF as PySATCNF
        from pysat.solvers import Solver
        sname = args.pysat_solver
        print(f"[SAT] Resolviendo {cnf_path} con python-sat ({sname})...")
        formula = PySATCNF(from_file=cnf_path)
        with Solver(name=sname, bootstrap_with=formula.clauses) as solver:
            sat = solver.solve()
            model_lits = (solver.get_model() or []) if sat else []
        with open(model_path, "w") as out:
            out.write("s SATISFIABLE\n" if sat else "s UNSATISFIABLE\n")
            if sat:
                for i in range(0, len(model_lits), 20):
                    out.write("v " + " ".join(map(str, model_lits[i:i + 20])) + " 0\n")
    solve_s = time.time() - t1

    if not model_lits:
        print(f"[UNSAT] Sin solucion en {solve_s:.2f}s (¿timeout o instancia invalida?)")
        return

    res = decode_and_verify(meta, model_lits)
    print(f"[SAT] Solucion verificada en {solve_s:.3f}s:")
    if args.mode == "keygen":
        print(f"  dk_PKE recuperado : {res['dk_pke_hex'][:64]}...")
        true_dk_pke = dk[:p.dk_pke_len].hex()
        print(f"  ¿Coincide con dk_PKE original? {res['dk_pke_hex'] == true_dk_pke}")
    else:
        print(f"  m recuperado      : {res['m_hex']}")
        print(f"  K (secreto comp.) : {res['shared_secret_hex']}")
        print(f"  ¿m == m original? {res['m_hex'] == m_true.hex()} | "
              f"¿K == K original? {res['shared_secret_hex'] == K_true.hex()} | "
              f"¿K-PKE.Encrypt(ek, m, G(m||H(ek))[1]) == ct? {res['kpke_encrypt_matches_ct']}")

    # Prueba de unicidad sobre las variables primarias
    if args.check_unique:
        _check_uniqueness(cnf_path, meta, model_lits, args.pysat_solver)


def _primary_var_ids(meta: dict) -> list[int]:
    ids: list[int] = []
    for entry in meta["vars"].values():
        b = entry["bits"]
        if b and isinstance(b[0], int):
            ids.extend(b)
        else:
            for row in b:
                ids.extend(row)
    return ids


def _check_uniqueness(cnf_path: str, meta: dict, model_lits: Sequence[int], solver_name: str) -> None:
    from pysat.formula import CNF as PySATCNF
    from pysat.solvers import Solver
    asg = {abs(l): l > 0 for l in model_lits}
    target_name = "s" if meta["mode"] == "keygen" else "m"
    b = meta["vars"][target_name]["bits"]
    target_vars = list(b) if (b and isinstance(b[0], int)) else [v for row in b for v in row]
    block_target = [-(v if asg[v] else -v) for v in target_vars]

    t2 = time.time()
    formula = PySATCNF(from_file=cnf_path)
    with Solver(name=solver_name, bootstrap_with=formula.clauses) as solver:
        solver.add_clause(block_target)
        second_target = solver.solve()
    dt = time.time() - t2
    label = "llave s" if target_name == "s" else "mensaje m"
    print(f"[UNICIDAD] ¿Existe otro valor de {label} compatible con los datos publicos? "
          f"{'SI' if second_target else 'NO (UNSAT -> secreto unico)'} ({dt:.3f}s)")

    if not second_target and target_name == "m":
        prim = _primary_var_ids(meta)
        block_all = [-(v if asg[v] else -v) for v in prim]
        t3 = time.time()
        with Solver(name=solver_name, bootstrap_with=formula.clauses) as solver:
            solver.add_clause(block_all)
            second_all = solver.solve()
        print(f"[UNICIDAD] ¿Es unica ademas toda la tupla (m, y, e1, e2)? "
              f"{'NO (varios randomness validos)' if second_all else 'SI (UNSAT)'} ({time.time() - t3:.3f}s)")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _load_kem_from_meta_or_args(args: argparse.Namespace) -> MLKEM:
    if getattr(args, "toy", False):
        return MLKEM(Params(f"Toy-MLKEM(n={args.n},k={args.k})", args.n, args.k,
                            args.eta1, args.eta2, args.du, args.dv))
    return MLKEM(PARAM_SETS[args.param])


def _read_hex(path_or_hex: str, kind: str = "ek") -> bytes:
    if os.path.isfile(path_or_hex):
        txt = open(path_or_hex).read().strip()
        if txt.startswith("{"):
            obj = json.loads(txt)
            keys = ("ek_hex", "ek") if kind == "ek" else ("ct_hex", "ct", "c")
            for key in keys:
                if key in obj:
                    return bytes.fromhex(obj[key])
            raise ValueError(f"JSON sin campo {'/'.join(keys)}")
        return bytes.fromhex(txt)
    return bytes.fromhex(path_or_hex)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def add_params(sp: argparse.ArgumentParser) -> None:
        sp.add_argument("--param", default="ML-KEM-512", choices=list(PARAM_SETS))
        sp.add_argument("--toy", action="store_true", help="Usar parametros reducidos con q=3329")
        sp.add_argument("--n", type=int, default=8)
        sp.add_argument("--k", type=int, default=1)
        sp.add_argument("--eta1", type=int, default=2)
        sp.add_argument("--eta2", type=int, default=2)
        sp.add_argument("--du", type=int, default=10)
        sp.add_argument("--dv", type=int, default=4)
        sp.add_argument("--domain", choices=["auto", "coeff", "ntt"], default="auto",
                        help="Dominio algebraico del bit-blasting (auto = coeff: menos branching auxiliar)")
        sp.add_argument("--stats-only", action="store_true",
                        help="Solo contar variables/clausulas exactas sin escribir el cuerpo DIMACS")

    sp_kg = sub.add_parser("keygen", help="Generar CNF de recuperacion de llave privada desde ek")
    add_params(sp_kg)
    sp_kg.add_argument("--ek", help="Archivo .hex/.json o hex de la llave publica (por defecto genera una)")
    sp_kg.add_argument("--out", default="keygen.cnf")
    sp_kg.add_argument("--map", default="keygen.map.json")

    sp_dec = sub.add_parser("decap", help="Generar CNF de recuperacion de mensaje/secreto desde ek y ct")
    add_params(sp_dec)
    sp_dec.add_argument("--ek", help="Archivo .hex/.json o hex de la llave publica (por defecto genera una)")
    sp_dec.add_argument("--ct", help="Archivo .hex/.json o hex del ciphertext (por defecto genera uno)")
    sp_dec.add_argument("--out", default="decap.cnf")
    sp_dec.add_argument("--map", default="decap.map.json")

    sp_de = sub.add_parser("decode", help="Decodificar modelo de un solver SAT y verificar contra datos publicos")
    sp_de.add_argument("--map", required=True)
    sp_de.add_argument("--model", required=True, help="Salida del solver (Kissat/CaDiCaL/MiniSat)")

    sp_demo = sub.add_parser("demo", help="Generar instancia, escribir .cnf, resolverlo y verificar recuperacion")
    add_params(sp_demo)
    sp_demo.add_argument("--mode", choices=["keygen", "decap"], default="keygen")
    sp_demo.add_argument("--seed", type=int, default=203)
    sp_demo.add_argument("--out-dir", default="demo_out")
    sp_demo.add_argument("--solver", default="kissat", help="Binario externo (ej. kissat, cadical) si esta en PATH")
    sp_demo.add_argument("--pysat-solver", default="cadical195")
    sp_demo.add_argument("--timeout", type=int, default=300)
    sp_demo.add_argument("--check-unique", action="store_true", default=True)
    sp_demo.add_argument("--no-check-unique", action="store_false", dest="check_unique")
    sp_demo.add_argument("--i-know-its-huge", action="store_true",
                         help="Permitir escribir el CNF de parametros reales (varios GiB) en demo")
    sp_demo.add_argument("--reveal-secrets", action="store_true", help="Guardar secretos originales en public.json para comparar")

    args = ap.parse_args(argv)

    if args.cmd in ("keygen", "decap"):
        import random
        rng = random.Random(203)
        ek = _read_hex(args.ek, "ek") if args.ek else None
        if ek is not None and not args.toy:
            by_len = {p.ek_len: p for p in PARAM_SETS.values()}
            if len(ek) in by_len:
                kem = MLKEM(by_len[len(ek)])
            else:
                raise ValueError(
                    f"Longitud de ek={len(ek)} no corresponde a ML-KEM-512/768/1024; "
                    "usa --toy --n ... --k ... para instancias reducidas"
                )
        else:
            kem = _load_kem_from_meta_or_args(args)
        if ek is None:
            ek, _ = kem.keygen_internal(rng.randbytes(32), rng.randbytes(32))
            print(f"[gen] ek generada -> {os.path.splitext(args.out)[0]}.ek.hex", file=sys.stderr)
            with open(os.path.splitext(args.out)[0] + ".ek.hex", "w") as f:
                f.write(ek.hex() + "\n")
        out_path = None if args.stats_only else args.out
        if args.cmd == "keygen":
            meta = encode_key_recovery(kem, ek, out_path, args.map,
                                       domain=args.domain, stats_only=args.stats_only)
        else:
            if args.ct:
                ct = _read_hex(args.ct, "ct")
            else:
                m = (rng.randbytes(kem.p.n // 8) if kem.p.n >= 8
                     else bytes([rng.getrandbits(kem.p.n)]))
                _, ct = kem.encaps_internal(ek, m)
                if not args.stats_only:
                    with open(os.path.splitext(args.out)[0] + ".ct.hex", "w") as f:
                        f.write(ct.hex() + "\n")
            meta = encode_plaintext_recovery(kem, ek, ct, out_path, args.map,
                                             domain=args.domain, stats_only=args.stats_only)
        dest = "(stats-only)" if args.stats_only else args.out
        size_note = ""
        if not args.stats_only:
            size_note = f", {os.path.getsize(args.out) / (1024 ** 2):.2f} MiB"
        print(f"[OK] {dest}: {meta['nvars']:,} vars, {meta['nclauses']:,} clausulas{size_note}")

    elif args.cmd == "decode":
        meta = json.load(open(args.map))
        lits = parse_model_file(open(args.model).read())
        res = decode_and_verify(meta, lits)
        print(json.dumps(res, indent=2))

    elif args.cmd == "demo":
        run_demo(args)


if __name__ == "__main__":
    main()
