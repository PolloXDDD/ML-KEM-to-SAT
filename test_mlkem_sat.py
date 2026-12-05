"""Pruebas de completitud y sonido del codificador FIPS 203 -> CNF."""

import itertools
import random

from pysat.solvers import Solver

from fips203 import G, H, MLKEM, Params, Q, byte_decode, sample_poly_cbd
from mlkem_sat import (
    _primary_var_ids,
    decode_and_verify,
    encode_key_recovery,
    encode_plaintext_recovery,
    parse_public_inputs,
)


def center(x: int) -> int:
    x %= Q
    return x if x <= Q // 2 else x - Q


def true_primary_assignment(kem: MLKEM, mode: str, ek: bytes, dk: bytes, m: bytes, meta: dict) -> dict[int, bool]:
    p, R = kem.p, kem.ring
    asg: dict[int, bool] = {}

    def set_centered(name: str, values: list[int]) -> None:
        eta = meta["vars"][name]["eta"]
        bits = meta["vars"][name]["bits"]
        for val, row in zip(values, bits):
            assert -eta <= val <= eta, f"{name} fuera de [-eta, eta]: {val}"
            u = val + eta
            for r, var in enumerate(row):
                asg[var] = bool((u >> r) & 1)

    if mode == "keygen":
        dk_pke = dk[:p.dk_pke_len]
        s = []
        for i in range(p.k):
            sh = byte_decode(dk_pke[i * p.poly12_bytes:(i + 1) * p.poly12_bytes], 12, p.n)
            s.append([center(x) for x in R.intt(sh)])
        _, _, t_pub, _, A = parse_public_inputs(kem, ek)
        e = []
        for i in range(p.k):
            acc = [0] * p.n
            for j in range(p.k):
                prod = R.mul_schoolbook(A[i][j], s[j])
                acc = [(a + b) % Q for a, b in zip(acc, prod)]
            e.append([center(ti - ai) for ti, ai in zip(t_pub[i], acc)])
        set_centered("s", [x for poly in s for x in poly])
        set_centered("e", [x for poly in e for x in poly])
    else:
        m_bits = byte_decode(m, 1, p.n)
        for bit_val, var in zip(m_bits, meta["vars"]["m"]["bits"]):
            asg[var] = bool(bit_val)
        _, r = G(m + H(ek))
        y = [[center(x) for x in sample_poly_cbd(p.eta1, r, nonce, p.n)] for nonce in range(p.k)]
        e1 = [[center(x) for x in sample_poly_cbd(p.eta2, r, nonce, p.n)]
              for nonce in range(p.k, 2 * p.k)]
        e2 = [center(x) for x in sample_poly_cbd(p.eta2, r, 2 * p.k, p.n)]
        set_centered("y", [x for poly in y for x in poly])
        set_centered("e1", [x for poly in e1 for x in poly])
        set_centered("e2", e2)
    return asg


def test_completeness_all_domains() -> None:
    rng = random.Random(12345)
    combos = 0
    for n, k, mode, domain in itertools.product([4, 8, 16], [1, 2], ["keygen", "decap"], ["coeff", "ntt"]):
        p = Params(f"Toy(n={n},k={k})", n, k, eta1=2, eta2=2, du=10, dv=4)
        kem = MLKEM(p)
        ek, dk = kem.keygen_internal(rng.randbytes(32), rng.randbytes(32))
        m = rng.randbytes(n // 8) if n >= 8 else bytes([rng.getrandbits(n)])
        if mode == "keygen":
            meta = encode_key_recovery(kem, ek, None, domain=domain, progress=False)
        else:
            _, ct = kem.encaps_internal(ek, m)
            meta = encode_plaintext_recovery(kem, ek, ct, None, domain=domain, progress=False)

        # Reconstruir clausulas ejecutando de nuevo sobre builder en memoria:
        # encode_* con cnf_path=None guarda en CNFBuilder.clauses; accedemos via meta auxiliar
        clauses = meta.pop("_clauses")
        true_asg = true_primary_assignment(kem, mode, ek, dk, m, meta)
        units = [[v if val else -v] for v, val in true_asg.items()]
        with Solver(name="cadical195", bootstrap_with=clauses + units) as s:
            sat = s.solve()
            assert sat, f"INCOMPLETO: secreto verdadero rechazado en n={n} k={k} {mode} {domain}"
            model = s.get_model() or []
        res = decode_and_verify(meta, model)
        assert res["verified"]
        combos += 1
    print(f"[OK] Completitud (secreto verdadero siempre SAT) en {combos} combinaciones n/k/modo/dominio")


def test_end_to_end_small() -> None:
    rng = random.Random(999)
    for mode, domain in itertools.product(["keygen", "decap"], ["coeff", "ntt"]):
        p = Params("Toy(n=4,k=1)", 4, 1, eta1=2, eta2=2, du=10, dv=4)
        kem = MLKEM(p)
        ek, dk = kem.keygen_internal(rng.randbytes(32), rng.randbytes(32))
        m = bytes([rng.getrandbits(p.n)])
        if mode == "keygen":
            meta = encode_key_recovery(kem, ek, None, domain=domain, progress=False)
        else:
            _, ct = kem.encaps_internal(ek, m)
            meta = encode_plaintext_recovery(kem, ek, ct, None, domain=domain, progress=False)
        clauses = meta.pop("_clauses")
        with Solver(name="cadical195", bootstrap_with=clauses) as s:
            assert s.solve()
            model = s.get_model() or []
        res = decode_and_verify(meta, model)
        assert res["verified"]
        if mode == "keygen":
            assert res["dk_pke_hex"] == dk[:p.dk_pke_len].hex()
        else:
            assert res["m_hex"] == m.hex()
            assert res["kpke_encrypt_matches_ct"]
    print("[OK] End-to-end sin pistas (n=4, ambos modos y dominios): secreto exacto recuperado")


if __name__ == "__main__":
    test_completeness_all_domains()
    test_end_to_end_small()
