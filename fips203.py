"""
Implementacion limpia en Python puro de FIPS 203 (ML-KEM, agosto 2024).

Con n=256 y k in {2, 3, 4} reproduce byte por byte los vectores oficiales ACVP
de NIST (ML-KEM-512 / ML-KEM-768 / ML-KEM-1024).

Ademas permite n = 2^a (2 <= n <= 256) y k, eta arbitrarios usando el mismo
modulo q = 3329 y la raiz primitiva 2n-esima zeta_n = 17^(256/n) mod q, para
construir instancias de juguete ("toy") con la misma aritmetica de FIPS 203
que un solver SAT pueda resolver en la practica.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass

Q = 3329


# ---------------------------------------------------------------------------
# Funciones criptograficas FIPS 202 (SHA-3 / SHAKE)
# ---------------------------------------------------------------------------

def H(data: bytes) -> bytes:
    return hashlib.sha3_256(data).digest()


def G(data: bytes) -> tuple[bytes, bytes]:
    out = hashlib.sha3_512(data).digest()
    return out[:32], out[32:]


def J(data: bytes) -> bytes:
    return hashlib.shake_256(data).digest(32)


def PRF(eta: int, s: bytes, b: int) -> bytes:
    return hashlib.shake_256(s + bytes([b])).digest(64 * eta)


def XOF(rho: bytes, i: int, j: int):
    # FIPS 203 final (Alg. 13 / Alg. 14): absorbe rho || j || i
    return hashlib.shake_128(rho + bytes([j, i]))


# ---------------------------------------------------------------------------
# Serializacion y compresion (Algoritmos 5, 6 y Seccion 4.2.1 de FIPS 203)
# ---------------------------------------------------------------------------

def compress(x: int, d: int, q: int = Q) -> int:
    return (((x % q) << d) + q // 2) // q % (1 << d)


def decompress(y: int, d: int, q: int = Q) -> int:
    return (y * q + (1 << (d - 1))) >> d


def compress_bucket_intervals(c: int, d: int, q: int = Q) -> list[tuple[int, int]]:
    """Devuelve los intervalos [L, U] en [0, q-1] tales que Compress_d(x) == c.

    Como q = 3329 es pequeno, se calcula de forma exacta por tabulacion.
    Para c = 0 el intervalo cruza 0 mod q y devuelve dos intervalos.
    """
    xs = [x for x in range(q) if compress(x, d, q) == c]
    if not xs:
        return []
    intervals: list[tuple[int, int]] = []
    start = prev = xs[0]
    for x in xs[1:]:
        if x == prev + 1:
            prev = x
        else:
            intervals.append((start, prev))
            start = prev = x
    intervals.append((start, prev))
    return intervals


def byte_encode(poly: list[int], d: int) -> bytes:
    acc = 0
    nbits = 0
    out = bytearray()
    mask = (1 << d) - 1
    for x in poly:
        acc |= (x & mask) << nbits
        nbits += d
        while nbits >= 8:
            out.append(acc & 0xFF)
            acc >>= 8
            nbits -= 8
    if nbits:
        out.append(acc & 0xFF)
    return bytes(out)


def byte_decode(data: bytes, d: int, n: int) -> list[int]:
    acc = 0
    nbits = 0
    pos = 0
    mask = (1 << d) - 1
    out = []
    for _ in range(n):
        while nbits < d:
            acc |= data[pos] << nbits
            pos += 1
            nbits += 8
        out.append(acc & mask)
        acc >>= d
        nbits -= d
    return out


# ---------------------------------------------------------------------------
# Muestreo: SampleNTT (Alg. 7) y SamplePolyCBD (Alg. 8)
# ---------------------------------------------------------------------------

def sample_ntt(rho: bytes, i: int, j: int, n: int, q: int = Q) -> list[int]:
    xof = XOF(rho, i, j)
    out: list[int] = []
    # SHAKE128 tiene tasa de 168 bytes; pedimos bloques grandes para eficiencia
    stream = xof.digest(168 * 64)
    pos = 0
    while len(out) < n:
        if pos + 3 > len(stream):
            stream += xof.digest(168 * 64)  # no alcanzado en la practica
        b0, b1, b2 = stream[pos], stream[pos + 1], stream[pos + 2]
        pos += 3
        d1 = b0 + 256 * (b1 % 16)
        d2 = (b1 // 16) + 16 * b2
        if d1 < q:
            out.append(d1)
            if len(out) == n:
                break
        if d2 < q:
            out.append(d2)
    return out


def sample_poly_cbd(eta: int, seed: bytes, nonce: int, n: int) -> list[int]:
    buf = PRF(eta, seed, nonce)
    bits = byte_decode(buf, 1, 64 * eta * 8)
    f = []
    for i in range(n):
        a = sum(bits[2 * i * eta + j] for j in range(eta))
        b = sum(bits[2 * i * eta + eta + j] for j in range(eta))
        f.append((a - b) % Q)
    return f


# ---------------------------------------------------------------------------
# NTT de FIPS 203 (Algoritmos 9, 10 y 11), generalizada a n = 2^a <= 256
# ---------------------------------------------------------------------------

def bitrev(x: int, width: int) -> int:
    r = 0
    for _ in range(width):
        r = (r << 1) | (x & 1)
        x >>= 1
    return r


class Ring:
    """R_q = Z_3329[X] / (X^n + 1) y su representacion NTT T_q segun FIPS 203."""

    def __init__(self, n: int = 256, q: int = Q):
        if n < 2 or n > 256 or (n & (n - 1)) != 0:
            raise ValueError("n debe ser potencia de 2 entre 2 y 256")
        self.n = n
        self.q = q
        self.half = n // 2
        self.br_bits = n.bit_length() - 2  # 7 para n = 256
        self.zeta = pow(17, 256 // n, q)
        self.gammas = [pow(self.zeta, 2 * bitrev(i, self.br_bits) + 1, q)
                       for i in range(self.half)]
        self.inv_half = pow(self.half, -1, q)  # 3303 para n = 256

    def ntt(self, f: list[int]) -> list[int]:
        q, half = self.q, self.half
        out = [0] * self.n
        for i, gamma in enumerate(self.gammas):
            s_even = 0
            s_odd = 0
            g = 1
            for j in range(half):
                s_even = (s_even + f[2 * j] * g) % q
                s_odd = (s_odd + f[2 * j + 1] * g) % q
                g = (g * gamma) % q
            out[2 * i] = s_even
            out[2 * i + 1] = s_odd
        return out

    def intt(self, f_hat: list[int]) -> list[int]:
        q, half = self.q, self.half
        out = [0] * self.n
        for j in range(half):
            s_even = 0
            s_odd = 0
            for i, gamma in enumerate(self.gammas):
                g_inv = pow(pow(gamma, j, q), -1, q)
                s_even = (s_even + f_hat[2 * i] * g_inv) % q
                s_odd = (s_odd + f_hat[2 * i + 1] * g_inv) % q
            out[2 * j] = (s_even * self.inv_half) % q
            out[2 * j + 1] = (s_odd * self.inv_half) % q
        return out

    def mul_ntt(self, f_hat: list[int], g_hat: list[int]) -> list[int]:
        q = self.q
        out = [0] * self.n
        for i, gamma in enumerate(self.gammas):
            a0, a1 = f_hat[2 * i], f_hat[2 * i + 1]
            b0, b1 = g_hat[2 * i], g_hat[2 * i + 1]
            out[2 * i] = (a0 * b0 + gamma * a1 * b1) % q
            out[2 * i + 1] = (a0 * b1 + a1 * b0) % q
        return out

    def mul_schoolbook(self, f: list[int], g: list[int]) -> list[int]:
        """Producto negaciclico directo mod (X^n + 1, q), para verificacion."""
        q, n = self.q, self.n
        out = [0] * n
        for i in range(n):
            for j in range(n):
                idx = i + j
                if idx < n:
                    out[idx] = (out[idx] + f[i] * g[j]) % q
                else:
                    out[idx - n] = (out[idx - n] - f[i] * g[j]) % q
        return out


# ---------------------------------------------------------------------------
# Parametros y K-PKE / ML-KEM
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Params:
    name: str
    n: int
    k: int
    eta1: int
    eta2: int
    du: int
    dv: int

    @property
    def poly12_bytes(self) -> int:
        return self.n * 12 // 8

    @property
    def ek_len(self) -> int:
        return self.poly12_bytes * self.k + 32

    @property
    def dk_pke_len(self) -> int:
        return self.poly12_bytes * self.k

    @property
    def dk_len(self) -> int:
        return self.dk_pke_len + self.ek_len + 64

    @property
    def ct_len(self) -> int:
        return (self.n * self.du // 8) * self.k + (self.n * self.dv // 8)


PARAM_SETS = {
    "ML-KEM-512": Params("ML-KEM-512", 256, 2, 3, 2, 10, 4),
    "ML-KEM-768": Params("ML-KEM-768", 256, 3, 2, 2, 10, 4),
    "ML-KEM-1024": Params("ML-KEM-1024", 256, 4, 2, 2, 11, 5),
}


class MLKEM:
    def __init__(self, params: Params | str = "ML-KEM-512"):
        if isinstance(params, str):
            params = PARAM_SETS[params]
        self.p = params
        self.ring = Ring(params.n, Q)

    # ---------------- K-PKE (Algoritmos 13, 14, 15) ----------------

    def expand_a(self, rho: bytes) -> list[list[list[int]]]:
        p = self.p
        return [[sample_ntt(rho, i, j, p.n) for j in range(p.k)]
                for i in range(p.k)]

    def kpke_keygen(self, d: bytes) -> tuple[bytes, bytes]:
        p, R = self.p, self.ring
        # En FIPS 203 final: G(d || k). Para juguete (n != 256) usamos G(d || k || n).
        sep = bytes([p.k]) if p.n == 256 else bytes([p.k, p.n])
        rho, sigma = G(d + sep)
        A_hat = self.expand_a(rho)
        s, e = [], []
        for nonce in range(p.k):
            s.append(R.ntt(sample_poly_cbd(p.eta1, sigma, nonce, p.n)))
        for nonce in range(p.k, 2 * p.k):
            e.append(R.ntt(sample_poly_cbd(p.eta1, sigma, nonce, p.n)))
        t_hat = []
        for i in range(p.k):
            acc = list(e[i])
            for j in range(p.k):
                prod = R.mul_ntt(A_hat[i][j], s[j])
                acc = [(a + b) % Q for a, b in zip(acc, prod)]
            t_hat.append(acc)
        ek = b"".join(byte_encode(t, 12) for t in t_hat) + rho
        dk = b"".join(byte_encode(s_i, 12) for s_i in s)
        return ek, dk

    def kpke_encrypt(self, ek: bytes, m: bytes, r: bytes) -> bytes:
        p, R = self.p, self.ring
        if len(m) != (p.n + 7) // 8:
            raise ValueError(f"m debe tener {(p.n + 7) // 8} bytes")
        t_hat = [byte_decode(ek[i * p.poly12_bytes:(i + 1) * p.poly12_bytes], 12, p.n)
                 for i in range(p.k)]
        rho = ek[p.poly12_bytes * p.k:p.poly12_bytes * p.k + 32]
        A_hat = self.expand_a(rho)

        y = [R.ntt(sample_poly_cbd(p.eta1, r, nonce, p.n)) for nonce in range(p.k)]
        e1 = [sample_poly_cbd(p.eta2, r, nonce, p.n) for nonce in range(p.k, 2 * p.k)]
        e2 = sample_poly_cbd(p.eta2, r, 2 * p.k, p.n)

        u = []
        for i in range(p.k):
            acc = [0] * p.n
            for j in range(p.k):
                prod = R.mul_ntt(A_hat[j][i], y[j])  # A^T
                acc = [(a + b) % Q for a, b in zip(acc, prod)]
            ui = R.intt(acc)
            ui = [(a + b) % Q for a, b in zip(ui, e1[i])]
            u.append([decompress(compress(x, p.du), p.du) for x in ui])

        mu = [decompress(b, 1) for b in byte_decode(m, 1, p.n)]
        acc = [0] * p.n
        for j in range(p.k):
            prod = R.mul_ntt(t_hat[j], y[j])
            acc = [(a + b) % Q for a, b in zip(acc, prod)]
        v = R.intt(acc)
        v = [(a + b + c) % Q for a, b, c in zip(v, e2, mu)]
        v = [decompress(compress(x, p.dv), p.dv) for x in v]

        c1 = b"".join(byte_encode([compress(x, p.du) for x in ui], p.du) for ui in u)
        c2 = byte_encode([compress(x, p.dv) for x in v], p.dv)
        return c1 + c2

    def kpke_decrypt(self, dk_pke: bytes, c: bytes) -> bytes:
        p, R = self.p, self.ring
        cu_len = (p.n * p.du // 8) * p.k
        c1, c2 = c[:cu_len], c[cu_len:]
        u_bytes = p.n * p.du // 8
        u = []
        for i in range(p.k):
            ci = byte_decode(c1[i * u_bytes:(i + 1) * u_bytes], p.du, p.n)
            u.append([decompress(x, p.du) for x in ci])
        cv = byte_decode(c2, p.dv, p.n)
        v = [decompress(x, p.dv) for x in cv]
        s_hat = [byte_decode(dk_pke[i * p.poly12_bytes:(i + 1) * p.poly12_bytes], 12, p.n)
                 for i in range(p.k)]

        acc = [0] * p.n
        for j in range(p.k):
            prod = R.mul_ntt(s_hat[j], R.ntt(u[j]))
            acc = [(a + b) % Q for a, b in zip(acc, prod)]
        w = R.intt(acc)
        diffs = [(vi - wi) % Q for vi, wi in zip(v, w)]
        bits = [compress(x, 1) for x in diffs]
        return byte_encode(bits, 1)

    # ---------------- ML-KEM (Algoritmos 16, 17, 18) ----------------

    def keygen_internal(self, d: bytes, z: bytes) -> tuple[bytes, bytes]:
        ek, dk_pke = self.kpke_keygen(d)
        dk = dk_pke + ek + H(ek) + z
        return ek, dk

    def encaps_internal(self, ek: bytes, m: bytes) -> tuple[bytes, bytes]:
        if ek[:self.p.poly12_bytes * self.p.k] != byte_encode(
            byte_decode(ek[:self.p.poly12_bytes * self.p.k], 12, self.p.k * self.p.n), 12
        ):
            raise ValueError("Modulus check fallo en ek")
        K, r = G(m + H(ek))
        c = self.kpke_encrypt(ek, m, r)
        return K, c

    def decaps_internal(self, dk: bytes, c: bytes) -> bytes:
        p = self.p
        dk_pke = dk[:p.dk_pke_len]
        ek = dk[p.dk_pke_len:p.dk_pke_len + p.ek_len]
        h = dk[p.dk_pke_len + p.ek_len:p.dk_pke_len + p.ek_len + 32]
        z = dk[-32:]
        m_prime = self.kpke_decrypt(dk_pke, c)
        K_prime, r_prime = G(m_prime + h)
        K_bar = J(z + c)
        if c != self.kpke_encrypt(ek, m_prime, r_prime):
            return K_bar
        return K_prime
