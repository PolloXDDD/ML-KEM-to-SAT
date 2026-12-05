"""Validacion de fips203.py contra vectores oficiales ACVP de NIST y auto-tests."""

import json
import os
import random
import sys

from fips203 import MLKEM, PARAM_SETS, Ring, Q


def test_acvp(kg_path: str, ed_path: str) -> int:
    total = 0
    if os.path.exists(kg_path):
        data = json.load(open(kg_path))
        for tg in data["testGroups"]:
            kem = MLKEM(tg["parameterSet"])
            for tc in tg["tests"]:
                ek, dk = kem.keygen_internal(bytes.fromhex(tc["d"]), bytes.fromhex(tc["z"]))
                assert ek.hex().upper() == tc["ek"].upper(), f"KeyGen ek mismatch tcId={tc['tcId']}"
                assert dk.hex().upper() == tc["dk"].upper(), f"KeyGen dk mismatch tcId={tc['tcId']}"
                total += 1
        print(f"[OK] ACVP keyGen: {total} vectores exactos")

    ed_total = 0
    if os.path.exists(ed_path):
        data = json.load(open(ed_path))
        for tg in data["testGroups"]:
            kem = MLKEM(tg["parameterSet"])
            if tg["function"] not in ("encapsulation", "decapsulation"):
                continue
            for tc in tg["tests"]:
                if tg["function"] == "encapsulation":
                    K, c = kem.encaps_internal(bytes.fromhex(tc["ek"]), bytes.fromhex(tc["m"]))
                    assert K.hex().upper() == tc["k"].upper(), f"Encaps K mismatch tcId={tc['tcId']}"
                    assert c.hex().upper() == tc["c"].upper(), f"Encaps c mismatch tcId={tc['tcId']}"
                else:
                    K = kem.decaps_internal(bytes.fromhex(tc["dk"]), bytes.fromhex(tc["c"]))
                    assert K.hex().upper() == tc["k"].upper(), f"Decaps K mismatch tcId={tc['tcId']}"
                ed_total += 1
        print(f"[OK] ACVP encapDecap: {ed_total} vectores exactos")
        total += ed_total
    return total


def test_ring_and_roundtrip() -> None:
    rng = random.Random(203)
    for n in [2, 4, 8, 16, 32, 64, 128, 256]:
        R = Ring(n)
        f = [rng.randrange(Q) for _ in range(n)]
        g = [rng.randrange(Q) for _ in range(n)]
        assert R.intt(R.ntt(f)) == f
        assert R.intt(R.mul_ntt(R.ntt(f), R.ntt(g))) == R.mul_schoolbook(f, g)
    print("[OK] Isomorfismo NTT <-> producto negaciclico para n = 2..256")

    for name in PARAM_SETS:
        kem = MLKEM(name)
        ek, dk = kem.keygen_internal(rng.randbytes(32), rng.randbytes(32))
        m = rng.randbytes(32)
        K, c = kem.encaps_internal(ek, m)
        assert kem.decaps_internal(dk, c) == K
        bad_c = bytes([c[0] ^ 1]) + c[1:]
        assert kem.decaps_internal(dk, bad_c) != K  # rechazo implicito FO
    print("[OK] Roundtrip Encaps/Decaps + rechazo implicito (Fujisaki-Okamoto)")


if __name__ == "__main__":
    test_ring_and_roundtrip()
    base = os.path.join(os.path.dirname(os.path.abspath(__file__)), "acvp_data")
    kg = sys.argv[1] if len(sys.argv) > 1 else os.path.join(base, "ML-KEM-keyGen-FIPS203.json")
    ed = sys.argv[2] if len(sys.argv) > 2 else os.path.join(base, "ML-KEM-encapDecap-FIPS203.json")
    n = test_acvp(kg, ed)
    if n == 0:
        print("(Sin archivos ACVP locales; pasa rutas a internalProjection.json para KAT)")
