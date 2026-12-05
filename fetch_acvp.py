"""Descarga los vectores oficiales ACVP de NIST para FIPS 203 (ML-KEM) y extrae
archivos publicos (.ek.hex / .ct.hex) listos para mlkem_sat.py.

Uso:
  python fetch_acvp.py
  python test_fips203.py acvp_data/ML-KEM-keyGen-FIPS203.json acvp_data/ML-KEM-encapDecap-FIPS203.json
  python mlkem_sat.py keygen --ek acvp_data/ML-KEM-512.ek.hex --stats-only
"""

import json
import os
import urllib.request

BASE = "https://raw.githubusercontent.com/usnistgov/ACVP-Server/master/gen-val/json-files"
FILES = {
    "ML-KEM-keyGen-FIPS203": f"{BASE}/ML-KEM-keyGen-FIPS203/internalProjection.json",
    "ML-KEM-encapDecap-FIPS203": f"{BASE}/ML-KEM-encapDecap-FIPS203/internalProjection.json",
}


def main() -> None:
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "acvp_data")
    os.makedirs(out_dir, exist_ok=True)
    paths = {}
    for name, url in FILES.items():
        dst = os.path.join(out_dir, f"{name}.json")
        if not os.path.exists(dst):
            print(f"Descargando {url} ...")
            with urllib.request.urlopen(url, timeout=60) as resp:
                data = resp.read()
            with open(dst, "wb") as f:
                f.write(data)
        paths[name] = dst
        print(f"[OK] {dst}")

    ed = json.load(open(paths["ML-KEM-encapDecap-FIPS203"]))
    for tg in ed["testGroups"]:
        if tg.get("function") != "encapsulation":
            continue
        ps = tg["parameterSet"]
        tc = tg["tests"][0]
        ek_path = os.path.join(out_dir, f"{ps}.ek.hex")
        ct_path = os.path.join(out_dir, f"{ps}.ct.hex")
        with open(ek_path, "w") as f:
            f.write(tc["ek"].lower() + "\n")
        with open(ct_path, "w") as f:
            f.write(tc["c"].lower() + "\n")
        print(f"[PUB] {ps}: {ek_path} ({len(tc['ek']) // 2} B), {ct_path} ({len(tc['c']) // 2} B)")


if __name__ == "__main__":
    main()
