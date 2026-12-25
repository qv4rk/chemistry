#!/usr/bin/env python3
"""Run PHREEQC for one aCSF input set, or return the cached result."""
import hashlib
import json
import os
import re
import subprocess
import sys


def num(name):
    raw = os.environ[name].strip()
    try:
        return float(raw)
    except ValueError:
        sys.exit(f"{name} must be a number, got {raw!r}")


ca = num("CA_MMOL")
f = num("F_MGL")
ph = num("PH")
temp = num("TEMP_C")
if not (0.0 <= ca <= 100 and 0.0 <= f <= 1000 and 0 <= ph <= 14 and 0 <= temp <= 100):
    sys.exit("input out of range")

key_src = f"ca={ca:.2f}|f={f:.2f}|ph={ph:.2f}|t={temp:.1f}"
key = hashlib.sha256(key_src.encode()).hexdigest()[:16]

cache_path = "cache/results.json"
os.makedirs("cache", exist_ok=True)
cache = {}
if os.path.exists(cache_path):
    with open(cache_path) as fh:
        text = fh.read().strip()
        cache = json.loads(text) if text else {}

if key in cache:
    print(f"Served from Cache: {key} ({key_src})")
    print(json.dumps(cache[key], indent=2))
    sys.exit(0)

pqi = f"""TITLE aCSF Ca {ca} F {f} pH {ph} T {temp}
SOLUTION 1
    temp {temp:.1f}
    pH {ph:.2f}
    units mmol/kgw
    Na 145
    K 3.0
    Mg 0.8
    Cl 125
    C 24
    P 0.5
    Ca {ca:.4f}
    F {f:.4f} mg/kgw
END
"""
with open("acsf.pqi", "w") as fh:
    fh.write(pqi)

phreeqc = os.environ.get("PHREEQC_BIN", "/tmp/phreeqc-build/phreeqc")
subprocess.run(
    [phreeqc, "acsf.pqi", "acsf.pqo", "repos/phreeqc3/database/phreeqc.dat"],
    check=True,
)

text = open("acsf.pqo", errors="replace").read()


def phase(name):
    m = re.search(
        rf"^\s*{re.escape(name)}\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)",
        text,
        re.M,
    )
    if not m:
        sys.exit(f"Could not find {name} in PHREEQC output")
    return {"si": float(m.group(1)), "log_iap": float(m.group(2)), "log_k": float(m.group(3))}


def status(si):
    if si < -0.1:
        return "UNDERSATURATED"
    if si > 0.1:
        return "SUPERSATURATED"
    return "EQUILIBRIUM"


mu = re.search(r"Ionic strength \(mol/kgw\)\s*=\s*([0-9.eE+-]+)", text)
fluorite = phase("Fluorite")
hap = phase("Hydroxyapatite")
result = {
    "inputs": {"ca_mmol": ca, "f_mgl": f, "ph": ph, "temp_c": temp},
    "normalized": key_src,
    "ionic_strength_mol_kgw": float(mu.group(1)) if mu else None,
    "fluorite": {**fluorite, "status": status(fluorite["si"])},
    "hydroxyapatite": {**hap, "status": status(hap["si"])},
    "database": "repos/phreeqc3/database/phreeqc.dat",
    "source": "Computed Live",
}
cache[key] = result
with open(cache_path, "w") as fh:
    json.dump(cache, fh, indent=2, sort_keys=True)
    fh.write("\n")
print(f"Computed Live: {key} ({key_src})")
print(json.dumps(result, indent=2))
