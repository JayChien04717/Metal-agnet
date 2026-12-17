"""Rebuild all 4 unified Cryogenic PCB + Sample Holder packages
(Design5 2P, Design6 8P, Chip10mm 24P Light-Tight, Design14 52P).
"""

import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
PACKAGES = [
    "design5_2port",
    "design6_8port",
    "chip10mm_24port_lighttight",
    "design14_d3_52port",
]

for pkg in PACKAGES:
    for script_name in ("build_pcb.py", "build_sample_holder.py"):
        sc = HERE / pkg / script_name
        print(f"\n>>> Running {sc.relative_to(HERE)} ...", flush=True)
        subprocess.run([sys.executable, str(sc)], check=True)

print("\nALL 4 UNIFIED PCB + SAMPLE HOLDER PACKAGES BUILT SUCCESSFULLY.")
