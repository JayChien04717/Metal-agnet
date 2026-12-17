"""Rebuild and DRC-verify all 4 RF Qubit PCB designs (Design5 2-port, Design6 8-port, Chip10mm 24-port Light-Tight, Design14 d=3 52-port)."""

import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
SCRIPTS = [
    HERE / "design5_2port" / "build_pcb.py",
    HERE / "design6_8port" / "build_pcb.py",
    HERE / "chip10mm_24port_lighttight" / "build_pcb.py",
    HERE / "design14_d3_52port" / "build_pcb.py",
]

for sc in SCRIPTS:
    print(f"\n>>> Running {sc.relative_to(HERE)} ...")
    subprocess.run([sys.executable, str(sc)], check=True)
print("\nALL 4 PCB DESIGNS BUILT AND PASSED MICROWAVE DRC.")
