"""Rebuild all 3 OFHC Copper Qubit Sample Holder CAD assemblies (Design5, Design6, Design14 d=3)."""

import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
SCRIPTS = [
    HERE / "design5_2port" / "build_sample_holder.py",
    HERE / "design6_8port" / "build_sample_holder.py",
    HERE / "chip10mm_24port" / "build_sample_holder.py",
    HERE / "design14_d3_52port" / "build_sample_holder.py",
]

for sc in SCRIPTS:
    print(f"\n>>> Running {sc.relative_to(HERE)} ...")
    subprocess.run([sys.executable, str(sc)], check=True)
print("\nALL 4 SAMPLE HOLDER CAD ASSEMBLIES BUILT SUCCESSFULLY.")
