# Chip10mm 24-Port Sample Holder — Light-Tight Revision

Status: **draft, unvalidated**.

The holder geometry is the same as [`../chip10mm_24port/`](../chip10mm_24port/) (rabbet step, Indium gasket groove, 4× Eccosorb pockets, 13.6 × 13.6 × 2.2 mm cavity) with **one change**: the Cu chip pedestal is 0.10 mm smaller (`sample_holder.pedestal_shrink_mm = 0.20`, pedestal 10.50 mm instead of 10.60 mm). This leaves 0.075 mm per side to the PCB's 25 µm plated cutout wall; the parent pedestal left only 0.025 mm. `build_sample_holder.py` here reads [`pcb/chip10mm_24port_lighttight`](../../pcb/chip10mm_24port_lighttight/), whose PCB closes the dielectric light path under the Indium gasket. See that README for the changes and limitations.

Build check (2026-12-07): total mass 138.78 g (Cu base 68.32 g, was 68.33 g) and empty-cavity TM110 15.59 GHz. FreeCAD assembly check with the PCB and 24 SMPs: no part overlaps. See [`pcb/chip10mm_24port_lighttight/README.md`](../../pcb/chip10mm_24port_lighttight/README.md). No EM run, `audit_mechanical_dfm.py` run, or light-tightness test has been done for this revision.

```powershell
python sample_holder/chip10mm_24port_lighttight/build_sample_holder.py
```
