---
name: sql-hfss-design
description: 'Router for the SQL HFSS repository (Qiskit Metal superconducting qubit chips in Design* folders: fluxonium FTF, transmon, Purcell readout, flip-chip). Use for any layout, routing, airbridge, HFSS S21 / eigenmode, Q3D capacitance, Purcell filter and readout resonator, flux crosstalk, e-beam junction, fab GDS, qubit Hamiltonian or CZ task in this repository. It points to the repository rules in AGENTS.md and skill/*.md. Do not use for the separate FTF_project repository or other repositories.'
---

# SQL HFSS design router

This file only points to the rules; it does not repeat them.

1. Read `AGENTS.md` at the repository root. **Its "Task entry points" table is the only list of which files to read**, and it also has the 3-stage gates. Never skip a gate.
2. Read the root `README.md`, then the target Design's `README.md` and `design.json`.
3. Open only the files that the table lists for your stage and task. Before routing a chip, ask whether it uses airbridges unless that is already decided.
4. Use the scripts in the Design's `simulation/{general,qubit,resonator,flux}/` and the shared tools in `code/` (`code/README.md`). Record runs with `code/general/run_record.py`. Do not rebuild scripts from another project.

Skills for other projects do not apply here. Ignore any that name a different project path or interpreter (e.g. `ftf-simulate` and `FTF_project`).
