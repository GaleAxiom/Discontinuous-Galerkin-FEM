# Handover 2026-12-11

Start with **DGFEM_HANDOVER.md**. Read sections 14 and 15 first: they hold the latest state and supersede parts of section 7.

- `DGFEM_HANDOVER.md`: the full handover. It covers the goal, working rules, environment, test case, verified results, the open problem (an ~1e-7 PTC stall on L0, both with and without `sst.negative_k: sa_neg_style`), the unmerged branches, corrections to earlier statements, and next steps.
- `DGFEM_STATUS.md`: chronological log, a copy of the working file.
- `DGFEM_TRACKS.md`: experiment id → plain-English name and status.
- Monitoring tools are in `tools/monitoring/`:
  - `live_png.py`: per-run `status.png` with automatic red flags.
  - `dash_server.py`: dashboard server with automatic discovery of running solvers.
  - Both scripts contain absolute paths for the original machine; adjust them before using elsewhere.

The run data lives outside git, on the original machine, in `~/Documents/Uni/AI/dgfem_handover_data/`.
