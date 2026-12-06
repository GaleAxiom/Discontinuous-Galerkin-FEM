# tools/: 1D SST channel reference (W6-B)

Python 3 with numpy and matplotlib. On this machine only `/opt/homebrew/bin/python3.13` has
them; the repo `.venv` does not. Run everything from the repository root.

| File | Purpose |
|---|---|
| `sst_channel_1d.py` | Exact 1D solver: fully developed half channel, TMR SST closure (SST and SST-Vm coincide in 1D). Constant-property or low-Mach compressible. |
| `sst_channel_1d_verify.py` | Verification helpers: MMS on the 1D BVP, total-shear identity, log-law fit, near-wall ω, ω_wall sensitivity, and the pointwise cross-check against the C++ closure. |
| `sst_channel_1d_plots.py` | Writes every plot, CSV and `summary.txt`. |
| `tests/test_sst_channel_1d.py` | Standalone tests (no pytest needed). |
| `sst_couette_1d.py` / `tests/test_sst_couette_1d.py` | W15 turbulent plane Couette reference (moving top wall, no forcing, constant total shear) reusing the channel solver (`solve_channel(case="couette")`); wall Mach via `--mach`; standalone tests. |
| `tests/data/sst_closure_1d_cpp.csv` | Snapshot of the C++ `SSTFrozenMeanModel` on 1D states. |

## Wall ω (decision D6, revised)

ω_wall = 10 · 6ν_w/(β₁ Δd₁²), where Δd₁ is a **fixed physical length that does not depend on
the mesh**. The default is Δd₁⁺ = 0.1, i.e. Δd₁ = 0.1 ν_w/u_τ, so ω_wall⁺ = 8·10⁴. The DG
code must use the same Δd₁, whatever h and p are.

If u_τ is not known in advance, choose one of these:
- give Δd₁ directly as a length (`--delta-d1`, in units of δ);
- estimate u_τ (from the imposed force, √(τ_w/ρ_w), or from a c_f correlation) and set
  Δd₁ = 0.1 ν_w/u_τ,est.

The estimate does not have to be accurate. A factor-2 error in u_τ multiplies ω_wall by 4, and
at Δd₁⁺ ≈ 0.1 that moves c_f by less than about 0.15 %.

The evidence is in `omega_wall_sensitivity.csv` / `.png`. At Δd₁⁺ = 0.1:
- multiplying ω_wall by 10 changes c_f by about 0.24 %;
- c_f is about 0.35 % from the ω_wall → ∞ limit.

At Δd₁⁺ = 1 the same two numbers are 2.3 % and 3.4 %.

## Run the solver

```sh
python3.13 tools/sst_channel_1d.py --re-tau 550 --out /tmp/re550.csv   # D6 default, Δd1+ = 0.1
python3.13 tools/sst_channel_1d.py --re-tau 180 --delta-d1-plus 1.0    # another Δd1+
python3.13 tools/sst_channel_1d.py --re-tau 180 --delta-d1 5e-4        # Δd1 as a length (y/δ)
python3.13 tools/sst_channel_1d.py --re-tau 180 --omega-wall-menter    # fine (ω_wall → ∞) limit
python3.13 tools/sst_channel_1d.py --re-tau 180 --compressible --mach 0.2
```

Other options:
- `--n`: grid intervals, even, default 4000.
- `--stretch`: tanh clustering, default 3.5.
- `--verbose`: prints the Newton history.

A solve takes a few seconds. The header printed to screen, which is also the CSV header, gives:
c_f, U_b⁺, Re_b, ω_wall, the grid, Newton convergence, and limiter and clip counts.

From Python:

```python
import sst_channel_1d as sc
sol = sc.solve_channel(550.0)
sc.interpolate_solution(sol, y)   # y in [0, 2δ], mirrored about the centreline
```

## Plots, CSVs and summary

```sh
python3.13 tools/sst_channel_1d_plots.py [--out-dir DIR] [--n 4000]
```

The default output directory is
`~/Documents/Uni/Discontinuous-Galerkin-FEM/output/verification/sst_channel_1d` (gitignored).
The run takes a few minutes and writes these files:

**Plots**
- `profiles.png`: u⁺(y⁺) against the log law and MKM 1999 DNS at Re_τ 180, plus k⁺, μ_t/μ, and
  the μ_t-limiter ratio ΩF₂/(a₁ω). It shows the D6 default and the fine limit.
- `mms_convergence.png`: MMS error against h for both parameter sets.
- `omega_wall_sensitivity.png`: c_f against Δd₁⁺ relative to the fine limit, and the c_f change
  when ω_wall is multiplied by 10. The D6 default is marked.

**CSVs and summary**
- `sst_channel_1d_Re{180,550}[_fine_limit|_compressible_M{0.1,0.2}].csv`: the profiles.
- `mms_convergence.csv` and `omega_wall_sensitivity.csv`: the data behind the plots.
- `summary.txt`: c_f, U_b⁺, the D6 check, and the comparison with DNS at Re_τ 180.

No Lee & Moser (2015) data is in the repository (see `data/reference/README.md`). The plot script
picks up any `LM_Channel_*` files placed in `data/reference/`.

## Standalone tests

```sh
python3.13 tools/tests/test_sst_channel_1d.py       # about 3-4 minutes, prints every table
```

The asserts guard the numerics: rates, identities, grid independence, the pinned reference c_f
values, and the C++ cross-check. Physics numbers (κ, B, sensitivities, compressibility) are
printed and only loosely bounded.

MMS rates, both sets using cell-averaged sources:
- **`smooth` set:** μ_t limiter inactive, F₁ from 1 to 7·10⁻⁴, CD_kw floor on part of the
  domain. It converges cleanly at **second order** (2.00 on every level from n = 64 up).
- **`limiter` set:** the μ_t limiter max(a₁ω, ΩF₂) switches branch on about 22 % of the nodes.
  The pairwise rates are **irregular**, ranging from about 1.2 to 2.4, with an overall rate of about
  1.8 from n = 16 to 2048.

The irregular rates are expected, not a bug. The min/max limiter is not smooth: it puts kinks
into the flux, and the error depends on where each kink falls between nodes, so it changes from
level to level. The test asserts only an overall rate above 1.6.

The k-production limiter is not covered by MMS: it is inactive in the channel solutions. It is
covered pointwise by the C++ cross-check.

## Cross-check against the C++ closure

`dgfem/examples/verification/sst_closure_dump.cpp` evaluates `SSTFrozenMeanModel` (both the SST-Vm
and SST production forms) on 654 deterministic 1D states. Hand-picked states cover:
- the sublayer and the log layer;
- F₁ → 0 and transitional F₁;
- both sides of the μ_t-limiter switch;
- the k-production limiter with and without the μ_t limiter;
- k < 0, k = 0 and k = 10⁻³⁰⁰ (the D7 clip);
- the CD_kw floor, and ∂u/∂y = 0.

The remaining states are log-uniform random. The driver writes the snapshot
`tools/tests/data/sst_closure_1d_cpp.csv`, with inputs at 17 significant digits.

The snapshot is committed, rather than having the Python test build and run C++:
- **The Python test needs no build.** `test_closure_matches_cpp_pointwise` compares the Python
  closure against the snapshot to 1e-12 relative, for every quantity and flag. When
  `build/examples/sst_closure_dump` exists, the test also re-runs it and requires output
  identical to the snapshot.
- **The C++ side cannot drift silently.** The gtest `SSTClosureSnapshotTest`, part of
  `dgfem_tests` and ctest, fails as soon as the C++ closure stops reproducing the snapshot.

After a deliberate change to the closure, regenerate the snapshot and re-run the Python test:

```sh
ninja -C build sst_closure_dump && build/examples/sst_closure_dump tools/tests/data/sst_closure_1d_cpp.csv
```
