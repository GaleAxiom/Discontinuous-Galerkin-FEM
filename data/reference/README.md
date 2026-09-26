# Channel-flow DNS reference data (data only; no DNS is run in this project)

## `mkm1999_chan180_means.csv`

Mean streamwise velocity of plane turbulent channel flow at nominal Re_tau = 180
(actual Re_tau = 178.12, as stated in the original file header), 65 points from the wall to
the centreline.

- Source: R. D. Moser, J. Kim, N. N. Mansour, "Direct numerical simulation of turbulent
  channel flow up to Re_tau = 590", Physics of Fluids 11 (1999) 943-945,
  doi:10.1063/1.869966.
- Original file: `chan180.means` from
  https://turbulence.oden.utexas.edu/data/MKM/chan180/profiles/chan180.means
  (fetched 2026-07-09).
- Provenance in this repository: the table was embedded in
  `dgfem/src/diagnostics/dns_reference_data.cpp` and was removed in commit `952da26`
  ("remove: drop SA and k-omega turbulence support"). This CSV restores those rows verbatim
  from `git show 952da26^:dgfem/src/diagnostics/dns_reference_data.cpp`.
- Columns:
  - `y_plus`: y u_tau / nu
  - `u_plus`: U / u_tau
  - `dUplus_dy_over_h`: d(U/u_tau)/d(y/h) as tabulated, where h is the channel half-height.
    At the wall it equals Re_tau.

## Lee & Moser (2015) data: not in the repository history

The plan asks for Lee & Moser (2015) profiles:
M. Lee and R. D. Moser, "Direct numerical simulation of turbulent channel flow up to
Re_tau ≈ 5200", J. Fluid Mech. 774 (2015) 395-415, doi:10.1017/jfm.2015.268.
Data: https://turbulence.oden.utexas.edu/ (files `LM_Channel_0180_mean_prof.dat`,
`LM_Channel_0550_mean_prof.dat`, `LM_Channel_0550_vel_fluc_prof.dat`, ...).

None of these files, nor any Re_tau = 550 table or any k+ profile, exists anywhere in this
repository's history. Commit `952da26` removed only the MKM 1999 chan180 u+ table above.
To add Lee & Moser data, download the `.dat` files from the URL above into this directory
and keep this citation. `tools/sst_channel_1d_plots.py` picks up any `LM_Channel_*_mean_prof.dat`
and `LM_Channel_*_vel_fluc_prof.dat` placed here automatically.
