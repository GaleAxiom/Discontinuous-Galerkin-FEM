/**
 * @file sst_channel.cpp
 * @brief Bounded implicit SST channel driver for the W6 Re_tau=180/550 validation cases.
 *
 * The channel is [0, dx] x [0, 2 delta], periodic in x and no-slip/isothermal at both walls.
 * The streamwise body force is per unit volume and its f*u work is included by the coupled
 * residual.  The checked-in configuration intentionally keeps the default run short; production
 * profile studies should increase solver.max_steps only after the reference initialization and
 * residual history have been inspected.
 *
 * Usage: sst_channel [config.yaml] [output_dir]
 *
 * solver.method: implicit (default; solver.max_steps fixed-dt advance_implicit steps of
 * solver.dt) or ptc (PseudoTransientNewtonSolver, the W5b steady solver; mass-weighted
 * per-equation residual, exit status converged / floor / stagnated / max_steps / time_limit /
 * rejections). PTC options under solver: ptc_cfl0, ptc_cfl_growth_max, ptc_max_steps,
 * ptc_rel_tol (per-equation relative drop), ptc_jacobian_max_age, ptc_time_limit (s, checked
 * before each step), ptc_max_residual_growth. Per-step history: sst_channel_ptc_history.csv
 * (appended across restarts; step numbers are global). Live output, flushed after every accepted
 * step and at step 0: <output_dir>/live/history.csv (global_step + the history columns) and
 * live/profiles.csv (global_step + the profile columns, every solver.live_profile_every steps).
 * Restart: solver.restart_out writes the final state (+ <file>.ptc continuation data: next CFL,
 * trust factors, residual reference, equation scales); solver.restart_in starts from such a file
 * instead of the 1D reference projection. With ptc_jacobian_max_age = 1 a continued PTC solve
 * repeats the uninterrupted one bit for bit (the stagnation window restarts per segment).
 * The reference CSV is written by tools/sst_channel_1d.py --compressible and uses the columns
 * y, u, k, omega, rho, and T documented by that script.  The driver interpolates those fields
 * and L2-projects them into the p=2 DG space.
 *
 * The driver itself lives in sst_wall_flow_common.hpp (shared with sst_couette, W15).
 */

#include "sst_wall_flow_common.hpp"

int main(int argc, char** argv) {
    dgfem::sst_wall_flow::WallFlowCase channel;
    channel.default_config = DGFEM_EXAMPLE_CONFIG_DIR "/sst_channel_config.yaml";
    return dgfem::sst_wall_flow::run(argc, argv, channel);
}
