/**
 * @file sst_couette.cpp
 * @brief W15: turbulent plane Couette flow with the coupled SST solver.
 *
 * [0, dx] x [0, 2 delta], periodic in x, isothermal no-slip walls: bottom at rest, top moving at
 * U_w (read from the 1D reference header U_w_plus), no body force, no pressure gradient. Units as
 * the channel (rho_w = 1, u_tau = 1, mu = 1/Re_tau): the exact steady identity is a CONSTANT
 * total shear (mu+mu_t) du/dy = tau_w = 1 across the gap, and the two walls carry equal and
 * opposite tractions (both reported in the summary header). physics.mach is the wall Mach number
 * U_w/sqrt(gamma T_w). The reference CSV is written by tools/sst_couette_1d.py --compressible.
 *
 * Usage: sst_couette [config.yaml] [output_dir]. Solver, PTC, restart and live-output options
 * (live/history.csv, live/profiles.csv, live/switches.csv) are those of sst_channel; outputs are
 * sst_couette_{summary,profile,residual_history,ptc_history}.csv. The driver lives in
 * sst_wall_flow_common.hpp.
 */

#include "sst_wall_flow_common.hpp"

int main(int argc, char** argv) {
    dgfem::sst_wall_flow::WallFlowCase couette;
    couette.couette = true;
    couette.name = "sst_couette";
    couette.default_config = DGFEM_EXAMPLE_CONFIG_DIR "/sst_couette_config.yaml";
    couette.default_body_force = 0.0;
    return dgfem::sst_wall_flow::run(argc, argv, couette);
}
