/**
 * Guards the committed closure snapshot tools/tests/data/sst_closure_1d_cpp.csv, which the Python
 * 1D channel reference (tools/tests/test_sst_channel_1d.py) is cross-checked against: the
 * current SSTFrozenMeanModel must reproduce every stored output from the stored inputs. When the
 * closure changes on purpose, regenerate the snapshot with
 *   build/examples/sst_closure_dump tools/tests/data/sst_closure_1d_cpp.csv
 * and re-run the Python test (which then checks the Python closure against the new C++ one).
 */

#include <cmath>
#include <dgfem/turbulence/sst_frozen_mean_model.hpp>

#include <algorithm>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#ifndef DGFEM_REPO_ROOT
#error "DGFEM_REPO_ROOT must be defined (dgfem/tests/CMakeLists.txt)"
#endif

using namespace dgfem;

namespace {

std::vector<std::string> split(const std::string& line) {
    std::vector<std::string> out;
    std::stringstream ss(line);
    std::string item;
    while (std::getline(ss, item, ',')) {
        out.push_back(item);
    }
    return out;
}

SSTFrozenMeanState state_from(const std::map<std::string, double>& r, bool stress_form) {
    SSTFrozenMeanState st;
    st.density = r.at("rho");
    st.turbulent_kinetic_energy = r.at("k");
    st.specific_dissipation_rate = r.at("omega");
    st.molecular_viscosity = r.at("mu");
    st.wall_distance = r.at("d");
    st.vorticity = std::abs(r.at("dudy"));
    st.strain_rate = stress_form ? std::abs(r.at("dudy")) / std::sqrt(2.0) : 0.0;
    st.grad_turbulent_kinetic_energy = Vec2{0.0, r.at("dkdy")};
    st.grad_specific_dissipation_rate = Vec2{0.0, r.at("dwdy")};
    return st;
}

}  // namespace

TEST(SSTClosureSnapshotTest, CppClosureReproducesCommittedSnapshot) {
    const std::string path =
        std::string(DGFEM_REPO_ROOT) + "/tools/tests/data/sst_closure_1d_cpp.csv";
    std::ifstream in(path);
    ASSERT_TRUE(in.good()) << path;
    std::string line;
    std::vector<std::string> header;
    while (std::getline(in, line)) {
        if (!line.empty() && line[0] != '#') {
            header = split(line);
            break;
        }
    }
    ASSERT_GT(header.size(), 10u);

    const SSTFrozenMeanModel vm(SSTProductionForm::VORTICITY);
    const SSTFrozenMeanModel stress(SSTProductionForm::STRESS);
    int rows = 0;
    double max_rel = 0.0;
    while (std::getline(in, line)) {
        if (line.empty()) {
            continue;
        }
        const auto cols = split(line);
        ASSERT_EQ(cols.size(), header.size());
        std::map<std::string, double> r;
        for (std::size_t j = 2; j < cols.size(); ++j) {
            r[header[j]] = std::stod(cols[j]);
        }
        const auto e = vm.evaluate(state_from(r, false));
        const auto es = stress.evaluate(state_from(r, true));
        const auto& c = e.coefficients;
        const std::map<std::string, double> now = {
            {"k_bar", e.k_closure},
            {"F1", c.F1},
            {"F2", c.F2},
            {"sigma_k", c.sigma_k},
            {"sigma_w", c.sigma_omega},
            {"beta", c.beta},
            {"gamma", c.gamma},
            {"mu_t", c.turbulent_viscosity},
            {"P_raw", e.production_k_raw},
            {"P_k", e.sources.production_k},
            {"D_k", e.sources.destruction_k},
            {"P_w", e.sources.production_omega},
            {"D_w", e.sources.destruction_omega},
            {"CD_w", e.sources.cross_diffusion_omega},
            {"CD_kw", e.cross_diffusion_kw},
            {"production_limited", e.production_limited ? 1.0 : 0.0},
            {"k_clipped", e.k_clipped ? 1.0 : 0.0},
            {"P_raw_stress", es.production_k_raw},
            {"P_k_stress", es.sources.production_k},
            {"P_w_stress", es.sources.production_omega},
        };
        for (const auto& [name, value] : now) {
            const double ref = r.at(name);
            // %.17g round-trips doubles exactly; the slack only absorbs a different
            // floating-point contraction (FMA) between the build that wrote the snapshot
            // and this one.
            const double rel = std::abs(value - ref) / std::max(std::abs(ref), 1.0e-300);
            max_rel = std::max(max_rel, value == ref ? 0.0 : rel);
            EXPECT_TRUE(value == ref || rel < 1.0e-12)
                << "row " << cols[0] << " (" << cols[1] << ") " << name << ": now " << value
                << ", snapshot " << ref;
        }
        ++rows;
    }
    EXPECT_GT(rows, 600);
    RecordProperty("max_rel_diff", std::to_string(max_rel));
}
