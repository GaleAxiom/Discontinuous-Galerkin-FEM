/**
 * @file state_transfer_test.cpp
 * @brief Mesh / order sequencing: L2 transfer of a modal DG state between meshes and orders.
 */

#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/state_transfer.hpp>

#include <array>
#include <map>
#include <memory>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

using namespace dgfem;
using state_transfer::ModalState;

namespace {

// Two distorted (non-parallelogram) quads, counter-clockwise.
const std::vector<Vec2> kCoarseVertices = {{0.0, 0.0}, {1.0, 0.15}, {2.1, 0.0},
                                           {0.1, 1.0}, {1.2, 1.1},  {2.0, 1.3}};
const std::vector<std::array<int, 4>> kCoarseQuads = {{0, 1, 4, 3}, {1, 2, 5, 4}};

Vec2 bilinear(const std::array<Vec2, 4>& v, double xi, double eta) {
    const double n[4] = {0.25 * (1 - xi) * (1 - eta), 0.25 * (1 + xi) * (1 - eta),
                         0.25 * (1 + xi) * (1 + eta), 0.25 * (1 - xi) * (1 + eta)};
    Vec2 x{0.0, 0.0};
    for (int i = 0; i < 4; ++i) {
        x[0] += n[i] * v[i][0];
        x[1] += n[i] * v[i][1];
    }
    return x;
}

/** Child element of a reference-space r x r refinement: parent id and sub-cell (a, b). */
struct Child {
    int parent;
    int a;
    int b;
};

struct RefinedMesh {
    std::shared_ptr<DGMesh> mesh;
    std::vector<Child> children;
    int r = 1;
};

/** Refines every coarse quad r x r in its reference coordinates, shifted by `shift`. */
RefinedMesh make_mesh(int r, int order, Vec2 shift = {0.0, 0.0}) {
    std::vector<Vec2> verts;
    std::map<std::pair<long long, long long>, int> ids;
    std::vector<std::array<int, 4>> quads;
    RefinedMesh out;
    out.r = r;
    auto vertex_id = [&](const Vec2& x) {
        const auto key = std::make_pair(std::llround(x[0] * 1e10), std::llround(x[1] * 1e10));
        const auto it = ids.find(key);
        if (it != ids.end()) {
            return it->second;
        }
        verts.push_back(x);
        ids[key] = static_cast<int>(verts.size()) - 1;
        return static_cast<int>(verts.size()) - 1;
    };
    for (int p = 0; p < static_cast<int>(kCoarseQuads.size()); ++p) {
        std::array<Vec2, 4> pv;
        for (int i = 0; i < 4; ++i) {
            pv[i] = kCoarseVertices[kCoarseQuads[p][i]] + shift;
        }
        for (int b = 0; b < r; ++b) {
            for (int a = 0; a < r; ++a) {
                const double x0 = -1.0 + 2.0 * a / r;
                const double x1 = -1.0 + 2.0 * (a + 1) / r;
                const double y0 = -1.0 + 2.0 * b / r;
                const double y1 = -1.0 + 2.0 * (b + 1) / r;
                quads.push_back({vertex_id(bilinear(pv, x0, y0)), vertex_id(bilinear(pv, x1, y0)),
                                 vertex_id(bilinear(pv, x1, y1)), vertex_id(bilinear(pv, x0, y1))});
                out.children.push_back({p, a, b});
            }
        }
    }
    DView2 vertices("vertices", verts.size(), 2);
    for (std::size_t i = 0; i < verts.size(); ++i) {
        set_row2(vertices, static_cast<int>(i), verts[i]);
    }
    IView2 elements("elements", quads.size(), 4);
    for (std::size_t e = 0; e < quads.size(); ++e) {
        for (int i = 0; i < 4; ++i) {
            elements(e, i) = quads[e][i];
        }
    }
    IView1 tags("tags", quads.size());
    out.mesh = std::make_shared<DGMesh>(vertices, elements, tags, std::map<std::string, int>{},
                                        std::map<int, std::vector<std::pair<int, int>>>{});
    out.mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order), 2);
    return out;
}

double evaluate(const DGMesh& mesh, const ModalState& s, int e, const Vec2& xi, int v) {
    const DView1 phi = mesh.get_dg_space()->get_basis()->evaluate(xi);
    double out = 0.0;
    for (int i = 0; i < static_cast<int>(phi.extent(0)); ++i) {
        out += phi[i] * s[static_cast<std::size_t>(e)](i, v);
    }
    return out;
}

ModalState random_state(const DGMesh& mesh, unsigned seed) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    const int n_basis = mesh.get_dg_space()->get_n_dofs();
    ModalState s;
    for (int e = 0; e < mesh.get_n_elements(); ++e) {
        DView2 c("c", n_basis, 2);
        for (int i = 0; i < n_basis; ++i) {
            c(i, 0) = dist(gen);
            c(i, 1) = dist(gen);
        }
        s.push_back(c);
    }
    return s;
}

const std::vector<Vec2> kProbe = {{-0.9, -0.7}, {0.3, -0.2}, {0.95, 0.8}, {-0.4, 0.6}, {0.0, 0.0}};

}  // namespace

// (a) Source field of order p_s on 2 distorted quads -> 2x2 reference refinement (8 quads) at
// p_t >= p_s: the source polynomial lies in the target space, so the transfer is exact.
TEST(StateTransfer, RefinedMeshHigherOrderIsExact) {
    for (const auto& [p_source, p_target] :
         std::vector<std::pair<int, int>>{{1, 1}, {2, 2}, {1, 3}}) {
        const RefinedMesh source = make_mesh(1, p_source);
        const RefinedMesh target = make_mesh(2, p_target);
        ASSERT_EQ(target.mesh->get_n_elements(), 8);
        const ModalState s = random_state(*source.mesh, 7);
        const ModalState t = state_transfer::transfer_state(*source.mesh, s, *target.mesh);
        ASSERT_EQ(static_cast<int>(t.size()), 8);
        ASSERT_EQ(static_cast<int>(t[0].extent(0)), (p_target + 1) * (p_target + 1));
        double max_err = 0.0;
        for (int e = 0; e < 8; ++e) {
            const Child c = target.children[static_cast<std::size_t>(e)];
            for (const Vec2& xi : kProbe) {
                // Child reference -> parent reference (affine, per axis).
                const Vec2 xp{-1.0 + (2.0 * c.a + xi[0] + 1.0) / target.r,
                              -1.0 + (2.0 * c.b + xi[1] + 1.0) / target.r};
                for (int v = 0; v < 2; ++v) {
                    max_err =
                        std::max(max_err, std::abs(evaluate(*target.mesh, t, e, xi, v) -
                                                   evaluate(*source.mesh, s, c.parent, xp, v)));
                }
            }
        }
        EXPECT_LT(max_err, 1e-12) << "p_source=" << p_source << " p_target=" << p_target;
    }
}

// (b) Same mesh, p = 1 -> p = 2 (same-element fast path): exact.
TEST(StateTransfer, SameMeshOrderElevationIsExact) {
    const RefinedMesh source = make_mesh(2, 1);
    const RefinedMesh target = make_mesh(2, 2);
    const ModalState s = random_state(*source.mesh, 11);
    const ModalState t = state_transfer::transfer_state(*source.mesh, s, *target.mesh);
    double max_err = 0.0;
    for (int e = 0; e < source.mesh->get_n_elements(); ++e) {
        for (const Vec2& xi : kProbe) {
            for (int v = 0; v < 2; ++v) {
                max_err = std::max(max_err, std::abs(evaluate(*target.mesh, t, e, xi, v) -
                                                     evaluate(*source.mesh, s, e, xi, v)));
            }
        }
    }
    EXPECT_LT(max_err, 1e-12);
    // Round trip p = 2 -> p = 1 recovers the p = 1 coefficients (projection of a member).
    const ModalState back = state_transfer::transfer_state(*target.mesh, t, *source.mesh);
    for (int e = 0; e < source.mesh->get_n_elements(); ++e) {
        for (int i = 0; i < 4; ++i) {
            EXPECT_NEAR(back[e](i, 0), s[e](i, 0), 1e-12);
        }
    }
}

// (c) Smooth non-polynomial field: p = 1 source on refinements 1, 2, 4 transferred to a fixed
// fine p = 2 target; the error against the exact field decreases at ~O(h^2).
TEST(StateTransfer, SmoothFieldConvergesWithSourceRefinement) {
    const auto f = [](const Vec2& x) { return std::sin(2.0 * x[0]) * std::cos(3.0 * x[1]); };
    const RefinedMesh target = make_mesh(8, 2);
    const auto& w = target.mesh->get_dg_space()->get_volume_quad()->weights;
    const DView2& phi = target.mesh->get_dg_space()->get_volume_basis_values();
    std::vector<double> errors;
    for (int r : {1, 2, 4}) {
        const RefinedMesh source = make_mesh(r, 1);
        ModalState s;
        for (int e = 0; e < source.mesh->get_n_elements(); ++e) {
            s.push_back(state_transfer::project_element(
                *source.mesh, e, 2, [&](const Vec2& x, double* out) { out[0] = out[1] = f(x); }));
        }
        const ModalState t = state_transfer::transfer_state(*source.mesh, s, *target.mesh);
        double err2 = 0.0;
        for (int e = 0; e < target.mesh->get_n_elements(); ++e) {
            const auto& el = target.mesh->get_element_data(e);
            for (int q = 0; q < static_cast<int>(w.extent(0)); ++q) {
                double u = 0.0;
                for (int i = 0; i < static_cast<int>(phi.extent(1)); ++i) {
                    u += phi(q, i) * t[e](i, 0);
                }
                const double d = u - f(row2(el.quad_points_vol, q));
                err2 += w[q] * std::abs(el.J_det_vol(q, 0)) * d * d;
            }
        }
        errors.push_back(std::sqrt(err2));
    }
    EXPECT_LT(errors[1], errors[0] / 2.5);
    EXPECT_LT(errors[2], errors[1] / 2.5);
}

// (d) Target point outside the source mesh -> throws.
TEST(StateTransfer, PointOutsideSourceThrows) {
    const RefinedMesh source = make_mesh(1, 1);
    const RefinedMesh target = make_mesh(1, 1, Vec2{0.5, 0.0});
    const ModalState s = random_state(*source.mesh, 3);
    EXPECT_THROW((void)state_transfer::transfer_state(*source.mesh, s, *target.mesh),
                 std::out_of_range);
}
