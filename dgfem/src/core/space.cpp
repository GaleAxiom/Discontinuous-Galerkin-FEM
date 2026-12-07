/**
 * @file space.cpp
 * @brief Implementation of DG space
 */

#include "dgfem/core/space.hpp"

#include "dgfem/basis/dubiner.hpp"
#include "dgfem/basis/legendre.hpp"
#include "dgfem/basis/monomial.hpp"

#include <cmath>
#include <cstdlib>

#include <iostream>
#include <sstream>
#include <stdexcept>

namespace dgfem {

namespace {
// Wrap a single scalar as a (1,1) DView2, matching how Eigen::VectorXd::Constant(1, v)
// used to represent a single-value "vector" entry in a map<string, MatrixXd>.
DView2 scalar_view(const char* label, double value) {
    DView2 v(label, 1, 1);
    v(0, 0) = value;
    return v;
}
}  // namespace

namespace {
int quad_extra_points() {
    const char* env = std::getenv("DGFEM_QUAD_EXTRA");
    if (env == nullptr) {
        return 0;
    }
    const int extra = std::atoi(env);
    const int result = extra > 0 ? extra : 0;
    if (result > 0) {
        // One line per process (thread-safe static init): the quadrature is non-default.
        static const bool logged = [result] {
            std::cout << "[dgfem] DGFEM_QUAD_EXTRA=" << result << ": using " << result
                      << " extra quadrature point(s) per direction\n";
            return true;
        }();
        (void)logged;
    }
    return result;
}
}  // namespace

DGSpace::DGSpace(std::string_view element_type, int order, std::string_view basis_override)
    : order_(order), element_type_(element_type) {
    if (order < 1 || order > 10) {
        std::ostringstream oss;
        oss << "Element order must be between 1 and 10, got: " << order;
        throw std::invalid_argument(oss.str());
    }

    std::cout << "Initializing DG space: " << element_type_ << " elements, order " << order
              << std::endl;

    // Create components
    ref_element_ = create_ref_element(element_type_);
    basis_ = create_basis(element_type_, order, basis_override);
    mapping_ = std::make_shared<GeometricMapping>(ref_element_);

    // Create quadrature rules
    if (element_type == "triangle") {
        // Rule must be exact for polynomials of degree 2*p for the mass matrix.
        // (Stiffness matrix needs 2*(p-1) but mass matrix needs 2*p)
        int quad_order = 2 * order;
        volume_quad_ = QuadratureFactory::triangle_rule(quad_order);

        // N points integrate up to degree 2N-1. We need to integrate up to 2*p.
        // 2N-1 >= 2p  => N >= p + 0.5 => N = p+1
        int face_points = order + 1;
        face_quad_ = QuadratureFactory::gauss_legendre_1d(face_points);
    } else if (element_type == "quad") {
        // For tensor product elements, we need p+1 points in each direction.
        // Optional over-integration for nonlinear (RANS) fluxes: DGFEM_QUAD_EXTRA extra Gauss
        // points per direction (default 0 = p+1, exact for the mass matrix). W32: tests whether
        // aliasing drives the p>=2 growth at the flat-plate leading-edge singularity.
        const int quad_extra = quad_extra_points();
        int quad_points_1d = order + 1 + quad_extra;
        volume_quad_ = QuadratureFactory::gauss_legendre_quad(quad_points_1d);

        // Face rule is the same as for triangles.
        int face_points = order + 1 + quad_extra;
        face_quad_ = QuadratureFactory::gauss_legendre_1d(face_points);
    } else {
        std::ostringstream oss;
        oss << "Unknown element type: " << element_type_;
        throw std::invalid_argument(oss.str());
    }

    std::cout << "  Basis functions: " << basis_->get_n_basis() << std::endl;
    std::cout << "  Volume quad points: " << volume_quad_->size() << std::endl;
    std::cout << "  Face quad points: " << face_quad_->size() << std::endl;

    // Precompute basis values
    precompute_basis_values();
}

ElementData
DGSpace::compute_element_data(const DView2& vertices,
                              const std::vector<std::pair<int, int>>& /*face_neighbors*/) const {
    ElementData data;

    int n_vol_quad = volume_quad_->size();
    int n_basis = basis_->get_n_basis();

    // Storage for Jacobian determinants and transformed gradients
    DView2 J_det_vol("J_det_vol", n_vol_quad, 1);
    DView2 dphi_dx_vol("dphi_dx_vol", n_vol_quad * n_basis, 2);
    // Physical coordinates of each volume quadrature point -- needed by any volume source term
    // that depends on true geometric position rather than a single per-element average (e.g.
    // a local target evaluated at its ACTUAL local y instead of the cell's
    // one element-local distance value, which is exact at the centroid only). MappingData
    // already computes this (x_phys); it just wasn't previously threaded out of this function.
    DView2 quad_points_vol("quad_points_vol", n_vol_quad, 2);

    // Compute at each volume quadrature point (independent across q, writes disjoint
    // rows of J_det_vol/dphi_dx_vol/quad_points_vol).
    // Serial on purpose: setup-only, and the body allocates Views (Kokkos forbids that inside
    // a parallel region -- deadlocks under OpenMP).
    for (int q = 0; q < n_vol_quad; ++q) {
        Vec2 xi = row2(volume_quad_->points, q);

        // Compute mapping
        MappingData mapping_data = mapping_->compute_mapping(vertices, xi);
        J_det_vol(q, 0) = mapping_data.J_T_det;
        set_row2(quad_points_vol, q, mapping_data.x_phys);

        // Transform basis gradients
        for (int i = 0; i < n_basis; ++i) {
            Vec2 grad_ref = row2(dphi_vol_[q], i);
            Vec2 grad_phys = mapping_data.dxi_dx.apply(grad_ref);
            set_row2(dphi_dx_vol, q * n_basis + i, grad_phys);
        }
    }

    data.vertices = vertices;
    data.J_det_vol = J_det_vol;
    data.dphi_dx_vol = dphi_dx_vol;
    data.quad_points_vol = quad_points_vol;

    return data;
}

FaceData DGSpace::compute_face_data(const DView2& vertices, int face_id,
                                    const std::pair<int, int>& neighbor_info) const {
    FaceData data;

    // Get face vertex indices
    auto [v1_idx, v2_idx] = ref_element_->edge_vertices(face_id);

    Vec2 v1 = row2(vertices, v1_idx);
    Vec2 v2 = row2(vertices, v2_idx);

    // Compute face properties
    Vec2 tangent = v2 - v1;
    double edge_length = norm(tangent);

    if (edge_length < 1e-14) {
        throw std::runtime_error("Degenerate edge detected");
    }

    // Compute normal: rotate tangent 90 degrees clockwise (right-hand rule for outward normal)
    // normal = (tangent_y, -tangent_x)
    Vec2 normal{tangent[1], -tangent[0]};
    normal /= edge_length;

    // Ensure outward normal by checking against centroid
    Vec2 centroid{0.0, 0.0};
    for (int i = 0; i < static_cast<int>(vertices.extent(0)); ++i) {
        centroid += row2(vertices, i);
    }
    centroid /= static_cast<double>(vertices.extent(0));
    Vec2 edge_midpoint = 0.5 * (v1 + v2);
    Vec2 from_centroid_to_edge = edge_midpoint - centroid;

    // The outward normal should point AWAY from the centroid
    // If dot product is negative, the normal points inward, so flip it
    if (dot(normal, from_centroid_to_edge) < 0) {
        normal = -normal;
    }

    // Compute quadrature points on face
    int n_face_quad = face_quad_->size();
    DView2 quad_points("quad_points", n_face_quad, 2);
    int n_basis = basis_->get_n_basis();
    DView2 dphi_dx_face("dphi_dx_face", n_face_quad * n_basis, 2);

    for (int q = 0; q < n_face_quad; ++q) {
        double s = face_quad_->points(q, 0);  // 1D quadrature point in [-1, 1]
        double t = 0.5 * (s + 1.0);           // Map to [0, 1]
        set_row2(quad_points, q, (1.0 - t) * v1 + t * v2);

        Vec2 xi_face = map_face_quad_point(face_id, s);
        auto mapping_data = mapping_->compute_mapping(vertices, xi_face);
        DView2 dphi_dxi = basis_->evaluate_gradient(xi_face);
        for (int i = 0; i < n_basis; ++i) {
            Vec2 grad_ref_i = row2(dphi_dxi, i);
            Vec2 grad_phys = mapping_data.dxi_dx.apply(grad_ref_i);
            set_row2(dphi_dx_face, q * n_basis + i, grad_phys);
        }
    }

    // Element measure via the shoelace formula (vertices are stored in consistent winding
    // order), for the shape-robust SIPG penalty length scale below.
    double elem_area = 0.0;
    const int n_poly = static_cast<int>(vertices.extent(0));
    for (int i = 0; i < n_poly; ++i) {
        const int j = (i + 1) % n_poly;
        elem_area += vertices(i, 0) * vertices(j, 1) - vertices(j, 0) * vertices(i, 1);
    }
    elem_area = 0.5 * std::abs(elem_area);

    // Store face data
    DView2 normal_view("normal", 2, 1);
    normal_view(0, 0) = normal[0];
    normal_view(1, 0) = normal[1];
    data.normal = normal_view;
    data.length = scalar_view("length", edge_length);
    // Shape-robust SIPG penalty length scale: h_perp = |element| / |face|, the element's extent
    // PERPENDICULAR to this face. Equal to the edge length for squares/uniform quads (so this
    // changes nothing on isotropic structured meshes), but very different from it on anisotropic
    // cells: a graded near-wall quad of size dx x dy (dy << dx) has h_perp = dy for its long
    // wall-parallel faces, and the SIPG coercivity requirement sigma >~ mu*(p+1)^2/h_perp scales
    // with that PERPENDICULAR extent, not the face's own length -- using the face length there
    // under-penalizes wall-normal diffusion by the full aspect ratio (confirmed: ~15x on the
    // graded flat-plate mesh, the enforcement-deficit driver of its near-wall omega collapsing
    // ~50x below the Wilcox wall value).
    // Triangle height-from-an-edge is 2*Area/edge (Area = 0.5*base*height), not Area/edge --
    // Area/edge is only the perpendicular extent for a rectangle/parallelogram-like quad. Using
    // the quad formula unconditionally under-computed h_perp by exactly 2x on triangle meshes
    // (confirmed: NavierStokesWeakFormulationTest.ShearFlowBoundaryFaceResidualMatchesAnalytic
    // and WallMomentumFluxDiagnosticMatchesHandDerivedConsistencyAndPenalty both regressed with
    // computed values exactly 2x their hand-derived expected values before this fix).
    const double shape_factor = (n_poly == 3) ? 2.0 : 1.0;
    data.h_perp = scalar_view("h_perp", shape_factor * elem_area / edge_length);
    data.quad_points = quad_points;
    data.neighbor_elem = scalar_view("neighbor_elem", neighbor_info.first);
    data.neighbor_face = scalar_view("neighbor_face", neighbor_info.second);
    data.is_boundary = scalar_view("is_boundary", (neighbor_info.first < 0) ? 1.0 : 0.0);
    data.dphi_dx_face = dphi_dx_face;

    return data;
}

IView1 DGSpace::compute_face_permutation(int elem1_face, const DView2& elem1_vertices,
                                         int elem2_face, const DView2& elem2_vertices) const {
    // Get face vertices
    auto [v1_1, v1_2] = ref_element_->edge_vertices(elem1_face);
    auto [v2_1, v2_2] = ref_element_->edge_vertices(elem2_face);

    Vec2 edge1_v1 = row2(elem1_vertices, v1_1);
    Vec2 edge1_v2 = row2(elem1_vertices, v1_2);
    Vec2 edge2_v1 = row2(elem2_vertices, v2_1);
    Vec2 edge2_v2 = row2(elem2_vertices, v2_2);

    double tol = 1e-10;
    int n_quad = face_quad_->size();

    // Compute edge tangent vectors
    Vec2 tangent1 = edge1_v2 - edge1_v1;
    Vec2 tangent2 = edge2_v2 - edge2_v1;

    // Check if edges are oriented in opposite directions
    // First check geometric coincidence (for non-periodic faces)
    bool vertices_match_reversed =
        norm(edge1_v1 - edge2_v2) < tol && norm(edge1_v2 - edge2_v1) < tol;
    bool vertices_match_same = norm(edge1_v1 - edge2_v1) < tol && norm(edge1_v2 - edge2_v2) < tol;

    bool reverse_orientation = false;

    if (vertices_match_reversed || vertices_match_same) {
        // Non-periodic case: use geometric vertex matching
        reverse_orientation = vertices_match_reversed;
    } else {
        // Periodic case: edges are geometrically far apart
        // Check if tangent vectors point in opposite directions
        // For periodic boundaries, tangents should be parallel or anti-parallel
        tangent1 = normalized(tangent1);
        tangent2 = normalized(tangent2);
        double dot_product = dot(tangent1, tangent2);

        // If dot product is negative, edges point in opposite directions
        reverse_orientation = (dot_product < 0.0);
    }

    IView1 perm("face_permutation", n_quad);
    if (reverse_orientation) {
        // Reverse order
        for (int i = 0; i < n_quad; ++i) {
            perm[i] = n_quad - 1 - i;
        }
    } else {
        // Same order
        for (int i = 0; i < n_quad; ++i) {
            perm[i] = i;
        }
    }
    return perm;
}

void DGSpace::precompute_basis_values() {
    int n_vol_quad = volume_quad_->size();
    int n_face_quad = face_quad_->size();
    int n_basis = basis_->get_n_basis();
    int n_faces = ref_element_->get_n_edges();

    // Volume basis values and gradients (independent across q).
    phi_vol_ = DView2("phi_vol", n_vol_quad, n_basis);
    dphi_vol_.resize(n_vol_quad);

    // Serial on purpose: setup-only; basis evaluate() allocates Views, which is forbidden
    // inside a Kokkos parallel region (deadlocks under OpenMP).
    for (int q = 0; q < n_vol_quad; ++q) {
        Vec2 xi = row2(volume_quad_->points, q);
        DView1 phi_q = basis_->evaluate(xi);
        for (int i = 0; i < n_basis; ++i) {
            phi_vol_(q, i) = phi_q[i];
        }
        dphi_vol_[q] = basis_->evaluate_gradient(xi);
    }

    // Face basis values.
    phi_face_.resize(n_faces);
    for (int face = 0; face < n_faces; ++face) {
        phi_face_[face] = DView2("phi_face", n_face_quad, n_basis);
    }

    // Serial on purpose (setup-only; evaluate() allocates Views).
    for (int face = 0; face < n_faces; ++face) {
        for (int q = 0; q < n_face_quad; ++q) {
            double s = face_quad_->points(q, 0);
            Vec2 xi_face = map_face_quad_point(face, s);
            DView1 phi_q = basis_->evaluate(xi_face);
            for (int i = 0; i < n_basis; ++i) {
                phi_face_[face](q, i) = phi_q[i];
            }
        }
    }
}

Vec2 DGSpace::map_face_quad_point(int face_id, double s) const {
    if (element_type_ == "triangle") {
        double t = 0.5 * (s + 1.0);  // Map [-1,1] to [0,1]
        switch (face_id) {
        case 0:
            return Vec2{t, 0.0};  // Bottom edge
        case 1:
            return Vec2{1.0 - t, t};  // Diagonal edge
        case 2:
            return Vec2{0.0, 1.0 - t};  // Left edge
        default:
            throw std::out_of_range("Invalid face for triangle");
        }
    } else if (element_type_ == "quad") {
        switch (face_id) {
        case 0:
            return Vec2{s, -1.0};  // Bottom edge
        case 1:
            return Vec2{1.0, s};  // Right edge
        case 2:
            return Vec2{-s, 1.0};  // Top edge (note -s)
        case 3:
            return Vec2{-1.0, -s};  // Left edge (note -s)
        default:
            throw std::out_of_range("Invalid face for quad");
        }
    } else {
        throw std::invalid_argument("Unknown element type");
    }
}

std::shared_ptr<OrthogonalBasis> DGSpace::create_basis(std::string_view element_type, int order,
                                                       std::string_view basis_override) const {
    if (element_type == "triangle") {
        // Orthogonal basis: raw monomials (x^i*y^j) are ill-conditioned at order >= 3 and were
        // confirmed to contribute to Euler/NS solver divergence at high order (see HANDOFF.md).
        if (basis_override == "monomial") {
            return std::make_shared<MonomialBasisTriangle>(order);
        } else if (basis_override.empty() || basis_override == "dubiner") {
            return std::make_shared<DubinerBasis>(order);
        } else {
            std::ostringstream oss;
            oss << "Unknown triangle basis_override: " << basis_override;
            throw std::invalid_argument(oss.str());
        }
    } else if (element_type == "quad") {
        return std::make_shared<LegendreBasis>(order);
    } else {
        std::ostringstream oss;
        oss << "Unknown element type: " << element_type;
        throw std::invalid_argument(oss.str());
    }
}

std::shared_ptr<ReferenceElement> DGSpace::create_ref_element(std::string_view element_type) const {
    if (element_type == "triangle") {
        return std::make_shared<ReferenceTriangle>();
    } else if (element_type == "quad") {
        return std::make_shared<ReferenceQuad>();
    } else {
        std::ostringstream oss;
        oss << "Unknown element type: " << element_type;
        throw std::invalid_argument(oss.str());
    }
}

}  // namespace dgfem
