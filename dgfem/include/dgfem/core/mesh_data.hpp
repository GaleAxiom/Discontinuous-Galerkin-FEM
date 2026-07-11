/**
 * @file mesh_data.hpp
 * @brief Precomputed per-element/per-face geometric data, indexed by name instead of string key.
 *
 * Replaces the earlier std::map<std::string, DView2> representation: profiling showed the map's
 * O(log n) string-keyed lookups (hundreds of thousands of .at() calls per residual assembly, now
 * that Kokkos::View allocation churn is no longer the dominant cost) were a real, measurable
 * per-step cost. Both structs are built once per mesh (DGSpace::compute_element_data/
 * compute_face_data) and never mutated afterward, so plain named members are a strict
 * representation change, not a numerics change -- every field keeps its original DView2 shape
 * (including the (1,1)-view-for-a-scalar convention, e.g. length(0, 0)) so each call site's
 * .at("key") -> .key transform is mechanical.
 */
#pragma once

#include "dgfem/kokkos_math.hpp"

namespace dgfem {

struct ElementData {
    DView2 vertices;
    DView2 J_det_vol;
    DView2 dphi_dx_vol;
    DView2 quad_points_vol;
};

struct FaceData {
    DView2 normal;
    DView2 length;
    DView2 h_perp;
    DView2 quad_points;
    DView2 neighbor_elem;
    DView2 neighbor_face;
    DView2 is_boundary;
    DView2 dphi_dx_face;
    DView2 phi;
    DView2 weights;
};

}  // namespace dgfem
