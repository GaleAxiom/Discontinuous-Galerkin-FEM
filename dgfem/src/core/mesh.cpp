/**
 * @file mesh.cpp
 * @brief Implementation of DG mesh
 */

#include "dgfem/core/mesh.hpp"

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/core/space.hpp"

#include <algorithm>
#include <atomic>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>

namespace dgfem {

std::uint64_t DGMesh::next_generation() noexcept {
    static std::atomic<std::uint64_t> counter{0};
    return counter.fetch_add(1, std::memory_order_relaxed) + 1;
}

DGMesh::DGMesh(const DView2& vertices, const IView2& elements, const IView1& element_tags,
               const std::map<std::string, int>& boundary_tags,
               const std::map<int, std::vector<std::pair<int, int>>>& boundary_edges)
    : vertices_(vertices), elements_(elements), element_tags_(element_tags),
      boundary_tags_(boundary_tags), n_elements_(elements.extent(0)) {
    // Determine element type
    int n_nodes_per_elem = elements.extent(1);

    if (n_nodes_per_elem == 3) {
        element_type_ = "triangle";
        n_faces_per_elem_ = 3;
    } else if (n_nodes_per_elem == 4) {
        element_type_ = "quad";
        n_faces_per_elem_ = 4;
    } else {
        throw std::invalid_argument("Unknown element type with " +
                                    std::to_string(n_nodes_per_elem) + " vertices");
    }

    // Build connectivity
    build_face_connectivity();
    identify_boundary_faces(boundary_edges);

    // Build node-to-element mapping
    for (int i = 0; i < n_elements_; ++i) {
        for (int j = 0; j < static_cast<int>(elements_.extent(1)); ++j) {
            int global_node_idx = elements_(i, j);
            node_to_elements_[global_node_idx].push_back({i, j});
        }
    }

    std::cout << "Created DGMesh with " << n_elements_ << " " << element_type_ << " elements and "
              << boundary_faces_.size() << " boundary faces" << std::endl;
}

void DGMesh::initialize_dg_space(std::shared_ptr<DGSpace> dg_space, int n_variables) {
    generation_ = next_generation();
    if (!dg_space) {
        throw std::invalid_argument("DG space cannot be null");
    }

    dg_space_ = dg_space;

    int n_basis = dg_space->get_basis()->get_n_basis();
    solution_ = std::make_shared<DGSolution>(n_elements_, n_basis, n_variables);

    // Compute element and face data
    element_data_.resize(n_elements_);
    face_data_.resize(n_elements_);

    // Serial on purpose: setup-only, and the body allocates Views (forbidden inside a Kokkos
    // parallel region -- deadlocks under OpenMP).
    for (int elem_id = 0; elem_id < n_elements_; ++elem_id) {
        // Get element vertices
        DView2 elem_vertices = get_element_vertices(elem_id);

        // Get face neighbors
        std::vector<std::pair<int, int>> neighbors = get_element_neighbors(elem_id);

        // Compute element data
        element_data_[elem_id] = dg_space_->compute_element_data(elem_vertices, neighbors);

        // Compute face data
        face_data_[elem_id].resize(n_faces_per_elem_);

        for (int face_id = 0; face_id < n_faces_per_elem_; ++face_id) {
            std::pair<int, int> neighbor = (face_id < static_cast<int>(neighbors.size()))
                                               ? neighbors[face_id]
                                               : std::make_pair(-1, -1);

            FaceData fd = dg_space_->compute_face_data(elem_vertices, face_id, neighbor);
            // phi/weights depend only on dg_space_ (already fully constructed --
            // precompute_basis_values() ran in its own constructor before this function was
            // ever called), not on anything computed later, so they're populated here directly
            // instead of lazily on first access (get_element_face_data used to do this via a
            // const_cast + find()-on-first-access, since a std::map could be extended after the
            // fact -- a struct's fields are all populated up front instead).
            const auto& phi_face_all = dg_space_->get_face_basis_values();
            if (face_id < static_cast<int>(phi_face_all.size())) {
                fd.phi = phi_face_all[face_id];
            }
            const auto& face_quad = dg_space_->get_face_quad();
            int n_quad = face_quad->weights.extent(0);
            DView2 weights_mat("weights", n_quad, 1);
            for (int q = 0; q < n_quad; ++q) {
                weights_mat(q, 0) = face_quad->weights[q];
            }
            fd.weights = weights_mat;

            face_data_[elem_id][face_id] = fd;
        }
    }

    std::cout << "Initialized DG space with order " << dg_space->get_order() << ", "
              << dg_space->get_basis()->get_n_basis() << " basis functions per element"
              << std::endl;

    // Build precomputed face connectivity for efficient assembly
    build_precomputed_faces();
}

std::vector<std::pair<int, int>> DGMesh::get_element_neighbors(int elem_id) const {
    if (elem_id < 0 || elem_id >= n_elements_) {
        throw std::out_of_range("Element index out of range");
    }

    std::vector<std::pair<int, int>> neighbors(n_faces_per_elem_);
    for (int face = 0; face < n_faces_per_elem_; ++face) {
        neighbors[face] = {face_neighbors_(elem_id, face * 2),
                           face_neighbors_(elem_id, face * 2 + 1)};
    }
    return neighbors;
}

DView2 DGMesh::get_element_vertices(int elem_id) const {
    const int n_verts = static_cast<int>(elements_.extent(1));
    DView2 verts("element_vertices", n_verts, 2);
    for (int i = 0; i < n_verts; ++i) {
        set_row2(verts, i, row2(vertices_, elements_(elem_id, i)));
    }
    return verts;
}

const ElementData& DGMesh::get_element_data(int elem_id) const {
    if (!dg_space_) {
        throw std::runtime_error("DG space not initialized");
    }
    if (elem_id < 0 || elem_id >= n_elements_) {
        throw std::out_of_range("Element index out of range");
    }
    return element_data_[elem_id];
}

const FaceData& DGMesh::get_element_face_data(int elem_id, int face_id) const {
    if (!dg_space_) {
        std::cerr << "ERROR [get_element_face_data]: DG space not initialized!" << std::endl;
        throw std::runtime_error("DG space not initialized");
    }
    if (elem_id < 0 || elem_id >= n_elements_) {
        throw std::out_of_range("Element index out of range");
    }
    if (face_id < 0 || face_id >= n_faces_per_elem_) {
        throw std::out_of_range("Face index out of range");
    }
    if (elem_id >= static_cast<int>(face_data_.size()) ||
        face_id >= static_cast<int>(face_data_[elem_id].size())) {
        throw std::out_of_range("face_data_ not properly sized");
    }

    return face_data_[elem_id][face_id];
}

void DGMesh::set_boundary_condition(std::string_view tag_name,
                                    std::shared_ptr<BoundaryCondition> bc) {
    generation_ = next_generation();
    std::string tag_str(tag_name);
    if (boundary_tags_.find(tag_str) == boundary_tags_.end()) {
        throw std::invalid_argument("Unknown boundary tag: " + tag_str);
    }
    boundary_conditions_[tag_str] = std::move(bc);
}

std::shared_ptr<BoundaryCondition> DGMesh::get_boundary_condition(int elem_id, int face_id) const {
    auto key = std::make_pair(elem_id, face_id);
    auto it = boundary_face_tags_.find(key);
    if (it == boundary_face_tags_.end()) {
        return nullptr;  // Not a boundary face
    }

    int tag = it->second;
    for (const auto& bt : boundary_tags_) {
        if (bt.second == tag) {
            auto bc_it = boundary_conditions_.find(bt.first);
            return (bc_it != boundary_conditions_.end()) ? bc_it->second : nullptr;
        }
    }
    return nullptr;
}

void DGMesh::set_boundary_condition_euler(std::string_view tag_name,
                                          std::shared_ptr<BoundaryConditionEuler> bc) {
    generation_ = next_generation();
    std::string tag_str(tag_name);
    if (boundary_tags_.find(tag_str) == boundary_tags_.end()) {
        throw std::invalid_argument("Unknown boundary tag: " + tag_str);
    }
    boundary_conditions_euler_[tag_str] = bc;

    // Update precomputed boundary face data
    for (auto& face_data : boundary_face_data_) {
        if (face_data.bc_tag == tag_str) {
            face_data.bc_euler = bc;
        }
    }
}

std::shared_ptr<BoundaryConditionEuler> DGMesh::get_boundary_condition_euler(int elem_id,
                                                                             int face_id) const {
    std::string tag_name = get_face_boundary_tag(elem_id, face_id);
    if (tag_name.empty()) {
        return nullptr;  // Not a boundary face
    }
    return get_boundary_condition_euler(tag_name);
}

std::shared_ptr<BoundaryConditionEuler>
DGMesh::get_boundary_condition_euler(std::string_view tag_name) const {
    std::string tag_str(tag_name);
    auto it = boundary_conditions_euler_.find(tag_str);
    if (it != boundary_conditions_euler_.end()) {
        return it->second;
    }
    return nullptr;
}

std::string DGMesh::get_face_boundary_tag(int elem_id, int face_id) const {
    auto key = std::make_pair(elem_id, face_id);

    // Check if already cached
    auto it = boundary_face_tag_names_.find(key);
    if (it != boundary_face_tag_names_.end()) {
        return it->second;
    }

    // Look up the tag ID
    auto tag_it = boundary_face_tags_.find(key);
    if (tag_it == boundary_face_tags_.end()) {
        return "";  // Not a boundary face
    }

    int tag_id = tag_it->second;

    // Find the tag name
    for (const auto& bt : boundary_tags_) {
        if (bt.second == tag_id) {
            // Cache the result
            const_cast<DGMesh*>(this)->boundary_face_tag_names_[key] = bt.first;
            return bt.first;
        }
    }

    return "";  // Tag ID not found in boundary_tags_
}

bool DGMesh::is_boundary_face(int elem_id, int face_id) const noexcept {
    return face_neighbors_(elem_id, face_id * 2) == -1;
}

void DGMesh::build_face_connectivity() {
    std::cout << "Building face connectivity..." << std::endl;
    face_neighbors_ = IView2("face_neighbors", n_elements_, n_faces_per_elem_ * 2);
    Kokkos::deep_copy(face_neighbors_, -1);

    std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> face_map;
    // Build face signature map
    for (int elem_id = 0; elem_id < n_elements_; ++elem_id) {
        if (elem_id % 500 == 0 && elem_id > 0) {
            std::cout << "  Processed " << elem_id << " / " << n_elements_ << " elements"
                      << std::endl;
        }
        for (int face_id = 0; face_id < n_faces_per_elem_; ++face_id) {
            // Get face vertices
            int v1, v2;
            if (element_type_ == "triangle") {
                v1 = elements_(elem_id, face_id);
                v2 = elements_(elem_id, (face_id + 1) % 3);
            } else {  // quad
                v1 = elements_(elem_id, face_id);
                v2 = elements_(elem_id, (face_id + 1) % 4);
            }

            // Create face signature (sorted)
            std::pair<int, int> face_sig =
                (v1 < v2) ? std::make_pair(v1, v2) : std::make_pair(v2, v1);
            face_map[face_sig].push_back({elem_id, face_id});
            face_to_vertices_[{elem_id, face_id}] = {v1, v2};
        }

        // Set up connectivity
        int interior_faces = 0;
        for (const auto& entry : face_map) {
            const auto& face_list = entry.second;
            if (face_list.size() == 2) {
                // Interior face
                interior_faces++;
                int elem1 = face_list[0].first, face1 = face_list[0].second;
                int elem2 = face_list[1].first, face2 = face_list[1].second;

                face_neighbors_(elem1, face1 * 2) = elem2;
                face_neighbors_(elem1, face1 * 2 + 1) = face2;
                face_neighbors_(elem2, face2 * 2) = elem1;
                face_neighbors_(elem2, face2 * 2 + 1) = face1;
            }
            // Boundary faces remain -1
        }
    }
}

void DGMesh::identify_boundary_faces(
    const std::map<int, std::vector<std::pair<int, int>>>& boundary_edges) {
    std::cout << "Identifying boundary faces..." << std::endl;
    std::cout << "  Found " << boundary_edges.size() << " boundary edges" << std::endl;

    boundary_faces_.clear();
    boundary_face_tags_.clear();

    // Create a map from a sorted vertex pair (face signature) to the boundary tag
    std::map<std::pair<int, int>, int> sig_to_tag;
    for (const auto& pair : boundary_edges) {
        int tag = pair.first;
        const auto& edges = pair.second;
        for (const auto& edge : edges) {
            std::pair<int, int> sig =
                (edge.first < edge.second) ? edge : std::make_pair(edge.second, edge.first);
            sig_to_tag[sig] = tag;
        }
    }

    // Identify all boundary faces and assign tags. Must run once, after sig_to_tag has been
    // populated from every boundary tag above -- this used to be nested inside the per-tag
    // loop, so the full element/face scan ran once per tag and appended duplicates each time
    // (e.g. 8 real boundary faces x 4 tags = 32 entries in boundary_faces_ for a rectangular
    // mesh).
    for (int elem_id = 0; elem_id < n_elements_; ++elem_id) {
        for (int face_id = 0; face_id < n_faces_per_elem_; ++face_id) {
            if (face_neighbors_(elem_id, face_id * 2) == -1) {
                boundary_faces_.push_back({elem_id, face_id});

                // Get face vertices to create a signature
                const auto& vertices = face_to_vertices_.at({elem_id, face_id});
                int v1 = vertices[0];
                int v2 = vertices[1];
                std::pair<int, int> face_sig =
                    (v1 < v2) ? std::make_pair(v1, v2) : std::make_pair(v2, v1);

                int tag = 0;  // Default tag if not found
                if (sig_to_tag.count(face_sig)) {
                    tag = sig_to_tag.at(face_sig);
                }
                boundary_face_tags_[{elem_id, face_id}] = tag;
            }
        }
    }
}

void DGMesh::build_precomputed_faces() {
    generation_ = next_generation();
    if (!dg_space_) {
        throw std::runtime_error("DG space must be initialized before building precomputed faces");
    }

    std::cout << "Building precomputed face connectivity..." << std::endl;

    interior_faces_.clear();
    boundary_face_data_.clear();

    // Track processed interior faces to avoid duplicates. Key on the (elem, face) pair of BOTH
    // sides, not just (elem_L, elem_R): with periodic pairing two elements can share more than
    // one face (e.g. a 2-cell-wide periodic mesh, where cells 0 and 1 meet at an ordinary face
    // AND across the periodic seam), and an element-pair key silently drops the second face.
    std::set<std::pair<std::pair<int, int>, std::pair<int, int>>> processed_interior_faces;

    // Process all faces
    for (int elem_L = 0; elem_L < n_elements_; ++elem_L) {
        auto neighbors = get_element_neighbors(elem_L);

        // Get element L vertices once
        DView2 vertices_L = get_element_vertices(elem_L);

        for (int face_L = 0; face_L < static_cast<int>(neighbors.size()); ++face_L) {
            int elem_R = neighbors[face_L].first;
            int face_R = neighbors[face_L].second;

            if (elem_R >= 0) {
                // Interior face - only process once
                // NOTE: not std::minmax -- it returns REFERENCES to its arguments, which here are
                // temporaries destroyed at the end of the full expression (dangling references,
                // undefined behaviour). It happened to work with clang/libc++ and collapsed almost
                // every key to one value with gcc/libstdc++ (2 interior faces instead of 1739).
                const std::pair<int, int> side_L{elem_L, face_L};
                const std::pair<int, int> side_R{elem_R, face_R};
                const std::pair<std::pair<int, int>, std::pair<int, int>> face_sig =
                    side_L < side_R ? std::make_pair(side_L, side_R)
                                    : std::make_pair(side_R, side_L);

                if (processed_interior_faces.find(face_sig) == processed_interior_faces.end()) {
                    processed_interior_faces.insert(face_sig);

                    FaceConnectivity fc;
                    fc.elem_L = elem_L;
                    fc.elem_R = elem_R;
                    fc.face_L = face_L;
                    fc.face_R = face_R;
                    fc.is_boundary = false;
                    fc.vertices_L = vertices_L;

                    // Get element R vertices
                    fc.vertices_R = get_element_vertices(elem_R);

                    // Compute and cache permutation
                    fc.permutation = dg_space_->compute_face_permutation(face_L, fc.vertices_L,
                                                                         face_R, fc.vertices_R);

                    interior_faces_.push_back(fc);
                }
            } else {
                // Boundary face
                FaceConnectivity fc;
                fc.elem_L = elem_L;
                fc.face_L = face_L;
                fc.is_boundary = true;
                fc.vertices_L = vertices_L;

                // Get boundary tag
                fc.bc_tag = get_face_boundary_tag(elem_L, face_L);

                // Note: BC pointer will be set when BCs are assigned
                fc.bc_euler = nullptr;

                boundary_face_data_.push_back(fc);
            }
        }
    }

    std::cout << "  Precomputed " << interior_faces_.size() << " interior faces and "
              << boundary_face_data_.size() << " boundary faces" << std::endl;
}

void DGMesh::set_periodic_boundaries(std::string_view tag_name_1, std::string_view tag_name_2) {
    generation_ = next_generation();
    std::string tag_str_1(tag_name_1);
    std::string tag_str_2(tag_name_2);

    // Verify both tags exist
    if (boundary_tags_.find(tag_str_1) == boundary_tags_.end()) {
        throw std::invalid_argument("Unknown boundary tag: " + tag_str_1);
    }
    if (boundary_tags_.find(tag_str_2) == boundary_tags_.end()) {
        throw std::invalid_argument("Unknown boundary tag: " + tag_str_2);
    }

    int tag_id_1 = boundary_tags_.at(tag_str_1);
    int tag_id_2 = boundary_tags_.at(tag_str_2);

    // Collect faces for each boundary
    std::vector<std::pair<int, int>> faces_1;
    std::vector<std::pair<int, int>> faces_2;

    for (const auto& [key, tag] : boundary_face_tags_) {
        if (tag == tag_id_1) {
            faces_1.push_back(key);
        } else if (tag == tag_id_2) {
            faces_2.push_back(key);
        }
    }

    if (faces_1.empty() || faces_2.empty()) {
        throw std::runtime_error(
            "Cannot set periodic boundaries: one or both boundaries have no faces");
    }

    std::cout << "Setting up periodic boundaries between '" << tag_str_1 << "' (" << faces_1.size()
              << " faces) and '" << tag_str_2 << "' (" << faces_2.size() << " faces) ..."
              << std::endl;

    // Match faces based on their positions
    // For a rectangular domain, we match faces with same y-coordinate for left/right
    // and same x-coordinate for top/bottom

    for (const auto& face_1 : faces_1) {
        int elem_1 = face_1.first;
        int local_face_1 = face_1.second;

        // Get face center for face_1
        const auto& verts_1 = face_to_vertices_.at(face_1);
        Vec2 center_1 = 0.5 * (row2(vertices_, verts_1[0]) + row2(vertices_, verts_1[1]));

        // Find matching face on boundary 2
        double min_dist = std::numeric_limits<double>::max();
        std::pair<int, int> best_match = {-1, -1};

        for (const auto& face_2 : faces_2) {
            const auto& verts_2 = face_to_vertices_.at(face_2);
            Vec2 center_2 = 0.5 * (row2(vertices_, verts_2[0]) + row2(vertices_, verts_2[1]));

            // For periodic boundaries, we match faces with similar transverse coordinate
            // Left-Right: match y-coordinates
            // Top-Bottom: match x-coordinates
            double dist;
            if (tag_str_1 == "Left" || tag_str_1 == "Right" || tag_str_2 == "Left" ||
                tag_str_2 == "Right") {
                dist = std::abs(center_1[1] - center_2[1]);
            } else {
                dist = std::abs(center_1[0] - center_2[0]);
            }

            if (dist < min_dist) {
                min_dist = dist;
                best_match = face_2;
            }
        }

        if (best_match.first >= 0) {
            // Set up periodic connection
            periodic_face_map_[face_1] = best_match;
            periodic_face_map_[best_match] = face_1;

            // Update face neighbors to point to periodic partner
            int elem_2 = best_match.first;
            int local_face_2 = best_match.second;

            face_neighbors_(elem_1, local_face_1 * 2) = elem_2;
            face_neighbors_(elem_1, local_face_1 * 2 + 1) = local_face_2;
            face_neighbors_(elem_2, local_face_2 * 2) = elem_1;
            face_neighbors_(elem_2, local_face_2 * 2 + 1) = local_face_1;
        }
    }

    std::cout << "  Set up " << periodic_face_map_.size() / 2 << " periodic face pairs"
              << std::endl;

    // Paired faces are now interior faces: drop them from the boundary face list too, so every
    // assembler that iterates get_boundary_faces() (TimeDependentWeakFormulation::assemble,
    // DGResidualAssembler, SSTFrozenMeanSolver) agrees with get_boundary_face_data() and never
    // applies a boundary flux on top of the interior flux across the periodic seam.
    std::erase_if(boundary_faces_, [this](const std::pair<int, int>& face) {
        return face_neighbors_(face.first, face.second * 2) != -1;
    });

    // Mark periodic boundary conditions
    Vec4 zero_vec{0.0, 0.0, 0.0, 0.0};
    auto periodic_bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::PERIODIC, zero_vec);
    boundary_conditions_euler_[tag_str_1] = periodic_bc;
    boundary_conditions_euler_[tag_str_2] = periodic_bc;

    // Rebuild precomputed faces if DG space is initialized
    if (dg_space_) {
        build_precomputed_faces();
    }
}

}  // namespace dgfem
