/**
 * @file element_adjacency.cpp
 * @brief Element face-adjacency lists (see element_adjacency.hpp).
 */

#include "dgfem/solver/element_adjacency.hpp"

#include "dgfem/core/mesh.hpp"

#include <algorithm>

namespace dgfem {

std::vector<std::vector<int>> build_face_adjacency(const DGMesh& mesh) {
    std::vector<std::vector<int>> adjacency(mesh.get_n_elements());
    auto add = [&adjacency](int from, int to) {
        if (from == to || from < 0 || to < 0) {
            return;
        }
        std::vector<int>& list = adjacency[from];
        if (std::find(list.begin(), list.end(), to) == list.end()) {
            list.push_back(to);
        }
    };
    for (const auto& face : mesh.get_interior_faces()) {
        add(face.elem_L, face.elem_R);
        add(face.elem_R, face.elem_L);
    }
    return adjacency;
}

}  // namespace dgfem
