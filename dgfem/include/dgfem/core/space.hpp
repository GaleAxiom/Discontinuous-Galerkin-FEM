/**
 * @file space.hpp
 * @brief DG space definition and element data computation
 */

#pragma once

#include "dgfem/basis/orthogonal.hpp"
#include "dgfem/core/mesh_data.hpp"
#include "dgfem/quadrature/factory.hpp"
#include "dgfem/reference/elements.hpp"
#include "dgfem/reference/mapping.hpp"

#include <memory>
#include <string>
#include <string_view>

namespace dgfem {

/**
 * @brief Main DG space class that combines all components
 */
class DGSpace {
public:
    /**
     * @param element_type "triangle" or "quad"
     * @param order Polynomial order
     * @param basis_override Optional explicit triangle basis selection for tests: "monomial"
     *        forces MonomialBasisTriangle, "dubiner" forces DubinerBasis, and "" (default)
     *        keeps the current production default behavior. Ignored for quads (only
     *        LegendreBasis is available there).
     */
    DGSpace(std::string_view element_type, int order, std::string_view basis_override = "");

    // Delete copy, default move
    DGSpace(const DGSpace&) = delete;
    DGSpace& operator=(const DGSpace&) = delete;
    DGSpace(DGSpace&&) noexcept = default;
    DGSpace& operator=(DGSpace&&) noexcept = default;

    /**
     * @brief Compute element data for physical element
     * @param vertices Physical element vertices
     * @param face_neighbors Neighbor information for each face
     * @return Element data dictionary
     */
    [[nodiscard]] ElementData
    compute_element_data(const DView2& vertices,
                         const std::vector<std::pair<int, int>>& face_neighbors = {}) const;

    /**
     * @brief Compute face data for element face
     */
    [[nodiscard]] FaceData compute_face_data(const DView2& vertices, int face_id,
                                             const std::pair<int, int>& neighbor_info = {-1,
                                                                                         -1}) const;

    /**
     * @brief Get precomputed basis values at volume quadrature points
     */
    [[nodiscard]] const DView2& get_volume_basis_values() const noexcept { return phi_vol_; }

    /**
     * @brief Get precomputed basis gradients at volume quadrature points
     */
    [[nodiscard]] const std::vector<DView2>& get_volume_basis_gradients() const noexcept {
        return dphi_vol_;
    }

    /**
     * @brief Get precomputed basis values at face quadrature points
     */
    [[nodiscard]] const std::vector<DView2>& get_face_basis_values() const noexcept {
        return phi_face_;
    }

    /**
     * @brief Compute face permutation for neighboring elements
     */
    [[nodiscard]] IView1 compute_face_permutation(int elem1_face, const DView2& elem1_vertices,
                                                  int elem2_face,
                                                  const DView2& elem2_vertices) const;

    /**
     * @brief Map 1D face quadrature point to reference element face
     */
    [[nodiscard]] Vec2 map_face_quad_point(int face_id, double s) const;

    // Getters
    [[nodiscard]] int get_order() const noexcept { return order_; }
    [[nodiscard]] int get_n_dofs() const noexcept { return basis_->get_n_basis(); }
    [[nodiscard]] const std::string& get_element_type() const noexcept { return element_type_; }
    [[nodiscard]] std::shared_ptr<ReferenceElement> get_ref_element() const noexcept {
        return ref_element_;
    }
    [[nodiscard]] std::shared_ptr<OrthogonalBasis> get_basis() const noexcept { return basis_; }
    [[nodiscard]] std::shared_ptr<QuadratureRule> get_volume_quad() const noexcept {
        return volume_quad_;
    }
    [[nodiscard]] std::shared_ptr<QuadratureRule> get_face_quad() const noexcept {
        return face_quad_;
    }
    [[nodiscard]] std::shared_ptr<GeometricMapping> get_mapping() const noexcept {
        return mapping_;
    }

private:
    int order_;
    std::string element_type_;

    // Components
    std::shared_ptr<ReferenceElement> ref_element_;
    std::shared_ptr<OrthogonalBasis> basis_;
    std::shared_ptr<QuadratureRule> volume_quad_;
    std::shared_ptr<QuadratureRule> face_quad_;
    std::shared_ptr<GeometricMapping> mapping_;

    // Precomputed basis values
    DView2 phi_vol_;                ///< Volume basis values
    std::vector<DView2> dphi_vol_;  ///< Volume basis gradients
    std::vector<DView2> phi_face_;  ///< Face basis values

    /**
     * @brief Precompute basis values at quadrature points
     */
    void precompute_basis_values();

    /**
     * @brief Create appropriate basis for element type
     */
    [[nodiscard]] std::shared_ptr<OrthogonalBasis>
    create_basis(std::string_view element_type, int order,
                 std::string_view basis_override = "") const;

    /**
     * @brief Create appropriate reference element
     */
    [[nodiscard]] std::shared_ptr<ReferenceElement>
    create_ref_element(std::string_view element_type) const;
};

}  // namespace dgfem