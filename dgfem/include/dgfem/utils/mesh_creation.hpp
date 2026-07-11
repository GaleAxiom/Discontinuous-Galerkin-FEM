/**
 * @file mesh_creation.hpp
 * @brief GMSH mesh creation utilities for DGFEM
 */

#pragma once

#include "dgfem/kokkos_math.hpp"

#include <optional>

#include <map>
#include <memory>
#include <string>
#include <string_view>

namespace dgfem {

// Forward declarations
class DGMesh;

/**
 * @brief Wall-normal (y-direction) mesh grading for create_rectangular_mesh/setup_rectangular_
 * geometry, applied via GMSH's transfinite-curve mesh types on the Left/Right (vertical) curves
 * -- the number of y-divisions stays exactly ny = (ymax-ymin)/dx (unchanged), only their
 * distribution changes, so this is purely a clustering re-distribution, not a resolution
 * increase in disguise.
 */
enum class MeshGrading {
    Uniform,              ///< Equal spacing (existing behavior, the default everywhere)
    ProgressionToBottom,  ///< Geometric clustering toward ymin only (one no-slip wall at the
                          ///< bottom, e.g. a flat-plate boundary layer)
    BilateralBump         ///< Geometric clustering toward BOTH ymin and ymax (two no-slip walls,
                          ///< e.g. channel flow), coarsest at the mid-height
};

/**
 * @brief GMSH mesh creation utilities
 */
class MeshCreator {
public:
    /**
     * @brief Create a simple rectangular mesh using GMSH
     * @param dx Target mesh size
     * @param use_triangles If true, use triangles; otherwise quads
     * @param xmin Left boundary
     * @param xmax Right boundary
     * @param ymin Bottom boundary
     * @param ymax Top boundary
     * @param y_grading Wall-normal clustering mode (default: uniform, existing behavior)
     * @param y_grading_coef Clustering strength for non-uniform y_grading (ratio of the
     * largest to smallest transfinite-curve segment along the graded curve; 1.0 = uniform,
     * larger = more aggressive clustering). Ignored when y_grading is Uniform.
     * @return Shared pointer to created DGMesh
     */
    [[nodiscard]] static std::shared_ptr<DGMesh>
    create_rectangular_mesh(double dx = 0.5, bool use_triangles = true, double xmin = 0.0,
                            double xmax = 1.0, double ymin = 0.0, double ymax = 1.0,
                            MeshGrading y_grading = MeshGrading::Uniform,
                            double y_grading_coef = 1.0);

    /**
     * @brief Create a mesh for Euler equations (larger domain)
     * @param xmin Left boundary
     * @param xmax Right boundary
     * @param ymin Bottom boundary
     * @param ymax Top boundary
     * @param dx Target mesh size
     * @param use_triangles If true, use triangles; otherwise quads
     * @return Shared pointer to created DGMesh
     */
    [[nodiscard]] static std::shared_ptr<DGMesh>
    create_euler_mesh(double xmin = -5.0, double xmax = 5.0, double ymin = -5.0, double ymax = 5.0,
                      double dx = 0.2, bool use_triangles = false);

    /**
     * @brief Create a channel mesh with a cylindrical obstacle, suitable for von Kármán vortex
     * street simulations
     * @param length Channel length in the streamwise direction
     * @param height Channel height in the cross-stream direction
     * @param radius Cylinder radius
     * @param center Cylinder center position
     * @param dx_channel Target mesh size away from the cylinder
     * @param dx_cylinder Target mesh size on and near the cylinder boundary
     * @param use_triangles Generate triangles (default) or recombined quads
     * @return Shared pointer to created DGMesh
     */
    [[nodiscard]] static std::shared_ptr<DGMesh>
    create_cylinder_channel_mesh(double length = 2.2, double height = 0.41, double radius = 0.05,
                                 const Vec2& center = Vec2{0.2, 0.2}, double dx_channel = 0.08,
                                 double dx_cylinder = 0.02, bool use_triangles = true);

    /**
     * @brief Create a flat-plate-with-leading-edge mesh: a solid no-slip wall spanning only
     * [x_le, x_te] along y=0, with symmetry (inviscid slip) regions immediately upstream
     * ([xmin, x_le]) and downstream ([x_te, xmax]) of it on the SAME y=0 edge -- the standard
     * NASA Turbulence Modeling Resource 2D zero-pressure-gradient flat-plate topology (see
     * https://tmbwg.github.io/turbmodels/flatplate.html), as opposed to
     * create_rectangular_mesh's single uniform-type bottom edge. Six boundary tags are produced:
     * "UpstreamSymmetry", "Wall", "DownstreamSymmetry" (all on y=0, left to right), "Right",
     * "Top", "Left" (matching create_rectangular_mesh's naming for the other three sides).
     * @param x_le Leading edge x-coordinate (wall starts here)
     * @param x_te Trailing edge x-coordinate (wall ends here)
     * @param xmin Domain left boundary (upstream of the leading edge)
     * @param xmax Domain right boundary (downstream of the trailing edge)
     * @param ymax Domain height (ymin is always 0, the plate/symmetry plane)
     * @param dx_upstream Target streamwise element size over [xmin, x_le]
     * @param dx_wall Target streamwise element size over [x_le, x_te] (the wall itself)
     * @param dx_downstream Target streamwise element size over [x_te, xmax]
     * @param n_y Number of wall-normal (y-direction) element divisions
     * @param y_grading_coef Wall-normal "Progression" clustering ratio toward y=0 (largest to
     * smallest cell height ratio across the graded curve; 1.0 = uniform, larger = more
     * aggressive clustering toward the wall) -- same convention as create_rectangular_mesh's
     * MeshGrading::ProgressionToBottom.
     * @return Shared pointer to created DGMesh
     */
    [[nodiscard]] static std::shared_ptr<DGMesh>
    create_flat_plate_leading_edge_mesh(double x_le, double x_te, double xmin, double xmax,
                                        double ymax, double dx_upstream, double dx_wall,
                                        double dx_downstream, int n_y, double y_grading_coef);

    /**
     * @brief Create DGMesh from current GMSH model
     * @return Shared pointer to created DGMesh
     */
    [[nodiscard]] static std::shared_ptr<DGMesh> create_dg_mesh_from_gmsh();

    /**
     * @brief Initialize GMSH (must be called before mesh creation)
     */
    static void initialize_gmsh();

    /**
     * @brief Finalize GMSH (should be called after mesh creation)
     */
    static void finalize_gmsh();

private:
    /**
     * @brief Extract mesh data from GMSH
     */
    static void extract_mesh_data(DView2& vertices, IView2& elements, IView1& element_tags,
                                  std::map<std::string, int>& boundary_tags,
                                  std::map<int, std::vector<std::pair<int, int>>>& boundary_edges);

    /**
     * @brief Set up rectangular geometry in GMSH
     */
    static void setup_rectangular_geometry(double xmin, double xmax, double ymin, double ymax,
                                           double dx, bool use_triangles = false,
                                           MeshGrading y_grading = MeshGrading::Uniform,
                                           double y_grading_coef = 1.0);

    /**
     * @brief Set up the flat-plate-with-leading-edge geometry (see
     * create_flat_plate_leading_edge_mesh) in GMSH -- always quads/transfinite, no triangle
     * option (this topology's 6-curve transfinite surface only makes sense as a structured
     * quad mesh).
     */
    static void setup_flat_plate_leading_edge_geometry(double x_le, double x_te, double xmin,
                                                       double xmax, double ymax, double dx_upstream,
                                                       double dx_wall, double dx_downstream,
                                                       int n_y, double y_grading_coef);

    /**
     * @brief Configure mesh generation (triangles vs quads)
     */
    static void configure_mesh_generation(bool use_triangles);
};

/**
 * @brief Find reference coordinates for physical point (Newton iteration)
 * @param x_phys Physical coordinates
 * @param vertices Element vertices
 * @param element_type Element type ("triangle" or "quad")
 * @param tol Tolerance for convergence
 * @param max_iter Maximum iterations
 * @return Reference coordinates
 */
[[nodiscard]] std::optional<Vec2> find_reference_coords(const Vec2& x_phys, const DView2& vertices,
                                                        std::string_view element_type,
                                                        double tol = 1e-10, int max_iter = 20);

}  // namespace dgfem