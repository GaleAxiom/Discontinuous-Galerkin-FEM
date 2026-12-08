cmake_minimum_required(VERSION 3.10)

include(GoogleTest)

# Google Test should already be found in parent CMakeLists.txt
include_directories(${GTEST_INCLUDE_DIRS} .)

# Add test executable
add_executable(dgfem_tests
    main.cpp
    config/config_test.cpp
    basis/legendre_test.cpp
    basis/orthogonal_test.cpp
    basis/dubiner_test.cpp
    basis/monomial_test.cpp
    reference/mapping_test.cpp
    reference/elements_test.cpp
    reference/quad_test.cpp
    reference/face_integral_test.cpp
    quadrature/factory_test.cpp
    core/mesh_test.cpp
    core/space_test.cpp
    core/solution_test.cpp
    core/periodic_mesh_test.cpp
    solver/assembler_test.cpp
    solver/assembler_kokkos_kernel_test.cpp
    solver/weak_form_test.cpp
    solver/dg_solver_test.cpp
    solver/convergence_test.cpp
    solver/p_convergence_test.cpp
    solver/time_dependent_test.cpp
    solver/scalar_advection_diffusion_convergence_test.cpp
    solver/scalar_advection_inflow_test.cpp
    solver/laplace_orientation_test.cpp
    solver/navier_stokes_weak_formulation_test.cpp
    solver/navier_stokes_sipg_test.cpp
    solver/body_forced_navier_stokes_weak_formulation_test.cpp
    solver/shear_flow_accuracy_test.cpp
    solver/compressible_blasius_accuracy_test.cpp
    connectivity/neighbor_connectivity_test.cpp
    eigensystems/euler_eigensystem_test.cpp
    reconstruction/basis_mode_map_test.cpp
    reconstruction/troubled_cell_indicator_test.cpp
    reconstruction/reconstruction_technique_test.cpp
    reconstruction/compressible_dg_solver_limiter_test.cpp
    solver/sod_shock_tube_test.cpp
    solver/smooth_advection_limiter_test.cpp
    solver/solve_to_steady_state_test.cpp
    solver/pseudo_transient_newton_test.cpp
    solver/steady_convergence_test.cpp
    solver/compressible_transient_regression_test.cpp
    diagnostics/channel_flow_diagnostics_test.cpp
    time_integration/local_stability_rate_test.cpp
    time_integration/point_implicit_time_integrator_test.cpp
    time_integration/implicit_euler_newton_time_integrator_test.cpp
    time_integration/colored_fd_jacobian_test.cpp
    time_integration/implicit_euler_jfnk_time_integrator_test.cpp
    time_integration/implicit_euler_newton_base_failure_test.cpp
    time_integration/time_stepping_test.cpp
    diagnostics/convergence_analysis_test.cpp
    diagnostics/wall_distance_test.cpp
    diagnostics/flat_plate_diagnostics_test.cpp
    diagnostics/state_transfer_test.cpp
    boundary/boundary_conditions_test.cpp
    utils/kokkos_math_test.cpp
    utils/mesh_creation_test.cpp
    utils/vtk_writer_test.cpp
    utils/gmsh_vtk_writer_test.cpp
    utils/yaml_config_test.cpp
    utils/tmr_bump_geometry_test.cpp
    weak_forms/numeric_floors_test.cpp
    weak_forms/euler_boundary_convention_test.cpp
    weak_forms/scalar_advection_diffusion_weak_formulation_test.cpp
    turbulence/sst_frozen_mean_model_test.cpp
    turbulence/sa_neg_model_test.cpp
    turbulence/sa_neg_freestream_test.cpp
    turbulence/sa_neg_manufactured_solution_test.cpp
    turbulence/sa_variants_test.cpp
    turbulence/sst_state_layout_test.cpp
    turbulence/sst_frozen_mean_transport_test.cpp
    turbulence/sst_admissibility_test.cpp
    turbulence/sst_frozen_mean_solver_test.cpp
    turbulence/sst_coupled_residual_test.cpp
    turbulence/sst_coupled_solver_test.cpp
    turbulence/sst_localized_residual_test.cpp
    turbulence/sst_boundary_test.cpp
    turbulence/sst_decaying_turbulence_test.cpp
    turbulence/sst_freestream_test.cpp
    turbulence/sst_energy_convention_test.cpp
    turbulence/sst_closure_snapshot_test.cpp
    turbulence/sst_scalar_flux_consistency_test.cpp
    turbulence/sst_log_omega_test.cpp
    turbulence/sst_log_omega_verification_test.cpp
    turbulence/sst_manufactured_solution_test.cpp
    turbulence/sst_manufactured_source_check_test.cpp
    turbulence/sst_lifted_model_gradient_test.cpp
    turbulence/sst_cross_diffusion_gradient_test.cpp
    turbulence/channel_diagnostics_test.cpp
)

# repository root (one above the CMake root dgfem/), for tests that read committed data under tools/
target_compile_definitions(dgfem_tests PRIVATE DGFEM_REPO_ROOT="${PROJECT_SOURCE_DIR}/..")

# Link against Google Test and our library
target_link_libraries(dgfem_tests
    PRIVATE
    dgfem
    GTest::gtest
    GTest::gmock
)

# Automatically create individual ctest entries for every GoogleTest
gtest_discover_tests(
    dgfem_tests
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    DISCOVERY_TIMEOUT 300
    PROPERTIES LABELS "dgfem"
)
