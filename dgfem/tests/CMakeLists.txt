cmake_minimum_required(VERSION 3.10)

include(GoogleTest)

# Google Test should already be found in parent CMakeLists.txt
include_directories(${GTEST_INCLUDE_DIRS} .)

# Add test executable
add_executable(dgfem_tests
    main.cpp
    basis/legendre_test.cpp
    basis/orthogonal_test.cpp
    basis/dubiner_test.cpp
    basis/monomial_test.cpp
    reference/mapping_test.cpp
    reference/elements_test.cpp
    reference/quad_test.cpp
    reference/face_integral_test.cpp
    quadrature/factory_test.cpp
    solver/assembler_test.cpp
    solver/weak_form_test.cpp
    solver/dg_solver_test.cpp
    solver/convergence_test.cpp
    solver/p_convergence_test.cpp
    solver/time_dependent_test.cpp
    solver/navier_stokes_weak_formulation_test.cpp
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
    solver/n_vars_generalization_test.cpp
    diagnostics/wall_distance_test.cpp
    diagnostics/dns_reference_data_test.cpp
    diagnostics/channel_flow_diagnostics_test.cpp
    solver/k_omega_sst_model_test.cpp
    time_integration/local_stability_rate_test.cpp
    time_integration/point_implicit_time_integrator_test.cpp
    time_integration/implicit_euler_newton_time_integrator_test.cpp
    time_integration/implicit_euler_jfnk_time_integrator_test.cpp
    diagnostics/convergence_analysis_test.cpp
    solver/spalart_allmaras_model_test.cpp
    solver/spalart_allmaras_weak_formulation_test.cpp
    solver/body_forced_spalart_allmaras_weak_formulation_test.cpp
    boundary/boundary_conditions_test.cpp
    utils/kokkos_math_test.cpp
    utils/mesh_creation_test.cpp
    utils/vtk_writer_test.cpp
    utils/gmsh_vtk_writer_test.cpp
)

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

# # Convenience aggregate test for running the full suite from ctest
# add_test(NAME dgfem_tests_all COMMAND dgfem_tests)
# set_tests_properties(dgfem_tests_all PROPERTIES LABELS "dgfem")