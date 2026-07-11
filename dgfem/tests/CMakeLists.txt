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
    solver/neighbor_connectivity_test.cpp
    solver/euler_eigensystem_test.cpp
    solver/basis_mode_map_test.cpp
    solver/troubled_cell_indicator_test.cpp
    solver/reconstruction_technique_test.cpp
    solver/compressible_dg_solver_limiter_test.cpp
    solver/sod_shock_tube_test.cpp
    solver/smooth_advection_limiter_test.cpp
    solver/n_vars_generalization_test.cpp
    solver/wall_distance_test.cpp
    solver/dns_reference_data_test.cpp
    solver/channel_flow_diagnostics_test.cpp
    solver/k_omega_sst_model_test.cpp
    solver/k_omega_sst_weak_formulation_test.cpp
    solver/k_omega_sst_log_weak_formulation_test.cpp
    solver/k_omega_sst_v_weak_formulation_test.cpp
    solver/body_forced_k_omega_sst_weak_formulation_test.cpp
    solver/local_stability_rate_test.cpp
    solver/point_implicit_time_integrator_test.cpp
    solver/convergence_analysis_test.cpp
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