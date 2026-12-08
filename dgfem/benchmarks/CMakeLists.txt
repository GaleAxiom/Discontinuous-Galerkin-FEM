# Opt-in micro-benchmarks (-DDGFEM_BUILD_BENCHMARKS=ON). Not registered with ctest.
add_executable(sst_flat_plate_bench sst_flat_plate_bench.cpp)
target_link_libraries(sst_flat_plate_bench dgfem)
# Localized-evaluation diagnostics (DGResidualAssembler::assemble_localized and counters).
target_compile_definitions(sst_flat_plate_bench PRIVATE DGFEM_BENCH_LOCALIZED)
