# dgfem_add_example(name source_file): adds an example executable and bakes in (as a compile
# definition) the absolute source-tree directory containing source_file, so
# dgfem::config::resolve_config_path can default to reading <name>_config.yaml directly from the
# checked-in source tree -- NOT a copy in the build directory. This is deliberate: a copy-on-build
# step would go stale the moment someone edits the YAML without also touching the .cpp, defeating
# the whole point of "edit a parameter, rerun, no rebuild needed." Fine for these dev-only example
# binaries (never installed -- only the dgfem library itself is an install() target).
function(dgfem_add_example name source_file)
    add_executable(${name} ${source_file})
    target_link_libraries(${name} dgfem)

    get_filename_component(_src_dir ${source_file} DIRECTORY)
    target_compile_definitions(${name} PRIVATE
        DGFEM_EXAMPLE_CONFIG_DIR="${CMAKE_CURRENT_SOURCE_DIR}/${_src_dir}")
endfunction()
