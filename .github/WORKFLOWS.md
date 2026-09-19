# GitHub Actions Workflows

These are the workflows currently present in `.github/workflows/`:

| Workflow | Trigger | Purpose |
| --- | --- | --- |
| [CMake on a single platform](workflows/cmake-single-platform.yml) | Push/PR to `main` | Build the project and run CTest in the project container. |
| [Code Coverage](workflows/code-coverage.yml) | Push/PR to `main` | Run the test suite with coverage instrumentation and upload the report. |
| [Code Formatting Check](workflows/format-check.yml) | Push/PR to `main` | Verify C++ formatting with `clang-format`. |

Workflow files are kept under [`.github/workflows/`](workflows/). Use the
[Actions page](https://github.com/GaleAxiom/Discontinuous-Galerkin-FEM/actions) to inspect runs
and logs.

## Local checks

```bash
cmake -B build -S dgfem -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

For the containerized workflow, see the [Docker guide](../docs/DOCKER.md). For dependency setup,
see [the Trilinos guide](../docs/TRILINOS.md).
