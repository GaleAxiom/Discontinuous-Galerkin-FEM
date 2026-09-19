# CI/CD Overview

The repository currently maintains three GitHub Actions workflows. All three run on pushes and
pull requests targeting `main`.

| Workflow | Purpose |
| --- | --- |
| [CMake on a single platform](workflows/cmake-single-platform.yml) | Configure, build, and run the CTest suite in the project container. |
| [Code Coverage](workflows/code-coverage.yml) | Build with coverage instrumentation, run CTest, and publish the coverage report. |
| [Code Formatting Check](workflows/format-check.yml) | Check C++ formatting with `clang-format`. |

## Local validation

The primary local build and test sequence is:

```bash
cmake -B build -S dgfem -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

Examples are build targets and are not part of the CTest suite. Run them explicitly when an
example-specific check is needed.

## Related documentation

- [Workflow status](WORKFLOWS.md)
- [Docker guide](../docs/DOCKER.md)
- [Trilinos setup](../docs/TRILINOS.md)
- [CI/CD reference](../CI_CD.md)
