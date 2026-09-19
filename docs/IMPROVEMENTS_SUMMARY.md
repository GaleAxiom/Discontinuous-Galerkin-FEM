# CI/CD and Docker Status

This document records the CI/CD and container setup that is currently maintained in the
repository. It intentionally describes the files that exist today rather than historical or
planned workflows.

## GitHub Actions

The active workflows are:

| Workflow | Purpose |
| --- | --- |
| [`cmake-single-platform.yml`](../.github/workflows/cmake-single-platform.yml) | Configure, build, and test the project in the project container. |
| [`code-coverage.yml`](../.github/workflows/code-coverage.yml) | Run CTest with coverage instrumentation and upload the report. |
| [`format-check.yml`](../.github/workflows/format-check.yml) | Check C++ formatting with `clang-format`. |

All three workflows run for pushes and pull requests targeting `main`.

## Local build and test

```bash
cmake -B build -S dgfem -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

Examples are built separately and are not executed by CTest.

## Docker

The Dockerfile provides a Ubuntu-based development image with the compiler toolchain, CMake,
Gmsh, Google Test, formatting tools, and static-analysis tools. The project also provides a
Docker Compose development environment and test runner.

Trilinos is the project's linear-algebra dependency. Follow [`TRILINOS.md`](TRILINOS.md) for its
installation and build requirements; the Docker image definition and the Trilinos installation
must remain consistent with one another.

## Documentation index

- [Docker guide](DOCKER.md)
- [Trilinos setup](TRILINOS.md)
- [CI/CD overview](../.github/CI_CD_OVERVIEW.md)
- [Workflow status](../.github/WORKFLOWS.md)
- [Contributing guide](../CONTRIBUTING.md)
- [Code style](../CODE_STYLE.md)
- [Changelog](../CHANGELOG.md)
