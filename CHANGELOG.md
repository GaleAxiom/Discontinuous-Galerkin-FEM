# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- **Compressible Navier–Stokes solver** (`NavierStokesDGSolver`): viscous Newtonian
  stress and Fourier heat conduction on top of the Euler convective operator,
  discretized with a Symmetric Interior Penalty (SIPG) DG scheme
  (`NavierStokesWeakFormulation`)
- **IMEX time integration** for the compressible solvers: the stiff (parabolic)
  viscous term can be treated implicitly while convection stays explicit, removing
  the `dt ~ h^2` viscous stability restriction. Enabled via
  `CompressibleDGSolverBase::set_implicit_viscous(true)`; the implicit solve is
  matrix-free (viscous Jacobian applied by directional derivative) via BiCGStab
- Viscous accuracy tests: compressible Blasius boundary layer, manufactured shear
  flow, and viscous Taylor–Green vortex (kinetic-energy decay rate vs `4 nu`)
- Comprehensive CI/CD pipeline with 10+ GitHub Actions workflows
- Docker Compose configuration for easier local development
- Multi-stage Dockerfile with development and production variants
- Code coverage reporting with Codecov integration
- Static analysis workflows (cppcheck, clang-tidy)
- Dependency vulnerability scanning with Trivy
- Matrix builds testing multiple compilers and platforms
- Automated release workflow with changelog generation
- PR auto-labeling based on size and content
- Doxygen documentation generation with GitHub Pages deployment
- Build caching for faster CI/CD execution
- Issue and PR templates
- Comprehensive documentation (CI_CD.md, CONTRIBUTING.md)
- Workflow status badges in README

### Changed
- Enhanced Docker image with additional development tools
- Improved .dockerignore and .gitignore files
- Updated DOCKER.md with new features and best practices
- Enhanced README with workflow badges and better structure

### Fixed
- Euler `OUTLET` boundary condition now interprets `bc->evaluate()` as primitive
  variables `[rho, u, v, p]`, consistent with `INLET` and `NO_SLIP_WALL`
- Docker layer caching for improved build performance

### Removed
- Orphaned/duplicate test files (`aspect_ratio_test.cpp`, `test_vtk_writer.cpp`)

## Previous Versions

<!-- Add version history here as releases are made -->

---

## How to Update This File

When making changes:

1. Add entries under `[Unreleased]` in the appropriate category:
   - `Added` for new features
   - `Changed` for changes in existing functionality
   - `Deprecated` for soon-to-be removed features
   - `Removed` for removed features
   - `Fixed` for bug fixes
   - `Security` for vulnerability fixes

2. When releasing a new version:
   - Change `[Unreleased]` to `[X.Y.Z] - YYYY-MM-DD`
   - Add new `[Unreleased]` section at the top
   - Add comparison link at the bottom

Example:
```markdown
## [1.0.0] - 2024-01-15

### Added
- Initial release
- Core DG-FEM implementation

[1.0.0]: https://github.com/GaleAxiom/Discontinuous-Galerkin-FEM/releases/tag/v1.0.0
```
