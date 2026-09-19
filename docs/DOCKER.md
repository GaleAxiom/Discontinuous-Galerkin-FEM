# Docker Setup for DG-FEM

This project uses Docker to provide a consistent build environment with all dependencies pre-installed.

## Docker Image

The project uses a custom Docker image published to GitHub Container Registry (GHCR):

```
ghcr.io/galeaxiom/discontinuous-galerkin-fem:latest
```

### Included Dependencies

The Docker image includes:

- **Ubuntu 22.04** base system
- **CMake** (latest from Ubuntu repositories)
- **GCC/G++** build tools
- **GMSH** mesh generation library
- **Google Test** and **Google Mock** testing frameworks
- **Clang-format**, **cppcheck**, and **Valgrind** for development checks

Trilinos is the project's linear-algebra dependency and is documented separately in
[`TRILINOS.md`](TRILINOS.md). Ensure the Trilinos installation is available to CMake when building
the project.

## Dockerfile stages

The Dockerfile defines `development`, `builder`, and `production` stages. A prebuilt image may
also be available from GitHub Container Registry; use a tag that is known to exist in that
registry rather than assuming a particular release tag.

## Usage

### Local Development

Run the development environment:

```bash
docker run -it --rm -v $(pwd):/workspace ghcr.io/galeaxiom/discontinuous-galerkin-fem:latest
```

Build the project inside the container:

```bash
cd /workspace
cmake -B build -S dgfem -DCMAKE_BUILD_TYPE=Release
cmake --build build
cd build && ctest
```

### Using Docker Compose (Recommended)

The project includes a `docker-compose.yml` file for easier development:

```bash
# Start development environment
docker-compose up dev

# Run tests
docker-compose up test

# Build production artifacts
docker-compose up build
```

**Docker Compose services:**
- `dev`: Interactive development environment with hot-reload
- `build`: Production build service
- `test`: Automated test runner

### Building the Image Locally

If you need to modify the Docker image:

```bash
docker build -t dgfem-local .
docker run -it --rm -v $(pwd):/workspace dgfem-local
```

Or use the build script:

```bash
./build-docker.sh
```

## GitHub Actions Integration

The CI/CD pipeline uses the Docker image to ensure consistent builds:

### CI Testing

The `cmake-single-platform.yml` and `code-coverage.yml` workflows use the project image:

```yaml
jobs:
  build:
    runs-on: ubuntu-latest
    container:
      image: ghcr.io/galeaxiom/discontinuous-galerkin-fem:latest
```

This keeps the compiler and build dependencies consistent between the build and coverage jobs.

## Updating the Docker Image

1. Modify the `Dockerfile` as needed
2. Build and test the image locally:
   ```bash
   docker build --target development -t dgfem-local .
   docker run --rm -v "$(pwd):/workspace" -w /workspace dgfem-local \
     bash -c 'cmake -B build -S dgfem -DBUILD_TESTS=ON && cmake --build build && ctest --test-dir build --output-on-failure'
   ```

The repository does not currently contain a Docker image-publishing workflow. Push an updated
image to a registry only through an explicitly configured release process.

## Troubleshooting

### Image Pull Issues

If you get permission errors pulling the image:

```bash
# Login to GHCR
echo $GITHUB_TOKEN | docker login ghcr.io -u USERNAME --password-stdin
```

The image is public, so authentication should not be required.

### Cache Issues

Clear Docker cache:

```bash
docker system prune -a
docker pull ghcr.io/galeaxiom/discontinuous-galerkin-fem:latest
```

### Building Without Docker

If you prefer not to use Docker, install dependencies manually:

**Ubuntu/Debian:**
```bash
sudo apt-get update
sudo apt-get install -y build-essential cmake gmsh libgmsh-dev \
                        libgtest-dev libgmock-dev
```

Install Trilinos separately according to [`TRILINOS.md`](TRILINOS.md).

**macOS (Homebrew):**
```bash
brew install cmake gmsh googletest
```

## Performance Considerations

- The Docker image is ~500MB compressed, ~1.5GB uncompressed
- First pull will take time, but subsequent runs are fast
- CI builds are significantly faster using the pre-built image
- Local development can use volume mounts for live code updates

## Security

- The Docker image is built from official Ubuntu base
- All dependencies are from official Ubuntu 22.04 repositories
- The image is published to GHCR with automatic security scanning
- No secrets or sensitive data are included in the image

## Best Practices

1. **Pull latest before building:**
   ```bash
   docker pull ghcr.io/galeaxiom/discontinuous-galerkin-fem:latest
   ```

2. **Use volume mounts for development:**
   - Don't copy files into the container
   - Mount the project directory instead

3. **Clean up after testing:**
   ```bash
   docker-compose down
   docker system prune
   ```

4. **Tag specific versions for production:**
   - Use `main-<sha>` tags for reproducible builds
   - Only use `latest` for development

## Related Files

- `Dockerfile` - Image definition
- `.github/workflows/cmake-single-platform.yml` - CI testing workflow
- `.github/workflows/code-coverage.yml` - Coverage workflow
- `build-docker.sh` - Local build script
