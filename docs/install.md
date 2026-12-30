# Installing OBM

OBM builds two CPU shared libraries and installs the Python package from the repository's `obm/` directory. Run the shell blocks in order in the same Bash session, starting at the root of a full source checkout. Keep the same Python environment active during configuration, testing and use.

## Requirements

- Linux, a C11 compiler with variable-length arrays and 32-bit `int`, a GNU-compatible linker, CMake 3.20 or later, and a build tool such as Make. The build uses GCC-style options and the Python loader expects `.so` files.
- Python 3.11 or later for the build and tests (standard-library `tomllib`), NumPy and SciPy for the Python API, and mpmath for tests. The examples were checked with CPython 3.12, NumPy 2.6.0, SciPy 1.18.1 and mpmath 1.3.0.
- LP64 OpenBLAS with CBLAS and LAPACK. CMake first searches for `openblas`. If unavailable, it looks in the selected Python environment for `scipy.libs/libscipy_openblas-*.so`, maps the symbols to the `scipy_` prefix and records that directory in the build and installation RPATH. Keep this environment in place or rebuild after moving it. An ILP64 library is incompatible.

## Prepare Python

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install numpy scipy mpmath
```

SciPy is used by the Python package and also supplies the fallback OpenBLAS when a system OpenBLAS is unavailable. The repository has no pip package metadata. Use pip for dependencies and CMake for OBM itself.

## Build and test

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 2
ctest --test-dir build --output-on-failure
```

The default build produces `build/libgxtb.so` and `build/libobm.so`. With `BUILD_TESTING=ON` (default), it also builds `physical.so` and registers the 15 CTest targets (`regression`, `residual`, `checkfast`, `fastdiff`, `tuning`, `pairing`, `shells`, `srobm`, and the seven `hessian_*` analytic Hessian checks). Tests use one BLAS and OpenMP thread. To select an interpreter explicitly, add `-DPython3_EXECUTABLE="$(command -v python)"` at configuration time. Use `-DOBM_NATIVE=OFF` to disable the default `-march=native` when targeting other processors.

Use a separate Debug directory for the address, leak and undefined-behavior checks. The test driver performs reads and calls inside C assertions. A Release build with `NDEBUG` can skip those operations.

```bash
cmake -S . -B build-debug -DCMAKE_BUILD_TYPE=Debug -DOBM_ENABLE_SANITIZERS=ON
cmake --build build-debug --target sanitize -j 2
```

The option includes `obm_sanitize` in the default build. The `sanitize` target runs the test driver. This configuration keeps the project's explicit optimization flags.

## Install the libraries and Python package

Choose a writable prefix. The following layout assumes `CMAKE_INSTALL_LIBDIR=lib` and `CMAKE_INSTALL_INCLUDEDIR=include`. Check `build/CMakeCache.txt` for different GNUInstallDirs defaults and adjust the paths accordingly.

```bash
prefix="$PWD/obm-install"
cmake --install build --prefix "$prefix"
```

```text
obm-install/
  share/obm/params/obm1.toml
  include/
    libgxtb.h
    obm.h
  lib/
    libgxtb.so
    libobm.so
    obm/                       Python package, including __init__.py and _native.py
    cmake/obm/
      obmConfig.cmake
      obmTargets.cmake
      obmTargets-release.cmake
```

CMake builds the embedded defaults from `params/obm1.toml` and installs the same file. A build tree links back to the source parameters. Runtime edits take effect at the next calculation. To change the embedded fallback, rebuild from a complete parameter file.

Set `OBM_PARAM_FILE` to one file or `OBM_PARAM_PATH` to a colon-separated list of directories containing `obm1.toml`. An explicit calculation argument takes precedence, followed by the file variable, the directory list, the installed data directory and the source tree. If discovery finds no file, OBM uses the embedded defaults. An unreadable explicit file or an invalid selected file raises an error. See [Parameter Files and Fine-Tuning](usage.md#parameter-files-and-fine-tuning).

The configuration-specific targets file follows the build type.

Run the import check from outside the checkout so the source package cannot shadow the installed copy.

```bash
export PYTHONPATH="$prefix/lib"
export OBM_LIB_DIR="$prefix/lib"
(cd "$prefix" && python -c 'import obm; print(obm.__file__)')
```

`PYTHONPATH` selects the Python package. At import, `obm/_native.py` picks the first directory containing **both** libraries, in this order:

1. `OBM_LIB_DIR`, if nonempty.
2. `lib/` inside the Python package.
3. `lib/` in the package's parent directory.
4. The package's parent directory itself.
5. `build/` in the package's parent directory.

For a source checkout, run Python from the project root after building. Unset `OBM_LIB_DIR` if it still points to another installation. For an out-of-tree build, set it to the directory containing both shared libraries.

## Use OBM from CMake

Create a directory named `consumer`. Save the [C11 example](usage.md#c11-single-point) as `consumer/point.c` and put this `CMakeLists.txt` beside it. A C++ project can enable C and compile this source as a C translation unit.

```cmake
cmake_minimum_required(VERSION 3.20)
project(obm_example LANGUAGES C)
find_package(obm REQUIRED)
add_executable(point point.c)
target_compile_features(point PRIVATE c_std_11)
target_link_libraries(point PRIVATE obm::obm obm::gxtb m)
```

```bash
cmake -S consumer -B consumer/build -DCMAKE_PREFIX_PATH="$prefix"
cmake --build consumer/build
./consumer/build/point
```

## Optional libcint linkage

OBM does not vendor libcint. Both `OBM_WITH_LIBCINT` and `OBM_FETCH_LIBCINT` default to `OFF`. For an existing installation, set `CINT_PREFIX` to the prefix containing its package configuration or `lib/libcint.so`.

```bash
cmake -S . -B build-cint -DOBM_WITH_LIBCINT=ON -DCMAKE_PREFIX_PATH="$CINT_PREFIX"
cmake --build build-cint --target obm -j 2
```

CMake tries the `cint` package targets `cint::cint` and `cint`, then searches for the library. To supply the file directly, set `-DCINT_LIBRARY=/absolute/path/to/libcint.so`. If local discovery fails, adding `-DOBM_FETCH_LIBCINT=ON` permits FetchContent to retrieve libcint. This option requires Git and network access. Linking libcint does not select a different OBM model.
