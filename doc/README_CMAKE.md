# CMake build instructions
# CMake build instructions

This project provides a CMake-based build setup for GNU Fortran and Intel oneAPI `ifx`.

## Requirements

- CMake 3.20 or newer
- A Fortran compiler
  - `gfortran`, or
  - Intel oneAPI `ifx`

## Recommended: use CMake presets

The easiest way to configure and build is with the provided `CMakePresets.json`.

### Default compiler

Use these presets when the default Fortran compiler in your environment is the one you want to use.

```sh
cmake --preset debug
cmake --build --preset debug
```

```sh
cmake --preset release
cmake --build --preset release
```

### Intel oneAPI `ifx`

Use these presets to force the Intel oneAPI compiler.

```sh
cmake --preset ifx-debug
cmake --build --preset ifx-debug
```

```sh
cmake --preset ifx-release
cmake --build --preset ifx-release
```

## Build directories

The presets use separate build directories:

- `build/debug`
- `build/release`
- `build/ifx-debug`
- `build/ifx-release`

## Manual configuration without presets

If preferred, you can still configure builds manually.

### Default compiler

```sh
cmake -S . -B build/debug -DCMAKE_BUILD_TYPE=Debug
cmake --build build/debug
```

```sh
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release
cmake --build build/release
```

### Intel oneAPI `ifx`

```sh
cmake -S . -B build/ifx-debug -DCMAKE_BUILD_TYPE=Debug -DCMAKE_Fortran_COMPILER=ifx
cmake --build build/ifx-debug
```

```sh
cmake -S . -B build/ifx-release -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_COMPILER=ifx
cmake --build build/ifx-release
```

## Notes on compiler flags

The project sets compiler-specific Fortran flags in `CMakeLists.txt`:

- GNU Fortran uses GNU-specific free-form, checking, warning, and OpenMP flags.
- Intel oneAPI `ifx` uses Intel-compatible free-form, checking, warning, traceback, and OpenMP flags.

## Output

The example executable is written to:

- `build/<preset>/bin/examples`

where `<preset>` matches the selected build directory.
