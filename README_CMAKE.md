# Building F_NURBS with CMake

This document describes how to build the F_NURBS library and driver using CMake instead of Code::Blocks.

## Prerequisites

- **Fortran Compiler**: GCC Fortran 10 or later (GCC Fortran 8 or 9 might work)
  - Install on Ubuntu/Debian: `sudo apt-get install gfortran`
  - Install on Fedora/RHEL: `sudo dnf install gcc-gfortran`
  - Install on macOS: `brew install gcc`

- **CMake**: Version 3.10 or later
  - Install on Ubuntu/Debian: `sudo apt-get install cmake`
  - Install on Fedora/RHEL: `sudo dnf install cmake`
  - Install on macOS: `brew install cmake`

- **Make**: Usually pre-installed on Linux and macOS

## Build Instructions

### Basic Build

1. Clone the repository (if not already done):
   ```bash
   git clone https://github.com/jkkr2/F_NURBS.git
   cd F_NURBS
   ```

2. Create a build directory and navigate to it:
   ```bash
   mkdir build
   cd build
   ```

3. Run CMake to generate build files:
   ```bash
   cmake ..
   ```

4. Build the project:
   ```bash
   make
   ```

   The executable will be located in `build/bin/F_NURBS_driver`.

### Debug Build

For a debug build with extra checks and warnings:

```bash
mkdir build-debug
cd build-debug
cmake -DCMAKE_BUILD_TYPE=Debug ..
make
```

### Release Build

For an optimized release build:

```bash
mkdir build-release
cd build-release
cmake -DCMAKE_BUILD_TYPE=Release ..
make
```

## Compiler Selection

If you have multiple Fortran compilers installed, you can specify which one to use:

```bash
cmake -DCMAKE_Fortran_COMPILER=gfortran-10 ..
```

Or for Intel Fortran:

```bash
cmake -DCMAKE_Fortran_COMPILER=ifort ..
```

## Compilation Flags

### Modify Flags in CMakeLists.txt

You can customize compiler flags by editing the `CMakeLists.txt` file:

- **Debug Flags**: Modify the line starting with `set(CMAKE_Fortran_FLAGS_DEBUG ...)`
- **Release Flags**: Modify the line starting with `set(CMAKE_Fortran_FLAGS_RELEASE ...)`
- **General Flags**: Modify the line starting with `set(CMAKE_Fortran_FLAGS ...)`

Common useful flags:
- `-fcheck=all`: Enable all runtime checks (debug)
- `-O2`: Level 2 optimization (release)
- `-fopenmp`: Enable OpenMP support (if needed)
- `-Wall -Wextra`: Enable all warnings

### Pass Flags from Command Line

```bash
cmake -DCMAKE_Fortran_FLAGS="-O3 -march=native" ..
```

## Running the Executable

After building, run the driver:

```bash
./bin/F_NURBS_driver
```

From the build directory, you can also run it as:

```bash
build/bin/F_NURBS_driver
```

## Cleaning Up

To remove build artifacts:

```bash
cd build
make clean
```

To completely remove the build directory:

```bash
rm -rf build
```

## Building Documentation

To generate Doxygen documentation (if Doxygen is installed):

```bash
doxygen doc/doxyfile
```

The HTML documentation will be generated in `doc/html/index.html`.

## Troubleshooting

### CMake not found
- Install CMake: `sudo apt-get install cmake` (Ubuntu/Debian) or `brew install cmake` (macOS)

### Fortran compiler not found
- Install GCC with Fortran support
- Verify installation: `gfortran --version`

### Module files not found during compilation
- This is usually handled automatically by CMake. If you get module-related errors:
  1. Delete the `build` directory
  2. Start fresh with steps from "Basic Build"

### Permission denied when running executable
```bash
chmod +x build/bin/F_NURBS_driver
```

## IDE Integration

### Visual Studio Code
Install the following extensions:
- CMake Tools
- Modern Fortran

Then open the repository folder. CMake Tools will automatically configure the project.

### Other IDEs
Most IDEs (Qt Creator, CLion, Visual Studio) have built-in CMake support. Simply open the repository root folder as a CMake project.

## Next Steps

- Read [ReadMe.md](ReadMe.md) for more information about F_NURBS
- Check [EX_HARON.md](EX_HARON.md) for example usage
- View the generated documentation in `doc/html/`
