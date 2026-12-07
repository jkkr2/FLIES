# FLIES

![](FLIES_icon.png)

**FLIES** *Fortran Library for Interpolating and Evaluating Splines*

A lightweight, pure Fortran, object based, open source spline library without any further dependencies.
It is written in modern Fortran (Fortran 2003/2008) and has the goal to provide an easy-to-use objects
with high level interfaces.

The B-spline and NURBS theory is based on following literature:

* 'The NURBS Book' from Piegl and Tiller [Piegl1997].
* 'Shape Interrogation for Computer Aided Design and Manufacturing' from Patrikalakis and Maekawa [[Patrikalakis2001]](http://deslab.mit.edu/DesignLab/tmaekawa/book/mathe.pdf).
* [DT_NURBS](http://www.sai.msu.su/sal/B/0/DT_NURBS.html), The David Taylor Non-Uniform Rational B-Spline Geometry Subroutine Library, US Naval Surface Warfare Center.
* [SISL](https://github.com/SINTEF-Geometry/SISL) The SINTEF Spline Library.
* 'Aspects of Intersection Algorithms and Approximation', Tor Dokken, 1997, University of Oslo, [[Dokken1997]](https://www.sintef.no/globalassets/upload/ikt/9011/geometri/gaia-ii/ph_d_dokken_1997.pdf)
* 'Parameterization Method on B-Spline Curve' H. Haron et. al. 2012 [Haron2012].

The aim of the code is to provide basic B-spline functionalities, which are typically used to create
lifting surfaces as wings or rotor blades. Thus, it concentrates on interpolation of 2D airfoil shapes,
provided as discrete points and their blending to a lifting surface. Extraction of curves and
intersections of the surface with planes to derive geometries for further usage is the major purpose.
It is explicitly not the aim to create a general purpose CAD kernal as OpenCASCADE.

Below a simple example as provided in Haron2012 is depicted:
<img src="./docs/pics/Haron2012_data_set_01.png" alt="Data set one of Haron" width="600" />

## Getting started

### Get the code

```sh
git clone https://github.com/jkkr2/FLIES
cd FLIES
```

### Prerequesites

To build the FLIES library you need a Fortran 2008 or newer compliant compiler. Currently, GNU Fortran 15 is tested and used mainly on GNU/Linux OS. Older versions (of GCC Fortran 10) might work, too. 
Recent Intel Fortran ifx compiler (e.g. OneAPI 2025 and 2026) are working fine on Windows OS.

Further, the [Fortran Package Manager (fpm)](https://fpm.fortran-lang.org/) is the primary build system. CMake is provided as a fallback for setups where fpm is not an option.
The banded solvers require LAPACK (OpenBLAS with `gfortran`, MKL with `ifx`).

  * [GNU Fortran (`gfortran`)](https://gcc.gnu.org/fortran/)
  * [Intel Fortran Compiler (`ifx`)](https://www.intel.com/content/www/us/en/developer/tools/oneapi/hpc-toolkit.html)
  * [Fortran Package Manager (fpm)](https://fpm.fortran-lang.org/) >= version 0.8.0 (primary) or [CMake](https://cmake.org/) >= version 3.20 (fallback)
  * LAPACK: [OpenBLAS](https://www.openblas.net/) or Intel MKL
  * Optionally, for visualisation Jacob Williams' [pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran) can be used.

### Build with Fortran Package Manager (fpm)

fpm is the primary build system. The library and the examples are defined in [fpm.toml](fpm.toml).

With `gfortran` and OpenBLAS the plain fpm commands work:
```sh
fpm build
fpm run --example example_Bezier
```

The wrapper scripts [build_fpm.sh](build_fpm.sh) (GNU/Linux, macOS) and [build_fpm.bat](build_fpm.bat) (Windows) are the single place where compiler-specific flags and LAPACK/MKL linking are defined. They pass all further arguments on to fpm:
```sh
./build_fpm.sh gfortran release
./build_fpm.sh gfortran debug run --example example_BSpline
./build_fpm.sh ifx release run --example example_surface
```
```bat
build_fpm.bat gfortran release
build_fpm.bat ifx debug run --example example_Bezier
```

Both scripts take `[compiler] [profile] [fpm command and arguments]` with the defaults `gfortran`, `release` and `build`. Supported compilers are `gfortran` and `ifx`, supported profiles are `debug` and `release`. On Windows, `ifx` requires an initialized oneAPI environment (`setvars.bat`).

Available examples (`fpm run --example <name>`):
`example_Bezier`, `example_BSpline`, `example_surface`, `example_intersection`, `example_cs_intersection`, `example_sp_intersection`, `example_ss_intersection`, `example_loft_surface`, `example_offset_on_surface`, `example_offset_on_surface_from_plane`, `example_extend_curve`.

**Note:** The examples use [pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran) for visualization, which is automatically fetched by fpm as a dev-dependency. No manual installation is required.

All example output files (IGES, VTK, plots, Python scripts) are written to the `output/` folder in the directory from which the example is started, so run the examples from the repository root.

### Build with CMake (fallback)

CMake is a backup for setups where fpm is not available:

```sh
cmake --preset debug
cmake --build --preset examples-debug
```

For a release build, use `release` / `examples-release`. For Intel oneAPI `ifx`, use `ifx-debug` / `examples-ifx-debug` or `ifx-release` / `examples-ifx-release`:

```sh
cmake --preset ifx-release
cmake --build --preset examples-ifx-release
```

**Note:** pyplot-fortran is downloaded automatically at configure time (`FetchContent`, requires git and network access). For offline builds use a local checkout: `cmake --preset release -DFETCHCONTENT_SOURCE_DIR_PYPLOT_FORTRAN=/path/to/pyplot-fortran`.


### Work with VSCode

[VSCode](https://github.com/microsoft/vscode) project files for are provided in the repository.


### Work with Code::Blocks

A [Code::Blocks](https://cbfortran.sourceforge.io/) project file for building the basis library and the driver example was provided in the repository, but is not used anymore. Code::Blocks with the Fortran extension was a very powerful solution, but is not working out of the box on many GNU/Linux distros.

## Examples

- [Example of a b-spline interpolation](EX_HARON.md)

## Documentation
The source code is documented with Doxygen. The documentation can be build with Doxygen with [doxyfile](./docs/doxyfile).
The HTML documentation can also be generated with [FORD](https://github.com/Fortran-FOSS-Programmers/ford) from the repository root (output in `docs/html`):
```sh
ford ford.md
```

## Disclaimer
The project icon as well as commits starting 2026 were created with help of AI.

## License
The FLIES source code and related files and documentation are distributed under a permissive free software license (BSD-style). For details look into [LICENSE](LICENSE).
