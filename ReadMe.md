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

Further, CMake is needed to build the library.


  * [GNU Fortran (`gfortran`)](https://gcc.gnu.org/fortran/)
  * [Intel Fortran Compiler (`ifx`)](https://www.intel.com/content/www/us/en/developer/tools/oneapi/hpc-toolkit.html)
  * [CMake](https://cmake.org/) >= version 3.20 or [Fortran Package Manager (fpm)](https://fpm.fortran-lang.org/) >= version 0.8.0
  * Optionally, for visualisation Jacob Williams' [pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran) can be used.

### Build with CMake

A modern CMake-based build system is now available. This is the recommended approach for building on GNU/Linux and other platforms:

```sh
cmake --preset debug
cmake --build --preset examples-debug
```

For a release build, use:

```sh
cmake --preset release
cmake --build --preset examples-release
```

For Intel oneAPI `ifx`, use:

```sh
cmake --preset ifx-debug
cmake --build --preset examples-ifx-debug
```

and

```sh
cmake --preset ifx-release
cmake --build --preset examples-ifx-release
```

### Build with Fortran Package Manager (fpm)

An alternative build system using the Fortran Package Manager (fpm) is also available. This provides a simpler, more portable build experience.

#### GNU/Linux with gfortran (default)

Build the library:
```sh
fpm build
```

Build and run examples:
```sh
fpm run --example example_Bezier
fpm run --example example_BSpline
fpm run --example example_surface
fpm run --example example_intersection
fpm run --example example_blend_curve
fpm run --example example_cs_intersection
```

For a release build with optimizations:
```sh
fpm build --profile release
fpm run --example example_Bezier --profile release
```

#### GNU/Linux with Intel ifx

Use the `ifx-linux` profile:
```sh
fpm build --profile release --flag "-compiler ifx"
fpm run --example example_Bezier --profile ifx-linux
```

#### Windows with Intel ifx

Use the `ifx-windows` profile:
```sh
fpm build --profile ifx-windows
fpm run --example example_Bezier --profile ifx-windows
```

For debug builds on Windows:
```sh
fpm build --profile debug --compiler ifx
fpm run --example example_Bezier --profile debug
```

**Note:** The examples use [pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran) for visualization, which is automatically fetched by fpm as a dev-dependency. No manual installation is required.


### Work with VSCode

[VSCode](https://github.com/microsoft/vscode) project files for are provided in the repository.


### Work with Code::Blocks

A [Code::Blocks](https://cbfortran.sourceforge.io/) project file for building the basis library and the driver example was provided in the repository, but is not used anymore. Code::Blocks with the Fortran extension was a very powerful solution, but is not working out of the box on many GNU/Linux distros.

## Examples

- [Example of a b-spline interpolation](EX_HARON.md)

## Documentation
The source code is documented with Doxygen. The documentation can be build with Doxygen with [doxyfile](./docs/doxyfile).

## Disclaimer
The project icon as well as commits starting 2026 were created with help of AI.

## License
The FLIES source code and related files and documentation are distributed under a permissive free software license (BSD-style). For details look into [LICENSE](LICENSE).
