# FLIES

![](FLIES_icon.png)

**FLIES** *Fortran Library for Interpolating and Evaluating Splines*

A lightweight, pure Fortran, object based, open source spline library without any further dependencies.It 
is written in modern Fortran (Fortran 2003/2008) and has the goal to provide an easy-to-use interface with high
level interfaces.

The B-spline and NURBS theory is based on following literature:

* 'The NURBS Book' from Piegl and Tiller [Piegl1997].
* 'Shape Interrogation for Computer Aided Design and Manufacturing' from Patrikalakis and Maekawa [Patrikalakis2001].
* 'DT_NURBS' US Naval Surface Warfare Center.
* 'Parameterization Method on B-Spline Curve' H. Haron et. al. 2012 [Haron2012].

An example of a natrual spline interpolation is shown in [Example of a b-spline interpolation](EX_HARON.md).

For visualisation Jacob Williams' [pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran) is used.

## Getting started

### Get the code

```sh
git clone https://github.com/jkkr2/FLIES
cd FLIES
```

### Requirements

To build the FLIES library you need

* a Fortran 2008 or newer compliant compiler

### Supported Compilers
GCC Fortran 15 is tested and used mainly in GNU/Linux OS. Older versions (of GCC Fortran 10) might work, too. 
Recent Intel Fortran compiler (e.g. OneAPI 2025 and 2026) are working fine on Windows OS.

### Build with CMake (Recommended)

A modern CMake-based build system is now available. This is the recommended approach for building on GNU/Linux and other platforms:

```sh
cmake --preset debug
cmake --build --preset debug
```

For a release build, use:

```sh
cmake --preset release
cmake --build --preset release
```

For Intel oneAPI `ifx`, use:

```sh
cmake --preset ifx-debug
cmake --build --preset ifx-debug
```

For detailed instructions, see [README_CMAKE.md](doc/README_CMAKE.md).

### Build with VSCode

[VSCode](https://github.com/microsoft/vscode) project files for are provided in the repository.


### Build with Code::Blocks

A [Code::Blocks](https://cbfortran.sourceforge.io/) project file for building the basis library and the driver example was provided in the repository, but is not used anymore. Code::Blocks with the Fortran extension was a very powerful solution, but is not working out of the box on many GNU/Linux distros.


## Examples

- [Example of a b-spline interpolation](EX_HARON.md)


## Documentation
The source code is documented with Doxygen. The documentation can be build with Doxygen with [doxyfile](./doc/doxyfile).

## License
The FLIES source code and related files and documentation are distributed under a permissive free software license (BSD-style). For details look into LICENSE.
