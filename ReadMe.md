# F_NURBS

F_NURBS A lightweight, pure Fortran, object based, open source NURBS library without any further dependencies.

It is written in modern Fortran (Fortran 2003/2008) with easy use and extensibility as design target.

The NURBS theory is based on following literature:

* 'The NURBS Book' from Piegl and Tiller [Piegl1997].
* 'Shape Interrogation for Computer Aided Design and Manufacturing' from Patrikalakis and Maekawa [Patrikalakis2001].
* 'DT_NURBS' US Naval Surface Warfare Center.
* 'Parameterization Method on B-Spline Curve' H. Haron et. al. 2012 [Haron2012].

For visualisation Jacob Williams' [pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran) is used.

## Getting started

### Get the code

### Reqirements

### Supported Compilers
GCC Fortran 10 is tested and used mainly. Older versions (8 or 9) might work, too.

### Build with Code::Blocks
A [Code::Blocks](https://cbfortran.sourceforge.io/) project file for building the basis library and the driver example is provided in the repository.

### Build with make
todo

## Examples

- [Example of a b-spline interpolation](EX_HARON.md)


## Documentation
The source code is documented with Doxygen. The documentation can be build from doxyfile.

## License
The F_NURBS source code and related files and documentation are distributed under a permissive free software license (BSD-style). For details look into LICENSE.
