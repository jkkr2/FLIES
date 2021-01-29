# F_NURBS

F_NURBS A lightweight, pure Fortran, object based, open source NURBS library without any further dependencies.

It is written in modern Fortran (Fortran 2003/2008) with easy use and extensibility as design target.

The NURBS theory is based on following literature:

* 'The NURBS Book' from Piegl and Tiller [Piegl1997].
* 'Shape Interrogation for Computer Aided Design and Manufacturing' from Patrikalakis and Maekawa [Patrikalakis2001].
* 'DT_NURBS' US Naval Surface Warfare Center.
* 'Parameterization Method on B-Spline Curve' H. Haron et. al. 2012 [Haron2012].

For visualisation Jacob Williams' pyplot-fortran is used.

## Usage

## Example of a b-spline interpolation

Visualization of an interpolating b-spline according to data set one from Haron ([Haron2012]):

<img src="./doc/pics/Haron2012_data_set_01.png" alt="Data set one of Haron" width="600" />

<img src="./doc/pics/basis_func_order_01.png" alt="Data set one of Haron: non-vanishing basis function of order 1" width="600" />

<img src="./doc/pics/basis_func_order_02.png" alt="Data set one of Haron: non-vanishing basis function of order 2" width="600" />

<img src="./doc/pics/basis_func_order_03.png" alt="Data set one of Haron: non-vanishing basis function of order 3" width="600" />

<img src="./doc/pics/basis_func_order_04.png" alt="Data set one of Haron: non-vanishing basis function of order 4" width="600" />

# Examples
todo

# Compiling
todo

# Documentation
The source code is documented with Doxygen. The documentation can be build from doxyfile.

# License
The F_NURBS source code and related files and documentation are distributed under a permissive free software license (BSD-style). For details look into LICENSE.
