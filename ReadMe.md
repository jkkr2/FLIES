# FLIES

![](FLIES_icon.png)

**FLIES** *Fortran Library for Interpolating and Evaluating Splines*

A lightweight, pure Fortran, object based, open source spline library for
operations on B-spline based shapes as e.g. wings or rotor blades.
It is written in modern Fortran (Fortran 2003/2008) and has the goal to provide easy-to-use 
classes with high level interfaces.

The B-spline and NURBS theory is based on following literature:

* [deBoor2001] de Boor, C. (2001). *A Practical Guide to Splines*, revised ed. Applied Mathematical Sciences, vol. 27. Springer, New York.
* [Piegl1997] Piegl, L., Tiller, W. (1997). *The NURBS Book*, 2nd ed. Springer, Berlin, Heidelberg.
* [Patrikalakis2002] Patrikalakis, N. M., Maekawa, T. (2002). *Shape Interrogation for Computer Aided Design and Manufacturing*. Springer, Berlin, Heidelberg. [Online version](http://deslab.mit.edu/DesignLab/tmaekawa/book/mathe.pdf).
* [Dokken1997] Dokken, T. (1997). *Aspects of Intersection Algorithms and Approximation*. Dr. Scient. thesis, University of Oslo. [PDF](https://www.sintef.no/globalassets/upload/ikt/9011/geometri/gaia-ii/ph_d_dokken_1997.pdf)
* [Haron2012] Haron, H., Rehman, A., Adi, D. I. S., Lim, S. P., Saba, T. (2012). Parameterization method on B-spline curve. *Mathematical Problems in Engineering*, 2012, Article ID 640472. [doi:10.1155/2012/640472](https://doi.org/10.1155/2012/640472)

The aim of the code is to provide basic B-spline functionalities, which are typically used to create lifting 
surfaces as wings or rotor blades. Thus, it concentrates on interpolation of 2D airfoil shapes, provided as 
discrete points and their blending to a lifting surface. Extraction of curves and
intersections of the surface with planes to derive geometries for further usage is the major purpose.
It is explicitly not the aim to create a general purpose CAD kernal as OpenCASCADE.


## Getting started

### Get the code

```sh
git clone https://github.com/jkkr2/FLIES
cd FLIES
```

### Prerequesites

To build the FLIES library you need a Fortran 2008 or newer compliant compiler. Currently, GNU Fortran 16 
is tested and used mainly on GNU/Linux OS. Older versions (of GCC Fortran 10) might work, too. 
Recent Intel Fortran ifx compiler (e.g. OneAPI 2025 and 2026) are working fine on Windows OS.

Further, the [Fortran Package Manager (fpm)](https://fpm.fortran-lang.org/) is the primary build 
system. CMake is provided as a fallback for setups where fpm is not an option.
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
`example_Bezier`, `example_BSpline`, `example_BSpline_minimal`, `example_surface`, `example_intersection`, `example_cs_intersection`, `example_sp_intersection`, `example_ss_intersection`, `example_loft_surface`, `example_offset_on_surface`, `example_offset_on_surface_from_plane`, `example_extend_curve`.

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


## Examples

### Minimal B-spline interpolation

The following program ([examples/src/example_BSpline_minimal.f90](examples/src/example_BSpline_minimal.f90)) interpolates six 2D points with a cubic B-spline and evaluates the curve. It needs only the FLIES library (`fpm run --example example_BSpline_minimal`).

```fortran
program example_BSpline_minimal
  use FLIES_precision, only : rk
  use FLIES_core_fitting, only : b_spline_interpolation
  implicit none

  integer, parameter           :: degree = 3
  integer, parameter           :: nres   = 11
  integer                      :: i
  real(rk)                     :: para
  real(rk)                     :: points(2,6)   !< index 1 -> coordinate, index 2 -> point
  real(rk), allocatable        :: res_pts(:,:)
  type(b_spline_interpolation) :: crv

  points = reshape([0.0_rk, 0.0_rk, &
                    1.0_rk, 1.0_rk, &
                    2.0_rk, 1.5_rk, &
                    3.0_rk, 1.0_rk, &
                    4.0_rk, 1.0_rk, &
                    5.0_rk, 0.0_rk], shape(points))

  !> global interpolation, centripetal parameterization (default)
  call crv%interpolate(points, degree)

  write(*,'("Order            : ", I0)') crv%order
  write(*,'("Control points   : ", I0)') size(crv%c_points, dim=2)
  write(*,'("Knot vector      : ", *(F6.3))') crv%knot_vector

  !> evaluate curve at equidistant parameters in [0,1]
  allocate(res_pts(2,nres))
  do i = 1, nres
    para = real(i-1, rk)/real(nres-1, rk)
    res_pts(:,i) = crv%evaluate(para)
    write(*,'("  u = ", F5.2, "  ->  (", F8.4, ",", F8.4, ")")') para, res_pts(:,i)
  end do

end program example_BSpline_minimal
```

### Further examples

- [Example of a B-spline interpolation](./docs/guides/Theory/EX_HARON.md)
- The description of more examples can be found in the documentation.



## Documentation
The source code is documented with Doxygen. The documentation can be build with Doxygen with [doxyfile](./docs/doxyfile).
The HTML documentation can also be generated with [FORD](https://github.com/Fortran-FOSS-Programmers/ford) from the repository root (output in `docs/html`):
```sh
ford ford.md
```
## Provenance

FLIES is an independent implementation. It was written from the published theory and does not contain, translate or derive from the source code of SISL, OpenCASCADE or DT_NURBS or any other b-spline based code.

## Acknowledgements

FLIES builds on the work of the open-source community. Many thanks to the developers of:

- [gfortran](https://gcc.gnu.org/fortran/) / GCC, the Fortran compiler
- The [Fortran-lang](https://fortran-lang.org) community
- [fpm](https://fpm.fortran-lang.org), the Fortran Package Manager used to build and test
- [FORD](https://github.com/Fortran-FOSS-Programmers/ford), used to generate the API documentation
- [pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran), used to read generate 2D plots
- [LAPACK](https://www.netlib.org/lapack/) and [OpenBLAS](https://www.openblas.net/), used for linear algebra

This list is not exhaustive. Thanks also to all other open-source projects and their
maintainers that FLIES relies on, directly or indirectly. Each is distributed under
its own license; please refer to the respective project for details.

## Use of AI assistance

Parts of this code, tests and documentation were created with the help of AI coding
assistants (GitHub Copilot, with large language models). All AI-generated content was
reviewed, tested and is the responsibility of the author. Correctness is verified by the
test suite and by the verification cases listed in [Build](#build).

## License
The FLIES source code and related files and documentation are distributed under a permissive free software license (BSD-style). For details look into [LICENSE](LICENSE).
