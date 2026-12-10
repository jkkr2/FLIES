title: User Guide

[TOC]

# Introduction
The user guide provides a collection of examples which can be found in the examples folder.

# Minimal B-spline interpolation example

The following program ([[example_BSpline_minimal.f90(file)]]) interpolates six 2D points with a cubic B-spline and evaluates the curve. It needs only the FLIES library (`fpm run --example example_BSpline_minimal`).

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

# Advanced Examples
The examples provided in this section demonstrate the usage of the FLIES library 
for various spline interpolation and evaluation tasks. Each example is designed
to illustrate specific functionalities and can be used as a reference for 
implementing similar tasks in your own projects.

The data for the examples are provided in [[example_data.f90(file)]] module, which contains 
the necessary input points and parameters for each example.

## Bezier Curve
The example [[example_Bezier.f90(file)]] demonstrates how to create and manipulate Bezier curves using 
the FLIES library.

<img src="|media|/example_Bezier.png" alt="Bezier curve interpolation" width="600" />

## B-spline Curve Interpolation
The example [[example_BSpline.f90(file)]] demonstrates how to create an interpolating 
B-spline curve from a set of given points. Chord length parameterization as well as
centripetal parameterization is demonstrated.

<img src="|media|/example_BSpline.png" alt="B-spline interpolation" width="600" />

## B-spline Surface Approximation
The example [[example_surface.f90(file)]] demonstrates how to create a B-spline surface 
from an ijk-ordered grid of input points. The generated surface is written out as an
IGES file, which can be read into an arbitrary viewer e.g. FreeCAD.

This example also demonstrate, how to split a surface at provided parameter u or v.

<img src="|media|/example_surface.png" alt="B-spline interpolation" width="600" />

## B-spline Surface Lofting
The example [[example_loft_surface.f90(file)]] creates a blade-like surface by lofting through multiple
B-spline curves derived from NACA airfoil profiles. Unlike blending which interpolates
exactly, lofting uses least-squares approximation for smooth surface fitting.

**Demonstrates**:

- Generation of NACA 0012 (symmetric) and NACA 2412 (cambered) airfoil points
- Scaling and positioning airfoils at different span locations
- Creating B-spline curves from airfoil coordinates
- Automatic curve harmonization
- Surface approximation with control over smoothness vs. accuracy
- Deviation analysis between input curves and approximated surface

As output option an IGES file is generated in `output` directory.

<img src="|media|/example_loft_surface.png" alt="Lofted NACA airfoil sections" width="600" />

## B-spline Curve - Plane intersection
The example [[example_cp_intersection.f90(file)]] demonstrates how to compute 
the intersection between a B-spline curve and plane.

As output option an IGES file is generated in `output` directory.

<img src="|media|/example_cp_intersection.png" alt="Intersection curve and plane" width="600" />


## B-spline Curve - Surface Intersection
The example [[example_cs_intersection.f90(file)]] demonstrates how to compute the 
intersection points between a B-spline curve and a surface. A helix-like interpolated 
curve is intersected with a wavy B-spline surface using a Newton-Raphson method.
For each intersection the curve parameter, the surface parameters (u,v), the coordinates 
and the distance between the curve and surface point are reported.

## B-spline Plane - Surface Intersection
The example [[example_sp_intersection.f90(file)]] demonstrates how to compute the 
intersection curve between a B-spline surface and a tilted datum plane. The result 
is a fitted B-spline curve, which is verified against both the plane and the surface 
within the geometric tolerance.

As output option IGES files of the geometry and a VTK file of the intersection 
points are generated in `output` directory.

## B-spline Surface - Surface Intersection
The example [[example_ss_intersection.f90(file)]] demonstrates how to compute the 
intersection curve between two B-spline surfaces. As second surface a flat bilinear 
patch is used, so that the result can be cross-validated against the plane - surface 
intersection of the previous example.

As output option IGES files of the geometry and a VTK file of the intersection 
points are generated in `output` directory.