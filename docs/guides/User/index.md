title: User Guide

[TOC]

# Introduction

# Examples
The examples provided in this section demonstrate the usage of the FLIES library 
for various spline interpolation and evaluation tasks. Each example is designed
to illustrate specific functionalities and can be used as a reference for 
implementing similar tasks in your own projects.

The data for the examples are provided in `example_data` module, which contains 
the necessary input points and parameters for each example.

## Bezier Curve
The `example_Bezier` demonstrates how to create and manipulate Bezier curves using 
the FLIES library.

## B-spline Curve Approximation
The `example_BSpline` demonstrates how to approximate a B-spline curve from a set 
of control points.

## B-spline Surface Approximation
The `example_surface` demonstrates how to create a B-spline surface from an ijk-ordered 
grid of input points.

## B-spline Surface Lofting
The example `example_loft_surface` demonstrates how to create a B-spline surface 
by lofting through a set of B-spline curves.

## B-spline Curve - Plane intersection
The `example_intersection` demonstrates how to compute the intersection between 
a B-spline curve and plane.

## B-spline Curve - Surface Intersection
The `example_cs_intersection` demonstrates how to compute the intersection 
between a B-spline curve and surface.

## B-spline Plan - Surface Intersection
The `example_sp_intersection` demonstrates how to compute the intersection 
between a B-spline plane and surface.

## B-spline Surface - Surface Intersection
The `example_ss_intersection` demonstrates how to compute the intersection 
between two B-spline surfaces.