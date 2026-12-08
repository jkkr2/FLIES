---
project: FLIES
version: 0.1.0
summary: <p style="text-align: center"><img alt="FLIES" src="../../FLIES_icon.png" style="max-width: 100%; height: auto;"></p>
project_github: https://github.com/jkkr2/FLIES
author: Johannes Rieke
graph: true
source: true
docmark: <
predocmark: >
src_dir: ./src
    ./examples/src
output_dir: ./docs/html
media_dir: ./docs/pics
page_dir: ./docs/guides
license: BSD 3-Clause
display: public
    private
    protected
favicon: ./docs/pics/FLIES_favicon.png
md_extensions: markdown.extensions.toc
---

**FLIES** *Fortran Library for Interpolating and Evaluating Splines*

A lightweight, pure Fortran, object based, open source spline library for operations 
on B-spline based shapes as e.g. wings or rotor blades.
It is written in modern Fortran (Fortran 2003/2008) and has the goal to provide 
easy-to-use classes with high level interfaces.

The aim is to provide basic B-spline functionality typically used to create lifting surfaces such as
wings or rotor blades: interpolation of 2D airfoil shapes, their blending to a lifting surface, and the
extraction of curves and intersections of the surface with planes. It is explicitly not intended as a
general purpose CAD kernel.

See the [Guides](|page|/index.html) for theory and usage, and the source repository on
[GitHub](https://github.com/jkkr2/FLIES) for build instructions.
