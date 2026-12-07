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

A lightweight, object based, open source spline library in modern Fortran. It provides
B-spline and NURBS curves and surfaces with high level interfaces.

The aim is to provide basic B-spline functionality typically used to create lifting surfaces such as
wings or rotor blades: interpolation of 2D airfoil shapes, their blending to a lifting surface, and the
extraction of curves and intersections of the surface with planes. It is explicitly not intended as a
general purpose CAD kernel.

![Data set one of Haron](|media|/Haron2012_data_set_01.png)

See the [Guides](|page|/index.html) for theory and usage, and the source repository on
[GitHub](https://github.com/jkkr2/FLIES) for build instructions.
