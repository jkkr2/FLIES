title: Theory Guide
author: Johannes Rieke
ordered_subpage: algorithm_intersection_plane_surface.md

# Literature
Below some valuable publications are mentioned, which have been used to build the fundamentals of FLIES.

* [deBoor2001] de Boor, C. (2001). *A Practical Guide to Splines*, revised ed. Applied Mathematical Sciences, vol. 27. Springer, New York.
* [Piegl1997] Piegl, L., Tiller, W. (1997). *The NURBS Book*, 2nd ed. Springer, Berlin, Heidelberg.
* [Patrikalakis2002] Patrikalakis, N. M., Maekawa, T. (2002). *Shape Interrogation for Computer Aided Design and Manufacturing*. Springer, Berlin, Heidelberg. [Online version](http://deslab.mit.edu/DesignLab/tmaekawa/book/mathe.pdf).
* [Dokken1997] Dokken, T. (1997). *Aspects of Intersection Algorithms and Approximation*. Dr. Scient. thesis, University of Oslo. [PDF](https://www.sintef.no/globalassets/upload/ikt/9011/geometri/gaia-ii/ph_d_dokken_1997.pdf)
* [Haron2012] Haron, H., Rehman, A., Adi, D. I. S., Lim, S. P., Saba, T. (2012). Parameterization method on B-spline curve. *Mathematical Problems in Engineering*, 2012, Article ID 640472. [doi:10.1155/2012/640472](https://doi.org/10.1155/2012/640472)

# Verification and Curve Approximation

## Choice of parameterization
The first verification case builds on the paper of [Haron2012]. It visualizes an interpolating 
B-spline. The results show the impact of different parameterization methods (chord and centripetal) on 
the B-spline shape. Below the basis functions of  order one to four are plotted.

The depicted row of points with a bell-like shape are interpolated by a cubic B-spline in the figure 
below. Different parameterization methods, arc-length and centripetal - are shown.
<img src="|media|/Haron2012_data_set_01.png" alt="Data set one of Haron" width="600" />

The 1st order basis functions for the centripetal parameterized curve are:
<img src="|media|/basis_func_order_01.png" alt="Data set one of Haron: non-vanishing basis function of order 1" width="800" />

The 2nd order basis functions for the centripetal parameterized curve are:
<img src="|media|/basis_func_order_02.png" alt="Data set one of Haron: non-vanishing basis function of order 2" width="800" />

The 3rd order basis functions for the centripetal parameterized curve are:
<img src="|media|/basis_func_order_03.png" alt="Data set one of Haron: non-vanishing basis function of order 3" width="800" />

The 4th order basis functions for the centripetal parameterized curve are:
<img src="|media|/basis_func_order_04.png" alt="Data set one of Haron: non-vanishing basis function of order 4" width="800" />


# Intersections

[Plane Surface Intersection](|page|/Theory/algorithm_intersection_plane_surface.html)