title: Intersection Plane-Surface (old)

[TOC]

# Algorithm Description: `intersect_surface_plane_old`

## Scope

This note describes the current implementation of
`intersect_surface_plane(surface, plane, inter_curve, ...)` in
`src/FLIES_core_intersection.f90`.

The routine computes the intersection between a B-spline surface `S(u,v)` and a datum plane,
and returns:

- an approximated intersection B-spline curve `inter_curve`
- optional ordered intersection points `points(:, :)`
- optional ordered surface parameters `par_surface(:, :)`
- `status` and optional `n_intersect`

The implementation is a staged procedure:

1. adaptive subdivision count estimation
2. adaptive parameter-grid construction
3. signed-distance sampling on the grid
4. marching-cell seed extraction
5. Newton refinement and node merging
6. exact boundary-edge intersection recovery
7. graph ordering, polyline densification, and B-spline fitting

The `plane` argument is itself also represented as a B-spline surface object. In this code base,
`b_spline_plane` is a degree-$$1$$ surface in both parameter directions, so its control points define
the corners, edges, and finite extent of a planar patch rather than only an abstract infinite plane.

---

## 1. Geometry and scalar equation

Let the plane be represented by:

- a degree-`1` B-spline surface patch in both parameter directions
- normal vector `n = plane%normal()`
- reference point `p0 = plane%reference_point()`

So geometrically the plane input is a finite planar B-spline patch. Its control net defines the
visible patch limits and boundary edges.

Let the surface be $$S(u,v)$$ with $$u, v in [0,1]$$.

The intersection is defined as the zero set of the scalar field

$$f(u,v) = n · (S(u,v) - p0)$$

The routine therefore searches for points in parameter space where

$$f(u,v) = 0$$

and then approximates the resulting point set by an ordered B-spline curve.

Because this scalar equation uses only `n` and `p0`, the numerical zero test is performed against
the supporting geometric plane of the patch. In other words, the input object is a finite degree-$$1$$
B-spline plane patch, but the signed-distance equation itself is the infinite-plane equation derived
from that patch.

Simple sketch of the finite planar B-spline patch:

```text
plane patch control net / patch extent

  P01 ------------------------- P11
   |                             |
   |      finite plane patch     |
   |      (degree 1 in u,v)      |
   |                             |
  P00 ------------------------- P10

supporting plane = infinite plane through the patch
intersection test uses the supporting plane normal and reference point
```

---

## 2. High-level structure

The routine has four main computational phases plus post-processing:

1. **Adaptive global resolution estimate**
2. **Adaptive grid sampling and marching-cell extraction**
3. **Exact boundary-edge intersections**
4. **Connectivity ordering and curve fitting**

Recent changes in the implementation are reflected directly in the routine:

- nonuniform parameter grids are now used in both `u` and `v`
- same-sign cells can trigger local midpoint subdivision if they look suspicious
- newly inserted boundary nodes are connected into the segment graph
- the ordered polyline is densified before final curve fitting

---

## 3. Adaptive global subdivision estimate

Before building the sampling grid, the routine calls:

- `estimate_surface_plane_subdivisions(surface, base_num_subdiv, geom_tol, nu, nv, edge_sub_u, edge_sub_v)`

This produces directional counts `nu` and `nv`, and higher-resolution boundary counts
`edge_sub_u` and `edge_sub_v`.

### 3.1 Physical span estimate

A `7 x 7` probe grid is evaluated on the surface.

From those samples, the code estimates:

- `span_u`: maximum physical length of sampled iso-`v` lines
- `span_v`: maximum physical length of sampled iso-`u` lines

So the algorithm measures physical size in each parameter direction instead of assuming
that equal parameter steps imply equal Cartesian motion.

### 3.2 Base anisotropic counts

The reference span is

$$span_ref = max(0.5 * (span_u + span_v), 100 * geom_tol, eps)$$

and the initial directional counts are scaled as

$$nu ~ base_num_subdiv * span_u / span_ref$$

$$nv ~ base_num_subdiv * span_v / span_ref$$

with a lower bound of $$8$$ subdivisions per direction.

This makes the coarse grid globally anisotropic when the surface is physically more extended
in one direction.

### 3.3 Curvature-based refinement

The routine then samples first and second derivatives and estimates directional curvature by

$$kappa_u ≈ |S_u x S_uu| / |S_u|^3$$

$$kappa_v ≈ |S_v x S_vv| / |S_v|^3$$

If curvature is large, the directional counts are increased further using a curvature-limited
step estimate of the form

$$step_curv ~ sqrt(8 * shape_tol / kappa)$$

with

$$shape_tol = max(0.25 * base_step, 50 * geom_tol)$$

and

$$base_step = span_ref / max(base_num_subdiv, 8)$$

### 3.4 Boundary-edge sampling counts

The four surface boundary edges are later intersected separately. Their sampling counts are
derived from the surface counts as

$$edge_sub_u = max(100, 2 * nu)$$

$$edge_sub_v = max(100, 2 * nv)$$

with upper caps in the implementation.

---

## 4. Adaptive parameter-grid construction

After the global counts are known, the routine builds nonuniform parameter grids by calling:

- `build_surface_plane_parameter_grid(surface, 'u', nu, u_grid)`
- `build_surface_plane_parameter_grid(surface, 'v', nv, v_grid)`

This is one of the key recent changes.

### 4.1 Directional profile sampling

For one direction, the routine samples a one-dimensional profile with `33` points and, for each
profile point, probes `9` cross-sections.

For the selected marching direction, it estimates:

- directional speed `|S_u|` or `|S_v|`
- directional curvature `|S_u x S_uu| / |S_u|^3` or `|S_v x S_vv| / |S_v|^3`

At each profile location, the code stores the maximum directional speed and curvature over the
cross-direction probes.

### 4.2 Weight function

From the sampled profile, a local weight is formed as

$$w(p) = max(speed(p), eps) * (1 + sqrt(max(0, curvature(p) * span_est)))$$

where `span_est` is an estimated physical span of that parameter direction.

Large speed increases point density where a parameter step produces large Cartesian motion.
Large curvature increases point density where the zero set is more likely to bend sharply.

### 4.3 Inversion of cumulative weight

The cumulative weight is integrated numerically along the profile. Interior grid points are then
placed so that each interval carries approximately equal cumulative weight.

Equivalently, if $$W(p)$$ denotes the cumulative weight, the grid tries to satisfy

$$W(p_k) ≈ k / N * W(1)$$

for `k = 0, ..., N`.

This produces nonuniform grids:

- `u_grid(0:nu)`
- `v_grid(0:nv)`

with $$u_grid(0)=0$$, $$u_grid(nu)=1$$, $$v_grid(0)=0$$, $$v_grid(nv)=1$$.

Simple sketch of the nonuniform parameter grid:

```text
v
^   v_grid(nv)   o----o--o-----o
|                |    |  |     |
|                o----o--o-----o
|                |    |  |     |
|                o----o--o-----o
|                |    |  |     |
|   v_grid(0)    o----o--o-----o
+----------------------------------> u
                 ^    ^  ^     ^
               u_grid(0) ... u_grid(nu)

spacing is not required to be uniform in either direction
```

---

## 5. Phase 1: signed-distance sampling on the adaptive grid

The scalar field is sampled at every adaptive grid node:

$$f_ij = f(u_grid(i), v_grid(j)) = n · (S(u_grid(i), v_grid(j)) - p0)$$

and stored in

- `f_grid(0:nu, 0:nv)`

The implementation evaluates the entire `(nu+1) x (nv+1)` grid before cell processing.

---

## 6. Phase 2: marching-cell extraction

Each parameter cell

$$[u_i, u_{i+1}] x [v_j, v_{j+1}]$$

is processed from the four corner values

- $$f00 = f(u_i,     v_j)$$
- $$f10 = f(u_{i+1}, v_j)$$
- $$f01 = f(u_i,     v_{j+1})$$
- $$f11 = f(u_{i+1}, v_{j+1})$$

### 6.1 Regular active cells

If the corner signs are not all strictly positive and not all strictly negative, the cell is sent to

- `process_surface_plane_cell(...)`

for standard marching-squares style extraction.

### 6.2 Suspicious same-sign cells

If all four corners have the same strict sign, the cell is normally inactive. However, the current
implementation performs an additional check for potentially missed interior contact.

The cell center is sampled:

$$u_c = 0.5 * (u_left + u_right)$$

$$v_c = 0.5 * (v_bottom + v_top)$$

$$f_c = f(u_c, v_c)$$

The directional derivatives of `f` at the center are

$$f_u = n · S_u(u_c, v_c)$$

$$f_v = n · S_v(u_c, v_c)$$

and the code estimates a first-order variation scale over the cell by

$$grad_span = |f_u| * (u_right - u_left) + |f_v| * (v_top - v_bottom)$$

Let

$$max_corner_abs = max(|f00|, |f10|, |f01|, |f11|)$$

The cell is marked suspicious if the center value is small relative to the corner values, or if the
estimated gradient span is small while the center value remains comparatively small.

If suspicious, the cell is subdivided once into four subcells using midpoint samples:

- $$fm0 = f(u_mid,  v_bottom)$$
- $$fm1 = f(u_mid,  v_top)$$
- $$f0m = f(u_left, v_mid)$$
- $$f1m = f(u_right,v_mid)$$
- $$fc  = f(u_mid,  v_mid)$$

and each of the four subcells is processed with the same marching-cell routine.

This increases the chance of detecting narrow or near-tangent features that do not appear in the
original cell corners.

Simple sketch of one parameter-space cell:

```text
        (u_left, v_top)               (u_right, v_top)
              f01 ------------------------- f11
               |                           |
               |           cell            |
               |         (u,v) scan        |
               |                           |
              f00 ------------------------- f10
     (u_left, v_bottom)            (u_right, v_bottom)
```

---

## 7. Cell-level intersection extraction

The routine `process_surface_plane_cell(...)` performs the local marching step.

### 7.1 Edge activation and linear seed interpolation

For each of the four cell edges, the routine checks whether:

- one endpoint already lies on the plane: $$|f| < gtol$$, or
- the edge brackets a sign change: $$f_a * f_b < 0$$

If so, a seed point is placed on the edge by linear interpolation:

$$alpha = f_a / (f_a - f_b)$$

clamped to $$[0,1]$$.

Examples:

- on a bottom edge, `u = u_left + alpha * (u_right - u_left)`, `v = v_bottom`
- on a left edge,   `u = u_left`, `v = v_bottom + alpha * (v_top - v_bottom)`

### 7.2 Local duplicate collapse

If several edge tests generate the same corner seed, the routine removes those duplicates before
refinement.

### 7.3 Accepted edge configurations

After duplicate collapse, the routine keeps only cells with:

- $$n_edge = 2$$, producing one segment, or
- $$n_edge = 4$$, producing two segments

Other local configurations are discarded.

---

## 8. Newton refinement of surface-plane seeds

Each seed `(u_seed, v_seed)` is refined by:

- `append_surface_plane_node(...)`
- internally calling `refine_surface_plane_seed(...)`

At a current iterate `(u,v)`, the scalar residual is

$$f = n · (S(u,v) - p0)$$

and the derivatives are

$$f_u = n · S_u(u,v)$$

$$f_v = n · S_v(u,v)$$

The routine uses the minimum-norm Newton update for one equation in two unknowns:

$$[Δu, Δv] = -f * [f_u, f_v] / (f_u^2 + f_v^2)$$

This can be interpreted as the pseudo-inverse step for the $$1 x 2$$ Jacobian $$[f_u  f_v]$$.

The parameters are updated as

$$u <- clamp(u + step * Δu, 0, 1)$$

$$v <- clamp(v + step * Δv, 0, 1)$$

with a short backtracking line search that halves `step` if $$|f|$$ does not decrease.

The refinement stops if:

- $$|f| < gtol$$, or
- $$Δu^2 + Δv^2 < tol^2$$

If $$f_u^2 + f_v^2$$ is too small, refinement is aborted for that seed.

---

## 9. Global node merging and segment creation

Refined seeds are inserted into global buffers:

- `u_buf(:)`
- `v_buf(:)`
- `pt_buf(:, :)`

### 9.1 Duplicate merging

Two refined nodes are considered the same if their scaled parameter distance is small:

$$d_scaled = sqrt(((u1-u2)^2)/(dup_tol_u^2) + ((v1-v2)^2)/(dup_tol_v^2))$$

If $$d_scaled < 0.5$$, the existing node is reused.

The tolerances are set from the coarse directional resolution:

$$dup_tol_u = 2 / nu$$

$$dup_tol_v = 2 / nv$$

### 9.2 Segment insertion

If a cell yields two refined nodes, one segment is stored.

If a cell yields four refined nodes, the ambiguity is resolved using the sign of the cell-center value
$$f_center = f(u_c, v_c)$$.

The routine then inserts the corresponding pair of segments into:

- `seg_start(:)`
- `seg_end(:)`

This graph is later used to order the final point set.

---

## 10. Phase 3: exact boundary-edge intersections

After all interior cells are processed, the routine intersects the four surface boundary curves with
the plane:

- `v = 0`
- `v = 1`
- `u = 0`
- `u = 1`

Each edge is extracted by `surface%extract_curve(...)` and solved with
`intersect_curve_plane(...)`.

### 10.1 Mapping boundary-curve parameters back to surface parameters

The returned curve parameter is mapped back to the corresponding surface parameter and then
normalized to $$[0,1]$$ using the relevant surface knot range.

For example, on a `v = const` edge:

$$u_seed = (t - U_start) / (U_end - U_start)$$

and on a `u = const` edge:

$$v_seed = (t - V_start) / (V_end - V_start)$$

### 10.2 Replacement of nearby interior seeds

If a recovered boundary point is near an existing interior seed in scaled parameter distance, the
interior seed is replaced by the exact boundary result.

### 10.3 Connection of new boundary nodes to the graph

If the boundary point is new, it is inserted as a new node and then passed to

- `connect_surface_plane_boundary_node(...)`

This routine attempts to connect the new node to a nearby graph endpoint, preferring existing
degree-$$1$$ nodes and then isolated degree-$$0$$ nodes. This is another recent change and helps keep
exact boundary hits inside the segment topology used for ordering.

---

## 11. Connectivity-based ordering

The node/segment graph is ordered by

- `order_surface_plane_nodes_by_segments(...)`

The routine constructs degree counts and a small adjacency list per node from the stored segment
graph, identifies connected components, and returns the traversal order of the longest connected
component.

If a component has open ends, traversal starts from a degree-1 node. Otherwise it starts from any
node in the component and walks through its adjacency.

The outputs of this stage are:

- `ordered_pts(:, :)`
- `ordered_u(:)`
- `ordered_v(:)`

---

## 12. Polyline densification before fitting

Before fitting the final B-spline curve, the ordered polyline is densified by

- `densify_surface_plane_fit_points(...)`

This is a recent post-processing improvement.

### 12.1 Midpoint test on each segment

For each consecutive pair of ordered points, the routine forms a midpoint seed in parameter space:

$$u_mid = 0.5 * (u_left + u_right)$$

$$v_mid = 0.5 * (v_left + v_right)$$

This midpoint is refined back onto the true intersection using the same Newton routine.

### 12.2 Deflection criterion

Let

- `p_left`, `p_right` be the segment endpoints
- `p_mid` be the refined midpoint
- $$p_chord = 0.5 * (p_left + p_right)$$

Then the chord deflection is

$$sagitta = |p_mid - p_chord|$$

and the segment length is

$$seg_len = |p_right - p_left|$$

The segment is marked for refinement if

$$sagitta > max(10 * gtol, 0.02 * seg_len)$$

### 12.3 Parameter-jump criterion

Even if the geometric deflection is small, the segment is also refined if its parameter jump is large:

- $$|u_right - u_left| > max(4 * tol, 0.75 * dup_tol_u)$$, or
- $$|v_right - v_left| > max(4 * tol, 0.75 * dup_tol_v)$$

Up to four refinement passes are performed.

The result is a denser ordered polyline:

- `fit_pts(:, :)`
- `fit_u(:)`
- `fit_v(:)`

which is better suited for final cubic interpolation.

---

## 13. Final B-spline fitting

The final curve is created by

`inter_curve%create(min(3, num_fit - 1), fit_pts, method='chord_length')`

So the degree is clamped to:

- at most `3`, and
- at most `num_fit - 1`

The fitted curve is therefore a chord-length-parameterized interpolating B-spline through the
densified ordered points.

If optional outputs are requested, the routine also returns:

- `points = fit_pts`
- `par_surface(1,:) = fit_u`
- `par_surface(2,:) = fit_v`

---

## 14. Output and status behavior

The routine uses the following practical output behavior:

- if fewer than two nodes are found, `status = 1`
- if ordering yields fewer than two ordered nodes, `status = 1`
- otherwise the fitted intersection curve is returned with `status = 0`

When requested, `n_intersect` reports the number of ordered points after the current processing stage,
and finally the number of fit points after densification.

---

## 15. Summary of the implemented method

The current `intersect_surface_plane(...)` routine is a descriptive sequence of:

1. adaptive global span- and curvature-based subdivision estimation
2. locally adaptive nonuniform parameter-grid generation
3. signed-distance evaluation of $$f(u,v) = n · (S(u,v) - p0)$$
4. marching-cell extraction with linear edge interpolation
5. minimum-norm Newton refinement of seeds
6. parameter-space duplicate merging and segment-graph construction
7. exact boundary-edge intersection recovery and graph connection
8. connectivity-based ordering of the longest component
9. midpoint-based densification of the ordered trace
10. chord-length cubic B-spline fitting

In short, the implementation is a surface-plane zero-set extractor built around adaptive sampling,
local Newton correction, graph ordering, and curve fitting, with recent improvements aimed at local
anisotropy, suspicious-cell recovery, boundary-topology integration, and more reliable final fitting.

---

## 16. References and related sources

This document describes the current implementation in `src/FLIES_core_intersection.f90`. The
sources below are relevant as background for subdivision, marching, Newton refinement, spline
approximation, and CAD-style intersection algorithms.

### 16.1 Patrikalakis and Maekawa

Patrikalakis, N. M., and Maekawa, T.
`Shape Interrogation for Computer Aided Design and Manufacturing`.
Springer, 2002.

Relevant material in this reference includes:

- differential geometry of parametric curves and surfaces
- curve/surface and surface/surface intersection formulation
- subdivision strategies for geometric interrogation
- Newton-type iterative correction methods
- topological and numerical issues in surface intersection

Particularly relevant are the chapters and sections covering:

- parametric surface differential properties
- intersection of curves and surfaces
- intersection of two parametric surfaces
- numerical root-finding and subdivision methods for interrogation

Online edition:

- `https://web.mit.edu/hyperbook/Patrikalakis-Maekawa-Cho/`

### 16.2 SISL and SINTEF related sources

The implementation uses ideas commonly associated with SISL-style spline interrogation, especially
coarse sampling, local correction, tolerance-based duplicate removal, and boundary treatment.

Relevant SISL-related references include:

- Dokken, T.
  `Aspects of Intersection Algorithms and Approximation`.
  Doctoral thesis, University of Oslo / SINTEF, 1997.

- SISL technical documentation and source-code routine families such as:
  - `s1850`
  - `s1859`
  - `s1770`
  - `s1771`
  - `s1772`

These routine families are commonly associated with:

- surface-plane and surface-surface intersection initialization
- marching / trace refinement
- point and curve correction iterations
- closest-point and local Newton-style improvement

Public SISL project page:

- `https://github.com/SINTEF-Geometry/SISL`

### 16.3 OCC / Open CASCADE related sources

Open CASCADE Technology is another important practical reference for parametric intersection
algorithms. Relevant OCC modules and classes include:

- `IntPatch_Intersection`
- `IntPatch_PrmPrmIntersection`
- `GeomInt_IntSS`
- `ApproxInt_*`
- `Extrema_ExtCS`

These are relevant for:

- initialization before tracing
- local parametric correction
- boundary-aware intersection handling
- approximation of intersection polylines or lines by spline curves

Public OCC resources:

- `https://dev.opencascade.org/`
- `https://github.com/Open-Cascade-SAS/OCCT`

### 16.4 Additional spline reference

Piegl, L., and Tiller, W.
`The NURBS Book`, 2nd ed.
Springer, 1997.

Relevant topics include:

- evaluation of B-spline and NURBS curves and surfaces
- first and second derivatives of spline surfaces
- knot-vector interpretation and parameter normalization
- spline approximation and interpolation basics

### 16.5 Relation to the current implementation

The current `intersect_surface_plane(...)` routine is not a literal implementation of a single SISL
or OCC algorithm. It is better viewed as a practical hybrid that uses standard CAD interrogation
ideas:

- adaptive subdivision from physical span and curvature
- nonuniform parameter sampling
- marching-cell style seed extraction
- minimum-norm Newton refinement for $$f(u,v)=0$$
- exact boundary-edge recovery
- ordered-point densification and B-spline fitting

So these references are best read as algorithmic background and design lineage for the current
implementation.