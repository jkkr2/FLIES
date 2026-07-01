title: Intersection Plane-Surface

[TOC]

# Algorithm Description: `intersect_surface_plane`

## Scope

This note describes the implementation of
`intersect_surface_plane(surface, plane, inter_curves, n_curves, status, ...)`
in `src/FLIES_core_inters_sp.f90`.

The routine computes the intersection between a B-spline surface $$S(u,v)$$ and a
`b_spline_plane`, and returns:

- one or more approximated intersection B-spline curve components in `inter_curves(:)`
- the number of returned components in `n_curves`
- a status code in `status`
- optionally, the final ordered polyline components in `inter_comp(:)`

Compared with `intersect_surface_plane_old`, this implementation is organized as a
patch-based workflow. The surface is first partitioned into local `C2` patches, each
patch is traced independently in normalized local coordinates, and the local traces are
then reassembled globally.

The high-level stages are:

1. coefficient-level plane test on the control net
2. subdivision into local `C2` surface patches
3. local surface-plane tracing on each patch in `[0,1] x [0,1]`
4. global reassembly of patchwise components by endpoint matching
5. optional clipping to the finite extent of the `b_spline_plane`
6. final B-spline creation for each active component

---

## 1. Geometry and meaning of the plane input

The plane input is a `b_spline_plane`, i.e. a degree-$$1$$ B-spline surface patch.
Its geometry has two related interpretations:

- **supporting plane**: defined by
  - `n = plane%normal()`
  - `p0 = plane%reference_point()`
- **finite plane patch**: defined by the four plane corner control points

The signed-distance equation used during tracing is

$$f(u,v) = n · (S(u,v) - p0)$$

so the zero search itself is performed against the infinite supporting plane.

Optionally, the result can afterwards be clipped to the finite plane patch extent by
setting

- `consider_plane_bounds = .true.`

This separates the robust infinite-plane tracing from the final finite-plane trimming.

Simple sketch:

```text
finite plane patch

  P01 ------------------------- P11
   |                             |
   |      visible plane patch    |
   |                             |
  P00 ------------------------- P10

supporting plane = infinite plane through the patch
tracing uses the supporting plane
optional post-processing clips to the finite patch
```

---

## 2. Routine outputs and status codes

The routine returns multiple components because a surface-plane intersection may consist
of several disconnected curves.

Status codes used by the implementation are:

- `0`: success, at least one curve component returned
- `1`: no curve components found
- `2`: the complete surface is contained in the plane within tolerance
- `3`: at least one local patch is contained in the plane; overlap regions are excluded

If `inter_comp(:)` is requested, each entry stores the final ordered polyline used to
build the corresponding B-spline curve:

- `pts(:, :)`: Cartesian points
- `uv(:, :)`: surface parameters on the original surface

---

## 3. Phase 1: coefficient-level plane test

Before any marching starts, the routine calls

- `plane_residual_control_maxabs(surface, plane, patch_maxabs)`

This computes the maximum absolute scalarized control coefficient of the surface control
net with respect to the plane equation.

For a non-rational surface the coefficient is

$$c_{ij} = n · P_{ij} - d$$

with

$$d = n · p0$$

For a rational surface the homogeneous weight is included conservatively.

If the maximum coefficient magnitude is smaller than `geom_tol`, the full surface is
considered to lie in the plane and the routine returns immediately with status `2`.

The same test is later reused on each extracted patch. If one local patch is fully
contained in the plane, that patch is skipped and the global status is upgraded to `3`.

---

## 4. Phase 2: partition of the surface into local `C2` patches

The new algorithm does not trace the whole surface as one global marching grid unless it
is already sufficiently smooth as a single patch.

Instead, each knot direction is partitioned with

- `compute_c2_intervals(surface%knot_vector%u, surface%order(1), surface%num_cpoints(1))`
- `compute_c2_intervals(surface%knot_vector%v, surface%order(2), surface%num_cpoints(2))`

The routine inspects unique knot values and multiplicities. A new interval boundary is
introduced whenever the next knot multiplicity would reduce continuity below `C2`, or
when the parameter range ends.

This yields rectangular subdomains

`[u_lo, u_hi] x [v_lo, v_hi]`

that are suitable for local tracing.

### 4.1 Patch extraction

For each interval pair, the routine calls

- `extract_surface_patch(surface, u_lo, u_hi, v_lo, v_hi, patch)`

The extraction uses the existing surface `split` operation in `u` and `v`. The returned
patch is reparameterized to a normalized local domain

`(u_loc, v_loc) in [0,1] x [0,1]`

This normalization is important because every local tracing call uses the same patch
algorithm independent of the original global parameter spans.

### 4.2 One-patch special case

If both interval lists contain exactly one interval, the original surface is already
handled as one normalized tracing domain and no patch extraction loop is needed.

---

## 5. Phase 3: local tracing on one normalized patch

Each patch is processed by

- `intersect_surface_plane_patch_components(...)`

This routine returns one or more ordered local polyline components in patch coordinates.
It is the local engine of the new algorithm.

Its own stages are:

1. adaptive patch subdivision estimate
2. adaptive parameter-grid construction
3. signed-distance sampling on the patch grid
4. marching-cell seed extraction
5. Newton refinement and duplicate collapse
6. exact patch-boundary recovery
7. graph extraction and component ordering

### 5.1 Adaptive patch resolution

The routine calls

- `estimate_surface_plane_subdivisions_alt(surface, base_num_subdiv, gtol, nu, nv, edge_sub_u, edge_sub_v)`

This estimates:

- `nu`, `nv`: grid counts for the patch interior
- `edge_sub_u`, `edge_sub_v`: higher-resolution counts for patch-boundary curve-plane intersections

The estimate uses physical span and directional curvature probes, similarly to the old
routine, but now applied patchwise.

### 5.2 Nonuniform parameter grid on the patch

The local grid is built with

- `build_surface_plane_parameter_grid_alt(surface, 'u', nu, u_grid)`
- `build_surface_plane_parameter_grid_alt(surface, 'v', nv, v_grid)`

The grid is nonuniform. More grid density is placed where directional speed or curvature
is larger.

This improves local tracing efficiency because each patch receives resolution adapted to
its own geometric complexity.

### 5.3 Signed-distance sampling

For each patch grid node the scalar field

$$f_{ij} = n · (S_{patch}(u_i, v_j) - p0)$$

is sampled and stored in `f_grid`.

### 5.4 Marching-cell extraction with boundary suppression on internal patch edges

Each cell is processed by

- `process_surface_plane_cell_alt(...)`

The routine detects edge sign changes or near-zero values and builds linear seeds on the
cell edges. These seeds are then refined by

- `append_surface_plane_node_alt(...)`
- `refine_surface_plane_seed_alt(...)`

A key detail of the patch-based method is that patch edges that are **internal** to the
full surface decomposition are not treated as global surface boundaries. The logical flags

- `is_global_u_min`, `is_global_u_max`
- `is_global_v_min`, `is_global_v_max`

are passed into the local routine so that only true outer surface boundaries are handled
as open limits. This avoids artificial termination of a curve on an internal patch seam.

### 5.5 Suspicious same-sign cells

If all four cell corners have the same sign, the cell is usually skipped.

However, the implementation checks whether the cell still looks suspicious using:

- midpoint residual magnitude
- directional residual derivative span
- corner residual magnitudes

If the cell is suspicious, it is subdivided into four subcells and each subcell is tested
again. This helps recover narrow crossings that a coarse cell might otherwise miss.

### 5.6 Exact patch-boundary recovery

After cell marching, the four patch boundary curves are intersected exactly with the plane
using the public routine

- `intersect_curve_plane(...)`

These recovered boundary points are inserted into the local node set and connected into the
local graph by

- `connect_surface_plane_boundary_node_alt(...)`

This step is important when an intersection curve starts or ends on a patch edge or when a
marching grid alone would undersample the boundary behavior.

### 5.7 Local graph ordering

The local node/segment graph is converted into ordered connected components by

- `extract_surface_plane_component_orders(...)`

Each connected graph component is walked from a degree-$$1$$ node if available; otherwise an
arbitrary node is used, which also permits closed loops.

The result of one patch is therefore not a single curve, but a list of ordered local
components.

---

## 6. Phase 4: mapping local patch traces back to the global surface

Every local component returned by one patch still stores patch-local parameters in
$$[0,1] x [0,1]$$.

Before global accumulation, the routine calls

- `map_component_to_global_params(local_component, u_lo, u_hi, v_lo, v_hi)`

This applies the affine map

`u = u_lo + u_loc * (u_hi - u_lo)`

`v = v_lo + v_loc * (v_hi - v_lo)`

The 3D points remain unchanged because they already lie on the original geometric surface.
Only the stored `uv` values are converted back to the original surface parameterization.

The mapped components are appended to `all_components(:)`.

---

## 7. Phase 5: global reassembly across patch seams

After all patches are processed, the accumulated components are merged globally by

- `merge_component_list(all_components, uv_tol, xyz_tol)`

Two components are merged if one pair of endpoints matches within parameter-space or
Cartesian tolerance. The helper

- `try_merge_components(...)`

checks all four endpoint pairings:

- tail-to-head
- tail-to-tail
- head-to-head
- head-to-tail

and reverses one or both components when needed so concatenation always becomes a tail to
head append.

This is the reassembly step that converts independent patchwise traces into full global
intersection components.

---

## 8. Optional finite-plane clipping

If the optional argument

- `consider_plane_bounds = .true.`

is supplied, the globally merged components are clipped to the finite rectangular domain of
`b_spline_plane`.

This is handled after global reassembly, not during the local zero search.

### 8.1 Plane bounds frame

The routine builds an affine frame from the plane corner control points using

- `build_plane_bounds_frame(plane, frame)`

with

- `origin = P00`
- `edge_u = P10 - P00`
- `edge_v = P01 - P00`

From this, dual vectors are formed so any point on the supporting plane can be projected
into finite plane-patch coordinates:

- `plane_u`
- `plane_v`

A point is inside the finite patch if

$$plane_u in [0,1]$$ and $$plane_v in [0,1]$$

up to a tolerance derived from `tol` and `geom_tol`.

### 8.2 Polyline clipping against the unit square

Each polyline segment is projected into plane-patch coordinates and clipped against the
unit square by

- `clip_plane_bounds_segment(...)`

This is done on the polyline parameter interval, so the algorithm can detect where a global
intersection component enters or exits the finite plane patch.

### 8.3 Boundary-constrained endpoint refinement

Whenever clipping creates a new endpoint, the surface parameters are not kept at the simple
segment interpolation value. Instead the code refines them with

- `refine_surface_plane_boundary_seed_alt(...)`

This constrained Newton step enforces two conditions simultaneously:

1. the point remains on the supporting plane
2. the point lies on the selected plane boundary
   - `plane_u = 0`
   - `plane_u = 1`
   - `plane_v = 0`
   - `plane_v = 1`

This is the key step that makes the final clipped endpoints geometrically consistent with
both the surface-plane intersection and the finite plane border.

### 8.4 Splitting and preserving order

Clipping may split one global component into several bounded components. The helper

- `clip_component_to_plane_bounds(...)`

preserves the traversal order of the original polyline and emits one or more clipped
components. Afterwards the routine calls `merge_component_list(...)` again so any boundary
coincidences introduced by clipping are cleaned up.

---

## 9. Final curve creation

For every active final component, the routine creates one B-spline curve by calling

- `create_curve_from_component(component, CURVE_DEGREE, curve)`

The current maximum degree is

- `CURVE_DEGREE = 3`

The behavior is:

- `n = 0`: create a degenerate fallback curve
- `n = 1`: create a degree-$$1$$ two-point degenerate curve with identical endpoints
- `n >= 2`: create a chord-length interpolated B-spline curve of degree $$min(3, n-1)$$

The final array `inter_curves(:)` therefore contains one B-spline curve per active final
polyline component.

---

## 10. Differences to `intersect_surface_plane_old`

The most important conceptual differences are:

1. **patch-based decomposition**
   - old routine traced the full surface globally
   - new routine first partitions the surface into local `C2` patches

2. **multi-component output by design**
   - old routine returned one curve
   - new routine returns `inter_curves(:)` and `n_curves`

3. **global seam reassembly**
   - local patch traces are merged afterwards by endpoint matching

4. **patch overlap handling**
   - local patches completely contained in the plane are detected and skipped
   - status `3` reports this partial-overlap situation

5. **optional finite-plane clipping**
   - new routine can explicitly limit the result to the finite `b_spline_plane` extent
   - clipped endpoints are refined on the exact plane border

---

## 11. Summary of the new workflow

The new `intersect_surface_plane` can be summarized as:

1. test the full surface against the plane control-net residual
2. partition the parameter domain into locally smooth `C2` rectangles
3. extract each rectangle as a normalized patch
4. trace surface-plane components locally on each patch
5. map local parameters back to global surface parameters
6. merge patch components across internal seams
7. optionally clip the merged result to the finite plane patch
8. convert each final polyline component into a B-spline curve

This organization makes the algorithm better aligned with a patchwise D2PSXT-style workflow
while still reusing the existing FLIES evaluation, splitting, and curve-plane intersection
infrastructure.
