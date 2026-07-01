title: DT_NURBS Plane-Surface intersection

[TOC]

# Plane-Surface Intersection Algorithm in `D2PSXT`

## Scope

This note describes the algorithm implemented by `D2PSXT` and its key called 
subroutines for computing the intersection of a plane with a B-spline surface.

The focus is strictly on the **geometric and numerical algorithm**. Memory 
management and general data handling are intentionally omitted.

---

## 1. Main idea

`D2PSXT` does not intersect the plane with the surface directly in Cartesian space.  
Instead, it converts the problem into a **zero-contour problem in parameter space**.

Let the B-spline surface be

$$S(u,v)$$

and let the plane be represented by a linear equation.  
The routine forms a scalar spline field

$$g(u,v) = \text{plane}(S(u,v))$$

$$g(u,v) = n \cdot S(u,v) - d$$

where `n` is the plane normal and `d` is the plane offset.

Then the plane-surface intersection is exactly the set of points where

$$g(u,v)=0$$

So the algorithm reduces:

- **surface-plane intersection**
- to
- **zero-set extraction of a scalar B-spline surface**

---

## 2. High-level structure of `D2PSXT`

The routine proceeds in the following stages:

1. Convert the input surface into a scalar spline field representing signed plane evaluation.
2. Detect the special case where the plane contains the whole surface.
3. Subdivide the parameter domain into local `C2` patches.
4. For each patch:
   - trim to the patch
   - normalize the patch domain to the unit square
   - compute the local zero contours
5. Merge all local contour pieces into global intersection components.

This is therefore a **patch-based contour extraction algorithm**.

---

## 3. Scalarization of the surface

The first essential step is to replace the original surface coefficients by 
coefficients of the scalar field induced by the plane equation.

Conceptually, if the surface has control data for several dependent coordinates, 
the routine forms a linear combination using the plane coefficients and a constant 
offset. The result is a new spline surface with:

- the same parameterization structure
- one scalar dependent value
- zero set equal to the plane/surface intersection

This is the key reduction that makes the rest of the algorithm possible.

Let the surface be

$$S(u,v) = \big(S_1(u,v), S_2(u,v), \dots, S_{NDP}(u,v)\big)$$

and let the plane be given by

$$a_1 x_1 + a_2 x_2 + \dots + a_{NDP} x_{NDP} - d = 0$$

Then `D2PSXT` constructs a scalar spline field

$$g(u,v) = a_1 S_1(u,v) + a_2 S_2(u,v) + \dots + a_{NDP} S_{NDP}(u,v) - d$$

The plane-surface intersection is then defined by the zero set

$$g(u,v) = 0$$

### Why this works

A point on the surface lies in the plane exactly when its coordinates satisfy the 
plane equation. Therefore,

$$S(u,v) \in \text{plane} \iff g(u,v) = 0$$

So the geometric intersection problem is reduced to extracting the zero contour of a 
scalar function over the parameter domain.

### Coefficient-level interpretation

If the surface is written as

$$S(u,v) = \sum_{i,j} N_i(u) M_j(v)\, P_{ij}$$

with control points

$$P_{ij} = \big(P_{ij}^{(1)}, \dots, P_{ij}^{(NDP)}\big)$$

then the scalarized surface is

$$g(u,v) = \sum_{i,j} N_i(u) M_j(v)\, G_{ij}$$

with scalar coefficients

$$G_{ij} = a_1 P_{ij}^{(1)} + a_2 P_{ij}^{(2)} + \dots + a_{NDP} P_{ij}^{(NDP)} - d$$

Thus, scalarization is simply the plane equation applied to every spline coefficient block.

### Rational surface case

If the surface is rational and stored in homogeneous form,

$$\tilde S(u,v) = \big(X_1(u,v), \dots, X_{NDP}(u,v), W(u,v)\big)$$

with Euclidean coordinates

$$S_k(u,v) = \frac{X_k(u,v)}{W(u,v)}$$

then the plane condition becomes

$$a_1 \frac{X_1}{W} + a_2 \frac{X_2}{W} + \dots + a_{NDP} \frac{X_{NDP}}{W} - d = 0$$

Multiplying by $$W$$ gives the equivalent scalar equation

$$a_1 X_1 + a_2 X_2 + \dots + a_{NDP} X_{NDP} - d\,W = 0$$

So in the rational case, the scalarized field is

$$g(u,v) = a_1 X_1(u,v) + a_2 X_2(u,v) + \dots + a_{NDP} X_{NDP}(u,v) - d\,W(u,v)$$

### Geometric interpretation

The scalar field $$g(u,v)$$ measures the signed residual of the plane equation on the surface:

- $$g(u,v) = 0$$: point lies on the plane
- $$g(u,v) > 0$$: point lies on one side of the plane
- $$g(u,v) < 0$$: point lies on the other side

So scalarization does not rotate or translate the surface.  
It converts the geometric intersection problem into the contour problem

$$g(u,v) = 0$$

---

## 4. Detection of the full-containment case

After scalarization, `D2PSXT` checks whether the scalar field is everywhere close to zero.

If so, the interpretation is:

- the plane contains the whole surface, or
- the current surface is entirely planar and lies in the cutting plane

This is treated as a special output condition rather than a contour extraction problem.

After scalarization, `D2PSXT` no longer works with the original geometric surface directly.  
Instead, it works with a scalar B-spline field

Thus, the surface lies in the plane exactly when

$$g(u,v) = 0 \quad \text{for all } (u,v)$$

### Coefficient representation

The scalar field is stored as a tensor-product B-spline of the form

$$g(u,v) = \sum_{i,j} N_i(u) M_j(v)\, G_{ij}$$

where:

- $$N_i(u)$$ and $$M_j(v)$$ are the B-spline basis functions
- $$G_{ij}$$ are the scalar control coefficients obtained during scalarization

The routine then inspects these coefficients.

### What the code tests

`D2PSXT` finds the coefficient with largest absolute value:

$$G_{\max} = \max_{i,j} |G_{ij}|$$

and checks whether

$$G_{\max} < TOL$$

If this condition is true, it returns the status indicating that the plane contains the surface.

### Why this is valid

The test relies on the convex-combination property of B-spline basis functions:

- $$N_i(u) \ge 0$$
- $$M_j(v) \ge 0$$
- $$\sum_{i,j} N_i(u) M_j(v) = 1$$

Therefore, for every parameter pair $$(u,v)$$, the spline value is a convex combination of the 
coefficients $$G_{ij}$$. This implies

$$|g(u,v)| \le \max_{i,j} |G_{ij}|$$

for all $$(u,v)$$).

Hence, if

$$\max_{i,j} |G_{ij}| < TOL$$

then automatically

$$|g(u,v)| < TOL \quad \text{for all } (u,v)$$

So the entire scalar field is within tolerance of zero everywhere, and the whole 
surface is considered to lie in the plane.

### Geometric interpretation

Each coefficient $$G_{ij}$$ is the plane equation evaluated on the corresponding 
surface coefficient block.

So:

- $$G_{ij} > 0$$ means that coefficient lies on one side of the plane
- $$G_{ij} < 0$$ means it lies on the other side
- $$G_{ij} \approx 0$$ means it lies on the plane

If all scalar coefficients are close to zero, then the entire scalar spline field is close to 
zero everywhere, which means the whole surface is contained in the plane to within the 
specified tolerance.

### Nature of the test

This is a **global coefficient-based test**, not a point-sampling test.

It is a safe sufficient condition:

$$\max |G_{ij}| < TOL \Rightarrow |g(u,v)| < TOL \text{ everywhere}$$

So if the test passes, containment is guaranteed within tolerance.

### Local patch analogue

A similar test is used later in `D0PSXT` for individual local patches.  
There, the routine checks whether a particular patch is effectively contained in the plane. This 
allows the algorithm to detect degenerate local regions even when the entire surface is not fully 
contained in the plane.

### Summary

The full-containment detection works as follows:

1. Construct the scalar spline field $$g(u,v)$$ from the plane equation applied to the surface.
2. Express $$g(u,v)$$ in B-spline coefficient form.
3. Find the largest absolute scalar coefficient:
   $$G_{\max} = \max |G_{ij}|$$
4. If $$G_{\max} < TOL$$, conclude that
   $$|g(u,v)| < TOL$$ everywhere
5. Therefore, the surface is contained in the plane within tolerance. I.e. the entire 
   surface lies in the plane and needs to be treated as a special case.

---

## 5. Patch decomposition into smooth subdomains

The scalar field is not processed globally in one step.  
Instead, `D2PSXT` decomposes the surface into a collection of local patches that are 
sufficiently smooth.

### Role of `D0SS41`

`D0SS41` advances through a knot vector and returns the next interval to be used as a 
patch boundary.

Algorithmically, it:

- scans the knot sequence
- groups spans into larger intervals
- stops when a valid `C2` patch interval has been accumulated
- also limits the number of knots included in one patch

This produces a 2D tiling of the parameter domain by local patches.

### Why this matters

The later contour algorithm assumes local smoothness.  
Decomposing into `C2` patches avoids handling difficult continuity changes inside the contour solver.

---

## 6. Local patch preparation

For each selected patch:

### `D1STRM`
`D1STRM` restricts the scalar spline to the current patch bounds.

Algorithmically, this means the contour solver works on the selected local subdomain rather than the full surface.

### `D0SS22`
`D0SS22` rescales the patch domain to the unit square.

So every local patch is transformed to:

$$
(u,v) \in [0,1]\times[0,1]
$$

This normalization is important because the local contour routines assume a unit-square domain.

---

## 7. Local contour extraction with `D0PSXT`

Once a normalized scalar patch is available, `D2PSXT` calls `D0PSXT`.

`D0PSXT` computes the zero contours of a **single scalar spline patch**.

Its structure is:

1. reject the case where the patch is effectively contained in the zero set
2. determine the topology of the zero set
3. create one curve per connected component
4. refine each curve numerically

So `D0PSXT` separates the task into:

- **topology reconstruction**
- **geometric refinement**

That is the central design of the algorithm.

D0PSXT receives a scalar spline patch

$$g(u,v)$$

with domain

$$(u,v) \in [0,1]^2$$

and it must compute the set

$$g(u,v)=0$$

inside that patch.

### Detailed algorithm inside D0PSXT

#### 7.1 Check whether the whole patch is degenerate

At the start, D0PSXT checks whether the scalar patch is essentially zero everywhere.
That means it tests whether
$$|g(u,v)| \lesssim TOL \quad \text{throughout the patch}$$
using the scalar spline coefficients.
If that happens, the patch is effectively contained in the plane, so it is not a normal curve-extraction case.

---
#### 7.2. Determine the topology of the zero set

The main topological work is delegated to D0PS01.
D0PS01 determines:
•	how many contour components exist
•	how they connect
•	an ordered list of points for each component
These points are in the normalized patch coordinates (u,v).
Conceptually, D0PS01 returns a set of discrete contour traces in parameter space, not yet final splines.

---
#### 7.3. For each contour component, build a spline representation

After topology recovery, D0PSXT loops over all components.
For each component there are two cases.

- Case A: Single-point component
  If the component consists of only one point, D0PSXT calls D0PS03.
  That produces a trivial degenerate spline representing:

$$C(t) = (u_0, v_0)$$ So isolated contacts can be returned. 

- Case B: Proper curve component
  If the component has multiple points, D0PSXT does two things:

  - Step 1: Initial spline guess via D0PS02 
    From the ordered (u,v) point sequence, D0PS02 constructs an initial B-spline curve
        
$$C_0(t) = (u_0(t), v_0(t))$$

    This is only an approximation of the contour.

  - Step 2: Refinement via D2CNTR
    Then D2CNTR refines that initial guess so that the curve satisfies

$$g(C(t)) = 0$$

    more accurately.

So the final returned local curve is a refined spline curve in parameter space.

---

#### 7.4. Store all local components in IPCUTS
Every resulting component spline is stored in the output pointer array IPCUTS.

Thus:
   - NCUTS says how many local components were found
   - IPCUTS(i) points to the spline for the i-th local component

---

## 8. Topology reconstruction in `D0PS01`

`D0PS01` is the core topological routine.  
It determines how many contour branches exist in the patch and how they connect.

### 8.1 Boundary intersection detection

The routine first finds where the zero contour meets the patch boundary.

### Role of `D0PS1B`

`D0PS1B` trims the scalar surface to one boundary edge and reduces the problem to a one-dimensional zero search.

For each boundary edge it identifies:

- isolated zero points on the boundary
- boundary segments where contours enter or leave the patch

This gives the first set of topological events.

---

### 8.2 Interior critical-point detection

Boundary intersections are not enough.  
Contours may also change topology in the interior through turning or crossing events.

To detect such events, `D0PS01` introduces a sweep coordinate

$$
\alpha = a_1 u + a_2 v
$$

and searches for points where the contour is critical with respect to this sweep direction.

### Role of `D0PS18`

`D0PS18` constructs an auxiliary spline system consisting of:

- the original zero equation
- a derivative condition corresponding to contour tangency relative to the sweep direction

This turns turning/crossing detection into a spline-system root-finding problem.

---

### 8.3 Classification of critical points

### Role of `D0PS07`

`D0PS07` classifies each detected interior event using first and second derivatives of the scalar field.

It distinguishes between:

- **turning points**
- **crossing points**

and also determines branch orientation behavior.

Interpretation:

- if the local second-order structure indicates two branches crossing, it is a crossing point
- otherwise it is a turning point where a contour opens to one side of the sweep

This classification is required for correct branch connectivity.

---

### 8.4 Event sorting

All topological events are collected as points carrying:

- sweep coordinate `alpha`
- parameter coordinates `(u,v)`
- event type
- directional information

They are then sorted by `alpha`.

This converts the topology problem into a **sweep-line algorithm in parameter space**.

---

### 8.5 Sweep-line contour assembly

The main loop of `D0PS01` sweeps through the sorted events and maintains a list of currently active contour branches.

During the sweep:

- edge events start or terminate branches
- turning points open or close paired branches
- crossing points exchange ordering of branches
- intermediate cuts may be inserted between events to confirm branch ordering

This is the main topological assembly mechanism.

---

### 8.6 Position resolution near singular events

### Role of `D0PS09`

At difficult events, especially turning or crossing points, the routine must determine where the event sits relative to the currently active contour branches.

`D0PS09` does this by:

1. constructing a local cut near the event
2. intersecting that cut with the active contour structure
3. sorting the resulting intersections
4. determining which branch positions must be updated

This is the mechanism that keeps branch ordering consistent through singular topology changes.

---

### 8.7 Final branch merging

### Role of `D0PS15`

After the sweep, contour pieces may still exist as separate branches that actually belong to the same component.

`D0PS15` merges branches whenever endpoint matching shows they are connectable.  
It handles the four natural cases:

- last-to-first
- last-to-last
- first-to-last
- first-to-first

So the output of `D0PS01` is a set of ordered parameter-space contour components.

---

## 9. Initial curve generation in `D0PS02`

Once a contour component has been identified as an ordered list of `(u,v)` points, `D0PS02` creates an initial spline approximation.

Algorithmically it:

1. computes a chord-length parameterization
2. fits a cubic spline through the point sequence
3. inserts additional knots required by the contour refiner
4. raises the degree to obtain a higher-order spline representation

This spline is only an **initial guess** for the exact contour.

---

## 10. Numerical contour refinement in `D2CNTR`

`D2CNTR` is the numerical refinement engine.

It treats the contour itself as an unknown spline curve

$$
C(t) = (u(t),v(t))
$$

and enforces the zero condition

$$
g(C(t)) = 0
$$

at collocation points.

### Role of `D0PS00`

`D0PS00` provides the local scalar function and its Jacobian to `D2CNTR`.  
Given a point `(u,v)`, it evaluates:

- the scalar value `g(u,v)`
- the derivatives needed for Newton/collocation refinement

---

### 10.1 Collocation formulation

`D2CNTR` places collocation points in each spline interval, using Gauss-Legendre points, and assembles a linearized system for the unknown spline coefficients.

The curve is therefore improved by solving for coefficient corrections that reduce the residual of the contour equation.

---

### 10.2 Newton-like update with line search

Each iteration performs:

1. residual and Jacobian assembly
2. linear solve for a correction direction
3. line search along that direction
4. acceptance of the step if the residual decreases

This is a standard damped Newton strategy adapted to a spline representation.

---

### 10.3 Adaptive refinement by knot insertion

After convergence on the current knot set, `D2CNTR` estimates the residual error interval by interval.

If an interval is too inaccurate, new knots are inserted there and the contour is recomputed on the refined spline space.

So the local curve refinement is:

- **iterative**
- **adaptive**
- **spline-based**

rather than pointwise marching.

---

## 11. Global patch reassembly in `D0PS40`

Each local patch may produce several local contour segments.  
These must be reassembled into the final global intersection components.

### 11.1 Rescaling to original patch coordinates

Before merging, the local `(u,v)` coordinates are mapped back from the normalized unit-square patch to the corresponding coordinates in the original surface domain.

### Role of `D0PS04`

`D0PS04` performs this reverse scaling on the dependent coordinates of the extracted parameter-space contour curves.

---

### 11.2 Endpoint-based stitching

### Role of `D0PS40`

`D0PS40` merges patchwise contour curves into a master list by comparing endpoints.

Its logic is:

1. extract the endpoints of each new local curve
2. compare them with endpoints of already known global curves
3. if endpoints match within tolerance, join the curves
4. if no match exists, append as a new global component
5. handle degenerate single-point components separately

This is the global topological assembly stage across patch boundaries.

---

### 11.3 Join cleanup

When two local curves are joined, additional knots near the join may be removed if they are redundant.  
This keeps the final representation cleaner and avoids artificial local complexity at patch seams.

---

## 12. Overall interpretation of the method

The implementation in `D2PSXT` is best understood as a **CAD-style contour extraction algorithm** built from the following ideas:

1. **Scalarization**  
   Convert plane-surface intersection into a scalar zero-set problem.

2. **Smooth local decomposition**  
   Subdivide the parameter domain into locally smooth `C2` patches.

3. **Topology-first analysis**  
   Determine contour connectivity from boundary intersections, critical points, and a sweep-line process.

4. **Spline refinement**  
   Represent each contour component as a spline and refine it by adaptive collocation.

5. **Patchwise global reconstruction**  
   Stitch local contour pieces into complete global intersection curves.

---

## 13. Algorithm summary

In compact form, `D2PSXT` performs the following procedure:

1. Build a scalar spline field whose zero set equals the plane/surface intersection.
2. Test whether the plane contains the whole surface.
3. Partition the scalar surface into `C2` patches.
4. For each patch:
   1. trim to the patch
   2. scale to the unit square
   3. find zero-contour topology
   4. create initial contour splines
   5. refine them numerically
5. Merge all patchwise contour pieces into final intersection components.

---

## 14. Short conclusion

`D2PSXT` computes the intersection of a plane with a B-spline surface by reducing the problem to extraction of the zero contours of a scalar spline field in parameter space.

The distinctive features of the algorithm are:

- patchwise `C2` decomposition
- sweep-based topology recovery
- explicit handling of turning and crossing points
- adaptive spline collocation refinement
- endpoint-based global stitching of local results

This is not a simple sampling method.  
It is a structured geometric interrogation algorithm designed to recover both the **topology** and the **shape** of the intersection curves.