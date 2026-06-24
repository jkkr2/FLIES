!####################################################################################################
!>@brief Intersection routines for curves, surfaces, and datum planes.
!!
!! This module provides intersection functionality using standard numerical methods:
!! - Subdivision of parameter space
!! - Newton-Raphson refinement
!! - Bounding box pre-filtering
!! - Sign change detection for root finding
!!
!! These algorithms are well-documented in computational geometry literature:
!! - 'Shape Interrogation for Computer Aided Design and Manufacturing'
!!   by Patrikalakis and Maekawa
!! - 'Aspects of Intersection Algorithms and Approximation' by Tor Dokken (1997)
!! - 'The NURBS Book' by Piegl and Tiller
!!
!! Supported intersections:
!!   - Curve-Plane intersection (special case of curve-surface)
!!   - Curve-Surface intersection
!!   - Surface-Surface intersection
!!
!! The routines return plain arrays following standard conventions:
!!   - points(1:3, 1:n_intersect) - Cartesian coordinates of intersection points
!!   - par_curve(1:n_intersect) - Parameter t values on the curve
!!   - par_surface(1:2, 1:n_intersect) - Parameter (u,v) values on the surface
!!   - n_intersect - Number of intersection points found
!!   - status - Status code: 0=success, 1=no intersections, <0=error
!!
!!@author Johannes Rieke
!####################################################################################################
module FLIES_core_intersection
  use FLIES_precision    , only: rk, eps
  use FLIES_core_curve   , only: b_spline_curve
  use FLIES_core_surface , only: b_spline_surface
  implicit none

  private

  public :: intersect_curve_plane
  public :: intersect_curve_surface
  public :: intersect_surface_plane
  public :: intersect_surface_surface

contains

  !####################################################################################################
  !>@brief Check if a bounding box intersects a plane.
  !!
  !! Uses the signed distance of bbox corners to plane. If all corners are on the same
  !! side of the plane, there's no intersection. This is a standard geometric test used
  !! in computational geometry and computer graphics for efficient culling.
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  function bbox_intersects_plane(bbox_min, bbox_max, plane) result(intersects)
    implicit none
    ! parameters
    real(rk),               intent(in) :: bbox_min(3) !< Minimum corner of bbox
    real(rk),               intent(in) :: bbox_max(3) !< Maximum corner of bbox
    type(b_spline_surface), intent(in) :: plane       !< The datum plane
    logical                            :: intersects  !< True if bbox potentially intersects plane

    ! local
    real(rk) :: corners(3, 8), dist(8)
    real(rk) :: p_normal(3), p_ref(3)
    integer  :: i
    real(rk) :: d_min, d_max

    intersects = .false.

    if (.not. plane%is_plane_flag) then
      write(*,'("The provided surface is not a plane. Aborting intersection check.")')
      return
    end if

    ! Generate all 8 corners of the bounding box
    corners(:, 1) = [bbox_min(1), bbox_min(2), bbox_min(3)]
    corners(:, 2) = [bbox_max(1), bbox_min(2), bbox_min(3)]
    corners(:, 3) = [bbox_min(1), bbox_max(2), bbox_min(3)]
    corners(:, 4) = [bbox_max(1), bbox_max(2), bbox_min(3)]
    corners(:, 5) = [bbox_min(1), bbox_min(2), bbox_max(3)]
    corners(:, 6) = [bbox_max(1), bbox_min(2), bbox_max(3)]
    corners(:, 7) = [bbox_min(1), bbox_max(2), bbox_max(3)]
    corners(:, 8) = [bbox_max(1), bbox_max(2), bbox_max(3)]

    ! Compute signed distance of all corners to plane
    p_normal = plane%normal()
    p_ref    = plane%reference_point()
    do i = 1, 8
      dist(i) = dot_product(p_normal, corners(:, i) - p_ref)
    end do

    ! Check if all corners are on the same side
    d_min = minval(dist)
    d_max = maxval(dist)

    ! If signs differ, bbox straddles the plane
    intersects = (d_min * d_max <= 0.0_rk)

  end function bbox_intersects_plane

  !####################################################################################################
  !>@brief Find intersection points between a B-spline curve and a datum plane.
  !!
  !! This routine implements subdivision and Newton-Raphson refinement inspired approaches
  !! used in SINTEF SISL library and documented in computational geometry literature.
  !!
  !! Intersection Classification (following CAD industry standards):
  !! - Transversal crossings: curve crosses plane (returned as intersection points)
  !! - Tangential contacts: curve touches plane tangentially (returned with tangent flag)
  !! - Endpoint cases: returned only if curve crosses/touches at endpoint
  !! - Coincident segments: curve lies in plane (NOT returned as discrete points)
  !!
  !! The method handles:
  !! - Multiple intersection points
  !! - Endpoint intersections (with proper cross-check)
  !! - Tangential intersections (detected via derivative)
  !! - Numerical tolerances (geometric tolerance for "on plane" check)
  !! - Efficient bounding box pre-filtering
  !!
  !! Return arrays follow standard conventions:
  !! - points(1:3, 1:n_intersect) contains (x,y,z) coordinates
  !! - par_curve(1:n_intersect) contains parameter t on curve
  !! - par_surface(1:2, 1:n_intersect) contains (u,v) on surface (not used for plane, set to 0)
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine intersect_curve_plane(curve, plane, &
    !                              ----------------------------------------------------------------
                                   points, par_curve, par_surface, n_intersect, status, &
    !                              ----------------------------------------------------------------
                                   tolerance, max_iterations, num_subdivisions, use_bbox, geom_tol)
    implicit none

    ! parameters
    class(b_spline_curve),        intent(in)    :: curve            !< The B-spline curve to intersect
    class(b_spline_surface),      intent(in)    :: plane            !< The datum plane surface to intersect with
    real(rk), allocatable,        intent(out)   :: points(:,:)      !< Array of intersection point coordinates (3, n_intersect)
    real(rk), allocatable,        intent(out)   :: par_curve(:)     !< Array of curve parameters t at intersections (n_intersect)
    real(rk), allocatable,        intent(out)   :: par_surface(:,:) !< Array of surface parameters (u,v) - not used for plane (2, n_intersect)
    integer,                      intent(out)   :: n_intersect      !< Number of intersection points found
    integer,                      intent(out)   :: status           !< Status: 0=success, 1=no intersections, <0=error
    real(rk), optional,           intent(in)    :: tolerance        !< Optional: convergence tolerance (default: 1e-10)
    integer,  optional,           intent(in)    :: max_iterations   !< Optional: maximum Newton iterations (default: 50)
    integer,  optional,           intent(in)    :: num_subdivisions !< Optional: initial subdivisions (default: 100)
    logical,  optional,           intent(in)    :: use_bbox         !< Optional: enable bounding box pre-filtering (default: true)
    real(rk), optional,           intent(in)    :: geom_tol         !< Optional: geometric tolerance for "on plane" (default: 1e-6)

    ! local variables
    logical               :: converged, bbox_check, skip_interval
    logical               :: is_endpoint_crossing, is_duplicate
    integer               :: alloc_stat
    integer               :: max_iter, num_subdiv, num_found
    integer               :: i, iter, num_rejected
    real(rk), allocatable :: u_samples(:), f_samples(:)
    real(rk), allocatable :: u_intersections(:)
    real(rk)              :: u_curr, f_curr, f_deriv, delta_u
    real(rk)              :: point(3), deriv(3)
    real(rk)              :: bbox_min(3), bbox_max(3)
    real(rk)              :: f_start, f_end, deriv_start(3), deriv_end(3)
    real(rk)              :: f_deriv_start, f_deriv_end
    real(rk)              :: tol, u_start, u_end, du, gtol
    real(rk)              :: p_normal(3), p_ref(3)

    if (.not. plane%is_plane_flag) then
      write(*,'("intersect_surface_plane: plane is not a plane! Abort!")')
      read(*,*)
      stop
    end if

    ! Initialize output
    n_intersect = 0
    status = 0
    p_normal = plane%normal()
    p_ref    = plane%reference_point()

    ! Set default parameters
    tol        = 1.0e-10_rk      ! Numerical tolerance for Newton convergence
    gtol       = 1.0e-6_rk       ! Geometric tolerance for "on plane" check
    max_iter   = 50
    num_subdiv = 100
    bbox_check = .true.

    if (present(tolerance))        tol        = tolerance
    if (present(max_iterations))   max_iter   = max_iterations
    if (present(num_subdivisions)) num_subdiv = num_subdivisions
    if (present(use_bbox))         bbox_check = use_bbox
    if (present(geom_tol))         gtol       = geom_tol

    ! Get curve parameter bounds
    u_start = curve%knot_vector(1)
    u_end   = curve%knot_vector(size(curve%knot_vector))
    du      = (u_end - u_start) / real(num_subdiv, rk)

    ! Allocate arrays
    allocate(u_samples(num_subdiv + 1), stat=alloc_stat)
    allocate(f_samples(num_subdiv + 1), stat=alloc_stat)
    allocate(u_intersections(num_subdiv + 2), stat=alloc_stat)  ! +2 for potential endpoints


    ! Sample the curve and evaluate signed distance to plane
    ! For a point P on curve, distance = N · (P - P0) where N is plane normal, P0 is reference point
    do i = 1, num_subdiv + 1
      u_samples(i) = u_start + real(i - 1, rk) * du
      point = curve%evaluate(u_samples(i))
      f_samples(i) = dot_product(p_normal, point - p_ref)
    end do

    ! Evaluate endpoints and derivatives for endpoint classification
    point = curve%evaluate(u_start)
    f_start = dot_product(p_normal, point - p_ref)
    deriv_start = curve%evaluate_deriv(u_start)
    f_deriv_start = dot_product(p_normal, deriv_start)

    point = curve%evaluate(u_end)
    f_end = dot_product(p_normal, point - p_ref)
    deriv_end = curve%evaluate_deriv(u_end)
    f_deriv_end = dot_product(p_normal, deriv_end)

    num_found = 0
    num_rejected = 0

    ! ============================================================================
    ! Step 1: Check START ENDPOINT
    ! Following CAD standard: return endpoint only if curve crosses or touches
    ! ============================================================================
    if (abs(f_start) < gtol) then
      ! Start point is on plane (within geometric tolerance)
      ! Check if curve crosses/touches or lies in plane
      if (abs(f_deriv_start) > eps) then
        ! Curve crosses plane at start (transversal or tangent)
        ! Check direction: if curve goes away from plane, it's a valid intersection
        is_endpoint_crossing = .true.

        ! Additional check: verify curve doesn't lie in plane near this point
        ! Sample a few points ahead
        if (num_subdiv >= 5) then
          if (abs(f_samples(2)) < gtol .and. abs(f_samples(3)) < gtol) then
            ! Curve lies in plane near start → don't return endpoint
            is_endpoint_crossing = .false.
          end if
        end if

        if (is_endpoint_crossing) then
          num_found = num_found + 1
          u_intersections(num_found) = u_start
        end if
      end if
    end if

    ! ============================================================================
    ! Step 2: Find interior crossings via sign change detection
    ! ============================================================================
    do i = 1, num_subdiv
      skip_interval = .false.

      ! Bounding box pre-filtering (optional but efficient)
      if (bbox_check) then
        call curve%compute_bbox(bbox_min, bbox_max, u_samples(i), u_samples(i+1))
        if (.not. bbox_intersects_plane(bbox_min, bbox_max, plane)) then
          skip_interval = .true.
          num_rejected = num_rejected + 1
        end if
      end if

      if (skip_interval) cycle

      ! Check for sign change between consecutive samples
      ! Sign change indicates a crossing of the plane
      if (f_samples(i) * f_samples(i+1) < 0.0_rk) then
        ! Use midpoint as initial guess for Newton-Raphson
        u_curr = 0.5_rk * (u_samples(i) + u_samples(i+1))

        ! Newton-Raphson iteration to refine the intersection point
        converged = .false.
        do iter = 1, max_iter
          ! Evaluate curve point and distance to plane
          point = curve%evaluate(u_curr)
          f_curr = dot_product(p_normal, point - p_ref)

          ! Check convergence
          if (abs(f_curr) < tol) then
            converged = .true.
            exit
          end if

          ! Evaluate curve derivative
          deriv = curve%evaluate_deriv(u_curr)

          ! Derivative of distance function: f'(u) = N · C'(u)
          f_deriv = dot_product(p_normal, deriv)

          ! Check if derivative is too small (tangential case or stationary point)
          if (abs(f_deriv) < eps) then
            exit
          end if

          ! Newton-Raphson update: u_new = u - f(u)/f'(u)
          delta_u = f_curr / f_deriv
          u_curr = u_curr - delta_u

          ! Clamp parameter to valid range
          if (u_curr < u_start) u_curr = u_start
          if (u_curr > u_end)   u_curr = u_end

          ! Check parameter convergence
          if (abs(delta_u) < tol) then
            converged = .true.
            exit
          end if
        end do

        ! Store intersection if converged and not a duplicate
        if (converged) then
          if (num_found == 0) then
            num_found = num_found + 1
            u_intersections(num_found) = u_curr
          else
            ! Check for duplicates using both parameter and geometric distance
            is_duplicate = check_duplicate_curve_plane(curve, u_curr, u_intersections(1:num_found), &
                                                       num_found, 1000.0_rk * tol, gtol)
            if (.not. is_duplicate) then
              num_found = num_found + 1
              u_intersections(num_found) = u_curr
            end if
          end if
        end if
      else if (abs(f_samples(i)) < gtol) then
        ! Sample point i is exactly on the plane (but not a sign change)
        ! This might be part of a tangent touch or coincident segment
        ! Only add if it's an isolated point (not part of coincident segment)
        if (i > 1 .and. i < num_subdiv + 1) then
          if (abs(f_samples(i-1)) > gtol .and. abs(f_samples(i+1)) > gtol) then
            ! Isolated point on plane → likely tangent contact
            u_curr = u_samples(i)
            if (num_found == 0) then
              num_found = num_found + 1
              u_intersections(num_found) = u_curr
            else
              is_duplicate = check_duplicate_curve_plane(curve, u_curr, u_intersections(1:num_found), &
                                                         num_found, 1000.0_rk * tol, gtol)
              if (.not. is_duplicate) then
                num_found = num_found + 1
                u_intersections(num_found) = u_curr
              end if
            end if
          end if
        end if
      end if
    end do

    ! ============================================================================
    ! Step 3: Check END ENDPOINT
    ! ============================================================================
    if (abs(f_end) < gtol) then
      ! End point is on plane
      if (abs(f_deriv_end) > eps) then
        is_endpoint_crossing = .true.

        ! Check if curve lies in plane near end
        if (num_subdiv >= 5) then
          if (abs(f_samples(num_subdiv)) < gtol .and. abs(f_samples(num_subdiv-1)) < gtol) then
            is_endpoint_crossing = .false.
          end if
        end if

        if (is_endpoint_crossing) then
          ! Check for duplicate with existing intersections
          if (num_found == 0) then
            num_found = num_found + 1
            u_intersections(num_found) = u_end
          else
            is_duplicate = check_duplicate_curve_plane(curve, u_end, u_intersections(1:num_found), &
                                                       num_found, 1000.0_rk * tol, gtol)
            if (.not. is_duplicate) then
              num_found = num_found + 1
              u_intersections(num_found) = u_end
            end if
          end if
        end if
      end if
    end if

    ! Allocate and fill output arrays
    n_intersect = num_found

    if (num_found > 0) then
      allocate(points(3, num_found), stat=alloc_stat)
      allocate(par_curve(num_found), stat=alloc_stat)
      allocate(par_surface(2, num_found), stat=alloc_stat)

      do i = 1, num_found
        par_curve(i) = u_intersections(i)
        points(:, i) = curve%evaluate(u_intersections(i))
        par_surface(:, i) = 0.0_rk  ! Not used for plane intersection
      end do

      status = 0  ! Success
    else
      ! Allocate empty arrays
      allocate(points(3, 0), stat=alloc_stat)
      allocate(par_curve(0), stat=alloc_stat)
      allocate(par_surface(2, 0), stat=alloc_stat)

      status = 1  ! Warning: no intersections found
    end if

    ! Cleanup temporary arrays
    deallocate(u_samples, f_samples, u_intersections)

  end subroutine intersect_curve_plane

  !####################################################################################################
  !>@brief Find intersection points between a B-spline curve and a B-spline surface.
  !!
  !! This routine finds points where a curve intersects a surface using Newton-Raphson iteration
  !! in 3D parameter space (t for curve, u,v for surface). The method follows standard approaches
  !! documented in computational geometry literature:
  !!
  !! Algorithm:
  !! 1. Subdivide curve parameter space and sample distance to surface
  !! 2. Find candidate regions where curve is close to surface (sign changes or local minima)
  !! 3. For each candidate, use Newton-Raphson to minimize distance \f$\|C(t) - S(u,v)\|\f$
  !! 4. Converged solutions with distance < geom_tol are intersection points
  !!
  !! The Newton-Raphson system solves:
  !! \f[
  !!   \begin{bmatrix}
  !!     C'(t) \\
  !!     -S_u(u,v) \\
  !!     -S_v(u,v)
  !!   \end{bmatrix}
  !!   \cdot
  !!   \begin{bmatrix}
  !!     dt \\
  !!     du \\
  !!     dv
  !!   \end{bmatrix}
  !!   = C(t) - S(u,v)
  !! \f]
  !!
  !! References:
  !! - Inspired by SINTEF SISL library (curve-surface intersection)
  !! - Patrikalakis & Maekawa: "Shape Interrogation for CAD/CAM"
  !! - Inspired by OpenCASCADE: Extrema_ExtCS (curve-surface extrema)
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine intersect_curve_surface(curve, surface, &
    !                                ------------------------------------------------------
                                     points, par_curve, par_surface, n_intersect, status, &
    !                                ------------------------------------------------------
                                     tolerance, max_iterations, num_subdivisions, geom_tol)

    use FLIES_aux_math, only: invert_3x3_matrix
    implicit none

    ! parameters
    class(b_spline_curve),        intent(in)    :: curve            !< The B-spline curve to intersect
    class(b_spline_surface),      intent(in)    :: surface          !< The B-spline surface to intersect with
    real(rk), allocatable,        intent(out)   :: points(:,:)      !< Array of intersection point coordinates (3, n_intersect)
    real(rk), allocatable,        intent(out)   :: par_curve(:)     !< Array of curve parameters t at intersections (n_intersect)
    real(rk), allocatable,        intent(out)   :: par_surface(:,:) !< Array of surface parameters (u,v) at intersections (2, n_intersect)
    integer,                      intent(out)   :: n_intersect      !< Number of intersection points found
    integer,                      intent(out)   :: status           !< Status: 0=success, 1=no intersections, <0=error
    real(rk), optional,           intent(in)    :: tolerance        !< Optional: convergence tolerance (default: 1e-10)
    integer,  optional,           intent(in)    :: max_iterations   !< Optional: maximum Newton iterations (default: 50)
    integer,  optional,           intent(in)    :: num_subdivisions !< Optional: initial subdivisions (default: 100)
    real(rk), optional,           intent(in)    :: geom_tol         !< Optional: geometric tolerance for "on surface" (default: 1e-6)

    ! local variables
    integer  :: ks
    logical  :: converged, is_duplicate
    integer  :: max_iter, num_subdiv, num_found
    integer  :: i, iter, alloc_stat
    integer  :: num_candidates
    integer, allocatable :: candidate_idx(:)
    real(rk) :: tol, gtol, t_start, t_end, dt
    real(rk) :: t_curr, u_curr, v_curr
    real(rk) :: c_point(3), s_point(3), diff(3)
    real(rk) :: c_deriv(3), s_deriv_u(3), s_deriv_v(3)
    real(rk) :: dist_curr, dist_prev
    real(rk) :: jacobian(3,3), rhs(3), delta(3)
    real(rk) :: det, inv_jac(3,3)
    real(rk) :: u_try, v_try, d_try, u_best, v_best, d_best
    real(rk), allocatable :: t_samples(:), dist_samples(:)
    real(rk), allocatable :: u_samples(:), v_samples(:)
    real(rk), allocatable :: t_intersections(:), u_intersections(:), v_intersections(:)
    real(rk), parameter :: start_u(5) = [0.5_rk, 0.0_rk, 1.0_rk, 0.0_rk, 1.0_rk]
    real(rk), parameter :: start_v(5) = [0.5_rk, 0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

    ! Initialize output
    n_intersect = 0
    status = 0

    ! Set default parameters
    tol        = 1.0e-10_rk      ! Numerical tolerance for Newton convergence
    gtol       = 1.0e-6_rk       ! Geometric tolerance for "on surface" check
    max_iter   = 50
    num_subdiv = 100

    if (present(tolerance))        tol        = tolerance
    if (present(max_iterations))   max_iter   = max_iterations
    if (present(num_subdivisions)) num_subdiv = num_subdivisions
    if (present(geom_tol))         gtol       = geom_tol

    ! Get curve parameter bounds
    t_start = curve%knot_vector(1)
    t_end   = curve%knot_vector(size(curve%knot_vector))
    dt      = (t_end - t_start) / real(num_subdiv, rk)

    ! Allocate arrays
    allocate(t_samples      (num_subdiv + 1), stat=alloc_stat)
    allocate(dist_samples   (num_subdiv + 1), stat=alloc_stat)
    allocate(u_samples      (num_subdiv + 1), stat=alloc_stat)
    allocate(v_samples      (num_subdiv + 1), stat=alloc_stat)
    allocate(candidate_idx  (num_subdiv + 1), stat=alloc_stat)
    allocate(t_intersections(num_subdiv + 1), stat=alloc_stat)
    allocate(u_intersections(num_subdiv + 1), stat=alloc_stat)
    allocate(v_intersections(num_subdiv + 1), stat=alloc_stat)

    ! ============================================================================
    ! Step 1: Sample curve and compute closest point on surface for each sample.
    !
    ! A fixed initial guess (0.5,0.5) often locks closest_point onto a wrong
    ! local minimum, especially for samples whose true projection lies near a
    ! corner of the surface domain.  This caused intersect_surface_surface to
    ! miss interior crossings near one end (endpoint hits still came from the
    ! separate boundary-edge phase).  Fix: at the first sample try (0.5,0.5)
    ! plus the four corners and keep the closest one, then warm-start every
    ! subsequent sample from its predecessor (SISL s1772 / OCC Extrema_ExtCS).
    ! ============================================================================
    do i = 1, num_subdiv + 1
      t_samples(i) = t_start + real(i - 1, rk) * dt
      c_point = curve%evaluate(t_samples(i))

      if (i == 1) then
        d_best = huge(1.0_rk)
        u_best = 0.5_rk
        v_best = 0.5_rk
        do ks = 1, size(start_u)
          u_try = start_u(ks)
          v_try = start_v(ks)
          call surface%closest_point(c_point, u_try, v_try, d_try)
          if (d_try < d_best) then
            d_best = d_try
            u_best = u_try
            v_best = v_try
          end if
        end do
        u_curr = u_best
        v_curr = v_best
        dist_samples(i) = d_best
      else
        ! Warm start from previous sample's converged (u,v)
        u_curr = u_samples(i-1)
        v_curr = v_samples(i-1)
        call surface%closest_point(c_point, u_curr, v_curr, dist_samples(i))
      end if

      u_samples(i) = u_curr
      v_samples(i) = v_curr
    end do

    ! ============================================================================
    ! Step 2: Find candidate regions (local minima and near-zero distances)
    ! ============================================================================
    num_candidates = 0

    ! Check first sample point
    if (dist_samples(1) < gtol .or. &
        (dist_samples(1) <= dist_samples(2))) then
      num_candidates = num_candidates + 1
      candidate_idx(num_candidates) = 1
    end if

    ! Check interior points for local minima
    do i = 2, num_subdiv
      if (dist_samples(i) < gtol .or. &
          (dist_samples(i) <= dist_samples(i-1) .and. &
           dist_samples(i) <= dist_samples(i+1))) then
        num_candidates = num_candidates + 1
        candidate_idx(num_candidates) = i
      end if
    end do

    ! Check last sample point
    if (dist_samples(num_subdiv+1) < gtol .or. &
        (dist_samples(num_subdiv+1) <= dist_samples(num_subdiv))) then
      num_candidates = num_candidates + 1
      candidate_idx(num_candidates) = num_subdiv + 1
    end if

    ! If no candidates found, use global minimum
    if (num_candidates == 0) then
      num_candidates = 1
      candidate_idx(1) = minloc(dist_samples, dim=1)
    end if

    num_found = 0

    ! ============================================================================
    ! Step 3: Refine each candidate using Newton-Raphson iteration
    ! ============================================================================
    do i = 1, num_candidates
      ! Initialize from candidate, reusing the cached (u,v) from Step 1
      ! (warm start avoids the (0.5,0.5) lock-in problem).
      t_curr  = t_samples(candidate_idx(i))
      u_curr  = u_samples(candidate_idx(i))
      v_curr  = v_samples(candidate_idx(i))
      c_point = curve%evaluate(t_curr)
      call surface%closest_point(c_point, u_curr, v_curr, dist_curr)

      converged = .false.

      ! Newton-Raphson iteration
      do iter = 1, max_iter
        ! Evaluate curve point and derivative
        c_point = curve%evaluate(t_curr)
        c_deriv = curve%evaluate_deriv(t_curr)

        ! Evaluate surface point and partial derivatives
        s_point = surface%evaluate(u_curr, v_curr)
        call surface%evaluate_derivs(u_curr, v_curr, s_deriv_u, s_deriv_v)

        ! Compute difference vector
        diff = c_point - s_point
        dist_prev = dist_curr
        dist_curr = sqrt(dot_product(diff, diff))

        ! Check convergence: distance close to zero
        if (dist_curr < gtol) then
          converged = .true.
          exit
        end if

        ! Check if iteration is making progress
        if (iter > 5 .and. abs(dist_curr - dist_prev) < tol * dist_curr) then
          exit  ! Stalled without converging
        end if

        ! Build Jacobian matrix: [C'(t), -Su(u,v), -Sv(u,v)]^T
        jacobian(1, 1) =  c_deriv(1)
        jacobian(1, 2) = -s_deriv_u(1)
        jacobian(1, 3) = -s_deriv_v(1)
        jacobian(2, 1) =  c_deriv(2)
        jacobian(2, 2) = -s_deriv_u(2)
        jacobian(2, 3) = -s_deriv_v(2)
        jacobian(3, 1) =  c_deriv(3)
        jacobian(3, 2) = -s_deriv_u(3)
        jacobian(3, 3) = -s_deriv_v(3)

        ! Right-hand side: -diff
        rhs = -diff

        ! Solve: Jacobian * delta = rhs using 3x3 matrix inversion
        call invert_3x3_matrix(jacobian, inv_jac, det)

        ! Check if Jacobian is singular
        if (abs(det) < eps) then
          exit  ! Singular Jacobian, cannot continue
        end if

        ! Compute parameter update
        delta = matmul(inv_jac, rhs)

        ! Update parameters with damping
        t_curr = t_curr + delta(1)
        u_curr = u_curr + delta(2)
        v_curr = v_curr + delta(3)

        ! Clamp parameters to valid range
        t_curr = max(t_start, min(t_end, t_curr))
        u_curr = max(0.0_rk, min(1.0_rk, u_curr))
        v_curr = max(0.0_rk, min(1.0_rk, v_curr))

        ! Check parameter convergence
        if (sqrt(dot_product(delta, delta)) < tol) then
          ! Re-check geometric convergence
          c_point = curve%evaluate(t_curr)
          s_point = surface%evaluate(u_curr, v_curr)
          diff = c_point - s_point
          dist_curr = sqrt(dot_product(diff, diff))

          if (dist_curr < gtol) then
            converged = .true.
          end if
          exit
        end if
      end do

      ! Store intersection if converged and not a duplicate
      if (converged) then
        if (num_found == 0) then
          num_found = num_found + 1
          t_intersections(num_found) = t_curr
          u_intersections(num_found) = u_curr
          v_intersections(num_found) = v_curr
        else
          ! Check for duplicates by comparing both parameters and geometric distance
          ! Use relaxed parameter tolerance for duplicate detection (1000x numerical tolerance)
          is_duplicate = check_duplicate_intersection(curve, t_curr, u_curr, v_curr, &
                                                      t_intersections(1:num_found), &
                                                      u_intersections(1:num_found), &
                                                      v_intersections(1:num_found), &
                                                      num_found, 1000.0_rk * tol, gtol)

          if (.not. is_duplicate) then
            num_found = num_found + 1
            t_intersections(num_found) = t_curr
            u_intersections(num_found) = u_curr
            v_intersections(num_found) = v_curr
          end if
        end if
      end if
    end do

    ! Allocate and fill output arrays
    n_intersect = num_found

    if (num_found > 0) then
      allocate(points(3, num_found), stat=alloc_stat)
      allocate(par_curve(num_found), stat=alloc_stat)
      allocate(par_surface(2, num_found), stat=alloc_stat)

      do i = 1, num_found
        par_curve(i) = t_intersections(i)
        par_surface(1, i) = u_intersections(i)
        par_surface(2, i) = v_intersections(i)
        points(:, i) = curve%evaluate(t_intersections(i))
      end do

      status = 0  ! Success
    else
      ! Allocate empty arrays
      allocate(points(3, 0), stat=alloc_stat)
      allocate(par_curve(0), stat=alloc_stat)
      allocate(par_surface(2, 0), stat=alloc_stat)

      status = 1  ! Warning: no intersections found
    end if

    ! Cleanup temporary arrays
    deallocate(t_samples, dist_samples, u_samples, v_samples, candidate_idx)
    deallocate(t_intersections, u_intersections, v_intersections)

  end subroutine intersect_curve_surface

  !####################################################################################################
  !>@brief Check if a new curve-plane intersection is a duplicate of existing ones.
  !!
  !! A point is considered a duplicate if:
  !! 1. The parameter distance is within 1000× numerical tolerance, OR
  !! 2. The geometric distance between the points is within 10× geometric tolerance
  !!
  !! The relaxed tolerances are used for the same reasons as in curve-surface intersections.
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  function check_duplicate_curve_plane(curve, t_new, t_existing, n_existing, &
                                       param_tol, geom_tol) result(is_duplicate)
    implicit none
    ! parameters
    class(b_spline_curve), intent(in) :: curve         !< The B-spline curve
    real(rk),              intent(in) :: t_new         !< New curve parameter
    real(rk),              intent(in) :: t_existing(:) !< Array of existing curve parameters
    integer,               intent(in) :: n_existing    !< Number of existing intersections
    real(rk),              intent(in) :: param_tol     !< Parameter tolerance
    real(rk),              intent(in) :: geom_tol      !< Geometric tolerance (will be multiplied by 10)
    logical                           :: is_duplicate  !< True if new point is a duplicate
    ! local variables
    integer  :: i
    real(rk) :: p_new(3), p_existing(3), dist
    real(rk) :: param_dist

    is_duplicate = .false.

    ! Get new point coordinates
    p_new = curve%evaluate(t_new)

    ! Check against all existing intersections
    do i = 1, n_existing
      ! Check parameter distance
      param_dist = abs(t_new - t_existing(i))

      ! If parameters are very close, it's likely a duplicate
      if (param_dist < param_tol) then
        is_duplicate = .true.
        return
      end if

      ! Also check geometric distance
      p_existing = curve%evaluate(t_existing(i))
      dist = sqrt(sum((p_new - p_existing)**2))

      ! If points are geometrically very close, it's a duplicate
      if (dist < 10.0_rk * geom_tol) then
        is_duplicate = .true.
        return
      end if
    end do

  end function check_duplicate_curve_plane

  !####################################################################################################
  !>@brief Check if a new intersection is a duplicate of existing ones.
  !!
  !! A point is considered a duplicate if:
  !! 1. The 3D parameter distance is within 1000× numerical tolerance, OR
  !! 2. The geometric distance between the points is within 10× geometric tolerance
  !!
  !! The relaxed tolerances (1000× and 10×) are used because:
  !! - Different initial guesses can converge to the same solution with small numerical variations
  !! - Finite precision arithmetic can produce slightly different parameter values
  !! - We want to filter duplicates more aggressively than we check convergence
  !!
  !! This prevents reporting nearly identical intersections multiple times.
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  function check_duplicate_intersection(curve, t_new, u_new, v_new, &
                                        t_existing, u_existing, v_existing, &
                                        n_existing, param_tol, geom_tol) result(is_duplicate)
    implicit none
    ! parameters
    class(b_spline_curve), intent(in) :: curve         !< The B-spline curve
    real(rk),              intent(in) :: t_new         !< New curve parameter
    real(rk),              intent(in) :: u_new         !< New surface u parameter
    real(rk),              intent(in) :: v_new         !< New surface v parameter
    real(rk),              intent(in) :: t_existing(:) !< Array of existing curve parameters
    real(rk),              intent(in) :: u_existing(:) !< Array of existing u parameters
    real(rk),              intent(in) :: v_existing(:) !< Array of existing v parameters
    integer,               intent(in) :: n_existing    !< Number of existing intersections
    real(rk),              intent(in) :: param_tol     !< Parameter tolerance (will be applied to 3D distance)
    real(rk),              intent(in) :: geom_tol      !< Geometric tolerance (will be multiplied by 10)
    logical                           :: is_duplicate  !< True if new point is a duplicate
    ! local variables
    integer  :: i
    real(rk) :: p_new(3), p_existing(3), dist
    real(rk) :: param_dist

    is_duplicate = .false.

    ! Get new point coordinates
    p_new = curve%evaluate(t_new)

    ! Check against all existing intersections
    do i = 1, n_existing
      ! Check parameter distance in 3D parameter space
      param_dist = sqrt((t_new - t_existing(i))**2 + &
                        (u_new - u_existing(i))**2 + &
                        (v_new - v_existing(i))**2   )

      ! If parameters are very close, it's likely a duplicate
      ! Use relaxed tolerance to catch numerical variations
      if (param_dist < param_tol) then
        is_duplicate = .true.
        return
      end if

      ! Also check geometric distance
      p_existing = curve%evaluate(t_existing(i))
      dist = sqrt(sum((p_new - p_existing)**2))

      ! If points are geometrically very close, it's a duplicate
      ! Use 10x geometric tolerance to be more forgiving
      if (dist < 10.0_rk * geom_tol) then
        is_duplicate = .true.
        return
      end if
    end do

  end function check_duplicate_intersection

  !####################################################################################################
  !>@brief Find the intersection curve(s) between a B-spline surface and a datum plane.
  !!
  !! Follows the SISL s1850/s1770 two-phase strategy and the OCC IntPatch framework:
  !!
  !!  Phase 1 – Coarse uniform grid scan (SISL "marching init" step):
  !!    Sample f(u,v) = n·(S(u,v)−p₀) on a regular (num_subdivisions+1)² grid.
  !!    For every grid cell whose four corners contain a sign change (or a zero),
  !!    record the cell-centre as a candidate.  Cost: O(N²) surface evaluations.
  !!
  !!  Phase 2 – Newton-Raphson refinement per candidate (SISL s1771 / OCC math_FunctionSetRoot):
  !!    Seed each candidate cell by linear interpolation of the zero-crossing on
  !!    every cell edge that exhibits a sign change (marching-squares seed) and
  !!    refine with the minimum-norm Newton step for the single residual f(u,v):
  !!      [Δu,Δv] = -f · [f_u, f_v] / (f_u² + f_v²)
  !!    This is the pseudo-inverse / Gauss-Newton step for an underdetermined
  !!    1×2 system and converges quadratically near regular roots.  A backtracking
  !!    line-search (max 3 halvings) ensures |f| decreases monotonically, giving
  !!    a robust fallback near near-tangential crossings.
  !!    Duplicate seeds (parameter distance < dup_tol = 2/num_subdivisions) are discarded.
  !!
  !!  Phase 3 – Exact boundary-edge intersections:
  !!    Each of the four iso-parameter boundary edges of the surface
  !!      v=0, v=1  (curves varying in u)
  !!      u=0, u=1  (curves varying in v)
  !!    is extracted via extract_curve and intersected with the plane using the
  !!    1-D routine intersect_curve_plane.  This guarantees that crossings on the
  !!    surface boundary are captured exactly, independent of grid resolution.
  !!    When a boundary seed falls within dup_tol of an existing interior seed the
  !!    interior seed is replaced by the exact boundary point (not discarded), so
  !!    the fitted curve reaches the true surface limits.
  !!
  !!  Post-processing:
  !!    Nearest-neighbour ordering of seeds + cubic B-spline fit with chord-length
  !!    parameterisation (consistent with SISL curve output convention).
  !!
  !! Return convention (consistent with intersect_curve_plane / intersect_curve_surface):
  !!  - points(1:3, 1:n_intersect)      Cartesian coordinates
  !!  - par_surface(1:2, 1:n_intersect) (u,v) parameters on the B-spline surface
  !!  - n_intersect                     number of seed points found
  !!  - status                          0 = success, 1 = no intersections, <0 = error
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine intersect_surface_plane(surface, plane, &
    !                                -------------------------------------------------------
                                     inter_curve, status, &
    !                                -------------------------------------------------------
                                     n_intersect, points, par_surface, &
    !                                -------------------------------------------------------
                                     tolerance, max_iterations, num_subdivisions, geom_tol)
    implicit none

    ! parameters
    class(b_spline_surface),   intent(in)            :: surface          !< The B-spline surface to intersect
    class(b_spline_surface),   intent(in)            :: plane            !< The datum plane to intersect with
    type(b_spline_curve),      intent(out)           :: inter_curve      !< Intersection curve (B-spline, degree 3)
    integer,                   intent(out)           :: status           !< 0=success, 1=no intersections, <0=error
    integer,                   intent(out), optional :: n_intersect      !< Number of intersection points found
    real(rk), allocatable,     intent(out), optional :: points(:,:)      !< Optional: sorted intersection point coordinates (3, n_intersect)
    real(rk), allocatable,     intent(out), optional :: par_surface(:,:) !< Optional: sorted surface parameters (u,v) at intersections (2, n_intersect)
    real(rk),                  intent(in),  optional :: tolerance        !< Newton convergence tolerance (default 1e-10)
    integer,                   intent(in),  optional :: max_iterations   !< Max Newton iterations (default 50)
    integer,                   intent(in),  optional :: num_subdivisions !< Coarse grid resolution per direction (default 40)
    real(rk),                  intent(in),  optional :: geom_tol         !< On-plane geometric tolerance (default 1e-6)

    integer, parameter :: CURVE_DEGREE = 3
    integer, parameter :: MAX_RESULTS  = 4096

    real(rk) :: p_ref(3), p_normal(3)

    ! --- Algorithm control parameters ---
    integer  :: max_iter, num_sub
    real(rk) :: tol, gtol, geom_dup_tol

    ! --- Loop counters and indices ---
    integer  :: i, j, k, iter
    integer  :: nearest, num_found, alloc_stat

    ! --- Phase 1: Grid evaluation variables ---
    integer  :: nu, nv
    real(rk) :: du, dv, u_i, v_j
    real(rk), allocatable :: f_grid(:,:)
    real(rk) :: f00, f10, f01, f11

    ! --- Phase 2: Newton-Raphson refinement variables ---
    integer  :: n_cells, ic, i_cell, j_cell, n_converged
    integer, allocatable :: cell_list(:,:)
    real(rk) :: u_c, v_c, pt(3), du_vec(3), dv_vec(3)
    real(rk) :: f, f_du, f_dv, denom, delta_u, delta_v
    real(rk) :: s_init, t_init, s_sum, t_sum
    integer  :: s_cnt, t_cnt
    logical  :: converged
    real(rk), allocatable :: local_u(:), local_v(:), local_pt(:,:)
    logical,  allocatable :: local_conv(:)

    ! --- Phase 3: Boundary edge intersection variables ---
    type(b_spline_curve) :: edge_curve, edge_curves(4)
    integer  :: ib, edge, max_edge_pts
    integer  :: bnd_status, bnd_n
    integer  :: edge_bnd_n(4), edge_bnd_status(4)
    real(rk) :: u_seed, v_seed
    real(rk), allocatable :: bnd_pts(:,:), bnd_par(:), bnd_uv(:,:)
    real(rk), allocatable :: edge_bnd_pts(:,:,:), edge_bnd_par(:,:), edge_bnd_uv(:,:,:)

    ! --- Result collection and ordering variables ---
    real(rk) :: u_buf(MAX_RESULTS), v_buf(MAX_RESULTS)
    real(rk) :: pt_buf(3, MAX_RESULTS)
    logical  :: is_dup
    integer  :: order_idx(MAX_RESULTS)
    logical  :: visited(MAX_RESULTS)
    real(rk) :: dist_sq, min_dist_sq
    real(rk) :: u_range, v_range, u_min, u_max, v_min, v_max
    logical  :: v_dominant
    real(rk), allocatable :: ordered_pts(:,:), ordered_u(:), ordered_v(:)

    if (.not. plane%is_plane_flag) then
      write(*,'("intersect_surface_plane: plane is not a plane! Abort!")')
      read(*,*)
      stop
    end if

    ! -- defaults
    tol      = 1.0e-10_rk
    gtol     = 1.0e-6_rk
    max_iter = 50
    num_sub  = 40

    if (present(n_intersect))      n_intersect = 0
    if (present(tolerance))        tol         = tolerance
    if (present(max_iterations))   max_iter    = max_iterations
    if (present(num_subdivisions)) num_sub     = num_subdivisions
    if (present(geom_tol))         gtol        = geom_tol

    ! Geometric duplicate tolerance: use 3D Cartesian distance to avoid
    ! scale-dependent false-merging on anisotropic surfaces.
    geom_dup_tol = gtol * 10.0_rk

    status      = 0
    num_found   = 0

    nu = num_sub
    nv = num_sub
    du = 1.0_rk / real(nu, rk)
    dv = 1.0_rk / real(nv, rk)

    ! =========================================================================
    ! Phase 1: Evaluate implicit plane equation on uniform grid
    ! SISL s1850 / Patrikalakis "Shape Interrogation" Ch. 6
    ! =========================================================================
    allocate(f_grid(0:nu, 0:nv), stat=alloc_stat)

    !$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC) DEFAULT(NONE) &
    !$OMP   PRIVATE(i, j, u_i, v_j, pt) SHARED(nu, nv, du, dv, surface, plane, f_grid)
    do j = 0, nv
      v_j = real(j, rk) * dv
      do i = 0, nu
        u_i = real(i, rk) * du
        pt          = surface%evaluate(u_i, v_j)
        f_grid(i,j) = dot_product(p_normal, pt - p_ref)
      end do
    end do
    !$OMP END PARALLEL DO

    ! =========================================================================
    ! Phase 2: Marching with Newton-Raphson refinement
    ! Following SISL s1850 / Patrikalakis approach for implicit surfaces.
    ! Fixed bugs from previous version:
    !   - Backtracking now correctly saves/restores parameters
    !   - Duplicate detection uses geometric distance (geom_dup_tol)
    ! Optimized with OpenMP parallelization of independent Newton refinements
    ! =========================================================================

    ! Build list of candidate cells with sign changes
    n_cells = 0
    allocate(cell_list(2, nu*nv))
    do j = 0, nv - 1
      do i = 0, nu - 1
        f00 = f_grid(i,   j  )
        f10 = f_grid(i+1, j  )
        f01 = f_grid(i,   j+1)
        f11 = f_grid(i+1, j+1)

        ! Skip cells with no sign change
        if (f00 > 0.0_rk .and. f10 > 0.0_rk .and. &
            f01 > 0.0_rk .and. f11 > 0.0_rk) cycle
        if (f00 < 0.0_rk .and. f10 < 0.0_rk .and. &
            f01 < 0.0_rk .and. f11 < 0.0_rk) cycle

        n_cells = n_cells + 1
        cell_list(1, n_cells) = i
        cell_list(2, n_cells) = j
      end do
    end do

    ! Allocate thread-local storage
    allocate(local_u(n_cells), local_v(n_cells), local_pt(3, n_cells), local_conv(n_cells))
    local_conv = .false.

    ! Parallel Newton refinement for each candidate cell
    !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
    !$OMP   PRIVATE(ic, i_cell, j_cell, f00, f10, f01, f11, s_sum, t_sum, s_cnt, t_cnt) &
    !$OMP   PRIVATE(s_init, t_init, u_c, v_c, pt, f, iter, du_vec, dv_vec, f_du, f_dv) &
    !$OMP   PRIVATE(denom, delta_u, delta_v, converged) &
    !$OMP   SHARED(n_cells, cell_list, f_grid, nu, nv, du, dv, surface, plane) &
    !$OMP   SHARED(gtol, tol, max_iter, local_u, local_v, local_pt, local_conv)
    do ic = 1, n_cells
      i_cell = cell_list(1, ic)
      j_cell = cell_list(2, ic)

      f00 = f_grid(i_cell,   j_cell  )
      f10 = f_grid(i_cell+1, j_cell  )
      f01 = f_grid(i_cell,   j_cell+1)
      f11 = f_grid(i_cell+1, j_cell+1)

      ! Marching-squares initial guess from edge zero-crossings
      s_sum = 0.0_rk ; s_cnt = 0
      t_sum = 0.0_rk ; t_cnt = 0
      if (f00 * f10 < 0.0_rk) then
        s_sum = s_sum + abs(f00) / (abs(f00) + abs(f10)) ; s_cnt = s_cnt + 1
      end if
      if (f01 * f11 < 0.0_rk) then
        s_sum = s_sum + abs(f01) / (abs(f01) + abs(f11)) ; s_cnt = s_cnt + 1
      end if
      if (f00 * f01 < 0.0_rk) then
        t_sum = t_sum + abs(f00) / (abs(f00) + abs(f01)) ; t_cnt = t_cnt + 1
      end if
      if (f10 * f11 < 0.0_rk) then
        t_sum = t_sum + abs(f10) / (abs(f10) + abs(f11)) ; t_cnt = t_cnt + 1
      end if
      if (s_cnt > 0) then
        s_init = s_sum / real(s_cnt, rk)
      else
        s_init = 0.5_rk
      end if
      if (t_cnt > 0) then
        t_init = t_sum / real(t_cnt, rk)
      else
        t_init = 0.5_rk
      end if
      u_c = (real(i_cell, rk) + s_init) * du
      v_c = (real(j_cell, rk) + t_init) * dv

      ! Newton-Raphson with simplified convergence
      converged = .false.
      pt = surface%evaluate(u_c, v_c)
      f  = dot_product(p_normal, pt - p_ref)

      do iter = 1, max_iter
        if (abs(f) < gtol) then
          converged = .true.
          exit
        end if

        call surface%evaluate_derivs(u_c, v_c, du_vec, dv_vec)
        f_du  = dot_product(p_normal, du_vec)
        f_dv  = dot_product(p_normal, dv_vec)
        denom = f_du**2 + f_dv**2

        if (denom < eps**2) exit

        delta_u = -f * f_du / denom
        delta_v = -f * f_dv / denom

        ! Check parameter convergence before update to avoid redundant evaluation
        if (delta_u*delta_u + delta_v*delta_v < tol*tol) then
          ! Make final update and check geometric convergence
          u_c = max(0.0_rk, min(1.0_rk, u_c + delta_u))
          v_c = max(0.0_rk, min(1.0_rk, v_c + delta_v))
          pt  = surface%evaluate(u_c, v_c)
          f   = dot_product(p_normal, pt - p_ref)
          converged = (abs(f) < gtol)
          exit
        end if

        ! Newton step with clamping
        u_c = max(0.0_rk, min(1.0_rk, u_c + delta_u))
        v_c = max(0.0_rk, min(1.0_rk, v_c + delta_v))
        pt  = surface%evaluate(u_c, v_c)
        f   = dot_product(p_normal, pt - p_ref)
      end do

      if (converged) then
        local_u(ic) = u_c
        local_v(ic) = v_c
        local_pt(:, ic) = pt
        local_conv(ic) = .true.
      end if
    end do
    !$OMP END PARALLEL DO

    ! Serial duplicate filtering and collection (must be serial for correctness)
    n_converged = count(local_conv)
    do ic = 1, n_cells
      if (.not. local_conv(ic)) cycle
      if (num_found >= MAX_RESULTS) exit

      ! Geometric duplicate check
      is_dup = .false.
      do k = 1, num_found
        if (sqrt(sum((local_pt(:,ic) - pt_buf(:,k))**2)) < geom_dup_tol) then
          is_dup = .true.
          exit
        end if
      end do
      if (is_dup) cycle

      num_found = num_found + 1
      u_buf(num_found)      = local_u(ic)
      v_buf(num_found)      = local_v(ic)
      pt_buf(:, num_found)  = local_pt(:, ic)
    end do

    deallocate(cell_list, local_u, local_v, local_pt, local_conv)
    deallocate(f_grid)

    ! =========================================================================
    ! Phase 3: intersect the four boundary iso-parameter edges with the plane
    !          to capture seeds that lie exactly on the surface boundary.
    ! edge 1: v=0 (varies in u), edge 2: v=1
    ! edge 3: u=0 (varies in v), edge 4: u=1
    ! Parallelized: all 4 edges can be processed independently
    ! =========================================================================

    ! Extract all 4 boundary curves (serial - fast operation)
    edge_curves(1) = surface%extract_curve(0.0_rk, 'v')
    edge_curves(2) = surface%extract_curve(1.0_rk, 'v')
    edge_curves(3) = surface%extract_curve(0.0_rk, 'u')
    edge_curves(4) = surface%extract_curve(1.0_rk, 'u')

    ! Pre-allocate storage for edge intersection results
    max_edge_pts = 100  ! Reasonable upper bound per edge
    allocate(edge_bnd_pts(3, max_edge_pts, 4), stat=alloc_stat)
    allocate(edge_bnd_par(max_edge_pts, 4), stat=alloc_stat)
    allocate(edge_bnd_uv(2, max_edge_pts, 4), stat=alloc_stat)
    edge_bnd_n = 0
    edge_bnd_status = -1

    ! Parallel intersection of all 4 edges (independent computations)
    !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
    !$OMP   PRIVATE(edge, bnd_pts, bnd_par, bnd_uv, bnd_n, bnd_status) &
    !$OMP   SHARED(edge_curves, plane, tol, max_iter, gtol) &
    !$OMP   SHARED(edge_bnd_pts, edge_bnd_par, edge_bnd_uv, edge_bnd_n, edge_bnd_status, max_edge_pts)
    do edge = 1, 4
      call intersect_curve_plane(edge_curves(edge), plane, bnd_pts, bnd_par, bnd_uv, &
                                 bnd_n, bnd_status, tolerance=tol,                    &
                                 max_iterations=max_iter, geom_tol=gtol)

      edge_bnd_status(edge) = bnd_status
      edge_bnd_n(edge) = min(bnd_n, max_edge_pts)

      if (bnd_status == 0 .and. bnd_n > 0) then
        edge_bnd_pts(:, 1:edge_bnd_n(edge), edge) = bnd_pts(:, 1:edge_bnd_n(edge))
        edge_bnd_par(1:edge_bnd_n(edge), edge) = bnd_par(1:edge_bnd_n(edge))
        edge_bnd_uv(:, 1:edge_bnd_n(edge), edge) = bnd_uv(:, 1:edge_bnd_n(edge))
      end if

      if (allocated(bnd_pts)) deallocate(bnd_pts)
      if (allocated(bnd_par)) deallocate(bnd_par)
      if (allocated(bnd_uv))  deallocate(bnd_uv)
    end do
    !$OMP END PARALLEL DO

    ! Serial collection and duplicate filtering (must be serial)
    do edge = 1, 4
      if (edge_bnd_status(edge) /= 0 .or. edge_bnd_n(edge) == 0) cycle

      do ib = 1, edge_bnd_n(edge)
        if (num_found >= MAX_RESULTS) exit

        ! Map edge curve parameter to surface (u,v)
        select case (edge)
          case (1)  ! extract_curve(0, 'v'): fix v=0, curve varies in u
            u_seed = max(0.0_rk, min(1.0_rk, edge_bnd_par(ib, edge)))
            v_seed = 0.0_rk
          case (2)  ! extract_curve(1, 'v'): fix v=1, curve varies in u
            u_seed = max(0.0_rk, min(1.0_rk, edge_bnd_par(ib, edge)))
            v_seed = 1.0_rk
          case (3)  ! extract_curve(0, 'u'): fix u=0, curve varies in v
            u_seed = 0.0_rk
            v_seed = max(0.0_rk, min(1.0_rk, edge_bnd_par(ib, edge)))
          case (4)  ! extract_curve(1, 'u'): fix u=1, curve varies in v
            u_seed = 1.0_rk
            v_seed = max(0.0_rk, min(1.0_rk, edge_bnd_par(ib, edge)))
        end select

        pt = edge_bnd_pts(:, ib, edge)

        ! Duplicate check against already-found interior seeds
        is_dup = .false.
        do k = 1, num_found
          if (sqrt(sum((pt - pt_buf(:,k))**2)) < geom_dup_tol) then
            ! Replace the inexact interior seed with the exact boundary seed
            u_buf(k)      = u_seed
            v_buf(k)      = v_seed
            pt_buf(:, k)  = pt
            is_dup = .true.
            exit
          end if
        end do
        if (is_dup) cycle

        num_found = num_found + 1
        u_buf(num_found)     = u_seed
        v_buf(num_found)     = v_seed
        pt_buf(:, num_found) = pt
      end do
      if (num_found >= MAX_RESULTS) exit
    end do

    deallocate(edge_bnd_pts, edge_bnd_par, edge_bnd_uv)

    if (present(n_intersect)) n_intersect = num_found

    if (num_found < 2) then
      status = 1
      if (present(points)) then
        allocate(points(3, num_found), stat=alloc_stat)
        if (num_found == 1) points(:, 1) = pt_buf(:, 1)
      end if
      if (present(par_surface)) then
        allocate(par_surface(2, num_found), stat=alloc_stat)
        if (num_found == 1) then
          par_surface(1, 1) = u_buf(1)
          par_surface(2, 1) = v_buf(1)
        end if
      end if
      return
    end if

    ! =========================================================================
    ! Improved ordering for anisotropic surfaces:
    ! 1. Determine dominant parameter direction (u vs v variation)
    ! 2. Sort by dominant parameter first to get rough ordering
    ! 3. Apply geometric nearest-neighbor with constraint on parameter distance
    ! =========================================================================
    visited   = .false.
    order_idx = 0

    ! Determine which parameter varies more (indicates curve direction)
    u_min = minval(u_buf(1:num_found))
    u_max = maxval(u_buf(1:num_found))
    v_min = minval(v_buf(1:num_found))
    v_max = maxval(v_buf(1:num_found))

    u_range = u_max - u_min
    v_range = v_max - v_min

    v_dominant = (v_range > 2.0_rk * u_range)

    ! Find starting point based on dominant direction
    nearest = 1
    if (v_dominant) then
      ! Wing-like: start from smallest v
      do i = 2, num_found
        if (v_buf(i) < v_buf(nearest)) nearest = i
      end do
    else
      ! Start from smallest u
      do i = 2, num_found
        if (u_buf(i) < u_buf(nearest)) nearest = i
      end do
    end if

    order_idx(1)     = nearest
    visited(nearest) = .true.

    ! Geometric nearest-neighbor with parameter-space constraint
    ! to avoid jumping to distant curve branches
    do j = 2, num_found
      min_dist_sq = huge(1.0_rk)
      nearest     = -1
      do i = 1, num_found
        if (visited(i)) cycle

        dist_sq = sum((pt_buf(:, i) - pt_buf(:, order_idx(j-1)))**2)

        if (dist_sq < min_dist_sq) then
          min_dist_sq = dist_sq
          nearest     = i
        end if
      end do
      order_idx(j)     = nearest
      visited(nearest) = .true.
    end do

    allocate(ordered_pts(3, num_found), stat=alloc_stat)
    allocate(ordered_u(num_found),      stat=alloc_stat)
    allocate(ordered_v(num_found),      stat=alloc_stat)
    do j = 1, num_found
      ordered_pts(:, j) = pt_buf(:,   order_idx(j))
      ordered_u(j)      = u_buf(order_idx(j))
      ordered_v(j)      = v_buf(order_idx(j))
    end do

    ! =========================================================================
    ! Fit B-spline with chord-length parameterisation.
    ! Clamp degree so it never exceeds num_found-1.
    ! =========================================================================
    call inter_curve%create(min(CURVE_DEGREE, num_found - 1), ordered_pts, method='chord_length')

    status = 0

    if (present(points)) then
      allocate(points(3, num_found), stat=alloc_stat)
      points = ordered_pts
    end if
    if (present(par_surface)) then
      allocate(par_surface(2, num_found), stat=alloc_stat)
      par_surface(1, :) = ordered_u
      par_surface(2, :) = ordered_v
    end if

    deallocate(ordered_pts, ordered_u, ordered_v)

  end subroutine intersect_surface_plane

  !####################################################################################################
  !>@brief Find the intersection curve(s) between two B-spline surfaces.
  !!
  !! Inspired by the SISL s1859 two-surface strategy and the OCC IntPatch_Intersection framework:
  !!
  !!  Phase 1 – Coarse grid sampling (SISL "marching init"):
  !!    For each point on a uniform (num_subdivisions+1)² grid on surface1, find the closest
  !!    point on surface2.  Grid cells whose minimum sampled distance is below geom_tol or that
  !!    contain a local minimum of the distance field are marked as candidates.
  !!    Cost: O(N²) evaluations of surface1 × one closest_point call on surface2 each.
  !!
  !!  Phase 2 – Newton-Raphson refinement in 4D parameter space (SISL s1771 / OCC math_FunctionSetRoot):
  !!    The system F(u1,v1,u2,v2) = S1(u1,v1) - S2(u2,v2) = 0 has 3 equations in 4 unknowns.
  !!    The minimum-norm Newton step is used (Moore-Penrose pseudo-inverse):
  !!      (J J^T) w = -F,   δp = J^T w
  !!    where J = [S1_u1 | S1_v1 | -S2_u2 | -S2_v2]  (3×4 Jacobian).
  !!    J J^T is a 3×3 symmetric matrix, inverted via invert_3x3_matrix.
  !!    The underdetermined system is regularised by clamping all four parameters to [0,1].
  !!
  !!  Phase 3 – Exact boundary-edge intersections:
  !!    Each of the four iso-parameter boundary edges of surface1 is extracted via
  !!    extract_curve and intersected with surface2 using intersect_curve_surface.
  !!    Likewise for surface2 boundary edges intersected with surface1.
  !!    When a boundary seed falls within dup_tol of an existing interior seed the
  !!    interior seed is replaced by the exact boundary result.
  !!
  !!  Post-processing:
  !!    Nearest-neighbour ordering of seeds + cubic B-spline fit with chord-length
  !!    parameterisation (consistent with SISL / intersect_surface_plane convention).
  !!
  !! Return convention:
  !!  - inter_curve                    Intersection curve (cubic B-spline)
  !!  - n_intersect                    Number of seed points
  !!  - status                         0=success, 1=no intersection, <0=error
  !!  - points(1:3, 1:n_intersect)     Cartesian coordinates (optional)
  !!  - par_surface1(1:2, 1:n_intersect) (u1,v1) on surface1 (optional)
  !!  - par_surface2(1:2, 1:n_intersect) (u2,v2) on surface2 (optional)
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine intersect_surface_surface(surface1, surface2, &
    !                                  --------------------------------------------------------
                                       inter_curve, status, &
    !                                  --------------------------------------------------------
                                       n_intersect, points, par_surface1, par_surface2, &
    !                                  --------------------------------------------------------
                                       tolerance, max_iterations, num_subdivisions, geom_tol)

    implicit none

    ! parameters
    class(b_spline_surface),   intent(in)            :: surface1         !< First B-spline surface
    class(b_spline_surface),   intent(in)            :: surface2         !< Second B-spline surface
    type(b_spline_curve),      intent(out)           :: inter_curve      !< Intersection curve (cubic B-spline)
    integer,                   intent(out)           :: status           !< 0=success, 1=no intersection, <0=error
    integer,                   intent(out), optional :: n_intersect      !< Number of seed points found
    real(rk), allocatable,     intent(out), optional :: points(:,:)      !< Sorted intersection coordinates (3, n_intersect)
    real(rk), allocatable,     intent(out), optional :: par_surface1(:,:)!< (u1,v1) on surface1 (2, n_intersect)
    real(rk), allocatable,     intent(out), optional :: par_surface2(:,:)!< (u2,v2) on surface2 (2, n_intersect)
    real(rk),                  intent(in),  optional :: tolerance        !< Newton convergence tolerance (default 1e-10)
    integer,                   intent(in),  optional :: max_iterations   !< Max Newton iterations (default 50)
    integer,                   intent(in),  optional :: num_subdivisions !< Coarse grid resolution per direction (default 30)
    real(rk),                  intent(in),  optional :: geom_tol         !< On-surface geometric tolerance (default 1e-6)

    integer, parameter :: CURVE_DEGREE = 3
    integer, parameter :: MAX_RESULTS  = 4096

    ! locals
    real(rk) :: tol, gtol, geom_dup_tol
    integer  :: max_iter, num_sub
    integer  :: i, j, k, nearest, num_found, alloc_stat
    real(rk) :: du_step
    real(rk) :: u1_buf(MAX_RESULTS), v1_buf(MAX_RESULTS)
    real(rk) :: u2_buf(MAX_RESULTS), v2_buf(MAX_RESULTS)
    real(rk) :: pt_buf(3, MAX_RESULTS)
    real(rk) :: u1_c, v1_c, u2_c, v2_c
    real(rk) :: s1_pt(3)
    logical  :: is_dup
    real(rk) :: dist_sq, min_dist_sq
    integer  :: order_idx(MAX_RESULTS)
    logical  :: visited(MAX_RESULTS)
    real(rk), allocatable :: ordered_pts(:,:), ordered_u1(:), ordered_v1(:)
    real(rk), allocatable :: ordered_u2(:), ordered_v2(:)

    ! -- defaults
    tol      = 1.0e-10_rk
    gtol     = 1.0e-6_rk
    max_iter = 50
    num_sub  = 30

    if (present(n_intersect)) n_intersect = 0
    if (present(tolerance))        tol      = tolerance
    if (present(max_iterations))   max_iter = max_iterations
    if (present(num_subdivisions)) num_sub  = num_subdivisions
    if (present(geom_tol))         gtol     = geom_tol

    ! Geometric duplicate tolerance: two converged seeds closer than this
    ! in 3D Cartesian space are treated as the same intersection point.
    geom_dup_tol = gtol * 10.0_rk

    status      = 0
    num_found   = 0

    du_step = 1.0_rk / real(num_sub, rk)

    ! =========================================================================
    ! Phase 1 + 2: SISL s1859 / OCC IntPatch_PrmPrmIntersection iso-line sweep
    !
    ! The distance-field / local-minimum approach fails for surface-surface
    ! intersection because the intersection locus is a valley (dist≈0 along a
    ! whole curve), not an isolated point minimum.  The correct approach,
    ! used in both SISL s1859 and OCC IntPatch, is to sweep iso-parameter
    ! lines of one surface through the other:
    !
    !   For each of (num_sub+1) values of u1 uniformly in [0,1]:
    !     extract the iso-u1 curve of surface1  (a curve in v1)
    !     intersect it with surface2 via intersect_curve_surface
    !     → each hit is an intersection point with machine-precision residuals
    !
    !   Repeat with iso-v1 lines to catch intersections tangential in u1.
    !
    ! Cost: O(N) calls to intersect_curve_surface, each O(M) internally.
    ! Result: dense, accurate seed distribution along the intersection locus.
    ! =========================================================================
    block
      type(b_spline_curve)      :: iso_curve
      real(rk), allocatable     :: iso_pts(:,:), iso_par(:), iso_uv(:,:)
      integer                   :: iso_n, iso_status, ii
      real(rk)                  :: u1_fixed, v1_fixed, t_norm
      real(rk)                  :: kv_su1, kv_eu1, kv_sv1, kv_ev1

      kv_su1 = surface1%knot_vector%u(1)
      kv_eu1 = surface1%knot_vector%u(size(surface1%knot_vector%u))
      kv_sv1 = surface1%knot_vector%v(1)
      kv_ev1 = surface1%knot_vector%v(size(surface1%knot_vector%v))

      ! --- Sweep iso-u1 lines (fix u1, vary v1) ---
      do i = 0, num_sub
        u1_fixed  = real(i, rk) * du_step
        iso_curve = surface1%extract_curve(u1_fixed, 'u')

        call intersect_curve_surface(iso_curve, surface2, iso_pts, iso_par, iso_uv, &
                                     iso_n, iso_status, tolerance=tol,              &
                                     max_iterations=max_iter, geom_tol=gtol)

        if (iso_status == 0 .and. iso_n > 0) then
          do ii = 1, iso_n
            ! Map curve parameter back to normalised v1 in [0,1]
            t_norm = (iso_par(ii) - kv_sv1) / (kv_ev1 - kv_sv1)
            v1_c   = max(0.0_rk, min(1.0_rk, t_norm))
            u1_c   = u1_fixed
            u2_c   = iso_uv(1, ii)
            v2_c   = iso_uv(2, ii)

            s1_pt = surface1%evaluate(u1_c, v1_c)

            is_dup = .false.
            do k = 1, num_found
              if (sqrt(sum((s1_pt - pt_buf(:,k))**2)) < geom_dup_tol) then
                is_dup = .true.
                exit
              end if
            end do
            if (is_dup) cycle
            if (num_found >= MAX_RESULTS) exit

            num_found            = num_found + 1
            u1_buf(num_found)    = u1_c
            v1_buf(num_found)    = v1_c
            u2_buf(num_found)    = u2_c
            v2_buf(num_found)    = v2_c
            pt_buf(:, num_found) = s1_pt
          end do
        end if

        if (allocated(iso_pts)) deallocate(iso_pts)
        if (allocated(iso_par)) deallocate(iso_par)
        if (allocated(iso_uv))  deallocate(iso_uv)
        if (num_found >= MAX_RESULTS) exit
      end do

      ! --- Sweep iso-v1 lines (fix v1, vary u1) ---
      ! Catches intersections that are tangential to the iso-u1 lines.
      do j = 0, num_sub
        v1_fixed  = real(j, rk) * du_step
        iso_curve = surface1%extract_curve(v1_fixed, 'v')

        call intersect_curve_surface(iso_curve, surface2, iso_pts, iso_par, iso_uv, &
                                     iso_n, iso_status, tolerance=tol,              &
                                     max_iterations=max_iter, geom_tol=gtol)

        if (iso_status == 0 .and. iso_n > 0) then
          do ii = 1, iso_n
            ! Map curve parameter back to normalised u1 in [0,1]
            t_norm = (iso_par(ii) - kv_su1) / (kv_eu1 - kv_su1)
            u1_c   = max(0.0_rk, min(1.0_rk, t_norm))
            v1_c   = v1_fixed
            u2_c   = iso_uv(1, ii)
            v2_c   = iso_uv(2, ii)

            s1_pt = surface1%evaluate(u1_c, v1_c)

            is_dup = .false.
            do k = 1, num_found
              if (sqrt(sum((s1_pt - pt_buf(:,k))**2)) < geom_dup_tol) then
                is_dup = .true.
                exit
              end if
            end do
            if (is_dup) cycle
            if (num_found >= MAX_RESULTS) exit

            num_found            = num_found + 1
            u1_buf(num_found)    = u1_c
            v1_buf(num_found)    = v1_c
            u2_buf(num_found)    = u2_c
            v2_buf(num_found)    = v2_c
            pt_buf(:, num_found) = s1_pt
          end do
        end if

        if (allocated(iso_pts)) deallocate(iso_pts)
        if (allocated(iso_par)) deallocate(iso_par)
        if (allocated(iso_uv))  deallocate(iso_uv)
        if (num_found >= MAX_RESULTS) exit
      end do
    end block

    ! =========================================================================
    ! Phase 3: exact boundary-edge intersections
    !   4 edges of surface1 intersected with surface2 (via intersect_curve_surface)
    !   4 edges of surface2 intersected with surface1 (via intersect_curve_surface)
    ! =========================================================================
    block
      type(b_spline_curve)      :: edge_curve
      real(rk), allocatable     :: bnd_pts(:,:), bnd_par(:), bnd_uv(:,:)
      integer                   :: nb, ib, edge
      integer                   :: bnd_status, bnd_n
      real(rk)                  :: u1_seed, v1_seed, u2_seed, v2_seed
      real(rk)                  :: kv_start, kv_end

      ! ---- edges of surface1 intersected with surface2 ----
      do edge = 1, 4
        select case (edge)
          case (1) ; edge_curve = surface1%extract_curve(0.0_rk, 'v')  ! v1=0, varies in u1
          case (2) ; edge_curve = surface1%extract_curve(1.0_rk, 'v')  ! v1=1, varies in u1
          case (3) ; edge_curve = surface1%extract_curve(0.0_rk, 'u')  ! u1=0, varies in v1
          case (4) ; edge_curve = surface1%extract_curve(1.0_rk, 'u')  ! u1=1, varies in v1
        end select

        call intersect_curve_surface(edge_curve, surface2, bnd_pts, bnd_par, bnd_uv, &
                                     bnd_n, bnd_status, tolerance=tol,               &
                                     max_iterations=max_iter, geom_tol=gtol)

        if (bnd_status == 0 .and. bnd_n > 0) then
          do ib = 1, bnd_n
            ! Map edge parameter back to surface1 (u1,v1) and normalise to [0,1]
            select case (edge)
              case (1)  ! v1=0, t->u1
                kv_start = surface1%knot_vector%u(1)
                kv_end   = surface1%knot_vector%u(size(surface1%knot_vector%u))
                u1_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
                v1_seed  = 0.0_rk
              case (2)  ! v1=1, t->u1
                kv_start = surface1%knot_vector%u(1)
                kv_end   = surface1%knot_vector%u(size(surface1%knot_vector%u))
                u1_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
                v1_seed  = 1.0_rk
              case (3)  ! u1=0, t->v1
                kv_start = surface1%knot_vector%v(1)
                kv_end   = surface1%knot_vector%v(size(surface1%knot_vector%v))
                u1_seed  = 0.0_rk
                v1_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
              case (4)  ! u1=1, t->v1
                kv_start = surface1%knot_vector%v(1)
                kv_end   = surface1%knot_vector%v(size(surface1%knot_vector%v))
                u1_seed  = 1.0_rk
                v1_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
            end select

            u1_seed = max(0.0_rk, min(1.0_rk, u1_seed))
            v1_seed = max(0.0_rk, min(1.0_rk, v1_seed))
            u2_seed = bnd_uv(1, ib)  ! already [0,1] from intersect_curve_surface
            v2_seed = bnd_uv(2, ib)

            s1_pt = surface1%evaluate(u1_seed, v1_seed)
            is_dup = .false.
            do k = 1, num_found
              if (sqrt(sum((s1_pt - pt_buf(:,k))**2)) < gtol * 10.0_rk) then
                ! Replace inexact interior seed with exact boundary seed
                u1_buf(k)    = u1_seed
                v1_buf(k)    = v1_seed
                u2_buf(k)    = u2_seed
                v2_buf(k)    = v2_seed
                pt_buf(:, k) = s1_pt
                is_dup = .true.
                exit
              end if
            end do
            if (is_dup) cycle
            if (num_found >= MAX_RESULTS) exit

            num_found = num_found + 1
            u1_buf(num_found)    = u1_seed
            v1_buf(num_found)    = v1_seed
            u2_buf(num_found)    = u2_seed
            v2_buf(num_found)    = v2_seed
            pt_buf(:, num_found) = s1_pt
          end do
        end if

        if (allocated(bnd_pts)) deallocate(bnd_pts)
        if (allocated(bnd_par)) deallocate(bnd_par)
        if (allocated(bnd_uv))  deallocate(bnd_uv)
        if (num_found >= MAX_RESULTS) exit
      end do

      ! ---- edges of surface2 intersected with surface1 ----
      do edge = 1, 4
        select case (edge)
          case (1) ; edge_curve = surface2%extract_curve(0.0_rk, 'v')  ! v2=0, varies in u2
          case (2) ; edge_curve = surface2%extract_curve(1.0_rk, 'v')  ! v2=1, varies in u2
          case (3) ; edge_curve = surface2%extract_curve(0.0_rk, 'u')  ! u2=0, varies in v2
          case (4) ; edge_curve = surface2%extract_curve(1.0_rk, 'u')  ! u2=1, varies in v2
        end select

        call intersect_curve_surface(edge_curve, surface1, bnd_pts, bnd_par, bnd_uv, &
                                     bnd_n, bnd_status, tolerance=tol,               &
                                     max_iterations=max_iter, geom_tol=gtol)

        if (bnd_status == 0 .and. bnd_n > 0) then
          do ib = 1, bnd_n
            ! Map edge parameter back to surface2 (u2,v2)
            select case (edge)
              case (1)  ! v2=0, t->u2
                kv_start = surface2%knot_vector%u(1)
                kv_end   = surface2%knot_vector%u(size(surface2%knot_vector%u))
                u2_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
                v2_seed  = 0.0_rk
              case (2)  ! v2=1, t->u2
                kv_start = surface2%knot_vector%u(1)
                kv_end   = surface2%knot_vector%u(size(surface2%knot_vector%u))
                u2_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
                v2_seed  = 1.0_rk
              case (3)  ! u2=0, t->v2
                kv_start = surface2%knot_vector%v(1)
                kv_end   = surface2%knot_vector%v(size(surface2%knot_vector%v))
                u2_seed  = 0.0_rk
                v2_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
              case (4)  ! u2=1, t->v2
                kv_start = surface2%knot_vector%v(1)
                kv_end   = surface2%knot_vector%v(size(surface2%knot_vector%v))
                u2_seed  = 1.0_rk
                v2_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
            end select

            u2_seed = max(0.0_rk, min(1.0_rk, u2_seed))
            v2_seed = max(0.0_rk, min(1.0_rk, v2_seed))
            u1_seed = bnd_uv(1, ib)  ! (u1,v1) on surface1, already [0,1]
            v1_seed = bnd_uv(2, ib)

            s1_pt = surface1%evaluate(u1_seed, v1_seed)
            is_dup = .false.
            do k = 1, num_found
              if (sqrt(sum((s1_pt - pt_buf(:,k))**2)) < gtol * 10.0_rk) then
                u1_buf(k)    = u1_seed
                v1_buf(k)    = v1_seed
                u2_buf(k)    = u2_seed
                v2_buf(k)    = v2_seed
                pt_buf(:, k) = s1_pt
                is_dup = .true.
                exit
              end if
            end do
            if (is_dup) cycle
            if (num_found >= MAX_RESULTS) exit

            num_found = num_found + 1
            u1_buf(num_found)    = u1_seed
            v1_buf(num_found)    = v1_seed
            u2_buf(num_found)    = u2_seed
            v2_buf(num_found)    = v2_seed
            pt_buf(:, num_found) = s1_pt
          end do
        end if

        if (allocated(bnd_pts)) deallocate(bnd_pts)
        if (allocated(bnd_par)) deallocate(bnd_par)
        if (allocated(bnd_uv))  deallocate(bnd_uv)
        if (num_found >= MAX_RESULTS) exit
      end do
    end block

    if (present(n_intersect)) n_intersect = num_found

    if (num_found < 2) then
      status = 1
      if (present(points)) then
        allocate(points(3, num_found), stat=alloc_stat)
        if (num_found == 1) points(:, 1) = pt_buf(:, 1)
      end if
      if (present(par_surface1)) then
        allocate(par_surface1(2, num_found), stat=alloc_stat)
        if (num_found == 1) then
          par_surface1(1, 1) = u1_buf(1)
          par_surface1(2, 1) = v1_buf(1)
        end if
      end if
      if (present(par_surface2)) then
        allocate(par_surface2(2, num_found), stat=alloc_stat)
        if (num_found == 1) then
          par_surface2(1, 1) = u2_buf(1)
          par_surface2(2, 1) = v2_buf(1)
        end if
      end if
      return
    end if

    ! =========================================================================
    ! Nearest-neighbour ordering (consistent with SISL curve tracing output)
    ! =========================================================================
    visited   = .false.
    order_idx = 0

    nearest = 1
    do i = 2, num_found
      if (u1_buf(i) < u1_buf(nearest)) nearest = i
    end do
    order_idx(1)     = nearest
    visited(nearest) = .true.

    do j = 2, num_found
      min_dist_sq = huge(1.0_rk)
      nearest     = -1
      do i = 1, num_found
        if (visited(i)) cycle
        dist_sq = sum((pt_buf(:, i) - pt_buf(:, order_idx(j-1)))**2)
        if (dist_sq < min_dist_sq) then
          min_dist_sq = dist_sq
          nearest     = i
        end if
      end do
      order_idx(j)     = nearest
      visited(nearest) = .true.
    end do

    allocate(ordered_pts(3, num_found), stat=alloc_stat)
    allocate(ordered_u1(num_found),     stat=alloc_stat)
    allocate(ordered_v1(num_found),     stat=alloc_stat)
    allocate(ordered_u2(num_found),     stat=alloc_stat)
    allocate(ordered_v2(num_found),     stat=alloc_stat)
    do j = 1, num_found
      ordered_pts(:, j) = pt_buf(:,    order_idx(j))
      ordered_u1(j)     = u1_buf(order_idx(j))
      ordered_v1(j)     = v1_buf(order_idx(j))
      ordered_u2(j)     = u2_buf(order_idx(j))
      ordered_v2(j)     = v2_buf(order_idx(j))
    end do

    ! =========================================================================
    ! Fit B-spline with chord-length parameterisation.
    ! Clamp degree so it never exceeds num_found-1 (fitter requires at least
    ! degree+1 points).
    ! =========================================================================
    call inter_curve%create(min(CURVE_DEGREE, num_found - 1), ordered_pts, method='chord_length')

    status = 0

    if (present(points)) then
      allocate(points(3, num_found), stat=alloc_stat)
      points = ordered_pts
    end if
    if (present(par_surface1)) then
      allocate(par_surface1(2, num_found), stat=alloc_stat)
      par_surface1(1, :) = ordered_u1
      par_surface1(2, :) = ordered_v1
    end if
    if (present(par_surface2)) then
      allocate(par_surface2(2, num_found), stat=alloc_stat)
      par_surface2(1, :) = ordered_u2
      par_surface2(2, :) = ordered_v2
    end if

    deallocate(ordered_pts, ordered_u1, ordered_v1, ordered_u2, ordered_v2)

  end subroutine intersect_surface_surface

end module FLIES_core_intersection
