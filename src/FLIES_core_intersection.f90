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
  use FLIES_core_surface , only: b_spline_surface, b_spline_plane
  implicit none

  private

  public :: intersect_curve_plane
  public :: intersect_curve_surface
  public :: intersect_surface_plane
  public :: intersect_surface_surface

  contains
  ! ===================================================================================================
  ! ===================================================================================================
  !
  ! ****************************************   Shared utilities   *************************************
  !
  ! ===================================================================================================
  ! ===================================================================================================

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
    real(rk),             intent(in) :: bbox_min(3) !< Minimum corner of bbox
    real(rk),             intent(in) :: bbox_max(3) !< Maximum corner of bbox
    type(b_spline_plane), intent(in) :: plane       !< The datum plane
    logical                          :: intersects  !< True if bbox potentially intersects plane

    ! local
    real(rk) :: corners(3, 8), dist(8)
    real(rk) :: p_normal(3), p_ref(3)
    integer  :: i
    real(rk) :: d_min, d_max

    intersects = .false.

    if (.not. plane%is_plane()) then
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
  !>@brief Estimate discrete curvature from three points on a curve.
  !####################################################################################################
  function discrete_curve_curvature(p0, p1, p2) result(curvature)
    use FLIES_aux_math, only: cross_norm
    implicit none
    real(rk), intent(in) :: p0(3)      !< First point on the curve
    real(rk), intent(in) :: p1(3)      !< Second point on the curve
    real(rk), intent(in) :: p2(3)      !< Third point on the curve
    real(rk)             :: curvature  !< Estimated discrete curvature

    real(rk)             :: edge01(3), edge12(3), edge02(3)
    real(rk)             :: len01, len12, len02

    edge01 = p1 - p0
    edge12 = p2 - p1
    edge02 = p2 - p0

    len01 = sqrt(sum(edge01**2))
    len12 = sqrt(sum(edge12**2))
    len02 = sqrt(sum(edge02**2))

    if (len01 <= eps .or. len12 <= eps .or. len02 <= eps) then
      curvature = 0.0_rk
    else
      curvature = 2.0_rk * cross_norm(edge01, edge12) / (len01 * len12 * len02)
    end if

  end function discrete_curve_curvature

  ! ===================================================================================================
  ! ===================================================================================================
  !
  ! ***********************************   Curve-plane intersection   **********************************
  !
  ! ===================================================================================================
  ! ===================================================================================================



  !####################################################################################################
  !>@brief Estimate an adaptive subdivision count for curve-plane sampling.
  !!
  !! The estimate is based on physical curve length plus a discrete curvature proxy,
  !! which is closer to the step-control philosophy used by SISL/OCC than a purely
  !! fixed parameter-space subdivision count.
  !####################################################################################################
  function estimate_curve_plane_subdivisions(curve, base_num_subdiv, geom_tol) result(num_subdiv)
    implicit none
    type(b_spline_curve), intent(in) :: curve           !< Curve to be sampled
    integer,              intent(in) :: base_num_subdiv !< User-provided base subdivision count
    real(rk),             intent(in) :: geom_tol        !< Geometric tolerance used for step estimation
    integer                          :: num_subdiv      !< Estimated number of subdivisions

    integer, parameter :: NUM_PROBE = 17
    integer, parameter :: MAX_SUBDIV = 4096

    integer  :: i, n_curv
    real(rk) :: u_start, u_end, du_probe
    real(rk) :: curve_length, max_curvature
    real(rk) :: base_step, shape_tol, step_curv
    real(rk) :: probe_pts(3, NUM_PROBE)

    u_start = curve%knot_vector(1)
    u_end   = curve%knot_vector(size(curve%knot_vector))
    du_probe = (u_end - u_start) / real(NUM_PROBE - 1, rk)

    do i = 1, NUM_PROBE
      probe_pts(:, i) = curve%evaluate(u_start + real(i - 1, rk) * du_probe)
    end do

    curve_length = 0.0_rk
    do i = 1, NUM_PROBE - 1
      curve_length = curve_length + sqrt(sum((probe_pts(:, i+1) - probe_pts(:, i))**2))
    end do

    ! use here a quick discrete curvature estimate to adaptively refine the step size
    ! B-spline exact curvature is not needed and can be expensive to compute for high-degree curves.
    max_curvature = 0.0_rk
    do i = 2, NUM_PROBE - 1
      max_curvature = max(max_curvature, discrete_curve_curvature(probe_pts(:, i-1), &
                                                                  probe_pts(:, i),   &
                                                                  probe_pts(:, i+1)))
    end do

    num_subdiv = max(8, base_num_subdiv)
    if (curve_length <= eps) return

    base_step = curve_length / real(num_subdiv, rk)
    shape_tol = max(0.25_rk * base_step, 50.0_rk * geom_tol)

    if (max_curvature > eps) then
      step_curv = sqrt(8.0_rk * shape_tol / max_curvature)
      if (step_curv > eps) then
        n_curv = ceiling(curve_length / step_curv)
        num_subdiv = max(num_subdiv, n_curv)
      end if
    end if

    num_subdiv = min(MAX_SUBDIV, num_subdiv)

  end function estimate_curve_plane_subdivisions

  !####################################################################################################
  !>@brief Signed distance of a curve point to a plane.
  !####################################################################################################
  function eval_curve_plane_distance(curve, p_normal, p_ref, para) result(dist)
    implicit none
    type(b_spline_curve),  intent(in) :: curve       !< Curve to evaluate
    real(rk),              intent(in) :: p_normal(3) !< Plane normal vector
    real(rk),              intent(in) :: p_ref(3)    !< Reference point on the plane
    real(rk),              intent(in) :: para        !< Curve parameter value
    real(rk)                          :: dist

    dist = dot_product(p_normal, curve%evaluate(para) - p_ref)

  end function eval_curve_plane_distance

  !####################################################################################################
  !>@brief Derivative of the signed distance function for curve-plane intersection.
  !####################################################################################################
  function eval_curve_plane_distance_deriv(curve, p_normal, para) result(dist_deriv)
    implicit none
    type(b_spline_curve),  intent(in) :: curve       !< Curve to evaluate
    real(rk),              intent(in) :: p_normal(3) !< Plane normal vector
    real(rk),              intent(in) :: para        !< Curve parameter value
    real(rk)                          :: dist_deriv

    dist_deriv = dot_product(p_normal, curve%evaluate_deriv(para))

  end function eval_curve_plane_distance_deriv

  !####################################################################################################
  !>@brief Safeguarded Newton-bisection refinement for a bracketed curve-plane root.
  !!
  !! Refines a root of the signed distance function
  !! \f[
  !!   f(u) = \mathbf{n} \cdot (\mathbf{C}(u) - \mathbf{p}_0)
  !! \f]
  !! on a bracketed interval \f$[u_L,u_R]\f$. Each iteration first evaluates a
  !! Newton step
  !! \f[
  !!   u_{k+1}^{(N)} = u_k - \frac{f(u_k)}{f'(u_k)}
  !! \f]
  !! with
  !! \f[
  !!   f'(u) = \mathbf{n} \cdot \mathbf{C}'(u),
  !! \f]
  !! and accepts it only if it stays inside the current bracket. Otherwise the
  !! method falls back to the bisection midpoint. The bracket is then updated by
  !! the sign of \f$f\f$, which preserves robustness while retaining fast local
  !! convergence near simple roots.
  !####################################################################################################
  subroutine refine_curve_plane_root(curve, p_normal, p_ref, u_left_in, u_right_in, &
                                     tol, gtol, max_iter, u_root, converged)
    implicit none
    type(b_spline_curve),  intent(in)  :: curve       !< Curve whose plane root is refined
    real(rk),              intent(in)  :: p_normal(3) !< Plane normal vector
    real(rk),              intent(in)  :: p_ref(3)    !< Reference point on the plane
    real(rk),              intent(in)  :: u_left_in   !< Left bracket parameter
    real(rk),              intent(in)  :: u_right_in  !< Right bracket parameter
    real(rk),              intent(in)  :: tol         !< Parameter-space convergence tolerance
    real(rk),              intent(in)  :: gtol        !< Geometric on-plane tolerance
    integer,               intent(in)  :: max_iter    !< Maximum refinement iterations
    real(rk),              intent(out) :: u_root      !< Refined curve parameter at the root
    logical,               intent(out) :: converged   !< True if the refinement converged

    integer  :: iter
    real(rk) :: u_left, u_right, u_curr, u_trial, f_left, f_right, f_curr, f_trial
    real(rk) :: f_deriv

    converged = .false.
    u_left  = min(u_left_in, u_right_in)
    u_right = max(u_left_in, u_right_in)
    f_left  = eval_curve_plane_distance(curve, p_normal, p_ref, u_left)
    f_right = eval_curve_plane_distance(curve, p_normal, p_ref, u_right)

    if (abs(f_left) < gtol) then
      u_root = u_left
      converged = .true.
      return
    end if
    if (abs(f_right) < gtol) then
      u_root = u_right
      converged = .true.
      return
    end if
    if (f_left * f_right > 0.0_rk) then
      u_root = 0.5_rk * (u_left + u_right)
      return
    end if

    u_curr = 0.5_rk * (u_left + u_right)
    do iter = 1, max_iter
      f_curr = eval_curve_plane_distance(curve, p_normal, p_ref, u_curr)
      if (abs(f_curr) < gtol .or. abs(u_right - u_left) < tol) then
        u_root = u_curr
        converged = .true.
        return
      end if

      u_trial = 0.5_rk * (u_left + u_right)
      f_deriv = eval_curve_plane_distance_deriv(curve, p_normal, u_curr)
      if (abs(f_deriv) > eps) then
        if (u_curr - f_curr / f_deriv > u_left .and. u_curr - f_curr / f_deriv < u_right) then
          u_trial = u_curr - f_curr / f_deriv
        end if
      end if

      f_trial = eval_curve_plane_distance(curve, p_normal, p_ref, u_trial)
      if (abs(f_trial) < gtol) then
        u_root = u_trial
        converged = .true.
        return
      end if

      if (f_left * f_trial <= 0.0_rk) then
        u_right = u_trial
        f_right = f_trial
      else
        u_left = u_trial
        f_left = f_trial
      end if
      u_curr = 0.5_rk * (u_left + u_right)
    end do

    u_root = u_curr
    converged = abs(eval_curve_plane_distance(curve, p_normal, p_ref, u_root)) < 10.0_rk * gtol

  end subroutine refine_curve_plane_root

  !####################################################################################################
  !>@brief Refine a stationary point of the signed-distance function by bracketing f'(u)=0.
  !!
  !! Refines a stationary point of the curve-plane signed distance
  !! \f[
  !!   f(u) = \mathbf{n} \cdot (\mathbf{C}(u) - \mathbf{p}_0)
  !! \f]
  !! by solving for a zero of its derivative on a bracketed interval,
  !! \f[
  !!   f'(u) = \mathbf{n} \cdot \mathbf{C}'(u) = 0.
  !! \f]
  !! The method applies interval bisection to \f$f'(u)\f$: at each step the
  !! midpoint is evaluated and the subinterval with the sign change of \f$f'\f$
  !! is retained. This gives a robust refinement of tangential contact candidates,
  !! even when no sign change of \f$f\f$ itself is present.
  !####################################################################################################
  subroutine refine_curve_plane_stationary(curve, p_normal, u_left_in, u_right_in, &
                                           tol, max_iter, u_stat, converged)
    implicit none
    type(b_spline_curve),  intent(in)  :: curve       !< Curve whose stationary point is refined
    real(rk),              intent(in)  :: p_normal(3) !< Plane normal vector
    real(rk),              intent(in)  :: u_left_in   !< Left bracket parameter
    real(rk),              intent(in)  :: u_right_in  !< Right bracket parameter
    real(rk),              intent(in)  :: tol         !< Parameter-space convergence tolerance
    integer,               intent(in)  :: max_iter    !< Maximum refinement iterations
    real(rk),              intent(out) :: u_stat      !< Refined stationary parameter value
    logical,               intent(out) :: converged   !< True if the refinement converged

    integer  :: iter
    real(rk) :: u_left, u_right, u_mid, fd_left, fd_right, fd_mid

    converged = .false.
    u_left  = min(u_left_in, u_right_in)
    u_right = max(u_left_in, u_right_in)
    fd_left = eval_curve_plane_distance_deriv(curve, p_normal, u_left)
    fd_right = eval_curve_plane_distance_deriv(curve, p_normal, u_right)

    if (abs(fd_left) < eps) then
      u_stat = u_left
      converged = .true.
      return
    end if
    if (abs(fd_right) < eps) then
      u_stat = u_right
      converged = .true.
      return
    end if
    if (fd_left * fd_right > 0.0_rk) then
      u_stat = 0.5_rk * (u_left + u_right)
      return
    end if

    do iter = 1, max_iter
      u_mid = 0.5_rk * (u_left + u_right)
      fd_mid = eval_curve_plane_distance_deriv(curve, p_normal, u_mid)
      if (abs(fd_mid) < sqrt(max(tol, eps)) .or. abs(u_right - u_left) < tol) then
        u_stat = u_mid
        converged = .true.
        return
      end if

      if (fd_left * fd_mid <= 0.0_rk) then
        u_right = u_mid
        fd_right = fd_mid
      else
        u_left = u_mid
        fd_left = fd_mid
      end if
    end do

    u_stat = 0.5_rk * (u_left + u_right)
    converged = .true.

  end subroutine refine_curve_plane_stationary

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
    type(b_spline_curve), intent(in) :: curve         !< The B-spline curve
    real(rk),             intent(in) :: t_new         !< New curve parameter
    real(rk),             intent(in) :: t_existing(:) !< Array of existing curve parameters
    integer,              intent(in) :: n_existing    !< Number of existing intersections
    real(rk),             intent(in) :: param_tol     !< Parameter tolerance
    real(rk),             intent(in) :: geom_tol      !< Geometric tolerance (will be multiplied by 10)
    logical                          :: is_duplicate  !< True if new point is a duplicate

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
  !>@brief Append a curve-plane intersection unless it duplicates an existing one.
  !####################################################################################################
  subroutine append_curve_plane_intersection(curve, u_new, u_intersections, max_hits, num_hits, &
                                             param_tol, geom_tol)
    implicit none
    type(b_spline_curve),  intent(in)    :: curve              !< Curve on which the intersection lies
    real(rk),              intent(in)    :: u_new              !< New curve parameter to append
    integer,               intent(in)    :: max_hits           !< Maximum number of stored hits
    integer,               intent(inout) :: num_hits           !< Current number of stored hits
    real(rk),              intent(inout) :: u_intersections(:) !< Buffer of stored curve parameters
    real(rk),              intent(in)    :: param_tol          !< Parameter tolerance for duplicate detection
    real(rk),              intent(in)    :: geom_tol           !< Geometric tolerance for duplicate detection

    logical :: is_duplicate

    if (num_hits >= max_hits) return

    if (num_hits == 0) then
      num_hits = 1
      u_intersections(1) = u_new
      return
    end if

    is_duplicate = check_duplicate_curve_plane(curve, u_new, u_intersections(1:num_hits), &
                                               num_hits, param_tol, geom_tol)
    if (.not. is_duplicate) then
      num_hits = num_hits + 1
      u_intersections(num_hits) = u_new
    end if

  end subroutine append_curve_plane_intersection

  !####################################################################################################
  !>@brief Recursively inspect an interval for curve-plane roots and tangencies.
  !####################################################################################################
  recursive subroutine search_curve_plane_interval(curve, plane, p_normal, p_ref, u_left, u_right, &
                                                   f_left, f_right, depth, max_depth, u_tol_leaf, &
                                                   tol, gtol, max_iter, bbox_check, u_intersections, &
                                                   max_hits, num_hits)
    implicit none
    type(b_spline_curve),    intent(in)    :: curve              !< Curve to inspect
    type(b_spline_plane),    intent(in)    :: plane              !< Plane used for bbox rejection
    real(rk),                intent(in)    :: p_normal(3)        !< Plane normal vector
    real(rk),                intent(in)    :: p_ref(3)           !< Reference point on the plane
    real(rk),                intent(in)    :: u_left             !< Left interval bound
    real(rk),                intent(in)    :: u_right            !< Right interval bound
    real(rk),                intent(in)    :: f_left             !< Signed distance at left bound
    real(rk),                intent(in)    :: f_right            !< Signed distance at right bound
    integer,                 intent(in)    :: depth              !< Current recursion depth
    integer,                 intent(in)    :: max_depth          !< Maximum recursion depth
    real(rk),                intent(in)    :: u_tol_leaf         !< Minimum interval size before leaf handling
    real(rk),                intent(in)    :: tol                !< Parameter-space convergence tolerance
    real(rk),                intent(in)    :: gtol               !< Geometric on-plane tolerance
    integer,                 intent(in)    :: max_iter           !< Maximum refinement iterations
    logical,                 intent(in)    :: bbox_check         !< Enable bounding-box rejection
    integer,                 intent(in)    :: max_hits           !< Maximum number of stored intersections
    integer,                 intent(inout) :: num_hits           !< Current number of stored intersections
    real(rk),                intent(inout) :: u_intersections(:) !< Buffer of stored curve parameters

    logical  :: bbox_intersects, converged, found_candidate
    real(rk) :: u_mid, f_mid, fd_left, fd_mid, fd_right, u_root, u_stat, f_stat
    real(rk) :: bbox_min(3), bbox_max(3)

    if (num_hits >= max_hits) return

    bbox_intersects = .true.
    if (bbox_check) then
      call curve%compute_bbox(bbox_min, bbox_max, u_left, u_right)
      bbox_intersects = bbox_intersects_plane(bbox_min, bbox_max, plane)
    end if
    if (.not. bbox_intersects) return

    u_mid = 0.5_rk * (u_left + u_right)
    f_mid = eval_curve_plane_distance(curve, p_normal, p_ref, u_mid)

    if (abs(f_left) < gtol .and. abs(f_mid) < gtol .and. abs(f_right) < gtol) then
      return
    end if

    if (abs(u_right - u_left) < u_tol_leaf) then
      if (abs(f_mid) < gtol) then
        call append_curve_plane_intersection(curve, u_mid, u_intersections, max_hits, num_hits, &
                                             1000.0_rk * tol, gtol)
      end if
      return
    end if

    found_candidate = .false.

    if (f_left * f_mid < 0.0_rk) then
      call refine_curve_plane_root(curve, p_normal, p_ref, u_left, u_mid, tol, gtol, max_iter, &
                                   u_root, converged)
      if (converged) then
        call append_curve_plane_intersection(curve, u_root, u_intersections, max_hits, num_hits, &
                                             1000.0_rk * tol, gtol)
        found_candidate = .true.
      end if
    end if

    if (f_mid * f_right < 0.0_rk) then
      call refine_curve_plane_root(curve, p_normal, p_ref, u_mid, u_right, tol, gtol, max_iter, &
                                   u_root, converged)
      if (converged) then
        call append_curve_plane_intersection(curve, u_root, u_intersections, max_hits, num_hits, &
                                             1000.0_rk * tol, gtol)
        found_candidate = .true.
      end if
    end if

    if (abs(f_mid) < gtol .and. abs(f_left) > gtol .and. abs(f_right) > gtol) then
      call append_curve_plane_intersection(curve, u_mid, u_intersections, max_hits, num_hits, &
                                           1000.0_rk * tol, gtol)
      found_candidate = .true.
    end if

    fd_left = eval_curve_plane_distance_deriv(curve, p_normal, u_left)
    fd_mid  = eval_curve_plane_distance_deriv(curve, p_normal, u_mid)
    fd_right = eval_curve_plane_distance_deriv(curve, p_normal, u_right)

    if (fd_left * fd_mid < 0.0_rk) then
      call refine_curve_plane_stationary(curve, p_normal, u_left, u_mid, tol, max_iter, &
                                         u_stat, converged)
      if (converged) then
        f_stat = eval_curve_plane_distance(curve, p_normal, p_ref, u_stat)
        if (abs(f_stat) < gtol) then
          call append_curve_plane_intersection(curve, u_stat, u_intersections, max_hits, num_hits, &
                                               1000.0_rk * tol, gtol)
          found_candidate = .true.
        end if
      end if
    end if

    if (fd_mid * fd_right < 0.0_rk) then
      call refine_curve_plane_stationary(curve, p_normal, u_mid, u_right, tol, max_iter, &
                                         u_stat, converged)
      if (converged) then
        f_stat = eval_curve_plane_distance(curve, p_normal, p_ref, u_stat)
        if (abs(f_stat) < gtol) then
          call append_curve_plane_intersection(curve, u_stat, u_intersections, max_hits, num_hits, &
                                               1000.0_rk * tol, gtol)
          found_candidate = .true.
        end if
      end if
    end if

    if (depth >= max_depth) return
    if (found_candidate) return

    call search_curve_plane_interval(curve, plane, p_normal, p_ref, u_left, u_mid, f_left, f_mid, &
                                     depth + 1, max_depth, u_tol_leaf, tol, gtol, max_iter, &
                                     bbox_check, u_intersections, max_hits, num_hits)
    call search_curve_plane_interval(curve, plane, p_normal, p_ref, u_mid, u_right, f_mid, f_right, &
                                     depth + 1, max_depth, u_tol_leaf, tol, gtol, max_iter, &
                                     bbox_check, u_intersections, max_hits, num_hits)

  end subroutine search_curve_plane_interval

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
    type(b_spline_curve),         intent(in)    :: curve            !< The B-spline curve to intersect
    type(b_spline_plane),         intent(in)    :: plane            !< The datum plane surface to intersect with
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
    logical               :: bbox_check
    logical               :: is_endpoint_crossing
    integer               :: alloc_stat
    integer               :: max_iter, num_subdiv, num_found, max_candidates, max_depth
    integer               :: i
    real(rk), allocatable :: u_samples(:), f_samples(:)
    real(rk), allocatable :: u_intersections(:)
    real(rk)              :: point(3), deriv(3)
    real(rk)              :: f_start, f_end, deriv_start(3), deriv_end(3)
    real(rk)              :: f_deriv_start, f_deriv_end
    real(rk)              :: tol, u_start, u_end, du, gtol, u_leaf_tol
    real(rk)              :: p_normal(3), p_ref(3)

    if (.not. plane%is_plane()) then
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

    num_subdiv = estimate_curve_plane_subdivisions(curve, num_subdiv, gtol)

    ! Get curve parameter bounds
    u_start = curve%knot_vector(1)
    u_end   = curve%knot_vector(size(curve%knot_vector))
    du      = (u_end - u_start) / real(num_subdiv, rk)
    max_candidates = max(16, 8 * num_subdiv + 2)
    max_depth = min(10, ceiling(log(real(max(2, num_subdiv), rk)) / log(2.0_rk)) + 2)
    u_leaf_tol = max(tol, du / 64.0_rk)

    ! Allocate arrays
    allocate(u_samples(num_subdiv + 1), stat=alloc_stat)
    allocate(f_samples(num_subdiv + 1), stat=alloc_stat)
    allocate(u_intersections(max_candidates), stat=alloc_stat)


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
          call append_curve_plane_intersection(curve, u_start, u_intersections, max_candidates, &
                                               num_found, 1000.0_rk * tol, gtol)
        end if
      end if
    end if

    ! ============================================================================
    ! Step 2: Find interior crossings and tangencies by recursive interval isolation
    ! ============================================================================
    do i = 1, num_subdiv
      call search_curve_plane_interval(curve, plane, p_normal, p_ref, u_samples(i), u_samples(i+1), &
                                       f_samples(i), f_samples(i+1), 0, max_depth, u_leaf_tol, &
                                       tol, gtol, max_iter, bbox_check, u_intersections, &
                                       max_candidates, num_found)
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
          call append_curve_plane_intersection(curve, u_end, u_intersections, max_candidates, &
                                               num_found, 1000.0_rk * tol, gtol)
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

  ! ============================================================================
  ! Curve-surface intersection
  ! ============================================================================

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


  ! ===================================================================================================
  ! ===================================================================================================
  !
  ! *********************************   Surface-plane intersection   **********************************
  !
  ! ===================================================================================================
  ! ===================================================================================================

  !####################################################################################################
  !>@brief Estimate adaptive surface-plane sampling counts from span and curvature.
  !!
  !! `num_sub_u` and `num_sub_v` are scaled with the physical span in each parameter
  !! direction and then refined further if the sampled surface curvature indicates
  !! that the default step would under-resolve bends. Boundary edge sampling for
  !! `intersect_curve_plane` is derived from the same estimate.
  !####################################################################################################
  subroutine estimate_surface_plane_subdivisions(surface, base_num_subdiv, geom_tol, &
                                                 num_sub_u, num_sub_v, edge_sub_u, edge_sub_v)
    use FLIES_aux_math, only: cross_norm
    implicit none
    type(b_spline_surface), intent(in)  :: surface
    integer,                intent(in)  :: base_num_subdiv
    real(rk),               intent(in)  :: geom_tol
    integer,                intent(out) :: num_sub_u
    integer,                intent(out) :: num_sub_v
    integer,                intent(out) :: edge_sub_u
    integer,                intent(out) :: edge_sub_v

    integer, parameter :: NUM_PROBE = 7
    integer, parameter :: MIN_SUBDIV = 8
    integer, parameter :: MAX_SURF_SUBDIV = 1024
    integer, parameter :: MAX_EDGE_SUBDIV = 4096

    integer  :: i, j, n_curv_u, n_curv_v
    real(rk) :: u, v, span_u, span_v, span_ref
    real(rk) :: base_step, shape_tol, step_curv_u, step_curv_v
    real(rk) :: max_kappa_u, max_kappa_v, line_length
    real(rk) :: pt_grid(3, NUM_PROBE, NUM_PROBE)
    real(rk) :: du_vec(3), dv_vec(3), duu_vec(3), duv_vec(3), dvv_vec(3)
    real(rk) :: speed_u, speed_v

    do j = 1, NUM_PROBE
      v = real(j - 1, rk) / real(NUM_PROBE - 1, rk)
      do i = 1, NUM_PROBE
        u = real(i - 1, rk) / real(NUM_PROBE - 1, rk)
        pt_grid(:, i, j) = surface%evaluate(u, v)
      end do
    end do

    span_u = 0.0_rk
    do j = 1, NUM_PROBE
      line_length = 0.0_rk
      do i = 1, NUM_PROBE - 1
        line_length = line_length + sqrt(sum((pt_grid(:, i+1, j) - pt_grid(:, i, j))**2))
      end do
      span_u = max(span_u, line_length)
    end do

    span_v = 0.0_rk
    do i = 1, NUM_PROBE
      line_length = 0.0_rk
      do j = 1, NUM_PROBE - 1
        line_length = line_length + sqrt(sum((pt_grid(:, i, j+1) - pt_grid(:, i, j))**2))
      end do
      span_v = max(span_v, line_length)
    end do

    span_ref = max(0.5_rk * (span_u + span_v), 100.0_rk * geom_tol, eps)
    num_sub_u = max(MIN_SUBDIV, ceiling(real(max(base_num_subdiv, MIN_SUBDIV), rk) * span_u / span_ref))
    num_sub_v = max(MIN_SUBDIV, ceiling(real(max(base_num_subdiv, MIN_SUBDIV), rk) * span_v / span_ref))

    max_kappa_u = 0.0_rk
    max_kappa_v = 0.0_rk
    do j = 1, NUM_PROBE
      v = real(j - 1, rk) / real(NUM_PROBE - 1, rk)
      do i = 1, NUM_PROBE
        u = real(i - 1, rk) / real(NUM_PROBE - 1, rk)
        call surface%evaluate_derivs(u, v, du_vec, dv_vec)
        call surface%evaluate_second_derivs(u, v, duu_vec, duv_vec, dvv_vec)

        speed_u = sqrt(sum(du_vec**2))
        speed_v = sqrt(sum(dv_vec**2))
        if (speed_u > eps) max_kappa_u = max(max_kappa_u, cross_norm(du_vec, duu_vec) / speed_u**3)
        if (speed_v > eps) max_kappa_v = max(max_kappa_v, cross_norm(dv_vec, dvv_vec) / speed_v**3)
      end do
    end do

    base_step = span_ref / real(max(base_num_subdiv, MIN_SUBDIV), rk)
    shape_tol = max(0.25_rk * base_step, 50.0_rk * geom_tol)

    if (max_kappa_u > eps .and. span_u > eps) then
      step_curv_u = sqrt(8.0_rk * shape_tol / max_kappa_u)
      if (step_curv_u > eps) then
        n_curv_u = ceiling(span_u / step_curv_u)
        num_sub_u = max(num_sub_u, n_curv_u)
      end if
    end if

    if (max_kappa_v > eps .and. span_v > eps) then
      step_curv_v = sqrt(8.0_rk * shape_tol / max_kappa_v)
      if (step_curv_v > eps) then
        n_curv_v = ceiling(span_v / step_curv_v)
        num_sub_v = max(num_sub_v, n_curv_v)
      end if
    end if

    num_sub_u = min(MAX_SURF_SUBDIV, num_sub_u)
    num_sub_v = min(MAX_SURF_SUBDIV, num_sub_v)
    edge_sub_u = min(MAX_EDGE_SUBDIV, max(100, 2 * num_sub_u))
    edge_sub_v = min(MAX_EDGE_SUBDIV, max(100, 2 * num_sub_v))

  end subroutine estimate_surface_plane_subdivisions

  !####################################################################################################
  !>@brief Build a nonuniform parameter grid adapted to local surface span and curvature.
  !!
  !! The grid density is increased where the physical parameter-line speed is large and where
  !! the directional curvature is high. This is especially important for surface-plane tracing,
  !! where a globally uniform v-grid can miss narrow bends concentrated near one boundary.
  !####################################################################################################
  subroutine build_surface_plane_parameter_grid(surface, direction, num_subdiv, param_grid)
    use FLIES_aux_math, only: cross_norm
    implicit none
    type(b_spline_surface), intent(in)  :: surface
    character(len=*),       intent(in)  :: direction
    integer,                intent(in)  :: num_subdiv
    real(rk), allocatable,  intent(out) :: param_grid(:)

    integer, parameter :: NUM_PROFILE = 33
    integer, parameter :: NUM_CROSS   = 9

    character :: dir
    integer   :: i, j, k
    real(rk)  :: p, q, alpha, total_weight, target_weight, t
    real(rk)  :: deriv_1(3), deriv_2(3), deriv_11(3), deriv_12(3), deriv_22(3)
    real(rk)  :: speed_dir, curv_dir, span_est
    real(rk)  :: speed_prof(NUM_PROFILE), curv_prof(NUM_PROFILE), weight_prof(NUM_PROFILE)
    real(rk)  :: cum_weight(NUM_PROFILE), q_samples(NUM_CROSS)

    dir = direction(1:1)
    allocate(param_grid(0:num_subdiv))

    do j = 1, NUM_CROSS
      q_samples(j) = real(j - 1, rk) / real(NUM_CROSS - 1, rk)
    end do

    do i = 1, NUM_PROFILE
      p = real(i - 1, rk) / real(NUM_PROFILE - 1, rk)
      speed_prof(i) = 0.0_rk
      curv_prof(i)  = 0.0_rk

      do j = 1, NUM_CROSS
        q = q_samples(j)
        select case (dir)
          case ('u', 'U')
            call surface%evaluate_derivs(p, q, deriv_1, deriv_2)
            call surface%evaluate_second_derivs(p, q, deriv_11, deriv_12, deriv_22)
            speed_dir = sqrt(sum(deriv_1**2))
            if (speed_dir > eps) then
              curv_dir = cross_norm(deriv_1, deriv_11) / speed_dir**3
            else
              curv_dir = 0.0_rk
            end if
          case default
            call surface%evaluate_derivs(q, p, deriv_1, deriv_2)
            call surface%evaluate_second_derivs(q, p, deriv_11, deriv_12, deriv_22)
            speed_dir = sqrt(sum(deriv_2**2))
            if (speed_dir > eps) then
              curv_dir = cross_norm(deriv_2, deriv_22) / speed_dir**3
            else
              curv_dir = 0.0_rk
            end if
        end select

        speed_prof(i) = max(speed_prof(i), speed_dir)
        curv_prof(i)  = max(curv_prof(i),  curv_dir)
      end do
    end do

    span_est = 0.0_rk
    do i = 1, NUM_PROFILE - 1
      span_est = span_est + 0.5_rk * (speed_prof(i) + speed_prof(i+1)) / real(NUM_PROFILE - 1, rk)
    end do
    span_est = max(span_est, eps)

    do i = 1, NUM_PROFILE
      weight_prof(i) = max(speed_prof(i), eps) * (1.0_rk + sqrt(max(0.0_rk, curv_prof(i) * span_est)))
    end do

    cum_weight(1) = 0.0_rk
    do i = 2, NUM_PROFILE
      cum_weight(i) = cum_weight(i-1) + 0.5_rk * (weight_prof(i-1) + weight_prof(i)) / real(NUM_PROFILE - 1, rk)
    end do
    total_weight = cum_weight(NUM_PROFILE)

    param_grid(0) = 0.0_rk
    param_grid(num_subdiv) = 1.0_rk
    if (total_weight <= eps) then
      do k = 1, num_subdiv - 1
        param_grid(k) = real(k, rk) / real(num_subdiv, rk)
      end do
      return
    end if

    do k = 1, num_subdiv - 1
      target_weight = total_weight * real(k, rk) / real(num_subdiv, rk)
      do i = 1, NUM_PROFILE - 1
        if (cum_weight(i+1) >= target_weight) exit
      end do

      if (cum_weight(i+1) - cum_weight(i) > eps) then
        alpha = (target_weight - cum_weight(i)) / (cum_weight(i+1) - cum_weight(i))
      else
        alpha = 0.0_rk
      end if
      t = (real(i - 1, rk) + alpha) / real(NUM_PROFILE - 1, rk)
      param_grid(k) = max(param_grid(k-1) + eps, min(1.0_rk - eps, t))
    end do

  end subroutine build_surface_plane_parameter_grid

  !####################################################################################################
  !>@brief Refine a surface-plane seed by the minimum-norm Newton step.
  !####################################################################################################
  subroutine refine_surface_plane_seed(surface, p_normal, p_ref, u_curr, v_curr, &
                                       tol, gtol, max_iter, converged)
    implicit none
    type(b_spline_surface), intent(in)    :: surface      !< input surface to refine
    real(rk),               intent(in)    :: p_normal(3)  !< normal vector of the plane
    real(rk),               intent(in)    :: p_ref(3)     !< reference point on the plane
    real(rk),               intent(inout) :: u_curr       !< current u parameter (will be updated)
    real(rk),               intent(inout) :: v_curr       !< current v parameter (will be updated)
    real(rk),               intent(in)    :: tol          !< tolerance for Newton convergence
    real(rk),               intent(in)    :: gtol         !< geometric tolerance for "on plane" check
    integer,                intent(in)    :: max_iter     !< maximum number of Newton iterations
    logical,                intent(out)   :: converged    !< true if convergence achieved

    integer, parameter :: MAX_BACKTRACK = 3

    integer  :: iter, bt
    real(rk) :: f, f_du, f_dv, denom, delta_u, delta_v, f_prev, step
    real(rk) :: pt(3), du_vec(3), dv_vec(3)

    converged = .false.
    pt = surface%evaluate(u_curr, v_curr)
    f  = dot_product(p_normal, pt - p_ref)

    do iter = 1, max_iter
      if (abs(f) < gtol) then
        converged = .true.
        return
      end if

      call surface%evaluate_derivs(u_curr, v_curr, du_vec, dv_vec)
      f_du  = dot_product(p_normal, du_vec)
      f_dv  = dot_product(p_normal, dv_vec)
      denom = f_du**2 + f_dv**2
      if (denom < eps**2) return

      delta_u = -f * f_du / denom
      delta_v = -f * f_dv / denom

      f_prev = abs(f)
      step   = 1.0_rk
      do bt = 0, MAX_BACKTRACK
        u_curr = max(0.0_rk, min(1.0_rk, u_curr + step * delta_u))
        v_curr = max(0.0_rk, min(1.0_rk, v_curr + step * delta_v))
        pt = surface%evaluate(u_curr, v_curr)
        f  = dot_product(p_normal, pt - p_ref)
        if (abs(f) <= f_prev .or. bt == MAX_BACKTRACK) exit
        u_curr = u_curr - step * delta_u
        v_curr = v_curr - step * delta_v
        step = 0.5_rk * step
      end do

      if (delta_u*delta_u + delta_v*delta_v < tol*tol) then
        converged = (abs(f) < gtol)
        return
      end if
    end do

  end subroutine refine_surface_plane_seed


  !####################################################################################################
  !>@brief Insert or reuse a marching node for surface-plane intersection.
  !####################################################################################################
  subroutine append_surface_plane_node(surface, p_normal, p_ref, u_seed, v_seed, &
                                       tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                       u_buf, v_buf, pt_buf, max_results, num_found, node_idx)
    implicit none
    type(b_spline_surface), intent(in)    :: surface                 !< input surface to intersect
    real(rk),               intent(in)    :: p_normal(3)             !< normal vector of the plane
    real(rk),               intent(in)    :: p_ref(3)                !< reference point on the plane
    real(rk),               intent(in)    :: u_seed                  !< initial u parameter for seed
    real(rk),               intent(in)    :: v_seed                  !< initial v parameter for seed
    real(rk),               intent(in)    :: tol                     !< tolerance for Newton convergence
    real(rk),               intent(in)    :: gtol                    !< geometric tolerance for "on plane" check
    integer,                intent(in)    :: max_iter                !< maximum number of iterations for Newton method
    real(rk),               intent(in)    :: dup_tol_u               !< duplicate tolerance in u direction
    real(rk),               intent(in)    :: dup_tol_v               !< duplicate tolerance in v direction
    integer,                intent(in)    :: max_results             !< maximum number of results
    integer,                intent(inout) :: num_found               !< number of nodes found
    real(rk),               intent(inout) :: u_buf(max_results)      !< buffer for u parameters
    real(rk),               intent(inout) :: v_buf(max_results)      !< buffer for v parameters
    real(rk),               intent(inout) :: pt_buf(3, max_results)  !< buffer for points
    integer,                intent(out)   :: node_idx                !< index of the node

    logical  :: converged
    integer  :: k
    real(rk) :: u_new, v_new, scaled_dist

    u_new = max(0.0_rk, min(1.0_rk, u_seed))
    v_new = max(0.0_rk, min(1.0_rk, v_seed))
    call refine_surface_plane_seed(surface, p_normal, p_ref, u_new, v_new, tol, gtol, max_iter, converged)
    if (.not. converged) then
      node_idx = 0
      return
    end if

    do k = 1, num_found
      scaled_dist = sqrt((u_new - u_buf(k))**2 / dup_tol_u**2 + &
                         (v_new - v_buf(k))**2 / dup_tol_v**2)
      if (scaled_dist < 0.5_rk) then
        node_idx = k
        return
      end if
    end do

    if (num_found >= max_results) then
      node_idx = 0
      return
    end if

    num_found = num_found + 1
    u_buf(num_found)     = u_new
    v_buf(num_found)     = v_new
    pt_buf(:, num_found) = surface%evaluate(u_new, v_new)
    node_idx = num_found

  end subroutine append_surface_plane_node


  !####################################################################################################
  !>@brief Extract marching segments from one surface-plane cell.
  !!
  !! The routine applies a local marching-squares step on one parameter-space cell.
  !! The signed plane-distance values at the four cell corners are inspected for
  !! zeros or sign changes. For every active edge, a linear interpolation seed is
  !! placed on that edge, refined onto the true surface-plane intersection, and
  !! inserted into the global node list. The resulting nodes are then connected
  !! into one segment (`n_edge = 2`) or, for the ambiguous saddle case
  !! (`n_edge = 4`), into two segments using the sign at the cell centre as a
  !! decider.
  !!
  !! Corner layout in the parameter cell:
  !!
  !! ```text
  !!   (u_left, v_top)      (u_right, v_top)
  !!        f01 ------------------- f11
  !!         |                       |
  !!         |         cell          |
  !!         |                       |
  !!        f00 ------------------- f10
  !! (u_left, v_bottom)   (u_right, v_bottom)
  !! ```
  !####################################################################################################
  subroutine process_surface_plane_cell(surface, p_normal, p_ref, u_left, u_right, v_bottom, v_top, &
                                        f00, f10, f01, f11, tol, gtol, max_iter, dup_tol_u, &
                                        dup_tol_v, u_buf, v_buf, pt_buf, max_results, num_found, &
                                        seg_start, seg_end, max_segments, num_segments)
    implicit none
    type(b_spline_surface), intent(in)    :: surface                 !< input surface
    real(rk),               intent(in)    :: p_normal(3)             !< normal vector of the plane
    real(rk),               intent(in)    :: p_ref(3)                !< reference point on the plane
    real(rk),               intent(in)    :: u_left                  !< left boundary in u direction
    real(rk),               intent(in)    :: u_right                 !< right boundary in u direction
    real(rk),               intent(in)    :: v_bottom                !< bottom boundary in v direction
    real(rk),               intent(in)    :: v_top                   !< top boundary in v direction
    real(rk),               intent(in)    :: f00                     !< function value at (u_left, v_bottom)
    real(rk),               intent(in)    :: f10                     !< function value at (u_right, v_bottom)
    real(rk),               intent(in)    :: f01                     !< function value at (u_left, v_top)
    real(rk),               intent(in)    :: f11                     !< function value at (u_right, v_top)
    real(rk),               intent(in)    :: tol                     !< tolerance for Newton convergence
    real(rk),               intent(in)    :: gtol                    !< geometric tolerance for "on plane" check
    real(rk),               intent(in)    :: dup_tol_u               !< duplicate tolerance in u direction
    real(rk),               intent(in)    :: dup_tol_v               !< duplicate tolerance in v direction
    integer,                intent(in)    :: max_iter                !< maximum number of iterations for Newton method
    integer,                intent(in)    :: max_results             !< maximum number of results
    integer,                intent(in)    :: max_segments            !< maximum number of segments
    integer,                intent(inout) :: num_found               !< number of nodes found
    integer,                intent(inout) :: num_segments            !< number of segments found
    real(rk),               intent(inout) :: u_buf(max_results)      !< buffer for u coordinates of nodes
    real(rk),               intent(inout) :: v_buf(max_results)      !< buffer for v coordinates of nodes
    real(rk),               intent(inout) :: pt_buf(3, max_results)  !< buffer for coordinates of nodes
    integer,                intent(inout) :: seg_start(max_segments) !< start indices of segments
    integer,                intent(inout) :: seg_end(max_segments)   !< end indices of segments

    ! local variables
    logical  :: is_dup
    integer  :: edge_node(4), k, n_edge, num_local
    real(rk) :: alpha, f_center, u_c, u_tmp, v_c, v_tmp
    real(rk) :: edge_u(4), edge_v(4)

    if (num_found >= max_results .or. num_segments >= max_segments) return

    ! Inspect the four cell edges in marching-squares fashion.
    ! For every edge whose endpoint values bracket zero (or already lie on the
    ! plane within `gtol`), compute a linear interpolation seed on that edge.
    n_edge = 0

    if (abs(f00) < gtol .or. abs(f10) < gtol .or. f00 * f10 < 0.0_rk) then
      if (abs(f00 - f10) > eps) then
        alpha = f00 / (f00 - f10)
      else
        alpha = 0.5_rk
      end if
      alpha = max(0.0_rk, min(1.0_rk, alpha))
      n_edge = n_edge + 1
      edge_u(n_edge) = u_left + alpha * (u_right - u_left)
      edge_v(n_edge) = v_bottom
    end if
    if (abs(f10) < gtol .or. abs(f11) < gtol .or. f10 * f11 < 0.0_rk) then
      if (abs(f10 - f11) > eps) then
        alpha = f10 / (f10 - f11)
      else
        alpha = 0.5_rk
      end if
      alpha = max(0.0_rk, min(1.0_rk, alpha))
      n_edge = n_edge + 1
      edge_u(n_edge) = u_right
      edge_v(n_edge) = v_bottom + alpha * (v_top - v_bottom)
    end if
    if (abs(f01) < gtol .or. abs(f11) < gtol .or. f01 * f11 < 0.0_rk) then
      if (abs(f01 - f11) > eps) then
        alpha = f01 / (f01 - f11)
      else
        alpha = 0.5_rk
      end if
      alpha = max(0.0_rk, min(1.0_rk, alpha))
      n_edge = n_edge + 1
      edge_u(n_edge) = u_left + alpha * (u_right - u_left)
      edge_v(n_edge) = v_top
    end if
    if (abs(f00) < gtol .or. abs(f01) < gtol .or. f00 * f01 < 0.0_rk) then
      if (abs(f00 - f01) > eps) then
        alpha = f00 / (f00 - f01)
      else
        alpha = 0.5_rk
      end if
      alpha = max(0.0_rk, min(1.0_rk, alpha))
      n_edge = n_edge + 1
      edge_u(n_edge) = u_left
      edge_v(n_edge) = v_bottom + alpha * (v_top - v_bottom)
    end if

    ! Different edge tests can generate the same corner seed more than once
    ! when a corner itself lies on the plane. Collapse such duplicates before
    ! refining them into marching nodes.
    num_local = n_edge
    n_edge = 0
    do k = 1, num_local
      u_tmp = edge_u(k)
      v_tmp = edge_v(k)
      is_dup = .false.
      if (n_edge > 0) then
        if (any((abs(edge_u(1:n_edge) - u_tmp) < 1.0e-12_rk) .and. &
                (abs(edge_v(1:n_edge) - v_tmp) < 1.0e-12_rk))) is_dup = .true.
      end if
      if (.not. is_dup) then
        n_edge = n_edge + 1
        edge_u(n_edge) = u_tmp
        edge_v(n_edge) = v_tmp
      end if
    end do

    ! Valid regular cells produce either two edge hits (one segment crossing the
    ! cell) or four edge hits (ambiguous saddle case with two possible pairings).
    ! Any other count is ignored here.
    if (n_edge /= 2 .and. n_edge /= 4) return

    ! Refine all edge seeds onto the actual surface-plane intersection and map
    ! them into the global node buffers. Existing nearby nodes are reused.
    edge_node = 0
    do k = 1, n_edge
      call append_surface_plane_node(surface, p_normal, p_ref, edge_u(k), edge_v(k), &
                                     tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                     u_buf, v_buf, pt_buf, max_results, num_found, edge_node(k))
    end do

    if (n_edge == 2) then
      ! Unambiguous case: connect the two refined edge nodes.
      if (edge_node(1) > 0 .and. edge_node(2) > 0 .and. edge_node(1) /= edge_node(2)) then
        if (num_segments < max_segments) then
          num_segments = num_segments + 1
          seg_start(num_segments) = edge_node(1)
          seg_end  (num_segments) = edge_node(2)
        end if
      end if
    else
      ! Ambiguous saddle case (four edge hits): use the sign at the cell centre
      ! to choose which opposite edge pairs belong to the same branch, i.e. the
      ! standard asymptotic-decider idea for marching squares.
      u_c = 0.5_rk * (u_left + u_right)
      v_c = 0.5_rk * (v_bottom + v_top)
      f_center = dot_product(p_normal, surface%evaluate(u_c, v_c) - p_ref)

      if (f_center * f00 >= 0.0_rk) then
        ! Connect bottom-right and top-left edge pairs.
        if (edge_node(1) > 0 .and. edge_node(2) > 0 .and. edge_node(1) /= edge_node(2)) then
          if (num_segments < max_segments) then
            num_segments = num_segments + 1
            seg_start(num_segments) = edge_node(1)
            seg_end  (num_segments) = edge_node(2)
          end if
        end if
        if (edge_node(3) > 0 .and. edge_node(4) > 0 .and. edge_node(3) /= edge_node(4)) then
          if (num_segments < max_segments) then
            num_segments = num_segments + 1
            seg_start(num_segments) = edge_node(3)
            seg_end  (num_segments) = edge_node(4)
          end if
        end if
      else
        ! Connect bottom-left and right-top edge pairs.
        if (edge_node(1) > 0 .and. edge_node(4) > 0 .and. edge_node(1) /= edge_node(4)) then
          if (num_segments < max_segments) then
            num_segments = num_segments + 1
            seg_start(num_segments) = edge_node(1)
            seg_end  (num_segments) = edge_node(4)
          end if
        end if
        if (edge_node(2) > 0 .and. edge_node(3) > 0 .and. edge_node(2) /= edge_node(3)) then
          if (num_segments < max_segments) then
            num_segments = num_segments + 1
            seg_start(num_segments) = edge_node(2)
            seg_end  (num_segments) = edge_node(3)
          end if
        end if
      end if
    end if

  end subroutine process_surface_plane_cell

  !####################################################################################################
  !>@brief Connect a boundary node to the current marching graph if a nearby endpoint exists.
  !####################################################################################################
  subroutine connect_surface_plane_boundary_node(new_node, num_nodes, u_buf, v_buf, dup_tol_u, dup_tol_v, &
                                                 seg_start, seg_end, max_segments, num_segments)
    implicit none
    integer,  intent(in)    :: new_node                  !< Index of the newly added boundary node
    integer,  intent(in)    :: num_nodes                 !< Current number of available nodes
    integer,  intent(in)    :: max_segments              !< Capacity of the segment buffers
    real(rk), intent(in)    :: u_buf(:)                  !< Stored node u coordinates
    real(rk), intent(in)    :: v_buf(:)                  !< Stored node v coordinates
    real(rk), intent(in)    :: dup_tol_u                 !< Characteristic distance scale in u direction
    real(rk), intent(in)    :: dup_tol_v                 !< Characteristic distance scale in v direction
    integer,  intent(inout) :: num_segments              !< Current number of stored segments
    integer,  intent(inout) :: seg_start(max_segments)   !< Start-node indices of the segment list
    integer,  intent(inout) :: seg_end(max_segments)     !< End-node indices of the segment list

    integer  :: candidate, degree(num_nodes), i, pass
    real(rk) :: best_dist, scaled_dist
    integer  :: best_node

    if (new_node <= 0 .or. new_node > num_nodes) return
    if (num_segments >= max_segments) return

    degree = 0
    do i = 1, num_segments
      if (seg_start(i) > 0 .and. seg_start(i) <= num_nodes) degree(seg_start(i)) = min(2, degree(seg_start(i)) + 1)
      if (seg_end(i) > 0 .and. seg_end(i) <= num_nodes) degree(seg_end(i)) = min(2, degree(seg_end(i)) + 1)
    end do

    do pass = 1, 2
      best_dist = huge(1.0_rk)
      best_node = 0
      do candidate = 1, num_nodes
        if (candidate == new_node) cycle
        if (pass == 1 .and. degree(candidate) /= 1) cycle
        if (pass == 2 .and. degree(candidate) /= 0) cycle

        if (num_segments > 0) then
          if (any((seg_start(1:num_segments) == candidate .and. seg_end(1:num_segments) == new_node) .or. &
                  (seg_start(1:num_segments) == new_node .and. seg_end(1:num_segments) == candidate))) cycle
        end if

        scaled_dist = sqrt((u_buf(new_node) - u_buf(candidate))**2 / dup_tol_u**2 + &
                           (v_buf(new_node) - v_buf(candidate))**2 / dup_tol_v**2)
        if (scaled_dist < best_dist) then
          best_dist = scaled_dist
          best_node = candidate
        end if
      end do

      if (best_node > 0 .and. best_dist < 3.0_rk) then
        num_segments = num_segments + 1
        seg_start(num_segments) = best_node
        seg_end  (num_segments) = new_node
        return
      end if
    end do

  end subroutine connect_surface_plane_boundary_node

  !####################################################################################################
  !>@brief Order surface-plane marching nodes by segment connectivity.
  !!
  !! The longest connected component is returned, which matches the single-curve output
  !! convention of this routine more closely than nearest-neighbour sorting.
  !####################################################################################################
  subroutine order_surface_plane_nodes_by_segments(num_nodes, num_segments, seg_start, seg_end, &
                                                   order_idx, num_ordered)
    implicit none
    integer, intent(in)  :: num_nodes     !< number of nodes
    integer, intent(in)  :: num_segments  !< number of segments
    integer, intent(in)  :: seg_start(:)  !< start indices of segments
    integer, intent(in)  :: seg_end(:)    !< end indices of segments
    integer, intent(out) :: order_idx(:)  !< ordered indices of nodes
    integer, intent(out) :: num_ordered   !< number of ordered nodes

    integer :: degree(num_nodes), adj(2, num_nodes)
    logical :: comp_marked(num_nodes)
    logical :: queued(num_nodes)
    integer :: queue(num_nodes), comp_nodes(num_nodes), temp_order(num_nodes), best_order(num_nodes)
    integer :: i, a, b, head, tail, n_comp, start_node, curr, prev, next_node, n_temp, best_n, k

    degree = 0
    adj    = 0
    comp_marked = .false.
    best_n = 0

    do i = 1, num_segments
      a = seg_start(i)
      b = seg_end(i)
      if (a <= 0 .or. b <= 0 .or. a > num_nodes .or. b > num_nodes .or. a == b) cycle
      if (all(adj(:, a) /= b) .and. degree(a) < 2) then
        degree(a) = degree(a) + 1
        adj(degree(a), a) = b
      end if
      if (all(adj(:, b) /= a) .and. degree(b) < 2) then
        degree(b) = degree(b) + 1
        adj(degree(b), b) = a
      end if
    end do

    do i = 1, num_nodes
      if (comp_marked(i)) cycle
      queued = .false.
      head = 1
      tail = 1
      queue(1) = i
      queued(i) = .true.
      comp_marked(i) = .true.
      n_comp = 0

      do while (head <= tail)
        curr = queue(head)
        head = head + 1
        n_comp = n_comp + 1
        comp_nodes(n_comp) = curr
        do k = 1, degree(curr)
          next_node = adj(k, curr)
          if (next_node <= 0) cycle
          if (.not. queued(next_node)) then
            tail = tail + 1
            queue(tail) = next_node
            queued(next_node) = .true.
            comp_marked(next_node) = .true.
          end if
        end do
      end do

      start_node = comp_nodes(1)
      do k = 1, n_comp
        if (degree(comp_nodes(k)) == 1) then
          start_node = comp_nodes(k)
          exit
        end if
      end do

      n_temp = 0
      curr = start_node
      prev = 0
      do
        n_temp = n_temp + 1
        temp_order(n_temp) = curr
        next_node = 0
        do k = 1, degree(curr)
          if (adj(k, curr) /= prev .and. adj(k, curr) > 0) then
            next_node = adj(k, curr)
            exit
          end if
        end do
        if (next_node == 0) exit
        if (next_node == start_node) exit
        prev = curr
        curr = next_node
        if (n_temp >= num_nodes) exit
      end do

      if (n_temp > best_n) then
        best_n = n_temp
        best_order(1:best_n) = temp_order(1:best_n)
      end if
    end do

    num_ordered = best_n
    if (best_n > 0) order_idx(1:best_n) = best_order(1:best_n)

  end subroutine order_surface_plane_nodes_by_segments

  !####################################################################################################
  !>@brief Decide whether a traced surface-plane segment needs midpoint refinement before fitting.
  !!
  !! SISL/OCC typically do not fit a single cubic directly through a sparse marching polyline.
  !! They keep marching with step control until the traced polyline resolves the local geometry
  !! sufficiently.  This helper emulates that idea by checking a candidate midpoint on the true
  !! intersection and requesting refinement if either
  !! - the midpoint deviates too much from the segment chord (curvature / deflection test), or
  !! - the segment spans too large a parameter jump compared with the local marching-cell size.
  !####################################################################################################
  subroutine check_surface_plane_segment_refinement(surface, p_normal, p_ref, p_left, p_right, &
                                                    u_left, v_left, u_right, v_right, tol, gtol, &
                                                    max_iter, dup_tol_u, dup_tol_v, needs_refine, &
                                                    midpoint_converged, u_mid, v_mid, p_mid)
    implicit none
    type(b_spline_surface), intent(in)  :: surface
    real(rk),               intent(in)  :: p_normal(3)
    real(rk),               intent(in)  :: p_ref(3)
    real(rk),               intent(in)  :: p_left(3)
    real(rk),               intent(in)  :: p_right(3)
    real(rk),               intent(in)  :: u_left
    real(rk),               intent(in)  :: v_left
    real(rk),               intent(in)  :: u_right
    real(rk),               intent(in)  :: v_right
    real(rk),               intent(in)  :: tol
    real(rk),               intent(in)  :: gtol
    integer,                intent(in)  :: max_iter
    real(rk),               intent(in)  :: dup_tol_u
    real(rk),               intent(in)  :: dup_tol_v
    logical,                intent(out) :: needs_refine
    logical,                intent(out) :: midpoint_converged
    real(rk),               intent(out) :: u_mid
    real(rk),               intent(out) :: v_mid
    real(rk),               intent(out) :: p_mid(3)

    real(rk), parameter :: PARAM_REFINE_FACTOR = 0.75_rk
    real(rk), parameter :: DEFLECTION_FACTOR   = 0.02_rk

    real(rk) :: seg_len, sagitta, chord_mid(3)

    needs_refine = .false.
    midpoint_converged = .false.
    p_mid = 0.0_rk

    u_mid = 0.5_rk * (u_left + u_right)
    v_mid = 0.5_rk * (v_left + v_right)
    call refine_surface_plane_seed(surface, p_normal, p_ref, u_mid, v_mid, tol, gtol, max_iter, midpoint_converged)
    if (.not. midpoint_converged) return

    p_mid = surface%evaluate(u_mid, v_mid)
    chord_mid = 0.5_rk * (p_left + p_right)
    seg_len = sqrt(sum((p_right - p_left)**2))
    sagitta = sqrt(sum((p_mid - chord_mid)**2))

    needs_refine = sagitta > max(10.0_rk * gtol, DEFLECTION_FACTOR * seg_len)
    if (.not. needs_refine) then
      needs_refine = abs(u_right - u_left) > max(4.0_rk * tol, PARAM_REFINE_FACTOR * dup_tol_u) .or. &
                     abs(v_right - v_left) > max(4.0_rk * tol, PARAM_REFINE_FACTOR * dup_tol_v)
    end if

  end subroutine check_surface_plane_segment_refinement

  !####################################################################################################
  !>@brief Densify the ordered surface-plane trace before the final curve fit.
  !!
  !! The marching stages provide a correct topological ordering, but on very slender surfaces the
  !! last few segments can still be too coarse for a direct cubic interpolation.  This routine adds
  !! Newton-refined midpoints on the true intersection until the traced polyline satisfies a simple
  !! deflection / step-size criterion, which is closer to the step-control strategy used by SISL and
  !! OCC before they build an approximating curve representation.
  !####################################################################################################
  subroutine densify_surface_plane_fit_points(surface, p_normal, p_ref, tol, gtol, max_iter, &
                                              dup_tol_u, dup_tol_v, pts_in, u_in, v_in, num_in, &
                                              pts_out, u_out, v_out, num_out)
    implicit none
    type(b_spline_surface), intent(in)  :: surface           !< input surface to intersect
    real(rk),               intent(in)  :: p_normal(3)       !< normal vector of the plane
    real(rk),               intent(in)  :: p_ref(3)          !< reference point on the plane
    real(rk),               intent(in)  :: tol               !< tolerance for Newton convergence
    real(rk),               intent(in)  :: gtol              !< geometric tolerance for "on plane" check
    integer,                intent(in)  :: max_iter          !< maximum number of iterations for Newton method
    real(rk),               intent(in)  :: dup_tol_u         !< duplicate tolerance in u direction
    real(rk),               intent(in)  :: dup_tol_v         !< duplicate tolerance in v direction
    integer,                intent(in)  :: num_in            !< number of input points
    real(rk),               intent(in)  :: pts_in(3, num_in) !< input points on the surface-plane intersection
    real(rk),               intent(in)  :: u_in(num_in)      !< input u parameters corresponding to pts_in
    real(rk),               intent(in)  :: v_in(num_in)      !< input v parameters corresponding to pts_in
    real(rk), allocatable,  intent(out) :: pts_out(:,:)      !< output points after densification
    real(rk), allocatable,  intent(out) :: u_out(:)          !< output u parameters after densification
    real(rk), allocatable,  intent(out) :: v_out(:)          !< output v parameters after densification
    integer,                intent(out) :: num_out           !< number of output points after densification

    integer, parameter :: MAX_REFINE_PASSES = 4

    logical  :: needs_refine, midpoint_converged
    integer  :: pass, i, j, n_curr, n_next
    real(rk) :: u_mid, v_mid, p_mid(3)
    real(rk), allocatable :: pts_curr(:,:), pts_next(:,:)
    real(rk), allocatable :: u_curr(:), v_curr(:), u_next(:), v_next(:)

    allocate(pts_curr(3, num_in))
    allocate(u_curr(num_in))
    allocate(v_curr(num_in))
    pts_curr = pts_in
    u_curr   = u_in
    v_curr   = v_in
    n_curr   = num_in

    do pass = 1, MAX_REFINE_PASSES
      n_next = 1
      do i = 1, n_curr - 1
        call check_surface_plane_segment_refinement(surface, p_normal, p_ref, pts_curr(:, i), pts_curr(:, i+1), &
                                                    u_curr(i), v_curr(i), u_curr(i+1), v_curr(i+1), tol, gtol, &
                                                    max_iter, dup_tol_u, dup_tol_v, needs_refine, midpoint_converged, &
                                                    u_mid, v_mid, p_mid)
        n_next = n_next + 1
        if (needs_refine .and. midpoint_converged) n_next = n_next + 1
      end do

      if (n_next == n_curr) exit

      allocate(pts_next(3, n_next))
      allocate(u_next(n_next))
      allocate(v_next(n_next))

      j = 1
      pts_next(:, j) = pts_curr(:, 1)
      u_next(j)      = u_curr(1)
      v_next(j)      = v_curr(1)

      do i = 1, n_curr - 1
        call check_surface_plane_segment_refinement(surface, p_normal, p_ref, pts_curr(:, i), pts_curr(:, i+1), &
                                                    u_curr(i), v_curr(i), u_curr(i+1), v_curr(i+1), tol, gtol, &
                                                    max_iter, dup_tol_u, dup_tol_v, needs_refine, midpoint_converged, &
                                                    u_mid, v_mid, p_mid)
        if (needs_refine .and. midpoint_converged) then
          j = j + 1
          pts_next(:, j) = p_mid
          u_next(j)      = u_mid
          v_next(j)      = v_mid
        end if
        j = j + 1
        pts_next(:, j) = pts_curr(:, i+1)
        u_next(j)      = u_curr(i+1)
        v_next(j)      = v_curr(i+1)
      end do

      call move_alloc(pts_next, pts_curr)
      call move_alloc(u_next,   u_curr)
      call move_alloc(v_next,   v_curr)
      n_curr = n_next
    end do

    num_out = n_curr
    call move_alloc(pts_curr, pts_out)
    call move_alloc(u_curr,   u_out)
    call move_alloc(v_curr,   v_out)

  end subroutine densify_surface_plane_fit_points



  !####################################################################################################
  !>@brief Find the intersection curve(s) between a B-spline surface and a datum plane.
  !!
  !! Follows the SISL s1850/s1770 two-phase strategy and the OCC IntPatch framework:
  !!
  !!  Phase 1 – Coarse adaptive parameter-grid scan (SISL "marching init" step):
  !!    Sample f(u,v) = n·(S(u,v)−p₀) on an anisotropic parameter grid.
  !!    For every active cell whose four corners contain a sign change (or a zero),
  !!    compute analytical edge offsets by linear interpolation of the signed plane
  !!    distances on the cell edges.  Cost: O(N²) surface evaluations.
  !!
  !!  Phase 2 – Marching-cells connectivity + Newton refinement (SISL/OCC style):
  !!    Each cell contributes one or two segments between edge seeds.  The seeds are
  !!    refined with the minimum-norm Newton step for the single residual f(u,v):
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
  !!    Connectivity-based ordering of the marching segments + cubic B-spline fit
  !!    with chord-length parameterisation.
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
    type(b_spline_surface),    intent(in)            :: surface          !< The B-spline surface to intersect
    type(b_spline_plane),      intent(in)            :: plane            !< The datum plane to intersect with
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
    integer, parameter :: MAX_SEGMENTS = 8192

    ! locals
    real(rk) :: tol, gtol, dup_tol_u, dup_tol_v
    integer  :: max_iter, num_sub, edge_sub_u, edge_sub_v
    integer  :: nu, nv, i, j, k, num_found, alloc_stat, num_segments, num_ordered, num_fit
    integer  :: new_node
    real(rk) :: f00, f10, f01, f11, f0m, f1m, fm0, fm1, fc
    real(rk) :: f_du_mid, f_dv_mid, grad_span, max_corner_abs
    real(rk) :: u_i, u_left, u_mid, u_right, v_j, v_bottom, v_mid, v_top
    logical  :: is_same_sign, is_suspicious
    real(rk), allocatable :: f_grid(:,:)           ! signed distance on (nu+1)x(nv+1) grid
    real(rk), allocatable :: u_grid(:), v_grid(:)
    real(rk) :: u_buf(MAX_RESULTS), v_buf(MAX_RESULTS)
    real(rk) :: pt_buf(3, MAX_RESULTS)
    integer  :: seg_start(MAX_SEGMENTS), seg_end(MAX_SEGMENTS)
    real(rk) :: pt(3), du_vec(3), dv_vec(3)
    logical  :: is_dup
    integer  :: order_idx(MAX_RESULTS)
    real(rk), allocatable :: ordered_pts(:,:), ordered_u(:), ordered_v(:)
    real(rk), allocatable :: fit_pts(:,:), fit_u(:), fit_v(:)

    ! Phase 3 boundary locals
    type(b_spline_curve)  :: edge_curve
    real(rk), allocatable :: bnd_pts(:,:), bnd_par(:), bnd_uv(:,:)
    integer               :: ib, edge
    integer               :: bnd_status, bnd_n
    real(rk)              :: u_seed, v_seed
    real(rk)              :: p_normal(3), p_ref(3)

    ! -- defaults
    tol      = 1.0e-10_rk
    gtol     = 1.0e-6_rk
    max_iter = 50
    num_sub  = 40

    if (present(tolerance))        tol      = tolerance
    if (present(max_iterations))   max_iter = max_iterations
    if (present(num_subdivisions)) num_sub  = num_subdivisions
    if (present(geom_tol))         gtol     = geom_tol

    if (present(n_intersect)) n_intersect = 0
    status      = 0
    num_found   = 0
    num_segments = 0

    call estimate_surface_plane_subdivisions(surface, num_sub, gtol, nu, nv, edge_sub_u, edge_sub_v)

    ! duplicate tolerance: one cell width in parameter space for each direction
    dup_tol_u = 2.0_rk / real(nu, rk)
    dup_tol_v = 2.0_rk / real(nv, rk)

    p_normal = plane%normal()
    p_ref    = plane%reference_point()

    call build_surface_plane_parameter_grid(surface, 'u', nu, u_grid)
    call build_surface_plane_parameter_grid(surface, 'v', nv, v_grid)

    ! =========================================================================
    ! Phase 1: evaluate f on the full (nu+1) x (nv+1) adaptive grid  — O(N²) cost
    ! Each grid point is independent: safe for OpenMP collapse(2).
    ! =========================================================================
    allocate(f_grid(0:nu, 0:nv), stat=alloc_stat)

    !$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC) DEFAULT(NONE) &
    !$OMP   PRIVATE(i, j, u_i, v_j, pt) SHARED(nu, nv, u_grid, v_grid, surface, p_normal, p_ref, f_grid)
    do j = 0, nv
      v_j = v_grid(j)
      do i = 0, nu
        u_i = u_grid(i)
        pt          = surface%evaluate(u_i, v_j)
        f_grid(i,j) = dot_product(p_normal, pt - p_ref)
      end do
    end do
    !$OMP END PARALLEL DO

    ! =========================================================================
    ! Phase 2: marching-cells extraction with analytical edge offsets
    ! =========================================================================
    do j = 0, nv - 1
      do i = 0, nu - 1
        f00 = f_grid(i,   j  )
        f10 = f_grid(i+1, j  )
        f01 = f_grid(i,   j+1)
        f11 = f_grid(i+1, j+1)

        u_left   = u_grid(i)
        u_right  = u_grid(i+1)
        v_bottom = v_grid(j)
        v_top    = v_grid(j+1)
        u_mid    = 0.5_rk * (u_left + u_right)
        v_mid    = 0.5_rk * (v_bottom + v_top)

        ! Skip if all four corners share the same strict sign (no crossing)
        is_same_sign = (f00 > 0.0_rk .and. f10 > 0.0_rk .and. f01 > 0.0_rk .and. f11 > 0.0_rk) .or. &
                       (f00 < 0.0_rk .and. f10 < 0.0_rk .and. f01 < 0.0_rk .and. f11 < 0.0_rk)

        if (num_found >= MAX_RESULTS .or. num_segments >= MAX_SEGMENTS) exit

        if (is_same_sign) then
          pt = surface%evaluate(u_mid, v_mid)
          fc = dot_product(p_normal, pt - p_ref)
          call surface%evaluate_derivs(u_mid, v_mid, du_vec, dv_vec)
          f_du_mid = dot_product(p_normal, du_vec)
          f_dv_mid = dot_product(p_normal, dv_vec)
          max_corner_abs = max(abs(f00), abs(f10), abs(f01), abs(f11))
          grad_span = abs(f_du_mid) * (u_right - u_left) + abs(f_dv_mid) * (v_top - v_bottom)
          is_suspicious = abs(fc) < max(5.0_rk * gtol, 0.25_rk * max_corner_abs)
          if (.not. is_suspicious) then
            is_suspicious = grad_span < max(10.0_rk * gtol, 0.25_rk * max_corner_abs) .and. &
                            abs(fc) < max(max_corner_abs, 10.0_rk * gtol)
          end if

          if (is_suspicious) then
            fm0 = dot_product(p_normal, surface%evaluate(u_mid,  v_bottom) - p_ref)
            fm1 = dot_product(p_normal, surface%evaluate(u_mid,  v_top   ) - p_ref)
            f0m = dot_product(p_normal, surface%evaluate(u_left, v_mid   ) - p_ref)
            f1m = dot_product(p_normal, surface%evaluate(u_right, v_mid  ) - p_ref)

            call process_surface_plane_cell(surface, p_normal, p_ref, u_left, u_mid, v_bottom, v_mid, &
                                            f00, fm0, f0m, fc, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                            u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                            MAX_SEGMENTS, num_segments)
            call process_surface_plane_cell(surface, p_normal, p_ref, u_mid, u_right, v_bottom, v_mid, &
                                            fm0, f10, fc, f1m, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                            u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                            MAX_SEGMENTS, num_segments)
            call process_surface_plane_cell(surface, p_normal, p_ref, u_left, u_mid, v_mid, v_top, &
                                            f0m, fc, f01, fm1, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                            u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                            MAX_SEGMENTS, num_segments)
            call process_surface_plane_cell(surface, p_normal, p_ref, u_mid, u_right, v_mid, v_top, &
                                            fc, f1m, fm1, f11, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                            u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                            MAX_SEGMENTS, num_segments)
          end if
        else
          call process_surface_plane_cell(surface, p_normal, p_ref, u_left, u_right, v_bottom, v_top, &
                                          f00, f10, f01, f11, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                          u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                          MAX_SEGMENTS, num_segments)
        end if
      end do
      if (num_found >= MAX_RESULTS .or. num_segments >= MAX_SEGMENTS) exit
    end do

    deallocate(f_grid)

    ! =========================================================================
    ! Phase 3: intersect the four boundary iso-parameter edges with the plane
    !          to capture seeds that lie exactly on the surface boundary.
    ! edge 1: v=0 (varies in u), edge 2: v=1
    ! edge 3: u=0 (varies in v), edge 4: u=1
    ! =========================================================================
    do edge = 1, 4
        select case (edge)
          case (1) ; edge_curve = surface%extract_curve(0.0_rk, 'v')
          case (2) ; edge_curve = surface%extract_curve(1.0_rk, 'v')
          case (3) ; edge_curve = surface%extract_curve(0.0_rk, 'u')
          case (4) ; edge_curve = surface%extract_curve(1.0_rk, 'u')
        end select

        call intersect_curve_plane(edge_curve, plane, bnd_pts, bnd_par, bnd_uv, &
                                   bnd_n, bnd_status, tolerance=tol,            &
                                   max_iterations=max_iter,                     &
                                   num_subdivisions=merge(edge_sub_u, edge_sub_v, edge <= 2), &
                                   geom_tol=gtol)

        if (bnd_status == 0 .and. bnd_n > 0) then
          do ib = 1, bnd_n
            ! Map edge curve parameter back to surface (u,v) in [0,1]
            ! The boundary parameter is the knot-vector-normalised t.
            ! For 'v' edges the varying parameter is u; for 'u' edges it is v.
            ! extract_curve inherits the knot vector from the surface in that direction,
            ! so the parameter is already in the surface knot range — normalise to [0,1].
            select case (edge)
              case (1)  ! v=0, t maps to u
                u_seed = bnd_par(ib)
                v_seed = 0.0_rk
              case (2)  ! v=1, t maps to u
                u_seed = bnd_par(ib)
                v_seed = 1.0_rk
              case (3)  ! u=0, t maps to v
                u_seed = 0.0_rk
                v_seed = bnd_par(ib)
              case (4)  ! u=1, t maps to v
                u_seed = 1.0_rk
                v_seed = bnd_par(ib)
            end select

            ! Normalise to [0,1] using the surface knot range
            select case (edge)
              case (1, 2)
                u_seed = (u_seed - surface%knot_vector%u(1)) / &
                         (surface%knot_vector%u(size(surface%knot_vector%u)) - surface%knot_vector%u(1))
              case (3, 4)
                v_seed = (v_seed - surface%knot_vector%v(1)) / &
                         (surface%knot_vector%v(size(surface%knot_vector%v)) - surface%knot_vector%v(1))
            end select

            u_seed = max(0.0_rk, min(1.0_rk, u_seed))
            v_seed = max(0.0_rk, min(1.0_rk, v_seed))

            ! Duplicate check against already-found interior seeds.
            ! If a nearby interior seed exists it is less accurate than this exact
            ! boundary crossing, so replace it rather than discarding the boundary seed.
            pt = surface%evaluate(u_seed, v_seed)
            is_dup = .false.
            do k = 1, num_found
              if (sqrt((u_seed - u_buf(k))**2 / dup_tol_u**2 + &
                       (v_seed - v_buf(k))**2 / dup_tol_v**2) < 1.0_rk) then
                ! Replace the inexact interior seed with the exact boundary seed
                u_buf(k)      = u_seed
                v_buf(k)      = v_seed
                pt_buf(:, k)  = pt
                is_dup = .true.
                exit
              end if
            end do
            if (is_dup) cycle
            if (num_found >= MAX_RESULTS) exit

            num_found = num_found + 1
            u_buf(num_found)     = u_seed
            v_buf(num_found)     = v_seed
            pt_buf(:, num_found) = pt
            new_node = num_found
            call connect_surface_plane_boundary_node(new_node, num_found, u_buf, v_buf, dup_tol_u, dup_tol_v, &
                                                     seg_start, seg_end, MAX_SEGMENTS, num_segments)
          end do
        end if

        if (allocated(bnd_pts)) deallocate(bnd_pts)
        if (allocated(bnd_par)) deallocate(bnd_par)
        if (allocated(bnd_uv))  deallocate(bnd_uv)
        if (num_found >= MAX_RESULTS) exit
      end do

    if (allocated(u_grid)) deallocate(u_grid)
    if (allocated(v_grid)) deallocate(v_grid)

    if (num_found < 2) then
      if (present(n_intersect)) n_intersect = num_found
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
    ! Connectivity ordering from marching segments
    ! =========================================================================
    order_idx = 0

    call order_surface_plane_nodes_by_segments(num_found, num_segments, &
                                               seg_start(1:num_segments), seg_end(1:num_segments), &
                                               order_idx, num_ordered)

    if (present(n_intersect)) n_intersect = num_ordered

    if (num_ordered < 2) then
      status = 1
      if (present(points)) then
        allocate(points(3, max(0, num_ordered)), stat=alloc_stat)
        if (num_ordered == 1) points(:, 1) = pt_buf(:, order_idx(1))
      end if
      if (present(par_surface)) then
        allocate(par_surface(2, max(0, num_ordered)), stat=alloc_stat)
        if (num_ordered == 1) then
          par_surface(1, 1) = u_buf(order_idx(1))
          par_surface(2, 1) = v_buf(order_idx(1))
        end if
      end if
      return
    end if

    allocate(ordered_pts(3, num_ordered), stat=alloc_stat)
    allocate(ordered_u(num_ordered),      stat=alloc_stat)
    allocate(ordered_v(num_ordered),      stat=alloc_stat)
    do j = 1, num_ordered
      ordered_pts(:, j) = pt_buf(:,   order_idx(j))
      ordered_u(j)      = u_buf(order_idx(j))
      ordered_v(j)      = v_buf(order_idx(j))
    end do

    call densify_surface_plane_fit_points(surface, p_normal, p_ref, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                          ordered_pts, ordered_u, ordered_v, num_ordered, fit_pts, fit_u, fit_v, num_fit)

    if (present(n_intersect)) n_intersect = num_fit

    ! =========================================================================
    ! Fit B-spline with chord-length parameterisation.
    ! Clamp degree so it never exceeds num_found-1.
    ! =========================================================================
    call inter_curve%create(min(CURVE_DEGREE, num_fit - 1), fit_pts, method='chord_length')

    status = 0

    if (present(points)) then
      allocate(points(3, num_fit), stat=alloc_stat)
      points = fit_pts
    end if
    if (present(par_surface)) then
      allocate(par_surface(2, num_fit), stat=alloc_stat)
      par_surface(1, :) = fit_u
      par_surface(2, :) = fit_v
    end if

    deallocate(ordered_pts, ordered_u, ordered_v, fit_pts, fit_u, fit_v)

  end subroutine intersect_surface_plane


  !####################################################################################################
  !>@brief Find exact intersection points where plane boundary edges cross the surface-plane intersection.
  !!
  !! Each of the 4 plane boundary edges is a straight line in 3D space. We find where these lines
  !! intersect the surface, then check if those surface points also lie on the plane. These are
  !! the exact boundary points where the surface-plane intersection curve crosses the plane edges.
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine find_plane_edge_surface_intersections(surface, plane, tol, gtol, max_iter, &
                                                   boundary_pts, boundary_u, boundary_v, num_boundary)
    implicit none
    type(b_spline_surface), intent(in)  :: surface           !< The B-spline surface
    type(b_spline_plane),   intent(in)  :: plane             !< The finite plane
    real(rk),               intent(in)  :: tol               !< Numerical tolerance
    real(rk),               intent(in)  :: gtol              !< Geometric tolerance
    integer,                intent(in)  :: max_iter          !< Maximum iterations
    real(rk),               intent(out) :: boundary_pts(3,4) !< Boundary intersection points (max 4)
    real(rk),               intent(out) :: boundary_u(4)     !< Surface u parameters
    real(rk),               intent(out) :: boundary_v(4)     !< Surface v parameters
    integer,                intent(out) :: num_boundary      !< Number of boundary points found

    type(b_spline_curve)  :: edge_curve
    real(rk)              :: p_normal(3)       !< Plane normal vector
    real(rk)              :: p_ref(3)          !< Plane reference point
    real(rk), allocatable :: crv_pts(:,:), crv_par(:), crv_uv(:,:)
    integer               :: edge, crv_n, crv_status
    real(rk)              :: p00(3), p10(3), p01(3), p11(3)
    real(rk)              :: edge_start(3), edge_end(3), edge_len
    real(rk)              :: plane_dist
    integer               :: ic

    num_boundary = 0
    p_normal = plane%normal()
    p_ref    = plane%reference_point()

    ! Get plane corner points
    p00 = plane%c_points(1:3, 1, 1)
    p10 = plane%c_points(1:3, 2, 1)
    p01 = plane%c_points(1:3, 1, 2)
    p11 = plane%c_points(1:3, 2, 2)

    ! For each of the 4 plane boundary edges, create a curve and intersect with surface
    do edge = 1, 4
      ! Define edge as a straight line curve
      select case (edge)
        case (1)  ! bottom: from p00 to p10
          edge_start = p00
          edge_end   = p10
        case (2)  ! right: from p10 to p11
          edge_start = p10
          edge_end   = p11
        case (3)  ! top: from p11 to p01
          edge_start = p11
          edge_end   = p01
        case (4)  ! left: from p01 to p00
          edge_start = p01
          edge_end   = p00
      end select

      edge_len = sqrt(sum((edge_end - edge_start)**2))
      if (edge_len < eps) cycle

      ! Create a straight line curve for this edge (degree 1, 2 control points)
      call edge_curve%create(1, reshape([edge_start, edge_end], [3,2]))

      ! Intersect edge curve with surface
      call intersect_curve_surface(edge_curve, surface, crv_pts, crv_par, crv_uv, &
                                   crv_n, crv_status, tolerance=tol, &
                                   max_iterations=max_iter, geom_tol=gtol)

      if (crv_status == 0 .and. crv_n > 0) then
        ! Check each intersection point to see if it lies on the plane
        do ic = 1, crv_n
          plane_dist = abs(dot_product(p_normal, crv_pts(:,ic) - p_ref))
          if (plane_dist < gtol) then
            ! This point is on both the surface and the plane - it's a boundary point!
            if (num_boundary < 4) then
              num_boundary = num_boundary + 1
              boundary_pts(:, num_boundary) = crv_pts(:, ic)
              boundary_u(num_boundary)      = crv_uv(1, ic)
              boundary_v(num_boundary)      = crv_uv(2, ic)
            end if
          end if
        end do
      end if

      if (allocated(crv_pts)) deallocate(crv_pts)
      if (allocated(crv_par)) deallocate(crv_par)
      if (allocated(crv_uv))  deallocate(crv_uv)
    end do

  end subroutine find_plane_edge_surface_intersections


  ! ===================================================================================================
  ! ===================================================================================================
  !
  ! ********************************   Surface-surface intersection   *********************************
  !
  ! ===================================================================================================
  ! ===================================================================================================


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
