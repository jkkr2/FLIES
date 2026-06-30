!>@brief Curve-plane intersection routines.
!####################################################################################################
module FLIES_core_inters_cp
  use FLIES_precision        , only: rk, eps
  use FLIES_core_curve       , only: b_spline_curve
  use FLIES_core_surface     , only: b_spline_plane
  implicit none

  private

  public :: intersect_curve_plane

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
  !####################################################################################################
  function check_duplicate_curve_plane(curve, t_new, t_existing, n_existing, &
                                       param_tol, geom_tol) result(is_duplicate)
    implicit none
    type(b_spline_curve), intent(in) :: curve         !< The B-spline curve
    real(rk),             intent(in) :: t_new         !< New curve parameter
    real(rk),             intent(in) :: t_existing(:) !< Array of existing curve parameters
    integer,              intent(in) :: n_existing    !< Number of existing intersections
    real(rk),             intent(in) :: param_tol     !< Parameter tolerance
    real(rk),             intent(in) :: geom_tol      !< Geometric tolerance (will be multiplied by 10)
    logical                          :: is_duplicate  !< True if new point is a duplicate

    integer  :: i
    real(rk) :: p_new(3), p_existing(3), dist
    real(rk) :: param_dist

    is_duplicate = .false.
    p_new = curve%evaluate(t_new)

    do i = 1, n_existing
      param_dist = abs(t_new - t_existing(i))
      if (param_dist < param_tol) then
        is_duplicate = .true.
        return
      end if

      p_existing = curve%evaluate(t_existing(i))
      dist = sqrt(sum((p_new - p_existing)**2))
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
  !####################################################################################################
  subroutine intersect_curve_plane(curve, plane, &
    !                              ----------------------------------------------------------------
                                   points, par_curve, par_surface, n_intersect, status, &
    !                              ----------------------------------------------------------------
                                   tolerance, max_iterations, num_subdivisions, use_bbox, geom_tol)
    implicit none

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

    n_intersect = 0
    status = 0
    p_normal = plane%normal()
    p_ref    = plane%reference_point()

    tol        = 1.0e-10_rk
    gtol       = 1.0e-6_rk
    max_iter   = 50
    num_subdiv = 100
    bbox_check = .true.

    if (present(tolerance))        tol        = tolerance
    if (present(max_iterations))   max_iter   = max_iterations
    if (present(num_subdivisions)) num_subdiv = num_subdivisions
    if (present(use_bbox))         bbox_check = use_bbox
    if (present(geom_tol))         gtol       = geom_tol

    num_subdiv = estimate_curve_plane_subdivisions(curve, num_subdiv, gtol)

    u_start = curve%knot_vector(1)
    u_end   = curve%knot_vector(size(curve%knot_vector))
    du      = (u_end - u_start) / real(num_subdiv, rk)
    max_candidates = max(16, 8 * num_subdiv + 2)
    max_depth = min(10, ceiling(log(real(max(2, num_subdiv), rk)) / log(2.0_rk)) + 2)
    u_leaf_tol = max(tol, du / 64.0_rk)

    allocate(u_samples(num_subdiv + 1), stat=alloc_stat)
    allocate(f_samples(num_subdiv + 1), stat=alloc_stat)
    allocate(u_intersections(max_candidates), stat=alloc_stat)

    do i = 1, num_subdiv + 1
      u_samples(i) = u_start + real(i - 1, rk) * du
      point = curve%evaluate(u_samples(i))
      f_samples(i) = dot_product(p_normal, point - p_ref)
    end do

    point = curve%evaluate(u_start)
    f_start = dot_product(p_normal, point - p_ref)
    deriv_start = curve%evaluate_deriv(u_start)
    f_deriv_start = dot_product(p_normal, deriv_start)

    point = curve%evaluate(u_end)
    f_end = dot_product(p_normal, point - p_ref)
    deriv_end = curve%evaluate_deriv(u_end)
    f_deriv_end = dot_product(p_normal, deriv_end)

    num_found = 0

    if (abs(f_start) < gtol) then
      if (abs(f_deriv_start) > eps) then
        is_endpoint_crossing = .true.
        if (num_subdiv >= 5) then
          if (abs(f_samples(2)) < gtol .and. abs(f_samples(3)) < gtol) then
            is_endpoint_crossing = .false.
          end if
        end if

        if (is_endpoint_crossing) then
          call append_curve_plane_intersection(curve, u_start, u_intersections, max_candidates, &
                                               num_found, 1000.0_rk * tol, gtol)
        end if
      end if
    end if

    do i = 1, num_subdiv
      call search_curve_plane_interval(curve, plane, p_normal, p_ref, u_samples(i), u_samples(i+1), &
                                       f_samples(i), f_samples(i+1), 0, max_depth, u_leaf_tol, &
                                       tol, gtol, max_iter, bbox_check, u_intersections, &
                                       max_candidates, num_found)
    end do

    if (abs(f_end) < gtol) then
      if (abs(f_deriv_end) > eps) then
        is_endpoint_crossing = .true.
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

    n_intersect = num_found

    if (num_found > 0) then
      allocate(points(3, num_found), stat=alloc_stat)
      allocate(par_curve(num_found), stat=alloc_stat)
      allocate(par_surface(2, num_found), stat=alloc_stat)

      do i = 1, num_found
        par_curve(i) = u_intersections(i)
        points(:, i) = curve%evaluate(u_intersections(i))
        par_surface(:, i) = 0.0_rk
      end do

      status = 0
    else
      allocate(points(3, 0), stat=alloc_stat)
      allocate(par_curve(0), stat=alloc_stat)
      allocate(par_surface(2, 0), stat=alloc_stat)

      status = 1
    end if

    deallocate(u_samples, f_samples, u_intersections)

  end subroutine intersect_curve_plane

end module FLIES_core_inters_cp
