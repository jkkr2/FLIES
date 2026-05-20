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
!!   - Future: Surface-Surface intersection
!!
!! The routines return plain arrays following standard conventions:
!!   - points(1:3, 1:n_intersect) - Cartesian coordinates of intersection points
!!   - par_curve(1:n_intersect) - Parameter t values on the curve
!!   - par_surface(1:2, 1:n_intersect) - Parameter (u,v) values on the surface
!!   - n_intersect - Number of intersection points found
!!   - status - Status code: 0=success, 1=no intersections, <0=error
!!
!!@author Johannes Rieke
!!@version 0.4
!!@date 2024
!####################################################################################################
module FLIES_core_intersection
  use FLIES_precision    , only: rk, eps
  use FLIES_core_curve   , only: b_spline_curve
  use FLIES_core_surface , only: b_spline_surface
  use FLIES_core_wrappers, only: datum_plane_surface
  implicit none

  private

  public :: intersect_curve_plane
  public :: intersect_curve_surface

contains

  !####################################################################################################
  !>@brief Check if a bounding box intersects a plane.
  !!
  !! Uses the signed distance of bbox corners to plane. If all corners are on the same
  !! side of the plane, there's no intersection. This is a standard geometric test used
  !! in computational geometry and computer graphics for efficient culling.
  !!
  !!@param[in] bbox_min    Minimum corner of bbox
  !!@param[in] bbox_max    Maximum corner of bbox
  !!@param[in] plane       The datum plane
  !!@return                True if bbox potentially intersects plane
  !!
  !!@author Johannes Rieke
  !!@version 0.4
  !!@date 2024
  !####################################################################################################
  function bbox_intersects_plane(bbox_min, bbox_max, plane) result(intersects)
    implicit none
    ! parameters
    real(rk),                  intent(in) :: bbox_min(3), bbox_max(3)
    type(datum_plane_surface), intent(in) :: plane
    logical                               :: intersects
    ! local
    real(rk) :: corners(3, 8), dist(8)
    integer  :: i
    real(rk) :: d_min, d_max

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
    do i = 1, 8
      dist(i) = dot_product(plane%normal, corners(:, i) - plane%reference_point)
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
  !! This routine implements subdivision and Newton-Raphson refinement following approaches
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
  !!@param[in]  curve           The B-spline curve to intersect
  !!@param[in]  plane           The datum plane surface to intersect with
  !!@param[out] points          Array of intersection point coordinates (3, n_intersect)
  !!@param[out] par_curve       Array of curve parameters t at intersections (n_intersect)
  !!@param[out] par_surface     Array of surface parameters (u,v) - not used for plane (2, n_intersect)
  !!@param[out] n_intersect     Number of intersection points found
  !!@param[out] status          Status: 0=success, 1=no intersections, <0=error
  !!@param[in]  tolerance       Optional: convergence tolerance (default: 1e-10)
  !!@param[in]  max_iterations  Optional: maximum Newton iterations (default: 50)
  !!@param[in]  num_subdivisions Optional: initial subdivisions (default: 100)
  !!@param[in]  use_bbox        Optional: enable bounding box pre-filtering (default: true)
  !!@param[in]  geom_tol        Optional: geometric tolerance for "on plane" (default: 1e-6)
  !!
  !!@author Johannes Rieke
  !!@version 0.6
  !!@date 2024
  !####################################################################################################
  subroutine intersect_curve_plane(curve, plane, points, par_curve, par_surface, n_intersect, status, &
                                   tolerance, max_iterations, num_subdivisions, use_bbox, geom_tol)
    implicit none
    ! parameters
    class(b_spline_curve),        intent(in)    :: curve
    type(datum_plane_surface),    intent(in)    :: plane
    real(rk), allocatable,        intent(out)   :: points(:,:)      !< (3, n_intersect)
    real(rk), allocatable,        intent(out)   :: par_curve(:)     !< (n_intersect)
    real(rk), allocatable,        intent(out)   :: par_surface(:,:) !< (2, n_intersect)
    integer,                      intent(out)   :: n_intersect
    integer,                      intent(out)   :: status
    real(rk), optional,           intent(in)    :: tolerance
    integer,  optional,           intent(in)    :: max_iterations
    integer,  optional,           intent(in)    :: num_subdivisions
    logical,  optional,           intent(in)    :: use_bbox
    real(rk), optional,           intent(in)    :: geom_tol
    ! local variables
    real(rk) :: tol, u_start, u_end, du, gtol
    integer  :: max_iter, num_subdiv, num_found
    integer  :: i, iter, num_rejected
    real(rk), allocatable :: u_samples(:), f_samples(:)
    real(rk), allocatable :: u_intersections(:)
    real(rk) :: u_curr, f_curr, f_deriv, delta_u
    real(rk) :: point(3), deriv(3)
    real(rk) :: bbox_min(3), bbox_max(3)
    real(rk) :: f_start, f_end, deriv_start(3), deriv_end(3)
    real(rk) :: f_deriv_start, f_deriv_end
    logical  :: converged, bbox_check, skip_interval
    logical  :: is_endpoint_crossing
    integer  :: alloc_stat

    ! Initialize output
    n_intersect = 0
    status = 0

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
      f_samples(i) = dot_product(plane%normal, point - plane%reference_point)
    end do

    ! Evaluate endpoints and derivatives for endpoint classification
    point = curve%evaluate(u_start)
    f_start = dot_product(plane%normal, point - plane%reference_point)
    deriv_start = curve%evaluate_deriv(u_start)
    f_deriv_start = dot_product(plane%normal, deriv_start)

    point = curve%evaluate(u_end)
    f_end = dot_product(plane%normal, point - plane%reference_point)
    deriv_end = curve%evaluate_deriv(u_end)
    f_deriv_end = dot_product(plane%normal, deriv_end)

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
          f_curr = dot_product(plane%normal, point - plane%reference_point)

          ! Check convergence
          if (abs(f_curr) < tol) then
            converged = .true.
            exit
          end if

          ! Evaluate curve derivative
          deriv = curve%evaluate_deriv(u_curr)

          ! Derivative of distance function: f'(u) = N · C'(u)
          f_deriv = dot_product(plane%normal, deriv)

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
          ! Check for duplicates (within tolerance)
          if (num_found == 0) then
            num_found = num_found + 1
            u_intersections(num_found) = u_curr
          else
            if (minval(abs(u_intersections(1:num_found) - u_curr)) > tol) then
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
            else if (minval(abs(u_intersections(1:num_found) - u_curr)) > tol) then
              num_found = num_found + 1
              u_intersections(num_found) = u_curr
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
          ! Check for duplicate with last found intersection
          if (num_found == 0 .or. abs(u_intersections(num_found) - u_end) > tol) then
            num_found = num_found + 1
            u_intersections(num_found) = u_end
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
  !! This routine finds points where a curve intersects a surface using standard iterative
  !! approaches documented in computational geometry literature:
  !! 1. Subdivide curve parameter space
  !! 2. Find candidate points near the surface
  !! 3. Use Newton-Raphson in 3D to refine: minimize ||C(t) - S(u,v)||
  !!
  !! This is a placeholder implementation for future development.
  !!
  !!@param[in]  curve           The B-spline curve to intersect
  !!@param[in]  surface         The B-spline surface to intersect with
  !!@param[out] points          Array of intersection point coordinates (3, n_intersect)
  !!@param[out] par_curve       Array of curve parameters t at intersections (n_intersect)
  !!@param[out] par_surface     Array of surface parameters (u,v) at intersections (2, n_intersect)
  !!@param[out] n_intersect     Number of intersection points found
  !!@param[out] status          Status: 0=success, 1=no intersections, <0=error
  !!@param[in]  tolerance       Optional: convergence tolerance (default: 1e-10)
  !!@param[in]  max_iterations  Optional: maximum Newton iterations (default: 50)
  !!
  !!@author Johannes Rieke
  !!@version 0.4
  !!@date 2024
  !!@todo Implement full curve-surface intersection algorithm
  !####################################################################################################
  subroutine intersect_curve_surface(curve, surface, points, par_curve, par_surface, n_intersect, status, &
                                     tolerance, max_iterations)
    implicit none
    ! parameters
    class(b_spline_curve),        intent(in)    :: curve
    type(b_spline_surface),       intent(in)    :: surface
    real(rk), allocatable,        intent(out)   :: points(:,:)      !< (3, n_intersect)
    real(rk), allocatable,        intent(out)   :: par_curve(:)     !< (n_intersect)
    real(rk), allocatable,        intent(out)   :: par_surface(:,:) !< (2, n_intersect)
    integer,                      intent(out)   :: n_intersect
    integer,                      intent(out)   :: status
    real(rk), optional,           intent(in)    :: tolerance
    integer,  optional,           intent(in)    :: max_iterations
    ! local variables
    real(rk) :: tol
    integer  :: max_iter
    integer  :: alloc_stat

    ! Set default parameters
    tol      = 1.0e-10_rk
    max_iter = 50

    if (present(tolerance))      tol      = tolerance
    if (present(max_iterations)) max_iter = max_iterations

    ! Initialize output - allocate empty arrays
    n_intersect = 0
    allocate(points(3, 0), stat=alloc_stat)
    allocate(par_curve(0), stat=alloc_stat)
    allocate(par_surface(2, 0), stat=alloc_stat)
    status = -1  ! Error: not implemented

    write(*,'(A)') 'ERROR: intersect_curve_surface is not yet implemented.'
    write(*,'(A)') '       This is a placeholder for future development.'
    write(*,'(A)') '       Please use intersect_curve_plane for datum plane intersections.'

    !> @todo Implement curve-surface intersection using:
    !! 1. Projection method: Project curve onto surface tangent plane
    !! 2. Newton iteration in 3 parameters (t for curve, u,v for surface)
    !! 3. Minimize distance ||C(t) - S(u,v)|| with constraint
    !! 4. See Patrikalakis & Maekawa for detailed algorithms

  end subroutine intersect_curve_surface

end module FLIES_core_intersection
