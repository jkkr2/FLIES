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
  !! This routine implements subdivision and Newton-Raphson refinement, standard approaches
  !! for finding curve-surface intersections as documented in computational geometry literature:
  !! 1. Subdivide the curve parameter space into intervals
  !! 2. Use bounding box test to quickly reject non-intersecting intervals
  !! 3. Check for sign changes in the plane equation for remaining intervals
  !! 4. Use Newton-Raphson iteration to refine intersection points
  !!
  !! The method is robust and handles:
  !! - Multiple intersection points
  !! - Tangential intersections (checked via derivative)
  !! - Numerical tolerances
  !! - Efficient pre-filtering via bounding boxes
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
  !!
  !!@author Johannes Rieke
  !!@version 0.4
  !!@date 2024
  !####################################################################################################
  subroutine intersect_curve_plane(curve, plane, points, par_curve, par_surface, n_intersect, status, &
                                   tolerance, max_iterations, num_subdivisions, use_bbox)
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
    ! local variables
    real(rk) :: tol, u_start, u_end, du, u_prev, f_prev, u_next, f_next, f_deriv_prev, f_deriv_next, f_deriv_low_val, f_deriv_high_val
    real(rk) :: u_ext, f_ext, u_bisect_low, u_bisect_high, f_deriv_mid
    integer  :: max_iter, num_subdiv, num_found, n_guesses
    integer  :: i, k, j, iter, num_rejected
    real(rk), allocatable :: u_samples(:), f_samples(:)
    real(rk), allocatable :: u_intersections(:)
    real(rk) :: u_curr, f_curr, f_deriv, delta_u
    real(rk) :: point(3), deriv(3)
    real(rk) :: bbox_min(3), bbox_max(3)
    logical  :: converged, bbox_check, skip_interval
    real(rk) :: guesses(2)
    integer  :: alloc_stat

    ! Initialize output
    n_intersect = 0
    status = 0

    ! Set default parameters
    tol        = 1.0e-10_rk
    max_iter   = 50
    num_subdiv = 100
    bbox_check = .true.

    if (present(tolerance))       tol        = tolerance
    if (present(max_iterations))  max_iter   = max_iterations
    if (present(num_subdivisions)) num_subdiv = num_subdivisions
    if (present(use_bbox))        bbox_check = use_bbox

    ! Get curve parameter bounds
    u_start = curve%knot_vector(1)
    u_end   = curve%knot_vector(size(curve%knot_vector))
    du      = (u_end - u_start) / real(num_subdiv, rk)

    ! Sample the curve and evaluate plane equation
    allocate(u_samples(num_subdiv + 1), stat=alloc_stat)
    allocate(f_samples(num_subdiv + 1), stat=alloc_stat)
    ! Capacity for multiple intersections (dips/arcs)
    allocate(u_intersections(num_subdiv * 8), stat=alloc_stat)

    ! Sample at subdivision points and evaluate distance to plane
    do i = 1, num_subdiv + 1
      u_samples(i) = u_start + real(i - 1, rk) * du
      point = curve%evaluate(u_samples(i))
      f_samples(i) = dot_product(plane%normal, point - plane%reference_point)
    end do

    num_found = 0
    num_rejected = 0
    do i = 1, num_subdiv
      skip_interval = .false.

      ! 1. Segmented Bounding Box Pre-filtering
      if (bbox_check) then
        call curve%compute_bbox(bbox_min, bbox_max, u_samples(i), u_samples(i+1))
        if (.not. bbox_intersects_plane(bbox_min, bbox_max, plane)) then
          skip_interval = .true.
          num_rejected = num_rejected + 1
        end if
      end if

      if (skip_interval) cycle

      ! 2. Identify candidate starting points using Extrema Detection
      ! We check if the distance function C(u).N is monotonic in this segment.
      ! If it isn't, there might be a "dip" causing two intersections.
      u_prev = u_samples(i)
      f_prev = f_samples(i)
      deriv = curve%evaluate_deriv(u_prev)
      f_deriv_prev = dot_product(plane%normal, deriv)
      
      do k = 1, 5 ! Sub-sampling the segment
        u_next = u_samples(i) + real(k, rk) * (du / 5.0_rk)
        point = curve%evaluate(u_next)
        f_next = dot_product(plane%normal, point - plane%reference_point)
        deriv = curve%evaluate_deriv(u_next)
        f_deriv_next = dot_product(plane%normal, deriv)

        n_guesses = 0
        if (f_prev * f_next <= 0.0_rk) then
          ! Case A: Standard crossing detected
          n_guesses = 1
          guesses(1) = 0.5_rk * (u_prev + u_next)
        else if (f_deriv_prev * f_deriv_next < 0.0_rk) then
          ! Case B: Potential "Dip" (extremum inside segment)
          ! Use bisection to find the extremum u_ext where f_deriv = 0
          ! Initialize bisection interval
          u_bisect_low = u_prev
          u_bisect_high = u_next
          f_deriv_low_val = f_deriv_prev
          f_deriv_high_val = f_deriv_next

          do j = 1, 10 
            u_ext = 0.5_rk * (u_bisect_low + u_bisect_high)
            deriv = curve%evaluate_deriv(u_ext)
            f_deriv_mid = dot_product(plane%normal, deriv)
            if (f_deriv_low_val * f_deriv_mid < 0.0_rk) then
              u_bisect_high = u_ext
              f_deriv_high_val = f_deriv_mid
            else
              u_bisect_low = u_ext
              f_deriv_low_val = f_deriv_mid
            end if
          end do
          u_ext = 0.5_rk * (u_bisect_low + u_bisect_high) ! Final approximation of extremum

          ! Evaluate distance at the peak/valley
          point = curve%evaluate(u_ext)
          f_ext = dot_product(plane%normal, point - plane%reference_point)
          ! If the peak crossed the plane, we have TWO intersections
          if (f_prev * f_ext < 0.0_rk) then
            n_guesses = 2
            guesses(1) = 0.5_rk * (u_prev + u_ext)
            guesses(2) = 0.5_rk * (u_ext + u_next)
          end if
        end if

        ! 3. Refine candidate points with Newton-Raphson
        do j = 1, n_guesses
          u_curr = guesses(j)
          converged = .false.
          
          do iter = 1, max_iter
            point = curve%evaluate(u_curr)
            f_curr = dot_product(plane%normal, point - plane%reference_point)
            if (abs(f_curr) < tol) then
              converged = .true.
              exit
            end if

            deriv = curve%evaluate_deriv(u_curr)
            f_deriv = dot_product(plane%normal, deriv)
            if (abs(f_deriv) < eps) exit
            
            delta_u = f_curr / f_deriv
            u_curr = u_curr - delta_u
            
            ! Clamp to curve bounds
            if (u_curr < u_start) u_curr = u_start
            if (u_curr > u_end)   u_curr = u_end
            
            if (abs(delta_u) < tol) then
              converged = .true.
              exit
            end if
          end do

          if (converged) then
            if (num_found == 0) then
              num_found = 1
              u_intersections(1) = u_curr
            else if (minval(abs(u_intersections(1:num_found) - u_curr)) > tol) then
              num_found = num_found + 1
              u_intersections(num_found) = u_curr
            end if
          end if
        end do

        u_prev = u_next
        f_prev = f_next
      end do
    end do
    
    ! Final check for the very last sample point (u_end)
    if (abs(f_samples(num_subdiv + 1)) < tol) then
       u_curr = u_samples(num_subdiv + 1)
       if (num_found == 0) then
          num_found = 1
          u_intersections(1) = u_curr
       else if (minval(abs(u_intersections(1:num_found) - u_curr)) > tol) then
          num_found = num_found + 1
          u_intersections(num_found) = u_curr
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

    ! Optional: Report bounding box efficiency
    ! write(*,'(A,I0,A,I0,A,F6.2,A)') '  Bounding box test: rejected ', num_rejected, ' / ', num_subdiv, &
    !                                  ' intervals (', 100.0_rk*real(num_rejected,rk)/real(num_subdiv,rk), '%)'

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
