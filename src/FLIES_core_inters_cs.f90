!>@brief Curve-surface intersection routines.
!####################################################################################################
module FLIES_core_inters_cs
  use FLIES_precision   , only: rk, eps
  use FLIES_aux_math    , only: invert_3x3_matrix
  use FLIES_core_curve  , only: b_spline_curve
  use FLIES_core_surface, only: b_spline_surface
  implicit none

  private

  public :: intersect_curve_surface

contains

  !####################################################################################################
  !>@brief Check if a new intersection is a duplicate of existing ones.
  !####################################################################################################
  function check_duplicate_intersection(curve, t_new, u_new, v_new, &
                                        t_existing, u_existing, v_existing, &
                                        n_existing, param_tol, geom_tol) result(is_duplicate)
    implicit none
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

    integer  :: i
    real(rk) :: p_new(3), p_existing(3), dist
    real(rk) :: param_dist

    is_duplicate = .false.
    p_new = curve%evaluate(t_new)

    do i = 1, n_existing
      param_dist = sqrt((t_new - t_existing(i))**2 + &
                        (u_new - u_existing(i))**2 + &
                        (v_new - v_existing(i))**2)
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

  end function check_duplicate_intersection

  !####################################################################################################
  !>@brief Find intersection points between a B-spline curve and a B-spline surface.
  !####################################################################################################
  subroutine intersect_curve_surface(curve, surface, &
    !                                ------------------------------------------------------
                                     points, par_curve, par_surface, n_intersect, status, &
    !                                ------------------------------------------------------
                                     tolerance, max_iterations, num_subdivisions, geom_tol)
    implicit none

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

    n_intersect = 0
    status = 0

    tol        = 1.0e-10_rk
    gtol       = 1.0e-6_rk
    max_iter   = 50
    num_subdiv = 100

    if (present(tolerance))        tol        = tolerance
    if (present(max_iterations))   max_iter   = max_iterations
    if (present(num_subdivisions)) num_subdiv = num_subdivisions
    if (present(geom_tol))         gtol       = geom_tol

    t_start = curve%knot_vector(1)
    t_end   = curve%knot_vector(size(curve%knot_vector))
    dt      = (t_end - t_start) / real(num_subdiv, rk)

    allocate(t_samples      (num_subdiv + 1), stat=alloc_stat)
    allocate(dist_samples   (num_subdiv + 1), stat=alloc_stat)
    allocate(u_samples      (num_subdiv + 1), stat=alloc_stat)
    allocate(v_samples      (num_subdiv + 1), stat=alloc_stat)
    allocate(candidate_idx  (num_subdiv + 1), stat=alloc_stat)
    allocate(t_intersections(num_subdiv + 1), stat=alloc_stat)
    allocate(u_intersections(num_subdiv + 1), stat=alloc_stat)
    allocate(v_intersections(num_subdiv + 1), stat=alloc_stat)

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
        u_curr = u_samples(i-1)
        v_curr = v_samples(i-1)
        call surface%closest_point(c_point, u_curr, v_curr, dist_samples(i))
      end if

      u_samples(i) = u_curr
      v_samples(i) = v_curr
    end do

    num_candidates = 0

    if (dist_samples(1) < gtol .or. (dist_samples(1) <= dist_samples(2))) then
      num_candidates = num_candidates + 1
      candidate_idx(num_candidates) = 1
    end if

    do i = 2, num_subdiv
      if (dist_samples(i) < gtol .or. &
          (dist_samples(i) <= dist_samples(i-1) .and. dist_samples(i) <= dist_samples(i+1))) then
        num_candidates = num_candidates + 1
        candidate_idx(num_candidates) = i
      end if
    end do

    if (dist_samples(num_subdiv+1) < gtol .or. (dist_samples(num_subdiv+1) <= dist_samples(num_subdiv))) then
      num_candidates = num_candidates + 1
      candidate_idx(num_candidates) = num_subdiv + 1
    end if

    if (num_candidates == 0) then
      num_candidates = 1
      candidate_idx(1) = minloc(dist_samples, dim=1)
    end if

    num_found = 0

    do i = 1, num_candidates
      t_curr  = t_samples(candidate_idx(i))
      u_curr  = u_samples(candidate_idx(i))
      v_curr  = v_samples(candidate_idx(i))
      c_point = curve%evaluate(t_curr)
      call surface%closest_point(c_point, u_curr, v_curr, dist_curr)

      converged = .false.

      do iter = 1, max_iter
        c_point = curve%evaluate(t_curr)
        c_deriv = curve%evaluate_deriv(t_curr)

        s_point = surface%evaluate(u_curr, v_curr)
        call surface%evaluate_derivs(u_curr, v_curr, s_deriv_u, s_deriv_v)

        diff = c_point - s_point
        dist_prev = dist_curr
        dist_curr = sqrt(dot_product(diff, diff))

        if (dist_curr < gtol) then
          converged = .true.
          exit
        end if

        if (iter > 5 .and. abs(dist_curr - dist_prev) < tol * dist_curr) then
          exit
        end if

        jacobian(1, 1) =  c_deriv(1)
        jacobian(1, 2) = -s_deriv_u(1)
        jacobian(1, 3) = -s_deriv_v(1)
        jacobian(2, 1) =  c_deriv(2)
        jacobian(2, 2) = -s_deriv_u(2)
        jacobian(2, 3) = -s_deriv_v(2)
        jacobian(3, 1) =  c_deriv(3)
        jacobian(3, 2) = -s_deriv_u(3)
        jacobian(3, 3) = -s_deriv_v(3)

        rhs = -diff
        call invert_3x3_matrix(jacobian, inv_jac, det)

        if (abs(det) < eps) then
          exit
        end if

        delta = matmul(inv_jac, rhs)

        t_curr = t_curr + delta(1)
        u_curr = u_curr + delta(2)
        v_curr = v_curr + delta(3)

        t_curr = max(t_start, min(t_end, t_curr))
        u_curr = max(0.0_rk, min(1.0_rk, u_curr))
        v_curr = max(0.0_rk, min(1.0_rk, v_curr))

        if (sqrt(dot_product(delta, delta)) < tol) then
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

      if (converged) then
        if (num_found == 0) then
          num_found = num_found + 1
          t_intersections(num_found) = t_curr
          u_intersections(num_found) = u_curr
          v_intersections(num_found) = v_curr
        else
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

      status = 0
    else
      allocate(points(3, 0), stat=alloc_stat)
      allocate(par_curve(0), stat=alloc_stat)
      allocate(par_surface(2, 0), stat=alloc_stat)

      status = 1
    end if

    deallocate(t_samples, dist_samples, u_samples, v_samples, candidate_idx)
    deallocate(t_intersections, u_intersections, v_intersections)

  end subroutine intersect_curve_surface

end module FLIES_core_inters_cs
