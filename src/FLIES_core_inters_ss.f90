!>@brief Surface-surface intersection routines.
!####################################################################################################
module FLIES_core_inters_ss
  use FLIES_precision      , only: rk
  use FLIES_core_curve     , only: b_spline_curve
  use FLIES_core_surface   , only: b_spline_surface
  use FLIES_core_inters_cs , only: intersect_curve_surface
  implicit none

  private

  public :: intersect_surface_surface

contains

  !####################################################################################################
  !>@brief Find the intersection curve(s) between two B-spline surfaces.
  !####################################################################################################
  subroutine intersect_surface_surface(surface1, surface2, &
    !                                  --------------------------------------------------------
                                       inter_curve, status, &
    !                                  --------------------------------------------------------
                                       n_intersect, points, par_surface1, par_surface2, &
    !                                  --------------------------------------------------------
                                       tolerance, max_iterations, num_subdivisions, geom_tol)

    implicit none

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

    tol      = 1.0e-10_rk
    gtol     = 1.0e-6_rk
    max_iter = 50
    num_sub  = 30

    if (present(n_intersect)) n_intersect = 0
    if (present(tolerance))        tol      = tolerance
    if (present(max_iterations))   max_iter = max_iterations
    if (present(num_subdivisions)) num_sub  = num_subdivisions
    if (present(geom_tol))         gtol     = geom_tol

    geom_dup_tol = gtol * 10.0_rk

    status    = 0
    num_found = 0

    du_step = 1.0_rk / real(num_sub, rk)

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

      do i = 0, num_sub
        u1_fixed  = real(i, rk) * du_step
        iso_curve = surface1%extract_curve(u1_fixed, 'u')

        call intersect_curve_surface(iso_curve, surface2, iso_pts, iso_par, iso_uv, &
                                     iso_n, iso_status, tolerance=tol, &
                                     max_iterations=max_iter, geom_tol=gtol)

        if (iso_status == 0 .and. iso_n > 0) then
          do ii = 1, iso_n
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

      do j = 0, num_sub
        v1_fixed  = real(j, rk) * du_step
        iso_curve = surface1%extract_curve(v1_fixed, 'v')

        call intersect_curve_surface(iso_curve, surface2, iso_pts, iso_par, iso_uv, &
                                     iso_n, iso_status, tolerance=tol, &
                                     max_iterations=max_iter, geom_tol=gtol)

        if (iso_status == 0 .and. iso_n > 0) then
          do ii = 1, iso_n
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

    block
      type(b_spline_curve)      :: edge_curve
      real(rk), allocatable     :: bnd_pts(:,:), bnd_par(:), bnd_uv(:,:)
      integer                   :: ib, edge
      integer                   :: bnd_status, bnd_n
      real(rk)                  :: u1_seed, v1_seed, u2_seed, v2_seed
      real(rk)                  :: kv_start, kv_end

      do edge = 1, 4
        select case (edge)
          case (1) ; edge_curve = surface1%extract_curve(0.0_rk, 'v')
          case (2) ; edge_curve = surface1%extract_curve(1.0_rk, 'v')
          case (3) ; edge_curve = surface1%extract_curve(0.0_rk, 'u')
          case (4) ; edge_curve = surface1%extract_curve(1.0_rk, 'u')
        end select

        call intersect_curve_surface(edge_curve, surface2, bnd_pts, bnd_par, bnd_uv, &
                                     bnd_n, bnd_status, tolerance=tol, &
                                     max_iterations=max_iter, geom_tol=gtol)

        if (bnd_status == 0 .and. bnd_n > 0) then
          do ib = 1, bnd_n
            select case (edge)
              case (1)
                kv_start = surface1%knot_vector%u(1)
                kv_end   = surface1%knot_vector%u(size(surface1%knot_vector%u))
                u1_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
                v1_seed  = 0.0_rk
              case (2)
                kv_start = surface1%knot_vector%u(1)
                kv_end   = surface1%knot_vector%u(size(surface1%knot_vector%u))
                u1_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
                v1_seed  = 1.0_rk
              case (3)
                kv_start = surface1%knot_vector%v(1)
                kv_end   = surface1%knot_vector%v(size(surface1%knot_vector%v))
                u1_seed  = 0.0_rk
                v1_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
              case (4)
                kv_start = surface1%knot_vector%v(1)
                kv_end   = surface1%knot_vector%v(size(surface1%knot_vector%v))
                u1_seed  = 1.0_rk
                v1_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
            end select

            u1_seed = max(0.0_rk, min(1.0_rk, u1_seed))
            v1_seed = max(0.0_rk, min(1.0_rk, v1_seed))
            u2_seed = bnd_uv(1, ib)
            v2_seed = bnd_uv(2, ib)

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

      do edge = 1, 4
        select case (edge)
          case (1) ; edge_curve = surface2%extract_curve(0.0_rk, 'v')
          case (2) ; edge_curve = surface2%extract_curve(1.0_rk, 'v')
          case (3) ; edge_curve = surface2%extract_curve(0.0_rk, 'u')
          case (4) ; edge_curve = surface2%extract_curve(1.0_rk, 'u')
        end select

        call intersect_curve_surface(edge_curve, surface1, bnd_pts, bnd_par, bnd_uv, &
                                     bnd_n, bnd_status, tolerance=tol, &
                                     max_iterations=max_iter, geom_tol=gtol)

        if (bnd_status == 0 .and. bnd_n > 0) then
          do ib = 1, bnd_n
            select case (edge)
              case (1)
                kv_start = surface2%knot_vector%u(1)
                kv_end   = surface2%knot_vector%u(size(surface2%knot_vector%u))
                u2_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
                v2_seed  = 0.0_rk
              case (2)
                kv_start = surface2%knot_vector%u(1)
                kv_end   = surface2%knot_vector%u(size(surface2%knot_vector%u))
                u2_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
                v2_seed  = 1.0_rk
              case (3)
                kv_start = surface2%knot_vector%v(1)
                kv_end   = surface2%knot_vector%v(size(surface2%knot_vector%v))
                u2_seed  = 0.0_rk
                v2_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
              case (4)
                kv_start = surface2%knot_vector%v(1)
                kv_end   = surface2%knot_vector%v(size(surface2%knot_vector%v))
                u2_seed  = 1.0_rk
                v2_seed  = (bnd_par(ib) - kv_start) / (kv_end - kv_start)
            end select

            u2_seed = max(0.0_rk, min(1.0_rk, u2_seed))
            v2_seed = max(0.0_rk, min(1.0_rk, v2_seed))
            u1_seed = bnd_uv(1, ib)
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

end module FLIES_core_inters_ss
