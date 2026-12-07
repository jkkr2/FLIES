!>@brief Example demonstrating surface-surface intersection using FLIES_core_intersection module.
!!
!! This example shows:
!!   1. Creating a wavy B-spline surface from a structured grid (surface 1)
!!   2. Creating a flat bilinear B-spline patch that represents a tilted plane (surface 2)
!!      � identical geometry to the plane used in example_sp_intersection
!!   3. Finding the intersection curve via intersect_surface_surface
!!   4. Cross-validating against intersect_surface_plane on the same geometry
!!   5. Reporting residuals and the deviation between the two intersection curves
!!   6. Exporting all geometry to IGES and the intersection curve to VTK
!!
!! Plausibility rationale
!! ----------------------
!! When surface 2 is a flat (degree-1) bilinear patch coinciding with a datum plane,
!! intersect_surface_surface must reproduce the result of intersect_surface_plane within
!! the geometric tolerance.  Any large deviation between the two fitted curves indicates
!! a bug in the SSI pipeline.
!!
!! Verification checks:
!!   a) Each SSI seed point lies on surface 1 within geom_tol.
!!   b) Each SSI seed point lies on surface 2 within geom_tol.
!!   c) The fitted SSI curve, sampled at 200 equidistant parameters, satisfies (a) and (b).
!!   d) The SSI curve deviates from the SPI (surface-plane) curve by less than geom_tol
!!      at every sample point.
!!
!!@author Johannes Rieke
!!@version 0.1
!####################################################################################################
program example_ss_intersection
  use FLIES_precision         , only: rk
  use example_data            , only: get_example_data, example_output_dir
  use FLIES_core_curve        , only: b_spline_curve
  use FLIES_core_surface      , only: b_spline_surface, b_spline_plane
  use FLIES_core_inters_ss    , only: intersect_surface_surface
  use FLIES_core_inters_sp_old, only: intersect_surface_plane_old
  use FLIES_export            , only: export_to_iges_curve, export_to_iges_surface, &
                                      export_curve_points_to_vtk

  implicit none

  ! Surface 1 � wavy B-spline surface
  type(b_spline_surface)    :: surf1
  integer                   :: degree_s(2)
  real(rk), allocatable     :: surface_points(:,:,:)

  ! Surface 2 � flat bilinear patch (same geometry as the plane in example_sp_intersection)
  type(b_spline_plane)      :: my_plane
  ! b_spline_surface view of the flat patch, passed to intersect_surface_surface
  type(b_spline_surface)    :: surf2

  ! SSI results
  type(b_spline_curve)      :: ss_curve
  real(rk), allocatable     :: ss_points(:,:)      ! (3, n_ss)
  real(rk), allocatable     :: ss_par1(:,:)        ! (2, n_ss) � (u1,v1) on surf1
  real(rk), allocatable     :: ss_par2(:,:)        ! (2, n_ss) � (u2,v2) on surf2
  integer                   :: n_ss, status_ss

  ! SPI (surface-plane) reference results for cross-validation
  type(b_spline_curve)      :: sp_curve
  real(rk), allocatable     :: sp_points(:,:)
  real(rk), allocatable     :: sp_params(:,:)
  integer                   :: n_sp, status_sp

  ! Verification
  real(rk) :: pt(3), pt_sp(3), dist1, dist2
  real(rk) :: u1_near_ss, v1_near_ss     ! propagated closest-point guess for SSI loop on surf1
  real(rk) :: u1_near_sp, v1_near_sp     ! propagated closest-point guess for SPI loop on surf1
  real(rk) :: max_res_s1, max_res_s2
  real(rk) :: max_curve_s1, max_curve_s2, max_curve_sp_s1, max_curve_sp_s2
  real(rk) :: max_cross_dev
  real(rk) :: t_para
  integer  :: i, num_curve_samples, print_stride

  ! For closest-point search on curves (dense sampling)
  integer,  parameter :: N_CRV_SEARCH = 500
  real(rk) :: t_search, d_cand, d_min_ss, d_min_sp
  real(rk) :: worst_t_ss, worst_t_sp
  real(rk) :: worst_dev_ss, worst_dev_sp
  integer  :: k

  ! Export
  type(b_spline_surface), allocatable :: srf_array(:)

  write(*,'(A)') '============================================================'
  write(*,'(A)') 'FLIES Surface-Surface Intersection Example'
  write(*,'(A)') '============================================================'
  write(*,*)

  ! ==========================================================================
  ! Step 1: Create wavy B-spline surface (same as example_sp_intersection)
  ! ==========================================================================
  write(*,'(A)') 'Step 1: Creating wavy B-spline surface (surface 1)...'

  call get_example_data(example_surface=1, surface_points=surface_points, degree_s=degree_s)
  call surf1%create(degree=degree_s, grid_points=surface_points)

  write(*,'(A,2I4)')   '  - Degree (u,v):       ', surf1%degree
  write(*,'(A,2I4)')   '  - Control points:     ', surf1%num_cpoints
  write(*,'(A,F12.6)') '  - Area:               ', surf1%area()
  write(*,*)

  ! ==========================================================================
  ! Step 2: Create flat bilinear patch as surface 2
  !
  ! Use create_datum_plane to build the patch with the same reference point,
  ! normal and dimensions as in example_sp_intersection, then extract the
  ! underlying b_spline_surface for the SSI call.
  ! ==========================================================================
  write(*,'(A)') 'Step 2: Creating flat bilinear patch (surface 2)...'

  call my_plane%create( &
    reference_point = [10.0_rk, 5.0_rk, 1.0_rk], &
    normal          = [0.0_rk, 0.3_rk, 1.0_rk],   &
    dimensions      = [25.0_rk, 25.0_rk]          )

  surf2 = my_plane%b_spline_surface   ! extract base type � degree 1 bilinear patch

  write(*,'(A,2I4)')   '  - Degree (u,v):       ', surf2%degree
  write(*,'(A,2I4)')   '  - Control points:     ', surf2%num_cpoints
  write(*,'(A,3F8.4)') '  - Plane normal:       ', my_plane%normal()
  write(*,'(A,3F8.4)') '  - Reference point:    ', my_plane%reference_point()
  write(*,*)

  ! ==========================================================================
  ! Step 3: Surface-surface intersection
  ! ==========================================================================
  write(*,'(A)') 'Step 3: Computing surface-surface intersection...'
  write(*,'(A)') '  (coarse grid + minimum-norm Newton-Raphson + boundary edges)'

  call intersect_surface_surface( &
    surface1         = surf1,          &
    surface2         = surf2,          &
    inter_curve      = ss_curve,       &
    n_intersect      = n_ss,           &
    status           = status_ss,      &
    points           = ss_points,      &
    par_surface1     = ss_par1,        &
    par_surface2     = ss_par2,        &
    tolerance        = 1.0e-10_rk,     &
    max_iterations   = 50,             &
    num_subdivisions = 30,             &
    geom_tol         = 1.0e-6_rk      )

  write(*,'(A,I0)') '  - Status:             ', status_ss
  write(*,'(A,I0)') '  - Seed points found:  ', n_ss
  if (status_ss == 0 .and. n_ss >= 2) then
    write(*,'(A,I0)') '  - Curve degree:       ', ss_curve%degree
    write(*,'(A,I0)') '  - Curve ctrl points:  ', ss_curve%num_cpoints
  end if
  write(*,*)

  ! ==========================================================================
  ! Step 4: Reference result via surface-plane intersection (same geometry)
  ! ==========================================================================
  write(*,'(A)') 'Step 4: Computing reference result via surface-plane intersection...'

  call intersect_surface_plane_old( &
    surface          = surf1,          &
    plane            = my_plane,       &
    inter_curve      = sp_curve,       &
    n_intersect      = n_sp,           &
    status           = status_sp,      &
    points           = sp_points,      &
    par_surface      = sp_params,      &
    tolerance        = 1.0e-10_rk,     &
    max_iterations   = 50,             &
    num_subdivisions = 40,             &
    geom_tol         = 1.0e-6_rk      )

  write(*,'(A,I0)') '  - Status (reference): ', status_sp
  write(*,'(A,I0)') '  - Seed points found:  ', n_sp
  write(*,*)

  ! ==========================================================================
  ! Step 5: Seed-point residual report (SSI)
  ! ==========================================================================
  if (n_ss > 0) then
    write(*,'(A)') 'Step 5: SSI seed-point residuals:'
    write(*,'(A)') '  -----------------------------------------------------------------------'
    write(*,'(A)') '  |  # |  u1    |  v1    |  u2    |  v2    | Res S1   | Res S2   |'
    write(*,'(A)') '  -----------------------------------------------------------------------'

    max_res_s1 = 0.0_rk
    max_res_s2 = 0.0_rk

    do i = 1, n_ss
      pt = ss_points(:, i)

      ! Residual: distance from reported point to re-evaluated surface 1
      dist1 = sqrt(sum((pt - surf1%evaluate(ss_par1(1,i), ss_par1(2,i)))**2))

      ! Residual: distance from reported point to re-evaluated surface 2
      dist2 = sqrt(sum((pt - surf2%evaluate(ss_par2(1,i), ss_par2(2,i)))**2))

      max_res_s1 = max(max_res_s1, dist1)
      max_res_s2 = max(max_res_s2, dist2)

      write(*,'(A,I3,A,F7.4,A,F7.4,A,F7.4,A,F7.4,A,ES9.2,A,ES9.2,A)') &
        '  |', i,               ' |', &
        ss_par1(1,i),           ' |', &
        ss_par1(2,i),           ' |', &
        ss_par2(1,i),           ' |', &
        ss_par2(2,i),           ' |', &
        dist1,                  ' |', &
        dist2,                  ' |'
    end do

    write(*,'(A)') '  -----------------------------------------------------------------------'
    write(*,*)
    write(*,'(A,ES12.4)') '  Max residual on surface 1 (seed points): ', max_res_s1
    write(*,'(A,ES12.4)') '  Max residual on surface 2 (seed points): ', max_res_s2
    write(*,*)
  else
    write(*,'(A)') 'Step 5: No seed points � skipping residual report.'
    write(*,*)
  end if

  ! ==========================================================================
  ! Step 6: Dense per-sample comparison of the two curves
  !
  ! For each of num_curve_samples equidistant parameters t in [0,1]:
  !   - Evaluate both curves at t
  !   - Compute surface residuals for both (closest-point distance to surf1 and surf2)
  !   - Compute the closest point on the OTHER curve to detect geometric deviation
  !     (direct same-t comparison is not meaningful when chord-length
  !      parameterisations differ between SSI and SPI; the closest-point
  !      distance is the true geometric gap between the two curves)
  !   - Print a table row every print_stride samples to keep output readable
  !   - Track the worst-deviation sample for both directions for diagnosis
  ! ==========================================================================
  num_curve_samples = 200
  print_stride      = 20        ! print every 20th row ? 10 rows total

  if (status_ss == 0 .and. n_ss >= 2 .and. status_sp == 0 .and. n_sp >= 2) then

    write(*,'(A)') 'Step 6: Dense per-sample comparison: SSI curve vs SPI curve'
    write(*,'(A)') '  Note: "Dev to other curve" = closest-point distance to the other curve'
    write(*,'(A)') '        (geometric gap, not same-parameter distance).'
    write(*,*)
    write(*,'(A)') '  SSI curve samples (every 20th shown):'
    write(*,'(A)') '  -----------------------------------------------------------------------'
    write(*,'(A)') '  |   t  |    X     |    Y     |    Z     | ResS1    | ResS2    | DevSPI  |'
    write(*,'(A)') '  -----------------------------------------------------------------------'

    max_curve_s1  = 0.0_rk
    max_curve_s2  = 0.0_rk
    max_cross_dev = 0.0_rk
    worst_t_ss    = 0.0_rk
    worst_dev_ss  = 0.0_rk

    ! Initialise closest-point seed at start of SSI curve
    u1_near_ss = ss_par1(1, 1)
    v1_near_ss = ss_par1(2, 1)

    do i = 1, num_curve_samples
      t_para = real(i-1, rk) / real(num_curve_samples-1, rk)
      pt     = ss_curve%evaluate(t_para)

      ! Residual on surface 1: propagate (u,v) guess along the curve to stay
      ! near the true closest point and avoid convergence to a wrong local minimum
      call surf1%closest_point(pt, u1_near_ss, v1_near_ss, dist1)
      max_curve_s1 = max(max_curve_s1, dist1)

      ! Residual on surface 2: for the flat patch use the exact plane-distance
      ! formula � avoids the hard-coded (0.5,0.5) initial-guess problem entirely
      dist2 = abs(dot_product(my_plane%normal(), pt - my_plane%reference_point()))
      max_curve_s2 = max(max_curve_s2, dist2)

      ! Closest-point distance from this SSI sample to the SPI curve
      d_min_ss = huge(1.0_rk)
      do k = 0, N_CRV_SEARCH
        t_search = real(k, rk) / real(N_CRV_SEARCH, rk)
        pt_sp    = sp_curve%evaluate(t_search)
        d_cand   = sqrt(sum((pt - pt_sp)**2))
        if (d_cand < d_min_ss) d_min_ss = d_cand
      end do

      max_cross_dev = max(max_cross_dev, d_min_ss)
      if (d_min_ss > worst_dev_ss) then
        worst_dev_ss = d_min_ss
        worst_t_ss   = t_para
      end if

      if (mod(i-1, print_stride) == 0) then
        write(*,'(A,F6.4,A,F9.4,A,F9.4,A,F9.4,A,ES9.2,A,ES9.2,A,ES9.2,A)') &
          '  |', t_para,  ' |', pt(1), ' |', pt(2), ' |', pt(3), &
          ' |', dist1, ' |', dist2, ' |', d_min_ss, ' |'
      end if
    end do

    write(*,'(A)') '  -----------------------------------------------------------------------'
    write(*,*)
    write(*,'(A,ES12.4)') '  Max residual on surface 1 (SSI curve): ', max_curve_s1
    write(*,'(A,ES12.4)') '  Max residual on surface 2 (SSI curve): ', max_curve_s2
    write(*,'(A,ES12.4)') '  Max geometric gap SSI?SPI:             ', max_cross_dev
    write(*,'(A,F8.5)')   '  Worst-deviation parameter t (SSI):     ', worst_t_ss
    write(*,'(A,3F10.5)') '  Worst-deviation SSI point:             ', ss_curve%evaluate(worst_t_ss)
    write(*,*)

    ! --- Same table for SPI curve ---
    write(*,'(A)') '  SPI curve samples (every 20th shown):'
    write(*,'(A)') '  -----------------------------------------------------------------------'
    write(*,'(A)') '  |   t  |    X     |    Y     |    Z     | ResS1    | ResS2    | DevSSI  |'
    write(*,'(A)') '  -----------------------------------------------------------------------'

    max_curve_sp_s1 = 0.0_rk
    max_curve_sp_s2 = 0.0_rk
    worst_t_sp      = 0.0_rk
    worst_dev_sp    = 0.0_rk

    ! Initialise closest-point seed at start of SPI curve
    u1_near_sp = sp_params(1, 1)
    v1_near_sp = sp_params(2, 1)

    do i = 1, num_curve_samples
      t_para = real(i-1, rk) / real(num_curve_samples-1, rk)
      pt_sp  = sp_curve%evaluate(t_para)

      ! Residual on surface 1 (propagated initial guess)
      call surf1%closest_point(pt_sp, u1_near_sp, v1_near_sp, dist1)
      ! Residual on surface 2: exact plane distance
      dist2 = abs(dot_product(my_plane%normal(), pt_sp - my_plane%reference_point()))
      max_curve_sp_s1 = max(max_curve_sp_s1, dist1)
      max_curve_sp_s2 = max(max_curve_sp_s2, dist2)

      ! Closest-point distance from this SPI sample to the SSI curve
      d_min_sp = huge(1.0_rk)
      do k = 0, N_CRV_SEARCH
        t_search = real(k, rk) / real(N_CRV_SEARCH, rk)
        pt       = ss_curve%evaluate(t_search)
        d_cand   = sqrt(sum((pt_sp - pt)**2))
        if (d_cand < d_min_sp) d_min_sp = d_cand
      end do

      if (d_min_sp > worst_dev_sp) then
        worst_dev_sp = d_min_sp
        worst_t_sp   = t_para
      end if

      if (mod(i-1, print_stride) == 0) then
        write(*,'(A,F6.4,A,F9.4,A,F9.4,A,F9.4,A,ES9.2,A,ES9.2,A,ES9.2,A)') &
          '  |', t_para,   ' |', pt_sp(1), ' |', pt_sp(2), ' |', pt_sp(3), &
          ' |', dist1, ' |', dist2, ' |', d_min_sp, ' |'
      end if
    end do

    write(*,'(A)') '  -----------------------------------------------------------------------'
    write(*,*)
    write(*,'(A,ES12.4)') '  Max residual on surface 1 (SPI curve): ', max_curve_sp_s1
    write(*,'(A,ES12.4)') '  Max residual on surface 2 (SPI curve): ', max_curve_sp_s2
    write(*,'(A,F8.5)')   '  Worst-deviation parameter t (SPI):     ', worst_t_sp
    write(*,'(A,3F10.5)') '  Worst-deviation SPI point:             ', sp_curve%evaluate(worst_t_sp)
    write(*,*)

    ! --- Endpoint comparison ---
    write(*,'(A)') '  Endpoint comparison (absolute coordinates):'
    write(*,'(A,3F11.5)') '  SSI t=0: ', ss_curve%evaluate(0.0_rk)
    write(*,'(A,3F11.5)') '  SPI t=0: ', sp_curve%evaluate(0.0_rk)
    write(*,'(A,3F11.5)') '  SSI t=1: ', ss_curve%evaluate(1.0_rk)
    write(*,'(A,3F11.5)') '  SPI t=1: ', sp_curve%evaluate(1.0_rk)
    write(*,*)

  else if (status_ss == 0 .and. n_ss >= 2) then

    ! SSI only � no SPI reference available
    write(*,'(A)') 'Step 6: Verifying SSI curve (no SPI reference available)...'
    max_curve_s1 = 0.0_rk
    max_curve_s2 = 0.0_rk
    u1_near_ss = ss_par1(1, 1)
    v1_near_ss = ss_par1(2, 1)
    do i = 1, num_curve_samples
      t_para = real(i-1, rk) / real(num_curve_samples-1, rk)
      pt     = ss_curve%evaluate(t_para)
      call surf1%closest_point(pt, u1_near_ss, v1_near_ss, dist1)
      dist2 = abs(dot_product(my_plane%normal(), pt - my_plane%reference_point()))
      max_curve_s1 = max(max_curve_s1, dist1)
      max_curve_s2 = max(max_curve_s2, dist2)
    end do
    write(*,'(A,ES12.4)') '  Max residual on surface 1 (SSI curve): ', max_curve_s1
    write(*,'(A,ES12.4)') '  Max residual on surface 2 (SSI curve): ', max_curve_s2
    write(*,*)

  else
    write(*,'(A)') 'Step 6: Insufficient points � skipping curve comparison.'
    write(*,*)
  end if

  ! ==========================================================================
  ! Step 7: Export geometry
  ! ==========================================================================
  write(*,'(A)') 'Step 7: Exporting geometry...'

  allocate(srf_array(2))
  srf_array(1) = surf1
  srf_array(2) = surf2
  call export_to_iges_surface(srf_array, example_output_dir//'ss_intersection_geometry')
  write(*,'(A)') '  - Both surfaces exported to ss_intersection_geometry.iges'

  if (status_ss == 0 .and. n_ss >= 2) then
    call export_to_iges_curve([ss_curve], example_output_dir//'ss_intersection_curve')
    write(*,'(A)') '  - SSI intersection curve exported to ss_intersection_curve.iges'

    call export_curve_points_to_vtk(ss_curve, example_output_dir//'ss_intersection_curve_discrete', 200)
    write(*,'(A)') '  - SSI curve (discrete) exported to ss_intersection_curve_discrete.vtk'
  end if

  if (status_sp == 0 .and. n_sp >= 2) then
    call export_to_iges_curve([sp_curve], example_output_dir//'ss_intersection_curve_spi_reference')
    write(*,'(A)') '  - SPI reference curve exported to ss_intersection_curve_spi_reference.iges'

    call export_curve_points_to_vtk(sp_curve, example_output_dir//'ss_intersection_curve_spi_reference_discrete', 200)
    write(*,'(A)') '  - SPI reference curve (discrete) exported to ss_intersection_curve_spi_reference_discrete.vtk'
  end if

  write(*,*)
  write(*,'(A)') '============================================================'
  write(*,'(A)') 'Example completed.'
  write(*,'(A)') '============================================================'

  ! Cleanup
  if (allocated(ss_points))      deallocate(ss_points)
  if (allocated(ss_par1))        deallocate(ss_par1)
  if (allocated(ss_par2))        deallocate(ss_par2)
  if (allocated(sp_points))      deallocate(sp_points)
  if (allocated(sp_params))      deallocate(sp_params)
  if (allocated(surface_points)) deallocate(surface_points)
  if (allocated(srf_array))      deallocate(srf_array)

end program example_ss_intersection
