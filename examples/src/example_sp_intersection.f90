!>@brief Example demonstrating surface-plane intersection using FLIES_core_intersection module.
!!
!! This example shows:
!!   1. Creating a wavy B-spline surface from a structured grid
!!   2. Creating a datum plane surface (tilted through the surface)
!!   3. Finding the intersection curve between surface and plane
!!   4. Reporting and verifying the quality of the result
!!   5. Exporting all geometry to IGES and the intersection curve to VTK
!!
!! The wavy surface is constructed so that the intersection locus forms a
!! non-trivial 3-D space curve, exercising the full subdivision + Newton
!! refinement pipeline of intersect_surface_plane.
!!
!! Verification checks:
!!   a) Each reported seed point lies on the plane within the geometric tolerance.
!!   b) Each reported seed point lies on the surface within the geometric tolerance.
!!   c) The fitted B-spline intersection curve, sampled at 200 equidistant
!!      parameter values, satisfies both residuals.
!!
!!@author Johannes Rieke
!!@version 0.1
!####################################################################################################
program example_sp_intersection
  use FLIES_precision         , only: rk
  use example_data            , only: get_example_data, example_output_dir
  use FLIES_core_curve        , only: b_spline_curve
  use FLIES_core_surface      , only: b_spline_surface, b_spline_plane
  use FLIES_core_inters_sp    , only: intersect_surface_plane, polyline_component_t
  use FLIES_export            , only: export_to_iges_curve, export_to_iges, &
                                      export_curve_points_to_vtk

  implicit none

  ! Surface geometry
  type(b_spline_surface)    :: my_surface
  integer                   :: degree_s(2)
  real(rk), allocatable     :: surface_points(:,:,:)

  ! Datum plane
  type(b_spline_plane)      :: my_plane_tmp

  ! Intersection results
  type(b_spline_curve)      :: inter_curve
  type(b_spline_curve), allocatable :: inter_curves(:)
  type(polyline_component_t), allocatable :: inter_comp(:)
  real(rk), allocatable     :: inter_points(:,:)   ! (3, n_intersect) - sorted
  real(rk), allocatable     :: inter_params(:,:)   ! (2, n_intersect) - (u,v) sorted
  integer                   :: n_intersect, n_curves, status

  ! Verification
  real(rk) :: pt(3), f_plane, f_surf
  real(rk) :: max_plane_res, max_surf_res
  real(rk) :: max_curve_plane_res, max_curve_surf_res
  real(rk) :: t_para, u_near, v_near, dist_near
  integer  :: i, num_curve_samples

  ! Export arrays
  type(b_spline_surface), allocatable :: srf_array(:)

  write(*,'(A)') '============================================================'
  write(*,'(A)') 'FLIES Surface-Plane Intersection Example'
  write(*,'(A)') '============================================================'
  write(*,*)

  ! ==========================================================================
  ! Step 1: Create a wavy B-spline surface
  ! ==========================================================================
  write(*,'(A)') 'Step 1: Creating wavy B-spline surface...'

  call get_example_data(example_surface=1, surface_points=surface_points, degree_s=degree_s)
  call my_surface%create(degree=degree_s, grid_points=surface_points)

  write(*,'(A,2I4)')    '  - Surface degree (u,v):            ', my_surface%degree
  write(*,'(A,2I4)')    '  - Control points (u,v):            ', my_surface%num_cpoints
  write(*,'(A,F12.6)')  '  - Surface area:                    ', my_surface%area()
  write(*,*)

  ! ==========================================================================
  ! Step 2: Create a tilted datum plane through the middle of the surface
  !
  ! The surface extent in x is roughly [0.58, 19.28], in y [2.04, 7.95],
  ! in z [0, 2].  A plane through the centroid (10, 5, 1) with a tilted
  ! normal produces a non-trivial, visually interesting intersection.
  ! ==========================================================================
  write(*,'(A)') 'Step 2: Creating datum plane (tilted through surface interior)...'

  call my_plane_tmp%create( &
    reference_point = [10.0_rk, 5.0_rk, 1.0_rk], &
    normal          = [0.0_rk, 0.3_rk, 1.0_rk],   &
    dimensions      = [25.0_rk, 25.0_rk]          )

  write(*,'(A,3F8.4)')  '  - Reference point: ', my_plane_tmp%reference_point()
  write(*,'(A,3F8.4)')  '  - Normal (unit):   ', my_plane_tmp%normal()
  !write(*,'(A,2F8.4)')  '  - Dimensions (u,v):',  my_plane_tmp%dimensions()
  write(*,*)

  ! ==========================================================================
  ! Step 3: Compute the surface-plane intersection
  ! ==========================================================================
  write(*,'(A)') 'Step 3: Computing surface-plane intersection...'
  write(*,'(A)') '  (bounding-box subdivision + Newton-Raphson refinement)'

  call intersect_surface_plane( &
    surface          = my_surface,        &
    plane            = my_plane_tmp,      &
    inter_curves     = inter_curves,      &
    n_curves         = n_curves,          &
    status           = status,            &
    tolerance        = 1.0e-10_rk,        &
    max_iterations   = 50,                &
    num_subdivisions = 40,                &
    geom_tol         = 1.0e-6_rk,         &
    inter_comp       = inter_comp         )

  n_intersect = 0
  if (allocated(inter_points)) deallocate(inter_points)
  if (allocated(inter_params)) deallocate(inter_params)

  if (status == 0 .and. n_curves >= 1 .and. allocated(inter_comp)) then
    inter_curve = inter_curves(1)
    n_intersect = inter_comp(1)%n
    allocate(inter_points(3, n_intersect))
    allocate(inter_params(2, n_intersect))
    inter_points = inter_comp(1)%pts
    inter_params = inter_comp(1)%uv
  else
    allocate(inter_points(3, 0))
    allocate(inter_params(2, 0))
  end if

  write(*,'(A,I0)') '  - Status:                 ', status
  write(*,'(A,I0)') '  - Seed points found:      ', n_intersect
  if (status == 0 .and. n_intersect >= 2) then
    write(*,'(A,I0)') '  - Curve degree:           ', inter_curve%degree
    write(*,'(A,I0)') '  - Curve control points:   ', inter_curve%num_cpoints
  end if
  write(*,*)

  ! ==========================================================================
  ! Step 4: Report and verify seed-point quality
  ! ==========================================================================
  if (n_intersect > 0) then

    write(*,'(A)') 'Step 4: Seed-point report and verification:'
    write(*,'(A)') '  -------------------------------------------------------------------'
    write(*,'(A)') '  |  # |    u     |    v     |    X     |    Y     |    Z     | Res |'
    write(*,'(A)') '  -------------------------------------------------------------------'

    max_plane_res = 0.0_rk
    max_surf_res  = 0.0_rk

    do i = 1, n_intersect
      ! residual on the plane
      pt      = inter_points(:, i)
      f_plane = dot_product(my_plane_tmp%normal(), pt - my_plane_tmp%reference_point())

      ! residual on the surface (distance from reported point to surface re-evaluation)
      f_surf  = sqrt(sum((pt - my_surface%evaluate(inter_params(1,i), inter_params(2,i)))**2))

      max_plane_res = max(max_plane_res, abs(f_plane))
      max_surf_res  = max(max_surf_res,  f_surf)

      write(*,'(A,I3,A,F9.5,A,F9.5,A,F9.4,A,F9.4,A,F9.4,A,ES8.1,A)') &
        '  |', i,                         ' |', &
        inter_params(1, i),               ' |', &
        inter_params(2, i),               ' |', &
        inter_points(1, i),               ' |', &
        inter_points(2, i),               ' |', &
        inter_points(3, i),               ' |', &
        max(abs(f_plane), f_surf),        ' |'
    end do

    write(*,'(A)') '  -------------------------------------------------------------------'
    write(*,*)
    write(*,'(A,ES12.4)') '  Max plane residual   (seed points): ', max_plane_res
    write(*,'(A,ES12.4)') '  Max surface residual (seed points): ', max_surf_res
    write(*,*)

  else
    write(*,'(A)') 'Step 4: No seed points found - skipping verification.'
    write(*,*)
  end if

  ! ==========================================================================
  ! Step 5: Verify the fitted B-spline intersection curve
  ! ==========================================================================
  if (status == 0 .and. n_intersect >= 2) then

    write(*,'(A)') 'Step 5: Verifying fitted intersection curve...'

    num_curve_samples   = 200
    max_curve_plane_res = 0.0_rk
    max_curve_surf_res  = 0.0_rk

    do i = 1, num_curve_samples
      t_para = real(i-1, rk) / real(num_curve_samples-1, rk)
      pt     = inter_curve%evaluate(t_para)

      ! residual on the plane
      f_plane = dot_product(my_plane_tmp%normal(), pt - my_plane_tmp%reference_point())
      max_curve_plane_res = max(max_curve_plane_res, abs(f_plane))

      ! closest point on the surface to assess surface residual
      u_near = 0.5_rk
      v_near = 0.5_rk
      call my_surface%closest_point(pt, u_near, v_near, dist_near)
      max_curve_surf_res = max(max_curve_surf_res, dist_near)
    end do

    write(*,'(A,I0,A)') '  (Sampled at ', num_curve_samples, ' equidistant curve parameters)'
    write(*,'(A,ES12.4)') '  Max plane residual   (curve samples): ', max_curve_plane_res
    write(*,'(A,ES12.4)') '  Max surface residual (curve samples): ', max_curve_surf_res
    write(*,*)

    write(*,'(A,3F10.5)') '  Curve start point: ', inter_curve%evaluate(0.0_rk)
    write(*,'(A,3F10.5)') '  Curve end   point: ', inter_curve%evaluate(1.0_rk)
    write(*,*)

  else
    write(*,'(A)') 'Step 5: Insufficient points for curve verification.'
    write(*,*)
  end if

  ! ==========================================================================
  ! Step 6: Export all geometry
  ! ==========================================================================
  write(*,'(A)') 'Step 6: Exporting geometry...'

  ! Export surface and plane together as an IGES surface file
  call export_to_iges(my_surface, example_output_dir//'sp_intersection_surface')
  call export_to_iges(my_plane_tmp, example_output_dir//'sp_intersection_plane')
  write(*,'(A)') '  - Surface + plane exported to sp_intersection_geometry.iges'

  ! Export intersection curve as IGES
  if (status == 0 .and. n_intersect >= 2) then
    call export_to_iges_curve([inter_curve], example_output_dir//'sp_intersection_curve')
    write(*,'(A)') '  - Intersection curve exported to sp_intersection_curve.iges'

    ! Export sampled curve points as VTK
    call export_curve_points_to_vtk(inter_curve, example_output_dir//'sp_intersection_curve_discrete', 200)
    write(*,'(A)') '  - Intersection curve (discrete) exported to sp_intersection_curve_discrete.vtk'
  end if

  write(*,*)
  write(*,'(A)') '============================================================'
  write(*,'(A)') 'Example completed.'
  write(*,'(A)') '============================================================'

  ! Cleanup
  if (allocated(inter_points)) deallocate(inter_points)
  if (allocated(inter_params)) deallocate(inter_params)
  if (allocated(inter_curves)) deallocate(inter_curves)
  if (allocated(inter_comp)) deallocate(inter_comp)
  if (allocated(surface_points)) deallocate(surface_points)
  if (allocated(srf_array)) deallocate(srf_array)

end program example_sp_intersection
