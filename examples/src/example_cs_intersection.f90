!>@brief Example demonstrating curve-surface intersection using FLIES_core_intersection module.
!!
!! This example shows:
!! 1. Creating a B-spline curve (helix-like path)
!! 2. Creating a B-spline surface (wavy surface)
!! 3. Finding intersection points between curve and surface
!! 4. Displaying results and verifying accuracy
!!
!!@author Johannes Rieke
!####################################################################################################
program example_cs_intersection
  use FLIES_precision         , only: rk
  use example_data            , only: example_output_dir
  use FLIES_core_fitting      , only: b_spline_interpolation
  use FLIES_core_surface      , only: b_spline_surface
  use FLIES_core_inters_cs    , only: intersect_curve_surface
  use FLIES_export            , only: export_to_iges_curve, export_to_iges_surface, &
                                      export_curve_points_to_vtk

  implicit none

  type(b_spline_interpolation) :: curve
  type(b_spline_surface)       :: surface
  real(rk), allocatable        :: curve_points(:,:)
  real(rk), allocatable        :: grid_points(:,:,:)
  real(rk), allocatable        :: intersection_pts(:,:)   ! (3, n_intersect)
  real(rk), allocatable        :: par_curve(:)            ! (n_intersect)
  real(rk), allocatable        :: par_surface(:,:)        ! (2, n_intersect)
  integer                      :: n_intersect, status
  integer                      :: i, j, num_curve_pts, degree_curve
  integer                      :: num_u, num_v, degree_u, degree_v
  real(rk)                     :: u_val, v_val
  real(rk)                     :: c_pt(3), s_pt(3), dist
  real(rk), parameter          :: pi = 3.14159265358979323846_rk

  write(*,'(A)') '====================================================='
  write(*,'(A)') 'FLIES Curve-Surface Intersection Example'
  write(*,'(A)') '====================================================='
  write(*,*)

  ! ============================================================================
  ! Step 1: Create a B-spline curve (helical path)
  ! ============================================================================
  write(*,'(A)') 'Step 1: Creating B-spline curve (helix)...'

  num_curve_pts = 13
  degree_curve = 3
  allocate(curve_points(3, num_curve_pts))

  ! Create helical curve that passes through z = 0 plane
  do i = 1, num_curve_pts
    u_val = real(i-1, rk) / real(num_curve_pts-1, rk) * 2.0_rk * pi
    curve_points(1, i) = 1.5_rk * cos(u_val)                ! x
    curve_points(2, i) = 1.5_rk * sin(u_val)                ! y
    curve_points(3, i) = 0.8_rk * u_val / (2.0_rk * pi) - 0.4_rk  ! z from -0.4 to 0.4
  end do

  ! Create cubic B-spline curve via interpolation
  call curve%interpolate(curve_point_list=curve_points, degree=degree_curve)

  write(*,'(A,I0)') '  - Curve degree: ', curve%degree
  write(*,'(A,I0)') '  - Number of control points: ', curve%num_cpoints
  write(*,'(A,3F10.4)') '  - Curve start point: ', curve%evaluate(0.0_rk)
  write(*,'(A,3F10.4)') '  - Curve end point:   ', curve%evaluate(1.0_rk)
  write(*,*)

  ! ============================================================================
  ! Step 2: Create a B-spline surface (wavy surface around z=0)
  ! ============================================================================
  write(*,'(A)') 'Step 2: Creating B-spline surface (wavy surface)...'

  num_u = 11
  num_v = 11
  degree_u = 3
  degree_v = 3
  allocate(grid_points(3, num_u, num_v))

  ! Create a wavy surface that undulates around z=0
  do j = 1, num_v
    v_val = real(j-1, rk) / real(num_v-1, rk)
    do i = 1, num_u
      u_val = real(i-1, rk) / real(num_u-1, rk)

      ! Map u,v to physical coordinates
      grid_points(1, i, j) = (u_val - 0.5_rk) * 4.0_rk  ! x from -2 to 2
      grid_points(2, i, j) = (v_val - 0.5_rk) * 4.0_rk  ! y from -2 to 2

      ! Wavy surface with z varying based on x,y position
      grid_points(3, i, j) = 0.15_rk * sin(2.0_rk * pi * u_val) * cos(2.0_rk * pi * v_val)
    end do
  end do

  ! Initialize and create the B-spline surface
  call surface%initialize(degree=[degree_u, degree_v], &
                          rational=.false., &
                          grid_points=grid_points)
  call surface%create_knots(grid_points=grid_points)
  call surface%calculate_control_points(grid_points=grid_points)

  write(*,'(A,2I4)') '  - Surface degree (u,v): ', surface%degree
  write(*,'(A,2I4)') '  - Number of control points (u,v): ', surface%num_cpoints
  write(*,*)

  ! ============================================================================
  ! Step 3: Find intersection points
  ! ============================================================================
  write(*,'(A)') 'Step 3: Computing curve-surface intersections...'
  write(*,'(A)') '  (Using Newton-Raphson method in 3D parameter space)'
  write(*,*)

  call intersect_curve_surface(curve, surface, &
                               intersection_pts, par_curve, par_surface, &
                               n_intersect, status, &
                               tolerance=1.0e-10_rk, &
                               max_iterations=50, &
                               num_subdivisions=200, &
                               geom_tol=1.0e-6_rk)

  write(*,'(A,I0)') '  - Status code: ', status
  write(*,'(A,I0)') '  - Number of intersections found: ', n_intersect
  write(*,*)

  ! ============================================================================
  ! Step 4: Display and verify results
  ! ============================================================================
  if (n_intersect > 0) then
    write(*,'(A)') 'Step 4: Intersection details:'
    write(*,'(A)') '  -------------------------------------------------------------------------'
    write(*,'(A)') '  | # | Param t | Param u | Param v | X coord | Y coord | Z coord | Dist |'
    write(*,'(A)') '  -------------------------------------------------------------------------'

    do i = 1, n_intersect
      ! Verify by computing curve and surface points
      c_pt = curve%evaluate(par_curve(i))
      s_pt = surface%evaluate(par_surface(1,i), par_surface(2,i))
      dist = sqrt(sum((c_pt - s_pt)**2))

      write(*,'(A,I2,A,F8.4,A,F8.4,A,F8.4,A,F8.4,A,F8.4,A,F8.4,A,ES9.2,A)') &
        '  |', i, ' |', &
        par_curve(i), ' |', &
        par_surface(1,i), ' |', &
        par_surface(2,i), ' |', &
        intersection_pts(1,i), ' |', &
        intersection_pts(2,i), ' |', &
        intersection_pts(3,i), ' |', &
        dist, ' |'
    end do

    write(*,'(A)') '  -------------------------------------------------------------------------'
    write(*,*)

    ! Verify that points lie on both curve and surface
    write(*,'(A)') '  Verification (distance between curve and surface at intersection):'
    do i = 1, n_intersect
      c_pt = curve%evaluate(par_curve(i))
      s_pt = surface%evaluate(par_surface(1,i), par_surface(2,i))
      dist = sqrt(sum((c_pt - s_pt)**2))
      write(*,'(A,I0,A,ES12.4)') '    Intersection ', i, ': distance = ', dist
    end do
    write(*,*)

    ! Additional verification: check if points from both evaluations match
    write(*,'(A)') '  Additional check (point coordinates from curve vs surface):'
    do i = 1, n_intersect
      c_pt = curve%evaluate(par_curve(i))
      s_pt = surface%evaluate(par_surface(1,i), par_surface(2,i))
      write(*,'(A,I0)') '    Intersection ', i
      write(*,'(A,3F12.6)') '      Curve point:   ', c_pt
      write(*,'(A,3F12.6)') '      Surface point: ', s_pt
      write(*,'(A,3ES12.4)') '      Difference:    ', c_pt - s_pt
    end do
  else
    write(*,'(A)') 'No intersections found!'
    write(*,'(A)') 'This might be expected if curve does not intersect the surface.'
  end if

  ! ============================================================================
  ! Step 5: Export results
  ! ============================================================================
  write(*,*)
  write(*,'(A)') 'Step 5: Exporting results...'

  write(*,'(A)') '  - Exporting curve to IGES format...'
  call export_to_iges_curve([curve], example_output_dir//'cs_intersection_curve')

  write(*,'(A)') '  - Exporting surface to IGES format...'
  call export_to_iges_surface([surface], example_output_dir//'cs_intersection_surface')

  write(*,'(A)') '  - Exporting discrete curve points to VTK format...'
  call export_curve_points_to_vtk(curve, example_output_dir//'cs_intersection_curve_discrete', 200)

  write(*,*)
  write(*,'(A)') '====================================================='
  write(*,'(A)') 'Example completed successfully!'
  write(*,'(A)') '====================================================='

  ! Cleanup
  if (allocated(intersection_pts)) deallocate(intersection_pts)
  if (allocated(par_curve)) deallocate(par_curve)
  if (allocated(par_surface)) deallocate(par_surface)
  deallocate(curve_points)
  deallocate(grid_points)

end program example_cs_intersection
