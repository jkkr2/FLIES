!####################################################################################################
!>@brief Example demonstrating curve-plane intersection using FLIES_core_intersection module.
!!
!! This example shows:
!! 1. Creating a B-spline curve
!! 2. Defining a datum plane
!! 3. Finding intersection points
!! 4. Displaying results
!!
!!@author Johannes Rieke
!####################################################################################################
program example_intersection
  use FLIES_precision         , only: rk
  use example_data            , only: example_output_dir
  use FLIES_core_fitting      , only: b_spline_interpolation
  use FLIES_core_curve        , only: b_spline_curve
  use FLIES_core_surface      , only: b_spline_plane
  use FLIES_core_inters_cp    , only: intersect_curve_plane
  use FLIES_export            , only: export_to_iges_curve, export_to_iges_surface, &
                                      export_curve_points_to_vtk

  implicit none

  type(b_spline_curve)   :: curve
  type(b_spline_plane)   :: plane
  real(rk), allocatable  :: data_points(:,:)
  real(rk), allocatable  :: points(:,:)       ! Intersection points (3, n_intersect)
  real(rk), allocatable  :: par_curve(:)      ! Curve parameters (n_intersect)
  real(rk), allocatable  :: par_surface(:,:)  ! Surface parameters (2, n_intersect)
  integer                :: n_intersect, status
  integer                :: i, num_points, degree

  write(*,'(A)') '========================================='
  write(*,'(A)') 'FLIES Curve-Plane Intersection Example'
  write(*,'(A)') '========================================='
  write(*,*)

  ! ============================================================================
  ! Step 1: Create a simple 3D B-spline curve (helix-like shape)
  ! ============================================================================
  write(*,'(A)') 'Step 1: Creating B-spline curve...'

  num_points = 11
  degree = 3
  allocate(data_points(3, num_points))

  ! Create points along a helical path
  do i = 1, num_points
    data_points(1, i) = cos(real(i-1, rk) * 0.6_rk)  ! x
    data_points(2, i) = sin(real(i-1, rk) * 0.6_rk)  ! y
    data_points(3, i) = real(i-1, rk) * 0.3_rk       ! z
  end do

  ! Create cubic B-spline curve via interpolation
  call curve%create(curve_point_list=data_points, degree=degree)

  write(*,'(A,I0)') '  - Curve degree: ', curve%degree
  write(*,'(A,I0)') '  - Number of control points: ', curve%num_cpoints
  !write(*,*) curve%c_points
  !write(*,*)
  !write(*,*) curve%evaluate(0.0_rk)
  !write(*,*) curve%evaluate(0.5_rk)
  !write(*,*) curve%evaluate(1.0_rk)
  write(*,*)

  ! ============================================================================
  ! Step 2: Define a datum plane (horizontal plane at z = 1.5)
  ! ============================================================================
  write(*,'(A)') 'Step 2: Defining datum plane...'

  call plane%create(reference_point=[0.0_rk, 0.0_rk, 0.0_rk], &
                    normal=[0.0_rk, 1.0_rk, 0.0_rk], &
                    dimensions=[10.0_rk, 10.0_rk])

  write(*,'(A,3F10.4)') '  - Plane reference point: ', plane%reference_point()
  write(*,'(A,3F10.4)') '  - Plane normal: ', plane%normal()
  !write(*,'(A,2F10.4)') '  - Plane dimensions: ', plane%dimensions
  write(*,*)

  ! ============================================================================
  ! Step 3: Find intersection points
  ! ============================================================================
  write(*,'(A)') 'Step 3: Computing intersections...'

  call intersect_curve_plane(curve, plane, points, par_curve, par_surface, n_intersect, status, &
                             tolerance=1.0e-10_rk, &
                             max_iterations=50, &
                             num_subdivisions=100)

  write(*,'(A,I0)') '  - Status code: ', status
  write(*,'(A,I0)') '  - Number of intersections found: ', n_intersect
  write(*,*)

  ! ============================================================================
  ! Step 4: Display results
  ! ============================================================================
  if (n_intersect > 0) then
    write(*,'(A)') 'Step 4: Intersection details:'
    write(*,'(A)') '  ---------------------------------------------------------------'
    write(*,'(A)') '  | # | Parameter t | X coord | Y coord | Z coord | Distance  |'
    write(*,'(A)') '  ---------------------------------------------------------------'

    do i = 1, n_intersect
      write(*,'(A,I2,A,F11.6,A,F9.4,A,F9.4,A,F9.4,A,ES10.2,A)') &
        '  |', i, ' | ', &
        par_curve(i), ' | ', &
        points(1, i), ' | ', &
        points(2, i), ' | ', &
        points(3, i), ' | ', &
        abs(dot_product(plane%normal(), points(:, i) - plane%reference_point())), ' |'
    end do

    write(*,'(A)') '  ---------------------------------------------------------------'
    write(*,*)

    ! Verify that points are on the plane
    write(*,'(A)') '  Verification (distance to plane):'
    do i = 1, n_intersect
      write(*,'(A,I0,A,ES12.4)') '    Point ', i, ': ', &
        dot_product(plane%normal(), points(:, i) - plane%reference_point())
    end do
  else
    write(*,'(A)') 'No intersections found!'
  end if

  write(*,'(" - Exporting results to IGES format...")')
  call export_to_iges_curve([curve], example_output_dir//'example_cp_intersection_curve')
  call export_to_iges_surface([plane], example_output_dir//'example_cp_intersection_plane')

  write(*,'(" - Exporting discrete curve points to VTK format...")')
  call export_curve_points_to_vtk(curve, example_output_dir//'example_cp_intersection_curve_discrete', 100)

  write(*,*)
  write(*,'(A)') '========================================='
  write(*,'(A)') 'Example completed successfully!'
  write(*,'(A)') '========================================='

  ! Cleanup
  if (allocated(points)) deallocate(points)
  if (allocated(par_curve)) deallocate(par_curve)
  if (allocated(par_surface)) deallocate(par_surface)
  deallocate(data_points)

end program example_intersection
