!
!####################################################################################################
!>@brief Module for blending multiple B-spline curves of identical structure into a surface.
!!@author Johannes Rieke
!!@description This module provides functionality to create B-spline surfaces by blending
!!            multiple curves that share the same knot vector and number of control points.
!!            The curves are stacked along the v-direction to form a surface.
!!
!!            Two main interfaces are provided:
!!
!!            1. **blend_curves_to_surface()** - Low-level blending routine
!!               - Requires all input curves to have identical knot vectors
!!               - Fastest performance (no preprocessing)
!!               - Use when curves are already compatible
!!
!!            2. **blend_curves_to_surface_auto()** - High-level wrapper (RECOMMENDED)
!!               - Automatically harmonizes curves with different knot vectors
!!               - Uses robust resampling approach for best quality
!!               - Simple, user-friendly interface
!!               - Use for general curve blending tasks
!!
!!            Inspired by SISL's s1538() and OpenCascade's GeomFill_ConstrainedFilling.
!!
!!@example
!!  ```fortran
!!  ! Simple example: blend 3 curves into a surface
!!  type(b_spline_curve)   :: curves(3)
!!  type(b_spline_surface) :: surface
!!
!!  ! Create curves (can have different knot vectors)
!!  call curves(1)%create(3, points1, rational=.false.)
!!  call curves(2)%create(3, points2, rational=.false.)
!!  call curves(3)%create(3, points3, rational=.false.)
!!
!!  ! Blend with automatic harmonization
!!  call blend_curves_to_surface_auto(curves, surface, &
!!                                     v_degree=1, verbose=.true.)
!!  ```
!####################################################################################################

module FLIES_blend_curves
  use FLIES_precision   , only: rk, eps
  use FLIES_core        , only: create_clamped_uniform_knot_vector
  use FLIES_core_curve  , only: b_spline_curve
  use FLIES_core_surface, only: b_spline_surface
  implicit none

  private

  public :: blend_curves_to_surface
  public :: blend_curves_to_surface_auto
  public :: validate_curves_compatibility

contains

  !####################################################################################################
  !>@brief Blends multiple B-spline curves with identical knot vectors and control point counts
  !!       into a single B-spline surface.
  !!
  !!@details This function takes an array of B-spline curves and stacks them along the v-direction
  !!         to create a B-spline surface. All input curves must have:
  !!         - The same degree
  !!         - The same number of control points
  !!         - The same knot vector
  !!         - The same dimensionality (2D or 3D)
  !!         - The same rationality (all rational or all non-rational)
  !!
  !!         The v-direction knot vector is generated as a uniform, clamped knot vector
  !!         based on the number of curves and the desired v-degree. If v_degree is not
  !!         specified, linear (degree 1) interpolation is used between curves.
  !!
  !!         This approach is inspired by:
  !!         - SISL's s1538(): Blending a set of curves into a surface
  !!         - OpenCascade's GeomFill API for creating ruled/lofted surfaces
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine blend_curves_to_surface(curves, surface, u_degree, v_degree)
    implicit none

    ! parameter
    type(b_spline_curve), intent(in)    :: curves(:)          !< array of b-spline curves to blend
    type(b_spline_surface), intent(out) :: surface            !< resulting b-spline surface
    integer, optional, intent(in)       :: u_degree           !< degree in u-direction (from curves, for validation)
    integer, optional, intent(in)       :: v_degree           !< degree in v-direction (between curves)

    ! locals
    integer :: i, j
    integer :: num_curves
    integer :: num_cpoints_u
    integer :: dimension
    integer :: u_deg, v_deg
    integer :: cpoint_rows

    ! *** Validation checks
    call validate_curves_compatibility(curves, num_curves, num_cpoints_u, dimension)

    ! *** Set degrees
    u_deg = curves(1)%degree
    if (present(u_degree)) then
      if (u_degree /= u_deg) then
        write(*,'("blend_curves_to_surface: Specified u_degree ",i4," does not match curve degree ",i4)') &
          u_degree, u_deg
        read(*,*)
        stop
      end if
    end if

    if (present(v_degree)) then
      v_deg = v_degree
      ! Check that v_degree is valid
      if (v_deg < 1) then
        write(*,'("blend_curves_to_surface: v_degree must be >= 1! Got ",i4)') v_deg
        read(*,*)
        stop
      end if
      if (v_deg >= num_curves) then
        write(*,'("blend_curves_to_surface: v_degree must be < number of curves! Got v_deg=",i4," num_curves=",i4)') &
          v_deg, num_curves
        read(*,*)
        stop
      end if
    else
      ! Default: linear interpolation between curves
      v_deg = 1
    end if

    ! *** Set surface properties
    surface%shape_type    = 2         ! 2 = surface
    surface%rational      = curves(1)%rational
    surface%dimension     = dimension
    surface%degree(1)     = u_deg
    surface%degree(2)     = v_deg
    surface%order(1)      = u_deg + 1
    surface%order(2)      = v_deg + 1
    surface%num_cpoints(1) = num_cpoints_u
    surface%num_cpoints(2) = num_curves
    surface%num_knots(1)   = curves(1)%num_knots
    surface%num_knots(2)   = num_curves + v_deg + 1

    ! *** Allocate and copy u-direction knot vector (identical to input curves)
    if (.not. allocated(curves(1)%knot_vector)) then
      write(*,'("blend_curves_to_surface ERROR: First curve has no knot vector allocated!")')
      write(*,'("  num_knots = ",i0)') curves(1)%num_knots
      read(*,*)
      stop
    end if

    if (surface%num_knots(1) <= 0) then
      write(*,'("blend_curves_to_surface ERROR: Invalid num_knots(1) = ",i0)') surface%num_knots(1)
      read(*,*)
      stop
    end if

    allocate(surface%knot_vector%u(surface%num_knots(1)))
    surface%knot_vector%u = curves(1)%knot_vector

    ! *** Create v-direction knot vector (uniform, clamped)
    allocate(surface%knot_vector%v(surface%num_knots(2)))
    surface%knot_vector%v = create_clamped_uniform_knot_vector(surface%num_knots(2), v_deg)

    ! *** Allocate and set parameter lists (needed for IGES export)
    allocate(surface%parameter_list%u(num_cpoints_u))
    allocate(surface%parameter_list%v(num_curves))

    ! Copy u-direction parameters from first curve (all curves have same parameters)
    if (allocated(curves(1)%parameter_list)) then
      surface%parameter_list%u = curves(1)%parameter_list
    else
      ! If not available, use Greville abscissae or uniform spacing
      do i = 1, num_cpoints_u
        surface%parameter_list%u(i) = real(i-1, rk) / real(num_cpoints_u-1, rk)
      end do
    end if

    ! V-direction parameters: uniform spacing from 0 to 1
    do i = 1, num_curves
      surface%parameter_list%v(i) = real(i-1, rk) / real(num_curves-1, rk)
    end do

    ! *** Allocate control points
    ! For rational curves, control points include weights: dimension+1 rows
    if (surface%rational) then
      cpoint_rows = dimension + 1
    else
      cpoint_rows = dimension
    end if
    allocate(surface%c_points(cpoint_rows, num_cpoints_u, num_curves))

    ! *** Copy control points from curves into surface
    ! Each curve becomes a "row" of control points in the v-direction
    do i = 1, num_curves
      do j = 1, num_cpoints_u
        surface%c_points(1:cpoint_rows, j, i) = curves(i)%c_points(1:cpoint_rows, j)
      end do
    end do

    return

  end subroutine blend_curves_to_surface


  !####################################################################################################
  !>@brief High-level wrapper for blending curves with automatic knot harmonization.
  !!
  !!@details This is a convenience wrapper that automatically harmonizes curves before blending.
  !!         It handles all the complexity of ensuring curves have compatible knot vectors,
  !!         so users don't need to manually harmonize curves before blending.
  !!
  !!         The harmonization process:
  !!         1. Evaluates all input curves at unified parameter values
  !!         2. Creates new curves from the resampled points with identical knot vectors
  !!         3. Blends the harmonized curves into a surface
  !!
  !!         This approach ensures:
  !!         - All curves have identical knot vectors
  !!         - Control points at same index represent corresponding geometric locations
  !!         - Surface blending is geometrically correct with minimal deviation
  !!
  !!         Use this routine when:
  !!         - Input curves have different knot vectors
  !!         - You want automatic handling of curve compatibility
  !!         - You need a simple, user-friendly interface
  !!
  !!         Use blend_curves_to_surface() directly when:
  !!         - You already know curves have identical knot vectors
  !!         - You need maximum performance (skip harmonization)
  !!         - You have pre-processed curves
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine blend_curves_to_surface_auto(curves, surface, v_degree, num_samples, verbose)
    implicit none

    ! parameters
    type(b_spline_curve)  , intent(inout)  :: curves(:)    !< Array of B-spline curves to blend (can have different knot vectors)
    type(b_spline_surface), intent(  out)  :: surface      !< Resulting B-spline surface
    integer, optional     , intent(in   )  :: v_degree     !< Optional: degree in v-direction (default: 1 for linear)
    integer, optional     , intent(in   )  :: num_samples  !< Optional: number of sample points for resampling (default: 101)
    logical, optional     , intent(in   )  :: verbose      !< Optional: print harmonization progress (default: .false.)

    ! locals
    integer :: n_samples, v_deg
    logical :: print_info

    ! Set default values
    if (present(num_samples)) then
      n_samples = num_samples
    else
      n_samples = 101  ! Default: high resolution for smooth representation
    end if

    if (present(v_degree)) then
      v_deg = v_degree
    else
      v_deg = 1  ! Default: linear interpolation between curves
    end if

    if (present(verbose)) then
      print_info = verbose
    else
      print_info = .false.
    end if

    ! Harmonize curves using resampling approach
    if (print_info) then
      write(*,'(A)') 'blend_curves_to_surface_auto: Harmonizing curves via resampling...'
      write(*,'(A,I0)') '  Number of curves:     ', size(curves)
      write(*,'(A,I0)') '  Resampling points:    ', n_samples
      write(*,'(A,I0)') '  Curve degree:         ', curves(1)%degree
      write(*,'(A,I0)') '  V-direction degree:   ', v_deg
    end if

    call harmonize_curves_by_resampling(curves, n_samples, print_info)

    if (print_info) then
      write(*,'(A)') '  Harmonization complete!'
      write(*,'(A)') 'blend_curves_to_surface_auto: Blending harmonized curves...'
    end if

    ! Now blend the harmonized curves
    call blend_curves_to_surface(curves, surface, v_degree=v_deg)

    if (print_info) then
      write(*,'(A)') '  Surface created successfully!'
    end if

  end subroutine blend_curves_to_surface_auto


  !####################################################################################################
  !>@brief Harmonizes curves by resampling at unified parameters and recreating with shared knot vector.
  !!
  !!@details This is the key insight for robust curve harmonization:
  !!         Instead of inserting knots into existing curves (which can accumulate error),
  !!         we resample all curves at the same parameter values and recreate them with
  !!         an identical knot vector. This ensures:
  !!         - All curves have exactly the same knot vector
  !!         - Control points at the same index represent corresponding geometric locations
  !!         - Surface blending is geometrically correct
  !!
  !!         Algorithm:
  !!         1. Create unified parameter distribution (uniform spacing)
  !!         2. Evaluate all input curves at these parameters
  !!         3. Create first curve from resampled points (establishes reference knot vector)
  !!         4. Recreate all other curves with the same knot vector and parameterization
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine harmonize_curves_by_resampling(curves, num_samples, verbose)
    implicit none

    ! parameters
    type(b_spline_curve), intent(inout) :: curves(:)    !< Array of curves to harmonize (modified in place)
    integer, intent(in)                 :: num_samples  !< Number of points to resample for each curve
    logical, intent(in)                 :: verbose      !< Print progress information

    ! locals
    integer :: i, j, num_curves, dimension, degree
    real(rk), allocatable :: unified_params(:)
    real(rk), allocatable :: resampled_points(:,:,:)
    real(rk), allocatable :: unified_knot_vector(:)
    real(rk), allocatable :: unified_parameter_list(:)
    real(rk) :: u_param

    num_curves = size(curves)
    dimension = curves(1)%dimension
    degree = curves(1)%degree

    ! Validate basic compatibility (degree, dimension, rationality must match)
    do i = 2, num_curves
      if (curves(i)%degree /= degree) then
        write(*,'("harmonize_curves_by_resampling ERROR: Curve ",I0," has degree ",I0,", expected ",I0)') &
          i, curves(i)%degree, degree
        stop
      end if
      if (curves(i)%dimension /= dimension) then
        write(*,'("harmonize_curves_by_resampling ERROR: Curve ",I0," has dimension ",I0,", expected ",I0)') &
          i, curves(i)%dimension, dimension
        stop
      end if
      if (curves(i)%rational .neqv. curves(1)%rational) then
        write(*,'("harmonize_curves_by_resampling ERROR: Curve ",I0," rationality mismatch")') i
        stop
      end if
    end do

    if (verbose) then
      write(*,'(A,I0,A,I0,A)') '    Resampling ', num_curves, ' curves at ', num_samples, ' unified parameters...'
    end if

    ! Step 1: Create unified parameter distribution (uniform)
    allocate(unified_params(num_samples))
    do i = 1, num_samples
      unified_params(i) = real(i - 1, rk) / real(num_samples - 1, rk)
    end do

    ! Step 2: Resample all curves at unified parameters
    allocate(resampled_points(dimension, num_samples, num_curves))
    do i = 1, num_curves
      do j = 1, num_samples
        u_param = unified_params(j)
        resampled_points(:, j, i) = curves(i)%evaluate(u_param)
      end do
    end do

    ! Step 3: Recreate first curve to establish unified knot vector
    if (allocated(curves(1)%knot_vector)) deallocate(curves(1)%knot_vector)
    if (allocated(curves(1)%parameter_list)) deallocate(curves(1)%parameter_list)
    if (allocated(curves(1)%c_points)) deallocate(curves(1)%c_points)

    call curves(1)%create(degree, resampled_points(:, :, 1), &
                          rational=curves(1)%rational, method='centripetal')

    ! Store unified knot vector and parameters
    allocate(unified_knot_vector(curves(1)%num_knots))
    allocate(unified_parameter_list(curves(1)%num_cpoints))
    unified_knot_vector = curves(1)%knot_vector
    unified_parameter_list = curves(1)%parameter_list

    if (verbose) then
      write(*,'(A,I0,A)') '    Unified knot vector has ', size(unified_knot_vector), ' knots'
      write(*,'(A,I0,A)') '    Each curve has ', curves(1)%num_cpoints, ' control points'
    end if

    ! Step 4: Recreate all other curves with unified knot vector
    do i = 2, num_curves
      ! Deallocate old curve data
      if (allocated(curves(i)%knot_vector)) deallocate(curves(i)%knot_vector)
      if (allocated(curves(i)%parameter_list)) deallocate(curves(i)%parameter_list)
      if (allocated(curves(i)%c_points)) deallocate(curves(i)%c_points)

      ! Initialize with resampled points
      call curves(i)%initialize(degree, .false., .false., resampled_points(:, :, i))

      ! Use unified knot vector and parameters
      allocate(curves(i)%knot_vector(size(unified_knot_vector)))
      allocate(curves(i)%parameter_list(size(unified_parameter_list)))
      curves(i)%knot_vector = unified_knot_vector
      curves(i)%parameter_list = unified_parameter_list
      curves(i)%num_knots = size(unified_knot_vector)

      ! Calculate control points with unified parameterization
      call curves(i)%calculate_control_points(resampled_points(:, :, i))
    end do

    ! Cleanup
    deallocate(unified_params)
    deallocate(resampled_points)
    deallocate(unified_knot_vector)
    deallocate(unified_parameter_list)

  end subroutine harmonize_curves_by_resampling


  !####################################################################################################
  !>@brief Validates that all curves in the array are compatible for blending.
  !!
  !!@details Checks that all curves have:
  !!         - Identical degree
  !!         - Identical number of control points
  !!         - Identical knot vectors (within tolerance)
  !!         - Identical dimension
  !!         - Identical rationality
  !!
  !!         Inspired by SISL's internal validation in s1538().
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine validate_curves_compatibility(curves, num_curves, num_cpoints_u, dimension)
    implicit none

    ! parameter
    type(b_spline_curve), intent(in)  :: curves(:)        !< array of curves to validate
    integer, intent(out)              :: num_curves       !< number of curves
    integer, intent(out)              :: num_cpoints_u    !< number of control points in u-direction
    integer, intent(out)              :: dimension        !< spatial dimension

    ! locals
    integer :: i
    logical :: is_rational

    ! Check minimum number of curves
    num_curves = size(curves)
    if (num_curves < 2) then
      write(*,'("validate_curves_compatibility: At least 2 curves are required! Got ",i4)') num_curves
      read(*,*)
      stop
    end if

    ! Extract properties from first curve
    num_cpoints_u = curves(1)%num_cpoints
    dimension     = curves(1)%dimension
    is_rational   = curves(1)%rational

    ! Validate all curves against first curve
    do i = 2, num_curves
      if (curves(i)%num_cpoints /= num_cpoints_u) then
        write(*,'("validate_curves_compatibility: Curve ",i4," has ",i4," control points, expected ",i4)') &
          i, curves(i)%num_cpoints, num_cpoints_u
        read(*,*)
        stop
      end if

      if (curves(i)%dimension /= dimension) then
        write(*,'("validate_curves_compatibility: Curve ",i4," has dimension ",i4,", expected ",i4)') &
          i, curves(i)%dimension, dimension
        read(*,*)
        stop
      end if

      if (curves(i)%degree /= curves(1)%degree) then
        write(*,'("validate_curves_compatibility: Curve ",i4," has degree ",i4,", expected ",i4)') &
          i, curves(i)%degree, curves(1)%degree
        read(*,*)
        stop
      end if

      if (curves(i)%num_knots /= curves(1)%num_knots) then
        write(*,'("validate_curves_compatibility: Curve ",i4," has ",i4," knots, expected ",i4)') &
          i, curves(i)%num_knots, curves(1)%num_knots
        read(*,*)
        stop
      end if

      if (.not. allocated(curves(i)%knot_vector) .or. .not. allocated(curves(1)%knot_vector)) then
        write(*,'("validate_curves_compatibility: Curve ",i4," or curve 1 has unallocated knot vector")') i
        read(*,*)
        stop
      end if

      if (.not. all(abs(curves(i)%knot_vector - curves(1)%knot_vector) < eps)) then
        write(*,'("validate_curves_compatibility: Curve ",i4," has different knot vector than curve 1")') i
        read(*,*)
        stop
      end if

      if (curves(i)%rational .neqv. is_rational) then
        write(*,'("validate_curves_compatibility: Curve ",i4," rationality differs from curve 1")') i
        read(*,*)
        stop
      end if
    end do

    return

  end subroutine validate_curves_compatibility

end module FLIES_blend_curves
