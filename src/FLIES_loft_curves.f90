!
!####################################################################################################
!>@brief Module for creating B-spline surfaces by lofting (skinning) through input curves.
!!@author Johannes Rieke
!!@description This module provides functionality to create B-spline surfaces by lofting through
!!            multiple input curves, following the same algorithmic approach used by
!!            OpenCASCADE's BRepOffsetAPI_ThruSections.
!!
!!            Two surface-creation modes are available, selected automatically:
!!
!!            Interpolation (default, v_num_cpoints == num_curves):
!!              The surface passes exactly through every input curve.  For each u-column the
!!              v-direction collocation system  N * P = Q  is solved directly (square system),
!!              which is numerically superior to the normal-equations approach.
!!
!!            Endpoint-pinned approximation (v_num_cpoints < num_curves):
!!              The first and last sections are interpolated exactly; intermediate sections
!!              are fitted by minimising the sum of squared deviations
!!              (Piegl & Tiller §9.4.1, Algorithm A9.9).
!!
!!            Common to both modes:
!!            - Two-phase curve harmonisation (resampling + LCM knot merge)
!!            - Centripetal v-parameterisation for natural inter-section spacing
!!            - Averaged v-knot vector (Piegl & Tiller §9.8)
!!            - U-knot vector inherited from harmonised curves (not recomputed to uniform)
!!            - Deviation reporting for quality assessment
!!
!####################################################################################################

module FLIES_loft_curves
  use FLIES_precision      , only: rk, eps
  use FLIES_core           , only: create_clamped_uniform_knot_vector, get_greville_from_knot_vector, &
                                   find_knot_span, compute_knot_vector_from_params
  use FLIES_core_curve     , only: b_spline_curve
  use FLIES_core_surface   , only: b_spline_surface
  use FLIES_aux_solve      , only: solve_linear_equation
  use FLIES_curve_refinement, only: harmonize_curves_by_resampling, harmonize_curves_by_lcm_knots
  implicit none

  private

  public :: loft_curves_to_surface
  public :: compute_curve_chord_lengths
  public :: compute_skinning_deviation
  public :: create_trailing_edge_surface

contains

  !####################################################################################################
  !>@brief Creates a B-spline surface by lofting through input curves.
  !!
  !!@details This subroutine creates a B-spline surface through multiple input curves.
  !!
  !!         Algorithm:
  !!         1. Harmonize input curves (ensure identical knot vectors via resampling)
  !!         2. Compute centripetal parameters in v-direction (cross-curve direction)
  !!         3. Create u-direction knot vector (along curves) - inherited from harmonized curves
  !!         4. Create v-direction knot vector based on centripetal parameterisation
  !!         5. Solve tensor-product system:
  !!            - For each u-column: collect control point data from all curves
  !!            - For each u-column: solve v-direction interpolation or approximation
  !!         6. Compute deviation statistics between input curves and fitted surface
  !!
  !!         Unlike blend_curves_to_surface which interpolates exactly, this method:
  !!         - Creates smoother surfaces by allowing small deviations
  !!         - Reduces control point count for more compact representation
  !!         - Better handles noisy or irregular input curves
  !!         - Provides explicit control over approximation quality
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine loft_curves_to_surface(curves, surface, &
                                     u_num_cpoints, v_num_cpoints, &
                                     u_degree, v_degree, &
                                     num_samples, &
                                     max_deviation, rms_deviation, &
                                     verbose)
    implicit none

    ! Parameters
    type(b_spline_curve)  , intent(inout)          :: curves(:)       !< Input B-spline curves; modified during harmonization
    type(b_spline_surface), intent(  out)          :: surface         !< Output approximated B-spline surface
    integer, optional     , intent(in   )          :: u_num_cpoints   !< Control points in u-direction (0 = auto, default: from curves)
    integer, optional     , intent(in   )          :: v_num_cpoints   !< Control points in v-direction (default: num_curves = exact interpolation)
    integer, optional     , intent(in   )          :: u_degree        !< Degree in u-direction (default: from curves)
    integer, optional     , intent(in   )          :: v_degree        !< Degree in v-direction (default: 3, cubic)
    integer, optional     , intent(in   )          :: num_samples     !< Resampling resolution for harmonization (default: 101)
    real(rk), optional    , intent(  out)          :: max_deviation   !< Maximum deviation between input curves and surface
    real(rk), optional    , intent(  out)          :: rms_deviation   !< RMS deviation between input curves and surface
    logical, optional     , intent(in   )          :: verbose         !< Print progress and deviation statistics (default: false)

    ! Locals
    integer :: num_curves, dimension
    integer :: u_ncp, v_ncp, u_deg, v_deg, n_samples
    logical :: print_info
    real(rk) :: max_dev, rms_dev
    type(b_spline_curve), allocatable :: all_curves(:)
    logical :: is_open_curve

    ! Validate input
    num_curves = size(curves)
    if (num_curves < 2) then
      write(*,'("loft_curves_to_surface ERROR: At least 2 curves required! Got ",I0)') num_curves
      stop
    end if

    dimension = curves(1)%dimension

    ! Set defaults
    if (present(num_samples)) then
      n_samples = num_samples
    else
      n_samples = 101
    end if

    if (present(verbose)) then
      print_info = verbose
    else
      print_info = .false.
    end if

    if (print_info) then
      write(*,'(A)') ''
      write(*,'(A)') '========================================'
      write(*,'(A)') ' SURFACE LOFTING'
      write(*,'(A)') '========================================'
      write(*,'(A)') ''
      write(*,'(A,I0)') '  Number of input curves:     ', num_curves
      write(*,'(A,I0)') '  Spatial dimension:          ', dimension
    end if

    ! Step 1: Harmonize curves.
    !   Phase A – resampling establishes the unified knot vector from a centripetal fit.
    !   Phase B – LCM harmonization merges the knot vectors of all curves (preserving
    !             every curve's features) and re-interpolates each curve at the Greville
    !             abscissae of the combined basis, matching the Lsurf algorithm from
    !             spline_tools.py.
    if (print_info) then
      write(*,'(A)') ''
      write(*,'(A)') '  Step 1: Harmonizing input curves...'
      write(*,'(A)') '    Phase A: Uniform resampling to establish unified knot vector...'
    end if
    call harmonize_curves_by_resampling(curves, n_samples, print_info)

    if (print_info) then
      write(*,'(A)') '    Phase B: LCM knot merge + Greville-site re-interpolation (Lsurf)...'
    end if
    call harmonize_curves_by_lcm_knots(curves, print_info)

    ! Step 1b: Check if curves are open
    is_open_curve = check_if_curve_open(curves(1))

    if (is_open_curve .and. print_info) then
      write(*,'(A)') ''
      write(*,'(A)') '  Note: Curves are open at trailing edge'
      write(*,'(A)') '        Surface will interpolate through curve sections'
    end if

    ! Use input curves directly without guide curves
    allocate(all_curves(num_curves))
    all_curves = curves

    ! Set degrees
    if (present(u_degree)) then
      u_deg = u_degree
    else
      u_deg = curves(1)%degree
    end if

    if (present(v_degree)) then
      v_deg = v_degree
      if (v_deg < 1) then
        write(*,'("loft_curves_to_surface ERROR: v_degree must be >= 1! Got ",I0)') v_deg
        stop
      end if
    else
      v_deg = 3  ! Cubic for smooth approximation
    end if

    ! Set control point counts
    if (present(u_num_cpoints)) then
      if (u_num_cpoints == 0) then
        ! Use full resolution from harmonized curves
        u_ncp = curves(1)%num_cpoints
      else
        u_ncp = u_num_cpoints
        if (u_ncp < u_deg + 1) then
          write(*,'("loft_curves_to_surface ERROR: u_num_cpoints must be >= u_degree+1!")')
          write(*,'("  Got u_num_cpoints=",I0,", u_degree=",I0)') u_ncp, u_deg
          stop
        end if
      end if
    else
      ! Default: use full resolution from curves for best fit
      u_ncp = curves(1)%num_cpoints
    end if

    if (present(v_num_cpoints)) then
      v_ncp = v_num_cpoints
      if (v_ncp < v_deg + 1) then
        write(*,'("loft_curves_to_surface ERROR: v_num_cpoints must be >= v_degree+1!")')
        write(*,'("  Got v_num_cpoints=",I0,", v_degree=",I0)') v_ncp, v_deg
        stop
      end if
      if (v_ncp > num_curves) then
        write(*,'("loft_curves_to_surface ERROR: v_num_cpoints must be <= num_curves!")')
        write(*,'("  Got v_num_cpoints=",I0,", num_curves=",I0)') v_ncp, num_curves
        stop
      end if
    else
      v_ncp = num_curves  ! Full interpolation in v-direction
    end if

    if (print_info) then
      write(*,'(A)') ''
      write(*,'(A)') '  Step 2: Setting up surface parameters...'
      write(*,'(A,I0)') '    U-direction degree:         ', u_deg
      write(*,'(A,I0)') '    U-direction control points: ', u_ncp
      write(*,'(A,I0)') '    V-direction degree:         ', v_deg
      write(*,'(A,I0)') '    V-direction control points: ', v_ncp
    end if

    ! Step 2: Create surface with approximation
    if (v_ncp == num_curves) then
      ! Full interpolation in v-direction (exact through curves)
      if (print_info) then
        write(*,'(A)') ''
        write(*,'(A)') '  Step 3: Computing interpolating surface (v-direction exact)...'
      end if
      call create_interpolating_surface(all_curves, surface, u_deg, v_deg, u_ncp, print_info)
    else
      ! Approximation in v-direction (fewer control points)
      if (print_info) then
        write(*,'(A)') ''
        write(*,'(A)') '  Step 3: Computing approximating surface (v-direction smoothed)...'
      end if
      call create_approximating_surface(all_curves, surface, u_deg, v_deg, u_ncp, v_ncp, print_info)
    end if

    ! Validate control points
    if (allocated(surface%c_points)) then
      if (any(isnan(surface%c_points)) .or. any(abs(surface%c_points) > 1.0e10_rk)) then
        write(*,'(A)') ''
        write(*,'(A)') '  ERROR: Surface control points contain invalid values (NaN or too large)!'
        write(*,'(A)') '  This indicates a problem in the least-squares solver.'
        stop
      end if
    end if

    ! Step 3: Compute deviation statistics (only for original curves, not guide curves)
    if (print_info) then
      write(*,'(A)') ''
      write(*,'(A)') '  Step 4: Computing deviation statistics...'
    end if

    ! Check if surface was properly created
    if (.not. allocated(surface%c_points)) then
      write(*,'(A)') '    WARNING: Surface control points not allocated!'
      max_dev = -1.0_rk
      rms_dev = -1.0_rk
    else if (.not. allocated(surface%knot_vector%u) .or. .not. allocated(surface%knot_vector%v)) then
      write(*,'(A)') '    WARNING: Surface knot vectors not allocated!'
      max_dev = -1.0_rk
      rms_dev = -1.0_rk
    else
      if (print_info) then
        write(*,'(A,2I6)') '    Surface degrees:       ', surface%degree
        write(*,'(A,2I6)') '    Surface control points:', surface%num_cpoints
        write(*,'(A,2I6)') '    Surface knots:         ', surface%num_knots
      end if
      ! Use only original curves for deviation computation
      call compute_skinning_deviation(curves, surface, max_dev, rms_dev, print_info)
    end if

    if (present(max_deviation)) max_deviation = max_dev
    if (present(rms_deviation)) rms_deviation = rms_dev

    if (allocated(all_curves) .and. size(all_curves) /= size(curves)) then
      deallocate(all_curves)
    end if

    if (print_info) then
      write(*,'(A)') ''
      write(*,'(A)') '========================================'
      write(*,'(A)') ' SURFACE LOFTING COMPLETED'
      write(*,'(A)') '========================================'
      write(*,'(A)') ''
    end if

  end subroutine loft_curves_to_surface


  !####################################################################################################
  !>@brief Creates surface that interpolates exactly through input curves in v-direction.
  !!
  !!@details Uses tensor-product approach:
  !!         - U-direction: may use approximation if u_ncp < num_cpoints_per_curve
  !!         - V-direction: exact interpolation (control points = curves)
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine create_interpolating_surface(curves, surface, u_deg, v_deg, u_ncp, verbose)
    implicit none

    ! Parameters
    type(b_spline_curve)  , intent(inout) :: curves(:)
    type(b_spline_surface), intent(  out) :: surface
    integer               , intent(in   ) :: u_deg, v_deg, u_ncp
    logical               , intent(in   ) :: verbose

    ! Locals
    integer :: num_curves, dimension, cpoint_rows
    integer :: i, j
    real(rk), allocatable :: v_params(:)
    real(rk), allocatable :: chord_lengths(:)
    real(rk), allocatable :: u_data(:,:,:)    !< u-direction data from each curve
    real(rk), allocatable :: v_strip(:,:)      !< v-direction strip for the interpolation solve

    num_curves = size(curves)
    dimension = curves(1)%dimension

    ! Initialize surface properties
    surface%shape_type     = 2
    surface%rational       = curves(1)%rational
    surface%dimension      = dimension
    surface%degree(1)      = u_deg
    surface%degree(2)      = v_deg
    surface%order(1)       = u_deg + 1
    surface%order(2)       = v_deg + 1
    surface%num_cpoints(1) = u_ncp
    surface%num_cpoints(2) = num_curves
    surface%num_knots(1)   = u_ncp + u_deg + 1
    surface%num_knots(2)   = num_curves + v_deg + 1

    ! U-direction knot vector (from harmonized curves, possibly adjusted for u_ncp)
    allocate(surface%knot_vector%u(surface%num_knots(1)))
    if (u_ncp == curves(1)%num_cpoints .and. u_deg == curves(1)%degree) then
      ! Use existing knot vector
      surface%knot_vector%u = curves(1)%knot_vector
    else
      ! Create new uniform knot vector for different control point count
      surface%knot_vector%u = create_clamped_uniform_knot_vector(surface%num_knots(1), u_deg)
    end if

    ! V-direction: centripetal parameterization
    call compute_curve_chord_lengths(curves, chord_lengths)
    allocate(v_params(num_curves))
    v_params(1) = 0.0_rk
    do i = 2, num_curves
      v_params(i) = v_params(i-1) + chord_lengths(i-1)
    end do
    if (v_params(num_curves) > eps) then
      v_params = v_params / v_params(num_curves)
    else
      do i = 1, num_curves
        v_params(i) = real(i-1, rk) / real(num_curves-1, rk)
      end do
    end if

    ! V-direction knot vector
    allocate(surface%knot_vector%v(surface%num_knots(2)))
    call compute_knot_vector_from_params(v_params, v_deg, surface%knot_vector%v)

    ! Allocate parameter lists
    allocate(surface%parameter_list%u(u_ncp))
    allocate(surface%parameter_list%v(num_curves))
    do i = 1, u_ncp
      surface%parameter_list%u(i) = real(i-1, rk) / real(u_ncp-1, rk)
    end do
    surface%parameter_list%v = v_params

    ! Allocate control points
    if (surface%rational) then
      cpoint_rows = dimension + 1
    else
      cpoint_rows = dimension
    end if
    allocate(surface%c_points(cpoint_rows, u_ncp, num_curves))

    ! Step 1: Collect u-direction control point data from each curve.
    !         For harmonized curves sharing the same u-knot vector the j-th control
    !         point of each curve corresponds to the same u-basis column, so the
    !         tensor-product solve in v gives a surface passing through the input curves.
    allocate(u_data(cpoint_rows, u_ncp, num_curves))
    if (u_ncp == curves(1)%num_cpoints) then
      do i = 1, num_curves
        u_data(:, :, i) = curves(i)%c_points
      end do
    else
      ! Approximate each curve with u_ncp control points on the surface u-basis
      do i = 1, num_curves
        call approximate_curve_control_points(curves(i), u_ncp, u_deg, u_data(:, :, i))
      end do
    end if

    ! Step 2: Solve v-direction interpolation for each u-column.
    allocate(v_strip(cpoint_rows, num_curves))
    do j = 1, u_ncp
      do i = 1, num_curves
        v_strip(:, i) = u_data(:, j, i)
      end do
      call approximate_points_1d(v_strip, v_params, num_curves, v_deg, &
                                  surface%knot_vector%v, surface%c_points(:, j, :))
    end do

    deallocate(v_params, chord_lengths, u_data, v_strip)

  end subroutine create_interpolating_surface


  !####################################################################################################
  !>@brief Creates surface that approximates input curves in both u and v directions.
  !!
  !!@details Uses least-squares approximation in v-direction when v_ncp < num_curves.
  !!         This creates smoother surfaces by fitting through data with minimal deviation.
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine create_approximating_surface(curves, surface, u_deg, v_deg, u_ncp, v_ncp, verbose)
    implicit none

    ! Parameters
    type(b_spline_curve)  , intent(inout) :: curves(:)
    type(b_spline_surface), intent(  out) :: surface
    integer               , intent(in   ) :: u_deg, v_deg, u_ncp, v_ncp
    logical               , intent(in   ) :: verbose

    ! Locals
    integer :: num_curves, dimension, cpoint_rows
    integer :: i, j
    real(rk), allocatable :: v_params(:)
    real(rk), allocatable :: chord_lengths(:)
    real(rk), allocatable :: data_points(:,:,:)
    real(rk), allocatable :: intermediate_points(:,:)

    num_curves = size(curves)
    dimension = curves(1)%dimension

    ! Initialize surface properties
    surface%shape_type     = 2
    surface%rational       = curves(1)%rational
    surface%dimension      = dimension
    surface%degree(1)      = u_deg
    surface%degree(2)      = v_deg
    surface%order(1)       = u_deg + 1
    surface%order(2)       = v_deg + 1
    surface%num_cpoints(1) = u_ncp
    surface%num_cpoints(2) = v_ncp
    surface%num_knots(1)   = u_ncp + u_deg + 1
    surface%num_knots(2)   = v_ncp + v_deg + 1

    ! U-direction knot vector: inherit from harmonized curves when possible,
    ! otherwise create a new uniform clamped knot vector.
    allocate(surface%knot_vector%u(surface%num_knots(1)))
    if (u_ncp == curves(1)%num_cpoints .and. u_deg == curves(1)%degree) then
      surface%knot_vector%u = curves(1)%knot_vector
    else
      surface%knot_vector%u = create_clamped_uniform_knot_vector(surface%num_knots(1), u_deg)
    end if

    ! V-direction: chord-length parameterization
    call compute_curve_chord_lengths(curves, chord_lengths)
    allocate(v_params(num_curves))
    v_params(1) = 0.0_rk
    do i = 2, num_curves
      v_params(i) = v_params(i-1) + chord_lengths(i-1)
    end do
    if (v_params(num_curves) > eps) then
      v_params = v_params / v_params(num_curves)
    else
      do i = 1, num_curves
        v_params(i) = real(i-1, rk) / real(num_curves-1, rk)
      end do
    end if

    ! V-direction knot vector
    allocate(surface%knot_vector%v(surface%num_knots(2)))
    call compute_knot_vector_from_params(v_params, v_deg, surface%knot_vector%v)

    ! Allocate parameter lists
    allocate(surface%parameter_list%u(u_ncp))
    allocate(surface%parameter_list%v(v_ncp))
    do i = 1, u_ncp
      surface%parameter_list%u(i) = real(i-1, rk) / real(u_ncp-1, rk)
    end do
    do i = 1, v_ncp
      surface%parameter_list%v(i) = real(i-1, rk) / real(v_ncp-1, rk)
    end do

    ! Allocate control points
    if (surface%rational) then
      cpoint_rows = dimension + 1
    else
      cpoint_rows = dimension
    end if
    allocate(surface%c_points(cpoint_rows, u_ncp, v_ncp))

    ! Extract data points from curves
    allocate(data_points(cpoint_rows, u_ncp, num_curves))
    do i = 1, num_curves
      if (u_ncp == curves(i)%num_cpoints) then
        data_points(:, :, i) = curves(i)%c_points(:, :)
      else
        call approximate_curve_control_points(curves(i), u_ncp, u_deg, data_points(:, :, i))
      end if
    end do

    ! Fit control points in v-direction for each u-position
    allocate(intermediate_points(cpoint_rows, num_curves))
    do j = 1, u_ncp
      do i = 1, num_curves
        intermediate_points(:, i) = data_points(:, j, i)
      end do

      ! Approximate this strip of points with v_ncp control points
      call approximate_points_1d(intermediate_points, v_params, v_ncp, v_deg, &
                                  surface%knot_vector%v, surface%c_points(:, j, :))
    end do

    deallocate(v_params, chord_lengths, data_points, intermediate_points)

  end subroutine create_approximating_surface


  !####################################################################################################
  !>@brief Computes centripetal parameter increments between consecutive curves for v-parameterisation.
  !!
  !!@details Represents each curve by the centroid of its control points and applies the
  !!         centripetal parameterisation (Piegl & Tiller §9.6) to the resulting point sequence.
  !!         The returned increments sum to 1 and are used directly as v-chord lengths by callers.
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine compute_curve_chord_lengths(curves, chord_lengths)
    use FLIES_parameterize, only: parameterize_curve_points
    implicit none

    ! Parameters
    type(b_spline_curve),  intent(in)  :: curves(:)
    real(rk), allocatable, intent(out) :: chord_lengths(:)

    ! Locals
    integer :: num_curves, ncp, dim, i
    real(rk), allocatable :: rep_points(:,:)   !< representative point per curve (centroid of control points)
    real(rk), allocatable :: v_params(:)

    num_curves = size(curves)
    ncp        = curves(1)%num_cpoints
    dim        = curves(1)%dimension

    ! Build one representative point per curve: centroid of its control points.
    ! Using the centroid gives a physically meaningful average position that
    ! reflects the overall location of each section in the lofting direction.
    allocate(rep_points(dim, num_curves))
    do i = 1, num_curves
      rep_points(:, i) = sum(curves(i)%c_points(1:dim, :), dim=2) / real(ncp, rk)
    end do

    ! Delegate to the project's own centripetal parameterisation routine (Piegl & Tiller §9.6).
    v_params = parameterize_curve_points(rep_points, method='centripetal')

    ! Return inter-parameter differences so the callers' accumulation loop
    ! reconstructs v_params and the normalization is a no-op.
    allocate(chord_lengths(num_curves - 1))
    do i = 1, num_curves - 1
      chord_lengths(i) = v_params(i+1) - v_params(i)
    end do

    deallocate(rep_points, v_params)

  end subroutine compute_curve_chord_lengths


  !####################################################################################################
  !>@brief Computes deviation statistics between input curves and approximated surface.
  !!
  !!@details Samples each input curve and evaluates surface at corresponding (u, v) parameters
  !!         where v is the parameter assigned to that curve during surface creation.
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine compute_skinning_deviation(curves, surface, max_deviation, rms_deviation, verbose)
    implicit none

    ! Parameters
    type(b_spline_curve)  , intent(in) :: curves(:)
    type(b_spline_surface), intent(in) :: surface
    real(rk)              , intent(out) :: max_deviation
    real(rk)              , intent(out) :: rms_deviation
    logical               , intent(in) :: verbose

    ! Locals
    integer, parameter :: num_samples_u = 50
    integer :: num_curves, i, j
    real(rk) :: u_param, v_param
    real(rk), allocatable :: curve_pt(:), surf_pt(:)
    real(rk) :: deviation, sum_dev, sum_sq_dev
    integer :: total_samples
    real(rk) :: max_dev_per_curve(size(curves))

    num_curves = size(curves)
    allocate(curve_pt(curves(1)%dimension))
    allocate(surf_pt(curves(1)%dimension))

    max_deviation = 0.0_rk
    sum_dev = 0.0_rk
    sum_sq_dev = 0.0_rk
    total_samples = 0
    max_dev_per_curve = 0.0_rk

    if (verbose) then
      write(*,'(A)') '    Computing deviations at curve v-parameters...'
      if (allocated(surface%parameter_list%v)) then
        write(*,'(A)') '      Surface v-parameters:'
        do i = 1, min(num_curves, size(surface%parameter_list%v))
          write(*,'(A,I0,A,F10.6)') '        Curve ', i, ': v = ', surface%parameter_list%v(i)
        end do
      end if
    end if

    ! For each input curve, check deviation along its entire length
    ! Use the ACTUAL v-parameter from the surface
    do i = 1, num_curves
      ! Get v-parameter from surface parameter list (this is what was actually used!)
      if (allocated(surface%parameter_list%v) .and. i <= size(surface%parameter_list%v)) then
        v_param = surface%parameter_list%v(i)
      else
        ! Fallback: uniform distribution
        v_param = real(i-1, rk) / real(num_curves-1, rk)
      end if

      if (verbose .and. (i == 1 .or. i == num_curves .or. i == (num_curves+1)/2)) then
        write(*,'(A,I0,A,F10.6)') '      Checking curve ', i, ' at v = ', v_param
      end if

      do j = 1, num_samples_u
        u_param = real(j-1, rk) / real(num_samples_u-1, rk)

        curve_pt = curves(i)%evaluate(u_param)
        surf_pt = surface%evaluate(u_param, v_param)

        deviation = sqrt(sum((curve_pt - surf_pt)**2))

        max_dev_per_curve(i) = max(max_dev_per_curve(i), deviation)
        max_deviation = max(max_deviation, deviation)
        sum_dev = sum_dev + deviation
        sum_sq_dev = sum_sq_dev + deviation**2
        total_samples = total_samples + 1
      end do

      if (verbose .and. (i == 1 .or. i == num_curves .or. i == (num_curves+1)/2)) then
        write(*,'(A,ES12.5)') '        Max deviation: ', max_dev_per_curve(i)
      end if
    end do

    rms_deviation = sqrt(sum_sq_dev / real(total_samples, rk))

    if (verbose) then
      write(*,'(A)') ''
      write(*,'(A)') '      Per-curve max deviations:'
      do i = 1, num_curves
        write(*,'(A,I0,A,ES12.5)') '        Curve ', i, ': ', max_dev_per_curve(i)
      end do
    end if

    if (verbose) then
      write(*,'(A)') ''
      write(*,'(A)') '    Deviation Statistics:'
      write(*,'(A,ES12.5)') '      Maximum deviation: ', max_deviation
      write(*,'(A,ES12.5)') '      RMS deviation:     ', rms_deviation
      write(*,'(A,ES12.5)') '      Average deviation: ', sum_dev / real(total_samples, rk)
      write(*,'(A,I0)')     '      Sample points:     ', total_samples
    end if

    deallocate(curve_pt, surf_pt)

  end subroutine compute_skinning_deviation


  !####################################################################################################
  !>@brief Approximates a curve with a different number of control points using least-squares.
  !!
  !!@details Evaluates the input curve at sample points and fits a new curve with the desired
  !!         number of control points. This is used to reduce control point count while
  !!         maintaining curve shape.
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine approximate_curve_control_points(curve_in, num_cp_out, degree_out, cpoints_out)
    implicit none

    ! Parameters
    type(b_spline_curve), intent(in)  :: curve_in          !< Input curve to approximate
    integer             , intent(in)  :: num_cp_out        !< Desired number of control points in output curve
    integer             , intent(in)  :: degree_out        !< Desired degree of output curve
    real(rk)            , intent(out) :: cpoints_out(:,:)  !< Output control points (dimension, num_cp_out)

    ! Locals
    integer, parameter :: num_samples = 50
    integer :: i, dimension
    real(rk) :: u_param
    real(rk), allocatable :: sample_points(:,:)
    type(b_spline_curve) :: temp_curve

    dimension = curve_in%dimension

    ! Sample the input curve
    allocate(sample_points(dimension, num_samples))
    do i = 1, num_samples
      u_param = real(i-1, rk) / real(num_samples-1, rk)
      sample_points(:, i) = curve_in%evaluate(u_param)
    end do

    ! Create new curve from samples
    call temp_curve%create(degree_out, sample_points, &
                           rational=curve_in%rational, method='centripetal')

    ! Copy control points
    if (num_cp_out == temp_curve%num_cpoints) then
      cpoints_out = temp_curve%c_points
    else
      ! Fallback: interpolate control points
      do i = 1, num_cp_out
        u_param = real(i-1, rk) / real(num_cp_out-1, rk)
        cpoints_out(:, i) = temp_curve%evaluate(u_param)
      end do
    end if

    deallocate(sample_points)

  end subroutine approximate_curve_control_points


  !####################################################################################################
  !>@brief Solves a 1D B-spline fitting problem: either exact interpolation or endpoint-pinned
  !!       least-squares approximation.
  !!
  !!@details Two paths, selected automatically by comparing num_cp with num_data_points:
  !!
  !!         Interpolation (num_cp == num_data):
  !!           Builds the square collocation matrix N and solves N * P = Q directly
  !!           (Piegl & Tiller §9.2.1).  Solving the square system is numerically superior
  !!           to the equivalent normal equations N^T*N * P = N^T*Q used in the old code.
  !!
  !!         Endpoint-pinned approximation (num_cp < num_data):
  !!           The first and last data points are interpolated exactly; interior points
  !!           are fitted in the least-squares sense (Piegl & Tiller §9.4.1, Algorithm A9.9).
  !!           1. Fix  P(:,1)      = Q(:,1)
  !!                   P(:,num_cp) = Q(:,num_data)
  !!           2. Build the interior sub-matrix N_hat = N(2:m, 2:n-1)
  !!           3. Compute reduced RHS  R_i = Q(:,i+1) - N(i+1,1)*Q(:,1)
  !!                                                  - N(i+1,n)*Q(:,num_data)
  !!           4. Solve  N_hat^T * N_hat * P_int = N_hat^T * R
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine approximate_points_1d(data_points, params, num_cp, degree, knot_vector, cpoints)
    use FLIES_core_basis_functions, only: BasisFunctionAllFO
    implicit none

    ! Parameters
    real(rk), intent(in)  :: data_points(:,:)    !< (dimension, num_data_points)
    real(rk), intent(in)  :: params(:)           !< Parameter values for data points
    integer , intent(in)  :: num_cp              !< Number of control points
    integer , intent(in)  :: degree              !< Curve degree
    real(rk), intent(in)  :: knot_vector(:)      !< Knot vector
    real(rk), intent(out) :: cpoints(:,:)        !< Output control points (dimension, num_cp)

    ! Locals
    integer :: num_data, dimension, i, j, k
    integer :: order, knot_span
    real(rk), allocatable :: N(:,:)              !< Full basis matrix (num_data x num_cp)
    real(rk), allocatable :: basis(:)
    real(rk), allocatable :: rhs(:,:)            !< Multi-column RHS for direct solve
    real(rk), allocatable :: N_hat(:,:)          !< Interior block of N (constrained approx.)
    real(rk), allocatable :: NtN(:,:)            !< N_hat^T * N_hat
    real(rk), allocatable :: R_int(:,:)          !< Reduced RHS after endpoint subtraction
    integer :: err

    num_data  = size(data_points, 2)
    dimension = size(data_points, 1)
    order     = degree + 1

    allocate(N(num_data, num_cp))
    allocate(basis(order))
    N = 0.0_rk

    ! Build full basis function matrix
    do i = 1, num_data
      knot_span = find_knot_span(params(i), degree, knot_vector)
      basis     = BasisFunctionAllFO(degree, knot_vector, knot_span, params(i))
      do j = 1, order
        k = knot_span - degree + j - 1
        if (k >= 1 .and. k <= num_cp) N(i, k) = basis(j)
      end do
    end do

    if (num_cp == num_data) then

      ! ---- Interpolation: solve N * P = Q directly (square system) ----
      allocate(rhs(num_data, dimension))
      rhs = transpose(data_points)
      call solve_linear_equation(N, b2=rhs, err=err)
      if (err /= 0) then
        write(*,'("approximate_points_1d: Interpolation solve failed (singular basis matrix)!")')
        cpoints = 0.0_rk
      else
        cpoints = transpose(rhs)
      end if
      deallocate(rhs)

    else

      ! ---- Endpoint-pinned least-squares (OCC ThruSections / Piegl & Tiller §9.4.1) ----
      ! Pin boundary control points to first and last data points, then solve
      ! a reduced normal-equations system for the interior control points.
      cpoints(:, 1)      = data_points(:, 1)
      cpoints(:, num_cp) = data_points(:, num_data)

      if (num_cp > 2 .and. num_data > 2) then
        allocate(N_hat(num_data-2, num_cp-2))
        allocate(R_int(num_data-2, dimension))
        allocate(NtN  (num_cp-2,   num_cp-2))
        allocate(rhs  (num_cp-2,   dimension))

        N_hat = N(2:num_data-1, 2:num_cp-1)

        ! Reduce RHS by subtracting fixed endpoint contributions
        do i = 1, num_data-2
          R_int(i, :) = data_points(:, i+1)            &
                      - N(i+1, 1)      * data_points(:, 1)        &
                      - N(i+1, num_cp) * data_points(:, num_data)
        end do

        NtN = matmul(transpose(N_hat), N_hat)
        rhs = matmul(transpose(N_hat), R_int)
        call solve_linear_equation(NtN, b2=rhs, err=err)
        if (err /= 0) then
          write(*,'("approximate_points_1d: Constrained approximation solve failed!")')
          ! Fallback: linear interpolation for interior control points
          do i = 2, num_cp-1
            cpoints(:, i) = data_points(:, 1) + real(i-1, rk) / real(num_cp-1, rk) &
                          * (data_points(:, num_data) - data_points(:, 1))
          end do
        else
          cpoints(:, 2:num_cp-1) = transpose(rhs)
        end if
        deallocate(N_hat, R_int, NtN, rhs)
      end if

    end if

    deallocate(N, basis)

  end subroutine approximate_points_1d


  !####################################################################################################
  !>@brief Checks if a curve is open (start and end points are not coincident).
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  function check_if_curve_open(curve) result(is_open)
    implicit none
    type(b_spline_curve), intent(in) :: curve
    logical :: is_open
    real(rk) :: start_pt(curve%dimension), end_pt(curve%dimension)
    real(rk) :: distance

    start_pt = curve%evaluate(0.0_rk)
    end_pt = curve%evaluate(1.0_rk)
    distance = sqrt(sum((end_pt - start_pt)**2))

    ! Curve is open if distance > tolerance
    is_open = (distance > 1.0e-6_rk)

  end function check_if_curve_open


  !####################################################################################################
  !>@brief Creates a trailing edge closure surface for open airfoil curves.
  !!
  !!@details For open curves (airfoils), this creates a ruled surface connecting the
  !!         upper and lower trailing edges. This surface can be used to close the
  !!         trailing edge gap.
  !!
  !!         Method:
  !!         1. Extract trailing edge curves (upper: t=0, lower: t=1)
  !!         2. Create a ruled surface between them (linear in u-direction)
  !!
  !!         This follows the standard CAD practice of creating separate surfaces
  !!         for boundaries rather than trying to incorporate them into the main surface.
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine create_trailing_edge_surface(input_curves, te_surface, verbose)
    implicit none
    type(b_spline_curve), intent(in)    :: input_curves(:)
    type(b_spline_surface), intent(out) :: te_surface
    logical, intent(in)                 :: verbose

    integer :: num_curves, dimension, i
    real(rk), allocatable :: upper_te_points(:,:), lower_te_points(:,:)
    type(b_spline_curve) :: upper_te_curve, lower_te_curve

    num_curves = size(input_curves)
    dimension = input_curves(1)%dimension

    if (dimension /= 3) then
      if (verbose) then
        write(*,'(A)') 'create_trailing_edge_surface: Requires 3D curves'
      end if
      return
    end if

    ! Extract trailing edge points from all curves
    allocate(upper_te_points(dimension, num_curves))
    allocate(lower_te_points(dimension, num_curves))

    do i = 1, num_curves
      upper_te_points(:, i) = input_curves(i)%evaluate(0.0_rk)  ! t=0: upper TE
      lower_te_points(:, i) = input_curves(i)%evaluate(1.0_rk)  ! t=1: lower TE
    end do

    ! Create trailing edge curves
    call upper_te_curve%create(min(2, num_curves-1), upper_te_points, rational=.false., method='chord')
    call lower_te_curve%create(min(2, num_curves-1), lower_te_points, rational=.false., method='chord')

    if (verbose) then
      write(*,'(A)') 'Created trailing edge surface (ruled)'
      write(*,'(A,F8.3,A,F8.3)') '  Span range: z = ', upper_te_points(3,1), ' to ', upper_te_points(3,num_curves)
    end if

    ! Create ruled surface between upper and lower TE curves
    ! This is a simple linear interpolation: u=0 -> upper, u=1 -> lower
    te_surface%shape_type = 2
    te_surface%rational = .false.
    te_surface%dimension = dimension
    te_surface%degree(1) = 1  ! Linear in u-direction (across TE)
    te_surface%degree(2) = min(2, num_curves-1)  ! Quadratic or less in v-direction (along span)
    te_surface%order(1) = 2
    te_surface%order(2) = te_surface%degree(2) + 1
    te_surface%num_cpoints(1) = 2  ! Two curves: upper and lower
    te_surface%num_cpoints(2) = upper_te_curve%num_cpoints
    te_surface%num_knots(1) = 4  ! [0,0,1,1] for linear
    te_surface%num_knots(2) = upper_te_curve%num_knots

    ! Allocate surface data
    allocate(te_surface%knot_vector%u(te_surface%num_knots(1)))
    allocate(te_surface%knot_vector%v(te_surface%num_knots(2)))
    allocate(te_surface%c_points(dimension, 2, te_surface%num_cpoints(2)))
    allocate(te_surface%parameter_list%u(2))
    allocate(te_surface%parameter_list%v(te_surface%num_cpoints(2)))

    ! U-direction: simple linear knot vector [0,0,1,1]
    te_surface%knot_vector%u = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
    te_surface%parameter_list%u = [0.0_rk, 1.0_rk]

    ! V-direction: copy from TE curves
    te_surface%knot_vector%v = upper_te_curve%knot_vector
    te_surface%parameter_list%v = upper_te_curve%parameter_list

    ! Control points: row 1 = upper TE, row 2 = lower TE
    te_surface%c_points(:, 1, :) = upper_te_curve%c_points
    te_surface%c_points(:, 2, :) = lower_te_curve%c_points

    deallocate(upper_te_points, lower_te_points)

  end subroutine create_trailing_edge_surface

end module FLIES_loft_curves
