!####################################################################################################
!####################################################################################################
!> Example program demonstrating blade surface creation by blending NACA airfoil curves.
!!
!! This example creates a blade-like surface by blending multiple B-spline curves derived
!! from NACA airfoil profiles. It demonstrates:
!! - Generation of NACA 0012 (symmetric) airfoil points
!! - Generation of NACA 2412 (4-series cambered) airfoil points
!! - Scaling and positioning airfoils at different span locations
!! - Creating B-spline curves from the airfoil coordinates
!! - Automatic knot harmonization using blend_curves_to_surface_auto()
!! - Blending curves into a B-spline surface with the simplified wrapper
!!
!! The resulting surface represents a simplified turbine or propeller blade.
!!
!! @note This example uses the new blend_curves_to_surface_auto() wrapper which
!!       automatically handles knot harmonization. Users no longer need to manually
!!       ensure curves have identical knot vectors before blending.
!####################################################################################################
program example_blend_curve
  use FLIES_precision      , only: rk
  use FLIES_core_curve     , only: b_spline_curve
  use FLIES_core_surface   , only: b_spline_surface
  use FLIES_blend_curves   , only: blend_curves_to_surface_auto
  use FLIES_export         , only: export_to_iges_curve, export_to_iges_surface
  use ISO_FORTRAN_ENV      , only: OUTPUT_UNIT
  implicit none

  ! Parameters for blade geometry
  integer, parameter  :: num_sections = 5           !< Number of blade sections (airfoil curves)
  integer, parameter  :: num_points_airfoil = 51    !< Number of points per airfoil (must be odd for LE at middle)
  integer, parameter  :: curve_degree = 3           !< Degree for B-spline curves
  real(rk), parameter :: chord_root = 1.0_rk        !< Chord length at blade root
  real(rk), parameter :: chord_tip = 0.4_rk         !< Chord length at blade tip
  real(rk), parameter :: span_length = 5.0_rk       !< Total span length of blade
  real(rk), parameter :: twist_angle = 15.0_rk      !< Total twist from root to tip (degrees)

  ! Variables
  type(b_spline_curve)         :: blade_curves(num_sections)
  type(b_spline_surface)       :: blade_surface
  real(rk), allocatable        :: airfoil_coords(:,:)
  real(rk), allocatable        :: transformed_coords(:,:)
  real(rk)                     :: span_position
  real(rk)                     :: chord_length
  real(rk)                     :: twist
  real(rk)                     :: linear_factor
  integer                      :: i_section
  character(len=4)             :: naca_designation

  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') '========================================'
  write(OUTPUT_UNIT, '(A)') ' BLADE SURFACE FROM NACA AIRFOILS'
  write(OUTPUT_UNIT, '(A)') '========================================'
  write(OUTPUT_UNIT, '(A)') ''

  ! ============================================================================================
  ! Generate airfoil sections along the span
  ! ============================================================================================
  write(OUTPUT_UNIT, '(A)') 'Generating blade sections...'
  write(OUTPUT_UNIT, '(A)') ''

  do i_section = 1, num_sections

    ! Compute span position (0 = root, 1 = tip)
    linear_factor = real(i_section - 1, rk) / real(num_sections - 1, rk)
    span_position = linear_factor * span_length

    ! Linear taper: chord length decreases from root to tip
    chord_length = chord_root + linear_factor * (chord_tip - chord_root)

    ! Linear twist: twist angle increases from root to tip
    twist = linear_factor * twist_angle

    ! Select airfoil type based on position
    ! Root sections: NACA 2412 (cambered)
    ! Tip sections: NACA 0012 (symmetric)
    if (i_section <= num_sections / 2) then
      naca_designation = '2412'  ! NACA 2412
      write(OUTPUT_UNIT, '(A,I0,A,F6.3,A,F6.3,A,F6.2,A)') &
        '  Section ', i_section, ': NACA 2412 at span=', span_position, &
        ', chord=', chord_length, ', twist=', twist, ' deg'
    else
      naca_designation = '0012'  ! NACA 0012
      write(OUTPUT_UNIT, '(A,I0,A,F6.3,A,F6.3,A,F6.2,A)') &
        '  Section ', i_section, ': NACA 0012 at span=', span_position, &
        ', chord=', chord_length, ', twist=', twist, ' deg'
    end if

    ! Generate airfoil coordinates
    call generate_naca_airfoil(naca_designation, num_points_airfoil, airfoil_coords)

    ! Transform airfoil: scale, twist, and position in 3D space
    call transform_airfoil(airfoil_coords, chord_length, twist, span_position, transformed_coords)

    ! Create B-spline curve from transformed coordinates
    ! Note: Curves can have different knot vectors - harmonization will be automatic
    call blade_curves(i_section)%create(curve_degree, transformed_coords, &
                                         rational=.false., method='centripetal')

    ! Clean up
    deallocate(airfoil_coords)
    deallocate(transformed_coords)

  end do

  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A,I0,A)') 'Successfully created ', num_sections, ' blade section curves.'
  write(OUTPUT_UNIT, '(A)') ''

  ! ============================================================================================
  ! Blend curves into surface using automatic harmonization wrapper
  ! ============================================================================================
  write(OUTPUT_UNIT, '(A)') 'Blending curves into blade surface with automatic harmonization...'
  write(OUTPUT_UNIT, '(A)') ''

  ! Use the new high-level wrapper that handles harmonization automatically
  call blend_curves_to_surface_auto( &
    curves = blade_curves, &
    surface = blade_surface, &
    v_degree = 1, &           ! Linear interpolation for exact section matching
    num_samples = 101, &      ! High-resolution resampling
    verbose = .true. &        ! Print progress information
  )

  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') 'Blade surface created successfully!'
  write(OUTPUT_UNIT, '(A)') ''

  ! Debug output - check surface properties
  write(OUTPUT_UNIT, '(A)') 'Debug: Surface properties:'
  write(OUTPUT_UNIT, '(A,2I6)') '  num_knots = ', blade_surface%num_knots
  write(OUTPUT_UNIT, '(A,L1)') '  knot_vector%u allocated = ', allocated(blade_surface%knot_vector%u)
  write(OUTPUT_UNIT, '(A,L1)') '  knot_vector%v allocated = ', allocated(blade_surface%knot_vector%v)
  if (allocated(blade_surface%knot_vector%u)) then
    write(OUTPUT_UNIT, '(A,I6)') '  size(knot_vector%u) = ', size(blade_surface%knot_vector%u)
  end if
  if (allocated(blade_surface%knot_vector%v)) then
    write(OUTPUT_UNIT, '(A,I6)') '  size(knot_vector%v) = ', size(blade_surface%knot_vector%v)
  end if
  write(OUTPUT_UNIT, '(A)') ''

  ! ============================================================================================
  ! Quality check: Verify surface matches input curves
  ! ============================================================================================
  write(OUTPUT_UNIT, '(A)') 'Quality Check: Verifying surface accuracy...'
  write(OUTPUT_UNIT, '(A)') ''

  call verify_surface_curve_match(blade_curves, blade_surface, num_sections)

  write(OUTPUT_UNIT, '(A)') ''

  ! ============================================================================================
  ! Export to IGES for visualization
  ! ============================================================================================
  write(OUTPUT_UNIT, '(A)') 'Exporting geometry to IGES format...'

  call export_to_iges_curve(blade_curves, 'blade_sections')
  call export_to_iges_surface([blade_surface], 'blade_surface')

  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') 'Export complete:'
  write(OUTPUT_UNIT, '(A)') '  - blade_sections.igs  (section curves)'
  write(OUTPUT_UNIT, '(A)') '  - blade_surface.igs   (blended surface)'
  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') 'Open these files in a CAD viewer (e.g., FreeCAD) to visualize.'
  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') '========================================'
  write(OUTPUT_UNIT, '(A)') ' BLADE EXAMPLE COMPLETED SUCCESSFULLY'
  write(OUTPUT_UNIT, '(A)') '========================================'
  write(OUTPUT_UNIT, '(A)') ''

contains

  !##################################################################################################
  !> Verifies that the blended surface matches the input curves by comparing evaluated points.
  !!
  !! Samples points along each input curve and compares them to the corresponding points
  !! on the surface. Reports maximum deviation, RMS error, and average error.
  !##################################################################################################
  subroutine verify_surface_curve_match(curves, surface, num_curves)
    implicit none
    type(b_spline_curve), intent(in)   :: curves(:)     !< Array of input B-spline curves
    type(b_spline_surface), intent(in) :: surface       !< Blended B-spline surface
    integer, intent(in)                :: num_curves    !< Number of curves

    integer, parameter :: num_samples = 25  ! Sample points per curve
    integer :: i_curve, i_sample
    real(rk) :: u_param, v_param
    real(rk) :: curve_point(3), surface_point(3)
    real(rk) :: deviation, max_deviation, sum_deviation, sum_sq_deviation
    real(rk) :: rms_error, avg_error
    integer :: total_samples

    max_deviation = 0.0_rk
    sum_deviation = 0.0_rk
    sum_sq_deviation = 0.0_rk
    total_samples = 0

    write(OUTPUT_UNIT, '(A)') 'Checking deviation between input curves and blended surface...'
    write(OUTPUT_UNIT, '(A)') ''

    ! Check several curves (first, middle, last)
    do i_curve = 1, num_curves, max(1, (num_curves-1)/4)

      ! V-parameter for this curve (spanwise position)
      v_param = real(i_curve - 1, rk) / real(num_curves - 1, rk)

      write(OUTPUT_UNIT, '(A,I0,A,F6.3,A)') 'Curve ', i_curve, ' (v = ', v_param, '):'

      ! Sample along the curve in u-direction
      do i_sample = 1, num_samples
        u_param = real(i_sample - 1, rk) / real(num_samples - 1, rk)

        ! Evaluate curve at u
        curve_point = curves(i_curve)%evaluate(u_param)

        ! Evaluate surface at (u, v)
        surface_point = surface%evaluate(u_param, v_param)

        ! Compute deviation
        deviation = norm2(surface_point - curve_point)

        max_deviation = max(max_deviation, deviation)
        sum_deviation = sum_deviation + deviation
        sum_sq_deviation = sum_sq_deviation + deviation**2
        total_samples = total_samples + 1
      end do

      write(OUTPUT_UNIT, '(A,ES12.4)') '  Max deviation: ', max_deviation
    end do

    ! Compute statistics
    avg_error = sum_deviation / real(total_samples, rk)
    rms_error = sqrt(sum_sq_deviation / real(total_samples, rk))

    write(OUTPUT_UNIT, '(A)') ''
    write(OUTPUT_UNIT, '(A)') 'Overall Statistics:'
    write(OUTPUT_UNIT, '(A,ES12.4)') '  Maximum deviation:  ', max_deviation
    write(OUTPUT_UNIT, '(A,ES12.4)') '  Average deviation:  ', avg_error
    write(OUTPUT_UNIT, '(A,ES12.4)') '  RMS error:          ', rms_error
    write(OUTPUT_UNIT, '(A)') ''

    ! Assess quality
    if (max_deviation < 1.0e-10_rk) then
      write(OUTPUT_UNIT, '(A)') '? Excellent: Surface matches curves to machine precision'
    else if (max_deviation < 1.0e-6_rk) then
      write(OUTPUT_UNIT, '(A)') '? Good: Surface matches curves within tight tolerance'
    else if (max_deviation < 1.0e-3_rk) then
      write(OUTPUT_UNIT, '(A)') '? Warning: Noticeable deviation - check knot vector compatibility'
    else
      write(OUTPUT_UNIT, '(A)') '? Error: Large deviation detected - curves may not be compatible!'
      write(OUTPUT_UNIT, '(A)') '  Recommendation: Use harmonize_curve_knot_vectors() for better results'
    end if

  end subroutine verify_surface_curve_match

  !##################################################################################################
  !> Generates NACA 4-digit airfoil coordinates.
  !!
  !! Supports:
  !! - NACA 0012: symmetric (designation = '0012')
  !! - NACA 2412: cambered (designation = '2412')
  !!
  !! Points are generated from trailing edge, over upper surface, around leading edge,
  !! to lower surface, back to trailing edge. Uses cosine spacing for better resolution
  !! near leading and trailing edges.
  !##################################################################################################
  subroutine generate_naca_airfoil(naca_code, n_points, coords)
    implicit none
    character(len=*), intent(in)       :: naca_code  !< NACA 4-digit designation ('0012', '2412', etc.)
    integer, intent(in)                :: n_points   !< Number of points to generate (must be odd)
    real(rk), allocatable, intent(out) :: coords(:,:) !< Airfoil coordinates (3 x n_points): x, y, z=0

    integer  :: i, n_upper, n_lower
    real(rk) :: x, yt, yc, dyc_dx
    real(rk) :: theta
    real(rk) :: t_max          ! Maximum thickness (as fraction of chord)
    real(rk) :: m, p           ! Camber line parameters
    real(rk), allocatable :: x_upper(:), y_upper(:)
    real(rk), allocatable :: x_lower(:), y_lower(:)

    ! Parse NACA 4-digit code: MPXX where M=max camber (%), P=position (tenths), XX=thickness (%)
    if (len_trim(naca_code) == 4) then
      read(naca_code(1:1), '(I1)') i  ! Max camber in % chord
      m = real(i, rk) / 100.0_rk
      read(naca_code(2:2), '(I1)') i  ! Position of max camber in tenths of chord
      p = real(i, rk) / 10.0_rk
      read(naca_code(3:4), '(I2)') i  ! Max thickness in % chord
      t_max = real(i, rk) / 100.0_rk
    else
      write(OUTPUT_UNIT, '(A)') 'ERROR: Invalid NACA 4-digit code: ' // trim(naca_code)
      write(OUTPUT_UNIT, '(A)') '       Expected format: MPXX (e.g., 0012, 2412)'
      stop 1
    end if

    ! Number of points on upper and lower surfaces
    n_upper = (n_points + 1) / 2
    n_lower = n_upper

    allocate(x_upper(n_upper), y_upper(n_upper))
    allocate(x_lower(n_lower), y_lower(n_lower))

    ! Generate points using cosine spacing for better LE/TE resolution
    do i = 1, n_upper
      ! Cosine spacing: more points near leading edge (x=0) and trailing edge (x=1)
      theta = acos(1.0_rk - 2.0_rk * real(i - 1, rk) / real(n_upper - 1, rk))
      x = 0.5_rk * (1.0_rk - cos(theta))

      ! Thickness distribution (NACA 4-digit formula)
      yt = 5.0_rk * t_max * ( &
        0.2969_rk * sqrt(x) &
        - 0.1260_rk * x &
        - 0.3516_rk * x**2 &
        + 0.2843_rk * x**3 &
        - 0.1015_rk * x**4 &
      )

      ! Camber line and gradient
      if (x < p .and. p > 0.0_rk) then
        yc = (m / p**2) * (2.0_rk * p * x - x**2)
        dyc_dx = (2.0_rk * m / p**2) * (p - x)
      else if (p > 0.0_rk) then
        yc = (m / (1.0_rk - p)**2) * ((1.0_rk - 2.0_rk * p) + 2.0_rk * p * x - x**2)
        dyc_dx = (2.0_rk * m / (1.0_rk - p)**2) * (p - x)
      else
        yc = 0.0_rk
        dyc_dx = 0.0_rk
      end if

      ! Angle of camber line
      theta = atan(dyc_dx)

      ! Upper and lower surface coordinates
      x_upper(i) = x - yt * sin(theta)
      y_upper(i) = yc + yt * cos(theta)

      x_lower(i) = x + yt * sin(theta)
      y_lower(i) = yc - yt * cos(theta)
    end do

    ! Assemble complete airfoil: TE(upper) -> LE -> TE(lower)
    allocate(coords(3, n_points))
    coords(3, :) = 0.0_rk  ! All points in z=0 plane

    ! Upper surface: from TE to LE (reverse order)
    do i = 1, n_upper
      coords(1, i) = x_upper(n_upper - i + 1)
      coords(2, i) = y_upper(n_upper - i + 1)
    end do

    ! Lower surface: from LE to TE (skip first point to avoid duplicate at LE)
    do i = 2, n_lower
      coords(1, n_upper + i - 1) = x_lower(i)
      coords(2, n_upper + i - 1) = y_lower(i)
    end do

    deallocate(x_upper, y_upper, x_lower, y_lower)

  end subroutine generate_naca_airfoil


  !##################################################################################################
  !> Transforms 2D airfoil coordinates to 3D blade section.
  !!
  !! Applies:
  !! 1. Scaling: chord length scaling
  !! 2. Rotation: twist about quarter-chord point
  !! 3. Translation: positioning along span
  !##################################################################################################
  subroutine transform_airfoil(coords_2d, chord, twist_deg, span_pos, coords_3d)
    implicit none
    real(rk), intent(in)               :: coords_2d(:,:) !< Original 2D airfoil coordinates (3 x n)
    real(rk), intent(in)               :: chord          !< Desired chord length
    real(rk), intent(in)               :: twist_deg      !< Twist angle in degrees (positive = nose up)
    real(rk), intent(in)               :: span_pos       !< Spanwise position (z-coordinate)
    real(rk), allocatable, intent(out) :: coords_3d(:,:) !< Transformed 3D coordinates (3 x n)

    integer  :: i, n_pts
    real(rk) :: twist_rad
    real(rk) :: cos_twist, sin_twist
    real(rk) :: x_qc, y_qc  ! Quarter-chord point (rotation center)
    real(rk) :: x_rot, y_rot

    n_pts = size(coords_2d, 2)
    allocate(coords_3d(3, n_pts))

    ! Convert twist angle to radians
    twist_rad = twist_deg * acos(-1.0_rk) / 180.0_rk
    cos_twist = cos(twist_rad)
    sin_twist = sin(twist_rad)

    ! Quarter-chord point (rotation center)
    x_qc = 0.25_rk * chord
    y_qc = 0.0_rk

    do i = 1, n_pts
      ! Scale to desired chord
      x_rot = coords_2d(1, i) * chord
      y_rot = coords_2d(2, i) * chord

      ! Rotate about quarter-chord
      x_rot = x_rot - x_qc
      y_rot = y_rot - y_qc

      coords_3d(1, i) = x_qc + x_rot * cos_twist - y_rot * sin_twist
      coords_3d(2, i) = y_qc + x_rot * sin_twist + y_rot * cos_twist

      ! Position along span (z-axis)
      coords_3d(3, i) = span_pos
    end do

  end subroutine transform_airfoil

end program example_blend_curve
