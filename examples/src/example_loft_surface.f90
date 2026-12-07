!####################################################################################################
!> Example program demonstrating surface creation by lofting through NACA airfoil curves.
!!
!! This example creates a blade-like surface by lofting through multiple
!! B-spline curves derived from NACA airfoil profiles. Unlike blending which interpolates
!! exactly, lofting uses least-squares approximation for smooth surface fitting.
!!
!! Demonstrates:
!! - Generation of NACA 0012 (symmetric) and NACA 2412 (cambered) airfoil points
!! - Scaling and positioning airfoils at different span locations
!! - Creating B-spline curves from airfoil coordinates
!! - Automatic curve harmonization
!! - Surface approximation with control over smoothness vs. accuracy
!! - Deviation analysis between input curves and approximated surface
!!
!! Inspired by:
!! - SISL's s1630(): Surface interpolation/approximation from curves
!! - OpenCascade's GeomAPI_PointsToBSplineSurface
!!
!! The resulting surface represents a simplified turbine or propeller blade with
!! smooth approximation that minimizes deviation from the input curves.
!####################################################################################################
program example_loft_surface
  use FLIES_precision      , only: rk
  use FLIES_core_curve     , only: b_spline_curve
  use FLIES_core_surface   , only: b_spline_surface
  use FLIES_loft_curves    , only: loft_curves_to_surface, create_trailing_edge_surface
  use FLIES_export         , only: export_to_iges
  use example_data         , only: generate_naca_airfoil, transform_airfoil, example_output_dir
  use ISO_FORTRAN_ENV      , only: OUTPUT_UNIT
  implicit none

  ! Parameters for blade geometry
  integer, parameter  :: num_sections = 5           !< Number of blade sections (airfoil curves)
  integer, parameter  :: num_points_airfoil = 51    !< Number of points per airfoil
  integer, parameter  :: curve_degree = 3           !< Degree for B-spline curves
  real(rk), parameter :: chord_root = 1.0_rk        !< Chord length at blade root
  real(rk), parameter :: chord_tip = 0.4_rk         !< Chord length at blade tip
  real(rk), parameter :: span_length = 5.0_rk       !< Total span length of blade
  real(rk), parameter :: twist_angle = 15.0_rk      !< Total twist from root to tip (degrees)

  ! Surface approximation parameters
  ! Set u_control_points = 0 to use full resolution from harmonized curves (recommended for best fit)
  integer, parameter  :: u_control_points = 0       !< Control points in u-direction (0 = use full from curves)
  integer, parameter  :: v_control_points = 5       !< Control points in v-direction (span-wise)
  integer, parameter  :: v_degree = 3               !< Degree in v-direction (cubic for smooth)

  ! Variables
  type(b_spline_curve)         :: blade_curves(num_sections)
  type(b_spline_curve)         :: blade_curves_nontransformed(num_sections)
  type(b_spline_curve), allocatable :: guide_curves_debug(:)
  type(b_spline_surface)       :: blade_surface
  type(b_spline_surface)       :: trailing_edge_surface
  real(rk), allocatable        :: airfoil_coords(:,:)
  real(rk), allocatable        :: transformed_coords(:,:)
  real(rk), allocatable        :: te_upper(:,:), te_lower(:,:)
  real(rk), allocatable        :: start_pt(:), end_pt(:)
  real(rk)                     :: span_position
  real(rk)                     :: chord_length
  real(rk)                     :: twist
  real(rk)                     :: linear_factor
  real(rk)                     :: max_deviation, rms_deviation
  real(rk)                     :: dist, para
  integer                      :: i_section
  character(len=4)             :: naca_designation
  logical                      :: curve_is_open

  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') '========================================'
  write(OUTPUT_UNIT, '(A)') ' BLADE SURFACE FROM LOFTING'
  write(OUTPUT_UNIT, '(A)') '========================================'
  write(OUTPUT_UNIT, '(A)') ''

  ! ============================================================================================
  ! Generate airfoil sections along the span
  ! ============================================================================================
  write(OUTPUT_UNIT, '(A)') 'Generating blade sections...'
  write(OUTPUT_UNIT, '(A)') ''

  allocate(start_pt(3), end_pt(3))
  do i_section = 1, num_sections

    ! Compute span position (0 = root, 1 = tip)
    linear_factor = real(i_section - 1, rk) / real(num_sections - 1, rk)
    span_position = linear_factor * span_length

    ! Linear taper: chord length decreases from root to tip
    chord_length = chord_root + linear_factor * (chord_tip - chord_root)

    ! Linear twist: twist angle increases from root to tip
    twist = linear_factor * twist_angle

    ! Select airfoil type based on position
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

    ! test LE position
    call blade_curves_nontransformed(i_section)%create(curve_degree, airfoil_coords, &
                                         rational=.false., method='centripetal')
    start_pt = blade_curves_nontransformed(i_section)%evaluate(0.0_rk)
    end_pt = blade_curves_nontransformed(i_section)%evaluate(1.0_rk)
    call blade_curves_nontransformed(i_section)%maximum_distance((start_pt+end_pt)/2.0_rk, dist, para)
    write(OUTPUT_UNIT, '(A,I0,A,3F10.5,A,3F10.5)') '  Section ', i_section, &
      ' LE point: ', blade_curves_nontransformed(i_section)%evaluate(para), &
      ' chord: ', norm2((start_pt+end_pt)/2.0_rk-blade_curves_nontransformed(i_section)%evaluate(para))

    ! Transform airfoil: scale, twist, and position in 3D space
    call transform_airfoil(airfoil_coords, chord_length, twist, span_position, transformed_coords)

    ! Create B-spline curve from transformed coordinates
    call blade_curves(i_section)%create(curve_degree, transformed_coords, &
                                         rational=.false., method='centripetal')

    ! Clean up
    deallocate(airfoil_coords)
    deallocate(transformed_coords)

  end do
  deallocate(start_pt, end_pt)

  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A,I0,A)') 'Successfully created ', num_sections, ' blade section curves.'
  write(OUTPUT_UNIT, '(A)') ''

  ! ============================================================================================
  ! Debug: Create and export guide curves separately for inspection
  ! ============================================================================================
  write(OUTPUT_UNIT, '(A)') 'Creating guide curves for debugging...'

  ! Check if curves are open
  curve_is_open = .false.
  do i_section = 1, num_sections
    curve_is_open = blade_curves(i_section)%is_open()
    if (curve_is_open) then
      exit
    end if
  end do

  allocate(start_pt(3), end_pt(3))
  if (curve_is_open) then
    write(OUTPUT_UNIT, '(A)') '  Curves are OPEN - creating guide curves at trailing edge'

    ! Create guide curves manually for export
    allocate(guide_curves_debug(2))
    allocate(te_upper(3, num_sections))
    allocate(te_lower(3, num_sections))

    do i_section = 1, num_sections
      te_upper(:, i_section) = blade_curves(i_section)%evaluate(0.0_rk)  ! Upper TE
      te_lower(:, i_section) = blade_curves(i_section)%evaluate(1.0_rk)  ! Lower TE
      write(OUTPUT_UNIT, '(A,I0,A,3F10.5)') '    Section ', i_section, ' TE upper: ', te_upper(:, i_section)
      write(OUTPUT_UNIT, '(A,I0,A,3F10.5)') '    Section ', i_section, ' TE lower: ', te_lower(:, i_section)
    end do

    call guide_curves_debug(1)%create(min(2, num_sections-1), te_upper, rational=.false., method='chord')
    call guide_curves_debug(2)%create(min(2, num_sections-1), te_lower, rational=.false., method='chord')

    call export_to_iges(guide_curves_debug, example_output_dir//'guide_curves_debug')
    write(OUTPUT_UNIT, '(A)') '  Exported guide curves to: '//example_output_dir//'guide_curves_debug.igs'

    deallocate(te_upper, te_lower, guide_curves_debug)
  else
    write(OUTPUT_UNIT, '(A)') '  Curves are CLOSED - no guide curves needed'
  end if
  deallocate(start_pt, end_pt)
  write(OUTPUT_UNIT, '(A)') ''

  ! ============================================================================================
  ! Create approximated surface by lofting through curves
  ! ============================================================================================
  write(OUTPUT_UNIT, '(A)') 'Creating approximated surface by lofting...'
  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') 'Surface parameters:'
  if (u_control_points == 0) then
    write(OUTPUT_UNIT, '(A)') '  U-direction control points: AUTO (use full from curves)'
  else
    write(OUTPUT_UNIT, '(A,I0)') '  U-direction control points: ', u_control_points
  end if
  write(OUTPUT_UNIT, '(A,I0)') '  V-direction control points: ', v_control_points
  write(OUTPUT_UNIT, '(A,I0)') '  V-direction degree:         ', v_degree
  write(OUTPUT_UNIT, '(A)') ''
  if (v_control_points == num_sections) then
    write(OUTPUT_UNIT, '(A)') 'Note: V-control points = number of curves -> exact interpolation in span direction.'
  else
    write(OUTPUT_UNIT, '(A)') 'Note: Fewer control points than curves creates smooth approximation.'
    write(OUTPUT_UNIT, '(A,I0,A,I0,A)') '      (', num_sections, ' input curves -> ', &
                                      v_control_points, ' v-control points)'
  end if
  if (u_control_points == 0) then
    write(OUTPUT_UNIT, '(A)') '      U-direction: full resolution preserved for accurate leading edge.'
  end if
  write(OUTPUT_UNIT, '(A)') ''

  ! Use lofting
  call loft_curves_to_surface( &
    curves = blade_curves, &
    surface = blade_surface, &
    u_num_cpoints = u_control_points, &
    v_num_cpoints = v_control_points, &
    u_degree = curve_degree, &
    v_degree = v_degree, &
    num_samples = 101, &
    max_deviation = max_deviation, &
    rms_deviation = rms_deviation, &
    verbose = .true. &
  )

  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') 'Blade surface created successfully!'
  write(OUTPUT_UNIT, '(A)') ''

  ! ============================================================================================
  ! Create trailing edge closure surface
  ! ============================================================================================
  if (curve_is_open) then
    write(OUTPUT_UNIT, '(A)') 'Creating trailing edge closure surface...'
    call create_trailing_edge_surface(blade_curves, trailing_edge_surface, verbose=.true.)
    write(OUTPUT_UNIT, '(A)') ''
  end if

  ! ============================================================================================
  ! Surface quality summary
  ! ============================================================================================
  write(OUTPUT_UNIT, '(A)') '========================================'
  write(OUTPUT_UNIT, '(A)') ' SURFACE QUALITY SUMMARY'
  write(OUTPUT_UNIT, '(A)') '========================================'
  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') 'Surface properties:'
  write(OUTPUT_UNIT, '(A,2I6)') '  Degrees (u,v):          ', blade_surface%degree
  write(OUTPUT_UNIT, '(A,2I6)') '  Control points (u,v):   ', blade_surface%num_cpoints
  write(OUTPUT_UNIT, '(A,2I6)') '  Knots (u,v):            ', blade_surface%num_knots
  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') 'Approximation quality:'
  write(OUTPUT_UNIT, '(A,ES12.5)') '  Maximum deviation:      ', max_deviation
  write(OUTPUT_UNIT, '(A,ES12.5)') '  RMS deviation:          ', rms_deviation
  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') 'Interpretation:'
  write(OUTPUT_UNIT, '(A)') '  - Small deviations indicate surface closely fits input curves'
  if (v_control_points == num_sections) then
    write(OUTPUT_UNIT, '(A)') '  - V-direction: exact interpolation through all input curves'
    write(OUTPUT_UNIT, '(A)') '  - U-direction: full resolution ? minimal approximation error'
  else
    write(OUTPUT_UNIT, '(A)') '  - V-direction: smooth approximation with reduced control points'
    write(OUTPUT_UNIT, '(A)') '  - Balance between smoothness and accuracy controlled by control point count'
  end if
  write(OUTPUT_UNIT, '(A)') ''

  ! ============================================================================================
  ! Export to IGES for visualization
  ! ============================================================================================
  write(OUTPUT_UNIT, '(A)') 'Exporting geometry to IGES format...'

  call export_to_iges(blade_curves, example_output_dir//'blade_sections_skin')
  call export_to_iges(blade_surface, example_output_dir//'blade_surface_skin')

  if (curve_is_open) then
    call export_to_iges(trailing_edge_surface, example_output_dir//'blade_te_surface_skin')
    write(OUTPUT_UNIT, '(A)') ''
    write(OUTPUT_UNIT, '(A)') 'Export complete:'
    write(OUTPUT_UNIT, '(A)') '  - '//example_output_dir//'blade_sections_skin.igs     (section curves)'
    write(OUTPUT_UNIT, '(A)') '  - '//example_output_dir//'blade_surface_skin.igs      (main surface)'
    write(OUTPUT_UNIT, '(A)') '  - '//example_output_dir//'blade_te_surface_skin.igs   (trailing edge closure)'
  else
    write(OUTPUT_UNIT, '(A)') ''
    write(OUTPUT_UNIT, '(A)') 'Export complete:'
    write(OUTPUT_UNIT, '(A)') '  - '//example_output_dir//'blade_sections_skin.igs  (section curves)'
    write(OUTPUT_UNIT, '(A)') '  - '//example_output_dir//'blade_surface_skin.igs   (skinned surface)'
  end if
  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') 'Open these files in a CAD viewer (e.g., FreeCAD) to visualize.'
  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') '========================================'
  write(OUTPUT_UNIT, '(A)') ' COMPARISON WITH BLENDING'
  write(OUTPUT_UNIT, '(A)') '========================================'
  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') 'Blending (example_blend_curve):'
  write(OUTPUT_UNIT, '(A)') '  - Interpolates exactly through all input curves'
  write(OUTPUT_UNIT, '(A)') '  - V-direction: linear or low-degree, control points = curves'
  write(OUTPUT_UNIT, '(A)') '  - Best for: exact curve representation, ruled surfaces'
  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') 'Skinning (this example):'
  write(OUTPUT_UNIT, '(A)') '  - Can interpolate (v_cp = curves) or approximate (v_cp < curves)'
  write(OUTPUT_UNIT, '(A)') '  - V-direction: smooth cubic, flexible control point count'
  write(OUTPUT_UNIT, '(A)') '  - U-direction: preserves full curve resolution for accuracy'
  write(OUTPUT_UNIT, '(A)') '  - Best for: smooth surfaces with flexible parameterization'
  write(OUTPUT_UNIT, '(A)') ''
  write(OUTPUT_UNIT, '(A)') '========================================'
  write(OUTPUT_UNIT, '(A)') ' SKINNING EXAMPLE COMPLETED'
  write(OUTPUT_UNIT, '(A)') '========================================'
  write(OUTPUT_UNIT, '(A)') ''

end program example_loft_surface
