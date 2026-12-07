
program example_offset_on_surface_from_plane
  use FLIES_precision            , only: rk
  use FLIES_core_curve           , only: b_spline_curve
  use FLIES_core_surface         , only: b_spline_surface, b_spline_plane
  use FLIES_core_inters_sp       , only: intersect_surface_plane, polyline_component_t
  use FLIES_loft_curves          , only: loft_curves_to_surface, create_trailing_edge_surface
  use FLIES_export               , only: export_to_iges
  use example_data               , only: generate_naca_airfoil, transform_airfoil, example_output_dir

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
  type(b_spline_plane)         :: reference_plane
  type(b_spline_curve)         :: ref_curve, offset_curve, temp_curve
  type(b_spline_curve), allocatable :: ref_curves(:)
  type(b_spline_surface)       :: blade_surface, blade_surface_SS, blade_surface_PS
  real(rk), allocatable        :: airfoil_coords(:,:)
  real(rk), allocatable        :: transformed_coords(:,:)
  real(rk), allocatable        :: te_upper(:,:), te_lower(:,:)
  real(rk), allocatable        :: start_pt(:), end_pt(:)
  real(rk)                     :: span_position
  real(rk)                     :: chord_length
  real(rk)                     :: twist
  real(rk)                     :: linear_factor
  real(rk)                     :: dist, para
  real(rk)                     :: offset
  integer                      :: i_section
  character(len=4)             :: naca_designation
  integer                      :: n_intersect
  integer                      :: status
  real(rk), allocatable        :: inter_points(:,:)
  real(rk), allocatable        :: inter_params(:,:)
  type(polyline_component_t), allocatable :: inter_comp(:)

  ! ============================================================================================
  ! Generate lofted surface from airfoil sections
  ! ============================================================================================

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
    else
      naca_designation = '0012'  ! NACA 0012
    end if

    ! Generate airfoil coordinates
    call generate_naca_airfoil(naca_designation, num_points_airfoil, airfoil_coords)

    ! test LE position
    call blade_curves_nontransformed(i_section)%create(curve_degree, airfoil_coords, &
                                         rational=.false., method='centripetal')
    start_pt = blade_curves_nontransformed(i_section)%evaluate(0.0_rk)
    end_pt = blade_curves_nontransformed(i_section)%evaluate(1.0_rk)
    call blade_curves_nontransformed(i_section)%maximum_distance((start_pt+end_pt)/2.0_rk, dist, para)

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

  ! Use lofting to create a surface from the blade curves
  call loft_curves_to_surface( curves = blade_curves, surface = blade_surface )

  ! split the surface into upper and lower parts
  call blade_surface%split(para = 0.5_rk, &
                           direction = "u", &
                           surface_left = blade_surface_SS, &
                           surface_right = blade_surface_PS)

  ! ============================================================================================
  ! Generate reference plane for offsetting the line
  ! ============================================================================================
  call reference_plane%create(reference_point = [0.3_rk, 0.0_rk, 2.5_rk], &
                              normal = [1.0_rk, 0.0_rk, 0.0_rk], &
                              dimensions = [1.0_rk, 2.0_rk])
  call export_to_iges(reference_plane, example_output_dir//'blade_surface_ref_plane')
  temp_curve = reference_plane%extract_curve(1.0_rk, 'u')
  call export_to_iges(temp_curve, example_output_dir//'blade_surface_ref_plane_u_one')


  ! ============================================================================================
  ! Intersect plane with surface to get intersection curve
  ! ============================================================================================
  call intersect_surface_plane( &
    surface               = blade_surface,   &
    plane                 = reference_plane, &
    inter_curves          = ref_curves,      &
    n_curves              = n_intersect,     &
    status                = status,          &
    consider_plane_bounds = .true.,          &
    inter_comp            = inter_comp,      &
    collocation           = .true.  )
  call export_to_iges(ref_curves(1), example_output_dir//'blade_surface_ref_curve_SSb')
  call export_to_iges(ref_curves(2), example_output_dir//'blade_surface_ref_curve_PSb')

  ! ============================================================================================
  ! Calculate the offset line from the reference uv-trace on the surface
  ! ============================================================================================
  offset = 0.1_rk
  call blade_surface%create_offset_line_from_uv(inter_comp(1)%uv, offset, offset_curve, inter_params)
  call export_to_iges(offset_curve, example_output_dir//'blade_surface_offset_curve_SS_TE')

  deallocate(inter_params)
  call blade_surface%create_offset_line_from_uv(inter_comp(1)%uv,-offset, offset_curve, inter_params)
  call export_to_iges(offset_curve, example_output_dir//'blade_surface_offset_curve_SS_LE')

  deallocate(inter_params)
  call blade_surface%create_offset_line_from_uv(inter_comp(2)%uv,-offset, offset_curve, inter_params)
  call export_to_iges(offset_curve, example_output_dir//'blade_surface_offset_curve_PS_TE')

  deallocate(inter_params)
  call blade_surface%create_offset_line_from_uv(inter_comp(2)%uv, offset, offset_curve, inter_params)
  call export_to_iges(offset_curve, example_output_dir//'blade_surface_offset_curve_PS_LE')



end program example_offset_on_surface_from_plane