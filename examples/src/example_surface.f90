!####################################################################################################
!>@brief Example code for surface creation.
!>@author Johannes Rieke
!####################################################################################################
program example_surface
  use FLIES_precision, only: rk
  use example_data          , only : get_example_data, example_output_dir
  use FLIES_core_curve      , only : b_spline_curve
  use FLIES_core_surface    , only : b_spline_surface, b_spline_plane
  use FLIES_export          , only : export_to_iges_curve, export_to_iges_surface

  implicit none

  ! Variables
  integer                   :: degree_s(2)
  real(rk)                  :: point(3)
  real(rk)                  :: distance_result, para_result
  real(rk), allocatable     :: surface_points(:,:,:)
  real(rk), allocatable     :: eval_points(:,:,:)

  type(b_spline_curve)                 :: my_u_curve, curve_1, curve_2
  class(b_spline_surface), allocatable :: my_surface, surface_left, surface_right
  type(b_spline_plane)                 :: my_datum_plane_temp
  class(b_spline_surface), allocatable :: my_datum_plane
  class(b_spline_surface), allocatable :: surface_array(:)

  write(*,'("B-Spline Surface example")')
  write(*,'("------------------------")')

  !
  !> Get example data for surface creation
  call get_example_data(example_surface=1, surface_points=surface_points, degree_s=degree_s)

  !
  !> Create a bspline surface approximation of the given grid points and split it in u direction at parameter 0.2.
  allocate(b_spline_surface :: my_surface)
  call my_surface%create(degree=degree_s, grid_points=surface_points)

  !
  !> Calculate the surface area of the created surface.
  write(*,"(A,F0.6)") 'Surface area: ', my_surface%area()

  !
  !> Split the surface into two surfaces and keep the original.
  allocate(b_spline_surface :: surface_left)
  allocate(b_spline_surface :: surface_right)
  call my_surface%split(para=0.2_rk, direction='u', surface_left = surface_left, surface_right = surface_right)

  !
  !> Extract the u curve at parameter 0.2 and calculate the smallest distance from a point to the curve.
  my_u_curve = my_surface%extract_curve(para=0.2_rk, direction='v')

  !
  !> Calculate the smallest distance from a point to the curve and the corresponding parameter value on the curve.
  call my_u_curve%smallest_distance([10.0_rk,10.0_rk,0.0_rk], distance = distance_result, para = para_result)
  write(*,"(A,F0.6)") 'Smallest distance from point [10,10,0] to extracted curve: ', distance_result
  write(*,"(A,F0.6)") 'at parameter: ', para_result

  !
  !> Split the u curve at parameter 0.2 and keep the original.
  call my_u_curve%split(para=0.2_rk, curve_left = curve_1, curve_right = curve_2)

  !
  !> Create a datum plane patch with given point, normal and dimensions.
  call my_datum_plane_temp%create(reference_point=[10.0_rk, 8.0_rk, 0.0_rk], normal=[0.0_rk, 0.0_rk, 1.0_rk], dimensions=[20.0_rk, 20.0_rk])
  allocate(my_datum_plane, source=my_datum_plane_temp) ! here we convert the datum plane to a class(b_spline_surface) object

  !
  !> Export the curves and surfaces to IGES format for visualization in CAD software.
  !  All surfaces are now class(b_spline_surface), so array constructor works
  call export_to_iges_curve([my_u_curve, curve_1, curve_2], example_output_dir//'example_surface_curves')
  allocate(surface_array(4))
  surface_array = [my_surface, surface_left, surface_right, my_datum_plane]
  call export_to_iges_surface(surface_array, example_output_dir//'example_surface_surface')

  !
  !> Evaluate the surface at a given parameter pair and evaluate multiple points at once.
  point = my_surface%evaluate(para_u = 0.2_rk, para_v = 0.5_rk)
  eval_points = my_surface%evaluate(para_u = [0.2_rk, 0.3_rk], para_v = [0.5_rk, 0.6_rk])

  !
  ! ### use python plotter for visualization
  !block
  !  use pyplot_module
  !  type(pyplot) :: plt1  !! pytplot handler
  !  integer, parameter    :: nres = 1025 !201        !< resolution of discrete result points
  !  integer               :: i
  !  real(rk), allocatable :: res_pts(:,:)
  !  real(rk) :: para
  !  character(len=200) :: t_order
  !  character(len=200) :: t_knot_vector
  !  character(len=400) :: title
  !  character(len=12), parameter :: plt_filename = 'surface_test'
  !
  !  allocate(res_pts(3,nres))
  !  do i = 1, nres
  !    para = real(i-1,rk)/real(nres-1,rk)
  !    res_pts(1:3,i) = my_u_curve%evaluate(para)
  !  end do
  !
  !  i = size(my_u_curve%knot_vector,dim=1)
  !  write(t_knot_vector,'(F6.3,*(";",F6.3))') my_u_curve%knot_vector(1), my_u_curve%knot_vector(2:i)
  !  write(t_order,'(i0.2)') my_u_curve%order
  !  title = 'Plot of b-spline for knot vector$=['//trim(t_knot_vector)//']$ \n with order '//t_order
  !  call plt1%initialize(grid=.true.,xlabel='x dim',figsize=[15,10],&
  !                      title='plot spline points and control points',legend=.true.,axis_equal=.true.,mplot3d=.true.)
  !  call plt1%add_3d_plot(surface_points   (1,:,1),surface_points   (2,:,1),surface_points   (3,:,1) ,label='surface points1',linestyle='g-+',markersize=4,linewidth=1)
  !  call plt1%add_3d_plot(surface_points   (1,:,2),surface_points   (2,:,2),surface_points   (3,:,2) ,label='surface points2',linestyle='g-+',markersize=4,linewidth=1)
  !  call plt1%add_3d_plot(surface_points   (1,:,3),surface_points   (2,:,3),surface_points   (3,:,3) ,label='surface points3',linestyle='g-+',markersize=4,linewidth=1)
  !  call plt1%add_3d_plot(eval_points   (1,:,1),eval_points   (2,:,1),eval_points   (3,:,1) ,label='eval points1',linestyle='y-+',markersize=4,linewidth=0)
  !  call plt1%add_3d_plot(eval_points   (1,:,2),eval_points   (2,:,2),eval_points   (3,:,2) ,label='eval points2',linestyle='y-+',markersize=4,linewidth=0)
  !  call plt1%add_3d_plot(res_pts            (1,:),res_pts            (2,:),res_pts            (3,:) ,label='spline xy'  ,linestyle='b-o',markersize=0,linewidth=1)
  !  call plt1%add_3d_plot(my_u_curve%c_points(1,:),my_u_curve%c_points(2,:),my_u_curve%c_points(3,:) ,label='control  xy',linestyle='g:x',markersize=4,linewidth=1)
  !  call plt1%showfig(pyfile=trim(plt_filename)//'.py')
  !  !call plt1%savefig(figfile=trim(plt_filename),dpi='150')
  !
  !end block

end program example_surface