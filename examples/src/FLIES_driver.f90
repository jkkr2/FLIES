!####################################################################################################
!>@brief example_curve and test program for FLIES.
!>@author Johannes Rieke
!!@version 0.2
!!@date 11.11.2018
!####################################################################################################
program BSpline
  use FLIES_precision, only : rk
  !use mod_check_Basisfunc
  use example_data          , only : get_example_data
  use pyplot_module         , only : pyplot
  use example_BSpline       , only : gen_BSpline_curve, gen_BSpline_curve_deriv
  use example_Bezier        , only : gen_Bezier_curve
  use FLIES_core_curve      , only : b_spline_curve
  use FLIES_core_surface    , only : b_spline_surface
  use FLIES_export          , only : export_to_iges_curve, export_to_iges_surface

  implicit none

  ! Variables
  integer                :: degree, degree_s(2)
  real(rk)               :: point(3)
  real(rk)               :: distance_result, para_result
  real(rk), allocatable  :: curve_points(:,:  )
  real(rk), allocatable  :: surface_points(:,:,:)
  real(rk), allocatable  :: eval_points(:,:,:)

  type(b_spline_curve)   :: my_u_curve, curve_1, curve_2
  type(b_spline_surface) :: my_surface, surface_left, surface_right

  character(len=100)     :: plt_filename

  integer                :: i

  !
  ! --- output flags
  !logical, parameter     :: threeD = .true.
  logical, parameter     :: threeD = .false.
  integer, parameter     :: example_curve   = 1
  integer, parameter     :: example_surface = 1
  integer, parameter     :: plot_basis      = 0


! --------------------------------------------------------------------------------------------------


  ! Body of BSpline
  write(*,'(a)') 'Hello B-Spline test program for FLIES'
  write(*,'(40("="))')

  ! test set manually the knot vector Piegl Ex2.4 page 71
!  call my_bspline%initialize(2,rational=.false.)
!  allocate(my_bspline%knot_vector(11))
!  my_bspline%knot_vector(1:11) = [0.0_rk,0.0_rk,0.0_rk,1.0_rk,2.0_rk,3.0_rk,4.0_rk,4.0_rk,5.0_rk,5.0_rk,5.0_rk]/5.0_rk
!  my_bspline%num_knots         = 11
!  block
!    integer                :: knot_index
!    real(rk), dimension(3) :: BasFuncAll  !< array of basis function from 1st to max order
!    para = 1.0_rk/2.0_rk
!    knot_index = my_bspline%find_knot_span_index(para)
!    call my_bspline%BasisFunctionAllFO(knot_index, para, BasFuncAll)
!  end block


  ! ################################################################################################
  ! curve example
  ! ################################################################################################

!  call get_example_data(example_curve,curve_points,degree,plt_filename)
!!  call gen_BSpline_curve(curve_points, size(curve_points,dim=2)-1, plot_basis, threeD, plt_filename)
!  call gen_BSpline_curve(curve_points, degree, plot_basis=1, threeD=threeD, plt_filename=plt_filename)
!!  call gen_BSpline_curve(curve_points, degree, plot_basis, threeD, plt_filename)
!  call gen_BSpline_curve_deriv(curve_points, degree, threeD, plt_filename)
!!  call gen_BSpline_curve_deriv(curve_points, size(curve_points,dim=2)-1, threeD, plt_filename)


  ! ################################################################################################
  ! surface example
  ! ################################################################################################

  call get_example_data(example_surface,surface_points,degree_s)
  !
  !> Create a bspline surface
  call my_surface%create(degree=degree_s, grid_points=surface_points)
  call my_surface%split(para=0.2_rk, direction='u', surface_left = surface_left, surface_right = surface_right)
  my_u_curve = my_surface%extract_curve(para=0.2_rk, direction='v')
  call my_u_curve%smallest_distance([10.0_rk,10.0_rk,0.0_rk], distance = distance_result, para = para_result)
  write(*,"(A,F0.6)") 'smallest distance from point [10,10,0] to curve: ', distance_result
  write(*,"(A,F0.6)") 'at parameter: ', para_result
  call my_u_curve%split(para=0.2_rk, curve_left = curve_1, curve_right = curve_2)
  call export_to_iges_curve([my_u_curve, curve_1, curve_2], 'my_test_curves')
  !call export_to_iges_curve([my_u_curve], 'my_test_curves')
  point = my_surface%evaluate(para_u = 0.2_rk, para_v = 0.5_rk)
  eval_points = my_surface%evaluate(para_u = [0.2_rk, 0.3_rk], para_v = [0.5_rk, 0.6_rk])
  write(*,"(A,F0.6)") 'surface area: ', my_surface%area()
  call export_to_iges_surface([my_surface,surface_left,surface_right], 'my_test_surface')

  !
  ! ### use python plotter for visualization
  block
    use pyplot_module
    type(pyplot) :: plt1  !! pytplot handler
    integer, parameter    :: nres = 1025 !201        !< resolution of discrete result points
    integer               :: i
    real(rk), allocatable :: res_pts(:,:)
    real(rk) :: para
    character(len=200) :: t_order
    character(len=200) :: t_knot_vector
    character(len=400) :: title
    character(len=12), parameter :: plt_filename = 'surface_test'

    allocate(res_pts(3,nres))
    do i = 1, nres
      para = real(i-1,rk)/real(nres-1,rk)
      res_pts(1:3,i) = my_u_curve%evaluate(para)
    end do

    i = size(my_u_curve%knot_vector,dim=1)
    write(t_knot_vector,'(F6.3,*(";",F6.3))') my_u_curve%knot_vector(1), my_u_curve%knot_vector(2:i)
    write(t_order,'(i0.2)') my_u_curve%order
    title = 'Plot of b-spline for knot vector$=['//trim(t_knot_vector)//']$ \n with order '//t_order
    call plt1%initialize(grid=.true.,xlabel='x dim',figsize=[15,10],&
                        title='plot spline points and control points',legend=.true.,axis_equal=.true.,mplot3d=.true.)
    call plt1%add_3d_plot(surface_points   (1,:,1),surface_points   (2,:,1),surface_points   (3,:,1) ,label='surface points1',linestyle='g-+',markersize=4,linewidth=1)
    call plt1%add_3d_plot(surface_points   (1,:,2),surface_points   (2,:,2),surface_points   (3,:,2) ,label='surface points2',linestyle='g-+',markersize=4,linewidth=1)
    call plt1%add_3d_plot(surface_points   (1,:,3),surface_points   (2,:,3),surface_points   (3,:,3) ,label='surface points3',linestyle='g-+',markersize=4,linewidth=1)
    call plt1%add_3d_plot(eval_points   (1,:,1),eval_points   (2,:,1),eval_points   (3,:,1) ,label='eval points1',linestyle='y-+',markersize=4,linewidth=0)
    call plt1%add_3d_plot(eval_points   (1,:,2),eval_points   (2,:,2),eval_points   (3,:,2) ,label='eval points2',linestyle='y-+',markersize=4,linewidth=0)
    call plt1%add_3d_plot(res_pts            (1,:),res_pts            (2,:),res_pts            (3,:) ,label='spline xy'  ,linestyle='b-o',markersize=0,linewidth=1)
    call plt1%add_3d_plot(my_u_curve%c_points(1,:),my_u_curve%c_points(2,:),my_u_curve%c_points(3,:) ,label='control  xy',linestyle='g:x',markersize=4,linewidth=1)
    call plt1%showfig(pyfile=trim(plt_filename)//'.py')
    !call plt1%savefig(figfile=trim(plt_filename),dpi='150')

  end block


  ! ################################################################################################
  ! Bezier example
  ! ################################################################################################

  !call gen_Bezier_curve(curve_points,plt_filename)

  ! not working yet.
  !call gen_Bezier_curve(curve_points,plt_filename,deriv = .true.)


  ! ################################################################################################

  continue


end program BSpline

