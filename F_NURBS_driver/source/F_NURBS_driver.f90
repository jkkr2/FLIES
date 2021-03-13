!####################################################################################################
!>@brief example_curve and test program for F_NURBS.
!>@author Johannes Rieke
!!@version 0.2
!!@date 11.11.2018
!####################################################################################################
program BSpline
  use F_NURBS_precision, only : rk
  !use mod_check_Basisfunc
  use example_data            , only : get_example_data
  use pyplot_module           , only : pyplot
  use example_BSpline         , only : gen_BSpline_curve, gen_BSpline_curve_deriv
  use example_Bezier          , only : gen_Bezier_curve

  implicit none

  ! Variables
  integer                                  :: degree, degree_s(2)
  real(rk) , dimension(:,:  ), allocatable :: curve_points
  real(rk) , dimension(:,:,:), allocatable :: surface_points


!  type(b_spline_surface)                   :: my_surface

  character(len=100)                       :: plt_filename

  integer                                  :: i

  !
  ! --- output flags
  !logical, parameter                       :: threeD = .true.
  logical, parameter                       :: threeD = .false.
  integer, parameter                       :: example_curve   = 10
  integer, parameter                       :: example_surface = 1
  integer, parameter                       :: plot_basis      = 0


! --------------------------------------------------------------------------------------------------


  ! Body of BSpline
  write(*,'(a)') 'Hello B-Spline test program for F_NURBS'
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

  call get_example_data(example_curve,curve_points,degree,plt_filename)
!  call gen_BSpline_curve(curve_points, size(curve_points,dim=2)-1, plot_basis, threeD, plt_filename)
  call gen_BSpline_curve(curve_points, degree, plot_basis=1, threeD=threeD, plt_filename=plt_filename)
!  call gen_BSpline_curve(curve_points, degree, plot_basis, threeD, plt_filename)
  call gen_BSpline_curve_deriv(curve_points, degree, threeD, plt_filename)
!  call gen_BSpline_curve_deriv(curve_points, size(curve_points,dim=2)-1, threeD, plt_filename)


  ! ################################################################################################
  ! surface example
  ! ################################################################################################

!  call get_example_data(example_surface,surface_points,degree_s)
!  !
!  !> Create a bspline surface
!  !!@todo write abstract function for initialize, so that surfaces are covered.
!  call my_surface%initialize(degree=degree_s,rational=.false.,grid_point_list=surface_points)
!  call my_surface%create_knots(grid_point_list=surface_points, method=1)


  ! ################################################################################################
  ! Bezier example
  ! ################################################################################################

  call gen_Bezier_curve(curve_points,plt_filename)

  ! not working yet.
  call gen_Bezier_curve(curve_points,plt_filename,deriv = .true.)


  ! ################################################################################################

  continue


end program BSpline

