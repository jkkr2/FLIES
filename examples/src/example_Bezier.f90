!####################################################################################################
!>@brief Example program for Bezier curve creation and visualization.
!!@author Johannes Rieke
!####################################################################################################
program example_Bezier
  use FLIES_precision, only : rk
  use example_data, only : get_example_data
  use FLIES_core_Bezier, only : Bezier_curve
  use pyplot_module, only : pyplot
  implicit none

  type(Bezier_curve)                :: myCurve
  real(rk), allocatable             :: curve_points(:,:)
  real(rk), allocatable             :: res_pts(:,:)
  real(rk)                          :: para
  real(rk)                          :: res_deriv(3,4)
  integer                           :: i
  integer                           :: degree
  integer, parameter                :: nres = 500        !< resolution of plot
  character(len=200)                :: title
  character(len=100)                :: plt_filename
  character(len=200)                :: example_name
  type(pyplot)                      :: plt
  real(rk)                          :: deriv_s(3)
  real(rk)                          :: deriv_e(3)
  real(rk)                          :: factor
  logical                           :: calc_deriv
  logical                           :: threeD

  !> Get example data for Bezier curve
  call get_example_data(1, curve_points, degree, plt_filename, example_name, threeD)

  !---------------------------------------------------------------------------------

  write(*,'("Bezier curve test")')
  write(*,'("-----------------")')

  write(*,'("- Running Bezier global interpolation with centripetal parameterization...",/)')

  !> Initialize Bezier curve
  calc_deriv = .true.

  if(calc_deriv) then
    call myCurve%initialize_Bezier_curve(rational=.False.,fo_end_deriv=.true., curve_point_list=curve_points)
  else
    call myCurve%initialize_Bezier_curve(rational=.False.,curve_point_list=curve_points)
  end if

  !----------------------------------------------------------------------------------------
  if(calc_deriv) then
    factor = real(myCurve%degree,rk)
    deriv_s = factor * (curve_points(:,2) - curve_points(:,1))
    deriv_e = factor * (curve_points(:,size(curve_points,dim=2)) - curve_points(:,size(curve_points,dim=2)-1))
  end if

  !> Perform global interpolation and calculate the control points
  if(calc_deriv) then
    call myCurve%calculate_control_points(curve_points, method = 'centripetal', deriv_s=deriv_s, deriv_e=deriv_e)
  else
    call myCurve%calculate_control_points(curve_points)
  end if

  ! evaluate all curve points in nres division
  allocate(res_pts(3,nres))
  do i = 1, nres
    para = real(i-1,rk)/real(nres-1,rk)
    res_pts(1:3,i) = myCurve%calc_point_on_curve(para)
  end do

  ! calculate 1st derivative at para
  if(calc_deriv) then
    res_deriv(:,1) = myCurve%calc_point_on_curve(para=0.0_rk)
    res_deriv(:,2) = myCurve%calc_1stderiv(para=0.0_rk)
    res_deriv(:,2) = res_deriv(:,1) + res_deriv(:,2)/norm2(res_deriv(:,2))
    res_deriv(:,3) = myCurve%calc_point_on_curve(para=1.0_rk)
    res_deriv(:,4) = myCurve%calc_1stderiv(para=1.0_rk)
    res_deriv(:,4) = res_deriv(:,3) + res_deriv(:,4)/norm2(res_deriv(:,4))
  else
    res_deriv(:,1) = myCurve%calc_point_on_curve(para=0.5_rk)
    res_deriv(:,2) = myCurve%calc_1stderiv(para=0.5_rk)
    res_deriv(:,2) = res_deriv(:,1) + res_deriv(:,2)/norm2(res_deriv(:,2))
    res_deriv(:,3:4) = 0.0_rk
  end if

  ! plot
  write(*,'("- Plot the result data...",//)')
  title = 'Bezier curve'
  call plt%initialize(grid=.true.,xlabel='x dim',figsize=[15,10],&
                      title=trim(title),legend=.true.,axis_equal=.true.)
  call plt%add_plot(curve_points    (1,:),curve_points    (2,:) ,label='input points'   ,linestyle='b-o',markersize=4,linewidth=1)
  call plt%add_plot(myCurve%c_points(1,:),myCurve%c_points(2,:) ,label='control  points',linestyle='g:x',markersize=4,linewidth=1)
  call plt%add_plot(res_pts(1,:)         ,res_pts (2,:)         ,label='Bezier curve'   ,linestyle='r-x',markersize=0,linewidth=1)
  if(calc_deriv) then
    call plt%add_plot(res_deriv(1,1:2),res_deriv(2,1:2),label='start derivative',linestyle='k-o',markersize=0,linewidth=2)
    call plt%add_plot(res_deriv(1,3:4),res_deriv(2,3:4),label='end derivative'  ,linestyle='m-o',markersize=0,linewidth=2)
  else
    call plt%add_plot(res_deriv(1,1:2),res_deriv(2,1:2),label='1st derivative'  ,linestyle='k-o',markersize=0,linewidth=2)
  end if
  call plt%showfig(pyfile='example_Bezier.py')

end program example_Bezier
