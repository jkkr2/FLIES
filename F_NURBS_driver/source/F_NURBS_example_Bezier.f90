module example_Bezier
  implicit none

  private
  public :: gen_Bezier_curve

  contains

  !####################################################################################################
  !>@brief Generates a Bezier curve out of give control points and print a plot on screen.
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 10.11.2018
  !####################################################################################################
  subroutine gen_Bezier_curve(curve_points, plt_filename, deriv)
    use F_NURBS_precision, only : rk
    use F_NURBS_core     , only : Bezier_curve
    use pyplot_module
    implicit none
    real(rk), allocatable, intent(in) :: curve_points(:,:) !< control points of Bezier curve
    character(len=100)   , intent(in) :: plt_filename      !< filename of matplotlib figure
    logical, optional    , intent(in) :: deriv             !< use start and end point derivatives if true

    type(Bezier_curve)                :: myCurve
    real(rk), allocatable             :: res_pts(:,:)
    real(rk)                          :: para
    real(rk)                          :: res_deriv(3,4)
    integer                           :: i
    integer, parameter                :: nres = 500        !< resolution of plot
    character(len=200)                :: title
    type(pyplot)                      :: plt
    real(rk)                          :: deriv_s(3)
    real(rk)                          :: deriv_e(3)
    real(rk)                          :: factor
    logical                           :: calc_deriv

    !---------------------------------------------------------------------------------

    write(*,'("Bezier curve test")')
    write(*,'("-----------------")')

    write(*,'("- Running Bezier global interpolation on example ",a," with centripetal parameterization...",/)') plt_filename(1:len_trim(plt_filename)-4)

    !> Initialize Bezier curve
    calc_deriv = .false.
    if(present(deriv)) then
      if(deriv) calc_deriv = .true.
    end if

    if(calc_deriv) then
      call myCurve%initialize_Bezier_curve(rational=.False.,fo_end_deriv=.true., curve_point_list=curve_points)
    else
      call myCurve%initialize_Bezier_curve(rational=.False.,curve_point_list=curve_points)
    end if
!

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
!!!
!    if(myCurve%fo_end_deriv) then
!    myCurve%c_points(1:3,1) = [ 0.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
!    myCurve%c_points(1:3,2) = [ 1.000000000000000_rk, 2.000000000000000_rk,0.000000000000000_rk]
!    myCurve%c_points(1:3,3) = [-2.000000000000000_rk, 3.000000000000000_rk,0.000000000000000_rk]
!    myCurve%c_points(1:3,4) = [ 8.000000000000000_rk, 3.000000000000000_rk,0.000000000000000_rk]
!    myCurve%c_points(1:3,5) = [ 5.000000000000000_rk, 2.000000000000000_rk,0.000000000000000_rk]
!    myCurve%c_points(1:3,6) = [ 6.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
!    end if
!!!

    ! this is only an intermediate test, the interpolation function has to be implemented
    !call myCurve%set_control_points(curve_points)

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
    call plt%showfig(pyfile=trim(plt_filename)//'_Bezier.py')
!    call plt%savefig(figfile=trim(plt_filename)//'_Bezier.png',dpi='150')


    return
  end subroutine gen_Bezier_curve


end module example_Bezier
