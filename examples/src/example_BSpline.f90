module example_BSpline
  implicit none

  private
  public :: gen_BSpline_curve
  public :: gen_BSpline_curve_deriv

  contains


  !####################################################################################################
  !>@brief   Generates a interpolant BSpline out of given points with two different parameterization methods.
  !!         Further, print a plot on screen.
  !!@author  Johannes Rieke
  !!@version 0.3
  !!@date    01.03.2021
  !####################################################################################################
  subroutine gen_BSpline_curve(curve_points, degree, plot_basis, threeD, plt_filename)
    use FLIES_precision, only : rk
    use FLIES_core_curve, only : b_spline_curve
    use FLIES_core_basis_functions, only : bas_func_t, calc_all_basis_functions, calc_all_basis_functions_der
    use FLIES_core_fitting, only : b_spline_interpolation
    use FLIES_export, only : export_to_iges_curve, export_to_brep_curve
    use FLIES_aux_math, only : gaussquad
    use pyplot_module
    use mod_plot_base_functions

    implicit none
    real(rk), allocatable, intent(in) :: curve_points(:,:) !< points for bspline interpolation
    integer                           :: degree            !< degree of bspline
    integer              , intent(in) :: plot_basis        !< 1 = plot basis functions, 0 = no plot
    logical              , intent(in) :: threeD            !< 3D or 2D plot
    character(len=100)   , intent(in) :: plt_filename

    type(b_spline_interpolation)      :: bspline_crv(2)
    type(bas_func_t)                  :: basis_functions   !< basis functions from 1st to nth order
    type(bas_func_t)                  :: basis_functions_der!< basis functions from 1st to nth derivativ at highest order
    integer                           :: i
    integer, parameter                :: nres = 201        !< resolution of discrete result points
    real(rk), allocatable             :: res_pts(:,:), res_pts2(:,:)
    real(rk)                          :: para

    type(pyplot)                      :: plt1              !< pytplot handler

    !---------------------------------------------------------------------------------

    write(*,'("B-Spline test")')
    write(*,'("-------------")')

    !---------------------------------------------------------------------------------
    ! method 2: centripetal parameterization
    !---------------------------------------------------------------------------------

    write(*,'("- Running B-Spline global interpolation on example ",a," with centripetal parameterization...",/)') plt_filename(1:len_trim(plt_filename)-4)

    !
    !> Initialize: parameterization and base parameters
    call bspline_crv(1)%interpolate(curve_points, degree)

    !
    !> Calculate point on curve
    allocate(res_pts(3,nres))
    do i = 1, nres
      para = real(i-1,rk)/real(nres-1,rk)
      res_pts(1:3,i) = bspline_crv(1)%evaluate(para)
    end do


    !---------------------------------------------------------------------------------
    ! method 1: chord length parameterization
    !---------------------------------------------------------------------------------

    write(*,'("- Running B-Spline global interpolation on example ",a," with chord length parameterization...",/)') plt_filename(1:len_trim(plt_filename)-4)

    call bspline_crv(2)%interpolate(curve_points, degree, method = 'chord_length')

  !  ! make rational
  !  my_bspline2%rational=.true.
  !  allocate(r_dummy(my_bspline2%dimension+1,my_bspline2%num_cpoints_u))
  !  r_dummy(1:3,:) = my_bspline2%c_points_u
  !  call move_alloc(from=r_dummy,to=my_bspline2%c_points_u)
  !  my_bspline2%c_points_u(4,:)=1.0_rk
  !  my_bspline2%c_points_u(4,3)=10000.0_rk


    ! create discrete points for plot
    allocate(res_pts2(3,nres))
    do i = 1, nres
      para = real(i-1,rk)/real(nres-1,rk)
      res_pts2(1:3,i) = bspline_crv(2)%evaluate(para)
    end do

    !
    !> make control plots of basis functions
    if (plot_basis == 1) then
      basis_functions = calc_all_basis_functions(bspline_crv(2)%order, bspline_crv(2)%knot_vector, 400)
      call plot_base_functions(bspline_crv(2)%order,bspline_crv(2)%knot_vector,basis_functions)
      basis_functions_der = calc_all_basis_functions_der(bspline_crv(2)%order, bspline_crv(2)%knot_vector, 2, 400)
      call plot_base_functions_der(bspline_crv(2)%order,2,bspline_crv(2)%knot_vector,basis_functions_der)
    end if


    !---------------------------------------------------------------------------------
    ! create plots
    !---------------------------------------------------------------------------------

    write(*,'("- Plot the result data...",//)')
    !
    ! ### use python plotter for visualization
    block
      character(len=200) :: t_order
      character(len=200) :: t_knot_vector
      character(len=400) :: title

      i = size(bspline_crv(1)%knot_vector,dim=1)
      write(t_knot_vector,'(F6.3,*(";",F6.3))') bspline_crv(1)%knot_vector(1), bspline_crv(1)%knot_vector(2:i)
      write(t_order,'(i0.2)') bspline_crv(1)%order
      title = 'Plot of b-spline for knot vector$=['//trim(t_knot_vector)//']$ \n with order '//t_order
      if (.not.threeD) then
        call plt1%initialize(grid=.true.,xlabel='x dim',figsize=[15,10],&
                            title=trim(title),legend=.true.,axis_equal=.true.)
        call plt1%add_plot(curve_points       (1,:) ,curve_points       (2,:)  ,label='input points'               ,linestyle='b-o' ,markersize=4,linewidth=1)
        call plt1%add_plot(res_pts(1,:)             ,res_pts (2,:)             ,label='spline interp. centripetal' ,linestyle='C0-x',markersize=0,linewidth=1)
        call plt1%add_plot(bspline_crv(1)%c_points(1,:) ,bspline_crv(1)%c_points(2,:)  ,label='control points centripetal' ,linestyle='C0:x',markersize=4,linewidth=1)
        call plt1%add_plot(res_pts2(1,:)            ,res_pts2(2,:)             ,label='spline interp. chord length',linestyle='C1-x',markersize=0,linewidth=1)
        call plt1%add_plot(bspline_crv(2)%c_points(1,:),bspline_crv(2)%c_points(2,:) ,label='control points chord length',linestyle='C1:o',markersize=4,linewidth=1)
      else
        call plt1%initialize(grid=.true.,xlabel='x dim',figsize=[15,10],&
                            title='plot spline points and control points',legend=.true.,axis_equal=.true.,mplot3d=.true.)
        call plt1%add_3d_plot(curve_points       (1,:),curve_points       (2,:),curve_points       (3,:) ,label='spline xy'  ,linestyle='b-o',markersize=4,linewidth=1)
        call plt1%add_3d_plot(bspline_crv(1)%c_points(1,:),bspline_crv(1)%c_points(2,:),bspline_crv(1)%c_points(3,:) ,label='control  xy',linestyle='g:x',markersize=4,linewidth=1)
        call plt1%add_3d_plot(res_pts (1,:), res_pts (2,:), res_pts (3,:), label='3D', linestyle='r-x', markersize=0, linewidth=1)
        call plt1%add_3d_plot(res_pts2(1,:), res_pts2(2,:), res_pts2(3,:), label='points chord length',linestyle='c-x',markersize=0,linewidth=1)
      end if
      call plt1%showfig(pyfile=trim(plt_filename)//'.py')
      !call plt1%savefig(figfile=trim(plt_filename),dpi='150')

    end block

    !---------------------------------------------------------------------------------
    ! export to IGES and BREP
    !---------------------------------------------------------------------------------
    call export_to_iges_curve(bspline_crv,'./validation/example_curve_iges')
    call export_to_brep_curve(bspline_crv,'./validation/example_curve_brep')

    ! test
    block
!      real(rk), allocatable :: dummy(:,:)
      real(rk)              :: arclength
!      dummy = gaussquad(4)
!      write(*,'(4ES16.7)') dummy(1,:)
!      write(*,'(4ES16.7)') dummy(2,:)
      arclength = bspline_crv(2)%arclength()
      write(*,*) arclength
    end block



    !
    ! --- clean up
    deallocate(res_pts)
    deallocate(res_pts2)

    return

  end subroutine gen_BSpline_curve


  !####################################################################################################
  !>@brief   Generates a interpolant BSpline out of given points with defined end derivatives.
  !!         Further, print a plot on screen.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    15.11.2018
  !####################################################################################################
  subroutine gen_BSpline_curve_deriv(curve_points, degree, threeD, plt_filename)
    use FLIES_precision, only : rk
    use FLIES_core
    use FLIES_core_fitting, only : b_spline_interpolation
    use pyplot_module

    implicit none
    real(rk), allocatable, intent(in) :: curve_points(:,:) !< points for bspline interpolation
    integer                           :: degree            !< degree of bspline
    logical              , intent(in) :: threeD            !< 3D or 2D plot
    character(len=100)   , intent(in) :: plt_filename

    type(b_spline_interpolation)      :: general_bspline, cubic_bspline
    integer                           :: i
    integer, parameter                :: nres = 1025 !201        !< resolution of discrete result points
    real(rk), allocatable             :: res_pts(:,:), res_pts3(:,:)
    real(rk)                          :: para
    real(rk)                          :: deriv_s(3)
    real(rk)                          :: deriv_e(3)
    real(rk)                          :: factor

    type(pyplot)                      :: plt  !! pytplot handler

    !---------------------------------------------------------------------------------

    write(*,'("B-Spline test end derivatives")')
    write(*,'("-----------------------------")')

    factor = 1.0_rk
    deriv_s = factor*(curve_points(:,2)-curve_points(:,1))
    deriv_e = factor*(curve_points(:,size(curve_points,dim=2))-curve_points(:,size(curve_points,dim=2)-1))

!    deriv_s = factor*[ 0.0_rk,1.0_rk,0.0_rk]
!    deriv_e = factor*[-1.0_rk,0.0_rk,0.0_rk]

    !---------------------------------------------------------------------------------
    ! example with defined end derivatives
    !---------------------------------------------------------------------------------

    write(*,'("- Running B-Spline global interpolation on example ",a," with centripetal parameterization...",/)') plt_filename(1:len_trim(plt_filename)-4)

    !
    !> example with end derivatives
    call general_bspline%interpolate(curve_points, degree, deriv_s=deriv_s, deriv_e=deriv_e, method = 'centripetal')
    allocate(res_pts(3,nres))
    do i = 1, nres
      para = real(i-1,rk)/real(nres-1,rk)
      res_pts(1:3,i) = general_bspline%evaluate(para)
    end do

    !write(*,'(*(ES16.8))') general_bspline%knot_vector



    !---------------------------------------------------------------------------------
    ! cubic b-spline interpolation
    !---------------------------------------------------------------------------------

    write(*,'("- Running B-Spline global cubic interpolation on example ",a," ...",/)') plt_filename(1:len_trim(plt_filename)-4)

    call cubic_bspline%cubic_interpolate(curve_points, method = 'centripetal', tangent_1=deriv_s, tangent_2=deriv_e)
!    call cubic_bspline%cubic_interpolate(curve_points, method = 'centripetal', alpha_1=50._rk, alpha_2=50._rk)
!    call cubic_bspline%cubic_interpolate(curve_points, method = 'centripetal')

    allocate(res_pts3(3,nres))
    do i = 1, nres
      para = real(i-1,rk)/real(nres-1,rk)
      res_pts3(1:3,i) = cubic_bspline%evaluate(para)
    end do

    !---------------------------------------------------------------------------------
    ! create plots
    !---------------------------------------------------------------------------------

    write(*,'("- Plot the result data...",//)')

  !
  ! ### use python plotter for visualization
  block
    character(len=200) :: t_order
    character(len=200) :: t_knot_vector
    character(len=400) :: title

    ! plot example with end derivatives
    i = size(general_bspline%knot_vector,dim=1)
    write(t_knot_vector,'(F6.3,*(";",F6.3))') general_bspline%knot_vector(1), general_bspline%knot_vector(2:i)
    write(t_order,'(i0.2)') general_bspline%order
    title = 'Plot of b-spline with fo end derivatives for knot vector$=['//trim(t_knot_vector)//']$ \n with order '//t_order
    if(.not. threeD) then
      call plt%initialize(grid=.true.,xlabel='x dim',figsize=[15,10],&
                          title=trim(title),legend=.true.,axis_equal=.true.)
      call plt%add_plot(curve_points       (1,:),curve_points       (2,:) ,label='input points'              ,linestyle='b-o' ,markersize=4,linewidth=1)
      call plt%add_plot(res_pts(1,:)            ,res_pts(2,:)             ,label='spline interp. centripetal',linestyle='C0-x',markersize=0,linewidth=1)
      call plt%add_plot(general_bspline%c_points(1,:),general_bspline%c_points(2,:) ,label='control points centripetal',linestyle='C0:x',markersize=4,linewidth=1)
      call plt%add_plot(res_pts3(1,:)           ,res_pts3(2,:)            ,label='cubic spline interp.'      ,linestyle='C1-x',markersize=0,linewidth=1)
      call plt%add_plot(cubic_bspline%c_points(1,:),cubic_bspline%c_points(2,:) ,label='control points cubic',linestyle='C1:x',markersize=4,linewidth=1)
    else
      call plt%initialize(grid=.true.,xlabel='x dim',figsize=[15,10],&
                          title=trim(title),legend=.true.,axis_equal=.true.,mplot3d=.true.)
      call plt%add_3d_plot(curve_points       (1,:),curve_points       (2,:),curve_points       (3,:) ,label='input points'              ,linestyle='b-o',markersize=4,linewidth=1)
      call plt%add_3d_plot(general_bspline%c_points(1,:),general_bspline%c_points(2,:),general_bspline%c_points(3,:) ,label='control points'            ,linestyle='g:x',markersize=4,linewidth=1)
      call plt%add_3d_plot(res_pts(1,:)            ,res_pts(2,:)            ,res_pts(3,:)             ,label='spline interp. centripetal',linestyle='c-x',markersize=0,linewidth=1)
    end if
    call plt%showfig(pyfile=trim(plt_filename)//'_deriv.py')

  end block

  !
  ! --- clean up
  deallocate(res_pts)

    return

  end subroutine gen_BSpline_curve_deriv

end module example_BSpline
