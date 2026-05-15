!####################################################################################################
!>@brief Example program for B-Spline curve creation and visualization.
!!@author Johannes Rieke
!####################################################################################################
program example_BSpline
  use FLIES_precision, only : rk
  use example_data, only : get_example_data
  use FLIES_core_curve, only : b_spline_curve
  use FLIES_core_basis_functions, only : bas_func_t, calc_all_basis_functions, calc_all_basis_functions_der
  use FLIES_core_fitting, only : b_spline_interpolation
  use FLIES_export, only : export_to_iges_curve, export_to_brep_curve
  use FLIES_aux_math, only : gaussquad
  use pyplot_module, only : pyplot
  use mod_plot_base_functions
  implicit none

  type(b_spline_interpolation)      :: bspline_crv(2)
  type(bas_func_t)                  :: basis_functions     !< basis functions from 1st to nth order
  type(bas_func_t)                  :: basis_functions_der !< basis functions from 1st to nth derivativ at highest order
  real(rk), allocatable             :: curve_points(:,:)
  integer                           :: degree
  character(len=100)                :: plt_filename
  integer                           :: i
  integer, parameter                :: nres = 201        !< resolution of discrete result points
  real(rk), allocatable             :: res_pts(:,:), res_pts2(:,:)
  real(rk)                          :: para
  type(pyplot)                      :: plt1              !< pytplot handler
  logical                           :: threeD
  integer                           :: plot_basis
  integer                           :: num_args
  integer                           :: example_data_id
  character(len=200)                :: arg_temp
  character(len=200)                :: t_order
  character(len=2000)               :: t_knot_vector
  character(len=400)                :: title
  character(len=200)                :: example_name
  real(rk)                          :: arclength

  !> set defaults
  example_data_id = 1
  plot_basis = 0
  threeD = .false.
  
  !> parse command line arguments
  num_args = command_argument_count()
  if (num_args > 0) then
    call get_command_argument(1, arg_temp)
    if (trim(arg_temp) == '--example') then
      call get_command_argument(2, arg_temp)
      read(arg_temp,*) example_data_id
    else if (trim(arg_temp) == '--plot_basis') then
      call get_command_argument(2, arg_temp)
      read(arg_temp,*) plot_basis
    else if (trim(arg_temp) == '-h' .or. trim(arg_temp) == '--help') then
      write(*,'("Usage: example_BSpline [--example <id>] [--plot_basis <0|1>] [-h]")')
      stop
    end if
  end if

  !> Get example data for B-spline curve
  call get_example_data(example_data_id, curve_points, degree, plt_filename,example_name,threeD)


  !---------------------------------------------------------------------------------

  write(*,'("B-Spline test")')
  write(*,'("-------------")')
  write(*,'("Example data ID: ",I0," - ",A)') example_data_id, trim(example_name)
  write(*,'("Degree of B-Spline: ",I0)') degree
  write(*,'("Plot basis functions: ",I0)') plot_basis

  !---------------------------------------------------------------------------------
  ! method 2: centripetal parameterization
  !---------------------------------------------------------------------------------

  write(*,'("- Running B-Spline global interpolation with centripetal parameterization...",/)')

  !> Initialize: parameterization and base parameters
  call bspline_crv(1)%interpolate(curve_points, degree)

  !> Calculate point on curve
  allocate(res_pts(3,nres))
  do i = 1, nres
    para = real(i-1,rk)/real(nres-1,rk)
    res_pts(1:3,i) = bspline_crv(1)%evaluate(para)
  end do

  !---------------------------------------------------------------------------------
  ! method 1: chord length parameterization
  !---------------------------------------------------------------------------------

  write(*,'("- Running B-Spline global interpolation with chord length parameterization...",/)')

  call bspline_crv(2)%interpolate(curve_points, degree, method = 'chord_length')

  ! create discrete points for plot
  allocate(res_pts2(3,nres))
  do i = 1, nres
    para = real(i-1,rk)/real(nres-1,rk)
    res_pts2(1:3,i) = bspline_crv(2)%evaluate(para)
  end do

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
  call plt1%showfig(pyfile='example_BSpline.py')

  ! test arclength
  arclength = bspline_crv(1)%arclength()
  write(*,'(A,F12.6)') 'Arc length of centripetal parameterization:', arclength
  arclength = bspline_crv(2)%arclength()
  write(*,'(A,F12.6)') 'Arc length of chord length parameterization:', arclength

  !---------------------------------------------------------------------------------
  ! export to IGES and BREP
  !---------------------------------------------------------------------------------
  call export_to_iges_curve(bspline_crv,'./example_curve_iges')
  !call export_to_brep_curve(bspline_crv,'./example_curve_brep')

  ! Clean up
  deallocate(res_pts)
  deallocate(res_pts2)

end program example_BSpline
