!####################################################################################################
!>@brief Example program for B-Spline curve creation and visualization.
!!@author Johannes Rieke
!####################################################################################################
program example_BSpline
  use FLIES_precision, only : rk
  use example_data, only : get_example_data, parse_common_args, print_example_help, example_output_dir
  use FLIES_core_curve, only : b_spline_curve
  use FLIES_core_basis_functions, only : bas_func_t, calc_all_basis_functions, calc_all_basis_functions_der
  use FLIES_core_fitting, only : b_spline_interpolation
  use FLIES_export, only : export_to_iges_curve, export_to_brep_curve
  use FLIES_aux_math, only : gaussquad
  use ISO_FORTRAN_ENV, only : ERROR_UNIT, OUTPUT_UNIT
  use mod_plot_base_functions
  use pyplot_module, only : pyplot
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
  logical                           :: threeD            !< flag for 3D data
  logical                           :: plot_basis_opt    !< Option to plot basis functions
  integer                           :: num_args
  integer                           :: example_data_id_opt !< Option for example ID
  character(len=256)                :: arg_val
  integer                           :: iarg, ierr
  logical                           :: handled
  character(len=2000)               :: t_knot_vector
  character(len=400)                :: title
  character(len=200)                :: example_name
  character(len=2)                  :: t_order
  real(rk)                          :: arclength

  !> set defaults
  example_data_id_opt = 4
  plot_basis_opt = .false.

  !> parse command line arguments
  num_args = command_argument_count()
  iarg = 1
  do while (iarg <= num_args)
    call GET_COMMAND_ARGUMENT(iarg, arg_val, status=ierr)
    if (ierr /= 0) then
      write(ERROR_UNIT, *) "Error getting command argument ", iarg
      iarg = iarg + 1
      cycle
    end if

    call parse_common_args(&
      arg=arg_val, &
      iarg=iarg, &
      num_args=num_args, &
      id=example_data_id_opt, &
      handled=handled, &
      prog_name="example_BSpline", &
      extra_opts=["  -p, --plot-basis         Enable plotting of basis functions (default: disabled)"]&
    )
    if (handled) cycle

    select case (trim(arg_val))
    case ("-p", "--plot-basis")
      plot_basis_opt = .true.
      iarg = iarg + 1
    case default
      write(ERROR_UNIT, *) "Unknown argument: ", trim(arg_val)
      call print_example_help("example_BSpline", ["  -p, --plot-basis         Enable plotting of basis functions (default: disabled)"])
      stop 1
    end select
  end do

  !> Get example data for B-spline curve
  call get_example_data(example_data_id_opt, curve_points, degree, plt_filename, example_name, threeD)


  !---------------------------------------------------------------------------------

  write(*,'("B-Spline test")')
  write(*,'("-------------")')
  write(*,'("Selected settings:")')
  write(*,'("  - Example ID       : ", I0, " - ", A)') example_data_id_opt, trim(example_name)
  write(*,'("  - Degree           : ", I0)') degree
  write(*,'("  - Plot basis       : ", L1)') plot_basis_opt
  write(*,'("  - 3D mode          : ", L1)') threeD
  write(*,*)

  write(*,'("- Running B-Spline global interpolation with centripetal parameterization...")')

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
  if (plot_basis_opt) then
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
  title = 'Plot of B-spline for knot vector$=['//trim(t_knot_vector)//']$ \n with order '//t_order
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
  call plt1%showfig(pyfile=example_output_dir//'example_BSpline.py')

  ! test arclength
  arclength = bspline_crv(1)%arclength()
  write(*,'(A,F12.6)') 'Arc length of centripetal parameterization:', arclength
  arclength = bspline_crv(2)%arclength()
  write(*,'(A,F12.6)') 'Arc length of chord length parameterization:', arclength

  !---------------------------------------------------------------------------------
  ! export to IGES and BREP
  !---------------------------------------------------------------------------------
  call export_to_iges_curve(bspline_crv,example_output_dir//'example_curve_iges')
  !call export_to_brep_curve(bspline_crv,'./example_curve_brep')

  ! Clean up
  deallocate(res_pts)
  deallocate(res_pts2)

end program example_BSpline
