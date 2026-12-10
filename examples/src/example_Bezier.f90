!####################################################################################################
!>@brief Example program for Bezier curve creation and visualization.
!!@author Johannes Rieke
!####################################################################################################
program example_Bezier
  use FLIES_precision, only : rk
  use example_data, only : get_example_data, parse_common_args, print_example_help, example_output_dir
  use FLIES_core_Bezier, only : Bezier_curve
  use FLIES_parameterize, only : parameterize_curve_points
  use pyplot_module, only : pyplot
  use ISO_FORTRAN_ENV, only : ERROR_UNIT, OUTPUT_UNIT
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
  real(rk), allocatable             :: para_list(:)
  integer                           :: npts
  logical                           :: calc_deriv_opt    !< Option to calculate derivatives
  logical                           :: threeD            !< flag for 3D data
  integer                           :: example_id_opt    !< Option for example ID
  character(len=256)                :: arg_val
  integer                           :: iarg, ierr
  integer                           :: num_args
  logical                           :: handled

  ! Default values for command line options
  example_id_opt = 8
  calc_deriv_opt = .true. ! Default to calculate derivatives

  ! Parse command line arguments
  num_args = COMMAND_ARGUMENT_COUNT()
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
      id=example_id_opt, &
      handled=handled, &
      prog_name="example_Bezier", &
      extra_opts=["  -d, --no-deriv           Disable first derivative calculation (default: enabled)"] &
    )
    if (handled) cycle

    select case (trim(arg_val))
    case ("-d", "--no-deriv")
      calc_deriv_opt = .false.
      iarg = iarg + 1
    case default
      write(ERROR_UNIT, *) "Unknown argument: ", trim(arg_val)
      call print_example_help("example_Bezier", ["  -d, --no-deriv           Disable first derivative calculation (default: enabled)"])
      stop 1
    end select
  end do

  !> Get example data for Bezier curve
  call get_example_data(example_id_opt, curve_points, degree, plt_filename, example_name, threeD)

  !---------------------------------------------------------------------------------

  write(*,'("Bezier curve test")')
  write(*,'("-----------------")')
  write(*,'("Selected settings:")')
  write(*,'("  - Example ID       : ", I0)') example_id_opt
  write(*,'("  - Calc derivatives : ", L1)') calc_deriv_opt
  write(*,'("  - 3D mode          : ", L1)') threeD
  write(*,*)
  write(*,'("- Running Bezier global interpolation with centripetal parameterization...")')

  !> Initialize Bezier curve
  if(calc_deriv_opt) then
    call myCurve%initialize_Bezier_curve(rational=.False.,fo_end_deriv=.true., curve_point_list=curve_points)
  else
    call myCurve%initialize_Bezier_curve(rational=.False.,curve_point_list=curve_points)
  end if

  !----------------------------------------------------------------------------------------
  if(calc_deriv_opt) then
    ! dC/dt estimate must match the parameterization used for the interpolation
    npts      = size(curve_points,dim=2)
    para_list = parameterize_curve_points(curve_points, 'centripetal')
    deriv_s   = (curve_points(:,2) - curve_points(:,1)) / (para_list(2) - para_list(1))
    deriv_e   = (curve_points(:,npts) - curve_points(:,npts-1)) / (para_list(npts) - para_list(npts-1))
  end if

  !> Perform global interpolation and calculate the control points
  if(calc_deriv_opt) then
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
  if(calc_deriv_opt) then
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
  call plt%add_plot(myCurve%c_points(1,:),myCurve%c_points(2,:) ,label='control points',linestyle='g:x',markersize=4,linewidth=1)
  call plt%add_plot(res_pts(1,:)         ,res_pts (2,:)         ,label='Bezier curve'  ,linestyle='r-x',markersize=0,linewidth=1)
  if(calc_deriv_opt) then
    call plt%add_plot(res_deriv(1,1:2),res_deriv(2,1:2),label='start derivative',linestyle='k-o',markersize=0,linewidth=2)
    call plt%add_plot(res_deriv(1,3:4),res_deriv(2,3:4),label='end derivative'  ,linestyle='m-o',markersize=0,linewidth=2)
  else
    call plt%add_plot(res_deriv(1,1:2),res_deriv(2,1:2),label='1st derivative'  ,linestyle='k-o',markersize=0,linewidth=2)
  end if
  call plt%showfig(pyfile=example_output_dir//'example_Bezier.py')

end program example_Bezier
