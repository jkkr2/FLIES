module example_data
  use ISO_FORTRAN_ENV, only : OUTPUT_UNIT
  implicit none

  private
  public :: example_output_dir
  public :: generate_naca_airfoil
  public :: transform_airfoil
  public :: get_example_data
  public :: print_example_help
  public :: parse_common_args

  character(len=*), parameter :: example_output_dir = 'output/'  !< folder for all example output files; must exist

  interface get_example_data
    module procedure get_curve_example_data
    module procedure get_surface_example_data
  end interface get_example_data

  contains


  !####################################################################################################
  !>@brief Print help for command line options.
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine print_example_help(prog_name, extra_opts)
    character(len=*), intent(in)           :: prog_name
    character(len=*), intent(in), optional :: extra_opts(:)
    integer :: i
    write(OUTPUT_UNIT, *) "Usage: ", trim(prog_name), " [OPTIONS]"
    write(OUTPUT_UNIT, *) "Options:"
    write(OUTPUT_UNIT, *) "  -e <id>, --example <id>  Select example data set (default: 1)"
    if (present(extra_opts)) then
      do i = 1, size(extra_opts)
        write(OUTPUT_UNIT, *) trim(extra_opts(i))
      end do
    end if
    write(OUTPUT_UNIT, *) "  -h, --help               Display this help message"
  end subroutine


  !####################################################################################################
  !>@brief Helper routine for parsing command line arguments.
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine parse_common_args(arg, iarg, num_args, id, handled, prog_name, extra_opts)
    ! parameters
    character(len=*), intent(in)           :: arg           !< argument name
    integer         , intent(inout)        :: iarg          !< argument number
    integer         , intent(in)           :: num_args      !< number of arguments
    integer         , intent(inout)        :: id            !< selected example data set ID
    logical         , intent(out)          :: handled       !< true if the argument was processed by this routine
    character(len=*), intent(in)           :: prog_name     !< name of the program to display in help output
    character(len=*), intent(in), optional :: extra_opts(:) !< program-specific option strings for the help message

    ! locals
    character(len=256)           :: val_arg
    integer                      :: ierr

    handled = .true.
    select case (trim(arg))
    case ("-e", "--example")
      if (iarg + 1 <= num_args) then
        call GET_COMMAND_ARGUMENT(iarg + 1, val_arg, status=ierr)
        read(val_arg, *, iostat=ierr) id
        iarg = iarg + 2
      else
        iarg = iarg + 1
      end if
    case ("-h", "--help")
      call print_example_help(prog_name, extra_opts)
      stop
    case default
      handled = .false.
    end select
  end subroutine


  !##################################################################################################
  !> Generates NACA 4-digit airfoil coordinates.
  !!
  !! Supports:
  !! - NACA 0012: symmetric (designation = '0012')
  !! - NACA 2412: cambered (designation = '2412')
  !!
  !! Points are generated from trailing edge, over upper surface, around leading edge,
  !! to lower surface, back to trailing edge. Uses cosine spacing for better resolution
  !! near leading and trailing edges.
  !##################################################################################################
  subroutine generate_naca_airfoil(naca_code, n_points, coords)
    use FLIES_precision, only : rk
    implicit none
    character(len=*), intent(in)       :: naca_code  !< NACA 4-digit designation ('0012', '2412', etc.)
    integer, intent(in)                :: n_points   !< Number of points to generate (must be odd)
    real(rk), allocatable, intent(out) :: coords(:,:) !< Airfoil coordinates (3 x n_points): x, y, z=0

    integer  :: i, n_upper, n_lower
    real(rk) :: x, yt, yc, dyc_dx
    real(rk) :: theta
    real(rk) :: t_max          ! Maximum thickness (as fraction of chord)
    real(rk) :: m, p           ! Camber line parameters
    real(rk), allocatable :: x_upper(:), y_upper(:)
    real(rk), allocatable :: x_lower(:), y_lower(:)

    ! Parse NACA 4-digit code: MPXX where M=max camber (%), P=position (tenths), XX=thickness (%)
    if (len_trim(naca_code) == 4) then
      read(naca_code(1:1), '(I1)') i  ! Max camber in % chord
      m = real(i, rk) / 100.0_rk
      read(naca_code(2:2), '(I1)') i  ! Position of max camber in tenths of chord
      p = real(i, rk) / 10.0_rk
      read(naca_code(3:4), '(I2)') i  ! Max thickness in % chord
      t_max = real(i, rk) / 100.0_rk
    else
      write(OUTPUT_UNIT, '(A)') 'ERROR: Invalid NACA 4-digit code: ' // trim(naca_code)
      write(OUTPUT_UNIT, '(A)') '       Expected format: MPXX (e.g., 0012, 2412)'
      stop 1
    end if

    ! Number of points on upper and lower surfaces
    n_upper = (n_points + 1) / 2
    n_lower = n_upper

    allocate(x_upper(n_upper), y_upper(n_upper))
    allocate(x_lower(n_lower), y_lower(n_lower))

    ! Generate points using cosine spacing for better LE/TE resolution
    do i = 1, n_upper
      ! Cosine spacing: more points near leading edge (x=0) and trailing edge (x=1)
      theta = acos(1.0_rk - 2.0_rk * real(i - 1, rk) / real(n_upper - 1, rk))
      x = 0.5_rk * (1.0_rk - cos(theta))

      ! Thickness distribution (NACA 4-digit formula)
      yt = 5.0_rk * t_max * ( &
        0.2969_rk * sqrt(x) &
        - 0.1260_rk * x &
        - 0.3516_rk * x**2 &
        + 0.2843_rk * x**3 &
        - 0.1015_rk * x**4 &
      )

      ! Camber line and gradient
      if (x < p .and. p > 0.0_rk) then
        yc = (m / p**2) * (2.0_rk * p * x - x**2)
        dyc_dx = (2.0_rk * m / p**2) * (p - x)
      else if (p > 0.0_rk) then
        yc = (m / (1.0_rk - p)**2) * ((1.0_rk - 2.0_rk * p) + 2.0_rk * p * x - x**2)
        dyc_dx = (2.0_rk * m / (1.0_rk - p)**2) * (p - x)
      else
        yc = 0.0_rk
        dyc_dx = 0.0_rk
      end if

      ! Angle of camber line
      theta = atan(dyc_dx)

      ! Upper and lower surface coordinates
      x_upper(i) = x - yt * sin(theta)
      y_upper(i) = yc + yt * cos(theta)

      x_lower(i) = x + yt * sin(theta)
      y_lower(i) = yc - yt * cos(theta)
    end do

    ! Assemble complete airfoil: TE(upper) -> LE -> TE(lower)
    allocate(coords(3, n_points))
    coords(3, :) = 0.0_rk  ! All points in z=0 plane

    ! Upper surface: from TE to LE (reverse order)
    do i = 1, n_upper
      coords(1, i) = x_upper(n_upper - i + 1)
      coords(2, i) = y_upper(n_upper - i + 1)
    end do

    ! Lower surface: from LE to TE (skip first point to avoid duplicate at LE)
    do i = 2, n_lower
      coords(1, n_upper + i - 1) = x_lower(i)
      coords(2, n_upper + i - 1) = y_lower(i)
    end do

    deallocate(x_upper, y_upper, x_lower, y_lower)

  end subroutine generate_naca_airfoil


  !##################################################################################################
  !> Transforms 2D airfoil coordinates to 3D blade section.
  !!
  !! Applies:
  !! 1. Scaling: chord length scaling
  !! 2. Rotation: twist about quarter-chord point
  !! 3. Translation: positioning along span
  !##################################################################################################
  subroutine transform_airfoil(coords_2d, chord, twist_deg, span_pos, coords_3d)
    use FLIES_precision, only : rk
    implicit none
    real(rk), intent(in)               :: coords_2d(:,:) !< Original 2D airfoil coordinates (3 x n)
    real(rk), intent(in)               :: chord          !< Desired chord length
    real(rk), intent(in)               :: twist_deg      !< Twist angle in degrees (positive = nose up)
    real(rk), intent(in)               :: span_pos       !< Spanwise position (z-coordinate)
    real(rk), allocatable, intent(out) :: coords_3d(:,:) !< Transformed 3D coordinates (3 x n)

    integer  :: i, n_pts
    real(rk) :: twist_rad
    real(rk) :: cos_twist, sin_twist
    real(rk) :: x_qc, y_qc  ! Quarter-chord point (rotation center)
    real(rk) :: x_rot, y_rot

    n_pts = size(coords_2d, 2)
    allocate(coords_3d(3, n_pts))

    ! Convert twist angle to radians
    twist_rad = twist_deg * acos(-1.0_rk) / 180.0_rk
    cos_twist = cos(twist_rad)
    sin_twist = sin(twist_rad)

    ! Quarter-chord point (rotation center)
    x_qc = 0.25_rk * chord
    y_qc = 0.0_rk

    do i = 1, n_pts
      ! Scale to desired chord
      x_rot = coords_2d(1, i) * chord
      y_rot = coords_2d(2, i) * chord

      ! Rotate about quarter-chord
      x_rot = x_rot - x_qc
      y_rot = y_rot - y_qc

      coords_3d(1, i) = x_qc + x_rot * cos_twist - y_rot * sin_twist
      coords_3d(2, i) = y_qc + x_rot * sin_twist + y_rot * cos_twist

      ! Position along span (z-axis)
      coords_3d(3, i) = span_pos
    end do

  end subroutine transform_airfoil


  !####################################################################################################
  !>@brief Provides example data.
  !!@author Johannes Rieke
  !!@version 01.03.2021
  !####################################################################################################
  subroutine get_curve_example_data(example_curve,curve_example,degree,plt_filename,example_name,threeD)
    use FLIES_precision, only : rk
    implicit none
    integer              , intent(in   ) :: example_curve        !< number of example curve/point
    real(rk), allocatable, intent(  out) :: curve_example(:,:)   !< the point array
    character(len=*)     , intent(  out) :: plt_filename         !< name of the file for pyplot-fortran
    integer              , intent(  out) :: degree               !< desired degree of spline interpolation
    character(len=*)     , intent(  out) :: example_name         !< name of the example curve
    logical              , intent(  out) :: threeD               !< whether the example curve is 3D or not

    character(len=*), parameter :: validation_folder='./validation/'

    if (example_curve == 1) then

      ! *** Data set 1 of Haron2012
      example_name='Data set 1 of Haron2012'
      degree = 3
      threeD = .false.
      allocate(curve_example(3,10))
      curve_example(1:3, 1)=[0.580720_rk, 2.086880_rk, 0.00000_rk]
      curve_example(1:3, 2)=[3.507550_rk, 2.057340_rk, 0.00000_rk]
      curve_example(1:3, 3)=[5.365850_rk, 3.240510_rk, 0.00000_rk]
      curve_example(1:3, 4)=[7.642280_rk, 6.742730_rk, 0.00000_rk]
      curve_example(1:3, 5)=[9.407670_rk, 7.797160_rk, 0.00000_rk]
      curve_example(1:3, 6)=[11.19630_rk, 7.949490_rk, 0.00000_rk]
      curve_example(1:3, 7)=[13.98370_rk, 6.734560_rk, 0.00000_rk]
      curve_example(1:3, 8)=[15.08595_rk, 4.837520_rk, 0.00000_rk]
      curve_example(1:3, 9)=[16.72470_rk, 2.710410_rk, 0.00000_rk]
      curve_example(1:3,10)=[19.27990_rk, 2.037010_rk, 0.00000_rk]
      plt_filename = validation_folder//'Haron2012_data_set_01.png'

    else if (example_curve == 2) then
      ! *** Data set 2 of Haron2012
      example_name='Data set 2 of Haron2012'
      degree = 3
      threeD = .false.
      allocate(curve_example(3,7))
      curve_example(1:3,1)=[1.8376100_rk, 1.33271_rk, 0.00000_rk]
      curve_example(1:3,2)=[0.7264960_rk, 2.65040_rk, 0.00000_rk]
      curve_example(1:3,3)=[4.8290600_rk, 7.40482_rk, 0.00000_rk]
      curve_example(1:3,4)=[5.1282100_rk, 7.15185_rk, 0.00000_rk]
      curve_example(1:3,5)=[8.4188000_rk, 1.62069_rk, 0.00000_rk]
      curve_example(1:3,6)=[8.8461500_rk, 2.08095_rk, 0.00000_rk]
      curve_example(1:3,7)=[9.4444400_rk, 6.46124_rk, 0.00000_rk]
      plt_filename = validation_folder//'Haron2012_data_set_02.png'

    else if (example_curve == 3) then
      ! *** Data set 3 of Haron2012
      example_name='Data set 3 of Haron2012'
      degree = 3
      threeD = .false.
      allocate(curve_example(3,8))
      curve_example(1:3,1)=[0.0_rk, 9.0_rk, 0.00000_rk]
      curve_example(1:3,2)=[0.0_rk, 5.0_rk, 0.00000_rk]
      curve_example(1:3,3)=[0.0_rk, 3.0_rk, 0.00000_rk]
      curve_example(1:3,4)=[0.0_rk, 1.0_rk, 0.00000_rk]
      curve_example(1:3,5)=[1.0_rk, 0.0_rk, 0.00000_rk]
      curve_example(1:3,6)=[3.0_rk, 0.0_rk, 0.00000_rk]
      curve_example(1:3,7)=[5.0_rk, 0.0_rk, 0.00000_rk]
      curve_example(1:3,8)=[9.0_rk, 0.0_rk, 0.00000_rk]
      plt_filename = validation_folder//'Haron2012_data_set_03.png'

    else if (example_curve == 4) then
      !*** example_curve Ex9.1 from Piegl p.367 ff.
      example_name='Example curve Ex9.1 from Piegl p.367 ff.'
      degree = 3
      threeD = .false.
      allocate(curve_example(3,5))
      curve_example(1:3,1) = [ 0.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,2) = [ 3.000000000000000_rk, 4.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,3) = [-1.000000000000000_rk, 4.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,4) = [-4.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,5) = [-4.000000000000000_rk,-3.000000000000000_rk,0.000000000000000_rk]
      plt_filename = validation_folder//'Piegl1997_example_9.1.png'

    else if (example_curve == 6) then
      ! *** example_curve JRI
      example_name='simple data set for testing 1'
      degree = 3
      threeD = .true.
      allocate(curve_example(3,5))
      curve_example(1:3,1) = [ 0.000000000000000_rk, 0.000000000000000_rk,1.000000000000000_rk]
      curve_example(1:3,2) = [ 1.000000000000000_rk, 1.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,3) = [ 2.000000000000000_rk, 1.500000000000000_rk,0.500000000000000_rk]
      curve_example(1:3,4) = [ 3.000000000000000_rk, 1.750000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,5) = [ 4.000000000000000_rk, 2.000000000000000_rk,5.000000000000000_rk]
      plt_filename = validation_folder//'Rieke2018_example_1.png'

    else if (example_curve == 7) then
      ! *** example_curve JRI 2 : line
      example_name='simple data set for a straight line'
      degree = 1
      threeD = .false.
      allocate(curve_example(3,2))
      curve_example(1:3,1) = [ 0.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,2) = [ 1.000000000000000_rk, 1.000000000000000_rk,0.000000000000000_rk]
      plt_filename = validation_folder//'Rieke2018_example_2.png'

    else if (example_curve == 8) then
      ! *** example_curve JRI 3 : arc
      example_name='simple data set for an arc'
      degree = 3
      threeD = .false.
      allocate(curve_example(3,4))
      curve_example(1:3,1) = [ 0.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,2) = [ 1.000000000000000_rk, 2.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,3) = [ 5.000000000000000_rk, 2.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,4) = [ 6.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
      plt_filename = validation_folder//'Rieke2018_example_3.png'

    else if (example_curve == 9) then
      ! *** example_curve similar to Piegl Figure 9.8 page 371: s-arc
      example_name='example_curve similar to Piegl Figure 9.8 page 371: s-arc'
      degree = 3
      threeD = .false.
      allocate(curve_example(3,7))
      curve_example(1:3,1) = [ 0.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,2) = [ 1.000000000000000_rk, 2.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,3) = [ 5.000000000000000_rk, 3.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,4) = [ 7.000000000000000_rk, 1.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,5) = [11.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,6) = [13.000000000000000_rk, 5.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,7) = [11.000000000000000_rk, 5.500000000000000_rk,0.000000000000000_rk]
      plt_filename = validation_folder//'Piegl1997_Figure9.8.png'

    else if (example_curve == 10) then
      ! *** arbitrary data
      example_name='arbitrary data set 1'
      degree = 3
      threeD = .true.
      allocate(curve_example(3,7))
      curve_example(1:3,1) = [ 0.000000000000000_rk, 0.000000000000000_rk,-5.000000000000000_rk]
      curve_example(1:3,2) = [ 1.000000000000000_rk, 2.000000000000000_rk, 0.000000000000000_rk]
      curve_example(1:3,3) = [ 5.000000000000000_rk, 3.000000000000000_rk, 7.000000000000000_rk]
      curve_example(1:3,4) = [ 7.000000000000000_rk, 1.000000000000000_rk, 0.000000000000000_rk]
      curve_example(1:3,5) = [11.000000000000000_rk, 0.000000000000000_rk, 3.000000000000000_rk]
      curve_example(1:3,6) = [13.000000000000000_rk, 5.000000000000000_rk, 0.000000000000000_rk]
      curve_example(1:3,7) = [11.000000000000000_rk, 5.500000000000000_rk, 1.000000000000000_rk]
      plt_filename = validation_folder//'Arbitrary_data.png'

    else if (example_curve == 11) then
      example_name='airfoil section'
      degree = 3
      threeD = .true.
      allocate(curve_example(3,129))
      curve_example(1:3,  1)=[9.03255390e+04,   3.83720531e+02,  -4.43478461e+03]
      curve_example(1:3,  2)=[9.03257093e+04,   3.78839028e+02,  -4.43334241e+03]
      curve_example(1:3,  3)=[9.03258937e+04,   3.73478798e+02,  -4.43177971e+03]
      curve_example(1:3,  4)=[9.03260921e+04,   3.67657639e+02,  -4.43009977e+03]
      curve_example(1:3,  5)=[9.03263038e+04,   3.61393351e+02,  -4.42830585e+03]
      curve_example(1:3,  6)=[9.03265287e+04,   3.54703736e+02,  -4.42640121e+03]
      curve_example(1:3,  7)=[9.03267661e+04,   3.47606556e+02,  -4.42438964e+03]
      curve_example(1:3,  8)=[9.03270154e+04,   3.40119366e+02,  -4.42227798e+03]
      curve_example(1:3,  9)=[9.03272756e+04,   3.32259648e+02,  -4.42007415e+03]
      curve_example(1:3, 10)=[9.03275457e+04,   3.24044882e+02,  -4.41778608e+03]
      curve_example(1:3, 11)=[9.03278248e+04,   3.15492547e+02,  -4.41542172e+03]
      curve_example(1:3, 12)=[9.03281120e+04,   3.06620180e+02,  -4.41298902e+03]
      curve_example(1:3, 13)=[9.03284063e+04,   2.97445812e+02,  -4.41049577e+03]
      curve_example(1:3, 14)=[9.03287068e+04,   2.87987720e+02,  -4.40794970e+03]
      curve_example(1:3, 15)=[9.03290127e+04,   2.78264183e+02,  -4.40535851e+03]
      curve_example(1:3, 16)=[9.03293230e+04,   2.68293479e+02,  -4.40272994e+03]
      curve_example(1:3, 17)=[9.03296368e+04,   2.58093889e+02,  -4.40007169e+03]
      curve_example(1:3, 18)=[9.03299532e+04,   2.47683579e+02,  -4.39739178e+03]
      curve_example(1:3, 19)=[9.03302710e+04,   2.37080275e+02,  -4.39469935e+03]
      curve_example(1:3, 20)=[9.03305892e+04,   2.26301590e+02,  -4.39200383e+03]
      curve_example(1:3, 21)=[9.03309067e+04,   2.15365141e+02,  -4.38931458e+03]
      curve_example(1:3, 22)=[9.03312223e+04,   2.04288542e+02,  -4.38664101e+03]
      curve_example(1:3, 23)=[9.03315350e+04,   1.93089410e+02,  -4.38399251e+03]
      curve_example(1:3, 24)=[9.03318435e+04,   1.81785360e+02,  -4.38137847e+03]
      curve_example(1:3, 25)=[9.03321469e+04,   1.70394008e+02,  -4.37880827e+03]
      curve_example(1:3, 26)=[9.03324440e+04,   1.58932700e+02,  -4.37629219e+03]
      curve_example(1:3, 27)=[9.03327330e+04,   1.47417708e+02,  -4.37384402e+03]
      curve_example(1:3, 28)=[9.03330123e+04,   1.35865047e+02,  -4.37147814e+03]
      curve_example(1:3, 29)=[9.03332802e+04,   1.24290755e+02,  -4.36920849e+03]
      curve_example(1:3, 30)=[9.03335351e+04,   1.12710869e+02,  -4.36704903e+03]
      curve_example(1:3, 31)=[9.03337754e+04,   1.01141427e+02,  -4.36501368e+03]
      curve_example(1:3, 32)=[9.03339993e+04,   8.95984666e+01,  -4.36311639e+03]
      curve_example(1:3, 33)=[9.03342054e+04,   7.80980248e+01,  -4.36137109e+03]
      curve_example(1:3, 34)=[9.03343916e+04,   6.66563277e+01,  -4.35979355e+03]
      curve_example(1:3, 35)=[9.03345553e+04,   5.52903535e+01,  -4.35840693e+03]
      curve_example(1:3, 36)=[9.03346935e+04,   4.40172686e+01,  -4.35723620e+03]
      curve_example(1:3, 37)=[9.03348033e+04,   3.28542395e+01,  -4.35630636e+03]
      curve_example(1:3, 38)=[9.03348816e+04,   2.18184323e+01,  -4.35564238e+03]
      curve_example(1:3, 39)=[9.03349257e+04,   1.09270135e+01,  -4.35526927e+03]
      curve_example(1:3, 40)=[9.03349327e+04,   1.97185216e-01,  -4.35521033e+03]
      curve_example(1:3, 41)=[9.03349027e+04,  -1.03533162e+01,  -4.35546412e+03]
      curve_example(1:3, 42)=[9.03348382e+04,  -2.07063429e+01,  -4.35601009e+03]
      curve_example(1:3, 43)=[9.03347418e+04,  -3.08437366e+01,  -4.35682722e+03]
      curve_example(1:3, 44)=[9.03346157e+04,  -4.07470473e+01,  -4.35789501e+03]
      curve_example(1:3, 45)=[9.03344620e+04,  -5.03953700e+01,  -4.35919767e+03]
      curve_example(1:3, 46)=[9.03342820e+04,  -5.97665699e+01,  -4.36072173e+03]
      curve_example(1:3, 47)=[9.03340776e+04,  -6.88385030e+01,  -4.36245375e+03]
      curve_example(1:3, 48)=[9.03338502e+04,  -7.75890254e+01,  -4.36438029e+03]
      curve_example(1:3, 49)=[9.03336014e+04,  -8.59959929e+01,  -4.36648788e+03]
      curve_example(1:3, 50)=[9.03333329e+04,  -9.40378193e+01,  -4.36876232e+03]
      curve_example(1:3, 51)=[9.03330467e+04,  -1.01695148e+02,  -4.37118624e+03]
      curve_example(1:3, 52)=[9.03327451e+04,  -1.08949179e+02,  -4.37374152e+03]
      curve_example(1:3, 53)=[9.03324300e+04,  -1.15781330e+02,  -4.37641027e+03]
      curve_example(1:3, 54)=[9.03321035e+04,  -1.22174611e+02,  -4.37917646e+03]
      curve_example(1:3, 55)=[9.03317672e+04,  -1.28112745e+02,  -4.38202490e+03]
      curve_example(1:3, 56)=[9.03314231e+04,  -1.33579461e+02,  -4.38494039e+03]
      curve_example(1:3, 57)=[9.03310728e+04,  -1.38558486e+02,  -4.38790772e+03]
      curve_example(1:3, 58)=[9.03307183e+04,  -1.43033093e+02,  -4.39091020e+03]
      curve_example(1:3, 59)=[9.03303637e+04,  -1.46981527e+02,  -4.39391438e+03]
      curve_example(1:3, 60)=[9.03300140e+04,  -1.50378897e+02,  -4.39687642e+03]
      curve_example(1:3, 61)=[9.03296745e+04,  -1.53200268e+02,  -4.39975228e+03]
      curve_example(1:3, 62)=[9.03293511e+04,  -1.55421642e+02,  -4.40249238e+03]
      curve_example(1:3, 63)=[9.03290538e+04,  -1.57025142e+02,  -4.40501072e+03]
      curve_example(1:3, 64)=[9.03287910e+04,  -1.58002754e+02,  -4.40723733e+03]
      curve_example(1:3, 65)=[9.03285524e+04,  -1.58384236e+02,  -4.40925786e+03]
      curve_example(1:3, 66)=[9.03283348e+04,  -1.58190035e+02,  -4.41110171e+03]
      curve_example(1:3, 67)=[9.03281223e+04,  -1.57394493e+02,  -4.41290111e+03]
      curve_example(1:3, 68)=[9.03278895e+04,  -1.55981197e+02,  -4.41487393e+03]
      curve_example(1:3, 69)=[9.03276370e+04,  -1.53968422e+02,  -4.41701290e+03]
      curve_example(1:3, 70)=[9.03273707e+04,  -1.51378789e+02,  -4.41926873e+03]
      curve_example(1:3, 71)=[9.03270957e+04,  -1.48228739e+02,  -4.42159768e+03]
      curve_example(1:3, 72)=[9.03268172e+04,  -1.44533767e+02,  -4.42395682e+03]
      curve_example(1:3, 73)=[9.03265402e+04,  -1.40309379e+02,  -4.42630345e+03]
      curve_example(1:3, 74)=[9.03262682e+04,  -1.35571690e+02,  -4.42860815e+03]
      curve_example(1:3, 75)=[9.03260020e+04,  -1.30337805e+02,  -4.43086286e+03]
      curve_example(1:3, 76)=[9.03257425e+04,  -1.24624914e+02,  -4.43306142e+03]
      curve_example(1:3, 77)=[9.03254903e+04,  -1.18450209e+02,  -4.43519768e+03]
      curve_example(1:3, 78)=[9.03252462e+04,  -1.11830889e+02,  -4.43726550e+03]
      curve_example(1:3, 79)=[9.03250114e+04,  -1.04785598e+02,  -4.43925461e+03]
      curve_example(1:3, 80)=[9.03247881e+04,  -9.73362072e+01,  -4.44114562e+03]
      curve_example(1:3, 81)=[9.03245789e+04,  -8.95050225e+01,  -4.44291794e+03]
      curve_example(1:3, 82)=[9.03243859e+04,  -8.13132958e+01,  -4.44455278e+03]
      curve_example(1:3, 83)=[9.03242105e+04,  -7.27780568e+01,  -4.44603878e+03]
      curve_example(1:3, 84)=[9.03240538e+04,  -6.39152801e+01,  -4.44736639e+03]
      curve_example(1:3, 85)=[9.03239169e+04,  -5.47409401e+01,  -4.44852610e+03]
      curve_example(1:3, 86)=[9.03238009e+04,  -4.52710495e+01,  -4.44950848e+03]
      curve_example(1:3, 87)=[9.03237067e+04,  -3.55224256e+01,  -4.45030642e+03]
      curve_example(1:3, 88)=[9.03236349e+04,  -2.55126491e+01,  -4.45091500e+03]
      curve_example(1:3, 89)=[9.03235859e+04,  -1.52593311e+01,  -4.45132939e+03]
      curve_example(1:3, 90)=[9.03235605e+04,  -4.78008259e+00,  -4.45154478e+03]
      curve_example(1:3, 91)=[9.03235591e+04,   5.90747919e+00,  -4.45155648e+03]
      curve_example(1:3, 92)=[9.03235816e+04,   1.67854883e+01,  -4.45136621e+03]
      curve_example(1:3, 93)=[9.03236267e+04,   2.78357557e+01,  -4.45098396e+03]
      curve_example(1:3, 94)=[9.03236933e+04,   3.90400712e+01,  -4.45042028e+03]
      curve_example(1:3, 95)=[9.03237800e+04,   5.03802243e+01,  -4.44968572e+03]
      curve_example(1:3, 96)=[9.03238856e+04,   6.18380044e+01,  -4.44879081e+03]
      curve_example(1:3, 97)=[9.03240089e+04,   7.33952013e+01,  -4.44774612e+03]
      curve_example(1:3, 98)=[9.03241485e+04,   8.50333725e+01,  -4.44656418e+03]
      curve_example(1:3, 99)=[9.03243018e+04,   9.67331478e+01,  -4.44526560e+03]
      curve_example(1:3,100)=[9.03244662e+04,   1.08474925e+02,  -4.44387300e+03]
      curve_example(1:3,101)=[9.03246390e+04,   1.20239103e+02,  -4.44240897e+03]
      curve_example(1:3,102)=[9.03248176e+04,   1.32006079e+02,  -4.44089613e+03]
      curve_example(1:3,103)=[9.03249992e+04,   1.43756377e+02,  -4.43935783e+03]
      curve_example(1:3,104)=[9.03251805e+04,   1.55471252e+02,  -4.43782170e+03]
      curve_example(1:3,105)=[9.03253582e+04,   1.67132233e+02,  -4.43631656e+03]
      curve_example(1:3,106)=[9.03255288e+04,   1.78720864e+02,  -4.43487100e+03]
      curve_example(1:3,107)=[9.03256891e+04,   1.90218687e+02,  -4.43351362e+03]
      curve_example(1:3,108)=[9.03258355e+04,   2.01607245e+02,  -4.43227299e+03]
      curve_example(1:3,109)=[9.03259649e+04,   2.12868116e+02,  -4.43117731e+03]
      curve_example(1:3,110)=[9.03260749e+04,   2.23983766e+02,  -4.43024509e+03]
      curve_example(1:3,111)=[9.03261647e+04,   2.34937592e+02,  -4.42948462e+03]
      curve_example(1:3,112)=[9.03262333e+04,   2.45713041e+02,  -4.42890369e+03]
      curve_example(1:3,113)=[9.03262797e+04,   2.56293558e+02,  -4.42851003e+03]
      curve_example(1:3,114)=[9.03263030e+04,   2.66658877e+02,  -4.42831278e+03]
      curve_example(1:3,115)=[9.03263013e+04,   2.76773835e+02,  -4.42832760e+03]
      curve_example(1:3,116)=[9.03262779e+04,   2.86615238e+02,  -4.42852587e+03]
      curve_example(1:3,117)=[9.03262493e+04,   2.96200372e+02,  -4.42876817e+03]
      curve_example(1:3,118)=[9.03262065e+04,   3.05491553e+02,  -4.42913049e+03]
      curve_example(1:3,119)=[9.03261464e+04,   3.14459165e+02,  -4.42963924e+03]
      curve_example(1:3,120)=[9.03260832e+04,   3.23108265e+02,  -4.43017487e+03]
      curve_example(1:3,121)=[9.03260183e+04,   3.31428351e+02,  -4.43072424e+03]
      curve_example(1:3,122)=[9.03259467e+04,   3.39395880e+02,  -4.43133126e+03]
      curve_example(1:3,123)=[9.03258683e+04,   3.46987051e+02,  -4.43199513e+03]
      curve_example(1:3,124)=[9.03257838e+04,   3.54181123e+02,  -4.43271107e+03]
      curve_example(1:3,125)=[9.03256937e+04,   3.60961329e+02,  -4.43347455e+03]
      curve_example(1:3,126)=[9.03255985e+04,   3.67311174e+02,  -4.43428104e+03]
      curve_example(1:3,127)=[9.03254992e+04,   3.73214707e+02,  -4.43512212e+03]
      curve_example(1:3,128)=[9.03253979e+04,   3.78657174e+02,  -4.43597997e+03]
      curve_example(1:3,129)=[9.03253056e+04,   3.83622067e+02,  -4.43676227e+03]
      plt_filename = validation_folder//'airfoil_data.png'

    else
      write(*,*) 'Error: No example data set for this number available.'
      stop
    end if

  end subroutine get_curve_example_data


  !####################################################################################################
  !>@brief Provides example data for surfaces.
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 10.11.2018
  !####################################################################################################
  subroutine get_surface_example_data(example_surface,surface_points,degree_s)
    use FLIES_precision, only : rk
    implicit none
    integer              , intent(in   ) :: example_surface
    real(rk), allocatable, intent(  out) :: surface_points(:,:,:)
    integer              , intent(  out) :: degree_s(2)

    if (example_surface == 1) then

      ! *** Data set 1 of Haron2012 as surface
      degree_s = [3,1]
      allocate(surface_points(3,10,3))
      surface_points(1:3, 1, 1)=[0.580720_rk, 2.086880_rk, 0.00000_rk]
      surface_points(1:3, 2, 1)=[3.507550_rk, 2.057340_rk, 0.00000_rk]
      surface_points(1:3, 3, 1)=[5.365850_rk, 3.240510_rk, 0.00000_rk]
      surface_points(1:3, 4, 1)=[7.642280_rk, 6.742730_rk, 0.00000_rk]
      surface_points(1:3, 5, 1)=[9.407670_rk, 7.797160_rk, 0.00000_rk]
      surface_points(1:3, 6, 1)=[11.19630_rk, 7.949490_rk, 0.00000_rk]
      surface_points(1:3, 7, 1)=[13.98370_rk, 6.734560_rk, 0.00000_rk]
      surface_points(1:3, 8, 1)=[15.08595_rk, 4.837520_rk, 0.00000_rk]
      surface_points(1:3, 9, 1)=[16.72470_rk, 2.710410_rk, 0.00000_rk]
      surface_points(1:3,10, 1)=[19.27990_rk, 2.037010_rk, 0.00000_rk]
      surface_points(1:3, 1, 2)=[0.580720_rk, 2.086880_rk, 1.00000_rk]
      surface_points(1:3, 2, 2)=[3.507550_rk, 2.057340_rk, 1.00000_rk]
      surface_points(1:3, 3, 2)=[5.365850_rk, 3.240510_rk, 1.00000_rk]
      surface_points(1:3, 4, 2)=[7.642280_rk, 6.742730_rk, 1.00000_rk]
      surface_points(1:3, 5, 2)=[9.407670_rk, 7.797160_rk, 1.00000_rk]
      surface_points(1:3, 6, 2)=[11.19630_rk, 7.949490_rk, 1.00000_rk]
      surface_points(1:3, 7, 2)=[13.98370_rk, 6.734560_rk, 1.00000_rk]
      surface_points(1:3, 8, 2)=[15.08595_rk, 4.837520_rk, 1.00000_rk]
      surface_points(1:3, 9, 2)=[16.72470_rk, 2.710410_rk, 1.00000_rk]
      surface_points(1:3,10, 2)=[19.27990_rk, 2.037010_rk, 1.00000_rk]
      surface_points(1:3, 1, 3)=[0.580720_rk, 2.086880_rk, 2.00000_rk]
      surface_points(1:3, 2, 3)=[3.507550_rk, 2.057340_rk, 2.00000_rk]
      surface_points(1:3, 3, 3)=[5.365850_rk, 3.240510_rk, 2.00000_rk]
      surface_points(1:3, 4, 3)=[7.642280_rk, 6.742730_rk, 2.00000_rk]
      surface_points(1:3, 5, 3)=[9.407670_rk, 7.797160_rk, 2.00000_rk]
      surface_points(1:3, 6, 3)=[11.19630_rk, 7.949490_rk, 2.00000_rk]
      surface_points(1:3, 7, 3)=[13.98370_rk, 6.734560_rk, 2.00000_rk]
      surface_points(1:3, 8, 3)=[15.08595_rk, 4.837520_rk, 2.00000_rk]
      surface_points(1:3, 9, 3)=[16.72470_rk, 2.710410_rk, 2.00000_rk]
      surface_points(1:3,10, 3)=[19.27990_rk, 2.037010_rk, 2.00000_rk]

    else if (example_surface == 2) then
      degree_s = [3,1]
      allocate(surface_points(3,129,2))
     surface_points(1:3,  1, 1)=[9.03255390e+04,   3.83720531e+02,  -4.43478461e+03]
     surface_points(1:3,  2, 1)=[9.03257093e+04,   3.78839028e+02,  -4.43334241e+03]
     surface_points(1:3,  3, 1)=[9.03258937e+04,   3.73478798e+02,  -4.43177971e+03]
     surface_points(1:3,  4, 1)=[9.03260921e+04,   3.67657639e+02,  -4.43009977e+03]
     surface_points(1:3,  5, 1)=[9.03263038e+04,   3.61393351e+02,  -4.42830585e+03]
     surface_points(1:3,  6, 1)=[9.03265287e+04,   3.54703736e+02,  -4.42640121e+03]
     surface_points(1:3,  7, 1)=[9.03267661e+04,   3.47606556e+02,  -4.42438964e+03]
     surface_points(1:3,  8, 1)=[9.03270154e+04,   3.40119366e+02,  -4.42227798e+03]
     surface_points(1:3,  9, 1)=[9.03272756e+04,   3.32259648e+02,  -4.42007415e+03]
     surface_points(1:3, 10, 1)=[9.03275457e+04,   3.24044882e+02,  -4.41778608e+03]
     surface_points(1:3, 11, 1)=[9.03278248e+04,   3.15492547e+02,  -4.41542172e+03]
     surface_points(1:3, 12, 1)=[9.03281120e+04,   3.06620180e+02,  -4.41298902e+03]
     surface_points(1:3, 13, 1)=[9.03284063e+04,   2.97445812e+02,  -4.41049577e+03]
     surface_points(1:3, 14, 1)=[9.03287068e+04,   2.87987720e+02,  -4.40794970e+03]
     surface_points(1:3, 15, 1)=[9.03290127e+04,   2.78264183e+02,  -4.40535851e+03]
     surface_points(1:3, 16, 1)=[9.03293230e+04,   2.68293479e+02,  -4.40272994e+03]
     surface_points(1:3, 17, 1)=[9.03296368e+04,   2.58093889e+02,  -4.40007169e+03]
     surface_points(1:3, 18, 1)=[9.03299532e+04,   2.47683579e+02,  -4.39739178e+03]
     surface_points(1:3, 19, 1)=[9.03302710e+04,   2.37080275e+02,  -4.39469935e+03]
     surface_points(1:3, 20, 1)=[9.03305892e+04,   2.26301590e+02,  -4.39200383e+03]
     surface_points(1:3, 21, 1)=[9.03309067e+04,   2.15365141e+02,  -4.38931458e+03]
     surface_points(1:3, 22, 1)=[9.03312223e+04,   2.04288542e+02,  -4.38664101e+03]
     surface_points(1:3, 23, 1)=[9.03315350e+04,   1.93089410e+02,  -4.38399251e+03]
     surface_points(1:3, 24, 1)=[9.03318435e+04,   1.81785360e+02,  -4.38137847e+03]
     surface_points(1:3, 25, 1)=[9.03321469e+04,   1.70394008e+02,  -4.37880827e+03]
     surface_points(1:3, 26, 1)=[9.03324440e+04,   1.58932700e+02,  -4.37629219e+03]
     surface_points(1:3, 27, 1)=[9.03327330e+04,   1.47417708e+02,  -4.37384402e+03]
     surface_points(1:3, 28, 1)=[9.03330123e+04,   1.35865047e+02,  -4.37147814e+03]
     surface_points(1:3, 29, 1)=[9.03332802e+04,   1.24290755e+02,  -4.36920849e+03]
     surface_points(1:3, 30, 1)=[9.03335351e+04,   1.12710869e+02,  -4.36704903e+03]
     surface_points(1:3, 31, 1)=[9.03337754e+04,   1.01141427e+02,  -4.36501368e+03]
     surface_points(1:3, 32, 1)=[9.03339993e+04,   8.95984666e+01,  -4.36311639e+03]
     surface_points(1:3, 33, 1)=[9.03342054e+04,   7.80980248e+01,  -4.36137109e+03]
     surface_points(1:3, 34, 1)=[9.03343916e+04,   6.66563277e+01,  -4.35979355e+03]
     surface_points(1:3, 35, 1)=[9.03345553e+04,   5.52903535e+01,  -4.35840693e+03]
     surface_points(1:3, 36, 1)=[9.03346935e+04,   4.40172686e+01,  -4.35723620e+03]
     surface_points(1:3, 37, 1)=[9.03348033e+04,   3.28542395e+01,  -4.35630636e+03]
     surface_points(1:3, 38, 1)=[9.03348816e+04,   2.18184323e+01,  -4.35564238e+03]
     surface_points(1:3, 39, 1)=[9.03349257e+04,   1.09270135e+01,  -4.35526927e+03]
     surface_points(1:3, 40, 1)=[9.03349327e+04,   1.97185216e-01,  -4.35521033e+03]
     surface_points(1:3, 41, 1)=[9.03349027e+04,  -1.03533162e+01,  -4.35546412e+03]
     surface_points(1:3, 42, 1)=[9.03348382e+04,  -2.07063429e+01,  -4.35601009e+03]
     surface_points(1:3, 43, 1)=[9.03347418e+04,  -3.08437366e+01,  -4.35682722e+03]
     surface_points(1:3, 44, 1)=[9.03346157e+04,  -4.07470473e+01,  -4.35789501e+03]
     surface_points(1:3, 45, 1)=[9.03344620e+04,  -5.03953700e+01,  -4.35919767e+03]
     surface_points(1:3, 46, 1)=[9.03342820e+04,  -5.97665699e+01,  -4.36072173e+03]
     surface_points(1:3, 47, 1)=[9.03340776e+04,  -6.88385030e+01,  -4.36245375e+03]
     surface_points(1:3, 48, 1)=[9.03338502e+04,  -7.75890254e+01,  -4.36438029e+03]
     surface_points(1:3, 49, 1)=[9.03336014e+04,  -8.59959929e+01,  -4.36648788e+03]
     surface_points(1:3, 50, 1)=[9.03333329e+04,  -9.40378193e+01,  -4.36876232e+03]
     surface_points(1:3, 51, 1)=[9.03330467e+04,  -1.01695148e+02,  -4.37118624e+03]
     surface_points(1:3, 52, 1)=[9.03327451e+04,  -1.08949179e+02,  -4.37374152e+03]
     surface_points(1:3, 53, 1)=[9.03324300e+04,  -1.15781330e+02,  -4.37641027e+03]
     surface_points(1:3, 54, 1)=[9.03321035e+04,  -1.22174611e+02,  -4.37917646e+03]
     surface_points(1:3, 55, 1)=[9.03317672e+04,  -1.28112745e+02,  -4.38202490e+03]
     surface_points(1:3, 56, 1)=[9.03314231e+04,  -1.33579461e+02,  -4.38494039e+03]
     surface_points(1:3, 57, 1)=[9.03310728e+04,  -1.38558486e+02,  -4.38790772e+03]
     surface_points(1:3, 58, 1)=[9.03307183e+04,  -1.43033093e+02,  -4.39091020e+03]
     surface_points(1:3, 59, 1)=[9.03303637e+04,  -1.46981527e+02,  -4.39391438e+03]
     surface_points(1:3, 60, 1)=[9.03300140e+04,  -1.50378897e+02,  -4.39687642e+03]
     surface_points(1:3, 61, 1)=[9.03296745e+04,  -1.53200268e+02,  -4.39975228e+03]
     surface_points(1:3, 62, 1)=[9.03293511e+04,  -1.55421642e+02,  -4.40249238e+03]
     surface_points(1:3, 63, 1)=[9.03290538e+04,  -1.57025142e+02,  -4.40501072e+03]
     surface_points(1:3, 64, 1)=[9.03287910e+04,  -1.58002754e+02,  -4.40723733e+03]
     surface_points(1:3, 65, 1)=[9.03285524e+04,  -1.58384236e+02,  -4.40925786e+03]
     surface_points(1:3, 66, 1)=[9.03283348e+04,  -1.58190035e+02,  -4.41110171e+03]
     surface_points(1:3, 67, 1)=[9.03281223e+04,  -1.57394493e+02,  -4.41290111e+03]
     surface_points(1:3, 68, 1)=[9.03278895e+04,  -1.55981197e+02,  -4.41487393e+03]
     surface_points(1:3, 69, 1)=[9.03276370e+04,  -1.53968422e+02,  -4.41701290e+03]
     surface_points(1:3, 70, 1)=[9.03273707e+04,  -1.51378789e+02,  -4.41926873e+03]
     surface_points(1:3, 71, 1)=[9.03270957e+04,  -1.48228739e+02,  -4.42159768e+03]
     surface_points(1:3, 72, 1)=[9.03268172e+04,  -1.44533767e+02,  -4.42395682e+03]
     surface_points(1:3, 73, 1)=[9.03265402e+04,  -1.40309379e+02,  -4.42630345e+03]
     surface_points(1:3, 74, 1)=[9.03262682e+04,  -1.35571690e+02,  -4.42860815e+03]
     surface_points(1:3, 75, 1)=[9.03260020e+04,  -1.30337805e+02,  -4.43086286e+03]
     surface_points(1:3, 76, 1)=[9.03257425e+04,  -1.24624914e+02,  -4.43306142e+03]
     surface_points(1:3, 77, 1)=[9.03254903e+04,  -1.18450209e+02,  -4.43519768e+03]
     surface_points(1:3, 78, 1)=[9.03252462e+04,  -1.11830889e+02,  -4.43726550e+03]
     surface_points(1:3, 79, 1)=[9.03250114e+04,  -1.04785598e+02,  -4.43925461e+03]
     surface_points(1:3, 80, 1)=[9.03247881e+04,  -9.73362072e+01,  -4.44114562e+03]
     surface_points(1:3, 81, 1)=[9.03245789e+04,  -8.95050225e+01,  -4.44291794e+03]
     surface_points(1:3, 82, 1)=[9.03243859e+04,  -8.13132958e+01,  -4.44455278e+03]
     surface_points(1:3, 83, 1)=[9.03242105e+04,  -7.27780568e+01,  -4.44603878e+03]
     surface_points(1:3, 84, 1)=[9.03240538e+04,  -6.39152801e+01,  -4.44736639e+03]
     surface_points(1:3, 85, 1)=[9.03239169e+04,  -5.47409401e+01,  -4.44852610e+03]
     surface_points(1:3, 86, 1)=[9.03238009e+04,  -4.52710495e+01,  -4.44950848e+03]
     surface_points(1:3, 87, 1)=[9.03237067e+04,  -3.55224256e+01,  -4.45030642e+03]
     surface_points(1:3, 88, 1)=[9.03236349e+04,  -2.55126491e+01,  -4.45091500e+03]
     surface_points(1:3, 89, 1)=[9.03235859e+04,  -1.52593311e+01,  -4.45132939e+03]
     surface_points(1:3, 90, 1)=[9.03235605e+04,  -4.78008259e+00,  -4.45154478e+03]
     surface_points(1:3, 91, 1)=[9.03235591e+04,   5.90747919e+00,  -4.45155648e+03]
     surface_points(1:3, 92, 1)=[9.03235816e+04,   1.67854883e+01,  -4.45136621e+03]
     surface_points(1:3, 93, 1)=[9.03236267e+04,   2.78357557e+01,  -4.45098396e+03]
     surface_points(1:3, 94, 1)=[9.03236933e+04,   3.90400712e+01,  -4.45042028e+03]
     surface_points(1:3, 95, 1)=[9.03237800e+04,   5.03802243e+01,  -4.44968572e+03]
     surface_points(1:3, 96, 1)=[9.03238856e+04,   6.18380044e+01,  -4.44879081e+03]
     surface_points(1:3, 97, 1)=[9.03240089e+04,   7.33952013e+01,  -4.44774612e+03]
     surface_points(1:3, 98, 1)=[9.03241485e+04,   8.50333725e+01,  -4.44656418e+03]
     surface_points(1:3, 99, 1)=[9.03243018e+04,   9.67331478e+01,  -4.44526560e+03]
     surface_points(1:3,100, 1)=[9.03244662e+04,   1.08474925e+02,  -4.44387300e+03]
     surface_points(1:3,101, 1)=[9.03246390e+04,   1.20239103e+02,  -4.44240897e+03]
     surface_points(1:3,102, 1)=[9.03248176e+04,   1.32006079e+02,  -4.44089613e+03]
     surface_points(1:3,103, 1)=[9.03249992e+04,   1.43756377e+02,  -4.43935783e+03]
     surface_points(1:3,104, 1)=[9.03251805e+04,   1.55471252e+02,  -4.43782170e+03]
     surface_points(1:3,105, 1)=[9.03253582e+04,   1.67132233e+02,  -4.43631656e+03]
     surface_points(1:3,106, 1)=[9.03255288e+04,   1.78720864e+02,  -4.43487100e+03]
     surface_points(1:3,107, 1)=[9.03256891e+04,   1.90218687e+02,  -4.43351362e+03]
     surface_points(1:3,108, 1)=[9.03258355e+04,   2.01607245e+02,  -4.43227299e+03]
     surface_points(1:3,109, 1)=[9.03259649e+04,   2.12868116e+02,  -4.43117731e+03]
     surface_points(1:3,110, 1)=[9.03260749e+04,   2.23983766e+02,  -4.43024509e+03]
     surface_points(1:3,111, 1)=[9.03261647e+04,   2.34937592e+02,  -4.42948462e+03]
     surface_points(1:3,112, 1)=[9.03262333e+04,   2.45713041e+02,  -4.42890369e+03]
     surface_points(1:3,113, 1)=[9.03262797e+04,   2.56293558e+02,  -4.42851003e+03]
     surface_points(1:3,114, 1)=[9.03263030e+04,   2.66658877e+02,  -4.42831278e+03]
     surface_points(1:3,115, 1)=[9.03263013e+04,   2.76773835e+02,  -4.42832760e+03]
     surface_points(1:3,116, 1)=[9.03262779e+04,   2.86615238e+02,  -4.42852587e+03]
     surface_points(1:3,117, 1)=[9.03262493e+04,   2.96200372e+02,  -4.42876817e+03]
     surface_points(1:3,118, 1)=[9.03262065e+04,   3.05491553e+02,  -4.42913049e+03]
     surface_points(1:3,119, 1)=[9.03261464e+04,   3.14459165e+02,  -4.42963924e+03]
     surface_points(1:3,120, 1)=[9.03260832e+04,   3.23108265e+02,  -4.43017487e+03]
     surface_points(1:3,121, 1)=[9.03260183e+04,   3.31428351e+02,  -4.43072424e+03]
     surface_points(1:3,122, 1)=[9.03259467e+04,   3.39395880e+02,  -4.43133126e+03]
     surface_points(1:3,123, 1)=[9.03258683e+04,   3.46987051e+02,  -4.43199513e+03]
     surface_points(1:3,124, 1)=[9.03257838e+04,   3.54181123e+02,  -4.43271107e+03]
     surface_points(1:3,125, 1)=[9.03256937e+04,   3.60961329e+02,  -4.43347455e+03]
     surface_points(1:3,126, 1)=[9.03255985e+04,   3.67311174e+02,  -4.43428104e+03]
     surface_points(1:3,127, 1)=[9.03254992e+04,   3.73214707e+02,  -4.43512212e+03]
     surface_points(1:3,128, 1)=[9.03253979e+04,   3.78657174e+02,  -4.43597997e+03]
     surface_points(1:3,129, 1)=[9.03253056e+04,   3.83622067e+02,  -4.43676227e+03]

     surface_points(1:3,  1, 2)=[9.10301071e+04,   3.17309392e+01,  -4.49910363e+03]
     surface_points(1:3,  2, 2)=[9.10301132e+04,   3.14699071e+01,  -4.49905206e+03]
     surface_points(1:3,  3, 2)=[9.10301207e+04,   3.11489159e+01,  -4.49898854e+03]
     surface_points(1:3,  4, 2)=[9.10301296e+04,   3.07699797e+01,  -4.49891361e+03]
     surface_points(1:3,  5, 2)=[9.10301397e+04,   3.03351128e+01,  -4.49882783e+03]
     surface_points(1:3,  6, 2)=[9.10301511e+04,   2.98463296e+01,  -4.49873172e+03]
     surface_points(1:3,  7, 2)=[9.10301636e+04,   2.93056442e+01,  -4.49862584e+03]
     surface_points(1:3,  8, 2)=[9.10301772e+04,   2.87150707e+01,  -4.49851069e+03]
     surface_points(1:3,  9, 2)=[9.10301919e+04,   2.80766230e+01,  -4.49838680e+03]
     surface_points(1:3, 10, 2)=[9.10302075e+04,   2.73923147e+01,  -4.49825465e+03]
     surface_points(1:3, 11, 2)=[9.10302241e+04,   2.66641600e+01,  -4.49811478e+03]
     surface_points(1:3, 12, 2)=[9.10302415e+04,   2.58941828e+01,  -4.49796773e+03]
     surface_points(1:3, 13, 2)=[9.10302597e+04,   2.50844902e+01,  -4.49781410e+03]
     surface_points(1:3, 14, 2)=[9.10302785e+04,   2.42372308e+01,  -4.49765455e+03]
     surface_points(1:3, 15, 2)=[9.10302980e+04,   2.33545533e+01,  -4.49748972e+03]
     surface_points(1:3, 16, 2)=[9.10303181e+04,   2.24386068e+01,  -4.49732026e+03]
     surface_points(1:3, 17, 2)=[9.10303386e+04,   2.14915400e+01,  -4.49714683e+03]
     surface_points(1:3, 18, 2)=[9.10303595e+04,   2.05154862e+01,  -4.49697003e+03]
     surface_points(1:3, 19, 2)=[9.10303808e+04,   1.95125156e+01,  -4.49679038e+03]
     surface_points(1:3, 20, 2)=[9.10304023e+04,   1.84846825e+01,  -4.49660835e+03]
     surface_points(1:3, 21, 2)=[9.10304241e+04,   1.74340413e+01,  -4.49642440e+03]
     surface_points(1:3, 22, 2)=[9.10304460e+04,   1.63626461e+01,  -4.49623899e+03]
     surface_points(1:3, 23, 2)=[9.10304681e+04,   1.52725512e+01,  -4.49605257e+03]
     surface_points(1:3, 24, 2)=[9.10304902e+04,   1.41658109e+01,  -4.49586561e+03]
     surface_points(1:3, 25, 2)=[9.10305124e+04,   1.30444795e+01,  -4.49567857e+03]
     surface_points(1:3, 26, 2)=[9.10305344e+04,   1.19105922e+01,  -4.49549197e+03]
     surface_points(1:3, 27, 2)=[9.10305564e+04,   1.07661089e+01,  -4.49530654e+03]
     surface_points(1:3, 28, 2)=[9.10305780e+04,   9.61297766e+00,  -4.49512365e+03]
     surface_points(1:3, 29, 2)=[9.10305991e+04,   8.45315574e+00,  -4.49494538e+03]
     surface_points(1:3, 30, 2)=[9.10306194e+04,   7.28860117e+00,  -4.49477386e+03]
     surface_points(1:3, 31, 2)=[9.10306387e+04,   6.12127190e+00,  -4.49461122e+03]
     surface_points(1:3, 32, 2)=[9.10306566e+04,   4.95312593e+00,  -4.49445958e+03]
     surface_points(1:3, 33, 2)=[9.10306730e+04,   3.78612122e+00,  -4.49432107e+03]
     surface_points(1:3, 34, 2)=[9.10306876e+04,   2.62224569e+00,  -4.49419799e+03]
     surface_points(1:3, 35, 2)=[9.10307000e+04,   1.46360694e+00,  -4.49409326e+03]
     surface_points(1:3, 36, 2)=[9.10307098e+04,   3.12342525e-01,  -4.49400999e+03]
     surface_points(1:3, 37, 2)=[9.10307168e+04,  -8.29410016e-01,  -4.49395125e+03]
     surface_points(1:3, 38, 2)=[9.10307204e+04,  -1.95951314e+00,  -4.49392014e+03]
     surface_points(1:3, 39, 2)=[9.10307205e+04,  -3.07582930e+00,  -4.49391975e+03]
     surface_points(1:3, 40, 2)=[9.10307166e+04,  -4.17622709e+00,  -4.49395297e+03]
     surface_points(1:3, 41, 2)=[9.10307087e+04,  -5.25866696e+00,  -4.49401960e+03]
     surface_points(1:3, 42, 2)=[9.10306971e+04,  -6.32118002e+00,  -4.49411708e+03]
     surface_points(1:3, 43, 2)=[9.10306823e+04,  -7.36179925e+00,  -4.49424277e+03]
     surface_points(1:3, 44, 2)=[9.10306643e+04,  -8.37853685e+00,  -4.49439415e+03]
     surface_points(1:3, 45, 2)=[9.10306436e+04,  -9.36923035e+00,  -4.49456945e+03]
     surface_points(1:3, 46, 2)=[9.10306202e+04,  -1.03316298e+01,  -4.49476727e+03]
     surface_points(1:3, 47, 2)=[9.10305943e+04,  -1.12634846e+01,  -4.49498623e+03]
     surface_points(1:3, 48, 2)=[9.10305660e+04,  -1.21625442e+01,  -4.49522497e+03]
     surface_points(1:3, 49, 2)=[9.10305356e+04,  -1.30265579e+01,  -4.49548209e+03]
     surface_points(1:3, 50, 2)=[9.10305032e+04,  -1.38532528e+01,  -4.49575604e+03]
     surface_points(1:3, 51, 2)=[9.10304690e+04,  -1.46402665e+01,  -4.49604463e+03]
     surface_points(1:3, 52, 2)=[9.10304334e+04,  -1.53852141e+01,  -4.49634548e+03]
     surface_points(1:3, 53, 2)=[9.10303967e+04,  -1.60857702e+01,  -4.49665628e+03]
     surface_points(1:3, 54, 2)=[9.10303589e+04,  -1.67400474e+01,  -4.49697519e+03]
     surface_points(1:3, 55, 2)=[9.10303204e+04,  -1.73463550e+01,  -4.49730056e+03]
     surface_points(1:3, 56, 2)=[9.10302814e+04,  -1.79030030e+01,  -4.49763075e+03]
     surface_points(1:3, 57, 2)=[9.10302419e+04,  -1.84083014e+01,  -4.49796412e+03]
     surface_points(1:3, 58, 2)=[9.10302023e+04,  -1.88605285e+01,  -4.49829884e+03]
     surface_points(1:3, 59, 2)=[9.10301630e+04,  -1.92576107e+01,  -4.49863105e+03]
     surface_points(1:3, 60, 2)=[9.10301246e+04,  -1.95972550e+01,  -4.49895562e+03]
     surface_points(1:3, 61, 2)=[9.10300877e+04,  -1.98771655e+01,  -4.49926739e+03]
     surface_points(1:3, 62, 2)=[9.10300530e+04,  -2.00951607e+01,  -4.49956063e+03]
     surface_points(1:3, 63, 2)=[9.10300216e+04,  -2.02498071e+01,  -4.49982594e+03]
     surface_points(1:3, 64, 2)=[9.10299943e+04,  -2.03403900e+01,  -4.50005661e+03]
     surface_points(1:3, 65, 2)=[9.10299694e+04,  -2.03683322e+01,  -4.50026728e+03]
     surface_points(1:3, 66, 2)=[9.10299472e+04,  -2.03346379e+01,  -4.50045453e+03]
     surface_points(1:3, 67, 2)=[9.10299269e+04,  -2.02366855e+01,  -4.50062589e+03]
     surface_points(1:3, 68, 2)=[9.10299051e+04,  -2.00724763e+01,  -4.50081033e+03]
     surface_points(1:3, 69, 2)=[9.10298817e+04,  -1.98442345e+01,  -4.50100845e+03]
     surface_points(1:3, 70, 2)=[9.10298572e+04,  -1.95547098e+01,  -4.50121535e+03]
     surface_points(1:3, 71, 2)=[9.10298322e+04,  -1.92058920e+01,  -4.50142629e+03]
     surface_points(1:3, 72, 2)=[9.10298073e+04,  -1.87996541e+01,  -4.50163650e+03]
     surface_points(1:3, 73, 2)=[9.10297831e+04,  -1.83378700e+01,  -4.50184129e+03]
     surface_points(1:3, 74, 2)=[9.10297599e+04,  -1.78224777e+01,  -4.50203747e+03]
     surface_points(1:3, 75, 2)=[9.10297378e+04,  -1.72555174e+01,  -4.50222441e+03]
     surface_points(1:3, 76, 2)=[9.10297168e+04,  -1.66390389e+01,  -4.50240169e+03]
     surface_points(1:3, 77, 2)=[9.10296970e+04,  -1.59750916e+01,  -4.50256887e+03]
     surface_points(1:3, 78, 2)=[9.10296785e+04,  -1.52657261e+01,  -4.50272553e+03]
     surface_points(1:3, 79, 2)=[9.10296613e+04,  -1.45131481e+01,  -4.50287077e+03]
     surface_points(1:3, 80, 2)=[9.10296457e+04,  -1.37199105e+01,  -4.50300261e+03]
     surface_points(1:3, 81, 2)=[9.10296319e+04,  -1.28886131e+01,  -4.50311892e+03]
     surface_points(1:3, 82, 2)=[9.10296202e+04,  -1.20217516e+01,  -4.50321779e+03]
     surface_points(1:3, 83, 2)=[9.10296107e+04,  -1.11214053e+01,  -4.50329806e+03]
     surface_points(1:3, 84, 2)=[9.10296035e+04,  -1.01895496e+01,  -4.50335878e+03]
     surface_points(1:3, 85, 2)=[9.10295988e+04,  -9.22815982e+00,  -4.50339901e+03]
     surface_points(1:3, 86, 2)=[9.10295966e+04,  -8.23921255e+00,  -4.50341781e+03]
     surface_points(1:3, 87, 2)=[9.10295969e+04,  -7.22471342e+00,  -4.50341461e+03]
     surface_points(1:3, 88, 2)=[9.10296000e+04,  -6.18669542e+00,  -4.50338917e+03]
     surface_points(1:3, 89, 2)=[9.10296056e+04,  -5.12719264e+00,  -4.50334125e+03]
     surface_points(1:3, 90, 2)=[9.10296140e+04,  -4.04823917e+00,  -4.50327064e+03]
     surface_points(1:3, 91, 2)=[9.10296250e+04,  -2.95186867e+00,  -4.50317712e+03]
     surface_points(1:3, 92, 2)=[9.10296388e+04,  -1.84009811e+00,  -4.50306121e+03]
     surface_points(1:3, 93, 2)=[9.10296550e+04,  -7.14922805e-01,  -4.50292433e+03]
     surface_points(1:3, 94, 2)=[9.10296735e+04,   4.21663376e-01,  -4.50276799e+03]
     surface_points(1:3, 95, 2)=[9.10296941e+04,   1.56766657e+00,  -4.50259368e+03]
     surface_points(1:3, 96, 2)=[9.10297167e+04,   2.72109292e+00,  -4.50240290e+03]
     surface_points(1:3, 97, 2)=[9.10297410e+04,   3.87994855e+00,  -4.50219714e+03]
     surface_points(1:3, 98, 2)=[9.10297669e+04,   5.04222807e+00,  -4.50197816e+03]
     surface_points(1:3, 99, 2)=[9.10297941e+04,   6.20587986e+00,  -4.50174871e+03]
     surface_points(1:3,100, 2)=[9.10298221e+04,   7.36884080e+00,  -4.50151181e+03]
     surface_points(1:3,101, 2)=[9.10298507e+04,   8.52904773e+00,  -4.50127045e+03]
     surface_points(1:3,102, 2)=[9.10298794e+04,   9.68443752e+00,  -4.50102765e+03]
     surface_points(1:3,103, 2)=[9.10299079e+04,   1.08329680e+01,  -4.50078665e+03]
     surface_points(1:3,104, 2)=[9.10299357e+04,   1.19727164e+01,  -4.50055189e+03]
     surface_points(1:3,105, 2)=[9.10299623e+04,   1.31017911e+01,  -4.50032736e+03]
     surface_points(1:3,106, 2)=[9.10299872e+04,   1.42182908e+01,  -4.50011628e+03]
     surface_points(1:3,107, 2)=[9.10300102e+04,   1.53203141e+01,  -4.49992190e+03]
     surface_points(1:3,108, 2)=[9.10300309e+04,   1.64059596e+01,  -4.49974744e+03]
     surface_points(1:3,109, 2)=[9.10300488e+04,   1.74733231e+01,  -4.49959608e+03]
     surface_points(1:3,110, 2)=[9.10300637e+04,   1.85204272e+01,  -4.49947016e+03]
     surface_points(1:3,111, 2)=[9.10300754e+04,   1.95452180e+01,  -4.49937112e+03]
     surface_points(1:3,112, 2)=[9.10300838e+04,   2.05456377e+01,  -4.49930035e+03]
     surface_points(1:3,113, 2)=[9.10300887e+04,   2.15196273e+01,  -4.49925915e+03]
     surface_points(1:3,114, 2)=[9.10300900e+04,   2.24650709e+01,  -4.49924757e+03]
     surface_points(1:3,115, 2)=[9.10300883e+04,   2.33796413e+01,  -4.49926207e+03]
     surface_points(1:3,116, 2)=[9.10300840e+04,   2.42609605e+01,  -4.49929833e+03]
     surface_points(1:3,117, 2)=[9.10300776e+04,   2.51066877e+01,  -4.49935229e+03]
     surface_points(1:3,118, 2)=[9.10300697e+04,   2.59147271e+01,  -4.49941946e+03]
     surface_points(1:3,119, 2)=[9.10300607e+04,   2.66830946e+01,  -4.49949528e+03]
     surface_points(1:3,120, 2)=[9.10300512e+04,   2.74098088e+01,  -4.49957536e+03]
     surface_points(1:3,121, 2)=[9.10300417e+04,   2.80928924e+01,  -4.49965569e+03]
     surface_points(1:3,122, 2)=[9.10300326e+04,   2.87303430e+01,  -4.49973304e+03]
     surface_points(1:3,123, 2)=[9.10300239e+04,   2.93201255e+01,  -4.49980611e+03]
     surface_points(1:3,124, 2)=[9.10300159e+04,   2.98602042e+01,  -4.49987393e+03]
     surface_points(1:3,125, 2)=[9.10300086e+04,   3.03485455e+01,  -4.49993571e+03]
     surface_points(1:3,126, 2)=[9.10300021e+04,   3.07831157e+01,  -4.49999067e+03]
     surface_points(1:3,127, 2)=[9.10299965e+04,   3.11618812e+01,  -4.50003800e+03]
     surface_points(1:3,128, 2)=[9.10299919e+04,   3.14828084e+01,  -4.50007689e+03]
     surface_points(1:3,129, 2)=[9.10299884e+04,   3.17438634e+01,  -4.50010655e+03]
    end if

  end subroutine get_surface_example_data

end module  example_data
