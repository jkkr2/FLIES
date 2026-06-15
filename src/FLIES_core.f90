!
!####################################################################################################
!>@mainpage FLIES - Fortran Library for Interpolating and Evaluating Splines
!!@section Purpose
!!KISS library in pure Fortran for B-Spline generation and interaction. <br>
!! Based on
!!<ul>
!!<li> 'The NURBS Book' from Piegl and Tiller @cite Piegl1997.</li>
!!<li> 'Shape Interrogation for Computer Aided Design and Manufacturing' from Patrikalakis and Maekawa @cite Patrikalakis2001.</li>
!!<li> 'DT_NURBS' US Naval Surface Warfare Center.</li>
!!<li> 'Parameterization Method on B-Spline Curve' H. Haron et. al. 2012 @cite Haron2012.</li>
!!</ul>
!!
!!
!!\section example_one Example of a b-spline interpolation
!!According to data set one from Haron (@cite Haron2012)
!!
!!\htmlonly <style>div.image img[src="Haron2012_data_set_01.png"]{width:1000px;}</style> \endhtmlonly
!!@image html "Haron2012_data_set_01.png" "Data set one of Haron" width=400px
!!\htmlonly <style>div.image img[src="basis_func_order_01.png"]{width:1000px;}</style> \endhtmlonly
!!@image html "basis_func_order_01.png" "Data set one of Haron: non-vanishing basis function of order 1"
!!\htmlonly <style>div.image img[src="basis_func_order_02.png"]{width:1000px;}</style> \endhtmlonly
!!@image html "basis_func_order_02.png" "Data set one of Haron: non-vanishing basis function of order 2"
!!\htmlonly <style>div.image img[src="basis_func_order_03.png"]{width:1000px;}</style> \endhtmlonly
!!@image html "basis_func_order_03.png" "Data set one of Haron: non-vanishing basis function of order 3"
!!\htmlonly <style>div.image img[src="basis_func_order_04.png"]{width:1000px;}</style> \endhtmlonly
!!@image html "basis_func_order_04.png" "Data set one of Haron: non-vanishing basis function of order 4"
!!
!<@ref todo
!####################################################################################################


! #############################################################################
!###############################################################################
!###############################################################################
!####                               FLIES                                   ####
!###           Pure Fortran Non-Uniform Rational B-Spline Library            ###
!###                                                                         ###
!####                                                                       ####
!###############################################################################
!###############################################################################
!###############################################################################


!####################################################################################################
!>@author Johannes Rieke
!####################################################################################################
module FLIES_core
  use FLIES_precision, only: rk
  use FLIES_core_basis_functions, only: BasisFunctionAllFO
  use FLIES_aux_solve, only: solve_banded_linear_equation
  implicit none

  private
  public :: get_greville_from_knot_vector
  public :: create_clamped_uniform_knot_vector
  public :: find_knot_span
  public :: compute_knot_vector_from_params
  public :: fit_points_1d

  ! -------------------------------------------------------------------------------------------------
  ! private parameter
  character(len=*), parameter, private :: shape_type_name(2) = ['curve  ', 'surface']

  !####################################################################################################
  !>@brief This is the super class for a shape.
  !!@author Johannes Rieke
  !####################################################################################################
  type, public :: shape_class
    integer :: shape_type    = 0        !< definition of the shape type (1 = curve, 2 = surface)
    logical :: rational      = .false.  !< true if rational spline, false if non-rational
    logical :: fo_end_deriv  = .false.  !< true if 1st order derivatives at end are set
    integer :: dimension     = 0        !< 2D -> 2, 3D -> 3

    contains
    procedure, pass(this) :: type_name => get_shape_type_name !< get name of shape with type number [1...
  end type shape_class

contains

  !####################################################################################################
  !>@brief Gets the shape type name.
  !!@author Johannes Rieke
  !####################################################################################################
  function get_shape_type_name(this)
    implicit none
    ! parameter
    class(shape_class), intent(in) :: this
    character(len=:), allocatable  :: get_shape_type_name

    if(this%shape_type == 0 .and. this%shape_type > 2) then
      allocate(character(len=5) :: get_shape_type_name)
      get_shape_type_name = 'error'
    else
      allocate(character(len=len_trim(shape_type_name(this%shape_type))) :: get_shape_type_name)
      get_shape_type_name = trim(shape_type_name(this%shape_type))
    end if

    return

  end function get_shape_type_name

  !####################################################################################################
  !>@brief   Returns the Greville abscissae for a 1D knot vector.
  !!@author  Johannes Rieke
  !####################################################################################################
  pure function get_greville_from_knot_vector(degree, num_cpoints, knot_vector)
    implicit none
    ! parameter
    integer , intent(in) :: degree                                     !< degree of the spline
    integer , intent(in) :: num_cpoints                                !< number of control points (num_knots = num_cpoints + degree + 1)
    real(rk), intent(in) :: knot_vector(:)                             !< knot vector (size should be num_cpoints + degree + 1)
    real(rk)             :: get_greville_from_knot_vector(num_cpoints) !< output Greville abscissae (size = num_cpoints)

    integer :: i

    do i = 1, num_cpoints
       get_greville_from_knot_vector(i) = sum(knot_vector(i+1:i+degree))
    end do
    get_greville_from_knot_vector = get_greville_from_knot_vector/real(degree,rk)

    return
  end function get_greville_from_knot_vector

  !####################################################################################################
  !>@brief Creates a uniform, clamped knot vector for the v-direction.
  !!
  !!@details Creates a knot vector with multiplicity = degree+1 at the start and end (clamped),
  !!         and uniform spacing for interior knots. This is the standard approach for
  !!         creating open B-spline knot vectors.
  !!
  !!         Formula:
  !!         - First (degree+1) knots = 0.0
  !!         - Last (degree+1) knots = 1.0
  !!         - Interior knots uniformly spaced
  !!
  !!         inspired by SISL's s1713() and OpenCascade's BSplCLib::BuildKnots().
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  pure function create_clamped_uniform_knot_vector(num_knots, degree) result(knot_vector)
    implicit none

    ! parameter
    integer, intent(in)       :: num_knots              !< total number of knots
    integer, intent(in)       :: degree                 !< degree of spline in v-direction
    real(rk)                  :: knot_vector(num_knots) !< output knot vector

    ! locals
    integer :: i
    integer :: num_interior_knots
    integer :: order

    order = degree + 1

    ! Compute number of interior knots
    ! Total knots = (degree+1) + num_interior_knots + (degree+1)
    num_interior_knots = num_knots - 2 * order

    if (num_interior_knots < 0) then
      knot_vector = 0.0_rk
      return
    end if

    ! Clamped start: first (degree+1) knots = 0.0
    knot_vector(1:order) = 0.0_rk

    ! Interior knots: uniformly spaced between 0 and 1
    if (num_interior_knots > 0) then
      do i = 1, num_interior_knots
        knot_vector(order + i) = real(i, rk) / real(num_interior_knots + 1, rk)
      end do
    end if

    ! Clamped end: last (degree+1) knots = 1.0
    knot_vector(num_knots - degree:num_knots) = 1.0_rk

    return

  end function create_clamped_uniform_knot_vector

  !####################################################################################################
  !>@brief Finds knot span index for a parameter value using binary search.
  !!
  !!@details Based on Piegl & Tiller Algorithm A2.1.
  !!         Returns index i such that knot_vector(i) <= u < knot_vector(i+1).
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  pure integer function find_knot_span(u, degree, knot_vector) result(span)
    implicit none

    real(rk), intent(in) :: u
    integer , intent(in) :: degree
    real(rk), intent(in) :: knot_vector(:)

    integer :: n, low, high, mid

    n = size(knot_vector) - degree - 2

    if (u >= knot_vector(n+2)) then
      span = n + 1
      return
    end if
    if (u <= knot_vector(degree+1)) then
      span = degree + 1
      return
    end if

    low  = degree + 1
    high = n + 2
    mid  = (low + high) / 2

    do while (u < knot_vector(mid) .or. u >= knot_vector(mid+1))
      if (u < knot_vector(mid)) then
        high = mid
      else
        low  = mid
      end if
      mid = (low + high) / 2
    end do

    span = mid

  end function find_knot_span

  !####################################################################################################
  !>@brief Computes a clamped knot vector from parameter values (Piegl & Tiller §9.2 / §9.68).
  !!
  !!@details Handles both interpolation (num_params == num_cpoints) and approximation
  !!         (num_params > num_cpoints) cases.
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine compute_knot_vector_from_params(params, degree, knot_vector)
    implicit none

    real(rk), intent(in)  :: params(:)
    integer , intent(in)  :: degree
    real(rk), intent(out) :: knot_vector(:)

    integer :: num_params, num_knots, num_cpoints, i, j, order

    num_params  = size(params)
    num_knots   = size(knot_vector)
    order       = degree + 1
    num_cpoints = num_knots - order

    knot_vector(1:order)                  = 0.0_rk
    knot_vector(num_knots-degree:num_knots) = 1.0_rk

    if (num_cpoints == num_params) then
      ! Interpolation: averaging (Piegl & Tiller Eq. 9.8)
      do i = 1, num_cpoints - order
        knot_vector(i + order) = sum(params(i+1:i+degree)) / real(degree, rk)
      end do
    else if (num_cpoints < num_params) then
      ! Approximation: distribute interior knots (Piegl & Tiller Eq. 9.69)
      do j = 1, num_cpoints - order
        i = int(real(j, rk) * real(num_params, rk) / real(num_cpoints, rk))
        i = max(1, min(num_params - degree, i))
        knot_vector(j + order) = sum(params(i:i+degree-1)) / real(degree, rk)
      end do
    else
      ! Fallback: uniform
      do i = 1, num_cpoints - order
        knot_vector(i + order) = real(i, rk) / real(num_cpoints - order + 1, rk)
      end do
    end if

  end subroutine compute_knot_vector_from_params


  !####################################################################################################
  !>@brief Solves a 1D B-spline fitting problem: either exact interpolation or endpoint-pinned
  !!       least-squares approximation.
  !!
  !!@details Two paths, selected automatically by comparing num_cp with num_data_points:
  !!
  !!         Interpolation (num_cp == num_data):
  !!           Builds the square collocation matrix N and solves N * P = Q directly
  !!           (Piegl & Tiller §9.2.1).
  !!
  !!         Endpoint-pinned approximation (num_cp < num_data):
  !!           The first and last data points are interpolated exactly; interior points
  !!           are fitted in the least-squares sense (Piegl & Tiller §9.4.1, Algorithm A9.9).
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  function fit_points_1d(data_points, params, num_cp, degree, knot_vector) result(cpoints)
    implicit none

    ! Parameters
    real(rk), intent(in) :: data_points(:,:)  !< (dimension, num_data_points)
    real(rk), intent(in) :: params(:)         !< parameter values for data points
    integer , intent(in) :: num_cp            !< number of control points
    integer , intent(in) :: degree            !< curve degree
    real(rk), intent(in) :: knot_vector(:)    !< knot vector

    ! Result
    real(rk), allocatable :: cpoints(:,:)     !< output control points (dimension, num_cp)

    ! Locals
    integer :: num_data, dim, i, j, k
    integer :: order, knot_span
    integer :: err
    real(rk), allocatable :: N(:,:)
    real(rk), allocatable :: basis(:)
    real(rk), allocatable :: rhs(:,:)
    real(rk), allocatable :: N_hat(:,:)
    real(rk), allocatable :: NtN(:,:)
    real(rk), allocatable :: R_int(:,:)

    num_data = size(data_points, 2)
    dim      = size(data_points, 1)
    order    = degree + 1

    allocate(cpoints(dim, num_cp))
    allocate(N(num_data, num_cp))
    allocate(basis(order))
    N = 0.0_rk

    ! Build full basis function matrix
    do i = 1, num_data
      knot_span = find_knot_span(params(i), degree, knot_vector)
      basis     = BasisFunctionAllFO(degree, knot_vector, knot_span, params(i))
      do j = 1, order
        k = knot_span - degree + j - 1
        if (k >= 1 .and. k <= num_cp) N(i, k) = basis(j)
      end do
    end do

    if (num_cp == num_data) then

      ! ---- Interpolation: solve banded N * P = Q directly (square system) ----
      allocate(rhs(num_data, dim))
      rhs = transpose(data_points)
      call solve_banded_linear_equation(N, degree, degree, b2=rhs, err=err)
      if (err /= 0) then
        write(*,'("fit_points_1d: Interpolation solve failed (singular basis matrix)!")')
        cpoints = 0.0_rk
      else
        cpoints = transpose(rhs)
      end if
      deallocate(rhs)

    else

      ! ---- Endpoint-pinned least-squares (Piegl & Tiller §9.4.1) ----
      cpoints(:, 1)      = data_points(:, 1)
      cpoints(:, num_cp) = data_points(:, num_data)

      if (num_cp > 2 .and. num_data > 2) then
        allocate(N_hat(num_data-2, num_cp-2))
        allocate(R_int(num_data-2, dim))
        allocate(NtN  (num_cp-2,   num_cp-2))
        allocate(rhs  (num_cp-2,   dim))

        N_hat = N(2:num_data-1, 2:num_cp-1)

        do i = 1, num_data-2
          R_int(i, :) = data_points(:, i+1)              &
                      - N(i+1, 1)      * data_points(:, 1)          &
                      - N(i+1, num_cp) * data_points(:, num_data)
        end do

        NtN = matmul(transpose(N_hat), N_hat)
        rhs = matmul(transpose(N_hat), R_int)
        call solve_banded_linear_equation(NtN, degree, degree, b2=rhs, err=err)
        if (err /= 0) then
          write(*,'("fit_points_1d: Constrained approximation solve failed!")')
          do i = 2, num_cp-1
            cpoints(:, i) = data_points(:, 1) + real(i-1, rk) / real(num_cp-1, rk) &
                          * (data_points(:, num_data) - data_points(:, 1))
          end do
        else
          cpoints(:, 2:num_cp-1) = transpose(rhs)
        end if
        deallocate(N_hat, R_int, NtN, rhs)
      end if

    end if

    deallocate(N, basis)

  end function fit_points_1d


end module FLIES_core
