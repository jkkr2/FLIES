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
!!@version 0.3
!!@date 14.05.2026
!####################################################################################################
module FLIES_core
  use FLIES_precision, only: rk
  implicit none

  private
  public :: get_greville_from_knot_vector
  public :: create_clamped_uniform_knot_vector
  public :: find_knot_span
  public :: compute_knot_vector_from_params

  ! -------------------------------------------------------------------------------------------------
  ! private parameter
  character(len=*), parameter, private :: shape_type_name(2) = ['curve  ', 'surface']

  !####################################################################################################
  !>@brief This is the super class for a shape.
  !!@author Johannes Rieke
  !!@version 0.4
  !!@date 16.10.2018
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
  !!@version 0.1
  !!@date 16.10.2018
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
  !!@version 0.1
  !!@date    07.05.2026
  !####################################################################################################
  pure function get_greville_from_knot_vector(degree, num_cpoints, knot_vector)
    implicit none
    ! parameter
    integer , intent(in) :: degree
    integer , intent(in) :: num_cpoints
    real(rk), intent(in) :: knot_vector(:)
    real(rk)             :: get_greville_from_knot_vector(num_cpoints)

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
    integer, intent(in)       :: num_knots          !< total number of knots
    integer, intent(in)       :: degree             !< degree of spline in v-direction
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

end module FLIES_core
