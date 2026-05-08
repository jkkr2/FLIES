!####################################################################################################
!>@brief   High level classes for fitting, i.e. interpolation and approximation, of curves and surfaces.
!>@author  Johannes Rieke
!!@version 0.1
!!@date    21.11.2020
!####################################################################################################
module FLIES_core_fitting
  use FLIES_core_curve, only: b_spline_curve
  implicit none

  private


  !####################################################################################################
  !>@brief This is the extended class b-spline curves (one independent parameter u).
  !!@author  Johannes Rieke
  !!@version 0.5
  !!@date    10.02.2021
  !####################################################################################################
  type, public, extends(b_spline_curve) :: b_spline_interpolation

    contains
    procedure, pass(this), public  :: interpolate
    procedure, pass(this), public  :: cubic_interpolate
  end type b_spline_interpolation

  contains

  !####################################################################################################
  !>@brief Creates a b-spline interpolant.
  !!@author  Johannes Rieke
  !!@version 0.6
  !!@date    21.11.2020
  !####################################################################################################
  subroutine interpolate(this, curve_point_list, degree, deriv_s, deriv_e, method)
    use FLIES_precision  , only: rk, eps
    use FLIES_core_curve , only: b_spline_curve
    implicit none
    ! parameter
    class(b_spline_interpolation), intent(inout)           :: this                   !< b-spline curve class
    real(rk)                     , intent(in   )           :: curve_point_list(:,:)  !< index i -> coordinate, index j -> points
    integer                      , intent(in   )           :: degree                 !< desired degree of b-spline
    real(rk)                     , intent(in   ), optional :: deriv_s(3)             !< derivative at starting point
    real(rk)                     , intent(in   ), optional :: deriv_e(3)             !< derivative at ending point
    character(len=*)             , intent(in   ), optional :: method                 !< method for parameterization of curve point list
                                                                                     !! 'chord_length', 'centripetal'

    logical :: fo_end_deriv  !< true if first order end derivatives are defined later
    logical :: rational      !< rational or non-rational b-spline

    ! -------------
    if (present(deriv_s) .or. present(deriv_e)) then
      fo_end_deriv = .true.
    else
      fo_end_deriv = .false.
    end if

    !
    !> initialize the curve
    call this%initialize(degree,rational=.false.,fo_end_deriv=fo_end_deriv,curve_point_list=curve_point_list)

    !
    !> calculate the knots
    call this%create_knots(curve_point_list=curve_point_list, method=method, deriv_s=deriv_s, deriv_e=deriv_e)

    !
    !> compute the control points
    call this%calculate_control_points(curve_point_list)

    return

  end subroutine interpolate



  !####################################################################################################
  !>@brief Creates a cubic b-spline interpolant.
  !!       Corresponds to Piegl1997 chapter 9.2.3
  !!
  !!@author  Johannes Rieke
  !!@version 0.6
  !!@date    10.02.2021
  !####################################################################################################
  subroutine cubic_interpolate(this, curve_point_list, method, alpha_1, alpha_2, tangent_1, tangent_2)
    use FLIES_precision  , only: rk, eps
    use FLIES_core_curve , only: b_spline_curve
    implicit none
    ! parameter
    class(b_spline_interpolation), intent(inout)           :: this                      !< b-spline curve class
    real(rk)                     , intent(in   )           :: curve_point_list(:,:)     !< index i -> coordinate, index j -> points
    character(len=*)             , intent(in   ), optional :: method                    !< method for parameterization of curve point list
                                                                                        !! 'chord_length', 'centripetal'
    real(rk)                     , intent(in   ), optional :: alpha_1                   !< magnitude of natural derivative at starting point
    real(rk)                     , intent(in   ), optional :: alpha_2                   !< magnitude of natural derivative at ending point
    real(rk)                     , intent(in   ), optional :: tangent_1(this%dimension) !< tangent of starting point derivative
    real(rk)                     , intent(in   ), optional :: tangent_2(this%dimension) !< tangent of ending   point derivative

    integer, parameter  :: degree = 3    !< fixed to 3 for cubic C² b-spline interpolation
    logical             :: fo_end_deriv  !< true if first order end derivatives are defined later
    logical             :: rational      !< rational or non-rational b-spline

    ! -------------

    !
    !> initialize the curve
    call this%initialize(degree,rational=.false.,curve_point_list=curve_point_list,fo_end_deriv=.true.)

    !
    !> calculate the knots
    call this%create_knots_cubic(curve_point_list=curve_point_list, method=method)

    !
    !> compute the control points
    if (present(tangent_1) .and. present(tangent_2)) then
      call this%calculate_control_points_cubic(curve_point_list, tangent_1=tangent_1, tangent_2=tangent_2)
    elseif (present(alpha_1) .and. present(alpha_2)) then
      call this%calculate_control_points_cubic(curve_point_list, alpha_1=alpha_1, alpha_2=alpha_2)
    else
      call this%calculate_control_points_cubic(curve_point_list)
    end if

    return

  end subroutine cubic_interpolate


end module FLIES_core_fitting


















