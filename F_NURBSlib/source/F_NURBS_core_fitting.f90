!####################################################################################################
!>@brief   High level classes for fitting, i.e. interpolation and approximation, of curves and surfaces.
!>@author  Johannes Rieke
!!@version 0.1
!!@date    21.11.2020
!####################################################################################################
module F_NURBS_core_fitting
  use F_NURBS_core, only: b_spline_curve
  implicit none

  private


  !####################################################################################################
  !>@brief This is the extended class b-spline curves (one independent parameter u).
  !!@author  Johannes Rieke
  !!@version 0.4
  !!@date    21.11.2020
  !####################################################################################################
  type, public, extends(b_spline_curve) :: b_spline_interpolation

    contains
    procedure, pass(this), public  :: interpolate
  end type b_spline_interpolation

  contains

  !####################################################################################################
  !>@brief Creates a b-spline interpolant.
  !!@author  Johannes Rieke
  !!@version 0.6
  !!@date    21.11.2020
  !####################################################################################################
  subroutine interpolate(this, curve_point_list, degree, deriv_s, deriv_e, method)
    use F_NURBS_precision, only: rk, eps
    use F_NURBS_core     , only: b_spline_curve
    implicit none
    ! parameter
    class(b_spline_interpolation), intent(  out)           :: this                   !< b-spline curve class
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


end module F_NURBS_core_fitting


















