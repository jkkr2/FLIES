!
!####################################################################################################
!>@brief Module for blending multiple B-spline curves of identical structure into a surface.
!!@author Johannes Rieke (Extended by GitHub Copilot)
!!@version 0.1
!!@date 2026-05-03
!!@description This module provides functionality to create B-spline surfaces by blending
!!            multiple curves that share the same knot vector and number of control points.
!!            The curves are stacked along the v-direction to form a surface.
!####################################################################################################

module FLIES_blend_curves
  use FLIES_precision   , only: rk
  use FLIES_core_curve  , only: b_spline_curve
  use FLIES_core_surface, only: b_spline_surface
  implicit none

  private

  public :: blend_curves_to_surface

contains

  !####################################################################################################
  !>@brief Blends multiple B-spline curves with identical knot vectors and control point counts
  !!       into a single B-spline surface.
  !!
  !!@details This function takes an array of B-spline curves and stacks them along the v-direction
  !!         to create a B-spline surface. All input curves must have:
  !!         - The same degree
  !!         - The same number of control points
  !!         - The same knot vector
  !!         - The same dimensionality (2D or 3D)
  !!
  !!@author Johannes Rieke (Extended by GitHub Copilot)
  !!@version 0.1
  !!@date 2026-05-03
  !####################################################################################################
  subroutine blend_curves_to_surface(curves, surface, u_degree, v_degree)
    implicit none

    ! parameter
    type(b_spline_curve), intent(in)    :: curves(:)          !< array of b-spline curves to blend
    type(b_spline_surface), intent(out) :: surface            !< resulting b-spline surface
    integer, optional, intent(in)       :: u_degree           !< degree in u-direction (from curves)
    integer, optional, intent(in)       :: v_degree           !< degree in v-direction (between curves)

    ! locals
    integer :: i, j, k
    integer :: num_curves
    integer :: num_cpoints_u
    integer :: dimension
    integer :: u_deg, v_deg
    integer :: num_knots_u, num_knots_v
    logical :: is_rational

    ! validation checks
    if (size(curves) < 2) then
      write(*,'("blend_curves_to_surface: At least 2 curves are required! Got ",i4)') size(curves)
      read(*,*)
      stop
    end if

    num_curves = size(curves)
    num_cpoints_u = curves(1)%num_cpoints
    dimension = curves(1)%dimension
    is_rational = curves(1)%rational

    ! check that all curves have compatible properties
    do i = 2, num_curves
      if (curves(i)%num_cpoints /= num_cpoints_u) then
        write(*,'("blend_curves_to_surface: Curve ",i4," has ",i4," control points, expected ",i4)') &
          i, curves(i)%num_cpoints, num_cpoints_u
        read(*,*)
        stop
      end if
      if (curves(i)%dimension /= dimension) then
        write(*,'("blend_curves_to_surface: Curve ",i4," has dimension ",i4,", expected ",i4)') &
          i, curves(i)%dimension, dimension
        read(*,*)
        stop
      end if
      if (curves(i)%degree /= curves(1)%degree) then
        write(*,'("blend_curves_to_surface: Curve ",i4," has degree ",i4,", expected ",i4)') &
          i, curves(i)%degree, curves(1)%degree
        read(*,*)
        stop
      end if
      if (size(curves(i)%knot_vector) /= size(curves(1)%knot_vector)) then
        write(*,'("blend_curves_to_surface: Curve ",i4," has ",i4," knots, expected ",i4)') &
          i, size(curves(i)%knot_vector), size(curves(1)%knot_vector)
        read(*,*)
        stop
      end if
      if (.not. all(abs(curves(i)%knot_vector - curves(1)%knot_vector) < 1.0e-14_rk)) then
        write(*,'("blend_curves_to_surface: Curve ",i4," has different knot vector than curve 1")') i
        read(*,*)
        stop
      end if
      if (curves(i)%rational .neqv. is_rational) then
        write(*,'("blend_curves_to_surface: Curve ",i4," rationality differs from curve 1")') i
        read(*,*)
        stop
      end if
    end do

    ! set degrees
    u_deg = curves(1)%degree
    if (present(v_degree)) then
      v_deg = v_degree
    else
      ! default: use linear interpolation between curves
      v_deg = 1
    end if

    ! set surface properties
    surface%shape_type = 2         ! 2 = surface
    surface%rational = is_rational
    surface%dimension = dimension
    surface%degree(1) = u_deg
    surface%degree(2) = v_deg
    surface%order(1) = u_deg + 1
    surface%order(2) = v_deg + 1
    surface%num_cpoints(1) = num_cpoints_u
    surface%num_cpoints(2) = num_curves
    surface%num_knots(1) = curves(1)%num_knots
    surface%num_knots(2) = num_curves + v_deg + 1

    ! allocate u-direction knot vector (copy from curves)
    allocate(surface%knot_vector%u(surface%num_knots(1)))
    surface%knot_vector%u = curves(1)%knot_vector

    ! allocate and create v-direction knot vector (uniform spacing)
    allocate(surface%knot_vector%v(surface%num_knots(2)))
    call create_knot_vector_v(surface%num_knots(2), v_deg, surface%knot_vector%v)

    ! allocate control points
    allocate(surface%c_points(dimension, num_cpoints_u, num_curves))
    allocate(surface%c_points(dimension, num_cpoints_u, num_curves))

    ! copy control points from curves into surface
    do i = 1, num_curves
      do j = 1, num_cpoints_u
        surface%c_points(1:dimension, j, i) = curves(i)%c_points(1:dimension, j)
      end do
    end do

    ! if additional interpolation curves are needed (for v_degree > 1), create them
    if (v_deg > 1) then
      call interpolate_between_curves(curves, surface, v_deg)
    end if

    return

  end subroutine blend_curves_to_surface


  !####################################################################################################
  !>@brief Creates a uniform knot vector for the v-direction.
  !!@author GitHub Copilot
  !!@version 0.1
  !!@date 2026-05-03
  !####################################################################################################
  subroutine create_knot_vector_v(num_knots, degree, knot_vector)
    implicit none

    ! parameter
    integer, intent(in) :: num_knots          !< total number of knots
    integer, intent(in) :: degree             !< degree of spline in v-direction
    real(rk), intent(out) :: knot_vector(:)   !< output knot vector

    ! locals
    integer :: i
    integer :: num_interior_knots

    ! set clamped knot vector with multiplicity = degree + 1 at start and end
    ! total knots = num_interior_knots + 2*(degree+1)
    num_interior_knots = num_knots - 2*(degree + 1)

    ! fill start with zeros
    knot_vector(1:degree+1) = 0.0_rk

    ! fill interior with uniform spacing
    if (num_interior_knots > 0) then
      do i = 1, num_interior_knots
        knot_vector(degree + 1 + i) = real(i, rk) / real(num_interior_knots + 1, rk)
      end do
    end if

    ! fill end with ones
    knot_vector(num_knots - degree:num_knots) = 1.0_rk

    return

  end subroutine create_knot_vector_v


  !####################################################################################################
  !>@brief Interpolates intermediate curves for higher-order blending (v_degree > 1).
  !!@author GitHub Copilot
  !!@version 0.1
  !!@date 2026-05-03
  !####################################################################################################
  subroutine interpolate_between_curves(curves, surface, v_degree)
    implicit none

    ! parameter
    type(b_spline_curve), intent(in)    :: curves(:)          !< original curves
    type(b_spline_surface), intent(inout) :: surface          !< surface to fill
    integer, intent(in)                 :: v_degree           !< degree in v-direction

    ! For now, store original curves and implement linear interpolation between them
    ! This is a placeholder for more sophisticated interpolation schemes
    ! In a full implementation, this would create intermediate curves using
    ! techniques like Coons patches or Gordon surface interpolation

    ! Currently, the surface control points are already set from the original curves
    ! Additional intermediate control points would be computed here if needed

    return

  end subroutine interpolate_between_curves

end module FLIES_blend_curves
