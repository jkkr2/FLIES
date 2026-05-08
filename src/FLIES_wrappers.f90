!####################################################################################################
!>@brief Wrapper module for higher-level geometric helper types based on FLIES core entities.
!!@version 0.1
!!@date 08.05.2026
!####################################################################################################
module FLIES_core_wrappers
  use FLIES_precision   , only : rk, eps
  use FLIES_aux_math    , only : cross_product
  use FLIES_core_surface, only : b_spline_surface
  implicit none

  private

  !##################################################################################################
  !>@brief Datum plane wrapper represented as a linear B-spline surface patch.
  !!
  !!The patch is created as a tensor-product B-spline surface with degree 1 in both parameter
  !!directions and a 2 x 2 control net. The input consists of a reference point on the plane,
  !!the plane normal and the physical dimensions in u and v direction.
  !##################################################################################################
  type, public, extends(b_spline_surface) :: datum_plane_surface
    real(rk) :: reference_point(3) = 0.0_rk                   !< reference point on the datum plane
    real(rk) :: normal(3)          = [0.0_rk, 0.0_rk, 1.0_rk] !< normalized plane normal
    real(rk) :: u_direction(3)     = [1.0_rk, 0.0_rk, 0.0_rk] !< generated unit direction in local u
    real(rk) :: v_direction(3)     = [0.0_rk, 1.0_rk, 0.0_rk] !< generated unit direction in local v
    real(rk) :: dimensions(2)      = 0.0_rk                   !< physical dimensions of the plane patch in u and v
  contains
    procedure, pass(this), public :: create_datum_plane       !< create the datum plane patch from point, normal and dimensions
  end type datum_plane_surface

contains

  !##################################################################################################
  !>@brief Create a datum plane as a degree-1 B-spline surface patch.
  !!
  !!The resulting patch is centered on reference_point and spans the given absolute dimensions in
  !!the generated local u and v directions. Internally an orthonormal in-plane basis is derived
  !!from the supplied normal vector.
  !##################################################################################################
  subroutine create_datum_plane(this, reference_point, normal, dimensions, rational)
    implicit none
    class(datum_plane_surface), intent(inout) :: this              !< datum plane object
    real(rk)                  , intent(in)    :: reference_point(3)!< point located on the plane
    real(rk)                  , intent(in)    :: normal(3)         !< plane normal, does not need to be normalized
    real(rk)                  , intent(in)    :: dimensions(2)     !< absolute dimensions in local u and v
    logical                   , intent(in), optional :: rational   !< create a rational surface representation if true

    logical  :: is_rational
    real(rk) :: plane_normal(3)
    real(rk) :: ref_axis(3)
    real(rk) :: half_u, half_v
    real(rk) :: normal_norm, tangent_norm
    real(rk) :: corner_points(3,2,2)

    is_rational = .false.
    if (present(rational)) is_rational = rational

    normal_norm = norm2(normal)
    if (normal_norm <= eps) then
      write(*,'("create_datum_plane: normal vector must not be zero! Abort!")')
      read(*,*)
      stop
    end if

    half_u = 0.5_rk*abs(dimensions(1))
    half_v = 0.5_rk*abs(dimensions(2))
    if (half_u <= eps .or. half_v <= eps) then
      write(*,'("create_datum_plane: dimensions in u and v must be non-zero! Abort!")')
      read(*,*)
      stop
    end if

    plane_normal = normal/normal_norm
    ref_axis = get_reference_axis(plane_normal)

    this%u_direction = cross_product(ref_axis, plane_normal)
    tangent_norm = norm2(this%u_direction)
    if (tangent_norm <= eps) then
      write(*,'("create_datum_plane: failed to determine in-plane u direction! Abort!")')
      read(*,*)
      stop
    end if
    this%u_direction = this%u_direction/tangent_norm

    this%v_direction = cross_product(plane_normal, this%u_direction)
    this%v_direction = this%v_direction/norm2(this%v_direction)

    corner_points(:,1,1) = reference_point - half_u*this%u_direction - half_v*this%v_direction
    corner_points(:,2,1) = reference_point + half_u*this%u_direction - half_v*this%v_direction
    corner_points(:,1,2) = reference_point - half_u*this%u_direction + half_v*this%v_direction
    corner_points(:,2,2) = reference_point + half_u*this%u_direction + half_v*this%v_direction

    if (allocated(this%parameter_list%u)) deallocate(this%parameter_list%u)
    if (allocated(this%parameter_list%v)) deallocate(this%parameter_list%v)
    if (allocated(this%knot_vector%u  )) deallocate(this%knot_vector%u)
    if (allocated(this%knot_vector%v  )) deallocate(this%knot_vector%v)
    if (allocated(this%c_points       )) deallocate(this%c_points)

    this%shape_type   = 2
    this%rational     = is_rational
    this%fo_end_deriv = .false.
    this%dimension    = 3
    this%degree       = [1, 1]
    this%order        = [2, 2]
    this%num_cpoints  = [2, 2]
    this%num_knots    = [4, 4]

    this%reference_point = reference_point
    this%normal          = plane_normal
    this%dimensions      = [2.0_rk*half_u, 2.0_rk*half_v]

    allocate(this%parameter_list%u(2))
    allocate(this%parameter_list%v(2))
    this%parameter_list%u = [0.0_rk, 1.0_rk]
    this%parameter_list%v = [0.0_rk, 1.0_rk]

    allocate(this%knot_vector%u(4))
    allocate(this%knot_vector%v(4))
    this%knot_vector%u = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
    this%knot_vector%v = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

    if (this%rational) then
      allocate(this%c_points(4,2,2))
      this%c_points(1:3,:,:) = corner_points
      this%c_points(4,:,:)   = 1.0_rk
    else
      allocate(this%c_points(3,2,2))
      this%c_points = corner_points
    end if

    return
  end subroutine create_datum_plane

  !##################################################################################################
  !>@brief Select a Cartesian reference axis least aligned with the plane normal.
  !!
  !!This helper is used to construct a stable in-plane tangent direction by cross product.
  !##################################################################################################
  pure function get_reference_axis(normal) result(axis)
    implicit none
    real(rk), intent(in) :: normal(3) !< normalized plane normal
    real(rk)             :: axis(3)   !< selected Cartesian axis

    if (abs(normal(1)) <= abs(normal(2)) .and. abs(normal(1)) <= abs(normal(3))) then
      axis = [1.0_rk, 0.0_rk, 0.0_rk]
    else if (abs(normal(2)) <= abs(normal(3))) then
      axis = [0.0_rk, 1.0_rk, 0.0_rk]
    else
      axis = [0.0_rk, 0.0_rk, 1.0_rk]
    end if

    return
  end function get_reference_axis

end module FLIES_core_wrappers
