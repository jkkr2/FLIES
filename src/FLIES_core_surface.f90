!####################################################################################################
!>@brief Surface-specific B-spline classes and procedures split from FLIES_core.
!####################################################################################################
module FLIES_core_surface
  use FLIES_precision   , only: rk, eps
  use FLIES_core        , only: shape_class, get_greville_from_knot_vector, find_knot_span
  use FLIES_core_curve  , only: b_spline_curve
  implicit none

  private

  public :: b_spline_surface, b_spline_plane

  ! -------------------------------------------------------------------------------------------------
  ! private types for surface class
  type :: parameter_uv_t
    real(rk), allocatable :: u(:)
    real(rk), allocatable :: v(:)
  end type parameter_uv_t

  type :: knot_vector_uv_t
    real(rk), allocatable :: u(:)
    real(rk), allocatable :: v(:)
  end type knot_vector_uv_t

  !####################################################################################################
  !>@brief This is the extended class b-spline shape for surfaces (two independent parameters u and v).
  !!@author Johannes Rieke
  !####################################################################################################
  type, extends(shape_class) :: b_spline_surface
    integer               :: degree(2)      = 0        !< degree of b-spline                    in u and v direction
    integer               :: order(2)       = 0        !< order  of b-spline, order = degree+1, in u and v direction
    integer               :: num_knots(2)   = 0        !< number of knots in the knot vector    in u and v direction
    integer               :: num_cpoints(2) = 0        !< number of control points              in u and v direction
    type(parameter_uv_t)  :: parameter_list            !< parameters used for knot vector calculation in range of 0...1 for u an v direction
    type(knot_vector_uv_t):: knot_vector               !< 2D vector of knots                    in u and v direction
    real(rk), allocatable :: c_points(:,:,:)           !< 3D array of 2D/3D control points including weights in rational case

    contains
    procedure, pass(this), public  :: create_b_spline_surface                                         !< creates the surface from degree, rational flag and grid points by calling the above
    procedure, pass(this), public  :: destroy                  => destroy_b_spline_surface            !< deallocates all allocatable components and resets scalar members to defaults
    procedure, pass(this)          :: initialize               => initialize_b_spline_surface         !< initializes the surface with degree, rational flag and grid points
    procedure, pass(this), public  :: is_plane                                                        !< returns true if the surface is a plane

    procedure, pass(this), public  :: area                     => calc_surface_area                   !< calculate the surface area by numerical integration
    procedure, pass(this), public  :: create_knots             => create_knots_from_grid_points       !< creates knot vectors from the grid points and parameters
    procedure, pass(this), public  :: calculate_control_points => calculate_control_points_surface    !< solves the interpolation problem and calculates the control points from the grid points
    procedure, pass(this), public  :: calc_u_section_arclength                                        !< calculates the arc-length of a u-section
    procedure, pass(this), public  :: closest_point            => find_closest_point                  !< find the closest point on the surface to a given point in space by numerical optimization
    procedure, pass(this), public  :: compute_bbox             => compute_surface_bbox                !< compute the axis-aligned bounding box of the surface by evaluating the corners of the control net and the Greville points
    procedure, pass(this), private :: evaluate_surface_at_parameter                                   !< compute a point on the surface for given parameters u and v
    procedure, pass(this), private :: evaluate_surface_at_parameters                                  !< compute points on the surface for multiple parameters in u and v, returns the tensor-product grid of all parameter combinations
    procedure, pass(this), public  :: evaluate_derivs          => evaluate_surface_derivatives        !< evaluate partial derivatives of the surface at given parameters u and v, returns dS/du and dS/dv
    procedure, pass(this), public  :: evaluate_second_derivs   => evaluate_surface_second_derivatives !< evaluate second partial derivatives of the surface at given parameters u and v, returns d2S/du2, d2S/dv2 and d2S/dudv
    procedure, pass(this), public  :: normal_surface                                                  !< calculate the normal vector of the surface at given parameters u and v

    procedure, pass(this), public  :: create_offset_line       => create_surface_offset_line          !< creates a curve on the surface at fixed arc-length offset measured along the u-direction from a reference u-line
    procedure, pass(this), public  :: create_offset_line_from_uv => create_surface_offset_line_from_uv !< creates a curve on the surface from a supplied reference uv-trace using constant arc-length offsets along the u-direction
    procedure, pass(this), public  :: extract_curve            => extract_curve_from_surface          !< extracts an isoparametric curve at constant u or v from the surface
    procedure, pass(this), public  :: insert_knot              => insert_knot_b_spline_surface        !< insert a knot r times into the surface in u- or v-direction
    procedure, pass(this), public  :: remove_knot              => remove_knot_b_spline_surface        !< remove a knot r times from the surface in u- or v-direction
    procedure, pass(this), public  :: transform                => transform_b_spline_surface          !< returns a transformed copy of the surface
    procedure, pass(this), public  :: reverse                  => reverse_b_spline_surface            !< returns a copy with the parameterisation direction reversed in u, v, or both
    procedure, pass(this), public  :: split_b_spline_surface                                          !< splits the surface at given parameters in u and v direction and returns the resulting four patches as new surfaces
    procedure, pass(this), public  :: swap_uv                  => swap_uv_b_spline_surface            !< returns a copy with u and v parameters swapped; geometry is identical

    generic, public :: create   => create_b_spline_surface
    generic, public :: evaluate => evaluate_surface_at_parameter, evaluate_surface_at_parameters
    generic, public :: normal   => normal_surface
    generic, public :: split  => split_b_spline_surface
  end type b_spline_surface


  !####################################################################################################
  !>@brief This is the extended class b-spline shape for planes (two independent parameters u and v).
  !!
  !! The b_spline_plane class is a specialization of the b_spline_surface class, specifically designed
  !! to represent planar surfaces. This allows for optimized handling of planar surfaces in geometric
  !! computations. Thus the degree in u and v direction is fixed to 1, the knot vectors are fixed
  !! to [0,0,1,1] and the control points are fixed to the four corners of the plane.
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  type, extends(b_spline_surface) :: b_spline_plane

    contains
    procedure, pass(this), public  :: create_datum_plane                                              !< create the datum plane patch from point, normal and dimensions

    procedure, pass(this), public  :: normal_plane                                                    !< calculate the normal vector of the plane
    procedure, pass(this), public  :: reference_point          => get_plane_reference_point           !< get the reference point of the surface in case it is a plane

    procedure, pass(this), public  :: split_b_spline_plane                                            !< split a plane patch directly without generic spline knot insertion

    generic, public :: create => create_datum_plane
    generic, public :: normal => normal_plane
    generic, public :: split  => split_b_spline_plane
  end type b_spline_plane

contains

  !####################################################################################################
  !>@brief   Deallocates all allocatable components and resets scalar members to their defaults.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    04.06.2026
  !####################################################################################################
  subroutine destroy_b_spline_surface(this)
    implicit none
    class(b_spline_surface), intent(inout) :: this !< b-spline surface class

    this%shape_type   = 0
    this%rational     = .false.
    this%fo_end_deriv = .false.
    this%dimension    = 0
    this%degree       = 0
    this%order        = 0
    this%num_knots    = 0
    this%num_cpoints  = 0

    if (allocated(this%parameter_list%u)) deallocate(this%parameter_list%u)
    if (allocated(this%parameter_list%v)) deallocate(this%parameter_list%v)
    if (allocated(this%knot_vector%u))    deallocate(this%knot_vector%u)
    if (allocated(this%knot_vector%v))    deallocate(this%knot_vector%v)
    if (allocated(this%c_points))         deallocate(this%c_points)

  end subroutine destroy_b_spline_surface


  !####################################################################################################
  !>@brief Initializes the b-spline class with basic data. Surface version.
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 20.12.2017
  !####################################################################################################
  subroutine initialize_b_spline_surface(this, degree, rational, grid_points)
    use FLIES_aux_check   , only : check_srf_point_list
    implicit none
    ! parameter
    class(b_spline_surface), intent(  out) :: this                !< b-spline class
    integer                , intent(in   ) :: degree(2)           !< desired degree of b-spline
    logical                , intent(in   ) :: rational            !< rational or non-rational b-spline
    real(rk)               , intent(in   ) :: grid_points(:,:,:)  !< index i -> coordinate,
                                                                  !! index k -> point circumferential 1...m,
                                                                  !! index l -> point longitudinal    1...n

    ! locals
    integer  :: error_code
    ! ----------------------------------------------------------------------------------------------

    ! *** set degree and order
    this%rational = rational

    !> check grid_point_list on structural consistency
    !! Clamp the requested degree for the validator, because the actual degree is adjusted below
    !! when it exceeds the available number of grid points in one of the parameter directions.
    error_code = check_srf_point_list([min(degree(1), size(grid_points,2)-1), &
                                       min(degree(2), size(grid_points,3)-1)], grid_points)
    if (error_code /= 0) then
      write(*,'("Hit key to abort!")')
      read(*,*)
      stop
    end if

    !> set dimension and number of control points == number of curve points
    this%dimension      = size(grid_points,1)
    this%num_cpoints(1) = size(grid_points,2)
    this%num_cpoints(2) = size(grid_points,3)

    !> check for maximum degree: max_degree = size(grid_points,2) - 1
    if(this%num_cpoints(1)-1 < degree(1)) then
      this%degree(1) = this%num_cpoints(1)-1
      this%order(1)  = this%num_cpoints(1)
      write(*,'("Warning from curve initialization: demanded degree higher than number of points in u-direction - 1!",&
      &         " Degree reduced to ",i4)') this%degree(1)
    else
      this%degree(1) = degree(1)
      this%order(1)  = degree(1) + 1
    end if

    if(this%num_cpoints(2)-1 < degree(2)) then
      this%degree(2) = this%num_cpoints(2)-1
      this%order(2)  = this%num_cpoints(2)
      write(*,'("Warning from curve initialization: demanded degree higher than number of points in v-direction - 1!",&
      &         " Degree reduced to ",i4)') this%degree(2)
    else
      this%degree(2) = degree(2)
      this%order(2)  = degree(2) + 1
    end if

    this%shape_type = 2

    return
  end subroutine initialize_b_spline_surface

  !####################################################################################################
  !>@brief Compute 2D knot vector according to Piegl page 376, equation (9.25) from Piegl @cite Piegl1997
  !!       and data set 1 from Haron @cite Haron2012. <br>
  !!       The grid is parameterized in u and v direction and m parameter vectors in u direction as well
  !!       n parameter vectors in v direction are averaged for each direction u and v by <br>
  !!
  !!       \f$\bar{u}_k=\frac{1}{n}\sum\limits_{l=1}^{n}(\bar{u}_k^l) \text{ with } k=1...m\f$ <br>
  !!
  !!       From these averaged parameters the two knot vectors in u and v direction are computed analogous
  !!       to curves.
  !!
  !>@author  Johannes Rieke
  !!@version 0.5
  !!@date    13.01.2018
  !####################################################################################################
  subroutine create_knots_from_grid_points(this, grid_points, method)
    use FLIES_parameterize, only : parameterize_curve_points
    implicit none
    ! parameter
    class(b_spline_surface), intent(inout)           :: this                    !< b-spline class extended for surface
    real(rk)               , intent(in   )           :: grid_points(:,:,:)      !< index i -> coordinate,
                                                                                !! index k -> point circumferential 1...m,
                                                                                !! index l -> point longitudinal    1...n
    character(len=*)       , intent(in   ), optional :: method                  !< method for parameterization of curve point list
                                                                                !! 'chord_length', 'centripetal'
    ! locals
    integer                   :: i, j
    integer                   :: i_dim
    integer                   :: m, n
    integer                   :: number_of_points(2)
    real(rk)                  :: r_degree
    type para_t
      real(rk), allocatable   :: para(:)
    end type
    type(para_t), allocatable :: parameter_u(:)
    type(para_t), allocatable :: parameter_v(:)

    ! ------------------------------------------------------------------------

    m = size(grid_points,dim=2)
    n = size(grid_points,dim=3)
    allocate(parameter_u(n))
    allocate(parameter_v(m))

    !> step one parameterize the spline points     <br>
    !! 1st loop over all l at constant k           <br>
    !! 2nd calculate parameters for each l         <br>

    i_dim = this%dimension
    if(present(method)) then
!$omp parallel do default(none) private(i) shared(n,parameter_u,grid_points,i_dim,method)
      do i = 1, n
        parameter_u(i)%para = parameterize_curve_points(grid_points(1:i_dim,:,i),method)
      end do
!$omp end parallel do
!$omp parallel do default(none) private(i) shared(m,parameter_v,grid_points,i_dim,method)
      do i = 1, m
        parameter_v(i)%para = parameterize_curve_points(grid_points(1:i_dim,i,:),method)
      end do
!$omp end parallel do
    else
!$omp parallel do default(none) private(i) shared(n,parameter_u,grid_points,i_dim)
      do i = 1, n
        parameter_u(i)%para = parameterize_curve_points(grid_points(1:i_dim,:,i))
      end do
!$omp end parallel do
!$omp parallel do default(none) private(i) shared(m,parameter_v,grid_points,i_dim)
      do i = 1, m
        parameter_v(i)%para = parameterize_curve_points(grid_points(1:i_dim,i,:))
      end do
!$omp end parallel do
    end if

    !> average parameters
    allocate(this%parameter_list%u(m))
    allocate(this%parameter_list%v(n))
!$omp parallel do default(none) private(i,j) shared(m,n,parameter_u,this)
    do i = 1, m
      this%parameter_list%u(i) = 0.0_rk
      do j = 1, n
        this%parameter_list%u(i) = this%parameter_list%u(i) + parameter_u(j)%para(i)
      end do
      this%parameter_list%u(i) = this%parameter_list%u(i)/real(n,rk)
    end do
!$omp end parallel do
!$omp parallel do default(none) private(i,j) shared(m,n,parameter_v,this)
    do i = 1, n
      this%parameter_list%v(i) = 0.0_rk
      do j = 1, m
        this%parameter_list%v(i) = this%parameter_list%v(i) + parameter_v(j)%para(i)
      end do
      this%parameter_list%v(i) = this%parameter_list%v(i)/real(m,rk)
    end do
!$omp end parallel do
    deallocate(parameter_u)
    deallocate(parameter_v)

    !> 3rd obtain knot vectors  for each l         <br>
    !! 4th calculate median knot vector over all l <br>
    number_of_points = [m,n]
    this%num_knots   = number_of_points + this%order    ! order + number of points - order + order

    allocate(this%knot_vector%u(this%num_knots(1)))
    allocate(this%knot_vector%v(this%num_knots(2)))

    !> Set the values from i=1 to order of knot vector to zero.
    this%knot_vector%u(1                               :this%order(1)    )=0.0_rk
    this%knot_vector%v(1                               :this%order(2)    )=0.0_rk
    !> Set the last order values of knot vector to one.
    this%knot_vector%u(this%num_knots(1)-this%degree(1):this%num_knots(1))=1.0_rk
    this%knot_vector%v(this%num_knots(2)-this%degree(2):this%num_knots(2))=1.0_rk

    !> Calculate the averaged values in between.
    r_degree = real(this%degree(1),rk)
    do i = 1, number_of_points(1)-this%order(1)
      this%knot_vector%u(i+this%order(1)) = sum(this%parameter_list%u(i+1:i+this%degree(1))) / r_degree ! averaging
    end do
    r_degree = real(this%degree(2),rk)
    do i = 1, number_of_points(2)-this%order(2)
      this%knot_vector%v(i+this%order(2)) = sum(this%parameter_list%v(i+1:i+this%degree(2))) / r_degree ! averaging
    end do

    return
  end subroutine create_knots_from_grid_points

  !####################################################################################################
  !>@brief   Solve the tensor-product interpolation problem and save the control points of a B-spline
  !!         surface. The interpolation is performed successively in u- and v-direction using the
  !!         existing curve interpolation matrices.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    04.05.2026
  !####################################################################################################
  subroutine calculate_control_points_surface(this, grid_points)
    use FLIES_aux_solve, only : solve_banded_linear_equation
    implicit none
    ! parameter
    class(b_spline_surface), intent(inout) :: this               !< b-spline surface class
    real(rk)               , intent(in   ) :: grid_points(:,:,:) !< index i -> coordinate,
                                                                 !! index j -> point in u,
                                                                 !! index k -> point in v

    ! locals
    type(b_spline_curve)                 :: curve_u
    type(b_spline_curve)                 :: curve_v
    integer                              :: i, j, d
    integer                              :: num_u, num_v
    real(rk), allocatable                :: matrix_u(:,:)
    real(rk), allocatable                :: matrix_v(:,:)
    real(rk), allocatable                :: rhs_u(:,:)
    real(rk), allocatable                :: rhs_v(:,:)
    real(rk), allocatable                :: temp_points(:,:,:)

    ! ----------------------------------------------------------------------------------------------

    if (this%dimension /= size(grid_points,dim=1)) then
      write(*,'("calculate_control_points_surface: initialized dimension and point dimension do not match! Abort!")')
      read(*,*)
      stop
    end if
    if (this%num_cpoints(1) /= size(grid_points,dim=2) .or. &
        this%num_cpoints(2) /= size(grid_points,dim=3)) then
      write(*,'("calculate_control_points_surface: initialized number of points and current point grid do not match! Abort!")')
      read(*,*)
      stop
    end if
    if (.not. allocated(this%parameter_list%u) .or. .not. allocated(this%parameter_list%v) .or. &
        .not. allocated(this%knot_vector%u)   .or. .not. allocated(this%knot_vector%v)) then
      write(*,'("calculate_control_points_surface: parameters and knot vectors must be created before control points are calculated! Abort!")')
      read(*,*)
      stop
    end if

    num_u = this%num_cpoints(1)
    num_v = this%num_cpoints(2)

    ! Build interpolation matrix in u-direction.
    curve_u%dimension = this%dimension
    curve_u%degree = this%degree(1)
    curve_u%order = this%order(1)
    curve_u%num_cpoints = num_u
    curve_u%num_knots = this%num_knots(1)
    curve_u%fo_end_deriv = .false.
    allocate(curve_u%parameter_list(num_u))
    curve_u%parameter_list = this%parameter_list%u
    allocate(curve_u%knot_vector(this%num_knots(1)))
    curve_u%knot_vector = this%knot_vector%u
    call curve_u%build_set_linear_equations(matrix_u)

    allocate(rhs_u(num_u,this%dimension*num_v))
!$omp parallel do collapse(2) default(none) private(j,d) shared(num_v,this,num_u,grid_points,rhs_u)
    do j = 1, num_v
      do d = 1, this%dimension
        rhs_u(1:num_u,(j-1)*this%dimension+d) = grid_points(d,1:num_u,j)
      end do
    end do
!$omp end parallel do
    call solve_banded_linear_equation(matrix_u, this%degree(1), this%degree(1), b2=rhs_u)

    allocate(temp_points(this%dimension,num_u,num_v))
!$omp parallel do collapse(2) default(none) private(j,d) shared(num_v,this,num_u,rhs_u,temp_points)
    do j = 1, num_v
      do d = 1, this%dimension
        temp_points(d,1:num_u,j) = rhs_u(1:num_u,(j-1)*this%dimension+d)
      end do
    end do
!$omp end parallel do

    ! Build interpolation matrix in v-direction.
    curve_v%dimension = this%dimension
    curve_v%degree = this%degree(2)
    curve_v%order = this%order(2)
    curve_v%num_cpoints = num_v
    curve_v%num_knots = this%num_knots(2)
    curve_v%fo_end_deriv = .false.
    allocate(curve_v%parameter_list(num_v))
    curve_v%parameter_list = this%parameter_list%v
    allocate(curve_v%knot_vector(this%num_knots(2)))
    curve_v%knot_vector = this%knot_vector%v
    call curve_v%build_set_linear_equations(matrix_v)

    allocate(rhs_v(num_v,this%dimension*num_u))
!$omp parallel do collapse(2) default(none) private(i,d) shared(num_u,this,num_v,temp_points,rhs_v)
    do i = 1, num_u
      do d = 1, this%dimension
        rhs_v(1:num_v,(i-1)*this%dimension+d) = temp_points(d,i,1:num_v)
      end do
    end do
!$omp end parallel do
    call solve_banded_linear_equation(matrix_v, this%degree(2), this%degree(2), b2=rhs_v)

    if (allocated(this%c_points)) deallocate(this%c_points)
    allocate(this%c_points(this%dimension,num_u,num_v))
!$omp parallel do collapse(2) default(none) private(i,d) shared(num_u,this,num_v,rhs_v)
    do i = 1, num_u
      do d = 1, this%dimension
        this%c_points(d,i,1:num_v) = rhs_v(1:num_v,(i-1)*this%dimension+d)
      end do
    end do
!$omp end parallel do

    deallocate(matrix_u)
    deallocate(matrix_v)
    deallocate(rhs_u)
    deallocate(rhs_v)
    deallocate(temp_points)
    call curve_u%destroy()
    call curve_v%destroy()

    return
  end subroutine calculate_control_points_surface

  !####################################################################################################
  !>@brief Compute a point on the B-spline surface for given parameters u and v.
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 04.05.2026
  !####################################################################################################
  function evaluate_surface_at_parameter(this, para_u, para_v)
    use FLIES_core_basis_functions, only : BasisFunctionAllFO
    implicit none
    ! parameter
    class(b_spline_surface), intent(in) :: this
    real(rk)               , intent(in) :: para_u
    real(rk)               , intent(in) :: para_v
    real(rk)                            :: evaluate_surface_at_parameter(this%dimension)

    ! locals
    integer  :: i, j
    integer  :: knot_index_u, knot_index_v
    real(rk) :: BasFuncU(this%order(1))
    real(rk) :: BasFuncV(this%order(2))
    real(rk) :: tmp_surface_point(this%dimension+1)

    if (para_u < 0.0_rk .or. para_u > 1.0_rk) then
      write(*,'("evaluate_surface_at_parameter: u parameter outside the limit 0...1: ",ES16.8)') para_u
      read(*,*)
      return
    end if
    if (para_v < 0.0_rk .or. para_v > 1.0_rk) then
      write(*,'("evaluate_surface_at_parameter: v parameter outside the limit 0...1: ",ES16.8)') para_v
      read(*,*)
      return
    end if

    knot_index_u = find_knot_span(para_u, this%degree(1), this%knot_vector%u)
    knot_index_v = find_knot_span(para_v, this%degree(2), this%knot_vector%v)

    BasFuncU = BasisFunctionAllFO(this%degree(1), this%knot_vector%u, knot_index_u, para_u)
    BasFuncV = BasisFunctionAllFO(this%degree(2), this%knot_vector%v, knot_index_v, para_v)

    associate(c_points => this%c_points, dimen => this%dimension, order_u => this%order(1), order_v => this%order(2))
    if (this%rational) then
      tmp_surface_point = 0.0_rk
      do j = 1, order_v
        do i = 1, order_u
          tmp_surface_point = tmp_surface_point + BasFuncU(i) * BasFuncV(j) * &
                             [c_points(1:dimen,knot_index_u-order_u+i,knot_index_v-order_v+j) * &
                              c_points(dimen+1,knot_index_u-order_u+i,knot_index_v-order_v+j), &
                              c_points(dimen+1,knot_index_u-order_u+i,knot_index_v-order_v+j)]
        end do
      end do
      evaluate_surface_at_parameter(1:dimen) = tmp_surface_point(1:dimen) / tmp_surface_point(dimen+1)
    else
      evaluate_surface_at_parameter = 0.0_rk
      do j = 1, order_v
        do i = 1, order_u
          evaluate_surface_at_parameter = evaluate_surface_at_parameter + BasFuncU(i) * BasFuncV(j) * &
                                          c_points(1:dimen,knot_index_u-order_u+i,knot_index_v-order_v+j)
        end do
      end do
    end if
    end associate

    return
  end function evaluate_surface_at_parameter

  !####################################################################################################
  !>@brief Compute points on the B-spline surface for multiple parameters in u and v.
  !!       The result contains the tensor-product grid of all parameter combinations.
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 05.05.2026
  !####################################################################################################
  function evaluate_surface_at_parameters(this, para_u, para_v)
    implicit none
    ! parameter
    class(b_spline_surface), intent(in) :: this
    real(rk)               , intent(in) :: para_u(:)
    real(rk)               , intent(in) :: para_v(:)
    real(rk), allocatable               :: evaluate_surface_at_parameters(:,:,:)

    ! locals
    integer :: i, j

    allocate(evaluate_surface_at_parameters(this%dimension, size(para_u), size(para_v)))

!$omp parallel do collapse(2) default(none) private(i,j) shared(this,para_u,para_v,evaluate_surface_at_parameters)
    do j = 1, size(para_v)
      do i = 1, size(para_u)
        evaluate_surface_at_parameters(:,i,j) = evaluate_surface_at_parameter(this, para_u(i), para_v(j))
      end do
    end do
!$omp end parallel do

    return
  end function evaluate_surface_at_parameters

  !####################################################################################################
  !>@brief   Extract an isoparametric B-spline curve from a B-spline surface.
  !!         For direction='u' a curve at constant u is returned, varying in v-direction.
  !!         For direction='v' a curve at constant v is returned, varying in u-direction.
  !!@author  Johannes Rieke
  !####################################################################################################
  function extract_curve_from_surface(this, para, direction) result(curve)
    use FLIES_core_basis_functions, only : BasisFunctionAllFO
    implicit none

    class(b_spline_surface), intent(in) :: this       !< b-spline surface class
    real(rk)               , intent(in) :: para       !< parameter value in range 0...1 at which the curve is extracted
    character(len=*)       , intent(in) :: direction  !< direction of curve extraction: 'u'/'U' or 'v'/'V'
    type(b_spline_curve)                :: curve      !< extracted B-spline curve

    type(b_spline_curve)                :: tmp_curve
    integer                             :: i, j
    integer                             :: knot_index
    integer                             :: cp_start
    integer                             :: cpoint_rows
    character                           :: dir
    real(rk), allocatable               :: basis_func(:)

    if (para < 0.0_rk .or. para > 1.0_rk) then
      write(*,'("extract_curve_from_surface: parameter outside the limit 0...1: ",ES16.8," Aborting.")') para
      stop
    end if
    if (.not. allocated(this%c_points)) then
      write(*,'("extract_curve_from_surface: control points not allocated. Aborting.")')
      stop
    end if

    dir = direction(1:1)

    curve%shape_type   = 1
    curve%rational     = this%rational
    curve%fo_end_deriv = .false.
    curve%dimension    = this%dimension
    cpoint_rows        = size(this%c_points,dim=1)

    if (dir == 'u' .or. dir == 'U') then
      tmp_curve%degree    = this%degree(1)
      tmp_curve%order     = this%order(1)
      tmp_curve%num_knots = this%num_knots(1)
      allocate(tmp_curve%knot_vector(tmp_curve%num_knots))
      tmp_curve%knot_vector = this%knot_vector%u

      knot_index = tmp_curve%find_knot_span_index(para)
      allocate(basis_func(this%order(1)))
      basis_func = BasisFunctionAllFO(this%degree(1), this%knot_vector%u, knot_index, para)
      cp_start = knot_index - this%degree(1)

      curve%degree      = this%degree(2)
      curve%order       = this%order(2)
      curve%num_knots   = this%num_knots(2)
      curve%num_cpoints = this%num_cpoints(2)
      if (allocated(this%parameter_list%v)) then
        allocate(curve%parameter_list(curve%num_cpoints))
        curve%parameter_list = this%parameter_list%v
      end if
      allocate(curve%knot_vector(curve%num_knots))
      curve%knot_vector = this%knot_vector%v
      allocate(curve%c_points(cpoint_rows,curve%num_cpoints))
      curve%c_points = 0.0_rk

      do j = 1, curve%num_cpoints
        do i = 1, this%order(1)
          curve%c_points(:,j) = curve%c_points(:,j) + basis_func(i) * this%c_points(:,cp_start+i-1,j)
        end do
      end do

      deallocate(basis_func)
      deallocate(tmp_curve%knot_vector)

    else if (dir == 'v' .or. dir == 'V') then
      tmp_curve%degree    = this%degree(2)
      tmp_curve%order     = this%order(2)
      tmp_curve%num_knots = this%num_knots(2)
      allocate(tmp_curve%knot_vector(tmp_curve%num_knots))
      tmp_curve%knot_vector = this%knot_vector%v

      knot_index = tmp_curve%find_knot_span_index(para)
      allocate(basis_func(this%order(2)))
      basis_func = BasisFunctionAllFO(this%degree(2), this%knot_vector%v, knot_index, para)
      cp_start = knot_index - this%degree(2)

      curve%degree      = this%degree(1)
      curve%order       = this%order(1)
      curve%num_knots   = this%num_knots(1)
      curve%num_cpoints = this%num_cpoints(1)
      if (allocated(this%parameter_list%u)) then
        allocate(curve%parameter_list(curve%num_cpoints))
        curve%parameter_list = this%parameter_list%u
      end if
      allocate(curve%knot_vector(curve%num_knots))
      curve%knot_vector = this%knot_vector%u
      allocate(curve%c_points(cpoint_rows,curve%num_cpoints))
      curve%c_points = 0.0_rk

      do i = 1, curve%num_cpoints
        do j = 1, this%order(2)
          curve%c_points(:,i) = curve%c_points(:,i) + basis_func(j) * this%c_points(:,i,cp_start+j-1)
        end do
      end do

      deallocate(basis_func)
      deallocate(tmp_curve%knot_vector)

    else
      stop
    end if

    return
  end function extract_curve_from_surface

  !####################################################################################################
  !>@brief Evaluate partial derivatives of a B-spline surface at (u,v).
  !!
  !! Computes dS/du and dS/dv analytically using the B-spline derivative basis functions.
  !! This method uses the analytical derivative formula (Piegl & Tiller, Eq. A2.3):
  !! \f[
  !!   \frac{\partial \mathbf{S}}{\partial u}(u,v) = \sum_i \sum_j N'_{i,p}(u) \, N_{j,q}(v) \, \mathbf{P}_{i,j}
  !! \f]
  !! \f[
  !!   \frac{\partial \mathbf{S}}{\partial v}(u,v) = \sum_i \sum_j N_{i,p}(u) \, N'_{j,q}(v) \, \mathbf{P}_{i,j}
  !! \f]
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine evaluate_surface_derivatives(this, u, v, deriv_u, deriv_v)
    use FLIES_core_basis_functions, only: BasisFunctionAllFO, BasisFunctionDerAllFO
    implicit none
    ! parameters
    class(b_spline_surface), intent(in)  :: this       !< The B-spline surface
    real(rk),                intent(in)  :: u          !< Parameter u
    real(rk),                intent(in)  :: v          !< Parameter v
    real(rk),                intent(out) :: deriv_u(3) !< Partial derivative dS/du
    real(rk),                intent(out) :: deriv_v(3) !< Partial derivative dS/dv
    ! local variables
    integer  :: kidx_u, kidx_v
    integer  :: iu, iv
    real(rk), allocatable :: BasU(:), BasV(:)
    real(rk), allocatable :: DerBasU(:), DerBasV(:)

    if (u < 0.0_rk .or. u > 1.0_rk) then
      write(*,'("evaluate_surface_derivatives: u parameter outside [0,1]: ",ES16.8)') u
      deriv_u = 0.0_rk
      deriv_v = 0.0_rk
      return
    end if
    if (v < 0.0_rk .or. v > 1.0_rk) then
      write(*,'("evaluate_surface_derivatives: v parameter outside [0,1]: ",ES16.8)') v
      deriv_u = 0.0_rk
      deriv_v = 0.0_rk
      return
    end if

    ! Find knot span indices
    kidx_u = find_knot_span(u, this%degree(1), this%knot_vector%u)
    kidx_v = find_knot_span(v, this%degree(2), this%knot_vector%v)

    ! Evaluate basis functions and their derivatives
    allocate(BasU(this%order(1)))
    allocate(BasV(this%order(2)))
    allocate(DerBasU(this%order(1)))
    allocate(DerBasV(this%order(2)))

    BasU    = BasisFunctionAllFO   (this%degree(1), this%knot_vector%u, kidx_u, u)
    BasV    = BasisFunctionAllFO   (this%degree(2), this%knot_vector%v, kidx_v, v)
    DerBasU = BasisFunctionDerAllFO(this%degree(1), this%knot_vector%u, kidx_u, u)
    DerBasV = BasisFunctionDerAllFO(this%degree(2), this%knot_vector%v, kidx_v, v)

    ! Compute partial derivatives
    deriv_u = 0.0_rk
    deriv_v = 0.0_rk
    do iv = 1, this%order(2)
      do iu = 1, this%order(1)
        deriv_u = deriv_u + DerBasU(iu) * BasV(iv) * &
                  this%c_points(1:this%dimension, kidx_u-this%order(1)+iu, kidx_v-this%order(2)+iv)
        deriv_v = deriv_v + BasU(iu) * DerBasV(iv) * &
                  this%c_points(1:this%dimension, kidx_u-this%order(1)+iu, kidx_v-this%order(2)+iv)
      end do
    end do

    deallocate(BasU, BasV, DerBasU, DerBasV)

  end subroutine evaluate_surface_derivatives

  !####################################################################################################
  !>@brief Evaluate second partial derivatives of a B-spline surface at (u,v).
  !!
  !! Computes d²S/du², d²S/dudv and d²S/dv² analytically using the B-spline second-derivative
  !! basis functions (Piegl & Tiller recurrence applied twice).
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine evaluate_surface_second_derivatives(this, u, v, deriv_uu, deriv_uv, deriv_vv)
    use FLIES_core_basis_functions, only: BasisFunctionAllFO, BasisFunctionDerAllFO, &
                                          BasisFunctionDer2AllFO
    implicit none
    class(b_spline_surface), intent(in)  :: this
    real(rk),                intent(in)  :: u
    real(rk),                intent(in)  :: v
    real(rk),                intent(out) :: deriv_uu(3)  !< d²S/du²
    real(rk),                intent(out) :: deriv_uv(3)  !< d²S/du dv
    real(rk),                intent(out) :: deriv_vv(3)  !< d²S/dv²
    ! locals
    integer  :: kidx_u, kidx_v, iu, iv
    real(rk), allocatable :: BasU(:), BasV(:)
    real(rk), allocatable :: DerBasU(:),  DerBasV(:)
    real(rk), allocatable :: Der2BasU(:), Der2BasV(:)

    deriv_uu = 0.0_rk
    deriv_uv = 0.0_rk
    deriv_vv = 0.0_rk

    kidx_u = find_knot_span(u, this%degree(1), this%knot_vector%u)
    kidx_v = find_knot_span(v, this%degree(2), this%knot_vector%v)

    allocate(BasU(this%order(1)))
    allocate(BasV(this%order(2)))
    allocate(DerBasU(this%order(1)))
    allocate(DerBasV(this%order(2)))
    allocate(Der2BasU(this%order(1)))
    allocate(Der2BasV(this%order(2)))

    BasU     = BasisFunctionAllFO   (this%degree(1), this%knot_vector%u, kidx_u, u)
    BasV     = BasisFunctionAllFO   (this%degree(2), this%knot_vector%v, kidx_v, v)
    DerBasU  = BasisFunctionDerAllFO (this%degree(1), this%knot_vector%u, kidx_u, u)
    DerBasV  = BasisFunctionDerAllFO (this%degree(2), this%knot_vector%v, kidx_v, v)
    Der2BasU = BasisFunctionDer2AllFO(this%degree(1), this%knot_vector%u, kidx_u, u)
    Der2BasV = BasisFunctionDer2AllFO(this%degree(2), this%knot_vector%v, kidx_v, v)

    do iv = 1, this%order(2)
      do iu = 1, this%order(1)
        deriv_uu(:) = deriv_uu(:) + Der2BasU(iu) * BasV(iv) * &
                      this%c_points(:, kidx_u-this%order(1)+iu, kidx_v-this%order(2)+iv)
        deriv_uv(:) = deriv_uv(:) + DerBasU(iu) * DerBasV(iv) * &
                      this%c_points(:, kidx_u-this%order(1)+iu, kidx_v-this%order(2)+iv)
        deriv_vv(:) = deriv_vv(:) + BasU(iu) * Der2BasV(iv) * &
                      this%c_points(:, kidx_u-this%order(1)+iu, kidx_v-this%order(2)+iv)
      end do
    end do

    deallocate(BasU, BasV, DerBasU, DerBasV, Der2BasU, Der2BasV)

  end subroutine evaluate_surface_second_derivatives

  !####################################################################################################
  !>@brief   Insert a knot r times into a B-spline surface in u- or v-direction.
  !!@author  Johannes Rieke
  !####################################################################################################
  function insert_knot_b_spline_surface(this, para, direction, r) result(refined_surface)
    implicit none
    ! parameter
    class(b_spline_surface), intent(in)  :: this            !< b-spline surface class
    real(rk)               , intent(in)  :: para            !< knot value to insert
    character(len=*)       , intent(in)  :: direction       !< split direction: 'u' or 'v'
    integer                , intent(in)  :: r               !< number of insertions
    type(b_spline_surface)               :: refined_surface !< refined surface

    ! locals
    type(b_spline_curve) :: curve_in
    type(b_spline_curve) :: curve_out
    integer              :: i, j
    integer              :: cpoint_rows
    character            :: dir

    if (r < 0) then
      write(*,'("insert_knot_b_spline_surface: number of insertions must be non-negative! Abort!")')
      read(*,*)
      stop
    end if

    dir = direction(1:1)
    cpoint_rows = size(this%c_points,dim=1)

    refined_surface%shape_type   = 2
    refined_surface%rational     = this%rational
    refined_surface%fo_end_deriv = .false.
    refined_surface%dimension    = this%dimension
    refined_surface%degree       = this%degree
    refined_surface%order        = this%order

    if (dir == 'u' .or. dir == 'U') then
      refined_surface%num_cpoints = [this%num_cpoints(1)+r, this%num_cpoints(2)]
      refined_surface%num_knots   = [this%num_knots(1)+r, this%num_knots(2)]

      allocate(refined_surface%knot_vector%u(refined_surface%num_knots(1)))
      allocate(refined_surface%knot_vector%v(refined_surface%num_knots(2)))
      allocate(refined_surface%c_points(cpoint_rows, refined_surface%num_cpoints(1), refined_surface%num_cpoints(2)))
      refined_surface%knot_vector%v = this%knot_vector%v

      do j = 1, this%num_cpoints(2)
        curve_in%shape_type   = 1
        curve_in%rational     = this%rational
        curve_in%fo_end_deriv = .false.
        curve_in%dimension    = this%dimension
        curve_in%degree       = this%degree(1)
        curve_in%order        = this%order(1)
        curve_in%num_cpoints  = this%num_cpoints(1)
        curve_in%num_knots    = this%num_knots(1)
        allocate(curve_in%knot_vector(this%num_knots(1)))
        allocate(curve_in%c_points(cpoint_rows, this%num_cpoints(1)))
        curve_in%knot_vector = this%knot_vector%u
        curve_in%c_points    = this%c_points(:,:,j)

        curve_out = curve_in%insert_knot(para, r)
        if (j == 1) refined_surface%knot_vector%u = curve_out%knot_vector
        refined_surface%c_points(:,:,j) = curve_out%c_points

        call curve_in%destroy()
        call curve_out%destroy()
      end do

    else if (dir == 'v' .or. dir == 'V') then
      refined_surface%num_cpoints = [this%num_cpoints(1), this%num_cpoints(2)+r]
      refined_surface%num_knots   = [this%num_knots(1), this%num_knots(2)+r]

      allocate(refined_surface%knot_vector%u(refined_surface%num_knots(1)))
      allocate(refined_surface%knot_vector%v(refined_surface%num_knots(2)))
      allocate(refined_surface%c_points(cpoint_rows, refined_surface%num_cpoints(1), refined_surface%num_cpoints(2)))
      refined_surface%knot_vector%u = this%knot_vector%u

      do i = 1, this%num_cpoints(1)
        curve_in%shape_type   = 1
        curve_in%rational     = this%rational
        curve_in%fo_end_deriv = .false.
        curve_in%dimension    = this%dimension
        curve_in%degree       = this%degree(2)
        curve_in%order        = this%order(2)
        curve_in%num_cpoints  = this%num_cpoints(2)
        curve_in%num_knots    = this%num_knots(2)
        allocate(curve_in%knot_vector(this%num_knots(2)))
        allocate(curve_in%c_points(cpoint_rows, this%num_cpoints(2)))
        curve_in%knot_vector = this%knot_vector%v
        curve_in%c_points    = this%c_points(:,i,:)

        curve_out = curve_in%insert_knot(para, r)
        if (i == 1) refined_surface%knot_vector%v = curve_out%knot_vector
        refined_surface%c_points(:,i,:) = curve_out%c_points

        call curve_in%destroy()
        call curve_out%destroy()
      end do

    else
      write(*,'("insert_knot_b_spline_surface: direction must be ''u'' or ''v''! Abort!")')
      read(*,*)
      stop
    end if

    return
  end function insert_knot_b_spline_surface


  !####################################################################################################
  !>@brief   Remove a knot u from a B-spline surface r times in u- or v-direction.
  !!         Each isoparametric curve in the perpendicular direction is treated independently
  !!         using the curve remove_knot method (Piegl1997 algorithm A5.8). Only removals that
  !!         keep every curve within the given tolerance are applied; the actual number removed
  !!         may be less than r.
  !!
  !!@author  Johannes Rieke
  !####################################################################################################
  function remove_knot_b_spline_surface(this, para, direction, r, tol) result(refined_surface)
    implicit none
    ! parameter
    class(b_spline_surface), intent(in)  :: this            !< b-spline surface class
    real(rk)               , intent(in)  :: para            !< knot value to remove
    character(len=*)       , intent(in)  :: direction       !< direction: 'u' or 'v'
    integer                , intent(in)  :: r               !< number of removals requested
    real(rk)               , intent(in)  :: tol             !< geometric tolerance for removal
    type(b_spline_surface)               :: refined_surface !< surface with knot removed

    ! locals
    type(b_spline_curve) :: curve_in
    type(b_spline_curve) :: curve_out
    integer              :: i, j
    integer              :: remcnt
    integer              :: min_removed
    integer              :: cpoint_rows
    character            :: dir

    dir         = direction(1:1)
    cpoint_rows = size(this%c_points, dim=1)

    refined_surface%shape_type   = 2
    refined_surface%rational     = this%rational
    refined_surface%fo_end_deriv = .false.
    refined_surface%dimension    = this%dimension
    refined_surface%degree       = this%degree
    refined_surface%order        = this%order

    if (dir == 'u' .or. dir == 'U') then

      !> First pass: determine the minimum number of removals accepted across all v-curves.
      !!  All isoparametric u-curves share the same u-knot vector, so the feasible removal
      !!  count is the minimum over all curves.
      min_removed = r
      do j = 1, this%num_cpoints(2)
        curve_in%shape_type   = 1
        curve_in%rational     = this%rational
        curve_in%fo_end_deriv = .false.
        curve_in%dimension    = this%dimension
        curve_in%degree       = this%degree(1)
        curve_in%order        = this%order(1)
        curve_in%num_cpoints  = this%num_cpoints(1)
        curve_in%num_knots    = this%num_knots(1)
        allocate(curve_in%knot_vector(this%num_knots(1)))
        allocate(curve_in%c_points(cpoint_rows, this%num_cpoints(1)))
        curve_in%knot_vector = this%knot_vector%u
        curve_in%c_points    = this%c_points(:,:,j)
        curve_out = curve_in%remove_knot(para, r, tol)
        remcnt = this%num_knots(1) - curve_out%num_knots
        min_removed = min(min_removed, remcnt)
        call curve_in%destroy()
        call curve_out%destroy()
      end do

      if (min_removed == 0) then
        refined_surface = this
        return
      end if

      refined_surface%num_cpoints = [this%num_cpoints(1)-min_removed, this%num_cpoints(2)]
      refined_surface%num_knots   = [this%num_knots(1)  -min_removed, this%num_knots(2)]

      allocate(refined_surface%knot_vector%u(refined_surface%num_knots(1)))
      allocate(refined_surface%knot_vector%v(refined_surface%num_knots(2)))
      allocate(refined_surface%c_points(cpoint_rows, refined_surface%num_cpoints(1), refined_surface%num_cpoints(2)))
      refined_surface%knot_vector%v = this%knot_vector%v

      !> Second pass: apply min_removed removals to every u-curve.
      do j = 1, this%num_cpoints(2)
        curve_in%shape_type   = 1
        curve_in%rational     = this%rational
        curve_in%fo_end_deriv = .false.
        curve_in%dimension    = this%dimension
        curve_in%degree       = this%degree(1)
        curve_in%order        = this%order(1)
        curve_in%num_cpoints  = this%num_cpoints(1)
        curve_in%num_knots    = this%num_knots(1)
        allocate(curve_in%knot_vector(this%num_knots(1)))
        allocate(curve_in%c_points(cpoint_rows, this%num_cpoints(1)))
        curve_in%knot_vector = this%knot_vector%u
        curve_in%c_points    = this%c_points(:,:,j)
        curve_out = curve_in%remove_knot(para, min_removed, tol)
        if (j == 1) refined_surface%knot_vector%u = curve_out%knot_vector
        refined_surface%c_points(:,:,j) = curve_out%c_points
        call curve_in%destroy()
        call curve_out%destroy()
      end do

    else if (dir == 'v' .or. dir == 'V') then

      !> First pass: determine the minimum number of removals accepted across all u-curves.
      min_removed = r
      do i = 1, this%num_cpoints(1)
        curve_in%shape_type   = 1
        curve_in%rational     = this%rational
        curve_in%fo_end_deriv = .false.
        curve_in%dimension    = this%dimension
        curve_in%degree       = this%degree(2)
        curve_in%order        = this%order(2)
        curve_in%num_cpoints  = this%num_cpoints(2)
        curve_in%num_knots    = this%num_knots(2)
        allocate(curve_in%knot_vector(this%num_knots(2)))
        allocate(curve_in%c_points(cpoint_rows, this%num_cpoints(2)))
        curve_in%knot_vector = this%knot_vector%v
        curve_in%c_points    = this%c_points(:,i,:)
        curve_out = curve_in%remove_knot(para, r, tol)
        remcnt = this%num_knots(2) - curve_out%num_knots
        min_removed = min(min_removed, remcnt)
        call curve_in%destroy()
        call curve_out%destroy()
      end do

      if (min_removed == 0) then
        refined_surface = this
        return
      end if

      refined_surface%num_cpoints = [this%num_cpoints(1), this%num_cpoints(2)-min_removed]
      refined_surface%num_knots   = [this%num_knots(1),   this%num_knots(2)  -min_removed]

      allocate(refined_surface%knot_vector%u(refined_surface%num_knots(1)))
      allocate(refined_surface%knot_vector%v(refined_surface%num_knots(2)))
      allocate(refined_surface%c_points(cpoint_rows, refined_surface%num_cpoints(1), refined_surface%num_cpoints(2)))
      refined_surface%knot_vector%u = this%knot_vector%u

      !> Second pass: apply min_removed removals to every v-curve.
      do i = 1, this%num_cpoints(1)
        curve_in%shape_type   = 1
        curve_in%rational     = this%rational
        curve_in%fo_end_deriv = .false.
        curve_in%dimension    = this%dimension
        curve_in%degree       = this%degree(2)
        curve_in%order        = this%order(2)
        curve_in%num_cpoints  = this%num_cpoints(2)
        curve_in%num_knots    = this%num_knots(2)
        allocate(curve_in%knot_vector(this%num_knots(2)))
        allocate(curve_in%c_points(cpoint_rows, this%num_cpoints(2)))
        curve_in%knot_vector = this%knot_vector%v
        curve_in%c_points    = this%c_points(:,i,:)
        curve_out = curve_in%remove_knot(para, min_removed, tol)
        if (i == 1) refined_surface%knot_vector%v = curve_out%knot_vector
        refined_surface%c_points(:,i,:) = curve_out%c_points
        call curve_in%destroy()
        call curve_out%destroy()
      end do

    else
      write(*,'("remove_knot_b_spline_surface: direction must be ''u'' or ''v''! Abort!")')
      read(*,*)
      stop
    end if

    return
  end function remove_knot_b_spline_surface


  !####################################################################################################
  !>@brief   Split a B-spline surface
  !!         The returned surface patches are re-parameterized to the interval [0,1] in the split direction.
  !!@author  Johannes Rieke
  !####################################################################################################
  subroutine split_b_spline_surface(this, para, direction, surface_left, surface_right)
    implicit none
    ! parameter
    class(b_spline_surface), intent(in   ) :: this           !< b-spline surface class
    real(rk)               , intent(in   ) :: para           !< split parameter in the open interval (0,1)
    character(len=*)       , intent(in   ) :: direction      !< split direction: 'u' or 'v'
    type(b_spline_surface) , intent(  out) :: surface_left   !< first surface patch on [0,1]
    type(b_spline_surface) , intent(  out) :: surface_right  !< second surface patch on [0,1]

    ! locals
    class(b_spline_surface), allocatable :: refined_surface
    integer                              :: multiplicity
    integer                              :: insertions
    integer                              :: left_num_cpoints
    integer                              :: right_num_cpoints
    integer                              :: left_num_knots
    integer                              :: right_num_knots
    character                            :: dir

    if (para <= eps .or. para >= 1.0_rk-eps) then
      write(*,'("split_b_spline_surface: split parameter must be in the open interval (0,1): para = ",ES16.8)') para
      read(*,*)
      stop
    end if

    if (.not. allocated(this%knot_vector%u) .or. .not. allocated(this%knot_vector%v) .or. .not. allocated(this%c_points)) then
      write(*,'("split_b_spline_surface: knot vectors and control points must be available before splitting! Abort!")')
      read(*,*)
      stop
    end if

    dir = direction(1:1)
    surface_left = this
    surface_right = this

    if (dir == 'u' .or. dir == 'U') then
      multiplicity = count(abs(this%knot_vector%u-para) <= eps)
      insertions   = this%degree(1) - multiplicity
      refined_surface = this%insert_knot(para, direction, insertions)

      left_num_cpoints  = find_knot_span(para, this%degree(1), this%knot_vector%u) - multiplicity
      right_num_cpoints = refined_surface%num_cpoints(1) - left_num_cpoints + 1
      left_num_knots    = left_num_cpoints  + this%order(1)
      right_num_knots   = right_num_cpoints + this%order(1)

      surface_left%num_cpoints  = [left_num_cpoints, this%num_cpoints(2)]
      surface_left%num_knots    = [left_num_knots, this%num_knots(2)]
      surface_left%c_points = refined_surface%c_points(:,1:left_num_cpoints,:)
      surface_left%knot_vector%u = [refined_surface%knot_vector%u(1:left_num_cpoints), &
                                    (para, multiplicity = 1, this%order(1))]
      surface_left%knot_vector%u = surface_left%knot_vector%u/para
      surface_left%knot_vector%v = this%knot_vector%v
      surface_left%parameter_list%u = get_greville_from_knot_vector(this%degree(1), left_num_cpoints, surface_left%knot_vector%u)
      if (allocated(this%parameter_list%v)) then
        surface_left%parameter_list%v = this%parameter_list%v
      else
        surface_left%parameter_list%v = get_greville_from_knot_vector(this%degree(2), this%num_cpoints(2), this%knot_vector%v)
      end if

      surface_right%num_cpoints = [right_num_cpoints, this%num_cpoints(2)]
      surface_right%num_knots   = [right_num_knots, this%num_knots(2)]
      surface_right%c_points = refined_surface%c_points(:,left_num_cpoints:refined_surface%num_cpoints(1),:)
      surface_right%knot_vector%u = [(para, multiplicity = 1, this%order(1)), &
                                     refined_surface%knot_vector%u(refined_surface%num_knots(1)-right_num_cpoints+1: &
                                                                   refined_surface%num_knots(1))]
      surface_right%knot_vector%u = (surface_right%knot_vector%u-para)/(1.0_rk-para)
      surface_right%knot_vector%v = this%knot_vector%v
      surface_right%parameter_list%u = get_greville_from_knot_vector(this%degree(1), right_num_cpoints, surface_right%knot_vector%u)
      if (allocated(this%parameter_list%v)) then
        surface_right%parameter_list%v = this%parameter_list%v
      else
        surface_right%parameter_list%v = get_greville_from_knot_vector(this%degree(2), this%num_cpoints(2), this%knot_vector%v)
      end if

    else if (dir == 'v' .or. dir == 'V') then
      multiplicity = count(abs(this%knot_vector%v-para) <= eps)
      insertions   = this%degree(2) - multiplicity
      refined_surface = this%insert_knot(para, direction, insertions)

      left_num_cpoints  = find_knot_span(para, this%degree(2), this%knot_vector%v) - multiplicity
      right_num_cpoints = refined_surface%num_cpoints(2) - left_num_cpoints + 1
      left_num_knots    = left_num_cpoints  + this%order(2)
      right_num_knots   = right_num_cpoints + this%order(2)

      surface_left%num_cpoints  = [this%num_cpoints(1), left_num_cpoints]
      surface_left%num_knots    = [this%num_knots(1), left_num_knots]
      surface_left%c_points = refined_surface%c_points(:,:,1:left_num_cpoints)
      surface_left%knot_vector%u = this%knot_vector%u
      surface_left%knot_vector%v = [refined_surface%knot_vector%v(1:left_num_cpoints), &
                                    (para, multiplicity = 1, this%order(2))]
      surface_left%knot_vector%v = surface_left%knot_vector%v/para
      if (allocated(this%parameter_list%u)) then
        surface_left%parameter_list%u = this%parameter_list%u
      else
        surface_left%parameter_list%u = get_greville_from_knot_vector(this%degree(1), this%num_cpoints(1), this%knot_vector%u)
      end if
      surface_left%parameter_list%v = get_greville_from_knot_vector(this%degree(2), left_num_cpoints, surface_left%knot_vector%v)

      surface_right%num_cpoints = [this%num_cpoints(1), right_num_cpoints]
      surface_right%num_knots   = [this%num_knots(1), right_num_knots]
      surface_right%c_points = refined_surface%c_points(:,:,left_num_cpoints:refined_surface%num_cpoints(2))
      surface_right%knot_vector%u = this%knot_vector%u
      surface_right%knot_vector%v = [(para, multiplicity = 1, this%order(2)), &
                                     refined_surface%knot_vector%v(refined_surface%num_knots(2)-right_num_cpoints+1: &
                                                                   refined_surface%num_knots(2))]
      surface_right%knot_vector%v = (surface_right%knot_vector%v-para)/(1.0_rk-para)
      if (allocated(this%parameter_list%u)) then
        surface_right%parameter_list%u = this%parameter_list%u
      else
        surface_right%parameter_list%u = get_greville_from_knot_vector(this%degree(1), this%num_cpoints(1), this%knot_vector%u)
      end if
      surface_right%parameter_list%v = get_greville_from_knot_vector(this%degree(2), right_num_cpoints, surface_right%knot_vector%v)

    else
      write(*,'("split_b_spline_surface: direction must be ''u'' or ''v''! Abort!")')
      read(*,*)
      stop
    end if

    return
  end subroutine split_b_spline_surface


  !####################################################################################################
  !>@brief   Split a degree-1 plane patch directly by linear interpolation of its corner control points.
  !!         This avoids the generic knot-insertion based surface split for the special case of planes.
  !!@author  Johannes Rieke
  !####################################################################################################
  subroutine split_b_spline_plane(this, para, direction, surface_left, surface_right)
    implicit none
    class(b_spline_plane), intent(in   ) :: this           !< plane patch
    real(rk)             , intent(in   ) :: para           !< split parameter in the open interval (0,1)
    character(len=*)     , intent(in   ) :: direction      !< split direction: 'u' or 'v'
    type(b_spline_plane) , intent(  out) :: surface_left   !< first surface patch on [0,1]
    type(b_spline_plane) , intent(  out) :: surface_right  !< second surface patch on [0,1]

    character    :: dir
    real(rk)     :: q0(size(this%c_points,1))
    real(rk)     :: q1(size(this%c_points,1))

    if (para <= eps .or. para >= 1.0_rk-eps) then
      write(*,'("split_b_spline_plane: split parameter must be in the open interval (0,1): para = ",ES16.8)') para
      read(*,*)
      stop
    end if

    if (.not. allocated(this%c_points)) then
      write(*,'("split_b_spline_plane: control points must be available before splitting! Abort!")')
      read(*,*)
      stop
    end if

    dir = direction(1:1)

    surface_left = this
    surface_right = this

    surface_left%parameter_list%u = [0.0_rk, 1.0_rk]
    surface_left%parameter_list%v = [0.0_rk, 1.0_rk]
    surface_left%knot_vector%u = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
    surface_left%knot_vector%v = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

    surface_right%parameter_list%u = [0.0_rk, 1.0_rk]
    surface_right%parameter_list%v = [0.0_rk, 1.0_rk]
    surface_right%knot_vector%u = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]
    surface_right%knot_vector%v = [0.0_rk, 0.0_rk, 1.0_rk, 1.0_rk]

    if (dir == 'u' .or. dir == 'U') then
      q0 = (1.0_rk-para)*this%c_points(:,1,1) + para*this%c_points(:,2,1)
      q1 = (1.0_rk-para)*this%c_points(:,1,2) + para*this%c_points(:,2,2)

      surface_left%c_points(:,1,1)  = this%c_points(:,1,1)
      surface_left%c_points(:,2,1)  = q0
      surface_left%c_points(:,1,2)  = this%c_points(:,1,2)
      surface_left%c_points(:,2,2)  = q1

      surface_right%c_points(:,1,1) = q0
      surface_right%c_points(:,2,1) = this%c_points(:,2,1)
      surface_right%c_points(:,1,2) = q1
      surface_right%c_points(:,2,2) = this%c_points(:,2,2)

    else if (dir == 'v' .or. dir == 'V') then
      q0 = (1.0_rk-para)*this%c_points(:,1,1) + para*this%c_points(:,1,2)
      q1 = (1.0_rk-para)*this%c_points(:,2,1) + para*this%c_points(:,2,2)

      surface_left%c_points(:,1,1)  = this%c_points(:,1,1)
      surface_left%c_points(:,2,1)  = this%c_points(:,2,1)
      surface_left%c_points(:,1,2)  = q0
      surface_left%c_points(:,2,2)  = q1

      surface_right%c_points(:,1,1) = q0
      surface_right%c_points(:,2,1) = q1
      surface_right%c_points(:,1,2) = this%c_points(:,1,2)
      surface_right%c_points(:,2,2) = this%c_points(:,2,2)

    else
      write(*,'("split_b_spline_plane: direction must be ''u'' or ''v''! Abort!")')
      read(*,*)
      stop
    end if

    return
  end subroutine split_b_spline_plane


  !####################################################################################################
  !>@brief   Calculates the surface area of a B-spline surface.
  !!
  !!         The surface area \f$A\f$ is computed by 2D numerical integration (Gauss-Legendre quadrature)
  !!         of the magnitude of the cross product of the two partial derivatives over the parameter domain:
  !!         \f[ A = \int_0^1 \int_0^1 \left\| \frac{\partial \mathbf{S}}{\partial u}(u,v) \times
  !!                                            \frac{\partial \mathbf{S}}{\partial v}(u,v) \right\| \, du \, dv \f]
  !!
  !!         The partial derivatives are evaluated analytically using the B-spline recurrence
  !!         derivative formula (Piegl @cite Piegl1997 Eq. A2.3):<br>
  !!         \f[ \frac{\partial \mathbf{S}}{\partial u}(u,v)
  !!             = \sum_{i}\sum_{j} N'_{i,p}(u)\,N_{j,q}(v)\,\mathbf{P}_{i,j} \f]
  !!         \f[ \frac{\partial \mathbf{S}}{\partial v}(u,v)
  !!             = \sum_{i}\sum_{j} N_{i,p}(u)\,N'_{j,q}(v)\,\mathbf{P}_{i,j} \f]
  !!
  !!         The integration is performed element-wise over the Cartesian product of unique knot spans
  !!         in u and v direction.  Each element uses \f$p+1\f$ and \f$q+1\f$ Gauss points respectively.
  !!         The cross-product magnitude is generalised via the Gram determinant and is therefore valid
  !!         for surfaces embedded in any dimension \f$d \geq 2\f$:
  !!         \f[ \left\| \mathbf{a} \times \mathbf{b} \right\|
  !!             = \sqrt{\|\mathbf{a}\|^2\|\mathbf{b}\|^2 - (\mathbf{a}\cdot\mathbf{b})^2} \f]
  !!
  !!@note    For rational (NURBS) surfaces the result is an approximation, as the derivatives are
  !!         computed from the weighted control points without applying the rational weight correction.
  !!
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    2025
  !####################################################################################################
  impure function calc_surface_area(this) result(area)
    use FLIES_aux_math            , only : gaussquad
    use FLIES_core_basis_functions, only : BasisFunctionAllFO, BasisFunctionDerAllFO
    implicit none
    ! parameter
    class(b_spline_surface), intent(in) :: this   !< b-spline surface class
    real(rk)                            :: area   !< surface area in control point units squared

    ! locals
    integer               :: i_u, i_v, ig_u, ig_v
    integer               :: iu, iv
    integer               :: num_unique_u, num_unique_v
    integer               :: num_integ_u, num_integ_v
    real(rk), allocatable :: unique_u(:), unique_v(:)
    real(rk), allocatable :: rw_u(:,:), rw_v(:,:)
    real(rk)              :: u_lo, u_hi, v_lo, v_hi
    real(rk)              :: u_pt, v_pt, w_u, w_v
    integer               :: kidx_u, kidx_v
    real(rk), allocatable :: BasU(:), BasV(:), DerBasU(:), DerBasV(:)
    real(rk)              :: dSdu(this%dimension), dSdv(this%dimension)
    real(rk)              :: cross_mag
    real(rk)              :: local_area
    ! ----------------------------------------------------------------------------------------------

    area = 0.0_rk

    !> Integration order: use order in each direction for exact quadrature of smooth elements.
    num_integ_u = this%order(1)
    num_integ_v = this%order(2)

    rw_u = gaussquad(num_integ_u)
    rw_v = gaussquad(num_integ_v)

    !> Extract unique (non-repeated) internal knots to define the integration elements.
    num_unique_u = this%num_knots(1) - 2*(this%order(1)-1)
    num_unique_v = this%num_knots(2) - 2*(this%order(2)-1)

    allocate(unique_u(num_unique_u))
    allocate(unique_v(num_unique_v))
    unique_u = this%knot_vector%u(this%order(1):this%order(1)+num_unique_u-1)
    unique_v = this%knot_vector%v(this%order(2):this%order(2)+num_unique_v-1)

    !> Loop over all knot-span elements in v- and u-direction.
!$omp parallel do default(none) reduction(+:area) &
!$omp   private(i_v,i_u,ig_v,ig_u,v_lo,v_hi,u_lo,u_hi,u_pt,v_pt,w_u,w_v, &
!$omp           kidx_u,kidx_v,BasU,BasV,DerBasU,DerBasV,dSdu,dSdv,cross_mag,iu,iv,local_area) &
!$omp   shared(num_unique_v,num_unique_u,unique_v,unique_u,num_integ_v,num_integ_u,rw_v,rw_u,this)
    do i_v = 1, num_unique_v-1
      v_lo = unique_v(i_v)
      v_hi = unique_v(i_v+1)
      if (abs(v_hi-v_lo) < eps) cycle

      local_area = 0.0_rk

      do i_u = 1, num_unique_u-1
        u_lo = unique_u(i_u)
        u_hi = unique_u(i_u+1)
        if (abs(u_hi-u_lo) < eps) cycle

        do ig_v = 1, num_integ_v
          !> Map Gauss root from [-1,1] to [v_lo, v_hi].
          v_pt = (rw_v(1,ig_v)+1.0_rk)*0.5_rk*(v_hi-v_lo) + v_lo
          w_v  =  rw_v(2,ig_v)        *0.5_rk*(v_hi-v_lo)

          kidx_v  = find_knot_span(v_pt, this%degree(2), this%knot_vector%v)
          BasV    = BasisFunctionAllFO   (this%degree(2), this%knot_vector%v, kidx_v, v_pt)
          DerBasV = BasisFunctionDerAllFO(this%degree(2), this%knot_vector%v, kidx_v, v_pt)

          do ig_u = 1, num_integ_u
            !> Map Gauss root from [-1,1] to [u_lo, u_hi].
            u_pt = (rw_u(1,ig_u)+1.0_rk)*0.5_rk*(u_hi-u_lo) + u_lo
            w_u  =  rw_u(2,ig_u)        *0.5_rk*(u_hi-u_lo)

            kidx_u  = find_knot_span(u_pt, this%degree(1), this%knot_vector%u)
            BasU    = BasisFunctionAllFO   (this%degree(1), this%knot_vector%u, kidx_u, u_pt)
            DerBasU = BasisFunctionDerAllFO(this%degree(1), this%knot_vector%u, kidx_u, u_pt)

            !> Evaluate partial derivatives dS/du and dS/dv.
            dSdu = 0.0_rk
            dSdv = 0.0_rk
            do iv = 1, this%order(2)
              do iu = 1, this%order(1)
                dSdu = dSdu + DerBasU(iu) * BasV(iv)    * &
                              this%c_points(1:this%dimension, kidx_u-this%order(1)+iu, kidx_v-this%order(2)+iv)
                dSdv = dSdv + BasU(iu)    * DerBasV(iv) * &
                              this%c_points(1:this%dimension, kidx_u-this%order(1)+iu, kidx_v-this%order(2)+iv)
              end do
            end do

            !> Surface area element via the Gram determinant (valid for any embedding dimension).
            cross_mag = sqrt(max(0.0_rk, dot_product(dSdu,dSdu)*dot_product(dSdv,dSdv) &
                                        -dot_product(dSdu,dSdv)**2))

            local_area = local_area + w_u * w_v * cross_mag

          end do
        end do
      end do

      area = area + local_area

    end do
!$omp end parallel do

    deallocate(unique_u, unique_v)
    deallocate(rw_u, rw_v)

    return
  end function calc_surface_area

  !####################################################################################################
  !>@brief   Wrapper that initializes the surface, creates the knot vectors and calculates the
  !!         control points in a single call.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    04.05.2026
  !####################################################################################################
  subroutine create_b_spline_surface(this, degree, grid_points, rational, method)
    implicit none
    ! parameter
    class(b_spline_surface), intent(inout)           :: this               !< b-spline surface class
    integer                , intent(in   )           :: degree(2)          !< desired degree in u and v
    real(rk)               , intent(in   )           :: grid_points(:,:,:) !< index i -> coordinate,
                                                                           !! index j -> point in u,
                                                                           !! index k -> point in v
    logical                , intent(in   ), optional :: rational           !< rational or non-rational,
                                                                           !! default is .false.
    character(len=*)       , intent(in   ), optional :: method             !< parameterization method
                                                                           !! 'chord_length', 'centripetal'
    ! locals
    logical :: is_rational
    ! ----------------------------------------------------------------------------------------------

    is_rational = .false.
    if (present(rational)) is_rational = rational

    call this%initialize(degree, is_rational, grid_points)

    if (present(method)) then
      call this%create_knots(grid_points, method)
    else
      call this%create_knots(grid_points)
    end if

    call this%calculate_control_points(grid_points)

    return
  end subroutine create_b_spline_surface

  !####################################################################################################
  !>@brief Find the closest point on a B-spline surface to a given 3D point.
  !!
  !! Uses gradient descent in parameter space to minimize the squared distance between
  !! the surface and the target point. This is a numerical optimization method that
  !! iteratively moves in the direction of steepest descent of the distance function.
  !!
  !! The gradient of squared distance \f$D^2 = \|\mathbf{S}(u,v) - \mathbf{P}\|^2\f$ is:
  !! \f[
  !!   \frac{\partial D^2}{\partial u} = 2(\mathbf{S} - \mathbf{P}) \cdot \frac{\partial \mathbf{S}}{\partial u}
  !! \f]
  !! \f[
  !!   \frac{\partial D^2}{\partial v} = 2(\mathbf{S} - \mathbf{P}) \cdot \frac{\partial \mathbf{S}}{\partial v}
  !! \f]
  !!
  !! This method is useful for:
  !! - Point projection onto surfaces
  !! - Initial guess generation for intersection algorithms
  !! - Closest point queries in geometric modeling
  !!
  !!@param[in]    this      The B-spline surface object
  !!@param[in]    point     The 3D point to project onto the surface
  !!@param[inout] u         Input: initial guess for u parameter, Output: refined u parameter
  !!@param[inout] v         Input: initial guess for v parameter, Output: refined v parameter
  !!@param[out]   distance  Minimum distance found between point and surface
  !!@param[in]    max_iter  Optional: maximum iterations (default: 30)
  !!@param[in]    step_size Optional: gradient descent step size (default: 0.1)
  !!
  !!@author Johannes Rieke
  !!@version 0.6
  !!@date 2024
  !####################################################################################################
  subroutine find_closest_point(this, point, u, v, distance, max_iter, step_size)
    implicit none
    ! parameters
    class(b_spline_surface), intent(in)    :: this
    real(rk),                intent(in)    :: point(3)
    real(rk),                intent(inout) :: u, v
    real(rk),                intent(out)   :: distance
    integer,  optional,      intent(in)    :: max_iter
    real(rk), optional,      intent(in)    :: step_size
    ! local variables
    integer  :: iter, max_iterations
    real(rk) :: s_point(3), diff(3), s_deriv_u(3), s_deriv_v(3)
    real(rk) :: grad_u, grad_v, step
    real(rk) :: dist_curr, dist_prev
    real(rk) :: h, u_plus, u_minus, v_plus, v_minus
    real(rk) :: s_u_plus(3), s_u_minus(3), s_v_plus(3), s_v_minus(3)
    real(rk), parameter :: convergence_tol = 1.0e-8_rk

    ! Set default parameters
    max_iterations = 30
    step = 0.1_rk

    if (present(max_iter)) max_iterations = max_iter
    if (present(step_size)) step = step_size

    dist_curr = 0.0_rk
    h = 1.0e-7_rk

    ! Gradient descent iteration
    do iter = 1, max_iterations
      ! Evaluate surface point
      s_point = this%evaluate(u, v)

      ! Compute difference and distance
      diff = s_point - point
      dist_prev = dist_curr
      dist_curr = sqrt(dot_product(diff, diff))

      ! Compute partial derivatives using central finite differences
      ! ∂S/∂u
      u_plus  = min(u + h, 1.0_rk)
      u_minus = max(u - h, 0.0_rk)
      s_u_plus  = this%evaluate(u_plus, v)
      s_u_minus = this%evaluate(u_minus, v)
      s_deriv_u = (s_u_plus - s_u_minus) / (u_plus - u_minus)

      ! ∂S/∂v
      v_plus  = min(v + h, 1.0_rk)
      v_minus = max(v - h, 0.0_rk)
      s_v_plus  = this%evaluate(u, v_plus)
      s_v_minus = this%evaluate(u, v_minus)
      s_deriv_v = (s_v_plus - s_v_minus) / (v_plus - v_minus)

      ! Compute gradient of squared distance: 2 * (S - P) · ∂S/∂u and ∂S/∂v
      grad_u = 2.0_rk * dot_product(diff, s_deriv_u)
      grad_v = 2.0_rk * dot_product(diff, s_deriv_v)

      ! Update parameters using gradient descent
      u = u - step * grad_u
      v = v - step * grad_v

      ! Clamp to valid parameter range [0, 1]
      u = max(0.0_rk, min(1.0_rk, u))
      v = max(0.0_rk, min(1.0_rk, v))

      ! Check convergence: if distance change is very small, we've converged
      if (iter > 1 .and. abs(dist_curr - dist_prev) < convergence_tol) exit
    end do

    ! Return final distance
    distance = dist_curr

  end subroutine find_closest_point

  !####################################################################################################
  !>@brief   Compute the axis-aligned bounding box of a B-spline surface patch.
  !!
  !! Uses the convex hull property of B-splines: the surface is entirely contained within the
  !! convex hull of its control points. The AABB of the control net therefore strictly contains
  !! the surface. This is the same approach used by SINTEF SISL and OpenCASCADE for efficient
  !! bounding-box pre-filtering in intersection algorithms.
  !!
  !! Optionally, a sub-patch can be queried by supplying parameter bounds (u_lo, u_hi, v_lo, v_hi).
  !! In that case the surface is first restricted to the sub-patch and the control-point hull of
  !! the restricted patch is returned.
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine compute_surface_bbox(this, bbox_min, bbox_max, u_lo, u_hi, v_lo, v_hi)
    implicit none
    class(b_spline_surface), intent(in)            :: this        !< input b-spline surface
    real(rk)               , intent(out)           :: bbox_min(3) !< Minimum corner of the axis-aligned bounding box (3)
    real(rk)               , intent(out)           :: bbox_max(3) !< Maximum corner of the axis-aligned bounding box (3)
    real(rk), optional     , intent(in)            :: u_lo        !< Optional lower u bound of sub-patch (default 0)
    real(rk), optional     , intent(in)            :: u_hi        !< Optional upper u bound of sub-patch (default 1)
    real(rk), optional     , intent(in)            :: v_lo        !< Optional lower v bound of sub-patch (default 0)
    real(rk), optional     , intent(in)            :: v_hi        !< Optional upper v bound of sub-patch (default 1)

    ! locals
    class(b_spline_surface), allocatable :: sub_patch, tmp, next_patch
    integer                              :: i, j, n_rows
    real(rk)                             :: cp(3)
    logical                              :: need_sub
    real(rk)                             :: lo_u, hi_u, lo_v, hi_v

    if (.not. allocated(this%c_points)) then
      write(*,'("compute_surface_bbox: control points not allocated! Abort!")')
      read(*,*)
      stop
    end if

    lo_u = 0.0_rk ; if (present(u_lo)) lo_u = u_lo
    hi_u = 1.0_rk ; if (present(u_hi)) hi_u = u_hi
    lo_v = 0.0_rk ; if (present(v_lo)) lo_v = v_lo
    hi_v = 1.0_rk ; if (present(v_hi)) hi_v = v_hi

    need_sub = (abs(lo_u) > eps .or. abs(hi_u-1.0_rk) > eps .or. &
                abs(lo_v) > eps .or. abs(hi_v-1.0_rk) > eps)

    if (need_sub) then
      ! Restrict to sub-patch by splitting in each direction where needed.
      ! split() requires a parameter strictly in the open interval (0,1).
      if (lo_u > eps) then
        call this%split(lo_u, 'u', tmp, sub_patch)
      else
        sub_patch = this
      end if
      if (hi_u < 1.0_rk - eps) then
        call sub_patch%split((hi_u - lo_u) / (1.0_rk - lo_u), 'u', tmp, next_patch)
        sub_patch = next_patch
      end if
      if (lo_v > eps) then
        call sub_patch%split(lo_v, 'v', tmp, next_patch)
        sub_patch = next_patch
      end if
      if (hi_v < 1.0_rk - eps) then
        call sub_patch%split((hi_v - lo_v) / (1.0_rk - lo_v), 'v', tmp, next_patch)
        sub_patch = next_patch
      end if

      n_rows = min(3, size(sub_patch%c_points, dim=1))
      bbox_min(1:n_rows) = sub_patch%c_points(1:n_rows, 1, 1)
      bbox_max(1:n_rows) = sub_patch%c_points(1:n_rows, 1, 1)
      if (n_rows < 3) then
        bbox_min(n_rows+1:3) = 0.0_rk
        bbox_max(n_rows+1:3) = 0.0_rk
      end if
      do j = 1, sub_patch%num_cpoints(2)
        do i = 1, sub_patch%num_cpoints(1)
          cp = 0.0_rk
          cp(1:n_rows) = sub_patch%c_points(1:n_rows, i, j)
          bbox_min = min(bbox_min, cp)
          bbox_max = max(bbox_max, cp)
        end do
      end do
    else
      ! Full patch: iterate directly over all control points
      n_rows = min(3, size(this%c_points, dim=1))
      bbox_min(1:n_rows) = this%c_points(1:n_rows, 1, 1)
      bbox_max(1:n_rows) = this%c_points(1:n_rows, 1, 1)
      if (n_rows < 3) then
        bbox_min(n_rows+1:3) = 0.0_rk
        bbox_max(n_rows+1:3) = 0.0_rk
      end if
      do j = 1, this%num_cpoints(2)
        do i = 1, this%num_cpoints(1)
          cp = 0.0_rk
          cp(1:n_rows) = this%c_points(1:n_rows, i, j)
          bbox_min = min(bbox_min, cp)
          bbox_max = max(bbox_max, cp)
        end do
      end do
    end if

  end subroutine compute_surface_bbox

  !##################################################################################################
  !>@brief Create a datum plane as a degree-1 B-spline surface patch.
  !!
  !!The resulting patch is centered on reference_point and spans the given absolute dimensions in
  !!the generated local u and v directions. Internally an orthonormal in-plane basis is derived
  !!from the supplied normal vector.
  !##################################################################################################
  subroutine create_datum_plane(this, reference_point, normal, dimensions, rational)
    use FLIES_aux_math, only: cross_product
    implicit none
    class(b_spline_plane), intent(inout)           :: this               !< datum plane object
    real(rk)             , intent(in   )           :: reference_point(3) !< point located on the plane
    real(rk)             , intent(in   )           :: normal(3)          !< plane normal, does not need to be normalized
    real(rk)             , intent(in   )           :: dimensions(2)      !< absolute dimensions in local u and v
    logical              , intent(in   ), optional :: rational           !< create a rational surface representation if true

    logical  :: is_rational
    real(rk) :: plane_normal(3)
    real(rk) :: ref_axis(3)
    real(rk) :: half_u, half_v
    real(rk) :: normal_norm, tangent_norm
    real(rk) :: corner_points(3,2,2)
    real(rk) :: u_direction(3), v_direction(3)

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

    u_direction = cross_product(ref_axis, plane_normal)
    tangent_norm = norm2(u_direction)
    if (tangent_norm <= eps) then
      write(*,'("create_datum_plane: failed to determine in-plane u direction! Abort!")')
      read(*,*)
      stop
    end if
    u_direction = u_direction/tangent_norm

    v_direction = cross_product(plane_normal, u_direction)
    v_direction = v_direction/norm2(v_direction)

    corner_points(:,1,1) = reference_point - half_u*u_direction - half_v*v_direction
    corner_points(:,2,1) = reference_point + half_u*u_direction - half_v*v_direction
    corner_points(:,1,2) = reference_point - half_u*u_direction + half_v*v_direction
    corner_points(:,2,2) = reference_point + half_u*u_direction + half_v*v_direction

    if (allocated(this%parameter_list%u)) deallocate(this%parameter_list%u)
    if (allocated(this%parameter_list%v)) deallocate(this%parameter_list%v)
    if (allocated(this%knot_vector%u   )) deallocate(this%knot_vector%u)
    if (allocated(this%knot_vector%v   )) deallocate(this%knot_vector%v)
    if (allocated(this%c_points        )) deallocate(this%c_points)

    this%shape_type   = 2
    this%rational     = is_rational
    this%fo_end_deriv = .false.
    this%dimension    = 3
    this%degree       = [1, 1]
    this%order        = [2, 2]
    this%num_cpoints  = [2, 2]
    this%num_knots    = [4, 4]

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
      this%c_points(  4,:,:) = 1.0_rk
    else
      allocate(this%c_points(3,2,2))
      this%c_points = corner_points
    end if

  end subroutine create_datum_plane


  !##################################################################################################
  !>@brief Returns true, if it is a plane
  !##################################################################################################
  pure function is_plane(this)
    implicit none
    class(b_spline_surface), intent(in) :: this     !< b-spline surface or plane object
    logical                             :: is_plane !< true if it is a plane, false otherwise

    select type (this)
    type is (b_spline_plane)
      is_plane = .true.
    class default
      is_plane = .false.
    end select

  end function is_plane


  !##################################################################################################
  !< calculate the normal vector of the plane
  !##################################################################################################
  function  normal_plane(this) result(normal)
  use FLIES_aux_math, only: vector_norm, cross_product
    implicit none
    class(b_spline_plane), intent(in) :: this       !< b-spline plane object
    real(rk)                          :: normal(3)  !< normalized plane normal

    ! locals
    real(rk) :: deriv_u(3), deriv_v(3)

    ! since it is a plane, we can directly use the control points
    deriv_u = this%c_points(1:3,2,1) - this%c_points(1:3,1,1)
    deriv_v = this%c_points(1:3,1,2) - this%c_points(1:3,1,1)
    normal = vector_norm(cross_product(deriv_u, deriv_v))

  end function normal_plane


  !##################################################################################################
  !< calculate the normal vector of the plane at given parameters u and v
  !##################################################################################################
  function  normal_surface(this, u, v) result(normal)
  use FLIES_aux_math, only: vector_norm, cross_product
    implicit none
    class(b_spline_surface), intent(in) :: this        !< b-spline surface object
    real(rk), intent(in)                :: u           !< u parameter in [0,1]
    real(rk), intent(in)                :: v           !< v parameter in [0,1]
    real(rk)                            :: normal(3)   !< normalized surface normal at (u,v)

    ! locals
    real(rk) :: deriv_u(3), deriv_v(3)

    call evaluate_surface_derivatives(this, u, v, deriv_u, deriv_v)
    normal = vector_norm(cross_product(deriv_u, deriv_v))

  end function normal_surface

  !##################################################################################################
  !< get the reference point of the surface in case it is a plane
  !##################################################################################################
  function get_plane_reference_point(this) result(reference_point)
    implicit none
    class(b_spline_plane), intent(in) :: this
    real(rk)                          :: reference_point(3)

    reference_point = 0.25_rk * (this%c_points(1:3,1,1) + &
                                 this%c_points(1:3,1,2) + &
                                 this%c_points(1:3,2,1) + &
                                 this%c_points(1:3,2,2)   )

  end function get_plane_reference_point


  !##################################################################################################
  !>@brief Select a Cartesian reference axis for in-plane tangent construction.
  !!
  !! Returns the axis two steps ahead in the cyclic order (x→z, y→x, z→y) of the dominant
  !! normal component, so that for axis-aligned normals the resulting u/v directions are natural:
  !! normal≈+x: u=+y, v=+z;  normal≈+y: u=+z, v=+x;  normal≈+z: u=+x, v=+y.
  !##################################################################################################
  pure function get_reference_axis(normal) result(axis)
    implicit none
    real(rk), intent(in) :: normal(3) !< normalized plane normal
    real(rk)             :: axis(3)   !< selected Cartesian axis

    if (abs(normal(1)) >= abs(normal(2)) .and. abs(normal(1)) >= abs(normal(3))) then
      axis = [0.0_rk, 0.0_rk, 1.0_rk]  ! normal ~ x → use z
    else if (abs(normal(2)) >= abs(normal(3))) then
      axis = [1.0_rk, 0.0_rk, 0.0_rk]  ! normal ~ y → use x
    else
      axis = [0.0_rk, 1.0_rk, 0.0_rk]  ! normal ~ z → use y
    end if

  end function get_reference_axis


  !####################################################################################################
  !>@brief   Returns a transformed copy of the B-spline surface.
  !!         The transformation is built via transformation_matrix_4x4 (see FLIES_aux_math) and
  !!         combines rotation (intrinsic ZYX Euler angles), translation and non-uniform scaling.
  !!         Only the control points are transformed; knot vectors and all other attributes are
  !!         copied unchanged.  Skew deformation is not included.
  !!
  !!@author Johannes Rieke
  !!@todo   Implement custom origin for rotation as optional parameter
  !####################################################################################################
  function transform_b_spline_surface(this, rot_angles, trans, scale_factor) result(transformed)
    use FLIES_aux_math, only : transformation_matrix_4x4, is_eye
    implicit none
    ! parameters
    class(b_spline_surface), intent(in)  :: this            !< input surface
    real(rk), optional,      intent(in)  :: rot_angles(3)   !< rotation angles /rad: (1) about Z, (2) about Y, (3) about X
    real(rk), optional,      intent(in)  :: trans(3)        !< translation [tx, ty, tz]
    real(rk), optional,      intent(in)  :: scale_factor(3) !< non-uniform scale factors [sx, sy, sz]
    class(b_spline_surface), allocatable :: transformed     !< transformed copy of the surface

    ! locals
    integer  :: i, j
    real(rk) :: T(4,4)
    real(rk) :: pt(4)

    ! copy all attributes and preserve the original type
    transformed = this

    ! build the 4x4 transformation matrix
    T = transformation_matrix_4x4(rot_angles=rot_angles, trans=trans, scale_factor=scale_factor)

    ! check whether T is identity; if so, return the plain copy immediately
    if (is_eye(T, eps)) return

    ! transform control points
    !$OMP PARALLEL DO PRIVATE(pt) COLLAPSE(2)
    do j = 1, this%num_cpoints(2)
      do i = 1, this%num_cpoints(1)
        ! build homogeneous 4-vector; pad z=0 for 2D surfaces
        pt    = 0.0_rk
        pt(1) = this%c_points(1, i, j)
        pt(2) = this%c_points(2, i, j)
        if (this%dimension >= 3) pt(3) = this%c_points(3, i, j)
        pt(4) = 1.0_rk

        pt = matmul(T, pt)

        transformed%c_points(1, i, j) = pt(1)
        transformed%c_points(2, i, j) = pt(2)
        if (this%dimension >= 3) transformed%c_points(3, i, j) = pt(3)
        ! weight row (rational case) is left unchanged
      end do
    end do
    !$OMP END PARALLEL DO

  end function transform_b_spline_surface


  !####################################################################################################
  !>@brief   Returns a copy of the surface with the u and v parameters swapped.
  !!         The geometry is identical: the knot vectors are exchanged, the degrees/orders/counts
  !!         are swapped and the control-point net is transposed so that
  !!         c_points_swapped(d,j,i) = c_points(d,i,j).
  !!
  !!@author  Johannes Rieke
  !####################################################################################################
  function swap_uv_b_spline_surface(this) result(swapped)
    implicit none
    class(b_spline_surface), intent(in)  :: this    !< input surface
    class(b_spline_surface), allocatable :: swapped !< copy with u and v swapped

    ! locals
    integer :: d

    ! create a full copy of the surface first, then swap the relevant attributes
    swapped = this

    ! swap degree, order, knot counts and control point counts
    swapped%degree     = [this%degree(2),     this%degree(1)    ]
    swapped%order      = [this%order(2),      this%order(1)     ]
    swapped%num_knots  = [this%num_knots(2),  this%num_knots(1) ]
    swapped%num_cpoints= [this%num_cpoints(2),this%num_cpoints(1)]

    ! swap knot vectors
    deallocate(swapped%knot_vector%u)
    deallocate(swapped%knot_vector%v)
    if (allocated(this%knot_vector%u)) allocate(swapped%knot_vector%v, source=this%knot_vector%u)
    if (allocated(this%knot_vector%v)) allocate(swapped%knot_vector%u, source=this%knot_vector%v)

    ! swap parameter lists
    deallocate(swapped%parameter_list%u)
    deallocate(swapped%parameter_list%v)
    if (allocated(this%parameter_list%u)) allocate(swapped%parameter_list%v, source=this%parameter_list%u)
    if (allocated(this%parameter_list%v)) allocate(swapped%parameter_list%u, source=this%parameter_list%v)

    ! transpose control point net: c_points(dim,i,j) -> c_points(dim,j,i)
    if (allocated(this%c_points)) then
      deallocate(swapped%c_points)
      allocate(swapped%c_points(size(this%c_points,1), this%num_cpoints(2), this%num_cpoints(1)))
!$omp parallel do default(none) private(d) shared(this, swapped)
      do d = 1, size(this%c_points,1)
        swapped%c_points(d,:,:) = transpose(this%c_points(d,:,:))
      end do
!$omp end parallel do
    end if

  end function swap_uv_b_spline_surface


  !####################################################################################################
  !>@brief   Returns a copy of the surface with the parameterisation direction reversed.
  !!         The geometry is identical; only the traversal direction of the selected parameter(s)
  !!         changes.  The optional argument direction controls which parameters are reversed:
  !!         - 'u'  : reverse u only  (knot vector u mirrored, control net reversed along u)
  !!         - 'v'  : reverse v only  (knot vector v mirrored, control net reversed along v)
  !!         - 'uv' : reverse both    (default)
  !!
  !!@note    Effect on the surface normal \f$\mathbf{N} = \partial\mathbf{S}/\partial u
  !!         \times \partial\mathbf{S}/\partial v\f$:
  !!         - Reversing u only  flips the normal.
  !!         - Reversing v only  flips the normal.
  !!         - Reversing u and v preserves the normal (both partials flip, cross product unchanged).
  !!
  !!@author  Johannes Rieke
  !####################################################################################################
  function reverse_b_spline_surface(this, direction) result(rev)
    implicit none
    class(b_spline_surface), intent(in)           :: this      !< input surface
    character(len=*),        intent(in), optional :: direction !< 'u', 'v', or 'uv' (default)
    class(b_spline_surface), allocatable          :: rev       !< reversed copy

    ! locals
    character(len=2) :: dir
    logical          :: do_u, do_v
    integer          :: nu, nv

    ! make a copy
    rev = this

    dir = 'uv'
    if (present(direction)) dir = direction(1:len_trim(direction))

    do_u = (index(dir,'u') /= 0 .or. index(dir,'U') /= 0)
    do_v = (index(dir,'v') /= 0 .or. index(dir,'V') /= 0)

    nu = this%num_cpoints(1)
    nv = this%num_cpoints(2)

    if (do_u .and. do_v) then
      if (allocated(this%knot_vector%u)) &
        rev%knot_vector%u = 1.0_rk - this%knot_vector%u(this%num_knots(1):1:-1)
      if (allocated(this%knot_vector%v)) &
        rev%knot_vector%v = 1.0_rk - this%knot_vector%v(this%num_knots(2):1:-1)
      if (allocated(this%c_points)) &
        rev%c_points = this%c_points(:, nu:1:-1, nv:1:-1)
      if (allocated(this%parameter_list%u)) &
        rev%parameter_list%u = 1.0_rk - this%parameter_list%u(nu:1:-1)
      if (allocated(this%parameter_list%v)) &
        rev%parameter_list%v = 1.0_rk - this%parameter_list%v(nv:1:-1)

    else if (do_u) then
      if (allocated(this%knot_vector%u)) &
        rev%knot_vector%u = 1.0_rk - this%knot_vector%u(this%num_knots(1):1:-1)
      if (allocated(this%c_points)) &
        rev%c_points = this%c_points(:, nu:1:-1, :)
      if (allocated(this%parameter_list%u)) &
        rev%parameter_list%u = 1.0_rk - this%parameter_list%u(nu:1:-1)

    else if (do_v) then
      if (allocated(this%knot_vector%v)) &
        rev%knot_vector%v = 1.0_rk - this%knot_vector%v(this%num_knots(2):1:-1)
      if (allocated(this%c_points)) &
        rev%c_points = this%c_points(:, :, nv:1:-1)
      if (allocated(this%parameter_list%v)) &
        rev%parameter_list%v = 1.0_rk - this%parameter_list%v(nv:1:-1)

    else
      write(*,'("reverse_b_spline_surface: direction must contain ''u'', ''v'', or ''uv''! No reversal applied.")')
    end if

  end function reverse_b_spline_surface


  !####################################################################################################
  !>@brief   Create a curve on the surface at fixed arc-length offset from a reference u-line.
  !!
  !!         The returned curve is defined by points
  !!         \f$C(v)=S(u_\mathrm{off}(v),v)\f$ with \f$u_\mathrm{off}(v)\f$ chosen such that the
  !!         arc-length measured along the constant-v section from reference_u to u_off equals the
  !!         requested offset. Positive offset follows increasing u, negative offset decreasing u.
  !!
  !!         The resulting line is approximated by a B-spline curve through sampled points on the
  !!         surface and therefore remains on the surface only at the sample locations and up to the
  !!         interpolation accuracy between them.
  !!
  !!@author  GitHub Copilot
  !####################################################################################################
  function create_surface_offset_line(this, offset, &
                                      reference_u, num_points, &
                                      curve_degree, method, &
                                      max_iter, tolerance) result(offset_curve)
    use FLIES_aux_math, only : gaussquad
    implicit none
    class(b_spline_surface), intent(in)           :: this          !< input surface
    real(rk)               , intent(in)           :: offset        !< signed arc-length offset measured along u-section curves
    real(rk)               , intent(in), optional :: reference_u   !< reference u-line, default 0.0
    integer                , intent(in), optional :: num_points    !< number of sample points in v-direction
    integer                , intent(in), optional :: curve_degree  !< degree of returned B-spline curve
    character(len=*)       , intent(in), optional :: method        !< parameterization method for curve creation
    integer                , intent(in), optional :: max_iter      !< maximum bisection iterations per sample point
    real(rk)               , intent(in), optional :: tolerance     !< arc-length and parameter tolerance
    type(b_spline_curve)                          :: offset_curve  !< created offset curve

    logical               :: move_positive
    integer               :: i
    integer               :: degree_out
    integer               :: iter_limit
    integer               :: max_sample_count
    integer               :: sample_count
    real(rk)              :: bbox_max(3)
    real(rk)              :: bbox_min(3)
    real(rk)              :: fit_tol
    real(rk)              :: scale
    real(rk)              :: start_u
    real(rk)              :: target_length
    real(rk)              :: solve_tol
    real(rk), allocatable :: unique_u(:)
    real(rk), allocatable :: u_samples(:)
    real(rk), allocatable :: v_samples(:)
    real(rk), allocatable :: offset_points(:,:)
    real(rk), allocatable :: rw_u(:,:)
    character(len=32)     :: param_method

    if (.not. allocated(this%knot_vector%u) .or. .not. allocated(this%knot_vector%v) .or. .not. allocated(this%c_points)) then
      write(*,'("create_offset_line: knot vectors and control points must be available before creating an offset line! Abort!")')
      read(*,*)
      stop
    end if

    start_u = 0.0_rk
    if (present(reference_u)) start_u = reference_u
    if (start_u < 0.0_rk .or. start_u > 1.0_rk) then
      write(*,'("create_offset_line: reference_u must be within [0,1]: ",ES16.8)') start_u
      read(*,*)
      stop
    end if

    call this%compute_bbox(bbox_min, bbox_max)
    scale = max(norm2(bbox_max-bbox_min), 1.0_rk)

    solve_tol = max(1.0e-8_rk*scale, 1.0e2_rk*eps)
    fit_tol = 1.0e-4_rk*scale
    if (present(tolerance)) then
      solve_tol = tolerance
      fit_tol = tolerance
    end if
    if (solve_tol <= 0.0_rk .or. fit_tol <= 0.0_rk) then
      write(*,'("create_offset_line: tolerance must be positive! Abort!")')
      read(*,*)
      stop
    end if

    iter_limit = 50
    if (present(max_iter)) iter_limit = max_iter
    if (iter_limit < 1) then
      write(*,'("create_offset_line: max_iter must be at least 1! Abort!")')
      read(*,*)
      stop
    end if

    if (present(num_points)) then
      sample_count = num_points
    else if (allocated(this%parameter_list%v)) then
      sample_count = size(this%parameter_list%v)
    else
      sample_count = this%num_cpoints(2)
    end if
    if (sample_count < 2) then
      write(*,'("create_offset_line: at least 2 sample points are required! Abort!")')
      read(*,*)
      stop
    end if

    if (present(curve_degree)) then
      degree_out = curve_degree
    else
      degree_out = min(this%degree(2), sample_count-1)
    end if
    if (degree_out < 1) then
      write(*,'("create_offset_line: curve_degree must be at least 1! Abort!")')
      read(*,*)
      stop
    end if
    if (degree_out > sample_count-1) then
      degree_out = sample_count-1
      write(*,'("Warning from create_offset_line: requested curve degree reduced to ",I0)') degree_out
    end if

    param_method = 'centripetal'
    if (present(method)) param_method = method

    if (abs(offset) <= solve_tol) then
      offset_curve = this%extract_curve(start_u, 'u')
      return
    end if

    target_length = abs(offset)
    move_positive = (offset >= 0.0_rk)

    call build_offset_line_u_cache(this, unique_u, rw_u)

    allocate(v_samples(sample_count))
    if (present(num_points)) then
      do i = 1, sample_count
        v_samples(i) = real(i-1, rk)/real(sample_count-1, rk)
      end do
    else if (allocated(this%parameter_list%v)) then
      v_samples = this%parameter_list%v
    else
      v_samples = get_greville_from_knot_vector(this%degree(2), this%num_cpoints(2), this%knot_vector%v)
    end if

    allocate(u_samples(sample_count))
!$omp parallel do default(none) private(i) &
!$omp shared(sample_count,u_samples,v_samples,this,start_u,target_length,move_positive,iter_limit,solve_tol,unique_u,rw_u)
    do i = 1, sample_count
      u_samples(i) = solve_u_offset_parameter(this, v_samples(i), start_u, target_length, &
                                              move_positive, iter_limit, solve_tol, unique_u, rw_u)
    end do
!$omp end parallel do

    max_sample_count = max(33, 8*sample_count)
    call refine_offset_line_samples(this, start_u, target_length, move_positive, iter_limit, solve_tol, fit_tol, &
                                    max_sample_count, unique_u, rw_u, v_samples, u_samples)

    sample_count = size(v_samples)
    if (degree_out > sample_count-1) degree_out = sample_count-1

    allocate(offset_points(this%dimension, sample_count))
!$omp parallel do default(none) private(i) shared(sample_count,offset_points,u_samples,v_samples,this)
    do i = 1, sample_count
      offset_points(:,i) = this%evaluate(u_samples(i), v_samples(i))
    end do
!$omp end parallel do

    call offset_curve%create(degree_out, offset_points, rational=.false., method=trim(param_method))

    deallocate(v_samples)
    deallocate(u_samples)
    deallocate(offset_points)
    deallocate(unique_u)
    deallocate(rw_u)

  end function create_surface_offset_line


  !####################################################################################################
  !>@brief   Create a constant-arc-length offset curve on the surface from an existing
  !!         reference uv-trace on the surface.
  !!
  !!         The input `par_surface` contains reference surface parameters with shape `(2,n)`.
  !!         In contrast to `create_offset_line`, the reference line is not a constant-u isocurve,
  !!         but the per-sample surface parameters supplied in `par_surface`. For every handed-over
  !!         reference parameter pair `(u_ref,v_ref)` the returned curve point is constructed on
  !!         the same constant-v surface section by moving the requested signed physical arc length
  !!         in u-direction. Positive `offset` follows increasing surface-u, negative `offset`
  !!         decreasing surface-u.
  !####################################################################################################
  subroutine create_surface_offset_line_from_uv(this, par_surface, offset, &
                                                offset_curve, offset_par_surface, &
                                                curve_degree, method, tolerance, geom_tol, &
                                                max_iterations)
    implicit none
    class(b_spline_surface), intent(in)           :: this                    !< input surface
    real(rk)               , intent(in)           :: par_surface(:,:)        !< surface parameters of the reference intersection trace, shape (2,n)
    real(rk)               , intent(in)           :: offset                  !< signed offset distance, with positive sign mapped to increasing surface-u direction
    type(b_spline_curve)   , intent(out)          :: offset_curve            !< created offset curve
    real(rk), allocatable  , intent(out)          :: offset_par_surface(:,:) !< evaluated surface parameters of the offset curve, shape (2,n)
    integer                , intent(in), optional :: curve_degree            !< degree of returned B-spline curve
    character(len=*)       , intent(in), optional :: method                  !< parameterization method for curve fitting
    real(rk)               , intent(in), optional :: tolerance               !< Newton convergence tolerance
    real(rk)               , intent(in), optional :: geom_tol                !< geometric residual tolerance to the shifted plane
    integer                , intent(in), optional :: max_iterations          !< maximum Newton iterations per point

    logical                      :: move_positive
    integer                      :: degree_out
    integer                      :: i
    integer                      :: iter_limit
    integer                      :: sample_count
    real(rk)                     :: bbox_max(3)
    real(rk)                     :: bbox_min(3)
    real(rk)                     :: fit_tol
    real(rk)                     :: scale
    real(rk)                     :: solve_tol
    real(rk)                     :: target_length
    real(rk), allocatable        :: fixed_v_samples(:)
    real(rk), allocatable        :: unique_u(:)
    real(rk), allocatable        :: offset_points(:,:)
    real(rk), allocatable        :: reference_u_samples(:)
    real(rk), allocatable        :: rw_u(:,:)
    character(len=32)            :: param_method

    if (.not. allocated(this%knot_vector%u) .or. .not. allocated(this%knot_vector%v) .or. .not. allocated(this%c_points)) then
      write(*,'("create_offset_line_from_uv: knot vectors and control points must be available! Abort!")')
      read(*,*)
      stop
    end if

    if (size(par_surface, dim=1) /= 2) then
      write(*,'("create_offset_line_from_uv: par_surface must have shape (2,n)! Abort!")')
      read(*,*)
      stop
    end if

    sample_count = size(par_surface, dim=2)
    if (sample_count < 2) then
      write(*,'("create_offset_line_from_uv: at least 2 parameter points are required! Abort!")')
      read(*,*)
      stop
    end if

    call this%compute_bbox(bbox_min, bbox_max)
    scale = max(norm2(bbox_max-bbox_min), 1.0_rk)

    solve_tol = max(1.0e-8_rk*scale, 1.0e2_rk*eps)
    fit_tol = 1.0e-4_rk*scale
    if (present(tolerance)) solve_tol = tolerance
    if (present(geom_tol)) fit_tol = geom_tol
    if (solve_tol <= 0.0_rk .or. fit_tol <= 0.0_rk) then
      write(*,'("create_offset_line_from_uv: tolerance must be positive! Abort!")')
      read(*,*)
      stop
    end if

    iter_limit = 50
    if (present(max_iterations)) iter_limit = max_iterations
    if (iter_limit < 1) then
      write(*,'("create_offset_line_from_uv: max_iterations must be at least 1! Abort!")')
      read(*,*)
      stop
    end if

    if (present(curve_degree)) then
      degree_out = curve_degree
    else
      degree_out = min(3, sample_count-1)
    end if
    if (degree_out < 1) then
      write(*,'("create_offset_line_from_uv: curve_degree must be at least 1! Abort!")')
      read(*,*)
      stop
    end if
    if (degree_out > sample_count-1) degree_out = sample_count-1

    param_method = 'centripetal'
    if (present(method)) param_method = method

    allocate(reference_u_samples(sample_count))
    allocate(fixed_v_samples(sample_count))
    reference_u_samples = max(0.0_rk, min(1.0_rk, par_surface(1,:)))
    fixed_v_samples     = max(0.0_rk, min(1.0_rk, par_surface(2,:)))

    allocate(offset_par_surface(2, sample_count))
    offset_par_surface(1,:) = reference_u_samples
    offset_par_surface(2,:) = fixed_v_samples

    if (abs(offset) <= solve_tol) then
      allocate(offset_points(this%dimension, sample_count))
      !$omp parallel do default(none) private(i) shared(this,sample_count,offset_points,reference_u_samples,fixed_v_samples)
      do i = 1, sample_count
        offset_points(:,i) = this%evaluate(reference_u_samples(i), fixed_v_samples(i))
      end do
      !$omp end parallel do
      call offset_curve%create(degree_out, offset_points, rational=.false., method=trim(param_method))
      deallocate(offset_points)
      deallocate(reference_u_samples)
      deallocate(fixed_v_samples)
      return
    end if

    target_length = abs(offset)
    move_positive = (offset >= 0.0_rk)

    call build_offset_line_u_cache(this, unique_u, rw_u)

    !$omp parallel do default(none) private(i) &
    !$omp shared(this,sample_count,offset_par_surface,reference_u_samples,fixed_v_samples,target_length,move_positive,iter_limit,solve_tol,unique_u,rw_u)
    do i = 1, sample_count
      offset_par_surface(1,i) = solve_u_offset_parameter(this, &
                                                         fixed_v_samples(i), &
                                                         reference_u_samples(i), &
                                                         target_length, &
                                                         move_positive, &
                                                         iter_limit, &
                                                         solve_tol, &
                                                         unique_u, &
                                                         rw_u)
    end do
    !$omp end parallel do
    offset_par_surface(2,:) = fixed_v_samples

    allocate(offset_points(this%dimension, sample_count))
    !$omp parallel do default(none) private(i) shared(this,sample_count,offset_points,offset_par_surface)
    do i = 1, sample_count
      offset_points(:,i) = this%evaluate(offset_par_surface(1,i), offset_par_surface(2,i))
    end do
    !$omp end parallel do
    call offset_curve%create(degree_out, offset_points, rational=.false., method=trim(param_method))

    deallocate(offset_points)
    deallocate(reference_u_samples)
    deallocate(fixed_v_samples)
    deallocate(unique_u)
    deallocate(rw_u)

  end subroutine create_surface_offset_line_from_uv


  !####################################################################################################
  !>@brief   PRIVATE HELPER: Build reusable u-direction quadrature data for offset-line integration.
  !####################################################################################################
  subroutine build_offset_line_u_cache(this, unique_u, rw_u)
    use FLIES_aux_math, only : gaussquad
    implicit none
    class(b_spline_surface), intent(in)  :: this          !< input surface
    real(rk), allocatable  , intent(out) :: unique_u(:)   !< unique u knot values
    real(rk), allocatable  , intent(out) :: rw_u(:,:)     !< Gauss roots and weights for u integration

    integer :: num_integ_u
    integer :: num_unique_u

    num_integ_u = this%order(1)
    rw_u = gaussquad(num_integ_u)

    num_unique_u = this%num_knots(1) - 2*(this%order(1)-1)
    allocate(unique_u(num_unique_u))
    unique_u = this%knot_vector%u(this%order(1):this%order(1)+num_unique_u-1)

  end subroutine build_offset_line_u_cache


  !####################################################################################################
  !>@brief   PRIVATE HELPER: Refine one surface u-parameter onto a parallel offset plane at fixed v.
  !####################################################################################################
  subroutine refine_surface_plane_offset_u_only(this, p_normal, p_ref, v_fixed, u_curr, tol, gtol, max_iter, converged)
    implicit none
    class(b_spline_surface), intent(in)    :: this        !< input surface
    real(rk)               , intent(in)    :: p_normal(3) !< plane normal of the offset plane
    real(rk)               , intent(in)    :: p_ref(3)    !< reference point on the offset plane
    real(rk)               , intent(in)    :: v_fixed     !< fixed v-parameter on the surface
    real(rk)               , intent(inout) :: u_curr      !< input/output u seed on the surface
    real(rk)               , intent(in)    :: tol         !< parameter convergence tolerance
    real(rk)               , intent(in)    :: gtol        !< geometric plane residual tolerance
    integer                , intent(in)    :: max_iter    !< maximum number of Newton iterations
    logical                , intent(out)   :: converged   !< true if refinement converged

    integer, parameter :: MAX_BACKTRACK = 3

    integer  :: bt, iter
    real(rk) :: delta_u, f, f_du, f_prev, step, step_u, u_prev
    real(rk) :: du_vec(3), pt(3)
    real(rk) :: v_eval

    converged = .false.
    u_curr = max(0.0_rk, min(1.0_rk, u_curr))
    v_eval = max(0.0_rk, min(1.0_rk, v_fixed))
    pt = this%evaluate(u_curr, v_eval)
    f = dot_product(p_normal, pt - p_ref)

    do iter = 1, max_iter
      if (abs(f) < gtol) then
        converged = .true.
        return
      end if

      call evaluate_surface_u_derivative_only(this, u_curr, v_eval, du_vec)
      f_du = dot_product(p_normal, du_vec)
      if (abs(f_du) < eps) return

      delta_u = -f / f_du

      f_prev = abs(f)
      step = 1.0_rk
      do bt = 0, MAX_BACKTRACK
        u_prev = u_curr
        step_u = step*delta_u
        u_curr = max(0.0_rk, min(1.0_rk, u_prev + step_u))
        pt = this%evaluate(u_curr, v_eval)
        f = dot_product(p_normal, pt - p_ref)
        if (abs(f) <= f_prev .or. bt == MAX_BACKTRACK) exit
        u_curr = u_prev
        step = 0.5_rk*step
      end do

      if (step_u*step_u < tol*tol) then
        converged = (abs(f) < gtol)
        return
      end if
    end do

  end subroutine refine_surface_plane_offset_u_only


  !####################################################################################################
  !>@brief   PRIVATE HELPER: Refine one surface parameter pair onto a parallel offset plane.
  !####################################################################################################
  subroutine refine_surface_plane_offset_seed(this, p_normal, p_ref, u_curr, v_curr, tol, gtol, max_iter, converged)
    implicit none
    class(b_spline_surface), intent(in)    :: this       !< input surface
    real(rk)               , intent(in)    :: p_normal(3)!< plane normal of the offset plane
    real(rk)               , intent(in)    :: p_ref(3)   !< reference point on the offset plane
    real(rk)               , intent(inout) :: u_curr     !< input/output u seed on the surface
    real(rk)               , intent(inout) :: v_curr     !< input/output v seed on the surface
    real(rk)               , intent(in)    :: tol        !< parameter convergence tolerance
    real(rk)               , intent(in)    :: gtol       !< geometric plane residual tolerance
    integer                , intent(in)    :: max_iter   !< maximum number of Newton iterations
    logical                , intent(out)   :: converged  !< true if refinement converged

    integer, parameter :: MAX_BACKTRACK = 3

    integer  :: bt, iter
    real(rk) :: delta_u, delta_v, denom, f, f_du, f_dv, f_prev, step
    real(rk) :: du_vec(3), dv_vec(3), pt(3)

    converged = .false.
    u_curr = max(0.0_rk, min(1.0_rk, u_curr))
    v_curr = max(0.0_rk, min(1.0_rk, v_curr))
    pt = this%evaluate(u_curr, v_curr)
    f = dot_product(p_normal, pt - p_ref)

    do iter = 1, max_iter
      if (abs(f) < gtol) then
        converged = .true.
        return
      end if

      call this%evaluate_derivs(u_curr, v_curr, du_vec, dv_vec)
      f_du = dot_product(p_normal, du_vec)
      f_dv = dot_product(p_normal, dv_vec)
      denom = f_du**2 + f_dv**2
      if (denom < eps**2) return

      delta_u = -f * f_du / denom
      delta_v = -f * f_dv / denom

      f_prev = abs(f)
      step = 1.0_rk
      do bt = 0, MAX_BACKTRACK
        u_curr = max(0.0_rk, min(1.0_rk, u_curr + step*delta_u))
        v_curr = max(0.0_rk, min(1.0_rk, v_curr + step*delta_v))
        pt = this%evaluate(u_curr, v_curr)
        f = dot_product(p_normal, pt - p_ref)
        if (abs(f) <= f_prev .or. bt == MAX_BACKTRACK) exit
        u_curr = u_curr - step*delta_u
        v_curr = v_curr - step*delta_v
        step = 0.5_rk*step
      end do

      if (delta_u*delta_u + delta_v*delta_v < tol*tol) then
        converged = (abs(f) < gtol)
        return
      end if
    end do

  end subroutine refine_surface_plane_offset_seed


  !####################################################################################################
  !>@brief   PRIVATE HELPER: Determine the plane-shift sign so positive offsets follow increasing u.
  !####################################################################################################
  subroutine determine_surface_plane_offset_sign(this, plane, par_surface, tol, gtol, max_iter, offset_sign)
    implicit none
    class(b_spline_surface), intent(in)  :: this             !< input surface
    type(b_spline_plane)   , intent(in)  :: plane            !< reference plane
    real(rk)               , intent(in)  :: par_surface(:,:) !< surface parameters of the reference intersection trace
    real(rk)               , intent(in)  :: tol              !< parameter convergence tolerance
    real(rk)               , intent(in)  :: gtol             !< geometric plane residual tolerance
    integer                , intent(in)  :: max_iter         !< maximum Newton iterations
    real(rk)               , intent(out) :: offset_sign      !< sign multiplier for the plane normal

    integer                :: idx
    integer                :: num_used
    integer                :: sample_count
    integer                :: sample_idx(3)
    logical                :: converged
    real(rk)               :: bbox_max(3)
    real(rk)               :: bbox_min(3)
    real(rk)               :: probe_offset
    real(rk)               :: p_normal(3)
    real(rk)               :: p_ref(3)
    real(rk)               :: sum_du
    real(rk)               :: u_trial
    real(rk)               :: v_trial

    sample_count = size(par_surface, dim=2)
    sample_idx = [1, max(1, (sample_count+1)/2), sample_count]

    call this%compute_bbox(bbox_min, bbox_max)
    probe_offset = max(1.0e-4_rk*norm2(bbox_max-bbox_min), 10.0_rk*gtol)
    if (probe_offset <= eps) probe_offset = 1.0e-4_rk

    p_normal = plane%normal()
    p_ref = plane%reference_point() + probe_offset*p_normal

    sum_du = 0.0_rk
    num_used = 0
    do idx = 1, size(sample_idx)
      u_trial = max(0.0_rk, min(1.0_rk, par_surface(1, sample_idx(idx))))
      v_trial = max(0.0_rk, min(1.0_rk, par_surface(2, sample_idx(idx))))
      call refine_surface_plane_offset_u_only(this, p_normal, p_ref, v_trial, u_trial, tol, gtol, max_iter, converged)
      if (converged) then
        sum_du = sum_du + (u_trial - par_surface(1, sample_idx(idx)))
        num_used = num_used + 1
      end if
    end do

    offset_sign = 1.0_rk
    if (num_used > 0) then
      if (sum_du < 0.0_rk) offset_sign = -1.0_rk
    end if

  end subroutine determine_surface_plane_offset_sign


  !####################################################################################################
  !>@brief   PRIVATE HELPER: Decide whether one offset-plane segment needs midpoint refinement.
  !####################################################################################################
  logical function needs_surface_plane_offset_refinement(p_left, p_right, gtol, u_left, v_left, u_right, v_right)
    implicit none
    real(rk), intent(in) :: p_left(3)  !< left point on the offset curve
    real(rk), intent(in) :: p_right(3) !< right point on the offset curve
    real(rk), intent(in) :: gtol       !< geometric tolerance used for deflection threshold
    real(rk), intent(in) :: u_left     !< left u parameter
    real(rk), intent(in) :: v_left     !< left v parameter
    real(rk), intent(in) :: u_right    !< right u parameter
    real(rk), intent(in) :: v_right    !< right v parameter

    real(rk), parameter :: DEFLECTION_FACTOR = 0.02_rk
    real(rk), parameter :: PARAM_SPAN_LIMIT  = 0.10_rk

    real(rk) :: seg_len

    seg_len = norm2(p_right - p_left)
    needs_surface_plane_offset_refinement = seg_len > max(10.0_rk*gtol, DEFLECTION_FACTOR)
    if (.not. needs_surface_plane_offset_refinement) then
      needs_surface_plane_offset_refinement = abs(u_right-u_left) > PARAM_SPAN_LIMIT .or. &
                                              abs(v_right-v_left) > PARAM_SPAN_LIMIT
    end if

  end function needs_surface_plane_offset_refinement


  !####################################################################################################
  !>@brief   PRIVATE HELPER: Adaptively refine the v-sampling of the offset line in regions of strong bending.
  !####################################################################################################
  subroutine refine_offset_line_samples(this, reference_u, target_length, move_positive, &
                                        max_iterations, solve_tol, fit_tol, &
                                        max_sample_count, unique_u, rw_u, v_samples, u_samples)
    implicit none
    class(b_spline_surface), intent(in)    :: this             !< input surface
    real(rk)               , intent(in)    :: reference_u      !< reference u-line
    real(rk)               , intent(in)    :: target_length    !< requested arc-length offset
    logical                , intent(in)    :: move_positive    !< offset direction in u
    integer                , intent(in)    :: max_iterations   !< maximum number of bisection iterations
    real(rk)               , intent(in)    :: solve_tol        !< arc-length solver tolerance
    real(rk)               , intent(in)    :: fit_tol          !< geometric refinement tolerance
    integer                , intent(in)    :: max_sample_count !< hard limit for adaptive refinement
    real(rk)               , intent(in)    :: unique_u(:)      !< cached unique u knot values
    real(rk)               , intent(in)    :: rw_u(:,:)        !< cached Gauss roots and weights for u integration
    real(rk), allocatable  , intent(inout) :: v_samples(:)     !< v-samples, refined in place
    real(rk), allocatable  , intent(inout) :: u_samples(:)     !< matching u-samples, refined in place

    logical                :: refined
    integer                :: allowed
    integer                :: i
    integer                :: n_old
    integer                :: n_new
    integer                :: num_insert
    real(rk)               :: max_error
    logical  , allocatable :: insert_mid(:)
    real(rk) , allocatable :: midpoint_error(:)
    real(rk) , allocatable :: midpoint_u(:)
    real(rk) , allocatable :: new_u(:)
    real(rk) , allocatable :: new_v(:)

    do
      n_old = size(v_samples)
      if (n_old >= max_sample_count) exit

      allocate(insert_mid(n_old-1))
      allocate(midpoint_error(n_old-1))
      allocate(midpoint_u(n_old-1))

      insert_mid = .false.
      midpoint_error = 0.0_rk
      midpoint_u = 0.0_rk
      refined = .false.

!$omp parallel do default(none) private(i) &
!$omp shared(n_old,v_samples,u_samples,this,reference_u,target_length,move_positive,max_iterations,solve_tol,unique_u,rw_u,midpoint_u,midpoint_error)
      do i = 1, n_old-1
        call evaluate_offset_interval_error(this, v_samples(i), u_samples(i), v_samples(i+1), &
                                            u_samples(i+1), reference_u, target_length, move_positive, &
                                            max_iterations, solve_tol, unique_u, rw_u, &
                                            midpoint_u(i), midpoint_error(i))
      end do
!$omp end parallel do

!$omp parallel do default(none) private(i) shared(n_old,midpoint_error,fit_tol,insert_mid)
      do i = 1, n_old-1
        if (midpoint_error(i) > fit_tol) insert_mid(i) = .true.
      end do
!$omp end parallel do
      refined = any(insert_mid)

      if (.not. refined) then
        deallocate(insert_mid, midpoint_error, midpoint_u)
        exit
      end if

      num_insert = count(insert_mid)
      allowed = max_sample_count - n_old
      if (num_insert > allowed) then
        do while (count(insert_mid) > allowed)
          max_error = huge(1.0_rk)
          n_new = 0
          do i = 1, n_old-1
            if (.not. insert_mid(i)) cycle
            if (midpoint_error(i) < max_error) then
              max_error = midpoint_error(i)
              n_new = i
            end if
          end do
          if (n_new <= 0) exit
          insert_mid(n_new) = .false.
        end do
        num_insert = count(insert_mid)
      end if

      if (num_insert <= 0) then
        deallocate(insert_mid, midpoint_error, midpoint_u)
        exit
      end if

      n_new = n_old + num_insert
      allocate(new_v(n_new))
      allocate(new_u(n_new))

      new_v(1) = v_samples(1)
      new_u(1) = u_samples(1)
      n_new = 1
      do i = 1, n_old-1
        if (insert_mid(i)) then
          n_new = n_new + 1
          new_v(n_new) = 0.5_rk*(v_samples(i) + v_samples(i+1))
          new_u(n_new) = midpoint_u(i)
        end if
        n_new = n_new + 1
        new_v(n_new) = v_samples(i+1)
        new_u(n_new) = u_samples(i+1)
      end do

      call move_alloc(new_v, v_samples)
      call move_alloc(new_u, u_samples)
      deallocate(insert_mid, midpoint_error, midpoint_u)
    end do

  end subroutine refine_offset_line_samples


  !####################################################################################################
  !>@brief   PRIVATE HELPER: Adaptively refine the offset-line sampling when the reference line is
  !!         given by surface parameter pairs rather than by a constant reference u-line.
  !####################################################################################################
  subroutine refine_offset_line_samples_from_trace(this, target_length, move_positive, &
                                                   max_iterations, solve_tol, fit_tol, &
                                                   max_sample_count, unique_u, rw_u, &
                                                   reference_u_samples, v_samples, u_samples)
    implicit none
    class(b_spline_surface), intent(in)    :: this                !< input surface
    real(rk)               , intent(in)    :: target_length       !< requested arc-length offset
    logical                , intent(in)    :: move_positive       !< offset direction in u
    integer                , intent(in)    :: max_iterations      !< maximum number of bisection iterations
    real(rk)               , intent(in)    :: solve_tol           !< arc-length solver tolerance
    real(rk)               , intent(in)    :: fit_tol             !< geometric refinement tolerance
    integer                , intent(in)    :: max_sample_count    !< hard limit for adaptive refinement
    real(rk)               , intent(in)    :: unique_u(:)         !< cached unique u knot values
    real(rk)               , intent(in)    :: rw_u(:,:)           !< cached Gauss roots and weights for u integration
    real(rk), allocatable  , intent(inout) :: reference_u_samples(:) !< reference u-samples, refined in place
    real(rk), allocatable  , intent(inout) :: v_samples(:)        !< v-samples, refined in place
    real(rk), allocatable  , intent(inout) :: u_samples(:)        !< offset u-samples, refined in place

    logical                :: refined
    integer                :: allowed
    integer                :: i
    integer                :: n_old
    integer                :: n_new
    integer                :: num_insert
    real(rk)               :: max_error
    logical  , allocatable :: insert_mid(:)
    real(rk) , allocatable :: midpoint_error(:)
    real(rk) , allocatable :: midpoint_reference_u(:)
    real(rk) , allocatable :: midpoint_u(:)
    real(rk) , allocatable :: new_reference_u(:)
    real(rk) , allocatable :: new_u(:)
    real(rk) , allocatable :: new_v(:)

    do
      n_old = size(v_samples)
      if (n_old >= max_sample_count) exit

      allocate(insert_mid(n_old-1))
      allocate(midpoint_error(n_old-1))
      allocate(midpoint_reference_u(n_old-1))
      allocate(midpoint_u(n_old-1))

      insert_mid = .false.
      midpoint_error = 0.0_rk
      midpoint_reference_u = 0.0_rk
      midpoint_u = 0.0_rk
      refined = .false.

!$omp parallel do default(none) private(i) &
!$omp shared(n_old,v_samples,reference_u_samples,u_samples,this,target_length,move_positive,max_iterations,solve_tol,unique_u,rw_u,midpoint_reference_u,midpoint_u,midpoint_error)
      do i = 1, n_old-1
        call evaluate_offset_interval_error_from_trace(this, v_samples(i), reference_u_samples(i), u_samples(i), &
                                                       v_samples(i+1), reference_u_samples(i+1), u_samples(i+1), &
                                                       target_length, move_positive, max_iterations, solve_tol, &
                                                       unique_u, rw_u, midpoint_reference_u(i), midpoint_u(i), &
                                                       midpoint_error(i))
      end do
!$omp end parallel do

!$omp parallel do default(none) private(i) shared(n_old,midpoint_error,fit_tol,insert_mid)
      do i = 1, n_old-1
        if (midpoint_error(i) > fit_tol) insert_mid(i) = .true.
      end do
!$omp end parallel do
      refined = any(insert_mid)

      if (.not. refined) then
        deallocate(insert_mid, midpoint_error, midpoint_reference_u, midpoint_u)
        exit
      end if

      num_insert = count(insert_mid)
      allowed = max_sample_count - n_old
      if (num_insert > allowed) then
        do while (count(insert_mid) > allowed)
          max_error = huge(1.0_rk)
          n_new = 0
          do i = 1, n_old-1
            if (.not. insert_mid(i)) cycle
            if (midpoint_error(i) < max_error) then
              max_error = midpoint_error(i)
              n_new = i
            end if
          end do
          if (n_new <= 0) exit
          insert_mid(n_new) = .false.
        end do
        num_insert = count(insert_mid)
      end if

      if (num_insert <= 0) then
        deallocate(insert_mid, midpoint_error, midpoint_reference_u, midpoint_u)
        exit
      end if

      n_new = n_old + num_insert
      allocate(new_reference_u(n_new))
      allocate(new_v(n_new))
      allocate(new_u(n_new))

      new_reference_u(1) = reference_u_samples(1)
      new_v(1) = v_samples(1)
      new_u(1) = u_samples(1)
      n_new = 1
      do i = 1, n_old-1
        if (insert_mid(i)) then
          n_new = n_new + 1
          new_reference_u(n_new) = midpoint_reference_u(i)
          new_v(n_new) = 0.5_rk*(v_samples(i) + v_samples(i+1))
          new_u(n_new) = midpoint_u(i)
        end if
        n_new = n_new + 1
        new_reference_u(n_new) = reference_u_samples(i+1)
        new_v(n_new) = v_samples(i+1)
        new_u(n_new) = u_samples(i+1)
      end do

      call move_alloc(new_reference_u, reference_u_samples)
      call move_alloc(new_v, v_samples)
      call move_alloc(new_u, u_samples)
      deallocate(insert_mid, midpoint_error, midpoint_reference_u, midpoint_u)
    end do

  end subroutine refine_offset_line_samples_from_trace


  !####################################################################################################
  !>@brief   PRIVATE HELPER: Evaluate the midpoint error of one offset-line interval.
  !####################################################################################################
  subroutine evaluate_offset_interval_error(this, v_left, u_left, v_right, u_right, reference_u, &
                                            target_length, move_positive, max_iterations, solve_tol, &
                                            unique_u, rw_u, u_mid, error)
    implicit none
    class(b_spline_surface), intent(in)  :: this           !< input surface
    real(rk)               , intent(in)  :: v_left         !< left v-parameter
    real(rk)               , intent(in)  :: u_left         !< left u-parameter on the offset line
    real(rk)               , intent(in)  :: v_right        !< right v-parameter
    real(rk)               , intent(in)  :: u_right        !< right u-parameter on the offset line
    real(rk)               , intent(in)  :: reference_u    !< reference u-line
    real(rk)               , intent(in)  :: target_length  !< requested arc-length offset
    logical                , intent(in)  :: move_positive  !< offset direction in u
    integer                , intent(in)  :: max_iterations !< maximum number of bisection iterations
    real(rk)               , intent(in)  :: solve_tol      !< arc-length solver tolerance
    real(rk)               , intent(in)  :: unique_u(:)    !< cached unique u knot values
    real(rk)               , intent(in)  :: rw_u(:,:)      !< cached Gauss roots and weights for u integration
    real(rk)               , intent(out) :: u_mid          !< exact midpoint u-value on the offset line
    real(rk)               , intent(out) :: error          !< geometric midpoint error

    real(rk) :: p_exact(3)
    real(rk) :: p_left(3)
    real(rk) :: p_linear(3)
    real(rk) :: p_parametric(3)
    real(rk) :: p_right(3)
    real(rk) :: v_mid

    v_mid = 0.5_rk*(v_left + v_right)
    u_mid = solve_u_offset_parameter(this, v_mid, reference_u, target_length, move_positive, &
                                     max_iterations, solve_tol, unique_u, rw_u)

    p_left = this%evaluate(u_left,  v_left)
    p_right = this%evaluate(u_right, v_right)
    p_exact = this%evaluate(u_mid,   v_mid)
    p_linear = 0.5_rk*(p_left + p_right)
    p_parametric = this%evaluate(0.5_rk*(u_left + u_right), v_mid)

    error = max(norm2(p_exact-p_linear), norm2(p_exact-p_parametric))

  end subroutine evaluate_offset_interval_error


  !####################################################################################################
  !>@brief   PRIVATE HELPER: Evaluate the midpoint error of one offset-line interval when the
  !!         reference line is given by parameter pairs on the surface.
  !####################################################################################################
  subroutine evaluate_offset_interval_error_from_trace(this, v_left, reference_u_left, u_left, &
                                                       v_right, reference_u_right, u_right, &
                                                       target_length, move_positive, max_iterations, &
                                                       solve_tol, unique_u, rw_u, reference_u_mid, &
                                                       u_mid, error)
    implicit none
    class(b_spline_surface), intent(in)  :: this              !< input surface
    real(rk)               , intent(in)  :: v_left            !< left v-parameter
    real(rk)               , intent(in)  :: reference_u_left  !< left reference u-parameter
    real(rk)               , intent(in)  :: u_left            !< left offset u-parameter
    real(rk)               , intent(in)  :: v_right           !< right v-parameter
    real(rk)               , intent(in)  :: reference_u_right !< right reference u-parameter
    real(rk)               , intent(in)  :: u_right           !< right offset u-parameter
    real(rk)               , intent(in)  :: target_length     !< requested arc-length offset
    logical                , intent(in)  :: move_positive     !< offset direction in u
    integer                , intent(in)  :: max_iterations    !< maximum number of bisection iterations
    real(rk)               , intent(in)  :: solve_tol         !< arc-length solver tolerance
    real(rk)               , intent(in)  :: unique_u(:)       !< cached unique u knot values
    real(rk)               , intent(in)  :: rw_u(:,:)         !< cached Gauss roots and weights for u integration
    real(rk)               , intent(out) :: reference_u_mid   !< midpoint reference u-value
    real(rk)               , intent(out) :: u_mid             !< exact midpoint u-value on the offset line
    real(rk)               , intent(out) :: error             !< geometric midpoint error

    real(rk) :: p_exact(3)
    real(rk) :: p_left(3)
    real(rk) :: p_linear(3)
    real(rk) :: p_parametric(3)
    real(rk) :: p_right(3)
    real(rk) :: v_mid

    v_mid = 0.5_rk*(v_left + v_right)
    reference_u_mid = 0.5_rk*(reference_u_left + reference_u_right)
    u_mid = solve_u_offset_parameter(this, v_mid, reference_u_mid, target_length, move_positive, &
                                     max_iterations, solve_tol, unique_u, rw_u)

    p_left = this%evaluate(u_left, v_left)
    p_right = this%evaluate(u_right, v_right)
    p_exact = this%evaluate(u_mid, v_mid)
    p_linear = 0.5_rk*(p_left + p_right)
    p_parametric = this%evaluate(0.5_rk*(u_left + u_right), v_mid)

    error = max(norm2(p_exact-p_linear), norm2(p_exact-p_parametric))

  end subroutine evaluate_offset_interval_error_from_trace


  !####################################################################################################
  !>@brief  Compute the arc-length of a constant-v section between two u-parameters.
  !####################################################################################################
  impure function calc_u_section_arclength(this, v, u_start, u_end, unique_u, rw_u) result(length)
    use FLIES_aux_math, only : gaussquad
    implicit none
    class(b_spline_surface), intent(in)           :: this        !< surface object
    real(rk)               , intent(in)           :: v           !< v-parameter in [0,1] for the constant-v section
    real(rk)               , intent(in)           :: u_start     !< u-parameter in [0,1] for the start of the section
    real(rk)               , intent(in)           :: u_end       !< u-parameter in [0,1] for the end of the section
    real(rk)               , intent(in), optional :: unique_u(:) !< cached unique u knot values
    real(rk)               , intent(in), optional :: rw_u(:,:)   !< cached Gauss roots and weights for u integration
    real(rk)                                      :: length      !< arc-length of the section

    integer               :: i_span, ig
    integer               :: num_integ_u
    integer               :: num_unique_u
    real(rk)              :: lo, hi
    real(rk)              :: u_lo, u_hi
    real(rk)              :: u_pt, w_u
    real(rk)              :: deriv_u(3)
    real(rk), allocatable :: local_unique_u(:)
    real(rk), allocatable :: local_rw_u(:,:)

    length = 0.0_rk
    if (abs(u_end-u_start) <= eps) return

    lo = min(u_start, u_end)
    hi = max(u_start, u_end)

    if (present(unique_u) .and. present(rw_u)) then
      ! Use the cached quadrature data for speedup
      do i_span = 1, size(unique_u)-1
        u_lo = max(lo, unique_u(i_span))
        u_hi = min(hi, unique_u(i_span+1))
        if (u_hi-u_lo <= eps) cycle

        do ig = 1, size(rw_u,2)
          u_pt = (rw_u(1,ig)+1.0_rk)*0.5_rk*(u_hi-u_lo) + u_lo
          w_u  =  rw_u(2,ig)        *0.5_rk*(u_hi-u_lo)

          call evaluate_surface_u_derivative_only(this, u_pt, v, deriv_u)
          length = length + w_u*norm2(deriv_u)
        end do
      end do
    else
      ! No cached quadrature data available, compute it on the fly
      num_integ_u = this%order(1)
      local_rw_u = gaussquad(num_integ_u)

      num_unique_u = this%num_knots(1) - 2*(this%order(1)-1)
      allocate(local_unique_u(num_unique_u))
      local_unique_u = this%knot_vector%u(this%order(1):this%order(1)+num_unique_u-1)

      do i_span = 1, size(local_unique_u)-1
        u_lo = max(lo, local_unique_u(i_span))
        u_hi = min(hi, local_unique_u(i_span+1))
        if (u_hi-u_lo <= eps) cycle

        do ig = 1, size(local_rw_u,2)
          u_pt = (local_rw_u(1,ig)+1.0_rk)*0.5_rk*(u_hi-u_lo) + u_lo
          w_u  =  local_rw_u(2,ig)        *0.5_rk*(u_hi-u_lo)

          call evaluate_surface_u_derivative_only(this, u_pt, v, deriv_u)
          length = length + w_u*norm2(deriv_u)
        end do
      end do

      deallocate(local_unique_u)
      deallocate(local_rw_u)
    end if

  end function calc_u_section_arclength


  !####################################################################################################
  !>@brief   PRIVATE HELPER: Evaluate only dS/du at a surface parameter pair.
  !####################################################################################################
  subroutine evaluate_surface_u_derivative_only(this, u, v, deriv_u)
    use FLIES_core_basis_functions, only: BasisFunctionAllFO, BasisFunctionDerAllFO
    implicit none
    class(b_spline_surface), intent(in)  :: this       !< input surface
    real(rk)               , intent(in)  :: u          !< u-parameter in [0,1]
    real(rk)               , intent(in)  :: v          !< v-parameter in [0,1]
    real(rk)               , intent(out) :: deriv_u(3) !< partial derivative dS/du

    integer  :: iu, iv
    integer  :: kidx_u, kidx_v
    real(rk) :: BasU(this%order(1))
    real(rk) :: BasV(this%order(2))
    real(rk) :: DerBasU(this%order(1))

    kidx_u = find_knot_span(u, this%degree(1), this%knot_vector%u)
    kidx_v = find_knot_span(v, this%degree(2), this%knot_vector%v)

    BasU = BasisFunctionAllFO(this%degree(1), this%knot_vector%u, kidx_u, u)
    BasV = BasisFunctionAllFO(this%degree(2), this%knot_vector%v, kidx_v, v)
    DerBasU = BasisFunctionDerAllFO(this%degree(1), this%knot_vector%u, kidx_u, u)

    deriv_u = 0.0_rk
    do iv = 1, this%order(2)
      do iu = 1, this%order(1)
        deriv_u = deriv_u + DerBasU(iu) * BasV(iv) * &
                  this%c_points(1:this%dimension, kidx_u-this%order(1)+iu, kidx_v-this%order(2)+iv)
      end do
    end do

  end subroutine evaluate_surface_u_derivative_only


  !####################################################################################################
  !>@brief   PRIVATE HELPER: Solve the u-parameter for a requested signed arc-length offset on a constant-v section.
  !####################################################################################################
  impure function solve_u_offset_parameter(this, v, reference_u, target_length, move_positive, &
                                           max_iterations, tol, unique_u, rw_u) result(offset_u)
    implicit none
    class(b_spline_surface), intent(in) :: this            !< the surface object
    real(rk)               , intent(in) :: v               !< v-parameter in [0,1] for the constant-v section
    real(rk)               , intent(in) :: reference_u     !< reference u-parameter in [0,1]
    real(rk)               , intent(in) :: target_length   !< target arc-length for the offset
    logical                , intent(in) :: move_positive   !< direction of the offset (true = positive)
    integer                , intent(in) :: max_iterations  !< maximum number of iterations for the solver
    real(rk)               , intent(in) :: tol             !< tolerance for the solver
    real(rk)               , intent(in) :: unique_u(:)     !< cached unique u knot values
    real(rk)               , intent(in) :: rw_u(:,:)       !< cached Gauss roots and weights for u integration
    real(rk)                            :: offset_u        !< resulting u-parameter for the offset

    integer  :: iter
    real(rk) :: current_length
    real(rk) :: current_speed
    real(rk) :: left_u, right_u
    real(rk) :: midpoint_u
    real(rk) :: residual
    real(rk) :: trial_u
    real(rk) :: total_length
    real(rk) :: deriv_u(3)

    if (target_length <= tol) then
      offset_u = reference_u
      return
    end if

    if (move_positive) then
      left_u = reference_u
      right_u = 1.0_rk
      total_length = calc_u_section_arclength(this, v, reference_u, right_u, unique_u, rw_u)

      if (target_length > total_length + tol) then
        offset_u = right_u
        return
      end if
      if (abs(target_length-total_length) <= tol) then
        offset_u = right_u
        return
      end if

      offset_u = min(right_u, reference_u + (target_length/total_length)*(right_u-reference_u))

      do iter = 1, max_iterations
        current_length = calc_u_section_arclength(this, v, reference_u, offset_u, unique_u, rw_u)
        residual = current_length-target_length

        if (abs(residual) <= tol .or. abs(right_u-left_u) <= tol) exit

        if (residual < 0.0_rk) then
          left_u = offset_u
        else
          right_u = offset_u
        end if

        call evaluate_surface_u_derivative_only(this, offset_u, v, deriv_u)
        current_speed = norm2(deriv_u)
        trial_u = huge(1.0_rk)
        if (current_speed > eps) trial_u = offset_u - residual/current_speed
        midpoint_u = 0.5_rk*(left_u + right_u)

        if (trial_u > left_u + tol .and. trial_u < right_u - tol) then
          offset_u = trial_u
        else
          offset_u = midpoint_u
        end if
      end do

    else
      left_u = 0.0_rk
      right_u = reference_u
      total_length = calc_u_section_arclength(this, v, left_u, reference_u, unique_u, rw_u)

      if (target_length > total_length + tol) then
        offset_u = left_u
        return
      end if
      if (abs(target_length-total_length) <= tol) then
        offset_u = left_u
        return
      end if

      offset_u = max(left_u, reference_u - (target_length/total_length)*(reference_u-left_u))

      do iter = 1, max_iterations
        current_length = calc_u_section_arclength(this, v, offset_u, reference_u, unique_u, rw_u)
        residual = current_length-target_length

        if (abs(residual) <= tol .or. abs(right_u-left_u) <= tol) exit

        if (residual > 0.0_rk) then
          left_u = offset_u
        else
          right_u = offset_u
        end if

        call evaluate_surface_u_derivative_only(this, offset_u, v, deriv_u)
        current_speed = norm2(deriv_u)
        trial_u = huge(1.0_rk)
        if (current_speed > eps) trial_u = offset_u + residual/current_speed
        midpoint_u = 0.5_rk*(left_u + right_u)

        if (trial_u > left_u + tol .and. trial_u < right_u - tol) then
          offset_u = trial_u
        else
          offset_u = midpoint_u
        end if
      end do

    end if

    offset_u = min(max(offset_u, left_u), right_u)

  end function solve_u_offset_parameter

end module FLIES_core_surface
