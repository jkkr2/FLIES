!
!####################################################################################################
!>@mainpage F_NURBS - Pure Fortran Non-Uniform Rational B-Spline Library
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
!<@ref todo
!####################################################################################################


! #############################################################################
!###############################################################################
!###############################################################################
!####                               F_NURBS                                 ####
!###           Pure Fortran Non-Uniform Rational B-Spline Library            ###
!###                                                                         ###
!####                                                                       ####
!###############################################################################
!###############################################################################
!###############################################################################


!####################################################################################################
!>@author Johannes Rieke
!!@version 0.2
!!@date 02.10.2018
!####################################################################################################
module F_NURBS_core
  use F_NURBS_precision, only:rk, eps
  implicit none

  private

!  type parameter_u_t
!    real(rk), allocatable :: u(:)
!  end type parameter_u_t

  ! -------------------------------------------------------------------------------------------------
  ! private parameter
  character(len=*), parameter, private :: shape_type_name(2) = ['curve  ', &
                                                                'surface']

  ! -------------------------------------------------------------------------------------------------
  ! private types for surface class
  type, private :: parameter_uv_t
    real(rk), allocatable :: u(:)
    real(rk), allocatable :: v(:)
  end type parameter_uv_t

  type, private :: knot_vector_uv_t
    real(rk), allocatable :: u(:)
    real(rk), allocatable :: v(:)
  end type knot_vector_uv_t

  ! -------------------------------------------------------------------------------------------------


  !####################################################################################################
  !>@brief This is the super class for a shape.
  !!@author Johannes Rieke
  !!@version 0.4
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


  !####################################################################################################
  !>@brief This is the base class for a b-spline shape.
  !!@author Johannes Rieke
  !!@version 0.4
  !!@date 16.10.2018
  !####################################################################################################
  type, public, extends(shape_class) :: b_spline_class

    contains
    generic               :: initialize => initialize_b_spline_curve, initialize_b_spline_surface
    procedure, pass(this) :: initialize_b_spline_curve
    procedure, pass(this) :: initialize_b_spline_surface
  end type b_spline_class

  private :: initialize_b_spline_curve      ! hide this implementation
  private :: initialize_b_spline_surface    ! hide this implementation

  !####################################################################################################
  !>@brief This is the extended class b-spline shape for curves (one independent parameter u).
  !!@author Johannes Rieke
  !!@version 0.4
  !!@date 17.11.2018
  !####################################################################################################
  type, public, extends(b_spline_class) :: b_spline_curve
    integer               :: degree        = 0        !< degree of b-spline
    integer               :: order         = 0        !< order of b-spline order = degree +1
    integer               :: num_knots     = 0        !< number of knots in the knot vector, but not the number of elements of knot vector!!
    integer               :: num_cpoints   = 0        !< number of control points
    real(rk), allocatable :: parameter_list(:)        !< parameters used for knot vector calculation in range of 0...1
    real(rk), allocatable :: knot_vector(:)           !< 1D vector of knots
    real(rk), allocatable :: c_points(:,:)            !< 2D array of 2D/3D control points including weights in rational case
    real(rk), allocatable :: deriv_s(:)               !< optional starting point derivative
    real(rk), allocatable :: deriv_e(:)               !< optional ending   point derivative

    contains
    procedure, pass(this), public  :: create_knots          => create_knots_from_curve_points
    procedure, pass(this), public  :: create_knots_cubic    => create_knots_from_curve_points_cubic
    procedure, pass(this), public  :: calculate_control_points                               !< calculate the control points
    procedure, pass(this), public  :: calculate_control_points_cubic                         !< calculate the control points for cubic curves
    procedure, pass(this), private :: find_knot_span_index                                   !< find the corresponding knot span to a give parameter value
    procedure, pass(this), private :: build_set_linear_equations                             !< set up the system of linear equation to calculate the control points
    procedure, pass(this), public  :: create                => create_b_spline_curve         !< wrapper: initialize, create_knots and calculate_control_points
    procedure, pass(this), public  :: evaluate_at_parameter                                  !< evaluates B-spline at parameter u_i and gives point coordinates back
    procedure, pass(this), public  :: evaluate_at_parameters                                 !< evaluates B-spline at an array of parameters
    generic, public :: evaluate => evaluate_at_parameter, evaluate_at_parameters
    procedure, pass(this), public  :: smallest_distance => find_smallest_distance_to_point   !< minimum distance of a point to the curve and corresponding parameter
    procedure, pass(this), public  :: get_greville                                           !< get the Greville abscissae
    procedure, pass(this), public  :: arclength                                              !< get the arclength of the curve
    procedure, pass(this), public  :: split => split_b_spline_curve                          !< split the curve into two sections at a parameter
    !>@todo procedure :: check_integrity ! implement as hidden utility procedure
  end type b_spline_curve


  !####################################################################################################
  !>@brief This is the extended class b-spline shape for surfaces (two independent parameters u and v).
  !!@author Johannes Rieke
  !!@version 0.3
  !!@date 11.01.2018
  !!@todo b_spline_surface: Implement the same functionality as for curves.
  !####################################################################################################
  type, public, extends(b_spline_class) :: b_spline_surface
    integer               :: degree(2)      = 0        !< degree of b-spline                    in u and v direction
    integer               :: order(2)       = 0        !< order  of b-spline, order = degree+1, in u and v direction
    integer               :: num_knots(2)   = 0        !< number of knots in the knot vector    in u and v direction
    integer               :: num_cpoints(2) = 0        !< number of control points              in u and v direction
    type(parameter_uv_t)  :: parameter_list            !< parameters used for knot vector calculation in range of 0...1 for u an v direction
    type(knot_vector_uv_t):: knot_vector               !< 2D vector of knots                    in u and v direction
    real(rk), allocatable :: c_points(:,:,:)           !< 3D array of 2D/3D control points including weights in rational case

    contains
    procedure, pass(this), public  :: create_knots => create_knots_from_grid_points
    procedure, pass(this), public  :: calculate_control_points => calculate_control_points_surface
    procedure, pass(this), public  :: create => create_b_spline_surface
    procedure, pass(this), public  :: extract_curve => extract_curve_from_surface
    procedure, pass(this), public  :: split => split_b_spline_surface
    procedure, pass(this), private :: evaluate_surface_at_parameter
    procedure, pass(this), private :: evaluate_surface_at_parameters
    generic, public :: evaluate => evaluate_surface_at_parameter, evaluate_surface_at_parameters
    procedure, pass(this), public  :: area => calc_surface_area
  end type b_spline_surface


  !
  ! ------------- BEZIER ------------------------------------------------------------------------------
  !


  !####################################################################################################
  !>@brief This is the base class for a Bezier shape.
  !!@author Johannes Rieke
  !!@version 0.2
  !!@date 16.10.2018
  !####################################################################################################
  type, public, extends(shape_class) :: Bezier_class

    contains
    !generic               :: initialize => initialize_Bezier_curve, initialize_Bezier_surface
    procedure, pass(this) :: initialize_Bezier_curve
    !procedure, pass(this) :: initialize_Bezier_surface
  end type Bezier_class

  !private :: initialize_Bezier_curve      ! hide this implementation
  !private :: initialize_Bezier_surface    ! hide this implementation

  !####################################################################################################
  !>@brief This is the extended class Bezier shape for curves (one independent parameter u).
  !!@author Johannes Rieke
  !!@version 0.2
  !!@date 16.11.2018
  !####################################################################################################
  type, public, extends(Bezier_class) :: Bezier_curve
    integer               :: degree        = 0        !< degree of b-spline
    integer               :: order         = 0        !< order of b-spline order = degree +1
    integer               :: num_cpoints   = 0        !< number of control points
    real(rk), allocatable :: parameter_list(:)        !< parameters in range of 0...1
    real(rk), allocatable :: c_points(:,:)            !< 2D array of 2D/3D control points including weights in rational case
    real(rk), allocatable :: deriv_s(:)               !< optional starting point derivative
    real(rk), allocatable :: deriv_e(:)               !< optional ending   point derivative

    contains
    !>@todo add implementations
    procedure, pass(this) :: calculate_control_points   => calculate_control_points_Bezier_curve !< calculates the controls points by global interpolation
    procedure, pass(this) :: build_set_linear_equations => build_set_linear_equations_Bezier_curve
    procedure, pass(this) :: set_control_points         => set_control_points_Bezier             !< directly set the control points
    procedure, pass(this) :: calc_point_on_curve        => calc_point_on_curve_deCasteljau       !< calculates point on Bezier curve at parameter u
    !procedure, pass(this) :: calc_point_on_curve       => calc_point_on_curve_Bernstein         !< calculates point on Bezier curve at parameter u
    procedure, pass(this) :: calc_point_on_curve_Bernstein                                       !< calculates point on Bezier curve at parameter u
    procedure, pass(this) :: calc_1stderiv              => calc_1stderiv_on_curve_Bernstein      !< calculates the first derivative on Bezier curve
    !>@todo procedure :: check_integrity ! implement as hidden utility procedure
  end type Bezier_curve




  !####################################################################################################
  ! PROCEDURE DEFINITIONS
  !####################################################################################################




  contains


  !####################################################################################################
  !>@brief Gets the shape type name.
  !!@author Johannes Rieke
  !!@version 0.1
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
  !>@brief Initializes the b-spline class with basic data. Curve version.
  !!@author Johannes Rieke
  !!@version 0.6
  !!@date 17.11.2018
  !####################################################################################################
  subroutine initialize_b_spline_curve(this, degree, rational, fo_end_deriv, curve_point_list)
    use F_NURBS_aux_check   , only : check_cvr_point_list
    implicit none
    ! parameter
    class(b_spline_class), intent(  out)           :: this                   !< b-spline class
    integer              , intent(in   )           :: degree                 !< desired degree of b-spline
    logical              , intent(in   )           :: rational               !< rational or non-rational b-spline
    logical              , intent(in   ), optional :: fo_end_deriv           !< true if first order end derivatives are defined later
    real(rk)             , intent(in   )           :: curve_point_list(:,:)  !< index i -> coordinate, index j -> point

    ! locals
    integer :: add_c_points
    integer :: error_code
    ! ----------------------------------------------------------------------------------------------

    ! *** set degree and order
    this%rational = rational

    select type (this)
    !type is (b_spline_curve)
    class is (b_spline_curve)

        !> check on demand of end first order end derivatives
        this%fo_end_deriv = .false.
        add_c_points = 0
        if (present(fo_end_deriv)) then
          if (fo_end_deriv) then
            this%fo_end_deriv = .true.
            add_c_points = 2
          end if
        end if

        !> check curve_point_list on consistency
        error_code = check_cvr_point_list(degree, curve_point_list)
        if (error_code /= 0) then
          write(*,'("Hit key to abort!")')
          read(*,*)
          stop
        end if

        !> set dimension and number of control points == number of curve points
        this%dimension   = size(curve_point_list,1)
        this%num_cpoints = size(curve_point_list,2)+add_c_points ! In case of first order derivatives,
                                                                 ! two additional control points are needed.

        !> check for maximum degree: max_degree = size(curve_point_list,2) - 1
        !! For defined fo end derivatives subtract the additional points two times, because they are
        !! already added in the definition of this%num_cpoints!
        if(this%num_cpoints-1-(2*add_c_points) < degree .and. &
           this%num_cpoints-1-(2*add_c_points) > 0            ) then
          this%degree = this%num_cpoints-1-add_c_points
          this%order  = this%degree+1
          write(*,'("Warning from curve initialization: demanded degree higher than number of points - 1!",&
          &         " Degree reduced to ",i4)') this%degree
        else if(this%num_cpoints-1-(2*add_c_points) < 1) then
          write(*,'("Error from curve initialization: number of base points to low for demanded degree of ",i2,&
          &         " combined with first order end derivatives! At least ",i4," more base points needed! ABORT!")') degree, add_c_points
          read(*,*)
          stop
        else
          this%degree = degree
          this%order  = degree +1
        end if
    class default
      ! give error for unexpected/unsupported type
         stop 'initialize: unexpected type for b_spline_class object!'
    end select
    return

  end subroutine initialize_b_spline_curve

  !####################################################################################################
  !>@brief Initializes the b-spline class with basic data. Surface version.
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 20.12.2017
  !####################################################################################################
  subroutine initialize_b_spline_surface(this, degree, rational, grid_points)
    use F_NURBS_aux_check   , only : check_srf_point_list
    implicit none
    ! parameter
    class(b_spline_class), intent(  out) :: this                !< b-spline class
    integer              , intent(in   ) :: degree(2)           !< desired degree of b-spline
    logical              , intent(in   ) :: rational            !< rational or non-rational b-spline
    real(rk)             , intent(in   ) :: grid_points(:,:,:)  !< index i -> coordinate,
                                                                !! index k -> point circumferential 1...m,
                                                                !! index l -> point longitudinal    1...n

    ! locals
    integer  :: error_code
    ! ----------------------------------------------------------------------------------------------

    ! *** set degree and order
    this%rational = rational

    select type (this)
    type is (b_spline_surface)
        !> check curve_point_list on consistency
        error_code = check_srf_point_list(degree, grid_points)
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
        elseif(this%num_cpoints(2)-1 < degree(2)) then
          this%degree(2) = this%num_cpoints(2)-1
          this%order(2)  = this%num_cpoints(2)
          write(*,'("Warning from curve initialization: demanded degree higher than number of points in v-direction - 1!",&
          &         " Degree reduced to ",i4)') this%degree(2)
        else
          this%degree(1:2) = degree(1:2)
          this%order (1:2) = degree(1:2) +1
        end if
    class default
      ! give error for unexpected/unsupported type
         stop 'initialize: unexpected type for b_spline_class object!'
    end select
    return

  end subroutine initialize_b_spline_surface

  !####################################################################################################
  !>@brief Compute a point on the B-spline curve according to Piegl page 82, equation (3.1 and 4.1) @cite Piegl1997.
  !!       Validated on example Ex9.1 on page 367 from Piegl. <br>
  !!
  !!       For non-rational b-splines: <br>
  !!       \f$C(u)=\sum\limits_{i=1}^{n}{N_{i,p}(u) \boldsymbol{P_i}} \quad \text{ in the range of } 0\le u \le 1\f$ <br>
  !!       <br>
  !!       For rational b-splines: <br>
  !!       \f$C(u)=\frac{\sum\limits_{i=1}^{n}{N_{i,p}(u) w_i \boldsymbol{P_i}}}{\sum\limits_{i=1}^{n}{N_{i,p}(u) w_i}}  \quad \text{ in the range of } 0\le u \le 1\f$
  !!
  !>@author  Johannes Rieke
  !!@version 0.5
  !!@date    16.03.2021
  !####################################################################################################
  pure function evaluate_at_parameter(this, para)
    use F_NURBS_core_basis_functions, only : BasisFunctionAllFO
    implicit none
    ! parameter
    class(b_spline_curve)              , intent(in) :: this                                  !< b-spline class
    real(rk)                           , intent(in) :: para                                  !< a parameter value between 0...1
    real(rk)                                        :: evaluate_at_parameter(this%dimension) !< a point on curve in 2D or 3D
    ! locals
    integer  :: i
    integer  :: knot_index
    real(rk) :: BasFuncAll(this%order)            !< array of basis function from 1st to max position at highest order
    real(rk) :: tmp_curve_point(this%dimension+1) !< needed for rational case


    !> check para limits
    if(para < 0.0_rk .or. para > 1.0_rk) then
        evaluate_at_parameter = 0.0_rk
        return
    end if

    !> find span
    knot_index = find_knot_span_index(this, para)


    !> get non-vanishing basis functions
    BasFuncAll = BasisFunctionAllFO(this%degree, this%knot_vector, knot_index, para)


    !> Calculate point
    associate(c_points => this%c_points, dimen => this%dimension, order => this%order)
    if (this%rational) then
      ! in case of a rational b-spline
      tmp_curve_point = 0.0_rk
      do i = 1, order
        tmp_curve_point = tmp_curve_point + BasFuncAll(i) * &
                          [c_points(1:dimen,knot_index-order+i) * c_points(dimen+1,knot_index-order+i), c_points(dimen+1,knot_index-order+i)]
      end do
      evaluate_at_parameter(1:dimen) = tmp_curve_point(1:dimen)/tmp_curve_point(dimen+1)
    else
      ! in case of a non-rational b-spline
      evaluate_at_parameter = 0.0_rk
      do i = 1, order
        evaluate_at_parameter = evaluate_at_parameter + BasFuncAll(i) * c_points(1:dimen,knot_index-order+i)
      end do
    end if
    end associate

    return
  end function evaluate_at_parameter


  !####################################################################################################
  !>@brief Compute points on the B-spline curve for a 1D array of parameters.
  !!       Each point is evaluated independently, the loop is parallelized with OpenMP.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    04.05.2026
  !####################################################################################################
  function evaluate_at_parameters(this, para)
    implicit none
    ! parameter
    class(b_spline_curve), intent(in) :: this                         !< b-spline curve class
    real(rk)             , intent(in) :: para(:)                      !< array of parameter values in range 0...1
    real(rk), allocatable             :: evaluate_at_parameters(:,:)  !< points on curve, index i -> coordinate, index j -> point

    ! locals
    integer :: i

    allocate(evaluate_at_parameters(this%dimension, size(para)))

!$omp parallel do default(none) private(i) shared(this, para, evaluate_at_parameters)
    do i = 1, size(para)
      evaluate_at_parameters(:,i) = evaluate_at_parameter(this, para(i))
    end do
!$omp end parallel do

    return
  end function evaluate_at_parameters

  !####################################################################################################
  !>@brief   Calculates the smallest distance of a point to a B-spline curve and the corresponding
  !!         curve parameter.
  !!
  !!         The minimum is determined in two steps:
  !!         1. A coarse sampling over all non-zero knot spans identifies candidate intervals.
  !!         2. Each candidate interval is refined by a golden-section search of the squared distance.
  !!
  !!         The method is numerical and works for both rational and non-rational curves.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    07.05.2026
  !####################################################################################################
  subroutine find_smallest_distance_to_point(this, point, distance, para)
    implicit none
    ! parameter
    class(b_spline_curve), intent(in)  :: this          !< b-spline curve class
    real(rk)             , intent(in)  :: point(:)      !< point in physical space
    real(rk)             , intent(out) :: distance      !< minimum euclidian distance to the curve
    real(rk)             , intent(out) :: para          !< parameter value where the distance is minimum

    ! locals
    integer               :: i, j
    integer               :: num_spans
    integer               :: samples_per_span
    integer               :: num_samples
    integer               :: num_candidates
    integer               :: iter
    integer, allocatable  :: candidate_idx(:)
    real(rk)              :: tol
    real(rk)              :: golden_ratio
    real(rk)              :: best_dist_sq
    real(rk)              :: dist_sq_mid
    real(rk)              :: a, b, c, d, fc, fd
    real(rk)              :: para_left, para_right
    real(rk)              :: para_mid, para_best_local
    real(rk)              :: dist_sq_best_local
    real(rk)              :: curve_point(this%dimension)
    real(rk), allocatable :: sample_para(:)
    real(rk), allocatable :: dist_sq(:)

    if (size(point) /= this%dimension) then
      write(*,'("find_smallest_distance_to_point: point dimension does not match curve dimension! Abort!")')
      read(*,*)
      stop
    end if

    if (.not. allocated(this%knot_vector) .or. .not. allocated(this%c_points)) then
      write(*,'("find_smallest_distance_to_point: knot vector and control points must be available! Abort!")')
      read(*,*)
      stop
    end if

    num_spans = count(abs(this%knot_vector(2:this%num_knots)-this%knot_vector(1:this%num_knots-1)) > eps)
    samples_per_span = max(8, 4*this%order)
    num_samples = num_spans * samples_per_span + 1

    allocate(sample_para(num_samples))
    allocate(dist_sq(num_samples))
    allocate(candidate_idx(num_samples))

    do i = 1, num_samples
      sample_para(i) = real(i-1,rk)/real(num_samples-1,rk)
      curve_point = evaluate_at_parameter(this, sample_para(i))
      dist_sq(i) = dot_product(curve_point-point, curve_point-point)
    end do

    num_candidates = 0
    if (dist_sq(1) <= dist_sq(2)) then
      num_candidates = num_candidates + 1
      candidate_idx(num_candidates) = 1
    end if
    do i = 2, num_samples-1
      if (dist_sq(i) <= dist_sq(i-1) .and. dist_sq(i) <= dist_sq(i+1)) then
        num_candidates = num_candidates + 1
        candidate_idx(num_candidates) = i
      end if
    end do
    if (dist_sq(num_samples) <= dist_sq(num_samples-1)) then
      num_candidates = num_candidates + 1
      candidate_idx(num_candidates) = num_samples
    end if

    if (num_candidates == 0) then
      num_candidates = 1
      candidate_idx(1) = minloc(dist_sq, dim=1)
    end if

    golden_ratio = 0.5_rk * (sqrt(5.0_rk)-1.0_rk)
    tol = 1.0e-10_rk
    best_dist_sq = huge(1.0_rk)
    para = 0.0_rk

    do j = 1, num_candidates
      i = candidate_idx(j)

      if (i == 1) then
        para_left  = sample_para(1)
        para_right = sample_para(2)
      else if (i == num_samples) then
        para_left  = sample_para(num_samples-1)
        para_right = sample_para(num_samples)
      else
        para_left  = sample_para(i-1)
        para_right = sample_para(i+1)
      end if

      a = para_left
      b = para_right
      c = b - golden_ratio*(b-a)
      d = a + golden_ratio*(b-a)
      curve_point = evaluate_at_parameter(this, c)
      fc = dot_product(curve_point-point, curve_point-point)
      curve_point = evaluate_at_parameter(this, d)
      fd = dot_product(curve_point-point, curve_point-point)

      do iter = 1, 100
        if (abs(b-a) <= tol) exit

        if (fc <= fd) then
          b = d
          d = c
          fd = fc
          c = b - golden_ratio*(b-a)
          curve_point = evaluate_at_parameter(this, c)
          fc = dot_product(curve_point-point, curve_point-point)
        else
          a = c
          c = d
          fc = fd
          d = a + golden_ratio*(b-a)
          curve_point = evaluate_at_parameter(this, d)
          fd = dot_product(curve_point-point, curve_point-point)
        end if
      end do

      para_mid = 0.5_rk*(a+b)
      curve_point = evaluate_at_parameter(this, para_mid)
      dist_sq_mid = dot_product(curve_point-point, curve_point-point)

      para_best_local = c
      dist_sq_best_local = fc
      if (fd < dist_sq_best_local) then
        para_best_local = d
        dist_sq_best_local = fd
      end if
      if (dist_sq_mid < dist_sq_best_local) then
        para_best_local = para_mid
        dist_sq_best_local = dist_sq_mid
      end if

      if (dist_sq_best_local < best_dist_sq) then
        best_dist_sq = dist_sq_best_local
        para = para_best_local
      end if
    end do

    distance = sqrt(max(0.0_rk, best_dist_sq))

    deallocate(sample_para)
    deallocate(dist_sq)
    deallocate(candidate_idx)

    return
  end subroutine find_smallest_distance_to_point

  !####################################################################################################
  !>@brief Find the index i of the 1st order basis function N_{i,1} for a given parameter according to
  !!       Piegl @cite Piegl1997 algorithm A2.1 page 68.   <br>
  !!                        knot_vector(knot_index) .lt.           knot_vector(knot_index+1) <br>
  !!                   and  knot_vector(knot_index) .le. para .le. knot_vector(knot_index+1) <br>
  !!                   and  degree+1 .le. knot_index .le. max_index=nknots-(degree+1).
  !!@author Johannes Rieke
  !!@version 0.2
  !!@date 14.10.2017
  !####################################################################################################
  pure function find_knot_span_index(this, para) result(knot_index)
    implicit none
    ! parameter
    class(b_spline_curve), intent(in)   :: this        !< b-spline base class
    real(rk)             , intent(in)   :: para        !< dimensionless parameter value [0...1]
    integer                             :: knot_index  !< index corresponding to para in knot vector

    ! locals
    integer                             :: min_index, max_index
    integer                             :: low, mid, high
    ! ----------------------------------------------------------------------------------------------

    ! *** get maximum, minimum Index
    min_index =                (this%order)
    max_index = this%num_knots-(this%order)

    ! *** special cases
    !if (abs(para-this%knot_vector(min_index)) .le. eps) then
    !  knot_index = min_index
    !  return
    !else if (abs(para-this%knot_vector(max_index+1)) .le. eps) then
    if (abs(para-this%knot_vector(max_index+1)) .le. eps) then
      knot_index = max_index
      return
    end if

    ! *** normal case: binary search
    low  = min_index
    high = max_index+1
    mid  = (low+high)/2
    do while (para .lt. this%knot_vector(mid) .or. para .ge. this%knot_vector(mid+1))
      if( para .lt. this%knot_vector(mid) ) then
        high = mid
      else
        low = mid
      end if
      mid = (low+high)/2
    end do
    knot_index = mid

    return

  end function find_knot_span_index

  !####################################################################################################
  !>@brief Compute 1D knot vector according to Piegl page 365, equation (9.8) from Piegl @cite Piegl1997
  !!       and data set 1 from Haron @cite Haron2012.
  !!       Validated on example Ex9.1 on page 367 from Piegl. <br>
  !!       \f$u_0=...=u_p=0 \text{ with p = order}\f$ <br>
  !!       \f$u_{m-p}=...=u_m=1 \text{ with m = number of knots}\f$ <br>
  !!       \f$u_{j+p}=\frac{1}{p} \cdot \sum\limits_{i=j+1}^{j+p-1}{\bar{u}_i} \qquad j=1...n-p\f$ <br>
  !!
  !!       If 1st derivatives at end points are defined, the number of control points m is two higher than in the
  !!       equation (9.8) (compare Piegl page 370 equation (9.19)).<br>
  !!       \f$m=n+p+2\f$ <br> <br>
  !!       \f$u_{j+p+1}=\frac{1}{p} \cdot \sum\limits_{i=j+1}^{j+p-1}{\bar{u}_i} \qquad j=1...n-p+2\f$ <br>
  !>@author Johannes Rieke
  !!@version 0.4
  !!@date 25.01.2017
  !####################################################################################################
  subroutine create_knots_from_curve_points(this, curve_point_list, method, deriv_s, deriv_e)
    use F_NURBS_parameterize, only : parameterize_curve_points
    implicit none
    ! parameter
    class(b_spline_curve), intent(inout)           :: this                   !< b-spline class
    real(rk)             , intent(in   )           :: curve_point_list(:,:)  !< index i -> coordinate, index j -> point
    character(len=*)     , intent(in   ), optional :: method                 !< method for parameterization of curve point list
                                                                             !! 'chord_length' or 'centripetal'
    real(rk)             , intent(in   ), optional :: deriv_s(:)             !< 2D or 3D vector of start point derivative
    real(rk)             , intent(in   ), optional :: deriv_e(:)             !< 2D or 3D vector of end   point derivative

    ! locals
    integer  :: i
    integer  :: number_of_points
    integer  :: i_start, i_end, i_offset
    real(rk) :: r_degree

    !> check end derivative
    if(present(deriv_s) .and. present(deriv_e)) then
      if(this%fo_end_deriv .eqv. .false.) then
        write(*,'("create_knots_from_curve_points: 1st derivative vectors are given, but not set in initialize step! Abort!")')
        read(*,*)
        stop
      end if
      if(size(deriv_s) == size(deriv_e)) then
        if (this%dimension==size(deriv_s)) then
          this%fo_end_deriv = .true.
          allocate(this%deriv_s,source=deriv_s)
          allocate(this%deriv_e,source=deriv_e)
        else
          write(*,'("create_knots_from_curve_points: 1st derivative vectors have not the same dimension as curve points!")')
          read(*,*)
          stop
        end if
      else
        write(*,'("create_knots_from_curve_points: 1st derivative vectors have unequal length: ",i2,"/=",i2)') size(deriv_s), size(deriv_e)
        read(*,*)
        stop
      end if
    else if (present(deriv_s)) then
      write(*,'("create_knots_from_curve_points: Only start point 1st derivative set! Ignore start point 1st derivative!")')
      read(*,*)
    else if (present(deriv_e)) then
      write(*,'("create_knots_from_curve_points: Only end point 1st derivative set! Ignore end point 1st derivative!")')
      read(*,*)
    end if


    !> step one parameterize the spline points
    if(present(method)) then
      this%parameter_list = parameterize_curve_points(curve_point_list,method)
    else
      this%parameter_list = parameterize_curve_points(curve_point_list)
    end if

    number_of_points = size(this%parameter_list,dim=1)

    if(this%fo_end_deriv) then
      this%num_knots   = number_of_points + this%order + 2! order + number of points - order + order + 2
      i_start  = 0
      i_end    = number_of_points-this%order+1
      i_offset = 1
    else
      this%num_knots   = number_of_points + this%order    ! order + number of points - order + order
      i_start  = 1
      i_end    = number_of_points-this%order
      i_offset = 0
    end if

    allocate(this%knot_vector(this%num_knots))

    !> Set the values from i=1 to order of knot vector to zero.
    this%knot_vector(1                         :this%order    )=0.0_rk
    !> Set the last order values of knot vector to one.
    this%knot_vector(this%num_knots-this%degree:this%num_knots)=1.0_rk

    !> Calculate the averaged values in between.
    r_degree = real(this%degree,rk)
    do i = i_start, i_end
      this%knot_vector(i+this%order+i_offset) = sum(this%parameter_list(i+1:i+this%degree)) / r_degree ! averaging
    end do

    return
  end subroutine create_knots_from_curve_points

  !####################################################################################################
  !>@brief Compute 1D knot vector for cubic spline according to Piegl page 371, equation (9.13) from Piegl @cite Piegl1997.
  !!       <br>
  !!       \f$u_0=...=u_3=0 u_{n+3}=...=u_{p+6}=1 \text{ with p = order}\f$ <br>
  !!       \f$u_{j+3}=\bar{u}_j \text{ with } j=1,...,n-1\f$ <br>
  !!
  !>@author  Johannes Rieke
  !!@version 0.4
  !!@date    10.02.2021
  !####################################################################################################
  subroutine create_knots_from_curve_points_cubic(this, curve_point_list, method)
    use F_NURBS_parameterize, only : parameterize_curve_points, approx_crv_length
    implicit none
    ! parameter
    class(b_spline_curve), intent(inout)           :: this                   !< b-spline class
    real(rk)             , intent(in   )           :: curve_point_list(:,:)  !< index i -> coordinate, index j -> point
    character(len=*)     , intent(in   ), optional :: method                 !< method for parameterization of curve point list
                                                                             !! 'chord_length' or 'centripetal'

    ! locals
    integer  :: i, k
    integer  :: number_of_points

    !> step one parameterize the spline points
    if(present(method)) then
      this%parameter_list = parameterize_curve_points(curve_point_list,method)
    else
      this%parameter_list = parameterize_curve_points(curve_point_list)
    end if

    number_of_points = size(this%parameter_list,dim=1)

    this%num_knots = number_of_points-2 + 2 * this%order

    allocate(this%knot_vector(this%num_knots))
    this%knot_vector(1                         :this%order    ) = 0.0_rk
    this%knot_vector(this%num_knots-this%degree:this%num_knots) = 1.0_rk

    !> Set the knot onto the parameter values in between.
    k = 2
    do i = this%order + 1, this%num_knots - this%order
      this%knot_vector(i) = this%parameter_list(k)
      k = k + 1
    end do

    return
  end subroutine create_knots_from_curve_points_cubic

  !####################################################################################################
  !>@brief Set up the system of linear equations according to Piegl @cite Piegl1997 page 368/369 A9.1. <br>
  !!       For the case of first order end derivatives present at end nodes, the parameters have to be
  !!       shifted in regard to the index of the matrix, because 2 additional lines/rows are present.
  !!       Line 2 and number_of_lines-1 are added for end derivatives.<br>
  !!       \f$\left(-P_0+P_1\right)=\frac{u_{p+1}}{p}D_0\f$ where p is the degree<br>
  !!       \f$\left(-P_{n+1}+P_{n+2}\right)=\frac{1-u_{m-p-1}}{p}D_n\f$ where \f$m=n+p+2\f$
  !!
  !!@author Johannes Rieke
  !!@version 0.3
  !!@date 10.08.2018
  !####################################################################################################
  subroutine build_set_linear_equations(this,matrix)
    use F_NURBS_core_basis_functions, only : BasisFunctionAllFO
    implicit none
    ! parameter
    class(b_spline_curve)                , intent(in   ) :: this            !< b-spline base class
    real(rk), dimension(:,:), allocatable, intent(  out) :: matrix          !< coefficient matrix containing
                                                                            !! the basis functions at parameters

    ! locals
    integer :: i
    integer :: dim_matrix
    integer :: knot_index
    integer :: i_start, i_end, k_start, k_end, i_offset

    ! allocate coefficient matrix
    dim_matrix = this%num_cpoints
    allocate(matrix(dim_matrix,dim_matrix))

    ! initialize coefficient matrix
    matrix = 0.0_rk

    ! for case of derivatives present
    if (this%fo_end_deriv) then
      k_start  = 3
      k_end    = dim_matrix - 2
      i_offset = -1
      matrix(1           ,1           ) =  1.0_rk
      matrix(2           ,1           ) = -1.0_rk
      matrix(2           ,2           ) =  1.0_rk
      matrix(dim_matrix-1,dim_matrix-1) = -1.0_rk
      matrix(dim_matrix-1,dim_matrix  ) =  1.0_rk
      matrix(dim_matrix  ,dim_matrix  ) =  1.0_rk
    else
      k_start  = 1
      k_end    = dim_matrix
      i_offset = 0
    end if

    ! calculate basis functions for parameter values 1 to dim_matrix
    do i = k_start, k_end
      ! get span
      knot_index = this%find_knot_span_index(this%parameter_list(i+i_offset))
      ! compute basis functions of order = order in row i of coefficient matrix
      i_start = knot_index-this%degree
      i_end   = knot_index

      ! method a: fast
      matrix(i,i_start:i_end) = BasisFunctionAllFO(this%degree,this%knot_vector,knot_index,this%parameter_list(i+i_offset))

!      ! method b: better to understand
!      do j = i_start, i_end
!        matrix(i,j) = BasisFunctionOne(j, this%parameter_list(i), this%order)
!      end do

    end do

    return
  end subroutine build_set_linear_equations



  !####################################################################################################
  !>@brief   Solve the system of linear equations and save the control points. For the case where
  !!         first order end derivatives are defined, two additional equations have to be set up. The two
  !!         more elements for the right hand side are defined by Equation 9.11 and 9.12 from Piegl1997 page
  !!         371. The factor alpha and beta are based on the knot vector.<br>
  !!         \f$\alpha=\frac{u_{p+1}}{p}\f$ where p is the order<br>
  !!         \f$\beta=\frac{1-u_{m-p-1}}{p}\f$ where \f$m=n+p+2\f$
  !!
  !!
  !!@author  Johannes Rieke
  !!@version 0.7
  !!@date    17.11.2018
  !####################################################################################################
  subroutine calculate_control_points(this, grid_points)
    use F_NURBS_aux_solve, only : solve_linear_equation
    implicit none
    ! parameter
    class(b_spline_curve)   , intent(inout) :: this          !< b-spline base class
    real(rk), dimension(:,:), intent(in   ) :: grid_points   !< index i -> coordinate, index j -> point

    ! locals
    integer                                :: i
    integer                                :: length_knot_vector
    real(rk)                               :: alpha, beta
    real(rk) , dimension(:,:), allocatable :: rhs
    real(rk) , dimension(:,:), allocatable :: matrix
#ifdef __debug
    real(rk) , dimension(:,:), allocatable :: matrix_temp
#endif

    !------------------------------------------------------------------
    length_knot_vector = size(this%knot_vector,dim=1)

    ! allocate control point array
    allocate(this%c_points(this%dimension ,this%num_cpoints))

    !
    !> build the system of linear equations, get data for each parameter
    call this%build_set_linear_equations(matrix)

    !
    !> solve the set of linear equations with e.g. Gauss
    associate (i_dim => this%dimension)
    allocate(rhs(this%num_cpoints,i_dim))

    if (this%fo_end_deriv) then
      alpha =         this%knot_vector(this%order+1)                  /real(this%degree,rk)
      beta  = (1.0_rk-this%knot_vector(length_knot_vector-this%order))/real(this%degree,rk)
      rhs(1                 ,1:i_dim) = grid_points(1:i_dim,1)
      rhs(2                 ,1:i_dim) = alpha * this%deriv_s
      rhs(this%num_cpoints-1,1:i_dim) = beta  * this%deriv_e
      rhs(this%num_cpoints  ,1:i_dim) = grid_points(1:i_dim,size(grid_points,dim=2))
      do i = 2, size(grid_points,dim=2)-1
        rhs(i+1,1:i_dim) = grid_points(1:i_dim,i)
      end do
    else
      do i = 1, size(grid_points,dim=2)
        rhs(i,1:i_dim) = grid_points(1:i_dim,i)
      end do
    end if

#ifdef __debug
    allocate(matrix_temp,source=matrix)
    call solve_linear_equation(matrix_temp,b2=rhs)
#else
    call solve_linear_equation(matrix,b2=rhs)
#endif

    do i = 1, this%num_cpoints
      this%c_points(1:i_dim,i) = rhs(i,1:i_dim)
    end do

    end associate

!!!!!!! TEST output
!!      Solver works fine. Proven with Octave.
!    block
!        integer :: uio, i, j
!
!        ! output file
!        open(newunit=uio,file='matrix.dat')
!        j = size(matrix,dim=2)
!        do i = 1, size(matrix,dim=1)
!            write(uio,'(*(ES16.8))'              ,advance='no' ) matrix(i,1:j)
!            write(uio,'("|",3ES16.8,"|",3ES16.8)',advance='yes')grid_points(1:3,i),this%c_points(1:3,i)
!        end do
!        close(uio)
!
!        ! output screen
!!        do i = 1, size(matrix,dim=1)
!!          write(*,'(*(F12.6))') matrix(i,1:size(matrix,2))
!!        end do
!    end block
!!!!!!! END TEST output

    ! clean up
    deallocate(rhs)
    deallocate(matrix)
#ifdef __debug
    deallocate(matrix_temp)
#endif
    return
  end subroutine calculate_control_points



  !####################################################################################################
  !>@brief   Solve the system of linear equations and save the control points. For the case where
  !!         first order end derivatives are defined, two additional equations have to be set up. The two
  !!         more elements for the right hand side are defined by Equation 9.11 and 9.12 from Piegl1997 page
  !!         371. The factor alpha and beta are based on the knot vector.<br>
  !!         \f$\alpha=\frac{u_{p+1}}{p}\f$ where p is the order<br>
  !!         \f$\beta=\frac{1-u_{m-p-1}}{p}\f$ where \f$m=n+p+2\f$
  !!
  !!
  !!@author  Johannes Rieke
  !!@version 0.7
  !!@date    28.03.2021
  !####################################################################################################
  subroutine calculate_control_points_cubic(this, grid_points, alpha_1, alpha_2, tangent_1, tangent_2)
    use F_NURBS_aux_solve, only : solve_linear_equation
    use F_NURBS_parameterize, only : approx_crv_length
    use F_NURBS_core_basis_functions, only : BasisFunctionAllFO
    implicit none
    ! parameter
    class(b_spline_curve), intent(inout) :: this                      !< b-spline base class
    real(rk)             , intent(in   ) :: grid_points(:,:)          !< index i -> coordinate, index j -> point
    real(rk), optional   , intent(in)    :: alpha_1                   !< magnitude of starting point natural derivative
    real(rk), optional   , intent(in)    :: alpha_2                   !< magnitude of ending   point natural derivative
    real(rk), optional   , intent(in)    :: tangent_1(this%dimension) !< tangent of starting point derivative
    real(rk), optional   , intent(in)    :: tangent_2(this%dimension) !< tangent of ending   point derivative

    ! locals
    integer               :: i, k
    integer               :: num_points
    integer               :: length_knot_vector
    real(rk)              :: start_magnitude, end_magnitude
    real(rk)              :: alpha, beta
    real(rk)              :: T_start(this%dimension), T_end(this%dimension)
    real(rk)              :: D_start(this%dimension), D_end(this%dimension)
    real(rk), allocatable :: R(:,:)
    real(rk), allocatable :: dd(:)
    real(rk)              :: basisfunc(4)
    real(rk)              :: den

    !------------------------------------------------------------------

    num_points = size(grid_points,dim=2)

    ! allocate control point array
    length_knot_vector = size(this%knot_vector,dim=1)
    allocate(this%c_points(this%dimension ,this%num_cpoints))


    ! consider end point derivatives
    if (present(alpha_1)) then
      start_magnitude = alpha_1
    else
      start_magnitude = approx_crv_length(grid_points)
    end if

    if (present(alpha_2)) then
      end_magnitude = alpha_2
    else
      end_magnitude = approx_crv_length(grid_points)
    end if

    ! calculate the natural start and end derivative as weighted with magnitude,
    ! if not given as an optional argument
    associate(e_dim => this%dimension)
    if (present(tangent_1)) then
      D_start = tangent_1
    else
      T_start = grid_points(1:e_dim,2)-grid_points(1:e_dim,1)
      T_start = T_start/norm2(T_start)
      D_start = start_magnitude * T_start
    end if
    if (present(tangent_1)) then
      D_end = tangent_2
    else
      T_end = grid_points(1:e_dim,num_points) - grid_points(1:e_dim,num_points-1)
      T_end = T_end/norm2(T_end)
      D_end = end_magnitude * T_end
    end if

    ! calculate the first two and the last two control points (9.14 + 9.15, page 371)
    this%c_points(1:e_dim,                 1) = grid_points(1:e_dim,1)
    this%c_points(1:e_dim,                 2) = this%knot_vector(5)/3.0_rk * D_start + this%c_points(1:e_dim,1)
    this%c_points(1:e_dim,this%num_cpoints  ) = grid_points(1:e_dim,num_points)
    this%c_points(1:e_dim,this%num_cpoints-1) = this%c_points(1:e_dim,this%num_cpoints) - (1.0_rk -this%knot_vector(this%num_cpoints))/3.0_rk * D_end

    !
    !> build and solve the system of linear equations,
    !! use the TriDiagonal algorithm A9.2 of Piegl1997 page 373
    allocate(R(e_dim,num_points))
    allocate(dd(this%num_cpoints))
    do i = 4, num_points
      R(1:e_dim,i) = grid_points(1:e_dim,i-1)
    end do
    !get_basis_function order 4, at index 5, knot(5), this%knot_vector(5) == this%parameter_list(2) for cubic
    basisfunc = BasisFunctionAllFO(this%degree,this%knot_vector,5,this%knot_vector(5))
    den = basisfunc(2)
    this%c_points(1:e_dim,3) = (grid_points(1:e_dim,2)-basisfunc(1)*this%c_points(1:e_dim,2))/den

    do i = 4, num_points-1
      dd(i) = basisfunc(3)/den
      basisfunc = BasisFunctionAllFO(this%degree,this%knot_vector,i+2,this%knot_vector(i+2))
      den = basisfunc(2) - basisfunc(1) * dd(i)
      this%c_points(1:e_dim,i) = (R(1:e_dim,i) - basisfunc(1) * this%c_points(1:e_dim,i-1))/den
    end do

    dd(num_points) = basisfunc(3)/den
    basisfunc = BasisFunctionAllFO(this%degree,this%knot_vector,this%num_cpoints,this%knot_vector(this%num_cpoints))
    den = basisfunc(2) - basisfunc(1) * dd(num_points)
    this%c_points(1:e_dim,num_points) = (grid_points(1:e_dim,num_points-1)-basisfunc(3)*this%c_points(1:e_dim,num_points+1) - &
                                         basisfunc(1) * this%c_points(1:e_dim,num_points-1)                                     )/den

    do i = num_points-1, 3, -1
      this%c_points(1:e_dim,i) = this%c_points(1:e_dim,i) - dd(i+1) * this%c_points(1:e_dim,i+1)
    end do

    ! clean up
    deallocate(R)
    deallocate(dd)
    end associate
    return
  end subroutine calculate_control_points_cubic

  !####################################################################################################
  !>@brief   Returns the Greville abscissae
  !!
  !!
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    21.02.2021
  !####################################################################################################
  pure function get_greville(this)
    implicit none
    ! parameter
    class(b_spline_curve), intent(in) :: this !< b-spline base class
    real(rk)                          :: get_greville(this%num_cpoints)

    integer :: i

    do i = 1, this%num_cpoints
       get_greville(i) = sum(this%knot_vector(i+1:i+this%degree))
    end do
    get_greville = get_greville/real(this%degree,rk)

    return
  end function get_greville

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
  !>@brief   Calculates the arc length of a curve
  !!
  !!         The curve arc length s is approximated by numerical integration (Gauss-Legendre quadrature) from
  !!         the euclidian distance in geometrical space [Patrialakis2001]. <br>
  !!         \f$s(t) = \int_{t_0}^{t_1} ds = \int_{t_0}^{t_1}\sqrt{\dot{x}(t)^2 + \dot{y}(t)^2 + \dot{z}(t)^2} dt\f$ <br>
  !!
  !!         The discrete equation for order n with Legendre polynimial roots \f$x_i\f$ and weights \f$w_i\f$ is: <br>
  !!         \f$s(t) = \sum_{i=1}^{n}{w_i f(x_i)} = \boldsymbol{w} \cdot \sum_{i=1}^{n}{f(x_i)}
  !!                 = \boldsymbol{w} \cdot \sum_{i=1}^{n}{\sqrt{\dot{x}(x_i)^2 + \dot{y}(x_i)^2 + \dot{z}(x_i)^2}}\f$
  !!
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    08.03.2021
  !####################################################################################################
  impure function arclength(this, t_0_in, t_1_in)
    use F_NURBS_aux_math, only : gaussquad
    implicit none
    ! parameter
    class(b_spline_curve), intent(in)           :: this      !< b-spline base class
    real(rk)             , intent(in), optional :: t_0_in    !< starting parameter value
    real(rk)             , intent(in), optional :: t_1_in    !< ending parameter value
    real(rk)                                    :: arclength !< the arc length in control point units

    ! locals
    integer :: i
    integer :: num_unique_knots
    real(rk)              :: t_0, t_1
    real(rk), allocatable :: unique_knots(:)
    real(rk), allocatable :: t_para(:)
    real(rk), allocatable :: w_para(:)
    real(rk), allocatable :: dx(:,:)
    real(rk), allocatable :: roots_and_weights(:,:)

    ! get start and end
    t_0 = 0.0_rk
    t_1 = 1.0_rk

    ! get roots and weights for number of integration points == order
    roots_and_weights = gaussquad(this%order)

    ! unique knots
    !<@todo handle special case with internal knot multiplicitiy
    num_unique_knots = this%num_knots - (this%order-1) * 2
    allocate(unique_knots(num_unique_knots))
    unique_knots = this%knot_vector(this%order:this%order+num_unique_knots-1)

    ! calculate the parameters from the roots by changing interval from [-1,1] to [0,1]
    allocate(t_para(num_unique_knots-1))
    allocate(w_para(num_unique_knots-1))
    do i = 1, num_unique_knots-1
      t_para(i) = (roots_and_weights(1,i)+1.0_rk)/2.0_rk * (unique_knots(i+1)-unique_knots(i)) + unique_knots(i)
      w_para(i) = (roots_and_weights(2,i)       )/2.0_rk * (unique_knots(i+1)-unique_knots(i))
    end do

    ! get all first derivatives at the integration points t_para
    !>@todo add first derivative calculation for b-spline curves
    allocate(dx(this%dimension,num_unique_knots-1))
    ! dx = this%derivative(t_para)
    do i = 1, num_unique_knots-1
      dx(1:3,i) = [1._rk,0._rk,0._rk] ! dummy for testing
    end do

    ! calculate finally the arc length
    arclength = dot_product(norm2(dx,dim=1),w_para)

    ! cleanup
    deallocate(unique_knots)
    deallocate(t_para)
    deallocate(w_para)
    deallocate(dx)
    deallocate(roots_and_weights)

    return
  end function arclength

  !####################################################################################################
  !>@brief   Split a B-spline curve into two exact sections at a parameter.
  !!         The returned curve sections are re-parameterized to the interval [0,1].
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    07.05.2026
  !####################################################################################################
  subroutine split_b_spline_curve(this, para, curve_left, curve_right)
    implicit none
    ! parameter
    class(b_spline_curve), intent(in)  :: this         !< b-spline curve class
    real(rk)             , intent(in)  :: para         !< split parameter in the open interval (0,1)
    type(b_spline_curve) , intent(out) :: curve_left   !< left  curve section on [0,1]
    type(b_spline_curve) , intent(out) :: curve_right  !< right curve section on [0,1]

    ! locals
    type(b_spline_curve) :: refined_curve
    integer              :: multiplicity
    integer              :: insertions
    integer              :: left_num_cpoints
    integer              :: right_num_cpoints
    integer              :: left_num_knots
    integer              :: right_num_knots
    integer              :: cpoint_rows

    if (para <= eps .or. para >= 1.0_rk-eps) then
      write(*,'("split_b_spline_curve: split parameter must be in the open interval (0,1): para = ",ES16.8)') para
      read(*,*)
      stop
    end if

    if (.not. allocated(this%knot_vector) .or. .not. allocated(this%c_points)) then
      write(*,'("split_b_spline_curve: knot vector and control points must be available before splitting! Abort!")')
      read(*,*)
      stop
    end if

    multiplicity = count(abs(this%knot_vector-para) <= eps)
    insertions   = this%degree - multiplicity

    call insert_knot_b_spline_curve(this, para, insertions, refined_curve)

    left_num_cpoints  = this%find_knot_span_index(para) - multiplicity
    right_num_cpoints = refined_curve%num_cpoints - left_num_cpoints + 1
    left_num_knots    = left_num_cpoints  + this%order
    right_num_knots   = right_num_cpoints + this%order
    cpoint_rows       = size(refined_curve%c_points,dim=1)

    curve_left%shape_type   = 1
    curve_left%rational     = this%rational
    curve_left%fo_end_deriv = .false.
    curve_left%dimension    = this%dimension
    curve_left%degree       = this%degree
    curve_left%order        = this%order
    curve_left%num_cpoints  = left_num_cpoints
    curve_left%num_knots    = left_num_knots
    allocate(curve_left%parameter_list(left_num_cpoints))
    allocate(curve_left%knot_vector(left_num_knots))
    allocate(curve_left%c_points(cpoint_rows,left_num_cpoints))
    curve_left%c_points = refined_curve%c_points(:,1:left_num_cpoints)
    curve_left%knot_vector(1:left_num_cpoints) = refined_curve%knot_vector(1:left_num_cpoints)
    curve_left%knot_vector(left_num_cpoints+1:left_num_knots) = para
    curve_left%knot_vector = curve_left%knot_vector/para
    curve_left%parameter_list = curve_left%get_greville()

    curve_right%shape_type   = 1
    curve_right%rational     = this%rational
    curve_right%fo_end_deriv = .false.
    curve_right%dimension    = this%dimension
    curve_right%degree       = this%degree
    curve_right%order        = this%order
    curve_right%num_cpoints  = right_num_cpoints
    curve_right%num_knots    = right_num_knots
    allocate(curve_right%parameter_list(right_num_cpoints))
    allocate(curve_right%knot_vector(right_num_knots))
    allocate(curve_right%c_points(cpoint_rows,right_num_cpoints))
    curve_right%c_points = refined_curve%c_points(:,left_num_cpoints:refined_curve%num_cpoints)
    curve_right%knot_vector(1:this%order) = para
    curve_right%knot_vector(this%order+1:right_num_knots) = &
      refined_curve%knot_vector(refined_curve%num_knots-right_num_cpoints+1:refined_curve%num_knots)
    curve_right%knot_vector = (curve_right%knot_vector-para)/(1.0_rk-para)
    curve_right%parameter_list = curve_right%get_greville()

    return
  end subroutine split_b_spline_curve

  !####################################################################################################
  !>@brief   Insert a knot r times into a B-spline curve according to Piegl1997 algorithm A5.1.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    07.05.2026
  !####################################################################################################
  subroutine insert_knot_b_spline_curve(this, para, r, refined_curve)
    implicit none
    ! parameter
    class(b_spline_curve), intent(in)  :: this           !< b-spline curve class
    real(rk)             , intent(in)  :: para           !< knot value to insert
    integer              , intent(in)  :: r              !< number of insertions
    type(b_spline_curve) , intent(out) :: refined_curve  !< refined curve

    ! locals
    integer               :: p
    integer               :: n
    integer               :: m
    integer               :: k
    integer               :: s
    integer               :: j, i, l
    integer               :: cpoint_rows
    real(rk)              :: alpha
    real(rk), allocatable :: knot_vector(:)
    real(rk), allocatable :: knot_vector_refined(:)
    real(rk), allocatable :: c_points(:,:)
    real(rk), allocatable :: c_points_refined(:,:)
    real(rk), allocatable :: work_points(:,:)

    p           = this%degree
    n           = this%num_cpoints-1
    m           = this%num_knots-1
    k           = this%find_knot_span_index(para)-1
    s           = count(abs(this%knot_vector-para) <= eps)
    cpoint_rows = size(this%c_points,dim=1)

    refined_curve%shape_type   = 1
    refined_curve%rational     = this%rational
    refined_curve%fo_end_deriv = .false.
    refined_curve%dimension    = this%dimension
    refined_curve%degree       = this%degree
    refined_curve%order        = this%order
    refined_curve%num_cpoints  = this%num_cpoints + r
    refined_curve%num_knots    = this%num_knots + r

    allocate(refined_curve%knot_vector(refined_curve%num_knots))
    allocate(refined_curve%c_points(cpoint_rows,refined_curve%num_cpoints))

    if (r <= 0) then
      refined_curve%knot_vector = this%knot_vector
      refined_curve%c_points    = this%c_points
      return
    end if

    allocate(knot_vector(0:m))
    allocate(knot_vector_refined(0:m+r))
    allocate(c_points(cpoint_rows,0:n))
    allocate(c_points_refined(cpoint_rows,0:n+r))
    allocate(work_points(cpoint_rows,0:p-s))

    knot_vector = this%knot_vector
    c_points    = this%c_points

    knot_vector_refined(0:k) = knot_vector(0:k)
    knot_vector_refined(k+1:k+r) = para
    knot_vector_refined(k+r+1:m+r) = knot_vector(k+1:m)

    c_points_refined(:,0:k-p) = c_points(:,0:k-p)
    c_points_refined(:,k-s+r:n+r) = c_points(:,k-s:n)
    work_points(:,0:p-s) = c_points(:,k-p:k-s)

    do j = 1, r
      l = k-p+j
      do i = 0, p-j-s
        alpha = (para-knot_vector(l+i))/(knot_vector(i+k+1)-knot_vector(l+i))
        work_points(:,i) = alpha*work_points(:,i+1) + (1.0_rk-alpha)*work_points(:,i)
      end do
      c_points_refined(:,l)         = work_points(:,0)
      c_points_refined(:,k+r-j-s)   = work_points(:,p-j-s)
    end do

    do i = l+1, k-s-1
      c_points_refined(:,i) = work_points(:,i-l)
    end do

    refined_curve%knot_vector = knot_vector_refined
    refined_curve%c_points    = c_points_refined

    deallocate(knot_vector)
    deallocate(knot_vector_refined)
    deallocate(c_points)
    deallocate(c_points_refined)
    deallocate(work_points)

    return
  end subroutine insert_knot_b_spline_curve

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
    use F_NURBS_parameterize, only : parameterize_curve_points
    implicit none
    ! parameter
    class(b_spline_surface), intent(inout)           :: this                    !< b-spline class extended for surface
    real(rk)               , intent(in   )           :: grid_points(:,:,:)  !< index i -> coordinate,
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
!    write(*,*) 'parameter u: ',parameter_u(1)%para
!    write(*,*) 'parameter v: ',parameter_v(1)%para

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
!      this%parameter_list%u(i) = sum(parameter_u(1:n)%para(i))/real(n,rk)
    end do
!$omp end parallel do
!$omp parallel do default(none) private(i,j) shared(m,n,parameter_v,this)
    do i = 1, n
      this%parameter_list%v(i) = 0.0_rk
      do j = 1, m
        this%parameter_list%v(i) = this%parameter_list%v(i) + parameter_v(j)%para(i)
      end do
      this%parameter_list%v(i) = this%parameter_list%v(i)/real(m,rk)
!      this%parameter_list%v(i) = sum(parameter_u(1:m)%para(i))/real(m,rk)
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

!    write(*,*) 'order u, v: ', this%order
!    write(*,*) 'number of points u, v: ', number_of_points
!    write(*,*) 'knot u: ', this%knot_vector%u
!    write(*,*) 'knot v: ', this%knot_vector%v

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
    use F_NURBS_aux_solve, only : solve_linear_equation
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
    call solve_linear_equation(matrix_u,b2=rhs_u)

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
    call solve_linear_equation(matrix_v,b2=rhs_v)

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
    deallocate(curve_u%parameter_list)
    deallocate(curve_u%knot_vector)
    deallocate(curve_v%parameter_list)
    deallocate(curve_v%knot_vector)

    return
  end subroutine calculate_control_points_surface

  !####################################################################################################
  !>@brief Compute a point on the B-spline surface for given parameters u and v.
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 04.05.2026
  !####################################################################################################
  function evaluate_surface_at_parameter(this, para_u, para_v)
    use F_NURBS_core_basis_functions, only : BasisFunctionAllFO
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

    knot_index_u = find_knot_span_index_surface(this%degree(1), this%knot_vector%u, para_u)
    knot_index_v = find_knot_span_index_surface(this%degree(2), this%knot_vector%v, para_v)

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
  !>@brief Find the knot span index for a parameter in a 1D knot vector.
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 04.05.2026
  !####################################################################################################
  pure function find_knot_span_index_surface(degree, knot_vector, para) result(knot_index)
    implicit none
    ! parameter
    integer , intent(in) :: degree
    real(rk), intent(in) :: knot_vector(:)
    real(rk), intent(in) :: para
    integer              :: knot_index

    ! locals
    integer :: min_index, max_index
    integer :: low, mid, high

    min_index = degree + 1
    max_index = size(knot_vector,dim=1) - (degree + 1)

    if (para == knot_vector(max_index+1)) then
      knot_index = max_index
      return
    end if

    low = min_index
    high = max_index + 1
    mid = (low + high) / 2

    do while (para .lt. knot_vector(mid) .or. para .ge. knot_vector(mid+1))
      if (para .lt. knot_vector(mid)) then
        high = mid
      else
        low = mid
      end if
      mid = (low + high) / 2
    end do
    knot_index = mid

    return
  end function find_knot_span_index_surface

  !####################################################################################################
  !>@brief   Extract an isoparametric B-spline curve from a B-spline surface.
  !!         For direction='u' a curve at constant u is returned, varying in v-direction.
  !!         For direction='v' a curve at constant v is returned, varying in u-direction.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    04.05.2026
  !####################################################################################################
  function extract_curve_from_surface(this, para, direction) result(curve)
    use F_NURBS_core_basis_functions, only : BasisFunctionAllFO
    implicit none

    class(b_spline_surface), intent(in) :: this
    real(rk)               , intent(in) :: para
    character(len=*)       , intent(in) :: direction
    type(b_spline_curve)                :: curve

    type(b_spline_curve)                :: tmp_curve
    integer                             :: i, j
    integer                             :: knot_index
    integer                             :: cp_start
    integer                             :: cpoint_rows
    character                           :: dir
    real(rk), allocatable               :: basis_func(:)

    if (para < 0.0_rk .or. para > 1.0_rk) stop
    if (.not. allocated(this%c_points)) stop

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

      knot_index = find_knot_span_index(tmp_curve, para)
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

      knot_index = find_knot_span_index(tmp_curve, para)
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
  !>@brief   Insert a knot r times into a B-spline surface in u- or v-direction.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    07.05.2026
  !####################################################################################################
  subroutine insert_knot_b_spline_surface(this, para, direction, r, refined_surface)
    implicit none
    ! parameter
    class(b_spline_surface), intent(in)  :: this            !< b-spline surface class
    real(rk)               , intent(in)  :: para            !< knot value to insert
    character(len=*)       , intent(in)  :: direction       !< split direction: 'u' or 'v'
    integer                , intent(in)  :: r               !< number of insertions
    type(b_spline_surface) , intent(out) :: refined_surface !< refined surface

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

        call insert_knot_b_spline_curve(curve_in, para, r, curve_out)

        if (j == 1) refined_surface%knot_vector%u = curve_out%knot_vector
        refined_surface%c_points(:,:,j) = curve_out%c_points

        if (allocated(curve_in%knot_vector)) deallocate(curve_in%knot_vector)
        if (allocated(curve_in%c_points   )) deallocate(curve_in%c_points)
        if (allocated(curve_out%knot_vector)) deallocate(curve_out%knot_vector)
        if (allocated(curve_out%c_points   )) deallocate(curve_out%c_points)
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

        call insert_knot_b_spline_curve(curve_in, para, r, curve_out)

        if (i == 1) refined_surface%knot_vector%v = curve_out%knot_vector
        refined_surface%c_points(:,i,:) = curve_out%c_points

        if (allocated(curve_in%knot_vector)) deallocate(curve_in%knot_vector)
        if (allocated(curve_in%c_points   )) deallocate(curve_in%c_points)
        if (allocated(curve_out%knot_vector)) deallocate(curve_out%knot_vector)
        if (allocated(curve_out%c_points   )) deallocate(curve_out%c_points)
      end do

    else
      write(*,'("insert_knot_b_spline_surface: direction must be ''u'' or ''v''! Abort!")')
      read(*,*)
      stop
    end if

    return
  end subroutine insert_knot_b_spline_surface

  !####################################################################################################
  !>@brief   Split a B-spline surface into two exact patches at a parameter in u- or v-direction.
  !!         The returned surface patches are re-parameterized to the interval [0,1] in the split direction.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    07.05.2026
  !####################################################################################################
  subroutine split_b_spline_surface(this, para, direction, surface_left, surface_right)
    implicit none
    ! parameter
    class(b_spline_surface), intent(in)  :: this           !< b-spline surface class
    real(rk)               , intent(in)  :: para           !< split parameter in the open interval (0,1)
    character(len=*)       , intent(in)  :: direction      !< split direction: 'u' or 'v'
    type(b_spline_surface) , intent(out) :: surface_left   !< first surface patch on [0,1]
    type(b_spline_surface) , intent(out) :: surface_right  !< second surface patch on [0,1]

    ! locals
    type(b_spline_surface) :: refined_surface
    integer                :: multiplicity
    integer                :: insertions
    integer                :: left_num_cpoints
    integer                :: right_num_cpoints
    integer                :: left_num_knots
    integer                :: right_num_knots
    integer                :: cpoint_rows
    character              :: dir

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
    cpoint_rows = size(this%c_points,dim=1)

    surface_left%shape_type   = 2
    surface_left%rational     = this%rational
    surface_left%fo_end_deriv = .false.
    surface_left%dimension    = this%dimension
    surface_left%degree       = this%degree
    surface_left%order        = this%order

    surface_right%shape_type   = 2
    surface_right%rational     = this%rational
    surface_right%fo_end_deriv = .false.
    surface_right%dimension    = this%dimension
    surface_right%degree       = this%degree
    surface_right%order        = this%order

    if (dir == 'u' .or. dir == 'U') then
      multiplicity = count(abs(this%knot_vector%u-para) <= eps)
      insertions   = this%degree(1) - multiplicity
      call insert_knot_b_spline_surface(this, para, direction, insertions, refined_surface)

      left_num_cpoints  = find_knot_span_index_surface(this%degree(1), this%knot_vector%u, para) - multiplicity
      right_num_cpoints = refined_surface%num_cpoints(1) - left_num_cpoints + 1
      left_num_knots    = left_num_cpoints  + this%order(1)
      right_num_knots   = right_num_cpoints + this%order(1)

      surface_left%num_cpoints  = [left_num_cpoints, this%num_cpoints(2)]
      surface_left%num_knots    = [left_num_knots, this%num_knots(2)]
      allocate(surface_left%parameter_list%u(left_num_cpoints))
      allocate(surface_left%parameter_list%v(this%num_cpoints(2)))
      allocate(surface_left%knot_vector%u(left_num_knots))
      allocate(surface_left%knot_vector%v(this%num_knots(2)))
      allocate(surface_left%c_points(cpoint_rows, left_num_cpoints, this%num_cpoints(2)))
      surface_left%c_points = refined_surface%c_points(:,1:left_num_cpoints,:)
      surface_left%knot_vector%u(1:left_num_cpoints) = refined_surface%knot_vector%u(1:left_num_cpoints)
      surface_left%knot_vector%u(left_num_cpoints+1:left_num_knots) = para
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
      allocate(surface_right%parameter_list%u(right_num_cpoints))
      allocate(surface_right%parameter_list%v(this%num_cpoints(2)))
      allocate(surface_right%knot_vector%u(right_num_knots))
      allocate(surface_right%knot_vector%v(this%num_knots(2)))
      allocate(surface_right%c_points(cpoint_rows, right_num_cpoints, this%num_cpoints(2)))
      surface_right%c_points = refined_surface%c_points(:,left_num_cpoints:refined_surface%num_cpoints(1),:)
      surface_right%knot_vector%u(1:this%order(1)) = para
      surface_right%knot_vector%u(this%order(1)+1:right_num_knots) = &
        refined_surface%knot_vector%u(refined_surface%num_knots(1)-right_num_cpoints+1:refined_surface%num_knots(1))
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
      call insert_knot_b_spline_surface(this, para, direction, insertions, refined_surface)

      left_num_cpoints  = find_knot_span_index_surface(this%degree(2), this%knot_vector%v, para) - multiplicity
      right_num_cpoints = refined_surface%num_cpoints(2) - left_num_cpoints + 1
      left_num_knots    = left_num_cpoints  + this%order(2)
      right_num_knots   = right_num_cpoints + this%order(2)

      surface_left%num_cpoints  = [this%num_cpoints(1), left_num_cpoints]
      surface_left%num_knots    = [this%num_knots(1), left_num_knots]
      allocate(surface_left%parameter_list%u(this%num_cpoints(1)))
      allocate(surface_left%parameter_list%v(left_num_cpoints))
      allocate(surface_left%knot_vector%u(this%num_knots(1)))
      allocate(surface_left%knot_vector%v(left_num_knots))
      allocate(surface_left%c_points(cpoint_rows, this%num_cpoints(1), left_num_cpoints))
      surface_left%c_points = refined_surface%c_points(:,:,1:left_num_cpoints)
      surface_left%knot_vector%u = this%knot_vector%u
      surface_left%knot_vector%v(1:left_num_cpoints) = refined_surface%knot_vector%v(1:left_num_cpoints)
      surface_left%knot_vector%v(left_num_cpoints+1:left_num_knots) = para
      surface_left%knot_vector%v = surface_left%knot_vector%v/para
      if (allocated(this%parameter_list%u)) then
        surface_left%parameter_list%u = this%parameter_list%u
      else
        surface_left%parameter_list%u = get_greville_from_knot_vector(this%degree(1), this%num_cpoints(1), this%knot_vector%u)
      end if
      surface_left%parameter_list%v = get_greville_from_knot_vector(this%degree(2), left_num_cpoints, surface_left%knot_vector%v)

      surface_right%num_cpoints = [this%num_cpoints(1), right_num_cpoints]
      surface_right%num_knots   = [this%num_knots(1), right_num_knots]
      allocate(surface_right%parameter_list%u(this%num_cpoints(1)))
      allocate(surface_right%parameter_list%v(right_num_cpoints))
      allocate(surface_right%knot_vector%u(this%num_knots(1)))
      allocate(surface_right%knot_vector%v(right_num_knots))
      allocate(surface_right%c_points(cpoint_rows, this%num_cpoints(1), right_num_cpoints))
      surface_right%c_points = refined_surface%c_points(:,:,left_num_cpoints:refined_surface%num_cpoints(2))
      surface_right%knot_vector%u = this%knot_vector%u
      surface_right%knot_vector%v(1:this%order(2)) = para
      surface_right%knot_vector%v(this%order(2)+1:right_num_knots) = &
        refined_surface%knot_vector%v(refined_surface%num_knots(2)-right_num_cpoints+1:refined_surface%num_knots(2))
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
  !>@brief   Wrapper that initializes the curve, creates the knot vector and calculates the
  !!         control points in a single call.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    04.05.2026
  !####################################################################################################
  subroutine create_b_spline_curve(this, degree, curve_point_list, rational, fo_end_deriv, method, deriv_s, deriv_e)
    implicit none
    ! parameter
    class(b_spline_curve), intent(inout)           :: this                   !< b-spline curve class
    integer              , intent(in   )           :: degree                 !< desired degree of b-spline
    real(rk)             , intent(in   )           :: curve_point_list(:,:)  !< index i -> coordinate, index j -> point
    logical              , intent(in   ), optional :: rational               !< rational or non-rational,
                                                                             !! default is .false.
    logical              , intent(in   ), optional :: fo_end_deriv           !< true if 1st order end derivatives are provided
    character(len=*)     , intent(in   ), optional :: method                 !< parameterization method
                                                                             !! 'chord_length', 'centripetal'
    real(rk)             , intent(in   ), optional :: deriv_s(:)             !< 2D or 3D vector of start point derivative
    real(rk)             , intent(in   ), optional :: deriv_e(:)             !< 2D or 3D vector of end   point derivative

    ! locals
    logical :: is_rational
    ! ----------------------------------------------------------------------------------------------

    is_rational = .false.
    if (present(rational)) is_rational = rational

    call this%initialize(degree, is_rational, fo_end_deriv, curve_point_list)

    if (present(method) .and. present(deriv_s) .and. present(deriv_e)) then
      call this%create_knots(curve_point_list, method, deriv_s, deriv_e)
    else if (present(method)) then
      call this%create_knots(curve_point_list, method)
    else if (present(deriv_s) .and. present(deriv_e)) then
      call this%create_knots(curve_point_list, deriv_s=deriv_s, deriv_e=deriv_e)
    else
      call this%create_knots(curve_point_list)
    end if

    call this%calculate_control_points(curve_point_list)

    return
  end subroutine create_b_spline_curve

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
    use F_NURBS_aux_math            , only : gaussquad
    use F_NURBS_core_basis_functions, only : BasisFunctionAllFO, BasisFunctionDerAllFO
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

          kidx_v  = find_knot_span_index_surface(this%degree(2), this%knot_vector%v, v_pt)
          BasV    = BasisFunctionAllFO   (this%degree(2), this%knot_vector%v, kidx_v, v_pt)
          DerBasV = BasisFunctionDerAllFO(this%degree(2), this%knot_vector%v, kidx_v, v_pt)

          do ig_u = 1, num_integ_u
            !> Map Gauss root from [-1,1] to [u_lo, u_hi].
            u_pt = (rw_u(1,ig_u)+1.0_rk)*0.5_rk*(u_hi-u_lo) + u_lo
            w_u  =  rw_u(2,ig_u)        *0.5_rk*(u_hi-u_lo)

            kidx_u  = find_knot_span_index_surface(this%degree(1), this%knot_vector%u, u_pt)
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
            !! \f$\|\partial_u S \times \partial_v S\| =
            !!    \sqrt{\|\partial_u S\|^2\|\partial_v S\|^2 - (\partial_u S \cdot \partial_v S)^2}\f$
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

  !########## BEZIER ##################################################################################

  !####################################################################################################
  !>@brief Initializes the Bezier class with basic data. Curve version.
  !!@author Johannes Rieke
  !!@version 0.2
  !!@date 18.11.2020
  !####################################################################################################
  subroutine initialize_Bezier_curve(this, rational, fo_end_deriv, curve_point_list)
    use F_NURBS_aux_check, only : check_cvr_point_list
    implicit none
    ! parameter
    class(Bezier_class), intent(  out)           :: this                   !< Bezier class
    logical            , intent(in   )           :: rational               !< rational or non-rational Bezier
    logical            , intent(in   ), optional :: fo_end_deriv           !< true if first order end derivatives are defined later
    real(rk)           , intent(in   )           :: curve_point_list(:,:)  !< index i -> coordinate, index j -> point

    ! locals
    integer :: add_c_points
    integer :: error_code
    ! ----------------------------------------------------------------------------------------------

    ! *** set type
    this%rational = rational

    select type (this)
    type is (Bezier_curve)

        !> set dimension and number of control points == number of curve points
        this%dimension   = size(curve_point_list,1)

        !> check on demand of end first order end derivatives
        this%fo_end_deriv = .false.
        add_c_points = 0
        if (present(fo_end_deriv)) then
          if (fo_end_deriv) then
            this%fo_end_deriv = .true.
            add_c_points = 2
          end if
        end if

        ! In case of first order derivatives, two additional control points are needed.
        this%num_cpoints = size(curve_point_list,2)+add_c_points

        ! set degree: for Bezier order = number of control points
        !! => degree = number of control points-1
        this%degree = this%num_cpoints-1
        this%order  = this%degree +1

        !> set shape type name
        this%shape_type = 1

    class default
      ! give error for unexpected/unsupported type
         stop 'initialize: unexpected type for Bezier_class object!'
    end select
    return

  end subroutine initialize_Bezier_curve

  !####################################################################################################
  !>@brief Calculate Bezier curve control points by global interpolation for given curve points. Optional
  !!       take start and end derivatives into account.
  !>@author Johannes Rieke
  !!@version 0.1
  !!@date 16.11.2018
  !####################################################################################################
  subroutine calculate_control_points_Bezier_curve(this, curve_point_list, method, deriv_s, deriv_e)
    use F_NURBS_parameterize, only : parameterize_curve_points
    use F_NURBS_aux_solve   , only : solve_linear_equation
    implicit none
    ! parameter
    class(Bezier_curve), intent(inout)           :: this                   !< b-spline class
    real(rk)           , intent(in   )           :: curve_point_list(:,:)  !< index i -> coordinate, index j -> point
    character(len=*)   , intent(in   ), optional :: method                 !< method for parameterization of curve point list
                                                                           !! 'chord_length', 'centripetal'
    real(rk)           , intent(in   ), optional :: deriv_s(:)             !< 2D or 3D vector of start point derivative
    real(rk)           , intent(in   ), optional :: deriv_e(:)             !< 2D or 3D vector of end   point derivative

    ! locals
    integer               :: i
    real(rk), allocatable :: rhs(:,:)        !< right hand side == curve points
    real(rk), allocatable :: matrix(:,:)     !< coefficient matrix containing
                                             !! the basis functions at parameters

    !> check end derivative
    if(present(deriv_s) .and. present(deriv_e)) then
      if(this%fo_end_deriv .eqv. .false.) then
        write(*,'("calculate_control_points_Bezier_curve: 1st derivative vectors are given, but not set in initialize step! Abort!")')
        read(*,*)
        stop
      end if
      if(size(deriv_s) == size(deriv_e)) then
        if (this%dimension==size(deriv_s)) then
          this%fo_end_deriv = .true.
          allocate(this%deriv_s,source=deriv_s)
          allocate(this%deriv_e,source=deriv_e)
        else
          write(*,'("calculate_control_points_Bezier_curve: 1st derivative vectors have not the same dimension as curve points!")')
          read(*,*)
          stop
        end if
      else
        write(*,'("calculate_control_points_Bezier_curve: 1st derivative vectors have unequal length: ",i2,"/=",i2)') size(deriv_s), size(deriv_e)
        read(*,*)
        stop
      end if
    else if (present(deriv_s)) then
      write(*,'("calculate_control_points_Bezier_curve: Only start point 1st derivative set! Ignore start point 1st derivative!")')
      read(*,*)
    else if (present(deriv_e)) then
      write(*,'("calculate_control_points_Bezier_curve: Only end point 1st derivative set! Ignore end point 1st derivative!")')
      read(*,*)
    end if


    !> step one parameterize the spline points
    if(present(method)) then
      this%parameter_list = parameterize_curve_points(curve_point_list,method)
    else
      this%parameter_list = parameterize_curve_points(curve_point_list)
    end if


    !> set up the system matrix
    call this%build_set_linear_equations(matrix)

    !> construct the RHS
    associate(i_dim => this%dimension)

    allocate(rhs(this%num_cpoints,i_dim))
    if(this%fo_end_deriv) then
      ! consider the two extra points/rows
      rhs(                 1,1:i_dim) = curve_point_list(1:i_dim,1)
      rhs(                 2,1:i_dim) = this%deriv_s(1:i_dim)/real(this%degree,rk)
      rhs(this%num_cpoints-1,1:i_dim) = this%deriv_e(1:i_dim)/real(this%degree,rk)
      rhs(this%num_cpoints  ,1:i_dim) = curve_point_list(1:i_dim,size(curve_point_list,dim=2))
      ! loop over the remaining rows, num_cpoints is already raised by two, i.e. reduce the upper limit by 2
      do i = 3, this%num_cpoints-2
        rhs(i,1:i_dim) = curve_point_list(1:i_dim,i-1)
      end do
    else
      do i = 1, this%num_cpoints
        rhs(i,1:i_dim) = curve_point_list(1:i_dim,i)
      end do
    end if

    !> solve the linear system
    call solve_linear_equation(matrix,b2=rhs)

    !> write the results back
    allocate(this%c_points(this%dimension,this%num_cpoints))
    do i = 1, this%num_cpoints
      this%c_points(1:i_dim,i) = rhs(i,1:i_dim)
    end do

    end associate

    deallocate(matrix)
    deallocate(rhs)

    return
  end subroutine calculate_control_points_Bezier_curve

  !####################################################################################################
  !>@brief Set up the system of linear equations according to Piegl @cite Piegl1997 page 9 Eq 1.7 and
  !!       page 22 Eq 1.9/1.10.<br>
  !!       For the case of first order end derivatives present at end nodes, the parameters have to be
  !!       shifted in regard to the index of the matrix, because 2 additional lines/rows are present.
  !!       Line 2 and number_of_lines-1 are added for end derivatives.<br>
  !!       row 2  : \f$-P_0+P_1=\frac{C'(0)}{n}\f$ <br>
  !!       row n-1: \f$-P_{n-1}+P_n=\frac{C'(1)}{n}\f$
  !!
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 16.11.2018
  !####################################################################################################
  subroutine build_set_linear_equations_Bezier_curve(this,matrix)
    use F_NURBS_core_basis_functions, only : allBernstein
    implicit none
    ! parameter
    class(Bezier_curve)  , intent(in   ) :: this            !< Bezier base class
    real(rk), allocatable, intent(  out) :: matrix(:,:)     !< coefficient matrix containing
                                                            !! the basis functions at parameters

    ! locals
    integer :: i
    integer :: dim_matrix
    integer :: k_start, k_end, i_offset


    ! allocate coefficient matrix
    dim_matrix = this%num_cpoints
    allocate(matrix(dim_matrix,dim_matrix))

    ! initialize coefficient matrix
    matrix = 0.0_rk

    !<@todo finish this routine

    ! for case of derivatives present
    if (this%fo_end_deriv) then
      k_start  = 3
      k_end    = dim_matrix - 2
      i_offset = -1
      matrix(1           ,1           ) =  1.0_rk
      matrix(2           ,1           ) = -1.0_rk  !> \f$-P_0+P_1=\frac{C'(0)}{n}\f$
      matrix(2           ,2           ) =  1.0_rk
      matrix(dim_matrix-1,dim_matrix-1) = -1.0_rk  !> \f$-P_{n-1}+P_n=\frac{C'(1)}{n}\f$
      matrix(dim_matrix-1,dim_matrix  ) =  1.0_rk
      matrix(dim_matrix  ,dim_matrix  ) =  1.0_rk
    else
      k_start  = 1
      k_end    = dim_matrix
      i_offset = 0
    end if

    ! calculate basis functions for parameter values 1 to dim_matrix
    do i = k_start, k_end

      ! calculate all Bernstein polynomials at parameter u
      matrix(i,:) = allBernstein(this%degree,this%parameter_list(i+i_offset))

    end do

    return
  end subroutine build_set_linear_equations_Bezier_curve


  !####################################################################################################
  !>@brief Set control points for Bezier curve. Curve version.
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 03.10.2018
  !####################################################################################################
  subroutine set_control_points_Bezier(this, control_point_list)
    implicit none
    ! parameter
    class(Bezier_curve)  , intent(inout) :: this                     !< Bezier class
    real(rk)             , intent(in   ) :: control_point_list(:,:)  !< index i -> coordinate, index j -> point

    ! locals
    ! ----------------------------------------------------------------------------------------------

    ! *** check dimensions
    if (this%dimension /= size(control_point_list,1)) then
      write(*,'("Error from setting control points: ",/,"dimension of initialized data and current data does not match! Abort with key!")')
      write(*,'("initialized dimension:",i4)') this%dimension
      write(*,'("point list  dimension:",i4)') size(control_point_list,1)
      stop 'non-matching dimensions'
    end if
    if (this%num_cpoints /= size(control_point_list,2)) then
      write(*,'("Error from setting control points: ",/,"number of initialized points and current point list does not match! Abort with key!")')
      stop 'non-matching number of points'
      write(*,'("initialized number of points:",i4)') this%num_cpoints
      write(*,'("point list  number of points:",i4)') size(control_point_list,2)
    end if

    ! *** set data
    allocate(this%c_points(this%dimension,this%num_cpoints))
    this%c_points(1:this%dimension,1:this%num_cpoints) = control_point_list(1:this%dimension,1:this%num_cpoints)


    return

  end subroutine set_control_points_Bezier


  !####################################################################################################
  !>@brief Calculate a point on the Bezier curve at a given parameter u by deCasteljau algotithm. Based
  !!       on algorithm A1.5 page 24 of "The NURBS book".
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 04.10.2018
  !####################################################################################################
  pure function calc_point_on_curve_deCasteljau(this, para) result(point_on_curve)
    implicit none
    ! parameter
    class(Bezier_curve)  , intent(in   ) :: this                            !< Bezier class
    real(rk)             , intent(in   ) :: para                            !< parameter u on curve
    real(rk)                             :: point_on_curve(this%dimension)  !< point on curve

    ! locals
    integer               :: i, k
    real(rk), allocatable :: temp_c_points(:,:)

    ! temporal copy the control points
    allocate(temp_c_points,source=this%c_points)

    do k = 1, this%num_cpoints-1
      do i = 1, this%num_cpoints-k
        temp_c_points(:,i) = (1.0_rk-para) * temp_c_points(:,i) + para * temp_c_points(:,i+1)
      end do
    end do

    point_on_curve = temp_c_points(:,1)

    deallocate(temp_c_points)

    return

  end function calc_point_on_curve_deCasteljau


  !####################################################################################################
  !>@brief Calculate a point on the Bezier curve at a given parameter u. Based
  !!       on algorithm A1.4 page 22 of "The NURBS book".
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 04.10.2018
  !####################################################################################################
  function calc_point_on_curve_Bernstein(this, para) result(point_on_curve)
    use F_NURBS_core_basis_functions, only : allBernstein
    implicit none
    ! parameter
    class(Bezier_curve)  , intent(in   ) :: this                            !< Bezier class
    real(rk)             , intent(in   ) :: para                            !< parameter u on curve
    real(rk)                             :: point_on_curve(this%dimension)  !< point on curve

    ! locals
    integer               :: k
    real(rk)              :: BernsteinPolinomials(this%order)

    ! calculate all Bernstein polynomials at parameter u
    BernsteinPolinomials = allBernstein(this%degree,para)

    ! calculate the curve point (equation 1.7, page 9, "The NURBS Book")
    point_on_curve = 0.0_rk
    do k = 1, this%order
      point_on_curve = point_on_curve + BernsteinPolinomials(k) * this%c_points(:,k)
    end do

    return

  end function calc_point_on_curve_Bernstein

  !####################################################################################################
  !>@brief Calculate the first derivative on the Bezier curve at a given parameter u. Based
  !!       on algorithm A1.4 adapted for 1st derivative page 22 of "The NURBS book".
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 04.10.2018
  !####################################################################################################
  function calc_1stderiv_on_curve_Bernstein(this, para) result(deriv_on_curve)
    use F_NURBS_core_basis_functions, only : Bernstein
    implicit none
    ! parameter
    class(Bezier_curve)  , intent(in   ) :: this                            !< Bezier class
    real(rk)             , intent(in   ) :: para                            !< parameter u on curve
    real(rk)                             :: deriv_on_curve(this%dimension)  !< point on curve

    ! locals
    integer               :: k
    real(rk)              :: BernsteinPolinomials(this%degree)

    ! calculate all Bernstein polynomials at parameter u
    do k = 1, this%degree
      BernsteinPolinomials(k) = Bernstein(k-1,this%degree-1,para)
    end do

    ! calculate the curve point (equation 1.9, page 22, "The NURBS Book")
    deriv_on_curve = 0.0_rk
    do k = 1, this%degree
      deriv_on_curve = deriv_on_curve + &
                       BernsteinPolinomials(k) * (this%c_points(:,k+1) - this%c_points(:,k))
    end do
    deriv_on_curve = this%degree * deriv_on_curve

    return

  end function calc_1stderiv_on_curve_Bernstein

  !####################################################################################################

end module F_NURBS_core
