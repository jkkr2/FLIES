!####################################################################################################
!>@brief Curve-specific B-spline classes and procedures split from FLIES_core.
!####################################################################################################
module FLIES_core_curve
  use FLIES_precision, only: rk, eps
  use FLIES_core     , only: shape_class
  implicit none

  private

  public :: b_spline_curve

  !####################################################################################################
  !>@brief This is the extended class b-spline shape for curves (one independent parameter u).
  !!@author Johannes Rieke
  !!@version 0.4
  !!@date 17.11.2018
  !####################################################################################################
  type, extends(shape_class) :: b_spline_curve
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
    procedure, pass(this)          :: initialize => initialize_b_spline_curve                    !< initializes the b-spline class with basic data. Curve version.
    procedure, pass(this), public  :: copy      => copy_b_spline_curve                           !< returns a deep copy of the curve
    procedure, pass(this), public  :: destroy   => destroy_b_spline_curve                        !< deallocates all allocatable components and resets scalar members to defaults

    procedure, pass(this), public  :: approximate_cpoints => approximate_curve_control_points    !< approximate curve with different number of control points
    procedure, pass(this), public  :: build_set_linear_equations                                 !< set up the system of linear equation to calculate the control points
    procedure, pass(this), public  :: create_knots => create_knots_from_curve_points             !< creates the knot vector from the curve point list and optional end derivatives
    procedure, pass(this), public  :: create_knots_cubic => create_knots_from_curve_points_cubic !< creates the knot vector for cubic curves from the curve point list and optional end derivatives
    procedure, pass(this), public  :: calculate_control_points                                   !< calculate the control points
    procedure, pass(this), public  :: calculate_control_points_cubic                             !< calculate the control points for cubic curves
    procedure, pass(this), public  :: create                => create_b_spline_curve             !< wrapper: initialize, create_knots and calculate_control_points

    procedure, pass(this), public  :: arclength                                                  !< get the arclength of the curve
    procedure, pass(this), public  :: compute_bbox  => compute_curve_bbox                        !< compute axis-aligned bounding box of the curve
    procedure, pass(this), public  :: evaluate_deriv => eval_curve_deriv                         !< evaluates the 1st derivative of the curve at a given parameter value
    procedure, pass(this), public  :: find_knot_span_index                                       !< find the corresponding knot span to a give parameter value
    procedure, pass(this), public  :: get_greville                                               !< get the Greville abscissae
    procedure, pass(this), public  :: is_open       => check_if_curve_open                       !< returns .true. if start and end points are not coincident
    procedure, pass(this), public  :: smallest_distance => find_smallest_distance_to_point       !< minimum distance of a point to the curve and corresponding parameter
    procedure, pass(this), public  :: maximum_distance => find_maximum_distance_to_point         !< maximum distance of a point to the curve and corresponding parameter

    procedure, pass(this), public  :: extend    => extend_b_spline_curve                         !< extend the curve at start or end by a given length while maintaining slope
    procedure, pass(this), public  :: insert_knot => insert_knot_b_spline_curve                  !< insert a knot r times into the curve
    procedure, pass(this), public  :: remove_knot => remove_knot_b_spline_curve                  !< remove a knot r times from the curve
    procedure, pass(this), public  :: reverse   => reverse_b_spline_curve                        !< returns a copy with the parameterisation direction reversed; geometry is identical
    procedure, pass(this), public  :: split => split_b_spline_curve                              !< split the curve into two sections at a parameter
    procedure, pass(this), public  :: transform => transform_b_spline_curve                      !< returns a transformed copy of the curve

    generic, public :: evaluate => evaluate_at_parameter, evaluate_at_parameters
    procedure, pass(this), public  :: evaluate_at_parameter                                      !< evaluates B-spline at parameter u_i and gives point coordinates back
    procedure, pass(this), public  :: evaluate_at_parameters                                     !< evaluates B-spline at an array of parameters

    !>@todo procedure :: check_integrity ! implement as hidden utility procedure
  end type b_spline_curve

contains

  !####################################################################################################
  !>@brief   Deallocates all allocatable components and resets scalar members to their defaults.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    04.06.2026
  !####################################################################################################
  subroutine destroy_b_spline_curve(this)
    implicit none
    class(b_spline_curve), intent(inout) :: this !< b-spline curve class

    this%shape_type   = 0
    this%rational     = .false.
    this%fo_end_deriv = .false.
    this%dimension    = 0
    this%degree       = 0
    this%order        = 0
    this%num_knots    = 0
    this%num_cpoints  = 0

    if (allocated(this%parameter_list)) deallocate(this%parameter_list)
    if (allocated(this%knot_vector))    deallocate(this%knot_vector)
    if (allocated(this%c_points))       deallocate(this%c_points)
    if (allocated(this%deriv_s))        deallocate(this%deriv_s)
    if (allocated(this%deriv_e))        deallocate(this%deriv_e)

  end subroutine destroy_b_spline_curve


  !####################################################################################################
  !>@brief Initializes the b-spline class with basic data. Curve version.
  !!@author Johannes Rieke
  !!@version 0.6
  !!@date 17.11.2018
  !####################################################################################################
  subroutine initialize_b_spline_curve(this, degree, rational, fo_end_deriv, curve_point_list)
    use FLIES_aux_check   , only : check_cvr_point_list
    implicit none
    ! parameter
    class(b_spline_curve), intent(  out)           :: this                   !< b-spline class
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

    this%shape_type = 1

    return
  end subroutine initialize_b_spline_curve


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
  !!@version 0.5
  !!@date    16.03.2021
  !####################################################################################################
  pure function evaluate_at_parameter(this, para)
    use FLIES_core_basis_functions, only : BasisFunctionAllFO
    implicit none

    ! parameter
    class(b_spline_curve) , intent(in) :: this                                  !< b-spline class
    real(rk)              , intent(in) :: para                                  !< a parameter value between 0...1
    real(rk)                           :: evaluate_at_parameter(this%dimension) !< a point on curve in 2D or 3D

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
  !>@brief Evaluate the derivative of a B-spline curve at a given parameter value.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    14.05.2026
  !####################################################################################################
  pure function eval_curve_deriv(this, para) result(drv)
     use FLIES_core_basis_functions, only : BasisFunctionAllFO, BasisFunctionDerAllFO
    implicit none

    ! parameter
    class(b_spline_curve), intent(in) :: this                 !< b-spline curve class
    real(rk)             , intent(in) :: para                 !< array of parameter values in range 0...1
    real(rk)                          :: drv(this%dimension)  !< derivative of curve at parameter value, in 2D or 3D

    ! locals
    integer                           :: knot_index, i, idx
    real(rk)                          :: W, Wp
    real(rk), allocatable             :: BasFunc(:), BasDer(:)
    real(rk), allocatable             :: Q(:), Qp(:)

    associate(dimen => this%dimension, order => this%order)
      drv = 0.0_rk
      knot_index = this%find_knot_span_index(para)
      BasFunc = BasisFunctionAllFO(this%degree, this%knot_vector, knot_index, para)
      BasDer  = BasisFunctionDerAllFO(this%degree, this%knot_vector, knot_index, para)
      if (.not. this%rational) then
        do i = 1, order
          idx = knot_index - this%degree + i - 1
          drv = drv + BasDer(i) * this%c_points(:, idx)
        end do
      else
        allocate(Q(dimen))
        allocate(Qp(dimen))
        Q = 0.0_rk
        Qp = 0.0_rk
        W  = 0.0_rk
        Wp = 0.0_rk
        do i = 1, order
          idx = knot_index - this%degree + i - 1
          W  = W  + BasFunc(i) * this%c_points(dimen+1, idx)
          Wp = Wp + BasDer (i) * this%c_points(dimen+1, idx)
          Q  = Q  + BasFunc(i) * this%c_points(1:dimen, idx) * this%c_points(dimen+1, idx)
          Qp = Qp + BasDer (i) * this%c_points(1:dimen, idx) * this%c_points(dimen+1, idx)
        end do
        if (abs(W) <= eps) then
          drv = 0.0_rk
        else
          drv = (Qp * W - Q * Wp) / (W*W)
        end if
        deallocate(Q)
        deallocate(Qp)
      end if
      deallocate(BasFunc)
      deallocate(BasDer)
    end associate

    return
  end function eval_curve_deriv


  !####################################################################################################
  !>@brief   Calculates the smallest distance of a point to a B-spline curve and the corresponding
  !!         curve parameter. Delegates to the private worker find_distance_extremum.
  !!@author  Johannes Rieke
  !!@version 0.2
  !!@date    07.05.2026
  !####################################################################################################
  subroutine find_smallest_distance_to_point(this, point, distance, para)
    implicit none
    class(b_spline_curve), intent(in)  :: this      !< b-spline curve class
    real(rk)             , intent(in)  :: point(:)  !< point in physical space
    real(rk)             , intent(out) :: distance  !< minimum euclidian distance to the curve
    real(rk)             , intent(out) :: para      !< parameter value where the distance is minimum

    call find_distance_extremum(this, point, find_max=.false., distance=distance, para=para)

    return
  end subroutine find_smallest_distance_to_point


  !####################################################################################################
  !>@brief   Calculates the maximum distance of a point to a B-spline curve and the corresponding
  !!         curve parameter. Delegates to the private worker find_distance_extremum.
  !!@author  Johannes Rieke
  !!@version 0.2
  !!@date    21.05.2026
  !####################################################################################################
  subroutine find_maximum_distance_to_point(this, point, distance, para)
    implicit none
    class(b_spline_curve), intent(in)  :: this      !< b-spline curve class
    real(rk)             , intent(in)  :: point(:)  !< point in physical space
    real(rk)             , intent(out) :: distance  !< maximum euclidian distance to the curve
    real(rk)             , intent(out) :: para      !< parameter value where the distance is maximum

    call find_distance_extremum(this, point, find_max=.true., distance=distance, para=para)

    return
  end subroutine find_maximum_distance_to_point


  !####################################################################################################
  !>@brief   Private worker: finds either the minimum or maximum distance of a point to a B-spline
  !!         curve and the corresponding parameter value.
  !!
  !!         The extremum is determined in two steps:
  !!         1. A coarse sampling over all non-zero knot spans identifies candidate intervals by
  !!            locating local minima or maxima of the squared distance function.
  !!         2. Each candidate interval is refined by a golden-section search. For a minimum the
  !!            search minimizes dist_sq directly; for a maximum it minimizes -dist_sq, which is
  !!            equivalent to maximizing dist_sq.
  !!
  !!         The approach is inspired by the SISL library strategy of global sampling followed by
  !!         local interval refinement, and works for both rational and non-rational curves.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    21.05.2026
  !####################################################################################################
  subroutine find_distance_extremum(this, point, find_max, distance, para)
    implicit none
    ! parameter
    class(b_spline_curve), intent(in)  :: this      !< b-spline curve class
    real(rk)             , intent(in)  :: point(:)  !< point in physical space
    logical              , intent(in)  :: find_max  !< .true. -> maximum distance, .false. -> minimum
    real(rk)             , intent(out) :: distance  !< extremal euclidian distance to the curve
    real(rk)             , intent(out) :: para      !< parameter value where the extremum is attained

    ! locals
    integer, parameter    :: max_iter_golden_search = 100 !< maximum number of iterations for golden-section search
    integer               :: i, j
    integer               :: num_spans
    integer               :: samples_per_span
    integer               :: num_samples
    integer               :: num_candidates
    integer               :: iter
    integer, allocatable  :: candidate_idx(:)
    real(rk), parameter   :: tol = 1.0e-10_rk             !< tolerance for golden-section search
    real(rk)              :: sign_factor                   !< +1 minimises dist_sq; -1 minimises -dist_sq (maximises)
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
      write(*,'("find_distance_extremum: point dimension does not match curve dimension! Abort!")')
      read(*,*)
      stop
    end if

    if (.not. allocated(this%knot_vector) .or. .not. allocated(this%c_points)) then
      write(*,'("find_distance_extremum: knot vector and control points must be available! Abort!")')
      read(*,*)
      stop
    end if

    !> sign_factor flips the objective so the golden-section search always minimises:
    !!   find_max = .false.  =>  minimise  dist_sq   =>  sign_factor = +1
    !!   find_max = .true.   =>  minimise -dist_sq   =>  sign_factor = -1
    if (find_max) then
      sign_factor = -1.0_rk
    else
      sign_factor =  1.0_rk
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

    !> Identify local extrema as candidates.
    !! Both min and max detection collapse to: sign_factor*dist_sq(i) <= sign_factor*dist_sq(neighbour).
    num_candidates = 0
    if (sign_factor*dist_sq(1) <= sign_factor*dist_sq(2)) then
      num_candidates = num_candidates + 1
      candidate_idx(num_candidates) = 1
    end if
    do i = 2, num_samples-1
      if (sign_factor*dist_sq(i) <= sign_factor*dist_sq(i-1) .and. &
          sign_factor*dist_sq(i) <= sign_factor*dist_sq(i+1)) then
        num_candidates = num_candidates + 1
        candidate_idx(num_candidates) = i
      end if
    end do
    if (sign_factor*dist_sq(num_samples) <= sign_factor*dist_sq(num_samples-1)) then
      num_candidates = num_candidates + 1
      candidate_idx(num_candidates) = num_samples
    end if

    if (num_candidates == 0) then
      num_candidates = 1
      if (find_max) then
        candidate_idx(1) = maxloc(dist_sq, dim=1)
      else
        candidate_idx(1) = minloc(dist_sq, dim=1)
      end if
    end if

    !> Golden-section search: always minimises sign_factor*dist_sq.
    golden_ratio = 0.5_rk * (sqrt(5.0_rk)-1.0_rk)
    if (find_max) then
      best_dist_sq = -huge(1.0_rk)
    else
      best_dist_sq =  huge(1.0_rk)
    end if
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
      fc = sign_factor * dot_product(curve_point-point, curve_point-point)
      curve_point = evaluate_at_parameter(this, d)
      fd = sign_factor * dot_product(curve_point-point, curve_point-point)

      do iter = 1, max_iter_golden_search
        if (abs(b-a) <= tol) exit

        if (fc <= fd) then
          b = d
          d = c
          fd = fc
          c = b - golden_ratio*(b-a)
          curve_point = evaluate_at_parameter(this, c)
          fc = sign_factor * dot_product(curve_point-point, curve_point-point)
        else
          a = c
          c = d
          fc = fd
          d = a + golden_ratio*(b-a)
          curve_point = evaluate_at_parameter(this, d)
          fd = sign_factor * dot_product(curve_point-point, curve_point-point)
        end if
      end do

      !> Pick the best of the three bracket points in terms of the original (unsigned) dist_sq.
      para_mid = 0.5_rk*(a+b)
      curve_point = evaluate_at_parameter(this, para_mid)
      dist_sq_mid = dot_product(curve_point-point, curve_point-point)

      para_best_local    = c
      dist_sq_best_local = sign_factor * fc   ! recover original dist_sq
      if (sign_factor * fd < dist_sq_best_local) then
        para_best_local    = d
        dist_sq_best_local = sign_factor * fd
      end if
      if (sign_factor * dist_sq_mid < dist_sq_best_local) then
        para_best_local    = para_mid
        dist_sq_best_local = dist_sq_mid
      end if

      !> Update global best (find_max: keep largest; find_min: keep smallest).
      if (sign_factor * dist_sq_best_local < sign_factor * best_dist_sq) then
        best_dist_sq = dist_sq_best_local
        para = para_best_local
      end if
    end do

    distance = sqrt(max(0.0_rk, best_dist_sq))

    deallocate(sample_para)
    deallocate(dist_sq)
    deallocate(candidate_idx)

    return
  end subroutine find_distance_extremum


  !####################################################################################################
  !>@brief Find the index i of the 1st order basis function N_{i,1} for a given parameter according to
  !!       Piegl @cite Piegl1997 algorithm A2.1 page 68.   <br>
  !!                        knot_vector(knot_index) .lt.           knot_vector(knot_index+1) <br>
  !!                   and  knot_vector(knot_index) .le. para .le. knot_vector(knot_index+1) <br>
  !!                   and  degree+1 .le. knot_index .le. max_index=nknots-(degree+1).
  !!@author Johannes Rieke
  !!@version 0.2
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
  !!@version 0.4
  !!@date 25.01.2017
  !####################################################################################################
  subroutine create_knots_from_curve_points(this, curve_point_list, method, deriv_s, deriv_e)
    use FLIES_parameterize, only : parameterize_curve_points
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
  !!@version 0.4
  !!@date    10.02.2021
  !####################################################################################################
  subroutine create_knots_from_curve_points_cubic(this, curve_point_list, method)
    use FLIES_parameterize, only : parameterize_curve_points, approx_crv_length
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
  !!@version 0.3
  !!@date 10.08.2018
  !####################################################################################################
  subroutine build_set_linear_equations(this,matrix)
    use FLIES_core_basis_functions, only : BasisFunctionAllFO
    implicit none
    ! parameter
    class(b_spline_curve), intent(in   ) :: this        !< b-spline base class
    real(rk), allocatable, intent(  out) :: matrix(:,:) !< coefficient matrix containing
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
  !!@version 0.7
  !!@date    17.11.2018
  !####################################################################################################
  subroutine calculate_control_points(this, grid_points)
    use FLIES_aux_solve, only : solve_banded_linear_equation
    implicit none
    ! parameter
    class(b_spline_curve), intent(inout) :: this             !< b-spline base class
    real(rk)             , intent(in   ) :: grid_points(:,:) !< index i -> coordinate, index j -> point

    ! locals
    integer               :: i
    integer               :: length_knot_vector
    real(rk)              :: alpha, beta
    real(rk), allocatable :: rhs(:,:)
    real(rk), allocatable :: matrix(:,:)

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

    call solve_banded_linear_equation(matrix, this%degree, this%degree, b2=rhs)

    do i = 1, this%num_cpoints
      this%c_points(1:i_dim,i) = rhs(i,1:i_dim)
    end do

    end associate

    ! clean up
    deallocate(rhs)
    deallocate(matrix)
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
  !!@version 0.7
  !!@date    28.03.2021
  !####################################################################################################
  subroutine calculate_control_points_cubic(this, grid_points, alpha_1, alpha_2, tangent_1, tangent_2)
    use FLIES_aux_solve, only : solve_linear_equation
    use FLIES_parameterize, only : approx_crv_length
    use FLIES_core_basis_functions, only : BasisFunctionAllFO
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
  !!@version 0.1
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
  !>@brief   Calculates the arc length of a curve
  !!
  !! The curve arc length s is approximated by numerical integration (Gauss-Legendre quadrature) from
  !! the euclidian distance in geometrical space [Patrialakis2001]. <br>
  !!
  !! \f$s(t) = \int_{t_0}^{t_1} ds = \int_{t_0}^{t_1}\sqrt{\dot{x}(t)^2 + \dot{y}(t)^2 + \dot{z}(t)^2} dt\f$ <br>
  !!
  !! The discrete equation for order n with Legendre polynimial roots \f$x_i\f$ and weights \f$w_i\f$ is: <br>
  !! \f$s(t) = \sum_{i=1}^{n}{w_i f(x_i)} = \boldsymbol{w} \cdot \sum_{i=1}^{n}{f(x_i)}
  !!         = \boldsymbol{w} \cdot \sum_{i=1}^{n}{\sqrt{\dot{x}(x_i)^2 + \dot{y}(x_i)^2 + \dot{z}(x_i)^2}}\f$
  !!
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    08.03.2021
  !####################################################################################################
  impure function arclength(this, t_0_in, t_1_in)
    use FLIES_aux_math, only : gaussquad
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
    if (present(t_0_in)) then
      t_0 = t_0_in
    else
      t_0 = 0.0_rk
    end if
    if (present(t_1_in)) then
      t_1 = t_1_in
    else
      t_1 = 1.0_rk
    end if

    ! unique knots
    !<@todo handle special case with internal knot multiplicitiy
    num_unique_knots = this%num_knots - (this%order-1) * 2

    ! get roots and weights for number of integration points == number of unique knot intervals
    roots_and_weights = gaussquad(num_unique_knots-1)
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

    refined_curve = this%insert_knot(para, insertions)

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
  function insert_knot_b_spline_curve(this, para, r) result(refined_curve)
    implicit none
    ! parameter
    class(b_spline_curve), intent(in)  :: this           !< b-spline curve class
    real(rk)             , intent(in)  :: para           !< knot value to insert
    integer              , intent(in)  :: r              !< number of insertions
    type(b_spline_curve)               :: refined_curve  !< refined curve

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
  end function insert_knot_b_spline_curve


  !####################################################################################################
  !>@brief   Remove a knot u from a B-spline curve r times according to Piegl1997 algorithm A5.8.
  !!         Only removals that keep the curve within the given tolerance are accepted.
  !!         The number of removals actually performed may be less than r.
  !!@author  Johannes Rieke
  !####################################################################################################
  function remove_knot_b_spline_curve(this, para, r, tol) result(refined_curve)
    implicit none
    ! parameter
    class(b_spline_curve), intent(in)            :: this          !< b-spline curve class
    real(rk)             , intent(in)            :: para          !< knot value to remove
    integer              , intent(in)            :: r             !< number of removals requested
    real(rk)             , intent(in)            :: tol           !< geometric tolerance for removal
    type(b_spline_curve)                         :: refined_curve !< curve with knot removed

    ! locals
    integer               :: p, m, n, s
    integer               :: ord
    integer               :: fout, last, first
    integer               :: i, j, ii, jj, t
    integer               :: cpoint_rows
    integer               :: remcnt
    logical               :: removable
    real(rk)              :: alfi, alfj
    real(rk), allocatable :: knot_vector_new(:)
    real(rk), allocatable :: c_points_new(:,:)
    real(rk), allocatable :: temp(:,:)

    p           = this%degree
    ord         = this%order
    m           = this%num_knots - 1
    n           = this%num_cpoints - 1
    cpoint_rows = size(this%c_points, dim=1)

    !> locate the knot span index (1-based) and multiplicity
    s = count(abs(this%knot_vector - para) <= eps)

    if (s == 0) then
      !> knot not present: return plain copy
      refined_curve = this%copy()
      return
    end if

    allocate(knot_vector_new(this%num_knots))
    allocate(c_points_new(cpoint_rows, this%num_cpoints))
    allocate(temp(cpoint_rows, 0:2*p+1))

    knot_vector_new = this%knot_vector
    c_points_new    = this%c_points

    !> index of last occurrence of para (1-based)
    fout = (2*this%find_knot_span_index(para) - s - p) / 2  ! first control point out
    first = this%find_knot_span_index(para) - p
    last  = this%find_knot_span_index(para) - s

    remcnt = 0
    do t = 0, r-1
      ii = first - 1
      jj = last  + 1
      j  = first
      i  = last
      do while (jj - ii > t)
        alfi = (para - knot_vector_new(ii+t+1)) / (knot_vector_new(ii+ord+t+1) - knot_vector_new(ii+t+1))
        alfj = (para - knot_vector_new(jj-t  )) / (knot_vector_new(jj+p-t    ) - knot_vector_new(jj-t  ))
        temp(:, i-first+1) = (c_points_new(:,i+1) - (1.0_rk - alfi) * temp(:, i-first  )) / alfi
        temp(:, jj-first ) = (c_points_new(:,j+1) -            alfj  * temp(:, jj-first+1)) / (1.0_rk - alfj)
        ii = ii + 1
        jj = jj - 1
        i  = i  - 1
        j  = j  + 1
      end do

      !> removability check
      if (jj - ii < t) then
        removable = (norm2(temp(:, i-first+1) - temp(:, i-first+2)) <= tol)
      else
        alfi = (para - knot_vector_new(ii+t+1)) / (knot_vector_new(ii+ord+t+1) - knot_vector_new(ii+t+1))
        removable = (norm2(c_points_new(:,ii+1) - alfi*temp(:,ii-first+t+2) - (1.0_rk-alfi)*temp(:,ii-first+t)) <= tol)
      end if

      if (.not. removable) exit

      !> update control points
      ii = first - 1
      jj = last  + 1
      do while (jj - ii > t)
        c_points_new(:, ii+1) = temp(:, ii-first+1)
        c_points_new(:, jj+1) = temp(:, jj-first  )
        ii = ii + 1
        jj = jj - 1
      end do

      first = first - 1
      last  = last  + 1
      remcnt = remcnt + 1
    end do

    if (remcnt == 0) then
      refined_curve = this%copy()
      deallocate(knot_vector_new)
      deallocate(c_points_new)
      deallocate(temp)
      return
    end if

    !> build the refined curve
    refined_curve%shape_type   = this%shape_type
    refined_curve%rational     = this%rational
    refined_curve%fo_end_deriv = .false.
    refined_curve%dimension    = this%dimension
    refined_curve%degree       = this%degree
    refined_curve%order        = this%order
    refined_curve%num_knots    = this%num_knots   - remcnt
    refined_curve%num_cpoints  = this%num_cpoints - remcnt

    !> shift knot vector entries to close the gap
    j = this%find_knot_span_index(para)
    allocate(refined_curve%knot_vector(refined_curve%num_knots))
    refined_curve%knot_vector(1:j-remcnt) = knot_vector_new(1:j-remcnt)
    refined_curve%knot_vector(j-remcnt+1:refined_curve%num_knots) = knot_vector_new(j+1:this%num_knots)

    !> compact control point array: copy left part, then compacted right part
    fout = (2*j - s - p) / 2
    allocate(refined_curve%c_points(cpoint_rows, refined_curve%num_cpoints))
    i = 0
    j = fout
    do while (i < fout)
      refined_curve%c_points(:, i+1) = c_points_new(:, i+1)
      i = i + 1
    end do
    ii = fout
    do while (j <= n - remcnt + 1)
      refined_curve%c_points(:, ii+1) = c_points_new(:, j+remcnt)
      ii = ii + 1
      j  = j  + 1
    end do

    allocate(refined_curve%parameter_list(refined_curve%num_cpoints))
    refined_curve%parameter_list = refined_curve%get_greville()

    deallocate(knot_vector_new)
    deallocate(c_points_new)
    deallocate(temp)

    return
  end function remove_knot_b_spline_curve


  !####################################################################################################
  !>@brief   Compute the axis-aligned bounding box of a B-spline curve.
  !!         Returns the minimum and maximum coordinates in each dimension by sampling the curve.
  !!         Optionally computes bbox for a specific parameter interval.
  !!@author  Johannes Rieke
  !!@version 0.2
  !!@date    16.05.2026
  !####################################################################################################
  subroutine compute_curve_bbox(this, bbox_min, bbox_max, t_start, t_end, n_samples)
    implicit none
    ! parameter
    class(b_spline_curve), intent(in)            :: this         !< b-spline curve class
    real(rk)             , intent(out)           :: bbox_min(this%dimension) !< minimum coordinates of bounding box
    real(rk)             , intent(out)           :: bbox_max(this%dimension) !< maximum coordinates of bounding box
    real(rk), optional   , intent(in)            :: t_start      !< start parameter (default: 0)
    real(rk), optional   , intent(in)            :: t_end        !< end parameter (default: 1)
    integer,  optional   , intent(in)            :: n_samples    !< number of samples (default: based on control points)

    ! locals
    integer               :: i
    integer               :: num_samples
    real(rk)              :: para, para_start, para_end, dpara
    real(rk)              :: curve_point(this%dimension)

    if (.not. allocated(this%knot_vector) .or. .not. allocated(this%c_points)) then
      write(*,'("compute_curve_bbox: knot vector and control points must be available! Abort!")')
      read(*,*)
      stop
    end if

    ! Set parameter range
    if (present(t_start)) then
      para_start = t_start
    else
      para_start = this%knot_vector(1)
    end if

    if (present(t_end)) then
      para_end = t_end
    else
      para_end = this%knot_vector(size(this%knot_vector))
    end if

    ! Set number of samples
    if (present(n_samples)) then
      num_samples = max(2, n_samples)
    else
      num_samples = max(100, 10*this%num_cpoints)
    end if

    ! Initialize bounding box with first point
    bbox_min = evaluate_at_parameter(this, para_start)
    bbox_max = bbox_min

    ! Sample curve and expand bbox
    dpara = (para_end - para_start) / real(num_samples - 1, rk)
    do i = 1, num_samples
      para = para_start + real(i - 1, rk) * dpara
      curve_point = evaluate_at_parameter(this, para)
      bbox_min = min(bbox_min, curve_point)
      bbox_max = max(bbox_max, curve_point)
    end do

    return
  end subroutine compute_curve_bbox


  !####################################################################################################
  !>@brief   Wrapper for a natural B-spline interpolant that initializes the curve, creates the knot
  !!         vector and calculates the control points in a single call.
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
  !>@brief Checks if a curve is open (start and end points are not coincident).
  !!@author Johannes Rieke
  !####################################################################################################
  function check_if_curve_open(this) result(is_open)
    implicit none
    class(b_spline_curve), intent(in) :: this
    logical :: is_open
    real(rk) :: start_pt(this%dimension), end_pt(this%dimension)
    real(rk) :: distance

    start_pt = evaluate_at_parameter(this, 0.0_rk)
    end_pt   = evaluate_at_parameter(this, 1.0_rk)
    distance = sqrt(sum((end_pt - start_pt)**2))

    is_open = (distance > 1.0e-6_rk)

  end function check_if_curve_open


  !####################################################################################################
  !>@brief Approximates a curve with a different number of control points using least-squares.
  !!
  !!@details Evaluates the input curve at sample points and fits a new curve with the desired
  !!         number of control points. This is used to reduce control point count while
  !!         maintaining curve shape.
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine approximate_curve_control_points(this, num_cp_out, degree_out, cpoints_out)
    implicit none

    ! Parameters
    class(b_spline_curve), intent(in)  :: this              !< Input curve to approximate
    integer              , intent(in)  :: num_cp_out        !< Desired number of control points in output curve
    integer              , intent(in)  :: degree_out        !< Desired degree of output curve
    real(rk)             , intent(out) :: cpoints_out(:,:)  !< Output control points (dimension, num_cp_out)

    ! Locals
    integer, parameter :: num_samples = 50
    integer :: i
    real(rk) :: u_param
    real(rk), allocatable :: sample_points(:,:)
    type(b_spline_curve) :: temp_curve

    ! Sample the input curve
    allocate(sample_points(this%dimension, num_samples))
    do i = 1, num_samples
      u_param = real(i-1, rk) / real(num_samples-1, rk)
      sample_points(:, i) = evaluate_at_parameter(this, u_param)
    end do

    ! Create new curve from samples
    call temp_curve%create(degree_out, sample_points, &
                           rational=this%rational, method='centripetal')

    ! Copy control points
    if (num_cp_out == temp_curve%num_cpoints) then
      cpoints_out = temp_curve%c_points
    else
      ! Fallback: interpolate control points
      do i = 1, num_cp_out
        u_param = real(i-1, rk) / real(num_cp_out-1, rk)
        cpoints_out(:, i) = evaluate_at_parameter(temp_curve, u_param)
      end do
    end if

    deallocate(sample_points)

  end subroutine approximate_curve_control_points


  !####################################################################################################
  !>@brief   Returns a deep copy of the B-spline curve.
  !!@author  Johannes Rieke
  !####################################################################################################
  function copy_b_spline_curve(this) result(cp)
    implicit none
    class(b_spline_curve), intent(in) :: this !< input curve
    type(b_spline_curve)              :: cp   !< deep copy

    cp%shape_type   = this%shape_type
    cp%rational     = this%rational
    cp%fo_end_deriv = this%fo_end_deriv
    cp%dimension    = this%dimension
    cp%degree       = this%degree
    cp%order        = this%order
    cp%num_knots    = this%num_knots
    cp%num_cpoints  = this%num_cpoints

    if (allocated(this%knot_vector))    cp%knot_vector    = this%knot_vector
    if (allocated(this%c_points))       cp%c_points       = this%c_points
    if (allocated(this%parameter_list)) cp%parameter_list = this%parameter_list
    if (allocated(this%deriv_s))        cp%deriv_s        = this%deriv_s
    if (allocated(this%deriv_e))        cp%deriv_e        = this%deriv_e

  end function copy_b_spline_curve


  !####################################################################################################
  !>@brief   Returns a transformed copy of the B-spline curve.
  !!         The transformation is built via transformation_matrix_4x4 (see FLIES_aux_math) and
  !!         combines rotation (intrinsic ZYX Euler angles), translation and non-uniform scaling.
  !!         Only the control points are transformed; the knot vector and all other attributes are
  !!         copied unchanged.
  !!
  !!@author Johannes Rieke
  !!@todo   Implement custom origin for rotation as optional parameter
  !####################################################################################################
  function transform_b_spline_curve(this, rot_angles, trans, scale_factor) result(transformed)
    use FLIES_aux_math, only : transformation_matrix_4x4, is_eye
    implicit none
    ! parameters
    class(b_spline_curve), intent(in) :: this            !< input curve
    real(rk), optional,    intent(in) :: rot_angles(3)   !< rotation angles /rad: (1) about Z, (2) about Y, (3) about X
    real(rk), optional,    intent(in) :: trans(3)        !< translation [tx, ty, tz]
    real(rk), optional,    intent(in) :: scale_factor(3) !< non-uniform scale factors [sx, sy, sz]
    type(b_spline_curve)              :: transformed     !< transformed copy of the curve

    ! locals
    integer  :: i, cpoint_rows
    real(rk) :: T(4,4)
    real(rk) :: pt(4)

    ! build the 4x4 transformation matrix
    T = transformation_matrix_4x4(rot_angles=rot_angles, trans=trans, scale_factor=scale_factor)

    ! copy all attributes
    transformed = this%copy()

    ! check whether T is identity; if so, return the plain copy immediately
    if (is_eye(T, eps)) return

    ! transform control points
    cpoint_rows = size(this%c_points, dim=1)
    !$OMP PARALLEL DO PRIVATE(pt)
    do i = 1, this%num_cpoints
      ! build homogeneous 4-vector; pad z=0 for 2D curves
      pt    = 0.0_rk
      pt(1) = this%c_points(1, i)
      pt(2) = this%c_points(2, i)
      if (this%dimension >= 3) pt(3) = this%c_points(3, i)
      pt(4) = 1.0_rk

      pt = matmul(T, pt)

      transformed%c_points(1, i) = pt(1)
      transformed%c_points(2, i) = pt(2)
      if (this%dimension >= 3) transformed%c_points(3, i) = pt(3)
      ! weight row (rational case) is left unchanged
    end do
    !$OMP END PARALLEL DO

  end function transform_b_spline_curve


  !####################################################################################################
  !>@brief   Returns a copy of the B-spline curve with the parameterisation direction reversed.
  !!         The geometry is identical: the knot vector is mirrored about 0.5 and the control-point
  !!         sequence is reversed so that the curve is traversed in the opposite direction.
  !!         For a clamped knot vector with n knots the transformation is:
  !!         \f$\hat{u}_i = 1 - u_{n+1-i}\f$
  !!@author  Johannes Rieke
  !!@version 0.1
  !####################################################################################################
  function reverse_b_spline_curve(this) result(rev)
    implicit none
    class(b_spline_curve), intent(in) :: this !< input curve
    type(b_spline_curve)              :: rev  !< reversed copy

    ! locals
    integer :: i

    rev = this%copy()

    ! mirror knot vector: u_new(i) = 1 - u_old(n+1-i)
    if (allocated(this%knot_vector)) &
      rev%knot_vector = 1.0_rk - this%knot_vector(this%num_knots:1:-1)

    ! reverse control point order
    if (allocated(this%c_points)) &
      rev%c_points = this%c_points(:, this%num_cpoints:1:-1)

    ! reverse parameter list
    if (allocated(this%parameter_list)) &
      rev%parameter_list = 1.0_rk - this%parameter_list(this%num_cpoints:1:-1)

    ! swap and negate end derivatives
    if (allocated(this%deriv_s) .or. allocated(this%deriv_e)) then
      if (allocated(rev%deriv_s)) deallocate(rev%deriv_s)
      if (allocated(rev%deriv_e)) deallocate(rev%deriv_e)
      if (allocated(this%deriv_e)) allocate(rev%deriv_s, source=-this%deriv_e)
      if (allocated(this%deriv_s)) allocate(rev%deriv_e, source=-this%deriv_s)
    end if


  end function reverse_b_spline_curve


  !####################################################################################################
  !>@brief   Extend a B-spline curve at the start or end by a given absolute length while
  !!         maintaining exact tangent direction at the endpoint.
  !!@details This implementation is inspired by SISL's s1714/s1715 routines and uses direct
  !!         control point extrapolation without re-sampling, preserving the original curve exactly.
  !!         The algorithm:
  !!         1. Adds a conservative number of control points (degree+1 to 2*degree+1) based on extension length
  !!         2. Extends the knot vector beyond [0,1] by adding corresponding knots
  !!         3. Extrapolates new control points using the endpoint tangent and quadratic decay
  !!         4. Maintains C1 continuity at the connection point
  !!         5. Re-parameterizes the extended curve to [0,1]
  !!
  !!         Number of new control points (conservative approach to avoid proliferation):
  !!         - Small extension (<10% of curve length): degree+1 control points
  !!         - Medium extension (10-50%): degree+1 to 2*degree control points
  !!         - Large extension (>50%): 2*degree+1 control points
  !!
  !!@author  Johannes Rieke
  !####################################################################################################
  function extend_b_spline_curve(this, extend_length, extend_at_start) result(extended_curve)
    implicit none
    ! parameter
    class(b_spline_curve), intent(in) :: this              !< input B-spline curve
    real(rk)             , intent(in) :: extend_length     !< absolute length to extend the curve
    logical              , intent(in) :: extend_at_start   !< .true. to extend at start, .false. to extend at end
    type(b_spline_curve)              :: extended_curve    !< extended B-spline curve

    ! locals
    integer                           :: i, j, k
    integer                           :: num_new_cpoints
    integer                           :: num_new_knots
    integer                           :: num_total_cpoints
    integer                           :: num_total_knots
    integer                           :: cpoint_rows
    real(rk)                          :: t_eval
    real(rk)                          :: endpoint(this%dimension)
    real(rk)                          :: tangent(this%dimension)
    real(rk)                          :: tangent_normalized(this%dimension)
    real(rk)                          :: tangent_magnitude
    real(rk)                          :: knot_spacing
    real(rk)                          :: extension_param_length
    real(rk)                          :: total_param_length
    real(rk)                          :: arc_factor
    real(rk)                          :: dist_sum, dist_increment
    real(rk)                          :: weight_decay
    real(rk), allocatable             :: new_knot_vector(:)
    real(rk), allocatable             :: new_c_points(:,:)
    real(rk), allocatable             :: temp_point(:)
    real(rk), allocatable             :: prev_point(:)

    if (extend_length <= eps) then
      write(*,'("extend_b_spline_curve: extension length must be positive: ",ES16.8)') extend_length
      read(*,*)
      stop
    end if

    if (.not. allocated(this%knot_vector) .or. .not. allocated(this%c_points)) then
      write(*,'("extend_b_spline_curve: knot vector and control points must be available! Abort!")')
      read(*,*)
      stop
    end if

    ! Evaluate endpoint and tangent FIRST (needed for arc_factor calculation)
    if (extend_at_start) then
      t_eval = 0.0_rk
    else
      t_eval = 1.0_rk
    end if

    endpoint = this%evaluate_at_parameter(t_eval)
    tangent  = this%evaluate_deriv(t_eval)

    ! Normalize tangent
    tangent_magnitude = sqrt(sum(tangent**2))
    if (tangent_magnitude <= eps) then
      write(*,'("extend_b_spline_curve: tangent magnitude is zero at endpoint! Abort!")')
      read(*,*)
      stop
    end if
    tangent_normalized = tangent / tangent_magnitude

    ! Determine number of new control points based on extension length and curve characteristics
    ! Use a more conservative approach: typically degree+1 to 2*degree control points for extension
    ! This prevents excessive knot/control point proliferation

    ! Use tangent magnitude at endpoint as approximation of curve speed
    ! arc_factor represents extension length in parameter space
    arc_factor = extend_length / max(eps, tangent_magnitude)

    ! Conservative formula based on degree, not on control point count
    ! For small extensions (arc_factor < 0.1 in param space), use minimum degree+1
    ! For larger extensions, scale up to 2*degree+1
    if (arc_factor < 0.1_rk) then
      num_new_cpoints = this%degree + 1
    else if (arc_factor < 0.5_rk) then
      num_new_cpoints = this%degree + 1 + ceiling(arc_factor * real(this%degree, rk) * 2.0_rk)
    else
      num_new_cpoints = 2 * this%degree + 1
    end if

    ! Cap at reasonable maximum (don't add more than half the original control points)
    num_new_cpoints = min(num_new_cpoints, max(2*this%degree+1, this%num_cpoints/2))

    ! Total dimensions
    ! Knot vector construction:
    ! - Remove end clamp from original (degree knots): leaves num_knots - degree
    ! - Add interior extension knots: num_new_cpoints - 1
    ! - Add new end clamp: order knots
    ! Total: (num_knots - degree) + (num_new_cpoints - 1) + order
    !      = num_knots - degree + num_new_cpoints - 1 + degree + 1
    !      = num_knots + num_new_cpoints
    num_total_cpoints = this%num_cpoints + num_new_cpoints
    num_total_knots   = this%num_knots + num_new_cpoints
    cpoint_rows = size(this%c_points, dim=1)

    ! Allocate new arrays
    allocate(new_knot_vector(num_total_knots))
    allocate(new_c_points(cpoint_rows, num_total_cpoints))
    allocate(temp_point(this%dimension))
    allocate(prev_point(this%dimension))

    ! Calculate parameter space extension length (approximate)
    extension_param_length = extend_length / max(eps, tangent_magnitude)
    total_param_length = 1.0_rk + extension_param_length

    ! Build extended knot vector and control points
    if (extend_at_start) then
      ! === EXTEND AT START ===

      ! Reverse tangent for start extension
      tangent_normalized = -tangent_normalized

      ! Knot vector structure:
      ! [p+1 knots at new start, interior extension knots, original knots without first p knots]
      ! New start clamp: order copies at new start value
      ! Interior extension knots: (num_new_cpoints - 1) knots
      ! Original (without start clamp): num_knots - degree knots

      ! Add clamped start: 'order' copies at the new start value
      k = 0
      do i = 1, this%order
        k = k + 1
        new_knot_vector(k) = -extension_param_length
      end do

      ! Add interior knots in extension region
      if (num_new_cpoints > 1) then
        knot_spacing = extension_param_length / real(num_new_cpoints, rk)
        do i = 1, num_new_cpoints - 1
          k = k + 1
          new_knot_vector(k) = -extension_param_length + real(i, rk) * knot_spacing
        end do
      end if

      ! Copy original knot vector, but skip the first 'degree' knots to reduce start multiplicity
      ! This keeps multiplicity = 1 at the junction (position 0)
      do i = this%order, this%num_knots
        k = k + 1
        new_knot_vector(k) = this%knot_vector(i)
      end do

      ! Extrapolate new control points backwards from start
      ! Use weighted linear extrapolation with decay to prevent oscillations
      prev_point = endpoint
      dist_sum = 0.0_rk
      dist_increment = extend_length / real(num_new_cpoints, rk)

      do i = num_new_cpoints, 1, -1
        weight_decay = real(num_new_cpoints - i + 1, rk) / real(num_new_cpoints, rk)
        weight_decay = weight_decay**1.5_rk  ! Slight quadratic decay for smoothness

        temp_point = prev_point + dist_increment * tangent_normalized * weight_decay
        new_c_points(1:this%dimension, i) = temp_point

        ! Handle rational case
        if (this%rational) then
          new_c_points(this%dimension + 1, i) = this%c_points(this%dimension + 1, 1)
        end if

        prev_point = temp_point
      end do

      ! Copy original control points
      new_c_points(:, num_new_cpoints + 1 : num_total_cpoints) = this%c_points

    else
      ! === EXTEND AT END ===

      ! Knot vector structure:
      ! [original knots without last p knots, interior extension knots, p+1 knots at new end]
      ! Original (without end clamp): num_knots - degree knots
      ! Interior extension knots: (num_new_cpoints - 1) knots
      ! New end clamp: degree knots (single knot counted once, plus degree-1 more = degree total)
      ! Total: (num_knots - degree) + (num_new_cpoints - 1) + degree = num_knots + num_new_cpoints - 1
      ! But we have num_total_knots = num_knots + num_new_cpoints - degree
      ! So: interior knots = num_new_cpoints - order + 1

      ! Copy original knot vector, but remove the last 'degree' knots to reduce end multiplicity
      ! This keeps multiplicity = 1 at the junction (position 1)
      new_knot_vector(1 : this%num_knots - this%degree) = &
        this%knot_vector(1 : this%num_knots - this%degree)

      ! Add interior knots in extension region
      ! Number of interior knots = num_new_cpoints - 1
      k = this%num_knots - this%degree
      if (num_new_cpoints > 1) then
        knot_spacing = extension_param_length / real(num_new_cpoints, rk)
        do i = 1, num_new_cpoints - 1
          k = k + 1
          new_knot_vector(k) = 1.0_rk + real(i, rk) * knot_spacing
        end do
      end if

      ! Add clamped end: 'order' copies of the final knot value
      do i = 1, this%order
        k = k + 1
        new_knot_vector(k) = 1.0_rk + extension_param_length
      end do

      ! Copy original control points
      new_c_points(:, 1 : this%num_cpoints) = this%c_points

      ! Extrapolate new control points forward from end
      prev_point = endpoint
      dist_sum = 0.0_rk
      dist_increment = extend_length / real(num_new_cpoints, rk)

      do i = 1, num_new_cpoints
        weight_decay = real(i, rk) / real(num_new_cpoints, rk)
        weight_decay = weight_decay**1.5_rk

        temp_point = prev_point + dist_increment * tangent_normalized * weight_decay
        new_c_points(1:this%dimension, this%num_cpoints + i) = temp_point

        ! Handle rational case
        if (this%rational) then
          new_c_points(this%dimension + 1, this%num_cpoints + i) = &
            this%c_points(this%dimension + 1, this%num_cpoints)
        end if

        prev_point = temp_point
      end do
    end if

    ! Re-parameterize knot vector to [0, 1]
    new_knot_vector = (new_knot_vector - new_knot_vector(1)) / &
                      (new_knot_vector(num_total_knots) - new_knot_vector(1))

    ! Build the extended curve
    extended_curve%shape_type   = this%shape_type
    extended_curve%rational     = this%rational
    extended_curve%fo_end_deriv = .false.
    extended_curve%dimension    = this%dimension
    extended_curve%degree       = this%degree
    extended_curve%order        = this%order
    extended_curve%num_knots    = num_total_knots
    extended_curve%num_cpoints  = num_total_cpoints

    allocate(extended_curve%knot_vector(num_total_knots))
    allocate(extended_curve%c_points(cpoint_rows, num_total_cpoints))
    allocate(extended_curve%parameter_list(num_total_cpoints))

    extended_curve%knot_vector = new_knot_vector
    extended_curve%c_points    = new_c_points
    extended_curve%parameter_list = extended_curve%get_greville()

    ! Clean up
    deallocate(new_knot_vector)
    deallocate(new_c_points)
    deallocate(temp_point)
    deallocate(prev_point)

    return
  end function extend_b_spline_curve

end module FLIES_core_curve
