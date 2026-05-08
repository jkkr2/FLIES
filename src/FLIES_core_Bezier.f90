module FLIES_core_Bezier
  use FLIES_precision, only : rk
  use FLIES_core     , only : shape_class
  implicit none

  private

  type, public, extends(shape_class) :: Bezier_curve
    integer               :: degree      = 0
    integer               :: order       = 0
    integer               :: num_cpoints = 0
    real(rk), allocatable :: parameter_list(:)
    real(rk), allocatable :: c_points(:,:)
    real(rk), allocatable :: deriv_s(:)
    real(rk), allocatable :: deriv_e(:)
  contains
    procedure, pass(this) :: initialize_Bezier_curve
    procedure, pass(this) :: calculate_control_points   => calculate_control_points_Bezier_curve
    procedure, pass(this) :: build_set_linear_equations => build_set_linear_equations_Bezier_curve
    procedure, pass(this) :: set_control_points         => set_control_points_Bezier
    procedure, pass(this) :: calc_point_on_curve        => calc_point_on_curve_deCasteljau
    procedure, pass(this) :: calc_point_on_curve_Bernstein
    procedure, pass(this) :: calc_1stderiv              => calc_1stderiv_on_curve_Bernstein
  end type Bezier_curve

contains

  subroutine initialize_Bezier_curve(this, rational, fo_end_deriv, curve_point_list)
    implicit none
    class(Bezier_curve), intent(out)           :: this
    logical            , intent(in)            :: rational
    logical            , intent(in), optional  :: fo_end_deriv
    real(rk)           , intent(in)            :: curve_point_list(:,:)

    integer :: add_c_points

    this%rational = rational
    this%dimension = size(curve_point_list,1)

    this%fo_end_deriv = .false.
    add_c_points = 0
    if (present(fo_end_deriv)) then
      if (fo_end_deriv) then
        this%fo_end_deriv = .true.
        add_c_points = 2
      end if
    end if

    this%num_cpoints = size(curve_point_list,2)+add_c_points
    this%degree = this%num_cpoints-1
    this%order  = this%degree+1
    this%shape_type = 1

    return
  end subroutine initialize_Bezier_curve

  subroutine calculate_control_points_Bezier_curve(this, curve_point_list, method, deriv_s, deriv_e)
    use FLIES_parameterize, only : parameterize_curve_points
    use FLIES_aux_solve   , only : solve_linear_equation
    implicit none
    class(Bezier_curve), intent(inout)         :: this
    real(rk)           , intent(in)            :: curve_point_list(:,:)
    character(len=*)   , intent(in), optional  :: method
    real(rk)           , intent(in), optional  :: deriv_s(:)
    real(rk)           , intent(in), optional  :: deriv_e(:)

    integer               :: i
    real(rk), allocatable :: rhs(:,:)
    real(rk), allocatable :: matrix(:,:)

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

    if(present(method)) then
      this%parameter_list = parameterize_curve_points(curve_point_list,method)
    else
      this%parameter_list = parameterize_curve_points(curve_point_list)
    end if

    call this%build_set_linear_equations(matrix)

    associate(i_dim => this%dimension)
    allocate(rhs(this%num_cpoints,i_dim))
    if(this%fo_end_deriv) then
      rhs(                 1,1:i_dim) = curve_point_list(1:i_dim,1)
      rhs(                 2,1:i_dim) = this%deriv_s(1:i_dim)/real(this%degree,rk)
      rhs(this%num_cpoints-1,1:i_dim) = this%deriv_e(1:i_dim)/real(this%degree,rk)
      rhs(this%num_cpoints  ,1:i_dim) = curve_point_list(1:i_dim,size(curve_point_list,dim=2))
      do i = 3, this%num_cpoints-2
        rhs(i,1:i_dim) = curve_point_list(1:i_dim,i-1)
      end do
    else
      do i = 1, this%num_cpoints
        rhs(i,1:i_dim) = curve_point_list(1:i_dim,i)
      end do
    end if

    call solve_linear_equation(matrix,b2=rhs)

    allocate(this%c_points(this%dimension,this%num_cpoints))
    do i = 1, this%num_cpoints
      this%c_points(1:i_dim,i) = rhs(i,1:i_dim)
    end do
    end associate

    deallocate(matrix)
    deallocate(rhs)

    return
  end subroutine calculate_control_points_Bezier_curve

  subroutine build_set_linear_equations_Bezier_curve(this,matrix)
    use FLIES_core_basis_functions, only : allBernstein
    implicit none
    class(Bezier_curve)  , intent(in)              :: this
    real(rk), allocatable, intent(out)             :: matrix(:,:)

    integer :: i
    integer :: dim_matrix
    integer :: k_start, k_end, i_offset

    dim_matrix = this%num_cpoints
    allocate(matrix(dim_matrix,dim_matrix))
    matrix = 0.0_rk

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

    do i = k_start, k_end
      matrix(i,:) = allBernstein(this%degree,this%parameter_list(i+i_offset))
    end do

    return
  end subroutine build_set_linear_equations_Bezier_curve

  subroutine set_control_points_Bezier(this, control_point_list)
    implicit none
    class(Bezier_curve), intent(inout) :: this
    real(rk)           , intent(in)    :: control_point_list(:,:)

    if (this%dimension /= size(control_point_list,1)) then
      write(*,'("Error from setting control points: ",/,"dimension of initialized data and current data does not match! Abort with key!")')
      write(*,'("initialized dimension:",i4)') this%dimension
      write(*,'("point list  dimension:",i4)') size(control_point_list,1)
      stop 'non-matching dimensions'
    end if
    if (this%num_cpoints /= size(control_point_list,2)) then
      write(*,'("Error from setting control points: ",/,"number of initialized points and current point list does not match! Abort with key!")')
      stop 'non-matching number of points'
    end if

    allocate(this%c_points(this%dimension,this%num_cpoints))
    this%c_points(1:this%dimension,1:this%num_cpoints) = control_point_list(1:this%dimension,1:this%num_cpoints)

    return
  end subroutine set_control_points_Bezier

  pure function calc_point_on_curve_deCasteljau(this, para) result(point_on_curve)
    implicit none
    class(Bezier_curve), intent(in) :: this
    real(rk)           , intent(in) :: para
    real(rk)                        :: point_on_curve(this%dimension)

    integer               :: i, k
    real(rk), allocatable :: temp_c_points(:,:)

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

  function calc_point_on_curve_Bernstein(this, para) result(point_on_curve)
    use FLIES_core_basis_functions, only : allBernstein
    implicit none
    class(Bezier_curve), intent(in) :: this
    real(rk)           , intent(in) :: para
    real(rk)                        :: point_on_curve(this%dimension)

    integer  :: k
    real(rk) :: BernsteinPolinomials(this%order)

    BernsteinPolinomials = allBernstein(this%degree,para)
    point_on_curve = 0.0_rk
    do k = 1, this%order
      point_on_curve = point_on_curve + BernsteinPolinomials(k) * this%c_points(:,k)
    end do

    return
  end function calc_point_on_curve_Bernstein

  function calc_1stderiv_on_curve_Bernstein(this, para) result(deriv_on_curve)
    use FLIES_core_basis_functions, only : Bernstein
    implicit none
    class(Bezier_curve), intent(in) :: this
    real(rk)           , intent(in) :: para
    real(rk)                        :: deriv_on_curve(this%dimension)

    integer  :: k
    real(rk) :: BernsteinPolinomials(this%degree)

    do k = 1, this%degree
      BernsteinPolinomials(k) = Bernstein(k-1,this%degree-1,para)
    end do

    deriv_on_curve = 0.0_rk
    do k = 1, this%degree
      deriv_on_curve = deriv_on_curve + BernsteinPolinomials(k) * (this%c_points(:,k+1) - this%c_points(:,k))
    end do
    deriv_on_curve = this%degree * deriv_on_curve

    return
  end function calc_1stderiv_on_curve_Bernstein

end module FLIES_core_Bezier
