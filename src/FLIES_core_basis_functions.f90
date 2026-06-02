!
!####################################################################################################
!>@brief Part of FLIES_core module contains the basis functions for Bezier and B-splines.
!!@author  Johannes Rieke
!!@version 0.2
!!@date    02.10.2018
!!@remark  Moved from FLIES_core into separate module and further changed interface to non OO, because
!!         curve, surface and higher dimensional shapes use the same basis.
!!@todo    Add Bernstein polynoms for Bezier shapes.
!####################################################################################################
module FLIES_core_basis_functions
  use FLIES_precision, only: rk
  implicit none

  private

  !> B-spline related routines
  public :: calc_all_basis_functions
  public :: calc_all_basis_functions_der
  !public :: BasisFunctionOne
  public :: BasisFunctionAllFI
  public :: BasisFunctionAllFO
  public :: BasisFunctionDerAllFO
  public :: BasisFunctionDer2AllFO

  !> Bezier related routines
  public :: calc_all_Bernstein_functions
  public :: Bernstein, allBernstein



  !####################################################################################################
  !>@brief This is the public type for storing all basis functions discrete values for visualization and
  !!       control of algorithms.
  !!@author Johannes Rieke
  !!@version 0.2
  !!@date 27.08.2017
  !!@todo Should be private later, for now more easy to use like this.
  !####################################################################################################
  type, public :: bas_func_t                          !< basis function storage array
    integer              , public :: resolution       !< number of parameters
    real(rk), allocatable, public :: para_data(:)     !< the parameter values
    real(rk), allocatable, public :: bas_func(:,:,:)  !< basis function data,
                                                      !! first  index -> data,
                                                      !! second index -> 1==base function N_{1,j}, 2==base function N_{2,j}
                                                      !! third  index -> order or nth derivative
  end type bas_func_t


  contains

  !####################################################################################################
  !>@brief Calculates all basis functions from 1st to maximum order for a corresponding knot vector.
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 14.10.2017
  !####################################################################################################
  function calc_all_basis_functions(order, knot_vector, resolution_in) result(basis_functions)
    use FLIES_precision, only: rk
    implicit none
    ! parameter
    integer                      , intent(in   ) :: order             !< highest order of basis function
    real(rk)                     , intent(in   ) :: knot_vector(:)    !< vector containing the knots
    integer         , optional   , intent(in   ) :: resolution_in     !< number of parameter values, at
                                                                      !! which the basis function are computed

    type(bas_func_t)                             :: basis_functions   !< basis functions from 1st to nth order
    ! locals
    integer               :: num_knots         !< number of knots
    integer               :: i, i_order, i_knot
    integer               :: resolution
    integer, parameter    :: resolution_default = 200
    ! ----------------------------------------------------------------------------------------------
    ! *** get number of knots
    num_knots = size(knot_vector,dim=1)

    ! *** calculate parameter data
    if (present(resolution_in)) then
      resolution = resolution_in
    else
      resolution = resolution_default
    end if

    ! *** allocate result array
    basis_functions%resolution = resolution
    allocate(basis_functions%para_data(resolution))
    allocate(basis_functions%bas_func(resolution,num_knots,order))
    basis_functions%bas_func = 0.0_rk

    ! *** calculate equidistant parameter values [0...1]
    do i = 1, resolution
      basis_functions%para_data(i) = real(i-1,rk)/real(resolution-1,rk)
    end do


    ! *** calculate the non-zero basis functions
    do i = 1, resolution
      do i_knot = 1, num_knots-order
        do i_order = 1, order
          basis_functions%bas_func(i,i_knot,i_order) = BasisFunctionOne(i_order-1, knot_vector, i_knot, basis_functions%para_data(i))
        end do
      end do
    end do

    return

  end function calc_all_basis_functions


  !####################################################################################################
  !>@brief Calculates all basis functions at highest order and the nth derivatives for a corresponding knot vector.
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    16.03.2021
  !####################################################################################################
  function calc_all_basis_functions_der(order, knot_vector, kth_deriv, resolution_in) result(basis_functions)
    use FLIES_precision, only: rk
    implicit none
    ! parameter
    integer                      , intent(in   ) :: order             !< highest order of basis function
    real(rk)                     , intent(in   ) :: knot_vector(:)    !< vector containing the knots
    integer                      , intent(in   ) :: kth_deriv         !< number of derivatives [0,n]
    integer         , optional   , intent(in   ) :: resolution_in     !< number of parameter values, at
                                                                      !! which the basis function are computed

    type(bas_func_t)                             :: basis_functions   !< basis functions from 1st to nth order
    ! locals
    integer               :: num_knots         !< number of knots
    integer               :: i, i_order, i_knot
    integer               :: resolution
    integer, parameter    :: resolution_default = 200
    ! ----------------------------------------------------------------------------------------------
    ! *** get number of knots
    num_knots = size(knot_vector,dim=1)

    ! *** calculate parameter data
    if (present(resolution_in)) then
      resolution = resolution_in
    else
      resolution = resolution_default
    end if

    ! *** allocate result array
    basis_functions%resolution = resolution
    allocate(basis_functions%para_data(resolution))
    allocate(basis_functions%bas_func(resolution,num_knots,kth_deriv+1))
    basis_functions%bas_func = 0.0_rk

    ! *** calculate equidistant parameter values [0...1]
    do i = 1, resolution
      basis_functions%para_data(i) = real(i-1,rk)/real(resolution-1,rk)
    end do


    ! *** calculate the non-zero basis functions
    do i = 1, resolution
      do i_knot = 1, num_knots-order
        basis_functions%bas_func(i,i_knot,1:kth_deriv+1) = DerBasisFunctionOne(order-1, knot_vector, i_knot, basis_functions%para_data(i), kth_deriv)
      end do
    end do

    return

  end function calc_all_basis_functions_der


  !####################################################################################################
  !>@brief Calculates the non-vanishing basis function \f$N_{i,j}\f$ for a given parameter at given order.
  !!       Based on routines from Carl de Boor and Piegl @cite Piegl1997.<br>
  !!              i = knot span index <br>
  !!              j = order
  !! basis function = \f$N_{i,j}\f$
  !!
  !!@author  Johannes Rieke
  !!@version 0.3
  !!@date    16.03.2021
  !####################################################################################################
  pure function BasisFunctionOne(degree, knot_vector, knot_index, para) result(BasFunc)
    use FLIES_precision, only: rk, eps
    implicit none

    ! parameter
    integer , intent(in)   :: degree         !< degree = order -1 of B-spline basis function, which should be computed
    real(rk), intent(in)   :: knot_vector(:) !< vector containing the knots
    integer , intent(in)   :: knot_index     !< index i for knot span
    real(rk), intent(in)   :: para           !< dimensionless parameter value [0...1]

    real(rk)               :: BasFunc        !< value of the basis function at para

    ! locals
    integer                :: num_knots
    integer                :: j, k
    integer                :: order          ! degree = order-1
    real(rk)               :: knv_left, knv_right
    real(rk)               :: BasFunc_prev, temp
    real(rk), allocatable  :: BasFuncTemp(:)
    ! ----------------------------------------------------------------------------------------------
    order     = degree + 1
    BasFunc   = 0.0_rk
    num_knots = size(knot_vector,dim=1)

    ! *** knot index have to be lower than num_knots-order
    if (knot_index .gt. num_knots-order) then
      return
    end if

    ! *** Special cases
    if ( (knot_index .eq. 1                  .and. abs(para - knot_vector(1        )) .le. eps) .or. &
    &    (knot_index .eq. num_knots-degree-1 .and. abs(para - knot_vector(num_knots)) .le. eps)      ) then
      BasFunc = 1.0_rk
      return
    end if

    !> *** One local property of basis functions is, that they are zero, if parameter value lies out of the interval
    !!     of the knot vector.
    if (para .lt. knot_vector(knot_index      ) .or. &
    &   para .gt. knot_vector(knot_index+order)      ) then
      return
    end if

    ! *** initialize 1st order functions -> N_{i,1}
    allocate(BasFuncTemp(order))
    do j = 1, order
      if ( para .ge. knot_vector(knot_index+j-1) .and. para .lt. knot_vector(knot_index+j) ) then
        BasFuncTemp(j) = 1.0_rk
      else if ( abs(para - knot_vector(knot_index+j)) <= eps .and.  knot_index == num_knots-order .and. j == 1) then
        BasFuncTemp(j) = 1.0_rk
      else
        BasFuncTemp(j) = 0.0_rk
      end if
    end do

    ! *** calculate triangular table -> N_{i:i+degree,1:degree}
    triangle: do k = 2, order
      if (abs(BasFuncTemp(1)) .lt. eps ) then
        BasFunc_prev = 0.0_rk
      else
        !if N_{i,0} > 0 -> N_{i,1} = (u-u_i)/(u_ip-u_i) * N_{i,0}
        BasFunc_prev = ( (para                        - knot_vector(knot_index)) /  &
        &                (knot_vector(knot_index+k-1) - knot_vector(knot_index)) )  * BasFuncTemp(1)
      end if

      do j = 1, order-k+1
        knv_left  = knot_vector(knot_index+j    )
        knv_right = knot_vector(knot_index+j+k-1)
        if (abs(BasFuncTemp(j+1)) .lt. eps) then  ! if N_{i+1,degree-k} = 0 -> N_{i+1,degree-k+1} = 0
          BasFuncTemp(j) = BasFunc_prev
          BasFunc_prev   = 0.0_rk
        else
          temp           = BasFuncTemp(j+1)/ (knv_right-knv_left)
          BasFuncTemp(j) = BasFunc_prev + (knv_right-para         ) * temp
          BasFunc_prev   =                (          para-knv_left) * temp
        end if
      end do

    end do triangle

    ! *** save value
    BasFunc = BasFuncTemp(1)

    deallocate(BasFuncTemp)
    return

  end function BasisFunctionOne


  !####################################################################################################
  !>@brief Calculates the non-vanishing basis function \f$N_{i,j}\f$ for a given parameter at given order
  !!       for 0th to kth derivative. Similar to algorithmus A2.5 page 76 @cite Piegl1997.<br>
  !!              i = knot span index <br>
  !!              j = order
  !! basis function = \f$N^(k)_{i,j}\f$
  !!
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    13.03.2021
  !!@todo    Make checks and make plots analogue to calc_all_basis_functions
  !####################################################################################################
  function DerBasisFunctionOne(degree, knot_vector, knot_index, para, kth_deriv) result(DerBasFunc)
  !pure function DerBasisFunctionOne(degree, knot_vector, knot_index, para, kth_deriv) result(DerBasFunc)
    use FLIES_precision, only: rk, eps
    implicit none

    ! parameter
    integer , intent(in)   :: degree         !< degree = order -1 order of B-spline basis function, which should be computed
    real(rk), intent(in)   :: knot_vector(:) !< vector containing the knots
    integer , intent(in)   :: knot_index     !< index i for knot span (has to be computed with find span routine)
    real(rk), intent(in)   :: para           !< dimensionless parameter value [0...1]
    integer , intent(in)   :: kth_deriv      !< highest degree of derivative to compute k = [0,...]

    real(rk)               :: DerBasFunc(kth_deriv+1)  !< value of the basis functions at para from 0th to kth derivative

    ! locals
    integer                :: num_knots
    integer                :: j, jj, k
    integer                :: order  ! degree = order-1
    real(rk)               :: knv_left, knv_right
    real(rk)               :: BasFunc_prev, temp
    real(rk), allocatable  :: BasFuncTemp(:,:)
    real(rk), allocatable  :: DerBasFuncTemp(:)
    ! ----------------------------------------------------------------------------------------------
    order      = degree + 1
    DerBasFunc = 0.0_rk
    num_knots  = size(knot_vector,dim=1)

    ! *** knot index have to be lower than num_knots-order
    if (knot_index .gt. num_knots-order) then
      return
    end if

    if (abs(para-1.0_rk) <= eps .and. knot_index == 7) then
      write(*,*) para
      continue
    end if

    ! *** Special cases (maybe not valid for derivatives)
!    if ( (knot_index .eq. 1                  .and. abs(para - knot_vector(1        )) .le. eps) .or. &
!    &    (knot_index .eq. num_knots-degree-1 .and. abs(para - knot_vector(num_knots)) .le. eps)      ) then
!      DerBasFunc = 1.0_rk
!      return
!    end if

    !> *** One local property of basis functions is, that they are zero, if parameter value lies out of the interval
    !!     of the knot vector.
    if (para .lt. knot_vector(knot_index      ) .or. &
    &   para .gt. knot_vector(knot_index+order)      ) then
      return
    end if

    ! *** initialize 1st order functions -> N_{i,1}
    allocate(BasFuncTemp(order,order))
    do j = 1, order
      if ( para >= knot_vector(knot_index+j-1) .and. para < knot_vector(knot_index+j) ) then
        BasFuncTemp(j,1) = 1.0_rk
      else if ( abs(para - knot_vector(knot_index+j)) <= eps .and.  knot_index == num_knots-order .and. j == 1) then
        BasFuncTemp(j,1) = 1.0_rk
      else
        BasFuncTemp(j,1) = 0.0_rk
      end if
    end do

    ! *** calculate full triangular table -> N_{1:order,1:order}
    triangle: do k = 2, order
      if (abs(BasFuncTemp(1, k-1)) .lt. eps ) then
        BasFunc_prev = 0.0_rk
      else
        !if N_{i,0} > 0 -> N_{i,1} = (u-u_i)/(u_ip-u_i) * N_{i,0}
        BasFunc_prev = ( (para                        - knot_vector(knot_index)) /  &
        &                (knot_vector(knot_index+k-1) - knot_vector(knot_index)) )  * BasFuncTemp(1, k-1)
      end if

      do j = 1, order-k+1
        knv_left  = knot_vector(knot_index+j    )
        knv_right = knot_vector(knot_index+j+k-1)
        if (abs(BasFuncTemp(j+1,k-1)) .lt. eps) then  ! if N_{i+1,degree-k} == 0 -> N_{i+1,degree-k+1} = 0
          BasFuncTemp(j,k) = BasFunc_prev
          BasFunc_prev     = 0.0_rk
        else
          temp             = BasFuncTemp(j+1,k-1)/ (knv_right-knv_left)
          BasFuncTemp(j,k) = BasFunc_prev + (knv_right-para         ) * temp
          BasFunc_prev     =                (          para-knv_left) * temp
        end if
      end do

    end do triangle

    ! *** save value
    DerBasFunc(1) = BasFuncTemp(1,order)

    ! *** now compute the derivatives of the basis functions
    ! k == 2 is the 1th derivative
    allocate(DerBasFuncTemp(kth_deriv+1))
    derivatives: do k = 2, kth_deriv+1
      ! get the appropriate column in the basis function triangle
      DerBasFuncTemp(1:k) = BasFuncTemp(1:k,order-k+1)

      ! compute the derivative of the remaining triangle to tip
      do jj = 2, k
        if (abs(DerBasFuncTemp(1)) < eps) then
          BasFunc_prev = 0.0_rk
        else                                          !knot_index+order-k+1+jj-1
          BasFunc_prev = DerBasFuncTemp(1)/ (knot_vector(knot_index+order-k+jj) - knot_vector(knot_index))
        end if

        !do j = 1, k-jj
        do j = 1, k-jj-1
          knv_left  = knot_vector(knot_index+j           )
          knv_right = knot_vector(knot_index+j+order+jj-1)
          if (abs(DerBasFuncTemp(j+1)) .lt. eps) then
            DerBasFuncTemp(j) = real(order-k+jj,rk) * BasFunc_prev
            BasFunc_prev      = 0.0_rk
          else
            temp              = DerBasFuncTemp(j+1)/ (knv_right-knv_left)
            DerBasFuncTemp(j) = real(order-k+jj,rk) * (BasFunc_prev-temp)
            BasFunc_prev      = temp
          end if
        end do

      end do

      ! save tip of the triangular aka derivative of needed order
      DerBasFunc(k) = DerBasFuncTemp(1)

    end do derivatives

    deallocate(BasFuncTemp)
    deallocate(DerBasFuncTemp)
    return

  end function DerBasisFunctionOne

  !####################################################################################################
  !>@brief Calculates the non-vanishing basis functions \f$ N_{i,j}(para) \f$ for a given, fixed
  !!       knot span index i and a given parameter para at given degree j similar to Piegl @cite Piegl1997
  !!       algorithm A2.2 on p. 70. <br>
  !! basis functions = \f$ N_{i,j}(para) \f$ <br>
  !!              i = knot span index <br>
  !!              j = degree <br>
  !!       This version gives all basis functions for a fix span index i for order = 1 up to order: <br>
  !!       e.g.: \f$ N_{i=4,j=1...4} \f$ for span = 4 and order = 1...4
  !!
  !!@author  Johannes Rieke
  !!@version 0.2
  !!@date    18.11.2020
  !!@remark BE CAREFUL A2.2 leaves order fixed. Here, in the inner loop N[r] has to be a copy of N[j].
  !####################################################################################################
  pure function BasisFunctionAllFI(degree, knot_vector, knot_index, para) result(BasFuncAll)
    use FLIES_precision, only: rk
    implicit none
    ! parameter
    integer , intent(in)  :: degree         !< degree = order -1
    real(rk), intent(in)  :: knot_vector(:) !< vector containing the knots
    integer , intent(in)  :: knot_index     !< the current knot index for para
    real(rk), intent(in)  :: para           !< the current parameter value

    real(rk), allocatable :: BasFuncAll(:)  !< array of basis function from 1st to max order
    ! locals
    integer               :: j, jj
    real(rk)              :: BasFunc_prev, temp
    real(rk)              :: knv_left(degree), knv_right(degree)
    real(rk)              :: BasFuncCp(degree+1)
    ! ----------------------------------------------------------------------------------------------
    allocate(BasFuncAll(degree+1))
    BasFuncAll    = 0.0_rk
    BasFuncAll(1) = 1.0_rk
    BasFuncCp     = BasFuncAll
    knv_right     = 0.0_rk
    knv_left      = 0.0_rk

    do j = 1, degree
      knv_left (j) = para - knot_vector(knot_index+1-j)
      knv_right(j) =        knot_vector(knot_index+j  ) - para
      BasFunc_prev = 0.0_rk
      do jj = 1, j
        temp          = BasFuncCp(jj)/(knv_right(jj)+knv_left(j-jj+1))
        BasFuncCp(jj) = BasFunc_prev + knv_right(jj)*temp
        BasFunc_prev  = knv_left(j-jj+1)*temp
      end do
      BasFuncAll(j+1) = BasFunc_prev
      BasFuncCp       = BasFuncAll
    end do

    return

  end function BasisFunctionAllFI


  !####################################################################################################
  !>@brief Calculates the non-vanishing basis functions \f$ N_{i,j}(para) \f$ for a given
  !!       knot span index i and a given parameter para at given, fixed degree j (i.e. order) according to Piegl @cite Piegl1997
  !!       algorithm A2.2 on p. 70. <br>
  !! basis functions = \f$ N_{i,j}(para) \f$ <br>
  !!              i = knot span index <br>
  !!              j = degree <br>
  !!       This version gives all basis functions for a span index i-order up to i for the defined order of the
  !!       B-spline: <br>
  !!       e.g.: \f$ N_{i=1...4,j=4} \f$ for span = 1...4 and order = 4
  !!
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    18.11.2020
  !!@remark BE CAREFUL A2.2 leaves order fixed.
  !####################################################################################################
  pure function BasisFunctionAllFO(degree, knot_vector, knot_index, para) result(BasFuncAll)
    use FLIES_precision, only: rk
    implicit none
    ! parameter
    integer , intent(in)  :: degree         !< degree = order -1
    real(rk), intent(in)  :: knot_vector(:) !< vector containing the knots
    integer , intent(in)  :: knot_index     !< the current knot index for para
    real(rk), intent(in)  :: para           !< the current parameter value

    real(rk), allocatable :: BasFuncAll(:)  !< array of basis function from 1st to max order
    ! locals
    integer               :: j, jj
    real(rk)              :: BasFunc_prev, temp
    real(rk)              :: knv_left(degree), knv_right(degree)
    ! ----------------------------------------------------------------------------------------------
    allocate(BasFuncAll(degree+1))
    BasFuncAll    = 0.0_rk
    BasFuncAll(1) = 1.0_rk
    knv_right     = 0.0_rk
    knv_left      = 0.0_rk

    do j = 1, degree
      knv_left (j) = para - knot_vector(knot_index+1-j)
      knv_right(j) =        knot_vector(knot_index+j  ) - para
      BasFunc_prev = 0.0_rk
      do jj = 1, j
        temp           = BasFuncAll(jj)/(knv_right(jj)+knv_left(j-jj+1))
        BasFuncAll(jj) = BasFunc_prev + knv_right(jj)*temp
        BasFunc_prev   = knv_left(j-jj+1)*temp
      end do
      BasFuncAll(j+1) = BasFunc_prev
    end do

    return

  end function BasisFunctionAllFO


  !####################################################################################################
  !>@brief Calculates the first derivatives of the non-vanishing basis functions
  !!       \f$ \frac{d}{du} N_{i,p}(para) \f$ at a given knot span index and parameter
  !!       according to the B-spline recurrence derivative formula (Piegl @cite Piegl1997 Eq. A2.3):<br>
  !!       \f$ N'_{i,p}(u) = \frac{p}{u_{i+p}-u_i} N_{i,p-1}(u) - \frac{p}{u_{i+p+1}-u_{i+1}} N_{i+1,p-1}(u) \f$
  !!
  !! Returns the \f$p+1\f$ non-vanishing first derivatives at span \c knot_index:<br>
  !! \f$ \frac{d}{du} N_{knot\_index-degree+l-1,\,degree} \f$ for \f$ l = 1,\ldots,degree+1 \f$
  !!
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    2025
  !####################################################################################################
  pure function BasisFunctionDerAllFO(degree, knot_vector, knot_index, para) result(BasFuncDerAll)
    use FLIES_precision, only: rk, eps
    implicit none
    ! parameter
    integer , intent(in)  :: degree          !< degree p of the B-spline
    real(rk), intent(in)  :: knot_vector(:)  !< knot vector
    integer , intent(in)  :: knot_index      !< current knot span index
    real(rk), intent(in)  :: para            !< parameter value

    real(rk), allocatable :: BasFuncDerAll(:) !< first derivatives of non-vanishing basis functions, size = degree+1

    ! locals
    integer  :: l
    real(rk) :: BasFuncLower(max(degree,1))  !< N_{knot_index-degree+l, degree-1} for l=1..degree
    real(rk) :: denom
    ! ----------------------------------------------------------------------------------------------
    allocate(BasFuncDerAll(degree+1))
    BasFuncDerAll = 0.0_rk

    if (degree == 0) return

    !> Evaluate the degree-1 non-vanishing basis functions at same span.
    !! BasisFunctionAllFO(degree-1,...) gives:
    !! BasFuncLower(l) = N_{knot_index-degree+l, degree-1}  for l = 1..degree
    BasFuncLower(1:degree) = BasisFunctionAllFO(degree-1, knot_vector, knot_index, para)

    !> Apply derivative recurrence for l = 1..degree+1.
    !! N'_{knot_index-degree+l-1, degree} =
    !!     degree / (u_{knot_index+l-1} - u_{knot_index-degree+l-1}) * N_{knot_index-degree+l-1, degree-1}
    !!   - degree / (u_{knot_index+l}   - u_{knot_index-degree+l}  ) * N_{knot_index-degree+l,   degree-1}
    !! where N_{knot_index-degree, degree-1} = 0  (l=1, left term)
    !!   and N_{knot_index+1,      degree-1} = 0  (l=degree+1, right term)
    do l = 1, degree+1
      ! left term: p/(u_{k+l-1} - u_{k-p+l-1}) * N_{k-p+l-1, p-1}
      if (l > 1) then
        denom = knot_vector(knot_index+l-1) - knot_vector(knot_index-degree+l-1)
        if (abs(denom) > eps) &
          BasFuncDerAll(l) = BasFuncDerAll(l) + real(degree,rk)/denom * BasFuncLower(l-1)
      end if
      ! right term: -p/(u_{k+l} - u_{k-p+l}) * N_{k-p+l, p-1}
      if (l <= degree) then
        denom = knot_vector(knot_index+l) - knot_vector(knot_index-degree+l)
        if (abs(denom) > eps) &
          BasFuncDerAll(l) = BasFuncDerAll(l) - real(degree,rk)/denom * BasFuncLower(l)
      end if
    end do

    return

  end function BasisFunctionDerAllFO

  !####################################################################################################
  !>@brief Calculates the second derivatives of the non-vanishing basis functions
  !!       \f$ \frac{d^2}{du^2} N_{i,p}(para) \f$ at a given knot span index and parameter.
  !!
  !! Applies the first-derivative recurrence (Piegl A2.3) a second time to the output of
  !! BasisFunctionDerAllFO(degree-1,...), giving quadratic-convergence information for
  !! Newton refinement in surface-plane intersection.
  !!
  !!@author  Johannes Rieke
  !####################################################################################################
  pure function BasisFunctionDer2AllFO(degree, knot_vector, knot_index, para) result(BasFuncDer2All)
    use FLIES_precision, only: rk, eps
    implicit none
    integer , intent(in)  :: degree
    real(rk), intent(in)  :: knot_vector(:)
    integer , intent(in)  :: knot_index
    real(rk), intent(in)  :: para
    real(rk), allocatable :: BasFuncDer2All(:)
    ! locals
    real(rk) :: BasFuncLower(max(degree, 1))   ! first-deriv basis at degree-1
    real(rk) :: denom
    integer  :: l

    allocate(BasFuncDer2All(degree+1))
    BasFuncDer2All = 0.0_rk

    if (degree < 2) return

    ! First-derivative non-vanishing basis at degree-1
    BasFuncLower(1:degree) = BasisFunctionDerAllFO(degree-1, knot_vector, knot_index, para)

    ! Apply derivative recurrence once more: same formula as BasisFunctionDerAllFO
    ! but using the degree-1 derivative basis in place of the degree-1 primal basis
    do l = 1, degree+1
      if (l > 1) then
        denom = knot_vector(knot_index+l-1) - knot_vector(knot_index-degree+l-1)
        if (abs(denom) > eps) &
          BasFuncDer2All(l) = BasFuncDer2All(l) + real(degree,rk)/denom * BasFuncLower(l-1)
      end if
      if (l <= degree) then
        denom = knot_vector(knot_index+l) - knot_vector(knot_index-degree+l)
        if (abs(denom) > eps) &
          BasFuncDer2All(l) = BasFuncDer2All(l) - real(degree,rk)/denom * BasFuncLower(l)
      end if
    end do

    return

  end function BasisFunctionDer2AllFO


  ! ----- BEZIER -------------

  !##############################################################################
  !>@brief  Calculates the Bernstein polynomials of nth degree for parameter u [0,1],
  !!        at corresponding i. Numerically unsave version due to integer overflow
  !!        at factorial calculation. This version should be avoided!
  !!@date   31.09.2018
  !!@author JRieke
  !##############################################################################
  elemental function Bernstein_direct(i_index,degree,para)
    use FLIES_precision, only: rk
    use FLIES_aux_math , only: factorial
    implicit none

    ! parameter
    integer , intent(in) :: i_index           !< index in interval [0,n]
    integer , intent(in) :: degree            !< actual degree n of Bernstein polynomial
    real(rk), intent(in) :: para              !< parameter value have to be in interval [0,1]
    real(rk)             :: Bernstein_direct  !< the function value of the Bernstein polynomial at i and u for degree n

    ! locals
    real(rk)             :: binominal

    !
    binominal = real(factorial(degree),rk) / real((factorial(i_index)*factorial(degree-i_index)),rk)

    !
    Bernstein_direct = binominal * para**i_index * (1.0_rk-para)**(degree-i_index)

    return

  end function Bernstein_direct

  !##############################################################################
  !>@brief  Calculates the Bernstein polynomials of nth degree for parameter u [0,1],
  !!        at corresponding i. Algorithm A1.2 'The NURBS Book' page 20
  !!@date   31.09.2018
  !!@author JRieke
  !##############################################################################
  pure elemental function Bernstein(i_index,degree,para)
    use FLIES_precision, only: rk
    implicit none

    ! parameter
    integer , intent(in) :: i_index    !< index in interval [0,n]
    integer , intent(in) :: degree     !< actual degree n of Bernstein polynomial
    real(rk), intent(in) :: para       !< parameter value have to be in interval [0,1]
    real(rk)             :: Bernstein  !< the function value of the Bernstein polynomial at i and u for degree n

    ! locals
    integer               :: j, k
    real(rk), allocatable :: temp(:)
    real(rk)              :: para_1

    !
    allocate(temp(0:degree))
    temp                 = 0.0_rk
    temp(degree-i_index) = 1.0_rk

    para_1 = 1.0_rk - para

    do k = 1, degree
        do j = degree, k, -1
            temp(j) = para_1 * temp(j) + para * temp(j-1)
        end do
    end do

    !
    Bernstein = temp(degree)
    deallocate(temp)

    return

  end function Bernstein

  !##############################################################################
  !>@brief  Calculates all Bernstein polynomials of nth degree for parameter u [0,1].
  !!        Algorithm A1.3 'The NURBS Book' page 20/21
  !!@date   04.10.2018
  !!@author JRieke
  !##############################################################################
  pure function allBernstein(degree,para)
    use FLIES_precision, only: rk
    implicit none

    ! parameter
    integer , intent(in) :: degree                  !< actual degree n of Bernstein polynomial
    real(rk), intent(in) :: para                    !< parameter value have to be in interval [0,1]
    real(rk)             :: allBernstein(degree+1)  !< the function value of the Bernstein polynomial at i and u for degree n

    ! locals
    integer  :: j, k
    real(rk) :: temp, saved
    real(rk) :: para_1

    allBernstein(1) = 1.0_rk
    para_1          = 1.0_rk - para

    do j = 2, degree+1
      saved = 0.0_rk
      do k = 1, j-1
        temp = allBernstein(k)
        allBernstein(k) = saved + para_1 * temp
        saved = para * temp
      end do
      allBernstein(j) = saved
    end do

    return

  end function allBernstein

  !##############################################################################
  !>@brief  Calculates all Bernstein polynomials of nth degree for parameter u [0,1],
  !!        at corresponding i for control and plotting.
  !!@date   30.09.2018
  !!@author JRieke
  !##############################################################################
  subroutine calc_all_Bernstein_functions(parameter_data, control_pnt, BernsteinPolynomialData)
    use FLIES_precision, only: rk
    implicit none
    !
    ! --- parameter
    real(rk)            ,intent(in)  :: parameter_data         (:)   !< parameter value u [0,1]
    real(rk)            ,intent(in)  :: control_pnt            (:,:) !< control point array
    real(rk),allocatable,intent(out) :: BernsteinPolynomialData(:,:) !< Bernstein polynomial
    !
    ! --- locals
    integer :: i_index, i_para
    integer :: coeff
    integer :: degree

    ! -------------------------------------------------------------

    ! --- max number of coefficients -1 = max degree of spline
    coeff  = size(control_pnt,dim=2)
    degree = coeff-1

    allocate(BernsteinPolynomialData(coeff,size(parameter_data,dim=1)))
    BernsteinPolynomialData = 0.0_rk
    do i_para = 1, size(parameter_data,dim=1)
      do i_index = 0, degree
        BernsteinPolynomialData(i_index+1,i_para) = Bernstein(i_index,degree,parameter_data(i_para))
      end do
    end do
    return

  end subroutine calc_all_Bernstein_functions


end module FLIES_core_basis_functions
