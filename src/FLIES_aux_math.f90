!
!####################################################################################################
!>@brief Part of FLIES_core module contains the auxiliary mathematical functions.
!!@author  Johannes Rieke
!####################################################################################################
module FLIES_aux_math
  implicit none

  private
  public :: factorial
  public :: gaussquad
  public :: cross_product
  public :: invert_3x3_matrix
  public :: quicksort

  contains

  !##############################################################################
  !>@brief  Calculates the factorial of n. Algorithm is prone to integer overflow!!
  !!@date   10.11.2018
  !!@author JRieke
  !##############################################################################
  pure elemental function factorial(n)
    use FLIES_precision, only: i64
    implicit none
    ! parameter
    integer, intent(in)  :: n          !< integer number, which is factorized
    integer(i64)         :: factorial  !< the factorial of n
    ! locals
    integer(i64)         :: i, n64

    n64 = int8(n)

!    factorial = 1_i64
!    do i = 2_i64, n64
!      factorial = factorial * i
!    end do
!
    ! one liner
    factorial = PRODUCT([(i, i=1_i64,n64)])

    return

  end function factorial


  !##############################################################################
  !>@brief  Calculates the x-positions and weights for Gauss-Legendre numerical
  !!        integration.<br>
  !!        Original code is based an Rosettacode:<br>
  !!        (https://rosettacode.org/wiki/Numerical_integration/Gauss-Legendre_Quadrature#Fortran)<br>
  !!        In this version the precision is given by the library precision.
  !!
  !!@date   08.03.2021
  !!@author JRieke
  !##############################################################################
  function gaussquad(n)
    use FLIES_precision, only : rk, EPS
    implicit none

    ! parameter
    integer, intent(in)   :: n              !< number of integration points
    real(rk), allocatable :: gaussquad(:,:) !< 2D array of n-times x-postions and weights

    ! locals
    integer               :: i,  k, iter
    real(rk)              :: x, f, df, dx
    integer, parameter    :: max_iter = 10          ! maximum iterations for weight calculation
    real(rk), parameter   :: pi = 4._rk*atan(1._rk) ! pi
    real(rk), allocatable :: p0(:), p1(:), tmp(:)   ! these are dynamically change size with automatic reallocation on lhs

    allocate(gaussquad(2,n))

    !~ allocate(p0 (n  ))
    !~ allocate(p1 (n+1))
    !~ allocate(tmp(n+1))

    !>1.0 Calculate the Legendre polynomial parameters up to nth degree by recursive
!    p0 = [1._rk]
!    p1 = [1._rk, 0._rk]
     allocate(p0,source=[1._rk])
     allocate(p1,source=[1._rk, 0._rk])

    do k = 2, n
       tmp = (real(2*k-1,rk)*[p1,0._rk] - real(k-1,rk)*[0._rk, 0._rk, p0]) / real(k,rk)
       p0  = p1
       p1  = tmp
    end do
!    print '(E8.2)', p1

    !>2.0 Calulate the roots x of the Legendre polynomial and weights
    do i = 1, n

      !>2.1 Start point guess x_0 for the i-th root of a n-order polynomial P_n <br>
      !! \f$x_0 = cos\left(\pi \frac{i-0.25}{n+0.5} \right)\f$
      !
      x = cos(pi*(real(i,rk)-0.25_rk)/(real(n,rk)+0.5_rk))

      !>2.2 Iterate with Newton-Raphson to get roots x of  P_n <br>
      !! \f$x_{n+1} = x_n - \frac{f(x_n)}{f'(x_n)}\f$
      do iter = 1, max_iter
        f  = p1(1)
        df = 0._rk
        do k = 2, size(p1,dim=1)
          df = f + x*df
          f  = p1(k) + x * f
        end do
        dx = f / df
        x  = x - dx
        if (abs(dx)<EPS) exit
      end do

      ! save data, if converged or max_iter reached
      gaussquad(1,n-i+1) = x
      gaussquad(2,n-i+1) = 2._rk / ((1._rk-x**2) * df**2)
    end do

    !~ write(*,*) size(p0,dim=1)
    !~ write(*,*) size(p1,dim=1)
    !~ write(*,*) size(tmp,dim=1)
  end function gaussquad



  !##################################################################################################
  !>@brief Compute the three-dimensional cross product.
  !##################################################################################################
  pure function cross_product(a, b) result(c)
    use FLIES_precision, only : rk
    implicit none
    real(rk), intent(in) :: a(3) !< first input vector
    real(rk), intent(in) :: b(3) !< second input vector
    real(rk)             :: c(3) !< cross product a x b

    c(1) = a(2)*b(3) - a(3)*b(2)
    c(2) = a(3)*b(1) - a(1)*b(3)
    c(3) = a(1)*b(2) - a(2)*b(1)

    return
  end function cross_product

  !####################################################################################################
  !>@brief Invert a 3x3 matrix using analytical formula.
  !!
  !!@param[in]  A      Input 3x3 matrix
  !!@param[out] A_inv  Inverted matrix
  !!@param[out] det    Determinant of input matrix
  !!
  !!@author Johannes Rieke
  !!@version 0.5
  !!@date 2024
  !####################################################################################################
  subroutine invert_3x3_matrix(A, A_inv, det)
    use FLIES_precision, only : rk, eps
    implicit none
    ! parameters
    real(rk), intent(in)  :: A(3,3)
    real(rk), intent(out) :: A_inv(3,3)
    real(rk), intent(out) :: det
    ! local variables
    real(rk) :: cofactor(3,3)

    ! Compute determinant
    det = A(1,1) * (A(2,2)*A(3,3) - A(2,3)*A(3,2)) &
        - A(1,2) * (A(2,1)*A(3,3) - A(2,3)*A(3,1)) &
        + A(1,3) * (A(2,1)*A(3,2) - A(2,2)*A(3,1))

    if (abs(det) < eps) then
      A_inv = 0.0_rk
      return
    end if

    ! Compute cofactor matrix
    cofactor(1,1) =  (A(2,2)*A(3,3) - A(2,3)*A(3,2))
    cofactor(1,2) = -(A(2,1)*A(3,3) - A(2,3)*A(3,1))
    cofactor(1,3) =  (A(2,1)*A(3,2) - A(2,2)*A(3,1))
    cofactor(2,1) = -(A(1,2)*A(3,3) - A(1,3)*A(3,2))
    cofactor(2,2) =  (A(1,1)*A(3,3) - A(1,3)*A(3,1))
    cofactor(2,3) = -(A(1,1)*A(3,2) - A(1,2)*A(3,1))
    cofactor(3,1) =  (A(1,2)*A(2,3) - A(1,3)*A(2,2))
    cofactor(3,2) = -(A(1,1)*A(2,3) - A(1,3)*A(2,1))
    cofactor(3,3) =  (A(1,1)*A(2,2) - A(1,2)*A(2,1))

    ! Transpose cofactor matrix and divide by determinant
    A_inv = transpose(cofactor) / det

  end subroutine invert_3x3_matrix


  !##################################################################################################
  !>@brief Simple quicksort for sorting knot values.
  !##################################################################################################
  recursive subroutine quicksort(a, lo, hi)
    use FLIES_precision, only : rk
    implicit none
    real(rk), intent(inout) :: a(:) !< Array to sort
    integer , intent(in)    :: lo   !< Lower indices
    integer , intent(in)    :: hi   !< Upper indices

    integer :: pivot_index

    if (lo < hi) then
      call partition(a, lo, hi, pivot_index)
      call quicksort(a, lo, pivot_index - 1)
      call quicksort(a, pivot_index + 1, hi)
    end if

  end subroutine quicksort


  !##################################################################################################
  !>@brief Partition function for quicksort.
  !##################################################################################################
  subroutine partition(a, lo, hi, pivot_index)
    use FLIES_precision, only : rk
    implicit none
    real(rk), intent(inout) :: a(:)        !< Array to partition
    integer , intent(in)    :: lo, hi      !< Lower and upper indices
    integer , intent(out)   :: pivot_index !< Index of the pivot after partitioning

    real(rk) :: pivot, temp
    integer :: i, j

    pivot = a(hi)
    i = lo - 1

    do j = lo, hi - 1
      if (a(j) <= pivot) then
        i = i + 1
        temp = a(i)
        a(i) = a(j)
        a(j) = temp
      end if
    end do

    temp = a(i + 1)
    a(i + 1) = a(hi)
    a(hi) = temp

    pivot_index = i + 1

  end subroutine partition

end module FLIES_aux_math
