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
  public :: vector_norm
  public :: cross_norm
  public :: invert_3x3_matrix
  public :: quicksort
  public :: transformation_matrix_4x4
  public :: is_eye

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
  !>@brief  Calculates the x-positions and weights for Gauss-Legendre numerical integration.<br>
  !!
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


    !>1.0 Calculate the Legendre polynomial parameters up to nth degree by recursive
     allocate(p0,source=[1._rk])
     allocate(p1,source=[1._rk, 0._rk])

    do k = 2, n
       tmp = (real(2*k-1,rk)*[p1,0._rk] - real(k-1,rk)*[0._rk, 0._rk, p0]) / real(k,rk)
       p0  = p1
       p1  = tmp
    end do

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
      gaussquad(2,n-i+1) = 2.0_rk / ((1.0_rk-x**2) * df**2)
    end do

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
  !>@brief Normalizes a 3D vector to length 1.
  !!@author J.Rieke
  !####################################################################################################
  pure function  vector_norm(r1a)
    use FLIES_precision, only : rk
    implicit none
    real(rk), intent(in) :: r1a(:)                 !< a vector with two or three components
    real(rk)             :: vector_norm(size(r1a)) !< the same vector with length 1.0

    vector_norm = r1a/sqrt(dot_product(r1a,r1a))
    !vector_norm = r1a/norm2(r1a) ! F2008 version --> slower than above code

    return
  end function vector_norm


  !####################################################################################################
  !>@brief Euclidean norm of the cross product of two 3D vectors.
  !####################################################################################################
  function cross_norm(vec_a, vec_b) result(norm_cross)
    use FLIES_precision, only : rk
    implicit none
    real(rk), intent(in) :: vec_a(3)      !< first input vector
    real(rk), intent(in) :: vec_b(3)      !< second input vector
    real(rk)             :: norm_cross    !< Euclidean norm of the cross product of vec_a and vec_b

    real(rk)             :: cross_vec(3)

    cross_vec = cross_product(vec_a, vec_b)
    norm_cross = sqrt(sum(cross_vec**2))

    return
  end function cross_norm


  !####################################################################################################
  !>@brief Invert a 3x3 matrix using analytical formula.
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  subroutine invert_3x3_matrix(A, A_inv, det)
    use FLIES_precision, only : rk, eps
    implicit none

    ! parameters
    real(rk), intent(in)  :: A(3,3)      !< input 3x3 matrix
    real(rk), intent(out) :: A_inv(3,3)  !< output inverted matrix
    real(rk), intent(out) :: det         !< determinant of input matrix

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


  !####################################################################################################
  !>@brief Builds the 4x4 homogeneous transformation matrix as described in The NURBS Book
  !!       (Piegl & Tiller, 2nd ed., Appendix A) combining non-uniform scaling, rotation and
  !!       translation.  Skew deformation is not included.
  !!
  !!       Rotation is applied as intrinsic ZYX Euler angles (first rotate about Z by rot_angles(1),
  !!       then about the new Y by rot_angles(2), then about the new X by rot_angles(3)).
  !!
  !!@author Johannes Rieke
  !####################################################################################################
  pure function transformation_matrix_4x4(rot_angles, trans, scale_factor) result(T)
    use FLIES_precision, only : rk
    implicit none
    ! parameters
    real(rk), intent(in), optional  :: rot_angles(3)   !< rotation angles /rad: (1) about Z, (2) about Y, (3) about X, optional, default is [0, 0, 0]
    real(rk), intent(in), optional  :: trans(3)        !< translation [tx, ty, tz], optional, default is [0, 0, 0]
    real(rk), intent(in), optional  :: scale_factor(3) !< non-uniform scale factors [sx, sy, sz], optional, default is [1, 1, 1]
    real(rk)                        :: T(4,4)          !< 4x4 homogeneous transformation matrix

    ! local variables
    real(rk) :: ca, sa, cb, sb, cg, sg, sf(3), tr(3), ra(3)

    ! cover the optional arguments with default values
    if (present(scale_factor)) then
      sf = scale_factor
    else
      sf = 1.0_rk
    end if

    if (present(trans)) then
      tr = trans
    else
      tr = 0.0_rk
    end if

    if (present(rot_angles)) then
      ra = rot_angles
    else
      ra = 0.0_rk
    end if

    ! build the transformation matrix
    ca = cos(ra(1));  sa = sin(ra(1))
    cb = cos(ra(2));  sb = sin(ra(2))
    cg = cos(ra(3));  sg = sin(ra(3))

    ! Upper-left 3x3: diag(scale_factor) * R_z * R_y * R_x
    T(1,1) = sf(1) * ( ca*cb )
    T(1,2) = sf(1) * ( ca*sb*sg - sa*cg )
    T(1,3) = sf(1) * ( ca*sb*cg + sa*sg )
    T(1,4) = tr(1)

    T(2,1) = sf(2) * ( sa*cb )
    T(2,2) = sf(2) * ( sa*sb*sg + ca*cg )
    T(2,3) = sf(2) * ( sa*sb*cg - ca*sg )
    T(2,4) = tr(2)

    T(3,1) = sf(3) * (-sb )
    T(3,2) = sf(3) * ( cb*sg )
    T(3,3) = sf(3) * ( cb*cg )
    T(3,4) = tr(3)

    ! Bottom row (homogeneous)
    T(4,1) = 0.0_rk
    T(4,2) = 0.0_rk
    T(4,3) = 0.0_rk
    T(4,4) = 1.0_rk

  end function transformation_matrix_4x4


  !####################################################################################################
  !>@brief   Returns .true. if the given n x n matrix is the identity matrix within tolerance tol.
  !!
  !####################################################################################################
  pure function is_eye(A, tol) result(res)
    use FLIES_precision, only : rk
    implicit none
    real(rk), intent(in) :: A(:,:)  !< square matrix
    real(rk), intent(in) :: tol     !< absolute tolerance
    logical              :: res

    integer  :: i, n
    real(rk) :: eye(size(A,1), size(A,2))

    if (size(A, 1) /= size(A, 2)) then
      res = .false.
      return
    end if

    n    = size(A, 1)
    eye  = 0.0_rk
    do i = 1, n
      eye(i,i) = 1.0_rk
    end do

    res = all(abs(A - eye) <= tol)

  end function is_eye

end module FLIES_aux_math
