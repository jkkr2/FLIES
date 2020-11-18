!
!####################################################################################################
!>@brief Part of F_NURBS_core module contains the auxiliary mathematical functions.
!!@author  Johannes Rieke
!!@version 0.1
!!@date    31.09.2018
!####################################################################################################
module F_NURBS_aux_math
  implicit none

  private
  public :: factorial

  contains

  !##############################################################################
  !>@brief  Calculates the factorial of n. Algorithm is prone to integer overflow!!
  !!@date   10.11.2018
  !!@author JRieke
  !##############################################################################
  pure elemental function factorial(n)
    use F_NURBS_precision, only: i64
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

end module F_NURBS_aux_math
