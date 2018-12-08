!####################################################################################################
!>@brief Auxiliary routine for solving equations.
!!
!!@author Johannes Rieke
!!@version 0.1
!!@date 28.12.2017
!!@todo add bindings for DGESV or DPOSV from LAPACK
!####################################################################################################
module F_NURBS_aux_solve

  private
  public :: solve_linear_equation

  interface solve_linear_equation
    module procedure solve_linear_equation_gaussj
    !module procedure solve_linear_equation_gauss2
  end interface solve_linear_equation

  contains

  !####################################################################################################
  !>@brief Gauss Jordan solver for a system of linear equations. Numerical Recipes in Fortran 77, Vol. 2
  !!       chapter 2.1 Gauss-Jordan-Elimination.
  !!
  !!@author Johannes Rieke
  !!@version 0.2
  !!@date 16.11.2018
  !####################################################################################################
  subroutine solve_linear_equation_gaussj(a,b1,b2,err)
  !
  use F_NURBS_precision, only : rk, eps
  !
  implicit none
  !
  real(rk), dimension(:,:), intent(inout)            ::  a   !< symmetrical, quadratic matrix of coefficients n x n
  real(rk), dimension(:  ), intent(inout), optional  ::  b1  !< single rhs at input, result at output
  real(rk), dimension(:,:), intent(inout), optional  ::  b2  !< rhs with multiple columns
  integer                 , intent(  out), optional  ::  err !< error code
  ! erster indice = Reihen, zweiter indice = Spalten
  !
  integer                                    ::  i, j, k, l, ll
  integer   , dimension(size(a,1))           ::  indxc, indxr, ipiv
  integer                                    ::  n, m
  integer                                    ::  icol,irow
  real(rk)                                   ::  big, dum, pivinv
  real(rk), dimension(:,:), allocatable      ::  b
  integer                                    ::  error_l
  !
  ! ----------------------------------------------------------------------------------
  !
  !> linear equation solution by gauss-jordan elimination, equation (2.1.1) above. a(1:n,1:n)
  !! is an input square matrix stored in an array of physical dimensions n by n. b(1:n,1:m) is an input
  !! matrix containing the m right-hand side vectors, stored in an array of physical dimensions
  !! n by m. on output, a(1:n,1:n) is replaced by its matrix inverse, and b(1:n,1:m) is
  !! replaced by the corresponding set of solution vectors.
  !! the integer arrays ipiv, indxr, and indxc are used
  !< for bookkeeping on the pivoting.
  !
  ! ----------------------------------------------------------------------------------
  !
  error_l = 0
  ipiv    = 0
  n       = size(a,dim=1)
  !
  ! --- find correct length of load vector b as an optional argument b1 or b2
  if (present(b1)) then
    m = 1
    allocate(b(n,m))
    b(1:n,1) = b1(1:n)
  else if(present(b2))then
    m = size(b2,dim=2)
    if(n /= size(b2,dim=1)) then
      if (present(err)) err = -2
      write(*,'("solve_linear_equation_gaussj: RHS dimension (",i3,"x",i3,") matches not to matrix!",i3,"x",i3)') size(b2,dim=1),m,n,n
      return
    end if
    allocate(b,source=b2)
  end if

  spalten:do i=1,n
  ! this is the main loop over the columns to be reduced.
    big=0._rk
    pivot:do j=1,n
    ! this is the outer loop of the search for a pivot element.
      if(ipiv(j).ne.1)then
        do k=1,n
          if (ipiv(k).eq.0) then
            if (abs(a(j,k)).ge.big)then
              big=abs(a(j,k))
              irow=j
              icol=k
            end if
          else if (ipiv(k).gt.1) then
            write(*,9900)
            error_l = -1
            read(*,*)
            return
          end if
        end do
      end if
    end do pivot
    ipiv(icol)=ipiv(icol)+1
  !
  ! *** we now have the pivot element, so we interchange rows, if needed, to put the pivot
  !     element on the diagonal. the columns are not physically interchanged, only relabeled:
  !     indxc(i), the column of the ith pivot element, is the ith column that is reduced, while
  !     indxr(i) is the row in which that pivot element was originally located. if indxr(i) 6=
  !     indxc(i) there is an implied column interchange. with this form of bookkeeping, the
  !     solution b’s will end up in the correct order, and the inverse matrix will be scrambled
  !     by columns.
    if (irow.ne.icol) then
      do l=1,n
        dum       = a(irow,l)
        a(irow,l) = a(icol,l)
        a(icol,l) = dum
      end do
      do l=1,m
        dum       = b(irow,l)
        b(irow,l) = b(icol,l)
        b(icol,l) = dum
      enddo
    endif
    indxr(i)=irow
    indxc(i)=icol
  !
  !  *** We are now ready to divide the pivot row by the pivot
  !      element, located at irow and icol.
    if (abs(a(icol,icol)) .lt. eps) then
      write(*,9905) icol
      error_l = -2
      read(*,*)
      return
    end if
    pivinv       = 1._rk/a(icol,icol)
    a(icol,icol) = 1._rk
    a(icol,1:n)  = a(icol,1:n) * pivinv
    b(icol,1:m)  = b(icol,1:m) * pivinv
  !
  ! *** next, we reduce the rows...
  !     ...except for the pivot one, of course.
    do ll=1,n
      if(ll.ne.icol)then
        dum        = a(ll,icol)
        a(ll,icol) = 0._rk
        a(ll,1:n)  = a(ll,1:n) - a(icol,1:n) * dum
        b(ll,1:m)  = b(ll,1:m) - b(icol,1:m) * dum
      end if
    end do
  end do spalten

  ! *** This is the end of the main loop over columns of the reduction.
  !     It only remains to unscramble the solution in view
  !     of the column interchanges. We do this by interchanging
  !     pairs of columns in the reverse order
  !     that the permutation was built up.
  !
  paartausch: do l=n,1,-1
    if(indxr(l).ne.indxc(l))then
      do k=1,n
        dum           = a(k,indxr(l))
        a(k,indxr(l)) = a(k,indxc(l))
        a(k,indxc(l)) = dum
      end do
    endif
  end do paartausch
  !
  ! *** Daten rueckspeichern
  if (present(b1)) then
    b1(1:n) = b(1:n,1)
  else if(present(b2))then
    b2 = b
  end if

  ! - give out error
  if (present(err)) err = error_l

  !
  deallocate(b)
  !
  ! ------------------------------------------------------------------------
  !
  return  !and we are done.
  !
  ! ------------------------------------------------------------------------
  9900 format('solve_linear_equation_gaussj: Fehler! Singuläre Matrix ',  &
      &      /'bei der Pivot-Suche. Abbruch mit beliebiger Taste!')
  9905 format('solve_linear_equation_gaussj: Fehler! Pivot-Element ',i4,  &
      &      /'ist fast Null. Abbruch mit beliebiger Taste!')
  !
  end subroutine solve_linear_equation_gaussj



  !####################################################################################################
  !>@brief Gauss solver for a system of linear equations Ax=b. From 'Guide to Fortran 2008', Walter Brainerd,
  !!       chapter 4, page 152/153. Modified for multi-column RHS.
  !!
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 28.12.2017
  !####################################################################################################
  subroutine solve_linear_equation_gauss2(a,b1,b2,err)

    use F_NURBS_precision, only : rk, eps

    implicit none

    real(rk), dimension(:,:), intent(in   )            ::  A     !< symmetrical, quadratic matrix of coefficients n x n
    real(rk), dimension(:  ), intent(inout), optional  ::  b1    !< single rhs at input, result at output
    real(rk), dimension(:,:), intent(inout), optional  ::  b2    !< rhs with multiple columns
    integer                 , intent(  out), optional  ::  err   !< error code
    ! erster indice = Reihen, zweiter indice = Spalten

    integer                                    ::  j, k, l, n
    integer                                    ::  max_loc
    real(rk), dimension(:  ), allocatable      ::  temp_row
    real(rk), dimension(:,:), allocatable      ::  b
    real(rk), dimension(:,:), allocatable      ::  M
    integer                                    ::  error_l

    !----------------------------------------------------------------------------------

    error_l = 0

    ! - find correct length of load vector b as an optional argument b1 or b2
    if (present(b1)) then
      n = size(b1,dim=1)
      l = 1
      allocate(b(n,l))
      b(1:n,1) = b1(1:n)
    else if(present(b2))then
      n = size(b2,dim=1)
      l = size(b2,dim=2)
      !allocate(b(n,l))
      allocate(b, source = b2)
      b = b2
    end if


    !- Matrix dimension check
    if (size(A, dim=1) /= n .or. &
        size(A, dim=2) /= n      ) then
      error_l = -1
      b     = 0.0_rk
      write(*,'("ERROR: solve_linear_equation_gauss2, matrix dimensions of A(",i0.4,",",i0.4,") fits not b(",i0.4,")")') size(a,dim=1),size(a,dim=2),n
      return
    else if (n <= 1) then
      error_l = -2
      b     = 0.0_rk
      write(*,'("ERROR: solve_linear_equation_gauss2, dimensions of b(",i0.4,") must be greater than 1!")')
      return
    end if

    !- allocate memory
    allocate(M(n,n+l))
    allocate(temp_row(n+l))

    !- build system matrix out of A and b
    M(1:n,  1:n  ) = A
    M(1:n,n+1:n+l) = b  ! add b as right most column

    !- Triangulation phase
    triangulate_loop: do k = 1, n

      ! bring up row with biggest pivot element (currently no sorting for biggest column element!! --> numerical deficiencies)
      !>@todo make column pivot sorting
      max_loc = maxloc(abs(M(k:n,k)),dim=1)
      temp_row(k:n+l)       = M(k          , k:n+l)
      M(k          , k:n+l) = M(k-1+max_loc, k:n+l)
      M(k-1+max_loc, k:n+l) = temp_row(k:n+l)

      if (abs(M(k,k)) < EPS ) then
        error_l = -3
        b     = 0.0_rk
        write(*,'("ERROR: solve_linear_equation_gauss2, pivot element of A(",i0.4,",",i0.4,") is nearly zero:!",1ES16.8)') k, k, M(k,k)
        return
      else
        ! normalize with pivot
        M(k    , k  :n+l) = M(k    , k  :n+l) / M(k,k)
        ! eliminate columns 1:k
        M(k+1:n, k+1:n+l) = M(k+1:n, k+1:n+l)                - &
                            spread(M(k    ,k+1:n+l),1,n-k  ) * &
                            spread(M(k+1:n,k      ),2,n-k+l)
      end if

    end do triangulate_loop

    ! - Back substituation ! buggy in original won't work!! index k+1 > n in first loop!! solved here
    if (present(b1)) then
      b(1,1) = M(1,n+1)
      do k = n-1, 1, -1
        do j = 1, l
          b(k,1) = M(k,n+1) - sum(M(k,k+1:n) * b(k+1:n,1))
        end do
      end do
      b1 = b(:,1)
    else if (present(b2)) then
      b(1,:) = M(1,n+1:n+l)
      do k = n-1, 1, -1
        do j = 1, l
          b(k,j) = M(k,n+j) - sum(M(k,k+1:n) * b(k+1:n,j))
        end do
      end do
      b2 = b
    end if


    ! - Clean up
    deallocate(temp_row)
    deallocate(M)
    deallocate(b)

    ! - give out error
    if(present(err)) err=error_l

    return  !and we are done.


  end subroutine solve_linear_equation_gauss2
  !
end module F_NURBS_aux_solve
