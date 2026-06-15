!####################################################################################################
!>@brief Auxiliary routine for solving equations.
!!
!!@author Johannes Rieke
!####################################################################################################
module FLIES_aux_solve

  use FLIES_precision, only: rk, dp

  private

  public :: solve_banded_linear_equation
  public :: factor_banded_matrix
  public :: solve_banded_linear_equation_factored
  public :: solve_linear_equation

  interface solve_linear_equation
    module procedure solve_linear_equation_gaussj
    !module procedure solve_linear_equation_gauss2
  end interface solve_linear_equation


  interface
    subroutine dgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
      import :: dp
      integer , intent(in)    :: n, kl, ku, nrhs, ldab, ldb
      integer , intent(out)   :: ipiv(*)
      integer , intent(out)   :: info
      real(dp), intent(inout) :: ab(ldab, *)
      real(dp), intent(inout) :: b(ldb, *)
    end subroutine dgbsv

    subroutine dgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
      import :: dp
      integer , intent(in)    :: m, n, kl, ku, ldab
      integer , intent(out)   :: ipiv(*)
      integer , intent(out)   :: info
      real(dp), intent(inout) :: ab(ldab, *)
    end subroutine dgbtrf

    subroutine dgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
      import :: dp
      character(len=1), intent(in)    :: trans
      integer         , intent(in)    :: n, kl, ku, nrhs, ldab, ldb
      integer         , intent(in)    :: ipiv(*)
      integer         , intent(out)   :: info
      real(dp)        , intent(in)    :: ab(ldab, *)
      real(dp)        , intent(inout) :: b(ldb, *)
    end subroutine dgbtrs
  end interface

  contains

  !####################################################################################################
  !>@brief Solves a banded linear system using LAPACK `DGBSV`.
  !####################################################################################################
  subroutine solve_banded_linear_equation(a, kl, ku, b1, b2, err)
    implicit none

    real(rk), intent(in)               :: a(:,:)   !< symmetrical, quadratic matrix of coefficients n x n
    integer , intent(in)               :: kl, ku   !< number of sub-diagonals and super-diagonals
    real(rk), intent(inout), optional  :: b1(:)    !< single rhs at input, result at output
    real(rk), intent(inout), optional  :: b2(:,:)  !< rhs with multiple columns
    integer , intent(out)  , optional  :: err      !< error code

    integer                       :: n, nrhs, ldab, info, error_l
    integer, allocatable          :: ipiv(:)
    real(rk), allocatable         :: ab(:,:), b(:,:)

    error_l = 0
    n       = size(a, dim=1)

    if (size(a, dim=2) /= n) then
      error_l = -1
    else if (kl < 0 .or. ku < 0) then
      error_l = -2
    else if (present(b1) .and. present(b2)) then
      error_l = -3
    else if (.not. present(b1) .and. .not. present(b2)) then
      error_l = -4
    end if

    if (error_l /= 0) then
      if (present(err)) err = error_l
      return
    end if

    if (present(b1)) then
      if (size(b1, dim=1) /= n) then
        error_l = -5
        if (present(err)) err = error_l
        return
      end if
      nrhs = 1
      allocate(b(n, nrhs))
      b(:, 1) = b1
    else
      if (size(b2, dim=1) /= n) then
        error_l = -5
        if (present(err)) err = error_l
        return
      end if
      nrhs = size(b2, dim=2)
      allocate(b(n, nrhs))
      b = b2
    end if

    ldab = 2 * kl + ku + 1
    allocate(ab(ldab, n))
    allocate(ipiv(n))

    call pack_general_banded(a, kl, ku, ab)
    call dgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, n, info)

    if (info /= 0) then
      error_l = info
    else if (present(b1)) then
      b1 = b(:, 1)
    else
      b2 = b
    end if

    if (present(err)) err = error_l

    deallocate(ab, ipiv, b)

  end subroutine solve_banded_linear_equation


  !####################################################################################################
  !>@brief Factors a banded matrix using LAPACK `DGBTRF`.
  !####################################################################################################
  subroutine factor_banded_matrix(a, kl, ku, ab_lu, ipiv, err)
    implicit none

    real(rk), intent(in)                  :: a(:,:)     !< symmetrical, quadratic matrix of coefficients n x n
    integer , intent(in)                  :: kl, ku     !< number of sub-diagonals and super-diagonals
    real(rk), allocatable, intent(out)    :: ab_lu(:,:) !< LU factorization of the banded matrix in LAPACK general band storage
    integer , allocatable, intent(out)    :: ipiv(:)    !< pivot indices from the LU factorization
    integer , optional   , intent(out)    :: err        !< error code

    integer :: n, ldab, info, error_l

    error_l = 0
    n       = size(a, dim=1)

    if (size(a, dim=2) /= n) then
      error_l = -1
    else if (kl < 0 .or. ku < 0) then
      error_l = -2
    end if

    if (error_l /= 0) then
      if (present(err)) err = error_l
      return
    end if

    ldab = 2 * kl + ku + 1
    allocate(ab_lu(ldab, n))
    allocate(ipiv(n))

    call pack_general_banded(a, kl, ku, ab_lu)
    call dgbtrf(n, n, kl, ku, ab_lu, ldab, ipiv, info)

    if (info /= 0) error_l = info
    if (present(err)) err = error_l

  end subroutine factor_banded_matrix


  !####################################################################################################
  !>@brief Solves a factored banded linear system using LAPACK `DGBTRS`.
  !####################################################################################################
  subroutine solve_banded_linear_equation_factored(ab_lu, kl, ku, ipiv, b1, b2, err, trans)
    implicit none

    real(rk)        , intent(in)              :: ab_lu(:,:)  !< LU factorization of the banded matrix in LAPACK general band storage
    integer         , intent(in)              :: kl, ku      !< number of sub-diagonals and super-diagonals
    integer         , intent(in)              :: ipiv(:)     !< pivot indices from the LU factorization
    real(rk)        , intent(inout), optional :: b1(:)       !< single rhs at input, result at output
    real(rk)        , intent(inout), optional :: b2(:,:)     !< rhs with multiple columns
    integer         , intent(  out), optional :: err         !< error code
    character(len=1), intent(in   ), optional :: trans       !< 'L' for transpose, 'C' for conjugate transpose, 'N' for no transpose (default)

    integer                  :: n, nrhs, ldab, info, error_l
    character(len=1)         :: trans_l
    real(rk), allocatable    :: b(:,:)

    error_l = 0
    ldab    = size(ab_lu, dim=1)
    n       = size(ab_lu, dim=2)
    trans_l = 'N'
    if (present(trans)) trans_l = trans

    if (ldab < 2 * kl + ku + 1) then
      error_l = -1
    else if (size(ipiv) /= n) then
      error_l = -2
    else if (present(b1) .and. present(b2)) then
      error_l = -3
    else if (.not. present(b1) .and. .not. present(b2)) then
      error_l = -4
    end if

    if (error_l /= 0) then
      if (present(err)) err = error_l
      return
    end if

    if (present(b1)) then
      if (size(b1, dim=1) /= n) then
        error_l = -5
        if (present(err)) err = error_l
        return
      end if
      nrhs = 1
      allocate(b(n, nrhs))
      b(:, 1) = b1
    else
      if (size(b2, dim=1) /= n) then
        error_l = -5
        if (present(err)) err = error_l
        return
      end if
      nrhs = size(b2, dim=2)
      allocate(b(n, nrhs))
      b = b2
    end if

    call dgbtrs(trans_l, n, kl, ku, nrhs, ab_lu, ldab, ipiv, b, n, info)

    if (info /= 0) then
      error_l = info
    else if (present(b1)) then
      b1 = b(:, 1)
    else
      b2 = b
    end if

    if (present(err)) err = error_l

    deallocate(b)

  end subroutine solve_banded_linear_equation_factored


  !####################################################################################################
  !>@brief Packs a dense matrix into LAPACK general band storage.
  !####################################################################################################
  subroutine pack_general_banded(a, kl, ku, ab)
    implicit none

    real(rk), intent(in)  :: a(:,:)  !< symmetrical, quadratic matrix of coefficients n x n
    integer , intent(in)  :: kl, ku  !< number of sub-diagonals and super-diagonals
    real(rk), intent(out) :: ab(:,:) !< matrix in LAPACK general band storage

    integer :: i, j, i_start, i_end, n

    n  = size(a, dim=1)
    ab = 0.0_rk

    do j = 1, n
      i_start = max(1, j - ku)
      i_end   = min(n, j + kl)
      do i = i_start, i_end
        ab(kl + ku + 1 + i - j, j) = a(i, j)
      end do
    end do

  end subroutine pack_general_banded


  !####################################################################################################
  !>@brief Gauss Jordan solver for a system of linear equations. Numerical Recipes in Fortran 77, Vol. 2
  !!       chapter 2.1 Gauss-Jordan-Elimination.
  !!
  !!@author Johannes Rieke
  !!@version 0.2
  !!@date 16.11.2018
  !####################################################################################################
  subroutine solve_linear_equation_gaussj(a,b1,b2,err)
  !
  use FLIES_precision, only : rk, eps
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
  9900 format('solve_linear_equation_gaussj: Error! Singular Matrix ',  &
      &      /'bei der Pivot-Suche. Abbruch mit beliebiger Taste!')
  9905 format('solve_linear_equation_gaussj: Fehler! Pivot-Element ',i4,  &
      &      /'ist fast Null. Abbruch mit beliebiger Taste!')
  !
  end subroutine solve_linear_equation_gaussj



  !####################################################################################################
  !>@brief Gauss solver for a system of linear equations Ax=b. From 'Guide to Fortran 2008', Walter Brainerd,
  !!       chapter 4, page 152/153. Modified for multi-column RHS.
  !!
  !!@author  Johannes Rieke
  !!@version 0.1
  !!@date    18.11.2020
  !####################################################################################################
  subroutine solve_linear_equation_gauss2(a,b1,b2,err)

    use FLIES_precision, only : rk, eps

    implicit none

    real(rk), intent(in   )            ::  A (:,:)   !< symmetrical, quadratic matrix of coefficients n x n
    real(rk), intent(inout), optional  ::  b1(:  )   !< single rhs at input, result at output
    real(rk), intent(inout), optional  ::  b2(:,:)   !< rhs with multiple columns
    integer , intent(  out), optional  ::  err       !< error code
    ! erster indice = Reihen, zweiter indice = Spalten

    integer                            ::  j, k, l, n
    integer                            ::  max_loc
    real(rk), allocatable              ::  temp_row(:  )
    real(rk), allocatable              ::  b(:,:)
    real(rk), allocatable              ::  M(:,:)
    integer                            ::  error_l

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
      allocate(b, source = b2)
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
end module FLIES_aux_solve
