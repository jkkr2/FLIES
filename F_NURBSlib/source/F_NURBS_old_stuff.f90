module F_NURBS_old_stuff
  implicit none
  
  contains

! --------------------------------------------------------------------------------------------------

  subroutine CurveDeriv(degree, knot_vector, control_pts, nderiv, knot_vector_deriv, control_pts_deriv)
    ! Calculate the the nth derivative knot vector and control points of a given curve
    !

    implicit none
    ! parameter
    integer , intent(in)                               :: degree
    real(rk), intent(in) , dimension(0:   )            :: knot_vector
    real(rk), intent(in) , dimension( :, :)            :: control_pts
    integer , intent(in)                               :: nderiv
    real(rk), intent(out), dimension(:  ), allocatable :: knot_vector_deriv
    real(rk), intent(out), dimension(:,:), allocatable :: control_pts_deriv
    ! locals
    integer                               :: m, n
    integer                               :: j, k
    real(rk)                              :: factor
    real(rk), dimension(:,:), allocatable :: control_pts_temp
    ! ----------------------------------------------------------------------------------------------
    m = size(knot_vector, dim =1)
    n = size(control_pts, dim =2)

    if(allocated(knot_vector_deriv)) deallocate(knot_vector_deriv)
    if(allocated(control_pts_deriv)) deallocate(control_pts_deriv)
    allocate(knot_vector_deriv(0:m-2*nderiv-1))
    allocate(control_pts_deriv(3,n-nderiv)  )

    ! *** knot vector of degree-1
    knot_vector_deriv(0:m-2*nderiv-1) = knot_vector(nderiv:m-nderiv)

    ! *** control points
    if (nderiv.eq. 0) then
      control_pts_deriv = control_pts
    else
      allocate(control_pts_temp (3,n))
      control_pts_temp = control_pts
      do k = 1, nderiv
        factor = dble(degree-nderiv+1)
        do j = 1, n-k
          control_pts_temp(1:3,j) = factor/(knot_vector(j+degree)-knot_vector(j+k-1)) * &
          &                         (control_pts_temp(1:3,j+1)-control_pts_temp(1:3,j))
        end do
      end do
      control_pts_deriv(1:3,1:n-nderiv) = control_pts_temp(1:3,1:n-nderiv)
      deallocate(control_pts_temp)
    end if

    return

  end subroutine CurveDeriv

! --------------------------------------------------------------------------------------------------
  elemental function factorial(n)
    implicit none
    ! parameter
    integer, intent(in)  :: n
    integer              :: factorial
    ! locals
    integer              :: i

    factorial = 1
    do i = n, 2, -1
      factorial = factorial * i
    end do

    return

  end function factorial
! --------------------------------------------------------------------------------------------------

! --------------------------------------------------------------------------------------------------
  !####################################################################################################
  !>@brief Calculate the nonvanishing basis function derivatives \f$N_{i,j}^n\f$ for a given parameter at
  !!       given degree.
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 30.07.2017
  !!@todo convert to index beginning at 1 instead of 0.
  !####################################################################################################
  subroutine BasisFunctionOneDeriv(knot_index, para, degree, nderiv, knot_vector, BasFuncDeriv)
    !
    ! i = knot span index
    ! j = degree
    ! n = derivative   0 -> function, 1:n nth derivatives
    !
    ! BasFuncDeriv(n) = N_{i,j}^n
    !

    implicit none
    ! parameter
    integer , intent(in)                       :: knot_index
    real(rk), intent(in)                       :: para
    integer , intent(in)                       :: degree
    integer , intent(in)                       :: nderiv
    real(rk), intent(in) , dimension(0:)       :: knot_vector
    real(rk), intent(out), dimension(0:nderiv) :: BasFuncDeriv
    ! locals
    integer                               :: m, n
    integer                               :: j, jj, k
    real(rk)                              :: knv_left, knv_right
    real(rk)                              :: BasFunc_prev, BasFuncDeriv_prev, temp
    real(rk), dimension(:,:), allocatable :: BasFuncTemp
    real(rk), dimension(:  ), allocatable :: BasFuncDerivTemp
    ! ----------------------------------------------------------------------------------------------

    allocate(BasFuncTemp(0:degree,0:degree))
    BasFuncTemp  = 0.0_rk
    BasFuncDeriv = 0.0_rk


    ! *** local property, is para outside the interval
    if (para .lt. knot_vector(knot_index         ) .or. &
    &   para .gt. knot_vector(knot_index+degree+1)       ) then
      BasFuncDeriv = 0.0_rk
      return
    end if

    ! *** initialize zeroth-degree functions -> N_{i,0}
    BasFuncTemp = 0.0_rk
    do j = 0, degree
      if ( para .ge. knot_vector(knot_index+j  ) .and. &
         & para .lt. knot_vector(knot_index+j+1)       ) then
        BasFuncTemp(j,0) = 1.0_rk
      else
        BasFuncTemp(j,0) = 0.0_rk
      end if
    end do

    ! *** calculate triangular table -> N_{i:i+degree-1,1:degree}
    triangle: do k = 1, degree
      if (abs(BasFuncTemp(0,k-1)) .lt. eps ) then
        BasFunc_prev = 0.0_rk
      else
        !if N_{i,0} > 0 -> N_{i,1} = (u-u_i)/(u_ip-u_i) * N_{i,0}
        BasFunc_prev = ( (para                      - knot_vector(knot_index)) /  &
        &                (knot_vector(knot_index+k) - knot_vector(knot_index)) )  &
        &              * BasFuncTemp(0,k-1)
      end if

      do j = 0, degree-k
        knv_left  = knot_vector(knot_index+j+  1)
        knv_right = knot_vector(knot_index+j+k+1)
        if (abs(BasFuncTemp(j+1,k-1)) .lt. eps) then  ! if N_{i+1,degree-k} = 0 -> N_{i+1,degree-k+1} = 0
          BasFuncTemp(j,k) = BasFunc_prev
          BasFunc_prev     = 0.0_rk
        else
          temp             = BasFuncTemp(j+1,k-1)/ (knv_right-knv_left)
          BasFuncTemp(j,k) = BasFunc_prev + (knv_right-para         ) * temp
          BasFunc_prev     =                (          para-knv_left) * temp
        end if
      end do

    end do triangle


    ! *** Special cases
    !     These are not included in algorithm A2.5, but are mandatory!
    m = ubound(knot_vector,dim=1) !size(knot_vector,dim=1)-1
    do j = 0, degree
      if (knot_index+j               .eq. m-degree-1 .and. &
      &   abs(para - knot_vector(m)) .le. eps              ) then
        BasFuncTemp(j,0:degree) = 1.0_rk
      end if
    end do

    ! *** save value
    BasFuncDeriv(0) = BasFuncTemp(0,degree)
    if (nderiv.le.0) then
      deallocate(BasFuncTemp)
      return
    end if

    ! *** calculate the derivatives
    allocate(BasFuncDerivTemp(0:nderiv))
    BasFuncDerivTemp = 0.0_rk

    Deriv:do n = 1, nderiv

      ! --- Load appropriate column
      do j = 0, n
        BasFuncDerivTemp(j) = BasFuncTemp(j,degree-n)
      end do

      ! --- Compute table of width nderiv
      do jj = 1, n
        if(abs(BasFuncDerivTemp(0)) .le. eps) then
          BasFuncDeriv_prev = 0.0_rk
        else
          BasFuncDeriv_prev = BasFuncDerivTemp(0) / &
          &                  ( knot_vector(knot_index+degree-n+jj) - knot_vector(knot_index) )
        end if

        do j = 0, n-jj
          knv_left  = knot_vector(knot_index+j+            1)
          knv_right = knot_vector(knot_index+j+degree-n+jj+1) ! added '-n' in contrast to algorithm A2.5
          if (abs(BasFuncDerivTemp(j+1)) .le. eps) then
            BasFuncDerivTemp(j) = dble(degree-n+jj) * BasFuncDeriv_prev
          else
            if (abs(knv_right - knv_left).gt.eps) then
              temp                = BasFuncDerivTemp(j+1) / &
              &                     ( knv_right - knv_left )
            else
              temp                = 0.0_rk
            end if
            BasFuncDerivTemp(j) = dble(degree-n+jj) * (BasFuncDeriv_prev - temp)
            BasFuncDeriv_prev   = temp
          end if
        end do
      end do

      ! --- save the nth derivative
      BasFuncDeriv(n) = BasFuncDerivTemp(0)
    end do Deriv

    deallocate(BasFuncTemp)
    deallocate(BasFuncDerivTemp)
    return

  end subroutine BasisFunctionOneDeriv

! --------------------------------------------------------------------------------------------------


  !####################################################################################################
  !>@brief Calculates the nonvanishing basis functions from 0 to degree N_{i,j} for a given parameter
  !!       at given degree according to Piegl @cite Piegl1997 algorithm A2.2. <br>
  !!              i = knot span index <br>
  !!              j = degree
  !! basis function = N_{i,j}
  !!
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 15.07.2017
  !!@todo convert to index beginning at 1 instead of 0.
  !####################################################################################################
  subroutine BasisFunctionOneAll(knot_index, para, degree, knot_vector, BasFuncAll)
    implicit none
    ! parameter
    integer , intent(in)                :: knot_index
    real(rk), intent(in)                :: para
    integer , intent(in)                :: degree
    real(rk), intent(in) , dimension(:) :: knot_vector
    real(rk), intent(out), dimension(:) :: BasFuncAll
    ! locals
    integer                               :: m, n
    integer                               :: j, jj, k
    real(rk)                              :: knv_left, knv_right
    real(rk)                              :: BasFunc_prev, temp
    real(rk), dimension(:,:), allocatable :: BasFuncTemp
    ! ----------------------------------------------------------------------------------------------
    allocate(BasFuncTemp(degree+1,degree+1))


    ! *** local property, is para outside the interval
    if (para .lt. knot_vector(knot_index       ) .or. &
    &   para .gt. knot_vector(knot_index+degree)       ) then
      BasFuncAll = 0.0_rk
      return
    end if

    ! *** initialize zeroth-degree functions -> N_{i,0}
    BasFuncTemp = 0.0_rk
    do j = 1, degree+1
      if ( para .ge. knot_vector(knot_index+j-1) .and. &
         & para .lt. knot_vector(knot_index+j  )       ) then
        BasFuncTemp(j,1) = 1.0_rk
      else
        BasFuncTemp(j,1) = 0.0_rk
      end if
    end do

    ! *** calculate triangular table -> N_{i:i+degree-1,1:degree}
    triangle: do k = 2, degree+1
      if (abs(BasFuncTemp(1,k-1)) .lt. eps ) then
        BasFunc_prev = 0.0_rk
      else
        !if N_{i,0} > 0 -> N_{i,1} = (u-u_i)/(u_ip-u_i) * N_{i,0}
        BasFunc_prev = ( (para                      - knot_vector(knot_index)) /  &
        &                (knot_vector(knot_index+k) - knot_vector(knot_index)) )  &
        &              * BasFuncTemp(1,k-1)
      end if

      do j = 1, degree-k+2
        knv_left  = knot_vector(knot_index+j+  1)
        knv_right = knot_vector(knot_index+j+k+1)
        if (abs(BasFuncTemp(j+1,k-1)) .lt. eps) then  ! if N_{i+1,degree-k} = 0 -> N_{i+1,degree-k+1} = 0
          BasFuncTemp(j,k) = BasFunc_prev
          BasFunc_prev     = 0.0_rk
        else
          temp             = BasFuncTemp(j+1,k-1)/ (knv_right-knv_left)
          BasFuncTemp(j,k) = BasFunc_prev + (knv_right-para         ) * temp
          BasFunc_prev     =                (          para-knv_left) * temp
        end if
      end do

    end do triangle


    ! *** Special cases
    m = size(knot_vector,dim=1)
    do j = 1, degree+1
      if (knot_index+j               .eq. m-degree-1 .and. &
      &   abs(para - knot_vector(m)) .le. eps              ) then
        BasFuncTemp(j,1:degree+1) = 1.0_rk
      end if
    end do

    ! *** save value
    BasFuncAll(1:degree+1) = BasFuncTemp(1,1:degree+1)

    return

  end subroutine BasisFunctionOneAll
  
  end module F_NURBS_old_stuff