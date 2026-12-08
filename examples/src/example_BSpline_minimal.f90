!####################################################################################################
!>@brief Minimal example: interpolate a point list with a cubic B-spline and evaluate the curve.
!!@author Johannes Rieke
!####################################################################################################
program example_BSpline_minimal
  use FLIES_precision, only : rk
  use FLIES_core_fitting, only : b_spline_interpolation
  implicit none

  integer, parameter           :: degree = 3
  integer, parameter           :: nres   = 11
  integer                      :: i
  real(rk)                     :: para
  real(rk)                     :: points(2,6)   !< index 1 -> coordinate, index 2 -> point
  real(rk), allocatable        :: res_pts(:,:)
  type(b_spline_interpolation) :: crv

  points = reshape([0.0_rk, 0.0_rk, &
                    1.0_rk, 1.0_rk, &
                    2.0_rk, 1.5_rk, &
                    3.0_rk, 1.0_rk, &
                    4.0_rk, 1.0_rk, &
                    5.0_rk, 0.0_rk], shape(points))

  !> global interpolation, centripetal parameterization (default)
  call crv%interpolate(points, degree)

  write(*,'("Order            : ", I0)') crv%order
  write(*,'("Control points   : ", I0)') size(crv%c_points, dim=2)
  write(*,'("Knot vector      : ", *(F6.3))') crv%knot_vector

  !> evaluate curve at equidistant parameters in [0,1]
  allocate(res_pts(2,nres))
  do i = 1, nres
    para = real(i-1, rk)/real(nres-1, rk)
    res_pts(:,i) = crv%evaluate(para)
    write(*,'("  u = ", F5.2, "  ->  (", F8.4, ",", F8.4, ")")') para, res_pts(:,i)
  end do

end program example_BSpline_minimal
