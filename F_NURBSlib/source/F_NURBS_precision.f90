!####################################################################################################
!>@brief Precision module.
!>@author Johannes Rieke
!!@version 0.1
!!@date 31.09.2018
!####################################################################################################
module F_NURBS_precision
  implicit none

  public
  integer , parameter :: i16 = selected_int_kind (     R=   4) !< 16bit integer [-10*3  ,10**3 ]
  integer , parameter :: i32 = selected_int_kind (     R=   9) !< 32bit integer [-10**9 ,10**9 ]
  integer , parameter :: i64 = selected_int_kind (     R=  12) !< 64bit integer [-10**12,10**12]
  integer , parameter :: sp  = selected_real_kind(P= 6,R=  37) !< floating point single precision parameter
  integer , parameter :: dp  = selected_real_kind(P=15,R= 307) !< floating point double precision parameter
  integer , parameter :: qp  = selected_real_kind(P=33,R=4931) !< floating point quad   precision parameter

  integer , parameter :: rk = dp                              !< floating point precision parameter, double precision as default


  real(rk), parameter :: EPS = 1.0e-12_rk                     !< GLOBAL parameter for epsilon

end module F_NURBS_precision
