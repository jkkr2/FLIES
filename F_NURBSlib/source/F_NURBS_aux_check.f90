!####################################################################################################
!>@brief This module contains routines for checking the input point list for curve and
!!       surface B-Spline natural interpolation.
!>@author Johannes Rieke
!!@version 0.1
!!@date 10.12.2017
!!@remark initial ugly version
!####################################################################################################
module F_NURBS_aux_check
  use F_NURBS_precision, only : rk
  implicit none

  private

  public :: check_cvr_point_list
  public :: check_srf_point_list

  contains


  !####################################################################################################
  !>@brief Checks curve point list. Curve version.
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 10.12.2017
  !####################################################################################################
  function check_cvr_point_list(degree, curve_point_list)
    implicit none
    ! parameter
    integer                 , intent(in) :: degree           !< desired degree of b-spline
    real(rk), dimension(:,:), intent(in) :: curve_point_list !< index i -> coordinate, index j -> point
    integer                              :: check_cvr_point_list
    ! locals
    integer                              :: i_dim, j_dim

    ! initialize
    check_cvr_point_list = 0

    ! get dimensions
    i_dim = size(curve_point_list,dim=1)
    j_dim = size(curve_point_list,dim=2)

    if (i_dim < 2) then
      ! check on valid dimension (2D, 3D, 4D, ...)
      write(*,'("ERROR(check_cvr_point_list): curve point list has an invalid structure.")')
      write(*,'("The first dimension of the array defines the space: 2=2D, 3=3D.")')
      write(*,'("The actual array has an invalid dimension:",i8)') i_dim
      check_cvr_point_list = -1
    else if (j_dim < 2) then
      ! check on valid number of points
      write(*,'("ERROR(check_cvr_point_list): curve point list has an invalid structure.")')
      write(*,'("The second dimension of the array defines the number of points.")')
      write(*,'("The actual array has less than two points:",i8)') j_dim
      check_cvr_point_list = -2
    else if (i_dim < 2 .and. j_dim < 2) then
      write(*,'("ERROR(check_cvr_point_list): curve point list has an invalid structure.")')
      write(*,'("The first dimension of the array defines the space: 2=2D, 3=3D.")')
      write(*,'("The actual array has an invalid dimension:",i8)') i_dim
      write(*,'("The second dimension of the array defines the number of points.")')
      write(*,'("The actual array has less than two points:",i8)') j_dim
      check_cvr_point_list = -3
    else if (j_dim-1 < degree) then
      write(*,'("ERROR(check_cvr_point_list): curve point list contains only ",i5," points, but a degree of ",i5," is choosen.")') j_dim, degree
      write(*,'("The degree must be lower or equal the number of points - 1!")')
      check_cvr_point_list = -4
    end if

    return
  end function check_cvr_point_list


  !####################################################################################################
  !>@brief Checks surface grid point list.
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 14.12.2017
  !####################################################################################################
  function check_srf_point_list(degree, grid_point_list)
    implicit none
    ! parameter
    integer , dimension(:    ), intent(in) :: degree           !< desired degree of b-spline
    real(rk), dimension(:,:,:), intent(in) :: grid_point_list  !< index i -> coordinate, index j -> point
    integer                                :: check_srf_point_list
    ! locals
    integer                                :: i_dim, j_dim, k_dim

    ! initialize
    check_srf_point_list = 0

    ! get dimensions
    i_dim = size(grid_point_list,dim=1)
    j_dim = size(grid_point_list,dim=2)
    k_dim = size(grid_point_list,dim=3)

    if (i_dim < 3) then
      ! check on valid dimension (2D, 3D, 4D, ...)
      write(*,'("ERROR(check_srf_point_list): surface grid point list has an invalid structure.")')
      write(*,'("The first dimension of the array defines the space: 3=3D.")')
      write(*,'("The actual array has an invalid dimension:",i8)') i_dim
      check_srf_point_list = -1
    else if (j_dim < 2) then
      ! check on valid number of points
      write(*,'("ERROR(check_srf_point_list): surface grid point list has an invalid structure.")')
      write(*,'("The second dimension of the array defines the number of points in first direction.")')
      write(*,'("The actual array has less than two points:",i8)') j_dim
      check_srf_point_list = -2
    else if (k_dim < 2) then
      ! check on valid number of points
      write(*,'("ERROR(check_srf_point_list): surface grid point list has an invalid structure.")')
      write(*,'("The third dimension of the array defines the number of points in second direction.")')
      write(*,'("The actual array has less than two points:",i8)') k_dim
      check_srf_point_list = -2
    else if (i_dim < 2 .and. j_dim < 2) then
      write(*,'("ERROR(check_srf_point_list): surface grid point list has an invalid structure.")')
      write(*,'("The first dimension of the array defines the space: 3=3D.")')
      write(*,'("The actual array has an invalid dimension:",i8)') i_dim
      write(*,'("The second dimension of the array defines the number of points in first direction.")')
      write(*,'("The actual array has less than two points:",i8)') j_dim
      check_srf_point_list = -3
    else if (j_dim-1 < degree(1)) then
      write(*,'("ERROR(check_srf_point_list): surface grid point list contains only ",i5," points, but a degree of ",i5," is choosen.")') j_dim, degree(1)
      write(*,'("The degree must be lower or equal the number of points - 1!")')
      check_srf_point_list = -4
    else if (k_dim-1 < degree(2)) then
      write(*,'("ERROR(check_srf_point_list): surface grid point list contains only ",i5," points, but a degree of ",i5," is choosen.")') k_dim, degree(2)
      write(*,'("The degree must be lower or equal the number of points - 1!")')
      check_srf_point_list = -5
    end if

    return
  end function check_srf_point_list


end module F_NURBS_aux_check
