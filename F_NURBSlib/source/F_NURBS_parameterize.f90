!####################################################################################################
!>@brief This module contains routines for parameterization of input point list for curve and
!!       surface B-Spline natural interpolation.
!>@author Johannes Rieke
!!@version 0.2
!!@date 14.10.2017
!!@remark Found useful source of inspiration here: https://www.cs.mtu.edu/~shene/COURSES/cs3621/NOTES/
!####################################################################################################
module F_NURBS_parameterize
  use F_NURBS_precision, only : rk
  implicit none

  private

  public :: parameterize_curve_points
  public :: approx_crv_length

  contains


  !####################################################################################################
  !>@brief Calculates the approximate curve arc lenght by the chord length method according to Piegl page 364/365,
  !!       equation (9.4) @cite Piegl1997. The chord length method is using the Euclidian distance.
  !>@author  Johannes Rieke
  !!@version 0.1
  !!@date    21.11.2020
  !####################################################################################################
  function approx_crv_length(curve_point_list)
    implicit none
    ! parameter
    real(rk), intent(in) :: curve_point_list(:,:) !< index i -> coordinate, index j -> point
    real(rk)             :: approx_crv_length
    ! locals
    integer                             :: i, i_dim
    real(rk), allocatable, dimension(:) :: crv_seg_length

    i_dim = size(curve_point_list,dim=2)
    allocate(crv_seg_length(i_dim-1))
    !$omp parallel do private(i)
    do i = 1, i_dim-1
      crv_seg_length(i) = norm2(curve_point_list(:,i+1)-curve_point_list(:,i))
    end do
    !$omp end parallel do
    approx_crv_length = sum(crv_seg_length)

    return

  end function approx_crv_length

  !####################################################################################################
  !>@brief Derive parameters from point list by chord length or centripetal method defined by optional
  !!       argument method. As default the centripetal method is defined.
  !>@author Johannes Rieke
  !!@version 0.2
  !!@date 21.11.2020
  !####################################################################################################
  subroutine parameterize_curve_points(curve_point_list, parameter_list, method)
    implicit none
    ! parameter
    real(rk), dimension(:,:)             , intent(in   ) :: curve_point_list !< index i -> coordinate, index j -> point
    real(rk), dimension(:  ), allocatable, intent(  out) :: parameter_list   !< parameterized parameter
    character(len=*)        , optional   , intent(in   ) :: method           !< method for parameterization
                                                                             !! 'chord_length',
                                                                             !! 'centripetal'
    ! local
    character(len=*), parameter   :: method_default = 'centripetal'
    character(len=:), allocatable :: method_actual

    !>@todo check, if data contains valid points

    if(present(method)) then
      method_actual = method
    else
      method_actual = method_default
    end if

    if (method_actual == 'chord_length') then
      ! chord length method
      call parameterize_curve_points_chord_length(curve_point_list, parameter_list)
    else
      ! centripetal method for all other input
      call parameterize_curve_points_centripetal(curve_point_list, parameter_list)
    end if

    return
  end subroutine parameterize_curve_points

  !####################################################################################################
  !>@brief Derive parameters from point list by chord length method according to Piegl page 364/365,
  !!       equation (9.4 and 9.5) @cite Piegl1997. The chord length method is using the Euclidian distance.
  !>@author Johannes Rieke
  !!@version 0.2
  !!@date 08.01.2018
  !####################################################################################################
  subroutine parameterize_curve_points_chord_length(curve_point_list, parameter_list)
    implicit none
    ! parameter
    real(rk), dimension(:,:)             , intent(in   ) :: curve_point_list !< index i -> coordinate, index j -> point
    real(rk), dimension(:  ), allocatable, intent(  out) :: parameter_list   !< parameterized parameter
    ! locals
    integer                             :: i, i_dim
    real(rk), allocatable, dimension(:) :: crv_seg_length
    real(rk)                            :: approx_crv_length

    i_dim = size(curve_point_list,dim=2)

    allocate(crv_seg_length(i_dim-1))
    !$omp parallel do private(i)
    do i = 1, i_dim-1
      crv_seg_length(i) = norm2(curve_point_list(:,i+1)-curve_point_list(:,i))
    end do
    !$omp end parallel do
    approx_crv_length = sum(crv_seg_length)

    if(allocated(parameter_list)) deallocate(parameter_list)
    allocate(parameter_list(i_dim))

    parameter_list(1    ) = 0.0_rk
    parameter_list(i_dim) = 1.0_rk
    do i = 2, i_dim-1
      parameter_list(i) = parameter_list(i-1) + crv_seg_length(i-1)/approx_crv_length
    end do

    deallocate(crv_seg_length)
    return
  end subroutine parameterize_curve_points_chord_length

  !####################################################################################################
  !>@brief Derive parameters from point list by centripetal method according to Piegl page 365,
  !!       equation (9.6) @cite Piegl1997. The centripetal method uses the square root of the Euclidian
  !!       distance.
  !>@author Johannes Rieke
  !!@version 0.1
  !!@date 02.07.2017
  !####################################################################################################
  subroutine parameterize_curve_points_centripetal(curve_point_list, parameter_list)
    implicit none
    ! parameter
    real(rk), dimension(:,:)             , intent(in   ) :: curve_point_list !< index i -> coordinate, index j -> point
    real(rk), dimension(:  ), allocatable, intent(  out) :: parameter_list   !< parameterized parameter
    ! locals
    integer                             :: i, i_dim
    real(rk), allocatable, dimension(:) :: crv_seg_length
    real(rk)                            :: approx_crv_length

    i_dim = size(curve_point_list,dim=2)

    allocate(crv_seg_length(i_dim-1))
    !$omp parallel do private(i)
    do i = 1, i_dim-1
      crv_seg_length(i) = sqrt(norm2(curve_point_list(:,i+1)-curve_point_list(:,i)))
    end do
    !$omp end parallel do
    approx_crv_length = sum(crv_seg_length)

    if(allocated(parameter_list)) deallocate(parameter_list)
    allocate(parameter_list(i_dim))

    parameter_list(1    ) = 0.0_rk
    parameter_list(i_dim) = 1.0_rk
    do i = 2, i_dim-1
      parameter_list(i) = parameter_list(i-1) + crv_seg_length(i-1)/approx_crv_length
    end do

    deallocate(crv_seg_length)
    return
  end subroutine parameterize_curve_points_centripetal

  !####################################################################################################
!  !>@brief Derive parameters from point list by hybrid method according to Shamsuddin2004.
!  !!       S. M. H. Shamsuddin and M. A. Ahmed, "A hybrid parameterization method for NURBS," in
!  !!       Proceedings of the International Conference on Computer Graphics, Imaging and Visualization (CGIV '04),
!  !!       pp. 15-20, July 2004.
!  !>@author Johannes Rieke
!  !!@version 0.1
!  !!@date 10.07.2017
!  !####################################################################################################
!  subroutine parameterize_curve_points_hybrid(curve_point_list, parameter_list)
!    implicit none
!    ! parameter
!    real(rk), dimension(:,:)             , intent(in   ) :: curve_point_list !< index i -> coordinate, index j -> point
!    real(rk), dimension(:  ), allocatable, intent(  out) :: parameter_list   !< parameterized parameter
!    ! locals
!    integer                             :: i, i_dim
!    real(rk), allocatable, dimension(:) :: crv_seg_length
!    real(rk)                            :: approx_crv_length
!
!    i_dim = size(curve_point_list,dim=2)
!
!    allocate(crv_seg_length(i_dim-1))
!    !$omp parallel do
!    do i = 1, i_dim-1
!      crv_seg_length(i) = sqrt(norm2(curve_point_list(:,i+1)-curve_point_list(:,i)))
!    end do
!    !$omp end parallel do
!    approx_crv_length = sum(crv_seg_length)
!
!    if(allocated(parameter_list)) deallocate(parameter_list)
!    allocate(parameter_list(i_dim))
!
!    parameter_list(1    ) = 0.0_rk
!    parameter_list(i_dim) = 1.0_rk
!    do i = 2, i_dim-1
!      parameter_list(i) = parameter_list(i-1) + crv_seg_length(i-1)/approx_crv_length
!    end do
!
!    deallocate(crv_seg_length)
!    return
!  end subroutine parameterize_curve_points_hybrid


end module F_NURBS_parameterize
