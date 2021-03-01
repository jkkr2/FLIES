module example_data
  implicit none

  private
  public :: get_example_data

   interface get_example_data
    module procedure get_curve_example_data
    module procedure get_surface_example_data
  end interface get_example_data

  contains


  !####################################################################################################
  !>@brief Provides example data.
  !!@author Johannes Rieke
  !!@version 01.03.2021
  !####################################################################################################
  subroutine get_curve_example_data(example_curve,curve_example,degree,plt_filename)
    use F_NURBS_precision, only : rk
    implicit none
    integer              , intent(in   ) :: example_curve        !< number of example curve/point
    real(rk), allocatable, intent(  out) :: curve_example(:,:)   !< the point array
    character(len=*)     , intent(inout) :: plt_filename         !< name of the file for pyplot-fortran
    integer              , intent(  out) :: degree               !< desired degree of spline interpolation

    character(len=*), parameter :: validation_folder='./validation/'

    if (example_curve == 1) then

      ! *** Data set 1 of Haron2012
      degree = 3
      allocate(curve_example(3,10))
      curve_example(1:3, 1)=[0.580720_rk, 2.086880_rk, 0.00000_rk]
      curve_example(1:3, 2)=[3.507550_rk, 2.057340_rk, 0.00000_rk]
      curve_example(1:3, 3)=[5.365850_rk, 3.240510_rk, 0.00000_rk]
      curve_example(1:3, 4)=[7.642280_rk, 6.742730_rk, 0.00000_rk]
      curve_example(1:3, 5)=[9.407670_rk, 7.797160_rk, 0.00000_rk]
      curve_example(1:3, 6)=[11.19630_rk, 7.949490_rk, 0.00000_rk]
      curve_example(1:3, 7)=[13.98370_rk, 6.734560_rk, 0.00000_rk]
      curve_example(1:3, 8)=[15.08595_rk, 4.837520_rk, 0.00000_rk]
      curve_example(1:3, 9)=[16.72470_rk, 2.710410_rk, 0.00000_rk]
      curve_example(1:3,10)=[19.27990_rk, 2.037010_rk, 0.00000_rk]
      plt_filename = validation_folder//'Haron2012_data_set_1.png'

    else if (example_curve == 2) then
      ! *** Data set 2 of Haron2012
      degree = 3
      allocate(curve_example(3,7))
      curve_example(1:3,1)=[1.8376100_rk, 1.33271_rk, 0.00000_rk]
      curve_example(1:3,2)=[0.7264960_rk, 2.65040_rk, 0.00000_rk]
      curve_example(1:3,3)=[4.8290600_rk, 7.40482_rk, 0.00000_rk]
      curve_example(1:3,4)=[5.1282100_rk, 7.15185_rk, 0.00000_rk]
      curve_example(1:3,5)=[8.4188000_rk, 1.62069_rk, 0.00000_rk]
      curve_example(1:3,6)=[8.8461500_rk, 2.08095_rk, 0.00000_rk]
      curve_example(1:3,7)=[9.4444400_rk, 6.46124_rk, 0.00000_rk]
      plt_filename = validation_folder//'Haron2012_data_set_2.png'

    else if (example_curve == 3) then
      ! *** Data set 3 of Haron2012
      degree = 3
      allocate(curve_example(3,8))
      curve_example(1:3,1)=[0.0_rk, 9.0_rk, 0.00000_rk]
      curve_example(1:3,2)=[0.0_rk, 5.0_rk, 0.00000_rk]
      curve_example(1:3,3)=[0.0_rk, 3.0_rk, 0.00000_rk]
      curve_example(1:3,4)=[0.0_rk, 1.0_rk, 0.00000_rk]
      curve_example(1:3,5)=[1.0_rk, 0.0_rk, 0.00000_rk]
      curve_example(1:3,6)=[3.0_rk, 0.0_rk, 0.00000_rk]
      curve_example(1:3,7)=[5.0_rk, 0.0_rk, 0.00000_rk]
      curve_example(1:3,8)=[9.0_rk, 0.0_rk, 0.00000_rk]
      plt_filename = validation_folder//'Haron2012_data_set_3.png'


    else if (example_curve == 4) then
      !*** example_curve Ex9.1 from Piegl p.367 ff.
      degree = 3
      allocate(curve_example(3,5))
      curve_example(1:3,1) = [ 0.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,2) = [ 3.000000000000000_rk, 4.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,3) = [-1.000000000000000_rk, 4.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,4) = [-4.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,5) = [-4.000000000000000_rk,-3.000000000000000_rk,0.000000000000000_rk]
      plt_filename = validation_folder//'Piegl1997_example_9.1.png'

    else if (example_curve == 6) then
      ! *** example_curve JRI
      degree = 3
      allocate(curve_example(3,5))
      curve_example(1:3,1) = [ 0.000000000000000_rk, 0.000000000000000_rk,1.000000000000000_rk]
      curve_example(1:3,2) = [ 1.000000000000000_rk, 1.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,3) = [ 2.000000000000000_rk, 1.500000000000000_rk,0.500000000000000_rk]
      curve_example(1:3,4) = [ 3.000000000000000_rk, 1.750000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,5) = [ 4.000000000000000_rk, 2.000000000000000_rk,5.000000000000000_rk]
      plt_filename = validation_folder//'Rieke2018_example_1.png'

    else if (example_curve == 7) then
      ! *** example_curve JRI 2 : line
      degree = 1
      allocate(curve_example(3,2))
      curve_example(1:3,1) = [ 0.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,2) = [ 1.000000000000000_rk, 1.000000000000000_rk,0.000000000000000_rk]
      plt_filename = validation_folder//'Rieke2018_example_2.png'

    else if (example_curve == 8) then
      ! *** example_curve JRI 3 : arc
      degree = 3
      allocate(curve_example(3,4))
      curve_example(1:3,1) = [ 0.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,2) = [ 1.000000000000000_rk, 2.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,3) = [ 5.000000000000000_rk, 2.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,4) = [ 6.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
      plt_filename = validation_folder//'Rieke2018_example_3.png'

    else if (example_curve == 9) then
      ! *** example_curve similar to Piegl Figure 9.8 page 371 : s-arc
      degree = 3
      allocate(curve_example(3,7))
      curve_example(1:3,1) = [ 0.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,2) = [ 1.000000000000000_rk, 2.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,3) = [ 5.000000000000000_rk, 3.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,4) = [ 7.000000000000000_rk, 1.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,5) = [11.000000000000000_rk, 0.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,6) = [13.000000000000000_rk, 5.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,7) = [11.000000000000000_rk, 5.500000000000000_rk,0.000000000000000_rk]
      plt_filename = validation_folder//'Piegl1997_Figure9.8.png'
    else if (example_curve == 10) then
      ! *** arbitrary data
      degree = 3
      allocate(curve_example(3,7))
      curve_example(1:3,1) = [ 0.000000000000000_rk, 0.000000000000000_rk,-5.000000000000000_rk]
      curve_example(1:3,2) = [ 1.000000000000000_rk, 2.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,3) = [ 5.000000000000000_rk, 3.000000000000000_rk,7.000000000000000_rk]
      curve_example(1:3,4) = [ 7.000000000000000_rk, 1.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,5) = [11.000000000000000_rk, 0.000000000000000_rk,3.000000000000000_rk]
      curve_example(1:3,6) = [13.000000000000000_rk, 5.000000000000000_rk,0.000000000000000_rk]
      curve_example(1:3,7) = [11.000000000000000_rk, 5.500000000000000_rk,1.000000000000000_rk]
      plt_filename = validation_folder//'Arbitrary_data.png'
    end if

  end subroutine get_curve_example_data


  !####################################################################################################
  !>@brief Provides example data for surfaces.
  !!@author Johannes Rieke
  !!@version 0.1
  !!@date 10.11.2018
  !####################################################################################################
  subroutine get_surface_example_data(example_surface,surface_points,degree_s)
    use F_NURBS_precision, only : rk
    implicit none
    integer              , intent(in   ) :: example_surface
    real(rk), allocatable, intent(  out) :: surface_points(:,:,:)
    integer              , intent(  out) :: degree_s(2)

    if (example_surface == 1) then

      ! *** Data set 1 of Haron2012 as surface
      degree_s = [3,1]
      allocate(surface_points(3,10,3))
      surface_points(1:3, 1, 1)=[0.580720_rk, 2.086880_rk, 0.00000_rk]
      surface_points(1:3, 2, 1)=[3.507550_rk, 2.057340_rk, 0.00000_rk]
      surface_points(1:3, 3, 1)=[5.365850_rk, 3.240510_rk, 0.00000_rk]
      surface_points(1:3, 4, 1)=[7.642280_rk, 6.742730_rk, 0.00000_rk]
      surface_points(1:3, 5, 1)=[9.407670_rk, 7.797160_rk, 0.00000_rk]
      surface_points(1:3, 6, 1)=[11.19630_rk, 7.949490_rk, 0.00000_rk]
      surface_points(1:3, 7, 1)=[13.98370_rk, 6.734560_rk, 0.00000_rk]
      surface_points(1:3, 8, 1)=[15.08595_rk, 4.837520_rk, 0.00000_rk]
      surface_points(1:3, 9, 1)=[16.72470_rk, 2.710410_rk, 0.00000_rk]
      surface_points(1:3,10, 1)=[19.27990_rk, 2.037010_rk, 0.00000_rk]
      surface_points(1:3, 1, 2)=[0.580720_rk, 2.086880_rk, 1.00000_rk]
      surface_points(1:3, 2, 2)=[3.507550_rk, 2.057340_rk, 1.00000_rk]
      surface_points(1:3, 3, 2)=[5.365850_rk, 3.240510_rk, 1.00000_rk]
      surface_points(1:3, 4, 2)=[7.642280_rk, 6.742730_rk, 1.00000_rk]
      surface_points(1:3, 5, 2)=[9.407670_rk, 7.797160_rk, 1.00000_rk]
      surface_points(1:3, 6, 2)=[11.19630_rk, 7.949490_rk, 1.00000_rk]
      surface_points(1:3, 7, 2)=[13.98370_rk, 6.734560_rk, 1.00000_rk]
      surface_points(1:3, 8, 2)=[15.08595_rk, 4.837520_rk, 1.00000_rk]
      surface_points(1:3, 9, 2)=[16.72470_rk, 2.710410_rk, 1.00000_rk]
      surface_points(1:3,10, 2)=[19.27990_rk, 2.037010_rk, 1.00000_rk]
      surface_points(1:3, 1, 3)=[0.580720_rk, 2.086880_rk, 2.00000_rk]
      surface_points(1:3, 2, 3)=[3.507550_rk, 2.057340_rk, 2.00000_rk]
      surface_points(1:3, 3, 3)=[5.365850_rk, 3.240510_rk, 2.00000_rk]
      surface_points(1:3, 4, 3)=[7.642280_rk, 6.742730_rk, 2.00000_rk]
      surface_points(1:3, 5, 3)=[9.407670_rk, 7.797160_rk, 2.00000_rk]
      surface_points(1:3, 6, 3)=[11.19630_rk, 7.949490_rk, 2.00000_rk]
      surface_points(1:3, 7, 3)=[13.98370_rk, 6.734560_rk, 2.00000_rk]
      surface_points(1:3, 8, 3)=[15.08595_rk, 4.837520_rk, 2.00000_rk]
      surface_points(1:3, 9, 3)=[16.72470_rk, 2.710410_rk, 2.00000_rk]
      surface_points(1:3,10, 3)=[19.27990_rk, 2.037010_rk, 2.00000_rk]
    end if

  end subroutine get_surface_example_data

end module  example_data
