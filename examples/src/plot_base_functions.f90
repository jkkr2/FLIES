module mod_plot_base_functions
  implicit none

  private

  public :: plot_base_functions
  public :: plot_base_functions_der


  contains


  !####################################################################################################
  !>@brief Plots all given basis functions.
  !!
  !!@author  Johannes Rieke
  !!@version 0.3
  !!@date    16.03.2021
  !####################################################################################################
  subroutine plot_base_functions(order,knot_vector,basis_functions)
    use FLIES_precision, only: rk
    use FLIES_core_basis_functions, only : bas_func_t
    use example_data, only : example_output_dir
    use pyplot_module

    ! parameter
    integer         , intent(in) :: order
    real(rk)        , intent(in) :: knot_vector(:)
    type(bas_func_t), intent(in) :: basis_functions

    ! locals
    integer                     :: i, j
    integer                     :: num_knots
    type(pyplot)                :: plt   !! pytplot handler
    character(len=2)            :: t_order
    character(len=200)          :: title
    character(len=100)          :: t_knot_vector
    character(len=200)          :: filename
    character(len=20)           :: label
    character(len=5), parameter :: line_style(18) = ['C0-o ','C1-o ','C2-o ','C3-o ','C4-o ','C5-o ', &
                                                     'C0:o ','C1:o ','C2:o ','C3:o ','C4:o ','C5:o ', &
                                                     'C0.-o','C1.-o','C2.-o','C3.-o','C4.-o','C5.-o']

    !
    ! ### number of knots
    num_knots = size(knot_vector,dim=1)

    !
    ! ### create title
    write(t_knot_vector,'(F6.3,*(";",F6.3))') knot_vector(1), knot_vector(2:num_knots)
    title = 'Plot of basis functions for knot vector$=['//trim(t_knot_vector)//']$ \n with order'


    !
    ! ### use python plotter for visualization
    do i = 1, order
      write(t_order,'(i0.2)') i
      filename = example_output_dir//'basis_func_order_'//t_order//'.png'
      call plt%initialize(grid=.true.,xlabel='x dim',figsize=[15,10],&
                         title=trim(title)//' '//t_order,legend=.true.,axis_equal=.true.)
      do j = order-(i-1), num_knots-order
        write(label,'("$N_{",i0,",",i0,"}$")') j, i
        call plt%add_plot(basis_functions%para_data,basis_functions%bas_func(:,j,i),label=trim(label),linestyle=trim(line_style(j)),markersize=0,linewidth=1) ! , xlim=[0.0_rk, 1.0_rk], ylim=[0.0_rk, 1.0_rk]
      end do
      !call plt%showfig(pyfile='plottest.py')
      call plt%savefig(figfile=trim(filename),dpi='150')

    end do

    return

  end subroutine plot_base_functions



  !####################################################################################################
  !>@brief Plots all given basis functions at highest order from 0th derivativ to kth derivative.
  !!
  !!@author  Johannes Rieke
  !!@version 0.3
  !!@date    16.03.2021
  !####################################################################################################
  subroutine plot_base_functions_der(order,kth_deriv,knot_vector,basis_functions)
    use FLIES_precision, only: rk
    use FLIES_core_basis_functions, only : bas_func_t
    use example_data, only : example_output_dir
    use pyplot_module

    ! parameter
    integer         , intent(in) :: kth_deriv
    integer         , intent(in) :: order
    real(rk)        , intent(in) :: knot_vector(:)
    type(bas_func_t), intent(in) :: basis_functions

    ! locals
    integer                     :: i, j
    integer                     :: num_knots
    type(pyplot)                :: plt   !! pytplot handler
    character(len=2)            :: t_order
    character(len=2)            :: t_deriv
    character(len=200)          :: title
    character(len=100)          :: t_knot_vector
    character(len=200)          :: filename
    character(len=20)           :: label
    character(len=5), parameter :: line_style(18) = ['C0-o ','C1-o ','C2-o ','C3-o ','C4-o ','C5-o ', &
                                                     'C0:o ','C1:o ','C2:o ','C3:o ','C4:o ','C5:o ', &
                                                     'C0.-o','C1.-o','C2.-o','C3.-o','C4.-o','C5.-o']

    !
    ! ### number of knots
    num_knots = size(knot_vector,dim=1)

    !
    ! ### create title
    write(t_knot_vector,'(F6.3,*(";",F6.3))') knot_vector(1), knot_vector(2:num_knots)
    title = 'Plot of basis functions for knot vector$=['//trim(t_knot_vector)//']$ \n with order'


    !
    ! ### use python plotter for visualization
    do i = 1, kth_deriv+1
      write(t_deriv,'(i0.2)') i-1
      write(t_order,'(i0.2)') order
      filename = example_output_dir//'basis_func_deriv_'//t_deriv//'.png'
      call plt%initialize(grid=.true.,xlabel='x dim',figsize=[15,10],&
                         title=trim(title)//' '//t_order//' derivative '//t_deriv,legend=.true.,axis_equal=.true.)
      do j = 1, num_knots-order
        write(label,'("$N_{",i0,",",i0,"}^{(",i0,")}$")') j, order, (i-1)
        call plt%add_plot(basis_functions%para_data,basis_functions%bas_func(:,j,i),label=trim(label),linestyle=trim(line_style(j)),markersize=0,linewidth=1) ! , xlim=[0.0_rk, 1.0_rk], ylim=[0.0_rk, 1.0_rk]
      end do
      !call plt%showfig(pyfile='plottest.py')
      call plt%savefig(figfile=trim(filename),dpi='150')

    end do

    return

  end subroutine plot_base_functions_der


end module mod_plot_base_functions
