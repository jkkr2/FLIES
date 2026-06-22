!####################################################################################################
!>@brief This module supplies subroutines converting and writing DT_NURBS entities into <BR>
!!<ul>
!!<li>ANSI IGES v5.3 format (ASCII),</li>
!!<li>OpenCascade BREP ASCII format (curves work, surfaces not)</li>
!!</ul>
!!<b>Theory</b> <BR> <ul>
!! <li> Initial Graphics Exchange Specification - IGES 5.3, US Product Data Association 1996 </li>
!! <li> http://www.opencascade.com/doc/occt-6.7.0/overview/html/occt_brep_format.html </li>
!! <li> DT_NURBS Reference Manual, 2003 </li>
!!</ul>
!>@author  Johannes Rieke
!!@version 0.1
!!@date    28.02.2021
!####################################################################################################
module FLIES_export
  use FLIES_precision, only: rk
  implicit none

  private

  !> IGES global section struct taken from manual
  type global_type
    character(len=3)              :: para_delimiter_char='1H,'  !<  1 Parameter delimiter character.
    character(len=3)              :: rec_delimiter_char='1H;'   !<  2 Record delimiter character.
    character(len=7)              :: product_ID_send='5HFLIES'  !<  3 Product identification from sending system
    character(len=:), allocatable :: filename                   !<  4 File name
    character(len=7)              :: sys_ID='5HFLIES'           !<  5 Native System ID
    character(len=5)              :: prep_vers='3H0.1'          !<  6 Preprocessor version
    integer                       :: int_bin_bits=32            !<  7 Number of binary bits for integer representation
    integer                       :: max_power_sp=38            !<  8 Maximum power often representable in a single-precision floating point number on the sending system
    integer                       :: max_digits_sp=7            !<  9 Number of significant digits in a single-precision floating point number on the sending system
    integer                       :: max_power_dp=306           !< 10 Maximum power of ten representable in a double-precision floating point number on the sending system
    integer                       :: max_digits_dp=15           !< 11 Number of significant digits in a double-precision floating point number on the sending system
    character(len=3)              :: product_ID_rec='1H0'       !< 12 Product identification for the receiving system
    real(rk)                      :: scale=1.0_rk               !< 13 Model space scale
    integer                       :: unit_flag=6                !< 14 Units flag 1=inches, 2=mm, 4=feet, 6=meters, 7=km
    character(len=4)              :: unit_name='1HM'            !< 15 Units Name
    integer                       :: max_num_lineweights=1      !< 16 Maximum number of line weight gradations. Refer to the Directory Entry Parameter 12.
    real(rk)                      :: line_width=0.3333E-02_rk   !< 17 Width of maximum line weight in units. Refer to the Directory Entry Parameter 12 (see Section 2.2.4.4.12) for use of this parameter.
    character(len=18)             :: date_time                  !< 18 Date and time of exchange file generation <BR> 15HYYYYMMDD.HHNNSS or 13HYYMMDD.HHNNSS where: <BR> YYYY or YY is 4 or 2 digit year HH is hour (00-23) <BR> MM is month (01-12) NN is minute (00-59) <BR> DD is day (01-31) SS is second (00-59)
    real(rk)                      :: precision=1.0E-8_rk        !< 19 Minimum user-intended resolution or granularity of the model in units specified by Parameter 14.
    real(rk)                      :: max_model_dimension=1E6_rk !< 20 Approximate maximum coordinate value occurring in the model in units specified by Parameter 14.
    character(len=:), allocatable :: author                     !< 21 Name of author
    character(len=6)              :: orga_name='4HNONE'         !< 22 Author's organization
    integer                       :: flag_spec  = 11            !< 23 Flag value corresponding to the version of the Specification to which this file complies. 11 -> V5.3
    integer                       :: flag_draft = 6             !< 24 Flag value corresponding to the drafting standard to which this file complies, if any. 6 -> DIN
    character(len=18)             :: date_time_creation         !< 25 Date and time the model was created or last modified, in same format as field 18.
    character(len=3)              :: spec_description='1H0'     !< Descriptor indicating application protocol, application subset, Mil-specification or user-defined protocol or subset, if any.
  end type global_type

  !> Generic interface for IGES export
  interface export_to_iges
    module procedure export_to_iges_curve
    module procedure export_to_iges_curve_scalar
    module procedure export_to_iges_surface
    module procedure export_to_iges_surface_scalar
  end interface export_to_iges

  public  :: export_to_iges
  public  :: export_to_iges_curve
  public  :: export_to_iges_surface
  public  :: export_to_brep_curve
  public  :: export_curve_points_to_vtk


  contains


  !####################################################################################################
  !>@brief Converts a b-spline entity in 3D space into the IGES format.
  !!@author  J.Rieke
  !!@version 0.1
  !!@date    28.02.2021
  !####################################################################################################
  subroutine export_to_iges_curve(curve_objects, filename, export_unit)
    use FLIES_core_curve, only : b_spline_curve
    implicit none
    ! parameter
    class(b_spline_curve), intent(in)           :: curve_objects(:) !< FLIES curve objects
    character(len=*)     , intent(in)           :: filename         !< filename for iges file without file typ end
    character(len=*)     , intent(in), optional :: export_unit      !< unit for IGES file (m, mm, in, ft, km), default = m

    ! locals
    type(global_type)                     :: IGES_global
    integer                               :: i, j, k
    integer                               :: uio
    character(len=*), parameter           :: file_extension = '.igs'
    character(len=72)                     :: t_field_72
    character(len=2000)                   :: t_field_big
    character(len=*), parameter           :: Start_Section     = 'S'
    character(len=*), parameter           :: Global_Section    = 'G'
    character(len=*), parameter           :: Directory_Section = 'D'
    character(len=*), parameter           :: Parameter_Section = 'P'
    integer, parameter                    :: IGES_curve_entity = 126 !< Rational B-Spline Curve

    integer, parameter                    :: nmax = 1

    integer                               :: i_rational
    integer                               :: num_entities, num_para
    integer                               :: IGES_start, IGES_end

    integer, dimension(2000)              :: comma_index
    integer, dimension(0:20)              :: g_linebreaks
    integer                               :: min_pos, max_pos
    integer                               :: s_count, g_count, d_count, p_count
    integer                               :: remainder

    character(len=8)                      :: t0date
    character(len=10)                     :: t0time
    character(len=80)                     :: t0user, tdummy
    integer                               :: ilen, istatus
    real(rk), dimension(:), allocatable   :: r1dummy

    character(len=*), parameter           :: csubr='nurbs_to_iges_curve'

    ! --------------------------------------------------------------------------------------------------
    num_entities = size(curve_objects,dim=1)


    !>2.0 write file
    open(newunit=uio,file=trim(filename)//file_extension)

    !>2.1 start section
    t_field_72 = 'IGES Export from FLIES'
    write(uio,'(a,i0.7)') t_field_72//Start_Section, 1
    s_count = 1

    !----------------------------------------------------------------------------------------------
    !>2.2 global section

    ! date and time
    call DATE_AND_TIME(t0date,t0time)
    IGES_global%date_time='15H'//t0date(1:8)//'.'//t0time(1:6)
    IGES_global%date_time_creation = IGES_global%date_time

    ! user name
    call get_environment_variable('USERNAME', t0user, ilen, istatus)
    write(tdummy,'(i0)') ilen
    allocate(character(len=ilen+len_trim(tdummy)+1)::IGES_global%author)
    write(IGES_global%author(1:ilen+len_trim(tdummy)+1),'(a)') trim(tdummy)//'H'//t0user(1:ilen)

    ! unit
    ! flag 1=inches, 2=mm, 4=feet, 6=meters, 7=km
    if (present(export_unit)) then
      select case (trim(adjustl(export_unit)))
      case ('m', 'M')
        IGES_global%unit_name = '1HM'
        IGES_global%unit_flag = 6
      case ('mm', 'MM')
        IGES_global%unit_name = '2HMM'
        IGES_global%unit_flag = 2
      case ('in', 'IN')
        IGES_global%unit_name = '2HIN'
        IGES_global%unit_flag = 1
      case ('ft', 'FT')
        IGES_global%unit_name = '2HFT'
        IGES_global%unit_flag = 4
      case ('km', 'KM')
        IGES_global%unit_name = '2HKM'
        IGES_global%unit_flag = 7
      end select
    end if

    ! filename: limit to maximum of 60 letters
    i = len_trim(filename)
    if(i.gt.len_trim(t_field_72)) then
      t_field_72 = filename(i-len_trim(t_field_72):i)
      t_field_72 = adjustl(t_field_72)
      i = len_trim(t_field_72)
    else
      t_field_72 = adjustl(filename)
    end if
    if (i.gt.9) then
      ilen = i+3
    else
      ilen = i+2
    end if
    allocate(character(len=ilen)::IGES_global%filename)
    write(IGES_global%filename(1:ilen),'(i0,a)') i,'H'//trim(t_field_72)

    ! write data into text string
    t_field_big = ' '
    j = 1
    i=len_trim(IGES_global%para_delimiter_char)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%para_delimiter_char
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%rec_delimiter_char)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%rec_delimiter_char
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%product_ID_send)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%product_ID_send
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%filename)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%filename
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%sys_ID)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%sys_ID
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%prep_vers)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%prep_vers
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%int_bin_bits
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%int_bin_bits
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%max_power_sp
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%max_power_sp
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%max_digits_sp
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%max_digits_sp
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%max_power_dp
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%max_power_dp
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%max_digits_dp
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%max_digits_dp
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%product_ID_rec)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%product_ID_rec
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(ES14.4)') IGES_global%scale
    tdummy = adjustl(tdummy)
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(a)') trim(tdummy)
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%unit_flag
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%unit_flag
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%unit_name)
    k = j+i-1
    write(t_field_big(j:k),'(a)') trim(IGES_global%unit_name)
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%max_num_lineweights
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%max_num_lineweights
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(ES14.4)') IGES_global%line_width
    tdummy = adjustl(tdummy)
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(a)') trim(tdummy)
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%date_time)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%date_time
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(ES14.4)') IGES_global%precision
    tdummy = adjustl(tdummy)
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(a)') trim(tdummy)
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(ES14.4)') IGES_global%max_model_dimension
    tdummy = adjustl(tdummy)
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(a)') trim(tdummy)
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%author)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%author
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%orga_name)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%orga_name
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%flag_spec
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%flag_spec
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%flag_draft
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%flag_draft
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%date_time_creation)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%date_time_creation
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%spec_description)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%spec_description
    j = k + 1
    t_field_big(j:j)=';'

    ! cut big field into 72 character length
    k = 0
    do i = 1, len_trim(t_field_big)
      if(t_field_big(i:i).eq.',')then
        k = k + 1
        comma_index(k) = i
      end if
    end do
    j = 0
    min_pos = 72
    max_pos = min_pos + 72
    do i = 1, k
      if(comma_index(i).gt.min_pos .and. comma_index(i).lt.max_pos) then
        j = j + 1
        g_linebreaks(j) = comma_index(i-1)
        min_pos = min_pos + 72
        max_pos = min_pos + 72
      end if
    end do
    g_linebreaks(0  ) = j
    g_linebreaks(j+1) = len_trim(t_field_big)

    g_count = 1
    t_field_72 = ' '
    t_field_72 = t_field_big(1:g_linebreaks(1))
    write(uio,'(a,i0.7)') t_field_72//Global_Section,g_count
    do i = 1, g_linebreaks(0)
      g_count = g_count + 1
      t_field_72 = ' '
      t_field_72 = t_field_big(g_linebreaks(i)+1:g_linebreaks(i+1))
      write(uio,'(a,i0.7)') t_field_72//Global_Section,g_count
    end do

    !----------------------------------------------------------------------------------------------
    !----------------------------------------------------------------------------------------------
    !>2.2 Directory Section
    d_count = 0
    IGES_start = 1
    IGES_end   = 1
    do i = 1, num_entities
      IGES_end = IGES_start + curve_objects(i)%num_cpoints-1
      d_count = d_count + 1
      write(uio,'(8I8,I0.8,a,i0.7)') IGES_curve_entity, IGES_start, 0, 0, 0, 0, 0, 0, 0, Directory_Section, d_count
      d_count = d_count + 1
      write(uio,'(5I8,24X,I8,a,i0.7)') IGES_curve_entity, 0, 0, IGES_end,0,0,Directory_Section, d_count
      IGES_start = IGES_end + 1
    end do

    !----------------------------------------------------------------------------------------------
    !----------------------------------------------------------------------------------------------

    !>2.3 Parameter Data
    !!
    !! Index Name   Type     Description
    !! 1     K      Integer  Upper index of sum. See Appendix B
    !! 2     M      Integer  Degree of basis functions
    !! 3     PROP1  Integer  0 = nonplanar, 1 = planar
    !! 4     PROP2  Integer  0 = open curve, 1 = closed curve
    !! 5     PROP3  Integer  0 = rational, 1 = polynomial
    !! 6     PROP4  Integer  0 = nonperiodic, 1 = periodic
    !!
    !! Let N = 1+K-M and A = N+2*M
    !!
    !! 7             T(-M)   Real First value of knot sequence
    !! .             .
    !! .             .
    !! 7+A           T(N+M)  Real Last value of knot sequence
    !! 8+A           W(0)    Real First weight
    !! .             .       .
    !! .             .       .
    !! 8+A+K         W(K)    Real Last weight
    !! 9+A+K         X(0)    Real First control point
    !! 10+A+K        Y(0)    Real
    !! 11+A+K        Z(0)    Real
    !! .             .       .
    !! .             .       .
    !! 9+A+4*K       X(K)    Real Last control point
    !! 10+A+4*K      Y(K)    Real
    !! 11+A+4*K      Z(K)    Real
    !! 12+A+4*K      V(0)    Real Starting parameter value
    !! 13+A+4*K      V(1)    Real file_extension parameter value
    !! 14+A+4*K      XNORM   Real Unit normal (if curve is planar)
    !! 15+A+4*K      YNORM   Real
    !! 16+A+4*K      ZNORM   Real

    p_count = 0
    do i = 1, num_entities

      ! create dummy array for knots, weights, control points, parameter start + end, normal vector
      num_para = curve_objects(i)%num_knots + curve_objects(i)%num_cpoints + 3*curve_objects(i)%num_cpoints + 2 + 3
      allocate(r1dummy(num_para))
      r1dummy(1:curve_objects(i)%num_knots) = curve_objects(i)%knot_vector
      k = curve_objects(i)%num_knots
      r1dummy(k+1:k+curve_objects(i)%num_cpoints) = 1.0_rk
      k = k + curve_objects(i)%num_cpoints
      do j = 1, curve_objects(i)%num_cpoints
        r1dummy(k+1) = curve_objects(i)%c_points(1,j)
        r1dummy(k+2) = curve_objects(i)%c_points(2,j)
        r1dummy(k+3) = curve_objects(i)%c_points(3,j)
        k = k + 3
      end do
      r1dummy(k+1) = curve_objects(i)%parameter_list(1)
      r1dummy(k+2) = curve_objects(i)%parameter_list(size(curve_objects(i)%parameter_list,dim=1))
      k = k + 2
      r1dummy(k+1:k+3) = [0.0_rk,0.0_rk,1.0_rk]

      !>2.3.1 Parameter header
      t_field_72 = ' '
      p_count = p_count + 1
      k = 1
      if (curve_objects(i)%rational) then
        i_rational = 0
      else
        i_rational = 1
      end if
      write(t_field_72,'(7(i0,","))') IGES_curve_entity,curve_objects(i)%num_cpoints-1,curve_objects(i)%order-1,0,0,&
                                                    i_rational,0

      write(uio,'(a,i0.7,a,i0.7)') t_field_72(1:65),(i-1)*2+1,Parameter_Section,p_count
      ! k stays at 1 - we write ALL of r1dummy starting from position 1

      !>2.3.2 knots, weights and coefficients
      do j = 1, (size(r1dummy,dim=1))/4
        p_count = p_count + 1
        write(uio,'(4(ES15.8,","),1X,i0.7,a,i0.7)') r1dummy(k:k+3),(i-1)*2+1,Parameter_Section,p_count
        k = k + 4
      end do
      remainder = mod(size(r1dummy,dim=1),4)
      if (remainder.eq.1) then
        p_count = p_count + 1
        write(uio,'(1(ES15.8,";"),49X,i0.7,a,i0.7)') r1dummy(k),  &
        &                                           (i-1)*2+1,Parameter_Section,p_count
      else if (remainder.eq.2) then
        p_count = p_count + 1
        write(uio,'(ES15.8,",",ES15.8,";",33X,i0.7,a,i0.7)') r1dummy(k:k+1), &
        &                                           (i-1)*2+1,Parameter_Section,p_count
      else if (remainder.eq.3) then
        p_count = p_count + 1
        write(uio,'(2(ES15.8,","),ES15.8,";",17X,i0.7,a,i0.7)') r1dummy(k:k+2), &
        &                                           (i-1)*2+1,Parameter_Section,p_count
      end if
      deallocate(r1dummy)
    end do

    !>2.4 Write Terminate section
    write(uio,'(4(a,i0.7),40X,"T0000001")') Start_Section, s_count, Global_Section, g_count, Directory_Section, d_count, Parameter_Section, p_count

    !>2.5 Close file
    close(uio)

    deallocate(IGES_global%filename)
    deallocate(IGES_global%author)

    return
  end subroutine export_to_iges_curve



  !####################################################################################################
  !>@brief Converts a b-spline surface entity in 3D space into the IGES format.
  !!@author  J.Rieke
  !!@version 0.1
  !!@date    06.05.2026
  !####################################################################################################
  subroutine export_to_iges_surface(surface_objects, filename, export_unit)
    use FLIES_core_surface, only : b_spline_surface
    implicit none
    ! parameter
    class(b_spline_surface), intent(in)           :: surface_objects(:) !< FLIES surface objects
    character(len=*)       , intent(in)           :: filename           !< filename for iges file without file typ end
    character(len=*)       , intent(in), optional :: export_unit        !< unit for IGES file (m, mm, in, ft, km), default = m

    ! locals
    type(global_type)                     :: IGES_global
    integer                               :: i, j, k, l
    integer                               :: uio
    character(len=*), parameter           :: file_extension = '.igs'
    character(len=72)                     :: t_field_72
    character(len=2000)                   :: t_field_big
    character(len=*), parameter           :: Start_Section     = 'S'
    character(len=*), parameter           :: Global_Section    = 'G'
    character(len=*), parameter           :: Directory_Section = 'D'
    character(len=*), parameter           :: Parameter_Section = 'P'
    integer, parameter                    :: IGES_surface_entity = 128 !< Rational B-Spline Surface

    integer                               :: i_rational
    integer                               :: num_entities, num_para
    integer                               :: IGES_start, IGES_end

    integer, dimension(2000)              :: comma_index
    integer, dimension(0:20)              :: g_linebreaks
    integer                               :: min_pos, max_pos
    integer                               :: s_count, g_count, d_count, p_count
    integer                               :: remainder

    character(len=8)                      :: t0date
    character(len=10)                     :: t0time
    character(len=80)                     :: t0user, tdummy
    integer                               :: ilen, istatus
    integer                               :: num_p_lines_entity
    real(rk), dimension(:), allocatable   :: r1dummy

    character(len=*), parameter           :: csubr='nurbs_to_iges_surface'

    ! --------------------------------------------------------------------------------------------------
    num_entities = size(surface_objects,dim=1)


    !>2.0 write file
    open(newunit=uio,file=trim(filename)//file_extension)

    !>2.1 start section
    t_field_72 = 'IGES Export from FLIES'
    write(uio,'(a,i0.7)') t_field_72//Start_Section, 1
    s_count = 1

    !----------------------------------------------------------------------------------------------
    !>2.2 global section
    ! date and time
    call DATE_AND_TIME(t0date,t0time)
    IGES_global%date_time='15H'//t0date(1:8)//'.'//t0time(1:6)
    IGES_global%date_time_creation = IGES_global%date_time
    ! user name
    call get_environment_variable('USERNAME', t0user, ilen, istatus)
    write(tdummy,'(i0)') ilen
    allocate(character(len=ilen+len_trim(tdummy)+1)::IGES_global%author)
    write(IGES_global%author(1:ilen+len_trim(tdummy)+1),'(a)') trim(tdummy)//'H'//t0user(1:ilen)

    ! unit
    ! flag 1=inches, 2=mm, 4=feet, 6=meters, 7=km
    if (present(export_unit)) then
      select case (trim(adjustl(export_unit)))
      case ('m', 'M')
        IGES_global%unit_name = '1HM'
        IGES_global%unit_flag = 6
      case ('mm', 'MM')
        IGES_global%unit_name = '2HMM'
        IGES_global%unit_flag = 2
      case ('in', 'IN')
        IGES_global%unit_name = '2HIN'
        IGES_global%unit_flag = 1
      case ('ft', 'FT')
        IGES_global%unit_name = '2HFT'
        IGES_global%unit_flag = 4
      case ('km', 'KM')
        IGES_global%unit_name = '2HKM'
        IGES_global%unit_flag = 7
      end select
    end if

    ! filename: limit to maximum of 60 letters
    i = len_trim(filename)
    if(i.gt.len_trim(t_field_72)) then
      t_field_72 = filename(i-len_trim(t_field_72):i)
      t_field_72 = adjustl(t_field_72)
      i = len_trim(t_field_72)
    else
      t_field_72 = adjustl(filename)
    end if
    if (i.gt.9) then
      ilen = i+3
    else
      ilen = i+2
    end if
    allocate(character(len=ilen)::IGES_global%filename)
    write(IGES_global%filename(1:ilen),'(i0,a)') i,'H'//trim(t_field_72)

    ! write data into text string
    t_field_big = ' '
    j = 1
    i=len_trim(IGES_global%para_delimiter_char)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%para_delimiter_char
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%rec_delimiter_char)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%rec_delimiter_char
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%product_ID_send)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%product_ID_send
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%filename)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%filename
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%sys_ID)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%sys_ID
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%prep_vers)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%prep_vers
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%int_bin_bits
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%int_bin_bits
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%max_power_sp
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%max_power_sp
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%max_digits_sp
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%max_digits_sp
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%max_power_dp
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%max_power_dp
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%max_digits_dp
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%max_digits_dp
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%product_ID_rec)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%product_ID_rec
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(ES14.4)') IGES_global%scale
    tdummy = adjustl(tdummy)
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(a)') trim(tdummy)
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%unit_flag
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%unit_flag
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%unit_name)
    k = j+i-1
    write(t_field_big(j:k),'(a)') trim(IGES_global%unit_name)
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%max_num_lineweights
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%max_num_lineweights
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(ES14.4)') IGES_global%line_width
    tdummy = adjustl(tdummy)
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(a)') trim(tdummy)
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%date_time)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%date_time
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(ES14.4)') IGES_global%precision
    tdummy = adjustl(tdummy)
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(a)') trim(tdummy)
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(ES14.4)') IGES_global%max_model_dimension
    tdummy = adjustl(tdummy)
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(a)') trim(tdummy)
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%author)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%author
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%orga_name)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%orga_name
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%flag_spec
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%flag_spec
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    write(tdummy,'(i0)') IGES_global%flag_draft
    i=len_trim(tdummy)
    k = j+i-1
    write(t_field_big(j:k),'(i0)') IGES_global%flag_draft
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%date_time_creation)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%date_time_creation
    j = k + 1
    t_field_big(j:j)=','
    j = j + 1

    i=len_trim(IGES_global%spec_description)
    k = j+i-1
    write(t_field_big(j:k),'(a)') IGES_global%spec_description
    j = k + 1
    t_field_big(j:j)=';'

    ! cut big field into 72 character length
    k = 0
    do i = 1, len_trim(t_field_big)
      if(t_field_big(i:i).eq.',')then
        k = k + 1
        comma_index(k) = i
      end if
    end do
    j = 0
    min_pos = 72
    max_pos = min_pos + 72
    do i = 1, k
      if(comma_index(i).gt.min_pos .and. comma_index(i).lt.max_pos) then
        j = j + 1
        g_linebreaks(j) = comma_index(i-1)
        min_pos = min_pos + 72
        max_pos = min_pos + 72
      end if
    end do
    g_linebreaks(0  ) = j
    g_linebreaks(j+1) = len_trim(t_field_big)

    g_count = 1
    t_field_72 = ' '
    t_field_72 = t_field_big(1:g_linebreaks(1))
    write(uio,'(a,i0.7)') t_field_72//Global_Section,g_count
    do i = 1, g_linebreaks(0)
      g_count = g_count + 1
      t_field_72 = ' '
      t_field_72 = t_field_big(g_linebreaks(i)+1:g_linebreaks(i+1))
      write(uio,'(a,i0.7)') t_field_72//Global_Section,g_count
    end do

    !----------------------------------------------------------------------------------------------
    !----------------------------------------------------------------------------------------------
    !>2.2 Directory Section
    d_count = 0
    IGES_start = 1
    do i = 1, num_entities
      num_para = surface_objects(i)%num_knots(1) + surface_objects(i)%num_knots(2) + &
                 product(surface_objects(i)%num_cpoints) + 3*product(surface_objects(i)%num_cpoints) + 4
      num_p_lines_entity = 1 + (num_para - 1 + 3)/4
      IGES_end = num_p_lines_entity
      d_count = d_count + 1
      write(uio,'(8I8,I0.8,a,i0.7)') IGES_surface_entity, IGES_start, 0, 0, 0, 0, 0, 0, 0, Directory_Section, d_count
      d_count = d_count + 1
      write(uio,'(5I8,24X,I8,a,i0.7)') IGES_surface_entity, 0, 0, IGES_end,0,0,Directory_Section, d_count
      IGES_start = IGES_start + IGES_end
    end do

    !----------------------------------------------------------------------------------------------
    !----------------------------------------------------------------------------------------------

    !>2.3 Parameter Data
    !!
    !! Index Name    Type     Description
    !! 1     K1      Integer  Upper index of first sum
    !! 2     K2      Integer  Upper index of second sum
    !! 3     M1      Integer  Degree of first basis functions
    !! 4     M2      Integer  Degree of second basis functions
    !! 5     PROP1   Integer  0 = not closed in first direction, 1 = closed
    !! 6     PROP2   Integer  0 = not closed in second direction, 1 = closed
    !! 7     PROP3   Integer  0 = rational, 1 = polynomial
    !! 8     PROP4   Integer  0 = nonperiodic in first direction, 1 = periodic
    !! 9     PROP5   Integer  0 = nonperiodic in second direction, 1 = periodic
    !!
    !! Remaining data are the two knot vectors, weights, control points and parameter bounds.

    p_count = 0
    do i = 1, num_entities

      if(surface_objects(i)%dimension /= 3) then
        write(*,'(a,": only 3D spline surfaces implemented!")') csubr
        read(*,*)
        stop
      end if

      ! create dummy array for knots, weights, control points, parameter limits
      num_para = surface_objects(i)%num_knots(1) + surface_objects(i)%num_knots(2) + &
                 product(surface_objects(i)%num_cpoints) + 3*product(surface_objects(i)%num_cpoints) + 4
      allocate(r1dummy(num_para))
      r1dummy(1:surface_objects(i)%num_knots(1)) = surface_objects(i)%knot_vector%u
      k = surface_objects(i)%num_knots(1)
      r1dummy(k+1:k+surface_objects(i)%num_knots(2)) = surface_objects(i)%knot_vector%v
      k = k + surface_objects(i)%num_knots(2)
      do l = 1, surface_objects(i)%num_cpoints(2)
        do j = 1, surface_objects(i)%num_cpoints(1)
          if (surface_objects(i)%rational) then
            r1dummy(k+1) = surface_objects(i)%c_points(surface_objects(i)%dimension+1,j,l)
          else
            r1dummy(k+1) = 1.0_rk
          end if
          k = k + 1
        end do
      end do
      do l = 1, surface_objects(i)%num_cpoints(2)
        do j = 1, surface_objects(i)%num_cpoints(1)
          r1dummy(k+1) = surface_objects(i)%c_points(1,j,l)
          r1dummy(k+2) = surface_objects(i)%c_points(2,j,l)
          r1dummy(k+3) = surface_objects(i)%c_points(3,j,l)
          k = k + 3
        end do
      end do
      r1dummy(k+1) = surface_objects(i)%parameter_list%u(1)
      r1dummy(k+2) = surface_objects(i)%parameter_list%u(size(surface_objects(i)%parameter_list%u,dim=1))
      r1dummy(k+3) = surface_objects(i)%parameter_list%v(1)
      r1dummy(k+4) = surface_objects(i)%parameter_list%v(size(surface_objects(i)%parameter_list%v,dim=1))

      !>2.3.1 Parameter header
      t_field_72 = ' '
      p_count = p_count + 1
      k = 1
      if (surface_objects(i)%rational) then
        i_rational = 0
      else
        i_rational = 1
      end if
      write(t_field_72,'(10(i0,","),ES15.8,",")') IGES_surface_entity, surface_objects(i)%num_cpoints(1)-1, &
                                                       surface_objects(i)%num_cpoints(2)-1, surface_objects(i)%order(1)-1, &
                                                       surface_objects(i)%order(2)-1, 0, 0, i_rational, 0, 0, &
                                                       surface_objects(i)%knot_vector%u(1)

      write(uio,'(a,i0.7,a,i0.7)') t_field_72(1:65),(i-1)*2+1,Parameter_Section,p_count
      k = k + 1

      !>2.3.2 knots, weights and coefficients
      do j = 1, (size(r1dummy,dim=1)-1)/4
        p_count = p_count + 1
        write(uio,'(4(ES15.8,","),1X,i0.7,a,i0.7)') r1dummy(k:k+3),(i-1)*2+1,Parameter_Section,p_count
        k = k + 4
      end do
      remainder = mod((size(r1dummy,dim=1)-1),4)
      if (remainder.eq.1) then
        p_count = p_count + 1
        write(uio,'(1(ES15.8,";"),49X,i0.7,a,i0.7)') r1dummy(k),  &
        &                                           (i-1)*2+1,Parameter_Section,p_count
      else if (remainder.eq.2) then
        p_count = p_count + 1
        write(uio,'(ES15.8,",",ES15.8,";",33X,i0.7,a,i0.7)') r1dummy(k:k+1), &
        &                                           (i-1)*2+1,Parameter_Section,p_count
      else if (remainder.eq.3) then
        p_count = p_count + 1
        write(uio,'(2(ES15.8,","),ES15.8,";",17X,i0.7,a,i0.7)') r1dummy(k:k+2), &
        &                                           (i-1)*2+1,Parameter_Section,p_count
      end if
      deallocate(r1dummy)
    end do

    !>2.4 Write Terminate section
    write(uio,'(4(a,i0.7),40X,"T0000001")') Start_Section, s_count, Global_Section, g_count, Directory_Section, d_count, Parameter_Section, p_count

    !>2.5 Close file
    close(uio)

    deallocate(IGES_global%filename)
    deallocate(IGES_global%author)

    return
  end subroutine export_to_iges_surface



  !####################################################################################################
  !>@brief Converts a b-spline entity in 3D space into the BREP format.
  !!       https://dev.opencascade.org/doc/occt-6.7.0/overview/html/occt_brep_format.html
  !!       https://dev.opencascade.org/doc/overview/html/specification__brep_format.html
  !!@author  J.Rieke
  !!@version 0.1
  !!@date    05.03.2021
  !####################################################################################################
  subroutine export_to_brep_curve(curve_objects, filename)
    use FLIES_core_curve, only : b_spline_curve
    implicit none
    ! parameter
    class(b_spline_curve), intent(in) :: curve_objects(:) !< FLIES curve objects
    character(len=*)    , intent(in)  :: filename         !< filename for iges file without file typ end

    ! locals
    integer                               :: i, j, k
    integer                               :: uio
    character(len=*), parameter           :: file_extension='.brep'
    integer, parameter                    :: nmax = 2             ! number of independent variables line/curfe -> 1, plane/surface -> 2
    integer                               :: number_indep         ! line/curfe -> 1, plane/surface -> 2
    integer                               :: number_dep           ! 2D -> 2, 3D -> 3
    logical                               :: rational             ! Logical flag indicating TRUE. If C(2) < 0.
    integer                               :: order(nmax)          ! Array of spline orders for each independent variable
    integer                               :: number_coeff(nmax)   ! Array of index bounds for the coefficient array (tensor), which are the
                                                                  ! numbers of b-spline basis functions (by independent variable) for each
                                                                  ! component of the tensor product basis.
    integer                               :: max_num_coeff
    real(rk)                              :: para_lower_bound(nmax), para_upper_bound(nmax)
    integer                               :: low_bound, up_bound
    integer                               :: num_curves
    integer                               :: record_type, rational_flag, bf_degree, bf_pole_count, bf_knot_count
    real(rk), allocatable                 :: b_coefficients(:)
    real(rk), allocatable                 :: vertex_min(:,:), vertex_max(:,:)
    character(len=*), parameter           :: csubr='export_to_brep_curve'

    ! --------------------------------------------------------------------------------------------------
    !>1.0 write file
    open(newunit=uio,file=trim(filename)//file_extension)
    !>1.1 header
    write(uio,'("DBRep_DrawableShape")')
    write(uio,'(" ")')
    write(uio,'("CASCADE Topology V1, (c) Matra-Datavision")')
    !>1.2 origin, orientation, scale
    write(uio,'("Locations 1")')
    write(uio,'("1")')
    ! as is -> no transformation
    write(uio,'(4i15)') 1,0,0,0
    write(uio,'(4i15)') 0,1,0,0
    write(uio,'(4i15)') 0,0,1,0

    ! number of 2D curves not used, even if present
    write(uio,'("Curve2ds",i8)') 0

    num_curves = size(curve_objects,dim=1)

    !>2.0 write curves
    write(uio,'("Curves",i8)') num_curves

    !>2.1 get spline information
    allocate(vertex_min(3,num_curves))
    allocate(vertex_max(3,num_curves))
    vertex_min = 0.0_rk
    vertex_max = 0.0_rk
    do i = 1, num_curves

      !>2.2 check whether it is 3D
      if(curve_objects(i)%dimension /= 3)then
        write(*,'(a,": only 3D splines implemented!")') csubr
        read(*,*)
        stop
      end if

      !>2.3 B-spline definition of a curve in BREP: type 7 == B-spline curve
      record_type = 7

      !>2.4 Check whether it is rational or non-rational
      if(curve_objects(i)%rational) then
        !>@todo extend the capability for rational splines also
        rational_flag = 1
        write(*,'("Error: rational B-Splines are not supported by the current version of ",a," Use the IGS export insteat!")') csubr
        read(*,*)
        stop
      else
        rational_flag = 0
      end if

      !>2.5 write B-Spline data
      ! header (record_type=7,rational_flag r, 0, degree m, pole count n == number control points, multiplicity knot count k == number of knots)+
      ! if rational: control points (x, y, z, weight)
      ! if not rational: control points (x, y, z)
      ! knot multiplicity is only on the first and last knot with rank of order (=degree+1)
      !
      if (curve_objects(i)%rational) then
        ! include weights after control points
        !<@todo extend to rational b-splines
!        write(uio,'(4i2,2i6,*(es20.10))') record_type,rational_flag,0,curve_objects(i)%order-1,curve_objects(i)%num_cpoints,curve_objects(i)%num_knots,b_coefficients
      else if (.not. curve_objects(i)%rational) then
        ! no weights only controlpoints
        write(uio,'(4i2,2i6)',advance='NO') record_type,rational_flag,0,curve_objects(i)%order-1,curve_objects(i)%num_cpoints,curve_objects(i)%num_knots-2*(curve_objects(i)%order-1)
        do k = 1, curve_objects(i)%num_cpoints
          write(uio,'(*(es20.10))',advance='NO') curve_objects(i)%c_points(1:3,k)
        end do
        write(uio,'("")',advance='YES')
      end if
      write(uio,'(*(es20.10,i2))',advance='NO') 0.0_rk,curve_objects(i)%order
      if(curve_objects(i)%num_knots.gt.2)then
        do j = curve_objects(i)%order, curve_objects(i)%num_cpoints-1
          write(uio,'(*(es20.10,i2))',advance='NO') curve_objects(i)%knot_vector(j),1
        end do
      end if
      write(uio,'(*(es20.10,i2))',advance='YES') 1.0_rk,curve_objects(i)%order

!      !>3.0 gather information for vertices and edges, which are necessary for BREP
!      j = minloc(dtmemd(low_bound+6+bf_degree+  bf_pole_count:low_bound+6+bf_degree+2*bf_pole_count-1),dim=1)
!      vertex_min(1,i) = dtmemd(low_bound+6+bf_degree+  bf_pole_count+j-1)
!      vertex_min(2,i) = dtmemd(low_bound+6+bf_degree+2*bf_pole_count+j-1)
!      vertex_min(3,i) = dtmemd(low_bound+6+bf_degree+3*bf_pole_count+j-1)
!      j = maxloc(dtmemd(low_bound+6+bf_degree+  bf_pole_count:low_bound+6+bf_degree+2*bf_pole_count-1),dim=1)
!      vertex_max(1,i) = dtmemd(low_bound+6+bf_degree+  bf_pole_count+j-1)
!      vertex_max(2,i) = dtmemd(low_bound+6+bf_degree+2*bf_pole_count+j-1)
!      vertex_max(3,i) = dtmemd(low_bound+6+bf_degree+3*bf_pole_count+j-1)

    end do

    write(uio,'("Polygon3D",i8)') 0
    !<@todo polygon is needed for FreeCAD, add it
    write(uio,'("PolygonOnTriangulations",i8)') 0
    write(uio,'("Surfaces",i8)') 0
    write(uio,'("Triangulations",i8)') 0
    write(uio,'(" ")')
!
!    !>4.0 write BREP information for vertices and edges (very unclear for what reason OpenCascade needs these information...)
!    write(uio,'("TShapes ",i0)') num_curves*3+2
!    write(uio,'("Ve")')
!    write(uio,'( ES12.4)') 1.0e-7_rk
!    write(uio,'(3ES18.6)') vertex_min(1:3,1)
!    write(uio,'(2(I0,X))') 0,0
!
!    write(uio,'(" ")')
!    write(uio,'("0101101")')
!    write(uio,'("*")')
!    write(uio,'("Ve")')
!    write(uio,'( ES12.4)') 1.0e-7_rk
!    write(uio,'(3ES18.6)') vertex_max(1:3,1)
!    write(uio,'(2(I0,X))') 0,0
!
!    write(uio,'(" ")')
!    write(uio,'("0101101")')
!    write(uio,'("*")')
!    write(uio,'("Ed")')
!    write(uio,'( ES12.4, 3I2)') 1.0e-7_rk, 1, 1, 0
!    write(uio,'(1I1,4I)') 1,1,0,0,1
!    write(uio,'(1I1,2I)') 5,1,0
!    write(uio,'(1I1   )') 0
!
!    do i = 2, num_curves
!      write(uio,'(" ")')
!      write(uio,'("0101000")')
!      write(uio,'("+",i0," 0 -",i0," 0 *")')  (num_curves*3+2)-3*(i-2),(num_curves*3+2)-3*(i-2)-1
!      write(uio,'("Ve")')
!      write(uio,'( ES12.4)') 1.0e-7_rk
!      write(uio,'(3ES18.6)') vertex_min(1:3,i)
!      write(uio,'(2(I0,X))') 0,0
!
!      write(uio,'(" ")')
!      write(uio,'("0101101")')
!      write(uio,'("*")')
!      write(uio,'("Ve")')
!      write(uio,'( ES12.4)') 1.0e-7_rk
!      write(uio,'(3ES18.6)') vertex_max(1:3,i)
!      write(uio,'(2(I0,X))') 0,0
!
!      write(uio,'(" ")')
!      write(uio,'("0101101")')
!      write(uio,'("*")')
!      write(uio,'("Ed")')
!      write(uio,'( ES12.4, 3I2)') 1.0e-7_rk, 1, 1, 0
!      write(uio,'(1I1,4I)') 1,i,0,0,1
!      write(uio,'(1I1,2I)') 5,i,0
!      write(uio,'(1I1   )') 0
!    end do
!
!    write(uio,'(" ")')
!    write(uio,'("0101000")')
!    write(uio,'("+5 0 -4 0 *")')
!    write(uio,'("Co")')
!
!    write(uio,'(" ")')
!    write(uio,'("0100000")')
!    do i = 1, num_curves
!      write(uio,'("+",I0," 0 ")',advance='NO') (num_curves-(i-1))*3
!      if(mod(i,10).eq.0) write(uio,'(" ")',advance='YES')
!    end do
!    write(uio,'("*")',advance='YES')
!    write(uio,'("Co")')
!
!
!    write(uio,'(" ")')
!    write(uio,'("1100000")')
!    write(uio,'("+2 1 *")')
!    write(uio,'(" ")')
!    write(uio,'("+1 0")',advance='NO')

    close(uio)

!    deallocate(vertex_min)
!    deallocate(vertex_max)

    return
  end subroutine export_to_brep_curve


  !####################################################################################################
  !>@brief Export discrete curve points to VTK PolyData format (.vtp file).
  !!
  !! This subroutine evaluates a B-spline curve at a specified number of points
  !! and exports them as a polyline in VTK XML PolyData format. Optionally, control
  !! points can be exported as vertices (rendered as spheres in ParaView).
  !!
  !!@author  Johannes Rieke
  !!@version 0.2
  !!@date    2024
  !####################################################################################################
  subroutine export_curve_points_to_vtk(curve, filename, num_points, plot_c_points)
    use FLIES_core_curve, only: b_spline_curve
    implicit none

    ! Parameters
    class(b_spline_curve), intent(in)           :: curve          !< FLIES curve object
    character(len=*)     , intent(in)           :: filename       !< filename for VTK file without extension
    integer              , intent(in)           :: num_points     !< number of points to evaluate along curve
    logical              , intent(in), optional :: plot_c_points  !< if true, export control points as vertices

    ! Local variables
    integer                           :: i, uio, total_points, num_c_points
    real(rk)                          :: param
    real(rk), dimension(3)            :: point
    logical                           :: export_c_points
    character(len=*), parameter       :: file_extension = '.vtp'

    ! Handle optional parameter
    export_c_points = .true.
    if (present(plot_c_points)) export_c_points = plot_c_points

    ! Calculate total number of points
    num_c_points = 0
    if (export_c_points) num_c_points = curve%num_cpoints
    total_points = num_points + num_c_points

    ! Open file
    open(newunit=uio, file=trim(filename)//file_extension)

    ! Write VTK XML header
    write(uio,'(A)') '<?xml version="1.0"?>'
    write(uio,'(A)') '<VTKFile type="PolyData" version="1.0" byte_order="LittleEndian">'
    write(uio,'(A)') '  <PolyData>'
    write(uio,'(A,I0,A,I0,A,I0,A)') '    <Piece NumberOfPoints="', total_points, &
                                    '" NumberOfLines="1" NumberOfVerts="', num_c_points, '">'

    ! Write points
    write(uio,'(A)') '      <Points>'
    write(uio,'(A)') '        <DataArray type="Float64" NumberOfComponents="3" format="ascii">'

    ! Curve points
    do i = 1, num_points
      param = real(i - 1, rk) / real(num_points - 1, rk)
      point = curve%evaluate(param)
      write(uio,'(A,3(ES23.15E3,X))') '          ', point(1), point(2), point(3)
    end do

    ! Control points (if requested)
    if (export_c_points) then
      do i = 1, curve%num_cpoints
        write(uio,'(A,3(ES23.15E3,X))') '          ', curve%c_points(1,i), &
                                                      curve%c_points(2,i), &
                                                      curve%c_points(3,i)
      end do
    end if

    write(uio,'(A)') '        </DataArray>'
    write(uio,'(A)') '      </Points>'

    ! Write lines (connectivity for the curve)
    write(uio,'(A)') '      <Lines>'
    write(uio,'(A)') '        <DataArray type="Int32" Name="connectivity" format="ascii">'
    write(uio,'(A)',advance='no') '          '
    do i = 0, num_points - 1
      write(uio,'(I0,X)',advance='no') i
    end do
    write(uio,'(A)') ''
    write(uio,'(A)') '        </DataArray>'

    write(uio,'(A)') '        <DataArray type="Int32" Name="offsets" format="ascii">'
    write(uio,'(A,I0)') '          ', num_points
    write(uio,'(A)') '        </DataArray>'
    write(uio,'(A)') '      </Lines>'

    ! Write verts (control points as individual vertices)
    if (export_c_points) then
      write(uio,'(A)') '      <Verts>'
      write(uio,'(A)') '        <DataArray type="Int32" Name="connectivity" format="ascii">'
      write(uio,'(A)',advance='no') '          '
      do i = num_points, total_points - 1
        write(uio,'(I0,X)',advance='no') i
      end do
      write(uio,'(A)') ''
      write(uio,'(A)') '        </DataArray>'

      write(uio,'(A)') '        <DataArray type="Int32" Name="offsets" format="ascii">'
      write(uio,'(A)',advance='no') '          '
      do i = 1, num_c_points
        write(uio,'(I0,X)',advance='no') i
      end do
      write(uio,'(A)') ''
      write(uio,'(A)') '        </DataArray>'
      write(uio,'(A)') '      </Verts>'
    end if

    ! Close tags
    write(uio,'(A)') '    </Piece>'
    write(uio,'(A)') '  </PolyData>'
    write(uio,'(A)') '</VTKFile>'

    close(uio)

    return
  end subroutine export_curve_points_to_vtk


  !####################################################################################################
  !>@brief Wrapper for export_to_iges_curve to handle a single curve object.
  !!@author  J.Rieke
  !!@version 0.1
  !!@date    2024
  !####################################################################################################
  subroutine export_to_iges_curve_scalar(curve_object, filename, export_unit)
    use FLIES_core_curve, only : b_spline_curve
    implicit none
    ! parameter
    class(b_spline_curve), intent(in)           :: curve_object  !< FLIES curve object
    character(len=*)     , intent(in)           :: filename      !< filename for iges file without file typ end
    character(len=*)     , intent(in), optional :: export_unit   !< unit for IGES file (m, mm, in, ft, km), default = m

    ! locals
    class(b_spline_curve), allocatable :: curve_array(:)

    ! Wrap scalar into array and call array version
    allocate(curve_array(1), source=curve_object)

    if (present(export_unit)) then
      call export_to_iges_curve(curve_array, filename, export_unit)
    else
      call export_to_iges_curve(curve_array, filename)
    end if

    deallocate(curve_array)

    return
  end subroutine export_to_iges_curve_scalar


  !####################################################################################################
  !>@brief Wrapper for export_to_iges_surface to handle a single surface object.
  !!@author  J.Rieke
  !!@version 0.1
  !!@date    2024
  !####################################################################################################
  subroutine export_to_iges_surface_scalar(surface_object, filename, export_unit)
    use FLIES_core_surface, only : b_spline_surface
    implicit none
    ! parameter
    class(b_spline_surface), intent(in)           :: surface_object  !< FLIES surface object
    character(len=*)       , intent(in)           :: filename        !< filename for iges file without file typ end
    character(len=*)       , intent(in), optional :: export_unit     !< unit for IGES file (m, mm, in, ft, km), default = m

    ! locals
    class(b_spline_surface), allocatable :: surface_array(:)

    ! Wrap scalar into array and call array version
    allocate(surface_array(1), source=surface_object)

    if (present(export_unit)) then
      call export_to_iges_surface(surface_array, filename, export_unit)
    else
      call export_to_iges_surface(surface_array, filename)
    end if

    deallocate(surface_array)

    return
  end subroutine export_to_iges_surface_scalar


end module FLIES_export
