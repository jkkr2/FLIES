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
module F_NURBS_export
  use F_NURBS_precision, only: rk
  implicit none

  private

  !> IGES global section struct taken from manual
  type global_type
    character(len=3)              :: para_delimiter_char='1H,'  !<  1 Parameter delimiter character.
    character(len=3)              :: rec_delimiter_char='1H;'   !<  2 Record delimiter character.
    character(len=9)              :: product_ID_send='7HF_NURBS'!<  3 Product identification from sending system
    character(len=:), allocatable :: filename                   !<  4 File name
    character(len=9)              :: sys_ID='7HF_NURBS'         !<  5 Native System ID
    character(len=5)              :: prep_vers='3H0.1'          !<  6 Preprocessor version
    integer                       :: int_bin_bits=32            !<  7 Number of binary bits for integer representation
    integer                       :: max_power_sp=38            !<  8 Maximum power often representable in a single-precision floating point number on the sending system
    integer                       :: max_digits_sp=7            !<  9 Number of significant digits in a single-precision floating point number on the sending system
    integer                       :: max_power_dp=306           !< 10 Maximum power of ten representable in a double-precision floating point number on the sending system
    integer                       :: max_digits_dp=15           !< 11 Number of significant digits in a double-precision floating point number on the sending system
    character(len=3)              :: product_ID_rec='1H0'       !< 12 Product identification for the receiving system
    real(rk)                      :: scale=1.0_rk               !< 13 Model space scale
    integer                       :: unit_flag=6                !< 14 Units flag 1=inches, 2=mm, 4=feet, 6=meters, 7=km
    character(len=3)              :: unit_name='1HM'            !< 15 Units Name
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

  public  :: nurbs_to_iges_curve
  !public  :: nurbs_to_brep_curve


  contains


  !####################################################################################################
  !>@brief Converts a b-spline entity in 3D space into the IGES format.
  !!@author  J.Rieke
  !!@version 0.1
  !!@date    28.02.2021
  !####################################################################################################
  subroutine nurbs_to_iges_curve(curve_objects, filename)
    use F_NURBS_core, only : b_spline_curve
    implicit none
    ! parameter
    class(b_spline_curve), intent(in) :: curve_objects(:) !< F_NURBS curve objects
    character(len=*)    , intent(in)  :: filename         !< filename for iges file without file typ end

    ! locals
    type(global_type)                     :: IGES_global
    integer                               :: i, j, k
    integer                               :: uio
    character(len=*), parameter           :: ending = '.igs'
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
    character(len=:), allocatable         :: parameter_elements(:)
    integer                               :: ilen, istatus
    real(rk), dimension(:), allocatable   :: r1dummy

    character(len=*), parameter           :: csubr='nurbs_to_iges_curve'

    ! --------------------------------------------------------------------------------------------------
    num_entities = size(curve_objects,dim=1)


    !>2.0 write file
    open(newunit=uio,file=trim(filename)//ending)

    !>2.1 start section
    t_field_72 = 'IGES Export from F_NURBS'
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
    write(t_field_big(j:k),'(a)') IGES_global%unit_name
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
    !! 13+A+4*K      V(1)    Real Ending parameter value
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
      write(t_field_72,'(7(i0,","),3(ES15.8,","))') IGES_curve_entity,curve_objects(i)%num_cpoints-1,curve_objects(i)%order-1,0,0,&
                                                    i_rational,0,curve_objects(i)%knot_vector(1:3)

      write(uio,'(a,i0.7,a,i0.7)') t_field_72(1:65),(i-1)*2+1,Parameter_Section,p_count
      k = k + 3

      !>2.3.2 knots, weights and coefficients
      do j = 1, (size(r1dummy,dim=1)-3)/4
        p_count = p_count + 1
        write(uio,'(4(ES15.8,","),1X,i0.7,a,i0.7)') r1dummy(k:k+3),(i-1)*2+1,Parameter_Section,p_count
        k = k + 4
      end do
      remainder = mod((size(r1dummy,dim=1)-3),4)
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
  end subroutine nurbs_to_iges_curve



end module F_NURBS_export
