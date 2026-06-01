!####################################################################################################
!>@brief Module for B-spline curve refinement and knot vector operations.
!!
!!@details Provides utilities for:
!!         - Knot insertion (refinement)
!!         - Knot removal (coarsening)
!!         - Knot vector harmonization (making curves compatible)
!!         - Degree elevation
!!
!!         Inspired by algorithms from:
!!         - Piegl & Tiller, "The NURBS Book" (1997), Chapter 5
!!         - SISL library functions (s1940, s1943, s1750)
!!
!!@author Johannes Rieke
!####################################################################################################
module FLIES_curve_refinement
  use FLIES_precision , only: rk, eps
  use FLIES_core      , only: get_greville_from_knot_vector
  use FLIES_core_curve, only: b_spline_curve, insert_knot_b_spline_curve
  implicit none

  private

  public :: harmonize_curve_knot_vectors
  public :: refine_curve_to_knot_vector
  public :: harmonize_curves_by_resampling
  public :: harmonize_curves_by_lcm_knots
  public :: merge_knot_vectors_lcm

contains

  !##################################################################################################
  !>@brief Harmonizes knot vectors of multiple curves to make them compatible for blending.
  !!
  !!@details Takes an array of curves and refines their knot vectors so all curves have
  !!         identical knot vectors. The unified knot vector is the union of all unique knots
  !!         from all input curves.
  !!
  !!         Algorithm (similar to SISL's s1940):
  !!         1. Collect all unique knots from all curves
  !!         2. Sort and merge into unified knot vector
  !!         3. Insert missing knots into each curve
  !!
  !!         After harmonization, all curves will have:
  !!         - Same number of knots
  !!         - Same knot vector
  !!         - Compatible for surface blending
  !!
  !##################################################################################################
  subroutine harmonize_curve_knot_vectors(curves)
    implicit none

    ! parameters
    type(b_spline_curve), intent(inout) :: curves(:) !< Array of curves to harmonize

    ! local variables
    integer               :: i, j, num_curves
    real(rk), allocatable :: unified_knot_vector(:)
    type(b_spline_curve)  :: refined_curve

    num_curves = size(curves)

    if (num_curves < 2) then
      ! Nothing to harmonize
      return
    end if

    ! Step 1: Build unified knot vector (union of all knots)
    call build_unified_knot_vector(curves, unified_knot_vector)

    ! Step 2: Refine each curve to have the unified knot vector
    do i = 1, num_curves
      call refine_curve_to_knot_vector(curves(i), unified_knot_vector, refined_curve)

      ! Replace original curve with refined version
      ! Deallocate old arrays
      if (allocated(curves(i)%knot_vector)) deallocate(curves(i)%knot_vector)
      if (allocated(curves(i)%parameter_list)) deallocate(curves(i)%parameter_list)
      if (allocated(curves(i)%c_points)) deallocate(curves(i)%c_points)

      ! Copy refined curve data
      curves(i)%num_knots = refined_curve%num_knots
      curves(i)%num_cpoints = refined_curve%num_cpoints

      allocate(curves(i)%knot_vector(refined_curve%num_knots))
      allocate(curves(i)%c_points(size(refined_curve%c_points,1), refined_curve%num_cpoints))

      curves(i)%knot_vector = refined_curve%knot_vector
      curves(i)%c_points = refined_curve%c_points

      if (allocated(refined_curve%parameter_list)) then
        allocate(curves(i)%parameter_list(refined_curve%num_cpoints))
        curves(i)%parameter_list = refined_curve%parameter_list
      end if
    end do

    deallocate(unified_knot_vector)

  end subroutine harmonize_curve_knot_vectors


  !##################################################################################################
  !>@brief Builds a unified knot vector from multiple curves (union of all knots).
  !!
  !##################################################################################################
  subroutine build_unified_knot_vector(curves, unified_knot_vector)
    use FLIES_aux_math, only: quicksort
    implicit none

    ! parameters
    type(b_spline_curve) , intent(in   ) :: curves(:)              !< Array of input curves
    real(rk), allocatable, intent(  out) :: unified_knot_vector(:) !< Merged knot vector containing all unique knots

    ! local variables
    integer               :: i, j, k, total_knots, num_unique
    real(rk), allocatable :: all_knots(:)
    real(rk), allocatable :: temp_knots(:)
    logical               :: found

    ! Collect all knots from all curves
    total_knots = 0
    do i = 1, size(curves)
      total_knots = total_knots + curves(i)%num_knots
    end do

    allocate(all_knots(total_knots))

    k = 1
    do i = 1, size(curves)
      do j = 1, curves(i)%num_knots
        all_knots(k) = curves(i)%knot_vector(j)
        k = k + 1
      end do
    end do

    ! Sort knots
    call quicksort(all_knots, 1, total_knots)

    ! Remove duplicates (within tolerance)
    allocate(temp_knots(total_knots))
    temp_knots(1) = all_knots(1)
    num_unique = 1

    do i = 2, total_knots
      found = .false.
      do j = 1, num_unique
        if (abs(all_knots(i) - temp_knots(j)) < eps) then
          found = .true.
          exit
        end if
      end do
      if (.not. found) then
        num_unique = num_unique + 1
        temp_knots(num_unique) = all_knots(i)
      end if
    end do

    ! Allocate and copy unique knots
    allocate(unified_knot_vector(num_unique))
    unified_knot_vector = temp_knots(1:num_unique)

    deallocate(all_knots)
    deallocate(temp_knots)

  end subroutine build_unified_knot_vector


  !##################################################################################################
  !>@brief Refines a curve to have a specified target knot vector.
  !!
  !!@details Inserts missing knots into the curve so it matches the target knot vector.
  !!         Uses knot insertion algorithm (Boehm's algorithm, Piegl & Tiller A5.1).
  !!
  !!@author Johannes Rieke
  !##################################################################################################
  subroutine refine_curve_to_knot_vector(curve, target_knots, refined)
    implicit none
    type(b_spline_curve), intent(in ) :: curve           !< Original curve to refine
    real(rk)            , intent(in ) :: target_knots(:) !< Target knot vector to match
    type(b_spline_curve), intent(out) :: refined         !< Refined curve with target knot vector

    integer :: i, multiplicity, insertions
    real(rk) :: knot_value
    type(b_spline_curve) :: temp_curve

    refined = curve

    do i = 1, size(target_knots)
      knot_value = target_knots(i)

      multiplicity = count(abs(refined%knot_vector - knot_value) < eps)

      insertions = count(abs(target_knots - knot_value) < eps) - multiplicity

      if (insertions > 0) then
        call insert_knot_b_spline_curve(refined, knot_value, insertions, temp_curve)

        if (allocated(refined%knot_vector)) deallocate(refined%knot_vector)
        if (allocated(refined%c_points)) deallocate(refined%c_points)
        if (allocated(refined%parameter_list)) deallocate(refined%parameter_list)

        refined = temp_curve
      end if
    end do

  end subroutine refine_curve_to_knot_vector


  !##################################################################################################
  !>@brief Harmonizes curves by resampling at unified parameters then re-interpolating at
  !!       the Greville abscissae of the resulting unified basis.
  !!
  !!@details Evaluates every curve at num_samples uniformly-spaced parameters, fits the first
  !!         curve to establish a unified knot vector and Greville abscissae, then re-interpolates
  !!         every curve (including curve 1) at those Greville sites on the unified basis.
  !!         This is the Phase-A step of the Lsurf harmonization pipeline.
  !!
  !!@author Johannes Rieke
  !##################################################################################################
  subroutine harmonize_curves_by_resampling(curves, num_samples, verbose)
    implicit none

    type(b_spline_curve), intent(inout) :: curves(:)   !< Array of curves to harmonize (modified in place)
    integer             , intent(in   ) :: num_samples !< Number of uniform samples to establish unified basis
    logical             , intent(in   ) :: verbose     !< Print verbose progress if true

    integer :: i, j, num_curves, dim_u, degree
    real(rk), allocatable :: unified_params(:)
    real(rk), allocatable :: resampled_points(:,:,:)
    real(rk), allocatable :: unified_knot_vector(:)
    real(rk), allocatable :: unified_parameter_list(:)
    real(rk), allocatable :: greville_eval(:,:)
    real(rk) :: u_param

    num_curves = size(curves)
    dim_u  = curves(1)%dimension
    degree     = curves(1)%degree

    do i = 2, num_curves
      if (curves(i)%degree /= degree) then
        write(*,'("harmonize_curves_by_resampling ERROR: degree mismatch at curve ",I0)') i
        stop
      end if
      if (curves(i)%dimension /= dim_u) then
        write(*,'("harmonize_curves_by_resampling ERROR: dimension mismatch at curve ",I0)') i
        stop
      end if
      if (curves(i)%rational .neqv. curves(1)%rational) then
        write(*,'("harmonize_curves_by_resampling ERROR: rationality mismatch at curve ",I0)') i
        stop
      end if
    end do

    if (verbose) then
      write(*,'(A,I0,A,I0,A)') '      Resampling ', num_curves, ' curves at ', num_samples, ' unified parameters...'
    end if

    allocate(unified_params(num_samples))
    do i = 1, num_samples
      unified_params(i) = real(i - 1, rk) / real(num_samples - 1, rk)
    end do

    allocate(resampled_points(dim_u, num_samples, num_curves))
    do i = 1, num_curves
      do j = 1, num_samples
        u_param = unified_params(j)
        resampled_points(:, j, i) = curves(i)%evaluate(u_param)
      end do
    end do

    ! Recreate curve 1 to establish the unified knot vector
    if (allocated(curves(1)%knot_vector))    deallocate(curves(1)%knot_vector)
    if (allocated(curves(1)%parameter_list)) deallocate(curves(1)%parameter_list)
    if (allocated(curves(1)%c_points))       deallocate(curves(1)%c_points)

    call curves(1)%create(degree, resampled_points(:, :, 1), &
                          rational=curves(1)%rational, method='centripetal')

    allocate(unified_knot_vector(curves(1)%num_knots))
    unified_knot_vector = curves(1)%knot_vector

    ! Use Greville abscissae as interpolation parameters (matches Lsurf: bustar = bu.greville())
    allocate(unified_parameter_list(curves(1)%num_cpoints))
    unified_parameter_list = get_greville_from_knot_vector(degree, curves(1)%num_cpoints, unified_knot_vector)

    if (verbose) then
      write(*,'(A,I0,A)') '      Unified knot vector has ', size(unified_knot_vector), ' knots'
      write(*,'(A,I0,A)') '      Each curve has ', curves(1)%num_cpoints, ' control points'
      write(*,'(A)') '      Re-interpolating all curves at Greville abscissae...'
    end if

    allocate(greville_eval(dim_u, curves(1)%num_cpoints))

    ! Re-evaluate curve 1 at its own Greville sites and recompute control points
    do j = 1, curves(1)%num_cpoints
      greville_eval(:, j) = curves(1)%evaluate(unified_parameter_list(j))
    end do
    deallocate(curves(1)%parameter_list)
    allocate(curves(1)%parameter_list(size(unified_parameter_list)))
    curves(1)%parameter_list = unified_parameter_list
    if (allocated(curves(1)%c_points)) deallocate(curves(1)%c_points)
    call curves(1)%calculate_control_points(greville_eval)

    ! For curves 2..N: evaluate BEFORE overwriting, then re-interpolate on the unified basis
    do i = 2, num_curves
      do j = 1, size(unified_parameter_list)
        greville_eval(:, j) = curves(i)%evaluate(unified_parameter_list(j))
      end do

      if (allocated(curves(i)%knot_vector))    deallocate(curves(i)%knot_vector)
      if (allocated(curves(i)%parameter_list)) deallocate(curves(i)%parameter_list)
      if (allocated(curves(i)%c_points))       deallocate(curves(i)%c_points)

      call curves(i)%initialize(degree, .false., .false., greville_eval)

      allocate(curves(i)%knot_vector(size(unified_knot_vector)))
      allocate(curves(i)%parameter_list(size(unified_parameter_list)))
      curves(i)%knot_vector    = unified_knot_vector
      curves(i)%parameter_list = unified_parameter_list
      curves(i)%num_knots      = size(unified_knot_vector)

      call curves(i)%calculate_control_points(greville_eval)
    end do

    deallocate(unified_params, resampled_points, unified_knot_vector, unified_parameter_list, greville_eval)

  end subroutine harmonize_curves_by_resampling


  !##################################################################################################
  !>@brief Harmonizes curves using the LCM of all knot vectors then re-interpolates at Greville sites.
  !!
  !!@details Phase-B of the Lsurf pipeline. Merges all input knot vectors with maximum multiplicity
  !!         at each break (preserving sharp features). The Local Curvature Maximum point (LCM)
  !!         approach delivers best fitting with lowest number of knots. Then re-interpolates every
  !!         curve at the Greville abscissae of the combined, new basis.
  !!
  !!@param curves   Input/output curves (modified in place)
  !!@param verbose  Print progress
  !!@author Johannes Rieke
  !##################################################################################################
  subroutine harmonize_curves_by_lcm_knots(curves, verbose)
    implicit none

    type(b_spline_curve), intent(inout) :: curves(:) !< Array of curves to harmonize
    logical             , intent(in   ) :: verbose   !< Print verbose progress if true

    integer               :: i, j, num_curves, dim_u, degree, unified_ncp
    real(rk), allocatable :: lcm_kv(:), merged_kv(:)
    real(rk), allocatable :: unified_parameter_list(:)
    real(rk), allocatable :: greville_eval(:,:,:)

    num_curves = size(curves)
    dim_u      = curves(1)%dimension
    degree     = curves(1)%degree

    ! Build LCM knot vector: union with max multiplicity at each break
    allocate(lcm_kv, source=curves(1)%knot_vector)
    do i = 2, num_curves
      merged_kv = merge_knot_vectors_lcm(lcm_kv, curves(i)%knot_vector)
      call move_alloc(merged_kv, lcm_kv)
    end do

    unified_ncp = size(lcm_kv) - degree - 1

    if (verbose) then
      write(*,'(A,I0,A)') '      LCM knot vector has ', size(lcm_kv), ' knots'
      write(*,'(A,I0,A)') '      Each curve will have ', unified_ncp, ' control points'
      write(*,'(A)') '      Re-interpolating all curves at Greville abscissae...'
    end if

    ! Re-interpolating all curves at Greville abscissae...
    allocate(unified_parameter_list(unified_ncp))
    unified_parameter_list = get_greville_from_knot_vector(degree, unified_ncp, lcm_kv)

    allocate(greville_eval(dim_u, unified_ncp, num_curves))

!$omp parallel do default(shared) private(i,j)
    do i = 1, num_curves
      do j = 1, unified_ncp
        greville_eval(:, j, i) = curves(i)%evaluate(unified_parameter_list(j))
      end do

      if (allocated(curves(i)%knot_vector))    deallocate(curves(i)%knot_vector)
      if (allocated(curves(i)%parameter_list)) deallocate(curves(i)%parameter_list)
      if (allocated(curves(i)%c_points))       deallocate(curves(i)%c_points)

      call curves(i)%initialize(degree, .false., .false., greville_eval(:,:,i))

      allocate(curves(i)%knot_vector(size(lcm_kv)))
      allocate(curves(i)%parameter_list(unified_ncp))
      curves(i)%knot_vector    = lcm_kv
      curves(i)%parameter_list = unified_parameter_list
      curves(i)%num_knots      = size(lcm_kv)

      call curves(i)%calculate_control_points(greville_eval(:,:,i))
    end do
!$omp end parallel do

    deallocate(lcm_kv, unified_parameter_list, greville_eval)

  end subroutine harmonize_curves_by_lcm_knots


  !##################################################################################################
  !>@brief Computes the Local Curvature Maximum (LCM) knot vector of two knot vectors.
  !!
  !!@details Knot values present in both inputs are kept with the MAXIMUM multiplicity;
  !!         knot values present in only one input are included unchanged.
  !!         Tolerance: 1e-10.
  !!
  !!@author Johannes Rieke
  !##################################################################################################
  function merge_knot_vectors_lcm(kv1, kv2, tol) result(kv_out)
    implicit none

    real(rk), intent(in)           :: kv1(:)    !< First input knot vector
    real(rk), intent(in)           :: kv2(:)    !< Second input knot vector
    real(rk), intent(in), optional :: tol       !< Tolerance for comparing knot values (default: 1e-10)
    real(rk), allocatable          :: kv_out(:) !< Output merged knot vector (LCM)

    integer, parameter  :: MAX_KNOTS = 2048
    real(rk)            :: kv_tol

    integer  :: n1, n2, i, j, ncopy
    integer  :: num_breaks1, num_breaks2, num_out
    real(rk) :: breaks1(MAX_KNOTS), breaks2(MAX_KNOTS)
    integer  :: mults1(MAX_KNOTS),  mults2(MAX_KNOTS)
    real(rk) :: tmp_knots(MAX_KNOTS * 2)

    kv_tol = 1.0e-10_rk
    if (present(tol)) then
      kv_tol = tol
    end if

    n1 = size(kv1)
    n2 = size(kv2)

    ! Extract breaks + multiplicities from kv1
    num_breaks1 = 0
    i = 1
    do while (i <= n1)
      num_breaks1 = num_breaks1 + 1
      breaks1(num_breaks1) = kv1(i)
      mults1(num_breaks1)  = 0
      do while (i <= n1)
        if (abs(kv1(i) - breaks1(num_breaks1)) > kv_tol) exit
        mults1(num_breaks1) = mults1(num_breaks1) + 1
        i = i + 1
      end do
    end do

    ! Extract breaks + multiplicities from kv2
    num_breaks2 = 0
    i = 1
    do while (i <= n2)
      num_breaks2 = num_breaks2 + 1
      breaks2(num_breaks2) = kv2(i)
      mults2(num_breaks2)  = 0
      do while (i <= n2)
        if (abs(kv2(i) - breaks2(num_breaks2)) > kv_tol) exit
        mults2(num_breaks2) = mults2(num_breaks2) + 1
        i = i + 1
      end do
    end do

    ! Build merged knot vector with a linear merge over sorted break arrays
    num_out = 0
    i = 1
    j = 1
    do while (i <= num_breaks1 .and. j <= num_breaks2)
      if (abs(breaks1(i) - breaks2(j)) <= kv_tol) then
        ncopy = max(mults1(i), mults2(j))
        tmp_knots(num_out + 1:num_out + ncopy) = breaks1(i)
        num_out = num_out + ncopy
        i = i + 1
        j = j + 1
      else if (breaks1(i) < breaks2(j)) then
        ncopy = mults1(i)
        tmp_knots(num_out + 1:num_out + ncopy) = breaks1(i)
        num_out = num_out + ncopy
        i = i + 1
      else
        ncopy = mults2(j)
        tmp_knots(num_out + 1:num_out + ncopy) = breaks2(j)
        num_out = num_out + ncopy
        j = j + 1
      end if
    end do

    do while (i <= num_breaks1)
      ncopy = mults1(i)
      tmp_knots(num_out + 1:num_out + ncopy) = breaks1(i)
      num_out = num_out + ncopy
      i = i + 1
    end do

    do while (j <= num_breaks2)
      ncopy = mults2(j)
      tmp_knots(num_out + 1:num_out + ncopy) = breaks2(j)
      num_out = num_out + ncopy
      j = j + 1
    end do

    allocate(kv_out(num_out))
    kv_out = tmp_knots(1:num_out)

  end function merge_knot_vectors_lcm

end module FLIES_curve_refinement
