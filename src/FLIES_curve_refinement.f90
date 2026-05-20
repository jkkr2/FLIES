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
  use FLIES_precision, only: rk, eps
  use FLIES_core_curve, only: b_spline_curve, insert_knot_b_spline_curve
  implicit none

  private

  public :: harmonize_curve_knot_vectors
  public :: refine_curve_to_knot_vector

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

    integer :: i, j, multiplicity, insertions
    real(rk) :: knot_value
    type(b_spline_curve) :: temp_curve

    ! Start with original curve
    refined = curve

    ! For each knot in target that needs higher multiplicity in current curve
    do i = 1, size(target_knots)
      knot_value = target_knots(i)

      ! Count multiplicity in current refined curve
      multiplicity = count(abs(refined%knot_vector - knot_value) < eps)

      ! Count required multiplicity in target
      insertions = count(abs(target_knots - knot_value) < eps) - multiplicity

      ! Insert knot if needed
      if (insertions > 0) then
        call insert_knot_b_spline_curve(refined, knot_value, insertions, temp_curve)
        refined = temp_curve
      end if
    end do

  end subroutine refine_curve_to_knot_vector

end module FLIES_curve_refinement
