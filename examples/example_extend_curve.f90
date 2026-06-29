!####################################################################################################
!>@brief Example program demonstrating the extend method for B-spline curves using SISL-inspired
!!       algorithm. This example creates a simple cubic B-spline curve and extends it at both ends
!!       WITHOUT re-sampling (preserves original curve exactly).
!!@author Johannes Rieke
!!@date   09.01.2025
!####################################################################################################
program example_extend_curve
  use FLIES_precision, only: rk
  use FLIES_core_curve, only: b_spline_curve
  implicit none

  type(b_spline_curve) :: original_curve
  type(b_spline_curve) :: extended_at_start
  type(b_spline_curve) :: extended_at_end
  type(b_spline_curve) :: extended_both

  integer, parameter   :: num_points = 5
  integer              :: i
  real(rk)             :: curve_points(3, num_points)
  real(rk)             :: extend_length
  real(rk)             :: test_point(3)
  real(rk)             :: test_tangent(3)
  real(rk)             :: verification_point(3)

  ! Create a simple S-shaped curve in 3D
  curve_points(:,1) = [0.0_rk,  0.0_rk,  0.0_rk]
  curve_points(:,2) = [1.0_rk,  1.0_rk,  0.5_rk]
  curve_points(:,3) = [2.0_rk,  0.0_rk,  1.0_rk]
  curve_points(:,4) = [3.0_rk, -1.0_rk,  1.5_rk]
  curve_points(:,5) = [4.0_rk,  0.0_rk,  2.0_rk]

  write(*,'(A)') '============================================================'
  write(*,'(A)') 'B-spline Curve Extension Example (SISL-Inspired Algorithm)'
  write(*,'(A)') '============================================================'
  write(*,*)

  ! Create the original curve (degree 3, cubic)
  write(*,'(A)') 'Creating original cubic B-spline curve...'
  call original_curve%create(degree=3, curve_point_list=curve_points, &
                            rational=.false., method='chord_length')

  write(*,'(A,I0)') '  Number of control points: ', original_curve%num_cpoints
  write(*,'(A,I0)') '  Degree: ', original_curve%degree
  write(*,*)

  ! Test evaluation at start and end
  test_point = original_curve%evaluate_at_parameter(0.0_rk)
  test_tangent = original_curve%evaluate_deriv(0.0_rk)
  write(*,'(A,3F10.4)') '  Start point:   ', test_point
  write(*,'(A,3F10.4)') '  Start tangent: ', test_tangent
  write(*,*)

  test_point = original_curve%evaluate_at_parameter(1.0_rk)
  test_tangent = original_curve%evaluate_deriv(1.0_rk)
  write(*,'(A,3F10.4)') '  End point:     ', test_point
  write(*,'(A,3F10.4)') '  End tangent:   ', test_tangent
  write(*,*)

  ! Extension length
  extend_length = 1.5_rk

  ! ========================================================================
  ! Extend at start
  ! ========================================================================
  write(*,'(A)') '------------------------------------------------------------'
  write(*,'(A,F6.2,A)') 'Extending curve at START by ', extend_length, ' units...'
  write(*,'(A)') '(Using SISL-inspired algorithm - NO re-sampling)'
  write(*,'(A)') '------------------------------------------------------------'
  extended_at_start = original_curve%extend(extend_length=extend_length, &
                                            extend_at_start=.true.)

  test_point = extended_at_start%evaluate_at_parameter(0.0_rk)
  test_tangent = extended_at_start%evaluate_deriv(0.0_rk)
  write(*,'(A,3F10.4)') '  New start point:   ', test_point
  write(*,'(A,3F10.4)') '  New start tangent: ', test_tangent
  write(*,'(A,I0)') '  New control point count: ', extended_at_start%num_cpoints
  write(*,*)

  ! Verify original curve is preserved
  write(*,'(A)') '  Verifying original curve preservation...'
  verification_point = original_curve%evaluate_at_parameter(0.5_rk)
  test_point = extended_at_start%evaluate_at_parameter(0.5_rk)
  write(*,'(A,3F12.6)') '    Original at t=0.5: ', verification_point
  write(*,'(A,3F12.6)') '    Extended at t=0.5: ', test_point
  write(*,'(A,ES12.4)') '    Difference (should be ~0): ', &
    sqrt(sum((verification_point - test_point)**2))
  write(*,*)

  ! ========================================================================
  ! Extend at end
  ! ========================================================================
  write(*,'(A)') '------------------------------------------------------------'
  write(*,'(A,F6.2,A)') 'Extending curve at END by ', extend_length, ' units...'
  write(*,'(A)') '------------------------------------------------------------'
  extended_at_end = original_curve%extend(extend_length=extend_length, &
                                          extend_at_start=.false.)

  test_point = extended_at_end%evaluate_at_parameter(1.0_rk)
  test_tangent = extended_at_end%evaluate_deriv(1.0_rk)
  write(*,'(A,3F10.4)') '  New end point:     ', test_point
  write(*,'(A,3F10.4)') '  New end tangent:   ', test_tangent
  write(*,'(A,I0)') '  New control point count: ', extended_at_end%num_cpoints
  write(*,*)

  ! Verify original curve is preserved
  write(*,'(A)') '  Verifying original curve preservation...'
  verification_point = original_curve%evaluate_at_parameter(0.5_rk)
  test_point = extended_at_end%evaluate_at_parameter(0.5_rk)
  write(*,'(A,3F12.6)') '    Original at t=0.5: ', verification_point
  write(*,'(A,3F12.6)') '    Extended at t=0.5: ', test_point
  write(*,'(A,ES12.4)') '    Difference (should be ~0): ', &
    sqrt(sum((verification_point - test_point)**2))
  write(*,*)

  ! ========================================================================
  ! Extend at both ends (chain operations)
  ! ========================================================================
  write(*,'(A)') '------------------------------------------------------------'
  write(*,'(A,F6.2,A)') 'Extending curve at BOTH ends by ', extend_length, ' units...'
  write(*,'(A)') '------------------------------------------------------------'
  extended_both = original_curve%extend(extend_length=extend_length, &
                                        extend_at_start=.true.)
  extended_both = extended_both%extend(extend_length=extend_length, &
                                       extend_at_start=.false.)

  test_point = extended_both%evaluate_at_parameter(0.0_rk)
  test_tangent = extended_both%evaluate_deriv(0.0_rk)
  write(*,'(A,3F10.4)') '  New start point:   ', test_point
  write(*,'(A,3F10.4)') '  New start tangent: ', test_tangent
  write(*,*)

  test_point = extended_both%evaluate_at_parameter(1.0_rk)
  test_tangent = extended_both%evaluate_deriv(1.0_rk)
  write(*,'(A,3F10.4)') '  New end point:     ', test_point
  write(*,'(A,3F10.4)') '  New end tangent:   ', test_tangent
  write(*,'(A,I0)') '  Total control points: ', extended_both%num_cpoints
  write(*,*)

  ! ========================================================================
  ! Tangent continuity verification
  ! ========================================================================
  write(*,'(A)') '------------------------------------------------------------'
  write(*,'(A)') 'Verifying C1 (tangent) continuity at junction...'
  write(*,'(A)') '------------------------------------------------------------'

  ! For start extension: Check tangent slightly inside extension and original
  test_tangent = extended_at_start%evaluate_deriv(0.2_rk)
  write(*,'(A,3F10.4)') '  Tangent at t=0.2 (in extension): ', test_tangent

  verification_point = original_curve%evaluate_deriv(0.0_rk)
  write(*,'(A,3F10.4)') '  Original start tangent:          ', verification_point

  ! Compute angle between tangents (should be small)
  test_tangent = test_tangent / sqrt(sum(test_tangent**2))
  verification_point = verification_point / sqrt(sum(verification_point**2))
  write(*,'(A,F10.6,A)') '  Angle difference: ', &
    acos(max(-1.0_rk, min(1.0_rk, dot_product(test_tangent, verification_point)))) * 180.0_rk / acos(-1.0_rk), &
    ' degrees (should be small)'
  write(*,*)

  ! Clean up
  call original_curve%destroy()
  call extended_at_start%destroy()
  call extended_at_end%destroy()
  call extended_both%destroy()

  write(*,'(A)') '============================================================'
  write(*,'(A)') 'Example completed successfully!'
  write(*,'(A)') '============================================================'
  write(*,*)
  write(*,'(A)') 'Key takeaway: The SISL-inspired algorithm preserves the'
  write(*,'(A)') 'original curve EXACTLY (no re-sampling error) while'
  write(*,'(A)') 'maintaining C1 continuity at the connection point.'

end program example_extend_curve
