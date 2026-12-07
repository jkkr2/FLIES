!####################################################################################################
!>@brief Alternate surface-plane intersection following the patch-based D2PSXT workflow.
!!
!! This module mirrors the high-level D2PSXT strategy on top of the FLIES object model:
!!
!! 1. coefficient-level scalarization test against the plane
!! 2. global overlap detection
!! 3. subdivision into local C2 patches derived from knot multiplicities
!! 4. local intersection tracing on each patch in normalized [0,1]x[0,1] coordinates
!! 5. endpoint-based global reassembly of the patchwise traces
!!
!! The local patch tracing reuses FLIES surface / curve evaluation and the public
!! `intersect_curve_plane` routine for exact patch-boundary recovery.
!####################################################################################################
module FLIES_core_inters_sp
  use FLIES_precision        , only: rk, eps
  use FLIES_aux_math         , only: cross_norm
  use FLIES_aux_solve        , only: solve_linear_equation
  use FLIES_core_curve       , only: b_spline_curve
  use FLIES_core_surface     , only: b_spline_surface, b_spline_plane
  use FLIES_core_inters_cp   , only: intersect_curve_plane
  implicit none

  private

  public :: intersect_surface_plane
  public :: refine_surface_plane_curve_collocation
  public :: polyline_component_t

  type :: interval_list_t
    integer :: n = 0
    real(rk), allocatable :: lo(:)
    real(rk), allocatable :: hi(:)
  end type interval_list_t

  type :: polyline_component_t
    integer :: n = 0
    logical :: active = .true.
    real(rk), allocatable :: pts(:,:)
    real(rk), allocatable :: uv(:,:)
  end type polyline_component_t

  type :: plane_bounds_frame_t
    logical  :: valid = .false.
    real(rk) :: origin(3) = 0.0_rk
    real(rk) :: edge_u(3) = 0.0_rk
    real(rk) :: edge_v(3) = 0.0_rk
    real(rk) :: grad_u(3) = 0.0_rk
    real(rk) :: grad_v(3) = 0.0_rk
  end type plane_bounds_frame_t

contains

  !##################################################################################################
  !>@brief Alternate patch-based surface-plane intersection.
  !!
  !! Status codes:
  !! - `0`: success, at least one curve component returned
  !! - `1`: no curve components found
  !! - `2`: the complete surface is contained in the plane within tolerance
  !! - `3`: at least one local patch is contained in the plane; returned curves exclude overlap regions
  !!
  !! Optional inputs:
  !! - `collocation=.true.` applies the parameter-space collocation refinement to each final
  !!   component before the returned 3D curve is created.
  !!
  !! Optional outputs:
  !! - `inter_comp(1:n_curves)` stores the final refined polyline components, including
  !!   Cartesian points and surface `(u,v)` samples for each returned curve.
  !##################################################################################################
  subroutine intersect_surface_plane(surface, plane, inter_curves, n_curves, status, &
                                     tolerance, max_iterations, num_subdivisions, geom_tol, &
                                     consider_plane_bounds, collocation, &
                                     inter_comp)
    implicit none
    type(b_spline_surface),                            intent(in)  :: surface            !< Input B-spline surface.
    type(b_spline_plane),                              intent(in)  :: plane              !< Input cutting plane.
    type(b_spline_curve), allocatable,                 intent(out) :: inter_curves(:)    !< Output array of intersection curve components.
    integer,                                           intent(out) :: n_curves           !< Number of returned curve components.
    integer,                                           intent(out) :: status             !< Status code of the intersection process.
    real(rk), optional,                                intent(in)  :: tolerance          !< Optional Newton / parameter convergence tolerance.
    integer, optional,                                 intent(in)  :: max_iterations     !< Optional maximum number of local Newton iterations.
    integer, optional,                                 intent(in)  :: num_subdivisions   !< Optional base sampling resolution per patch direction.
    real(rk), optional,                                intent(in)  :: geom_tol           !< Optional geometric on-plane tolerance.
    logical, optional,                                 intent(in)  :: consider_plane_bounds !< Optional flag to clip the result to the finite `plane` patch.
    logical, optional,                                 intent(in)  :: collocation        !< Optional flag to collocation-refine the final parameter-space curve.
    type(polyline_component_t), allocatable, optional, intent(out) :: inter_comp(:)      !< Final refined polyline components for each returned curve on surface.

    integer, parameter :: CURVE_DEGREE = 3

    type(interval_list_t)               :: u_intervals, v_intervals
    type(polyline_component_t), allocatable :: all_components(:)
    type(polyline_component_t)          :: comp
    type(b_spline_surface)              :: patch
    type(b_spline_curve)                :: curve_uv, refined_curve_uv
    real(rk)                            :: tol, gtol, patch_maxabs, base_curve_residual, refined_curve_residual
    integer                             :: max_iter, base_num_subdiv
    integer                             :: iu, iv, n_local, i, n_active, collocation_status
    logical                             :: any_patch_overlap
    logical                             :: limit_to_plane_bounds, use_collocation
    logical                             :: appended
    real(rk)                            :: u_lo, u_hi, v_lo, v_hi
    type(polyline_component_t), allocatable :: local_components(:)

    tol = 1.0e-10_rk
    gtol = 1.0e-6_rk
    max_iter = 50
    base_num_subdiv = 40

    if (present(tolerance))        tol = tolerance
    if (present(geom_tol))         gtol = geom_tol
    if (present(max_iterations))   max_iter = max_iterations
    if (present(num_subdivisions)) base_num_subdiv = num_subdivisions
    limit_to_plane_bounds = .false.
    if (present(consider_plane_bounds)) limit_to_plane_bounds = consider_plane_bounds
    use_collocation = .false.
    if (present(collocation)) use_collocation = collocation

    n_curves = 0
    status = 1
    allocate(inter_curves(0))
    allocate(all_components(0))
    any_patch_overlap = .false.

    ! --- check if surface lies entirely on the plane and return if it is the case
    call plane_residual_control_maxabs(surface, plane, patch_maxabs)
    if (patch_maxabs < gtol) then
      status = 2
      return
    end if

    ! --- generate u and v intervals of c2 continuity
    u_intervals = compute_c2_intervals(surface%knot_vector%u, surface%order(1), surface%num_cpoints(1))
    v_intervals = compute_c2_intervals(surface%knot_vector%v, surface%order(2), surface%num_cpoints(2))

    if (u_intervals%n == 1 .and. v_intervals%n == 1) then
      ! only one patch, no need to subdivide
      call intersect_surface_plane_patch_components(surface, plane, tol, gtol, max_iter, base_num_subdiv, &
                                                    .true., .true., &
                                                    .true., .true., &
                                                    all_components, n_local)

    else
      ! multiple patches, loop over all and trace each one
      do iu = 1, u_intervals%n
        u_lo = u_intervals%lo(iu)
        u_hi = u_intervals%hi(iu)
        do iv = 1, v_intervals%n
          v_lo = v_intervals%lo(iv)
          v_hi = v_intervals%hi(iv)

          call extract_surface_patch(surface, u_lo, u_hi, v_lo, v_hi, patch)
          call plane_residual_control_maxabs(patch, plane, patch_maxabs)
          if (patch_maxabs < gtol) then
            any_patch_overlap = .true.
            cycle
          end if

          call intersect_surface_plane_patch_components(patch, plane, tol, gtol, max_iter, base_num_subdiv, &
                                                        abs(u_lo) <= eps, abs(u_hi - 1.0_rk) <= eps, &
                                                        abs(v_lo) <= eps, abs(v_hi - 1.0_rk) <= eps, &
                                                        local_components, n_local)
          if (n_local <= 0) cycle

          do i = 1, n_local
            call map_component_to_global_params(local_components(i), u_lo, u_hi, v_lo, v_hi)
            comp = local_components(i)
            call append_component_list(all_components, comp)
          end do
        end do
      end do
    end if

    call merge_component_list(all_components, max(10.0_rk * tol, 10.0_rk * gtol), 10.0_rk * gtol)
    if (limit_to_plane_bounds) then
      call clip_component_list_to_plane_bounds(surface, plane, tol, gtol, max_iter, all_components)
      call merge_component_list(all_components, max(10.0_rk * tol, 10.0_rk * gtol), 10.0_rk * gtol)
    end if
    n_active = count([(all_components(i)%active, i=1, size(all_components))])

    if (n_active == 0) then
      status = merge(3, 1, any_patch_overlap)
      return
    end if

    n_curves = n_active
    if (allocated(inter_curves)) deallocate(inter_curves)
    allocate(inter_curves(n_curves))

    appended = .false.
    n_active = 0
    do i = 1, size(all_components)
      if (.not. all_components(i)%active) cycle
      if (use_collocation) then
        call create_uv_curve_from_component(all_components(i), CURVE_DEGREE, curve_uv)
        call refine_surface_plane_curve_collocation(surface, plane, curve_uv, refined_curve_uv, collocation_status, &
                                                    tolerance=tol, geom_tol=gtol, max_iterations=max_iter)
        call evaluate_surface_plane_curve_uv_residual(surface, plane, curve_uv, base_curve_residual)
        call evaluate_surface_plane_curve_uv_residual(surface, plane, refined_curve_uv, refined_curve_residual)
        if (collocation_status == 0 .and. refined_curve_residual <= max(gtol, base_curve_residual)) then
          call resample_component_from_curve_uv(surface, refined_curve_uv, all_components(i))
        end if
      end if
      n_active = n_active + 1
      call create_curve_from_component(all_components(i), CURVE_DEGREE, inter_curves(n_active))
      appended = .true.
    end do

    if (appended) then
      status = merge(3, 0, any_patch_overlap)
    else
      status = merge(3, 1, any_patch_overlap)
    end if

    if(present(inter_comp)) then
      allocate(inter_comp(n_curves))
      n_active = 0
      do i = 1, n_curves
        do while (.not. all_components(n_active + 1)%active)
          n_active = n_active + 1
        end do
        n_active = n_active + 1
        inter_comp(i) = all_components(n_active)
      end do
    end if

  end subroutine intersect_surface_plane

  !##################################################################################################
  !>@brief Create a FLIES B-spline curve from one traced polyline component.
  !!
  !! Degenerate one-point components are converted to a degree-1 two-point curve with identical
  !! endpoints. Multi-point components are interpolated with chord-length parameterization and the
  !! requested maximum degree.
  !##################################################################################################
  subroutine create_curve_from_component(comp, degree_max, curve)
    implicit none
    type(polyline_component_t), intent(in)  :: comp        !< Input ordered polyline component.
    integer,                    intent(in)  :: degree_max  !< Maximum spline degree to use for interpolation.
    type(b_spline_curve),       intent(out) :: curve       !< Created FLIES B-spline curve.

    integer               :: degree
    real(rk)              :: deg_pts(3, 2)

    if (comp%n <= 0) then
      deg_pts = 0.0_rk
      call curve%create(1, deg_pts)
    else if (comp%n == 1) then
      deg_pts(:,1) = comp%pts(:,1)
      deg_pts(:,2) = comp%pts(:,1)
      call curve%create(1, deg_pts)
    else
      degree = min(degree_max, comp%n - 1)
      call curve%create(degree, comp%pts, method='chord_length')
    end if
  end subroutine create_curve_from_component

  !##################################################################################################
  !>@brief Create a 2D parameter-space B-spline curve from one traced polyline component.
  !##################################################################################################
  subroutine create_uv_curve_from_component(comp, degree_max, curve_uv)
    implicit none
    type(polyline_component_t), intent(in)  :: comp        !< Input ordered polyline component.
    integer,                    intent(in)  :: degree_max  !< Maximum spline degree to use for interpolation.
    type(b_spline_curve),       intent(out) :: curve_uv    !< Created FLIES B-spline curve in surface parameter space.

    integer               :: degree
    real(rk)              :: deg_uv(2, 2)

    if (comp%n <= 0) then
      deg_uv = 0.0_rk
      call curve_uv%create(1, deg_uv)
    else if (comp%n == 1) then
      deg_uv(:,1) = comp%uv(:,1)
      deg_uv(:,2) = comp%uv(:,1)
      call curve_uv%create(1, deg_uv)
    else
      degree = min(degree_max, comp%n - 1)
      call curve_uv%create(degree, comp%uv, method='chord_length')
    end if
  end subroutine create_uv_curve_from_component

  !##################################################################################################
  !>@brief Resample one component from a parameter-space curve and update its Cartesian points.
  !##################################################################################################
  subroutine resample_component_from_curve_uv(surface, curve_uv, comp)
    implicit none
    type(b_spline_surface),     intent(in)    :: surface    !< Input surface used to map `(u,v)` to Cartesian points.
    type(b_spline_curve),       intent(in)    :: curve_uv   !< Refined 2D parameter-space curve.
    type(polyline_component_t), intent(inout) :: comp       !< Component overwritten by resampled `(u,v)` and points.

    integer :: i
    real(rk), allocatable :: sample_t(:), pts_new(:,:), uv_new(:,:)

    if (comp%n <= 0) return

    call build_component_chord_params(comp, sample_t)
    allocate(pts_new(3, comp%n))
    allocate(uv_new(2, comp%n))

    do i = 1, comp%n
      uv_new(:, i) = curve_uv%evaluate(sample_t(i))
      uv_new(:, i) = max(0.0_rk, min(1.0_rk, uv_new(:, i)))
      pts_new(:, i) = surface%evaluate(uv_new(1, i), uv_new(2, i))
    end do

    comp%uv  = uv_new
    comp%pts = pts_new
  end subroutine resample_component_from_curve_uv

  !##################################################################################################
  !>@brief Sample a parameter-space curve on the surface and report the maximum plane residual.
  !##################################################################################################
  subroutine evaluate_surface_plane_curve_uv_residual(surface, plane, curve_uv, max_residual)
    implicit none
    type(b_spline_surface), intent(in)  :: surface        !< Input surface used to map `(u,v)` to Cartesian points.
    type(b_spline_plane),   intent(in)  :: plane          !< Reference plane.
    type(b_spline_curve),   intent(in)  :: curve_uv       !< Parameter-space curve to validate.
    real(rk),               intent(out) :: max_residual   !< Maximum absolute plane residual over the samples.

    integer, parameter :: NUM_VALIDATE_SAMPLES = 33

    integer  :: i
    real(rk) :: nvec(3), pref(3), t, uv(2), pt(3), residual

    max_residual = huge(1.0_rk)
    if (curve_uv%dimension /= 2) return

    nvec = plane%normal()
    pref = plane%reference_point()
    max_residual = 0.0_rk

    do i = 1, NUM_VALIDATE_SAMPLES
      if (NUM_VALIDATE_SAMPLES == 1) then
        t = 0.0_rk
      else
        t = real(i - 1, rk) / real(NUM_VALIDATE_SAMPLES - 1, rk)
      end if
      uv = curve_uv%evaluate(t)
      uv = max(0.0_rk, min(1.0_rk, uv))
      pt = surface%evaluate(uv(1), uv(2))
      residual = abs(dot_product(nvec, pt - pref))
      max_residual = max(max_residual, residual)
    end do
  end subroutine evaluate_surface_plane_curve_uv_residual

  !##################################################################################################
  !>@brief Build normalized chord-length parameters for one polyline component.
  !##################################################################################################
  subroutine build_component_chord_params(comp, params)
    implicit none
    type(polyline_component_t), intent(in)  :: comp         !< Input ordered polyline component.
    real(rk), allocatable,      intent(out) :: params(:)    !< Normalized chord-length parameters in `[0,1]`.

    integer  :: i
    real(rk) :: total_len, seg_len

    allocate(params(comp%n))
    if (comp%n <= 0) return

    params(1) = 0.0_rk
    if (comp%n == 1) return

    total_len = 0.0_rk
    do i = 1, comp%n - 1
      seg_len = sqrt(sum((comp%pts(:, i+1) - comp%pts(:, i))**2))
      total_len = total_len + seg_len
      params(i+1) = total_len
    end do

    if (total_len > eps) then
      params = params / total_len
    else
      do i = 2, comp%n
        params(i) = real(i - 1, rk) / real(comp%n - 1, rk)
      end do
    end if
  end subroutine build_component_chord_params

  !##################################################################################################
  !>@brief Check fitted-curve plane residuals and return the worst offending polyline interval.
  !##################################################################################################
  subroutine validate_component_curve_residual_alt(curve, plane, comp, worst_interval, worst_residual)
    implicit none
    type(b_spline_curve),       intent(in)  :: curve            !< Current fitted curve.
    type(b_spline_plane),       intent(in)  :: plane            !< Cutting plane.
    type(polyline_component_t), intent(in)  :: comp             !< Source polyline component.
    integer,                    intent(out) :: worst_interval   !< Interval index with the largest residual.
    real(rk),                   intent(out) :: worst_residual   !< Largest absolute plane residual found.

    integer, parameter :: NUM_SAMPLE_INNER = 3
    integer, parameter :: NUM_SAMPLE_END   = 5

    integer :: i, j, n_sample
    real(rk) :: p_normal(3), p_ref(3), t0, t1, alpha, t, residual
    real(rk) :: pt(3)
    real(rk), allocatable :: params(:)

    worst_interval = 0
    worst_residual = 0.0_rk
    if (comp%n < 2) return

    p_normal = plane%normal()
    p_ref    = plane%reference_point()
    call build_component_chord_params(comp, params)

    do i = 1, comp%n - 1
      t0 = params(i)
      t1 = params(i+1)
      if (t1 - t0 <= eps) cycle

      n_sample = NUM_SAMPLE_INNER
      if (i <= 2 .or. i >= comp%n - 2) n_sample = NUM_SAMPLE_END

      do j = 1, n_sample
        alpha = real(j, rk) / real(n_sample + 1, rk)
        t = (1.0_rk - alpha) * t0 + alpha * t1
        pt = curve%evaluate(t)
        residual = abs(dot_product(p_normal, pt - p_ref))
        if (residual > worst_residual) then
          worst_residual = residual
          worst_interval = i
        end if
      end do
    end do

    if (allocated(params)) deallocate(params)
  end subroutine validate_component_curve_residual_alt

  !##################################################################################################
  !>@brief Insert a refined midpoint into one polyline interval.
  !##################################################################################################
  subroutine insert_component_midpoint_alt(surface, plane, comp, interval_idx, tol, gtol, max_iter, inserted)
    implicit none
    type(b_spline_surface),      intent(in)    :: surface        !< Input surface in global parameters.
    type(b_spline_plane),        intent(in)    :: plane          !< Cutting plane.
    type(polyline_component_t),  intent(inout) :: comp           !< Polyline component to refine.
    integer,                     intent(in)    :: interval_idx   !< Interval to split.
    real(rk),                    intent(in)    :: tol            !< Parameter convergence tolerance.
    real(rk),                    intent(in)    :: gtol           !< Geometric on-plane tolerance.
    integer,                     intent(in)    :: max_iter       !< Maximum Newton iterations.
    logical,                     intent(out)   :: inserted       !< True if a new point was inserted.

    logical  :: converged
    integer  :: i
    real(rk) :: p_normal(3), p_ref(3), u_mid, v_mid
    real(rk) :: pt_mid(3), duv_left, duv_right, dxyz_left, dxyz_right
    real(rk), allocatable :: pts_new(:,:), uv_new(:,:)

    inserted = .false.
    if (comp%n < 2) return
    if (interval_idx < 1 .or. interval_idx >= comp%n) return

    p_normal = plane%normal()
    p_ref    = plane%reference_point()
    u_mid = 0.5_rk * (comp%uv(1, interval_idx) + comp%uv(1, interval_idx + 1))
    v_mid = 0.5_rk * (comp%uv(2, interval_idx) + comp%uv(2, interval_idx + 1))
    call refine_surface_plane_seed_alt(surface, p_normal, p_ref, u_mid, v_mid, tol, gtol, max_iter, converged)
    if (.not. converged) return

    pt_mid = surface%evaluate(u_mid, v_mid)
    duv_left  = sqrt(sum((comp%uv(:, interval_idx    ) - [u_mid, v_mid])**2))
    duv_right = sqrt(sum((comp%uv(:, interval_idx + 1) - [u_mid, v_mid])**2))
    dxyz_left  = sqrt(sum((comp%pts(:, interval_idx    ) - pt_mid)**2))
    dxyz_right = sqrt(sum((comp%pts(:, interval_idx + 1) - pt_mid)**2))
    if ((duv_left <= 10.0_rk * tol .or. dxyz_left <= 10.0_rk * gtol) .or. &
        (duv_right <= 10.0_rk * tol .or. dxyz_right <= 10.0_rk * gtol)) return

    allocate(pts_new(3, comp%n + 1))
    allocate(uv_new(2, comp%n + 1))

    if (interval_idx > 1) then
      pts_new(:, 1:interval_idx) = comp%pts(:, 1:interval_idx)
      uv_new(:,  1:interval_idx) = comp%uv(:,  1:interval_idx)
    else
      pts_new(:, 1) = comp%pts(:, 1)
      uv_new(:,  1) = comp%uv(:,  1)
    end if

    pts_new(:, interval_idx + 1) = pt_mid
    uv_new(:,  interval_idx + 1) = [u_mid, v_mid]

    do i = interval_idx + 1, comp%n
      pts_new(:, i + 1) = comp%pts(:, i)
      uv_new(:,  i + 1) = comp%uv(:,  i)
    end do

    comp%pts = pts_new
    comp%uv  = uv_new
    comp%n   = comp%n + 1
    inserted = .true.
  end subroutine insert_component_midpoint_alt

  !##################################################################################################
  !>@brief Iteratively refine a component until the fitted curve satisfies the plane residual check.
  !##################################################################################################
  subroutine refine_component_by_curve_residual_alt(surface, plane, comp, degree_max, tol, gtol, max_iter)
    implicit none
    type(b_spline_surface),     intent(in)    :: surface        !< Input surface in global parameters.
    type(b_spline_plane),       intent(in)    :: plane          !< Cutting plane.
    type(polyline_component_t), intent(inout) :: comp           !< Component to refine in place.
    integer,                    intent(in)    :: degree_max     !< Maximum spline degree used for refitting.
    real(rk),                   intent(in)    :: tol            !< Parameter convergence tolerance.
    real(rk),                   intent(in)    :: gtol           !< Geometric on-plane tolerance.
    integer,                    intent(in)    :: max_iter       !< Maximum Newton iterations.

    integer, parameter :: MAX_REFINE_PASSES = 8

    logical :: inserted
    integer :: pass, worst_interval
    real(rk) :: worst_residual
    type(b_spline_curve) :: curve

    if (comp%n < 2) return

    do pass = 1, MAX_REFINE_PASSES
      call create_curve_from_component(comp, degree_max, curve)
      call validate_component_curve_residual_alt(curve, plane, comp, worst_interval, worst_residual)
      if (worst_interval <= 0) exit
      if (worst_residual <= gtol) exit

      call insert_component_midpoint_alt(surface, plane, comp, worst_interval, tol, gtol, max_iter, inserted)
      if (.not. inserted) exit
    end do
  end subroutine refine_component_by_curve_residual_alt

  !##################################################################################################
  !>@brief Evaluate the maximum absolute plane residual on the surface control net.
  !!
  !! This is the coefficient-level scalarization test analogous to the D2PSXT containment check.
  !! For rational surfaces the homogeneous weight is included so the test remains conservative.
  !##################################################################################################
  subroutine plane_residual_control_maxabs(surface, plane, maxabs_coeff)
    implicit none
    type(b_spline_surface), intent(in)  :: surface        !< Surface whose control net is tested.
    type(b_spline_plane),   intent(in)  :: plane          !< Reference plane for the residual test.
    real(rk),               intent(out) :: maxabs_coeff   !< Maximum absolute scalarized control coefficient.

    integer  :: i, j
    real(rk) :: n(3), p0(3), d, coeff, w

    n  = plane%normal()
    p0 = plane%reference_point()
    d  = dot_product(n, p0)

    maxabs_coeff = 0.0_rk
    do j = 1, surface%num_cpoints(2)
      do i = 1, surface%num_cpoints(1)
        if (surface%rational) then
          w = surface%c_points(surface%dimension+1, i, j)
          coeff = w * (dot_product(n, surface%c_points(1:3, i, j)) - d)
        else
          coeff = dot_product(n, surface%c_points(1:3, i, j)) - d
        end if
        maxabs_coeff = max(maxabs_coeff, abs(coeff))
      end do
    end do
  end subroutine plane_residual_control_maxabs

  !##################################################################################################
  !>@brief Partition one knot direction into intervals whose interior continuity is at least `C2`.
  !!
  !! Unique knot values are inspected together with their multiplicities. A new interval boundary is
  !! inserted whenever the next knot multiplicity would reduce continuity below `C2`, or when the end
  !! of the parameter range is reached.
  !##################################################################################################
  pure function compute_c2_intervals(knots, order, num_cpoints) result(intervals)
    implicit none
    real(rk),                intent(in)  :: knots(:)       !< Knot vector in one parameter direction.
    integer,                 intent(in)  :: order          !< Spline order in that parameter direction.
    integer,                 intent(in)  :: num_cpoints    !< Number of control points in that direction.
    type(interval_list_t)                :: intervals      !< Returned list of admissible `C2` parameter intervals.

    integer :: i, j, nuniq, span_count, mult_next
    real(rk), allocatable :: uniq(:)
    integer, allocatable  :: mult(:)
    real(rk) :: lo
    logical  :: is_boundary

    allocate(uniq(size(knots)))
    allocate(mult(size(knots)))
    nuniq = 0
    i = 1
    do while (i <= size(knots))
      nuniq = nuniq + 1
      uniq(nuniq) = knots(i)
      mult(nuniq) = 1
      j = i + 1
      do while (j <= size(knots))
        if (abs(knots(j) - knots(i)) > eps) exit
        mult(nuniq) = mult(nuniq) + 1
        j = j + 1
      end do
      i = j
    end do

    allocate(intervals%lo(max(1, nuniq-1)))
    allocate(intervals%hi(max(1, nuniq-1)))
    intervals%n = 0
    lo = uniq(1)
    span_count = 0

    do i = 1, nuniq - 1
      if (uniq(i+1) - uniq(i) <= eps) cycle
      span_count = span_count + 1
      mult_next = mult(i+1)
      is_boundary = (i == nuniq - 1)
      if (.not. is_boundary) then
        is_boundary = mult_next > max(0, order - 3)
      end if
      if (span_count >= max(1, num_cpoints)) is_boundary = .true.
      if (is_boundary) then
        intervals%n = intervals%n + 1
        intervals%lo(intervals%n) = lo
        intervals%hi(intervals%n) = uniq(i+1)
        lo = uniq(i+1)
        span_count = 0
      end if
    end do

    if (intervals%n == 0) then
      intervals%n = 1
      intervals%lo(1) = knots(1)
      intervals%hi(1) = knots(size(knots))
    end if
  end function compute_c2_intervals

  !##################################################################################################
  !>@brief Extract one rectangular surface patch and reparameterize it to `[0,1]x[0,1]`.
  !!
  !! The extraction is performed by successive calls to the existing FLIES surface split routine in
  !! `u` and `v`. The returned patch is suitable for local tracing on a normalized domain.
  !##################################################################################################
  subroutine extract_surface_patch(surface, u_lo, u_hi, v_lo, v_hi, patch)
    implicit none
    type(b_spline_surface), intent(in)  :: surface   !< Input surface to be split.
    real(rk),               intent(in)  :: u_lo      !< Lower bound of the patch in `u`.
    real(rk),               intent(in)  :: u_hi      !< Upper bound of the patch in `u`.
    real(rk),               intent(in)  :: v_lo      !< Lower bound of the patch in `v`.
    real(rk),               intent(in)  :: v_hi      !< Upper bound of the patch in `v`.
    type(b_spline_surface), intent(out) :: patch     !< Extracted and normalized surface patch.

    type(b_spline_surface) :: work, left_part, right_part
    real(rk) :: split_par

    work = surface

    if (u_hi < 1.0_rk - eps) then
      split_par = max(eps, min(1.0_rk-eps, u_hi))
      call work%split(split_par, 'u', left_part, right_part)
      work = left_part
    end if
    if (u_lo > eps) then
      split_par = u_lo
      if (u_hi < 1.0_rk - eps) split_par = u_lo / max(u_hi, eps)
      split_par = max(eps, min(1.0_rk-eps, split_par))
      call work%split(split_par, 'u', left_part, right_part)
      work = right_part
    end if

    if (v_hi < 1.0_rk - eps) then
      split_par = max(eps, min(1.0_rk-eps, v_hi))
      call work%split(split_par, 'v', left_part, right_part)
      work = left_part
    end if
    if (v_lo > eps) then
      split_par = v_lo
      if (v_hi < 1.0_rk - eps) split_par = v_lo / max(v_hi, eps)
      split_par = max(eps, min(1.0_rk-eps, split_par))
      call work%split(split_par, 'v', left_part, right_part)
      work = right_part
    end if

    patch = work
  end subroutine extract_surface_patch

  !##################################################################################################
  !>@brief Map one local patch component from normalized coordinates back to global surface parameters.
  !!
  !! The geometric points remain unchanged; only the stored `(u,v)` coordinates are affine-mapped from
  !! local `[0,1]x[0,1]` patch coordinates to the original surface parameter rectangle.
  !##################################################################################################
  subroutine map_component_to_global_params(comp, u_lo, u_hi, v_lo, v_hi)
    implicit none
    type(polyline_component_t), intent(inout) :: comp   !< Component whose local `(u,v)` values are updated.
    real(rk),                   intent(in)    :: u_lo   !< Lower global patch bound in `u`.
    real(rk),                   intent(in)    :: u_hi   !< Upper global patch bound in `u`.
    real(rk),                   intent(in)    :: v_lo   !< Lower global patch bound in `v`.
    real(rk),                   intent(in)    :: v_hi   !< Upper global patch bound in `v`.

    if (comp%n <= 0) return
    comp%uv(1,:) = u_lo + comp%uv(1,:) * (u_hi - u_lo)
    comp%uv(2,:) = v_lo + comp%uv(2,:) * (v_hi - v_lo)
  end subroutine map_component_to_global_params

  !##################################################################################################
  !>@brief Build the affine `(u,v)` frame of a finite plane patch from its corner control points.
  !##################################################################################################
  subroutine build_plane_bounds_frame(plane, frame)
    implicit none
    type(b_spline_plane),      intent(in)  :: plane   !< Finite plane patch.
    type(plane_bounds_frame_t), intent(out) :: frame  !< Affine frame used for clipping and refinement.

    real(rk) :: gram_uu, gram_uv, gram_vv, det_gram

    frame%valid  = .false.
    frame%origin = plane%c_points(1:3, 1, 1)
    frame%edge_u = plane%c_points(1:3, 2, 1) - frame%origin
    frame%edge_v = plane%c_points(1:3, 1, 2) - frame%origin

    gram_uu = dot_product(frame%edge_u, frame%edge_u)
    gram_uv = dot_product(frame%edge_u, frame%edge_v)
    gram_vv = dot_product(frame%edge_v, frame%edge_v)
    det_gram = gram_uu * gram_vv - gram_uv * gram_uv
    if (det_gram <= eps**2) return

    frame%grad_u = ( gram_vv * frame%edge_u - gram_uv * frame%edge_v) / det_gram
    frame%grad_v = (-gram_uv * frame%edge_u + gram_uu * frame%edge_v) / det_gram
    frame%valid = .true.
  end subroutine build_plane_bounds_frame

  !##################################################################################################
  !>@brief Project a Cartesian point on the supporting plane into finite plane-patch coordinates.
  !##################################################################################################
  subroutine project_point_to_plane_bounds_frame(frame, point, plane_u, plane_v)
    implicit none
    type(plane_bounds_frame_t), intent(in)  :: frame    !< Affine plane frame.
    real(rk),                   intent(in)  :: point(3) !< Cartesian point on the plane.
    real(rk),                   intent(out) :: plane_u  !< Local plane-patch `u` coordinate.
    real(rk),                   intent(out) :: plane_v  !< Local plane-patch `v` coordinate.

    real(rk) :: delta(3)

    delta = point - frame%origin
    plane_u = dot_product(frame%grad_u, delta)
    plane_v = dot_product(frame%grad_v, delta)
  end subroutine project_point_to_plane_bounds_frame

  !##################################################################################################
  !>@brief Convert geometric tolerance to a normalized plane-patch coordinate tolerance.
  !##################################################################################################
  pure function plane_bounds_param_tol(frame, tol, gtol) result(bounds_tol)
    implicit none
    type(plane_bounds_frame_t), intent(in) :: frame      !< Affine plane frame.
    real(rk),                   intent(in) :: tol        !< Surface-parameter tolerance.
    real(rk),                   intent(in) :: gtol       !< Geometric tolerance.
    real(rk)                               :: bounds_tol !< Equivalent tolerance in plane-patch coordinates.

    real(rk) :: len_u, len_v, len_ref

    len_u = norm2(frame%edge_u)
    len_v = norm2(frame%edge_v)
    len_ref = max(min(len_u, len_v), eps)
    bounds_tol = max(10.0_rk * tol, 10.0_rk * gtol / len_ref)
  end function plane_bounds_param_tol

  !##################################################################################################
  !>@brief Test if local plane-patch coordinates are inside the finite patch bounds.
  !##################################################################################################
  pure logical function plane_bounds_contains(plane_u, plane_v, bounds_tol)
    implicit none
    real(rk), intent(in) :: plane_u      !< Local plane-patch `u` coordinate.
    real(rk), intent(in) :: plane_v      !< Local plane-patch `v` coordinate.
    real(rk), intent(in) :: bounds_tol   !< Allowed tolerance around `[0,1]`.

    plane_bounds_contains = plane_u >= -bounds_tol .and. plane_u <= 1.0_rk + bounds_tol .and. &
                            plane_v >= -bounds_tol .and. plane_v <= 1.0_rk + bounds_tol
  end function plane_bounds_contains

  !##################################################################################################
  !>@brief Clip one plane-patch segment in local `(u,v)` coordinates against the unit square.
  !##################################################################################################
  subroutine clip_plane_bounds_segment(uv_start, uv_end, t_enter, t_exit, boundary_enter, boundary_exit, &
                                       intersects)
    implicit none
    real(rk), intent(in)  :: uv_start(2)      !< Segment start point in plane-patch coordinates.
    real(rk), intent(in)  :: uv_end(2)        !< Segment end point in plane-patch coordinates.
    real(rk), intent(out) :: t_enter          !< Entering clip parameter in `[0,1]`.
    real(rk), intent(out) :: t_exit           !< Exiting clip parameter in `[0,1]`.
    integer,  intent(out) :: boundary_enter   !< Active boundary at `t_enter` (`1:u=0`, `2:u=1`, `3:v=0`, `4:v=1`).
    integer,  intent(out) :: boundary_exit    !< Active boundary at `t_exit` (`1:u=0`, `2:u=1`, `3:v=0`, `4:v=1`).
    logical,  intent(out) :: intersects       !< True if the segment intersects the finite patch.

    integer :: i, boundary_id
    real(rk) :: p, q, r, duv(2)

    t_enter = 0.0_rk
    t_exit = 1.0_rk
    boundary_enter = 0
    boundary_exit = 0
    intersects = .true.
    duv = uv_end - uv_start

    do i = 1, 4
      select case (i)
        case (1)
          p = -duv(1)
          q = uv_start(1)
          boundary_id = 1
        case (2)
          p = duv(1)
          q = 1.0_rk - uv_start(1)
          boundary_id = 2
        case (3)
          p = -duv(2)
          q = uv_start(2)
          boundary_id = 3
        case default
          p = duv(2)
          q = 1.0_rk - uv_start(2)
          boundary_id = 4
      end select

      if (abs(p) <= eps) then
        if (q < 0.0_rk) then
          intersects = .false.
          return
        end if
        cycle
      end if

      r = q / p
      if (p < 0.0_rk) then
        if (r > t_exit) then
          intersects = .false.
          return
        end if
        if (r > t_enter) then
          t_enter = r
          boundary_enter = boundary_id
        end if
      else
        if (r < t_enter) then
          intersects = .false.
          return
        end if
        if (r < t_exit) then
          t_exit = r
          boundary_exit = boundary_id
        end if
      end if
    end do

    t_enter = max(0.0_rk, min(1.0_rk, t_enter))
    t_exit  = max(0.0_rk, min(1.0_rk, t_exit ))
    if (t_exit + eps < t_enter) intersects = .false.
  end subroutine clip_plane_bounds_segment

  !##################################################################################################
  !>@brief Refine one finite-plane boundary endpoint on the original surface.
  !##################################################################################################
  subroutine refine_surface_plane_boundary_seed_alt(surface, plane, frame, boundary_id, u_curr, v_curr, &
                                                    tol, bounds_tol, gtol, max_iter, converged)
    implicit none
    type(b_spline_surface),     intent(in)    :: surface      !< Original surface in global parameters.
    type(b_spline_plane),       intent(in)    :: plane        !< Finite plane patch.
    type(plane_bounds_frame_t), intent(in)    :: frame        !< Affine plane frame.
    integer,                    intent(in)    :: boundary_id  !< Boundary selector (`1:u=0`, `2:u=1`, `3:v=0`, `4:v=1`).
    real(rk),                   intent(inout) :: u_curr       !< Current surface `u` parameter.
    real(rk),                   intent(inout) :: v_curr       !< Current surface `v` parameter.
    real(rk),                   intent(in)    :: tol          !< Surface-parameter convergence tolerance.
    real(rk),                   intent(in)    :: bounds_tol   !< Finite-plane coordinate tolerance.
    real(rk),                   intent(in)    :: gtol         !< Geometric on-plane tolerance.
    integer,                    intent(in)    :: max_iter     !< Maximum Newton iterations.
    logical,                    intent(out)   :: converged    !< True if the constrained refinement converged.

    integer, parameter :: MAX_BACKTRACK = 4

    logical :: use_u_boundary
    integer :: bt, iter
    real(rk) :: boundary_target, det_jac, step, res_plane, res_bound, trial_norm, prev_norm
    real(rk) :: j11, j12, j21, j22, du_step, dv_step, u_trial, v_trial, plane_u, plane_v
    real(rk) :: p_normal(3), p_ref(3), grad_bound(3), pt(3), du_vec(3), dv_vec(3)

    converged = .false.
    if (.not. frame%valid) return

    p_normal = plane%normal()
    p_ref    = plane%reference_point()
    use_u_boundary = boundary_id <= 2
    boundary_target = merge(0.0_rk, 1.0_rk, mod(boundary_id, 2) == 1)
    grad_bound = merge(frame%grad_u, frame%grad_v, use_u_boundary)

    do iter = 1, max_iter
      pt = surface%evaluate(u_curr, v_curr)
      call project_point_to_plane_bounds_frame(frame, pt, plane_u, plane_v)
      res_plane = dot_product(p_normal, pt - p_ref)
      if (use_u_boundary) then
        res_bound = plane_u - boundary_target
      else
        res_bound = plane_v - boundary_target
      end if

      if (abs(res_plane) <= gtol .and. abs(res_bound) <= bounds_tol) then
        converged = .true.
        return
      end if

      call surface%evaluate_derivs(u_curr, v_curr, du_vec, dv_vec)
      j11 = dot_product(p_normal, du_vec)
      j12 = dot_product(p_normal, dv_vec)
      j21 = dot_product(grad_bound, du_vec)
      j22 = dot_product(grad_bound, dv_vec)
      det_jac = j11 * j22 - j12 * j21
      if (abs(det_jac) <= eps**2) return

      du_step = (-res_plane * j22 + j12 * res_bound) / det_jac
      dv_step = ( j21 * res_plane - j11 * res_bound) / det_jac
      prev_norm = max(abs(res_plane) / max(gtol, eps), abs(res_bound) / max(bounds_tol, eps))
      step = 1.0_rk

      do bt = 0, MAX_BACKTRACK
        u_trial = max(0.0_rk, min(1.0_rk, u_curr + step * du_step))
        v_trial = max(0.0_rk, min(1.0_rk, v_curr + step * dv_step))
        pt = surface%evaluate(u_trial, v_trial)
        call project_point_to_plane_bounds_frame(frame, pt, plane_u, plane_v)
        res_plane = dot_product(p_normal, pt - p_ref)
        if (use_u_boundary) then
          res_bound = plane_u - boundary_target
        else
          res_bound = plane_v - boundary_target
        end if
        trial_norm = max(abs(res_plane) / max(gtol, eps), abs(res_bound) / max(bounds_tol, eps))
        if (trial_norm <= prev_norm .or. bt == MAX_BACKTRACK) then
          u_curr = u_trial
          v_curr = v_trial
          exit
        end if
        step = 0.5_rk * step
      end do

      if (du_step * du_step + dv_step * dv_step <= tol * tol) then
        converged = abs(res_plane) <= gtol .and. abs(res_bound) <= bounds_tol
        return
      end if
    end do
  end subroutine refine_surface_plane_boundary_seed_alt

  !##################################################################################################
  !>@brief Append one point to a polyline component if it is not a duplicate of the current tail.
  !##################################################################################################
  subroutine append_unique_component_point(comp, pt, uv, tol, gtol)
    implicit none
    type(polyline_component_t), intent(inout) :: comp   !< Component under construction.
    real(rk),                   intent(in)    :: pt(3)  !< Point to append.
    real(rk),                   intent(in)    :: uv(2)  !< Surface parameters to append.
    real(rk),                   intent(in)    :: tol    !< Surface-parameter tolerance.
    real(rk),                   intent(in)    :: gtol   !< Geometric tolerance.

    real(rk), allocatable :: pts_new(:,:), uv_new(:,:)

    if (comp%n > 0) then
      if (sqrt(sum((comp%uv(:, comp%n) - uv)**2)) <= 10.0_rk * tol .or. &
          sqrt(sum((comp%pts(:, comp%n) - pt)**2)) <= 10.0_rk * gtol) then
        comp%pts(:, comp%n) = pt
        comp%uv(:,  comp%n) = uv
        return
      end if
    end if

    if (comp%n <= 0) then
      comp%n = 1
      comp%active = .true.
      allocate(comp%pts(3, 1))
      allocate(comp%uv(2, 1))
      comp%pts(:, 1) = pt
      comp%uv(:,  1) = uv
      return
    end if

    allocate(pts_new(3, comp%n + 1))
    allocate(uv_new(2, comp%n + 1))
    pts_new(:, 1:comp%n) = comp%pts
    uv_new(:,  1:comp%n) = comp%uv
    pts_new(:, comp%n + 1) = pt
    uv_new(:,  comp%n + 1) = uv
    comp%pts = pts_new
    comp%uv  = uv_new
    comp%n   = comp%n + 1
  end subroutine append_unique_component_point

  !##################################################################################################
  !>@brief Build one exact finite-plane clipping endpoint from a polyline segment.
  !##################################################################################################
  subroutine build_clipped_component_point(surface, plane, frame, uv_plane_a, uv_plane_b, comp, idx_a, idx_b, &
                                           t_clip, boundary_id, tol, bounds_tol, gtol, max_iter, pt_out, uv_out)
    implicit none
    type(b_spline_surface),     intent(in)  :: surface      !< Original surface in global parameters.
    type(b_spline_plane),       intent(in)  :: plane        !< Finite plane patch.
    type(plane_bounds_frame_t), intent(in)  :: frame        !< Affine plane frame.
    real(rk),                   intent(in)  :: uv_plane_a(2) !< Plane-patch coordinates of the first point.
    real(rk),                   intent(in)  :: uv_plane_b(2) !< Plane-patch coordinates of the second point.
    type(polyline_component_t), intent(in)  :: comp         !< Source component.
    integer,                    intent(in)  :: idx_a        !< First source point index.
    integer,                    intent(in)  :: idx_b        !< Second source point index.
    real(rk),                   intent(in)  :: t_clip       !< Segment interpolation parameter.
    integer,                    intent(in)  :: boundary_id  !< Boundary selector, zero means use linear interpolation only.
    real(rk),                   intent(in)  :: tol          !< Surface-parameter tolerance.
    real(rk),                   intent(in)  :: bounds_tol   !< Finite-plane coordinate tolerance.
    real(rk),                   intent(in)  :: gtol         !< Geometric tolerance.
    integer,                    intent(in)  :: max_iter     !< Maximum Newton iterations.
    real(rk),                   intent(out) :: pt_out(3)    !< Returned clipped point.
    real(rk),                   intent(out) :: uv_out(2)    !< Returned global surface parameters.

    logical  :: converged

    if (t_clip <= 10.0_rk * tol) then
      pt_out = comp%pts(:, idx_a)
      uv_out = comp%uv(:, idx_a)
      return
    end if
    if (1.0_rk - t_clip <= 10.0_rk * tol) then
      pt_out = comp%pts(:, idx_b)
      uv_out = comp%uv(:, idx_b)
      return
    end if

    uv_out = (1.0_rk - t_clip) * comp%uv(:, idx_a) + t_clip * comp%uv(:, idx_b)
    call refine_surface_plane_boundary_seed_alt(surface, plane, frame, boundary_id, uv_out(1), uv_out(2), &
                                                tol, bounds_tol, gtol, max_iter, converged)
    pt_out = surface%evaluate(uv_out(1), uv_out(2))
  end subroutine build_clipped_component_point

  !##################################################################################################
  !>@brief Finalize one clipped component and append it to a component list.
  !##################################################################################################
  subroutine append_clipped_component(list, comp)
    implicit none
    type(polyline_component_t), allocatable, intent(inout) :: list(:)   !< Accumulated clipped components.
    type(polyline_component_t),              intent(inout) :: comp      !< Current component to append and reset.

    if (comp%n <= 0) return
    comp%active = .true.
    call append_component_list(list, comp)
    comp%n = 0
    comp%active = .false.
    if (allocated(comp%pts)) deallocate(comp%pts)
    if (allocated(comp%uv )) deallocate(comp%uv )
  end subroutine append_clipped_component

  !##################################################################################################
  !>@brief Clip one traced component to the finite bounds of the plane patch.
  !##################################################################################################
  subroutine clip_component_to_plane_bounds(surface, plane, frame, comp_in, tol, gtol, max_iter, &
                                            clipped_components, n_clipped)
    implicit none
    type(b_spline_surface),                   intent(in)  :: surface              !< Original surface in global parameters.
    type(b_spline_plane),                     intent(in)  :: plane                !< Finite plane patch.
    type(plane_bounds_frame_t),               intent(in)  :: frame                !< Affine plane frame.
    type(polyline_component_t),               intent(in)  :: comp_in              !< Input component on the infinite plane.
    real(rk),                                 intent(in)  :: tol                  !< Surface-parameter tolerance.
    real(rk),                                 intent(in)  :: gtol                 !< Geometric tolerance.
    integer,                                  intent(in)  :: max_iter             !< Maximum Newton iterations.
    type(polyline_component_t), allocatable,  intent(out) :: clipped_components(:)!< Output clipped components.
    integer,                                  intent(out) :: n_clipped            !< Number of clipped components.

    integer :: i, boundary_enter, boundary_exit
    real(rk) :: bounds_tol, t_enter, t_exit
    real(rk) :: plane_uv(2, max(1, comp_in%n))
    real(rk) :: pt_clip(3), uv_clip(2)
    logical  :: inside_start, inside_end, intersects
    type(polyline_component_t), allocatable :: work_list(:)
    type(polyline_component_t) :: curr

    n_clipped = 0
    if (comp_in%n <= 0) then
      allocate(clipped_components(0))
      return
    end if
    if (.not. frame%valid) then
      allocate(clipped_components(1))
      clipped_components(1) = comp_in
      n_clipped = 1
      return
    end if

    bounds_tol = plane_bounds_param_tol(frame, tol, gtol)
    allocate(work_list(0))
    curr%n = 0
    curr%active = .false.

    do i = 1, comp_in%n
      call project_point_to_plane_bounds_frame(frame, comp_in%pts(:, i), plane_uv(1, i), plane_uv(2, i))
    end do

    if (comp_in%n == 1) then
      if (plane_bounds_contains(plane_uv(1, 1), plane_uv(2, 1), bounds_tol)) then
        allocate(clipped_components(1))
        clipped_components(1) = comp_in
        n_clipped = 1
      else
        allocate(clipped_components(0))
      end if
      return
    end if

    allocate(clipped_components(0))

    do i = 1, comp_in%n - 1
      inside_start = plane_bounds_contains(plane_uv(1, i),   plane_uv(2, i),   bounds_tol)
      inside_end   = plane_bounds_contains(plane_uv(1, i+1), plane_uv(2, i+1), bounds_tol)
      call clip_plane_bounds_segment(plane_uv(:, i), plane_uv(:, i+1), t_enter, t_exit, &
                                     boundary_enter, boundary_exit, intersects)

      if (.not. intersects) then
        call append_clipped_component(work_list, curr)
        cycle
      end if

      if (t_enter > 1.0_rk + eps .or. t_exit < -eps) then
        call append_clipped_component(work_list, curr)
        cycle
      end if

      call build_clipped_component_point(surface, plane, frame, plane_uv(:, i), plane_uv(:, i+1), comp_in, i, i+1, &
                                         t_enter, boundary_enter, tol, bounds_tol, gtol, max_iter, pt_clip, uv_clip)
      call append_unique_component_point(curr, pt_clip, uv_clip, tol, gtol)

      if (t_exit > t_enter + 10.0_rk * tol) then
        call build_clipped_component_point(surface, plane, frame, plane_uv(:, i), plane_uv(:, i+1), comp_in, i, i+1, &
                                           t_exit, boundary_exit, tol, bounds_tol, gtol, max_iter, pt_clip, uv_clip)
        call append_unique_component_point(curr, pt_clip, uv_clip, tol, gtol)
      end if

      if (.not. inside_end .or. t_exit < 1.0_rk - 10.0_rk * tol) then
        call append_clipped_component(work_list, curr)
      end if
    end do

    call append_clipped_component(work_list, curr)
    n_clipped = size(work_list)
    if (n_clipped > 0) then
      if (allocated(clipped_components)) deallocate(clipped_components)
      allocate(clipped_components(n_clipped))
      clipped_components = work_list
    end if
  end subroutine clip_component_to_plane_bounds

  !##################################################################################################
  !>@brief Clip all active components to the finite bounds of the plane patch.
  !##################################################################################################
  subroutine clip_component_list_to_plane_bounds(surface, plane, tol, gtol, max_iter, components)
    implicit none
    type(b_spline_surface),                   intent(in)    :: surface        !< Original surface in global parameters.
    type(b_spline_plane),                     intent(in)    :: plane          !< Finite plane patch.
    real(rk),                                 intent(in)    :: tol            !< Surface-parameter tolerance.
    real(rk),                                 intent(in)    :: gtol           !< Geometric tolerance.
    integer,                                  intent(in)    :: max_iter       !< Maximum Newton iterations.
    type(polyline_component_t), allocatable,  intent(inout) :: components(:)  !< Component list to clip in place.

    integer :: i, j, n_clipped
    type(plane_bounds_frame_t) :: frame
    type(polyline_component_t), allocatable :: clipped(:), tmp(:)

    call build_plane_bounds_frame(plane, frame)
    if (.not. frame%valid) return

    allocate(tmp(0))
    do i = 1, size(components)
      if (.not. components(i)%active) cycle
      call clip_component_to_plane_bounds(surface, plane, frame, components(i), tol, gtol, max_iter, clipped, n_clipped)
      do j = 1, n_clipped
        call append_component_list(tmp, clipped(j))
      end do
    end do

    call move_alloc(tmp, components)
  end subroutine clip_component_list_to_plane_bounds

  !##################################################################################################
  !>@brief Append one polyline component to a dynamically growing component list.
  !!
  !! A new array is allocated with one extra slot and ownership is transferred via `move_alloc`.
  !##################################################################################################
  subroutine append_component_list(list, comp)
    implicit none
    type(polyline_component_t), allocatable, intent(inout) :: list(:)   !< Growing list of components.
    type(polyline_component_t),              intent(in)    :: comp      !< Component to append.

    type(polyline_component_t), allocatable :: tmp(:)
    integer :: nold

    nold = size(list)
    allocate(tmp(nold + 1))
    if (nold > 0) tmp(1:nold) = list
    tmp(nold+1) = comp
    call move_alloc(tmp, list)
  end subroutine append_component_list

  !##################################################################################################
  !>@brief Reverse the order of points and parameters in one polyline component.
  !!
  !! This is used during endpoint-based merging so two components can be concatenated with matching
  !! orientation.
  !##################################################################################################
  subroutine reverse_component(comp)
    implicit none
    type(polyline_component_t), intent(inout) :: comp   !< Component to reverse in place.
    integer :: i
    real(rk), allocatable :: pts_tmp(:,:), uv_tmp(:,:)

    if (comp%n <= 1) return
    allocate(pts_tmp(3, comp%n))
    allocate(uv_tmp(2, comp%n))
    do i = 1, comp%n
      pts_tmp(:, i) = comp%pts(:, comp%n - i + 1)
      uv_tmp(:, i)  = comp%uv(:,  comp%n - i + 1)
    end do
    comp%pts = pts_tmp
    comp%uv  = uv_tmp
  end subroutine reverse_component

  !##################################################################################################
  !>@brief Concatenate two polyline components that already share one common endpoint.
  !!
  !! The duplicate join node is removed so the merged component contains a single continuous point
  !! sequence. The second component is marked inactive afterwards.
  !##################################################################################################
  subroutine concatenate_components(comp_a, comp_b)
    implicit none
    type(polyline_component_t), intent(inout) :: comp_a   !< First component, overwritten by the merged result.
    type(polyline_component_t), intent(inout) :: comp_b   !< Second component, deactivated after merging.

    real(rk), allocatable :: pts_new(:,:), uv_new(:,:)
    integer :: n_new

    if (comp_b%n <= 0) return
    if (comp_a%n <= 0) then
      comp_a = comp_b
      comp_b%active = .false.
      comp_b%n = 0
      return
    end if

    n_new = comp_a%n + comp_b%n - 1
    allocate(pts_new(3, n_new))
    allocate(uv_new(2, n_new))
    pts_new(:, 1:comp_a%n) = comp_a%pts
    uv_new(:,  1:comp_a%n) = comp_a%uv
    pts_new(:, comp_a%n+1:n_new) = comp_b%pts(:, 2:comp_b%n)
    uv_new(:,  comp_a%n+1:n_new) = comp_b%uv(:, 2:comp_b%n)

    comp_a%pts = pts_new
    comp_a%uv  = uv_new
    comp_a%n   = n_new
    comp_b%active = .false.
    comp_b%n = 0
  end subroutine concatenate_components

  !##################################################################################################
  !>@brief Merge globally accumulated patch components by endpoint proximity.
  !!
  !! The routine repeatedly scans the active component list and joins components whose start/end nodes
  !! match in parameter space or Cartesian space within the supplied tolerances.
  !##################################################################################################
  subroutine merge_component_list(components, uv_tol, xyz_tol)
    implicit none
    type(polyline_component_t), allocatable, intent(inout) :: components(:)   !< Component list to merge in place.
    real(rk),                                intent(in)    :: uv_tol          !< Endpoint tolerance in parameter space.
    real(rk),                                intent(in)    :: xyz_tol         !< Endpoint tolerance in Cartesian space.

    logical :: merged, matched
    integer :: i, j

    if (size(components) <= 1) return

    do
      merged = .false.
      do i = 1, size(components)
        if (.not. components(i)%active) cycle
        do j = i + 1, size(components)
          if (.not. components(j)%active) cycle
          call try_merge_components(components(i), components(j), uv_tol, xyz_tol, matched)
          if (matched) then
            merged = .true.
            exit
          end if
        end do
        if (merged) exit
      end do
      if (.not. merged) exit
    end do
  end subroutine merge_component_list

  !##################################################################################################
  !>@brief Attempt one endpoint-based merge between two components.
  !!
  !! All four endpoint combinations are checked. Reversal is applied when required so the final merge
  !! always reduces to a tail-to-head concatenation.
  !##################################################################################################
  subroutine try_merge_components(comp_a, comp_b, uv_tol, xyz_tol, matched)
    implicit none
    type(polyline_component_t), intent(inout) :: comp_a    !< First candidate component for merging.
    type(polyline_component_t), intent(inout) :: comp_b    !< Second candidate component for merging.
    real(rk),                   intent(in)    :: uv_tol    !< Endpoint tolerance in parameter space.
    real(rk),                   intent(in)    :: xyz_tol   !< Endpoint tolerance in Cartesian space.
    logical,                    intent(out)   :: matched   !< True if a merge was performed.

    matched = .false.
    if (comp_a%n <= 0 .or. comp_b%n <= 0) return

    if (endpoint_match(comp_a%uv(:, comp_a%n), comp_a%pts(:, comp_a%n), &
                       comp_b%uv(:, 1),        comp_b%pts(:, 1), uv_tol, xyz_tol)) then
      call concatenate_components(comp_a, comp_b)
      matched = .true.
      return
    end if

    if (endpoint_match(comp_a%uv(:, comp_a%n), comp_a%pts(:, comp_a%n), &
                       comp_b%uv(:, comp_b%n), comp_b%pts(:, comp_b%n), uv_tol, xyz_tol)) then
      call reverse_component(comp_b)
      call concatenate_components(comp_a, comp_b)
      matched = .true.
      return
    end if

    if (endpoint_match(comp_a%uv(:, 1), comp_a%pts(:, 1), &
                       comp_b%uv(:, 1), comp_b%pts(:, 1), uv_tol, xyz_tol)) then
      call reverse_component(comp_a)
      call concatenate_components(comp_a, comp_b)
      matched = .true.
      return
    end if

    if (endpoint_match(comp_a%uv(:, 1),        comp_a%pts(:, 1), &
                       comp_b%uv(:, comp_b%n), comp_b%pts(:, comp_b%n), uv_tol, xyz_tol)) then
      call reverse_component(comp_a)
      call reverse_component(comp_b)
      call concatenate_components(comp_a, comp_b)
      matched = .true.
    end if
  end subroutine try_merge_components

  !##################################################################################################
  !>@brief Test whether two component endpoints should be treated as identical.
  !!
  !! A match is accepted if either the parameter-space distance or the Cartesian distance is within
  !! the supplied tolerances.
  !##################################################################################################
  logical function endpoint_match(uv_a, pt_a, uv_b, pt_b, uv_tol, xyz_tol)
    implicit none
    real(rk), intent(in) :: uv_a(2)    !< First endpoint in parameter space.
    real(rk), intent(in) :: pt_a(3)    !< First endpoint in Cartesian space.
    real(rk), intent(in) :: uv_b(2)    !< Second endpoint in parameter space.
    real(rk), intent(in) :: pt_b(3)    !< Second endpoint in Cartesian space.
    real(rk), intent(in) :: uv_tol     !< Parameter-space matching tolerance.
    real(rk), intent(in) :: xyz_tol    !< Cartesian matching tolerance.
    real(rk) :: duv, dxyz

    duv  = sqrt(sum((uv_a - uv_b)**2))
    dxyz = sqrt(sum((pt_a - pt_b)**2))
    endpoint_match = (duv <= uv_tol) .or. (dxyz <= xyz_tol)
  end function endpoint_match

  !##################################################################################################
  !>@brief Trace all local surface-plane components on one normalized surface patch.
  !!
  !! The patch is processed with an adaptive marching-cell scan, exact boundary-edge recovery, and
  !! connectivity ordering. The returned components still live in the local patch parameter domain.
  !##################################################################################################
  subroutine intersect_surface_plane_patch_components(surface, plane, tol, gtol, max_iter, base_num_subdiv, &
                                                      is_global_u_min, is_global_u_max, is_global_v_min, &
                                                      is_global_v_max, components, n_components)
    implicit none
    type(b_spline_surface),             intent(in)  :: surface            !< Input normalized patch surface.
    type(b_spline_plane),               intent(in)  :: plane              !< Cutting plane.
    real(rk),                           intent(in)  :: tol                !< Newton / parameter convergence tolerance.
    real(rk),                           intent(in)  :: gtol               !< Geometric on-plane tolerance.
    integer,                            intent(in)  :: max_iter           !< Maximum Newton iterations per seed.
    integer,                            intent(in)  :: base_num_subdiv    !< Base sampling resolution used for adaptive grid sizing.
    logical,                            intent(in)  :: is_global_u_min    !< True if local `u=0` is the global surface boundary.
    logical,                            intent(in)  :: is_global_u_max    !< True if local `u=1` is the global surface boundary.
    logical,                            intent(in)  :: is_global_v_min    !< True if local `v=0` is the global surface boundary.
    logical,                            intent(in)  :: is_global_v_max    !< True if local `v=1` is the global surface boundary.
    type(polyline_component_t), allocatable, intent(out) :: components(:) !< Returned local ordered components.
    integer,                            intent(out) :: n_components       !< Number of local components found.

    integer, parameter :: MAX_RESULTS  = 4096
    integer, parameter :: MAX_SEGMENTS = 8192

    real(rk) :: p_normal(3), p_ref(3), dup_tol_u, dup_tol_v
    integer  :: nu, nv, edge_sub_u, edge_sub_v
    integer  :: num_found, num_segments, num_orders
    integer  :: i, j, k, edge, ib, bnd_n, bnd_status, alloc_stat
    integer  :: new_node, num_local, num_ordered, num_fit
    integer, allocatable :: comp_offsets(:), comp_counts(:), order_idx(:)
    real(rk), allocatable :: u_grid(:), v_grid(:), f_grid(:,:)
    real(rk) :: u_left, u_right, v_bottom, v_top, u_mid, v_mid
    real(rk) :: f00, f10, f01, f11, f0m, f1m, fm0, fm1, fc
    real(rk) :: f_du_mid, f_dv_mid, grad_span, max_corner_abs
    real(rk) :: u_seed, v_seed
    real(rk) :: pt(3), du_vec(3), dv_vec(3)
    real(rk) :: u_buf(MAX_RESULTS), v_buf(MAX_RESULTS), pt_buf(3, MAX_RESULTS)
    integer  :: seg_start(MAX_SEGMENTS), seg_end(MAX_SEGMENTS)
    logical  :: is_same_sign, is_suspicious, is_dup
    logical  :: on_global_u_left, on_global_u_right, on_global_v_bottom, on_global_v_top
    real(rk), allocatable :: bnd_pts(:,:), bnd_par(:), bnd_uv(:,:)
    type(b_spline_curve) :: edge_curve

    n_components = 0
    allocate(components(0))

    p_normal = plane%normal()
    p_ref    = plane%reference_point()
    num_found = 0
    num_segments = 0

    call estimate_surface_plane_subdivisions_alt(surface, base_num_subdiv, gtol, nu, nv, edge_sub_u, edge_sub_v)
    dup_tol_u = 2.0_rk / real(max(1, nu), rk)
    dup_tol_v = 2.0_rk / real(max(1, nv), rk)

    call build_surface_plane_parameter_grid_alt(surface, 'u', nu, u_grid)
    call build_surface_plane_parameter_grid_alt(surface, 'v', nv, v_grid)
    allocate(f_grid(0:nu, 0:nv), stat=alloc_stat)

    do j = 0, nv
      do i = 0, nu
        pt = surface%evaluate(u_grid(i), v_grid(j))
        f_grid(i,j) = dot_product(p_normal, pt - p_ref)
      end do
    end do

    do j = 0, nv - 1
      do i = 0, nu - 1
        f00 = f_grid(i,   j  )
        f10 = f_grid(i+1, j  )
        f01 = f_grid(i,   j+1)
        f11 = f_grid(i+1, j+1)

        u_left   = u_grid(i)
        u_right  = u_grid(i+1)
        v_bottom = v_grid(j)
        v_top    = v_grid(j+1)
        u_mid    = 0.5_rk * (u_left + u_right)
        v_mid    = 0.5_rk * (v_bottom + v_top)
        on_global_u_left   = is_global_u_min .and. i == 0
        on_global_u_right  = is_global_u_max .and. i == nu - 1
        on_global_v_bottom = is_global_v_min .and. j == 0
        on_global_v_top    = is_global_v_max .and. j == nv - 1

        is_same_sign = (f00 > 0.0_rk .and. f10 > 0.0_rk .and. f01 > 0.0_rk .and. f11 > 0.0_rk) .or. &
                       (f00 < 0.0_rk .and. f10 < 0.0_rk .and. f01 < 0.0_rk .and. f11 < 0.0_rk)

        if (is_same_sign) then
          pt = surface%evaluate(u_mid, v_mid)
          fc = dot_product(p_normal, pt - p_ref)
          call surface%evaluate_derivs(u_mid, v_mid, du_vec, dv_vec)
          f_du_mid = dot_product(p_normal, du_vec)
          f_dv_mid = dot_product(p_normal, dv_vec)
          max_corner_abs = max(abs(f00), abs(f10), abs(f01), abs(f11))
          grad_span = abs(f_du_mid) * (u_right - u_left) + abs(f_dv_mid) * (v_top - v_bottom)
          is_suspicious = abs(fc) < max(5.0_rk * gtol, 0.25_rk * max_corner_abs)
          if (.not. is_suspicious) then
            is_suspicious = grad_span < max(10.0_rk * gtol, 0.25_rk * max_corner_abs) .and. &
                            abs(fc) < max(max_corner_abs, 10.0_rk * gtol)
          end if

          if (is_suspicious) then
            fm0 = dot_product(p_normal, surface%evaluate(u_mid,  v_bottom) - p_ref)
            fm1 = dot_product(p_normal, surface%evaluate(u_mid,  v_top   ) - p_ref)
            f0m = dot_product(p_normal, surface%evaluate(u_left, v_mid   ) - p_ref)
            f1m = dot_product(p_normal, surface%evaluate(u_right, v_mid  ) - p_ref)

            call process_surface_plane_cell_alt(surface, p_normal, p_ref, u_left, u_mid, v_bottom, v_mid, &
                                                on_global_u_left, .false., on_global_v_bottom, .false., &
                                                f00, fm0, f0m, fc, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                                u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                                MAX_SEGMENTS, num_segments)
            call process_surface_plane_cell_alt(surface, p_normal, p_ref, u_mid, u_right, v_bottom, v_mid, &
                                                .false., on_global_u_right, on_global_v_bottom, .false., &
                                                fm0, f10, fc, f1m, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                                u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                                MAX_SEGMENTS, num_segments)
            call process_surface_plane_cell_alt(surface, p_normal, p_ref, u_left, u_mid, v_mid, v_top, &
                                                on_global_u_left, .false., .false., on_global_v_top, &
                                                f0m, fc, f01, fm1, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                                u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                                MAX_SEGMENTS, num_segments)
            call process_surface_plane_cell_alt(surface, p_normal, p_ref, u_mid, u_right, v_mid, v_top, &
                                                .false., on_global_u_right, .false., on_global_v_top, &
                                                fc, f1m, fm1, f11, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                                u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                                MAX_SEGMENTS, num_segments)
          end if
        else
          call process_surface_plane_cell_alt(surface, p_normal, p_ref, u_left, u_right, v_bottom, v_top, &
                                              on_global_u_left, on_global_u_right, on_global_v_bottom, on_global_v_top, &
                                              f00, f10, f01, f11, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                              u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                              MAX_SEGMENTS, num_segments)
        end if
      end do
    end do

    do edge = 1, 4
      select case (edge)
        case (1)
          edge_curve = surface%extract_curve(0.0_rk, 'v')
        case (2)
          edge_curve = surface%extract_curve(1.0_rk, 'v')
        case (3)
          edge_curve = surface%extract_curve(0.0_rk, 'u')
        case default
          edge_curve = surface%extract_curve(1.0_rk, 'u')
      end select

      call intersect_curve_plane(edge_curve, plane, bnd_pts, bnd_par, bnd_uv, bnd_n, bnd_status, &
                                 tolerance=tol, max_iterations=max_iter, &
                                 num_subdivisions=merge(edge_sub_u, edge_sub_v, edge <= 2), geom_tol=gtol)

      if (bnd_status == 0 .and. bnd_n > 0) then
        do ib = 1, bnd_n
          select case (edge)
            case (1)
              u_seed = bnd_par(ib)
              v_seed = 0.0_rk
            case (2)
              u_seed = bnd_par(ib)
              v_seed = 1.0_rk
            case (3)
              u_seed = 0.0_rk
              v_seed = bnd_par(ib)
            case default
              u_seed = 1.0_rk
              v_seed = bnd_par(ib)
          end select

          u_seed = max(0.0_rk, min(1.0_rk, u_seed))
          v_seed = max(0.0_rk, min(1.0_rk, v_seed))
          pt = surface%evaluate(u_seed, v_seed)
          is_dup = .false.
          do k = 1, num_found
            if (sqrt((u_seed - u_buf(k))**2 / dup_tol_u**2 + &
                     (v_seed - v_buf(k))**2 / dup_tol_v**2) < 1.0_rk) then
              u_buf(k) = u_seed
              v_buf(k) = v_seed
              pt_buf(:,k) = pt
              is_dup = .true.
              exit
            end if
          end do
          if (is_dup) cycle
          if (num_found >= MAX_RESULTS) exit

          num_found = num_found + 1
          u_buf(num_found) = u_seed
          v_buf(num_found) = v_seed
          pt_buf(:,num_found) = pt
          new_node = num_found
          call connect_surface_plane_boundary_node_alt(new_node, num_found, u_buf, v_buf, dup_tol_u, dup_tol_v, &
                                                       seg_start, seg_end, MAX_SEGMENTS, num_segments)
        end do
      end if

      if (allocated(bnd_pts)) deallocate(bnd_pts)
      if (allocated(bnd_par)) deallocate(bnd_par)
      if (allocated(bnd_uv))  deallocate(bnd_uv)
    end do

    if (num_found < 2 .or. num_segments <= 0) then
      n_components = 0
      if (allocated(f_grid)) deallocate(f_grid)
      if (allocated(u_grid)) deallocate(u_grid)
      if (allocated(v_grid)) deallocate(v_grid)
      return
    end if

    call extract_surface_plane_component_orders(num_found, num_segments, seg_start(1:num_segments), &
                                                seg_end(1:num_segments), comp_offsets, comp_counts, &
                                                order_idx, num_orders)

    if (num_orders <= 0) then
      n_components = 0
      if (allocated(f_grid)) deallocate(f_grid)
      if (allocated(u_grid)) deallocate(u_grid)
      if (allocated(v_grid)) deallocate(v_grid)
      return
    end if

    if (allocated(components)) deallocate(components)
    allocate(components(num_orders))
    n_components = num_orders

    do i = 1, num_orders
      num_local = comp_counts(i)
      components(i)%n = num_local
      components(i)%active = .true.
      allocate(components(i)%pts(3, num_local))
      allocate(components(i)%uv(2, num_local))
      do j = 1, num_local
        k = order_idx(comp_offsets(i) + j - 1)
        components(i)%pts(:, j) = pt_buf(:, k)
        components(i)%uv(1, j)  = u_buf(k)
        components(i)%uv(2, j)  = v_buf(k)
      end do
    end do

    if (allocated(f_grid))       deallocate(f_grid)
    if (allocated(u_grid))       deallocate(u_grid)
    if (allocated(v_grid))       deallocate(v_grid)
    if (allocated(comp_offsets)) deallocate(comp_offsets)
    if (allocated(comp_counts))  deallocate(comp_counts)
    if (allocated(order_idx))    deallocate(order_idx)

  end subroutine intersect_surface_plane_patch_components

  !##################################################################################################
  !>@brief Estimate adaptive sampling counts for one patch from span and curvature probes.
  !!
  !! This mirrors the FLIES surface-plane sampler: directional physical span sets the base counts,
  !! and a curvature-derived step estimate increases them where required.
  !##################################################################################################
  subroutine estimate_surface_plane_subdivisions_alt(surface, base_num_subdiv, geom_tol, &
                                                     num_sub_u, num_sub_v, edge_sub_u, edge_sub_v)
    implicit none
    type(b_spline_surface), intent(in)  :: surface            !< Input patch surface.
    integer,                intent(in)  :: base_num_subdiv    !< User-provided base subdivision count.
    real(rk),               intent(in)  :: geom_tol           !< Geometric tolerance used for refinement scaling.
    integer,                intent(out) :: num_sub_u          !< Estimated subdivision count in `u`.
    integer,                intent(out) :: num_sub_v          !< Estimated subdivision count in `v`.
    integer,                intent(out) :: edge_sub_u         !< Recommended boundary-edge sampling count for `u`-varying edges.
    integer,                intent(out) :: edge_sub_v         !< Recommended boundary-edge sampling count for `v`-varying edges.

    integer, parameter :: NUM_PROBE = 7
    integer, parameter :: MIN_SUBDIV = 8
    integer, parameter :: MAX_SURF_SUBDIV = 1024
    integer, parameter :: MAX_EDGE_SUBDIV = 4096

    integer  :: i, j, n_curv_u, n_curv_v
    real(rk) :: u, v, span_u, span_v, span_ref, base_step, shape_tol
    real(rk) :: step_curv_u, step_curv_v, max_kappa_u, max_kappa_v, line_length
    real(rk) :: pt_grid(3, NUM_PROBE, NUM_PROBE)
    real(rk) :: du_vec(3), dv_vec(3), duu_vec(3), duv_vec(3), dvv_vec(3)
    real(rk) :: speed_u, speed_v

    do j = 1, NUM_PROBE
      v = real(j - 1, rk) / real(NUM_PROBE - 1, rk)
      do i = 1, NUM_PROBE
        u = real(i - 1, rk) / real(NUM_PROBE - 1, rk)
        pt_grid(:, i, j) = surface%evaluate(u, v)
      end do
    end do

    span_u = 0.0_rk
    do j = 1, NUM_PROBE
      line_length = 0.0_rk
      do i = 1, NUM_PROBE - 1
        line_length = line_length + sqrt(sum((pt_grid(:, i+1, j) - pt_grid(:, i, j))**2))
      end do
      span_u = max(span_u, line_length)
    end do

    span_v = 0.0_rk
    do i = 1, NUM_PROBE
      line_length = 0.0_rk
      do j = 1, NUM_PROBE - 1
        line_length = line_length + sqrt(sum((pt_grid(:, i, j+1) - pt_grid(:, i, j))**2))
      end do
      span_v = max(span_v, line_length)
    end do

    span_ref = max(0.5_rk * (span_u + span_v), 100.0_rk * geom_tol, eps)
    num_sub_u = max(MIN_SUBDIV, ceiling(real(max(base_num_subdiv, MIN_SUBDIV), rk) * span_u / span_ref))
    num_sub_v = max(MIN_SUBDIV, ceiling(real(max(base_num_subdiv, MIN_SUBDIV), rk) * span_v / span_ref))

    max_kappa_u = 0.0_rk
    max_kappa_v = 0.0_rk
    do j = 1, NUM_PROBE
      v = real(j - 1, rk) / real(NUM_PROBE - 1, rk)
      do i = 1, NUM_PROBE
        u = real(i - 1, rk) / real(NUM_PROBE - 1, rk)
        call surface%evaluate_derivs(u, v, du_vec, dv_vec)
        call surface%evaluate_second_derivs(u, v, duu_vec, duv_vec, dvv_vec)
        speed_u = sqrt(sum(du_vec**2))
        speed_v = sqrt(sum(dv_vec**2))
        if (speed_u > eps) max_kappa_u = max(max_kappa_u, cross_norm(du_vec, duu_vec) / speed_u**3)
        if (speed_v > eps) max_kappa_v = max(max_kappa_v, cross_norm(dv_vec, dvv_vec) / speed_v**3)
      end do
    end do

    base_step = span_ref / real(max(base_num_subdiv, MIN_SUBDIV), rk)
    shape_tol = max(0.25_rk * base_step, 50.0_rk * geom_tol)

    if (max_kappa_u > eps .and. span_u > eps) then
      step_curv_u = sqrt(8.0_rk * shape_tol / max_kappa_u)
      if (step_curv_u > eps) then
        n_curv_u = ceiling(span_u / step_curv_u)
        num_sub_u = max(num_sub_u, n_curv_u)
      end if
    end if

    if (max_kappa_v > eps .and. span_v > eps) then
      step_curv_v = sqrt(8.0_rk * shape_tol / max_kappa_v)
      if (step_curv_v > eps) then
        n_curv_v = ceiling(span_v / step_curv_v)
        num_sub_v = max(num_sub_v, n_curv_v)
      end if
    end if

    num_sub_u = min(MAX_SURF_SUBDIV, num_sub_u)
    num_sub_v = min(MAX_SURF_SUBDIV, num_sub_v)
    edge_sub_u = min(MAX_EDGE_SUBDIV, max(100, 2 * num_sub_u))
    edge_sub_v = min(MAX_EDGE_SUBDIV, max(100, 2 * num_sub_v))
  end subroutine estimate_surface_plane_subdivisions_alt

  !##################################################################################################
  !>@brief Build a nonuniform parameter grid adapted to local speed and curvature.
  !!
  !! A one-dimensional weight profile is sampled in the selected direction and integrated to place
  !! the final grid points approximately at equal cumulative weight.
  !##################################################################################################
  subroutine build_surface_plane_parameter_grid_alt(surface, direction, num_subdiv, param_grid)
    implicit none
    type(b_spline_surface), intent(in)  :: surface       !< Input patch surface.
    character(len=*),       intent(in)  :: direction     !< Selected parameter direction: `u` or `v`.
    integer,                intent(in)  :: num_subdiv    !< Number of intervals to construct.
    real(rk), allocatable,  intent(out) :: param_grid(:) !< Returned nonuniform parameter grid.

    integer, parameter :: NUM_PROFILE = 33
    integer, parameter :: NUM_CROSS = 9

    character :: dir
    integer   :: i, j, k
    real(rk)  :: p, q, alpha, total_weight, target_weight, t
    real(rk)  :: deriv_1(3), deriv_2(3), deriv_11(3), deriv_12(3), deriv_22(3)
    real(rk)  :: speed_dir, curv_dir, span_est
    real(rk)  :: speed_prof(NUM_PROFILE), curv_prof(NUM_PROFILE), weight_prof(NUM_PROFILE)
    real(rk)  :: cum_weight(NUM_PROFILE), q_samples(NUM_CROSS)

    dir = direction(1:1)
    allocate(param_grid(0:num_subdiv))

    do j = 1, NUM_CROSS
      q_samples(j) = real(j - 1, rk) / real(NUM_CROSS - 1, rk)
    end do

    do i = 1, NUM_PROFILE
      p = real(i - 1, rk) / real(NUM_PROFILE - 1, rk)
      speed_prof(i) = 0.0_rk
      curv_prof(i)  = 0.0_rk
      do j = 1, NUM_CROSS
        q = q_samples(j)
        select case (dir)
          case ('u', 'U')
            call surface%evaluate_derivs(p, q, deriv_1, deriv_2)
            call surface%evaluate_second_derivs(p, q, deriv_11, deriv_12, deriv_22)
            speed_dir = sqrt(sum(deriv_1**2))
            if (speed_dir > eps) then
              curv_dir = cross_norm(deriv_1, deriv_11) / speed_dir**3
            else
              curv_dir = 0.0_rk
            end if
          case default
            call surface%evaluate_derivs(q, p, deriv_1, deriv_2)
            call surface%evaluate_second_derivs(q, p, deriv_11, deriv_12, deriv_22)
            speed_dir = sqrt(sum(deriv_2**2))
            if (speed_dir > eps) then
              curv_dir = cross_norm(deriv_2, deriv_22) / speed_dir**3
            else
              curv_dir = 0.0_rk
            end if
        end select
        speed_prof(i) = max(speed_prof(i), speed_dir)
        curv_prof(i)  = max(curv_prof(i), curv_dir)
      end do
    end do

    span_est = 0.0_rk
    do i = 1, NUM_PROFILE - 1
      span_est = span_est + 0.5_rk * (speed_prof(i) + speed_prof(i+1)) / real(NUM_PROFILE - 1, rk)
    end do
    span_est = max(span_est, eps)

    do i = 1, NUM_PROFILE
      weight_prof(i) = max(speed_prof(i), eps) * (1.0_rk + sqrt(max(0.0_rk, curv_prof(i) * span_est)))
    end do

    cum_weight(1) = 0.0_rk
    do i = 2, NUM_PROFILE
      cum_weight(i) = cum_weight(i-1) + 0.5_rk * (weight_prof(i-1) + weight_prof(i)) / real(NUM_PROFILE - 1, rk)
    end do
    total_weight = cum_weight(NUM_PROFILE)

    param_grid(0) = 0.0_rk
    param_grid(num_subdiv) = 1.0_rk
    if (total_weight <= eps) then
      do k = 1, num_subdiv - 1
        param_grid(k) = real(k, rk) / real(num_subdiv, rk)
      end do
      return
    end if

    do k = 1, num_subdiv - 1
      target_weight = total_weight * real(k, rk) / real(num_subdiv, rk)
      do i = 1, NUM_PROFILE - 1
        if (cum_weight(i+1) >= target_weight) exit
      end do
      if (cum_weight(i+1) - cum_weight(i) > eps) then
        alpha = (target_weight - cum_weight(i)) / (cum_weight(i+1) - cum_weight(i))
      else
        alpha = 0.0_rk
      end if
      t = (real(i - 1, rk) + alpha) / real(NUM_PROFILE - 1, rk)
      param_grid(k) = max(param_grid(k-1) + eps, min(1.0_rk - eps, t))
    end do
  end subroutine build_surface_plane_parameter_grid_alt

  !##################################################################################################
  !>@brief Refine one surface-plane seed with a minimum-norm Newton step in `(u,v)`.
  !!
  !! For the scalar residual `f(u,v)=n·(S(u,v)-p0)`, the update uses the pseudo-inverse step based on
  !! `f_u` and `f_v`, together with short backtracking to ensure residual reduction.
  !##################################################################################################
  subroutine refine_surface_plane_seed_alt(surface, p_normal, p_ref, u_curr, v_curr, tol, gtol, max_iter, converged)
    implicit none
    type(b_spline_surface), intent(in)    :: surface        !< Input patch surface.
    real(rk),               intent(in)    :: p_normal(3)    !< Plane normal vector.
    real(rk),               intent(in)    :: p_ref(3)       !< Reference point on the plane.
    real(rk),               intent(inout) :: u_curr         !< Input/output current `u` parameter.
    real(rk),               intent(inout) :: v_curr         !< Input/output current `v` parameter.
    real(rk),               intent(in)    :: tol            !< Parameter convergence tolerance.
    real(rk),               intent(in)    :: gtol           !< Geometric on-plane tolerance.
    integer,                intent(in)    :: max_iter       !< Maximum Newton iterations.
    logical,                intent(out)   :: converged      !< True if refinement converged.

    integer, parameter :: MAX_BACKTRACK = 3

    integer  :: iter, bt
    real(rk) :: f, f_du, f_dv, denom, delta_u, delta_v, f_prev, step, u_trial, v_trial
    real(rk) :: pt(3), du_vec(3), dv_vec(3)

    converged = .false.
    pt = surface%evaluate(u_curr, v_curr)
    f  = dot_product(p_normal, pt - p_ref)

    do iter = 1, max_iter
      if (abs(f) < gtol) then
        converged = .true.
        return
      end if

      call surface%evaluate_derivs(u_curr, v_curr, du_vec, dv_vec)
      f_du  = dot_product(p_normal, du_vec)
      f_dv  = dot_product(p_normal, dv_vec)
      denom = f_du**2 + f_dv**2
      if (denom < eps**2) return

      delta_u = -f * f_du / denom
      delta_v = -f * f_dv / denom
      f_prev = abs(f)
      step = 1.0_rk

      do bt = 0, MAX_BACKTRACK
        u_trial = max(0.0_rk, min(1.0_rk, u_curr + step * delta_u))
        v_trial = max(0.0_rk, min(1.0_rk, v_curr + step * delta_v))
        pt = surface%evaluate(u_trial, v_trial)
        f = dot_product(p_normal, pt - p_ref)
        if (abs(f) <= f_prev .or. bt == MAX_BACKTRACK) then
          u_curr = u_trial
          v_curr = v_trial
          exit
        end if
        step = 0.5_rk * step
      end do

      if (delta_u*delta_u + delta_v*delta_v < tol*tol) then
        converged = (abs(f) < gtol)
        return
      end if
    end do
  end subroutine refine_surface_plane_seed_alt

  !##################################################################################################
  !>@brief Insert or reuse one marching node for the local patch graph.
  !!
  !! The input seed is first refined onto the true intersection. Then nearby previously stored nodes
  !! are reused if the scaled parameter-space distance is small enough.
  !##################################################################################################
  subroutine append_surface_plane_node_alt(surface, p_normal, p_ref, u_seed, v_seed, tol, gtol, max_iter, &
                                           dup_tol_u, dup_tol_v, u_buf, v_buf, pt_buf, max_results, num_found, node_idx)
    implicit none
    type(b_spline_surface), intent(in)    :: surface                  !< Input patch surface.
    real(rk),               intent(in)    :: p_normal(3)              !< Plane normal vector.
    real(rk),               intent(in)    :: p_ref(3)                 !< Reference point on the plane.
    real(rk),               intent(in)    :: u_seed                   !< Initial seed parameter in `u`.
    real(rk),               intent(in)    :: v_seed                   !< Initial seed parameter in `v`.
    real(rk),               intent(in)    :: tol                      !< Parameter convergence tolerance.
    real(rk),               intent(in)    :: gtol                     !< Geometric on-plane tolerance.
    real(rk),               intent(in)    :: dup_tol_u                !< Duplicate-detection scale in `u`.
    real(rk),               intent(in)    :: dup_tol_v                !< Duplicate-detection scale in `v`.
    integer,                intent(in)    :: max_iter                 !< Maximum Newton iterations.
    integer,                intent(in)    :: max_results              !< Capacity of the node buffers.
    integer,                intent(inout) :: num_found                !< Current number of stored nodes.
    real(rk),               intent(inout) :: u_buf(max_results)       !< Stored node `u` coordinates.
    real(rk),               intent(inout) :: v_buf(max_results)       !< Stored node `v` coordinates.
    real(rk),               intent(inout) :: pt_buf(3, max_results)   !< Stored node Cartesian points.
    integer,                intent(out)   :: node_idx                 !< Index of the inserted or reused node.

    logical  :: converged
    integer  :: k
    real(rk) :: u_new, v_new, scaled_dist

    u_new = max(0.0_rk, min(1.0_rk, u_seed))
    v_new = max(0.0_rk, min(1.0_rk, v_seed))
    call refine_surface_plane_seed_alt(surface, p_normal, p_ref, u_new, v_new, tol, gtol, max_iter, converged)
    if (.not. converged) then
      node_idx = 0
      return
    end if

    do k = 1, num_found
      scaled_dist = sqrt((u_new - u_buf(k))**2 / dup_tol_u**2 + (v_new - v_buf(k))**2 / dup_tol_v**2)
      if (scaled_dist < 0.5_rk) then
        node_idx = k
        return
      end if
    end do

    if (num_found >= max_results) then
      node_idx = 0
      return
    end if

    num_found = num_found + 1
    u_buf(num_found) = u_new
    v_buf(num_found) = v_new
    pt_buf(:, num_found) = surface%evaluate(u_new, v_new)
    node_idx = num_found
  end subroutine append_surface_plane_node_alt

  !##################################################################################################
  !>@brief Perform one local marching-squares step on a surface-plane cell.
  !!
  !! Zero or sign-changing edges generate linear seeds. After local duplicate collapse, the refined
  !! nodes are connected either as one segment (`n_edge=2`) or, in the ambiguous saddle case, as two
  !! segments selected by the center-sign decider.
  !##################################################################################################
  subroutine process_surface_plane_cell_alt(surface, p_normal, p_ref, u_left, u_right, v_bottom, v_top, &
                                            on_global_u_left, on_global_u_right, on_global_v_bottom, on_global_v_top, &
                                            f00, f10, f01, f11, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                            u_buf, v_buf, pt_buf, max_results, num_found, seg_start, seg_end, &
                                            max_segments, num_segments)
    implicit none
    type(b_spline_surface), intent(in)    :: surface                  !< Input patch surface.
    real(rk),               intent(in)    :: p_normal(3)              !< Plane normal vector.
    real(rk),               intent(in)    :: p_ref(3)                 !< Reference point on the plane.
    real(rk),               intent(in)    :: u_left                   !< Left parameter bound of the cell.
    real(rk),               intent(in)    :: u_right                  !< Right parameter bound of the cell.
    real(rk),               intent(in)    :: v_bottom                 !< Bottom parameter bound of the cell.
    real(rk),               intent(in)    :: v_top                    !< Top parameter bound of the cell.
    logical,                intent(in)    :: on_global_u_left         !< True if the left cell edge is the global surface boundary.
    logical,                intent(in)    :: on_global_u_right        !< True if the right cell edge is the global surface boundary.
    logical,                intent(in)    :: on_global_v_bottom       !< True if the bottom cell edge is the global surface boundary.
    logical,                intent(in)    :: on_global_v_top          !< True if the top cell edge is the global surface boundary.
    real(rk),               intent(in)    :: f00                      !< Scalar field at `(u_left, v_bottom)`.
    real(rk),               intent(in)    :: f10                      !< Scalar field at `(u_right, v_bottom)`.
    real(rk),               intent(in)    :: f01                      !< Scalar field at `(u_left, v_top)`.
    real(rk),               intent(in)    :: f11                      !< Scalar field at `(u_right, v_top)`.
    real(rk),               intent(in)    :: tol                      !< Parameter convergence tolerance.
    real(rk),               intent(in)    :: gtol                     !< Geometric on-plane tolerance.
    real(rk),               intent(in)    :: dup_tol_u                !< Duplicate-detection scale in `u`.
    real(rk),               intent(in)    :: dup_tol_v                !< Duplicate-detection scale in `v`.
    integer,                intent(in)    :: max_iter                 !< Maximum Newton iterations.
    integer,                intent(in)    :: max_results              !< Capacity of the node buffers.
    integer,                intent(in)    :: max_segments             !< Capacity of the segment buffers.
    integer,                intent(inout) :: num_found                !< Current number of stored nodes.
    integer,                intent(inout) :: num_segments             !< Current number of stored segments.
    real(rk),               intent(inout) :: u_buf(max_results)       !< Stored node `u` coordinates.
    real(rk),               intent(inout) :: v_buf(max_results)       !< Stored node `v` coordinates.
    real(rk),               intent(inout) :: pt_buf(3, max_results)   !< Stored node Cartesian points.
    integer,                intent(inout) :: seg_start(max_segments)  !< Segment start-node indices.
    integer,                intent(inout) :: seg_end(max_segments)    !< Segment end-node indices.

    logical  :: is_dup, accept_edge
    integer  :: edge_node(4), k, n_edge, num_local
    real(rk) :: alpha, f_center, u_c, u_tmp, v_c, v_tmp
    real(rk) :: edge_u(4), edge_v(4)

    if (num_found >= max_results .or. num_segments >= max_segments) return
    n_edge = 0

    accept_edge = .not. on_global_v_bottom
    if (accept_edge) accept_edge = f00 * f10 < 0.0_rk .or. abs(f00) < gtol .or. abs(f10) < gtol
    if (accept_edge) then
      alpha = merge(f00 / (f00 - f10), 0.5_rk, abs(f00 - f10) > eps)
      alpha = max(0.0_rk, min(1.0_rk, alpha))
      n_edge = n_edge + 1
      edge_u(n_edge) = u_left + alpha * (u_right - u_left)
      edge_v(n_edge) = v_bottom
    end if
    accept_edge = .not. on_global_u_right
    if (accept_edge) accept_edge = f10 * f11 < 0.0_rk .or. abs(f10) < gtol .or. abs(f11) < gtol
    if (accept_edge) then
      alpha = merge(f10 / (f10 - f11), 0.5_rk, abs(f10 - f11) > eps)
      alpha = max(0.0_rk, min(1.0_rk, alpha))
      n_edge = n_edge + 1
      edge_u(n_edge) = u_right
      edge_v(n_edge) = v_bottom + alpha * (v_top - v_bottom)
    end if
    accept_edge = .not. on_global_v_top
    if (accept_edge) accept_edge = f01 * f11 < 0.0_rk .or. abs(f01) < gtol .or. abs(f11) < gtol
    if (accept_edge) then
      alpha = merge(f01 / (f01 - f11), 0.5_rk, abs(f01 - f11) > eps)
      alpha = max(0.0_rk, min(1.0_rk, alpha))
      n_edge = n_edge + 1
      edge_u(n_edge) = u_left + alpha * (u_right - u_left)
      edge_v(n_edge) = v_top
    end if
    accept_edge = .not. on_global_u_left
    if (accept_edge) accept_edge = f00 * f01 < 0.0_rk .or. abs(f00) < gtol .or. abs(f01) < gtol
    if (accept_edge) then
      alpha = merge(f00 / (f00 - f01), 0.5_rk, abs(f00 - f01) > eps)
      alpha = max(0.0_rk, min(1.0_rk, alpha))
      n_edge = n_edge + 1
      edge_u(n_edge) = u_left
      edge_v(n_edge) = v_bottom + alpha * (v_top - v_bottom)
    end if

    num_local = n_edge
    n_edge = 0
    do k = 1, num_local
      u_tmp = edge_u(k)
      v_tmp = edge_v(k)
      is_dup = .false.
      if (n_edge > 0) then
        if (any((abs(edge_u(1:n_edge) - u_tmp) < 1.0e-12_rk) .and. &
                (abs(edge_v(1:n_edge) - v_tmp) < 1.0e-12_rk))) is_dup = .true.
      end if
      if (.not. is_dup) then
        n_edge = n_edge + 1
        edge_u(n_edge) = u_tmp
        edge_v(n_edge) = v_tmp
      end if
    end do

    if (n_edge /= 2 .and. n_edge /= 4) return

    edge_node = 0
    do k = 1, n_edge
      call append_surface_plane_node_alt(surface, p_normal, p_ref, edge_u(k), edge_v(k), tol, gtol, max_iter, &
                                         dup_tol_u, dup_tol_v, u_buf, v_buf, pt_buf, max_results, num_found, edge_node(k))
    end do

    if (n_edge == 2) then
      if (edge_node(1) > 0 .and. edge_node(2) > 0 .and. edge_node(1) /= edge_node(2)) then
        if (num_segments < max_segments) then
          num_segments = num_segments + 1
          seg_start(num_segments) = edge_node(1)
          seg_end(num_segments) = edge_node(2)
        end if
      end if
    else
      u_c = 0.5_rk * (u_left + u_right)
      v_c = 0.5_rk * (v_bottom + v_top)
      f_center = dot_product(p_normal, surface%evaluate(u_c, v_c) - p_ref)
      if (f_center * f00 >= 0.0_rk) then
        call add_segment_if_valid(edge_node(1), edge_node(2), seg_start, seg_end, max_segments, num_segments)
        call add_segment_if_valid(edge_node(3), edge_node(4), seg_start, seg_end, max_segments, num_segments)
      else
        call add_segment_if_valid(edge_node(1), edge_node(4), seg_start, seg_end, max_segments, num_segments)
        call add_segment_if_valid(edge_node(2), edge_node(3), seg_start, seg_end, max_segments, num_segments)
      end if
    end if
  end subroutine process_surface_plane_cell_alt

  !##################################################################################################
  !>@brief Append one segment to the local connectivity graph if both endpoints are valid.
  !!
  !! Invalid zero indices and self-connections are rejected.
  !##################################################################################################
  subroutine add_segment_if_valid(a, b, seg_start, seg_end, max_segments, num_segments)
    implicit none
    integer, intent(in)    :: a                       !< Proposed start-node index.
    integer, intent(in)    :: b                       !< Proposed end-node index.
    integer, intent(in)    :: max_segments            !< Segment-buffer capacity.
    integer, intent(inout) :: num_segments            !< Current number of valid segments.
    integer, intent(inout) :: seg_start(max_segments) !< Segment start-node indices.
    integer, intent(inout) :: seg_end(max_segments)   !< Segment end-node indices.

    if (a <= 0 .or. b <= 0 .or. a == b) return
    if (num_segments >= max_segments) return
    num_segments = num_segments + 1
    seg_start(num_segments) = a
    seg_end(num_segments) = b
  end subroutine add_segment_if_valid

  !##################################################################################################
  !>@brief Connect a newly added boundary node to a nearby graph endpoint when possible.
  !!
  !! Degree-1 nodes are preferred over isolated degree-0 nodes so boundary recovery preserves the
  !! open/closed structure already implied by the marching graph.
  !##################################################################################################
  subroutine connect_surface_plane_boundary_node_alt(new_node, num_nodes, u_buf, v_buf, dup_tol_u, dup_tol_v, &
                                                     seg_start, seg_end, max_segments, num_segments)
    implicit none
    integer,  intent(in)    :: new_node                  !< Index of the newly added boundary node.
    integer,  intent(in)    :: num_nodes                 !< Current number of available nodes.
    integer,  intent(in)    :: max_segments              !< Segment-buffer capacity.
    real(rk), intent(in)    :: u_buf(:)                  !< Stored node `u` coordinates.
    real(rk), intent(in)    :: v_buf(:)                  !< Stored node `v` coordinates.
    real(rk), intent(in)    :: dup_tol_u                 !< Duplicate-detection scale in `u`.
    real(rk), intent(in)    :: dup_tol_v                 !< Duplicate-detection scale in `v`.
    integer,  intent(inout) :: num_segments              !< Current number of stored segments.
    integer,  intent(inout) :: seg_start(max_segments)   !< Segment start-node indices.
    integer,  intent(inout) :: seg_end(max_segments)     !< Segment end-node indices.

    integer  :: candidate, i, pass, best_node
    integer  :: degree(num_nodes)
    real(rk) :: best_dist, scaled_dist

    if (new_node <= 0 .or. new_node > num_nodes) return
    if (num_segments >= max_segments) return

    degree = 0
    do i = 1, num_segments
      if (seg_start(i) > 0 .and. seg_start(i) <= num_nodes) degree(seg_start(i)) = min(2, degree(seg_start(i)) + 1)
      if (seg_end(i)   > 0 .and. seg_end(i)   <= num_nodes) degree(seg_end(i))   = min(2, degree(seg_end(i)) + 1)
    end do

    do pass = 1, 2
      best_dist = huge(1.0_rk)
      best_node = 0
      do candidate = 1, num_nodes
        if (candidate == new_node) cycle
        if (pass == 1 .and. degree(candidate) /= 1) cycle
        if (pass == 2 .and. degree(candidate) /= 0) cycle
        scaled_dist = sqrt((u_buf(new_node) - u_buf(candidate))**2 / dup_tol_u**2 + &
                           (v_buf(new_node) - v_buf(candidate))**2 / dup_tol_v**2)
        if (scaled_dist < best_dist) then
          best_dist = scaled_dist
          best_node = candidate
        end if
      end do
      if (best_node > 0 .and. best_dist < 3.0_rk) then
        call add_segment_if_valid(best_node, new_node, seg_start, seg_end, max_segments, num_segments)
        return
      end if
    end do
  end subroutine connect_surface_plane_boundary_node_alt

  !##################################################################################################
  !>@brief Convert the local node/segment graph into ordered connected components.
  !!
  !! Connected components are extracted with a queue-based traversal. Each component is then walked
  !! from a degree-1 node if available, otherwise from an arbitrary node, to produce an ordered node
  !! sequence suitable for curve creation.
  !##################################################################################################
  subroutine extract_surface_plane_component_orders(num_nodes, num_segments, seg_start, seg_end, &
                                                    comp_offsets, comp_counts, order_idx, num_components)
    implicit none
    integer,               intent(in)  :: num_nodes          !< Total number of graph nodes.
    integer,               intent(in)  :: num_segments       !< Total number of graph segments.
    integer,               intent(in)  :: seg_start(:)       !< Segment start-node indices.
    integer,               intent(in)  :: seg_end(:)         !< Segment end-node indices.
    integer, allocatable,  intent(out) :: comp_offsets(:)    !< Start offsets of each ordered component in `order_idx`.
    integer, allocatable,  intent(out) :: comp_counts(:)     !< Number of ordered nodes per component.
    integer, allocatable,  intent(out) :: order_idx(:)       !< Concatenated ordered node indices for all components.
    integer,               intent(out) :: num_components     !< Number of connected ordered components.

    integer, parameter :: MAX_DEG = 8

    integer :: degree(num_nodes), adj(MAX_DEG, num_nodes)
    logical :: comp_marked(num_nodes), queued(num_nodes), used(num_nodes)
    integer :: queue(num_nodes), comp_nodes(num_nodes), temp_order(num_nodes)
    integer :: i, a, b, head, tail, n_comp, start_node, curr, prev, next_node
    integer :: k, n_temp, n_total, ic, idx

    degree = 0
    adj = 0
    comp_marked = .false.
    num_components = 0

    do i = 1, num_segments
      a = seg_start(i)
      b = seg_end(i)
      if (a <= 0 .or. b <= 0 .or. a > num_nodes .or. b > num_nodes .or. a == b) cycle
      if (all(adj(:,a) /= b) .and. degree(a) < MAX_DEG) then
        degree(a) = degree(a) + 1
        adj(degree(a), a) = b
      end if
      if (all(adj(:,b) /= a) .and. degree(b) < MAX_DEG) then
        degree(b) = degree(b) + 1
        adj(degree(b), b) = a
      end if
    end do

    allocate(comp_offsets(num_nodes))
    allocate(comp_counts(num_nodes))
    allocate(order_idx(num_nodes))
    comp_offsets = 0
    comp_counts  = 0
    order_idx    = 0
    n_total = 0

    do i = 1, num_nodes
      if (comp_marked(i)) cycle
      if (degree(i) == 0) cycle
      queued = .false.
      head = 1
      tail = 1
      queue(1) = i
      queued(i) = .true.
      comp_marked(i) = .true.
      n_comp = 0

      do while (head <= tail)
        curr = queue(head)
        head = head + 1
        n_comp = n_comp + 1
        comp_nodes(n_comp) = curr
        do k = 1, degree(curr)
          next_node = adj(k, curr)
          if (next_node <= 0) cycle
          if (.not. queued(next_node)) then
            tail = tail + 1
            queue(tail) = next_node
            queued(next_node) = .true.
            comp_marked(next_node) = .true.
          end if
        end do
      end do

      start_node = comp_nodes(1)
      do k = 1, n_comp
        if (degree(comp_nodes(k)) == 1) then
          start_node = comp_nodes(k)
          exit
        end if
      end do

      used = .false.
      n_temp = 0
      curr = start_node
      prev = 0
      do
        if (used(curr)) exit
        used(curr) = .true.
        n_temp = n_temp + 1
        temp_order(n_temp) = curr
        next_node = 0
        do k = 1, degree(curr)
          if (adj(k, curr) <= 0) cycle
          if (adj(k, curr) == prev) cycle
          next_node = adj(k, curr)
          if (.not. used(next_node)) exit
        end do
        if (next_node == 0) exit
        prev = curr
        curr = next_node
      end do

      if (n_temp > 0) then
        num_components = num_components + 1
        comp_offsets(num_components) = n_total + 1
        comp_counts(num_components)  = n_temp
        do idx = 1, n_temp
          order_idx(n_total + idx) = temp_order(idx)
        end do
        n_total = n_total + n_temp
      end if
    end do

    if (num_components > 0) then
      comp_offsets = comp_offsets(1:num_components)
      comp_counts  = comp_counts(1:num_components)
      order_idx    = order_idx(1:n_total)
    else
      deallocate(comp_offsets, comp_counts, order_idx)
      allocate(comp_offsets(0), comp_counts(0), order_idx(0))
    end if
  end subroutine extract_surface_plane_component_orders

  !##################################################################################################
  !>@brief Refine a 2D parameter-space curve onto the surface-plane intersection by collocation.
  !!
  !! This helper mirrors the fixed-knot part of `D2CNTR` in a FLIES-compatible way. The input curve
  !! is assumed to be a spline in parameter space,
  !!
  !! $$C(t) = (u(t), v(t))$$
  !!
  !! and its interior control points are adjusted so that, at collocation sites,
  !!
  !! $$g(u(t), v(t)) = 0$$
  !!
  !! together with the gauge condition
  !!
  !! $$C'(t) \cdot C''(t) = 0.$$
  !!
  !! Unlike the original `D2CNTR`, this helper keeps the knot vector fixed and does not perform
  !! adaptive knot insertion.
  !##################################################################################################
  subroutine refine_surface_plane_curve_collocation(surface, plane, curve_uv, refined_curve_uv, status, &
                                                    tolerance, geom_tol, max_iterations, regularization)
    implicit none
    type(b_spline_surface), intent(in)  :: surface             !< Surface whose parameter space is used by the contour curve.
    type(b_spline_plane),   intent(in)  :: plane               !< Cutting plane that defines the scalar contour residual.
    type(b_spline_curve),   intent(in)  :: curve_uv            !< Input 2D parameter-space spline curve to refine.
    type(b_spline_curve),   intent(out) :: refined_curve_uv    !< Refined 2D parameter-space spline curve.
    integer,                intent(out) :: status              !< Status code: 0 success, 1 stalled, negative for invalid input or solve failure.
    real(rk), optional,     intent(in)  :: tolerance           !< Optional convergence tolerance for control-point updates.
    real(rk), optional,     intent(in)  :: geom_tol            !< Optional geometric contour tolerance for the residual.
    integer,  optional,     intent(in)  :: max_iterations      !< Optional maximum number of collocation/Newton iterations.
    real(rk), optional,     intent(in)  :: regularization      !< Optional diagonal regularization added to the linear system.

    integer :: n_free, max_iter, sys_size, info, i, j, line_iter
    real(rk) :: tol, gtol, reg, step, obj_old, obj_new, max_resid, max_delta
    real(rk), allocatable :: t_coll(:), amat(:,:), rhs(:), trial_cp(:,:), base_cp(:,:)
    type(b_spline_curve) :: trial_curve
    logical :: accepted

    tol = 1.0e-10_rk
    gtol = 1.0e-6_rk
    reg = 1.0e-10_rk
    max_iter = 8

    if (present(tolerance))      tol = tolerance
    if (present(geom_tol))       gtol = geom_tol
    if (present(regularization)) reg = regularization
    if (present(max_iterations)) max_iter = max_iterations

    refined_curve_uv = curve_uv
    status = 0

    if (curve_uv%dimension /= 2) then
      status = -1
      return
    end if
    if (curve_uv%rational) then
      status = -2
      return
    end if

    n_free = curve_uv%num_cpoints - 2
    if (n_free <= 0) return

    call compute_curve_collocation_parameters(curve_uv, t_coll)
    sys_size = 2 * n_free
    allocate(amat(sys_size, sys_size), rhs(sys_size), trial_cp(size(curve_uv%c_points,1), curve_uv%num_cpoints), &
             base_cp(size(curve_uv%c_points,1), curve_uv%num_cpoints))

    do i = 1, max_iter
      call evaluate_surface_plane_curve_collocation_objective(surface, plane, refined_curve_uv, t_coll, obj_old, max_resid)
      if (max_resid <= gtol) exit

      call assemble_surface_plane_curve_collocation_system(surface, plane, refined_curve_uv, t_coll, reg, amat, rhs)
      call solve_linear_equation(amat, b1=rhs, err=info)
      if (info /= 0) then
        status = -3
        return
      end if

      base_cp = refined_curve_uv%c_points
      accepted = .false.
      step = 1.0_rk
      do line_iter = 1, 8
        trial_cp = base_cp
        do j = 1, n_free
          trial_cp(1, j+1) = max(0.0_rk, min(1.0_rk, base_cp(1, j+1) + step * rhs(j)))
          trial_cp(2, j+1) = max(0.0_rk, min(1.0_rk, base_cp(2, j+1) + step * rhs(n_free + j)))
        end do
        trial_curve = refined_curve_uv
        trial_curve%c_points = trial_cp
        call evaluate_surface_plane_curve_collocation_objective(surface, plane, trial_curve, t_coll, obj_new, max_resid)
        if (obj_new <= obj_old) then
          refined_curve_uv = trial_curve
          accepted = .true.
          exit
        end if
        step = 0.5_rk * step
      end do

      if (.not. accepted) then
        status = 1
        exit
      end if

      max_delta = 0.0_rk
      do j = 1, n_free
        max_delta = max(max_delta, abs(step * rhs(j)))
        max_delta = max(max_delta, abs(step * rhs(n_free + j)))
      end do
      if (max_delta <= tol .or. max_resid <= gtol) exit
    end do
  end subroutine refine_surface_plane_curve_collocation

  !##################################################################################################
  !>@brief Compute collocation parameters from the interior Greville abscissae of a curve.
  !##################################################################################################
  subroutine compute_curve_collocation_parameters(curve, t_coll)
    use FLIES_core, only: get_greville_from_knot_vector
    implicit none
    type(b_spline_curve),  intent(in)  :: curve        !< Input curve defining the parameterization and knot vector.
    real(rk), allocatable, intent(out) :: t_coll(:)    !< Returned collocation parameters for the free interior coefficients.

    real(rk), allocatable :: greville(:)

    greville = get_greville_from_knot_vector(curve%degree, curve%num_cpoints, curve%knot_vector)
    allocate(t_coll(curve%num_cpoints - 2))
    t_coll = max(eps, min(1.0_rk - eps, greville(2:curve%num_cpoints-1)))
  end subroutine compute_curve_collocation_parameters

  !##################################################################################################
  !>@brief Assemble the dense collocation system for one fixed-knot surface-plane refinement step.
  !##################################################################################################
  subroutine assemble_surface_plane_curve_collocation_system(surface, plane, curve_uv, t_coll, reg, amat, rhs)
    use FLIES_core                , only: find_knot_span
    use FLIES_core_basis_functions, only: BasisFunctionAllFO, BasisFunctionDerAllFO, BasisFunctionDer2AllFO
    implicit none
    type(b_spline_surface), intent(in)    :: surface      !< Surface used to evaluate the scalar contour residual.
    type(b_spline_plane),   intent(in)    :: plane        !< Plane that defines the contour residual.
    type(b_spline_curve),   intent(in)    :: curve_uv     !< Current parameter-space contour curve.
    real(rk),               intent(in)    :: t_coll(:)    !< Collocation parameter values.
    real(rk),               intent(in)    :: reg          !< Diagonal regularization for the linear system.
    real(rk),               intent(out)   :: amat(:,:)    !< Dense collocation matrix.
    real(rk),               intent(out)   :: rhs(:)       !< Right-hand side of the linearized system.

    integer :: n_free, i, l, span, idx, jfree, row_f, row_g
    integer :: first_idx
    real(rk) :: nvec(3), pref(3), uv(2), pt(3), su(3), sv(3), suu(3), suv(3), svv(3)
    real(rk) :: grad(2), c1(2), c2(2), fval, gauge
    real(rk), allocatable :: bas(:), dbas(:), d2bas(:)

    n_free = curve_uv%num_cpoints - 2
    amat = 0.0_rk
    rhs  = 0.0_rk
    nvec = plane%normal()
    pref = plane%reference_point()

    do i = 1, n_free
      span  = find_knot_span(t_coll(i), curve_uv%degree, curve_uv%knot_vector)
      bas   = BasisFunctionAllFO(curve_uv%degree, curve_uv%knot_vector, span, t_coll(i))
      dbas  = BasisFunctionDerAllFO(curve_uv%degree, curve_uv%knot_vector, span, t_coll(i))
      d2bas = BasisFunctionDer2AllFO(curve_uv%degree, curve_uv%knot_vector, span, t_coll(i))
      first_idx = span - curve_uv%degree

      uv = curve_uv%evaluate(t_coll(i))
      uv = max(0.0_rk, min(1.0_rk, uv))
      pt = surface%evaluate(uv(1), uv(2))
      call surface%evaluate_derivs(uv(1), uv(2), su, sv)
      call surface%evaluate_second_derivs(uv(1), uv(2), suu, suv, svv)
      grad(1) = dot_product(nvec, su)
      grad(2) = dot_product(nvec, sv)
      fval = dot_product(nvec, pt - pref)

      c1 = 0.0_rk
      c2 = 0.0_rk
      do l = 1, size(bas)
        idx = first_idx + l - 1
        if (idx < 1 .or. idx > curve_uv%num_cpoints) cycle
        c1 = c1 + dbas(l) * curve_uv%c_points(1:2, idx)
        c2 = c2 + d2bas(l) * curve_uv%c_points(1:2, idx)
      end do
      gauge = dot_product(c1, c2)

      row_f = 2*i - 1
      row_g = 2*i
      rhs(row_f) = -fval
      rhs(row_g) = -gauge

      do l = 1, size(bas)
        idx = first_idx + l - 1
        if (idx <= 1 .or. idx >= curve_uv%num_cpoints) cycle
        jfree = idx - 1
        amat(row_f, jfree) = amat(row_f, jfree) + grad(1) * bas(l)
        amat(row_f, n_free + jfree) = amat(row_f, n_free + jfree) + grad(2) * bas(l)
        amat(row_g, jfree) = amat(row_g, jfree) + dbas(l) * c2(1) + c1(1) * d2bas(l)
        amat(row_g, n_free + jfree) = amat(row_g, n_free + jfree) + dbas(l) * c2(2) + c1(2) * d2bas(l)
      end do
    end do

    do i = 1, size(rhs)
      amat(i, i) = amat(i, i) + reg
    end do
  end subroutine assemble_surface_plane_curve_collocation_system

  !##################################################################################################
  !>@brief Evaluate the collocation objective for a parameter-space contour curve.
  !##################################################################################################
  subroutine evaluate_surface_plane_curve_collocation_objective(surface, plane, curve_uv, t_coll, objective, max_residual)
    use FLIES_core                , only: find_knot_span
    use FLIES_core_basis_functions, only: BasisFunctionAllFO, BasisFunctionDerAllFO, BasisFunctionDer2AllFO
    implicit none
    type(b_spline_surface), intent(in)  :: surface         !< Surface used for contour evaluation.
    type(b_spline_plane),   intent(in)  :: plane           !< Plane used for contour evaluation.
    type(b_spline_curve),   intent(in)  :: curve_uv        !< Current parameter-space contour curve.
    real(rk),               intent(in)  :: t_coll(:)       !< Collocation parameter values.
    real(rk),               intent(out) :: objective       !< Sum-of-squares objective over collocation and gauge residuals.
    real(rk),               intent(out) :: max_residual    !< Maximum absolute scalar residual over the collocation sites.

    integer :: i, span, idx, l
    real(rk) :: nvec(3), pref(3), uv(2), pt(3), c1(2), c2(2), fval, gauge, penalty
    real(rk), allocatable :: dbas(:), d2bas(:)

    objective = 0.0_rk
    max_residual = 0.0_rk
    nvec = plane%normal()
    pref = plane%reference_point()

    do i = 1, size(t_coll)
      uv = curve_uv%evaluate(t_coll(i))
      penalty = sum((max(0.0_rk, -uv) + max(0.0_rk, uv - 1.0_rk))**2)
      uv = max(0.0_rk, min(1.0_rk, uv))
      pt = surface%evaluate(uv(1), uv(2))
      fval = dot_product(nvec, pt - pref)
      max_residual = max(max_residual, abs(fval))

      span  = find_knot_span(t_coll(i), curve_uv%degree, curve_uv%knot_vector)
      dbas  = BasisFunctionDerAllFO(curve_uv%degree, curve_uv%knot_vector, span, t_coll(i))
      d2bas = BasisFunctionDer2AllFO(curve_uv%degree, curve_uv%knot_vector, span, t_coll(i))
      c1 = 0.0_rk
      c2 = 0.0_rk
      do l = 1, size(dbas)
        idx = span - curve_uv%degree + l - 1
        if (idx < 1 .or. idx > curve_uv%num_cpoints) cycle
        c1 = c1 + dbas(l) * curve_uv%c_points(1:2, idx)
        c2 = c2 + d2bas(l) * curve_uv%c_points(1:2, idx)
      end do
      gauge = dot_product(c1, c2)
      objective = objective + fval*fval + gauge*gauge + penalty
    end do
  end subroutine evaluate_surface_plane_curve_collocation_objective

end module FLIES_core_inters_sp
