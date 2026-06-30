!>@brief Surface-plane intersection routines.
!####################################################################################################
module FLIES_core_inters_sp_old
  use FLIES_precision     , only: rk, eps
  use FLIES_core_curve    , only: b_spline_curve
  use FLIES_core_surface  , only: b_spline_surface, b_spline_plane
  use FLIES_core_inters_cp, only: intersect_curve_plane
  implicit none

  private

  public :: intersect_surface_plane_old

contains

  !####################################################################################################
  !>@brief Estimate adaptive surface-plane sampling counts from span and curvature.
  !####################################################################################################
  subroutine estimate_surface_plane_subdivisions(surface, base_num_subdiv, geom_tol, &
                                                 num_sub_u, num_sub_v, edge_sub_u, edge_sub_v)
    use FLIES_aux_math, only: cross_norm
    implicit none
    type(b_spline_surface), intent(in)  :: surface
    integer,                intent(in)  :: base_num_subdiv
    real(rk),               intent(in)  :: geom_tol
    integer,                intent(out) :: num_sub_u
    integer,                intent(out) :: num_sub_v
    integer,                intent(out) :: edge_sub_u
    integer,                intent(out) :: edge_sub_v

    integer, parameter :: NUM_PROBE = 7
    integer, parameter :: MIN_SUBDIV = 8
    integer, parameter :: MAX_SURF_SUBDIV = 1024
    integer, parameter :: MAX_EDGE_SUBDIV = 4096

    integer  :: i, j, n_curv_u, n_curv_v
    real(rk) :: u, v, span_u, span_v, span_ref
    real(rk) :: base_step, shape_tol, step_curv_u, step_curv_v
    real(rk) :: max_kappa_u, max_kappa_v, line_length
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

  end subroutine estimate_surface_plane_subdivisions

  !####################################################################################################
  !>@brief Build a nonuniform parameter grid adapted to local surface span and curvature.
  !####################################################################################################
  subroutine build_surface_plane_parameter_grid(surface, direction, num_subdiv, param_grid)
    use FLIES_aux_math, only: cross_norm
    implicit none
    type(b_spline_surface), intent(in)  :: surface
    character(len=*),       intent(in)  :: direction
    integer,                intent(in)  :: num_subdiv
    real(rk), allocatable,  intent(out) :: param_grid(:)

    integer, parameter :: NUM_PROFILE = 33
    integer, parameter :: NUM_CROSS   = 9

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
        curv_prof(i)  = max(curv_prof(i),  curv_dir)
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

  end subroutine build_surface_plane_parameter_grid

  !####################################################################################################
  !>@brief Refine a surface-plane seed by the minimum-norm Newton step.
  !####################################################################################################
  subroutine refine_surface_plane_seed(surface, p_normal, p_ref, u_curr, v_curr, &
                                       tol, gtol, max_iter, converged)
    implicit none
    type(b_spline_surface), intent(in)    :: surface      !< input surface to refine
    real(rk),               intent(in)    :: p_normal(3)  !< normal vector of the plane
    real(rk),               intent(in)    :: p_ref(3)     !< reference point on the plane
    real(rk),               intent(inout) :: u_curr       !< current u parameter (will be updated)
    real(rk),               intent(inout) :: v_curr       !< current v parameter (will be updated)
    real(rk),               intent(in)    :: tol          !< tolerance for Newton convergence
    real(rk),               intent(in)    :: gtol         !< geometric tolerance for "on plane" check
    integer,                intent(in)    :: max_iter     !< maximum number of Newton iterations
    logical,                intent(out)   :: converged    !< true if convergence achieved

    integer, parameter :: MAX_BACKTRACK = 3

    integer  :: iter, bt
    real(rk) :: f, f_du, f_dv, denom, delta_u, delta_v, f_prev, step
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
      step   = 1.0_rk
      do bt = 0, MAX_BACKTRACK
        u_curr = max(0.0_rk, min(1.0_rk, u_curr + step * delta_u))
        v_curr = max(0.0_rk, min(1.0_rk, v_curr + step * delta_v))
        pt = surface%evaluate(u_curr, v_curr)
        f  = dot_product(p_normal, pt - p_ref)
        if (abs(f) <= f_prev .or. bt == MAX_BACKTRACK) exit
        u_curr = u_curr - step * delta_u
        v_curr = v_curr - step * delta_v
        step = 0.5_rk * step
      end do

      if (delta_u*delta_u + delta_v*delta_v < tol*tol) then
        converged = (abs(f) < gtol)
        return
      end if
    end do

  end subroutine refine_surface_plane_seed

  !####################################################################################################
  !>@brief Insert or reuse a marching node for surface-plane intersection.
  !####################################################################################################
  subroutine append_surface_plane_node(surface, p_normal, p_ref, u_seed, v_seed, &
                                       tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                       u_buf, v_buf, pt_buf, max_results, num_found, node_idx)
    implicit none
    type(b_spline_surface), intent(in)    :: surface                 !< input surface to intersect
    real(rk),               intent(in)    :: p_normal(3)             !< normal vector of the plane
    real(rk),               intent(in)    :: p_ref(3)                !< reference point on the plane
    real(rk),               intent(in)    :: u_seed                  !< initial u parameter for seed
    real(rk),               intent(in)    :: v_seed                  !< initial v parameter for seed
    real(rk),               intent(in)    :: tol                     !< tolerance for Newton convergence
    real(rk),               intent(in)    :: gtol                    !< geometric tolerance for "on plane" check
    integer,                intent(in)    :: max_iter                !< maximum number of iterations for Newton method
    real(rk),               intent(in)    :: dup_tol_u               !< duplicate tolerance in u direction
    real(rk),               intent(in)    :: dup_tol_v               !< duplicate tolerance in v direction
    integer,                intent(in)    :: max_results             !< maximum number of results
    integer,                intent(inout) :: num_found               !< number of nodes found
    real(rk),               intent(inout) :: u_buf(max_results)      !< buffer for u parameters
    real(rk),               intent(inout) :: v_buf(max_results)      !< buffer for v parameters
    real(rk),               intent(inout) :: pt_buf(3, max_results)  !< buffer for points
    integer,                intent(out)   :: node_idx                !< index of the node

    logical  :: converged
    integer  :: k
    real(rk) :: u_new, v_new, scaled_dist

    u_new = max(0.0_rk, min(1.0_rk, u_seed))
    v_new = max(0.0_rk, min(1.0_rk, v_seed))
    call refine_surface_plane_seed(surface, p_normal, p_ref, u_new, v_new, tol, gtol, max_iter, converged)
    if (.not. converged) then
      node_idx = 0
      return
    end if

    do k = 1, num_found
      scaled_dist = sqrt((u_new - u_buf(k))**2 / dup_tol_u**2 + &
                         (v_new - v_buf(k))**2 / dup_tol_v**2)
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
    u_buf(num_found)     = u_new
    v_buf(num_found)     = v_new
    pt_buf(:, num_found) = surface%evaluate(u_new, v_new)
    node_idx = num_found

  end subroutine append_surface_plane_node

  !####################################################################################################
  !>@brief Extract marching segments from one surface-plane cell.
  !####################################################################################################
  subroutine process_surface_plane_cell(surface, p_normal, p_ref, u_left, u_right, v_bottom, v_top, &
                                        f00, f10, f01, f11, tol, gtol, max_iter, dup_tol_u, &
                                        dup_tol_v, u_buf, v_buf, pt_buf, max_results, num_found, &
                                        seg_start, seg_end, max_segments, num_segments)
    implicit none
    type(b_spline_surface), intent(in)    :: surface                 !< input surface
    real(rk),               intent(in)    :: p_normal(3)             !< normal vector of the plane
    real(rk),               intent(in)    :: p_ref(3)                !< reference point on the plane
    real(rk),               intent(in)    :: u_left                  !< left boundary in u direction
    real(rk),               intent(in)    :: u_right                 !< right boundary in u direction
    real(rk),               intent(in)    :: v_bottom                !< bottom boundary in v direction
    real(rk),               intent(in)    :: v_top                   !< top boundary in v direction
    real(rk),               intent(in)    :: f00                     !< function value at (u_left, v_bottom)
    real(rk),               intent(in)    :: f10                     !< function value at (u_right, v_bottom)
    real(rk),               intent(in)    :: f01                     !< function value at (u_left, v_top)
    real(rk),               intent(in)    :: f11                     !< function value at (u_right, v_top)
    real(rk),               intent(in)    :: tol                     !< tolerance for Newton convergence
    real(rk),               intent(in)    :: gtol                    !< geometric tolerance for "on plane" check
    real(rk),               intent(in)    :: dup_tol_u               !< duplicate tolerance in u direction
    real(rk),               intent(in)    :: dup_tol_v               !< duplicate tolerance in v direction
    integer,                intent(in)    :: max_iter                !< maximum number of iterations for Newton method
    integer,                intent(in)    :: max_results             !< maximum number of results
    integer,                intent(in)    :: max_segments            !< maximum number of segments
    integer,                intent(inout) :: num_found               !< number of nodes found
    integer,                intent(inout) :: num_segments            !< number of segments found
    real(rk),               intent(inout) :: u_buf(max_results)      !< buffer for u coordinates of nodes
    real(rk),               intent(inout) :: v_buf(max_results)      !< buffer for v coordinates of nodes
    real(rk),               intent(inout) :: pt_buf(3, max_results)  !< buffer for coordinates of nodes
    integer,                intent(inout) :: seg_start(max_segments) !< start indices of segments
    integer,                intent(inout) :: seg_end(max_segments)   !< end indices of segments

    logical  :: is_dup
    integer  :: edge_node(4), k, n_edge, num_local
    real(rk) :: alpha, f_center, u_c, u_tmp, v_c, v_tmp
    real(rk) :: edge_u(4), edge_v(4)

    if (num_found >= max_results .or. num_segments >= max_segments) return

    n_edge = 0

    if (abs(f00) < gtol .or. abs(f10) < gtol .or. f00 * f10 < 0.0_rk) then
      if (abs(f00 - f10) > eps) then
        alpha = f00 / (f00 - f10)
      else
        alpha = 0.5_rk
      end if
      alpha = max(0.0_rk, min(1.0_rk, alpha))
      n_edge = n_edge + 1
      edge_u(n_edge) = u_left + alpha * (u_right - u_left)
      edge_v(n_edge) = v_bottom
    end if
    if (abs(f10) < gtol .or. abs(f11) < gtol .or. f10 * f11 < 0.0_rk) then
      if (abs(f10 - f11) > eps) then
        alpha = f10 / (f10 - f11)
      else
        alpha = 0.5_rk
      end if
      alpha = max(0.0_rk, min(1.0_rk, alpha))
      n_edge = n_edge + 1
      edge_u(n_edge) = u_right
      edge_v(n_edge) = v_bottom + alpha * (v_top - v_bottom)
    end if
    if (abs(f01) < gtol .or. abs(f11) < gtol .or. f01 * f11 < 0.0_rk) then
      if (abs(f01 - f11) > eps) then
        alpha = f01 / (f01 - f11)
      else
        alpha = 0.5_rk
      end if
      alpha = max(0.0_rk, min(1.0_rk, alpha))
      n_edge = n_edge + 1
      edge_u(n_edge) = u_left + alpha * (u_right - u_left)
      edge_v(n_edge) = v_top
    end if
    if (abs(f00) < gtol .or. abs(f01) < gtol .or. f00 * f01 < 0.0_rk) then
      if (abs(f00 - f01) > eps) then
        alpha = f00 / (f00 - f01)
      else
        alpha = 0.5_rk
      end if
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
      call append_surface_plane_node(surface, p_normal, p_ref, edge_u(k), edge_v(k), &
                                     tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                     u_buf, v_buf, pt_buf, max_results, num_found, edge_node(k))
    end do

    if (n_edge == 2) then
      if (edge_node(1) > 0 .and. edge_node(2) > 0 .and. edge_node(1) /= edge_node(2)) then
        if (num_segments < max_segments) then
          num_segments = num_segments + 1
          seg_start(num_segments) = edge_node(1)
          seg_end  (num_segments) = edge_node(2)
        end if
      end if
    else
      u_c = 0.5_rk * (u_left + u_right)
      v_c = 0.5_rk * (v_bottom + v_top)
      f_center = dot_product(p_normal, surface%evaluate(u_c, v_c) - p_ref)

      if (f_center * f00 >= 0.0_rk) then
        if (edge_node(1) > 0 .and. edge_node(2) > 0 .and. edge_node(1) /= edge_node(2)) then
          if (num_segments < max_segments) then
            num_segments = num_segments + 1
            seg_start(num_segments) = edge_node(1)
            seg_end  (num_segments) = edge_node(2)
          end if
        end if
        if (edge_node(3) > 0 .and. edge_node(4) > 0 .and. edge_node(3) /= edge_node(4)) then
          if (num_segments < max_segments) then
            num_segments = num_segments + 1
            seg_start(num_segments) = edge_node(3)
            seg_end  (num_segments) = edge_node(4)
          end if
        end if
      else
        if (edge_node(1) > 0 .and. edge_node(4) > 0 .and. edge_node(1) /= edge_node(4)) then
          if (num_segments < max_segments) then
            num_segments = num_segments + 1
            seg_start(num_segments) = edge_node(1)
            seg_end  (num_segments) = edge_node(4)
          end if
        end if
        if (edge_node(2) > 0 .and. edge_node(3) > 0 .and. edge_node(2) /= edge_node(3)) then
          if (num_segments < max_segments) then
            num_segments = num_segments + 1
            seg_start(num_segments) = edge_node(2)
            seg_end  (num_segments) = edge_node(3)
          end if
        end if
      end if
    end if

  end subroutine process_surface_plane_cell

  !####################################################################################################
  !>@brief Connect a boundary node to the current marching graph if a nearby endpoint exists.
  !####################################################################################################
  subroutine connect_surface_plane_boundary_node(new_node, num_nodes, u_buf, v_buf, dup_tol_u, dup_tol_v, &
                                                 seg_start, seg_end, max_segments, num_segments)
    implicit none
    integer,  intent(in)    :: new_node                  !< Index of the newly added boundary node
    integer,  intent(in)    :: num_nodes                 !< Current number of available nodes
    integer,  intent(in)    :: max_segments              !< Capacity of the segment buffers
    real(rk), intent(in)    :: u_buf(:)                  !< Stored node u coordinates
    real(rk), intent(in)    :: v_buf(:)                  !< Stored node v coordinates
    real(rk), intent(in)    :: dup_tol_u                 !< Characteristic distance scale in u direction
    real(rk), intent(in)    :: dup_tol_v                 !< Characteristic distance scale in v direction
    integer,  intent(inout) :: num_segments              !< Current number of stored segments
    integer,  intent(inout) :: seg_start(max_segments)   !< Start-node indices of the segment list
    integer,  intent(inout) :: seg_end(max_segments)     !< End-node indices of the segment list

    integer  :: candidate, degree(num_nodes), i, pass
    real(rk) :: best_dist, scaled_dist
    integer  :: best_node

    if (new_node <= 0 .or. new_node > num_nodes) return
    if (num_segments >= max_segments) return

    degree = 0
    do i = 1, num_segments
      if (seg_start(i) > 0 .and. seg_start(i) <= num_nodes) degree(seg_start(i)) = min(2, degree(seg_start(i)) + 1)
      if (seg_end(i) > 0 .and. seg_end(i) <= num_nodes) degree(seg_end(i)) = min(2, degree(seg_end(i)) + 1)
    end do

    do pass = 1, 2
      best_dist = huge(1.0_rk)
      best_node = 0
      do candidate = 1, num_nodes
        if (candidate == new_node) cycle
        if (pass == 1 .and. degree(candidate) /= 1) cycle
        if (pass == 2 .and. degree(candidate) /= 0) cycle

        if (num_segments > 0) then
          if (any((seg_start(1:num_segments) == candidate .and. seg_end(1:num_segments) == new_node) .or. &
                  (seg_start(1:num_segments) == new_node .and. seg_end(1:num_segments) == candidate))) cycle
        end if

        scaled_dist = sqrt((u_buf(new_node) - u_buf(candidate))**2 / dup_tol_u**2 + &
                           (v_buf(new_node) - v_buf(candidate))**2 / dup_tol_v**2)
        if (scaled_dist < best_dist) then
          best_dist = scaled_dist
          best_node = candidate
        end if
      end do

      if (best_node > 0 .and. best_dist < 3.0_rk) then
        num_segments = num_segments + 1
        seg_start(num_segments) = best_node
        seg_end  (num_segments) = new_node
        return
      end if
    end do

  end subroutine connect_surface_plane_boundary_node

  !####################################################################################################
  !>@brief Order surface-plane marching nodes by segment connectivity.
  !####################################################################################################
  subroutine order_surface_plane_nodes_by_segments(num_nodes, num_segments, seg_start, seg_end, &
                                                   order_idx, num_ordered)
    implicit none
    integer, intent(in)  :: num_nodes     !< number of nodes
    integer, intent(in)  :: num_segments  !< number of segments
    integer, intent(in)  :: seg_start(:)  !< start indices of segments
    integer, intent(in)  :: seg_end(:)    !< end indices of segments
    integer, intent(out) :: order_idx(:)  !< ordered indices of nodes
    integer, intent(out) :: num_ordered   !< number of ordered nodes

    integer :: degree(num_nodes), adj(2, num_nodes)
    logical :: comp_marked(num_nodes)
    logical :: queued(num_nodes)
    integer :: queue(num_nodes), comp_nodes(num_nodes), temp_order(num_nodes), best_order(num_nodes)
    integer :: i, a, b, head, tail, n_comp, start_node, curr, prev, next_node, n_temp, best_n, k

    degree = 0
    adj    = 0
    comp_marked = .false.
    best_n = 0

    do i = 1, num_segments
      a = seg_start(i)
      b = seg_end(i)
      if (a <= 0 .or. b <= 0 .or. a > num_nodes .or. b > num_nodes .or. a == b) cycle
      if (all(adj(:, a) /= b) .and. degree(a) < 2) then
        degree(a) = degree(a) + 1
        adj(degree(a), a) = b
      end if
      if (all(adj(:, b) /= a) .and. degree(b) < 2) then
        degree(b) = degree(b) + 1
        adj(degree(b), b) = a
      end if
    end do

    do i = 1, num_nodes
      if (comp_marked(i)) cycle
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

      n_temp = 0
      curr = start_node
      prev = 0
      do
        n_temp = n_temp + 1
        temp_order(n_temp) = curr
        next_node = 0
        do k = 1, degree(curr)
          if (adj(k, curr) /= prev .and. adj(k, curr) > 0) then
            next_node = adj(k, curr)
            exit
          end if
        end do
        if (next_node == 0) exit
        if (next_node == start_node) exit
        prev = curr
        curr = next_node
        if (n_temp >= num_nodes) exit
      end do

      if (n_temp > best_n) then
        best_n = n_temp
        best_order(1:best_n) = temp_order(1:best_n)
      end if
    end do

    num_ordered = best_n
    if (best_n > 0) order_idx(1:best_n) = best_order(1:best_n)

  end subroutine order_surface_plane_nodes_by_segments

  !####################################################################################################
  !>@brief Decide whether a traced surface-plane segment needs midpoint refinement before fitting.
  !####################################################################################################
  subroutine check_surface_plane_segment_refinement(surface, p_normal, p_ref, p_left, p_right, &
                                                    u_left, v_left, u_right, v_right, tol, gtol, &
                                                    max_iter, dup_tol_u, dup_tol_v, needs_refine, &
                                                    midpoint_converged, u_mid, v_mid, p_mid)
    implicit none
    type(b_spline_surface), intent(in)  :: surface
    real(rk),               intent(in)  :: p_normal(3)
    real(rk),               intent(in)  :: p_ref(3)
    real(rk),               intent(in)  :: p_left(3)
    real(rk),               intent(in)  :: p_right(3)
    real(rk),               intent(in)  :: u_left
    real(rk),               intent(in)  :: v_left
    real(rk),               intent(in)  :: u_right
    real(rk),               intent(in)  :: v_right
    real(rk),               intent(in)  :: tol
    real(rk),               intent(in)  :: gtol
    integer,                intent(in)  :: max_iter
    real(rk),               intent(in)  :: dup_tol_u
    real(rk),               intent(in)  :: dup_tol_v
    logical,                intent(out) :: needs_refine
    logical,                intent(out) :: midpoint_converged
    real(rk),               intent(out) :: u_mid
    real(rk),               intent(out) :: v_mid
    real(rk),               intent(out) :: p_mid(3)

    real(rk), parameter :: PARAM_REFINE_FACTOR = 0.75_rk
    real(rk), parameter :: DEFLECTION_FACTOR   = 0.02_rk

    real(rk) :: seg_len, sagitta, chord_mid(3)

    needs_refine = .false.
    midpoint_converged = .false.
    p_mid = 0.0_rk

    u_mid = 0.5_rk * (u_left + u_right)
    v_mid = 0.5_rk * (v_left + v_right)
    call refine_surface_plane_seed(surface, p_normal, p_ref, u_mid, v_mid, tol, gtol, max_iter, midpoint_converged)
    if (.not. midpoint_converged) return

    p_mid = surface%evaluate(u_mid, v_mid)
    chord_mid = 0.5_rk * (p_left + p_right)
    seg_len = sqrt(sum((p_right - p_left)**2))
    sagitta = sqrt(sum((p_mid - chord_mid)**2))

    needs_refine = sagitta > max(10.0_rk * gtol, DEFLECTION_FACTOR * seg_len)
    if (.not. needs_refine) then
      needs_refine = abs(u_right - u_left) > max(4.0_rk * tol, PARAM_REFINE_FACTOR * dup_tol_u) .or. &
                     abs(v_right - v_left) > max(4.0_rk * tol, PARAM_REFINE_FACTOR * dup_tol_v)
    end if

  end subroutine check_surface_plane_segment_refinement

  !####################################################################################################
  !>@brief Densify the ordered surface-plane trace before the final curve fit.
  !####################################################################################################
  subroutine densify_surface_plane_fit_points(surface, p_normal, p_ref, tol, gtol, max_iter, &
                                              dup_tol_u, dup_tol_v, pts_in, u_in, v_in, num_in, &
                                              pts_out, u_out, v_out, num_out)
    implicit none
    type(b_spline_surface), intent(in)  :: surface           !< input surface to intersect
    real(rk),               intent(in)  :: p_normal(3)       !< normal vector of the plane
    real(rk),               intent(in)  :: p_ref(3)          !< reference point on the plane
    real(rk),               intent(in)  :: tol               !< tolerance for Newton convergence
    real(rk),               intent(in)  :: gtol              !< geometric tolerance for "on plane" check
    integer,                intent(in)  :: max_iter          !< maximum number of iterations for Newton method
    real(rk),               intent(in)  :: dup_tol_u         !< duplicate tolerance in u direction
    real(rk),               intent(in)  :: dup_tol_v         !< duplicate tolerance in v direction
    integer,                intent(in)  :: num_in            !< number of input points
    real(rk),               intent(in)  :: pts_in(3, num_in) !< input points on the surface-plane intersection
    real(rk),               intent(in)  :: u_in(num_in)      !< input u parameters corresponding to pts_in
    real(rk),               intent(in)  :: v_in(num_in)      !< input v parameters corresponding to pts_in
    real(rk), allocatable,  intent(out) :: pts_out(:,:)      !< output points after densification
    real(rk), allocatable,  intent(out) :: u_out(:)          !< output u parameters after densification
    real(rk), allocatable,  intent(out) :: v_out(:)          !< output v parameters after densification
    integer,                intent(out) :: num_out           !< number of output points after densification

    integer, parameter :: MAX_REFINE_PASSES = 4

    logical  :: needs_refine, midpoint_converged
    integer  :: pass, i, j, n_curr, n_next
    real(rk) :: u_mid, v_mid, p_mid(3)
    real(rk), allocatable :: pts_curr(:,:), pts_next(:,:)
    real(rk), allocatable :: u_curr(:), v_curr(:), u_next(:), v_next(:)

    allocate(pts_curr(3, num_in))
    allocate(u_curr(num_in))
    allocate(v_curr(num_in))
    pts_curr = pts_in
    u_curr   = u_in
    v_curr   = v_in
    n_curr   = num_in

    do pass = 1, MAX_REFINE_PASSES
      n_next = 1
      do i = 1, n_curr - 1
        call check_surface_plane_segment_refinement(surface, p_normal, p_ref, pts_curr(:, i), pts_curr(:, i+1), &
                                                    u_curr(i), v_curr(i), u_curr(i+1), v_curr(i+1), tol, gtol, &
                                                    max_iter, dup_tol_u, dup_tol_v, needs_refine, midpoint_converged, &
                                                    u_mid, v_mid, p_mid)
        n_next = n_next + 1
        if (needs_refine .and. midpoint_converged) n_next = n_next + 1
      end do

      if (n_next == n_curr) exit

      allocate(pts_next(3, n_next))
      allocate(u_next(n_next))
      allocate(v_next(n_next))

      j = 1
      pts_next(:, j) = pts_curr(:, 1)
      u_next(j)      = u_curr(1)
      v_next(j)      = v_curr(1)

      do i = 1, n_curr - 1
        call check_surface_plane_segment_refinement(surface, p_normal, p_ref, pts_curr(:, i), pts_curr(:, i+1), &
                                                    u_curr(i), v_curr(i), u_curr(i+1), v_curr(i+1), tol, gtol, &
                                                    max_iter, dup_tol_u, dup_tol_v, needs_refine, midpoint_converged, &
                                                    u_mid, v_mid, p_mid)
        if (needs_refine .and. midpoint_converged) then
          j = j + 1
          pts_next(:, j) = p_mid
          u_next(j)      = u_mid
          v_next(j)      = v_mid
        end if
        j = j + 1
        pts_next(:, j) = pts_curr(:, i+1)
        u_next(j)      = u_curr(i+1)
        v_next(j)      = v_curr(i+1)
      end do

      call move_alloc(pts_next, pts_curr)
      call move_alloc(u_next,   u_curr)
      call move_alloc(v_next,   v_curr)
      n_curr = n_next
    end do

    num_out = n_curr
    call move_alloc(pts_curr, pts_out)
    call move_alloc(u_curr,   u_out)
    call move_alloc(v_curr,   v_out)

  end subroutine densify_surface_plane_fit_points

  !####################################################################################################
  !>@brief Find the intersection curve(s) between a B-spline surface and a datum plane.
  !####################################################################################################
  subroutine intersect_surface_plane_old(surface, plane, &
    !                                -------------------------------------------------------
                                     inter_curve, status, &
    !                                -------------------------------------------------------
                                     n_intersect, points, par_surface, &
    !                                -------------------------------------------------------
                                     tolerance, max_iterations, num_subdivisions, geom_tol)
    implicit none

    type(b_spline_surface),    intent(in)            :: surface          !< The B-spline surface to intersect
    type(b_spline_plane),      intent(in)            :: plane            !< The datum plane to intersect with
    type(b_spline_curve),      intent(out)           :: inter_curve      !< Intersection curve (B-spline, degree 3)
    integer,                   intent(out)           :: status           !< 0=success, 1=no intersections, <0=error
    integer,                   intent(out), optional :: n_intersect      !< Number of intersection points found
    real(rk), allocatable,     intent(out), optional :: points(:,:)      !< Optional: sorted intersection point coordinates (3, n_intersect)
    real(rk), allocatable,     intent(out), optional :: par_surface(:,:) !< Optional: sorted surface parameters (u,v) at intersections (2, n_intersect)
    real(rk),                  intent(in),  optional :: tolerance        !< Newton convergence tolerance (default 1e-10)
    integer,                   intent(in),  optional :: max_iterations   !< Max Newton iterations (default 50)
    integer,                   intent(in),  optional :: num_subdivisions !< Coarse grid resolution per direction (default 40)
    real(rk),                  intent(in),  optional :: geom_tol         !< On-plane geometric tolerance (default 1e-6)

    integer, parameter :: CURVE_DEGREE = 3
    integer, parameter :: MAX_RESULTS  = 4096
    integer, parameter :: MAX_SEGMENTS = 8192

    real(rk) :: tol, gtol, dup_tol_u, dup_tol_v
    integer  :: max_iter, num_sub, edge_sub_u, edge_sub_v
    integer  :: nu, nv, i, j, k, num_found, alloc_stat, num_segments, num_ordered, num_fit
    integer  :: new_node
    real(rk) :: f00, f10, f01, f11, f0m, f1m, fm0, fm1, fc
    real(rk) :: f_du_mid, f_dv_mid, grad_span, max_corner_abs
    real(rk) :: u_i, u_left, u_mid, u_right, v_j, v_bottom, v_mid, v_top
    logical  :: is_same_sign, is_suspicious
    real(rk), allocatable :: f_grid(:,:)
    real(rk), allocatable :: u_grid(:), v_grid(:)
    real(rk) :: u_buf(MAX_RESULTS), v_buf(MAX_RESULTS)
    real(rk) :: pt_buf(3, MAX_RESULTS)
    integer  :: seg_start(MAX_SEGMENTS), seg_end(MAX_SEGMENTS)
    real(rk) :: pt(3), du_vec(3), dv_vec(3)
    logical  :: is_dup
    integer  :: order_idx(MAX_RESULTS)
    real(rk), allocatable :: ordered_pts(:,:), ordered_u(:), ordered_v(:)
    real(rk), allocatable :: fit_pts(:,:), fit_u(:), fit_v(:)

    type(b_spline_curve)  :: edge_curve
    real(rk), allocatable :: bnd_pts(:,:), bnd_par(:), bnd_uv(:,:)
    integer               :: ib, edge
    integer               :: bnd_status, bnd_n
    real(rk)              :: u_seed, v_seed
    real(rk)              :: p_normal(3), p_ref(3)

    tol      = 1.0e-10_rk
    gtol     = 1.0e-6_rk
    max_iter = 50
    num_sub  = 40

    if (present(tolerance))        tol      = tolerance
    if (present(max_iterations))   max_iter = max_iterations
    if (present(num_subdivisions)) num_sub  = num_subdivisions
    if (present(geom_tol))         gtol     = geom_tol

    if (present(n_intersect)) n_intersect = 0
    status       = 0
    num_found    = 0
    num_segments = 0

    call estimate_surface_plane_subdivisions(surface, num_sub, gtol, nu, nv, edge_sub_u, edge_sub_v)

    dup_tol_u = 2.0_rk / real(nu, rk)
    dup_tol_v = 2.0_rk / real(nv, rk)

    p_normal = plane%normal()
    p_ref    = plane%reference_point()

    call build_surface_plane_parameter_grid(surface, 'u', nu, u_grid)
    call build_surface_plane_parameter_grid(surface, 'v', nv, v_grid)

    allocate(f_grid(0:nu, 0:nv), stat=alloc_stat)

    !$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC) DEFAULT(NONE) &
    !$OMP   PRIVATE(i, j, u_i, v_j, pt) SHARED(nu, nv, u_grid, v_grid, surface, p_normal, p_ref, f_grid)
    do j = 0, nv
      v_j = v_grid(j)
      do i = 0, nu
        u_i = u_grid(i)
        pt          = surface%evaluate(u_i, v_j)
        f_grid(i,j) = dot_product(p_normal, pt - p_ref)
      end do
    end do
    !$OMP END PARALLEL DO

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

        is_same_sign = (f00 > 0.0_rk .and. f10 > 0.0_rk .and. f01 > 0.0_rk .and. f11 > 0.0_rk) .or. &
                       (f00 < 0.0_rk .and. f10 < 0.0_rk .and. f01 < 0.0_rk .and. f11 < 0.0_rk)

        if (num_found >= MAX_RESULTS .or. num_segments >= MAX_SEGMENTS) exit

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

            call process_surface_plane_cell(surface, p_normal, p_ref, u_left, u_mid, v_bottom, v_mid, &
                                            f00, fm0, f0m, fc, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                            u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                            MAX_SEGMENTS, num_segments)
            call process_surface_plane_cell(surface, p_normal, p_ref, u_mid, u_right, v_bottom, v_mid, &
                                            fm0, f10, fc, f1m, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                            u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                            MAX_SEGMENTS, num_segments)
            call process_surface_plane_cell(surface, p_normal, p_ref, u_left, u_mid, v_mid, v_top, &
                                            f0m, fc, f01, fm1, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                            u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                            MAX_SEGMENTS, num_segments)
            call process_surface_plane_cell(surface, p_normal, p_ref, u_mid, u_right, v_mid, v_top, &
                                            fc, f1m, fm1, f11, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                            u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                            MAX_SEGMENTS, num_segments)
          end if
        else
          call process_surface_plane_cell(surface, p_normal, p_ref, u_left, u_right, v_bottom, v_top, &
                                          f00, f10, f01, f11, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                          u_buf, v_buf, pt_buf, MAX_RESULTS, num_found, seg_start, seg_end, &
                                          MAX_SEGMENTS, num_segments)
        end if
      end do
      if (num_found >= MAX_RESULTS .or. num_segments >= MAX_SEGMENTS) exit
    end do

    deallocate(f_grid)

    do edge = 1, 4
      select case (edge)
        case (1) ; edge_curve = surface%extract_curve(0.0_rk, 'v')
        case (2) ; edge_curve = surface%extract_curve(1.0_rk, 'v')
        case (3) ; edge_curve = surface%extract_curve(0.0_rk, 'u')
        case (4) ; edge_curve = surface%extract_curve(1.0_rk, 'u')
      end select

      call intersect_curve_plane(edge_curve, plane, bnd_pts, bnd_par, bnd_uv, &
                                 bnd_n, bnd_status, tolerance=tol, &
                                 max_iterations=max_iter, &
                                 num_subdivisions=merge(edge_sub_u, edge_sub_v, edge <= 2), &
                                 geom_tol=gtol)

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
            case (4)
              u_seed = 1.0_rk
              v_seed = bnd_par(ib)
          end select

          select case (edge)
            case (1, 2)
              u_seed = (u_seed - surface%knot_vector%u(1)) / &
                       (surface%knot_vector%u(size(surface%knot_vector%u)) - surface%knot_vector%u(1))
            case (3, 4)
              v_seed = (v_seed - surface%knot_vector%v(1)) / &
                       (surface%knot_vector%v(size(surface%knot_vector%v)) - surface%knot_vector%v(1))
          end select

          u_seed = max(0.0_rk, min(1.0_rk, u_seed))
          v_seed = max(0.0_rk, min(1.0_rk, v_seed))

          pt = surface%evaluate(u_seed, v_seed)
          is_dup = .false.
          do k = 1, num_found
            if (sqrt((u_seed - u_buf(k))**2 / dup_tol_u**2 + &
                     (v_seed - v_buf(k))**2 / dup_tol_v**2) < 1.0_rk) then
              u_buf(k)      = u_seed
              v_buf(k)      = v_seed
              pt_buf(:, k)  = pt
              is_dup = .true.
              exit
            end if
          end do
          if (is_dup) cycle
          if (num_found >= MAX_RESULTS) exit

          num_found = num_found + 1
          u_buf(num_found)     = u_seed
          v_buf(num_found)     = v_seed
          pt_buf(:, num_found) = pt
          new_node = num_found
          call connect_surface_plane_boundary_node(new_node, num_found, u_buf, v_buf, dup_tol_u, dup_tol_v, &
                                                   seg_start, seg_end, MAX_SEGMENTS, num_segments)
        end do
      end if

      if (allocated(bnd_pts)) deallocate(bnd_pts)
      if (allocated(bnd_par)) deallocate(bnd_par)
      if (allocated(bnd_uv))  deallocate(bnd_uv)
      if (num_found >= MAX_RESULTS) exit
    end do

    if (allocated(u_grid)) deallocate(u_grid)
    if (allocated(v_grid)) deallocate(v_grid)

    if (num_found < 2) then
      if (present(n_intersect)) n_intersect = num_found
      status = 1
      if (present(points)) then
        allocate(points(3, num_found), stat=alloc_stat)
        if (num_found == 1) points(:, 1) = pt_buf(:, 1)
      end if
      if (present(par_surface)) then
        allocate(par_surface(2, num_found), stat=alloc_stat)
        if (num_found == 1) then
          par_surface(1, 1) = u_buf(1)
          par_surface(2, 1) = v_buf(1)
        end if
      end if
      return
    end if

    order_idx = 0

    call order_surface_plane_nodes_by_segments(num_found, num_segments, &
                                               seg_start(1:num_segments), seg_end(1:num_segments), &
                                               order_idx, num_ordered)

    if (present(n_intersect)) n_intersect = num_ordered

    if (num_ordered < 2) then
      status = 1
      if (present(points)) then
        allocate(points(3, max(0, num_ordered)), stat=alloc_stat)
        if (num_ordered == 1) points(:, 1) = pt_buf(:, order_idx(1))
      end if
      if (present(par_surface)) then
        allocate(par_surface(2, max(0, num_ordered)), stat=alloc_stat)
        if (num_ordered == 1) then
          par_surface(1, 1) = u_buf(order_idx(1))
          par_surface(2, 1) = v_buf(order_idx(1))
        end if
      end if
      return
    end if

    allocate(ordered_pts(3, num_ordered), stat=alloc_stat)
    allocate(ordered_u(num_ordered),      stat=alloc_stat)
    allocate(ordered_v(num_ordered),      stat=alloc_stat)
    do j = 1, num_ordered
      ordered_pts(:, j) = pt_buf(:,   order_idx(j))
      ordered_u(j)      = u_buf(order_idx(j))
      ordered_v(j)      = v_buf(order_idx(j))
    end do

    call densify_surface_plane_fit_points(surface, p_normal, p_ref, tol, gtol, max_iter, dup_tol_u, dup_tol_v, &
                                          ordered_pts, ordered_u, ordered_v, num_ordered, fit_pts, fit_u, fit_v, num_fit)

    if (present(n_intersect)) n_intersect = num_fit

    call inter_curve%create(min(CURVE_DEGREE, num_fit - 1), fit_pts, method='chord_length')

    status = 0

    if (present(points)) then
      allocate(points(3, num_fit), stat=alloc_stat)
      points = fit_pts
    end if
    if (present(par_surface)) then
      allocate(par_surface(2, num_fit), stat=alloc_stat)
      par_surface(1, :) = fit_u
      par_surface(2, :) = fit_v
    end if

    deallocate(ordered_pts, ordered_u, ordered_v, fit_pts, fit_u, fit_v)

  end subroutine intersect_surface_plane_old

end module FLIES_core_inters_sp_old
