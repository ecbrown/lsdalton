!> @file
!> contains the main routines to calculate laplace quadrature point
!> \author Jon Austad
!> \date 2015
MODULE LaplaceTransformMOD
  use precision
  public :: get_laplace_quadrature_points

  private

contains
  !> \brief main routine to calculate laplace quadrature point
  !> \author Jon Austad
  !> \date 2015-10-06
  !> \param eps The list of orbital energies
  !> \param nlines number of orbital energies
  !> \param omega The desired number of laplace quadrature point
  !> \param nel number of electrons
  !> \param t The laplace quadrature point exponents
  !> \param w The laplace quadrature weights
  subroutine get_laplace_quadrature_points(eps, nlines, omega, nocc, nvirt, w_out, t_out)
    implicit none
    integer, intent(in) :: nlines
    integer, intent(in) :: omega
    ! integer, parameter :: omega = omega_in !Hack, remove!
    integer, intent(in) :: nocc
    integer, intent(in) :: nvirt
    real(realk), intent(in) :: eps(nlines)
    real(realk), intent(inout) :: t_out(omega), w_out(omega)

    !local variables
    integer :: ix, jx, ax, bx, s, N_tot, N_virt, N_occ, alpha, iterations
    integer :: xsize
    integer, parameter :: xsize_max = 262144 !Is this reasonable?
    real(realk) :: x(nocc**2*nvirt**2)      !Fix this allocation
    real(realk) :: x_reduced(xsize_max)     !Should this be allocated anyway or only if used?
    real(realk) :: xmin, xmax, lsq_q1, lsq_q2, eps_aij, step
    real(realk) :: t(omega), w(omega)
    N_tot = nlines
    N_occ = nocc
    N_virt = nvirt
    xsize = nocc**2*nvirt**2
    ! write (*,*) 'xsize', xsize
    xmin = 2.0E0_realk*(eps(N_occ+1) - eps(N_occ))
    xmax = 2.0E0_realk*(eps(N_tot) - eps(1))
    ! xmin = 1.0E0_realk
    ! xmax = 1.9E0_realk
    ! write (*,*) 1/xmin, 1/xmax
    if (xsize > xsize_max) then
       ! write (*,*) 'OLD'
       s = 1
       do ix = 1, N_occ
          do jx = 1, N_occ
             do ax = N_occ + 1, N_tot
                eps_aij = (eps(ax) - eps(ix) - eps(jx))
                do bx = N_occ + 1, N_tot
                   x(s) = eps_aij + eps(bx)
                   s = s+1
                end do
             end do
          end do
       end do
       ! write (*,*) 'x', x
       ! stop

       call alternate(w, t, omega, iterations, xmin, xmax, x, xsize)
       call q_error(lsq_q1, lsq_q2, w, t, omega, x, xsize)
    else
       ! write (*,*) 'NEW'
       ! check for fenceposts!
       step = (xmax - xmin)/(xsize_max-1)
       x_reduced(1) = xmin
       x_reduced(xsize_max) = xmax
       ! write (*,*) 1, xmin
       do s = 1, xsize_max-2
          x_reduced(s+1) = (xmin + s*step)
          ! write (*,*) s+1, xmin + s*step
       end do
       ! write (*,*) xsize_max, xmax
       ! write (*,*) 'x', x_reduced
       ! stop
       call alternate(w, t, omega, iterations, xmin, xmax, x_reduced, xsize_max)
       call q_error(lsq_q1, lsq_q2, w, t, omega, x_reduced, xsize_max)
    end if
    w_out(:) =  w(:)
    t_out(:) = -t(:)              ! Flip sign due to Thomas' convention

  end subroutine get_laplace_quadrature_points


  ! ============================================================================ !
  ! exponents
  ! ============================================================================ !
  subroutine exponents(t, omega, xmin, xmax)
    implicit none

    integer, intent(in) :: omega
    real(realk), intent(in) :: xmin
    real(realk), intent(in) :: xmax
    real(realk), intent(inout) :: t(omega)

    integer :: ix
    integer :: step(omega)
    real(realk) :: tmin, tmax, lt0, ltn, ltincr

    do ix = 1, omega
       step(ix) = ix-1
    end do

    tmin = 1.0E0_realk/xmax
    tmax = 1.0E0_realk/xmin
    lt0 = -log(xmin)
    ltn = -log(xmax)
    ltincr = (lt0 - ltn)/(omega - 1.0E0_realk - (omega/3))
    t(:) = exp(ltn + (step(:))*ltincr)
  end subroutine exponents


  ! ========================================================================== !
  ! Iterative optimization of w and t
  ! ========================================================================== !
  subroutine alternate(w_out, t_out, omega, iterations, xmin, xmax, x, xsize)
    implicit none

    integer, intent(in) :: omega
    integer, intent(in) :: xsize
    integer, intent(inout) :: iterations
    real(realk), intent(in) :: xmin, xmax
    real(realk), intent(in) :: x(xsize)
    real(realk), intent(inout) :: w_out(omega)
    real(realk), intent(inout) :: t_out(omega)

    integer :: itr, s, ix, jx, ax, bx, alpha
    integer, parameter :: maxitr = 512
    real(realk) :: w_err, t_err, q1_old, q2_old, q1, q2
    real(realk), parameter :: tolerance = 1.0e-008_realk
    real(realk), parameter :: hard_tolerance = 1.0e-004
    real(realk), parameter :: minsum_w = 1.0e-3_realk
    real(realk) :: w_new(omega), t_new(omega), w_old(omega), t_old(omega), w_storage(omega), t_storage(omega)
    logical :: kosher_p, converged_p

    call exponents(t_old, omega, xmin, xmax)
    call get_w0(w_old, t_old, omega, x, xsize)
    call q_error(q1_old, q2_old, w_old, t_old, omega, x, xsize)
    w_out(:) = w_old(:)
    t_out(:) = t_old(:)
    w_storage(:) = w_old(:)
    t_storage(:) = t_old(:)
    if (q1_old > hard_tolerance) then
       itr = 1
       converged_p = .false.
       kosher_p = .true.
       do while (itr <= maxitr .and. kosher_p .and. .not. converged_p)!((itr <= maxitr) .and. (kosher_p) .and (.not. converged_p))
          call get_t_given_w(w_old, t_new, t_old, omega, x, xsize)
          call get_w0(w_new, t_new, omega, x, xsize)
          call q_error(q1, q2, w_new, t_new, omega, x, xsize)
          do alpha = 1, omega
             if (w_new(alpha) /= w_new(alpha) .or. t_new(alpha) /= t_new(alpha)) then
                kosher_p = .false.
             end if
          end do
          if (kosher_p) then
             w_err = sum((w_old(:) - w_new(:))**2)/omega
             t_err = sum((t_old(:) - t_new(:))**2)/omega
             if (sqrt(sum(w_new(:)**2))/omega < minsum_w) then
                kosher_p = .false.
             else if ((w_err < tolerance) .or. (t_err < tolerance)) then
                converged_p = .true.
             else
                itr = itr + 1
             end if
             w_old(:) = w_new(:)
             t_old(:) = t_new(:)
          end if
       end do
       iterations = itr
       if (.not. kosher_p) then
          w_out(:) = w_storage(:)
          t_out(:) = t_storage(:)
       else if (converged_p) then
          if ((q1 < q1_old) .or. (q2 < q2_old)) then
             w_out(:) = w_old(:)
             t_out(:) = t_old(:)
          else
             w_out(:) = w_storage(:)
             t_out(:) = t_storage(:)
          end if
       else
          if ((q1 < q1_old) .or. (q2 < q2_old)) then
             w_out(:) = w_old(:)
             t_out(:) = t_old(:)
          else
             w_out(:) = w_storage(:)
             t_out(:) = t_storage(:)
          end if
       end if
    else
       w_out(:) = w_storage(:)
       t_out(:) = t_storage(:)
       iterations = 0
    end if
  end subroutine alternate


  ! ========================================================================== !
  ! Get w0
  ! ========================================================================== !
  subroutine get_w0(w, t, omega, x, xsize)
    implicit none

    ! This subroutine calculates first approximations to weigths.
    ! It does not require the existence of previous weigths.
    ! seems legit

    integer, intent(in) :: omega
    integer, intent(in) :: xsize
    real(realk), intent(in) :: t(omega)
    real(realk), intent(in) :: x(xsize)
    real(realk), intent(inout) :: w(omega)

    integer :: k, l, m, info0, info1, s
    real(realk) :: x0
    real(realk) :: work(5*omega)
    real(realk) :: gradient(omega), eigvals(omega), tmp(omega), g(xsize)
    real(realk) :: hessian(omega, omega), U(omega, omega)
    real(realk), parameter :: epsilon = 1.0e-006_realk
    logical :: kosher_input_p

    kosher_input_p = .true.

    do k = 1, omega
       if (t(k) /= t(k)) then
          kosher_input_p = .false.
       end if
    end do

    if (kosher_input_p) then
       work(:) = 0.0E0_realk
       g(:) = x(:)**2

       do l = 1, omega
          gradient(l) = 2.0E0_realk*sum(g(:)*exp(-t(l)*x(:))/x(:))
          eigvals(l) = 0.0E0_realk
          do m = l, omega
             hessian(l, m) = 2.0E0_realk*sum(g(:)*exp(-x*(t(l) + t(m))))
             hessian(m, l) = hessian(l, m)
          end do
       end do
       info0 = 0
       info1 = 5*omega
       U(:, :) = Hessian(:, :)

       call dsyev('v', 'u', omega, U, omega, eigvals, work, info1, info0)
       tmp = matmul(-gradient, U)
       do l = 1, omega
          x0 = eigvals(l)
          if (abs(x0) > epsilon) then
             x0 = 1.0E0_realk/x0
          else
             x0 = 0
          end if
          tmp(l) = tmp(l)*x0
       end do

       w = -matmul(U, tmp)
    end if
  end subroutine get_w0


  ! ========================================================================== !
  ! Get t for a given set of w
  ! ========================================================================== !
  subroutine get_t_given_w(w, t_out, t_in, omega, x, xsize)
    implicit none

    integer, intent(in) :: omega
    integer, intent(in) :: xsize
    real(realk), intent(in) :: w(omega)
    real(realk), intent(in) :: t_in(omega)
    real(realk), intent(in) :: x(xsize)
    real(realk), intent(inout) :: t_out(omega)

    integer :: k, l, m, info0, info1, itr
    real(realk) :: h_lm, x0, q1, q2, q1_prev, q2_prev
    real(realk) :: work(5*omega)
    real(realk) :: diff_y_fx(xsize), g(xsize)
    real(realk) :: gradient(omega), eigvals(omega), k1(omega), k2(omega)
    real(realk) :: t(omega), delta(omega), t_tmp(omega)
    real(realk) :: hessian(omega, omega), U(omega, omega), eig_inv(omega, omega)
    real(realk), parameter :: tolerance = 1.0e-008_realk
    real(realk), parameter :: tolerance2 = 1.0e-004_realk
    integer, parameter :: maxitr = 512
    logical :: converged_p, kosher_input_p

    kosher_input_p = .true.
    t(:) = t_in(:)
    itr = 1
    converged_p = .false.
    q1_prev = 2.0E9_realk
    q2_prev = 2.0E9_realk

    do while ((.not. converged_p) .and. (itr < maxitr) .and. (kosher_input_p))
       do k = 1, omega
          if (t(k) /= t(k)) then
             kosher_input_p = .false.
          end if
       end do

       do k = 1, xsize
          diff_y_fx(k) = 1.0E0_realk/x(k)
       enddo
       do k = 1, omega
          diff_y_fx(:) = diff_y_fx(:) - w(k)*exp(-t(k)*x(:))
       end do
       do l = 1, omega
          ! g(xs) may be: 1 or xs^2

          ! if g(xs) = 1 then
          ! gradient(l) = -2.0E0_realk*sum((x(:)*w(l)*exp(-t(l)*x(:)))*diff_y_fx)

          ! else if g(xs) = xs**2 then
          gradient(l) = -2.0E0_realk*sum((x(:)**3*w(l)*exp(-t(l)*x(:)))*diff_y_fx)
          if (gradient(l) /= gradient(l)) then
             kosher_input_p = .false.
          end if
          do m = l, omega
             ! g(xs) = 1 or xs**2 here as well
             ! (The latter definition is active her too)
             if (l == m) then
                ! h_lm = 2.0E0_realk*sum(x(:)**2*(w(l)**2*exp(-2*(t(l))*x(:)) + w(l)*exp(-t(l)*x(:))*diff_y_fx(:)))
                h_lm = 2.0E0_realk*sum(x(:)**4*(w(l)**2*exp(-2*(t(l))*x(:)) + w(l)*exp(-t(l)*x(:))*diff_y_fx(:)))
             else
                ! h_lm = 2.0E0_realk*sum(x(:)**2*(w(l)*w(m)*exp(-(t(l) + t(m))*x(:))))
                h_lm = 2.0E0_realk*sum(x(:)**4*(w(l)*w(m)*exp(-(t(l) + t(m))*x(:))))
             end if
             if (h_lm /= h_lm) then
                kosher_input_p = .false.
             end if
             hessian(l, m) = h_lm
             hessian(m, l) = h_lm
          end do
       end do
       if (kosher_input_p) then
          info0 = 0
          info1 = 5*omega
          U(:, :) = Hessian(:, :)

          call dsyev('v', 'u', omega, U, omega, eigvals, work, info1, info0)
          k1 = matmul(gradient, U)
          eig_inv(:, :) = 0.0E0_realk

          do k = 1, omega
             x0 = eigvals(k)
             if (abs(x0) > tolerance) then
                x0 = 1/x0
             else
                x0 = 0
             end if
             eig_inv(k, k) = x0
          end do
          k2(:) = 0.0E0_realk
          k2 = matmul(k1, eig_inv)
          delta(:) = 0.0E0_realk
          delta = matmul(U, k2)
          if (sum(delta(:)**2) < tolerance2) then
             converged_p = .true.
          end if

          t_tmp(:) = t(:) + delta(:)
          call q_error(q1, q2, w, t_tmp, omega, x, xsize)
          if ((q1 <= q1_prev) .and. (q2 <= q2_prev)) then
             t(:) = t_tmp(:)
          else
             converged_p = .true.
          end if
          itr = itr + 1
       else
          t_out(:) = t_in(:)
       end if
    end do

    ! Final sanity check
    if (kosher_input_p) then
       t_out(:) = t(:)
    else
       t_out(:) = t_in(:)
    end if

  end subroutine get_t_given_w


  ! ============================================================================ !
  ! q_error
  ! ============================================================================ !
  subroutine q_error(lsq_q1, lsq_q2, w, t, omega, x, xsize)
    implicit none

    real(realk), intent(inout) :: lsq_q1, lsq_q2
    integer, intent(in) :: omega
    integer, intent(in) :: xsize
    real(realk), intent(in) :: t(omega)
    real(realk), intent(in) :: w(omega)
    real(realk), intent(in) :: x(xsize)
    real(realk) :: q
    integer :: s

    lsq_q1 = 0.0E0_realk
    lsq_q2 = 0.0E0_realk
    do s = 1, xsize
       q = (sum(w(:)*exp(-t(:)*x(s))) - 1./x(s))**2
       lsq_q1 = lsq_q1 + q
       lsq_q2 = lsq_q2 + q*x(s)**2
    end do
    lsq_q1 = sqrt(lsq_q1/xsize)
    lsq_q2 = sqrt(lsq_q2/xsize)

  end subroutine q_error

end MODULE LAPLACETRANSFORMMOD
