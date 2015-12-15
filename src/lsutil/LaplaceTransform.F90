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
    real(realk) :: x(nocc**2*nvirt**2)
    real(realk) :: xmin, xmax, lsq_q1, lsq_q2, eps_aij
    real(realk) :: t(omega), w(omega)

    xsize = nocc**2*nvirt**2

    N_tot = nlines
    N_occ = nocc
    N_virt = nvirt

    xmin = 2*(eps(N_occ+1) - eps(N_occ))
    xmax = 2*(eps(N_tot) - eps(1))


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

    ! write (*,*) ''
    ! write (*,*) '==============================================================================='
    ! write (*,*) '=========================    FORTRAN     ======================================'
    ! write (*,*) '==============================================================================='
    ! write (*,*) 'stop: print x'
    ! write (*,*) 'xmin/xmax', xmin, xmax, eps(N_occ), eps(N_occ+1)
    ! write (*,*) 'omega', omega
    ! write (*,*) 'Nt, Nv, No', N_tot, N_virt, N_occ, nlines, nocc, nvirt, xsize
    ! write (*,*) '--------------------------------------------------'
    call alternate(w, t, omega, eps, N_tot, N_occ, N_virt, iterations, x, xsize)
    call q_error(lsq_q1, lsq_q2, w, t, omega, x, xsize)
    ! write (*,*) '--------------------------------------------------'
    w_out(:) =  w(:)
    t_out(:) = -t(:)              ! Flip sign due to Thomas' convention
    ! write (*,*) 'q_final', lsq_q1, lsq_q2
    ! write (*,*) 'w_final', w
    ! write (*,*) 't_final', t
    ! write (*,*) '==============================================================================='
    ! write (*,*) ''
    ! write (*,*) ''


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
    t = exp(ltn + (step(:))*ltincr)
  end subroutine exponents


  ! ========================================================================== !
  ! Iterative optimization of w and t
  ! ========================================================================== !
  subroutine alternate(w_out, t_out, omega, eps, N_tot, N_occ, N_virt, iterations, x, xsize)
    implicit none

    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    integer, intent(in) :: xsize
    integer, intent(inout) :: iterations
    real(realk), intent(in) :: eps(N_tot)
    real(realk), intent(in) :: x(xsize)
    real(realk), intent(inout) :: w_out(omega)
    real(realk), intent(inout) :: t_out(omega)

    integer :: itr, s, ix, jx, ax, bx, alpha
    integer, parameter :: maxitr = 512
    real(realk) :: w_err, t_err, xmin, xmax, q1_old, q2_old, q1, q2
    real(realk), parameter :: tolerance = 1.0e-008_realk
    real(realk), parameter :: hard_tolerance = 1.0e-004_realk
    real(realk), parameter :: minsum_w = 1.0e-3_realk
    real(realk) :: w_new(omega), t_new(omega), w_old(omega), t_old(omega), w_storage(omega), t_storage(omega)
    logical :: kosher_p, converged_p

    xmin = 2.0E0_realk*(eps(N_occ+1) - eps(N_occ))
    xmax = 2.0E0_realk*(eps(N_tot) - eps(1))

    ! write (*,*) ''
    ! write (*,*) '......................................................................'
    ! write (*,*) '.....................      alternate     ..........................'
    ! write (*,*) '......................................................................'
    call exponents(t_old, omega, xmin, xmax)
    call get_w0(w_old, t_old, omega, eps, N_tot, N_occ, N_virt, x, xsize)
    call q_error(q1_old, q2_old, w_old, t_old, omega, x, xsize)
    ! write (*,*) 'alternate q(0)', q1_old, q2_old
    ! write (*,*) ''
    w_out(:) = w_old(:)
    t_out(:) = t_old(:)
    w_storage(:) = w_old(:)
    t_storage(:) = t_old(:)
    ! if ((q1_old > hard_tolerance) .or.(q2_old > hard_tolerance)) then !Is improvement necessary?
    if (q1_old > hard_tolerance) then
       ! write (*,*) 'alternate: improvement of w and t required'
       itr = 1
       converged_p = .false.
       kosher_p = .true.
       do while (itr <= maxitr .and. kosher_p .and. .not. converged_p)!((itr <= maxitr) .and. (kosher_p) .and (.not. converged_p))
          call get_t_given_w(w_old, t_new, t_old, omega, eps, N_tot, N_occ, N_virt, x, xsize)
          ! call get_w_given_t(w_new, w_old, t_new, omega, eps, N_tot, N_occ, N_virt, x, xsize)
          ! write (*,*) 'alternate w(i) - w/hessian ', w_new
          call get_w0(w_new, t_new, omega, eps, N_tot, N_occ, N_virt, x, xsize)
          ! write (*,*) 'alternate w(i) - no hessian', w_new
          call q_error(q1, q2, w_new, t_new, omega, x, xsize)
          ! write (*,*) ''
          ! write (*,*) '......................................................................'
          ! write (*,*) 'alternate itr', itr
          ! write (*,*) 'alternate t(i)', t_new
          ! write (*,*) 'alternate q(i)', q1, q2
          do alpha = 1, omega
             if (w_new(alpha) /= w_new(alpha) .or. t_new(alpha) /= t_new(alpha)) then
                kosher_p = .false.
             end if
          end do
          if (kosher_p) then
             w_err = sum((w_old(:) - w_new(:))**2)/omega
             t_err = sum((t_old(:) - t_new(:))**2)/omega
             if (sqrt(sum(w_new(:)**2))/omega < minsum_w) then
             ! write (*,*) 'alternate: w reduced to zero! Failed in', itr, 'iterations'
                kosher_p = .false.
             else if ((w_err < tolerance) .or. (t_err < tolerance)) then
             ! write (*,*) 'alternate w(n)', w_new
             ! write (*,*) 'alternate t(n)', t_new
             ! write (*,*) 'alternate q(n)', q1, q2
             ! write (*,*) 'alternate converged in', itr, 'iterations!'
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
          ! write (*,*) 'alternate (a) FAILED in', iterations, 'iterations. Returning to initial guess for w and t'
          w_out(:) = w_storage(:)
          t_out(:) = t_storage(:)
       else if (converged_p) then
          if ((q1 < q1_old) .or. (q2 < q2_old)) then
             ! write (*,*) 'alternate (b) SUCCEEDED in ', iterations, 'iterations'
             w_out(:) = w_old(:)
             t_out(:) = t_old(:)
             ! write (*,*) 'alternate t_store', t_storage
             ! write (*,*) 'alternate w_store', w_storage
             ! write (*,*) 'alternate t(n)   ', t_old
             ! write (*,*) 'alternate w(n)   ', w_old
             ! write (*,*) 'q', q1_old, q1, q2_old, q2
          else
             ! write (*,*) 'alternate (c) CONVERGED, but FAILED to improve q in ', iterations, 'iterations'
             w_out(:) = w_storage(:)
             t_out(:) = t_storage(:)
          end if
       else
          ! write (*,*) 'alternate (d) did not converge'
          if ((q1 < q1_old) .or. (q2 < q2_old)) then
             ! write (*,*) '... (1) but IMPROVED q'
             w_out(:) = w_old(:)
             t_out(:) = t_old(:)
          else
             ! write (*,*) '... (2) and DID NOT IMPROVE q'
             w_out(:) = w_storage(:)
             t_out(:) = t_storage(:)
          end if
       end if
    else
       ! write (*,*) 'alternate (e) no improvement required'
       w_out(:) = w_storage(:)
       t_out(:) = t_storage(:)
       iterations = 0
    end if
  end subroutine alternate


  ! ========================================================================== !
  ! Get w0
  ! ========================================================================== !
  subroutine get_w0(w, t, omega, eps, N_tot, N_occ, N_virt, x, xsize)
    implicit none

    ! This subroutine calculates first approximations to weigths.
    ! It does not require the existence of previous weigths.
    ! seems legit

    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    integer, intent(in) :: xsize
    real(realk), intent(in) :: t(omega)
    real(realk), intent(in) :: eps(N_tot)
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
          ! write (*,*) 'get_w0: illegal input'
       end if
    end do

    if (kosher_input_p) then
       work(:) = 0.0E0_realk
       g(:) = x(:)**2
       ! g(:) = 1.0E0_realk

       do l = 1, omega
          ! gradient(l) = 2.0E0_realk*sum(exp(-t(l)*x(:))/x(:))
          gradient(l) = 2.0E0_realk*sum(g(:)*exp(-t(l)*x(:))/x(:))
          eigvals(l) = 0.0E0_realk
          do m = l, omega
             hessian(l, m) = 2.0E0_realk*sum(g(:)*exp(-x*(t(l) + t(m))))
             hessian(m, l) = hessian(l, m)
             if (hessian(l, m) /= hessian(l, m)) then
                ! write (*,*) 'get_w0, trouble!'
                ! write (*,*) hessian
                ! write (*,*) gradient
             end if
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
       ! write (*,*) '&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&'
       ! write (*,*) '&&&&&&&&&&&&&&&&**       get_w0                 &&&&&&&&&&&&&&&&'
       ! write (*,*) '&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&'
       ! write (*,*) 'get w0 gradient', gradient
       ! write (*,*) 'get_w0 hessian'
       do l = 1, omega
          ! write (*,*) hessian(l, :)
       end do
       ! write (*,*) 'U'
       do l = 1, omega
          ! write (*,*) '[', U(l, :), '],'
       end do
       ! write (*,*) 'eigvals', eigvals
       ! write (*,*) 'tmp', tmp
       do l = 1, omega
          ! write (*,*) U(l, :)
       end do
       ! write (*,*) 'get_w0        t', t
       ! write (*,*) 'get_w0        w', w
    end if
  end subroutine get_w0


  ! ========================================================================== !
  ! Get w for a given set of t
  ! ========================================================================== !
  subroutine get_w_given_t(w, w_in, t, omega, eps, N_tot, N_occ, N_virt, x, xsize)
    implicit none

    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    integer, intent(in) :: xsize
    real(realk), intent(in) :: t(omega)
    real(realk), intent(in) :: w_in(omega)
    real(realk), intent(in) :: eps(N_tot)
    real(realk), intent(in) :: x(xsize)
    real(realk), intent(inout) :: w(omega)

    integer :: k, l, m, info0, info1, s
    real(realk) :: x0
    real(realk) :: work(5*omega)
    real(realk) :: gradient(omega), eigvals(omega), tmp(omega)
    real(realk) :: hessian(omega, omega), U(omega, omega)
    real(realk) :: diff_y_fx(xsize), g(xsize)
    real(realk), parameter :: epsilon = 1.0e-006_realk
    logical :: kosher_input_p
    kosher_input_p = .true.

    do k = 1, omega
       if (t(k) /= t(k) .or. (w_in(k) /= w_in(k))) then
          kosher_input_p = .false.
          ! write (*,*) 'get_w_given_t: illegal input'
       end if
    end do
    ! write (*,*) ''
    ! write (*,*) '&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&'
    ! write (*,*) '&&&&&&&&&&&&&&&&**       get_w_given_t          &&&&&&&&&&&&&&&&'
    ! write (*,*) '&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&'
    ! write (*,*) 'get_w_given_t w_in', w_in
    ! write (*,*) 'get_w_given_t t', t

    if (kosher_input_p) then
       diff_y_fx(:) = 1.0E0_realk/x
       do k = 1, omega
          diff_y_fx(:) = diff_y_fx(:) - w_in(k)*exp(-t(k)*x(:))
       end do
       g(:) = x(:)**2
       ! g(:) = 1.0E0_realk

       do l = 1, omega
          gradient(l) = 2.0E0_realk*sum(g(:)*exp(-t(l)*x(:))*diff_y_fx(:))
          eigvals(l) = 0.0E0_realk
          do m = l, omega
             hessian(l, m) = 2.0E0_realk*sum(g(:)*exp(-x(:)*(t(l) + t(m))))
             hessian(m, l) = hessian(l, m)
          end do
       end do
       info0 = 0
       info1 = 5*omega
       U(:, :) = Hessian(:, :)

       call dsyev('v', 'u', omega, U, omega, eigvals, work, info1, info0)
       tmp = matmul(-gradient, U)
       ! write (*,*) 'eiginv'
       do l = 1, omega
          x0 = eigvals(l)
          if (abs(x0) > epsilon) then
             x0 = 1.0E0_realk/x0
          else
             x0 = 0.0E0_realk
          end if
          ! write (*,*) x0
          tmp(l) = tmp(l)*x0
       end do

       w = matmul(U, tmp)
    end if
    ! write (*,*) ''
    ! write (*,*) '&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&'
    ! write (*,*) '&&&&&&&&&&&&&&&&**       get_w_given_t          &&&&&&&&&&&&&&&&'
    ! write (*,*) '&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&'
    ! write (*,*) 'get_w_given_t gradient', gradient
    ! write (*,*) 'hessian'
    do l = 1, omega
       ! write (*,*) hessian(l, :)
    end do
    ! write (*,*) 'U'
    do l = 1, omega
       ! write (*,*) U(l, :)
    end do
    ! write (*,*) 'x[:8]', x(:8)
    ! write (*,*) 'y-fx[:8]', diff_y_fx(1:8)
    ! write (*,*) 'get_w_given_t w', w
  end subroutine get_w_given_t


  ! ========================================================================== !
  ! Get t for a given set of w
  ! ========================================================================== !
  subroutine get_t_given_w(w, t_out, t_in, omega, eps, N_tot, N_occ, N_virt, x, xsize)
    implicit none

    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    integer, intent(in) :: xsize
    real(realk), intent(in) :: w(omega)
    real(realk), intent(in) :: t_in(omega)
    real(realk), intent(in) :: eps(N_tot)
    real(realk), intent(in) :: x(xsize)
    real(realk), intent(inout) :: t_out(omega)

    integer :: k, l, m, info0, info1, itr
    real(realk) :: h_lm, x0, q1, q2, q1_prev, q2_prev
    real(realk) :: work(5*omega)
    real(realk) :: diff_y_fx(xsize), g(xsize)
    real(realk) :: gradient(omega), eigvals(omega), k1(omega), k2(omega)
    real(realk) :: t(omega), delta(omega)
    real(realk) :: hessian(omega, omega), U(omega, omega), eig_inv(omega, omega)
    real(realk), parameter :: tolerance = 1.0e-008_realk
    real(realk), parameter :: tolerance2 = 1.0e-004_realk
    integer, parameter :: maxitr = 512
    logical :: converged_p, kosher_input_p

    kosher_input_p = .true.
    ! write (*,*) ''
    ! write (*,*) '********************************************************************************'
    ! write (*,*) '********************       get_t_given_w          ******************************'
    ! write (*,*) '********************************************************************************'
    ! write (*,*) 'w_in', w
    ! write (*,*) 't_in', t_in
    t(:) = t_in(:)
    itr = 1
    converged_p = .false.
    q1_prev = 2.0E9_realk
    q2_prev = 2.0E9_realk

    do while ((.not. converged_p) .and. (itr < maxitr) .and. (kosher_input_p))
       do k = 1, omega
          if (t(k) /= t(k)) then
             kosher_input_p = .false.
             ! write (*,*) ''
             ! write (*,*) 'get_t_given_w: illegal input, iteration', itr
             ! write (*,*) 'get_t_given_w, offending t:', t
          end if
       end do

       do k = 1, omega
          diff_y_fx(k) = 1.0E0_realk/x(k)
       enddo
       do k = 1, omega
          diff_y_fx(:) = diff_y_fx(:) - w(k)*exp(-t(k)*x(:))
       end do
       do l = 1, omega
          ! g(xs) = 1
          ! gradient(l) = -2.0E0_realk*sum((x(:)*w(l)*exp(-t(l)*x(:)))*diff_y_fx)

          ! g(xs) = xs**2
          gradient(l) = -2.0E0_realk*sum((x(:)**3*w(l)*exp(-t(l)*x(:)))*diff_y_fx)
          if (gradient(l) /= gradient(l)) then
             kosher_input_p = .false.
          end if
          do m = l, omega
             ! g(xs) = 1 or xs**2 here as well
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


          call q_error(q1, q2, w, t, omega, x, xsize)
          if ((q1 <= q1_prev) .and. (q2 <= q2_prev)) then
             t(:) = t(:) + delta(:)
          else
             converged_p = .true.  !Add refinement for incremental moves?
          end if
          ! write (*,*) ''
          ! write (*,*) 'get_t_given_w(i):', itr, q1, q2, 'delta', delta
          ! do k = 1, omega
          !    if (t(k) < 0.0E0_realk) then
          !       converged_p = .true.
          !    end if
          ! end do

          itr = itr + 1
       else
          t_out(:) = t_in(:)
          ! write (*,*) 'get_t_given_w FAILED NaN'
       end if
    end do
    ! write (*,*) 'get_t_given_w t', t
    ! write (*,*) ''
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
