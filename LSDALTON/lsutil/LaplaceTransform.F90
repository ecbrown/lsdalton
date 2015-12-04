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
       do ax = N_occ + 1, N_tot
          do jx = 1, N_occ
             eps_aij = (eps(ax) - eps(ix) - eps(jx))
             do bx = N_occ + 1, N_tot
                x(s) = eps_aij + eps(bx)
                s = s+1
             end do
          end do
       end do
    end do

    ! write (*,*) ''
    ! write (*,*) '=================================================='
    ! write (*,*) 'debug: LaplaceTransform.F90'
    ! write (*,*) 'xmin/xmax', xmin, xmax
    ! write (*,*) 'omega', omega
    ! write (*,*) 'N', N_tot, N_virt, N_occ, nlines, nocc, nvirt, xsize
    call alternate_wt(w, t, omega, eps, N_tot, N_occ, N_virt, iterations, x, xsize)
    call q_error(lsq_q1, lsq_q2, w, t, omega, x, xsize)
    w_out(:) = w(:)
    t_out(:) = -t(:)              ! Flip sign due to Thomas' convention
    ! write (*,*) 'q_final', lsq_q1, lsq_q2
    ! write (*,*) 'w_final', w
    ! write (*,*) 't_final', t
    ! write (*,*) '=================================================='
    ! write (*,*) ''

  end subroutine get_laplace_quadrature_points


  ! ============================================================================ !
  ! exponets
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
  ! Get w for a given set of t
  ! ========================================================================== !
  subroutine get_w_given_t(w, t, omega, eps, N_tot, N_occ, N_virt, x, xsize)
    implicit none

    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    integer, intent(in) :: xsize
    real(realk), intent(in) :: t(omega)
    real(realk), intent(in) :: eps(N_tot)
    real(realk), intent(in) :: x(xsize)
    real(realk), intent(inout) :: w(omega)

    integer :: l, m, info0, info1, s
    real(realk) :: g, x0, gl
    real(realk) :: work(5*omega)
    real(realk) :: gradient(omega), eigvals(omega), tmp(omega)
    real(realk) :: hessian(omega, omega), U(omega, omega)
    real(realk), parameter :: epsilon = 1.0e-12_realk

    gl = 0.0E0_realk
    do l = 1, omega
       gradient(l) = 2.0E0_realk*sum(exp(-t(l)*x)/x)
       eigvals(l) = 0
       do m = l, omega
          hessian(l, m) = 2.0E0_realk*sum(exp(-x*(t(l) + t(m))))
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
          x0 = 1./x0
       else
          x0 = 0
       end if
       tmp(l) = tmp(l)*x0
    end do

    w = -matmul(U, tmp)

  end subroutine get_w_given_t


  ! ========================================================================== !
  ! Get t for a given set of w
  ! ========================================================================== !
  subroutine get_t_given_w(w, t_out, t_in, omega, eps, N_tot, N_occ, N_virt, x)
    implicit none

    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    real(realk), intent(in) :: w(omega)
    real(realk), intent(in) :: t_in(omega)
    real(realk), intent(in) :: eps(N_tot)
    real(realk), intent(in) :: x(N_occ**2*N_virt**2)
    real(realk), intent(inout) :: t_out(omega)

    integer :: k, l, m, info0, info1, itr
    real(realk) :: h_lm, x0
    real(realk) :: work(5*omega)
    real(realk) :: diff_y_fx(N_occ**2*N_virt**2)
    real(realk) :: gradient(omega), eigvals(omega), k1(omega), k2(omega)
    real(realk) :: t(omega), t_old(omega), delta(omega)
    real(realk) :: hessian(omega, omega), U(omega, omega), eig_inv(omega, omega)
    real(realk), parameter :: tolerance = 1.0e-006_realk
    real(realk), parameter :: tolerance2 = 1.0e-002_realk
    integer, parameter :: maxitr = 128
    logical :: converged_p

    t_old(:) = t_in(:)
    t(:) = t_in(:)
    converged_p = .false.
    itr = 0
    do while ((.not. converged_p) .and. (itr <= maxitr))
       ! write (*,*) '********************************************************************************'
       diff_y_fx(:) = 1./x
       do k = 1, omega
          diff_y_fx(:) = diff_y_fx(:) - w(k)*exp(-t_old(k)*x(:)) !THIS IS THE PROBLEM!
       end do
       do l = 1, omega
          gradient(l) = -2.0E0_realk*sum((x*w(l)*exp(-t_old(l)*x))*diff_y_fx)
          do m = l, omega
             if (l == m) then
                h_lm = 2.0E0_realk*sum(x(:)**2*(w(l)**2*exp(-2*(t(l))*x(:)) + w(l)*exp(-t(l)*x(:))*diff_y_fx(:)))
             else
                h_lm = 2.0E0_realk*sum(x(:)**2*(w(l)*w(m)*exp(-(t(l) + t(m))*x(:))))
             end if
             hessian(l, m) = h_lm
             hessian(m, l) = h_lm
          end do
       end do
       info0 = 0
       info1 = 5*omega
       U(:, :) = Hessian(:, :)

       call dsyev('v', 'u', omega, U, omega, eigvals, work, info1, info0)
       ! write (*,*) 'gradient', gradient
       ! write (*,*) 'hessian', hessian
       k1 = matmul(gradient, U)
       ! write (*,*) 'k1', k1
       eig_inv(:, :) = 0.
       do k = 1, omega
          x0 = eigvals(k)
          if (abs(x0) > tolerance) then
             x0 = 1/x0
          else
             x0 = 0
          end if
          eig_inv(k, k) = x0
       end do
       ! write (*,*) 'eig_inv', eig_inv
       k2(:) = 0.
       k2 = matmul(k1, eig_inv)
       ! write (*,*) 'k2', k2
       delta(:) = 0.
       delta = matmul(U, k2)
       ! write (*,*) 'delta', delta
       t(:) = t_old(:) + delta(:)
       ! write (*,*) 't', t
       if (sum(delta(:)**2) < tolerance2) then
          converged_p = .true.
       end if
       do k = 1, omega
          if (t(k) < 0.0E0_realk) then
             converged_p = .true.
          else
             t_old(:) = t(:)
             itr = itr +1
          end if
       end do
    end do
    t_out(:) = t_old(:)

  end subroutine get_t_given_w


  ! ========================================================================== !
  ! Iterative optimization of w and t
  ! ========================================================================== !
  subroutine alternate_wt(w_out, t_out, omega, eps, N_tot, N_occ, N_virt, iterations, x, xsize)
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

    integer :: itr, s, ix, jx, ax, bx
    integer, parameter :: maxitr = 512
    real(realk) :: w_err, t_err, xmin, xmax, q1_old, q2_old, q1, q2
    real(realk), parameter :: tolerance = 1.0e-006
    real(realk), parameter :: hard_tolerance = 1.0e-005
    real(realk) :: w_new(omega), t_new(omega), w_old(omega), t_old(omega)
    logical :: converged_p

    converged_p = .false.
    xmin = 2.0E0_realk*(eps(N_occ+1) - eps(N_occ))
    xmax = 2.0E0_realk*(eps(N_tot) - eps(1))

    call exponents(t_old, omega, xmin, xmax)
    ! write (*,*) 'alternate_wt t(0)', t_old
    call get_w_given_t(w_old, t_old, omega, eps, N_tot, N_occ, N_virt, x, xsize)
    ! write (*,*) 'alternate_wt w(0)', w_old
    call q_error(q1_old, q2_old, w_old, t_old, omega, x, xsize)
    ! write (*,*) 'q1, q2', q1_old, q2_old
    w_out(:) = w_old(:)
    t_out(:) = t_old(:)
    if ((q1_old > hard_tolerance) .or.(q2_old > hard_tolerance)) then
       itr = 1
       do while ((itr < maxitr) .and. (.not. converged_p))
          call get_t_given_w(w_old, t_new, t_old, omega, eps, N_tot, N_occ, N_virt, x)
          call get_w_given_t(w_new, t_new, omega, eps, N_tot, N_occ, N_virt, x, xsize)
          call q_error(q1, q2, w_new, t_new, omega, x, xsize)
          ! write (*,*) 'alternate_wt itr', itr
          ! write (*,*) 'alternate_wt w(i)', t_new
          ! write (*,*) 'alternate_wt t(i)', w_new
          ! write (*,*) 'q1, q2', q1, q2
          w_err = sum((w_old(:) - w_new(:))**2)
          t_err = sum((t_old(:) - t_new(:))**2)
          if ((w_err < tolerance) .or. (t_err < tolerance)) then
             converged_p = .true.
             ! write (*,*) 'converged!', itr
             ! write (*,*) 'alternate_wt w(n)', t_new
             ! write (*,*) 'alternate_wt t(n)', w_new
             ! write (*,*) 'q1, q2', q1, q2
             iterations = itr
          end if
          w_old(:) = w_new(:)
          t_old(:) = t_new(:)
          itr = itr + 1
       end do
       iterations = itr
       if ((q1 < q1_old) .or. (q2 < q2_old)) then
          w_out(:) = w_old(:)
          t_out(:) = t_old(:)
       end if
    end if

  end subroutine alternate_wt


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
