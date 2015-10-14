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
  subroutine get_laplace_quadrature_points(eps, nlines, omega,nocc,nvirt,w,t)
    implicit none
    integer, intent(in) :: nlines
    integer, intent(in) :: omega
    integer, intent(in) :: nocc
    integer, intent(in) :: nvirt
    real(realk), intent(in) :: eps(nlines)
    real(realk), intent(inout) :: t(omega), w(omega)
    !local variables 
    integer :: ix, N_tot, N_virt, N_occ, j, iterations
    real(realk) :: xmin, xmax, lsq_q1, lsq_q2, prev_err, tolerance
    real(realk) :: t_new(omega), t_try(omega), w_new(omega)
    logical :: converged_p, old_p, new_p, thomas_p, erik_p, converge_p
    real(realk) :: thomas_w(10)
    real(realk) :: thomas_t(10)

    tolerance = 1.0e-008
    write (*,*) 'tolerance    ',tolerance

    do j=1,omega
       t(j) = 0.0E0_realk
       w(j) = 0.0E0_realk
       w_new(j) = 0.0E0_realk
       t_new(j) = 0.0E0_realk
       t_try(j) = 0.0E0_realk
    enddo

    thomas_w = (/0.009348E0_realk, 0.035196E0_realk, 0.107559E0_realk, &
         & 0.293035E0_realk, 0.729094E0_realk, 1.690608E0_realk, &
         & 3.709278E0_realk, 7.810243E0_realk, 16.172017E0_realk, &
         & 35.929402E0_realk/)
    thomas_t = (/-0.003431E0_realk, -0.023534E0_realk, -0.088984E0_realk, &
         & -0.275603E0_realk, -0.757121E0_realk, -1.906218E0_realk, &
         & -4.485611E0_realk, -10.008000E0_realk, -21.491075E0_realk, &
         & -45.877205E0_realk/)

    N_tot = nlines
    N_occ = nocc
    N_virt = nvirt

    xmin = 2*(eps(N_occ+1) - eps(N_occ))
    xmax = 2*(eps(N_tot) - eps(1))
    write (*,*) 'xmax, xmin', xmax, xmin

    thomas_p = .true.
    if (thomas_p) then
       thomas_t(:) = -thomas_t
       call q_error(lsq_q1, lsq_q2, thomas_w, thomas_t, omega, eps, N_tot, N_occ, N_virt)
       write (*,*) 'thomas'
       write (*,*) 'w', thomas_w
       write (*,*) 't', thomas_t
       write (*,*) 'lsq_err', lsq_q1, lsq_q2
       write (*,*) ''
    end if

    old_p = .true.
    if (old_p) then
       call exponents(t, omega, xmin, xmax)
       call weigths(w, t, omega, eps, N_tot, N_occ, N_virt)
       call q_error(lsq_q1, lsq_q2, w, t, omega, eps, N_tot, N_occ, N_virt)
       write (*,*) 'original'
       write (*,*) 'w', w
       write (*,*) 't', t
       write (*,*) 'lsq_err', lsq_q1, lsq_q2
       write (*,*) ''
    end if
    
    erik_p = .false.
    if (erik_p) then
       call erik(w_new, t_new, omega, xmin, xmax, eps, N_tot, N_occ, N_virt)
       call q_error(lsq_q1, lsq_q2, w_new, t_new, omega, eps, N_tot, N_occ, N_virt)
       write (*,*) 'erik'
       write (*,*) 'w', w_new
       write (*,*) 't', t_new
       write (*,*) 'lsq_err', lsq_q1, lsq_q2
    end if
    converge_p = .true.
    converge_p = .false.
    if (converge_p) then
       call iterate_wt(w_new, w, t_new, t, omega, xmin, xmax, eps, N_tot, N_occ, N_virt, iterations)
       write (*,*) 'iterated results, converged in', iterations, 'iterations'
       write (*,*) 'w', w
       write (*,*) 't', t
       write (*,*) 'lsq_err', lsq_q1, lsq_q2
    end if
    
    ! Flip sign due to THomas' convention
    t(:) = -t(:)
    write (*,*) 'Final values:'
    write (*,*) 'w', w
    write (*,*) 't', t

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
!    write (*,*) 'lt0   ', lt0
!    write (*,*) 'ltn   ', ltn
!    write (*,*) 'ltincr', ltincr
!    write (*,*) 'xmin', xmin
!    write (*,*) 'xmax', xmax
    t = exp(ltn + (step(1:omega))*ltincr)

  end subroutine exponents


  ! ============================================================================ !
  ! weigths
  ! ============================================================================ !
  subroutine weigths(w, t, omega, eps, N_tot, N_occ, N_virt)
    implicit none

    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    real(realk), intent(in) :: t(omega)
    real(realk), intent(in) :: eps(N_tot)
    real(realk), intent(inout) :: w(omega)

    integer :: alpha, beta, ix, jx, ax, bx,j,k
    real(realk) :: x0, x1, eps_aibj, eps_aij
    real(realk) :: work(5*omega) 
    real(realk) :: C(omega), eigvals(omega), tmp(omega)
    real(realk) :: A(omega, omega), U(omega, omega)
    real(realk), parameter :: epsilon = 1.0e-12_realk
    integer :: info0, info1, lda, n
    character :: lpck0, lpck1

    do j=1,omega
       w(j) = 0.0E0_realk
       c(j) = 0.0E0_realk
       eigvals(j) = 0.0E0_realk
    enddo
    do j=1,omega
       do k=1,omega
          A(k,j) = 0.0E0_realk
          U(k,j) = 0.0E0_realk
       enddo
    enddo
    ! 1) Get A and C
    do alpha = 1, omega
       do beta = 1, omega
          x0 = 0.0E0_realk
          x1 = 0.0E0_realk
          do ix = 1, N_occ
             do ax = N_occ+1, N_tot
                do jx = 1, N_occ
                   eps_aij = (eps(ax) - eps(ix) - eps(jx))
                   do bx = N_occ + 1, N_tot
                      eps_aibj = eps_aij + eps(bx)
                      x0 = x0 + exp(-eps_aibj*(t(alpha) + t(beta)))
                      x1 = x1 + exp(-eps_aibj*(t(beta)))/eps_aibj
                   end do
                end do
             end do
          end do
          A(alpha, beta) = x0
          if (alpha == 1) then
             C(beta) = x1
          end if
       end do
    end do
    
    ! 2) Find eigenvalues of A
    ! A = U eigvals U^+
    ! W = (U eigvals^-1 U^+) C
    ! U^+C = UC --> w = U alpha^-1 U C
    lpck0 = 'v'                   ! dsyev; jobz = v: compute eigvals and -vecs
    lpck1 = 'u'                   ! dsyev; uplo = u: store upper triangle of A
    n = omega                     ! dim(A) = (lda, n)
    lda = omega
    info0 = 0
    info1 = 5*n
    do j=1,omega
       do k=1,omega
          U(k,j) = A(k,j)
       enddo
    enddo
    call dsyev(lpck0, lpck1, n, U, lda, eigvals, work, info1, info0)

    ! 3) U*C
    tmp = matmul(C, U)

    ! 4) eigvals^-1 * tmp
    do alpha = 1, omega
       x0 = eigvals(alpha)
       ! Filter to reduce numerical instability
       if (abs(x0) > epsilon) then
          x0 = 1.0E0_realk/x0
       else
          x0 = 0.0E0_realk
       end if
       tmp(alpha) = tmp(alpha)*x0
    end do

    ! 5) w = U*tmp
    w = matmul(U, tmp)
  end subroutine weigths


  ! ============================================================================ !
  ! Get w for a given set of t
  ! ============================================================================ !
  subroutine get_w_given_t(w_new, w, t, omega, eps, N_tot, N_occ, N_virt)
    implicit none

    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    real(realk), intent(in) :: t(omega)
    real(realk), intent(in) :: w(omega)
    real(realk), intent(in) :: eps(N_tot)
    real(realk), intent(inout) :: w_new(omega)

    integer :: ix, jx, ax, bx, k, l, m, n, alpha, info, info0, info1,j
    real(realk) :: g_l, h_lm, eps_aij, eps_aibj, eps_aibj_inv, g, x0
    real(realk) :: work(5*omega)
    real(realk) :: gradient_array(omega), eigvals(omega), tmp(omega)
    real(realk) :: hessian_matrix(omega, omega), b(1, omega), U(omega, omega)
    real(realk), parameter :: epsilon = 1.0e-12_realk

    do j=1,omega
       gradient_array(j) = 0
       eigvals(j) = 0
       tmp(j) = 0
    enddo
    do j=1,omega
       do k=1,omega
          hessian_matrix(k,j) = 0
          U(k,j) = 0
       enddo
    enddo

    ! gradient
    do l = 1, omega
       g_l = 0.0E0_realk
       do ix = 1, N_occ
          do ax = N_occ + 1, N_tot
             do jx = 1, N_occ
                eps_aij = (eps(ax) - eps(ix) - eps(jx))
                do bx = N_occ + 1, N_tot
                   eps_aibj = eps_aij + eps(bx)
                   g = 1.0
                   ! Add some filtering of -t(:)*eps_aibj
                   ! g_l = g_l + g*exp(-t(l)*eps_aibj)*(sum(w(:)*exp(-t(:)*eps_aibj)) - 1/eps_aibj)
                   g_l = g_l - g*exp(-t(l)*eps_aibj)/eps_aibj
                end do
             end do
          end do
       end do
       gradient_array(l) = 2.0E0_realk*g_l
    end do

    ! Hessian
    do l = 1, omega
       do m = l, omega
          h_lm = 0.0E0_realk
          do ix = 1, N_occ
             do ax = N_occ + 1, N_tot
                do jx = 1, N_occ
                   eps_aij = (eps(ax) - eps(ix) - eps(jx))
                   do bx = N_occ + 1, N_tot
                      eps_aibj = eps_aij + eps(bx)
                      g = 1.0E0_realk
                      h_lm = h_lm + exp(-eps_aibj*(t(l) + t(m)))
                   end do
                end do
             end do
          end do
          hessian_matrix(l, m) = 2.0E0_realk*h_lm
          hessian_matrix(m, l) = 2.0E0_realk*h_lm
       end do
    end do

    ! Hw + g = 0
    ! H = U eigvals U^+
    ! w = -Hg
    ! U^+C = UC --> w = -U alpha^-1 U g
    info0 = 0
    info1 = 5*omega
    do j=1,omega
       do k=1,omega
          U(k,j) = Hessian_matrix(k,j)
       enddo
    enddo

    call dsyev('v', 'u', omega, U, omega, eigvals, work, info1, info0)
    tmp = matmul(-gradient_array, U)
    do alpha = 1, omega
       x0 = eigvals(alpha)
       if (abs(x0) > epsilon) then
          x0 = 1.0E0_realk/x0
       else
          x0 = 0.0E0_realk
       end if
       tmp(alpha) = tmp(alpha)*x0
    end do
    w_new = matmul(U, tmp)

  end subroutine get_w_given_t


  ! ============================================================================ !
  ! Get t for a given set of w
  ! ============================================================================ !
  subroutine get_t_given_w(t_new, t, w, omega, eps, N_tot, N_occ, N_virt)
    implicit none

    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    real(realk), intent(in) :: w(omega)
    real(realk), intent(in) :: t(omega)
    real(realk), intent(in) :: eps(N_tot)
    real(realk), intent(inout) :: t_new(omega)

    integer :: ix, jx, ax, bx, k, l, m, n, alpha, info, info0, info1,j
    real(realk) :: g_l, h_lm, eps_aij, eps_aibj, eps_aibj_inv, g, x0, fudge_factor
    real(realk) :: work(5*omega)
    real(realk) :: gradient_array(omega), eigvals(omega),tmp(omega), gamma(omega)
    real(realk) :: hessian_matrix(omega, omega), U(omega, omega)
    real(realk), parameter :: epsilon = 1.0e-12_realk

    do j=1,omega
       gradient_array(j) = 0.0E0_realk
       eigvals(j) = 0.0E0_realk
       tmp(j) = 0.0E0_realk
       gamma(j) = 0.0E0_realk
    enddo
    do j=1,omega
       do k=1,omega
          hessian_matrix(k,j) = 0.0E0_realk
          U(k,j) = 0.0E0_realk
       enddo
    enddo

    ! gradient
    do l = 1, omega
       g_l = 0.0E0_realk
       do ix = 1, N_occ
          do ax = N_occ + 1, N_tot
             do jx = 1, N_occ
                eps_aij = (eps(ax) - eps(ix) - eps(jx))
                do bx = N_occ + 1, N_tot
                   eps_aibj = eps_aij + eps(bx)
                   g = 1.0E0_realk
                   tmp = exp(-t*eps_aibj)
                   g_l = g_l + g*eps_aibj*w(l)*tmp(l)*(sum(tmp) - 1/eps_aibj)
                end do
             end do
          end do
       end do
       gradient_array(l) = 2.0E0_realk*g_l
    end do
    
    ! Hessian
    do l = 1, omega
       do m = l, omega
          h_lm = 0.0E0_realk
          do ix = 1, N_occ
             do ax = N_occ + 1, N_tot
                do jx = 1, N_occ
                   eps_aij = (eps(ax) - eps(ix) - eps(jx))
                   do bx = N_occ + 1, N_tot
                      eps_aibj = eps_aij + eps(bx)
                      g = 1.0E0_realk
                      tmp = exp(-t*eps_aibj)
                      x0 = g*(eps_aibj**2)*w(l)*w(m)
                      h_lm = h_lm + x0*tmp(l)*tmp(m)
                      if (l == m) then
                         h_lm = h_lm + x0*(sum(tmp) - 1/eps_aibj)
                      end if
                   end do
                end do
             end do
          end do
          hessian_matrix(l, m) = 2.0E0_realk*h_lm
          hessian_matrix(m, l) = 2.0E0_realk*h_lm
       end do
    end do
    
    ! Hw + g = 0
    ! H = U eigvals U^+
    ! w = -Hg
    ! U^+C = UC --> w = -U alpha^-1 U g
    info0 = 0
    info1 = 5*omega
    do j=1,omega
       do k=1,omega
          U(k,j) = Hessian_matrix(k,j)
       enddo
    enddo

    call dsyev('v', 'u', omega, U, omega, eigvals, work, info1, info0)
    tmp = matmul(-gradient_array, U)
    do alpha = 1, omega
       x0 = eigvals(alpha)
       if (abs(x0) > epsilon) then
          x0 = 1.0E0_realk/x0
       else
          x0 = 0.0E0_realk
       end if
       tmp(alpha) = tmp(alpha)*x0
    end do
    gamma = matmul(U, tmp)

    fudge_factor = 0.05E0_realk*minval(abs(t))
    do j=1,omega
       t_new(j) = t(j) + fudge_factor*gamma(j)
    enddo

  end subroutine get_t_given_w

  ! ============================================================================ !
  ! Eriks algorithm
  ! ============================================================================ !
  subroutine erik(w, t, omega, xmin, xmax, eps, N_tot, N_occ, N_virt)
    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    real(realk), intent(in) :: xmin, xmax
    real(realk), intent(in) :: eps(N_tot)
    real(realk), intent(inout) :: w(omega), t(omega)
    
    integer :: ix, jx,i,j
    real(realk) :: tmin, tmax, step
    real(realk) :: beta(omega), y(omega), x(omega), sigma(omega), sigma_d(omega)
    real(realk) :: f(omega,omega), f_d(omega,omega)
    
    tmin = 1./xmax
    tmax = 1./xmin
    step = (tmin - tmax)/(omega - 1)
 
    do j=1,omega
       do i=1,omega
          f(i,j) = 0.0E0_realk
          f_d(i,j) = 0.0E0_realk
       enddo
    enddo
    
    do ix = 1, omega
       y(ix) = tmin - step*(ix-1)
    end do
    do i=1,omega
       x(i) = 1.0E0_realk/y(i)
    enddo
    ! write (*,*) 'x', x
    ! write (*,*) 'y', y
    ! write (*,*) 'w', w
    ! write (*,*) 't', t
    do i=1,omega
       beta(i) = 0.0E0_realk
    enddo
    beta(1) = y(1)**3
    do i=1,omega
       w(i) = 0.0E0_realk
    enddo
    w(1) = y(1)*exp(-(y(1))**2)
    do ix = 1, omega
       do i=1,omega
          sigma(i) = 0
          sigma_d(i) = 0
       enddo
       do jx = 1, ix-1
          do i=1,omega
             sigma(i) = sigma(i) + w(jx)*exp(-beta(jx)*x(i))
             sigma_d(i) = sigma(i) + beta(jx)*w(jx)*exp(-beta(jx)*x(i))
          enddo
       end do
       do i=1,omega
          f(ix, i) = y(i) - sigma(i)
       enddo
       do i=1,omega
          f_d(ix, i) = sigma_d(i) - y(i)**2
       enddo
       beta(ix) = -f_d(ix, ix)/f(ix, ix)
       w(ix) = exp(beta(ix)*x(ix))*(y(ix) - sigma(ix))
       !    sigma = 0
       !    do jx = 1, ix-1
       !       sigma = sigma + ((-1)**(ix-jx))*w(jx)*exp(-beta(jx)*x(ix))
       !   end do
       !   beta(ix) = -y(ix)*log((1./w(ix))*(y(ix) + sigma))
       !   write(*,*) beta(ix), y(ix), sigma, 1/w(ix)
    end do
    do i=1,omega
       t(i) = beta(i)
    enddo
    ! write (*,*) 'beta', beta
    ! write (*,*) 'w', w
  end subroutine erik

  ! ============================================================================ !
  ! convergence_test
  ! ============================================================================ !
  subroutine convergence_test(converged_p, w_new, w, t_new, t, omega, tolerance)
    implicit none

    integer, intent(in) :: omega
    real(realk), intent(in) :: tolerance
    real(realk), intent(in) :: w(omega)
    real(realk), intent(in) :: t(omega)
    real(realk), intent(in) :: w_new(omega)
    real(realk), intent(in) :: t_new(omega)
    logical, intent(inout) :: converged_p

    real(realk) :: w_d(omega), t_d(omega)
    real(realk) :: w_s, t_s

    w_d = (w_new - w)**2
    t_d = (t_new - t)**2
    w_s = sum(w_d)
    t_s = sum(t_d)

    ! write (*,*) 'wd', w_d
    ! write (*,*) 'td', t_d
    ! write (*,*) 'ws', w_s
    ! write (*,*) 'ts', t_s
    if ((w_s + t_s) < tolerance) then
       converged_p = .true.
    else
       converged_p = .false.
    end if
  end subroutine convergence_test


  ! ============================================================================ !
  ! Iterative optimization of w and t
  ! ============================================================================ !
  subroutine iterate_wt(w_out, w_in, t_out, t_in, omega, xmin, xmax, eps, N_tot, N_occ, N_virt, iterations)
    implicit none

    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    integer, intent(inout) :: iterations
    real(realk), intent(in) :: xmin, xmax
    real(realk), intent(in) :: w_in(omega)
    real(realk), intent(in) :: t_in(omega)
    real(realk), intent(in) :: eps(N_tot)
    real(realk), intent(inout) :: w_out(omega)
    real(realk), intent(inout) :: t_out(omega)
    
    real(realk) :: w_new(omega), t_new(omega), w_prev(omega), t_prev(omega)
    real(realk), parameter :: tolerance = 1.0e-008
    real(realk) :: lsq_q1, lsq_q2
    logical :: converged_p
    integer :: ix,i
    integer, parameter :: maxitr = 128

    do i = 1,omega
       w_new(i) = 0.0E0_realk
       t_new(i) = 0.0E0_realk
       w_prev(i) = w_in(i)
       t_prev(i) = t_in(i)
    enddo

    ix = 1
    converged_p = .false.
    do while ((.not. converged_p) .and. (ix < maxitr))
       write (*,*) 'iteration', ix
       call get_w_given_t(w_new, w_prev, t_prev, omega, eps, N_tot, N_occ, N_virt)
       call get_t_given_w(t_new, t_prev, w_prev, omega, eps, N_tot, N_occ, N_virt)
       call q_error(lsq_q1, lsq_q2, w_new, t_new, omega, eps, N_tot, N_occ, N_virt)
       call convergence_test(converged_p, w_new, w_prev, t_new, t_prev, omega, tolerance)
       write (*,*) 'w', w_new
       write (*,*) 't', t_new
       write (*,*) 'lsq_err', lsq_q1, lsq_q2
       write (*,*) ''
       do i = 1,omega
          t_prev(i) = t_new(i)
          W_prev(i) = w_new(i)
       enddo
       ix = ix + 1
    end do
    iterations = ix
    do i = 1,omega
       w_out(i) = w_new(i)
       t_out(i) = t_new(i)
    enddo
  end subroutine iterate_wt


! ============================================================================ !
! Deciding on step for iterative t
! ============================================================================ !
subroutine step_decider(t_out, gamma, t_in, w_in, omega)
  implicit none

  integer, intent(in) :: omega
  real(realk), intent(in) :: t_in(omega)
  real(realk), intent(in) :: w_in(omega)
  real(realk), intent(in) :: gamma(omega)
  real(realk), intent(inout) :: t_out(omega)

  integer :: ix, maxitr,i
  real(realk) :: step
  real(realk) :: t(omega)

  maxitr = 128
  do i=1,omega
     t(i) = 0.0
  enddo
  step = 1.0
  do ix = 1, maxitr
     do i=1,omega
        t(i) = t_in(i) + step*gamma(i)
     enddo
     ! error(t)
     ! refine step, try again
  end do

end subroutine step_decider

! ============================================================================ !
! q_error
! ============================================================================ !
subroutine q_error(q1, q2, w, t, omega, eps, N_tot, N_occ, N_virt)
  implicit none

  real(realk), intent(inout) :: q1, q2
  integer, intent(in) :: omega
  integer, intent(in) :: N_tot
  integer, intent(in) :: N_occ
  integer, intent(in) :: N_virt
  real(realk), intent(in) :: t(omega)
  real(realk), intent(in) :: eps(N_tot)
  real(realk), intent(in) :: w(omega)

  integer :: k, ix, jx, ax, bx,i
  real(realk) :: tmp, eps_aij, eps_aibj, eps_aibj_inv

  q1 = 0.0E0_realk
  q2 = 0.0E0_realk
  do ix = 1, N_occ
     do ax = N_occ + 1, N_tot
        do jx = 1, N_occ
           eps_aij = (eps(ax) - eps(ix) - eps(jx))
           do bx = N_occ + 1, N_tot
              eps_aibj = eps_aij + eps(bx)
              eps_aibj_inv = 1.0E0_realk/eps_aibj
              tmp = (sum(w(:)*exp(-t(:)*eps_aibj)) - eps_aibj_inv)**2.0E0_realk
              q1 = q1 + tmp*eps_aibj**2.0E0_realk
              q2 = q2 + tmp
           end do
        end do
     end do
  end do
end subroutine q_error

end MODULE LAPLACETRANSFORMMOD

