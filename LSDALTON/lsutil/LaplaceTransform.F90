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
  !> \param t The laplace quadrature point exponents 
  !> \param w The laplace quadrature weights
  subroutine get_laplace_quadrature_points(eps, nlines, omega,w,t)
    implicit none
    integer, intent(in) :: nlines
    integer, intent(in) :: omega
    real(realk), intent(in) :: eps(nlines)
    real(realk), intent(inout) :: t(omega), w(omega)
    !local variables 
    integer :: ix, N_tot, N_virt, N_occ, F,j
    real(realk) :: xmin, xmax, lsq_err, prev_err, tolerance
    real(realk) :: t_new(omega), t_try(omega), w_new(omega)
    logical :: converged_p, old_p, new_p

    tolerance = 1.0e-002_realk
    write (*,*) 'tolerance    ',tolerance

    do j=1,omega
       t(j) = 0.0E0_realk
       w(j) = 0.0E0_realk
       w_new(j) = 0.0E0_realk
       t_new(j) = 0.0E0_realk
       t_try(j) = 0.0E0_realk
    enddo

    ix = 1
    do while (eps(ix) < 0.0E0_realk)
       ix = ix+1
    end do
    F = ix

    write (*,*) 'F    ', F, eps(F), nlines
    N_tot = nlines
    N_occ = F-1
    N_virt = N_tot - N_occ
    write (*,*) 'N_occ', N_occ, eps(N_occ)

    xmin = 2*(eps(N_occ+1) - eps(N_occ))
    xmax = 2*(eps(N_tot) - eps(1))

    old_p = .true.
    if (old_p) then
       call exponents(t, omega, xmin, xmax)
       call weigths(w, t, omega, eps, N_tot, N_occ, N_virt, F)
       call q_error(lsq_err, w, t, omega, eps, N_tot, N_occ, N_virt, F)
       write (*,*) ''
       write (*,*) 'original'
       write (*,*) 'w', w
       write (*,*) 't', t
       write (*,*) 'lsq_err', lsq_err
       write (*,*) ''
    end if

    new_p = .false.
    if (new_p) then
       ix = 1
       converged_p = .false.
       prev_err = 10000000.0E0_realk
       if (.not. old_p) then
          call exponents(t, omega, xmin, xmax)
       endif
       do while ((.not. converged_p) .and. (ix < 100))
          write (*,*) 'iteration', ix
          do j=1,omega
             t_try(j) = t(j)
          enddo
          call get_w_given_t(w_new, w, t, omega, eps, N_tot, N_occ, N_virt, F)
          call get_t_given_w(t_new, t_try, w, omega, eps, N_tot, N_occ, N_virt, F)
          call q_error(lsq_err, w_new, t_new, omega, eps, N_tot, N_occ, N_virt, F)
          call convergence_test(converged_p, w_new, w, t_new, t, omega, tolerance)
          write (*,*) 'w', w_new
          write (*,*) 't', t_new
          write (*,*) 'lsq_err', lsq_err
          write (*,*) ''
          if (lsq_err < prev_err) then
             do j=1,omega
                t(j) = t_new(j)
                w(j) = w_new(j)
             enddo
          end if
          ix = ix + 1
       end do
    endif
!    ix = 1
!    converged_p = .false.
!    prev_err = 10000000.0E0_realk
!    do while ((.not. converged_p) .and. (ix < 100))
!       write (*,*) 'iteration', ix
!
!       do j=1,omega
!          t_try(j) = t(j)
!       enddo
!       call get_w_given_t(w_new, w, t, omega, eps, N_tot, N_occ, N_virt, F)
!       call get_t_given_w(t_new, t_try, w, omega, eps, N_tot, N_occ, N_virt, F)
!       call q_error(lsq_err, w_new, t_new, omega, eps, N_tot, N_occ, N_virt, F)
!       call convergence_test(converged_p, w_new, w, t_new, t, omega, tolerance)
!       write (*,*) 'w', w_new
!       write (*,*) 't', t_new
!       write (*,*) 'lsq_err', lsq_err
!       write (*,*) ''
!       if (lsq_err < prev_err) then
!          do j=1,omega
!             t(j) = t_new(j)
!             w(j) = w_new(j)
!          enddo
!       end if
!       ix = ix + 1
!    end do
!    IF(ix.EQ.100)THEN
!       call lsquit('get_laplace_quadrature_points failed to converge in 100 iterations',-1)
!    ELSE
!       write (*,*) 'converged in', ix, 'iterations'
!       write (*,*) 'w', w
!       write (*,*) 't', t_new
!    ENDIF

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
    write (*,*) 'lt0   ', lt0
    write (*,*) 'ltn   ', ltn
    write (*,*) 'ltincr', ltincr
    write (*,*) 'xmin', xmin
    write (*,*) 'xmax', xmax
    t = exp(ltn + (step(1:omega))*ltincr)

  end subroutine exponents


  ! ============================================================================ !
  ! weigths
  ! ============================================================================ !
  subroutine weigths(w, t, omega, eps, N_tot, N_occ, N_virt, F)
    implicit none

    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    integer, intent(in) :: F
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
       w(j) = 0
       c(j) = 0
       eigvals(j) = 0
    enddo
    do j=1,omega
       do k=1,omega
          A(k,j) = 0
          U(k,j) = 0
       enddo
    enddo
    ! 1) Get A and C
    do alpha = 1, omega
       do beta = 1, omega
          x0 = 0.0E0_realk
          x1 = 0.0E0_realk
          do ix = 1, N_occ
             do ax = F, N_tot
                do jx = 1, N_occ
                   eps_aij = (eps(ax) - eps(ix) - eps(jx))
                   do bx = F, N_tot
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
  subroutine get_w_given_t(w_new, w, t, omega, eps, N_tot, N_occ, N_virt, F)
    implicit none

    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    integer, intent(in) :: F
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
          do ax = F, N_tot
             do jx = 1, N_occ
                eps_aij = (eps(ax) - eps(ix) - eps(jx))
                do bx = F, N_tot
                   eps_aibj = eps_aij + eps(bx)
                   g = 1.0E0_realk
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
             do ax = F, N_tot
                do jx = 1, N_occ
                   eps_aij = (eps(ax) - eps(ix) - eps(jx))
                   do bx = F, N_tot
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
  subroutine get_t_given_w(t_new, t, w, omega, eps, N_tot, N_occ, N_virt, F)
    implicit none

    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    integer, intent(in) :: F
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
       gradient_array(j) = 0
       eigvals(j) = 0
       tmp(j) = 0
       gamma(j) = 0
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
          do ax = F, N_tot
             do jx = 1, N_occ
                eps_aij = (eps(ax) - eps(ix) - eps(jx))
                do bx = F, N_tot
                   eps_aibj = eps_aij + eps(bx)
                   g = 1.0E0_realk
                   tmp = exp(-t*eps_aibj)
                   g_l = g_l + g*eps_aibj*w(l)*tmp(l)*(sum(tmp) - 1.0E0_realk/eps_aibj)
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
             do ax = F, N_tot
                do jx = 1, N_occ
                   eps_aij = (eps(ax) - eps(ix) - eps(jx))
                   do bx = F, N_tot
                      eps_aibj = eps_aij + eps(bx)
                      g = 1.0E0_realk
                      tmp = exp(-t*eps_aibj)
                      x0 = g*(eps_aibj**2.0E0_realk)*w(l)*w(m)
                      h_lm = h_lm + x0*tmp(l)*tmp(m)
                      if (l == m) then
                         h_lm = h_lm + x0*(sum(tmp) - 1.0E0_realk/eps_aibj)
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

    fudge_factor = 0.1E0_realk*minval(abs(t))
    do j=1,omega
       t_new(j) = t(j) + fudge_factor*gamma(j)
    enddo

  end subroutine get_t_given_w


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
    print*,'w_d',w_d
    print*,'t_d',t_d
    print*,'maxval(w_d)',maxval(w_d)
    print*,'maxval(t_d)',maxval(t_d)
    print*,'sum(w_d)',sum(w_d)
    print*,'sum(t_d)',sum(t_d)
    w_s = sum(w_d)/maxval(w_d)
    t_s = sum(t_d)/maxval(t_d)

    ! write (*,*) 'wd', w_d
    ! write (*,*) 'td', t_d
    ! write (*,*) 'ws', w_s
    ! write (*,*) 'ts', t_s

    write (*,*) 'w_s + t_s',w_s + t_s

    if ((w_s + t_s) < tolerance) then
       converged_p = .true.
    else
       converged_p = .false.
    end if
  end subroutine convergence_test


  ! ============================================================================ !
  ! q_error
  ! ============================================================================ !
  subroutine q_error(q, w, t, omega, eps, N_tot, N_occ, N_virt, F)
    implicit none

    real(realk), intent(inout) :: q
    integer, intent(in) :: omega
    integer, intent(in) :: N_tot
    integer, intent(in) :: N_occ
    integer, intent(in) :: N_virt
    integer, intent(in) :: F
    real(realk), intent(in) :: t(omega)
    real(realk), intent(in) :: eps(N_tot)
    real(realk), intent(in) :: w(omega)

    integer :: k, ix, jx, ax, bx
    real(realk) :: tmp, eps_aij, eps_aibj, eps_aibj_inv, g


    q = 0
    do ix = 1, N_occ
       do ax = F, N_tot
          do jx = 1, N_occ
             eps_aij = (eps(ax) - eps(ix) - eps(jx))
             do bx = F, N_tot
                eps_aibj = eps_aij + eps(bx)
                eps_aibj_inv = 1./eps_aibj
                tmp = 0.0E0_realk
                do k = 1, omega
                   tmp = tmp + w(k)*exp(-t(k)*eps_aibj)
                end do
                g = eps_aibj**2.0E0_realk
                ! g = 1.0
                q = q + g*(tmp - eps_aibj_inv)**2.0E0_realk
             end do
          end do
       end do
    end do
  end subroutine q_error

end MODULE LAPLACETRANSFORMMOD

