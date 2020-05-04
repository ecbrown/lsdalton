!> @file wannierTestModule.F90
!>Subroutines for testing s.r. connected to the Wannier scf code.
module wannier_test_module
  !#ifdef RUN_WANNIER_TESTS

  use precision
  use wannier_types
  use wannier_utils, only: wu_coortoindx, wu_indxtocoor, wu_indxtolatvec
  use wlattice_domains, only: ltdom_init, ltdom_free, ltdom_getdomain, &
       & lattice_domains_type
  use lattice_storage, only: lts_tofull, lts_print, lmatrixarrayp, &
       & lmatrixp, llmatrixp, lts_get, lts_copy, lts_load, lts_store, &
       & lts_tofull_mos, lts_init, lts_free, lts_fromfull, lts_fnorm, &
       & lts_mat_init, lts_abs_max_elm
  use matrix_module, only: matrix
  use matrix_operations, only: mat_init, mat_zero, mat_mul, mat_free, mat_daxpy,&
       & mat_print, mat_tr, mat_sqnorm2, mat_trAB, mat_copy, mat_abs_max_elm,&
       & mat_section, mat_trans, mat_assign, mat_identity
  use matrix_util, only: mat_get_isym
  use wannier_fockMO, only:  w_calc_mo_l
  use memory_handling, only: mem_alloc, mem_dealloc
  use wannier_complex_utils

  implicit none
  private
  public :: wtest_lmatrixarray_storage, wtest_print_lmatarray_stored, &
       wannier_test_mos, wannier_test_density, &
       wtest_orthonormality_wspace,  wtest_orthogonalising_potential, &
       wtest_density, wtest_density_0, wtest_fock, wtest_fullsol, &
       sanity_check_f, wtest_tofrom_full, wtest_tofrom_full_pot, &
       wtest_redundant, wtest_copy_lmatrixp, wtest_connection_between_mos, &
       wtest_fockblockdiag, wtest_orthogonalisation_kspace, &
       check_unitary_U,check_unitary_G, wtest_projocc, wtest_virtspace,&
       wtest_unitary_mat
contains

  !> @brief test if a matrix is unitary
  !> @author Elisa Rebolini
  !> @date November 2016
  !> @param[in] mat matrix to be tested
  !> @param[in] lupri Logical unit for dalton standard output.
  !> @param[in] lupri Logical print unit for error.
  subroutine wtest_unitary_mat(mat,lupri,luerr)
    type(matrix) :: mat
    integer :: lupri,luerr

    integer :: nrow,ncol
    type(matrix) :: tmp
    real(realk) :: rms, maxelm
    
    nrow = mat%nrow
    ncol = mat%ncol

    call mat_init(tmp, ncol, ncol)
    call mat_identity(tmp)
    call mat_mul(mat,mat,'T','N',1.0_realk,-1.0_realk,tmp)
    rms=sqrt(mat_sqnorm2(tmp)/(ncol*ncol))
    call mat_abs_max_elm(tmp,maxelm)
    if (rms > 1.e-10_realk .or. maxelm > 1.e-10_realk) then
       write (luerr,*) 'Deviation: RMS=',rms,' max=',maxelm
       if (rms > 1.e-8_realk .or. maxelm > 1.e-8_realk) then
          call mat_print(tmp,1,ncol,1,ncol,luerr)
       endif
    else
       write(luerr,*) 'The matrix is unitary within a threshold of 1.e-10'
       write(luerr,*) ''
    endif
    call mat_free(tmp)
    
  end subroutine wtest_unitary_mat

  !> @brief test if a matrix in lattice storage is unitary
  !> @author Elisa Rebolini
  !> @date November 2016
  !> @param[in] matG matrix to be tested in lattice storage
  !> @param[in] wconf config parameters relevant to wannier scf.
  !> @param[in] norb number of orbitals in the reference cell
  !> @param[in] lupri Logical unit for dalton standard output.
  !> @param[in] lupri Logical print unit for error. 
  subroutine check_unitary_G(matG,wconf,norb,lupri,luerr)

    type(lmatrixp), intent(in)          :: matG
    type(wannier_config), intent(in)    :: wconf
    integer, intent(in)                 :: norb,lupri,luerr

    type(lattice_domains_type)  :: dom
    type(matrix)                :: tmp
    type(matrix),pointer        :: G_pq_NL_ptr,G_pq_NM_ptr
    integer                     :: l,indx_l,m,indx_m,n,indx_n,i
    real(realk)                 :: res,rms,maxelm

   !Set up the domain d0
    call ltdom_init(dom, matG%periodicdims, maxval(matG%cutoffs))
    call ltdom_getdomain(dom, matG%cutoffs, incl_redundant=.true.)

    !Sum_Nq G_pq^L-N G_qr^M-N = delta pr delta LM
    call mat_init(tmp,norb,norb)
    do l=1, dom%nelms
       indx_l = dom%indcs(l)
       do m=1, dom%nelms
          indx_m = dom%indcs(m)
          call mat_zero(tmp)
          
          do n=1, dom%nelms
             indx_n = dom%indcs(n)
             G_pq_NL_ptr => lts_get(matG, indx_l - indx_n)
             if (.not.associated(G_pq_NL_ptr)) cycle
             G_pq_NM_ptr => lts_get(matG, indx_m - indx_n)
             if (.not.associated(G_pq_NM_ptr)) cycle
             call mat_mul(G_pq_NL_ptr, G_pq_NM_ptr, 'T', 'N', 1.0_realk, 1.0_realk, tmp)
          enddo
          if (indx_l == indx_m) then
             do i=1,norb
                tmp%elms(norb*(i-1)+i) = tmp%elms(norb*(i-1)+i) - 1.0_realk
             enddo
          endif
          rms=sqrt(mat_sqnorm2(tmp)/(norb*norb))
          call mat_abs_max_elm(tmp,maxelm)
          if (rms > 1.e-10_realk .or. maxelm > 1.e-10_realk) then
             write (luerr,*) 'L',indx_l,'M',indx_m,'Deviation: RMS=',rms,' max=',maxelm
             if (rms > 1.e-8_realk .or. maxelm > 1.e-8_realk) then
                call mat_print(tmp,1,norb,1,norb,luerr)
             endif
          endif
       enddo
    enddo
    call mat_free(tmp)
    call ltdom_free(dom)
  end subroutine check_unitary_G

  
  !> @brief Check that the matrix U involved in the Bloch MO SCF is unitary
  !> @author Elisa Rebolini
  subroutine check_unitary_U(matU_k,nkpoint,norb,lupri,luerr)
    integer, intent(in)               :: nkpoint,norb,lupri,luerr
    type(bloch_arrays), intent(inout) :: matU_k(nkpoint)

    integer                   :: k,i
    complex(complexk),pointer :: tmp(:,:)
    real(realk)               :: res,dzasum

    complex(complexk), parameter :: c1 = cmplx(1.0), c0 = cmplx(0.0)

    call mem_alloc(tmp,norb,norb)
    do k=1,nkpoint
       tmp = c0
       do i=1,norb
          tmp(i,i) = c1
       enddo
       call zgemm('C','N',norb,norb,norb,c1,matU_k(k)%bloch_array,norb,&
            matU_k(k)%bloch_array,norb,-c1,tmp,norb)
       res = dzasum(norb*norb,tmp,1)/(norb*norb)
       if (res>= 1.0e-12_realk) call lsquit('Matrix U(k) is not unitary', -1)
    enddo
    call mem_dealloc(tmp)
    
  end subroutine check_unitary_U

  
  !> @brief Print the contents of a lmatrixarrayp
  !> @author Karl Leikanger
  !> @date 2015
  subroutine wtest_print_lmatarray_stored(sphmom)
    
    type(lmatrixarrayp), intent(inout) :: sphmom

    type(lattice_domains_type) :: dom
    type(matrix), pointer :: lmatarr(:)
    integer :: i, indx, j

    call ltdom_init(dom, sphmom%periodicdims, maxval(sphmom%cutoffs))
    call ltdom_getdomain(dom, sphmom%cutoffs, [0, 0, 0], sphmom%redundant)

    call lts_load(sphmom) 
    do i = 1, dom%nelms; indx = dom%indcs(i)
       write (6, *) 'cell:', wu_indxtocoor(indx)
       lmatarr => lts_get(sphmom, indx, .false.)
       if (.not. associated(lmatarr)) cycle 
       ! printall
       do j = 1, sphmom%nmat
          call mat_print(lmatarr(j), 1, sphmom%nrow, 1, sphmom%ncol, 6)
       enddo
    enddo
    call lts_store(sphmom)

    call ltdom_free(dom)
  end subroutine wtest_print_lmatarray_stored

  !> @brief Test that type matrix-array is stored and loaded correctly
  !> and that the lattice_storage module works as it is supposed to.
  !> @author Karl Leikanger
  !> @date 2015
  subroutine wtest_lmatrixarray_storage(sphmom)
    type(lmatrixarrayp), intent(inout) :: sphmom

    type(lattice_domains_type) :: dom
    type(matrix), pointer :: lmatmp1(:), lmatmp2(:)
    integer :: i, indx, j

    call ltdom_init(dom, sphmom%periodicdims, maxval(sphmom%cutoffs))
    call ltdom_getdomain(dom, sphmom%cutoffs, [0, 0, 0], sphmom%redundant)

    call lts_load(sphmom) 
    do i = 1, dom%nelms; indx = dom%indcs(i)
       lmatmp1 => lts_get(sphmom, indx, .false.)
       call lts_store(sphmom)
       call lts_load(sphmom) 
       lmatmp2 => lts_get(sphmom, indx, .false.)
       if (.not. associated(lmatmp1)) then 
          if (.not. associated(lmatmp2)) then
             cycle
          else
             ! mat not stored or initiated correctly
             call lsquit('mod: testmodule, s.r.:test_lmatrixarray_storage, &
                  & error 1', -1)
          endif
       endif
       ! test if matrices is equal
       do j = 1, sphmom%nmat
          if (any(lmatmp1(j)%elms /= lmatmp2(j)%elms)) then
             call mat_print(lmatmp1(j), 1, sphmom%nrow, 1, sphmom%ncol, 6)
             call mat_print(lmatmp2(j), 1, sphmom%nrow, 1, sphmom%ncol, 6)
             ! matrices different before and after save/ load.
             call lsquit('mod: testmodule, s.r.:test_lmatrixarray_storage, &
                  & error 2', -1)
          endif
       enddo
    enddo
    call lts_store(sphmom)

    call ltdom_free(dom)
  end subroutine wtest_lmatrixarray_storage

  !#endif

  !> @brief test if MO^T.S.MO = Id
  subroutine wannier_test_mos(mos,smat,luerr)
    
    implicit none

    type(lmatrixp), intent(inout) :: mos,smat
    integer, intent(in) :: luerr

    type(matrix) :: fullmos, fullsmat, tmp1, tmp2
    integer :: cutoff, ncell, ncol, nrow, i

    cutoff=maxval(mos%cutoffs)
    ncell =1
    do i = 1, mos%periodicdims
       ncell = ncell * (1 + 2*mos%cutoffs(i))
    enddo
    nrow = ncell*mos%nrow
    ncol = mos%ncol

    call mat_init(fullmos,nrow,ncol)
    call mat_zero(fullmos)

    call lts_tofull_mos(mos,fullmos,cutoff)
    
    call mat_init(fullsmat,nrow,nrow)
    call mat_zero(fullsmat)

    call lts_tofull(smat,fullsmat,mos%cutoffs)

    call mat_init(tmp1,ncol,nrow)
    call mat_zero(tmp1)

    call mat_init(tmp2,ncol,ncol)
    call mat_zero(tmp2)

    call mat_mul(fullmos,fullsmat,'T','N',1.0_realk,0.0_realk,tmp1)

    call mat_mul(tmp1,fullmos,'N','N',1.0_realk,0.0_realk,tmp2)

    write(luerr,*) ''
    write(luerr,*) 'Sanity Check: MO^dagger S MO = Identity'

    call mat_print(tmp2,1,ncol,1,ncol,luerr)

    call mat_free(tmp1)
    call mat_free(tmp2)
    call mat_free(fullsmat)
    call mat_free(fullmos)

  end subroutine wannier_test_mos



  !> @brief test if the trace of the density matrix is equal to the nb of electrons
  subroutine wannier_test_density(dens,smat)

    implicit none
    type(lmatrixp), intent(inout) :: dens,smat

    type(matrix) :: fulldens, fullsmat, tmp
    integer :: ncell,ndim,i

    ncell =1
    do i = 1, dens%periodicdims
       ncell = ncell * (1 + 2*dens%cutoffs(i))
    enddo
    ndim = ncell*dens%nrow

    call mat_init(fulldens,ndim,ndim)
    call mat_zero(fulldens)

    call lts_tofull(dens,fulldens,dens%cutoffs)

    write (*,*) ''
    write (*,*) 'Density matrix'
    call mat_print(fulldens,1,ndim,1,ndim,6)
    
    write (*,*) ''
    write (*,*) 'Density matrix'
    call lts_print(dens,6)
    
    call mat_init(fullsmat,ndim,ndim)
    call mat_zero(fullsmat)

    call lts_tofull(smat,fullsmat,dens%cutoffs)

    call mat_init(tmp,ndim,ndim)
    call mat_zero(tmp)

    call mat_mul(fulldens,fullsmat,'N','T',1.0_realk,0.0_realk,tmp)

    write(*,*) 'Sanity Check: Trace of the density matrix',mat_tr(tmp)/ncell
    write(*,*) tmp%elms(1)
    

    call mat_free(fulldens)
    call mat_free(fullsmat)
    call mat_free(tmp)

  end subroutine wannier_test_density

  !> @brief test symmetry, trace, and idempotency of the density matrix
  subroutine wtest_density(dens, smat, cmo, wconf, nocc, lupri, luerr, dontstop)
    
    implicit none
    type(lmatrixp), intent(inout)       :: dens, smat, cmo
    type(wannier_config), intent(inout) :: wconf
    integer, intent(in)                 :: nocc, lupri, luerr
    logical, intent(in), optional       :: dontstop

    type(lattice_domains_type) :: dom, dom_d
    integer                    :: nbast, norb, isym, nerr
    integer                    :: l, indx_l, m, indx_m, n, indx_n, p, indx_p
    type(matrix)               :: D, S, D2, X, Y, C1, C2
    logical                    :: lstat_D, lstat_S, lstat_D2, do_not_stop
    real(realk)                :: trace, thr_trace, thr_idempotency, thr_sym, frobenius_norm

    !Set thresholds
    thr_sym=1.0e-12_realk
    thr_trace=1.0e-8_realk
    thr_idempotency=1.0e-5_realk

    ! set stop flag
    if (present(dontstop)) then
       do_not_stop=dontstop
    else
       do_not_stop=.false.
    endif

    !Allocation of the lattice matrices
    nbast=dens%nrow
    norb=cmo%ncol
    call mat_init(D2,nbast,nbast)
    call mat_init(D,nbast,nbast)
    call mat_init(S,nbast,nbast)
    call mat_init(X,nbast,nbast)
    call mat_init(Y,nbast,nbast)
    call mat_init(C1,nbast,norb)
    call mat_init(C2,nbast,norb)

    !Test symmetry of the density matrix in D0
    nerr=0
    call ltdom_init(dom, wconf%blat%dims, maxval(cmo%cutoffs))
    call ltdom_getdomain(dom, cmo%cutoffs, incl_redundant=.true.)
    call ltdom_init(dom_d, wconf%blat%dims, maxval(dens%cutoffs))
    call ltdom_getdomain(dom_d, dens%cutoffs, incl_redundant=.true.)
    do m=1,dom%nelms; indx_m=dom%indcs(m)
       do l=1,dom%nelms; indx_l=dom%indcs(l)
          if (indx_l > indx_m) then
             call lts_copy(dens,indx_m-indx_l,lstat_D,D)
             if (.not.lstat_D) then
                call mat_zero(D)
             endif
             do n=1,dom_d%nelms; indx_n=dom_d%indcs(n)
                call lts_copy(cmo,indx_n-indx_l,lstat_D2,C1)
                if (lstat_D2) then
                   call lts_copy(cmo,indx_n-indx_m,lstat_S,C2)
                   if (lstat_S) then
                      call dgemm('N', 'T', nbast, nbast, nocc, &
                               & -1.0_realk, C1%elms, nbast, C2%elms, nbast, 1.0_realk, D%elms, nbast)
                   endif
                endif
             enddo
             isym=mat_get_isym(D,thr_sym)
             if (isym /= 4) then
                write(luerr,*) 'density matrix non-symmetric for block L,M=',indx_l,indx_m,' thr=',thr_sym
                frobenius_norm=sqrt(mat_sqnorm2(D))
                write(luerr,*) 'Frobenius norm=',frobenius_norm
                if (frobenius_norm > thr_sym*1.0e4_realk) then
                   write(luerr,*) 'Difference matrix:'
                   call mat_print(D,1,nbast,1,nbast,luerr)
                endif
                nerr=nerr+1
             endif
          elseif (indx_l == indx_m) then
             call lts_copy(dens,indx_m-indx_l,lstat_D,D)
             if (lstat_D) then
                isym=mat_get_isym(D,thr_sym)
                if (isym /= 1) then
                   write(luerr,*) 'density matrix non-symmetric for block L,M=',indx_l,indx_m,' thr=',thr_sym
                   if (frobenius_norm > thr_sym*1.0e4_realk) then
                      write(luerr,*) 'Density matrix block:'
                      call mat_print(D,1,nbast,1,nbast,luerr)
                   endif
                   nerr=nerr+1
                endif
             else
                write(lupri,*) 'WARNING: density matrix block L,M=',indx_l,indx_m,' is undefined!!'
                write(luerr,*) 'WARNING: density matrix block L,M=',indx_l,indx_m,' is undefined!!'
             endif
          endif
       enddo
    enddo
    if (nerr == 0) then
       write(luerr,*) 'Sanity Check: density matrix is symmetric. Thr=',thr_sym
    else
       write(lupri,*) 'Sanity Check: density matrix is not symmetric. Thr=',thr_sym
       write(luerr,*) 'Sanity Check: density matrix is not symmetric. Thr=',thr_sym
       write(luerr,*) 'Symmetry test failed for ',nerr,' blocks'
       if (do_not_stop) then
          write(lupri,*) 'WARNING: density matrix not symmetric.'
          write(luerr,*) 'WARNING: density matrix not symmetric.'
       else
          call lsquit('Density matrix not symmetric',-1)
       endif
    endif
    call ltdom_free(dom_d)
    call ltdom_free(dom)

    !Test trace of density matrix
    call ltdom_init(dom_d, wconf%blat%dims, maxval(dens%cutoffs))
    call ltdom_getdomain(dom_d, dens%cutoffs, incl_redundant=.true.)
    trace=0.0_realk
    do l=1,dom_d%nelms; indx_l=dom_d%indcs(l)
       call lts_copy(smat,-indx_l,lstat_S,S)
       if (lstat_S) then
          call lts_copy(dens,indx_l,lstat_D,D)
          if (lstat_D) then
             trace=trace+mat_trAB(D,S)
          endif
       endif
    enddo
    write (luerr,*) 'Sanity Check: trace of the density matrix=',trace,' Target=',nocc,' Thr=',thr_trace
    if (abs(trace - nocc) > thr_trace) then
       write (lupri,*) 'Sanity Check: trace of the density matrix=',trace
       if (do_not_stop) then
          write(luerr,*) 'WARNING: density trace not correct.'
       else
          call lsquit('Density trace does not match the nb of electrons',-1)
       endif
    endif
    call ltdom_free(dom_d)

    !Test idempotency of density matrix in D0
    nerr=0
    call ltdom_init(dom, wconf%blat%dims, maxval(cmo%cutoffs))
    call ltdom_getdomain(dom, cmo%cutoffs, incl_redundant=.true.)
    call ltdom_init(dom_d, wconf%blat%dims, maxval(dens%cutoffs))
    call ltdom_getdomain(dom_d, dens%cutoffs, incl_redundant=.true.)
    do m=1,dom%nelms; indx_m=dom%indcs(m)
       do l=1,dom%nelms; indx_l=dom%indcs(l)
          call lts_copy(dens,indx_m-indx_l,lstat_D,X)
          if (.not.lstat_D) then
             call mat_zero(X)
          endif
          do p=1,dom_d%nelms; indx_p=dom_d%indcs(p)
             call lts_copy(dens,indx_m-indx_p,lstat_D2,D2)
             if (lstat_D2) then
                call mat_zero(Y)
                do n=1,dom_d%nelms; indx_n=dom_d%indcs(n)
                   call lts_copy(dens,indx_n-indx_l,lstat_D,D)
                   if (lstat_D) then
                      call lts_copy(smat,indx_p-indx_n,lstat_S,S)
                      if (lstat_S) then
                         call mat_mul(D,S,'N','N',1.0_realk,1.0_realk,Y)
                      endif
                   endif
                enddo
                call mat_mul(Y,D2,'N','N',-1.0_realk,1.0_realk,X)
             endif
          enddo
          isym=mat_get_isym(X,thr_idempotency)
          if (isym /= 4) then
             write(luerr,*) 'Density matrix idempotency broken for block L,M=',indx_l,indx_m,' Thr=',thr_idempotency
             frobenius_norm=sqrt(mat_sqnorm2(X))
             write(luerr,*) 'Frobenius norm of D(L,M) - sum(N,P) D(L,N)S(N,P)D(P,M) =',frobenius_norm
             if (frobenius_norm > thr_idempotency*1.0e4_realk) then
                write(luerr,*) 'D(L,M) - sum(N,P) D(L,N)S(N,P)D(P,M) :'
                call mat_print(X,1,nbast,1,nbast,luerr)
             endif
             nerr=nerr+1
          endif
       enddo
    enddo
    if (nerr == 0) then
       write(luerr,*) 'Sanity Check: density matrix is idempotent. Thr=',thr_idempotency
    else
       write(lupri,*) 'Sanity Check: density matrix is not idempotent. Thr=',thr_idempotency
       write(luerr,*) 'Sanity Check: density matrix is not idempotent. Thr=',thr_idempotency
       write(luerr,*) 'WARNING: idempotency test failed for ',nerr,' blocks'
       if (.not.do_not_stop) then
          call lsquit('Density matrix not idempotent',-1)
       endif
    endif
    call ltdom_free(dom_d)
    call ltdom_free(dom)

    !Free the lattice matrices
    call mat_free(Y)
    call mat_free(X)
    call mat_free(S)
    call mat_free(D)
    call mat_free(D2)
    call mat_free(C1)
    call mat_free(C2)
    
  end subroutine wtest_density

  subroutine wtest_density_0(dens, smat, wconf, lupri, luerr)
    !use wannier_types

    implicit none
    type(lmatrixp), intent(inout)       :: dens, smat
    type(wannier_config), intent(inout) :: wconf
    integer :: lupri,luerr

    type(lattice_domains_type) :: dom
    integer                    :: m, indx_m, nbast, i, l0, indx_l0
    type(matrix)               :: D_0M, S_M0, tmp
    logical                    :: lstat_0M, lstat_M0
    real(realk)                :: trace
    
    !Initailization of the domain on 2d0
    call ltdom_init(dom, wconf%blat%dims, maxval(dens%cutoffs))
    call ltdom_getdomain(dom, dens%cutoffs, incl_redundant=.true.)

    !Allocation of the lattice matrices
    nbast=dens%nrow
    call mat_init(D_0M,nbast,nbast)
    call mat_init(S_M0,nbast,nbast)

    loop_l0: do l0=1, dom%nelms
       indx_l0 = dom%indcs(l0)
    
       call mat_init(D_0M,nbast,nbast)
       call mat_init(S_M0,nbast,nbast)
       call mat_init(tmp,nbast,nbast)
       call mat_zero(tmp)
       
       loop_m: do m=1, dom%nelms
          indx_m = dom%indcs(m)
          
          call mat_zero(D_0M)
          call lts_copy(dens,indx_m-indx_l0,lstat_0M,D_0M)

          call mat_zero(S_M0)
          call lts_copy(smat,indx_l0-indx_m,lstat_M0,S_M0)

          if (.not.(lstat_0M .and. lstat_M0)) cycle
          
          call mat_mul(D_0M,S_M0,'N','N',1.0_realk,1.0_realk,tmp)
          
       enddo loop_m

       write (luerr,*) 'Sanity Check:'
       write (luerr,*) 'Trace of the density matrix for lattice cell',indx_l0,'=',mat_tr(tmp)
       
       !Free the lattice matrices
       call mat_free(D_0M)
       call mat_free(S_M0)
       call mat_free(tmp)
    enddo loop_l0
       
    !Free the domain
    call ltdom_free(dom)
    
  end subroutine wtest_density_0
  
  !> @brief Test the orthonormality of the MOs in Wannier space
  ! <L1 | L2> = sum MN C_M,L1^T S_M,N C_N,L2 
  subroutine wtest_orthonormality_wspace(mos,smat,nbast,wconf,lupri,luerr,thr)
       
    type(lmatrixp), intent(inout)       :: mos, smat
    type(wannier_config), intent(inout) :: wconf
    integer,intent(in)                  :: nbast,lupri,luerr
    real(realk), intent(in), optional   :: thr

    type(lattice_domains_type) :: dom
    type(matrix) :: C_M,C_N,S_ML1NL2,tmp,mat_test,mm1
    logical :: lstat_M, lstat_N, lstat_S, do_quit
    integer :: m, n, indx_m, indx_n
    integer :: l1, l2, indx_l1, indx_l2, p
    real(realk) :: killthr, rms, maxelm

    write (luerr,*) ''
    write (luerr,*) 'Test orthonormality in Wspace: <L1 | L2> = sum MN C_M,L1^T S_M,N C_N,L2'
    write (luerr,*) ''
    
    ! set "kill threshold"
    if (present(thr)) then
       killthr=thr
    else
       killthr=1.0e-6_realk
    endif
    do_quit=.false.

    !Initailization of the domain d0
    call ltdom_init(dom, wconf%blat%dims, maxval(mos%cutoffs))
    call ltdom_getdomain(dom, mos%cutoffs, incl_redundant=.true.)

    !Allocation of the lattice matrices
    call mat_init(C_M, mos%nrow, mos%ncol)
    call mat_init(C_N, mos%nrow, mos%ncol)
    call mat_init(S_ML1NL2, mos%nrow, mos%nrow)
    call mat_init(tmp, mos%ncol, mos%nrow)
    call mat_init(mat_test, mos%ncol, mos%ncol)
    call mat_init(mm1, mos%ncol, mos%ncol)

    loop_l1: do l1 = 1, dom%nelms; indx_l1 = dom%indcs(l1)
       loop_l2: do l2 = 1, dom%nelms; indx_l2 = dom%indcs(l2)
          call mat_zero(mat_test)

          loop_m: do m = 1, dom%nelms; indx_m = dom%indcs(m)
             call mat_zero(C_M)
             call lts_copy(mos,-indx_m,lstat_M,C_M)

             if (lstat_M) then
                loop_n: do n=1, dom%nelms; indx_n = dom%indcs(n)
                   call mat_zero(C_N)
                   call lts_copy(mos,-indx_n,lstat_N,C_N)

                   if (lstat_N) then
                      call mat_zero(S_ML1NL2)
                      call lts_copy(Smat,(indx_n -indx_m + indx_l2-indx_l1),lstat_S,S_ML1NL2)
                      if (lstat_S) then
                         call mat_mul(C_M,S_ML1NL2,'T','N',1.0_realk,0.0_realk,tmp)
                         call mat_mul(tmp,C_N,'N','N',1.0_realk,1.0_realk,mat_test)
                      endif
                   endif

                enddo loop_n
             endif

          enddo loop_m

          call mat_copy(1.0_realk,mat_test,mm1)
          if (indx_l1 == indx_l2) then
             do p=1,mos%ncol
                mm1%elms(mos%ncol*(p-1)+p) =  mm1%elms(mos%ncol*(p-1)+p) - 1.0_realk
             enddo
          endif
          rms=sqrt(mat_sqnorm2(mm1)/(mos%ncol*mos%ncol))
          call mat_abs_max_elm(mm1,maxelm)
          if (rms > 1.e-10_realk .or. maxelm > 1.e-10_realk) then
             write (luerr,*) 'L1',indx_l1,'L2',indx_l2, 'Deviation: RMS=',rms,' max=',maxelm
             if (rms > 1.e-8_realk .or. maxelm > 1.e-8_realk) then
                call mat_print(mat_test,1,mos%ncol,1,mos%ncol,luerr)
             endif
          endif
          do_quit = do_quit .or. (rms > killthr .or. maxelm > killthr)

       enddo loop_l2
    enddo loop_l1

    if (do_quit) then
       write(luerr,*) 'Coeff are NOT orthonormal in real space with a threshold of', killthr
       call lsquit('Wspace orthonormalization test failed',-1)
    else
       write(luerr,*) 'Coeff are orthonormal in real space with a threshold of', killthr
    endif

    !Free the lattice matrices
    call mat_free(C_M)
    call mat_free(C_N)
    call mat_free(S_ML1NL2)
    call mat_free(tmp)
    call mat_free(mat_Test)
    call mat_free(mm1)
    
    !Free the domain
    call ltdom_free(dom)
    
  end subroutine wtest_orthonormality_wspace


  subroutine wtest_orthogonalisation_kspace(mos_k,smat_k,norb,nbast,wconf,lupri,luerr)
    integer, intent(in)                 :: norb,nbast, lupri, luerr
    complex(complexk), intent(inout)    :: mos_k(nbast,norb),smat_k(nbast,nbast)
    type(wannier_config)                :: wconf

    complex(complexk), pointer, dimension(:,:)  :: tmp, tmp2
    complex(complexk), parameter :: c1 = cmplx(1.0), c0 = cmplx(0.0)
    complex(complexk) :: sum
    integer           :: i,j

    
    call mem_alloc(tmp,norb,nbast)
       tmp(:,:) = 0.0_complexk
       call mem_alloc(tmp2,norb,norb)
       tmp2(:,:) = 0.0_complexk
       call zgemm('c','n',norb,nbast,nbast,c1,mos_k,nbast,smat_k,nbast,&
            & c0,tmp,norb)
       call zgemm('n','n',norb,norb,nbast,c1,tmp,norb,mos_k,nbast,&
            & c0,tmp2,norb)
       sum = c0
       do i=1,norb
          do j=1,norb
             sum = sum + abs(tmp2(i,j))
          enddo
       enddo
       
       if (wconf%debug_level >= 4) then
          write (luerr,*) 'Deviation from Orthonormalisation in k space ', &
               real(sum)/norb - 1.0_realk
       endif
       
       if (real(sum)/norb - 1.0_realk > 1e-12) call lsquit('Orthogonalisation in k-space',-1)
       
       call mem_dealloc(tmp2)
       call mem_dealloc(tmp)

  end subroutine wtest_orthogonalisation_kspace
  !> @brief Sanity check of the orthogonalising potential
  !> @author Elisa Rebolini
  !> @date April 2016
  !> @param
  subroutine wtest_orthogonalising_potential(orthpot,smat,mos,nbast,wconf,lupri,luerr)
        
    type(llmatrixp)                     :: orthpot
    type(lmatrixp)                      :: smat, mos
    integer                             :: nbast, lupri, luerr
    type(wannier_config), intent(inout) :: wconf

    type(lattice_domains_type) :: dom
    type(matrix) :: C_L1, C_L2, S_NL1, S_L2M, P_L1L2, P_L2L1
    type(matrix) :: tmp, tmp2, tmp3, tmp_sum
    logical :: lstat_L1, lstat_L2, lstat_L1L2
    integer :: l1, l2 , m, n
    integer :: indx_l1, indx_l2, indx_m, indx_n, isym, nerr
    real(realk) :: thr
    
    !Initailization of the domain d0
    call ltdom_init(dom, wconf%blat%dims, maxval(mos%cutoffs))
    call ltdom_getdomain(dom, mos%cutoffs, incl_redundant=.true.)

    !Test symmetry of the potential
    call mat_init(P_L1L2,mos%nrow,mos%nrow)
    call mat_init(P_L2L1,mos%nrow,mos%nrow)
    thr=1.0e-10_realk
    nerr=0
    do l1=1, dom%nelms; indx_l1=dom%indcs(l1)
       do l2=1, dom%nelms; indx_l2=dom%indcs(l2)
          if (indx_l2==indx_l1) then
             call lts_copy(orthpot,indx_l1,indx_l2,lstat_L1L2,P_L1L2)
             if (lstat_L1L2) then
                isym=mat_get_isym(P_L1L2,thr)
                if (isym /= 1 .and. isym /= 4) then
                   write(luerr,*) 'P_0 matrix (AO basis) is not symmetric! L1,L2=',indx_l1,indx_l2
                   nerr=nerr+1
                endif
             endif
          else if (indx_l2 < indx_l1) then
             call lts_copy(orthpot,indx_l2,indx_l1,lstat_L1L2,P_L1L2)
             if (lstat_L1L2) then
                call mat_trans(P_L1L2,P_L2L1)
                call lts_copy(orthpot,indx_l1,indx_l2,lstat_L1L2,P_L1L2)
                if (lstat_L1L2) then
                   call mat_daxpy(-1.0e0_realk,P_L2L1,P_L1L2)
                   isym=mat_get_isym(P_L1L2,thr)
                   if (isym /= 4) then
                      write(luerr,*) 'P_0 matrix (AO basis) is not symmetric! L1,L2=',indx_l1,indx_l2
                      nerr=nerr+1
                   endif
                else
                   isym=mat_get_isym(P_L2L1,thr)
                   if (isym /= 4) then
                      write(luerr,*) 'P_0 matrix (AO basis) is not symmetric! L1,L2=',indx_l1,indx_l2
                      nerr=nerr+1
                   endif
                endif
             endif
          endif
       enddo
    enddo
    if (nerr == 0) then
       write(luerr,*) 'P_0 matrix (AO basis) is symmetric. Thr=',thr
    else
       write(lupri,*) 'P_0 matrix (AO basis) is not symmetric in ',nerr,' blocks. Thr=',thr
       write(luerr,*) 'P_0 matrix (AO basis) is not symmetric in ',nerr,' blocks. Thr=',thr
       call lsquit('P_0 matrix (AO basis) is not symmetric',-1)
    endif
    call mat_free(P_L2L1)
    call mat_free(P_L1L2)

    !Allocation of the lattice matrices
    call mat_init(C_L2, mos%nrow, mos%ncol)
    call mat_init(C_L1, mos%nrow, mos%ncol)
    call mat_init(P_L1L2, mos%nrow, mos%nrow)
    
    call mat_init(tmp, mos%ncol, mos%nrow)
    call mat_init(tmp_sum, mos%ncol, mos%ncol)
    call mat_zero(tmp_sum)
    
    loop_l1: do l1 = 1, dom%nelms
       indx_l1 = dom%indcs(l1)
      
       loop_l2: do l2 = 1, dom%nelms
          indx_l2 = dom%indcs(l2)
          
          call mat_zero(P_L1L2)
          call lts_copy(orthpot,indx_l1,indx_l2,lstat_L1L2,P_L1L2)
          
          call mat_zero(C_L1)
          call lts_copy(mos,-indx_l1,lstat_L1,C_L1)
                
          call mat_zero(C_L2)
          call lts_copy(mos,-indx_l2,lstat_L2,C_L2)
                
          if (.not. (lstat_L1 .and. lstat_L2 .and. lstat_L1L2)) cycle
                
          call mat_mul(C_L1,P_L1L2,'T','N',1.0_realk,0.0_realk,tmp)
          call mat_mul(tmp,C_L2,'N','N',1.0_realk,1.0_realk,tmp_sum)

       enddo loop_l2
    enddo loop_l1

    write (luerr,*) ''
    write (luerr,*) 'Test orthonormalizing potential: <0p|P_0|0q>'
    thr=1.0e-10_realk
    isym=mat_get_isym(tmp_sum,thr)
    if (isym == 4) then
       write(luerr,*) '- matrix is zero; threshold=',thr
    else
       write(luerr,*) '- matrix is non-zero; threshold=',thr
       if (isym == 1) then
          write(luerr,*) '- matrix is symmetric'
       else if (isym == 2) then
          write(luerr,*) '- matrix is anti-symmetric'
       else if (isym == 3) then
          write(luerr,*) '- matrix is non-symmetric'
       else
          write(luerr,*) '- unknown return value from mat_get_isym:',isym
       endif
    end if
    write (luerr,*) '    <0p|P_0|0q>'
    call mat_print(tmp_sum,1,mos%ncol,1,mos%ncol,luerr)
    write (luerr,*) ''
    
    !Free the lattice matrices
    call mat_free(C_L1)
    call mat_free(C_L2)
    call mat_free(P_L1L2)
    call mat_free(tmp)
    call mat_free(tmp_sum)
    
    !Free the domain
    call ltdom_free(dom)
    
  end subroutine wtest_orthogonalising_potential

  !> @brief Check solution of eigenvalue problem in 'full' space
  !> @author Thomas Bondo Pedersen
  !> @date June 2016
  !> @param
  subroutine wtest_fullsol(F,S,C,eival,norb,lupri,luerr,killthr)
    type(matrix), intent(in)         :: F, S, C
    real(realk), pointer, intent(in) :: eival(:)
    integer, intent(in)              :: norb, lupri, luerr
    real(realk), intent(in), optional :: killthr

    integer :: nbast, norbt, p
    real(realk) :: rms, maxelm, rms0, maxelm0
    type(matrix) :: FC, E, tmp

    nbast=F%nrow
    norbt=C%ncol
    call mat_init(FC,nbast,norbt)
    call mat_init(tmp,nbast,norbt)
    call mat_init(E,norbt,norbt)

    call mat_mul(F,C,'N','N',1.0e0_realk,0.0e0_realk,FC)
    call mat_zero(E)
    do p=1,norbt
       E%elms(norbt*(p-1)+p) = eival(p)
    enddo
    call mat_mul(S,C,'N','N',1.0e0_realk,0.0e0_realk,tmp)
    call mat_mul(tmp,E,'N','N',-1.0e0_realk,1.0e0_realk,FC)

    call mat_free(E)
    call mat_free(tmp)

    call mat_init(tmp,nbast,norb)
    call mat_section(FC,1,nbast,1,norb,tmp)
    rms=sqrt(mat_sqnorm2(FC)/(nbast*norbt))
    call mat_abs_max_elm(FC,maxelm)
    rms0=sqrt(mat_sqnorm2(tmp)/(nbast*norb))
    call mat_abs_max_elm(tmp,maxelm0)
    if (present(killthr)) then
       write(luerr,*) 'Full solution: (F+lP)C-SCE=0? RMS=',rms,' max=',maxelm,' Tolerance=',killthr
       write(luerr,*) '               in ref. cell?  RMS=',rms0,' max=',maxelm0
       if (rms>killthr .or. maxelm>killthr) then
          write(lupri,*) 'Full solution: (F+lP)C-SCE=0? RMS=',rms,' max=',maxelm,' Tolerance=',killthr
          write(lupri,*) '               in ref. cell?  RMS=',rms0,' max=',maxelm0
          call lsquit('Numerical problem in diagonalization',-1)
       endif
    else
       write(luerr,*) 'Full solution: (F+lP)C-SCE=0? RMS=',rms,' max=',maxelm
       write(luerr,*) '               in ref. cell?  RMS=',rms0,' max=',maxelm0
    endif

    call mat_free(tmp)
    call mat_free(FC)

  end subroutine wtest_fullsol

  !> @brief Check that MO Fock matrix is symmetric and, optionally, reproduces eigenvalues
  !> in the reference cell
  !> @author Thomas Bondo Pedersen
  !> @date April 2016
  !> @param
  subroutine wtest_fock(wconf,fock,cmo,smat,orthmat,lambda,lupri,luerr,eival)
    type(wannier_config), intent(inout) :: wconf
    type(lmatrixp), intent(in)          :: fock, cmo, smat
    type(llmatrixp), intent(in)         :: orthmat
    real(realk), intent(in)             :: lambda
    integer, intent(in)                 :: lupri, luerr
    real(realk), pointer, intent(in), optional :: eival(:)

    type(lattice_domains_type) :: dom
    type(matrix) :: C_ml1, C_ml2, F_l2ml1, tmp, FMO, PMO
    logical :: lstat_C1, lstat_C2, lstat_F
    integer :: l1, l2, indx_l1, indx_l2
    integer :: p, q, nerr
    real(realk) :: rms, maxelm, Fpq, Fqp, thr

    ! allocate FMO and PMO
    call mat_init(FMO,cmo%ncol,cmo%ncol)
    call mat_init(PMO,cmo%ncol,cmo%ncol)

    ! transform fock matrix and orthmat matrix from AO to MO basis
    call mat_init(C_ml1,cmo%nrow,cmo%ncol)
    call mat_init(C_ml2,cmo%nrow,cmo%ncol)
    call mat_init(F_l2ml1,cmo%nrow,cmo%nrow)
    call mat_init(tmp,cmo%nrow,cmo%ncol)
    call ltdom_init(dom, wconf%blat%dims, maxval(cmo%cutoffs))
    call ltdom_getdomain(dom, cmo%cutoffs, incl_redundant=.true.)
    call mat_zero(FMO)
    call mat_zero(PMO)
    do l2 = 1, dom%nelms; indx_l2 = dom%indcs(l2)
       call mat_zero(C_ml2)
       call lts_copy(cmo,-indx_l2,lstat_C2,C_ml2)
       if (lstat_C2) then
          do l1 = 1, dom%nelms; indx_l1 = dom%indcs(l1)
             call mat_zero(C_ml1)
             call lts_copy(cmo,-indx_l1,lstat_C1,C_ml1)
             if (lstat_C1) then
                call mat_zero(F_l2ml1)
                call lts_copy(fock,(indx_l2 -indx_l1),lstat_F,F_l2ml1)
                if (lstat_F) then
                   call mat_mul(F_l2ml1,C_ml2,'N','N',1.0_realk,0.0_realk,tmp)
                   call mat_mul(C_ml1,tmp,'T','N',1.0_realk,1.0_realk,FMO)
                endif
                call mat_zero(F_l2ml1)
                call lts_copy(orthmat,indx_l1,indx_l2,lstat_F,F_l2ml1)
                if (lstat_F) then
                   call mat_mul(F_l2ml1,C_ml2,'N','N',1.0_realk,0.0_realk,tmp)
                   call mat_mul(C_ml1,tmp,'T','N',1.0_realk,1.0_realk,PMO)
                endif
             endif
          enddo
       endif
    enddo
    call ltdom_free(dom)
    call mat_free(tmp)
    call mat_free(F_l2ml1)
    call mat_free(C_ml2)
    call mat_free(C_ml1)

    ! check that the MO Fock matrix is symmetric
    thr=1.0e-10_realk
    nerr=mat_get_isym(FMO,thr)
    if (nerr == 1) then
       write(luerr,*) 'MO Fock matrix is symmetric. Threshold=',thr
    else if (nerr == 2) then
       write(luerr,*) 'MO Fock matrix is anti-symmetric! Threshold=',thr
       call mat_print(FMO,1,cmo%ncol,1,cmo%ncol,luerr)
       call lsquit('MO Fock matrix is anti-symmetric!',-1)
    else if (nerr == 3) then
       write(luerr,*) 'MO Fock matrix is non-symmetric! Threshold=',thr
       call mat_print(FMO,1,cmo%ncol,1,cmo%ncol,luerr)
       call lsquit('MO Fock matrix is non-symmetric!',-1)
    else if (nerr == 4) then
       write(luerr,*) 'MO Fock matrix is zero! Threshold=',thr
       call mat_print(FMO,1,cmo%ncol,1,cmo%ncol,luerr)
    endif

    ! check that the MO orthmat matrix is zero
    thr=1.0e-8_realk
    nerr=mat_get_isym(PMO,thr)
    if (nerr == 1) then
       write(luerr,*) 'MO orthmat matrix is symmetric! Threshold=',thr
       call mat_print(PMO,1,cmo%ncol,1,cmo%ncol,luerr)
    else if (nerr == 2) then
       write(luerr,*) 'MO orthmat matrix is anti-symmetric! Threshold=',thr
       call mat_print(PMO,1,cmo%ncol,1,cmo%ncol,luerr)
       call lsquit('MO orthmat matrix is anti-symmetric!',-1)
    else if (nerr == 3) then
       write(luerr,*) 'MO orthmat matrix is non-symmetric! Threshold=',thr
       call mat_print(PMO,1,cmo%ncol,1,cmo%ncol,luerr)
       call lsquit('MO orthmat matrix is non-symmetric!',-1)
    else if (nerr == 4) then
       write(luerr,*) 'MO orthmat matrix is zero. Threshold=',thr
    endif

    ! Check that (FMO + lambda*PMO) is diagonal with correct diagonal elements
    if (present(eival)) then
       call mat_init(tmp,cmo%ncol,cmo%ncol)
       call mat_daxpy(lambda,PMO,FMO)
       call mat_copy(1.0_realk,FMO,tmp)
       do p=1,cmo%ncol
          tmp%elms(cmo%ncol*(p-1)+p) = tmp%elms(cmo%ncol*(p-1)+p) - eival(p)
       enddo
       rms=sqrt(mat_sqnorm2(tmp)/(cmo%ncol*cmo%ncol))
       call mat_abs_max_elm(tmp,maxelm)
       write(luerr,*) 'Test MO (F + lambda*P) matrix diagonalization; deviation: RMS=',rms,' max=',maxelm
       thr=1.0e-14_realk*lambda
       if (rms > thr .or. maxelm > thr) then
          write(luerr,*) 'MO (F + lambda*P) matrix:'
          call mat_print(FMO,1,cmo%ncol,1,cmo%ncol,luerr)
          call lsquit('MO (F + lambda*P) matrix not diagonal!',-1)
       endif
       call mat_free(tmp)
    endif

    ! free FMO and PMO
    call mat_free(FMO)
    call mat_free(PMO)

    ! explicitly check eigenvector
    if (present(eival)) then
       call wtest_scf_sol(wconf,fock,cmo,smat,orthmat,lambda,eival,lupri,luerr)
    endif

  end subroutine wtest_fock

  !> @brief Test if the MO Fock matrix satisfies F^L_{ia} = 0 for L in LAO
  subroutine wtest_fockblockdiag(fockmat,cmo,maxODF,wconf,nocc,lupri,luerr)
    type(lmatrixp), intent(in)                 :: fockmat, cmo
    type(wannier_config), intent(inout)        :: wconf
    real(realk), intent(out)                   :: maxODF
    integer, intent(in)                        :: nocc,lupri, luerr

    type(lattice_domains_type) :: dom
    type(matrix)               :: FMO_L, Fia 
    integer                    :: nbas, norb
    integer                    :: l, indx_l
    real(realk)                :: rms
    
    nbas=cmo%nrow
    norb=cmo%ncol

    if (nocc.lt.norb) then
       call ltdom_init(dom, wconf%blat%dims, maxval(cmo%cutoffs))
       call ltdom_getdomain(dom, cmo%cutoffs, incl_redundant=.true.)
       
       call mat_init(FMO_L, norb, norb)
       call mat_init(Fia,nocc,norb-nocc)

       write(luerr,*) ''
       write(lupri,*) ''
       write(lupri,*) 'Root mean square of the occ-virt block of the Fock matrix'
       loopl: do l=1,dom%nelms; indx_l=dom%indcs(l)
          
          call w_calc_mo_l(FMO_L,indx_l,dom,fockmat,cmo,wconf,lupri,luerr)
          
          call mat_zero(Fia)
          call mat_section(FMO_L,1,nocc,nocc+1,norb,Fia)
          rms=sqrt(mat_sqnorm2(Fia)/(nocc*(norb-nocc)))
          write(luerr,*) 'Test F_ia^L=0; deviation: RMS=',rms,' indx L=',indx_l
          if ((indx_l.ge.0).and.(indx_l.le.4)) then
             write(lupri,'(A20,E16.8,A4,I2)') ' Test F_ia^L=0; RMS=',rms,' L=',indx_l
          endif
          if (indx_l == 0) maxODF = rms
       enddo loopl
       write(luerr,*) ''
       write(lupri,*) ''

       
       call mat_free(Fia)
       call mat_free(FMO_L)
       
       call ltdom_free(dom)
    endif
  end subroutine wtest_fockblockdiag

  
  !> @brief Test if (F+lambda P0)C = eps SC for all cells in D0
  subroutine wtest_scf_sol(wconf,fockmat,cmo,Smat,orthmat,lambda,eival,lupri,luerr)
    type(wannier_config), intent(inout)        :: wconf
    type(lmatrixp), intent(in)                 :: fockmat, cmo, smat
    type(llmatrixp),intent(in)                 :: orthmat
    real(realk), intent(in)                    :: lambda
    real(realk), pointer, intent(in)           :: eival(:)
    integer, intent(in)                        :: lupri, luerr

    type(lattice_domains_type) :: dom
    integer :: nbas, norb
    integer :: l1, indx_l1, l2, indx_l2
    integer :: i, q, mu
    type(lmatrixp) :: X, Y, Z, d
    type(matrix), pointer :: ptX, ptY, ptZ, ptd
    type(matrix) :: F, P, S, C
    logical :: lstatF, lstatP, lstatS, lstatC
    real(realk) :: Xnorm, Ynorm, Znorm, dnorm
    real(realk) :: Xmax, Ymax, Zmax, dmax
    real(realk) :: killthr

    killthr=1.0e-13_realk*lambda

    call ltdom_init(dom, wconf%blat%dims, maxval(cmo%cutoffs))
    call ltdom_getdomain(dom, cmo%cutoffs, incl_redundant=.true.)

    nbas=cmo%nrow
    norb=cmo%ncol

    call lts_init(X, wconf%blat%dims, cmo%cutoffs, nbas, norb, .true.)
    call lts_init(Y, wconf%blat%dims, cmo%cutoffs, nbas, norb, .true.)
    call lts_init(Z, wconf%blat%dims, cmo%cutoffs, nbas, norb, .true.)
    call lts_init(d, wconf%blat%dims, cmo%cutoffs, nbas, norb, .true.)

    call mat_init(F,nbas,nbas)
    call mat_init(P,nbas,nbas)
    call mat_init(S,nbas,nbas)
    call mat_init(C,nbas,norb)
    do l1=1,dom%nelms; indx_l1=dom%indcs(l1)

       call lts_mat_init(X,-indx_l1)
       ptX=>lts_get(X,-indx_l1)
       call mat_zero(ptX)

       call lts_mat_init(Y,-indx_l1)
       ptY=>lts_get(Y,-indx_l1)
       call mat_zero(ptY)

       call lts_mat_init(Z,-indx_l1)
       ptZ=>lts_get(Z,-indx_l1)
       call mat_zero(ptZ)

       do l2=1,dom%nelms; indx_l2=dom%indcs(l2)

          call lts_copy(cmo,-indx_l2,lstatC,C)
          if (lstatC) then

             call lts_copy(fockmat,indx_l2-indx_l1,lstatF,F)
             if (.not.lstatF) call mat_zero(F)
             call mat_mul(F,C,'N','N',1.0e0_realk,1.0e0_realk,ptX)

             call lts_copy(orthmat,indx_l1,indx_l2,lstatP,P)
             if (.not.lstatP) call mat_zero(P)
             call mat_mul(P,C,'N','N',lambda,1.0e0_realk,ptY)

             call lts_copy(smat,indx_l2-indx_l1,lstatS,S)
             if (.not.lstatS) call mat_zero(S)
             call mat_mul(S,C,'N','N',1.0e0_realk,1.0e0_realk,ptZ)

          endif
          
       enddo

       i=0
       do q=1,norb
          do mu=1,nbas
             i=i+1
             ptZ%elms(i)=ptZ%elms(i)*eival(q)
          enddo
       enddo

       call lts_mat_init(d,-indx_l1)
       ptd=>lts_get(d,-indx_l1)
       call mat_copy(1.0e0_realk,ptX,ptd)
       call mat_daxpy(1.0e0_realk,ptY,ptd)
       call mat_daxpy(-1.0e0_realk,ptZ,ptd)

    enddo
    call mat_free(F)
    call mat_free(P)
    call mat_free(S)
    call mat_free(C)

    call lts_fnorm(X,Xnorm)
    call lts_fnorm(Y,Ynorm)
    call lts_fnorm(Z,Znorm)
    call lts_fnorm(d,dnorm)
    call lts_abs_max_elm(X,Xmax)
    call lts_abs_max_elm(Y,Ymax)
    call lts_abs_max_elm(Z,Zmax)
    call lts_abs_max_elm(d,dmax)
    write(luerr,*) 'Norm of FC:                ',Xnorm,' Abs max element:',Xmax
    write(luerr,*) 'Norm of lambda P0 C:       ',Ynorm,' Abs max element:',Ymax
    write(luerr,*) 'Norm of SCE:               ',Znorm,' Abs max element:',Zmax
    write(luerr,*) 'Norm of (F+lambda P0)C-SCE:',dnorm,' Abs max element:',dmax

    write(luerr,*) ''
    write(luerr,*) '***FC'
    call lts_print(X,luerr)
    write(luerr,*) ''
    write(luerr,*) '***lambda P0 C'
    call lts_print(Y,luerr)
    write(luerr,*) ''
    write(luerr,*) '***SCE'
    call lts_print(Z,luerr)
    write(luerr,*) ''
    write(luerr,*) '***(F+lambda P0)C - SCE'
    call lts_print(d,luerr)

    if (dmax > killthr) then
       write(lupri,*) 'Norm of (F+lambda P0)C-SCE:',dnorm,' Abs max element:',dmax,' > ',killthr
       write(luerr,*) 'Norm of (F+lambda P0)C-SCE:',dnorm,' Abs max element:',dmax,' > ',killthr
       call lsquit('Numerical problem in diagonalization',-1)
    endif

    call lts_free(X)
    call lts_free(Y)
    call lts_free(Z)
    call lts_free(d)

    call ltdom_free(dom)

  end subroutine wtest_scf_sol

  subroutine sanity_check_f(fullfockmat,fullSmat,fullOrthmat,luerr)
    
    type(matrix)         :: fullfockmat,fullSmat,fullOrthmat
    integer              :: luerr
    
    integer :: i
    real(realk) :: mat_sym_thr 
    
    mat_sym_thr=1.0e-10_realk
    i=mat_get_isym(fullfockmat,mat_sym_thr)
    if (i/=1) then
       if (i==4) then
          write(luerr,*) 'diag_f_to_get_cmo: full Fock matrix is zero! Threshold=',mat_sym_thr
       else
          write(luerr,*) 'diag_f_to_get_cmo: full Fock matrix is not symmetric! Threshold=',mat_sym_thr
          write(luerr,*) 'return value from mat_get_isym=',i
          write(luerr,*) 'Full Fock matrix'
          call mat_print(fullfockmat,1,fullfockmat%nrow,1,fullfockmat%ncol,luerr)
          write (*,*) 'Warning: Full Fock matrix is not symmetric!'
          write (luerr,*) 'Warning: Full Fock matrix is not symmetric!'
          !call lsquit('Full Fock matrix is not symmetric!',-1)
       endif
    endif
    i=mat_get_isym(fullSmat,mat_sym_thr)
    if (i/=1) then
       if (i==4) then
          write(luerr,*) 'diag_f_to_get_cmo: full overlap matrix is zero! Threshold=',mat_sym_thr
          call lsquit('Full overlap matrix is zero!',-1)
       else
          write(luerr,*) 'diag_f_to_get_cmo: full overlap matrix is not symmetric! Threshold=',mat_sym_thr
          write(luerr,*) 'return value from mat_get_isym=',i
          call lsquit('Full overlap matrix is not symmetric!',-1)
       endif
    endif
    i=mat_get_isym(fullOrthmat,mat_sym_thr)
    if (i/=1) then
       if (i==4) then
          write(luerr,*) 'diag_f_to_get_cmo: full orth. pot. matrix is zero! Threshold=',mat_sym_thr
       else
          write(luerr,*) 'diag_f_to_get_cmo: full orth. pot. matrix is not symmetric! Threshold=',mat_sym_thr
          write(luerr,*) 'return value from mat_get_isym=',i
          call lsquit('Full orth. pot. matrix is not symmetric!',-1)
       endif
    endif
  end subroutine sanity_check_f


  subroutine wtest_tofrom_full(lmat,ndim,luerr)
    type(lmatrixp), intent(inout) :: lmat
    integer, intent(in)        :: ndim,luerr

    type(matrix)               :: fullmat
    type(lmatrixp)             :: tmp
    type(matrix)               :: tmp1,tmp2
    logical                    :: lstat1, lstat2, test
    type(lattice_domains_type) :: dom
    integer                    :: l, indxl
    real(realk)                :: maxelm, killthr

    test = .true.
    killthr = 1.0e-10_realk
    
    call mat_init(fullmat,ndim,ndim)
    call mat_zero(fullmat)
    call lts_init(tmp,lmat%periodicdims,lmat%cutoffs,lmat%nrow,lmat%ncol,lmat%redundant,.false.)
    
    call lts_tofull(lmat,fullmat, lmat%cutoffs/2)
    call lts_fromfull(fullmat, tmp, lmat%cutoffs/2)

    write (luerr,*) ''
    write (luerr,*) '*** Test to-from full transform lmatrixp'
        
    call mat_init(tmp1,lmat%nrow,lmat%ncol)
    call mat_init(tmp2,lmat%nrow,lmat%ncol)

    call ltdom_init(dom, lmat%periodicdims, maxval(lmat%cutoffs)) 
    call ltdom_getdomain(dom, lmat%cutoffs, incl_redundant = .true.)

    do l = 1, dom%nelms; indxl = dom%indcs(l)
       call lts_copy(lmat,indxl,lstat1,tmp1)
       call lts_copy(tmp,indxl,lstat2,tmp2)
       if (.not. lstat1 .or. (.not. lstat2)) cycle
       call mat_daxpy(-1.0_realk,tmp1,tmp2)
       call mat_abs_max_elm(tmp2,maxelm)
       if (maxelm > killthr) test = .false. 
    enddo

    if (test) then
       write(luerr,*) 'wtest_tofrom_full successfull'
    else
       call lsquit('Double transform lmatrixp',-1)
    endif
    
    call mat_free(tmp1)
    call mat_free(tmp2)
    
    call mat_free(fullmat)
    call lts_free(tmp)
    
  end subroutine wtest_tofrom_full

  subroutine wtest_tofrom_full_pot(lmat,ndim,luerr)
    type(llmatrixp), intent(inout) :: lmat
    integer, intent(in)            :: ndim,luerr

    type(matrix)               :: fullmat
    type(llmatrixp)            :: tmp
    type(matrix)               :: tmp1,tmp2
    logical                    :: lstat1, lstat2
    type(lattice_domains_type) :: dom
    integer                    :: l1, l2, indx1, indx2
    real(realk)                :: maxelm, killthr

    killthr = 1.0e-10
    
    call mat_init(fullmat,ndim,ndim)
    call mat_zero(fullmat)
    call lts_init(tmp,lmat%periodicdims,lmat%cutoffs,lmat%nrow,lmat%ncol,.true.,.false.)
    
    call lts_tofull(lmat, fullmat, lmat%cutoffs)
    call lts_fromfull(fullmat, tmp, lmat%cutoffs)

    call mat_init(tmp1,lmat%nrow,lmat%ncol)
    call mat_init(tmp2,lmat%nrow,lmat%ncol)

    call ltdom_init(dom, lmat%periodicdims, maxval(lmat%cutoffs)) 
    call ltdom_getdomain(dom, lmat%cutoffs, incl_redundant = .true.)

    do l1 = 1, dom%nelms; indx1 = dom%indcs(l1)
        do l2 = 1, dom%nelms; indx2 = dom%indcs(l2)
           call lts_copy(lmat,indx1,indx2,lstat1,tmp1)
           call lts_copy(tmp,indx1,indx2,lstat2,tmp2)
           if (.not. lstat1 .or. (.not. lstat2)) cycle
           call mat_daxpy(-1.0_realk,tmp1,tmp2)
           call mat_abs_max_elm(tmp2,maxelm)
           if (maxelm > killthr) call lsquit('Double transform llmatrixp',-1)
        enddo
     enddo

    write(luerr,*) 'wtest_tofrom_full_pot successfull'
    
    call mat_free(tmp1)
    call mat_free(tmp2)
    
    call mat_free(fullmat)
    call lts_free(tmp)
    
  end subroutine wtest_tofrom_full_pot

  subroutine wtest_redundant(lmat,luerr)

    type(lmatrixp), intent(in) :: lmat
    integer, intent(in)        :: luerr

    type(lattice_domains_type) :: dom
    integer                    :: l, indxl
    type(matrix)               :: tmpp, tmpm, tmp
    logical                    :: lstat, is_hermitian
    real(realk)                :: mx

    is_hermitian = .true.
    
    call mat_init(tmpp,lmat%nrow,lmat%ncol)
    call mat_init(tmpm,lmat%nrow,lmat%ncol)
    call mat_init(tmp,lmat%nrow,lmat%ncol)
    
    call ltdom_init(dom, lmat%periodicdims, maxval(lmat%cutoffs)) 
    call ltdom_getdomain(dom, lmat%cutoffs, incl_redundant = .false.)

    do l=1,dom%nelms; indxl=dom%indcs(l)
       call lts_copy(lmat,indxl,lstat,tmpp)
       if (.not. lstat) cycle
       call lts_copy(lmat,-indxl,lstat,tmpm)
       if (.not. lstat) cycle
       call mat_trans(tmpm,tmp)
       call mat_daxpy(-1.0_realk,tmpp,tmp)
       call mat_abs_max_elm(tmp,mx)
       if (mx>1.0e-10_realk) then
          write (luerr,*) ''
          write (luerr,*) 'Lattice',indxl
          call mat_print(tmpp,1,lmat%nrow,1,lmat%ncol,luerr)
          write (luerr,*) ''
          write (luerr,*) 'Lattice',-indxl
          call mat_print(tmpm,1,lmat%nrow,1,lmat%ncol,luerr)
          is_hermitian = .false.
       endif
    enddo
    if (is_hermitian) then
       write (luerr,*) 'Matrix is hermitian'
    else
       write (luerr,*) 'Matrix is not hermitian'
    endif
       
    call ltdom_free(dom)
    call mat_free(tmpm)
    call mat_free(tmpp)
    call mat_free(tmp)
    
  end subroutine wtest_redundant

  subroutine wtest_copy_lmatrixp(src,trg)
    type(lmatrixp), intent(inout) :: src
    type(lmatrixp), intent(inout) :: trg

    type(lattice_domains_type) :: dom
    integer :: l, indx
    type(matrix), pointer :: pt_src, pt_trg

    call ltdom_init(dom,src%periodicdims,maxval(src%cutoffs))
    call ltdom_getdomain(dom,src%cutoffs,incl_redundant=src%redundant)

    do l=1,dom%nelms; indx=dom%indcs(l)
       pt_src=>lts_get(src,indx)
       if (associated(pt_src)) then
          pt_trg=>lts_get(trg,indx)
          if (.not.associated(pt_trg)) then
             call lts_mat_init(trg,indx)
             pt_trg=>lts_get(trg,indx)
          endif
          call mat_copy(1.0e0_realk,pt_src,pt_trg)
       endif
    enddo

    call ltdom_free(dom)

  end subroutine wtest_copy_lmatrixp

  subroutine wtest_connection_between_mos(cmo1,smat,cmo2,lupri,luerr)
    type(lmatrixp), intent(inout) :: cmo1
    type(lmatrixp), intent(inout) :: smat
    type(lmatrixp), intent(inout) :: cmo2
    integer, intent(in) :: lupri, luerr

    type(lattice_domains_type) :: dom
    integer :: nbas, norb, p, i
    integer :: l, indx_l, m, indx_m
    type(matrix) :: C1, S, C2, U, X
    logical :: lstat_C1, lstat_S, lstat_C2
    real(realk) :: thr, maxelm

    call ltdom_init(dom,cmo1%periodicdims,maxval(cmo1%cutoffs))
    call ltdom_getdomain(dom,cmo1%cutoffs,incl_redundant=.true.)

    nbas=cmo1%nrow
    norb=cmo1%ncol

    call mat_init(C1,nbas,norb)
    call mat_init(S,nbas,nbas)
    call mat_init(C2,nbas,norb)
    call mat_init(X,nbas,norb)
    call mat_init(U,norb,norb)

    call mat_zero(U)
    do l=1,dom%nelms; indx_l=dom%indcs(l)
       call lts_copy(cmo1,-indx_l,lstat_C1,C1)
       if (lstat_C1) then
          call mat_zero(X)
          do m=1,dom%nelms; indx_m=dom%indcs(m)
             call lts_copy(smat,indx_m-indx_l,lstat_S,S)
             if (lstat_S) then
                call lts_copy(cmo2,-indx_m,lstat_C2,C2)
                if (lstat_C2) then
                   call mat_mul(S,C2,'N','N',1.0e0_realk,1.0e0_realk,X)
                endif
             endif
          enddo
          call mat_mul(C1,X,'T','N',1.0e0_realk,1.0e0_realk,U)
       endif
    enddo

    if (norb /= nbas) then
       call mat_free(S)
       call mat_init(S,norb,norb)
    endif
    write(luerr,*) ' '
    write(luerr,*) '===== wtest_connection_between_mos:'
    write(luerr,*) 'U = C1*S*C2 - 1 :'
    call mat_assign(S,U)
    do p=1,norb
       S%elms(norb*(p-1)+p)=S%elms(norb*(p-1)+p)-1.0e0_realk
    enddo
    call mat_abs_max_elm(S,maxelm)
    thr=1.0e-8_realk
    i=mat_get_isym(S,thr)
    write(luerr,*) 'max element=',maxelm
    if (i == 1) then
       write(luerr,*) 'Within ',thr,' the matrix is symmetric'
    else if (i == 2) then
       write(luerr,*) 'Within ',thr,' the matrix is anti-symmetric'
    else if (i == 3) then
       write(luerr,*) 'Within ',thr,' the matrix is non-symmetric'
    else if (i == 4) then
       write(luerr,*) 'Within ',thr,' the matrix is zero'
    else
       write(luerr,*) 'Within ',thr,' the matrix is ?!?!? (unknown return value from mat_get_isym:',i,')'
    endif
    call mat_print(S,1,norb,1,norb,luerr)

    write(luerr,*) ' '
    write(luerr,*) '===== wtest_connection_between_mos:'
    write(luerr,*) 'U = C1*S*C2;  U^T*U - 1 = 0 ??'
    call mat_mul(U,U,'N','T',1.0e0_realk,0.0e0_realk,S)
    do p=1,norb
       S%elms(norb*(p-1)+p)=S%elms(norb*(p-1)+p)-1.0e0_realk
    enddo
    call mat_abs_max_elm(S,maxelm)
    thr=1.0e-8_realk
    i=mat_get_isym(S,thr)
    write(luerr,*) 'max element=',maxelm
    if (i == 1) then
       write(luerr,*) 'Within ',thr,' the matrix is symmetric'
    else if (i == 2) then
       write(luerr,*) 'Within ',thr,' the matrix is anti-symmetric'
    else if (i == 3) then
       write(luerr,*) 'Within ',thr,' the matrix is non-symmetric'
    else if (i == 4) then
       write(luerr,*) 'Within ',thr,' the matrix is zero'
    else
       write(luerr,*) 'Within ',thr,' the matrix is ?!?!? (unknown return value from mat_get_isym:',i,')'
    endif

    call mat_free(C1)
    call mat_free(S)
    call mat_free(C2)
    call mat_free(X)
    call mat_free(U)
    call ltdom_free(dom)

  end subroutine wtest_connection_between_mos


  subroutine wtest_projocc(projMO,dens,smat,wconf,lupri,luerr)

    type(lmatrixp),intent(inout)        :: projMO, dens, smat
    type(wannier_config), intent(inout) :: wconf
    integer,intent(in)                  :: lupri,luerr

    type(lattice_domains_type) :: dom
    type(lmatrixp)             :: tmpMO
    integer                    :: nbas
    integer                    :: l1, indx_l1, l2, indx_l2, l, indx_l
    type(matrix),pointer       :: tmp_pt,q_pt
    type(matrix)               :: dens_L1L2,S_L2L,tmp
    logical                    :: lstat_L1L2, lstat_L2L
    real(realk)                :: maxelm,thr

    nbas = projMO%nrow
    thr=1.0e-8_realk
    
    !Set up the domain d0
    call ltdom_init(dom, projMO%periodicdims, maxval(projMO%cutoffs))
    call ltdom_getdomain(dom, projMO%cutoffs, incl_redundant=.true.)

    call lts_init(tmpMO, wconf%blat%dims, projMO%cutoffs, projMO%nrow, projMO%ncol, &
         & .true., .false.)

    call mat_init(dens_L1L2,nbas,nbas)
    call mat_init(S_L2L,nbas,nbas)
    call mat_init(tmp,nbas,nbas)
    
    !Check (1- sum |Li><Li|) |0 mu>' = |0 mu>'
    loopl1: do l1 = 1, dom%nelms
       indx_l1 = dom%indcs(l1)
       call lts_mat_init(tmpMO,-indx_l1)
       tmp_pt => lts_get(tmpMO,-indx_l1)
       call mat_zero(tmp_pt)

       loopl2: do l2 = 1, dom%nelms
          indx_l2 = dom%nelms
          call lts_copy(dens,indx_l2-indx_l1,lstat_L1L2,dens_L1L2)
          if (lstat_L1L2) then
             call mat_zero(tmp)
             loopl: do l = 1, dom%nelms
                indx_l = dom%indcs(l)
                call lts_copy(smat,indx_l-indx_l2,lstat_l2l,S_l2l)
                if (lstat_l2l) then
                   q_pt => lts_get(projMO, -indx_l)
                   call mat_mul(S_L2L, q_pt,'N','N',1.0_realk,1.0_realk,tmp)
                endif
             enddo loopl
             call mat_mul(dens_L1L2,tmp,'N','N',1.0_realk,1.0_realk,tmp_pt)
          endif
       enddo loopl2
       call mat_abs_max_elm(tmp_pt,maxelm)
       if (maxelm >= thr) call lsquit('Projection of the virtual space failed',-1)
    enddo loopl1

    call mat_free(dens_L1L2)
    call mat_free(S_L2L)
    call mat_free(tmp)
    call lts_free(tmpMO)
    call ltdom_free(dom)
  end subroutine wtest_projocc

  subroutine wtest_virtspace(projMO,occMO,smat,wconf,lupri,luerr)
    type(lmatrixp), intent(inout)       :: projMO,occMO,smat
    type(wannier_config), intent(inout) :: wconf
    integer,intent(in)                  :: lupri,luerr

    type(lattice_domains_type) :: dom
    type(lmatrixp) :: tmpMO
    type(matrix),pointer :: q_pt, c_pt, tmp_pt
    type(matrix) :: s,tmp,tmp2
    logical :: lstat
    integer :: l, indx_l, m, indx_m, n, indx_n
    integer :: nbas, nocc
    real(realk) :: maxelm,thr
    logical :: test

    thr = 1.0e-6_realk
    test = .false.
    nbas = occMO%nrow
    nocc = occMO%ncol
    write(luerr,*) 'nbas=',nbas,' nocc=',nocc
    write(luerr,*) 'occMO%nrow= ',occMO%nrow,' occMO%ncol= ',occMO%ncol
    write(luerr,*) 'projMO%nrow=',projMO%nrow,' projMO%ncol=',projMO%ncol
    
    !Set up the domain d0
    call ltdom_init(dom, projMO%periodicdims, maxval(projMO%cutoffs))
    call ltdom_getdomain(dom, projMO%cutoffs, incl_redundant=.true.)

    call lts_init(tmpMO, wconf%blat%dims, projMO%cutoffs, occMO%ncol, projMO%ncol, .true.)
    
    call mat_init(s,nbas,nbas)
    call mat_init(tmp,nocc,nbas)
    
    loopl: do l = 1, dom%nelms
       indx_l = dom%indcs(l)
       call lts_mat_init(tmpMO,-indx_l)
       tmp_pt => lts_get(tmpMO,-indx_l)
       call mat_zero(tmp_pt)
       loopm: do m = 1, dom%nelms
          indx_m = dom%indcs(m)
          c_pt => lts_get(occMO,-indx_m)
          if (associated(c_pt)) then
             loopn: do n = 1, dom%nelms
                indx_n = dom%indcs(n)
                q_pt => lts_get(projMO,-indx_n)
                if (associated(q_pt)) then
                   call lts_copy(smat,indx_n-indx_m-indx_l, lstat, s)
                   if (lstat) then
                      call mat_mul(c_pt,s,'T','N',1.0_realk,0.0_realk,tmp)
                      call mat_mul(tmp,q_pt,'N','N',1.0_realk,1.0_realk,tmp_pt)
                   endif
                endif
             enddo loopn
          endif
       enddo loopm
       call mat_abs_max_elm(tmp_pt,maxelm)
       if (maxelm >= thr) then
          test = .true.
          write(luerr,*) '<Li|0mu>'', L=', indx_l,'max',maxelm
          call mat_print(tmp_pt,1,nocc,1,projMO%ncol,luerr)
          write(luerr,*) ''
       endif
    enddo loopl

    if (test) then
       call lsquit('Projected space not orthogonal',-1)
    else
       write(luerr,*) 'Projected space is orthogonal to occupied space!'
    endif

!!$    do l=1,dom%nelms
!!$       tmp_pt => lts_get(tmpMO,-indx_l)
!!$       q_pt => lts_get(projMO,-indx_l)
!!$       q_pt%elms(:) = q_pt%elms(:) - tmp_pt%elms(:)
!!$    enddo

    call lts_free(tmpMO)
    call mat_free(s)
    call mat_free(tmp)
    call ltdom_free(dom)
    
  end subroutine wtest_virtspace
end module wannier_test_module
