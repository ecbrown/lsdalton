!> @file Subroutines for testing s.r. connected to the Wannier scf code.
module wannier_test_module
  !#ifdef RUN_WANNIER_TESTS
  use precision
  use wannier_types, only: bravais_lattice
  use wannier_utils, only: wu_coortoindx, wu_indxtocoor, wu_indxtolatvec
  use wlattice_domains, only: ltdom_init, ltdom_free, ltdom_getdomain, &
       & lattice_domains_type
  use lattice_storage!, only: lmatrixarrayp, lts_load, lts_store, lts_get
  use matrix_module, only: matrix
  use matrix_operations!, only: mat_print

  implicit none
  private
  public :: wtest_lmatrixarray_storage, wtest_print_lmatarray_stored, &
       wannier_test_mos, wannier_test_density, &
       wtest_orthonormality_wspace,  wtest_orthogonalising_potential, &
       wtest_density
contains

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
  subroutine wannier_test_mos(mos,smat)
    use lattice_storage, only: lts_tofull, lts_print
    use matrix_operations

    implicit none

    type(lmatrixp), intent(inout) :: mos,smat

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

    call lts_tofull(mos,fullmos,cutoff)
    
    call mat_init(fullsmat,nrow,nrow)
    call mat_zero(fullsmat)

    call lts_tofull(smat,fullsmat,cutoff)

    call mat_init(tmp1,ncol,nrow)
    call mat_zero(tmp1)

    call mat_init(tmp2,ncol,ncol)
    call mat_zero(tmp2)

    call mat_mul(fullmos,fullsmat,'T','N',1.0_realk,0.0_realk,tmp1)

    call mat_mul(tmp1,fullmos,'N','N',1.0_realk,0.0_realk,tmp2)

    write(*,*) ''
    write(*,*) 'Sanity Check: MO^dagger S MO = Identity'

    call mat_print(tmp2,1,ncol,1,ncol,6)

    call mat_free(tmp1)
    call mat_free(tmp2)
    call mat_free(fullsmat)
    call mat_free(fullmos)

  end subroutine wannier_test_mos



  !> @brief test if the trace of the density matrix is equal to the nb of electrons
  subroutine wannier_test_density(dens,smat)
    use lattice_storage, only: lts_tofull
    use matrix_operations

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

    call lts_tofull(dens,fulldens,maxval(dens%cutoffs))

    write (*,*) ''
    write (*,*) 'Density matrix'
    call mat_print(fulldens,1,ndim,1,ndim,6)
    
    write (*,*) ''
    write (*,*) 'Density matrix'
    call lts_print(dens,6)
    
    call mat_init(fullsmat,ndim,ndim)
    call mat_zero(fullsmat)

    call lts_tofull(smat,fullsmat,maxval(dens%cutoffs))

    call mat_init(tmp,ndim,ndim)
    call mat_zero(tmp)

    call mat_mul(fulldens,fullsmat,'N','T',1.0_realk,0.0_realk,tmp)

    write(*,*) 'Sanity Check: Trace of the density matrix',mat_tr(tmp)/ncell
    write(*,*) tmp%elms(1)
    

    call mat_free(fulldens)
    call mat_free(fullsmat)
    call mat_free(tmp)

  end subroutine wannier_test_density

  subroutine wtest_density(dens, smat, wconf, lupri, luerr)
    use wannier_types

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
    
  end subroutine wtest_density
  
  !> @brief Test the orthonormality of the MOs in Wannier space
  subroutine wtest_orthonormality_wspace(mos,smat,nbast,wconf,lupri,luerr)
    use wannier_types
	 use matrix_operations, only:  mat_sqnorm2
    
    type(lmatrixp), intent(inout)       :: mos, smat
    type(wannier_config), intent(inout) :: wconf
    integer,intent(in)                  :: nbast,lupri,luerr

    type(lattice_domains_type) :: dom
    type(matrix) :: C_M,C_N,S_ML1NL2,tmp,mat_test
    logical :: lstat_M, lstat_N, lstat_S
    integer :: m, n, indx_m, indx_n
    integer :: l1, l2, indx_l1, indx_l2
    integer :: indx_ml1, indx_ml2

    !Initailization of the domain d0
    call ltdom_init(dom, wconf%blat%dims, maxval(mos%cutoffs))
    call ltdom_getdomain(dom, mos%cutoffs, incl_redundant=.true.)

    !Allocation of the lattice matrices
    call mat_init(C_M, mos%nrow, mos%ncol)
    call mat_init(C_N, mos%nrow, mos%ncol)
    call mat_init(S_ML1NL2, mos%nrow, mos%ncol)
    call mat_init(tmp, mos%nrow, mos%ncol)
    call mat_init(mat_test, mos%nrow, mos%ncol)
    call mat_zero(mat_test)

    loop_l1: do l1 = 1, dom%nelms
       indx_l1 = dom%indcs(l1)
       !write (*,*) 'L1',indx_l1
       loop_l2: do l2 = 1, dom%nelms
          indx_l2 = dom%indcs(l2)
          !write (*,*) 'L2',indx_l2
          loop_m: do m = 1, dom%nelms
             indx_m = dom%indcs(m)
             !write (*,*) 'M',indx_m
             call mat_zero(C_M)
             call lts_copy(mos,indx_m,lstat_M,C_M)
             
             loop_n: do n=1, dom%nelms
                indx_n = dom%indcs(n)
                !write (*,*) 'N',indx_N
                call mat_zero(C_N)
                call lts_copy(mos,indx_n,lstat_N,C_N)
                
                call mat_zero(S_ML1NL2)
                call lts_copy(Smat,(indx_n -indx_m + indx_l2-indx_l1),lstat_S,S_ML1NL2)

                if (.not. (lstat_M .and. lstat_N .and. lstat_S)) cycle
                
                call mat_mul(C_M,S_ML1NL2,'T','N',1.0_realk,0.0_realk,tmp)
                call mat_mul(tmp,C_N,'N','N',1.0_realk,1.0_realk,mat_test)
                
             enddo loop_n
          enddo loop_m

          write (luerr,*) 'Test orthonormality in Wspace', indx_l1, indx_l2
          !if (maxval(mat_test%elms > 1e-6_realk) then
          !call mat_print(mat_test,1,mos%nrow, 1,mos%ncol,6)
          write (luerr, *) mat_sqnorm2(mat_test)
          call mat_zero(mat_test)
          !endif
          
       enddo loop_l2
    enddo loop_l1
    
    
    !Free the lattice matrices
    call mat_free(C_M)
    call mat_free(C_N)
    call mat_free(S_ML1NL2)
    call mat_free(tmp)
    call mat_free(mat_Test)
    
    !Free the domain
    call ltdom_free(dom)
    
  end subroutine wtest_orthonormality_wspace

  subroutine wtest_orthogonalising_potential(orthpot,smat,mos,nbast,wconf)
    use wannier_types
    
    type(llmatrixp)                     :: orthpot
    type(lmatrixp)                      :: smat, mos
    integer                             :: nbast
    type(wannier_config), intent(inout) :: wconf

    type(lattice_domains_type) :: dom
    type(matrix) :: C_L1, C_L2, S_NL1, S_L2M, P_L1L2
    type(matrix) :: tmp, tmp2, tmp3, tmp_sum
    logical :: lstat_L1, lstat_L2, lstat_L1L2
    integer :: l1, l2 , m, n
    integer :: indx_l1, indx_l2, indx_m, indx_n, r

    r=1
    
    !Initailization of the domain d0
    call ltdom_init(dom, wconf%blat%dims, maxval(mos%cutoffs))
    call ltdom_getdomain(dom, mos%cutoffs, incl_redundant=.true.)

    !Allocation of the lattice matrices
    call mat_init(C_L2, mos%nrow, mos%ncol)
    call mat_init(C_L1, mos%nrow, mos%ncol)
    !call mat_init(S_NL1, mos%nrow, mos%ncol)
    !call mat_init(S_L2M, mos%nrow, mos%ncol)
    call mat_init(P_L1L2, mos%nrow, mos%ncol)
    
    call mat_init(tmp, mos%nrow, mos%ncol)
    call mat_init(tmp_sum, mos%nrow, mos%ncol)
    call mat_zero(tmp_sum)
    
    loop_l1: do l1 = 1, dom%nelms
       indx_l1 = dom%indcs(l1)
       loop_l2: do l2 = 1, dom%nelms
          indx_l2 = dom%indcs(l2)
          
          call mat_zero(P_L1L2)
          call lts_copy(orthpot,indx_l1,indx_l2,lstat_L1L2,P_L1L2)
          
          call mat_zero(C_L1)
          call lts_copy(mos,indx_l1-r,lstat_L1,C_L1)
                
          call mat_zero(C_L2)
          call lts_copy(mos,indx_l2-r,lstat_L2,C_L2)
                
          if (.not. (lstat_L1 .and. lstat_L2 .and. lstat_L1L2)) cycle
                
          call mat_mul(C_L1,P_L1L2,'T','N',1.0_realk,0.0_realk,tmp)
          call mat_mul(tmp,C_L2,'N','N',1.0_realk,1.0_realk,tmp_sum)

           
       enddo loop_l2
    enddo loop_l1

    write (*,*) ''
    write (*,*) 'Test orthonormalizing potential'
    call mat_print(tmp_sum,1,mos%nrow, 1,mos%ncol,6)
    write (*,*) ''
    
    !Free the lattice matrices
    call mat_free(C_L1)
    call mat_free(C_L2)
    call mat_free(P_L1L2)
    call mat_free(tmp)
    call mat_free(tmp_sum)
    
    !Free the domain
    call ltdom_free(dom)
    
  end subroutine wtest_orthogonalising_potential
end module wannier_test_module


