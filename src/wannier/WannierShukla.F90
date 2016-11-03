module wannier_shukla

  
  use precision
  use timings_module
  use wannier_types, only: &
       wannier_config, &
       bravais_lattice
  use molecule_typetype, only: &
       moleculeinfo
  use typedeftype, only: &
       daltoninput, &
       lssetting
  use lattice_storage
  use wlattice_domains, only: &
       ltdom_init, &
       ltdom_free, &
       ltdom_getdomain, &
       lattice_domains_type
  use memory_handling, only: &
       mem_alloc, mem_dealloc
  use matrix_module, only: &
       matrix, matrixp
  use matrix_operations, only: &
       mat_init, &
       mat_zero, &
       mat_identity, &
       mat_free, &
       mat_mul, &
       mat_diag_f, &
       mat_print, &
       mat_abs_max_elm, &
       mat_sqnorm2, &
       mat_section, &
       mat_daxpy, &
       mat_insert_section
  use wannier_fockMO, only: &
       w_calc_fock_mo, w_calc_fock_mo_l, w_calc_fock_shukla
  use wannier_test_module, only: &
       check_unitary_U, &
       check_unitary_G, &
       wtest_orthonormality_wspace, &
       wtest_projocc, &
       wtest_density, &
       wtest_virtspace
  use wannier_startguess_module, only: &
       wannier_orthogonalisation
  use wannier_orthpot
  use wannier_dens
  
  implicit none
  private

  public :: scf_shuklaAO, scf_shuklaMO, projectout_occspace

contains
  
  !> @brief Shukla's algorithm for the SCF iteration
  !>
  !> The Fock matrix is tranformed to MO space
  !> the orthogonalising potential is added only to the OCCUPIED orbitals
  !> The virtual orbitals are obtained as the orthogonal complement of the
  !> occupied ones
  !>
  !> @author Elisa Rebolini
  !> @date September 2016
  !> @param fockmat Fock matrix AO basis in lattice storage
  !> @param mos Input/output MO coefficients in lattice storage
  !> @param wconf  Contains the Wannier configuration
  !> @param nocc Number of occupied orbitals
  !> @param lupri Default print-unit for output
  !> @param luerr Default print-unit for termination
  
  subroutine scf_shuklaMO(fockmat, mos, dens, smat, wconf, nocc, lupri, luerr)

    type(lmatrixp), intent(inout)       :: fockmat, mos, dens, smat
    type(wannier_config), intent(inout) :: wconf
    integer, intent(in)                 :: nocc, lupri, luerr

    integer                     :: norb, nbas, ncell, ndim
    integer                     :: i, p, indx, l1, lref
    type(lattice_domains_type)  :: dom
    type(lmatrixp)              :: fockMO,occMO
    type(matrix)                :: fullfockMO,fullU,SMO,subU
    type(matrix)                :: MOocc_new,MO_old
    real(realk), pointer        :: eival(:)
    real(realk)                 :: lambda

    norb = mos%ncol
    nbas = mos%nrow
    !Nb of cells
    ncell =1
    do i = 1, fockmat%periodicdims
       ncell = ncell * (1 + 2*mos%cutoffs(i))
    enddo
    ! Size of the full Fock matrix
    ndim = ncell*norb

    !Set up the domain d0
    call ltdom_init(dom, mos%periodicdims, maxval(mos%cutoffs))
    call ltdom_getdomain(dom, mos%cutoffs, incl_redundant=.true.)

    !Transform F_mu,nu^L to F_p,q^L with L in ao cutoff
    call lts_init(fockMO, wconf%blat%dims, 2*mos%cutoffs, norb, norb, &
         & .true., .false.)
    call w_calc_fock_shukla(fockMO,wconf%orthpot_strength,fockmat,mos,wconf,nocc,lupri,luerr)

    !Tranform to full storage
    call mat_init(fullfockMO,ndim,ndim)
    call mat_zero(fullfockMO)
    call lts_tofull(fockMO,fullfockMO,mos%cutoffs)

    !Add the orthogonalising potential lambda on the occupied outside the ref cell
    lambda = wconf%orthpot_strength
    lref = (ncell-1)/2+1
    do l1 = 1,ncell
       if (l1 == lref) cycle
       do i=1,nocc
          indx = ((l1-1)*norb + i-1)*ndim + (l1-1)*norb + i
          fullfockMO%elms(indx) = fullfockMO%elms(indx) + lambda
       enddo
    enddo
    
    ! Diagonalize the modified Fock matrix
    call mat_init(fullU,ndim,ndim)
    call mem_alloc(eival,ndim) 

    ! set up "overlap" matrix (unit matrix)
    call mat_init(SMO,ndim,ndim)
    call mat_zero(SMO)
    do p=1,ndim
       SMO%elms(ndim*(p-1)+p)=1.0e0_realk
    enddo

    ! diagonalize
    call mat_diag_f(fullFockMO,SMO,eival,fullU)

    ! print eigenvalues
    write (lupri,*) 'Eigenvalues from MO diagonalization:'
    do p=1,nocc
       write (lupri,'(A8,I4,X,A,X,F16.8)') 'Epsilon',p,'=',eival(p)
    enddo
    call mem_dealloc(eival) ! no longer needed
    
    !Update occupied MOs
    call mat_init(MO_old,ndim,ndim)
    call lts_tofull(mos,MO_old,mos%cutoffs)

    call mat_init(MOocc_new,ndim,nocc)

    call mat_init(subU,ndim,nocc)
    call mat_section(fullU,1,ndim,1,nocc,subU)

    call mat_mul(MO_old,subU,'N','N',1.0e0_realk,0.0e0_realk,MOocc_new)
   
    call lts_init(occMO, wconf%blat%dims, mos%cutoffs, nbas, nocc, &
         & .true., .false.)
    call lts_zero(occMO)
    call lts_fromfull_mos(MOocc_new,occMO,nocc,nbas)

    !Lowdin Orthogonalisation of the occupied MO coefficients
    call wannier_orthogonalisation(occMO,wconf,smat,nbas,lupri,luerr)
    call wtest_orthonormality_wspace(occMO,smat,nbas,wconf,lupri,luerr)
    
    !Update density matrix
    call w_calc_dens(occMO, wconf%blat, wconf%no_redundant, dens, nocc)
    call wtest_density(dens, smat, occMO, wconf, nocc, lupri, luerr)
    
    if (norb == nocc) then
       call lts_swap_pointers(mos, occMO)
    else
       !Build the new set of virtual orbitals as the orthonormal complement
       !of the occupied orbitals
       call projectout_occspace(occMO,mos,dens,smat,wconf,lupri,luerr)
    endif

    if (wconf%debug) then
       write (luerr,*) ''
       write (luerr,*) 'Updated MOs'
       call lts_print(mos,luerr)
    endif
       
    !Deallocation
    call mat_free(subU)
    call mat_free(MO_old)
    call mat_free(MOocc_new)
    call lts_free(occMO)
    call mat_free(SMO)
    call mat_free(fullfockMO)
    call mat_free(fullU)
    call lts_free(fockMO)
    
    !Free domain d0
    call ltdom_free(dom)
    
  end subroutine scf_shuklaMO


  
  !> @brief Build the new set of virtual orbitals as the orthonormal complement
  !> @author Elisa Rebolini
  !> @date September 2016
  !>
  !> @param occMO Occupied molecular orbital coefficients nbas*nocc lmatrixp
  !> @param mos Full MO coeffs to be updated
  !> @param dens Density matrix nbas*nbas lmatrixp built from the updated occMO
  !> @param smat Overlap matrix nbas*nbas lmatrixp
  !> @param wconf Contains the Wannier configuration
  !> @param lupri Default print-unit for output
  !> @param luerr Default print-unit for termination
  subroutine projectout_occspace(occMO,mos,dens,smat,wconf,lupri,luerr)
    type(lmatrixp), intent(inout)       :: occMO, smat
    type(lmatrixp), intent(inout)       :: mos,dens
    type(wannier_config), intent(inout) :: wconf
    integer,intent(in)                  :: lupri,luerr
    
    type(lattice_domains_type) :: dom
    type(lmatrixp)             :: projMO
    type(lmatrixp)             :: virtMO 
    integer                    :: nbas, norb, nocc, nvirt
    integer                    :: l, indx_l
    type(matrix),pointer       :: occ_pt, virt_pt, full_pt
    
    nbas = occMO%nrow
    norb = mos%ncol
    nocc = occMO%ncol
    nvirt = norb - nocc

    !Set up the domain d0
    call ltdom_init(dom, occMO%periodicdims, maxval(occMO%cutoffs))
    call ltdom_getdomain(dom, occMO%cutoffs, incl_redundant=.true.)

    !Project out the occupied space
    !(1 - D S) |0 mu>
    !Get the (linearly dependant) coefficients of the basis vectors
    !|0 mu>' = sum_{L1 nu} Q^{-L1}_{nu mu} |L1 mu>
    call lts_init(projMO, wconf%blat%dims, mos%cutoffs, mos%nrow, mos%nrow, .true.)  
    call lts_zero(projMO)
    
    call w_project_occspace(projMO,occMO,smat,wconf,lupri,luerr)
    if (wconf%debug) call wtest_virtspace(projMO,occMO,smat,wconf,lupri,luerr)
      
    !Extract linearly independant basis for the virtual space
    call lts_init(virtMO, wconf%blat%dims, mos%cutoffs, nbas, nvirt, &
         & .true., .false.)
    call lts_zero(virtMO)
    call remove_lindep(projMO,virtMO,smat,lupri,luerr)
    if (wconf%debug) call wtest_virtspace(virtMO,occMO,smat,wconf,lupri,luerr)
    
    !Lowdin orthogonalisation of the new set of virtual orbitals
    call wannier_orthogonalisation(virtMO,wconf,smat,nbas,lupri,luerr)

    if (wconf%debug) call wtest_virtspace(virtMO,occMO,smat,wconf,lupri,luerr)
    
    !Recompose the full MOs in the ref cell
    loop_l: do l=1,dom%nelms
       indx_l = dom%indcs(l)
       occ_pt => lts_get(occMO, indx_l)
       virt_pt => lts_get(virtMO, indx_l)
       full_pt => lts_get(mos,indx_l)
       call mat_insert_section(occ_pt,1,nbas,1,nocc,full_pt)
       call mat_insert_section(virt_pt,1,nbas,nocc+1,norb,full_pt)
    enddo loop_l

    call lts_free(virtMO)  
    call lts_free(projMO)
    
    !Free domain d0
    call ltdom_free(dom)

  end subroutine projectout_occspace

  !> @brief |0 mu>' = sum_{L1 nu} Q^{-L1}_{nu mu} |L1 mu>
  subroutine w_project_occspace(projMO,occMO,smat,wconf,lupri,luerr)

    type(lmatrixp), intent(inout)       :: projMO,occMO,smat
    type(wannier_config), intent(inout) :: wconf
    integer                             :: lupri,luerr

    type(lattice_domains_type) :: dom, dom_d
    type(lmatrixp)             :: overlap
    integer                    :: m, indx_m, l2, indx_l2, l, indx_l
    integer                    :: nbas, nocc
    type(matrix),pointer       :: q_ptm,c_ml,c_l2l,S_L
    type(matrix)               :: S_L2,tmp
    logical                    :: lstat_L2, lstat_L1L, lstat_L2L
    
    nbas = projMO%nrow
    nocc = occMO%ncol
    
    !Set up the domain d0
    call ltdom_init(dom, projMO%periodicdims, maxval(projMO%cutoffs))
    call ltdom_getdomain(dom, projMO%cutoffs, incl_redundant=.true.)

    call ltdom_init(dom_d, projMO%periodicdims, 2*maxval(projMO%cutoffs))
    call ltdom_getdomain(dom_d, 2*projMO%cutoffs, incl_redundant=.true.)

    call lts_init(overlap, wconf%blat%dims, 2*projMO%cutoffs, nbas, nocc, .true.)
    call mat_init(s_l2,nbas,nbas)
    call mat_init(tmp,nbas,nbas)

    loopl: do l = 1, dom_d%nelms
       indx_l = dom_d%indcs(l)
       call lts_mat_init(overlap,indx_l)
       S_L => lts_get(overlap,indx_l)
       call mat_zero(S_L)
       loopl2: do l2 = 1,dom%nelms
          indx_l2 = dom%indcs(l2)
          call lts_copy(smat,indx_l+indx_l2,lstat_l2,S_L2)
          if (lstat_l2) then
             c_l2l => lts_get(occMO,-indx_l2)
             if (associated(c_l2l)) then
                call mat_mul(s_l2,c_l2l,'n','n',1.0_realk,1.0_realk,S_L)
             endif
          endif
       enddo loopl2
    enddo loopl

    do m=1,dom%nelms
       indx_m=dom%indcs(m)
       q_ptm=>lts_get(projMO,-indx_m)
       if (.not.(associated(q_ptm))) then
          call lts_mat_init(projMO,-indx_m)
          q_ptm=>lts_get(projMO,-indx_m)
       endif
       if (indx_m == 0) then
          call mat_identity(q_ptm)
       else
          call mat_zero(q_ptm)
       endif
       do l=1,dom_d%nelms
          indx_l=dom_d%indcs(l)
          c_ml=>lts_get(occMO,indx_l-indx_m)
          if (associated(c_ml)) then
             s_l=>lts_get(overlap,indx_l)
             call mat_mul(c_ml,s_l,'n','t',-1.0_realk,1.0_realk,q_ptm)
          endif
       enddo
    enddo

    call mat_free(tmp)
    call mat_free(s_l2)    
    call lts_free(overlap)
    
    call ltdom_free(dom)
    call ltdom_free(dom_d)

  end subroutine w_project_occspace
  

  !> @brief Remove linear dependency in the virtual orbitals
  !> @author Elisa Rebolini
  !> @date Sept. 2016
  !>
  !> @param[in] projMO Linearly dependent basis set for the virtual space in lattice storage
  !> @param[inout] virtMO Linearly independent basis set
  !> @param[in] smat Overlap matrix of the AO basis functions in lattice storage
  !> @param[in] lupri Default print-unit for output
  !> @param[in] luerr Default print-unit for termination
  subroutine remove_lindep(projMO,virtMO,smat,lupri,luerr)

    type(lmatrixp),intent(in)    :: projMO,smat
    type(lmatrixp),intent(inout) :: virtMO
    integer,intent(in)           :: lupri,luerr

    type(lattice_domains_type) :: dom
    type(matrix),pointer       :: q_pt1, q_pt2, virt_pt
    integer                    :: l1, indx_l1, l2, indx_l2, k, idamax
    character(len = 1)         :: c1
    integer                    :: norb,nvirt,nbas,ncell,ndim,nocc
    integer                    :: i,j,ij,info
    type(matrix)               :: Sproj, S_L1L2, matU,sigma, tmp
    real(realk),pointer        :: s2dim(:,:),vl(:,:),vr(:,:)
    real(realk),pointer        :: wr(:),wi(:),work(:)
    logical                    :: lstat_L1L2
    
    nbas = projMO%nrow
    norb = projMO%ncol
    nvirt = virtMO%ncol
    nocc = norb-nvirt
    !Nb of cells
    ncell =1
    do i = 1, projMO%periodicdims
       ncell = ncell * (1 + 2*projMO%cutoffs(i))
    enddo
    ! Size of the full matrix
    ndim = ncell*norb

    !Set up the domain d0
    call ltdom_init(dom, projMO%periodicdims, maxval(projMO%cutoffs))
    call ltdom_getdomain(dom, projMO%cutoffs, incl_redundant=.true.)

    !Compute the overlap of the projected basis in the ref cell
    call mat_init(Sproj,nbas,nbas)
    call mat_zero(Sproj)

    call mat_init(tmp,nbas,nbas)
    call mat_init(S_L1L2,nbas,nbas)
    loopl1: do l1=1, dom%nelms
       indx_l1 = dom%indcs(l1)
       q_pt1 => lts_get(projMO,-indx_l1)
       if (associated(q_pt1)) then
          loopl2: do l2 = 1,dom%nelms
             indx_l2 = dom%indcs(l2)
             q_pt2 => lts_get(projMO,-indx_l2)
             if (associated(q_pt2)) then
                call lts_copy(smat,indx_l1-indx_l2,lstat_L1L2,S_L1L2)
                if (lstat_l1l2) then
                   call mat_mul(q_pt2,S_L1L2,'T','N',1.0_realk,0.0_realk,tmp)
                   call mat_mul(tmp,q_pt1,'N','N',1.0_realk,1.0_realk,Sproj)
                endif
             endif
          enddo loopl2
       endif
    enddo loopl1
    call mat_free(S_L1L2)
    call mat_free(tmp)
        
    !Transform to 2D array
    call mem_alloc(s2dim,nbas,nbas)
    s2dim(:,:) = 0.0_realk
    do i = 1, nbas
       do j = 1, nbas
          ij = (j-1)*nbas + i
          s2dim(i,j) = Sproj%elms(ij)
       enddo
    enddo
 
    !Diagomalisation
    call mem_alloc(wr,nbas)
    call mem_alloc(wi,nbas)
    call mem_alloc(vl,nbas,nbas)
    call mem_alloc(vr,nbas,nbas)
    call mem_alloc(work,4*nbas)
    vr(:,:) = 0.0_realk
    call dgeev('N','V', nbas, s2dim, nbas, wr, wi, vl, 1, vr, &
         nbas, work, 4*nbas, info)
    if (info /= 0) then
       write (*,*) 'DGEEV failed in remove_lindep with info =',info
       call lsquit('DGEEV in remove_lindep',-1)
    endif
    
    call sort_virt(vr,wr,nbas,lupri,luerr)

    !Extract the virtual space eigenvectors and eigenvalues
    !a.k.a. corresponding to the nvirt biggest eigenvalues
    call mat_init(matU,nbas,nvirt)
    call mat_zero(matU)
    do j = 1, nvirt
       do i = 1,nbas
          ij = (j-1)*nbas + i
          matU%elms(ij) = vr(i,j)/sqrt(wr(j))
       enddo
    enddo

    !Construct the virtual space basis
    loopl: do l1 = 1, dom%nelms
       indx_l1 = dom%indcs(l1)
       q_pt1 => lts_get(projMO,indx_l1)
       call lts_mat_init(virtMO,indx_l1)
       virt_pt => lts_get(virtMO,indx_l1)
       call mat_mul(q_pt1,matU,'N','N',1.0_realk,0.0_realk,virt_pt)
    enddo loopl

    call mat_free(matU)
    call mem_dealloc(wr)
    call mem_dealloc(wi)
    call mem_dealloc(vl)
    call mem_dealloc(vr)
    call mem_dealloc(work)
    call mem_dealloc(s2dim)
    call mat_free(Sproj)

    call ltdom_free(dom)
            
  end subroutine remove_lindep

  !> @brief Sort the eigenvectors by increasing overlap
  subroutine sort_virt(U,sigma,nbas,lupri,luerr)

    integer, intent(in)                :: nbas,lupri,luerr
    real(realk),pointer, intent(inout) :: U(:,:)
    real(realk),pointer, intent(inout) :: sigma(:)

    integer :: i, Location 

    do i=1,nbas
       Location = FindMax(sigma, i, nbas)
       call dswap(sigma,i,location,nbas)
       call d2swap(U,i,location,nbas)
    enddo

  end subroutine sort_virt

  
  !> @brief returns the location of the maximum in the section between StartIndx and EndIndx.
  integer function  FindMax(x, StartIndx, EndIndx)
    implicit  none
    real(realk), dimension(1:), intent(IN) :: x
    integer, intent(IN)                    :: StartIndx, EndIndx
    real(realk)                            :: Mx
    integer                                :: Location
    integer                                :: i

    Mx = x(StartIndx)           ! assume the first is the max
    Location = StartIndx        ! record its position
    do i = StartIndx+1, EndIndx ! start with next elements
       if (x(i) > Mx) then      !   if x(i) greater than the max?
          Mx = x(i)             !      Yes, a new max found
          Location = i          !      record its position
       end if
    end do
    FindMax = Location          ! return the position
  end function  FindMax

  !> @ brief swaps the values of its two formal arguments of type real(realk)
  subroutine  dswap(x, a, b, n)
    implicit  none
    integer, intent(in)        :: n
    integer, intent(IN)        :: a, b
    real(realk), intent(inout) :: x(n)

    real(realk)                :: tmp

    tmp = x(a)
    x(a) = x(b)
    x(b) = tmp

  end subroutine  dswap

  !> @brief swaps the column a and b of a 2d array of type real(realk)
  subroutine  d2swap(x, a, b, n)
    implicit  none
    integer, intent(in)               :: n
    integer, intent(IN)               :: a, b
    real(realk), intent(inout)        :: x(n,n)

    real(realk),pointer        :: tmp(:)

    call mem_alloc(tmp,n)
    tmp = x(:,a)
    x(:,a) = x(:,b)
    x(:,b) = tmp
    call mem_dealloc(tmp)
  end subroutine  d2swap


  
  subroutine scf_shuklaAO(fockmat, smat, orthmat, &
            &  mos, timings, wconf, lupri, luerr)

    type(llmatrixp), intent(inout)      :: Orthmat
    type(lmatrixp), intent(inout)       :: Fockmat, Smat
    type(lmatrixp), intent(inout)       :: mos
    type(timings_type), intent(inout)   :: timings
    type(wannier_config), intent(inout) :: wconf
    integer                             :: lupri,luerr

    integer              :: ao_cutoffs(3)
    integer              :: nbas,ncell,ndim,i
    type(matrix)         :: fullfockmat,fullSmat,fullOrthmat,fullmos
    real(realk), pointer :: eival(:)
    
    ! AO cutoffs as defined in input
    ao_cutoffs = wconf%ao_cutoff

    !Number of basis functions per cell
    nbas = mos%nrow
    
    ! First transform pot, S and F matrices to full matrices
    ncell =1
    do i = 1, fockmat%periodicdims
       ncell = ncell * (1 + 2*ao_cutoffs(i))
    enddo
    ! Size of the full Fock, overlap and orth. pot. matrices
    ndim = ncell*fockmat%nrow

    call mat_init(fullfockmat,ndim,ndim)
    call mat_zero(fullfockmat)

    call mat_init(fullSmat,ndim,ndim)
    call mat_zero(fullSmat)

    call mat_init(fullOrthmat,ndim,ndim)
    call mat_zero(fullOrthmat)
    
    ! The overlap matrix has smaller cutoffs, but still need to be
    ! expanded in the same space as the Fock matrix
    call timings_start(timings, 'SCFLOOP - P0, S, F to full')
    call lts_tofull(fockmat,fullfockmat,fockmat%cutoffs/2)
    call lts_tofull(Smat,fullSmat,fockmat%cutoffs/2)
    call lts_tofull(Orthmat,fullOrthmat,fockmat%cutoffs/2)
    call timings_stop(timings, 'SCFLOOP - P0, S, F to full')

    ! add the potential to the fock matrix
    call mat_daxpy(wconf%orthpot_strength, fullOrthmat, fullFockmat)
    call mat_free(fullOrthmat) ! not needed anymore

    ! Diagonalize the matrices
    call mat_init(fullmos,ndim,ndim)
    call mem_alloc(eival,ndim) 

    call timings_start(timings, 'SCFLOOP - Diag F')
    call mat_diag_f(Fullfockmat,fullSmat,eival,fullmos)
    call timings_stop(timings, 'SCFLOOP - Diag F')

    ! Back transform the occupied MO coefficients to lattice-type matrix
    call lts_zero(mos)
    call select_occmos(fullmos,mos,wconf%nocc,luerr)
    call wannier_orthogonalisation(mos,wconf,smat,mos%nrow,lupri,luerr)

    write(lupri,*) ''
    write(lupri,*) 'Occupied Eigenvalues:'
    do i=1,wconf%nocc
       write (lupri,'(A8,I2,X,A,X,F12.8)') 'Epsilon',i,'=',eival(i)
    enddo
    
    write(luerr,*) ''
    write(luerr,*) 'Occupied Eigenvalues:'
    do i=1,wconf%nocc
       write (luerr,'(A8,I2,X,A,X,F12.8)') 'Epsilon',i,'=',eival(i)
    enddo
    write(luerr,*) ''
    write(luerr,*) 'Eigenvectors'
    call lts_print(mos,luerr)
    
    call mem_dealloc(eival)
    call mat_free(fullmos)

    call mat_free(fullSmat)
    call mat_free(fullfockmat)
    
  end subroutine scf_shuklaAO


  !> @brief Selct the MO coefficients localized within the ref cell 
  !> @author Elisa Rebolini
  !> @date 11-2015
  !> Select the first N column of the fullCmo matrix and transform them
  !> to the lmatrixp tyoe
  !> @param fullCmo full MO coefficient matrix
  !> @param Cmo MO coefficient localized on the reference cell
  subroutine select_occmos(fullCmo,Cmo,nocc,luerr)
    
    type(matrix), intent(in)      :: fullCmo
    type(lmatrixp), intent(inout) :: Cmo
    integer,intent(in)            :: nocc,luerr
    
    type(matrix) :: subCmo
    type(matrix) :: tmp
    
    call mat_init(subCmo,fullCmo%nrow,nocc)
    call mat_zero(subCmo)
    
    call mat_section(fullCmo,1,fullCmo%nrow,1,nocc,subCmo)
    
    call lts_zero(Cmo)
    call lts_fromfull_mos(subCmo,Cmo,nocc,Cmo%nrow)
    
    call mat_free(subCmo)
  end subroutine select_occmos

end module wannier_shukla
