!> @file Main module for generation of A Priori Wannier Functions.
!
module wannier_main

#define RUN_WANNIER_TESTS

  use precision
  use wannier_types, only: &
       wannier_config, &
       bravais_lattice
  use molecule_typetype, only: &
       moleculeinfo
  use typedeftype, only: &
       daltoninput, &
       lssetting
  use wlattice_domains, only: ltdom_init, &
       ltdom_free, &
       ltdom_getlayer, &
       lattice_domains_type, &
       ltdom_getdomain, &
       ltdom_getintersect, &
       ltdom_contains
  use lattice_storage
  use matrix_module, only: &
       matrix
  use timings_module
  use memory_handling, only: mem_alloc, mem_dealloc
  use wannier_fmm, only: &
       wcalc_nucmom, &
       wfmm_multipole_expansion, &
       wfmm_form_tlattice
  use wannier_ao_integrals, only: &
       wcalc_nucpot, &
       wcalc_nucattrc, &
       wcalc_tmat, &
       w_init_maxgab, &
       wcalc_smat, &
       wcalc_oneptoper
  use wannier_utils, only: &
       wu_indxtocoor, &
       wu_indxtolatvec
  use wannier_test_module
  use wannier_fock, only: &
       w_calc_fockmat, ao_integrals, fmm_tensors
  use wannier_orthpot
  use wannier_startguess_module
  use matrix_operations, only: &
       mat_daxpy, &
       mat_free, &
       mat_init, &
       mat_mul, &
       mat_zero, &
       mat_dotproduct, &
       mat_abs_max_elm, &
       mat_trans
  use configurationType
  use typedeftype, only: lsitem
  use av_utilities, only: util_HistoryStore, queue_init  
  use wannier_bandstructure_tools, only: wannier_bandstructure_sample_kspace
  use davidson_settings
  use wannier_localisation
  use wannier_HF
 
  implicit none
  private
  public :: wannier_driver, wannier_startguess

contains

  !> @brief Driver for A priori Wannier-based scf calculations
  !> @author Karl R Leikanger
  !> @date 2015
  !> @param Cmo Starting guess molecular orbital coefficients
  !> @param daltoninp Contains information about the input
  !> @param lsset Contains information about the integral settings
  !> @param wconf Contains the Wannier configuration
  !> @param nbast Number of basis functions
  !> @param nocc Number of occupied MOs
  !> @param lupri Default print-unit for output
  !> @param luerr Default print-unit for termination
  subroutine wannier_driver(Cmo,daltoninp, lsset, wconf, orbloc_info,nocc,nbast, lupri, luerr)

    use matrix_operations, only: mat_print ! todo debug purp., remove!
    use wannier_utils, only: wu_coortoindx

    type(matrix),intent(in)             :: Cmo
    type(wannier_config), intent(inout) :: wconf
    type(RedSpaceItem)                  :: orbloc_info
    type(daltoninput), intent(inout)    :: daltoninp
    type(lssetting), intent(inout)      :: lsset
    integer, intent(in)                 :: lupri, luerr, nbast, nocc
    type(lmatrixp)                      :: dens !needed for bandstructure
    !real(realk) :: kpoints(3, 3) !used for bandstructure caluclations

    !> Time calculations
    type(timings_type) :: timings
    !> MO - coefficients
    type(lmatrixp) :: mos, mol_mos
    !> Related to FMM - Coulomb farfield calculations
    type(fmm_tensors) :: fmmt
    !> AO - integrals, T, S, ...
    type(ao_integrals) :: aoint
    !> The cartesian moments x, y, z, x^2 + y^2 + z^2 in the mo basis.
    type(matrix) :: carmom(4), fullmos
    integer :: i, ncell, ndim
    !> Dumping to file
    integer :: iounit
    character(80) :: filename

    !wconf%debug=.true.

    call timings_init(timings, 100, lupri, 2)
    
    mos = w_init_cmat(Cmo, daltoninp%molecule, wconf%blat, nbast, wconf%ao_cutoff, lupri)

    aoint%maxgab = w_init_maxgab( &
         & lsset, daltoninp%molecule, wconf%blat, nbast, timings, &
         & wconf%screening_thr, lupri, luerr)

    aoint%smat = wcalc_smat( &
         & lsset, daltoninp%molecule, wconf%blat, nbast, wconf%ao_cutoff, timings, & 
         & wconf%screening_thr, lupri, luerr)
    
    if (wconf%debug) then
       write (luerr,*) ''
       write (luerr,*) '*** Overlap matrix'
       call lts_print(aoint%smat,luerr)
       write (luerr,*) ''
       write (luerr,*) '*** MO coefficients before orthogonalisation'
       call lts_print(mos,luerr)
    endif
    
    call wannier_orthogonalisation(mos,wconf,aoint%smat,nbast,lupri,luerr)
    
    if (wconf%debug) then
       write (luerr,*) ''
       write (Luerr,*) '*** MO coefficients after orthogonalisation'
       call lts_print(mos,luerr)
    endif
    
    !write (*,*) '*** Localisation'
    !call w_localisation(mos, nbast, nbast, daltoninp, wconf, lsset, &
    !     &orbloc_info, timings, lupri, luerr)
    !write (*,*) '*** End localisation'
    
    aoint%oneptoper = wcalc_oneptoper( &
         & lsset, aoint%maxgab, daltoninp%molecule, &
         & wconf%blat, nbast, timings, wconf%nf_cutoff, wconf%screening_thr, &
         & lupri, luerr)
    call lts_newcutoff(aoint%oneptoper, mos%cutoffs)  ! quickfix todo proper fix  

    aoint%enn = wcalc_nucpot(lsset, daltoninp%molecule, wconf%blat, &
         & wconf%nf_cutoff, timings, lupri, luerr) 

!!$    fmmt%nucmom => wcalc_nucmom(daltoninp%molecule, wconf%fmm_lmax, timings, lupri) 
!!$
!!$    fmmt%sphmom = wfmm_multipole_expansion(wconf%blat, lsset, aoint%maxgab, &
!!$         & nbast, daltoninp%molecule, wconf%fmm_lmax, timings, wconf%screening_thr, &
!!$         & lupri, luerr)
!!$
!!$    fmmt%tlat => wfmm_form_tlattice(20, wconf%fmm_lmax, .false., wconf%blat, &
!!$         & wconf%nf_cutoff, timings, lupri)  ! numits = 20, square_intermed = .false. 

    call wannier_scf_loop(mos, nbast, nocc, aoint, fmmt, daltoninp%molecule, &
         & lsset, wconf, timings, lupri, luerr)
    
    write (lupri,*) '*** Localisation'
    call w_localisation(mos, nbast, nocc, daltoninp, wconf, lsset, &
         &orbloc_info, timings, lupri, luerr)
    if (wconf%debug) then
       write (luerr,*) ''
       write (luerr,*) '*** MO coefficients after localisation'
       call lts_print(mos,luerr)
    endif

    write (lupri,*) '*** End localisation'
    
!!$    !dens = w_init_dens(mos, wconf%blat)
!!$    
!!$    !call w_calc_dens(mos, wconf%blat, dens, nocc)
!!$
!!$    !kpoints(:,1) = [0,0,0] !gamma point
!!$    !kpoints(:,2) = [1,1,1] !arbitrary point
!!$    !kpoints(:,3) = [0,0,0] !gamma point
!!$    !call wannier_bandstructure_sample_kspace(mos, nbast, aoint, fmmt, daltoninp%molecule, &
!!$    !     & lsset, wconf, timings, lupri, luerr, dens, kpoints, 5)
!!$

    !todo use lsdalton routines for getting an iounit
    iounit=28
    filename='wannier.mos'
    open(UNIT=iounit,FILE=filename,FORM="FORMATTED",STATUS="REPLACE",ACTION="WRITE")
    call dump_wannier(iounit,mos,aoint%smat,nocc,nbast)
    close(iounit)
    
    call timings_print(timings, 'Wannier SCF')
    call timings_free(timings)

    call lts_free(mos)
    call lts_free(aoint%maxgab)
    call lts_free(aoint%smat)
    call lts_free(aoint%oneptoper)
!    call lts_free(fmmt%sphmom)
!    call mem_dealloc(fmmt%nucmom)
!    call mem_dealloc(fmmt%tlat)

  contains

    subroutine dump_wannier(iounit,mos,smat,nocc,nbast)
      implicit none
      integer :: iounit,nocc,nbast
      type(lmatrixp) :: mos,smat

      write (iounit,*) 'NOCC =',nocc
      write (iounit,*) 'NBAST=',nbast
      write (iounit,*) ''
      write (iounit,*) '*** Molecular Coefficients ***'
      call lts_print(mos,iounit)
      write (iounit,*) '*** Overlap Matrix ***'
      call lts_print(smat,iounit)
      
    end subroutine dump_wannier
    
  end subroutine wannier_driver

  !> @brief SCF loop over a priori Wannier orbitals.
  !> use an orthogonalisation potential of strength lambda=10^4
  !> @author Karl R Leikanger and Elisa Rebolini
  !> @date 2015
  !> @param mos MO coefficients
  !> @param nbast Number of basis functions
  !> @param nocc Number of occupied MOs
  !> @param aoint AO integrals
  !> @param fmmt FMM tensor
  !> @param refcell Description of the reference cell
  !> @param lsset Information on the integral setttings
  !> @param wconf Wannier configutation
  !> @param timings Timings for the calculation
  !> @param lupri Default print-unit for output
  !> @param luerr Default print-unit for termination
  subroutine wannier_scf_loop(mos, nbast, nocc, aoint, fmmt, refcell, &
       & lsset, wconf, timings, lupri, luerr)

    use matrix_operations, only: mat_print ! todo for debug., remove!
    use wannier_utils, only: wu_coortoindx ! todo f...

    integer, intent(in) :: nbast, nocc, lupri, luerr
    type(moleculeinfo), intent(in) :: refcell
    type(lssetting), intent(inout) :: lsset
    type(ao_integrals), intent(inout) :: aoint
    type(fmm_tensors), intent(inout) :: fmmt
    type(wannier_config), intent(inout) :: wconf
    type(timings_type), intent(inout) :: timings
    type(lmatrixp), intent(inout) :: mos

    type(matrix), pointer :: matp  ! todo delete, for debug

    logical :: iterate
    type(lmatrixp) :: dens, fockmat
    type(llmatrixp) :: orthpot, myorthpot  ! should be input
    type(matrix) :: fullorthpot, myfullorthpot, fullothrpotsquared, fullmos, tmp
    integer :: i,ncell,ndim,maxiter
    real(realk) :: EHF,EHFold,threshHF

    !todo this should be input
    maxiter=25
    threshHF=1.0D-5
    
    write (lupri,*) ''
    write (lupri,*) ' ===== Entering Wannier SCF Loop ====='

    if (wconf%debug) then
       call wtest_orthonormality_wspace(mos,aoint%smat,nbast,wconf,lupri,luerr)
    endif
       
    call lts_init( &
        & orthpot, wconf%blat%dims, mos%cutoffs, mos%nrow, mos%ncol, .true.)  

   ! Allocation and initial calculation of density and Fock matrices
   ! NB: the density matrix is expanded on twice as many lattice cells
   ! as the MO coefficients 
    dens = w_init_dens(mos, wconf%blat)
    call lts_init(fockmat, wconf%blat%dims, mos%cutoffs, nbast, nbast, &
         & .false., .false.)  

    call w_calc_dens(mos, wconf%blat, dens, nocc)

    if (wconf%debug) then
       call wtest_density(dens, aoint%smat, wconf, lupri, luerr)
    endif

    !todo this should be input
    !call dump_lmatrixp_to_disk(dens,1001,'wdens.restart')
    
    call w_calc_fockmat( refcell, dens, lsset, aoint, fmmt, wconf, &
         & timings, fockmat, lupri, luerr)
    
    if (wconf%debug) then
       write (luerr,*) ''
       write (luerr,*) '***Fock Matrix'
       call lts_print(fockmat,luerr)
    endif

    i=1
    EHFold=0.0_realk
    iterate = .true.
    scfloop: do while (iterate .and. (i <= maxiter))

       write (lupri,*) ''
       write (lupri,*) '*****************************************************************************'
       write (lupri,*) '* Iteration ',i
       write (lupri,*) '*****************************************************************************'
       write (lupri,*)
       
       ! calculate the orth pot
       call timings_start(timings, 'SCFLOOP orthpot')
       call w_calc_orthpot_alternative_2(mos, wconf%blat, orthpot, aoint%smat, wconf%screening_thr)
       call timings_stop(timings, 'SCFLOOP orthpot')

       if (wconf%debug) then
          call wtest_orthogonalising_potential(orthpot,aoint%smat,mos,nbast,wconf)
       endif
          
       ! add the orth. pot. to the Fock matrix and diagonalise it   
       call diag_f_to_get_cmo(fockmat, aoint%smat, orthpot, &
            & wconf%orthpot_strength, mos, timings, wconf, lupri, luerr)

       if (wconf%debug) then
          !call wtest_orthonormality_wspace(mos,aoint%smat,nbast,wconf)
          call wannier_test_mos(mos,aoint%smat)
       endif
       
       !compute the new density and fock matrices
       call w_calc_dens(mos, wconf%blat, dens, nocc)
      
       if (wconf%debug) then
          call wtest_density(dens, aoint%smat, wconf, lupri, luerr)
       endif

       call w_calc_fockmat( refcell, dens, lsset, aoint, fmmt, wconf, &
            & timings, fockmat, lupri, luerr)

       EHF=wannier_HF_energy(dens, fockmat, aoint%enn, aoint%oneptoper, wconf, lupri, luerr)

       write (lupri,*) 'Change in EHF',abs(EHF- EHFold)
       if (abs(EHF- EHFold)<threshHF) then
          iterate = .false.
          write (lupri,*) ''
          write (lupri,*) 'Wannier SCF Converged'
          write (lupri,*) 'Final HF energy', EHF
       endif
       EHFold=EHF
       i=i+1
    enddo scfloop

    write (lupri,*) ''
    write (lupri,*) ' ===== Exiting Wannier SCF Loop ====='
    
    call lts_free(dens)
    call lts_free(orthpot)
    call lts_free(fockmat)

  end subroutine wannier_scf_loop



  !> @brief Initiate storage for the density matrix
  !> @param mos lmatrixp type. Not directly relevant, but contains all info 
  !> that is needed to set up the dens matrix.
  !> @param blat Definition of bravais lattice
  !> @author Karl Roald Leikanger
  function w_init_dens(mos, blat) result(dens)
    type(lmatrixp), intent(in) :: mos
    type(bravais_lattice), intent(in) :: blat
    type(lmatrixp) :: dens

    type(lattice_domains_type) :: dom
    integer :: i, indx

    call lts_init(dens, blat%dims, 2*mos%cutoffs, mos%nrow, mos%ncol, redundant=.false.)
    ! todo redundant=false ?
    call ltdom_init(dom, blat%dims, 2*maxval(mos%cutoffs))

    call ltdom_getdomain(dom, 2*mos%cutoffs, [0, 0, 0], .false.) !TODO 2* ??
    do i = 1, dom%nelms; indx = dom%indcs(i)
       call lts_mat_init(dens, indx)
    enddo
    call ltdom_free(dom)
  end function w_init_dens

  ! TODO test!!
  !> @brief Calculate density matrix from MO - coeff.
  !> D_0mu,lnu2 = sum_m sum_i c_mmu,0i c^T_n+lnu,0i.
  !> For dens we only store matrix-elem of cells where the cellindex
  !> is positive, but becauce of translational invariance + hermiticity these 
  !> are the transpose of the matrices with the negatice cellindx
  !> (neg transl. vec.)
  !> @author Karl R. Leikanger
  !> @date 2015
  !> @param mos MO coefficients
  !> @param blat Bravais lattice
  !> @param dens Density matrix on the lattice
  subroutine w_calc_dens(mos, blat, dens, n_occ)

    use matrix_operations, only: mat_section, mat_print

    type(lmatrixp), intent(in) :: mos
    type(bravais_lattice), intent(in) :: blat
    type(lmatrixp), intent(inout) :: dens
    integer, intent(in) :: n_occ

    type(lattice_domains_type) :: dom_l, dom_m
    integer :: i, j, indx_l, indx_m, n_mo, k
    type(matrix), pointer :: matpt_lpm, matpt_m, dens_pt
    !type(matrix) :: matpt_m_sec, matpt_lpm_sec

    n_mo = mos%ncol
    call lts_zero(dens)
    !call mat_init(matpt_lpm_sec, n_mo, n_occ) 
    !call mat_init(matpt_m_sec, n_mo, n_occ) 
    call ltdom_init(dom_l, blat%dims, 2*maxval(mos%cutoffs))
    call ltdom_init(dom_m, blat%dims, maxval(mos%cutoffs))

    call ltdom_getdomain(dom_l, dens%cutoffs, incl_redundant=.false.)
    do i = 1, dom_l%nelms; indx_l = dom_l%indcs(i)

       dens_pt => lts_get(dens, indx_l)
       ! TODO debug test (will not happen)
		 ! if (.not. associated(dens_pt)) call lsquit('w_calc_dens 0', -1)

       call ltdom_getintersect( dom_m, &
            & mos%cutoffs, wu_indxtocoor(-indx_l), &
            & mos%cutoffs, [0, 0, 0], &
            & incl_redundant=.true.)
       do j = 1, dom_m%nelms; indx_m = dom_m%indcs(j)

          matpt_m => lts_get(mos, indx_m)
          !if (.not. associated(matpt_m)) cycle  
			 ! may be at some point we will not allocate non - significant MO blocks

          matpt_lpm => lts_get(mos, indx_l + indx_m)
          !if (.not. associated(matpt_lpm)) cycle
			 ! may be at some point we will not allocate non - significant MO blocks

          call dgemm('N', 'T', n_mo, n_mo, n_occ, 2.0_realk, &
               & matpt_m%elms, n_mo, &
               & matpt_lpm%elms, n_mo, &
               & 1.0_realk, dens_pt%elms, n_mo)

          ! alternatice method. Slower because of matrix copy in mat_section
          !
          !call mat_section(matpt_m, 1, n_mo, 1, n_occ, matpt_m_sec)
          !call mat_section(matpt_lpm, 1, n_mo, 1, n_occ, matpt_lpm_sec)
          !call mat_mul( &
          !     & matpt_m_sec, matpt_lpm_sec, 'N', 'T', &
          !     & 2.0_realk, 1.0_realk, dens_pt)

       enddo ! j loop
    enddo ! i loop

    call ltdom_free(dom_l)
    call ltdom_free(dom_m)
    !call mat_free(matpt_m_sec)
    !call mat_free(matpt_lpm_sec)

  end subroutine w_calc_dens

  !> @brief Initiate the MO coefficients as a lmatrixp - type.
  !> Fill the matrix with molecular coeff in the refcell
  !> @author Elisa Rebolini
  !> @date Dec 2015
  !> @param Cmo 
  !> @param
  !> @param
  !> @return MO matrix on the lattice (lmatrixp type)
  function w_init_cmat(Cmo, refcell, blat, nbast, nlayers, lupri)

    use matrix_operations, only: mat_zero

    type(matrix)   :: Cmo
    type(lmatrixp) :: w_init_cmat
    integer, intent(in) :: nbast, nlayers, lupri
    type(moleculeinfo), intent(in) :: refcell
    type(bravais_lattice), intent(in) :: blat

    type(lattice_domains_type) :: dom
    integer :: i, j, layer, indx
    type(matrix), pointer :: mat_pt

    call lts_init(w_init_cmat, blat%dims, [nlayers, nlayers, nlayers], &
         & nbast, nbast, .true.)
    call ltdom_init(dom, blat%dims, nlayers)

    do layer = 0, nlayers
       call ltdom_getlayer(dom, layer, .true.)
       do i = 1, dom%nelms; indx = dom%indcs(i)

          call lts_mat_init(w_init_cmat, indx)
          mat_pt => lts_get(w_init_cmat, indx)

          !starting guess Cmo for the reference cell, 0 for all other cells
          call mat_zero(mat_pt)
          if (indx == 0) then 
             do j = 1, (mat_pt%nrow * mat_pt%ncol)
                mat_pt%elms(j) = Cmo%elms(j)
             enddo
          endif

       enddo
    enddo

    call ltdom_free(dom)

  end function w_init_cmat

  !> \brief Solve linear eq. FC = SCe and return C
  !> BAsed on diag_f_to_get_d from the molecular code
  !> \author E. Rebolini
  !> \date Nov. 2015
  !> \param Fockmat Fock/Kohn-Sham matrix
  !> \param S Overlap matrix
  !> \param Cmo New MO coefficients
  subroutine diag_f_to_get_cmo(Fockmat,Smat,Orthmat,orth_strength,Cmo,timings,wconf,lupri,luerr)

    use matrix_operations, only: mat_diag_f,mat_print

    type(llmatrixp), intent(inout)    :: Orthmat
    type(lmatrixp), intent(inout)     :: Fockmat, Smat
    type(lmatrixp), intent(inout)     :: Cmo
    type(timings_type), intent(inout) :: timings
    real(realk),intent(in)            :: orth_strength
    type(wannier_config), intent(inout) :: wconf
    integer                           :: lupri,luerr

    type(matrix)         :: fullfockmat,fullSmat,fullCmo,fullOrthmat
    type(lmatrixp)       :: tmp
    real(realk), pointer :: eival(:)
    integer              :: ndim,ncell, i,nbast
    logical              :: OnMaster

    nbast=fockmat%nrow
    ! First transform pot, S and F matrices to full matrices
    ncell =1
    do i = 1, fockmat%periodicdims
       ncell = ncell * (1 + 2*fockmat%cutoffs(i))
    enddo
    ndim = ncell*fockmat%nrow

    call mat_init(fullfockmat,ndim,ndim)
    call mat_zero(fullfockmat)

    call mat_init(fullSmat,ndim,ndim)
    call mat_zero(fullSmat)

    call mat_init(fullOrthmat,ndim,ndim)
    call mat_zero(fullOrthmat)

    if (wconf%debug) then
       call lts_init(tmp, Fockmat%periodicdims, Fockmat%cutoffs, Fockmat%nrow, Fockmat%nrow, &
            & .false., .false.)
    endif
    
    ! The overlap matrix has smaller cutoffs, but still need to be
    ! expanded in the same space as the Fock matrix
    call timings_start(timings, 'SCFLOOP - pot S F to full')
    call lts_tofull(fockmat,fullfockmat,maxval(fockmat%cutoffs))
    call lts_tofull(Smat,fullSmat,maxval(fockmat%cutoffs))
    call lts_tofull(Orthmat,fullOrthmat,maxval(fockmat%cutoffs))
    call timings_stop(timings, 'SCFLOOP - pot S F to full')
    
    if (wconf%debug) then
       call lts_fromfull(fullFockmat,tmp)
       call lts_print(tmp,6)
       call lts_free(tmp)
       
       write (luerr,*) ''
       write (luerr,*) 'LTS Fock matrix'
       call lts_print(fockmat,luerr)
       write (luerr,*) ''
       write (luerr,*) 'Full Fock matrix'
       call mat_print(fullfockmat,1,fullfockmat%nrow,1,fullfockmat%ncol,luerr)
       write (luerr,*) ''
       write (luerr,*) 'LTS S matrix'
       call lts_print(Smat,luerr)
       write (luerr,*) ''
       write (luerr,*) 'Full S matrix'
       call mat_print(fullSmat,1,fullfockmat%nrow,1,fullfockmat%ncol,luerr)
       write (luerr,*) ''
       write (luerr,*) 'LTS P_0 matrix'
       call lts_print(Orthmat,luerr)
       write (luerr,*) ''
       write (luerr,*) 'Full P_0 matrix'
       call mat_print(fullOrthmat,1,fullfockmat%nrow,1,fullfockmat%ncol,luerr)
    endif
    
    ! add the potential to the fock matrix
    call mat_daxpy(orth_strength, fullOrthmat, fullFockmat)

    ! Diagonalize the matrices
    call mat_init(fullCmo,ndim,ndim)
    call mem_alloc(eival,ndim) 

    call timings_start(timings, 'SCFLOOP - Diag F')
    call mat_diag_f(Fullfockmat,fullSmat,eival,fullCmo)
    call timings_stop(timings, 'SCFLOOP - Diag F')

    ! Back transform the MO coefficients to lattice-type matrix
    call lts_zero(Cmo)
    call select_cmo(fullCmo,Cmo)

    !write(*,*) ''
    !write(*,*) 'Molecular Coefficients'
    !call mat_print(fullCmo,1,fullCmo%nrow,1,fullCmo%ncol,6)
    !call lts_print(Cmo,6)

    write (lupri,*) 'Eigenvalues:'
    do i=1,nbast
       write (lupri,'(A8,I2,X,A,X,F12.8)') 'Epsilon',i,'=',eival(i)
    enddo
    !if (eival(1+fockmat%nrow)-eival(1) < 0.5*orth_strength) then
    !   call lsquit('orthogonalising potential does not shift the eigenvalues &
    !        & enough, increase it',-1)
    !endif
    
    call mat_free(fullCmo)
    call mat_free(fullSmat)
    call mat_free(fullfockmat)
    call mat_free(fullOrthmat)
    call mem_dealloc(eival)

  end subroutine diag_f_to_get_cmo

  !> \brief Compute the starting guess Fock matrix for the Wannier SCF loop
  !> \author E. Rebolini
  !> \date 01.10.2015
  !>
  !> \param H1 One-electron Hamiltonian
  !> \param F Fock/Kohn-Sham matrix
  !> \param D Density matrix
  !> \param S Overlap matrix
  !> \param ls Contains information read from LSDALTON.INP 
  !> \param config Contains all info about configuration/settings for SCF calculation
  subroutine wannier_startguess(H1,F,D,S,E,ls,config)
    use queue_module
    use queue_ops
    use scfloop_module
    use Matrix_Operations
    use diagonalization, only: dopt_get_density_shutdown, dopt_get_density_init
    USE scf_stats, only: scf_stats_init
    use ks_settings, only: ks_init_linesearch_fock
        
    type(matrix),intent(in)         :: H1
    type(matrix),intent(inout)      :: D(1), F(1), S
    type(configItem),intent(inout)  :: config
    type(lsitem)                    :: ls
    real(realk)                     :: E(1)

    real(realk)                     :: tstr,ten,timstr,timend
    TYPE(util_HistoryStore)         :: queue
    TYPE(modFIFO),target            :: fifoqueue
    integer                         :: istart

    integer      :: nbast,nnz,ndmat2,iteration,matmul1,matmul2,ndmat
    integer      :: queuesize
    logical      :: gradalloc,dalink,cs00,incremental
    real(realk)  :: acceptratio, limitratio,gradnrm,gradnrm2,E2(2)
    type(matrix) :: D2(2),F2(2),grad,grad2,tmpgrad

    iteration=1

    ndmat = 1
    gradalloc = .FALSE.
    
    CALL LSTIMER('START',TSTR,TEN,config%LUPRI)
    
    !INITIALISE SCF CYCLE THINGS 
    nbast = H1%nrow
    acceptratio = config%av%cfg_settings(config%av%CFG_set_type)%min_density_overlap
    limitratio = config%av%cfg_settings(config%av%CFG_set_type)%max_dorth_ratio
    call DOPT_get_density_init(nbast,acceptratio,limitratio,config%diag)
    if (config%opt%cfg_density_method == config%opt%cfg_f2d_arh) then
       queuesize = config%av%cfg_settings(config%av%cfg_set_type)%max_history_size
       !FIXME: this queue cannot be put on disk, get_from_modFIFO_disk won't work! 
       call modfifo_init(fifoqueue,queuesize,nbast,nbast,.false.)
    else
       call queue_init(config%av,queue)
    endif
        
    call scf_stats_init(config%opt)
    IF(config%INFO_SPARSITY)THEN
       call mat_report_sparsity(S,'S    ',nnz,config%lupri)
       call mat_report_sparsity(D(1),'AO D ',nnz,config%lupri)
    ENDIF
    write(config%lupri,'(4X,A,ES16.8)')'Relative convergence threshold for solver:', &
         & config%solver%cfg_micro_thresh
    WRITE(config%lupri,'(4X,A,ES16.8)')'SCF Convergence criteria for gradient norm:', &
         & config%opt%set_convergence_threshold
    
    CALL LSTIMER('INIT SCF',TSTR,TEN,config%LUPRI)
    
    ! attach pointers for RedSpaceItem to make use of davidson solver possible
    if (.not. config%solver%set_arhterms) then
       write(config%lupri,*) ' ARH PART OF LINEAR TRANSFORMATIONS IS TURNED OFF '
    end if
    nullify(config%davidSCF%fifoqueue)
    config%davidSCF%arh => config%solver
    config%davidSCF%decomp => config%decomp
    config%davidSCF%fifoqueue => fifoqueue
    config%davidSCF%lupri = config%lupri
    config%davidSCF%stepsize=config%davidSCF%max_stepsize
    config%davidSCF%arh_linesearch=config%davidSCF%arh_inp_linesearch
    config%davidSCF%arh_extravec=config%davidSCF%arh_inp_extravec
    
    IF(config%opt%cfg_saveF0andD0)THEN
       call ks_init_linesearch_fock(nbast)
    ENDIF
    config%solver%OAO_gradnrm_exist=.false. ! reset
    gradnrm = 10000.0E0_realk

    !Incremental scheme set for the density-fitting gradient contribution. 
    !/SR 2010-10-19
    incremental = config%opt%cfg_incremental .AND. iteration.NE. 1
    call II_setIncremental(ls%setting%scheme,incremental)
    
    CALL LSTIMER('START ',TIMSTR,TIMEND,config%lupri)

    dalink = ls%setting%scheme%DALINK
    ls%setting%scheme%DALINK = .false.
    cs00 = ls%setting%scheme%DFT%CS00
    ls%setting%scheme%DFT%CS00 = .FALSE.
    
    call get_fock(config, fifoqueue, queue, iteration,D,H1,F,ndmat,E,ls)
    !write (*,*) 'Fock matrix end of scf_init'
    !call mat_print(F(1),1,F(1)%nrow,1,F(1)%ncol,6)
    
    ! Free the SCF queue system
    call scf_shutdown(config,fifoqueue,queue)
  end subroutine wannier_startguess



  !> @brief Selct the MO coefficients localized within the ref cell 
  !> @author Elisa Rebolini
  !> @date 11-2015
  !> Select the first N column of the fullCmo matrix and transform them
  !> to the lmatrixp tyoe
  !> @param fullCmo full MO coefficient matrix
  !> @param Cmo MO coefficient localized on the reference cell
  subroutine select_cmo(fullCmo,Cmo)
    use matrix_operations, only: mat_section, mat_print

    type(matrix), intent(in)      :: fullCmo
    type(lmatrixp), intent(inout) :: Cmo

    type(matrix) :: subCmo

    !write(*,*) ''
    !write(*,*) 'Full Molecular Coefficient'
    !call mat_print(fullCmo,1,fullCmo%nrow,1,fullCmo%ncol,6)

    call mat_init(subCmo,fullCmo%nrow,Cmo%ncol)
    call mat_zero(subCmo)

    !write(*,*) ''
    !call mat_print(subCmo,1,subCmo%nrow,1,subCmo%ncol,6)
    call mat_section(fullCmo,1,fullCmo%nrow,1,Cmo%ncol,subCmo)
    !write (6,*) 'Subsection of the MO coefficient matrix'
    !call mat_print(subCmo,1,subCmo%nrow,1,subCmo%ncol,6)
    call lts_fromfull(subCmo,Cmo)
    !call lts_print(Cmo,6)

    call mat_free(subCmo)
  end subroutine select_cmo
  
!!$  !> @brief Lowdin orthogonalisation of the starting guess MO coefficients
!!$  !> @author Elisa Rebolini
!!$  !> @date Dec. 2015
!!$  !> @param mos Non-orthogonal MO coeff
!!$  !> @param smat Overlap matrix on atomic basis
!!$  !> @param orth_mos Orthogonal MO coeff
!!$  subroutine lowdin_orthogonalisation(mos,smat,blat,nbast)
!!$    use matrix_operations 
!!$
!!$    type(lmatrixp), intent(inout) :: mos,smat
!!$    type(bravais_lattice), intent(in) :: blat
!!$    integer, intent(in) :: nbast
!!$    
!!$    integer :: cutoff, scutoff, l1, indx_l1, l2, indx_l2, ndim, i, j, ij, info
!!$    type(lattice_domains_type) :: dom_d0,dom_s
!!$    type(lmatrixp) :: smat_wannier,inv_sqrt_Smat
!!$    type(matrix) :: SL1L2,MO,tmp,tmp2,fullsmat,inv_sqrt_eig
!!$    logical :: lstat_SL1L2,lstat_MO
!!$    type(matrix),pointer :: ptr
!!$    double precision, dimension(:), allocatable :: work,sigma
!!$    double precision, dimension(:,:), allocatable :: matU,VT
!!$    
!!$    cutoff = maxval(mos%cutoffs)
!!$    scutoff = maxval(smat%cutoffs)
!!$
!!$    !write(*,*) cutoff,scutoff
!!$    
!!$   !todo: proper initialisation for 2D, 3D...
!!$    ndim=nbast*(4*cutoff+1)
!!$    
!!$    call lts_init(smat_wannier, blat%dims, 2*mos%cutoffs, smat%nrow, smat%ncol, .false.)
!!$    call lts_zero(smat_wannier)
!!$        
!!$    call mat_init(MO,mos%nrow,mos%ncol)
!!$    call mat_zero(MO)
!!$    !todo check is 0 is actually ref cell
!!$    call lts_copy(mos,0,lstat_MO,MO)
!!$    
!!$    call ltdom_init(dom_d0,blat%dims,cutoff)
!!$    call ltdom_getdomain(dom_d0,mos%cutoffs, incl_redundant=.true.)
!!$
!!$    call get_wannier_overlap(smat_wannier,dom_d0,smat,MO)
!!$
!!$    call lts_init(inv_sqrt_smat, blat%dims, 2*mos%cutoffs, smat%nrow, smat%ncol, .true.)
!!$    call get_inv_sqrt_overlap(smat_wannier,ndim,cutoff,nbast,inv_sqrt_smat)
!!$    
!!$    loopl1: do l1=1,dom_d0%nelms
!!$       indx_l1 = dom_d0%indcs(l1)
!!$       loopl2: do l2=1,dom_d0%nelms
!!$          indx_l2 = dom_d0%indcs(l2)
!!$
!!$          if (any(abs(wu_indxtocoor(indx_l1-indx_l2)) > mos%cutoffs)) cycle
!!$          
!!$          call mat_init(SL1L2,smat%nrow,smat%ncol)
!!$          call mat_zero(SL1L2)
!!$       
!!$          call lts_copy(inv_sqrt_smat,(indx_l2 - indx_l1),lstat_SL1L2,SL1L2)
!!$          if (.not. lstat_SL1L2) cycle
!!$
!!$!          write(*,*) 'mos*SL1L2'
!!$          call mat_init(tmp,mos%nrow,smat%ncol)
!!$          call mat_mul(MO,SL1L2,'N','N',1.0_realk,0.0_realk,tmp)
!!$          
!!$          !Fill mos
!!$          ptr => lts_get(mos,indx_l2-indx_l1)
!!$          if (.not. associated(ptr)) then
!!$             call lts_mat_init(mos,indx_l2-indx_l1)
!!$             ptr => lts_get(mos,indx_l2-indx_l1)
!!$          endif
!!$          call mat_assign(ptr, tmp)
!!$
!!$          call mat_free(tmp)
!!$          call mat_free(SL1L2)
!!$       enddo loopl2
!!$    enddo loopl1
!!$    
!!$    call lts_free(inv_sqrt_Smat)
!!$    call ltdom_free(dom_d0)
!!$    call mat_free(MO)
!!$    call lts_free(smat_wannier)
!!$
!!$    write (*,*) 'Lowdin orthogonalised MO'
!!$    call lts_print(mos,6)
!!$    
!!$  end subroutine lowdin_orthogonalisation
!!$
!!$
!!$  !> @brief Compute S^{-1/2}
!!$  subroutine get_inv_sqrt_overlap(smat_wannier,ndim,mocutoff,nbast,inv_sqrt_smat)
!!$
!!$    use matrix_operations
!!$    
!!$    type(lmatrixp),intent(inout) :: smat_wannier
!!$    integer,intent(in) :: ndim,mocutoff,nbast
!!$    type(lmatrixp),intent(out) :: inv_sqrt_smat
!!$
!!$    !Local variables
!!$    type(matrix) :: fullsmat,tmp,tmp2,matU,matsigma,VT,G
!!$    integer :: i,j,ij,info,sdim
!!$    double precision, dimension(:), allocatable   :: sigma,work
!!$
!!$    sdim = nbast*(1+2*mocutoff)
!!$    
!!$    call mat_init(fullsmat,sdim,sdim)
!!$    call mat_zero(fullsmat)
!!$    call lts_tofull(smat_wannier,fullsmat,mocutoff)
!!$    !write (*,*) 'Full overlap on the Wannier basis'
!!$    !call mat_print(fullsmat,1,sdim,1,sdim,6)
!!$    
!!$    call mat_init(tmp,sdim,sdim)
!!$    call mat_inv(fullsmat,tmp)
!!$    !write (*,*) 'S^{-1} before Cholesky'
!!$    !call mat_print(tmp,1,sdim,1,sdim,6)
!!$
!!$    call mat_dpotrf(tmp)
!!$
!!$    !Check Cholesky
!!$    call mat_init(tmp2,sdim,sdim)
!!$    call mat_zero(tmp2)
!!$    do i=1,sdim
!!$       do j=i,sdim
!!$          ij=(j-1)*sdim + i
!!$          tmp2%elms(ij) = tmp%elms(ij)
!!$       enddo
!!$    enddo
!!$    call mat_init(G,sdim,sdim)
!!$    call mat_trans(tmp2,G)
!!$    call mat_free(tmp2)
!!$    call mat_free(tmp)
!!$    !write(*,*) 'G'
!!$    !call mat_print(G,1,sdim,1,sdim,6)
!!$    !call mat_init(tmp,sdim,sdim)
!!$    !call mat_zero(tmp)
!!$    !call mat_mul(G,G,'N','T',1.0_realk,0.0_realk,tmp)
!!$    !write(*,*) 'G * G^T'
!!$    !call mat_print(tmp,1,sdim,1,sdim,6)
!!$    !call mat_free(tmp)
!!$    
!!$    !SVD decomposition
!!$    allocate(sigma(sdim))
!!$    allocate(work(5*sdim))
!!$    call mat_init(matU,sdim,sdim)
!!$    call mat_zero(matU)
!!$    call mat_init(VT,sdim,sdim)
!!$    call mat_zero(VT)
!!$    call dgesvd('A','A',sdim,sdim,G%elms,sdim,sigma,matU%elms,sdim,VT%elms,sdim,WORK,5*sdim,INFO)
!!$    call mat_free(G)
!!$    deallocate(work)
!!$
!!$    !Fill Sigma as a type(matrix)
!!$    call mat_init(matSigma,sdim,sdim)
!!$    call mat_zero(matSigma)
!!$    do i=1,sdim
!!$       matSigma%elms((i-1)*sdim + i) = sigma(i)
!!$    enddo
!!$    deallocate(sigma)
!!$    
!!$    !write(*,*) 'matU'
!!$    !call mat_print(matU,1,ndim,1,ndim,6)
!!$    !write(*,*) 'matSigma'
!!$    !call mat_print(matSigma,1,ndim,1,ndim,6)
!!$    !write(*,*) 'matV^T'
!!$    !call mat_print(VT,1,ndim,1,ndim,6)
!!$
!!$    !Check SVD
!!$    !call mat_init(tmp,ndim,ndim)
!!$    !call mat_zero(tmp)
!!$    !call mat_mul(matU,matSigma,'N','N',1.0_realk,0.0_realk,tmp)
!!$    !call mat_init(tmp2,ndim,ndim)
!!$    !call mat_zero(tmp2)
!!$    !call mat_mul(tmp,VT,'N','N',1.0_realk,0.0_realk,tmp2)
!!$    !write(*,*) 'U * Sigma * V^T'
!!$    !call mat_print(tmp2,1,ndim,1,ndim,6)
!!$    !call mat_free(tmp2)
!!$    !call mat_free(tmp)
!!$    
!!$    !Construction of the square root
!!$    call mat_init(tmp,sdim,sdim)
!!$    call mat_zero(tmp)
!!$    call mat_mul(matU,matSigma,'N','N',1.0_realk,0.0_realk,tmp)
!!$    call mat_init(tmp2,sdim,sdim)
!!$    call mat_zero(tmp2)
!!$    call mat_mul(tmp,matU,'N','T',1.0_realk,0.0_realk,tmp2)
!!$    call mat_free(matU)
!!$    call mat_free(matSigma)
!!$    !write(*,*) 'X = U * Sigma * U^T'
!!$    !call mat_print(tmp2,1,sdim,1,sdim,6)
!!$    !call mat_zero(tmp)
!!$    !call mat_mul(tmp2,tmp2,'N','N',1.0_realk,0.0_realk,tmp)
!!$    !write (*,*) ' X*X'
!!$    !call mat_print(tmp,1,sdim,1,sdim,6)
!!$    !call mat_free(tmp)
!!$    
!!$    call lts_fromfull(tmp2,inv_sqrt_smat)
!!$    call mat_free(tmp2)
!!$    !write (*,*) 'Final S^{-1/2}'
!!$    !call lts_print(inv_sqrt_smat,6)
!!$            
!!$  end subroutine get_inv_sqrt_overlap


end module wannier_main
