!> @file
!> Main driver for DEC program. 

!> \author Marcin Ziolkowski (modified for Dalton by Kasper Kristensen)
!> \date 2010-09

module dec_main_mod

  use fundamental
  use precision
  use lstiming!,only: lstimer
  use typedeftype!,only: lsitem
  use matrix_module!,only:matrix
  use matrix_operations !,only: mat_read_from_disk,mat_set_from_full
  use memory_handling!,only: mem_alloc, mem_dealloc
  use dec_typedef_module
  use files !,only:lsopen,lsclose
  !use reorder_frontend_module 
  !use tensor_tester_module
  use Matrix_util!, only: get_AO_gradient
  use configurationType
  use optimlocMOD, only: optimloc
  use TYPEDEF, only: count_ncore
  use background_buffer_module

  !> F12routines
  !use f12_routines_module
  
  ! DEC DEPENDENCIES (within deccc directory) 
  ! *****************************************
  use snoop_main_module
  use dec_fragment_utils
  use array4_memory_manager!,only: print_memory_currents4
  use full_molecule!,only: molecule_init, molecule_finalize,molecule_init_from_inputs
  use orbital_operations!,only: check_lcm_against_canonical
  use full_molecule
  use mp2_gradient_module
  use f12_routines_module
  use dec_driver_module,only: dec_wrapper
  use full,only: full_driver
  use fullrimp2f12,only: NaturalLinearScalingF12Terms
  public :: dec_main_prog_input, dec_main_prog_file, &
       & get_mp2gradient_and_energy_from_inputs, get_total_CCenergy_from_inputs, &
       & lofex_driver
private

contains

  !> Wrapper for main DEC program to use when Fock,density, and MO coefficient
  !> matrices are available from HF calculation.
  !> \author Kasper Kristensen
  !> \date April 2013
  subroutine dec_main_prog_input(mylsitem,config,F,D,C,E)
    implicit none

    !> Integral info
    type(lsitem), intent(inout) :: mylsitem
    !> Config info
    type(configItem),intent(inout)  :: config
    !> Fock matrix 
    type(matrix),intent(inout) :: F
    !> HF density matrix 
    type(matrix),intent(in) :: D
    !> MO coefficients 
    type(matrix),intent(inout) :: C
    !> CC Energy (intent out) 
    real(realk),intent(inout) :: E
    !local variables
    type(fullmolecule) :: Molecule
    !SCF gradient norm
    real(realk) :: gradnorm

    print *, 'Hartree-Fock info comes directly from HF calculation...'


    ! Get informations about full molecule
    ! ************************************
    call molecule_init_from_inputs(Molecule,mylsitem,F,C,D)
    
    !> F12
    !call molecule_init_f12(molecule,mylsitem,D)

    ! Fock, overlap, and MO coefficient matrices are now stored
    ! in Molecule, and there is no reason to store them twice.
    ! So we delete them now and reset them at the end.
    call mat_free(F)
    call mat_free(C)
    
    call dec_main_prog(MyLsitem,config,molecule,D,E)

    ! Restore input matrices
    call molecule_copyback_FC_matrices(mylsitem,Molecule,F,C)

    ! Delete molecule structure
    call molecule_finalize(molecule,.true.)


  end subroutine dec_main_prog_input

  subroutine SCFgradError(gradnorm)
    implicit none
    real(realk) :: gradnorm
    WRITE(DECinfo%output,'(4X,A,ES16.8)')'WARNING: The SCF gradient norm = ',gradnorm
    WRITE(DECinfo%output,'(4X,A,ES16.8)')'WARNING: Is greater then the FOT=',DECinfo%FOT
    WRITE(DECinfo%output,'(4X,A,ES16.8)')'WARNING: The Error of the DEC calculation would be determined by the SCF error.'
    WRITE(DECinfo%output,'(4X,A,ES16.8)')'WARNING: Tighten the SCF threshold!'
!    call lsquit('DEC ERROR: SCF gradient too large',-1)
  end subroutine SCFgradError

  !> Wrapper for main DEC program to use when Fock,density,overlap, and MO coefficient
  !> matrices are not directly available from current HF calculation, but rather needs to
  !> be read in from previous HF calculation.
  !> \author Kasper Kristensen
  !> \date April 2013
  subroutine dec_main_prog_file(mylsitem,config)

    implicit none
    !> Integral info
    type(lsitem), intent(inout) :: mylsitem
    !> Config info
    type(configItem),intent(inout)  :: config
    type(matrix) :: D
    type(fullmolecule) :: Molecule
    integer :: nbasis
    real(realk) :: E
    E = 0.0E0_realk
    
    print *, 'Hartree-Fock info is read from file...'

    ! Get density matrix
    Molecule%nbasis = get_num_basis_functions(mylsitem)
    call dec_get_density_matrix_from_file(Molecule%nbasis,D)
    
    ! Get informations about full molecule by reading from file
    call molecule_init_from_files(molecule,mylsitem,D)
 
    !> F12
    !call molecule_init_f12(molecule,mylsitem,D)
       
    ! Main DEC program
    call dec_main_prog(MyLsitem,config,molecule,D,E)
     
    ! Delete molecule structure and density
    call molecule_finalize(molecule,.true.)
    IF(.NOT.DECinfo%NoDensity)THEN
       call mat_free(D)
    ENDIF
    ! Deallocate BackGround Buffer
    IF(mem_is_background_buf_init())THEN
       call mem_free_background_alloc()
    ENDIF

  end subroutine dec_main_prog_file



  !> \brief Main DEC program.
  !> \author Marcin Ziolkowski (modified for Dalton by Kasper Kristensen)
  !> \date September 2010
  subroutine dec_main_prog(MyLsitem,config,molecule,D,E)

    implicit none
    !> Integral info
    type(lsitem), intent(inout) :: mylsitem
    !> Config info
    type(configItem),intent(inout)  :: config
    !> Molecule info
    type(fullmolecule),intent(inout) :: molecule
    !> HF density matrix
    type(matrix),intent(in) :: D
    !> Energy (maybe HF energy as input, CC energy as output) 
    real(realk),intent(inout) :: E
    character(len=50) :: MyHostname
    integer, dimension(8) :: values
    real(realk) :: tcpu1, twall1, tcpu2, twall2, EHF,Ecorr,Eerr,ES2
    real(realk) :: molgrad(3,Molecule%natoms)  


    call LSTIMER('START',tcpu1,twall1,DECinfo%output)    

    ! Set DEC memory
    call get_memory_for_dec_calculation()

       ! =============================================================
       ! Main program 
       ! =============================================================
       write(DECinfo%output,*) 
       write(DECinfo%output,*)
       write(DECinfo%output,'(4X,a)') '============================================================================='
       if(DECinfo%full_molecular_cc) then
          write(DECinfo%output,'(4X,a)') '     -- Full molecular Coupled-Cluster calculation -- '
       else
          write(DECinfo%output,'(4X,a)') '     -- Divide, Expand & Consolidate Coupled-Cluster calculation -- '
       end if
       write(DECinfo%output,'(4X,a)') '============================================================================='
       write(DECinfo%output,*)

    if(DECinfo%use_canonical) then
       write(DECinfo%output,'(4X,A)') 'Using canonical orbitals as requested in input!'
       if(.not. DECinfo%full_molecular_cc) then
          write(DECinfo%output,'(4X,A)') 'Warning: This may cause meaningless results for the DEC scheme'
       end if
       write(DECinfo%output,*)
       write(DECinfo%output,*)
    end if
    
    
    if(DECinfo%F12 .and. DECinfo%F12singles ) then
       call F12singles_driver(Molecule,MyLsitem,D)
    endif

    if(DECinfo%F12 .and. DECinfo%NaturalLinearScalingF12Terms ) then
       call NaturalLinearScalingF12Terms(Molecule,MyLsitem,D)
    endif


    ! Perform SNOOP calculation and skip DEC calculation
    ! (at some point SNOOP and DEC might be merged)
    if(DECinfo%SNOOP) then
       write(DECinfo%output,'(4X,A)') '***********************************************************'
       write(DECinfo%output,'(4X,A)') '      Performing SNOOP interaction energy calculation...'
       write(DECinfo%output,'(4X,A)') '***********************************************************'
       call snoop_driver(mylsitem,config,Molecule,D)
       return
    end if

    ! Sanity check: LCM orbitals span the same space as canonical orbitals 
    if(DECinfo%check_lcm_orbitals) then
       call check_lcm_against_canonical(molecule,MyLsitem)
       return
    end if

    if(DECinfo%force_Occ_SubSystemLocality)then
       call force_Occupied_SubSystemLocality(molecule,MyLsitem)
    endif

    if(DECinfo%check_Occ_SubSystemLocality)then
       call check_Occupied_SubSystemLocality(molecule,MyLsitem)
    endif

    
    if(DECinfo%full_molecular_cc) then
       ! -- Call full molecular CC
       call full_driver(molecule,mylsitem,D,EHF,Ecorr)
       ! --
    else
       ! -- Initialize DEC driver for energy calculation
       call DEC_wrapper(molecule,mylsitem,D,EHF,Ecorr,molgrad,Eerr)
       ! --
    end if
    E = EHF + Ecorr 

    ! Update number of DEC calculations for given FOT level
    DECinfo%ncalc(DECinfo%FOTlevel) = DECinfo%ncalc(DECinfo%FOTlevel) +1
    call print_calculation_bookkeeping()

    call LSTIMER('START',tcpu2,twall2,DECinfo%output)

    ! Print memory summary
    write(DECinfo%output,*)
    write(DECinfo%output,'(4X,A)') 'CC Memory summary'
    write(DECinfo%output,'(4X,A)') '-----------------'
    call print_memory_currents4(DECinfo%output)
    write(DECinfo%output,'(4X,A)') '------------------'
    write(DECinfo%output,*)
    write(DECinfo%output,'(/,4X,a)') '------------------------------------------------------'
    if(DECinfo%full_molecular_cc) then
       write(DECinfo%output,'(4X,a,g20.6,a)') 'Total CPU  time used in CC           :',tcpu2-tcpu1,' s'
       write(DECinfo%output,'(4X,a,g20.6,a)') 'Total Wall time used in CC           :',twall2-twall1,' s'
    else
       write(DECinfo%output,'(4X,a,g20.6,a)') 'Total CPU  time used in DEC          :',tcpu2-tcpu1,' s'
       write(DECinfo%output,'(4X,a,g20.6,a)') 'Total Wall time used in DEC          :',twall2-twall1,' s'
    end if
    write(DECinfo%output,'(4X,a,/)') '------------------------------------------------------'
    write(DECinfo%output,*)

#ifdef __GNUC__  
    call hostnm(MyHostname)
    write(DECinfo%output,'(4X,a,a)')   'Hostname       : ',MyHostname
#endif
    call date_and_time(VALUES=values)
    write(DECinfo%output,'(4X,2(a,i2.2),a,i4.4,3(a,i2.2))') &
         'Job finished   : Date: ',values(3),'/',values(2),'/',values(1), &
         '   Time: ',values(5),':',values(6),':',values(7)

    write(DECinfo%output,*)
    write(DECinfo%output,*)
    write(DECinfo%output,'(/,4X,a)') '============================================================================='
    if(DECinfo%full_molecular_cc) then
       write(DECinfo%output,'(4X,a)')   '                          -- end of CC program --'
    else
       write(DECinfo%output,'(4X,a)')   '                          -- end of DEC program --'
    end if
    write(DECinfo%output,'(4X,a,/)') '============================================================================='
    write(DECinfo%output,*)
    write(DECinfo%output,*)

  end subroutine dec_main_prog


  !> \brief Calculate MP2 energy and molecular gradient using DEC scheme
  !> using the Fock, density, and MO matrices and input - rather than reading them from file
  !> as is done in a "conventional" DEC calculation which uses the dec_main_prog subroutine.
  !> Intended to be used for MP2 geometry optimizations.
  !> \author Kasper Kristensen
  !> \date November 2011
  subroutine get_mp2gradient_and_energy_from_inputs(MyLsitem,F,D,C,natoms,MP2gradient,EMP2,Eerr)

    implicit none
    !> LSitem structure
    type(lsitem), intent(inout) :: mylsitem
    !> Fock matrix 
    type(matrix),intent(inout) :: F
    !> HF density matrix 
    type(matrix),intent(in) :: D
    !> MO coefficients 
    type(matrix),intent(inout) :: C
    !> Number of atoms in molecule
    integer,intent(in) :: natoms
    !> MP2 molecular gradient
    real(realk), intent(inout) :: mp2gradient(3,natoms)
    !> Total MP2 energy (Hartree-Fock + correlation contribution)
    real(realk),intent(inout) :: EMP2
    !> Difference between intrinsic energy error at this and the previous geometry
    !> (zero for single point calculation or first geometry step)
    real(realk),intent(inout) :: Eerr
    real(realk) :: Ecorr,EHF
    type(fullmolecule) :: Molecule

    write(DECinfo%output,'(4X,A,ES16.8)') 'Calculating DEC-MP2 gradient, FOT = ', DECinfo%FOT

    ! Sanity check
    ! ************
    if( (.not. DECinfo%gradient) .or. (.not. DECinfo%first_order) &
         &  .or. (DECinfo%ccmodel/=MODEL_MP2 .and. DECinfo%ccmodel/=MODEL_RIMP2 ) ) then
       call lsquit("ERROR(get_mp2gradient_and_energy_from_inputs): Inconsitent input!!",DECinfo%output)
    end if
    write(DECinfo%output,*) 'Calculating MP2 energy and gradient from Fock, density, overlap, and MO inputs...'

    ! Set DEC memory
    call get_memory_for_dec_calculation()

    ! Get informations about full molecule
    ! ************************************
    call molecule_init_from_inputs(Molecule,mylsitem,F,C,D)

    ! No reason to save F and C twice. Delete the ones in matrix format and reset at the end
    call mat_free(F)
    call mat_free(C)

    ! -- Calculate molecular MP2 gradient and correlation energy
    call DEC_wrapper(Molecule,mylsitem,D,EHF,Ecorr,mp2gradient,Eerr)

    ! Total MP2 energy: EHF + Ecorr
    EMP2 = EHF + Ecorr

    ! Restore input matrices
    call molecule_copyback_FC_matrices(mylsitem,Molecule,F,C)

    ! Free molecule structure and other stuff
    call molecule_finalize(Molecule,.true.)
    

    ! Set Eerr equal to the difference between the intrinsic error at this geometry
    ! (the current value of Eerr) and the intrinsic error at the previous geometry.
    call dec_get_error_for_geoopt(Eerr)

    ! Update number of DEC calculations for given FOT level
    DECinfo%ncalc(DECinfo%FOTlevel) = DECinfo%ncalc(DECinfo%FOTlevel) +1
    call print_calculation_bookkeeping()

  end subroutine get_mp2gradient_and_energy_from_inputs




  !> \brief Calculate MP2 energy using DEC scheme
  !> using the Fock, density, and MO matrices and input - rather than reading them from file
  !> as is done in a "conventional" DEC calculation which uses the dec_main_prog subroutine.
  !> \author Kasper Kristensen
  !> \date November 2011
  subroutine get_total_CCenergy_from_inputs(MyLsitem,F,D,C,ECC,Eerr)

    implicit none
    !> LSitem structure
    type(lsitem), intent(inout) :: mylsitem
    !> Fock matrix 
    type(matrix),intent(inout) :: F
    !> HF density matrix 
    type(matrix),intent(in) :: D
    !> MO coefficients 
    type(matrix),intent(inout) :: C
    !> Total CC energy (Hartree-Fock + correlation contribution)
    real(realk),intent(inout) :: ECC
    !> Difference between intrinsic energy error at this and the previous geometry
    !> (zero for single point calculation or first geometry step)
    real(realk),intent(inout) :: Eerr
    real(realk) :: Ecorr,EHF
    type(fullmolecule) :: Molecule
    real(realk), pointer :: dummy(:,:)
    integer :: i
    logical :: save_first_order, save_grad, save_dens
    ! Quick solution to ensure that the MP2 gradient contributions are not set
    save_first_order = DECinfo%first_order
    save_grad = DECinfo%gradient
    save_dens = DECinfo%density
    DECinfo%first_order = .false.
    DECinfo%gradient = .false.
    DECinfo%density=.false.
    
    write(DECinfo%output,'(4X,A,ES16.8)') 'Calculating DEC correlation energy, FOT = ', DECinfo%FOT

    ! Set DEC memory
    call get_memory_for_dec_calculation()

    ! Get informations about full molecule
    ! ************************************
    call molecule_init_from_inputs(Molecule,mylsitem,F,C,D)

    ! No reason to save F and C twice. Delete the ones in matrix format and reset at the end
    call mat_free(F)
    call mat_free(C)

    ! -- Calculate correlation energy
    if(DECinfo%full_molecular_cc) then
       ! -- Call full molecular CC
       write(DECinfo%output,'(/,4X,a,/)') 'Full molecular calculation is carried out ...'
       call full_driver(molecule,mylsitem,D,EHF,Ecorr)
       ! --
    else
       ! -- Initialize DEC driver for energy calculation
       write(DECinfo%output,'(/,4X,a,/)') 'DEC calculation is carried out...'
       call mem_alloc(dummy,3,Molecule%natoms)
       call DEC_wrapper(Molecule,mylsitem,D,EHF,Ecorr,dummy,Eerr)
       call mem_dealloc(dummy)
       ! --
    end if

    ! Total CC energy: EHF + Ecorr
    ECC = EHF + Ecorr
    ! Restore input matrices
    call molecule_copyback_FC_matrices(mylsitem,Molecule,F,C)

    ! Free molecule structure and other stuff
    call molecule_finalize(Molecule,.true.)

    ! Reset DEC parameters to the same as they were at input
    DECinfo%first_order = save_first_order
    DECinfo%gradient = save_grad
    DECinfo%density = save_dens

    ! Set Eerr equal to the difference between the intrinsic error at this geometry
    ! (the current value of Eerr) and the intrinsic error at the previous geometry.
    call dec_get_error_for_geoopt(Eerr)

    ! Update number of DEC calculations for given FOT level
    DECinfo%ncalc(DECinfo%FOTlevel) = DECinfo%ncalc(DECinfo%FOTlevel) +1
    call print_calculation_bookkeeping()

  end subroutine get_total_CCenergy_from_inputs

  !> \brief Print number of DEC calculations for each FOT level (only interesting for geometry opt)
  !> \author Kasper Kristensen
  !> \date December 2012
  subroutine print_calculation_bookkeeping()
    implicit none
    integer :: i

    ! This only be done for geometry optimization and DEC scheme
    if( (.not. DECinfo%full_molecular_cc) .and. DECinfo%gradient) then
       write(DECinfo%output,*) 
       write(DECinfo%output,'(4X,A)') 'DEC CALCULATION BOOK KEEPING'
       write(DECinfo%output,'(4X,A)') '============================'
       write(DECinfo%output,*) 
       do i=1,nFOTs
          if(DECinfo%ncalc(i)/=0) then
             write(DECinfo%output,'(5X,a,i6,a,i6)') '# calculations done for FOTlevel ',i, ' is ', DECinfo%ncalc(i)
          end if
       end do
       write(DECinfo%output,*) 
    end if

  end subroutine print_calculation_bookkeeping


  !> \brief Driver for the calculation of cc excitation energies using LoFEx
  !> \author Pablo Baudin
  !> \date Oct. 2015
  !
  ! The driver uses NTOs from CCS or TDHF to define excitation orbital
  ! spaces required to describe a given excitation energy.
  ! We then solve the amplitude and eigenvalue problem in the reduced
  ! space and repeat with increased orbital spaces until convergence.
  !
  ! .HFRESTART option doesn't really work with LoFEx it can be used
  ! but it will try to read other files as well. Also if it is used
  ! without .USE_CCS then it will assume that the both response vectors
  ! and NTOs are present on disk.
  subroutine lofex_driver(lsit,config,F,D,S)

     implicit none

     !> Integral settings
     type(lsitem), intent(inout) :: lsit
     !> General configuration settings
     type(configItem), intent(inout) :: config
     !> density and AO-fock matrices and overlap matrix
     type(Matrix), intent(inout) :: D, F, S

     ! Local variables
     type(fullmolecule) :: molecule
     type(Matrix) :: NTLMO
     real(realk) :: dummy_ener, global_thres
     real(realk), pointer :: exc_array(:,:), ove_array(:), hack_array(:)
     integer :: iexc, nexc, nc, no, nv, nx, nb, funit, imacro, nroots_on_disk
     logical :: use_ccs, save_info, read_hf_files, restart, exists
     logical, pointer :: conv(:)
     character(30) :: filename


     nb = get_num_basis_functions(lsit)
     use_ccs = DECinfo%lofex%use_ccs

     ! Should we read HF (ground states) files?
     read_hf_files = DECinfo%HFrestart .or. DECinfo%DECrestart
     ! Should we try to read everything?
     restart = DECinfo%DECrestart
     nroots_on_disk = 0


     ! Get CCS excitation energies and vectors (put on disk)
     ! -----------------------------------------------------
     if (use_ccs) then
        call lofex_ccs_starting_guess(nb,restart,read_hf_files,F,D,lsit,config)
     end if

     if (.not.DECinfo%lofex%track_roots) then
        ! delete MO file to avoid restart issues
        funit = -1
        filename = "lofex_opt_roots_mo.restart"
        inquire(file=filename,exist=exists)
        if (exists) then
           call lsopen(funit,filename,'unknown','unformatted')
           call lsclose(funit,'DELETE')
        end if
     end if

     ! Initialization
     ! --------------
     call lofex_init_molecule(molecule,lsit,read_hf_files,D,F)

     nc = molecule%ncore
     no = molecule%nocc
     nv = molecule%nvirt
     nx = molecule%nMO
     nexc = DECinfo%ccresp%nexcit

     call mem_alloc(exc_array,nexc,2)
     call mem_alloc(ove_array,nexc)
     call mem_alloc(conv,nexc)
     conv = .false.
     call mat_init(NTLMO,nb,nx)

     ! Loop over required excitation energies
     ! --------------------------------------
     exci: do iexc=1,nexc


        ! Loop over lofex macro iterations
        ! --------------------------------
        !
        ! In each iterations NTOs are calculated from the last
        ! converged singles excitation vector. In the first 
        ! iteration, that corresponds to the CCS/TDHF vector.
        !
        lofex_macro: do imacro=1,DECinfo%lofex%nmacroit

           write(DECinfo%output,*) "=================================================================="
           write(DECinfo%output,'(a,i3,a,i3)') "   LOFEX: Starting MACRO-ITERATION ",imacro," for state ", iexc
           write(DECinfo%output,*) "=================================================================="

           ! Generate mixed orbital space from NTOs and LMOs
           ! -----------------------------------------------
           call lofex_generate_mixed_orbital_space(iexc,nc,no,nv,nx,nb,S,NTLMO, &
              & restart,use_ccs,exc_array(iexc,1),lsit,config,imacro)


           ! MO Fock matrix and MO coef in molecule structure
           call molecule_generate_basis(molecule,NTLMO%elms)
           call molecule_mo_fock(molecule)

           ! Get absolute overlap matrix for space selection
           call molecule_init_abs_overlap(molecule,lsit)

           ! Get carthesian moments
           call molecule_get_carmom(molecule,lsit)

           ! Interatomic distances in atomic units
           call mem_alloc(molecule%DistanceTable,molecule%nfrags,molecule%nfrags)
           call GetDistances(molecule,lsit,DECinfo%output) 

           if (((imacro>1).and.DECinfo%lofex%save_ao_vectors).or.use_ccs) then
              ! Read CC eigenvectors and transform to local basis for starting guess
              call transform_cc_rsp_eigenvecs(nb,no,nv,S,NTLMO,iexc,imacro)
           else
              ! Read TDHF eigenvectors and transform to local basis for starting guess
              call transform_scf_rsp_eigenvecs(nb,no,nv,D,S,NTLMO,iexc)
           end if
           exc_array(iexc,1) = DECinfo%lofex%exci

           if (nroots_on_disk>0) then
              ! transform previous opt vectors in AO basis to new mixed NTLMO basis
              call transform_previous_roots(nb,no,nv,S,NTLMO,nroots_on_disk)
           end if

           !==============================================================================!
           !                         MAIN LOFEX CALL: XOS OPTIMIZATION                    !
           !==============================================================================!
           !
           !> Select excitation orbital space (XOS)
           !> Calculate CC amplitudes 
           !> Diagonalize Jaconbian => get excitation energy
           !> Increase size of XOS
           !> Repeat until self-consistent excitation energy
           DECinfo%ccresp%nexcit = iexc
           call dec_main_prog(lsit,config,molecule,D,dummy_ener)


           ! Store optimized excitation energy and overlap with guess for state n
           exc_array(iexc,2) = DECinfo%lofex%exci
           ove_array(iexc) = DECinfo%lofex%overlap


           ! Deallocate state specific information
           call molecule_finalize(molecule,.true.,free_lofex=.false.)

        end do lofex_macro
        ! did the lofex optimization converged for the current state
        conv(iexc) = DECinfo%lofex%conv

        if (.not.DECinfo%lofex%track_roots) then
           ! Append cc_rsp_eigenvecs_ao.restart to lofex_opt_roots_ao.restart
           ! and increase  nroots_on_disk
           call append_new_root_to_file(iexc==1,nb,nroots_on_disk)
        end if


     end do exci


     ! print final lofex information
     ! -----------------------------
     call final_print_lofex(exc_array,ove_array,nexc,use_ccs,conv)
     call mem_dealloc(ove_array)
     call mem_dealloc(exc_array)
     call mem_dealloc(conv)


     ! Restore input matrices
     if (restart) then
        call mat_free(D)
     else
        if(DECinfo%noaofock) then
           ! We need to read Fock file first because it 
           ! is not stored in full molecule structure.
           call molecule_get_fock(molecule,lsit)
        end if

        call mat_init(F,nb,nb)
        call mat_set_from_full(Molecule%fock%p%p,1.0_realk,F)
     end if

     ! Delete molecule structure
     call molecule_finalize(molecule,.true.,free_lofex=.true.)
     call mat_free(NTLMO)

  end subroutine lofex_driver


  !> \brief:  Perform CCS calculation if needed by lofex
  !> \author: Pablo Baudin
  !> \date:   Mar. 2016
  subroutine lofex_ccs_starting_guess(nb,restart,read_hf_files,F,D,lsit,config)

     implicit none

     !> number of basis functions
     integer, intent(in) :: nb
     !> try to read files for restart
     logical, intent(in) :: restart, read_hf_files
     !> Fock and density matrices
     type(matrix), intent(inout) :: F,D
     !> Integral settings
     type(lsitem), intent(inout) :: lsit
     !> General configuration settings
     type(configItem), intent(inout) :: config

     integer :: funit
     character(25) :: filename
     real(realk) :: dummy
     logical :: do_ccs, exists
     type(DECsettings) :: DECinfo_copy
     type(matrix) :: CMO

     do_ccs = .true.

     ! Check wether a CCS calculation is required
     ! ------------------------------------------
     if (restart) then
        do_ccs = .false.
        ! Having this file is enough not to redo the ccs calculation
        write(filename,'(a,i3.3,a)') 'ccs_rsp_eigenvecs_ao.restart'
        inquire(file=filename,exist=exists)
        if (.not.exists) do_ccs = .true.
     end if

     if (do_ccs) then
        ! save DECinfo
        DECinfo_copy = DECinfo

        DECinfo%full_molecular_cc = .true.
        DECinfo%do_lofex = .false.
        DECinfo%use_singles=.true. 
        DECinfo%NO_MO_CCSD  = .true.
        DECinfo%ccmodel = MODEL_RICCS
        DECinfo%ccresp%save_vectors = .false.
        DECinfo%lofex%save_ao_vectors = .true.

        ! by setting use canonical we enforce the use of canonical orbitals
        ! which should ALWAYS corresponds to the one on file (cmo_orbitals.u)
        DECinfo%use_canonical = .true.

        ! perform CCS calculation
        if (read_hf_files) then
           call dec_main_prog_file(lsit,config)
        else
           call mat_init(CMO,nb,nb)
           funit = -1
           call lsopen(funit,'cmo_orbitals.u','old','unformatted')
           call mat_read_from_disk(funit,CMO,.true.)
           call lsclose(funit,'KEEP')
           call dec_main_prog_input(lsit,config,F,D,CMO,dummy)
           call mat_free(CMO)
        end if

        ! reset data
        DECinfo = DECinfo_copy
     end if

  end subroutine lofex_ccs_starting_guess


  !> \brief:  Genereate mixed orbital space (NTO/LMO).
  !           Try reading it from disk
  !           Or read NTOs from disk and localize the rest
  !
  !> \author: Pablo Baudin
  !> \date:   Feb. 2016
  subroutine lofex_generate_mixed_orbital_space(iexc,nc,no,nv,nx,nb,S,NTLMO, &
        & restart,use_ccs,omega,lsit,config,iter)

     implicit none

     !> index of current excited state
     integer, intent(in) :: iexc
     !> number of core, occupied, virtual and atomic orbitals
     integer, intent(in) :: nc,no,nv,nx,nb
     !> mixed orbital space matrix
     type(Matrix) :: S, NTLMO
     !> Try to read files from disk
     logical, intent(in) :: restart
     !> Use vector to get NTOs
     logical, intent(in) :: use_ccs
     !> CCS excitation energy (output)
     real(realk), intent(inout) :: omega
     !> Integral settings
     type(lsitem), intent(inout) :: lsit
     !> General configuration settings
     type(configItem), intent(inout) :: config
     !> lofex macro iterations counter
     integer, intent(in) :: iter

     ! Local variables
     type(Matrix) :: tmp
     real(realk) :: norm
     real(realk), pointer :: sv(:)
     integer :: i, nsv, nolmo, nvlmo, funit, output
     logical :: exists, read_lofex, try_restart
     character(len=30) :: filename

     output = DECinfo%output
     read_lofex = .false.
     try_restart = .true.

     ! if this routine is called with iter > 1 then
     ! we need to read a correlated vector (e.g.) CC2
     ! to generate the mixed orbital space (NTO/LMO)
     ! ----------------------------------------------
     if (iter>1) then
        call get_ntos_from_cc_rsp_vectors(iter,iexc,nc,no,nv,nb,nsv,sv,omega,S,NTLMO,lsit)
        try_restart = .false. ! do not try to read previous spaces
     end if


     ! try to read space from file
     ! ---------------------------
     if (restart.and.try_restart) then
        funit = -1
        write(filename,'(a,i3.3,a)') 'lofex',iexc,'_orbitals.restart'
        inquire(file=filename,exist=exists)
        if (exists) then
           call lsopen(funit,filename,'old','unformatted')
           call mat_read_from_disk(funit,NTLMO)
           call lsclose(funit,'KEEP')
           read_lofex = .true.
           print *, filename," succesfuly read from disk"
        end if
     end if
      
      
     ! if hybrid NTO/LMO space not read from file then build it
     ! --------------------------------------------------------
     if (.not. read_lofex) then
      
      
        if (use_ccs.and.(iter==1)) then
           ! Generate NTOs from CCS response vector
           ! --------------------------------------
           call get_ntos_from_cc_rsp_vectors(iter,iexc,nc,no,nv,nb,nsv,sv,omega,S,NTLMO,lsit)

        else if (iter==1) then
           ! Read natural transition orbitals (NTO) from disk.
           ! -------------------------------------------------
           funit = -1
           write(filename,'(a,i3.3,a)') 'nto',iexc,'_orbitals.restart'
           inquire(file=filename,exist=exists)
           if (exists) then
              call lsopen(funit,filename,'old','unformatted')
              call read_64bit_to_int(funit,nsv)
              !nsv = min(no-nc,nv)
              call mem_alloc(sv,nsv)
              read(funit) sv
              call mat_read_from_disk(funit,NTLMO)
              call lsclose(funit,'KEEP')
           else
              call lsquit("LoFEx requires NTOs to be on disk!",output)
           end if
        end if
      
      
        ! Keep only dominant pair of NTOs
        ! -------------------------------
        norm = 0.0e0_realk
        do i=1,nsv
           norm = norm + sv(i)*sv(i)
        end do
        i = 1
        write(output,'(/,x,a,f10.6,a/)') "LOFEX: Relative importance of dominant pair of NTOs: sv^2 =",&
           & 100*sv(i)*sv(i)/norm,"%" 
        call mem_dealloc(sv)
      
      
        ! Localize all but dominant pair of  NTOs.
        ! ----------------------------------------
        nolmo = no - i
        nvlmo = nv - i 
      
        ! TODO: avoid using %elms with mat type
        call mat_init(tmp,nb,nolmo+nvlmo)
        ! copy frozen core orbital (nothing to do with frozen core approx)
        tmp%elms(1:nb*nc) = NTLMO%elms(1:nb*nc)
        ! copy valence orbitals minus occupied NTOs
        tmp%elms(1+nb*nc:nb*nolmo) = NTLMO%elms(1+nb*(nc+i):nb*no)
        ! copy virtual orbitals minus virtual NTOs
        tmp%elms(1+nb*nolmo:nb*(nolmo+nvlmo)) = NTLMO%elms(1+nb*(no+i):nb*nx)
      
        if (DECinfo%lofex%list/=6) then
           call optimloc(tmp,nolmo,config%decomp%cfg_mlo_m,lsit,config%davidOrbLoc)
        end if
      
        ! copy back localized part to NTLMO matrix which now is a mixed NTO/localized space
        NTLMO%elms(1:nb*nc) = tmp%elms(1:nb*nc)
        NTLMO%elms(1+nb*(nc+i):nb*no) = tmp%elms(1+nb*nc:nb*nolmo)
        NTLMO%elms(1+nb*(no+i):nb*nx) = tmp%elms(1+nb*nolmo:nb*(nolmo+nvlmo))
        call mat_free(tmp)
      
      
        ! write hybrid NTO/LMO coef to file
        ! ---------------------------------
        funit = -1
        write(filename,'(a,i3.3,a)') 'lofex',iexc,'_orbitals.restart'
        call lsopen(funit,filename,'unknown','unformatted')
        call mat_write_to_disk(funit,NTLMO)
        call lsclose(funit,'KEEP')

     end if

  end subroutine lofex_generate_mixed_orbital_space


  !> \brief: final print of lofex information
  !> \author: Pablo Baudin
  !> \date: Feb. 2016
  subroutine final_print_lofex(exc,ove,nexc,use_ccs,conv)
     implicit none
     integer, intent(in) :: nexc
     real(realk), intent(in) :: exc(nexc,2), ove(nexc)
     logical, intent(in) :: use_ccs, conv(nexc)
     integer :: n

     write(DECinfo%output,*)
     write(DECinfo%output,*)
     write(DECinfo%output,*)
     write(DECinfo%output,*)"                 $$\                $$$$$$$$\ $$$$$$$$\           "
     write(DECinfo%output,*)"                 $$ |               $$  _____|$$  _____|          "
     write(DECinfo%output,*)"                 $$ |      $$$$$$\  $$ |      $$ |      $$\   $$\ "
     write(DECinfo%output,*)"                 $$ |     $$  __$$\ $$$$$\    $$$$$\    \$$\ $$  |"
     write(DECinfo%output,*)"                 $$ |     $$ /  $$ |$$  __|   $$  __|    \$$$$  / "
     write(DECinfo%output,*)"                 $$ |     $$ |  $$ |$$ |      $$ |       $$  $$<  "
     write(DECinfo%output,*)"                 $$$$$$$$\\$$$$$$  |$$ |      $$$$$$$$\ $$  /\$$\ "
     write(DECinfo%output,*)"                 \________|\______/ \__|      \________|\__/  \__|"
     write(DECinfo%output,*)
     write(DECinfo%output,*)
     write(DECinfo%output,*)
     write(DECinfo%output,'(6x,a)')   '******************************************************************************'
     if (use_ccs) then
        write(DECinfo%output,'(6x,a)')   '*                          RICCS excitation energies                         *'
     else
        write(DECinfo%output,'(6x,a)')   '*                           TDHF excitation energies                         *'
     end if
     write(DECinfo%output,'(6x,a)')   '******************************************************************************'
     write(DECinfo%output,'(/,6x,a)') '      Exci.    Hartree           eV            cm-1'
     do n=1,nexc
        write(DECinfo%output,'(8x,i7,4X,3g15.7)') n,exc(n,1),exc(n,1)*hartree_to_eV,exc(n,1)*hartree_to_cm1
     end do
     write(DECinfo%output,'(//6x,a)') '******************************************************************************'
     write(DECinfo%output,'(6x,a,22x,2a,20x,a)') '*',DECinfo%cc_models(DECinfo%ccmodel),'LoFEx  excitation energies','*'
     write(DECinfo%output,'(6x,a)') '******************************************************************************'
     write(DECinfo%output,'(/,6x,a)') '      Exci.    Hartree           eV            cm-1       Overlap w. guess   '
     do n=1,nexc
        if (.not.conv(n)) cycle
        write(DECinfo%output,'(8x,i7,4X,4g15.7)') n,exc(n,2),exc(n,2)*hartree_to_eV,exc(n,2)*hartree_to_cm1,ove(n)
     end do
     write(DECinfo%output,*)
     write(DECinfo%output,*)
     write(DECinfo%output,*)

  end subroutine final_print_lofex


  subroutine append_new_root_to_file(first_state,nb,nroots_on_disk)

     implicit none

     logical, intent(in) :: first_state
     integer, intent(in) :: nb
     integer, intent(inout) :: nroots_on_disk

     type(matrix) :: eivec
     real(realk) :: eival
     integer :: funit, i, a, k, p, q
     logical :: file_exists
     character(40) :: filename


     ! read last cc vector containing only the last root
     filename = "cc_rsp_eigenvecs_ao.restart"
     inquire(file=filename,exist=file_exists)
     if (file_exists) then

        ! Read AO eigenvectors from disk
        funit = -1
        call lsopen(funit,filename,'old','unformatted')
        rewind(funit)
        call mat_init(eivec,nb,nb)

        call read_64bit_to_int(funit,k)
        if (k>1) call lsquit("append_new_root_to_file: file dimension&
           & don't match",DECinfo%output)

        call read_64bit_to_int(funit,k)
        read(funit) eival ! excitation energy corresponding to vector
        call mat_read_from_disk(funit,eivec,.true.)
        call lsclose(funit,'KEEP') 

        ! append optimized vector to file
        filename = "lofex_opt_roots_ao.restart"
        funit = -1
        inquire(file=filename,exist=file_exists)
        if(first_state) then
           nroots_on_disk = 0
           call lsopen(funit,filename,'REPLACE','UNFORMATTED')
           rewind(funit)
        else if (file_exists) then
           call lsopen(funit,filename,'OLD','UNFORMATTED',POSIN='APPEND')
        else
           call lsquit("append_new_root_to_file: inconsistency 1")
        end if

        call mat_write_to_disk(funit,eivec)
        call lsclose(funit,'KEEP') 
        call mat_free(eivec)

        ! update counter of roots on disk
        nroots_on_disk = nroots_on_disk + 1

     else
        call lsquit("append_new_root_to_file: inconsistency 2")
     end if

     ! delete MO file to avoid restart issues
     funit = -1
     filename = "lofex_opt_roots_mo.restart"
     call lsopen(funit,filename,'unknown','unformatted')
     call lsclose(funit,'DELETE')

  end subroutine append_new_root_to_file
end module dec_main_mod
