!> @file
!> Main driver for DEC program. 

!> \author Marcin Ziolkowski (modified for Dalton by Kasper Kristensen)
!> \date 2010-09

module dec_main_mod

#define version 0
#define subversion 2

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
    call mat_free(D)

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
    character(len=10) :: program_version
    character(len=50) :: MyHostname
    integer, dimension(8) :: values
    real(realk) :: tcpu1, twall1, tcpu2, twall2, EHF,Ecorr,Eerr,ES2
    real(realk) :: molgrad(3,Molecule%natoms)  


    call LSTIMER('START',tcpu1,twall1,DECinfo%output)    

    ! Set DEC memory
    call get_memory_for_dec_calculation()

    if(.not. DECinfo%full_molecular_cc) then
       write(program_version,'("v:",i2,".",i2.2)') version,subversion
       ! =============================================================
       ! Main program 
       ! =============================================================
       write(DECinfo%output,*) 
       write(DECinfo%output,*)
       write(DECinfo%output,'(4X,a)') '============================================================================='
       write(DECinfo%output,'(4X,a,a)') &
            '             -- Divide, Expand & Consolidate Coupled-Cluster -- ',program_version
       write(DECinfo%output,'(4X,a)') '============================================================================='
       write(DECinfo%output,*)
    end if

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
       write(DECinfo%output,'(/,4X,a,/)') 'Full molecular calculation is carried out...'
       call full_driver(molecule,mylsitem,D,EHF,Ecorr)
       ! --
    else
       ! -- Initialize DEC driver for energy calculation
       write(DECinfo%output,'(/,4X,a,/)') 'DEC calculation is carried out...'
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
  ! The driver use NTOs from CIS or TD-HF to define minimal orbital
  ! spaces required to describe a given excitation energy.
  ! We then solve the amplitude and eigenvalue problem in the minimal
  ! space and repeat with increased orbital spaces until convergence.
  subroutine lofex_driver(ls,config,restart,F,D,S)

     implicit none

     !> Integral settings
     type(lsitem), intent(inout) :: ls
     !> General configuration settings
     type(configItem), intent(inout) :: config
     !> Restarting from HF and response 
     logical, intent(in) :: restart
     !> density and AO-fock matrices and overlap matrix
     type(Matrix), intent(inout) :: D, F, S

     ! Local variables
     type(fullmolecule) :: molecule
     type(Matrix) :: NTLMO, CMO
     real(realk) :: dummy_ener
     real(realk), pointer :: exc_array(:,:), ove_array(:), hack_array(:)
     integer :: iexc, nexc, nc, no, nv, nx, nb, funit
     logical :: do_ccs


     nb = get_num_basis_functions(ls)

     ! Check how NTOs and starting guess should be calculated
     ! ------------------------------------------------------
     do_ccs = .true.
     if (config%response%tasks%getNTOs) then
        if (config%decomp%cfg_rsp_nexcit == DECinfo%ccresp%nexcit) then
           write(DECinfo%output,*) "LOFEX: NTOs and starting guess generated from TD-SCF"
           do_ccs = .false.
        else
           write(DECinfo%output,*) "WARNING: Inconsistent input between TD-SCF and LoFEx"
           write(DECinfo%output,*) "WARNING: NTOs and starting get will be generated from CCS"
           do_ccs = .true.
        end if
     else
        write(DECinfo%output,*) "LOFEX: NTOs and starting guess generated from CCS"
        do_ccs = .true.
     end if


     ! Get CCS excitation energies and vectors (on disk)
     ! -------------------------------------------------
     if (do_ccs) then
        call lsquit("LoFEx not working with CCS yet",DECinfo%output)
        DECinfo%full_molecular_cc = .true.
        DECinfo%do_lofex = .false.
        DECinfo%use_singles=.true. 
        DECinfo%NO_MO_CCSD  = .true.
        DECinfo%ccmodel = MODEL_RICCS
        DECinfo%ccresp%print_eigenvecs = .true.
        call mat_init(CMO,nb,nb)
        call lsopen(funit,'cmo_orbitals.u','OLD','UNFORMATTED')
        call mat_read_from_disk(funit,CMO,.true.)
        call lsclose(funit,'KEEP')
        if (restart) then
           ! do nothing and assume CCS file is present
           !call dec_main_prog_file(ls,config)
        else
           funit = -1
           call dec_main_prog_input(ls,config,F,D,CMO,dummy_ener)
        end if
        DECinfo%ccmodel = MODEL_RICC2
        DECinfo%full_molecular_cc = .false.
        DECinfo%do_lofex = .true.
        DECinfo%ccresp%print_eigenvecs = .false.
     end if


     ! Initialization
     ! --------------
     call lofex_init_molecule(molecule,ls,restart,D,F)

     nc = molecule%ncore
     no = molecule%nocc
     nv = molecule%nvirt
     nx = molecule%nMO
     nexc = DECinfo%ccresp%nexcit

     call mem_alloc(exc_array,nexc,2)
     call mem_alloc(ove_array,nexc)
     call mat_init(NTLMO,nb,nx)

     ! Loop over required excitation energies
     ! --------------------------------------
     exci: do iexc=1,nexc


        ! Generate mixed orbital space from NTOs and LMOs
        ! -----------------------------------------------
        call lofex_generate_mixed_orbital_space(iexc,nc,no,nv,nx,nb,NTLMO,CMO, &
           & restart,do_ccs,exc_array(iexc,1),ls,config)

  
        ! MO Fock matrix and MO coef in molecule structure
        call molecule_generate_basis(molecule,NTLMO%elms)
        call molecule_mo_fock(molecule)

        ! Get absolute overlap matrix for space selection
        call molecule_init_abs_overlap(molecule,ls)

        ! Get carthesian moments
        call molecule_get_carmom(molecule,ls)

        ! Interatomic distances in atomic units
        call mem_alloc(molecule%DistanceTable,molecule%nfrags,molecule%nfrags)
        call GetDistances(molecule,ls,DECinfo%output) 

        if (.not.do_ccs) then
           ! Read TDHF eigenvectors and transform to local basis for starting guess
           call transform_exc_vec_tdscf(nb,no,nv,D,S,NTLMO,iexc,exc_array(iexc,1))
        end if


        !==============================================================================!
        !                         MAIN LOFEX CALL: MOS OPTIMIZATION                    !
        !==============================================================================!
        !
        !> Select minimal orbital space (MOS)
        !> Calculate CC amplitudes 
        !> Diagonalize Jaconbian => get excitation energy
        !> Increase size of MOS
        !> Repeat until self-consistent excitation energy
        DECinfo%ccresp%nexcit = iexc
        call dec_main_prog(ls,config,molecule,D,dummy_ener)
        

        ! Store optimized excitation energy and overlap with guess for state n
        exc_array(iexc,2) = DECinfo%lofex%exci
        ove_array(iexc) = DECinfo%lofex%overlap


        ! Deallocate state specific information
        call molecule_finalize(molecule,.true.,free_lofex=.false.)

     end do exci


     ! print final lofex information
     ! -----------------------------
     call final_print_lofex(exc_array,ove_array,nexc)
     call mem_dealloc(ove_array)
     call mem_dealloc(exc_array)


     ! Restore input matrices
     if (restart) then
        call mat_free(D)
     else
        if(DECinfo%noaofock) then
           ! We need to read Fock file first because it 
           ! is not stored in full molecule structure.
           call molecule_get_fock(molecule,ls)
        end if

        call mat_init(F,nb,nb)
        call mat_set_from_full(Molecule%fock%elm2,1.0_realk,F)
     end if

     ! Delete molecule structure
     call molecule_finalize(molecule,.true.,free_lofex=.true.)
     call mat_free(NTLMO)
     if (do_ccs) call mat_free(CMO)

  end subroutine lofex_driver


  !> \brief:  Genereate mixed orbital space (NTO/LMO).
  !           Try reading it from disk
  !           Or read NTOs from disk and localize the rest
  !
  !> \author: Pablo Baudin
  !> \date:   Feb. 2016
  subroutine lofex_generate_mixed_orbital_space(iexc,nc,no,nv,nx,nb,NTLMO,CMO, &
        & restart,do_ccs,omega,ls,config)

     implicit none

     !> index of current excited state
     integer, intent(in) :: iexc
     !> number of core, occupied, virtual and atomic orbitals
     integer, intent(in) :: nc,no,nv,nx,nb
     !> mixed orbital space matrix and CMO
     type(Matrix) :: NTLMO, CMO
     !> Restarting from HF and response 
     logical, intent(in) :: restart
     !> Use vector to get NTOs
     logical, intent(in) :: do_ccs
     !> CCS excitation energy (output)
     real(realk), intent(inout) :: omega
     !> Integral settings
     type(lsitem), intent(inout) :: ls
     !> General configuration settings
     type(configItem), intent(inout) :: config

     ! Local variables
     type(Matrix) :: tmp
     real(realk) :: norm
     real(realk), pointer :: sv(:)
     integer :: i, nsv, nolmo, nvlmo, funit, output
     logical :: exists, read_lofex
     character(len=30) :: filename



     ! try to read space from file
     ! ---------------------------
     output = DECinfo%output
     read_lofex = .false.
     if (restart) then
        funit = -1
        write(filename,'(a,i3.3,a)') 'lofex',iexc,'_orbitals.restart'
        inquire(file=filename,exist=exists)
        if (exists) then
           call lsopen(funit,filename,'unknown','unformatted')
           call mat_read_from_disk(funit,NTLMO)
           call lsclose(funit,'KEEP')
           read_lofex = .true.
           print *, filename," succesfuly read from disk"
        end if
        ! set number of NTO pairs to 1
        i = 1
     end if
      
      
     ! if hybrid NTO/LMO space not read from file then build it
     ! --------------------------------------------------------
     if (.not. read_lofex) then
      
      
        if (do_ccs) then
           ! Generate NTOs from CCS response vector
           ! --------------------------------------
           call get_ntos_from_cc_rsp_vectors(iexc,nc,no,nv,nb,nsv,sv,omega,NTLMO,CMO)

        else
           ! Read natural transition orbitals (NTO) from disk.
           ! -------------------------------------------------
           funit = -1
           write(filename,'(a,i3.3,a)') 'nto',iexc,'_orbitals.restart'
           inquire(file=filename,exist=exists)
           if (exists) then
              call lsopen(funit,filename,'unknown','unformatted')
              call read_64bit_to_int(funit,nsv)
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
      
        call optimloc(tmp,nolmo,config%decomp%cfg_mlo_m,ls,config%davidOrbLoc)
      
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

        ! transform CCS vector to new basis
        ! ---------------------------------
     end if

  end subroutine lofex_generate_mixed_orbital_space


  !> \brief: final print of lofex information
  !> \author: Pablo Baudin
  !> \date: Feb. 2016
  subroutine final_print_lofex(exc,ove,nexc)
     implicit none
     integer, intent(in) :: nexc
     real(realk), intent(in) :: exc(nexc,2), ove(nexc)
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
     write(DECinfo%output,'(6x,a)')   '*                           TDHF excitation energies                         *'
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
        write(DECinfo%output,'(8x,i7,4X,4g15.7)') n,exc(n,2),exc(n,2)*hartree_to_eV,exc(n,2)*hartree_to_cm1,ove(n)
     end do
     write(DECinfo%output,*)
     write(DECinfo%output,*)
     write(DECinfo%output,*)

  end subroutine final_print_lofex


  subroutine get_ntos_from_cc_rsp_vectors(iexc,nc,no,nv,nb,nsv,sv,omega,NTO,CMO)

     implicit none

     !> dimensions
     integer, intent(in) :: iexc, nc, no, nv, nb
     !> number of singular values
     integer, intent(inout) :: nsv
     !> singular values on output
     real(realk), pointer :: sv(:)
     !> CCS excitation energy (output)
     real(realk), intent(inout) :: omega
     !> Matrix containing NTOs on output
     type(matrix), intent(inout) :: NTO
     !> Matrix containing canonical orbitals
     type(matrix), intent(inout) :: CMO


     ! Local variables
     real(realk), pointer :: optwrk(:), vector(:,:), Uocc(:,:), Vvir(:,:), dummy(:)

     integer :: nval, dim1, dim2, M, i, a
     integer :: INFO, lwork
     integer, pointer :: iwork(:)

     integer :: funit
     logical :: exists
     character(len=30) :: filename


     nval = no-nc
     call mem_alloc(vector,nv,no)

     ! Read cc response eigenvectors from disk
     ! ---------------------------------------
     funit = -1
     filename = 'cc_rsp_vecs.restart'
     inquire(file=filename,exist=exists)
     if (exists) then
        call lsopen(funit,filename,'unknown','unformatted')

        call read_64bit_to_int(funit,M) ! number of vectors on file
        call read_64bit_to_int(funit,dim1) ! first dim of vector
        call read_64bit_to_int(funit,dim2) ! second dim of vector

        ! check dimensions
        if ((iexc>M).or.(dim1/=nv).or.(dim2/=no)) then
           call lsquit("get_ntos_from_cc_rsp_vectors: dimensions don't match",DECinfo%output)
        end if

        ! read eigenvalues
        call mem_alloc(dummy,M)
        read(funit) dummy
        omega = dummy(iexc)
        call mem_dealloc(dummy)

        ! read vectors until iexc
        do i=1,iexc
           read(funit) vector
        end do
        call lsclose(funit,'KEEP')

     else
        call lsquit("LoFEx: cc_rsp_vecs.restart not present",DECinfo%output)
     end if


     ! Get NTOs by SVD of response vector
     ! ----------------------------------
     call mem_alloc(optwrk,1)
     call mem_alloc(Uocc,nval,nval)
     call mem_alloc(Vvir,nv,nv)
     nsv= min(nval,nv)
     call mem_alloc(sv,nsv)
     call dgesvd('A','A',nv,nval,vector(1:nv,nc+1:no),nv,SV,Vvir,nv,Uocc,nval,optwrk,-1,INFO)
     lwork = optwrk(1)
     call mem_dealloc(optwrk)
     call mem_alloc(optwrk,lwork)
     call dgesvd('A','A',nv,nval,vector(1:nv,nc+1:no),nv,SV,Vvir,nv,Uocc,nval,optwrk,lwork,INFO)
     call mem_dealloc(optwrk)
     call mem_dealloc(vector)

     if (INFO<0) then
        print *, "SVD Illlegal value for argument ",-i," for excitation",iexc
        call lsquit("ERROR(get_natural_transition_orbitals): SVD Illlegal value",-1)
     else if (INFO>0) then
        print *, "SVD did not converge for excitation",iexc
        call lsquit("ERROR(get_natural_transition_orbitals): SVD did not converge",-1)
     end if


     ! Get transformation matrices from basis to NTOs
     ! ----------------------------------------------

     ! The core part is canonical
     NTO%elms(1:nc*nb) = CMO%elms(1:nc*nb)

     ! The valence part: sum_i C_[alpha,i] U_[j,i]
     i = 1 + nb*nc
     a = nb*no
     call dgemm('n','n',nb,nval,nval,1.0E0_realk,CMO%elms(i:a),nb, &
        & Uocc,nval,0.0E0_realk,NTO%elms(i:a),nb)

     ! The virtual part: sum_a C_[alpha,a] V_[a,b]
     i = 1 + nb*no
     a = nb*(no+nv)
     call dgemm('n','t',nb,nv,nv,1.0E0_realk,CMO%elms(i:a),nb, &
        & Vvir,nv,0.0E0_realk,NTO%elms(i:a),nb)

     call mem_dealloc(Uocc)
     call mem_dealloc(Vvir)

  end subroutine get_ntos_from_cc_rsp_vectors


end module dec_main_mod
