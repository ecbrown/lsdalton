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
    integer :: funit 
     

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


    !if Hack call
    if(DECinfo%Hack) then
       write(DECinfo%output,'(/,4X,a,/)') 'Hack Full molecular calculation is carried out...'
       call full_driver(molecule,mylsitem,D,EHF,Ecorr)
       funit = -1
       call lsopen(funit,'hackdimension.out','replace','unformatted')
        write(funit) molecule%ncore, molecule%nval, molecule%nvirt
        call lsclose(funit,'KEEP')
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
  subroutine lofex_driver(ls,config,restart,D,F,S)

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
     type(Matrix),pointer :: trans(:)
     type(Matrix) :: Uocc, Vvir, NTO, C
     type(Matrix) :: tempm1, tempm2

     real(realk) :: norm, xvec, yvec, ener, oldx
     real(realk), pointer :: optwrk(:), sv(:)
     real(realk), pointer :: exc_array(:,:), ove_array(:), hack_array(:)

     integer :: p,q,a,i,n,nsv,ncor,nval,iter,nfco
     integer :: nexci,nocc,nvir,ndim,nolmo, nvlmo, nato, nMO
     integer :: output,lun
     integer :: INFO, lwork
     integer, pointer :: iwork(:)
     logical :: exists, read_lofex

     character(len=30) :: filename
     character(len=80) :: word

     ! Initialization
     ! **************
     output = DECinfo%output
     call lofex_init_molecule(molecule,ls,restart,D,F)

     ndim = molecule%nbasis
     ncor = molecule%ncore
     nato = molecule%natoms
     nocc = molecule%nocc
     nval = molecule%nval
     nvir = molecule%nvirt
     nMO  = molecule%nMO
     nfco = 0
     if (DECinfo%frozencore) nfco = ncor
     nsv = min(nval,nvir)
     nexci = DECinfo%ccresp%nexcit

     call mem_alloc(sv,nsv)
     call mem_alloc(exc_array,nexci,2)
     call mem_alloc(ove_array,nexci)
     call mat_init(NTO,ndim,nMO)

     ! Loop over required excitation energies
     ! **************************************
     exci: do n=1,nexci


        ! try to read space from file
        ! ---------------------------
        read_lofex = .false.
        if (restart) then
           lun = -1
           write(filename,'(a,i3.3,a)') 'lofex',n,'_orbitals.restart'
           inquire(file=filename,exist=exists)
           if (exists) then
              call lsopen(lun,filename,'unknown','unformatted')
              call mat_read_from_disk(lun,NTO)
              call lsclose(lun,'KEEP')
              read_lofex = .true.
              print *, filename," succesfuly read from disk"
           end if
           ! set number of NTO pairs to 1
           i = 1
        end if


        ! if hybrid NTO/LMO space not read from file then build it
        ! --------------------------------------------------------
        if (.not. read_lofex) then

           ! Read natural transition orbitals (NTO) from disk.
           ! *************************************************
           lun = -1
           write(filename,'(a,i3.3,a)') 'nto',n,'_orbitals.restart'
           call lsopen(lun,filename,'unknown','unformatted')
           read (lun) sv
           call mat_read_from_disk(lun,NTO)
           call lsclose(lun,'KEEP')


           ! Keep only dominant pair of NTOs
           ! *******************************
           norm = 0.0e0_realk
           do i=1,nsv
              norm = norm + sv(i)*sv(i)
           end do
           i = 1
           write(output,'(/,x,a,i5,a)') "LOFEX: The first ",i," NTO are frozen, the rest are localized"
           write(output,'(x,a,F8.3,/)') "LOFEX: smallest frozen NTO's relative sv^2",100*sv(i)*sv(i)/norm,"%"


           ! Localize all but most important NTOs.
           ! *************************************
           nolmo = nocc - i
           nvlmo = nvir - i 

           call mat_init(tempm1,ndim,nolmo+nvlmo)
           ! copy frozen core orbital (nothing to do with frozen core approx)
           tempm1%elms(1:ndim*ncor) = NTO%elms(1:ndim*ncor)
           ! copy valence orbitals minus occupied NTOs
           tempm1%elms(1+ndim*ncor:ndim*nolmo) = NTO%elms(1+ndim*(ncor+i):ndim*nocc)
           ! copy virtual orbitals minus virtual NTOs
           tempm1%elms(1+ndim*nolmo:ndim*(nolmo+nvlmo)) = NTO%elms(1+ndim*(nocc+i):ndim*nMO)

           call optimloc(tempm1,nolmo,config%decomp%cfg_mlo_m,ls,config%davidOrbLoc)

           ! copy back localized part to NTO matrix which now is a mixed NTO/localized space
           NTO%elms(1:ndim*ncor) = tempm1%elms(1:ndim*ncor)
           NTO%elms(1+ndim*(ncor+i):ndim*nocc) = tempm1%elms(1+ndim*ncor:ndim*nolmo)
           NTO%elms(1+ndim*(nocc+i):ndim*nMO) = tempm1%elms(1+ndim*nolmo:ndim*(nolmo+nvlmo))
           call mat_free(tempm1)


           ! write hybrid NTO/LMO coef to file
           ! ---------------------------------
           lun = -1
           write(filename,'(a,i3.3,a)') 'lofex',n,'_orbitals.restart'
           call lsopen(lun,filename,'unknown','unformatted')
           call mat_write_to_disk(lun,NTO)
           call lsclose(lun,'KEEP')
        end if
  
        ! MO Fock matrix and MO coef in molecule structure
        call molecule_generate_basis(molecule,NTO%elms)
        call molecule_mo_fock(molecule)

        ! Get absolute overlap matrix for space selection
        call molecule_init_abs_overlap(molecule,ls)

        ! Get carthesian moments
        call molecule_get_carmom(molecule,ls)

        !> Interatomic distances in atomic units
        call mem_alloc(molecule%DistanceTable,molecule%nfrags,molecule%nfrags)
        call GetDistances(molecule,ls,output) 

        !> Read TDHF/CIS eigenvectors and transform to local basis for starting guess
        call transform_rsp_eigenvecs(ndim,nocc,nvir,D,S,NTO,n,exc_array(n,1))


        ! Get excitation energy:
        ! **********************
        DECinfo%ccresp%nexcit = n
        DECinfo%lofex%nNTO_pairs=i
        iter=1
        call setup_lofex(nocc-nfco,nvir,nato,iter)
        call dec_main_prog(ls,config,molecule,D,ener)
        oldx = DECinfo%lofex%exci

        if (DECinfo%lofex%norb>=nMO) then
           write(output,'(x,a)') "LOFEX: full orbital space has been included (quiting)"
           write(output,'(x,a,F10.6)') "LOFEX: excitation energy =",DECinfo%lofex%exci
           exc_array(n,2) = DECinfo%lofex%exci
           ove_array(n) = DECinfo%lofex%overlap
           call molecule_finalize(molecule,.true.,free_lofex=.false.)
           cycle
        else
           write(output,'(x,a,i4)') "LOFEX: excitation energy NOT converged yet:",iter
           write(output,'(x,a,F10.6)') "LOFEX: excitation energy =",DECinfo%lofex%exci
        end if

        if (DECinfo%lofex%hack) then
           call mem_alloc(hack_array,DECinfo%lofex%maxit)
           hack_array(iter) = DECinfo%lofex%exci
        end if

        ! Loop until convergence:
        ! ***********************
        do iter=2,DECinfo%lofex%maxit
           call setup_lofex(nocc-nfco,nvir,nato,iter)
           call dec_main_prog(ls,config,molecule,D,ener)

           ! check convergence
           ! -----------------
           if (DECinfo%lofex%hack) then
              hack_array(iter) = DECinfo%lofex%exci
           else
              if (abs(oldx-DECinfo%lofex%exci)< DECinfo%lofex%thres) then
                 write(output,'(x,a,i4)') "LOFEX: excitation energy converged in iter:",iter
                 write(output,'(x,a,F10.6)') "LOFEX: excitation energy =",DECinfo%lofex%exci
                 write(output,'(x,a,F10.6)') "LOFEX: energy difference =",abs(oldx-DECinfo%lofex%exci)
                 exc_array(n,2) = DECinfo%lofex%exci
                 ove_array(n) = DECinfo%lofex%overlap
                 exit
              else
                 write(output,'(x,a,i4)') "LOFEX: excitation energy NOT converged yet:",iter
                 write(output,'(x,a,F10.6)') "LOFEX: excitation energy =",DECinfo%lofex%exci
                 write(output,'(x,a,F10.6)') "LOFEX: energy difference =",abs(oldx-DECinfo%lofex%exci)
                 oldx = DECinfo%lofex%exci
              end if
           end if

           ! quick if the full molecule is included
           ! --------------------------------------
           if (DECinfo%lofex%norb >= nMO) then
              write(output,'(x,a,i4)') "LOFEX: full orbital space has been included (quiting)"
              write(output,'(x,a)') "LOFEX: full orbital space has been included (quiting)"
              write(output,'(x,a,F10.6)') "LOFEX: excitation energy =",DECinfo%lofex%exci
              exc_array(n,2) = DECinfo%lofex%exci
              ove_array(n) = DECinfo%lofex%overlap
              exit
           end if
        end do

        if (DECinfo%lofex%hack) then
           ! print all excitations
           write(output,'(a)')
           write(output,'(4x,a)') " nocc   nvir   ntot   freq."
           write(output,'(4x,a)') "----------------------------"
           do i=1,iter
              ! frozen-core cc-pVDZ f12 as ref.
              !write(output,'(3i7,F10.5)') i*5 , i*31 , i*36 , hack_array(i)
              ! frozen-core aug-cc-pVDZ except on hydrogens f12 as ref.
               write(output,'(3i7,F10.5)') i*6 , i*56 , i*62 , hack_array(i)
           end do
           call mem_dealloc(hack_array)
        end if

        call molecule_finalize(molecule,.true.,free_lofex=.false.)

     end do exci

     ! print final lofex information
     ! -----------------------------
     call final_print_lofex(exc_array,ove_array,nexci)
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

        call mat_init(F,ndim,ndim)
        call mat_set_from_full(Molecule%fock%elm2,1.0_realk,F)
     end if

     ! Delete molecule structure
     call molecule_finalize(molecule,.true.,free_lofex=.true.)
     call mem_dealloc(sv)
     call mat_free(NTO)

  end subroutine lofex_driver

  ! setup number of occupied and virtual orbitals to be included in 
  ! orbital space based on iteration idex and number of average atoms
  subroutine setup_lofex(no,nv,na,it)
     implicit none
     integer, intent(in) :: no,nv,na,it

     if (DECinfo%lofex%hack) then
        DECinfo%lofex%nocc = it*6
        DECinfo%lofex%nvir = it*56
        DECinfo%lofex%norb = DECinfo%lofex%nocc + DECinfo%lofex%nvir
     else
        DECinfo%lofex%nocc = it*ceiling(real(no*DECinfo%lofex%navat)/na)
        DECinfo%lofex%nvir = it*ceiling(real(nv*DECinfo%lofex%navat)/na)
        DECinfo%lofex%norb = DECinfo%lofex%nocc + DECinfo%lofex%nvir
     end if

  end subroutine setup_lofex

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

end module dec_main_mod
