!> @file 
!> Settings info and read of input for DEC/Dalton tests (DEC=Divide-Expand-Consolidate Coupled cluster)

!> \brief Settings info for simulated DEC tests.
!> \author \latexonly Kasper Kristensen  \endlatexonly
!> \date 2010-06-16
!>
MODULE DEC_settings_mod
  use files, only : access_stream
  use typedeftype
  use fundamental
  use precision
  use memory_handling
  use dec_typedef_module
  use dec_fragment_utils
  use ls_util
  use matrix_module
  use matrix_operations
  use lsparameters
  use molecule_typetype
#ifdef VAR_MPI
  use infpar_module
  use lsmpi_param, only: LSMPIASYNCP
#endif
  logical :: Frag_Init_SizeNotSet
  
  public ::  check_dec_input,check_cc_input,FullMemoryError,&
       & DEC_settings_print,set_geoopt_FOTs,&
       & find_model_number_from_input, free_decinfo,&
       & config_dec_input, config_dec_multilayer,&
       & set_ml_model, read_ml_input

  private

contains

  !> \brief Read the **DEC or **CC input section in LSDALTON.INP and set 
  !> configuration structure accordingly.
  !> \author Kasper Kristensen
  !> \date September 2010
  SUBROUTINE config_dec_input(input,output,readword,word,fullcalc,doF12,doRI,multilayer)
    implicit none
    !> Logical for keeping track of when to read
    LOGICAL,intent(inout)                :: READWORD
    !> Logical unit number for LSDALTON.INP
    integer,intent(in) :: input
    !> Logical unit number for LSDALTON.OUT
    integer,intent(in) :: output
    !> Word read from input
    character(len=80),intent(inout) :: word
    character(len=80) :: myword, myword2
    !> Is this a full calculation (fullcalc=true, input **CC) 
    !> or a DEC calculation (fullcalc=false, input=**DEC)
    logical,intent(in) :: fullcalc
    !> do we do F12 calc (is a CABS basis required?)
    logical,intent(inout) :: doF12
    !> is a AUX basis required?
    logical,intent(inout) :: doRI
    !> Is the "Multilayer" keyword included in the MOLECULE.INP file?
    logical,intent(in) :: multilayer
    logical,save :: already_called = .false.
    integer :: nworkers
    logical :: use_laplace
    Frag_Init_SizeNotset = .TRUE.
    ! Sanity check that this routine is only called once for either **DEC OR **CC
    if(already_called) then
       call lsquit('Error: LSDALTON.INP must contain EITHER **DEC for DEC calculation OR &
            & **CC for full molecular calculation!',-1)
    else
       ! First call to this routine
       already_called=.true.
    end if

    ! Just to be sure, we set the default values before
    ! applying input values.
    call dec_set_default_config(output)

    ! Is this a DEC or a full calculation?
    DECinfo%full_molecular_cc = fullcalc

    ! Do DEC calculation
    DECinfo%doDEC=.true.
    DECinfo%output =output

    DO

       IF(READWORD) THEN
          READ (input, '(A80)') WORD
          call capitalize_string(word)
          READWORD=.TRUE.
       ENDIF

       IF ((WORD(1:1) .EQ. '!') .OR. (WORD(1:1) .EQ. '#')) CYCLE

       IF(WORD(1:2) .EQ. '**') THEN
          READWORD=.FALSE.
          EXIT
       ENDIF

       IF(WORD(1:13) == '*END OF INPUT') THEN
          EXIT
       END IF


       ! DEC INPUT INFO
       ! **************

       ! See explanation of DEC parameters in type DEC_settings
       DEC_INPUT_INFO: SELECT CASE(WORD)


       ! ****************************************************************************
       ! *               Keywords available for the general user                    *
       ! ****************************************************************************
       ! These keywords should be properly documented for the release.


       ! SNOOP
       ! =====
       case('.SNOOP') 
          ! Perform SNOOP calculation rather than DEC (will be merged at some point)
          DECinfo%SNOOP=.true.

       case('.SNOOPJUSTHF') 
          ! Just do HF calculation in SNOOP and skip correlated CC calculation?
          DECinfo%SNOOPjustHF=.true.

       case('.SNOOPTHR') 
          ! Threshold for residual norm in SNOOP HF calculations
          read(input,*) DECinfo%SNOOPthr

       case('.SNOOPMAXITER')
          ! Maximum number of iterations in SNOOP HF calculations
          read(input,*) DECinfo%SNOOPMaxIter

       case('.SNOOPMAXDIIS')
          ! Maximum number of DIIS vectors to store in SNOOP HF calculations (RH/DIIS scheme)
          read(input,*) DECinfo%SNOOPMaxDIIS
       case('.SNOOP_DEBUG')
          ! Debug prints for SNOOP
          DECinfo%SNOOPdebug=.true.

       case('.SNOOPNOTSAMESPACE')
          !> Do not use full orbital spaces for monomer calculation as defined by natural connection,
          !> rather simply do independent DEC fragment optimization for monomers.
          DECinfo%SNOOPsamespace=.false.

       case('.SNOOPLOCALIZE')
          DECinfo%SNOOPlocalize=.true.

       case('.SNOOPRESTART')
          DECinfo%SNOOPrestart=.true.
          ! Turn on also HF restart
          ! For SNOOP, this will only read true HF info (fock matrix, density, MOs)
          ! but NOT DECinfo, such as carmom.restart and DEC orbitals.
          DECinfo%HFrestart=.true.

       case('.SNOOPONESUB')
          read(input,*) DECinfo%SNOOPonesub
          if(DECinfo%SNOOPonesub<0) then
             call lsquit('Error in SNOOPONESUB input!',-1)
          end if

       case('.SNOOPDECFRAG')
          DECinfo%SNOOPdecfrag=.true.


       ! GENERAL INFO
       ! ============
       case('.DECCO')
          ! DEC orbital-based
          DECinfo%DECCO=.true.

       case('.DECNP')
          ! Alternaitve DEC energy formulation with no pairs:
          DECinfo%DECNP=.true.

          !> select CC model
       case('.MP2') 
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles = .false.  
       case('.RIMP2') 
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles = .false.  
          doRI = .TRUE. !we need an Aux basis 
       case('.SOSRIMP2') 
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles = .false.   !Not used
          doRI = .TRUE. !we need an Aux basis 
          DECinfo%RIMP2_Laplace = .true. !We need laplace transform
!       case('.LAOMP2') 
          !Keyword to calculate the Laplace Transfomed AO based MP2 energy
!          call find_model_number_from_input(word, DECinfo%ccModel)
!          DECinfo%use_singles = .false.  
       case('.LSTHCRIMP2') 
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles = .false.  
          doRI = .TRUE. !we need an Aux basis 
       case('.CC2')
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles=.true. 
       case('.CCS','.CIS')
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles=.true. 
       case('.RICCS','.RICIS')
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles=.true. 
          doRI = .TRUE. !we need an Aux basis 
       case('.CIS(D)','.CPSD2')
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles=.true. 
          doRI = .true.
       case('.CPSD3')
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles=.true. 
          doRI = .true.
       case('.RICC2')
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles=.true. 
          doRI = .TRUE. !we need an Aux basis 
       case('.CCD') 
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%CCDhack=.true.
          DECinfo%use_singles=.true. 
          DECinfo%solver_par=.true.
       case('.CCSD')
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles=.true.; DECinfo%solver_par=.true.
       case('.CCSD(T)') 
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles=.true.; DECinfo%solver_par=.true.
       case('.RPA')
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles=.false.
          DECinfo%solver_par=.true.
       case('.SOSEX')
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles=.false.
          DECinfo%solver_par=.true.
       case('.MP3') 
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles = .false.  
       case('.RIMP3') 
          call find_model_number_from_input(word, DECinfo%ccModel)
          DECinfo%use_singles = .false.  
          doRI = .TRUE. !we need an Aux basis 

       ! CC SOLVER INFO
       ! ==============
       case('.RICCSDINTEGRALS')
          ! Use RI integrals in CC solver applies for CCSD, CC2, MP2 etc. 
          DECinfo%RICCSDINTEGRALS = .TRUE.
          doRI = .TRUE. !we need an Aux basis 
          call lsquit('RICCSDINTEGRALS not consistently implemented',-1)
       case('.CCSDNOSAFE')
          ! Save CCSD amplitudes to be able to restart full CCSD calculation
          DECinfo%CCSDnosaferun=.true.

       case('.CCMAXITER')
          ! Maximum number of CC iterations
          read(input,*) DECinfo%ccMaxIter 

       case('.CCTHR') 
          ! Residual norm threshold for CC amplitude equation
          read(input,*) DECinfo%ccConvergenceThreshold
          DECinfo%CCthrSpecified=.true.

       case('.SUBSIZE')
          read(input,*) DECinfo%ccMaxDIIS
          ! Number of residual vectors to save when solving CC amplitude equation


       ! CCSD(T) INFO
       ! ==============
       case('.PT_ABC'); DECinfo%abc = .true.
       case('.IJK_TILE'); read(input,*) DECinfo%ijk_tile_size
       case('.ABC_TILE'); read(input,*) DECinfo%abc_tile_size
       case('.NBUFFS_IJK'); read(input,*) DECinfo%ijk_nbuffs
       case('.NBUFFS_ABC'); read(input,*) DECinfo%abc_nbuffs
       case('.ACC_ASYNC'); DECinfo%acc_async = .true.
       case('.PT_SINGLE_PREC'); DECinfo%pt_single_prec = .true.
       case('.PT_HACK'); DECinfo%pt_hack = .true.
       case('.PT_HACK2'); DECinfo%pt_hack2 = .true.
       case('.TEST_LEN'); read(input,*) DECinfo%test_len 

       ! DEC CALCULATION 
       ! ===============
       case('.RESTART') 
          !> Restart DEC calculation (only for single point calculations, not geometry optimization)
          DECinfo%HFrestart=.true.           
          DECinfo%DECrestart=.true.           

       case('.HFRESTART') 
          !> Use HF info generated from previous calculation but run DEC calculation from scratch
          DECinfo%HFrestart=.true.           
          DECinfo%DECrestart=.false.           

       case('.NOHFENERGY') 
          !> Do not calculate HF energy
          DECinfo%NOHFenergy=.true.           

       case('.NODENSITY') 
          !> Do not calculate HF energy
          DECinfo%NoDensity=.true.           

       case('.ENFORCERESTART') 
          !> Enforce restart
          DECinfo%HFrestart=.true.           
          DECinfo%DECrestart=.true.           
          DECinfo%EnforceRestart=.true.           
       
       case('.NOTABSORBH')
          !> Do not absorb H atoms when assigning orbitals
          DECinfo%AbsorbHatoms=.false.

       case('.FOT')  
          !> Fragment Optimization Threshold 
          read(input,*) DECinfo%FOT

          ! Use frozen core approximation
       case('.FROZENCORE') 
          DECinfo%frozencore=.true.

          ! Max memory available on node measured in GB. By default set to 16 GB
       case('.MEMORY') 
          read(input,*) DECinfo%memory           
          DECinfo%memory_defined=.true.

       case('.BG_MEMORY') 
          read(input,*) DECinfo%bg_memory           

       case('.GPU_MEMORY') 
          !GPU device memory in GB.  
          read(input,*) DECinfo%gpu_memory           

       case('.EARLYBACKGROUNDBUFFER')
          DECinfo%EarlyBackgroundBuffer  = .true.

       case('.MEMNOTINBACKGROUNDBUFFER')
          !memory in GB
          read(input,*) DECinfo%MemNotInBackgroundBuffer

       case('.ALLOCFULLINFOTENSORSONBACKGROUNDBUFFER')
          DECinfo%AllocFullInfoTensorOnBG = .true.          

       case('.USE_SYS_MEM_INFO') 
          DECinfo%use_system_memory_info = .true.

       case('.GRADIENT') 
          ! Calculate MP2 gradient (without necessarily doing geometry optimization)
          DECinfo%gradient=.true.
          DECinfo%first_order=.true.

       case('.DENSITY') 
          !> Carry out MP2 density calculation (subset of gradient calculation)
          DECinfo%density=.true.
          DECinfo%first_order=.true.

       case('.KAPPATHR') 
          ! Threshold for residual norm of kappabar multiplier equation in first-order MP2 calculations
          read(input,*) DECinfo%kappaTHR

       case('.DECPRINT')
          ! DEC print level
          read(input,*) DECinfo%PL

       case('.MEMDEBUGPRINT')
          ! DEC print level
          DECinfo%MemDebugPrint=.true.

       case('.ONLYOCCPART')
          ! Use only occupied partitioning scheme
          DECinfo%OnlyOccPart=.true.

       case('.ONLYVIRTPART')
          ! Use only virtual partitioning scheme
          DECinfo%OnlyVirtPart=.true.


       ! Read Multilayer DEC scheme keywords
       ! -----------------------------------        
       case('*MULTILAYER')
          !> See if Multilayer keyword is included in MOLECULE.INP
          if(multilayer) then
          !> Perform multilayer DEC scheme
             DECinfo%MultiLayer=.true.
             call read_ml_input(word,input,readword,doRI,use_laplace)
             if(DECinfo%ccmodel_low == MODEL_RIMP2 .or. DECinfo%ccmodel_high == MODEL_RIMP2) then
                 DECinfo%RIMP2_laplace = use_laplace
             end if
          !> Otherwise quit
          else
             write(DECinfo%output,*) "*MULTILAYER keyword specified in LSDALTON.INP however corresponding &
                                      &keyword not found in MOLECULE.INP."
             write(DECinfo%output,*) "Add 'Multilayer' to end of line 4 in MOLECULE.INP and assign 'Level=high' &
                                      &or 'Level=low' to each atom type."
             call lsquit("Inconsistent specification of 'Multilayer' in LSDALTON.INP and MOLECULE.INP",-1)
          end if
       ! Read CC response keywords
       ! -------------------------
       case('*CCRESPONSE')
          call read_cc_response_input(word,input,readword,doRI)

       ! Read LoFEx keywords
       ! -------------------
       case('*LOFEX')
          call read_lofex_input(word,input,readword,doRI)
       case('*CORNFLEX')
          DECinfo%lofex%nto_ccs = .true.
          DECinfo%lofex%nto_CISDp = .true.
          call read_lofex_input(word,input,readword,doRI)

       ! CHOICE OF ORBITALS
       ! ==================
       case('.CANONICAL') 
          ! By default orbitals from the lcm_orbitals.u file are used for DEC or full calculation.
          ! Canonical orbitals can be invoked by this keyword
          DECinfo%use_canonical=.true.


       ! ****************************************************************************
       ! *               Keywords only available for developers                     *
       ! ****************************************************************************

       ! Keywords only used for testing in release branch, not intended to be used by end-users,
       ! so on purpose there is no documentation for those in the LSDALTON manual.


       !KEYWORDS FOR DEC DEBUGGING AND TESTING
       !**************************************
       case('.HACK'); DECinfo%hack=.true.
       case('.HACK2'); DECinfo%hack2=.true.
       case('.INCLUDEFULLMOLECULE');DECinfo%InclFullMolecule=.true.
       case('.SIMULATEFULL'); DECinfo%simulate_full=.true.
       case('.SIMULATE_NATOMS'); read(input,*) DECinfo%simulate_natoms
       case('.CRASHCALC'); DECinfo%CRASHCALC=.true.
       case('.CRASHESTI'); DECinfo%CRASHESTI=.true.
       case('.PUREHYDROGENDEBUG'); DECinfo%PureHydrogenDebug=.true.
       case('.STRESSTEST')     
          !Calculate biggest 2 atomic fragments and the biggest pair fragment
          DECinfo%StressTest = .true.
       case('.PRINTFRAGS')
          ! Print fragment energies for full molecular cc calculation
          DECinfo%print_frags = .true.
       ! Check that input orbitals are orthogonal (debug)
       case('.CHECKLCM'); DECinfo%check_lcm_orbitals=.true.
       case('.CHECKSUBSYSTEMLOC'); DECinfo%check_Occ_SubSystemLocality=.true.
       case('.FORCESUBSYSTEMLOC'); DECinfo%force_Occ_SubSystemLocality=.true.
       case('.RICC2_MINAOBATCH')
          DECinfo%ricc2_minAObatch=.true.
       case('.RICC2_MINMOBATCH')
          DECinfo%ricc2_minMObatch=.true.


    

       !KEYWORDS FOR DEC PARALLELISM
       !****************************
       case('.MANUAL_BATCHSIZES')  !debugging keyword to manually set alpha and gamma batch  sizes for some AO direct loops
          DECinfo%manual_batchsizes=.true.
          read(input,*) DECinfo%ccsdAbatch, DECinfo%ccsdGbatch
       case('.MANUAL_OCCBATCHSIZES') 
          DECinfo%manual_occbatchsizes=.true.
          read(input,*) DECinfo%batchOccI, DECinfo%batchOccJ
       case('.MPISPLIT')
           read(input,*) DECinfo%MPIsplit
           !initialize MPIsplit_high and MPIsplit_low in case this is ML-DEC calculation (ignored otherwise)
           DECinfo%MPIsplit_high = DECinfo%MPIsplit
           DECinfo%MPIsplit_low = DECinfo%MPIsplit
       case('.RIMPISPLIT'); read(input,*) DECinfo%RIMPIsplit
       case('.MPIGROUPSIZE') 
          read(input,*) DECinfo%MPIgroupsize
#ifndef VAR_MPI
          print *, 'WARNING: You have specified MPI groupsize - but this is a serial run!'
          print *, '--> Hence, this keyword has no effect.'
          print *
#endif
       case('.MPIGROUPSIZE_FRAGOPT')
          read(input,*) DECinfo%MPIgroupsize_fragopt
#ifndef VAR_MPI
          print *, 'WARNING: You have specified MPIgroupsize_fragopt - but this is a serial run!'
          print *, '--> Hence, this keyword has no effect.'
          print *
#endif
       case('.DISTRIBUTE_FULLINFO')
          DECinfo%force_distribution      = .true.
          DECinfo%distribute_fullmolecule = .true.
       case('.NOT_DISTRIBUTE_FULLINFO')
          DECinfo%force_distribution      = .true.
          DECinfo%distribute_fullmolecule = .false.
       case('.DISTRIBUTE_BLOCKSIZE')
          read(input,*) DECinfo%distribute_blocksize 


       !KEYWORDS RELATED TO FRAGMENT SPACES
       !***********************************
       case('.FRAGEXPMODEL') 
          ! CC model used in the expansion part of the fragment optimization
          read(input,*) myword
          call find_model_number_from_input(myword,DECinfo%fragopt_exp_model)
       case('.FRAGREDMODEL') 
          ! CC model used in the reduction part of the fragment optimization
          read(input,*) myword
          call find_model_number_from_input(myword,DECinfo%fragopt_red_model)
       case('.FRAG_EXP_SCHEME')
          ! Orbital list used in the expanion: (see define_frag_expansion for details)
          read(input,*) DECinfo%Frag_Exp_Scheme
          DECinfo%use_abs_overlap = (DECinfo%Frag_Exp_Scheme==3)
       case('.FRAG_REDOCC_SCHEME')
          ! Occupied orbital list used in the expanion: (see define_frag_reduction for details)
          read(input,*) DECinfo%Frag_RedOcc_Scheme
          !See options in dec_typedef: Reduction Schemes FragExpRedSchemeEnergyContrib,...

       case('.FRAG_REDVIR_SCHEME')
          ! Virtual orbital list used in the expanion: (see define_frag_reduction for details)
          read(input,*) DECinfo%Frag_RedVir_Scheme

       case('.FRAG_INIT_SIZE')
          ! Number of "average" atoms used to initialize a fragment (Excluded EOS)
          ! (one "average" atom corresponds to the average number of orbital per atom)
          read(input,*) DECinfo%Frag_Init_Size
          Frag_Init_SizeNotset = .FALSE.
       case('.FRAG_EXP_SIZE')
          ! Number of "average" atoms used to expand a fragment
          ! (one "average" atom corresponds to the average number of orbital per atom)
          read(input,*) DECinfo%Frag_Exp_Size

       case('.FRAG_RED_OCC')
          ! Start reducting occupied space first
          DECinfo%frag_red_occ  = .true.
       case('.FRAG_RED_VIRT')
          ! Start reducting virtual space first
          DECinfo%frag_red_virt = .true.
       case('.FRAG_RED1_THR')
          ! Threshold for convergence of first reduced space (occ or virt) 
          ! should be a number between 0 and 1 which is then multiplied to the FOT
          read(input,*) DECinfo%frag_red1_thr
       case('.FRAG_RED2_THR')
          ! Threshold for convergence of second reduced space (occ or virt)
          ! should be a number between 0 and 1 which is then multiplied to the FOT
          read(input,*) DECinfo%frag_red2_thr

       case('.FRAGMENTADAPTED')
          ! Fragment adapted orbital instead of reduction (??)
          DECinfo%fragadapt = .true.

       case('.CORRDENS')  
          !> Correlation density for fragment-adapted orbitals, see DECsettings type definition.
          read(input,*) DECinfo%CorrDensScheme

       case('.FRACOFORBSPACE_RED')
          ! set the fraction of the fully extended orbital space that is used as 
          ! tolerance in an incomplete binary search
          read(input,*) DECinfo%FracOfOrbSpace_red

       case('.FRAG_INIT_RADIUS_NO_OPT_ALL')
          ! include all orbitals for a fragment within a given radius and calculate 
          ! the fragment energies in Angstrom
          read(input,*) DECinfo%all_init_radius
          DECinfo%all_init_radius = DECinfo%all_init_radius/bohr_to_angstrom
          DECinfo%occ_init_radius = DECinfo%all_init_radius
          DECinfo%vir_init_radius = DECinfo%all_init_radius
       case('.FRAG_INIT_RADIUS_NO_OPT_OCC')
          read(input,*) DECinfo%occ_init_radius
          DECinfo%occ_init_radius = DECinfo%occ_init_radius/bohr_to_angstrom
          DECinfo%all_init_radius = 0.0E0_realk
       case('.FRAG_INIT_RADIUS_NO_OPT_VIR')
          read(input,*) DECinfo%vir_init_radius
          DECinfo%vir_init_radius = DECinfo%vir_init_radius/bohr_to_angstrom
          DECinfo%all_init_radius = 0.0E0_realk

       case('.ATOMICEXTENT')
          !Include all atomic orbitals on atoms in the fragment 
          DECinfo%AtomicExtent  = .true.
       case('.AUXREDUCTION') 
          ! Reduce the auxiliary orbital space during fragment reduction procedure
          DECinfo%AuxReduction = .TRUE.
       case('.AUXREDUCTIONTHRESH') 
          ! The Threshold used in the Reduction of the auxiliary orbitals
          ! This threshold is relative to FOT so in case of 
          ! DECinfo%AuxReductionThresh=0.1 the actual threshold used in 
          ! the code is DECinfo%FOT*0.1 = 1e-5 (for FOT=1e-4) 
          read(input,*) DECinfo%AuxReductionThresh
       case('.SOSRIMP2FRAGOPTFACTOR') 
          ! When using DEC-SOS-RIMP2 for fragment optimization
          ! The energy used in the fragment optimization 
          ! is SOSRIMP2FRAGOPTFACTOR*Energy_SOSRIMP2
          ! (default is 0.5) 
          read(input,*) DECinfo%SOSRIMP2FRAGOPTFACTOR
       case('.SOSFACTOR') 
          ! Change the Scaled opposite spin (SOS) scaling factor
          read(input,*) DECinfo%SOS_COS
       case('.NOOCCREDUCTION') 
          ! Do not reduce occupied space in fragment reduction
          DECinfo%NoOccReduction=.true.
       case('.NOVIRREDUCTION') 
          ! Do not reduce virtual space in fragment reduction
          DECinfo%NoVirReduction=.true.


       !KEYWORDS FOR CANONICAL FULL MOLECULAR MP2
       !**************************

       case('.MPMP2') 
          ! By default a memory conserving integral direct MP2 code is used
          ! when **CC .MP2 is combined with .CANONICAL
          ! This keyword activates a MP2 version that distribute the integrals
          ! across the nodes. The code does less integral recalculation but 
          ! requires more nodes/more memory
          DECinfo%MPMP2=.true.


       !KEYWORDS FOR RIMP2 (.RIMP2) 
       !**************************
       case('.INCLUDEFULLAUX')
          !Include all atomic orbitals on all atoms in the molecule 
          DECinfo%FullAuxAtomicExtent  = .true.
       case('.NAF')
          DECinfo%NAF                  = .true.
       case('.NAFTHRESHOLD')
          read(input,*) DECinfo%NAFthreshold
       case('.RIMP2SUBGROUPSIZE')
          read(input,*) DECinfo%RIMPSubGroupSize
       case('.RIMP2PDMTENSOR')
          DECinfo%RIMP2PDMTENSOR      = .true.
       case('.RIMP2FORCEPDMCALPHA')
          DECinfo%RIMP2ForcePDMCalpha = .true.
       case('.RIMP2_HACK')
          DECinfo%RIMP2_HACK = .false.
       case('.RIMP2_DONOTUSEGPU')
          DECinfo%RIMP2_DoNotUseGPU   = .true.
       case('.RIMP2_DATARATIO')
          read(input,*) DECinfo%RIMP2_GPUDataRatio  
       case('.RIMP2_CHOL')
          DECinfo%RIMP2_Lowdin        = .false.
       case('.RIMP2_LAPLACE')
          DECinfo%RIMP2_Laplace       = .true.
       case('.RIMP2_NOMINIMAX')
          !Default is to Use the Minimax quardature 
          !algorithm which was courteously provided 
          !by Seiichiro Ten-no. This algorithm was published in 
          !"Minimax approximation for the decomposition of energy denominators 
          !in Laplace transformed Møller–Plesset perturbation theories" 
          !> J.Chem.Phys., 129, 044112 (2008)
          !> Author of the Minimax quardature algorithm: Akio Takatsuka (2007)
          DECinfo%MinimaxLaplace      = .false.
       case('.RIMP2_NLAPLACE')
          read(input,*) DECinfo%RIMP2_nLaplace
       case('.RIMP2_NOOMP')
          DECinfo%RIMP2_deactivateopenmp = .true.
       case('.SOS')
          !Add printout of scaled opposite spin (SOS) energy
          DECinfo%ScaledOppositeSpin = .TRUE.
       case('.SCS') 
          !Add printout of spin component scaled (SCS) energy
          DECinfo%SpinComponentsScaled = .TRUE.
       case('.SOS_COS') 
          !scaling factor for opposite-spin component in SOS (Coulomb term)
          READ(input,*) DECinfo%SOS_COS
       case('.SCS_COS') 
          !scaling factor for opposite-spin component in SCS (Coulomb term)
          READ(input,*) DECinfo%SCS_COS
       case('.SCS_CSS') 
          !scaling factor for same-spin component in SCS (Exchange term)
          READ(input,*) DECinfo%SCS_CSS          

       !KEYWORDS FOR INTEGRAL INFO
       !**************************
       case('.INTEGRALTHRESHOLD')
          read(input,*) DECinfo%IntegralThreshold
          IF(DECinfo%IntegralThreshold.LT.shortintCRIT)THEN
             write(DECinfo%output,'(A)')'Error: you cannot chose integral threshold less then'
             write(DECinfo%output,'(ES15.6,A)') shortintCRIT, 'due to technical reasons'
             write(DECinfo%output,'(A)')'you could use .NO SCREEN (you may have to deactivate LinK with .NOLINK)'
             write(*,'(A)')'Error: you cannot chose integral threshold less then'
             write(*,'(ES15.6,A)') shortintCRIT, 'due to technical reasons'
             write(*,'(A)')'you could use .NO SCREEN (you may have to deactivate LinK with .NOLINK)'
             call lsquit('Error in choice of integral threshold',-1)
          ENDIF

       ! MEMORY HANDLING KEYWORDS
       ! **************************
       case('.BACKGROUND_BUFFER');    DECinfo%use_bg_buffer           = .true.


       ! CCSOLVER SPECIFIC KEYWORDS
       ! **************************
       case('.CCDRIVERDEBUG');        DECinfo%cc_driver_debug         = .true.   ! ccsolver in debug mode
       case('.CCSOLVER_LOCAL');       DECinfo%solver_par              = .false.  ! ?
       case('.CCSDPREVENTCANONICAL'); DECinfo%CCSDpreventcanonical    = .true.   ! prevent using a (pseudo) canconical basis when solving the cc equations
       case('.CCSDNO_RESTART');       DECinfo%CCSDno_restart          = .true.   ! Do not use restart info even if it is present 
       case('.DIIS');                 DECinfo%use_crop                = .false.  ! Use DIIS instead of CROP when solving the cc equations
       case('.CC_TILE_SIZE_GB') ! set a tile size for the PDM tensors in GB
          read(input,*) DECinfo%cc_solver_tile_mem 
       case('.NOTPREC') ! Do not use preconditioning in the CROP solver
          DECinfo%use_preconditioner=.false.
          DECinfo%ccsolver_overwrite_prec = .true.
       case('.NOTBPREC') ! Do not use preconditioning when setting up the B matrix in CROP
          DECinfo%use_preconditioner_in_b=.false.
          DECinfo%ccsolver_overwrite_prec = .true.
       case('.PRECWITHFULL') 
          DECinfo%precondition_with_full=.true.
          DECinfo%ccsolver_overwrite_prec = .true.
       case('.CCSOLVERSKIP') ! Skip the ccsolver and fill the final tensors with random numbers
          DECinfo%ccsolverskip = .true.
       case('.MAXITER') ! Set ne maximum number of iterations in the ccsolver
          read(input,*) DECinfo%MaxIter
       case('.TENSOR_SEGMENTING_SCHEME') ! select a specific way of segmenting the tensors used in the ccsolver
          read(input,*) DECinfo%tensor_segmenting_scheme


       ! CCSD RESIDUAL SPECIFIC KEYWORDS
       ! *******************************
       case('.CCSDDYNAMIC_LOAD');         DECinfo%dyn_load             = .true.   ! use dynamic load in ccsd, this is mpi one-sided and not recommended on all systems
       case('.CCSDNODYNAMIC_LOAD');       DECinfo%dyn_load             = .false.  ! prevent dynamic load
       case('.CCMULTIPLIERS');            DECinfo%CCmultipliers        = .true.   ! solve the ccsd jacobian left equations in order to get the cc multipliers 
       case('.DEBUG_MULTIPLIERS_DIRECT'); DECinfo%simple_multipler_residual = .false. ! ?
       case('.DEBUG_MULTIPLIERS_SIMPLE'); DECinfo%simple_multipler_residual = .true. ! ?
       case('.MO_CCSD');                  DECinfo%MO_CCSD              = .true.  ! Use the MO-direct ccsd residual schemes
       case('.CCSDEXPL');                 DECinfo%ccsd_expl            = .true.  ! ?
       case('.CCSDFORCE_SCHEME');         DECinfo%force_scheme         = .true.  ! Force a specific scheme in ccsd [1-5]
                                          read(input,*) DECinfo%en_mem

       case('.CCINT_SCHEME');             DECinfo%ccintforce         = .true. ! use a specific scheme for the cc integral calculation 
                                          read(input,*) DECinfo%ccintscheme
       case('.CCSD_DEBUG_COMMUNICATION'); DECinfo%CCSD_NO_DEBUG_COMM   = .false. ! ? probably not used anymore

          ! Stripped-down keywords
          ! **********************
       case('.NOAOFOCK'); DECinfo%noaofock   = .true.


       ! PNO-CCSD SPECIFIC KEYWORDS
       ! **************************
       case('.USE_PNOS');                 DECinfo%use_pnos             = .true.   ! Use PNO-CCSD scheme
          !Looks like the PNO code does work on ifort and gfortran but not with PGI.
          !we decided to deactivate the test and add this quit statement to avoid problems
          !However, in principle it may be a PGI compiler bug and the code may actually be working
          call lsquit('PNOs deactivated did not work properly',-1)
       case('.PNO_DEBUG');                DECinfo%PNOtriangular        = .false.  ! Do not use index restrictions i<=j for PNOs
       case('.PNOTHR');        read(input,*) DECinfo%simplePNOthr ! Set the eigenvalue cutoff used when constructing the PNOs
       case('.NOPNOTRAFO');               DECinfo%noPNOtrafo           = .true.; DECinfo%noPNOtrunc=.true. ! Use unit matrix for transforming to the PNO space
       case('.NOPNOTRUNCATION');          DECinfo%noPNOtrunc           = .true.  ! Do not trunctate the PNO spaces
       case('.EOSPNOTHR');     read(input,*) DECinfo%EOSPNOthr ! Special cutoff for the EOS pnos (in the FA space) as compared to the normal PNOs
       case('.NOFATRAFO');                DECinfo%noFAtrafo            = .true.; DECinfo%noFAtrunc=.true. ! Use unit matrix for transforming to the FA space
       case('.NOFATRUNCATION');           DECinfo%noFAtrunc            = .true.  ! Do not truncate the FA space
       case('.PNOOVERLAPTHR'); read(input,*) DECinfo%PNOoverlapthr ! Truncation for PNO overlap spaces
       case('.NOPNOOVERLAPTRUNCATION');   DECinfo%noPNOoverlaptrunc    = .true.  ! Do not trunctate PNO overlap spaces
       case('.PNO_S_ON_THE_FLY');         DECinfo%pno_S_on_the_fly     = .true.  ! calculate the PNO overlap matrices on the fly rather than precompute them

       ! KEYWORDS RELATED TO F12
       ! ***********************
       case('.F12')
          !Default keyword to add an F12 Correction 
          !In case of (RI)MP2 a non Iterative Method (often labeled 3C) 
          !with a RI approximation (see. JCP 144, 204112 for details) is used
          !In case of CCSD use the non Iterative CCSD(2)_{\bar{F12}} Method
          !with a RI approximation is used 
          DECinfo%F12=.TRUE.       !Perform F12 Correction
          doF12 = .TRUE.           !Test that CABS basis have been added  
       case('.CCSD[F12]')
          !Keyword alternative to .F12
          !Can only be used in connection with CCSD
          !Selects the Iterative CCSD(2)_{\bar{F12}} Method
          !with a RI approximation
          DECinfo%iterF12A=.TRUE.  !Iterative CCSD[F12] Method
          DECinfo%F12=.true.       !Perform F12 Correction
          doF12 = .TRUE.           !Test that CABS basis have been added  
          DECinfo%F12Ccoupling=.false.
       case('.NONRIF12')
          !Alternative Keyword to .F12 
          !Same as .F12 but deactivates the RI approximation
          DECinfo%F12=.true.       !Perform F12 Correction
          DECinfo%RIF12=.FALSE.    !Deactivates the RI approximation for F12 
          doF12 = .TRUE.           !Test that CABS basis have been added  
       case('.F12FRAGOPT')               
          !Should be used in connection with (.F12,.CCSD[F12],.NONRIF12)
          DECinfo%F12fragopt=.true.!Perform full F12 fragment optimization
       case('.INCLUDEFULLCABS')
          !Include all cabsatomic orbitals on all atoms in the molecule 
          !This is a Debug keyword 
          DECinfo%FullCabsAtomicExtent  = .true.
       case('.F12DEBUG')     
          !Adds additional printout of F12 energy contributions 
          DECinfo%F12DEBUG=.true.
       case('.SKIPF12SINGLES')
          !Skip the F12 singles contribution
          DECinfo%F12SINGLES=.false.
       case('.NOF12CCOUPLING')     
          !Deactivates term C3 in Eq. A5 of JCP 144, 204112
          !This decouples the amplitude equations for the normal amplitudes
          !and the F12 amplitudes (the delta t's in JCP 144, 204112)
          DECinfo%F12Ccoupling=.false.
       case('.F12SINGLESMAXITER')
          read(input,*) DECinfo%F12singlesMaxIter
       case('.F12SINGLESTHR')
          read(input,*) DECinfo%F12singlesThr
       case('.F12SINGLESMAXDIIS')
          read(input,*) DECinfo%F12singlesMaxDIIS
       case('.F12LSALL')     
          !Use Natural linear scaling algorithm to treat 
          !terms X1,V1, and B1 see Eq. 35, A12, and A24 in JCP 144, 204112
          !(do not treat with DEC nor RI)
          DECinfo%NaturalLinearScalingF12Terms   = .true.
          DECinfo%NaturalLinearScalingF12TermsB1 = .true.
          DECinfo%NaturalLinearScalingF12TermsX1 = .true.
          DECinfo%NaturalLinearScalingF12TermsV1 = .true.
       case('.F12LSB1')     
          !Use Natural linear scaling algorithm to treat 
          !term B1 see Eq. A24 in JCP 144, 204112
          !(do not treat with DEC nor RI)
          DECinfo%NaturalLinearScalingF12Terms   = .true.
          DECinfo%NaturalLinearScalingF12TermsB1 = .true.
       case('.F12LSX1')     
          !Use Natural linear scaling algorithm to treat 
          !term X1 see Eq. A12 in JCP 144, 204112
          !(do not treat with DEC nor RI)
          DECinfo%NaturalLinearScalingF12Terms   = .true.
          DECinfo%NaturalLinearScalingF12TermsX1 = .true.
       case('.F12LSV1')     
          !Use Natural linear scaling algorithm to treat 
          !term V1 see Eq. 35 in JCP 144, 204112
          !(do not treat with DEC nor RI)
          DECinfo%NaturalLinearScalingF12Terms   = .true.
          DECinfo%NaturalLinearScalingF12TermsV1 = .true.
          

       ! KEYWORDS RELATED TO PAIR FRAGMENTS AND JOB LIST
       ! ***********************************************
       case('.PAIRTHR') 
          ! Threshold in a.u.
          read(input,*) DECinfo%pair_distance_threshold
       case('.PAIRTHRANGSTROM') 
          ! Input in Angstrom
          read(input,*) DECinfo%pair_distance_threshold
          DECinfo%pair_distance_threshold=DECinfo%pair_distance_threshold/bohr_to_angstrom
       case('.CHECKPAIRS') 
          DECinfo%checkpairs=.true.
       case('.PAIRMINDIST'); read(input,*) DECinfo%PairMinDist
       case('.PAIRFOTHR'); read(input,*) DECinfo%pairFOthr
       case('.NOTPAIRESTIMATE'); DECinfo%PairEstimate=.false.
       case('.PRINTDEGREEOFOVERLAP'); DECinfo%PrintDegreeOfOverlap=.true.
       case('.NONOVERLAPPINGPAIRS');
          !special treatment of non overlapping pairs
          !In case of RIMP2 this would mean using OS-RIMP2 for these 
          !pairs
          DECinfo%NONOVERLAPPINGPAIRS = .true.
          DECinfo%RIMP2_Laplace =.true.
       case('.NONOVERLAPPINGPAIRSTHR');
          !Degree of overlap at which pairs are treated using OS-MP2
          !Requires .NONOVERLAPPINGPAIRS keyword
          read(input,*) DECinfo%NONOVERLAPPINGPAIRSTHR
       case('.NONOVERLAPPINGPAIRSNAFTHR');
          !Degree of overlap at which pairs are treated using NAF
          !Requires .NONOVERLAPPINGPAIRS keyword
          read(input,*) DECinfo%NONOVERLAPPINGPAIRSNAFTHR
       case('.PAIRESTIOSMP2DIST');
          !Input in Angstrom. Distance at which pair estimates are treated with OS-MP2
          !Requires .NONOVERLAPPINGPAIRS keyword
          read(input,*) DECinfo%PAIRESTIOSMP2DIST
          DECinfo%PAIRESTIOSMP2DIST = DECinfo%PAIRESTIOSMP2DIST/bohr_to_angstrom
       case('.IGNOREPAIRESTIMATE'); DECinfo%PairEstimateIgnore=.true.
       case('.ONLYPAIRESTIMATE') 
          DECinfo%OnlyPairEstimate=.true.
          DECinfo%No_Pairs = .true.

       case('.ESTIMATEINITRADIUS')
          read(input,*) DECinfo%EstimateINITradius
          DECinfo%EstimateINITradius = DECinfo%EstimateINITradius/bohr_to_angstrom
       case('.ESTIMATEINITATOM')
          read(input,*) DECinfo%EstimateInitAtom
       case('.PAIRESTIMATEMODEL')
          read(input,*) myword
          call find_model_number_from_input(myword, DECinfo%PairEstimateModel)
       case('.PAIRMINDISTANGSTROM')
          read(input,*) DECinfo%PairMinDist
          DECinfo%PairMinDist = DECinfo%PairMinDist/bohr_to_angstrom
       case('.NFRAGSRED')
          ! Number of reduced space to consider in multi-FOT treatment of pairs
          read(input,*) DECinfo%nFRAGSred
       case('.FOTSCALING')
          ! Factor to scale FOT by for reduced pair fragments
          read(input,*) DECinfo%FOTscaling
       case('.NO_PAIRS'); DECinfo%No_Pairs = .true.
       case('.ONLY_N_JOBS')
          read(input,*)DECinfo%only_n_frag_jobs
          call mem_alloc(DECinfo%frag_job_nr,DECinfo%only_n_frag_jobs)
          read(input,*)DECinfo%frag_job_nr(1:DECinfo%only_n_frag_jobs)
       case('.ONLY_PAIR_FRAG_JOBS'); DECinfo%only_pair_frag_jobs = .true.
       case('.SELECTNPAIRFRAGMENTS')             
          !Select for instance 100 pair fragments among the requested
          !pair fragments
          !It will chose homogenous (every Xth pair) in the size sorted pair estimate list
          !When it later build the actual pairs it will calculate the same pairs (as the estimates)
          !based on file selectedpairs.info
          read(input,*) DECinfo%SELECTNPAIRFRAGMENTS
          !Ignore Pair Estimate to ensure that all selected pairs are calculated 
          DECinfo%PairEstimateIgnore=.true.
       ! FIRST ORDER PROPERTIES KEYWORD
       ! ******************************
       case('.UNRELAXDENSITY') 
          ! Calculate unrelaxed density
          DECinfo%unrelaxed =.true.
          DECinfo%density =.true.
          DECinfo%first_order=.true.

       case('.SKIPFULL') 
          !> Collect fragment contributions to calculate full molecular MP2 density
          DECinfo%SkipFull=.true.

       case('.ERRORFACTOR') 
          ! scaling factor for estimated error in DEC geometry optimization
          read(input,*) DECinfo%EerrFactor

       ! kappabar multiplier equation
       case('.KAPPAMAXITER'); read(input,*) DECinfo%kappaMaxIter 
       case('.KAPPAMAXDIIS'); read(input,*) DECinfo%kappaMaxDIIS
       case('.KAPPA_DEBUG'); DECinfo%kappa_driver_debug=.true.
       case('.NOTKAPPAPREC'); DECinfo%kappa_use_preconditioner=.false.
       case('.NOTKAPPABPREC'); DECinfo%kappa_use_preconditioner_in_b=.false.


       ! DEC ORBITAL TREATMENT
       ! *********************
       case('.ONLY_GENERATE_DECORBS'); DECinfo%only_generate_DECorbs=.true.
       case('.MULLIKEN'); DECinfo%mulliken=.true.
       case('.DISTANCE'); DECinfo%distance=.true.
       case('.SIMPLEORBITALTHRESH')
          read(input,*) DECinfo%simple_orbital_threshold
       case('.PURIFICATION'); DECinfo%PurifyMOs=.true.


       ! SINGLE POLARIZATION
       ! *******************
       case('.SINGLESPOLARI'); DECinfo%SinglesPolari=.true.
       case('.SINGLESTHR'); read(input,*) DECinfo%SinglesThr


       ! KEYWORDS RELATED TO I/O
       ! ***********************
       case('.CONVERT64TO32')
          DECinfo%convert64to32=.true.
       case('.CONVERT32TO64')
          DECinfo%convert32to64=.true.
       case('.ARRAY4ONFILE') 
          DECinfo%array4OnFile=.true.
          DECinfo%array4OnFile_specified=.true.
       case('.SKIPREADIN')
          ! Skip the read-in of molecular info files dens.restart, fock.restart, lcm_orbitals.u
          DECinfo%SkipReadIn=.true.
       case('.TIMEBACKUP'); read(input,*) DECinfo%TimeBackup

       ! KEYWORDS RELATED TO TENSOR HYPER CONTRACTION (THC)
       ! ***********************
       case('.THC_GRID'); 
          read(input,*) myword
          call capitalize_string(myword)
          DECinfo%THCradint = 1.0E-6_realk
          DECinfo%THCZdependenMaxAng=.FALSE.
          IF (INDEX(myword,'VCOARSE') .NE. 0) THEN 
             DECinfo%THC_MIN_RAD_PT = 0
             DECinfo%THCangint = 2
             DECinfo%THCNOPRUN = .FALSE.
          ELSEIF (INDEX(myword,'COARSE') .NE. 0) THEN 
             DECinfo%THC_MIN_RAD_PT = 3
             DECinfo%THCangint = 2
             DECinfo%THCNOPRUN = .FALSE.
          ELSEIF (INDEX(myword,'MEDIUM') .NE. 0) THEN 
             DECinfo%THC_MIN_RAD_PT = 8
             DECinfo%THCangint = 5
          ELSEIF (INDEX(myword,'VFINE') .NE. 0) THEN 
             DECinfo%THC_MIN_RAD_PT = 16
             DECinfo%THCangint = 9             
          ELSEIF (INDEX(myword,'FINE') .NE. 0) THEN 
             DECinfo%THC_MIN_RAD_PT = 12
             DECinfo%THCangint = 5
          ENDIF
       case('.THC_PRUNE'); DECinfo%THCNOPRUN = .FALSE.
       case('.THC_DUMP'); DECinfo%THCDUMP = .TRUE.
       case('.THC_RADINT'); read(input,*) DECinfo%THCradint 
       case('.THC_MIN_RAD_PT'); read(input,*) DECinfo%THC_MIN_RAD_PT
       case('.THC_ANGINT'); read(input,*) DECinfo%THCangint
       case('.THC_HRDNES'); read(input,*) DECinfo%THCHRDNES
       case('.THC_TURBO'); read(input,*) DECinfo%THCTURBO
       case('.THC_RADIALGRID'); read(input,*) DECinfo%THCRADIALGRID
       case('.THC_NOZDEPENDENTMAXANG'); DECinfo%THCZdependenMaxAng=.FALSE.
       case('.THC_PARTITIONING'); read(input,*) DECinfo%THCPARTITIONING

          ! Keywords related to handling possible linear dependencies
          ! *********************************************************
       case('.REMOVE_LINDEP'); DECinfo%lindep=.true.
       case('.LINDEPTHR'); read(input,*) DECinfo%lindepthr
          

       CASE DEFAULT
          WRITE (output,'(/,3A,/)') ' Keyword "',WORD,&
               & '" not recognized in config_dec_input'
          CALL lsQUIT('Illegal keyword in config_dec_input',output)

       END SELECT DEC_INPUT_INFO

    ENDDO

    ! use RI approx also for fock build in the CC part
    DECinfo%doRI = doRI

#ifdef VAR_MPI
    ! Number of workers = Number of nodes minus master itself
    nworkers = infpar%nodtot -1
    if(nworkers<1 .and. (.not.fullcalc) .and. (.not. DECinfo%do_lofex) ) then
       call lsquit('DEC calculations using MPI require at least two MPI processes!',-1)
    end if
#endif

  END SUBROUTINE config_dec_input

  !> \brief Read *MULTILAYER part of LSDALTON.INP file and set DECinfo_low
  !>        and DECinfo_high accordinly. (Only model-dependent information should
  !>        change here
  !> \author: Ashleigh Barnes
  !> \date: Sep. 2017
  subroutine read_ml_input(word,input,readword,doRI,use_laplace)
 
     implicit none
     !> Word read from input
     character(len=80),intent(inout) :: word
     !> Logical unit number for LSDALTON.INP
     integer, intent(in) :: input
     !> Logical for keeping track of when to read
     logical, intent(inout) :: readword,doRI,use_laplace
     !
     character(len=80) :: myword, myword2
     logical :: use_singles, solver_par

     doRI = .false.
     use_laplace=.false.
     do ! loop over input keywords

        if(readword) then
           read(input, '(a80)') word
           call capitalize_string(word)
           readword=.true.
        endif

        if ((word(1:1) .eq. '!') .or. (word(1:1) .eq. '#')) cycle

        if(word(1:1) == '*') then
           backspace(input)
           exit
        end if

        select case(word)
        case('.HIGH')
            read(input,*) myword
            call set_ml_model(myword,DECinfo%ccmodel_high,use_singles,solver_par,doRI)
            DECinfo%use_singles_high=use_singles
            DECinfo%solver_par_high=solver_par
        case('.LOW')
            read(input,*) myword
            call set_ml_model(myword,DECinfo%ccmodel_low,use_singles,solver_par,doRI) 
            DECinfo%use_singles_low=use_singles
            DECinfo%solver_par_low=solver_par
        case('.RIMP2_LAPLACE')    
            use_laplace = .true.
        case('.TEST')
            DECinfo%mlds_test = .true.
        case('.NOLOWERING') 
            DECinfo%no_lowering=.true.
        case('.NO_OPT_SKIP')
            DECinfo%HF_mldec_no_skip = .true.
        case('.MPISPLIT_HIGH')
            read(input,*) DECinfo%MPIsplit_high
        case('.MPISPLIT_LOW')
            read(input,*) DECinfo%MPIsplit_low
        case default
           write(DECinfo%output,*) "Undefined keyword in *MULTILAYER input: ",word
           write(DECinfo%output,*) ".HIGH (model), .LOW (model), RIMP2_LAPLACE, TEST, and NOLOWERING"
           write(DECinfo%output,*) "All other keywords must be set in **DEC section before *MULTILAYER subsection"
           write(DECinfo%output,*) "and will apply to all layers."
           call lsquit("Undefined keyword in *MULTILAYER input",DECinfo%output)
        end select
       
     end do
     
  end subroutine read_ml_input

  !> \brief Select model for given layer of multilayer DEC scheme and set type appropriately
  !> \author: Ashleigh Barnes
  !> \date: Sep. 2017
  subroutine set_ml_model(word,DECitem_model,use_singles,solver_par,doRI)

      implicit none
      integer,intent(inout)  :: DECitem_model
      character(len=80),intent(in)     :: word
      logical, intent(inout) :: use_singles,solver_par,doRI

      use_singles =.false.
      solver_par = .false.
      doRI=.false.
      select case(word)
       !For now only allowing HF(NONE), MP2, CCSD, and CCSD(T)
       case('.NONE', '.HF') 
          DECitem_model = MODEL_NONE
       case('.MP2')
          call find_model_number_from_input(word, DECitem_model)
       case('.RIMP2')
         call find_model_number_from_input(word, DECitem_model)
          use_singles = .false.
          doRI = .TRUE. !we need an Aux basis 
!       case('.SOSRIMP2')
!          call find_model_number_from_input(word, DECitem_model)
!          use_singles = .false.   !Not used
!          doRI = .TRUE. !we need an Aux basis 
!          DECinfo%RIMP2_Laplace = .true. !We need laplace transform
!       case('.LSTHCRIMP2')
!          call find_model_number_from_input(word, DECitem_model)
!          use_singles = .false.
!          doRI = .TRUE. !we need an Aux basis 
!       case('.CC2')
!          call find_model_number_from_input(word, DECitem_model)
!          use_singles=.true.
!       case('.CCS','.CIS')
!          call find_model_number_from_input(word, DECitem_model)
!          use_singles=.true.
!       case('.RICCS','.RICIS')
!          call find_model_number_from_input(word, DECitem_model)
!          use_singles=.true.
!          doRI = .TRUE. !we need an Aux basis 
!       case('.CIS(D)','.CPSD2')
!          call find_model_number_from_input(word, DECitem_model)
!          use_singles=.true.
!          doRI = .true.
!       case('.CPSD3')
!          call find_model_number_from_input(word, DECitem_model)
!          use_singles=.true.
!          doRI = .true.
!       case('.RICC2')
!          call find_model_number_from_input(word, DECitem_model)
!          use_singles=.true.
!          doRI = .TRUE. !we need an Aux basis 
!       case('.CCD')
!          call find_model_number_from_input(word, DECitem_model)
!          DECinfo%CCDhack=.true.
!          use_singles=.true.
!          solver_par=.true.
       case('.CCSD')
          call find_model_number_from_input(word, DECitem_model)
          use_singles=.true.; solver_par=.true.
       case('.CCSD(T)')
          call find_model_number_from_input(word, DECitem_model)
          use_singles=.true.; solver_par=.true.
!       case('.RPA')
!          call find_model_number_from_input(word, DECitem_model)
!          DECitem%use_singles=.false.
!          DECitem%solver_par=.true.
!           write(DECitem%output,*) ".RPA model selected within Multilayer DEC Scheme (MDS), &
!                                   & however RPA model is not yet implemented with MDS. Quitting."
!           call lsquit("RPA model selected -- not yet been implemented in Multilayer DEC Scheme",DECitem%output)
!       case('.SOSEX')
!          call find_model_number_from_input(word, DECitem_model)
!          use_singles=.false.
!          solver_par=.true.
!       case('.MP3')
!           write(DECitem%output,*) ".MP3 model selected within Multilayer DEC Scheme (MDS), &
!                                   & however MP3 model is not yet implemented with MDS. Quitting."
!           call lsquit("MP3 model selected -- not yet been implemented in Multilayer DEC Scheme",DECitem%output)
!       case('.RIMP3')
!            write(DECitem%output,*) ".RIMP3 model selected within Multilayer DEC Scheme (MDS), &
!                                   & however RIMP3 model is not yet implemented with MDS. Quitting."
!           call lsquit("RIMP3 model selected -- not yet been implemented in Multilayer DEC Scheme",DECitem%output) 
        case default
           write(DECinfo%output,*) "Model ",word," not yet implemented in Multilayer DEC Scheme. &
                                    & Only MP2, RIMP2, CCSD, and CCSD(T) are currently implemented."
           call lsquit("Model selected that has not yet been implemented in Multilayer DEC Scheme",DECinfo%output)
      end select

       ! Only necessary if we start adding other RI methods, currently you cannot select these.
!      if(doRI) then
!        if(DECitem_model /= MODEL_RIMP2)then 
!           write(DECinfo%output,*) "RI model other than RIMP2 selected within Multilayer DEC Scheme (ML-DEC), &
!                       & however only RIMP2 is implemented with ML-DEC at this time. Quitting."
!        call lsquit("RI model selected which has not yet been implemented in Multilayer DEC Scheme",DECinfo%output)
!        end if
!      end if

  end subroutine set_ml_model

  !> \brief Sets up DECinfo%cctable for Multilayer DEC Scheme calculations based on 
  !>         atom levels read in from MOLECULE.INP file. Also saves cc model for each
  !>         atom to the molecule data structure for debugging output.
  !> \author: Ashleigh Barnes
  !> \date: Sep. 2017
  subroutine config_dec_multilayer(molecule)
 
      implicit none
      type(MOLECULEINFO),intent(inout) :: molecule
      !
      integer        :: natoms, i, j
 
      natoms = molecule%nAtoms
      DECinfo%natoms = natoms
      call mem_alloc(DECinfo%cctable,DECinfo%natoms,DECinfo%natoms)

      !If low level model is HF, set up opt_skip array to keep track of atoms whose optimization we can skip
      if (DECinfo%ccmodel_low == MODEL_NONE .and. (.not. DECinfo%HF_mldec_no_skip)) then
          call mem_alloc(DECinfo%opt_skip,DECinfo%natoms)
          !Initialize DECinfo%opt_skip
          do i=1,natoms
             if(molecule%ATOM(i)%level .eq. 'l') then
                DECinfo%opt_skip(i)=.true. !skip optimization (initially)
             else
                DECinfo%opt_skip(i)=.false. !don't skip
             end if
          end do
      end if

      !Determine which pairs to evaluate at each level of theory. Goes by higher level requested for the two atoms
      do i = 1, natoms
         molecule%ATOM(i)%ccModel = DECinfo%ccmodel_low
         if (molecule%ATOM(i)%level .eq. 'h') then
             molecule%ATOM(i)%ccModel = DECinfo%ccmodel_high
         end if
       
         do j = i, natoms
            molecule%ATOM(j)%ccModel = DECinfo%ccmodel_low
            if (molecule%ATOM(j)%level .eq. 'h') molecule%ATOM(j)%ccModel = DECinfo%ccmodel_high
            !if atoms in pair have different levels of theory, evaluate pair energy with higher level of theory
            if (molecule%ATOM(i)%ccModel /= molecule%ATOM(j)%ccModel) then
               DECinfo%cctable(i,j) = DECinfo%ccmodel_high
               DECinfo%cctable(j,i) = DECinfo%ccmodel_high
            else
               DECinfo%cctable(i,j) = molecule%ATOM(i)%ccModel
               DECinfo%cctable(j,i) = molecule%ATOM(i)%ccmodel
            end if
         end do
      end do

   end subroutine config_dec_multilayer


  !> \brief: Read *CCRESPONSE part of LSDALTON.INP file and set type accordingly
  !> \author: Pablo Baudin
  !> \date: Jan. 2016
  subroutine read_cc_response_input(word,input,readword,doRI)

     implicit none
     !> Word read from input
     character(len=80),intent(inout) :: word
     !> Logical unit number for LSDALTON.INP
     integer, intent(in) :: input
     !> Logical for keeping track of when to read
     logical, intent(inout) :: readword
     !> Logical for requirments of RI basis sets
     logical, intent(inout) :: doRI

     do ! loop over input keywords

        if(readword) then
           read(input, '(a80)') word
           call capitalize_string(word)
           readword=.true.
        endif

        if ((word(1:1) .eq. '!') .or. (word(1:1) .eq. '#')) cycle

        if(word(1:1) == '*') then
           backspace(input)
           exit
        end if

        select case(word)
        case('.NEXCIT')
           DECinfo%CCexci = .true.
           read(input,*) DECinfo%ccresp%nexcit

        case('.NEXCITCCS')
           DECinfo%CCexci = .true.
           read(input,*) DECinfo%ccresp%nexcitCCS

        case('.SPECTRUM')
           DECinfo%ccresp%spectrum = .true.
           DECinfo%CCmultipliers = .true.

        case('.OPERATOR')
           read(input,*) DECinfo%ccresp%oper

        case('.USE_LEFT_TRANSFO')
           DECinfo%ccresp%LHTR = .true.

        case('.THRES')
           read(input,*) DECinfo%ccresp%thres 

        case('.MAXSUBSPACE')
           read(input,*) DECinfo%ccresp%MaxSubspace

        case('.INITSUBSPACE')
           read(input,*) DECinfo%ccresp%InitialSubspace

        case('.MAXITER')
           read(input,*) DECinfo%ccresp%MaxIter

        case('.NOT_PRECOND')
           DECinfo%ccresp%Precond = .false.

        case('.SINGLESEW1')
           DECinfo%ccresp%SinglesEW1 = .true.

        case('.LW1')
           DECinfo%ccresp%LW1 = .true.

        case('.P_EOM_MBPT2')
           DECinfo%ccresp%P_EOM_MBPT2 = .true.

        case('.MACRO_THR')
           read(input,*) DECinfo%ccresp%macroThr

        case('.MACRO_MAXIT')
           read(input,*) DECinfo%ccresp%macro_maxit

        case('.USE_DIIS')
           DECinfo%ccresp%use_diis = .true.
           DECinfo%use_crop = .false.

        case('.USE_CROP')
           DECinfo%ccresp%use_diis = .true.
           DECinfo%use_crop = .true.

        case('.CCS_HACK')
           DECinfo%ccresp%ccs_hack = .true.

        case('.NO_CCS_START_GUESS')
           DECinfo%ccresp%ccs_start_guess = .false.

        case('.NO_PLOT_NTOS') 
           DECinfo%ccresp%plot_ntos = .false.

        case default
           write(DECinfo%output,*) "Undefined keyword in *CCRESPONSE input: ",word
           call lsquit("Undefined keyword in *CCRESPONSE input",DECinfo%output)
        end select

     end do

  end subroutine read_cc_response_input


  !> \brief: Read *LOFEX or *CORNFLEX part of LSDALTON.INP file and set type accordingly
  !> \author: Pablo Baudin
  !> \date: Feb. 2016
  subroutine read_lofex_input(word,input,readword,doRI)

     implicit none
     !> Word read from input
     character(len=80),intent(inout) :: word
     !> Logical unit number for LSDALTON.INP
     integer, intent(in) :: input
     !> Logical for keeping track of when to read
     logical, intent(inout) :: readword
     !> Logical for requirments of RI basis sets
     logical, intent(inout) :: doRI
     character(len=80) :: myword

     ! If we are here it's because a LoFEx 
     ! calcualtion will be run
     DECinfo%do_lofex = .true.
     !DECinfo%decco = .true. ! decco is needed by lofex

     do ! loop over input keywords

        if(readword) then
           read(input, '(a80)') word
           call capitalize_string(word)
           readword=.true.
        endif

        if ((word(1:1) .eq. '!') .or. (word(1:1) .eq. '#')) cycle

        if(word(1:1) == '*') then
           backspace(input)
           exit
        end if

        select case(word)
        case('.THRES')
           read(input,*) DECinfo%lofex%thres
        case('.MAXIT')
           read(input,*) DECinfo%lofex%maxit
        case('.NAVAT')
           read(input,*) DECinfo%lofex%navat
        case('.LIST')
           read(input,*) myword
           call find_lofex_list_from_input(myword,DECinfo%lofex%list)
        case('.LIST_THRES')
           read(input,*) DECinfo%lofex%list_thres 
        case('.LIST_STEP')
           read(input,*) DECinfo%lofex%list_step
        case('.NTO_CCS') 
           DECinfo%lofex%nto_ccs = .true.
        case('.NTO_CC2') 
           DECinfo%lofex%nto_ccs = .true.
           DECinfo%lofex%nto_cc2 = .true.
        case('.NTO_CIS(D)') 
           ! Note: We use the same strategy and files as for CIS(D').
           DECinfo%lofex%nto_ccs = .true.
           DECinfo%lofex%nto_CISDp = .true.
           DECinfo%lofex%nto_CISD = .true.
        case('.NMACROIT')
           read(input,*) DECinfo%lofex%nmacroit
        case('.NOT_TRACK_ROOTS')
           DECinfo%lofex%track_roots = .false.
        case('.FORCE_SPECTRUM')
           DECinfo%lofex%force_spectrum = .true.
       case('.XOS_OPT_MODEL') 
          read(input,*) myword
          call find_model_number_from_input(myword,DECinfo%lofex%xos_opt_model)
       case('.PROJECTION_THRES') 
          read(input,*) DECinfo%lofex%proj_thres
       case('.ADD_CCS_CONTRIB') 
           DECinfo%lofex%add_ccs_contrib = .true.
           DECinfo%lofex%nto_ccs = .true.
       case('.OVERLAP_THR')
           read(input,*) DECinfo%lofex%overlap_thr
       case('.NTO_THR')
           read(input,*) DECinfo%lofex%nto_thr
       case('.CCS_NTO_THR')
           read(input,*) DECinfo%lofex%ccs_nto_thr
       case('.FD_THR')
           read(input,*) DECinfo%lofex%Fd_thr
       case('.DEBUG')
          DECinfo%lofex%debug = .true.
       case('.NEXCI_SPEC')
          ! Specific excitation energies to calculate (based on CIS indices). Input format:
          ! < number of excitation energies >
          ! < list of excitation energies>
          ! Example (calculate excitation energies number 1,2, and 5): 
          ! .NEXCI_SPEC
          ! 3
          ! 1 2 5
          read(input,*) DECinfo%lofex%nexci_spec
          if(DECinfo%lofex%nexci_spec > CORNFLEX_NEXCI_SPEC) then
             write(DECinfo%output,*) 'The number of requested specific excitation energies is too high.'
             write(DECinfo%output,*) 'Please increase CORNFLEX_NEXCI_SPEC and recompile'
             write(DECinfo%output,*) 'Current value CORNFLEX_NEXCI_SPEC = ',CORNFLEX_NEXCI_SPEC
             call lsquit('The number of requested specific excitation energies is too high.',-1)
          end if
          read(input,*) DECinfo%lofex%exci_spec_list(1:DECinfo%lofex%nexci_spec)
       case('.CCSD_DIAGNOSTICS')
          DECinfo%lofex%ccsd_diagnostics=.true.

        case default
           write(DECinfo%output,*) "Undefined keyword in *LOFEX input: ",word
           call lsquit("Undefined keyword in *LOFEX input",DECinfo%output)
        end select

     end do

     ! depending on XOS optimization model, RI basis sets might be required
     ! MODIFY FOR NEW MODEL
     select case(DECinfo%lofex%xos_opt_model)
     case(MODEL_RICC2) ! default
        doRI = .true.
     case(MODEL_CCSD)
        ! no need for RI 
     case default
        write(DECinfo%output,*) 'Invalid XOS optimization model in LoFEx'
        write(DECinfo%output,*) '   Default model is RICC2'
        write(DECinfo%output,*) '   Other valid model is CCSD'
        print *, 'Invalid XOS optimization model in LoFEx'
        print *, '   Default model is RICC2'
        print *, '   Other valid model is CCSD'
        call lsquit('Invalid XOS optimization model in LoFEx',DECinfo%output)
     end select

  end subroutine read_lofex_input


  !> \brief Check that DEC input is consistent with what is currently implemented
  !> \author Kasper Kristensen
  !> \date October 2010
  subroutine check_dec_input()
    implicit none
    integer :: nodtot
    logical :: ChangeDefault
    character(len=17) :: model_low
    nodtot = 1
#ifdef VAR_MPI
    nodtot = infpar%nodtot
#endif

    ! Check restartin options
    ! -----------------------
    if( DECinfo%HFrestart .and. .not. access_stream )then
       call lsquit("ERROR(check_dec_input): .HFRESTART requires .ACCESS_STREAM in **GENERAL when doing HF",DECinfo%output)
    endif

    if( DECinfo%NoDensity )THEN
       IF(.NOT.(DECinfo%HFrestart.or.DECinfo%DECrestart))then
          call lsquit(".NODENSITY requires .RESTART or .HFRESTART",DECinfo%output)
       ENDIF
       IF(DECinfo%F12)then
          call lsquit(".F12 does not work with .NODENSITY",DECinfo%output)
       ENDIF
       IF(DECinfo%gradient)then
          call lsquit(".GRADIENT does not work with .NODENSITY",DECinfo%output)
       ENDIF
    endif

    ! pair estimates check
    if (DECinfo%OnlyPairEstimate .and. (.not.DECinfo%PairEstimate)) then
       call lsquit("Keyword conflict: .NOTPAIRESTIMATE and .ONLYPAIRESTIMATE",DECinfo%output)
    end if

    ! Check DECNP options compatibility:
    ! ----------------------------------
    if (DECinfo%DECNP) then
       write(DECinfo%output,*)
       write(DECinfo%output,'(4X,A)') "WARNING: DECNP calculate no pairs explicitly!"
       write(DECinfo%output,'(4X,A)') "--> All pair and pair estimate related keywords &
            &will be ignored"
       DECinfo%PairEstimate=.false.
       DECinfo%PairEstimateIgnore = .true.
       DECinfo%no_pairs = .true.
       ! MODIFY FOR NEW MODEL
       ! Some models are not compatible with DECNP
       select case(DECinfo%ccmodel) 
       case (MODEL_RIMP3)
          call lsquit("RIMP3 model is not compatible with DECNP yet",DECinfo%output)
       case (MODEL_RICC2)
          call lsquit("RICC2 model is not compatible with DECNP yet",DECinfo%output)
       case (MODEL_CCS)
          call lsquit("CCS model is not compatible with DECNP yet",DECinfo%output)
       case (MODEL_RPA)
          call lsquit("RPA model is not compatible with DECNP yet",DECinfo%output)
       case (MODEL_SOSEX)
          call lsquit("SOSEX model is not compatible with DECNP yet",DECinfo%output)
       case (MODEL_LSTHCRIMP2)
          call lsquit("LS-THC-RI-MP2 model is not compatible with DECNP yet",DECinfo%output)
       case (MODEL_SOSRIMP2)
          call lsquit("SOS-RI-MP2 model is not compatible with DECNP yet",DECinfo%output)
       end select

       if (DECinfo%first_order) then
          call lsquit("No first_order properties with DECNP",DECinfo%output)
       end if

       ! DECNP and SNOOP are not compatible yet
       if (DECinfo%SNOOP) then
          call lsquit("SNOOP and DECNP are not compatible yet!",DECinfo%output)
       end if

       ! DECNP and MultiLayer are not compatible yet
       if (DECinfo%MultiLayer) then
          call lsquit("Multilayer DEC scheme and DECNP are not compatible yet!",DECinfo%output)
       end if
    end if

    if ((.not.DECinfo%full_molecular_cc) .and. (DECinfo%ccmodel==MODEL_RIMP2 .or.&
        & (DECinfo%MultiLayer .and. (DECinfo%ccmodel_low==MODEL_RIMP2 .or.&
        &  DECinfo%ccmodel_high==MODEL_RIMP2)))) then
       !MODIFY FOR NEW MODEL (maybe) - remember MP2 is default 
       ChangeDefault = .TRUE.
       !In case of RI-MP2 as the final model, SOS-RIMP2 can be used for fragopt,pair est.  
       IF(DECinfo%PairEstimateModel.EQ.MODEL_SOSRIMP2)ChangeDefault = .FALSE.
       IF(DECinfo%fragopt_exp_model.EQ.MODEL_SOSRIMP2)ChangeDefault = .FALSE.
       IF(DECinfo%fragopt_red_model.EQ.MODEL_SOSRIMP2)ChangeDefault = .FALSE.
       IF(ChangeDefault)THEN
          write(DECinfo%output,'(4X,A)') ''
          write(DECinfo%output,'(4X,A)') 'WARNING: User chose RI-MP2 as the final model,'
          write(DECinfo%output,'(4X,A)') '         we therefore enforce RI-MP2 to be used'
          write(DECinfo%output,'(4X,A)') '         also in the Fragment optimization and'
          write(DECinfo%output,'(4X,A)') '         Pair estimates calculations.'
          write(DECinfo%output,'(4X,A)') ''
          DECinfo%PairEstimateModel = MODEL_RIMP2
          DECinfo%fragopt_exp_model = MODEL_RIMP2
          DECinfo%fragopt_red_model = MODEL_RIMP2
       ENDIF
    end if

    ! Repeat atomic fragment calcs after fragment optimization if:
    ! ------------------------------------------------------------
    ! - First order properties are requested
    ! - Debug calculations: Include full Molecule, simulate full molecule
    if (DECinfo%first_order .or. DECinfo%InclFullMolecule .or. DECinfo%simulate_full) then
       DECinfo%RepeatAF=.true.

       ! - The model used in fragment reduction is different from the target CC model
    else if ((.not. DECinfo%MultiLayer) .and. DECinfo%ccmodel/=DECinfo%fragopt_red_model) then
       DECinfo%RepeatAF=.true.

       ! - always repeat for multilayer calculations, because one of the levels will not be MP2
    else if (DECinfo%MultiLayer) then
       DECinfo%RepeatAF=.true.

       ! - MODIFY FOR NEW CORRECTION: A corection is requested in the target CC model (F12)
       !   and this correction is not considered in the fragment optimization
    else if (DECinfo%F12 .and. (.not.DECinfo%F12fragopt)) then
       DECinfo%RepeatAF=.true.

    else
       DECinfo%RepeatAF=.false.
    end if

    IF(DECinfo%fragopt_exp_model.EQ.DECinfo%ccmodel)THEN       
       IF(.NOT.DECinfo%RepeatAF)THEN
          DECinfo%AFOC = .TRUE.
       endif
       IF(DECinfo%AFOC)THEN
          write(DECinfo%output,'(4X,A)') &
               & 'We activate the Atomic Fragment Optimization Correction (AFOC)'
       ENDIF
    ENDIF

    ! Local masters print less information if we use more than 100 nodes
    if( nodtot > 100 .and. DECinfo%PL<=1)then
       DECinfo%print_small_calc = .false.
    endif

    ! Reduced pairs - certain limitations
    if(DECinfo%nFRAGSred>0) then
       if(DECinfo%fragadapt) then
          call lsquit('Reduced pairs not implemented for fragment-adapted DEC!',-1)
       end if
       if(DECinfo%use_pnos) then
          call lsquit('Reduced pairs not implemented for PNOs!',-1)
       end if
    end if

    ! UNREST limitations
    if(DECinfo%unrest)then

       ! Only for dense matrices for now
       if(matrix_type/=mtype_unres_dense) then
          call lsquit('UNRESTRICTED is only implemented for dense matrices!',-1)
       end if

       if(Decinfo%distribute_fullmolecule)then
          print*,"WARNING: memory distribution for the molecule type in an UNRESTRICTED&
               & calculation is currently not implemented -> falling back to standart"
          Decinfo%distribute_fullmolecule = .false.
       endif

    endif

    ! SNOOP - currently limited in several ways
    if(DECinfo%SNOOP) then

       if(.not. DECinfo%full_molecular_cc) then
          if(.not. developer) then
             call lsquit('SNOOP and DEC are not compatible yet!',-1)
          end if
       end if

       ! For DEC, we currently include all pairs for SNOOP
       DECinfo%pair_distance_threshold = huge(1.0_realk)
       DECinfo%PairEstimate=.false.
       DECinfo%PairEstimateIgnore = .true.


       if(DECinfo%SNOOPlocalize .and. DECinfo%SNOOPsamespace) then
          call lsquit('SNOOP: Monomer orbitals cannot localized when subsystems &
               & use same orbital spaces as full system!',-1)
       end if

       ! Only for dense matrices for now
       if(matrix_type/=mtype_dense) then
          call lsquit('SNOOP is only implemented for dense matrices!',-1)
       end if

       ! SNOOP only tested for occupied partitioning scheme
       if(.not. DECinfo%OnlyOccPart) then
          DECinfo%onlyoccpart=.true.
       end if


       ! Not hydrogen debug
       if(decinfo%PureHydrogendebug) then
          call lsquit('SNOOP not implemented for hydrogen debug',-1)
       end if

       ! SimulateFull will destroy subsystem assignment and thus render SNOOP meaningless
       if(DECinfo%simulate_full) then
          call lsquit('SNOOP cannot be used in connection with the SIMULATEFULL keyword!',-1)
       end if

       ! Energy contribution analysis will not work for DECCO
       if(DECinfo%DECCO) then
          call lsquit('SNOOP cannot be used in connection with the DECCO keyword!',-1)
       end if

       if(Decinfo%distribute_fullmolecule)then
          print*,"WARNING: memory distribution for the molecule type in a snoop&
               & calculation is currently not implemented -> falling back to standart"
          Decinfo%distribute_fullmolecule = .false.
       endif

       if(DECinfo%MultiLayer) then
          call lsquit('SNOOP and MultiLayer DEC Scheme are not compatible yet!',-1)
       end if
    end if


    ! Check consistency of CCresponse input
    CCresponse: if (DECinfo%CCexci) then
       if (.not.DECinfo%do_lofex) then
          IF(.not. DECinfo%full_molecular_cc) then
             call lsquit('To combine **DEC and *CCRESPONSE use *LOFEX as well',-1)
          end IF
          ! P_EOM_MBPT2 only for right transformation
          if(DECinfo%ccresp%P_EOM_MBPT2 .and. DECinfo%ccresp%LHTR) then
             call lsquit('P_EOM_MBPT2 only for Jacobian right transformation!',-1)
          end if
       end if
       if (DECinfo%ccresp%spectrum) then
          select case(DECinfo%ccmodel)
          case(MODEL_CCS,MODEL_RICC2)
             ! everything is fine
          case default
             write(DECinfo%output,'(4X,A)') 'WARNING: Spectrum feature not implemented for ',&
                & DECinfo%cc_models(DECinfo%ccmodel)
             call lsquit('Spectrum feature not implemented for this model',DECinfo%output) 
          end select
       end if
       if (DECinfo%ccresp%ccs_hack.and.(DECinfo%ccmodel/=MODEL_RICC2)) then
          write(DECinfo%output,'(4X,A)') "WARNING: the .CCS_HACK keyword will have no effect"
       end if
 
       if(DECinfo%MultiLayer) then
          call lsquit('*CCRESPONSE not compatible with Multilayer DEC Scheme!',-1)
       end if
       RightTransfo: if(.not. DECinfo%ccresp%LHTR) then

          if(DECinfo%ccmodel==MODEL_MP2 .or. DECinfo%ccmodel==MODEL_CC2 &
               & .or. DECinfo%ccmodel==MODEL_CCSD) then

             if (.not. DECinfo%full_molecular_cc) then
                call lsquit('CCSD right transformation is a test code working only for **CC!',&
                     & DECinfo%output) 
             end if
             if (DECinfo%frozencore) then
                call lsquit('CCSD right transformation is a test code incompatible with the &
                     & frozen core approximation!',DECinfo%output) 
             end if
             write(DECinfo%output,'(4X,A)') 'WARNING: CCSD right transformation is highly ineffective!'
             write(DECinfo%output,'(4X,A)') 'WARNING: We recommend that you use the left transformation &
                  & instead (.USE_LEFT_TRANSFO in **CCRESPONSE section)'
          end if


       end if RightTransfo

       ! Number of excited states for CCS should be at least the same as for the target CC model
       if(DECinfo%ccresp%nexcitCCS < DECinfo%ccresp%nexcit) then
          DECinfo%ccresp%nexcitCCS = DECinfo%ccresp%nexcit
       end if

       ! no CCS start guess for CCS and P_EOM_MBPT2 model
       select case(DECinfo%ccmodel)
       case(MODEL_CCS, MODEL_MP2, MODEL_CPSD2, MODEL_CPSD3);
          DECinfo%ccresp%ccs_start_guess = .false.
       end select

    end if CCresponse


    ! Check consistency of lofex input
    LoFEx: if (DECinfo%do_lofex) then
       if (DECinfo%full_molecular_cc) then
          call lsquit('*LOFEX requires **DEC, not **CC',DECinfo%output)
       end if
       if (.not. DECinfo%CCexci) then
          call lsquit('*LOFEX requires .NEXCIT under *CCRESPONSE',DECinfo%output)
       end if
       if (DECinfo%F12) then
          call lsquit('*LOFEX and F12 are not compatible ',DECinfo%output)
       end if
       if (DECinfo%use_canonical) then
          call lsquit('*LOFEX requires local orbitals (remove .CANONICAL) ',DECinfo%output)
       end if
       if(matrix_type/=mtype_dense) then
          call lsquit('LOFEX is only implemented for dense matrices!',-1)
       end if
       if(DECinfo%MultiLayer) then
          call lsquit('LOFEX is not compatible with Multilayer DEC Scheme yet!',-1)
       end if
       select case(DECinfo%ccmodel)
       case(MODEL_RICC2,MODEL_CCSD)
          !everything is fine
       case(MODEL_CPSD2, MODEL_CPSD3)
          ! optimization model set to input model
          DECinfo%lofex%xos_opt_model = DECinfo%ccmodel
       case(MODEL_CCS)
          ! print warning for developer choice only
          write(DECinfo%output,'(4X,A)') "WARNING: This choice of model for LoFEx can only&
               & be relevant for developers"
          print *, "WARNING: This choice of model for LoFEx can only&
               & be relevant for developers"
       case default
          call lsquit('*LOFEX not implemented for selected model',DECinfo%output)
       end select

       ! check if absolute orbitals is required based on the requested list
       DECinfo%use_abs_overlap=((DECinfo%lofex%list==1))

       ! use DECCO with LOFEX except with list 5 (ATOMIC EXTENT)
       DEcinfo%decco = ((DECinfo%lofex%list/=5))

       ! Avoid distribution of full molecule quantities
       DECinfo%force_distribution      = .true.
       DECinfo%distribute_fullmolecule = .false.

       if (DECinfo%lofex%nmacroit<1) then
          call lsquit('*LOFEX requires .NMACROIT > 0 !!',DECinfo%output)
       end if

       ! frozen core is required
       if (.not.DECinfo%frozencore) then
          write(DECinfo%output,'(4X,A)') "WARNING: LoFEx turns on the frozencore approximation by default"
          print *, "WARNING: LoFEx turns on the frozencore approximation by default"
          DECinfo%frozencore = .true.
       end if

       ! force spectrum option
       if (DECinfo%lofex%force_spectrum) then
          if (.not.DECinfo%ccresp%spectrum) then
             call lsquit('.FORCE_SPECTRUM option requires the .SPECTRUM keyword under *CCRESPONSE',DECinfo%output)
          end if
          write(DECinfo%output,'(4X,A)') "WARNING: The force spectrum option in lofex checks only"
          write(DECinfo%output,'(4X,A)') "   the oscillator strength, not the excitation energies."
          write(DECinfo%output,'(4X,A)') "   It is highly experimental and it uses the track root"
          write(DECinfo%output,'(4X,A)') "   option instead of projection of previous roots."
       end if

       if (DECinfo%lofex%nto_cc2) then
          write(DECinfo%output,'(4X,A)') "WARNING: Overwriting LoFEx orbital list for CC2 hack!"
          DECinfo%lofex%list = 7
          ! use force spectrum for cornflex
          if (DECinfo%ccresp%spectrum) DECinfo%lofex%force_spectrum = .true.
       end if
       if (DECinfo%lofex%nto_CISDp) then
          DECinfo%lofex%list = 8
          ! use force spectrum for cornflex
          if (DECinfo%ccresp%spectrum) DECinfo%lofex%force_spectrum = .true.
          ! optimization model set to input model for cornflex
          DECinfo%lofex%xos_opt_model = DECinfo%ccmodel
       end if

       if (DECinfo%lofex%nto_thr<-10.0_realk) then
          !threshold not specify by user get default depending on input
          if (DECinfo%lofex%nto_CISDp .or. DECinfo%lofex%nto_cc2) then
             ! Threshold used for cornflex
             DECinfo%lofex%nto_thr = 1.0e-4_realk
          else
             ! Threshold used for cornflex
             DECinfo%lofex%nto_thr = 1.0e-1_realk
          end if
       end if

    end if LoFEx


    ! DEC orbital-based - currently limited to occupied partitioning scheme
    ! and several options are not possible
    DoDECCO: if(DECinfo%DECCO) then

       ! Occupied partitioning scheme
!!$       if(.not. DECinfo%OnlyOccPart) then
!!$          print *, 'WARNING: DECCO is implemented only for occ partitioning scheme!'
!!$          print *, '--> I will only use occupied partitioning scheme.'
!!$          write(DECinfo%output,*) 'WARNING: DECCO only for occ partitioning scheme!'
!!$          write(DECinfo%output,*) '--> I will only use occupied partitioning scheme.'
!!$          DECinfo%OnlyOccPart=.true.
!!$          DECinfo%OnlyVirtPart=.false.
!!$       end if

       ! Not simulate full
       if(DECinfo%simulate_full) then
          call lsquit('DECCO not implemented for SIMULATEFULL',-1)
       end if

!!$       ! Not working for first-order properties
!!$       if(DECinfo%first_order) then
!!$          call lsquit('DECCO is not implemented for first-order properties!',DECinfo%output)
!!$       end if


       ! No stress test implemented
       if( DECinfo%StressTest ) then
          call lsquit('DECCO is not implemented for stress test!',DECinfo%output)
       end if

       if(DECinfo%SinglesPolari) then
          call lsquit('DECCO is not implemented for singles polarization effects!',DECinfo%output)
       end if

       ! Multilayer DEC scheme not implemented
       if(DECinfo%MultiLayer) then
          call lsquit('DECCO is not implemented in Multilayer DEC Scheme yet!',DECinfo%output)
       end if
    end if DoDECCO



    ! Check that array4OnFile is only called for the cases where it is implemented
    ArraysOnFile: if(DECinfo%array4OnFile) then

       if(.not. DECinfo%MultiLayer) then
       ! Only for MP2 so far
         if(DECinfo%ccModel /= MODEL_MP2) then
            call lsquit('Storing arrays on file only implemented for MP2. &
               & Suggestion: Remove .array4OnFile keyword!', DECinfo%output)
         end if
         if(DECinfo%use_singles) then
            call lsquit('Storing arrays on file not implemented for singles. &
                & Suggestion: Remove .array4OnFile keyword!', DECinfo%output)
         end if
       else
         call lsquit('Storing arrays on file not implemented for Multilayer DEC scheme. &
                & Suggestion: Remove .array4OnFile keyword!', DECinfo%output)
       end if

    end if ArraysOnFile


    IF(DECinfo%full_molecular_cc)THEN
       IF(DECinfo%MultiLayer) THEN
          call lsquit('Full molecular calculations are not yet implemented in the Multilayer DEC scheme!', DECinfo%output)
       ENDIF

       IF(DECinfo%print_frags.AND.DECinfo%ccModel .EQ. MODEL_RIMP2)THEN
          call lsquit('A full molecular RIMP2 calculation does not construct the amplitudes and integrals. &
               & It is therefore not possible to print the fragment energies. &
               & Suggestion: Remove .PRINTFRAGS keyword!', DECinfo%output)
       ENDIF

       if(Decinfo%distribute_fullmolecule)then
          print*,"WARNING: memory distribution for the molecule type in a full&
               & calculation is currently not implemented -> falling back to standart"
          Decinfo%distribute_fullmolecule = .false.
       endif

    ENDIF

    IF(.NOT.DECinfo%full_molecular_cc.AND.DECinfo%ccModel .EQ. MODEL_LAOMP2)THEN
       call lsquit('The Laplace transform AO based MP2 method is only implemented for **CC', DECinfo%output)
    ENDIF

    IF(.not. DECinfo%MultiLayer) THEN
    FirstOrderModel: if(DECinfo%ccModel /= MODEL_MP2.and.DECinfo%ccModel /= MODEL_CCSD.and.DECinfo%ccModel /= MODEL_RIMP2) then

       if(DECinfo%density) then
          call lsquit('Calculation of density matrix is only implemented for MP2/CCSD!', DECinfo%output)
       end if

       if(DECinfo%gradient) then
          call lsquit('Calculation of molecular gradient is only implemented for MP2/CCSD!', DECinfo%output)
       end if

    end if FirstOrderModel
    ELSE
!      if(DECinfo%ccmodel_low /= MODEL_MP2.and.DECinfo%ccmodel_low /= MODEL_CCSD.and.DECinfo%ccmodel_low /= MODEL_RIMP2) then

       if(DECinfo%density) then
          call lsquit('Calculation of density matrix is not yet implemented for Multilayer DEC Scheme!', DECinfo%output)
       end if

       if(DECinfo%gradient) then
          call lsquit('Calculation of molecular gradient is not yet implemented for Multilayer DEC Scheme!', DECinfo%output)
       end if

 !   end if
    ENDIF
    MP2gradientCalculation: if(DECinfo%first_order) then

       if(DECinfo%full_molecular_cc.and.DECinfo%ccmodel==MODEL_MP2) then
          call lsquit('Full calculation for MP2 gradient is implemented via the &
               & .SimulateFull keyword', DECinfo%output)
       end if

       if(DECinfo%onlyoccpart) then
          call lsquit('DEC gradient cannot be evaluated when only occupied &
               & partitioning scheme is used!',DECinfo%output)
       end if
       if(DECinfo%onlyvirtpart) then
          call lsquit('DEC gradient cannot be evaluated when only virtual &
               & partitioning scheme is used!',DECinfo%output)
       end if

       !Make sure, that if first order is specified, we calculate the CC
       !multipliers
       if( DECinfo%ccmodel == MODEL_CCSD)then
          DECinfo%CCmultipliers = .true.
       endif

    end if MP2gradientCalculation


    ! If simulate full calculation, the full molecule must be included in "fragments"
    SimulateFullCalc: if(DECinfo%simulate_full) then
       DECinfo%InclFullMolecule = .true.
       if(DECinfo%MultiLayer) then
          call lsquit('Full molecule simulation not yet implemented in Multilayer DEC Scheme!',DECinfo%output)
       end if
    end if SimulateFullCalc

    ! Never ignores pairs when full molecule is included in fragments
    if(DECinfo%InclFullMolecule) then
       DECinfo%PairEstimateIgnore=.true.
    end if


    ! Set CC residual threshold to be 0.01*FOT
    ! - unless it was specified explicitly in the input.
    if(.not. DECinfo%CCthrSpecified .and. (.not. DECinfo%full_molecular_cc) ) then
       DECinfo%ccConvergenceThreshold=0.01E0_realk*DECinfo%FOT
    end if

    if(DECinfo%RIMP2_Laplace) then
       if(DECinfo%RIMP2_nLaplace.LT.0) then
          !number of laplace points not chosen 
          IF(DECinfo%FOT.GE.0.9999999999E-3_realk)THEN
             !FOT = 1.000000E-3 or higher 
             DECinfo%RIMP2_nLaplace = 3
          ELSEIF(DECinfo%FOT.GE.0.9999999999E-4_realk)THEN
             !DEFAULT 
             !FOT = 1.000000E-4 to 9.999E-4
             DECinfo%RIMP2_nLaplace = 5
          ELSEIF(DECinfo%FOT.GE.0.9999999999E-5_realk)THEN
             !FOT = 1.000000E-5 to 9.999E-5
             DECinfo%RIMP2_nLaplace = 8
          ELSE
             !FOT = below 1.0000E-5
             DECinfo%RIMP2_nLaplace = 10
          ENDIF
       endif
    endif

    !Changing Frag_init_size if FOT is tight. No reason to do alot of small
    !expansion steps, when we know the fragments will be fairly large. 
    IF(Frag_Init_SizeNotset)THEN
       IF(DECinfo%FOT.GE.0.9999999999E-4_realk)THEN          
          !FOT greater than 1.000000E-4
          !default FOT so do nothing
       ELSEIF(DECinfo%FOT.GE.0.9999999999E-5_realk)THEN          
          !FOT = 1.000000E-5 to 9.999E-5
          !increase size of init frag. 
          DECinfo%Frag_Init_Size = 30
       ELSE
          !FOT = below 1.0000E-5
          DECinfo%Frag_Init_Size = 40
       ENDIF
       WRITE(Decinfo%output,*)'Warning: Increased initial fragment size'
    ENDIF
    
    !F12
    IF(DECinfo%F12)THEN
       if(DECinfo%MultiLayer) then
          call lsquit('F12 correction not yet implemented in Multilayer DEC Scheme.',DECinfo%output)
       end if
       if( DECinfo%ccmodel == MODEL_CCSD)then
          !Deactivates term C3 in Eq. A5 of JCP 144, 204112
          !The C coupling - This is not part of the non iterative 
          !CCSD(2)_{\overline{F12}} method nor the iterative CCSD[F12] method
          DECinfo%F12Ccoupling=.false.
       endif
    ENDIF

    if(DECinfo%NAFthreshold.LT.0) then
       !NAF threshold not chosen 
       IF(DECinfo%FOT.GE.0.9999999999E-3_realk)THEN
          !FOT = 1.000000E-3 or higher 
          DECinfo%NAFthreshold = 1.0E-2_realk
       ELSEIF(DECinfo%FOT.GE.0.9999999999E-4_realk)THEN
          !DEFAULT 
          !FOT = 1.000000E-4 to 9.999E-4
          DECinfo%NAFthreshold = 2.0E-3_realk
       ELSEIF(DECinfo%FOT.GE.0.9999999999E-5_realk)THEN
          !FOT = 1.000000E-5 to 9.999E-5
          DECinfo%NAFthreshold = 1.0E-4_realk
       ELSE
          !FOT = below 1.0000E-5
          DECinfo%NAFthreshold = 1.0E-5_realk
       ENDIF
    endif

    ! Never use gradient and density at the same time (density is a subset of gradient)
    if(DECinfo%density .and. DECinfo%gradient) then
       call lsquit('Density and gradient cannot both be turned on at the same time! &
            & Note that density is a subset of a gradient calculation',DECinfo%output)
    end if

    if(DECinfo%SinglesPolari) then
       call lsquit('Full singles polarization has been temporarily disabled!',-1)
    end if

    if((.not. (DECinfo%memory_defined .or.  DECinfo%use_system_memory_info ) )&
         & .or. (DECinfo%memory_defined .and. DECinfo%use_system_memory_info ) ) then

       write(DECinfo%output,*) ''
       write(DECinfo%output,*) 'Memory not defined or ambiguously defined for **DEC or **CC calculation!'
       write(DECinfo%output,*) 'Please specify using EITHER .MEMORY keyword (in gigabytes) OR .USE_SYS_MEM_INFO'
       write(DECinfo%output,*) 'The recommended way is using .MEMORY and specifying the memory in GB'
#ifdef VAR_MPI
       write(DECinfo%output,*) 'E.g. if each MPI process has 16 GB of memory available, then use'
#else
       write(DECinfo%output,*) 'E.g. if there are 16 GB of memory available, then use'
#endif
       write(DECinfo%output,*) '.MEMORY'
       write(DECinfo%output,*) '16.0'
       write(DECinfo%output,*) ''
       call lsquit('**DEC or **CC calculation requires specification of available memory using &
            & EITHER .MEMORY OR .USE_SYS_MEM_INFO  keyword!',-1)
    end if

    ! Use purification of FOs when using fragment-adapted orbitals.
    if(DECinfo%fragadapt) then
       DECinfo%purifyMOs=.true.

       if(DECinfo%use_bg_buffer)then
          call lsquit("ERROR: bg buffer not implemented for fragment adapted orbitals",-1)
       endif

    end if

    if(DECinfo%use_system_memory_info) call get_currently_available_memory(DECinfo%memory)

#ifdef VAR_MPI
    if(DECinfo%use_bg_buffer.AND.(DECinfo%bg_memory<0.0E0_realk)) then
       DECinfo%bg_memory = 0.8_realk*DECinfo%memory
       write(DECinfo%output,'(4X,A)') ''
       write(DECinfo%output,'(4X,A)') 'WARNING: User did not specify the amount of memory to be used'
       write(DECinfo%output,'(4X,A)') '         in connection with the background buffer.'
       write(DECinfo%output,'(4X,A)') ''
       write(DECinfo%output,'(4X,A)') 'By default, 80% of the total memory will be used:'
       write(DECinfo%output,'(4X,A,F6.3,A)') 'Total memory             = ', DECinfo%memory,   ' GB'
       write(DECinfo%output,'(4X,A,F6.3,A)') 'Background buffer memory = ', DECinfo%bg_memory,' GB'
       write(DECinfo%output,'(4X,A)') ''
       write(DECinfo%output,'(4X,A)') 'You can specify the amount of BG buffer memory yourself:'
       write(DECinfo%output,'(4X,A)') 'E.g. if each MPI process has 16 GB of memory available, '
       write(DECinfo%output,'(4X,A)') 'and 8 GB should be used for the background buffer, then use'
       write(DECinfo%output,'(4X,A)') '.BG_MEMORY'
       write(DECinfo%output,'(4X,A)') '8.0'
    end if
#else
    if(DECinfo%use_bg_buffer) then
       write(DECinfo%output,'(4X,A)') ''
       write(DECinfo%output,'(4X,A)') 'WARNING: Background buffer memory is only used in connection with'
       write(DECinfo%output,'(4X,A)') '         MPI builds. We turn it off now!'
       write(DECinfo%output,'(4X,A)') ''
       DECinfo%use_bg_buffer = .false. ! deactivate background buffer for non-MPI builds
    end if
    if(DECinfo%EarlyBackgroundBuffer) then
       write(DECinfo%output,'(4X,A)') ''
       write(DECinfo%output,'(4X,A)') 'WARNING: Early background buffer memory is only used in connection with'
       write(DECinfo%output,'(4X,A)') '         MPI builds. We turn it off now!'
       write(DECinfo%output,'(4X,A)') ''
       DECinfo%EarlyBackgroundBuffer = .false. ! deactivate background buffer for non-MPI builds
    end if
#endif

    ! Check in the case of a DEC calculation that the cc-restart-files are not written
    if((.not.DECinfo%full_molecular_cc).and.(.not.DECinfo%CCSDnosaferun))then
       DECinfo%CCSDnosaferun = .true.
    endif

    if( ((.not.DECinfo%full_molecular_cc) .and. (.not. DECinfo%MultiLayer)) .and. DECinfo%ccmodel == MODEL_MP2 .and. &
         &(    DECinfo%fragopt_exp_model == MODEL_CC2 &
         &.or. DECinfo%fragopt_red_model == MODEL_CC2 &
         &.or. DECinfo%fragopt_exp_model == MODEL_CCSD &
         &.or. DECinfo%fragopt_red_model == MODEL_CCSD &
         &.or. DECinfo%fragopt_exp_model == MODEL_CCSDpT &
         &.or. DECinfo%fragopt_red_model == MODEL_CCSDpT )                          ) then
       call lsquit('The specification of .MP2 and .FRAGEXPMODEL > .MP2 or .FRAGREDMODEL > .MP2&
            & does not make sense, please change input!',-1)
    else if(((.not.DECinfo%full_molecular_cc) .and. DECinfo%MultiLayer) .and. DECinfo%ccmodel_low == MODEL_MP2 .and. &
         &(    DECinfo%fragopt_exp_model == MODEL_CC2 &
         &.or. DECinfo%fragopt_red_model == MODEL_CC2 &
         &.or. DECinfo%fragopt_exp_model == MODEL_CCSD &
         &.or. DECinfo%fragopt_red_model == MODEL_CCSD &
         &.or. DECinfo%fragopt_exp_model == MODEL_CCSDpT &
         &.or. DECinfo%fragopt_red_model == MODEL_CCSDpT )                          ) then
       call lsquit('The specification of .MP2 and .FRAGEXPMODEL > .MP2 or .FRAGREDMODEL > .MP2&
            & does not make sense, please change input!',-1)
    endif

    if((.not.DECinfo%full_molecular_cc).and.DECinfo%force_scheme)then
       call lsquit("ERROR(check_dec_input):Do not use &
            &.CCSDforce_scheme in a DEC calculation",-1)
    endif

    if((DECinfo%full_molecular_cc).and.DECinfo%force_scheme.and.(DECinfo%en_mem==1.or.&
         &DECinfo%en_mem==2.or.DECinfo%en_mem==3).and.nodtot==1)then
       call lsquit("ERROR(check_dec_input):You forced a scheme in &
            &the CCSD part which is dependent on running at least 2 &
            &MPI processes with only one process",-1)
    endif

    ! Meaningful RI split
    if(DECinfo%RIMPIsplit<1) then
       call lsquit('RIMPISPLIT must be larger than zero!',-1)
    end if
 
    IF (.not. DECinfo%MultiLayer) then
    if(DECinfo%ccModel.NE.MODEL_SOSRIMP2)THEN       
       if(DECinfo%fragopt_exp_model.EQ.MODEL_SOSRIMP2)THEN
          WRITE(DECinfo%output,'(4X,A)')'WARNING A modified SOS energy (multiplied by a factor 0.5)'
          WRITE(DECinfo%output,'(4X,A)')'        is used for the the Fragment expansion procedure'
       endif
       if(DECinfo%fragopt_red_model.EQ.MODEL_SOSRIMP2)THEN
          WRITE(DECinfo%output,'(4X,A)')'WARNING A modified SOS energy (multiplied by a factor 0.5)'
          WRITE(DECinfo%output,'(4X,A)')'        is used for the the Fragment reduction procedure'
       endif
    endif
    ELSE
       !Currently ML-DEC cannot use SOSRIMP2 for either of the ccmodels
       if(DECinfo%fragopt_exp_model.EQ.MODEL_SOSRIMP2)THEN
          WRITE(DECinfo%output,'(4X,A)')'WARNING A modified SOS energy (multiplied by a factor 0.5)'
          WRITE(DECinfo%output,'(4X,A)')'        is used for the the Fragment expansion procedure'
       endif
       if(DECinfo%fragopt_red_model.EQ.MODEL_SOSRIMP2)THEN
          WRITE(DECinfo%output,'(4X,A)')'WARNING A modified SOS energy (multiplied by a factor 0.5)'
          WRITE(DECinfo%output,'(4X,A)')'        is used for the the Fragment reduction procedure'
       endif
    END IF

!    if(DECinfo%fragopt_red_model.EQ.MODEL_SOSRIMP2)THEN
!       IF(DECinfo%Frag_RedOcc_Scheme.EQ.1.OR.DECinfo%Frag_RedVir_Scheme.EQ.1)THEN
!          !DEC-SOS-RIMP2 do not produce OccContribs and VirtContribs lists so scheme 1 will not work
!          print*,'DEC-SOS-RIMP2 do not work with Reduction scheme 1 based on energy contributions, use'
!          print*,'.FRAG_REDOCC_SCHEME'
!          print*,'3'
!          print*,'.FRAG_REDVIR_SCHEME'
!          print*,'3'
!          call lsquit('SOS-RIMP2 do not work with Reduction scheme 1 based on energy contributions',-1)
!       ENDIF
!    endif

    IF(DECinfo%fragopt_red_model==MODEL_RIMP2.OR.DECinfo%fragopt_red_model==MODEL_SOSRIMP2)THEN
       !DEC-RIMP2 do not produce OccContribs if OnlyOccPart=True and will not produce
       !VirtContribs if OnlyVirtPart=True so 
       !scheme FragExpRedSchemeEnergyContrib will not work
       !DEC-SOS-RIMP2 do not produce OccContribs and VirtContribs lists so
       !scheme FragExpRedSchemeEnergyContrib will not work
       IF(DECinfo%OnlyOccPart)THEN
          IF(DECinfo%Frag_RedOcc_Scheme.EQ.FragExpRedSchemeEnergyContrib)THEN
             write(DECinfo%output,'(4X,A)') 'WARNING: Reduction Scheme require Virtual partitioning:'
             write(DECinfo%output,'(4X,A)') '         Choosing Distance based Reduction Scheme'
             DECinfo%Frag_RedOcc_Scheme = FragExpRedSchemeDistance
          ENDIF
       ENDIF
       IF(DECinfo%OnlyVirtPart)THEN
          IF(DECinfo%Frag_RedOcc_Scheme.EQ.FragExpRedSchemeEnergyContrib)THEN
             write(DECinfo%output,'(4X,A)') 'WARNING: Reduction Scheme require Occupied partitioning:'
             write(DECinfo%output,'(4X,A)') '         Choosing Distance based Reduction Scheme'
             DECinfo%Frag_RedVir_Scheme = FragExpRedSchemeDistance
          ENDIF
       ENDIF
    ENDIF

    ! Set FOTs for geometry opt.
    call set_geoopt_FOTs(DECinfo%FOT)

    if(DECinfo%noaofock) then
       if(DECinfo%SinglesPolari) then
          call lsquit('Singles polarization does not work with .NOAOFOCK keyword!',-1)
       end if
       if(DECinfo%use_canonical) then
          call lsquit('NOAOFOCK keyword does not work with canonical orbitals!',-1)
       end if
       if(DECinfo%check_lcm_orbitals) then
          call lsquit('NOAOFOCK keyword does not work with CHECKLCM keyword!',-1)
       end if
       if(DECinfo%fragadapt) then
          call lsquit('NOAOFOCK keyword does not work with fragment-adapted orbitals!',-1)
       end if
       if(DECinfo%full_molecular_cc) then
          call lsquit('NOAOFOCK keyword does not work for full molecular calculation!',-1)
       end if
       ! The fock matrix is required in the ccsolver
       if(.not. DECinfo%MultiLayer) then
          select case(DECinfo%ccmodel)
          case(MODEL_CC2,MODEL_CCSD,MODEL_CCSDpT,MODEL_RPA,MODEL_SOSEX)
             call lsquit("The CC solver require the fock matrix to be stored. Remove &
                  & .NOAOFOCK keyword from input.",DECinfo%output)
          end select
       else
          select case(DECinfo%ccmodel_low)
          case(MODEL_CC2,MODEL_CCSD,MODEL_CCSDpT,MODEL_RPA,MODEL_SOSEX)
             call lsquit("The CC solver require the fock matrix to be stored. Remove &
                  & .NOAOFOCK keyword from input.",DECinfo%output)
          end select
          select case(DECinfo%ccmodel_high)
          case(MODEL_CC2,MODEL_CCSD,MODEL_CCSDpT,MODEL_RPA,MODEL_SOSEX)
             call lsquit("The CC solver require the fock matrix to be stored. Remove &
                  & .NOAOFOCK keyword from input.",DECinfo%output)
          end select
      end if
    end if

    ! MP3 testing
    if(DECinfo%ccmodel==MODEL_MP3) then
       if(.not.DECinfo%full_molecular_cc) then
          call lsquit('MP3 only implemented for full molecular CC!',-1)
       end if
       if(DECinfo%first_order) then
          call lsquit('No first-order properties for MP3!',-1)
       end if
       if(.not. DECinfo%use_canonical) then
          call lsquit('MP3 only implemented for canonical orbitals, insert .CANONICAL!',-1)
       end if
    end if

    ! RIMP3 testing
    if(DECinfo%ccmodel==MODEL_RIMP3) then
       if(.not.DECinfo%full_molecular_cc) then
          call lsquit('RIMP3 only implemented for full molecular CC!',-1)
       end if
       if(DECinfo%first_order) then
          call lsquit('No first-order properties for RIMP3!',-1)
       end if
       if(.not. DECinfo%use_canonical) then
          call lsquit('MP3 only implemented for canonical orbitals, insert .CANONICAL!',-1)
       end if
    end if

    ! RICC2
    if (DECinfo%ccmodel==MODEL_RICC2) then
       if (DECinfo%CCSDpreventcanonical) then
          call lsquit('RICC2 requires (pseudo)-canonical orbitals remove&
               & .CCSDPREVENTCANONICAL',-1)
       end if
    end if

    ! CCS
    IF(.not. DECinfo%MultiLayer) then
    if (DECinfo%ccmodel==MODEL_CCS) then
       if (.not.DECinfo%full_molecular_cc) then
          call lsquit('CCS doesnot work with DEC!',-1)
       end if
       if (DECinfo%CCSDpreventcanonical) then
          call lsquit('CCS requires (pseudo)-canonical orbitals remove&
               & .CCSDPREVENTCANONICAL',-1)
       end if
       if (.not. DECinfo%CCexci) then
          call lsquit('CCS model requires .NEXCIT under *CCRESPONSE',DECinfo%output)
       end if
    end if
    ELSE
    if (DECinfo%ccmodel_low==MODEL_CCS .or. DECinfo%ccmodel_high==MODEL_CCS) then
       call lsquit('CCS does not work with DEC!',-1)
    end if
    ENDIF

    IF(DECinfo%DecEnergyOnly)THEN
       IF(.NOT.DECinfo%ScaledOppositeSpin)THEN
          !write(lupri,'(4X,A)') 'Warning keyword .DECENERGYONLY '    
          call lsquit('keyword .DECENERGYONLY currently only works with .SOS',-1)
       ENDIF
    ENDIF

    IF(DECinfo%EarlyBackgroundBuffer)THEN
       IF(.NOT.DECinfo%use_bg_buffer)THEN
          call lsquit('EARLYBACKGROUNDBUFFER requires .BACKGROUND_BUFFER',-1)
       ENDIF
       IF(.NOT.(DECinfo%HFrestart.OR.DECinfo%DECrestart))THEN
          !EARLYBACKGROUNDBUFFER requires .RESTART or .HFRESTART
          !Otherwise you run the HF calculation with a background buffer 
          !allocated, but not used
          !atleast not used until the **DEC or **CC part
          call lsquit('EARLYBACKGROUNDBUFFER requires .RESTART or .HFRESTART',-1)
       ENDIF
    ENDIF

    if(DECinfo%lindep) then
       ! Only for dense matrices for now
       if(matrix_type/=mtype_dense) then
          call lsquit('Removing linear dep. is only implemented for dense matrices!',-1)
       end if
       ! Only for canonical or LoFEx (which also uses the canonical MO file)
       if( (.not. DECinfo%use_canonical) .and. (.not. DECinfo%do_lofex) ) then
          call lsquit('Removing linear dep. is only implemented for canonical orbitals or LoFEx!',-1)
       end if
    end if

    IF(DECinfo%MultiLayer) then
      if(DECinfo%doRI .and. (DECinfo%ccmodel_low /= MODEL_RIMP2 .and. DECinfo%ccmodel_high /= MODEL_RIMP2)) then
         call lsquit('Some RI methods not yet implemented in Multilayer DEC scheme!',DECinfo%output)
      end if
      if(DECinfo%first_order) then
         write(DECinfo%output) "WARNING: First order properties not yet compatible with Multilayer DEC Scheme."
         call lsquit('First order properties not yet implemented in multilayer DEC scheme', DECinfo%output)
      end if
      !Check if high and low level models are the same, if so, do not perform MLDS unless testing
      if((DECinfo%ccmodel_high == DECinfo%ccmodel_low) .and. (.not. (DECinfo%mlds_test .or. DECinfo%no_lowering))) then
          DECinfo%MultiLayer=.false.
          DECinfo%ccmodel=DECinfo%ccmodel_low
          if(DECinfo%PL > 3) then
          write(DECinfo%output,*) "Multilayer DEC scheme: High and Low level models are the same but this is not&
                                     & a test run. Disabling Multilayer DEC scheme and proceeding with standard DEC."
          write(DECinfo%output,*) "To enforce ML-DEC scheme, add .TEST. keyword to *MULTILAYER subsection."
         end if
      else
          write(DECinfo%output,*) " ========================================== "
          write(DECinfo%output,*) "     Multilayer DEC Scheme Simulation       "
          write(DECinfo%output,*) " ========================================== "
          write(DECinfo%output,*) ""
         if(DECinfo%PL >3) then
          write(DECinfo%output,*) " This is a Multilayer DEC scheme simulation. If ccmodel was previously selected before  &
                             & *MULTILAYER subsection, that model will be ignored."
          write(DECinfo%output,*) ""
          write(DECinfo%output,*) " Skipping all full-molecule calculations (not &
                             &yet implemented with MLDS)."
          write(DECinfo%output,*) ""
          write(DECinfo%output,*) " Setting Multilayer DEC scheme defaults: "
          write(DECinfo%output,*) " ---------------------------------------- "
          write(DECinfo%output,*) " DECinfo%simulate_full    = .false."
          write(DECinfo%output,*) " DECinfo%InclFullMolecule = .false."
          write(DECinfo%output,*) " DECinfo%first_order      = .false."
          write(DECinfo%output,*) " DECinfo%SkipFull         = .true."
         end if
          DECinfo%simulate_full = .false.
          DECinfo%InclFullMolecule = .false.
          DECinfo%first_order = .false.
          DECinfo%SkipFull = .true.
          write(DECinfo%output,*) ""
          if (DECinfo%ccmodel_low == MODEL_NONE) then
              model_low = "NONE (HF only)"
          else 
              model_low = DECinfo%cc_models(DECinfo%ccmodel_low)
          end if
          write(DECinfo%output,*) " ML-DEC models: "
          write(DECinfo%output,*) " -------------- "
          write(DECinfo%output,*) " High = ", DECinfo%cc_models(DECinfo%ccmodel_high)          
          write(DECinfo%output,*) " Low  = ", model_low
          write(DECinfo%output,*) ""

         if(DECinfo%PL >3) then
          if(DECinfo%ccmodel_low == MODEL_NONE .and. (.not. DECinfo%HF_mldec_no_skip)) then
             write(DECinfo%output,*) "ML-DEC calculation selected with low level ccmodel = HF."
             write(DECinfo%output,*) "Atomic optimization will be skipped for all low level atoms"
             write(DECinfo%output,*) "outside of pair distance threshold from all high level atoms."
             write(DECinfo%output,*) "Pair distance threshold = ", DECinfo%pair_distance_threshold, " bohr."
             write(DECinfo%output,*) ""
             write(DECinfo%output,*) "Override atomic fragment optimization skipping with the .NO_OPT_SKIP &
                                     & keyword in the *MULTILAYER section."
             write(DECinfo%output,*) "Pair distance threshold can be changed with the .PAIRTHR or PAIRTHRANGSTROM &
                                     & keywords in the main **DEC section."
             write(DECinfo%output,*) ""
          else if(DECinfo%ccmodel_low == MODEL_NONE .and. DECinfo%HF_mldec_no_skip) then
            write(DECinfo%output,*) "ML-DEC calculation selected with low level ccmodel = HF."
            write(DECinfo%output,*) ".NO_OPT_SKIP keyword has been selected so all atomic fragments will be optimized."
            write(DECinfo%output,*) ""
          end if
         end if
       end if
    ENDIF

  end subroutine check_dec_input

  !> \brief Check that CC input is consistent with calc requirements
  !> \author Thomas Kjaergaard
  !> \date October 2014
  subroutine check_cc_input(mylsitem,nocc,nvirt,nbasis)
    implicit none
    type(lsitem),intent(inout) :: mylsitem
    integer,intent(in) :: nocc,nvirt,nbasis
    !
    real(realk) :: OO,VV,BB,AA,intMEM, solMEM,mem_required,GB
    integer     :: intstep,nthreads
    ! Number of OMP threads
#ifdef VAR_OMP
    integer, external :: OMP_GET_MAX_THREADS
    nthreads=OMP_GET_MAX_THREADS()
#else
    ! No OMP, set number of threads to one
    nthreads=1
#endif

    GB = 1.0E+9_realk !1GB
    SELECT CASE(DECinfo%ccModel)
    CASE(MODEL_MP2)
!CODE OBSOLETE DUE TO PATRICK NEW FANCY MP2 CODE
!       OO=nocc      ! Number of occupied orbitals (as real)
!       VV=nvirt     ! Number of virtual orbitals (as real)
!       ! Maximum batch dimension (as real)
!       BB=max_batch_dimension(mylsitem,nbasis)
!       AA=nbasis    ! Number of atomic orbitals (as real)       
!       call estimate_memory_for_mp2_energy(nthreads,OO,VV,AA,BB,intMEM,intStep,solMEM)
!       mem_required = max(intMEM,solMEM)
!       mem_required = mem_required + DECinfo%fullmolecule_memory
!       mem_required = nocc*nvirt*nocc*nvirt*8.0E0_realk/GB
!       IF(mem_required.GT.DECinfo%memory)THEN
!          CALL FullMemoryError(mem_required)
!          call lsquit('Memory specification too small',DECinfo%output)
!       ENDIF
!    CASE(MODEL_CC2)
!    CASE(MODEL_CCSD)
!    CASE(MODEL_CCSDpT)
    case default
    end SELECT
  end subroutine check_cc_input

  subroutine FullMemoryError(nsize)
    implicit none
    real(realk) :: nsize
    WRITE(DECinfo%output,'(4X,A)')'Error in Memory specification. '
    WRITE(DECinfo%output,'(4X,A)')'The memory specified using the .MEMORY keyword'
    WRITE(DECinfo%output,'(4X,A)')'is not big enough for the calculations requirements '
    WRITE(DECinfo%output,'(4X,A,F10.2,A)')'Requirements    :',nsize,' Gb'
    WRITE(DECinfo%output,'(4X,A,I12,A)')  'Memory specified:',DECinfo%memory,' Gb'
  end subroutine FullMemoryError

  subroutine DEC_settings_print(DECitem,lupri)
    type(DECsettings) :: DECitem
    integer,intent(in) :: lupri

    WRITE(lupri,*) ' The DEC settings structure '
    write(lupri,*) '****************************'

    write(lupri,*) 'SNOOP ',DECinfo%SNOOP
    write(lupri,*) 'SNOOPjustHF ', DECinfo%SNOOPjustHF
    write(lupri,*) 'SNOOPMaxDIIS ', DECinfo%SNOOPMaxDIIS
    write(lupri,*) 'SNOOPMaxIter ', DECinfo%SNOOPMaxIter
    write(lupri,*) 'SNOOPthr ', DECinfo%SNOOPthr
    write(lupri,*) 'SNOOPdebug ', DECinfo%SNOOPdebug
    write(lupri,*) 'SNOOPsamespace ', DECinfo%SNOOPsamespace
    write(lupri,*) 'SNOOPlocalize ', DECinfo%SNOOPlocalize
    write(lupri,*) 'SNOOPrestart ', DECinfo%SNOOPrestart
    write(lupri,*) 'SNOOPonesub ', DECinfo%SNOOPonesub
    write(lupri,*) 'SNOOPdecfrag ', DECinfo%SNOOPdecfrag

    write(lupri,*) 'CCexci ', DECinfo%CCexci
    write(lupri,*) 'CCresp%Nexcit ',           DECinfo%ccresp%nexcit
    write(lupri,*) 'CCresp%NexcitCCS',         DECinfo%ccresp%nexcitCCS
    write(lupri,*) 'CCresp%spectrum ',         DECinfo%ccresp%spectrum
    write(lupri,*) 'CCresp%Oper ',             DECinfo%ccresp%Oper
    write(lupri,*) 'CCresp%LHTR ',             DECinfo%ccresp%LHTR
    write(lupri,*) 'CCresp%Thres ',            DECinfo%ccresp%Thres
    write(lupri,*) 'CCresp%MaxSubspace ',      DECinfo%ccresp%MaxSubspace
    write(lupri,*) 'CCresp%InitialSubspace ',  DECinfo%ccresp%InitialSubspace
    write(lupri,*) 'CCresp%MaxIter ',          DECinfo%ccresp%MaxIter
    write(lupri,*) 'CCresp%Precond ',          DECinfo%ccresp%Precond
    write(lupri,*) 'CCResp%SinglesEW1 ',       DECinfo%ccresp%SinglesEW1
    write(lupri,*) 'CCResp%LW1 ',              DECinfo%ccresp%LW1
    write(lupri,*) 'CCResp%P_EOM_MBPT2 ',      DECinfo%ccresp%P_EOM_MBPT2
    write(lupri,*) 'CCresp%MacroThr ',         DECinfo%ccresp%MacroThr
    write(lupri,*) 'CCresp%Macro_maxit ',      DECinfo%ccresp%Macro_maxit
    write(lupri,*) 'ccresp%plot_ntos',         DECinfo%ccresp%plot_ntos

    write(lupri,*) 'do_LoFEx',    DECinfo%do_lofex
    write(lupri,*) 'lofex%thres', DECinfo%lofex%thres
    write(lupri,*) 'lofex%maxit', DECinfo%lofex%maxit
    write(lupri,*) 'lofex%navat', DECinfo%lofex%navat
    write(lupri,*) 'lofex%list',  DECinfo%lofex%list
    write(lupri,*) 'lofex%list_thres',  DECinfo%lofex%list_thres
    write(lupri,*) 'lofex%list_step',  DECinfo%lofex%list_step
    write(lupri,*) 'lofex%nto_ccs',  DECinfo%lofex%nto_ccs
    write(lupri,*) 'lofex%nto_cc2',  DECinfo%lofex%nto_cc2
    write(lupri,*) 'lofex%nto_CISDp',  DECinfo%lofex%nto_CISDp
    write(lupri,*) 'lofex%nto_CISD',  DECinfo%lofex%nto_CISD
    write(lupri,*) 'lofex%add_ccs_contrib',  DECinfo%lofex%add_ccs_contrib
    write(lupri,*) 'lofex%nmacroit',  DECinfo%lofex%nmacroit
    write(lupri,*) 'lofex%track_roots',  DECinfo%lofex%track_roots
    write(lupri,*) 'lofex%force_spectrum',  DECinfo%lofex%force_spectrum
    write(lupri,*) 'lofex%xos_opt_model',  DECinfo%lofex%xos_opt_model
    write(lupri,*) 'lofex%proj_thres',  DECinfo%lofex%proj_thres
    write(lupri,*) 'lofex%overlap_thr',  DECinfo%lofex%overlap_thr
    write(lupri,*) 'lofex%nto_thr',  DECinfo%lofex%nto_thr
    write(lupri,*) 'lofex%ccs_nto_thr',  DECinfo%lofex%ccs_nto_thr
    write(lupri,*) 'lofex%Fd_thr',  DECinfo%lofex%Fd_thr
    write(lupri,*) 'lofex%debug',  DECinfo%lofex%debug
    write(lupri,*) 'ricc2_minAObatch',  DECinfo%ricc2_minAObatch
    write(lupri,*) 'ricc2_minMObatch',  DECinfo%ricc2_minMObatch

    write(lupri,*) 'doDEC ', DECitem%doDEC
    write(lupri,*) 'DECCO ', DECitem%DECCO
    write(lupri,*) 'DECNP ', DECitem%DECNP
    write(lupri,*) 'frozencore ', DECitem%frozencore
    write(lupri,*) 'full_molecular_cc ', DECitem%full_molecular_cc
    write(lupri,*) 'use_canonical ', DECitem%use_canonical
    write(lupri,*) 'simulate_full ', DECitem%simulate_full
    write(lupri,*) 'simulate_natoms ', DECitem%simulate_natoms
    write(lupri,*) 'InclFullMolecule ', DECitem%InclFullMolecule
    write(lupri,*) 'cc_models ', DECitem%cc_models
    write(lupri,*) 'ccModel ', DECitem%ccModel
    write(lupri,*) 'use_singles ', DECitem%use_singles
    write(lupri,*) 'HFrestart ', DECitem%HFrestart
    write(lupri,*) 'DECrestart ', DECitem%HFrestart
    write(lupri,*) 'TimeBackup ', DECitem%TimeBackup
    write(lupri,*) 'only_generate_DECorbs ', DECitem%only_generate_DECorbs
    write(lupri,*) 'IntegralThreshold ', DECitem%IntegralThreshold
    write(lupri,*) 'memory ', DECitem%memory
    write(lupri,*) 'memory_defined ', DECitem%memory_defined
    write(lupri,*) 'fullmolecule_memory ', DECitem%fullmolecule_memory
    write(lupri,*) 'array4OnFile ', DECitem%array4OnFile
    write(lupri,*) 'array4OnFile_specified ', DECitem%array4OnFile_specified
    write(lupri,*) 'SinglesPolari ', DECitem%SinglesPolari
    write(lupri,*) 'singlesthr ', DECitem%singlesthr
    write(lupri,*) 'convert64to32 ', DECitem%convert64to32
    write(lupri,*) 'convert32to64 ', DECitem%convert32to64
    write(lupri,*) 'CCSDnosaferun ', DECitem%CCSDnosaferun
    write(lupri,*) 'solver_par ', DECitem%solver_par
    write(lupri,*) 'force_scheme ', DECitem%force_scheme
    write(lupri,*) 'dyn_load ', DECitem%dyn_load
    write(lupri,*) 'CCSDno_restart ', DECitem%CCSDno_restart
    write(lupri,*) 'CCSDpreventcanonical ', DECitem%CCSDpreventcanonical
    write(lupri,*) 'CRASHCALC            ', DECitem%CRASHCALC
    write(lupri,*) 'CRASHESTI            ', DECitem%CRASHESTI
    write(lupri,*) 'cc_driver_debug ', DECitem%cc_driver_debug
    write(lupri,*) 'use_bg_buffer ', DECitem%use_bg_buffer
    write(lupri,*) 'en_mem ', DECitem%en_mem
    write(lupri,*) 'precondition_with_full ', DECitem%precondition_with_full
    write(lupri,*) 'ccsd_expl ', DECitem%ccsd_expl
    write(lupri,*) 'ccMaxIter ', DECitem%ccMaxIter
    write(lupri,*) 'ccMaxDIIS ', DECitem%ccMaxDIIS
    write(lupri,*) 'ccConvergenceThreshold ', DECitem%ccConvergenceThreshold
    write(lupri,*) 'CCthrSpecified ', DECitem%CCthrSpecified
    write(lupri,*) 'use_preconditioner ', DECitem%use_preconditioner
    write(lupri,*) 'use_preconditioner_in_b ', DECitem%use_preconditioner_in_b
    write(lupri,*) 'use_crop ', DECitem%use_crop
    write(lupri,*) 'F12 ', DECitem%F12
    write(lupri,*) 'RIF12 ', DECitem%RIF12
    write(lupri,*) 'CCSD[F12]', Decinfo%IterF12A
    write(lupri,*) 'F12DEBUG ', DECitem%F12DEBUG
    write(lupri,*) 'F12singles ', DECinfo%F12singles
    write(lupri,*) 'F12fragopt ', DECitem%F12fragopt
    write(lupri,*) 'F12CCOUPLING',DECinfo%F12Ccoupling
    write(lupri,*) 'mpisplit ', DECitem%mpisplit
    write(lupri,*) 'rimpisplit ', DECitem%rimpisplit
    write(lupri,*) 'MPIgroupsize ', DECitem%MPIgroupsize
    write(lupri,*) 'manual_batchsizes ', DECitem%manual_batchsizes
    write(lupri,*) 'ccsdAbatch,ccsdGbatch ', DECitem%ccsdAbatch,DECitem%ccsdGbatch
    write(lupri,*) 'hack ', DECitem%hack
    write(lupri,*) 'hack2 ', DECitem%hack2
    write(lupri,*) 'SkipReadIn ', DECitem%SkipReadIn
    write(lupri,*) 'check_lcm_orbitals ', DECitem%check_lcm_orbitals
    write(lupri,*) 'check_Occ_SubSystemLocality ', DECitem%check_Occ_SubSystemLocality
    write(lupri,*) 'force_Occ_SubSystemLocality ', DECitem%force_Occ_SubSystemLocality
    write(lupri,*) 'PL ', DECitem%PL
    write(lupri,*) 'MemDebugPrint ', DECitem%MemDebugPrint
    write(lupri,*) 'SkipFull ', DECitem%SkipFull
    write(lupri,*) 'output ', DECitem%output
    write(lupri,*) 'AbsorbHatoms ', DECitem%AbsorbHatoms
    write(lupri,*) 'simple_orbital_threshold ', DECitem%simple_orbital_threshold
    write(lupri,*) 'PurifyMOs ', DECitem%PurifyMOs
    write(lupri,*) 'FragAdapt ', DECitem%FragAdapt
    write(lupri,*) 'mulliken ', DECitem%mulliken
    write(lupri,*) 'FOT ', DECitem%FOT
    write(lupri,*) 'MaxIter ', DECitem%MaxIter
    write(lupri,*) 'FOTlevel ', DECitem%FOTlevel
    write(lupri,*) 'Frag_Exp_Scheme ', DECitem%Frag_Exp_Scheme
    write(lupri,*) 'Frag_RedOcc_Scheme ', DECitem%Frag_RedOcc_Scheme
    write(lupri,*) 'Frag_RedVir_Scheme ', DECitem%Frag_RedVir_Scheme
    write(lupri,*) 'Frag_Init_Size ', DECitem%Frag_Init_Size
    write(lupri,*) 'Frag_Exp_Size ', DECitem%Frag_Exp_Size
    write(lupri,*) 'Frag_Red1_thr ', DECinfo%frag_red1_thr
    write(lupri,*) 'Frag_Red2_thr ', DECinfo%frag_red2_thr
    write(lupri,*) 'Frag_Red_Occ ', DECinfo%frag_red_occ
    write(lupri,*) 'Frag_Red_Virt ', DECinfo%frag_red_virt
    write(lupri,*) 'fragopt_exp_model ', DECitem%fragopt_exp_model
    write(lupri,*) 'fragopt_red_model ', DECitem%fragopt_red_model
    write(lupri,*) 'NoOccReduction ', DECinfo%NoOccReduction
    write(lupri,*) 'NoVirReduction ', DECinfo%NoVirReduction
    write(lupri,*) 'No_Pairs ', DECitem%no_pairs
    write(lupri,*) 'pair_distance_threshold ', DECitem%pair_distance_threshold
    write(lupri,*) 'PairMinDist ', DECitem%PairMinDist
    write(lupri,*) 'CheckPairs ', DECitem%CheckPairs
    write(lupri,*) 'pairFOthr ', DECitem%pairFOthr
    write(lupri,*) 'PairEstimate ', DECitem%PairEstimate
    write(lupri,*) 'OnlyPairEstimate ', DECitem%OnlyPairEstimate
    write(lupri,*) 'first_order ', DECitem%first_order
    write(lupri,*) 'density ', DECitem%density
    write(lupri,*) 'unrelaxed ', DECitem%unrelaxed
    write(lupri,*) 'gradient ', DECitem%gradient
    write(lupri,*) 'kappa_use_preconditioner ', DECitem%kappa_use_preconditioner
    write(lupri,*) 'kappa_use_preconditioner_in_b ', DECitem%kappa_use_preconditioner_in_b
    write(lupri,*) 'kappaMaxDIIS ', DECitem%kappaMaxDIIS
    write(lupri,*) 'kappaMaxIter ', DECitem%kappaMaxIter
    write(lupri,*) 'kappa_driver_debug ', DECitem%kappa_driver_debug
    write(lupri,*) 'kappaTHR ', DECitem%kappaTHR
    write(lupri,*) 'ncalc ', DECitem%ncalc
    write(lupri,*) 'EerrFactor ', DECitem%EerrFactor
    write(lupri,*) 'EerrOLD ', DECitem%EerrOLD
    write(lupri,*) 'lindep ', DECitem%lindep
    write(lupri,*) 'lindepthr ', DECitem%lindepthr

    if(DECitem%MultiLayer) then
      write(lupri,*) 'Multilayer DEC Settings'
      write(lupri,*) 'ccmodel_high', DECitem%ccmodel_high
      write(lupri,*) 'ccmodel_low', DECitem%ccmodel_low
      write(lupri,*) 'mpisplit_high', DECitem%MPIsplit_high
      write(lupri,*) 'mpisplit_low', DECitem%MPIsplit_low
      write(lupri,*) 'use_singles_high', DECitem%use_singles_high
      write(lupri,*) 'use_singles_low', DECitem%use_singles_low
      write(lupri,*) 'solver_par_low', DECitem%solver_par_low
      write(lupri,*) 'solver_par_high', DECitem%solver_par_high
    endif

  end subroutine DEC_settings_print



  !> \brief Set FOTs to (possibly) be used for geometry optimization,
  !> --> sets DECinfo%GeoFOTs such that
  !> DECinfo%GeoFOTs(1) = initial FOT
  !> DECinfo%GeoFOTs(2) = (initial FOT)/10
  !> DECinfo%GeoFOTs(3) = (initial FOT)/100
  !> etc.
  !> \author Kasper Kristensen
  !> \date November 2012
  subroutine set_geoopt_FOTs(FOT)
    implicit none
    !> Initial FOT
    real(realk),intent(in) :: FOT
    integer :: i

    ! Initial FOT level is 1
    DECinfo%FOTlevel = 1

    DECinfo%GeoFOTs(1) = FOT
    do i=2,nFOTs
       DECinfo%GeoFOTs(i) = DECinfo%GeoFOTs(i-1)*0.1_realk
    end do

  end subroutine set_geoopt_FOTs

  subroutine free_decinfo()
     implicit none
     if(associated(DECinfo%frag_job_nr))call mem_dealloc(DECinfo%frag_job_nr)
   end subroutine free_decinfo

  !> MODIFY FOR NEW MODEL
  !> \brief For a given model input (e.g. .MP2 or .CCSD) find model number associated with input.
  !> \author Kasper Kristensen
  !> \date November 2013
  subroutine find_model_number_from_input(myword,modelnumber)
    implicit none
    !> Word read from input
    character(len=80),intent(in) :: myword
    !> Model number corresponding to input (see MODEL_* in dec_typedef.F90)
    integer,intent(inout) :: modelnumber

    SELECT CASE(MYWORD)

    case('.MP2');     modelnumber = MODEL_MP2
    case('.CC2');     modelnumber = MODEL_CC2
    case('.CCS','.RICCS','.CIS','.RICIS');     modelnumber = MODEL_CCS
    case('.CPSD2','.CIS(D)'); modelnumber = MODEL_CPSD2
    case('.CPSD3');   modelnumber = MODEL_CPSD3
    case('.RICC2');   modelnumber = MODEL_RICC2
    case('.CCSD');    modelnumber = MODEL_CCSD
    case('.CCD');     modelnumber = MODEL_CCSD  ! effectively use CCSD where singles amplitudes are zeroed
    case('.CCSD(T)'); modelnumber = MODEL_CCSDpT
    case('.RPA');     modelnumber = MODEL_RPA
    case('.SOSEX');   modelnumber = MODEL_SOSEX
    case('.RIMP2');   modelnumber = MODEL_RIMP2
    case('.SOSRIMP2');   modelnumber = MODEL_SOSRIMP2
    case('.LSTHCRIMP2'); modelnumber = MODEL_LSTHCRIMP2
    case('.MP3');     modelnumber = MODEL_MP3
    case('.RIMP3');     modelnumber = MODEL_RIMP3
    case default
       print *, 'Model not found: ', myword
       write(DECinfo%output,*)'Model not found: ', myword
       write(DECinfo%output,*)'Models supported are:'
       write(DECinfo%output,*)'.MP2'
       write(DECinfo%output,*)'.CC2'
       write(DECinfo%output,*)'.CCS'
       write(DECinfo%output,*)'.RICCS'
       write(DECinfo%output,*)'.CIS'
       write(DECinfo%output,*)'.RICIS'
       write(DECinfo%output,*)'.CIS(D)'
       write(DECinfo%output,*)'.CPSD2'
       write(DECinfo%output,*)'.CPSD3'
       write(DECinfo%output,*)'.RICC2'
       write(DECinfo%output,*)'.CCSD'
       write(DECinfo%output,*)'.CCD'
       write(DECinfo%output,*)'.CCSD(T)'
       write(DECinfo%output,*)'.RPA'
       write(DECinfo%output,*)'.SOSEX'
       write(DECinfo%output,*)'.RIMP2'
       write(DECinfo%output,*)'.LS-THC-RIMP2'       
       write(DECinfo%output,*)'.MP3'       
       write(DECinfo%output,*)'.RIMP3'       
       call lsquit('Requested model not found!',-1)
    end SELECT

  end subroutine find_model_number_from_input

  !> \brief Find which orbital list should be used in lofex based on input
  !> \author Pablo Baudin
  !> \date Feb. 2016
  subroutine find_lofex_list_from_input(myword,listnumber)
    implicit none
    !> Word read from input
    character(len=80),intent(in) :: myword
    !> Model number corresponding to input (see MODEL_* in dec_typedef.F90)
    integer,intent(inout) :: listnumber

    SELECT CASE(MYWORD)

    case('OVERLAP');     listnumber = 1
    case('DISTANCE');    listnumber = 2
    case('LOWDIST1');    listnumber = 3
    case('LOWDIST2');    listnumber = 4
    case('ATOMIC_EXTENT');    listnumber = 5
    case('CCSHACK');    listnumber = 6
    case default
       print *, 'LoFEx list not found: ', myword
       write(DECinfo%output,*)'LoFEx list not found: ', myword
       write(DECinfo%output,*)'Supported list are:'
       write(DECinfo%output,*)'OVERLAP'
       write(DECinfo%output,*)'DISTANCE'
       write(DECinfo%output,*)'LOWDIST1'
       write(DECinfo%output,*)'LOWDIST2'
       write(DECinfo%output,*)'ATOMIC_EXTENT'
       write(DECinfo%output,*)'CCSHACK'
       call lsquit('Requested LoFEx list not found!',-1)
    end SELECT

  end subroutine find_lofex_list_from_input

end MODULE DEC_settings_mod
