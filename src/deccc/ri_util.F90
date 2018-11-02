!> @file
!> Resolution of the identity (density-fitting) tools
!> \ author Thomas Kjaergaard

module ri_util_module

#ifdef VAR_MPI
  use infpar_module
  use lsmpi_typeParam
  use lsmpi_type
  use lsmpi_Bcast
  use lsmpi_ReductionMod
#endif
  use precision
  use lstiming!, only: lstimer
  use lapackMod
  use lowdin_module
  use screen_mod!, only: DECscreenITEM
  use dec_typedef_module
  use typedeftype!, only: Lsitem,lssetting
  use BUILDAOBATCH!,only:build_batchesofaos,determine_maxbatchorbitalsize,&
 !      & determine_MaxOrbitals
  use typedef!, only: typedef_free_setting,copy_setting
  use memory_handling
  use screen_mod!,only: free_decscreen, DECSCREENITEM
  use lsparameters
  use IntegralInterfaceMod!, only: II_getBatchOrbitalInfo
  use IntegralInterfaceDEC!, only: II_precalc_DECScreenMat,&
!       & II_getBatchOrbitalScreen, II_GET_DECPACKED4CENTER_J_ERI
  use IntegralInterfaceModuleDF
  use iso_c_binding
  use background_buffer_module
  use molecule_typetype
#ifdef VAR_OPENACC
  use openacc
#endif
#if defined(VAR_CUDA) || defined(VAR_OPENACC)
  use gpu_interfaces
#endif
  use BlockDGEMMWrapper_module

  ! DEC DEPENDENCIES (within deccc directory)
  ! *****************************************
  use dec_fragment_utils
  
  real(realk),parameter :: MemProcentBG=0.90E0_realk
  real(realk),parameter :: MemProcentSTD=0.75E0_realk
  real(realk),parameter :: MemProcentSTD2=0.60E0_realk

  private
  public :: Build_CalphaMO2,BuildnAuxMPIUsedRI,BuildnAuxMPIUsedRIinfo,&
       & Build_RobustERImatU, Build_RIMP2grad, BuilDUmatTmpRIF12,&
       & Build_3CenterERI, Get_InverseCholeskyFactor, get_batch_of_Calpha_MO, &
       & SetBatchInfo, II_GET_3CenterInt, get_nShells_in_full, &
       & lowdin_diag_S_minus_sqrt, nba_3centereri, applydecomptoalphacd

contains
!This should be called by master and slaves, and be aware Calpha is allocated inside and shared among nodes! 
subroutine Build_CalphaMO2(myLSitem,master,nbasis1,nbasis2,nbasisAux,LUPRI,FORCEPRINT,&
     & CollaborateWithSlaves,Cvirt,nvirt,Cocc,nocc,mynum,numnodes,Calpha,&
     & NBA,AlphaBetaDecomp,AlphaBetaDecompCreate,intspec,use_bg_buf,&
     & TensorTiling3C,noMOtransVirt,cublas_handleIN)
  implicit none
!> cublas handle   
  type(c_ptr),optional :: cublas_handleIN
!> The LSitem that contains info about Basis, Molecule, etc. 
  type(lsitem), intent(inout) :: mylsitem
!> is this the master rank?
  logical,intent(in) :: master
!> The 1. dimension of the transformation matrices Cvirt(nbasis1,nvirt)
  integer,intent(in) :: nbasis1
!> The 1. dimension of the transformation matrices Cocc(nbasis2,nocc)
  integer,intent(in) :: nbasis2
!> Total number of auxiliary basis functions
  integer,intent(in) :: nbasisAux
!> The logical unit number for printing 
  integer,intent(in) :: LUPRI
!> Should the timings be printed ? 
  logical,intent(in) :: FORCEPRINT
!> are the local slaves ? 
  logical,intent(in) :: CollaborateWithSlaves
!> Does not perform the transformation with Cvirt(nbasis1,nvirt) so Calpha(nba,nbasis1,nocc) 
  !please use a dummy variable Cvirt(nbasis1,nvirt) with nvirt=nbasis1
  logical,intent(in) :: noMOtransVirt
!> The transformation matrices
  real(realk),intent(in) :: Cvirt(nbasis1,nvirt),Cocc(nbasis2,nocc)
!> The 2. dimensions of the transformation matrices Cvirt(nbasis1,nvirt)
  integer,intent(in) :: nvirt
!> The 2. dimensions of the transformation matrices Cocc(nbasis2,nocc)
  integer,intent(in) :: nocc
!> The rank of the process (Master and Slaves all call this subroutine)
  integer,intent(in) :: mynum
!> The number of nodes in the communicator 
  integer,intent(in) :: numnodes
!> The output matrix Calpha(NBA,nvirt,nocc) WARNING this will allocated in this routine
  real(realk),pointer :: Calpha(:)
!> The 1. dim of the array Calpha(NBA,nvirt,nocc) (intent OUT) roughly NBA=nbasisAux/numnodes
  integer,intent(inout) :: NBA
!> The decompositon matrix (P|Q)^(-1/2)
  real(realk),intent(inout) :: AlphaBetaDecomp(nbasisAux,nbasisAux)
!> Should the decompositon matrix be computed (or is it provided as input)
  logical,intent(in) :: AlphaBetaDecompCreate
!> AO int spec usually ('D','R','R','C','C') = (Aux,nbasis,nbasis) using Coulomb operator for Decomp and Int
  character,intent(in) :: intspec(5) 
!> Use background buffer ? 
  logical,intent(in) :: use_bg_buf
!> Use Patricks Tensor tiling for C(tile(alpha),nvirt,nocc)? Default=FALSE
  logical,intent(in) :: TensorTiling3C
  ! local variables
  integer,pointer :: IndexToGlobal(:,:)
  real(realk),pointer :: AlphaBeta(:,:)
  real(realk),pointer :: TMPAlphaBetaDecomp(:,:),AlphaCD3(:),NBAR(:,:)
  real(realk),pointer :: AlphaCD5(:),Calpha2(:),CalphaNAF(:)
  real(realk),pointer :: W(:,:),Wprime(:,:),NBARTMP(:,:)
  real(realk) :: TS3,TE3,MemInGBCollected,MemInGBCollected2,TS,TE
  real(realk) :: MemForFullAOINT,MemForFullMOINT,maxsize,MemForPartialMOINT
  real(realk) :: TS4,TE4
  TYPE(MoleculeInfo),pointer      :: molecule1,molecule2,molecule3,molecule4
  integer(kind=long)    :: nSize,n8,nbasisAux8,SaveMaxMemoryUsage
  integer(kind=ls_mpik) :: node 
  integer :: MaxNaux,M,N,K,ndimMax1,nbasisAuxMPI2(numnodes),MynbasisAuxMPI2
  integer :: nthreads,PerformReduction,Oper,nAuxMPI(numnodes),MaxnAuxMPI,I
  integer :: J,offset,offset2,inode,nbuf1,nbuf2,nbuf3,dim1,MinAuxBatch,ndimMax2
  integer :: GindexToLocal(nbasisAux),nbasisAuxMPI3(numnodes),NREDLOC,NRED
  integer :: MetricOper,AuxDimUsedInAOcode,dummyjob
  real(realk) :: epsilon,MaxMemoryUsageGB,MemoryEstimateGB
  logical :: noOMP,noOMPsave,ForcePrint2
#ifdef VAR_OMP
  integer, external :: OMP_GET_MAX_THREADS
#endif
  CALL LSTIMER('START ',TS,TE,LUPRI,ForcePrint)
!  CALL LSTIMER('START ',TS3,TE3,LUPRI,ForcePrint)
  noOMP = mylsitem%setting%scheme%noOMP  
  nbasisAux8 = nbasisAux   
  epsilon = DECinfo%NAFthreshold 
  IF(use_bg_buf.AND.DECinfo%NAF)call lsquit('bg_buf and NAF combi not tested',-1)
  IF(DECinfo%PL.GT.2)THEN
   IF(DECinfo%NAF)THEN
    WRITE(DECinfo%output,*)'Use Natural Auxiliary Functions (NAF) with Threshold = ',&
         & epsilon
   ENDIF
  ENDIF
  PerformReduction = -1 !Initialization.
  !PerformReduction=0 means No Reduction
  !PerformReduction=X means Perform Reduction

  NBA = 0
  MynbasisAuxMPI2 = 0 
  IF(use_bg_buf)THEN
     maxsize = mem_get_bg_buf_free()*8.0E-9_realk*MemProcentBG
  ELSE
     call get_currently_available_memory(MemInGBCollected)
     maxsize = MemInGBCollected*MemProcentSTD
  ENDIF

  !Test to see if there is enough memory 
  !It is assumed that you can have 3*(nbasisAux/numnodes,nvirt,nocc) + nbasisAux*nbasisAux  in memory 
  IF(CollaborateWithSlaves)then 
     !Calpha, AlphaCD3 and AlphaCD5
     MemoryEstimateGB = (3*nbasisAux/numnodes*nvirt*nocc + nbasisAux*nbasisAux)*8.0E-9_realk  
  ELSE
     !Calpha, AlphaCD3
     MemoryEstimateGB = (2*nbasisAux/numnodes*nvirt*nocc + nbasisAux*nbasisAux)*8.0E-9_realk  
  ENDIF
  IF(MemoryEstimateGB.GT.maxsize)THEN
     WRITE(DECinfo%output,*)'RIUTIL: Memory Error: Not enough memory to hold (alpha|CD), 2*(alpha|beta) and Calpha in PDM'
     print*,'RIUTIL: Memory Error: Not enough memory to hold (alpha|CD), (alpha|beta) and Calpha in PDM'
     print*,'RIUTIL: Memory Error: Required Memory :',MemoryEstimateGB,' GB'
     print*,'RIUTIL: Memory Error: Available Memory:',maxsize,' GB'
     print*,'RIUTIL: Add more nodes or increase memory '
     call lsquit('Memory Error: not enough memory to hold (alpha|CD), (alpha|beta) and Calpha in PDM',-1)
  ENDIF

  call GetOperatorFromCharacter(MetricOper,intspec(5),mylsitem%Setting)

  IF(DECinfo%FullAuxAtomicExtent)THEN
     molecule1 => mylsitem%SETTING%MOLECULE(1)%p
     mylsitem%SETTING%MOLECULE(1)%p => mylsitem%INPUT%AUXMOLECULE
  ENDIF
  call determine_maxBatchOrbitalsize(DECinfo%output,&
       & Mylsitem%setting,MinAuxBatch,intspec(1))
  IF(DECinfo%FullAuxAtomicExtent)THEN
     mylsitem%SETTING%MOLECULE(1)%p => molecule1
  ENDIF

#ifdef VAR_OMP     
  !$OMP PARALLEL SHARED(nthreads)  
  !$OMP MASTER
  nthreads = OMP_GET_MAX_THREADS()
  !$OMP END MASTER
  !$OMP END PARALLEL
#else
  nthreads = 1
#endif

  IF(master)THEN
     !Memory requirement to have the full MO integral in memory 
     IF(DECinfo%RIMP2ForcePDMCalpha)THEN
        !Force use of Bcast scheme - used when full MO cannot fit in memory       
        PerformReduction = 0 !Perform Bcast scheme
     ELSE
        !Memory accounting for Reduction of full MO integral alphaCD(nbasisAux*nvirt*nocc): 
        !allocate TMPAlphaBetaDecomp(MynbasisAuxMPI2,nbasisAux) NOT allocated in BG buffer
        !BG  : allocate Calpha(nbasisAux*nvirt*nocc) 
        !noBG: allocate Calpha(MynbasisAux*nvirt*nocc) 
        !allocate alphaCD(nbasisAux*nvirt*nocc)
        !allocate AO to MO tmp (MinAuxBatch*nthreads*(nbasis1*nocc+nbasis1*nbasis2))
        !Assuming internal AO to MO transform using MaxNaux = MinAuxBatch
        IF(use_bg_buf)THEN
           !only looking at the memory allocated in BG buffer 
           MemForFullMOINT = (2*nbasisAux*nvirt*nocc+MinAuxBatch*nthreads*&
                & (nbasis1*nocc+nbasis1*nbasis2))*8.0E-9_realk &
                & + (nbasisAux/numnodes+1)*nocc*nvirt*8.0E-9_realk        
        ELSE
           MemForFullMOINT = (2*nbasisAux*nvirt*nocc+nbasisAux*nvirt*nocc/(numnodes+2)&
                & +MinAuxBatch*nthreads*(nbasis1*nocc+nbasis1*nbasis2)&
                & +nbasis1*nvirt+nbasis2*nocc+nbasisAux*nbasisAux)*8.0E-9_realk 
        ENDIF
        IF(MemForFullMOINT.GE.maxsize)THEN
           !Full MO cannot fit in memory       
           print*,'MemForFullMOINT',MemForFullMOINT
           print*,'maxsize',maxsize
           print*,'MemForFullMOINT.GE.maxsize',MemForFullMOINT.GE.maxsize
           PerformReduction = 0 !Perform Bcast scheme
           IF(numnodes.LT.2)THEN
              call lsquit('Not enough memory to store Calpha(NBA,nvirt,nocc) increase memory or numnodes',-1)
           ENDiF
        ELSE
           PerformReduction = 1
        ENDIF
     ENDIF
  ENDIF
#ifdef VAR_MPI
  call time_start_phase( PHASE_IDLE )
  call lsmpi_barrier(infpar%lg_comm)
  call time_start_phase( PHASE_COMM )
  call ls_mpibcast(PerformReduction,infpar%master,infpar%lg_comm)  
  call time_start_phase( PHASE_WORK )
#endif
!  CALL LSTIMER('DF_Calpha:Init ',TS3,TE3,LUPRI,ForcePrint)
  !=====================================================================================
  ! Master Obtains (alpha|beta) ERI in Auxiliary Basis 
  !=====================================================================================

  IF(AlphaBetaDecompCreate)THEN
     IF(master)THEN
        IF(DECinfo%RIMP2_lowdin)THEN
           IF(use_bg_buf)THEN
              call mem_pseudo_alloc(AlphaBeta,nbasisAux8,nbasisAux8)
           ELSE
              call mem_alloc(AlphaBeta,nbasisAux,nbasisAux,'RIUTIL:AlphaBeta')
           ENDIF
        ENDIF
        IF(DECinfo%FullAuxAtomicExtent)THEN
           molecule1 => mylsitem%SETTING%MOLECULE(1)%p
           molecule2 => mylsitem%SETTING%MOLECULE(2)%p
           molecule3 => mylsitem%SETTING%MOLECULE(3)%p
           molecule4 => mylsitem%SETTING%MOLECULE(4)%p
           mylsitem%SETTING%MOLECULE(1)%p => mylsitem%INPUT%AUXMOLECULE
           mylsitem%SETTING%MOLECULE(2)%p => mylsitem%INPUT%AUXMOLECULE
           mylsitem%SETTING%MOLECULE(3)%p => mylsitem%INPUT%AUXMOLECULE
           mylsitem%SETTING%MOLECULE(4)%p => mylsitem%INPUT%AUXMOLECULE
        ENDIF
!        CALL LSTIMER('START ',TS4,TE4,LUPRI,ForcePrint)
        !master calls II_get_RI_AlphaBeta_2centerInt (slaves call lsmpi_getIntegrals_Slave)
        IF(DECinfo%RIMP2_lowdin)THEN
           call II_get_RI_AlphaBeta_2centerInt(DECinfo%output,DECinfo%output,&
                & AlphaBeta,mylsitem%setting,nbasisAux,MetricOper)
        ELSE
           call II_get_RI_AlphaBeta_2centerInt(DECinfo%output,DECinfo%output,&
                & AlphaBetaDecomp,mylsitem%setting,nbasisAux,MetricOper)
        ENDIF
!        CALL LSTIMER('DF_Calpha:AlphaBeta',TS4,TE4,LUPRI,ForcePrint)
        IF(DECinfo%FullAuxAtomicExtent)THEN
           mylsitem%SETTING%MOLECULE(1)%p => molecule1
           mylsitem%SETTING%MOLECULE(2)%p => molecule2
           mylsitem%SETTING%MOLECULE(3)%p => molecule3
           mylsitem%SETTING%MOLECULE(4)%p => molecule4
        ENDIF
        ! Create the inverse square root AlphaBeta = (alpha|beta)^(-1/2)
        ! Warning the inverse is not unique so in order to make sure all slaves have the same
        ! inverse matrix we calculate it on the master a BCAST to slaves
        IF(DECinfo%RIMP2_lowdin)THEN
           call lowdin_diag_S_minus_sqrt(nbasisAux,AlphaBeta,AlphaBetaDecomp,lupri)
           IF(use_bg_buf)THEN
              call mem_pseudo_dealloc(AlphaBeta)
           ELSE
              call mem_dealloc(AlphaBeta)
           ENDIF
        ELSE
           call Get_InverseCholeskyFactor(nbasisAux,AlphaBetaDecomp,lupri)
        ENDIF
!        CALL LSTIMER('DF_Calpha:AlphaBetaDecomp',TS4,TE4,LUPRI,ForcePrint)
#ifdef VAR_MPI
     ELSE
        !Slaves call the lsmpi_getIntegrals_Slave to participate in the 
        !construction of the (alpha|beta)
        call time_start_phase(PHASE_IDLE)
        call ls_mpibcast(dummyjob,infpar%master,infpar%lg_comm)
        IF(dummyjob.NE.LSGETINT)THEN
           call lsquit('MPI error in II_get_RI_AlphaBeta_2CenterInt',-1)
        ENDIF
        call time_start_phase(PHASE_WORK)
        call lsmpi_getIntegrals_Slave(infpar%lg_comm)
#endif
     ENDIF
#ifdef VAR_MPI
     call time_start_phase( PHASE_IDLE )
     call lsmpi_barrier(infpar%lg_comm)
     call time_start_phase( PHASE_COMM )
     call ls_mpibcast(AlphaBetaDecomp,nbasisAux,nbasisAux,infpar%master,infpar%lg_comm)
     call time_start_phase(PHASE_WORK)   
#endif
  ENDIF
!  CALL LSTIMER('DF_Calpha:AlphaBeta',TS3,TE3,LUPRI,ForcePrint)
  call GetOperatorFromCharacter(Oper,intspec(4),mylsitem%Setting)

  !==================================================================
  ! Determine:  
  ! nbasisAuxMPI2 is the dimension of the Aux basis for each node
  ! used in Calpha(nbasisAuxMPI2,nvirt,nocc) 
  ! NOT to be confused with nAuxMPI which is the Aux basis for each node
  ! used in the 3 center integral (alpha|nvirt,nocc)
  ! also make TMPAlphaBetaDecomp(MynbasisAuxMPI2,nbasisAux) ready for DGEMM
  !==================================================================
  
  dim1 = nBasisAux
  noOMP = .FALSE.
  !Output the Aux dimensions for each node nAuxMPI of the Integral
  IF(DECinfo%FullAuxAtomicExtent)THEN
     molecule1 => mylsitem%SETTING%MOLECULE(1)%p
     mylsitem%SETTING%MOLECULE(1)%p => mylsitem%INPUT%AUXMOLECULE
  ENDIF

  call II_get_RI_AlphaCD_3CenterIntFullOnAllNNdim(mylsitem%setting,&
       & nAuxMPI,IndexToGlobal,numnodes,MaxnAuxMPI,intspec(1),&
       & GindexToLocal,nbasisAux)

  IF(DECinfo%FullAuxAtomicExtent)THEN
     mylsitem%SETTING%MOLECULE(1)%p => molecule1
  ENDIF

  IF(CollaborateWithSlaves.OR.DECinfo%RIMP2ForcePDMCalpha)then 
     IF(TensorTiling3C)THEN
        !Master get remainder 
        nbasisAuxMPI2(1) = nbasisAux/numnodes + MOD(nbasisAux,numnodes)
        do I=2,numnodes
           nbasisAuxMPI2(I) = nbasisAux/numnodes
        enddo
        MynbasisAuxMPI2 = nbasisAuxMPI2(mynum+1)
        call mem_alloc(TMPAlphaBetaDecomp,MynbasisAuxMPI2,nbasisAux,'RIUTIL:TMPAlphaBetaDecomp')
        call buildTMPAlphaBetaDecompTT(TMPAlphaBetaDecomp,AlphaBetaDecomp,&
             & MynbasisAuxMPI2,nbasisAux,mynum,numnodes)
     ELSE
        call BuildnAuxMPIUsedRI(nbasisAux,numnodes,nbasisAuxMPI2)
        ndimMax1 = nbasisAux/numnodes
        MynbasisAuxMPI2 = nbasisAuxMPI2(mynum+1)
        call mem_alloc(TMPAlphaBetaDecomp,MynbasisAuxMPI2,nbasisAux,'RIUTIL:TMPAlphaBetaDecomp')
        call buildTMPAlphaBetaDecomp(TMPAlphaBetaDecomp,AlphaBetaDecomp,&
             & MynbasisAuxMPI2,nbasisAux,mynum,ndimMax1,numnodes)
     ENDIF
     NBA = MynbasisAuxMPI2

     IF(use_bg_buf)THEN
        !allocate now because I need to allocate in order due to push pop mechanisme
        nsize = NBA*nvirt*nocc     
        call mem_pseudo_alloc(Calpha,nsize)
     ENDIF
     IF(PerformReduction.EQ.0)THEN 
        dim1 = nAuxMPI(mynum+1)    !DO NOT PERFORM REDUCTION each node have part of AlphaCD(nAuxMPI(mynum+1),nvirt,nocc)
        AuxDimUsedInAOcode = MaxnAuxMPI
     ELSE
        dim1 = nBasisAux           !Reduction all nodes have full AlphaCD allocated (partial filled in)
        AuxDimUsedInAOcode = dim1
     ENDIF

     !Determine internal or external AO to MO transform 
     IF(mylsitem%setting%scheme%ForceRIMP2memReduced)THEN 
        !Force Internal AO to MO transform 
        MaxNaux = MinAuxBatch + 1
     ELSE
        call DetermineMaxNauxRI(use_bg_buf,noOMP,dim1,AuxDimUsedInAOcode,nbasis1,nbasis2,&
             & nocc,nvirt,MinAuxBatch,numnodes,nAuxMPI,mynum,MaxNaux,nthreads)
        IF(noOMP)THEN
           noOMPsave= mylsitem%setting%scheme%noOMP
           mylsitem%setting%scheme%noOMP = .TRUE.
        ENDIF
     ENDIF
  ELSE
     NBA = nbasisAux
     AuxDimUsedInAOcode = nbasisAux
     nAuxMPI = nbasisAux
     !Serial Code
     IF(use_bg_buf)THEN
        !allocate now because I need to allocate in order due to push pop mechanisme
        nsize = NBA*nvirt*nocc     
        call mem_pseudo_alloc(Calpha,nsize)
     ENDIF
     !determine Internal or external AO to MO transform. 
     IF(mylsitem%setting%scheme%ForceRIMP2memReduced)THEN 
        !Force Internal AO to MO transform 
        MaxNaux = MinAuxBatch + 1
     ELSE
        call DetermineMaxNauxRI(use_bg_buf,noOMP,dim1,AuxDimUsedInAOcode,nbasis1,nbasis2,&
             & nocc,nvirt,MinAuxBatch,numnodes,nAuxMPI,mynum,MaxNaux,nthreads)
        IF(noOMP)THEN
           noOMPsave= mylsitem%setting%scheme%noOMP
           mylsitem%setting%scheme%noOMP = .TRUE.
        ENDIF
     ENDIF
  ENDIF

  IF(DECinfo%RIMP2_deactivateOpenMP)THEN
     noOMP = .TRUE.
     noOMPsave= mylsitem%setting%scheme%noOMP
     mylsitem%setting%scheme%noOMP = .TRUE.
     nthreads = 1                           
  ENDIF

  !=====================================================================================
  ! Obtain 3 center RI integrals (alpha,a,i) 
  !=====================================================================================
  
  IF(DECinfo%FullAuxAtomicExtent)THEN
     molecule1 => mylsitem%SETTING%MOLECULE(1)%p
     molecule2 => mylsitem%SETTING%MOLECULE(2)%p
     mylsitem%SETTING%MOLECULE(1)%p => mylsitem%INPUT%AUXMOLECULE
     mylsitem%SETTING%MOLECULE(2)%p => mylsitem%INPUT%AUXMOLECULE
  ENDIF
  IF(DECinfo%PL.GT.0.OR.DECinfo%MemDebugPrint)THEN
     IF(dim1.EQ.nbasisAux)THEN
        print*,'NEW (alpha|AI) CODE: Perform Reduction'
     ELSE
        print*,'NEW (alpha|AI) CODE: Perform BCAST Loop using:',dim1
     ENDIF
     IF(MaxNaux.LT.dim1)THEN
        print*,'NEW (alpha|AI) CODE: Internal AotoMO, ',MaxNaux,' out of ',dim1
     ELSE
        print*,'NEW (alpha|AI) CODE: external AotoMO'
     ENDIF
     print*,'NEW (alpha|AI) CODE: Number of Threads =',nthreads
  ENDIF

  !Output: AlphaCD3(dim1,nvirt,nocc) 
  IF(present(cublas_handleIN))THEN
     call II_get_RI_AlphaCD_3CenterIntFullOnAllNN(DECinfo%output,DECinfo%output,&
          & AlphaCD3,mylsitem%setting,nbasisAux,nbasis1,nbasis2,intspec(1:4),MaxNaux,&
          & nvirt,nocc,.TRUE.,Cvirt,Cocc,nthreads,dim1,GindexToLocal,DECinfo%PL,&
          & DECinfo%MemDebugPrint,noMOtransVirt,DECinfo%IntegralThreshold,use_bg_buf,&
          & cublas_handleIN)
  ELSE
     call II_get_RI_AlphaCD_3CenterIntFullOnAllNN(DECinfo%output,DECinfo%output,&
          & AlphaCD3,mylsitem%setting,nbasisAux,nbasis1,nbasis2,intspec(1:4),MaxNaux,&
          & nvirt,nocc,.TRUE.,Cvirt,Cocc,nthreads,dim1,GindexToLocal,DECinfo%PL,&
          & DECinfo%MemDebugPrint,noMOtransVirt,DECinfo%IntegralThreshold,use_bg_buf)
  ENDIF

  IF(DECinfo%FullAuxAtomicExtent)THEN
     mylsitem%SETTING%MOLECULE(1)%p => molecule1
     mylsitem%SETTING%MOLECULE(2)%p => molecule2
  ENDIF
  
  IF(noOMP)THEN
     mylsitem%setting%scheme%noOMP = noOMPsave  !restore default values
  ENDIF
!  CALL LSTIMER('DF_Calpha:3CenterInt',TS3,TE3,LUPRI,ForcePrint)

!  call sleep(mynum*10)
!  print*,'XXX AlphaCD3 dim1=',dim1,'mynum',mynum
!  call ls_output(AlphaCD3,1,dim1,1,4,dim1,nvirt*nocc,1,6)
  
#ifdef VAR_MPI
  IF(PerformReduction.NE.0)THEN
     !all nodes have filled in part of alphaCD3(nbasisAux,nvirt,nocc)
     call time_start_phase( PHASE_IDLE )
     call lsmpi_barrier(infpar%lg_comm)
     call time_start_phase( PHASE_COMM )
     n8 = nbasisAux*nvirt*nocc
     call lsmpi_allreduce(alphaCD3,n8,infpar%lg_comm)
     call time_start_phase( PHASE_WORK )
!     CALL LSTIMER('DF_Calpha:ALReduce',TS3,TE3,LUPRI,ForcePrint)
  ENDIF
#endif
  IF(PerformReduction.NE.0)THEN
     IF(DECinfo%NAF)THEN
        ForcePrint2 = .TRUE.
        CALL LSTIMER('START',TS3,TE3,LUPRI,ForcePrint2)
        
        ! Natural Auxiliary Functions 
        
        IF(CollaborateWithSlaves)then 
           call mem_dealloc(TMPAlphaBetaDecomp)
        ENDIF
        call mem_alloc(Wprime,nbasisAux,nbasisAux,'RIUTIL:Wprime')
#ifdef VAR_MPI
        call RIMP2_buildWprimeFromAlphaCD(AlphaCD3,nbasisAux,nocc,&
             & nvirt,Wprime,mynum,numnodes)
        CALL LSTIMER('RIMP2_buildWprimeFromAlphaCD',TS3,TE3,LUPRI,ForcePrint2)
        !Reduction of Wprime
        call time_start_phase( PHASE_IDLE )
        call lsmpi_barrier(infpar%lg_comm)
        call time_start_phase( PHASE_COMM )
        call lsmpi_reduction(Wprime,nbasisAux,nbasisAux,infpar%master,infpar%lg_comm)
        call time_start_phase( PHASE_WORK )
#else
        call dgemm('N','T',nbasisAux,nbasisAux,nocc*nvirt,1.0E0_realk,&
             & AlphaCD3,nbasisAux,AlphaCD3,nbasisAux,0.0E0_realk,Wprime,nbasisAux)
        CALL LSTIMER('RIMP2_buildWprimeFromAlphaCDnoMPI',TS3,TE3,LUPRI,ForcePrint2)
#endif
        IF(master)THEN
           call mem_alloc(W,nbasisAux,nbasisAux,'RIUTIL:W')
           call NAF_buildW(W,Wprime,AlphaBetaDecomp,nbasisAux)
           CALL LSTIMER('NAF_buildW',TS3,TE3,LUPRI,ForcePrint2)
           call NAF_SVD_W(W,Wprime,NBAR,nbasisAux,epsilon,NRED,numnodes) 
           CALL LSTIMER('NAF_SVD_W',TS3,TE3,LUPRI,ForcePrint2)
           IF(DECinfo%PL.GT.2)THEN
              WRITE(DECinfo%output,*)'NAF: Auxiliary functions         = ',nbasisAux
              WRITE(DECinfo%output,*)'NAF: Natural Auxiliary functions = ',NRED
           ENDIF
           call mem_dealloc(W)
        ENDIF
        call mem_dealloc(Wprime)
#ifdef VAR_MPI
        !BCAST OF NBAR
        call time_start_phase( PHASE_IDLE )
        call lsmpi_barrier(infpar%lg_comm)
        call time_start_phase( PHASE_COMM )
        call ls_mpibcast(NRED,infpar%master,infpar%lg_comm)
        nbuf1 = NRED
        nbuf2 = nbasisAux
        IF(.NOT.master)THEN
           call mem_alloc(NBAR,NRED,nbasisAux,'RIUTIL:NBAR')
        ENDIF
        call ls_mpibcast(NBAR,nbuf1,nbuf2,infpar%master,infpar%lg_comm)
        call time_start_phase( PHASE_WORK )
#endif
        ndimMax2 = NRED/numnodes
        do I=1,numnodes
           nbasisAuxMPI3(I) = ndimMax2
        enddo
        J=2 !not add to master
        do I=1,MOD(NRED,numnodes)
           nbasisAuxMPI3(J) = nbasisAuxMPI3(J) + 1
           J=J+1
        enddo
        NREDLOC = nbasisAuxMPI3(mynum+1)
        CALL LSTIMER('NRED_LOC',TS3,TE3,LUPRI,ForcePrint2)
        call mem_alloc(NBARTMP,NREDLOC,nbasisAux,'RIUTIL:NBARTMP')
        call buildNBARTMP(NBARTMP,NBAR,NREDLOC,NRED,nbasisAux,mynum,ndimMax2,numnodes)
        CALL LSTIMER('buildNBARTMP',TS3,TE3,LUPRI,ForcePrint2)
        call mem_dealloc(NBAR)
        call mem_alloc(W,NREDLOC,nbasisAux,'RIUTIL:W2') !used as TMP
        M =  NREDLOC         !rows of Output Matrix
        N =  nbasisAux       !columns of Output Matrix
        K =  nbasisAux       !summation dimension
        call dgemm('N','N',M,N,K,1.0E0_realk,NBARTMP,M,AlphaBetaDecomp,K,0.0E0_realk,W,M)
        call mem_dealloc(NBARTMP)
        M = NREDLOC          !rows of Output Matrix
        N = nvirt*nocc       !columns of Output Matrix
        K = nbasisAux        !summation dimension
        nsize = NREDLOC*nvirt*nocc
        IF(.NOT.use_bg_buf)THEN
           call mem_alloc(Calpha,nsize,'RIUTIL:Calpha')
        ENDIF
        call dgemm('N','N',M,N,K,1.0E0_realk,W,M,AlphaCD3,K,0.0E0_realk,Calpha,M)
        IF(use_bg_buf)THEN
           call mem_pseudo_dealloc(alphaCD3)
           !This looks weird but Calpha is currently pointing to the first 1:NBA*nvirt*nocc elements
           !of a "permanent" memory array. I only need the first 1:NREDLOC*nvirt*nocc elements
           !so I shrink the array dimension by deassociating (NOT deallocating) and reassociate
           call mem_pseudo_dealloc(Calpha)
           nsize = NREDLOC*nvirt*nocc
           call mem_pseudo_alloc(Calpha,nsize)
        ELSE
           call mem_dealloc(alphaCD3)
        ENDIF
        call mem_dealloc(W)
        NBA = NREDLOC
        CALL LSTIMER('FINALNBARTMP',TS3,TE3,LUPRI,ForcePrint2)
     ELSE
        ! NOT Natural Auxiliary Functions 

        ! Default: PerformReduction.NE.0 alphaCD3 have been reduced to all nodes
        IF(CollaborateWithSlaves)then 
           nsize = NBA*nvirt*(nocc*i8)
           IF(.NOT.use_bg_buf)THEN 
              call mem_alloc(Calpha,nsize,'RIUTIL:Calpha2')
           ENDIF
           !Calpha = TMPAlphaBetaDecomp(MynbasisAuxMPI,nbasisAux)
           M =  NBA              !rows of Output Matrix
           N =  nvirt*nocc       !columns of Output Matrix
           K =  nbasisAux        !summation dimension
           IF(present(cublas_handleIN))THEN
              call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,TMPAlphaBetaDecomp,&
                   & M,alphaCD3,K,0.0E0_realk,Calpha,M,cublas_handleIN)
           ELSE
              call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,TMPAlphaBetaDecomp,&
                   & M,alphaCD3,K,0.0E0_realk,Calpha,M)
           ENDIF
!           call dgemm('N','N',M,N,K,1.0E0_realk,TMPAlphaBetaDecomp,M,alphaCD3,K,0.0E0_realk,Calpha,M)
           call mem_dealloc(TMPAlphaBetaDecomp)
        ELSE !Serial version        
           nsize = nbasisAux*nvirt*nocc
           IF(.NOT.use_bg_buf)THEN
              call mem_alloc(Calpha,nsize,'RIUTIL:Calpha3')
           ENDIF
           M =  nbasisAux        !rows of Output Matrix
           N =  nvirt*nocc       !columns of Output Matrix
           K =  nbasisAux        !summation dimension
           IF(present(cublas_handleIN))THEN
              call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,AlphaBetaDecomp,&
                   & M,AlphaCD3,K,0.0E0_realk,Calpha,M,cublas_handleIN)
           ELSE
              call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,AlphaBetaDecomp,&
                   & M,AlphaCD3,K,0.0E0_realk,Calpha,M)
           ENDIF
           !call dgemm('N','N',M,N,K,1.0E0_realk,AlphaBetaDecomp,M,AlphaCD3,K,0.0E0_realk,Calpha,M)
        ENDIF
        IF(use_bg_buf)THEN
           call mem_pseudo_dealloc(alphaCD3)
        ELSE
           call mem_dealloc(alphaCD3)
        ENDIF
     ENDIF
     !  print*,'MY RIMP2 INTEGRAL AlphaCD2(1:nA,1:4) NEW VERSION MYNUM',MYNUM
     !  call ls_output(AlphaCD3,1,size(AlphaCD3,1),1,4,size(AlphaCD3,1),nvirt*nocc,1,6)
  ELSE
     !=====================================================================================
     ! MPI scheme:  Bcast Routine
     !=====================================================================================

!     print*,'NBA',NBA     
     IF(.NOT.use_bg_buf)THEN
        nsize = NBA*nvirt*(nocc*i8)
        call mem_alloc(Calpha,nsize,'RIUTIL:Calpha4')
     ENDIF
     call ls_dzero8(Calpha,nsize)
     IF(DECinfo%NAF)THEN
        nsize = nbasisAux*nbasisAux
        call mem_alloc(Wprime,nbasisAux,nbasisAux,'RIUTIL:Wprime2')
        call ls_dzero8(Wprime,nsize)
     ENDIF
     DO inode = 1,numnodes
        nbuf1 = nAuxMPI(inode)
        nbuf2 = nvirt
        nbuf3 = nocc
        IF(mynum.EQ.inode-1)THEN
#ifdef VAR_MPI
           call time_start_phase( PHASE_IDLE )
           call lsmpi_barrier(infpar%lg_comm)
           call time_start_phase( PHASE_COMM )
           node = mynum
           nsize = nbuf1*nbuf2*nbuf3
           call ls_mpibcast(AlphaCD3,nsize,node,infpar%lg_comm)
#endif
           call RIMP2_buildCalphaFromAlphaCD(nocc,nvirt,numnodes,&
                & nAuxMPI,IndexToGlobal,MaxnAuxMPI,AlphaCD3,nAuxMPI(inode),&
                & Calpha,NBA,TMPAlphaBetaDecomp,nbasisAux,inode)
           IF(DECinfo%NAF)THEN
              call RIMP2_buildWprimeFromAlphaCD1(nocc,nvirt,numnodes,&
                   & nAuxMPI,IndexToGlobal,MaxnAuxMPI,AlphaCD3,nAuxMPI(inode),&
                   & Wprime,nbasisAux,inode)              
           ENDIF
        ELSE
           node = inode-1
           !recieve
           nsize = nAuxMPI(inode)*nvirt*(nocc*i8)
           IF(use_bg_buf)THEN
              call mem_pseudo_alloc(AlphaCD5,nsize)
           ELSE
              call mem_alloc(AlphaCD5,nsize,'RIUTIL:AlphaCD5')
           ENDIF
#ifdef VAR_MPI
           call time_start_phase( PHASE_IDLE )
           call lsmpi_barrier(infpar%lg_comm)
           call time_start_phase( PHASE_COMM )
           nsize = nbuf1*nbuf2*nbuf3
           call ls_mpibcast(AlphaCD5,nsize,node,infpar%lg_comm)
           call time_start_phase( PHASE_WORK )
#endif
           call RIMP2_buildCalphaFromAlphaCD(nocc,nvirt,numnodes,&
                & nAuxMPI,IndexToGlobal,MaxnAuxMPI,AlphaCD5,nAuxMPI(inode),&
                & Calpha,NBA,TMPAlphaBetaDecomp,nbasisAux,inode)
           IF(DECinfo%NAF)THEN
              call RIMP2_buildWprimeFromAlphaCD2(nocc,nvirt,numnodes,&
                   & nAuxMPI,IndexToGlobal,MaxnAuxMPI,AlphaCD5,nAuxMPI(inode),&
                   & Wprime,nbasisAux,inode,AlphaCD3,nAuxMPI(mynum+1),mynum)
           ENDIF
           IF(use_bg_buf)THEN
              call mem_pseudo_dealloc(AlphaCD5)
           ELSE
              call mem_dealloc(AlphaCD5)
           ENDIF
        ENDIF
     ENDDO
     IF(use_bg_buf)THEN
        call mem_pseudo_dealloc(AlphaCD3)
     ELSE
        call mem_dealloc(AlphaCD3)
     ENDIF
!     CALL LSTIMER('DF_Calpha:Calpha',TS3,TE3,LUPRI,ForcePrint)
     IF(DECinfo%NAF)THEN
#ifdef VAR_MPI
        call time_start_phase( PHASE_IDLE )
        call lsmpi_barrier(infpar%lg_comm)
        call time_start_phase( PHASE_COMM )
        call lsmpi_reduction(Wprime,nbasisAux,nbasisAux,infpar%master,infpar%lg_comm)
        call time_start_phase( PHASE_WORK )
#endif
        IF(master)THEN
           call mem_alloc(W,nbasisAux,nbasisAux,'RIUTIL:WC')
           call NAF_buildW(W,Wprime,AlphaBetaDecomp,nbasisAux)           
           call NAF_SVD_W(W,Wprime,NBAR,nbasisAux,epsilon,NRED,numnodes) 
           IF(DECinfo%PL.GT.2)THEN
              WRITE(DECinfo%output,*)'NAF: Auxiliary functions         = ',nbasisAux
              WRITE(DECinfo%output,*)'NAF: Natural Auxiliary functions = ',NRED
           ENDIF
           call mem_dealloc(W)
        ENDIF
        call mem_dealloc(Wprime)
#ifdef VAR_MPI
        call time_start_phase( PHASE_IDLE )
        call lsmpi_barrier(infpar%lg_comm)
        call time_start_phase( PHASE_COMM )
        call ls_mpibcast(NRED,infpar%master,infpar%lg_comm)
        nbuf1 = NRED
        nbuf2 = nbasisAux
        IF(.NOT.master)THEN
           call mem_alloc(NBAR,NRED,nbasisAux,'RIUTIL:NBARC')
        ENDIF
        call ls_mpibcast(NBAR,nbuf1,nbuf2,infpar%master,infpar%lg_comm)
        call time_start_phase( PHASE_WORK )
#endif
        ndimMax2 = NRED/numnodes
        do I=1,numnodes
           nbasisAuxMPI3(I) = ndimMax2
        enddo
        J=2 !not add to master
        do I=1,MOD(NRED,numnodes)
           nbasisAuxMPI3(J) = nbasisAuxMPI3(J) + 1
           J=J+1
        enddo
        NREDLOC = nbasisAuxMPI3(mynum+1)
        nsize = NREDLOC*nvirt*nocc
        IF(.NOT.use_bg_buf)THEN
           call mem_alloc(CalphaNAF,nsize,'RIUTIL:CalphaNAF')
        ENDIF
        call ls_dzero8(CalphaNAF,nsize)
        call mem_alloc(NBARTMP,NREDLOC,nbasisAux,'RIUTIL:NBARTMPD')
        call buildNBARTMP(NBARTMP,NBAR,NREDLOC,NRED,nbasisAux,mynum,ndimMax2,numnodes)
        call mem_dealloc(NBAR)
        DO inode = 1,numnodes
           nbuf1 = nbasisAuxMPI2(inode) !dim1 of Calpha()
           nbuf2 = nvirt
           nbuf3 = nocc
           IF(mynum.EQ.inode-1)THEN
#ifdef VAR_MPI
              call time_start_phase( PHASE_IDLE )
              call lsmpi_barrier(infpar%lg_comm)
              call time_start_phase( PHASE_COMM )
              node = mynum
              nsize = nbuf1*nbuf2*nbuf3
              call ls_mpibcast(Calpha,nsize,node,infpar%lg_comm)
#endif
              offset = (inode-1)*ndimMax1
              offset2 = numnodes*ndimMax1 + inode - 1 
              call NAF_buildCalphaNAF(Calpha,nbasisAuxMPI2(inode),nvirt,nocc,&
                   & CalphaNAF,NREDLOC,NBARTMP,nbasisAux,offset,&
                   & offset2,ndimMax1,numnodes)
           ELSE
              node = inode-1
              !recieve
              nsize = nbasisAuxMPI2(inode)*nvirt*nocc
              IF(use_bg_buf)THEN
                 call mem_pseudo_alloc(Calpha2,nsize)
              ELSE
                 call mem_alloc(Calpha2,nsize,'RIUTIL:Calpha2D')
              ENDIF
#ifdef VAR_MPI
              call time_start_phase( PHASE_IDLE )
              call lsmpi_barrier(infpar%lg_comm)
              call time_start_phase( PHASE_COMM )
              nsize = nbuf1*nbuf2*nbuf3
              call ls_mpibcast(Calpha2,nsize,node,infpar%lg_comm)
              call time_start_phase( PHASE_WORK )
#endif
              
              offset = (inode-1)*ndimMax1
              offset2 = numnodes*ndimMax1 + inode - 1 
              call NAF_buildCalphaNAF(Calpha2,nbasisAuxMPI2(inode),nvirt,nocc,&
                   & CalphaNAF,NREDLOC,NBARTMP,nbasisAux,offset,&
                   & offset2,ndimMax1,numnodes)
              IF(use_bg_buf)THEN
                 call mem_pseudo_dealloc(Calpha2)
              ELSE
                 call mem_dealloc(Calpha2)
              ENDIF
           ENDIF
        ENDDO
        call mem_dealloc(NBARTMP)
        NBA = NREDLOC
        IF(use_bg_buf)THEN
           call mem_pseudo_dealloc(Calpha)
           Calpha => CalphaNAF
           call lsquit('clearly not working',-1)
        ELSE
           call mem_dealloc(Calpha)
           Calpha => CalphaNAF           
        ENDIF
!        CALL LSTIMER('DF_Calpha:NAF',TS3,TE3,LUPRI,ForcePrint)
     ENDIF
     !allocated inside II_get_RI_AlphaCD_3CenterIntFullOnAllNNdim
     IF(CollaborateWithSlaves.OR.DECinfo%RIMP2ForcePDMCalpha)THEN
        call mem_dealloc(TMPAlphaBetaDecomp)        
     ENDIF
  ENDIF
  call mem_dealloc(IndexToGlobal) 
  mylsitem%setting%scheme%noOMP = noOMP
!  call sleep(mynum*5)
!  PRINT*,'Build_CalphaMO2:Nba',Nba
!  WRITE(6,*)'Build_CalphaMO2:Final Calph(NBA=',NBA,',nvirt=',nvirt,',nocc=',nocc,')'
!  WRITE(6,*)'Build_CalphaMO2:Print Subset Final Calph(NBA=',NBA,',1:4)  MYNUM',MYNUM
!  call ls_output(Calpha,1,NBA,1,4,NBA,nvirt*nocc,1,6)
!
  CALL LSTIMER('Build_CalphaMO2',TS,TE,LUPRI,ForcePrint)

end subroutine Build_CalphaMO2

subroutine BuildnAuxMPIUsedRI(nbasisAux,numnodes,nbasisAuxMPI2)
  implicit none
  integer,intent(in) :: nbasisAux,numnodes
  integer,intent(inout) :: nbasisAuxMPI2(numnodes)
  !local variables
  integer :: ndimMax1,I,J
  ndimMax1 = nbasisAux/numnodes
  do I=1,numnodes
     nbasisAuxMPI2(I) = ndimMax1
  enddo
  J=2 !not add to master
  do I=1,MOD(nbasisAux,numnodes)
     nbasisAuxMPI2(J) = nbasisAuxMPI2(J) + 1
     J=J+1
  enddo
end subroutine BuildnAuxMPIUsedRI

subroutine BuildnAuxMPIUsedRIinfo(nbasisAux,numnodes,mynum,AuxMPIstartMy,iAuxMPIextraMy)
  implicit none
  integer,intent(in) :: nbasisAux,numnodes,mynum
  integer,intent(inout) :: AuxMPIstartMy
  integer,intent(inout) :: iAuxMPIextraMy
  !local variables 
  integer :: ndimMax1
  ndimMax1 = nbasisAux/numnodes
  AuxMPIstartMy = mynum*ndimMax1
  iAuxMPIextraMy = 0
  IF(MOD(nbasisAux,numnodes).GT.0)THEN
     IF(mynum.GT.0)THEN
        iAuxMPIextraMy = numnodes*ndimMax1 + mynum
     ENDIF
     IF(iAuxMPIextraMy.GT.nbasisAux)iAuxMPIextraMy=0
  ENDIF
end subroutine BuildnAuxMPIUsedRIinfo

subroutine DetermineMaxNauxRI(use_bg_buf,noOMP,dim1,AuxDimUsedInAOcode,nbasis1,nbasis2,&
     & nocc,nvirt,MinAuxBatch,numnodes,nAuxMPI,mynum,MaxNaux,nthreads)
  implicit none       
  logical,intent(in) :: use_bg_buf
  logical,intent(inout) :: noOMP
  integer,intent(in)    :: dim1,AuxDimUsedInAOcode,nbasis1,nbasis2,nocc,nvirt,MinAuxBatch
  integer,intent(in)    :: numnodes,mynum
  integer,intent(in)    :: nAuxMPI(numnodes)
  integer,intent(inout) :: MaxNaux,nthreads
  !
  real(realk) :: maxsize,MemInGBCollected,ExternalAOtoMO,InternalAOtoMO 
  integer(kind=long) :: dim18,AuxDimUsedInAOcode8,nbasis18,nbasis28,nocc8,nvirt8,MinAuxBatch8
  dim18 = dim1
  AuxDimUsedInAOcode8 = AuxDimUsedInAOcode
  nbasis18 = nbasis1
  nbasis28 = nbasis2
  nocc8 = nocc
  nvirt8 = nvirt
  MinAuxBatch8 = MinAuxBatch

  !Determine memory available 
  IF(use_bg_buf)THEN
     maxsize = mem_get_bg_buf_free()*8.0E-9_realk*MemProcentBG
  ELSE
     call get_currently_available_memory(MemInGBCollected)
     maxsize = MemInGBCollected*MemProcentSTD
  ENDIF
  !Memory estimate for the external AO to MO transformation
  IF(use_bg_buf)THEN
     !FullAlphaCD(dim1*nbasis1*nbasis2) + TmpAlphaCD(dim1*nbasis1*nocc) - No AlphaCD(dim1*nvirt*nocc) 
     !because FullAlphaCD(dim1*nbasis1*nbasis2) is used and then the size is shrunk
     ExternalAOtoMO = (AuxDimUsedInAOcode8*nbasis18*nbasis28+AuxDimUsedInAOcode8*nbasis18*nocc8)*8.0E-9_realk 
  ELSE 
     ExternalAOtoMO = (MAX(AuxDimUsedInAOcode8*nbasis18*nbasis28+AuxDimUsedInAOcode8*nbasis18*nocc8,&
          & AuxDimUsedInAOcode8*nbasis18*nocc8+AuxDimUsedInAOcode8*nvirt8*nocc8)+1)*8.0E-9_realk 
  ENDIF
  
  IF(ExternalAotoMO.LE.maxsize)THEN 
     IF(DECinfo%PL.GT.0.OR.DECinfo%MemDebugPrint)THEN
        print*,'External AO to MO Chosen'
     ENDIF
     !External AO to MO chosen
     MaxNaux = dim1
  ELSE
     !Internal AO to MO chosen. We determine the parameter MaxNaux
     !which denotes the block (MaxNaux,nbasis1,nbasis2) that should be calculated 
     !before it is transformed into (MaxNaux,nMO1,nMO2) and pluged into AlphaCD(dim1,nvirt,nocc)
     
     !Assume minimal MaxNaux (MaxNaux=MinAuxBatch) - If this is still too much memory 
     !We need to deactivate OpenMP!
     !   FullAlphaCD+                        W0
     IF(use_bg_buf)THEN
        InternalAOtoMO = (dim18*nocc8*nvirt8+MinAuxBatch8*nbasis18*nbasis28*nthreads+MinAuxBatch8*nbasis18*nocc8)*8.0E-9_realk
     ELSE
        InternalAOtoMO = (dim18*nocc8*nvirt8+MinAuxBatch8*nbasis18*nbasis28*nthreads+MinAuxBatch8*nbasis18*nocc8+&
             & nbasis18*nvirt8+nbasis28*nocc8)*8.0E-9_realk 
     ENDIF
     IF(DECinfo%PL.GT.0.OR.DECinfo%MemDebugPrint)THEN
        print*,'Minimal MaxNaux = ',MinAuxBatch
        print*,'InternalAOtoMO',InternalAOtoMO
        IF(use_bg_buf)THEN
           print*,'A Resulting in Memory Estimate of  ',&
                & (buf_realk%offset+InternalAOtoMO/8.0E-9_realk)*8.0E-9_realk,' GB'           
           print*,'90% buffer size of                 ',buf_realk%nmax*8.0E-9_realk*MemProcentBG,' GB'
        ENDIF
        print*,'maxsize                 ',maxsize
     ENDIF
     IF(InternalAOtoMO.GT.maxsize)THEN        
        IF(nthreads.GT.1)THEN
           IF(DECinfo%MemDebugPrint)print*,'Deactivating OpenMP due to memory requirements'
           !use Critical instead ! 
           !Deactivating OpenMP 
           noOMP = .TRUE.
           nthreads = 1                           
        ELSE
           CALL lsquit('Not enough memory in build_calpha X1',-1)
        ENDIF
        IF(use_bg_buf)THEN
           InternalAOtoMO = (dim18*nocc8*nvirt8+MinAuxBatch8*nbasis18*nbasis28*nthreads+MinAuxBatch8*nbasis18*nocc8)*8.0E-9_realk
        ELSE
           InternalAOtoMO = (dim18*nocc8*nvirt8+MinAuxBatch8*nbasis18*nbasis28*nthreads+MinAuxBatch8*nbasis18*nocc8+&
                & nbasis18*nvirt8+nbasis28*nocc8)*8.0E-9_realk 
        ENDIF
        print*,'Minimal MaxNaux = ',MinAuxBatch,' and No OpenMP '
        print*,'InternalAOtoMO',InternalAOtoMO
        IF(use_bg_buf)THEN
           print*,'B Resulting in Memory Estimate of  ',&
                & (buf_realk%offset+InternalAOtoMO/8.0E-9_realk)*8.0E-9_realk,' GB'           
           print*,'90% buffer size of                 ',buf_realk%nmax*8.0E-9_realk*MemProcentBG,' GB'
        ENDIF
        print*,'maxsize                 ',maxsize
        IF(InternalAOtoMO.GT.maxsize)THEN
           CALL lsquit('Not enough memory in build_calpha X2, even with OpenMP deactivated',-1)
        ELSE           
           !find Optimal MaxNaux (with nthreads=1)
           IF(use_bg_buf)THEN
              MaxNaux = FLOOR((MaxSize/8.0E-9_realk-dim1*nvirt*nocc) &
                   & /(nbasis1*nocc+nbasis1*nbasis2*nthreads))
              IF(MaxNaux.GT.dim1)MaxNaux = dim1 
              IF(MaxNaux.LT.1)call lsquit('Weird error should never happen',-1)
              InternalAOtoMO = (dim18*nocc8*nvirt8+MaxNaux*nbasis18*nbasis28*nthreads+MaxNaux*nbasis18*nocc8)*8.0E-9_realk

              IF(DECinfo%PL.GT.0.OR.DECinfo%MemDebugPrint)THEN
                 print*,'MaxNaux',MaxNaux
                 print*,'InternalAOtoMO',InternalAOtoMO
                 print*,'C Resulting in Memory Estimate of  ',&
                      & (buf_realk%offset+InternalAOtoMO/8.0E-9_realk)*8.0E-9_realk,' GB'           
                 print*,'90% buffer size of                 ',buf_realk%nmax*8.0E-9_realk*MemProcentBG,' GB'
                 print*,'maxsize                 ',maxsize
              ENDIF
           ELSE
              MaxNaux = FLOOR((MaxSize/8.0E-9_realk-dim18*nvirt8*nocc8-nbasis18*nvirt8-nbasis28*nocc8) &
                   & /(nbasis18*nocc8+nbasis18*nbasis28*nthreads))
              IF(MaxNaux.GT.dim1)MaxNaux = dim1 
              IF(MaxNaux.LT.1)call lsquit('Weird error should never happen',-1)
              InternalAOtoMO = (dim18*nocc8*nvirt8+MaxNaux*nbasis18*nbasis28*nthreads+MaxNaux*nbasis18*nocc8 &
                   & +nbasis18*nvirt8+nbasis28*nocc8)*8.0E-9_realk
              IF(DECinfo%PL.GT.0.OR.DECinfo%MemDebugPrint)THEN
                 print*,'InternalAOtoMO',InternalAOtoMO,' GB'
                 print*,'maxsize       ',maxsize,' GB'
              ENDIF
           ENDIF           
           IF(InternalAOtoMO.GT.maxsize)THEN
              CALL lsquit('Miscalc of MaxNaux',-1)
           ENDIF
        ENDIF
     ELSE
        IF(DECinfo%PL.GT.0.OR.DECinfo%MemDebugPrint)THEN
           print*,'minimal MaxNaux=',MinAuxBatch,' OK -> Find optimal MaxNaux:'
        ENDIF
        !minimal MaxNaux OK -> Find optimal MaxNaux
        !MinAuxBatch = (maxsize/8.0E-9_realk-dim1*nocc*nvirt)/(nbasis1*nbasis2*nthreads+nbasis1*nocc)
        IF(use_bg_buf)THEN
           MaxNaux = MIN(dim1,&
                & FLOOR((MaxSize/8.0E-9_realk-dim18*nvirt8*nocc8) &
                & /(nbasis18*nocc8+nbasis18*nbasis28*nthreads)))

           IF(DECinfo%PL.GT.0.OR.DECinfo%MemDebugPrint)THEN
              print*,'MaxNaux',MaxNaux
              InternalAOtoMO = (dim18*nocc8*nvirt8+MaxNaux*nbasis18*nbasis28*nthreads+MaxNaux*nbasis18*nocc8)*8.0E-9_realk
              print*,'InternalAOtoMO',InternalAOtoMO,' GB'
              print*,'DetermineMaxNauxRI(elements)A:',dim18*nocc8*nvirt8
              print*,'DetermineMaxNauxRI(elements)B:',MaxNaux*nbasis18*nbasis28*nthreads
              print*,'DetermineMaxNauxRI(elements)C:',MaxNaux*nbasis18*nocc8              
              print*,'D Resulting in Memory Estimate of  ',&
                   & (buf_realk%offset+InternalAOtoMO/8.0E-9_realk)*8.0E-9_realk,' GB'           
              print*,'90% buffer size of                 ',buf_realk%nmax*8.0E-9_realk*MemProcentBG,' GB'
              print*,'maxsize                 ',maxsize,' GB'
           ENDIF
        ELSE
           MaxNaux = MIN(dim1,&
                &FLOOR((MaxSize/8.0E-9_realk-dim18*nvirt8*nocc8-nbasis18*nvirt8-nbasis28*nocc8) &
                & /(nbasis18*nocc8+nbasis18*nbasis28*nthreads)))
           IF(DECinfo%PL.GT.0.OR.DECinfo%MemDebugPrint)THEN
              print*,'MaxNaux',MaxNaux
              InternalAOtoMO = (dim18*nocc8*nvirt8+MaxNaux*nbasis18*nbasis28*nthreads+MaxNaux*nbasis18*nocc8 &
                   & +nbasis18*nvirt8+nbasis28*nocc8)*8.0E-9_realk
              print*,'InternalAOtoMO',InternalAOtoMO
              print*,'InternalAOtoMO(Elements)',InternalAOtoMO/8.0E-9_realk,' of the allowed',maxsize,' GB'
           ENDIF
        ENDIF
     ENDIF
  ENDIF
END subroutine DetermineMaxNauxRI

!This should be call my master and slaves
subroutine Build_RobustERImatU(myLSitem,master,nbasisAux,&
     & LUPRI,FORCEPRINT,&
     & CollaborateWithSlaves,mynum,numnodes,&
     & AlphaBetaDecomp,intspec,Umat)
  implicit none
  type(lsitem), intent(inout) :: mylsitem
  integer,intent(in) :: nbasisAux,LUPRI,mynum,numnodes
  logical,intent(in) :: master,FORCEPRINT,CollaborateWithSlaves
  real(realk),intent(in) :: AlphaBetaDecomp(nbasisAux,nbasisAux)
  real(realk),intent(inout) :: Umat(nbasisAux,nbasisAux)
  character,intent(in) :: intspec
  !
  real(realk),pointer :: AlphaBeta(:,:),TMP(:,:)
  real(realk) :: TS3,TE3,MemInGBCollected,MemInGBCollected2,TS,TE
  real(realk) :: MemForFullAOINT,MemForFullMOINT,maxsize,MemForPartialMOINT
  real(realk) :: TS4,TE4
  TYPE(MoleculeInfo),pointer      :: molecule1,molecule2,molecule3,molecule4
  integer(kind=long)    :: nSize,n8
  integer(kind=ls_mpik) :: node 
  integer :: M,N,K,MetricOper,dummyjob
  integer :: J,offset
  CALL LSTIMER('START ',TS,TE,LUPRI,ForcePrint)
!  print*,'Build_RobustERImatU intspec=',intspec
  call GetOperatorFromCharacter(MetricOper,intspec,mylsitem%Setting)

  !=====================================================================================
  ! Master Obtains (alpha|beta) ERI in Auxiliary Basis 
  !=====================================================================================
  IF(master)THEN
     IF(DECinfo%FullAuxAtomicExtent)THEN
        molecule1 => mylsitem%SETTING%MOLECULE(1)%p
        molecule2 => mylsitem%SETTING%MOLECULE(2)%p
        molecule3 => mylsitem%SETTING%MOLECULE(3)%p
        molecule4 => mylsitem%SETTING%MOLECULE(4)%p
        mylsitem%SETTING%MOLECULE(1)%p => mylsitem%INPUT%AUXMOLECULE
        mylsitem%SETTING%MOLECULE(2)%p => mylsitem%INPUT%AUXMOLECULE
        mylsitem%SETTING%MOLECULE(3)%p => mylsitem%INPUT%AUXMOLECULE
        mylsitem%SETTING%MOLECULE(4)%p => mylsitem%INPUT%AUXMOLECULE
     ENDIF
!     CALL LSTIMER('START ',TS4,TE4,LUPRI,ForcePrint)
     !Master calls II_get_RI_AlphaBeta_2centerInt while slaves call lsmpi_getIntegrals_Slave
     call II_get_RI_AlphaBeta_2centerInt(DECinfo%output,DECinfo%output,&
          & Umat,mylsitem%setting,nbasisAux,MetricOper)
!     CALL LSTIMER('DF_Calpha:AlphaBeta',TS4,TE4,LUPRI,ForcePrint)
     IF(DECinfo%FullAuxAtomicExtent)THEN
        mylsitem%SETTING%MOLECULE(1)%p => molecule1
        mylsitem%SETTING%MOLECULE(2)%p => molecule2
        mylsitem%SETTING%MOLECULE(3)%p => molecule3
        mylsitem%SETTING%MOLECULE(4)%p => molecule4
     ENDIF
     N = nbasisAux
     call mem_alloc(TMP,N,N,'RobustERImatU:TMP')
     call dgemm('N','T',N,N,N,1.0E0_realk,Umat,N,AlphaBetaDecomp,N,0.0E0_realk,TMP,N)
     call dgemm('N','N',N,N,N,1.0E0_realk,AlphaBetaDecomp,N,TMP,N,0.0E0_realk,Umat,N)
     call mem_dealloc(TMP)
#ifdef VAR_MPI
  ELSE
     !Slaves call the lsmpi_getIntegrals_Slave to participate in the 
     !construction of the (alpha|beta)
     call time_start_phase(PHASE_IDLE)
     call ls_mpibcast(dummyjob,infpar%master,infpar%lg_comm)
     IF(dummyjob.NE.LSGETINT)THEN
        call lsquit('MPI error in II_get_RI_AlphaBeta_2CenterInt',-1)
     ENDIF
     call lsmpi_getIntegrals_Slave(infpar%lg_comm)
     call time_start_phase(PHASE_WORK)
#endif
  ENDIF
#ifdef VAR_MPI
  call time_start_phase( PHASE_IDLE )
  call lsmpi_barrier(infpar%lg_comm)
  call time_start_phase( PHASE_COMM )
  call ls_mpibcast(Umat,nbasisAux,nbasisAux,infpar%master,infpar%lg_comm)
  call time_start_phase(PHASE_WORK)   
#endif
  CALL LSTIMER('Build_RobustERImatU',TS,TE,LUPRI,ForcePrint)

end subroutine Build_RobustERImatU

!computes the Cholesky factorization of the inverse of 
!a real symmetric positive definite matrix A = U^T * U 
subroutine Get_InverseCholeskyFactor(n,A,lupri)
  implicit none
  integer, intent(in)          :: n,lupri
  real(realk), intent(inout)   :: A(n,n)
  !
  integer                      :: i,j,np,k,info
  real(realk) :: TS,TE
  call LSTIMER('START ',TS,TE,lupri)
  call LSDPOTRF('U', N, A, N, INFO ) !U=Cholesky factor
  IF(INFO.ne. 0) THEN
     print *, 'DPOTRF NR 1 Failed in Get_InverseCholeskyFactor',INFO
     call lsquit('DPOTRF NR 1 Failed in Get_InverseCholeskyFactor',-1)
  ENDIF
  call LSDPOTRI('U', N, A, N, INFO ) !U=inverse of a original U
  IF(INFO.ne. 0) THEN
     print *, 'DPOTRI Failed in Get_InverseCholeskyFactor',INFO
     call lsquit('DPOTRI Failed in Get_InverseCholeskyFactor',-1)
  ENDIF
  call LSDPOTRF('U', N, A, N, INFO ) !U=Cholesky factor of inverse of a original U
  IF(INFO.ne. 0) THEN
     print *, 'DPOTRF NR 2 Failed in Get_InverseCholeskyFactor',INFO
     call lsquit('DPOTRF NR 2 Failed in Get_InverseCholeskyFactor',-1)
  ENDIF
  do J=1,N
     do I=J+1,N
        A(I,J) = 0.0E0_realk
     enddo
  enddo
  call LSTIMER('Get_CholeskyFactor',TS,TE,lupri)
end subroutine Get_InverseCholeskyFactor

subroutine NAF_buildCalphaNAF(Calpha,nAux2,nvirt,nocc,&
     & CalphaNAF,NREDLOC,NBARTMP,nbasisAux,&
     & offset,offset2,ndimMax,numnodes)
  implicit none 
  integer,intent(in) :: nAux2,nvirt,nocc,offset,offset2
  integer,intent(in) :: ndimMax,numnodes,nbasisAux,NREDLOC
  real(realk),intent(in) :: Calpha(nAux2,nvirt*nocc)
  real(realk),intent(in) :: NBARTMP(NREDLOC,nbasisAux)
  real(realk),intent(inout) :: CalphaNAF(NREDLOC,nvirt*nocc)
  !
  integer :: J,IREDLOC,AUX
  real(realk) :: TMP
  IF(nAux2.GT.ndimMax)THEN
     !$OMP PARALLEL DO DEFAULT(none) PRIVATE(IREDLOC,J,AUX,&
     !$OMP TMP) SHARED(ndimMax,nvirt,nocc,NREDLOC,NBARTMP,&
     !$OMP Calpha,offset,offset2,nAux2,CalphaNAF)
     DO J=1,nvirt*nocc
        DO IREDLOC=1,NREDLOC
           TMP = 0.0E0_realk
           DO AUX=1,ndimMax
              TMP = TMP + NBARTMP(IREDLOC,offset+AUX)*Calpha(AUX,J)
           ENDDO
           TMP = TMP + NBARTMP(IREDLOC,offset2)*Calpha(nAux2,J)
           CalphaNAF(IREDLOC,J) = CalphaNAF(IREDLOC,J) + TMP
        ENDDO
     ENDDO
     !$OMP END PARALLEL DO
  ELSE
     !$OMP PARALLEL DO DEFAULT(none) PRIVATE(IREDLOC,J,AUX,&
     !$OMP TMP) SHARED(ndimMax,nvirt,nocc,NREDLOC,NBARTMP,&
     !$OMP Calpha,offset,CalphaNAF)
     DO J=1,nvirt*nocc
        DO IREDLOC=1,NREDLOC
           TMP = 0.0E0_realk
           DO AUX=1,ndimMax
              TMP = TMP + NBARTMP(IREDLOC,offset+AUX)*Calpha(AUX,J)
           ENDDO
           CalphaNAF(IREDLOC,J) = CalphaNAF(IREDLOC,J) + TMP
        ENDDO
     ENDDO
     !$OMP END PARALLEL DO
  ENDIF
end subroutine NAF_buildCalphaNAF

subroutine buildTMPAlphaBetaDecomp(TMPAlphaBetaDecomp,AlphaBetaDecomp,&
     & MynbasisAuxMPI2,nbasisAux,mynum,ndimMax1,numnodes)
implicit none
integer,intent(in) :: MynbasisAuxMPI2,nbasisAux,mynum,ndimMax1,numnodes
real(realk),intent(in) :: AlphaBetaDecomp(nbasisAux,nbasisAux)
real(realk),intent(inout) :: TMPAlphaBetaDecomp(MynbasisAuxMPI2,nbasisAux)
!local variables
integer :: offset,offset2,I,J
offset = mynum*ndimMax1
offset2 = numnodes*ndimMax1 + mynum 
IF(MynbasisAuxMPI2.GT.ndimMax1)THEN
   !$OMP PARALLEL DO DEFAULT(none) PRIVATE(I,J) SHARED(nbasisAux,ndimMax1,&
   !$OMP TMPAlphaBetaDecomp,AlphaBetaDecomp,offset,offset2)
   do I=1,nbasisAux
      do J=1,ndimMax1
         TMPAlphaBetaDecomp(J,I) = AlphaBetaDecomp(offset+J,I)
      enddo
      TMPAlphaBetaDecomp(ndimMax1+1,I) = AlphaBetaDecomp(offset2,I)
   enddo
   !$OMP END PARALLEL DO
ELSE
   !$OMP PARALLEL DO DEFAULT(none) PRIVATE(I,J) SHARED(nbasisAux,ndimMax1,&
   !$OMP TMPAlphaBetaDecomp,AlphaBetaDecomp,offset)
   do I=1,nbasisAux
      do J=1,ndimMax1
         TMPAlphaBetaDecomp(J,I) = AlphaBetaDecomp(offset+J,I)
      enddo
   enddo
   !$OMP END PARALLEL DO
ENDIF
end subroutine buildTMPAlphaBetaDecomp

subroutine buildTMPAlphaBetaDecompTT(TMPAlphaBetaDecomp,AlphaBetaDecomp,&
     & MynbasisAuxMPI2,nbasisAux,mynum,numnodes)
implicit none
integer,intent(in) :: MynbasisAuxMPI2,nbasisAux,mynum,numnodes
real(realk),intent(in) :: AlphaBetaDecomp(nbasisAux,nbasisAux)
real(realk),intent(inout) :: TMPAlphaBetaDecomp(MynbasisAuxMPI2,nbasisAux)
!local variables
integer :: offset,offset2,I,J,ndimMax1,ndim
ndimMax1 = nbasisAux/numnodes
offset = mynum*ndimMax1
!$OMP PARALLEL DO DEFAULT(none) PRIVATE(I,J) SHARED(nbasisAux,ndimMax1,&
!$OMP TMPAlphaBetaDecomp,AlphaBetaDecomp,offset)
do I=1,nbasisAux
   do J=1,ndimMax1
      TMPAlphaBetaDecomp(J,I) = AlphaBetaDecomp(offset+J,I)
   enddo
enddo
!$OMP END PARALLEL DO
IF(mynum.EQ.0)THEN !master have additional
   offset = numnodes*ndimMax1
   ndim = MOD(nbasisAux,numnodes)
   IF(ndim.GT.0)THEN
      !$OMP PARALLEL DO DEFAULT(none) PRIVATE(I,J) SHARED(nbasisAux,ndim,&
      !$OMP TMPAlphaBetaDecomp,AlphaBetaDecomp,offset)
      do I=1,nbasisAux
         do J=1,ndim
            TMPAlphaBetaDecomp(J,I) = AlphaBetaDecomp(offset+J,I)
         enddo
      enddo
      !$OMP END PARALLEL DO
   ENDIF
ENDIF
end subroutine buildTMPAlphaBetaDecompTT

subroutine buildNBARTMP(NBARTMP,NBAR,NREDLOC,NRED,nbasisAux,mynum,ndimMax,numnodes)
  implicit none
  integer,intent(in) :: NREDLOC,nbasisAux,mynum,ndimMax,NRED,numnodes
  real(realk),intent(in) :: NBAR(NRED,nbasisAux)
  real(realk),intent(inout) :: NBARTMP(NREDLOC,nbasisAux)
  !local variables
  integer :: offset,offset2,I,J
  offset = mynum*ndimMax
  offset2 = numnodes*ndimMax + mynum -1 +1
  IF(NREDLOC.GT.ndimMax)THEN
     !$OMP PARALLEL DO DEFAULT(none) PRIVATE(I,J) SHARED(nbasisAux,ndimMax,&
     !$OMP NBARTMP,NBAR,offset,offset2)
     do I=1,nbasisAux
        do J=1,ndimMax
           NBARTMP(J,I) = NBAR(offset+J,I)
        enddo
        NBARTMP(ndimMax+1,I) = NBAR(offset2,I)
     enddo
     !$OMP END PARALLEL DO
  ELSE
     !$OMP PARALLEL DO DEFAULT(none) PRIVATE(I,J) SHARED(nbasisAux,ndimMax,&
     !$OMP NBARTMP,NBAR,offset)
     do I=1,nbasisAux
        do J=1,ndimMax
           NBARTMP(J,I) = NBAR(offset+J,I)
        enddo
     enddo
     !$OMP END PARALLEL DO
  ENDIF
end subroutine buildNBARTMP

subroutine NAF_SVD_W(W,TMP,NBAR,N,epsilon,nred,numnodes)
  implicit none
  integer,intent(in)        :: N,numnodes
  real(realk),intent(in)    :: W(N,N)
  real(realk),intent(inout) :: TMP(N,N)
  real(realk),pointer       :: NBAR(:,:)
  real(realk),intent(in)    :: epsilon
  integer,intent(inout)     :: nred
  !local variables
  integer                :: lwork,INFO,I,K,J,infdiag,liwork
  real(realk), pointer   :: work(:),U(:,:),VT(:,:)
  integer,pointer        :: IPVT(:)
  real(realk)            :: RCOND, dummy(2),maxSV,SVm1,idummy(2),SV(N)
!
  real(realk),pointer :: W2(:,:)
  infdiag = 0
  !Perform a SVD  decomposition 
  ! W = U * SIGMA * transpose(V)
  ! where SIGMA is an M-by-N matrix which is zero except for 
  ! its min(m,n) diagonal elements
  ! for efficient storage the SIGMA non zero elements are stored in 
  ! SV (non singular values)
  !only the first min(m,n) columns of U (the left singular
  !vectors) are returned in the array U;
  !call mem_alloc(U,n,N)  Use TMP
  !only the first min(m,n) rows of V**T (the transposed right singular
  !vectors) are returned in the array V;
  !S(n,m) = U(n,N) SV(N) VT(N,m)
  call mem_alloc(VT,N,N)
  lwork = -1      !workspace query
  call dgesvd('S','S',N,N,W,N,SV,TMP,N,VT,N,dummy,lwork,INFO)
  lwork = dummy(1)
  call mem_alloc(work,lwork)
  call dgesvd('S','S',N,N,W,N,SV,TMP,N,VT,N,work,lwork,INFO)
  call mem_dealloc(VT)
  !content of W destroyed
  IF(INFO.NE.0)THEN
     print*,'dgesvd in NAF_SVD_W failed  INFO=',INFO
  ENDIF
  call mem_dealloc(work)
  IF(DECinfo%PL.GT.2)THEN
     DO I=1,N
        print*,'W SV(I)',SV(I),'SV(I).GT.epsilon',SV(I).GT.epsilon
     ENDDO
  ENDIF
  nred = N
  DO I=1,N
     IF(SV(I).LT.epsilon)THEN
        nred = I-1
        EXIT
     ENDIF
  ENDDO
#ifdef VAR_MPI
  NRED=MAX(nred,numnodes)
#endif
  call mem_alloc(NBAR,nred,N,'NAFSVDW:NBAR')
  DO I=1,NRED
     DO J=1,N
        !NBAR(nred,J) = U(n,nmin)
        NBAR(I,J) = TMP(J,I)
     ENDDO
  ENDDO
end subroutine NAF_SVD_W

subroutine NAF_buildW(W,Wprime,AlphaBetaDecomp,N) 
  implicit none
  integer,intent(in) :: N
  real(realk),intent(in)    :: Wprime(N,N)
  real(realk),intent(in)    :: AlphaBetaDecomp(N,N) !overlap^(-1/2)
  real(realk),intent(inout) :: W(N,N)
  !local variables
  real(realk),pointer :: TMP(:,:)
  !W(A,B) = Decomp(A,C)*Wprime(C,D)*Decomp(D,B)
  call mem_alloc(TMP,N,N,'NAF_buildW:TMP')
  call dgemm('N','T',N,N,N,1.0E0_realk,Wprime,N,AlphaBetaDecomp,N,0.0E0_realk,TMP,N)
  call dgemm('N','N',N,N,N,1.0E0_realk,AlphaBetaDecomp,N,TMP,N,0.0E0_realk,W,N)
  call mem_dealloc(TMP)
end subroutine NAF_buildW

subroutine RIMP2_buildWprimeFromAlphaCD(AlphaCDl,nbasisAux,nocc,nvirt,&
     & Wprime,mynum,numnodes)
implicit none
integer,intent(in) :: nocc,nvirt,nbasisAux,mynum,numnodes
real(realk),intent(in) :: AlphaCDl(nbasisAux,nvirt*nocc)
real(realk),intent(inout) :: Wprime(nbasisAux,nbasisAux)
!
integer :: IB,B,A,StartB
real(realk) :: TMP
IB=1+mynum !1,2,3
!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP PRIVATE(B,A,TMP) &
!$OMP SHARED(nocc,nvirt,nbasisAux,AlphaCDl,Wprime,IB)
DO B = 1,nbasisAux
   TMP = AlphaCDl(B,IB)
   DO A = 1,nbasisAux
      Wprime(A,B) = AlphaCDl(A,IB)*TMP
   enddo
ENDDO
!$OMP END PARALLEL DO
StartB = 1+numnodes+mynum !4,5,6
!$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) &
!$OMP PRIVATE(IB,B,A,TMP) &
!$OMP SHARED(nocc,nvirt,nbasisAux,AlphaCDl,Wprime,StartB,numnodes)
do IB = StartB,nocc*nvirt,numnodes
   DO B = 1,nbasisAux
      TMP = AlphaCDl(B,IB)
      DO A = 1,nbasisAux
         Wprime(A,B) = Wprime(A,B) + AlphaCDl(A,IB)*TMP
      enddo
   ENDDO
ENDDO
!$OMP END PARALLEL DO
end subroutine RIMP2_buildWprimeFromAlphaCD

subroutine RIMP2_buildWprimeFromAlphaCD1(nocc,nvirt,numnodes,&
     & nAuxMPI,IndexToGlobal3,MaxnAuxMPI,AlphaCDk,nAux2,&
     & Wprime,nbasisAux,integralnum)
implicit none
integer,intent(in) :: nocc,nvirt,numnodes,nbasisAux,MaxnAuxMPI
integer,intent(in) :: nAuxMPI(numnodes),integralnum,nAux2
integer,intent(in) :: IndexToGlobal3(MaxnAuxMPI,numnodes)
real(realk),intent(in) :: AlphaCDk(nAux2,nvirt*nocc)
real(realk),intent(inout) :: Wprime(nbasisAux,nbasisAux)
!
integer :: IB,B,A,BETA,ALPHA
real(realk) :: TMP
!$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) &
!$OMP PRIVATE(B,A,BETA,ALPHA,TMP,IB) &
!$OMP SHARED(nocc,nvirt,nAux2,IndexToGlobal3,&
!$OMP        AlphaCDk,Wprime,integralnum)
DO B = 1,nAux2
   DO A = 1,nAux2
      BETA = IndexToGlobal3(B,integralnum)   
      ALPHA = IndexToGlobal3(A,integralnum)   
      TMP = 0.0E0_realk
      do IB = 1,nocc*nvirt
         TMP = TMP + AlphaCDk(A,IB)*AlphaCDk(B,IB)
      enddo
      Wprime(ALPHA,BETA) = TMP
   ENDDO
ENDDO
!$OMP END PARALLEL DO
end subroutine RIMP2_buildWprimeFromAlphaCD1

subroutine RIMP2_buildWprimeFromAlphaCD2(nocc,nvirt,numnodes,&
     & nAuxMPI,IndexToGlobal4,MaxnAuxMPI,AlphaCDk,nAux2,&
     & Wprime,nbasisAux,integralnum,AlphaCDj,nAux3,mynum)
implicit none
integer,intent(in) :: nocc,nvirt,numnodes,nbasisAux,MaxnAuxMPI
integer,intent(in) :: nAuxMPI(numnodes),integralnum,nAux2,mynum
integer,intent(in) :: IndexToGlobal4(MaxnAuxMPI,numnodes),nAux3
real(realk),intent(in) :: AlphaCDk(nAux2,nvirt*nocc)
real(realk),intent(in) :: AlphaCDj(nAux3,nvirt*nocc)
real(realk),intent(inout) :: Wprime(nbasisAux,nbasisAux)
!
integer :: IB,B,A,BETA,ALPHA
real(realk) :: TMP
!$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) &
!$OMP PRIVATE(B,A,BETA,ALPHA,TMP,IB) &
!$OMP SHARED(nocc,nvirt,nAux2,nAux3,IndexToGlobal4,&
!$OMP        AlphaCDj,AlphaCDk,Wprime,integralnum,mynum)
DO B = 1,nAux2
   DO A = 1,nAux3
      BETA = IndexToGlobal4(B,integralnum)   
      ALPHA = IndexToGlobal4(A,mynum+1)
      TMP = 0.0E0_realk
      do IB = 1,nocc*nvirt
         TMP = TMP + AlphaCDj(A,IB)*AlphaCDk(B,IB)
      enddo
      Wprime(ALPHA,BETA) = TMP
   ENDDO
ENDDO
!$OMP END PARALLEL DO
end subroutine RIMP2_buildWprimeFromAlphaCD2

subroutine RIMP2_buildCalphaFromAlphaCD(nocc,nvirt,numnodes,&
     & nAuxMPI,IndexToGlobal2,MaxnAuxMPI,AlphaCDi,nAux2,Calpha,NBA,TMPAlphaBetaDecomp,&
     & nbasisAux,integralnum)
  implicit none
  integer,intent(in) :: nocc,nvirt,numnodes,nbasisAux,MaxnAuxMPI
  integer,intent(in) :: nAuxMPI(numnodes),integralnum,nAux2,NBA
  integer,intent(in) :: IndexToGlobal2(MaxnAuxMPI,numnodes)
  real(realk),intent(in) :: AlphaCDi(nAux2,nvirt*nocc)
  real(realk),intent(in) :: TMPAlphaBetaDecomp(NBA,nbasisAux)
  real(realk),intent(inout) :: Calpha(NBA,nvirt*nocc)
  !
  integer :: IB,B,BETA,ALPHA
  real(realk) :: TMP
  !$OMP PARALLEL DO DEFAULT(NONE) &
  !$OMP PRIVATE(IB,B,BETA,ALPHA,TMP) &
  !$OMP SHARED(nocc,nvirt,nAux2,IndexToGlobal2,NBA,&
  !$OMP        AlphaCDi,Calpha,TMPAlphaBetaDecomp,integralnum)
  do IB = 1,nocc*nvirt
     DO B = 1,nAux2
        TMP = AlphaCDi(B,IB)
        BETA = IndexToGlobal2(B,integralnum)
        do ALPHA = 1,NBA
           Calpha(ALPHA,IB) = Calpha(ALPHA,IB) + TMPAlphaBetaDecomp(ALPHA,BETA)*TMP
        enddo
     ENDDO
  enddo
!$OMP END PARALLEL DO
end subroutine RIMP2_buildCalphaFromAlphaCD

subroutine PlugInToalphaCDFull(mynum,nAtomsMPI,startAuxMPI,nocc,&
     & nvirt,nAuxMPI,alphaCDFull,alphaCD3,nbasisAux,MynbasisAuxMPI,&
     & numnodes,nAtomsAux)
  implicit none
  integer,intent(in) :: mynum,numnodes,nocc,nvirt,nAtomsAux,MynbasisAuxMPI
  integer,intent(in) :: nAtomsMPI(numnodes),startAuxMPI(nAtomsAux,numnodes)
  integer,intent(in) :: nAuxMPI(nAtomsAux,numnodes),nbasisAux
  real(realk),intent(in) :: alphaCD3(MynbasisAuxMPI,nvirt*nocc)
  real(realk),intent(inout) :: alphaCDFull(nbasisAux,nvirt*nocc)
  !
  integer :: iatomB,startB,IA,BETA,startB2,nAuxLoc
  !$OMP PARALLEL DEFAULT(none) PRIVATE(iatomB,startB,IA,&
  !$OMP BETA,startB2,nAuxLoc) SHARED(mynum,nAtomsMPI,startAuxMPI,&
  !$OMP nocc,nvirt,nAuxMPI,alphaCDFull,alphaCD3)
  startB2 = 0
  DO iAtomB=1,nAtomsMPI(mynum+1)
     StartB = startAuxMPI(iAtomB,mynum+1)
     nAuxLoc = nAuxMPI(iAtomB,mynum+1)
     !$OMP DO
     do IA = 1,nocc*nvirt
        do BETA = 1,nAuxLoc
           alphaCDFull(startB + BETA,IA) = alphaCD3(startB2 + BETA,IA)
        enddo
     enddo
     !$OMP END DO
     startB2 = startB2 + nAuxMPI(iAtomB,mynum+1)
  ENDDO
  !$OMP END PARALLEL
end subroutine PlugInToalphaCDFull

subroutine RIMP2_buildCalphaContFromAlphaCD(nocc,nvirt,myOriginalRank,numnodes,natoms,&
     & OriginalRanknbasisAuxMPI,nAtomsMPI,startAuxMPI,nAuxMPI,AlphaCD5,&
     & Calpha,TMPAlphaBeta_inv,nbasisAux,MynbasisAuxMPI)
  implicit none
  integer,intent(in) :: nocc,nvirt,myOriginalRank,numnodes,natoms,MynbasisAuxMPI
  integer,intent(in) :: OriginalRanknbasisAuxMPI,nbasisAux
  integer,intent(in) :: nAtomsMPI(numnodes)
  integer,intent(in) :: startAuxMPI(nAtoms,numnodes)
  integer,intent(in) :: nAuxMPI(nAtoms,numnodes)
  real(realk),intent(in) :: AlphaCD5(OriginalRanknbasisAuxMPI,nvirt*nocc)
  real(realk),intent(inout) :: Calpha(MynbasisAuxMPI,nvirt*nocc)
  real(realk),intent(in) :: TMPAlphaBeta_inv(MynbasisAuxMPI,nbasisAux)
  !
  integer :: IB,startB2,iAtomB,StartB,BETA,ALPHA
  real(realk) :: TMP
  !Step 2: Obtain part of Calpha from this contribution
!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP PRIVATE(IB,startB2,iAtomB,startB,TMP,ALPHA,BETA) &
!$OMP SHARED(nocc,nvirt,myOriginalRank,numnodes,natoms,MynbasisAuxMPI,&
!$OMP        OriginalRanknbasisAuxMPI,nAtomsMPI,startAuxMPI,nAuxMPI,&
!$OMP        AlphaCD5,Calpha,TMPAlphaBeta_inv,nbasisAux)
  do IB = 1,nocc*nvirt
     startB2 = 0
     DO iAtomB=1,nAtomsMPI(myOriginalRank+1)
        StartB = startAuxMPI(iAtomB,myOriginalRank+1)
        do BETA = 1,nAuxMPI(iAtomB,myOriginalRank+1)
           TMP = AlphaCD5(startB2 + BETA,IB)
           do ALPHA = 1,MynbasisAuxMPI
              Calpha(ALPHA,IB) = Calpha(ALPHA,IB) + TMPAlphaBeta_inv(ALPHA,startB + BETA)*TMP
           enddo
        enddo
        startB2 = startB2 + nAuxMPI(iAtomB,myOriginalRank+1)
     ENDDO
  enddo
!$OMP END PARALLEL DO
end subroutine RIMP2_buildCalphaContFromAlphaCD

subroutine  RIMP2_buildOwnCalphaFromAlphaCD(nocc,nvirt,mynum,numnodes,natoms,&
     & NBA,MynbasisAuxMPI,nAtomsMPI,startAuxMPI,nAuxMPI,AlphaCD3,Calpha,&
     & TMPAlphaBeta_inv,nbasisAux)
  implicit none
  integer,intent(in) :: nocc,nvirt,mynum,numnodes,natoms
  integer,intent(in) :: MynbasisAuxMPI,nbasisAux,NBA
  integer,intent(in) :: nAtomsMPI(numnodes)
  integer,intent(in) :: startAuxMPI(nAtoms,numnodes)
  integer,intent(in) :: nAuxMPI(nAtoms,numnodes)
  real(realk),intent(in) :: AlphaCD3(MynbasisAuxMPI,nvirt*nocc)
  real(realk),intent(inout) :: Calpha(NBA,nvirt*nocc)
  real(realk),intent(in) :: TMPAlphaBeta_inv(NBA,nbasisAux)
  !
  integer :: IB,startB2,iAtomB,StartB,BETA,ALPHA
  real(realk) :: TMP

!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP PRIVATE(IB,startB2,iAtomB,StartB,BETA,ALPHA,TMP) &
!$OMP SHARED(nocc,nvirt,nAtomsMPI,startAuxMPI,mynum,NBA,&
!$OMP        nAuxMPI,AlphaCD3,Calpha,TMPAlphaBeta_inv,MynbasisAuxMPI) 
  do IB = 1,nocc*nvirt
     startB2 = 0
     DO iAtomB=1,nAtomsMPI(mynum+1)
        StartB = startAuxMPI(iAtomB,mynum+1)
        do BETA = 1,nAuxMPI(iAtomB,mynum+1)
           TMP = AlphaCD3(startB2 + BETA,IB)
           do ALPHA = 1,NBA
              Calpha(ALPHA,IB) = Calpha(ALPHA,IB) + &
                   & TMPAlphaBeta_inv(ALPHA,startB + BETA)*TMP
           enddo
        enddo
        startB2 = startB2 + nAuxMPI(iAtomB,mynum+1)
     ENDDO
  enddo
!$OMP END PARALLEL DO
end subroutine RIMP2_buildOwnCalphaFromAlphaCD

subroutine Build_CalphaMO(myLSitem,master,nbasis,nbasisAux,LUPRI,FORCEPRINT,&
     & CollaborateWithSlaves,Cvirt,nvirt,Cocc,nocc,mynum,numnodes,nAtomsAux,Calpha,&
     & NBA,AlphaBetaDecomp,AlphaBetaDecompCreate,SymDecomp,Oper,use_bg_buf)
  implicit none
  type(lsitem), intent(inout) :: mylsitem
  integer,intent(inout) :: NBA
  integer,intent(in) :: nAtomsAux,nocc,nvirt
  integer,intent(in) :: nbasisAux,LUPRI,nbasis,mynum,numnodes
  logical,intent(in) :: master,FORCEPRINT,CollaborateWithSlaves,AlphaBetaDecompCreate
  logical,intent(in) :: SymDecomp,use_bg_buf
  ! If SymDecomp=True apply the full apply the decomposition of (alpha|beta)^{-1} to (alpha|ai) 
  ! in a symmetric fashion:  
  ! C(alpha,a,i) = (alpha|beta)^{-1/2} (beta|ai) (or the corresponding Cholesky)
  ! so that the Integral can be obtained from g(a,i,b,j) = C(alpha,a,i)*C(alpha,b,j)
  ! If SymDecomp=False apply the full decomposition to the right: 
  ! C(alpha,a,i) = (alpha|beta)^{-1}(beta|ai)
  real(realk) :: AlphaBetaDecomp(nbasisAux,nbasisAux)
  real(realk),intent(in) :: Cocc(nbasis,nocc),Cvirt(nbasis,nvirt)
  real(realk),pointer :: Calpha(:)
  integer,optional :: Oper
  !
  integer :: MynbasisAuxMPI
  integer,pointer :: nbasisAuxMPI(:),startAuxMPI(:,:),AtomsMPI(:,:),nAtomsMPI(:),nAuxMPI(:,:)
  real(realk),pointer :: AlphaBeta(:,:)
  real(realk),pointer :: TMPAlphaBetaDecomp(:,:),AlphaCD3(:,:,:)
  real(realk),pointer :: AlphaCD5(:,:,:),AlphaCDFull(:,:,:)
  real(realk) :: TS3,TE3,MemInGBCollected,SizeCalpha
  TYPE(MoleculeInfo),pointer      :: molecule1,molecule2,molecule3,molecule4
  integer(kind=long)    :: maxsize,nSize,n8
  integer(kind=ls_mpik) :: node
  integer :: CurrentWait(2),nAwaitDealloc,iAwaitDealloc,MynAtomsMPI
  integer :: myOriginalRank,OriginalRanknbasisAuxMPI,M,N,K,I,offset,offset2
  integer :: ndimMax,rimp2_nodtot,nP,dummyjob
  integer :: nbuf1,nbuf2,nbuf3,inode,J
  logical :: useAlphaCD5,useAlphaCD6,ChangedDefault,first_order,MessageRecieved
  logical :: PerformReduction,RIMPSubGroupCreated,UseSubGroupCommunicator
  integer :: startB2,StartB,iatomB
  PerformReduction = .TRUE.
  NBA = 0 
  IF(use_bg_buf)THEN
     MemInGBCollected = mem_get_bg_buf_free()*8.0E-9_realk
     maxsize = MemInGBCollected*MemProcentBG
  ELSE
     call get_currently_available_memory(MemInGBCollected)
     maxsize = MemInGBCollected*MemProcentSTD2
  ENDIF
  
  !===========================================================
  !   Determine Scheme to Use (AllReduce, Bcast Method)
  !===========================================================
!  CALL LSTIMER('START ',TS3,TE3,LUPRI)

  IF(master)THEN
     IF(DECinfo%RIMP2ForcePDMCalpha)THEN
        PerformReduction = .FALSE.
        IF(numnodes.EQ.1)THEN           
           PerformReduction = .TRUE.
        ENDIF
     ELSE
        !maxsize = max number of floating point elements (Calpha,alphaCD3,alphaCDfull)
        SizeCalpha = (nbasisAux+2*(nbasisAux/numnodes+1))*nocc*nvirt*8E-9_realk
        IF(SizeCalpha.LT.MemInGBCollected*MemProcentSTD2.OR.numnodes.EQ.1)THEN
           !Calpha can fit on all nodes Which means we can do a reduction.
           PerformReduction = .TRUE.
           WRITE(DECinfo%output,'(A,F8.1,A)')'RIUTIL: Full (alpha|cd) integral requires ',SizeCalpha,' GB'
           WRITE(DECinfo%output,'(A,F8.1,A)')'RIUTIL: Memory available                  ',MemInGBCollected,' GB'
        ELSE
           !Calpha cannot fit so we distribute this - which means more MPI communication.
           PerformReduction = .FALSE.
           !Determine number of nodes to use to construct Calpha. (use same to determine the MPI split)
        ENDIF
     ENDIF
#ifdef VAR_MPI
     call time_start_phase( PHASE_IDLE )
     call lsmpi_barrier(infpar%lg_comm)
     call time_start_phase( PHASE_COMM )
     call ls_mpibcast(PerformReduction,infpar%master,infpar%lg_comm)
     call time_start_phase( PHASE_WORK )
#endif
  ELSE
#ifdef VAR_MPI
     call time_start_phase( PHASE_IDLE )
     call lsmpi_barrier(infpar%lg_comm)
     call time_start_phase( PHASE_COMM )
     call ls_mpibcast(PerformReduction,infpar%master,infpar%lg_comm)
     call time_start_phase( PHASE_WORK )
#endif
     IF(PerformReduction)THEN
        !the master have enough space 
        SizeCalpha = nbasisAux*nocc*nvirt*8E-9_realk !mem needed in GB
        IF(SizeCalpha.GT.MemInGBCollected*MemProcentSTD2)THEN
           print*,'WARNING: Master have space for (alpha|cd) but slave do not'
           print*,'WARNING: Full (alpha|cd) integral requires ',SizeCalpha,' GB'
           print*,'WARNING: Memory available                  ',MemInGBCollected,' GB'
        ENDIF
     ENDIF
  ENDIF

!  CALL LSTIMER('Calpha1',TS3,TE3,LUPRI)

  !===========================================================
  !   Determine Sizes1: used to calc 3 center integrals
  !===========================================================

  IF(CollaborateWithSlaves)then 
     !all nodes have info about all nodes 
     call mem_alloc(nbasisAuxMPI,numnodes,'RIUTIL1:nbasisAuxMPI')  !number of Aux basis func assigned to rank
     nbasisAuxMPI = 0 
     call mem_alloc(nAtomsMPI,numnodes,'RIUTIL1:nAtomsMPI')        !atoms assign to rank
     call mem_alloc(startAuxMPI,nAtomsAux,numnodes,'RIUTIL1:startAuxMPI')  !startindex in full (nbasisAux)
     call mem_alloc(AtomsMPI,nAtomsAux,numnodes,'RIUTIL1:AtomsMPI')!identity of atoms in full molecule
     call mem_alloc(nAuxMPI,nAtomsAux,numnodes,'RIUTIL1:nAuxMPI')  !nauxBasis functions for each of the nAtomsMPI
     IF(DECinfo%FullAuxAtomicExtent)THEN   
        call getRIbasisMPI(mylsitem%INPUT%AUXMOLECULE,nAtomsAux,numnodes,&
             & nbasisAuxMPI,startAuxMPI,AtomsMPI,nAtomsMPI,nAuxMPI)
     ELSE
        call getRIbasisMPI(mylsitem%SETTING%MOLECULE(1)%p,nAtomsAux,numnodes,&
             & nbasisAuxMPI,startAuxMPI,AtomsMPI,nAtomsMPI,nAuxMPI)
     ENDIF
     MynAtomsMPI = nAtomsMPI(mynum+1)
     MynbasisAuxMPI = nbasisAuxMPI(mynum+1)
     rimp2_nodtot = 0 
     DO I = 1,numnodes
        IF(nbasisAuxMPI(I).GT.0) rimp2_nodtot = rimp2_nodtot + 1
     ENDDO
  ELSE
     MynbasisAuxMPI = nbasisAux     
     rimp2_nodtot = numnodes
  ENDIF

!  CALL LSTIMER('Calpha2',TS3,TE3,LUPRI)
  
  !=====================================================================================
  ! Master Obtains (alpha|beta) ERI in Auxiliary Basis 
  !=====================================================================================
  IF(AlphaBetaDecompCreate)THEN

     IF(master)THEN
        IF(use_bg_buf)THEN
           call mem_pseudo_alloc(AlphaBeta,nbasisAux*i8,nbasisAux*i8)
        ELSE
           call mem_alloc(AlphaBeta,nbasisAux,nbasisAux,'RIUTIL1:AlphaBeta')
        ENDIF
!        CALL LSTIMER('START ',TS3,TE3,LUPRI,FORCEPRINT)
        IF(DECinfo%FullAuxAtomicExtent)THEN
           molecule1 => mylsitem%SETTING%MOLECULE(1)%p
           molecule2 => mylsitem%SETTING%MOLECULE(2)%p
           molecule3 => mylsitem%SETTING%MOLECULE(3)%p
           molecule4 => mylsitem%SETTING%MOLECULE(4)%p
           mylsitem%SETTING%MOLECULE(1)%p => mylsitem%INPUT%AUXMOLECULE
           mylsitem%SETTING%MOLECULE(2)%p => mylsitem%INPUT%AUXMOLECULE
           mylsitem%SETTING%MOLECULE(3)%p => mylsitem%INPUT%AUXMOLECULE
           mylsitem%SETTING%MOLECULE(4)%p => mylsitem%INPUT%AUXMOLECULE
        ENDIF
        IF(present(Oper))THEN
           call II_get_RI_AlphaBeta_2centerInt(DECinfo%output,DECinfo%output,&
                & AlphaBeta,mylsitem%setting,nbasisAux,Oper)
        ELSE
           call II_get_RI_AlphaBeta_2centerInt(DECinfo%output,DECinfo%output,&
                & AlphaBeta,mylsitem%setting,nbasisAux)
        ENDIF
        IF(DECinfo%FullAuxAtomicExtent)THEN
           mylsitem%SETTING%MOLECULE(1)%p => molecule1
           mylsitem%SETTING%MOLECULE(2)%p => molecule2
           mylsitem%SETTING%MOLECULE(3)%p => molecule3
           mylsitem%SETTING%MOLECULE(4)%p => molecule4
        ENDIF
        
!        CALL LSTIMER('AlphaBeta ',TS3,TE3,LUPRI,FORCEPRINT)
        IF(SymDecomp)THEN
           ! Create the inverse square root AlphaBeta = (alpha|beta)^(-1/2)
           ! Warning the inverse is not unique so in order to make sure all slaves have the same
           ! inverse matrix we calculate it on the master a BCAST to slaves
           call lowdin_diag_S_minus_sqrt(nbasisAux, AlphaBeta,AlphaBetaDecomp, lupri)
        ELSE
           call lowdin_diag_S_minus1(nbasisAux, AlphaBeta,AlphaBetaDecomp, lupri)
        ENDIF
        IF(use_bg_buf)THEN
           call mem_pseudo_dealloc(AlphaBeta)
        ELSE
           call mem_dealloc(AlphaBeta)
        ENDIF
!        CALL LSTIMER('AlphaBetamSq ',TS3,TE3,LUPRI,FORCEPRINT)
#ifdef VAR_MPI
     ELSE
        !Slaves call the lsmpi_getIntegrals_Slave to participate in the 
        !construction of the (alpha|beta)
        call time_start_phase(PHASE_IDLE)
        call ls_mpibcast(dummyjob,infpar%master,infpar%lg_comm)
        IF(dummyjob.NE.LSGETINT)THEN
           call lsquit('MPI error in II_get_RI_AlphaBeta_2CenterInt',-1)
        ENDIF
        call lsmpi_getIntegrals_Slave(infpar%lg_comm)
        call time_start_phase(PHASE_WORK)
#endif
     ENDIF
#ifdef VAR_MPI
     call time_start_phase( PHASE_IDLE )
     call lsmpi_barrier(infpar%lg_comm)
     call time_start_phase( PHASE_COMM )
     call ls_mpibcast(AlphaBetaDecomp,nbasisAux,nbasisAux,infpar%master,infpar%lg_comm)
     call time_start_phase(PHASE_WORK)   
#endif
  ENDIF

  IF(CollaborateWithSlaves)then 
     IF(MynbasisAuxMPI.GT.0)THEN
        call mem_alloc(TMPAlphaBetaDecomp,MynbasisAuxMPI,nbasisAux,'RIUTIL1:TMPAlphaBetaDecomp')
        StartB2 = 0
        DO iAtomB=1,nAtomsMPI(mynum+1)
           StartB = startAuxMPI(iAtomB,mynum+1)
           nP = nAuxMPI(iAtomB,mynum+1)
           do I=1,nbasisAux           
              DO J=1,nP
                 TMPAlphaBetaDecomp(StartB2+J,I) = AlphaBetaDecomp(StartB+J,I)
              enddo
           enddo
           StartB2 = StartB2 + nP
        ENDDO
     ENDIF
     NBA = MynbasisAuxMPI
  ELSE
     NBA = nbasisAux
  ENDIF

  IF(NBA.EQ.0)WRITE(*,*)'Warning: NBA=0 some slaves are not doing anything.'
  IF(NBA.EQ.0)WRITE(lupri,*)'Warning: NBA=0 some slaves are not doing anything.'
  
  !=====================================================================================
  ! Obtain 3 center RI integrals (alpha,a,i) 
  !=====================================================================================

  IF(MynbasisAuxMPI.GT.0)THEN
     IF(use_bg_buf)THEN
        call mem_pseudo_alloc(Calpha,NBA*(i8*nvirt)*nocc)
     ENDIF
     IF(use_bg_buf)THEN
        MemInGBCollected = mem_get_bg_buf_free()*8.0E-9_realk
     ELSE
        call get_currently_available_memory(MemInGBCollected)
     ENDIF     
     maxsize = MemProcentSTD2*NINT(MemInGBCollected*0.125E9_realk)
     !maxsize = max number of floating point elements
     !allow to building of 3 center integral to use 60 procent of 
     !currently available memory
     
     !call mem_alloc(AlphaCD3,nbasisAux,nvirt,nocc)
     !It is very annoying but I allocated AlphaCD3 inside 
     !II_get_RI_AlphaCD_3centerInt2 due to memory concerns
     !This Part of the Code is MPI/OpenMP parallel and AlphaCD3 
     !will have the dimensions (MynbasisAuxMPI,nvirt,nocc) 
     !nbasisAuxMPI is nbasisAux divided out on the nodes so roughly 
     !nbasisAuxMPI = nbasisAux/numnodes
     IF(DECinfo%FullAuxAtomicExtent)THEN
        molecule1 => mylsitem%SETTING%MOLECULE(1)%p
        molecule2 => mylsitem%SETTING%MOLECULE(2)%p
        mylsitem%SETTING%MOLECULE(1)%p => mylsitem%INPUT%AUXMOLECULE
        mylsitem%SETTING%MOLECULE(2)%p => mylsitem%INPUT%AUXMOLECULE
     ENDIF
     IF(present(Oper))THEN
        call II_get_RI_AlphaCD_3centerInt2(DECinfo%output,DECinfo%output,&
             & AlphaCD3,mylsitem%setting,nbasisAux,nbasis,&
             & nvirt,nocc,Cvirt,Cocc,maxsize,mynum,numnodes,use_bg_buf,Oper)
     ELSE
        call II_get_RI_AlphaCD_3centerInt2(DECinfo%output,DECinfo%output,&
             & AlphaCD3,mylsitem%setting,nbasisAux,nbasis,&
             & nvirt,nocc,Cvirt,Cocc,maxsize,mynum,numnodes,use_bg_buf)
     ENDIF
     IF(DECinfo%FullAuxAtomicExtent)THEN
        mylsitem%SETTING%MOLECULE(1)%p => molecule1
        mylsitem%SETTING%MOLECULE(2)%p => molecule2
     ENDIF
  ENDIF

  !=====================================================================================
  ! MPI scheme:  PerformReduction  or   a Bcast Routine
  !=====================================================================================

  IF(PerformReduction)THEN

     !=====================================================================================
     ! MPI scheme:  PerformReduction
     !=====================================================================================
     WRITE(DECinfo%output,'(A)')'RIMP2 Calpha Scheme 1: Using Allreduce on (alpha|cd) integral'
     IF(CollaborateWithSlaves)then 
        IF(use_bg_buf)THEN
           call mem_pseudo_alloc(alphaCDFull,nbasisAux*i8,nvirt*i8,nocc*i8)
        ELSE
           call mem_alloc(alphaCDFull,nbasisAux,nvirt,nocc,'RIUTIL1:alphaCDFull')
        ENDIF
        n8 = nbasisAux*nocc*nvirt
        call ls_dzero8(alphaCDFull,n8)
        IF(MynbasisAuxMPI.GT.0)THEN
           call PlugInToalphaCDFull(mynum,nAtomsMPI,startAuxMPI,nocc,nvirt,nAuxMPI,&
                & alphaCDFull,alphaCD3,nbasisAux,MynbasisAuxMPI,numnodes,nAtomsAux)
           IF(.NOT.use_bg_buf)THEN
              call mem_dealloc(alphaCD3)
           ENDIF
        ENDIF
#ifdef VAR_MPI
        call time_start_phase( PHASE_IDLE )
        call lsmpi_barrier(infpar%lg_comm)
        call time_start_phase( PHASE_COMM )
        call lsmpi_allreduce(alphaCDFull,nbasisAux,nvirt,nocc,infpar%lg_comm)
        call time_start_phase( PHASE_WORK )
#endif
        IF(MynbasisAuxMPI.GT.0)THEN
           !Calpha = TMPAlphaBetaDecomp(NBA,nbasisAux)*(nbasisAux,nvirt,nocc)
           M =  NBA              !rows of Output Matrix
           N =  nvirt*nocc       !columns of Output Matrix
           K =  nbasisAux        !summation dimension
           IF(.NOT.use_bg_buf)THEN
              call mem_alloc(Calpha,NBA*(i8*nvirt)*nocc,'RIUTIL1:Calpha3')
           ENDIF
           call dgemm('N','N',M,N,K,1.0E0_realk,TMPAlphaBetaDecomp,&
                & M,alphaCDFull,K,0.0E0_realk,Calpha,M)
           IF(use_bg_buf)THEN
              call mem_pseudo_dealloc(alphaCDFull)
              call mem_pseudo_dealloc(alphaCD3)
           ELSE
              call mem_dealloc(alphaCDFull)
           ENDIF
           call mem_dealloc(TMPAlphaBetaDecomp)
        ELSE
           IF(use_bg_buf)THEN
              call mem_pseudo_dealloc(alphaCDFull)
           ELSE
              call mem_dealloc(alphaCDFull)
           ENDIF
        ENDIF
     ELSE
        !Serial version
        M =  NBA              !rows of Output Matrix
        N =  nvirt*nocc       !columns of Output Matrix
        K =  nbasisAux        !summation dimension
        IF(.NOT.use_bg_buf)THEN
           call mem_alloc(Calpha,NBA*(i8*nvirt)*nocc,'RIUTIL1:Calpha4')
        ENDIF
        call dgemm('N','N',M,N,K,1.0E0_realk,AlphaBetaDecomp,&
             & M,AlphaCD3,K,0.0E0_realk,Calpha,M)
        IF(use_bg_buf)THEN
           call mem_pseudo_dealloc(AlphaCD3)
        ELSE
           call mem_dealloc(AlphaCD3)
        ENDIF
     ENDIF
  ELSE
     !=====================================================================================
     ! MPI scheme:  Bcast Routine
     !=====================================================================================
     nsize = NBA*nvirt*nocc
     call ls_dzero8(Calpha,nsize)
     DO inode = 1,rimp2_nodtot
        IF(mynum.EQ.inode-1)THEN
           nbuf1 = nbasisAuxMPI(mynum+1)
           nbuf2 = nvirt
           nbuf3 = nocc
           IF(nbuf1.GT.0)THEN                  
#ifdef VAR_MPI
              call time_start_phase( PHASE_IDLE )
              call lsmpi_barrier(infpar%lg_comm)
              call time_start_phase( PHASE_COMM )
              node = mynum
              call ls_mpibcast(AlphaCD3,nbuf1,nbuf2,nbuf3,node,infpar%lg_comm)
#endif
              call RIMP2_buildOwnCalphaFromAlphaCD(nocc,nvirt,mynum,numnodes,&
                   & natomsAux,NBA,MynbasisAuxMPI,nAtomsMPI,startAuxMPI,nAuxMPI,&
                   & AlphaCD3,Calpha,TMPAlphaBetaDecomp,nbasisAux)
              IF(use_bg_buf)THEN
                 call mem_pseudo_dealloc(AlphaCD3)
              ELSE
                 call mem_dealloc(AlphaCD3)
              ENDIF
           ENDIF
        ELSE
           nbuf1 = nbasisAuxMPI(inode)
           nbuf2 = nvirt
           nbuf3 = nocc
           node = inode-1
           IF(nbuf1.GT.0)THEN
              !recieve
              IF(use_bg_buf)THEN
                 call mem_pseudo_alloc(AlphaCD5,nbasisAuxMPI(inode)*i8,nvirt*i8,nocc*i8)
              ELSE
                 call mem_alloc(AlphaCD5,nbasisAuxMPI(inode),nvirt,nocc,'RIUTIL1:AlphaCD5')
              ENDIF
#ifdef VAR_MPI
              call time_start_phase( PHASE_IDLE )
              call lsmpi_barrier(infpar%lg_comm)
              call time_start_phase( PHASE_COMM )
              call ls_mpibcast(AlphaCD5,nbuf1,nbuf2,nbuf3,node,infpar%lg_comm)
              call time_start_phase( PHASE_WORK )
#endif
              IF(MynbasisAuxMPI.GT.0)THEN
                 myOriginalRank = inode-1
                 OriginalRanknbasisAuxMPI = nbasisAuxMPI(inode)
                 call RIMP2_buildCalphaContFromAlphaCD(nocc,nvirt,myOriginalRank,&
                      & numnodes,natomsAux,OriginalRanknbasisAuxMPI,&
                      & nAtomsMPI,startAuxMPI,nAuxMPI,AlphaCD5,&
                      & Calpha,TMPAlphaBetaDecomp,nbasisAux,NBA)
              ENDIF
              IF(use_bg_buf)THEN
                 call mem_pseudo_dealloc(AlphaCD5)
              ELSE
                 call mem_dealloc(AlphaCD5)
              ENDIF
           ENDIF
        ENDIF
     ENDDO
     IF(MynbasisAuxMPI.GT.0)THEN
        call mem_dealloc(TMPAlphaBetaDecomp)
     ENDIF
  ENDIF
!  CALL LSTIMER('Calpha6',TS3,TE3,LUPRI)
  IF(CollaborateWithSlaves)then 
     call mem_dealloc(nbasisAuxMPI)
     call mem_dealloc(startAuxMPI)
     call mem_dealloc(nAtomsMPI)
     call mem_dealloc(nAuxMPI)
     call mem_dealloc(AtomsMPI) !not used in this subroutine 
  ENDIF
!  call sleep(mynum*5)
!  PRINT*,'MynbasisAuxMPI2',MynbasisAuxMPI2
!  WRITE(6,*)'Final Calph(NBA=',NBA,',nvirt=',nvirt,',nocc=',nocc,')'
!  WRITE(6,*)'Print Subset Final Calph(NBA=',NBA,',1:4)  MYNUM',MYNUM
!  call ls_output(Calpha,1,NBA,1,4,NBA,nvirt*nocc,1,6)

end subroutine Build_CalphaMO

!This subroutine calculates the DEC-RI-MP2 gradient contribution:
!the derivatie of the 3 term energy contribution
!sum_{a,i,b,j} C(alpha,a,i) (alpha|bj) Thetha(a,i,b,j) +
!sum_{a,i,b,j} (ai|alpha) C(alpha,b,j) Thetha(a,i,b,j) -
!sum_{a,i,b,j} C(alpha,a,i) (alpha|beta) C(beta,b,j) Thetha(a,i,b,j)
! =
! the 6 term gradient contribution 
!sum_{a,i,b,j} C(alpha,a,i) (alpha^x|bj) Thetha(a,i,b,j) +
!sum_{a,i,b,j} C(alpha,a,i) (alpha|(bj)^x) Thetha(a,i,b,j) + 
!sum_{a,i,b,j} ((ai)^x|alpha) C(alpha,b,j) Thetha(a,i,b,j) + 
!sum_{a,i,b,j} (ai|alpha^x) C(alpha,b,j) Thetha(a,i,b,j) - 
!sum_{a,i,b,j} C(alpha,a,i) (alpha^x|beta) C(beta,b,j) Thetha(a,i,b,j) -
!sum_{a,i,b,j} C(alpha,a,i) (alpha|beta^x) C(beta,b,j) Thetha(a,i,b,j)
!due to symmetry this can be written as A,B,C (the last 2 terms are collected into C)
! A. C(alpha,a,i) (alpha^x|bj) Thetha(a,i,b,j) +
! B. C(alpha,a,i) (alpha|(bj)^x) Thetha(a,i,b,j) + 
! C. - (P|Q)^x*Cpq(P,Q) 
! However we do the evaluation in AO basis so it becomes
! A. (P^x|bj)*CalphaTheta(P,b,j)
! B. (P|(beta nu)^x)*Cvirt(beta,b)*Cocc(nu,J)*CalphaTheta(P,b,j)
! C. - (P|Q)^x*Cpq(P,Q) 
! using the following intermediate
! CalphaTheta(P,b,j) = C(P,a,i) * Thetha(a,i,b,j)
! Cpq = CalphaTheta(P,b,j)*C(Q,b,j)
subroutine Build_RIMP2grad(myLSitem,master,nbasis,nbasisAux,LUPRI,FORCEPRINT,&
     & CollaborateWithSlaves,Cvirt,nvirt,Cocc,nocc,mynum,numnodes,nAtomsAux,&
     & natoms,ThetaOcc,RIMP2grad,dopair_occ,use_bg_buf)
  implicit none
  type(lsitem), intent(inout) :: mylsitem
  integer,intent(in) :: nAtomsAux,nocc,nvirt,natoms
  integer,intent(in) :: nbasisAux,LUPRI,nbasis,mynum,numnodes
  logical,intent(in) :: master,FORCEPRINT,CollaborateWithSlaves
  logical,intent(in) :: dopair_occ(nocc,nocc),use_bg_buf
  real(realk),intent(in) :: Cocc(nbasis,nocc),Cvirt(nbasis,nvirt)
  real(realk),intent(inout) :: RIMP2grad(3*natoms)
  real(realk),intent(inout) :: ThetaOcc(nvirt*(nocc*i8*nocc)*nvirt)  
  !local variables
  real(realk) :: AlphaBetaDecomp(nbasisAux,nbasisAux),maxsize
  real(realk),pointer :: Calpha(:),CalphaTheta(:),AlphaBetaDeriv(:,:,:)
  real(realk),pointer :: Cpq(:,:),CalphaTmp(:)
  logical :: SymDecomp,AlphaBetaDecompCreate,MemreducedVersion
  integer(kind=8) :: nsize,natoms8,nbasisAux8
  integer :: MynbasisAuxMPI,MYNATOMSMPI,I,Oper,M,N,K,NBA
  integer,pointer :: nbasisAuxMPI(:),startAuxMPI(:,:),AtomsMPI(:,:),nAtomsMPI(:),nAuxMPI(:,:)
  integer :: inode,myOriginalRank,MynbasisAuxMPI2,nbasisAuxMPI2(numnodes),iatom
  integer(kind=ls_mpik) :: node 

  nullify(Cpq)
  nullify(Calpha)
  nullify(CalphaTheta)
  nullify(CalphaTmp)
  nullify(AlphaBetaDeriv)
!  real(realk) :: RIMP2gradC(3*natoms)
  natoms8 = natoms
  nbasisAux8 = nbasisAux  
  Oper = CoulombOperator
  SymDecomp = .FALSE.
  AlphaBetaDecompCreate = .TRUE.
  !===========================================================
  !   Determine Sizes1: used to calc 3 center integrals
  !===========================================================
  IF(CollaborateWithSlaves)then 
     !all nodes have info about all nodes 
     call mem_alloc(nbasisAuxMPI,numnodes,'RIGRAD:nbasisAuxMPI')   !number of Aux basis func assigned to rank
     nbasisAuxMPI = 0 
     call mem_alloc(nAtomsMPI,numnodes,'RIGRAD:nAtomsMPI')         !atoms assign to rank
     call mem_alloc(startAuxMPI,nAtomsAux,numnodes,'RIGRAD:startAuxMPI')  !startindex in full (nbasisAux)
     call mem_alloc(AtomsMPI,nAtomsAux,numnodes,'RIGRAD:AtomsMPI') !identity of atoms in full molecule
     call mem_alloc(nAuxMPI,nAtomsAux,numnodes,'RIGRAD:nAuxMPI')   !nauxBasis functions for each of the nAtomsMPI
     IF(DECinfo%FullAuxAtomicExtent)THEN   
        call getRIbasisMPI(mylsitem%INPUT%AUXMOLECULE,nAtomsAux,numnodes,&
             & nbasisAuxMPI,startAuxMPI,AtomsMPI,nAtomsMPI,nAuxMPI)
     ELSE
        call getRIbasisMPI(mylsitem%SETTING%MOLECULE(1)%p,nAtomsAux,numnodes,&
             & nbasisAuxMPI,startAuxMPI,AtomsMPI,nAtomsMPI,nAuxMPI)
     ENDIF
     MynAtomsMPI = nAtomsMPI(mynum+1)
     MynbasisAuxMPI = nbasisAuxMPI(mynum+1)
     call mem_dealloc(AtomsMPI) !not used in this subroutine 
  ELSE
     MynbasisAuxMPI = nbasisAux     
  ENDIF
  
  !1. build Calpha(P,a,i) = (P|Q)^-1 (Q|ai)
  ! Note this is (nbasisAuxMPI(mynum+1),nvirtAOS,noccEOS) so fairly small quantity 
  ! we assume this fits on node. 
  call Build_CalphaMO(myLSitem,master,nbasis,nbasisAux,LUPRI,FORCEPRINT,&
       & CollaborateWithSlaves,Cvirt,nvirt,Cocc,nocc,mynum,numnodes,nAtomsAux,Calpha,&
       & NBA,AlphaBetaDecomp,AlphaBetaDecompCreate,SymDecomp,Oper,use_bg_buf)
  !2. Construct CalphaTheta(P,j,b) = Calpha(P,a,i) Theta(a,i,j,b)
  !  Size:  (nbasisAuxMPI(mynum+1),noccEOS,nvirtAOS)
  nsize = nvirt*nocc*MynbasisAuxMPI
  IF(MynbasisAuxMPI.GT.0)THEN
     IF(use_bg_buf)THEN
        call mem_pseudo_alloc(Cpq,nbasisAux*i8,MynbasisAuxMPI*i8)
        call mem_pseudo_alloc(CalphaTheta,nsize)
     ELSE
        call mem_alloc(CalphaTheta,nsize,'RIGRAD:CalphaTheta')
     ENDIF
  ENDIF
  !Build CalphaTheta(P,j,b) =  Calpha(P,a,i)*ThetaOcc(a,i,j,b)
  IF(MynbasisAuxMPI.GT.0)THEN
     IF(COUNT(dopair_occ).EQ.nocc*nocc)THEN
        !Atomic fragment
        M =  MynbasisAuxMPI   !rows of Output Matrix
        N =  nocc*nvirt       !columns of Output Matrix
        K =  nvirt*nocc       !summation dimension
        call DGEMM('N','N',M,N,K,1.0E0_realk,Calpha,M,ThetaOcc,K,0.0E0_realk,CalphaTheta,M)     
     ELSE
        !pair fragment more complicated due to dopair_occ
        !only contributions for i on center P and j on center Q and vise versa
        CALL BuildCalphaTheta(nocc,nvirt,MynbasisAuxMPI,Calpha,ThetaOcc,CalphaTheta,dopair_occ)
     ENDIF
  ENDIF

  IF(MynbasisAuxMPI.GT.0)THEN
     !3. Calculate 2 of 3 gradient contribution: 
     ! A. (P^x|bj)*CalphaTheta(P,b,j)
     ! B. (P|(beta nu)^x)*Cvirt(beta,b)*Cocc(nu,J)*CalphaTheta(P,b,j)
     call II_get_RIMP2_grad(LUPRI,LUPRI,RIMP2grad,Mylsitem%SETTING,&
          & nbasisAux,nbasis,nvirt,nocc,Cvirt,Cocc,mynum,numnodes,natoms,&
          & MynbasisAuxMPI,CalphaTheta,use_bg_buf)
  ELSE
     call ls_dzero8(RIMP2grad,3*natoms*i8)
  ENDIF
  !This only contains contributions from the Auxiliary functions assinged to this node. 
  !A reduction will performed at the end. 

#ifdef VAR_MPI
!  call lsmpi_reduction(RIMP2grad,3*natoms,infpar%master,infpar%lg_comm)
!  IF(master)THEN
!     print*,'RIMP2 GRAD A+B'
!     call ls_output(RIMP2grad,1,3,1,natoms,3,natoms,1,6)
!  ELSE
!     call ls_dzero8(RIMP2grad,3*natoms*i8)
!  ENDIF
#endif

  IF(numnodes.EQ.1)THEN
     ! Build Cpq(P,Q) = CalphaTheta(P,j,b)*Calpha(Q,j,b)  
     IF(.NOT.use_bg_buf)call mem_alloc(Cpq,nbasisAux,nbasisAux,'RIGRAD:Cpq')
     call ConstructCpq(nbasisAux,nocc,nvirt,Calpha,CalphaTheta,Cpq)
     IF(use_bg_buf)THEN
        call mem_pseudo_dealloc(CalphaTheta)
     ELSE
        call mem_dealloc(CalphaTheta)
        call mem_dealloc(Calpha)
     ENDIF
     !4. Calculate the remianing gradient contribution: CalphaTheta(P,b,j)*(P|Q)^x*Calpha(Q,b,j)
     ! Calculate (P|Q)^x Full Aux
     IF(use_bg_buf)THEN
        !here we allocate nbasisAux*nbasisAux*3*natoms in bagground buffer plus
        !nbasisAux*nbasisAux*3*natoms outside background buffer
        maxsize = mem_get_bg_buf_free()*8.0E-9_realk !mem available in GB
        MemreducedVersion = .FALSE.
        IF(maxsize.LT.2*nbasisAux*nbasisAux*3*natoms*8E-9_realk)THEN
           MemreducedVersion = .TRUE.
        ENDIF
        call get_currently_available_memory(maxsize) !mem available in GB
        IF(maxsize.LT.2*nbasisAux*nbasisAux*3*natoms*8E-9_realk)THEN
           MemreducedVersion = .TRUE.
        ENDIF
     ELSE
        call get_currently_available_memory(maxsize) !mem available in GB
        IF(maxsize.LT.3*nbasisAux*nbasisAux*3*natoms*8E-9_realk)THEN
           MemreducedVersion = .TRUE.
        ELSE
           MemreducedVersion = .FALSE.
        ENDIF
     ENDIF
     IF(MemreducedVersion)THEN
        !Memory reduced version
        IF(use_bg_buf)THEN
           call mem_pseudo_alloc(AlphaBetaDeriv,nbasisAux*i8,nbasisAux*i8,3*i8)
        ELSE
           call mem_alloc(AlphaBetaDeriv,nbasisAux,nbasisAux,3,'RIGRAD:AlphaBetaDerivM2')
        ENDIF
        DO IATOM=1,natoms
           call II_get_RI_AlphaBeta_geoderiv2CenterIntIatom(DECinfo%output,DECinfo%output,&
                & AlphaBetaDeriv,mylsitem%setting,nbasisAux,natoms,Iatom)
           ! Contract grad(x) = grad(x) - (P|Q)^x*Cpq(P,Q) using MPI on outer loop , OpenMP inner loop
           call get_PQ_RIMP2_gradIatom(Cpq,AlphaBetaDeriv,nbasisAux,natoms,RIMP2grad,iatom)
        ENDDO
     ELSE
        IF(use_bg_buf)THEN
           call mem_pseudo_alloc(AlphaBetaDeriv,nbasisAux*i8,nbasisAux*i8,3*natoms*i8)
        ELSE
           call mem_alloc(AlphaBetaDeriv,nbasisAux,nbasisAux,3*natoms,'RIGRAD:AlphaBetaDerivA')
        ENDIF
        call II_get_RI_AlphaBeta_geoderiv2CenterInt(DECinfo%output,DECinfo%output,&
             & AlphaBetaDeriv,mylsitem%setting,nbasisAux,natoms)
        ! Contract grad(x) = grad(x) - (P|Q)^x*Cpq(P,Q) using MPI on outer loop , OpenMP inner loop
        call get_PQ_RIMP2_grad(Cpq,AlphaBetaDeriv,nbasisAux,3*natoms,RIMP2grad)
     ENDIF
     IF(use_bg_buf)THEN
        call mem_pseudo_dealloc(AlphaBetaDeriv)
        call mem_pseudo_dealloc(Cpq)
        call mem_pseudo_dealloc(Calpha)
     ELSE
        call mem_dealloc(AlphaBetaDeriv)
        call mem_dealloc(Cpq)
     ENDIF
  ELSE
#ifdef VAR_MPI
     !We want to construct Cpq(P,Q) = Calpha(P,j,b)*CalphaTheta(Q,j,b)
     !However each node only have part of Calpha(Ppartial,j,b) and same part of 
     !CalphaTheta(Qpartial,j,b) so we broadcast Calpha(Ppartial,j,b)
     !building Cpq(Pfull,Qpartial) = sum_nodes Calpha(PpartialOnnode,j,b)*CalphaTheta(Qpartial,j,b)  
     !this is the part we need to calculate part of 
     !the remaining gradient contribution: Cpq(P,Q)*(P|Q)^x
     !meaning we do Cpq(Pfull,Qpartial)*(Pfull|Qpartial)^x
     !a reduction will give the full contribution. 

     IF(.NOT.use_bg_buf)THEN
        IF(MynbasisAuxMPI.GT.0)THEN   
           call mem_alloc(Cpq,nbasisAux,MynbasisAuxMPI,'RIGRAD:Cpq2')
        ENDIF
     ENDIF
     IF(MynbasisAuxMPI.GT.0)THEN   
        call ls_dzero8(Cpq,nbasisAux*MynbasisAuxMPI*i8)
     ENDIF
     DO inode = 1,numnodes
        nsize = nbasisAuxMPI(inode)*nvirt*nocc
        IF(nsize.GT.0)THEN   
           node = inode-1
           IF(mynum.EQ.inode-1)THEN
              !Bcast
              call ls_mpibcast(Calpha,nsize,node,infpar%lg_comm)
              call ConstructCpqMPI(nocc,nvirt,mynum,&
                   & numnodes,natoms,MynbasisAuxMPI,&
                   & nAtomsMPI,startAuxMPI,nAuxMPI,Calpha,&
                   & CalphaTheta,nbasisAux,MynbasisAuxMPI,Cpq)
           ELSE
              IF(use_bg_buf)THEN
                 call mem_pseudo_alloc(CalphaTmp,nsize)
              ELSE
                 call mem_alloc(CalphaTmp,nsize,'RIGRAD:CalphaTmp')
              ENDIF
              call ls_mpibcast(CalphaTmp,nsize,node,infpar%lg_comm)
              IF(MynbasisAuxMPI.GT.0)THEN   
                 myOriginalRank = inode-1
                 call ConstructCpqMPI(nocc,nvirt,myOriginalRank,&
                      & numnodes,natoms,nbasisAuxMPI(inode),&
                      & nAtomsMPI,startAuxMPI,nAuxMPI,CalphaTmp,&
                      & CalphaTheta,nbasisAux,MynbasisAuxMPI,Cpq)
              ENDIF
              IF(use_bg_buf)THEN
                 call mem_pseudo_dealloc(CalphaTmp)
              ELSE
                 call mem_dealloc(CalphaTmp)
              ENDIF
           ENDIF
        ENDIF
     ENDDO
     IF(MynbasisAuxMPI.GT.0)THEN   
        IF(use_bg_buf)THEN
           call mem_pseudo_dealloc(CalphaTheta)
        ELSE
           call mem_dealloc(CalphaTheta)
           call mem_dealloc(Calpha)
        ENDIF
     ENDIF
     !4. Calculate the remianing gradient contribution: CalphaTheta(P,b,j)*(P|Q)^x*Calpha(Q,b,j)
     ! Calculate (P|Q)^x Full Aux

     IF(use_bg_buf)THEN
        !here we allocate nbasisAux*nbasisAux*3*natoms in bagground buffer plus
        !nbasisAux*nbasisAux*3*natoms outside background buffer
        maxsize = mem_get_bg_buf_free()*8.0E-9_realk !mem available in GB
        MemreducedVersion = .FALSE.
        IF(maxsize.LT.2*nbasisAux*nbasisAux*3*natoms*8E-9_realk)THEN
           MemreducedVersion = .TRUE.
        ENDIF
        call get_currently_available_memory(maxsize) !mem available in GB
        IF(maxsize.LT.2*nbasisAux*nbasisAux*3*natoms*8E-9_realk)THEN
           MemreducedVersion = .TRUE.
        ENDIF
     ELSE
        call get_currently_available_memory(maxsize) !mem available in GB
        IF(maxsize.LT.3*nbasisAux*nbasisAux*3*natoms*8E-9_realk)THEN
           MemreducedVersion = .TRUE.
        ELSE
           MemreducedVersion = .FALSE.
        ENDIF
     ENDIF
     IF(MemreducedVersion)THEN
        !Memory reduced version
        IF(use_bg_buf)THEN
           call mem_pseudo_alloc(AlphaBetaDeriv,nbasisAux*i8,nbasisAux*i8,3*i8)
        ELSE
           call mem_alloc(AlphaBetaDeriv,nbasisAux,nbasisAux,3,'RIGRAD:AlphaBetaDerivM')
        ENDIF
        DO IATOM=1,natoms
           call II_get_RI_AlphaBeta_geoderiv2CenterIntIatom(DECinfo%output,DECinfo%output,&
                & AlphaBetaDeriv,mylsitem%setting,nbasisAux,natoms,Iatom)
           IF(MynbasisAuxMPI.GT.0)THEN   
              ! Contract grad(x) = grad(x) - (P|Q)^x*Cpq(P,Q) using MPI on outer loop , OpenMP inner loop
              call get_PQ_RIMP2_gradMPIiatom(Cpq,AlphaBetaDeriv,nbasisAux,MynbasisAuxMPI,RIMP2grad,&
                   & nAtoms,numnodes,nAtomsMPI,startAuxMPI,nAuxMPI,mynum,iatom)
           ENDIF
        ENDDO
     ELSE
        IF(use_bg_buf)THEN
           call mem_pseudo_alloc(AlphaBetaDeriv,nbasisAux*i8,nbasisAux*i8,3*natoms*i8)
        ELSE
           call mem_alloc(AlphaBetaDeriv,nbasisAux,nbasisAux,3*natoms,'RIGRAD:AlphaBetaDerivB')
        ENDIF
        call II_get_RI_AlphaBeta_geoderiv2CenterInt(DECinfo%output,DECinfo%output,&
             & AlphaBetaDeriv,mylsitem%setting,nbasisAux,natoms)
        IF(MynbasisAuxMPI.GT.0)THEN   
           ! Contract grad(x) = grad(x) - (P|Q)^x*Cpq(P,Q) using MPI on outer loop , OpenMP inner loop
           call get_PQ_RIMP2_gradMPI(Cpq,AlphaBetaDeriv,nbasisAux,MynbasisAuxMPI,3*natoms,RIMP2grad,&
                & nAtoms,numnodes,nAtomsMPI,startAuxMPI,nAuxMPI,mynum)
        ENDIF
     ENDIF
     IF(use_bg_buf)THEN
        call mem_pseudo_dealloc(AlphaBetaDeriv)
        IF(MynbasisAuxMPI.GT.0)THEN   
           call mem_pseudo_dealloc(Cpq)
           call mem_pseudo_dealloc(Calpha)
        ENDIF
     ELSE
        call mem_dealloc(AlphaBetaDeriv)
        IF(MynbasisAuxMPI.GT.0)THEN   
           call mem_dealloc(Cpq)
        ENDIF
     ENDIF
     !REDUCTION
     call lsmpi_reduction(RIMP2grad,3*natoms,infpar%master,infpar%lg_comm)
#else
     call lsquit('numnodes not equal to 1, but no MPI',-1)
#endif
  ENDIF

!  IF(mynum.EQ.0)THEN
!     print*,'RIMP2 GRAD A+B+C'
!     call ls_output(RIMP2grad,1,3,1,natoms,3,natoms,1,6)
!  ENDIF

  IF(CollaborateWithSlaves)then 
     call mem_dealloc(nbasisAuxMPI)
     call mem_dealloc(nAtomsMPI)
     call mem_dealloc(startAuxMPI)
     call mem_dealloc(nAuxMPI)
  ENDIF

end subroutine Build_RIMP2grad

subroutine ConstructCpq(nbasisAux,nocc,nvirt,Calpha,CalphaTheta,Cpq)
  implicit none
  integer,intent(in) :: nbasisAux,nocc,nvirt
  real(realk),intent(in) :: Calpha(nbasisAux,nvirt,nocc),CalphaTheta(nbasisAux,nocc,nvirt)
  real(realk),intent(inout) :: Cpq(nbasisAux,nbasisAux)
  !
  integer :: P,Q,I,A

  !$OMP PARALLEL DEFAULT(NONE) PRIVATE(P,Q,A,&
  !$OMP I) SHARED(nbasisAux,nocc,nvirt,Calpha,CalphaTheta,Cpq)
  !$OMP DO COLLAPSE(2)
  DO Q=1,nbasisAux
     DO P=1,nbasisAux
        Cpq(P,Q) = Calpha(P,1,1)*CalphaTheta(Q,1,1)
     ENDDO
  ENDDO
  !$OMP END DO 
  DO A=2,nvirt
     !$OMP DO COLLAPSE(2)
     DO Q=1,nbasisAux
        DO P=1,nbasisAux
           Cpq(P,Q) = Cpq(P,Q) + Calpha(P,A,1)*CalphaTheta(Q,1,A)
        ENDDO
     ENDDO
     !$OMP END DO 
  ENDDO
  DO I=2,nocc
     DO A=1,nvirt
        !$OMP DO COLLAPSE(2)
        DO Q=1,nbasisAux
           DO P=1,nbasisAux
              Cpq(P,Q) = Cpq(P,Q) + Calpha(P,A,I)*CalphaTheta(Q,I,A)
           ENDDO
        ENDDO
        !$OMP END DO 
     ENDDO
  ENDDO
  !$OMP END PARALLEL

end subroutine ConstructCpq

subroutine ConstructCpqMPI(nocc,nvirt,myOriginalRank,numnodes,natoms,&
     & nbasisAuxMPI,nAtomsMPI,startAuxMPI,nAuxMPI,CalphaTmp,CalphaTheta,&
     & nbasisAux,MynbasisAuxMPI,Cpq)
  implicit none
  integer,intent(in) :: nocc,nvirt,myOriginalRank,numnodes,natoms,nbasisAuxMPI
  integer,intent(in) :: nAtomsMPI(numnodes),nbasisAux,MynbasisAuxMPI
  integer,intent(in) :: startAuxMPI(nAtoms,numnodes)
  integer,intent(in) :: nAuxMPI(nAtoms,numnodes)
  real(realk),intent(in) :: CalphaTmp(nbasisAuxMPI,nvirt,nocc)
  real(realk),intent(in) :: CalphaTheta(MynbasisAuxMPI,nocc,nvirt)
  real(realk),intent(inout) :: Cpq(nbasisAux,MynbasisAuxMPI)
  !
  integer :: I,A,Q,startB,startB2,iatomB,P,nP
  !$OMP PARALLEL DEFAULT(NONE) PRIVATE(I,A,Q,startB,startB2,iatomB,nP,&
  !$OMP P) SHARED(nocc,nvirt,myOriginalRank,numnodes,natoms,nbasisAuxMPI,&
  !$OMP nAtomsMPI,startAuxMPI,nAuxMPI,CalphaTmp,CalphaTheta,Cpq,MynbasisAuxMPI)
  DO I=1,nocc
     DO A=1,nvirt
        startB2 = 0
        DO iAtomB=1,nAtomsMPI(myOriginalRank+1)
           StartB = startAuxMPI(iAtomB,myOriginalRank+1)
           nP = nAuxMPI(iAtomB,myOriginalRank+1)
           !$OMP DO COLLAPSE(2)
           DO Q=1,MynbasisAuxMPI
              DO P = 1,nP
                 Cpq(startB+P,Q) = Cpq(startB+P,Q) + CalphaTmp(startB2+P,A,I)*CalphaTheta(Q,I,A)
              ENDDO
           ENDDO
           !$OMP END DO
           startB2 = startB2 + nP
        ENDDO
     ENDDO
  ENDDO
  !$OMP END PARALLEL
end subroutine ConstructCpqMPI

subroutine BuildCalphaTheta(nocc,nvirt,MynbasisAuxMPI,Calpha,ThetaOcc,&
     & CalphaTheta,dopair_occ)
  implicit none
  integer,intent(in) :: nocc,nvirt,MynbasisAuxMPI
  real(realk),intent(in) :: Calpha(MynbasisAuxMPI,nvirt,nocc)
  real(realk),intent(in) :: ThetaOcc(nvirt,nocc,nocc,nvirt)
  real(realk),intent(inout) :: CalphaTheta(MynbasisAuxMPI,nocc,nvirt)
  logical,intent(in) :: dopair_occ(nocc,nocc)
  !local variables
  integer :: I,J,A,B,ALPHA
  real(realk) :: TMP(MynbasisAuxMPI),TMP2
  !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(I,J,A,B,ALPHA,TMP,&
  !$OMP TMP2) SHARED(nocc,nvirt,MynbasisAuxMPI,Calpha,ThetaOcc,CalphaTheta,&
  !$OMP dopair_occ)
  DO B=1,nvirt
     DO J=1,nocc
        DO ALPHA=1,MynbasisAuxMPI
           TMP(ALPHA) = 0.0E0_realk
        ENDDO        
        DO I=1,nocc
           IF(dopair_occ(I,J))THEN
              DO A=1,nvirt
                 TMP2 = ThetaOcc(A,I,J,B)
                 DO ALPHA=1,MynbasisAuxMPI
                    TMP(ALPHA) = TMP(ALPHA) + Calpha(ALPHA,A,I)*TMP2
                 ENDDO
              ENDDO
           ENDIF
        ENDDO
        DO ALPHA=1,MynbasisAuxMPI
           CalphaTheta(ALPHA,J,B) = TMP(ALPHA)
        ENDDO
     ENDDO
  ENDDO
  !OMP END PARALLEL DO
end subroutine BuildCalphaTheta

subroutine get_PQ_RIMP2_gradMPI(Cpq,AlphaBetaDeriv,nbasisAux,MynbasisAuxMPI,ngeoComp,RIMP2grad,&
     & nAtoms,numnodes,nAtomsMPI,startAuxMPI,nAuxMPI,mynum)
implicit none
integer :: nbasisAux,ngeoComp,nAtoms,numnodes,mynum
integer,intent(in) :: nAtomsMPI(numnodes),MynbasisAuxMPI
integer,intent(in) :: startAuxMPI(nAtoms,numnodes)
integer,intent(in) :: nAuxMPI(nAtoms,numnodes)
real(realk),intent(in) :: Cpq(nbasisAux,MynbasisAuxMPI)
real(realk),intent(in) :: AlphaBetaDeriv(nbasisAux,nbasisAux,ngeoComp)
real(realk),intent(inout) :: RIMP2grad(ngeoComp)
!
integer :: P,Q,X,startQ2,startQ,iAtomQ,nQ
real(realk) TMP

!$OMP PARALLEL DEFAULT(none) PRIVATE(P,Q,X,startQ2,startQ,iAtomQ,&
!$OMP nQ) SHARED(Cpq,AlphaBetaDeriv,nbasisAux,MynbasisAuxMPI,ngeoComp,&
!$OMP RIMP2grad,nAtoms,numnodes,nAtomsMPI,startAuxMPI,nAuxMPI,mynum,TMP)
DO X=1,ngeoComp
   !$OMP MASTER
   TMP = 0.0E0_realk
   !$OMP END MASTER
   !$OMP BARRIER 
   startQ2 = 0
   DO iAtomQ=1,nAtomsMPI(mynum+1)
      StartQ = startAuxMPI(iAtomQ,mynum+1) !global startindex
      nQ = nAuxMPI(iAtomQ,mynum+1)
      !$OMP DO COLLAPSE(2) REDUCTION(+:TMP)
      DO Q=1,nQ
         DO P = 1,nbasisAux
            TMP = TMP + Cpq(P,startQ2+Q)*AlphaBetaDeriv(P,startQ+Q,X)   
         ENDDO
      ENDDO
      !$OMP END DO
      startQ2 = startQ2 + nQ   
   ENDDO
   !$OMP MASTER
   RIMP2grad(X) = RIMP2grad(X) - TMP
   !$OMP END MASTER
ENDDO
!$OMP END PARALLEL

end subroutine get_PQ_RIMP2_gradMPI

!> \brief Calculates the gradient contribution from Cpq*(P|Q)^x for a specific atom MPI spec
!> \author Thomas Kjaergaard
!> \date 2015
subroutine get_PQ_RIMP2_gradMPIiatom(Cpq,AlphaBetaDeriv,nbasisAux,MynbasisAuxMPI,RIMP2grad,&
     & nAtoms,numnodes,nAtomsMPI,startAuxMPI,nAuxMPI,mynum,iatom)
implicit none
!> dimensions of aux basis, atoms, number of nodes, MPI rank, atom identification
integer :: nbasisAux,nAtoms,numnodes,mynum,iatom
!> number of atoms for the different MPI processors
integer,intent(in) :: nAtomsMPI(numnodes)
!> Aux dimensions belonging to this MPI rank
integer,intent(in) :: MynbasisAuxMPI
!> Aux starting index for givin atom and nodes
integer,intent(in) :: startAuxMPI(nAtoms,numnodes)
!> dimension of Aux starting index for given atom and nodes
integer,intent(in) :: nAuxMPI(nAtoms,numnodes)
!> The Cpq matrix 
real(realk),intent(in) :: Cpq(nbasisAux,MynbasisAuxMPI)
!> The geometrical derivative 2 center ERI integral for atom iatom
real(realk),intent(in) :: AlphaBetaDeriv(nbasisAux,nbasisAux,3)
!> The gradient (output)
real(realk),intent(inout) :: RIMP2grad(3,natoms)
!
integer :: P,Q,X,startQ2,startQ,iAtomQ,nQ
real(realk) TMP

!$OMP PARALLEL DEFAULT(none) PRIVATE(P,Q,X,startQ2,startQ,iAtomQ,&
!$OMP nQ) SHARED(Cpq,AlphaBetaDeriv,nbasisAux,MynbasisAuxMPI,iatom,&
!$OMP RIMP2grad,nAtoms,numnodes,nAtomsMPI,startAuxMPI,nAuxMPI,mynum,TMP)
DO X=1,3
   !$OMP MASTER
   TMP = 0.0E0_realk
   !$OMP END MASTER
   !$OMP BARRIER 
   startQ2 = 0
   DO iAtomQ=1,nAtomsMPI(mynum+1)
      StartQ = startAuxMPI(iAtomQ,mynum+1) !global startindex
      nQ = nAuxMPI(iAtomQ,mynum+1)
      !$OMP DO COLLAPSE(2) REDUCTION(+:TMP)
      DO Q=1,nQ
         DO P = 1,nbasisAux
            TMP = TMP + Cpq(P,startQ2+Q)*AlphaBetaDeriv(P,startQ+Q,X)   
         ENDDO
      ENDDO
      !$OMP END DO
      startQ2 = startQ2 + nQ   
   ENDDO
   !$OMP MASTER
   RIMP2grad(X,iatom) = RIMP2grad(X,iatom) - TMP
   !$OMP END MASTER
ENDDO
!$OMP END PARALLEL

end subroutine get_PQ_RIMP2_gradMPIiatom

subroutine get_PQ_RIMP2_grad(Cpq,AlphaBetaDeriv,nbasisAux,ngeoComp,RIMP2grad)
implicit none
integer :: nbasisAux,ngeoComp
real(realk),intent(in) :: Cpq(nbasisAux*nbasisAux),AlphaBetaDeriv(nbasisAux*nbasisAux,ngeoComp)
real(realk),intent(inout) :: RIMP2grad(ngeoComp)
!
integer :: P,X
real(realk) TMP

!$OMP PARALLEL DEFAULT(none) PRIVATE(P,X) SHARED(nbasisAux,ngeoComp,&
!$OMP Cpq,AlphaBetaDeriv,RIMP2grad,TMP)
DO X=1,ngeoComp
!$OMP MASTER
   TMP = 0.0E0_realk
!$OMP END MASTER
!$OMP BARRIER 
!$OMP DO REDUCTION(+:TMP)
   DO P=1,nbasisAux*nbasisAux
      TMP = TMP + Cpq(P)*AlphaBetaDeriv(P,X)   
   ENDDO
!$OMP END DO
!$OMP MASTER
   RIMP2grad(X) = RIMP2grad(X) - TMP
!$OMP END MASTER
ENDDO
!$OMP END PARALLEL

end subroutine get_PQ_RIMP2_grad

!> \brief Calculates the gradient contribution from Cpq*(P|Q)^x for a specific atom 
!> \author Thomas Kjaergaard
!> \date 2015
subroutine get_PQ_RIMP2_gradIatom(Cpq,AlphaBetaDeriv,nbasisAux,natoms,RIMP2grad,iatom)
implicit none
!> dimensions of aux basis, atoms, atom identification
integer :: nbasisAux,natoms,iatom
!> The Cpq matrix 
real(realk),intent(in) :: Cpq(nbasisAux*nbasisAux)
!> The geometrical derivative 2 center ERI integral for atom iatom
real(realk),intent(in) :: AlphaBetaDeriv(nbasisAux*nbasisAux,3)
!> The gradient (output)
real(realk),intent(inout) :: RIMP2grad(3,natoms)
!
integer :: P,X
real(realk) TMP

!$OMP PARALLEL DEFAULT(none) PRIVATE(P,X) SHARED(nbasisAux,iatom,&
!$OMP Cpq,AlphaBetaDeriv,RIMP2grad,TMP)
DO X=1,3
!$OMP MASTER
   TMP = 0.0E0_realk
!$OMP END MASTER
!$OMP BARRIER 
!$OMP DO REDUCTION(+:TMP)
   DO P=1,nbasisAux*nbasisAux
      TMP = TMP + Cpq(P)*AlphaBetaDeriv(P,X)   
   ENDDO
!$OMP END DO
!$OMP MASTER
   RIMP2grad(X,iatom) = RIMP2grad(X,iatom) - TMP
!$OMP END MASTER
ENDDO
!$OMP END PARALLEL

end subroutine get_PQ_RIMP2_gradIatom

subroutine BuilDUmatTmpRIF12(Umat,nAux,UmatTmp,NBA,NBA2,AuxMPIstartMy,iAuxMPIextraMy,&
     & AuxMPIstartMPI,iAuxMPIextraMPI)
  implicit none
  integer,intent(in) :: nAux,NBA,NBA2,AuxMPIstartMy,iAuxMPIextraMy,AuxMPIstartMPI,iAuxMPIextraMPI
  real(realk),intent(in) :: Umat(nAux,nAux)
  real(realk),intent(inout) :: UmatTmp(NBA,NBA2)
  !local variables                              
  integer :: J,I                                
  IF(iAuxMPIextraMy.EQ.0)THEN 
     do J=1,NBA2
        do I=1,NBA
           UmatTmp(I,J) = Umat(AuxMPIstartMy+I,AuxMPIstartMPI+J)
        enddo
     enddo
  ELSE
     do J=1,NBA2
        do I=1,NBA
           UmatTmp(I,J) = Umat(AuxMPIstartMy+I,AuxMPIstartMPI+J)
        enddo
        UmatTmp(NBA,J) = Umat(iAuxMPIextraMy,AuxMPIstartMPI+J) 
     enddo
  ENDIF
  IF(iAuxMPIextraMPI.NE.0)THEN
     IF(iAuxMPIextraMy.EQ.0)THEN
        do I=1,NBA
           UmatTmp(I,NBA2) = Umat(AuxMPIstartMy+I,iAuxMPIextraMPI)
        enddo
     ELSE
        do I=1,NBA
           UmatTmp(I,NBA2) = Umat(AuxMPIstartMy+I,iAuxMPIextraMPI) 
        enddo
        UmatTmp(NBA,NBA2) = Umat(iAuxMPIextraMy,iAuxMPIextraMPI)
     ENDIF
  ENDIF
end subroutine BuilDUmatTmpRIF12

!> purpose: This routine is a wrapper generate RI fitting coefficients in batches
!           over the molecular orbital indices (full_aux | batch_MO, batch_MO)
!           memory required: nx*dim1*dim2 + (nx/10)*(nb/4)*nb*2
!> author:  Pablo Baudin
!> date:    Jul. 2016
subroutine get_batch_of_Calpha_MO(nb,nx,dim1,dim2,trans1,trans2,Calpha,VPQ,create_VPQ,bg,lsit)

   implicit none

   !> number of basis functions and auxiliary basis functions
   integer, intent(in) :: nb, nx
   !> MO dimensions
   integer, intent(in) :: dim1, dim2
   !> transformation matrices from AO to MO
   real(realk), intent(in) :: trans1(nb,dim1), trans2(nb,dim2)
   !> The decompositon matrix (P|Q)^(-1/2)
   real(realk), intent(inout) :: VPQ(nx*nx)
   !> should we calculate VPQ
   logical, intent(in) :: create_VPQ
   !> fitting coefficients (from RI)
   real(realk), intent(inout) :: Calpha(nx,dim1,dim2)
   !> using background buffer?
   logical, intent(in) :: bg
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   !> local variables
   integer(kind=long) :: nsize, maxelements
   integer :: MetricOper, output
   real(realk), pointer :: Int3C(:), Int2C(:)
   real(realk) :: free_mem, factor, mem
   character :: intspec(5)

   output = DECinfo%output

   ! Set 3-center integrals specifications
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator

   nsize = int(nx*dim1*dim2,kind=long)
   if (bg) then
      call mem_pseudo_alloc(Int3C,nsize)
   else
      call mem_alloc(Int3C,nsize)
   end if

   ! calculate maxelements based on available memory
   ! -----------------------------------------------
   call get_currently_available_memory(free_mem)
   factor = 0.7_realk
   maxelements = nx*nb*nb
   mem = maxelements*8.0e-9_realk ! in GB
   do while (mem >= factor*free_mem) 
      maxelements = maxelements - 1
      mem = maxelements*8.0e-9_realk ! in GB
   end do

   !consider using Build_3CenterERI - requires MPI info
   call Build_3CenterERIB(lsit,nx,dim1,dim2,output,trans1,nb,trans2,nb,&
      & Int3C,intspec(1:4),bg,maxelements)

   if (create_VPQ) then
      call GetOperatorFromCharacter(MetricOper,intspec(5),lsit%Setting)

      ! get (A|B)^(-1/2)
      IF(DECinfo%RIMP2_lowdin)THEN
         if (bg) then
            call mem_pseudo_alloc(Int2C,int(nx*nx,kind=long))
         else
            call mem_alloc(Int2C,nx*nx)
         endif
         call II_get_RI_AlphaBeta_2centerInt(output,output,Int2C,lsit%setting,nx,MetricOper)
         call lowdin_diag_S_minus_sqrt(nx,Int2C,VPQ,output)
         if (bg) then
            call mem_pseudo_dealloc(Int2C)
         else
            call mem_dealloc(Int2C)
         endif
      else
         call II_get_RI_AlphaBeta_2centerInt(output,output,VPQ,lsit%setting,nx,MetricOper)
         call Get_InverseCholeskyFactor(nx,VPQ,output)
      end if
   end if

   !apply (A|B)^(-1/2) or equivalent
   call dgemm('n','n',nx,dim1*dim2,nx,1.0E0_realk,VPQ,nx,Int3C,nx,0.0E0_realk,Calpha,nx)

   if (bg) then
      call mem_pseudo_dealloc(Int3C)
   else
      call mem_dealloc(Int3C)
   end if

end subroutine get_batch_of_Calpha_MO

!> \brief Same as Build_3CenterERI but not MPI, calculates full aux dim
!> This is a non MPI code so that is can be called by slaves and master independently
!> It builds the integral (Paux| a i) 
!> \author T. Kjaergaard
!> \date 2016
subroutine Build_3CenterERIB(myLSitem,nbasisAux,nMO1,nMO2,LUPRI,&
     & CMO1,nbasis1,CMO2,nbasis2,BatchAlphaCD,intspec,use_bg_buf,maxelm)
  implicit none
  !> The LSitem that contains info about Basis, Molecule, etc. 
  type(lsitem), intent(inout) :: mylsitem
  !> The 2. dimensions of the transformation matrices CMO1(nbasis1,nMO1)
  integer,intent(in) :: nMO1
  !> The 2. dimensions of the transformation matrices CMO2(nbasis2,nMO2)
  integer,intent(in) :: nMO2
  !> The dimension of the auxiliary basis (center 1)
  integer,intent(in) :: nbasisAux
  !> The logical unit number for printing 
  integer,intent(in) :: LUPRI
  !> The 1. dimension of the transformation matrices CMO1(nbasis1,nMO1)
  integer,intent(in) :: nbasis1
  !> The 1. dimension of the transformation matrices CMO2(nbasis2,nMO2)
  integer,intent(in) :: nbasis2
  !> The transformation matrices
  real(realk),intent(in) :: CMO1(nbasis1,nMO1),CMO2(nbasis2,nMO2)
  !> The output integral array BatchAlphaCD(nbasisAux,nbasis1,nbasis2)
  real(realk),intent(inout) :: BatchAlphaCD(nbasisAux,nMO1,nMO2)
  !> AO int spec usually ('D','R','R','C') = (Aux,nbasis,nbasis) using Coulomb operator for operator
  character,intent(in) :: intspec(4) 
  !> Use background buffer ? 
  logical :: use_bg_buf
  !> Maximum number of double precision elements allowed to allocate
  integer(kind=8),intent(in) :: maxelm

  ! local variables
  integer :: MaxActualDimAlpha,MinAOAlphabatchSize
  integer :: MaxActualDimMu,MinAOMubatchSize
  integer :: MaxActualDimNu,MinAONubatchSize
  integer :: MaxAllowedDimAlpha,MaxAllowedDimMU,MaxAllowedDimNU
  integer :: alpha,alphaB,muB,nuB,iCenter
  integer :: nbatchesAlpha,nbatchesMu,nbatchesNu
  integer :: MuStart,Nustart,AlphaStart
  integer :: MuEnd,NuEnd,dimAlpha,dimMu,dimNu
  type(batchtoorb), pointer :: batch2orbAlpha(:),batch2orbMu(:),batch2orbNu(:)
  integer, pointer :: orb2batchAlpha(:), batchsizeAlpha(:), batchindexAlpha(:)
  integer, pointer :: orb2batchMu(:), batchsizeMu(:), batchindexMu(:)
  integer, pointer :: orb2batchNu(:), batchsizeNu(:), batchindexNu(:)
  integer, pointer :: batchdimAlpha(:),batchdimMu(:),batchdimNu(:)
  logical :: doscreen,FullRHS,NoBatching,FullAux,doscreenBatch,doscreenBatchAux
  TYPE(DECscreenITEM)   :: DecScreenRHS
  TYPE(DECscreenITEM)   :: DecScreenLHS
  Character  :: ScreenintSpec(5)
  integer(kind=8) :: dim1,dim2,dim3,IL
  integer :: I,off1,off2,M,N,K,idx,batchEmpty(1)
  real(realk),pointer :: tmpArray(:),tmpArrayMO1(:),tmpArrayMO2(:),CMO1muSpec(:)
  !Determine max allowed values based on Maxelm
  BatchAlphaCD = 0.0E0_realk

  IF(Maxelm.GT.nbasisAux*nbasis1*nbasis2)THEN
     MaxAllowedDimAlpha = nbasisAux
     MaxAllowedDimMU = nbasis1
     MaxAllowedDimNU = nbasis2
     FullRHS = .TRUE.
     NoBatching = .TRUE.
     FullAux = .TRUE.
  ELSE
     NoBatching = .FALSE.
     FullAux = .FALSE.
     !Determine minimum allowed values 
     call determine_maxBatchOrbitalsize(DECinfo%output,mylsitem%Setting,MinAOAlphabatchSize,intspec(1))
     IF(Maxelm.GT.MinAOAlphabatchSize*nbasis1*nbasis2)THEN
        !we batch the Alpha loop
        MaxAllowedDimMU = nbasis1
        MaxAllowedDimNU = nbasis2        
        MaxAllowedDimAlpha = Maxelm/(nbasis1*nbasis2)
        FullRHS = .TRUE.
     ELSE
        FullRHS = .FALSE.
        call determine_maxBatchOrbitalsize(DECinfo%output,mylsitem%Setting,MinAOMubatchSize,intspec(2))
        IF(Maxelm.GT.MinAOAlphabatchSize*MinAOMubatchSize*nbasis2)THEN
           !we batch the Alpha loop And Mu loop
           MaxAllowedDimMU = Maxelm/(MinAOAlphabatchSize*nbasis2)
           MaxAllowedDimNU = nbasis2    
           MaxAllowedDimAlpha = MinAOAlphabatchSize
        ELSE
           call lsquit('Not enough memory or implement batch of 3 indices',-1)
        ENDIF
     ENDIF
  ENDIF

  iCenter = 1
  call SetBatchInfo(batch2orbAlpha,orb2batchAlpha,batchsizeAlpha,batchindexAlpha,batchdimAlpha,&
       & iCenter,intspec(1),MaxAllowedDimAlpha,nbasisAux,MaxActualDimAlpha,nbatchesAlpha,mylsitem%setting)
  iCenter = 3
  call SetBatchInfo(batch2orbMu,orb2batchMu,batchsizeMu,batchindexMu,batchdimMu,&
       & iCenter,intspec(2),MaxAllowedDimMu,nbasis1,MaxActualDimMu,nbatchesMu,mylsitem%setting)
  iCenter = 4
  call SetBatchInfo(batch2orbNu,orb2batchNu,batchsizeNu,batchindexNu,batchdimNu,&
       & iCenter,intspec(3),MaxAllowedDimNu,nbasis2,MaxActualDimNu,nbatchesNu,mylsitem%setting)

!  print*,'Aux: MaxAllowedDimAlpha',MaxAllowedDimAlpha,'nbatchesAlpha',nbatchesAlpha
!  print*,'AO3: MaxAllowedDimMu',MaxAllowedDimMu,'nbatchesMu',nbatchesMu
!  print*,'AO4: MaxAllowedDimNu',MaxAllowedDimNu,'nbatchesNu',nbatchesNu

  doscreen = Mylsitem%Setting%scheme%cs_screen .or. Mylsitem%Setting%scheme%ps_screen
  ScreenINTSPEC(1)=intspec(1)
  ScreenINTSPEC(2)='E' !Empty
  ScreenINTSPEC(3)=intspec(1)
  ScreenINTSPEC(4)='E' !Empty
  ScreenINTSPEC(5)=intspec(4)
  !Makes DecScreenLHS%masterGabLHS (ALPHA 0|ALPHA 0), DecScreenLHS%masterGabRHS (ALPHA 0|ALPHA 0)
  !and allocate DecScreenLHS%batchGab(nbatchesAlpha,1)
  call II_precalc_DECScreenMat(DecScreenLHS,DECinfo%output,DECinfo%output,mylsitem%setting,&
       & nbatchesAlpha,1,ScreenINTSPEC,DECinfo%IntegralThreshold)
  
  ScreenINTSPEC(1)=intspec(2)
  ScreenINTSPEC(2)=intspec(3)
  ScreenINTSPEC(3)=intspec(2)
  ScreenINTSPEC(4)=intspec(3)
  ScreenINTSPEC(5)=intspec(4)
  !Makes DecScreenRHS%masterGabLHS (CD|CD) and DecScreenRHS%masterGabRHS (CD|CD)
  !and allocate DecScreenRHS%batchGab(nbatchesMu,nbatchesNu)
  call II_precalc_DECScreenMat(DecScreenRHS,DECinfo%output,DECinfo%output,mylsitem%setting,&
       & nbatchesMu,nbatchesNu,ScreenINTSPEC,DECinfo%IntegralThreshold)

  ScreenINTSPEC(1)=intspec(1)
  ScreenINTSPEC(2)='E' !Empty
  ScreenINTSPEC(3)=intspec(2)
  ScreenINTSPEC(4)=intspec(3)
  ScreenINTSPEC(5)=intspec(4)

  doscreenBatch = .FALSE.        
  doscreenBatchAux = .FALSE.        
  nullify(mylsitem%setting%LST_GAB_LHS)
  nullify(mylsitem%setting%LST_GAB_RHS)
  IF(doscreen)then
     !Makes RHS
     !WARNING ASSUMES intspec(2)=intspec(3)
     IF(ScreenINTSPEC(3).NE.ScreenINTSPEC(4))call lsquit('Error intspec batchscreenin ri_util',-1)
     call II_getBatchOrbitalScreen(DecScreenRHS,mylsitem%setting,&
          & nbasis1,nbatchesMu,nbatchesNu,&
          & batchsizeMu,batchsizeNu,batchindexMu,batchindexNu,&
          & batchdimMu,batchdimNu,ScreenINTSPEC,DECinfo%output,DECinfo%output,2)
     IF(FullRHS)THEN
        mylsitem%setting%LST_GAB_RHS => DECSCREENRHS%masterGabRHS
     ELSE
        doscreenBatch = .TRUE.        
     ENDIF

     !Makes LHS
     batchEmpty(1)=1
     call II_getBatchOrbitalScreen(DecScreenLHS,mylsitem%setting,&
          & nbasisAux,nbatchesAlpha,1,batchsizeAlpha,batchEmpty,&
          & batchindexAlpha,batchEmpty,batchdimAlpha,batchEmpty,&
          & ScreenINTSPEC,DECinfo%output,DECinfo%output,1)
     IF(FullAux)THEN
        mylsitem%setting%LST_GAB_LHS => DECSCREENLHS%masterGabLHS
     ELSE
        doscreenBatchAux = .TRUE.        
     ENDIF
  endif

  IF(NoBatching)THEN
     IF(nbatchesAlpha.NE.1)call lsquit('Build_3CenterERIB error1',-1)
     IF(nbatchesMu.NE.1)call lsquit('Build_3CenterERIB error2',-1)
     IF(nbatchesNu.NE.1)call lsquit('Build_3CenterERIB error3',-1)
  ENDIF
  
  dim1 = i8*MaxActualDimAlpha*MaxActualDimMu*MaxActualDimNu ! dimension for integral array
  dim2 = i8*MaxActualDimAlpha*MaxActualDimMu*nMO2           ! dimension for half transformed array
  dim3 = i8*MaxActualDimAlpha*nMO1*nMO2                     ! dimension for fully transformed array
  IF(use_bg_buf)THEN
     call mem_pseudo_alloc(tmpArray,dim1)
     call mem_pseudo_alloc(tmpArrayMO1,dim2)
     call mem_pseudo_alloc(tmpArrayMO2,dim3)
  ELSE
     call mem_alloc(tmpArray,dim1,'B3CERIB:tmpA')
     call mem_alloc(tmpArrayMO1,dim2,'B3CERIB:tmpAM1')
     call mem_alloc(tmpArrayMO2,dim3,'B3CERIB:tmpAM2')
  ENDIF
  BatchAlpha: do alphaB = 1,nbatchesAlpha  ! AO batches
     dimAlpha = batchdimAlpha(alphaB)                       ! Dimension of alpha batch
     AlphaStart = batch2orbAlpha(alphaB)%orbindex(1)        ! First index in alpha batch
!     AlphaEnd = batch2orbAlpha(alphaB)%orbindex(dimAlpha)   ! Last index in alpha batch
     !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(IL) SHARED(tmpArrayMO2,dimAlpha,nMO1,nMO2)
     do IL=1,dimAlpha*i8*nMO1*nMO2
        tmpArrayMO2(IL) = 0.0E0_realk
     enddo
     !$OMP END PARALLEL DO

     IF(doscreenBatchAux) mylsitem%setting%LST_GAB_LHS => DECSCREENLHS%batchGab(alphaB,1)%p

     BatchMu: do muB = 1,nbatchesMu  ! AO batches
        dimMu = batchdimMu(muB)                          ! Dimension of mu batch
        MuStart = batch2orbMu(muB)%orbindex(1)           ! First index in mu batch
        MuEnd = batch2orbMu(muB)%orbindex(dimMu)         ! Last index in mu batch
        
        IF(dimMu.NE.nbasis1)THEN    
           IF(use_bg_buf)THEN
              call mem_pseudo_alloc(CMO1muSpec,dimMu*nMO1*i8)
           ELSE
              call mem_alloc(CMO1muSpec,dimMu*nMO1,'CMO1SpecTK')
           ENDIF
!           print*,'buildMatSubBlock  '
           call buildMatSubBlock(CMO1muSpec,dimMu,nMO1,CMO1,nbasis1,MuStart,MuEnd)
!           print*,'CMO1muSpec'
!           call ls_output(CMO1muSpec,1,dimMu,1,nMO1,dimMu,nMO1,1,6)
        ENDIF

        BatchNu: do nuB = 1,nbatchesNu  ! AO batches
           dimNu = batchdimNu(nuB)                             ! Dimension of nu batch
           NuStart = batch2orbNu(nuB)%orbindex(1)              ! First index in nu batch
           NuEnd = batch2orbNu(nuB)%orbindex(dimNu)            ! Last index in nu batch
        
           IF(doscreenBatch) mylsitem%setting%LST_GAB_RHS => DECSCREENRHS%batchGab(muB,nuB)%p
           
           call II_GET_3CenterInt(DECinfo%output,DECinfo%output,mylsitem%SETTING,&
                & dimAlpha,dimMu,dimNu,tmpArray,batchindexAlpha(alphaB),&
                & batchindexMu(muB),batchindexNu(nuB),batchsizeAlpha(alphaB),&
                & batchsizeMu(muB),batchsizeNu(nuB),&
                & fullRHS,intSpec,DECinfo%IntegralThreshold,FullAux)

!           print*,'done II_GET_3CenterInt'

           !tmpArrayMO1(dimAlpha,dimMu,nMO2) = tmpArray(dimAlpha,dimMu,dimNu)*CMO2(dimNu,nMO2)
           M = dimAlpha*dimMu  !rows of Output Matrix
           N = nMO2            !columns of Output Matrix
           K = nbasis2         !summation dimension
           call dgemm('N','N',M,N,K,1.0E0_realk,tmpArray,M,CMO2,K,0.0E0_realk,tmpArrayMO1,M)
 
!           print*,'done DGEMM1 II_GET_3CenterInt'

           !tmpArrayMO2(dimAlpha,nMO1,nMO2) = tmpArrayMO1(dimAlpha,dimMu,nMO2)*CMO1(dimMu,nMO1)
           IF(dimMu.EQ.nbasis1)THEN    
              DO I=1,nMO2
                 off1 = 1+(I-1)*dimAlpha*nbasis1
                 off2 = 1+(I-1)*dimAlpha*nMO1
                 M = dimAlpha  !rows of Output Matrix
                 N = nMO1      !columns of Output Matrix
                 K = nbasis1   !summation dimension
                 call dgemm('N','N',M,N,K,1.0E0_realk,tmpArrayMO1(off1),M,CMO1,&
                      & K,0.0E0_realk,tmpArrayMO2(off2),M)
              ENDDO
           ELSE
              !tmpArrayMO2(dimAlpha,nMO1,nMO2) = tmpArrayMO1(dimAlpha,dimMu,nMO2)*CMO1(MuStart:MuEnd,nMO1)
              DO I=1,nMO2
                 off1 = 1+(I-1)*dimAlpha*dimMu
                 off2 = 1+(I-1)*dimAlpha*nMO1
                 M = dimAlpha  !rows of Output Matrix
                 N = nMO1      !columns of Output Matrix
                 K = dimMu     !summation dimension
                 call dgemm('N','N',M,N,K,1.0E0_realk,tmpArrayMO1(off1),M,CMO1MuSpec,&
                      & K,1.0E0_realk,tmpArrayMO2(off2),M)
              ENDDO
           ENDIF
!           print*,'done DGEMM2 II_GET_3CenterInt'
        ENDDO BatchNu
        IF(dimMu.NE.nbasis1)THEN    
           IF(use_bg_buf)THEN
              call mem_pseudo_dealloc(CMO1muSpec)
           ELSE
              call mem_dealloc(CMO1muSpec)
           ENDIF
        ENDIF
     ENDDO BatchMu
!     print*,'BatchAlphaCD    alphaB=',alphaB
!     call ls_output(tmpArrayMO2,1,MaxActualDimAlpha,1,4,MaxActualDimAlpha,4,1,6)

     !Add tmpArrayMO2 to array
!     print*,'done X1 II_GET_3CenterInt'
     call AddSub3CenterERI(nbasisAux,nMO1,nMO2,BatchAlphaCD,&
          & tmpArrayMO2,DimAlpha,AlphaStart)
     !     print*,'done X2 II_GET_3CenterInt'

!     print*,'BatchAlphaCD    alphaB=',alphaB
!     call ls_output(BatchAlphaCD,1,nbasisAux,1,4,nbasisAux,4,1,6)


  ENDDO BatchAlpha
  IF(use_bg_buf)THEN
     !order mattes!
     call mem_pseudo_dealloc(tmpArrayMO2)
     call mem_pseudo_dealloc(tmpArrayMO1)
     call mem_pseudo_dealloc(tmpArray)
  ELSE
     call mem_dealloc(tmpArrayMO2)
     call mem_dealloc(tmpArrayMO1)
     call mem_dealloc(tmpArray)
  ENDIF
  nullify(mylsitem%setting%LST_GAB_LHS)
  nullify(mylsitem%setting%LST_GAB_RHS)
  call free_decscreen(DECSCREENLHS)
  call free_decscreen(DECSCREENRHS)

  call mem_dealloc(orb2batchAlpha)
  call mem_dealloc(batchdimAlpha)
  call mem_dealloc(batchsizeAlpha)
  call mem_dealloc(batchindexAlpha)
  do idx=1,nbatchesAlpha
     call mem_dealloc(batch2orbAlpha(idx)%orbindex)
  end do
  call mem_dealloc(batch2orbAlpha)

  call mem_dealloc(orb2batchMu)
  call mem_dealloc(batchdimMu)
  call mem_dealloc(batchsizeMu)
  call mem_dealloc(batchindexMu)
  do idx=1,nbatchesMu
     call mem_dealloc(batch2orbMu(idx)%orbindex)
  end do
  call mem_dealloc(batch2orbMu)

  call mem_dealloc(orb2batchNu)
  call mem_dealloc(batchdimNu)
  call mem_dealloc(batchsizeNu)
  call mem_dealloc(batchindexNu)
  do idx=1,nbatchesNu
     call mem_dealloc(batch2orbNu(idx)%orbindex)
  end do
  call mem_dealloc(batch2orbNu)

!  print*,'done Build_3CenterERI'
end subroutine Build_3CenterERIB

!> \brief Determine number of auxiliary basis functions on this node. 
!> \author T. Kjaergaard
!> \date 2017
subroutine NBA_3CenterERI(nbasisAux,mynum,numnodes,CollaborateWithSlaves,TensorTiling3C,NBA)
  implicit none
  integer,intent(in) :: nbasisAux,mynum,numnodes
  logical,intent(in) :: CollaborateWithSlaves,TensorTiling3C
  integer,intent(inout) :: NBA
  integer :: nbasisAuxMPI2(numnodes)
  IF(CollaborateWithSlaves)THEN
     IF(TensorTiling3C)THEN
        !Master get remainder
        IF(mynum.EQ.0)THEN
           NBA = nbasisAux/numnodes + MOD(nbasisAux,numnodes)
        ELSE
           NBA = nbasisAux/numnodes
        ENDIF
     ELSE
        call BuildnAuxMPIUsedRI(nbasisAux,numnodes,nbasisAuxMPI2)
        NBA = nbasisAuxMPI2(mynum+1)
     ENDIF
  ELSE
     NBA = nbasisAux     
  ENDIF
end subroutine NBA_3CenterERI

!> \brief Builds the MO transformed 3 center integral (Paux| a i) should be called by all nodes
!> \author T. Kjaergaard
!> \date 2016
subroutine Build_3CenterERI(myLSitem,master,nbasis1,nbasis2,nbasisAux,LUPRI,FORCEPRINT,&
     & CollaborateWithSlaves,CMO1,nMO1,CMO2,nMO2,mynum,numnodes,AlphaCD,myNaux,&
     & intspec,use_bg_buf,noMOtrans1,nLen,BatchAuxStart,BatchAuxDim,nLen2,nAuxMPI,cublas_handleIN)
  implicit none
  !> cublas handle   
  type(c_ptr),optional :: cublas_handleIN
  !> The LSitem that contains info about Basis, Molecule, etc. 
  type(lsitem), intent(inout) :: mylsitem
  !> is this the master rank?
  logical,intent(in) :: master
  !> The logical unit number for printing 
  integer,intent(in) :: LUPRI
  !> The 1. dimension of the transformation matrices CMO1(nbasis1,nMO1)
  integer,intent(in) :: nbasis1
  !> The 1. dimension of the transformation matrices CMO2(nbasis2,nMO2)
  integer,intent(in) :: nbasis2
  !> Total dimension of the auxiliary basis (center 1)
  integer,intent(in) :: nbasisAux
  !> Should the timings be printed ? 
  logical,intent(in) :: FORCEPRINT
  !> are the local slaves ? 
  logical,intent(in) :: CollaborateWithSlaves
  !> Does not perform the transformation with CMO1(nbasis1,nMO1) so AlphaCD(nba,nbasis1,nMO2) 
  !please use a dummy variable CMO1(nbasis1,nMO1) with nMO1=nbasis1
  logical,intent(in) :: noMOtrans1
  !> The transformation matrices
  real(realk),intent(in) :: CMO1(nbasis1,nMO1),CMO2(nbasis2,nMO2)
  !> The 2. dimensions of the transformation matrices CMO1(nbasis1,nMO1)
  integer,intent(in) :: nMO1
  !> The 2. dimensions of the transformation matrices CMO2(nbasis2,nMO2)
  integer,intent(in) :: nMO2
!> The rank of the process (Master and Slaves all call this subroutine)
  integer,intent(in) :: mynum
  !> The number of nodes in the communicator 
  integer,intent(in) :: numnodes
  !> AO int spec usually ('D','R','R','C') = (Aux,nbasis,nbasis) using Coulomb operator for operator
  character,intent(in) :: intspec(4) 
  !> Use background buffer ? 
  logical,intent(in) :: use_bg_buf
  !> The output matrix AlphaCD(myNaux,nvirt,nocc) WARNING this will allocated in this routine
  real(realk),pointer :: AlphaCD(:)
  !> size of first dimension of AlphaCD(myNaux,nvirt,nocc)
  integer,intent(inout) :: myNaux
  !> dimension of BatchAuxStart,BatchAuxDim and number of auxblocks
  integer,intent(inout) :: nLen
  !> reference to full Aux dimensions
  integer,pointer :: BatchAuxStart(:,:),BatchAuxDim(:,:)
  integer,intent(inout) :: nAuxMPI(numnodes),nLen2(numnodes)
  ! local variables  
  integer(kind=8) :: maxelm ! maximum number of elements
  integer :: MaxActualDimAlpha,MinAOAlphabatchSize
  integer :: MaxActualDimMu,MinAOMubatchSize
  integer :: MaxActualDimNu,MinAONubatchSize
  integer :: MaxAllowedDimAlpha,MaxAllowedDimMU,MaxAllowedDimNU
  integer :: alpha,alphaB,muB,nuB,iCenter
  integer :: nbatchesAlpha,nbatchesMu,nbatchesNu
  integer :: MuStart,Nustart,AlphaStart
  integer :: MuEnd,NuEnd,dimAlpha,dimMu,dimNu
  type(batchtoorb), pointer :: batch2orbAlpha(:),batch2orbMu(:),batch2orbNu(:)
  integer, pointer :: orb2batchAlpha(:), batchsizeAlpha(:), batchindexAlpha(:)
  integer, pointer :: orb2batchMu(:), batchsizeMu(:), batchindexMu(:)
  integer, pointer :: orb2batchNu(:), batchsizeNu(:), batchindexNu(:)
  integer, pointer :: batchdimAlpha(:),batchdimMu(:),batchdimNu(:)
  logical :: doscreen,FullRHS,NoBatching,FullAux,doscreenBatch,doscreenBatchAux
  TYPE(DECscreenITEM)   :: DecScreenRHS
  TYPE(DECscreenITEM)   :: DecScreenLHS
  Character  :: ScreenintSpec(5)
  integer(kind=8) :: dim1,dim2,dim3,IL,Maxelm8,dim4
  integer :: I,off1,off2,M,N,K,idx(1),batchEmpty(1)
  integer :: MaxnAuxMPI
  real(realk),pointer :: tmpArray(:),tmpArrayMO1(:),tmpArrayMO2(:),CMO1muSpec(:)
  real(realk) :: CPUTIMEINT,WALLTIMEINT,CPUTIMEAO2MO,WALLTIMEAO2MO,fac2
  real(realk) :: CPUTIME1,WALLTIME1,CPUTIME2,WALLTIME2,CPUTIME3,WALLTIME3
  integer,pointer :: IndexToGlobal(:,:)
  real(realk) :: free_mem, factor
  integer(kind=8) :: oneK = 1024
#ifdef VAR_TIME
  CALL LS_GETTIM(CPUTIME1,WALLTIME1)
  CPUTIMEINT = 0.0E0_realk
  WALLTIMEINT = 0.0E0_realk
  CPUTIMEAO2MO = 0.0E0_realk
  WALLTIMEAO2MO = 0.0E0_realk
#endif
  factor = 0.9_realk 
  IF(use_bg_buf)THEN
     maxelm = NINT(mem_get_bg_buf_free()*factor)
  ELSE
     !free_mem is the number of GB available
     call get_currently_available_memory(free_mem)
     maxelm = NINT((factor*free_mem)/8.0E0_realk)*oneK*oneK*oneK
  ENDIF
  
  NoBatching = .FALSE.
  FullAux = .FALSE.
  !Determine minimum allowed values 
  call determine_maxBatchOrbitalsize(DECinfo%output,mylsitem%Setting,MinAOAlphabatchSize,intspec(1))
  dim1 = i8*MinAOAlphabatchSize*nbasis1*nbasis2    ! dimension for integral array
  dim2 = i8*MinAOAlphabatchSize*nbasis1*nMO2       ! dimension for half transformed array
  dim3 = i8*MinAOAlphabatchSize*nMO1*nMO2          ! dimension for fully transformed array
  dim4 = i8*(nbasisAux/numnodes+1)*nMO1*nMO2       ! dimension of output array

#ifdef VAR_MPI
  IF(CollaborateWithSlaves)THEN
     Maxelm8 = Maxelm
     call lsmpi_reduce_min(Maxelm8,infpar%master,infpar%lg_comm)
     call ls_mpibcast(Maxelm8,infpar%master,infpar%lg_comm)
     Maxelm = Maxelm8
  ENDIF
#endif
  IF(Maxelm.GT.dim1+dim2+dim3+dim4)THEN
     !we batch the Alpha loop only
     MaxAllowedDimMU = nbasis1
     MaxAllowedDimNU = nbasis2
     
     dim1 = Maxelm/(numnodes*4*(nbasis1*nbasis2+nbasis1*nMO2+nMO1*nMO2)) 
     MaxAllowedDimAlpha = MAX(MinAOAlphabatchSize,MIN(nbasisAux/(numnodes*4),dim1))
     FullRHS = .TRUE.
  ELSE
     !we also need to batch AO loop
     FullRHS = .FALSE.
     call determine_maxBatchOrbitalsize(DECinfo%output,mylsitem%Setting,MinAOMubatchSize,intspec(2))

     dim1 = i8*MinAOAlphabatchSize*MinAOMubatchSize*nbasis2  ! dimension for integral array
     dim2 = i8*MinAOAlphabatchSize*MinAOMubatchSize*nMO2     ! dimension for half transformed array
     dim3 = i8*MinAOAlphabatchSize*nMO1*nMO2                 ! dimension for fully transformed array
     dim4 = i8*(nbasisAux/numnodes+1)*nMO1*nMO2              ! dimension of output array
     IF(Maxelm.GT.dim1+dim2+dim3+dim4)THEN
        !we batch the Alpha loop And Mu loop
        MaxAllowedDimMU = MAX(MinAOMubatchSize,Maxelm/(numnodes*(MinAOAlphabatchSize*nbasis2+MinAOMubatchSize*nMO2+2*nMO1*nMO2)))
        MaxAllowedDimNU = nbasis2    
        MaxAllowedDimAlpha = MinAOAlphabatchSize
     ELSE
        print*,'memreq for integral array         ',dim1*8E-9_realk,' GB'
        print*,'memreq for half transformed array ',dim2*8E-9_realk,' GB'
        print*,'memreq for fully transformed array',dim3*8E-9_realk,' GB'
        print*,'mem available                     ',maxelm*8E-9_realk,' GB'
        call lsquit('Not enough memory or implement batch of 3 indices',-1)
     ENDIF
  ENDIF

  iCenter = 1
  call SetBatchInfo(batch2orbAlpha,orb2batchAlpha,batchsizeAlpha,batchindexAlpha,batchdimAlpha,&
       & iCenter,intspec(1),MaxAllowedDimAlpha,nbasisAux,MaxActualDimAlpha,nbatchesAlpha,mylsitem%setting)
  iCenter = 3
  call SetBatchInfo(batch2orbMu,orb2batchMu,batchsizeMu,batchindexMu,batchdimMu,&
       & iCenter,intspec(2),MaxAllowedDimMu,nbasis1,MaxActualDimMu,nbatchesMu,mylsitem%setting)
  iCenter = 4
  call SetBatchInfo(batch2orbNu,orb2batchNu,batchsizeNu,batchindexNu,batchdimNu,&
       & iCenter,intspec(3),MaxAllowedDimNu,nbasis2,MaxActualDimNu,nbatchesNu,mylsitem%setting)

!  print*,'Aux: MaxAllowedDimAlpha',MaxAllowedDimAlpha,'nbatchesAlpha',nbatchesAlpha
!  print*,'AO3: MaxAllowedDimMu',MaxAllowedDimMu,'nbatchesMu',nbatchesMu
!  print*,'AO4: MaxAllowedDimNu',MaxAllowedDimNu,'nbatchesNu',nbatchesNu

  doscreen = Mylsitem%Setting%scheme%cs_screen .or. Mylsitem%Setting%scheme%ps_screen
  ScreenINTSPEC(1)=intspec(1)
  ScreenINTSPEC(2)='E' !Empty
  ScreenINTSPEC(3)=intspec(1)
  ScreenINTSPEC(4)='E' !Empty
  ScreenINTSPEC(5)=intspec(4)
  !Makes DecScreenLHS%masterGabLHS (ALPHA 0|ALPHA 0), DecScreenLHS%masterGabRHS (ALPHA 0|ALPHA 0)
  !and allocate DecScreenLHS%batchGab(nbatchesAlpha,1)
  call II_precalc_DECScreenMat(DecScreenLHS,DECinfo%output,DECinfo%output,mylsitem%setting,&
       & nbatchesAlpha,1,ScreenINTSPEC,DECinfo%IntegralThreshold)
  
  ScreenINTSPEC(1)=intspec(2)
  ScreenINTSPEC(2)=intspec(3)
  ScreenINTSPEC(3)=intspec(2)
  ScreenINTSPEC(4)=intspec(3)
  ScreenINTSPEC(5)=intspec(4)
  !Makes DecScreenRHS%masterGabLHS (CD|CD) and DecScreenRHS%masterGabRHS (CD|CD)
  !and allocate DecScreenRHS%batchGab(nbatchesMu,nbatchesNu)
  call II_precalc_DECScreenMat(DecScreenRHS,DECinfo%output,DECinfo%output,mylsitem%setting,&
       & nbatchesMu,nbatchesNu,ScreenINTSPEC,DECinfo%IntegralThreshold)

  ScreenINTSPEC(1)=intspec(1)
  ScreenINTSPEC(2)='E' !Empty
  ScreenINTSPEC(3)=intspec(2)
  ScreenINTSPEC(4)=intspec(3)
  ScreenINTSPEC(5)=intspec(4)

  doscreenBatch = .FALSE.        
  doscreenBatchAux = .FALSE.        
  nullify(mylsitem%setting%LST_GAB_LHS)
  nullify(mylsitem%setting%LST_GAB_RHS)
  IF(doscreen)then
     !Makes RHS
     !WARNING ASSUMES intspec(2)=intspec(3)
     IF(ScreenINTSPEC(3).NE.ScreenINTSPEC(4))call lsquit('Error intspec batchscreenin ri_util',-1)
     call II_getBatchOrbitalScreen(DecScreenRHS,mylsitem%setting,&
          & nbasis1,nbatchesMu,nbatchesNu,&
          & batchsizeMu,batchsizeNu,batchindexMu,batchindexNu,&
          & batchdimMu,batchdimNu,ScreenINTSPEC,DECinfo%output,DECinfo%output,2)
     IF(FullRHS)THEN
        mylsitem%setting%LST_GAB_RHS => DECSCREENRHS%masterGabRHS
     ELSE
        doscreenBatch = .TRUE.        
     ENDIF

     !Makes LHS
     batchEmpty(1)=1
     call II_getBatchOrbitalScreen(DecScreenLHS,mylsitem%setting,&
          & nbasisAux,nbatchesAlpha,1,batchsizeAlpha,batchEmpty,&
          & batchindexAlpha,batchEmpty,batchdimAlpha,batchEmpty,&
          & ScreenINTSPEC,DECinfo%output,DECinfo%output,1)
!     IF(FullAux)THEN
!        mylsitem%setting%LST_GAB_LHS => DECSCREENLHS%masterGabLHS
!     ELSE
        doscreenBatchAux = .TRUE.        
!     ENDIF
  endif

  IF(NoBatching)THEN
     IF(nbatchesAlpha.NE.1)call lsquit('Build_3CenterERI error1',-1)
     IF(nbatchesMu.NE.1)call lsquit('Build_3CenterERI error2',-1)
     IF(nbatchesNu.NE.1)call lsquit('Build_3CenterERI error3',-1)
  ENDIF
  
  nLen2 = 0
  nAuxMPI = 0
  do alphaB = 1,nbatchesAlpha  ! AO batches
     dimAlpha = batchdimAlpha(alphaB)                       ! Dimension of alpha batch
     idx = MINLOC(nAuxMPI)
     nAuxMPI(idx(1)) = nAuxMPI(idx(1)) + dimAlpha
     nLen2(idx(1)) = nLen2(idx(1)) + 1
  enddo
  nLen = maxval(nlen2)
  MaxnAuxMPI = MAXVAL(nAuxMPI)
  !PSEUDO ALLOC IF BG_BUFFER
  myNaux = nAuxMPI(mynum+1)
  IF(use_bg_buf)THEN
     call mem_pseudo_alloc(AlphaCD,nAuxMPI(mynum+1)*nMO1*nMO2*i8)
  ELSE
     call mem_alloc(AlphaCD,nAuxMPI(mynum+1)*nMO1*nMO2,'RIUTIL3C: aCD')
  ENDIF

  dim1 = i8*MaxActualDimAlpha*MaxActualDimMu*MaxActualDimNu ! dimension for integral array
  dim2 = i8*MaxActualDimAlpha*MaxActualDimMu*nMO2           ! dimension for half transformed array
  dim3 = i8*MaxActualDimAlpha*nMO1*nMO2                     ! dimension for fully transformed array
  dim4 = i8*nAuxMPI(mynum+1)*nMO1*nMO2
!  print*,'integral array         ',dim1
!  print*,'half transformed array ',dim2
!  print*,'fully transformed array',dim3
!  print*,'Output Array           ',dim4
!  print*,'memreq for integral array         ',dim1*8E-9_realk,' GB'
!  print*,'memreq for half transformed array ',dim2*8E-9_realk,' GB'
!  print*,'memreq for fully transformed array',dim3*8E-9_realk,' GB'
!  print*,'memreq for output array           ',dim4*8E-9_realk,' GB'
  IF(use_bg_buf)THEN
     call mem_pseudo_alloc(tmpArray,dim1)
     call mem_pseudo_alloc(tmpArrayMO1,dim2)
     call mem_pseudo_alloc(tmpArrayMO2,dim3)
  ELSE
     call mem_alloc(tmpArray,dim1,'B3CERI:tmpA')
     call mem_alloc(tmpArrayMO1,dim2,'B3CERI:tmpAM1')
     call mem_alloc(tmpArrayMO2,dim3,'B3CERI:tmpAM2')
  ENDIF


  !Used To build the (alpha|beta) stuff. 
  call mem_alloc(BatchAuxStart,nLen,numnodes)
  call mem_alloc(BatchAuxDim,nLen,numnodes)
  nLen2 = 0  
  nAuxMPI = 0
  do alphaB = 1,nbatchesAlpha  ! AO batches
     dimAlpha = batchdimAlpha(alphaB)                       ! Dimension of alpha batch
     idx = MINLOC(nAuxMPI)
     nAuxMPI(idx(1)) = nAuxMPI(idx(1)) + dimAlpha
     nLen2(idx(1)) = nLen2(idx(1)) + 1
     BatchAuxStart(nLen2(idx(1)),idx(1)) = batch2orbAlpha(alphaB)%orbindex(1)        ! First index in alpha batch
     BatchAuxDim(nLen2(idx(1)),idx(1)) = dimAlpha
  enddo
  
#ifdef VAR_TIME
  CALL LS_GETTIM(CPUTIME2,WALLTIME2)
  CPUTIMEINT = CPUTIMEINT + CPUTIME2-CPUTIME1
  WALLTIMEINT = WALLTIMEINT + WALLTIME2-WALLTIME1
#endif
  nAuxMPI = 0
  AlphaStart = 1
  nLen = 0
  nLen2 = 0  
  BatchAlpha: do alphaB = 1,nbatchesAlpha  ! AO batches
     dimAlpha = batchdimAlpha(alphaB)                       ! Dimension of alpha batch
     idx = MINLOC(nAuxMPI)
     nAuxMPI(idx(1)) = nAuxMPI(idx(1)) + dimAlpha
     nLen2(idx(1)) = nLen2(idx(1)) + 1

     IF(idx(1)-1.NE.mynum)CYCLE
     nLen = nLen + 1     
     !AlphaEnd = batch2orbAlpha(alphaB)%orbindex(dimAlpha)   ! Last index in alpha batch
!     !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(IL) SHARED(tmpArrayMO2,dimAlpha,nMO1,nMO2)
     do IL=1,dimAlpha*i8*nMO1*nMO2
        tmpArrayMO2(IL) = 0.0E0_realk
     enddo
!     !$OMP END PARALLEL DO
     IF(doscreenBatchAux) mylsitem%setting%LST_GAB_LHS => DECSCREENLHS%batchGab(alphaB,1)%p

     fac2 = 0.0E0_realk
     BatchMu: do muB = 1,nbatchesMu  ! AO batches
        dimMu = batchdimMu(muB)                          ! Dimension of mu batch
        MuStart = batch2orbMu(muB)%orbindex(1)           ! First index in mu batch
        MuEnd = batch2orbMu(muB)%orbindex(dimMu)         ! Last index in mu batch
        
        IF(dimMu.NE.nbasis1)THEN    
           IF(use_bg_buf)THEN
              call mem_pseudo_alloc(CMO1muSpec,dimMu*nMO1*i8)
           ELSE
              call mem_alloc(CMO1muSpec,dimMu*nMO1,'CMO1SpecTK')
           ENDIF
!           print*,'buildMatSubBlock  '
           call buildMatSubBlock(CMO1muSpec,dimMu,nMO1,CMO1,nbasis1,MuStart,MuEnd)
!           print*,'CMO1muSpec'
!           call ls_output(CMO1muSpec,1,dimMu,1,nMO1,dimMu,nMO1,1,6)
        ENDIF
        BatchNu: do nuB = 1,nbatchesNu  ! AO batches
#ifdef VAR_TIME
           CALL LS_GETTIM(CPUTIME1,WALLTIME1)
#endif
           dimNu = batchdimNu(nuB)                             ! Dimension of nu batch
           NuStart = batch2orbNu(nuB)%orbindex(1)              ! First index in nu batch
           NuEnd = batch2orbNu(nuB)%orbindex(dimNu)            ! Last index in nu batch
        
           IF(doscreenBatch) mylsitem%setting%LST_GAB_RHS => DECSCREENRHS%batchGab(muB,nuB)%p
           call II_GET_3CenterInt(DECinfo%output,DECinfo%output,mylsitem%SETTING,&
                & dimAlpha,dimMu,dimNu,tmpArray,batchindexAlpha(alphaB),&
                & batchindexMu(muB),batchindexNu(nuB),batchsizeAlpha(alphaB),&
                & batchsizeMu(muB),batchsizeNu(nuB),&
                & fullRHS,intSpec,DECinfo%IntegralThreshold,FullAux)
#ifdef VAR_TIME
           CALL LS_GETTIM(CPUTIME2,WALLTIME2)
           CPUTIMEINT = CPUTIMEINT + CPUTIME2-CPUTIME1
           WALLTIMEINT = WALLTIMEINT + WALLTIME2-WALLTIME1
#endif

           !tmpArrayMO1(dimAlpha,dimMu,nMO2) = tmpArray(dimAlpha,dimMu,dimNu)*CMO2(dimNu,nMO2)
           M = dimAlpha*dimMu  !rows of Output Matrix
           N = nMO2            !columns of Output Matrix
           K = nbasis2         !summation dimension
           IF(present(cublas_handleIN))THEN
              call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,tmpArray,M,CMO2,K,0.0E0_realk,tmpArrayMO1,M,&
                   & cublas_handleIN)
           ELSE
              call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,tmpArray,M,CMO2,K,0.0E0_realk,tmpArrayMO1,M)
           ENDIF
!           call dgemm('N','N',M,N,K,1.0E0_realk,tmpArray,M,CMO2,K,0.0E0_realk,tmpArrayMO1,M)

           !tmpArrayMO2(dimAlpha,nMO1,nMO2) = tmpArrayMO1(dimAlpha,dimMu,nMO2)*CMO1(dimMu,nMO1)
           IF(dimMu.EQ.nbasis1)THEN
              DO I=1,nMO2
                 off1 = 1+(I-1)*dimAlpha*nbasis1
                 off2 = 1+(I-1)*dimAlpha*nMO1
                 M = dimAlpha  !rows of Output Matrix
                 N = nMO1      !columns of Output Matrix
                 K = nbasis1   !summation dimension
                 IF(present(cublas_handleIN))THEN
                    call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,tmpArrayMO1(off1:),M,CMO1,&
                         & K,fac2,tmpArrayMO2(off2:),M,cublas_handleIN)
                 ELSE
                    call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,tmpArrayMO1(off1:),M,CMO1,&
                         & K,fac2,tmpArrayMO2(off2:),M)
                 ENDIF
!                 call dgemm('N','N',M,N,K,1.0E0_realk,tmpArrayMO1(off1),M,CMO1,&
!                      & K,fac2,tmpArrayMO2(off2),M)
              ENDDO
           ELSE
              !tmpArrayMO2(dimAlpha,nMO1,nMO2) = tmpArrayMO1(dimAlpha,dimMu,nMO2)*CMO1(MuStart:MuEnd,nMO1)
              DO I=1,nMO2
                 off1 = 1+(I-1)*dimAlpha*dimMu
                 off2 = 1+(I-1)*dimAlpha*nMO1
                 M = dimAlpha  !rows of Output Matrix
                 N = nMO1      !columns of Output Matrix
                 K = dimMu     !summation dimension
                 IF(present(cublas_handleIN))THEN
                    call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,tmpArrayMO1(off1:),M,CMO1MuSpec,&
                         & K,fac2,tmpArrayMO2(off2:),M,cublas_handleIN)
                 ELSE
                    call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,tmpArrayMO1(off1:),M,CMO1MuSpec,&
                         & K,fac2,tmpArrayMO2(off2:),M)
                 ENDIF
!                 call dgemm('N','N',M,N,K,1.0E0_realk,tmpArrayMO1(off1),M,CMO1MuSpec,&
!                      & K,fac2,tmpArrayMO2(off2),M)
              ENDDO
           ENDIF
           fac2 = 1.0E0_realk

#ifdef VAR_TIME
           CALL LS_GETTIM(CPUTIME3,WALLTIME3)
           CPUTIMEAO2MO = CPUTIMEAO2MO + CPUTIME3-CPUTIME2
           WALLTIMEAO2MO = WALLTIMEAO2MO + WALLTIME3-WALLTIME2
#endif
        ENDDO BatchNu
        IF(dimMu.NE.nbasis1)THEN    
           IF(use_bg_buf)THEN
              call mem_pseudo_dealloc(CMO1muSpec)
           ELSE
              call mem_dealloc(CMO1muSpec)
           ENDIF
        ENDIF
     ENDDO BatchMu
     !Add tmpArrayMO2 to array
#ifdef VAR_TIME
     CALL LS_GETTIM(CPUTIME2,WALLTIME2)
#endif
     call AddSub3CenterERI(myNaux,nMO1,nMO2,AlphaCD,&
          & tmpArrayMO2,DimAlpha,AlphaStart)
#ifdef VAR_TIME
     CALL LS_GETTIM(CPUTIME3,WALLTIME3)
     CPUTIMEAO2MO = CPUTIMEAO2MO + CPUTIME3-CPUTIME2
     WALLTIMEAO2MO = WALLTIMEAO2MO + WALLTIME3-WALLTIME2
#endif
     AlphaStart = AlphaStart + dimAlpha
  ENDDO BatchAlpha
  IF(use_bg_buf)THEN
     !order mattes!
     call mem_pseudo_dealloc(tmpArrayMO2)
     call mem_pseudo_dealloc(tmpArrayMO1)
     call mem_pseudo_dealloc(tmpArray)
  ELSE
     call mem_dealloc(tmpArrayMO2)
     call mem_dealloc(tmpArrayMO1)
     call mem_dealloc(tmpArray)
  ENDIF
  nullify(mylsitem%setting%LST_GAB_LHS)
  nullify(mylsitem%setting%LST_GAB_RHS)
  call free_decscreen(DECSCREENLHS)
  call free_decscreen(DECSCREENRHS)

  call mem_dealloc(orb2batchAlpha)
  call mem_dealloc(batchdimAlpha)
  call mem_dealloc(batchsizeAlpha)
  call mem_dealloc(batchindexAlpha)
  do i=1,nbatchesAlpha
     call mem_dealloc(batch2orbAlpha(i)%orbindex)
  end do
  call mem_dealloc(batch2orbAlpha)

  call mem_dealloc(orb2batchMu)
  call mem_dealloc(batchdimMu)
  call mem_dealloc(batchsizeMu)
  call mem_dealloc(batchindexMu)
  do i=1,nbatchesMu
     call mem_dealloc(batch2orbMu(i)%orbindex)
  end do
  call mem_dealloc(batch2orbMu)

  call mem_dealloc(orb2batchNu)
  call mem_dealloc(batchdimNu)
  call mem_dealloc(batchsizeNu)
  call mem_dealloc(batchindexNu)
  do i=1,nbatchesNu
     call mem_dealloc(batch2orbNu(i)%orbindex)
  end do
  call mem_dealloc(batch2orbNu)
  nLen = maxval(nlen2)

#ifdef VAR_TIME
  CALL ls_TIMTXT('>>>   CPU Time used in Build_3CenterERI(AO2MO) is ',CPUTIMEAO2MO,LUPRI)
  CALL ls_TIMTXT('>>>  wall Time used in Build_3CenterERI(AO2MO) is ',WALLTIMEAO2MO,LUPRI)
  CALL ls_TIMTXT('>>>   CPU Time used in Build_3CenterERI(AOINT) is ',CPUTIMEINT,LUPRI)
  CALL ls_TIMTXT('>>>  wall Time used in Build_3CenterERI(AOINT) is ',WALLTIMEINT,LUPRI)
#endif

end subroutine Build_3CenterERI

!> \brief build subblock of MO coef matrix
!> \author Thomas Kjaergaard
!> \date March 2016
subroutine buildMatSubBlock(CMO1muSpec,dimMu,nMO1,CMO1,nbasis1,MuStart,MuEnd)
  implicit none
  integer,intent(in) :: dimMu,nMO1,nbasis1,MuStart,MuEnd
  real(realk),intent(inout) :: CMO1muSpec(dimMu,nMO1)
  real(realk),intent(in)    :: CMO1(nbasis1,nMO1)
  !local variables
  integer :: J,I,AB,A
  do I=1,nMO1
     AB = 0 
     do A=MuStart,MuEnd
        AB = AB + 1
        CMO1muSpec(AB,I) = CMO1(A,I)
     end do
  enddo
end subroutine buildMatSubBlock

!> \brief add tmparray to output array
!> \author Thomas Kjaergaard
!> \date March 2016
subroutine AddSub3CenterERI(nbasisAux,nMO1,nMO2,BatchAlphaCD,&
     & tmpArrayMO2,dimAlpha,AlphaStart)
  implicit none
  integer,intent(in) :: nbasisAux,nMO1,nMO2,dimAlpha,AlphaStart
  !> The output integral array BatchAlphaCD(nbasisAux,nbasis1,nbasis2)
  real(realk),intent(inout) :: BatchAlphaCD(nbasisAux,nMO1*nMO2)
  real(realk),intent(in)    :: tmpArrayMO2(dimAlpha,nMO1*nMO2)  
  !local variables
  integer :: I,AB
  !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(I,AB) SHARED(nMO1,nMO2,&
  !$OMP AlphaStart,dimAlpha,tmpArrayMO2,BatchAlphaCD)
  do I=1,nMO1*nMO2
     do AB = 1, dimAlpha
        BatchAlphaCD(AlphaStart-1+AB,I) = tmpArrayMO2(AB,I)           
     end do
  enddo
  !$OMP END PARALLEL DO
end subroutine AddSub3CenterERI

subroutine ApplyDecompToAlphaCD(nLen,BatchAuxStart,BatchAuxDim,nLen2,nAuxMPI,ABdecomp,&
     & nbasisAux,AlphaCDInt,myNaux,CollaborateWithSlaves,mynum,numnodes,&
     & NBA,nMO1,nMO2,Calpha,TensorTiling,use_bg_buf,cublas_handleIN)
  implicit none
  integer,intent(in) :: NBA,nLen,nbasisAux,nMO1,nMO2
  integer,intent(in) :: BatchAuxStart(nLen,numnodes),myNaux
  integer,intent(in) :: BatchAuxDim(nLen,numnodes)
  integer,intent(in) :: nLen2(numnodes)
  real(realk),intent(in) :: ABdecomp(nbasisAux,nbasisAux)
  real(realk),intent(in) :: AlphaCDInt(myNaux*nMO1*nMO2)
  real(realk),intent(inout) :: Calpha(NBA,nMO1*nMO2)
  logical,intent(in) :: CollaborateWithSlaves,TensorTiling
  !> use background buffer for allocation
  logical,intent(in) :: use_bg_buf
  !> The rank of the process (Master and Slaves all call this subroutine)
  integer,intent(in) :: mynum
  !> The number of nodes in the communicator 
  integer,intent(in) :: numnodes
  !> The number of nodes in the communicator 
  integer,intent(in) :: nAuxMPI(numnodes)
  !> cublas handle   
  type(c_ptr),optional :: cublas_handleIN
  !
  integer :: I,ndimMax1,inode,IS,J,M,N,K,nbuf1
  integer(kind=long)    :: nSize,n8,nbasisAux8,SaveMaxMemoryUsage
  integer(kind=ls_mpik) :: node
  real(realk) :: fac
  real(realk),pointer :: MyABdecomp(:,:),AlphaCD9(:)
  real(realk),pointer :: TmpMyABdecomp(:,:)

  !  print*,'TMPAlphaBetaDecomp(nbasisAux,nbasisAux)  '
  !  call ls_output(ABdecomp,1,nbasisAux,1,nbasisAux,nbasisAux,nbasisAux,1,6)
  call mem_alloc(MyABdecomp,NBA,nbasisAux,'RIUTIL:myAlphaBetaDecomp')
  IF(TensorTiling)THEN
     call buildTMPAlphaBetaDecompTT(MyABdecomp,ABdecomp,&
          & NBA,nbasisAux,mynum,numnodes)
  ELSE
     ndimMax1 = nbasisAux/numnodes
     call buildTMPAlphaBetaDecomp(MyABdecomp,ABdecomp,&
          & NBA,nbasisAux,mynum,ndimMax1,numnodes)
  ENDIF
!  print*,'MyABdecomp(NBA,nbasisAux)  '
!  call ls_output(MyABdecomp,1,NBA,1,nbasisAux,NBA,nbasisAux,1,6)

  fac = 0.0E0_realk
  DO inode = 1,numnodes
     nbuf1 = nAuxMPI(inode)
     IF(mynum.EQ.inode-1)THEN
        !Bcast my own AlphaCD block
#ifdef VAR_MPI
        call time_start_phase( PHASE_IDLE )
        call lsmpi_barrier(infpar%lg_comm)
        call time_start_phase( PHASE_COMM )
        node = mynum
        nsize = nbuf1*i8*nMO1*i8*nMO2
        call ls_mpibcast(AlphaCDInt,nsize,node,infpar%lg_comm)
#endif        
        call mem_alloc(TmpMyABdecomp,NBA,nbuf1,'TmpMyABdecomp')
        IS = 0
        do I=1,nLen2(inode)
           do J=1,BatchAuxDim(I,inode)
              CALL DCOPY(NBA,MyABdecomp(1,BatchAuxStart(I,inode)-1+J),1,TmpMyABdecomp(1,IS+J),1)
           enddo
           IS = IS + BatchAuxDim(I,inode)
        enddo
        M =  NBA          !rows of Output Matrix
        N =  nMO1*nMO2    !columns of Output Matrix
        K =  myNaux       !summation dimension
        IF(present(cublas_handleIN))THEN
           call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,TmpMyABdecomp,M,AlphaCDInt,K,fac,&
                & Calpha,M,cublas_handleIN)
        ELSE
           call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,TmpMyABdecomp,M,AlphaCDInt,K,fac,&
                & Calpha,M)
        ENDIF
        call mem_dealloc(TmpMyABdecomp)
        fac = 1.0E0_realk
     ELSE
        node = inode-1
        !recieve a AlphaCD block
        nsize = nbuf1*i8*nMO1*(nMO2*i8)
        IF(use_bg_buf)THEN
           call mem_pseudo_alloc(AlphaCD9,nsize)
        ELSE
           call mem_alloc(AlphaCD9,nsize,'RIUTIL:AlphaCD9')
        ENDIF
#ifdef VAR_MPI
        call time_start_phase( PHASE_IDLE )
        call lsmpi_barrier(infpar%lg_comm)
        call time_start_phase( PHASE_COMM )
        call ls_mpibcast(AlphaCD9,nsize,node,infpar%lg_comm)
        call time_start_phase( PHASE_WORK )
#endif
        call mem_alloc(TmpMyABdecomp,NBA,nbuf1,'TmpMyABdecomp2')
        IS = 0
        do I=1,nLen2(inode)
           do J=1,BatchAuxDim(I,inode)
              CALL DCOPY(NBA,MyABdecomp(1,BatchAuxStart(I,inode)-1+J),1,TmpMyABdecomp(1,IS+J),1)
           enddo
           IS = IS + BatchAuxDim(I,inode)
        enddo
        M =  NBA          !rows of Output Matrix
        N =  nMO1*nMO2    !columns of Output Matrix
        K =  nbuf1        !summation dimension
        IF(present(cublas_handleIN))THEN
           call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,TmpMyABdecomp,M,AlphaCD9,K,fac,&
                & Calpha,M,cublas_handleIN)
        ELSE
           call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,TmpMyABdecomp,M,AlphaCD9,K,fac,&
                & Calpha,M)
        ENDIF
        fac = 1.0E0_realk
        call mem_dealloc(TmpMyABdecomp)
        IF(use_bg_buf)THEN
           call mem_pseudo_dealloc(AlphaCD9)
        ELSE
           call mem_dealloc(AlphaCD9)
        ENDIF
     ENDIF
  ENDDO
  call mem_dealloc(MyABdecomp)
end subroutine ApplyDecompToAlphaCD

!> \brief Get batching information
!> \author Thomas Kjaergaard
!> \date March 2016
subroutine SetBatchInfo(batch2orb,orb2batch,batchsize,batchindex,batchdim,&
     & iAO,AObasisString,MaxAllowedDim,nbasis,MaxActualDim,nbatches,setting)
  implicit none
  !> Batch to orbital information
  type(batchtoorb), pointer :: batch2orb(:)
  !> Center of integral (1,2,3, or 4)
  integer,intent(in) :: iAO
  !> Character to specify AO ('R' for Regular basis, 'D' for auxiliary, or 'C' for CABS)
  character,intent(in) :: AObasisString
  !> orbital to batch index 
  integer, pointer :: orb2batch(:)
  !> batch size
  integer, pointer :: batchsize(:)
  !> batch index
  integer, pointer :: batchindex(:)
  !> Dimension of batches
  integer, pointer :: batchdim(:)
  !> Maximumallowed size of batch
  integer :: MaxAllowedDim
  !> full basis dimension
  integer :: nbasis
  !> The largest actual batch
  integer :: MaxActualDim
  !> The number of batches
  integer :: nbatches  
  !> Integrals settings
  type(lssetting), intent(inout) :: setting
  !local
  integer :: iorb,idx,k
  nullify(orb2batch)
  nullify(batch2orb)
  nullify(batchdim)
  nullify(batchsize)
  nullify(batchindex)

  ! Orbital to batch information
  ! ----------------------------
  call mem_alloc(orb2batch,nbasis)
  !batchsize,batchdim,batchindex allocated inside
  call build_batchesofAOS(DECinfo%output,setting,MaxAllowedDim,nbasis,&
       & MaxActualDim,batchsize,batchdim,batchindex,nbatches,orb2Batch,AObasisString)
  ! Batch to orbital information
  ! ----------------------------
  call mem_alloc(batch2orb,nbatches)
  do idx=1,nbatches
     call mem_alloc(batch2orb(idx)%orbindex,batchdim(idx) )
     batch2orb(idx)%orbindex = 0
     batch2orb(idx)%norbindex = 0
  end do
  do iorb=1,nbasis
     idx = orb2batch(iorb)
     batch2orb(idx)%norbindex = batch2orb(idx)%norbindex+1
     K = batch2orb(idx)%norbindex
     batch2orb(idx)%orbindex(K) = iorb
  end do
  
end subroutine SetBatchInfo

!> purpose: returns arrays containing one element corresponding to the 
!           number of shells in the full auxiliary and standard AO basis
!> author:  Pablo Baudin
!> date:    Jul. 2016
subroutine get_nShells_in_full(nbasisAux,nbasis,nShellsAux,nShellsBas,intspec,lsit)
   implicit none

   integer, intent(in) :: nbasisAux, nbasis
   integer, pointer, intent(inout) :: nShellsAux(:), nShellsBas(:)
   character, intent(in) :: intspec(5)
   type(lsitem), intent(inout) :: lsit

   !> local
   integer :: MaxActualDimAlpha, MaxActualDimNu, iCenter, nbatchesAlpha,nbatchesNu, idx
   type(batchtoorb), pointer :: batch2orbAlpha(:), batch2orbNu(:)
   integer, pointer :: orb2batchAlpha(:), batchindexAlpha(:), batchdimAlpha(:)
   integer, pointer :: orb2batchNu(:), batchindexNu(:), batchdimNu(:)

   iCenter = 1
   call SetBatchInfo(batch2orbAlpha,orb2batchAlpha,nShellsAux,batchindexAlpha,batchdimAlpha,&
      & iCenter,intspec(1),nbasisAux,nbasisAux,MaxActualDimAlpha,nbatchesAlpha,lsit%setting)

   iCenter = 4
   call SetBatchInfo(batch2orbNu,orb2batchNu,nShellsBas,batchindexNu,batchdimNu,&
      & iCenter,intspec(3),nbasis,nbasis,MaxActualDimNu,nbatchesNu,lsit%setting)

   call mem_dealloc(orb2batchAlpha)
   call mem_dealloc(batchdimAlpha)
   call mem_dealloc(batchindexAlpha)
   do idx=1,nbatchesAlpha
      call mem_dealloc(batch2orbAlpha(idx)%orbindex)
   end do
   call mem_dealloc(batch2orbAlpha)
    
   call mem_dealloc(orb2batchNu)
   call mem_dealloc(batchdimNu)
   call mem_dealloc(batchindexNu)
   do idx=1,nbatchesNu
      call mem_dealloc(batch2orbNu(idx)%orbindex)
   end do
   call mem_dealloc(batch2orbNu)

end subroutine get_nShells_in_full

end module ri_util_module

