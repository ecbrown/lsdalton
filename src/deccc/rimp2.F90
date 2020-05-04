!> @file
!> Two-electron integrals and amplitudes for RI-MP2.
!> \author Thomas Kjaergaard

module rimp2_module
#ifdef VAR_MPI
use infpar_module
use lsmpi_Bcast
use lsmpi_Buffer
use lsmpi_type
use lsmpi_typeParam
use lsmpi_Param
use lsmpi_ReductionMod
use lsmpi_module
#endif
use basis_typetype
use precision
use LaplaceTransformMod
use lstiming
use lowdin_module
use screen_mod
use dec_typedef_module
use typedeftype
use BUILDAOBATCH
use typedef
use molecule_module
use molecule_typetype
use memory_handling
use screen_mod
use lsparameters
use IntegralInterfaceMod
use IntegralInterfaceDEC
use IntegralInterfaceModuleDF
use background_buffer_module
use tensor_interface_module
use reorder_frontend_module
!use papi_module
! DEC DEPENDENCIES (within deccc directory) 
! *****************************************
use cc_tools_module
use dec_tools_module
#ifdef VAR_MPI
use decmpi_module 
#endif
use dec_workarounds_module
use dec_fragment_utils
use array2_simple_operations
use array4_simple_operations
use ri_util_module
use iso_c_binding, only: c_ptr, c_size_t
#ifdef VAR_OPENACC
use openacc
#endif
use gpu_interfaces
use BlockDGEMMWrapper_module
!ScaTeLib Reorder array(a,b,c,d)=array(a,b,d,c)
use reorder_frontend_module

logical,pointer :: RIMP2eosP(:)
logical,pointer :: RIMP2eosVirtP(:)

private

public :: decnp_RIMP2_integrals_and_amplitudes,&
   & RIMP2_integrals_and_amplitudes, RIMP2F12_Ccoupling_energy,&
   & PerformAuxReduction,BuildRIMP2DoPair,freeRIMP2DoPair,&
   & sosrimp2_energy

contains
!> Purpose: Wrapper routine to get RI-MP2 amplitudes and integrals
!           in comnnection with DECNP
!> Author:  Pablo Baudin
!> Date:    April 2015
subroutine decnp_RIMP2_integrals_and_amplitudes(frag,VOVO,t2)
   implicit none
   !> Atomic fragment
   type(decfrag), intent(inout) :: frag
   !> full AOS integrals
   type(tensor),intent(inout) :: VOVO
   !> full AOS amplitudes
   type(tensor),intent(inout) :: t2
   !> dummy tensors should not be allocated in RIMP2 routine
   type(tensor) :: tdum, gdum
   !integer :: dims(4)

   !dims = [frag%nvirtAOS,frag%noccAOS,frag%nvirtAOS,frag%noccAOS]   ! Output order
   !call tensor_ainit(VOVO,dims,4)
   !call tensor_ainit(t2,dims,4)
   !call tensor_zero(VOVO)
   !call tensor_zero(t2)

   call RIMP2_integrals_and_amplitudes(frag,VOVO,t2,tdum,gdum)

end subroutine decnp_RIMP2_integrals_and_amplitudes

!> \brief Calculate EOS integrals and EOS amplitudes for RI-MP2 calculation -
!> both for occupied and virtual partitioning schemes.
!> \author Thomas Kjaergaard
!> \date Marts 2014
subroutine RIMP2_integrals_and_amplitudes(MyFragment,&
      & goccEOS, toccEOS,gvirtEOS, tvirtEOS, djik,blad)
   implicit none
   !> Atomic fragment (or pair fragment)
   type(decfrag), intent(inout) :: MyFragment
   !> Integrals for occ EOS: (d j|c i) in the order (d,j,c,i) 
   type(tensor),intent(inout) :: goccEOS
   !> Amplitudes for occ EOS in the order (d,j,c,i) 
   type(tensor),intent(inout) :: toccEOS
   !> Integrals for virt EOS: (b l|a k) in the order (b,l,a,k) 
   type(tensor),intent(inout) :: gvirtEOS
   !> Amplitudes for virt EOS in the order (b,l,a,k) 
   type(tensor),intent(inout) :: tvirtEOS
   !> Occ EOS integrals (d j | i k) in the order (d,j,i,k)  
   type(tensor),optional :: djik  !V_aos*O_eos*O_eos*O_aos
   !> Virt EOS integrals (b l | a d) in the order (b,l,a,d)  
   type(tensor),optional :: blad  !V_eos*O_aos*V_eos*V_aos
   !local variables
   type(mp2_batch_construction) :: bat
   type(array2) :: CDIAGocc, CDIAGvirt, Uocc, Uvirt
   type(array2) :: LoccEOS,LvirtEOS, tmparray2, LoccTALL,CDIAGoccTALL,UoccALL
   real(realk), pointer :: EVocc(:), EVvirt(:)
   integer :: nbasis,nocc,nvirt, noccEOS, nvirtEOS,nocctot,ncore,nCoccTmp
   integer :: alpha,gamma,beta,delta,info,mynum,numnodes,nb
   integer :: IDIAG,JDIAG,ADIAG,BDIAG,ALPHAAUX,myload,nb2,natomsAux
   integer :: ILOC,JLOC,ALOC,BLOC,M,N,K,nAtoms,nbasis2,nbasisAux
   logical :: fc,ForcePrint,master,wakeslave
   logical :: CollaborateWithSlaves
   real(realk),pointer :: Calpha(:),Calpha2(:),Calpha3(:),CalphaVV(:),Calpha4(:)
   real(realk),pointer :: UoccEOS(:,:),UvirtEOS(:,:),Ctmp(:),Ctmp2(:)
   real(realk),pointer :: tocc(:),UoccEOST(:,:),UvirtT(:,:),tocc3(:)
   real(realk),pointer :: toccTMP(:,:),TMPAlphaBeta_minus_sqrt(:,:),tocc2(:)
   real(realk),pointer :: tvirtTMP(:,:),tvirt(:),UoccT(:,:),UvirtEOST(:,:)
   real(realk),pointer :: tvirt2(:),tvirt3(:),CoccEOS(:,:),tvirt2TMP(:),tvirt4(:)
   real(realk),pointer :: UoccallT(:,:),CalphaOcc(:),tocc2TMP(:)
   real(realk) :: deltaEPS,goccAIBJ,goccBIAJ,Gtmp,Ttmp,Eocc,TMP,Etmp,twmpi2
   real(realk) :: gmocont,Gtmp1,Gtmp2,Eocc2,TMP1,flops,tmpidiff,EnergyMPI(2)
   real(realk) :: tcpu, twall,tcpu1,twall1,tcpu2,twall2,tcmpi1,tcmpi2,twmpi1
   real(realk) :: Evirt,Evirt2,dummy(2),MemInGBCollected,gpuflops
   real(realk) :: maxsize
   Integer :: iAtomA,nBastLocA,startRegA,endRegA,nAuxA,startAuxA,endAuxA,lupri
   integer :: MynAtomsMPI,startA2,StartA,B,I,startB2,iAtomB,StartB,node,myOriginalRank
   Integer :: OriginalRanknbasisAuxMPI,NBA,dimocc(4),dimvirt(4),dimVOOV(4),dimVVOO(4)
   integer :: offsetO3,offsetO4,MetricOper
   real(realk) :: time_i,time_c,time_w,MemoryEstimateGB
   real(realk),pointer :: OccContribsFull(:),VirtContribsFull(:),Calpha_debug(:,:,:)
   real(realk),pointer :: occ_tmp(:),virt_tmp(:),ABdecomp(:,:),CDIAGoccALL(:,:)
   real(realk),pointer :: CvirtAOS(:,:),CvirtEOS(:,:),CoccTmp(:,:),CDIAGoccALLcf(:,:)
   real(realk),pointer :: TauOcc(:,:),TauVirt(:,:)
   real(realk),pointer :: toccAI(:),toccAiloc(:),toccAlociloc(:),toccAlocilocJ(:),toccBdiag(:),toccBloc(:)
   real(realk),pointer :: tvirtAB(:),tvirtAbloc(:),Walphabeta(:),Ealpha(:)
   real(realk),pointer :: WalphabetaP(:),WalphabetaQ(:),AlphaCDInt(:),TMPABdecomp(:)
   logical :: ABdecompCreate,useGPU,useGPU1,useGPU2
   integer,pointer :: IPVT(:),BatchAuxStart(:,:),BatchAuxDim(:,:),nAuxMPI(:),nLen2(:)
   integer,pointer :: nbasisAuxMPI(:),startAuxMPI(:,:),AtomsMPI(:,:),nAtomsMPI(:)
   TYPE(MOLECULARORBITALINFO) :: orbitalInfo
   real(realk), pointer   :: work1(:),Etmp2222(:)
   real(realk)            :: RCOND,Emin,Emax,saveIntThresh
   integer(kind=ls_mpik)  :: COUNT,TAG,IERR,request,Receiver,sender,J,COUNT2
   real(realk) :: TS,TE,TS2,TE2,TS3,TE3,CPUTIME,WALLTIMESTART,WALLTIMEEND,WTIME
   real(realk) :: tcpu_start,twall_start, tcpu_end,twall_end,MemEstimate
   real(realk) :: MemStep1,MemStep2,MemStep3,TS4,TE4,MaxMemoryUsageGB,MemGPUreq
   integer ::CurrentWait(2),nAwaitDealloc,iAwaitDealloc,oldAORegular,oldAOdfAux
   integer :: MaxVirtSize,nTiles,offsetV,offset,MinAuxBatch,BJ1,BJ2,IJ1,IJ2,l,PairW
   integer(kind=long) :: incremChaIn,incremLogIn,incremDPIn,incremIntegerIn,maxelements
   integer :: noccOut,nvirtOut,MaxOccSize,offsetO,offsetV2,offsetO2,dummyjob,MyNaux,nlen
   logical :: useAlphaCD5,useAlphaCD6,ChangedDefault,first_order,PerformTiling
   logical :: PerformLaplace,TensorTiling3C,use_bg_buf
   logical :: PerformVirtualPartitioningEnergy,VirtTrans,NOMOTRANSVIRT
   integer(kind=ls_mpik)  :: request5,request6
   real(realk) :: phase_cntrs(nphases),bytes_to_alloc,MinMem,EnergySOS,factor
   integer(kind=long) :: nSize,nsize1,nsize2,nsize3,nsize4,nbasisAux8,nsize2B
   integer(kind=long) :: nocc8,nvirt8,noccEOS8,nbasis8,nvirtEOS8,nocctot8
   integer(kind=long) :: SaveMaxMemoryUsage,noccOut8
   character :: intspec(5)
   TYPE(MoleculeInfo),pointer :: molecule1,molecule2,molecule3,molecule4
   !Laplace values
   real(realk),pointer :: epsLaplace(:)
   integer :: nepsLaplace
   integer :: nLaplace,LaplaceOpt
   real(realk),pointer :: LaplaceAmp(:)   
   real(realk),pointer :: LaplaceW(:)  
   ! cublas stuff
   type(c_ptr), target :: handle_cptr
   type(c_ptr) :: cublas_handle
   integer*4 :: stat
   !> async handle
#ifdef VAR_OPENACC
   integer(kind=acc_handle_kind) :: async_id
   real(realk) :: nDataTransfer,nGpuFLOPS,DataRatio
#ifdef VAR_PGI
   type(c_ptr), external         :: acc_get_cuda_stream
#endif
#ifdef VAR_PGF90
   integer*4, external :: acc_set_cuda_stream
#endif
   integer(c_size_t) :: total_gpu,free_gpu ! total and free gpu mem in bytes
#else
   !NOT VAR_OPENACC
   integer :: async_id
#endif
#ifdef VAR_MPI
   INTEGER(kind=ls_mpik) :: HSTATUS
   CHARACTER*(MPI_MAX_PROCESSOR_NAME) ::  HNAME
   TAG = 1319
#endif  
   NOMOTRANSVIRT = .FALSE.
#ifdef VAR_TIME
   ForcePrint = .TRUE.
#else
   IF(LSTIME_PRINT)THEN
      ForcePrint = .TRUE.
   ELSE
      ForcePrint = .FALSE.
   ENDIF
#endif

   call LSTIMER('START ',TS,TE,DECinfo%output,ForcePrint)

   PerformVirtualPartitioningEnergy = .TRUE.
   IF(MyFragment%PairEsti)THEN
      !Do not calculate Virtual energy
      PerformVirtualPartitioningEnergy = .FALSE.
      saveIntThresh = DECinfo%IntegralThreshold
      DECinfo%IntegralThreshold = 1.0E-6_realk
   ELSEIF(DECinfo%OnlyOccPart)THEN
      PerformVirtualPartitioningEnergy = .FALSE.
   ENDIF

#ifdef VAR_OPENACC
   async_id = acc_async_sync
   useGPU=.TRUE.
#else
   async_id = 0
   useGPU=.FALSE.
#endif

#ifdef VAR_CUBLAS

   ! initialize the CUBLAS context
   stat = cublasCreate_v2(cublas_handle)
   print*,'cublasCreate_v2 gives stat=',stat
!  For some reason this breaks the code - I do not know why.
!   stat = cudaSetDevice(int(0,kind=4))
!   print*,'cudaSetDevice(0) gives stat=',stat
   !print*,'known results are:'
   !print*,'cudaSuccess',cudaSuccess
   !print*,'cudaErrorInvalidDevice',cudaErrorInvalidDevice
   !print*,'cudaErrorDeviceAlreadyInUse ',cudaErrorDeviceAlreadyInUse 

   ! set the cublas handle to match the synchronous openacc handle 
   !This Breaks the code - I do not know why
   !  stat = acc_set_cuda_stream(acc_async_sync,cublas_handle)
   handle_cptr = acc_get_cuda_stream(acc_async_sync)
   stat = cublasSetStream_v2 ( cublas_handle, handle_cptr )
#endif

#ifdef VAR_OPENACC
   call get_device_mem(total_gpu,free_gpu)
#endif

   !==================================================================
   ! Background memory buffering 
   !==================================================================
   use_bg_buf = .FALSE.
#ifdef VAR_MPI
   IF(DECinfo%use_bg_buffer) use_bg_buf = mem_is_background_buf_init()
#endif

   IF(present(djik))THEN
      IF(present(blad))THEN
         first_order=.TRUE. !first order integrals are required
      ELSE
         call lsquit('RIMP2 prog error: djik is present but blad is not',-1)
      ENDIF
   ELSE
      first_order=.FALSE.     
   ENDIF

   !Perform Virtual pseudo-canonical to Local transformation
   !if first order integrals are needed or if virtual partitioning is needed
   !or if Atomic fragment - affect atomic fragment optimization
   !otherwise skip the Virtual pseudo-canonical to Local transformation
   VirtTrans = .FALSE.
   IF(first_order)VirtTrans = .TRUE.
   IF(.NOT.DECinfo%OnlyOccPart)VirtTrans = .TRUE.
   IF(.NOT.MyFragment%PairFrag)VirtTrans = .TRUE.
   IF(DECinfo%PL.GT.2)THEN
      IF(.NOT.VirtTrans)WRITE(DECinfo%output,*)'Virtual pseudo-canonical to Local transformation deactivated'
   ENDIF
   LUPRI = DECinfo%output
   CALL LSTIMER('START ',TS2,TE2,LUPRI)
   ChangedDefault = .FALSE.
   !The 3 Options 
   !  call time_start_phase(PHASE_WORK)   
   !  call time_start_phase( PHASE_COMM )
   !  call time_start_phase( PHASE_IDLE )
   call time_start_phase(PHASE_WORK)   
#ifdef VAR_TIME
   call time_phases_get_current(current_wt=phase_cntrs)
#endif

   myload = 0
   ! If MPI is not used, consider the single node to be "master"
   master=.true.
#ifdef VAR_MPI
   master= (infpar%lg_mynum == infpar%master)
   IF(.NOT.master) LUPRI = 6 !standard Output
   numnodes = infpar%lg_nodtot
#else
   numnodes = 1
#endif

   call LSTIMER('START',tcmpi1,twmpi1,DECinfo%output)
   if(.not. master) then  ! flop counting for slaves
      call start_flop_counter()
   end if
   ! Initialize stuff

   TensorTiling3C = .FALSE.
   natoms = MyFragment%natoms
   nbasis = MyFragment%nbasis
   nocc = MyFragment%noccAOS        ! occupied AOS (only valence for frozen core)
   nvirt = MyFragment%nvirtAOS     ! virtual AOS
   noccEOS = MyFragment%noccEOS     ! occupied EOS
   nvirtEOS = MyFragment%nvirtEOS  ! virtual EOS
   nocctot = MyFragment%nocctot     ! total occ: core+valence (identical to nocc without frozen core)
   ncore = MyFragment%ncore         ! number of core orbitals
   call determine_maxBatchOrbitalsize(DECinfo%output,MyFragment%mylsitem%SETTING,MinAuxBatch,'D')
   offset = 0 
   nocc8 = nocc
   nvirt8 = nvirt
   noccEOS8 = noccEOS
   nbasis8 = nbasis
   nvirtEOS8 = nvirtEOS

   IF(DECinfo%RIMP2_Laplace)THEN      
      IF(MyFragment%PairEsti)THEN
         !Use fewer laplace points for Pair Estimates 
         nLaplace = MIN(4,DECinfo%RIMP2_nLaplace-1) !default = 4 (FOT=4) 
      ELSE
         nLaplace = DECinfo%RIMP2_nLaplace     !default = 5 (FOT=4) 
      ENDIF
      !In the case that noccEOS*noccEOS*nLaplace > nocc*nocc 
      !the laplace is not an advantage and we deactivate Laplace
      PerformLaplace = .TRUE.
   ELSE
      PerformLaplace = .FALSE.
      nLaplace=-1
   ENDIF

   ! For frozen core energy calculation, we never need core orbitals
   ! (but we do if first order integrals are required)
   if(DECinfo%frozencore .and. (.not. first_order)) nocctot = nocc
   nocctot8 = nocctot

   ! In general, for frozen core AND first order integrals, special care must be taken
   ! No frozen core OR frozen core calculation for just energy uses the same
   ! code from now on because the frozen core approximation is "built into" the fragment,
   if(DECinfo%frozencore .and. first_order) then
      fc = .true.
      offset = ncore
   else
      fc =.false.
   end if
   if(first_order) then
      IF(PerformLaplace)THEN
         if(DECinfo%PL>0) write(DECinfo%output,*) &
            & 'Calculating Laplace RIMP2 integrals (both energy and density) and RIMP2 amplitudes...'
      ELSE
         if(DECinfo%PL>0) write(DECinfo%output,*) 'Calculating RIMP2 integrals (both energy and density) and RIMP2 amplitudes...'
      ENDIF
   else
      IF(PerformLaplace)THEN
         if(DECinfo%PL>0) write(DECinfo%output,*) 'Calculating Laplace RIMP2 integrals (only energy) and RIMP2 amplitudes...'
      ELSE
         if(DECinfo%PL>0) write(DECinfo%output,*) 'Calculating RIMP2 integrals (only energy) and RIMP2 amplitudes...'
      ENDIF
   end if

   nBasisaux = 0
   natomsaux = 0
   nbasis2 = 0

   IF(DECinfo%FullAuxAtomicExtent)THEN
      call getMolecularDimensions(MyFragment%mylsitem%INPUT%AUXMOLECULE,nAtomsAux,nBasis2,nBasisAux)
   ELSE
      call getMolecularDimensions(MyFragment%mylsitem%SETTING%MOLECULE(1)%p,nAtomsAux,nBasis2,nBasisAux)
      if(natoms.NE.natomsAux)call lsquit('Error in RIMP2 natoms dim mismatch',-1)
   ENDIF

   nbasisAux8 = nbasisAux

#ifdef VAR_OPENACC
   !Deactivate GPU if # FLOP on GPU is smaller than data transfer time
   nDataTransfer = nocctot8*nvirt8*nbasisAux8/numnodes + &
        & noccEOS8*noccEOS8*nvirt8*nvirt8
   IF(PerformLaplace)THEN
      nGpuFLOPS = 2.0E0_realk*(noccEOS8*nocc8*nvirt8*nbasisAux8/numnodes +&
           &      noccEOS8*nvirt8*nvirt8*nbasisAux8/numnodes+&
           &      noccEOS8*noccEOS8*nvirt8*nvirt8*nbasisAux8/numnodes)
   ELSE
      !This is a very rough estimate - one calc showed 9827136509328 Flops 
      !compared to actual value (obtained from PAPI)  14464612657656 Flops 
      !but this is good enough to determine if the GPU should be used. 
      nGpuFLOPS = 2.0E0_realk*(&
           &      2.0E0_realk*nocc8*nocc8*nvirt8*nvirt8*nbasisAux8/numnodes +&
           &      (nocc8*nocc8*nvirt8*nvirt8)*noccEOS8 + &
           &      (nocc8*nvirt8*nvirt8*noccEOS8)*nvirt8 + &
           &      (nocc8*nvirt8*nvirt8*noccEOS8)*noccEOS8 + &
           &      (noccEOS8*nvirt8*nvirt8*noccEOS8)*nvirt + &
           &      (nocc8*nocc8*nvirt8*nvirt8)*nvirtEOS8 + &
           &      (nocc8*nocc8*nvirt8*nvirtEOS8)*nvirtEOS8 + &
           &      (nocc8*nocc8*nvirtEOS8*nvirtEOS8)*nocc8*2.0E0_realk)
   ENDIF
   DataRatio = DECinfo%RIMP2_GPUDataRatio 
   IF(DECinfo%RIMP2_DoNotUseGPU) UseGPU = .FALSE.
   IF(nGpuFLOPS.LT.DataRatio*nDataTransfer) UseGPU = .FALSE.
   !Memory Requirements in bytes 
   IF(DECinfo%PL>1)THEN
      WRITE(DECinfo%output,'(4X,A,L1)')'GPU code activated     : ',UseGPU
      WRITE(DECinfo%output,'(4X,A,F20.2)')'Estimated (Giga) GPU FLOPS    : ',nGpuFLOPS*1.0E-9_realk
      WRITE(DECinfo%output,'(4X,A,F20.2,A)')'Estimated Data Transfer: ',nDataTransfer*8.0E-9_realk,' GB'
      WRITE(DECinfo%output,'(4X,A,F20.8)')'Ratio                  : ',nGpuFLOPS/nDataTransfer
   ENDIF
#endif

   IF(nBasisAux.EQ.0)THEN
      WRITE(DECinfo%output,'(4X,A)')'RIMP2MEM: Warning no Aux basis have been chosen for RIMP2, Using Regular'
      ChangedDefault = .TRUE.
      call get_default_AOs(oldAORegular,oldAOdfAux) !the current values for Regular and Aux Basis 
      call set_default_AOs(oldAORegular,oldAORegular) !change to use Regular for Aux 
      call getMolecularDimensions(MyFragment%mylsitem%SETTING%MOLECULE(1)%p,nAtoms,nBasis2,nBasisAux)
   ENDIF
   if(DECinfo%PL>0)THEN
      if(master) then
         WRITE(*,'(A,2I3,4I6,1I5)')'RIMP2: DIM(nocc,noccEOS,nvirt,nvirtEOS,nbasis,nBasisAux,natoms)=',&
            & nocc,noccEOS,nvirt,nvirtEOS,nbasis,nBasisAux,natoms
      endif
   endif
   !#ifndef VAR_MPI
   !  do not use the Calpha or the alphaCD as a vector at any point
   !  call Test_if_64bit_integer_required(nBasisAux,nocc,nvirt)
   !#endif

   call Test_if_64bit_integer_required(nvirt,noccEOS,nvirt,noccEOS)
   call Test_if_64bit_integer_required(nvirtEOS,nocc,nvirtEOS,nocc)
   if(first_order) then
      call Test_if_64bit_integer_required(nvirtEOS,nocc,nvirtEOS,nvirt)
      call Test_if_64bit_integer_required(nvirt,noccEOS,noccEOS,nocctot)
   endif

   IF(.NOT.master)THEN
      IF(use_bg_buf)THEN
         IF(PerformLaplace)THEN
            call mem_pseudo_alloc(TauVirt,nvirt8,nLaplace*i8)
            call mem_pseudo_alloc(TauOcc,nocc8,nLaplace*i8)
         ENDIF
         call mem_pseudo_alloc(EVocc,nocc8)
         call mem_pseudo_alloc(EVvirt,nvirt8)
         call mem_pseudo_alloc(UoccEOST,nocc8,noccEOS8) 
         call mem_pseudo_alloc(UvirtT,nvirt8,nvirt8) 
         call mem_pseudo_alloc(UvirtEOST,nvirt8,nvirtEOS8)
         call mem_pseudo_alloc(UoccT,nocc8,nocc8) 
         IF(first_order)THEN
            call mem_pseudo_alloc(CvirtAOS,nbasis8,nvirt8)
            call mem_pseudo_alloc(CvirtEOS,nbasis8,nvirtEOS8)
            call mem_pseudo_alloc(CoccEOS,nbasis8,noccEOS8)
         ENDIF
         if(fc) then
            call mem_pseudo_alloc(UoccallT,nocctot8,nocctot8) 
            call mem_pseudo_alloc(CDIAGoccALL,nbasis8,nocctot8) 
         endif
         IF(first_order)THEN
            call mem_pseudo_alloc(CoccTmp,nbasis8,nocctot8) 
         ENDIF
         call mem_pseudo_alloc(ABdecomp,nbasisAux8,nbasisAux8)
      ELSE     
         IF(PerformLaplace)THEN
            call mem_alloc(TauVirt,nvirt,nLaplace,'RIMP2:TauVirt')
            call mem_alloc(TauOcc,nocc,nLaplace,'RIMP2:TauOcc')
         ENDIF
         call mem_alloc(EVocc,nocc,'RIMP2:EVocc')
         call mem_alloc(EVvirt,nvirt,'RIMP2:EVvirt')
         call mem_alloc(UoccEOST,nocc,noccEOS,'RIMP2:UoccEOST') 
         call mem_alloc(UvirtT,nvirt,nvirt,'RIMP2:UvirtT') 
         call mem_alloc(UvirtEOST,nvirt,nvirtEOS,'RIMP2:UvirtEOST') 
         call mem_alloc(UoccT,nocc,nocc,'RIMP2:UoccT') 
         IF(first_order)THEN
            call mem_alloc(CvirtAOS,nbasis,nvirt,'RIMP2:CvirtAOS') 
            call mem_alloc(CvirtEOS,nbasis,nvirtEOS,'RIMP2:CvirtEOS')
            call mem_alloc(CoccEOS,nbasis,noccEOS,'RIMP2:CoccEOS')
         ENDIF
         if(fc) then
            call mem_alloc(UoccallT,nocctot,nocctot,'RIMP2:UoccallT') 
            call mem_alloc(CDIAGoccALL,nbasis,nocctot,'RIMP2:CDIAGoccALL') 
         endif
         IF(first_order)THEN
            call mem_alloc(CoccTmp,nbasis,nocctot,'RIMP2:CoccTmp') 
         ENDIF
         call mem_alloc(ABdecomp,nbasisAux,nbasisAux,'RIMP2:ABdecomp')
      ENDIF
   ENDIF

   noccOut = noccEOS
   if (DECinfo%DECNP) noccOut = nocc
   noccOut8 = noccOut
   dimocc = [nvirt,noccOut,nvirt,noccOut]   ! Output order
   IF(use_bg_buf)THEN
      !Due to the push pull mechanisme we must deallocate in the 
      !reverse order we allocate - which means I need to allocate these
      !quantities before I allocate anything else in the background buffer

      !deallocated in fragment_energy.F90 line 663 (April 2015)
      if(first_order) then
         dimvirt = [nvirtEOS,nocc,nvirtEOS,nvirt]   
         call tensor_ainit(blad,dimvirt,bg=.TRUE.)
         dimvirt = [nvirt,noccEOS,noccEOS,nocctot]   
         call tensor_ainit(djik,dimvirt,bg=.TRUE.)
      endif
      if (.not.DECinfo%DECNP) then
         !deallocated in fragment_energy.F90 line 677 (April 2015)
         dimvirt = [nvirtEOS,nocc,nvirtEOS,nocc]    
         call tensor_ainit(tvirtEOS,dimvirt,bg=.TRUE.)
         dimvirt = [nvirtEOS,nocc,nvirtEOS,nocctot] 
         call tensor_ainit(gvirtEOS,dimvirt,bg=.TRUE.)
      end if
      call tensor_ainit(toccEOS,dimocc,bg=.TRUE.)
      call tensor_ainit(goccEOS,dimocc,bg=.TRUE.)
   ENDIF

   IF(master)THEN
      IF(use_bg_buf)THEN
         IF(PerformLaplace)THEN
            call mem_pseudo_alloc(TauVirt,nvirt8,nLaplace*i8)
            call mem_pseudo_alloc(TauOcc,nocc8,nLaplace*i8)
         ENDIF
         call mem_pseudo_alloc(EVocc,nocc8)
         call mem_pseudo_alloc(EVvirt,nvirt8)
         call mem_pseudo_alloc(UoccEOST,nocc8,noccEOS8) 
         call mem_pseudo_alloc(UvirtT,nvirt8,nvirt8) 
         call mem_pseudo_alloc(UvirtEOST,nvirt8,nvirtEOS8)
         call mem_pseudo_alloc(UoccT,nocc8,nocc8) 
         IF(first_order)THEN
            call mem_pseudo_alloc(CvirtAOS,nbasis8,nvirt8)
            call mem_pseudo_alloc(CvirtEOS,nbasis8,nvirtEOS8)
            call mem_pseudo_alloc(CoccEOS,nbasis8,noccEOS8)
         ENDIF
         if(fc) then
            call mem_pseudo_alloc(UoccallT,nocctot8,nocctot8) 
            call mem_pseudo_alloc(CDIAGoccALL,nbasis8,nocctot8) 
         endif
         IF(first_order)THEN
            call mem_pseudo_alloc(CoccTmp,nbasis8,nocctot8) 
         ENDIF
         call mem_pseudo_alloc(ABdecomp,nbasisAux8,nbasisAux8)
      ELSE     
         IF(PerformLaplace)THEN
            call mem_alloc(TauVirt,nvirt,nLaplace,'RIMP2:TauVirt')
            call mem_alloc(TauOcc,nocc,nLaplace,'RIMP2:TauOcc')
         ENDIF
         call mem_alloc(EVocc,nocc,'RIMP2:EVocc')
         call mem_alloc(EVvirt,nvirt,'RIMP2:EVvirt')
         call mem_alloc(UoccEOST,nocc,noccEOS,'RIMP2:UoccEOST') 
         call mem_alloc(UvirtT,nvirt,nvirt,'RIMP2:UvirtT') 
         call mem_alloc(UvirtEOST,nvirt,nvirtEOS,'RIMP2:UvirtEOST') 
         call mem_alloc(UoccT,nocc,nocc,'RIMP2:UoccT') 
         IF(first_order)THEN
            call mem_alloc(CvirtAOS,nbasis,nvirt,'RIMP2:CvirtAOS') 
            call mem_alloc(CvirtEOS,nbasis,nvirtEOS,'RIMP2:CvirtEOS')
            call mem_alloc(CoccEOS,nbasis,noccEOS,'RIMP2:CoccEOS')
         ENDIF
         if(fc) then
            call mem_alloc(UoccallT,nocctot,nocctot,'RIMP2:UoccallT') 
            call mem_alloc(CDIAGoccALL,nbasis,nocctot,'RIMP2:CDIAGoccALL') 
         endif
         IF(first_order)THEN
            call mem_alloc(CoccTmp,nbasis,nocctot,'RIMP2:CoccTmp') 
         ENDIF
         call mem_alloc(ABdecomp,nbasisAux,nbasisAux,'RIMP2:ABdecomp')
      ENDIF
   ENDIF

   if(master) then
      ! *************************************
      ! Get arrays for transforming integrals: Cocc,Cvirt,UoccEOST,UvirtT,UvirtEOST,UoccT
      ! *************************************
      ! CDIAGocc, CDIAGvirt:  MO coefficients for basis where Fock matrix is diagonal
      ! Uocc, Uvirt: Transform from diagonal basis to local basis (and vice versa)
      ! Note: Uocc and Uvirt have indices (local,diagonal)
      
      if(fc) then
         ! Special routine for MP2 density/gradient using frozen core approx.
         ! Note: The occupied coefficient matrices CDIAGocc and Uocc and the eigenvalues EVocc
         !       refer only to the valence space, while
         !       LoccTALL, CDIAGoccTALL, and UoccALL refer to both core+valence!
         ! Special note: CDIAGoccTALL have valence orbitals BEFORE core orbitals, see
         !               get_MP2_integral_transformation_matrices_fc!
         call get_MP2_integral_transformation_matrices_fc(MyFragment,CDIAGocc, CDIAGvirt, Uocc, Uvirt, &
              & LoccTALL, CDIAGoccTALL, UoccALL, EVocc, EVvirt)
         call array2_free(LoccTALL)
      else  ! not frozen core or simple energy calculation
         call get_MP2_integral_transformation_matrices(MyFragment,CDIAGocc, CDIAGvirt, Uocc, Uvirt, &
              & EVocc, EVvirt)
      end if

      IF(PerformLaplace)THEN
         call mem_alloc(LaplaceW,nLaplace,'RIMP2:LaplaceW')
         call mem_alloc(LaplaceAmp,nLaplace,'RIMP2:LaplaceAmp')
         IF(.NOT.DECinfo%minimaxLaplace)THEN
            nepsLaplace = nocc+nvirt
            call mem_alloc(epsLaplace,nepsLaplace)
            DO I=1,nocc
               epsLaplace(I)=EVocc(I)
            ENDDO
            DO I=1,nvirt
               epsLaplace(nocc+I)=EVvirt(I)
            ENDDO
            LaplaceOpt = 2
            call get_laplace_quadrature_points(nepsLaplace,epsLaplace,&
                 & nLaplace,nocc,nvirt,LaplaceW,LaplaceAmp,LaplaceOpt)
            call mem_dealloc(epsLaplace)
         ELSE
            Emin = 2.0E0_realk*(EVvirt(1) - EVocc(nocc))
            Emax = 2.0E0_realk*(MAXVAL(EVvirt) - MINVAL(EVocc))
            call get_minimax_fixed_laplace_quadrature_points(Emin,Emax,&
                 & nLaplace,LaplaceW,LaplaceAmp)
         ENDIF
      ENDIF
   else
      !allocate space
      CDIAGocc = array2_init([nbasis,nocc])
      CDIAGvirt = array2_init([nbasis,nvirt])
      Uocc = array2_init([nocc,nocc])
      Uvirt = array2_init([nvirt,nvirt])
      if(fc) then
         CDIAGoccTALL = array2_init([nocctot,nbasis])
         UoccALL = array2_init([nocctot,nocctot])
      endif
      IF(PerformLaplace)THEN
         call mem_alloc(LaplaceW,nLaplace,'RIMP2:LaplaceW')
         call mem_alloc(LaplaceAmp,nLaplace,'RIMP2:LaplaceAmp')
      endif
   endif
   ! *************************************************************
   ! *                    Start up MPI slaves                    *
   ! *************************************************************

#ifdef VAR_MPI

   ! Only use slave helper if there is at least one local slave available.
   if(infpar%lg_nodtot.GT.1) then
      wakeslave=.true.
      CollaborateWithSlaves=.true.
   else
      wakeslave=.false.
      CollaborateWithSlaves=.false.
   end if

   ! Master starts up slave
   StartUpSlaves: if(wakeslave .and. master) then

      bat%MaxAllowedDimAlpha = 0
      bat%MaxAllowedDimGamma = 0
      bat%virtbatch = 0
      bat%size1=0
      bat%size2=0
      bat%size3=0

      ! Sanity check
      if(.not. MyFragment%BasisInfoIsSet) then
         call lsquit('MP2_RI_EnergyContributions: &
            & Basis info for master is not set!',-1)
      end if

      call time_start_phase( PHASE_COMM )
      ! Wake up slaves to do the job: slaves awoken up with (RIMP2INAMP)
      ! and call MP2_RI_EnergyContribution_slave which calls
      ! mpi_communicate_mp2_int_and_amp and then MP2_RI_EnergyContribution.
      call ls_mpibcast(RIMP2INAMP,infpar%master,infpar%lg_comm)
      ! Communicate fragment information to slaves
      call mpi_communicate_mp2_int_and_amp(MyFragment,bat,first_order,.true.)

      nsize = nbasis8*(nocc8+nvirt8)+nocc8*nocc8+nvirt8*nvirt8+nocc8+nvirt8
      IF(PerformLaplace) nsize = nsize + 2_long*nLaplace
      if(fc) nsize = nsize + nocctot8*nbasis8 + nocctot8*nocctot8
      call LSMPI_BUFFER_GET_INCREM(incremLogIn,incremDPIn,incremIntegerIn,incremChaIn)
      call LSMPI_BUFFER_SET_INCREM(10_long,nsize,10_long,10_long)

      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call ls_mpi_buffer(CDIAGocc%val,nbasis,nocc,infpar%master)  
      call ls_mpi_buffer(CDIAGvirt%val,nbasis,nvirt,infpar%master) 
      call ls_mpi_buffer(Uocc%val,nocc,nocc,infpar%master) 
      call ls_mpi_buffer(Uvirt%val,nvirt,nvirt,infpar%master) 
      call ls_mpi_buffer(EVocc,nocc,infpar%master) 
      call ls_mpi_buffer(EVvirt,nvirt,infpar%master) 
      IF(PerformLaplace)THEN
         call ls_mpi_buffer(LaplaceAmp,nLaplace,infpar%master) 
         call ls_mpi_buffer(LaplaceW,nLaplace,infpar%master) 
      endif
      if(fc) then
         call ls_mpi_buffer(CDIAGoccTALL%val,nocctot,nbasis,infpar%master) 
         call ls_mpi_buffer(UoccALL%val,nocctot,nocctot,infpar%master) 
      end if
      call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call LSMPI_BUFFER_SET_INCREM(incremLogIn,incremDPIn,incremIntegerIn,incremChaIn)

      call time_start_phase( PHASE_WORK )
   elseif(wakeslave)then
      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call ls_mpi_buffer(CDIAGocc%val,nbasis,nocc,infpar%master)  
      call ls_mpi_buffer(CDIAGvirt%val,nbasis,nvirt,infpar%master) 
      call ls_mpi_buffer(Uocc%val,nocc,nocc,infpar%master) 
      call ls_mpi_buffer(Uvirt%val,nvirt,nvirt,infpar%master) 
      call ls_mpi_buffer(EVocc,nocc,infpar%master) 
      call ls_mpi_buffer(EVvirt,nvirt,infpar%master) 
      IF(PerformLaplace)THEN
         call ls_mpi_buffer(LaplaceAmp,nLaplace,infpar%master) 
         call ls_mpi_buffer(LaplaceW,nLaplace,infpar%master) 
      endif
      if(fc) then
         call ls_mpi_buffer(CDIAGoccTALL%val,nocctot,nbasis,infpar%master) 
         call ls_mpi_buffer(UoccALL%val,nocctot,nocctot,infpar%master) 
      end if
      call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
   endif StartUpSlaves
   CALL LSTIMER('DECRIMP2: WakeSlaves ',TS2,TE2,LUPRI,FORCEPRINT)
   mynum = infpar%lg_mynum
   HSTATUS = 80
   CALL MPI_GET_PROCESSOR_NAME(HNAME,HSTATUS,IERR)
#else
   mynum = 0
   wakeslave = .false.
   CollaborateWithSlaves = .false.
#endif

   IF(PerformLaplace)THEN
      !  tau(a,l) = exp(epsilon_A*amp_l)   !l is the laplace points
      call BuildTauVirt(TauVirt,nvirt,nLaplace,EVvirt,LaplaceAmp)
      !  tau(i,l) = exp(-epsilon_I*amp_l)   !l is the laplace points
      call BuildTauOcc(TauOcc,nocc,nLaplace,EVOcc,LaplaceAmp)
!      CALL LSTIMER('DECRIMP2: LaplaceQov',TS2,TE2,LUPRI,FORCEPRINT)
   ENDIF

   ! Extract occupied EOS indices from rows of Uocc
   call array2_extract_EOS(Uocc,MyFragment,'O','R',tmparray2)
   !make UoccEOS(noccEOS,nocc)
   M = noccEOS   !row of Input Matrix
   N = nocc      !columns of Input Matrix
   call mat_transpose(M,N,1.0E0_realk,tmparray2%val,0.0E0_realk,UoccEOST)
   call array2_free(tmparray2)

   M = nvirt      !row of Input Matrix
   N = nvirt      !columns of Input Matrix
   call mat_transpose(M,N,1.0E0_realk,Uvirt%val,0.0E0_realk,UvirtT)

   ! Extract virtual EOS indices from rows of Uvirt
   call array2_extract_EOS(Uvirt,MyFragment,'V','R',tmparray2)
   call array2_free(Uvirt)
   M = nvirtEOS   !row of Input Matrix
   N = nvirt      !columns of Input Matrix
   call mat_transpose(M,N,1.0E0_realk,tmparray2%val,0.0E0_realk,UvirtEOST)
   call array2_free(tmparray2)

   M = nocc      !row of Input Matrix
   N = nocc      !columns of Input Matrix
   call mat_transpose(M,N,1.0E0_realk,Uocc%val,0.0E0_realk,UoccT)
   call array2_free(Uocc)

   IF(first_order)THEN
      !CvirtAOS(nbasis,nvirt) = CDIAGvirt%val(nbasis,nvirt)*UvirtT(nvirt,nvirt)     
      M = nbasis  !rows of Output Matrix
      N = nvirt   !columns of Output Matrix
      K = nvirt   !summation dimension
      call dgemm('N','N',M,N,K,1.0E0_realk,CDIAGvirt%val,M,UvirtT,K,0.0E0_realk,CvirtAOS,M)

      !CvirtEOS(nbasis,nvirtEOS) = CDIAGvirt%val(nbasis,nvirt)*UvirtEOST(nvirt,nvirtEOS)     
      M = nbasis  !rows of Output Matrix
      N = nvirtEOS   !columns of Output Matrix
      K = nvirt   !summation dimension
      call dgemm('N','N',M,N,K,1.0E0_realk,CDIAGvirt%val,M,UvirtEOST,K,0.0E0_realk,CvirtEOS,M)

      !CoccEOS(nbasis,noccEOS) = CDIAGocc%val(nbasis,nocc)*UoccEOST(nocc,noccEOS)     
      M = nbasis    !rows of Output Matrix
      N = noccEOS   !columns of Output Matrix
      K = nocc      !summation dimension
      call dgemm('N','N',M,N,K,1.0E0_realk,CDIAGocc%val,M,UoccEOST,K,0.0E0_realk,CoccEOS,M)
   ENDIF

   if(fc) then
      M = nocctot      !row of Input Matrix
      N = nocctot      !columns of Input Matrix
      call mat_transpose(M,N,1.0E0_realk,Uoccall%val,0.0E0_realk,UoccallT)
      call array2_free(Uoccall)
      M = nocctot      !row of Input Matrix
      N = nbasis       !columns of Input Matrix
      call mat_transpose(M,N,1.0E0_realk,CDIAGoccTALL%val,0.0E0_realk,CDIAGoccALL)
      call array2_free(CDIAGoccTALL)
   endif

   if(first_order)then
      !Diagonal Ccoeff with Core First
      IF(DECinfo%frozencore)THEN
         IF(use_bg_buf)THEN
            call mem_pseudo_alloc(CDIAGoccALLcf,nocctot8,nbasis8)
         ELSE
            call mem_alloc(CDIAGoccALLcf,nocctot,nbasis,'RIMP2:CDIAGoccALLcf')
         ENDIF
         call PlaceCoreOrbFirst2(CDIAGoccALL,nbasis,nocctot,ncore,nocc,CDIAGoccALLcf)     
         M = nbasis           !rows of Output Matrix
         N = nocctot          !columns of Output Matrix
         K = nocctot          !summation dimension
         !CDIAGoccALLcf(nbasis,nocctot)*UoccallT(nocctot,nocctot)
         call dgemm('N','N',M,N,K,1.0E0_realk,CDIAGoccALLcf,M,UoccallT,K,0.0E0_realk,CoccTmp,M)
         IF(use_bg_buf)THEN
            call mem_pseudo_dealloc(CDIAGoccALLcf) 
         ELSE
            call mem_dealloc(CDIAGoccALLcf)            
         ENDIF
      ELSE
         M = nbasis        !rows of Output Matrix
         N = nocc          !columns of Output Matrix
         K = nocc          !summation dimension
         !CDIAGocc%val(nbasis,nocc)*UoccT(nocc,nocc)
         call dgemm('N','N',M,N,K,1.0E0_realk,CDIAGocc%val,M,UoccT,K,0.0E0_realk,CoccTmp,M)
      ENDIF
      nCoccTmp = nocctot
   endif
   IF(fc)call array2_free(CDIAGocc)

!   CALL LSTIMER('DECRIMP2: TransMats ',TS2,TE2,LUPRI,FORCEPRINT)

   IF(UseGPU)THEN
      !$acc enter data copyin(EVocc,EVvirt,UoccEOST,UvirtEOST,UoccT,UvirtT) if(.not. fc)
      !$acc enter data copyin(EVocc,EVvirt,UoccEOST,UvirtEOST,UoccT,UvirtT,UoccallT) if(fc)
      !$acc enter data copyin(TauOcc,TauVirt,LaplaceW) if(PerformLaplace)
   ENDIF

   ABdecompCreate = .TRUE.
   IF(fc)THEN
      intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
      intspec(2) = 'R' !Regular AO basis function on center 3
      intspec(3) = 'R' !Regular AO basis function on center 4
      intspec(4) = 'C' !Coulomb Operator
      intspec(5) = 'C' !Coulomb Operator
      call Build_CalphaMO2(MyFragment%mylsitem,master,nbasis,nbasis,nbasisAux,LUPRI,&
         & FORCEPRINT,CollaborateWithSlaves,CDIAGvirt%val,nvirt,CDIAGoccALL,nocctot,&
         & mynum,numnodes,Calpha,NBA,ABdecomp,ABdecompCreate,intspec,use_bg_buf,&
         & TensorTiling3C,NOMOTRANSVIRT)
   ELSE
      intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
      intspec(2) = 'R' !Regular AO basis function on center 3
      intspec(3) = 'R' !Regular AO basis function on center 4
      intspec(4) = 'C' !Coulomb Operator for w in 3 center int (A|w|ai) 
      intspec(5) = 'C' !Coulomb Operator for w in 2 center int (A|w|B)^-1 

      IF(DECinfo%RIMP2_HACK)THEN
         call NBA_3CenterERI(nbasisAux,mynum,numnodes,&
              & CollaborateWithSlaves,TensorTiling3C,NBA)
         nsize = NBA*nvirt*nocc
         IF(use_bg_buf)THEN
            call mem_pseudo_alloc(Calpha,nsize)
         ELSE
            call mem_alloc(Calpha,nsize)
         ENDIF
         call mem_alloc(nAuxMPI,numnodes)
         call mem_alloc(nLen2,numnodes)
         !AlphaCDInt allocated inside Build_3CenterERI
         call Build_3CenterERI(MyFragment%mylsitem,master,nbasis,nbasis,nbasisAux,LUPRI,&
              & FORCEPRINT,CollaborateWithSlaves,CDIAGvirt%val,nvirt,CDIAGocc%val,nocc,&
              & mynum,numnodes,AlphaCDInt,MyNaux,intspec,use_bg_buf,NOMOTRANSVIRT,&
              & nLen,BatchAuxStart,BatchAuxDim,nLen2,nAuxMPI,cublas_handle)
         
         !Build 2 center integral AlphaBeta(nbasisAux,nbasisAux)
         call GetOperatorFromCharacter(MetricOper,intspec(5),MyFragment%mylsitem%Setting)
         IF(master)THEN
            call II_get_RI_AlphaBeta_2centerInt(DECinfo%output,DECinfo%output,&
                 & ABdecomp,MyFragment%mylsitem%setting,nbasisAux,MetricOper)
            IF(DECinfo%RIMP2_lowdin)THEN
               IF(use_bg_buf)THEN
                  call mem_pseudo_alloc(TMPABdecomp,nbasisAux*i8*nbasisAux)
               ELSE
                  call mem_alloc(TMPABdecomp,nbasisAux*nbasisAux)
               ENDIF
               call DCOPY(nbasisAux*nbasisAux,ABdecomp,1,TMPABdecomp,1)
               call lowdin_diag_S_minus_sqrt(nbasisAux,TMPABdecomp,ABdecomp,lupri)
               IF(use_bg_buf)THEN
                  call mem_pseudo_dealloc(TMPABdecomp)
               ELSE
                  call mem_dealloc(TMPABdecomp)
               ENDIF
            ELSE
               call Get_InverseCholeskyFactor(nbasisAux,ABdecomp,lupri)
            ENDIF
         ELSE
#ifdef VAR_MPI
            call ls_mpibcast(dummyjob,infpar%master,infpar%lg_comm)
            IF(dummyjob.NE.LSGETINT)THEN
               call lsquit('MPI error in II_get_RI_AlphaBeta_2CenterInt',-1)
            ENDIF
            call lsmpi_getIntegrals_Slave(infpar%lg_comm)
#endif
         ENDIF
         !Cholesky decomposition
#ifdef VAR_MPI
         call ls_mpibcast(ABdecomp,nbasisAux,nbasisAux,infpar%master,infpar%lg_comm)
#endif
         IF(CollaborateWithSlaves)THEN
            !apply (A|B)^(-1/2) or equivalent but this require MPI comm. 
            call ApplyDecompToAlphaCD(nLen,BatchAuxStart,BatchAuxDim,nLen2,nAuxMPI,ABdecomp,&
                 & nbasisAux,AlphaCDInt,myNaux,CollaborateWithSlaves,mynum,&
                 & numnodes,NBA,nvirt,nocc,Calpha,TensorTiling3C,use_bg_buf,cublas_handle)
         ELSE
            !apply (A|B)^(-1/2) or equivalent
            M =  nbasisAux       !rows of Output Matrix
            N =  nvirt*nocc      !columns of Output Matrix
            K =  nbasisAux       !summation dimension
            IF(UseGPU)THEN
               call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,ABdecomp,M,AlphaCDInt,K,0.0E0_realk,&
                    & Calpha,M,cublas_handle)
            ELSE
               call dgemm('N','N',M,N,K,1.0E0_realk,ABdecomp,M,AlphaCDInt,K,0.0E0_realk,Calpha,M)
            ENDIF            
         ENDIF
         call mem_dealloc(BatchAuxStart)
         call mem_dealloc(BatchAuxDim)
         IF(use_bg_buf)THEN
            call mem_pseudo_dealloc(AlphaCDInt)
         ELSE
            call mem_dealloc(AlphaCDInt)
         ENDIF                  
         call mem_dealloc(nAuxMPI)
         call mem_dealloc(nLen2)
      ELSE
         call Build_CalphaMO2(MyFragment%mylsitem,master,nbasis,nbasis,nbasisAux,LUPRI,&
              & FORCEPRINT,CollaborateWithSlaves,CDIAGvirt%val,nvirt,CDIAGocc%val,nocc,&
              & mynum,numnodes,Calpha,NBA,ABdecomp,ABdecompCreate,intspec,use_bg_buf,&
              & TensorTiling3C,NOMOTRANSVIRT,cublas_handle)
      ENDIF
      call array2_free(CDIAGocc)
   ENDIF
   CALL LSTIMER('DECRIMP2: CalphaMO',TS2,TE2,LUPRI,FORCEPRINT)
   call array2_free(CDIAGvirt)
   IF(first_order)THEN
      ABdecompCreate = .FALSE. !do not need to create again
   ENDIF
   !At this point we have the Calpha in the diagonal basis 

   !=====================================================================================
   !  Major Step 5: Generate toccEOS(nvirt,noccEOS,nvirt,noccEOS)
   !=====================================================================================
   
   IF(NBA.GT.0)THEN
      !     CALL LSTIMER('START ',TS3,TE3,LUPRI,FORCEPRINT)     
      IF(PerformLaplace)THEN
         !toccEOS(a,i,b,j) = sum_l w_l*TauVirt(A,l)*TauVirt(B,l)*TauOcc(I,l)*&
         ! & TauOcc(J,l)*C(alpha,A,I)*C(alpha,B,J)*U(A,a)*U(B,b)*U(I,i)*U(J,j)
         !toccEOS(a,i,b,j) = sum_l w_l*Ctmp2(alpha,a,i,l)*Ctmp2(alpha,b,j,l)
         !Ctmp2(alpha,a,i,l) = TauVirt(A,l)*Ctmp(alpha,A,i,l)*U(A,a)
         !Ctmp(alpha,A,i,l) = TauOcc(I,l)*C(alpha,A,I)*U(I,i)
         nsize2 = noccOut8*nvirt8*(NBA*i8)*nLaplace
         IF(use_bg_buf)THEN
            call mem_pseudo_alloc(Ctmp2,nsize2)
            call mem_pseudo_alloc(Ctmp,nsize2)
         ELSE
            call mem_alloc(Ctmp2,nsize2,'RIMP2:Ctmp2')
            call mem_alloc(Ctmp,nsize2,'RIMP2:Ctmp')
         ENDIF
         ! Ctmp2(alpha,a,i,l) = TauVirt(A,l)*TauOcc(I,l)*C(alpha,A,I)*U(I,i)*U(A,a)
         useGPU1 = useGPU
#ifdef VAR_OPENACC
         !GPU memory requirements in bytes (Ctmp,Ctmp2,TauVirtU,TauOccU)
         MemGPUreq = (2*nsize2+NBA*nvirt8*nocc+nvirt8*nvirt8+nocc8*noccOut+&
              & dimocc(1)*dimocc(2)*i8*dimocc(3)*dimocc(4))*8.0E0_realk
         IF(MemGPUreq.GT.total_gpu)THEN
            !I use total_gpu because at this point noone else should be using the 
            !device, and free_gpu seem unreliable (mem not freed until it is needed)
            UseGPU1 = .FALSE.
            WRITE(DECInfo%output,*)'Deactivate GPU for BuildLTRIMP2OccModifiedFitCoeff2'
         ENDIF
#endif
         !Creates Ctmp and Ctmp2 on the device if(UseGPU1)
         call BuildLTRIMP2OccModifiedFitCoeff2(NBA,noccOut,nvirt,nvirt8,nLaplace,Ctmp2,use_bg_buf,&
              & UseGPU1,nocc,nocc8,Calpha,TauOcc,UoccT,UoccEOST,TauVirt,UvirtT,VirtTrans,async_id,cublas_handle,&
              & Ctmp)
         
         IF(.NOT.use_bg_buf)THEN
            call tensor_ainit(toccEOS,dimocc)
         ENDIF
         !toccEOS(a,i,b,j) = sum_l -w_l*Ctmp2(alpha,a,i,l)*Ctmp2(alpha,b,j,l)
         
         factor = 0.0E0_realk
         !$acc enter data create(toccEOS%p%p) if(UseGPU1)
         do l=1,nLaplace               
            offsetO = 1 + (l-1)*NBA*nvirt*noccOut
            offsetO2 = l*NBA*nvirt*noccOut
            if(UseGPU1)THEN
               call ls_dcopy_acc(NBA*nvirt*noccOut,Ctmp2(offsetO:offsetO2),1,Ctmp,&
                    & 1,async_id,cublas_handle)
               call ls_dscal_acc(NBA*nvirt*noccOut,-LaplaceW(l),Ctmp,1,async_id,cublas_handle)
            else
               call dcopy(NBA*nvirt*noccOut,Ctmp2(offsetO),1,Ctmp,1) 
               call dscal(NBA*nvirt*noccOut,-LaplaceW(l),Ctmp,1)
            endif
            !Ctmp(NBA,ALOC,ILOC)**T*Ctmp(NBA,BLOC,JLOC,l)
            M = nvirt*noccOut          !rows of Output Matrix
            N = nvirt*noccOut          !columns of Output Matrix
            K = NBA                    !summation dimension            
            IF(UseGPU1)THEN
               call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,Ctmp,K,Ctmp2(offsetO:offsetO2),&
                    & K,factor,toccEOS%p%p,M,&
                    & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                    & async_id,cublas_handle)
            ELSE
               IF(UseGPU)THEN
                  call LSBLOCKEDHOSTDGEMM('T','N',M,N,K,1.0E0_realk,Ctmp,K,Ctmp2(offsetO:),K,factor,&
                       & toccEOS%p%p,M,cublas_handle)
               ELSE
                  call DGEMM('T','N',M,N,K,1.0E0_realk,Ctmp,K,Ctmp2(offsetO),K,factor,toccEOS%p%p,M)
               ENDIF
            ENDIF
            factor = 1.0E0_realk
         enddo
         !$acc exit data copyout(toccEOS%p%p) delete(Ctmp,Ctmp2) if(UseGPU1)
         !        CALL LSTIMER('RIMP2: TampLaplaceOcc',TS4,TE4,LUPRI,FORCEPRINT)
         IF(use_bg_buf)THEN
            call mem_pseudo_dealloc(Ctmp)
            call mem_pseudo_dealloc(Ctmp2)
         ELSE
            call mem_dealloc(Ctmp)
            call mem_dealloc(Ctmp2)
         ENDIF
      ELSE
         !NON LAPLACE VERSION

         !Build toccAI(A,I=nsize1) for given (B,J) 
         nsize1 = nvirt8*nocc8
         !Build ToccAiloc(A,iloc=nsize2) for given (B,J) 
         nsize2 = MAX(NBA,nvirt8*noccOut8)
         nsize2B = nvirt8*noccOut8
         !Build ToccAlocilocJ(aloc,iloc,J=nsize3) for given (B) 
         nsize3 = nvirt8*noccOut8*nocc8
         !Build toccBdiag(aloc,iloc,jloc,B=nsize4)
         nsize4 = nvirt8*noccOut8*noccOut8*nvirt8
         !Build toccBloc(aloc,iloc,jloc,Bloc=nsize4)
         useGPU1 = useGPU
#ifdef VAR_OPENACC
         !GPU memory requirements in bytes (toccAI,toccAiloc,toccAlocilocJ,toccBdiag,Calpha)
         MemGPUreq = (nsize1+nsize2+nsize3+nsize4+NBA*nvirt*nocc)*8.0E0_realk
         IF(VirtTrans)MemGPUreq = MemGPUreq + nsize2B*8.0E0_realk
!         print*,'MemGPUreq',MemGPUreq,'nsize1,nsize2,nsize3,nsize4,NBA,nvirt,nocc',&
!              & nsize1,nsize2,nsize3,nsize4,NBA,nvirt,nocc
!         print*,'total_gpu',total_gpu
         IF(MemGPUreq.GT.total_gpu)THEN
            !I use total_gpu because at this point noone else should be using the 
            !device, and free_gpu seem unreliable (mem not freed until it is needed)
            UseGPU1 = .FALSE.
            WRITE(DECInfo%output,*)'Deactivate GPU for toccBdiag'
         ENDIF
#endif
         IF(use_bg_buf)THEN
            IF(VirtTrans)call mem_pseudo_alloc(toccBloc,nsize4)
            call mem_pseudo_alloc(toccBdiag,nsize4)
            call mem_pseudo_alloc(toccAlocilocJ,nsize3)
            IF(VirtTrans)call mem_pseudo_alloc(toccAlociloc,nsize2B)
            call mem_pseudo_alloc(toccAiloc,nsize2)
            call mem_pseudo_alloc(toccAI,nsize1)
         ELSE
            IF(VirtTrans)call mem_alloc(toccBloc,nsize4,'RIMP2:toccBloc')
            call mem_alloc(toccBdiag,nsize4,'RIMP2:toccBdiag')
            call mem_alloc(toccAlocilocJ,nsize3,'RIMP2:toccaiJ')
            IF(VirtTrans)call mem_alloc(toccAlociloc,nsize2B,'RIMP2:toccai')
            call mem_alloc(toccAiloc,nsize2,'RIMP2:toccAi')
            call mem_alloc(toccAI,nsize1,'RIMP2:toccAI')
         ENDIF

         IF(UseGPU1)THEN
            !add accumulated FLOPS done in RIMP2_calc_toccAI
            call AddFLOP_FLOPonGPUaccouting(nocc*nvirt*&
                 & (nocc*nvirt*2.0E0_realk+nocc*2.0E0_realk+2.0E0_realk))
         ENDIF

         IF(VirtTrans)THEN
            !$acc enter data create(toccAI,toccAiloc,toccAlocIloc,toccAlocilocJ,toccBdiag) copyin(Calpha) if(UseGPU1)
         ELSE
            !$acc enter data create(toccAI,toccAiloc,toccAlocilocJ,toccBdiag) copyin(Calpha) if(UseGPU1)
         ENDIF
         DO BDIAG=1,nvirt
            offsetV = 1 + (BDIAG-1)*nvirt*noccOut*noccOut
            offsetV2 = BDIAG*nvirt*noccOut*noccOut
            DO JDIAG=1,nocc
               offsetO = 1 + (JDIAG-1)*noccOut*nvirt
               offsetO2 = JDIAG*noccOut*nvirt
!               !Build toccAI(nvirt,nocc)

               !copies a vector, Calpha(1:NBA,Bdiag,JDIAG), to a tmp toccAlocilocJ(1:NBA).
               BJ1 = 1+(BDIAG-1)*NBA+(JDIAG-1)*NBA*nvirt 
               BJ2 = BJ1-1+NBA
               if(UseGPU1)THEN
                  call ls_dcopy_acc(NBA,Calpha(BJ1:BJ2),1,toccAiloc,1,async_id,cublas_handle)
               else
                  call dcopy(NBA,Calpha(BJ1),1,toccAiloc,1) !toccAiloc used as tmp variables
               endif

               !Build toccAI(nvirt,nocc) = Calpha(1:NBA,nvirt,nocc)**T*toccAiloc(1:NBA)
               M = NBA           !rows of Matrix
               N = nvirt*nocc    !columns of Matrix
               if(UseGPU1)THEN
                  call ls_dgemv_acc('T',M,N,1.0E0_realk,Calpha,M,toccAiloc,1,0.0E0_realk,toccAI,1,&
                       & M,N,async_id,cublas_handle)
               else
                  call DGEMV('T',M,N,1.0E0_realk,Calpha,M,toccAiloc,1,0.0E0_realk,toccAI,1)
               endif
               !Build toccAI(nvirt,nocc) = toccAI(ADIAG,IDIAG)/deltaEPS
               call RIMP2_calc_toccAI(nvirt,nocc,EVocc,EVvirt,toccAI,UseGPU1,BDIAG,JDIAG)
               
               !Transform first occupied index (ADIAG,IDIAG) => (ADIAG,ILOC)
               M = nvirt     !rows of Output Matrix
               N = noccOut   !columns of Output Matrix
               K = nocc      !summation dimension
               !Build toccAiloc(nvirt,noccOut)
               IF(DECinfo%DECNP)THEN
                  if(UseGPU1)THEN
                     call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,toccAI,M,UoccT,K,0.0E0_realk,toccAiloc,M,&
                          & int((i8*K)*M,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                  else
                     IF(UseGPU)THEN
                        call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,toccAI,M,UoccT,K,0.0E0_realk,&
                             & toccAiloc,M,cublas_handle)
                     ELSE
                        call dgemm('N','N',M,N,K,1.0E0_realk,toccAI,M,UoccT,K,0.0E0_realk,toccAiloc,M)
                     ENDIF
                  endif
               ELSE
                  if(UseGPU1)THEN
                     call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,toccAI,M,UoccEOST,K,0.0E0_realk,toccAiloc,M,&
                          & int((i8*K)*M,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                  else
                     IF(UseGPU)THEN
                        call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,toccAI,M,UoccEOST,K,0.0E0_realk,&
                             & toccAiloc,M,cublas_handle)
                     ELSE
                        call dgemm('N','N',M,N,K,1.0E0_realk,toccAI,M,UoccEOST,K,0.0E0_realk,toccAiloc,M)
                     ENDIF
                  endif
               ENDIF
               IF(VirtTrans)THEN
                !Transform first virtual index (ADIAG,ILOC) => (ALOC,ILOC)
                !Build toccAlocilocJ(nvirt,noccOut,nocc)
                M = nvirt     !rows of Output Matrix
                N = noccOut   !columns of Output Matrix
                K = nvirt     !summation dimension
                if(UseGPU1)THEN
                 call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,UvirtT,K,toccAiloc,K,0.0E0_realk,toccAlociloc,&
                      & M,int((i8*K)*M,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                 call ls_dcopy_acc(nvirt*noccOut,toccAlociloc,1,toccAlocilocJ(offsetO:offsetO2),1,async_id,cublas_handle)
                else
                 IF(UseGPU)THEN
                  call LSBLOCKEDHOSTDGEMM('T','N',M,N,K,1.0E0_realk,UvirtT,K,toccAiloc,K,0.0E0_realk,toccAlociloc,M,cublas_handle)
                 ELSE
                  call dgemm('T','N',M,N,K,1.0E0_realk,UvirtT,K,toccAiloc,K,0.0E0_realk,toccAlociloc,M)
                 ENDIF
                 call dcopy(nvirt*noccOut,toccAlociloc,1,toccAlocilocJ(offsetO),1) 
                endif
               ELSE
                if(UseGPU1)THEN
                 call ls_dcopy_acc(nvirt*noccOut,toccAiloc,1,toccAlocilocJ(offsetO:offsetO2),1,async_id,cublas_handle)
                else
                 call dcopy(nvirt*noccOut,toccAiloc,1,toccAlocilocJ(offsetO),1) 
                endif
               ENDIF               
            ENDDO
            !toccAilocJ is now complete and we can transform J to jloc
            !Build toccBdiag(nvirt,noccOut,noccOut,nvirt)
            !Transform second occupied index (ALOC,ILOC,JDIAG) => (ALOC,ILOC,JLOC)
            M = nvirt*noccOut    !rows of Output Matrix
            N = noccOut          !columns of Output Matrix
            K = nocc             !summation dimension
            IF(DECinfo%DECNP)THEN
             if(UseGPU1)THEN
              call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,toccAlocilocJ,M,UoccT,K,0.0E0_realk,toccBdiag(offsetV:offsetV2),M,&
                   & int((i8*K)*M,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)                  
             else
              IF(UseGPU)THEN
                 call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,toccAlocilocJ,M,UoccT,K,0.0E0_realk,&
                      & toccBdiag(offsetV:),M,cublas_handle)
              ELSE                   
                 call dgemm('N','N',M,N,K,1.0E0_realk,toccAlocilocJ,M,UoccT,K,0.0E0_realk,toccBdiag(offsetV),M)
              ENDIF
             endif
            ELSE
             if(UseGPU1)THEN
                call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,toccAlocilocJ,M,UoccEOST,K,0.0E0_realk,toccBdiag(offsetV:offsetV2),&
                     & M,int((i8*K)*M,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
             else
              IF(UseGPU)THEN
                 call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,toccAlocilocJ,M,UoccEOST,K,0.0E0_realk,&
                      & toccBdiag(offsetV:),M,cublas_handle)
              ELSE                   
                 call dgemm('N','N',M,N,K,1.0E0_realk,toccAlocilocJ,M,UoccEOST,K,0.0E0_realk,toccBdiag(offsetV),M)
              ENDIF
             endif
            ENDIF
         ENDDO
         IF(VirtTrans)THEN
            !$acc exit data delete(toccAI,toccAiloc,toccAlocIloc,toccAlocilocJ) if(UseGPU1)
         ELSE
            !$acc exit data delete(toccAI,toccAiloc,toccAlocilocJ) if(UseGPU1)
         ENDIF
         IF(.NOT.UseGPU1)THEN
            !$acc enter data copyin(Calpha) if(UseGPU)
         ENDIF

         useGPU2 = useGPU1
#ifdef VAR_OPENACC
         !GPU memory requirements in bytes (toccBdiag,toccBloc,Calpha)
         MemGPUreq = (2*nsize4+NBA*nvirt*nocc)*8.0E0_realk
         IF(MemGPUreq.GT.total_gpu)THEN
!            print*,'MemGPUreq',MemGPUreq
!            print*,'total_gpu',total_gpu
            UseGPU2 = .FALSE.
            WRITE(DECInfo%output,*)'Deactivate GPU for toccBloc'
         ENDIF
#endif
         IF(VirtTrans)THEN
            !toccBdiag(a=nvirt,i=noccOut,j=noccOut,B=nvirt) is now complete and we can transform B to bloc
            M = nvirt*noccOut*noccOut    !rows of Output Matrix
            N = nvirt                    !columns of Output Matrix
            K = nvirt                    !summation dimension
            if(UseGPU2)THEN
               !$acc enter data create(toccBloc)
               call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,toccBdiag,M,UvirtT,K,0.0E0_realk,toccBloc,M,&
                    & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
               !$acc exit data delete(toccBdiag) copyout(toccBloc)
            else 
               !$acc exit data copyout(toccBdiag) if(UseGPU1)
               IF(UseGPU)THEN
                  call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,toccBdiag,M,UvirtT,K,0.0E0_realk,&
                       & toccBloc,M,cublas_handle)
               ELSE                   
                  call dgemm('N','N',M,N,K,1.0E0_realk,toccBdiag,M,UvirtT,K,0.0E0_realk,toccBloc,M)
               ENDIF
            endif

            IF(use_bg_buf)THEN
               call mem_pseudo_dealloc(toccAI)
               call mem_pseudo_dealloc(toccAiloc)
               call mem_pseudo_dealloc(toccAlociloc)
               call mem_pseudo_dealloc(toccAlocilocJ)
               call mem_pseudo_dealloc(toccBdiag)
            ELSE
               call mem_dealloc(toccAI)
               call mem_dealloc(toccAiloc)
               call mem_dealloc(toccAlociloc)
               call mem_dealloc(toccAlocilocJ)
               call mem_dealloc(toccBdiag)
            ENDIF

            !reorder toccBloc(nvirt,noccOut,noccOut,nvirt) into toccEOS%p%p(nvirt,noccOut,nvirt,noccOut)
            !Pure OpenMP no GPU 
            dimVOOV = [nvirt,noccOut,noccOut,nvirt]   
            IF(.NOT.use_bg_buf)call tensor_ainit(toccEOS,dimocc)
            !ScaTeLib subroutine. OpenMP parallel. 
            call manual_1243_reordering_dp(dimVOOV,1.0E0_realk,toccBloc,0.0E0_realk,toccEOS%p%p)
            IF(use_bg_buf)THEN
               call mem_pseudo_dealloc(toccBloc)
            ELSE
               call mem_dealloc(toccBloc)
            ENDIF         
         ELSE
            !No Virtual transformation of canonical to Local
            IF(use_bg_buf)THEN
               call mem_pseudo_dealloc(toccAI)
               call mem_pseudo_dealloc(toccAiloc)
               call mem_pseudo_dealloc(toccAlocilocJ)
            ELSE
               call mem_dealloc(toccAI)
               call mem_dealloc(toccAiloc)
               call mem_dealloc(toccAlocilocJ)
            ENDIF
            !$acc exit data copyout(toccBdiag) if(UseGPU1)

            !reorder toccBdiag(nvirt,noccOut,noccOut,nvirt) into toccEOS%p%p(nvirt,noccOut,nvirt,noccOut)
            dimVOOV = [nvirt,noccOut,noccOut,nvirt]   
            IF(.NOT.use_bg_buf)call tensor_ainit(toccEOS,dimocc)
            !ScaTeLib subroutine. OpenMP parallel. 
            call manual_1243_reordering_dp(dimVOOV,1.0E0_realk,toccBdiag,0.0E0_realk,toccEOS%p%p)
            IF(use_bg_buf)THEN
               call mem_pseudo_dealloc(toccBdiag)
            ELSE
               call mem_dealloc(toccBdiag)
            ENDIF                     
         ENDIF
      ENDIF
      !     CALL LSTIMER('RIMP2: toccEOS',TS3,TE3,LUPRI,FORCEPRINT)
   ELSE
      IF(.NOT.use_bg_buf)call tensor_ainit(toccEOS,dimocc)
      nsize = nvirt8*noccOut8*nvirt8*noccOut8
      call ls_dzero8(toccEOS%p%p,nsize)
   ENDIF
   IF(PerformLaplace)THEN
      CALL LSTIMER('DECLTRIMP2: toccEOS',TS2,TE2,LUPRI,FORCEPRINT)
   ELSE
      CALL LSTIMER('DECRIMP2: toccEOS',TS2,TE2,LUPRI,FORCEPRINT)
   ENDIF
   !  CALL LSTIMER('DECRIMP2: tocc          ',TS2,TE2,LUPRI,FORCEPRINT)

   !=====================================================================================
   !  Major Step 6: Generate tvirtEOS(nvirtEOS,nocc,nvirtEOS,nocc)
   !=====================================================================================
   nvirtOut = nvirtEOS
   dimvirt = [nvirtOut,nocc,nvirtOut,nocc]   ! Output order
   IF(PerformVirtualPartitioningEnergy)THEN   

      ! For DECNP, the amplitudes are return in the full AOS space
      ! this mean that virtual and occupied partitioning are equivalent
      ! at this stage. Therefore we return only the occupied amplitudes
      not_DECNP_1: if (.not.DECinfo%DECNP) then
         IF(NBA.GT.0)THEN
            !        CALL LSTIMER('START ',TS3,TE3,LUPRI,FORCEPRINT)
            IF(PerformLaplace)THEN
               !tvirtEOS(a,i,b,j) = sum_l w_l*TauVirt(A,l)*TauVirt(B,l)*TauOcc(I,l)*&
               !        & TauOcc(J,l)*C(alpha,A,I)*C(alpha,B,J)*U(A,a)*U(B,b)*U(I,i)*U(J,j)
               !tvirtEOS(a,i,b,j) = sum_l w_l*Ctmp2(alpha,a,i,l)*Ctmp2(alpha,b,j,l)
               !Ctmp2(alpha,a,i,l) = TauOcc(I,l)*Ctmp(alpha,a,I,l)*U(I,i)
               !Ctmp(alpha,a,I,l) = TauVirt(A,l)*C(alpha,A,I)*U(A,a)
               !           CALL LSTIMER('START ',TS4,TE4,LUPRI,FORCEPRINT)
               nsize1 = nvirtOut*(nocc*i8)*NBA*nLaplace
               IF(use_bg_buf)THEN
                  call mem_pseudo_alloc(Ctmp2,nsize1)
                  call mem_pseudo_alloc(Ctmp,nsize1)
               ELSE
                  call mem_alloc(Ctmp2,nsize1,'RIMP2:Ctmp2D')
                  call mem_alloc(Ctmp,nsize1,'RIMP2:CtmpC')
               ENDIF
               useGPU1 = useGPU
#ifdef VAR_OPENACC
               !GPU memory requirements in bytes (Ctmp,Ctmp2,TauVirtU,TauOccU)
               MemGPUreq = (2*nsize1+NBA*nvirt8*nocc+nvirt8*nvirtOut+nocc8*nocc8+&
                    & dimvirt(1)*dimvirt(2)*i8*dimvirt(3)*dimvirt(4))*8.0E0_realk
               IF(MemGPUreq.GT.total_gpu)THEN
                  !I use total_gpu because at this point noone else should be using the 
                  !device, and free_gpu seem unreliable (mem not freed until it is needed)
                  UseGPU1 = .FALSE.
                  WRITE(DECInfo%output,*)'Deactivate GPU for BuildLTRIMP2VirtModifiedFitCoeff2'
               ENDIF
#endif
               !Ctmp2(alpha,a,i,l) = TauOcc(I,l)*TauVirt(A,l)*Calpha(alpha,A,I)*UvirtEOST(A,a)*U(I,i)
               !copies Ctmp2 and Ctmp to device if(UseGPU1)
               call BuildLTRIMP2VirtModifiedFitCoeff2(NBA,nocc,nvirtOut,nvirt8,nLaplace,Ctmp2,use_bg_buf,&
                    & UseGPU1,nvirt,nocc8,Calpha,TauOcc,UoccT,TauVirt,UvirtT,UvirtEOST,async_id,&
                    & cublas_handle,Ctmp)
               
               IF(.NOT.use_bg_buf)call tensor_ainit(tvirtEOS,dimvirt)
               
               !tvirtEOS(a,i,b,j) = sum_l w_l*Ctmp2(alpha,a,i,l)*Ctmp2(alpha,b,j,l)
               !$acc enter data create(tvirtEOS%p%p) if(UseGPU1)
               factor = 0.0E0_realk
               do l=1,nLaplace               
                  offsetO = 1 + (l-1)*NBA*nvirtOut*nocc
                  offsetO2 = l*NBA*nvirtOut*nocc
                  if(UseGPU1)THEN
                     call ls_dcopy_acc(NBA*nvirtOut*nocc,Ctmp2(offsetO:offsetO2),1,Ctmp,&
                          & 1,async_id,cublas_handle)
                     call ls_dscal_acc(NBA*nvirtOut*nocc,-LaplaceW(l),Ctmp,&
                          & 1,async_id,cublas_handle)
                  else
                     call dcopy(NBA*nvirtOut*nocc,Ctmp2(offsetO),1,Ctmp,1) 
                     call dscal(NBA*nvirtOut*nocc,-LaplaceW(l),Ctmp,1)
                  endif
                  !Ctmp(NBA,ALOC,ILOC)**T*Ctmp2(NBA,BLOC,JLOC,l)
                  M = nvirtOut*nocc          !rows of Output Matrix
                  N = nvirtOut*nocc          !columns of Output Matrix
                  K = NBA                    !summation dimension
                  IF(UseGPU1)THEN
                     call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,Ctmp,K,Ctmp2(offsetO:offsetO2),&
                          & K,factor,tvirtEOS%p%p,M,&
                          & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                          & async_id,cublas_handle)
                  ELSE
                     IF(UseGPU)THEN                        
                        call LSBLOCKEDHOSTDGEMM('T','N',M,N,K,1.0E0_realk,Ctmp,K,Ctmp2(offsetO:),K,factor,&
                             & tvirtEOS%p%p,M,cublas_handle)
                     ELSE
                        call dgemm('T','N',M,N,K,1.0E0_realk,Ctmp,K,Ctmp2(offsetO),K,factor,tvirtEOS%p%p,M)
                     ENDIF
                  ENDIF
                  factor = 1.0E0_realk
               enddo
               !$acc exit data copyout(tvirtEOS%p%p) delete(Ctmp,Ctmp2) if(UseGPU1)
               !           CALL LSTIMER('RIMP2: TampLaplaceVirt',TS4,TE4,LUPRI,FORCEPRINT)
               IF(use_bg_buf)THEN
                  call mem_pseudo_dealloc(Ctmp)
                  call mem_pseudo_dealloc(Ctmp2)
               ELSE
                  call mem_dealloc(Ctmp)
                  call mem_dealloc(Ctmp2)
               ENDIF
            ELSE
               !NON LAPLACE VERSION
               
               !Build tvirtAB(nvirt,nvirt) for given (I,J) 
               nsize1 = nvirt*nvirt
               !Build TvirtAbloc(nvirt,nvirtOut) for given (I,J) 
               nsize2 = MAX(NBA*nvirt,nvirt*nvirtOut)
               !Build Tvirt2(nvirtOut,nvirtOut,nocc) for given (J) 
               nsize3 = nvirtOut*nvirtOut*nocc
               !Build tvirt3(nvirtOut,nvirtOut,nocc,nocc)
               nsize4 = nvirtOut*nvirtOut*nocc*nocc
               !Build tvirt4(nvirtOut,nvirtOut,nocc,nocc)
               useGPU1 = useGPU
#ifdef VAR_OPENACC
               !GPU memory requirements in bytes (tvirtAB,tvirtAbloc,tvirt2,tvirt3,Calpha)
               MemGPUreq = (nsize1+nsize2+nsize3+nsize4+NBA*nvirt*nocc)*8.0E0_realk
               !            print*,'MemGPUreq',MemGPUreq
               !            print*,'total_gpu',total_gpu
               IF(MemGPUreq.GT.total_gpu)THEN
                  UseGPU1 = .FALSE.
                  WRITE(DECInfo%output,*)'Deactivate GPU for tvirt3'
               ENDIF
#endif
               
               IF(use_bg_buf)THEN
                  call mem_pseudo_alloc(tvirt4,nsize4)
                  call mem_pseudo_alloc(tvirt3,nsize4)
                  call mem_pseudo_alloc(tvirt2,nsize3)
                  call mem_pseudo_alloc(tvirtAbloc,nsize2)
                  call mem_pseudo_alloc(tvirtAB,nsize1)
               ELSE
                  call mem_alloc(tvirt4,nsize4,'RIMP2:tvirtabij4')
                  call mem_alloc(tvirt3,nsize4,'RIMP2:tvirtabiJ')
                  call mem_alloc(tvirt2,nsize3,'RIMP2:tvirtabI')
                  call mem_alloc(tvirtAbloc,nsize2,'RIMP2:tvirtAbloc')
                  call mem_alloc(tvirtAB,nsize1,'RIMP2:tvirtAB')
               ENDIF
               
               IF(UseGPU1)THEN
                  !add accumulated FLOPS done in RIMP2_calc_tvirtAB
                  call AddFLOP_FLOPonGPUaccouting(nocc*nocc*& 
                       & (nvirt*nvirt*2.0E0_realk+nvirt*2.0E0_realk+2.0E0_realk)) 
               ENDIF
               !$acc enter data create(tvirtAB,tvirtAbloc,tvirt2,tvirt3) if(UseGPU1)
               DO JDIAG=1,nocc
                  offsetO3 = 1 + (JDIAG-1)*nvirtOut*nvirtOut*nocc
                  offsetO4 = JDIAG*nvirtOut*nvirtOut*nocc
                  DO IDIAG=1,nocc
                     offsetO = 1 + (IDIAG-1)*nvirtOut*nvirtOut
                     offsetO2 = IDIAG*nvirtOut*nvirtOut
                     
                     !copies a vector, Calpha(1:NBA*nvirt,JDIAG), to a tmp tvirtAbloc(1:NBA*nvirt).
                     IJ1 = 1+(JDIAG-1)*NBA*nvirt
                     IJ2 = JDIAG*NBA*nvirt
                     if(UseGPU1)THEN
                        call ls_dcopy_acc(NBA*nvirt,Calpha(IJ1:IJ2),1,tvirtAbloc,1,async_id,cublas_handle)
                     else
                        call dcopy(NBA*nvirt,calpha(IJ1),1,tvirtAbloc,1)                  
                     endif
                     
                     !Build tvirtAB(nvirt,nvirt) = Calpha(1:NBA,nvirt,I)**T*tvirtAbloc(1:NBA,nvirt)
                     M = nvirt                  !rows of Output Matrix
                     N = nvirt                  !columns of Output Matrix
                     K = NBA                    !summation dimension
                     IJ1 = 1+(IDIAG-1)*NBA*nvirt
                     IJ2 = IDIAG*NBA*nvirt
                     IF(UseGPU1)THEN
                        call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,Calpha(IJ1:IJ2),K,tvirtAbloc,K,0.0E0_realk,tvirtAB,M,&
                             & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                     ELSE
                        IF(UseGPU)THEN                        
                           call LSBLOCKEDHOSTDGEMM('T','N',M,N,K,1.0E0_realk,Calpha(IJ1:),K,tvirtAbloc,K,0.0E0_realk,&
                                & tvirtAB,M,cublas_handle)
                        ELSE
                           call dgemm('T','N',M,N,K,1.0E0_realk,Calpha(IJ1),K,tvirtAbloc,K,0.0E0_realk,tvirtAB,M)
                        ENDIF
                     ENDIF
                     
                     !Build tvirtAB(nvirt,nvirt) = tvirtAB(nvirt,nvirt)/deltaEPS
                     call RIMP2_calc_tvirtAB(nvirt,nocc,EVocc,EVvirt,tvirtAB,UseGPU1,IDIAG,JDIAG)
                     
                     !Transform first Virtual index (ADIAG,BDIAG) => (ADIAG,BLOC)
                     M = nvirt                  !rows of Output Matrix
                     N = nvirtOut               !columns of Output Matrix
                     K = nvirt                  !summation dimension
                     IF(DECinfo%DECNP)THEN
                        IF(UseGPU1)THEN
                           call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,tvirtAB,M,UvirtT,K,0.0E0_realk,tvirtAbloc,M,&
                                & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                        ELSE
                           IF(UseGPU)THEN
                              call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,tvirtAB,M,UvirtT,K,0.0E0_realk,&
                                   & tvirtAbloc,M,cublas_handle)
                           ELSE
                              call dgemm('N','N',M,N,K,1.0E0_realk,tvirtAB,M,UvirtT,K,0.0E0_realk,tvirtAbloc,M)
                           ENDIF
                        ENDIF
                     ELSE
                        IF(UseGPU1)THEN
                           call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,tvirtAB,M,UvirtEOST,K,0.0E0_realk,tvirtAbloc,M,&
                                & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                        ELSE
                           IF(UseGPU)THEN
                              call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,tvirtAB,M,UvirtEOST,K,0.0E0_realk,&
                                   & tvirtAbloc,M,cublas_handle)
                           ELSE
                              call dgemm('N','N',M,N,K,1.0E0_realk,tvirtAB,M,UvirtEOST,K,0.0E0_realk,tvirtAbloc,M)
                           ENDIF
                        ENDIF
                     ENDIF
                     
                     !Transform second Virtual index (ADIAG,BLOC) => (ALOC,BLOC)
                     M = nvirtOut               !rows of Output Matrix
                     N = nvirtOut               !columns of Output Matrix
                     K = nvirt                  !summation dimension
                     IF(DECinfo%DECNP)THEN
                      IF(UseGPU1)THEN
                       call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,UvirtT,K,tvirtAbloc,K,0.0E0_realk,tvirt2(offsetO:offsetO2),&
                            & M,int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                      ELSE
                       IF(UseGPU)THEN                        
                          call LSBLOCKEDHOSTDGEMM('T','N',M,N,K,1.0E0_realk,UvirtT,K,tvirtAbloc,K,0.0E0_realk,&
                               & tvirt2(offsetO:),M,cublas_handle)
                       ELSE
                          call dgemm('T','N',M,N,K,1.0E0_realk,UvirtT,K,tvirtAbloc,K,0.0E0_realk,tvirt2(offsetO),M)
                       ENDIF
                      ENDIF
                     ELSE
                      IF(UseGPU1)THEN
                       call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,UvirtEOST,K,tvirtAbloc,K,0.0E0_realk,tvirt2(offsetO:offsetO2),&
                            & M,int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                      ELSE
                       IF(UseGPU)THEN                        
                          call LSBLOCKEDHOSTDGEMM('T','N',M,N,K,1.0E0_realk,UvirtEOST,K,tvirtAbloc,K,0.0E0_realk,&
                               & tvirt2(offsetO:),M,cublas_handle)
                       ELSE
                          call dgemm('T','N',M,N,K,1.0E0_realk,UvirtEOST,K,tvirtAbloc,K,0.0E0_realk,tvirt2(offsetO),M)
                       ENDIF
                      ENDIF
                     ENDIF
                  ENDDO
                  !Done building tvirt2(ALOC,BLOC,IDIAG), transform to (ALOC,BLOC,ILOC)
                  
                  M = nvirtOut*nvirtOut       !rows of Output Matrix
                  N = nocc                    !columns of Output Matrix
                  K = nocc                    !summation dimension
                  if(UseGPU1)then
                     call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,tvirt2,M,UoccT,K,0.0E0_realk,tvirt3(offsetO3:offsetO4),M,&
                          & int((i8*K)*M,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                  else
                     IF(UseGPU)THEN
                        call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,tvirt2,M,UoccT,K,0.0E0_realk,&
                             & tvirt3(offsetO3:),M,cublas_handle)
                     ELSE
                        call dgemm('N','N',M,N,K,1.0E0_realk,tvirt2,M,UoccT,K,0.0E0_realk,tvirt3(offsetO3),M)
                     ENDIF
                  endif
               ENDDO
               !$acc exit data delete(tvirtAB,tvirtAbloc,tvirt2) if(UseGPU)
               
               useGPU2 = useGPU1
#ifdef VAR_OPENACC
               !GPU memory requirements in bytes (toccBdiag,toccBloc,Calpha)
               MemGPUreq = (2*nsize4+NBA*nvirt*nocc)*8.0E0_realk
               !            print*,'MemGPUreq',MemGPUreq
               !            print*,'total_gpu',total_gpu
               IF(MemGPUreq.GT.total_gpu)THEN
                  UseGPU2 = .FALSE.
                  WRITE(DECInfo%output,*)'Deactivate GPU for tvirt4'
               ENDIF
#endif
               
               !Done building tvirt3(ALOC,BLOC,ILOC,JDIAG) transform to (ALOC,BLOC,ILOC,JLOC)            
               M = nvirtOut*nvirtOut*nocc  !rows of Output Matrix
               N = nocc                    !columns of Output Matrix
               K = nocc                    !summation dimension
               if(UseGPU2)then
                  !$acc enter data create(tvirt4)
                  call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,tvirt3,M,UoccT,K,0.0E0_realk,tvirt4,M,&
                       & int((i8*K)*M,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                  !$acc exit data delete(tvirt3) copyout(tvirt4)
               else
                  !$acc exit data copyout(tvirt3) if(UseGPU1)
                  IF(UseGPU)THEN
                     call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,tvirt3,M,UoccT,K,0.0E0_realk,&
                          & tvirt4,M,cublas_handle)
                  ELSE
                     call dgemm('N','N',M,N,K,1.0E0_realk,tvirt3,M,UoccT,K,0.0E0_realk,tvirt4,M)
                  ENDIF
               endif
               
               IF(use_bg_buf)THEN
                  call mem_pseudo_dealloc(tvirtAB)
                  call mem_pseudo_dealloc(tvirtAbloc)
                  call mem_pseudo_dealloc(tvirt2)
                  call mem_pseudo_dealloc(tvirt3)
               ELSE
                  call mem_dealloc(tvirtAB)
                  call mem_dealloc(tvirtAbloc)
                  call mem_dealloc(tvirt2)
                  call mem_dealloc(tvirt3)
               ENDIF
               
               !Reorder tvirt4(ALOC,BLOC,ILOC,JLOC) to tvirtEOS(ALOC,ILOC,BLOC,JLOC)
               dimVVOO = [nvirtOut,nvirtOut,nocc,nocc]   
               IF(.NOT.use_bg_buf)call tensor_ainit(tvirtEOS,dimvirt)
               !ScaTeLib subroutine. OpenMP parallel. 
               call manual_1324_reordering_dp(dimVVOO,1.0E0_realk,tvirt4,0.0E0_realk,tvirtEOS%p%p)
               
               IF(use_bg_buf)THEN
                  call mem_pseudo_dealloc(tvirt4)
               ELSE
                  call mem_dealloc(tvirt4)
               ENDIF
            ENDIF
            !        CALL LSTIMER('RIMP2: tvirtEOS',TS3,TE3,LUPRI,FORCEPRINT)
         ELSE
            IF(.NOT.use_bg_buf)Then
               call tensor_ainit(tvirtEOS,dimvirt)
            ENDIF
            nSize = nvirtOut*nocc*nvirtOut*nocc
            call ls_dzero8(tvirtEOS%p%p,nSize)
         ENDIF
      end if not_DECNP_1
      IF(PerformLaplace)THEN
         CALL LSTIMER('DECLTRIMP2: tvirtEOS',TS2,TE2,LUPRI,FORCEPRINT)
      ELSE
         CALL LSTIMER('DECRIMP2: tvirtEOS',TS2,TE2,LUPRI,FORCEPRINT)
      ENDIF
   ELSE
      if (.not.DECinfo%DECNP) then
         IF(.NOT.use_bg_buf)Then
            call tensor_ainit(tvirtEOS,dimvirt)
         ENDIF
         nSize = nvirtOut*nocc*nvirtOut*nocc
         call ls_dzero8(tvirtEOS%p%p,nSize)
      endif
   ENDIF

   !=====================================================================================
   !  Major Step 7: Generate goccEOS(nvirt,noccEOS,nvirt,noccEOS)
   !=====================================================================================

   IF(NBA.GT.0)THEN
      !     CALL LSTIMER('START ',TS3,TE3,LUPRI,FORCEPRINT)
      nsize = nba*nvirt*noccOut
      IF(use_bg_buf)THEN
         call mem_pseudo_alloc(Calpha2,nsize)
         call mem_pseudo_alloc(Calpha3,nsize)
      ELSE
         call mem_alloc(Calpha2,nsize,'RIMP2:Calha2')
         call mem_alloc(Calpha3,nsize,'RIMP2:Calha3')
      ENDIF

      useGPU1 = useGPU
#ifdef VAR_OPENACC
      !GPU memory requirements in bytes (Calpha2,Calpha3,Calpha)
      MemGPUreq = (2*nsize+NBA*nvirt*nocc+noccOut*noccOut*nvirt*nvirt)*8.0E0_realk
      IF(MemGPUreq.GT.total_gpu)THEN
         UseGPU1 = .FALSE.
         WRITE(DECInfo%output,*)'Deactivate GPU for goccEOS'
      ENDIF
#endif

      ! Transform Calpha(ALPHA,a,i) to local occupied index and local Virt
      ! Transform index delta to local occupied index 
      !(alphaAux;A,Jloc) = (alphaAux;A,J)*U(J,Jloc)     UoccEOST(iDIAG,iLOC)
      M = nba*nvirt  !rows of Output Matrix
      N = noccOut          !columns of Output Matrix
      K = nocc             !summation dimension
      !$acc enter data create(Calpha2,Calpha3) if(UseGPU1)
      IF(DECinfo%DECNP)THEN
         IF(UseGPU1)THEN
            call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccT,K,0.0E0_realk,Calpha2,M,&
                 & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
         ELSE
            IF(UseGPU)THEN
               call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccT,K,0.0E0_realk,&
                    & Calpha2,M,cublas_handle)
            ELSE
               call dgemm('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccT,K,0.0E0_realk,Calpha2,M)
            ENDIF
         ENDIF
      ELSE
         IF(UseGPU1)THEN
            call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccEOST,K,0.0E0_realk,Calpha2,M,&
                 & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
         ELSE
            IF(UseGPU)THEN
               call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccEOST,K,0.0E0_realk,&
                    & Calpha2,M,cublas_handle)
            ELSE
               call dgemm('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccEOST,K,0.0E0_realk,Calpha2,M)
            ENDIF
         ENDIF
      ENDIF
      IF(VirtTrans)THEN
         !Virtual transformation
         DO I=1,noccOut
            offsetO = 1+(I-1)*NBA*nvirt
            offsetO2 = I*NBA*nvirt
            M = NBA        !rows of Output Matrix
            N = nvirt      !columns of Output Matrix
            K = nvirt      !summation dimension
            !AlphaCD3(ALPHAAUX,BLOC,JLOC) = AlphaCD2(ALPHAAUX,BDIAG,JLOC)*UvirtT(BDIAG,BLOC)
            IF(UseGPU1)THEN
               call ls_dgemm_acc('N','N',M,N,K,1.0E0_8,Calpha2(offsetO:offsetO2),M,UvirtT,K,0.0E0_8,Calpha3(offsetO:offsetO2),M,&
                    & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
            ELSE
               IF(UseGPU)THEN
                  call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_8,Calpha2(offsetO:),M,UvirtT,K,0.0E0_8,&
                       & Calpha3(offsetO:),M,cublas_handle)
               ELSE
                  call DGEMM('N','N',M,N,K,1.0E0_8,Calpha2(offsetO),M,UvirtT,K,0.0E0_8,Calpha3(offsetO),M)
               ENDIF
            ENDIF
         ENDDO
         if(UseGPU1)THEN
            call ls_dcopy_acc(NBA*nvirt*noccOut,Calpha3,1,Calpha2,1,async_id,cublas_handle)
         else
            call dcopy(NBA*nvirt*noccOut,Calpha3,1,Calpha2,1) 
         endif
      ELSE
         !No Virt trans just copy 
         if(UseGPU1)THEN
            call ls_dcopy_acc(NBA*nvirt*noccOut,Calpha2,1,Calpha3,1,async_id,cublas_handle)
         else
            call dcopy(NBA*nvirt*noccOut,Calpha2,1,Calpha3,1) 
         endif
      ENDIF
      IF(.NOT.use_bg_buf) call tensor_ainit(goccEOS,dimocc)
      
      !Memory on device during this dgemm: Calpha(NBA,nvirt,nocc)+goccEOS%p%p(nvirt*noccOut,nvirt*noccOut)
      !                                   +Calpha3(NBA,nvirt,noccOut)+Calpha2(NBA,nvirt,noccOut)
      !Calpha(NBA,ALOC,ILOC)**T*Calpha(NBA,BLOC,JLOC)
      M = nvirt*noccOut          !rows of Output Matrix
      N = nvirt*noccOut          !columns of Output Matrix
      K = NBA                    !summation dimension
      IF(UseGPU1)THEN
         !$acc enter data create(goccEOS%p%p)
         call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,Calpha3,K,Calpha2,K,0.0E0_realk,goccEOS%p%p,M,&
              & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
         !$acc exit data copyout(goccEOS%p%p) delete(Calpha3,Calpha2)
      ELSE
         !$acc exit data delete(Calpha3,Calpha2) IF(UseGPU1)
         IF(UseGPU)THEN                        
            call LSBLOCKEDHOSTDGEMM('T','N',M,N,K,1.0E0_realk,Calpha3,K,Calpha2,K,0.0E0_realk,&
                 & goccEOS%p%p,M,cublas_handle)
         ELSE
            call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3,K,Calpha2,K,0.0E0_realk,goccEOS%p%p,M)
         ENDIF
      ENDIF

      IF(use_bg_buf)THEN
         call mem_pseudo_dealloc(Calpha3)
         call mem_pseudo_dealloc(Calpha2)
      ELSE
         call mem_dealloc(Calpha3)
         call mem_dealloc(Calpha2)
      ENDIF
      !     CALL LSTIMER('RIMP2: goccEOS',TS3,TE3,LUPRI,FORCEPRINT)
    ELSE
      IF(.NOT.use_bg_buf)call tensor_ainit(goccEOS,dimocc)
      nSize = nvirt*noccOut*nvirt*noccOut
      call ls_dzero8(goccEOS%p%p,nsize)
    ENDIF
    CALL LSTIMER('DECRIMP2: goccEOS',TS2,TE2,LUPRI,FORCEPRINT)

    !=====================================================================================
    !  Major Step 8: Generate gvirtEOS(nvirtEOS,nocc,nvirtEOS,nocctot)
    !=====================================================================================
    IF(PerformVirtualPartitioningEnergy)THEN
       not_DECNP_2: if (.not. DECinfo%DECNP) then
          dimvirt = [nvirtOut,nocc,nvirtOut,nocctot]   ! Output order
          IF(NBA.GT.0)THEN
             
             nsize = nba*nvirtOut*nocctot
             nsize2 = nba*nvirtOut*nocctot
             IF(use_bg_buf)THEN
                call mem_pseudo_alloc(Calpha3,nsize)
                call mem_pseudo_alloc(Calpha2,nsize2)
             ELSE
                call mem_alloc(Calpha3,nsize,'RIMP2:Calha3C')
                call mem_alloc(Calpha2,nsize2,'RIMP2:Calha2B')
             ENDIF
             
             useGPU1 = useGPU
#ifdef VAR_OPENACC
             !GPU memory requirements in bytes (Calpha2,Calpha3,Calpha)
             IF(fc)THEN
                nsize4 = nba*nvirtOut*nocctot
                MemGPUreq = (nsize+nsize2+nsize4+NBA*nvirt*nocc)*8.0E0_realk
             ELSE
                MemGPUreq = (nsize+nsize2+NBA*nvirt*nocc+nvirtOut*nocctot*nvirtOut*nocctot)*8.0E0_realk
             ENDIF
             IF(MemGPUreq.GT.total_gpu)THEN
                UseGPU1 = .FALSE.
                WRITE(DECInfo%output,*)'Deactivate GPU for gvirtEOS'
             ENDIF
#endif
             
             !$acc enter data create(Calpha2) if(UseGPU1)
             IF(DECinfo%DECNP)THEN
                !call RIMP2_TransAlpha2(nocctot,nvirt,nvirtOut,nba,UvirtT,Calpha,Calpha2,useGPU1)
                DO I=1,noccOut
                   offsetO = 1+(I-1)*NBA*nvirt
                   offsetO2 = I*NBA*nvirt
                   offsetO3 = 1+(I-1)*NBA*nvirtOut
                   offsetO4 = I*NBA*nvirtOut
                   M = NBA        !rows of Output Matrix
                   N = nvirtOut   !columns of Output Matrix
                   K = nvirt      !summation dimension
                   !Calpha2(NBA,nvirtOut,nocctot) = Calpha(NBA,nvirt,nocctot)*UvirtT(nvirt,nvirtOut)
                   IF(UseGPU1)THEN
                    call ls_dgemm_acc('N','N',M,N,K,1.0E0_8,Calpha(offsetO:offsetO2),M,UvirtT,K,0.0E0_8,Calpha2(offsetO3:offsetO4),&
                           & M,int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                   ELSE
                      IF(UseGPU)THEN
                         call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_8,Calpha(offsetO:),M,UvirtT,K,0.0E0_8,&
                              & Calpha2(offsetO3:),M,cublas_handle)
                      ELSE
                         call DGEMM('N','N',M,N,K,1.0E0_8,Calpha(offsetO),M,UvirtT,K,0.0E0_8,Calpha2(offsetO3),M)
                      ENDIF
                   ENDIF
                ENDDO
             ELSE
                !call RIMP2_TransAlpha2(nocctot,nvirt,nvirtOut,nba,UvirtEOST,Calpha,Calpha2,useGPU1)
                DO I=1,nocctot
                   offsetO = 1+(I-1)*NBA*nvirt
                   offsetO2 = I*NBA*nvirt
                   offsetO3 = 1+(I-1)*NBA*nvirtOut
                   offsetO4 = I*NBA*nvirtOut
                   M = NBA        !rows of Output Matrix
                   N = nvirtOut   !columns of Output Matrix
                   K = nvirt      !summation dimension
                   !Calpha2(NBA,nvirtOut,nocctot) = Calpha(NBA,nvirt,nocctot)*UvirtT(nvirt,nvirtOut)
                   IF(UseGPU1)THEN
                      call ls_dgemm_acc('N','N',M,N,K,1.0E0_8,Calpha(offsetO:offsetO2),M,UvirtEOST,K,0.0E0_8,&
                           & Calpha2(offsetO3:offsetO4),M,&
                           & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                   ELSE
                      IF(UseGPU)THEN
                         call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_8,Calpha(offsetO:),M,UvirtEOST,K,0.0E0_8,&
                              & Calpha2(offsetO3:),M,cublas_handle)
                      ELSE
                         call DGEMM('N','N',M,N,K,1.0E0_8,Calpha(offsetO),M,UvirtEOST,K,0.0E0_8,Calpha2(offsetO3),M)
                      ENDIF
                   ENDIF
                ENDDO
             ENDIF
             
             IF(.NOT.first_order)THEN
                !$acc exit data delete(Calpha) if(UseGPU)
             ENDIF
             
             IF(fc)THEN
                nsize4 = nba*nvirtOut*nocctot
                IF(use_bg_buf)THEN
                   call mem_pseudo_alloc(Calpha4,nsize4)
                ELSE
                   call mem_alloc(Calpha4,nsize4,'RIMP2:Calha4B')
                ENDIF
                
                !Look at the MP2 code for discussion on frozen core and first_order_integrals
                !and the order of core and valence in nocctot
                
                !$acc enter data create(Calpha4)  if(UseGPU1)
                call PlaceCoreOrbFirst(Calpha2,NBA,nvirtOut,nocctot,ncore,nocc,Calpha4,UseGPU1)
                !$acc exit data delete(Calpha2) if(UseGPU1)

                ! Transform index delta to local occupied index 
                !(alphaAux;gamma,Jloc) = (alphaAux;gamma,J)*U(J,Jloc)    
                M = nba*nvirtOut     !rows of Output Matrix
                N = nocctot          !columns of Output Matrix
                K = nocctot          !summation dimension
                IF(UseGPU1)THEN
                   !$acc enter data create(Calpha3) 
                   call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,Calpha4,M,UoccallT,K,0.0E0_realk,Calpha3,M,&
                        & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                   !$acc exit data delete(Calpha4)
                ELSE
                   IF(UseGPU)THEN
                      call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,Calpha4,M,UoccallT,K,0.0E0_realk,&
                           & Calpha3,M,cublas_handle)
                   ELSE
                      call dgemm('N','N',M,N,K,1.0E0_realk,Calpha4,M,UoccallT,K,0.0E0_realk,Calpha3,M)
                   ENDIF
                ENDIF
                
                IF(use_bg_buf)THEN
                   call mem_pseudo_dealloc(Calpha4)
                ELSE
                   call mem_dealloc(Calpha4)
                ENDIF
             ELSE
                ! Transform index delta to local occupied index 
                !(alphaAux;gamma,Jloc) = (alphaAux;gamma,J)*U(J,Jloc)     UoccEOST(iDIAG,iLOC)
                M = nba*nvirtOut     !rows of Output Matrix
                N = nocc             !columns of Output Matrix
                K = nocc             !summation dimension
                IF(UseGPU1)THEN
                   !$acc enter data create(Calpha3)
                   call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,Calpha2,M,UoccT,K,0.0E0_realk,Calpha3,M,&
                        & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                   !$acc exit data delete(Calpha2)
                ELSE
                   IF(UseGPU)THEN
                      call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,Calpha2,M,UoccT,K,0.0E0_realk,&
                           & Calpha3,M,cublas_handle)
                   ELSE
                      call dgemm('N','N',M,N,K,1.0E0_realk,Calpha2,M,UoccT,K,0.0E0_realk,Calpha3,M)
                   ENDIF
                ENDIF
             ENDIF
             
             IF(.NOT.use_bg_buf)call tensor_ainit(gvirtEOS,dimvirt)
             
             !Copy valence part to Calpha2(NBA,nvirtOut,nocc) = Calpha3(NBA,nvirtOut,ncore+1:nocctot) 
             IJ1 = 1+offset*NBA*nvirtOut
             IJ2 = NBA*nvirtOut*nocctot
             if(UseGPU1)THEN
                !$acc enter data create(Calpha2)
                call ls_dcopy_acc(NBA*nvirtOut*nocc,Calpha3(IJ1:IJ2),1,Calpha2,1,async_id,cublas_handle)
             else
                call dcopy(NBA*nvirtOut*nocc,Calpha3(IJ1),1,Calpha2,1) 
             endif
             
             !Calpha2(NBA,ALOC,ILOC)**T*Calpha3(NBA,BLOC,JLOC)
             M = nvirtOut*nocc          !rows of Output Matrix
             N = nvirtOut*nocctot       !columns of Output Matrix
             K = NBA                    !summation dimension
             IF(UseGPU1)THEN
                !$acc enter data create(gvirtEOS%p%p) 
                call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,Calpha2,K,Calpha3,K,0.0E0_realk,gvirtEOS%p%p,M,&
                     & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                !$acc exit data copyout(gvirtEOS%p%p) delete(Calpha3,Calpha2)
             ELSE
                IF(UseGPU)THEN                        
                   call LSBLOCKEDHOSTDGEMM('T','N',M,N,K,1.0E0_realk,Calpha2,K,Calpha3,K,0.0E0_realk,&
                        & gvirtEOS%p%p,M,cublas_handle)
                ELSE
                   call dgemm('T','N',M,N,K,1.0E0_realk,Calpha2,K,Calpha3,K,0.0E0_realk,gvirtEOS%p%p,M)
                ENDIF
             ENDIF
             
             IF(use_bg_buf)THEN
                call mem_pseudo_dealloc(Calpha2)
                call mem_pseudo_dealloc(Calpha3)
             ELSE
                call mem_dealloc(Calpha2)
                call mem_dealloc(Calpha3)
             ENDIF
             IF(.NOT.first_order)THEN
                IF(use_bg_buf)THEN
                   call mem_pseudo_dealloc(Calpha)
                ELSE
                   call mem_dealloc(Calpha)
                ENDIF
             ENDIF
             !        CALL LSTIMER('RIMP2: gvirtEOS',TS3,TE3,LUPRI,FORCEPRINT)
          ELSE
             IF(.NOT.use_bg_buf)call tensor_ainit(gvirtEOS,dimvirt)
             nSize = nvirtOut*nocc*nvirtOut*nocctot
             call ls_dzero8(gvirtEOS%p%p,nsize)
          ENDIF
       else ! DECNP: dealloc stuff
          if (.not.first_order) then
             if (NBA > 0) then
                !$acc exit data delete(Calpha) if(UseGPU)
                if(use_bg_buf)then
                   call mem_pseudo_dealloc(Calpha)
                else
                   call mem_dealloc(Calpha)
                endif
             endif
          end if
       end if not_DECNP_2
       CALL LSTIMER('DECRIMP2: gvirtEOS',TS2,TE2,LUPRI,FORCEPRINT)
    ELSE
       not_DECNP_4: if (.not. DECinfo%DECNP) then
          IF(.NOT.use_bg_buf)call tensor_ainit(gvirtEOS,dimvirt)
          nSize = nvirtOut*nocc*nvirtOut*nocctot
          call ls_dzero8(gvirtEOS%p%p,nsize)
       endif not_DECNP_4
       if (.not.first_order) then
          if (NBA > 0) then
             !$acc exit data delete(Calpha) if(UseGPU)
             if(use_bg_buf)then
                call mem_pseudo_dealloc(Calpha)
             else
                call mem_dealloc(Calpha)
             endif
          endif
       end if
    ENDIF
   !=====================================================================================
   !  Major Step 9: Collect toccEOS, tvirtEOS, goccEOS, and gvirtEOS
   !=====================================================================================

#ifdef VAR_MPI
   IF(CollaborateWithSlaves) then
      call time_start_phase( PHASE_IDLE )
      call lsmpi_barrier(infpar%lg_comm)
      call time_start_phase( PHASE_COMM )
      CALL LSTIMER('RIMP2: Load imbalance',TS2,TE2,LUPRI,FORCEPRINT)
      ! occupied part
      nSize = nvirt8*noccEOS8*nvirt8*noccEOS8
      call lsmpi_reduction(toccEOS%p%p,nsize,infpar%master,infpar%lg_comm)
      nSize = nvirt8*noccEOS8*nvirt8*noccEOS8
      call lsmpi_reduction(goccEOS%p%p,nSize,infpar%master,infpar%lg_comm)
      ! virtual part
      if (.not. DECinfo%DECNP) then
         IF(PerformVirtualPartitioningEnergy)THEN
            nSize = nvirtEOS8*nocc8*nvirtEOS8*nocc8
            call lsmpi_reduction(tvirtEOS%p%p,nSize,infpar%master,infpar%lg_comm)
            nSize = nvirtEOS8*nocc8*nvirtEOS8*nocctot8
            call lsmpi_reduction(gvirtEOS%p%p,nsize,infpar%master,infpar%lg_comm)
         ENDIF
      end if
      call time_start_phase(PHASE_WORK)
      if (.not. Master) then
         call tensor_free(goccEOS)
         call tensor_free(toccEOS)
         if (.not. DECinfo%DECNP) then
            call tensor_free(gvirtEOS)
            call tensor_free(tvirtEOS)
         end if
      endif
      CALL LSTIMER('DECRIMP2: Reduction toccEOS,goccEOS,..',TS2,TE2,LUPRI,FORCEPRINT)
   ENDIF
#endif
   
   IF(first_order)THEN

      !=====================================================================================
      !  first_order prop: Generate djik(nvirtAOS,noccEOS,noccEOS,noccAOS=nocctot)
      !=====================================================================================
      dimvirt = [nvirt,noccEOS,noccEOS,nocctot]   ! Output order
      IF(NBA.GT.0)THEN
         nsize2 = nba*MAX(nvirt8*noccEOS8,nocctot8*nocctot8)
         nsize3 = nba*MAX(nvirt8*noccEOS8,nocc8*nocctot8)
         IF(use_bg_buf)THEN
            call mem_pseudo_alloc(Calpha2,nsize2)
            call mem_pseudo_alloc(Calpha3,nsize3)
         ELSE
            call mem_alloc(Calpha2,nsize2,'RIMP2:Calha2D')
            call mem_alloc(Calpha3,nsize3,'RIMP2:Calha3D')
         ENDIF

         !        CALL LSTIMER('START ',TS3,TE3,LUPRI,FORCEPRINT)
         !(alphaAux;nvirt,JnoccEOS) = (alphaAux;nvirt,J)*UoccEOST(J,JnoccEOS)
         M = nba*nvirt        !rows of Output Matrix
         N = noccEOS          !columns of Output Matrix
         K = nocc             !summation dimension
         if(UseGPU)then
            !$acc enter data create(Calpha2,Calpha3)
            call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccEOST,K,0.0E0_realk,Calpha2,M,&
                 & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
         else
!            IF(UseGPU)THEN
!               call LSBLOCKEDHOSTDGEMM('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccEOST,K,0.0E0_realk,&
!                    &  Calpha2,M,cublas_handle)
!            ELSE
            call dgemm('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccEOST,K,0.0E0_realk,Calpha2,M)
!            ENDIF
         endif
            !(alphaAux,nvirtAOS,noccEOS) = (alphaAux;nvirt,noccEOS)*UvirtT(nvirt,nvirtAOS)
!         call RIMP2_TransAlpha2(noccEOS,nvirt,nvirt,nba,UvirtT,Calpha2,Calpha3,useGPU)
         DO I=1,noccEOS
            offsetO = 1+(I-1)*NBA*nvirt
            offsetO2 = I*NBA*nvirt
            M = NBA        !rows of Output Matrix
            N = nvirt      !columns of Output Matrix
            K = nvirt      !summation dimension
            !Calpha3(NBA,nvirtOut,noccEOS) = Calpha2(NBA,nvirt,noccEOS)*UvirtT(nvirt,nvirtAOS)
            IF(UseGPU)THEN
               call ls_dgemm_acc('N','N',M,N,K,1.0E0_8,Calpha2(offsetO:offsetO2),M,UvirtT,K,0.0E0_8,Calpha3(offsetO:offsetO2),M,&
                    & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
            ELSE
!             IF(UseGPU)THEN
!               call LSBLOCKEDHOSTDGEMM()
!             ELSE
               call DGEMM('N','N',M,N,K,1.0E0_8,Calpha2(offsetO),M,UvirtT,K,0.0E0_8,Calpha3(offsetO),M)
!             ENDIF
            ENDIF
         ENDDO
         !$acc exit data delete(Calpha2) if(useGPU)
         !       CALL LSTIMER('START ',TS2,TE2,LUPRI)
         intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
         intspec(2) = 'R' !Regular AO basis function on center 3
         intspec(3) = 'R' !Regular AO basis function on center 4
         intspec(4) = 'C' !Coulomb Operator
         intspec(5) = 'C' !Coulomb Operator
         call Build_CalphaMO2(MyFragment%mylsitem,master,nbasis,nbasis,nbasisAux,LUPRI,&
            & FORCEPRINT,CollaborateWithSlaves,CoccEOS,noccEOS,CoccTmp,nCoccTmp,&
            & mynum,numnodes,CalphaOcc,NBA,ABdecomp,ABdecompCreate,intspec,&
            & use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
         !        CALL LSTIMER('DECRIMP2: CalphaOO',TS2,TE2,LUPRI,FORCEPRINT)
         IF(nCoccTmp.NE.nocctot)call lsquit('Error in djik dim4',-1)
         !  djikEOS(nvirtAOS,noccEOS,noccEOS,noccAOS)
         IF(.NOT.use_bg_buf)call tensor_ainit(djik,dimvirt)

         M = nvirt*noccEOS        !rows of Output Matrix
         N = noccEOS*nocctot      !columns of Output Matrix
         K = NBA                  !summation dimension
         if(UseGPU)then            
            !$acc enter data create(djik%p%p) copyin(CalphaOcc)
            call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,Calpha3,M,CalphaOcc,K,0.0E0_realk,djik%p%p,M,&
                 & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
            !$acc exit data delete(Calpha3,CalphaOcc) copyout(djik%p%p)
         else
!            IF(UseGPU)THEN                        
!               call LSBLOCKEDHOSTDGEMM('T','N',M,N,K,1.0E0_realk,Calpha3,K,CalphaOcc,K,0.0E0_realk,djik%p%p,M,cublas_handle)
!            ELSE
               call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3,K,CalphaOcc,K,0.0E0_realk,djik%p%p,M)
!            ENDIF
         endif
         IF(use_bg_buf)THEN
            call mem_pseudo_dealloc(CalphaOcc)
            call mem_pseudo_dealloc(Calpha3)
            call mem_pseudo_dealloc(Calpha2)
         ELSE
            call mem_dealloc(CalphaOcc)
            call mem_dealloc(Calpha3)
            call mem_dealloc(Calpha2)
         ENDIF
         !        CALL LSTIMER('RIMP2: djik',TS3,TE3,LUPRI,FORCEPRINT)
      ELSE
         IF(.NOT.use_bg_buf)call tensor_ainit(djik,dimvirt)
         nSize = nvirt*noccEOS*noccEOS*nocctot
         call ls_dzero8(djik%p%p,nsize)
      ENDIF

      !=====================================================================================
      !  first_order prop: Generate blad(nvirtEOS,noccAOS,nvirtEOS,nvirtAOS)
      !=====================================================================================  

      dimvirt = [nvirtEOS,nocc,nvirtEOS,nvirt]   ! Output order
      IF(NBA.GT.0)THEN
         !        CALL LSTIMER('START ',TS3,TE3,LUPRI,FORCEPRINT)
         nsize = nba*nvirt*MAX(nocc,nvirt)
         IF(use_bg_buf)THEN
            call mem_pseudo_alloc(Calpha2,nsize)
         ELSE
            call mem_alloc(Calpha2,nsize,'RIMP2:Calha2E')
         ENDIF
         !(alphaAux,nvirtEOS,noccAOS) = (alphaAux;nvirt,noccAOS)*Uvirt(nvirt,nvirtEOS)
         nsize = nba*nvirtEOS*nocc
         IF(use_bg_buf)THEN
            call mem_pseudo_alloc(Calpha3,nsize)
         ELSE
            call mem_alloc(Calpha3,nsize,'RIMP2:Calha3E')
         ENDIF
         !$acc enter data create(Calpha2,Calpha3) if(useGPU)
         !(alphaAux;nvirt,noccAOS) = (alphaAux;nvirt,nocc)*U(nocc,noccAOS)
         M = nba*nvirt        !rows of Output Matrix
         N = nocc             !columns of Output Matrix
         K = nocc             !summation dimension
         IF(UseGPU)THEN
            call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccT,K,0.0E0_realk,Calpha2,M,&
                 & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
         ELSE
!             IF(UseGPU)THEN
!               call LSBLOCKEDHOSTDGEMM()
!             ELSE
            call dgemm('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccT,K,0.0E0_realk,Calpha2,M)
!             ENDIF
         ENDIF
         !call RIMP2_TransAlpha2(nocc,nvirt,nvirtEOS,nba,UvirtEOST,Calpha2,Calpha3,useGPU)   
         DO I=1,nocc
            offsetO  = 1+(I-1)*NBA*nvirt
            offsetO2 = I*NBA*nvirt
            offsetO3 = 1+(I-1)*NBA*nvirtEOS
            offsetO4 = I*NBA*nvirtEOS
            M = NBA        !rows of Output Matrix
            N = nvirtEOS   !columns of Output Matrix
            K = nvirt      !summation dimension
            !Calpha3(NBA,nvirtEOS,nocc) = Calpha2(NBA,nvirt,nocc)*UvirtEOST(nvirt,nvirtEOS)
            IF(UseGPU)THEN
              call ls_dgemm_acc('N','N',M,N,K,1.0E0_8,Calpha2(offsetO:offsetO2),M,UvirtEOST,K,0.0E0_8,Calpha3(offsetO3:offsetO4),&
                   & M,int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
            ELSE
!             IF(UseGPU)THEN
!               call LSBLOCKEDHOSTDGEMM()
!             ELSE
               call DGEMM('N','N',M,N,K,1.0E0_8,Calpha2(offsetO),M,UvirtEOST,K,0.0E0_8,Calpha3(offsetO3),M)
!             ENDIF
            ENDIF
         ENDDO
         !$acc exit data delete(Calpha2,Calpha) if(UseGPU)
         !        CALL LSTIMER('START ',TS2,TE2,LUPRI)
         intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
         intspec(2) = 'R' !Regular AO basis function on center 3
         intspec(3) = 'R' !Regular AO basis function on center 4
         intspec(4) = 'C' !Coulomb Operator
         intspec(5) = 'C' !Coulomb Operator
         call Build_CalphaMO2(MyFragment%mylsitem,master,nbasis,nbasis,nbasisAux,LUPRI,&
            & FORCEPRINT,CollaborateWithSlaves,CvirtEOS,nvirtEOS,CvirtAOS,nvirt,&
            & mynum,numnodes,CalphaVV,NBA,ABdecomp,ABdecompCreate,intspec,&
            & use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
         !        CALL LSTIMER('DECRIMP2: CalphaVV',TS2,TE2,LUPRI,FORCEPRINT)
         !generate blad(nvirtEOS,noccAOS,nvirtEOS,nvirtAOS)
         IF(.NOT.use_bg_buf)call tensor_ainit(blad,dimvirt)
         !$acc enter data create(blad%p%p) copyin(CalphaVV)  if(UseGPU)

         M = nvirtEOS*nocc        !rows of Output Matrix
         N = nvirtEOS*nvirt       !columns of Output Matrix
         K = NBA                  !summation dimension
         if(UseGPU)then            
            !$acc enter data create(djik%p%p) copyin(CalphaOcc)
            call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,Calpha3,M,CalphaVV,K,0.0E0_realk,blad%p%p,M,&
                 & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
            !$acc exit data delete(Calpha3,CalphaVV) copyout(blad%p%p)
         else
            call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3,K,CalphaVV,K,0.0E0_realk,blad%p%p,M)
         endif
         IF(use_bg_buf)THEN
            call mem_pseudo_dealloc(CalphaVV)
            call mem_pseudo_dealloc(Calpha3)
            call mem_pseudo_dealloc(Calpha2)
            call mem_pseudo_dealloc(Calpha)
         ELSE
            call mem_dealloc(CalphaVV)
            call mem_dealloc(Calpha3)
            call mem_dealloc(Calpha2)
            call mem_dealloc(Calpha)
         ENDIF
         !        CALL LSTIMER('RIMP2: blad',TS3,TE3,LUPRI,FORCEPRINT)
      ELSE
         IF(.NOT.use_bg_buf)call tensor_ainit(blad,dimvirt)
         nSize = nvirtEOS*nocc*nvirtEOS*nvirt
         call ls_dzero8(blad%p%p,nsize)
      ENDIF

      !=====================================================================================
      !  first_order reduction: djik and blad 
      !=====================================================================================

#ifdef VAR_MPI
      IF(CollaborateWithSlaves) then
         call time_start_phase( PHASE_IDLE )
         call lsmpi_barrier(infpar%lg_comm)
         call time_start_phase( PHASE_COMM )
         nSize = nvirt*noccEOS*noccEOS*nocctot
         call lsmpi_reduction(djik%p%p,nsize,infpar%master,infpar%lg_comm)
         nSize = nvirtEOS*nocc*nvirtEOS*nvirt
         call lsmpi_reduction(blad%p%p,nsize,infpar%master,infpar%lg_comm)
         call time_start_phase( PHASE_WORK )
         if (.not. Master) then
            call tensor_free(djik)
            call tensor_free(blad)
         endif
      ENDIF
#endif
   ENDIF

   IF(UseGPU)THEN
      !$acc exit data delete(EVocc,EVvirt,UoccEOST,UvirtEOST,UoccT,UvirtT) if(.not. fc)
      !$acc exit data delete(EVocc,EVvirt,UoccEOST,UvirtEOST,UoccT,UvirtT,UoccallT) if(fc)
      !$acc exit data delete(TauOcc,TauVirt,LaplaceW) if(PerformLaplace)
   ENDIF

   IF(use_bg_buf)THEN
      call mem_pseudo_dealloc(ABdecomp) 
      !Order is important
      IF(first_order)THEN
         call mem_pseudo_dealloc(CoccTmp) 
      ENDIF
      if(fc) then
         call mem_pseudo_dealloc(CDIAGoccALL) 
         call mem_pseudo_dealloc(UoccallT) 
      endif
      IF(first_order)THEN
         call mem_pseudo_dealloc(CoccEOS)
         call mem_pseudo_dealloc(CvirtEOS)
         call mem_pseudo_dealloc(CvirtAOS)
      ENDIF
      call mem_pseudo_dealloc(UoccT) 
      call mem_pseudo_dealloc(UvirtEOST)
      call mem_pseudo_dealloc(UvirtT) 
      call mem_pseudo_dealloc(UoccEOST) 
      call mem_pseudo_dealloc(EVvirt)
      call mem_pseudo_dealloc(EVocc)
      IF(PerformLaplace)THEN
         call mem_pseudo_dealloc(TauOcc)
         call mem_pseudo_dealloc(TauVirt)
      ENDIF
   ELSE
      call mem_dealloc(ABdecomp) 
      !Order is not important
      IF(PerformLaplace)THEN
         call mem_dealloc(TauVirt)
         call mem_dealloc(TauOcc)
      ENDIF
      call mem_dealloc(EVocc)
      call mem_dealloc(EVvirt)
      call mem_dealloc(UoccEOST) 
      call mem_dealloc(UvirtT) 
      call mem_dealloc(UvirtEOST)
      call mem_dealloc(UoccT) 
      IF(first_order)THEN
         call mem_dealloc(CvirtAOS)
         call mem_dealloc(CvirtEOS)
         call mem_dealloc(CoccEOS)
         call mem_dealloc(CoccTmp) 
      ENDIF
      if(fc) then
         call mem_dealloc(UoccallT) 
         call mem_dealloc(CDIAGoccALL) 
      endif
   ENDIF

#ifdef VAR_CUBLAS

   ! Destroy the CUBLAS context
   stat = cublasDestroy_v2(cublas_handle)

#endif

   call LSTIMER('START',tcmpi2,twmpi2,DECinfo%output)
   tmpidiff = twmpi2-twmpi1
#ifdef VAR_MPI
   if(DECinfo%PL>0) write(DECinfo%output,'(a,i12,g18.8)') 'RANK, TIME(s) ',infpar%mynum,tmpidiff
   if(master) write(DECinfo%output,'(1X,a,g18.8)') 'TIME INTEGRALLOOP(s) = ', tmpidiff
#endif
   if(.not. master) then
      ! effective time for slaves
      MyFragment%slavetime_work(MODEL_RIMP2) = tmpidiff
      call end_flop_counter(flops,gpuflops)
   end if

#ifdef VAR_MPI
   ! If slaves were not invoked
   ! then we of course skip the reduction.
   MPIcollect: if(wakeslave) then

      call time_start_phase( PHASE_IDLE )
      call lsmpi_barrier(infpar%lg_comm)
      call time_start_phase( PHASE_COMM )
      ! FLOP counting
      if(master) then
         flops=0.0E0_realk  ! we want to count only flops from slaves (these were set above)
         gpuflops = 0.0E0_realk ! we want to count only gpu flops from slaves (these were set above)
         ! Total time for all slaves (not local master itself)
         MyFragment%slavetime_work(MODEL_RIMP2)=0.0E0_realk
      end if

      call lsmpi_reduction(flops,infpar%master,infpar%lg_comm)
      call lsmpi_reduction(gpuflops,infpar%master,infpar%lg_comm)
      if(master)MyFragment%flops_slaves=flops !save flops for local slaves (not local master)
      if(master)MyFragment%gpu_flops_slaves=gpuflops !save flops for local slaves (not local master)

      ! Total time for all slaves (not local master itself)
      if(master) MyFragment%slavetime_work(MODEL_RIMP2)=0.0E0_realk
      call lsmpi_reduction(MyFragment%slavetime_work(MODEL_RIMP2),infpar%master,infpar%lg_comm)
      call time_start_phase( PHASE_WORK )
      if(.not. master) then ! SLAVE: Done with arrays and fragment
         call atomic_fragment_free(MyFragment)
      end if
   end if MPIcollect

   ! Number of MPI tasks (Could change to nAuxBasis)
   MyFragment%ntasks = nAtomsAux
#endif

   IF(ChangedDefault)THEN
      call set_default_AOs(oldAORegular,oldAOdfAux) !revert Changes
   ENDIF
   IF(PerformLaplace)THEN
      call mem_dealloc(LaplaceW)
      call mem_dealloc(LaplaceAmp)
   ENDIF
   call LSTIMER('DEC-RIMP2 ',TS,TE,DECinfo%output,ForcePrint)
#ifdef VAR_TIME
#ifdef VAR_MPI   
   call time_phases_get_diff(current_wt=phase_cntrs)
   time_w = phase_cntrs( PHASE_WORK_IDX )
   time_c = phase_cntrs( PHASE_COMM_IDX )
   time_i = phase_cntrs( PHASE_IDLE_IDX )  
   write(*,'(A,g10.3,A)')"DECRIMP2 time WORK",time_w," seconds"
   write(*,'(A,g10.3,A)')"DECRIMP2 time COMM",time_c," seconds"
   write(*,'(A,g10.3,A)')"DECRIMP2 time IDLE",time_i," seconds"
#endif
#endif
   IF(MyFragment%PairEsti)THEN
      DECinfo%IntegralThreshold = saveIntThresh
   ENDIF
end subroutine RIMP2_integrals_and_amplitudes

!> Purpose: build RIMP2 module DoPair logical array
!> Author:  Thomas Kjaergaard
!> Date:    Marts 2016
subroutine buildRIMP2DoPair(Fragment1, Fragment2,PairFragment)
implicit none
type(decfrag), intent(in) :: Fragment1, Fragment2,PairFragment
integer :: noccEOS,a,ax,i
call mem_alloc(RIMP2eosP,PairFragment%noccEOS,'RIMP2:eosPocc')
call BuildEosArrayOcc(Fragment1, PairFragment,RIMP2eosP,PairFragment%noccEOS)
call mem_alloc(RIMP2eosVirtP,PairFragment%nvirtEOS,'RIMP2:eosPvirt')
call BuildEosArrayVirt(Fragment1, PairFragment,RIMP2eosVirtP,PairFragment%nvirtEOS)

end subroutine BuildRIMP2DoPair

subroutine BuildEosArrayOcc(Fragment1, PairFragment,RIMP2eosArray,noccEOS)
  implicit none
  type(decfrag), intent(in) :: Fragment1, PairFragment
  integer,intent(in) :: noccEOS
  logical :: RIMP2eosArray(noccEOS)
  integer :: a,ax,i
  
  do i=1,noccEOS                
     RIMP2eosArray(i) = .FALSE.
  enddo
  PLOOP: do a=1,fragment1%noccEOS   ! Occupied EOS for fragment 1
     ax=fragment1%occEOSidx(a)  ! index in full list orbitals
     ! Index for fragment 1 in pair fragment list
     PQLOOP: do i=1,PairFragment%noccEOS                
        ! "ax" index in PairFragment%occEOSidx list
        if(PairFragment%occEOSidx(i) == ax)then
           RIMP2eosArray(i) = .TRUE.
           exit PQLOOP
        endif
     end do PQLOOP
  end do PLOOP
  IF(COUNT(RIMP2eosArray).NE.fragment1%noccEOS)THEN
     CALL LSQUIT('Dim mismatch in buildRIMP2DoPair 1',1)
  ENDIF
end subroutine BuildEosArrayOcc

subroutine BuildEosArrayVirt(Fragment1, PairFragment,RIMP2eosArray,nvirtEOS)
  implicit none
  type(decfrag), intent(in) :: Fragment1, PairFragment
  integer,intent(in) :: nvirtEOS
  logical :: RIMP2eosArray(nvirtEOS)
  integer :: a,ax,i
  
  do i=1,nvirtEOS                
     RIMP2eosArray(i) = .FALSE.
  enddo
  PLOOP: do a=1,fragment1%nvirtEOS   ! Virtual EOS for fragment 1
     ax=fragment1%virtEOSidx(a)  ! index in full list orbitals
     ! Index for fragment 1 in pair fragment list
     PQLOOP: do i=1,PairFragment%nvirtEOS                
        ! "ax" index in PairFragment%virtEOSidx list
        if(PairFragment%virtEOSidx(i) == ax)then
           RIMP2eosArray(i) = .TRUE.
           exit PQLOOP
        endif
     end do PQLOOP
  end do PLOOP
  IF(COUNT(RIMP2eosArray).NE.fragment1%nvirtEOS)THEN
     CALL LSQUIT('Dim mismatch in buildRIMP2DoPair 1',1)
  ENDIF
end subroutine BuildEosArrayVirt

!WARNING DEC-SOS-RIMP2 cannot be used as fragment reduction model if Energylist is used. 
!> \brief Calculate SOS-RIMP2 energy for fragment
!> both for occupied and virtual partitioning schemes.
!> \author Thomas Kjaergaard
!> \date Marts 2016
subroutine SOSRIMP2_energy(MyFragment)
   implicit none
   !> Atomic fragment (or pair fragment)
   type(decfrag), intent(inout) :: MyFragment
   !local variables
   type(mp2_batch_construction) :: bat
   type(array2) :: CDIAGocc, CDIAGvirt, Uocc, Uvirt
   type(array2) :: LoccEOS,LvirtEOS, tmparray2, LoccTALL,CDIAGoccTALL,UoccALL
   real(realk), pointer :: EVocc(:), EVvirt(:)
   integer :: nbasis,nocc,nvirt, noccEOS, nvirtEOS,nocctot,ncore,nCoccTmp
   integer :: alpha,gamma,beta,delta,info,mynum,numnodes,nb
   integer :: IDIAG,JDIAG,ADIAG,BDIAG,ALPHAAUX,myload,nb2,natomsAux
   integer :: ILOC,JLOC,ALOC,BLOC,M,N,K,nAtoms,nbasis2,nbasisAux
   logical :: ForcePrint,master,wakeslave
   logical :: CollaborateWithSlaves,VirtTrans
   real(realk),pointer :: Calpha(:),Calpha2(:),Calpha3(:)
   real(realk),pointer :: UoccEOS(:,:),UvirtEOS(:,:),Ctmp(:),Ctmp2(:)
   real(realk),pointer :: UoccEOST(:,:),UvirtT(:,:)
   real(realk),pointer :: UoccT(:,:),UvirtEOST(:,:)
   real(realk),pointer :: CoccEOS(:,:),UoccallT(:,:)
   real(realk) :: flops,tmpidiff,EnergyMPI(2)
   real(realk) :: tcpu, twall,tcpu1,twall1,tcpu2,twall2,tcmpi1,tcmpi2,twmpi1
   real(realk) :: dummy(2),MemInGBCollected,gpuflops
   real(realk) :: maxsize
   Integer :: iAtomA,nBastLocA,startRegA,endRegA,nAuxA,startAuxA,endAuxA,lupri
   integer :: MynAtomsMPI,startA2,StartA,B,I,startB2,iAtomB,StartB,node,myOriginalRank
   Integer :: OriginalRanknbasisAuxMPI,NBA,dimocc(4),dimvirt(4),dimVOOV(4),dimVVOO(4)
   integer :: offsetO3,offsetO4
   real(realk) :: time_i,time_c,time_w,MemoryEstimateGB
   real(realk),pointer :: occ_tmp(:),virt_tmp(:),ABdecomp(:,:),CDIAGoccALL(:,:)
   real(realk),pointer :: CvirtAOS(:,:),CvirtEOS(:,:),CoccTmp(:,:),CDIAGoccALLcf(:,:)
   real(realk),pointer :: TauOcc(:,:),TauVirt(:,:)
   real(realk),pointer :: toccAI(:),toccAiloc(:),toccAlocilocJ(:),toccBdiag(:),toccBloc(:)
   real(realk),pointer :: tvirtAB(:),tvirtAbloc(:),Walphabeta(:),Ealpha(:)
   real(realk),pointer :: WalphabetaP(:),WalphabetaQ(:)
   logical :: ABdecompCreate,useGPU
   integer,pointer :: IPVT(:)
   integer,pointer :: nbasisAuxMPI(:),startAuxMPI(:,:),AtomsMPI(:,:),nAtomsMPI(:),nAuxMPI(:,:)
   TYPE(MOLECULARORBITALINFO) :: orbitalInfo
   real(realk), pointer   :: work1(:),Etmp2222(:)
   real(realk)            :: RCOND,Emin,Emax,saveIntThresh
   integer(kind=ls_mpik)  :: COUNT,TAG,IERR,request,Receiver,sender,J,COUNT2
   real(realk) :: TS,TE,TS2,TE2,TS3,TE3,CPUTIME,WALLTIMESTART,WALLTIMEEND,WTIME
   real(realk) :: tcpu_start,twall_start, tcpu_end,twall_end,MemEstimate,twmpi2
   real(realk) :: MemStep1,MemStep2,MemStep3,TS4,TE4,MaxMemoryUsageGB,MemGPUreq
   integer ::CurrentWait(2),nAwaitDealloc,iAwaitDealloc,oldAORegular,oldAOdfAux
   integer :: MaxVirtSize,nTiles,offsetV,offset,MinAuxBatch,BJ1,BJ2,IJ1,IJ2,l,PairW
   integer(kind=long) :: incremChaIn,incremLogIn,incremDPIn,incremIntegerIn
   integer :: noccOut,nvirtOut,MaxOccSize,offsetO,offsetV2,offsetO2
   logical :: useAlphaCD5,useAlphaCD6,ChangedDefault
   logical :: use_bg_buf,first_order,TENSORTILING3C,PerformVirtualPartitioningEnergy,NOMOTRANSVIRT
   integer(kind=ls_mpik)  :: request5,request6
   real(realk) :: phase_cntrs(nphases),bytes_to_alloc,MinMem,EnergySOS
   integer(kind=long) :: nSize,nsize1,nsize2,nsize3,nsize4,nbasisAux8
   integer(kind=long) :: nocc8,nvirt8,noccEOS8,nbasis8,nvirtEOS8,nocctot8
   integer(kind=long) :: SaveMaxMemoryUsage,noccOut8
   character :: intspec(5)
   TYPE(MoleculeInfo),pointer :: molecule1,molecule2,molecule3,molecule4
   !Laplace values
   real(realk),pointer :: epsLaplace(:)
   integer :: nepsLaplace
   integer :: nLaplace,LaplaceOpt
   real(realk),pointer :: LaplaceAmp(:)   
   real(realk),pointer :: LaplaceW(:)  
   ! cublas stuff
   type(c_ptr), target :: handle_cptr
   type(c_ptr) :: cublas_handle
   integer*4 :: stat
   !> async handle
#ifdef VAR_OPENACC
   integer(kind=acc_handle_kind) :: async_id
   real(realk) :: nDataTransfer,nGpuFLOPS,DataRatio
#ifdef VAR_PGI
   type(c_ptr), external         :: acc_get_cuda_stream
#endif
#ifdef VAR_PGF90
   integer*4, external :: acc_set_cuda_stream
#endif
   integer(c_size_t) :: total_gpu,free_gpu ! total and free gpu mem in bytes
#else
   !NOT VAR_OPENACC
   integer :: async_id
#endif
#ifdef VAR_MPI
   INTEGER(kind=ls_mpik) :: HSTATUS
   CHARACTER*(MPI_MAX_PROCESSOR_NAME) ::  HNAME
   TAG = 1319
#endif  
   NOMOTRANSVIRT = .FALSE.
   TENSORTILING3C=.FALSE.
#ifdef VAR_TIME
   ForcePrint = .TRUE.
#else
   IF(LSTIME_PRINT)THEN
      ForcePrint = .TRUE.
   ELSE
      ForcePrint = .FALSE.
   ENDIF
#endif

   call LSTIMER('START ',TS,TE,DECinfo%output,ForcePrint)

   PerformVirtualPartitioningEnergy = .TRUE.
   IF(MyFragment%PairEsti)THEN
      !Do not calculate Virtual energy
      PerformVirtualPartitioningEnergy = .FALSE.
      saveIntThresh = DECinfo%IntegralThreshold
      DECinfo%IntegralThreshold = 1.0E-6_realk
   ELSEIF(DECinfo%OnlyOccPart)THEN
      PerformVirtualPartitioningEnergy = .FALSE.
   ENDIF

#ifdef VAR_OPENACC
   async_id = acc_async_sync
   useGPU=.TRUE.
#else
   async_id = 0
   useGPU=.FALSE.
#endif

#ifdef VAR_CUBLAS
   ! initialize the CUBLAS context
   stat = cublasCreate_v2(cublas_handle)
   handle_cptr = acc_get_cuda_stream(acc_async_sync)
   stat = cublasSetStream_v2 ( cublas_handle, handle_cptr )
#endif

   !determin memory on GPU device in bytes
#ifdef VAR_OPENACC
   call get_device_mem(total_gpu,free_gpu)
#endif

   !==================================================================
   ! Background memory buffering 
   !==================================================================
   use_bg_buf = .FALSE.
#ifdef VAR_MPI
   IF(DECinfo%use_bg_buffer) use_bg_buf = mem_is_background_buf_init()
#endif


   first_order = .false.
   !Perform Virtual pseudo-canonical to Local transformation
   !if first order integrals are needed or if virtual partitioning is needed
   !or if Atomic fragment - affect atomic fragment optimization
   !otherwise skip the Virtual pseudo-canonical to Local transformation
   VirtTrans = .FALSE.
   IF(first_order)VirtTrans = .TRUE.
   IF(.NOT.DECinfo%OnlyOccPart)VirtTrans = .TRUE.
   IF(.NOT.MyFragment%PairFrag)VirtTrans = .TRUE.
   IF(DECinfo%PL.GT.2)THEN
      IF(.NOT.VirtTrans)WRITE(DECinfo%output,*)'SOSRIMP2: Virtual pseudo-canonical to Local transformation deactivated'
   ENDIF
   LUPRI = DECinfo%output
   CALL LSTIMER('START ',TS2,TE2,LUPRI)
   ChangedDefault = .FALSE.
   !The 3 Options 
   !  call time_start_phase(PHASE_WORK)   
   !  call time_start_phase( PHASE_COMM )
   !  call time_start_phase( PHASE_IDLE )
   call time_start_phase(PHASE_WORK)   
#ifdef VAR_TIME
   call time_phases_get_current(current_wt=phase_cntrs)
#endif

   myload = 0
   ! If MPI is not used, consider the single node to be "master"
   master=.true.
#ifdef VAR_MPI
   master= (infpar%lg_mynum == infpar%master)
   IF(.NOT.master) LUPRI = 6 !standard Output
   numnodes = infpar%lg_nodtot
#else
   numnodes = 1
#endif

   call LSTIMER('START',tcmpi1,twmpi1,DECinfo%output)
   if(.not. master) then  ! flop counting for slaves
      call start_flop_counter()
   end if
   ! Initialize stuff

   natoms = MyFragment%natoms
   nbasis = MyFragment%nbasis
   nocc = MyFragment%noccAOS        ! occupied AOS (only valence for frozen core)
   nvirt = MyFragment%nvirtAOS     ! virtual AOS
   noccEOS = MyFragment%noccEOS     ! occupied EOS
   nvirtEOS = MyFragment%nvirtEOS  ! virtual EOS
   nocctot = MyFragment%nocctot     ! total occ: core+valence (identical to nocc without frozen core)
   ncore = MyFragment%ncore         ! number of core orbitals
   call determine_maxBatchOrbitalsize(DECinfo%output,MyFragment%mylsitem%SETTING,MinAuxBatch,'D')
   offset = 0 
   nocc8 = nocc
   nvirt8 = nvirt
   noccEOS8 = noccEOS
   nbasis8 = nbasis
   nvirtEOS8 = nvirtEOS

   IF(MyFragment%PairEsti)THEN
      !Use fewer laplace points for Pair Estimates 
      nLaplace = MIN(4,DECinfo%RIMP2_nLaplace-1) !default = 4 (FOT=4) 
   ELSE
      nLaplace = DECinfo%RIMP2_nLaplace     !default = 5 (FOT=4) 
   ENDIF
   IF(nLaplace.EQ.0)call lsquit('Error please activate the use of Laplace Transformation',-1)
   ! For frozen core energy calculation, we never need core orbitals
   if(DECinfo%frozencore) nocctot = nocc
   nocctot8 = nocctot

   ! In general, for frozen core AND first order integrals, special care must be taken
   ! No frozen core OR frozen core calculation for just energy uses the same
   ! code from now on because the frozen core approximation is "built into" the fragment,
   if(DECinfo%PL>0) write(DECinfo%output,*) 'Calculating DEC-SOS-LT-RIMP2 energy'

   nBasisaux = 0
   natomsaux = 0
   nbasis2 = 0

   IF(DECinfo%FullAuxAtomicExtent)THEN
      call getMolecularDimensions(MyFragment%mylsitem%INPUT%AUXMOLECULE,nAtomsAux,nBasis2,nBasisAux)
   ELSE
      call getMolecularDimensions(MyFragment%mylsitem%SETTING%MOLECULE(1)%p,nAtomsAux,nBasis2,nBasisAux)
      if(natoms.NE.natomsAux)call lsquit('Error in SOSRIMP2 natoms dim mismatch',-1)
   ENDIF

   nbasisAux8 = nbasisAux

#ifdef VAR_OPENACC
   IF(DECinfo%RIMP2_DoNotUseGPU) UseGPU = .FALSE.
   !Memory Requirements in bytes 
   IF(DECinfo%PL>1)THEN
      WRITE(DECinfo%output,'(4X,A,L1)')'GPU code activated     : ',UseGPU
   ENDIF
#endif

   IF(nBasisAux.EQ.0)THEN
      WRITE(DECinfo%output,'(4X,A)')'SOSRIMP2MEM: Warning no Aux basis have been chosen for SOSRIMP2, Using Regular'
      ChangedDefault = .TRUE.
      call get_default_AOs(oldAORegular,oldAOdfAux) !the current values for Regular and Aux Basis 
      call set_default_AOs(oldAORegular,oldAORegular) !change to use Regular for Aux 
      call getMolecularDimensions(MyFragment%mylsitem%SETTING%MOLECULE(1)%p,nAtoms,nBasis2,nBasisAux)
   ENDIF
   if(DECinfo%PL>0)THEN
      if(master) then
         WRITE(*,'(A,2I3,4I6,1I5)')'SOSRIMP2: DIM(nocc,noccEOS,nvirt,nvirtEOS,nbasis,nBasisAux,natoms)=',&
            & nocc,noccEOS,nvirt,nvirtEOS,nbasis,nBasisAux,natoms
      endif
   endif
   noccOut = noccEOS
   noccOut8 = noccOut
   dimocc = [nvirt,noccOut,nvirt,noccOut]   ! Output order
   nvirtOut = nvirtEOS

   IF(use_bg_buf)THEN
      call mem_pseudo_alloc(TauVirt,nvirt8,nLaplace*i8)
      call mem_pseudo_alloc(TauOcc,nocc8,nLaplace*i8)
      call mem_pseudo_alloc(EVocc,nocc8)
      call mem_pseudo_alloc(EVvirt,nvirt8)
      call mem_pseudo_alloc(UoccEOST,nocc8,noccEOS8) 
      call mem_pseudo_alloc(UvirtT,nvirt8,nvirt8) 
      call mem_pseudo_alloc(UvirtEOST,nvirt8,nvirtEOS8)
      call mem_pseudo_alloc(UoccT,nocc8,nocc8) 
      call mem_pseudo_alloc(ABdecomp,nbasisAux8,nbasisAux8)
   ELSE     
      call mem_alloc(TauVirt,nvirt,nLaplace,'SOSRIMP2:TauVirt')
      call mem_alloc(TauOcc,nocc,nLaplace,'SOSRIMP2:TauOcc')
      call mem_alloc(EVocc,nocc,'SOSRIMP2:EVocc')
      call mem_alloc(EVvirt,nvirt,'SOSRIMP2:EVvirt')
      call mem_alloc(UoccEOST,nocc,noccEOS,'SOSRIMP2:UoccEOST') 
      call mem_alloc(UvirtT,nvirt,nvirt,'SOSRIMP2:UvirtT') 
      call mem_alloc(UvirtEOST,nvirt,nvirtEOS,'SOSRIMP2:UvirtEOST') 
      call mem_alloc(UoccT,nocc,nocc,'SOSRIMP2:UoccT') 
      call mem_alloc(ABdecomp,nbasisAux,nbasisAux,'SOSRIMP2:ABdecomp')
   ENDIF

!   CALL LSTIMER('DECSOSRIMP2: INIT ',TS2,TE2,LUPRI,FORCEPRINT)

   if(master) then
      ! *************************************
      ! Get arrays for transforming integrals: Cocc,Cvirt,UoccEOST,UvirtT,UvirtEOST,UoccT
      ! *************************************
      ! CDIAGocc, CDIAGvirt:  MO coefficients for basis where Fock matrix is diagonal
      ! Uocc, Uvirt: Transform from diagonal basis to local basis (and vice versa)
      ! Note: Uocc and Uvirt have indices (local,diagonal)
      call get_MP2_integral_transformation_matrices(MyFragment,CDIAGocc, CDIAGvirt, Uocc, Uvirt, &
           & EVocc, EVvirt)

      call mem_alloc(LaplaceW,nLaplace,'SOSRIMP2:LaplaceW')
      call mem_alloc(LaplaceAmp,nLaplace,'SOSRIMP2:LaplaceAmp')
      IF(.NOT.DECinfo%minimaxLaplace)THEN
         nepsLaplace = nocc+nvirt
         call mem_alloc(epsLaplace,nepsLaplace)
         DO I=1,nocc
            epsLaplace(I)=EVocc(I)
         ENDDO
         DO I=1,nvirt
            epsLaplace(nocc+I)=EVvirt(I)
         ENDDO
         LaplaceOpt = 2
         call get_laplace_quadrature_points(nepsLaplace,epsLaplace,&
              & nLaplace,nocc,nvirt,LaplaceW,LaplaceAmp,LaplaceOpt)
         call mem_dealloc(epsLaplace)
      ELSE
         Emin = 2.0E0_realk*(EVvirt(1) - EVocc(nocc))
         Emax = 2.0E0_realk*(MAXVAL(EVvirt) - MINVAL(EVocc))
         call get_minimax_fixed_laplace_quadrature_points(Emin,Emax,&
              & nLaplace,LaplaceW,LaplaceAmp)
      ENDIF
   else
      !allocate space
      CDIAGocc = array2_init([nbasis,nocc])
      CDIAGvirt = array2_init([nbasis,nvirt])
      Uocc = array2_init([nocc,nocc])
      Uvirt = array2_init([nvirt,nvirt])
      call mem_alloc(LaplaceW,nLaplace,'SOSRIMP2:LaplaceW')
      call mem_alloc(LaplaceAmp,nLaplace,'SOSRIMP2:LaplaceAmp')
   endif
   ! *************************************************************
   ! *                    Start up MPI slaves                    *
   ! *************************************************************

#ifdef VAR_MPI

   ! Only use slave helper if there is at least one local slave available.
   if(infpar%lg_nodtot.GT.1) then
      wakeslave=.true.
      CollaborateWithSlaves=.true.
   else
      wakeslave=.false.
      CollaborateWithSlaves=.false.
   end if

   ! Master starts up slave
   StartUpSlaves: if(wakeslave .and. master) then

      bat%MaxAllowedDimAlpha = 0
      bat%MaxAllowedDimGamma = 0
      bat%virtbatch = 0
      bat%size1=0
      bat%size2=0
      bat%size3=0

      ! Sanity check
      if(.not. MyFragment%BasisInfoIsSet) then
         call lsquit('MP2_RI_EnergyContributions: &
            & Basis info for master is not set!',-1)
      end if

      call time_start_phase( PHASE_COMM )
      ! Wake up slaves to do the job: slaves awoken up with (RIMP2INAMP)
      ! and call MP2_RI_EnergyContribution_slave which calls
      ! mpi_communicate_mp2_int_and_amp and then MP2_RI_EnergyContribution.
      call ls_mpibcast(SOSRIMP2ENERGY,infpar%master,infpar%lg_comm)
      ! Communicate fragment information to slaves
      call mpi_communicate_mp2_int_and_amp(MyFragment,bat,first_order,.true.)

      nsize = nbasis8*(nocc8+nvirt8)+nocc8*nocc8+nvirt8*nvirt8+nocc8+nvirt8
      nsize = nsize + 2_long*nLaplace      
      call LSMPI_BUFFER_GET_INCREM(incremLogIn,incremDPIn,incremIntegerIn,incremChaIn)
      call LSMPI_BUFFER_SET_INCREM(10_long,nsize,10_long,10_long)

      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call ls_mpi_buffer(CDIAGocc%val,nbasis,nocc,infpar%master)  
      call ls_mpi_buffer(CDIAGvirt%val,nbasis,nvirt,infpar%master) 
      call ls_mpi_buffer(Uocc%val,nocc,nocc,infpar%master) 
      call ls_mpi_buffer(Uvirt%val,nvirt,nvirt,infpar%master) 
      call ls_mpi_buffer(EVocc,nocc,infpar%master) 
      call ls_mpi_buffer(EVvirt,nvirt,infpar%master) 
      call ls_mpi_buffer(LaplaceAmp,nLaplace,infpar%master) 
      call ls_mpi_buffer(LaplaceW,nLaplace,infpar%master) 
      IF(MyFragment%pairfrag)THEN
         call ls_mpi_buffer(RIMP2eosP,noccEOS,infpar%master)
         call ls_mpi_buffer(RIMP2eosVirtP,nvirtEOS,infpar%master)
      ENDIF
      call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call LSMPI_BUFFER_SET_INCREM(incremLogIn,incremDPIn,incremIntegerIn,incremChaIn)
      call time_start_phase( PHASE_WORK )
   elseif(wakeslave)then
      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call ls_mpi_buffer(CDIAGocc%val,nbasis,nocc,infpar%master)  
      call ls_mpi_buffer(CDIAGvirt%val,nbasis,nvirt,infpar%master) 
      call ls_mpi_buffer(Uocc%val,nocc,nocc,infpar%master) 
      call ls_mpi_buffer(Uvirt%val,nvirt,nvirt,infpar%master) 
      call ls_mpi_buffer(EVocc,nocc,infpar%master) 
      call ls_mpi_buffer(EVvirt,nvirt,infpar%master) 
      call ls_mpi_buffer(LaplaceAmp,nLaplace,infpar%master) 
      call ls_mpi_buffer(LaplaceW,nLaplace,infpar%master) 
      IF(MyFragment%pairfrag)THEN
         call mem_alloc(RIMP2eosP,noccEOS,'RIMP2:eosP_occS')
         call mem_alloc(RIMP2eosVirtP,nvirtEOS,'RIMP2:eosP_occS')
         call ls_mpi_buffer(RIMP2eosP,noccEOS,infpar%master)
         call ls_mpi_buffer(RIMP2eosVirtP,nvirtEOS,infpar%master)
      ENDIF
      call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
   endif StartUpSlaves
   CALL LSTIMER('DECSOSRIMP2: WakeSlaves ',TS2,TE2,LUPRI,FORCEPRINT)
   mynum = infpar%lg_mynum
   HSTATUS = 80
   CALL MPI_GET_PROCESSOR_NAME(HNAME,HSTATUS,IERR)
#else
   mynum = 0
   wakeslave = .false.
   CollaborateWithSlaves = .false.
#endif

   !  tau(a,l) = exp(epsilon_A*amp_l)   !l is the laplace points
   call BuildTauVirt(TauVirt,nvirt,nLaplace,EVvirt,LaplaceAmp)
   !  tau(i,l) = exp(-epsilon_I*amp_l)   !l is the laplace points
   call BuildTauOcc(TauOcc,nocc,nLaplace,EVOcc,LaplaceAmp)
!   CALL LSTIMER('DECSOSRIMP2: LaplaceQov',TS2,TE2,LUPRI,FORCEPRINT)

   ! Extract occupied EOS indices from rows of Uocc
   call array2_extract_EOS(Uocc,MyFragment,'O','R',tmparray2)
   !make UoccEOS(noccEOS,nocc)
   M = noccEOS   !row of Input Matrix
   N = nocc      !columns of Input Matrix
   call mat_transpose(M,N,1.0E0_realk,tmparray2%val,0.0E0_realk,UoccEOST)
   call array2_free(tmparray2)

   M = nvirt      !row of Input Matrix
   N = nvirt      !columns of Input Matrix
   call mat_transpose(M,N,1.0E0_realk,Uvirt%val,0.0E0_realk,UvirtT)

   ! Extract virtual EOS indices from rows of Uvirt
   call array2_extract_EOS(Uvirt,MyFragment,'V','R',tmparray2)
   call array2_free(Uvirt)
   M = nvirtEOS   !row of Input Matrix
   N = nvirt      !columns of Input Matrix
   call mat_transpose(M,N,1.0E0_realk,tmparray2%val,0.0E0_realk,UvirtEOST)
   call array2_free(tmparray2)

   M = nocc      !row of Input Matrix
   N = nocc      !columns of Input Matrix
   call mat_transpose(M,N,1.0E0_realk,Uocc%val,0.0E0_realk,UoccT)
   call array2_free(Uocc)
!   CALL LSTIMER('DECSOSRIMP2: TransMats ',TS2,TE2,LUPRI,FORCEPRINT)

   IF(UseGPU)THEN
      !$acc enter data copyin(EVocc,EVvirt,UoccEOST,UvirtEOST,UoccT,UvirtT,TauOcc,TauVirt,LaplaceW) 
   ENDIF

   !=====================================================================================
   !  Major Step 1: Fitting coefficients 
   !=====================================================================================

   ABdecompCreate = .TRUE.
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator     
   call Build_CalphaMO2(MyFragment%mylsitem,master,nbasis,nbasis,nbasisAux,LUPRI,&
        & FORCEPRINT,CollaborateWithSlaves,CDIAGvirt%val,nvirt,CDIAGocc%val,nocc,&
        & mynum,numnodes,Calpha,NBA,ABdecomp,ABdecompCreate,intspec,use_bg_buf,&
        & TENSORTILING3C,NOMOTRANSVIRT)
   call array2_free(CDIAGocc)
   call array2_free(CDIAGvirt)
   CALL LSTIMER('DECSOSRIMP2: CalphaMO',TS2,TE2,LUPRI,FORCEPRINT)
   !At this point we have the Calpha in the diagonal basis 

   !=====================================================================================
   !  Major Step 2: Occupied partitioning energy 
   !=====================================================================================
   nsize2 = noccOut*(nvirt*i8)*NBA*nLaplace
   IF(use_bg_buf)THEN
      call mem_pseudo_alloc(Ctmp2,nsize2)
   ELSE
      call mem_alloc(Ctmp2,nsize2,'SOSRIMP2:Ctmp')
   ENDIF
   ! Ctmp2(alpha,a,i,l) = TauVirt(A,l)*TauOcc(I,l)*C(alpha,A,I)*U(I,i)*U(A,a)
   call BuildLTRIMP2OccModifiedFitCoeff(NBA,noccOut,nvirt,nvirt8,nLaplace,Ctmp2,use_bg_buf,&
        & UseGPU,nocc,nocc8,Calpha,TauOcc,UoccT,UoccEOST,TauVirt,UvirtT,VirtTrans,async_id,&
        & cublas_handle)
   nsize = nba*nvirt*noccOut
   IF(use_bg_buf)THEN
      call mem_pseudo_alloc(Calpha3,nsize)
   ELSE
      call mem_alloc(Calpha3,nsize,'SOSRIMP2:Ctmp')
   ENDIF
   ! Calpha3(alpha,a,i) = C(alpha,A,I)*U(I,i)*U(A,a)
   call BuildRIMP2OccFitCoeff(NBA,noccOut,nvirt,Calpha3,use_bg_buf,&
        & UseGPU,nocc,Calpha,UoccEOST,UvirtT,VirtTrans,async_id,cublas_handle)
   
   PairW = 0 !correspond to atomic fragment
   IF(MyFragment%pairfrag)PairW = 1  !Occupied partitioning pair
   call CalcEnergyCos(nLaplace,nvirt,noccOut,Ctmp2,Calpha3,mynum,numnodes,&
        & CollaborateWithSlaves,NBA,use_bg_buf,UseGPU,async_id,cublas_handle,&
        & PairW,EnergySOS,nbasisAux,laplaceW)
   !$acc exit data delete(Calpha3,Ctmp2) if(UseGPU)
   IF(use_bg_buf)THEN
      call mem_pseudo_dealloc(Calpha3)
      call mem_pseudo_dealloc(Ctmp2)
   ELSE
      call mem_dealloc(Calpha3)
      call mem_dealloc(Ctmp2)
   ENDIF
      
   EnergySOS = -2.0E0_realk*EnergySOS
   if(DECinfo%PL>0) THEN
      write(decinfo%output,*)'Occ EnergySOS',EnergySOS
   endif
   !cos denotes the component of the opposite-spin energy contribution
   IF(DECinfo%ScaledOppositeSpin.OR.DECinfo%SpinComponentsScaled)THEN
      !This does not really make sense. 
      MyFragment%energies( FRAGMODEL_COS  ) = EnergySOS
   ENDIF
   MyFragment%energies( FRAGMODEL_OCCSOSRIMP2  ) = DECinfo%SOS_COS*EnergySOS
   CALL LSTIMER('DECSOSRIMP2: EnergyOcc',TS2,TE2,LUPRI,FORCEPRINT)

   !=====================================================================================
   !  Major Step 3: Virtual partitioning energy 
   !=====================================================================================
   IF(PerformVirtualPartitioningEnergy)THEN
      nsize2 = nvirtOut*(nocc*i8)*NBA*nLaplace
      IF(use_bg_buf)THEN
         call mem_pseudo_alloc(Ctmp2,nsize2)
      ELSE
         call mem_alloc(Ctmp2,nsize2,'SOSRIMP2:Ctmp')
      ENDIF
      !Ctmp2(alpha,a,i,l) = TauOcc(I,l)*TauVirt(A,l)*Calpha(alpha,A,I)*UvirtEOST(A,a)*U(I,i)
      call BuildLTRIMP2VirtModifiedFitCoeff(NBA,nocc,nvirtOut,nvirt8,nLaplace,Ctmp2,use_bg_buf,&
           & UseGPU,nvirt,nocc8,Calpha,TauOcc,UoccT,TauVirt,UvirtT,UvirtEOST,async_id,&
           & cublas_handle)
      
      nsize = nba*nvirtOut*nocc
      IF(use_bg_buf)THEN
         call mem_pseudo_alloc(Calpha3,nsize)
      ELSE
         call mem_alloc(Calpha3,nsize,'SOSRIMP2:Ctmp')
      ENDIF
      ! Calpha3(alpha,a,i) = C(alpha,A,I)*U(I,i)*U(A,a)
      call BuildRIMP2VirtFitCoeff(NBA,nvirt,nvirtOut,Calpha3,use_bg_buf,&
           & UseGPU,nocc,Calpha,UoccT,UvirtEOST,async_id,cublas_handle)
      
      PairW = 0 !correspond to atomic fragment
      IF(MyFragment%pairfrag)PairW = 2 !Virtual pair
      call ReorderCalphaVirtEnergyOS(Calpha3,Ctmp2,NBA,nvirtOut,nocc,&
           & nLaplace,use_bg_buf,UseGPU,async_id,cublas_handle)
      
      call CalcEnergyCos(nLaplace,nvirtOut,nocc,Ctmp2,Calpha3,mynum,numnodes,&
           & CollaborateWithSlaves,NBA,use_bg_buf,UseGPU,async_id,cublas_handle,&
           & PairW,EnergySOS,nbasisAux,laplaceW)
      
      !$acc exit data delete(Calpha3,Ctmp2) if(UseGPU)
      IF(use_bg_buf)THEN
         call mem_pseudo_dealloc(Calpha3)
         call mem_pseudo_dealloc(Ctmp2)
      ELSE
         call mem_dealloc(Calpha3)
         call mem_dealloc(Ctmp2)
      ENDIF

      EnergySOS = -2.0E0_realk*EnergySOS

      MyFragment%energies( FRAGMODEL_VIRTSOSRIMP2  ) = DECinfo%SOS_COS*EnergySOS
   ELSE
      !Calpha normally "acc deleted" in BuildRIMP2VirtFitCoeff
      !$acc exit data delete(Calpha) if(UseGPU)
   ENDIF
   CALL LSTIMER('DECSOSRIMP2: EnergyVirt',TS2,TE2,LUPRI,FORCEPRINT)

   IF(use_bg_buf)THEN
      call mem_pseudo_dealloc(Calpha)
   ELSE
      call mem_dealloc(Calpha)
   ENDIF
   
   IF(UseGPU)THEN
      !$acc exit data delete(EVocc,EVvirt,UoccEOST,UvirtEOST,UoccT,UvirtT,TauOcc,TauVirt,LaplaceW)
   ENDIF

   IF(use_bg_buf)THEN
      call mem_pseudo_dealloc(ABdecomp) 
      call mem_pseudo_dealloc(UoccT) 
      call mem_pseudo_dealloc(UvirtEOST)
      call mem_pseudo_dealloc(UvirtT) 
      call mem_pseudo_dealloc(UoccEOST) 
      call mem_pseudo_dealloc(EVvirt)
      call mem_pseudo_dealloc(EVocc)
      call mem_pseudo_dealloc(TauOcc)
      call mem_pseudo_dealloc(TauVirt)
   ELSE
      call mem_dealloc(ABdecomp) 
      call mem_dealloc(UoccT) 
      call mem_dealloc(UvirtEOST)
      call mem_dealloc(UvirtT) 
      call mem_dealloc(UoccEOST) 
      call mem_dealloc(EVvirt)
      call mem_dealloc(EVocc)
      call mem_dealloc(TauOcc)
      call mem_dealloc(TauVirt)
   ENDIF

#ifdef VAR_CUBLAS

   ! Destroy the CUBLAS context
   stat = cublasDestroy_v2(cublas_handle)

#endif

   call LSTIMER('START',tcmpi2,twmpi2,DECinfo%output)
   tmpidiff = twmpi2-twmpi1
#ifdef VAR_MPI
   if(DECinfo%PL>0) write(DECinfo%output,'(a,i12,g18.8)') 'RANK, TIME(s) ',infpar%mynum,tmpidiff
   if(master) write(DECinfo%output,'(1X,a,g18.8)') 'TIME INTEGRALLOOP(s) = ', tmpidiff
#endif
   if(.not. master) then
      ! effective time for slaves
      MyFragment%slavetime_work(MODEL_SOSRIMP2) = tmpidiff
      call end_flop_counter(flops,gpuflops)
   end if

#ifdef VAR_MPI
   ! If slaves were not invoked
   ! then we of course skip the reduction.
   MPIcollect: if(wakeslave) then

      call time_start_phase( PHASE_IDLE )
      call lsmpi_barrier(infpar%lg_comm)
      call time_start_phase( PHASE_COMM )
      ! FLOP counting
      if(master) then
         flops=0.0E0_realk  ! we want to count only flops from slaves (these were set above)
         gpuflops = 0.0E0_realk ! we want to count only gpu flops from slaves (these were set above)
         ! Total time for all slaves (not local master itself)
         MyFragment%slavetime_work(MODEL_SOSRIMP2)=0.0E0_realk
      end if

      call lsmpi_reduction(flops,infpar%master,infpar%lg_comm)
      call lsmpi_reduction(gpuflops,infpar%master,infpar%lg_comm)
      if(master)MyFragment%flops_slaves=flops !save flops for local slaves (not local master)
      if(master)MyFragment%gpu_flops_slaves=gpuflops !save flops for local slaves (not local master)

      ! Total time for all slaves (not local master itself)
      if(master) MyFragment%slavetime_work(MODEL_SOSRIMP2)=0.0E0_realk
      call lsmpi_reduction(MyFragment%slavetime_work(MODEL_SOSRIMP2),infpar%master,infpar%lg_comm)
      call time_start_phase( PHASE_WORK )
      if(.not. master) then ! SLAVE: Done with arrays and fragment
         call atomic_fragment_free(MyFragment)
      end if
   end if MPIcollect

   ! Number of MPI tasks (Could change to nAuxBasis)
   MyFragment%ntasks = nAtomsAux
#endif

   IF(ChangedDefault)THEN
      call set_default_AOs(oldAORegular,oldAOdfAux) !revert Changes
   ENDIF
   call mem_dealloc(LaplaceW)
   call mem_dealloc(LaplaceAmp)
   IF(MyFragment%pairfrag)THEN
      call freeRIMP2DoPair()
   ENDIF
   call LSTIMER('DEC-SOS-RIMP2 ',TS,TE,DECinfo%output,ForcePrint)
#ifdef VAR_TIME
   call time_phases_get_diff(current_wt=phase_cntrs)
   time_w = phase_cntrs( PHASE_WORK_IDX )
   time_c = phase_cntrs( PHASE_COMM_IDX )
   time_i = phase_cntrs( PHASE_IDLE_IDX )  
   write(*,'(A,g10.3,A)')"DECSOSRIMP2 time WORK",time_w," seconds"
   write(*,'(A,g10.3,A)')"DECSOSRIMP2 time COMM",time_c," seconds"
   write(*,'(A,g10.3,A)')"DECSOSRIMP2 time IDLE",time_i," seconds"
#endif
   IF(MyFragment%PairEsti)THEN
      DECinfo%IntegralThreshold = saveIntThresh
   ENDIF
 end subroutine SOSRIMP2_energy

!> Purpose: free RIMP2 module DoPair logical array
!> Author:  Thomas Kjaergaard
!> Date:    Marts 2016
subroutine freeRIMP2DoPair()
implicit none
call mem_dealloc(RIMP2eosP)
call mem_dealloc(RIMP2eosVirtP)
end subroutine FreeRIMP2DoPair

!> Purpose: Build the intermediate: exp( - epsiolon_A*t_laplace)
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine BuildTauVirt(Tvirt,nvirt,nLaplace,EpsVirt,LaplaceAmp)
   implicit none
   !> number of virtual orbitals
   integer,intent(in) :: nvirt
   !> number of laplace points
   integer,intent(in) :: nLaplace
   !> orbital energies 
   real(realk),intent(in) :: EpsVirt(nvirt)
   !> laplace amplitudes 
   real(realk),intent(in) :: LaplaceAmp(nLaplace)
   !> the intermediate
   real(realk),intent(inout) :: Tvirt(nvirt,nLaplace)
   !
   integer :: L,A
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(L,&
   !$OMP A) SHARED(nvirt,nLaplace,EpsVirt,LaplaceAmp,Tvirt)
   do L=1,nLaplace
      do A=1,nvirt
         Tvirt(A,L) = exp(-EpsVirt(A)*LaplaceAmp(L))
      enddo
   enddo
   !$OMP END PARALLEL DO
end subroutine BuildTauVirt

!> Purpose: Build the intermediate: exp( - epsiolon_I*t_laplace)
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine BuildTauOcc(Tocc,nocc,nLaplace,EpsOcc,LaplaceAmp)
   implicit none
   !> number of occupied orbitals
   integer,intent(in) :: nocc
   !> number of laplace points
   integer,intent(in) :: nLaplace
   !> number of occupied orbital energies 
   real(realk),intent(in) :: EpsOcc(nocc)
   !> laplace amplitudes 
   real(realk),intent(in) :: LaplaceAmp(nLaplace)
   !> the intermediate
   real(realk),intent(inout) :: Tocc(nocc,nLaplace)
   !
   integer :: L,I
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(L,&
   !$OMP I) SHARED(nocc,nLaplace,EpsOcc,LaplaceAmp,Tocc)
   do L=1,nLaplace
      do I=1,nocc
         Tocc(I,L) = exp(EpsOcc(I)*LaplaceAmp(L))
      enddo
   enddo
   !$OMP END PARALLEL DO
end subroutine BuildTauOcc

!> Purpose: Place Core orbitals first in fitting coeff. Wrapper
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine PlaceCoreOrbFirst(Calpha,NBA,nvirtEOS,nocctot,ncore,nocc,Calpha3,UseGPU)
   implicit none
   integer,intent(in) :: NBA,nvirtEOS,nocctot,ncore,nocc
   logical,intent(in) :: UseGPU
   real(realk),intent(in) :: Calpha(NBA,nvirtEOS,nocctot)
   real(realk),intent(inout) :: Calpha3(NBA,nvirtEOS,nocctot)
   IF(UseGPU)THEN
      call PlaceCoreOrbFirstGPU(Calpha,NBA,nvirtEOS,nocctot,ncore,nocc,Calpha3)
   ELSE
      call PlaceCoreOrbFirstCPU(Calpha,NBA,nvirtEOS,nocctot,ncore,nocc,Calpha3)
   ENDIF
end subroutine PlaceCoreOrbFirst

!> Purpose: Place Core orbitals first in fitting coeff. GPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine PlaceCoreOrbFirstGPU(Calpha,NBA,nvirtEOS,nocctot,ncore,nocc,Calpha3)
   implicit none
   integer,intent(in) :: NBA,nvirtEOS,nocctot,ncore,nocc
   real(realk),intent(in) :: Calpha(NBA,nvirtEOS,nocctot)
   real(realk),intent(inout) :: Calpha3(NBA,nvirtEOS,nocctot)
   integer :: I,J,K
#ifdef VAR_OPENACC
   !$ACC PARALLEL DEFAULT(none) PRIVATE(I,K,J) &
   !$ACC COPYIN(ncore,NBA,nocc,nocctot,nvirtEOS) present(Calpha,Calpha3)
   !$ACC LOOP COLLAPSE(3) 
#else
   !$OMP PARALLEL DEFAULT(none) PRIVATE(I,K,J) &
   !$OMP SHARED(ncore,NBA,nocc,nocctot,nvirtEOS,Calpha,Calpha3)
   !$OMP DO COLLAPSE(2) 
#endif
   DO K=1,ncore
      DO J=1,nvirtEOS
         DO I=1,NBA
            Calpha3(I,J,K) = Calpha(I,J,K+nocc)
         ENDDO
      ENDDO
   ENDDO
#ifdef VAR_OPENACC
   !$ACC LOOP COLLAPSE(3) 
#else
   !$OMP END DO NOWAIT
   !$OMP DO COLLAPSE(2)
#endif
   DO K=1,nocc
      DO J=1,nvirtEOS
         DO I=1,NBA
            Calpha3(I,J,K+ncore) = Calpha(I,J,K)
         ENDDO
      ENDDO
   ENDDO
#ifdef VAR_OPENACC
   !$ACC END PARALLEL
#else
   !$OMP END DO
   !$OMP END PARALLEL
#endif
end subroutine PlaceCoreOrbFirstGPU

!> Purpose: Place Core orbitals first in fitting coeff. CPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine PlaceCoreOrbFirstCPU(Calpha,NBA,nvirtEOS,nocctot,ncore,nocc,Calpha3)
   implicit none
   integer,intent(in) :: NBA,nvirtEOS,nocctot,ncore,nocc
   real(realk),intent(in) :: Calpha(NBA,nvirtEOS,nocctot)
   real(realk),intent(inout) :: Calpha3(NBA,nvirtEOS,nocctot)
   integer :: I,J,K
   !$OMP PARALLEL DEFAULT(none) PRIVATE(I,K,J) &
   !$OMP SHARED(ncore,NBA,nocc,nocctot,nvirtEOS,Calpha,Calpha3)
   !$OMP DO COLLAPSE(2) 
   DO K=1,ncore
      DO J=1,nvirtEOS
         DO I=1,NBA
            Calpha3(I,J,K) = Calpha(I,J,K+nocc)
         ENDDO
      ENDDO
   ENDDO
   !$OMP END DO NOWAIT
   !$OMP DO COLLAPSE(2)
   DO K=1,nocc
      DO J=1,nvirtEOS
         DO I=1,NBA
            Calpha3(I,J,K+ncore) = Calpha(I,J,K)
         ENDDO
      ENDDO
   ENDDO
   !$OMP END DO
   !$OMP END PARALLEL
end subroutine PlaceCoreOrbFirstCPU

!> Purpose: Place Core orbitals first in MO coeff Mat
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine PlaceCoreOrbFirst2(CC,nbasis,nocctot,ncore,nocc,CC3)
   implicit none
   integer,intent(in) :: nbasis,nocctot,ncore,nocc
   real(realk),intent(in) :: CC(nbasis,nocctot)
   real(realk),intent(inout) :: CC3(nbasis,nocctot)
   integer :: J,K
   !$OMP PARALLEL DEFAULT(none) PRIVATE(K,J) &
   !$OMP SHARED(ncore,nocc,nocctot,nbasis,CC,CC3)
   !$OMP DO COLLAPSE(2) 
   DO K=1,ncore
      DO J=1,nbasis
         CC3(J,K) = CC(J,K+nocc)
      ENDDO
   ENDDO
   !$OMP END DO NOWAIT
   !$OMP DO COLLAPSE(2)
   DO K=1,nocc
      DO J=1,nbasis
         CC3(J,K+ncore) = CC(J,K)
      ENDDO
   ENDDO
   !$OMP END DO
   !$OMP END PARALLEL
end subroutine PlaceCoreOrbFirst2

!> Purpose: Plug result into virtual intermediate. Wrapper
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine PlugInTotvirt2(tvirt2,nocc,nvirtOut,tvirt2TMP,MaxOccSize,offsetO,UseGPU)
   implicit none
   logical,intent(in) :: UseGPU
   integer,intent(in) :: nocc,nvirtOut,MaxOccSize,offsetO
   real(realk),intent(inout) :: tvirt2(nocc,nocc,nvirtOut*nvirtOut)
   real(realk),intent(in) :: tvirt2TMP(nocc,MaxOccSize,nvirtOut*nvirtOut)
   IF(UseGPU)THEN
      call PlugInTotvirt2GPU(tvirt2,nocc,nvirtOut,tvirt2TMP,MaxOccSize,offsetO)
   ELSE
      call PlugInTotvirt2CPU(tvirt2,nocc,nvirtOut,tvirt2TMP,MaxOccSize,offsetO)
   ENDIF
end subroutine PlugInTotvirt2

!> Purpose: Plug result into virtual intermediate. GPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine PlugInTotvirt2GPU(tvirt2,nocc,nvirtOut,tvirt2TMP,MaxOccSize,offsetO)
   implicit none
   integer,intent(in) :: nocc,nvirtOut,MaxOccSize,offsetO
   real(realk),intent(inout) :: tvirt2(nocc,nocc,nvirtOut*nvirtOut)
   real(realk),intent(in) :: tvirt2TMP(nocc,MaxOccSize,nvirtOut*nvirtOut)
   !local variables
   integer :: I,J,B
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(2) &
   !$ACC PRIVATE(I,J,B) &
   !$acc firstprivate(nvirtOut,nocc,MaxOccSize,offsetO) &
   !$ACC present(tvirt2,tvirt2TMP)
#else
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) &
   !$OMP PRIVATE(I,J,B) &
   !$OMP SHARED(nvirtOut,nocc,MaxOccSize,offsetO,tvirt2,tvirt2TMP)
#endif
   DO B=1,nvirtOut*nvirtOut
      DO J=1,MaxOccSize
         DO I=1,nocc
            tvirt2(I,J+offsetO,B) = tvirt2TMP(I,J,B)
         ENDDO
      ENDDO
   ENDDO
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
#else
   !$OMP END PARALLEL DO
#endif
end subroutine PlugInTotvirt2GPU

!> Purpose: Plug result into virtual intermediate. CPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine PlugInTotvirt2CPU(tvirt2,nocc,nvirtOut,tvirt2TMP,MaxOccSize,offsetO)
   implicit none
   integer,intent(in) :: nocc,nvirtOut,MaxOccSize,offsetO
   real(realk),intent(inout) :: tvirt2(nocc,nocc,nvirtOut*nvirtOut)
   real(realk),intent(in) :: tvirt2TMP(nocc,MaxOccSize,nvirtOut*nvirtOut)
   !local variables
   integer :: I,J,B
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) &
   !$OMP PRIVATE(I,J,B) &
   !$OMP SHARED(nvirtOut,nocc,MaxOccSize,offsetO,tvirt2,tvirt2TMP)
   DO B=1,nvirtOut*nvirtOut
      DO J=1,MaxOccSize
         DO I=1,nocc
            tvirt2(I,J+offsetO,B) = tvirt2TMP(I,J,B)
         ENDDO
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
end subroutine PlugInTotvirt2CPU

!> Purpose: Plug result into occupied intermediate. wrapper
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine PlugInTotocc2(tocc2,noccEOS,nvirt,tocc2TMP,MaxVirtSize,offsetV,UseGPU)
   implicit none
   integer,intent(in) :: noccEOS,nvirt,MaxVirtSize,offsetV
   logical,intent(in) :: UseGPU
   real(realk),intent(inout) :: tocc2(noccEOS*noccEOS*nvirt,nvirt)
   real(realk),intent(in) :: tocc2TMP(noccEOS*noccEOS*nvirt,MaxVirtSize)
   IF(useGPU)THEN
      call PlugInTotocc2GPU(tocc2,noccEOS,nvirt,tocc2TMP,MaxVirtSize,offsetV)
   ELSE
      call PlugInTotocc2CPU(tocc2,noccEOS,nvirt,tocc2TMP,MaxVirtSize,offsetV)
   ENDIF
end subroutine PlugInTotocc2

!> Purpose: Plug result into occupied intermediate. GPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine PlugInTotocc2GPU(tocc2,noccEOS,nvirt,tocc2TMP,MaxVirtSize,offsetV)
   implicit none
   integer,intent(in) :: noccEOS,nvirt,MaxVirtSize,offsetV
   real(realk),intent(inout) :: tocc2(noccEOS*noccEOS*nvirt,nvirt)
   real(realk),intent(in) :: tocc2TMP(noccEOS*noccEOS*nvirt,MaxVirtSize)
   !local variables
   integer :: I,B
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(2) &
   !$ACC PRIVATE(I,B) &
   !$acc firstprivate(nvirt,noccEOS,MaxVirtSize,offsetV) &
   !$ACC present(tocc2,tocc2TMP)
#else
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) &
   !$OMP PRIVATE(I,B) &
   !$OMP SHARED(nvirt,noccEOS,MaxVirtSize,offsetV,tocc2,tocc2TMP)
#endif
   DO B=1,MaxVirtSize
      DO I=1,noccEOS*noccEOS*nvirt
         tocc2(I,B+offsetV) = tocc2TMP(I,B)
      ENDDO
   ENDDO
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
#else
   !$OMP END PARALLEL DO
#endif
end subroutine PlugInTotocc2GPU

!> Purpose: Plug result into occupied intermediate. CPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine PlugInTotocc2CPU(tocc2,noccEOS,nvirt,tocc2TMP,MaxVirtSize,offsetV)
   implicit none
   integer,intent(in) :: noccEOS,nvirt,MaxVirtSize,offsetV
   real(realk),intent(inout) :: tocc2(noccEOS*noccEOS*nvirt,nvirt)
   real(realk),intent(in) :: tocc2TMP(noccEOS*noccEOS*nvirt,MaxVirtSize)
   !local variables
   integer :: I,B
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) &
   !$OMP PRIVATE(I,B) &
   !$OMP SHARED(nvirt,noccEOS,MaxVirtSize,offsetV,tocc2,tocc2TMP)
   DO B=1,MaxVirtSize
      DO I=1,noccEOS*noccEOS*nvirt
         tocc2(I,B+offsetV) = tocc2TMP(I,B)
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
end subroutine PlugInTotocc2CPU

!> Purpose: Construct the virtual doubles amplitudes g(A,B) for given I,J. wrapper
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_tvirtAB(nvirt,nocc,EVocc,EVvirt,tvirtAB,UseGPU,IDIAG,JDIAG)
   implicit none
   integer,intent(in) :: nvirt,nocc,IDIAG,JDIAG
   logical,intent(in) :: UseGPU
   !alphaCD(NBA,nvirt,nocc) is in the diagonal basis
   real(realk),intent(in) :: EVocc(nocc),EVvirt(nvirt)
   real(realk),intent(inout) :: tvirtAB(nvirt,nvirt)
   IF(UseGPU)THEN
      call RIMP2_calc_tvirtABGPU(nvirt,nocc,EVocc,EVvirt,tvirtAB,IDIAG,JDIAG)
   ELSE
      call RIMP2_calc_tvirtABCPU(nvirt,nocc,EVocc,EVvirt,tvirtAB,IDIAG,JDIAG)
   ENDIF
END subroutine RIMP2_calc_tvirtAB

!> Purpose: Construct the virtual doubles amplitudes t(A,B) for given I,J. GPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_tvirtABGPU(nvirt,nocc,EVocc,EVvirt,tvirtAB,IDIAG,JDIAG)
   implicit none
   integer,intent(in) :: nvirt,nocc,IDIAG,JDIAG
   real(realk),intent(in) :: EVocc(nocc),EVvirt(nvirt)
   real(realk),intent(inout) :: tvirtAB(nvirt,nvirt)
   !
   integer :: ADIAG,BDIAG
   real(realk) :: deltaEPS,epsIJ
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(2)&
   !$ACC PRIVATE(ADIAG,BDIAG,deltaEPS) &
   !$acc firstprivate(nvirt,nocc,IDIAG,JDIAG) &
   !$acc present(tvirtAB,EVocc,EVvirt)
#else
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) &
   !$OMP PRIVATE(ADIAG,BDIAG,deltaEPS) &
   !$OMP SHARED(nvirt,nocc,EVocc,EVvirt,tvirtAB,IDIAG,JDIAG)
#endif
   do BDIAG=1,nvirt
      do ADIAG=1,nvirt
         deltaEPS = -EVvirt(BDIAG)-EVvirt(ADIAG)+(EVocc(IDIAG)+EVocc(JDIAG))
         tvirtAB(ADIAG,BDIAG)=tvirtAB(ADIAG,BDIAG)/deltaEPS
      enddo
   enddo
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
   !GPU FLOP counting done outside
#else
   !$OMP END PARALLEL DO
#endif
END subroutine RIMP2_calc_tvirtABGPU

!> Purpose: Construct the virtual doubles amplitudes t(A,B) for given I,J. CPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_tvirtABCPU(nvirt,nocc,EVocc,EVvirt,tvirtAB,IDIAG,JDIAG)
   implicit none
   integer,intent(in) :: nvirt,nocc,IDIAG,JDIAG
   real(realk),intent(in) :: EVocc(nocc),EVvirt(nvirt)
   real(realk),intent(inout) :: tvirtAB(nvirt,nvirt)
   !
   integer :: ADIAG,BDIAG
   real(realk) :: deltaEPS
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) &
   !$OMP PRIVATE(ADIAG,BDIAG,deltaEPS) &
   !$OMP SHARED(nvirt,nocc,EVocc,EVvirt,tvirtAB,IDIAG,JDIAG)
   do BDIAG=1,nvirt
      do ADIAG=1,nvirt
         deltaEPS = -EVvirt(ADIAG)-EVvirt(BDIAG)+(EVocc(IDIAG)+EVocc(JDIAG))
         tvirtAB(ADIAG,BDIAG)=tvirtAB(ADIAG,BDIAG)/deltaEPS
      enddo
   enddo
   !$OMP END PARALLEL DO
END subroutine RIMP2_calc_tvirtABCPU

!> Purpose: Construct the occupied doubles amplitudes t(A,I) for given B,J. wrapper
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_toccAI(nvirt,nocc,EVocc,EVvirt,toccAI,UseGPU,BDIAG,JDIAG)
   implicit none
   integer,intent(in) :: nvirt,nocc,BDIAG,JDIAG
   logical,intent(in) :: UseGPU
   !alphaCD(NBA,nvirt,nocc) is in the diagonal basis
   real(realk),intent(in) :: EVocc(nocc),EVvirt(nvirt)
   real(realk),intent(inout) :: toccAI(nvirt,nocc)
   IF(UseGPU)THEN
      call RIMP2_calc_toccAIGPU(nvirt,nocc,EVocc,EVvirt,toccAI,BDIAG,JDIAG)
   ELSE
      call RIMP2_calc_toccAICPU(nvirt,nocc,EVocc,EVvirt,toccAI,BDIAG,JDIAG)
   ENDIF
END subroutine RIMP2_calc_toccAI

!> Purpose: Construct the occupied doubles amplitudes t(A,I) for given B,J. GPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_toccAIGPU(nvirt,nocc,EVocc,EVvirt,toccAI,BDIAG,JDIAG)
   implicit none
   integer,intent(in) :: nvirt,nocc,BDIAG,JDIAG
   real(realk),intent(in) :: EVocc(nocc),EVvirt(nvirt)
   real(realk),intent(inout) :: toccAI(nvirt,nocc)
   !
   integer :: ADIAG,IDIAG
   real(realk) :: deltaEPS,gpuflops
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(2)&
   !$ACC PRIVATE(ADIAG,IDIAG,deltaEPS) &
   !$acc firstprivate(nvirt,nocc,BDIAG,JDIAG) &
   !$acc present(toccAI,EVocc,EVvirt)
#else
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) &
   !$OMP PRIVATE(ADIAG,IDIAG,deltaEPS) &
   !$OMP SHARED(nvirt,nocc,EVocc,EVvirt,toccAI,BDIAG,JDIAG)
#endif 
   do IDIAG=1,nocc
      do ADIAG=1,nvirt
         deltaEPS = EVocc(IDIAG)-EVvirt(ADIAG)+(EVocc(JDIAG)-EVvirt(BDIAG))
         toccAI(ADIAG,IDIAG)=toccAI(ADIAG,IDIAG)/deltaEPS
      enddo 
   enddo 
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP 
#else 
   !$OMP END PARALLEL DO  
#endif 
END subroutine RIMP2_calc_toccAIGPU

!> Purpose: Construct the occupied doubles amplitudes t(A,I) for given B,J. CPU version 
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016 
subroutine RIMP2_calc_toccAICPU(nvirt,nocc,EVocc,EVvirt,toccAI,BDIAG,JDIAG)
   implicit none
   integer,intent(in) :: nvirt,nocc,BDIAG,JDIAG
   real(realk),intent(in) :: EVocc(nocc),EVvirt(nvirt)
   real(realk),intent(inout) :: toccAI(nvirt,nocc)
   !
   integer :: ADIAG,IDIAG 
   real(realk) :: deltaEPS
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) & 
   !$OMP PRIVATE(ADIAG,IDIAG,deltaEPS) &
   !$OMP SHARED(nvirt,nocc,EVocc,EVvirt,toccAI,BDIAG,JDIAG)
   do IDIAG=1,nocc 
      do ADIAG=1,nvirt
         deltaEPS = EVocc(IDIAG)-EVvirt(ADIAG)+(EVocc(JDIAG)-EVvirt(BDIAG))
         toccAI(ADIAG,IDIAG)=toccAI(ADIAG,IDIAG)/deltaEPS
      enddo
   enddo
   !$OMP END PARALLEL DO
END subroutine RIMP2_calc_toccAICPU

!> Purpose: Partly transform occ doubles amplitudes.
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_toccB2(nvirt,noccEOS,tocc,UvirtT,toccEOS)
   implicit none
   integer,intent(in) :: nvirt,noccEOS
   real(realk),intent(in) :: tocc(noccEOS,noccEOS,nvirt,nvirt),UvirtT(nvirt,nvirt)
   real(realk),intent(inout) :: toccEOS(noccEOS,nvirt,noccEOS,nvirt)
   !local variables
   integer :: BLOC,JLOC,ILOC,ALOC,ADIAG
   real(realk) :: TMP,gpuflops
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) &
   !$OMP PRIVATE(BLOC,JLOC,ILOC,ALOC,ADIAG,TMP) &
   !$OMP SHARED(nvirt,noccEOS,tocc,UvirtT,toccEOS)
   do bLOC=1,nvirt
      do jLOC=1,noccEOS
         do aLOC=1,nvirt
            do iLOC=1,noccEOS
               TMP = 0.0E0_realk
               do ADIAG=1,nvirt
                  TMP = TMP + tocc(ILOC,JLOC,ADIAG,BLOC)*UvirtT(ADIAG,aLOC)
               enddo
               toccEOS(ILOC,ALOC,JLOC,BLOC) = TMP              
            enddo
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO
end subroutine RIMP2_calc_toccB2

!TauVirtU(A,a) = TauVirt(A,l)*UvirtEOST(A,a)
subroutine BuildTauU(nvirt,nvirtOut,nLaplace,TauVirtU,TauVirt,UvirtEOST,l,UseGPU)
implicit none
integer,intent(in)        :: nvirt,nvirtOut,nLaplace,l
real(realk),intent(in)    :: TauVirt(nvirt,nLaplace),UvirtEOST(nvirt,nvirtOut)
real(realk),intent(inout) :: TauVirtU(nvirt,nvirtOut)
logical,intent(in)        :: UseGPU
!
integer :: ADIAG,ALOC
real(realk) :: gpuflops
IF(UseGPU)THEN
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP &
   !$ACC PRIVATE(ALOC,ADIAG) &
   !$acc firstprivate(nvirt,nvirtOut) &
   !$acc present(TauVirtU,TauVirt,UvirtEOST) 
#else
   !$OMP PARALLEL DO DEFAULT(none) &
   !$OMP PRIVATE(ALOC,ADIAG) SHARED(nvirt,nvirtOut,TauVirtU,TauVirt,UvirtEOST,l)
#endif
   DO ALOC = 1,nvirtOut
      DO ADIAG = 1,nvirt
         TauVirtU(ADIAG,ALOC) = TauVirt(ADIAG,l)*UvirtEOST(ADIAG,ALOC)
      ENDDO
   ENDDO
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
   gpuflops = nvirt*nvirtOut
   call AddFLOP_FLOPonGPUaccouting(gpuflops)
#else
   !$OMP END PARALLEL DO
#endif
ELSE
   !$OMP PARALLEL DO DEFAULT(none) &
   !$OMP PRIVATE(ALOC,ADIAG) SHARED(nvirt,nvirtOut,TauVirtU,TauVirt,UvirtEOST,l)
   DO ALOC = 1,nvirtOut
      DO ADIAG = 1,nvirt
         TauVirtU(ADIAG,ALOC) = TauVirt(ADIAG,l)*UvirtEOST(ADIAG,ALOC)
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
ENDIF
end subroutine BuildTauU

!Ctmp2(alpha,a,i,l) = TauOcc(I,l)*Ctmp(alpha,a,I,l)*U(I,i)
!for l 
! Tmp(I,i) = TauOcc(I)*U(I,i)                     l offset
! Ctmp2(alpha,a,i) = Ctmp(alpha,a,I)*Tmp(I,i)   l offset
subroutine BuildCtmpVLaplace2(Ctmp,NBA,nvirtEOS,nocc,TauOcc,nLaplace,Ctmp2,UoccT,UseGPU)        
   implicit none
   integer,intent(in) ::  NBA,nvirtEOS,nocc,nLaplace
   logical,intent(in) :: UseGPU
   real(realk),intent(in) :: Ctmp(NBA,nvirtEOS,nocc,nLaplace)
   real(realk),intent(in) :: TauOcc(nocc,nLaplace)
   real(realk),intent(in) :: UoccT(nocc,nocc)
   real(realk),intent(inout) :: Ctmp2(NBA,nvirtEOS,nocc,nLaplace)
   IF(UseGPU)THEN
      call BuildCtmpVLaplace2GPU(Ctmp,NBA,nvirtEOS,nocc,TauOcc,nLaplace,Ctmp2,UoccT)        
   ELSE
      call BuildCtmpVLaplace2CPU(Ctmp,NBA,nvirtEOS,nocc,TauOcc,nLaplace,Ctmp2,UoccT)        
   ENDIF
end subroutine BuildCtmpVLaplace2

subroutine BuildCtmpVLaplace2GPU(Ctmp,NBA,nvirtEOS,nocc,TauOcc,nLaplace,Ctmp2,UoccT)        
   implicit none
   integer,intent(in) ::  NBA,nvirtEOS,nocc,nLaplace
   real(realk),intent(in) :: Ctmp(NBA,nvirtEOS,nocc,nLaplace)
   real(realk),intent(in) :: TauOcc(nocc,nLaplace)
   real(realk),intent(in) :: UoccT(nocc,nocc)
   real(realk),intent(inout) :: Ctmp2(NBA,nvirtEOS,nocc,nLaplace)
   !local variables
   integer :: l,ILOC,IDIAG,A,ALPHA
   real(realk) :: TMP,gpuflops
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(3) &
   !$ACC PRIVATE(l,ILOC,IDIAG,A,ALPHA,TMP) &
   !$acc firstprivate(NBA,nvirtEOS,nocc,nLaplace) &
   !$acc present(Ctmp2,Ctmp,UoccT,TauOcc)
#else
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) PRIVATE(l,TMP,ILOC,IDIAG,A,&
   !$OMP ALPHA) SHARED(Ctmp,NBA,nvirtEOS,nocc,TauOcc,nLaplace,Ctmp2,UoccT)
#endif
   DO l = 1,nLaplace
      DO ILOC=1,nocc
         DO A=1,nvirtEOS
#ifdef VAR_OPENACC
            !$acc loop seq
#endif
            DO ALPHA=1,NBA
               Ctmp2(ALPHA,A,ILOC,l) = 0.0E0_realk
            ENDDO
#ifdef VAR_OPENACC
            !$acc loop seq
#endif
            DO IDIAG=1,nocc
               TMP = UoccT(IDIAG,ILOC)*TauOcc(IDIAG,l)
#ifdef VAR_OPENACC
               !$acc loop seq
#endif
               DO ALPHA=1,NBA
                  Ctmp2(ALPHA,A,ILOC,l) = Ctmp2(ALPHA,A,ILOC,l) + Ctmp(ALPHA,A,IDIAG,l)*TMP
               ENDDO
            ENDDO
         ENDDO
      ENDDO
   ENDDO
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
   gpuflops = NBA*nocc*(nvirtEOS*nocc*1.0E0_realk)*nLaplace
   call AddFLOP_FLOPonGPUaccouting(gpuflops)
#else
   !$OMP END PARALLEL DO
#endif
end subroutine BuildCtmpVLaplace2GPU

subroutine BuildCtmpVLaplace2CPU(Ctmp,NBA,nvirtEOS,nocc,TauOcc,nLaplace,Ctmp2,UoccT)        
   implicit none
   integer,intent(in) ::  NBA,nvirtEOS,nocc,nLaplace
   real(realk),intent(in) :: Ctmp(NBA,nvirtEOS,nocc,nLaplace)
   real(realk),intent(in) :: TauOcc(nocc,nLaplace)
   real(realk),intent(in) :: UoccT(nocc,nocc)
   real(realk),intent(inout) :: Ctmp2(NBA,nvirtEOS,nocc,nLaplace)
   !local variables
   integer :: l,ILOC,IDIAG,A,ALPHA
   real(realk) :: TMP
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) PRIVATE(l,TMP,ILOC,IDIAG,A,&
   !$OMP ALPHA) SHARED(Ctmp,NBA,nvirtEOS,nocc,TauOcc,nLaplace,Ctmp2,UoccT)
   DO l = 1,nLaplace
      DO ILOC=1,nocc
         DO A=1,nvirtEOS
            DO ALPHA=1,NBA
               Ctmp2(ALPHA,A,ILOC,l) = 0.0E0_realk
            ENDDO
            DO IDIAG=1,nocc
               TMP = UoccT(IDIAG,ILOC)*TauOcc(IDIAG,l)
               DO ALPHA=1,NBA
                  Ctmp2(ALPHA,A,ILOC,l) = Ctmp2(ALPHA,A,ILOC,l) + Ctmp(ALPHA,A,IDIAG,l)*TMP
               ENDDO
            ENDDO
         ENDDO
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
end subroutine BuildCtmpVLaplace2CPU

!Ctmp(alpha,a,I,l) = TauVirt(A,l)*C(alpha,A,I)*U(A,a) !FIXME maybe TMP(A,a,l)=TauVirt(A,l)*U(A,a), then DGEMM(TMP,C) ish
subroutine BuildCtmpVLaplace(Calpha,NBA,nvirt,nocc,nvirtEOS,TauVirt,nLaplace,Ctmp,UvirtEOST,UseGPU)
   implicit none
   integer,intent(in) :: NBA,nvirt,nocc,nvirtEOS,nLaplace
   logical,intent(in) :: UseGPU
   real(realk),intent(in) :: Calpha(NBA,nvirt,nocc)
   real(realk),intent(in) :: TauVirt(nvirt,nLaplace)
   real(realk),intent(in) :: UvirtEOST(nvirt,nvirtEOS)
   real(realk),intent(inout) :: Ctmp(NBA,nvirtEOS,nocc,nLaplace)
   IF(UseGPU)THEN
      call BuildCtmpVLaplaceGPU(Calpha,NBA,nvirt,nocc,nvirtEOS,TauVirt,nLaplace,Ctmp,UvirtEOST)
   ELSE
      call BuildCtmpVLaplaceCPU(Calpha,NBA,nvirt,nocc,nvirtEOS,TauVirt,nLaplace,Ctmp,UvirtEOST)
   ENDIF
end subroutine BuildCtmpVLaplace

subroutine BuildCtmpVLaplaceGPU(Calpha,NBA,nvirt,nocc,nvirtEOS,TauVirt,nLaplace,Ctmp,UvirtEOST)
   implicit none
   integer,intent(in) ::  NBA,nvirt,nocc,nvirtEOS,nLaplace
   real(realk),intent(in) :: Calpha(NBA,nvirt,nocc)
   real(realk),intent(in) :: TauVirt(nvirt,nLaplace)
   real(realk),intent(in) :: UvirtEOST(nvirt,nvirtEOS)
   real(realk),intent(inout) :: Ctmp(NBA,nvirtEOS,nocc,nLaplace)
   !local variables
   integer :: l,ALOC,ADIAG,I,ALPHA
   real(realk) :: TMP,gpuflops
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(3) &
   !$ACC PRIVATE(l,ALOC,I,ADIAG,ALPHA,TMP) &
   !$acc firstprivate(nvirtEOS,nocc,nvirt,nLaplace,NBA) &
   !$acc present(Ctmp,Calpha,UvirtEOST,TauVirt)
#else
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) PRIVATE(l,ALOC,ADIAG,I,TMP,&
   !$OMP ALPHA) SHARED(Calpha,NBA,nvirt,nocc,nvirtEOS,TauVirt,nLaplace,Ctmp,UvirtEOST)
#endif
   DO l = 1,nLaplace
      DO I=1,nocc
         DO ALOC=1,nvirtEOS
#ifdef VAR_OPENACC
            !$acc loop seq
#endif
            DO ALPHA=1,NBA
               Ctmp(ALPHA,ALOC,I,l) = 0.0E0_realk
            ENDDO
#ifdef VAR_OPENACC
            !$acc loop seq
#endif
            DO ADIAG=1,nvirt
               TMP = UvirtEOST(ADIAG,ALOC)*TauVirt(ADIAG,l)
#ifdef VAR_OPENACC
               !$acc loop seq
#endif
               DO ALPHA=1,NBA
                  Ctmp(ALPHA,ALOC,I,l) = Ctmp(ALPHA,ALOC,I,l) + Calpha(ALPHA,ADIAG,I)*TMP
               ENDDO
            ENDDO
         ENDDO
      ENDDO
   ENDDO
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
   gpuflops = NBA*nvirt*(nvirtEOS*nocc*1.0E0_realk)*nLaplace
   call AddFLOP_FLOPonGPUaccouting(gpuflops)
#else
   !$OMP END PARALLEL DO
#endif
end subroutine BuildCtmpVLaplaceGPU

subroutine BuildCtmpVLaplaceCPU(Calpha,NBA,nvirt,nocc,nvirtEOS,TauVirt,nLaplace,Ctmp,UvirtEOST)
   implicit none
   integer,intent(in) ::  NBA,nvirt,nocc,nvirtEOS,nLaplace
   real(realk),intent(in) :: Calpha(NBA,nvirt,nocc)
   real(realk),intent(in) :: TauVirt(nvirt,nLaplace)
   real(realk),intent(in) :: UvirtEOST(nvirt,nvirtEOS)
   real(realk),intent(inout) :: Ctmp(NBA,nvirtEOS,nocc,nLaplace)
   !local variables
   integer :: l,ALOC,ADIAG,I,ALPHA
   real(realk) :: TMP
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) PRIVATE(l,ALOC,ADIAG,I,TMP,&
   !$OMP ALPHA) SHARED(Calpha,NBA,nvirt,nocc,nvirtEOS,TauVirt,nLaplace,Ctmp,UvirtEOST)
   DO l = 1,nLaplace
      DO I=1,nocc
         DO ALOC=1,nvirtEOS
            DO ALPHA=1,NBA
               Ctmp(ALPHA,ALOC,I,l) = 0.0E0_realk
            ENDDO
            DO ADIAG=1,nvirt
               TMP = UvirtEOST(ADIAG,ALOC)*TauVirt(ADIAG,l)
               DO ALPHA=1,NBA
                  Ctmp(ALPHA,ALOC,I,l) = Ctmp(ALPHA,ALOC,I,l) + Calpha(ALPHA,ADIAG,I)*TMP
               ENDDO
            ENDDO
         ENDDO
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
end subroutine BuildCtmpVLaplaceCPU

!Ctmp(alpha,A,i,l) = TauOcc(I,l)*C(alpha,A,I)*U(I,i)
subroutine BuildCtmpLaplace(Calpha,NBA,nvirt,nocc,noccEOS,TauOcc,nLaplace,Ctmp,UoccEOST,useGPU)
   implicit none
   integer,intent(in) ::  NBA,nvirt,nocc,noccEOS,nLaplace
   logical,intent(in) ::  UseGPU
   real(realk),intent(in) :: Calpha(NBA,nvirt,nocc)
   real(realk),intent(in) :: TauOcc(nocc,nLaplace)
   real(realk),intent(in) :: UoccEOST(nocc,noccEOS)
   real(realk),intent(inout) :: Ctmp(NBA,nvirt,noccEOS,nLaplace)
   IF(useGPU)THEN
      call BuildCtmpLaplaceGPU(Calpha,NBA,nvirt,nocc,noccEOS,TauOcc,nLaplace,Ctmp,UoccEOST)
   ELSE
      call BuildCtmpLaplaceCPU(Calpha,NBA,nvirt,nocc,noccEOS,TauOcc,nLaplace,Ctmp,UoccEOST)
   ENDIF
end subroutine BuildCtmpLaplace

!Ctmp(alpha,A,i,l) = TauOcc(I,l)*C(alpha,A,I)*U(I,i)
subroutine BuildCtmpLaplaceGPU(Calpha,NBA,nvirt,nocc,noccEOS,TauOcc,nLaplace,Ctmp,UoccEOST)
   implicit none
   integer,intent(in) ::  NBA,nvirt,nocc,noccEOS,nLaplace
   real(realk),intent(in) :: Calpha(NBA,nvirt,nocc)
   real(realk),intent(in) :: TauOcc(nocc,nLaplace)
   real(realk),intent(in) :: UoccEOST(nocc,noccEOS)
   real(realk),intent(inout) :: Ctmp(NBA,nvirt,noccEOS,nLaplace)
   !local variables
   integer :: l,ILOC,IDIAG,A,ALPHA
   real(realk) :: TMP,gpuflops
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(3) &
   !$ACC PRIVATE(l,ILOC,A,IDIAG,ALPHA,TMP) &
   !$acc firstprivate(nvirt,noccEOS,nocc,nLaplace,NBA) &
   !$acc present(Ctmp,Calpha,UoccEOST,TauOcc)
#else
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) PRIVATE(l,TMP,ILOC,IDIAG,A,&
   !$OMP ALPHA) SHARED(Calpha,NBA,nvirt,nocc,noccEOS,TauOcc,nLaplace,Ctmp,UoccEOST)
#endif
   DO l = 1,nLaplace
      DO ILOC=1,noccEOS
         DO A=1,nvirt
#ifdef VAR_OPENACC
            !$acc loop seq
#endif
            DO ALPHA=1,NBA
               Ctmp(ALPHA,A,ILOC,l) = 0.0E0_realk
            ENDDO
#ifdef VAR_OPENACC
            !$acc loop seq
#endif
            DO IDIAG=1,nocc
               TMP = UoccEOST(IDIAG,ILOC)*TauOcc(IDIAG,l)
#ifdef VAR_OPENACC
               !$acc loop seq
#endif
               DO ALPHA=1,NBA
                  Ctmp(ALPHA,A,ILOC,l) = Ctmp(ALPHA,A,ILOC,l) + Calpha(ALPHA,A,IDIAG)*TMP
               ENDDO
            ENDDO
         ENDDO
      ENDDO
   ENDDO
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
   gpuflops = NBA*nocc*(nvirt*noccEOS*1.0E0_realk)*nLaplace
   call AddFLOP_FLOPonGPUaccouting(gpuflops)
#else
   !$OMP END PARALLEL DO
#endif
   !Could try to do a UoccTauOcc(IDIAG,ILOC,l) = UoccEOST(IDIAG,ILOC)*TauOcc(IDIAG,l)
   ! and then call a DGEMM
end subroutine BuildCtmpLaplaceGPU

!Ctmp(alpha,A,i,l) = TauOcc(I,l)*C(alpha,A,I)*U(I,i)
subroutine BuildCtmpLaplaceCPU(Calpha,NBA,nvirt,nocc,noccEOS,TauOcc,nLaplace,Ctmp,UoccEOST)
   implicit none
   integer,intent(in) ::  NBA,nvirt,nocc,noccEOS,nLaplace
   real(realk),intent(in) :: Calpha(NBA,nvirt,nocc)
   real(realk),intent(in) :: TauOcc(nocc,nLaplace)
   real(realk),intent(in) :: UoccEOST(nocc,noccEOS)
   real(realk),intent(inout) :: Ctmp(NBA,nvirt,noccEOS,nLaplace)
   !local variables
   integer :: l,ILOC,IDIAG,A,ALPHA
   real(realk) :: TMP
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) PRIVATE(l,TMP,ILOC,IDIAG,A,&
   !$OMP ALPHA) SHARED(Calpha,NBA,nvirt,nocc,noccEOS,TauOcc,nLaplace,Ctmp,UoccEOST)
   DO l = 1,nLaplace
      DO ILOC=1,noccEOS
         DO A=1,nvirt
            DO ALPHA=1,NBA
               Ctmp(ALPHA,A,ILOC,l) = 0.0E0_realk
            ENDDO
            DO IDIAG=1,nocc
               TMP = UoccEOST(IDIAG,ILOC)*TauOcc(IDIAG,l)
               DO ALPHA=1,NBA
                  Ctmp(ALPHA,A,ILOC,l) = Ctmp(ALPHA,A,ILOC,l) + Calpha(ALPHA,A,IDIAG)*TMP
               ENDDO
            ENDDO
         ENDDO
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
   !FIXME: 
   !Could try to do a UoccTauOcc(IDIAG,ILOC,l) = UoccEOST(IDIAG,ILOC)*TauOcc(IDIAG,l)
   ! and then call a DGEMM  Ctmp(alpha,A,iLOV,l) = C(alpha,A,I)*UoccTauOcc(IDIAG,ILOC,l)
end subroutine BuildCtmpLaplaceCPU

!Ctmp2(alpha,a,i,l) = TauVirt(A,l)*C(alpha,A,i,l)*U(A,a)
subroutine BuildCtmp2Laplace(Ctmp,NBA,nvirt,nvirtEOS,nocc,TauVirt,nLaplace,Ctmp2,UvirtEOST,useGPU)
   implicit none
   integer,intent(in) ::  NBA,nvirt,nvirtEOS,nocc,nLaplace
   real(realk),intent(in) :: Ctmp(NBA,nvirt,nocc,nLaplace)
   real(realk),intent(in) :: TauVirt(nvirt,nLaplace)
   real(realk),intent(in) :: UvirtEOST(nvirt,nvirtEOS)
   real(realk),intent(inout) :: Ctmp2(NBA,nvirtEOS,nocc,nLaplace)
   logical,intent(in)     :: useGPU

   IF(useGPU)THEN
      call BuildCtmp2LaplaceGPU(Ctmp,NBA,nvirt,nvirtEOS,nocc,TauVirt,nLaplace,Ctmp2,UvirtEOST)
   ELSE
      call BuildCtmp2LaplaceCPU(Ctmp,NBA,nvirt,nvirtEOS,nocc,TauVirt,nLaplace,Ctmp2,UvirtEOST)
   ENDIF

end subroutine BuildCtmp2Laplace

!Ctmp2(alpha,a,i,l) = TauVirt(A,l)*C(alpha,A,i,l)*U(A,a)
subroutine BuildCtmp2LaplaceGPU(Ctmp,NBA,nvirt,nvirtEOS,nocc,TauVirt,nLaplace,Ctmp2,UvirtEOST)
   implicit none
   integer,intent(in) ::  NBA,nvirt,nvirtEOS,nocc,nLaplace
   real(realk),intent(in) :: Ctmp(NBA,nvirt,nocc,nLaplace)
   real(realk),intent(in) :: TauVirt(nvirt,nLaplace)
   real(realk),intent(in) :: UvirtEOST(nvirt,nvirtEOS)
   real(realk),intent(inout) :: Ctmp2(NBA,nvirtEOS,nocc,nLaplace)
   !local variables
   integer :: l,ILOC,ADIAG,ALOC,ALPHA
   real(realk) :: TMP,gpuflops
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(3) &
   !$ACC PRIVATE(l,ILOC,ADIAG,ALOC,ALPHA,TMP) &
   !$acc firstprivate(NBA,nvirt,nvirtEOS,nocc,nLaplace) &
   !$acc present(Ctmp2,Ctmp,UvirtEOST,TauVirt)
#else
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) PRIVATE(l,TMP,ILOC,ADIAG,ALOC,&
   !$OMP ALPHA) SHARED(Ctmp,NBA,nvirt,nvirtEOS,nocc,TauVirt,nLaplace,Ctmp2,UvirtEOST)
#endif
   DO l = 1,nLaplace
      DO ALOC=1,nvirtEOS
         DO ILOC=1,nocc
#ifdef VAR_OPENACC
            !$acc loop seq
#endif
            DO ALPHA=1,NBA
               Ctmp2(ALPHA,ALOC,ILOC,l) = 0.0E0_realk
            ENDDO
#ifdef VAR_OPENACC
            !$acc loop seq
#endif
            DO ADIAG=1,nvirt
               TMP = UvirtEOST(ADIAG,ALOC)*TauVirt(ADIAG,l)
#ifdef VAR_OPENACC
               !$acc loop seq
#endif
               DO ALPHA=1,NBA
                  Ctmp2(ALPHA,ALOC,ILOC,l) = Ctmp2(ALPHA,ALOC,ILOC,l) + Ctmp(ALPHA,ADIAG,ILOC,l)*TMP
               ENDDO
            ENDDO
         ENDDO
      ENDDO
   ENDDO
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
   gpuflops = NBA*nvirt*(nocc*nvirtEOS*1.0E0_realk)*nLaplace
   call AddFLOP_FLOPonGPUaccouting(gpuflops)
#else
   !$OMP END PARALLEL DO
#endif
end subroutine BuildCtmp2LaplaceGPU

!Ctmp2(alpha,a,i,l) = TauVirt(A,l)*C(alpha,A,i,l)*U(A,a)
subroutine BuildCtmp2LaplaceCPU(Ctmp,NBA,nvirt,nvirtEOS,nocc,TauVirt,nLaplace,Ctmp2,UvirtEOST)
   implicit none
   integer,intent(in) ::  NBA,nvirt,nvirtEOS,nocc,nLaplace
   real(realk),intent(in) :: Ctmp(NBA,nvirt,nocc,nLaplace)
   real(realk),intent(in) :: TauVirt(nvirt,nLaplace)
   real(realk),intent(in) :: UvirtEOST(nvirt,nvirtEOS)
   real(realk),intent(inout) :: Ctmp2(NBA,nvirtEOS,nocc,nLaplace)
   !local variables
   integer :: l,ILOC,ADIAG,ALOC,ALPHA
   real(realk) :: TMP
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) PRIVATE(l,TMP,ILOC,ADIAG,ALOC,&
   !$OMP ALPHA) SHARED(Ctmp,NBA,nvirt,nvirtEOS,nocc,TauVirt,nLaplace,Ctmp2,UvirtEOST)
   DO l = 1,nLaplace
      DO ALOC=1,nvirtEOS
         DO ILOC=1,nocc
            DO ALPHA=1,NBA
               Ctmp2(ALPHA,ALOC,ILOC,l) = 0.0E0_realk
            ENDDO
            DO ADIAG=1,nvirt
               TMP = UvirtEOST(ADIAG,ALOC)*TauVirt(ADIAG,l)
               DO ALPHA=1,NBA
                  Ctmp2(ALPHA,ALOC,ILOC,l) = Ctmp2(ALPHA,ALOC,ILOC,l) + Ctmp(ALPHA,ADIAG,ILOC,l)*TMP
               ENDDO
            ENDDO
         ENDDO
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
end subroutine BuildCtmp2LaplaceCPU

!toccEOS(a,i,b,j) = sum_l w_l*Ctmp2(alpha,a,i,l)*Ctmp2(alpha,b,j,l)
subroutine BuildTampLaplace(Ctmp2,NBA,nvirt,noccEOS,toccEOS,nLaplace,LaplaceW,UseGpu)
   implicit none
   integer,intent(in) :: NBA,nvirt,noccEOS,nLaplace
   logical,intent(in) :: UseGpu
   real(realk),intent(in) :: LaplaceW(nLaplace)
   real(realk),intent(in) :: Ctmp2(NBA,nvirt*noccEOS,nLaplace)
   real(realk),intent(inout) :: toccEOS(nvirt*noccEOS,nvirt*noccEOS)
   IF(UseGpu)THEN
      call BuildTampLaplaceGPU(Ctmp2,NBA,nvirt,noccEOS,toccEOS,nLaplace,LaplaceW)
   ELSE
      call BuildTampLaplaceCPU(Ctmp2,NBA,nvirt,noccEOS,toccEOS,nLaplace,LaplaceW)
   ENDIF
end subroutine BuildTampLaplace

subroutine BuildTampLaplaceGPU(Ctmp2,NBA,nvirt,noccEOS,toccEOS,nLaplace,LaplaceW)
   implicit none
   integer,intent(in) :: NBA,nvirt,noccEOS,nLaplace
   real(realk),intent(in) :: LaplaceW(nLaplace)
   real(realk),intent(in) :: Ctmp2(NBA,nvirt*noccEOS,nLaplace)
   real(realk),intent(inout) :: toccEOS(nvirt*noccEOS,nvirt*noccEOS)
   !local variables
   integer :: AI,BJ,ALPHA,L
   real(realk) :: TMP
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP PRIVATE(AI,BJ,ALPHA,L,TMP) &
   !$acc firstprivate(NBA,nvirt,noccEOS,nLaplace) &
   !$acc present(Ctmp2,toccEOS,LaplaceW)
#endif
   DO BJ=1,nvirt*noccEOS
      !L=1
      !Travel sequential through Ctmp2 LHS for each BJ while repeating RHS Ctmp2(1:ALPHA) nvirt*noccEOS times for each BJ
#ifdef VAR_OPENACC
      !$acc loop seq
#endif
      DO AI=1,nvirt*noccEOS
         TMP = 0.0E0_realk
#ifdef VAR_OPENACC
         !$acc loop seq
#endif
         DO ALPHA=1,NBA 
            TMP = TMP + Ctmp2(ALPHA,AI,1)*Ctmp2(ALPHA,BJ,1)*LaplaceW(1)
         ENDDO
         toccEOS(AI,BJ) = - TMP
      ENDDO
#ifdef VAR_OPENACC
      !$acc loop seq
#endif
      DO L=2,nLaplace
#ifdef VAR_OPENACC
         !$acc loop seq
#endif
         DO AI=1,nvirt*noccEOS
            TMP = 0.0E0_realk
#ifdef VAR_OPENACC
            !$acc loop seq
#endif
            DO ALPHA=1,NBA 
               TMP = TMP + Ctmp2(ALPHA,AI,L)*Ctmp2(ALPHA,BJ,L)*LaplaceW(L)
            ENDDO
            toccEOS(AI,BJ) = toccEOS(AI,BJ) - TMP
         ENDDO
      ENDDO
   ENDDO
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
#endif  
end subroutine BuildTampLaplaceGPU

subroutine BuildTampLaplaceCPU(Ctmp2,NBA,nvirt,noccEOS,toccEOS,nLaplace,LaplaceW)
   implicit none
   integer,intent(in) :: NBA,nvirt,noccEOS,nLaplace
   real(realk),intent(in) :: LaplaceW(nLaplace)
   real(realk),intent(in) :: Ctmp2(NBA,nvirt*noccEOS,nLaplace)
   real(realk),intent(inout) :: toccEOS(nvirt*noccEOS,nvirt*noccEOS)
   !local variables
   integer :: AI,BJ,ALPHA,L
   real(realk) :: TMP
   !$OMP PARALLEL DO DEFAULT(none) PRIVATE(TMP,AI,BJ,ALPHA,&
   !$OMP L) SHARED(Ctmp2,NBA,nvirt,noccEOS,toccEOS,nLaplace,LaplaceW)
   DO BJ=1,nvirt*noccEOS
      !L=1
      !Travel sequential through Ctmp2 LHS for each BJ while repeating RHS Ctmp2(1:ALPHA) nvirt*noccEOS times for each BJ
      DO AI=1,nvirt*noccEOS
         TMP = 0.0E0_realk
         DO ALPHA=1,NBA 
            TMP = TMP + Ctmp2(ALPHA,AI,1)*Ctmp2(ALPHA,BJ,1)*LaplaceW(1)
         ENDDO
         toccEOS(AI,BJ) = - TMP
      ENDDO
      DO L=2,nLaplace
         DO AI=1,nvirt*noccEOS
            TMP = 0.0E0_realk
            DO ALPHA=1,NBA 
               TMP = TMP + Ctmp2(ALPHA,AI,L)*Ctmp2(ALPHA,BJ,L)*LaplaceW(L)
            ENDDO
            toccEOS(AI,BJ) = toccEOS(AI,BJ) - TMP
         ENDDO
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
end subroutine BuildTampLaplaceCPU

!> \brief Calculate the RI-MP2-F12 Ccoupling F12 energy contribution
!> \author Thomas Kjaergaard
!> \date August 2015
subroutine RIMP2F12_Ccoupling_energy(MyFragment,EnergyF12Ccoupling,Fragment1,Fragment2)
   implicit none
   !> Atomic fragment (or pair fragment)
   type(decfrag), intent(inout) :: MyFragment
   !> The RI-MP2-F12 Ccoupling F12 energy contribution
   real(realk) :: EnergyF12Ccoupling
   !local variables
   type(mp2_batch_construction) :: bat
   type(array2) :: CDIAGocc, CDIAGvirt, Uocc, Uvirt
   type(array2) :: LoccEOS,LvirtEOS, tmparray2, LoccTALL,CDIAGoccTALL,UoccALL
   real(realk), pointer :: EVocc(:), EVvirt(:)
   integer :: nbasis,nocc,nvirt, noccEOS, nvirtEOS,nocctot,ncore,nCoccTmp
   integer :: alpha,gamma,beta,delta,info,mynum,numnodes,nb
   integer :: IDIAG,JDIAG,ADIAG,BDIAG,ALPHAAUX,myload,nb2,natomsAux
   integer :: ILOC,JLOC,ALOC,BLOC,M,N,K,nAtoms,nbasis2,nbasisAux
   logical :: fc,ForcePrint,master,wakeslave
   logical :: CollaborateWithSlaves
   real(realk),pointer :: Galpha(:),Galpha2(:),CFtmp(:,:),GalphaTMP(:)
   real(realk),pointer :: UoccEOS(:,:),UvirtEOS(:,:),TCiajbEOS(:),CiajbEOS(:)
   real(realk),pointer :: UoccEOST(:,:),UvirtT(:,:),tocc3(:),TCijAB(:)
   real(realk),pointer :: toccTMP(:,:),tocc2(:),Fca_local(:,:),Fca_diag(:,:)
   real(realk),pointer :: GalphaEOS(:),Galpha2EOS(:),CiajbEOS2(:)
   real(realk) :: deltaEPS,goccAIBJ,goccBIAJ,Gtmp,Ttmp,Eocc,TMP,Etmp,twmpi2
   real(realk) :: gmocont,Gtmp1,Gtmp2,Eocc2,TMP1,flops,tmpidiff,EnergyMPI(2)
   real(realk) :: tcpu, twall,tcpu1,twall1,tcpu2,twall2,tcmpi1,tcmpi2,twmpi1
   real(realk) :: Evirt,Evirt2,dummy(2),MemInGBCollected,gpuflops
   real(realk) :: maxsize
   Integer :: iAtomA,nBastLocA,startRegA,endRegA,nAuxA,startAuxA,endAuxA,lupri
   integer :: MynAtomsMPI,startA2,StartA,B,I,startB2,iAtomB,StartB,node,myOriginalRank
   Integer :: OriginalRanknbasisAuxMPI,NBA,dimocc(4),dimvirt(4),NBA2
   real(realk) :: time_i,time_c,time_w
   real(realk),pointer :: OccContribsFull(:),VirtContribsFull(:),Calpha_debug(:,:,:)
   real(realk),pointer :: occ_tmp(:),virt_tmp(:),ABdecomp(:,:),CDIAGoccALL(:,:)
   real(realk),pointer :: CvirtAOS(:,:),CvirtEOS(:,:),CoccTmp(:,:),CDIAGoccALLcf(:,:)
   real(realk),pointer :: TauOcc(:,:),TauVirt(:,:)
   logical :: ABdecompCreate
   integer,pointer :: IPVT(:)
   integer,pointer :: nbasisAuxMPI(:),startAuxMPI(:,:),AtomsMPI(:,:),nAtomsMPI(:),nAuxMPI(:,:)
   TYPE(MOLECULARORBITALINFO) :: orbitalInfo
   real(realk), pointer   :: work1(:),Etmp2222(:)
   real(realk)            :: RCOND
   integer(kind=ls_mpik)  :: COUNT,TAG,IERR,request,Receiver,sender,J,COUNT2
   real(realk) :: TS,TE,TS2,TE2,TS3,TE3,CPUTIME,WALLTIMESTART,WALLTIMEEND,WTIME
   real(realk) :: tcpu_start,twall_start, tcpu_end,twall_end,MemEstimate
   real(realk) :: MemStep1,MemStep2,MemStep3,TS4,TE4
   integer ::CurrentWait(2),nAwaitDealloc,iAwaitDealloc,oldAORegular,oldAOdfAux
   integer :: MaxVirtSize,nTiles,offsetV,offset,MinAuxBatch
   integer :: ncabsAO,ncabsMO,ncabs(2)
   integer(kind=long) :: incremLogIn,incremDPIn,incremIntegerIn,incremChaIn
   logical :: useAlphaCD5,useAlphaCD6,ChangedDefault,first_order,PerformTiling
   logical :: use_bg_buf,PerformLaplace,TensorTiling3C,NOMOTRANSVIRT
   integer(kind=ls_mpik)  :: request5,request6
   real(realk) :: phase_cntrs(nphases),bytes_to_alloc,MinMem
   integer(kind=long) :: nSize,nsize1,nsize2,nsize3,nbasisAux8
   integer(kind=long) :: nocc8,nvirt8,noccEOS8,nbasis8,nvirtEOS8,nocctot8
   character :: intspec(5)
   TYPE(MoleculeInfo),pointer :: molecule1,molecule2,molecule3,molecule4
   ! cublas stuff
   type(c_ptr) :: cublas_handle
   integer*4 :: stat

   !> Fragment 1 in the pair fragment
   type(decfrag),intent(in), optional :: Fragment1
   !> Fragment 2 in the pair fragment
   type(decfrag),intent(in), optional :: Fragment2
   !> Logical variable to check if this is a pair fragment
   logical :: dopair
   !Pairfragment
   logical,pointer :: dopair_occ(:,:)

   logical :: wakeslaves

   !> async handle
#ifdef VAR_OPENACC
   integer(kind=acc_handle_kind) :: async_id
   integer(c_size_t) :: total_gpu,free_gpu ! total and free gpu mem in bytes
#ifdef VAR_PGF90
   integer*4, external :: acc_set_cuda_stream
#endif
#else
   !NOT VAR_OPENACC
   integer :: async_id
#endif
#ifdef VAR_MPI
   INTEGER(kind=ls_mpik) :: HSTATUS
   CHARACTER*(MPI_MAX_PROCESSOR_NAME) ::  HNAME
   TAG = 1319
#endif  

#ifdef VAR_MPI
   wakeslaves = infpar%lg_nodtot.GT.1
#else
   wakeslaves = .false.
#endif

   !#ifdef VAR_OPENACC
   !  async_id = acc_async_sync
   !#else
   !  async_id = 0
   !#endif

   !#ifdef VAR_CUBLAS
   !  ! initialize the CUBLAS context
   !  stat = cublasCreate_v2(cublas_handle)
   !  print*,'cublasCreate_v2 gives stat=',stat
   !  stat = cudaSetDevice(int(0,kind=4))
   !  print*,'cudaSetDevice(0) gives stat=',stat
   !#endif

#ifdef VAR_TIME
   ForcePrint = .TRUE.
#else
   IF(LSTIME_PRINT)THEN
      ForcePrint = .TRUE.
   ELSE
      ForcePrint = .FALSE.
   ENDIF
#endif

   call LSTIMER('START ',TS,TE,DECinfo%output,ForcePrint)
   LUPRI = DECinfo%output
   CALL LSTIMER('START ',TS2,TE2,LUPRI)
   ChangedDefault = .FALSE.
   !The 3 Options 
   !  call time_start_phase(PHASE_WORK)   
   !  call time_start_phase( PHASE_COMM )
   !  call time_start_phase( PHASE_IDLE )
   call time_start_phase(PHASE_WORK)   
#ifdef VAR_TIME
   call time_phases_get_current(current_wt=phase_cntrs)
#endif

   myload = 0
   ! If MPI is not used, consider the single node to be "master"
   master=.true.
#ifdef VAR_MPI
   master= (infpar%lg_mynum == infpar%master)
   IF(.NOT.master) LUPRI = 6 !standard Output
#endif
   call LSTIMER('START',tcmpi1,twmpi1,DECinfo%output)
   if(.not. master) then  ! flop counting for slaves
      call start_flop_counter()
   end if
   ! Initialize stuff
   NOMOTRANSVIRT = .FALSE.
   TensorTiling3C = .FALSE.

   natoms = MyFragment%natoms
   nbasis = MyFragment%nbasis
   nocc = MyFragment%noccAOS        ! occupied AOS (only valence for frozen core)
   nvirt = MyFragment%nvirtAOS     ! virtual AOS
   noccEOS = MyFragment%noccEOS     ! occupied EOS
   nvirtEOS = MyFragment%nvirtEOS  ! virtual EOS
   nocctot = MyFragment%nocctot     ! total occ: core+valence (identical to nocc without frozen core)
   ncore = MyFragment%ncore         ! number of core orbitals

   !print *, "nbasis", nbasis
   !print *, "noccAOS", nocc
   !print *, "noccEOS", noccEOS
   !print *, "nvirtAOS", nvirt
   !print *, "noccAOS+noccAOS", nocc + nvirt

!   print*,'associated(MyFragment%Ccabs): ',associated(MyFragment%Ccabs)
   ncabsAO = size(MyFragment%Ccabs,1)
   ncabsMO = size(MyFragment%Ccabs,2)

   call determine_maxBatchOrbitalsize(DECinfo%output,MyFragment%mylsitem%SETTING,MinAuxBatch,'D')
   offset = 0 
   nocc8 = nocc
   nvirt8 = nvirt
   noccEOS8 = noccEOS
   nbasis8 = nbasis
   nvirtEOS8 = nvirtEOS
   nocctot8 = nocctot

   if(DECinfo%frozencore) then
      offset = ncore
   else
      offset = 0
   end if

   !  IF(PerformLaplace)THEN
   !     if(DECinfo%PL>0) write(DECinfo%output,*) 'Calculating RI-MP2-F12 C coupling Energy contribution using Laplace Transform'
   !  ELSE
   if(DECinfo%PL>0) write(DECinfo%output,*) 'Calculating RI-MP2-F12 C coupling Energy contribution'
   !  ENDIF

   !========================================================
   !  Sanity Check if we do the pair calculation
   !========================================================
   if((present(Fragment1) .AND. (.NOT. present(Fragment2))) .OR. &
      & (present(Fragment2) .AND. (.NOT. present(Fragment1)))) then
         call lsquit("get_f12_fragment_energy: Missing optional arguments Fragment1 and Fragment2", -1)
   endif

   dopair = .FALSE.
   if(present(Fragment1) .AND. present(Fragment2)) then
      dopair = .TRUE.
   endif

   !==================================================================
   ! Background memory buffering 
   !==================================================================

   use_bg_buf = .FALSE.
#ifdef VAR_MPI
   IF(DECinfo%use_bg_buffer) use_bg_buf = mem_is_background_buf_init()
#endif

   nBasisaux = 0
   natomsaux = 0
   nbasis2 = 0

   call getMolecularDimensions(MyFragment%mylsitem%SETTING%MOLECULE(1)%p,nAtomsAux,nBasis2,nBasisAux)
   if(natoms.NE.natomsAux)call lsquit('Error in RIMP2F12 natoms dim mismatch',-1)

   nbasisAux8 = nbasisAux
   IF(nBasisAux.EQ.0)THEN
      WRITE(DECinfo%output,'(1X,A)')'RIMP2F12MEM: Warning no Aux basis have been chosen for RIMP2, Using Regular'
      ChangedDefault = .TRUE.
      call get_default_AOs(oldAORegular,oldAOdfAux) !the current values for Regular and Aux Basis 
      call set_default_AOs(oldAORegular,oldAORegular) !change to use Regular for Aux 
      call getMolecularDimensions(MyFragment%mylsitem%SETTING%MOLECULE(1)%p,nAtoms,nBasis2,nBasisAux)
   ENDIF
   if(DECinfo%PL>0)THEN
      if(master) then
         WRITE(*,'(A,2I3,4I6,1I5)')'RIMP2CCF12: DIM(nocc,noccEOS,nvirt,nvirtEOS,nbasis,nBasisAux,natoms)=',&
            & nocc,noccEOS,nvirt,nvirtEOS,nbasis,nBasisAux,natoms
      endif
   endif

   IF(use_bg_buf)THEN
      call mem_pseudo_alloc(EVocc,nocc8)
      call mem_pseudo_alloc(EVvirt,nvirt8)
      call mem_pseudo_alloc(UoccEOST,nocc8,noccEOS8) 
      call mem_pseudo_alloc(UvirtT,nvirt8,nvirt8) 
      call mem_pseudo_alloc(ABdecomp,nbasisAux8,nbasisAux8)
   ELSE     
      call mem_alloc(EVocc,nocc,'RIMP2Cc:EVocc')
      call mem_alloc(EVvirt,nvirt,'RIMP2Cc:EVvirt')
      call mem_alloc(UoccEOST,nocc,noccEOS,'RIMP2Cc:UoccEOST') 
      call mem_alloc(UvirtT,nvirt,nvirt,'RIMP2Cc:UvirtT') 
      call mem_alloc(ABdecomp,nbasisAux,nbasisAux,'RIMP2Cc:ABdecomp')
   ENDIF

   CALL LSTIMER('DECRIMP2F12Ccoup: INIT ',TS2,TE2,LUPRI,FORCEPRINT)

   if(master) then
      ! ************************************************************************************
      !  Get arrays for transforming integrals: Cocc,Cvirt,UoccEOST,UvirtT,UvirtEOST,UoccT *
      ! ************************************************************************************
      ! CDIAGocc, CDIAGvirt:  MO coefficients for basis where Fock matrix is diagonal
      ! Uocc, Uvirt: Transform from diagonal basis to local basis (and vice versa)
      ! Note: Uocc and Uvirt have indices (local,diagonal)
      call get_MP2_integral_transformation_matrices(MyFragment,CDIAGocc,CDIAGvirt,Uocc,Uvirt,EVocc,EVvirt)
   else
      CDIAGocc = array2_init([nbasis,nocc])
      CDIAGvirt = array2_init([nbasis,nvirt])
      Uocc = array2_init([nocc,nocc])
      Uvirt = array2_init([nvirt,nvirt])
   endif

   !CDiagoccALL
   IF(use_bg_buf)THEN
      call mem_pseudo_alloc(CFtmp,ncabsAO*i8,nvirt*i8)
      call mem_pseudo_alloc(Fca_diag,ncabsMO*i8,nvirt*i8)
      call mem_pseudo_alloc(Fca_local,ncabsMO*i8,nvirt*i8)
   ELSE
      call mem_alloc(CFtmp,ncabsAO,nvirt,'RIMP2Cc:CFtmp')
      call mem_alloc(Fca_diag,ncabsMO,nvirt,'RIMP2Cc:Fca_diag')
      call mem_alloc(Fca_local,ncabsMO,nvirt,'RIMP2Cc:Fca_local')
   ENDIF

   ! *************************************************************
   ! *                    Start up MPI slaves                    *
   ! *************************************************************

#ifdef VAR_MPI

   ! Only use slave helper if there is at least one local slave available.
   if(infpar%lg_nodtot.GT.1) then
      wakeslave=.true.
      CollaborateWithSlaves=.true.
   else
      wakeslave=.false.
      CollaborateWithSlaves=.false.
   end if

   ! Master starts up slave
   StartUpSlaves: if(wakeslave .and. master) then

      bat%MaxAllowedDimAlpha = 0
      bat%MaxAllowedDimGamma = 0
      bat%virtbatch = 0
      bat%size1=0
      bat%size2=0
      bat%size3=0

      ! Sanity check
      if(.not. MyFragment%BasisInfoIsSet) then
         call lsquit('MP2_RI_EnergyContributions: &
            & Basis info for master is not set!',-1)
      end if

      call time_start_phase( PHASE_COMM )
      ! Wake up slaves to do the job: slaves awoken up with (RIMP2INAMP)
      ! and call MP2_RI_EnergyContribution_slave which calls
      ! mpi_communicate_mp2_int_and_amp and then MP2_RI_EnergyContribution.
      call ls_mpibcast(RIMP2F12Ccoup,infpar%master,infpar%lg_comm)
      ! Communicate fragment information to slaves
      first_order=.FALSE.
      call mpi_communicate_mp2_int_and_amp(MyFragment,bat,first_order,.true.)
      ncabs(1) = ncabsAO
      ncabs(2) = ncabsMO
      call ls_mpibcast(ncabs,2,infpar%master,infpar%lg_comm)
      call ls_mpibcast(MyFragment%Ccabs,ncabsAO,ncabsMO,infpar%master,infpar%lg_comm)  
      call ls_mpibcast(dopair,infpar%master,infpar%lg_comm)
      nsize = nbasis*(nocc+nvirt)+nocc*nocc+nvirt*nvirt+nocc+nvirt+10
      call LSMPI_BUFFER_GET_INCREM(incremLogIn,incremDPIn,incremIntegerIn,incremChaIn)
      call LSMPI_BUFFER_SET_INCREM(10_long,nsize,10_long,10_long)
      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call ls_mpi_buffer(CDIAGocc%val,nbasis,nocc,infpar%master)  
      call ls_mpi_buffer(CDIAGvirt%val,nbasis,nvirt,infpar%master) 
      call ls_mpi_buffer(Uocc%val,nocc,nocc,infpar%master) 
      call ls_mpi_buffer(Uvirt%val,nvirt,nvirt,infpar%master) 
      call ls_mpi_buffer(EVocc,nocc,infpar%master) 
      call ls_mpi_buffer(EVvirt,nvirt,infpar%master) 
      call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call LSMPI_BUFFER_SET_INCREM(incremLogIn,incremDPIn,incremIntegerIn,incremChaIn)

      call time_start_phase( PHASE_WORK )
   elseif(wakeslave)then
      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call ls_mpi_buffer(CDIAGocc%val,nbasis,nocc,infpar%master)  
      call ls_mpi_buffer(CDIAGvirt%val,nbasis,nvirt,infpar%master) 
      call ls_mpi_buffer(Uocc%val,nocc,nocc,infpar%master) 
      call ls_mpi_buffer(Uvirt%val,nvirt,nvirt,infpar%master) 
      call ls_mpi_buffer(EVocc,nocc,infpar%master) 
      call ls_mpi_buffer(EVvirt,nvirt,infpar%master) 
      call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
   endif StartUpSlaves
   CALL LSTIMER('DECRIMP2F12Ccoup: WakeSlaves ',TS2,TE2,LUPRI,FORCEPRINT)
   mynum = infpar%lg_mynum
   numnodes = infpar%lg_nodtot
   HSTATUS = 80
   CALL MPI_GET_PROCESSOR_NAME(HNAME,HSTATUS,IERR)
#else
   mynum = 0
   numnodes = 1
   wakeslave = .false.
   CollaborateWithSlaves = .false.
#endif
   IF(master)THEN
      Fca_local(:,1:nvirt) = Myfragment%Fcp(:,offset+nocc+1:(nocc+offset+nvirt))
   ENDIF
#ifdef VAR_MPI
   if(wakeslave) then
      call ls_mpibcast(Fca_local,ncabsMO,nvirt,infpar%master,infpar%lg_comm)
   endif
#endif

   !=================================================================
   != Step 0: Creating of dopair_occ                                =
   !=================================================================

   !=================================================================
   != Step 1: Wake up the slaves                                    =
   !=================================================================

   call mem_alloc(dopair_occ,noccEOS,noccEOS)

   if(master) then
      if(dopair) then
         call which_pairs_occ(Fragment1,Fragment2,MyFragment,dopair_occ)
      else
         dopair_occ = .TRUE.
      endif
   endif

#ifdef VAR_MPI
   if(wakeslaves) then
      call ls_mpibcast(dopair_occ,noccEOS,noccEOS,infpar%master,infpar%lg_comm)
   endif
#endif

   !Transform Local Virtual index to Diagonal/canonical index 
   !F(C,A)_diag = F(C,B)_local * Uvirt(B,A)
   M = ncabsMO    !rows of Output Matrix
   N = nvirt        !columns of Output Matrix
   K = nvirt      !summation dimension
   call DGEMM('N','N',M,N,K,1.0E0_realk,Fca_local,M,Uvirt%val,K,0.0E0_realk,Fca_diag,M)
   !Build CFtmp(ncabsAO,nvirt) = Ccabs(ncabsAO,ncabsMO)*Fca_diag(ncabsMO,nvirt)  
   M = ncabsAO    !rows of Output Matrix
   N = nvirt        !columns of Output Matrix
   K = ncabsMO      !summation dimension
   call DGEMM('N','N',M,N,K,1.0E0_realk,MyFragment%Ccabs,M,Fca_diag,K,0.0E0_realk,CFtmp,M)
   IF(use_bg_buf)THEN
      call mem_pseudo_dealloc(Fca_local)
      call mem_pseudo_dealloc(Fca_diag)
   ELSE
      call mem_dealloc(Fca_local)
      call mem_dealloc(Fca_diag)
   ENDIF

   ! Extract occupied EOS indices from rows of Uocc
   call array2_extract_EOS(Uocc,MyFragment,'O','R',tmparray2)
   !make UoccEOS(noccEOS,nocc)
   M = noccEOS   !row of Input Matrix
   N = nocc      !columns of Input Matrix
   call mat_transpose(M,N,1.0E0_realk,tmparray2%val,0.0E0_realk,UoccEOST)
   !  DO I=1,nocc
   !     DO J=1,nocc
   !        UoccEOST(I,J) = 0.0E0_realk
   !     ENDDO
   !  ENDDO
   !  DO I=1,nocc
   !     UoccEOST(I,I) = 1.0E0_realk
   !  ENDDO

   call array2_free(tmparray2)

   !UvirtT(nvirt,nvirtLocal)
   M = nvirt      !row of Input Matrix
   N = nvirt      !columns of Input Matrix
   call mat_transpose(M,N,1.0E0_realk,Uvirt%val,0.0E0_realk,UvirtT)
   !  DO I=1,nvirt
   !     DO J=1,nvirt
   !        UvirtT(I,J) = 0.0E0_realk
   !     ENDDO
   !  ENDDO
   !  DO I=1,nvirt
   !     UvirtT(I,I) = 1.0E0_realk
   !  ENDDO

   call array2_free(Uocc)
   call array2_free(Uvirt)
   CALL LSTIMER('DECRIMP2F12Ccoup: TransMats ',TS2,TE2,LUPRI,FORCEPRINT)

   !!$acc enter data copyin(EVocc,EVvirt,UoccEOST,UvirtEOST,UoccT,UvirtT)

   !Build Galpha2(nAux,nocc,nvirt) = GalphaCabs(nAUx,nocc,ncabsMO)*Fca(ncabsMO,nvirt)
   !in the diagonal basis 
   CALL LSTIMER('START ',TS2,TE2,LUPRI)
   ABdecompCreate = .TRUE.
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'C' !Cabs AO basis function on center 4
   intspec(4) = 'G' !Coulomb Operator
   intspec(5) = 'G' !Coulomb Operator     
   call Build_CalphaMO2(MyFragment%mylsitem,master,nbasis,nCabsAO,nbasisAux,LUPRI,&
      & FORCEPRINT,CollaborateWithSlaves,CDIAGocc%val,nocc,CFtmp,nvirt,&
      !       & FORCEPRINT,CollaborateWithSlaves,CDIAGocc%val,nocc,MyFragment%Ccabs,nCabsMO,&
   & mynum,numnodes,Galpha2,NBA2,ABdecomp,ABdecompCreate,intspec,use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
   ABdecompCreate = .FALSE.

   !Build Galpha(nAUx,nocc,nvirt) in the diagonal basis 

   CALL LSTIMER('START ',TS2,TE2,LUPRI)
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Cabs AO basis function on center 4
   intspec(4) = 'G' !Coulomb Operator
   intspec(5) = 'G' !Coulomb Operator     
   call Build_CalphaMO2(MyFragment%mylsitem,master,nbasis,nbasis,nbasisAux,LUPRI,&
      & FORCEPRINT,CollaborateWithSlaves,CDIAGocc%val,nocc,CDIAGvirt%val,nvirt,&
      & mynum,numnodes,Galpha,NBA,ABdecomp,ABdecompCreate,intspec,use_bg_buf,&
      & TensorTiling3C,NOMOTRANSVIRT)

   IF(use_bg_buf)THEN
      call mem_pseudo_dealloc(CFtmp)
   ELSE
      call mem_dealloc(CFtmp)
   ENDIF
   call array2_free(CDIAGvirt)
   call array2_free(CDIAGocc)

   IF(NBA.NE.NBA2)call lsquit('DEC-RI-MP2-F12 Ccoupling NBA .NE. NBA2',-1)

   !=====================================================================================
   !  Major Step : Build Coupling amplitude TCaibj(noccEOS,noccEOS,nvirt,nvirt)
   !=====================================================================================

   IF(NBA.GT.0)THEN
      !  IF(PerformLaplace)THEN

      !ELSE
      !NON LAPLACE VERSION
      nsize = nvirt*(nvirt*i8)*noccEOS*(i8*noccEOS)
      IF(use_bg_buf)THEN
         call mem_pseudo_alloc(TCiajbEOS,nsize)
         call mem_pseudo_alloc(tocc3,nsize)
         call mem_pseudo_alloc(TCijAB,nsize)
      ENDIF

      IF(.NOT.use_bg_buf)call mem_alloc(TCijAB,nsize,'RIMP2Cc:TCijAB')
      call RIMP2F12Ccoup_CijAB(Galpha,NBA,nocc,nvirt,Galpha2,EVocc,EVvirt,UoccEOST,noccEOS,TCijAB)
      !Transform first Virtual index (ILOC,JLOC,ADIAG,BDIAG) => (ILOC,JLOC,ADIAG,BLOC)
      M = noccEOS*noccEOS*nvirt  !rows of Output Matrix
      N = nvirt                  !columns of Output Matrix
      K = nvirt                  !summation dimension
      IF(.NOT.use_bg_buf)call mem_alloc(tocc3,nsize,'RIMP2Cc:tocc3')
      call DGEMM('N','N',M,N,K,1.0E0_realk,TCijAB,M,UvirtT,K,0.0E0_realk,tocc3,M)
      !Final virtual transformation 
      IF(use_bg_buf)THEN
         call mem_pseudo_dealloc(TCijAB)
      ELSE
         call mem_dealloc(TCijAB)
      ENDIF
      !Transform last Virtual index (ILOC,JLOC,ADIAG,BLOC) => (ILOC,ALOC,BLOC,JLOC)
      IF(.NOT.use_bg_buf)call mem_alloc(TCiajbEOS,nsize,'RIMP2Cc:TCiajbEOS')
      call RIMP2_calc_toccB2(nvirt,noccEOS,tocc3,UvirtT,TCiajbEOS)
      IF(use_bg_buf)Then
         call mem_pseudo_dealloc(tocc3)
      ELSE
         call mem_dealloc(tocc3)
      ENDIF
   ELSE
      nsize = nvirt*(nvirt*i8)*noccEOS*(i8*noccEOS)
      IF(use_bg_buf)Then
         call mem_pseudo_alloc(TCiajbEOS,nsize)
      ELSE
         call mem_alloc(TCiajbEOS,nsize,'RIMP2Cc:TCiajbEOSb')
      ENDIF
      call ls_dzero8(TCiajbEOS,nSize)
   ENDIF

   !=====================================================================================
   !  Major Step : Build Caibj(noccEOS,nvirt,noccEOS,nvirt)
   !=====================================================================================

   IF(NBA.GT.0)THEN
      nsize2 = nvirt*noccEOS*nvirt*noccEOS
      nsize = nba*nvirt*noccEOS
      IF(use_bg_buf)THEN
         call mem_pseudo_alloc(CiajbEOS,nsize2)
         call mem_pseudo_alloc(GalphaTMP,nsize)
         call mem_pseudo_alloc(GalphaEOS,nsize)
         call mem_pseudo_alloc(Galpha2EOS,nsize)
      ENDIF
      ! Transform Galpha(ALPHA,i,A) = Galpha(ALPHA,I,A)*UoccEOST(nocc,noccEOS)
      IF(.NOT.use_bg_buf)call mem_alloc(GalphaTMP,nsize,'RIMP2Cc:GalphaTMP')

      call RIMP2F12_Ccoup_TransOcc(Galpha,NBA,nocc,nvirt,UoccEOST,noccEOS,GalphaTMP)

      if(use_bg_buf) then
         call mem_pseudo_dealloc(Galpha)
      else
         call mem_dealloc(Galpha)
      endif

      ! Transform Galpha(ALPHA,i,a) = Galpha(ALPHA,i,A)*Uvirt(nvirt,nvirt)
      M = nba*noccEOS  !rows of Output Matrix
      N = nvirt     !columns of Output Matrix
      K = nvirt     !summation dimension
      IF(.NOT.use_bg_buf)call mem_alloc(GalphaEOS,nsize,'RIMP2Cc:GalphaEOS')
      call DGEMM('N','N',M,N,K,1.0E0_realk,GalphaTMP,M,UvirtT,K,0.0E0_realk,GalphaEOS,M)

      ! Transform Galpha2(ALPHA,i,A) = Galpha2(ALPHA,I,A)*UoccEOST(nocc,noccEOS)
      call RIMP2F12_Ccoup_TransOcc(Galpha2,NBA,nocc,nvirt,UoccEOST,noccEOS,GalphaTMP)

      if(use_bg_buf) then
         call mem_pseudo_dealloc(Galpha2)
      else
         call mem_dealloc(Galpha2)
      endif

      ! Transform Galpha2(ALPHA,i,a) = Galpha2(ALPHA,i,A)*Uvirt(nvirt,nvirt)
      M = nba*noccEOS  !rows of Output Matrix
      N = nvirt        !columns of Output Matrix
      K = nvirt        !summation dimension        
      IF(.NOT.use_bg_buf)call mem_alloc(Galpha2EOS,nsize,'RIMP2Cc:Galpha2EOS')
      call DGEMM('N','N',M,N,K,1.0E0_realk,GalphaTMP,M,UvirtT,K,0.0E0_realk,Galpha2EOS,M)
      IF(.NOT.use_bg_buf)call mem_dealloc(GalphaTMP)

      IF(.NOT.use_bg_buf)call mem_alloc(CiajbEOS,nsize2,'RIMP2Cc:CiajbEOS')
      call RIMP2F12_Ccoup_CiajbEOS(GalphaEOS,NBA,noccEOS,nvirt,Galpha2EOS,CiajbEOS)
      IF(use_bg_buf)THEN
         call mem_pseudo_dealloc(Galpha2EOS)
         call mem_pseudo_dealloc(GalphaEOS)
         call mem_pseudo_dealloc(GalphaTMP)
      ELSE
         call mem_dealloc(Galpha2EOS)
         call mem_dealloc(GalphaEOS)
      ENDIF
   ELSE
      nsize = nvirt*(nvirt*i8)*noccEOS*(i8*noccEOS)
      IF(use_bg_buf)Then
         call mem_pseudo_alloc(CiajbEOS,nsize)
      ELSE
         call mem_alloc(CiajbEOS,nsize,'RIMP2Cc:CiajbEOSf')
      ENDIF
      call ls_dzero8(CiajbEOS,nSize)
   ENDIF

#ifdef VAR_MPI
   IF(CollaborateWithSlaves) then
      call time_start_phase( PHASE_IDLE )
      call lsmpi_barrier(infpar%lg_comm)
      call time_start_phase( PHASE_COMM )
      nSize = nvirt*noccEOS*nvirt*noccEOS
      call lsmpi_reduction(TCiajbEOS,nsize,infpar%master,infpar%lg_comm)
      call lsmpi_reduction(CiajbEOS,nsize,infpar%master,infpar%lg_comm)
   ENDIF
#endif
  
   IF(master) then
      call RIMP2F12_EnergyCont(TCiajbEOS,CiajbEOS,noccEOS,nvirt,EnergyF12Ccoupling,mynum,numnodes,dopair_occ)
   endif

   call mem_dealloc(dopair_occ) 

   IF(use_bg_buf)THEN
      call mem_pseudo_dealloc(CiajbEOS)
      call mem_pseudo_dealloc(TCiajbEOS)
      call mem_pseudo_dealloc(ABdecomp) 
      call mem_pseudo_dealloc(UvirtT) 
      call mem_pseudo_dealloc(UoccEOST) 
      call mem_pseudo_dealloc(EVvirt)
      call mem_pseudo_dealloc(EVocc)
   ELSE
      call mem_dealloc(CiajbEOS)
      call mem_dealloc(TCiajbEOS)
      call mem_dealloc(ABdecomp) 
      call mem_dealloc(EVocc)
      call mem_dealloc(EVvirt)
      call mem_dealloc(UoccEOST) 
      call mem_dealloc(UvirtT) 
   ENDIF

#ifdef VAR_CUBLAS

   ! Destroy the CUBLAS context
   ! stat = cublasDestroy_v2(cublas_handle)

#endif

#ifdef VAR_MPI
   ! If slaves were not invoked
   ! then we of course skip the reduction.
   MPIcollect: if(wakeslave) then
      call time_start_phase( PHASE_IDLE )
      call lsmpi_barrier(infpar%lg_comm)
      call time_start_phase( PHASE_COMM )
      ! FLOP counting
      if(master) then
         flops=0.0E0_realk  ! we want to count only flops from slaves (these were set above)
         gpuflops = 0.0E0_realk ! we want to count only gpu flops from slaves (these were set above)
         ! Total time for all slaves (not local master itself)
         MyFragment%slavetime_work(MODEL_RIMP2)=0.0E0_realk
      end if
      call lsmpi_reduction(flops,infpar%master,infpar%lg_comm)
      call lsmpi_reduction(gpuflops,infpar%master,infpar%lg_comm)
      if(master)MyFragment%flops_slaves=flops !save flops for local slaves (not local master)
      if(master)MyFragment%gpu_flops_slaves=gpuflops !save flops for local slaves (not local master)
      ! Total time for all slaves (not local master itself)
      if(master) MyFragment%slavetime_work(MODEL_RIMP2)=0.0E0_realk
      call lsmpi_reduction(MyFragment%slavetime_work(MODEL_RIMP2),infpar%master,infpar%lg_comm)
      call time_start_phase( PHASE_WORK )
      if(.not. master) then ! SLAVE: Done with arrays and fragment
         call atomic_fragment_free(MyFragment)
      end if
      !call lsmpi_reduction(EnergyF12Ccoupling,infpar%master,infpar%lg_comm)
   end if MPIcollect

   ! Number of MPI tasks (Could change to nAuxBasis)
   MyFragment%ntasks = nAtomsAux
#endif

   if(master) then
      write(DECinfo%output,'(1X,a,g25.16)') "DEC-RI-MP2-F12 C coupling(E21_CC):  ",EnergyF12Ccoupling
      write(*,'(1X,a,g25.16)') "DEC-RI-MP2-F12 C coupling(E21_CC):  ",EnergyF12Ccoupling
   endif
   CALL LSTIMER('DECRIMP2F12Ccoup: Finalize',TS2,TE2,LUPRI,FORCEPRINT)
   call LSTIMER('DECRIMP2F12Ccoup',TS,TE,DECinfo%output,ForcePrint)
   IF(ChangedDefault)THEN
      call set_default_AOs(oldAORegular,oldAOdfAux) !revert Changes
   ENDIF
#ifdef VAR_TIME
   call time_phases_get_diff(current_wt=phase_cntrs)
   time_w = phase_cntrs( PHASE_WORK_IDX )
   time_c = phase_cntrs( PHASE_COMM_IDX )
   time_i = phase_cntrs( PHASE_IDLE_IDX )  
   write(*,'(A,g10.3,A)')"DECRIMP2F12Ccoup time WORK",time_w," seconds"
   write(*,'(A,g10.3,A)')"DECRIMP2F12Ccoup time COMM",time_c," seconds"
   write(*,'(A,g10.3,A)')"DECRIMP2F12Ccoup time IDLE",time_i," seconds"
#endif
   !  IF(PerformLaplace) call mem_dealloc(LaplaceW)

end subroutine RIMP2F12_Ccoupling_energy

subroutine RIMP2F12Ccoup_CijAB(Galpha,NBA,nocc,nvirt,Galpha2,EVocc,EVvirt,UoccEOST,noccEOS,CijAB)
   implicit none
   integer,intent(in) :: nvirt,nocc,noccEOS,NBA
   real(realk),intent(in) :: Galpha(NBA,nocc,nvirt),Galpha2(NBA,nocc,nvirt)
   real(realk),intent(in) :: EVocc(nocc),EVvirt(nvirt),UoccEOST(nocc,noccEOS)
   real(realk),intent(inout) :: CijAB(noccEOS,noccEOS,nvirt,nvirt)
   !
   integer :: IDIAG,JDIAG,ADIAG,BDIAG,ILOC,JLOC,ALPHAAUX
   real(realk) :: toccTMP(nocc),toccTMP2(nocc,noccEOS)
   real(realk) :: gmocont,deltaEPS,TMP
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(IDIAG,&
   !$OMP JDIAG,ADIAG,BDIAG,ILOC,JLOC,ALPHAAUX,toccTMP,toccTMP2,&
   !$OMP gmocont,deltaEPS,TMP) SHARED(Galpha,NBA,nocc,nvirt,&
   !$OMP &Galpha2,EVocc,EVvirt,UoccEOST,noccEOS,CijAB)
   do BDIAG=1,nvirt
      do ADIAG=1,nvirt
         do IDIAG=1,nocc
            do JDIAG=1,nocc
               gmocont = 0.0E0_realk  
               do ALPHAAUX=1,nba  
                  gmocont = gmocont + Galpha(ALPHAAUX,IDIAG,ADIAG)*Galpha2(ALPHAAUX,JDIAG,BDIAG)
               enddo
               deltaEPS = EVocc(IDIAG)+EVocc(JDIAG)-EVvirt(BDIAG)-EVvirt(ADIAG)

               toccTMP(JDIAG)=gmocont/deltaEPS                
            enddo
            do jLOC=1,noccEOS
               TMP = 0.0E0_realk
               do JDIAG=1,nocc
                  TMP = TMP + toccTMP(JDIAG)*UoccEOST(jDIAG,jLOC)
               enddo
               toccTMP2(IDIAG,JLOC) = TMP
            enddo
         enddo
         do jLOC=1,noccEOS
            do iLOC=1,noccEOS
               TMP = 0.0E0_realk
               do IDIAG=1,nocc
                  TMP = TMP + toccTMP2(IDIAG,JLOC)*UoccEOST(iDIAG,iLOC)
               enddo
               CijAB(iLOC,jLOC,ADIAG,BDIAG) = TMP
            enddo
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO
END subroutine RIMP2F12Ccoup_CijAB

subroutine GetTamp(CiajbEOS2,nocc,nvirt,EVocc,EVvirt,CiajbEOS)
   implicit none
   integer,intent(in) :: nocc,nvirt
   real(realk),intent(in) :: CiajbEOS2(nocc,nvirt,nocc,nvirt)
   real(realk),intent(in) :: EVocc(nocc),EVvirt(nvirt)
   real(realk),intent(inout) :: CiajbEOS(nocc,nvirt,nocc,nvirt)
   !
   integer :: I,A,J,B
   real(realk) :: deltaEPS
   DO B=1,nvirt
      DO J=1,nocc
         DO A=1,nvirt
            DO I=1,nocc
               deltaEPS = EVocc(I)+EVocc(J)-EVvirt(B)-EVvirt(A)
               CiajbEOS(I,A,J,B) = CiajbEOS2(I,A,J,B)/deltaEPS
            ENDDO
         ENDDO
      ENDDO
   ENDDO
end subroutine GetTamp


! Transform Galpha(ALPHA,i,A) = Galpha(ALPHA,I,A)*UoccEOST(nocc,noccEOS)
subroutine RIMP2F12_Ccoup_TransOcc(Galpha,NBA,nocc,nvirt,UoccEOST,noccEOS,GalphaTMP)
   implicit none
   integer,intent(in) :: NBA,nocc,nvirt,noccEOS
   real(realk),intent(in) ::  Galpha(NBA,nocc,nvirt)
   real(realk),intent(in) ::  UoccEOST(nocc,noccEOS)
   real(realk),intent(inout) ::  GalphaTMP(NBA,noccEOS,nvirt)
   !
   integer :: ADIAG,ILOC,ALPHA,IDIAG
   real(realk) :: TMP
   !$OMP PARALLEL DO DEFAULT(none) PRIVATE(ADIAG,&
   !$OMP ILOC,ALPHA,IDIAG,TMP) SHARED(Galpha,NBA,&
   !$OMP nocc,nvirt,UoccEOST,noccEOS,GalphaTMP)
   DO ADIAG=1,nvirt
      DO ILOC=1,noccEOS
         DO ALPHA=1,NBA
            GalphaTMP(ALPHA,ILOC,ADIAG)=0.0E0_realk
         ENDDO
      ENDDO
      DO IDIAG=1,nocc
         do ILOC=1,noccEOS
            TMP = UoccEOST(IDIAG,ILOC)
            DO ALPHA=1,NBA
               GalphaTMP(ALPHA,ILOC,ADIAG)=GalphaTMP(ALPHA,ILOC,ADIAG)+Galpha(ALPHA,IDIAG,ADIAG)*TMP
            ENDDO
         ENDDO
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
end subroutine RIMP2F12_Ccoup_TransOcc

subroutine RIMP2F12_Ccoup_CiajbEOS(GalphaEOS,NBA,noccEOS,nvirt,Galpha2EOS,CiajbEOS)
   implicit none
   integer,intent(in) :: NBA,noccEOS,nvirt
   real(realk),intent(in) :: GalphaEOS(NBA,noccEOS,nvirt)
   real(realk),intent(in) :: Galpha2EOS(NBA,noccEOS,nvirt)
   real(realk),intent(inout) :: CiajbEOS(noccEOS,nvirt,noccEOS,nvirt)
   !local variables
   integer :: A,I,B,J,ALPHA
   real(realk) :: TMP
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) PRIVATE(A,I,B,J,ALPHA,&
   !$OMP TMP) SHARED(GalphaEOS,NBA,noccEOS,nvirt,Galpha2EOS,CiajbEOS)
   DO B=1,nvirt
      DO J=1,noccEOS
         DO A=1,nvirt
            DO I=1,noccEOS
               TMP = 0.0E0_realk
               DO ALPHA=1,NBA
                  TMP = TMP + GalphaEOS(ALPHA,I,A)*Galpha2EOS(ALPHA,J,B)
               ENDDO
               CiajbEOS(I,A,J,B) = TMP
            ENDDO
         ENDDO
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
end subroutine RIMP2F12_Ccoup_CiajbEOS

subroutine RIMP2F12_EnergyCont(Tiajb,Ciajb,noccEOS,nvirt,EnergyF12Ccoupling,mynum,numnodes,dopair_occ_in)
   implicit none
   integer,intent(in) :: noccEOS,nvirt,mynum,numnodes
   real(realk),intent(in) :: Tiajb(noccEOS,nvirt,noccEOS,nvirt)
   real(realk),intent(in) :: Ciajb(noccEOS,nvirt,noccEOS,nvirt)
   real(realk),intent(inout) :: EnergyF12Ccoupling
   !local variables
   integer :: I,A,J,B
   real(realk) :: TMP,C1,C2,T
   !Dopair                                                                          
   logical,intent(in),optional :: dopair_occ_in(noccEOS,noccEOS)
   logical :: dopair_occ(noccEOS,noccEOS)
   if(present(dopair_occ_in)) then
      dopair_occ = dopair_occ_in
   else
      dopair_occ = .TRUE.
   endif

   TMP=0.0E0_realk
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(A,I,B,J,C1,C2,&
   !$OMP T) SHARED(Tiajb,Ciajb,noccEOS,nvirt,EnergyF12Ccoupling,mynum,&
   !$OMP numnodes,dopair_occ) REDUCTION(+:TMP)
   DO I=1,noccEOS
      DO J=1,noccEOS

         IF(dopair_occ(I,J)) THEN
            DO B=1,nvirt !+MYNUM,nvirt,numnodes
               DO A=1,nvirt
                  T = Tiajb(I,A,J,B) + Tiajb(J,B,I,A)
                  C1 = Ciajb(I,A,J,B) + Ciajb(J,B,I,A)
                  C2 = Ciajb(J,A,I,B) + Ciajb(I,B,J,A)
                  TMP = TMP + (7.0E0_realk*T*C1 + 1.0E0_realk*T*C2)
               ENDDO
            ENDDO
         ENDIF

      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
   EnergyF12Ccoupling = TMP/32.0E0_realk

end subroutine RIMP2F12_EnergyCont

!> \brief Reduce the number of Auxiliary basis functions
!> \author Thomas Kjaergaard
!> \date 2015
subroutine PerformAuxReduction(MyFragment)
   implicit none
   !> Atomic fragment (or pair fragment)
   type(decfrag), intent(inout) :: MyFragment
   !local variables
   type(mp2_batch_construction) :: bat
   type(array2) :: CDIAGocc, CDIAGvirt, Uocc, Uvirt
   type(array2) :: LoccEOS,LvirtEOS, tmparray2, LoccTALL,CDIAGoccTALL,UoccALL
   real(realk), pointer :: EVocc(:), EVvirt(:)
   integer :: nbasis,nocc,nvirt, noccEOS, nvirtEOS,nocctot,ncore,nCoccTmp
   integer :: alpha,gamma,beta,delta,info,mynum,numnodes,nb
   integer :: IDIAG,JDIAG,ADIAG,BDIAG,ALPHAAUX,myload,nb2,natomsAux
   integer :: ILOC,JLOC,ALOC,BLOC,M,N,K,nAtoms,nbasis2,nbasisAux
   logical :: fc,ForcePrint,master,wakeslave
   logical :: CollaborateWithSlaves,VirtTrans
   real(realk),pointer :: Calpha(:),Calpha2(:),Calpha3(:),CalphaVV(:)
   real(realk),pointer :: UoccEOS(:,:),UvirtEOS(:,:),Ctmp(:),Ctmp2(:)
   real(realk),pointer :: tocc(:),UoccEOST(:,:),UvirtT(:,:),tocc3(:)
   real(realk),pointer :: toccTMP(:,:),TMPAlphaBeta_minus_sqrt(:,:),tocc2(:)
   real(realk),pointer :: tvirtTMP(:,:),tvirt(:),UoccT(:,:),UvirtEOST(:,:)
   real(realk),pointer :: tvirt2(:),tvirt3(:),CoccEOS(:,:),tvirt2TMP(:)
   real(realk),pointer :: UoccallT(:,:),CalphaOcc(:),tocc2TMP(:)
   real(realk) :: deltaEPS,goccAIBJ,goccBIAJ,Gtmp,Ttmp,Eocc,TMP,Etmp,twmpi2
   real(realk) :: gmocont,Gtmp1,Gtmp2,Eocc2,TMP1,flops,tmpidiff,EnergyMPI(2)
   real(realk) :: tcpu, twall,tcpu1,twall1,tcpu2,twall2,tcmpi1,tcmpi2,twmpi1
   real(realk) :: Evirt,Evirt2,dummy(2),MemInGBCollected,gpuflops
   real(realk) :: maxsize
   Integer :: iAtomA,nBastLocA,startRegA,endRegA,nAuxA,startAuxA,endAuxA,lupri
   integer :: MynAtomsMPI,startA2,StartA,B,I,startB2,iAtomB,StartB,node,myOriginalRank
   Integer :: OriginalRanknbasisAuxMPI,NBA,dimocc(4),dimvirt(4)
   real(realk) :: time_i,time_c,time_w,MemoryEstimateGB
   real(realk),pointer :: ABdecomp(:,:),CDIAGoccALL(:,:)
   real(realk),pointer :: CvirtAOS(:,:),CvirtEOS(:,:),CoccTmp(:,:),CDIAGoccALLcf(:,:)
   real(realk),pointer :: TauOcc(:,:),TauVirt(:,:),Walphabeta(:)
   logical :: ABdecompCreate
   integer,pointer :: nbasisAuxMPI(:),startAuxMPI(:,:),AtomsMPI(:,:),nAtomsMPI(:),nAuxMPI(:,:)
   integer(kind=ls_mpik)  :: COUNT,IERR,request,Receiver,sender,J,COUNT2
   real(realk) :: TS,TE,TS2,TE2,TS3,TE3,CPUTIME,WALLTIMESTART,WALLTIMEEND,WTIME
   real(realk) :: tcpu_start,twall_start, tcpu_end,twall_end,MemEstimate
   real(realk) :: MemStep1,MemStep2,MemStep3,TS4,TE4,MaxMemoryUsageGB
   integer ::CurrentWait(2),nAwaitDealloc,iAwaitDealloc,oldAORegular,oldAOdfAux
   integer :: MaxVirtSize,nTiles,offsetV,offset,MinAuxBatch
   integer :: noccOut,nvirtOut,MaxOccSize,offsetO
   integer(kind=long) :: incremChaIn,incremLogIn,incremDPIn,incremIntegerIn,nsize8
   logical :: useAlphaCD5,useAlphaCD6,first_order
   logical :: use_bg_buf,useGPU,TensorTiling3C,CtmpTmpArray,NOMOTRANSVIRT
   logical,pointer :: WhichAux(:)
   integer(kind=ls_mpik)  :: request5,request6
   real(realk) :: phase_cntrs(nphases),bytes_to_alloc,MinMem,Emin,Emax
   integer(kind=long) :: nSize,nsize1,nsize2,nsize3,nbasisAux8
   integer(kind=long) :: nocc8,nvirt8,noccEOS8,nbasis8,nvirtEOS8,nocctot8
   integer(kind=long) :: SaveMaxMemoryUsage
   character :: intspec(5)
   TYPE(MoleculeInfo),pointer :: molecule1,molecule2,molecule3,molecule4
   integer :: nImportantAux,offsetO2,offsetO3,offsetO4,l,PairW
   integer,pointer :: EalphaIndex(:)
   !Laplace values
   integer,parameter :: nLaplace=4
   real(realk),pointer :: Ealpha(:)
   real(realk),pointer :: LaplaceAmp(:)   
   real(realk),pointer :: LaplaceW(:)  
   ! cublas stuff
   type(c_ptr), target :: handle_cptr
   type(c_ptr) :: cublas_handle
   integer*4 :: stat
   !> async handle
#ifdef VAR_OPENACC
   integer(kind=acc_handle_kind) :: async_id
   real(realk) :: nDataTransfer,nGpuFLOPS,DataRatio
#ifdef VAR_PGI
   type(c_ptr), external         :: acc_get_cuda_stream
#endif
#ifdef VAR_PGF90
   integer*4, external :: acc_set_cuda_stream
#endif
   integer(c_size_t) :: total_gpu,free_gpu ! total and free gpu mem in bytes
#else
   !NOT VAR_OPENACC
   integer :: async_id
#endif
   call time_start_phase(PHASE_WORK)

#ifdef VAR_OPENACC
   async_id = acc_async_sync
   useGPU=.TRUE.
#else
   async_id = 0
   useGPU=.FALSE.
#endif
#ifdef VAR_CUBLAS
   ! initialize the CUBLAS context
   stat = cublasCreate_v2(cublas_handle)
   handle_cptr = acc_get_cuda_stream(acc_async_sync)
   stat = cublasSetStream_v2 ( cublas_handle, handle_cptr )
#endif

#ifdef VAR_OPENACC
   call get_device_mem(total_gpu,free_gpu)
#endif

   ! If MPI is not used, consider the single node to be "master"
   master=.true.
#ifdef VAR_MPI
   master= (infpar%lg_mynum == infpar%master)
   IF(.NOT.master) LUPRI = 6 !standard Output
#endif
   call LSTIMER('START',TS,TE,DECinfo%output)
   ForcePrint = .FALSE.

   !==================================================================
   ! Background memory buffering 
   !==================================================================
   use_bg_buf = .FALSE.
#ifdef VAR_MPI
   IF(DECinfo%use_bg_buffer) use_bg_buf = mem_is_background_buf_init()
#endif

   LUPRI = DECinfo%output

   myload = 0
   NOMOTRANSVIRT = .FALSE.
   TensorTiling3C = .FALSE.
   ! Initialize stuff
   natoms = MyFragment%natoms
   nbasis = MyFragment%nbasis
   nocc = MyFragment%noccAOS        ! occupied AOS (only valence for frozen core)
   nvirt = MyFragment%nvirtAOS     ! virtual AOS
   noccEOS = MyFragment%noccEOS     ! occupied EOS
   nvirtEOS = MyFragment%nvirtEOS  ! virtual EOS
   nocctot = MyFragment%nocctot     ! total occ: core+valence (identical to nocc without frozen core)
   ncore = MyFragment%ncore         ! number of core orbitals
   call determine_maxBatchOrbitalsize(DECinfo%output,MyFragment%mylsitem%SETTING,MinAuxBatch,'D')
   offset = 0 
   nocc8 = nocc
   nvirt8 = nvirt
   noccEOS8 = noccEOS
   nbasis8 = nbasis
   nvirtEOS8 = nvirtEOS
   nocctot8 = nocctot

   ! For frozen core energy calculation, we never need core orbitals
   ! (but we do if first order integrals are required)
   if(DECinfo%frozencore) nocctot = nocc
   fc =.false.
   first_order = .FALSE.
   VirtTrans = .FALSE.

   call getMolecularDimensions(MyFragment%mylsitem%SETTING%MOLECULE(1)%p,nAtomsAux,nBasis2,nBasisAux)
   if(natoms.NE.natomsAux)call lsquit('Error in RIMP2 natoms dim mismatch',-1)

   natomsaux = 0
   nbasis2 = 0

   nbasisAux8 = nbasisAux
   IF(nBasisAux.EQ.0)THEN
      WRITE(DECinfo%output,'(1X,A)')'AuxRed: Warning no Aux basis have been chosen for RIMP2'
      call lsquit('AuxRed: Warning no Aux basis have been chosen for RIMP2',-1)
   ENDIF

#ifdef VAR_OPENACC
   !Deactivate GPU if # FLOP on GPU is smaller than data transfer time
!   nDataTransfer = nocctot8*nvirt8*nbasisAux8/numnodes + &
!        & noccEOS8*noccEOS8*nvirt8*nvirt8
!   IF(PerformLaplace)THEN
!      nGpuFLOPS = 2.0E0_realk*(noccEOS8*nocc8*nvirt8*nbasisAux8/numnodes +&
!           &      noccEOS8*nvirt8*nvirt8*nbasisAux8/numnodes+&
!           &      noccEOS8*noccEOS8*nvirt8*nvirt8*nbasisAux8/numnodes)
!   ENDIF
!   DataRatio = DECinfo%RIMP2_GPUDataRatio 
   IF(DECinfo%RIMP2_DoNotUseGPU) UseGPU = .FALSE.
!   IF(nGpuFLOPS.LT.DataRatio*nDataTransfer) UseGPU = .FALSE.
!   !Memory Requirements in bytes 
   IF(DECinfo%PL>1)THEN
      WRITE(DECinfo%output,'(4X,A,L1)')'AuxRed:GPU code activated     : ',UseGPU
!      WRITE(DECinfo%output,'(4X,A,F20.2)')'AuxRed:Estimated (Giga) GPU FLOPS    : ',nGpuFLOPS*1.0E-9_realk
!      WRITE(DECinfo%output,'(4X,A,F20.2,A)')'AuxRed:Estimated Data Transfer: ',nDataTransfer*8.0E-9_realk,' GB'
!      WRITE(DECinfo%output,'(4X,A,F20.8)')'AuxRed:Ratio                  : ',nGpuFLOPS/nDataTransfer
   ENDIF
#endif


   IF(use_bg_buf)THEN
      call mem_pseudo_alloc(TauVirt,nvirt8,nLaplace*i8)
      call mem_pseudo_alloc(TauOcc,nocc8,nLaplace*i8)
      call mem_pseudo_alloc(EVocc,nocc8)
      call mem_pseudo_alloc(EVvirt,nvirt8)
      call mem_pseudo_alloc(LaplaceAmp,i8*nLaplace)
      call mem_pseudo_alloc(LaplaceW,i8*nLaplace)
      call mem_pseudo_alloc(UoccEOST,nocc8,noccEOS8) 
      call mem_pseudo_alloc(UvirtT,nvirt8,nvirt8) 
      call mem_pseudo_alloc(UvirtEOST,nvirt8,nvirtEOS8)
      call mem_pseudo_alloc(UoccT,nocc8,nocc8) 
      call mem_pseudo_alloc(ABdecomp,nbasisAux8,nbasisAux8)
   ELSE     
      call mem_alloc(TauVirt,nvirt,nLaplace,'AuxRed:TauVirt')
      call mem_alloc(TauOcc,nocc,nLaplace,'AuxRed:TauOcc')
      call mem_alloc(EVocc,nocc,'AuxRed:EVocc')
      call mem_alloc(EVvirt,nvirt,'AuxRed:EVvirt')
      call mem_alloc(LaplaceAmp,nLaplace,'AuxRed:LaplaceAmp')
      call mem_alloc(LaplaceW,nLaplace,'AuxRed:LaplaceW')
      call mem_alloc(UoccEOST,nocc,noccEOS,'AuxRed:UoccEOST') 
      call mem_alloc(UvirtT,nvirt,nvirt,'AuxRed:UvirtT') 
      call mem_alloc(UvirtEOST,nvirt,nvirtEOS,'AuxRed:UvirtEOST') 
      call mem_alloc(UoccT,nocc,nocc,'AuxRed:UoccT') 
      call mem_alloc(ABdecomp,nbasisAux,nbasisAux,'AuxRed:ABdecomp')
   ENDIF

   noccOut = noccEOS
   dimocc = [nvirt,noccOut,nvirt,noccOut]   ! Output order

   if(master) then
      ! *************************************
      ! Get arrays for transforming integrals: Cocc,Cvirt,UoccEOST,UvirtT,UvirtEOST,UoccT
      ! *************************************
      ! CDIAGocc, CDIAGvirt:  MO coefficients for basis where Fock matrix is diagonal
      ! Uocc, Uvirt: Transform from diagonal basis to local basis (and vice versa)
      ! Note: Uocc and Uvirt have indices (local,diagonal)
      
      call get_MP2_integral_transformation_matrices(MyFragment,CDIAGocc, CDIAGvirt, Uocc, Uvirt, &
           & EVocc, EVvirt)
   else
      !allocate space
      CDIAGocc = array2_init([nbasis,nocc])
      CDIAGvirt = array2_init([nbasis,nvirt])
      Uocc = array2_init([nocc,nocc])
      Uvirt = array2_init([nvirt,nvirt])
   endif

   if(master) then
      !   IF(.NOT.DECinfo%minimaxLaplace)THEN
      !      nepsLaplace = nocc+nvirt
      !      call mem_alloc(epsLaplace,nepsLaplace)
      !      DO I=1,nocc
      !         epsLaplace(I)=EVocc(I)
      !      ENDDO
      !      DO I=1,nvirt
      !         epsLaplace(nocc+I)=EVvirt(I)
      !      ENDDO
      !      LaplaceOpt = 2
      !      call get_laplace_quadrature_points(nepsLaplace,epsLaplace,&
      !           & nLaplace,nocc,nvirt,LaplaceW,LaplaceAmp,LaplaceOpt)
      !      call mem_dealloc(epsLaplace)
      !   ELSE
      Emin = 2.0E0_realk*(EVvirt(1) - EVocc(nocc))
      Emax = 2.0E0_realk*(MAXVAL(EVvirt) - MINVAL(EVocc))
      call get_minimax_fixed_laplace_quadrature_points(Emin,Emax,&
           & nLaplace,LaplaceW,LaplaceAmp)
      !   ENDIF
   endif

   ! *************************************************************
   ! *                    Start up MPI slaves                    *
   ! *************************************************************

#ifdef VAR_MPI

   ! Only use slave helper if there is at least one local slave available.
   if(infpar%lg_nodtot.GT.1) then
      wakeslave=.true.
      CollaborateWithSlaves=.true.
   else
      wakeslave=.false.
      CollaborateWithSlaves=.false.
   end if

   ! Master starts up slave
   StartUpSlaves: if(wakeslave .and. master) then

      bat%MaxAllowedDimAlpha = 0
      bat%MaxAllowedDimGamma = 0
      bat%virtbatch = 0
      bat%size1=0
      bat%size2=0
      bat%size3=0

      ! Sanity check
      if(.not. MyFragment%BasisInfoIsSet) then
         call lsquit('MP2_RI_EnergyContributions: &
            & Basis info for master is not set!',-1)
      end if

      call time_start_phase( PHASE_COMM )
      ! Wake up slaves to do the job: slaves awoken up with (RIMP2INAMP)
      ! and call MP2_RI_EnergyContribution_slave which calls
      ! mpi_communicate_mp2_int_and_amp and then MP2_RI_EnergyContribution.
      call ls_mpibcast(RIMP2INAMPAR,infpar%master,infpar%lg_comm)
      ! Communicate fragment information to slaves
      call mpi_communicate_MyFragment(MyFragment)

      nsize8 = nbasis*(nocc*i8+nvirt*i8)+nocc*nocc*i8+nvirt*nvirt*i8+nocc+nvirt+2*nLaplace
      call LSMPI_BUFFER_GET_INCREM(incremLogIn,incremDPIn,incremIntegerIn,incremChaIn)
      call LSMPI_BUFFER_SET_INCREM(10_long,nsize8,10_long,10_long)
      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call ls_mpi_buffer(CDIAGocc%val,nbasis,nocc,infpar%master)  
      call ls_mpi_buffer(CDIAGvirt%val,nbasis,nvirt,infpar%master) 
      call ls_mpi_buffer(Uocc%val,nocc,nocc,infpar%master) 
      call ls_mpi_buffer(Uvirt%val,nvirt,nvirt,infpar%master) 
      call ls_mpi_buffer(EVocc,nocc,infpar%master) 
      call ls_mpi_buffer(EVvirt,nvirt,infpar%master) 
      call ls_mpi_buffer(LaplaceAmp,nLaplace,infpar%master) 
      call ls_mpi_buffer(LaplaceW,nLaplace,infpar%master) 
      call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call LSMPI_BUFFER_SET_INCREM(incremLogIn,incremDPIn,incremIntegerIn,incremChaIn)
      call time_start_phase( PHASE_WORK )
   elseif(wakeslave)then
      call time_start_phase( PHASE_COMM )
      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call ls_mpi_buffer(CDIAGocc%val,nbasis,nocc,infpar%master)  
      call ls_mpi_buffer(CDIAGvirt%val,nbasis,nvirt,infpar%master) 
      call ls_mpi_buffer(Uocc%val,nocc,nocc,infpar%master) 
      call ls_mpi_buffer(Uvirt%val,nvirt,nvirt,infpar%master) 
      call ls_mpi_buffer(EVocc,nocc,infpar%master) 
      call ls_mpi_buffer(EVvirt,nvirt,infpar%master) 
      call ls_mpi_buffer(LaplaceAmp,nLaplace,infpar%master) 
      call ls_mpi_buffer(LaplaceW,nLaplace,infpar%master) 
      call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call time_start_phase( PHASE_WORK )
   endif StartUpSlaves
   mynum = infpar%lg_mynum
   numnodes = infpar%lg_nodtot
#else
   mynum = 0
   numnodes = 1
   wakeslave = .false.
   CollaborateWithSlaves = .false.
#endif

   !  tau(a,l) = exp(epsilon_A*amp_l)   !l is the laplace points
   call BuildTauVirt(TauVirt,nvirt,nLaplace,EVvirt,LaplaceAmp)
   !  tau(i,l) = exp(-epsilon_I*amp_l)   !l is the laplace points
   call BuildTauOcc(TauOcc,nocc,nLaplace,EVOcc,LaplaceAmp)

   ! Extract occupied EOS indices from rows of Uocc
   call array2_extract_EOS(Uocc,MyFragment,'O','R',tmparray2)
   !make UoccEOS(noccEOS,nocc)
   M = noccEOS   !row of Input Matrix
   N = nocc      !columns of Input Matrix
   call mat_transpose(M,N,1.0E0_realk,tmparray2%val,0.0E0_realk,UoccEOST)
   call array2_free(tmparray2)

   M = nvirt      !row of Input Matrix
   N = nvirt      !columns of Input Matrix
   call mat_transpose(M,N,1.0E0_realk,Uvirt%val,0.0E0_realk,UvirtT)

   ! Extract virtual EOS indices from rows of Uvirt
   call array2_extract_EOS(Uvirt,MyFragment,'V','R',tmparray2)
   call array2_free(Uvirt)
   M = nvirtEOS   !row of Input Matrix
   N = nvirt      !columns of Input Matrix
   call mat_transpose(M,N,1.0E0_realk,tmparray2%val,0.0E0_realk,UvirtEOST)
   call array2_free(tmparray2)

   M = nocc      !row of Input Matrix
   N = nocc      !columns of Input Matrix
   call mat_transpose(M,N,1.0E0_realk,Uocc%val,0.0E0_realk,UoccT)
   call array2_free(Uocc)

   !$acc enter data copyin(TauOcc,TauVirt,UoccEOST,UvirtT,UoccT,UvirtEOST) if(UseGPU) 

   ABdecompCreate = .TRUE.

   IF(numnodes.GT.nbasisAux)call lsquit('AuxRed: numnodes.GT.nbasisAux',-1)

   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator     
   call Build_CalphaMO2(MyFragment%mylsitem,master,nbasis,nbasis,nbasisAux,LUPRI,&
        & FORCEPRINT,CollaborateWithSlaves,CDIAGvirt%val,nvirt,CDIAGocc%val,nocc,&
        & mynum,numnodes,Calpha,NBA,ABdecomp,ABdecompCreate,intspec,use_bg_buf,&
        & TensorTiling3C,NOMOTRANSVIRT)
   call array2_free(CDIAGocc)
   call array2_free(CDIAGvirt)

   !At this point we have the Calpha in the diagonal basis 
   nvirtOut = nvirtEOS
   IF(NBA.GT.0)THEN
      IF(.NOT.DECinfo%OnlyVirtPart)THEN
         ! Occupied Partitioning Version:
         nsize2 = noccOut*(nvirt*i8)*NBA*nLaplace
         IF(use_bg_buf)THEN
            call mem_pseudo_alloc(Ctmp2,nsize2)
         ELSE
            call mem_alloc(Ctmp2,nsize2,'AuxRed:Ctmp')
         ENDIF
         ! Ctmp2(alpha,a,i,l) = TauVirt(A,l)*TauOcc(I,l)*C(alpha,A,I)*U(I,i)*U(A,a)
         !Copies Calpha to GPU and creates Ctmp2 on GPU
         call BuildLTRIMP2OccModifiedFitCoeff(NBA,noccOut,nvirt,nvirt8,nLaplace,Ctmp2,use_bg_buf,UseGPU,&
              & nocc,nocc8,Calpha,TauOcc,UoccT,UoccEOST,TauVirt,UvirtT,VirtTrans,async_id,cublas_handle)
         nsize = nba*nvirt*noccOut
         IF(use_bg_buf)THEN
            call mem_pseudo_alloc(Calpha3,nsize)
         ELSE
            call mem_alloc(Calpha3,nsize,'AuxRed:Ctmp')
         ENDIF
         ! Calpha3(alpha,a,i,l) = C(alpha,A,I)*U(I,i)*U(A,a)
         !Creates Calpha3 on GPU
         call BuildRIMP2OccFitCoeff(NBA,noccOut,nvirt,Calpha3,use_bg_buf,&
              & UseGPU,nocc,Calpha,UoccEOST,UvirtT,VirtTrans,async_id,cublas_handle)
         !Construct W(alpha,beta,l) = Ctmp2(alpha,a,i,l)*Calpha3(beta,a,i)
         nsize = nbasisAux*nbasisAux*nLaplace
         call mem_alloc(Walphabeta,nsize,'AuxRed:W1')
         ! W(alpha,beta,l) = Ctmp2(alpha,a,i,l)*Calpha3(beta,a,i)
         !Warning for MPI this is not a simple DGEMM loop because Ctmp2 and Calpha3 only holds part of nbasisAux
         PairW = 0 !correspond to atomic fragment
         !FIXME build Ealpha and do reduction on that. 
         call ConstructWalphabetaAuxRed(Walphabeta,nbasisAux,nLaplace,nvirt,noccOut,&
              & Ctmp2,Calpha3,mynum,numnodes,CollaborateWithSlaves,NBA,use_bg_buf,&
              & UseGPU,async_id,cublas_handle,PairW,TensorTiling3C)
         !$acc exit data delete(Calpha3,Ctmp2) if(UseGPU)
         IF(use_bg_buf)THEN
            call mem_pseudo_dealloc(Calpha3)
            call mem_pseudo_dealloc(Ctmp2)
         ELSE
            call mem_dealloc(Calpha3)
            call mem_dealloc(Ctmp2)
         ENDIF
         
         nSize = nbasisAux*nbasisAux*nLaplace
#ifdef VAR_MPI
         call time_start_phase( PHASE_IDLE )
         call lsmpi_barrier(infpar%lg_comm)
         call time_start_phase( PHASE_COMM )
         call lsmpi_reduction(Walphabeta,nsize,infpar%master,infpar%lg_comm)
         call time_start_phase( PHASE_WORK )
#endif
         !all Reduce (or reduction and then only by master)
         
         ! Coulomb energy = W(alpha,beta,l)*W(alpha,beta,l)
         IF(master)THEN
            !Construct E(alpha,beta) = W(alpha,beta,l)*W(alpha,beta,l)*w_l(l)
            !use ABdecomp as tmp variables for E(alpha,beta)
            nsize = nbasisAux*nbasisAux
            call ls_dzero8(ABdecomp,nsize)
            call ConstructEalphabetaAuxRed(ABdecomp,Walphabeta,nbasisAux,nLaplace,LaplaceW)
         ENDIF
      ELSE
         !$acc enter data copyin(Calpha) if(UseGPU) 
         call ls_dzero8(ABdecomp,nsize)
      ENDIF

      !Virtual Partitioning Version
      IF(.NOT.DECinfo%OnlyOccPart)THEN
         nsize1 = nvirtOut*(nocc*i8)*NBA*nLaplace
         IF(use_bg_buf)THEN
            call mem_pseudo_alloc(Ctmp2,nsize1)
         ELSE
            call mem_alloc(Ctmp2,nsize1,'AuxRed:Ctmp2D')
         ENDIF
         !Ctmp2(alpha,a,i,l) = TauOcc(I,l)*TauVirt(A,l)*Calpha(alpha,A,I)*UvirtEOST(A,a)*U(I,i)
         !Copies creates Ctmp2 on GPU
         call BuildLTRIMP2VirtModifiedFitCoeff(NBA,nocc,nvirtOut,nvirt8,nLaplace,Ctmp2,use_bg_buf,&
              & UseGPU,nvirt,nocc8,Calpha,TauOcc,UoccT,TauVirt,UvirtT,UvirtEOST,async_id,cublas_handle)

         nsize = nba*nvirtOut*nocc
         IF(use_bg_buf)THEN
            call mem_pseudo_alloc(Calpha3,nsize)
         ELSE
            call mem_alloc(Calpha3,nsize,'AuxRed:Calha3D')
         ENDIF
         !Copies creates Calpha3 on GPU
         call BuildRIMP2VirtFitCoeff(NBA,nvirt,nvirtOut,Calpha3,use_bg_buf,&
              & UseGPU,nocc,Calpha,UoccT,UvirtEOST,async_id,cublas_handle)
         !!!$acc exit data delete(Calpha) if(UseGPU) already delted inside BuildRIMP2VirtFitCoeff

         !Construct W(alpha,beta,l) = Ctmp2(alpha,a,i,l)*Calpha3(beta,a,i)
         !nsize = nbasisAux*nbasisAux*nLaplace
         !Warning for MPI this is not a simple DGEMM loop because Ctmp2 and Calpha3 
         !only holds part of nbasisAux
         PairW = 0 !correspond to atomic fragment        
         call ConstructWalphabetaAuxRed(Walphabeta,nbasisAux,nLaplace,nvirtOut,nocc,&
              & Ctmp2,Calpha3,mynum,numnodes,CollaborateWithSlaves,NBA,use_bg_buf,&
              & UseGPU,async_id,cublas_handle,PairW,TensorTiling3C)
         !$acc exit data delete(Calpha3,Ctmp2) if(UseGPU)
         IF(use_bg_buf)THEN
            call mem_pseudo_dealloc(Calpha3)
            call mem_pseudo_dealloc(Ctmp2)
         ELSE
            call mem_dealloc(Calpha3)
            call mem_dealloc(Ctmp2)
         ENDIF
         
         nSize = nbasisAux*nbasisAux*nLaplace
#ifdef VAR_MPI
         call time_start_phase( PHASE_IDLE )
         call lsmpi_barrier(infpar%lg_comm)
         call time_start_phase( PHASE_COMM )
         call lsmpi_reduction(Walphabeta,nsize,infpar%master,infpar%lg_comm)
         call time_start_phase( PHASE_WORK )
#endif
         !all Reduce (or reduction and then only by master)

         IF(master)THEN
            !Making sum of Occ and Virt Partitioning E(alpha,beta) 
            !Add to E(alpha,beta) = E(alpha,beta) + W(alpha,beta,l)*W(alpha,beta,l)
            !using  ABdecomp as tmp variables for E(alpha,beta)
            call ConstructEalphabetaAuxRed(ABdecomp,Walphabeta,nbasisAux,nLaplace,LaplaceW)
         ENDIF
      ELSE
         !$acc exit data delete(Calpha) if(UseGPU)
      ENDIF

      IF(master)THEN
         !Build E(alpha) = E(alpha,alpha) + sum_{beta \neq alpha} E(alpha,beta)
         call mem_alloc(Ealpha,nbasisAux,'AuxRed:Ealpha')
         call ConstructEalphaAuxRed(Ealpha,ABdecomp,nbasisAux)
         
         !Sort E(alpha) according to size
         call mem_alloc(EalphaIndex,nbasisAux,'AuxRed:EalphaIndex')
         do i=1,nbasisAux
            EalphaIndex(i) = i 
         enddo
         call real_inv_sort_with_tracking(Ealpha,EalphaIndex,nbasisAux)

         call FindnImportantAux(EalphaIndex,Ealpha,nbasisAux,nImportantAux)

         call mem_dealloc(Ealpha)

         IF(.NOT.associated(MyFragment%auxbasis_idx))THEN
            print*,'AuxRed: MyFragment%auxbasis_idx not associated'
            call lsquit('AuxRed: MyFragment%auxbasis_idx not associated',-1)
         ENDIF
         
         !Add Auxiliary functions to ensure complete shells 
         call AddAuxToCompleteShells(MyFragment%mylsitem,&
              & MyFragment%auxbasis_idx,nImportantAux,EalphaIndex,nbasisAux)

         do i=1,nImportantAux
            EalphaIndex(i) = MyFragment%auxbasis_idx(EalphaIndex(i))         
         enddo
         
         call mem_dealloc(MyFragment%auxbasis_idx)
         call mem_alloc(MyFragment%auxbasis_idx,nImportantAux)
         do i=1,nImportantAux
            MyFragment%auxbasis_idx(i) = EalphaIndex(i)
         end do
         
         MyFragment%nauxbasis = nImportantAux
         call mem_dealloc(EalphaIndex)
      ENDIF
      call mem_dealloc(Walphabeta)
   ENDIF

   !$acc exit data delete(TauOcc,TauVirt,UoccEOST,UvirtT,UoccT,UvirtEOST) if(UseGPU) 

   IF(use_bg_buf)THEN
      call mem_pseudo_dealloc(Calpha)
      call mem_pseudo_dealloc(ABdecomp) 
      call mem_pseudo_dealloc(UoccT) 
      call mem_pseudo_dealloc(UvirtEOST)
      call mem_pseudo_dealloc(UvirtT) 
      call mem_pseudo_dealloc(UoccEOST) 
      call mem_pseudo_dealloc(LaplaceW)
      call mem_pseudo_dealloc(LaplaceAmp)
      call mem_pseudo_dealloc(EVvirt)
      call mem_pseudo_dealloc(EVocc)
      call mem_pseudo_dealloc(TauOcc)
      call mem_pseudo_dealloc(TauVirt)
   ELSE
      call mem_dealloc(Calpha)
      call mem_dealloc(ABdecomp) 
      call mem_dealloc(TauVirt)
      call mem_dealloc(TauOcc)
      call mem_dealloc(EVocc)
      call mem_dealloc(EVvirt)
      call mem_dealloc(LaplaceAmp)
      call mem_dealloc(LaplaceW)
      call mem_dealloc(UoccEOST) 
      call mem_dealloc(UvirtT) 
      call mem_dealloc(UvirtEOST)
      call mem_dealloc(UoccT) 
   ENDIF

   call LSTIMER('AuxReduction ',TS,TE,DECinfo%output)

end subroutine PerformAuxReduction

!> \brief Construct the Laplace transformed (or modified) EOS occupied fitting coeff
!> 
!> Occupied Partitioning Version:
!> Ctmp(alpha,A,i,l) = TauOcc(I,l)*C(alpha,A,I)*U(I,i)
!> Ctmp2(alpha,a,i,l) = TauVirt(A,l)*Ctmp(alpha,A,i,l)*U(A,a)
!> 
!> \author Thomas Kjaergaard
!> \date 2016
subroutine BuildLTRIMP2OccModifiedFitCoeff(NBA,noccOut,nvirt,nvirt8,nLaplace,Ctmp2,use_bg_buf,&
     & UseGPU,nocc,nocc8,Calpha,TauOcc,UoccT,UoccEOST,TauVirt,UvirtT,VirtTrans,async_id,cublas_handle)
  implicit none
  integer,intent(in) :: NBA,noccOut,nvirt,nLaplace,nocc
  integer(kind=8),intent(in) :: nvirt8,nocc8
  real(realk),intent(in) :: Calpha(NBA*nvirt8*nocc) 
  real(realk),intent(inout) :: Ctmp2(NBA*nvirt8*noccOut*nLaplace) 
  logical,intent(in) :: use_bg_buf,UseGPU,VirtTrans
  real(realk),intent(in) :: TauOcc(nocc,nLaplace)
  real(realk),intent(in) :: TauVirt(nvirt,nLaplace)
  real(realk),intent(in) :: UvirtT(nvirt,nvirt)
  real(realk),intent(in) :: UoccT(nocc,nocc),UoccEOST(nocc,noccOut)
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  !local variables 
  integer(kind=8) :: nsize1,nsize2
  real(realk),pointer :: TauOccU(:),TauVirtU(:),Ctmp(:)
  integer :: l,offsetO3,offsetO4,M,N,K,offsetO,offsetO2,I,offsetOA,offsetOA2,ADIAG
  !FIXME can use Calpha3 as tmp array for Ctmp
  nsize1 = noccOut*nvirt8*NBA*nLaplace
  nsize2 = noccOut*nvirt8*NBA*nLaplace
  IF(use_bg_buf)THEN
     call mem_pseudo_alloc(Ctmp,nsize2)
     call mem_pseudo_alloc(TauVirtU,nvirt8*nvirt8)
     call mem_pseudo_alloc(TauOccU,nocc8*noccOut*i8)
  ELSE
     call mem_alloc(Ctmp,nsize2,'AuxRed:Ctmp')
     call mem_alloc(TauVirtU,nvirt*nvirt,'TauVirtU1')         
     call mem_alloc(TauOccU,nocc*noccOut,'TauOccU')                  
  ENDIF
  !$acc enter data create(Ctmp,Ctmp2,TauVirtU,TauOccU) copyin(Calpha) if(UseGPU)
  do l=1,nLaplace
     !Transformation of Occupied diagonal to EOS
     !A. TauOccU(I,i) = TauOcc(I,l)*UoccEOST(I,i)
     if (DECinfo%DECNP) then
        !A. TauOccU(I,i) = TauOcc(I,l)*UoccT(I,i)
        call BuildTauU(nocc,noccOut,nLaplace,TauOccU,TauOcc,UoccT,l,UseGPU)
     else
        !A. TauOccU(I,i) = TauOcc(I,l)*UoccEOST(I,i)
        call BuildTauU(nocc,noccOut,nLaplace,TauOccU,TauOcc,UoccEOST,l,UseGPU)
     endif
     !B. Ctmp(alpha,A,i,l) = Calpha(alpha,A,I)*TauOccU(I,i)
     offsetO3 = 1 + (l-1)*NBA*nvirt*noccOut
     offsetO4 = l*NBA*nvirt*noccOut
     M = NBA*nvirt !rows of Output Matrix
     N = noccOut   !columns of Output Matrix
     K = nocc      !summation dimension
     IF(UseGPU)THEN
        call LS_DGEMM_ACC('N','N',M,N,K,1.0E0_8,Calpha,M,&
             & TauOccU,K,0.0E0_8,Ctmp(offsetO3:offsetO4),M,&
             & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
             & async_id,cublas_handle)
     ELSE
        call DGEMM('N','N',M,N,K,1.0E0_realk,Calpha,M,TauOccU,K,0.0E0_realk,Ctmp(offsetO3),M)
     ENDIF
     !Transformation of Virtual diagonal to AOS

     IF(VirtTrans)THEN
        !A. TauVirtU(A,a) = TauVirt(A,l)*UvirtT(A,a)
        call BuildTauU(nvirt,nvirt,nLaplace,TauVirtU,TauVirt,UvirtT,l,UseGPU)
        !B. Ctmp2(alpha,a,i,l) = Ctmp(alpha,A,i,l)*TauVirtU(A,a)
        do I=1,noccOut
           offsetO = 1 + (I-1)*NBA*nvirt + (l-1)*NBA*nvirt*noccOut
           M = NBA           !rows of Output Matrix
           N = nvirt         !columns of Output Matrix
           K = nvirt         !summation dimension
           IF(UseGPU)THEN
              offsetO2 = I*NBA*nvirt + (l-1)*NBA*nvirt*noccOut
              call LS_DGEMM_ACC('N','N',M,N,K,1.0E0_8,Ctmp(offsetO:offsetO2),M,TauVirtU,K,&
                   & 0.0E0_8,Ctmp2(offsetO:offsetO2),M,&
                   & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                   & async_id,cublas_handle)
           ELSE
              call DGEMM('N','N',M,N,K,1.0E0_realk,Ctmp(offsetO),M,TauVirtU,K,0.0E0_realk,&
                   & Ctmp2(offsetO),M)
           ENDIF
        enddo
     ELSE
        !B. Ctmp2(alpha,A,i,l) = Ctmp(alpha,A,i,l)*TauVirt(A,l)        
        do I=1,noccOut
           offsetO = 1 + (I-1)*NBA*nvirt + (l-1)*NBA*nvirt*noccOut
           IF(UseGPU)THEN
              offsetO2 = I*NBA*nvirt + (l-1)*NBA*nvirt*noccOut
              call LS_DCOPY_ACC(NBA*nvirt,Ctmp(offsetO:offsetO2),1,&
                   & Ctmp2(offsetO:offsetO2),1,async_id,cublas_handle) 
           ELSE
              call DCOPY(NBA*nvirt,Ctmp(offsetO),1,Ctmp2(offsetO),1) 
           ENDIF
           do ADIAG=1,nvirt
              offsetOA=(ADIAG-1)*NBA+offsetO
              IF(UseGPU)THEN
                 offsetOA2=offsetOA+NBA-1
                 call LS_DSCAL_ACC(NBA,TauVirt(ADIAG,l),&
                      & Ctmp2(offsetOA:offsetOA2),1,async_id,cublas_handle) 
              ELSE
                 call DSCAL(NBA,TauVirt(ADIAG,l),Ctmp2(offsetOA),1) 
              ENDIF
           enddo
        enddo
     ENDIF
  enddo
  !$acc exit data delete(TauVirtU,TauOccU,Ctmp) if(UseGPU)
  IF(use_bg_buf)THEN
     call mem_pseudo_dealloc(TauOccU)
     call mem_pseudo_dealloc(TauVirtU)
     call mem_pseudo_dealloc(Ctmp)
  ELSE
     call mem_dealloc(TauOccU)         
     call mem_dealloc(TauVirtU)         
     call mem_dealloc(Ctmp)
  ENDIF

end subroutine BuildLTRIMP2OccModifiedFitCoeff

!> \brief Construct the Laplace transformed (or modified) EOS occupied fitting coeff
!> 
!> Occupied Partitioning Version:
!> Ctmp(alpha,A,i,l) = TauOcc(I,l)*C(alpha,A,I)*U(I,i)
!> Ctmp2(alpha,a,i,l) = TauVirt(A,l)*Ctmp(alpha,A,i,l)*U(A,a)
!> 
!> \author Thomas Kjaergaard
!> \date 2016
subroutine BuildLTRIMP2OccModifiedFitCoeff2(NBA,noccOut,nvirt,nvirt8,nLaplace,Ctmp2,use_bg_buf,&
     & UseGPU,nocc,nocc8,Calpha,TauOcc,UoccT,UoccEOST,TauVirt,UvirtT,VirtTrans,async_id,cublas_handle,&
     & Ctmp)
  implicit none
  integer,intent(in) :: NBA,noccOut,nvirt,nLaplace,nocc
  integer(kind=8),intent(in) :: nvirt8,nocc8
  real(realk),intent(in) :: Calpha(NBA*nvirt8*nocc) 
  real(realk),intent(inout) :: Ctmp2(NBA*nvirt8*noccOut*nLaplace) 
  logical,intent(in) :: use_bg_buf,UseGPU,VirtTrans
  real(realk),intent(in) :: TauOcc(nocc,nLaplace)
  real(realk),intent(in) :: TauVirt(nvirt,nLaplace)
  real(realk),intent(in) :: UvirtT(nvirt,nvirt)
  real(realk),intent(in) :: UoccT(nocc,nocc),UoccEOST(nocc,noccOut)
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  real(realk),intent(inout) :: Ctmp(NBA*nvirt8*noccOut*nLaplace)  !intent(inout)
  !local variables 
!  integer(kind=8) :: nsize1,nsize2
  real(realk),pointer :: TauOccU(:),TauVirtU(:)
  integer :: l,offsetO3,offsetO4,M,N,K,offsetO,offsetO2,I,offsetOA,offsetOA2,ADIAG
  !FIXME can use Calpha3 as tmp array for Ctmp
!  nsize1 = noccOut*nvirt8*NBA*nLaplace
!  nsize2 = noccOut*nvirt8*NBA*nLaplace
  IF(use_bg_buf)THEN
     call mem_pseudo_alloc(TauVirtU,nvirt8*nvirt8)
     call mem_pseudo_alloc(TauOccU,nocc8*noccOut*i8)
  ELSE
     call mem_alloc(TauVirtU,nvirt*nvirt,'TauVirtU1')         
     call mem_alloc(TauOccU,nocc*noccOut,'TauOccU')                  
  ENDIF
  !$acc enter data create(Ctmp,Ctmp2,TauVirtU,TauOccU) copyin(Calpha) if(UseGPU)
  do l=1,nLaplace
     !Transformation of Occupied diagonal to EOS
     !A. TauOccU(I,i) = TauOcc(I,l)*UoccEOST(I,i)
     if (DECinfo%DECNP) then
        !A. TauOccU(I,i) = TauOcc(I,l)*UoccT(I,i)
        call BuildTauU(nocc,noccOut,nLaplace,TauOccU,TauOcc,UoccT,l,UseGPU)
     else
        !A. TauOccU(I,i) = TauOcc(I,l)*UoccEOST(I,i)
        call BuildTauU(nocc,noccOut,nLaplace,TauOccU,TauOcc,UoccEOST,l,UseGPU)
     endif
     !B. Ctmp(alpha,A,i,l) = Calpha(alpha,A,I)*TauOccU(I,i)
     offsetO3 = 1 + (l-1)*NBA*nvirt*noccOut
     offsetO4 = l*NBA*nvirt*noccOut
     M = NBA*nvirt !rows of Output Matrix
     N = noccOut   !columns of Output Matrix
     K = nocc      !summation dimension
     IF(UseGPU)THEN
        call LS_DGEMM_ACC('N','N',M,N,K,1.0E0_8,Calpha,M,&
             & TauOccU,K,0.0E0_8,Ctmp(offsetO3:offsetO4),M,&
             & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
             & async_id,cublas_handle)
     ELSE
        call DGEMM('N','N',M,N,K,1.0E0_realk,Calpha,M,TauOccU,K,0.0E0_realk,Ctmp(offsetO3),M)
     ENDIF
     !Transformation of Virtual diagonal to AOS

     IF(VirtTrans)THEN
        !A. TauVirtU(A,a) = TauVirt(A,l)*UvirtT(A,a)
        call BuildTauU(nvirt,nvirt,nLaplace,TauVirtU,TauVirt,UvirtT,l,UseGPU)
        !B. Ctmp2(alpha,a,i,l) = Ctmp(alpha,A,i,l)*TauVirtU(A,a)
        do I=1,noccOut
           offsetO = 1 + (I-1)*NBA*nvirt + (l-1)*NBA*nvirt*noccOut
           M = NBA           !rows of Output Matrix
           N = nvirt         !columns of Output Matrix
           K = nvirt         !summation dimension
           IF(UseGPU)THEN
              offsetO2 = I*NBA*nvirt + (l-1)*NBA*nvirt*noccOut
              call LS_DGEMM_ACC('N','N',M,N,K,1.0E0_8,Ctmp(offsetO:offsetO2),M,TauVirtU,K,&
                   & 0.0E0_8,Ctmp2(offsetO:offsetO2),M,&
                   & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                   & async_id,cublas_handle)
           ELSE
              call DGEMM('N','N',M,N,K,1.0E0_realk,Ctmp(offsetO),M,TauVirtU,K,0.0E0_realk,&
                   & Ctmp2(offsetO),M)
           ENDIF
        enddo
     ELSE
        !B. Ctmp2(alpha,A,i,l) = Ctmp(alpha,A,i,l)*TauVirt(A,l)        
        do I=1,noccOut
           offsetO = 1 + (I-1)*NBA*nvirt + (l-1)*NBA*nvirt*noccOut
           IF(UseGPU)THEN
              offsetO2 = I*NBA*nvirt + (l-1)*NBA*nvirt*noccOut
              call LS_DCOPY_ACC(NBA*nvirt,Ctmp(offsetO:offsetO2),1,&
                   & Ctmp2(offsetO:offsetO2),1,async_id,cublas_handle) 
           ELSE
              call DCOPY(NBA*nvirt,Ctmp(offsetO),1,Ctmp2(offsetO),1) 
           ENDIF
           do ADIAG=1,nvirt
              offsetOA=(ADIAG-1)*NBA+offsetO
              IF(UseGPU)THEN
                 offsetOA2=offsetOA+NBA-1
                 call LS_DSCAL_ACC(NBA,TauVirt(ADIAG,l),&
                      & Ctmp2(offsetOA:offsetOA2),1,async_id,cublas_handle) 
              ELSE
                 call DSCAL(NBA,TauVirt(ADIAG,l),Ctmp2(offsetOA),1) 
              ENDIF
           enddo
        enddo
     ENDIF
  enddo
  !Keep Ctmp on device
  !$acc exit data delete(TauVirtU,TauOccU) if(UseGPU)
  IF(use_bg_buf)THEN
     call mem_pseudo_dealloc(TauOccU)
     call mem_pseudo_dealloc(TauVirtU)
  ELSE
     call mem_dealloc(TauOccU)         
     call mem_dealloc(TauVirtU)         
  ENDIF

end subroutine BuildLTRIMP2OccModifiedFitCoeff2

!> \brief Construct the EOS occupied fitting coeff
!> 
!> Occupied Partitioning Version:
!> Calpha2(alpha,A,i,l) = C(alpha,A,I)*U(I,i)
!> Calpha3(alpha,a,i,l) = Calpha2(alpha,A,i,l)*U(A,a)
!> 
!> \author Thomas Kjaergaard
!> \date 2016
subroutine BuildRIMP2OccFitCoeff(NBA,noccOut,nvirt,CalphaOut,use_bg_buf,&
     & UseGPU,nocc,Calpha,UoccEOST,UvirtT,VirtTrans,async_id,cublas_handle)
  implicit none
  integer,intent(in) :: NBA,noccOut,nvirt,nocc
  real(realk),intent(in) :: Calpha(NBA*nvirt*i8*nocc) 
  real(realk),intent(inout) :: CalphaOut(NBA*nvirt*i8*noccOut) 
  logical,intent(in) :: use_bg_buf,UseGPU,VirtTrans
  real(realk),intent(in) :: UvirtT(nvirt,nvirt)
  real(realk),intent(in) :: UoccEOST(nocc,noccOut)
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  !local variables 
  integer(kind=8) :: nsize
  real(realk),pointer :: Calpha2(:)
  integer :: l,M,N,K,offsetO,offsetO2,I

  nsize = nba*nvirt*noccOut
  ! Transform Calpha(ALPHA,a,i) to local occupied index and local Virt
  ! Transform index delta to local occupied index 
  !(alphaAux;gamma,Jloc) = (alphaAux;gamma,J)*U(J,Jloc)     UoccEOST(iDIAG,iLOC)
  M = nba*nvirt  !rows of Output Matrix
  N = noccOut          !columns of Output Matrix
  K = nocc             !summation dimension
  IF(VirtTrans)THEN
     IF(use_bg_buf)THEN
        call mem_pseudo_alloc(Calpha2,nsize)
     ELSE
        call mem_alloc(Calpha2,nsize,'AuxRed:Calha2')
     ENDIF
     IF(UseGPU)THEN
        !$acc enter data create(Calpha2,CalphaOut)
        call LS_DGEMM_ACC('N','N',M,N,K,1.0E0_8,Calpha,M,UoccEOST,K,0.0E0_8,Calpha2,M,&
             & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
     ELSE
        call dgemm('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccEOST,K,0.0E0_realk,Calpha2,M)
     ENDIF
     DO I=1,noccOut
        offsetO = 1+(I-1)*NBA*nvirt
        offsetO2 = I*NBA*nvirt
        M = NBA        !rows of Output Matrix
        N = nvirt      !columns of Output Matrix
        K = nvirt      !summation dimension
        !CalphaOut(ALPHAAUX,BLOC,JLOC) = Calpha2(ALPHAAUX,BDIAG,JLOC)*UvirtT(BDIAG,BLOC)
        IF(UseGPU)THEN
           call ls_dgemm_acc('N','N',M,N,K,1.0E0_8,Calpha2(offsetO:offsetO2),M,UvirtT,&
                & K,0.0E0_8,CalphaOut(offsetO:offsetO2),M,&
                & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
        ELSE
           call DGEMM('N','N',M,N,K,1.0E0_realk,Calpha2(offsetO),M,UvirtT,K,0.0E0_realk,CalphaOut(offsetO),M)
        ENDIF
     ENDDO
     !$acc exit data delete(Calpha2) if(UseGPU)
     IF(use_bg_buf)THEN
        call mem_pseudo_dealloc(Calpha2)
     ELSE
        call mem_dealloc(Calpha2)
     ENDIF
  ELSE
     IF(UseGPU)THEN
        !$acc enter data create(CalphaOut)
        call LS_DGEMM_ACC('N','N',M,N,K,1.0E0_8,Calpha,M,UoccEOST,K,0.0E0_8,CalphaOut,M,&
             & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
     ELSE
        call dgemm('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccEOST,K,0.0E0_realk,CalphaOut,M)
     ENDIF     
  ENDIF
    
end subroutine BuildRIMP2OccFitCoeff

!> \brief Construct the Laplace transformed (or modified) EOS virtual fitting coeff
!> 
!> Occupied Partitioning Version:
!> Ctmp(alpha,a,I,l) = TauVirt(A,l)*Calpha(alpha,A,I)*UvirtEOST(A,a)
!> Ctmp2(alpha,a,i,l) = TauOcc(I,l)*Ctmp(alpha,a,I,l)*U(I,i)
!> 
!> \author Thomas Kjaergaard
!> \date 2016
subroutine BuildLTRIMP2VirtModifiedFitCoeff(NBA,nocc,nvirtOut,nvirt8,nLaplace,Ctmp2,use_bg_buf,&
     & UseGPU,nvirt,nocc8,Calpha,TauOcc,UoccT,TauVirt,UvirtT,UvirtEOST,async_id,cublas_handle)
  implicit none
  integer,intent(in) :: NBA,nocc,nvirtOut,nLaplace,nvirt
  integer(kind=8),intent(in) :: nvirt8,nocc8
  real(realk),intent(in) :: Calpha(NBA*nvirt8*nocc8) 
  real(realk),intent(inout) :: Ctmp2(NBA*nvirtOut*nocc8*nLaplace) 
  logical,intent(in) :: use_bg_buf,UseGPU
  real(realk),intent(in) :: TauOcc(nocc,nLaplace)
  real(realk),intent(in) :: TauVirt(nvirt,nLaplace)
  real(realk),intent(in) :: UvirtT(nvirt,nvirt)
  real(realk),intent(in) :: UvirtEOST(nvirt,nvirtOut)
  real(realk),intent(in) :: UoccT(nocc,nocc)
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  !local variables 
  integer(kind=8) :: nsize1,nsize2
  real(realk),pointer :: TauOccU(:),TauVirtU(:),Ctmp(:)
  integer :: l,offsetO3,offsetO4,M,N,K,offsetO,offsetO2,I

  nsize2 = nvirtOut*(nocc*i8)*NBA*nLaplace
  nsize1 = nvirtOut*(nocc*i8)*NBA*nLaplace
  IF(use_bg_buf)THEN
     call mem_pseudo_alloc(Ctmp,nsize2)
     call mem_pseudo_alloc(TauVirtU,nvirt8*nvirtOut)         
     call mem_pseudo_alloc(TauOccU,nocc8*nocc8)                  
  ELSE
     call mem_alloc(Ctmp,nsize2,'AuxRed:CtmpD')
     call mem_alloc(TauVirtU,nvirt*nvirtOut,'AuxRed:TauVirtU')         
     call mem_alloc(TauOccU,nocc*nocc,'AuxRed:TauOccU')                  
  ENDIF

  !$acc enter data create(Ctmp,Ctmp2,TauVirtU,TauOccU) if(UseGPU)
  do l=1,nLaplace
     !A. TauVirtU(A,a) = TauVirt(A,l)*UvirtEOST(A,a)
     if (DECinfo%DECNP) then
        !A. TauVirtU(A,a) = TauVirt(A,l)*UvirtEOST(A,a)
        call BuildTauU(nvirt,nvirtOut,nLaplace,TauVirtU,TauVirt,UvirtT,l,UseGPU)
     else
        !A. TauVirtU(A,a) = TauVirt(A,l)*UvirtEOST(A,a)
        call BuildTauU(nvirt,nvirtOut,nLaplace,TauVirtU,TauVirt,UvirtEOST,l,UseGPU)
     endif
     !B. Ctmp(alpha,a,I,l) = Calpha(alpha,A,I)*TauVirtU(A,a)
     do I=1,nocc
        offsetO = 1 + (I-1)*NBA*nvirt
        offsetO2 = I*NBA*nvirt
        offsetO3 = 1 + (I-1)*NBA*nvirtOut + (l-1)*NBA*nvirtOut*nocc
        offsetO4 = I*NBA*nvirtOut + (l-1)*NBA*nvirtOut*nocc
        M = NBA        !rows of Output Matrix
        N = nvirtOut   !columns of Output Matrix
        K = nvirt      !summation dimension
        IF(UseGPU)THEN
           call LS_DGEMM_ACC('N','N',M,N,K,1.0E0_8,Calpha(offsetO:offsetO2),M,&
                & TauVirtU,K,0.0E0_8,Ctmp(offsetO3:offsetO4),M,&
                & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                & async_id,cublas_handle)
        ELSE
           call DGEMM('N','N',M,N,K,1.0E0_8,Calpha(offsetO),M,TauVirtU,K,0.0E0_8,Ctmp(offsetO3),M)
        ENDIF
     enddo
     !A. TauOccU(I,i) = TauOcc(I,l)*UoccT(I,i)
     call BuildTauU(nocc,nocc,nLaplace,TauOccU,TauOcc,UoccT,l,UseGPU)
     !B. Ctmp2(alpha,a,i,l) = Ctmp(alpha,a,I,l)*TauOccU(I,i)
     offsetO = 1 + (l-1)*NBA*nvirtOut*nocc
     offsetO2 = l*NBA*nvirtOut*nocc
     M = NBA*nvirtOut  !rows of Output Matrix
     N = nocc          !columns of Output Matrix
     K = nocc          !summation dimension
     IF(UseGPU)THEN
        call LS_DGEMM_ACC('N','N',M,N,K,1.0E0_8,Ctmp(offsetO:offsetO2),M,&
             & TauOccU,K,0.0E0_8,Ctmp2(offsetO:offsetO2),M,&
             & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
             & async_id,cublas_handle)
     ELSE
        call DGEMM('N','N',M,N,K,1.0E0_8,Ctmp(offsetO),M,TauOccU,K,0.0E0_8,Ctmp2(offsetO),M)
     ENDIF
  enddo
  !$acc exit data delete(Ctmp,TauVirtU,TauOccU) if(UseGPU)
  IF(use_bg_buf)THEN
     call mem_pseudo_dealloc(TauOccU)                  
     call mem_pseudo_dealloc(TauVirtU)         
     call mem_pseudo_dealloc(Ctmp)
  ELSE
     call mem_dealloc(TauOccU)         
     call mem_dealloc(TauVirtU)         
     call mem_dealloc(Ctmp)
  ENDIF
end subroutine BuildLTRIMP2VirtModifiedFitCoeff

!> \brief Construct the Laplace transformed (or modified) EOS virtual fitting coeff
!> 
!> Occupied Partitioning Version:
!> Ctmp(alpha,a,I,l) = TauVirt(A,l)*Calpha(alpha,A,I)*UvirtEOST(A,a)
!> Ctmp2(alpha,a,i,l) = TauOcc(I,l)*Ctmp(alpha,a,I,l)*U(I,i)
!> 
!> \author Thomas Kjaergaard
!> \date 2016
subroutine BuildLTRIMP2VirtModifiedFitCoeff2(NBA,nocc,nvirtOut,nvirt8,nLaplace,Ctmp2,use_bg_buf,&
     & UseGPU,nvirt,nocc8,Calpha,TauOcc,UoccT,TauVirt,UvirtT,UvirtEOST,async_id,cublas_handle,&
     & Ctmp)
  implicit none
  integer,intent(in) :: NBA,nocc,nvirtOut,nLaplace,nvirt
  integer(kind=8),intent(in) :: nvirt8,nocc8
  real(realk),intent(in) :: Calpha(NBA*nvirt8*nocc8) 
  real(realk),intent(inout) :: Ctmp2(NBA*nvirtOut*nocc8*nLaplace) 
  logical,intent(in) :: use_bg_buf,UseGPU
  real(realk),intent(in) :: TauOcc(nocc,nLaplace)
  real(realk),intent(in) :: TauVirt(nvirt,nLaplace)
  real(realk),intent(in) :: UvirtT(nvirt,nvirt)
  real(realk),intent(in) :: UvirtEOST(nvirt,nvirtOut)
  real(realk),intent(in) :: UoccT(nocc,nocc)
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
  real(realk),intent(inout) :: Ctmp(NBA*nvirtOut*nocc8*nLaplace) !intent(inout)
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  !local variables 
  integer(kind=8) :: nsize1,nsize2
  real(realk),pointer :: TauOccU(:),TauVirtU(:)
  integer :: l,offsetO3,offsetO4,M,N,K,offsetO,offsetO2,I

  nsize2 = nvirtOut*(nocc*i8)*NBA*nLaplace
  nsize1 = nvirtOut*(nocc*i8)*NBA*nLaplace
  IF(use_bg_buf)THEN
     call mem_pseudo_alloc(TauVirtU,nvirt8*nvirtOut)         
     call mem_pseudo_alloc(TauOccU,nocc8*nocc8)                  
  ELSE
     call mem_alloc(TauVirtU,nvirt*nvirtOut,'AuxRed:TauVirtU')         
     call mem_alloc(TauOccU,nocc*nocc,'AuxRed:TauOccU')                  
  ENDIF

  !$acc enter data create(Ctmp,Ctmp2,TauVirtU,TauOccU) if(UseGPU)
  do l=1,nLaplace
     !A. TauVirtU(A,a) = TauVirt(A,l)*UvirtEOST(A,a)
     if (DECinfo%DECNP) then
        !A. TauVirtU(A,a) = TauVirt(A,l)*UvirtEOST(A,a)
        call BuildTauU(nvirt,nvirtOut,nLaplace,TauVirtU,TauVirt,UvirtT,l,UseGPU)
     else
        !A. TauVirtU(A,a) = TauVirt(A,l)*UvirtEOST(A,a)
        call BuildTauU(nvirt,nvirtOut,nLaplace,TauVirtU,TauVirt,UvirtEOST,l,UseGPU)
     endif
     !B. Ctmp(alpha,a,I,l) = Calpha(alpha,A,I)*TauVirtU(A,a)
     do I=1,nocc
        offsetO = 1 + (I-1)*NBA*nvirt
        offsetO2 = I*NBA*nvirt
        offsetO3 = 1 + (I-1)*NBA*nvirtOut + (l-1)*NBA*nvirtOut*nocc
        offsetO4 = I*NBA*nvirtOut + (l-1)*NBA*nvirtOut*nocc
        M = NBA        !rows of Output Matrix
        N = nvirtOut   !columns of Output Matrix
        K = nvirt      !summation dimension
        IF(UseGPU)THEN
           call LS_DGEMM_ACC('N','N',M,N,K,1.0E0_8,Calpha(offsetO:offsetO2),M,&
                & TauVirtU,K,0.0E0_8,Ctmp(offsetO3:offsetO4),M,&
                & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                & async_id,cublas_handle)
        ELSE
           call DGEMM('N','N',M,N,K,1.0E0_8,Calpha(offsetO),M,TauVirtU,K,0.0E0_8,Ctmp(offsetO3),M)
        ENDIF
     enddo
     !A. TauOccU(I,i) = TauOcc(I,l)*UoccT(I,i)
     call BuildTauU(nocc,nocc,nLaplace,TauOccU,TauOcc,UoccT,l,UseGPU)
     !B. Ctmp2(alpha,a,i,l) = Ctmp(alpha,a,I,l)*TauOccU(I,i)
     offsetO = 1 + (l-1)*NBA*nvirtOut*nocc
     offsetO2 = l*NBA*nvirtOut*nocc
     M = NBA*nvirtOut  !rows of Output Matrix
     N = nocc          !columns of Output Matrix
     K = nocc          !summation dimension
     IF(UseGPU)THEN
        call LS_DGEMM_ACC('N','N',M,N,K,1.0E0_8,Ctmp(offsetO:offsetO2),M,&
             & TauOccU,K,0.0E0_8,Ctmp2(offsetO:offsetO2),M,&
             & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
             & async_id,cublas_handle)
     ELSE
        call DGEMM('N','N',M,N,K,1.0E0_8,Ctmp(offsetO),M,TauOccU,K,0.0E0_8,Ctmp2(offsetO),M)
     ENDIF
  enddo
  !Keep Ctmp on device
  !$acc exit data delete(TauVirtU,TauOccU) if(UseGPU)
  IF(use_bg_buf)THEN
     call mem_pseudo_dealloc(TauOccU)                  
     call mem_pseudo_dealloc(TauVirtU)         
  ELSE
     call mem_dealloc(TauOccU)         
     call mem_dealloc(TauVirtU)         
  ENDIF
end subroutine BuildLTRIMP2VirtModifiedFitCoeff2

!> \brief Construct the EOS virtual fitting coeff
!> \author Thomas Kjaergaard
!> \date 2016
subroutine BuildRIMP2VirtFitCoeff(NBA,nvirt,nvirtOut,Calpha3,use_bg_buf,&
     & UseGPU,nocc,Calpha,UoccT,UvirtEOST,async_id,cublas_handle)
  implicit none
  integer,intent(in) :: NBA,nocc,nvirtOut,nvirt
  real(realk),intent(in) :: Calpha(NBA*nvirt*i8*nocc) 
  real(realk),intent(inout) :: Calpha3(NBA*nvirtOut*i8*nocc) 
  logical,intent(in) :: use_bg_buf,UseGPU
  real(realk),intent(in) :: UvirtEOST(nvirt,nvirtOut)
  real(realk),intent(in) :: UoccT(nocc,nocc)
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  !local variables 
  integer(kind=8) :: nsize
  real(realk),pointer :: Calpha2(:)
  integer :: l,M,N,K,offsetO,offsetO2,offsetO3,offsetO4,I

  nsize = nba*nvirt*nocc
  IF(use_bg_buf)THEN
     call mem_pseudo_alloc(Calpha2,nsize)
  ELSE
     call mem_alloc(Calpha2,nsize,'AuxRed:Calha2D')
  ENDIF
  M = nba*nvirt        !rows of Output Matrix
  N = nocc             !columns of Output Matrix
  K = nocc             !summation dimension
  IF(UseGPU)THEN
     !$acc enter data create(Calpha2,Calpha3) if(UseGPU)
     call LS_DGEMM_ACC('N','N',M,N,K,1.0E0_8,Calpha,M,UoccT,K,0.0E0_8,Calpha2,M,&
          & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
          & async_id,cublas_handle)
     !$acc exit data delete(Calpha) if(UseGPU)
  ELSE
     call dgemm('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccT,K,0.0E0_realk,Calpha2,M)
  ENDIF
  DO I=1,nocc
     offsetO = 1+(I-1)*NBA*nvirt
     offsetO2 = I*NBA*nvirt
     offsetO3 = 1+(I-1)*NBA*nvirtOut
     offsetO4 = I*NBA*nvirtOut
     M = NBA        !rows of Output Matrix
     N = nvirtOut   !columns of Output Matrix
     K = nvirt      !summation dimension
     !Calpha3(NBA,nvirtOut,nocctot) = Calpha2(NBA,nvirt,nocctot)*UvirtEOST(nvirt,nvirtOut)
     IF(UseGPU)THEN
        call ls_dgemm_acc('N','N',M,N,K,1.0E0_8,Calpha2(offsetO:offsetO2),M,UvirtEOST,&
             & K,0.0E0_8,Calpha3(offsetO3:offsetO4),M,&
             & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
     ELSE
        call DGEMM('N','N',M,N,K,1.0E0_8,Calpha2(offsetO),M,UvirtEOST,K,0.0E0_8,Calpha3(offsetO3),M)
     ENDIF
  ENDDO
  !$acc exit data delete(Calpha2) if(UseGPU)
  
  IF(use_bg_buf)THEN
     call mem_pseudo_dealloc(Calpha2)
  ELSE
     call mem_dealloc(Calpha2)
  ENDIF
  
end subroutine BuildRIMP2VirtFitCoeff

subroutine energyJ(NBA,nLaplace,nvirt,noccOut,Ctmp2,Calpha3,EnergySOS,laplaceW)
  implicit none
  !> number of auxiliary basis functions
!  integer,intent(in) :: nbasisAux
  !> number of laplace quadrature points 
  integer,intent(in) :: nLaplace
  !> number of virtual orbitals
  integer,intent(in) :: nvirt
  !> number of occupied orbitals
  integer,intent(in) :: noccOut
  !> number of auxiliary basis functions assigned to this node
  integer,intent(in) :: NBA
  !> The modified fitting coefficients (include laplace transform)
  real(realk),intent(in) :: Ctmp2(NBA,nvirt*noccOut,nLaplace)
  !> The standard fitting coefficients 
  real(realk),intent(in) :: Calpha3(NBA,nvirt*noccOut),laplaceW(nLaplace)
  !> The W(alpha,beta) to be given as output
  real(realk),intent(inout) :: EnergySOS
  !
  integer :: I,J,l,alpha,beta
  real(realk) :: taibj,gaibj,taibjL,Ealpha(NBA),Ealphabeta(NBA,NBA),Wtmp(nLaplace)

  do beta=1,NBA
     do alpha=1,NBA
        Ealphabeta(alpha,beta) = 0.0E0_realk        
        do l=1,nLaplace           
           Wtmp(l) = 0.0E0_realk
           do I=1,nvirt*noccOut
              Wtmp(l) = Wtmp(l) + Ctmp2(alpha,I,l)*Calpha3(beta,I)
           enddo           
        enddo
        do l=1,nLaplace           
           WRITE(DECinfo%output,*)'Wtmp(alpha,beta,l=',alpha,beta,l,')=',Wtmp(l)
           Ealphabeta(alpha,beta) = Ealphabeta(alpha,beta) + Wtmp(l)*Wtmp(l)*laplaceW(l)           
        enddo
     enddo
  enddo

!  write(DECinfo%output,*)'CD Ealpha(alpha,beta)'
!  call ls_output(Ealphabeta,1,NBA,1,NBA,NBA,NBA,1,DECinfo%output)

  EnergySOS=0.0E0_realk
  Ealpha = 0.0E0_realk
  do beta=1,NBA
     do alpha=1,NBA
        WRITE(DECinfo%output,*)'E(alpha,beta=',alpha,beta,')=',Ealphabeta(alpha,beta)
!        print*,'CD Ealpha(alpha,beta)',Ealphabeta(alpha,beta)
!        write(DECinfo%output,*)'CD Ealpha(alpha,beta)',Ealphabeta(alpha,beta)
        EnergySOS=EnergySOS+Ealphabeta(alpha,beta)
        Ealpha(alpha) = Ealpha(alpha) + Ealphabeta(alpha,beta)
     enddo
  enddo
  WRITE(DECinfo%output,*) 'PROPER A ',2.0E0_realk*EnergySOS
  EnergySOS=0.0E0_realk
  do alpha=1,NBA
     EnergySOS=EnergySOS+Ealpha(alpha)
     WRITE(DECinfo%output,*)'E(alpha=',alpha,')=',Ealpha(alpha)
  enddo
  WRITE(DECinfo%output,*) 'PROPER B ',2.0E0_realk*EnergySOS
!  print*,'CD EnergySOS',EnergySOS
!  write(DECinfo%output,*)'CD EnergySOS',EnergySOS

  Ealpha = 0.0E0_realk
  do I=1,nvirt*noccOut
     do J=1,nvirt*noccOut
        gaibj = 0.0E0_realk
        do alpha=1,NBA
           gaibj = gaibj + Calpha3(alpha,I)*Calpha3(alpha,J)
        enddo
        do l=1,nLaplace           
           do alpha=1,NBA
              Ealpha(alpha) = Ealpha(alpha) + Ctmp2(alpha,I,l)*Ctmp2(alpha,J,l)*laplaceW(l)*gaibj
           enddo
        enddo
     enddo
  enddo

  EnergySOS=0.0E0_realk
  do alpha=1,NBA
     EnergySOS=EnergySOS+2.0E0_realk*Ealpha(alpha)
     WRITE(DECinfo%output,*)'E(alpha=',alpha,')=',Ealpha(alpha)
  enddo
  WRITE(DECinfo%output,*) 'PROPER C ',EnergySOS


  EnergySOS=0.0E0_realk
  do I=1,nvirt*noccOut
     do J=1,nvirt*noccOut
        taibj = 0.0E0_realk
        do l=1,nLaplace           
           taibjL = 0.0E0_realk
           do alpha=1,NBA
              taibjL = taibjL + Ctmp2(alpha,I,l)*Ctmp2(alpha,J,l)
           enddo
           taibj = taibj + taibjL*laplaceW(l)
        enddo
        gaibj = 0.0E0_realk
        do alpha=1,NBA
           gaibj = gaibj + Calpha3(alpha,I)*Calpha3(alpha,J)
        enddo
        EnergySOS=EnergySOS+2.0E0_realk*taibj*gaibj
     enddo
  enddo

end subroutine energyJ

subroutine CalcEnergyCOS1(NBA,NBAmpi,nLaplace,nvirt,noccOut,Ctmp2,Calpha3,&
     & EnergyCOS,laplaceW,UseGPU,async_id,cublas_handle,use_bg_buf)
  implicit none
  !> number of laplace quadrature points 
  integer,intent(in) :: nLaplace
  !> number of virtual orbitals
  integer,intent(in) :: nvirt
  !> number of occupied orbitals
  integer,intent(in) :: noccOut
  !> number of auxiliary basis functions assigned to this node
  integer,intent(in) :: NBA,NBAmpi
  !> The modified fitting coefficients (include laplace transform)
  real(realk),intent(in) :: Ctmp2(NBA*nvirt*noccOut*nLaplace)
  !> The standard fitting coefficients 
  real(realk),intent(in) :: Calpha3(NBAmpi*nvirt*noccOut)
  !> The laplace weight points
  real(realk),intent(in) :: laplaceW(nLaplace)
  !> The W(alpha,beta) to be given as output
  real(realk),intent(inout) :: EnergyCOS
  !> should the energy be calculated on the GPU
  logical,intent(in) :: UseGPU
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  !> use the background buffer?
  logical,intent(in) :: use_bg_buf
  !
  integer :: I,l,alpha,beta,A,OF,OF2,OF2B,OF3,OF3B,M,N,K
  real(realk) :: ETMP,factorP
  real(realk),pointer :: Wtmpmat(:)
  real(realk),external :: DDOT
  IF(use_bg_buf)THEN
     call mem_pseudo_alloc(Wtmpmat,NBA*i8*NBAmpi*i8)
  ELSE
     call mem_alloc(Wtmpmat,NBA*NBA,'WtmpPmat')
  ENDIF
  !$acc enter data create(Wtmpmat,ETMP) if(UseGPU)
  M = NBA    !rows of Output Matrix
  N = NBAmpi !columns of Output Matrix
  K = nvirt  !summation dimension
  do l=1,nLaplace  
     OF = (l-1)*NBA*nvirt*noccOut
     factorP = 0.0E0_realk
     do I=1,noccOut
        OF2 = 1+(I-1)*NBA*nvirt+OF
        OF2B = I*NBA*nvirt+OF
        OF3 = 1+(I-1)*NBAmpi*nvirt
        OF3B = I*NBAmpi*nvirt
        !Ctmp2(alpha,A,I,l)*Calpha3(beta,A,I)**T
        IF(UseGPU)THEN
           call ls_dgemm_acc('N','T',M,N,K,1.0E0_realk,Ctmp2(OF2:OF2B),M,Calpha3(OF3:OF3B),&
                & N,factorP,Wtmpmat,M,&
                & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                & async_id,cublas_handle)
        ELSE
           call dgemm('N','T',M,N,K,1.0E0_realk,Ctmp2(OF2),M,Calpha3(OF3),N,factorP,Wtmpmat,M)
        ENDIF
        factorP = 1.0E0_realk           
     enddo
     IF(UseGPU)THEN
        !$acc kernels present(ETMP,EnergyCOS,Wtmpmat,laplaceW)
        ETMP = 0.0E0_realk
        do BETA=1,NBA*NBAmpi
           ETMP = ETMP + Wtmpmat(BETA)*Wtmpmat(BETA)
        enddo
        EnergyCOS = EnergyCOS + ETMP*laplaceW(l)
        !$acc end kernels
     ELSE
        EnergyCOS = EnergyCOS + ddot(NBA*NBAmpi,Wtmpmat,1,Wtmpmat,1)*laplaceW(l)
     ENDIF
  enddo
  !$acc exit data delete(Wtmpmat,ETMP) if(UseGPU)
  IF(use_bg_buf)THEN
     call mem_pseudo_dealloc(Wtmpmat)
  ELSE
     call mem_dealloc(Wtmpmat)
  ENDIF
end subroutine CalcEnergyCOS1

subroutine CalcEnergyCOSPairOcc(NBA,NBAmpi,nLaplace,nvirt,noccOut,Ctmp2,Calpha3,&
     & EnergyCOS,laplaceW,UseGPU,async_id,cublas_handle,use_bg_buf)
  implicit none
  !> number of laplace quadrature points 
  integer,intent(in) :: nLaplace
  !> number of virtual orbitals
  integer,intent(in) :: nvirt
  !> number of occupied orbitals
  integer,intent(in) :: noccOut
  !> number of auxiliary basis functions assigned to this node
  integer,intent(in) :: NBA,NBAmpi
  !> The modified fitting coefficients (include laplace transform)
  real(realk),intent(in) :: Ctmp2(NBA*nvirt*noccOut*nLaplace)
  !> The standard fitting coefficients 
  real(realk),intent(in) :: Calpha3(NBAmpi*nvirt*noccOut)
  !> The laplace weight points
  real(realk),intent(in) :: laplaceW(nLaplace)
  !> The W(alpha,beta) to be given as output
  real(realk),intent(inout) :: EnergyCOS
  !> should the energy be calculated on the GPU
  logical,intent(in) :: UseGPU
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  !> use the background buffer?
  logical,intent(in) :: use_bg_buf
  !
  integer :: I,l,alpha,beta,A,OF,OF2,OF2B,OF3,OF3B,M,N,K
  real(realk) :: ETMP(1),factorP,factorQ
  real(realk),pointer :: WtmpPmat(:),WtmpQmat(:)
  real(realk),external :: DDOT

  IF(use_bg_buf)THEN
     call mem_pseudo_alloc(WtmpPmat,NBA*i8*NBAmpi*i8)
     call mem_pseudo_alloc(WtmpQmat,NBA*i8*NBAmpi*i8)
  ELSE
     call mem_alloc(WtmpPmat,NBA*NBAmpi,'WtmpPmat')
     call mem_alloc(WtmpQmat,NBA*NBAmpi,'WtmpQmat')
  ENDIF
  !$acc enter data create(WtmpPmat,WtmpQmat,ETMP) if(UseGPU)
  M = NBA    !rows of Output Matrix
  N = NBAmpi !columns of Output Matrix
  K = nvirt  !summation dimension
  do l=1,nLaplace  
     OF = (l-1)*NBA*nvirt*noccOut
     factorP = 0.0E0_realk
     factorQ = 0.0E0_realk
     do I=1,noccOut
        OF2 = 1+(I-1)*NBA*nvirt+OF
        OF2B = I*NBA*nvirt+OF
        OF3 = 1+(I-1)*NBAmpi*nvirt
        OF3B = I*NBAmpi*nvirt
        !Ctmp2(alpha,A,I,l)*Calpha3(beta,A,I)**T
        IF(RIMP2eosP(I))THEN
           IF(UseGPU)THEN
              call ls_dgemm_acc('N','T',M,N,K,1.0E0_realk,Ctmp2(OF2:OF2B),M,Calpha3(OF3:OF3B),&
                   & N,factorP,WtmpPmat,M,&
                   & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                   & async_id,cublas_handle)
           ELSE
              call dgemm('N','T',M,N,K,1.0E0_realk,Ctmp2(OF2),M,Calpha3(OF3),N,factorP,WtmpPmat,M)
           ENDIF
           factorP = 1.0E0_realk           
        ELSE
           IF(UseGPU)THEN
              call ls_dgemm_acc('N','T',M,N,K,1.0E0_realk,Ctmp2(OF2:OF2B),M,Calpha3(OF3:OF3B),&
                   & N,factorQ,WtmpQmat,M,&
                   & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                   & async_id,cublas_handle)
           ELSE
              call dgemm('N','T',M,N,K,1.0E0_realk,Ctmp2(OF2),M,Calpha3(OF3),N,factorQ,WtmpQmat,M)
           ENDIF
           factorQ = 1.0E0_realk
        ENDIF
     enddo
     IF(UseGPU)THEN
        !$acc kernels present(ETMP)
        ETMP(1) = 0.0E0_realk
        !$acc end kernels
        call ls_ddot_acc(int(i8*NBA*NBAmpi,kind=8),WtmpPmat,1,WtmpQmat,1,ETMP,async_id,cublas_handle)
        !$acc kernels present(ETMP,EnergyCOS,laplaceW)
        EnergyCOS = EnergyCOS + 2.0E0_realk*ETMP(1)*laplaceW(l)
        !$acc end kernels
     ELSE
        EnergyCOS = EnergyCOS + 2.0E0_realk*ddot(NBA*NBAmpi,WtmpPmat,1,WtmpQmat,1)*laplaceW(l)
     ENDIF
  enddo
  !$acc exit data delete(WtmpPmat,WtmpQmat,ETMP) if(UseGPU)
  IF(use_bg_buf)THEN
     call mem_pseudo_dealloc(WtmpQmat)
     call mem_pseudo_dealloc(WtmpPmat)
  ELSE
     call mem_dealloc(WtmpQmat)
     call mem_dealloc(WtmpPmat)
  ENDIF
end subroutine CalcEnergyCOSPairOcc

!in Calpha3(NBA,nvirtOut,nocc) and Ctmp2(NBA,nvirtOut,nocc,nLaplace)
!out Calpha3(NBA,nocc,nvirtOut) and Ctmp2(NBA,nocc,nvirtOut,nLaplace)
subroutine ReorderCalphaVirtEnergyOS(Calpha3,Ctmp2,NBA,nvirtOut,nocc,&
     & nLaplace,use_bg_buf,UseGPU,async_id,cublas_handle)
  implicit none
  integer,intent(in) :: NBA,nvirtOut,nocc,nLaplace
  logical,intent(in) :: use_bg_buf
  real(realk),intent(inout) :: Calpha3(NBA*nvirtOut*nocc)
  real(realk),intent(inout) :: Ctmp2(NBA*nvirtOut*nocc*nLaplace)
  !> should the energy be calculated on the GPU
  logical,intent(in) :: UseGPU
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  !
  integer(kind=8) :: nsize
  integer :: I,l,A,OFL,S2,E2,S3,E3,E4,S4,EFL
  real(realk),pointer :: Calpha4(:)
  
  nsize = nba*nvirtOut*nocc
  IF(use_bg_buf)THEN
     call mem_pseudo_alloc(Calpha4,nsize)
  ELSE
     call mem_alloc(Calpha4,nsize,'SOSRIMP2:Ctmp4')
  ENDIF
  !$acc enter data create(Calpha4) if(UseGPU)
  DO l=1,nLaplace
     OFL = (l-1)*NBA*nvirtOut*nocc
     DO I=1,nocc
        DO A=1,nvirtOut
           S2=1+(A-1)*NBA+(I-1)*NBA*nvirtOut+OFL
           E2=A*NBA+(I-1)*NBA*nvirtOut+OFL
           S4=1+(I-1)*NBA+(A-1)*NBA*nocc
           E4=I*NBA+(A-1)*NBA*nocc
           IF(UseGPU)THEN
              call ls_dcopy_acc(NBA,Ctmp2(S2:E2),1,Calpha4(S4:E4),1,&
                   & async_id,cublas_handle)
           ELSE
              call dcopy(NBA,Ctmp2(S2:E2),1,Calpha4(S4:E4),1)
           ENDIF
        ENDDO
     ENDDO
     EFL=l*NBA*nvirtOut*nocc
     IF(UseGPU)THEN
        call ls_dcopy_acc(NBA*nvirtOut*nocc,Calpha4,1,Ctmp2(OFL+1:EFL),1,&
             & async_id,cublas_handle)
     ELSE
        call dcopy(NBA*nvirtOut*nocc,Calpha4,1,Ctmp2(OFL+1:EFL),1)
     ENDIF
  ENDDO
  DO I=1,nocc
     DO A=1,nvirtOut
        S3=1+(A-1)*NBA+(I-1)*NBA*nvirtOut
        E3=A*NBA+(I-1)*NBA*nvirtOut
        S4=1+(I-1)*NBA+(A-1)*NBA*nocc
        E4=I*NBA+(A-1)*NBA*nocc
        IF(UseGPU)THEN
           CALL ls_dcopy_acc(NBA,Calpha3(S3:E3),1,Calpha4(S4:E4),1,&
                & async_id,cublas_handle)
        ELSE
           CALL dcopy(NBA,Calpha3(S3:E3),1,Calpha4(S4:E4),1)
        ENDIF
     ENDDO
  ENDDO
  IF(UseGPU)THEN
     call ls_dcopy_acc(NBA*nvirtOut*nocc,Calpha4,1,Calpha3,1,&
          & async_id,cublas_handle)
  ELSE
     call dcopy(NBA*nvirtOut*nocc,Calpha4,1,Calpha3,1)
  ENDIF
  !$acc exit data delete(Calpha4) if(UseGPU)
  IF(use_bg_buf)THEN
     call mem_pseudo_dealloc(Calpha4)
  ELSE
     call mem_dealloc(Calpha4)
  ENDIF
end subroutine ReorderCalphaVirtEnergyOS

subroutine CalcEnergyCOSPairVirt(NBA,NBAmpi,nLaplace,nvirtOut,nocc,Ctmp2,Calpha3,EnergyCOS,&
     & laplaceW,UseGPU,async_id,cublas_handle,use_bg_buf)
  implicit none
  !> number of laplace quadrature points 
  integer,intent(in) :: nLaplace
  !> number of virtual orbitals
  integer,intent(in) :: nvirtOut
  !> number of occupied orbitals
  integer,intent(in) :: nocc
  !> number of auxiliary basis functions assigned to this node
  integer,intent(in) :: NBA,NBAmpi
  !> The modified fitting coefficients (include laplace transform)
  real(realk),intent(in) :: Ctmp2(NBA*nocc*nvirtOut*nLaplace)
  !> The standard fitting coefficients 
  real(realk),intent(in) :: Calpha3(NBAmpi*nocc*nvirtOut)
  !> The laplace weight points
  real(realk),intent(in) :: laplaceW(nLaplace)
  !> The W(alpha,beta) to be given as output
  real(realk),intent(inout) :: EnergyCOS
  !> should the energy be calculated on the GPU
  logical,intent(in) :: UseGPU
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  !> use the background buffer?
  logical,intent(in) :: use_bg_buf
  !
  integer :: I,l,alpha,beta,A,OF,OF2,OF2B,OF3,OF3B,M,N,K
  real(realk) :: ETMP(1),factorP,factorQ
  real(realk),pointer :: WtmpPmat(:),WtmpQmat(:)
  real(realk),external :: DDOT

  IF(use_bg_buf)THEN
     call mem_pseudo_alloc(WtmpPmat,NBA*i8*NBAmpi*i8)
     call mem_pseudo_alloc(WtmpQmat,NBA*i8*NBAmpi*i8)
  ELSE
     call mem_alloc(WtmpPmat,NBA*NBAmpi,'WtmpPmat')
     call mem_alloc(WtmpQmat,NBA*NBAmpi,'WtmpQmat')
  ENDIF
  !$acc enter data create(WtmpPmat,WtmpQmat,ETMP) if(UseGPU)
  M = NBA    !rows of Output Matrix
  N = NBAmpi !columns of Output Matrix
  K = nocc   !summation dimension
  do l=1,nLaplace  
     OF = (l-1)*NBA*nocc*nvirtOut
     factorP = 0.0E0_realk
     factorQ = 0.0E0_realk
     do A=1,nvirtOut
        OF2 = 1+(A-1)*NBA*nocc+OF
        OF2B = A*NBA*nocc+OF
        OF3 = 1+(A-1)*NBAmpi*nocc
        OF3B = A*NBAmpi*nocc
        !Ctmp2(alpha,I,A,l)*Calpha3(beta,I,A)**T
        IF(RIMP2eosVirtP(A))THEN
           IF(UseGPU)THEN
              call ls_dgemm_acc('N','T',M,N,K,1.0E0_realk,Ctmp2(OF2:OF2B),M,Calpha3(OF3:OF3B),&
                   & N,factorP,WtmpPmat,M,&
                   & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                   & async_id,cublas_handle)
           ELSE
              call dgemm('N','T',M,N,K,1.0E0_realk,Ctmp2(OF2),M,Calpha3(OF3),N,factorP,WtmpPmat,M)
           ENDIF
           factorP = 1.0E0_realk           
        ELSE
           IF(UseGPU)THEN
              call ls_dgemm_acc('N','T',M,N,K,1.0E0_realk,Ctmp2(OF2:OF2B),M,Calpha3(OF3:OF3B),&
                   & N,factorQ,WtmpQmat,M,&
                   & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                   & async_id,cublas_handle)
           ELSE
              call dgemm('N','T',M,N,K,1.0E0_realk,Ctmp2(OF2),M,Calpha3(OF3),N,factorQ,WtmpQmat,M)
           ENDIF
           factorQ = 1.0E0_realk
        ENDIF
     enddo
     IF(UseGPU)THEN
        !$acc kernels present(ETMP)
        ETMP(1) = 0.0E0_realk
        !$acc end kernels
        call ls_ddot_acc(int(i8*NBA*NBAmpi,kind=8),WtmpPmat,1,WtmpQmat,1,ETMP,async_id,cublas_handle)
        !$acc kernels present(ETMP,EnergyCOS,laplaceW)
        EnergyCOS = EnergyCOS + 2.0E0_realk*ETMP(1)*laplaceW(l)
        !$acc end kernels
     ELSE
        EnergyCOS = EnergyCOS + 2.0E0_realk*ddot(NBA*NBAmpi,WtmpPmat,1,WtmpQmat,1)*laplaceW(l)
     ENDIF
  enddo  
  !$acc exit data delete(WtmpPmat,WtmpQmat,ETMP) IF(UseGPU)
  IF(use_bg_buf)THEN
     call mem_pseudo_dealloc(WtmpQmat)
     call mem_pseudo_dealloc(WtmpPmat)
  ELSE
     call mem_dealloc(WtmpQmat)
     call mem_dealloc(WtmpPmat)
  ENDIF
end subroutine CalcEnergyCOSPairVirt

!> \brief Construct the W(alpha,beta) matrix used in the Auxiliary Reduction procedure
!> \author Thomas Kjaergaard
!> \date 2016
subroutine CalcEnergyCos(nLaplace,nvirt,noccOut,Ctmp2,Calpha3,mynum,numnodes,&
     & CollaborateWithSlaves,NBA,use_bg_buf,UseGPU,async_id,cublas_handle,&
     & PairW,EnergyCos,nbasisAux,laplaceW)
  implicit none
  !> number of auxiliary basis functions
  integer,intent(in) :: nbasisAux
  !> number of laplace quadrature points 
  integer,intent(in) :: nLaplace
  !> number of virtual orbitals
  integer,intent(in) :: nvirt
  !> number of occupied orbitals
  integer,intent(in) :: noccOut
  !> rank of MPI process
  integer,intent(in) :: mynum
  !> number of nodes 
  integer,intent(in) :: numnodes
  !> number of auxiliary basis functions assigned to this node
  integer,intent(in) :: NBA
  !> Should the master collaborate with slaves?
  logical,intent(in) :: CollaborateWithSlaves
  !> Should the background buffer be used?
  logical,intent(in) :: use_bg_buf
  !> The modified fitting coefficients (include laplace transform)
  real(realk),intent(in) :: Ctmp2(NBA*nvirt*noccOut*nLaplace)
  !> The standard fitting coefficients 
  real(realk),intent(in) :: Calpha3(NBA*nvirt*noccOut)
  !> The laplace weights
  real(realk),intent(in) :: laplaceW(nLaplace)
  !> Use the GPU ? 
  logical,intent(in) :: UseGPU
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  integer,intent(in) :: PairW
  real(realk),intent(inout) :: EnergyCos
  !local variables
  integer :: nAuxMPI(numnodes),inode,nbuf1
  integer(kind=long) :: nsizeW,nsize
  real(realk),pointer :: Cmpi(:),Wtmp(:)
  integer(kind=ls_mpik) :: node  
  EnergyCos = 0.0E0_realk
  IF(PairW.EQ.0)THEN
     !$acc enter data copyin(EnergyCos) if(UseGPU) 
  ELSEIF(PairW.EQ.1)THEN
     !$acc enter data copyin(EnergyCos,RIMP2eosP) if(UseGPU) 
  ELSE
     !$acc enter data copyin(EnergyCos,RIMP2eosVirtP) if(UseGPU) 
  ENDIF
  IF(CollaborateWithSlaves)THEN
     call BuildnAuxMPIUsedRI(nbasisAux,numnodes,nAuxMPI)
     DO inode = 1,numnodes
        nbuf1 = nAuxMPI(inode)
        IF(mynum.EQ.inode-1)THEN
           node = mynum
           nsize = (nvirt*noccOut*i8)*nbuf1*i8
#ifdef VAR_MPI
           call time_start_phase( PHASE_IDLE )
           call lsmpi_barrier(infpar%lg_comm)
           call time_start_phase( PHASE_COMM )
           call ls_mpibcast(Calpha3,nsize,node,infpar%lg_comm)
           call time_start_phase( PHASE_WORK )
#endif
           IF(PairW.EQ.0)THEN
              !add to EnergyCOS 
              call CalcEnergyCOS1(NBA,NBA,nLaplace,nvirt,noccOut,Ctmp2,Calpha3,&
                   & EnergyCOS,laplaceW,UseGPU,async_id,cublas_handle,use_bg_buf)
           ELSEIF(PairW.EQ.1)THEN
              !add to EnergyCOS 
              call CalcEnergyCOSPairOcc(NBA,NBA,nLaplace,nvirt,noccOut,Ctmp2,Calpha3,&
                   & EnergyCOS,laplaceW,UseGPU,async_id,cublas_handle,use_bg_buf)
           ELSE
              !add to EnergyCOS 
              call CalcEnergyCOSPairVirt(NBA,NBA,nLaplace,nvirt,noccOut,Ctmp2,Calpha3,&
                   & EnergyCOS,laplaceW,UseGPU,async_id,cublas_handle,use_bg_buf)
           ENDIF
        ELSE
           node = inode-1
           nsize = (nvirt*noccOut*i8)*nbuf1*i8
           nsizeW = (nbuf1*i8)*NBA*nLaplace*i8
           IF(use_bg_buf)THEN
              call mem_pseudo_alloc(Cmpi,nsize)
           ELSE
              call mem_alloc(Cmpi,nsize,'AuxRed:Cmpi')
           ENDIF
#ifdef VAR_MPI
           call time_start_phase( PHASE_IDLE )
           call lsmpi_barrier(infpar%lg_comm)
           call time_start_phase( PHASE_COMM )
           call ls_mpibcast(Cmpi,nsize,node,infpar%lg_comm)
           call time_start_phase( PHASE_WORK )
#endif
           !$acc enter data copyin(Cmpi) if(UseGPU) 
           IF(PairW.EQ.0)THEN
              !add to EnergyCOS 
              call CalcEnergyCOS1(NBA,nbuf1,nLaplace,nvirt,noccOut,Ctmp2,Cmpi,&
                   & EnergyCOS,laplaceW,UseGPU,async_id,cublas_handle,use_bg_buf)
           ELSEIF(PairW.EQ.1)THEN
              !add to EnergyCOS 
              call CalcEnergyCOSPairOcc(NBA,nbuf1,nLaplace,nvirt,noccOut,Ctmp2,Cmpi,&
                   & EnergyCOS,laplaceW,UseGPU,async_id,cublas_handle,use_bg_buf)
           ELSE
              !add to EnergyCOS 
              call CalcEnergyCOSPairVirt(NBA,nbuf1,nLaplace,nvirt,noccOut,Ctmp2,Cmpi,&
                   & EnergyCOS,laplaceW,UseGPU,async_id,cublas_handle,use_bg_buf)
           ENDIF
           !$acc exit data delete(Cmpi) if(UseGPU) 
           IF(use_bg_buf)THEN
              call mem_pseudo_dealloc(Cmpi)
           ELSE
              call mem_dealloc(Cmpi)
           ENDIF
        ENDIF
     ENDDO
  ELSE
     IF(PairW.EQ.0)THEN
        !add to EnergyCOS 
        call CalcEnergyCOS1(NBA,NBA,nLaplace,nvirt,noccOut,Ctmp2,&
             & Calpha3,EnergyCOS,laplaceW,UseGPU,async_id,cublas_handle,use_bg_buf)
     ELSEIF(PairW.EQ.1)THEN
        !add to EnergyCOS 
        call CalcEnergyCOSPairOcc(NBA,NBA,nLaplace,nvirt,noccOut,Ctmp2,&
             & Calpha3,EnergyCOS,laplaceW,UseGPU,async_id,cublas_handle,use_bg_buf)
     ELSE
        !add to EnergyCOS 
        call CalcEnergyCOSPairVirt(NBA,NBA,nLaplace,nvirt,noccOut,Ctmp2,&
             & Calpha3,EnergyCOS,laplaceW,UseGPU,async_id,cublas_handle,use_bg_buf)
     ENDIF
  ENDIF
  IF(PairW.EQ.0)THEN
     !$acc exit data copyout(EnergyCos) if(UseGPU)
  ELSEIF(PairW.EQ.1)THEN
     !$acc exit data copyout(EnergyCos) delete(RIMP2eosP) if(UseGPU)
  ELSE
     !$acc exit data copyout(EnergyCos) delete(RIMP2eosVirtP) if(UseGPU)
  ENDIF
#ifdef VAR_MPI
  call time_start_phase( PHASE_IDLE )
  call lsmpi_barrier(infpar%lg_comm)
  call time_start_phase( PHASE_COMM )
  call lsmpi_reduction(EnergyCos,infpar%master,infpar%lg_comm)
  IF(infpar%lg_mynum.EQ.infpar%master)print*,'AFTER REDUCTION EnergyCos',EnergyCos
  call time_start_phase( PHASE_WORK )
#endif
end subroutine CalcEnergyCos

!> \brief Construct the W(alpha,beta) matrix used in the Auxiliary Reduction procedure
!> \author Thomas Kjaergaard
!> \date 2016
subroutine ConstructWalphabetaAuxRed(Walphabeta,nbasisAux,nLaplace,nvirt,noccOut,&
     & Ctmp2,Calpha3,mynum,numnodes,CollaborateWithSlaves,NBA,use_bg_buf,UseGPU,&
     & async_id,cublas_handle,PairW,TensorTiling3C)
  implicit none
  !> number of auxiliary basis functions
  integer,intent(in) :: nbasisAux
  !> number of laplace quadrature points 
  integer,intent(in) :: nLaplace
  !> number of virtual orbitals
  integer,intent(in) :: nvirt
  !> number of occupied orbitals
  integer,intent(in) :: noccOut
  !> rank of MPI process
  integer,intent(in) :: mynum
  !> number of nodes 
  integer,intent(in) :: numnodes
  !> number of auxiliary basis functions assigned to this node
  integer,intent(in) :: NBA
  !> Should the master collaborate with slaves?
  logical,intent(in) :: CollaborateWithSlaves
  !> Should the background buffer be used?
  logical,intent(in) :: use_bg_buf
  !> The modified fitting coefficients (include laplace transform)
  real(realk),intent(in) :: Ctmp2(NBA*nvirt*noccOut*nLaplace)
  !> The standard fitting coefficients 
  real(realk),intent(in) :: Calpha3(NBA*nvirt*noccOut)
  !> The W(alpha,beta) to be given as output
  real(realk),intent(inout) :: Walphabeta(nbasisAux*nbasisAux*nLaplace)
  logical,intent(in) :: TensorTiling3C
  !> Use the GPU ? 
  logical,intent(in) :: UseGPU
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  integer,intent(in) :: PairW
  !local variables
  integer :: nAuxMPI(numnodes),AuxMPIstartMy,iAuxMPIextraMy
  integer :: AuxMPIstartMPI,iAuxMPIextraMPI,inode,nbuf1
  integer(kind=long) :: nsizeW,nsize
  real(realk),pointer :: Cmpi(:),Wtmp(:)
  integer(kind=ls_mpik) :: node  

  IF(CollaborateWithSlaves)THEN
     IF(TensorTiling3C)THEN
        call lsquit('Walphabeta TensorTiling3C not implemented',-1)
     ELSE
        call BuildnAuxMPIUsedRI(nbasisAux,numnodes,nAuxMPI)
        call BuildnAuxMPIUsedRIinfo(nbasisAux,numnodes,mynum,&
             & AuxMPIstartMy,iAuxMPIextraMy)
     ENDIF
     nsizeW = nbasisAux*nbasisAux*nLaplace
     call ls_dzero8(Walphabeta,nsizeW)

     DO inode = 1,numnodes
        nbuf1 = nAuxMPI(inode)
        IF(mynum.EQ.inode-1)THEN
           node = mynum
           nsize = (nvirt*noccOut*i8)*nbuf1*i8
#ifdef VAR_MPI
           call time_start_phase( PHASE_IDLE )
           call lsmpi_barrier(infpar%lg_comm)
           call time_start_phase( PHASE_COMM )
           call ls_mpibcast(Calpha3,nsize,node,infpar%lg_comm)
           call time_start_phase( PHASE_WORK )
#endif
           nsizeW = (nbuf1*i8)*nbuf1*nLaplace*i8
           IF(use_bg_buf)THEN
              call mem_pseudo_alloc(Wtmp,nsizeW)
           ELSE
              call mem_alloc(Wtmp,nsizeW,'AuxRed:Wtmp')
           ENDIF
           call ConstructWalphabetaAuxRedOwn(Wtmp,NBA,nLaplace,&
                & nvirt,noccOut,Ctmp2,Calpha3,UseGPU,async_id,cublas_handle,&
                & PairW)
           call PlugWtmpIntoWfullOwn(Wtmp,NBA,nLaplace,Walphabeta,&
                & nbasisAux,AuxMPIstartMy,iAuxMPIextraMy)
           IF(use_bg_buf)THEN
              call mem_pseudo_dealloc(Wtmp)
           ELSE
              call mem_dealloc(Wtmp)
           ENDIF
        ELSE
           node = inode-1
           nsize = (nvirt*noccOut*i8)*nbuf1*i8
           nsizeW = (nbuf1*i8)*NBA*nLaplace*i8
           IF(use_bg_buf)THEN
              call mem_pseudo_alloc(Cmpi,nsize)
              call mem_pseudo_alloc(Wtmp,nsizeW)
           ELSE
              call mem_alloc(Cmpi,nsize,'AuxRed:Cmpi')
              call mem_alloc(Wtmp,nsizeW,'AuxRed:Wtmp')
           ENDIF
#ifdef VAR_MPI
           call time_start_phase( PHASE_IDLE )
           call lsmpi_barrier(infpar%lg_comm)
           call time_start_phase( PHASE_COMM )
           call ls_mpibcast(Cmpi,nsize,node,infpar%lg_comm)
           call time_start_phase( PHASE_WORK )
#endif
           !$acc enter data copyin(Cmpi) if(UseGPU) 
           call ConstructWalphabetaAuxRedMPI(Wtmp,NBA,nLaplace,&
                & nvirt,noccOut,Ctmp2,Cmpi,nbuf1,UseGPU,async_id,cublas_handle,PairW)
           IF(TensorTiling3C)THEN
              call lsquit('Walphabeta TensorTiling3C not implemented',-1)
           ELSE
              !$acc exit data delete(Cmpi) if(UseGPU) 
              call BuildnAuxMPIUsedRIinfo(nbasisAux,numnodes,inode-1,&
                   & AuxMPIstartMPI,iAuxMPIextraMPI)
           ENDIF
           call PlugWtmpIntoWfullMPI(Wtmp,NBA,nbuf1,nLaplace,Walphabeta,nbasisAux,&
                & AuxMPIstartMy,iAuxMPIextraMy,AuxMPIstartMPI,iAuxMPIextraMPI)
           IF(use_bg_buf)THEN
              call mem_pseudo_dealloc(Wtmp)
              call mem_pseudo_dealloc(Cmpi)
           ELSE
              call mem_dealloc(Wtmp)
              call mem_dealloc(Cmpi)
           ENDIF
        ENDIF
     ENDDO
  ELSE
     call ConstructWalphabetaAuxRedOwn(Walphabeta,nbasisAux,nLaplace,&
          & nvirt,noccOut,Ctmp2,Calpha3,UseGPU,async_id,cublas_handle,PairW)
  ENDIF
end subroutine ConstructWalphabetaAuxRed

!> \brief Add partial MPI W(alpha,beta) block to full W(alpha,beta) (own block)
!> \author Thomas Kjaergaard
!> \date 2016
subroutine PlugWtmpIntoWfullOwn(Wtmp,NBA,nLaplace,Walphabeta,nbasisAux,AuxMPIstartMy,iAuxMPIextraMy)
implicit none
integer,intent(in) :: NBA,nLaplace,nbasisAux,AuxMPIstartMy,iAuxMPIextraMy
real(realk),intent(in) :: Wtmp(NBA,NBA,nLaplace)
real(realk),intent(inout) :: Walphabeta(nbasisAux,nbasisAux,nLaplace)
!
integer :: i,j,l,n,o1,f1

o1 = AuxMPIstartMy
IF(iAuxMPIextraMy.EQ.0)THEN
   n=NBA
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(i,j,&
   !$OMP l) SHARED(o1,Walphabeta,n,nLaplace,Wtmp)
   do l=1,nLaplace
      do j=1,n
         do i=1,n
            Walphabeta(o1+i,o1+j,l) = Wtmp(i,j,l)
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO
ELSE
   n = NBA - 1
   f1 = iAuxMPIextraMy
   !$OMP PARALLEL DEFAULT(none) PRIVATE(i,j,&
   !$OMP l) SHARED(o1,f1,Walphabeta,n,nLaplace,Wtmp,NBA)

   !$OMP DO COLLAPSE(2) 
   do l=1,nLaplace
      do j=1,n
         do i=1,n
            Walphabeta(o1+i,o1+j,l) = Wtmp(i,j,l)
         enddo
         Walphabeta(f1,o1+j,l) = Wtmp(NBA,j,l)
      enddo
   enddo
   !$OMP END DO NOWAIT

   !$OMP DO
   do l=1,nLaplace
      do i=1,n
         Walphabeta(o1+i,f1,l) = Wtmp(i,NBA,l)
      enddo
      Walphabeta(f1,f1,l) = Wtmp(NBA,NBA,l)
   enddo
   !$OMP END DO

   !$OMP END PARALLEL
ENDIF
end subroutine PlugWtmpIntoWfullOwn

!> \brief Add partial MPI W(alpha,beta) block to full W(alpha,beta)
!> \author Thomas Kjaergaard
!> \date 2016
subroutine PlugWtmpIntoWfullMPI(Wtmp,NBA,NBAmpi,nLaplace,Walphabeta,nbasisAux,&
     & AuxMPIstartMy,iAuxMPIextraMy,AuxMPIstartMPI,iAuxMPIextraMPI)
implicit none
integer,intent(in) :: NBA,NBAmpi,nLaplace,nbasisAux,AuxMPIstartMy,iAuxMPIextraMy
integer,intent(in) :: AuxMPIstartMPI,iAuxMPIextraMPI
real(realk),intent(in) :: Wtmp(NBA,NBAmpi,nLaplace)
real(realk),intent(inout) :: Walphabeta(nbasisAux,nbasisAux,nLaplace)
!
integer :: i,j,l,n1,n2,o1,o2,f1,f2

o1 = AuxMPIstartMy
o2 = AuxMPIstartMPI
IF(iAuxMPIextraMy.EQ.0)THEN
   n1=NBA
   IF(iAuxMPIextraMPI.EQ.0)THEN
      n2=NBAmpi
      !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(i,j,&
      !$OMP l) SHARED(o1,o2,Walphabeta,n1,n2,nLaplace,Wtmp)
      do l=1,nLaplace
         do j=1,n2
            do i=1,n1
               Walphabeta(o1+i,o2+j,l) = Wtmp(i,j,l)
            enddo
         enddo
      enddo
      !$OMP END PARALLEL DO
   ELSE
      n2 = NBAmpi - 1
      f2 = iAuxMPIextraMPI
      !$OMP PARALLEL DEFAULT(none) PRIVATE(i,j,&
      !$OMP l) SHARED(o1,o2,Walphabeta,n1,n2,nLaplace,Wtmp,f2)

      !$OMP DO COLLAPSE(2) 
      do l=1,nLaplace
         do j=1,n2
            do i=1,n1
               Walphabeta(o1+i,o2+j,l) = Wtmp(i,j,l)
            enddo
         enddo
      enddo
      !$OMP END DO NOWAIT

      !$OMP DO COLLAPSE(2)
      do l=1,nLaplace
         do i=1,n1
            Walphabeta(o1+i,f2,l) = Wtmp(i,n2+1,l)
         enddo
      enddo
      !$OMP END DO

      !$OMP END PARALLEL
   ENDIF
ELSE
   n1 = NBA - 1
   f1 = iAuxMPIextraMy
   IF(iAuxMPIextraMPI.EQ.0)THEN
      n2=NBAmpi
      !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(i,&
      !$OMP j,l) SHARED(o1,o2,Walphabeta,n1,n2,nLaplace,Wtmp,f1)
      do l=1,nLaplace
         do j=1,n2
            do i=1,n1
               Walphabeta(o1+i,o2+j,l) = Wtmp(i,j,l)
            enddo
            Walphabeta(f1,o2+j,l) = Wtmp(n1+1,j,l)
         enddo
      enddo
      !$OMP END PARALLEL DO
   ELSE
      n2 = NBAmpi - 1
      f2 = iAuxMPIextraMPI
      !$OMP PARALLEL DEFAULT(none) PRIVATE(i,j,&
      !$OMP l) SHARED(o1,o2,Walphabeta,n1,n2,nLaplace,Wtmp,f1,f2)

      !$OMP DO COLLAPSE(2) 
      do l=1,nLaplace
         do j=1,n2
            do i=1,n1
               Walphabeta(o1+i,o2+j,l) = Wtmp(i,j,l)
            enddo
            Walphabeta(f1,o2+j,l) = Wtmp(n1+1,j,l)
         enddo
      enddo
      !$OMP END DO NOWAIT

      !$OMP DO
      do l=1,nLaplace
         do i=1,n1
            Walphabeta(o1+i,f2,l) = Wtmp(i,n2+1,l)
         enddo
         Walphabeta(f1,f2,l) = Wtmp(n1+1,n2+1,l)
      enddo
      !$OMP END DO 

      !$OMP END PARALLEL
   ENDIF
ENDIF
end subroutine PlugWtmpIntoWfullMPI

!> \brief Construct the W(alpha,beta) matrix used in the Auxiliary Reduction procedure (no MPI) 
!> \author Thomas Kjaergaard
!> \date 2016
subroutine ConstructWalphabetaAuxRedOwn(Wtmp,NBA,nLaplace,nvirt,nocc,&
     & Ctmp2,Calpha3,UseGPU,async_id,cublas_handle,PairW)
  implicit none
  !> number of auxiliary basis functions assigned to this node
  integer,intent(in) :: NBA
  !> number of laplace quadrature points 
  integer,intent(in) :: nLaplace
  !> number of virtual orbitals
  integer,intent(in) :: nvirt
  !> number of occupied orbitals
  integer,intent(in) :: nocc
  !> The modified fitting coefficients (include laplace transform)
  real(realk),intent(in) :: Ctmp2(NBA*nvirt*nocc*nLaplace)
  !> The standard fitting coefficients 
  real(realk),intent(in) :: Calpha3(NBA*nvirt*nocc)
  !> The W(alpha,beta) to be given as output
  real(realk),intent(inout) :: Wtmp(NBA*NBA*nLaplace)
  !> Use the GPU ? 
  logical,intent(in)     :: UseGPU
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  integer,intent(in) :: PairW
!debug
!  real(realk),intent(in) :: Ctmp2(NBA,nvirt*nocc,nLaplace)
!  real(realk),intent(in) :: Calpha3(NBA,nvirt*nocc)
!  real(realk),intent(inout) :: Wtmp(NBA,NBA,nLaplace)
  !local variables
  integer :: l,i,o,m,n,k,off1,off2,j,off1B,off2B,alpha,beta
  IF(PairW.EQ.0)THEN
     !$acc enter data create(Wtmp) if(UseGPU) 
     do l=1,nLaplace
        off1 = 1+(l-1)*NBA*nvirt*nocc
        off1B = l*NBA*nvirt*nocc
        off2 = 1+(l-1)*NBA*NBA
        off2B = l*NBA*NBA
        M =  NBA        !rows of Output Matrix
        N =  NBA        !columns of Output Matrix
        K =  nvirt*nocc !summation dimension
        IF(UseGPU)THEN
           call LS_DGEMM_ACC('N','T',M,N,K,1.0E0_8,Ctmp2(off1:off1B),M,&
                & Calpha3,N,0.0E0_8,Wtmp(off2:off2B),M,&
                & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                & async_id,cublas_handle)
        ELSE
           !W(alpha,beta,i) = Ctmp2(alpha,nvirt*nocc,l)*Calpha3(nvirt*nocc,beta)^T
           call dgemm('N','T',M,N,K,1.0E0_realk,Ctmp2(off1),M,Calpha3,N,0.0E0_realk,Wtmp(off2),M)
        ENDIF
     enddo
     !$acc exit data copyout(Wtmp) if(UseGPU) 
  ELSE
     IF(PairW.EQ.1)THEN
        CAll ConstructWalphabetaAuxRedOwnPairP(Wtmp,NBA,nLaplace,nvirt,nocc,&
             & Ctmp2,Calpha3,UseGPU,async_id,cublas_handle,RIMP2eosP)
     ELSE
        CAll ConstructWalphabetaAuxRedOwnPairQ(Wtmp,NBA,nLaplace,nvirt,nocc,&
             & Ctmp2,Calpha3,UseGPU,async_id,cublas_handle,RIMP2eosP)
     ENDIF
  ENDIF
end subroutine ConstructWalphabetaAuxRedOwn

!> \brief Construct the W(alpha,beta) matrix used in the Auxiliary Reduction procedure (no MPI) for P in PQ
!> \author Thomas Kjaergaard
!> \date 2016
subroutine ConstructWalphabetaAuxRedOwnPairP(Wtmp,NBA,nLaplace,nvirt,nocc,&
     & Ctmp2,Calpha3,UseGPU,async_id,cublas_handle,DoEosP)
  implicit none
  !> number of auxiliary basis functions assigned to this node
  integer,intent(in) :: NBA
  !> number of laplace quadrature points 
  integer,intent(in) :: nLaplace
  !> number of virtual orbitals
  integer,intent(in) :: nvirt
  !> number of occupied orbitals
  integer,intent(in) :: nocc
  !> The modified fitting coefficients (include laplace transform)
  real(realk),intent(in) :: Ctmp2(NBA*(nvirt*i8*nocc)*nLaplace)
  !> The standard fitting coefficients 
  real(realk),intent(in) :: Calpha3(NBA*nvirt*nocc)
  !> The W(alpha,beta) to be given as output
  real(realk),intent(inout) :: Wtmp(NBA*NBA*nLaplace)
  !> Use the GPU ? 
  logical,intent(in)     :: UseGPU
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  logical,intent(in) :: DoEosP(nocc)
  !
  integer :: l,i,o,m,n,k,off1,off2,j,off1B,off2B,alpha,beta

  !$acc enter data create(Wtmp) if(UseGPU) 

  !$ACC PARALLEL LOOP PRIVATE(l) firstprivate(nLaplace,NBA) &
  !$acc present(Wtmp)
  do l=1,NBA*NBA*nLaplace
     Wtmp(l) = 0.0E0_realk
  enddo
  !$ACC END PARALLEL LOOP 

  do l=1,nLaplace
     do i=1,nocc
        IF(DoEosP(i))THEN
           off1 = 1+(i-1)*NBA*nvirt+(l-1)*NBA*nvirt*nocc
           off1B = i*NBA*nvirt+(l-1)*NBA*nvirt*nocc
           off2 = 1+(l-1)*NBA*NBA
           off2B = l*NBA*NBA
           M =  NBA        !rows of Output Matrix
           N =  NBA        !columns of Output Matrix
           K =  nvirt      !summation dimension
           IF(UseGPU)THEN
              call LS_DGEMM_ACC('N','T',M,N,K,1.0E0_8,Ctmp2(off1:off1B),M,&
                   & Calpha3,N,1.0E0_8,Wtmp(off2:off2B),M,&
                   & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                   & async_id,cublas_handle)
           ELSE
              !W(alpha,beta,i) = Ctmp2(alpha,nvirt*nocc,l)*Calpha3(nvirt*nocc,beta)^T
              call dgemm('N','T',M,N,K,1.0E0_realk,Ctmp2(off1),M,Calpha3,N,1.0E0_realk,Wtmp(off2),M)
           ENDIF
        ENDIF
     enddo
  enddo
  !$acc exit data copyout(Wtmp) if(UseGPU) 

end subroutine ConstructWalphabetaAuxRedOwnPairP

!> \brief Construct the W(alpha,beta) matrix used in the Auxiliary Reduction procedure (no MPI) for P in PQ
!> \author Thomas Kjaergaard
!> \date 2016
subroutine ConstructWalphabetaAuxRedOwnPairQ(Wtmp,NBA,nLaplace,nvirt,nocc,&
     & Ctmp2,Calpha3,UseGPU,async_id,cublas_handle,DoEosP)
  implicit none
  !> number of auxiliary basis functions assigned to this node
  integer,intent(in) :: NBA
  !> number of laplace quadrature points 
  integer,intent(in) :: nLaplace
  !> number of virtual orbitals
  integer,intent(in) :: nvirt
  !> number of occupied orbitals
  integer,intent(in) :: nocc
  !> The modified fitting coefficients (include laplace transform)
  real(realk),intent(in) :: Ctmp2(NBA*(nvirt*i8*nocc)*nLaplace)
  !> The standard fitting coefficients 
  real(realk),intent(in) :: Calpha3(NBA*nvirt*nocc)
  !> The W(alpha,beta) to be given as output
  real(realk),intent(inout) :: Wtmp(NBA*NBA*nLaplace)
  !> Use the GPU ? 
  logical,intent(in)     :: UseGPU
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  logical,intent(in) :: DoEosP(nocc)
  !
  integer :: l,i,o,m,n,k,off1,off2,j,off1B,off2B,alpha,beta

  !$acc enter data create(Wtmp) if(UseGPU) 

  !$ACC PARALLEL LOOP PRIVATE(l) firstprivate(nLaplace,NBA) &
  !$acc present(Wtmp)
  do l=1,NBA*NBA*nLaplace
     Wtmp(l) = 0.0E0_realk
  enddo
  !$ACC END PARALLEL LOOP 

  do l=1,nLaplace
     do i=1,nocc
        IF(.NOT.DoEosP(i))THEN
           off1 = 1+(i-1)*NBA*nvirt+(l-1)*NBA*nvirt*nocc
           off1B = i*NBA*nvirt+(l-1)*NBA*nvirt*nocc
           off2 = 1+(l-1)*NBA*NBA
           off2B = l*NBA*NBA
           M =  NBA        !rows of Output Matrix
           N =  NBA        !columns of Output Matrix
           K =  nvirt      !summation dimension
           IF(UseGPU)THEN
              call LS_DGEMM_ACC('N','T',M,N,K,1.0E0_8,Ctmp2(off1:off1B),M,&
                   & Calpha3,N,1.0E0_8,Wtmp(off2:off2B),M,&
                   & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                   & async_id,cublas_handle)
           ELSE
              !W(alpha,beta,i) = Ctmp2(alpha,nvirt*nocc,l)*Calpha3(nvirt*nocc,beta)^T
              call dgemm('N','T',M,N,K,1.0E0_realk,Ctmp2(off1),M,Calpha3,N,1.0E0_realk,Wtmp(off2),M)
           ENDIF
        ENDIF
     enddo
  enddo
  !$acc exit data copyout(Wtmp) if(UseGPU) 

end subroutine ConstructWalphabetaAuxRedOwnPairQ

!> \brief Construct the W(alpha,beta) matrix used in the Auxiliary Reduction procedure (MPI) 
!> \author Thomas Kjaergaard
!> \date 2016
subroutine ConstructWalphabetaAuxRedMPI(Wtmp,NBA,nLaplace,nvirt,nocc,&
     & Ctmp2,Cmpi,NBAmpi,UseGPU,async_id,cublas_handle,PairW)
  implicit none
  !> number of auxiliary basis functions assigned to this node
  integer,intent(in) :: NBA
  !> number of laplace quadrature points 
  integer,intent(in) :: nLaplace
  !> number of virtual orbitals
  integer,intent(in) :: nvirt
  !> number of occupied orbitals
  integer,intent(in) :: nocc
  !> number of auxiliary basis functions recieved from another rank
  integer,intent(in) :: NBAmpi
  !> The modified fitting coefficients (include laplace transform)
  real(realk),intent(in) :: Ctmp2(NBA*nvirt*nocc*nLaplace)
  !> The standard fitting coefficients recieved from another rank
  real(realk),intent(in) :: Cmpi(NBAmpi*nvirt*nocc)
  !> The W(alpha,beta) to be given as output
  real(realk),intent(inout) :: Wtmp(NBA*NBAmpi*nLaplace)
  !> Use the GPU ? 
  logical,intent(in)     :: UseGPU
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  integer,intent(in) :: PairW
  !local variables
  integer :: i,o,m,n,k,off1,off2,j,l,off1B,off2B
  IF(PairW.EQ.0)THEN
     !$acc enter data create(Wtmp) if(UseGPU) 
     do i=1,nLaplace
        off1 = 1+(i-1)*NBA*nvirt*nocc
        off1B = i*NBA*nvirt*nocc
        off2 = 1+(i-1)*NBA*NBAmpi
        off2B = i*NBA*NBAmpi
        M =  NBA        !rows of Output Matrix
        N =  NBAmpi     !columns of Output Matrix
        K =  nvirt*nocc !summation dimension
        IF(UseGPU)THEN
           call LS_DGEMM_ACC('N','T',M,N,K,1.0E0_8,Ctmp2(off1:off1B),M,&
                & Cmpi,N,0.0E0_8,Wtmp(off2:off2B),M,&
                & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                & async_id,cublas_handle)
        ELSE
           !W(alpha,beta,i) = Ctmp2(alpha,nvirt*nocc,l)*Cmpi(nvirt*nocc,beta)^T
           call dgemm('N','T',M,N,K,1.0E0_realk,Ctmp2(off1),M,Cmpi,N,0.0E0_realk,Wtmp(off2),M)
        ENDIF
     enddo
     !$acc exit data copyout(Wtmp) if(UseGPU)      
  ELSE
     IF(PairW.EQ.1)THEN
        call ConstructWalphabetaAuxRedMPIpairP(Wtmp,NBA,nLaplace,nvirt,nocc,&
             & Ctmp2,Cmpi,NBAmpi,UseGPU,async_id,cublas_handle,RIMP2eosP)
     ELSE
        call ConstructWalphabetaAuxRedMPIpairQ(Wtmp,NBA,nLaplace,nvirt,nocc,&
             & Ctmp2,Cmpi,NBAmpi,UseGPU,async_id,cublas_handle,RIMP2eosP)
     ENDIF
  ENDIF

end subroutine ConstructWalphabetaAuxRedMPI

!> \brief Construct the W(alpha,beta) matrix used in the Auxiliary Reduction procedure (MPI) 
!> \author Thomas Kjaergaard
!> \date 2016
subroutine ConstructWalphabetaAuxRedMPIpairP(Wtmp,NBA,nLaplace,nvirt,nocc,&
     & Ctmp2,Cmpi,NBAmpi,UseGPU,async_id,cublas_handle,DoEosP)
  implicit none
  !> number of auxiliary basis functions assigned to this node
  integer,intent(in) :: NBA
  !> number of laplace quadrature points 
  integer,intent(in) :: nLaplace
  !> number of virtual orbitals
  integer,intent(in) :: nvirt
  !> number of occupied orbitals
  integer,intent(in) :: nocc
  !> number of auxiliary basis functions recieved from another rank
  integer,intent(in) :: NBAmpi
  !> The modified fitting coefficients (include laplace transform)
  real(realk),intent(in) :: Ctmp2(NBA*nvirt*nocc*nLaplace)
  !> The standard fitting coefficients recieved from another rank
  real(realk),intent(in) :: Cmpi(NBAmpi*nvirt*nocc)
  !> The W(alpha,beta) to be given as output
  real(realk),intent(inout) :: Wtmp(NBA*NBAmpi*nLaplace)
  !> Use the GPU ? 
  logical,intent(in)     :: UseGPU
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  logical,intent(in) :: DoEosP(nocc)
  !local variables
  integer :: i,o,m,n,k,off1,off2,j,l,off1B,off2B,alpha,beta

  !$acc enter data create(Wtmp) if(UseGPU) 

  !$ACC PARALLEL LOOP PRIVATE(l) firstprivate(nLaplace,NBA,NBAmpi) &
  !$acc present(Wtmp)
  do l=1,NBA*NBAmpi*nLaplace
     Wtmp(l) = 0.0E0_realk
  enddo
  !$ACC END PARALLEL LOOP 

  do l=1,nLaplace
     do i=1,nocc
        IF(DoEosP(i))THEN
           off1 = 1+(i-1)*NBA*nvirt+(l-1)*NBA*nvirt*nocc
           off1B = i*NBA*nvirt+(l-1)*NBA*nvirt*nocc
           off2 = 1+(l-1)*NBA*NBAmpi
           off2B = l*NBA*NBAmpi
           M =  NBA        !rows of Output Matrix
           N =  NBAmpi     !columns of Output Matrix
           K =  nvirt      !summation dimension
           IF(UseGPU)THEN
              call LS_DGEMM_ACC('N','T',M,N,K,1.0E0_8,Ctmp2(off1:off1B),M,&
                   & Cmpi,N,1.0E0_8,Wtmp(off2:off2B),M,&
                   & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                   & async_id,cublas_handle)
           ELSE
              !W(alpha,beta,i) = Ctmp2(alpha,nvirt*nocc,l)*Cmpi(nvirt*nocc,beta)^T
              call dgemm('N','T',M,N,K,1.0E0_realk,Ctmp2(off1),M,Cmpi,N,1.0E0_realk,Wtmp(off2),M)
           ENDIF
        ENDIF
     enddo
  enddo
  !$acc exit data copyout(Wtmp) if(UseGPU) 
end subroutine ConstructWalphabetaAuxRedMPIpairP

!> \brief Construct the W(alpha,beta) matrix used in the Auxiliary Reduction procedure (MPI) 
!> \author Thomas Kjaergaard
!> \date 2016
subroutine ConstructWalphabetaAuxRedMPIpairQ(Wtmp,NBA,nLaplace,nvirt,nocc,&
     & Ctmp2,Cmpi,NBAmpi,UseGPU,async_id,cublas_handle,DoEosP)
  implicit none
  !> number of auxiliary basis functions assigned to this node
  integer,intent(in) :: NBA
  !> number of laplace quadrature points 
  integer,intent(in) :: nLaplace
  !> number of virtual orbitals
  integer,intent(in) :: nvirt
  !> number of occupied orbitals
  integer,intent(in) :: nocc
  !> number of auxiliary basis functions recieved from another rank
  integer,intent(in) :: NBAmpi
  !> The modified fitting coefficients (include laplace transform)
  real(realk),intent(in) :: Ctmp2(NBA*nvirt*nocc*nLaplace)
  !> The standard fitting coefficients recieved from another rank
  real(realk),intent(in) :: Cmpi(NBAmpi*nvirt*nocc)
  !> The W(alpha,beta) to be given as output
  real(realk),intent(inout) :: Wtmp(NBA*NBAmpi*nLaplace)
  !> Use the GPU ? 
  logical,intent(in)     :: UseGPU
  !> cublas handle for use with GPU
  type(c_ptr),intent(in) :: cublas_handle
  !> async id for use with GPU
#ifdef VAR_OPENACC
  integer(kind=acc_handle_kind),intent(in) :: async_id
#else
  integer,intent(in) :: async_id
#endif
  logical,intent(in) :: DoEosP(nocc)
  !local variables
  integer :: i,o,m,n,k,off1,off2,j,l,off1B,off2B,alpha,beta

  !$acc enter data create(Wtmp) if(UseGPU) 

  !$ACC PARALLEL LOOP PRIVATE(l) firstprivate(nLaplace,NBA,NBAmpi) &
  !$acc present(Wtmp)
  do l=1,NBA*NBAmpi*nLaplace
     Wtmp(l) = 0.0E0_realk
  enddo
  !$ACC END PARALLEL LOOP 

  do l=1,nLaplace
     do i=1,nocc
        IF(.NOT.DoEosP(i))THEN
           off1 = 1+(i-1)*NBA*nvirt+(l-1)*NBA*nvirt*nocc
           off1B = i*NBA*nvirt+(l-1)*NBA*nvirt*nocc
           off2 = 1+(l-1)*NBA*NBAmpi
           off2B = l*NBA*NBAmpi
           M =  NBA        !rows of Output Matrix
           N =  NBAmpi     !columns of Output Matrix
           K =  nvirt      !summation dimension
           IF(UseGPU)THEN
              call LS_DGEMM_ACC('N','T',M,N,K,1.0E0_8,Ctmp2(off1:off1B),M,&
                   & Cmpi,N,1.0E0_8,Wtmp(off2:off2B),M,&
                   & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),&
                   & async_id,cublas_handle)
           ELSE
              !W(alpha,beta,i) = Ctmp2(alpha,nvirt*nocc,l)*Cmpi(nvirt*nocc,beta)^T
              call dgemm('N','T',M,N,K,1.0E0_realk,Ctmp2(off1),M,Cmpi,N,1.0E0_realk,Wtmp(off2),M)
           ENDIF
        ENDIF
     enddo
  enddo
  !$acc exit data copyout(Wtmp) if(UseGPU) 
end subroutine ConstructWalphabetaAuxRedMPIpairQ

!> \brief E = sum_{l,alpha,beta} W_P(alpha,beta,l)*W_Q(alpha,beta,l)*weight(l)
!> \author Thomas Kjaergaard
!> \date 2016
subroutine EpqFromWalphaPQ(WalphabetaP,WalphabetaQ,NBA,nLaplace,LaplaceW,EnergySOS)
  implicit none
  integer,intent(in) :: NBA,nLaplace
  real(realk),intent(in) :: WalphabetaP(NBA*NBA,nLaplace),WalphabetaQ(NBA*NBA,nLaplace)
  real(realk),intent(in) :: LaplaceW(nLaplace)
  real(realk),intent(inout) :: EnergySOS
  !local variables
  integer :: i,j
  EnergySOS = 0.0E0_realk
  !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(i,j) SHARED(WalphabetaP,&
  !$OMP WalphabetaQ,NBA,nLaplace,LaplaceW) REDUCTION(+:EnergySOS)
  do i=1,nLaplace
     do j=1,NBA*NBA
        EnergySOS = EnergySOS + WalphabetaP(j,i)*WalphabetaQ(j,i)*LaplaceW(i)
     end do
  enddo
  !$OMP END PARALLEL DO
  EnergySOS = 2.0E0_realk*EnergySOS
end subroutine EpqFromWalphaPQ

!> \brief E(alpha,beta) = sum_l W(alpha,beta,l)*W(alpha,beta,l)*weight(l)
!> \author Thomas Kjaergaard
!> \date 2016
subroutine ConstructEalphabetaAuxRed(Ealphabeta,Walphabeta,NBA,nLaplace,LaplaceW)
  implicit none
  integer,intent(in) :: NBA,nLaplace
  real(realk),intent(in) :: Walphabeta(NBA*NBA,nLaplace),LaplaceW(nLaplace)
  real(realk),intent(inout) :: Ealphabeta(NBA*NBA)
  !local variables
  integer :: i,j
  !$OMP PARALLEL DO DEFAULT(none) PRIVATE(i,j) SHARED(Ealphabeta,Walphabeta,&
  !$OMP NBA,nLaplace,LaplaceW)
  do i=1,nLaplace
     do j=1,NBA*NBA
        Ealphabeta(j)= Ealphabeta(j) + Walphabeta(j,i)*Walphabeta(j,i)*LaplaceW(i)
     end do
  enddo
  !$OMP END PARALLEL DO
end subroutine ConstructEalphabetaAuxRed

!> \brief E(beta) = sum_alpha E(alpha,beta)
!> \author Thomas Kjaergaard
!> \date 2016
subroutine ConstructEalphaAuxRed(Ealpha,Ealphabeta,nbasisAux)
  implicit none
  integer,intent(in) :: nbasisAux
  real(realk),intent(in) :: Ealphabeta(nbasisAux,nbasisAux)
  real(realk),intent(inout) :: Ealpha(nbasisAux)
  !
  integer :: i,j
  real(realk) :: tmp
  real(realk) :: Ealpha2(nbasisAux)

  !$OMP PARALLEL DO DEFAULT(none) PRIVATE(i,j,&
  !$OMP tmp) SHARED(Ealphabeta,Ealpha,nbasisAux)
  do i=1,nbasisAux
     tmp = 0.0E0_realk
     do j=1,nbasisAux
        tmp = tmp + Ealphabeta(i,j)
     enddo
     Ealpha(i) = tmp
  enddo
  !$OMP END PARALLEL DO

!  do i=1,nbasisAux
!     tmp = 0.0E0_realk
!     do j=1,nbasisAux
!        tmp = tmp + Ealphabeta(j,i)
!     enddo
!     Ealpha2(i) = tmp
!  enddo
 
end subroutine ConstructEalphaAuxRed

!> \brief Find important auxiliary functions
!> \author Thomas Kjaergaard
!> \date 2016
subroutine FindnImportantAux(EalphaIndex,Ealpha,nbasisAux,nImportantAux)
  implicit none
  integer,intent(in) :: nbasisAux
  integer,intent(inout) :: nImportantAux
  integer,intent(in) :: EalphaIndex(nbasisAux)
  real(realk),intent(in) :: Ealpha(nbasisAux)
  integer :: j,i,k
  real(realk) :: E,DeltaE
  E = 0 
  j=0
  !start from the least important
  !while the accumulated energy contribution are less then threshold
  !then remove auxiliary orbitals. 
  do i=nbasisAux,1,-1
     DeltaE = Ealpha(i) 
!     print*,'E=',E,' DeltaE=',DeltaE,' iterations=',i
!     WRITE(DECinfo%output,*)'E=',E,' DeltaE=',DeltaE,' iterations=',i
     IF(E + DeltaE.GT.DECinfo%AuxReductionThresh*DECinfo%FOT)THEN 
        EXIT
     ENDIF
     j=j+1 !remove this orbital 
     E = E + DeltaE
  enddo
  nImportantAux = nbasisAux-j
end subroutine FindnImportantAux

!> \brief Ensure that a full shell of basis functions(think px,py,pz) is kept if 1 function in shell is kept(like py).
!> \author Thomas Kjaergaard
!> \date 2016
subroutine AddAuxToCompleteShells(ls,auxbasis_idx,nImportantAux,EalphaIndex,nbasisAux)
  implicit none
  TYPE(LSITEM)       :: LS
  integer,intent(in) :: nbasisAux
  integer,intent(inout) :: nImportantAux
  integer,intent(inout) :: auxbasis_idx(nbasisAux)
  integer,intent(inout) :: EalphaIndex(nbasisAux)
  !
  logical :: WhichAux(nbasisAux),ContainOrb
  integer :: i,j,iOrbitalIndex,iB,r,icharge,itype,nangmom
  integer :: kmult,ang,iK,iOrb,iOrbitalIndexSS,nOrb
  
  do i=1,nbasisAux
     WhichAux(i) = .FALSE.
  enddo
  do j=1,nImportantAux
     i = EalphaIndex(j)
     WhichAux(i) = .TRUE.
  enddo

  iOrbitalIndex = 0 
  iB=AuxBasParam
  r = ls%input%basis%binfo(IB)%labelindex
  DO i=1,ls%input%molecule%natoms
   if(r == 0) then            
      icharge = int(ls%input%molecule%atom(i)%charge)
      itype = ls%input%basis%binfo(iB)%chargeindex(icharge)
   else
      itype = ls%input%molecule%atom(i)%idtype(r)
   end if
   nangmom = ls%input%basis%binfo(iB)%ATOMTYPE(itype)%nAngmom

!   nOrb = 0 
!   do ang = 1,nAngmom
!      nOrb = nOrb + ls%input%basis%binfo(iB)%ATOMTYPE(Itype)%SHELL(ang)%norb
!   enddo
!   DO iOrb = 1,nOrb
      
   kmult = 1
   do ang = 0,nAngmom-1
      nOrb = ls%input%basis%binfo(iB)%ATOMTYPE(itype)%SHELL(ang+1)%norb
      do iOrb = 1,nOrb
         ContainOrb = .FALSE.
         iOrbitalIndexSS = iOrbitalIndex
         do iK = 1,kmult
            iOrbitalIndex = iOrbitalIndex + 1
            IF(WhichAux(iOrbitalIndex)) ContainOrb = .TRUE.
         enddo
         IF(ContainOrb)THEN
            iOrbitalIndex = iOrbitalIndexSS
            do iK = 1,kmult
               iOrbitalIndex = iOrbitalIndex + 1
               IF(WhichAux(iOrbitalIndex))THEN
                  !do nothing
               ELSE
                  !add orbital
!                  print*,'add orbital iOrbitalIndex',iOrbitalIndex
!                  print*,'of Charge=',int(ls%input%molecule%atom(i)%charge)
!                  print*,'ang = ',ang

                  WhichAux(iOrbitalIndex) = .TRUE.
                  nImportantAux = nImportantAux + 1
               ENDIF
            enddo
         ENDIF
      enddo
      kmult = kmult + 2
   enddo
  ENDDO

  i=0
  do j=1,nbasisAux
     IF(WhichAux(j))THEN
        i = i + 1
        EalphaIndex(i) = j
     ENDIF
  enddo

end subroutine AddAuxToCompleteShells

!> \brief get device memory - wrapper to get_dev_mem
!> \author Thomas Kjaergaard
!> \date 2016
subroutine get_device_mem(total_gpu,free_gpu)
#ifdef VAR_OPENACC
  integer(c_size_t) :: total_gpu,free_gpu ! total and free gpu mem in bytes
#else
  integer :: total_gpu,free_gpu
#endif

  IF(DECinfo%gpu_memory.GT.0.0E0_realk)THEN
     !GPU device memory (in GB) set using .GPU_MEMORY keyword
     total_gpu = DECinfo%gpu_memory*1.0E9_realk
     free_gpu = total_gpu 
     print*,'from input total_gpu',total_gpu
  ELSE
#ifdef VAR_OPENACC
     total_gpu = 0 
     free_gpu = 0 
     !determin memory on GPU device in bytes
     call get_dev_mem(total_gpu,free_gpu)
     print*,'total_gpu',total_gpu
#else
     call lsquit('Use .GPU_MEMORY to specify device mem',-1)
#endif
  ENDIF
end subroutine get_device_mem

end module rimp2_module

#ifdef VAR_MPI
!> \brief MPI Slave routine for RIMP2_integrals_and_amplitudes_energy.
!> The slave gets fragment information and other information from master rank,
!> then calls MP2_RI_EnergyContribution its specific components
!> \author Thomas Kjaergaard
!> \March 2014
subroutine RIMP2_integrals_and_amplitudes_slave()
   use precision
   use infpar_module
   use dec_typedef_module
   use lstiming
   ! DEC DEPENDENCIES (within deccc directory)  
   ! *****************************************
   use lsmpi_bcast, only: ls_mpibcast
   use decmpi_module, only: mpi_communicate_mp2_int_and_amp
   use rimp2_module,only: RIMP2_integrals_and_amplitudes
   use tensor_interface_module, only: tensor
   implicit none
   !> Fragment information
   type(decfrag) :: MyFragment
   !> Batch sizes
   type(mp2_batch_construction) :: bat
   !> Integrals for occ EOS: (d j|c i) in the order (d,j,c,i) [see notation inside]
   type(tensor) :: goccEOS
   !> Amplitudes for occ EOS in the order (d,j,c,i) [see notation inside]
   type(tensor) :: toccEOS
   !> Integrals for virt EOS: (b l|a k) in the order (b,l,a,k) [see notation inside]
   type(tensor) :: gvirtEOS
   !> Amplitudes for virt EOS in the order (b,l,a,k) [see notation inside]
   type(tensor) :: tvirtEOS
   !> Occ EOS integrals (d j | i k) in the order (d,j,i,k)  
   type(tensor) :: djik  !V_aos*O_eos*O_eos*O_aos
   !> Virt EOS integrals (b l | a d) in the order (b,l,a,d)  
   type(tensor) :: blad  !V_eos*O_aos*V_eos*V_aos
   !> Calculate intgrals for first order MP2 properties?
   logical :: first_order

   ! Receive fragment structure and other information from master rank
   ! *****************************************************************
   call time_start_phase( PHASE_COMM)
   call mpi_communicate_mp2_int_and_amp(MyFragment,bat,first_order,.true.)
   call time_start_phase( PHASE_WORK)
   IF(first_order)THEN
      call RIMP2_integrals_and_amplitudes(MyFragment,&
         & goccEOS,toccEOS,gvirtEOS,tvirtEOS,djik,blad)
   ELSE
      ! Calculate contribution to integrals/amplitudes for slave
      ! ********************************************************
      call RIMP2_integrals_and_amplitudes(MyFragment,&
         & goccEOS,toccEOS,gvirtEOS,tvirtEOS)
   ENDIF

end subroutine RIMP2_integrals_and_amplitudes_slave

!> \brief MPI Slave routine for RIMP2_integrals_and_amplitudes_energy.
!> The slave gets fragment information and other information from master rank,
!> then calls MP2_RI_EnergyContribution its specific components
!> \author Thomas Kjaergaard
!> \March 2014
subroutine SOSRIMP2_energy_slave()
   use precision
   use infpar_module
   use dec_typedef_module
   use lstiming
   ! DEC DEPENDENCIES (within deccc directory)  
   ! *****************************************
   use lsmpi_bcast, only: ls_mpibcast
   use decmpi_module, only: mpi_communicate_mp2_int_and_amp
   use rimp2_module,only: sosrimp2_energy
   use tensor_interface_module, only: tensor
   implicit none
   !> Fragment information
   type(decfrag) :: MyFragment
   !> Batch sizes
   type(mp2_batch_construction) :: bat
   !> Calculate intgrals for first order MP2 properties?
   logical :: first_order

   ! Receive fragment structure and other information from master rank
   ! *****************************************************************
   call time_start_phase( PHASE_COMM)
   call mpi_communicate_mp2_int_and_amp(MyFragment,bat,first_order,.true.)
   call time_start_phase( PHASE_WORK)
   call SOSRIMP2_energy(MyFragment)
end subroutine SOSRIMP2_energy_slave

subroutine RIMP2F12_Ccoupling_energy_slave()
   use precision
   use memory_handling
   use infpar_module
   use dec_typedef_module
   use lstiming
   ! DEC DEPENDENCIES (within deccc directory)  
   ! *****************************************
   use decmpi_module, only: mpi_communicate_mp2_int_and_amp
   use rimp2_module,only: RIMP2F12_Ccoupling_energy
   use lsmpi_type
   use lsmpi_bcast, only: ls_mpibcast
   use memory_handling
   implicit none
   !> Atomic fragment (or pair fragment)
   type(decfrag) :: MyFragment
   !> The RI-MP2-F12 Ccoupling F12 energy contribution
   real(realk) :: EnergyF12Ccoupling
   !> Batch sizes
   type(mp2_batch_construction) :: bat
   !> Calculate intgrals for first order MP2 properties?
   logical :: first_order
   integer :: ncabs(2)
   !> Fragment 1 in the pair fragment
   type(decfrag) :: Fragment1
   !> Fragment 2 in the pair fragment
   type(decfrag) :: Fragment2
   !> Logical variable to check if this is a pair fragment
   logical :: dopair
   ! *******************************************************************
   !  Receive fragment structure and other information from master rank
   ! *******************************************************************
   call time_start_phase( PHASE_COMM)
   call mpi_communicate_mp2_int_and_amp(MyFragment,bat,first_order,.true.)
   ncabs(1) = size(MyFragment%Ccabs,1)
   ncabs(2) = size(MyFragment%Ccabs,2)
   call ls_mpibcast(ncabs,2,infpar%master,infpar%lg_comm)
   call mem_alloc(MyFragment%Ccabs,ncabs(1),ncabs(2))
   call ls_mpibcast(MyFragment%Ccabs,ncabs(1),ncabs(2),infpar%master,infpar%lg_comm)  
   call time_start_phase( PHASE_WORK)

#ifdef VAR_MPI
   call ls_mpibcast(dopair,infpar%master,infpar%lg_comm)
   if(dopair) then
      call RIMP2F12_Ccoupling_energy(MyFragment,EnergyF12Ccoupling,Fragment1,Fragment2)
   else
      call RIMP2F12_Ccoupling_energy(MyFragment,EnergyF12Ccoupling)
   endif
#endif

   !  call mem_dealloc(MyFragment%Ccabs) 
end subroutine RIMP2F12_Ccoupling_energy_slave

subroutine PerformAuxReduction_slave()
   use precision
   use infpar_module
   use dec_typedef_module
   use lstiming
   ! DEC DEPENDENCIES (within deccc directory)  
   ! *****************************************
   use decmpi_module, only: mpi_communicate_MyFragment
   use rimp2_module,only: PerformAuxReduction
   use lsmpi_type
   use dec_fragment_utils,only: atomic_fragment_free
   implicit none
   !> Atomic fragment (or pair fragment)
   type(decfrag) :: MyFragment
   ! *******************************************************************
   !  Receive fragment structure from master rank
   ! *******************************************************************
   call time_start_phase( PHASE_COMM)
   call mpi_communicate_MyFragment(MyFragment)
   call time_start_phase( PHASE_WORK)

#ifdef VAR_MPI
   call PerformAuxReduction(MyFragment)
#endif
   call atomic_fragment_free(MyFragment)

 end subroutine PerformAuxReduction_slave
#endif
