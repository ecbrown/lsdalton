!> @file
!> Two-electron integrals and amplitudes for RI-MP2.
!> \ author Thomas Kjaergaard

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
use IchorErimoduleHost
use background_buffer_module
use tensor_interface_module
use reorder_frontend_module
use papi_module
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
use iso_c_binding
#ifdef VAR_OPENACC
use openacc
#endif
use gpu_interfaces

private

public :: decnp_RIMP2_integrals_and_amplitudes,&
   & RIMP2_integrals_and_amplitudes, RIMP2F12_Ccoupling_energy,&
   & PerformAuxReduction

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
   !FIXME : Memory Usage RIMP2MEM, 
   !FIXME : nAux distribution better - for better load balancing - split atoms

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
   real(realk),pointer :: OccContribsFull(:),VirtContribsFull(:),Calpha_debug(:,:,:)
   real(realk),pointer :: occ_tmp(:),virt_tmp(:),ABdecomp(:,:),CDIAGoccALL(:,:)
   real(realk),pointer :: CvirtAOS(:,:),CvirtEOS(:,:),CoccTmp(:,:),CDIAGoccALLcf(:,:)
   real(realk),pointer :: TauOcc(:,:),TauVirt(:,:)
   logical :: ABdecompCreate,useGPU
   integer,pointer :: IPVT(:)
   integer,pointer :: nbasisAuxMPI(:),startAuxMPI(:,:),AtomsMPI(:,:),nAtomsMPI(:),nAuxMPI(:,:)
   TYPE(MOLECULARORBITALINFO) :: orbitalInfo
   real(realk), pointer   :: work1(:),Etmp2222(:)
   real(realk)            :: RCOND
   integer(kind=ls_mpik)  :: COUNT,TAG,IERR,request,Receiver,sender,J,COUNT2
   real(realk) :: TS,TE,TS2,TE2,TS3,TE3,CPUTIME,WALLTIMESTART,WALLTIMEEND,WTIME
   real(realk) :: tcpu_start,twall_start, tcpu_end,twall_end,MemEstimate
   real(realk) :: MemStep1,MemStep2,MemStep3,TS4,TE4,MaxMemoryUsageGB
   integer ::CurrentWait(2),nAwaitDealloc,iAwaitDealloc,oldAORegular,oldAOdfAux
   integer :: MaxVirtSize,nTiles,offsetV,offset,MinAuxBatch
   integer(kind=long) :: incremChaIn,incremLogIn,incremDPIn,incremIntegerIn
   integer :: noccOut,nvirtOut,MaxOccSize,offsetO
   logical :: useAlphaCD5,useAlphaCD6,ChangedDefault,first_order,PerformTiling
   logical :: use_bg_buf,PerformLaplace
   integer(kind=ls_mpik)  :: request5,request6
   real(realk) :: phase_cntrs(nphases),bytes_to_alloc,MinMem
   integer(kind=long) :: nSize,nsize1,nsize2,nsize3,nbasisAux8
   integer(kind=long) :: nocc8,nvirt8,noccEOS8,nbasis8,nvirtEOS8,nocctot8
   integer(kind=long) :: SaveMaxMemoryUsage
   character :: intspec(5)
   TYPE(MoleculeInfo),pointer :: molecule1,molecule2,molecule3,molecule4
   !Laplace values
   integer,parameter :: nLaplace=10
   real(realk),parameter,dimension(10) :: LaplaceAmp = (/ -0.003431, &
      & -0.023534, -0.088984, -0.275603, -0.757121, -1.906218, -4.485611, &
      & -10.008000, -21.491075, -45.877205 /)
   ! OpenACC cannot for some reason copyin a parameter
   !  real(realk),parameter,dimension(10) :: LaplaceW = (/ 0.009348, &
   !       & 0.035196, 0.107559, 0.293035, 0.729094, 1.690608, 3.709278, &
   !       & 7.810243, 16.172017, 35.929402 /)
   real(realk),pointer :: LaplaceW(:)   
   ! cublas stuff
   type(c_ptr), target :: handle_cptr
   type(c_ptr) :: cublas_handle
   integer*4 :: stat
   !> async handle
#ifdef VAR_OPENACC
   integer(kind=acc_handle_kind) :: async_id
   integer(kind=long) :: nDataTransfer,nGpuFLOPS,DataRatio
#ifdef VAR_PGF90
   integer*4, external :: acc_set_cuda_stream
#endif
   integer(c_size_t) :: total_gpu,free_gpu ! total and free gpu mem in bytes
#else
   integer :: async_id
#endif
#ifdef VAR_PAPI
   integer(8) :: papiflops
   integer :: eventset2
#endif
#ifdef VAR_MPI
   INTEGER(kind=ls_mpik) :: HSTATUS
   CHARACTER*(MPI_MAX_PROCESSOR_NAME) ::  HNAME
   TAG = 1319
#endif  
#ifdef VAR_PAPI
   CALL LS_GETTIM(CPUTIME,WALLTIMESTART)
   call myPAPI_start(eventset2)
#endif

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

   !==================================================================
   ! Background memory buffering 
   !==================================================================
   use_bg_buf = .FALSE.
#ifdef VAR_MPI
   IF(DECinfo%use_bg_buffer) use_bg_buf = mem_is_background_buf_init()
#endif

   IF(DECinfo%MemDebugPrint)THEN
      WRITE(DECinfo%output,*)'RIMP2meminfo: Memory Before RIMP2 '
      IF(use_bg_buf)THEN
         WRITE(DECinfo%output,*)'RIMP2meminfo: Memory in Background Buffer=',mem_get_bg_buf_free()*8.0E-9_realk,' GB'
         call printBGinfo()     
      ELSE
         MemInGBCollected = 0.0E0_realk
         call get_currently_available_memory(MemInGBCollected)  
         WRITE(DECinfo%output,*)'RIMP2meminfo: Memory available=',MemInGBCollected,' GB'
      ENDIF
   ENDIF

   IF(present(djik))THEN
      IF(present(blad))THEN
         first_order=.TRUE. !first order integrals are required
      ELSE
         call lsquit('RIMP2 prog error: djik is present but blad is not',-1)
      ENDIF
   ELSE
      first_order=.FALSE.     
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
   nocctot8 = nocctot

   IF(DECinfo%RIMP2_Laplace)THEN      
      !IF(MyFragment%PairEsti)THEN
      !   Reduce number of Laplace Points
      !ELSE
      !   nLaplace = DECinfo%RIMP2_nLaplace
      !ENDIF
      !In the case that noccEOS*noccEOS*nLaplace > nocc*nocc 
      !the laplace is not an advantage and we deactivate Laplace
      IF(noccEOS*noccEOS*nLaplace .GT. nocc*nocc)THEN
         PerformLaplace = .TRUE.
      ELSE
         PerformLaplace = .FALSE.
      ENDIF
   ELSE
      PerformLaplace = .FALSE.
   ENDIF

   IF(PerformLaplace)THEN
      call mem_alloc(LaplaceW,nLaplace,'RIMP2:LaplaceW')
      LaplaceW = (/ 0.009348, &
         & 0.035196, 0.107559, 0.293035, 0.729094, 1.690608, 3.709278, &
         & 7.810243, 16.172017, 35.929402 /)
   ENDIF

   ! For frozen core energy calculation, we never need core orbitals
   ! (but we do if first order integrals are required)
   if(DECinfo%frozencore .and. (.not. first_order)) nocctot = nocc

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
   nDataTransfer = nocctot8*nvirt8*nbasisAux8/numnodes
   IF(PerformLaplace)THEN
      nGpuFLOPS = noccEOS8*nocc8*nvirt8*nbasisAux8/numnodes +&
           &      noccEOS8*nvirt8*nvirt8*nbasisAux8/numnodes+&
           &      noccEOS8*noccEOS8*nvirt8*nvirt8*nbasisAux8/numnodes
   ELSE
      nGpuFLOPS = nocc8*nocc8*nvirt8*nvirt8*nbasisAux8/numnodes
   ENDIF
   DataRatio = 1000_long !assume data transfer is 1000 slower than a FLOP
   IF(nGpuFLOPS.LT.DataRatio*nDataTransfer) UseGPU = .FALSE.
#endif

   IF(nBasisAux.EQ.0)THEN
      WRITE(DECinfo%output,'(1X,A)')'RIMP2MEM: Warning no Aux basis have been chosen for RIMP2, Using Regular'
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
      IF(DECinfo%MemDebugPrint)THEN
         nsize=nocc+nvirt+nocc*noccEOS+nvirt*nvirt+nvirt*nvirtEOS+nocc*nocc
         IF(first_order)THEN
            nsize = nsize + nbasis*nvirt + nbasis*nvirtEOS + nbasis*noccEOS + nbasis*nocctot
         ENDIF
         if(fc) then
            nsize = nsize + nocctot*nocctot+nbasis*nocctot
         endif
         nsize = nsize + nbasisAux8*nbasisAux8
         !        print*,'SLAVE Before Allocation of EVocc etc. nsize=',nsize
         !        call stats_globalmem(6)
      ENDIF
      IF(use_bg_buf)THEN
         !        IF(DECinfo%MemDebugPrint)call printBGinfo()
         !        IF(DECinfo%MemDebugPrint)print*,'BG: alloc EVocc etc. ',nsize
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
      !     IF(DECinfo%MemDebugPrint)THEN
      !        print*,'SLAVE After Allocation of EVocc etc. nsize=',nsize
      !        call stats_globalmem(6)
      !     ENDIF
   ENDIF

   noccOut = noccEOS
   if (DECinfo%DECNP) noccOut = nocc
   dimocc = [nvirt,noccOut,nvirt,noccOut]   ! Output order

   IF(use_bg_buf)THEN
      !Due to the push pull mechanisme we must deallocate in the 
      !reverse order we allocate - which means I need to allocate these
      !quantities before I allocate anything else in the background buffer

      !deallocated in fragment_energy.F90 line 663 (April 2015)
      if(first_order) then
         dimvirt = [nvirtEOS,nocc,nvirtEOS,nvirt]   
         IF(DECinfo%MemDebugPrint)call printBGinfo()
         IF(DECinfo%MemDebugPrint)print*,'BG: alloc tensor blad(',dimvirt(1)*dimvirt(2)*dimvirt(3)*dimvirt(4),')'
         call tensor_ainit(blad,dimvirt,4,bg=.TRUE.)
         dimvirt = [nvirt,noccEOS,noccEOS,nocctot]   
         IF(DECinfo%MemDebugPrint)call printBGinfo()
         IF(DECinfo%MemDebugPrint)print*,'BG: alloc tensor djik(',dimvirt(1)*dimvirt(2)*dimvirt(3)*dimvirt(4),')'
         call tensor_ainit(djik,dimvirt,4,bg=.TRUE.)
      endif
      if (.not.DECinfo%DECNP) then
         !deallocated in fragment_energy.F90 line 677 (April 2015)
         dimvirt = [nvirtEOS,nocc,nvirtEOS,nocc]    
         IF(DECinfo%MemDebugPrint)call printBGinfo()
         IF(DECinfo%MemDebugPrint)print*,'BG: alloc tensor tvirtEOS(',dimvirt(1)*dimvirt(2)*dimvirt(3)*dimvirt(4),')'
         call tensor_ainit(tvirtEOS,dimvirt,4,bg=.TRUE.)
         dimvirt = [nvirtEOS,nocc,nvirtEOS,nocctot] 
         IF(DECinfo%MemDebugPrint)call printBGinfo()
         IF(DECinfo%MemDebugPrint)print*,'BG: alloc tensor gvirtEOS(',dimvirt(1)*dimvirt(2)*dimvirt(3)*dimvirt(4),')'
         call tensor_ainit(gvirtEOS,dimvirt,4,bg=.TRUE.)
      end if
      IF(DECinfo%MemDebugPrint)call printBGinfo()
      IF(DECinfo%MemDebugPrint)print*,'BG: alloc tensor toccEOS(',dimocc(1)*dimocc(2)*dimocc(3)*dimocc(4),')'
      call tensor_ainit(toccEOS,dimocc,4,bg=.TRUE.)
      IF(DECinfo%MemDebugPrint)call printBGinfo()
      IF(DECinfo%MemDebugPrint)print*,'BG: alloc tensor toccEOS(',dimocc(1)*dimocc(2)*dimocc(3)*dimocc(4),')'
      call tensor_ainit(goccEOS,dimocc,4,bg=.TRUE.)
   ENDIF

   IF(master)THEN
      IF(DECinfo%MemDebugPrint)THEN
         nsize=nocc+nvirt+nocc*noccEOS+nvirt*nvirt+nvirt*nvirtEOS+nocc*nocc
         IF(first_order)THEN
            nsize = nsize + nbasis*nvirt + nbasis*nvirtEOS + nbasis*noccEOS + nbasis*nocctot
         ENDIF
         if(fc) then
            nsize = nsize + nocctot*nocctot+nbasis*nocctot
         endif
         nsize = nsize + nbasisAux8*nbasisAux8
         !        print*,'MASTER Before Allocation of EVocc etc. nsize=',nsize
         !        call stats_globalmem(6)
      ENDIF
      IF(use_bg_buf)THEN
         !       IF(DECinfo%MemDebugPrint)call printBGinfo()
         !       IF(DECinfo%MemDebugPrint)print*,'BG: alloc EVocc etc. ',nsize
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
      !     IF(DECinfo%MemDebugPrint)THEN
      !        print*,'MASTER After Allocation of EVocc etc. nsize=',nsize
      !        call stats_globalmem(6)
      !     ENDIF
   ENDIF

   CALL LSTIMER('DECRIMP2: INIT ',TS2,TE2,LUPRI,FORCEPRINT)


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

      nsize = nbasis*(nocc+nvirt)+nocc*nocc+nvirt*nvirt+nocc+nvirt+10
      if(fc) nsize = nsize + nocctot*nbasis + nocctot*nocctot
      call LSMPI_BUFFER_GET_INCREM(incremLogIn,incremDPIn,incremIntegerIn,incremChaIn)
      call LSMPI_BUFFER_SET_INCREM(10_long,nsize,10_long,10_long)

      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call ls_mpi_buffer(CDIAGocc%val,nbasis,nocc,infpar%master)  
      call ls_mpi_buffer(CDIAGvirt%val,nbasis,nvirt,infpar%master) 
      call ls_mpi_buffer(Uocc%val,nocc,nocc,infpar%master) 
      call ls_mpi_buffer(Uvirt%val,nvirt,nvirt,infpar%master) 
      call ls_mpi_buffer(EVocc,nocc,infpar%master) 
      call ls_mpi_buffer(EVvirt,nvirt,infpar%master) 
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

   CALL LSTIMER('DECRIMP2: TransMats ',TS2,TE2,LUPRI,FORCEPRINT)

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
         & mynum,numnodes,Calpha,NBA,ABdecomp,ABdecompCreate,intspec,use_bg_buf)
   ELSE
      intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
      intspec(2) = 'R' !Regular AO basis function on center 3
      intspec(3) = 'R' !Regular AO basis function on center 4
      intspec(4) = 'C' !Coulomb Operator
      intspec(5) = 'C' !Coulomb Operator     
      call Build_CalphaMO2(MyFragment%mylsitem,master,nbasis,nbasis,nbasisAux,LUPRI,&
         & FORCEPRINT,CollaborateWithSlaves,CDIAGvirt%val,nvirt,CDIAGocc%val,nocc,&
         & mynum,numnodes,Calpha,NBA,ABdecomp,ABdecompCreate,intspec,use_bg_buf)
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
         !toccEOS(a,i,b,j) = sum_l w_l*TauVirt(A,l)*TauVirt(B,l)*TauOcc(I,l)*TauOcc(J,l)*C(alpha,A,I)*C(alpha,B,J)*U(A,a)*U(B,b)*U(I,i)*U(J,j)
         !toccEOS(a,i,b,j) = sum_l w_l*Ctmp2(alpha,a,i,l)*Ctmp2(alpha,b,j,l)
         !Ctmp2(alpha,a,i,l) = TauVirt(A,l)*Ctmp(alpha,A,i,l)*U(A,a)
         !Ctmp(alpha,A,i,l) = TauOcc(I,l)*C(alpha,A,I)*U(I,i)
         !        CALL LSTIMER('START ',TS4,TE4,LUPRI,FORCEPRINT)
         nsize1 = noccOut*(nvirt*i8)*NBA*nLaplace
         nsize2 = noccOut*(nvirt*i8)*NBA*nLaplace
         IF(use_bg_buf)THEN
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: alloc Ctmp2(',nsize1,')'
            call mem_pseudo_alloc(Ctmp2,nsize1)
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: alloc Ctmp(',nsize2,')'
            call mem_pseudo_alloc(Ctmp,nsize2)
         ELSE
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: alloc Ctmp2(',nsize1,')'
            call mem_alloc(Ctmp2,nsize1,'RIMP2:Ctmp2')
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: alloc Ctmp(',nsize2,')'
            call mem_alloc(Ctmp,nsize2,'RIMP2:Ctmp')
         ENDIF
         !Ctmp(alpha,A,i,l) = TauOcc(I,l)*C(alpha,A,I)*U(I,i)
         !$acc enter data create(Ctmp,Ctmp2) copyin(Calpha) if(UseGPU)
         if (DECinfo%DECNP) then
            call BuildCtmpLaplace(Calpha,NBA,nvirt,nocc,noccOut,TauOcc,nLaplace,Ctmp,UoccT,useGPU)
         else
            call BuildCtmpLaplace(Calpha,NBA,nvirt,nocc,noccOut,TauOcc,nLaplace,Ctmp,UoccEOST,useGPU)
         endif
         !        CALL LSTIMER('RIMP2: Ctmp1o ',TS4,TE4,LUPRI,FORCEPRINT)
         !Ctmp2(alpha,a,i,l) = TauVirt(A,l)*Ctmp(alpha,A,i,l)*U(A,a)
         call BuildCtmp2Laplace(Ctmp,NBA,nvirt,nvirt,noccOut,TauVirt,nLaplace,Ctmp2,UvirtT,useGPU)
         !$acc exit data delete(Ctmp)  if(UseGPU)
         !        CALL LSTIMER('RIMP2: Ctmp2v ',TS4,TE4,LUPRI,FORCEPRINT)
         IF(.NOT.use_bg_buf)THEN
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: alloc tensor toccEOS(',dimocc(1)*dimocc(2)*dimocc(3)*dimocc(4),')'
            call tensor_ainit(toccEOS,dimocc,4)
         ENDIF
         !toccEOS(a,i,b,j) = sum_l w_l*Ctmp2(alpha,a,i,l)*Ctmp2(alpha,b,j,l)
         !$acc enter data create(toccEOS%elm1) if(UseGPU)
         call BuildTampLaplace(Ctmp2,NBA,nvirt,noccOut,toccEOS%elm1,nLaplace,LaplaceW,UseGpu)
         !$acc exit data copyout(toccEOS%elm1) delete(Ctmp2) if(UseGPU)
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
         IF(use_bg_buf)THEN
            MemInGBCollected = mem_get_bg_buf_free()*8.0E-9_realk
            IF(DECinfo%MemDebugPrint)THEN
               print*,'mem_get_bg_buf_free=',mem_get_bg_buf_free()
               print*,'MemInGBCollected',MemInGBCollected,' GB'
               call printBGinfo()
            ENDIF
         ELSE
            MemInGBCollected = 0.0E0_realk
            call get_currently_available_memory(MemInGBCollected)
            MemInGBCollected = MemInGBCollected*0.80E0_realk !80%
         ENDIF
         !Perform Virtual Tiling if tocc(nocc,noccOut,nvirt,nvirt) does not fit in memory
         IF(use_bg_buf)THEN
            MemStep1 = (nocc*noccOut*nvirt*nvirt+noccOut*noccOut*nvirt*nvirt)*8.0E-9_realk !tocc,tocc2
            MemStep2 = (2*noccOut*noccOut*nvirt*nvirt)*8.0E-9_realk                        !tocc2,tocc3
            Maxsize = MAX(MemStep1,MemStep2)
         ELSE
            MemStep1 = (nocc*noccOut*nvirt*nvirt+noccOut*noccOut*nvirt*nvirt)*8.0E-9_realk                 !tocc,tocc2
            MemStep2 = (2*noccOut*noccOut*nvirt*nvirt)*8.0E-9_realk                                        !tocc2,tocc3
            Maxsize = MAX(MemStep1,MemStep2)
         ENDIF
         PerformTiling = MaxSize.GT.MemInGBCollected
         IF(PerformTiling)THEN 
            IF(DECinfo%MemDebugPrint.OR.DECinfo%PL>2)then
               WRITE(DECinfo%output,'(A,F10.4,A,F10.4,A)')'DECRIMP2: Performing Virtual Tiling MaxSize=',&
                  &MaxSize,' GB > memory available = ',MemInGBCollected,' GB'
            endif
            IF(MemInGBCollected.LT.(2*noccOut*noccOut*nvirt*nvirt)*8.0E-9_realk)THEN
               print*,'noccOut',noccOut
               print*,'nvirt',nvirt
               print*,'MemInGBCollected',MemInGBCollected
               print*,'(2*noccOut*noccOut*nvirt*nvirt)*8.0E-9_realk',(2*noccOut*noccOut*nvirt*nvirt)*8.0E-9_realk
               call lsquit('RIMP2: Not enough memory for Virtual tiling in rimp2 A',-1)
            ENDIF
            !When Performing Virtual tiling we need 3 intermediates of
            !nsize1 = noccOut*noccOut*nvirt*nvirt        (tocc2)
            !nsize2 = nocc*noccOut*nvirt*MaxVirtSize     
            !nsize3 = noccOut*noccOut*nvirt*MaxVirtSize
            !followed by a transformation using tocc2 and tocc3 of (noccOut*noccOut*nvirt*nvirt)
            !resulting in Memreq = noccOut*noccOut*nvirt*nvirt+(nocc+noccOut)*noccOut*nvirt*MaxVirtSize
            !MaxVirtSize = (Memreq-noccOut*noccOut*nvirt*nvirt)/((nocc+noccOut)*noccOut*nvirt)
            MaxVirtSize = MIN(nvirt,FLOOR((MemInGBCollected-(noccOut*noccOut*nvirt*nvirt)*8.0E-9_realk) &
               & /((nocc+noccOut)*noccOut*nvirt*8.0E-9_realk)))
            IF(MaxVirtSize.LT.1)call lsquit('Not enough memory for Virtual tiling in rimp2 B',-1)
            IF(DECinfo%MemDebugPrint.OR.DECinfo%PL>2)then        
               WRITE(DECinfo%output,'(A,I10)')'DECRIMP2: MaxVirtSize =',MaxVirtSize 
            endif
            nTiles =  nvirt/MaxVirtSize 
            IF(nTiles.EQ.0)PerformTiling = .FALSE.
         ELSE
            IF(DECinfo%MemDebugPrint.OR.DECinfo%PL>2)then
               WRITE(DECinfo%output,'(A,F10.4,A,F10.4,A)')'DECRIMP2: No Virtual Tiling MaxSize=',&
                  &MaxSize,' GB < memory available = ',MemInGBCollected,' GB'
            ENDIF
         ENDIF
#if defined(VAR_OPENACC) && defined(VAR_CUDA)
         !In case of GPU usage tocc must also fit on device memory
         call get_dev_mem(total_gpu,free_gpu) !free_gpu is amount of free memory in BYTES     
         IF(PerformTiling)THEN 
            !check that tilesize determine accoriding to CPU memory is valid for gpu
            IF(DECinfo%MemDebugPrint.OR.DECinfo%PL>2)then        
               WRITE(DECinfo%output,'(A,I12)')'DECRIMP2: The CPU requires Virtual tiling in step 5  MaxVirtSize=',MaxVirtSize        
            ENDIF
            MaxSize = (noccOut*noccOut*nvirt*nvirt+NBA*nvirt*nocc+nocc*noccOut)*8.0E0_realk+&
               & MaxVirtSize*((nocc+noccOut)*noccOut*nvirt)*8.0E0_realk
            IF(Maxsize .GT. free_gpu)THEN
               !reduce MaxVirtSize
               MaxVirtSize = MIN(nvirt,FLOOR( (free_gpu*0.80E0_realk-(noccOut*noccOut*nvirt*nvirt+NBA*nvirt*nocc+nocc*noccOut)*&
                  & 8.0E0_realk)/(((nocc+noccOut)*noccOut*nvirt)*8.0E0_realk))) 
               IF(DECinfo%MemDebugPrint.OR.DECinfo%PL>2)then
                  WRITE(DECinfo%output,'(A,I12)')'DECRIMP2: The GPU requires a smaller Virtual tiling in step 5 New MaxVirtSize=',MaxVirtSize        
               ENDIF
               nTiles =  nvirt/MaxVirtSize
               IF(nTiles.EQ.0)PerformTiling = .FALSE.
            ENDIF
         ELSE
            !determine if GPU requires Virtual tiling even if CPU does not
            MaxSize = (nocc*noccOut*nvirt*nvirt+NBA*nvirt*nocc+nocc*noccOut)*8.0E0_realk  !in BYTES
            PerformTiling = MaxSize.GT.free_gpu*0.80E0_realk
         ENDIF
         IF(PerformTiling)THEN 
            maxsize = (noccOut*noccOut*nvirt*nvirt+NBA*nvirt*nocc+noccOut*nocc+nocc*noccOut*nvirt+noccOut*noccOut*nvirt)*8.0E0_realk
            IF(Maxsize .GT. free_gpu)THEN
               print*,'Calpha requires',NBA*nvirt*nocc*8,'Bytes'
               print*,'U requires',noccOut*nocc*8,'Bytes'
               print*,'tocc2 requires',noccOut*noccOut*nvirt*nvirt*8,'Bytes'
               print*,'tocc which requires at least ',nocc*noccOut*nvirt*8,'Bytes'
               print*,'tocc2TMP which requires at least',noccOut*noccOut*nvirt*8,'Bytes'
               print*,'In total',MaxSize,'Bytes'
               print*,'Free on the GPU: ',free_gpu,'Bytes'
               call lsquit('GPU memory cannot hold required objects')
            ENDIF
            MaxVirtSize = MIN(nvirt,FLOOR( (free_gpu*0.80E0_realk-(noccOut*noccOut*nvirt*nvirt+NBA*nvirt*nocc+nocc*noccOut)*&
               & 8.0E0_realk)/(((nocc+noccOut)*noccOut*nvirt)*8.0E0_realk))) 
            nTiles =  nvirt/MaxVirtSize
            IF(nTiles.EQ.0)PerformTiling = .FALSE.
         ENDIF
#endif

#if defined(VAR_OPENACC) && defined(VAR_CUDA)
         IF(DECinfo%MemDebugPrint.OR.DECinfo%PL>2)then
            !In case of GPU usage tocc must also fit on device memory
            call get_dev_mem(total_gpu,free_gpu) !free_gpu is amount of free memory in BYTES     
            WRITE(DECinfo%output,'(A,F18.2,A)')'DECRIMP2: Memory available on device (step 5)     ',free_gpu*1.0E0_realk,' Bytes'
            IF(PerformTiling)THEN 
               WRITE(DECinfo%output,'(A,I12)')'DECRIMP2: MaxVirtSize',MaxVirtSize
               WRITE(DECinfo%output,'(A,F18.2,A)')'DECRIMP2: Memory required in Step 5 using Virtual tiling  ',&
                  & (noccOut*noccOut*nvirt*nvirt+NBA*nvirt*nocc+nocc*noccOut)*8.0E0_realk+MaxVirtSize*((nocc+noccOut)*noccOut*nvirt)*8.0E0_realk,' Bytes'
            ELSE
               WRITE(DECinfo%output,'(A,F18.2,A)')'DECRIMP2: Memory required in Step 5 without Virtual tiling',&
                  & (noccOut*noccOut*nvirt*nvirt+NBA*nvirt*nocc+nocc*noccOut)*8.0E0_realk+nocc*noccOut*nvirt*nvirt*8.0E0_realk,' Bytes'
            ENDIF
         endif
#endif
         if (DECinfo%RIMP2_tiling)THEN
            PerformTiling = .TRUE. ! enforce tiling
            MaxVirtSize = 2
            IF(nvirt.LT.3)MaxVirtSize = 1
            nTiles =  nvirt/MaxVirtSize
         ENDIF

         IF(PerformTiling)THEN
            IF(DECinfo%MemDebugPrint)THEN
               MemoryEstimateGB = (noccOut*noccOut*nvirt*nvirt + &
                  & (nocc+noccOut)*noccOut*nvirt*MaxVirtSize)*8.0E-9_realk 
               IF(use_bg_buf)THEN
                  MemoryEstimateGB = MemoryEstimateGB + buf_realk%offset*8.0E-9_realk 
                  SaveMaxMemoryUsage = buf_realk%max_usage
                  buf_realk%max_usage = buf_realk%offset
               ELSE
                  MemoryEstimateGB = MemoryEstimateGB + mem_allocated_global*1.0E-9_realk
                  SaveMaxMemoryUsage = max_mem_used_global
                  max_mem_used_global = mem_allocated_global
               ENDIF
               WRITE(DECinfo%output,*)'RIMP2info: tocc2=',noccOut*noccOut*nvirt*nvirt*8.0E-9_realk 
               WRITE(DECinfo%output,*)'RIMP2info: tocc=',nocc*noccOut*nvirt*MaxVirtSize*8.0E-9_realk 
               WRITE(DECinfo%output,*)'RIMP2info: tocc=',noccOut*noccOut*nvirt*MaxVirtSize*8.0E-9_realk 
               IF(use_bg_buf)THEN
                  WRITE(DECinfo%output,*)'RIMP2info: Alloced=',buf_realk%offset*8.0E-9_realk 
               ELSE
                  WRITE(DECinfo%output,*)'RIMP2info: Alloced=',mem_allocated_global*1.0E-9_realk
               ENDIF
               WRITE(DECinfo%output,*)'RIMP2info: Virtual Tiling MemoryEstimateGB=',MemoryEstimateGB
               IF(use_bg_buf)THEN
                  WRITE(DECinfo%output,*)'RIMP2info: buffer size                     ',mem_get_bg_buf_n()*8.0E-9_realk
               ENDIF
            ENDIF
            nsize1 = noccOut*(noccOut*i8)*nvirt*(nvirt*i8)
            nsize2 = nocc*(noccOut*i8)*nvirt*(MaxVirtSize*i8)
            nsize3 = noccOut*noccOut*(nvirt*MaxVirtSize*i8)
            IF(use_bg_buf)THEN
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: alloc tocc2(',nsize1,')'
               call mem_pseudo_alloc(tocc2,nsize1)
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: alloc tocc(',nsize2,')'
               call mem_pseudo_alloc(tocc,nsize2)
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: alloc tocc2TMP(',nsize3,')'
               call mem_pseudo_alloc(tocc2TMP,nsize3)
            ELSE
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: alloc tocc2(',nsize1,')'
               call mem_alloc(tocc2,nsize1,'RIMP2:tocc2')
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: alloc tocc(',nsize2,')'
               call mem_alloc(tocc,nsize2,'RIMP2:tocc')
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: alloc tocc2TMP(',nsize3,')'
               call mem_alloc(tocc2TMP,nsize3,'RIMP2:tocc2TMP')
            ENDIF
            !$acc enter data create(tocc,tocc2,tocc2TMP) copyin(Calpha) if(UseGPU)
            DO I=1,nTiles
               offsetV = (I-1)*MaxVirtSize
               !Build tocc(nocc,noccOut,nvirt,MaxVirtSize)
               if (DECinfo%DECNP) then
                  call RIMP2_calc_toccA(nvirt,nocc,noccOut,NBA,Calpha,EVocc,EVvirt,tocc,UoccT,&
                     & MaxVirtSize,offsetV,UseGPU)
               else
                  call RIMP2_calc_toccA(nvirt,nocc,noccOut,NBA,Calpha,EVocc,EVvirt,tocc,UoccEOST,&
                     & MaxVirtSize,offsetV,UseGPU)
               endif
               !Transform second occupied index (IDIAG,JLOC,ADIAG,BDIAG) => (ILOC,JLOC,ADIAG,BDIAG)
               M = noccOut                   !rows of Output Matrix
               N = noccOut*nvirt*MaxVirtSize !columns of Output Matrix
               K = nocc                      !summation dimension
               !Build tocc2TMP(noccOut,noccOut,nvirt,MaxVirtSize)
               IF(DECinfo%DECNP)THEN
                  if(UseGPU)THEN
                     call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,UoccT,K,tocc,K,0.0E0_realk,tocc2TMP,M,&
                          & int((i8*K)*M,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                  else
                     call dgemm('T','N',M,N,K,1.0E0_realk,UoccT,K,tocc,K,0.0E0_realk,tocc2TMP,M)
                  endif
               ELSE
                  if(UseGPU)THEN
                     call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,UoccEOST,K,tocc,K,0.0E0_realk,tocc2TMP,M,&
                          & int((i8*K)*M,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                  else
                     call dgemm('T','N',M,N,K,1.0E0_realk,UoccEOST,K,tocc,K,0.0E0_realk,tocc2TMP,M)
                  endif
               ENDIF
               !plug tocc2TMP(noccOut,noccOut,nvirt,MaxVirtSize) into tocc2(noccOut,noccOut,nvirt,nvirt)
               call PlugInTotocc2(tocc2,noccOut,nvirt,tocc2TMP,MaxVirtSize,offsetV,UseGPU)
            ENDDO
            IF(MOD(nvirt,MaxVirtSize).NE.0)THEN !Remainder
               offsetV = nTiles*MaxVirtSize
               MaxVirtSize = MOD(nvirt,MaxVirtSize)
               IF(DECinfo%DECNP)THEN
                  call RIMP2_calc_toccA(nvirt,nocc,noccOut,NBA,Calpha,EVocc,EVvirt,tocc,UoccT,&
                     & MaxVirtSize,offsetV,UseGPU)
               ELSE
                  call RIMP2_calc_toccA(nvirt,nocc,noccOut,NBA,Calpha,EVocc,EVvirt,tocc,UoccEOST,&
                     & MaxVirtSize,offsetV,UseGPU)
               ENDIF
               !Transform second occupied index (IDIAG,JLOC,ADIAG,BDIAG) => (ILOC,JLOC,ADIAG,BDIAG)
               M = noccOut                    !rows of Output Matrix
               N = noccOut*nvirt*MaxVirtSize  !columns of Output Matrix
               K = nocc                       !summation dimension
               IF(DECinfo%DECNP)THEN
                  if(UseGPU)THEN
                     call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,UoccT,K,tocc,K,0.0E0_realk,tocc2TMP,M,&
                          & int((i8*K)*M,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                  else
                     call dgemm('T','N',M,N,K,1.0E0_realk,UoccT,K,tocc,K,0.0E0_realk,tocc2TMP,M)
                  endif
               ELSE
                  if(UseGPU)THEN
                     call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,UoccEOST,K,tocc,K,0.0E0_realk,tocc2TMP,M,&
                          & int((i8*K)*M,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                  else
                     call dgemm('T','N',M,N,K,1.0E0_realk,UoccEOST,K,tocc,K,0.0E0_realk,tocc2TMP,M)
                  endif
               ENDIF
               call PlugInTotocc2(tocc2,noccOut,nvirt,tocc2TMP,MaxVirtSize,offsetV,UseGpu)
            ENDIF
            !$acc exit data delete(tocc,tocc2TMP) if(UseGpu)
            IF(use_bg_buf)THEN
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: dealloc tocc2TMP(',size(tocc2TMP),')'
               call mem_pseudo_dealloc(tocc2TMP)
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: dealloc tocc(',size(tocc),')'
               call mem_pseudo_dealloc(tocc)
            ELSE
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: dealloc tocc2TMP(',size(tocc2TMP),')'
               call mem_dealloc(tocc2TMP)
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: dealloc tocc(',size(tocc),')'
               call mem_dealloc(tocc)
            ENDIF
            IF(DECinfo%MemDebugPrint)THEN
               IF(use_bg_buf)THEN
                  !-2 to avoid roundoff errors 
                  MaxMemoryUsageGB = (buf_realk%max_usage-2)*8.0E-9_realk
                  buf_realk%max_usage = MAX(SaveMaxMemoryUsage,buf_realk%max_usage)
               ELSE
                  MaxMemoryUsageGB = (max_mem_used_global-2)*1.0E-9_realk
                  max_mem_used_global = MAX(max_mem_used_global,SaveMaxMemoryUsage)
               ENDIF
               WRITE(DECinfo%output,*)'RIMP2info: Virtual Tiling MaxMemoryUsage=',MaxMemoryUsageGB
               WRITE(DECinfo%output,*)'RIMP2info: Virtual Tiling MemoryEstimateGB=',MemoryEstimateGB
               IF(MaxMemoryUsageGB.GT.MemoryEstimateGB)THEN
                  print*,'RIMP2info: Virtual Tiling MaxMemoryUsage=',MaxMemoryUsageGB
                  print*,'RIMP2info: Virtual Tiling MemoryEstimateGB=',MemoryEstimateGB
                  call lsquit('RIMP2info: MaxMemoryUsage.GT.MemoryEstimateGB',-1)
               ENDIF
            ENDIF           
         ELSE
            !No Tiling
            !Calculate and partial transform to local basis:
            !transform 1 occupied indices (IDIAG,JLOC,ADIAG,BDIAG)
            offsetV=0
            nsize1 = noccOut*(noccOut*i8)*nvirt*(nvirt*i8)
            nsize2 = nocc*(noccOut*i8)*nvirt*(nvirt*i8)
            IF(use_bg_buf)THEN
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: alloc tocc2(',nsize1,')'
               call mem_pseudo_alloc(tocc2,nsize1)
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: alloc tocc(',nsize2,')'
               call mem_pseudo_alloc(tocc,nsize2)
            ELSE
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: alloc tocc2(',nsize1,')'
               call mem_alloc(tocc2,nsize1,'RIMP2:tocc2B')
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: alloc tocc(',nsize2,')'
               call mem_alloc(tocc,nsize2,'RIMP2:toccB')
            ENDIF
            !$acc enter data create(tocc,tocc2) copyin(Calpha) if(UseGpu)
            IF(DECinfo%DECNP)THEN
               call RIMP2_calc_toccA(nvirt,nocc,noccOut,NBA,Calpha,EVocc,EVvirt,tocc,UoccT,nvirt,offsetV,UseGPU)
            ELSE
               call RIMP2_calc_toccA(nvirt,nocc,noccOut,NBA,Calpha,EVocc,EVvirt,tocc,UoccEOST,nvirt,offsetV,UseGPU)
            ENDIF
            !Transform second occupied index (IDIAG,JLOC,ADIAG,BDIAG) => (ILOC,JLOC,ADIAG,BDIAG)
            M = noccOut              !rows of Output Matrix
            N = noccOut*nvirt*nvirt  !columns of Output Matrix
            K = nocc                 !summation dimension
            IF(DECinfo%DECNP)THEN
               if(UseGpu)then
                  call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,UoccT,K,tocc,K,0.0E0_realk,tocc2,M,&
                       & int((i8*K)*M,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
               else
                  call dgemm('T','N',M,N,K,1.0E0_realk,UoccT,K,tocc,K,0.0E0_realk,tocc2,M)
               endif
            ELSE
               if(UseGpu)then
                  call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,UoccEOST,K,tocc,K,0.0E0_realk,tocc2,M,&
                       & int((i8*K)*M,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
               else
                  call dgemm('T','N',M,N,K,1.0E0_realk,UoccT,K,tocc,K,0.0E0_realk,tocc2,M)
               endif
            ENDIF
            !$acc exit data delete(tocc) if(UseGpu)
            IF(use_bg_buf)THEN
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: dealloc tocc(',size(tocc),')'
               call mem_pseudo_dealloc(tocc)
            ELSE
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: dealloc tocc(',size(tocc),')'
               call mem_dealloc(tocc)
            ENDIF
         ENDIF
         !Transform first Virtual index (ILOC,JLOC,ADIAG,BDIAG) => (ILOC,JLOC,ADIAG,BLOC)
         M = noccOut*noccOut*nvirt  !rows of Output Matrix
         N = nvirt                  !columns of Output Matrix
         K = nvirt                  !summation dimension
         nsize = nvirt*(nvirt*i8)*noccOut*(i8*noccOut)
         IF(use_bg_buf)THEN
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: alloc tocc3(',nsize,')'
            call mem_pseudo_alloc(tocc3,nsize)
         ELSE
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: alloc tocc3(',nsize,')'
            call mem_alloc(tocc3,nsize,'RIMP2:tocc3B')
         ENDIF
         if(UseGpu)then
            !$acc enter data create(tocc3)  
            call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,tocc2,M,UvirtT,K,0.0E0_realk,tocc3,M,&
                 & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
            !$acc exit data delete(tocc2)
         else
            call dgemm('N','N',M,N,K,1.0E0_realk,tocc2,M,UvirtT,K,0.0E0_realk,tocc3,M)
         endif
         !Final virtual transformation and reorder to dimocc
         IF(.NOT.use_bg_buf)THEN
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: dealloc tocc2(',size(tocc2),')'
            call mem_dealloc(tocc2)
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: alloc tensor toccEOS(',dimocc(1)*dimocc(2)*dimocc(3)*dimocc(4),')'
            call tensor_ainit(toccEOS,dimocc,4)
         ENDIF
         !$acc enter data create(toccEOS%elm1) if(UseGpu)
         call RIMP2_calc_toccB(nvirt,noccOut,tocc3,UvirtT,toccEOS%elm1,UseGPU)
         !$acc exit data copyout(toccEOS%elm1) delete(tocc3) if(UseGpu)
         IF(use_bg_buf)THEN
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: dealloc tocc3(',size(tocc3),')'
            call mem_pseudo_dealloc(tocc3)     
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: dealloc tocc2(',size(tocc2),')'
            call mem_pseudo_dealloc(tocc2)
         ELSE
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: dealloc tocc3(',size(tocc3),')'
            call mem_dealloc(tocc3)     
         ENDIF
      ENDIF
      !     CALL LSTIMER('RIMP2: toccEOS',TS3,TE3,LUPRI,FORCEPRINT)
   ELSE
      IF(.NOT.use_bg_buf)call tensor_ainit(toccEOS,dimocc,4)
      nsize = nvirt*noccOut*nvirt*noccOut
      call ls_dzero8(toccEOS%elm1,nsize)
   ENDIF
   !  CALL LSTIMER('DECRIMP2: tocc          ',TS2,TE2,LUPRI,FORCEPRINT)

   !=====================================================================================
   !  Major Step 6: Generate tvirtEOS(nvirtEOS,nocc,nvirtEOS,nocc)
   !=====================================================================================

   nvirtOut = nvirtEOS
   dimvirt = [nvirtOut,nocc,nvirtOut,nocc]   ! Output order
   ! For DECNP, the amplitudes are return in the full AOS space
   ! this mean that virtual and occupied partitioning are equivalent
   ! at this stage. Therefore we return only the occupied amplitudes

   not_DECNP_1: if (.not.DECinfo%DECNP) then
      IF(NBA.GT.0)THEN
         !        CALL LSTIMER('START ',TS3,TE3,LUPRI,FORCEPRINT)
         IF(PerformLaplace)THEN
            !tvirtEOS(a,i,b,j) = sum_l w_l*TauVirt(A,l)*TauVirt(B,l)*TauOcc(I,l)*TauOcc(J,l)*C(alpha,A,I)*C(alpha,B,J)*U(A,a)*U(B,b)*U(I,i)*U(J,j)
            !tvirtEOS(a,i,b,j) = sum_l w_l*Ctmp2(alpha,a,i,l)*Ctmp2(alpha,b,j,l)
            !Ctmp2(alpha,a,i,l) = TauOcc(I,l)*Ctmp(alpha,a,I,l)*U(I,i)
            !Ctmp(alpha,a,I,l) = TauVirt(A,l)*C(alpha,A,I)*U(A,a)
            !           CALL LSTIMER('START ',TS4,TE4,LUPRI,FORCEPRINT)
            nsize2 = nvirtOut*(nocc*i8)*NBA*nLaplace
            nsize1 = nvirtOut*(nocc*i8)*NBA*nLaplace
            IF(use_bg_buf)THEN
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: alloc Ctmp2(',nsize1,')'
               call mem_pseudo_alloc(Ctmp2,nsize1)
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: alloc Ctmp(',nsize2,')'
               call mem_pseudo_alloc(Ctmp,nsize2)
            ELSE
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: alloc Ctmp2(',nsize1,')'
               call mem_alloc(Ctmp2,nsize1,'RIMP2:Ctmp2C')
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: alloc Ctmp(',nsize2,')'
               call mem_alloc(Ctmp,nsize2,'RIMP2:CtmpC')
            ENDIF
            !Ctmp(alpha,a,I,l) = TauVirt(A,l)*C(alpha,A,I)*U(A,a)
            !$acc enter data create(Ctmp,Ctmp2) if(UseGPU)
            if (DECinfo%DECNP) then
               call BuildCtmpVLaplace(Calpha,NBA,nvirt,nocc,nvirtOut,TauVirt,nLaplace,Ctmp,UvirtT,UseGPU)
            else
               call BuildCtmpVLaplace(Calpha,NBA,nvirt,nocc,nvirtOut,TauVirt,nLaplace,Ctmp,UvirtEOST,UseGPU)
            endif
            !           CALL LSTIMER('RIMP2: Ctmp1v ',TS4,TE4,LUPRI,FORCEPRINT)
            !Ctmp2(alpha,a,i,l) = TauOcc(I,l)*Ctmp(alpha,a,I,l)*U(I,i)
            call BuildCtmpVLaplace2(Ctmp,NBA,nvirtOut,nocc,TauOcc,nLaplace,Ctmp2,UoccT,UseGPU)
            !$acc exit data delete(Ctmp) if(UseGPU)
            !           CALL LSTIMER('RIMP2: Ctmp2o ',TS4,TE4,LUPRI,FORCEPRINT)
            !toccEOS(a,i,b,j) = sum_l w_l*Ctmp2(alpha,a,i,l)*Ctmp2(alpha,b,j,l)
            IF(.NOT.use_bg_buf)call tensor_ainit(tvirtEOS,dimvirt,4)
            !$acc enter data create(tvirtEOS%elm1) if(UseGPU)
            call BuildTampLaplace(Ctmp2,NBA,nvirtOut,nocc,tvirtEOS%elm1,nLaplace,LaplaceW,UseGPU)
            !$acc exit data copyout(tvirtEOS%elm1) delete(Ctmp2) if(UseGPU)
            !           CALL LSTIMER('RIMP2: TampLaplaceVirt',TS4,TE4,LUPRI,FORCEPRINT)
            IF(use_bg_buf)THEN
               call mem_pseudo_dealloc(Ctmp)
               call mem_pseudo_dealloc(Ctmp2)
            ELSE
               call mem_dealloc(Ctmp)
               call mem_dealloc(Ctmp2)
            ENDIF
         ELSE
            IF(use_bg_buf)THEN
               MemInGBCollected = mem_get_bg_buf_free()*8.0E-9_realk
               IF(DECinfo%MemDebugPrint)THEN
                  print*,'mem_get_bg_buf_free=',mem_get_bg_buf_free()
                  print*,'MemInGBCollected',MemInGBCollected,' GB'
                  call printBGinfo()
               ENDIF
            ELSE
               MemInGBCollected = 0.0E0_realk
               call get_currently_available_memory(MemInGBCollected)
               MemInGBCollected = MemInGBCollected*0.80E0_realk !80%
            ENDIF
            !Perform Occupied Tiling if tvirt(nocc,nocc,nvirtOut,nvirt) does not fit in memory
            MemStep1 = (nocc*nocc*nvirtOut*nvirt+nvirtOut*nvirtOut*nvirt*nvirt)*8.0E-9_realk 
            MemStep2 = (2*nvirtOut*nvirtOut*nocc*nocc)*8.0E-9_realk                        
            Maxsize = MAX(MemStep1,MemStep2)
            PerformTiling = MaxSize.GT.MemInGBCollected
            IF(PerformTiling)THEN 
               IF(DECinfo%MemDebugPrint.OR.DECinfo%PL>2)then
                  WRITE(DECinfo%output,'(A,F10.4,A,F10.4,A)')'DECRIMP2: Performing Occupied Tiling MaxSize=',&
                     &MaxSize,' GB > memory available = ',MemInGBCollected,' GB'
               endif
               IF(MemInGBCollected.LT.(2*nocc*nocc*nvirtOut*nvirtOut)*8.0E-9_realk)THEN
                  print*,'nocc',nocc
                  print*,'nvirtOut',nvirtOut
                  print*,'MemInGBCollected',MemInGBCollected
                  print*,'(2*nocc*nocc*nvirtOut*nvirtOut)*8.0E-9_realk',(2*nocc*nocc*nvirtOut*nvirtOut)*8.0E-9_realk
                  call lsquit('RIMP2: Not enough memory for Occupied tiling in rimp2 A',-1)
               ENDIF
               !When Performing Occupied tiling we need 3 intermediates of
               !nsize1 = nocc*nocc*nvirtOut*nvirtOut 
               !nsize2 = nocc*nvirt*nvirtOut*MaxOccSize     
               !nsize3 = nocc*nvirtOut*nvirtOut*MaxOccSize
               !resulting in Memreq = nocc*nocc*nvirtOut*nvirtOut+(nvirt+nvirtOut)*nvirtOut*nocc*MaxOccSize
               !MaxOccSize = (Memreq-nocc*nocc*nvirtOut*nvirtOut)/((nvirt+nvirtOut)*nvirtOut*nocc)
               MaxOccSize = MIN(nvirt,FLOOR((MemInGBCollected-(nocc*nocc*nvirtOut*nvirtOut)*8.0E-9_realk) &
                  & /((nvirt+nvirtOut)*nvirtOut*nocc*8.0E-9_realk)))
               IF(MaxOccSize.LT.1)call lsquit('Not enough memory for Occupied tiling in rimp2 B',-1)
               IF(DECinfo%MemDebugPrint.OR.DECinfo%PL>2)then        
                  WRITE(DECinfo%output,'(A,I10)')'DECRIMP2: MaxOccSize =',MaxOccSize 
               endif
               nTiles =  nocc/MaxOccSize 
               IF(nTiles.EQ.0)PerformTiling = .FALSE.
            ELSE
               IF(DECinfo%MemDebugPrint.OR.DECinfo%PL>2)then
                  WRITE(DECinfo%output,'(A,F10.4,A,F10.4,A)')'DECRIMP2: No Occupied Tiling MaxSize=',&
                     &MaxSize,' GB < memory available = ',MemInGBCollected,' GB'
               ENDIF
            ENDIF
#if defined(VAR_OPENACC) && defined(VAR_CUDA)
            !In case of GPU usage tvirt must also fit on device memory
            call get_dev_mem(total_gpu,free_gpu) !free_gpu is amount of free memory in BYTES     
            IF(PerformTiling)THEN 
               !check that tilesize determine accoriding to CPU memory is valid for gpu
               IF(DECinfo%MemDebugPrint.OR.DECinfo%PL>2)then        
                  WRITE(DECinfo%output,'(A,I12)')'DECRIMP2: The CPU requires Occupied tiling in step 5  MaxOccSize=',MaxOccSize        
               ENDIF
               MaxSize = (nocc*nocc*nvirtOut*nvirtOut+NBA*nvirt*nocc+nvirt*nvirtOut)*8.0E0_realk+&
                  & MaxOccSize*((nvirt+nvirtOut)*nvirtOut*nocc)*8.0E0_realk
               IF(Maxsize .GT. free_gpu)THEN
                  !reduce MaxOccSize
                  MaxOccSize = MIN(nocc,FLOOR( (free_gpu*0.80E0_realk-(nvirtOut*nvirtOut*nocc*nocc+NBA*nocc*nvirt+nvirt*nvirtOut)*&
                     & 8.0E0_realk)/(((nvirt+nvirtOut)*nvirtOut*nocc)*8.0E0_realk))) 
                  IF(DECinfo%MemDebugPrint.OR.DECinfo%PL>2)then
                     WRITE(DECinfo%output,'(A,I12)')'DECRIMP2: The GPU requires a smaller Occupied tiling in step 5 New MaxOccSize=',MaxOccSize        
                  ENDIF
                  nTiles =  nvirt/MaxOccSize
                  IF(nTiles.EQ.0)PerformTiling = .FALSE.
               ENDIF
            ELSE
               !determine if GPU requires Virtual tiling even if CPU does not
               MaxSize = (nvirt*nvirtOut*nocc*nocc+NBA*nocc*nvirt+nvirt*nvirtOut)*8.0E0_realk  !in BYTES
               PerformTiling = MaxSize.GT.free_gpu*0.80E0_realk
            ENDIF
            IF(PerformTiling)THEN 
               maxsize = (nvirtOut*nvirtOut*nocc*nocc+NBA*nocc*nvirt+nvirtOut*nvirt+nvirt*nvirtOut*nocc+nvirtOut*nvirtOut*nocc)*8.0E0_realk
               IF(Maxsize .GT. free_gpu)THEN
                  print*,'Calpha requires',NBA*nvirt*nocc*8,'Bytes'
                  print*,'U requires',nvirtOut*nvirt*8,'Bytes'
                  print*,'tvirt2 requires',nvirtOut*nvirtOut*nocc*nocc*8,'Bytes'
                  print*,'tvirt which requires at least ',nvirt*nvirtOut*nocc*8,'Bytes'
                  print*,'tvirt2TMP which requires at least',nvirtOut*nvirtOut*nocc*8,'Bytes'
                  print*,'In total',MaxSize,'Bytes'
                  print*,'Free on the GPU: ',free_gpu,'Bytes'
                  call lsquit('GPU memory cannot hold required objects')
               ENDIF
               MaxOccSize = MIN(nocc,FLOOR( (free_gpu*0.80E0_realk-(nvirtOut*nvirtOut*nocc*nocc+NBA*nvirt*nocc+nvirt*nvirtOut)*&
                  & 8.0E0_realk)/(((nvirt+nvirtOut)*nvirtOut*nocc)*8.0E0_realk))) 
               nTiles =  nocc/MaxOccSize
               IF(nTiles.EQ.0)PerformTiling = .FALSE.
            ENDIF
#endif

            if (DECinfo%RIMP2_tiling)THEN
               PerformTiling = .TRUE. ! enforce Occupied tiling
               MaxOccSize = 2
               IF(nocc.LT.3)MaxOccSize = 1
               nTiles =  nocc/MaxOccSize 
            ENDIF
            IF(PerformTiling)THEN
               IF(DECinfo%MemDebugPrint)THEN
                  MemoryEstimateGB = (nocc*nocc*nvirtOut*nvirtOut + &
                     & (nvirt+nvirtOut)*nvirtOut*nocc*MaxOccSize)*8.0E-9_realk 
                  IF(use_bg_buf)THEN
                     MemoryEstimateGB = MemoryEstimateGB + buf_realk%offset*8.0E-9_realk 
                     SaveMaxMemoryUsage = buf_realk%max_usage
                     buf_realk%max_usage = buf_realk%offset
                  ELSE
                     MemoryEstimateGB = MemoryEstimateGB + mem_allocated_global*1.0E-9_realk
                     SaveMaxMemoryUsage = max_mem_used_global
                     max_mem_used_global = mem_allocated_global
                  ENDIF
                  WRITE(DECinfo%output,*)'RIMP2info: MaxOccSize=',MaxOccSize
                  WRITE(DECinfo%output,*)'RIMP2info: tvirt2=',nocc*nocc*nvirtOut*nvirtOut*8.0E-9_realk 
                  WRITE(DECinfo%output,*)'RIMP2info: tvirt=',nocc*nvirt*nvirtOut*MaxOccSize*8.0E-9_realk 
                  WRITE(DECinfo%output,*)'RIMP2info: tvirt2TMP=',nocc*nvirtOut*nvirtOut*MaxOccSize*8.0E-9_realk 
                  IF(use_bg_buf)THEN
                     WRITE(DECinfo%output,*)'RIMP2info: Memory Used=',buf_realk%offset*8.0E-9_realk 
                  ELSE
                     WRITE(DECinfo%output,*)'RIMP2info: Memory Used=',mem_allocated_global*1.0E-9_realk
                  ENDIF
                  WRITE(DECinfo%output,*)'RIMP2info: Occupied Tiling MemoryEstimateGB=',MemoryEstimateGB
                  IF(use_bg_buf)THEN
                     WRITE(DECinfo%output,*)'RIMP2info: buffer size                      ',mem_get_bg_buf_n()*8.0E-9_realk
                  ENDIF
               ENDIF
               nsize1 = nocc*(nocc*i8)*nvirtOut*(nvirtOut*i8)       !tvirt2
               nsize2 = nocc*(nvirt*i8)*nvirtOut*(MaxOccSize*i8)    !tvirt
               nsize3 = nocc*(nvirtOut*i8)*nvirtOut*(MaxOccSize*i8) !tvirt2TMP
               IF(use_bg_buf)THEN
                  IF(DECinfo%MemDebugPrint)call printBGinfo()
                  IF(DECinfo%MemDebugPrint)print*,'BG: alloc tvirt2(',nsize1,')'
                  call mem_pseudo_alloc(tvirt2,nsize1)
                  IF(DECinfo%MemDebugPrint)call printBGinfo()
                  IF(DECinfo%MemDebugPrint)print*,'BG: alloc tvirt(',nsize2,')'
                  call mem_pseudo_alloc(tvirt,nsize2)
                  IF(DECinfo%MemDebugPrint)call printBGinfo()
                  IF(DECinfo%MemDebugPrint)print*,'BG: alloc tvirt2TMP(',nsize3,')'
                  call mem_pseudo_alloc(tvirt2TMP,nsize3)
               ELSE
                  IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
                  IF(DECinfo%MemDebugPrint)print*,'STD: alloc tvirt2(',nsize1,')'
                  call mem_alloc(tvirt2,nsize1,'RIMP2:tocc2')
                  IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
                  IF(DECinfo%MemDebugPrint)print*,'STD: alloc tvirt(',nsize2,')'
                  call mem_alloc(tvirt,nsize2,'RIMP2:tocc')
                  IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
                  IF(DECinfo%MemDebugPrint)print*,'STD: alloc tvirt2TMP(',nsize3,')'
                  call mem_alloc(tvirt2TMP,nsize3,'RIMP2:tocc2TMP')
               ENDIF
               !$acc enter data create(tvirt,tvirt2,tvirt2TMP) if(UseGPU)
               DO I=1,nTiles
                  offsetO = (I-1)*MaxOccSize
                  !Build tvirt(nocc,MaxOccSize,nvirtOut,nvirt) if(UseGpu)
                  if (DECinfo%DECNP) then
                     call RIMP2_calc_tvirtA(nvirt,nocc,nvirtOut,NBA,Calpha,EVocc,EVvirt,tvirt,UvirtT,&
                        & MaxOccSize,offsetO,UseGPU)
                  else
                     call RIMP2_calc_tvirtA(nvirt,nocc,nvirtOut,NBA,Calpha,EVocc,EVvirt,tvirt,UvirtEOST,&
                        & MaxOccSize,offsetO,UseGPU)
                  endif
                  !Transform first Virtual index (IDIAG,JDIAG,ALOC,BDIAG) => (IDIAG,JDIAG,ALOC,BLOC)
                  M = nocc*MaxOccSize*nvirtOut !rows of Output Matrix
                  N = nvirtOut                 !columns of Output Matrix
                  K = nvirt                    !summation dimension
                  !tvirt2TMP(nocc,MaxOccSize,nvirtOut,nvirtOut)
                  IF(DECinfo%DECNP)THEN
                     IF(UseGPU)THEN
                        call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,tvirt,M,UvirtT,K,0.0E0_realk,tvirt2TMP,M,&
                             & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                     ELSE
                        call dgemm('N','N',M,N,K,1.0E0_realk,tvirt,M,UvirtT,K,0.0E0_realk,tvirt2TMP,M)
                     ENDIF
                  ELSE
                     IF(UseGPU)THEN
                        call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,tvirt,M,UvirtEOST,K,0.0E0_realk,tvirt2TMP,M,&
                             & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                     ELSE
                        call dgemm('N','N',M,N,K,1.0E0_realk,tvirt,M,UvirtEOST,K,0.0E0_realk,tvirt2TMP,M)
                     ENDIF
                  ENDIF
                  call PlugInTotvirt2(tvirt2,nocc,nvirtOut,tvirt2TMP,MaxOccSize,offsetO,UseGPU)
               ENDDO
               IF(MOD(nocc,MaxOccSize).NE.0)THEN !Remainder
                  offsetO = nTiles*MaxOccSize
                  MaxOccSize = MOD(nocc,MaxOccSize)
                  !Build tvirt(nocc,MaxOccSize,nvirtOut,nvirt)
                  if (DECinfo%DECNP) then
                     call RIMP2_calc_tvirtA(nvirt,nocc,nvirtOut,NBA,Calpha,EVocc,EVvirt,tvirt,UvirtT,&
                        & MaxOccSize,offsetO,UseGPU)
                  else
                     call RIMP2_calc_tvirtA(nvirt,nocc,nvirtOut,NBA,Calpha,EVocc,EVvirt,tvirt,UvirtEOST,&
                        & MaxOccSize,offsetO,UseGPU)
                  endif
                  !Transform first Virtual index (IDIAG,JDIAG,ALOC,BDIAG) => (IDIAG,JDIAG,ALOC,BLOC)
                  M = nocc*MaxOccSize*nvirtOut !rows of Output Matrix
                  N = nvirtOut                 !columns of Output Matrix
                  K = nvirt                    !summation dimension
                  !tvirt2TMP(nocc,MaxOccSize,nvirtOut,nvirtOut)
                  IF(DECinfo%DECNP)THEN
                     IF(UseGPU)THEN
                        call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,tvirt,M,UvirtT,K,0.0E0_realk,tvirt2TMP,M,&
                             & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                     ELSE
                        call dgemm('N','N',M,N,K,1.0E0_realk,tvirt,M,UvirtT,K,0.0E0_realk,tvirt2TMP,M)
                     ENDIF
                  ELSE
                     IF(UseGPU)THEN
                        call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,tvirt,M,UvirtEOST,K,0.0E0_realk,tvirt2TMP,M,&
                             & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                     ELSE
                        call dgemm('N','N',M,N,K,1.0E0_realk,tvirt,M,UvirtEOST,K,0.0E0_realk,tvirt2TMP,M)
                     ENDIF
                  ENDIF
                  call PlugInTotvirt2(tvirt2,nocc,nvirtOut,tvirt2TMP,MaxOccSize,offsetO,UseGPU)
               ENDIF
               !$acc exit data delete(tvirt,tvirt2TMP) if(UseGPU)
               IF(use_bg_buf)THEN
                  IF(DECinfo%MemDebugPrint)call printBGinfo()
                  IF(DECinfo%MemDebugPrint)print*,'BG: dealloc tvirt2TMP(',size(tvirt2TMP),')'
                  call mem_pseudo_dealloc(tvirt2TMP)
                  IF(DECinfo%MemDebugPrint)call printBGinfo()
                  IF(DECinfo%MemDebugPrint)print*,'BG: dealloc tvirt(',size(tvirt),')'
                  call mem_pseudo_dealloc(tvirt)
               ELSE
                  IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
                  IF(DECinfo%MemDebugPrint)print*,'STD: dealloc tvirt2TMP(',size(tvirt2TMP),')'
                  call mem_dealloc(tvirt2TMP)
                  IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
                  IF(DECinfo%MemDebugPrint)print*,'STD: dealloc tvirt(',size(tvirt),')'
                  call mem_dealloc(tvirt)
               ENDIF
               IF(DECinfo%MemDebugPrint)THEN
                  IF(use_bg_buf)THEN
                     MaxMemoryUsageGB = (buf_realk%max_usage-2)*8.0E-9_realk
                     buf_realk%max_usage = MAX(SaveMaxMemoryUsage,buf_realk%max_usage)
                  ELSE
                     MaxMemoryUsageGB = (max_mem_used_global-2)*1.0E-9_realk
                     max_mem_used_global = MAX(SaveMaxMemoryUsage,max_mem_used_global)
                  ENDIF
                  WRITE(DECinfo%output,*)'RIMP2info: Occupied Tiling MaxMemoryUsage=',MaxMemoryUsageGB
                  WRITE(DECinfo%output,*)'RIMP2info: Occupied Tiling MemoryEstimateGB=',MemoryEstimateGB
                  IF(MaxMemoryUsageGB.GT.MemoryEstimateGB)THEN
                     print*,'RIMP2info: Occupied Tiling MaxMemoryUsage=',MaxMemoryUsageGB
                     print*,'RIMP2info: Occupied Tiling MemoryEstimateGB=',MemoryEstimateGB
                     call lsquit('RIMP2info: MaxMemoryUsage.GT.MemoryEstimateGB',-1)
                  ENDIF
               ENDIF
            ELSE
               !Calculate and partial transform to local basis - transform occupied indices
               nsize1 = nocc*nocc*(nvirtOut*i8)*nvirt
               nsize2 = nocc*nocc*(nvirtOut*i8)*nvirtOut
               IF(use_bg_buf)THEN
                  IF(DECinfo%MemDebugPrint)call printBGinfo()
                  IF(DECinfo%MemDebugPrint)print*,'BG: alloc tvirt2(',nsize2,')'
                  call mem_pseudo_alloc(tvirt2,nsize2)
                  IF(DECinfo%MemDebugPrint)call printBGinfo()
                  IF(DECinfo%MemDebugPrint)print*,'BG: alloc tvirt(',nsize1,')'
                  call mem_pseudo_alloc(tvirt,nsize1) !IDIAG,JDIAG,ALOC,BDIAG        
               ELSE
                  IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
                  IF(DECinfo%MemDebugPrint)print*,'STD: alloc tvirt2(',nsize2,')'
                  call mem_alloc(tvirt2,nsize2,'RIMP2:tvirt2b')
                  IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
                  IF(DECinfo%MemDebugPrint)print*,'STD: alloc tvirt(',nsize1,')'
                  call mem_alloc(tvirt,nsize1,'RIMP2:tvirtb') !IDIAG,JDIAG,ALOC,BDIAG
               ENDIF
               !$acc enter data create(tvirt,tvirt2) if(UseGPU)
               offsetO=0           
               IF(DECinfo%DECNP)THEN
                  call RIMP2_calc_tvirtA(nvirt,nocc,nvirtOut,NBA,Calpha,EVocc,EVvirt,tvirt,UvirtT,nocc,offsetO,UseGPU)
               ELSE
                  call RIMP2_calc_tvirtA(nvirt,nocc,nvirtOut,NBA,Calpha,EVocc,EVvirt,tvirt,UvirtEOST,nocc,offsetO,UseGPU)
               ENDIF              
               !Transform first Virtual index (IDIAG,JDIAG,ALOC,BDIAG) => (IDIAG,JDIAG,ALOC,BLOC)
               M = nocc*nocc*nvirtOut     !rows of Output Matrix
               N = nvirtOut               !columns of Output Matrix
               K = nvirt                  !summation dimension
               IF(DECinfo%DECNP)THEN
                  IF(UseGPU)THEN
                     call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,tvirt,M,UvirtT,K,0.0E0_realk,tvirt2,M,&
                          & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                  ELSE
                     call dgemm('N','N',M,N,K,1.0E0_realk,tvirt,M,UvirtT,K,0.0E0_realk,tvirt2,M)
                  ENDIF
               ELSE
                  IF(UseGPU)THEN
                     call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,tvirt,M,UvirtEOST,K,0.0E0_realk,tvirt2,M,&
                          & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
                  ELSE
                     call dgemm('N','N',M,N,K,1.0E0_realk,tvirt,M,UvirtEOST,K,0.0E0_realk,tvirt2,M)
                  ENDIF
               ENDIF
               !$acc exit data delete(tvirt) if(UseGPU)
               IF(use_bg_buf)THEN
                  IF(DECinfo%MemDebugPrint)call printBGinfo()
                  IF(DECinfo%MemDebugPrint)print*,'BG: dealloc tvirt(',size(tvirt),')'
                  call mem_pseudo_dealloc(tvirt)
               ELSE
                  IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
                  IF(DECinfo%MemDebugPrint)print*,'STD: dealloc tvirt(',size(tvirt),')'
                  call mem_dealloc(tvirt)
               ENDIF
            ENDIF
            nsize = nocc*nocc*(nvirtOut*i8)*nvirtOut
            IF(use_bg_buf)THEN
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: alloc tvirt3(',nsize,')'
               call mem_pseudo_alloc(tvirt3,nsize)
            ELSE
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: alloc tvirt3(',nsize,')'
               call mem_alloc(tvirt3,nsize,'RIMP2:tvirt3b')
            ENDIF
            !Transform first occupied index (IDIAG,JDIAG,ALOC,BLOC) => (ILOC,JDIAG,ALOC,BLOC)
            M = nocc                    !rows of Output Matrix
            N = nocc*nvirtOut*nvirtOut  !columns of Output Matrix
            K = nocc                    !summation dimension
            if(UseGPU)then
               !$acc enter data create(tvirt3)
               call ls_dgemm_acc('T','N',M,N,K,1.0E0_realk,UoccT,K,tvirt2,M,0.0E0_realk,tvirt3,M,&
                    & int((i8*K)*M,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
               !$acc exit data delete(tvirt2)
            else
               call dgemm('T','N',M,N,K,1.0E0_realk,UoccT,K,tvirt2,M,0.0E0_realk,tvirt3,M)
            endif
            !transform last occ index to local basis and reorder 
            IF(.NOT.use_bg_buf)call tensor_ainit(tvirtEOS,dimvirt,4)
            !$acc enter data create(tvirtEOS%elm1) if(UseGPU)
            call RIMP2_calc_tvirtB(nvirtOut,nocc,tvirt3,UoccT,tvirtEOS%elm1,UseGPU)
            !$acc exit data copyout(tvirtEOS%elm1) delete(tvirt3) if(UseGPU)
            IF(use_bg_buf)THEN
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: dealloc tvirt3(',size(tvirt3),')'
               call mem_pseudo_dealloc(tvirt3)
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: dealloc tvirt2(',size(tvirt2),')'
               call mem_pseudo_dealloc(tvirt2)
            ELSE
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: dealloc tvirt3(',size(tvirt3),')'
               call mem_dealloc(tvirt3)
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: dealloc tvirt2(',size(tvirt2),')'
               call mem_dealloc(tvirt2)
            ENDIF
         ENDIF
         !        CALL LSTIMER('RIMP2: tvirtEOS',TS3,TE3,LUPRI,FORCEPRINT)
      ELSE
         IF(.NOT.use_bg_buf)Then
            call tensor_ainit(tvirtEOS,dimvirt,4)
         ENDIF
         nSize = nvirtOut*nocc*nvirtOut*nocc
         call ls_dzero8(tvirtEOS%elm1,nSize)
      ENDIF
#if defined(VAR_OPENACC) && defined(VAR_CUDA)
      call get_dev_mem(total_gpu,free_gpu) !free_gpu is amount of free memory in BYTES     
      IF(DECinfo%MemDebugPrint.OR.DECinfo%PL>2)then
         WRITE(DECinfo%output,'(A,F18.2,A)')'DECRIMP2: Memory available on device (step 7)     ',free_gpu*1.0E0_realk,' Bytes'
         WRITE(DECinfo%output,'(A,F18.2,A)')'DECRIMP2: Additional memory requirement in Step 7 ',&
            & (nba*nvirt*noccEOS*2)*8.0E0_realk,' Bytes'     
      endif
      IF((nba*nvirt*noccEOS*2)*8.0E0_realk.GT.free_gpu*1.0E0_realk)THEN
         print*,'DECRIMP2: Memory available on device (step 7)     ',free_gpu*1.0E0_realk,' Bytes'
         print*,'DECRIMP2: Additional memory requirement in Step 7 ',(nba*nvirt*noccEOS*2)*8.0E0_realk,' Bytes'     
         call lsquit('DECRIMP2: Not enough memory on the device for step 6')
      ENDIF
#endif
   end if not_DECNP_1

   !=====================================================================================
   !  Major Step 7: Generate goccEOS(nvirt,noccEOS,nvirt,noccEOS)
   !=====================================================================================

   IF(NBA.GT.0)THEN
      !     CALL LSTIMER('START ',TS3,TE3,LUPRI,FORCEPRINT)
      nsize = nba*nvirt*noccOut
      IF(use_bg_buf)THEN
         IF(DECinfo%MemDebugPrint)call printBGinfo()
         IF(DECinfo%MemDebugPrint)print*,'BG: alloc Calpha2(',nsize,')'
         call mem_pseudo_alloc(Calpha2,nsize)
         IF(DECinfo%MemDebugPrint)call printBGinfo()
         IF(DECinfo%MemDebugPrint)print*,'BG: alloc Calpha3(',nsize,')'
         call mem_pseudo_alloc(Calpha3,nsize)
      ELSE
         IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
         IF(DECinfo%MemDebugPrint)print*,'STD: alloc Calpha2(',nsize,')'
         call mem_alloc(Calpha2,nsize,'RIMP2:Calha2')
         IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
         IF(DECinfo%MemDebugPrint)print*,'STD: alloc Calpha3(',nsize,')'
         call mem_alloc(Calpha3,nsize,'RIMP2:Calha3')
      ENDIF
      ! Transform Calpha(ALPHA,a,i) to local occupied index and local Virt
      ! Transform index delta to local occupied index 
      !(alphaAux;gamma,Jloc) = (alphaAux;gamma,J)*U(J,Jloc)     UoccEOST(iDIAG,iLOC)
      M = nba*nvirt  !rows of Output Matrix
      N = noccOut          !columns of Output Matrix
      K = nocc             !summation dimension
      !$acc enter data create(Calpha2,Calpha3) if(UseGPU)
      IF(DECinfo%DECNP)THEN
         IF(UseGPU)THEN
            call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccT,K,0.0E0_realk,Calpha2,M,&
                 & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
         ELSE
            call dgemm('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccT,K,0.0E0_realk,Calpha2,M)
         ENDIF
      ELSE
         IF(UseGPU)THEN
            call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccEOST,K,0.0E0_realk,Calpha2,M,&
                 & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
         ELSE
            call dgemm('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccEOST,K,0.0E0_realk,Calpha2,M)
         ENDIF
      ENDIF
      call RIMP2_TransAlpha1(nvirt,noccOut,nba,UvirtT,Calpha2,Calpha3,useGPU)
      !$acc exit data delete(Calpha2) if(UseGPU)
      IF(.NOT.use_bg_buf) call tensor_ainit(goccEOS,dimocc,4)
      !$acc enter data create(goccEOS%elm1) if(UseGPU)
      call RIMP2_calc_gocc(nvirt,noccOut,NBA,Calpha3,goccEOS%elm1)
      !$acc exit data copyout(goccEOS%elm1) delete(Calpha3) if(UseGPU)
      IF(use_bg_buf)THEN
         IF(DECinfo%MemDebugPrint)call printBGinfo()
         IF(DECinfo%MemDebugPrint)print*,'BG: dealloc Calpha3(',size(Calpha3),')'
         call mem_pseudo_dealloc(Calpha3)
         IF(DECinfo%MemDebugPrint)call printBGinfo()
         IF(DECinfo%MemDebugPrint)print*,'BG: dealloc Calpha2(',size(Calpha2),')'
         call mem_pseudo_dealloc(Calpha2)
      ELSE
         IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
         IF(DECinfo%MemDebugPrint)print*,'STD: dealloc Calpha3(',size(Calpha3),')'
         call mem_dealloc(Calpha3)
         IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
         IF(DECinfo%MemDebugPrint)print*,'STD: dealloc Calpha2(',size(Calpha2),')'
         call mem_dealloc(Calpha2)
      ENDIF
      !     CALL LSTIMER('RIMP2: goccEOS',TS3,TE3,LUPRI,FORCEPRINT)
   ELSE
      IF(.NOT.use_bg_buf)call tensor_ainit(goccEOS,dimocc,4)
      nSize = nvirt*noccOut*nvirt*noccOut
      call ls_dzero8(goccEOS%elm1,nsize)
   ENDIF

   !=====================================================================================
   !  Major Step 8: Generate gvirtEOS(nvirtEOS,nocc,nvirtEOS,nocctot)
   !=====================================================================================
   not_DECNP_2: if (.not. DECinfo%DECNP) then
#if defined(VAR_OPENACC) && defined(VAR_CUDA)
      call get_dev_mem(total_gpu,free_gpu) !free_gpu is amount of free memory in BYTES     
      IF(DECinfo%MemDebugPrint.OR.DECinfo%PL>2)then
         WRITE(DECinfo%output,'(A,F18.2,A)')'DECRIMP2: Memory available on device (step 8)     ',free_gpu*1.0E0_realk,' Bytes'
         WRITE(DECinfo%output,'(A,F18.2,A)')'DECRIMP2: Additional memory requirement in Step 8 ',&
            & (nba*nvirt*nocctot*2)*8.0E0_realk,' Bytes'     
      endif
      IF((nba*nvirt*nocctot*2)*8.0E0_realk.GT.free_gpu*1.0E0_realk)THEN
         print*,'DECRIMP2: Memory available on device (step 8)     ',free_gpu*1.0E0_realk,' Bytes'
         print*,'DECRIMP2: Additional memory requirement in Step 8 ',(nba*nvirt*nocctot*2)*8.0E0_realk,' Bytes'     
         call lsquit('DECRIMP2: Not enough memory on the device for step 6')
      ENDIF
#endif

      dimvirt = [nvirtOut,nocc,nvirtOut,nocctot]   ! Output order
      IF(NBA.GT.0)THEN
         !        CALL LSTIMER('START ',TS3,TE3,LUPRI,FORCEPRINT)
         IF(fc)THEN
            nsize2 = nba*nvirt*nocctot
            nsize3 = nba*nvirt*nocctot
            IF(use_bg_buf)THEN
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: alloc Calpha2(',nsize2,')'
               call mem_pseudo_alloc(Calpha2,nsize2)
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: alloc Calpha3(',nsize3,')'
               call mem_pseudo_alloc(Calpha3,nsize3)
            ELSE
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: alloc Calpha2(',nsize2,')'
               call mem_alloc(Calpha2,nsize2,'RIMP2:Calha2B')
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: alloc Calpha3(',nsize3,')'
               call mem_alloc(Calpha3,nsize3,'RIMP2:Calha3B')
            ENDIF
            !Look at the MP2 code for discussion on frozen core and first_order_integrals
            !and the order of core and valence in nocctot
            !$acc enter data create(Calpha3)  if(UseGPU)
            call PlaceCoreOrbFirst(Calpha,NBA,nvirt,nocctot,ncore,nocc,Calpha3,UseGPU)
            ! Transform index delta to local occupied index 
            !(alphaAux;gamma,Jloc) = (alphaAux;gamma,J)*U(J,Jloc)    
            M = nba*nvirt        !rows of Output Matrix
            N = nocctot          !columns of Output Matrix
            K = nocctot          !summation dimension
            IF(UseGPU)THEN
               !$acc enter data create(Calpha2) 
               call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,Calpha3,M,UoccallT,K,0.0E0_realk,Calpha2,M,&
                    & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
               !$acc exit data delete(Calpha3)
            ELSE
               call dgemm('N','N',M,N,K,1.0E0_realk,Calpha3,M,UoccallT,K,0.0E0_realk,Calpha2,M)
            ENDIF
            IF(use_bg_buf)THEN
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: dealloc Calpha3(',size(Calpha3),')'
               call mem_pseudo_dealloc(Calpha3)
            ELSE
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: dealloc Calpha3(',size(Calpha3),')'
               call mem_dealloc(Calpha3)
            ENDIF
         ELSE
            nsize = nba*nvirt*nocc
            IF(use_bg_buf)THEN
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: alloc Calpha2(',nsize,')'
               call mem_pseudo_alloc(Calpha2,nsize)
            ELSE
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: alloc Calpha2(',nsize,')'
               call mem_alloc(Calpha2,nsize,'RIMP2:Calha2C')
            ENDIF
            ! Transform index delta to local occupied index 
            !(alphaAux;gamma,Jloc) = (alphaAux;gamma,J)*U(J,Jloc)     UoccEOST(iDIAG,iLOC)
            M = nba*nvirt        !rows of Output Matrix
            N = nocc             !columns of Output Matrix
            K = nocc             !summation dimension
            IF(UseGPU)THEN
               !$acc enter data create(Calpha2)
               call ls_dgemm_acc('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccT,K,0.0E0_realk,Calpha2,M,&
                    & int((i8*M)*K,kind=8),int(K*(N*i8),kind=8),int(M*(N*i8),kind=8),async_id,cublas_handle)
            ELSE
               call dgemm('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccT,K,0.0E0_realk,Calpha2,M)
            ENDIF
         ENDIF
         nsize = nba*nvirtOut*nocctot
         IF(use_bg_buf)THEN
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: alloc Calpha3(',nsize,')'
            call mem_pseudo_alloc(Calpha3,nsize)
         ELSE
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: alloc Calpha3(',nsize,')'
            call mem_alloc(Calpha3,nsize,'RIMP2:Calha3C')
         ENDIF
         !$acc enter data create(Calpha3) if(UseGPU)
         IF(DECinfo%DECNP)THEN
            call RIMP2_TransAlpha2(nocctot,nvirt,nvirtOut,nba,UvirtT,Calpha2,Calpha3,useGPU)
         ELSE
            call RIMP2_TransAlpha2(nocctot,nvirt,nvirtOut,nba,UvirtEOST,Calpha2,Calpha3,useGPU)
         ENDIF
         !$acc exit data delete(Calpha2) if(UseGPU)
         IF(.NOT.use_bg_buf)call tensor_ainit(gvirtEOS,dimvirt,4)
         !$acc enter data create(gvirtEOS%elm1) if(UseGPU)
         call RIMP2_calc_gvirt(nvirtOut,nocctot,NBA,nocc,Calpha3,gvirtEOS%elm1,offset,useGPU)
         !$acc exit data copyout(gvirtEOS%elm1) delete(Calpha3) if(UseGPU)

         IF(use_bg_buf)THEN
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: dealloc Calpha3(',size(Calpha3),')'
            call mem_pseudo_dealloc(Calpha3)
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: dealloc Calpha2(',size(Calpha2),')'
            call mem_pseudo_dealloc(Calpha2)
         ELSE
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: dealloc Calpha3(',size(Calpha3),')'
            call mem_dealloc(Calpha3)
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: dealloc Calpha2(',size(Calpha2),')'
            call mem_dealloc(Calpha2)
         ENDIF
         IF(.NOT.first_order)THEN
            !$acc exit data delete(Calpha) if(UseGPU)
            IF(use_bg_buf)THEN
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: dealloc Calpha(',size(Calpha),')'
               call mem_pseudo_dealloc(Calpha)
            ELSE
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: dealloc Calpha(',size(Calpha),')'
               call mem_dealloc(Calpha)
            ENDIF
         ENDIF   
         !        CALL LSTIMER('RIMP2: gvirtEOS',TS3,TE3,LUPRI,FORCEPRINT)
      ELSE
         IF(.NOT.use_bg_buf)call tensor_ainit(gvirtEOS,dimvirt,4)
         nSize = nvirtOut*nocc*nvirtOut*nocctot
         call ls_dzero8(gvirtEOS%elm1,nsize)
      ENDIF
   else ! DECNP: dealloc stuff
      if (.not.first_order) then
         if (NBA > 0) then
            !$acc exit data delete(Calpha) if(UseGPU)
            if(use_bg_buf)then
               IF(DECinfo%MemDebugPrint)call printBGinfo()
               IF(DECinfo%MemDebugPrint)print*,'BG: dealloc Calpha(',size(Calpha),')'
               call mem_pseudo_dealloc(Calpha)
            else
               IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
               IF(DECinfo%MemDebugPrint)print*,'STD: dealloc Calpha(',size(Calpha),')'
               call mem_dealloc(Calpha)
            endif
         endif
      end if
   end if not_DECNP_2

   !=====================================================================================
   !  Major Step 9: Collect toccEOS, tvirtEOS, goccEOS, and gvirtEOS
   !=====================================================================================
   CALL LSTIMER('RIMP2: toccEOS,goccEOS,..',TS2,TE2,LUPRI,FORCEPRINT)

#ifdef VAR_MPI
   IF(CollaborateWithSlaves) then
      call time_start_phase( PHASE_IDLE )
      call lsmpi_barrier(infpar%lg_comm)
      call time_start_phase( PHASE_COMM )
      CALL LSTIMER('RIMP2: Load imbalance',TS2,TE2,LUPRI,FORCEPRINT)
      ! occupied part
      nSize = nvirt*noccEOS*nvirt*noccEOS
      call lsmpi_reduction(toccEOS%elm1,nsize,infpar%master,infpar%lg_comm)
      nSize = nvirt*noccEOS*nvirt*noccEOS
      call lsmpi_reduction(goccEOS%elm1,nSize,infpar%master,infpar%lg_comm)
      ! virtual part
      if (.not. DECinfo%DECNP) then
         nSize = nvirtEOS*nocc*nvirtEOS*nocc
         call lsmpi_reduction(tvirtEOS%elm1,nSize,infpar%master,infpar%lg_comm)
         nSize = nvirtEOS*nocc*nvirtEOS*nocctot
         call lsmpi_reduction(gvirtEOS%elm1,nsize,infpar%master,infpar%lg_comm)
      end if
      call time_start_phase(PHASE_WORK)
      if (.not. Master) then
         IF(DECinfo%MemDebugPrint)call printBGinfo()
         IF(DECinfo%MemDebugPrint)print*,'BG: dealloc tensor goccEOS'
         call tensor_free(goccEOS)
         IF(DECinfo%MemDebugPrint)call printBGinfo()
         IF(DECinfo%MemDebugPrint)print*,'BG: dealloc tensor toccEOS'
         call tensor_free(toccEOS)
         if (.not. DECinfo%DECNP) then
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: dealloc tensor gvirtEOS'
            call tensor_free(gvirtEOS)
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: dealloc tensor tvirtEOS'
            call tensor_free(tvirtEOS)
         end if
      endif
      CALL LSTIMER('RIMP2: Reduction toccEOS,goccEOS,..',TS2,TE2,LUPRI,FORCEPRINT)
   ENDIF
#endif

   IF(first_order)THEN

      !=====================================================================================
      !  first_order prop: Generate djik(nvirtAOS,noccEOS,noccEOS,noccAOS=nocctot)
      !=====================================================================================
      dimvirt = [nvirt,noccEOS,noccEOS,nocctot]   ! Output order
      IF(NBA.GT.0)THEN
         nsize2 = nba*MAX(nvirt*noccEOS,nocctot*nocctot)
         nsize3 = nba*MAX(nvirt*noccEOS,nocc*nocctot)
         IF(use_bg_buf)THEN
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: alloc Calpha2(',nsize2,')'
            call mem_pseudo_alloc(Calpha2,nsize2)
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: alloc Calpha3(',nsize3,')'
            call mem_pseudo_alloc(Calpha3,nsize3)
         ELSE
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: alloc Calpha2(',nsize2,')'
            call mem_alloc(Calpha2,nsize2,'RIMP2:Calha2D')
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: alloc Calpha3(',nsize3,')'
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
            call dgemm('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccEOST,K,0.0E0_realk,Calpha2,M)
         endif
            !(alphaAux,nvirtAOS,noccEOS) = (alphaAux;nvirt,noccEOS)*UvirtT(nvirt,nvirtAOS)
         call RIMP2_TransAlpha2(noccEOS,nvirt,nvirt,nba,UvirtT,Calpha2,Calpha3,useGPU)
         !$acc exit data delete(Calpha2) if(useGPU)
         !       CALL LSTIMER('START ',TS2,TE2,LUPRI)
         intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
         intspec(2) = 'R' !Regular AO basis function on center 3
         intspec(3) = 'R' !Regular AO basis function on center 4
         intspec(4) = 'C' !Coulomb Operator
         intspec(5) = 'C' !Coulomb Operator
         call Build_CalphaMO2(MyFragment%mylsitem,master,nbasis,nbasis,nbasisAux,LUPRI,&
            & FORCEPRINT,CollaborateWithSlaves,CoccEOS,noccEOS,CoccTmp,nCoccTmp,&
            & mynum,numnodes,CalphaOcc,NBA,ABdecomp,ABdecompCreate,intspec,use_bg_buf)
         !        CALL LSTIMER('DECRIMP2: CalphaOO',TS2,TE2,LUPRI,FORCEPRINT)
         IF(nCoccTmp.NE.nocctot)call lsquit('Error in djik dim4',-1)
         !  djikEOS(nvirtAOS,noccEOS,noccEOS,noccAOS)
         IF(.NOT.use_bg_buf)call tensor_ainit(djik,dimvirt,4)
         !$acc enter data create(djik%elm1) copyin(CalphaOcc) if(useGPU)
         call RIMP2_calc_gen4DimFO(NBA,Calpha3,nvirt,noccEOS,CalphaOcc,noccEOS,nocctot,djik%elm1,useGPU)
         !$acc exit data delete(Calpha3,CalphaOcc) copyout(djik%elm1) if(useGPU)
         IF(use_bg_buf)THEN
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: dealloc CalphaOcc(',size(CalphaOcc),')'
            call mem_pseudo_dealloc(CalphaOcc)
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: dealloc Calpha3(',size(Calpha3),')'
            call mem_pseudo_dealloc(Calpha3)
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: dealloc Calpha2(',size(Calpha2),')'
            call mem_pseudo_dealloc(Calpha2)
         ELSE
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: dealloc CalphaOcc(',size(CalphaOcc),')'
            call mem_dealloc(CalphaOcc)
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: dealloc Calpha3(',size(Calpha3),')'
            call mem_dealloc(Calpha3)
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: dealloc Calpha2(',size(Calpha2),')'
            call mem_dealloc(Calpha2)
         ENDIF
         !        CALL LSTIMER('RIMP2: djik',TS3,TE3,LUPRI,FORCEPRINT)
      ELSE
         IF(.NOT.use_bg_buf)call tensor_ainit(djik,dimvirt,4)
         nSize = nvirt*noccEOS*noccEOS*nocctot
         call ls_dzero8(djik%elm1,nsize)
      ENDIF

      !=====================================================================================
      !  first_order prop: Generate blad(nvirtEOS,noccAOS,nvirtEOS,nvirtAOS)
      !=====================================================================================  

      dimvirt = [nvirtEOS,nocc,nvirtEOS,nvirt]   ! Output order
      IF(NBA.GT.0)THEN
         !        CALL LSTIMER('START ',TS3,TE3,LUPRI,FORCEPRINT)
         nsize = nba*nvirt*MAX(nocc,nvirt)
         IF(use_bg_buf)THEN
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: alloc Calpha2(',nsize,')'
            call mem_pseudo_alloc(Calpha2,nsize)
         ELSE
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: alloc Calpha2(',nsize,')'
            call mem_alloc(Calpha2,nsize,'RIMP2:Calha2E')
         ENDIF
         !(alphaAux,nvirtEOS,noccAOS) = (alphaAux;nvirt,noccAOS)*Uvirt(nvirt,nvirtEOS)
         nsize = nba*nvirtEOS*nocc
         IF(use_bg_buf)THEN
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: alloc Calpha3(',nsize,')'
            call mem_pseudo_alloc(Calpha3,nsize)
         ELSE
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: alloc Calpha3(',nsize,')'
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
            call dgemm('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccT,K,0.0E0_realk,Calpha2,M)
         ENDIF
         call RIMP2_TransAlpha2(nocc,nvirt,nvirtEOS,nba,UvirtEOST,Calpha2,Calpha3,useGPU)   
         !$acc exit data delete(Calpha2,Calpha) if(UseGPU)
         !        CALL LSTIMER('START ',TS2,TE2,LUPRI)
         intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
         intspec(2) = 'R' !Regular AO basis function on center 3
         intspec(3) = 'R' !Regular AO basis function on center 4
         intspec(4) = 'C' !Coulomb Operator
         intspec(5) = 'C' !Coulomb Operator
         call Build_CalphaMO2(MyFragment%mylsitem,master,nbasis,nbasis,nbasisAux,LUPRI,&
            & FORCEPRINT,CollaborateWithSlaves,CvirtEOS,nvirtEOS,CvirtAOS,nvirt,&
            & mynum,numnodes,CalphaVV,NBA,ABdecomp,ABdecompCreate,intspec,use_bg_buf)
         !        CALL LSTIMER('DECRIMP2: CalphaVV',TS2,TE2,LUPRI,FORCEPRINT)
         !generate blad(nvirtEOS,noccAOS,nvirtEOS,nvirtAOS)
         IF(.NOT.use_bg_buf)call tensor_ainit(blad,dimvirt,4)
         !$acc enter data create(blad%elm1) copyin(CalphaVV)  if(UseGPU)
         call RIMP2_calc_gen4DimFO(NBA,Calpha3,nvirtEOS,nocc,CalphaVV,nvirtEOS,nvirt,blad%elm1,UseGPU)
         !$acc exit data delete(Calpha3,CalphaVV) copyout(blad%elm1)  if(UseGPU) 
         IF(use_bg_buf)THEN
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: dealloc CalphaVV(',size(CalphaVV),')'
            call mem_pseudo_dealloc(CalphaVV)
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: dealloc Calpha3(',size(Calpha3),')'
            call mem_pseudo_dealloc(Calpha3)
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: dealloc Calpha2(',size(Calpha2),')'
            call mem_pseudo_dealloc(Calpha2)
            IF(DECinfo%MemDebugPrint)call printBGinfo()
            IF(DECinfo%MemDebugPrint)print*,'BG: dealloc Calpha(',size(Calpha),')'
            call mem_pseudo_dealloc(Calpha)
         ELSE
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: dealloc CalphaVV(',size(CalphaVV),')'
            call mem_dealloc(CalphaVV)
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: dealloc Calpha3(',size(Calpha3),')'
            call mem_dealloc(Calpha3)
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: dealloc Calpha2(',size(Calpha2),')'
            call mem_dealloc(Calpha2)
            IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
            IF(DECinfo%MemDebugPrint)print*,'STD: dealloc Calpha(',size(Calpha),')'
            call mem_dealloc(Calpha)
         ENDIF
         !        CALL LSTIMER('RIMP2: blad',TS3,TE3,LUPRI,FORCEPRINT)
      ELSE
         IF(.NOT.use_bg_buf)call tensor_ainit(blad,dimvirt,4)
         nSize = nvirtEOS*nocc*nvirtEOS*nvirt
         call ls_dzero8(blad%elm1,nsize)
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
         call lsmpi_reduction(djik%elm1,nsize,infpar%master,infpar%lg_comm)
         nSize = nvirtEOS*nocc*nvirtEOS*nvirt
         call lsmpi_reduction(blad%elm1,nsize,infpar%master,infpar%lg_comm)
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
      IF(DECinfo%MemDebugPrint)call printBGinfo()
      IF(DECinfo%MemDebugPrint)print*,'BG: dealloc ABdecomp(',size(ABdecomp),')'
      call mem_pseudo_dealloc(ABdecomp) 
      IF(DECinfo%MemDebugPrint)call printBGinfo()
      IF(DECinfo%MemDebugPrint)print*,'BG: Before dealloc Evocc etc'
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
      IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
      IF(DECinfo%MemDebugPrint)print*,'STD: dealloc ABdecomp(',size(ABdecomp),')'
      call mem_dealloc(ABdecomp) 
      IF(DECinfo%MemDebugPrint)print*,'STD: Before dealloc EVocc etc'
      IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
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
      IF(DECinfo%MemDebugPrint)print*,'STD: After dealloc EVocc etc'
      IF(DECinfo%MemDebugPrint)call stats_globalmem(6)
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

   IF(DECinfo%MemDebugPrint.OR.DECinfo%PL>2)then
      WRITE(DECinfo%output,'(1X,A)')'MP2MEM: RIMP2_integrals_and_amplitudes_workhorse:'
      WRITE(DECinfo%output,'(1X,A)')'MP2MEM: Memory Statistics at the end of the subroutine'
      call stats_globalmem(DECinfo%output)
#ifdef COMPILER_UNDERSTANDS_FORTRAN_2003
      FLUSH(DECinfo%output)
#endif
   endif

   IF(ChangedDefault)THEN
      call set_default_AOs(oldAORegular,oldAOdfAux) !revert Changes
   ENDIF
   IF(PerformLaplace) call mem_dealloc(LaplaceW)
   IF(DECinfo%MemDebugPrint)THEN
      WRITE(DECinfo%output,*)'RIMP2meminfo: Memory After RIMP2 '
      IF(use_bg_buf)THEN
         WRITE(DECinfo%output,*)'RIMP2meminfo: Memory in Background Buffer=',mem_get_bg_buf_free()*8.0E-9_realk,' GB'
         call printBGinfo()
      ELSE
         MemInGBCollected = 0.0E0_realk
         call get_currently_available_memory(MemInGBCollected)  
         WRITE(DECinfo%output,*)'RIMP2meminfo: Memory available=',MemInGBCollected,' GB'
      ENDIF
   ENDIF

   CALL LSTIMER('DECRIMP2: Finalize',TS2,TE2,LUPRI,FORCEPRINT)
   call LSTIMER('DEC-RIMP2 ',TS,TE,DECinfo%output,ForcePrint)
#ifdef VAR_TIME
   call time_phases_get_diff(current_wt=phase_cntrs)
   time_w = phase_cntrs( PHASE_WORK_IDX )
   time_c = phase_cntrs( PHASE_COMM_IDX )
   time_i = phase_cntrs( PHASE_IDLE_IDX )  
   write(*,'(A,g10.3,A)')"DECRIMP2 time WORK",time_w," seconds"
   write(*,'(A,g10.3,A)')"DECRIMP2 time COMM",time_c," seconds"
   write(*,'(A,g10.3,A)')"DECRIMP2 time IDLE",time_i," seconds"
#ifdef VAR_PAPI
   CALL LS_GETTIM(CPUTIME,WALLTIMEEND)
   WTIME = WALLTIMEEND-WALLTIMESTART  
   CALL ls_TIMTXT('>>>  WALL Time used in RIMP2_integrals_and_amp is ',WTIME,LUPRI)
   papiflops=0 ! zero flops (this is probably redundant)
   call myPAPI_stop(eventset2,papiflops)
   write(LUPRI,*) 'FLOPS for RIMP2_integrals_and_amplitudes   = ', papiflops
   write(LUPRI,*) 'FLOPS/s for RIMP2_integrals_and_amplitudes = ', papiflops/WTIME
#endif
#endif
end subroutine RIMP2_integrals_and_amplitudes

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
         Tvirt(A,L) = exp(EpsVirt(A)*LaplaceAmp(L))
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
         Tocc(I,L) = exp(-EpsOcc(I)*LaplaceAmp(L))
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

!> Purpose: Construct the occupied doubles amplitudes partly transformed. wrapper
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_toccA(nvirt,nocc,noccEOS,NBA,Calpha,EVocc,EVvirt,tocc,UoccEOST,nvirt2,offset2,UseGPU)
   implicit none
   integer,intent(in) :: nvirt,nocc,noccEOS,NBA,nvirt2,offset2
   logical,intent(in) :: UseGPU
   !alphaCD(NBA,nvirt,nocc) is in the diagonal basis 
   real(realk),intent(in) :: Calpha(NBA,nvirt,nocc)
   real(realk),intent(in) :: EVocc(nocc),EVvirt(nvirt),UoccEOST(nocc,noccEOS)
   real(realk),intent(inout) :: tocc(nocc,noccEOS,nvirt,nvirt2)
   IF(UseGPU)THEN
      call RIMP2_calc_toccAGPU(nvirt,nocc,noccEOS,NBA,Calpha,EVocc,EVvirt,tocc,UoccEOST,nvirt2,offset2)
   ELSE
      call RIMP2_calc_toccACPU(nvirt,nocc,noccEOS,NBA,Calpha,EVocc,EVvirt,tocc,UoccEOST,nvirt2,offset2)
   ENDIF
END subroutine RIMP2_calc_toccA

!> Purpose: Construct the occupied doubles amplitudes partly transformed. GPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_toccAGPU(nvirt,nocc,noccEOS,NBA,Calpha,EVocc,EVvirt,tocc,UoccEOST,nvirt2,offset2)
   implicit none
   integer,intent(in) :: nvirt,nocc,noccEOS,NBA,nvirt2,offset2
   real(realk),intent(in) :: Calpha(NBA,nvirt,nocc)
   real(realk),intent(in) :: EVocc(nocc),EVvirt(nvirt),UoccEOST(nocc,noccEOS)
   real(realk),intent(inout) :: tocc(nocc,noccEOS,nvirt,nvirt2)
   !
   integer :: BDIAG,ADIAG,IDIAG,JDIAG,ALPHAAUX,ILOC,JLOC
   real(realk) :: gmocont,deltaEPS,TMP,gpuflops
   real(realk) :: toccTMP(nocc)
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(3)&
   !$ACC PRIVATE(BDIAG,ADIAG,IDIAG,JDIAG,&
   !$ACC         ALPHAAUX,ILOC,JLOC,gmocont,deltaEPS,toccTMP,TMP) &
   !$acc firstprivate(nvirt,nocc,noccEOS,NBA,nvirt2,offset2) &
   !$acc present(tocc,Calpha,UoccEOST,EVocc,EVvirt)
#else
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) &
   !$OMP PRIVATE(BDIAG,ADIAG,IDIAG,JDIAG,&
   !$OMP         ALPHAAUX,ILOC,JLOC,gmocont,deltaEPS,toccTMP,TMP) &
   !$OMP SHARED(nvirt,nocc,noccEOS,NBA,Calpha,EVocc,EVvirt,tocc,UoccEOST,nvirt2,offset2)
#endif
   do BDIAG=1,nvirt2
      do ADIAG=1,nvirt
         do IDIAG=1,nocc
#ifdef VAR_OPENACC
            !$ACC loop seq
#endif 
            do JDIAG=1,nocc
               gmocont = 0.0E0_realk  
#ifdef VAR_OPENACC
               !$ACC loop seq
#endif 
               do ALPHAAUX=1,nba  
                  gmocont = gmocont + Calpha(ALPHAAUX,ADIAG,IDIAG)*Calpha(ALPHAAUX,offset2+BDIAG,JDIAG)
               enddo
               deltaEPS = EVocc(IDIAG)+EVocc(JDIAG)-EVvirt(offset2+BDIAG)-EVvirt(ADIAG)
               toccTMP(JDIAG)=gmocont/deltaEPS                
            enddo
#ifdef VAR_OPENACC
            !$ACC loop seq
#endif 
            do jLOC=1,noccEOS
               TMP = 0.0E0_realk
#ifdef VAR_OPENACC
               !$ACC loop seq
#endif 
               do JDIAG=1,nocc
                  TMP = TMP + toccTMP(JDIAG)*UoccEOST(jDIAG,jLOC)
               enddo
               tocc(IDIAG,JLOC,ADIAG,BDIAG) = TMP
            enddo
         enddo
      enddo
   enddo
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
   !  gpuflops = NBA*nocc*nocc*nvirt*nvirt + nocc*nocc*nvirt*nvirt*noccEOS
   !  call AddFLOP_FLOPonGPUaccouting(gpuflops)
#else
   !$OMP END PARALLEL DO
#endif
END subroutine RIMP2_calc_toccAGPU

!> Purpose: Construct the occupied doubles amplitudes partly transformed. CPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_toccACPU(nvirt,nocc,noccEOS,NBA,Calpha,EVocc,EVvirt,tocc,UoccEOST,nvirt2,offset2)
   implicit none
   integer,intent(in) :: nvirt,nocc,noccEOS,NBA,nvirt2,offset2
   real(realk),intent(in) :: Calpha(NBA,nvirt,nocc)
   real(realk),intent(in) :: EVocc(nocc),EVvirt(nvirt),UoccEOST(nocc,noccEOS)
   real(realk),intent(inout) :: tocc(nocc,noccEOS,nvirt,nvirt2)
   !
   integer :: BDIAG,ADIAG,IDIAG,JDIAG,ALPHAAUX,ILOC,JLOC
   real(realk) :: gmocont,deltaEPS,TMP,gpuflops
   real(realk) :: toccTMP(nocc)
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) &
   !$OMP PRIVATE(BDIAG,ADIAG,IDIAG,JDIAG,&
   !$OMP         ALPHAAUX,ILOC,JLOC,gmocont,deltaEPS,toccTMP,TMP) &
   !$OMP SHARED(nvirt,nocc,noccEOS,NBA,Calpha,EVocc,EVvirt,tocc,UoccEOST,nvirt2,offset2)
   do BDIAG=1,nvirt2
      do ADIAG=1,nvirt
         do IDIAG=1,nocc
            do JDIAG=1,nocc
               gmocont = 0.0E0_realk  
               do ALPHAAUX=1,nba  
                  gmocont = gmocont + Calpha(ALPHAAUX,ADIAG,IDIAG)*Calpha(ALPHAAUX,offset2+BDIAG,JDIAG)
               enddo
               deltaEPS = EVocc(IDIAG)+EVocc(JDIAG)-EVvirt(offset2+BDIAG)-EVvirt(ADIAG)
               toccTMP(JDIAG)=gmocont/deltaEPS                
            enddo
            do jLOC=1,noccEOS
               TMP = 0.0E0_realk
               do JDIAG=1,nocc
                  TMP = TMP + toccTMP(JDIAG)*UoccEOST(jDIAG,jLOC)
               enddo
               tocc(IDIAG,JLOC,ADIAG,BDIAG) = TMP
            enddo
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO
END subroutine RIMP2_calc_toccACPU

!> Purpose: Construct the virtual doubles amplitudes partly transformed. wrapper
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_tvirtA(nvirt,nocc,nvirtEOS,NBA,Calpha,EVocc,EVvirt,tvirt,&
     &UvirtEOST,nocc2,offset2,UseGPU)
   implicit none
   integer,intent(in) :: nvirt,nocc,nvirtEOS,NBA,nocc2,offset2
   logical,intent(in) :: UseGPU
   real(realk),intent(in) :: Calpha(NBA,nvirt,nocc)
   real(realk),intent(in) :: EVocc(nocc),EVvirt(nvirt),UvirtEOST(nvirt,nvirtEOS)
   real(realk),intent(inout) :: tvirt(nocc,nocc2,nvirtEOS,nvirt)
   IF(UseGPU)THEN
      call RIMP2_calc_tvirtAGPU(nvirt,nocc,nvirtEOS,NBA,Calpha,EVocc,EVvirt,tvirt,&
           &UvirtEOST,nocc2,offset2)
   ELSE
      call RIMP2_calc_tvirtACPU(nvirt,nocc,nvirtEOS,NBA,Calpha,EVocc,EVvirt,tvirt,&
           &UvirtEOST,nocc2,offset2)
   ENDIF
END subroutine RIMP2_calc_tvirtA

!> Purpose: Construct the virtual doubles amplitudes partly transformed. GPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_tvirtAGPU(nvirt,nocc,nvirtEOS,NBA,Calpha,EVocc,EVvirt,tvirt,&
     &UvirtEOST,nocc2,offset2)
   implicit none
   integer,intent(in) :: nvirt,nocc,nvirtEOS,NBA,nocc2,offset2
   real(realk),intent(in) :: Calpha(NBA,nvirt,nocc)
   real(realk),intent(in) :: EVocc(nocc),EVvirt(nvirt),UvirtEOST(nvirt,nvirtEOS)
   real(realk),intent(inout) :: tvirt(nocc,nocc2,nvirtEOS,nvirt)
   !
   integer :: BDIAG,ADIAG,IDIAG,JDIAG,ALPHAAUX,ALOC,BLOC
   real(realk) :: gmocont,deltaEPS,TMP,tvirtTMP(nvirt),gpuflops
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(3) &
   !$ACC& PRIVATE(BDIAG,ADIAG,IDIAG,JDIAG,&
   !$ACC&         ALPHAAUX,ALOC,BLOC,gmocont,deltaEPS,tvirtTMP,TMP)&
   !$acc& firstprivate(nvirt,nocc,nvirtEOS,NBA,offset2,nocc2)&
   !$ACC& present(tvirt,Calpha,UvirtEOST,EVocc,EVvirt)
#else
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) &
   !$OMP PRIVATE(BDIAG,ADIAG,IDIAG,JDIAG,ALPHAAUX,ALOC,BLOC,gmocont,deltaEPS,TMP,tvirtTMP) &
   !$OMP SHARED(nvirt,nocc,nvirtEOS,NBA,Calpha,EVocc,EVvirt,tvirt,UvirtEOST,offset2,nocc2)
#endif
   do JDIAG=1,nocc2
      do IDIAG=1,nocc
         do BDIAG=1,nvirt
#ifdef VAR_OPENACC
            !$ACC loop seq
#endif 
            do ADIAG=1,nvirt
               gmocont = 0.0E0_realk  
#ifdef VAR_OPENACC
               !$ACC loop seq
#endif 
               do ALPHAAUX=1,nba  
                  gmocont = gmocont + Calpha(ALPHAAUX,ADIAG,IDIAG)*Calpha(ALPHAAUX,BDIAG,offset2+JDIAG)
               enddo
               deltaEPS = EVocc(IDIAG)+EVocc(offset2+JDIAG)-EVvirt(BDIAG)-EVvirt(ADIAG)
               tvirtTMP(ADIAG)=gmocont/deltaEPS                
            enddo
#ifdef VAR_OPENACC
            !$ACC loop seq
#endif 
            do ALOC=1,nvirtEOS
               TMP = 0.0E0_realk
#ifdef VAR_OPENACC
               !$ACC loop seq
#endif 
               do ADIAG=1,nvirt
                  TMP = TMP + tvirtTMP(ADIAG)*UvirtEOST(ADIAG,ALOC)
               enddo
               tvirt(IDIAG,JDIAG,ALOC,BDIAG) = TMP
            enddo
         enddo
      enddo
   enddo
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
   !  gpuflops = NBA*nocc*nocc*nvirt*nvirt + nocc*nocc*nvirt*nvirt*nvirtEOS
   !  call AddFLOP_FLOPonGPUaccouting(gpuflops)
#else
   !$OMP END PARALLEL DO
#endif
END subroutine RIMP2_calc_tvirtAGPU

!> Purpose: Construct the virtual doubles amplitudes partly transformed. CPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_tvirtACPU(nvirt,nocc,nvirtEOS,NBA,Calpha,EVocc,EVvirt,&
     & tvirt,UvirtEOST,nocc2,offset2)
   implicit none
   integer,intent(in) :: nvirt,nocc,nvirtEOS,NBA,nocc2,offset2
   real(realk),intent(in) :: Calpha(NBA,nvirt,nocc)
   real(realk),intent(in) :: EVocc(nocc),EVvirt(nvirt),UvirtEOST(nvirt,nvirtEOS)
   real(realk),intent(inout) :: tvirt(nocc,nocc2,nvirtEOS,nvirt)
   !
   integer :: BDIAG,ADIAG,IDIAG,JDIAG,ALPHAAUX,ALOC,BLOC
   real(realk) :: gmocont,deltaEPS,TMP,tvirtTMP(nvirt),gpuflops
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) &
   !$OMP PRIVATE(BDIAG,ADIAG,IDIAG,JDIAG,ALPHAAUX,ALOC,BLOC,gmocont,deltaEPS,TMP,tvirtTMP) &
   !$OMP SHARED(nvirt,nocc,nvirtEOS,NBA,Calpha,EVocc,EVvirt,tvirt,UvirtEOST,offset2,nocc2)
   do JDIAG=1,nocc2
      do IDIAG=1,nocc
         do BDIAG=1,nvirt
            do ADIAG=1,nvirt
               gmocont = 0.0E0_realk  
               do ALPHAAUX=1,nba  
                  gmocont = gmocont + Calpha(ALPHAAUX,ADIAG,IDIAG)*Calpha(ALPHAAUX,BDIAG,offset2+JDIAG)
               enddo
               deltaEPS = EVocc(IDIAG)+EVocc(offset2+JDIAG)-EVvirt(BDIAG)-EVvirt(ADIAG)
               tvirtTMP(ADIAG)=gmocont/deltaEPS                
            enddo
            do ALOC=1,nvirtEOS
               TMP = 0.0E0_realk
               do ADIAG=1,nvirt
                  TMP = TMP + tvirtTMP(ADIAG)*UvirtEOST(ADIAG,ALOC)
               enddo
               tvirt(IDIAG,JDIAG,ALOC,BDIAG) = TMP
            enddo
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO
END subroutine RIMP2_calc_tvirtACPU

!> Purpose: Partly transform occ doubles amplitudes. wrapper
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_toccB(nvirt,noccEOS,tocc,UvirtT,toccEOS,UseGPU)
   implicit none
   integer,intent(in) :: nvirt,noccEOS
   logical,intent(in) :: UseGPU
   
   real(realk),intent(in) :: tocc(noccEOS,noccEOS,nvirt,nvirt),UvirtT(nvirt,nvirt)
   !tocc(occLOC,occLOC,virtDIAG,virtLOC)=(I,J,A,B) !Transform A
   real(realk),intent(inout) :: toccEOS(nvirt,noccEOS,nvirt,noccEOS)
   if(UseGPU)THEN
      call RIMP2_calc_toccBGPU(nvirt,noccEOS,tocc,UvirtT,toccEOS)
   else
      call RIMP2_calc_toccBCPU(nvirt,noccEOS,tocc,UvirtT,toccEOS)
   endif
end subroutine RIMP2_calc_toccB

!> Purpose: Partly transform occ doubles amplitudes. GPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_toccBGPU(nvirt,noccEOS,tocc,UvirtT,toccEOS)
   implicit none
   integer,intent(in) :: nvirt,noccEOS
   real(realk),intent(in) :: tocc(noccEOS,noccEOS,nvirt,nvirt),UvirtT(nvirt,nvirt)
   real(realk),intent(inout) :: toccEOS(nvirt,noccEOS,nvirt,noccEOS)
   !local variables
   integer :: BLOC,JLOC,ILOC,ALOC,ADIAG
   real(realk) :: TMP,gpuflops
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(4) &
   !$ACC PRIVATE(BLOC,JLOC,ILOC,ALOC,ADIAG,TMP) &
   !$acc firstprivate(nvirt,noccEOS) &
   !$acc present(tocc,UvirtT,toccEOS)
   !dir$ noblocking
#else
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) &
   !$OMP PRIVATE(BLOC,JLOC,ILOC,ALOC,ADIAG,TMP) &
   !$OMP SHARED(nvirt,noccEOS,tocc,UvirtT,toccEOS)
#endif
   do bLOC=1,nvirt
      do jLOC=1,noccEOS
         do aLOC=1,nvirt
#ifdef VAR_OPENACC
            !dir$ noblocking
#endif
            do iLOC=1,noccEOS
               TMP = 0.0E0_realk
#ifdef VAR_OPENACC
               !$ACC loop seq
#endif 
               do ADIAG=1,nvirt
                  TMP = TMP + tocc(ILOC,JLOC,ADIAG,BLOC)*UvirtT(ADIAG,aLOC)
               enddo
               toccEOS(ALOC,ILOC,BLOC,JLOC) = TMP              
            enddo
         enddo
      enddo
   enddo
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
   !  gpuflops = noccEOS*noccEOS*nvirt*nvirt*nvirt
   !  call AddFLOP_FLOPonGPUaccouting(gpuflops)
#else
   !$OMP END PARALLEL DO
#endif
end subroutine RIMP2_calc_toccBGPU

!> Purpose: Partly transform occ doubles amplitudes. CPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_toccBCPU(nvirt,noccEOS,tocc,UvirtT,toccEOS)
   implicit none
   integer,intent(in) :: nvirt,noccEOS
   real(realk),intent(in) :: tocc(noccEOS,noccEOS,nvirt,nvirt),UvirtT(nvirt,nvirt)
   real(realk),intent(inout) :: toccEOS(nvirt,noccEOS,nvirt,noccEOS)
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
               toccEOS(ALOC,ILOC,BLOC,JLOC) = TMP              
            enddo
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO
end subroutine RIMP2_calc_toccBCPU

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

!> Purpose: Partly transform virtual doubles amplitudes. wrapper
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_tvirtB(nvirtEOS,nocc,tvirt,UoccT,tvirtEOS,UseGPU)
   implicit none
   integer,intent(in) :: nvirtEOS,nocc
   logical,intent(in) :: UseGPU
   real(realk),intent(in) :: tvirt(nocc,nocc,nvirtEOS,nvirtEOS),UoccT(nocc,nocc)
   real(realk),intent(inout) :: tvirtEOS(nvirtEOS,nocc,nvirtEOS,nocc)
   IF(UseGPU)THEN
      call RIMP2_calc_tvirtBGPU(nvirtEOS,nocc,tvirt,UoccT,tvirtEOS)
   ELSE
      call RIMP2_calc_tvirtBCPU(nvirtEOS,nocc,tvirt,UoccT,tvirtEOS)
   ENDIF
end subroutine RIMP2_calc_tvirtB

!> Purpose: Partly transform virtual doubles amplitudes. GPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_tvirtBGPU(nvirtEOS,nocc,tvirt,UoccT,tvirtEOS)
   implicit none
   integer,intent(in) :: nvirtEOS,nocc
   real(realk),intent(in) :: tvirt(nocc,nocc,nvirtEOS,nvirtEOS),UoccT(nocc,nocc)
   real(realk),intent(inout) :: tvirtEOS(nvirtEOS,nocc,nvirtEOS,nocc)
   !local variables
   integer :: BLOC,JLOC,ILOC,ALOC,JDIAG
   real(realk) :: TMP,gpuflops
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(4) &
   !$ACC PRIVATE(BLOC,JLOC,ILOC,ALOC,JDIAG,TMP) &
   !$ACC firstprivate(nocc,nvirtEOS) &
   !$acc present(tvirt,UoccT,tvirtEOS)
   !dir$ noblocking
#else
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) &
   !$OMP PRIVATE(BLOC,JLOC,ILOC,ALOC,JDIAG,TMP) &
   !$OMP SHARED(nocc,nvirtEOS,tvirt,UoccT,tvirtEOS)
#endif
   do jLOC=1,nocc
      do bLOC=1,nvirtEOS
         do iLOC=1,nocc
#ifdef VAR_OPENACC
            !dir$ noblocking
#endif
            do aLOC=1,nvirtEOS
               TMP = 0.0E0_realk
#ifdef VAR_OPENACC
               !$ACC loop seq
#endif
               do JDIAG=1,nocc
                  TMP = TMP + tvirt(ILOC,JDIAG,ALOC,BLOC)*UoccT(JDIAG,JLOC)
               enddo
               tvirtEOS(ALOC,ILOC,BLOC,JLOC) = TMP
            enddo
         enddo
      enddo
   enddo
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
   !  gpuflops = nvirtEOS*nocc*nvirtEOS*nocc*nvirt
   !  call AddFLOP_FLOPonGPUaccouting(gpuflops)
#else
   !$OMP END PARALLEL DO
#endif
end subroutine RIMP2_calc_tvirtBGPU

!> Purpose: Partly transform virtual doubles amplitudes. CPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_tvirtBCPU(nvirtEOS,nocc,tvirt,UoccT,tvirtEOS)
   implicit none
   integer,intent(in) :: nvirtEOS,nocc
   real(realk),intent(in) :: tvirt(nocc,nocc,nvirtEOS,nvirtEOS),UoccT(nocc,nocc)
   real(realk),intent(inout) :: tvirtEOS(nvirtEOS,nocc,nvirtEOS,nocc)
   !local variables
   integer :: BLOC,JLOC,ILOC,ALOC,JDIAG
   real(realk) :: TMP,gpuflops
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) &
   !$OMP PRIVATE(BLOC,JLOC,ILOC,ALOC,JDIAG,TMP) &
   !$OMP SHARED(nocc,nvirtEOS,tvirt,UoccT,tvirtEOS)
   do jLOC=1,nocc
      do bLOC=1,nvirtEOS
         do iLOC=1,nocc
            do aLOC=1,nvirtEOS
               TMP = 0.0E0_realk
               do JDIAG=1,nocc
                  TMP = TMP + tvirt(ILOC,JDIAG,ALOC,BLOC)*UoccT(JDIAG,JLOC)
               enddo
               tvirtEOS(ALOC,ILOC,BLOC,JLOC) = TMP
            enddo
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO
end subroutine RIMP2_calc_tvirtBCPU

!> Purpose: Partly transform virtual doubles amplitudes. wrapper
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_TransAlpha1(nvirt,noccEOS,nba,UvirtT,AlphaCD4,AlphaCD5,useGPU)
   implicit none
   integer,intent(in) :: nvirt,noccEOS,nba
   real(realk),intent(in) :: UvirtT(nvirt,nvirt),AlphaCD4(nba,nvirt,noccEOS) 
   real(realk),intent(inout) :: AlphaCD5(nba,nvirt,noccEOS)
   logical,intent(in) :: useGPU
   IF(useGPU)THEN
      call RIMP2_TransAlpha1GPU(nvirt,noccEOS,nba,UvirtT,AlphaCD4,AlphaCD5)
   ELSE
      call RIMP2_TransAlpha1CPU(nvirt,noccEOS,nba,UvirtT,AlphaCD4,AlphaCD5)
   ENDIF
end subroutine RIMP2_TransAlpha1

!> Purpose: Partly transform virtual doubles amplitudes. GPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_TransAlpha1GPU(nvirt,noccEOS,nba,UvirtT,AlphaCD4,AlphaCD5)
   implicit none
   integer,intent(in) :: nvirt,noccEOS,nba
   real(realk),intent(in) :: UvirtT(nvirt,nvirt),AlphaCD4(nba,nvirt,noccEOS) 
   real(realk),intent(inout) :: AlphaCD5(nba,nvirt,noccEOS)
   !local variables
   integer :: BLOC,JLOC,BDIAG,ALPHAAUX
   real(realk) :: TMP,gpuflops
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(3) &
   !$ACC PRIVATE(BLOC,JLOC,BDIAG,ALPHAAUX,TMP) &
   !$ACC COPYIN(nvirt,noccEOS,NBA) &
   !$acc present(AlphaCD4,AlphaCD5,UvirtT) 
#else
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) &
   !$OMP PRIVATE(BLOC,JLOC,BDIAG,ALPHAAUX,TMP) &
   !$OMP SHARED(nvirt,noccEOS,nba,UvirtT,AlphaCD4,AlphaCD5)
#endif
   do JLOC = 1,noccEOS
      do BLOC = 1,nvirt
         do ALPHAAUX = 1,nba
            TMP = 0.0E0_realk
#ifdef VAR_OPENACC
            !$ACC loop seq
#endif 
            do BDIAG = 1,nvirt
               TMP = TMP + UvirtT(BDIAG,BLOC)*AlphaCD4(ALPHAAUX,BDIAG,JLOC)
            enddo
            AlphaCD5(ALPHAAUX,BLOC,JLOC) = TMP
         enddo
      enddo
   enddo
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
   !  gpuflops = NBA*nvirt*nvirt*noccEOS
   !  call AddFLOP_FLOPonGPUaccouting(gpuflops)
#else
   !$OMP END PARALLEL DO
#endif
end subroutine RIMP2_TransAlpha1GPU

!> Purpose: Partly transform virtual doubles amplitudes. CPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_TransAlpha1CPU(nvirt,noccEOS,nba,UvirtT,AlphaCD4,AlphaCD5)
   implicit none
   integer,intent(in) :: nvirt,noccEOS,nba
   real(realk),intent(in) :: UvirtT(nvirt,nvirt),AlphaCD4(nba,nvirt,noccEOS) 
   real(realk),intent(inout) :: AlphaCD5(nba,nvirt,noccEOS)
   !local variables
   integer :: BLOC,JLOC,BDIAG,ALPHAAUX
   real(realk) :: TMP,gpuflops
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) &
   !$OMP PRIVATE(BLOC,JLOC,BDIAG,ALPHAAUX,TMP) &
   !$OMP SHARED(nvirt,noccEOS,nba,UvirtT,AlphaCD4,AlphaCD5)
   do JLOC = 1,noccEOS
      do BLOC = 1,nvirt
         do ALPHAAUX = 1,nba
            TMP = 0.0E0_realk
            do BDIAG = 1,nvirt
               TMP = TMP + UvirtT(BDIAG,BLOC)*AlphaCD4(ALPHAAUX,BDIAG,JLOC)
            enddo
            AlphaCD5(ALPHAAUX,BLOC,JLOC) = TMP
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO
end subroutine RIMP2_TransAlpha1CPU

!AlphaCD5(NBA,n3,n2) = UvirtEOST(n1,n3)*AlphaCD4(NBA,n1,n2)
!> Purpose: Partly transform doubles amplitudes. wrapper
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_TransAlpha2(n2,n1,n3,nba,UvirtEOST,AlphaCD4,AlphaCD5,useGPU)
   implicit none
   integer,intent(in) :: nba,n1,n2,n3
   real(realk),intent(in) :: UvirtEOST(n1,n3)
   real(realk),intent(in) :: AlphaCD4(NBA,n1,n2)
   real(realk),intent(inout) :: AlphaCD5(NBA,n3,n2)
   logical,intent(in) :: useGPU
   IF(useGPU)THEN
      call RIMP2_TransAlpha2GPU(n2,n1,n3,nba,UvirtEOST,AlphaCD4,AlphaCD5)
   ELSE
      call RIMP2_TransAlpha2CPU(n2,n1,n3,nba,UvirtEOST,AlphaCD4,AlphaCD5)
   ENDIF
end subroutine RIMP2_TransAlpha2

!> Purpose: Partly transform doubles amplitudes. GPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_TransAlpha2GPU(n2,n1,n3,nba,UvirtEOST,AlphaCD4,AlphaCD5)
   implicit none
   integer,intent(in) :: nba,n1,n2,n3
   real(realk),intent(in) :: UvirtEOST(n1,n3)
   real(realk),intent(in) :: AlphaCD4(NBA,n1,n2)
   real(realk),intent(inout) :: AlphaCD5(NBA,n3,n2)
   !
   integer :: JLOC,BLOC,ALPHAAUX,BDIAG
   real(realk) :: TMP
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(3) &
   !$ACC PRIVATE(BLOC,JLOC,BDIAG,ALPHAAUX,TMP) &
   !$acc firstprivate(n1,n2,n3,NBA) &
   !$acc present(AlphaCD4,AlphaCD5,UvirtEOST) 
#else
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) &
   !$OMP PRIVATE(BLOC,JLOC,BDIAG,ALPHAAUX,TMP) &
   !$OMP SHARED(n1,n2,n3,nba,UvirtEOST,AlphaCD4,AlphaCD5)
#endif
   do JLOC = 1,n2
      do BLOC = 1,n3
         do ALPHAAUX = 1,nba
            TMP = 0.0E0_realk
#ifdef VAR_OPENACC
            !$ACC loop seq
#endif 
            do BDIAG = 1,n1
               TMP = TMP + UvirtEOST(BDIAG,BLOC)*AlphaCD4(ALPHAAUX,BDIAG,JLOC)
            enddo
            AlphaCD5(ALPHAAUX,BLOC,JLOC) = TMP
         enddo
      enddo
   enddo
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
   !  gpuflops = NBA*nvirtEOS*nocctot*nvirt
   !  call AddFLOP_FLOPonGPUaccouting(gpuflops)
#else
   !$OMP END PARALLEL DO
#endif
end subroutine RIMP2_TransAlpha2GPU

!> Purpose: Partly transform doubles amplitudes. CPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_TransAlpha2CPU(n2,n1,n3,nba,UvirtEOST,AlphaCD4,AlphaCD5)
   implicit none
   integer,intent(in) :: nba,n1,n2,n3
   real(realk),intent(in) :: UvirtEOST(n1,n3)
   real(realk),intent(in) :: AlphaCD4(NBA,n1,n2)
   real(realk),intent(inout) :: AlphaCD5(NBA,n3,n2)
   !
   integer :: JLOC,BLOC,ALPHAAUX,BDIAG
   real(realk) :: TMP
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) &
   !$OMP PRIVATE(BLOC,JLOC,BDIAG,ALPHAAUX,TMP) &
   !$OMP SHARED(n1,n2,n3,nba,UvirtEOST,AlphaCD4,AlphaCD5)
   do JLOC = 1,n2
      do BLOC = 1,n3
         do ALPHAAUX = 1,nba
            TMP = 0.0E0_realk
            do BDIAG = 1,n1
               TMP = TMP + UvirtEOST(BDIAG,BLOC)*AlphaCD4(ALPHAAUX,BDIAG,JLOC)
            enddo
            AlphaCD5(ALPHAAUX,BLOC,JLOC) = TMP
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO
end subroutine RIMP2_TransAlpha2CPU

!> Purpose: Partly transform integrals. 
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_gocc(nvirt,noccEOS,NBA,Calpha3,goccEOS)
   implicit none
   integer,intent(in) :: nvirt,noccEOS,NBA
   real(realk),intent(in) :: Calpha3(NBA,nvirt,noccEOS)
   real(realk),intent(inout) :: goccEOS(nvirt,noccEOS,nvirt,noccEOS)
   !local variables
   integer :: BLOC,JLOC,ILOC,ALOC,ALPHAAUX
   real(realk) :: TMP
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(4) &
   !$ACC PRIVATE(BLOC,JLOC,ILOC,ALOC,ALPHAAUX,TMP) &
   !$ACC COPYIN(nvirt,noccEOS,NBA) &
   !$acc present(Calpha3,goccEOS)
   !dir$ noblocking
#else
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) &
   !$OMP PRIVATE(BLOC,JLOC,ILOC,ALOC,ALPHAAUX,TMP) &
   !$OMP SHARED(nvirt,noccEOS,NBA,Calpha3,goccEOS)
#endif
   do jLOC=1,noccEOS
      do bLOC=1,nvirt
         do iLOC=1,noccEOS
            do aLOC=1,nvirt
               TMP = 0.0E0_realk
#ifdef VAR_OPENACC
               !$ACC loop seq
#endif 
               do ALPHAAUX = 1,nba
                  tmp = tmp + Calpha3(alphaAUX,ALOC,ILOC)*Calpha3(alphaAUX,BLOC,JLOC) 
               enddo
               goccEOS(ALOC,ILOC,BLOC,JLOC) = tmp
            enddo
         enddo
      enddo
   enddo
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
#else
   !$OMP END PARALLEL DO
#endif
end subroutine RIMP2_calc_gocc

!> Purpose: Partly transform integrals. wrapper
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_gvirt(nvirtEOS,nocctot,NBA,nocc,Calpha3,gvirtEOS,offset,UseGPU)
   implicit none
   integer,intent(in) :: nvirtEOS,nocctot,NBA,nocc,offset
   logical,intent(in) :: UseGPU
   real(realk),intent(in) :: Calpha3(NBA,nvirtEOS,nocctot)
   real(realk),intent(inout) :: gvirtEOS(nvirtEOS,nocc,nvirtEOS,nocctot)
   !local variables
   IF(UseGPU)THEN
      call RIMP2_calc_gvirtGPU(nvirtEOS,nocctot,NBA,nocc,Calpha3,gvirtEOS,offset)
   ELSE
      call RIMP2_calc_gvirtCPU(nvirtEOS,nocctot,NBA,nocc,Calpha3,gvirtEOS,offset)
   ENDIF
end subroutine RIMP2_calc_gvirt

!> Purpose: Partly transform integrals. GPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_gvirtGPU(nvirtEOS,nocctot,NBA,nocc,Calpha3,gvirtEOS,offset)
   implicit none
   integer,intent(in) :: nvirtEOS,nocctot,NBA,nocc,offset
   real(realk),intent(in) :: Calpha3(NBA,nvirtEOS,nocctot)
   real(realk),intent(inout) :: gvirtEOS(nvirtEOS,nocc,nvirtEOS,nocctot)
   !local variables
   integer :: BLOC,JLOC,ILOC,ALOC,ALPHAAUX
   real(realk) :: TMP
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(4) &
   !$ACC PRIVATE(BLOC,JLOC,ILOC,ALOC,ALPHAAUX,TMP) &
   !$acc firstprivate(nvirtEOS,nocc,NBA,nocctot,offset) &
   !$acc present(Calpha3,gvirtEOS)
#else
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) &
   !$OMP PRIVATE(BLOC,JLOC,ILOC,ALOC,ALPHAAUX,TMP) &
   !$OMP SHARED(nvirtEOS,nocc,NBA,Calpha3,gvirtEOS,nocctot,offset)
#endif
   do jLOC=1,nocctot
      do bLOC=1,nvirtEOS
         do iLOC=1,nocc
            do aLOC=1,nvirtEOS
               TMP = 0.0E0_realk
#ifdef VAR_OPENACC
               !$ACC loop seq
#endif 
               do ALPHAAUX = 1,nba
                  tmp = tmp + Calpha3(alphaAUX,ALOC,offset+ILOC)*Calpha3(alphaAUX,BLOC,JLOC) 
               enddo
               gvirtEOS(ALOC,ILOC,BLOC,JLOC) = tmp
            enddo
         enddo
      enddo
   enddo
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
#else
   !$OMP END PARALLEL DO
#endif
end subroutine RIMP2_calc_gvirtGPU

!> Purpose: Partly transform integrals. CPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_gvirtCPU(nvirtEOS,nocctot,NBA,nocc,Calpha3,gvirtEOS,offset)
   implicit none
   integer,intent(in) :: nvirtEOS,nocctot,NBA,nocc,offset
   real(realk),intent(in) :: Calpha3(NBA,nvirtEOS,nocctot)
   real(realk),intent(inout) :: gvirtEOS(nvirtEOS,nocc,nvirtEOS,nocctot)
   !local variables
   integer :: BLOC,JLOC,ILOC,ALOC,ALPHAAUX
   real(realk) :: TMP
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) &
   !$OMP PRIVATE(BLOC,JLOC,ILOC,ALOC,ALPHAAUX,TMP) &
   !$OMP SHARED(nvirtEOS,nocc,NBA,Calpha3,gvirtEOS,nocctot,offset)
   do jLOC=1,nocctot
      do bLOC=1,nvirtEOS
         do iLOC=1,nocc
            do aLOC=1,nvirtEOS
               TMP = 0.0E0_realk
               do ALPHAAUX = 1,nba
                  tmp = tmp + Calpha3(alphaAUX,ALOC,offset+ILOC)*Calpha3(alphaAUX,BLOC,JLOC) 
               enddo
               gvirtEOS(ALOC,ILOC,BLOC,JLOC) = tmp
            enddo
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO
end subroutine RIMP2_calc_gvirtCPU

!> Purpose: Partly transform integrals. wrapper
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_gen4DimFO(NBA,Calpha3,n1,n2,Calpha4,n3,n4,djik,UseGPU)
   implicit none
   integer,intent(in) :: NBA,n1,n2,n3,n4
   logical,intent(in) :: UseGPU
   real(realk),intent(in) :: Calpha3(NBA,n1,n2),Calpha4(NBA,n3,n4)
   real(realk),intent(inout) :: djik(n1,n2,n3,n4)
   IF(UseGPU)THEN
      call RIMP2_calc_gen4DimFOGPU(NBA,Calpha3,n1,n2,Calpha4,n3,n4,djik)      
   ELSE
      call RIMP2_calc_gen4DimFOCPU(NBA,Calpha3,n1,n2,Calpha4,n3,n4,djik)
   ENDIF
end subroutine RIMP2_calc_gen4DimFO

!> Purpose: Partly transform integrals. GPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_gen4DimFOGPU(NBA,Calpha3,n1,n2,Calpha4,n3,n4,djik)
   implicit none
   integer,intent(in) :: NBA,n1,n2,n3,n4
   real(realk),intent(in) :: Calpha3(NBA,n1,n2),Calpha4(NBA,n3,n4)
   real(realk),intent(inout) :: djik(n1,n2,n3,n4)
   !local variables
   integer :: A,B,C,D,ALPHAAUX
   real(realk) :: TMP
#ifdef VAR_OPENACC
   !$ACC PARALLEL LOOP COLLAPSE(4) &
   !$ACC PRIVATE(a,b,c,d,ALPHAAUX,TMP) &
   !$acc firstprivate(n1,n2,n3,n4,NBA) &
   !$acc present(Calpha3,Calpha4,djik)
#else
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) &
   !$OMP PRIVATE(A,B,C,D,ALPHAAUX,TMP) &
   !$OMP SHARED(n1,n2,n3,n4,NBA,Calpha3,Calpha4,djik)
#endif
   do d=1,n4
      do c=1,n3
         do b=1,n2
            do a=1,n1
               TMP = 0.0E0_realk
#ifdef VAR_OPENACC
               !$acc loop seq
#endif
               do ALPHAAUX = 1,nba
                  tmp = tmp + Calpha3(alphaAUX,A,B)*Calpha4(alphaAUX,C,D)
               enddo
               djik(A,B,C,D) = tmp
            enddo
         enddo
      enddo
   enddo
#ifdef VAR_OPENACC
   !$ACC END PARALLEL LOOP
#else
   !$OMP END PARALLEL DO
#endif
end subroutine RIMP2_calc_gen4DimFOGPU

!> Purpose: Partly transform integrals. CPU version
!> Author:  Thomas Kjaergaard
!> Date:    Jan 2016
subroutine RIMP2_calc_gen4DimFOCPU(NBA,Calpha3,n1,n2,Calpha4,n3,n4,djik)
   implicit none
   integer,intent(in) :: NBA,n1,n2,n3,n4
   real(realk),intent(in) :: Calpha3(NBA,n1,n2),Calpha4(NBA,n3,n4)
   real(realk),intent(inout) :: djik(n1,n2,n3,n4)
   !local variables
   integer :: A,B,C,D,ALPHAAUX
   real(realk) :: TMP
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) &
   !$OMP PRIVATE(A,B,C,D,ALPHAAUX,TMP) &
   !$OMP SHARED(n1,n2,n3,n4,NBA,Calpha3,Calpha4,djik)
   do d=1,n4
      do c=1,n3
         do b=1,n2
            do a=1,n1
               TMP = 0.0E0_realk
               do ALPHAAUX = 1,nba
                  tmp = tmp + Calpha3(alphaAUX,A,B)*Calpha4(alphaAUX,C,D)
               enddo
               djik(A,B,C,D) = tmp
            enddo
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO
end subroutine RIMP2_calc_gen4DimFOCPU

!Ctmp2(alpha,a,i,l) = TauOcc(I,l)*Ctmp(alpha,a,I,l)*U(I,i)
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
   real(realk) :: TMP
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
   real(realk) :: TMP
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
   real(realk) :: TMP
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
   real(realk) :: TMP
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
   logical :: use_bg_buf,PerformLaplace
   integer(kind=ls_mpik)  :: request5,request6
   real(realk) :: phase_cntrs(nphases),bytes_to_alloc,MinMem
   integer(kind=long) :: nSize,nsize1,nsize2,nsize3,nbasisAux8
   integer(kind=long) :: nocc8,nvirt8,noccEOS8,nbasis8,nvirtEOS8,nocctot8
   character :: intspec(5)
   TYPE(MoleculeInfo),pointer :: molecule1,molecule2,molecule3,molecule4
   !Laplace values
   integer,parameter :: nLaplace=10
   real(realk),parameter,dimension(10) :: LaplaceAmp = (/ -0.003431, &
      & -0.023534, -0.088984, -0.275603, -0.757121, -1.906218, -4.485611, &
      & -10.008000, -21.491075, -45.877205 /)
   ! OpenACC cannot for some reason copyin a parameter
   !  real(realk),parameter,dimension(10) :: LaplaceW = (/ 0.009348, &
   !       & 0.035196, 0.107559, 0.293035, 0.729094, 1.690608, 3.709278, &
   !       & 7.810243, 16.172017, 35.929402 /)
   real(realk),pointer :: LaplaceW(:)   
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
#ifdef VAR_PGF90
   integer*4, external :: acc_set_cuda_stream
#endif
   integer(c_size_t) :: total_gpu,free_gpu ! total and free gpu mem in bytes
#else
   integer :: async_id
#endif
#ifdef VAR_PAPI
   integer(8) :: papiflops
   integer :: eventset2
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
#ifdef VAR_PAPI
   CALL LS_GETTIM(CPUTIME,WALLTIMESTART)
   call myPAPI_start(eventset2)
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

   !  IF(PerformLaplace)THEN
   !     call mem_alloc(LaplaceW,nLaplace,'RIMP2Cc:LaplaceW')
   !     LaplaceW = (/ 0.009348, &
   !          & 0.035196, 0.107559, 0.293035, 0.729094, 1.690608, 3.709278, &
   !          & 7.810243, 16.172017, 35.929402 /)
   !  ENDIF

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
         call lsquit("get_f12_fragment_energy: Missing optional arguments Fragment1 and Fragment2")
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

   IF(DECinfo%MemDebugPrint)THEN
      nsize = nocc+nvirt+nocc*noccEOS+nvirt*nvirt+nvirt*nvirtEOS+nocc*nocc
      nsize = nsize + nbasisAux8*nbasisAux8
   ENDIF
   IF(use_bg_buf)THEN
      !        IF(PerformLaplace)THEN
      !           call mem_pseudo_alloc(TauVirt,nvirt8,nLaplace*i8)
      !           call mem_pseudo_alloc(TauOcc,nocc8,nLaplace*i8)
      !        ENDIF
      call mem_pseudo_alloc(EVocc,nocc8)
      call mem_pseudo_alloc(EVvirt,nvirt8)
      call mem_pseudo_alloc(UoccEOST,nocc8,noccEOS8) 
      call mem_pseudo_alloc(UvirtT,nvirt8,nvirt8) 
      call mem_pseudo_alloc(ABdecomp,nbasisAux8,nbasisAux8)
   ELSE     
      !        IF(PerformLaplace)THEN
      !           call mem_alloc(TauVirt,nvirt,nLaplace,'RIMP2Cc:TauVirt')
      !           call mem_alloc(TauOcc,nocc,nLaplace,'RIMP2Cc:TauOcc')
      !        ENDIF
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

   !  IF(PerformLaplace)THEN
   !     !  tau(a,l) = exp(epsilon_A*amp_l)   !l is the laplace points
   !     call BuildTauVirt(TauVirt,nvirt,nLaplace,EVvirt,LaplaceAmp)
   !     !  tau(i,l) = exp(-epsilon_I*amp_l)   !l is the laplace points
   !     call BuildTauOcc(TauOcc,nocc,nLaplace,EVOcc,LaplaceAmp)
   !  ENDIF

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
   !!$acc enter data copyin(TauOcc,TauVirt,LaplaceW) if(PerformLaplace)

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
   & mynum,numnodes,Galpha2,NBA2,ABdecomp,ABdecompCreate,intspec,use_bg_buf)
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
      & mynum,numnodes,Galpha,NBA,ABdecomp,ABdecompCreate,intspec,use_bg_buf)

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
      !     IF(PerformLaplace)THEN
      !        call mem_pseudo_dealloc(TauOcc)
      !        call mem_pseudo_dealloc(TauVirt)
      !     ENDIF
   ELSE
      call mem_dealloc(CiajbEOS)
      call mem_dealloc(TCiajbEOS)
      call mem_dealloc(ABdecomp) 
      !     IF(PerformLaplace)THEN
      !        call mem_dealloc(TauVirt)
      !        call mem_dealloc(TauOcc)
      !     ENDIF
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
#ifdef VAR_PAPI
   CALL LS_GETTIM(CPUTIME,WALLTIMEEND)
   WTIME = WALLTIMEEND-WALLTIMESTART  
   CALL ls_TIMTXT('>>>  WALL Time used in RIMP2F12Ccoup is ',WTIME,LUPRI)
   papiflops=0 ! zero flops (this is probably redundant)
   call myPAPI_stop(eventset2,papiflops)
   write(LUPRI,*) 'FLOPS for RIMP2F12Ccoup   = ', papiflops
   write(LUPRI,*) 'FLOPS/s for RIMP2F12Ccoup = ', papiflops/WTIME
#endif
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
   logical :: CollaborateWithSlaves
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
   logical :: use_bg_buf,useGPU
   logical,pointer :: WhichAux(:)
   integer(kind=ls_mpik)  :: request5,request6
   real(realk) :: phase_cntrs(nphases),bytes_to_alloc,MinMem
   integer(kind=long) :: nSize,nsize1,nsize2,nsize3,nbasisAux8
   integer(kind=long) :: nocc8,nvirt8,noccEOS8,nbasis8,nvirtEOS8,nocctot8
   integer(kind=long) :: SaveMaxMemoryUsage
   character :: intspec(5)
   TYPE(MoleculeInfo),pointer :: molecule1,molecule2,molecule3,molecule4
   integer :: nImportantAux
   integer,pointer :: EalphaIndex(:)
   !Laplace values
   integer,parameter :: nLaplace=10
   real(realk),pointer :: Ealpha(:)
   real(realk),parameter,dimension(10) :: LaplaceAmp = (/ -0.003431, &
      & -0.023534, -0.088984, -0.275603, -0.757121, -1.906218, -4.485611, &
      & -10.008000, -21.491075, -45.877205 /)
   ! OpenACC cannot for some reason copyin a parameter
   !  real(realk),parameter,dimension(10) :: LaplaceW = (/ 0.009348, &
   !       & 0.035196, 0.107559, 0.293035, 0.729094, 1.690608, 3.709278, &
   !       & 7.810243, 16.172017, 35.929402 /)
   real(realk),pointer :: LaplaceW(:)   
   call time_start_phase(PHASE_WORK)

   ! If MPI is not used, consider the single node to be "master"
   useGPU=.FALSE.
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

   call mem_alloc(LaplaceW,nLaplace,'AuxRed:LaplaceW')
   LaplaceW = (/ 0.009348, &
        & 0.035196, 0.107559, 0.293035, 0.729094, 1.690608, 3.709278, &
        & 7.810243, 16.172017, 35.929402 /)

   LUPRI = DECinfo%output

   myload = 0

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

   call getMolecularDimensions(MyFragment%mylsitem%SETTING%MOLECULE(1)%p,nAtomsAux,nBasis2,nBasisAux)
   if(natoms.NE.natomsAux)call lsquit('Error in RIMP2 natoms dim mismatch',-1)

   natomsaux = 0
   nbasis2 = 0

   nbasisAux8 = nbasisAux
   IF(nBasisAux.EQ.0)THEN
      WRITE(DECinfo%output,'(1X,A)')'AuxRed: Warning no Aux basis have been chosen for RIMP2'
      call lsquit('AuxRed: Warning no Aux basis have been chosen for RIMP2',-1)
   ENDIF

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
      call mem_alloc(TauVirt,nvirt,nLaplace,'AuxRed:TauVirt')
      call mem_alloc(TauOcc,nocc,nLaplace,'AuxRed:TauOcc')
      call mem_alloc(EVocc,nocc,'AuxRed:EVocc')
      call mem_alloc(EVvirt,nvirt,'AuxRed:EVvirt')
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

      nsize8 = nbasis*(nocc*i8+nvirt*i8)+nocc*nocc*i8+nvirt*nvirt*i8+nocc+nvirt+10_long
      call LSMPI_BUFFER_GET_INCREM(incremLogIn,incremDPIn,incremIntegerIn,incremChaIn)
      call LSMPI_BUFFER_SET_INCREM(10_long,nsize8,10_long,10_long)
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
      call time_start_phase( PHASE_COMM )
      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call ls_mpi_buffer(CDIAGocc%val,nbasis,nocc,infpar%master)  
      call ls_mpi_buffer(CDIAGvirt%val,nbasis,nvirt,infpar%master) 
      call ls_mpi_buffer(Uocc%val,nocc,nocc,infpar%master) 
      call ls_mpi_buffer(Uvirt%val,nvirt,nvirt,infpar%master) 
      call ls_mpi_buffer(EVocc,nocc,infpar%master) 
      call ls_mpi_buffer(EVvirt,nvirt,infpar%master) 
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

   ABdecompCreate = .TRUE.

   IF(numnodes.GT.nbasisAux)call lsquit('AuxRed: numnodes.GT.nbasisAux',-1)

   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator     
   call Build_CalphaMO2(MyFragment%mylsitem,master,nbasis,nbasis,nbasisAux,LUPRI,&
        & FORCEPRINT,CollaborateWithSlaves,CDIAGvirt%val,nvirt,CDIAGocc%val,nocc,&
        & mynum,numnodes,Calpha,NBA,ABdecomp,ABdecompCreate,intspec,use_bg_buf)
   call array2_free(CDIAGocc)
   call array2_free(CDIAGvirt)

   !At this point we have the Calpha in the diagonal basis 

   nvirtOut = nvirtEOS
   IF(NBA.GT.0)THEN
      IF(.NOT.DECinfo%OnlyVirtPart)THEN
         !Occupied Partitioning Version:
         !Ctmp(alpha,A,i,l) = TauOcc(I,l)*C(alpha,A,I)*U(I,i)
         !Ctmp2(alpha,a,i,l) = TauVirt(A,l)*Ctmp(alpha,A,i,l)*U(A,a)
         !Calpha2(alpha,A,i,l) = C(alpha,A,I)*U(I,i)
         !Calpha3(alpha,a,i,l) = Calpha2(alpha,A,i,l)*U(A,a)
         !W(alpha,beta,l) = Ctmp2(alpha,a,i,l)*Calpha3(beta,a,i)
         !Coulomb energy = W(alpha,beta,l)*W(alpha,beta,l)
         
         nsize1 = noccOut*(nvirt*i8)*NBA*nLaplace
         nsize2 = noccOut*(nvirt*i8)*NBA*nLaplace
         IF(use_bg_buf)THEN
            call mem_pseudo_alloc(Ctmp2,nsize2)
            call mem_pseudo_alloc(Ctmp,nsize2)
         ELSE
            call mem_alloc(Ctmp2,nsize2,'AuxRed:Ctmp')
            call mem_alloc(Ctmp,nsize2,'AuxRed:Ctmp')
         ENDIF
         !Ctmp(alpha,A,i,l) = TauOcc(I,l)*C(alpha,A,I)*U(I,i)
         call BuildCtmpLaplace(Calpha,NBA,nvirt,nocc,noccOut,TauOcc,nLaplace,Ctmp,UoccEOST,useGPU)
         !Ctmp2(alpha,a,i,l) = TauVirt(A,l)*Ctmp(alpha,A,i,l)*U(A,a)
         call BuildCtmp2Laplace(Ctmp,NBA,nvirt,nvirt,noccOut,TauVirt,nLaplace,Ctmp2,UvirtT,useGPU)
         IF(use_bg_buf)THEN
            call mem_pseudo_dealloc(Ctmp)
         ELSE
            call mem_dealloc(Ctmp)
         ENDIF
         
         nsize = nba*nvirt*noccOut
         IF(use_bg_buf)THEN
            call mem_pseudo_alloc(Calpha3,nsize)
            call mem_pseudo_alloc(Calpha2,nsize)
         ELSE
            call mem_alloc(Calpha3,nsize,'AuxRed:Calha3')
            call mem_alloc(Calpha2,nsize,'AuxRed:Calha2')
         ENDIF
         ! Transform Calpha(ALPHA,a,i) to local occupied index and local Virt
         ! Transform index delta to local occupied index 
         !(alphaAux;gamma,Jloc) = (alphaAux;gamma,J)*U(J,Jloc)     UoccEOST(iDIAG,iLOC)
         M = nba*nvirt  !rows of Output Matrix
         N = noccOut          !columns of Output Matrix
         K = nocc             !summation dimension
         call dgemm('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccEOST,K,0.0E0_realk,Calpha2,M)
         call RIMP2_TransAlpha1(nvirt,noccOut,nba,UvirtT,Calpha2,Calpha3,useGPU)
         
         IF(use_bg_buf)THEN
            call mem_pseudo_dealloc(Calpha2)
         ELSE
            call mem_dealloc(Calpha2)
         ENDIF
         
         !Construct W(alpha,beta,l) = Ctmp2(alpha,a,i,l)*Calpha3(beta,a,i)
         nsize = nbasisAux*nbasisAux*nLaplace
         call mem_alloc(Walphabeta,nsize,'AuxRed:W1')
         call ConstructWalphabetaAuxRed(Walphabeta,nbasisAux,nLaplace,nvirt,noccOut,&
              & Ctmp2,Calpha3,mynum,numnodes,CollaborateWithSlaves,NBA,use_bg_buf)
         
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
            !Construct E(alpha,beta) = W(alpha,beta,l)*W(alpha,beta,l)
            !use ABdecomp as tmp variables for E(alpha,beta)
            nsize = nbasisAux*nbasisAux
            call ls_dzero8(ABdecomp,nsize)
            call ConstructEalphabetaAuxRed(ABdecomp,Walphabeta,nbasisAux,nLaplace,LaplaceW)
         ENDIF
      ELSE
         call ls_dzero8(ABdecomp,nsize)
      ENDIF

      IF(.NOT.DECinfo%OnlyOccPart)THEN
         !Virtual Partitioning Version
         nsize2 = nvirtOut*(nocc*i8)*NBA*nLaplace
         nsize1 = nvirtOut*(nocc*i8)*NBA*nLaplace
         IF(use_bg_buf)THEN
            call mem_pseudo_alloc(Ctmp2,nsize1)
            call mem_pseudo_alloc(Ctmp,nsize2)
         ELSE
            call mem_alloc(Ctmp2,nsize1,'AuxRed:Ctmp2D')
            call mem_alloc(Ctmp,nsize2,'AuxRed:CtmpD')
         ENDIF
         !Ctmp(alpha,a,I,l) = TauVirt(A,l)*C(alpha,A,I)*U(A,a)
         call BuildCtmpVLaplace(Calpha,NBA,nvirt,nocc,nvirtOut,TauVirt,nLaplace,Ctmp,UvirtEOST,UseGPU)
         !Ctmp2(alpha,a,i,l) = TauOcc(I,l)*Ctmp(alpha,a,I,l)*U(I,i)
         call BuildCtmpVLaplace2(Ctmp,NBA,nvirtOut,nocc,TauOcc,nLaplace,Ctmp2,UoccT,UseGPU)
         IF(use_bg_buf)THEN
            call mem_pseudo_dealloc(Ctmp)
         ELSE
            call mem_dealloc(Ctmp)
         ENDIF
         nsize = nba*nvirtOut*nocc
         IF(use_bg_buf)THEN
            call mem_pseudo_alloc(Calpha3,nsize)
            nsize = nba*nvirt*nocc
            call mem_pseudo_alloc(Calpha2,nsize)
         ELSE
            call mem_alloc(Calpha3,nsize,'AuxRed:Calha3D')
            nsize = nba*nvirt*nocc
            call mem_alloc(Calpha2,nsize,'AuxRed:Calha2D')
         ENDIF
         M = nba*nvirt        !rows of Output Matrix
         N = nocc             !columns of Output Matrix
         K = nocc             !summation dimension
         call dgemm('N','N',M,N,K,1.0E0_realk,Calpha,M,UoccT,K,0.0E0_realk,Calpha2,M)
         call RIMP2_TransAlpha2(nocc,nvirt,nvirtOut,nba,UvirtEOST,Calpha2,Calpha3,useGPU)
         
         IF(use_bg_buf)THEN
            call mem_pseudo_dealloc(Calpha2)
         ELSE
            call mem_dealloc(Calpha2)
         ENDIF
         
         !Construct W(alpha,beta,l) = Ctmp2(alpha,a,i,l)*Calpha3(beta,a,i)
         nsize = nbasisAux*nbasisAux*nLaplace
         call ConstructWalphabetaAuxRed(Walphabeta,nbasisAux,nLaplace,nvirtOut,nocc,&
              & Ctmp2,Calpha3,mynum,numnodes,CollaborateWithSlaves,NBA,use_bg_buf)
         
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
         
         call FindnImportantAux(EalphaIndex,ABdecomp,nbasisAux,nImportantAux)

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

   IF(use_bg_buf)THEN
      call mem_pseudo_dealloc(Calpha)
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
      call mem_dealloc(Calpha)
      call mem_dealloc(ABdecomp) 
      call mem_dealloc(TauVirt)
      call mem_dealloc(TauOcc)
      call mem_dealloc(EVocc)
      call mem_dealloc(EVvirt)
      call mem_dealloc(UoccEOST) 
      call mem_dealloc(UvirtT) 
      call mem_dealloc(UvirtEOST)
      call mem_dealloc(UoccT) 
   ENDIF

   call mem_dealloc(LaplaceW)
   call LSTIMER('AuxReduction ',TS,TE,DECinfo%output)

end subroutine PerformAuxReduction

subroutine ConstructWalphabetaAuxRed(Walphabeta,nbasisAux,nLaplace,nvirt,noccOut,&
     & Ctmp2,Calpha3,mynum,numnodes,CollaborateWithSlaves,NBA,use_bg_buf)
  implicit none
  integer,intent(in) :: nbasisAux,nLaplace,nvirt,noccOut,mynum,numnodes,NBA
  logical,intent(in) :: CollaborateWithSlaves,use_bg_buf
  real(realk),intent(in) :: Ctmp2(NBA*nvirt*noccOut*nLaplace)
  real(realk),intent(in) :: Calpha3(NBA*nvirt*noccOut)
  real(realk),intent(inout) :: Walphabeta(nbasisAux*nbasisAux*nLaplace)
  !local variables
  integer :: nAuxMPI(numnodes),AuxMPIstartMy,iAuxMPIextraMy
  integer :: AuxMPIstartMPI,iAuxMPIextraMPI,inode,nbuf1
  integer(kind=long) :: nsizeW,nsize
  real(realk),pointer :: Cmpi(:),Wtmp(:)
  integer(kind=ls_mpik) :: node  
  
  IF(CollaborateWithSlaves)THEN
     call BuildnAuxMPIUsedRI(nbasisAux,numnodes,nAuxMPI)
     call BuildnAuxMPIUsedRIinfo(nbasisAux,numnodes,mynum,AuxMPIstartMy,iAuxMPIextraMy)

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
                & nvirt,noccOut,Ctmp2,Calpha3)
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
           call ConstructWalphabetaAuxRedMPI(Wtmp,NBA,nLaplace,&
                & nvirt,noccOut,Ctmp2,Cmpi,nbuf1)
           call BuildnAuxMPIUsedRIinfo(nbasisAux,numnodes,inode-1,&
                & AuxMPIstartMPI,iAuxMPIextraMPI)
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
          & nvirt,noccOut,Ctmp2,Calpha3)
  ENDIF
end subroutine ConstructWalphabetaAuxRed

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

subroutine ConstructWalphabetaAuxRedOwn(Wtmp,NBA,nLaplace,nvirt,nocc,&
     & Ctmp2,Calpha3)
  implicit none
  integer,intent(in) :: NBA,nLaplace,nvirt,nocc
  real(realk),intent(in) :: Ctmp2(NBA*nvirt*nocc*nLaplace)
  real(realk),intent(in) :: Calpha3(NBA*nvirt*nocc)
  real(realk),intent(inout) :: Wtmp(NBA*NBA*nLaplace)
!debug
!  real(realk),intent(in) :: Ctmp2(NBA,nvirt*nocc,nLaplace)
!  real(realk),intent(in) :: Calpha3(NBA,nvirt*nocc)
!  real(realk),intent(inout) :: Wtmp(NBA,NBA,nLaplace)
  !local variables
  integer :: i,o,m,n,k,off1,off2,j,l
  real(realk) :: tmp,tmp2
  do i=1,nLaplace
     off1 = 1+(i-1)*NBA*nvirt*nocc
     off2 = 1+(i-1)*NBA*NBA
     M =  NBA        !rows of Output Matrix
     N =  NBA        !columns of Output Matrix
     K =  nvirt*nocc !summation dimension
     !W(alpha,beta,i) = Ctmp2(alpha,nvirt*nocc,l)*Calpha3(nvirt*nocc,beta)^T
     call dgemm('N','T',M,N,K,1.0E0_realk,Ctmp2(off1),N,Calpha3,N,0.0E0_realk,Wtmp(off2),M)
  enddo  
!debug
!  do l=1,nLaplace
!     do j=1,NBA
!        do i=1,NBA
!           Wtmp(i,j,l) = 0.0E0_realk
!           do k=1,nvirt*nocc
!              Wtmp(i,j,l) = Wtmp(i,j,l) + Ctmp2(i,k,l)*Calpha3(j,k)
!           enddo
!        enddo
!     enddo
!  enddo

end subroutine ConstructWalphabetaAuxRedOwn

subroutine ConstructWalphabetaAuxRedMPI(Wtmp,NBA,nLaplace,nvirt,nocc,&
     & Ctmp2,Cmpi,NBAmpi)
  implicit none
  integer,intent(in) :: NBA,nLaplace,nvirt,nocc,NBAmpi
  real(realk),intent(in) :: Ctmp2(NBA*nvirt*nocc*nLaplace)
  real(realk),intent(in) :: Cmpi(NBAmpi*nvirt*nocc)
  real(realk),intent(inout) :: Wtmp(NBA*NBAmpi*nLaplace)
  !local variables
  integer :: i,o,m,n,k,off1,off2,j,l
  do i=1,nLaplace
     off1 = 1+(i-1)*NBA*nvirt*nocc
     off2 = 1+(i-1)*NBA*NBAmpi
     M =  NBA        !rows of Output Matrix
     N =  NBAmpi     !columns of Output Matrix
     K =  nvirt*nocc !summation dimension
     !W(alpha,beta,i) = Ctmp2(alpha,nvirt*nocc,l)*Cmpi(nvirt*nocc,beta)^T
     call dgemm('N','T',M,N,K,1.0E0_realk,Ctmp2(off1),M,Cmpi,N,0.0E0_realk,Wtmp(off2),M)
  enddo  
end subroutine ConstructWalphabetaAuxRedMPI

!E(alpha,beta) = W(alpha,beta,l)*W(alpha,beta,l)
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

subroutine ConstructEalphaAuxRed(Ealpha,Ealphabeta,nbasisAux)
  implicit none
  integer,intent(in) :: nbasisAux
  real(realk),intent(in) :: Ealphabeta(nbasisAux,nbasisAux)
  real(realk),intent(inout) :: Ealpha(nbasisAux)
  !
  integer :: i,j
  real(realk) :: tmp
  !$OMP PARALLEL DO DEFAULT(none) PRIVATE(i,j,tmp) SHARED(Ealphabeta,Ealpha,nbasisAux)
  do i=1,nbasisAux
     tmp = 0.0E0_realk
     do j=1,nbasisAux
        tmp = tmp + Ealphabeta(j,i)
     enddo
     Ealpha(i) = tmp
  enddo
  !$OMP END PARALLEL DO
end subroutine ConstructEalphaAuxRed

subroutine FindnImportantAux(EalphaIndex,Ealphabeta,nbasisAux,nImportantAux)
  implicit none
  integer,intent(in) :: nbasisAux
  integer,intent(inout) :: nImportantAux
  integer,intent(in) :: EalphaIndex(nbasisAux)
  real(realk),intent(in) :: Ealphabeta(nbasisAux,nbasisAux)
  !local variables
  integer :: j,i,k
  real(realk) :: E,DeltaE
  E = 0 
  j=0
  !start from the least important
  !while the accumulated energy contribution are less then threshold
  !then remove auxiliary orbitals. 
  do i=nbasisAux,1,-1
     DeltaE = Ealphabeta(EalphaIndex(i),EalphaIndex(i)) 
     do k=1,nbasisAux-j-1
        DeltaE = DeltaE + 2.0E0_realk*Ealphabeta(EalphaIndex(k),EalphaIndex(i)) 
     enddo
!     print*,'E=',E,' DeltaE=',DeltaE,' iterations=',i
!     WRITE(DECinfo%output,*)'E=',E,' DeltaE=',DeltaE,' iterations=',i
     IF(E.GT.DECinfo%AuxReductionThresh*DECinfo%FOT)THEN 
        EXIT
     ENDIF
     j=j+1 !remove this orbital 
     E = E + DeltaE
  enddo
  nImportantAux = nbasisAux-j
end subroutine FindnImportantAux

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
