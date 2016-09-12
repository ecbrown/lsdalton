!> @file
!> Full molecular calculation of RI-MP2-F12

module fullrimp2f12 
use files
use precision
use typedeftype!,only:lsitem
use typedef
use dec_typedef_module
use matrix_module
use matrix_operations
use memory_handling
use LSTIMING
use lsparameters
use files
!use dec_fragment_utils

use tensor_basic_module
use tensor_interface_module
use background_buffer_module

use CABS_operations
use ccintegrals,only:get_ao_fock
use tensor_interface_module

use f12ri_energycontraction_module

use f12_routines_module,only: &
     & get_F12_mixed_MO_Matrices,& 
     & free_f12_mixed_mo_matrices

use IntegralInterfaceMOD
use ri_util_module
use dec_fragment_utils

#ifdef VAR_MPI
use infpar_module
use lsmpi_type
use lsmpi_Buffer
use lsmpi_Bcast,only:ls_mpibcast
use lsmpi_Param
use lsmpi_Reductionmod
use lsmpi_op,only: mpicopy_lsitem
use decmpi_module,only: mpi_bcast_fullmolecule
#endif

public :: full_ri_f12_contribution, lsmpi_matrix_bufcopy,&
     & NaturalLinearScalingF12Terms

private


contains
!
!        TODO:  
!
! -Exploit the GPU - this should be simple assuming the Calphas fit on the device
! -Special screening thing for the special integrals (TK special)
! -See if it is possible to improve memory managemet
! -Use BackGround_buffer 
! -Improve performance - Benchmark/Profile 
    !==================================================================
    != Step 1:  Fijkl,Xijkl,Dijkl                                     =
    !=          corresponding to V1,X1,B1                             =
    != These are special since                                        =
    != 1. the have a very simple structure(B1 does require robust DF) =
    != 2. They could all be done in a Linear scaling way outside DEC  =
    !=    without density fitting.                                    =
    != 3. The intermediates are only used once                        =
    != 4. Due to noccEOS,noccEOS,noccEOS,noccEOS very small mem req   =
    != Note                                                           =
    != Fijkl:                                                         =
    != The Gaussian geminal divided by the Coulomb operator g/r12     =
    != Xijkl                                                          =
    != The Gaussian geminal squared g^2                               =
    != Dijkl                                                          =
    != The double commutator [[T,g],g] with g = Gaussian geminal      =
    != Since the integral (alpha|[[T,g],g]|beta) is not positive      =
    != definite this term is done using robust density fitting        =
    != Done according to Eq. 87 of                                    =
    != J Comput Chem 32: 2492–2513, 2011                              =
    !==================================================================

!> \brief Calculate MP2-F12 energy contributions (also used as part of CCSD-F12 energy contributions)
!> \author Thomas Kjaergaard (and Yang Ming Wang)
!> \date 2016
  subroutine full_ri_f12_contribution(MyMolecule,MyLsitem,Dmat,f12_energy,ccsd_Taibj,ccsd_Tai)
    implicit none
    !> Full molecule info
    type(fullmolecule), intent(inout) :: MyMolecule 
    !> Lsitem structure
    type(lsitem), intent(inout) :: mylsitem
    !> HF density matrix
    type(matrix),intent(in) :: Dmat
    !> MP2-F12 correlation energy (input the correlation energy, output the F12 correction)
    real(realk),intent(inout) :: f12_energy   
    !> CCSD amplitudes
    real(realk),optional :: ccsd_Taibj(:,:,:,:)
    real(realk),optional :: ccsd_Tai(:,:)    
    !local variables
    integer :: nbasis,nocc,nvirt,ncabsAO,ncabsMO
    !> Canonical MP2 correlation energy
    real(realk) :: corr_energy
    real(realk) :: E_MP2F12_geminal
    real(realk) :: E21,Econt(1),E23
    real(realk) :: E_21,E_22,E_23, E_F12, E_21C, E_21Ctmp
    real(realk) :: EV1,EV2,EV3,EV4,EC1C2,EX1,EX2,EX3,EX4
    real(realk) :: EV1a,EV2a,EV3a,EV4a,ECijab
    real(realk) :: EV1b,EV2b,EV3b,EV4b
    real(realk) :: EV1d,EV2d,EV3d,EV4d
    real(realk) :: EB1,EB2,EB3,EB4,EB5,EB6,EB7,EB8,EB9
    real(realk) :: EV1tmp,EV2tmp,EV3tmp,EV4tmp,EC1C2tmp,EX1tmp,EX2tmp,EX3tmp,EX4tmp
    real(realk) :: EV2atmp,EV3atmp,EV4atmp,EV2btmp,EV3btmp,EV4btmp,EV2ctmp,EV3ctmp,EV4ctmp
    real(realk) :: EB1tmp,EB2tmp,EB3tmp,EB4tmp,EB5tmp,EB6tmp,EB7tmp,EB8tmp,EB9tmp
    real(realk) :: TS,TE,TS2,TE2
    integer :: l,i,j,a,b,p,q,c,m,mynum,nAtoms,lupri,nbuf1,inode,numnodesstd
    integer(kind=long) :: nsize,nsize2
    integer(kind=ls_mpik) :: node,numnodes
    !    type(matrix) :: HJrc
    type(matrix) :: HJir
    !    type(matrix) :: Kcc
    type(matrix) :: Krr
    !    type(matrix) :: Fcc
    type(matrix) :: Frr
    type(matrix) :: Frc
    type(matrix) :: Fpp
    type(matrix) :: Fmm
    type(matrix) :: Frm
    type(matrix) :: Fcp
    type(matrix) :: Fii
    type(matrix) :: Fac
    !>   Singles correction
    type(matrix) :: Fic
    type(matrix) :: Fcd
    real(realk)  :: ES2,EJ,EK,EVa,EVb,EVc,E_CCSDF12,F12_correction
    !========================================================
    ! RI variables
    !========================================================
    integer :: nAux,NBA,N,K,ncore,NBA2
    real(realk),pointer :: CalphaR(:),CalphaG(:),CalphaF(:),CalphaD(:),CalphaT(:)

    real(realk),pointer :: CalphaRcabsMO(:),CalphaGcabsAO(:),CalphaX(:),CalphaP(:)
    real(realk),pointer :: CalphaGcabsMO(:),CalphaXcabsAO(:), CalphACcabsT(:), CalphaCoccT(:)
    real(realk),pointer :: UmatTmp(:,:)
    real(realk),pointer :: CalphaTmp(:),EpsOcc(:),EpsVirt(:),CalphaTmp2(:),Identity(:,:)
    real(realk),pointer :: Cfull(:,:),ABdecompR(:),ABdecompG(:),ABdecompC(:),ABdecompTvirt(:)
    real(realk),pointer :: ABdecompF(:),Umat(:,:),Rtilde(:,:),ABdecompX(:)
    real(realk),pointer :: CalphaMPI(:),CalphaMPI2(:)
    logical :: master,wakeslaves,ABdecompCreateR,ABdecompCreateG,ABdecompCreateF,ABdecompCreateC,ABdecompCreateTvirt
    logical :: FORCEPRINT,use_bg_buf,ABdecompCreateX
    character :: intspec(5)
    !========================================================
    ! Additional variables
    !========================================================

    integer :: offset, noccfull, nocv,AuxMPIstartMy,iAuxMPIextraMy,AuxMPIstartMPI,iAuxMPIextraMPI
    integer :: offsetI,offsetJ,noccpair,MetricOper
    integer,pointer :: nAuxMPI(:),Kval(:,:),Kvalnoperm(:,:)
    real(realk),pointer :: gmo(:,:,:,:)
    real(realk),pointer :: gao(:,:,:,:)
    real(realk) :: eps,factor
    real(realk),pointer :: Fkj(:,:)
    real(realk),pointer :: Co(:,:)
    real(realk),pointer :: Cv(:,:)
    integer,parameter :: nTerms = 30
    logical :: ComputeTerm(nTerms),ForcePrintRI,NOMOTRANSVIRT
    logical :: bg,TensorTiling3C,do1122,doX2,doX3X4,DoPrint,DoCCSD
    logical :: BuildCalphaG,BuildCalphaGcabsAO,BuildCalphaGcabsMO
    logical :: BuildCalphaR,ComputeEps
    logical :: BuildCalphaF,BuildCalphaRcabsMO
    real(realk) :: RestartBuffer(nTerms)
    integer(kind=long) :: maxelements
#ifdef VAR_MPI
    real(realk) :: lsmpibufferRIF12(nTerms)
    lsmpibufferRIF12=0.0E0_realk
#endif
    if(MyMolecule%mem_distributed)then
       call lsquit("ERROR(full_ri_f12_contribution): does not work with PDM type fullmolecule",-1)
    endif
    IF(.NOT.DECinfo%use_canonical)then
       call lsquit("full_ri_f12_contribution requires canonical orbitals",-1)
    ENDIF
    NOMOTRANSVIRT = .FALSE.
    DoCCSD = present(ccsd_Taibj)
    do1122 = .FALSE.
    doX2 = .FALSE.
    doX3X4=.FALSE.
    ForcePrintRI = .FALSE.
    E_21C = 0.0E0_realk
    corr_energy = f12_energy
    f12_energy = 0.0E0_realk
    use_bg_buf = .FALSE.
    DoPrint = DECinfo%PL.GT.1.OR.DECinfo%F12debug
    TensorTiling3C = .FALSE.
    lupri = DECinfo%output
#ifdef VAR_TIME
    FORCEPRINT = .TRUE.
#else
    FORCEPRINT = .FALSE.
#endif    
    call LSTIMER('START ',TS,TE,DECinfo%output,ForcePrint)

#ifdef VAR_MPI
    master= (infpar%mynum == infpar%master)
    mynum = infpar%mynum
    numnodes = infpar%nodtot
    wakeslaves = infpar%nodtot.GT.1
    if(.NOT.master)lupri = 6
#else
    ! If MPI is not used, consider the single node to be "master"
    master=.true.
    mynum = 0
    numnodes = 1
    wakeslaves = .false.
#endif
    numnodesstd = numnodes
    call LSTIMER('START ',TS2,TE2,DECinfo%output,ForcePrint)

    ! Init stuff
    ! **********
    ncore  = MyMolecule%ncore
    nbasis = MyMolecule%nbasis
    nvirt  = MyMolecule%nvirt
    naux   = MyMolecule%nauxbasis
    nAtoms = MyMolecule%nAtoms

    !noccfull = nocc
    !IF(DECinfo%frozencore)call lsquit('RI-MP2-F12 frozen core not implemented',-1)

    ! Set number of occupied orbitals
    if(DECinfo%frozencore) then
       ! Frozen core: nocc = #valence orbitals
       nocc = MyMolecule%nval
    else
       ! Not frozen core: nocc = total number of occ orbitals
       nocc = MyMolecule%nocc
    end if
    ! noccfull: Always equal to total number of occ orbitals
    noccfull = MyMolecule%nocc
    ! Offset:   Frozen core    : ncore
    !           Not frozen core: 0
    offset = noccfull - nocc   
    nocv = nvirt + noccfull
    ncabsMO = MyMolecule%ncabsMO
    ncabsAO = MyMolecule%ncabsAO

    call BuildFullKval(Kvalnoperm,nocc,Kval,noccpair)

    ! ***********************************************************
    !   Constructing Coefficient matrices 
    ! ***********************************************************   
    ! Cocc
    if(DECinfo%frozencore) then
       call mem_alloc(Co,nbasis,nocc)
       do j=1,nocc
          do i=1,nbasis
             Co(i,j) = tensor_get_elm(MyMolecule%Co,[i,MyMolecule%ncore+j])
          enddo
       enddo
    else
       call mem_alloc(Co,nbasis,nocc)
       !call dcopy(nbasis*nocc, MyMolecule%Co%p%p, 1, Co, 1)
       call tensor_convert(MyMolecule%Co,Co)
    end if

    ! Cvirt
    call mem_alloc(Cv,nbasis,nvirt)
    call tensor_convert(MyMolecule%Cv,Cv)
    !do j=1,nvirt
    !   do i=1,nbasis
    !      Cv(i,j) = MyMolecule%Cv%elm2(i,j)
    !   enddo
    !enddo

    ! Fkj
    if(DECinfo%frozencore) then
       call mem_alloc(Fkj,nocc,nocc)
       do j=1,nocc
          do i=1,nocc
             Fkj(i,j) = tensor_get_elm(MyMolecule%oofock,[MyMolecule%ncore+i,MyMolecule%ncore+j])
          end do
       end do
    else
       call mem_alloc(Fkj,nocc,nocc)
       !call dcopy(nocc*nocc, MyMolecule%oofock%elm2, 1, Fkj, 1)
       call tensor_convert(MyMolecule%oofock,Fkj)
    endif

    ! Cfull
    call mem_alloc(Cfull,nbasis,nocv)
    do J=1,noccfull
       do I=1,nbasis
          Cfull(I,J) = tensor_get_elm(MyMolecule%Co,[I,J])
       enddo
    enddo
    do P=1,nvirt
       do I=1,nbasis
          Cfull(I,noccfull+P) = tensor_get_elm(MyMolecule%Cv,[I,P])
       enddo
    enddo

    ! ***********************************************************
    !   Printing Input variables 
    ! ***********************************************************
    IF(master)THEN
       write(DECinfo%output,'(/,a)') ' ================================================ '
       write(DECinfo%output,'(a)')   '            FULL-RI-MP2F12 ENERGY TERMS            '
       write(DECinfo%output,'(a,/)') ' ================================================ '
    ENDIF
    if(DECinfo%F12debug) then
       IF(master)THEN
          write(DECinfo%output,'(4X,A,I9)')"nbasis:   ", nbasis
          write(DECinfo%output,'(4X,A,I9)')"nocc:     ", nocc
          write(DECinfo%output,'(4X,A,I9)')"nvirt:    ", nvirt
          write(DECinfo%output,'(4X,A)')"-------------------------------------------------"
          write(DECinfo%output,'(4X,A,I9)')"noccfull  ", noccfull
          write(DECinfo%output,'(4X,A,I9)')"ncabsAO   ", ncabsAO
          write(DECinfo%output,'(4X,A,I9)')"ncabsMO   ", ncabsMO
          write(DECinfo%output,'(4X,A)')"-------------------------------------------------"
          write(DECinfo%output,'(4X,A,I9)')"offest:   ", offset
          write(DECinfo%output,'(4X,A,I9)')"ncore:    ", ncore
       ENDIF
    end if

    IF(naux.EQ.0)call lsquit('Error no Aux functions in full_canonical_rimp2_f12',-1)
    IF(master)THEN
       call get_F12_mixed_MO_Matrices(MyLsitem,MyMolecule,Dmat,nbasis,ncabsAO,&
            & nocc,noccfull,nvirt,HJir,Krr,Frr,Fac,Fpp,Fii,Fmm,Frm,Fcp,Fic,Fcd)
    ENDIF

#ifdef VAR_MPI
    StartUpSlaves: if(wakeslaves .and. master) then
       ! Wake up slaves to do the job: slaves awoken up with (RIMP2FULL)
       ! and call full_canonical_rimp2_slave which communicate info 
       ! then calls full_canonical_rimp2.
       call ls_mpibcast(RIMP2F12FULL,infpar%master,infpar%lg_comm)
       ! Communicate fragment information to slaves
       call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
       call ls_mpi_buffer(DoCCSD,infpar%master)
       call mpicopy_lsitem(MyLsitem,infpar%lg_comm)
       call lsmpi_matrix_bufcopy(Dmat,master)
       call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
       call mpi_bcast_fullmolecule(MyMolecule)    
       IF(DoCCSD)THEN
          call ls_mpibcast(ccsd_Tai  ,nvirt,nocc,infpar%master,infpar%lg_comm)
          call ls_mpibcast(ccsd_Taibj,nvirt,nocc,nvirt,nocc,infpar%master,infpar%lg_comm)
       ENDIF
    endif StartUpSlaves

    call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
    call lsmpi_matrix_bufcopy(HJir,master)
    call lsmpi_matrix_bufcopy(Krr,master)
    call lsmpi_matrix_bufcopy(Frr,master)
    call lsmpi_matrix_bufcopy(Fac,master)
    call lsmpi_matrix_bufcopy(Fpp,master)
    call lsmpi_matrix_bufcopy(Fii,master)
    call lsmpi_matrix_bufcopy(Fmm,master)
    call lsmpi_matrix_bufcopy(Frm,master)
    call lsmpi_matrix_bufcopy(Fcp,master)
    call lsmpi_matrix_bufcopy(Fic,master)
    call lsmpi_matrix_bufcopy(Fcd,master)
    call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)

#endif

    !Restart Info
    call ReadFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)

#ifdef VAR_MPI 
    IF(wakeslaves)THEN
       nbuf1=numnodes
       call mem_alloc(nAuxMPI,nbuf1)
       IF(TensorTiling3C)THEN
          call lsquit('TensorTiling3C not implemented',-1)
       ELSE
          call BuildnAuxMPIUsedRI(nAux,numnodesstd,nAuxMPI)  
       ENDIF
    ELSE
       nbuf1 = 1
       call mem_alloc(nAuxMPI,nbuf1)
       nAuxMPI(1) = nAux
    ENDIF
#else
    nbuf1 = 1
    call mem_alloc(nAuxMPI,nbuf1)
    nAuxMPI(1) = nAux
#endif

    IF(use_bg_buf)THEN
       call mem_pseudo_alloc(ABdecompR,nAux*i8*nAux)
       call mem_pseudo_alloc(ABdecompF,nAux*i8*nAux)
       call mem_pseudo_alloc(ABdecompX,nAux*i8*nAux)
       call mem_pseudo_alloc(ABdecompG,nAux*i8*nAux)
    ELSE
       call mem_alloc(ABdecompR,nAux*i8*nAux,'RIMP2F12:ABdecompR')
       call mem_alloc(ABdecompF,nAux*i8*nAux,'RIMP2F12:ABdecompF')
       call mem_alloc(ABdecompX,nAux*i8*nAux,'RIMP2F12:ABdecompX')
       call mem_alloc(ABdecompG,nAux*i8*nAux,'RIMP2F12:ABdecompG')
    ENDIF
    ABdecompCreateG = .TRUE.
    ABdecompCreateF = .TRUE.
    ABdecompCreateX = .TRUE.
    ABdecompCreateR = .TRUE.
    nullify(CalphaX) !a if(associated(CalphaX)) is used in the code
    !just in case
    nullify(CalphaF)
    nullify(CalphaR)
    nullify(CalphaD)
    nullify(CalphaXcabsAO)
    nullify(CalphaG)
    nullify(CalphaGcabsMO)
    nullify(CalphaRcabsMO)
    nullify(CalphaGcabsAO)

    call LSTIMER('FULLRIMP2 F12:Init',TS2,TE2,DECinfo%output,ForcePrint)

    IF(DECinfo%NaturalLinearScalingF12TermsV1)THEN

       !This energy contribution have already been calculated so we extract the information 
       EV1 = MyMolecule%EF12NLSV1
#ifdef VAR_MPI 
       IF(master)THEN
          lsmpibufferRIF12(2)=EV1
       ENDIF
#else
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(V1,LS) = ',EV1
#endif         
    ELSE
       IF(ComputeTerm(2))THEN

          !==============================================================
          !=  V1:  Eq. 35 in JCP 144, 204112                            =
          !==============================================================

          ! Calculate the Fitting Coefficients (alpha|F|ij)
          intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
          intspec(2) = 'R' !Regular AO basis function on center 3
          intspec(3) = 'R' !Regular AO basis function on center 4
          intspec(4) = 'F' !The Gaussian geminal divided by the Coulomb operator g/r12 (GGemCouOperator)
          intspec(5) = 'F' !The Gaussian geminal divided by the Coulomb operator g/r12 (GGemCouOperator)
          !Unique: CalphaF(NBA,nocc,nocc)
          call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,FORCEPRINTRI, &
               & wakeslaves,Co,nocc,Co,nocc,mynum,numnodesstd,CalphaF,NBA,ABdecompF,&
               & ABdecompCreateF,intspec,use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
          call LSTIMER('FULLRIMP2 F12:CalphaF',TS2,TE2,DECinfo%output,ForcePrint)
          ABdecompCreateF = .FALSE.         
          call F12RIUTILSingle(NBA,nocc,nocc,CalphaF,KVAL,noccpair,EJ,EK)
          !The minus is due to the Valeev factor
          EV1 = -((5.0E0_realk*0.25E0_realk)*EJ-EK*0.25E0_realk)
          IF(use_bg_buf)THEN
             call mem_pseudo_dealloc(CalphaF)
          ELSE
             call mem_dealloc(CalphaF)
          ENDIF
          RestartBuffer(2) = EV1
          ComputeTerm(2) = .FALSE.
          call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
          call LSTIMER('FULLRIMP2 F12:EV1',TS2,TE2,DECinfo%output,ForcePrint)
       ELSE
          if(master)then
             EV1 = RestartBuffer(2) !have already been reduced to master
          else
             EV1 = 0.0E0_realk
          endif
       ENDIF
#ifdef VAR_MPI 
       lsmpibufferRIF12(2)=EV1       !we need to perform a MPI reduction at the end 
#else
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(V1,RI) = ',EV1
#endif   
    ENDIF

    IF(ComputeTerm(4).OR.ComputeTerm(5))THEN
       
       !==============================================================
       !=  B2 and B3: Eq. A25 and A26 in JCP 144 204112
       !==============================================================

       intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
       intspec(2) = 'C' !CABS AO basis function on center 3
       intspec(3) = 'R' !Regular AO basis function on center 4
       intspec(4) = '2' !The f12 Operator
       intspec(5) = '2' !The f12 Operator
       !Unique: CalphaXcabsAO(NBA,ncabsAO,nocc) 
       NOMOTRANSVIRT = .TRUE.
       call Build_CalphaMO2(mylsitem,master,ncabsAO,nbasis,nAux,LUPRI,&
            & FORCEPRINTRI,wakeslaves,mymolecule%CMO_RI,ncabsAO,Co,nocc,&
            & mynum,numnodesstd,CalphaTmp2,NBA,ABdecompX,ABdecompCreateX,&
            & intspec,use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
       call LSTIMER('FULLRIMP2 F12:CalphaXcabsAO',TS2,TE2,DECinfo%output,ForcePrint)
       ABdecompCreateX = .FALSE.
       NOMOTRANSVIRT = .FALSE.

       !Build CalphaX
       nsize = NBA*nbasis*nocc
       call mem_alloc(CalphaTmp,nsize)
       call extractSub3dim(CalphaTmp2,nBA,ncabsAO,nocc,CalphaTmp,nBA,nbasis,nocc,1,NBA,1,nbasis,1,nocc)
       nsize = NBA*nocc*nocc
       call mem_alloc(CalphaX,nsize)
       !Transform Regular AO to MO index
       M = NBA    !Rows of Output Matrix  
       N = nocc   !Columns of Output Matrix 
       K = nbasis !summation dimension 
       do I=1,nocc
          offsetI = 1+(I-1)*NBA*nocc
          offsetJ = 1+(I-1)*NBA*nbasis
          call DGEMM('N','N',M,N,K,1.0E0_realk,CalphaTmp(offsetJ),M,Co,K,0.0E0_realk,CalphaX(offsetI),M) 
       enddo
       call mem_dealloc(CalphaTmp)
       
       !Build CalphaXcabsAO(NBA,ncabsAO,nocc) 
       nsize = NBA*ncabsAO*nocc
       call mem_alloc(CalphaXcabsAO,nsize)
       !Transform CABS AO to MO index
       M = NBA     !Rows of Output Matrix  
       N = ncabsAO !Columns of Output Matrix 
       K = ncabsAO !summation dimension 
       do I=1,nocc
          offsetI = 1+(I-1)*NBA*ncabsAO
          call DGEMM('N','N',M,N,K,1.0E0_realk,CalphaTmp2(offsetI),M,mymolecule%CMO_RI,K,0.0E0_realk,CalphaXcabsAO(offsetI),M) 
       enddo
       call mem_dealloc(CalphaTmp2)

       call F12UTIL_B2B3(nBA,CalphaXcabsAO,ncabsAO,nocc,CalphaX,nocc,nocc,&
            & HJir%elms,Kval,noccpair,EB2,EB3)
       call mem_dealloc(CalphaXcabsAO)
       RestartBuffer(4) = EB2
       RestartBuffer(5) = EB3
       ComputeTerm(4) = .FALSE.
       ComputeTerm(5) = .FALSE.
       call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
       call LSTIMER('FULLRIMP2 F12:B2B3',TS2,TE2,DECinfo%output,ForcePrint)
    ELSE
       if(master)then
          EB2 = RestartBuffer(4) 
          EB3 = RestartBuffer(5) 
       else
          EB2 = 0.0E0_realk
          EB3 = 0.0E0_realk
       endif
    ENDIF

#ifdef VAR_MPI 
    lsmpibufferRIF12(4)=EB2       !we need to perform a MPI reduction at the end 
    lsmpibufferRIF12(5)=EB3       !we need to perform a MPI reduction at the end 
#else
    !1.0E0_realk because that term has an overall pluss in Eqs. 25-26
    IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B2,RI) = ',EB2
    IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B3,RI) = ',EB3
#endif

    IF(DECinfo%NaturalLinearScalingF12TermsX1)THEN
       !This energy contribution have already been calculated so we extract the information 
       EX1 = MyMolecule%EF12NLSX1
#ifdef VAR_MPI 
       IF(master)THEN
          lsmpibufferRIF12(3)=EX1
       ENDIF
#else
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(X1,LS) = ',EX1
#endif         
    ELSE

       IF(ComputeTerm(3))THEN

          !==============================================================
          !=  X1: Eq. A12 in JCP 144 204112
          !==============================================================

          if(.NOT.associated(CalphaX))THEN 
             !Calculate the Fitting Coefficients (alpha|g^2|ij) 
             intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
             intspec(2) = 'R' !Regular AO basis function on center 3
             intspec(3) = 'R' !Regular AO basis function on center 4
             intspec(4) = '2' !The Gaussian geminal operator g^2 (GGemCouOperator)
             intspec(5) = '2' !The Gaussian geminal operator g^2 (GGemCouOperator)
             !Unique: CalphaX(NBA,nocc,nocc) if(.NOT.associated(CalphaX))THEN 
             call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,&
                  & FORCEPRINTRI,wakeslaves,Co,nocc,Co,nocc,&
                  & mynum,numnodesstd,CalphaX,NBA,ABdecompX,ABdecompCreateX,&
                  & intspec,use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
             call LSTIMER('FULLRIMP2 F12:CalphaX',TS2,TE2,DECinfo%output,ForcePrint)
             ABdecompCreateX = .FALSE.
          endif

          !IF(DECinfo%use_canonical)THEN
          !  call ContractOne4CenterF12IntegralsRI_X1can(NBA,nocc,CalphaX,Fii%elms,EX1)
          !ELSE
          nsize = NBA*nocc*nocc
          call mem_alloc(CalphaT,nsize,'RIMP2F12:CalphaT X1')
          M = NBA*nocc         !rows of Output Matrix
          K = nocc             !summation dimension
          N = nocc             !columns of Output Matrix
          call dgemm('N','N',M,N,K,1.0E0_realk,CalphaX,M,Fkj,K,0.0E0_realk,CalphaT,M)
          call F12RIUTILSingle2(NBA,nocc,nocc,CalphaX,CalphaT,KVAL,noccpair,EJ,EK)
          !minus is due to the overall minus from equation (41) and (42) due to
          !contribution from the \bar{B}_{ij}^{ij}
          EX1 = -1.0E0_realk*(0.21875E0_realk*EJ + 0.03125E0_realk*EK)
          IF(use_bg_buf)THEN
             call mem_pseudo_dealloc(CalphaT)
          ELSE
             call mem_dealloc(CalphaT)
          ENDIF
          !ENDIF

          RestartBuffer(3) = EX1
          ComputeTerm(3) = .FALSE.
          call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
          call LSTIMER('FULLRIMP2 F12:EX1',TS2,TE2,DECinfo%output,ForcePrint)
       ELSE
          if(master)then
             EX1 = RestartBuffer(3) 
          else
             EX1 = 0.0E0_realk
          endif
       ENDIF

#ifdef VAR_MPI 
       lsmpibufferRIF12(3)= EX1       !we need to perform a MPI reduction at the end 
#else
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(X1,RI) = ', EX1
#endif   
    ENDIF

    if(associated(CalphaX))THEN 
       call mem_dealloc(CalphaX)
    endif

    BuildCalphaGcabsAO = .FALSE.
    IF(ComputeTerm(13).OR.ComputeTerm(14))BuildCalphaGcabsAO = .TRUE. !B4,B5 Terms
    IF(ComputeTerm(18)) BuildCalphaGcabsAO = .TRUE. !B8 Terms

    BuildCalphaG = .FALSE.
    IF(ComputeTerm(14).OR.ComputeTerm(18))BuildCalphaG = .TRUE. !B5,B8 Terms
    IF(ComputeTerm(17).OR.ComputeTerm(11))BuildCalphaG = .TRUE. !B7,X3 Terms
    IF(ComputeTerm(12).OR.ComputeTerm(20))BuildCalphaG = .TRUE. !X4,C3 Terms
    IF(ComputeTerm(19).OR.ComputeTerm(8))BuildCalphaG = .TRUE.  !B9,V3 Terms
    IF(ComputeTerm(9).OR.ComputeTerm(15))BuildCalphaG = .TRUE.  !V4,B6 Terms
    IF(ComputeTerm(6).OR.ComputeTerm(7))BuildCalphaG = .TRUE.   !V2,X2 Terms
    if(.NOT. DoCCSD) then
       IF(ComputeTerm(10)) BuildCalphaG = .TRUE.                   !C1C2 Terms
    endif

    BuildCalphaGcabsMO = .FALSE.
    IF(ComputeTerm(14).OR.ComputeTerm(18))BuildCalphaGcabsMO = .TRUE. !B5,B8 Terms
    IF(ComputeTerm(17).OR.ComputeTerm(11))BuildCalphaGcabsMO = .TRUE. !B7,X3 Terms
    IF(ComputeTerm(12).OR.ComputeTerm(20))BuildCalphaGcabsMO = .TRUE. !X4,C3 Terms
    IF(ComputeTerm(19).OR.ComputeTerm(8))BuildCalphaGcabsMO = .TRUE.  !B9,V3 Terms
    IF(ComputeTerm(9).OR.ComputeTerm(15))BuildCalphaGcabsMO = .TRUE.  !V4,B6 Terms
    IF(ComputeTerm(6).OR.ComputeTerm(7))BuildCalphaGcabsMO = .TRUE.   !V2,X2 Terms
    if(.NOT. DoCCSD) then
       IF(ComputeTerm(10)) BuildCalphaGcabsMO = .TRUE.                   !C1C2 Terms
    endif

    IF(BuildCalphaGcabsAO.OR.BuildCalphaG.OR.BuildCalphaGcabsMO)THEN
       intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
       intspec(2) = 'C' !CABS AO basis function on center 3
       intspec(3) = 'R' !Regular AO basis function on center 4
       intspec(4) = 'G' !The f12 Operator
       intspec(5) = 'G' !The f12 Operator
       !Unique: CalphaGcabsAO(NBA,ncabsAO,nocc) 
       NOMOTRANSVIRT = .TRUE.
       call Build_CalphaMO2(mylsitem,master,ncabsAO,nbasis,nAux,LUPRI,&
            & FORCEPRINTRI,wakeslaves,mymolecule%CMO_RI,ncabsAO,Co,nocc,&
            & mynum,numnodesstd,CalphaTmp2,NBA,ABdecompG,ABdecompCreateG,&
            & intspec,use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
       call LSTIMER('FULLRIMP2 F12:CalphaGcabsAO',TS2,TE2,DECinfo%output,ForcePrint)
       ABdecompCreateG = .FALSE.
       NOMOTRANSVIRT = .FALSE.

       IF(BuildCalphaGcabsAO)THEN
          !Build CalphaGcabsAO(NBA,ncabsAO,nocc) 
          nsize = NBA*ncabsAO*nocc
          call mem_alloc(CalphaGcabsAO,nsize)
          !Transform CABS AO to MO index
          M = NBA     !Rows of Output Matrix  
          N = ncabsAO !Columns of Output Matrix 
          K = ncabsAO !summation dimension 
          IF(ComputeTerm(13))THEN
             !==============================================================
             !=  B4:  Eq. A27 in JCP 144, 204112                           =
             !==============================================================
             nsize = nBA*nocc*ncabsAO
             call mem_alloc(CalphaT,nsize)
             
             !Build CalphaGcabsAO and CalphaGcabsAO(NBA,ncabsAO,nocc)*Krr(ncabsAO,ncabsAO)
             do I=1,nocc
                offsetI = 1+(I-1)*NBA*ncabsAO
                call DGEMM('N','N',M,N,K,1.0E0_realk,CalphaTmp2(offsetI),M,mymolecule%CMO_RI,&
                     & K,0.0E0_realk,CalphaGcabsAO(offsetI),M) 
                !CalphaT(NBA,ncabsAO,nocc) = CalphaGcabsAO(NBA,ncabsAO,nocc)*Krr(ncabsAO,ncabsAO)
                call dgemm('N','N',m,n,k,1.0E0_realk,CalphaGcabsAO(offsetI),m,Krr%elms,&
                     & K,0.0E0_realk,CalphaT(offsetI),m)
             enddo
             call F12RIUTILCoef1112(nBA,CalphaGcabsAO,ncabsAO,nocc,CalphaT,ncabsAO,nocc,&
                  & EB4,0,0,wakeslaves,use_bg_buf,numnodesstd,nAuxMPI,mynum,KVAL,noccpair,do1122,doX2)
             
             call mem_dealloc(CalphaT)
             RestartBuffer(13) = EB4
             ComputeTerm(13) = .FALSE.
             call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
             call LSTIMER('FULLRIMP2 F12:B4',TS2,TE2,DECinfo%output,ForcePrint)
          ELSE
             !Build CalphaGcabsAO
             do I=1,nocc
                offsetI = 1+(I-1)*NBA*ncabsAO
                call DGEMM('N','N',M,N,K,1.0E0_realk,CalphaTmp2(offsetI),M,mymolecule%CMO_RI,&
                     & K,0.0E0_realk,CalphaGcabsAO(offsetI),M) 
             enddo
             if(master)then
                EB4 = RestartBuffer(13) 
             else
                EB4 = 0.0E0_realk
             endif
          ENDIF
       ELSE
          if(master)then
             EB4 = RestartBuffer(13) 
          else
             EB4 = 0.0E0_realk
          endif          
       ENDIF
    ELSE
       if(master)then
          EB4 = RestartBuffer(13) 
       else
          EB4 = 0.0E0_realk
       endif
    ENDIF
#ifdef VAR_MPI 
    lsmpibufferRIF12(13)=EB4      !we need to perform a MPI reduction at the end 
#else
    IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B4,RI) = ',EB4
#endif

    IF(BuildCalphaG)THEN
       !Build CalphaG
       nsize = NBA*nbasis*nocc
       call mem_alloc(CalphaTmp,nsize)
       call extractSub3dim(CalphaTmp2,nBA,ncabsAO,nocc,CalphaTmp,nBA,nbasis,nocc,1,NBA,1,nbasis,1,nocc)
       nsize = NBA*nocv*nocc
       call mem_alloc(CalphaG,nsize)
       !Transform Regular AO to MO index
       M = NBA    !Rows of Output Matrix  
       N = nocv   !Columns of Output Matrix 
       K = nbasis !summation dimension 
       do I=1,nocc
          offsetI = 1+(I-1)*NBA*nocv
          offsetJ = 1+(I-1)*NBA*nbasis
          call DGEMM('N','N',M,N,K,1.0E0_realk,CalphaTmp(offsetJ),M,Cfull,&
               & K,0.0E0_realk,CalphaG(offsetI),M) 
       enddo
       call mem_dealloc(CalphaTmp)
    ENDIF

    IF(ComputeTerm(14))THEN
       
       !==============================================================
       !=  B5:  Eq. A28 in JCP 144, 204112                           =
       !==============================================================
       
       nsize = nBA*nocc*ncabsAO
       call mem_alloc(CalphaT,nsize)
       
       !CalphaT(nba,ncabsAO,nocc) = CalphaGcabsAO(nba,ncabsAO,nocc)*F(ncabsAO,ncabsAO)
       m =  nBA
       k =  ncabsAO   
       n =  ncabsAO
       do I=1,nocc
          offsetI = 1 + (I-1)*nba*ncabsAO
          call dgemm('N','N',m,n,k,1.0E0_realk,CalphaGcabsAO(offsetI),m,Frr%elms,k,0.0E0_realk,CalphaT(offsetI),m)
       enddo
       
       nsize = nBA*noccfull*nocc
       call mem_alloc(CalphaTmp,nsize)
       call extractSub3dim(CalphaG,nBA,nocv,nocc,CalphaTmp,nBA,noccfull,nocc,1,NBA,1,noccfull,1,nocc)
       call F12RIUTILCoef1232(nBA,CalphaT,ncabsAO,nocc,CalphaTmp,noccfull,nocc,&
            & CalphaGcabsAO,ncabsAO,nocc,EB5,0,0,wakeslaves,use_bg_buf,numnodesstd,&
            & nAuxMPI,mynum,KVAL,noccpair)
       EB5 = 0.5E0_realk*EB5
       call mem_dealloc(CalphaTmp)
       call mem_dealloc(CalphaT)
       RestartBuffer(14) = EB5
       ComputeTerm(14) = .FALSE.
       call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
       call LSTIMER('FULLRIMP2 F12:B5',TS2,TE2,DECinfo%output,ForcePrint)
    ELSE
       if(master)then
          EB5 = RestartBuffer(14) 
       else
          EB5 = 0.0E0_realk
       endif
    ENDIF
#ifdef VAR_MPI 
    lsmpibufferRIF12(14)=EB5      !we need to perform a MPI reduction at the end 
#else
    IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B5,RI) = ',EB5
#endif

    IF(BuildCalphaGcabsMO)THEN
       !Build CalphaGcabsMO
       nsize = NBA*ncabsMO*nocc
       call mem_alloc(CalphaGcabsMO,nsize)
       !Transform Regular AO to MO index
       M = NBA       !Rows of Output Matrix  
       N = ncabsMO   !Columns of Output Matrix 
       K = ncabsAO   !summation dimension 
       do I=1,nocc
          offsetI = 1+(I-1)*NBA*ncabsAO
          offsetJ = 1+(I-1)*NBA*ncabsMO
          call DGEMM('N','N',M,N,K,1.0E0_realk,CalphaTmp2(offsetI),M,MyMolecule%CMO_CABS,&
               & K,0.0E0_realk,CalphaGcabsMO(offsetJ),M) 
       enddo
    ENDIF

    IF(BuildCalphaGcabsMO.OR.BuildCalphaG.OR.BuildCalphaGcabsAO)THEN
       call mem_dealloc(CalphaTmp2)       
    ENDIF

    IF(ComputeTerm(18))THEN

       !==============================================================
       !=  B8:  Eq. A31 in JCP 144, 204112                           =
       !==============================================================

       nsize = nBA*nocc*noccfull
       call mem_alloc(CalphaT,nsize)
       
       !CalphaT(nba,noccfull,nocc) = CalphaGcabsAO(nba,ncabsAO,nocc)*F(ncabsAO,noccfull)
       m =  nBA
       k =  ncabsAO   
       n =  noccfull      
       do I=1,nocc
          offsetI = 1 + (I-1)*nba*ncabsAO
          offsetJ = 1 + (I-1)*nba*noccfull
          call dgemm('N','N',m,n,k,1.0E0_realk,CalphaGcabsAO(offsetI),m,Frm%elms,k,0.0E0_realk,CalphaT(offsetJ),m)
       enddo
       call mem_dealloc(CalphaGcabsAO)

       nsize = nBA*noccfull*nocc
       call mem_alloc(CalphaTmp,nsize)
       call extractSub3dim(CalphaG,nBA,nocv,nocc,CalphaTmp,nBA,noccfull,nocc,1,NBA,1,noccfull,1,nocc)
       call F12RIUTILCoef1232(nBA,CalphaTmp,noccfull,nocc,CalphaGcabsMO,ncabsMO,nocc,&
            & CalphaT,noccfull,nocc,EB8,0,0,wakeslaves,use_bg_buf,numnodesstd,nAuxMPI,&
            & mynum,KVAL,noccpair)
       call mem_dealloc(CalphaTmp)
       call mem_dealloc(CalphaT)

       RestartBuffer(18) = EB8
       ComputeTerm(18) = .FALSE.
       call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
       call LSTIMER('FULLRIMP2 F12:B8',TS2,TE2,DECinfo%output,ForcePrint)
    ELSE
       if(master)then
          EB8 = RestartBuffer(18) 
       else
          EB8 = 0.0E0_realk
       endif
    ENDIF
#ifdef VAR_MPI 
    lsmpibufferRIF12(18)=EB8      !we need to perform a MPI reduction at the end 
#else
    IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B8,RI) = ', EB8
#endif

    IF(BuildCalphaGcabsAO)THEN
       IF(associated(CalphaGcabsAO))THEN
          call mem_dealloc(CalphaGcabsAO)
       ENDIF
    ENDIF

    IF(ComputeTerm(17))THEN

       !==============================================================
       !=  B7:  Eq. A30 in JCP 144, 204112                           =
       !==============================================================

       nsize = nBA*noccfull*nocc
       call mem_alloc(CalphaT,nsize)
       m =  nBA
       k =  noccfull
       n =  noccfull
       do i=1,nocc
          j=1+(i-1)*NBA*nocv
          l=1+(i-1)*NBA*noccfull
          !CalphaT(nBA,noccfull,nocc)=CalphaG(NBA,1:noccfull,nocc)*Fmm(noccfull,noccfull)
          call dgemm('N','N',m,n,k,1.0E0_realk,CalphaG(j),m,Fmm%elms,k,0.0E0_realk,CalphaT(l),m)
       enddo
       nsize = nBA*noccfull*nocc
       call mem_alloc(CalphaTmp,nsize)
       call extractSub3dim(CalphaG,nBA,nocv,nocc,CalphaTmp,nBA,noccfull,nocc,1,NBA,1,noccfull,1,nocc)
       call F12RIUTILCoef1232(nBA,CalphaT,noccfull,nocc,CalphaGcabsMO,ncabsMO,nocc,&
            & CalphaTmp,noccfull,nocc,EB7,0,0,wakeslaves,use_bg_buf,numnodesstd,&
            & nAuxMPI,mynum,KVAL,noccpair)
       EB7 = -EB7/2.0E0_realk
       call mem_dealloc(CalphaTmp)      
       call mem_dealloc(CalphaT)
       RestartBuffer(17) = EB7
       ComputeTerm(17) = .FALSE.
       call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
       call LSTIMER('FULLRIMP2 F12:B7',TS2,TE2,DECinfo%output,ForcePrint)
    ELSE
       if(master)then
          EB7 = RestartBuffer(17) 
       else
          EB7 = 0.0E0_realk
       endif
    ENDIF

#ifdef VAR_MPI 
    lsmpibufferRIF12(17)=EB7      !we need to perform a MPI reduction at the end 
#else
    IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B7,RI) = ',EB7
#endif

    IF(ComputeTerm(11).OR.ComputeTerm(12))THEN

       !==============================================================
       !=  X3 and X4:  Eq. A14 and A15 in JCP 144, 204112            =
       !==============================================================

       nsize = NBA*nocv*nocc
       call mem_alloc(CalphaT,nsize)
       M = NBA*nocv         !rows of Output Matrix
       K = nocc             !summation dimension
       N = nocc             !columns of Output Matrix
       !CalphaT(NBA,nocv,nocc) = CalphaG(NBA,nocv,nocc)*Fkj(nocc,nocc)
       call dgemm('N','N',M,N,K,1.0E0_realk,CalphaG,M,Fkj,K,0.0E0_realk,CalphaT,M)

       call mem_alloc(CalphaTmp2,nBA*noccfull*nocc)
       call extractSub3dim(CalphaT,nBA,nocv,nocc,CalphaTmp2,nBA,noccfull,nocc,1,NBA,1,noccfull,1,nocc)
       call mem_dealloc(CalphaT)

       nsize = NBA*ncabsMO*nocc
       call mem_alloc(CalphaP,nsize)
       M = NBA*ncabsMO !rows of Output Matrix
       K = nocc        !summation dimension
       N = nocc        !columns of Output Matrix
       !CalphaP(NBA,cabsMO,nocc) = CalphaGcabsMO(NBA,ncabsMO,nocc)*Fkj(nocc,nocc)
       call dgemm('N','N',M,N,K,1.0E0_realk,CalphaGcabsMO,M,Fkj,K,0.0E0_realk,CalphaP,M)

       call mem_alloc(CalphaTmp,nBA*noccfull*nocc)
       call extractSub3dim(CalphaG,nBA,nocv,nocc,CalphaTmp,nBA,noccfull,nocc,1,NBA,1,noccfull,1,nocc)
       doX3X4=.TRUE.
       !Note deactivating permutational symmetry
       call F12RIUTILCoef1234(nBA,CalphaTmp,noccfull,nocc,CalphaGcabsMO,ncabsMO,nocc,&
            & CalphaTmp2,noccfull,nocc,CalphaP,ncabsMO,nocc,EX3,EX4,0,0,wakeslaves,&
            & use_bg_buf,numnodesstd,nAuxMPI,mynum,KVALnoperm,nocc*nocc,doX3X4)
       doX3X4=.FALSE.
       call mem_dealloc(CalphaTmp)
       call mem_dealloc(CalphaTmp2)
       call mem_dealloc(CalphaP)

       RestartBuffer(11) = EX3
       RestartBuffer(12) = EX4
       ComputeTerm(11) = .FALSE.
       ComputeTerm(12) = .FALSE.
       call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
       call LSTIMER('FULLRIMP2 F12:EX3X4',TS2,TE2,DECinfo%output,ForcePrint)
    ELSE
       if(master)then
          EX3 = RestartBuffer(11) 
          EX4 = RestartBuffer(12) 
       else
          EX3 = 0.0E0_realk
          EX4 = 0.0E0_realk
       endif
    ENDIF

#ifdef VAR_MPI
    lsmpibufferRIF12(11)=EX3      !we need to perform a MPI reduction at the end 
    lsmpibufferRIF12(12)=EX4      !we need to perform a MPI reduction at the end 
#else
    IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(X3,RI) = ',EX3
    IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(X4,RI) = ',EX4
#endif

    IF(ComputeTerm(19))THEN   

       !==============================================================
       !=  B9:  Eq. A32 in JCP 144, 204112                           =
       !==============================================================
       
       nsize = nBA*nocc*nocv
       call mem_alloc(CalphaT,nsize)
       m =  nBA
       k =  ncabsMO   
       n =  nocv        
       do I=1,nocc
          offsetI = 1 + (I-1)*nba*ncabsMO
          offsetJ = 1 + (I-1)*nba*nocv
          !CalphaT(nba,nocv,nocc) = CalphaGcabsMO(nba,ncabsMO,nocc)*F(ncabsMO,nocv)
          call dgemm('N','N',m,n,k,1.0E0_realk,CalphaGcabsMO(offsetI),m,Fcp%elms,k,0.0E0_realk,CalphaT(offsetJ),m)
       enddo
       call F12RIUTILCoef1112(nBA,CalphaG,nocv,nocc,CalphaT,nocv,nocc,&
            & EB9,noccfull,0,wakeslaves,use_bg_buf,numnodesstd,nAuxMPI,mynum,KVAL,noccpair,do1122,doX2)
       EB9 = -2.0E0_realk*EB9
       call mem_dealloc(CalphaT)
       RestartBuffer(19) = EB9
       ComputeTerm(19) = .FALSE.
       call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
       call LSTIMER('FULLRIMP2 F12:B9',TS2,TE2,DECinfo%output,ForcePrint)
    ELSE
       if(master)then
          EB9 = RestartBuffer(19) 
       else
          EB9 = 0.0E0_realk
       endif
    ENDIF
#ifdef VAR_MPI 
    lsmpibufferRIF12(19)=EB9      !we need to perform a MPI reduction at the end 
#else
    IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B9,RI) = ', EB9
#endif

    ComputeEps = .FALSE.
    IF(DECinfo%F12Ccoupling)THEN 
       IF(ComputeTerm(20))ComputeEps = .TRUE.
    ENDIF
    if(.NOT. DoCCSD) then
       IF(ComputeTerm(10))ComputeEps = .TRUE.
    ENDIF

    IF(ComputeEps)THEN
       call mem_alloc(EpsOcc,nocc) 
       ! FIXME: REINTRODUCE OMP HERE
       !OMP PARALLEL DO DEFAULT(none) PRIVATE(I) & 
       !OMP SHARED(nocc,MyMolecule,EpsOcc,offset) 
       do I=1,nocc 
          EpsOcc(I) = tensor_get_elm(MyMolecule%oofock,[I+offset,I+offset]) 
       enddo
       !OMP END PARALLEL DO 
       call mem_alloc(EpsVirt,nvirt) 
       ! FIXME: REINTRODUCE OMP HERE
       !OMP PARALLEL DO DEFAULT(none) PRIVATE(A) & 
       !OMP SHARED(nvirt,MyMolecule,EpsVirt) 
       do A=1,nvirt 
          EpsVirt(A) = tensor_get_elm(MyMolecule%vvfock,[A,A]) 
       enddo
       !OMP END PARALLEL DO                 
    ENDIF

    IF(DECinfo%F12Ccoupling)THEN 
       IF(ComputeTerm(20))THEN

          !==============================================================
          !=  C3:  Eq. A5 in JCP 144, 204112                            =
          !=  This term is also called the Ccoupling                    =
          !==============================================================

          call mem_alloc(CalphaTmp,NBA*nocc*nvirt) 
          !CalphaTmp(NBA,nvirt,nocc) = CalphaGcabsMO(NBA,ncabsMO,nocc)*Fac(nvirt,ncabsMO)^T 
          M = NBA     !Rows of Output Matrix  
          N = nvirt   !Columns of Output Matrix 
          K = ncabsMO !summation dimension 
          do I=1,nocc
             offsetI = 1+(I-1)*NBA*ncabsMO
             offsetJ = 1+(I-1)*NBA*nvirt
             call DGEMM('N','T',M,N,K,1.0E0_realk,CalphaGcabsMO(offsetI),M,&
                  & Fac%elms,N,0.0E0_realk,CalphaTmp(offsetJ),M) 
          enddo
          nsize = NBA*nvirt*nocc
          call mem_alloc(CalphaT,nsize)
          call extractSub3dim(CalphaG,nBA,nocv,nocc,CalphaT,nBA,nvirt,nocc,1,&
               & NBA,offset+nocc+1,nocv,1,nocc)
          call F12RIUTIL_MP2F12_C3(NBA,nocc,nvirt,CalphaT,CalphaTmp,E_21C,&
               & EpsOcc,EpsVirt,wakeslaves,use_bg_buf,numnodesstd,nAuxMPI,&
               & mynum,Kval,noccpair)
          call mem_dealloc(CalphaT)
          call mem_dealloc(CalphaTmp) 
          call LSTIMER('FULLRIMP2 F12:E_21C',TS2,TE2,DECinfo%output,ForcePrint)
          RestartBuffer(20) = E_21C
          ComputeTerm(20) = .FALSE.
          call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
       ELSE
          if(master)then
             E_21C = RestartBuffer(20) 
          else
             E_21C = 0.0E0_realk
          endif
       ENDIF
#ifdef VAR_MPI 
       lsmpibufferRIF12(20)=E_21C      !we need to perform a MPI reduction at the end 
#else
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(CC,RI) = ',E_21C 
#endif      
    ELSE
       RestartBuffer(20) = 0.0E0_realk
       ComputeTerm(20) = .FALSE.
    ENDIF

    BuildCalphaR = .FALSE.
    IF(ComputeTerm(1).OR.ComputeTerm(6)) BuildCalphaR = .TRUE.
    if(.NOT. DoCCSD) then
       IF(ComputeTerm(10))BuildCalphaR = .TRUE.
    endif

    IF(ComputeTerm(8).OR.ComputeTerm(9))THEN

       !==============================================================
       !=  V3 and V4:  Eq. 37 and 38 in JCP 144, 204112              =
       !==============================================================
       intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
       intspec(2) = 'C' !CABS AO basis function on center 4
       intspec(3) = 'R' !Regular AO basis function on center 3
       intspec(4) = 'C' !The Coulomb Operator
       intspec(5) = 'C' !The Coulomb Operator
       !Unique: CalphaRcabsMO(NBA,ncabsMO,nocc)
       NOMOTRANSVIRT = .TRUE.
       call Build_CalphaMO2(mylsitem,master,ncabsAO,nbasis,nAux,LUPRI,&
            & FORCEPRINTRI,wakeslaves,MyMolecule%CMO_RI,ncabsAO,Co,nocc,& 
            & mynum,numnodesstd,CalphaTmp2,NBA,ABdecompR,ABdecompCreateR,&
            & intspec,use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
       NOMOTRANSVIRT = .FALSE.
       call LSTIMER('FULLRIMP2 F12:CalphaRcabsMO',TS2,TE2,DECinfo%output,ForcePrint)
       ABdecompCreateR = .FALSE.
       
       !BuildCalphaRcabsMO
       nsize = NBA*ncabsMO*nocc
       call mem_alloc(CalphaRcabsMO,nsize)
       !Transform Regular AO to MO index
       M = NBA       !Rows of Output Matrix  
       N = ncabsMO   !Columns of Output Matrix 
       K = ncabsAO   !summation dimension 
       do I=1,nocc
          offsetI = 1+(I-1)*NBA*ncabsAO
          offsetJ = 1+(I-1)*NBA*ncabsMO
          call DGEMM('N','N',M,N,K,1.0E0_realk,CalphaTmp2(offsetI),M,MyMolecule%CMO_CABS,&
               & K,0.0E0_realk,CalphaRcabsMO(offsetJ),M) 
       enddo
       
       !Build CalphaR
       nsize = NBA*nbasis*nocc
       call mem_alloc(CalphaTmp,nsize)
       call extractSub3dim(CalphaTmp2,nBA,ncabsAO,nocc,CalphaTmp,nBA,nbasis,nocc,1,NBA,1,nbasis,1,nocc)
       call mem_dealloc(CalphaTmp2)
       nsize = NBA*nocv*nocc
       call mem_alloc(CalphaR,nsize)
       !Transform Regular AO to MO index
       M = NBA    !Rows of Output Matrix  
       N = nocv   !Columns of Output Matrix 
       K = nbasis !summation dimension 
       do I=1,nocc
          offsetI = 1+(I-1)*NBA*nocv
          offsetJ = 1+(I-1)*NBA*nbasis
          call DGEMM('N','N',M,N,K,1.0E0_realk,CalphaTmp(offsetJ),M,Cfull,&
               & K,0.0E0_realk,CalphaR(offsetI),M) 
       enddo
       call mem_dealloc(CalphaTmp)

       !V3V4
       nsize = nBA*noccfull*nocc
       call mem_alloc(CalphaTmp,nsize)
       call extractSub3dim(CalphaR,nBA,nocv,nocc,CalphaTmp,nBA,noccfull,nocc,1,NBA,1,noccfull,1,nocc)
       nsize = nBA*noccfull*nocc
       call mem_alloc(CalphaTmp2,nsize)
       call extractSub3dim(CalphaG,nBA,nocv,nocc,CalphaTmp2,nBA,noccfull,nocc,1,NBA,1,noccfull,1,nocc)
       call F12RIUTILCoef1234(nBA,CalphaTmp,noccfull,nocc,CalphaRcabsMO,ncabsMO,nocc,&
            & CalphaTmp2,noccfull,nocc,CalphaGcabsMO,ncabsMO,nocc,EV3,EV4,0,0,wakeslaves,&
            & use_bg_buf,numnodesstd,nAuxMPI,mynum,KVAL,noccpair,doX3X4)
       EV3 = EV3/2.0E0_realk
       EV4 = EV4/2.0E0_realk
       call mem_dealloc(CalphaTmp)
       call mem_dealloc(CalphaTmp2)
       call mem_dealloc(CalphaRcabsMO)
       RestartBuffer(8) = EV3
       RestartBuffer(9) = EV4
       ComputeTerm(8) = .FALSE.
       ComputeTerm(9) = .FALSE.
       call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
       call LSTIMER('FULLRIMP2 F12:EV3V4',TS2,TE2,DECinfo%output,ForcePrint)
    ELSE
       IF(BuildCalphaR)THEN
          intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
          intspec(2) = 'R' !Regular AO basis function on center 3
          intspec(3) = 'R' !Regular AO basis function on center 4
          intspec(4) = 'C' !The Coulomb Operator
          intspec(5) = 'C' !The Coulomb Operator
          !Unique: CalphaRcabsMO(NBA,ncabsMO,nocc) IF(.NOT.V3V4)
          call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,&
               & FORCEPRINTRI,wakeslaves,Cfull,nocv,Co,nocc,& 
               & mynum,numnodesstd,CalphaR,NBA,ABdecompR,ABdecompCreateR,&
               & intspec,use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
          call LSTIMER('FULLRIMP2 F12:CalphaR',TS2,TE2,DECinfo%output,ForcePrint)
          ABdecompCreateR = .FALSE.
       ENDIF
       if(master)then
          EV3 = RestartBuffer(8) 
          EV4 = RestartBuffer(9) 
       else
          EV3 = 0.0E0_realk
          EV4 = 0.0E0_realk
       endif
    ENDIF

#ifdef VAR_MPI
    lsmpibufferRIF12(8)=EV3      !we need to perform a MPI reduction at the end 
    lsmpibufferRIF12(9)=EV4      !we need to perform a MPI reduction at the end
#else
    IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(V3,RI) = ',EV3       
    IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(V4,RI) = ',EV4       
#endif


    if(.NOT. DoCCSD) then

       IF(ComputeTerm(10))THEN

          !==============================================================
          !=  C1 and C2:  Eq. A3 and A4 in JCP 144, 204112              =
          !=  This term is not needed for CCSD                          =
          !=  This term requires doubles amplitudes                     = 
          !=  This term assumes canonical orbitals
          !==============================================================
          ! Using Laplace transform this should be done like
          ! Caibj = (Gcibj*Fac + Gcjai*Fcb)*Taibj 
          !       = Gcibj*Fac*Taibj + Gcjai*Fcb*Taibj 
          !       = [Fac*(ci|G|alpha)](alpha|bj)*(ai|gmod|beta)(beta|gmod|bj)
          !       + second term     
          ! (beta|gmod|bj) is the modified laplace fitting coefficients
          ! For now do it stupidly 

          nsize = nBA*nocc*nvirt
          call mem_alloc(CalphaT, nsize)
          !CalphaT(NBA,nvirt,nocc)=CalphaGcabsMO(NBA,ncabsMO,nocc)*F(cabsMO,nvirt)
          m = NBA
          k = ncabsMO 
          n = nvirt           
          DO I=1,nocc
             OFFSETI=1+(I-1)*NBA*nvirt
             OFFSETJ=1+(I-1)*NBA*ncabsMO
             call dgemm('N','T',m,n,k,1.0E0_realk,CalphaGcabsMO(OFFSETJ),m,&
                  & Fac%elms,n,0.0E0_realk,CalphaT(OFFSETI),m)
          ENDDO
          call mem_dealloc(CalphaGcabsMO)
          nullify(CalphaGcabsMO)
          nsize = nBA*nvirt*nocc
          call mem_alloc(CalphaTmp,nsize)
          call extractSub3dim(CalphaR,nBA,nocv,nocc,CalphaTmp,nBA,nvirt,nocc,1,NBA,noccfull+1,nocv,1,nocc)
          nsize = nBA*nvirt*nocc
          call mem_alloc(CalphaTmp2,nsize)
          call extractSub3dim(CalphaG,nBA,nocv,nocc,CalphaTmp2,nBA,nvirt,nocc,1,NBA,noccfull+1,nocv,1,nocc)
          call F12RIUTIL_MP2F12_C1C2_canonical(offset,nBA,nocc,nvirt,CalphaTmp2,&
               & CalphaT,CalphaTmp,EC1C2,EpsOcc,EpsVirt,wakeslaves,&
               & use_bg_buf,numnodesstd,nAuxMPI,mynum,Kval,noccpair)
          call mem_dealloc(CalphaTmp2)
          call mem_dealloc(CalphaTmp)
          call mem_dealloc(CalphaT)
          RestartBuffer(10) = EC1C2
          ComputeTerm(10) = .FALSE.
          call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
          call LSTIMER('FULLRIMP2 F12:EC1C2',TS2,TE2,DECinfo%output,ForcePrint)
       ELSE
          if(master)then
             EC1C2 = RestartBuffer(10) 
          else
             EC1C2 = 0.0E0_realk
          endif
       ENDIF

#ifdef VAR_MPI
       lsmpibufferRIF12(10)=EC1C2      !we need to perform a MPI reduction at the end 
#else
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(C1C2,RI) = ', EC1C2
#endif

    else
       EC1C2 = 0.0E0_realk
    endif !if(.NOT. DECinfo%RIF12) then

    IF(BuildCalphaGcabsMO)THEN
       if(associated(CalphaGcabsMO)) then
          call mem_dealloc(CalphaGcabsMO)
       endif
    ENDIF

    IF(ComputeEps)THEN
       call mem_dealloc(EpsVirt) 
       call mem_dealloc(EpsOcc)      
    ENDIF

    IF(computeTerm(6))THEN
       !==============================================================
       !=  V2:  Eq. 36 in JCP 144, 204112                            =
       !==============================================================
       do1122 = .TRUE. 
       call F12RIUTILCoef1112(nBA,CalphaR,nocv,nocc,CalphaG,nocv,nocc,&
            & EV2,0,0,wakeslaves,use_bg_buf,numnodesstd,nAuxMPI,mynum,KVAL,&
            & noccpair,do1122,doX2)
       do1122 = .FALSE. 
       RestartBuffer(6) = EV2
       ComputeTerm(6) = .FALSE.
       call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
       call LSTIMER('FULLRIMP2 F12:V2',TS2,TE2,DECinfo%output,ForcePrint)
    ELSE
       if(master)then
          EV2 = RestartBuffer(6) 
       else
          EV2 = 0.0E0_realk
       endif
    ENDIF

#ifdef VAR_MPI 
    lsmpibufferRIF12(6)=EV2      !we need to perform a MPI reduction at the end 
#else
    IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(V2,RI) = ',EV2       
#endif

    IF(computeTerm(7))THEN
       !==============================================================
       !=  X2:  Eq. A13 in JCP 144, 204112                           =
       !==============================================================
       nsize = NBA*nocv*nocc
       call mem_alloc(CalphaT,nsize)               ! G_qj = C_qk B_kj 
       !CalphaT(NBA,nocv,nocc) = CalphaG(NBA,nocv,nocc)*F(nocc,nocc)
       M = nocv*NBA         !rows of Output Matrix
       K = nocc             !summation dimension
       N = nocc             !columns of Output Matrix
       call dgemm('N','N',M,N,K,1.0E0_realk,CalphaG,M,Fkj,K,0.0E0_realk,CalphaT,M)
       doX2=.TRUE.
       call F12RIUTILCoef1112(nBA,CalphaG,nocv,nocc,CalphaT,nocv,nocc,&
            & EX2,0,0,wakeslaves,use_bg_buf,numnodesstd,nAuxMPI,mynum,KVAL,noccpair,do1122,doX2)
       doX2=.FALSE.     
       call mem_dealloc(CalphaT)
       RestartBuffer(7) = EX2
       ComputeTerm(7) = .FALSE.
       call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
       call LSTIMER('FULLRIMP2 F12:X2',TS2,TE2,DECinfo%output,ForcePrint)
    ELSE
       if(master)then
          EX2 = RestartBuffer(7) 
       else
          EX2 = 0.0E0_realk
       endif
    ENDIF

#ifdef VAR_MPI 
    lsmpibufferRIF12(7)=EX2      !we need to perform a MPI reduction at the end    
#else
    IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(X2,RI) = ',EX2       
#endif

    IF(ComputeTerm(15))THEN

       !==============================================================
       !=  B6:  Eq. A29 in JCP 144, 204112                           =
       !==============================================================

       nsize = nBA*nocc*nocv
       call mem_alloc(CalphaT,nsize)
       m =  nBA
       k =  nocv
       n =  nocv
       !CalphaT(NBA,nocv,nocc) = CalphaG(NBA,nocv,nocc)*Fpp(nocv,nocv)
       do i=1,nocc
          j=1+(i-1)*NBA*nocv
          call dgemm('N','N',m,n,k,1.0E0_realk,CalphaG(j),m,Fpp%elms,k,0.0E0_realk,CalphaT(j),m)
       enddo
       call F12RIUTILCoef1112(nBA,CalphaG,nocv,nocc,CalphaT,nocv,nocc,&
            & EB6,noccfull,0,wakeslaves,use_bg_buf,numnodesstd,nAuxMPI,mynum,KVAL,noccpair,do1122,doX2)
       EB6 = -1.0E0_realk*EB6
       RestartBuffer(15) = EB6
       ComputeTerm(15) = .FALSE.
       call mem_dealloc(CalphaT)
       call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
       call LSTIMER('FULLRIMP2 F12:B6',TS2,TE2,DECinfo%output,ForcePrint)
    ELSE
       if(master)then
          EB6 = RestartBuffer(15) 
       else
          EB6 = 0.0E0_realk
       endif
    ENDIF

#ifdef VAR_MPI 
    lsmpibufferRIF12(15)=EB6      !we need to perform a MPI reduction at the end 
#else
    IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B6,RI) = ',EB6
#endif

    IF(BuildCalphaG)THEN
       call mem_dealloc(CalphaG)
    ENDIF

    IF(DECinfo%NaturalLinearScalingF12TermsB1)THEN
       !This energy contribution have already been calculated so we extract the information 
       EB1 = MyMolecule%EF12NLSB1
#ifdef VAR_MPI 
       IF(master)THEN
          lsmpibufferRIF12(1)=EB1
       ENDIF
#else
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B1,LS) = ',EB1
#endif         
    ELSE
       IF(ComputeTerm(1))THEN

          !==============================================================
          !=  B1: Eq. A24 in JCP 144 204112
          !==============================================================

          !Calculate the Fitting Coefficients (alpha|[[T,g],g]|ij) 
          intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
          intspec(2) = 'R' !Regular AO basis function on center 3
          intspec(3) = 'R' !Regular AO basis function on center 4
          intspec(4) = 'D' !The double commutator [[T,g],g] 
          intspec(5) = 'C' !The metric operator = Regular Coulomb operator 1/r12
          !Build the R coefficient of Eq. 90 of J Comput Chem 32: 2492–2513, 2011
          !Unique: CalphaD(NBA,nocc,nocc)
          call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,&
               & FORCEPRINTRI,wakeslaves,Co,nocc,Co,nocc,&
               & mynum,numnodesstd,CalphaD,NBA,ABdecompR,ABdecompCreateR,&
               & intspec,use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
          call LSTIMER('FULLRIMP2 F12:CalphaD',TS2,TE2,DECinfo%output,ForcePrint)
          ABdecompCreateR=.FALSE.

          !Build the U matrix in Eq. 88 of J Comput Chem 32: 2492–2513, 2011
          call mem_alloc(Umat,nAux,nAux)
          !perform this suborutine on the GPU (Async)
          call Build_RobustERImatU(mylsitem,master,nAux,LUPRI,&
               & FORCEPRINTRI,wakeslaves,mynum,numnodesstd,ABdecompR,'D',Umat)

          !Build the R tilde coefficient of Eq. 89 of J Comput Chem 32: 2492–2513, 2011
          nsize = nBA*nocc*nocc
          call mem_alloc(CalphaTmp,nsize)
          !CalphaTmp(NBA,nocc,nocc) = CalphaR(NBA,ncore+1:noccfull,nocc)
          call extractSub3dim(CalphaR,nBA,nocv,nocc,CalphaTmp,nBA,nocc,nocc,1,NBA,offset+1,offset+nocc,1,nocc)
#ifdef VAR_MPI
          !Build the R tilde coefficient of Eq. 89 of J Comput Chem 32: 2492–2513, 2011
          call BuildF12RtildeCoef(Umat,nAux,CalphaTmp,NBA,nocc*nocc,CalphaD,wakeslaves,&
               & TensorTiling3C,numnodesstd,mynum,numnodes,nAuxMPI,use_bg_buf)
#else
          !CalphaD(NBA,nocc,nocc) = -0.5*Umat(NBA,NBA)*CalphaTmp(NBA,nocc,nocc)+CalphaD(NBA,nocc,nocc)
          M = NBA          !rows of Output Matrix
          K = NBA          !summation dimension
          N = nocc*nocc    !columns of Output Matrix
          call dgemm('N','N',M,N,K,1.0E0_realk,Umat,M,CalphaTmp,K,-0.5E0_realk,CalphaD,M)
#endif
          call mem_dealloc(Umat)         
          !CalphaD is now the R tilde coefficient of Eq. 89 of J Comput Chem 32: 2492–2513, 2011
          call F12RIUTILSingle2(NBA,nocc,nocc,CalphaD,CalphaTmp,Kval,noccpair,EJ,EK)
          call mem_dealloc(CalphaTmp)
          call mem_dealloc(CalphaD)
          EB1 = (7.0E0_realk/32.0E0_realk)*EJ + (1.0E0_realk/32.0E0_realk)*EK

          RestartBuffer(1) = EB1
          ComputeTerm(1) = .FALSE.
          call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
          call LSTIMER('FULLRIMP2 F12:B1',TS2,TE2,DECinfo%output,ForcePrint)
       ELSE
          if(master)then
             EB1 = RestartBuffer(1) 
          else
             EB1 = 0.0E0_realk
          endif
       ENDIF
#ifdef VAR_MPI 
       lsmpibufferRIF12(1)=EB1       !we need to perform a MPI reduction at the end 
#else
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B1,RI) = ', EB1
#endif   
    ENDIF

    IF(BuildCalphaR)THEN
       call mem_dealloc(CalphaR)
    ENDIF

    call mem_dealloc(Fkj)

    IF(DoCCSD)THEN

       !===========================================================================================!
       !=                                                                                         =! 
       !=  Add non iterative CCSD F12 correction contributions                                    =! 
       !=                                                                                         =! 
       !=  Require: singles and doubles amplitudes Tai,Taibj 
       !=                                                                                         =! 
       !===========================================================================================

       !#ifdef VAR_MPI
       !    call ls_mpibcast(ccsd_Tai  ,nvirt,nocc,infpar%master,infpar%lg_comm)
       !    call ls_mpibcast(ccsd_Taibj,nvirt,nocc,nvirt,nocc,infpar%master,infpar%lg_comm)
       !#endif
       BuildCalphaF = ComputeTerm(21).OR.ComputeTerm(26)

       IF(BuildCalphaF)THEN
          intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
          intspec(2) = 'R' !Regular AO basis function on center 3
          intspec(3) = 'R' !Regular AO basis function on center 4
          intspec(4) = 'F' !The Gaussian geminal divided by the Coulomb op g/r12 (GGemCouOperator)
          intspec(5) = 'F' !The Gaussian geminal divided by the Coulomb op g/r12 (GGemCouOperator)
          !CCSDF12 FittingCoef (D|F|RR) CalphaF
          call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,FORCEPRINTRI, &
               & wakeslaves,Co,nocc,Cfull,nocv,mynum,numnodesstd,CalphaF,NBA,ABdecompF,&
               & ABdecompCreateF,intspec,use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
          call LSTIMER('FULLRIMP2 F12:CalphaFccsd',TS2,TE2,DECinfo%output,ForcePrint)
          ABdecompCreateF = .FALSE.
       ENDIF

       IF(ComputeTerm(21))THEN
          !==============================================================
          != Term v1a: Vij^ab_v1a = Fijab                               =
          !==============================================================
          
          !N^5 scaling term
          call F12RIUTIL_CCSDF12_V1a(NBA,nocc,nvirt,nocv,noccfull,CalphaF,ccsd_Taibj,&
               & EV1a,Kval,noccpair)
          RestartBuffer(21) = EV1a
          ComputeTerm(21) = .FALSE.
          call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
          call LSTIMER('FULL RI CCSD(2)_/F12 V1a:',TS2,TE2,DECinfo%output,ForcePrint)
       ELSE
          if(master)then
             EV1a = RestartBuffer(21) 
          else
             EV1a = 0.0E0_realk
          endif
       ENDIF

#ifdef VAR_MPI 
       lsmpibufferRIF12(21)= EV1a       !we need to perform a MPI reduction at the end 
#else       
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV1a      = ', EV1a
#endif   

       IF(ComputeTerm(26))THEN
          !==============================================================
          != Term v1b: Vij^ia_1b = Fijia                                =
          !==============================================================
          !N^4 scaling nocc*nocc*nvirt*naux
          call F12RIUTIL_CCSDF12_V1b(nBA,offset,nocc,nvirt,nocv,noccfull,CalphaF,&
            & ccsd_Tai,EV1b)
          RestartBuffer(26) = EV1b
          ComputeTerm(26) = .FALSE.
          call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
          call LSTIMER('FULL RI CCSD(2)_/F12 V1b:',TS2,TE2,DECinfo%output,ForcePrint)
       ELSE
          if(master)then
             EV1b = RestartBuffer(26) 
          else
             EV1b = 0.0E0_realk
          endif
       ENDIF
#ifdef VAR_MPI 
       lsmpibufferRIF12(26)=EV1b
#else
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV1b      = ', EV1b
#endif         

       IF(BuildCalphaF)THEN
          call mem_dealloc(CalphaF)
       ENDIF

       BuildCalphaR = .FALSE.
       IF(ComputeTerm(22))BuildCalphaR = .TRUE.

       BuildCalphaG = .FALSE.
       IF(ComputeTerm(22))BuildCalphaG = .TRUE.

       IF(BuildCalphaR)THEN
          !==============================================================
          != Term v2a: Vij^ab_v2a = Gijpq * Rpqab  G = r12^-1,  R = f12 =
          !==============================================================
          intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
          intspec(2) = 'R' !Regular AO basis function on center 3
          intspec(3) = 'R' !Regular AO basis function on center 4
          intspec(4) = 'C' !Regular Coulomb operator 1/r12
          intspec(5) = 'C' !The metric operator = Regular Coulomb operator 1/r12
          !Build the G coefficient of Eq. 90 of J Comput Chem 32: 2492–2513, 2011
          !CCSDF12 FittingCoef (D|C|RR) CalphaR
          call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,&
               & FORCEPRINTRI,wakeslaves,Cfull,nocv,Cfull,nocv,&
               & mynum,numnodesstd,CalphaR,NBA,ABdecompR,ABdecompCreateR,&
               & intspec,use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
          call LSTIMER('FULLRIMP2 F12:CalphaRccsd',TS2,TE2,DECinfo%output,ForcePrint)
          ABdecompCreateR = .FALSE.
       ENDIF
       
       IF(BuildCalphaG)THEN
          intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
          intspec(2) = 'R' !Regular AO basis function on center 3
          intspec(3) = 'R' !Regular AO basis function on center 4
          intspec(4) = 'G' !The Gaussian geminal operator g
          intspec(5) = 'G' !The Gaussian geminal operator g
          !CCSDF12 FittingCoef (D|G|RR) CalphaG
          call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,&
               & FORCEPRINTRI,wakeslaves,Co,nocc,Cfull,nocv,&
               & mynum,numnodesstd,CalphaG,NBA,ABdecompG,ABdecompCreateG,&
               & intspec,use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
          call LSTIMER('FULLRIMP2 F12:CalphaGccsd',TS2,TE2,DECinfo%output,ForcePrint)
          ABdecompCreateG = .FALSE.
       ENDIF

       IF(ComputeTerm(22))THEN
          !N^6 scaling nocc*nocc*nvirt*nvirt*nocv*nocv
          ![CalphaR(alpha,p,a)*CalphaR(alpha,q,b)]*[CalphaG(beta,i,p)*CalphaG(beta,j,q)] &
          ! &*Taibj(a,i,b,j)
          !Rpq can be made using DGEMM is extract CalphaR(NBA,nocv,nvirt) -no because nvirt last dim 
          !nocv*nocv*nvirt*nvirt*nocc*nocc
          call F12RIUTIL_CCSDF12_V2a(nBA,nocc,nvirt,nocv,noccfull, &
               & CalphaR,CalphaG,ccsd_Taibj,EV2a,wakeslaves,use_bg_buf,numnodesstd,&
               & nAuxMPI,mynum,Kval,noccpair)
          RestartBuffer(22) = EV2a
          ComputeTerm(22) = .FALSE.
          call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
          call LSTIMER('FULL RI CCSD(2)_/F12 V2a:',TS2,TE2,DECinfo%output,ForcePrint)
       ELSE
          if(master)then
             EV2a = RestartBuffer(22) 
          else
             EV2a = 0.0E0_realk
          endif
       ENDIF
#ifdef VAR_MPI
       lsmpibufferRIF12(22)=EV2a      !we need to perform a MPI reduction at the end 
#else
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV2a      = ', EV2a
#endif     

       IF(ComputeTerm(27))THEN
          !==============================================================
          != Term v2b: Vij^ia_2b = Fijia                                =
          !==============================================================
          ![CalphaR(alpha,i,p)*CalphaR(alpha,a,q)]*[CalphaG(beta,i,p)*CalphaG(beta,j,q)]*Tai(a,j)
          !Fixme try
          ![CalphaR(alpha,i,p)*[CalphaR(alpha,a,q)*Tai(a,j)]]*[CalphaG(beta,i,p)*CalphaG(beta,j,q)]
          !call 1233
          !N^5 scaling - optimize
          call F12RIUTIL_CCSDF12_V2b(NBA,offset,nocc,nvirt,nocv,noccfull,CalphaR,&
               & CalphaG,ccsd_Tai,EV2b,wakeslaves,use_bg_buf,numnodesstd,&
               & nAuxMPI,mynum) 
          RestartBuffer(27) = EV2b
          ComputeTerm(27) = .FALSE.
          call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
          call LSTIMER('FULLRICCSD(2)_/F12 V2b:',TS2,TE2,DECinfo%output,ForcePrint)
       ELSE
          if(master)then
             EV2b = RestartBuffer(27) 
          else
             EV2b = 0.0E0_realk
          endif
       ENDIF
#ifdef VAR_MPI
       lsmpibufferRIF12(27)=EV2b      !we need to perform a MPI reduction at the end 
#else
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV2b      = ', EV2b
#endif

       BuildCalphaRcabsMO = .FALSE.
       IF(ComputeTerm(23).OR.ComputeTerm(24))BuildCalphaRcabsMO = .TRUE.

       BuildCalphaGcabsMO = .FALSE.
       IF(ComputeTerm(23).OR.ComputeTerm(24))BuildCalphaGcabsMO = .TRUE.

       IF(BuildCalphaRcabsMO)THEN
          intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
          intspec(2) = 'R' !Regular AO basis function on center 3
          intspec(3) = 'C' !CABS AO basis function on center 4
          intspec(4) = 'C' !The Coulomb Operator
          intspec(5) = 'C' !The Coulomb Operator
          !CCSDF12 FittingCoef (D|C|RC) CalphaRcabsMO
          call Build_CalphaMO2(mylsitem,master,nbasis,ncabsAO,nAux,LUPRI,&
               & FORCEPRINTRI,wakeslaves,Cfull,nocv,MyMolecule%CMO_CABS,ncabsMO,&
               & mynum,numnodesstd,CalphaRcabsMO,NBA,ABdecompR,ABdecompCreateR,&
               & intspec,use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
          call LSTIMER('FULLRIMP2 F12:CalphaRcabsMOccsd',TS2,TE2,DECinfo%output,ForcePrint)
          ABdecompCreateR = .FALSE.
       ENDIF
       
       IF(BuildCalphaGcabsMO)THEN
          intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
          intspec(2) = 'R' !Regular AO basis function on center 3
          intspec(3) = 'C' !CABS AO basis function on center 4
          intspec(4) = 'G' !The Gaussian geminal operator g
          intspec(5) = 'G' !The Gaussian geminal operator g
          !CCSDF12 FittingCoef (D|G|RC) CalphaGcabsMO
          call Build_CalphaMO2(mylsitem,master,nbasis,ncabsAO,nAux,LUPRI,&
               & FORCEPRINTRI,wakeslaves,Co,nocc,MyMolecule%CMO_CABS,ncabsMO,& 
               & mynum,numnodesstd,CalphaGcabsMO,NBA,ABdecompG,ABdecompCreateG,&
               & intspec,use_bg_buf,TensorTiling3C,NOMOTRANSVIRT)
          call LSTIMER('FULLRIMP2 F12:CalphaGcabsMOccsd',TS2,TE2,DECinfo%output,ForcePrint)
          ABdecompCreateG = .FALSE.
       ENDIF

       IF(ComputeTerm(23).OR.ComputeTerm(24))THEN
          !==============================================================
          != Term v3a+v4a: Vij^ab_v3av4a = Gijmc * Rmcab                =
          !==============================================================
          
          !N^6 Scaling ncabsMO*nvirt*nvirt*nocc*nocc*noccfull
          !The Lcm can be made using DGEMM if 
          !extract CalphaR(NBA,nvirt,noccfull) and CalphaRcabs(NBA,nvirt,ncabsMO)
          call F12RIUTIL_CCSDF12_V3aV4a(nBA,nocc,nvirt,nocv,noccfull,ncabsMO,&
               & CalphaRcabsMO,CalphaGcabsMO,CalphaR,CalphaG,ccsd_Taibj,EV3a,EV4a,&
               & wakeslaves,use_bg_buf,numnodesstd,nAuxMPI,mynum,Kval,noccpair)
          RestartBuffer(23) = EV3a
          RestartBuffer(24) = EV4a
          ComputeTerm(23) = .FALSE.
          ComputeTerm(24) = .FALSE.
          call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
          call LSTIMER('FULLRICCSD(2)_/F12 V3aV4a:',TS2,TE2,DECinfo%output,ForcePrint)
       ELSE
          if(master)then
             EV3a = RestartBuffer(23) 
             EV4a = RestartBuffer(24) 
          else
             EV3a = 0.0E0_realk
             EV4a = 0.0E0_realk
          endif
       ENDIF
#ifdef VAR_MPI  
       lsmpibufferRIF12(23)=EV3a      !we need to perform a MPI reduction at the end 
       lsmpibufferRIF12(24)=EV4a      !we need to perform a MPI reduction at the end 
#else
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV3a      = ', EV3a
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV4a      = ', EV4a
#endif

       IF(ComputeTerm(28).OR.ComputeTerm(29))THEN
          !==============================================================
          != Term v3b+v4b: Vij^ia_v3b = Gijmc * Rmcia                   =
          !==============================================================
          call F12RIUTIL_CCSDF12_V3bV4b(nBA,offset,nocc,nvirt,nocv,noccfull,ncabsMO,&
               & CalphaRcabsMO,CalphaGcabsMO,CalphaR,CalphaG,ccsd_Tai,EV3b,EV4b,&
               & wakeslaves,use_bg_buf,numnodesstd,nAuxMPI,mynum,Kval,noccpair)
          RestartBuffer(28) = EV3b
          RestartBuffer(29) = EV4b
          ComputeTerm(28) = .FALSE.
          ComputeTerm(29) = .FALSE.
          call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
          call LSTIMER('FULL RI CCSD(2)_/F12 V3bV4b:',TS2,TE2,DECinfo%output,ForcePrint)
       ELSE
          if(master)then
             EV3b = RestartBuffer(28) 
             EV4b = RestartBuffer(29) 
          else
             EV3b = 0.0E0_realk
             EV4b = 0.0E0_realk
          endif
       ENDIF
#ifdef VAR_MPI 
       lsmpibufferRIF12(28)=EV3b      !we need to perform a MPI reduction at the end 
       lsmpibufferRIF12(29)=EV4b      !we need to perform a MPI reduction at the end 
#else
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV3b      = ', EV3b
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV4b      = ', EV4b
#endif

       IF(BuildCalphaRcabsMO)call mem_dealloc(CalphaRcabsMO)
       IF(BuildCalphaR)call mem_dealloc(CalphaR)

       IF(ComputeTerm(25))THEN   
          !==============================================================
          != Term C-term: Cij^ab = Xijab + Xjiba                        =
          !==============================================================
          m = NBA*nocc       
          k = ncabsMO         ! T_ia = A_ic F_ac^T
          n = nvirt           
          nsize = nBA*nocc*nvirt
          call mem_alloc(CalphaT, nsize)
          call dgemm('N','T',m,n,k,1.0E0_realk,CalphaGcabsMO,m,Fac%elms,n,0.0E0_realk,CalphaT,m)
          call mem_dealloc(CalphaGcabsMO)
          nullify(CalphaGcabsMO)
          !N^5 scaling
          call F12RIUTIL_CCSDF12_C1aC2a(nBA,nocc,nvirt,nocv,noccfull &
               & ,CalphaG,CalphaT,ccsd_Taibj,ECijab,Kval,noccpair)       
          RestartBuffer(25) = ECijab
          ComputeTerm(25) = .FALSE.
          call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
          call LSTIMER('FULL RI CCSD(2)_/F12 Cijab:',TS2,TE2,DECinfo%output,ForcePrint)
          call mem_dealloc(CalphaT)
       ELSE
          if(master)then
             ECijab = RestartBuffer(25)
          else
             ECijab = 0.0E0_realk
          endif
       ENDIF
#ifdef VAR_MPI 
       lsmpibufferRIF12(25)=ECijab
#else
       IF(DoPrint)WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: ECijab    = ', ECijab
#endif 
       IF(BuildCalphaGcabsMO)THEN
          IF(associated(CalphaGcabsMO)) call mem_dealloc(CalphaGcabsMO)
       ENDIF
       IF(BuildCalphaG)call mem_dealloc(CalphaG)
    ENDIF

#ifdef VAR_MPI
    nbuf1 = nTerms

    CALL lsmpi_reduction(lsmpibufferRIF12,nbuf1,infpar%master,infpar%lg_comm)
    EB1=lsmpibufferRIF12(1)
    EV1=lsmpibufferRIF12(2)
    EX1=lsmpibufferRIF12(3)
    EB2=lsmpibufferRIF12(4)
    EB3=lsmpibufferRIF12(5)
    EV2=lsmpibufferRIF12(6)
    EX2=lsmpibufferRIF12(7)
    EV3=lsmpibufferRIF12(8)
    EV4=lsmpibufferRIF12(9)
    EC1C2=lsmpibufferRIF12(10)
    EX3=lsmpibufferRIF12(11)
    EX4=lsmpibufferRIF12(12)
    EB4=lsmpibufferRIF12(13)
    EB5=lsmpibufferRIF12(14)
    EB6=lsmpibufferRIF12(15)
    !for some reason missing 16
    EB7=lsmpibufferRIF12(17)
    EB8=lsmpibufferRIF12(18)
    EB9=lsmpibufferRIF12(19)

    E_21C=lsmpibufferRIF12(20)

    IF(DoCCSD)THEN
       EV1a=lsmpibufferRIF12(21)
       EV2a=lsmpibufferRIF12(22)
       EV3a=lsmpibufferRIF12(23)
       EV4a=lsmpibufferRIF12(24)
       ECijab=lsmpibufferRIF12(25) 
       EV1b=lsmpibufferRIF12(26)
       EV2b=lsmpibufferRIF12(27)
       EV3b=lsmpibufferRIF12(28)
       EV4b=lsmpibufferRIF12(29)
    ENDIF

#endif

    E_21 = EV1 + EV2 + EV3 + EV4
    E_22 = EX1 + EX2 + EX3 + EX4 
    E_23 = EB1 + EB2 + EB3 + EB4 + EB5 + EB6 + EB7 + EB8 + EB9
    !The MP2F12_geminal energy is defined as all V,B and X terms 
    E_MP2F12_geminal = E_21 + E_22 + E_23

    IF(DoCCSD)THEN
       EVa = EV1a + EV2a + EV3a + EV4a 
       EVb = EV1b + EV2b + EV3b + EV4b
       EVc = EVb
       E_CCSDF12 = EVa + EVb + EVc + ECijab
       F12_correction = E_MP2F12_geminal + E_CCSDF12
    ELSE
       E_CCSDF12 = 0.0E0_realk
       F12_correction = E_MP2F12_geminal + E_21C + EC1C2 + E_CCSDF12
    ENDIF

#ifdef VAR_MPI
    IF(master.AND.DoPrint)THEN
       IF(DECinfo%NaturalLinearScalingF12TermsV1)THEN
          WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(V1,LS)   = ', EV1
       ELSE
          WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(V1,RI)   = ', EV1
       ENDIF
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B2,RI)   = ', EB2
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B3,RI)   = ', EB3
       IF(DECinfo%NaturalLinearScalingF12TermsX1)THEN
          WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(X1,LS)   = ', EX1
       ELSE
          WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(X1,RI)   = ', EX1
       ENDIF
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B4,RI)   = ', EB4
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B5,RI)   = ', EB5
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B8,RI)   = ', EB8
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B7,RI)   = ', EB7
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(X3,RI)   = ', EX3
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(X4,RI)   = ', EX4
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B9,RI)   = ', EB9
       IF(DECinfo%F12Ccoupling)THEN 
          WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(CC,RI) = ', E_21C 
       ENDIF
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(V3,RI)   = ', EV3
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(V4,RI)   = ', EV4
       IF(.NOT.DoCCSD)THEN
          WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(C1C2,RI) = ', EC1C2
       ENDIF
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(V2,RI)   = ', EV2
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(X2,RI)   = ', EX2
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B6,RI)   = ', EB6
       IF(DECinfo%NaturalLinearScalingF12TermsB1)THEN
          WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B1,LS)   = ', EB1
       ELSE
          WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RIMP2F12 Energy contribution: E(B1,RI)   = ', EB1
       ENDIF
    ENDIF
    IF(DoCCSD)THEN
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV1a      = ', EV1a
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV1b      = ', EV1b
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV2a      = ', EV2a
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV2a      = ', EV2b
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV3a      = ', EV3a
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV4a      = ', EV4a
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV3b      = ', EV3b
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: EV4b      = ', EV4b
       WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'RI CCSD(2)_/F12 Energy cont: ECijab    = ', ECijab
    ENDIF
#endif

    if(DECinfo%F12debug.AND.master) then
       write(DECinfo%output,'(1X,a)') '----------------------------------------'
       write(DECinfo%output,'(1X,a)') ' E21 V term                             '
       write(DECinfo%output,'(1X,a)') '----------------------------------------'
       if(DECinfo%F12Ccoupling) then
          write(DECinfo%output,'(1X,a,g25.16)') " E21_CC_term: ", E_21C
       endif
       write(DECinfo%output,'(1X,a,g25.16)') " E21_V_term1:    ", EV1
       write(DECinfo%output,'(1X,a,g25.16)') " E21_V_term2:    ", EV2
       write(DECinfo%output,'(1X,a,g25.16)') " E21_V_term3:    ", EV3
       write(DECinfo%output,'(1X,a,g25.16)') " E21_V_term4:    ", EV4
       write(DECinfo%output,'(1X,a,g25.16)') " E21_C1C2_term:  ", EC1C2
       write(DECinfo%output,'(1X,a)') '----------------------------------------'
       write(DECinfo%output,'(1X,a,g25.16)') " E21_Vsum:       ", E_21+EC1C2+E_21C   
       write(DECinfo%output,'(1X,a)') "----------------------------------------"
       write(DECinfo%output,'(1X,a)') " E_22 X term                            "
       write(DECinfo%output,'(1X,a)') "----------------------------------------"
       write(DECinfo%output,'(1X,a,g25.16)') " E22_X_term1:    ", EX1
       write(DECinfo%output,'(1X,a,g25.16)') " E22_X_term2:    ", EX2
       write(DECinfo%output,'(1X,a,g25.16)') " E22_X_term3:    ", EX3
       write(DECinfo%output,'(1X,a,g25.16)') " E22_X_term4:    ", EX4
       write(DECinfo%output,'(1X,a)') '----------------------------------------'
       write(DECinfo%output,'(1X,a,g25.16)') " E22_Xsum:       ", E_22      
       write(DECinfo%output,'(1X,a)') '----------------------------------------'
       write(DECinfo%output,*) ' E_22 B term                            '
       write(DECinfo%output,'(1X,a)') '----------------------------------------'
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term1:    ", EB1
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term2:    ", EB2   
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term3:    ", EB3  
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term4:    ", EB4   
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term5:    ", EB5   
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term6:    ", EB6   
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term7:    ", EB7  
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term8:    ", EB8  
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term9:    ", EB9   
       write(DECinfo%output,'(1X,a)') '----------------------------------------'
       write(DECinfo%output,'(1X,a,g25.16)') " E23_Bsum:       ", E_23
       if(DoCCSD)THEN
          write(DECinfo%output,'(1X,a)')'----------------------------------------'        
          write(DECinfo%output,'(1X,a)')' E21 CCSD Viajb-terms         ' 
          write(DECinfo%output,'(1X,a)')'----------------------------------------' 
          write(DECinfo%output,'(1X,a,g25.16)')' E21_Viajb_term1: ', EV1a
          write(DECinfo%output,'(1X,a,g25.16)')' E21_Viajb_term2: ', EV2a
          write(DECinfo%output,'(1X,a,g25.16)')' E21_Viajb_term3: ', EV3a
          write(DECinfo%output,'(1X,a,g25.16)')' E21_Viajb_term4: ', EV4a
          write(DECinfo%output,'(1X,a,g25.16)')' E21_Ciajb_term1: ', ECijab
          write(DECinfo%output,'(1X,a)')'----------------------------------------' 
          write(DECinfo%output,'(1X,a,g25.16)')' sum            : ', EV1a+EV2a+EV3a+EV4a+ECijab
          write(DECinfo%output,'(1X,a)')'----------------------------------------' 
          write(DECinfo%output,'(1X,a,g25.16)')' E21 CCSD Viija_terms '
          write(DECinfo%output,'(1X,a)')'----------------------------------------'
          write(DECinfo%output,'(1X,a,g25.16)')' E21_Viija_term1: ', EV1b 
          write(DECinfo%output,'(1X,a,g25.16)')' E21_Viija_term2: ', EV2b 
          write(DECinfo%output,'(1X,a,g25.16)')' E21_Viija_term3: ', EV3b 
          write(DECinfo%output,'(1X,a,g25.16)')' E21_Viija_term4: ', EV4b 
          write(DECinfo%output,'(1X,a)')'----------------------------------------'
          write(DECinfo%output,'(1X,a,g25.16)')' sum            : ', EV1b+EV2b+EV3b+EV4b 
          write(DECinfo%output,'(1X,a)')'----------------------------------------'
          write(DECinfo%output,'(1X,a,g25.16)')'  E21 CCSD Viajj_terms '
          write(DECinfo%output,'(1X,a)')'----------------------------------------'
          write(DECinfo%output,'(1X,a,g25.16)')'E21_Viajj_term1: ', EV1b
          write(DECinfo%output,'(1X,a,g25.16)')'E21_Viajj_term2: ', EV2b
          write(DECinfo%output,'(1X,a,g25.16)')'E21_Viajj_term3: ', EV4b
          write(DECinfo%output,'(1X,a,g25.16)')'E21_Viajj_term4: ', EV3b
          write(DECinfo%output,'(1X,a)')'----------------------------------------'
          write(DECinfo%output,'(1X,a,g25.16)')'sum            : ', EV1b + EV2b + EV3b + EV4b 
          write(DECinfo%output,'(1X,a)')'----------------------------------------'        
          write(DECinfo%output,'(1X,a,f20.10)') 'ECijab        : ', ECijab
          write(DECinfo%output,'(1X,a,g25.16)')'      CCSD(2)_F12 Correction  Summary   ' 
          write(DECinfo%output,'(1X,a)')'----------------------------------------' 
          write(DECinfo%output,'(1X,a,f20.10)') 'E_MP2-F12(geminal)    : ', E_MP2F12_geminal
          write(DECinfo%output,'(1X,a,f20.10)') 'Delta E_CCSD(2)_F12   : ', E_CCSDF12 
          write(DECinfo%output,'(1X,a,g25.16)')'----------------------------------------'
          write(DECinfo%output,'(1X,a,f20.10)') 'E_corr CCSDF12(2)_F12 : ', E_MP2F12_geminal + E_CCSDF12 
          write(DECinfo%output,'(1X,a,f20.10)') 'F12 corrected Energy  : ', corr_energy + E_MP2F12_geminal + E_CCSDF12 
          write(DECinfo%output,'(1X,a,g25.16)')'----------------------------------------'     
       endif
    endif

    if(master)then
       write(DECinfo%output,'(1X,a)') '----------------------------------------------------------------'
       IF(DoCCSD)THEN
          write(DECinfo%output,'(1X,a)') '  RICCSD-F12 ENERGY CONTRIBUTIONS                               '
       ELSE
          write(DECinfo%output,'(1X,a)') '  RIMP2-F12 ENERGY CONTRIBUTIONS                                '
       ENDIF
       write(DECinfo%output,'(1X,a)') '----------------------------------------------------------------'

       write(DECinfo%output,'(1X,a,f20.10)') ' CORRELATION ENERGY              = ', corr_energy
       write(DECinfo%output,'(1X,a,f20.10)') ' MP2-F12 GEMINAL CORRECTION      = ', E_MP2F12_geminal
       IF(DoCCSD)THEN
          write(DECinfo%output,'(1X,a,f20.10)') ' CCSD-F12 CORRECTION             = ', E_CCSDF12 
       ENDIF
       write(DECinfo%output,'(1X,a,f20.10)') ' TOTAL F12 CORRECTION            = ', F12_correction          
       write(DECinfo%output,'(1X,a,f20.10)') ' F12 CORRECTED ENERGY            = ', corr_energy + F12_correction
    endif
    f12_energy = F12_correction

    IF(use_bg_buf)THEN
       call mem_pseudo_dealloc(ABdecompR)
       call mem_pseudo_dealloc(ABdecompF)
       call mem_pseudo_dealloc(ABdecompX)
       call mem_pseudo_dealloc(ABdecompG)
    ELSE
       call mem_dealloc(ABdecompR)
       call mem_dealloc(ABdecompF)
       call mem_dealloc(ABdecompX)
       call mem_dealloc(ABdecompG)
    ENDIF

    !> Deallocate
    call mem_dealloc(nAuxMPI)
    call mem_dealloc(Cv)
    call mem_dealloc(Cfull) 
    call mem_dealloc(Co)
    call mem_dealloc(Kvalnoperm)
    call mem_dealloc(Kval)
    call free_F12_mixed_MO_Matrices(HJir,Krr,Frr,Fac,Fpp,Fii,Fmm,Frm,Fcp,Fic,Fcd)

    CALL LSTIMER('FULL F12 CONTRIBUTION',TS,TE,DECINFO%OUTPUT,FORCEPRINT)
  end subroutine full_ri_f12_contribution

  subroutine BuildFullKval(Kvalnoperm,nocc,Kval,noccpair)
    implicit none
    integer,intent(in) :: nocc
    integer,intent(inout) :: noccpair
    integer,pointer    :: Kval(:,:),Kvalnoperm(:,:)
    !
    integer ::i,j,ij
    !Kval without permutational symmetry
    call mem_alloc(Kvalnoperm,3,nocc*nocc)
    ij=0
    DO j=1,nocc
       DO i=1,nocc
          ij=ij+1
          Kvalnoperm(1,ij) = i 
          Kvalnoperm(2,ij) = j
          Kvalnoperm(3,ij) = 1.0E0_realk
       ENDDO
    ENDDO
    !Kval with permutational symmetry
    ij=0
    DO j=1,nocc
       ij=ij+1
       DO i=j+1,nocc
          ij=ij+1
       ENDDO
    ENDDO
    call mem_alloc(Kval,3,ij)
    ij=0
    DO j=1,nocc
       ij=ij+1
       Kval(1,ij) = j 
       Kval(2,ij) = j
       Kval(3,ij) = 1.0E0_realk
       DO i=j+1,nocc
          ij=ij+1
          Kval(1,ij) = i 
          Kval(2,ij) = j
          Kval(3,ij) = 2.0E0_realk
       ENDDO
    ENDDO
    noccpair=ij
  end subroutine BuildFullKval

  subroutine ReadFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,n,master)
    integer,intent(in) :: n
    logical,intent(inout) :: ComputeTerm(n),master
    real(realk),intent(inout) :: RestartBuffer(n)
    !local variables
    integer :: restart_lun,IntArray(n),n2,i
    logical :: file_exists
    ComputeTerm = .TRUE.
    RestartBuffer = 0.0E0_realk
    IF(DECinfo%DECrestart)THEN
       IF(master)THEN
          !Read from disk
          INQUIRE(FILE='FULLRIMP2F12.restart',EXIST=file_exists)
          IF(file_exists)THEN
             WRITE(DECinfo%output,*)'Restart of Full molecular RIMP2F12 calculation:'
             restart_lun = -1  !initialization
             call lsopen(restart_lun,'FULLRIMP2F12.restart','OLD','FORMATTED')
             rewind restart_lun
             read(restart_lun,'(I9)') n2
             if(n2.NE.n)then
                print*,'n=',n
                print*,'n2=',n2
                call lsquit('ReadFULLRIMP2F12RestartInfo Error',-1)
             endif
             DO I=1,n
                read(restart_lun,'(I9,F28.16)') IntArray(I), RestartBuffer(I)
             ENDDO
             call lsclose(restart_lun,'KEEP')
             DO I=1,n
                IF(IntArray(I).EQ.1)THEN 
                   ComputeTerm(I) = .TRUE.
                ELSE
                   ComputeTerm(I) = .FALSE.
                ENDIF
                WRITE(DECinfo%output,'(A,I2,A,L1,2X,F28.16)')'RestartBuffer(',I,')',&
                     & ComputeTerm(I),RestartBuffer(I)
             ENDDO
          ELSE
             WRITE(DECinfo%output,*)'No Restart File available for Full molecular RIMP2F12'
          ENDIF
       ENDIF
#ifdef VAR_MPI
       IF(master)THEN
          !Bcast ComputeTerm
          DO I=1,n
             IntArray(I)=0
             IF(ComputeTerm(I))IntArray(I)=1
          ENDDO
       ENDIF
       call ls_mpibcast(IntArray,n,infpar%master,infpar%lg_comm)
       IF(.NOT.master)THEN
          DO I=1,n
             IF(IntArray(I).EQ.1)THEN 
                ComputeTerm(I) = .TRUE.
             ELSE
                ComputeTerm(I) = .FALSE.
             ENDIF
          ENDDO
       ENDIF
#endif
       ComputeTerm(20)=DECinfo%F12Ccoupling
    ENDIF
  end subroutine ReadFULLRIMP2F12RestartInfo

  subroutine WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,n,master)
    integer :: n
    logical :: ComputeTerm(n),master
    real(realk) :: RestartBuffer(n)
    !local variables 
    integer :: I,LogToInt,restart_lun
    logical :: file_exists
#ifdef VAR_MPI
    CALL lsmpi_reduction(RestartBuffer,n,infpar%master,infpar%lg_comm)
#endif
    IF(master)THEN
       !Write to disk
       restart_lun = -1  !initialization
       call lsopen(restart_lun,'FULLRIMP2F12.restart','UNKNOWN','FORMATTED')
       rewind restart_lun
       write(restart_lun,'(I9)') n
       DO I=1,n
          LogToInt=0
          IF(ComputeTerm(I))LogToInt=1
          write(restart_lun,'(I9,F28.16)') LogToInt, RestartBuffer(I)
       ENDDO
       call lsclose(restart_lun,'KEEP')
    ENDIF
  end subroutine WriteFULLRIMP2F12RestartInfo
  
!!$  subroutine FullRIMP2F12_CcouplingEnergyCont(NBA,nocc,nvirt,nocv,Galpha,&
!!$       & Galpha2,E,EpsOcc,EpsVirt,offset)
!!$    implicit none
!!$    real(realk),intent(inout) :: E
!!$    integer,intent(in) :: NBA,nocc,nvirt,nocv,offset
!!$    real(realk),intent(in) :: Galpha(NBA,nocv,nocc),Galpha2(NBA,nvirt,nocc)
!!$    real(realk),intent(in) :: EpsOcc(nocc),EpsVirt(nvirt)
!!$    !local variables
!!$    integer :: A,B,J,I,ALPHA
!!$    real(realk) :: TMP,CtmpIAJB,CtmpIBJA,eps,T,T2
!!$    TMP = 0.0E0_realk
!!$    !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) PRIVATE(A,B,J,I,&
!!$    !$OMP ALPHA,CtmpIAJB,CtmpIBJA,eps,T,T2) SHARED(NBA,nocc,offset,nvirt,Galpha,Galpha2,&
!!$    !$OMP EpsOcc,EpsVirt) REDUCTION(+:TMP)
!!$    DO J=1,nocc
!!$       DO I=1,nocc
!!$          DO B=1,nvirt
!!$             DO A=1,nvirt
!!$                eps = EpsOcc(I) + EpsOcc(J) - EpsVirt(A) - EpsVirt(B)
!!$                T = 0.0E0_realk
!!$                DO ALPHA=1,NBA
!!$                   T = T  + (Galpha(ALPHA,offset+nocc+A,I)*Galpha2(ALPHA,B,J) & 
!!$                        & + Galpha(ALPHA,offset+nocc+B,J)*Galpha2(ALPHA,A,I))
!!$                ENDDO
!!$                T2 = T/eps
!!$                CtmpIAJB = 0.0E0_realk
!!$                DO ALPHA=1,NBA
!!$                   CtmpIAJB = CtmpIAJB + Galpha(ALPHA,offset+nocc+A,I)*Galpha2(ALPHA,B,J) &
!!$                        & + Galpha(ALPHA,offset+nocc+B,J)*Galpha2(ALPHA,A,I)
!!$                ENDDO
!!$                CtmpIBJA = 0.0E0_realk
!!$                DO ALPHA=1,NBA
!!$                   CtmpIBJA = CtmpIBJA + Galpha(ALPHA,offset+nocc+A,J)*Galpha2(ALPHA,B,I) & 
!!$                        & + Galpha(ALPHA,offset+nocc+B,I)*Galpha2(ALPHA,A,J)
!!$                ENDDO
!!$                TMP=TMP+(7.0E0_realk*T2*CtmpIAJB + 1.0E0_realk*T2*CtmpIBJA)
!!$             ENDDO
!!$          ENDDO
!!$       ENDDO
!!$    ENDDO
!!$    !$OMP END PARALLEL DO
!!$    E = TMP/32.0E0_realk
!!$  end subroutine FullRIMP2F12_CcouplingEnergyCont

!!$  subroutine FullRIMP2F12_CcouplingEnergyContMPI(NBA,nocc,nvirt,nocv,GalphaMPI,&
!!$       & Galpha2MPI,NBA2,Galpha,Galpha2,E,EpsOcc,EpsVirt,offset)
!!$    implicit none
!!$    real(realk),intent(inout) :: E
!!$    integer,intent(in) :: NBA,nocc,nvirt,nocv,NBA2,offset
!!$    real(realk),intent(in) :: GalphaMPI(NBA2,nocv,nocc),Galpha2MPI(NBA2,nvirt,nocc)
!!$    real(realk),intent(in) :: Galpha(NBA,nocv,nocc),Galpha2(NBA,nvirt,nocc)
!!$    real(realk),intent(in) :: EpsOcc(nocc),EpsVirt(nvirt)
!!$    !local variables
!!$    integer :: A,B,J,I,ALPHA
!!$    real(realk) :: TMP,CtmpIAJB,CtmpIBJA,eps,T,T2
!!$    TMP = 0.0E0_realk
!!$    !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) PRIVATE(A,B,J,I,ALPHA,&
!!$    !$OMP CtmpIAJB,CtmpIBJA,eps,T,T2) SHARED(NBA,nocc,nvirt,Galpha,Galpha2,&
!!$    !$OMP EpsOcc,EpsVirt,GalphaMPI,Galpha2MPI,NBA2,offset) REDUCTION(+:TMP)
!!$    DO B=1,nvirt
!!$     DO J=1,nocc
!!$      DO A=1,nvirt
!!$       DO I=1,nocc
!!$          eps = EpsOcc(I) + EpsOcc(J) - EpsVirt(A) - EpsVirt(B)
!!$          T = 0.0E0_realk
!!$          DO ALPHA=1,NBA2
!!$             T = T  + (GalphaMPI(ALPHA,offset+nocc+A,I)*Galpha2MPI(ALPHA,B,J) & 
!!$                & + GalphaMPI(ALPHA,offset+nocc+B,J)*Galpha2MPI(ALPHA,A,I))
!!$          ENDDO
!!$          T2 = T/eps
!!$          CtmpIAJB = 0.0E0_realk
!!$          DO ALPHA=1,NBA
!!$             CtmpIAJB = CtmpIAJB + Galpha(ALPHA,offset+nocc+A,I)*Galpha2(ALPHA,B,J) &
!!$                & + Galpha(ALPHA,offset+nocc+B,J)*Galpha2(ALPHA,A,I)
!!$          ENDDO
!!$          CtmpIBJA = 0.0E0_realk
!!$          DO ALPHA=1,NBA
!!$             CtmpIBJA = CtmpIBJA + Galpha(ALPHA,offset+nocc+A,J)*Galpha2(ALPHA,B,I) &
!!$                & + Galpha(ALPHA,offset+nocc+B,I)*Galpha2(ALPHA,A,J)
!!$          ENDDO
!!$          TMP=TMP+(7.0E0_realk*T2*CtmpIAJB + 1.0E0_realk*T2*CtmpIBJA)
!!$       ENDDO
!!$      ENDDO
!!$     ENDDO
!!$    ENDDO
!!$    !$OMP END PARALLEL DO
!!$    E = TMP/32.0E0_realk
!!$  end subroutine FullRIMP2F12_CcouplingEnergyContMPI

  subroutine lsmpi_matrix_bufcopy(Xmat,master)
    implicit none
    type(matrix) :: Xmat
    logical,intent(in) :: master
#ifdef VAR_MPI
    integer :: nrow,ncol
    real(realk),pointer :: Xfull(:,:)
    IF(master)THEN
       nrow = Xmat%nrow
       ncol = Xmat%ncol
       call mem_alloc(Xfull,nrow,ncol)
       call mat_to_full(Xmat,1.0E0_realk,Xfull)
       CALL ls_mpi_buffer(nrow,infpar%master)
       CALL ls_mpi_buffer(ncol,infpar%master)
       CALL ls_mpi_buffer(Xfull,nrow,ncol,infpar%master)
    ELSE
       CALL ls_mpi_buffer(nrow,infpar%master)
       CALL ls_mpi_buffer(ncol,infpar%master)
       call mat_init(Xmat,nrow,ncol)
       call mem_alloc(Xfull,nrow,ncol)
       CALL ls_mpi_buffer(Xfull,nrow,ncol,infpar%master)           
       call mat_set_from_full(Xfull,1.0E0_realk,Xmat)           
    ENDIF
    call mem_dealloc(Xfull)
#endif
  end subroutine lsmpi_matrix_bufcopy

  !> \brief Calculate F12 terms that are naturally linear scaling
  !> \author Thomas Kjaergaard
  !> \date 2015
  subroutine NaturalLinearScalingF12Terms(MyMolecule,MyLsitem,Dmat)
    implicit none
    !> Full molecule info
    type(fullmolecule), intent(inout) :: MyMolecule 
    !> Lsitem structure
    type(lsitem), intent(inout) :: mylsitem
    !> HF density matrix
    type(matrix),intent(in) :: Dmat
    !local variables
    integer :: noccfull,nbasis,ncabsAO,nocc,nvirt,funit
    real(realk) :: TS2,TE2,Econt(1),CoulombF12V1,ExchangeF12V1,EV1
    real(realk) :: EB1,CoulombF12B1,ExchangeF12B1,EX1
    real(realk) :: CoulombF12X1,ExchangeF12X1
    real(realk),pointer :: oofock(:,:)
    type(matrix) :: Ftmp(1),Fcc,Fii
    logical :: file_exist
    EV1 = 0.0E0_realk
    EB1 = 0.0E0_realk
    EX1 = 0.0E0_realk
    
    call LSTIMER('START ',TS2,TE2,DECinfo%output)
    IF(.NOT.MyMolecule%EF12NLSV1Done)THEN
       IF(DECinfo%NaturalLinearScalingF12TermsV1)THEN
          
          Econt(1) = 0.0E0_realk
          call II_get_CoulombEcont(DECinfo%output,DECinfo%output,mylsitem%setting,&
               & [Dmat],Econt,1,GGemCouOperator)
          CoulombF12V1 = Econt(1) 
          Econt(1) = 0.0E0_realk
          call II_get_exchangeEcont(DECinfo%output,DECinfo%output,mylsitem%setting,&
               & [Dmat],Econt,1,GGemCouOperator)
          ExchangeF12V1 = Econt(1)       
          EV1 = -0.25E0_realk*((5.0E0_realk/2.0E0_realk)*CoulombF12V1+ExchangeF12V1)
          WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'NLSF12 Energy contribution: E(V1,LS) = ',EV1       
          !Write the EF12singles to restart file
          inquire(file='F12MAT.restart',exist=file_exist)
          IF(file_exist)THEN
             call lsopen(funit,'F12MAT.restart','OLD','UNFORMATTED',POSIN='APPEND')
             WRITE(funit) EV1
             call lsclose(funit,'KEEP')
          ENDIF
       ENDIF
       MyMolecule%EF12NLSV1 = EV1
    ENDIF

    IF(.NOT.MyMolecule%EF12NLSX1Done)THEN
       !Note X1 can be done in a linear scaling
       !Ftmp(mu,nu) = sum_i( C(mu,i)*F(i,i)*C(nu,i)) 
       !giving Ecoulomb = sum_mu,nu,rho,sigma Ftmp(mu,nu) (mu nu|rho sigma) D(rho,sigma)
       !                + sum_mu,nu,rho,sigma D(mu,nu) (mu nu|rho sigma) Ftmp(rho,sigma)
       IF(DECinfo%NaturalLinearScalingF12TermsX1)THEN
          !The double commutator [[T,g],g] term
          nocc  = tensor_get_dims_idx(MyMolecule%Co,2)
          nvirt = tensor_get_dims_idx(MyMolecule%Cv,2)
          noccfull = tensor_get_dims_idx(MyMolecule%Co,2)
          nbasis = Dmat%nrow
          
          call mem_alloc(oofock,noccfull,noccfull)
          call tensor_convert(MyMolecule%oofock,oofock)
          call mat_init(Ftmp(1),nbasis,nbasis)
          call BuildFtmpRIMP2F12(MyMolecule%Co%p%p,Dmat%ncol,noccfull,&
               & oofock,Ftmp(1)%elms)
          call mem_dealloc(oofock)
          
          Econt(1) = 0.0E0_realk
          call II_get_CoulombEcontF12(DECinfo%output,DECinfo%output,mylsitem%setting,&
               & [Dmat],Ftmp,Econt,1,GGemQuaOperator)
          CoulombF12X1 = Econt(1) 
          
          Econt(1) = 0.0E0_realk
          call II_get_exchangeEcontF12(DECinfo%output,DECinfo%output,mylsitem%setting,&
               & [Dmat],Ftmp,Econt,1,GGemQuaOperator)
          ExchangeF12X1 = -2.0E0_realk*Econt(1)       
          
          EX1 = -1.0E0_realk*(0.21875E0_realk*CoulombF12X1 + 0.03125E0_realk*ExchangeF12X1)
          WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'NLSF12 Energy contribution: E(X1,LS) = ',EX1
          call mat_free(Ftmp(1))
          !Write the EF12singles to restart file
          inquire(file='F12MAT.restart',exist=file_exist)
          IF(file_exist)THEN
             call lsopen(funit,'F12MAT.restart','OLD','UNFORMATTED',POSIN='APPEND')
             WRITE(funit) EX1
             call lsclose(funit,'KEEP')
          ENDIF
       ENDIF
       MyMolecule%EF12NLSX1 = EX1
    ENDIF

    IF(.NOT.MyMolecule%EF12NLSB1Done)THEN
       IF(DECinfo%NaturalLinearScalingF12TermsB1)THEN
          Econt(1) = 0.0E0_realk
          call II_get_CoulombEcont(DECinfo%output,DECinfo%output,mylsitem%setting,&
               & [Dmat],Econt,1,GGemGrdOperator)
          CoulombF12B1 = Econt(1) 
          Econt(1) = 0.0E0_realk
          call II_get_exchangeEcont(DECinfo%output,DECinfo%output,mylsitem%setting,&
               & [Dmat],Econt,1,GGemGrdOperator)
          ExchangeF12B1 = Econt(1)       
          EB1 = (1.0E0_realk/32.0E0_realk)*((7.0E0_realk/2.0E0_realk)*CoulombF12B1-ExchangeF12B1)
          WRITE(DECINFO%OUTPUT,'(4X,A,F20.13)')'NLSF12 Energy contribution: E(B1,LS) = ',EB1
          
          !Write the EB1 to restart file
          inquire(file='F12MAT.restart',exist=file_exist)
          IF(file_exist)THEN
             call lsopen(funit,'F12MAT.restart','OLD','UNFORMATTED',POSIN='APPEND')
             WRITE(funit) EB1
             call lsclose(funit,'KEEP')
          ENDIF
       ENDIF
       MyMolecule%EF12NLSB1 = EB1
    ENDIF

    call LSTIMER('FULL-LS-F12',TS2,TE2,DECinfo%output)
  end subroutine NaturalLinearScalingF12Terms

  subroutine BuildFtmpRIMP2F12(Co,nbasis,nocc,Fij,Ftmp)
    implicit none
    integer,intent(in)     :: nbasis,nocc
    real(realk),intent(in) :: Fij(nocc,nocc),Co(nbasis,nocc)
    real(realk),intent(inout) :: Ftmp(nbasis,nbasis)
    !local variables
    integer :: I,A,B,J
    real(realk) :: TMP

    !$OMP PARALLEL DO DEFAULT(none) PRIVATE(A,B,I,J,&
    !$OMP TMP) SHARED(Co,nbasis,nocc,Fij,Ftmp)
    DO B=1,nbasis
       DO A=1,nbasis
          TMP = 0.0E0_realk
          DO J=1,nocc
             DO I=1,nocc
                TMP = TMP + Co(A,I)*Fij(I,J)*Co(B,J)
             ENDDO
          ENDDO
          Ftmp(A,B) = TMP 
       ENDDO
    ENDDO
    !$OMP END PARALLEL DO

  end subroutine BuildFtmpRIMP2F12

#ifdef VAR_MPI
  !Build the R tilde coefficient of Eq. 89 of J Comput Chem 32: 2492–2513, 2011
  subroutine BuildF12RtildeCoef(Umat,nAux,CalphaTmp,NBA,ndim2,CalphaD,wakeslaves,&
       & TensorTiling3C,numnodesstd,mynum,numnodes,nAuxMPI,use_bg_buf)
    implicit none
    integer,intent(in) :: nAux,NBA,ndim2,numnodesstd,mynum
    integer,intent(in) :: nAuxMPI(numnodesstd)
    real(realk),intent(in) :: Umat(nAux*nAux) 
    real(realk),intent(inout) :: CalphaTmp(NBA*ndim2) !MPI bcast 
    real(realk),intent(inout) :: CalphaD(NBA*ndim2) 
    logical,intent(in) :: wakeslaves,TensorTiling3C,use_bg_buf
    integer(kind=ls_mpik),intent(in) :: numnodes
    !local variables 
    integer(kind=ls_mpik) :: node,nbuf1
    integer :: inode,NBA2,AuxMPIstartMPI,iAuxMPIextraMPI,AuxMPIstartMy,iAuxMPIextraMy,M,N,K
    integer(kind=8) :: nsize
    real(realk) :: factor
    real(realk),pointer :: UmatTmp(:,:),CalphaMPI(:)

    M = NBA          !rows of Output Matrix
    N = ndim2    !columns of Output Matrix
    !We need to do:
    !CalphaD(NBA,nocc,nocc) = -0.5*CalphaD(NBA,nocc,nocc) + Loop_NBA2 Umat(NBA,NBA2)*CalphaR(NBA2,nocc,nocc)
    !Where NBA is the Auxiliary assigned to this node, while NBA2 can be assigned to another node
    IF(wakeslaves)THEN
       IF(TensorTiling3C)THEN
          call lsquit('TensorTiling3C not implemented',-1)
       ELSE
          call BuildnAuxMPIUsedRIinfo(nAux,numnodesstd,mynum,&
               & AuxMPIstartMy,iAuxMPIextraMy)
       ENDIF
       DO inode = 1,numnodes
          nbuf1 = nAuxMPI(inode)
          NBA2  = nAuxMPI(inode)
          nsize = nbuf1*ndim2 !ndim2 = nocc*nocc
          IF(inode.EQ.1)THEN
             factor = -0.5E0_realk
          ELSE
             factor = 1.0E0_realk
          ENDIF
          IF(TensorTiling3C)THEN
             call lsquit('TensorTiling3C not implemented',-1)
          ELSE
             call BuildnAuxMPIUsedRIinfo(nAux,numnodesstd,inode-1,&
                  & AuxMPIstartMPI,iAuxMPIextraMPI)
          ENDIF
          IF(use_bg_buf)THEN
             call mem_pseudo_alloc(UmatTmp,NBA*i8,NBA2*i8)
          ELSE
             call mem_alloc(UmatTmp,NBA,NBA2)
          ENDIF
          Call BuilDUmatTmpRIF12(Umat,nAux,UmatTmp,NBA,NBA2,AuxMPIstartMy,iAuxMPIextraMy,&
               & AuxMPIstartMPI,iAuxMPIextraMPI)
          IF(mynum.EQ.inode-1)THEN
             !I Bcast My Own CalphaTmp
             node = mynum
             call ls_mpibcast(CalphaTmp,nsize,node,infpar%lg_comm)
             K = NBA          !summation dimension
             call dgemm('N','N',M,N,K,1.0E0_realk,UmatTmp,M,CalphaTmp,K,factor,CalphaD,M)
          ELSE
             node = inode-1
             !recieve
             IF(use_bg_buf)THEN
                call mem_pseudo_alloc(CalphaMPI,nsize)
             ELSE
                call mem_alloc(CalphaMPI,nsize)
             ENDIF
             call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
             K = NBA2          !summation dimension
             call dgemm('N','N',M,N,K,1.0E0_realk,UmatTmp,M,CalphaMPI,K,factor,CalphaD,M)
             IF(use_bg_buf)THEN
                call mem_pseudo_dealloc(CalphaMPI)
             ELSE
                call mem_dealloc(CalphaMPI)
             ENDIF
          ENDIF
          IF(use_bg_buf)THEN
             call mem_pseudo_dealloc(UmatTmp)
          ELSE
             call mem_dealloc(UmatTmp)
          ENDIF
       ENDDO
    ELSE
       M = NBA          !rows of Output Matrix
       K = NBA          !summation dimension
       N = ndim2        !columns of Output Matrix
       !CalphaD(NBA,nocc,nocc) = -0.5*Umat(NBA,NBA)*CalphaR(NBA,nocc,nocc)+CalphaD(NBA,nocc,nocc)
       call dgemm('N','N',M,N,K,1.0E0_realk,Umat,M,CalphaTmp,K,-0.5E0_realk,CalphaD,M)
    ENDIF
  end subroutine BuildF12RtildeCoef

!!$  subroutine FullRIMP2F12_CcouplingEnergyContMPIwrap(E_21C,CalphaTmp,NBA,ndimTmp,CalphaG,ndimG,&
!!$       & numnodes,numnodesstd,mynum,nocc,nvirt,nocv,offset,EpsOcc,EpsVirt,wakeslaves,use_bg_buf,nAuxMPI)
!!$    implicit none
!!$    integer,intent(in) :: numnodesstd,mynum,ndimG,ndimTmp,NBA,nocc,nvirt,nocv,offset
!!$    integer,intent(in) :: nAuxMPI(numnodesstd)
!!$    integer(kind=ls_mpik),intent(in) :: numnodes
!!$    real(realk),intent(in) :: EpsOcc(nocc),EpsVirt(nvirt)
!!$    real(realk),intent(inout) :: CalphaTmp(NBA*ndimTmp) !MPI bcast 
!!$    real(realk),intent(inout) :: CalphaG(NBA*ndimG)   !MPI bcast 
!!$    logical,intent(in) :: wakeslaves,use_bg_buf
!!$    real(realk),intent(inout) :: E_21C
!!$    !local variables
!!$    integer(kind=ls_mpik) :: node,nbuf1
!!$    integer :: inode,NBA2,M,N,K
!!$    integer(kind=8) :: nsize,nsize2
!!$    real(realk) :: E_21Ctmp
!!$    real(realk),pointer :: CalphaMPI(:),CalphaMPI2(:)
!!$
!!$    IF(wakeslaves)THEN
!!$       E_21C = 0.0E0_realk
!!$       DO inode = 1,numnodes
!!$          nbuf1 = nAuxMPI(inode)
!!$          NBA2 = nAuxMPI(inode)
!!$          nsize = nbuf1*ndimG !ndimG = nocv*nocc
!!$          nsize2 = nbuf1*ndimTmp !ndimTmp = nvirt*nocc
!!$          IF(mynum.EQ.inode-1)THEN
!!$             !I Bcast My Own CalphaG
!!$             node = mynum            
!!$             IF(size(CalphaG).NE.nsize)call lsquit('MPI Bcast error in Full RIMP2F12 B1',-1)
!!$             call ls_mpibcast(CalphaG,nsize,node,infpar%lg_comm)   !CalphaTmp(NBA,nocv,nocc)
!!$             IF(size(CalphaTmp).NE.nsize2)call lsquit('MPI Bcast error in Full RIMP2F12 B2',-1)
!!$             call ls_mpibcast(CalphaTmp,nsize2,node,infpar%lg_comm) !CalphaTmp(NBA,nocc,nvirt)
!!$             Call FullRIMP2F12_CcouplingEnergyCont(NBA,nocc,nvirt,nocv,CalphaG,CalphaTmp,E_21Ctmp,EpsOcc,EpsVirt,offset) 
!!$          ELSE
!!$             node = inode-1
!!$             !recieve
!!$             IF(use_bg_buf)THEN
!!$                call mem_pseudo_alloc(CalphaMPI,nsize)
!!$                call mem_pseudo_alloc(CalphaMPI2,nsize2)
!!$             ELSE
!!$                call mem_alloc(CalphaMPI,nsize)
!!$                call mem_alloc(CalphaMPI2,nsize2)
!!$             ENDIF
!!$             call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
!!$             call ls_mpibcast(CalphaMPI2,nsize2,node,infpar%lg_comm)
!!$             call FullRIMP2F12_CcouplingEnergyContMPI(NBA,nocc,nvirt,nocv,CalphaMPI,&
!!$                  & CalphaMPI2,NBA2,CalphaG,CalphaTmp,E_21Ctmp,EpsOcc,EpsVirt,offset)
!!$             IF(use_bg_buf)THEN
!!$                call mem_pseudo_dealloc(CalphaMPI2)
!!$                call mem_pseudo_dealloc(CalphaMPI)
!!$             ELSE
!!$                call mem_dealloc(CalphaMPI)
!!$                call mem_dealloc(CalphaMPI2)
!!$             ENDIF
!!$          ENDIF
!!$          E_21C = E_21C + E_21Ctmp
!!$       ENDDO
!!$    ELSE
!!$       Call FullRIMP2F12_CcouplingEnergyCont(NBA,nocc,nvirt,nocv,CalphaG,CalphaTmp,E_21C,EpsOcc,EpsVirt,offset) 
!!$    ENDIF
!!$  end subroutine FullRIMP2F12_CcouplingEnergyContMPIwrap

!!$  subroutine ContractTwo4CenterF12IntegralsRI_C1C2MPIwrap(EC1C2,CalphaR,calphaG,CalphaT,NBA,nocv,nocc,nvirt,&
!!$       & numnodes,numnodesstd,mynum,offset,wakeslaves,use_bg_buf,nAuxMPI,MyMolecule,noccfull)
!!$    implicit none
!!$    type(fullmolecule) :: MyMolecule
!!$    integer,intent(in) :: numnodesstd,mynum,NBA,nocc,nvirt,nocv,offset
!!$    integer,intent(in) :: nAuxMPI(numnodesstd),noccfull
!!$    integer(kind=ls_mpik),intent(in) :: numnodes
!!$    real(realk),intent(inout) :: CalphaR(NBA*nocv*nocc) !MPI bcast 
!!$    real(realk),intent(in) :: CalphaG(NBA*nocv*nocc)   
!!$    real(realk),intent(in) :: CalphaT(NBA*nvirt*nocc)   
!!$    logical,intent(in) :: wakeslaves,use_bg_buf
!!$    real(realk),intent(inout) :: EC1C2
!!$    !local variables
!!$    integer(kind=ls_mpik) :: node,nbuf1
!!$    integer :: inode,NBA2,M,N,K
!!$    integer(kind=8) :: nsize
!!$    real(realk) :: EC1C2tmp
!!$    real(realk),pointer :: CalphaMPI(:)
!!$
!!$    IF(wakeslaves)THEN
!!$       EC1C2 = 0.0E0_realk
!!$       DO inode = 1,numnodes
!!$          nbuf1 = nAuxMPI(inode)
!!$          NBA2 = nAuxMPI(inode)
!!$          nsize = nbuf1*nocc*nocv     !Needed CalphaR(NBA,nvirt,nocc) have CalphaR(NBA,nocc,nocv)
!!$          IF(mynum.EQ.inode-1)THEN
!!$             !I Bcast My Own CalphaG
!!$             node = mynum            
!!$             IF(size(CalphaR).NE.nsize)call lsquit('MPI Bcast error in Full RIMP2F12 D',-1)
!!$             call ls_mpibcast(CalphaR,nsize,node,infpar%lg_comm)        
!!$             call ContractTwo4CenterF12IntegralsRI_C1C2(MyMolecule,offset,nBA,nocc,nvirt,&
!!$                  & CalphaG,CalphaT,CalphaR,nocv,noccfull,NBA,EC1C2tmp)
!!$          ELSE
!!$             node = inode-1
!!$             !recieve
!!$             IF(use_bg_buf)THEN
!!$                call mem_pseudo_alloc(CalphaMPI,nsize)
!!$             ELSE
!!$                call mem_alloc(CalphaMPI,nsize)
!!$             ENDIF
!!$             call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
!!$             call ContractTwo4CenterF12IntegralsRI_C1C2(MyMolecule,offset,nBA,nocc,nvirt,&
!!$                  & CalphaG,CalphaT,CalphaMPI,nocv,noccfull,NBA2,EC1C2tmp)
!!$             IF(use_bg_buf)THEN
!!$                call mem_pseudo_dealloc(CalphaMPI)
!!$             ELSE
!!$                call mem_dealloc(CalphaMPI)
!!$             ENDIF
!!$          ENDIF
!!$          EC1C2 = EC1C2 + EC1C2tmp
!!$       ENDDO
!!$    ELSE
!!$       call ContractTwo4CenterF12IntegralsRI_C1C2(MyMolecule,offset,nBA,nocc,nvirt,CalphaG,&
!!$            & CalphaT,CalphaR,nocv,noccfull,NBA,EC1C2)
!!$    ENDIF
!!$  end subroutine ContractTwo4CenterF12IntegralsRI_C1C2MPIwrap
#endif

end module fullrimp2f12

#ifdef VAR_MPI
  subroutine full_canonical_rimp2f12_slave
    use fullrimp2f12,only: full_ri_f12_contribution, lsmpi_matrix_bufcopy
    use infpar_module !infpar
    use lsmpi_Buffer!,only:ls_mpiInitBuffer,ls_mpiFinalizeBuffer
    use lsmpi_Bcast,only:ls_mpibcast
    use lsmpi_param,only:LSMPIBROADCAST,MPI_COMM_LSDALTON 
    use lsmpi_op,only: mpicopy_lsitem
    use precision
    use typedeftype,only:lsitem
    use lsparameters
    use decmpi_module, only: mpi_bcast_fullmolecule
    use DALTONINFO, only: ls_free
    use matrix_module
    use matrix_operations
    use memory_handling
    use dec_typedef_module,only: fullmolecule,DECinfo

    !use tensor_basic_module
    !use tensor_interface_module
    ! DEC DEPENDENCIES (within deccc directory)   
    ! *****************************************
    !  use dec_fragment_utils
    use full_molecule, only: molecule_finalize
    implicit none
    !> Full molecule info
    type(fullmolecule) :: MyMolecule
    !> Lsitem structure
    type(lsitem) :: mylsitem
    !> Canonical MP2 correlation energy
    real(realk) :: rimp2f12_energy    
    !> The HF density matrix 
    type(matrix) :: Dmat
    logical :: DoCCSD
    integer :: nvirt,nocc
    real(realk),pointer :: Tai(:,:)
    real(realk),pointer :: Taibj(:,:,:,:)
    ! Init MPI buffer
    ! ***************
    ! Main master:  Prepare for writing to buffer
    ! Local master: Receive buffer
    call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,MPI_COMM_LSDALTON)
    ! Integral lsitem
    ! ---------------
    call ls_mpi_buffer(DoCCSD,infpar%master)
    call mpicopy_lsitem(MyLsitem,MPI_COMM_LSDALTON)
    call lsmpi_matrix_bufcopy(Dmat,.false.)    
    ! Finalize MPI buffer
    ! *******************
    ! Main master:  Send stuff to local masters and deallocate temp. buffers
    ! Local master: Deallocate buffer etc.
    call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,MPI_COMM_LSDALTON)
    ! Full molecule bcasting
    ! **********************
    call mpi_bcast_fullmolecule(MyMolecule)
    IF(DoCCSD)THEN
       nvirt  = MyMolecule%nvirt
       ! Set number of occupied orbitals
       if(DECinfo%frozencore) then
          ! Frozen core: nocc = #valence orbitals
          nocc = MyMolecule%nval
       else
          ! Not frozen core: nocc = total number of occ orbitals
          nocc = MyMolecule%nocc
       end if
       call mem_alloc(Tai,nvirt,nocc)
       call mem_alloc(Taibj,nvirt,nocc,nvirt,nocc)
       call ls_mpibcast(Tai  ,nvirt,nocc,infpar%master,infpar%lg_comm)
       call ls_mpibcast(Taibj,nvirt,nocc,nvirt,nocc,infpar%master,infpar%lg_comm)
       call full_ri_f12_contribution(MyMolecule,MyLsitem,Dmat,rimp2f12_energy,Taibj,Tai)
       call mem_dealloc(Taibj)       
       call mem_dealloc(Tai)
    ELSE
       call full_ri_f12_contribution(MyMolecule,MyLsitem,Dmat,rimp2f12_energy)
    ENDIF
    
    call mat_free(Dmat)
    call ls_free(MyLsitem)
    call molecule_finalize(MyMolecule,.false.)

    !call tensor_free(Tai)
    !call tensor_free(Taibj)
    
  end subroutine full_canonical_rimp2f12_slave
#endif
