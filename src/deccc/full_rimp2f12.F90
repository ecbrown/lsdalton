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
!use dec_fragment_utils

use tensor_basic_module
use tensor_interface_module
use background_buffer_module

use CABS_operations
use ccintegrals,only:get_ao_fock
use f12ri_util_module,only: GeneralTwo4CenterF12RICoef1112, &
       & GeneralTwo4CenterF12RICoef1223,F12RIB9,F12RIB9MPI, &
       & F12RIB8,F12RIB8MPI,F12RIB7,F12RIB7MPI,F12RIB6,F12RIB6MPI,&
       & F12RIB5,F12RIB5MPI,F12RIB4,F12RIB4MPI

use f12_routines_module,only: &
     & ContractOne4CenterF12IntegralsRI_V1,&
     & ContractOne4CenterF12IntegralsRI_X1,&
     & ContractOne4CenterF12IntegralsRI_X1can,&
     & ContractOne4CenterF12IntegralsRobustRI,&
     & ContractOne4CenterF12IntegralsRI_B2B3,&
     & ContractTwo4CenterF12IntegralsRI_V2,&
     & ContractTwo4CenterF12IntegralsRI_X2,&
     & ContractTwo4CenterF12IntegralsRI_X2MPI,&
     & ContractTwo4CenterF12IntegralsRI_V3V4,&
     & ContractTwo4CenterF12IntegralsRI_C1C2,&
     & ContractTwo4CenterF12IntegralsRI_X3X4,&
     & ContractTwo4CenterF12IntegralsRI_X3X4MPI,&
     & Contractone4CenterF12IntegralsRI_V1a,&
     & ContractTwo4CenterF12IntegralsRI_V2a,&
     & ContractTwo4CenterF12IntegralsRI_V3aV4a,&
     & ContractTwo4CenterF12IntegralsRI_C1aC2a,&
     & ContractOne4CenterF12IntegralsRI_V1b,&
     & ContractTwo4CenterF12IntegralsRI_V2b,&
     & ContractOne4CenterF12IntegralsRI_V1c,&
     & ContractTwo4CenterF12IntegralsRI_V2c,&
     & ContractTwo4CenterF12IntegralsRI_V3bV4b,&
     & ContractTwo4CenterF12IntegralsRI_V3cV4c,&
     & ContractTwo4CenterF12IntegralsRI_V2X2,&
     & get_F12_mixed_MO_Matrices, free_f12_mixed_mo_matrices,&
     & MO_transform_AOMatrix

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

public :: full_canonical_ri_f12, lsmpi_matrix_bufcopy,&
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

!> \brief Calculate canonical MP2 energy for full molecular system
!> keeping full AO integrals in memory. Only for testing.
!> \author Thomas Kjaergaard
!> \date 2015
subroutine full_canonical_ri_f12(MyMolecule,MyLsitem,Dmat,f12_energy,Taibj,Tai)
   implicit none
   !> Full molecule info
   type(fullmolecule), intent(inout) :: MyMolecule 
   !> Lsitem structure
   type(lsitem), intent(inout) :: mylsitem
   !> HF density matrix
   type(matrix),intent(in) :: Dmat
   !> MP2-F12 correlation energy
   real(realk),intent(inout) :: f12_energy
   !> Amplitudes
   type(tensor) :: Tai
   type(tensor) :: Taibj

   !real(realk),intent(in),optional :: ccsd_Taibj(:,:,:,:)
   !real(realk),intent(in),optional :: ccsd_Tai(:,:)
   
   !local variables
   integer :: nbasis,nocc,nvirt,ncabsAO,ncabsMO
   !> Canonical MP2 correlation energy
   real(realk) :: mp2_energy
   real(realk) :: E_MP2F12_geminal, E_CCSDF12, EVa, EVb, EVc
   real(realk) :: E21,Econt(1),E23
   real(realk) :: E_21,E_22,E_23, E_F12, E_21C, E_21Ctmp
   real(realk) :: EV1,EV2,EV3,EV4,EC1C2,EX1,EX2,EX3,EX4
   real(realk) :: EV1a,EV2a,EV3a,EV4a,ECijab
   real(realk) :: EV1b,EV2b,EV3b,EV4b
   real(realk) :: EV1c,EV2c,EV3c,EV4c
   real(realk) :: EV1d,EV2d,EV3d,EV4d
   real(realk) :: EB1,EB2,EB3,EB4,EB5,EB6,EB7,EB8,EB9
   real(realk) :: EV1tmp,EV2tmp,EV3tmp,EV4tmp,EC1C2tmp,EX1tmp,EX2tmp,EX3tmp,EX4tmp
   real(realk) :: EV2atmp,EV3atmp,EV4atmp,EV2btmp,EV3btmp,EV4btmp,EV2ctmp,EV3ctmp,EV4ctmp
   real(realk) :: EB1tmp,EB2tmp,EB3tmp,EB4tmp,EB5tmp,EB6tmp,EB7tmp,EB8tmp,EB9tmp
   integer     :: F12RIB4, F12RIB6, F12RIB9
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
   real(realk)  :: ES2
   !========================================================
   ! RI variables
   !========================================================
   integer :: nAux,NBA,N,K,ncore,NBA2
   real(realk),pointer :: CalphaR(:),CalphaG(:),CalphaF(:),CalphaD(:),CalphaT(:)

   real(realk),pointer :: CalphaRcabsMO(:),CalphaGcabsAO(:),CalphaX(:),CalphaP(:)
   real(realk),pointer :: CalphaGcabsMO(:),CalphaXcabsAO(:), CalphACcabsT(:), CalphaCoccT(:)
   real(realk),pointer :: UmatTmp(:,:)
   real(realk),pointer :: CalphaTmp(:),EpsOcc(:),EpsVirt(:)
   real(realk),pointer :: Cfull(:,:),ABdecompR(:,:),ABdecompG(:,:),ABdecompC(:,:),ABdecompTvirt(:,:)
   real(realk),pointer :: ABdecompF(:,:),Umat(:,:),Rtilde(:,:),ABdecompX(:,:)
   real(realk),pointer :: CalphaMPI(:),CalphaMPI2(:)
   logical :: master,wakeslaves,ABdecompCreateR,ABdecompCreateG,ABdecompCreateF,ABdecompCreateC,ABdecompCreateTvirt
   logical :: FORCEPRINT,use_bg_buf,ABdecompCreateX
   character :: intspec(5)
   !========================================================
   ! Additional variables
   !========================================================
 
   integer :: offset, noccfull, nocv,AuxMPIstartMy,iAuxMPIextraMy,AuxMPIstartMPI,iAuxMPIextraMPI
   integer,pointer :: nAuxMPI(:)
   real(realk),pointer :: gmo(:,:,:,:)
   real(realk),pointer :: gao(:,:,:,:)
   real(realk) :: eps,factor
   real(realk),pointer :: Fkj(:,:)
   real(realk),pointer :: Co(:,:)
   real(realk),pointer :: Cv(:,:)
   integer,parameter :: nTerms = 34
   logical :: ComputeTerm(nTerms)
   logical :: bg
   real(realk) :: RestartBuffer(nTerms)
#ifdef VAR_MPI
   real(realk) :: lsmpibufferRIF12(nTerms)
   lsmpibufferRIF12=0.0E0_realk
#endif
   if(MyMolecule%mem_distributed)then
      call lsquit("ERROR(full_canonical_rimp2_f12): does not work with PDM type fullmolecule",-1)
   endif
   E_21C = 0.0E0_realk
   MP2_energy = f12_energy
   f12_energy = 0.0E0_realk
   use_bg_buf = .FALSE.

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

   ! ***********************************************************
   !   Setting up InputSubroutineIntegers 
   ! ***********************************************************   
   F12RIB4 = 4
   F12RIB6 = 6
   F12RIB9 = 9

   ! ***********************************************************
   !   Constructing Coefficient matrices 
   ! ***********************************************************   
   ! Cocc
   if(DECinfo%frozencore) then
      call mem_alloc(Co,nbasis,nocc)
      do j=1,nocc
         do i=1,nbasis
            Co(i,j) = MyMolecule%Co%elm2(i,MyMolecule%ncore+j)
         enddo
      enddo
   else
      call mem_alloc(Co,nbasis,nocc)
      call dcopy(nbasis*nocc, MyMolecule%Co%elm2, 1, Co, 1)
   end if

   ! Cvirt
   call mem_alloc(Cv,nbasis,nvirt)
   do j=1,nvirt
      do i=1,nbasis
         Cv(i,j) = MyMolecule%Cv%elm2(i,j)
      enddo
   enddo

   ! Fkj
   if(DECinfo%frozencore) then
      call mem_alloc(Fkj,nocc,nocc)
      do j=1,nocc
         do i=1,nocc
            Fkj(i,j) = MyMolecule%oofock%elm2(MyMolecule%ncore+i,MyMolecule%ncore+j)
         end do
      end do
   else
      call mem_alloc(Fkj,nocc,nocc)
      call dcopy(nocc*nocc, MyMolecule%oofock%elm2, 1, Fkj, 1)
   endif

   ! Cfull
   call mem_alloc(Cfull,nbasis,nocv)
   do J=1,noccfull
      do I=1,nbasis
         Cfull(I,J) = MyMolecule%Co%elm2(I,J)
      enddo
   enddo
   do P=1,nvirt
      do I=1,nbasis
         Cfull(I,noccfull+P) = MyMolecule%Cv%elm2(I,P)
      enddo
   enddo

   ! ***********************************************************
   !   Printing Input variables 
   ! ***********************************************************
   if(DECinfo%F12debug) then
      IF(master)THEN
         print *, "-------------------------------------------------"
         print *, "     full_rimp2f12.F90                           "
         print *, "-------------------------------------------------"
         print *, "nbasis:   ", nbasis
         print *, "nocc:     ", nocc
         print *, "nvirt:    ", nvirt
         print *, "-------------------------------------------------"
         print *, "noccfull  ", noccfull
         print *, "ncabsAO   ", ncabsAO
         print *, "ncabsMO   ", ncabsMO
         print *, "-------------------------------------------------"
         print *, "offest:   ", offset
         print *, "ncore:    ", ncore
      ENDIF
   end if

   IF(naux.EQ.0)call lsquit('Error no Aux functions in full_canonical_rimp2_f12',-1)

   IF(master)THEN
      call get_F12_mixed_MO_Matrices(MyLsitem,MyMolecule,Dmat,nbasis,ncabsAO,&
           & nocc,noccfull,nvirt,HJir,Krr,Frr,Fac,Fpp,Fii,Fmm,Frm,Fcp,Fic,Fcd)
   ENDIF

   call LSTIMER('FULLRIMP2 F12:Init',TS2,TE2,DECinfo%output,ForcePrint)
   IF(master)THEN
      write(DECinfo%output,'(/,a)') ' ================================================ '
      write(DECinfo%output,'(a)')   '            FULL-RI-MP2F12 ENERGY TERMS            '
      write(DECinfo%output,'(a,/)') ' ================================================ '
      write(*,'(/,a)') ' ================================================ '
      write(*,'(a)')   '           FULL-RI-MP2F12 ENERGY TERMS             '
      write(*,'(a,/)') ' ================================================ '
   ENDIF

#ifdef VAR_MPI
   StartUpSlaves: if(wakeslaves .and. master) then
      ! Wake up slaves to do the job: slaves awoken up with (RIMP2FULL)
      ! and call full_canonical_rimp2_slave which communicate info 
      ! then calls full_canonical_rimp2.
      call ls_mpibcast(RIMP2F12FULL,infpar%master,infpar%lg_comm)
      ! Communicate fragment information to slaves
      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call mpicopy_lsitem(MyLsitem,infpar%lg_comm)
      call lsmpi_matrix_bufcopy(Dmat,master)
      call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call mpi_bcast_fullmolecule(MyMolecule)    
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

   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4

   IF(DECinfo%NaturalLinearScalingF12TermsV1)THEN

      call LSTIMER('LS START EV1',TS2,TE2,DECinfo%output,ForcePrint)

      !This energy contribution have already been calculated so we extract the information 
      EV1 = MyMolecule%EF12NLSV1
#ifdef VAR_MPI 
      IF(master)THEN
         lsmpibufferRIF12(2)=EV1
      ENDIF
#else
      f12_energy = f12_energy  + EV1
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V1,LS) = ',EV1
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V1,LS) = ',EV1
#endif         
   ELSE
      IF(ComputeTerm(2))THEN

         call LSTIMER('START FULLRIMP2 F12:EV1',TS2,TE2,DECinfo%output,ForcePrint)

         call mem_alloc(ABdecompF,nAux,nAux)
         ABdecompCreateF = .TRUE.
         ! Calculate the Fitting Coefficients (alpha|F|ij)
         intspec(4) = 'F' !The Gaussian geminal divided by the Coulomb operator g/r12 (GGemCouOperator)
         intspec(5) = 'F' !The Gaussian geminal divided by the Coulomb operator g/r12 (GGemCouOperator)
         !Unique: CalphaF(NBA,nocc,nocc) Changed to Cfull nocv for CCSDF12 !!!!
         call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,FORCEPRINT, &
              & wakeslaves,Co,nocc,Cfull,nocv,mynum,numnodesstd,CalphaF,NBA,ABdecompF,&
              & ABdecompCreateF,intspec,use_bg_buf)
         call mem_dealloc(ABdecompF)
         ABdecompCreateF = .FALSE.
         
         !perform this suborutine on the GPU (async)  - you do not need to wait for the results
         call ContractOne4CenterF12IntegralsRI_v1(NBA,nocc,nocv,offset,CalphaF,EV1)
         call mem_dealloc(CalphaF)

         !The minus is due to the Valeev factor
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
      f12_energy = f12_energy  + EV1
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V1,RI) = ',EV1
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V1,RI) = ',EV1
#endif   
   ENDIF
   
   call mem_alloc(ABdecompX,nAux,nAux)
   ABdecompCreateX = .TRUE.
   nullify(CalphaX)

   IF(DECinfo%NaturalLinearScalingF12TermsX1)THEN
      !This energy contribution have already been calculated so we extract the information 
      EX1 = MyMolecule%EF12NLSX1
#ifdef VAR_MPI 
      IF(master)THEN
         lsmpibufferRIF12(3)=EX1
      ENDIF
#else
      f12_energy = f12_energy  + EX1
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X1,LS) = ',EX1
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X1,LS) = ',EX1
#endif         
   ELSE

      call LSTIMER('START FULLRIMP2 F12:EX1',TS2,TE2,DECinfo%output,ForcePrint)

      IF(ComputeTerm(3))THEN
         !Calculate the Fitting Coefficients (alpha|g^2|ij) 
         intspec(4) = '2' !The Gaussian geminal operator g^2 (GGemCouOperator)
         intspec(5) = '2' !The Gaussian geminal operator g^2 (GGemCouOperator)
         !Unique: CalphaX(NBA,nocc,nocc)
         call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,&
              & FORCEPRINT,wakeslaves,Co,nocc,Co,nocc,&
              & mynum,numnodesstd,CalphaX,NBA,ABdecompX,ABdecompCreateX,intspec,use_bg_buf)
         ABdecompCreateX = .FALSE.
         
         !perform this suborutine on the GPU (async)  - you do not need to wait for the results
         IF(DECinfo%use_canonical)THEN
            call ContractOne4CenterF12IntegralsRI_X1can(NBA,nocc,CalphaX,Fii%elms,EX1)
         ELSE
            nsize = NBA*nocc*nocc
            call mem_alloc(CalphaT,nsize)     ! G_ij = C_ik F_kj 
            M = NBA*nocc         !rows of Output Matrix
            K = nocc             !summation dimension
            N = nocc             !columns of Output Matrix
            !call dgemm('N','N',M,N,K,1.0E0_realk,CalphaX,M,Fmm%elms,K,0.0E0_realk,CalphaT,M)
            call dgemm('N','N',M,N,K,1.0E0_realk,CalphaX,M,Fkj,K,0.0E0_realk,CalphaT,M)
            call ContractOne4CenterF12IntegralsRI_X1(NBA,nocc,CalphaX,CalphaT,EX1)
            call mem_dealloc(CalphaT)
         ENDIF
         !minus is due to the overall minus from equation (41) and (42) due to
         !contribution from the \bar{B}_{ij}^{ij}
       
         RestartBuffer(3) = EX1
         ComputeTerm(3) = .FALSE.
         call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
      ELSE
         if(master)then
            EX1 = RestartBuffer(3) 
         else
            EX1 = 0.0E0_realk
         endif
      ENDIF

      call LSTIMER('FULLRIMP2 F12:EX1',TS2,TE2,DECinfo%output,ForcePrint)

#ifdef VAR_MPI 
      lsmpibufferRIF12(3)= EX1       !we need to perform a MPI reduction at the end 
#else
      f12_energy = f12_energy  + EX1
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X1,RI) = ', EX1
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X1,RI) = ', EX1
#endif   
   ENDIF

   nullify(ABdecompR)
   nullify(CalphaR)

   IF(COUNT(ComputeTerm(4:15)).NE.0.OR.ComputeTerm(1))THEN
      !We need CalphaR both for B1 but also other terms
      call mem_alloc(ABdecompR,nAux,nAux)
      ABdecompCreateR = .TRUE.
      !We need CalphaR(NBA,nocc,nocc) but this is a subset of the CalphaR(NBA,nocc,nbasis) we need later
      !so we calculate the full CalphaR(NBA,nocc,nbasis)
      intspec(4) = 'C' !Regular Coulomb operator 1/r12
      intspec(5) = 'C' !The metric operator = Regular Coulomb operator 1/r12
      !Build the G coefficient of Eq. 90 of J Comput Chem 32: 2492–2513, 2011
      !Unique: CalphaR(NBA,nocc,nocv)

      call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,&
      & FORCEPRINT,wakeslaves,Co,nocc,Cfull,nocv,&
      & mynum,numnodesstd,CalphaR,NBA,ABdecompR,ABdecompCreateR,intspec,use_bg_buf)

      ABdecompCreateR = .FALSE.

   ENDIF


#ifdef VAR_MPI 
   IF(wakeslaves)THEN
      nbuf1=numnodes
      call mem_alloc(nAuxMPI,nbuf1)
      call BuildnAuxMPIUsedRI(nAux,numnodesstd,nAuxMPI)  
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

   IF(DECinfo%NaturalLinearScalingF12TermsB1)THEN
      !This energy contribution have already been calculated so we extract the information 
      EB1 = MyMolecule%EF12NLSB1
#ifdef VAR_MPI 
      IF(master)THEN
         lsmpibufferRIF12(1)=EB1
      ENDIF
#else
      f12_energy = f12_energy  + EB1
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B1,LS) = ',EB1
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B1,LS) = ',EB1
#endif         
   ELSE
      IF(ComputeTerm(1))THEN
         !Calculate the Fitting Coefficients (alpha|[[T,g],g]|ij) 
         intspec(4) = 'D' !The double commutator [[T,g],g] 
         intspec(5) = 'C' !The metric operator = Regular Coulomb operator 1/r12
         !Build the R coefficient of Eq. 90 of J Comput Chem 32: 2492–2513, 2011
         !Unique: CalphaD(NBA,nocc,nocc)
         call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,&
              & FORCEPRINT,wakeslaves,Co,nocc,Co,nocc,&
              & mynum,numnodesstd,CalphaD,NBA,ABdecompR,ABdecompCreateR,intspec,use_bg_buf)
         
         !Build the U matrix in Eq. 88 of J Comput Chem 32: 2492–2513, 2011
         call mem_alloc(Umat,nAux,nAux)
         !perform this suborutine on the GPU (Async)
         call Build_RobustERImatU(mylsitem,master,nAux,LUPRI,&
              & FORCEPRINT,wakeslaves,mynum,numnodesstd,ABdecompR,'D',Umat)

         call LSTIMER('EB1 START',TS2,TE2,DECinfo%output,ForcePrint)

#ifdef VAR_MPI
         !Build the R tilde coefficient of Eq. 89 of J Comput Chem 32: 2492–2513, 2011
         !We need to do:
         !CalphaD(NBA,nocc,nocc) = -0.5*CalphaD(NBA,nocc,nocc) + Loop_NBA2 Umat(NBA,NBA2)*CalphaR(NBA2,nocc,nocc)
         !Where NBA is the Auxiliary assigned to this node, while NBA2 can be assigned to another node
         IF(wakeslaves)THEN
            call BuildnAuxMPIUsedRIinfo(nAux,numnodesstd,mynum,AuxMPIstartMy,iAuxMPIextraMy)
            DO inode = 1,numnodes
               nbuf1 = nAuxMPI(inode)
               NBA2 = nAuxMPI(inode)
               nsize = nbuf1*nocc*nocv
               nbuf1 = NBA2
               IF(inode.EQ.1)THEN
                  factor = -0.5E0_realk
               ELSE
                  factor = 1.0E0_realk
               ENDIF
               call BuildnAuxMPIUsedRIinfo(nAux,numnodesstd,inode-1,AuxMPIstartMPI,iAuxMPIextraMPI)
               IF(use_bg_buf)THEN
                  call mem_pseudo_alloc(UmatTmp,NBA*i8,NBA2*i8)
               ELSE
                  call mem_alloc(UmatTmp,NBA,NBA2)
               ENDIF
               Call BuilDUmatTmpRIF12(Umat,nAux,UmatTmp,NBA,NBA2,AuxMPIstartMy,iAuxMPIextraMy,&
                    & AuxMPIstartMPI,iAuxMPIextraMPI)
               IF(mynum.EQ.inode-1)THEN
                  !I Bcast My Own CalphaR (the first NBA*nocc*nocc part )
                  node = mynum
                  call ls_mpibcast(CalphaR,nsize,node,infpar%lg_comm)
                  M = NBA          !rows of Output Matrix
                  N = nocc*nocc    !columns of Output Matrix
                  K = NBA          !summation dimension
                  call dgemm('N','N',M,N,K,1.0E0_realk,UmatTmp,M,CalphaR(1+offset*NBA*nocc),K,factor,CalphaD,M)
               ELSE
                  node = inode-1
                  !recieve
                  IF(use_bg_buf)THEN
                     call mem_pseudo_alloc(CalphaMPI,nsize)
                  ELSE
                     call mem_alloc(CalphaMPI,nsize)
                  ENDIF
                  call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
                  M = NBA          !rows of Output Matrix
                  N = nocc*nocc    !columns of Output Matrix
                  K = NBA2          !summation dimension
                  call dgemm('N','N',M,N,K,1.0E0_realk,UmatTmp,M,CalphaMPI(1+offset*NBA2*nocc),K,factor,CalphaD,M)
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
            N = nocc*nocc    !columns of Output Matrix
            call dgemm('N','N',M,N,K,1.0E0_realk,Umat,M,CalphaR(1+offset*NBA*nocc),K,-0.5E0_realk,CalphaD,M)
         ENDIF
#else
         !Build the R tilde coefficient of Eq. 89 of J Comput Chem 32: 2492–2513, 2011
         !perform this suborutine on the GPU (Async)
         !note CalphaR is actual of dimensions (NBA,nocc,nbasis) but here we only access
         !the first part (NBA,nocc,nocc) 
         M = NBA          !rows of Output Matrix
         K = NBA          !summation dimension
         N = nocc*nocc    !columns of Output Matrix
         call dgemm('N','N',M,N,K,1.0E0_realk,Umat,M,CalphaR(1+offset*NBA*nocc),K,-0.5E0_realk,CalphaD,M)
#endif
         call mem_dealloc(Umat)
         
         !CalphaD is now the R tilde coefficient of Eq. 89 of J Comput Chem 32: 2492–2513, 2011
         !perform this suborutine on the GPU (Async)
         call ContractOne4CenterF12IntegralsRobustRI(NBA,offset,nocc,nocv,CalphaD,CalphaR,EB1)
         call mem_dealloc(CalphaD)
    
         call LSTIMER('FULLRIMP2 F12:B1',TS2,TE2,DECinfo%output,ForcePrint)
         
         RestartBuffer(1) = EB1
         ComputeTerm(1) = .FALSE.
         call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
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
      f12_energy = f12_energy  + EB1
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B1,RI) = ', EB1
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B1,RI) = ', EB1
#endif   
   ENDIF

   call LSTIMER('FULLRIMP2 F12:Step1',TS2,TE2,DECinfo%output,ForcePrint)

   !==============================================================
   !=  B2: sum_c' (ic'|f12^2|jj) hJ_ic' - (jc'|f12^2|ij) hJ_ic'  =
   !=  B3: sum_c' (ii|f12^2|jc') hJ_jc' - (ij|f12^2|ic') hJ_ic'  =
   !==============================================================

   IF(ComputeTerm(4).OR.ComputeTerm(5))THEN
      IF(DECinfo%NaturalLinearScalingF12TermsX1.OR..NOT.associated(CalphaX))THEN
         !Create CalphaX because this have not been made yet
         !Calculate the Fitting Coefficients (alpha|g^2|ij) 
         intspec(4) = '2' !The Gaussian geminal operator g^2 (GGemCouOperator)
         intspec(5) = '2' !The Gaussian geminal operator g^2 (GGemCouOperator)
         !Unique: CalphaX(NBA,nocc,nocc) IF(NaturalLinearScalingF12TermsX1)
         call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,&
              & FORCEPRINT,wakeslaves,Co,nocc,Co,nocc,&
              & mynum,numnodesstd,CalphaX,NBA,ABdecompX,ABdecompCreateX,intspec,use_bg_buf)
         ABdecompCreateX = .FALSE.
      ENDIF
      intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
      intspec(2) = 'R' !Regular AO basis function on center 3
      intspec(3) = 'C' !CABS AO basis function on center 4
      intspec(4) = '2' !The f12 Operator
      intspec(5) = '2' !The f12 Operator
      !Unique: CalphaXcabsAO(NBA,nocc,ncabsAO) 
      call Build_CalphaMO2(mylsitem,master,nbasis,ncabsAO,nAux,LUPRI,&
           & FORCEPRINT,wakeslaves,Co,nocc,mymolecule%CMO_RI,ncabsAO,&
           & mynum,numnodesstd,CalphaXcabsAO,NBA,ABdecompX,ABdecompCreateX,intspec,use_bg_buf)
      call ContractOne4CenterF12IntegralsRI_B2B3(nBA,nocc,ncabsAO,CalphaXcabsAO,CalphaX,&
           & hJir%elms,1.0E0_realk,EB2,EB3)
      call mem_dealloc(CalphaXcabsAO)
      call mem_dealloc(CalphaX)
      RestartBuffer(4) = EB2
      RestartBuffer(5) = EB3
      ComputeTerm(4) = .FALSE.
      ComputeTerm(5) = .FALSE.
      call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
   ELSE
      if(master)then
         EB2 = RestartBuffer(4) 
         EB3 = RestartBuffer(5) 
      else
         EB2 = 0.0E0_realk
         EB3 = 0.0E0_realk
      endif
   ENDIF

   call mem_dealloc(ABdecompX)

   call LSTIMER('FULLRIMP2 F12:Step1',TS2,TE2,DECinfo%output,ForcePrint)

#ifdef VAR_MPI 
   lsmpibufferRIF12(4)=EB2       !we need to perform a MPI reduction at the end 
   lsmpibufferRIF12(5)=EB3       !we need to perform a MPI reduction at the end 
#else
   !1.0E0_realk because that term has an overall pluss in Eqs. 25-26
   f12_energy = f12_energy  + EB2
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B2,RI) = ',EB2
   f12_energy = f12_energy  + EB3
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B3,RI) = ',EB3
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B2,RI) = ',EB2
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B3,RI) = ',EB3
#endif

   !ABdecompR still exists
   call LSTIMER('FULLRIMP2 F12:B2B3',TS2,TE2,DECinfo%output,ForcePrint)

   !=================================================================
   != Step 2: Ripjq*Gipjq+Rimjc*Gimjc+Rjmic*Gjmic                   =
   !=        +Gipjq*Gipjq+Gimjc*Gimjc+Gjmic*Gjmic                   =
   !=         corresponding to V2,V3,V4,X2,X3,X4                    =
   != These are special since                                       =
   != 1. the have (more or less) the same structure                 =
   != 2. They can be built from same intermediates                  =
   !=    CalphaR(alpha,i,p),CalphaR(alpha,i,c)                      =
   !=    CalphaG(alpha,i,p),CalphaG(alpha,i,c)                      =
   != 3. The intermediates are only used once                       =
   != 4. Due to noccEOS,noccEOS,noccEOS,noccEOS very small mem req  =
   !=================================================================

   call mem_alloc(ABdecompG,nAux,nAux)
   ABdecompCreateG = .TRUE.

   !==========================================================
   !=                                                        =
   != V2:                 Ripjq*Gipjq                        =
   != The Coulomb Operator Int multiplied with               =
   != The Gaussian geminal operator g                        =
   != Dim(nocc,nbasis,nocc,nbasis)                           =
   !=                                                        =
   !==========================================================
   nullify(CalphaG)
   IF((computeTerm(6).OR.computeTerm(20)).OR.computeTerm(19))THEN
      intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
      intspec(2) = 'R' !Regular AO basis function on center 3
      intspec(3) = 'R' !Regular AO basis function on center 4
      intspec(4) = 'G' !The Gaussian geminal operator g
      intspec(5) = 'G' !The Gaussian geminal operator g
      !Unique: CalphaG(NBA,nocv,nocc)
      call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,&
           & FORCEPRINT,wakeslaves,Cfull,nocv,Co,nocc,&
           & mynum,numnodesstd,CalphaG,NBA,ABdecompG,ABdecompCreateG,intspec,use_bg_buf)
      ABdecompCreateG = .FALSE.
   ENDIF

   IF(computeTerm(6).OR.computeTerm(7))THEN
      !Do on GPU (Async) while the CPU starts calculating the next fitting Coef.

     call LSTIMER('START FULLRIMP2 F12:V2',TS2,TE2,DECinfo%output,ForcePrint)
#ifdef VAR_MPI 
      nsize = NBA*nocv*nocc
      call mem_alloc(CalphaT,nsize)               ! G_qj = C_qk B_kj 
      !CalphaT(NBA,nocv,nocc) = CalphaG(NBA,nocv,nocc)*F(nocc,nocc)
      M = nocv*NBA         !rows of Output Matrix
      K = nocc             !summation dimension
      N = nocc             !columns of Output Matrix
      call dgemm('N','N',M,N,K,1.0E0_realk,CalphaG,M,Fkj,K,0.0E0_realk,CalphaT,M)
      
      IF(wakeslaves)THEN
         EV2 = 0.0E0_realk
         EX2 = 0.0E0_realk
         DO inode = 1,numnodes
            nbuf1 = nAuxMPI(inode)
            NBA2 = nAuxMPI(inode)
            nsize = nbuf1*nocv*nocc
            IF(mynum.EQ.inode-1)THEN
               !I Bcast My Own CalphaG
               node = mynum
               IF(size(CalphaG).NE.nsize)call lsquit('MPI Bcast error in Full RIMP2F12 A',-1)
               call ls_mpibcast(CalphaG,nsize,node,infpar%lg_comm)
              
               !call ContractTwo4CenterF12IntegralsRI_V2X2(nBA,nocc,nocv,CalphaR,CalphaG,CalphaG,CalphaT,NBA2,EV2tmp,EX2tmp)
               call ContractTwo4CenterF12IntegralsRI_V2(nBA,nocc,nocv,CalphaR,CalphaG,NBA2,EV2tmp)
               call ContractTwo4CenterF12IntegralsRI_X2(nBA,nocc,nocv,CalphaG,CalphaT,EX2tmp)

            ELSE
               node = inode-1
               !recieve
               IF(use_bg_buf)THEN
                  call mem_pseudo_alloc(CalphaMPI,nsize)
               ELSE
                  call mem_alloc(CalphaMPI,nsize)
               ENDIF
               call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
               call ContractTwo4CenterF12IntegralsRI_V2(nBA,nocc,nocv,CalphaR,CalphaMPI,NBA2,EV2tmp)
               call ContractTwo4CenterF12IntegralsRI_X2MPI(nBA,nocc,nocv,CalphaMPI,NBA2,CalphaG,&
                    & CalphaT,EX2tmp)
               IF(use_bg_buf)THEN
                  call mem_pseudo_dealloc(CalphaMPI)
               ELSE
                  call mem_dealloc(CalphaMPI)
               ENDIF
            ENDIF
            EV2 = EV2 + EV2tmp
            EX2 = EX2 + EX2tmp
         ENDDO
      ELSE
         !call ContractTwo4CenterF12IntegralsRI_V2X2(nBA,nocc,nocv,CalphaR,CalphaG,CalphaG,CalphaT,NBA2,EV2,EX2)
         call ContractTwo4CenterF12IntegralsRI_V2(nBA,nocc,nocv,CalphaR,CalphaG,NBA,EV2)
         call ContractTwo4CenterF12IntegralsRI_X2(nBA,nocc,nocv,CalphaG,CalphaT,EX2)  
      ENDIF
      call mem_dealloc(CalphaT)

#else

      nsize = NBA*nocv*nocc
      call mem_alloc(CalphaT,nsize)               ! G_qj = C_qk B_kj 
      M = nocv*NBA         !rows of Output Matrix
      K = nocc             !summation dimension
      N = nocc             !columns of Output Matrix
      call dgemm('N','N',M,N,K,1.0E0_realk,CalphaG,M,Fkj,K,0.0E0_realk,CalphaT,M)
      !call ContractTwo4CenterF12IntegralsRI_V2X2(nBA,nocc,nocv,CalphaR,CalphaG,CalphaG,CalphaT,NBA2,EV2,EX2)

      call ContractTwo4CenterF12IntegralsRI_V2(nBA,nocc,nocv,CalphaR,CalphaG,NBA,EV2)
      call ContractTwo4CenterF12IntegralsRI_X2(nBA,nocc,nocv,CalphaG,CalphaT,EX2)
      call mem_dealloc(CalphaT)

#endif

      call LSTIMER('FULLRIMP2 F12:V2',TS2,TE2,DECinfo%output,ForcePrint)
      RestartBuffer(6) = EV2
      RestartBuffer(7) = EX2
      ComputeTerm(6) = .FALSE.
      ComputeTerm(7) = .FALSE.
      call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
   ELSE
      if(master)then
         EV2 = RestartBuffer(6) 
         EX2 = RestartBuffer(7) 
      else
         EV2 = 0.0E0_realk
         EX2 = 0.0E0_realk
      endif
   ENDIF

#ifdef VAR_MPI 

   lsmpibufferRIF12(6)=EV2      !we need to perform a MPI reduction at the end 
   lsmpibufferRIF12(7)=EX2      !we need to perform a MPI reduction at the end    
#else
   f12_energy = f12_energy + EV2
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V2,RI) = ',EV2       
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V2,RI) = ',EV2
   f12_energy = f12_energy  + EX2
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X2,RI) = ',EX2       
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X2,RI) = ',EX2
#endif

   !==========================================================
   !=                                                        =
   != V3:                 Rimjc*Gimjc                        =
   != V4:                 Rjmic*Gjmic                        =
   != The Coulomb Operator Int multiplied with               =
   != The Gaussian geminal operator g                        =
   != Dim: (nocc,noccfull,nocc,ncabsMO)  need 4 Calphas      =
   !=                                                        =
   !==========================================================
   nullify(CalphaGcabsMO)
   IF((ComputeTerm(20).OR.ComputeTerm(19)).OR.ComputeTerm(8))THEN
      intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
      intspec(2) = 'R' !Regular AO basis function on center 3
      intspec(3) = 'C' !CABS AO basis function on center 4
      intspec(4) = 'G' !The Gaussian geminal operator g
      intspec(5) = 'G' !The Gaussian geminal operator g
      !Unique: CalphaGcabsMO(NBA,nocc,ncabsMO)
      call Build_CalphaMO2(mylsitem,master,nbasis,ncabsAO,nAux,LUPRI,&
           & FORCEPRINT,wakeslaves,Co,nocc,MyMolecule%CMO_CABS,ncabsMO,& !Changed to Cfull due to CCSD
           & mynum,numnodesstd,CalphaGcabsMO,NBA,ABdecompG,ABdecompCreateG,intspec,use_bg_buf)
   ENDIF

   IF(DECinfo%F12Ccoupling)THEN 
      IF(ComputeTerm(20))THEN
         call mem_alloc(CalphaTmp,NBA*nocc*nvirt) 
         !CalphaTmp(NBA,nocc,nvirt) = CalphaGcabsMO(NBA,nocc,ncabsMO)*Fac(nvirt,ncabsMO)^T 
         M = NBA*nocc     !Rows of Output Matrix  
         N = nvirt        !Columns of Output Matrix 
         K = ncabsMO      !summation dimension 
         call DGEMM('N','T',M,N,K,1.0E0_realk,CalphaGcabsMO,M,Fac%elms,N,0.0E0_realk,CalphaTmp,M) 
         
         call mem_alloc(EpsOcc,nocc) 
         !$OMP PARALLEL DO DEFAULT(none) PRIVATE(I) & 
         !$OMP SHARED(nocc,MyMolecule,EpsOcc,offset) 
         do I=1,nocc 
            EpsOcc(I) = MyMolecule%oofock%elm2(I+offset,I+offset) 
         enddo
         !$OMP END PARALLEL DO 
         call mem_alloc(EpsVirt,nvirt) 
         !$OMP PARALLEL DO DEFAULT(none) PRIVATE(A) & 
         !$OMP SHARED(nvirt,MyMolecule,EpsVirt) 
         do A=1,nvirt 
            EpsVirt(A) = MyMolecule%vvfock%elm2(A,A) 
         enddo
         !$OMP END PARALLEL DO          

      call LSTIMER('START FULLRIMP2 F12:E_21C',TS2,TE2,DECinfo%output,ForcePrint)
#ifdef VAR_MPI 
         IF(wakeslaves)THEN
            E_21C = 0.0E0_realk
            DO inode = 1,numnodes
               nbuf1 = nAuxMPI(inode)
               NBA2 = nAuxMPI(inode)
               nsize = nbuf1*nocv*nocc
               nsize2 = nbuf1*nvirt*nocc
               IF(mynum.EQ.inode-1)THEN
                  !I Bcast My Own CalphaG
                  node = mynum            
                  IF(size(CalphaG).NE.nsize)call lsquit('MPI Bcast error in Full RIMP2F12 B1',-1)
                  call ls_mpibcast(CalphaG,nsize,node,infpar%lg_comm)   !CalphaTmp(NBA,nocv,nocc)
                  IF(size(CalphaTmp).NE.nsize2)call lsquit('MPI Bcast error in Full RIMP2F12 B2',-1)
                  call ls_mpibcast(CalphaTmp,nsize2,node,infpar%lg_comm) !CalphaTmp(NBA,nocc,nvirt)
                  Call FullRIMP2F12_CcouplingEnergyCont(NBA,nocc,nvirt,nocv,CalphaG,CalphaTmp,E_21Ctmp,EpsOcc,EpsVirt,offset) 
               ELSE
                  node = inode-1
                  !recieve
                  IF(use_bg_buf)THEN
                     call mem_pseudo_alloc(CalphaMPI,nsize)
                     call mem_pseudo_alloc(CalphaMPI2,nsize2)
                  ELSE
                     call mem_alloc(CalphaMPI,nsize)
                     call mem_alloc(CalphaMPI2,nsize2)
                  ENDIF
                  call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
                  call ls_mpibcast(CalphaMPI2,nsize2,node,infpar%lg_comm)
                  call FullRIMP2F12_CcouplingEnergyContMPI(NBA,nocc,nvirt,nocv,CalphaMPI,&
                       & CalphaMPI2,NBA2,CalphaG,CalphaTmp,E_21Ctmp,EpsOcc,EpsVirt,offset)
                  IF(use_bg_buf)THEN
                     call mem_pseudo_dealloc(CalphaMPI2)
                     call mem_pseudo_dealloc(CalphaMPI)
                  ELSE
                     call mem_dealloc(CalphaMPI)
                     call mem_dealloc(CalphaMPI2)
                  ENDIF
               ENDIF
               E_21C = E_21C + E_21Ctmp
            ENDDO
         ELSE
            Call FullRIMP2F12_CcouplingEnergyCont(NBA,nocc,nvirt,nocv,CalphaG,CalphaTmp,E_21C,EpsOcc,EpsVirt,offset) 
         ENDIF
#else
         Call FullRIMP2F12_CcouplingEnergyCont(NBA,nocc,nvirt,nocv,CalphaG,CalphaTmp,E_21C,EpsOcc,EpsVirt,offset) 

#endif      
         call LSTIMER('FULLRIMP2 F12:E_21C',TS2,TE2,DECinfo%output,ForcePrint)

         call mem_dealloc(CalphaTmp) 
         call mem_dealloc(EpsVirt) 
         call mem_dealloc(EpsOcc)      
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
      f12_energy = f12_energy + E_21C
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(CC,RI) = ',E_21C 
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(CC,RI) = ',E_21C 
#endif      
   ELSE
      RestartBuffer(20) = 0.0E0_realk
      ComputeTerm(20) = .FALSE.
   ENDIF

   IF(ComputeTerm(8).OR.ComputeTerm(9))THEN
      intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
      intspec(2) = 'R' !Regular AO basis function on center 3
      intspec(3) = 'C' !CABS AO basis function on center 4
      intspec(4) = 'C' !The Coulomb Operator
      intspec(5) = 'C' !The Coulomb Operator
      !Unique: CalphaRcabsMO(NBA,nocc,ncabsMO)
      call Build_CalphaMO2(mylsitem,master,nbasis,ncabsAO,nAux,LUPRI,&
           & FORCEPRINT,wakeslaves,Cfull,nocv,MyMolecule%CMO_CABS,ncabsMO,& !Changed to Cfull due to CCSDF12 !!!
           & mynum,numnodesstd,CalphaRcabsMO,NBA,ABdecompR,ABdecompCreateR,intspec,use_bg_buf)

      call LSTIMER('START FULLRIMP2 F12:EV3V4',TS2,TE2,DECinfo%output,ForcePrint)
#ifdef VAR_MPI 
      IF(wakeslaves)THEN
         EV3 = 0.0E0_realk
         EV4 = 0.0E0_realk
         DO inode = 1,numnodes
            nbuf1 = nAuxMPI(inode)
            NBA2 = nAuxMPI(inode)
            nsize = nbuf1*nocv*ncabsMO  !CalphaRcabsMO(NBA,nocv,ncabsMO)
            nsize2 = nbuf1*nocc*nocv    !CalphaR(NBA,nocc,nocv)
            IF(mynum.EQ.inode-1)THEN
               !I Bcast My Own CalphaG
               node = mynum            
               IF(size(CalphaRcabsMO).NE.nsize)call lsquit('MPI Bcast error in Full RIMP2F12 C1',-1)
               call ls_mpibcast(CalphaRcabsMO,nsize,node,infpar%lg_comm)   
               IF(size(CalphaR).NE.nsize2)call lsquit('MPI Bcast error in Full RIMP2F12 C2',-1)
               call ls_mpibcast(CalphaR,nsize2,node,infpar%lg_comm)        

               call ContractTwo4CenterF12IntegralsRI_V3V4(NBA,NBA,nocc,noccfull,ncabsMO,nocv,offset,&
                    & CalphaRcabsMO,CalphaGcabsMO,CalphaR,CalphaG,EV3tmp,EV4tmp)
            ELSE
               node = inode-1
               !recieve
               IF(use_bg_buf)THEN
                  call mem_pseudo_alloc(CalphaMPI,nsize)
                  call mem_pseudo_alloc(CalphaMPI2,nsize2)
               ELSE
                  call mem_alloc(CalphaMPI,nsize)
                  call mem_alloc(CalphaMPI2,nsize2)
               ENDIF
               call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
               call ls_mpibcast(CalphaMPI2,nsize2,node,infpar%lg_comm)
               call ContractTwo4CenterF12IntegralsRI_V3V4(NBA,NBA2,nocc,noccfull,ncabsMO,nocv,offset,&
                    & CalphaMPI,CalphaGcabsMO,CalphaMPI2,CalphaG,EV3tmp,EV4tmp)
               IF(use_bg_buf)THEN
                  call mem_pseudo_dealloc(CalphaMPI2)
                  call mem_pseudo_dealloc(CalphaMPI)
               ELSE
                  call mem_dealloc(CalphaMPI)
                  call mem_dealloc(CalphaMPI2)
               ENDIF
            ENDIF
            EV3 = EV3 + EV3tmp
            EV4 = EV4 + EV4tmp         
         ENDDO
      ELSE
         call ContractTwo4CenterF12IntegralsRI_V3V4(NBA,NBA,nocc,noccfull,ncabsMO,nocv,offset,&
              & CalphaRcabsMO,CalphaGcabsMO,CalphaR,CalphaG,EV3,EV4)         
      ENDIF
#else
      !Do on GPU (Async)
      call ContractTwo4CenterF12IntegralsRI_V3V4(NBA,NBA,nocc,noccfull,ncabsMO,nocv,offset,&
         & CalphaRcabsMO,CalphaGcabsMO,CalphaR,CalphaG,EV3,EV4)   

#endif
      call LSTIMER('FULLRIMP2 F12:EV3V4',TS2,TE2,DECinfo%output,ForcePrint)

      call mem_dealloc(CalphaRcabsMO)
      RestartBuffer(8) = EV3
      RestartBuffer(9) = EV4
      ComputeTerm(8) = .FALSE.
      ComputeTerm(9) = .FALSE.
      call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
   ELSE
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
   f12_energy = f12_energy  + EV3 + EV4
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V3,RI) = ',EV3       
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V4,RI) = ',EV4       
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V3,RI) = ',EV3       
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V4,RI) = ',EV4       
#endif
   
   IF(associated(ABdecompR))THEN
      call mem_dealloc(ABdecompR)
   ENDIF
   
   !==========================================================
   !=                                                        =
   != C1C2:     Caibj = (Gcibj*Fac + Gcjai*Fcb)*Taibj          =
   !=                                                        = 
   !========================================================== 

if(.NOT. DECinfo%RIF12) then

   IF(ComputeTerm(10))THEN
      m = NBA*nocc       
      k = ncabsMO         ! D_ia = A_ic F_ca
      n = nvirt           
      !C(alpha*i,ncabsMO)*F(cabsMO,nvirt)
      nsize = nBA*nocc*nvirt
      call mem_alloc(CalphaT, nsize)
      call dgemm('N','T',m,n,k,1.0E0_realk,CalphaGcabsMO,m,Fac%elms,n,0.0E0_realk,CalphaT,m)

      call LSTIMER('START FULLRIMP2 F12:EC1C2',TS2,TE2,DECinfo%output,ForcePrint)
#ifdef VAR_MPI 
      IF(wakeslaves)THEN
         EC1C2 = 0.0E0_realk
         DO inode = 1,numnodes
            nbuf1 = nAuxMPI(inode)
            NBA2 = nAuxMPI(inode)
            nsize = nbuf1*nocc*nocv     !Needed CalphaR(NBA,nvirt,nocc) have CalphaR(NBA,nocc,nocv)
            IF(mynum.EQ.inode-1)THEN
               !I Bcast My Own CalphaG
               node = mynum            
               IF(size(CalphaR).NE.nsize)call lsquit('MPI Bcast error in Full RIMP2F12 D',-1)
               call ls_mpibcast(CalphaR,nsize,node,infpar%lg_comm)        
               call ContractTwo4CenterF12IntegralsRI_C1C2(MyMolecule,offset,nBA,nocc,nvirt,&
                    & CalphaG,CalphaT,CalphaR,nocv,noccfull,NBA,EC1C2tmp)
            ELSE
               node = inode-1
               !recieve
               IF(use_bg_buf)THEN
                  call mem_pseudo_alloc(CalphaMPI,nsize)
               ELSE
                  call mem_alloc(CalphaMPI,nsize)
               ENDIF
               call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
               call ContractTwo4CenterF12IntegralsRI_C1C2(MyMolecule,offset,nBA,nocc,nvirt,&
                    & CalphaG,CalphaT,CalphaMPI,nocv,noccfull,NBA2,EC1C2tmp)
               IF(use_bg_buf)THEN
                  call mem_pseudo_dealloc(CalphaMPI)
               ELSE
                  call mem_dealloc(CalphaMPI)
               ENDIF
            ENDIF
            EC1C2 = EC1C2 + EC1C2tmp
         ENDDO
      ELSE
         call ContractTwo4CenterF12IntegralsRI_C1C2(MyMolecule,offset,nBA,nocc,nvirt,CalphaG,&
              & CalphaT,CalphaR,nocv,noccfull,NBA,EC1C2)
      ENDIF
#else
      call ContractTwo4CenterF12IntegralsRI_C1C2(MyMolecule,offset,nBA,nocc,nvirt,CalphaG,&
           & CalphaT,CalphaR,nocv,noccfull,NBA,EC1C2)
#endif
      call LSTIMER('FULLRIMP2 F12:EC1C2',TS2,TE2,DECinfo%output,ForcePrint)
      call mem_dealloc(CalphaT)
      RestartBuffer(10) = EC1C2
      ComputeTerm(10) = .FALSE.
      call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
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
   f12_energy = f12_energy + EC1C2
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(C1C2,RI) = ', EC1C2
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(C1C2,RI) = ', EC1C2
#endif

endif

   IF(associated(CalphaR))THEN
      call mem_dealloc(CalphaR)
   ENDIF
   
   !==========================================================
   !=                                                        =
   != X3:         Step 3  Gimjc*Gimjc                        =
   != X4:         Step 4  Gjmic*Gjmic                        =
   != The Coulomb Operator Int multiplied with               =
   != The Gaussian geminal operator g                        =
   != Dim: (nocc,noccfull,nocc,ncabsMO)  need 4 Calphas      =
   !=                                                        =
   !==========================================================
   !Replaced CalphaCocc(NBA,noccfull,nocc) with a subset of CalphaG(NBA,nocv,nocc)

   IF(ComputeTerm(11).OR.ComputeTerm(12))THEN
      !Do on GPU (Async) while the CPU starts calculating the next fitting Coef.
      nsize = NBA*nocv*nocc
      call mem_alloc(CalphaT,nsize)
      M = NBA*nocv         !rows of Output Matrix
      K = nocc             !summation dimension
      N = nocc             !columns of Output Matrix
      call dgemm('N','N',M,N,K,1.0E0_realk,CalphaG,M,Fkj,K,0.0E0_realk,CalphaT,M)
      
      nsize = NBA*nocc*ncabsMO
      call mem_alloc(CalphaP,nsize)
      M = NBA       !rows of Output Matrix
      K = nocc      !summation dimension
      N = nocc      !columns of Output Matrix
      !CalphaP(NBA,nocc,cabsMO) = CalphaGcabsMO(NBA,nocc,ncabsMO)*Fkj(nocc,nocc)
      DO i=1,ncabsMO
         j=1+(i-1)*NBA*nocc
         call dgemm('N','N',M,N,K,1.0E0_realk,CalphaGcabsMO(j),M,Fkj,K,0.0E0_realk,CalphaP(j),M)
      ENDDO

      call LSTIMER('START FULLRIMP2 F12:EX3X4',TS2,TE2,DECinfo%output,ForcePrint)
#ifdef VAR_MPI 
      IF(wakeslaves)THEN
         EX3 = 0.0E0_realk
         EX4 = 0.0E0_realk
         DO inode = 1,numnodes
            nbuf1 = nAuxMPI(inode)
            NBA2 = nAuxMPI(inode)
            nsize = nbuf1*nocc*ncabsMO     !CalphaGcabsMO(NBA,nocc,ncabsMO) 
            nsize2 = nbuf1*nocv*nocc       !CalphaG(NBA,nocv,nocc) 
            IF(mynum.EQ.inode-1)THEN
               !I Bcast My Own CalphaG
               node = mynum            
               IF(size(CalphaGcabsMO).NE.nsize)call lsquit('MPI Bcast error in Full RIMP2F12 E1',-1)
               call ls_mpibcast(CalphaGcabsMO,nsize,node,infpar%lg_comm)
               IF(size(CalphaG).NE.nsize2)call lsquit('MPI Bcast error in Full RIMP2F12 E2',-1)
               call ls_mpibcast(CalphaG,nsize2,node,infpar%lg_comm)
               call ContractTwo4CenterF12IntegralsRI_X3X4(NBA,nocc,noccfull,ncabsMO,&
                    & CalphaGcabsMO,CalphaG,CalphaT,CalphaP,EX3tmp,EX4tmp,nocv)
            ELSE
               node = inode-1
               !recieve
               IF(use_bg_buf)THEN
                  call mem_pseudo_alloc(CalphaMPI,nsize) 
                  call mem_pseudo_alloc(CalphaMPI2,nsize2)
               ELSE
                  call mem_alloc(CalphaMPI,nsize)
                  call mem_alloc(CalphaMPI2,nsize2)
               ENDIF
               call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
               call ls_mpibcast(CalphaMPI2,nsize2,node,infpar%lg_comm)
               call ContractTwo4CenterF12IntegralsRI_X3X4MPI(NBA,nocc,noccfull,ncabsMO,&
                    & CalphaMPI,CalphaMPI2,NBA2,&
                    & CalphaGcabsMO,CalphaG,CalphaT,CalphaP,EX3tmp,EX4tmp,nocv)
               IF(use_bg_buf)THEN
                  call mem_pseudo_dealloc(CalphaMPI2)
                  call mem_pseudo_dealloc(CalphaMPI)
               ELSE
                  call mem_dealloc(CalphaMPI)
                  call mem_dealloc(CalphaMPI2)
               ENDIF
            ENDIF
            EX3 = EX3 + EX3tmp
            EX4 = EX4 + EX4tmp         
         ENDDO
      ELSE
         call ContractTwo4CenterF12IntegralsRI_X3X4(NBA,nocc,noccfull,ncabsMO,&
              & CalphaGcabsMO,CalphaG,CalphaT,CalphaP,EX3,EX4,nocv)
      ENDIF
#else
      !Do on GPU (Async) while the CPU starts calculating the next fitting Coef.
      call ContractTwo4CenterF12IntegralsRI_X3X4(NBA,nocc,noccfull,ncabsMO,&
           & CalphaGcabsMO,CalphaG,CalphaT,CalphaP,EX3,EX4,nocv)
#endif
      call LSTIMER('FULLRIMP2 F12:EX3X4',TS2,TE2,DECinfo%output,ForcePrint)

      call mem_dealloc(CalphaT)
      call mem_dealloc(CalphaP)
      RestartBuffer(11) = EX3
      RestartBuffer(12) = EX4
      ComputeTerm(11) = .FALSE.
      ComputeTerm(12) = .FALSE.
      call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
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
   f12_energy = f12_energy  + EX3 + EX4
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X3,RI) = ',EX3
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X4,RI) = ',EX4
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X3,RI) = ',EX3
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X4,RI) = ',EX4
#endif

   call LSTIMER('FULLRIMP2 F12:Step2',TS2,TE2,DECinfo%output,ForcePrint)

   !=================================================================
   != Step 3: The remaining B terms                                 =
   !=================================================================
   IF((ComputeTerm(13).OR.ComputeTerm(14)).OR.ComputeTerm(18))THEN
      intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
      intspec(2) = 'R' !Regular AO basis function on center 3
      intspec(3) = 'C' !Regular AO basis function on center 4
      intspec(4) = 'G' !The f12 Operator
      intspec(5) = 'G' !The f12 Operator   
      !Unique CalphaGcabsAO(NBA,nocc,ncabsAO) 
      call Build_CalphaMO2(mylsitem,master,nbasis,ncabsAO,nAux,LUPRI,&
           & FORCEPRINT,wakeslaves,Co,nocc,mymolecule%CMO_RI,ncabsAO,&
           & mynum,numnodesstd,CalphaGcabsAO,NBA,ABdecompG,&
           & ABdecompCreateG,intspec,use_bg_buf)
      ENDIF
   !==============================================================
   !=  B4: (ir|f12|jt)Kst(ir|f12|js)      (r,s,t=CabsAO)         =
   !==============================================================
   nsize = nBA*nocc*ncabsAO
   call mem_alloc(CalphaT, nsize)
   IF(ComputeTerm(13))THEN
      m =  nBA*nocc                    ! C_mn = A_mk B_kn
      k =  ncabsAO
      n =  ncabsAO   
      !Do on GPU (Async)
      call dgemm('N','N',m,n,k,1.0E0_realk,CalphaGcabsAO,m,Krr%elms,k,0.0E0_realk,CalphaT,m)
      !Do on GPU (Async)
      call GeneralTwo4CenterF12RICoef1112(nBA,CalphaGcabsAO,nocc,ncabsAO,CalphaT,nocc,ncabsAO,&
           & EB4,noccfull,wakeslaves,use_bg_buf,numnodesstd,nAuxMPI,mynum,F12RIB4)
      RestartBuffer(13) = EB4
      ComputeTerm(13) = .FALSE.
      call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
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
   f12_energy = f12_energy  + EB4
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B4,RI) = ',EB4
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B4,RI) = ', EB4
#endif

   call LSTIMER('FULLRIMP2 F12:B4',TS2,TE2,DECinfo%output,ForcePrint)

   !==============================================================
   !=  B5: (ir|f12|jm)Fsr(si|f12|mj)        (r,s=CabsAO)         =
   !==============================================================   
   !We need CalphaG(NBA,nocc,noccfull) but this is a subset of CalphaG(NBA,nocv,nocc)
   IF(ComputeTerm(14))THEN
      nsize = nBA*nocc*ncabsAO
      IF(nsize.GT.size(CalphaT))THEN
         call mem_dealloc(CalphaT)
         call mem_alloc(CalphaT,nsize)
      ENDIF
      m =  nBA*nocc                    ! D_jq = C_jp F_qp
      k =  ncabsAO
      n =  ncabsAO
      !Do on GPU (Async)
      call dgemm('N','N',m,n,k,1.0E0_realk,CalphaGcabsAO,m,Frr%elms,k,0.0E0_realk,CalphaT,m)
      !Do on GPU (Async)
      call GeneralTwo4CenterF12RICoef1223(nBA,&
         & CalphaT,nocc,ncabsAO,CalphaG,nocv,nocc,&
         & CalphaGcabsAO,nocc,ncabsAO,EB5,noccfull,wakeslaves,use_bg_buf,&
         & numnodesstd,nAuxMPI,mynum,F12RIB5,F12RIB5MPI)      
      RestartBuffer(14) = EB5
      ComputeTerm(14) = .FALSE.
      call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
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
   f12_energy = f12_energy  + EB5
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B5,RI) = ',EB5
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B5,RI) = ', EB5
#endif
   
   call LSTIMER('FULLRIMP2 F12:B5',TS2,TE2,DECinfo%output,ForcePrint)

   !==============================================================
   !=  B6: (ip|f12|ja)Fqp(qi|f12|aj)                             =
   !==============================================================
   !> Dgemm 
   !Replaced CalphaP(NBA,nocc,nocv) with CalphaG(NBA,nocv,nocc)
   IF(ComputeTerm(15))THEN
      nsize = nBA*nocc*nocv
      IF(nsize.GT.size(CalphaT))THEN
         call mem_dealloc(CalphaT)
         call mem_alloc(CalphaT,nsize)
      ENDIF
      m =  nBA
      k =  nocv
      n =  nocv
      !Do on GPU (Async)
      do i=1,nocc
         j=1+(i-1)*NBA*nocv
         call dgemm('N','N',m,n,k,1.0E0_realk,CalphaG(j),m,Fpp%elms,k,0.0E0_realk,CalphaT(j),m)
      enddo      
      call GeneralTwo4CenterF12RICoef1112(nBA,CalphaG,nocv,nocc,CalphaT,nocv,nocc,&
           & EB6,noccfull,wakeslaves,use_bg_buf,numnodesstd,nAuxMPI,mynum,F12RIB6)
      RestartBuffer(15) = EB6
      ComputeTerm(15) = .FALSE.
      call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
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
   f12_energy = f12_energy  + EB6
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B6,RI) = ',EB6
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B6,RI) = ', EB6
#endif
   
   call LSTIMER('FULLRIMP2 F12:B6',TS2,TE2,DECinfo%output,ForcePrint)
   
   !==============================================================
   !=  B7: (ic|f12|jm)Fnm(ci|F12|nj)                             =
   !==============================================================
   IF(ComputeTerm(17))THEN
      nsize = nBA*noccfull*nocc
      IF(nsize.GT.size(CalphaT))THEN
         call mem_dealloc(CalphaT)
         call mem_alloc(CalphaT,nsize)
      ENDIF
      
      m =  nBA
      k =  noccfull
      n =  noccfull
      do i=1,nocc
         j=1+(i-1)*NBA*nocv
         l=1+(i-1)*NBA*noccfull
         !CalphaT(nBA,noccfull,i)=CalphaG(NBA,1:noccfull,i)*Fmm(noccfull,noccfull)
         call dgemm('N','N',m,n,k,1.0E0_realk,CalphaG(j),m,Fmm%elms,k,0.0E0_realk,CalphaT(l),m)
      enddo
      
      call GeneralTwo4CenterF12RICoef1223(nBA,&
           & CalphaT,noccfull,nocc,CalphaGcabsMO,nocc,ncabsMO,&
           & CalphaG,nocv,nocc,EB7,offset,wakeslaves,use_bg_buf,&
           & numnodesstd,nAuxMPI,mynum,F12RIB7,F12RIB7MPI)   
      RestartBuffer(17) = EB7
      ComputeTerm(17) = .FALSE.
      call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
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
   f12_energy = f12_energy  + EB7
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B7,RI) = ',EB7
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B7,RI) = ', EB7
#endif
   
   call LSTIMER('FULLRIMP2 F12:B7',TS2,TE2,DECinfo%output,ForcePrint)

   !==============================================================
   !=  B8: (ic|f12|jm)Frm(ci|f12|rj)                             =
   !==============================================================
   IF(ComputeTerm(18))THEN
      nsize = nBA*nocc*noccfull
      IF(nsize.GT.size(CalphaT))THEN
         call mem_dealloc(CalphaT)
         call mem_alloc(CalphaT,nsize)
      ENDIF
      m =  nBA*nocc                    ! D_jm = C_jr F_rm
      k =  ncabsAO
      n =  noccfull
      !NB! Changed T to N, dont think it will matter but...
      call dgemm('N','N',m,n,k,1.0E0_realk,CalphaGcabsAO,m,Frm%elms,k,0.0E0_realk,CalphaT,m)
      call mem_dealloc(CalphaGcabsAO)
      call GeneralTwo4CenterF12RICoef1223(nBA,CalphaG,nocv,nocc,CalphaGcabsMO,nocc,ncabsMO,&
           & CalphaT,nocc,noccfull,EB8,noccfull,wakeslaves,use_bg_buf,numnodesstd,&
           & nAuxMPI,mynum,F12RIB8,F12RIB8MPI)
      RestartBuffer(18) = EB8
      ComputeTerm(18) = .FALSE.
      call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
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
   f12_energy = f12_energy  + EB8
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B8,RI) = ', EB8
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B8,RI) = ', EB8
#endif

   call LSTIMER('FULLRIMP2 F12:B8',TS2,TE2,DECinfo%output,ForcePrint)

   !==============================================================
   !=  B9: (ip|f12|ja)Fcp(ci|f12|aj)                             =
   !==============================================================
   IF(ComputeTerm(19))THEN   
      !> Dgemm 
      nsize = nBA*nocc*nocv
      IF(nsize.GT.size(CalphaT))THEN
         call mem_dealloc(CalphaT)
         call mem_alloc(CalphaT,nsize)
      ENDIF
      m =  nBA*nocc                    ! D_jp = C_jc F_cp
      k =  ncabsMO   
      n =  nocv
      call dgemm('N','N',m,n,k,1.0E0_realk,CalphaGcabsMO,m,Fcp%elms,k,0.0E0_realk,CalphaT,m)
      call mem_dealloc(CalphaGcabsMO)
      call GeneralTwo4CenterF12RICoef1112(nBA,CalphaG,nocv,nocc,CalphaT,nocc,nocv,&
           & EB9,noccfull,wakeslaves,use_bg_buf,numnodesstd,nAuxMPI,mynum,F12RIB9)
      RestartBuffer(19) = EB9
      ComputeTerm(19) = .FALSE.
      call WriteFULLRIMP2F12RestartInfo(ComputeTerm,RestartBuffer,nTerms,master)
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
   f12_energy = f12_energy  + EB9
   WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B9,RI) = ', EB9
   WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B9,RI) = ', EB9
#endif

   call LSTIMER('FULLRIMP2 F12:B9',TS2,TE2,DECinfo%output,ForcePrint)

   call mem_dealloc(CalphaT)
   IF(associated(CalphaG))THEN
      call mem_dealloc(CalphaG)
   ENDIF
   call mem_dealloc(ABdecompG)
   
   call mem_dealloc(Fkj)
   
   call LSTIMER('FULLRIMP2 F12:Step3',TS2,TE2,DECinfo%output,ForcePrint)
   CALL LSTIMER('STOP FULL RIMP2F12: ',TS,TE,DECINFO%OUTPUT,FORCEPRINT)

    !==============================================================
    !=                                                            =
    != Implementation of CCSD(2)_R12                              =
    !=                                                            =
    !==============================================================

    WRITE(DECinfo%output,*) "Memory statistics after RIMP2F12:"
    call stats_globalmem(DECinfo%output)

    if(DECinfo%RIF12) then

#ifdef VAR_MPI
       if(infpar%mynum .NE. 0) then
          !call mem_pseudo_alloc(ccsd_Tai,nvirt*nocc)
          !call mem_pseudo_alloc(ccsd_Taibj,nvirt*nocc*nvirt*nocc)
          call tensor_init(Tai,[nvirt,nocc],2)
          call tensor_init(Taibj,[nvirt,nocc,nvirt,nocc],4)
       endif

       call ls_mpibcast(Tai%elm2,nvirt,nocc,infpar%master,infpar%lg_comm)
       call ls_mpibcast(Taibj%elm4,nvirt,nocc,nvirt,nocc,infpar%master,infpar%lg_comm)
#endif

       call LSTIMER('START FULL RI CCSD(2)_/F12: ',TS,TE,DECinfo%output,ForcePrint)
       call LSTIMER('START FULLRICCSD(2)_/F12 V1a:',TS2,TE2,DECinfo%output,ForcePrint)

       !==============================================================
       != Term v1a: Vij^ab_v1a = Fijab                               =
       !==============================================================
       intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
       intspec(2) = 'R' !Regular AO basis function on center 3
       intspec(3) = 'R' !Regular AO basis function on center 4
       intspec(4) = 'F' !The Gaussian geminal divided by the Coulomb operator g/r12 (GGemCouOperator)
       intspec(5) = 'F' !The Gaussian geminal divided by the Coulomb operator g/r12 (GGemCouOperator)

       call mem_alloc(ABdecompF,nAux,nAux)
       ABdecompCreateF = .TRUE.
       call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,FORCEPRINT, &
       & wakeslaves,Co,nocc,Cfull,nocv,mynum,numnodesstd,CalphaF,NBA,ABdecompF,&
       & ABdecompCreateF,intspec,use_bg_buf)
       call mem_dealloc(ABdecompF)
       ABdecompCreateF = .FALSE.

       call ContractOne4CenterF12IntegralsRI_V1a(NBA,nocc,nvirt,nocv,noccfull,CalphaF,Taibj%elm4,EV1a)

#ifdef VAR_MPI 
      lsmpibufferRIF12(21)= EV1a       !we need to perform a MPI reduction at the end 
#else
      f12_energy = f12_energy  + EV1a
      WRITE(*,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV1a = ', EV1a
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV1a = ', EV1a
#endif   

       call LSTIMER('FULLRICCSD(2)_/F12 V1a:',TS2,TE2,DECinfo%output,ForcePrint)
       WRITE(DECinfo%output,*) "Memory statistics after V1a:"
       call stats_globalmem(DECinfo%output)

       !==============================================================
       != Term v2a: Vij^ab_v2a = Gijpq * Rpqab  G = r12^-1,  R = f12 =
       !==============================================================
       call mem_alloc(ABdecompR,nAux,nAux)
       ABdecompCreateR = .TRUE.
       intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
       intspec(2) = 'R' !Regular AO basis function on center 3
       intspec(3) = 'R' !Regular AO basis function on center 4
       intspec(4) = 'C' !Regular Coulomb operator 1/r12
       intspec(5) = 'C' !The metric operator = Regular Coulomb operator 1/r12
       !Build the G coefficient of Eq. 90 of J Comput Chem 32: 2492–2513, 2011
       !Unique: CalphaR(NBA,nocv,nvirt)

       call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,&
       & FORCEPRINT,wakeslaves,Cfull,nocv,Cfull,nocv,&
       & mynum,numnodesstd,CalphaR,NBA,ABdecompR,ABdecompCreateR,intspec,use_bg_buf)
       ABdecompCreateR = .FALSE.
       call mem_dealloc(ABdecompR)

       call mem_alloc(ABdecompG,nAux,nAux)
       ABdecompCreateG = .TRUE.
       intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
       intspec(2) = 'R' !Regular AO basis function on center 3
       intspec(3) = 'R' !Regular AO basis function on center 4
       intspec(4) = 'G' !The Gaussian geminal operator g
       intspec(5) = 'G' !The Gaussian geminal operator g
       !Unique: CalphaG(NBA,nocv,nocc)
       call Build_CalphaMO2(mylsitem,master,nbasis,nbasis,nAux,LUPRI,&
       & FORCEPRINT,wakeslaves,Co,nocc,Cfull,nocv,&
       & mynum,numnodesstd,CalphaG,NBA,ABdecompG,ABdecompCreateG,intspec,use_bg_buf)
       ABdecompCreateG = .FALSE.
       call mem_dealloc(ABdecompG)
       
#ifdef VAR_MPI
    IF(wakeslaves)THEN
       EV2a = 0.0E0_realk
       DO inode = 1,numnodes
          nbuf1 = nAuxMPI(inode)
          NBA2 =  nAuxMPI(inode)
          !Warning CalphaG have dimension (nbuf1*nocc*nocv) but we only need the first
          !part - we need (nbuf1*nocc*nocv)
          nsize = nbuf1*nocc*nocv
          IF(mynum.EQ.inode-1)THEN
             !I Bcast My Own CalphaG
             node = mynum
             ! IF(size(CalphaG).NE.nsize)call lsquit('MPI Bcast error in DEC RIMP2F12 A',-1)
             call ls_mpibcast(CalphaG,nsize,node,infpar%lg_comm)
             call ContractTwo4CenterF12IntegralsRI_V2a(nBA,nBA2,offset,nocc,nvirt,nocv & 
              &,noccfull,CalphaR,CalphaG,Taibj%elm4,EV2atmp)
          ELSE
             node = inode-1
             !recieve
             IF(use_bg_buf)THEN
                call mem_pseudo_alloc(CalphaMPI,nsize)
             ELSE
                call mem_alloc(CalphaMPI,nsize)
             ENDIF
             call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
             call ContractTwo4CenterF12IntegralsRI_V2a(nBA,nBA2,offset,nocc,nvirt,nocv & 
              &,noccfull,CalphaR,CalphaMPI,Taibj%elm4,EV2atmp)
             IF(use_bg_buf)THEN
                call mem_pseudo_dealloc(CalphaMPI)
             ELSE
                call mem_dealloc(CalphaMPI)
             ENDIF
          ENDIF
          EV2a = EV2a + EV2atmp
       ENDDO
    ELSE
     call ContractTwo4CenterF12IntegralsRI_V2a(nBA,nBA,offset,nocc,nvirt,nocv & 
              &,noccfull,CalphaR,CalphaG,Taibj%elm4,EV2a)
    ENDIF
    lsmpibufferRIF12(22)=EV2a      !we need to perform a MPI reduction at the end 
#else
     call ContractTwo4CenterF12IntegralsRI_V2a(nBA,nBA,offset,nocc,nvirt,nocv & 
              &,noccfull,CalphaR,CalphaG,Taibj%elm4,EV2a)
     WRITE(*,'(A50,F20.13)')'RI CCSD(2)_F12 Energy contribution: EV2a = ', EV2a
     WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RI CCSD(2)_F12 Energy contribution: EV2a = ', EV2a
     f12_energy = f12_energy + EV2a
#endif 
       
       call LSTIMER('FULLRICCSD(2)_/F12 V2a:',TS2,TE2,DECinfo%output,ForcePrint)
       WRITE(DECinfo%output,*) "Memory statistics after V2a:"
       call stats_globalmem(DECinfo%output)

       !==============================================================
       != Term v3a+v4a: Vij^ab_v3av4a = Gijmc * Rmcab                =
       !==============================================================
       call mem_alloc(ABdecompR,nAux,nAux)
       ABdecompCreateR = .TRUE.
       intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
       intspec(2) = 'R' !Regular AO basis function on center 3
       intspec(3) = 'C' !CABS AO basis function on center 4
       intspec(4) = 'C' !The Coulomb Operator
       intspec(5) = 'C' !The Coulomb Operator
       !Unique: CalphaRcabsMO(NBA,ncabsMO,nocc)
       call Build_CalphaMO2(mylsitem,master,nbasis,ncabsAO,nAux,LUPRI,&
       & FORCEPRINT,wakeslaves,Cfull,nocv,MyMolecule%CMO_CABS,ncabsMO,&
       & mynum,numnodesstd,CalphaRcabsMO,NBA,ABdecompR,ABdecompCreateR,intspec,use_bg_buf)
       call mem_dealloc(ABdecompR)

       call mem_alloc(ABdecompG,nAux,nAux)
       ABdecompCreateG = .TRUE.
       intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
       intspec(2) = 'R' !Regular AO basis function on center 3
       intspec(3) = 'C' !CABS AO basis function on center 4
       intspec(4) = 'G' !The Gaussian geminal operator g
       intspec(5) = 'G' !The Gaussian geminal operator g
       !Unique: CalphaGcabsMO(NBA,nocc,ncabsMO)
       call Build_CalphaMO2(mylsitem,master,nbasis,ncabsAO,nAux,LUPRI,&
       & FORCEPRINT,wakeslaves,Co,nocc,MyMolecule%CMO_CABS,ncabsMO,& 
       & mynum,numnodesstd,CalphaGcabsMO,NBA,ABdecompG,ABdecompCreateG,intspec,use_bg_buf)
       ABdecompCreateG = .FALSE.
       call mem_dealloc(ABdecompG)

#ifdef VAR_MPI  
   IF(wakeslaves)THEN 
      EV3a = 0.0E0_realk 
      EV4a = 0.0E0_realk 
      DO inode = 1,numnodes 
         nbuf1 = nAuxMPI(inode) 
         NBA2  = nAuxMPI(inode) 
         nsize  = nbuf1*nocv*ncabsMO    !CalphaRcabsMO(NBA,nocc,ncabsMO) 
         nsize2 = nbuf1*nocv*nocv       !CalphaR(NBA,nocv,nocv) 
         IF(mynum.EQ.inode-1)THEN 
            !I Bcast My Own CalphaG 
            node = mynum 
            IF(size(CalphaRcabsMO).NE.nsize)call lsquit('MPI Bcast error in DEC RIMP2F12 C1',-1) 
            call ls_mpibcast(CalphaRcabsMO,nsize,node,infpar%lg_comm) 
            IF(size(CalphaR).NE.nsize2)call lsquit('MPI Bcast error in DEC RIMP2F12 C2',-1) 
            call ls_mpibcast(CalphaR,nsize2,node,infpar%lg_comm) 
            call ContractTwo4CenterF12IntegralsRI_V3aV4a(NBA,NBA,nocc,nvirt,nocv,noccfull,ncabsMO,& 
               & CalphaRcabsMO,CalphaGcabsMO,CalphaR,CalphaG,Taibj%elm4,EV3atmp,EV4atmp) 
         ELSE 
            node = inode-1 
            !recieve 
            IF(use_bg_buf)THEN 
               call mem_pseudo_alloc(CalphaMPI,nsize) 
               call mem_pseudo_alloc(CalphaMPI2,nsize2) 
            ELSE 
               call mem_alloc(CalphaMPI,nsize) 
               call mem_alloc(CalphaMPI2,nsize2) 
            ENDIF 
            call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm) 
            call ls_mpibcast(CalphaMPI2,nsize2,node,infpar%lg_comm) 
            call ContractTwo4CenterF12IntegralsRI_V3aV4a(NBA,NBA2,nocc,nvirt,nocv,noccfull,ncabsMO,& 
               & CalphaMPI,CalphaGcabsMO,CalphaMPI2,CalphaG,Taibj%elm4,EV3atmp,EV4atmp)
            IF(use_bg_buf)THEN
               call mem_pseudo_dealloc(CalphaMPI2)
               call mem_pseudo_dealloc(CalphaMPI)
            ELSE
               call mem_dealloc(CalphaMPI)
               call mem_dealloc(CalphaMPI2)
            ENDIF
         ENDIF
         EV3a = EV3a + EV3atmp
         EV4a = EV4a + EV4atmp
      ENDDO
   ELSE
      call ContractTwo4CenterF12IntegralsRI_V3aV4a(NBA,NBA,nocc,nvirt,nocv,noccfull,ncabsMO,&
      & CalphaRcabsMO,CalphaGcabsMO,CalphaR,CalphaG,Taibj%elm4,EV3a,EV4a)
   ENDIF

   lsmpibufferRIF12(23)=EV3a      !we need to perform a MPI reduction at the end 
   lsmpibufferRIF12(24)=EV4a      !we need to perform a MPI reduction at the end 
#else
       call ContractTwo4CenterF12IntegralsRI_V3aV4a(NBA,NBA,nocc,nvirt,nocv,noccfull,ncabsMO,&
       & CalphaRcabsMO,CalphaGcabsMO,CalphaR,CalphaG,Taibj%elm4,EV3a,EV4a)   
       WRITE(*,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV3a = ', EV3a
       WRITE(*,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV4a = ', EV4a
       WRITE(DECinfo%output,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV3a = ', EV3a
       WRITE(DECinfo%output,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV4a = ', EV4a
       f12_energy = f12_energy  + EV3a + EV4a
#endif

       call LSTIMER('FULLRICCSD(2)_/F12 V3aV4a:',TS2,TE2,DECinfo%output,ForcePrint)
       WRITE(DECinfo%output,*) "Memory statistics after V3aV4a:"
       call stats_globalmem(DECinfo%output)

       !==============================================================
       != Term C-term: Cij^ab = Xijab + Xjiba                        =
       !==============================================================
       m = NBA*nocc       
       k = ncabsMO         ! T_ia = A_ic F_ac^T
       n = nvirt           
       nsize = nBA*nocc*nvirt
       call mem_alloc(CalphaT, nsize)
       call dgemm('N','T',m,n,k,1.0E0_realk,CalphaGcabsMO,m,Fac%elms,n,0.0E0_realk,CalphaT,m)
       call ContractTwo4CenterF12IntegralsRI_C1aC2a(nBA,nocc,nvirt,nocv,noccfull,CalphaG,CalphaT,Taibj%elm4,ECijab)
#ifdef VAR_MPI 
      lsmpibufferRIF12(25)=ECijab
#else
      f12_energy = f12_energy  + ECijab
       WRITE(*,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: ECijab = ', ECijab
       WRITE(DECinfo%output,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: ECijab = ', ECijab
#endif 
       call mem_dealloc(CalphaT)
       call LSTIMER('FULLRICCSD(2)_/F12 Cijab:',TS2,TE2,DECinfo%output,ForcePrint)
       WRITE(DECinfo%output,*) "Memory statistics after Cijab:"
       call stats_globalmem(DECinfo%output)

       !==============================================================
       != Term v1b: Vij^ia_1b = Fijia                                =
       !==============================================================
       call ContractOne4CenterF12IntegralsRI_V1b(NBA,offset,nocc,nvirt,nocv,noccfull,CalphaF,Tai%elm2,EV1b)

#ifdef VAR_MPI 
       lsmpibufferRIF12(26)=EV1b
#else
       f12_energy = f12_energy  + EV1b
       WRITE(*,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV1b = ', EV1b
       WRITE(DECinfo%output,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV1b = ', EV1b
#endif     

       call LSTIMER('FULLRICCSD(2)_/F12 V1b:',TS2,TE2,DECinfo%output,ForcePrint)
       WRITE(DECinfo%output,*) "Memory statistics after V1b:"
       call stats_globalmem(DECinfo%output)

       !==============================================================
       != Term v2b: Vij^ia_2b = Fijia                                =
       !==============================================================

#ifdef VAR_MPI
    IF(wakeslaves)THEN
       EV2b = 0.0E0_realk
       DO inode = 1,numnodes
          nbuf1 = nAuxMPI(inode)
          NBA2 =  nAuxMPI(inode)
          !Warning CalphaG have dimension (nbuf1*noccEOS*noccAOS) but we only need the first
          !part - we need (nbuf1*noccEOS*nocvAOS)
          nsize = nbuf1*nocc*nocv
          IF(mynum.EQ.inode-1)THEN
             !I Bcast My Own CalphaG
             node = mynum
             !IF(size(CalphaG).NE.nsize)call lsquit('MPI Bcast error in DEC RIMP2F12 A',-1)
             call ls_mpibcast(CalphaG,nsize,node,infpar%lg_comm)
             call ContractTwo4CenterF12IntegralsRI_V2b(nBA,nBA2,offset,nocc,nvirt,nocv &
              &,noccfull,CalphaR,CalphaG,Tai%elm2,EV2btmp)
          ELSE
             node = inode-1
             !recieve
             IF(use_bg_buf)THEN
                call mem_pseudo_alloc(CalphaMPI,nsize)
             ELSE
                call mem_alloc(CalphaMPI,nsize)
             ENDIF
             call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
             call ContractTwo4CenterF12IntegralsRI_V2b(nBA,nBA2,offset,nocc,nvirt,nocv &
              &,noccfull,CalphaR,CalphaMPI,Tai%elm2,EV2btmp)
             IF(use_bg_buf)THEN
                call mem_pseudo_dealloc(CalphaMPI)
             ELSE
                call mem_dealloc(CalphaMPI)
             ENDIF
          ENDIF
          EV2b = EV2b + EV2btmp
       ENDDO
    ELSE
     call ContractTwo4CenterF12IntegralsRI_V2b(nBA,nBA,offset,nocc,nvirt,nocv &
              &,noccfull,CalphaR,CalphaG,Tai%elm2,EV2b)
    ENDIF
    lsmpibufferRIF12(27)=EV2b      !we need to perform a MPI reduction at the end 
#else
     call ContractTwo4CenterF12IntegralsRI_V2b(NBA,offset,nocc,nvirt,nocv,noccfull,CalphaR,CalphaG,Tai%elm2,EV2b)
     WRITE(*,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV2b = ', EV2b
     WRITE(DECinfo%output,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV2b = ', EV2b
     f12_energy = f12_energy + EV2b
#endif
       call LSTIMER('FULLRICCSD(2)_/F12 V2b:',TS2,TE2,DECinfo%output,ForcePrint)
       WRITE(DECinfo%output,*) "Memory statistics after V2b:"
       call stats_globalmem(DECinfo%output)

       !==============================================================
       != Term v3b+v4b: Vij^ia_v3b = Gijmc * Rmcia                   =
       !==============================================================
#ifdef VAR_MPI 
   IF(wakeslaves)THEN
      EV3b = 0.0E0_realk
      EV4b = 0.0E0_realk
      DO inode = 1,numnodes
         nbuf1 = nAuxMPI(inode)
         NBA2 = nAuxMPI(inode)
         nsize  = nbuf1*nocv*ncabsMO     !CalphaRcabsMO(NBA,nocv,ncabsMO)
         nsize2 = nbuf1*nocv*nocv        !CalphaR(NBA,nocv,nocv)
         IF(mynum.EQ.inode-1)THEN
            !I Bcast My Own CalphaG
            node = mynum
            IF(size(CalphaRcabsMO).NE.nsize)call lsquit('MPI Bcast error in DEC RIMP2F12 C1',-1)
            call ls_mpibcast(CalphaRcabsMO,nsize,node,infpar%lg_comm)
            IF(size(CalphaR).NE.nsize2)call lsquit('MPI Bcast error in DEC RIMP2F12 C2',-1)
            call ls_mpibcast(CalphaR,nsize2,node,infpar%lg_comm)
            call ContractTwo4CenterF12IntegralsRI_V3bV4b(NBA,NBA,offset,nocc,nvirt,nocv,noccfull,ncabsMO,&
               & CalphaRcabsMO,CalphaGcabsMO,CalphaR,CalphaG,Tai%elm2,EV3btmp,EV4btmp)
         ELSE
            node = inode-1
            !recieve
            IF(use_bg_buf)THEN
               call mem_pseudo_alloc(CalphaMPI,nsize)
               call mem_pseudo_alloc(CalphaMPI2,nsize2)
            ELSE
               call mem_alloc(CalphaMPI,nsize)
               call mem_alloc(CalphaMPI2,nsize2)
            ENDIF
            call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
            call ls_mpibcast(CalphaMPI2,nsize2,node,infpar%lg_comm)
            call ContractTwo4CenterF12IntegralsRI_V3bV4b(NBA,NBA2,offset,nocc,nvirt,nocv,noccfull,ncabsMO,&
               & CalphaMPI,CalphaGcabsMO,CalphaMPI2,CalphaG,Tai%elm2,EV3btmp,EV4btmp)
            IF(use_bg_buf)THEN
               call mem_pseudo_dealloc(CalphaMPI)
               call mem_pseudo_dealloc(CalphaMPI2)
            ELSE
               call mem_dealloc(CalphaMPI)
               call mem_dealloc(CalphaMPI2)
            ENDIF
         ENDIF
         EV3b = EV3b + EV3btmp
         EV4b = EV4b + EV4btmp
      ENDDO
   ELSE
      call ContractTwo4CenterF12IntegralsRI_V3bV4b(NBA,NBA,offset,nocc,nvirt,nocv,noccfull,ncabsMO,&
      & CalphaRcabsMO,CalphaGcabsMO,CalphaR,CalphaG,Tai%elm2,EV3b,EV4b)
   ENDIF
   lsmpibufferRIF12(28)=EV3b      !we need to perform a MPI reduction at the end 
   lsmpibufferRIF12(29)=EV4b      !we need to perform a MPI reduction at the end 
#else
       call ContractTwo4CenterF12IntegralsRI_V3bV4b(NBA,NBA,offset,nocc,nvirt,nocv,noccfull,ncabsMO,&
       & CalphaRcabsMO,CalphaGcabsMO,CalphaR,CalphaG,Tai%elm2,EV3b,EV4b)   
       WRITE(*,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV3b = ', EV3b
       WRITE(*,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV4b = ', EV4b
       WRITE(DECinfo%output,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV3b = ', EV3b
       WRITE(DECinfo%output,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV4b = ', EV4b
       f12_energy = f12_energy  + EV3a + EV4a
#endif

       call LSTIMER('FULLRICCSD(2)_/F12 V3bV4b:',TS2,TE2,DECinfo%output,ForcePrint)
       WRITE(DECinfo%output,*) "Memory statistics after V3bVb:"
       call stats_globalmem(DECinfo%output)

       !==============================================================
       != Term v1c: Vij^aj_v1c = Fijai                               =
       !==============================================================
       call ContractOne4CenterF12IntegralsRI_V1c(NBA,offset,nocc,nvirt,nocv,noccfull,CalphaF,Tai%elm2,EV1c)
#ifdef VAR_MPI 
       lsmpibufferRIF12(30)=EV1c
#else
       f12_energy = f12_energy  + EV1c
       WRITE(*,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV1c = ', EV1c
       WRITE(DECinfo%output,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV1c = ', EV1c
#endif  
       call mem_dealloc(CalphaF)
       call LSTIMER('FULLRICCSD(2)_/F12 V1c:',TS2,TE2,DECinfo%output,ForcePrint)
       WRITE(DECinfo%output,*) "Memory statistics after V1c:"
       call stats_globalmem(DECinfo%output)

       !==============================================================
       != Term v2c: Vij^aj_v2c = Riapq*Gijpq                         =
       !==============================================================
#ifdef VAR_MPI
    IF(wakeslaves)THEN
       EV2c = 0.0E0_realk
       DO inode = 1,numnodes
          nbuf1 = nAuxMPI(inode)
          NBA2 =  nAuxMPI(inode)
          !Warning CalphaG have dimension (nbuf1*nocc*nocv) but we only need the first
          !part - we need (nbuf1*nocc*nocv)
          nsize = nbuf1*nocc*nocv
          IF(mynum.EQ.inode-1)THEN
             !I Bcast My Own CalphaG
             node = mynum
             !IF(size(CalphaG).NE.nsize)call lsquit('MPI Bcast error in DEC RIMP2F12 A',-1)
             call ls_mpibcast(CalphaG,nsize,node,infpar%lg_comm)
             call ContractTwo4CenterF12IntegralsRI_V2c(nBA,nBA2,offset,nocc,nvirt,nocv &
              &,noccfull,CalphaR,CalphaG,Tai%elm2,EV2ctmp)
          ELSE
             node = inode-1
             !recieve
             IF(use_bg_buf)THEN
                call mem_pseudo_alloc(CalphaMPI,nsize)
             ELSE
                call mem_alloc(CalphaMPI,nsize)
             ENDIF
             call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
             call ContractTwo4CenterF12IntegralsRI_V2c(nBA,nBA2,offset,nocc,nvirt,nocv &
              &,noccfull,CalphaR,CalphaMPI,Tai%elm2,EV2ctmp)
             IF(use_bg_buf)THEN
                call mem_pseudo_dealloc(CalphaMPI)
             ELSE
                call mem_dealloc(CalphaMPI)
             ENDIF
          ENDIF
          EV2c = EV2c + EV2ctmp
       ENDDO
    ELSE
     call ContractTwo4CenterF12IntegralsRI_V2c(nBA,nBA,offset,nocc,nvirt,nocv &
              &,noccfull,CalphaR,CalphaG,Tai%elm2,EV2c)
    ENDIF
    lsmpibufferRIF12(31)=EV2b      !we need to perform a MPI reduction at the end 
#else
       call ContractTwo4CenterF12IntegralsRI_V2c(NBA,offset,nocc,nvirt,nocv,noccfull,CalphaR,CalphaG,Tai%elm2,EV2c)
       WRITE(*,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV2c = ', EV2c
       WRITE(DECinfo%output,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV2c = ', EV2c
       f12_energy = f12_energy + EV2c
#endif
       
       call LSTIMER('FULLRICCSD(2)_/F12 V2c:',TS2,TE2,DECinfo%output,ForcePrint)
       WRITE(DECinfo%output,*) "Memory statistics after V2c:"
       call stats_globalmem(DECinfo%output)

       !==============================================================
       != Term v3c+v4c: Vij^aj_v3cv4c = Gijmc * Rmcai                =
       !==============================================================
#ifdef VAR_MPI 
   IF(wakeslaves)THEN
      EV3c = 0.0E0_realk
      EV4c = 0.0E0_realk
      DO inode  = 1,numnodes
         nbuf1  = nAuxMPI(inode)
         NBA2   = nAuxMPI(inode)
         nsize  =  nbuf1*nocv*ncabsMO    !CalphaRcabsMO(NBA,nocv,ncabsMO)
         nsize2 = nbuf1*nocv*nocv       !CalphaR(NBA,nocv,nocv)
         IF(mynum.EQ.inode-1)THEN
            !I Bcast My Own CalphaG
            node = mynum
            IF(size(CalphaRcabsMO).NE.nsize)call lsquit('MPI Bcast error in DEC RIMP2F12 C1',-1)
            call ls_mpibcast(CalphaRcabsMO,nsize,node,infpar%lg_comm)
            IF(size(CalphaR).NE.nsize2)call lsquit('MPI Bcast error in DEC RIMP2F12 C2',-1)
            call ls_mpibcast(CalphaR,nsize2,node,infpar%lg_comm)
            call ContractTwo4CenterF12IntegralsRI_V3cV4c(NBA,NBA,offset,nocc,nvirt,nocv,noccfull,ncabsMO,&
               & CalphaRcabsMO,CalphaGcabsMO,CalphaR,CalphaG,Tai%elm2,EV3ctmp,EV4ctmp)
         ELSE
            node = inode-1
            !recieve
            IF(use_bg_buf)THEN
               call mem_pseudo_alloc(CalphaMPI,nsize)
               call mem_pseudo_alloc(CalphaMPI2,nsize2)
            ELSE
               call mem_alloc(CalphaMPI,nsize)
               call mem_alloc(CalphaMPI2,nsize2)
            ENDIF
            call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
            call ls_mpibcast(CalphaMPI2,nsize2,node,infpar%lg_comm)
            call ContractTwo4CenterF12IntegralsRI_V3cV4c(NBA,NBA2,offset,nocc,nvirt,nocv,noccfull,ncabsMO,&
               & CalphaMPI,CalphaGcabsMO,CalphaMPI2,CalphaG,Tai%elm2,EV3ctmp,EV4ctmp)
            IF(use_bg_buf)THEN
               call mem_pseudo_dealloc(CalphaMPI)
               call mem_pseudo_dealloc(CalphaMPI2)
            ELSE
               call mem_dealloc(CalphaMPI)
               call mem_dealloc(CalphaMPI2)
            ENDIF
         ENDIF
         EV3c = EV3c + EV3ctmp
         EV4c = EV4c + EV4ctmp
      ENDDO
   ELSE
      call ContractTwo4CenterF12IntegralsRI_V3cV4c(NBA,NBA,offset,nocc,nvirt,nocv,noccfull,ncabsMO,&
      & CalphaRcabsMO,CalphaGcabsMO,CalphaR,CalphaG,Tai%elm2,EV3c,EV4c)
   ENDIF
   lsmpibufferRIF12(32)=EV3c      !we need to perform a MPI reduction at the end 
   lsmpibufferRIF12(33)=EV4c      !we need to perform a MPI reduction at the end 
#else
       call ContractTwo4CenterF12IntegralsRI_V3cV4c(NBA,NBA,offset,nocc,nvirt,nocv,noccfull,ncabsMO,&
       & CalphaRcabsMO,CalphaGcabsMO,CalphaR,CalphaG,Tai%elm2,EV3c,EV4c)   
      f12_energy = f12_energy  + EV3c + EV4c
       WRITE(*,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV3c = ', EV3c
       WRITE(*,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV4c = ', EV4c
       WRITE(DECinfo%output,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV3c = ', EV3c
       WRITE(DECinfo%output,'(A50,F20.13)')'CCSD(2)_RI Energy contribution: EV4c = ', EV4c
#endif

       call mem_dealloc(CalphaR)
       call mem_dealloc(CalphaG)
       call mem_dealloc(CalphaRcabsMO)
       call mem_dealloc(CalphaGcabsMO)

       call LSTIMER('FULLRICCSD(2)_/F12 V3cV4c: ',TS2,TE2,DECinfo%output,ForcePrint)
       WRITE(DECinfo%output,*) "Memory statistics after V3cV4c:"
       call stats_globalmem(DECinfo%output)

#ifdef VAR_MPI
       nbuf1 = nTermsCCSD 
       CALL lsmpi_reduction(lsmpibufferCCSD,nbuf1,infpar%master,infpar%lg_comm)
       EV1a = lsmpibufferCCSD(1)
       EV2a = lsmpibufferCCSD(2)
       EV3a = lsmpibufferCCSD(3)
       EV4a = lsmpibufferCCSD(4)
       EV1b = lsmpibufferCCSD(5)
       EV2b = lsmpibufferCCSD(6)
       EV3b = lsmpibufferCCSD(7)
       EV4b = lsmpibufferCCSD(8)
       EV1c = lsmpibufferCCSD(9)
       EV2c = lsmpibufferCCSD(10)
       EV3c = lsmpibufferCCSD(11)
       EV4c = lsmpibufferCCSD(12)
       ECijab = lsmpibufferCCSD(13)
#endif

       EVa = EV1a + EV2a + EV3a + EV4a 
       EVb = EV1b + EV2b + EV3b + EV4b
       EVc = EV1c + EV2c + EV3c + EV4c
     
       E_MP2F12_geminal  = E_21+E_22+E_23
       E_CCSDF12 = EVa + EVb + EVc + ECijab

       call LSTIMER('STOP FULL RI CCSD(2)_/F12: ',TS,TE,DECinfo%output,ForcePrint)

#ifdef VAR_MPI
       if(infpar%mynum .NE. 0) then
          call tensor_free(Tai)
          call tensor_free(Taibj)
       endif
#endif


    endif


#ifdef VAR_MPI
   nbuf1 = 34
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

   EV1a=lsmpibufferRIF12(21)
   EV2a=lsmpibufferRIF12(22)
   EV3a=lsmpibufferRIF12(23)
   EV4a=lsmpibufferRIF12(24)

   ECijab=lsmpibufferRIF12(25) 
   EV1b=lsmpibufferRIF12(26)
   EV2b=lsmpibufferRIF12(27)
   EV3b=lsmpibufferRIF12(28)
   EV4b=lsmpibufferRIF12(29)

   EV1c=lsmpibufferRIF12(30)
   EV2c=lsmpibufferRIF12(31)
   EV3c=lsmpibufferRIF12(32)
   EV4c=lsmpibufferRIF12(33)

   DO I=1,size(lsmpibufferRIF12)
      f12_energy = f12_energy  + lsmpibufferRIF12(I)
   ENDDO

   IF(master)THEN
      IF(DECinfo%NaturalLinearScalingF12TermsV1)THEN
         WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V1,LS)   = ', EV1
      ELSE
         WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V1,RI)   = ', EV1
      ENDIF
      IF(DECinfo%NaturalLinearScalingF12TermsX1)THEN
         WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X1,LS)   = ', EX1
      ELSE
         WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X1,RI)   = ', EX1
      ENDIF
      IF(DECinfo%NaturalLinearScalingF12TermsB1)THEN
         WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B1,LS)   = ', EB1
      ELSE
         WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B1,RI)   = ', EB1
      ENDIF
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B2,RI)   = ', EB2
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B3,RI)   = ', EB3
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V2,RI)   = ', EV2
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X2,RI)   = ', EX2
      IF(DECinfo%F12Ccoupling)THEN 
         WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(CC,RI) = ', E_21C 
      ENDIF
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V3,RI)   = ', EV3
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V4,RI)   = ', EV4
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(C1C2,RI) = ', EC1C2
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X3,RI)   = ', EX3
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X4,RI)   = ', EX4
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B4,RI)   = ', EB4
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B5,RI)   = ', EB5
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B6,RI)   = ', EB6
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B7,RI)   = ', EB7
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B8,RI)   = ', EB8
      WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B9,RI)   = ', EB9
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V1,RI)   = ', EV1
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X1,RI)   = ', EX1
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B1,RI)   = ', EB1
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B2,RI)   = ', EB2
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B3,RI)   = ', EB3
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V2,RI)   = ', EV2
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X2,RI)   = ', EX2
      IF(DECinfo%F12Ccoupling)THEN 
         WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(CC,RI) = ', E_21C 
      ENDIF
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V3,RI)   = ', EV3
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(V4,RI)   = ', EV4
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(C1C2,RI) = ', EC1C2
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X3,RI)   = ', EX3
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(X4,RI)   = ', EX4
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B4,RI)   = ', EB4
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B5,RI)   = ', EB5
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B6,RI)   = ', EB6
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B7,RI)   = ', EB7
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B8,RI)   = ', EB8
      WRITE(*,'(A50,F20.13)')'RIMP2F12 Energy contribution: E(B9,RI)   = ', EB9
   ENDIF

#endif

    E_21 = 0.0E0_realk
    E_21 = EV1 + EV2 + EV3 + EV4

    if(DECinfo%F12debug.AND.master) then
       print *, '----------------------------------------'
       print *, ' E21 V term                             '
       print *, '----------------------------------------'
       if(DECinfo%F12CCoupling) then
          write(*,'(1X,a,g25.16)') " E21_CC_term: ", E_21C
       endif
       write(*,'(1X,a,g25.16)') " E21_V_term1:    ", EV1
       write(*,'(1X,a,g25.16)') " E21_V_term2:    ", EV2
       write(*,'(1X,a,g25.16)') " E21_V_term3:    ", EV3
       write(*,'(1X,a,g25.16)') " E21_V_term4:    ", EV4
       write(*,'(1X,a,g25.16)') " E21_C1C2_term:  ", EC1C2
       print *, '----------------------------------------'
       write(*,'(1X,a,g25.16)') " E21_Vsum:       ", E_21+EC1C2+E_21C
       
       write(DECinfo%output,'(1X,a,g25.16)') '----------------------------------------'
       write(DECinfo%output,'(1X,a,g25.16)') ' E21 V term                             '
       write(DECinfo%output,'(1X,a,g25.16)') '----------------------------------------'
       if(DECinfo%F12Ccoupling) then
          write(DECinfo%output,'(1X,a,g25.16)') " E21_CC_term: ", E_21C
       endif
       write(DECinfo%output,'(1X,a,g25.16)') " E21_V_term1:    ", EV1
       write(DECinfo%output,'(1X,a,g25.16)') " E21_V_term2:    ", EV2
       write(DECinfo%output,'(1X,a,g25.16)') " E21_V_term3:    ", EV3
       write(DECinfo%output,'(1X,a,g25.16)') " E21_V_term4:    ", EV4
       write(DECinfo%output,'(1X,a,g25.16)') " E21_C1C2_term:  ", EC1C2
       write(DECinfo%output,'(1X,a,g25.16)') '----------------------------------------'
       write(DECinfo%output,'(1X,a,g25.16)') " E21_Vsum:       ", E_21+EC1C2+E_21C   
    endif
    E_22 = 0.0E0_realk
    E_22 = EX1 + EX2 + EX3 + EX4 

    if(DECinfo%F12debug.AND.master) then
       print *, '----------------------------------------'
       print *, ' E_22 X term                            '
       print *, '----------------------------------------'
       write(*,'(1X,a,g25.16)') " E22_X_term1: ", EX1
       write(*,'(1X,a,g25.16)') " E22_X_term2: ", EX2
       write(*,'(1X,a,g25.16)') " E22_X_term3: ", EX3
       write(*,'(1X,a,g25.16)') " E22_X_term4: ", EX4
       print *, '----------------------------------------'
       write(*,'(1X,a,g25.16)') " E22_Xsum:    ", E_22

       write(DECinfo%output,*) '----------------------------------------'
       write(DECinfo%output,*) ' E_22 X term                            '
       write(DECinfo%output,*) '----------------------------------------'
       write(DECinfo%output,'(1X,a,g25.16)') " E22_X_term1: ", EX1
       write(DECinfo%output,'(1X,a,g25.16)') " E22_X_term2: ", EX2
       write(DECinfo%output,'(1X,a,g25.16)') " E22_X_term3: ", EX3
       write(DECinfo%output,'(1X,a,g25.16)') " E22_X_term4: ", EX4
       write(DECinfo%output,*) '----------------------------------------'
       write(DECinfo%output,'(1X,a,g25.16)') " E22_Xsum: ", E_22
    end if

    ! ***********************************************************
    !   Creating the B matrix 
    ! ***********************************************************

    E_23 = 0.0E0_realk
    E_23 = EB1 + EB2 + EB3 + EB4 + EB5 + EB6 + EB7 + EB8 + EB9

    if(DECinfo%F12debug.AND.master) then
       print *, '----------------------------------------'
       print *, ' E_22 B term                            '
       print *, '----------------------------------------'
       write(*,'(1X,a,g25.16)') " E23_B_term1: ", EB1
       write(*,'(1X,a,g25.16)') " E23_B_term2: ", EB2 
       write(*,'(1X,a,g25.16)') " E23_B_term3: ", EB3   
       write(*,'(1X,a,g25.16)') " E23_B_term4: ", EB4   
       write(*,'(1X,a,g25.16)') " E23_B_term5: ", EB5   
       write(*,'(1X,a,g25.16)') " E23_B_term6: ", EB6  
       write(*,'(1X,a,g25.16)') " E23_B_term7: ", EB7   
       write(*,'(1X,a,g25.16)') " E23_B_term8: ", EB8   
       write(*,'(1X,a,g25.16)') " E23_B_term9: ", EB9  
       print *, '----------------------------------------'
       write(*,'(1X,a,g25.16)') " E23_B_sum:   ", E_23

       write(DECinfo%output,*) '----------------------------------------'
       write(DECinfo%output,*) ' E_22 B term                            '
       write(DECinfo%output,*) '----------------------------------------'
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term1: ", EB1
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term2: ", EB2   
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term3: ", EB3  
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term4: ", EB4   
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term5: ", EB5   
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term6: ", EB6   
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term7: ", EB7  
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term8: ", EB8  
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_term9: ", EB9   
       write(DECinfo%output,*) '----------------------------------------'
       write(DECinfo%output,'(1X,a,g25.16)') " E23_B_sum:   ", E_23
    end if

    E_F12 = 0.0E0_realk
    E_F12 = E_21 + E_22 + E_23

    if(DECinfo%F12debug.AND.master) then
       print *,   '----------------------------------------------------------------'
       print *,   '                      MP2-F12 CALCULATION                       '
       print *,   '----------------------------------------------------------------'
       write(*,'(1X,a,f20.10)') ' MP2 CORRELATION ENERGY (For CC) =  ', MP2_energy
       write(*,'(1X,a,f20.10)') ' F12 E21 CORRECTION TO ENERGY =     ', E_21
       write(*,'(1X,a,f20.10)') ' F12 E22 CORRECTION TO ENERGY =     ', E_22
       write(*,'(1X,a,f20.10)') ' F12 E23 CORRECTION TO ENERGY =     ', E_23
       write(*,'(1X,a,f20.10)') ' F12 E22+E23 CORRECTION TO ENERGY = ', E_22+E_23
       write(*,'(1X,a,f20.10)') ' F12 CORRECTION TO ENERGY =         ', E_F12
       print *, '-------------------------------------------------------'
       write(*,'(1X,a,f20.10)') ' TOTAL CORRELATION ENERGY (For CC) =', MP2_energy+E_F12
    end if

    if(master)then
       write(DECinfo%output,'(1X,a,f20.10)') '----------------------------------------------------------------'
       write(DECinfo%output,'(1X,a,f20.10)') '                         MP2-F12 CALCULATION                    '
       write(DECinfo%output,'(1X,a,f20.10)') '----------------------------------------------------------------'
       write(DECinfo%output,'(1X,a,f20.10)') ' MP2 CORRELATION ENERGY (For CC) =  ', MP2_energy
       write(DECinfo%output,'(1X,a,f20.10)') ' F12 E21 CORRECTION TO ENERGY =     ', E_21
       write(DECinfo%output,'(1X,a,f20.10)') ' F12 E22 CORRECTION TO ENERGY =     ', E_22
       write(DECinfo%output,'(1X,a,f20.10)') ' F12 E23 CORRECTION TO ENERGY =     ', E_23
       write(DECinfo%output,'(1X,a,f20.10)') ' F12 E22+E23 CORRECTION TO ENERGY = ', E_22+E_23
       write(DECinfo%output,'(1X,a,f20.10)') ' F12 CORRECTION TO ENERGY =         ', E_F12
       write(DECinfo%output,'(1X,a,f20.10)') ' MP2-F12 CORRELATION ENERGY (CC) =  ', MP2_energy+E_F12
    
       if(DECinfo%RIF12) then
          print *, '----------------------------------------'        
          print *, ' E21 CCSD Viajb-terms (DEBUG)          ' 
          print *, '----------------------------------------' 
          print *, ' E21_Viajb_term1: ', EV1a
          print *, ' E21_Viajb_term2: ', EV2a
          print *, ' E21_Viajb_term3: ', EV3a
          print *, ' E21_Viajb_term4: ', EV4a
          print *, ' E21_Ciajb_term1: ', ECijab
          print *, '----------------------------------------' 
          print *, ' sum: ', EV1a+EV2a+EV3a+EV4a+ECijab
          print *, '----------------------------------------' 
          print *, ' E21 CCSD Viija_terms (DEBUG)          '
          print *, '----------------------------------------'
          print *, ' E21_Viija_term1: ', EV1b 
          print *, ' E21_Viija_term2: ', EV2b 
          print *, ' E21_Viija_term3: ', EV3b 
          print *, ' E21_Viija_term4: ', EV4b 
          print *, '----------------------------------------'
          print *, ' sum: ', EV1b+EV2b+EV3b+EV4b 
          print *, '----------------------------------------'
          print *, '  E21 CCSD Viajj_terms (DEBUG)          '
          print *, '----------------------------------------'
          print *, 'E21_Viajj_term1: ', EV1c 
          print *, 'E21_Viajj_term2: ', EV2c
          print *, 'E21_Viajj_term3: ', EV3c
          print *, 'E21_Viajj_term4: ', EV4c
          print *, '----------------------------------------'
          print *, 'sum: ', EV1c + EV2c + EV3c + EV4c 
          print *, '----------------------------------------'        
          print *, '      CCSD(2)_F12 Correction  Summary   ' 
          print *, '----------------------------------------' 
          write(*,'(1X,a,f20.10)') 'E_MP2-F12(geminal)    : ', E_MP2F12_geminal
          write(*,'(1X,a,f20.10)') 'E21                   : ', E_21
          write(*,'(1X,a,f20.10)') 'E22 + E23             : ', E_22 + E_23
          write(*,'(1X,a,f20.10)') 'ECijab                : ', ECijab
          print *, '----------------------------------------'
          write(*,'(1X,a,f20.10)') 'Delta E_CCSD(2)_F12   : ', E_CCSDF12 
          print *, '----------------------------------------'
          write(*,'(1X,a,f20.10)') 'E_corr CCSDF12(2)_F12 : ', E_MP2F12_geminal + E_CCSDF12 
          print *, '----------------------------------------'
       endif

       f12_energy = E_MP2F12_geminal + E_CCSDF12 

    endif
    FORCEPRINT = .TRUE.

    !> Deallocate
    call mem_dealloc(nAuxMPI)

    call mem_dealloc(Cv)
    call mem_dealloc(Cfull) 
    call mem_dealloc(Co)
    call free_F12_mixed_MO_Matrices(HJir,Krr,Frr,Fac,Fpp,Fii,Fmm,Frm,Fcp,Fic,Fcd)

    WRITE(DECinfo%output,*) "Memory statistics after END full_canonical_ri_f12:"
    call stats_globalmem(DECinfo%output)

  end subroutine full_canonical_ri_f12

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
                IF(IntArray(I).EQ.1)THEN 
                   ComputeTerm(I) = .TRUE.
                ELSE
                   ComputeTerm(I) = .FALSE.
                ENDIF
             ENDDO
             call lsclose(restart_lun,'KEEP')
             DO I=1,n
                WRITE(DECinfo%output,*)'RestartBuffer(I)',ComputeTerm(I),RestartBuffer(I)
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
    integer :: I,IntArray(n),restart_lun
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
          IntArray(I)=0
          IF(ComputeTerm(I))IntArray(I)=1
          write(restart_lun,'(I9,F28.16)') IntArray(I), RestartBuffer(I)
       ENDDO
       call lsclose(restart_lun,'KEEP')
    ENDIF
  end subroutine WriteFULLRIMP2F12RestartInfo
  
  subroutine FullRIMP2F12_CcouplingEnergyCont(NBA,nocc,nvirt,nocv,Galpha,&
       & Galpha2,E,EpsOcc,EpsVirt,offset)
    implicit none
    real(realk),intent(inout) :: E
    integer,intent(in) :: NBA,nocc,nvirt,nocv,offset
    real(realk),intent(in) :: Galpha(NBA,nocv,nocc),Galpha2(NBA,nocc,nvirt)
    real(realk),intent(in) :: EpsOcc(nocc),EpsVirt(nvirt)
    !local variables
    integer :: A,B,J,I,ALPHA
    real(realk) :: TMP,CtmpIAJB,CtmpIBJA,eps,T
    TMP = 0.0E0_realk
    !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) PRIVATE(A,B,J,I,&
    !$OMP ALPHA,CtmpIAJB,CtmpIBJA,eps,T) SHARED(NBA,nocc,offset,nvirt,Galpha,Galpha2,&
    !$OMP EpsOcc,EpsVirt) REDUCTION(+:TMP)
    DO B=1,nvirt
     DO J=1,nocc
      DO A=1,nvirt
       DO I=1,nocc
          eps = EpsOcc(I) + EpsOcc(J) - EpsVirt(A) - EpsVirt(B)
          T = 0.0E0_realk
          DO ALPHA=1,NBA
             T = T  + (Galpha(ALPHA,offset+nocc+A,I)*Galpha2(ALPHA,J,B) & 
                & + Galpha(ALPHA,offset+nocc+B,J)*Galpha2(ALPHA,I,A))/eps
          ENDDO
          CtmpIAJB = 0.0E0_realk
          DO ALPHA=1,NBA
             CtmpIAJB = CtmpIAJB + Galpha(ALPHA,offset+nocc+A,I)*Galpha2(ALPHA,J,B) &
                & + Galpha(ALPHA,offset+nocc+B,J)*Galpha2(ALPHA,I,A)
          ENDDO
          CtmpIBJA = 0.0E0_realk
          DO ALPHA=1,NBA
             CtmpIBJA = CtmpIBJA + Galpha(ALPHA,offset+nocc+A,J)*Galpha2(ALPHA,I,B) & 
                & + Galpha(ALPHA,offset+nocc+B,I)*Galpha2(ALPHA,J,A)
          ENDDO
          TMP=TMP+(7.0E0_realk*T*CtmpIAJB + 1.0E0_realk*T*CtmpIBJA)
       ENDDO
      ENDDO
     ENDDO
    ENDDO
    !$OMP END PARALLEL DO
    E = TMP/32.0E0_realk
  end subroutine FullRIMP2F12_CcouplingEnergyCont

  subroutine FullRIMP2F12_CcouplingEnergyContMPI(NBA,nocc,nvirt,nocv,GalphaMPI,&
       & Galpha2MPI,NBA2,Galpha,Galpha2,E,EpsOcc,EpsVirt,offset)
    implicit none
    real(realk),intent(inout) :: E
    integer,intent(in) :: NBA,nocc,nvirt,nocv,NBA2,offset
    real(realk),intent(in) :: GalphaMPI(NBA2,nocv,nocc),Galpha2MPI(NBA2,nocc,nvirt)
    real(realk),intent(in) :: Galpha(NBA,nocv,nocc),Galpha2(NBA,nocc,nvirt)
    real(realk),intent(in) :: EpsOcc(nocc),EpsVirt(nvirt)
    !local variables
    integer :: A,B,J,I,ALPHA
    real(realk) :: TMP,CtmpIAJB,CtmpIBJA,eps,T
    TMP = 0.0E0_realk
    !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(none) PRIVATE(A,B,J,I,&
    !$OMP ALPHA,CtmpIAJB,CtmpIBJA,eps,T) SHARED(NBA,nocc,nvirt,Galpha,Galpha2,&
    !$OMP EpsOcc,EpsVirt,GalphaMPI,Galpha2MPI,NBA2,offset) REDUCTION(+:TMP)
    DO B=1,nvirt
     DO J=1,nocc
      DO A=1,nvirt
       DO I=1,nocc
          eps = EpsOcc(I) + EpsOcc(J) - EpsVirt(A) - EpsVirt(B)
          T = 0.0E0_realk
          DO ALPHA=1,NBA2
             T = T  + (GalphaMPI(ALPHA,offset+nocc+A,I)*Galpha2MPI(ALPHA,J,B) & 
                & + GalphaMPI(ALPHA,offset+nocc+B,J)*Galpha2MPI(ALPHA,I,A))/eps
          ENDDO
          CtmpIAJB = 0.0E0_realk
          DO ALPHA=1,NBA
             CtmpIAJB = CtmpIAJB + Galpha(ALPHA,offset+nocc+A,I)*Galpha2(ALPHA,J,B) &
                & + Galpha(ALPHA,offset+nocc+B,J)*Galpha2(ALPHA,I,A)
          ENDDO
          CtmpIBJA = 0.0E0_realk
          DO ALPHA=1,NBA
             CtmpIBJA = CtmpIBJA + Galpha(ALPHA,offset+nocc+A,J)*Galpha2(ALPHA,I,B) &
                & + Galpha(ALPHA,offset+nocc+B,I)*Galpha2(ALPHA,J,A)
          ENDDO
          TMP=TMP+(7.0E0_realk*T*CtmpIAJB + 1.0E0_realk*T*CtmpIBJA)
       ENDDO
      ENDDO
     ENDDO
    ENDDO
    !$OMP END PARALLEL DO
    E = TMP/32.0E0_realk
  end subroutine FullRIMP2F12_CcouplingEnergyContMPI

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
    integer :: noccfull,nbasis,ncabsAO,nocc,nvirt
    real(realk) :: TS2,TE2,Econt(1),CoulombF12V1,ExchangeF12V1,EV1
    real(realk) :: EB1,CoulombF12B1,ExchangeF12B1,EX1
    real(realk) :: CoulombF12X1,ExchangeF12X1
    type(matrix) :: Ftmp(1),Fcc,Fii
    EV1 = 0.0E0_realk
    EB1 = 0.0E0_realk
    EX1 = 0.0E0_realk
    
    call LSTIMER('START ',TS2,TE2,DECinfo%output)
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
       WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'NLSF12 Energy contribution: E(V1,LS) = ',EV1
       WRITE(*,'(A50,F20.13)')'NLSF12 Energy contribution: E(V1,LS) = ', EV1
    ENDIF
    
    !Note X1 can be done in a linear scaling
    !Ftmp(mu,nu) = sum_i( C(mu,i)*F(i,i)*C(nu,i)) 
    !giving Ecoulomb = sum_mu,nu,rho,sigma Ftmp(mu,nu) (mu nu|rho sigma) D(rho,sigma)
    !                + sum_mu,nu,rho,sigma D(mu,nu) (mu nu|rho sigma) Ftmp(rho,sigma)
    IF(DECinfo%NaturalLinearScalingF12TermsX1)THEN
       !The double commutator [[T,g],g] term
       nocc = size(MyMolecule%Co%elm2,2)
       nvirt = size(MyMolecule%Cv%elm2,2)
       noccfull = size(MyMolecule%Co%elm2,2)
       nbasis = Dmat%nrow
       IF(associated(MyMolecule%Fij))THEN
          call mat_init(Ftmp(1),nbasis,nbasis)
          call BuildFtmpRIMP2F12(MyMolecule%Co%elm2,Dmat%ncol,noccfull,&
               & MyMolecule%Fij,Ftmp(1)%elms)
       ELSE
          ! Mixed AO/AO full MO Fock matrix 
          call mat_init(Fcc,nbasis,nbasis)
          call get_AO_Fock(nbasis,nbasis,Fcc,Dmat,MyLsitem,'RRRRC')
          call MO_transform_AOMatrix(mylsitem,nbasis,nocc,noccfull,nvirt,&
               & MyMolecule,'ii',Fcc,Fii)
          call mat_free(Fcc)
          call mat_init(Ftmp(1),nbasis,nbasis)
          call BuildFtmpRIMP2F12(MyMolecule%Co%elm2,Dmat%ncol,noccfull,&
               & Fii%elms,Ftmp(1)%elms)
          call mat_free(Fii)
       ENDIF

       Econt(1) = 0.0E0_realk
       call II_get_CoulombEcontF12(DECinfo%output,DECinfo%output,mylsitem%setting,&
            & [Dmat],Ftmp,Econt,1,GGemQuaOperator)
       CoulombF12X1 = Econt(1) 

       Econt(1) = 0.0E0_realk
       call II_get_exchangeEcontF12(DECinfo%output,DECinfo%output,mylsitem%setting,&
            & [Dmat],Ftmp,Econt,1,GGemQuaOperator)
       ExchangeF12X1 = -2.0E0_realk*Econt(1)       

       EX1 = -1.0E0_realk*(0.21875E0_realk*CoulombF12X1 + 0.03125E0_realk*ExchangeF12X1)
       WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'NLSF12 Energy contribution: E(X1,LS) = ',EX1
       WRITE(*,'(A50,F20.13)')'NLSF12 Energy contribution: E(X1,LS) = ', EX1
       call mat_free(Ftmp(1))
    ENDIF
   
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
       WRITE(DECINFO%OUTPUT,'(A50,F20.13)')'NLSF12 Energy contribution: E(B1,LS) = ',EB1
       WRITE(*,'(A50,F20.13)')'NLSF12 Energy contribution: E(B1,LS) = ', EB1
    ENDIF

    MyMolecule%EF12NLSB1 = EB1
    MyMolecule%EF12NLSV1 = EV1
    MyMolecule%EF12NLSX1 = EX1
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

end module fullrimp2f12

#ifdef VAR_MPI
  subroutine full_canonical_rimp2f12_slave
    use fullrimp2f12,only: full_canonical_ri_f12, lsmpi_matrix_bufcopy
    use infpar_module !infpar
    use lsmpi_Buffer,only:ls_mpiInitBuffer,ls_mpiFinalizeBuffer
    use lsmpi_param,only:LSMPIBROADCAST,MPI_COMM_LSDALTON 
    use lsmpi_op,only: mpicopy_lsitem
    use precision
    use typedeftype,only:lsitem
    use lsparameters
    use decmpi_module, only: mpi_bcast_fullmolecule
    use DALTONINFO, only: ls_free
    use matrix_module
    use matrix_operations
    use dec_typedef_module,only: fullmolecule
    use tensor_basic_module
    use tensor_interface_module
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

    type(tensor) :: Tai
    type(tensor) :: Taibj

    ! Init MPI buffer
    ! ***************
    ! Main master:  Prepare for writing to buffer
    ! Local master: Receive buffer
    call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,MPI_COMM_LSDALTON)
    ! Integral lsitem
    ! ---------------
    call mpicopy_lsitem(MyLsitem,MPI_COMM_LSDALTON)
    call lsmpi_matrix_bufcopy(Dmat,.false.)    
    call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,MPI_COMM_LSDALTON)
    ! Full molecule bcasting
    ! **********************
    call mpi_bcast_fullmolecule(MyMolecule)
    
    ! Finalize MPI buffer
    ! *******************
    ! Main master:  Send stuff to local masters and deallocate temp. buffers
    ! Local master: Deallocate buffer etc.
    call full_canonical_ri_f12(MyMolecule,MyLsitem,Dmat,rimp2f12_energy,Taibj,Tai)
    call mat_free(Dmat)
    call ls_free(MyLsitem)
    call molecule_finalize(MyMolecule,.false.)

    call tensor_free(Tai)
    call tensor_free(Taibj)
    
  end subroutine full_canonical_rimp2f12_slave
#endif
