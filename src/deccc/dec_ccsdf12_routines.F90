!> @file
!> Full calculation
!> This file is mainly a playground for new developments, not intended to be included in a release.

module dec_ccsdf12_routines_module

#ifdef VAR_MPI   
  use infpar_module
  use lsmpi_type
  use lsmpi_bcast
  use lsmpi_reductionMod
  use decmpi_module
  use lsmpi_Buffer
  use lsmpi_Bcast
  use lsmpi_op
  use lsmpi_Param !LSMPIBROADCAST
  use lsmpi_typeParam
  use lsmpi_module
#endif

  use fundamental
  use precision
  use typedeftype!, only:lsitem
  use typedef
  use dec_typedef_module
  use matrix_module
  use matrix_operations
  use memory_handling
  use IchorErimoduleHost

  ! Tensor
  use tensor_interface_module  
  use reorder_frontend_module

  ! DEC DEPENDENCIES (within deccc directory)   
  ! *****************************************
  use dec_fragment_utils
  use CABS_operations
  use full_f12contractions
  use ccintegrals  
  use ri_util_module
  use BUILDAOBATCH
  use lsparameters !get_default_aos
  use molecule_module
  use rif12_integrals_module
 
  public :: get_f12_singles_and_doubles, get_f12A_fragment_energy

  private :: get_Cia_singles, &
  & get_Cijab_doubles

contains

!==========================================================
!===          Subroutines for DEC-CCSD[F12]             ===
!==========================================================
subroutine get_f12A_fragment_energy(MyFragment, taibj, tai, case, Fragment1, Fragment2)
    implicit none                                                                  
    
    !> Atomic fragment to be determined (Single or Pair fragment)                  
    type(decfrag), intent(inout) :: MyFragment
    !> t2EOS amplitudes stored in the order T(a,i,b,j)                             
    real(realk), intent(in), pointer :: taibj(:,:,:,:)                             
    !> t1EOS amplitudes stored in the order T(a,i)                                 
    real(realk), intent(in), pointer :: tai(:,:)                                   
    !> Case MODEL
    integer, intent(in) :: case
    !> Fragment 1 in the pair fragment 
    type(decfrag),intent(in), optional :: Fragment1                                
    !> Fragment 2 in the pair fragment 
    type(decfrag),intent(in), optional :: Fragment2
    !> Logical variable to check if this is a pair fragment                        
    logical :: dopair

   real(realk),pointer :: ABdecompC(:,:), ABdecompG(:,:)
   real(realk),pointer :: ABdecompF(:,:)
   logical :: ABdecompCreateC, ABdecompCreateG, ABdecompCreateF
   logical :: FORCEPRINT,use_bg_buf

   !Uia
   real(realk),pointer :: CalphaGkc(:)
   real(realk),pointer :: CalphaGka(:)

   real(realk),pointer :: CalphaCmn(:)
   real(realk),pointer :: CalphaCkc(:)

   !Via1
   real(realk),pointer :: CalphaFii(:)
   real(realk),pointer :: CalphaFia(:)

   !Via2
   real(realk),pointer :: CalphaCip(:)
   real(realk),pointer :: CalphaCap(:)
   real(realk),pointer :: CalphaGip(:)

   !Via3 + Via4
   real(realk),pointer :: CalphaCac(:) 
   real(realk),pointer :: CalphaGmn(:)

   !Cijab
   real(realk),pointer :: CalphaDia(:)
   real(realk),pointer :: CalphaGic(:)

   !Uijab
   !Nothing

   real(realk),pointer :: CoEOS(:,:)
   real(realk),pointer :: CoAOStot(:,:)
   real(realk),pointer :: CvAOS(:,:)
   real(realk),pointer :: Cfull(:,:)

   real(realk),pointer :: CMO_CABS(:,:)

   real(realk),pointer :: Fac(:,:) 

   logical, pointer :: dopair_occ(:,:)  


   !> F12 energy
   real(realk) :: EF12, EVia, EUia, ECijab, ECCSD, EMP2F12unc, EVijab,EUijab,E_VUC, ECCSDF12
   real(realk) :: EV1c,EV2c,EV3c,EV4c,EV1a,EV2a,EV3a4a, tmpJ

   !> Frozen core
   integer :: offset

   !> Number of Auxilliary Basis functions
   !> MPI related variables
   integer(kind=ls_mpik) :: node
   integer :: mynum,numnodes
   logical :: wakeslaves, master
   integer,pointer :: nAuxMPI(:)
   !> Indexing
   integer :: nAtoms,naux,natomsAux,MinAuxBatch
   !> Special treatment of Aux
   integer(kind=long) :: nsize,nsize1,nsize2,nsize3
   logical :: ChangedDefault
   integer :: oldAOdfAux, oldAORegular, nbasis2

   !> Number of Auxilliary Basis functions
   integer :: NBA, NBA2

   integer  :: noccEOS,nvirtAOS,nCABS,nbasis,ncabsAO,ncabsMO,noccAOStot,nocvAOS
   character :: intspec(5)
   integer :: ix, iy, i, j, c, k, m, n, alpha, beta, a, b
   integer :: lupri
 
   !Pointer workaround
   logical :: TensorTiling3C

#ifdef VAR_MPI
    master= (infpar%lg_mynum == infpar%master)
    mynum = infpar%lg_mynum
    numnodes = infpar%lg_nodtot
    wakeslaves = infpar%lg_nodtot.GT.1
    if(.NOT.master)lupri = 6
#else
    ! If MPI is not used, consider the single node to be "master"
    master=.true.
    mynum = 0
    numnodes = 1
    wakeslaves = .false.
#endif

   ! Offset: Used for frozen core
   if(DECinfo%frozencore) then
      offset = MyFragment%ncore
   else
      offset = 0
   end if

   noccEOS    = MyFragment%noccEOS
   nvirtAOS   = MyFragment%nvirtAOS 
   ncabsAO    = size(MyFragment%Ccabs,1)
   ncabsMO    = size(MyFragment%Ccabs,2)
   noccAOStot = MyFragment%nocctot  
   nocvAOS    = noccAOStot + nvirtAOS

   natoms    = MyFragment%natoms
   nbasis    = MyFragment%nbasis 

   nbasis2 = 0
   natomsaux = 0
   naux = 0

   !==============================================================
   != Waking up the slaves                                       =
   !==============================================================

#ifdef VAR_MPI
 if(wakeslaves .and. master) then
     call ls_mpibcast(DECCCSDF12RHS,infpar%master,infpar%lg_comm) !!!Parameters
     call mpi_communicate_get_f12_singles_and_doubles(t1,t2,MyFragment)
  endif
#endif

  !=================================================================
  != Step 0: Creating of dopair_occ                                =
  !=================================================================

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


  !=================================================================
  != Step 1: Wake up the slaves                                    =
  !=================================================================

#ifdef VAR_MPI  
  call mem_alloc(dopair_occ,noccEOS,noccEOS)

  if(master) then
     if(dopair) then
        call which_pairs_occ(Fragment1,Fragment2,MyFragment,dopair_occ)
     else
        dopair_occ = .TRUE.
     endif
  endif

  if(wakeslaves .and. master) then
     call ls_mpibcast(DECRIMP2F12,infpar%master,infpar%lg_comm)
     call mpi_communicate_MyFragment_f12(MyFragment,Taibj,fragcase,dopair)
  endif

  if(wakeslaves) then
     call ls_mpibcast(dopair_occ,noccEOS,noccEOS,infpar%master,infpar%lg_comm)
  endif

#else

  call mem_alloc(dopair_occ,noccEOS,noccEOS)
  dopair_occ = .FALSE.
  if(dopair) then
     call which_pairs_occ(Fragment1,Fragment2,MyFragment,dopair_occ)
  else
     dopair_occ = .TRUE.
  endif

#endif

   !========================================================
   !  Special treatment of Aux
   !========================================================
   call determine_maxBatchOrbitalsize(DECinfo%output,MyFragment%mylsitem%SETTING,MinAuxBatch,'D')

   IF(DECinfo%FullAuxAtomicExtent)THEN
      call getMolecularDimensions(MyFragment%mylsitem%INPUT%AUXMOLECULE,nAtomsAux,nBasis2,nAux)
   ELSE
      call getMolecularDimensions(MyFragment%mylsitem%SETTING%MOLECULE(1)%p,nAtomsAux,nBasis2,nAux)
      if(natoms.NE.natomsAux)call lsquit('Error in DEC RICCSDF12 get_Cia_singles natoms dim mismatch',-1)
   ENDIF

   IF(nAux.EQ.0)THEN
      WRITE(DECinfo%output,'(1X,A)')'DEC RICCSDF12 get_Cia_singles MEM: &
      &  Warning no Aux basis have been chosen for CCSDF12, Using Regular'
      ChangedDefault = .TRUE.
      call get_default_AOs(oldAORegular,oldAOdfAux) !the current values for Regular and Aux Basis 
      call set_default_AOs(oldAORegular,oldAORegular) !change to use Regular for Aux 
      call getMolecularDimensions(MyFragment%mylsitem%SETTING%MOLECULE(1)%p,nAtoms,nBasis2,nAux)
   ENDIF

   ! Creating a CoEOS matrix 
   call mem_alloc(CoEOS, MyFragment%nbasis, noccEOS)
   do i=1, MyFragment%noccEOS
      CoEOS(:,i) = MyFragment%Co(:,i)
   end do

   call mem_alloc(CoAOStot, MyFragment%nbasis, noccAOStot)
   do i=1,offset
      CoAOStot(:,i) = MyFragment%CoreMO(:,i)
   end do
   do i=1, MyFragment%noccAOS
      CoAOStot(:,i+offset) = MyFragment%Co(:,i)
   end do

   ! Creating a CvirtAOS matrix 
   call mem_alloc(CvAOS, MyFragment%nbasis, nvirtAOS)
   do i=1, nvirtAOS
      CvAOS(:,i) = MyFragment%Cv(:,i)
   end do

   ! Creating a CocvAOStot matrix 
    call mem_alloc(Cfull, MyFragment%nbasis, nocvAOS)
    do i=1,noccAOStot
       Cfull(:,i) = CoAOStot(:,i)
    end do
    do i=1,nvirtAOS
       Cfull(:,i+noccAOStot) = MyFragment%Cv(:,i)
    end do
   ! Creating a CMO_Cabs matrix 
   call mem_alloc(CMO_Cabs, ncabsAO, ncabsMO)
   do i=1, ncabsMO
      CMO_Cabs(:,i) = MyFragment%Ccabs(:,i)
   end do

   ! Creating a Fac matrix 
   call mem_alloc(Fac, nvirtAOS, ncabsMO)
   do a=1, nvirtAOS
      do c=1, ncabsMO
         Fac(a,c) = Myfragment%Fcp(c,a+noccAOStot)
      enddo
   enddo

#ifdef VAR_MPI
   !Special Thomas Tiling 
   TensorTiling3C = .TRUE.
#else
   TensorTiling3C = .FALSE.
#endif
   use_bg_buf = .FALSE.

   !Debuggin statements
   print *, "Before CIA term"
   print *, "naux"             , nAux
   print *, "nBA"              , nBA
   print *, "norm2(CoEOS)"     , norm2(CoEOS)
   print *, "norm2(CMO_Cabs)"  , norm2(CMO_Cabs)
   print *, "ncabsMO"          , ncabsMO
   print *, "ncabsAO"          , ncabsAO

   !==============================================================
   != Singles Uia  term                                          =
   !==============================================================
   call mem_alloc(ABdecompG,nAux,nAux)
   ABdecompCreateG = .TRUE.
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'C' !CABS AO basis function on center 4
   intspec(4) = 'G' !The Gaussian geminal operator g
   intspec(5) = 'G' !The Gaussian geminal operator g
   call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,ncabsAO,nAux,LUPRI, &
   & FORCEPRINT,wakeslaves,CoAOStot,noccAOStot,CMO_Cabs,ncabsMO, &
   & mynum,numnodes,CalphaGkc,NBA,ABdecompG,ABdecompCreateG,intspec,use_bg_buf,TensorTiling3C)
   ABdecompCreateG = .FALSE.
   call mem_dealloc(ABdecompG)

   call mem_alloc(ABdecompG,nAux,nAux)
   ABdecompCreateG = .TRUE.
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'G' !The Gaussian geminal operator g
   intspec(5) = 'G' !The Gaussian geminal operator g
   call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI, &
   & FORCEPRINT,wakeslaves,CoAOStot,noccAOStot,CvAOS,nvirtAOS, &
   & mynum,numnodes,CalphaGka,NBA,ABdecompG,ABdecompCreateG,intspec,use_bg_buf,TensorTiling3C)
   ABdecompCreateG = .FALSE.  
   call mem_dealloc(ABdecompG)

    call mem_alloc(ABdecompC,nAux,nAux)
    ABdecompCreateC = .TRUE.
    intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
    intspec(2) = 'R' !Regular AO basis function on center 3
    intspec(3) = 'R' !Regular AO basis function on center 4
    intspec(4) = 'C' 
    intspec(5) = 'C' 
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI,&
       & FORCEPRINT,wakeslaves,CoAOStot,noccAOStot,CoAOStot,noccAOStot,&
       & mynum,numnodes,CalphaCmn,NBA,ABdecompC,ABdecompCreateC,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateC = .FALSE.         
    call mem_dealloc(ABdecompC)

    call mem_alloc(ABdecompC,nAux,nAux)
    ABdecompCreateC = .TRUE.
    intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
    intspec(2) = 'R' !Regular AO basis function on center 3
    intspec(3) = 'C' !Regular AO basis function on center 4
    intspec(4) = 'C' 
    intspec(5) = 'C' 
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,ncabsAO,nAux,LUPRI,&
       & FORCEPRINT,wakeslaves,CoAOStot,noccAOStot,CMO_CABS,ncabsMO,&
       & mynum,numnodes,CalphaCkc,NBA,ABdecompC,ABdecompCreateC,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateC = .FALSE.         
    call mem_dealloc(ABdecompC)

    call get_uia_singles_energy(nBA,noccEOS,nvirtAOS,ncabsMO,noccAOStot,offset,&
    & CalphaGkc,CalphaGka,CalphaCmn,CalphaCkc,tai,EUia,dopair_occ) 

    print *,"Energy For Uia singles: ", EUia

    !call mem_dealloc(CalphaGkc)
    !call mem_dealloc(CalphaGka)

    !call mem_dealloc(CalphaCmn)
    !call mem_dealloc(CalphaCkc)

   !==============================================================
   != Singles Via_1c term                                        =
   !==============================================================

    call mem_alloc(ABdecompF,nAux,nAux)
    ABdecompCreateF = .TRUE.
    intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
    intspec(2) = 'R' !Regular AO basis function on center 3
    intspec(3) = 'R' !Regular AO basis function on center 4
    intspec(4) = 'F' !The Gaussian geminal operator g
    intspec(5) = 'F' !The Gaussian geminal operator g
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI, &
       & FORCEPRINT,wakeslaves,CoEOS,noccEOS,CoEOS,noccEOS, &
       & mynum,numnodes,CalphaFii,NBA,ABdecompF,ABdecompCreateF,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateF = .FALSE.          
    call mem_dealloc(ABdecompF)

    call mem_alloc(ABdecompF,nAux,nAux)
    ABdecompCreateF = .TRUE.
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI, &
       & FORCEPRINT,wakeslaves,CoEOS,noccEOS,CvAOS,nvirtAOS, &
       & mynum,numnodes,CalphaFia,NBA,ABdecompF,ABdecompCreateF,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateF = .FALSE.          
    call mem_dealloc(ABdecompF)
    
    call get_Via1c_singles_energy(nBA,noccEOS,nvirtAOS,CalphaFia,CalphaFii,tai,EV1c,dopair_occ) 
    print *,"Energy For Via1c singles energy: ", EV1c
    
    call mem_dealloc(CalphaFii)
    !call mem_dealloc(CalphaFia)

    !==============================================================
    != Singles Via_2c term                                        =
    !==============================================================
    call mem_alloc(ABdecompC,nAux,nAux)
    ABdecompCreateC = .TRUE.
    intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
    intspec(2) = 'R' !Regular AO basis function on center 3
    intspec(3) = 'R' !Regular AO basis function on center 4
    intspec(4) = 'C' !The Gaussian geminal operator g
    intspec(5) = 'C' !The Gaussian geminal operator g
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI, &
       & FORCEPRINT,wakeslaves,CvAOS,nvirtAOS,Cfull,nocvAOS, &
       & mynum,numnodes,CalphaCap,NBA,ABdecompC,ABdecompCreateC,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateC = .FALSE.          
    call mem_dealloc(ABdecompC)

    call mem_alloc(ABdecompC,nAux,nAux)
    ABdecompCreateC = .TRUE.
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI, &
       & FORCEPRINT,wakeslaves,CoEOS,noccEOS,Cfull,nocvAOS, &
       & mynum,numnodes,CalphaCip,NBA,ABdecompC,ABdecompCreateC,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateC = .FALSE.          
    call mem_dealloc(ABdecompC)

    call mem_alloc(ABdecompG,nAux,nAux)
    ABdecompCreateG = .TRUE.
    intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
    intspec(2) = 'R' !Regular AO basis function on center 3
    intspec(3) = 'R' !Regular AO basis function on center 4
    intspec(4) = 'G' !The Gaussian geminal operator g
    intspec(5) = 'G' !The Gaussian geminal operator g
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI, &
       & FORCEPRINT,wakeslaves,CoEOS,noccEOS,Cfull,nocvAOS, &
       & mynum,numnodes,CalphaGip,NBA,ABdecompG,ABdecompCreateG,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateG = .FALSE.          
    call mem_dealloc(ABdecompG)

    call get_Via2c_singles_energy(nBA,noccEOS,nvirtAOS,nocvAOS,CalphaCap,CalphaCip,CalphaGip,tai,EV2c,dopair_occ) 
    print *,"Energy For Via2c singles: ", EV2c

    call mem_dealloc(CalphaCip)
    !call mem_dealloc(CalphaCap)
    !call mem_dealloc(CalphaGip)

   !==============================================================
   != Singles Via_3c and Via_4c term                             =
   !==============================================================
   call mem_alloc(ABdecompC,nAux,nAux)
   ABdecompCreateC = .TRUE.
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'C' !Regular AO basis function on center 4
   intspec(4) = 'C' !The Gaussian geminal operator g
   intspec(5) = 'C' !The Gaussian geminal operator g
   call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,ncabsAO,nAux,LUPRI, &
   & FORCEPRINT,wakeslaves,CvAOS,nvirtAOS,CMO_CABS,ncabsMO, &
   & mynum,numnodes,CalphaCac,NBA,ABdecompC,ABdecompCreateC,intspec,use_bg_buf,TensorTiling3C)
   ABdecompCreateC = .FALSE.          
   call mem_dealloc(ABdecompC)

   !Note can be optimized by using aldready created Gip
    call mem_alloc(ABdecompG,nAux,nAux)
    ABdecompCreateG = .TRUE.
    intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
    intspec(2) = 'R' !Regular AO basis function on center 3
    intspec(3) = 'R' !Regular AO basis function on center 4
    intspec(4) = 'G' !The Gaussian geminal operator g
    intspec(5) = 'G' !The Gaussian geminal operator g
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI, &
       & FORCEPRINT,wakeslaves,CoAOStot,noccAOStot,CoAOStot,noccAOStot, &
       & mynum,numnodes,CalphaGmn,NBA,ABdecompG,ABdecompCreateG,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateG = .FALSE.          
    call mem_dealloc(ABdecompG)

    call get_Via3c4c_singles_energy(nBA,noccEOS,nvirtAOS,ncabsMO,noccAOStot,offset,& 
               & CalphaCap,CalphaCkc,CalphaCmn,CalphaCac,CalphaGmn,CalphaGkc,tai,EV3c,EV4c,dopair_occ) 
    print *,"Energy For Via3c singles: ", EV3c
    print *,"Energy For Via4c singles: ", EV4c

    !call mem_dealloc(CalphaCap)
    !call mem_dealloc(CalphaCkc)
    !call mem_dealloc(CalphaCmn)
    !call mem_dealloc(CalphaCac)

    !call mem_dealloc(CalphaGmn)
    !call mem_dealloc(CalphaGkc)

    !Debug

    !==============================================================
    != Doubles Cijab term                                         =
    !==============================================================
    !C(alpha*i,ncabsMO)*F(cabsMO,nvirt)

   call mem_alloc(ABdecompG,nAux,nAux)
   ABdecompCreateG = .TRUE.
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'C' !CABS AO basis function on center 4
   intspec(4) = 'G' !The Gaussian geminal operator g
   intspec(5) = 'G' !The Gaussian geminal operator g
   call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,ncabsAO,nAux,LUPRI, &
   & FORCEPRINT,wakeslaves,CoEOS,noccEOS,CMO_Cabs,ncabsMO, &
   & mynum,numnodes,CalphaGic,NBA,ABdecompG,ABdecompCreateG,intspec,use_bg_buf,TensorTiling3C)
   ABdecompCreateG = .FALSE.
   call mem_dealloc(ABdecompG)

    nsize = nBA*noccEOS*nvirtAOS
    call mem_alloc(CalphaDia,nsize)
    m = NBA*noccEOS       
    n = nvirtAOS
    k = ncabsMO         
    call dgemm('N','T',m,n,k,1.0E0_realk,CalphaGic,m,Fac,n,0.0E0_realk,CalphaDia,m)
    call mem_dealloc(Fac)
    !call mem_dealloc(CalphaGic)

    call get_Cijab_doubles_energy(nBA,noccEOS,nvirtAOS,noccAOStot,offset,CalphaGka,CalphaDia,taibj,ECijab,dopair_occ)
    print *,"Energy For Cijab doubles: ", ECijab 
    call mem_dealloc(CalphaDia)
    !call mem_dealloc(CalphaGka)

    !==============================================================
    != Doubles Vijab_1a term                                      =
    !==============================================================
    call get_Vijab_1a_doubles_energy(nBA,noccEOS,nvirtAOS,CalphaFia,taibj,EV1a,dopair_occ) 
    print *,"Energy For EV1a doubles: ", EV1a

    call mem_dealloc(CalphaFia)

    !==============================================================
    != Doubles Vijab_2a term                                      =
    !==============================================================
    call get_Vijab_2a_doubles_energy(nBA,noccEOS,nvirtAOS,nocvAOS,CalphaCap,CalphaGip,taibj,EV2a,dopair_occ) 
    print *,"Energy For EV2a doubles: ", EV2a

    !call mem_dealloc(CalphaCap)
    call mem_dealloc(CalphaGip)

    !==============================================================
    != Doubles Vijab_3a Vijab_4a term                             =
    !==============================================================
    call get_Vijab_3a4a_doubles_energy(nBA,noccEOS,nvirtAOS,ncabsMO,noccAOStot,offset,& 
    & CalphaCap,CalphaCac,CalphaGmn,CalphaGic,taibj,EV3a4a,dopair_occ) 
    print *,"Energy For EV3a4a doubles: ", EV3a4a 
    
    !call mem_dealloc(CalphaCap)
    !call mem_dealloc(CalphaCac)
    call mem_dealloc(CalphaGmn)
    call mem_dealloc(CalphaGic)

    !==============================================================
    != Doubles Uijab term                                         =
    !==============================================================
    call get_Uijab_doubles_energy(nBA,noccEOS,nvirtAOS,ncabsMO,noccAOStot,offset,& 
    & CalphaGkc,CalphaGka,CalphaCmn,CalphaCac,CalphaCap,CalphaCkc,taibj,EUijab,dopair_occ)
    print *,"Energy For Uijab doubles: ", EUijab

    call mem_dealloc(CalphaGkc)
    call mem_dealloc(CalphaGka)

    call mem_dealloc(CalphaCmn)
    call mem_dealloc(CalphaCac)

    call mem_dealloc(CalphaCap)
    call mem_dealloc(CalphaCkc)

    !Magic number
    E_VUC = -1.0E0_realk*(ECijab + EV1a + EV2a + EV3a4a + EUijab)
    print *, "Final E_VUC Energy:    ", E_VUC  

    !==============================================================
    != MP2-F12 energy for F12A                                    =
    !==============================================================
    !print *,"Energy For E_CCSD",Myfragment%energies(FRAGMODEL_OCCCCSD) 
    print *,"Energy For Delta_E^unc",Myfragment%energies(FRAGMODEL_RIMP2f12) 
   
    ECCSDF12 = Myfragment%energies(FRAGMODEL_RIMP2f12)+ EUia - (EV1c + EV2c + EV3c + EV4c) + E_VUC
 
    if(DECinfo%F12debug.AND.master) then
       print *, '----------------------------------------'
       write(*,'(1X,a,g25.16)') " E_Uia:    ", EUia
       print *, '----------------------------------------'
       print *, ' E_Via Singles                           '
       print *, '----------------------------------------'
       write(*,'(1X,a,g25.16)') " E_Via_1c:     ",-1.0E0_realk*EV1c      !Magic factors all over the place
       write(*,'(1X,a,g25.16)') " E_Via_2c:     ",-1.0E0_realk*EV2c
       write(*,'(1X,a,g25.16)') " E_Via_3c:     ",-1.0E0_realk*EV3c
       write(*,'(1X,a,g25.16)') " E_Via_4c:     ",-1.0E0_realk*EV4c
       write(*,'(1X,a,g25.16)') " E_Via   :     ",-1.0E0_realk*(EV1c + EV2c + EV3c + EV4c)
       print *, '----------------------------------------'
       write(*,'(1X,a,g25.16)') " E_Vijab + E_Cijab + E_Uijab: ", E_VUC
       write(*,'(1X,a,f20.10)') '----------------------------------------------'
       write(*,'(1X,a,f20.10)') '                  SUMMARY                     '
       write(*,'(1X,a,f20.10)') '----------------------------------------------'
       !write(*,'(1X,a,f20.10)') ' E_CCSD                                  = ',Myfragment%energies(FRAGMODEL_OCCCCSD)      
       write(*,'(1X,a,f20.10)') ' E_MP2-F12_unc                           = ',Myfragment%energies(FRAGMODEL_RIMP2f12)      
       write(*,'(1X,a,f20.10)') ' E_F12 Singles CORRECTION TO CCSD ENERGY = ',EUia - EV1c - EV2c - EV3c - EV4c
       write(*,'(1X,a,f20.10)') ' E_F12 Doubles CORRECTION TO CCSD ENERGY = ',E_VUC
       write(*,'(1X,a,f20.10)') ' E_F12 Total CORRETION TO CCSD ENERGY    = ',ECCSDF12
    endif

   !Energy
   Myfragment%energies(FRAGMODEL_CCSDF12iterA) = ECCSDF12
      
    call mem_dealloc(CoEOS)
    call mem_dealloc(CoAOStot)
    call mem_dealloc(CvAOS)
    call mem_dealloc(Cfull)
    call mem_dealloc(CMO_Cabs)
    
    call mem_dealloc(dopair_occ)
end subroutine get_f12A_fragment_energy
!
! 
subroutine get_f12_singles_and_doubles(t1,t2,MyFragment) 
   implicit none
   
   type(tensor), intent(inout) :: t1
   type(tensor), intent(inout) :: t2
   type(decfrag),intent(inout),optional :: MyFragment
   
   real(realk),pointer :: ABdecompC(:,:), ABdecompG(:,:)
   real(realk),pointer :: ABdecompF(:,:)
   logical :: ABdecompCreateC, ABdecompCreateG, ABdecompCreateF
   logical :: FORCEPRINT,use_bg_buf
   
   !Cia
   real(realk),pointer :: CalphaGka(:)
   real(realk),pointer :: CalphaGic(:)
   real(realk),pointer :: CalphaDii(:)
   
   !Uia
   real(realk),pointer :: CalphaGkc(:)
   real(realk),pointer :: CalphaCmn(:)
   real(realk),pointer :: CalphaCkc(:)

   !Via1
   real(realk),pointer :: CalphaFii(:)
   real(realk),pointer :: CalphaFia(:)

   !Via2
   real(realk),pointer :: CalphaCip(:)
   real(realk),pointer :: CalphaCap(:)
   real(realk),pointer :: CalphaGip(:)

   !Via3 + Via4
   real(realk),pointer :: CalphaCac(:) 
   real(realk),pointer :: CalphaGmn(:)

   !Cijab
   real(realk),pointer :: CalphaDia(:)

   real(realk),pointer :: CoAOS(:,:)
   real(realk),pointer :: CoAOStot(:,:)
   real(realk),pointer :: CvAOS(:,:)
   real(realk),pointer :: Cfull(:,:)
   
   real(realk),pointer :: CMO_CABS(:,:)
   
   real(realk),pointer :: Fci(:,:) 
   real(realk),pointer :: Fac(:,:) 
   
   !> Frozen core
   integer :: offset
   
   !> Number of Auxilliary Basis functions
   !> MPI related variables
   integer(kind=ls_mpik) :: node
   integer :: mynum,numnodes
   logical :: wakeslaves, master
   integer,pointer :: nAuxMPI(:)
   !> Indexing
   integer :: nAtoms,naux,natomsAux,MinAuxBatch
   !> Special treatment of Aux
   integer(kind=long) :: nsize,nsize1,nsize2,nsize3
   logical :: ChangedDefault
   integer :: oldAOdfAux, oldAORegular, nbasis2
   
   !> Number of Auxilliary Basis functions
   integer :: NBA, NBA2
   
   integer  :: noccAOS,nvirtAOS,nCABS,nbasis,ncabsAO,ncabsMO,noccAOStot,nocvAOS
   character :: intspec(5)
   integer :: ix, iy, i, j, c, k, m, n, alpha, beta, a, b
   integer :: lupri
   
   !Pointer workaround
   real(realk),pointer :: h(:), t2p(:,:,:,:), t1p(:,:)
   logical :: TensorTiling3C
   
#ifdef VAR_MPI
   master= (infpar%lg_mynum == infpar%master)
   mynum = infpar%lg_mynum
   numnodes = infpar%lg_nodtot
   wakeslaves = infpar%lg_nodtot.GT.1
   if(.NOT.master)lupri = 6
#else
   ! If MPI is not used, consider the single node to be "master"
   master=.true.
   mynum = 0
   numnodes = 1
   wakeslaves = .false.
#endif
   
   if(.not.tensor_is_Dense(t1)) call lsquit('ERROR get_Cia_singles_and_doubles',-1)
  
   ! Offset: Used for frozen core
   if(DECinfo%frozencore) then
      offset = MyFragment%ncore
   else
      offset = 0
   end if
   
   noccAOS    = MyFragment%noccAOS
   nvirtAOS   = MyFragment%nvirtAOS 
   ncabsAO    = size(MyFragment%Ccabs,1)
   ncabsMO    = size(MyFragment%Ccabs,2)
   noccAOStot = MyFragment%nocctot  
   nocvAOS    = noccAOStot + nvirtAOS
   
   natoms    = MyFragment%natoms
   nbasis    = MyFragment%nbasis 
   
   nbasis2 = 0
   natomsaux = 0
   naux = 0
      
   !==============================================================
   != Waking up the slaves                                       =
   !==============================================================
      
#ifdef VAR_MPI
 if(wakeslaves .and. master) then
     call ls_mpibcast(DECCCSDF12RHS,infpar%master,infpar%lg_comm) !!!Parameters
     call mpi_communicate_get_f12_singles_and_doubles(t1,t2,MyFragment)
  endif
#endif

   !========================================================
   !  Special treatment of Aux
   !========================================================
   call determine_maxBatchOrbitalsize(DECinfo%output,MyFragment%mylsitem%SETTING,MinAuxBatch,'D')

   IF(DECinfo%FullAuxAtomicExtent)THEN
      call getMolecularDimensions(MyFragment%mylsitem%INPUT%AUXMOLECULE,nAtomsAux,nBasis2,nAux)
   ELSE
      call getMolecularDimensions(MyFragment%mylsitem%SETTING%MOLECULE(1)%p,nAtomsAux,nBasis2,nAux)
      if(natoms.NE.natomsAux)call lsquit('Error in DEC RICCSDF12 get_Cia_singles natoms dim mismatch',-1)
   ENDIF

   IF(nAux.EQ.0)THEN
      WRITE(DECinfo%output,'(1X,A)')'DEC RICCSDF12 get_Cia_singles MEM: &
      &  Warning no Aux basis have been chosen for CCSDF12, Using Regular'
      ChangedDefault = .TRUE.
      call get_default_AOs(oldAORegular,oldAOdfAux) !the current values for Regular and Aux Basis 
      call set_default_AOs(oldAORegular,oldAORegular) !change to use Regular for Aux 
      call getMolecularDimensions(MyFragment%mylsitem%SETTING%MOLECULE(1)%p,nAtoms,nBasis2,nAux)
   ENDIF

   ! Creating a CoAOS matrix 
   call mem_alloc(CoAOS, MyFragment%nbasis, noccAOS)
   do i=1, MyFragment%noccAOS
      CoAOS(:,i) = MyFragment%Co(:,i)
   end do

   call mem_alloc(CoAOStot, MyFragment%nbasis, noccAOStot)
   do i=1,offset
      CoAOStot(:,i) = MyFragment%CoreMO(:,i)
   end do
   do i=1, MyFragment%noccAOS
      CoAOStot(:,i+offset) = MyFragment%Co(:,i)
   end do

   ! Creating a CvirtAOS matrix 
   call mem_alloc(CvAOS, MyFragment%nbasis, nvirtAOS)
   do i=1, nvirtAOS
      CvAOS(:,i) = MyFragment%Cv(:,i)
   end do

   ! Creating a CocvAOStot matrix 
   call mem_alloc(Cfull, MyFragment%nbasis, nocvAOS)
   do i=1,noccAOStot
      Cfull(:,i) = CoAOStot(:,i)
   end do
   do i=1,nvirtAOS
      Cfull(:,i+noccAOStot) = MyFragment%Cv(:,i)
   end do
   ! Creating a CMO_Cabs matrix 
   call mem_alloc(CMO_Cabs, ncabsAO, ncabsMO)
   do i=1, ncabsMO
      CMO_Cabs(:,i) = MyFragment%Ccabs(:,i)
   end do
 
   ! Creating a Fci matrix 
   call mem_alloc(Fci, ncabsMO, noccAOS)
   do i=1, noccAOS
      do c=1, ncabsMO
         Fci(c,i) = Myfragment%Fcp(c,i)
      enddo
   enddo

   ! Creating a Fac matrix 
   call mem_alloc(Fac, nvirtAOS, ncabsMO)
   do a=1, nvirtAOS
      do c=1, ncabsMO
         Fac(a,c) = Myfragment%Fcp(c,a+noccAOStot)
      enddo
   enddo


   !==============================================================
   != Pointer Workaround                                         =
   !==============================================================
   h => tensor_get_data_ptr(t2)
   t2p(1:nvirtAOS,1:noccAOS,1:nvirtAOS,1:noccAOS) => h
   h => tensor_get_data_ptr(t1)
   t1p(1:nvirtAOS,1:noccAOS) => h

#ifdef VAR_MPI
   !Special Thomas Tiling 
   TensorTiling3C = .TRUE.
#else
   TensorTiling3C = .FALSE.
#endif
   use_bg_buf = .FALSE.

   !==============================================================
   != Singles Cia term                                           =
   !==============================================================

   !Debuggin statements
   print *, "Before CIA term"
   print *, "naux"             , nAux
   print *, "nBA"              , nBA
   print *, "norm2(CoAOS)"     , norm2(CoAOS)
   print *, "norm2(CMO_Cabs)"  , norm2(CMO_Cabs)
   print *, "ncabsMO"          , ncabsMO
   print *, "ncabsAO"          , ncabsAO

   call mem_alloc(ABdecompG,nAux,nAux)
   ABdecompCreateG = .TRUE.
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'C' !CABS AO basis function on center 4
   intspec(4) = 'G' !The Gaussian geminal operator g
   intspec(5) = 'G' !The Gaussian geminal operator g
   call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,ncabsAO,nAux,LUPRI, &
   & FORCEPRINT,wakeslaves,CoAOS,noccAOS,CMO_Cabs,ncabsMO, &
   & mynum,numnodes,CalphaGic,NBA,ABdecompG,ABdecompCreateG,intspec,use_bg_buf,TensorTiling3C)
   ABdecompCreateG = .FALSE.
   call mem_dealloc(ABdecompG)

   nsize = nBA*noccAOS*noccAOS
   call mem_alloc(CalphaDii, nsize)
   m =  nBA*noccAOS                    ! D_ij = G_ic f_cj
   k =  ncabsMO
   n =  noccAOS
   call dgemm('N','N',m,n,k,1.0E0_realk,CalphaGic,m,Fci,k,0.0E0_realk,CalphaDii,m) 
   call mem_dealloc(Fci)

   call mem_alloc(ABdecompG,nAux,nAux)
   ABdecompCreateG = .TRUE.
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'G' !The Gaussian geminal operator g
   intspec(5) = 'G' !The Gaussian geminal operator g
   call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI, &
   & FORCEPRINT,wakeslaves,CoAOStot,noccAOStot,CvAOS,nvirtAOS, &
   & mynum,numnodes,CalphaGka,NBA,ABdecompG,ABdecompCreateG,intspec,use_bg_buf,TensorTiling3C)
   ABdecompCreateG = .FALSE.  
   call mem_dealloc(ABdecompG)

   call get_cia_singles(nBA,noccAOS,nvirtAOS,noccAOStot,offset,CalphaGka,CalphaDii,t1p) 
   !call mem_dealloc(CalphaGka)
   !call mem_dealloc(CalphaGic)
   call mem_dealloc(CalphaDii)

   !==============================================================
   != Singles Uia  term                                          =
   !==============================================================
   call mem_alloc(ABdecompG,nAux,nAux)
   ABdecompCreateG = .TRUE.
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'C' !CABS AO basis function on center 4
   intspec(4) = 'G' !The Gaussian geminal operator g
   intspec(5) = 'G' !The Gaussian geminal operator g
   call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,ncabsAO,nAux,LUPRI, &
   & FORCEPRINT,wakeslaves,CoAOStot,noccAOStot,CMO_Cabs,ncabsMO, &
   & mynum,numnodes,CalphaGkc,NBA,ABdecompG,ABdecompCreateG,intspec,use_bg_buf,TensorTiling3C)
   ABdecompCreateG = .FALSE.
   call mem_dealloc(ABdecompG)

    call mem_alloc(ABdecompC,nAux,nAux)
    ABdecompCreateC = .TRUE.
    intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
    intspec(2) = 'R' !Regular AO basis function on center 3
    intspec(3) = 'R' !Regular AO basis function on center 4
    intspec(4) = 'C' 
    intspec(5) = 'C' 
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI,&
       & FORCEPRINT,wakeslaves,CoAOStot,noccAOStot,CoAOStot,noccAOStot,&
       & mynum,numnodes,CalphaCmn,NBA,ABdecompC,ABdecompCreateC,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateC = .FALSE.         
    call mem_dealloc(ABdecompC)

    call mem_alloc(ABdecompC,nAux,nAux)
    ABdecompCreateC = .TRUE.
    intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
    intspec(2) = 'R' !Regular AO basis function on center 3
    intspec(3) = 'C' !Regular AO basis function on center 4
    intspec(4) = 'C' 
    intspec(5) = 'C' 
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,ncabsAO,nAux,LUPRI,&
       & FORCEPRINT,wakeslaves,CoAOStot,noccAOStot,CMO_CABS,ncabsMO,&
       & mynum,numnodes,CalphaCkc,NBA,ABdecompC,ABdecompCreateC,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateC = .FALSE.         
    call mem_dealloc(ABdecompC)

    call get_uia_singles(nBA,noccAOS,nvirtAOS,ncabsMO,noccAOStot,offset, &
                          & CalphaGkc,CalphaGka,CalphaCmn,CalphaCkc,t1p) 

    !call mem_dealloc(CalphaGkc)
    !call mem_dealloc(CalphaGka)
    !call mem_dealloc(CalphaCmn)
    !call mem_dealloc(CalphaCkc)

    !debug
    !t1p = 0.0E0_realk

   !==============================================================
   != Singles Via_1c term                                        =
   !==============================================================
    call mem_alloc(ABdecompF,nAux,nAux)
    ABdecompCreateF = .TRUE.
    intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
    intspec(2) = 'R' !Regular AO basis function on center 3
    intspec(3) = 'R' !Regular AO basis function on center 4
    intspec(4) = 'F' !The Gaussian geminal operator g
    intspec(5) = 'F' !The Gaussian geminal operator g
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI, &
       & FORCEPRINT,wakeslaves,CoAOS,noccAOS,CoAOS,noccAOS, &
       & mynum,numnodes,CalphaFii,NBA,ABdecompF,ABdecompCreateF,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateF = .FALSE.          
    call mem_dealloc(ABdecompF)

    call mem_alloc(ABdecompF,nAux,nAux)
    ABdecompCreateF = .TRUE.
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI, &
       & FORCEPRINT,wakeslaves,CoAOS,noccAOS,CvAOS,nvirtAOS, &
       & mynum,numnodes,CalphaFia,NBA,ABdecompF,ABdecompCreateF,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateF = .FALSE.          
    call mem_dealloc(ABdecompF)
    
    call get_Via1c_singles(nBA,noccAOS,nvirtAOS,CalphaFia,CalphaFii,t1p) 
    
    call mem_dealloc(CalphaFii)
    !call mem_dealloc(CalphaFia)

   !==============================================================
   != Singles Via_2c term                                        =
   !==============================================================
    call mem_alloc(ABdecompC,nAux,nAux)
    ABdecompCreateC = .TRUE.
    intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
    intspec(2) = 'R' !Regular AO basis function on center 3
    intspec(3) = 'R' !Regular AO basis function on center 4
    intspec(4) = 'C' !The Gaussian geminal operator g
    intspec(5) = 'C' !The Gaussian geminal operator g
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI, &
       & FORCEPRINT,wakeslaves,CvAOS,nvirtAOS,Cfull,nocvAOS, &
       & mynum,numnodes,CalphaCap,NBA,ABdecompC,ABdecompCreateC,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateC = .FALSE.          
    call mem_dealloc(ABdecompC)

    call mem_alloc(ABdecompC,nAux,nAux)
    ABdecompCreateC = .TRUE.
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI, &
       & FORCEPRINT,wakeslaves,CoAOS,noccAOS,Cfull,nocvAOS, &
       & mynum,numnodes,CalphaCip,NBA,ABdecompC,ABdecompCreateC,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateC = .FALSE.          
    call mem_dealloc(ABdecompC)

    call mem_alloc(ABdecompG,nAux,nAux)
    ABdecompCreateG = .TRUE.
    intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
    intspec(2) = 'R' !Regular AO basis function on center 3
    intspec(3) = 'R' !Regular AO basis function on center 4
    intspec(4) = 'G' !The Gaussian geminal operator g
    intspec(5) = 'G' !The Gaussian geminal operator g
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI, &
       & FORCEPRINT,wakeslaves,CoAOS,noccAOS,Cfull,nocvAOS, &
       & mynum,numnodes,CalphaGip,NBA,ABdecompG,ABdecompCreateG,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateG = .FALSE.          
    call mem_dealloc(ABdecompG)

    call get_Via2c_singles(nBA,noccAOS,nvirtAOS,nocvAOS,CalphaCap,CalphaCip,CalphaGip,t1p) 

    call mem_dealloc(CalphaCip)
    !call mem_dealloc(CalphaCap)
    !call mem_dealloc(CalphaGip)

   !==============================================================
   != Singles Via_3c + Via_4c term                               =
   !==============================================================
   call mem_alloc(ABdecompC,nAux,nAux)
   ABdecompCreateC = .TRUE.
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'C' !Regular AO basis function on center 4
   intspec(4) = 'C' !The Gaussian geminal operator g
   intspec(5) = 'C' !The Gaussian geminal operator g
   call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,ncabsAO,nAux,LUPRI, &
   & FORCEPRINT,wakeslaves,CvAOS,nvirtAOS,CMO_CABS,ncabsMO, &
   & mynum,numnodes,CalphaCac,NBA,ABdecompC,ABdecompCreateC,intspec,use_bg_buf,TensorTiling3C)
   ABdecompCreateC = .FALSE.          
   call mem_dealloc(ABdecompC)

   !Note can be optimized by using aldready created Gip
    call mem_alloc(ABdecompG,nAux,nAux)
    ABdecompCreateG = .TRUE.
    intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
    intspec(2) = 'R' !Regular AO basis function on center 3
    intspec(3) = 'R' !Regular AO basis function on center 4
    intspec(4) = 'G' !The Gaussian geminal operator g
    intspec(5) = 'G' !The Gaussian geminal operator g
    call Build_CalphaMO2(MyFragment%MyLsitem,master,nbasis,nbasis,nAux,LUPRI, &
       & FORCEPRINT,wakeslaves,CoAOStot,noccAOStot,CoAOStot,noccAOStot, &
       & mynum,numnodes,CalphaGmn,NBA,ABdecompG,ABdecompCreateG,intspec,use_bg_buf,TensorTiling3C)
    ABdecompCreateG = .FALSE.          
    call mem_dealloc(ABdecompG)

    call get_Via3c4c_singles(nBA,noccAOS,nvirtAOS,ncabsMO,noccAOStot,offset,& 
               & CalphaCap,CalphaCkc,CalphaCmn,CalphaCac,CalphaGmn,CalphaGkc,t1p) 

  !  DO a=1,nvirtAOS
  !     DO i=1,noccAOS
  !        if(abs(t1p(a,i))>1E-8) then
  !           print *, "a i Vai(a,i) ",a,i,t1p(a,i)
  !        endif
  !     ENDDO
  !  ENDDO  

    !call mem_dealloc(CalphaCap)
    !call mem_dealloc(CalphaCkc)
    !call mem_dealloc(CalphaCmn)
    !call mem_dealloc(CalphaCac)
    !call mem_dealloc(CalphaGmn)
    !call mem_dealloc(CalphaGkc)

   !==============================================================
   != Doubles Cijab term                                         =
   !==============================================================
   nsize = nBA*noccAOS*nvirtAOS
   call mem_alloc(CalphaDia,nsize)
   m = NBA*noccAOS       
   k = ncabsMO         
   n = nvirtAOS
   call dgemm('N','T',m,n,k,1.0E0_realk,CalphaGic,m,Fac,n,0.0E0_realk,CalphaDia,m)
   call mem_dealloc(Fac)

   call get_Cijab_doubles(nBA,noccAOS,nvirtAOS,noccAOStot,offset,CalphaGka,CalphaDia,t2p)

   !call mem_dealloc(CalphaGka)
   call mem_dealloc(CalphaDia)
   !call mem_dealloc(CalphaGic)

   !debug
   !t2p = 0.0E0_realk

   !==============================================================
   != Doubles Vijab_1a term                                      =
   !==============================================================
   call get_Vijab_1a_doubles(nBA,noccAOS,nvirtAOS,CalphaFia,t2p) 
   call mem_dealloc(CalphaFia)

   !==============================================================
   != Doubles Vijab_2a term                                      =
   !==============================================================
   call get_Vijab_2a_doubles(nBA,noccAOS,nvirtAOS,nocvAOS,CalphaCap,CalphaGip,t2p) 
   
   !call mem_dealloc(CalphaCap)
   call mem_dealloc(CalphaGip)

   !==============================================================
   != Doubles Vijab_3a Vijab_4a term                             =
   !==============================================================
   call get_Vijab_3a4a_doubles(nBA,noccAOS,nvirtAOS,ncabsMO,noccAOStot,offset,& 
   & CalphaCap,CalphaCac,CalphaGmn,CalphaGic,t2p) 

   !call mem_dealloc(CalphaCap)
   !call mem_dealloc(CalphaCac)
   call mem_dealloc(CalphaGmn)
   call mem_dealloc(CalphaGic)

  ! do a=1, nvirtAOS
  !    do i=1, noccAOS
  !       do b=1, nvirtAOS 
  !          do j=1, noccAOS
  !             if(abs(t2p(a,i,b,j))>1E-10) then 
  !                print *, "Vaibj(a,i,b,j) ", a, i, b, j, t2p(a,i,b,j)                    
  !             endif
  !          enddo
  !       enddo
  !    enddo
  ! enddo
   
   !==============================================================
   != Doubles Uijab term                                         =
   !==============================================================
   call get_Uijab_doubles(nBA,noccAOS,nvirtAOS,ncabsMO,noccAOStot,offset,& 
   & CalphaGkc,CalphaGka,CalphaCmn,CalphaCac,CalphaCap,CalphaCkc,t2p)

   call mem_dealloc(CalphaGkc)
   call mem_dealloc(CalphaGka)

   call mem_dealloc(CalphaCmn)
   call mem_dealloc(CalphaCac)

   call mem_dealloc(CalphaCap)
   call mem_dealloc(CalphaCkc)

   call mem_dealloc(CoAOS)
   call mem_dealloc(CoAOStot)
   call mem_dealloc(CvAOS)
   call mem_dealloc(Cfull)
   call mem_dealloc(CMO_Cabs)

#ifdef VAR_MPI
   if(infpar%lg_nodtot>1) then
      call tensor_switch_access(t1)
      call tensor_switch_access(t2)
   endif
#else

#endif

end subroutine get_f12_singles_and_doubles
!
!
subroutine get_cia_singles(nBA,nocc,nvirt,noccfull,offset,CalphaGka,CalphaDii,Tai)
 
   implicit none
   integer,intent(in)        :: nBA,nocc,nvirt,noccfull,offset
   real(realk),intent(in)    :: CalphaGka(nBA,nocc,nvirt)
   real(realk),intent(in)    :: CalphaDii(nBA,nocc,nocc)
   real(realk),intent(inout) :: Tai(nvirt,nocc)
   real(realk) :: tmpJ, tmpK, EK, EJ
   ! local variables
   integer :: a,b,i,j,alpha
   real(realk) :: tmp(nvirt,nocc)

   print *,"noccfull", noccfull
   print *,"offset", offset

   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(a,i,j,alpha,&
   !$OMP tmpJ,tmpK) SHARED(nBA,nocc,nvirt,CalphaGia,CalphaDii,tmp) 
   DO i=1,nocc
      DO a=1,nvirt
         EJ = 0.0E0_realk
         EK = 0.0E0_realk
         DO j = 1, nocc
            tmpJ = 0.0E0_realk
            tmpK = 0.0E0_realk
            DO alpha = 1, nBA
               tmpJ = tmpJ + CalphaGka(alpha,i+offset,a)*CalphaDii(alpha,j,j)
               tmpK = tmpK + CalphaGka(alpha,j+offset,a)*CalphaDii(alpha,i,j)
            ENDDO
            EJ = EJ + tmpJ
            EK = EK + tmpK
         ENDDO
         tmp(a,i) = 0.625E0_realk*EJ - 0.125E0_realk*EK  
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO

 !  DO a=1,nvirt
 !     DO i=1,nocc
 !        if(abs(tmp(a,i))>1E-8) then
 !           print *, "a i Cai(a,i) ",a,i,tmp(a,i)
 !        endif
 !     ENDDO
 !  ENDDO  

#ifdef VAR_MPI
   if(infpar%lg_nodtot.GT.1) then
    call lsmpi_reduction(tmp,nvirt,nocc,infpar%master,infpar%lg_comm)

   endif

   !The correct result will only be produced on master
   if(infpar%lg_mynum == infpar%master) then
      call daxpy(nocc*nvirt,1.0E0_realk,tmp,1,tai,1)
   endif
#else
      call daxpy(nocc*nvirt,1.0E0_realk,tmp,1,tai,1)
#endif
end subroutine get_cia_singles
!
!
subroutine get_uia_singles(nBA,nocc,nvirt,ncabs,noccfull,offset,& 
                       & CalphaGkc,CalphaGka,CalphaCmn,CalphaCkc,tai)
   implicit none
   integer,intent(in)        :: nBA,nocc,nvirt,ncabs,noccfull,offset
   real(realk),intent(in)    :: CalphaGkc(nBA,noccfull,ncabs)
   real(realk),intent(in)    :: CalphaGka(nBA,noccfull,nvirt)

   real(realk),intent(in)    :: CalphaCmn(nBA,noccfull,noccfull)
   real(realk),intent(in)    :: CalphaCkc(nBA,noccfull,ncabs)

   real(realk),intent(inout) :: Tai(nvirt,nocc)
   real(realk) :: tmpJ, tmpK, tmpR, EJ, EK
   ! local variables
   integer :: a,b,i,j,k,c,alpha
   real(realk) :: tmp(nvirt,nocc)

   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(a,i,j,k,c,alpha,&
   !$OMP tmpJ,tmpK,tmpR) SHARED(nBA,nocc,nvirt,ncabs,CalphaGia,CalphaGic,& 
   !$OMP CalphaCii,CalphaCic,tmp) 
   DO i=1,nocc
      DO a=1,nvirt
         EJ = 0.0E0_realk
         EK = 0.0E0_realk
         DO j=1,nocc
            DO k=1,noccfull
               DO c=1,ncabs
                  tmpJ  = 0.0E0_realk
                  tmpK  = 0.0E0_realk
                  tmpR  = 0.0E0_realk
                  DO alpha=1,nBA
                     tmpR = tmpR + CalphaGkc(alpha,k,c)*CalphaGka(alpha,j+offset,a)
                     tmpJ = tmpJ + CalphaCmn(alpha,j+offset,i+offset)*CalphaCkc(alpha,k,c)
                     tmpK = tmpK + CalphaCmn(alpha,k,i+offset)*CalphaCkc(alpha,j+offset,c)
                  ENDDO
                  EJ = EJ + tmpJ*tmpR
                  EK = EK + tmpK*tmpR
               ENDDO
            ENDDO
         ENDDO
         tmp(a,i) = -1.0E0_realk*(0.625E0_realk*EJ-0.125E0_realk*EK) 
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO

  ! DO a=1,nvirt
  !    DO i=1,nocc
  !       if(abs(tmp(a,i))>1E-8) then
  !          print *, "a i Uai(a,i) ",a,i,tmp(a,i)
  !       endif
  !    ENDDO
  ! ENDDO  

   call daxpy(nocc*nvirt,1.0E0_realk,tmp,1,tai,1)
end subroutine get_uia_singles
!
!
subroutine get_uia_singles_energy(nBA,nocc,nvirt,ncabs,noccfull,offset,& 
             & CalphaGkc,CalphaGka,CalphaCmn,CalphaCkc,tai,EJK,dopair_occ_in)
   implicit none
   integer,intent(in)        :: nBA,nocc,nvirt,ncabs,noccfull,offset
   real(realk),intent(in)    :: CalphaGkc(nBA,noccfull,ncabs)
   real(realk),intent(in)    :: CalphaGka(nBA,noccfull,nvirt)

   real(realk),intent(in)    :: CalphaCmn(nBA,noccfull,noccfull)
   real(realk),intent(in)    :: CalphaCkc(nBA,noccfull,ncabs)

   real(realk),intent(in) :: Tai(nvirt,nocc)
   real(realk) :: tmpJ, tmpK, tmpR, EJ, EK
   real(realk),intent(inout) :: EJK

   ! local variables
   integer :: a,b,i,j,k,c,alpha
   real(realk) :: tmp(nvirt,nocc)

   !Dopair
   logical,intent(in),optional :: dopair_occ_in(nocc,nocc)
   logical :: dopair_occ(nocc,nocc)
   if(present(dopair_occ_in)) then                                                                                               
      dopair_occ = dopair_occ_in 
   else
      dopair_occ = .TRUE.                                                                                                  
   endif 
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(a,i,j,k,c,alpha,&
   !$OMP tmpJ,tmpK,tmpR) SHARED(nBA,nocc,nvirt,ncabs,CalphaGia,CalphaGic,& 
   !$OMP CalphaCii,CalphaCic,tmp) 
   DO i=1,nocc
      DO a=1,nvirt
         EJ = 0.0E0_realk
         EK = 0.0E0_realk
         DO j=1,nocc
            if(dopair_occ(i,j)) then
               DO k=1,noccfull
                  DO c=1,ncabs
                     tmpJ  = 0.0E0_realk
                     tmpK  = 0.0E0_realk
                     tmpR  = 0.0E0_realk
                     DO alpha=1,nBA
                        tmpR = tmpR + CalphaGkc(alpha,k,c)*CalphaGka(alpha,j+offset,a)
                        tmpJ = tmpJ + CalphaCmn(alpha,j+offset,i+offset)*CalphaCkc(alpha,k,c)
                        tmpK = tmpK + CalphaCmn(alpha,k,i+offset)*CalphaCkc(alpha,j+offset,c)
                     ENDDO
                     EJ = EJ + tmpJ*tmpR
                     EK = EK + tmpK*tmpR
                  ENDDO
               ENDDO
            endif
         ENDDO
         tmp(a,i) = -1.0E0_realk*(0.625E0_realk*EJ-0.125E0_realk*EK) 
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
   EJK = 0.0E0_realk
   DO i=1,nocc
      DO a=1,nvirt
         EJK = EJK + 2.0E0_realk*tmp(a,i)*tai(a,i)
      ENDDO
   ENDDO

   EJK = (-1.0E0_realk)*EJK !Magic factor
end subroutine get_uia_singles_energy
!
!
subroutine get_vijab_1a_doubles(nba,nocc,nvirt,CalphaFia,taibj)
   implicit none
   integer,intent(in)        :: nba,nocc,nvirt
   real(realk),intent(in)    :: CalphaFia(nba,nocc,nvirt)
   real(realk),intent(inout) :: taibj(nvirt,nocc,nvirt,nocc)
   real(realk) :: tmpJ, tmpK
   ! local variables
   integer :: a,b,i,j,alpha
   real(realk) :: tmp(nvirt,nocc,nvirt,nocc)

   !$omp parallel do collapse(2) default(none) private(a,i,j,k,c,alpha,&
   !$omp tmpj,tmpk) shared(nba,nocc,nvirt,calphac,calphad,tmp) 
   do i=1,nocc
      do j=1,nocc
         do a=1,nvirt
            do b=1,nvirt
               tmpJ  = 0.0e0_realk
               tmpK  = 0.0e0_realk
               do alpha=1,nba
                  tmpJ = tmpJ + CalphaFia(alpha,i,a)*CalphaFia(alpha,j,b)
                  tmpK = tmpK + calphaFia(alpha,j,a)*CalphaFia(alpha,i,b)
               enddo
               tmp(a,i,b,j) = 3.0E0_realk/8.0E0_realk*tmpJ + 1.0E0_realk/8.0E0_realk*tmpK
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   call daxpy(nvirt*nocc*nvirt*nocc,1.0e0_realk,tmp,1,taibj,1)
end subroutine get_vijab_1a_doubles
!
!
subroutine get_vijab_1a_doubles_energy(nba,nocc,nvirt,CalphaFia,taibj,EJK,dopair_occ_in)
   implicit none
   integer,intent(in)        :: nba,nocc,nvirt
   real(realk),intent(in)    :: CalphaFia(nba,nocc,nvirt)
   real(realk),intent(in)    :: taibj(nvirt,nocc,nvirt,nocc)
   real(realk),intent(inout) :: EJK
   real(realk) :: tmpJ, tmpK
   ! local variables
   integer :: a,b,i,j,alpha
   real(realk) :: tmp(nvirt,nocc,nvirt,nocc)

   !Dopair
   logical,intent(in),optional :: dopair_occ_in(nocc,nocc)
   logical :: dopair_occ(nocc,nocc)
   if(present(dopair_occ_in)) then                                                                                               
      dopair_occ = dopair_occ_in 
   else
      dopair_occ = .TRUE.                                                                                                  
   endif 

   !$omp parallel do collapse(2) default(none) private(a,i,j,k,c,alpha,&
   !$omp tmpj,tmpk) shared(nba,nocc,nvirt,calphac,calphad,tmp) 
   do i=1,nocc
      do j=1,nocc
         if(dopair_occ(I,J)) then    
         do a=1,nvirt
            do b=1,nvirt
               tmpJ  = 0.0e0_realk
               tmpK  = 0.0e0_realk
               do alpha=1,nba
                  tmpJ = tmpJ + CalphaFia(alpha,i,a)*CalphaFia(alpha,j,b)
                  tmpK = tmpK + calphaFia(alpha,j,a)*CalphaFia(alpha,i,b)
               enddo
               tmp(a,i,b,j) = 3.0E0_realk/8.0E0_realk*tmpJ + 1.0E0_realk/8.0E0_realk*tmpK
            enddo
         enddo
       endif
      enddo
   enddo
   !$omp end parallel do

   EJK = 0.0E0_realk
   DO i=1,nocc
      DO j=1,nocc
         if(dopair_occ(I,J)) then
         DO a=1,nvirt
            DO b=1,nvirt
               EJK = EJK + (2.0E0_realk*tmp(a,i,b,j) - tmp(a,j,b,i))*taibj(a,i,b,j)
            ENDDO
         ENDDO
         endif
      ENDDO
   ENDDO
end subroutine get_vijab_1a_doubles_energy
!
!
subroutine get_vijab_2a_doubles(nba,nocc,nvirt,nocv,CalphaCap,CalphaGip,taibj,dopair_occ_in)
   implicit none
   integer,intent(in)        :: nba,nocc,nvirt,nocv
   real(realk),intent(in)    :: CalphaCap(nba,nvirt,nocv)
   real(realk),intent(in)    :: CalphaGip(nba,nocc,nocv)
   real(realk),intent(inout) :: taibj(nvirt,nocc,nvirt,nocc)
   real(realk) :: tmpj, tmpk, tmpR, EJ, EK
   ! local variables
   integer :: a,b,i,j,p,q,alpha
   real(realk) :: tmp(nvirt,nocc,nvirt,nocc)
   !Dopair
   logical,intent(in),optional :: dopair_occ_in(nocc,nocc)
   logical :: dopair_occ(nocc,nocc)
   if(present(dopair_occ_in)) then                                                                                               
      dopair_occ = dopair_occ_in 
   else
      dopair_occ = .TRUE.                                                                                                  
   endif 
   !$omp parallel do collapse(2) default(none) private(a,i,j,k,c,alpha,&
   !$omp tmpj,tmpk) shared(nba,nocc,nvirt,calphac,calphad,tmp) 
   do i=1,nocc
      do j=1,nocc
         if(dopair_occ(I,J)) then    
            do a=1,nvirt
               do b=1,nvirt
                  EJ = 0.0E0_realk
                  EK = 0.0E0_realk
                  do p=1,nocv
                     do q=1,nocv
                        tmpJ = 0.0e0_realk
                        tmpK = 0.0e0_realk
                        tmpR = 0.0e0_realk
                        do alpha=1,nba
                           tmpR = tmpR + CalphaCap(alpha,a,p)*CalphaCap(alpha,b,q)
                           tmpJ = tmpJ + CalphaGip(alpha,i,p)*CalphaGip(alpha,j,q)
                           tmpK = tmpK + CalphaGip(alpha,j,p)*CalphaGip(alpha,i,q)
                        enddo
                        EJ = EJ + tmpJ*tmpR
                        EK = EK + tmpK*tmpR
                     enddo
                  enddo
                  tmp(a,i,b,j) = -1.0E0_realk*(3.0E0_realk/8.0E0_realk*EJ + 1.0E0_realk/8.0E0_realk*EK)
               enddo
            enddo
         endif
      enddo
   enddo
   !$omp end parallel do
   call daxpy(nvirt*nocc*nvirt*nocc,1.0e0_realk,tmp,1,taibj,1)
end subroutine get_vijab_2a_doubles
!
!
subroutine get_vijab_2a_doubles_energy(nba,nocc,nvirt,nocv,CalphaCap,CalphaGip,taibj,EJK,dopair_occ_in)
implicit none
   integer,intent(in)        :: nba,nocc,nvirt,nocv
   real(realk),intent(in)    :: CalphaCap(nba,nvirt,nocv)
   real(realk),intent(in)    :: CalphaGip(nba,nocc,nocv)
   real(realk),intent(in)    :: taibj(nvirt,nocc,nvirt,nocc)
   real(realk),intent(inout) :: EJK  
 
   real(realk) :: tmpj, tmpk, tmpR, EJ, EK
   ! local variables
   integer :: a,b,i,j,p,q,alpha
   real(realk) :: tmp(nvirt,nocc,nvirt,nocc)

   !Dopair
   logical,intent(in),optional :: dopair_occ_in(nocc,nocc)
   logical :: dopair_occ(nocc,nocc)
   if(present(dopair_occ_in)) then                                                                                               
      dopair_occ = dopair_occ_in 
   else
      dopair_occ = .TRUE.                                                                                                  
   endif 

   !$omp parallel do collapse(2) default(none) private(a,i,j,k,c,alpha,&
   !$omp tmpj,tmpk) shared(nba,nocc,nvirt,calphac,calphad,tmp) 
   do i=1,nocc
      do j=1,nocc
         if(dopair_occ(I,J)) then    
            do a=1,nvirt
               do b=1,nvirt
                  EJ = 0.0E0_realk
                  EK = 0.0E0_realk
                  do p=1,nocv
                     do q=1,nocv
                        tmpJ = 0.0e0_realk
                        tmpK = 0.0e0_realk
                        tmpR = 0.0e0_realk
                        do alpha=1,nba
                           tmpR = tmpR + CalphaCap(alpha,a,p)*CalphaCap(alpha,b,q)
                           tmpJ = tmpJ + CalphaGip(alpha,i,p)*CalphaGip(alpha,j,q)
                           tmpK = tmpK + CalphaGip(alpha,j,p)*CalphaGip(alpha,i,q)
                        enddo
                        EJ = EJ + tmpJ*tmpR
                        EK = EK + tmpK*tmpR
                     enddo
                  enddo
                  tmp(a,i,b,j) = -1.0E0_realk*(0.375e0_realk*EJ + 0.125e0_realk*EK)
               enddo
            enddo
         endif
      enddo
   enddo
   !$omp end parallel do

   EJK = 0.0E0_realk
   DO i=1,nocc
      DO j=1,nocc
         if(dopair_occ(I,J)) then
         DO a=1,nvirt
            DO b=1,nvirt
               EJK = EJK + (2.0E0_realk*tmp(a,i,b,j) - tmp(a,j,b,i))*taibj(a,i,b,j)
            ENDDO
         ENDDO
         endif
      ENDDO
   ENDDO
end subroutine get_vijab_2a_doubles_energy
!
!
subroutine get_vijab_3a4a_doubles(nba,nocc,nvirt,ncabs,noccfull,offset,& 
              & CalphaCap,CalphaCac,CalphaGmn,CalphaGic,taibj)
   implicit none
   integer,intent(in)        :: nba,nocc,nvirt,ncabs,noccfull,offset
   real(realk),intent(in)    :: CalphaCap(nba,nvirt,noccfull)
   real(realk),intent(in)    :: CalphaCac(nba,nvirt,ncabs)
   real(realk),intent(in)    :: CalphaGmn(nba,noccfull,noccfull)
   real(realk),intent(in)    :: CalphaGic(nba,nocc,ncabs)
   real(realk),intent(inout) :: taibj(nvirt,nocc,nvirt,nocc)

   real(realk) :: tmpj, tmpk, tmpR1,tmpR2, EJ, EK, tmpG1, tmpG2
   ! local variables
   integer :: a,b,i,j,c,m,alpha,beta
   real(realk) :: tmp(nvirt,nocc,nvirt,nocc)

   !$omp parallel do collapse(2) default(none) private(a,b,i,j,m,c,alpha,&
   !$omp tmpj,tmpk) shared(nba,nocc,nvirt,calphaCai,calphaCac,CalphaGii,CalphaGic,tmp) 
   do i=1,nocc
      do j=1,nocc
         do a=1,nvirt
            do b=1,nvirt
               EJ = 0.0E0_realk
               EK = 0.0E0_realk
               do m=1,noccfull
                  do c=1,ncabs
                     tmpR1 = 0.0e0_realk
                     tmpR2 = 0.0e0_realk
                     tmpG1 = 0.0e0_realk 
                     tmpG2 = 0.0e0_realk
                     do alpha=1,nba
                        tmpR1 = tmpR1 + CalphaCap(alpha,a,m)*CalphaCac(alpha,b,c)
                        tmpR2 = tmpR2 + CalphaCap(alpha,b,m)*CalphaCac(alpha,a,c)
                        tmpG1 = tmpG1 + CalphaGmn(alpha,i+offset,m)*CalphaGic(alpha,j,c) 
                        tmpG2 = tmpG2 + CalphaGmn(alpha,j+offset,m)*CalphaGic(alpha,i,c) 
                     enddo
                     EJ = EJ + (tmpR1*tmpG1 + tmpR2*tmpG2)
                     EK = EK + (tmpR1*tmpG2 + tmpR2*tmpG1)
                  enddo
               enddo
               tmp(a,i,b,j) = -1.E0_realk*(0.375e0_realk*EJ + 0.125e0_realk*EK) 
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   call daxpy(nvirt*nocc*nvirt*nocc,1.0e0_realk,tmp,1,taibj,1)
end subroutine get_vijab_3a4a_doubles
!
!
subroutine get_vijab_3a4a_doubles_energy(nba,nocc,nvirt,ncabs,noccfull,offset,& 
              & CalphaCap,CalphaCac,CalphaGmn,CalphaGic,taibj,EJK,dopair_occ_in)
   implicit none
   integer,intent(in)        :: nba,nocc,nvirt,ncabs,noccfull,offset
   real(realk),intent(in)    :: CalphaCap(nba,nvirt,noccfull)
   real(realk),intent(in)    :: CalphaCac(nba,nvirt,ncabs)
   real(realk),intent(in)    :: CalphaGmn(nba,noccfull,noccfull)
   real(realk),intent(in)    :: CalphaGic(nba,nocc,ncabs)
   real(realk),intent(in)    :: taibj(nvirt,nocc,nvirt,nocc)
   real(realk),intent(inout) :: EJK
   real(realk) :: tmpj, tmpk, tmpR1,tmpR2, EJ, EK, tmpG1, tmpG2
   ! local variables
   integer :: a,b,i,j,c,m,alpha,beta
   real(realk) :: tmp(nvirt,nocc,nvirt,nocc)
   !Dopair
   logical,intent(in),optional :: dopair_occ_in(nocc,nocc)
   logical :: dopair_occ(nocc,nocc)
   if(present(dopair_occ_in)) then                                                                                               
      dopair_occ = dopair_occ_in 
   else
      dopair_occ = .TRUE.                                                                                                  
   endif 
   !$omp parallel do collapse(2) default(none) private(a,b,i,j,m,c,alpha,&
   !$omp tmpj,tmpk) shared(nba,nocc,nvirt,calphaCai,calphaCac,CalphaGii,CalphaGic,tmp) 
   do i=1,nocc
      do j=1,nocc
            do a=1,nvirt
               do b=1,nvirt
                  EJ = 0.0E0_realk
                  EK = 0.0E0_realk
                  do m=1,noccfull
                     do c=1,ncabs
                        tmpR1 = 0.0e0_realk
                        tmpR2 = 0.0e0_realk
                        tmpG1 = 0.0e0_realk
                        tmpG2 = 0.0e0_realk
                        do alpha=1, nba
                           tmpR1 = tmpR1 + CalphaCap(alpha,a,m)*CalphaCac(alpha,b,c)
                           tmpR2 = tmpR2 + CalphaCap(alpha,b,m)*CalphaCac(alpha,a,c)
                           tmpG1 = tmpG1 + CalphaGmn(alpha,i+offset,m)*CalphaGic(alpha,j,c) 
                           tmpG2 = tmpG2 + CalphaGmn(alpha,j+offset,m)*CalphaGic(alpha,i,c) 
                        enddo
                        EJ = EJ + (tmpR1*tmpG1 + tmpR2*tmpG2)
                        EK = EK + (tmpR1*tmpG2 + tmpR2*tmpG1)
                     enddo
                  enddo
                  tmp(a,i,b,j) = -1.E0_realk*(0.375e0_realk*EJ + 0.125e0_realk*EK) 
               enddo
            enddo
      enddo
   enddo
   !$omp end parallel do

   EJK = 0.0E0_realk
   DO i=1,nocc
      DO j=1,nocc
         if(dopair_occ(I,J)) then
         DO a=1,nvirt
            DO b=1,nvirt
               EJK = EJK + (2.0E0_realk*tmp(a,i,b,j) - tmp(a,j,b,i))*taibj(a,i,b,j)
            ENDDO
         ENDDO
         endif
      ENDDO
   ENDDO

end subroutine get_vijab_3a4a_doubles_energy
!
!
subroutine get_Via1c_singles(nba,nocc,nvirt,calphaFia,calphaFii,tai)
   implicit none
   integer,intent(in)        :: nba,nocc,nvirt
   real(realk),intent(in)    :: calphaFia(nba,nocc,nvirt)
   real(realk),intent(in)    :: calphaFii(nba,nocc,nocc)
   real(realk),intent(inout) :: tai(nvirt,nocc)
   real(realk) :: tmpj,tmpk,EJ,EK
   ! local variables
   integer :: a,b,i,j,k,c,alpha
   real(realk) :: tmp(nvirt,nocc)
  

   !$omp parallel do collapse(2) default(none) private(a,i,j,k,c,alpha,&
   !$omp tmpj,tmpk) shared(nba,nocc,nvirt,calphac,calphav,tmp)
   do i=1,nocc
      do a=1,nvirt
         EJ = 0.0E0_realk
         EK = 0.0E0_realk
         do j=1,nocc
            tmpJ = 0.0e0_realk
            tmpK = 0.0e0_realk
            do alpha=1,nba
               tmpJ = tmpJ + CalphaFia(alpha,i,a)*CalphaFii(alpha,j,j)
               tmpK = tmpK + CalphaFia(alpha,j,a)*CalphaFii(alpha,i,j)
            enddo
            EJ = EJ + tmpJ
            EK = EK + tmpK
         enddo
         tmp(a,i) = 0.625E0_realk*EJ - 0.125E0_realk*EK 
      enddo
   enddo
   !$omp end parallel do
   call daxpy(nocc*nvirt,1.0e0_realk,tmp,1,tai,1)
end subroutine get_Via1c_singles
!
!
subroutine get_via1c_singles_energy(nba,nocc,nvirt,calphaFia,calphaFii,tai,EJK,dopair_occ_in)
   implicit none
   integer,intent(in)        :: nba,nocc,nvirt
   real(realk),intent(in)    :: calphaFia(nba,nocc,nvirt)
   real(realk),intent(in)    :: calphaFii(nba,nocc,nocc)
   real(realk),intent(in) :: tai(nvirt,nocc)
   real(realk),intent(inout) :: EJK
   real(realk) :: tmpj,tmpk,EJ,EK
   ! local variables
   integer :: a,b,i,j,k,c,alpha
   real(realk) :: tmp(nvirt,nocc)
   !Dopair
   logical,intent(in),optional :: dopair_occ_in(nocc,nocc)                                                                              
   logical :: dopair_occ(nocc,nocc) 
   if(present(dopair_occ_in)) then                                                                                                
      dopair_occ = dopair_occ_in                                                                                                  
   else
      dopair_occ = .TRUE.                                       
   endif  

   !$omp parallel do collapse(2) default(none) private(a,i,j,k,c,alpha,&
   !$omp tmpj,tmpk) shared(nba,nocc,nvirt,calphac,calphav,tmp)
   do i=1,nocc
      do a=1,nvirt
         EJ = 0.0E0_realk
         EK = 0.0E0_realk
         do j=1,nocc
            if(dopair_occ(I,J)) then    
               tmpJ = 0.0e0_realk
               tmpK = 0.0e0_realk
               do alpha=1,nba
                  tmpJ = tmpJ + CalphaFia(alpha,i,a)*CalphaFii(alpha,j,j)
                  tmpK = tmpK + CalphaFia(alpha,j,a)*CalphaFii(alpha,i,j)
               enddo
               EJ = EJ + tmpJ
               EK = EK + tmpK
            endif
         enddo
         tmp(a,i) = 0.625E0_realk*EJ - 0.125E0_realk*EK 
      enddo
   enddo
   !$omp end parallel do
   EJK = 0.0E0_realk
   do i=1,nocc
      do a=1,nvirt
         EJK = EJK + 2.0E0_realk*tmp(a,i)*tai(a,i)
      enddo
   enddo
end subroutine get_via1c_singles_energy
!
!
subroutine get_Via2c_singles(nBA,nocc,nvirt,nocv,CalphaCap,CalphaCip,CalphaGip,tai)
   implicit none
   integer,intent(in)        :: nBA,nocc,nvirt,nocv
   real(realk),intent(in)    :: CalphaCap(nBA,nvirt,nocv)
   real(realk),intent(in)    :: CalphaCip(nBA,nocc,nocv)
   real(realk),intent(in)    :: CalphaGip(nBA,nocc,nocv)
   real(realk),intent(inout) :: tai(nvirt,nocc)
   real(realk) :: tmpJ, tmpK, tmpR, EK,EJ
   ! local variables
   integer :: a,b,i,j,p,q,alpha
   real(realk) :: tmp(nvirt,nocc)

   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(a,i,j,p,q,alpha,beta,&
   !$OMP tmpJ,tmpK) SHARED(nBA,nocc,nvirt,nocv,CalphaCap,CalphaCip,tmpR,& 
   !$OMP CalphaGip,tmp) 
   DO i=1,nocc
      DO a=1,nvirt
         EK = 0.0E0_realk
         EJ = 0.0E0_realk
         DO j=1,nocc
            DO p=1,nocv
               DO q=1,nocv
                  tmpJ  = 0.0E0_realk
                  tmpK  = 0.0E0_realk
                  tmpR  = 0.0E0_realk
                  DO alpha=1,nBA
                     tmpR = tmpR + CalphaGip(alpha,i,p)*CalphaGip(alpha,j,q)
                     tmpJ = tmpJ + CalphaCap(alpha,a,p)*CalphaCip(alpha,j,q)
                     tmpK = tmpK + CalphaCip(alpha,j,p)*CalphaCap(alpha,a,q)
                  ENDDO
                  EJ = EJ + tmpJ*tmpR
                  EK = EK + tmpK*tmpR
               ENDDO
            ENDDO
         ENDDO
         tmp(a,i) = -1.0E0_realk*(0.625E0_realk*(EJ) - 0.125E0_realk*(EK)) 
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
   call daxpy(nocc*nvirt,1.0e0_realk,tmp,1,Tai,1)
end subroutine get_Via2c_singles
!
!
subroutine get_Via2c_singles_energy(nBA,nocc,nvirt,nocv,CalphaCap,CalphaCip,CalphaGip,Tai,EJK,dopair_occ_in)
   implicit none
   integer,intent(in)        :: nBA,nocc,nvirt,nocv
   real(realk),intent(in)    :: CalphaCap(nBA,nvirt,nocv)
   real(realk),intent(in)    :: CalphaCip(nBA,nocc,nocv)
   real(realk),intent(in)    :: CalphaGip(nBA,nocc,nocv)
   real(realk),intent(in)    :: Tai(nvirt,nocc)
   real(realk),intent(inout) :: EJK
   real(realk) :: tmpJ, tmpK, tmpR, EK,EJ
   ! local variables
   integer :: a,b,i,j,p,q,alpha
   real(realk) :: tmp(nvirt,nocc)
   !Dopair
   logical,intent(in),optional :: dopair_occ_in(nocc,nocc) 
   logical :: dopair_occ(nocc,nocc) 
   if(present(dopair_occ_in)) then                                                                                                
      dopair_occ = dopair_occ_in                                                                                                  
   else
      dopair_occ = .TRUE.                                                                                                         
   endif  
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(a,i,j,p,q,alpha,beta,&
   !$OMP tmpJ,tmpK) SHARED(nBA,nocc,nvirt,nocv,CalphaCap,CalphaCip,tmpR,& 
   !$OMP CalphaGip,tmp) 
   DO i=1,nocc
      DO a=1,nvirt
         EK = 0.0E0_realk
         EJ = 0.0E0_realk
         DO j=1,nocc
            if(dopair_occ(I,J)) then  
               DO p=1,nocv
                  DO q=1,nocv
                     tmpJ  = 0.0E0_realk
                     tmpK  = 0.0E0_realk
                     tmpR  = 0.0E0_realk
                     DO alpha=1,nBA
                        tmpR = tmpR + CalphaCip(alpha,j,q)*CalphaCap(alpha,a,p)
                        tmpJ = tmpJ + CalphaGip(alpha,i,p)*CalphaGip(alpha,j,q)
                        tmpK = tmpK + CalphaGip(alpha,j,p)*CalphaGip(alpha,i,q)
                     ENDDO
                     EJ = EJ + tmpJ*tmpR
                     EK = EK + tmpK*tmpR
                  ENDDO
               ENDDO
            endif
         ENDDO
         tmp(a,i) = -1.0E0_realk*(0.625E0_realk*(EJ) - 0.125E0_realk*(EK)) 
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
   EJK = 0.0E0_realk
   DO i=1,nocc
      DO a=1,nvirt
         EJK = EJK + 2.0E0_realk*(tmp(a,i)*tai(a,i))
      enddo
   enddo 
end subroutine get_Via2c_singles_energy
!
!
subroutine get_Via3c4c_singles(nBA,nocc,nvirt,ncabs,noccfull,offset,& 
                      & CalphaCap,CalphaCkc,CalphaCmn,CalphaCac,CalphaGmn,CalphaGkc,Tai)
   implicit none
   integer,intent(in)         :: nBA,nocc,nvirt,ncabs,noccfull,offset
   real(realk),intent(in)     :: CalphaCap(nBA,nvirt,noccfull)
   real(realk),intent(in)     :: CalphaCkc(nBA,noccfull,ncabs)

   real(realk),intent(in)     :: CalphaCmn(nBA,noccfull,noccfull)
   real(realk),intent(in)     :: CalphaCac(nBA,nvirt,ncabs)

   real(realk),intent(in)     :: CalphaGmn(nBA,noccfull,noccfull)  
   real(realk),intent(in)     :: CalphaGkc(nBA,noccfull,ncabs) 
    
   real(realk),intent(in)     :: Tai(nvirt,nocc)
   real(realk) :: tmpJ, tmpK, tmpR3, EK3, EJ3, tmpR4, EK4, EJ4
   ! local variables
   integer :: a,b,i,j,m,c,alpha,beta
   real(realk) :: tmp(nvirt,nocc)

   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(a,i,j,m,c,alpha,&
   !$OMP tmpJ,tmpK) SHARED(nBA,nocc,nvirt,ncabs,CalphaCai,CalphaCic,CalphaGii,tmpR,& 
   !$OMP CalphaGic,tmp) 
   DO i=1,nocc
      DO a=1,nvirt
         EJ3 = 0.0E0_realk 
         EK3 = 0.0E0_realk
         EJ4 = 0.0E0_realk 
         EK4 = 0.0E0_realk
         DO j=1,nocc
            DO m=1,noccfull
               DO c=1,ncabs
                  tmpR3  = 0.0E0_realk
                  tmpR4  = 0.0E0_realk
                  tmpJ  = 0.0E0_realk
                  tmpK  = 0.0E0_realk
                  DO alpha=1,nBA
                     tmpR3 = tmpR3 + CalphaCap(alpha,a,m)*CalphaCkc(alpha,j+offset,c)
                     tmpR4 = tmpR4 + CalphaCmn(alpha,j+offset,m)*CalphaCac(alpha,a,c)
                     tmpJ = tmpJ + CalphaGmn(alpha,i+offset,m)*CalphaGkc(alpha,j+offset,c)
                     tmpK = tmpK + CalphaGmn(alpha,j+offset,m)*CalphaGkc(alpha,i+offset,c)
                  ENDDO
                  EJ3 = EJ3 + tmpJ*tmpR3
                  EK3 = EK3 + tmpK*tmpR3

                  EJ4 = EJ4 + tmpK*tmpR4
                  EK4 = EK4 + tmpJ*tmpR4
               ENDDO
            ENDDO
         ENDDO
         tmp(a,i) = -1.0E0_realk*(0.625E0_realk*(EJ3) - 0.125E0_realk*(EK3)) &    
                   &  -1.0E0_realk*(0.625E0_realk*(EJ4) - 0.125E0_realk*(EK4))    
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
   call daxpy(nocc*nvirt,1.0e0_realk,tmp,1,tai,1)
end subroutine get_Via3c4c_singles
!
!
subroutine get_Via3c4c_singles_energy(nBA,nocc,nvirt,ncabs,noccfull,offset,& 
                      & CalphaCap,CalphaCkc,CalphaCmn,CalphaCac,CalphaGmn,CalphaGkc,Tai,EJK3,EJK4,dopair_occ_in)
   implicit none
   integer,intent(in)         :: nBA,nocc,nvirt,ncabs,noccfull,offset
   real(realk),intent(in)     :: CalphaCap(nBA,nvirt,noccfull)
   real(realk),intent(in)     :: CalphaCkc(nBA,noccfull,ncabs)

   real(realk),intent(in)     :: CalphaCmn(nBA,noccfull,noccfull)
   real(realk),intent(in)     :: CalphaCac(nBA,nvirt,ncabs)

   real(realk),intent(in)     :: CalphaGmn(nBA,noccfull,noccfull)  
   real(realk),intent(in)     :: CalphaGkc(nBA,noccfull,ncabs) 

   real(realk),intent(in)     :: Tai(nvirt,nocc) 
    
   real(realk),intent(inout) :: EJK3,EJK4
   real(realk) :: tmpJ, tmpK, tmpR3, EK3, EJ3, tmpR4, EK4, EJ4
   ! local variables
   integer :: a,b,i,j,m,c,alpha,beta
   real(realk) :: tmp3(nvirt,nocc)
   real(realk) :: tmp4(nvirt,nocc)
   !Dopair
   logical,intent(in),optional :: dopair_occ_in(nocc,nocc) 
   logical :: dopair_occ(nocc,nocc) 
   if(present(dopair_occ_in)) then                                                                                                
      dopair_occ = dopair_occ_in                                                                                                  
   else
      dopair_occ = .TRUE.                                                                                                         
   endif         

   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(a,i,j,m,c,alpha,&
   !$OMP tmpJ,tmpK) SHARED(nBA,nocc,nvirt,ncabs,CalphaCai,CalphaCic,CalphaGii,tmpR,& 
   !$OMP CalphaGic,tmp) 
   DO i=1,nocc
      DO a=1,nvirt
         EJ3 = 0.0E0_realk 
         EK3 = 0.0E0_realk
         EJ4 = 0.0E0_realk 
         EK4 = 0.0E0_realk
         DO j=1,nocc
           if(dopair_occ(I,J)) then  
            DO m=1,noccfull
               DO c=1,ncabs
                  tmpJ  = 0.0E0_realk
                  tmpK  = 0.0E0_realk
                  tmpR3  = 0.0E0_realk
                  tmpR4  = 0.0E0_realk
                  DO alpha=1,nBA
                     tmpR3 = tmpR3 + CalphaCap(alpha,a,m)*CalphaCkc(alpha,j+offset,c)
                     tmpR4 = tmpR4 + CalphaCmn(alpha,j+offset,m)*CalphaCac(alpha,a,c)
                     tmpJ = tmpJ + CalphaGmn(alpha,i+offset,m)*CalphaGkc(alpha,j+offset,c)
                     tmpK = tmpK + CalphaGmn(alpha,j+offset,m)*CalphaGkc(alpha,i+offset,c)
                  ENDDO
                  EJ3 = EJ3 + tmpJ*tmpR3
                  EK3 = EK3 + tmpK*tmpR3

                  EJ4 = EJ4 + tmpK*tmpR4
                  EK4 = EK4 + tmpJ*tmpR4
               ENDDO
            ENDDO
           endif
         ENDDO
         tmp3(a,i) = -1.0E0_realk*(0.625E0_realk*(EJ3) - 0.125E0_realk*(EK3))    
         tmp4(a,i) = -1.0E0_realk*(0.625E0_realk*(EJ4) - 0.125E0_realk*(EK4))    
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
   EJK3 = 0.0E0_realk
   EJK4 = 0.0E0_realk
   DO i=1,nocc
      DO a=1,nvirt
         EJK3 = EJK3 + 2.0E0_realk*tmp3(a,i)*tai(a,i)
         EJK4 = EJK4 + 2.0E0_realk*tmp4(a,i)*tai(a,i)
      ENDDO
   ENDDO
   end subroutine get_Via3c4c_singles_energy
   !
   !
   subroutine get_Cijab_doubles(nBA,nocc,nvirt,noccfull,offset,CalphaGka,CalphaDia,taibj)
   implicit none
   integer,intent(in)        :: nBA,nocc,nvirt,noccfull,offset
   real(realk),intent(inout) :: taibj(nvirt,nocc,nvirt,nocc) 
   real(realk),intent(in)    :: CalphaGka(nBA,noccfull,nvirt)
   real(realk),intent(in)    :: CalphaDia(nBA,nocc,nvirt)
   !local variables
   integer :: a,b,i,j,alpha
   real(realk) :: tmpJ1,tmpJ2,tmpK1,tmpK2
   real(realk) :: tmp(nvirt,nocc,nvirt,nocc)

   DO i=1,nocc !nocc
      DO j=1,nocc !nocc
         DO a=1,nvirt !nvirt 
            DO b=1,nvirt !nvirt
               tmpJ1 = 0.0E0_realk
               tmpJ2 = 0.0E0_realk                                                                     
               tmpK1 = 0.0E0_realk
               tmpK2 = 0.0E0_realk                                                                     
               DO alpha = 1,NBA 
                  tmpJ1 = tmpJ1 + CalphaGka(alpha,i+offset,a)*CalphaDia(alpha,j,b) 
                  tmpJ2 = tmpJ2 + CalphaGka(alpha,j+offset,b)*CalphaDia(alpha,i,a)
                  tmpK1 = tmpK1 + CalphaGka(alpha,j+offset,a)*CalphaDia(alpha,i,b)
                  tmpK2 = tmpK2 + CalphaGka(alpha,i+offset,b)*CalphaDia(alpha,j,a)
               ENDDO
               tmp(a,i,b,j) = 3.0E0_realk/8.0E0_realk*(tmpJ1+tmpJ2) &
               & + 1.0E0_realk/8.0E0_realk*(tmpK1+tmpK2)
            ENDDO                                                                                     
         ENDDO                 
      ENDDO                                                                                       
   ENDDO
   call daxpy(nvirt*nocc*nvirt*nocc,1.0e0_realk,tmp,1,taibj,1)

  ! do a=1, nvirt
  !    do i=1, nocc 
  !       do b=1, nvirt 
  !          do j=1, nocc
  !             if(abs(tmp(a,i,b,j))>1E-10) then 
  !                print *, "Caibj(a,i,b,j) ", a, i, b, j, tmp(a,i,b,j)                    
  !             endif
  !          enddo
  !       enddo
  !    enddo
  ! enddo

   end subroutine get_Cijab_doubles
!
!
subroutine get_Cijab_doubles_energy(nBA,nocc,nvirt,noccfull,offset,CalphaGka,CalphaDia,taibj,EJK,dopair_occ_in)
   implicit none
   integer,intent(in)        :: nBA,nocc,nvirt,noccfull,offset
   real(realk),intent(in)    :: taibj(nvirt,nocc,nvirt,nocc) 
   real(realk),intent(in)    :: CalphaGka(nBA,noccfull,nvirt)
   real(realk),intent(in)    :: CalphaDia(nBA,nocc,nvirt)
   real(realk),intent(inout) :: EJK
   !local variables
   integer :: a,b,i,j,alpha
   real(realk) :: tmpJ1,tmpJ2,tmpK1,tmpK2
   real(realk) :: tmp(nvirt,nocc,nvirt,nocc)
   !Dopair
   logical,intent(in),optional :: dopair_occ_in(nocc,nocc)
   logical :: dopair_occ(nocc,nocc)
   if(present(dopair_occ_in)) then                                                                                               
      dopair_occ = dopair_occ_in 
   else
      dopair_occ = .TRUE.                                                                                                  
   endif 
   DO i=1,nocc !nocc
      DO j=1,nocc !nocc
         if(dopair_occ(i,j)) then
            DO a=1,nvirt !nvirt 
               DO b=1,nvirt !nvirt
                  tmpJ1 = 0.0E0_realk
                  tmpJ2 = 0.0E0_realk                                                                     

                  tmpK1 = 0.0E0_realk
                  tmpK2 = 0.0E0_realk                                                                     
                  DO alpha = 1,NBA 
                     tmpJ1 = tmpJ1 + CalphaGka(alpha,i+offset,a)*CalphaDia(alpha,j,b) 
                     tmpJ2 = tmpJ2 + CalphaGka(alpha,j+offset,b)*CalphaDia(alpha,i,a)

                     tmpK1 = tmpK1 + CalphaGka(alpha,j+offset,a)*CalphaDia(alpha,i,b)
                     tmpK2 = tmpK2 + CalphaGka(alpha,i+offset,b)*CalphaDia(alpha,j,a)
                  ENDDO
                  tmp(a,i,b,j) = 0.375E0_realk*(tmpJ1+tmpJ2)+0.125E0_realk*(tmpK1+tmpK2)
               ENDDO                                                                                     
            ENDDO                 
         endif                                                                     
      ENDDO                                                                                       
   ENDDO

   EJK = 0.0E0_realk
   DO i=1,nocc
      DO j=1,nocc
         if(dopair_occ(I,J)) then
         DO a=1,nvirt
            DO b=1,nvirt
               EJK = EJK + (2.0E0_realk*tmp(a,i,b,j) - tmp(a,j,b,i))*taibj(a,i,b,j)
            ENDDO
         ENDDO
         endif
      ENDDO
   ENDDO

   !call daxpy(nvirt*nocc*nvirt*nocc,1.0e0_realk,tmp,1,taibj,1) end subroutine get_Cijab_doubles_energy
!
!
end subroutine get_Cijab_doubles_energy


subroutine get_Uijab_doubles(nBA,nocc,nvirt,ncabs,noccfull,offset,& 
  & CalphaGkc,CalphaGka,CalphaCmn,CalphaCac,CalphaCap,CalphaCkc,taibj)

   implicit none
   integer,intent(in) :: nBA,nocc,nvirt,ncabs,noccfull,offset

   real(realk),intent(in) :: CalphaGkc(nBA,noccfull,ncabs)
   real(realk),intent(in) :: CalphaGka(nBA,noccfull,nvirt)

   real(realk),intent(in) :: CalphaCmn(nBA,noccfull,noccfull)
   real(realk),intent(in) :: CalphaCac(nBA,nvirt,ncabs)

   real(realk),intent(in) :: CalphaCap(nBA,nvirt,noccfull) 
   real(realk),intent(in) :: CalphaCkc(nBA,nocc,ncabs)  

   real(realk) :: tmpJ, tmpK, tmpR
   real(realk) :: tmpR3, tmpR4, EJ,EK,EJ3,EK3,EJ4,EK4

   ! local variables
   integer :: a,b,i,j,c,k,alpha,beta

   real(realk) :: omegaC1(nvirt,nocc,nvirt,nocc)
   real(realk) :: omegaC(nvirt,nocc,nvirt,nocc)
   real(realk) :: omegaD(nvirt,nocc,nvirt,nocc)

   !OmegaC
   real(realk) :: tdr(nocc,ncabs,nocc,nvirt)
   real(realk) :: gdr(nocc,nocc,nvirt,ncabs)

   !OmegaD
   real(realk) :: Ldr(nvirt,nocc,nocc,ncabs)
   real(realk) :: udr(nocc,ncabs,nocc,nvirt)

   real(realk),intent(inout) :: taibj(nvirt,nocc,nvirt,nocc) 
   real(realk) :: tmp(nvirt,nocc,nvirt,nocc)

   !Test matrix tilde_{r}_{jk}^{cb}
   do i=1,nocc
      do c=1, ncabs
         do k=1,noccfull
            do b=1,nvirt
               tmpJ = 0.0E0_realk
               tmpK = 0.0E0_realk
               do alpha=1,nba
                  tmpJ = tmpJ + CalphaGkc(alpha,i+offset,c)*CalphaGka(alpha,k,b)
                  tmpK = tmpK + CalphaGkc(alpha,k,c)*CalphaGka(alpha,i+offset,b)
               enddo
               tdr(i,c,k,b) = 0.375E0_realk*tmpJ + 0.125E0_realk*tmpK
            enddo
         enddo
      enddo
   enddo
  
   !Test matrix g_{ki}^{ac}
   do k=1,noccfull
      do i=1,nocc
         do a=1,nvirt
            do c=1,ncabs
               tmpJ = 0.0E0_realk
               do alpha=1,nba
                  tmpJ = tmpJ + CalphaCmn(alpha,k,i+offset)*CalphaCac(alpha,a,c)
               enddo
               gdr(k,i,a,c) = tmpJ
            enddo
         enddo
      enddo
   enddo

   do a=1,nvirt
      do i=1,nocc
         do b=1,nvirt
            do j=1,nocc
               tmpJ = 0.0E0_realk
               do c=1, ncabs
                  do k=1, noccfull
                     tmpJ = tmpJ + tdr(j,c,k,b)*gdr(k,i,a,c)
                  enddo 
               enddo
               omegaC1(a,i,b,j) = tmpJ
            enddo
         enddo
      enddo
   enddo

   !Omega C
   do i=1,nocc
      do j=1,nocc
         do a=1,nvirt
            do b=1,nvirt
               OmegaC(a,i,b,j) = -0.5_realk*omegaC1(a,i,b,j)-1.0E0_realk*omegaC1(a,j,b,i)
            enddo
         enddo
      enddo
   enddo

   !Test matrix L_{ak}^{ic}
   do a=1,nvirt
      do i=1,nocc
         do c=1,ncabs
            do k=1,noccfull
               tmpJ = 0.0E0_realk
               tmpK = 0.0E0_realk
               do alpha=1,nba
                  tmpJ = tmpJ + CalphaCap(alpha,a,i+offset)*CalphaCkc(alpha,k,c)
                  tmpK = tmpK + CalphaCac(alpha,a,c)*CalphaCmn(alpha,k,i+offset)
               enddo
               Ldr(a,i,k,c) = 2.0E0_realk*tmpJ - 1.0E0_realk*tmpK
            enddo
         enddo
      enddo
   enddo

   !Test matrix u_{kc}^{jb}
   do k=1,noccfull
      do c=1, ncabs
         do j=1,nocc
            do b=1,nvirt
               udr(k,c,j,b)=2.0E0_realk*tdr(k,c,j,b)-1.0E0_realk*tdr(j,c,k,b)
            enddo
         enddo
      enddo
   enddo

   do i=1,nocc
      do j=1,nocc
         do a=1,nvirt
            do b=1,nvirt
               tmpJ = 0.0E0_realk
               do k=1, noccfull
                  do c=1, ncabs
                     tmpJ = tmpJ + udr(k,c,j,b)*Ldr(a,i,k,c)
                  enddo 
               enddo
               omegaD(a,i,b,j) = 0.5E0_realk*tmpJ
            enddo
         enddo
      enddo
   enddo

   do i=1,nocc
      do j=1,nocc
         do a=1,nvirt
            do b=1,nvirt
               tmp(a,i,b,j) = OmegaC(a,i,b,j)+OmegaC(b,j,a,i)+omegaD(a,i,b,j)+omegaD(b,j,a,i)
            enddo
         enddo
      enddo
   enddo
   call daxpy(nvirt*nocc*nvirt*nocc,1.0e0_realk,tmp,1,taibj,1)
end subroutine get_Uijab_doubles
!
!
subroutine get_Uijab_doubles_energy(nBA,nocc,nvirt,ncabs,noccfull,offset,& 
  & CalphaGkc,CalphaGka,CalphaCmn,CalphaCac,CalphaCap,CalphaCkc,taibj,EJK,dopair_occ_in)

   implicit none
   integer,intent(in) :: nBA,nocc,nvirt,ncabs,noccfull,offset

   real(realk),intent(in) :: CalphaGkc(nBA,noccfull,ncabs)
   real(realk),intent(in) :: CalphaGka(nBA,noccfull,nvirt)

   real(realk),intent(in) :: CalphaCmn(nBA,noccfull,noccfull)
   real(realk),intent(in) :: CalphaCac(nBA,nvirt,ncabs)

   real(realk),intent(in) :: CalphaCap(nBA,nvirt,noccfull) 
   real(realk),intent(in) :: CalphaCkc(nBA,noccfull,ncabs)  
   real(realk),intent(inout) :: EJK

   real(realk) :: tmpJ, tmpK, tmpR
   real(realk) :: tmpR3, tmpR4, EJ,EK,EJ3,EK3,EJ4,EK4
   ! local variables
   integer :: a,b,i,j,c,k,alpha,beta

   real(realk) :: omegaC1(nvirt,nocc,nvirt,nocc)
   real(realk) :: omegaC(nvirt,nocc,nvirt,nocc)
   real(realk) :: omegaD(nvirt,nocc,nvirt,nocc)
  
   !OmegaC
   real(realk) :: tdr(nocc,ncabs,nocc,nvirt) !tdr(j,c,k,b)
   real(realk) :: gdr(nocc,nocc,nvirt,ncabs) !gdr(k,i,a,c)

   !OmegaD
   real(realk) :: Ldr(nvirt,nocc,nocc,ncabs) !Ldr(a,i,k,c)
   real(realk) :: udr(nocc,ncabs,nocc,nvirt) !udr(k,c,j,b)

   real(realk),intent(in) :: taibj(nvirt,nocc,nvirt,nocc) 
   real(realk)            :: tmp(nvirt,nocc,nvirt,nocc)

   !Dopair
   logical,intent(in),optional :: dopair_occ_in(nocc,nocc)
   logical :: dopair_occ(nocc,nocc)
   if(present(dopair_occ_in)) then                                                                                               
      dopair_occ = dopair_occ_in 
   else
      dopair_occ = .TRUE.                                                                                                  
   endif 

   !Test matrix tilde_{r}_{jk}^{cb}

   do b=1,nvirt
      do j=1,nocc
         do c=1, ncabs
            do k=1,nocc
               tmpJ = 0.0E0_realk
               tmpK = 0.0E0_realk
               do alpha=1,nba
                  tmpJ = tmpJ + CalphaGkc(alpha,j+offset,c)*CalphaGka(alpha,k+offset,b)
                  tmpK = tmpK + CalphaGkc(alpha,k+offset,c)*CalphaGka(alpha,j+offset,b)
               enddo
               tdr(j,c,k,b) = 0.375E0_realk*tmpJ + 0.125E0_realk*tmpK
            enddo
         enddo
      enddo
   enddo

   !Test matrix g_{ki}^{ac}
   do c=1,ncabs
      do a=1,nvirt
         do i=1,nocc
            do k=1,nocc
               tmpJ = 0.0E0_realk
               do alpha=1,nba
                  tmpJ = tmpJ + CalphaCmn(alpha,k+offset,i+offset)*CalphaCac(alpha,a,c)
               enddo
               gdr(k,i,a,c) = tmpJ
            enddo
         enddo
      enddo
   enddo

   do j=1,nocc
      do b=1,nvirt
         do i=1,nocc
            do a=1,nvirt
               tmpJ = 0.0E0_realk
               do c=1, ncabs
                  do k=1, nocc
                     tmpJ = tmpJ + tdr(j,c,k,b)*gdr(k,i,a,c)
                  enddo 
               enddo
               omegaC1(a,i,b,j) = tmpJ
            enddo
         enddo
      enddo
   enddo
  
   !Omega C
   do j=1,nocc
      do b=1,nvirt
         do i=1,nocc
            do a=1,nvirt
               OmegaC(a,i,b,j) = -0.5_realk*omegaC1(a,i,b,j)-1.0E0_realk*omegaC1(a,j,b,i)
            enddo
         enddo
      enddo
   enddo

   !Test matrix L_{ak}^{ic}
   do i=1,nocc
      do k=1,nocc
         do c=1,ncabs
            do a=1,nvirt
               tmpJ = 0.0E0_realk
               tmpK = 0.0E0_realk
               do alpha=1,nba
                  tmpJ = tmpJ + CalphaCap(alpha,a,i+offset)*CalphaCkc(alpha,k+offset,c)
                  tmpK = tmpK + CalphaCac(alpha,a,c)*CalphaCmn(alpha,k+offset,i+offset)
               enddo
               Ldr(a,i,k,c) = 2.0E0_realk*tmpJ - 1.0E0_realk*tmpK
            enddo
         enddo
      enddo
   enddo

   !Test matrix u_{kc}^{jb}
   do b=1,nvirt
      do j=1,nocc
         do c=1, ncabs
            do k=1,nocc
               udr(k,c,j,b) = 2.0E0_realk*tdr(k,c,j,b) - 1.0E0_realk*tdr(j,c,k,b)
            enddo
         enddo
      enddo
   enddo

   do j=1,nocc
      do b=1,nvirt
         do i=1,nocc
            do a=1,nvirt
                  tmpJ = 0.0E0_realk
                  do c=1, ncabs
                     do k=1, nocc
                        tmpJ = tmpJ + udr(k,c,j,b)*Ldr(a,i,k,c)
                     enddo 
                  enddo
                  omegaD(a,i,b,j) = 0.5E0_realk*tmpJ
               enddo
            enddo
      enddo
   enddo

   do j=1,nocc
      do b=1,nvirt
         do i=1,nocc
            do a=1,nvirt
               tmp(a,i,b,j) = OmegaC(a,i,b,j)+OmegaC(b,j,a,i)+omegaD(a,i,b,j)+omegaD(b,j,a,i)
            enddo
         enddo
      enddo
   enddo

   EJK = 0.0E0_realk
   DO i=1,nocc
      DO j=1,nocc
         if(dopair_occ(I,J)) then
         DO a=1,nvirt
            DO b=1,nvirt
               EJK = EJK + (2.0E0_realk*tmp(a,i,b,j) - tmp(a,j,b,i))*taibj(a,i,b,j)
            ENDDO
         ENDDO
         endif
      ENDDO
   ENDDO
end subroutine get_Uijab_doubles_energy
!
!
subroutine redist_ri_to_tensor(RI,T)
implicit none
real(realk),intent(in)     :: RI(:,:,:) 
type(tensor),intent(inout) :: T
!local variables
real(realk),pointer :: spchunck(:)
integer :: nlti_nBA,bs,os,vs,i,a,b,j,nv,no,nBA_i, nBA_mod,nAux,nBA
integer :: nt_in_idx(3)
integer :: felsRI(3), mtidxRI(3), felsT(3), mtidxT(3)
integer :: ctidxri

#ifdef VAR_MPI

nAux = tensor_get_dims_idx(T,1)
no   = tensor_get_dims_idx(T,2)
nv   = tensor_get_dims_idx(T,3)

  bs = tensor_get_tdim_idx(T,1)
  os = tensor_get_tdim_idx(T,2)
  vs = tensor_get_tdim_idx(T,3)

 nBA = nAux/infpar%lg_nodtot
nBA_mod = mod(nAux,infpar%lg_nodtot)

nt_in_idx(1) = 1
nt_in_idx(2) = no/os
nt_in_idx(3) = nv/vs

if (mod(no,os) > 0) then
nt_in_idx(2) = nt_in_idx(2) + 1
endif

if (mod(nv,vs) > 0) then
nt_in_idx(3) = nt_in_idx(3) + 1
endif

!Thomas distribution
if(nBA_mod > 0 .AND. infpar%lg_mynum == infpar%master)then
   nBA = nBA + nBA_mod
   nt_in_idx(1) = nt_in_idx(1) + 1
endif

call mem_alloc(spchunck,bs*os*vs) 

   !The second tile on master is the last chunck e.g if nAux = 32 and nnods = 3, then we get 
   ! chuncks: 10 10 10  2, which are distributed
   ! on nodes: 0  1  2  0 
   ! nBAs:    12 10 10  
   ! ----------------------- Global
   !   bs:    10 10 10 
   !felsRI:    1  1  1 11
   !felsT:     1 11 21 31  
   !------------------------

do i=1,no,os
   do a=1,nv,vs

      ! RI Distribution
      ! Local Addressing in Fortran RI Array
      felsRI  = [1,i,a]
      mtidxRI = [(felsRI(1)-1)/bs+1,(felsRI(2)-1)/os+1,(felsRI(3)-1)/vs+1]
      ctidxRI = get_cidx(mtidxRI,nt_in_idx,3)

      ! Tensor distribution PE thesis Eqs (3.5) and (3.6)
      ! Global Tensor Adressing (Difference first dim is Naux in Tensor while its NBA in RI)
      felsT  = [1+infpar%lg_mynum*bs,i,a]
      mtidxT = [(felsT(1)-1)/bs+1,(felsT(2)-1)/os+1,(felsT(3)-1)/vs+1]

      ! Extract chuncks from fort RI array and put in to global Tensor T 
      call tile_from_fort(1.0E0_realk,RI,[nBA,no,nv],3,0.0E0_realk,spchunck,ctidxRI,[bs,os,vs],[1,2,3])
      call tensor_put_tile(T,mtidxT,spchunck)

   enddo
enddo

if(nBA_mod > 0 .AND. infpar%lg_mynum == infpar%master)then

   !FIX THIS
   do i=1,no,os
      do a=1,nv,vs
      ! RI Distribution
      ! Local Addressing in Fortran RI Array
      felsRI  = [bs+1,i,a]
      mtidxRI = [(felsRI(1)-1)/bs+1,(felsRI(2)-1)/os+1,(felsRI(3)-1)/vs+1]
      ctidxRI = get_cidx(mtidxRI,nt_in_idx,3)

      ! Tensor distribution PE thesis Eqs (3.5) and (3.6)
      ! Global Tensor Adressing (Difference first dim is Naux in Tensor while its NBA in RI)
      felsT  = [1+infpar%lg_nodtot*bs,i,a]
      mtidxT = [(felsT(1)-1)/bs+1,(felsT(2)-1)/os+1,(felsT(3)-1)/vs+1]
      
      ! Extract chuncks from fort RI array and put in to global Tensor T 
      call tile_from_fort(1.0E0_realk,RI,[nBA,no,nv],3,0.0E0_realk,spchunck,ctidxRI,[bs,os,vs],[1,2,3])
      call tensor_put_tile(T,mtidxT,spchunck)

      enddo
   enddo
endif

call mem_dealloc(spchunck)
!This is neccessary for the syncronization, to make sure all the nodes are done before exiting subroutine
call lsmpi_barrier(infpar%lg_comm)

#else
call lsquit("Error in redist_RI_to_tensor",-1)
#endif

end subroutine redist_RI_to_tensor

end module dec_ccsdf12_routines_module


subroutine mpi_communicate_get_f12_singles_and_doubles_slave()
#ifdef VAR_MPI   
   use infpar_module
   use lsmpi_type
#endif
   use precision
   use dec_typedef_module
   !use memory_handling
   use lsparameters
   use tensor_interface_module, only : tensor
   use dec_ccsdf12_routines_module, only : get_f12_singles_and_doubles
   ! *********************************************
   !   DEC DEPENDENCIES (within deccc directory) 
   ! *********************************************
#ifdef VAR_MPI
   use decmpi_module !, only: mpi_communicate_mp2_int_and_amp
#endif
   implicit none

  !> Atomic fragment to be determined (Single or Pair fragment)
   type(decfrag) :: MyFragment
    type(tensor) :: RHS2
    type(tensor) :: RHS1

#ifdef VAR_MPI
   call mpi_communicate_get_f12_singles_and_doubles(RHS1,RHS2,MyFragment)
   call get_f12_singles_and_doubles(RHS1,RHS2,MyFragment)
#endif

end subroutine mpi_communicate_get_f12_singles_and_doubles_slave


