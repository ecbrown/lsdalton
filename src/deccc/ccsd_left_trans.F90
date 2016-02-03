!> @file

!> Subroutines related to the construction of the CCSD residual
!> of the left transformation using tensor framework
!> \author Dmytro Bykov and Dmitry Lyakh 
!> \date   OCT 2015

module ccsd_left_trans

  ! ================= Declarations / Specifications =================
  use fundamental
  use precision
  use tensor_interface_module
  use dec_typedef_module
  use typedeftype
  use screen_mod
  use iso_c_binding,only:c_ptr
  use lstiming!, only: lstimer
  use cc_tools_module
  use background_buffer_module
  use ccintegrals
  use reorder_frontend_module
  use BUILDAOBATCH
  use IchorErimoduleHost
  use decmpi_module
  use dec_fragment_utils
  use IntegralInterfaceDEC
  use memory_handling

#ifdef VAR_MPI
  use infpar_module
  use lsmpi_type
  use lsmpi_module
  use lsmpi_param
  use lsmpi_Buffer
  use lsmpi_ReductionMod
#endif
  ! ========================= Implementation ========================
  public :: get_ccsd_multipliers_parallel
  private

  contains

  !> ----------------------------------------------------------------
  !> \brief Calculate contributions to the left transformation 
  !>        residual
  !> ON INPUT
  !>            t1, t2          - converged CCSD amplitudes
  !>            m1, m2          - guess for Lagrange multipliers
  !> ON OUTPUT
  !>            rho1,rho2       - residuals 
  !> \author Dmytro Bykov
  !> \start date   OCT 2015
  !> ----------------------------------------------------------------
  subroutine get_ccsd_multipliers_parallel&
                                      &(rho1,rho2,&    !residuals 
                                      & m1,m2,t1,t2,&  !amps and mults
                                      & fo,&
                                      & xo,yo,xv,yv,&  !transform matricies
                                      & no,nv,nb,&     !number of occ, virt, basis
                                      & iter,&
                                      & MyLsItem)

    implicit none
 
    !INPUT declarations
    !******************
    !type(decfrag), intent(inout)  :: MyFragment
    type(tensor),intent(inout)    :: m1,m2
    type(tensor),intent(inout)    :: t1,t2
    !type(tensor),intent(in)    :: xo,yo,xv,yv
    type(tensor),intent(inout)    :: xo,yo,xv,yv
    type(tensor),intent(inout)    :: fo
    integer,intent(in)            :: no,nv,nb
    type(lsitem),intent(inout)    :: MyLsItem
    integer,intent(in)            :: iter 

    !OUTPUT
    !******
    type(tensor),intent(inout)    :: rho1,rho2
 
    !LOCAL INTERMEDIATES
    !*******************
    type(tensor)                  :: tmp1
    type(tensor)                  :: integral
    type(mpi_realk)               :: w1
    integer(kind=ls_mpik)         :: lg_me, mode
    character                     :: intspec(5)
    integer(kind=ls_mpik)         :: me,nnod
 
    !Service variables
    integer                       :: i,j,a,os,vs
    integer                       :: ABatched,BBatched
    integer                       :: blocklen
    logical                       :: master,local,bg
 
    !INITIALIZE LOCAL INTERMEDIATES
    !******************************
    intspec = ['R','R','R','R','C']
    local   = .true.

#ifdef VAR_MPI
    local = infpar%lg_nodtot==1
#endif

    !DEBUG DEBUG DEBUG
    if(master.and.DECinfo%print_small_calc)then
    write(DECinfo%output,*) 'Safely arrived at get_ccsd_multipliers_parallel'
    endif
    !DEBUG DEBUG DEBUG

    !GET SLAVES
#ifdef VAR_MPI
    me   = infpar%lg_mynum
    nnod = infpar%lg_nodtot
    mode = MPI_MODE_NOCHECK
    if(.not.local.and.me == infpar%master)then
      call get_slaves_ccsd_multipliers_parallel(rho1,rho2,tmp1,integral,&
                                           &t1,t2,m1,m2,&
                                           &xo,yo,xv,yv,&
                                           &fo,iter)
    endif 
    print *,"TEST rho1",associated(rho1%access_type)
    rho1%access_type       = AT_ALL_ACCESS
    print *,"TEST rho2",associated(rho2%access_type)
    rho2%access_type       = AT_ALL_ACCESS
    !print *,"TEST tmp1",associated(tmp1%access_type)
    !tmp1%access_type       = AT_ALL_ACCESS
    !print *,"TEST rho2",associated(rho2%access_type)
    !integral%access_type   = AT_ALL_ACCESS
    t1%access_type         = AT_ALL_ACCESS
    t2%access_type         = AT_ALL_ACCESS
    m1%access_type         = AT_ALL_ACCESS
    m2%access_type         = AT_ALL_ACCESS
    xo%access_type         = AT_ALL_ACCESS
    yo%access_type         = AT_ALL_ACCESS
    xv%access_type         = AT_ALL_ACCESS
    yv%access_type         = AT_ALL_ACCESS
    fo%access_type         = AT_ALL_ACCESS
    if(.not.local) call tensor_lock_local_wins(rho2,'e',mode)
#endif

    !********************************
    !Do the contructions in batches
    !******************************** 

    !Here loop over two batched virtual indices must be started
    !DEBUG - so far:  
    blocklen = nb
 
    !start loop over 2 batced MO virtual indecies 
    do ABatched = 1, nb, blocklen
      do BBatched = 1, nb, blocklen

        !Calculate 4 batched MO integrals
        !******************************** 
        bg = mem_is_background_buf_init()
        !call tensor_ainit(integral, [no,nv,no,nv], 4, local=local, atype='TDAR', tdims=[os,vs,os,vs], bg=bg )
        !call tensor_zero(integral)
        !call get_4_batched_mo_int_par_debug(integral,xo,xv,yo,yv,MyLsItem,intspec,local)

        !DEBUG DEBUG DEBUG
        if(master.and.DECinfo%print_small_calc)then
        write(DECinfo%output,*) 'Before get_4_batched_mo_int_par'
        endif
        !DEBUG DEBUG DEBUG

        call get_4_batched_mo_int_par(integral,xo,xv,yo,yv,MyLsItem,intspec,local)

        !DEBUG DEBUG DEBUG
        if(master.and.DECinfo%print_small_calc)then
        write(DECinfo%output,*) 'After get_4_batched_mo_int_par'
        endif
        !DEBUG DEBUG DEBUG
      
        !Calculate the intermediates
        !******************************** 
        !call tensor_contract(R2,'R2(abij)+=m2(cdij)g(cadb)*1/2',m2,integral,alpha=0.5E0_realk,force_sync=.true.)
        !call tensor_contract(R2,'R2(baji)+=m2(cdij)g(cadb)*1/2',m2,integral,alpha=0.5E0_realk,force_sync=.true.) 


      enddo 
    enddo

#ifdef VAR_MPI
    if(.not.local) call tensor_unlock_local_wins(rho2)
    rho1%access_type       = AT_MASTER_ACCESS
    rho2%access_type       = AT_MASTER_ACCESS
    tmp1%access_type       = AT_MASTER_ACCESS
    integral%access_type   = AT_MASTER_ACCESS
    t1%access_type         = AT_MASTER_ACCESS
    t2%access_type         = AT_MASTER_ACCESS
    m1%access_type         = AT_MASTER_ACCESS
    m2%access_type         = AT_MASTER_ACCESS
    xo%access_type         = AT_MASTER_ACCESS
    yo%access_type         = AT_MASTER_ACCESS
    xv%access_type         = AT_MASTER_ACCESS
    yv%access_type         = AT_MASTER_ACCESS
    fo%access_type         = AT_MASTER_ACCESS
#endif

  end subroutine get_ccsd_multipliers_parallel
 
  !> ----------------------------------------------------------------
  !> \brief Construct the 4 index batched MO integrals 
  !> ON INPUT
  !>            trafo1-trafo4   - transformation matricies
  !>            mylsitem        - integral specs
  !>            m1, m2          - 
  !>            m1, m2          - 
  !> ON OUTPUT
  !>            integral        - 4-index-batched integrals 
  !> \author Dmytro Bykov and Patrick Ettenhuber 
  !> \start date   JAN 2016
  !> ----------------------------------------------------------------
  subroutine get_4_batched_mo_int_par(integral,trafo1,trafo2,trafo3,trafo4,mylsitem,INTSPEC,local)

    implicit none

    !INPUT declarations
    !******************
    type(tensor), intent(in)     :: trafo1,trafo2,trafo3,trafo4
    !type(tensor), intent(inout)  :: trafo1,trafo2,trafo3,trafo4
    type(lsitem), intent(inout)  :: mylsitem
    character,    intent(inout)  :: INTSPEC(5)
    logical,      intent(in)     :: local
    
    !OUTPUT
    !******
    type(tensor), intent(inout)  :: integral

    !LOCAL INTERMEDIATES
    !*******************
    !Integral stuff
    logical :: save_cs_screen, save_ps_screen
    integer :: alphaB,gammaB,dimAlpha,dimGamma
    integer :: MinAObatch
    integer :: idx,nb,n1,n2,n3,n4
    integer :: fa,fg,la,lg,i,k,myload,nba,nbg,biA,biG,bsA,bsG
    logical :: doscreen
    type(DecAObatchinfo),pointer :: AOGammabatchinfo(:)
    type(DecAObatchinfo),pointer :: AOAlphabatchinfo(:)
    integer :: iAO,nAObatches,AOGammaStart,AOGammaEnd,AOAlphaStart,AOAlphaEnd,iprint
    logical :: MoTrans, NoSymmetry,SameMol
    type(batchtoorb), pointer :: batch2orbAlpha(:)
    type(batchtoorb), pointer :: batch2orbGamma(:)
    integer, pointer :: orb2batchAlpha(:), batchsizeAlpha(:), batchindexAlpha(:)
    integer, pointer :: orb2batchGamma(:), batchsizeGamma(:), batchindexGamma(:)
    logical :: fullRHS
    integer :: MaxAllowedDimAlpha,MaxActualDimAlpha,nbatchesAlpha
    integer :: MaxAllowedDimGamma,MaxActualDimGamma,nbatchesGamma
    real(realk), pointer :: w1(:),w2(:)
    real(realk) :: MemFree,nrm, MemToUse
    integer(kind=long) :: maxsize
    logical :: master
    integer(kind=ls_mpik) :: me, nnod
    integer               :: lenI2, modeBidx(2), modeBdim(2), el,jobidx,pos, bidx, bpos
    integer, pointer      :: jobdist(:)
    type(c_ptr)           :: jobdistc
    integer(kind=ls_mpik) :: jobdistw
    integer(kind=long) :: w1size, w2size
    logical :: use_bg_buf, mem_saving
    integer :: nbuffs

    integer :: ndimA,  ndimB,  ndimC,  ndimD
    integer :: ndimAs, ndimBs, ndimCs, ndimDs
    integer :: startA, startB, startC, startD
    integer :: dims(4), tdim(4), starts(4), order4(4), buf_done, buf_sent, tilenr
    integer(kind=8) :: nbu
    integer(kind=ls_mpik),pointer :: req(:)
#ifdef VAR_MPI
    integer(kind=ls_mpik), parameter :: mode = MPI_MODE_NOCHECK
#endif
    integer :: blocklen
    !integer :: NewAlpha, NewBeta, NewGamma, NewDelta
    integer :: AlphaBatched, BetaBatched
    integer :: GammaBatched, DeltaBatched
    integer :: BatchdimAlpha, BatchdimBeta, BatchdimGamma, BatchdimDelta

    !INITIALIZATIONS
    !***************
    master        = .true.
    me            = 0
    nnod          = 1
#ifdef VAR_MPI
    master        = (infpar%lg_mynum == infpar%master)
    me            = infpar%lg_mynum
    nnod          = infpar%lg_nodtot
#endif

    if(.not.local)then
       nbuffs         = integral%ntpm(4)
    else
       nbuffs         = 2
    endif

    !initialize the batch dimensions
    !DEBUG DEBUG DEBUG
    !so far just without any batching
    nb = trafo1%dims(1)
    n1 = trafo1%dims(2)
    n2 = trafo2%dims(2)
    n3 = trafo3%dims(2)
    n4 = trafo4%dims(2)
    !DEBUG DEBUG DEBUG

    IF(DECinfo%useIchor)THEN
       iprint     = 0       !print level for Ichor Integral code
       MoTrans    = .FALSE. !Do not transform to MO basis! 
       NoSymmetry = .FALSE. !Use Permutational Symmetry! 
       SameMol    = .TRUE.  !Same molecule on all centers of the 4 center 2 electron integral
       !Determine the full number of AO batches - not to be confused with the batches of AOs
       !Required by the MAIN_ICHORERI_DRIVER unless all four dimensions are batched 
       iAO = 1
       call determine_Ichor_nAObatches(mylsitem%setting,iAO,'R',nAObatches,DECinfo%output)
       nullify(AOGammabatchinfo)
       nullify(AOalphabatchinfo)    
    ELSE
       doscreen = MyLsItem%setting%scheme%cs_screen.OR.MyLsItem%setting%scheme%ps_screen
       nullify(orb2batchAlpha)
       !nullify(batchdimAlpha)
       nullify(batchsizeAlpha)
       nullify(batch2orbAlpha)
       nullify(batchindexAlpha)
       nullify(orb2batchGamma)
       !nullify(batchdimGamma)
       nullify(batchsizeGamma)
       nullify(batch2orbGamma)
       nullify(batchindexGamma)
    ENDIF
#ifdef VAR_MPI
    if(master)then
       print *,"IMPLEMENT YOUR OWN GET_SLAVES_HERE routine"
    endif
#endif
    !==================================================
    !                  Batch construction             !
    !==================================================

    use_bg_buf = mem_is_background_buf_init()
    if(use_bg_buf)then
       nbu = mem_get_bg_buf_free()
#ifdef VAR_MPI
       call lsmpi_reduce_min(nbu,infpar%master,infpar%lg_comm)
#endif
    else
       nbu = 0
    endif
    
    ! Get free memory and determine maximum batch sizes
    ! -------------------------------------------------
    if(master)then

       IF(DECinfo%useIchor)THEN
          !Determine the minimum allowed AObatch size MinAObatch
          !In case of pure Helium atoms in cc-pVDZ ((4s,1p) -> [2s,1p]) MinAObatch = 3 (Px,Py,Pz)
          !In case of pure Carbon atoms in cc-pVDZ ((9s,4p,1d) -> [3s,2p,1d]) MinAObatch = 6 (the 2*(Px,Py,Pz))
          !In case of pure Carbon atoms in 6-31G   ((10s,4p) -> [3s,2p]) MinAObatch = 3 (Px,Py,Pz) 
          !'R'  !Specifies that it is the Regular AO basis that should be batched
          iAO = 4 !the center that the batching should occur on (they are all the same in this case)  
          call determine_MinimumAllowedAObatchSize(MyLsItem%setting,iAO,'R',MinAObatch)
       ELSE
          call determine_maxBatchOrbitalsize(DECinfo%output,MyLsItem%setting,MinAObatch,'R')
       ENDIF

       call get_currently_available_memory(MemFree)
       
       print *,"Implement your own memory estimation here if necessary"
    endif

    if(.not.local)then
       integral%access_type = AT_ALL_ACCESS
       trafo1%access_type   = AT_ALL_ACCESS
       trafo2%access_type   = AT_ALL_ACCESS
       trafo3%access_type   = AT_ALL_ACCESS
       trafo4%access_type   = AT_ALL_ACCESS
#ifdef VAR_MPI
       call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
       call ls_mpi_buffer(nbuffs,infpar%master)
       call ls_mpi_buffer(INTSPEC,5,infpar%master)
       call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
#endif
    endif

    !DEBUG
    !full basis dim so far
    MaxActualDimAlpha = nb
    MaxActualDimGamma = nb
    save_cs_screen = mylsitem%setting%SCHEME%CS_SCREEN
    save_ps_screen = mylsitem%setting%SCHEME%PS_SCREEN
    !DEBUG DEBUG DEBUG
    !strange way saying doscreen = false?
    mylsitem%setting%SCHEME%CS_SCREEN = .FALSE.
    mylsitem%setting%SCHEME%PS_SCREEN = .FALSE.
    doscreen = mylsitem%setting%SCHEME%CS_SCREEN.OR.mylsitem%setting%SCHEME%PS_SCREEN

    w1size = nb**4
    w2size = nb**4

    maxsize = w1size + w2size
    
    if(master)then
       print *,"INFO(get_lhtr_test): Getting Alpha:",MaxActualDimGamma," Gamma:",MaxActualDimGamma
       print *,"INFO(get_lhtr_test): with elements:",maxsize,"in buffer",nbu
    endif

    if( use_bg_buf ) then
       if(maxsize > nbu) then
          print *, "Warning(get_lhtr_test):  This should not happen, if the memory counting is correct&
             &, Node:",me," requests ",maxsize," in buffer ",nbu
          !call mem_change_background_alloc(maxsize*8_long)
       endif

       call mem_pseudo_alloc( w1, w1size )
       call mem_pseudo_alloc( w2, w2size )
    else
       call mem_alloc( w1, w1size )
       call mem_alloc( w2, w2size )
    endif

    !First touch
    w1(1) = 0.0E0_realk
    w2(1) = 0.0E0_realk
    
    do i=1,w1size
      w1(i)=0.0E0_realk
    enddo

    !DEBUG DEBUG DEBUG
    nbatchesAlpha = 1
    nbatchesGamma = 1
    !DEBUG DEBUG DEBUG
    !ALL nodes go through the loops together
    lenI2 = nbatchesAlpha*nbatchesGamma
    call mem_alloc(jobdist,lenI2)
    myload   = 0
    jobdist  = me

    call mem_alloc(jobdist,nbatchesAlpha*nbatchesGamma)
    jobdist = 0

    myload = 0
    fullRHS = nbatchesGamma.EQ.1.AND.nbatchesAlpha.EQ.1

    gammaB   = 0
    alphaB   = 0
    modeBdim = [nbatchesAlpha,nbatchesGamma]
    jobidx   = 0
    buf_sent = 0
    buf_done = 0

    !DEBUG DEBUG DEBUG
    !only one go through the integral loop 
    !must be changed accordingly to avail memory
    blocklen = nb
    !DEBUG DEBUG DEBUG

    !DEBUG 
    !So far just the size of a basis
    ndimA = nb
    ndimB = nb
    ndimC = nb
    ndimD = nb

    do AlphaBatched = 1, nb, blocklen
       do BetaBatched = 1, nb, blocklen


       !if(DECinfo%PL>2)then
       !      write (*, '("Rank",I3," starting job (",I3,"/",I3,",",I3,"/",I3,")")') &
       !         & me,alphaB,nbatchesAlpha,gammaB,nbatchesGamma
       !endif

       !call time_start_phase(PHASE_WORK, twall = time_int1 )

       !start loop over 2 batced AO indecies 
       do GammaBatched = 1, nb, blocklen
          do DeltaBatched = 1, nb, blocklen

             BatchDimAlpha  = blocklen
             BatchDimBeta   = blocklen
             BatchDimGamma  = blocklen
             BatchDimDelta  = blocklen

             !DEBUG 
             !must be changed to proper starting values
             startA = AlphaBatched
             startB = BetaBatched
             startC = GammaBatched
             startD = DeltaBatched

             call II_GET_ERI_INTEGRALBLOCK_INQUIRE(DECinfo%output,DECinfo%output,Mylsitem%setting,&
                & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
                & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC)

             call II_GET_ERI_INTEGRALBLOCK(DECinfo%output,DECinfo%output,Mylsitem%setting,&
                  & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
                  & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC,w1,w2,&
                  & DECinfo%IntegralThreshold,DECinfo%useIchor)

             call print_norm(w1,nb**4*i8,"Test norm:")
             !call dgemm
          enddo
       enddo

       enddo
    enddo

    print *,"TEST DONE"
    stop 737

    ! Free integral stuff
    ! *******************
    mylsitem%setting%SCHEME%CS_SCREEN = save_cs_screen
    mylsitem%setting%SCHEME%PS_SCREEN = save_ps_screen

    if( use_bg_buf )then
       call mem_pseudo_dealloc( w2 )
       call mem_pseudo_dealloc( w1 )
    else
       call mem_dealloc( w2 )
       call mem_dealloc( w1 )
    endif

    call mem_dealloc(jobdist)

    if(.not.local)then
       integral%access_type = AT_MASTER_ACCESS
       trafo1%access_type = AT_MASTER_ACCESS
       trafo2%access_type = AT_MASTER_ACCESS
       trafo3%access_type = AT_MASTER_ACCESS
       trafo4%access_type = AT_MASTER_ACCESS
    endif

  end subroutine get_4_batched_mo_int_par

  !> ----------------------------------------------------------------
  !> \brief Service function to calculte MO integrals batched in all 
  !>        four indices 
  !> ON INPUT
  !>            trafo1-4        - transformation matrices 
  !>            mylsitem        - 
  !>            INTSPEC         -
  !>            local           -
  !> ON OUTPUT
  !>            integral        - MO integrals batched 
  !> \author Dmytro Bykov
  !> \date   DEC 2015
  !> ----------------------------------------------------------------
  subroutine get_4_batched_mo_int_par_debug(integral,&
                                      &trafo1,trafo2,trafo3,trafo4,&
                                      &mylsitem,&
                                      &INTSPEC,&
                                      &local)
                                     
 
    implicit none
 
    !INPUT
    !*******************
    type(tensor),intent(inout)  :: trafo1,trafo2,trafo3,trafo4
    type(lsitem), intent(inout) :: mylsitem
    character, intent(inout)    :: INTSPEC(5)
    logical, intent(in)         :: local
    logical                     :: collective
    
    !OUTPUT
    !*******************
    type(tensor),intent(inout)  :: integral
 
 !   !LOCAL INTERMEDIATES
 !   !*******************
 !   !Integral stuff
 !   logical :: save_cs_screen, save_ps_screen
 !
 !   integer :: alphaB, betaB,dimAlpha,dimBeta
 !   integer :: deltaB,gammaB,dimDelta,dimGamma
 !   integer :: GammaStart, GammaEnd, AlphaStart, AlphaEnd
 !   integer :: DeltaStart, DeltaEnd,  BetaStart, BetaEnd
 !
 !   integer :: dim1,dim2,dim3,MinAObatch
 !
 !   integer :: iorb,nthreads
 !   integer :: idx,nb,n1,n2,n3,n4,fa,fg,la,lg,i,j,k,myload,nba,nbg,biA,biG,bsA,bsG
 !   logical :: FoundInMem,doscreen
 !   type(DecAObatchinfo),pointer :: AOGammabatchinfo(:)
 !   type(DecAObatchinfo),pointer :: AOAlphabatchinfo(:)
 !   integer :: iAO,nAObatches,AOGammaStart,AOGammaEnd,AOAlphaStart,AOAlphaEnd,iprint
 !   logical :: MoTrans, NoSymmetry,SameMol
 !   type(batchtoorb), pointer :: batch2orbAlpha(:)
 !   type(batchtoorb), pointer :: batch2orbGamma(:)
 !   Character(80)        :: FilenameCS,FilenamePS
 !   Character(80),pointer:: BatchfilenamesCS(:,:)
 !   Character(80),pointer:: BatchfilenamesPS(:,:)
 !   integer, pointer :: orb2batchAlpha(:), batchsizeAlpha(:), batchindexAlpha(:)
 !   integer, pointer :: orb2batchGamma(:), batchsizeGamma(:), batchindexGamma(:)
 !   TYPE(DECscreenITEM)  :: DecScreen
 !   integer, pointer :: batchdimAlpha(:),batchdimGamma(:)
 !   logical :: fullRHS
 !
 !   integer :: MaxAllowedDimAlpha,MaxActualDimAlpha,nbatchesAlpha
 !   integer :: MaxAllowedDimBeta ,MaxActualDimBeta ,nbatchesBeta
 !   integer :: MaxAllowedDimGamma,MaxActualDimGamma,nbatchesGamma
 !   integer :: MaxAllowedDimDelta,MaxActualDimDelta,nbatchesDelta
 !
 !   real(realk), pointer :: w1(:),w2(:)
 !   real(realk) :: MemFree,nrm, MemToUse
 !   integer(kind=long) :: maxsize, addsize
 !   logical :: master
 !   integer(kind=ls_mpik) :: me, nnod
 !   integer               :: lenI2, modeBidx(2), modeBdim(2), el,jobidx,pos, bidx, bpos
 !   integer, pointer      :: jobdist(:)
 !   type(c_ptr)           :: jobdistc
 !   integer(kind=ls_mpik) :: jobdistw
 !   real(realk), pointer :: work(:)
 !   integer(kind=long) :: w1size, w2size
 !   real(realk), parameter :: fraction_of = 0.8E0_realk
 !   logical :: dynamic_load,completely_distributed, use_bg_buf, mem_saving
 !   integer :: nbuffs
 !   type(tensor) :: Cint, int1, int2, int3, t1_par, t2_par, t3_fa, t4_fg
 !   integer :: ndimA,  ndimB,  ndimC,  ndimD
 !   integer :: ndimAs, ndimBs, ndimCs, ndimDs
 !   integer :: startA, startB, startC, startD
 !   integer :: dims(4), tdim(4), starts(4), order4(4), buf_done, buf_sent, tilenr
 !   integer :: bs,as,gs,n1s,n2s,n3s,n4s, inc,b,e,m,n,t1,t2,t3,t4, scheme
 !   real(realk), pointer :: one(:),two(:),thr(:)
 !   integer              :: onen,  twon,  thrn
 !   integer(kind=8) :: nbu
 !   real(realk) :: tot_intloop,         tot_intloop_min,     tot_intloop_max
 !   real(realk) :: time_t4fg_tot_max,   time_t4fg_tot_min,   time_t4fg_tot,    time_t4fg 
 !   real(realk) :: time_t3fa_tot_max,   time_t3fa_tot_min,   time_t3fa_tot,    time_t3fa
 !   real(realk) :: time_int1_tot_max,   time_int1_tot_min,   time_int1_tot ,   time_int1
 !   real(realk) :: time_cont1_tot_max,  time_cont1_tot_min,  time_cont1_tot,   time_cont1 
 !   real(realk) :: time_cont2_tot_max,  time_cont2_tot_min,  time_cont2_tot,   time_cont2
 !   real(realk) :: time_cont3_tot_max,  time_cont3_tot_min,  time_cont3_tot,   time_cont3
 !   real(realk) :: time_cont4_tot_max,  time_cont4_tot_min,  time_cont4_tot,   time_cont4
 !   real(realk) :: phase_cntrs(nphases), total_integral_time
 !   real(realk) :: flushing_time, flushing_time_min, flushing_time_max 
 !   real(realk) :: unlock_time,   unlock_time_min,   unlock_time_max
 !   real(realk) :: waiting_time,  waiting_time_min,  waiting_time_max
 !   real(realk) :: time_w_min, time_w_max
 !   real(realk) :: time_c_min, time_c_max
 !   real(realk) :: time_i_min, time_i_max
 !   integer(kind=ls_mpik),pointer :: req(:)
 !#ifdef VAR_MPI
 !   integer(kind=ls_mpik), parameter :: mode = MPI_MODE_NOCHECK
 !#endif
 !
 !   call time_start_phase( PHASE_WORK, twall = total_integral_time )
 !
 !   !DEBUG DEBUG DEBUG
 !   if(master.and.DECinfo%print_small_calc)then
 !   write(DECinfo%output,*) 'Safely arrived at get_4_batched_mo_int_par'
 !   endif
 !   !DEBUG DEBUG DEBUG
 !
 !
 !   !DEBUG DEBUG DEBUG
 !   write(*, *) ''
 !   write(*, *) 'Trafo1 matrix: '
 !   k=1
 !   do i=1,Trafo1%dims(2)
 !     do j=1,Trafo1%dims(2)
 !       write(*,'(f16.10)',advance='no') Trafo1%elm2(j,i)
 !       k=k+1
 !     end do
 !     write(*, *) ''
 !   end do
 !   write(*, *) ''
 !   write(*, *) 'Trafo2 matrix: '
 !   k=1
 !   do i=1,Trafo2%dims(2)
 !     do j=1,Trafo2%dims(2)
 !       write(*,'(f16.10)',advance='no') Trafo2%elm2(j,i)
 !       k=k+1
 !     end do
 !     write(*, *) ''
 !   end do
 !   write(*, *) ''
 !   write(*, *) 'Trafo3 matrix: '
 !   k=1
 !   do i=1,Trafo3%dims(2)
 !     do j=1,Trafo3%dims(2)
 !       write(*,'(f16.10)',advance='no') Trafo3%elm2(j,i)
 !       k=k+1
 !     end do
 !     write(*, *) ''
 !   end do
 !   write(*, *) ''
 !   write(*, *) 'Trafo4 matrix: '
 !   k=1
 !   do i=1,Trafo4%dims(2)
 !     do j=1,Trafo4%dims(2)
 !       write(*,'(f16.10)',advance='no') Trafo4%elm2(j,i)
 !       k=k+1
 !     end do
 !     write(*, *) ''
 !   end do
 !   !DEBUG DEBUG DEBUG
 !
 !   master        = .true.
 !   me            = 0
 !   nnod          = 1
 !   dynamic_load  = DECinfo%dyn_load
 !   unlock_time   = 0.0E0_realk 
 !   waiting_time  = 0.0E0_realk
 !   flushing_time = 0.0E0_realk
 !#ifdef VAR_MPI
 !   master        = (infpar%lg_mynum == infpar%master)
 !   me            = infpar%lg_mynum
 !   nnod          = infpar%lg_nodtot
 !   unlock_time   = time_lsmpi_win_unlock 
 !   waiting_time  = time_lsmpi_wait
 !   flushing_time = time_lsmpi_win_flush
 !#endif
 !   completely_distributed = .false.
 !   if(.not.local)then
 !      nbuffs         = integral%ntpm(4)
 !   else
 !      nbuffs         = 2
 !   endif
 !   time_t4fg_tot  = 0.0E0_realk
 !   time_t3fa_tot  = 0.0E0_realk
 !   time_cont1_tot = 0.0E0_realk
 !   time_int1_tot  = 0.0E0_realk
 !   time_cont2_tot = 0.0E0_realk
 !   time_cont3_tot = 0.0E0_realk
 !   time_cont4_tot = 0.0E0_realk
 !
 !   !DEBUG DEBUG DEBUG
 !   if(master.and.DECinfo%print_small_calc)then
 !   write(*, *) ''
 !   write(DECinfo%output,*) 'Initialized some local intermediates '
 !   endif
 !   !DEBUG DEBUG DEBUG
 !
 !   nb = trafo1%dims(1)
 !   n1 = trafo1%dims(2)
 !   n2 = trafo2%dims(2)
 !   n3 = trafo3%dims(2)
 !   n4 = trafo4%dims(2)
 !   !Get default splits, they should never be the ones used later
 !   n1s = get_split_scheme_0(n1)
 !   n2s = get_split_scheme_0(n2)
 !   n3s = get_split_scheme_0(n3)
 !   n4s = get_split_scheme_0(n4)
 !
 !   !If the dim in the trafo matrix corresponds to the trafo dim then the
 !   !segmets are set to the same lengths. Same dimensions are required to
 !   !have the same segmenting, therefore it may be overwritten several times
 !   do i = 1, integral%mode
 !      if(integral%dims(i) == n1) n1s = integral%tdim(i)
 !      if(integral%dims(i) == n2) n2s = integral%tdim(i)
 !      if(integral%dims(i) == n3) n3s = integral%tdim(i)
 !      if(integral%dims(i) == n4) n4s = integral%tdim(i)
 !   enddo
 !
 !   !DEBUG DEBUG DEBUG
 !   if(master.and.DECinfo%print_small_calc)then
 !   write(DECinfo%output,*) 'Initialized integral dimentions '
 !   endif
 !   !DEBUG DEBUG DEBUG
 !
 !   if( integral%dims(1) /= n1 .or. integral%dims(2) /= n2 .or. &
 !        & integral%dims(3) /= n3 .or. integral%dims(4) /= n4)then
 !      call lsquit("ERROR(get_mo_integral_par)wrong dimensions of the integrals&
 !           & or the transformation matrices",-1)
 !   endif
 !   bs = get_split_scheme_0(nb)
 !
 !   !DEBUG DEBUG DEBUG
 !   if(master.and.DECinfo%print_small_calc)then
 !   write(DECinfo%output,*) 'Initialized integral dimentions '
 !   endif
 !   !DEBUG DEBUG DEBUG
 !
 !   IF(DECinfo%useIchor)THEN
 !      iprint     = 0       !print level for Ichor Integral code
 !      MoTrans    = .FALSE. !Do not transform to MO basis! 
 !      NoSymmetry = .FALSE. !Use Permutational Symmetry! 
 !      SameMol    = .TRUE.  !Same molecule on all centers of the 4 center 2 electron integral
 !      !Determine the full number of AO batches - not to be confused with the batches of AOs
 !      !Required by the MAIN_ICHORERI_DRIVER unless all four dimensions are batched 
 !      iAO = 1
 !      call determine_Ichor_nAObatches(mylsitem%setting,iAO,'R',nAObatches,DECinfo%output)
 !      nullify(AOGammabatchinfo)
 !      nullify(AOalphabatchinfo)    
 !   ELSE
 !      doscreen = MyLsItem%setting%scheme%cs_screen.OR.MyLsItem%setting%scheme%ps_screen
 !      nullify(orb2batchAlpha)
 !      nullify(batchdimAlpha)
 !      nullify(batchsizeAlpha)
 !      nullify(batch2orbAlpha)
 !      nullify(batchindexAlpha)
 !      nullify(orb2batchGamma)
 !      nullify(batchdimGamma)
 !      nullify(batchsizeGamma)
 !      nullify(batch2orbGamma)
 !      nullify(batchindexGamma)
 !   ENDIF
 !#ifdef VAR_MPI
 !   if(master)then
 !      call time_start_phase( PHASE_COMM )
 !      if(.not.local)call wake_slaves_for_simple_mo(integral,trafo1,trafo2,trafo3,&
 !           &trafo4,mylsitem,collective)
 !      call time_start_phase( PHASE_WORK )
 !   endif
 !#endif
 !   !==================================================
 !   !                  Batch construction             !
 !   !==================================================
 !
 !   use_bg_buf = mem_is_background_buf_init()
 !   if(use_bg_buf)then
 !      nbu = mem_get_bg_buf_free()
 !#ifdef VAR_MPI
 !      call lsmpi_reduce_min(nbu,infpar%master,infpar%lg_comm)
 !#endif
 !   else
 !      nbu = 0
 !   endif
 !   
 !
 !    !Get free memory and determine maximum batch sizes
 !    !TODO 
 !    !*************************************************
 !    if(master)then
 !
 !       IF(DECinfo%useIchor)THEN
 !          !Determine the minimum allowed AObatch size MinAObatch
 !          !In case of pure Helium atoms in cc-pVDZ ((4s,1p) -> [2s,1p]) MinAObatch = 3 (Px,Py,Pz)
 !          !In case of pure Carbon atoms in cc-pVDZ ((9s,4p,1d) -> [3s,2p,1d]) MinAObatch = 6 (the 2*(Px,Py,Pz))
 !          !In case of pure Carbon atoms in 6-31G   ((10s,4p) -> [3s,2p]) MinAObatch = 3 (Px,Py,Pz) 
 !          !'R'  !Specifies that it is the Regular AO basis that should be batched
 !          iAO = 4 !the center that the batching should occur on (they are all the same in this case)  
 !         call determine_MinimumAllowedAObatchSize(MyLsItem%setting,iAO,'R',MinAObatch)
 !      ELSE
 !         call determine_maxBatchOrbitalsize(DECinfo%output,MyLsItem%setting,MinAObatch,'R')
 !      ENDIF
 !   
 !      !DEBUG DEBUG DEBUG
 !      if(DECinfo%PL>3)then
 !         write(*,'("get_4_batched_mo_int_par: MinAObatch",g9.2,"AO")')MinAObatch
 !      endif
 !      !DEBUG DEBUG DEBUG
 !
 !      call get_currently_available_memory(MemFree)
 !      
 !      MemToUse = fraction_of * MemFree
 !      if( use_bg_buf )then
 !         MemToUse = MemToUse + (dble(nbu)*8.0E0_realk)/(1024.0E0_realk**3)
 !      endif
 !
 !      if(DECinfo%PL>3)then
 !         write(*,'("get_4_batched_mo_int_par: operating with ",g9.2,"GB")')MemToUse
 !      endif
 !
 !      call get_max_batch_and_scheme_ccintegral(maxsize,MinAObatch,scheme,MaxAllowedDimAlpha,MaxAllowedDimGamma,&
 !      & n1,n2,n3,n4,n1s,n2s,n3s,n4s,nb,bs,nbuffs,nbu,MyLsItem%setting,MemToUse,use_bg_buf)
 !
 !      if(DECinfo%PL>2)then
 !         print *,"INFO(get_4_batched_mo_int_par): with Alpha:",MaxAllowedDimAlpha,"  Beta:",MaxAllowedDimBeta
 !         print *,"                                with Gamma:",MaxAllowedDimGamma," Delta:",MaxAllowedDimDelta
 !      endif
 !   endif
 !
 !
 !   if(.not.local)then
 !      integral%access_type = AT_ALL_ACCESS
 !      trafo1%access_type   = AT_ALL_ACCESS
 !      trafo2%access_type   = AT_ALL_ACCESS
 !      trafo3%access_type   = AT_ALL_ACCESS
 !      trafo4%access_type   = AT_ALL_ACCESS
 !#ifdef VAR_MPI
 !      call time_start_phase( PHASE_COMM )
 !      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
 !      call ls_mpi_buffer(MaxAllowedDimAlpha,infpar%master)
 !      call ls_mpi_buffer(MaxAllowedDimGamma,infpar%master)
 !      call ls_mpi_buffer(scheme,infpar%master)
 !      call ls_mpi_buffer(nbuffs,infpar%master)
 !      call ls_mpi_buffer(INTSPEC,5,infpar%master)
 !      call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
 !      call time_start_phase( PHASE_WORK )
 !#endif
 !   endif
 !
 !
 !   select case(scheme)
 !   case(0)
 !      collective             = .true.
 !      mem_saving             = .false.
 !      completely_distributed = .false.
 !   case(1)
 !      collective             = .false.
 !      mem_saving             = .false.
 !      completely_distributed = .false.
 !   case(2)
 !      collective             = .false.
 !      mem_saving             = .true.
 !      completely_distributed = .false.
 !   case(3)
 !      collective             = .false.
 !      mem_saving             = .false.
 !      completely_distributed = .true.
 !   end select
 !
 !   if(completely_distributed) then
 !      dynamic_load = .false.
 !      if( collective ) call lsquit("ERROR(get_mo_integral_par)&
 !      & completly_distributed and collective is impossible",-1)
 !   endif
 !
 !   if(.not.completely_distributed)then
 !      ! ************************************************
 !      ! * Determine batch information for Gamma batch  *
 !      ! ************************************************
 !      IF(DECinfo%useIchor)THEN
 !         iAO = 4 !Gamma is the 4. Center of the 4 center two electron coulomb integral
 !         !Determine how many batches of AOS based on the MaxAllowedDimGamma, the requested
 !         !size of the AO batches. iAO is the center that the batching should occur on. 
 !         !'R'  !Specifies that it is the Regular AO basis that should be batched 
 !         call determine_Ichor_nbatchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimGamma,&
 !              & nbatchesGamma,DECinfo%output)
 !         call mem_alloc(AOGammabatchinfo,nbatchesGamma)
 !         !Construct the batches of AOS based on the MaxAllowedDimGamma, the requested
 !         !size of the AO batches - MaxAllowedDimGamma must be unchanged since the call 
 !         !to determine_Ichor_nbatchesofAOS
 !         !MaxActualDimGamma is an output parameter indicating How big the biggest batch was, 
 !         !So MaxActualDimGamma must be less og equal to MaxAllowedDimGamma
 !         call determine_Ichor_batchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimGamma,&
 !              & nbatchesGamma,AOGammabatchinfo,MaxActualDimGamma,DECinfo%output)
 !      ELSE
 !         ! Orbital to batch information
 !         ! ----------------------------
 !         call mem_alloc(orb2batchGamma,nb)
 !         call build_batchesofAOS(DECinfo%output,mylsitem%setting,MaxAllowedDimGamma,&
 !              & nb,MaxActualDimGamma,batchsizeGamma,batchdimGamma,batchindexGamma,&
 !              &nbatchesGamma,orb2BatchGamma,'R')
 !      ENDIF
 !
 !      if(master.and.DECinfo%PL>1)write(DECinfo%output,*) 'BATCH: Number of Gamma batches   = ', nbatchesGamma,&
 !         & 'with maximum size',MaxActualDimGamma
 !
 !      IF(.NOT.DECinfo%useIchor)THEN
 !         ! Translate batchindex to orbital index
 !         ! -------------------------------------
 !         call mem_alloc(batch2orbGamma,nbatchesGamma)
 !         do idx=1,nbatchesGamma
 !            call mem_alloc(batch2orbGamma(idx)%orbindex,batchdimGamma(idx))
 !            batch2orbGamma(idx)%orbindex = 0
 !            batch2orbGamma(idx)%norbindex = 0
 !         end do
 !         do iorb=1,nb
 !            idx = orb2batchGamma(iorb)
 !            batch2orbGamma(idx)%norbindex = batch2orbGamma(idx)%norbindex+1
 !            K = batch2orbGamma(idx)%norbindex
 !            batch2orbGamma(idx)%orbindex(K) = iorb
 !         end do
 !      ENDIF
 !
 !      ! ************************************************
 !      ! * Determine batch information for Alpha batch  *
 !      ! ************************************************
 !
 !      IF(DECinfo%useIchor)THEN
 !         iAO = 3 !Alpha is the 3. Center of the 4 center two electron coulomb integral
 !         !Determine how many batches of AOS based on the MaxAllowedDimAlpha, the requested
 !         !size of the AO batches. iAO is the center that the batching should occur on. 
 !         !'R'  !Specifies that it is the Regular AO basis that should be batched 
 !         call determine_Ichor_nbatchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimAlpha,&
 !              & nbatchesAlpha,DECinfo%output)
 !         call mem_alloc(AOAlphabatchinfo,nbatchesAlpha)
 !         !Construct the batches of AOS based on the MaxAllowedDimAlpha, the requested
 !         !size of the AO batches - MaxAllowedDimAlpha must be unchanged since the call 
 !         !to determine_Ichor_nbatchesofAOS
 !         !MaxActualDimAlpha is an output parameter indicating How big the biggest batch was, 
 !         !So MaxActualDimAlpha must be less og equal to MaxAllowedDimAlpha
 !         call determine_Ichor_batchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimAlpha,&
 !              & nbatchesAlpha,AOAlphabatchinfo,MaxActualDimAlpha,DECinfo%output)
 !      ELSE
 !         ! Orbital to batch information
 !         ! ----------------------------
 !         call mem_alloc(orb2batchAlpha,nb)
 !         call build_batchesofAOS(DECinfo%output,mylsitem%setting,MaxAllowedDimAlpha,&
 !              & nb,MaxActualDimAlpha,batchsizeAlpha,batchdimAlpha,batchindexAlpha,nbatchesAlpha,orb2BatchAlpha,'R')
 !      ENDIF
 !
 !      if(master.and.DECinfo%PL>1)write(DECinfo%output,*) 'BATCH: Number of Alpha batches   = ', nbatchesAlpha&
 !         &, 'with maximum size',MaxActualDimAlpha
 !
 !      IF(.NOT.DECinfo%useIchor)THEN
 !         ! Translate batchindex to orbital index
 !         ! -------------------------------------
 !         call mem_alloc(batch2orbAlpha,nbatchesAlpha)
 !         do idx=1,nbatchesAlpha
 !            call mem_alloc(batch2orbAlpha(idx)%orbindex,batchdimAlpha(idx) )
 !            batch2orbAlpha(idx)%orbindex = 0
 !            batch2orbAlpha(idx)%norbindex = 0
 !         end do
 !         do iorb=1,nb
 !            idx = orb2batchAlpha(iorb)
 !            batch2orbAlpha(idx)%norbindex = batch2orbAlpha(idx)%norbindex+1
 !            K = batch2orbAlpha(idx)%norbindex
 !            batch2orbAlpha(idx)%orbindex(K) = iorb
 !         end do
 !      ENDIF
 !   else
 !
 !      MaxActualDimAlpha = MaxAllowedDimAlpha
 !      MaxActualDimGamma = MaxAllowedDimGamma
 !      save_cs_screen = mylsitem%setting%SCHEME%CS_SCREEN
 !      save_ps_screen = mylsitem%setting%SCHEME%PS_SCREEN
 !      mylsitem%setting%SCHEME%CS_SCREEN = .FALSE.
 !      mylsitem%setting%SCHEME%PS_SCREEN = .FALSE.
 !      doscreen = mylsitem%setting%SCHEME%CS_SCREEN.OR.mylsitem%setting%SCHEME%PS_SCREEN
 !
 !
 !       call tensor_ainit( t1_par, [nb,n1], 2, local=local, atype="TDAR", tdims=[bs,n1s] )
 !       call tensor_convert(trafo1%elm1,t1_par)
 !       call tensor_ainit( t2_par, [nb,n2], 2, local=local, atype="TDAR", tdims=[bs,n2s] )
 !       call tensor_convert(trafo2%elm1,t2_par)
 !
 !       nbatchesAlpha = nb / MaxActualDimAlpha
 !       if( mod( nb, MaxActualDimAlpha ) > 0 ) nbatchesAlpha = nbatchesAlpha + 1
 !       nbatchesGamma = nb / MaxActualDimGamma
 !       if( mod( nb, MaxActualDimGamma ) > 0 ) nbatchesGamma = nbatchesGamma + 1
 !
 !    endif
 !
 !    w1size=get_work_array_size(1,n1,n2,n3,n4,n1s,n2s,n3s,n4s,nb,bs,MaxActualDimAlpha,MaxActualDimGamma,&
 !       & scheme,nbuffs,MyLsItem%setting)
 !    w2size=get_work_array_size(2,n1,n2,n3,n4,n1s,n2s,n3s,n4s,nb,bs,MaxActualDimAlpha,MaxActualDimGamma,&
 !       & scheme,nbuffs,MyLsItem%setting)
 !
 !   onen = (n1s*nb)*MaxActualDimAlpha*MaxActualDimGamma
 !   twon = (n1s*n2s)*MaxActualDimAlpha*MaxActualDimGamma
 !   thrn = (n1s*n2s)*n3s*MaxActualDimGamma
 !
 !   maxsize = w1size + w2size
 !   addsize = 0
 !   if( collective ) addsize = (i8*n1)*n2*n3*n4
 !   if( mem_saving ) addsize = nbuffs*(i8*n1s)*n2s*n3s*n4s
 !   maxsize = maxsize + addsize
 !   
 !   if(master)then
 !      print *,"INFO(get_mo_integral_par): Getting Alpha:",MaxActualDimGamma," Gamma:",MaxActualDimGamma
 !      print *,"INFO(get_mo_integral_par): with elements:",maxsize,"in buffer",nbu
 !   endif
 !
 !   if( use_bg_buf ) then
 !      if(maxsize > nbu) then
 !         print *, "Warning(get_mo_integral_par):  This should not happen, if the memory counting is correct&
 !            &, Node:",me," requests ",maxsize," in buffer ",nbu
 !         !call mem_change_background_alloc(maxsize*8_long)
 !      endif
 !
 !      call mem_pseudo_alloc( w1, w1size )
 !      call mem_pseudo_alloc( w2, w2size )
 !   else
 !      call mem_alloc( w1, w1size )
 !      call mem_alloc( w2, w2size )
 !   endif
 !
 !   !First touch
 !   w1(1) = 0.0E0_realk
 !   w2(1) = 0.0E0_realk
 !
 !   if(collective.or.mem_saving)then
 !
 !      if(mem_saving)call mem_alloc(req,nbuffs)
 !
 !       if( use_bg_buf ) then
 !          call mem_pseudo_alloc(work,addsize)
 !       else
 !          call mem_alloc(work,addsize)
 !       endif
 !
 !       work = 0.0E0_realk
 !
 !    endif
 !
 !
 !    ! ************************************************
 !    ! *  precalculate the full schreening matrix     *
 !    ! ************************************************
 !    if(.not.completely_distributed)then
 !       IF(DECinfo%useIchor)THEN
 !          !Calculate Screening integrals 
 !         SameMOL = .TRUE. !Specifies same molecule on all centers 
 !         call SCREEN_ICHORERI_DRIVER(DECinfo%output,iprint,mylsitem%setting,INTSPEC,SameMOL)
 !      ELSE
 !         ! This subroutine builds the full screening matrix.
 !         call II_precalc_DECScreenMat(DECscreen,DECinfo%output,6,mylsitem%setting,&
 !              & nbatchesAlpha,nbatchesGamma,INTSPEC,DECinfo%IntegralThreshold)
 !         if(mylsitem%setting%scheme%cs_screen .OR. mylsitem%setting%scheme%ps_screen)THEN
 !            call II_getBatchOrbitalScreen(DecScreen,mylsitem%setting,&
 !                 & nb,nbatchesAlpha,nbatchesGamma,&
 !                 & batchsizeAlpha,batchsizeGamma,batchindexAlpha,batchindexGamma,&
 !                 & batchdimAlpha,batchdimGamma,INTSPEC,DECinfo%output,DECinfo%output)
 !            call II_getBatchOrbitalScreenK(DecScreen,mylsitem%setting,&
 !                 & nb,nbatchesAlpha,nbatchesGamma,batchsizeAlpha,batchsizeGamma,&
 !                 & batchindexAlpha,batchindexGamma,&
 !                 & batchdimAlpha,batchdimGamma,INTSPEC,DECinfo%output,DECinfo%output)
 !         endif
 !      ENDIF
 !   endif
 !
 !
 !#ifdef VAR_MPI
 !    if(.not.completely_distributed)then
 !       IF(DECinfo%useIchor)THEN
 !          call mem_alloc(batchdimAlpha,nbatchesAlpha)
 !          do idx=1,nbatchesAlpha
 !             batchdimAlpha(idx) = AOAlphabatchinfo(idx)%dim 
 !          enddo
 !          call mem_alloc(batchdimGamma,nbatchesGamma)
 !          do idx=1,nbatchesGamma
 !             batchdimGamma(idx) = AOGammabatchinfo(idx)%dim 
 !          enddo
 !       ENDIF
 !       !JOB distribution
 !       if(.not.dynamic_load)then
 !          lenI2 = nbatchesAlpha*nbatchesGamma
 !          call mem_alloc(jobdist,lenI2)
 !         myload   = 0
 !         jobdist  = 0
 !         call distribute_mpi_jobs(jobdist,nbatchesAlpha,nbatchesGamma,batchdimAlpha,&
 !            &batchdimGamma,myload,nnod,me)
 !      else
 !         lenI2 = 1
 !         call mem_alloc( jobdist, jobdistc, lenI2 ) 
 !         jobdist = 0
 !         if(me == infpar%master) jobdist(1) = nnod + 1
 !
 !         call lsmpi_win_create(jobdist,jobdistw,1,infpar%lg_comm)
 !#ifdef VAR_HAVE_MPI3
 !         call lsmpi_win_lock_all(jobdistw,ass=mode)
 !#endif
 !
 !      endif
 !      IF(DECinfo%useIchor)THEN
 !         call mem_dealloc(batchdimAlpha)
 !         call mem_dealloc(batchdimGamma)
 !      ENDIF
 !   else
 !      !ALL nodes go through the loops together
 !      lenI2 = nbatchesAlpha*nbatchesGamma
 !      call mem_alloc(jobdist,lenI2)
 !      myload   = 0
 !      jobdist  = me
 !   endif
 !#else
 !   call mem_alloc(jobdist,nbatchesAlpha*nbatchesGamma)
 !   jobdist = 0
 !#endif
 !
 !   myload = 0
 !   fullRHS = nbatchesGamma.EQ.1.AND.nbatchesAlpha.EQ.1
 !
 !#ifdef VAR_MPI
 !   if(.not.collective .and. alloc_in_dummy)then
 !      call tensor_lock_wins(integral, 's', all_nodes = .true. )
 !   endif
 !#endif
 !
 !
 !   gammaB   = 0
 !   alphaB   = 0
 !   modeBdim = [nbatchesAlpha,nbatchesGamma]
 !   jobidx   = 0
 !   buf_sent = 0
 !   buf_done = 0
 !
 !   call time_start_phase( PHASE_WORK, twall = tot_intloop )
 !   call time_phases_get_current(current_wt=phase_cntrs)
 !
 !   BatchLoop: do while(gammaB <= nbatchesGamma.or.alphaB<= nbatchesAlpha)  ! AO batches
 !
 !
 !       !SET ALPHAB AND GAMMAB
 !       if(.not.dynamic_load)then
 !
 !          jobidx = jobidx + 1
 !
 !          if( jobidx > nbatchesGamma * nbatchesAlpha ) exit BatchLoop
 !
 !          call get_midx(jobidx,modeBidx,modeBdim,2)
 !
 !          gammaB = modeBidx(2)
 !          alphaB = modeBidx(1)
 !
 !          if( me /= jobdist(gammaB + (alphaB-1) *nbatchesGamma) ) cycle BatchLoop
 !
 !       else
 !
 !          if(alphaB == 0)then
 !            call get_midx(int(me + 1),modeBidx,modeBdim,2)
 !            gammaB = modeBidx(2)
 !            alphaB = modeBidx(1)
 !         else
 !#ifdef VAR_MPI
 !            el  = 1
 !            pos = 1
 !#ifdef VAR_HAVE_MPI3
 !            call lsmpi_get_acc(el,jobidx,infpar%master,pos,jobdistw)
 !            call lsmpi_win_flush(jobdistw,rank = infpar%master, local=.true.)
 !#else
 !            call lsmpi_win_lock(infpar%master,jobdistw,'e')
 !            call lsmpi_get_acc(el,jobidx,infpar%master,pos,jobdistw)
 !            call lsmpi_win_unlock(infpar%master,jobdistw)
 !#endif
 !#endif
 !
 !            if( jobidx > nbatchesGamma * nbatchesAlpha ) exit BatchLoop
 !
 !             call get_midx(jobidx,modeBidx,modeBdim,2)
 !             gammaB = modeBidx(2)
 !             alphaB = modeBidx(1)
 !
 !          endif
 !
 !
 !
 !       endif
 !
 !
 !       if(alphaB > nbatchesAlpha .or. gammaB > nbatchesGamma)then
 !          write (*, '("Rank",I3," has invalid job (",I3,"/",I3,",",I3,"/",I3,")")') &
 !             & me,alphaB,nbatchesAlpha,gammaB,nbatchesGamma
 !          call lsquit("ERROR(get_mo_integral_par) error in jobassignment",-1)
 !       endif
 !
 !
 !       if(DECinfo%PL>2)then
 !          if(completely_distributed)then
 !             if( me == 0 )then
 !                write (*, '("Starting job (",I3,"/",I3,",",I3,"/",I3,")")') &
 !                   & alphaB,nbatchesAlpha,gammaB,nbatchesGamma
 !             endif
 !          else
 !             write (*, '("Rank",I3," starting job (",I3,"/",I3,",",I3,"/",I3,")")') &
 !                & me,alphaB,nbatchesAlpha,gammaB,nbatchesGamma
 !          endif
 !       endif
 !
 !       if(DECinfo%ccsolverskip)then
 !          call random_number(w1)
 !          call random_number(w2)
 !       else
 !       if(.not.completely_distributed)then
 !         IF(DECinfo%useIchor)THEN
 !            lg = AOGammabatchinfo(gammaB)%dim               ! Dimension of gamma batch
 !            fg = AOGammabatchinfo(gammaB)%orbstart          ! First orbital index in gamma batch
 !            GammaEnd = AOGammabatchinfo(gammaB)%orbEnd      ! Last orbital index in gamma batch
 !            AOGammaStart = AOGammabatchinfo(gammaB)%AOstart ! First AO batch index in gamma batch
 !            AOGammaEnd = AOGammabatchinfo(gammaB)%AOEnd     ! Last AO batch index in gamma batch
 !         ELSE
 !            lg  = batchdimGamma(gammaB)                     ! Dimension of gamma batch
 !            fg  = batch2orbGamma(gammaB)%orbindex(1)        ! First index in gamma batch
 !            biG = batchindexGamma(gammaB)
 !            bsG = batchsizeGamma(gammaB)
 !         ENDIF
 !
 !         IF(DECinfo%useIchor)THEN
 !            la = AOAlphabatchinfo(alphaB)%dim               ! Dimension of alpha batch
 !            fa = AOAlphabatchinfo(alphaB)%orbstart          ! First orbital index in alpha batch
 !            AlphaEnd = AOAlphabatchinfo(alphaB)%orbEnd      ! Last orbital index in alpha batch
 !            AOAlphaStart = AOAlphabatchinfo(alphaB)%AOstart ! First AO batch index in alpha batch
 !            AOAlphaEnd = AOAlphabatchinfo(alphaB)%AOEnd     ! Last AO batch index in alpha batch
 !         ELSE
 !            la  = batchdimAlpha(alphaB)                              ! Dimension of alpha batch
 !            fa  = batch2orbAlpha(alphaB)%orbindex(1)                 ! First index in alpha batch
 !            biA = batchindexAlpha(alphaB)
 !            bsA = batchsizeAlpha(alphaB)
 !         ENDIF
 !         !print '(I3,"have",8I7)',me,lg,fg,biG,bsG,la,fa,biA,bsA
 !         !call lsmpi_barrier(infpar%lg_comm)
 !
 !         myload     = myload + la * lg
 !
 !
 !         call time_start_phase(PHASE_WORK, twall = time_int1 )
 !         IF(DECinfo%useIchor)THEN
 !            call MAIN_ICHORERI_DRIVER(DECinfo%output,iprint,Mylsitem%setting,nb,nb,la,lg,&
 !                 & w1,INTSPEC,FULLRHS,1,nAObatches,1,nAObatches,AOAlphaStart,AOAlphaEnd,&
 !                 & AOGammaStart,AOGammaEnd,MoTrans,nb,nb,la,lg,NoSymmetry,DECinfo%IntegralThreshold)
 !         ELSE
 !            IF(doscreen) Mylsitem%setting%LST_GAB_LHS => DECSCREEN%masterGabLHS
 !            IF(doscreen) mylsitem%setting%LST_GAB_RHS => DECSCREEN%batchGab(alphaB,gammaB)%p
 !            
 !            call II_GET_DECPACKED4CENTER_J_ERI(DECinfo%output,DECinfo%output, Mylsitem%setting, w1,biA,&
 !                 &biG,bsA,bsG,nb,nb,la,lg,fullRHS,INTSPEC,DECinfo%IntegralThreshold)
 !         ENDIF
 !         call time_start_phase(PHASE_WORK, ttot = time_int1 )
 !         time_int1_tot = time_int1_tot + time_int1
 !
 !
 !#ifdef VAR_MPI
 !         if( .not.(collective.or.mem_saving).and.alloc_in_dummy )then
 !            call lsmpi_win_flush(integral%wi(1),local=.true.)
 !         endif
 !#endif
 !
 !
 !
 !          if(mem_saving)then
 !
 !#ifdef VAR_MPI
 !
 !
 !             one => w2(1:onen)
 !             two => w2(onen+1:onen+twon)
 !             thr => w2(onen+twon+1:onen+twon+thrn)
 !
 !             !TODO: introduce OMP in order to speed up the routine
 !             do t1 = 1, integral%ntpm(1)
 !
 !                startA = 1 + (t1-1)*integral%tdim(1)
 !                if(((n1-(t1-1)*n1s)/n1s)>=1)then
 !                   ndimA=n1s
 !                else
 !                   ndimA=mod(n1,n1s)
 !               endif
 !
 !               m = nb*la*lg
 !               n = ndimA
 !               k = nb
 !               call time_start_phase(PHASE_WORK, twall = time_cont1 )
 !               call dgemm('t','n',m,n,k,1.0E0_realk,w1,k,trafo1%elm2(1,startA),nb,0.0E0_realk,one,m)
 !               call time_start_phase(PHASE_WORK, ttot = time_cont1 )
 !               time_cont1_tot = time_cont1_tot + time_cont1
 !
 !               do t2 = 1, integral%ntpm(2)
 !
 !                  startB = 1 + (t2-1)*integral%tdim(2)
 !                  if(((n2-(t2-1)*n2s)/n2s)>=1)then
 !                     ndimB=n2s
 !                  else
 !                     ndimB=mod(n2,n2s)
 !                  endif
 !
 !                   m = la*lg*ndimA
 !                   n = ndimB
 !                   k = nb
 !                   call time_start_phase(PHASE_WORK, twall = time_cont2 )
 !                   call dgemm('t','n',m,n,k,1.0E0_realk,one,k,trafo2%elm2(1,startB),nb,0.0E0_realk,two,m)
 !                   call time_start_phase(PHASE_WORK, ttot = time_cont2 )
 !                   time_cont2_tot = time_cont2_tot + time_cont2
 !
 !                   do t3 = 1, integral%ntpm(3)
 !
 !                      startC = 1 + (t3-1)*integral%tdim(3)
 !                      if(((n3-(t3-1)*n3s)/n3s)>=1)then
 !                         ndimC=n3s
 !                      else
 !                         ndimC=mod(n3,n3s)
 !                      endif
 !                      m = lg*ndimA*ndimB
 !                     n = ndimC
 !                     k = la
 !
 !                     call time_start_phase(PHASE_WORK, twall = time_cont3 )
 !                     call dgemm('t','n',m,n,k,1.0E0_realk,two,k,trafo3%elm2(fa,startC),nb,0.0E0_realk,thr,m)
 !                     call time_start_phase(PHASE_WORK, ttot = time_cont3 )
 !                     time_cont3_tot = time_cont3_tot + time_cont3
 !
 !                     do t4 = 1, integral%ntpm(4)
 !
 !                        startD = 1 + (t4-1)*integral%tdim(4)
 !                        if(((n4-(t4-1)*n4s)/n4s)>=1)then
 !                           ndimD=n4s
 !                        else
 !                           ndimD=mod(n4,n4s)
 !                        endif
 !
 !                        m = ndimA*ndimB*ndimC
 !                        n = ndimD
 !                        k = lg
 !
 !
 !                        tilenr=get_cidx([t1,t2,t3,t4],integral%ntpm,integral%mode)
 !
 !                        bidx = mod(buf_sent,nbuffs)+1
 !
 !                        bpos = 1 + (bidx-1) * n1s*n2s*n3s*n4s
 !
 !                        if(alloc_in_dummy .and. buf_sent>=nbuffs)then
 !                           call lsmpi_wait(req(bidx))
 !                           buf_done = buf_done + 1
 !                        endif
 !   
 !
 !                        call dgemm('t','n',m,n,k,1.0E0_realk,thr,k,trafo4%elm2(fg,startD),nb,0.0E0_realk,work(bpos),m)
 !                        !accumulate TODO, meeds to be optimized
 !#ifdef VAR_MPI
 !#ifdef VAR_HAVE_MPI3
 !                        call tensor_acc_tile(integral,[t1,t2,t3,t4],work(bpos:bpos+m*n-1),m*n,&
 !                           &req=req(bidx))
 !#else
 !                        call tensor_acc_tile(integral,tilenr,work(bpos:bpos+m*n-1),m*n,&
 !                           &)
 !#endif
 !#endif
 !                        buf_sent = buf_sent + 1
 !                     enddo
 !                  enddo
 !               enddo
 !            enddo
 !#else
 !            call lsquit("ERROR(get_mo_integral_par):this option is MPI only",-1)
 !#endif
 !
 !
 !          else
 !             ndimA  = n1
 !             ndimB  = n2
 !             ndimC  = n3
 !             ndimD  = n4
 !
 !             startA = 1
 !             startB = 1
 !             startC = 1
 !             startD = 1
 !
 !             one => w2
 !             two => w1
 !             thr => w2
 !
 !             !something more sophisticated can be implemented here
 !             m = nb*la*lg
 !            n = ndimA
 !            k = nb
 !            call time_start_phase(PHASE_WORK, twall = time_cont1 )
 !            call dgemm('t','n',m,n,k,1.0E0_realk,w1,k,trafo1%elm2(1,startA),nb,0.0E0_realk,one,m)
 !            call time_start_phase(PHASE_WORK, ttot = time_cont1 )
 !            time_cont1_tot = time_cont1_tot + time_cont1
 !
 !            m = la*lg*ndimA
 !            n = ndimB
 !            k = nb
 !            call time_start_phase(PHASE_WORK, twall = time_cont2 )
 !            call dgemm('t','n',m,n,k,1.0E0_realk,one,k,trafo2%elm2(1,startB),nb,0.0E0_realk,two,m)
 !            call time_start_phase(PHASE_WORK, ttot = time_cont2 )
 !            time_cont2_tot = time_cont2_tot + time_cont2
 !
 !            m = lg*ndimA*ndimB
 !            n = ndimC
 !            k = la
 !            call time_start_phase(PHASE_WORK, twall = time_cont3 )
 !            call dgemm('t','n',m,n,k,1.0E0_realk,two,k,trafo3%elm2(fa,startC),nb,0.0E0_realk,thr,m)
 !            call time_start_phase(PHASE_WORK, ttot = time_cont3 )
 !            time_cont3_tot = time_cont3_tot + time_cont3
 !
 !            m = ndimA*ndimB*ndimC
 !            n = ndimD
 !            k = lg
 !
 !            call time_start_phase(PHASE_WORK, twall = time_cont4 )
 !            if(collective) then
 !               call dgemm('t','n',m,n,k,1.0E0_realk,thr,k,trafo4%elm1(fg),nb,1.0E0_realk,work,m)
 !            else
 !               call dgemm('t','n',m,n,k,1.0E0_realk,thr,k,trafo4%elm1(fg),nb,0.0E0_realk,w1,m)
 !
 !               call time_start_phase( PHASE_COMM )
 !               call tensor_add(integral,1.0E0_realk,w1,wrk=w2,iwrk=w2size)
 !               call time_start_phase( PHASE_WORK )
 !            endif
 !            call time_start_phase(PHASE_WORK, ttot = time_cont4 )
 !            time_cont4_tot = time_cont4_tot + time_cont4
 !         endif
 !
 !
 !
 !      else
 !
 !         !short hand notation
 !         fg = 1 + (gammaB-1)*MaxActualDimGamma
 !         lg = nb - fg + 1
 !         if( lg >= MaxActualDimGamma )then
 !            lg = MaxActualDimGamma
 !         endif
 !
 !         if( lg > bs )then
 !            gs = bs
 !         else
 !            gs = lg
 !         endif
 !         
 !         call time_start_phase(PHASE_WORK, twall = time_t4fg )
 !         call tensor_ainit(t4_fg, [lg,n4], 2, local=local, atype="TDAR", tdims=[gs,n4s])
 !         call copy_stripe_from_full_matrix(trafo4%elm1,w1,fg,lg,nb,n4)
 !         call tensor_convert(w1,t4_fg)
 !         call time_start_phase(PHASE_WORK, ttot = time_t4fg )
 !         time_t4fg_tot = time_t4fg_tot + time_t4fg
 !
 !         !short hand notation
 !         fa = 1 + (alphaB-1)*MaxActualDimAlpha
 !         la = nb - fa + 1
 !         if( la >= MaxActualDimAlpha )then
 !            la = MaxActualDimAlpha
 !         endif
 !
 !         if( la > bs )then
 !            as = bs
 !         else
 !            as = la
 !         endif
 !
 !         myload = myload + la * lg
 !
 !         call time_start_phase(PHASE_WORK, twall = time_t3fa )
 !         call tensor_ainit(t3_fa, [la,n3], 2, local=local, atype="TDAR", tdims=[as,n3s])
 !         call copy_stripe_from_full_matrix(trafo3%elm1,w1,fa,la,nb,n3)
 !         call tensor_convert(w1,t3_fa)
 !         call time_start_phase(PHASE_WORK, ttot = time_t3fa )
 !         time_t3fa_tot = time_t3fa_tot + time_t3fa
 !
 !         call time_start_phase(PHASE_WORK, twall = time_int1 )
 !         call tensor_ainit(Cint, [nb,nb,la,lg], 4, local=local, atype="TDAR", tdims=[bs,bs,as,gs])
 !         do i = 1, Cint%nlti
 !
 !             call get_midx(Cint%ti(i)%gt,starts,Cint%ntpm,Cint%mode)
 !
 !             ndimA  = Cint%ti(i)%d(1)
 !             ndimB  = Cint%ti(i)%d(2)
 !             ndimC  = Cint%ti(i)%d(3)
 !             ndimD  = Cint%ti(i)%d(4)
 !
 !             startA = 1  + (starts(1)-1)*Cint%tdim(1)
 !             startB = 1  + (starts(2)-1)*Cint%tdim(2)
 !             startC = fa + (starts(3)-1)*Cint%tdim(3)
 !             startD = fg + (starts(4)-1)*Cint%tdim(4)
 !
 !             call II_GET_ERI_INTEGRALBLOCK_INQUIRE(DECinfo%output,DECinfo%output,Mylsitem%setting,&
 !                & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
 !                & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC)
 !
 !             call II_GET_ERI_INTEGRALBLOCK(DECinfo%output,DECinfo%output,Mylsitem%setting,&
 !                 & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
 !                 & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC,Cint%ti(i)%t,w1,&
 !                 & DECinfo%IntegralThreshold,DECinfo%useIchor)
 !
 !         enddo
 !         call time_start_phase(PHASE_WORK, ttot = time_int1 )
 !         time_int1_tot = time_int1_tot + time_int1
 !
 !         !call print_norm(Cint,"Integral",print_on_rank=0)
 !
 !         call time_start_phase(PHASE_WORK, twall = time_cont1 )
 !         call tensor_ainit( int1, [nb,la,lg,n1], 4, local=local, atype="TDAR", tdims=[bs,as,gs,n1s] )
 !         order4 = [2,3,4,1]
 !         call tensor_contract( 1.0E0_realk, t1_par,Cint,[1],[1],1,0.0E0_realk, int1, order4, &
 !            & force_sync=.true.,wrk=w1,iwrk=w1size)
 !         call time_start_phase(PHASE_WORK, ttot = time_cont1 )
 !         time_cont1_tot = time_cont1_tot + time_cont1
 !
 !         !call print_norm(int1,"int1",print_on_rank=0)
 !
 !         call time_start_phase(PHASE_WORK, twall = time_cont2 )
 !         call tensor_ainit( int2, [la,lg,n1,n2], 4, local=local, atype="TDAR", tdims=[as,gs,n1s,n2s] )
 !         call tensor_free( Cint )
 !         order4 = [2,3,4,1]
 !         call tensor_contract( 1.0E0_realk, t2_par,int1,[1],[1],1,0.0E0_realk, int2, order4, &
 !            & force_sync=.true.,wrk=w1,iwrk=w1size)
 !         call time_start_phase(PHASE_WORK, ttot = time_cont2 )
 !         time_cont2_tot = time_cont2_tot + time_cont2
 !
 !         !call print_norm(int2,"int2",print_on_rank=0)
 !
 !         call time_start_phase(PHASE_WORK, twall = time_cont3 )
 !         call tensor_ainit( int3, [lg,n1,n2,n3], 4, local=local, atype="TDAR", tdims=[gs,n1s,n2s,n3s] )
 !         call tensor_free(int1)
 !         order4 = [2,3,4,1]
 !         call tensor_contract( 1.0E0_realk, t3_fa,int2,[1],[1],1,0.0E0_realk, int3, order4, &
 !            & force_sync=.true.,wrk=w1,iwrk=w1size)
 !         call time_start_phase(PHASE_WORK, ttot = time_cont3 )
 !         time_cont3_tot = time_cont3_tot + time_cont3
 !
 !         !call print_norm(int3,"int3",print_on_rank=0)
 !
 !         call time_start_phase(PHASE_WORK, twall = time_cont4 )
 !         call tensor_free(int2)
 !         order4 = [2,3,4,1]
 !         call tensor_contract( 1.0E0_realk, t4_fg,int3,[1],[1],1,1.0E0_realk, integral, order4, &
 !            & force_sync=.true.,wrk=w1,iwrk=w1size)
 !         call time_start_phase(PHASE_WORK, ttot = time_cont4 )
 !         time_cont4_tot = time_cont4_tot + time_cont4
 !
 !         !call print_norm(integral,"integral",print_on_rank=0)
 !
 !         call tensor_free( int3 )
 !
 !         call tensor_free( t3_fa )
 !         call tensor_free( t4_fg )
 !      endif
 !      endif
 !
 !   enddo BatchLoop
 !
 !   call time_phases_get_diff(current_wt=phase_cntrs)
 !   call time_start_phase( PHASE_WORK, ttot = tot_intloop )
 !
 !   ! Free integral stuff
 !   ! *******************
 !   if( .not. completely_distributed )then
 !
 !      IF(DECinfo%useIchor)THEN
 !         call FREE_SCREEN_ICHORERI()
 !         call mem_dealloc(AOGammabatchinfo)
 !         call mem_dealloc(AOAlphabatchinfo)
 !      ELSE
 !         nullify(Mylsitem%setting%LST_GAB_LHS)
 !         nullify(Mylsitem%setting%LST_GAB_RHS)
 !         call free_decscreen(DECSCREEN)
 !         
 !         ! Free gamma stuff
 !         call mem_dealloc(orb2batchGamma)
 !         call mem_dealloc(batchdimGamma)
 !         call mem_dealloc(batchsizeGamma)
 !         call mem_dealloc(batchindexGamma)
 !         do i=1,nbatchesGamma
 !            call mem_dealloc(batch2orbGamma(i)%orbindex)
 !            batch2orbGamma(i)%orbindex => null()
 !         end do
 !         call mem_dealloc(batch2orbGamma)
 !         
 !         ! Free alpha stuff
 !         call mem_dealloc(orb2batchAlpha)
 !         call mem_dealloc(batchdimAlpha)
 !         call mem_dealloc(batchsizeAlpha)
 !         call mem_dealloc(batchindexAlpha)
 !         do i=1,nbatchesAlpha
 !            call mem_dealloc(batch2orbAlpha(i)%orbindex)
 !            batch2orbAlpha(i)%orbindex => null()
 !         end do
 !         call mem_dealloc(batch2orbAlpha)
 !      ENDIF
 !
 !   else
 !
 !      mylsitem%setting%SCHEME%CS_SCREEN = save_cs_screen
 !      mylsitem%setting%SCHEME%PS_SCREEN = save_ps_screen
 !      call tensor_free( t1_par )
 !      call tensor_free( t2_par )
 !
 !   endif
 !
 !
 !#ifdef VAR_MPI
 !    if(.not.collective .and. alloc_in_dummy)then
 !       if(mem_saving)then
 !
 !          do t1 = buf_done+1, buf_sent
 !             bidx = mod(t1-1,nbuffs)+1
 !             call lsmpi_wait(req(bidx))
 !          enddo
 !
 !          call mem_dealloc(req)
 !
 !       endif
 !
 !       call tensor_unlock_wins(integral, all_nodes = .true. )
 !
 !    endif
 !
 !    call time_start_phase( PHASE_IDLE )
 !    call lsmpi_barrier(infpar%lg_comm)
 !
 !    if(collective)then
 !       call time_start_phase( PHASE_COMM )
 !       call lsmpi_allreduce(work,(i8*n1)*n2*n3*n4,infpar%lg_comm)
 !       call time_start_phase( PHASE_WORK )
 !       call tensor_convert(work,integral, wrk = w1, iwrk = w1size   )
 !    endif
 !
 !#else
 !
 !    call time_start_phase( PHASE_WORK )
 !    call tensor_convert(work,integral, wrk = w1, iwrk = w1size )
 !
 !#endif
 !
 !
 !    if(collective.or.mem_saving)then
 !       if( use_bg_buf )then
 !          call mem_pseudo_dealloc( work )
 !       else
 !          call mem_dealloc( work )
 !       endif
 !    endif
 !    if( use_bg_buf )then
 !       call mem_pseudo_dealloc( w2 )
 !       call mem_pseudo_dealloc( w1 )
 !    else
 !       call mem_dealloc( w2 )
 !       call mem_dealloc( w1 )
 !    endif
 !
 !    if(DECinfo%ccsolverskip)then
 !       call tensor_random(integral)
 !   endif
 !
 !
 !   if(.not.dynamic_load)then
 !      call mem_dealloc(jobdist)
 !   else
 !#ifdef VAR_MPI
 !#ifdef VAR_HAVE_MPI3
 !      call lsmpi_win_unlock_all(jobdistw)
 !#endif
 !      call lsmpi_win_free(jobdistw)
 !      call mem_dealloc(jobdist,jobdistc)
 !#endif
 !   endif
 !
 !   !TIMING INFORMATION
 !   if(DECinfo%PL>2)then
 !
 !      tot_intloop_min    = tot_intloop 
 !      time_t4fg_tot_min  = time_t4fg_tot   
 !      time_t3fa_tot_min  = time_t3fa_tot   
 !      time_int1_tot_min  = time_int1_tot   
 !      time_cont1_tot_min = time_cont1_tot   
 !      time_cont2_tot_min = time_cont2_tot   
 !      time_cont3_tot_min = time_cont3_tot   
 !      time_cont4_tot_min = time_cont4_tot   
 !
 !#ifdef VAR_MPI
 !      call lsmpi_reduce_realk_min( tot_intloop_min   , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_t4fg_tot_min , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_t3fa_tot_min , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_int1_tot_min , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_cont1_tot_min, infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_cont2_tot_min, infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_cont3_tot_min, infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_cont4_tot_min, infpar%master, infpar%lg_comm )
 !#endif
 !
 !      tot_intloop_max    = tot_intloop 
 !      time_t4fg_tot_max  = time_t4fg_tot   
 !      time_t3fa_tot_max  = time_t3fa_tot   
 !      time_int1_tot_max  = time_int1_tot   
 !      time_cont1_tot_max = time_cont1_tot   
 !      time_cont2_tot_max = time_cont2_tot   
 !      time_cont3_tot_max = time_cont3_tot   
 !      time_cont4_tot_max = time_cont4_tot   
 !
 !#ifdef VAR_MPI
 !      call lsmpi_reduce_realk_max( tot_intloop_max   , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_t4fg_tot_max , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_t3fa_tot_max , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_int1_tot_max , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_cont1_tot_max, infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_cont2_tot_max, infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_cont3_tot_max, infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_cont4_tot_max, infpar%master, infpar%lg_comm )
 !
 !      call lsmpi_local_reduction( tot_intloop   , infpar%master )
 !      call lsmpi_local_reduction( time_t4fg_tot , infpar%master )
 !      call lsmpi_local_reduction( time_t3fa_tot , infpar%master )
 !      call lsmpi_local_reduction( time_int1_tot , infpar%master )
 !      call lsmpi_local_reduction( time_cont1_tot, infpar%master )
 !      call lsmpi_local_reduction( time_cont2_tot, infpar%master )
 !      call lsmpi_local_reduction( time_cont3_tot, infpar%master )
 !      call lsmpi_local_reduction( time_cont4_tot, infpar%master )
 !
 !      call lsmpi_local_reduction(phase_cntrs,nphases,infpar%master)
 !#endif
 !      unlock_time   = time_lsmpi_win_unlock - unlock_time
 !      waiting_time  = time_lsmpi_wait       - waiting_time
 !      flushing_time = time_lsmpi_win_flush  - flushing_time
 !
 !      unlock_time_min    = unlock_time
 !      waiting_time_min   = waiting_time      
 !      flushing_time_min  = flushing_time 
 !
 !      unlock_time_max    = unlock_time
 !      waiting_time_max   = waiting_time      
 !      flushing_time_max  = flushing_time 
 !
 !#ifdef VAR_MPI
 !      call lsmpi_reduce_realk_min( unlock_time_min   , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( waiting_time_min  , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( flushing_time_min , infpar%master, infpar%lg_comm )
 !
 !      call lsmpi_reduce_realk_max( unlock_time_max   , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( waiting_time_max  , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( flushing_time_max , infpar%master, infpar%lg_comm )
 !
 !      call lsmpi_local_reduction( unlock_time   , infpar%master )
 !      call lsmpi_local_reduction( waiting_time  , infpar%master )
 !      call lsmpi_local_reduction( flushing_time , infpar%master )
 !#endif
 !
 !      time_w_min = phase_cntrs( PHASE_WORK_IDX )
 !      time_c_min = phase_cntrs( PHASE_COMM_IDX )
 !      time_i_min = phase_cntrs( PHASE_IDLE_IDX )
 !
 !      time_w_max = phase_cntrs( PHASE_WORK_IDX )
 !      time_c_max = phase_cntrs( PHASE_COMM_IDX )
 !      time_i_max = phase_cntrs( PHASE_IDLE_IDX )
 !
 !#ifdef VAR_MPI
 !      call lsmpi_reduce_realk_min( time_w_min , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_c_min , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_i_min , infpar%master, infpar%lg_comm )
 !
 !      call lsmpi_reduce_realk_max( time_w_max , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_c_max , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_i_max , infpar%master, infpar%lg_comm )
 !
 !      call lsmpi_local_reduction(phase_cntrs,nphases,infpar%master)
 !#endif
 !
 !      if(master)then
 !         write(*,'("INTEGRAL total time               ",g10.3,g10.3,g10.3)')&
 !            & tot_intloop_max     ,      tot_intloop      /dble(nnod),tot_intloop_min 
 !         write(*,'("INTEGRAL time_t4fg_tot           ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_t4fg_tot_max  ,  time_t4fg_tot   /dble(nnod),time_t4fg_tot_min  ,  time_t4fg_tot   / tot_intloop
 !         write(*,'("INTEGRAL time_t3fa_tot           ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_t3fa_tot_max  ,  time_t3fa_tot   /dble(nnod),time_t3fa_tot_min  ,  time_t3fa_tot   / tot_intloop
 !         write(*,'("INTEGRAL time_int1_tot            ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_int1_tot_max   ,  time_int1_tot    /dble(nnod),time_int1_tot_min   ,  time_int1_tot    / tot_intloop
 !         write(*,'("INTEGRAL time_cont1_tot           ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_cont1_tot_max  ,  time_cont1_tot   /dble(nnod),time_cont1_tot_min  ,  time_cont1_tot   / tot_intloop
 !         write(*,'("INTEGRAL time_cont2_tot           ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_cont2_tot_max  ,  time_cont2_tot   /dble(nnod),time_cont2_tot_min  ,  time_cont2_tot   / tot_intloop
 !         write(*,'("INTEGRAL time_cont3_tot           ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_cont3_tot_max  ,  time_cont3_tot   /dble(nnod),time_cont3_tot_min  ,  time_cont3_tot   / tot_intloop
 !         write(*,'("INTEGRAL time_cont4_tot           ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_cont4_tot_max  ,  time_cont4_tot   /dble(nnod),time_cont4_tot_min  ,  time_cont4_tot   / tot_intloop
 !         write(*,'("INTEGRAL time in lsmpi_win_unlock ",g10.3,g10.3,g10.3,g10.3)')&
 !            & unlock_time_max, unlock_time/dble(nnod),unlock_time_min,          unlock_time   / tot_intloop
 !         write(*,'("INTEGRAL time in lsmpi_wait       ",g10.3,g10.3,g10.3,g10.3)')&
 !            & waiting_time_max,   waiting_time  /dble(nnod),waiting_time_min,   waiting_time  / tot_intloop
 !         write(*,'("INTEGRAL time in lsmpi_win_flush  ",g10.3,g10.3,g10.3,g10.3)')&
 !            & flushing_time_max,  flushing_time /dble(nnod),flushing_time_min,  flushing_time / tot_intloop
 !         write(*,'("INTEGRAL time WORK                ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_w_max,phase_cntrs(PHASE_WORK_IDX)/dble(nnod),time_w_min,phase_cntrs(PHASE_WORK_IDX)/tot_intloop
 !         write(*,'("INTEGRAL time COMM                ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_c_max,phase_cntrs(PHASE_COMM_IDX)/dble(nnod),time_c_min,phase_cntrs(PHASE_COMM_IDX)/tot_intloop
 !         write(*,'("INTEGRAL time IDLE                ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_i_max,phase_cntrs(PHASE_IDLE_IDX)/dble(nnod),time_i_min,phase_cntrs(PHASE_IDLE_IDX)/tot_intloop
 !      endif
 !   endif
 !
 !
 !
 !   if(DECinfo%PL>2)then
 !      call print_norm(integral," NORM of the integral :",print_=(me==0))
 !   endif
 !
 !   if(.not.local)then
 !      integral%access_type = AT_MASTER_ACCESS
 !      trafo1%access_type = AT_MASTER_ACCESS
 !      trafo2%access_type = AT_MASTER_ACCESS
 !      trafo3%access_type = AT_MASTER_ACCESS
 !      trafo4%access_type = AT_MASTER_ACCESS
 !   endif
 !
 !
 !
  end subroutine get_4_batched_mo_int_par_debug





end module ccsd_left_trans
