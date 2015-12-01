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

#ifdef VAR_MPI
  use infpar_module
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
  !> \date   OCT 2015
  !> ----------------------------------------------------------------
  subroutine get_ccsd_multipliers_parallel&
                                      &(rho1,rho2,&    !residuals 
                                      & m1,m2,t1,t2,&  !amps and mults
                                      & fo,&
                                      & xo,yo,xv,yv,&  !transform matricies
                                      & no,nv,nb,&     !number of occ, virt, basis
                                      & MyLsItem)

    implicit none
 
    !INPUT declarations
    !******************
    !type(decfrag), intent(inout)  :: MyFragment
    type(tensor),intent(inout)    :: m1,m2
    type(tensor),intent(inout)    :: t1,t2
    type(tensor),intent(inout)    :: xo,yo,xv,yv
    type(tensor),intent(inout)    :: fo
    integer,intent(in)            :: no,nv,nb
    type(lsitem),intent(inout)    :: MyLsItem
    type(mp2_batch_construction)  :: bat
 
    !OUTPUT
    !******
    type(tensor),intent(inout)    :: rho1,rho2
 
    !LOCAL INTERMEDIATES
    !*******************
    type(tensor)                  :: tmp1
    type(mpi_realk)               :: w1
    integer(kind=ls_mpik)         :: lg_me, mode
 
    !Service variables
    integer                      :: i,j,a
    logical                      :: master
 
    ! variables used for BATCH construction and INTEGRAL calculation
    integer                      :: alphaB,gammaB,dimAlpha,dimGamma
    integer                      :: dim1,dim2,dim3,K,MinAObatch
    integer                      :: GammaStart, GammaEnd, AlphaStart, AlphaEnd
    integer                      :: iorb,nthreads,idx,residual_nr
    type(DecAObatchinfo),pointer :: AOGammabatchinfo(:)
    type(DecAObatchinfo),pointer :: AOAlphabatchinfo(:)
    integer                      :: iAO,nAObatches,iprint
    integer                      :: AOGammaStart,AOGammaEnd,AOAlphaStart,AOAlphaEnd
    logical                      :: MoTrans, NoSymmetry,SameMol
    Character(80)                :: FilenameCS,FilenamePS
    Character(80),pointer        :: BatchfilenamesCS(:,:)
    Character(80),pointer        :: BatchfilenamesPS(:,:)
    logical                      :: FoundInMem,doscreen
    integer, pointer             :: orb2batchAlpha(:), batchsizeAlpha(:), batchindexAlpha(:)
    integer, pointer             :: orb2batchGamma(:), batchsizeGamma(:), batchindexGamma(:)
    TYPE(DECscreenITEM)          :: DecScreen
    integer, pointer             :: batchdimAlpha(:), batchdimGamma(:)
    type(batchtoorb), pointer    :: batch2orbAlpha(:)
    type(batchtoorb), pointer    :: batch2orbGamma(:)
    Character                    :: INTSPEC(5)
    logical                      :: fullRHS
    integer                      :: MaxAllowedDimAlpha,MaxActualDimAlpha,nbatchesAlpha
    integer                      :: MaxAllowedDimGamma,MaxActualDimGamma,nbatchesGamma
 
    !DEBUG DEBUG DEBUG
    if(master.and.DECinfo%print_small_calc)then
    write(DECinfo%output,*) 'Safely arrived at get_ccsd_multipliers_parallel'
    endif
    !DEBUG DEBUG DEBUG

    ! Set integral info
    ! *****************
    INTSPEC(1)  = 'R' !R = Regular Basis set on the 1th center
    INTSPEC(2)  = 'R' !R = Regular Basis set on the 2th center
    INTSPEC(3)  = 'R' !R = Regular Basis set on the 3th center
    INTSPEC(4)  = 'R' !R = Regular Basis set on the 4th center
    INTSPEC(5)  = 'C' !C = Coulomb operator
    if(DECinfo%useIchor)then
       iprint     = 0       !print level for Ichor Integral code
       MoTrans    = .FALSE. !Do not transform to MO basis! 
       NoSymmetry = .FALSE. !Use Permutational Symmetry! 
       SameMol    = .TRUE.  !Same molecule on all centers of the 4 center 2 electron integral
       !Determine the full number of AO batches - not to be confused with the batches of AOs
       !Required by the MAIN_ICHORERI_DRIVER unless all four dimensions are batched 
       iAO = 1
       call determine_Ichor_nAObatches(mylsitem%setting,iAO,'R',nAObatches,DECinfo%output)
    else
       doscreen = MyLsItem%setting%scheme%cs_screen.OR.MyLsItem%setting%scheme%ps_screen
    endif
 
    ! Initialize stuff
    ! ****************
    IF(DECinfo%useIchor)THEN
       nullify(AOGammabatchinfo)
       nullify(AOalphabatchinfo)
    ELSE
       nullify(orb2batchAlpha)
       nullify(batchdimAlpha)
       nullify(batchsizeAlpha)
       nullify(batch2orbAlpha)
       nullify(batchindexAlpha)
       nullify(orb2batchGamma)
       nullify(batchdimGamma)
       nullify(batchsizeGamma)
       nullify(batch2orbGamma)
       nullify(batchindexGamma)
    ENDIF

#ifdef VAR_MPI
    mode = MPI_MODE_NOCHECK
    master       = (infpar%lg_mynum == infpar%master)
    lg_me        = infpar%lg_mynum
#else
    master       = .true.
    lg_me        = 0
#endif
 
    ! Determine optimal batchsizes with available memory
    ! **************************************************
    if(master) then
       !TO BE IMPLEMENTED BY DMITRY
       !call get_optimal_batch_sizes(MyFragment,first_order_integrals,bat,.true.,.true.,MemoryNeeded)
 
       !SO FAR HARD CODED:
       bat%MaxAllowedDimGamma = 1
    end if
 
    ! ************************************************
    ! * Determine batch information for Gamma batch  *
    ! ************************************************
    IF(DECinfo%useIchor)THEN
       iAO = 4 !Gamma is the 4. Center of the 4 center two electron coulomb integral
       !Determine how many batches of AOS based on the bat%MaxAllowedDimGamma, the requested
       !size of the AO batches. iAO is the center that the batching should occur on. 
       !'R'  !Specifies that it is the Regular AO basis that should be batched 
       call determine_Ichor_nbatchesofAOS(mylsitem%setting,iAO,'R',bat%MaxAllowedDimGamma,&
            & nbatchesGamma,DECinfo%output)
       call mem_alloc(AOGammabatchinfo,nbatchesGamma)
       !Construct the batches of AOS based on the bat%MaxAllowedDimGamma, the requested
       !size of the AO batches - bat%MaxAllowedDimGamma must be unchanged since the call 
       !to determine_Ichor_nbatchesofAOS
       !MaxActualDimGamma is an output parameter indicating How big the biggest batch was, 
       !So MaxActualDimGamma must be less og equal to bat%MaxAllowedDimGamma
       call determine_Ichor_batchesofAOS(mylsitem%setting,iAO,'R',bat%MaxAllowedDimGamma,&
            & nbatchesGamma,AOGammabatchinfo,MaxActualDimGamma,DECinfo%output)
    ELSE
       ! Orbital to batch information
       ! ----------------------------
       call mem_alloc(orb2batchGamma,nb)
       call build_batchesofAOS(DECinfo%output,mylsitem%setting,bat%MaxAllowedDimGamma,&
            & nb,MaxActualDimGamma,&
            &batchsizeGamma,batchdimGamma,batchindexGamma,nbatchesGamma,orb2BatchGamma,'R')
    ENDIF
 
     if(master.and.DECinfo%print_small_calc)then
     write(DECinfo%output,*) 'BATCH: Number of Gamma batches = ', nbatchesGamma
     endif 
 
     IF(.NOT.DECinfo%useIchor)THEN
        ! Translate batchindex to orbital index
        ! -------------------------------------
        call mem_alloc(batch2orbGamma,nbatchesGamma)
        do idx=1,nbatchesGamma
           call mem_alloc(batch2orbGamma(idx)%orbindex,batchdimGamma(idx) )
           batch2orbGamma(idx)%orbindex = 0
           batch2orbGamma(idx)%norbindex = 0
        end do
        do iorb=1,nb
           idx = orb2batchGamma(iorb)
           batch2orbGamma(idx)%norbindex = batch2orbGamma(idx)%norbindex+1
           K = batch2orbGamma(idx)%norbindex
           batch2orbGamma(idx)%orbindex(K) = iorb
        end do
     ENDIF
 
    ! ************************************************
    ! * Determine batch information for Alpha batch  *
    ! ************************************************
    IF(DECinfo%useIchor)THEN
       iAO = 3 !Alpha is the 3. Center of the 4 center two electron coulomb integral
       !Determine how many batches of AOS based on the bat%MaxAllowedDimAlpha, the requested
       !size of the AO batches. iAO is the center that the batching should occur on. 
       !'R'  !Specifies that it is the Regular AO basis that should be batched 
       call determine_Ichor_nbatchesofAOS(mylsitem%setting,iAO,'R',bat%MaxAllowedDimAlpha,&
            & nbatchesAlpha,DECinfo%output)
       call mem_alloc(AOAlphabatchinfo,nbatchesAlpha)
       !Construct the batches of AOS based on the bat%MaxAllowedDimAlpha, the requested
       !size of the AO batches - bat%MaxAllowedDimAlpha must be unchanged since the call 
       !to determine_Ichor_nbatchesofAOS
       !MaxActualDimAlpha is an output parameter indicating How big the biggest batch was, 
       !So MaxActualDimAlpha must be less og equal to bat%MaxAllowedDimAlpha
       call determine_Ichor_batchesofAOS(mylsitem%setting,iAO,'R',bat%MaxAllowedDimAlpha,&
            & nbatchesAlpha,AOAlphabatchinfo,MaxActualDimAlpha,DECinfo%output)
    ELSE
       ! Orbital to batch information
       ! ----------------------------
       call mem_alloc(orb2batchAlpha,nb)
       call build_batchesofAOS(DECinfo%output,mylsitem%setting,bat%MaxAllowedDimAlpha,&
            & nb,MaxActualDimAlpha,&
            &batchsizeAlpha,batchdimAlpha,batchindexAlpha,nbatchesAlpha,orb2BatchAlpha,'R')
    ENDIF
 
    if(master.and.DECinfo%print_small_calc)then
    write(DECinfo%output,*) 'BATCH: Number of Alpha batches = ', nbatchesAlpha
    endif
 
    IF(.NOT.DECinfo%useIchor)THEN
       ! Translate batchindex to orbital index
       ! -------------------------------------
       call mem_alloc(batch2orbAlpha,nbatchesAlpha)
       do idx=1,nbatchesAlpha
          call mem_alloc(batch2orbAlpha(idx)%orbindex,batchdimAlpha(idx) )
          batch2orbAlpha(idx)%orbindex = 0
          batch2orbAlpha(idx)%norbindex = 0
       end do
       do iorb=1,nb
          idx = orb2batchAlpha(iorb)
          batch2orbAlpha(idx)%norbindex = batch2orbAlpha(idx)%norbindex+1
          K = batch2orbAlpha(idx)%norbindex
          batch2orbAlpha(idx)%orbindex(K) = iorb
       end do
    ENDIF
 
    ! *********************************************************************
    ! *                      STEP 1 IN THE INTEGRAL LOOP                  *
    ! *********************************************************************
    ! Get (beta delta | alphaB gammaB) integrals using (beta,delta,alphaB,gammaB) ordering
    ! ************************************************************************************
    IF(DECinfo%useIchor)THEN
       call MAIN_ICHORERI_DRIVER(DECinfo%output,iprint,Mylsitem%setting,&
          & nb,nb,dimAlpha,dimGamma,w1%d,INTSPEC,FULLRHS,1,nAObatches,&
          & 1,nAObatches,AOAlphaStart,AOAlphaEnd,AOGammaStart,AOGammaEnd,&
          & MoTrans,nb,nb,dimAlpha,dimGamma,NoSymmetry,DECinfo%IntegralThreshold)
    ELSE
    !   IF(doscreen)THEN
    !      MyFragment%mylsitem%setting%LST_GAB_LHS => DECSCREEN%masterGabLHS
    !      MyFragment%mylsitem%setting%LST_GAB_RHS => DECSCREEN%batchGab(alphaB,gammaB)%p
    !      IF(DECSCREEN%masterGabLHS%maxgabelm+DECSCREEN%batchGab(alphaB,gammaB)%p%maxgabelm .LE. CS_THRLOG)THEN
    !      #ifdef VAR_WORKAROUND_CRAY_MEM_ISSUE_LARGE_ASSIGN
    !         if( use_bg_buf )then
    !            call mem_pseudo_dealloc(tmp1%p)
    !            call mem_pseudo_dealloc(tmp2%p)
    !            call mem_pseudo_dealloc(tmp3%p)
    !         else
    !            call mem_dealloc(tmp1%p)
    !            call mem_dealloc(tmp2%p)
    !            call mem_dealloc(tmp3%p)
    !         endif
    !      #endif
    !      ENDIF
    !   ENDIF
    !
    !   call II_GET_DECPACKED4CENTER_J_ERI(DECinfo%output,DECinfo%output, &
    !      & MyFragment%mylsitem%setting, tmp1%p(1:dim1),batchindexAlpha(alphaB),batchindexGamma(gammaB),&
    !      & batchsizeAlpha(alphaB),batchsizeGamma(gammaB),nbasis,nbasis,dimAlpha,dimGamma,FullRHS,&
    !      & INTSPEC,DECinfo%IntegralThreshold)
    ENDIF
 
  end subroutine get_ccsd_multipliers_parallel
 
 
  subroutine get_integrals_par(integral,mylsitem,INTSPEC,local,collective)
    implicit none
    type(tensor),intent(inout)  :: integral
    type(lsitem), intent(inout) :: mylsitem
    character, intent(inout)    :: INTSPEC(5)
    logical, intent(in) :: local
    logical, intent(inout) :: collective
    !Integral stuff
    logical :: save_cs_screen, save_ps_screen
    integer :: alphaB,gammaB,dimAlpha,dimGamma
    integer :: dim1,dim2,dim3,MinAObatch
    integer :: GammaStart, GammaEnd, AlphaStart, AlphaEnd
    integer :: iorb,nthreads
    integer :: idx,nb,n1,n2,n3,n4,fa,fg,la,lg,i,k,myload,nba,nbg,biA,biG,bsA,bsG
    logical :: FoundInMem,doscreen
    type(DecAObatchinfo),pointer :: AOGammabatchinfo(:)
    type(DecAObatchinfo),pointer :: AOAlphabatchinfo(:)
    integer :: iAO,nAObatches,AOGammaStart,AOGammaEnd,AOAlphaStart,AOAlphaEnd,iprint
    logical :: MoTrans, NoSymmetry,SameMol
    type(batchtoorb), pointer :: batch2orbAlpha(:)
    type(batchtoorb), pointer :: batch2orbGamma(:)
    Character(80)        :: FilenameCS,FilenamePS
    Character(80),pointer:: BatchfilenamesCS(:,:)
    Character(80),pointer:: BatchfilenamesPS(:,:)
    integer, pointer :: orb2batchAlpha(:), batchsizeAlpha(:), batchindexAlpha(:)
    integer, pointer :: orb2batchGamma(:), batchsizeGamma(:), batchindexGamma(:)
    TYPE(DECscreenITEM)  :: DecScreen
    integer, pointer :: batchdimAlpha(:),batchdimGamma(:)
    logical :: fullRHS
    integer :: MaxAllowedDimAlpha,MaxActualDimAlpha,nbatchesAlpha
    integer :: MaxAllowedDimGamma,MaxActualDimGamma,nbatchesGamma
    real(realk), pointer :: w1(:),w2(:)
    real(realk) :: MemFree,nrm, MemToUse
    integer(kind=long) :: maxsize, addsize
    logical :: master
    integer(kind=ls_mpik) :: me, nnod
    integer               :: lenI2, modeBidx(2), modeBdim(2), el,jobidx,pos, bidx, bpos
    integer, pointer      :: jobdist(:)
    type(c_ptr)           :: jobdistc
    integer(kind=ls_mpik) :: jobdistw
    real(realk), pointer :: work(:)
    integer(kind=long) :: w1size, w2size
    real(realk), parameter :: fraction_of = 0.8E0_realk
    logical :: dynamic_load,completely_distributed, use_bg_buf, mem_saving
    integer :: nbuffs
    type(tensor) :: Cint, int1, int2, int3, t1_par, t2_par, t3_fa, t4_fg
    integer :: ndimA,  ndimB,  ndimC,  ndimD
    integer :: ndimAs, ndimBs, ndimCs, ndimDs
    integer :: startA, startB, startC, startD
    integer :: dims(4), tdim(4), starts(4), order4(4), buf_done, buf_sent, tilenr
    integer :: bs,as,gs,n1s,n2s,n3s,n4s, inc,b,e,m,n,t1,t2,t3,t4, scheme
    real(realk), pointer :: one(:),two(:),thr(:)
    integer              :: onen,  twon,  thrn
    integer(kind=8) :: nbu
    real(realk) :: tot_intloop,         tot_intloop_min,     tot_intloop_max
    real(realk) :: time_t4fg_tot_max,   time_t4fg_tot_min,   time_t4fg_tot,    time_t4fg 
    real(realk) :: time_t3fa_tot_max,   time_t3fa_tot_min,   time_t3fa_tot,    time_t3fa
    real(realk) :: time_int1_tot_max,   time_int1_tot_min,   time_int1_tot ,   time_int1
    real(realk) :: time_cont1_tot_max,  time_cont1_tot_min,  time_cont1_tot,   time_cont1 
    real(realk) :: time_cont2_tot_max,  time_cont2_tot_min,  time_cont2_tot,   time_cont2
    real(realk) :: time_cont3_tot_max,  time_cont3_tot_min,  time_cont3_tot,   time_cont3
    real(realk) :: time_cont4_tot_max,  time_cont4_tot_min,  time_cont4_tot,   time_cont4
    real(realk) :: phase_cntrs(nphases), total_integral_time
    real(realk) :: flushing_time, flushing_time_min, flushing_time_max 
    real(realk) :: unlock_time,   unlock_time_min,   unlock_time_max
    real(realk) :: waiting_time,  waiting_time_min,  waiting_time_max
    real(realk) :: time_w_min, time_w_max
    real(realk) :: time_c_min, time_c_max
    real(realk) :: time_i_min, time_i_max
    integer(kind=ls_mpik),pointer :: req(:)
#ifdef VAR_MPI
    integer(kind=ls_mpik), parameter :: mode = MPI_MODE_NOCHECK
#endif

    call time_start_phase( PHASE_WORK, twall = total_integral_time )

    master        = .true.
    me            = 0
    nnod          = 1
    dynamic_load  = DECinfo%dyn_load
    unlock_time   = 0.0E0_realk 
    waiting_time  = 0.0E0_realk
    flushing_time = 0.0E0_realk
#ifdef VAR_MPI
    master        = (infpar%lg_mynum == infpar%master)
    me            = infpar%lg_mynum
    nnod          = infpar%lg_nodtot
    unlock_time   = time_lsmpi_win_unlock 
    waiting_time  = time_lsmpi_wait
    flushing_time = time_lsmpi_win_flush
#endif
    completely_distributed = .false.
    if(.not.local)then
       nbuffs         = integral%ntpm(4)
    else
       nbuffs         = 2
    endif
    time_t4fg_tot  = 0.0E0_realk
    time_t3fa_tot  = 0.0E0_realk
    time_cont1_tot = 0.0E0_realk
    time_int1_tot  = 0.0E0_realk
    time_cont2_tot = 0.0E0_realk
    time_cont3_tot = 0.0E0_realk
    time_cont4_tot = 0.0E0_realk


    !***********
    !What is this?
    !***********
    !Get default splits, they should never be the ones used later
    n1s = get_split_scheme_0(n1)
    n2s = get_split_scheme_0(n2)
    n3s = get_split_scheme_0(n3)
    n4s = get_split_scheme_0(n4)

    !If the dim in the trafo matrix corresponds to the trafo dim then the
    !segmets are set to the same lengths. Same dimensions are required to
    !have the same segmenting, therefore it may be overwritten several times
    do i = 1, integral%mode
       if(integral%dims(i) == n1) n1s = integral%tdim(i)
       if(integral%dims(i) == n2) n2s = integral%tdim(i)
       if(integral%dims(i) == n3) n3s = integral%tdim(i)
       if(integral%dims(i) == n4) n4s = integral%tdim(i)
    enddo

    if( integral%dims(1) /= n1 .or. integral%dims(2) /= n2 .or. &
         & integral%dims(3) /= n3 .or. integral%dims(4) /= n4)then
       call lsquit("ERROR(get_mo_integral_par)wrong dimensions of the integrals&
            & or the transformation matrices",-1)
    endif
    bs = get_split_scheme_0(nb)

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
       doscreen                 = MyLsItem%setting%scheme%cs_screen.OR.MyLsItem%setting%scheme%ps_screen
       nullify(orb2batchAlpha)
       nullify(batchdimAlpha)
       nullify(batchsizeAlpha)
       nullify(batch2orbAlpha)
       nullify(batchindexAlpha)
       nullify(orb2batchGamma)
       nullify(batchdimGamma)
       nullify(batchsizeGamma)
       nullify(batch2orbGamma)
       nullify(batchindexGamma)
    ENDIF
!#ifdef VAR_MPI
!    if(master)then
!       call time_start_phase( PHASE_COMM )
!       if(.not.local)call wake_slaves_for_simple_mo(integral,trafo1,trafo2,trafo3,&
!            &trafo4,mylsitem,collective)
!       call time_start_phase( PHASE_WORK )
!    endif
!#endif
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
       
       MemToUse = MemFree * fraction_of
       if( use_bg_buf )then
          MemToUse = MemToUse + (dble(nbu)*8.0E0_realk)/(1024.0E0_realk**3)
       endif

       if(DECinfo%PL>3)then
          write(*,'("CC integrals: operating with ",g9.2,"GB")')MemToUse
       endif

       call get_max_batch_and_scheme_ccintegral(maxsize,MinAObatch,scheme,MaxAllowedDimAlpha,MaxAllowedDimGamma,&
       & n1,n2,n3,n4,n1s,n2s,n3s,n4s,nb,bs,nbuffs,nbu,MyLsItem%setting,MemToUse,use_bg_buf)

       if(DECinfo%PL>2)then
          print *,"INFO(get_mo_integral_par): Requesting scheme:",scheme
          print *,"INFO(get_mo_integral_par): with Alpha:",MaxAllowedDimAlpha," Gamma:",MaxAllowedDimGamma
       endif
    endif


    if(.not.local)then
       integral%access_type = AT_ALL_ACCESS
       !trafo1%access_type   = AT_ALL_ACCESS
       !trafo2%access_type   = AT_ALL_ACCESS
       !trafo3%access_type   = AT_ALL_ACCESS
       !trafo4%access_type   = AT_ALL_ACCESS
#ifdef VAR_MPI
       call time_start_phase( PHASE_COMM )
       call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
       call ls_mpi_buffer(MaxAllowedDimAlpha,infpar%master)
       call ls_mpi_buffer(MaxAllowedDimGamma,infpar%master)
       call ls_mpi_buffer(scheme,infpar%master)
       call ls_mpi_buffer(nbuffs,infpar%master)
       call ls_mpi_buffer(INTSPEC,5,infpar%master)
       call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
       call time_start_phase( PHASE_WORK )
#endif
    endif


    select case(scheme)
    case(0)
       collective             = .true.
       mem_saving             = .false.
       completely_distributed = .false.
    case(1)
       collective             = .false.
       mem_saving             = .false.
       completely_distributed = .false.
    case(2)
       collective             = .false.
       mem_saving             = .true.
       completely_distributed = .false.
    case(3)
       collective             = .false.
       mem_saving             = .false.
       completely_distributed = .true.
    end select

    if(completely_distributed) then
       dynamic_load = .false.
       if( collective ) call lsquit("ERROR(get_mo_integral_par)&
       & completly_distributed and collective is impossible",-1)
    endif

    if(.not.completely_distributed)then
       ! ************************************************
       ! * Determine batch information for Gamma batch  *
       ! ************************************************
       IF(DECinfo%useIchor)THEN
          iAO = 4 !Gamma is the 4. Center of the 4 center two electron coulomb integral
          !Determine how many batches of AOS based on the MaxAllowedDimGamma, the requested
          !size of the AO batches. iAO is the center that the batching should occur on. 
          !'R'  !Specifies that it is the Regular AO basis that should be batched 
          call determine_Ichor_nbatchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimGamma,&
               & nbatchesGamma,DECinfo%output)
          call mem_alloc(AOGammabatchinfo,nbatchesGamma)
          !Construct the batches of AOS based on the MaxAllowedDimGamma, the requested
          !size of the AO batches - MaxAllowedDimGamma must be unchanged since the call 
          !to determine_Ichor_nbatchesofAOS
          !MaxActualDimGamma is an output parameter indicating How big the biggest batch was, 
          !So MaxActualDimGamma must be less og equal to MaxAllowedDimGamma
          call determine_Ichor_batchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimGamma,&
               & nbatchesGamma,AOGammabatchinfo,MaxActualDimGamma,DECinfo%output)
       ELSE
          ! Orbital to batch information
          ! ----------------------------
          call mem_alloc(orb2batchGamma,nb)
          call build_batchesofAOS(DECinfo%output,mylsitem%setting,MaxAllowedDimGamma,&
               & nb,MaxActualDimGamma,batchsizeGamma,batchdimGamma,batchindexGamma,&
               &nbatchesGamma,orb2BatchGamma,'R')
       ENDIF

       if(master.and.DECinfo%PL>1)write(DECinfo%output,*) 'BATCH: Number of Gamma batches   = ', nbatchesGamma,&
          & 'with maximum size',MaxActualDimGamma

       IF(.NOT.DECinfo%useIchor)THEN
          ! Translate batchindex to orbital index
          ! -------------------------------------
          call mem_alloc(batch2orbGamma,nbatchesGamma)
          do idx=1,nbatchesGamma
             call mem_alloc(batch2orbGamma(idx)%orbindex,batchdimGamma(idx))
             batch2orbGamma(idx)%orbindex = 0
             batch2orbGamma(idx)%norbindex = 0
          end do
          do iorb=1,nb
             idx = orb2batchGamma(iorb)
             batch2orbGamma(idx)%norbindex = batch2orbGamma(idx)%norbindex+1
             K = batch2orbGamma(idx)%norbindex
             batch2orbGamma(idx)%orbindex(K) = iorb
          end do
       ENDIF

       ! ************************************************
       ! * Determine batch information for Alpha batch  *
       ! ************************************************

       IF(DECinfo%useIchor)THEN
          iAO = 3 !Alpha is the 3. Center of the 4 center two electron coulomb integral
          !Determine how many batches of AOS based on the MaxAllowedDimAlpha, the requested
          !size of the AO batches. iAO is the center that the batching should occur on. 
          !'R'  !Specifies that it is the Regular AO basis that should be batched 
          call determine_Ichor_nbatchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimAlpha,&
               & nbatchesAlpha,DECinfo%output)
          call mem_alloc(AOAlphabatchinfo,nbatchesAlpha)
          !Construct the batches of AOS based on the MaxAllowedDimAlpha, the requested
          !size of the AO batches - MaxAllowedDimAlpha must be unchanged since the call 
          !to determine_Ichor_nbatchesofAOS
          !MaxActualDimAlpha is an output parameter indicating How big the biggest batch was, 
          !So MaxActualDimAlpha must be less og equal to MaxAllowedDimAlpha
          call determine_Ichor_batchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimAlpha,&
               & nbatchesAlpha,AOAlphabatchinfo,MaxActualDimAlpha,DECinfo%output)
       ELSE
          ! Orbital to batch information
          ! ----------------------------
          call mem_alloc(orb2batchAlpha,nb)
          call build_batchesofAOS(DECinfo%output,mylsitem%setting,MaxAllowedDimAlpha,&
               & nb,MaxActualDimAlpha,batchsizeAlpha,batchdimAlpha,batchindexAlpha,nbatchesAlpha,orb2BatchAlpha,'R')
       ENDIF

       if(master.and.DECinfo%PL>1)write(DECinfo%output,*) 'BATCH: Number of Alpha batches   = ', nbatchesAlpha&
          &, 'with maximum size',MaxActualDimAlpha

       IF(.NOT.DECinfo%useIchor)THEN
          ! Translate batchindex to orbital index
          ! -------------------------------------
          call mem_alloc(batch2orbAlpha,nbatchesAlpha)
          do idx=1,nbatchesAlpha
             call mem_alloc(batch2orbAlpha(idx)%orbindex,batchdimAlpha(idx) )
             batch2orbAlpha(idx)%orbindex = 0
             batch2orbAlpha(idx)%norbindex = 0
          end do
          do iorb=1,nb
             idx = orb2batchAlpha(iorb)
             batch2orbAlpha(idx)%norbindex = batch2orbAlpha(idx)%norbindex+1
             K = batch2orbAlpha(idx)%norbindex
             batch2orbAlpha(idx)%orbindex(K) = iorb
          end do
       ENDIF
    else

       MaxActualDimAlpha = MaxAllowedDimAlpha
       MaxActualDimGamma = MaxAllowedDimGamma
       save_cs_screen = mylsitem%setting%SCHEME%CS_SCREEN
       save_ps_screen = mylsitem%setting%SCHEME%PS_SCREEN
       mylsitem%setting%SCHEME%CS_SCREEN = .FALSE.
       mylsitem%setting%SCHEME%PS_SCREEN = .FALSE.
       doscreen = mylsitem%setting%SCHEME%CS_SCREEN.OR.mylsitem%setting%SCHEME%PS_SCREEN


       !call tensor_ainit( t1_par, [nb,n1], 2, local=local, atype="TDAR", tdims=[bs,n1s] )
       !call tensor_convert(trafo1%elm1,t1_par)
       !call tensor_ainit( t2_par, [nb,n2], 2, local=local, atype="TDAR", tdims=[bs,n2s] )
       !call tensor_convert(trafo2%elm1,t2_par)

       nbatchesAlpha = nb / MaxActualDimAlpha
       if( mod( nb, MaxActualDimAlpha ) > 0 ) nbatchesAlpha = nbatchesAlpha + 1
       nbatchesGamma = nb / MaxActualDimGamma
       if( mod( nb, MaxActualDimGamma ) > 0 ) nbatchesGamma = nbatchesGamma + 1

    endif

    w1size=get_work_array_size(1,n1,n2,n3,n4,n1s,n2s,n3s,n4s,nb,bs,MaxActualDimAlpha,MaxActualDimGamma,&
       & scheme,nbuffs,MyLsItem%setting)
    w2size=get_work_array_size(2,n1,n2,n3,n4,n1s,n2s,n3s,n4s,nb,bs,MaxActualDimAlpha,MaxActualDimGamma,&
       & scheme,nbuffs,MyLsItem%setting)

    onen = (n1s*nb)*MaxActualDimAlpha*MaxActualDimGamma
    twon = (n1s*n2s)*MaxActualDimAlpha*MaxActualDimGamma
    thrn = (n1s*n2s)*n3s*MaxActualDimGamma

    maxsize = w1size + w2size
    addsize = 0
    if( collective ) addsize = (i8*n1)*n2*n3*n4
    if( mem_saving ) addsize = nbuffs*(i8*n1s)*n2s*n3s*n4s
    maxsize = maxsize + addsize
    
    if(master)then
       print *,"INFO(get_mo_integral_par): Getting Alpha:",MaxActualDimGamma," Gamma:",MaxActualDimGamma
       print *,"INFO(get_mo_integral_par): with elements:",maxsize,"in buffer",nbu
    endif

    if( use_bg_buf ) then
       if(maxsize > nbu) then
          print *, "Warning(get_mo_integral_par):  This should not happen, if the memory counting is correct&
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

    if(collective.or.mem_saving)then

       if(mem_saving)call mem_alloc(req,nbuffs)

       if( use_bg_buf ) then
          call mem_pseudo_alloc(work,addsize)
       else
          call mem_alloc(work,addsize)
       endif

       work = 0.0E0_realk

    endif


    ! ************************************************
    ! *  precalculate the full schreening matrix     *
    ! ************************************************
    if(.not.completely_distributed)then
       IF(DECinfo%useIchor)THEN
          !Calculate Screening integrals 
          SameMOL = .TRUE. !Specifies same molecule on all centers 
          call SCREEN_ICHORERI_DRIVER(DECinfo%output,iprint,mylsitem%setting,INTSPEC,SameMOL)
       ELSE
          ! This subroutine builds the full screening matrix.
          call II_precalc_DECScreenMat(DECscreen,DECinfo%output,6,mylsitem%setting,&
               & nbatchesAlpha,nbatchesGamma,INTSPEC,DECinfo%IntegralThreshold)
          if(mylsitem%setting%scheme%cs_screen .OR. mylsitem%setting%scheme%ps_screen)THEN
             call II_getBatchOrbitalScreen(DecScreen,mylsitem%setting,&
                  & nb,nbatchesAlpha,nbatchesGamma,&
                  & batchsizeAlpha,batchsizeGamma,batchindexAlpha,batchindexGamma,&
                  & batchdimAlpha,batchdimGamma,INTSPEC,DECinfo%output,DECinfo%output)
             call II_getBatchOrbitalScreenK(DecScreen,mylsitem%setting,&
                  & nb,nbatchesAlpha,nbatchesGamma,batchsizeAlpha,batchsizeGamma,&
                  & batchindexAlpha,batchindexGamma,&
                  & batchdimAlpha,batchdimGamma,INTSPEC,DECinfo%output,DECinfo%output)
          endif
       ENDIF
    endif


#ifdef VAR_MPI
    if(.not.completely_distributed)then
       IF(DECinfo%useIchor)THEN
          call mem_alloc(batchdimAlpha,nbatchesAlpha)
          do idx=1,nbatchesAlpha
             batchdimAlpha(idx) = AOAlphabatchinfo(idx)%dim 
          enddo
          call mem_alloc(batchdimGamma,nbatchesGamma)
          do idx=1,nbatchesGamma
             batchdimGamma(idx) = AOGammabatchinfo(idx)%dim 
          enddo
       ENDIF
       !JOB distribution
       if(.not.dynamic_load)then
          lenI2 = nbatchesAlpha*nbatchesGamma
          call mem_alloc(jobdist,lenI2)
          myload   = 0
          jobdist  = 0
          call distribute_mpi_jobs(jobdist,nbatchesAlpha,nbatchesGamma,batchdimAlpha,&
             &batchdimGamma,myload,nnod,me)
       else
          lenI2 = 1
          call mem_alloc( jobdist, jobdistc, lenI2 ) 
          jobdist = 0
          if(me == infpar%master) jobdist(1) = nnod + 1

          call lsmpi_win_create(jobdist,jobdistw,1,infpar%lg_comm)
#ifdef VAR_HAVE_MPI3
          call lsmpi_win_lock_all(jobdistw,ass=mode)
#endif

       endif
       IF(DECinfo%useIchor)THEN
          call mem_dealloc(batchdimAlpha)
          call mem_dealloc(batchdimGamma)
       ENDIF
    else
       !ALL nodes go through the loops together
       lenI2 = nbatchesAlpha*nbatchesGamma
       call mem_alloc(jobdist,lenI2)
       myload   = 0
       jobdist  = me
    endif
#else
    call mem_alloc(jobdist,nbatchesAlpha*nbatchesGamma)
    jobdist = 0
#endif

    myload = 0
    fullRHS = nbatchesGamma.EQ.1.AND.nbatchesAlpha.EQ.1

#ifdef VAR_MPI
    if(.not.collective .and. alloc_in_dummy)then
       call tensor_lock_wins(integral, 's', all_nodes = .true. )
    endif
#endif


    gammaB   = 0
    alphaB   = 0
    modeBdim = [nbatchesAlpha,nbatchesGamma]
    jobidx   = 0
    buf_sent = 0
    buf_done = 0

    call time_start_phase( PHASE_WORK, twall = tot_intloop )
    call time_phases_get_current(current_wt=phase_cntrs)

    BatchLoop: do while(gammaB <= nbatchesGamma.or.alphaB<= nbatchesAlpha)  ! AO batches


       !SET ALPHAB AND GAMMAB
       if(.not.dynamic_load)then

          jobidx = jobidx + 1

          if( jobidx > nbatchesGamma * nbatchesAlpha ) exit BatchLoop

          call get_midx(jobidx,modeBidx,modeBdim,2)

          gammaB = modeBidx(2)
          alphaB = modeBidx(1)

          if( me /= jobdist(gammaB + (alphaB-1) *nbatchesGamma) ) cycle BatchLoop

       else

          if(alphaB == 0)then
             call get_midx(int(me + 1),modeBidx,modeBdim,2)
             gammaB = modeBidx(2)
             alphaB = modeBidx(1)
          else
#ifdef VAR_MPI
             el  = 1
             pos = 1
#ifdef VAR_HAVE_MPI3
             call lsmpi_get_acc(el,jobidx,infpar%master,pos,jobdistw)
             call lsmpi_win_flush(jobdistw,rank = infpar%master, local=.true.)
#else
             call lsmpi_win_lock(infpar%master,jobdistw,'e')
             call lsmpi_get_acc(el,jobidx,infpar%master,pos,jobdistw)
             call lsmpi_win_unlock(infpar%master,jobdistw)
#endif
#endif

             if( jobidx > nbatchesGamma * nbatchesAlpha ) exit BatchLoop

             call get_midx(jobidx,modeBidx,modeBdim,2)
             gammaB = modeBidx(2)
             alphaB = modeBidx(1)

          endif



       endif


       if(alphaB > nbatchesAlpha .or. gammaB > nbatchesGamma)then
          write (*, '("Rank",I3," has invalid job (",I3,"/",I3,",",I3,"/",I3,")")') &
             & me,alphaB,nbatchesAlpha,gammaB,nbatchesGamma
          call lsquit("ERROR(get_mo_integral_par) error in jobassignment",-1)
       endif


       if(DECinfo%PL>2)then
          if(completely_distributed)then
             if( me == 0 )then
                write (*, '("Starting job (",I3,"/",I3,",",I3,"/",I3,")")') &
                   & alphaB,nbatchesAlpha,gammaB,nbatchesGamma
             endif
          else
             write (*, '("Rank",I3," starting job (",I3,"/",I3,",",I3,"/",I3,")")') &
                & me,alphaB,nbatchesAlpha,gammaB,nbatchesGamma
          endif
       endif

       if(DECinfo%ccsolverskip)then
          call random_number(w1)
          call random_number(w2)
       else
       if(.not.completely_distributed)then
          IF(DECinfo%useIchor)THEN
             lg = AOGammabatchinfo(gammaB)%dim               ! Dimension of gamma batch
             fg = AOGammabatchinfo(gammaB)%orbstart          ! First orbital index in gamma batch
             GammaEnd = AOGammabatchinfo(gammaB)%orbEnd      ! Last orbital index in gamma batch
             AOGammaStart = AOGammabatchinfo(gammaB)%AOstart ! First AO batch index in gamma batch
             AOGammaEnd = AOGammabatchinfo(gammaB)%AOEnd     ! Last AO batch index in gamma batch
          ELSE
             lg  = batchdimGamma(gammaB)                     ! Dimension of gamma batch
             fg  = batch2orbGamma(gammaB)%orbindex(1)        ! First index in gamma batch
             biG = batchindexGamma(gammaB)
             bsG = batchsizeGamma(gammaB)
          ENDIF

          IF(DECinfo%useIchor)THEN
             la = AOAlphabatchinfo(alphaB)%dim               ! Dimension of alpha batch
             fa = AOAlphabatchinfo(alphaB)%orbstart          ! First orbital index in alpha batch
             AlphaEnd = AOAlphabatchinfo(alphaB)%orbEnd      ! Last orbital index in alpha batch
             AOAlphaStart = AOAlphabatchinfo(alphaB)%AOstart ! First AO batch index in alpha batch
             AOAlphaEnd = AOAlphabatchinfo(alphaB)%AOEnd     ! Last AO batch index in alpha batch
          ELSE
             la  = batchdimAlpha(alphaB)                              ! Dimension of alpha batch
             fa  = batch2orbAlpha(alphaB)%orbindex(1)                 ! First index in alpha batch
             biA = batchindexAlpha(alphaB)
             bsA = batchsizeAlpha(alphaB)
          ENDIF
          !print '(I3,"have",8I7)',me,lg,fg,biG,bsG,la,fa,biA,bsA
          !call lsmpi_barrier(infpar%lg_comm)

          myload     = myload + la * lg


          call time_start_phase(PHASE_WORK, twall = time_int1 )
          IF(DECinfo%useIchor)THEN
             call MAIN_ICHORERI_DRIVER(DECinfo%output,iprint,Mylsitem%setting,nb,nb,la,lg,&
                  & w1,INTSPEC,FULLRHS,1,nAObatches,1,nAObatches,AOAlphaStart,AOAlphaEnd,&
                  & AOGammaStart,AOGammaEnd,MoTrans,nb,nb,la,lg,NoSymmetry,DECinfo%IntegralThreshold)
          ELSE
             IF(doscreen) Mylsitem%setting%LST_GAB_LHS => DECSCREEN%masterGabLHS
             IF(doscreen) mylsitem%setting%LST_GAB_RHS => DECSCREEN%batchGab(alphaB,gammaB)%p
             
             call II_GET_DECPACKED4CENTER_J_ERI(DECinfo%output,DECinfo%output, Mylsitem%setting, w1,biA,&
                  &biG,bsA,bsG,nb,nb,la,lg,fullRHS,INTSPEC,DECinfo%IntegralThreshold)
          ENDIF
          call time_start_phase(PHASE_WORK, ttot = time_int1 )
          time_int1_tot = time_int1_tot + time_int1


#ifdef VAR_MPI
          if( .not.(collective.or.mem_saving).and.alloc_in_dummy )then
             call lsmpi_win_flush(integral%wi(1),local=.true.)
          endif
#endif



          if(mem_saving)then

#ifdef VAR_MPI


             one => w2(1:onen)
             two => w2(onen+1:onen+twon)
             thr => w2(onen+twon+1:onen+twon+thrn)

             !TODO: introduce OMP in order to speed up the routine
             do t1 = 1, integral%ntpm(1)

                startA = 1 + (t1-1)*integral%tdim(1)
                if(((n1-(t1-1)*n1s)/n1s)>=1)then
                   ndimA=n1s
                else
                   ndimA=mod(n1,n1s)
                endif

                m = nb*la*lg
                n = ndimA
                k = nb
                !call time_start_phase(PHASE_WORK, twall = time_cont1 )
                !call dgemm('t','n',m,n,k,1.0E0_realk,w1,k,trafo1%elm2(1,startA),nb,0.0E0_realk,one,m)
                !call time_start_phase(PHASE_WORK, ttot = time_cont1 )
                !time_cont1_tot = time_cont1_tot + time_cont1

                do t2 = 1, integral%ntpm(2)

                   startB = 1 + (t2-1)*integral%tdim(2)
                   if(((n2-(t2-1)*n2s)/n2s)>=1)then
                      ndimB=n2s
                   else
                      ndimB=mod(n2,n2s)
                   endif

                   m = la*lg*ndimA
                   n = ndimB
                   k = nb
                   !call time_start_phase(PHASE_WORK, twall = time_cont2 )
                   !call dgemm('t','n',m,n,k,1.0E0_realk,one,k,trafo2%elm2(1,startB),nb,0.0E0_realk,two,m)
                   !call time_start_phase(PHASE_WORK, ttot = time_cont2 )
                   !time_cont2_tot = time_cont2_tot + time_cont2

                   do t3 = 1, integral%ntpm(3)

                      startC = 1 + (t3-1)*integral%tdim(3)
                      if(((n3-(t3-1)*n3s)/n3s)>=1)then
                         ndimC=n3s
                      else
                         ndimC=mod(n3,n3s)
                      endif

                      m = lg*ndimA*ndimB
                      n = ndimC
                      k = la
                      !call time_start_phase(PHASE_WORK, twall = time_cont3 )
                      !call dgemm('t','n',m,n,k,1.0E0_realk,two,k,trafo3%elm2(fa,startC),nb,0.0E0_realk,thr,m)
                      !call time_start_phase(PHASE_WORK, ttot = time_cont3 )
                      !time_cont3_tot = time_cont3_tot + time_cont3

                      do t4 = 1, integral%ntpm(4)

                         startD = 1 + (t4-1)*integral%tdim(4)
                         if(((n4-(t4-1)*n4s)/n4s)>=1)then
                            ndimD=n4s
                         else
                            ndimD=mod(n4,n4s)
                         endif

                         m = ndimA*ndimB*ndimC
                         n = ndimD
                         k = lg


                         tilenr=get_cidx([t1,t2,t3,t4],integral%ntpm,integral%mode)

                         bidx = mod(buf_sent,nbuffs)+1

                         bpos = 1 + (bidx-1) * n1s*n2s*n3s*n4s

                         if(alloc_in_dummy .and. buf_sent>=nbuffs)then
                            call lsmpi_wait(req(bidx))
                            buf_done = buf_done + 1
                         endif
    

                         !call dgemm('t','n',m,n,k,1.0E0_realk,thr,k,trafo4%elm2(fg,startD),nb,0.0E0_realk,work(bpos),m)
                         !accumulate TODO, meeds to be optimized
#ifdef VAR_HAVE_MPI3
!                         call tensor_acc_tile(integral,[t1,t2,t3,t4],work(bpos:bpos+m*n-1),m*n,&
!                            &lock_set=.true.,req=req(bidx))
#else
!                         call tensor_acc_tile(integral,tilenr,work(bpos:bpos+m*n-1),m*n,&
!                            &lock_set=.false.)
#endif
                         buf_sent = buf_sent + 1
                      enddo
                   enddo
                enddo
             enddo
#else
             call lsquit("ERROR(get_mo_integral_par):this option is MPI only",-1)
#endif


          else
             ndimA  = n1
             ndimB  = n2
             ndimC  = n3
             ndimD  = n4

             startA = 1
             startB = 1
             startC = 1
             startD = 1

             one => w2
             two => w1
             thr => w2

             !something more sophisticated can be implemented here
             m = nb*la*lg
             n = ndimA
             k = nb
             !call time_start_phase(PHASE_WORK, twall = time_cont1 )
             !call dgemm('t','n',m,n,k,1.0E0_realk,w1,k,trafo1%elm2(1,startA),nb,0.0E0_realk,one,m)
             !call time_start_phase(PHASE_WORK, ttot = time_cont1 )
             !time_cont1_tot = time_cont1_tot + time_cont1

             m = la*lg*ndimA
             n = ndimB
             k = nb
             !call time_start_phase(PHASE_WORK, twall = time_cont2 )
             !call dgemm('t','n',m,n,k,1.0E0_realk,one,k,trafo2%elm2(1,startB),nb,0.0E0_realk,two,m)
             !call time_start_phase(PHASE_WORK, ttot = time_cont2 )
             !time_cont2_tot = time_cont2_tot + time_cont2

             m = lg*ndimA*ndimB
             n = ndimC
             k = la
             !call time_start_phase(PHASE_WORK, twall = time_cont3 )
             !call dgemm('t','n',m,n,k,1.0E0_realk,two,k,trafo3%elm2(fa,startC),nb,0.0E0_realk,thr,m)
             !call time_start_phase(PHASE_WORK, ttot = time_cont3 )
             !time_cont3_tot = time_cont3_tot + time_cont3

             m = ndimA*ndimB*ndimC
             n = ndimD
             k = lg

             !call time_start_phase(PHASE_WORK, twall = time_cont4 )
             !if(collective) then
             !   call dgemm('t','n',m,n,k,1.0E0_realk,thr,k,trafo4%elm1(fg),nb,1.0E0_realk,work,m)
             !else
             !   call dgemm('t','n',m,n,k,1.0E0_realk,thr,k,trafo4%elm1(fg),nb,0.0E0_realk,w1,m)

             !   call time_start_phase( PHASE_COMM )
             !   call tensor_add(integral,1.0E0_realk,w1,wrk=w2,iwrk=w2size)
             !   call time_start_phase( PHASE_WORK )
             !endif
             !call time_start_phase(PHASE_WORK, ttot = time_cont4 )
             !time_cont4_tot = time_cont4_tot + time_cont4
          endif



       else

          !short hand notation
          fg = 1 + (gammaB-1)*MaxActualDimGamma
          lg = nb - fg + 1
          if( lg >= MaxActualDimGamma )then
             lg = MaxActualDimGamma
          endif

          if( lg > bs )then
             gs = bs
          else
             gs = lg
          endif
          
          !call time_start_phase(PHASE_WORK, twall = time_t4fg )
          !call tensor_ainit(t4_fg, [lg,n4], 2, local=local, atype="TDAR", tdims=[gs,n4s])
          !call copy_stripe_from_full_matrix(trafo4%elm1,w1,fg,lg,nb,n4)
          !call tensor_convert(w1,t4_fg)
          !call time_start_phase(PHASE_WORK, ttot = time_t4fg )
          !time_t4fg_tot = time_t4fg_tot + time_t4fg

          !short hand notation
          fa = 1 + (alphaB-1)*MaxActualDimAlpha
          la = nb - fa + 1
          if( la >= MaxActualDimAlpha )then
             la = MaxActualDimAlpha
          endif

          if( la > bs )then
             as = bs
          else
             as = la
          endif

          myload = myload + la * lg

          !call time_start_phase(PHASE_WORK, twall = time_t3fa )
          !call tensor_ainit(t3_fa, [la,n3], 2, local=local, atype="TDAR", tdims=[as,n3s])
          !call copy_stripe_from_full_matrix(trafo3%elm1,w1,fa,la,nb,n3)
          !call tensor_convert(w1,t3_fa)
          !call time_start_phase(PHASE_WORK, ttot = time_t3fa )
          !time_t3fa_tot = time_t3fa_tot + time_t3fa

          call time_start_phase(PHASE_WORK, twall = time_int1 )
          call tensor_ainit(Cint, [nb,nb,la,lg], 4, local=local, atype="TDAR", tdims=[bs,bs,as,gs])
          do i = 1, Cint%nlti

             call get_midx(Cint%ti(i)%gt,starts,Cint%ntpm,Cint%mode)

             ndimA  = Cint%ti(i)%d(1)
             ndimB  = Cint%ti(i)%d(2)
             ndimC  = Cint%ti(i)%d(3)
             ndimD  = Cint%ti(i)%d(4)

             startA = 1  + (starts(1)-1)*Cint%tdim(1)
             startB = 1  + (starts(2)-1)*Cint%tdim(2)
             startC = fa + (starts(3)-1)*Cint%tdim(3)
             startD = fg + (starts(4)-1)*Cint%tdim(4)

             call II_GET_ERI_INTEGRALBLOCK_INQUIRE(DECinfo%output,DECinfo%output,Mylsitem%setting,&
                & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
                & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC)

             call II_GET_ERI_INTEGRALBLOCK(DECinfo%output,DECinfo%output,Mylsitem%setting,&
                  & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
                  & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC,Cint%ti(i)%t,w1,&
                  & DECinfo%IntegralThreshold,DECinfo%useIchor)

          enddo
          call time_start_phase(PHASE_WORK, ttot = time_int1 )
          time_int1_tot = time_int1_tot + time_int1

          !call print_norm(Cint,"Integral",print_on_rank=0)

          call time_start_phase(PHASE_WORK, twall = time_cont1 )
          call tensor_ainit( int1, [nb,la,lg,n1], 4, local=local, atype="TDAR", tdims=[bs,as,gs,n1s] )
          order4 = [2,3,4,1]
          call tensor_contract( 1.0E0_realk, t1_par,Cint,[1],[1],1,0.0E0_realk, int1, order4, &
             & force_sync=.true.,wrk=w1,iwrk=w1size)
          call time_start_phase(PHASE_WORK, ttot = time_cont1 )
          time_cont1_tot = time_cont1_tot + time_cont1

          !call print_norm(int1,"int1",print_on_rank=0)

          call time_start_phase(PHASE_WORK, twall = time_cont2 )
          call tensor_ainit( int2, [la,lg,n1,n2], 4, local=local, atype="TDAR", tdims=[as,gs,n1s,n2s] )
          call tensor_free( Cint )
          order4 = [2,3,4,1]
          call tensor_contract( 1.0E0_realk, t2_par,int1,[1],[1],1,0.0E0_realk, int2, order4, &
             & force_sync=.true.,wrk=w1,iwrk=w1size)
          call time_start_phase(PHASE_WORK, ttot = time_cont2 )
          time_cont2_tot = time_cont2_tot + time_cont2

          !call print_norm(int2,"int2",print_on_rank=0)

          call time_start_phase(PHASE_WORK, twall = time_cont3 )
          call tensor_ainit( int3, [lg,n1,n2,n3], 4, local=local, atype="TDAR", tdims=[gs,n1s,n2s,n3s] )
          call tensor_free(int1)
          order4 = [2,3,4,1]
          call tensor_contract( 1.0E0_realk, t3_fa,int2,[1],[1],1,0.0E0_realk, int3, order4, &
             & force_sync=.true.,wrk=w1,iwrk=w1size)
          call time_start_phase(PHASE_WORK, ttot = time_cont3 )
          time_cont3_tot = time_cont3_tot + time_cont3

          !call print_norm(int3,"int3",print_on_rank=0)

          call time_start_phase(PHASE_WORK, twall = time_cont4 )
          call tensor_free(int2)
          order4 = [2,3,4,1]
          call tensor_contract( 1.0E0_realk, t4_fg,int3,[1],[1],1,1.0E0_realk, integral, order4, &
             & force_sync=.true.,wrk=w1,iwrk=w1size)
          call time_start_phase(PHASE_WORK, ttot = time_cont4 )
          time_cont4_tot = time_cont4_tot + time_cont4

          !call print_norm(integral,"integral",print_on_rank=0)

          call tensor_free( int3 )

          call tensor_free( t3_fa )
          call tensor_free( t4_fg )
       endif
       endif

    enddo BatchLoop

    call time_phases_get_diff(current_wt=phase_cntrs)
    call time_start_phase( PHASE_WORK, ttot = tot_intloop )

    ! Free integral stuff
    ! *******************
    if( .not. completely_distributed )then

       IF(DECinfo%useIchor)THEN
          call FREE_SCREEN_ICHORERI()
          call mem_dealloc(AOGammabatchinfo)
          call mem_dealloc(AOAlphabatchinfo)
       ELSE
          nullify(Mylsitem%setting%LST_GAB_LHS)
          nullify(Mylsitem%setting%LST_GAB_RHS)
          call free_decscreen(DECSCREEN)
          
          ! Free gamma stuff
          call mem_dealloc(orb2batchGamma)
          call mem_dealloc(batchdimGamma)
          call mem_dealloc(batchsizeGamma)
          call mem_dealloc(batchindexGamma)
          do i=1,nbatchesGamma
             call mem_dealloc(batch2orbGamma(i)%orbindex)
             batch2orbGamma(i)%orbindex => null()
          end do
          call mem_dealloc(batch2orbGamma)
          
          ! Free alpha stuff
          call mem_dealloc(orb2batchAlpha)
          call mem_dealloc(batchdimAlpha)
          call mem_dealloc(batchsizeAlpha)
          call mem_dealloc(batchindexAlpha)
          do i=1,nbatchesAlpha
             call mem_dealloc(batch2orbAlpha(i)%orbindex)
             batch2orbAlpha(i)%orbindex => null()
          end do
          call mem_dealloc(batch2orbAlpha)
       ENDIF

    else

       mylsitem%setting%SCHEME%CS_SCREEN = save_cs_screen
       mylsitem%setting%SCHEME%PS_SCREEN = save_ps_screen
       call tensor_free( t1_par )
       call tensor_free( t2_par )

    endif


#ifdef VAR_MPI
    if(.not.collective .and. alloc_in_dummy)then
       if(mem_saving)then

          do t1 = buf_done+1, buf_sent
             bidx = mod(t1-1,nbuffs)+1
             call lsmpi_wait(req(bidx))
          enddo

          call mem_dealloc(req)

       endif

       call tensor_unlock_wins(integral, all_nodes = .true. )

    endif

    call time_start_phase( PHASE_IDLE )
    call lsmpi_barrier(infpar%lg_comm)

    if(collective)then
       call time_start_phase( PHASE_COMM )
       call lsmpi_allreduce(work,(i8*n1)*n2*n3*n4,infpar%lg_comm)
       call time_start_phase( PHASE_WORK )
       call tensor_convert(work,integral, wrk = w1, iwrk = w1size   )
    endif

#else

    call time_start_phase( PHASE_WORK )
    call tensor_convert(work,integral, wrk = w1, iwrk = w1size )

#endif


    if(collective.or.mem_saving)then
       if( use_bg_buf )then
          call mem_pseudo_dealloc( work )
       else
          call mem_dealloc( work )
       endif
    endif
    if( use_bg_buf )then
       call mem_pseudo_dealloc( w2 )
       call mem_pseudo_dealloc( w1 )
    else
       call mem_dealloc( w2 )
       call mem_dealloc( w1 )
    endif

    if(DECinfo%ccsolverskip)then
       call tensor_random(integral)
    endif


    if(.not.dynamic_load)then
       call mem_dealloc(jobdist)
    else
#ifdef VAR_MPI
#ifdef VAR_HAVE_MPI3
       call lsmpi_win_unlock_all(jobdistw)
#endif
       call lsmpi_win_free(jobdistw)
       call mem_dealloc(jobdist,jobdistc)
#endif
    endif

    !TIMING INFORMATION
    if(DECinfo%PL>2)then

       tot_intloop_min    = tot_intloop 
       time_t4fg_tot_min  = time_t4fg_tot   
       time_t3fa_tot_min  = time_t3fa_tot   
       time_int1_tot_min  = time_int1_tot   
       time_cont1_tot_min = time_cont1_tot   
       time_cont2_tot_min = time_cont2_tot   
       time_cont3_tot_min = time_cont3_tot   
       time_cont4_tot_min = time_cont4_tot   

#ifdef VAR_MPI
       call lsmpi_reduce_realk_min( tot_intloop_min   , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_t4fg_tot_min , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_t3fa_tot_min , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_int1_tot_min , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_cont1_tot_min, infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_cont2_tot_min, infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_cont3_tot_min, infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_cont4_tot_min, infpar%master, infpar%lg_comm )
#endif

       tot_intloop_max    = tot_intloop 
       time_t4fg_tot_max  = time_t4fg_tot   
       time_t3fa_tot_max  = time_t3fa_tot   
       time_int1_tot_max  = time_int1_tot   
       time_cont1_tot_max = time_cont1_tot   
       time_cont2_tot_max = time_cont2_tot   
       time_cont3_tot_max = time_cont3_tot   
       time_cont4_tot_max = time_cont4_tot   

#ifdef VAR_MPI
       call lsmpi_reduce_realk_max( tot_intloop_max   , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_t4fg_tot_max , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_t3fa_tot_max , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_int1_tot_max , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_cont1_tot_max, infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_cont2_tot_max, infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_cont3_tot_max, infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_cont4_tot_max, infpar%master, infpar%lg_comm )

       call lsmpi_local_reduction( tot_intloop   , infpar%master )
       call lsmpi_local_reduction( time_t4fg_tot , infpar%master )
       call lsmpi_local_reduction( time_t3fa_tot , infpar%master )
       call lsmpi_local_reduction( time_int1_tot , infpar%master )
       call lsmpi_local_reduction( time_cont1_tot, infpar%master )
       call lsmpi_local_reduction( time_cont2_tot, infpar%master )
       call lsmpi_local_reduction( time_cont3_tot, infpar%master )
       call lsmpi_local_reduction( time_cont4_tot, infpar%master )

       call lsmpi_local_reduction(phase_cntrs,nphases,infpar%master)
#endif
       unlock_time   = time_lsmpi_win_unlock - unlock_time
       waiting_time  = time_lsmpi_wait       - waiting_time
       flushing_time = time_lsmpi_win_flush  - flushing_time

       unlock_time_min    = unlock_time
       waiting_time_min   = waiting_time      
       flushing_time_min  = flushing_time 

       unlock_time_max    = unlock_time
       waiting_time_max   = waiting_time      
       flushing_time_max  = flushing_time 

#ifdef VAR_MPI
       call lsmpi_reduce_realk_min( unlock_time_min   , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( waiting_time_min  , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( flushing_time_min , infpar%master, infpar%lg_comm )

       call lsmpi_reduce_realk_max( unlock_time_max   , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( waiting_time_max  , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( flushing_time_max , infpar%master, infpar%lg_comm )

       call lsmpi_local_reduction( unlock_time   , infpar%master )
       call lsmpi_local_reduction( waiting_time  , infpar%master )
       call lsmpi_local_reduction( flushing_time , infpar%master )
#endif

       time_w_min = phase_cntrs( PHASE_WORK_IDX )
       time_c_min = phase_cntrs( PHASE_COMM_IDX )
       time_i_min = phase_cntrs( PHASE_IDLE_IDX )

       time_w_max = phase_cntrs( PHASE_WORK_IDX )
       time_c_max = phase_cntrs( PHASE_COMM_IDX )
       time_i_max = phase_cntrs( PHASE_IDLE_IDX )

#ifdef VAR_MPI
       call lsmpi_reduce_realk_min( time_w_min , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_c_min , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_i_min , infpar%master, infpar%lg_comm )

       call lsmpi_reduce_realk_max( time_w_max , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_c_max , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_i_max , infpar%master, infpar%lg_comm )

       call lsmpi_local_reduction(phase_cntrs,nphases,infpar%master)
#endif

       if(master)then
          write(*,'("INTEGRAL total time               ",g10.3,g10.3,g10.3)')&
             & tot_intloop_max     ,      tot_intloop      /dble(nnod),tot_intloop_min 
          write(*,'("INTEGRAL time_t4fg_tot           ",g10.3,g10.3,g10.3,g10.3)')&
             & time_t4fg_tot_max  ,  time_t4fg_tot   /dble(nnod),time_t4fg_tot_min  ,  time_t4fg_tot   / tot_intloop
          write(*,'("INTEGRAL time_t3fa_tot           ",g10.3,g10.3,g10.3,g10.3)')&
             & time_t3fa_tot_max  ,  time_t3fa_tot   /dble(nnod),time_t3fa_tot_min  ,  time_t3fa_tot   / tot_intloop
          write(*,'("INTEGRAL time_int1_tot            ",g10.3,g10.3,g10.3,g10.3)')&
             & time_int1_tot_max   ,  time_int1_tot    /dble(nnod),time_int1_tot_min   ,  time_int1_tot    / tot_intloop
          write(*,'("INTEGRAL time_cont1_tot           ",g10.3,g10.3,g10.3,g10.3)')&
             & time_cont1_tot_max  ,  time_cont1_tot   /dble(nnod),time_cont1_tot_min  ,  time_cont1_tot   / tot_intloop
          write(*,'("INTEGRAL time_cont2_tot           ",g10.3,g10.3,g10.3,g10.3)')&
             & time_cont2_tot_max  ,  time_cont2_tot   /dble(nnod),time_cont2_tot_min  ,  time_cont2_tot   / tot_intloop
          write(*,'("INTEGRAL time_cont3_tot           ",g10.3,g10.3,g10.3,g10.3)')&
             & time_cont3_tot_max  ,  time_cont3_tot   /dble(nnod),time_cont3_tot_min  ,  time_cont3_tot   / tot_intloop
          write(*,'("INTEGRAL time_cont4_tot           ",g10.3,g10.3,g10.3,g10.3)')&
             & time_cont4_tot_max  ,  time_cont4_tot   /dble(nnod),time_cont4_tot_min  ,  time_cont4_tot   / tot_intloop
          write(*,'("INTEGRAL time in lsmpi_win_unlock ",g10.3,g10.3,g10.3,g10.3)')&
             & unlock_time_max, unlock_time/dble(nnod),unlock_time_min,          unlock_time   / tot_intloop
          write(*,'("INTEGRAL time in lsmpi_wait       ",g10.3,g10.3,g10.3,g10.3)')&
             & waiting_time_max,   waiting_time  /dble(nnod),waiting_time_min,   waiting_time  / tot_intloop
          write(*,'("INTEGRAL time in lsmpi_win_flush  ",g10.3,g10.3,g10.3,g10.3)')&
             & flushing_time_max,  flushing_time /dble(nnod),flushing_time_min,  flushing_time / tot_intloop
          write(*,'("INTEGRAL time WORK                ",g10.3,g10.3,g10.3,g10.3)')&
             & time_w_max,phase_cntrs(PHASE_WORK_IDX)/dble(nnod),time_w_min,phase_cntrs(PHASE_WORK_IDX)/tot_intloop
          write(*,'("INTEGRAL time COMM                ",g10.3,g10.3,g10.3,g10.3)')&
             & time_c_max,phase_cntrs(PHASE_COMM_IDX)/dble(nnod),time_c_min,phase_cntrs(PHASE_COMM_IDX)/tot_intloop
          write(*,'("INTEGRAL time IDLE                ",g10.3,g10.3,g10.3,g10.3)')&
             & time_i_max,phase_cntrs(PHASE_IDLE_IDX)/dble(nnod),time_i_min,phase_cntrs(PHASE_IDLE_IDX)/tot_intloop
       endif
    endif



    if(DECinfo%PL>2)then
       call print_norm(integral," NORM of the integral :",print_=(me==0))
    endif

    if(.not.local)then
       integral%access_type = AT_MASTER_ACCESS
       !trafo1%access_type = AT_MASTER_ACCESS
       !trafo2%access_type = AT_MASTER_ACCESS
       !trafo3%access_type = AT_MASTER_ACCESS
       !trafo4%access_type = AT_MASTER_ACCESS
    endif



  end subroutine get_integrals_par

  !> ----------------------------------------------------------------
  !> \brief Service function to calculte MO integrals batched in all 
  !>        four indices 
  !> ON INPUT
  !>            trafo1-4        - transformation matrices 
  !>            mylsitem        - 
  !>            INTSPEC         -
  !>            local           -
  !>            collective      -
  !> ON OUTPUT
  !>            integral        - MO integrals batched 
  !> \author Dmytro Bykov
  !> \date   DEC 2015
  !> ----------------------------------------------------------------
  subroutine get_4_batched_mo_int_par(integral,&
                                      &trafo1,trafo2,trafo3,trafo4,&
                                      &mylsitem,&
                                      &INTSPEC,&
                                      &local,&
                                      &collective)

    implicit none

    !INPUT
    !*******************
    type(tensor),intent(inout)  :: trafo1,trafo2,trafo3,trafo4
    type(lsitem), intent(inout) :: mylsitem
    character, intent(inout)    :: INTSPEC(5)
    logical, intent(in) :: local
    logical, intent(inout) :: collective
    
    !OUTPUT
    !*******************
    type(tensor),intent(inout)  :: integral

    !LOCAL INTERMEDIATES
    !*******************
    !Integral stuff
    logical :: save_cs_screen, save_ps_screen
    integer :: alphaB,gammaB,dimAlpha,dimGamma
    integer :: dim1,dim2,dim3,MinAObatch
    integer :: GammaStart, GammaEnd, AlphaStart, AlphaEnd
    integer :: iorb,nthreads
    integer :: idx,nb,n1,n2,n3,n4,fa,fg,la,lg,i,k,myload,nba,nbg,biA,biG,bsA,bsG
    logical :: FoundInMem,doscreen
    type(DecAObatchinfo),pointer :: AOGammabatchinfo(:)
    type(DecAObatchinfo),pointer :: AOAlphabatchinfo(:)
    integer :: iAO,nAObatches,AOGammaStart,AOGammaEnd,AOAlphaStart,AOAlphaEnd,iprint
    logical :: MoTrans, NoSymmetry,SameMol
    type(batchtoorb), pointer :: batch2orbAlpha(:)
    type(batchtoorb), pointer :: batch2orbGamma(:)
    Character(80)        :: FilenameCS,FilenamePS
    Character(80),pointer:: BatchfilenamesCS(:,:)
    Character(80),pointer:: BatchfilenamesPS(:,:)
    integer, pointer :: orb2batchAlpha(:), batchsizeAlpha(:), batchindexAlpha(:)
    integer, pointer :: orb2batchGamma(:), batchsizeGamma(:), batchindexGamma(:)
    TYPE(DECscreenITEM)  :: DecScreen
    integer, pointer :: batchdimAlpha(:),batchdimGamma(:)
    logical :: fullRHS
    integer :: MaxAllowedDimAlpha,MaxActualDimAlpha,nbatchesAlpha
    integer :: MaxAllowedDimGamma,MaxActualDimGamma,nbatchesGamma
    real(realk), pointer :: w1(:),w2(:)
    real(realk) :: MemFree,nrm, MemToUse
    integer(kind=long) :: maxsize, addsize
    logical :: master
    integer(kind=ls_mpik) :: me, nnod
    integer               :: lenI2, modeBidx(2), modeBdim(2), el,jobidx,pos, bidx, bpos
    integer, pointer      :: jobdist(:)
    type(c_ptr)           :: jobdistc
    integer(kind=ls_mpik) :: jobdistw
    real(realk), pointer :: work(:)
    integer(kind=long) :: w1size, w2size
    real(realk), parameter :: fraction_of = 0.8E0_realk
    logical :: dynamic_load,completely_distributed, use_bg_buf, mem_saving
    integer :: nbuffs
    type(tensor) :: Cint, int1, int2, int3, t1_par, t2_par, t3_fa, t4_fg
    integer :: ndimA,  ndimB,  ndimC,  ndimD
    integer :: ndimAs, ndimBs, ndimCs, ndimDs
    integer :: startA, startB, startC, startD
    integer :: dims(4), tdim(4), starts(4), order4(4), buf_done, buf_sent, tilenr
    integer :: bs,as,gs,n1s,n2s,n3s,n4s, inc,b,e,m,n,t1,t2,t3,t4, scheme
    real(realk), pointer :: one(:),two(:),thr(:)
    integer              :: onen,  twon,  thrn
    integer(kind=8) :: nbu
    real(realk) :: tot_intloop,         tot_intloop_min,     tot_intloop_max
    real(realk) :: time_t4fg_tot_max,   time_t4fg_tot_min,   time_t4fg_tot,    time_t4fg 
    real(realk) :: time_t3fa_tot_max,   time_t3fa_tot_min,   time_t3fa_tot,    time_t3fa
    real(realk) :: time_int1_tot_max,   time_int1_tot_min,   time_int1_tot ,   time_int1
    real(realk) :: time_cont1_tot_max,  time_cont1_tot_min,  time_cont1_tot,   time_cont1 
    real(realk) :: time_cont2_tot_max,  time_cont2_tot_min,  time_cont2_tot,   time_cont2
    real(realk) :: time_cont3_tot_max,  time_cont3_tot_min,  time_cont3_tot,   time_cont3
    real(realk) :: time_cont4_tot_max,  time_cont4_tot_min,  time_cont4_tot,   time_cont4
    real(realk) :: phase_cntrs(nphases), total_integral_time
    real(realk) :: flushing_time, flushing_time_min, flushing_time_max 
    real(realk) :: unlock_time,   unlock_time_min,   unlock_time_max
    real(realk) :: waiting_time,  waiting_time_min,  waiting_time_max
    real(realk) :: time_w_min, time_w_max
    real(realk) :: time_c_min, time_c_max
    real(realk) :: time_i_min, time_i_max
    integer(kind=ls_mpik),pointer :: req(:)
#ifdef VAR_MPI
    integer(kind=ls_mpik), parameter :: mode = MPI_MODE_NOCHECK
#endif

    call time_start_phase( PHASE_WORK, twall = total_integral_time )

    master        = .true.
    me            = 0
    nnod          = 1
    dynamic_load  = DECinfo%dyn_load
    unlock_time   = 0.0E0_realk 
    waiting_time  = 0.0E0_realk
    flushing_time = 0.0E0_realk
#ifdef VAR_MPI
    master        = (infpar%lg_mynum == infpar%master)
    me            = infpar%lg_mynum
    nnod          = infpar%lg_nodtot
    unlock_time   = time_lsmpi_win_unlock 
    waiting_time  = time_lsmpi_wait
    flushing_time = time_lsmpi_win_flush
#endif
    completely_distributed = .false.
    if(.not.local)then
       nbuffs         = integral%ntpm(4)
    else
       nbuffs         = 2
    endif
    time_t4fg_tot  = 0.0E0_realk
    time_t3fa_tot  = 0.0E0_realk
    time_cont1_tot = 0.0E0_realk
    time_int1_tot  = 0.0E0_realk
    time_cont2_tot = 0.0E0_realk
    time_cont3_tot = 0.0E0_realk
    time_cont4_tot = 0.0E0_realk


    nb = trafo1%dims(1)
    n1 = trafo1%dims(2)
    n2 = trafo2%dims(2)
    n3 = trafo3%dims(2)
    n4 = trafo4%dims(2)
    !Get default splits, they should never be the ones used later
    n1s = get_split_scheme_0(n1)
    n2s = get_split_scheme_0(n2)
    n3s = get_split_scheme_0(n3)
    n4s = get_split_scheme_0(n4)

    !If the dim in the trafo matrix corresponds to the trafo dim then the
    !segmets are set to the same lengths. Same dimensions are required to
    !have the same segmenting, therefore it may be overwritten several times
    do i = 1, integral%mode
       if(integral%dims(i) == n1) n1s = integral%tdim(i)
       if(integral%dims(i) == n2) n2s = integral%tdim(i)
       if(integral%dims(i) == n3) n3s = integral%tdim(i)
       if(integral%dims(i) == n4) n4s = integral%tdim(i)
    enddo

    if( integral%dims(1) /= n1 .or. integral%dims(2) /= n2 .or. &
         & integral%dims(3) /= n3 .or. integral%dims(4) /= n4)then
       call lsquit("ERROR(get_mo_integral_par)wrong dimensions of the integrals&
            & or the transformation matrices",-1)
    endif
    bs = get_split_scheme_0(nb)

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
       doscreen                 = MyLsItem%setting%scheme%cs_screen.OR.MyLsItem%setting%scheme%ps_screen
       nullify(orb2batchAlpha)
       nullify(batchdimAlpha)
       nullify(batchsizeAlpha)
       nullify(batch2orbAlpha)
       nullify(batchindexAlpha)
       nullify(orb2batchGamma)
       nullify(batchdimGamma)
       nullify(batchsizeGamma)
       nullify(batch2orbGamma)
       nullify(batchindexGamma)
    ENDIF
#ifdef VAR_MPI
    if(master)then
       call time_start_phase( PHASE_COMM )
       if(.not.local)call wake_slaves_for_simple_mo(integral,trafo1,trafo2,trafo3,&
            &trafo4,mylsitem,collective)
       call time_start_phase( PHASE_WORK )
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
       
       MemToUse = MemFree * fraction_of
       if( use_bg_buf )then
          MemToUse = MemToUse + (dble(nbu)*8.0E0_realk)/(1024.0E0_realk**3)
       endif

       if(DECinfo%PL>3)then
          write(*,'("CC integrals: operating with ",g9.2,"GB")')MemToUse
       endif

       call get_max_batch_and_scheme_ccintegral(maxsize,MinAObatch,scheme,MaxAllowedDimAlpha,MaxAllowedDimGamma,&
       & n1,n2,n3,n4,n1s,n2s,n3s,n4s,nb,bs,nbuffs,nbu,MyLsItem%setting,MemToUse,use_bg_buf)

       if(DECinfo%PL>2)then
          print *,"INFO(get_mo_integral_par): Requesting scheme:",scheme
          print *,"INFO(get_mo_integral_par): with Alpha:",MaxAllowedDimAlpha," Gamma:",MaxAllowedDimGamma
       endif
    endif


    if(.not.local)then
       integral%access_type = AT_ALL_ACCESS
       trafo1%access_type   = AT_ALL_ACCESS
       trafo2%access_type   = AT_ALL_ACCESS
       trafo3%access_type   = AT_ALL_ACCESS
       trafo4%access_type   = AT_ALL_ACCESS
#ifdef VAR_MPI
       call time_start_phase( PHASE_COMM )
       call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
       call ls_mpi_buffer(MaxAllowedDimAlpha,infpar%master)
       call ls_mpi_buffer(MaxAllowedDimGamma,infpar%master)
       call ls_mpi_buffer(scheme,infpar%master)
       call ls_mpi_buffer(nbuffs,infpar%master)
       call ls_mpi_buffer(INTSPEC,5,infpar%master)
       call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
       call time_start_phase( PHASE_WORK )
#endif
    endif


    select case(scheme)
    case(0)
       collective             = .true.
       mem_saving             = .false.
       completely_distributed = .false.
    case(1)
       collective             = .false.
       mem_saving             = .false.
       completely_distributed = .false.
    case(2)
       collective             = .false.
       mem_saving             = .true.
       completely_distributed = .false.
    case(3)
       collective             = .false.
       mem_saving             = .false.
       completely_distributed = .true.
    end select

    if(completely_distributed) then
       dynamic_load = .false.
       if( collective ) call lsquit("ERROR(get_mo_integral_par)&
       & completly_distributed and collective is impossible",-1)
    endif

    if(.not.completely_distributed)then
       ! ************************************************
       ! * Determine batch information for Gamma batch  *
       ! ************************************************
       IF(DECinfo%useIchor)THEN
          iAO = 4 !Gamma is the 4. Center of the 4 center two electron coulomb integral
          !Determine how many batches of AOS based on the MaxAllowedDimGamma, the requested
          !size of the AO batches. iAO is the center that the batching should occur on. 
          !'R'  !Specifies that it is the Regular AO basis that should be batched 
          call determine_Ichor_nbatchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimGamma,&
               & nbatchesGamma,DECinfo%output)
          call mem_alloc(AOGammabatchinfo,nbatchesGamma)
          !Construct the batches of AOS based on the MaxAllowedDimGamma, the requested
          !size of the AO batches - MaxAllowedDimGamma must be unchanged since the call 
          !to determine_Ichor_nbatchesofAOS
          !MaxActualDimGamma is an output parameter indicating How big the biggest batch was, 
          !So MaxActualDimGamma must be less og equal to MaxAllowedDimGamma
          call determine_Ichor_batchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimGamma,&
               & nbatchesGamma,AOGammabatchinfo,MaxActualDimGamma,DECinfo%output)
       ELSE
          ! Orbital to batch information
          ! ----------------------------
          call mem_alloc(orb2batchGamma,nb)
          call build_batchesofAOS(DECinfo%output,mylsitem%setting,MaxAllowedDimGamma,&
               & nb,MaxActualDimGamma,batchsizeGamma,batchdimGamma,batchindexGamma,&
               &nbatchesGamma,orb2BatchGamma,'R')
       ENDIF

       if(master.and.DECinfo%PL>1)write(DECinfo%output,*) 'BATCH: Number of Gamma batches   = ', nbatchesGamma,&
          & 'with maximum size',MaxActualDimGamma

       IF(.NOT.DECinfo%useIchor)THEN
          ! Translate batchindex to orbital index
          ! -------------------------------------
          call mem_alloc(batch2orbGamma,nbatchesGamma)
          do idx=1,nbatchesGamma
             call mem_alloc(batch2orbGamma(idx)%orbindex,batchdimGamma(idx))
             batch2orbGamma(idx)%orbindex = 0
             batch2orbGamma(idx)%norbindex = 0
          end do
          do iorb=1,nb
             idx = orb2batchGamma(iorb)
             batch2orbGamma(idx)%norbindex = batch2orbGamma(idx)%norbindex+1
             K = batch2orbGamma(idx)%norbindex
             batch2orbGamma(idx)%orbindex(K) = iorb
          end do
       ENDIF

       ! ************************************************
       ! * Determine batch information for Alpha batch  *
       ! ************************************************

       IF(DECinfo%useIchor)THEN
          iAO = 3 !Alpha is the 3. Center of the 4 center two electron coulomb integral
          !Determine how many batches of AOS based on the MaxAllowedDimAlpha, the requested
          !size of the AO batches. iAO is the center that the batching should occur on. 
          !'R'  !Specifies that it is the Regular AO basis that should be batched 
          call determine_Ichor_nbatchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimAlpha,&
               & nbatchesAlpha,DECinfo%output)
          call mem_alloc(AOAlphabatchinfo,nbatchesAlpha)
          !Construct the batches of AOS based on the MaxAllowedDimAlpha, the requested
          !size of the AO batches - MaxAllowedDimAlpha must be unchanged since the call 
          !to determine_Ichor_nbatchesofAOS
          !MaxActualDimAlpha is an output parameter indicating How big the biggest batch was, 
          !So MaxActualDimAlpha must be less og equal to MaxAllowedDimAlpha
          call determine_Ichor_batchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimAlpha,&
               & nbatchesAlpha,AOAlphabatchinfo,MaxActualDimAlpha,DECinfo%output)
       ELSE
          ! Orbital to batch information
          ! ----------------------------
          call mem_alloc(orb2batchAlpha,nb)
          call build_batchesofAOS(DECinfo%output,mylsitem%setting,MaxAllowedDimAlpha,&
               & nb,MaxActualDimAlpha,batchsizeAlpha,batchdimAlpha,batchindexAlpha,nbatchesAlpha,orb2BatchAlpha,'R')
       ENDIF

       if(master.and.DECinfo%PL>1)write(DECinfo%output,*) 'BATCH: Number of Alpha batches   = ', nbatchesAlpha&
          &, 'with maximum size',MaxActualDimAlpha

       IF(.NOT.DECinfo%useIchor)THEN
          ! Translate batchindex to orbital index
          ! -------------------------------------
          call mem_alloc(batch2orbAlpha,nbatchesAlpha)
          do idx=1,nbatchesAlpha
             call mem_alloc(batch2orbAlpha(idx)%orbindex,batchdimAlpha(idx) )
             batch2orbAlpha(idx)%orbindex = 0
             batch2orbAlpha(idx)%norbindex = 0
          end do
          do iorb=1,nb
             idx = orb2batchAlpha(iorb)
             batch2orbAlpha(idx)%norbindex = batch2orbAlpha(idx)%norbindex+1
             K = batch2orbAlpha(idx)%norbindex
             batch2orbAlpha(idx)%orbindex(K) = iorb
          end do
       ENDIF
    else

       MaxActualDimAlpha = MaxAllowedDimAlpha
       MaxActualDimGamma = MaxAllowedDimGamma
       save_cs_screen = mylsitem%setting%SCHEME%CS_SCREEN
       save_ps_screen = mylsitem%setting%SCHEME%PS_SCREEN
       mylsitem%setting%SCHEME%CS_SCREEN = .FALSE.
       mylsitem%setting%SCHEME%PS_SCREEN = .FALSE.
       doscreen = mylsitem%setting%SCHEME%CS_SCREEN.OR.mylsitem%setting%SCHEME%PS_SCREEN


       call tensor_ainit( t1_par, [nb,n1], 2, local=local, atype="TDAR", tdims=[bs,n1s] )
       call tensor_convert(trafo1%elm1,t1_par)
       call tensor_ainit( t2_par, [nb,n2], 2, local=local, atype="TDAR", tdims=[bs,n2s] )
       call tensor_convert(trafo2%elm1,t2_par)

       nbatchesAlpha = nb / MaxActualDimAlpha
       if( mod( nb, MaxActualDimAlpha ) > 0 ) nbatchesAlpha = nbatchesAlpha + 1
       nbatchesGamma = nb / MaxActualDimGamma
       if( mod( nb, MaxActualDimGamma ) > 0 ) nbatchesGamma = nbatchesGamma + 1

    endif

    w1size=get_work_array_size(1,n1,n2,n3,n4,n1s,n2s,n3s,n4s,nb,bs,MaxActualDimAlpha,MaxActualDimGamma,&
       & scheme,nbuffs,MyLsItem%setting)
    w2size=get_work_array_size(2,n1,n2,n3,n4,n1s,n2s,n3s,n4s,nb,bs,MaxActualDimAlpha,MaxActualDimGamma,&
       & scheme,nbuffs,MyLsItem%setting)

    onen = (n1s*nb)*MaxActualDimAlpha*MaxActualDimGamma
    twon = (n1s*n2s)*MaxActualDimAlpha*MaxActualDimGamma
    thrn = (n1s*n2s)*n3s*MaxActualDimGamma

    maxsize = w1size + w2size
    addsize = 0
    if( collective ) addsize = (i8*n1)*n2*n3*n4
    if( mem_saving ) addsize = nbuffs*(i8*n1s)*n2s*n3s*n4s
    maxsize = maxsize + addsize
    
    if(master)then
       print *,"INFO(get_mo_integral_par): Getting Alpha:",MaxActualDimGamma," Gamma:",MaxActualDimGamma
       print *,"INFO(get_mo_integral_par): with elements:",maxsize,"in buffer",nbu
    endif

    if( use_bg_buf ) then
       if(maxsize > nbu) then
          print *, "Warning(get_mo_integral_par):  This should not happen, if the memory counting is correct&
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

    if(collective.or.mem_saving)then

       if(mem_saving)call mem_alloc(req,nbuffs)

       if( use_bg_buf ) then
          call mem_pseudo_alloc(work,addsize)
       else
          call mem_alloc(work,addsize)
       endif

       work = 0.0E0_realk

    endif


    ! ************************************************
    ! *  precalculate the full schreening matrix     *
    ! ************************************************
    if(.not.completely_distributed)then
       IF(DECinfo%useIchor)THEN
          !Calculate Screening integrals 
          SameMOL = .TRUE. !Specifies same molecule on all centers 
          call SCREEN_ICHORERI_DRIVER(DECinfo%output,iprint,mylsitem%setting,INTSPEC,SameMOL)
       ELSE
          ! This subroutine builds the full screening matrix.
          call II_precalc_DECScreenMat(DECscreen,DECinfo%output,6,mylsitem%setting,&
               & nbatchesAlpha,nbatchesGamma,INTSPEC,DECinfo%IntegralThreshold)
          if(mylsitem%setting%scheme%cs_screen .OR. mylsitem%setting%scheme%ps_screen)THEN
             call II_getBatchOrbitalScreen(DecScreen,mylsitem%setting,&
                  & nb,nbatchesAlpha,nbatchesGamma,&
                  & batchsizeAlpha,batchsizeGamma,batchindexAlpha,batchindexGamma,&
                  & batchdimAlpha,batchdimGamma,INTSPEC,DECinfo%output,DECinfo%output)
             call II_getBatchOrbitalScreenK(DecScreen,mylsitem%setting,&
                  & nb,nbatchesAlpha,nbatchesGamma,batchsizeAlpha,batchsizeGamma,&
                  & batchindexAlpha,batchindexGamma,&
                  & batchdimAlpha,batchdimGamma,INTSPEC,DECinfo%output,DECinfo%output)
          endif
       ENDIF
    endif


#ifdef VAR_MPI
    if(.not.completely_distributed)then
       IF(DECinfo%useIchor)THEN
          call mem_alloc(batchdimAlpha,nbatchesAlpha)
          do idx=1,nbatchesAlpha
             batchdimAlpha(idx) = AOAlphabatchinfo(idx)%dim 
          enddo
          call mem_alloc(batchdimGamma,nbatchesGamma)
          do idx=1,nbatchesGamma
             batchdimGamma(idx) = AOGammabatchinfo(idx)%dim 
          enddo
       ENDIF
       !JOB distribution
       if(.not.dynamic_load)then
          lenI2 = nbatchesAlpha*nbatchesGamma
          call mem_alloc(jobdist,lenI2)
          myload   = 0
          jobdist  = 0
          call distribute_mpi_jobs(jobdist,nbatchesAlpha,nbatchesGamma,batchdimAlpha,&
             &batchdimGamma,myload,nnod,me)
       else
          lenI2 = 1
          call mem_alloc( jobdist, jobdistc, lenI2 ) 
          jobdist = 0
          if(me == infpar%master) jobdist(1) = nnod + 1

          call lsmpi_win_create(jobdist,jobdistw,1,infpar%lg_comm)
#ifdef VAR_HAVE_MPI3
          call lsmpi_win_lock_all(jobdistw,ass=mode)
#endif

       endif
       IF(DECinfo%useIchor)THEN
          call mem_dealloc(batchdimAlpha)
          call mem_dealloc(batchdimGamma)
       ENDIF
    else
       !ALL nodes go through the loops together
       lenI2 = nbatchesAlpha*nbatchesGamma
       call mem_alloc(jobdist,lenI2)
       myload   = 0
       jobdist  = me
    endif
#else
    call mem_alloc(jobdist,nbatchesAlpha*nbatchesGamma)
    jobdist = 0
#endif

    myload = 0
    fullRHS = nbatchesGamma.EQ.1.AND.nbatchesAlpha.EQ.1

#ifdef VAR_MPI
    if(.not.collective .and. alloc_in_dummy)then
       call tensor_lock_wins(integral, 's', all_nodes = .true. )
    endif
#endif


    gammaB   = 0
    alphaB   = 0
    modeBdim = [nbatchesAlpha,nbatchesGamma]
    jobidx   = 0
    buf_sent = 0
    buf_done = 0

    call time_start_phase( PHASE_WORK, twall = tot_intloop )
    call time_phases_get_current(current_wt=phase_cntrs)

    BatchLoop: do while(gammaB <= nbatchesGamma.or.alphaB<= nbatchesAlpha)  ! AO batches


       !SET ALPHAB AND GAMMAB
       if(.not.dynamic_load)then

          jobidx = jobidx + 1

          if( jobidx > nbatchesGamma * nbatchesAlpha ) exit BatchLoop

          call get_midx(jobidx,modeBidx,modeBdim,2)

          gammaB = modeBidx(2)
          alphaB = modeBidx(1)

          if( me /= jobdist(gammaB + (alphaB-1) *nbatchesGamma) ) cycle BatchLoop

       else

          if(alphaB == 0)then
             call get_midx(int(me + 1),modeBidx,modeBdim,2)
             gammaB = modeBidx(2)
             alphaB = modeBidx(1)
          else
#ifdef VAR_MPI
             el  = 1
             pos = 1
#ifdef VAR_HAVE_MPI3
             call lsmpi_get_acc(el,jobidx,infpar%master,pos,jobdistw)
             call lsmpi_win_flush(jobdistw,rank = infpar%master, local=.true.)
#else
             call lsmpi_win_lock(infpar%master,jobdistw,'e')
             call lsmpi_get_acc(el,jobidx,infpar%master,pos,jobdistw)
             call lsmpi_win_unlock(infpar%master,jobdistw)
#endif
#endif

             if( jobidx > nbatchesGamma * nbatchesAlpha ) exit BatchLoop

             call get_midx(jobidx,modeBidx,modeBdim,2)
             gammaB = modeBidx(2)
             alphaB = modeBidx(1)

          endif



       endif


       if(alphaB > nbatchesAlpha .or. gammaB > nbatchesGamma)then
          write (*, '("Rank",I3," has invalid job (",I3,"/",I3,",",I3,"/",I3,")")') &
             & me,alphaB,nbatchesAlpha,gammaB,nbatchesGamma
          call lsquit("ERROR(get_mo_integral_par) error in jobassignment",-1)
       endif


       if(DECinfo%PL>2)then
          if(completely_distributed)then
             if( me == 0 )then
                write (*, '("Starting job (",I3,"/",I3,",",I3,"/",I3,")")') &
                   & alphaB,nbatchesAlpha,gammaB,nbatchesGamma
             endif
          else
             write (*, '("Rank",I3," starting job (",I3,"/",I3,",",I3,"/",I3,")")') &
                & me,alphaB,nbatchesAlpha,gammaB,nbatchesGamma
          endif
       endif

       if(DECinfo%ccsolverskip)then
          call random_number(w1)
          call random_number(w2)
       else
       if(.not.completely_distributed)then
          IF(DECinfo%useIchor)THEN
             lg = AOGammabatchinfo(gammaB)%dim               ! Dimension of gamma batch
             fg = AOGammabatchinfo(gammaB)%orbstart          ! First orbital index in gamma batch
             GammaEnd = AOGammabatchinfo(gammaB)%orbEnd      ! Last orbital index in gamma batch
             AOGammaStart = AOGammabatchinfo(gammaB)%AOstart ! First AO batch index in gamma batch
             AOGammaEnd = AOGammabatchinfo(gammaB)%AOEnd     ! Last AO batch index in gamma batch
          ELSE
             lg  = batchdimGamma(gammaB)                     ! Dimension of gamma batch
             fg  = batch2orbGamma(gammaB)%orbindex(1)        ! First index in gamma batch
             biG = batchindexGamma(gammaB)
             bsG = batchsizeGamma(gammaB)
          ENDIF

          IF(DECinfo%useIchor)THEN
             la = AOAlphabatchinfo(alphaB)%dim               ! Dimension of alpha batch
             fa = AOAlphabatchinfo(alphaB)%orbstart          ! First orbital index in alpha batch
             AlphaEnd = AOAlphabatchinfo(alphaB)%orbEnd      ! Last orbital index in alpha batch
             AOAlphaStart = AOAlphabatchinfo(alphaB)%AOstart ! First AO batch index in alpha batch
             AOAlphaEnd = AOAlphabatchinfo(alphaB)%AOEnd     ! Last AO batch index in alpha batch
          ELSE
             la  = batchdimAlpha(alphaB)                              ! Dimension of alpha batch
             fa  = batch2orbAlpha(alphaB)%orbindex(1)                 ! First index in alpha batch
             biA = batchindexAlpha(alphaB)
             bsA = batchsizeAlpha(alphaB)
          ENDIF
          !print '(I3,"have",8I7)',me,lg,fg,biG,bsG,la,fa,biA,bsA
          !call lsmpi_barrier(infpar%lg_comm)

          myload     = myload + la * lg


          call time_start_phase(PHASE_WORK, twall = time_int1 )
          IF(DECinfo%useIchor)THEN
             call MAIN_ICHORERI_DRIVER(DECinfo%output,iprint,Mylsitem%setting,nb,nb,la,lg,&
                  & w1,INTSPEC,FULLRHS,1,nAObatches,1,nAObatches,AOAlphaStart,AOAlphaEnd,&
                  & AOGammaStart,AOGammaEnd,MoTrans,nb,nb,la,lg,NoSymmetry,DECinfo%IntegralThreshold)
          ELSE
             IF(doscreen) Mylsitem%setting%LST_GAB_LHS => DECSCREEN%masterGabLHS
             IF(doscreen) mylsitem%setting%LST_GAB_RHS => DECSCREEN%batchGab(alphaB,gammaB)%p
             
             call II_GET_DECPACKED4CENTER_J_ERI(DECinfo%output,DECinfo%output, Mylsitem%setting, w1,biA,&
                  &biG,bsA,bsG,nb,nb,la,lg,fullRHS,INTSPEC,DECinfo%IntegralThreshold)
          ENDIF
          call time_start_phase(PHASE_WORK, ttot = time_int1 )
          time_int1_tot = time_int1_tot + time_int1


#ifdef VAR_MPI
          if( .not.(collective.or.mem_saving).and.alloc_in_dummy )then
             call lsmpi_win_flush(integral%wi(1),local=.true.)
          endif
#endif



          if(mem_saving)then

#ifdef VAR_MPI


             one => w2(1:onen)
             two => w2(onen+1:onen+twon)
             thr => w2(onen+twon+1:onen+twon+thrn)

             !TODO: introduce OMP in order to speed up the routine
             do t1 = 1, integral%ntpm(1)

                startA = 1 + (t1-1)*integral%tdim(1)
                if(((n1-(t1-1)*n1s)/n1s)>=1)then
                   ndimA=n1s
                else
                   ndimA=mod(n1,n1s)
                endif

                m = nb*la*lg
                n = ndimA
                k = nb
                call time_start_phase(PHASE_WORK, twall = time_cont1 )
                call dgemm('t','n',m,n,k,1.0E0_realk,w1,k,trafo1%elm2(1,startA),nb,0.0E0_realk,one,m)
                call time_start_phase(PHASE_WORK, ttot = time_cont1 )
                time_cont1_tot = time_cont1_tot + time_cont1

                do t2 = 1, integral%ntpm(2)

                   startB = 1 + (t2-1)*integral%tdim(2)
                   if(((n2-(t2-1)*n2s)/n2s)>=1)then
                      ndimB=n2s
                   else
                      ndimB=mod(n2,n2s)
                   endif

                   m = la*lg*ndimA
                   n = ndimB
                   k = nb
                   call time_start_phase(PHASE_WORK, twall = time_cont2 )
                   call dgemm('t','n',m,n,k,1.0E0_realk,one,k,trafo2%elm2(1,startB),nb,0.0E0_realk,two,m)
                   call time_start_phase(PHASE_WORK, ttot = time_cont2 )
                   time_cont2_tot = time_cont2_tot + time_cont2

                   do t3 = 1, integral%ntpm(3)

                      startC = 1 + (t3-1)*integral%tdim(3)
                      if(((n3-(t3-1)*n3s)/n3s)>=1)then
                         ndimC=n3s
                      else
                         ndimC=mod(n3,n3s)
                      endif
                      m = lg*ndimA*ndimB
                      n = ndimC
                      k = la

                      call time_start_phase(PHASE_WORK, twall = time_cont3 )
                      call dgemm('t','n',m,n,k,1.0E0_realk,two,k,trafo3%elm2(fa,startC),nb,0.0E0_realk,thr,m)
                      call time_start_phase(PHASE_WORK, ttot = time_cont3 )
                      time_cont3_tot = time_cont3_tot + time_cont3

                      do t4 = 1, integral%ntpm(4)

                         startD = 1 + (t4-1)*integral%tdim(4)
                         if(((n4-(t4-1)*n4s)/n4s)>=1)then
                            ndimD=n4s
                         else
                            ndimD=mod(n4,n4s)
                         endif

                         m = ndimA*ndimB*ndimC
                         n = ndimD
                         k = lg


                         tilenr=get_cidx([t1,t2,t3,t4],integral%ntpm,integral%mode)

                         bidx = mod(buf_sent,nbuffs)+1

                         bpos = 1 + (bidx-1) * n1s*n2s*n3s*n4s

                         if(alloc_in_dummy .and. buf_sent>=nbuffs)then
                            call lsmpi_wait(req(bidx))
                            buf_done = buf_done + 1
                         endif
    

                         call dgemm('t','n',m,n,k,1.0E0_realk,thr,k,trafo4%elm2(fg,startD),nb,0.0E0_realk,work(bpos),m)
                         !accumulate TODO, meeds to be optimized
#ifdef VAR_MPI
#ifdef VAR_HAVE_MPI3
                         call tensor_acc_tile(integral,[t1,t2,t3,t4],work(bpos:bpos+m*n-1),m*n,&
                            &req=req(bidx))
#else
                         call tensor_acc_tile(integral,tilenr,work(bpos:bpos+m*n-1),m*n,&
                            &)
#endif
#endif
                         buf_sent = buf_sent + 1
                      enddo
                   enddo
                enddo
             enddo
#else
             call lsquit("ERROR(get_mo_integral_par):this option is MPI only",-1)
#endif


          else
             ndimA  = n1
             ndimB  = n2
             ndimC  = n3
             ndimD  = n4

             startA = 1
             startB = 1
             startC = 1
             startD = 1

             one => w2
             two => w1
             thr => w2

             !something more sophisticated can be implemented here
             m = nb*la*lg
             n = ndimA
             k = nb
             call time_start_phase(PHASE_WORK, twall = time_cont1 )
             call dgemm('t','n',m,n,k,1.0E0_realk,w1,k,trafo1%elm2(1,startA),nb,0.0E0_realk,one,m)
             call time_start_phase(PHASE_WORK, ttot = time_cont1 )
             time_cont1_tot = time_cont1_tot + time_cont1

             m = la*lg*ndimA
             n = ndimB
             k = nb
             call time_start_phase(PHASE_WORK, twall = time_cont2 )
             call dgemm('t','n',m,n,k,1.0E0_realk,one,k,trafo2%elm2(1,startB),nb,0.0E0_realk,two,m)
             call time_start_phase(PHASE_WORK, ttot = time_cont2 )
             time_cont2_tot = time_cont2_tot + time_cont2

             m = lg*ndimA*ndimB
             n = ndimC
             k = la
             call time_start_phase(PHASE_WORK, twall = time_cont3 )
             call dgemm('t','n',m,n,k,1.0E0_realk,two,k,trafo3%elm2(fa,startC),nb,0.0E0_realk,thr,m)
             call time_start_phase(PHASE_WORK, ttot = time_cont3 )
             time_cont3_tot = time_cont3_tot + time_cont3

             m = ndimA*ndimB*ndimC
             n = ndimD
             k = lg

             call time_start_phase(PHASE_WORK, twall = time_cont4 )
             if(collective) then
                call dgemm('t','n',m,n,k,1.0E0_realk,thr,k,trafo4%elm1(fg),nb,1.0E0_realk,work,m)
             else
                call dgemm('t','n',m,n,k,1.0E0_realk,thr,k,trafo4%elm1(fg),nb,0.0E0_realk,w1,m)

                call time_start_phase( PHASE_COMM )
                call tensor_add(integral,1.0E0_realk,w1,wrk=w2,iwrk=w2size)
                call time_start_phase( PHASE_WORK )
             endif
             call time_start_phase(PHASE_WORK, ttot = time_cont4 )
             time_cont4_tot = time_cont4_tot + time_cont4
          endif



       else

          !short hand notation
          fg = 1 + (gammaB-1)*MaxActualDimGamma
          lg = nb - fg + 1
          if( lg >= MaxActualDimGamma )then
             lg = MaxActualDimGamma
          endif

          if( lg > bs )then
             gs = bs
          else
             gs = lg
          endif
          
          call time_start_phase(PHASE_WORK, twall = time_t4fg )
          call tensor_ainit(t4_fg, [lg,n4], 2, local=local, atype="TDAR", tdims=[gs,n4s])
          call copy_stripe_from_full_matrix(trafo4%elm1,w1,fg,lg,nb,n4)
          call tensor_convert(w1,t4_fg)
          call time_start_phase(PHASE_WORK, ttot = time_t4fg )
          time_t4fg_tot = time_t4fg_tot + time_t4fg

          !short hand notation
          fa = 1 + (alphaB-1)*MaxActualDimAlpha
          la = nb - fa + 1
          if( la >= MaxActualDimAlpha )then
             la = MaxActualDimAlpha
          endif

          if( la > bs )then
             as = bs
          else
             as = la
          endif

          myload = myload + la * lg

          call time_start_phase(PHASE_WORK, twall = time_t3fa )
          call tensor_ainit(t3_fa, [la,n3], 2, local=local, atype="TDAR", tdims=[as,n3s])
          call copy_stripe_from_full_matrix(trafo3%elm1,w1,fa,la,nb,n3)
          call tensor_convert(w1,t3_fa)
          call time_start_phase(PHASE_WORK, ttot = time_t3fa )
          time_t3fa_tot = time_t3fa_tot + time_t3fa

          call time_start_phase(PHASE_WORK, twall = time_int1 )
          call tensor_ainit(Cint, [nb,nb,la,lg], 4, local=local, atype="TDAR", tdims=[bs,bs,as,gs])
          do i = 1, Cint%nlti

             call get_midx(Cint%ti(i)%gt,starts,Cint%ntpm,Cint%mode)

             ndimA  = Cint%ti(i)%d(1)
             ndimB  = Cint%ti(i)%d(2)
             ndimC  = Cint%ti(i)%d(3)
             ndimD  = Cint%ti(i)%d(4)

             startA = 1  + (starts(1)-1)*Cint%tdim(1)
             startB = 1  + (starts(2)-1)*Cint%tdim(2)
             startC = fa + (starts(3)-1)*Cint%tdim(3)
             startD = fg + (starts(4)-1)*Cint%tdim(4)

             call II_GET_ERI_INTEGRALBLOCK_INQUIRE(DECinfo%output,DECinfo%output,Mylsitem%setting,&
                & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
                & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC)

             call II_GET_ERI_INTEGRALBLOCK(DECinfo%output,DECinfo%output,Mylsitem%setting,&
                  & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
                  & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC,Cint%ti(i)%t,w1,&
                  & DECinfo%IntegralThreshold,DECinfo%useIchor)

          enddo
          call time_start_phase(PHASE_WORK, ttot = time_int1 )
          time_int1_tot = time_int1_tot + time_int1

          !call print_norm(Cint,"Integral",print_on_rank=0)

          call time_start_phase(PHASE_WORK, twall = time_cont1 )
          call tensor_ainit( int1, [nb,la,lg,n1], 4, local=local, atype="TDAR", tdims=[bs,as,gs,n1s] )
          order4 = [2,3,4,1]
          call tensor_contract( 1.0E0_realk, t1_par,Cint,[1],[1],1,0.0E0_realk, int1, order4, &
             & force_sync=.true.,wrk=w1,iwrk=w1size)
          call time_start_phase(PHASE_WORK, ttot = time_cont1 )
          time_cont1_tot = time_cont1_tot + time_cont1

          !call print_norm(int1,"int1",print_on_rank=0)

          call time_start_phase(PHASE_WORK, twall = time_cont2 )
          call tensor_ainit( int2, [la,lg,n1,n2], 4, local=local, atype="TDAR", tdims=[as,gs,n1s,n2s] )
          call tensor_free( Cint )
          order4 = [2,3,4,1]
          call tensor_contract( 1.0E0_realk, t2_par,int1,[1],[1],1,0.0E0_realk, int2, order4, &
             & force_sync=.true.,wrk=w1,iwrk=w1size)
          call time_start_phase(PHASE_WORK, ttot = time_cont2 )
          time_cont2_tot = time_cont2_tot + time_cont2

          !call print_norm(int2,"int2",print_on_rank=0)

          call time_start_phase(PHASE_WORK, twall = time_cont3 )
          call tensor_ainit( int3, [lg,n1,n2,n3], 4, local=local, atype="TDAR", tdims=[gs,n1s,n2s,n3s] )
          call tensor_free(int1)
          order4 = [2,3,4,1]
          call tensor_contract( 1.0E0_realk, t3_fa,int2,[1],[1],1,0.0E0_realk, int3, order4, &
             & force_sync=.true.,wrk=w1,iwrk=w1size)
          call time_start_phase(PHASE_WORK, ttot = time_cont3 )
          time_cont3_tot = time_cont3_tot + time_cont3

          !call print_norm(int3,"int3",print_on_rank=0)

          call time_start_phase(PHASE_WORK, twall = time_cont4 )
          call tensor_free(int2)
          order4 = [2,3,4,1]
          call tensor_contract( 1.0E0_realk, t4_fg,int3,[1],[1],1,1.0E0_realk, integral, order4, &
             & force_sync=.true.,wrk=w1,iwrk=w1size)
          call time_start_phase(PHASE_WORK, ttot = time_cont4 )
          time_cont4_tot = time_cont4_tot + time_cont4

          !call print_norm(integral,"integral",print_on_rank=0)

          call tensor_free( int3 )

          call tensor_free( t3_fa )
          call tensor_free( t4_fg )
       endif
       endif

    enddo BatchLoop

    call time_phases_get_diff(current_wt=phase_cntrs)
    call time_start_phase( PHASE_WORK, ttot = tot_intloop )

    ! Free integral stuff
    ! *******************
    if( .not. completely_distributed )then

       IF(DECinfo%useIchor)THEN
          call FREE_SCREEN_ICHORERI()
          call mem_dealloc(AOGammabatchinfo)
          call mem_dealloc(AOAlphabatchinfo)
       ELSE
          nullify(Mylsitem%setting%LST_GAB_LHS)
          nullify(Mylsitem%setting%LST_GAB_RHS)
          call free_decscreen(DECSCREEN)
          
          ! Free gamma stuff
          call mem_dealloc(orb2batchGamma)
          call mem_dealloc(batchdimGamma)
          call mem_dealloc(batchsizeGamma)
          call mem_dealloc(batchindexGamma)
          do i=1,nbatchesGamma
             call mem_dealloc(batch2orbGamma(i)%orbindex)
             batch2orbGamma(i)%orbindex => null()
          end do
          call mem_dealloc(batch2orbGamma)
          
          ! Free alpha stuff
          call mem_dealloc(orb2batchAlpha)
          call mem_dealloc(batchdimAlpha)
          call mem_dealloc(batchsizeAlpha)
          call mem_dealloc(batchindexAlpha)
          do i=1,nbatchesAlpha
             call mem_dealloc(batch2orbAlpha(i)%orbindex)
             batch2orbAlpha(i)%orbindex => null()
          end do
          call mem_dealloc(batch2orbAlpha)
       ENDIF

    else

       mylsitem%setting%SCHEME%CS_SCREEN = save_cs_screen
       mylsitem%setting%SCHEME%PS_SCREEN = save_ps_screen
       call tensor_free( t1_par )
       call tensor_free( t2_par )

    endif


#ifdef VAR_MPI
    if(.not.collective .and. alloc_in_dummy)then
       if(mem_saving)then

          do t1 = buf_done+1, buf_sent
             bidx = mod(t1-1,nbuffs)+1
             call lsmpi_wait(req(bidx))
          enddo

          call mem_dealloc(req)

       endif

       call tensor_unlock_wins(integral, all_nodes = .true. )

    endif

    call time_start_phase( PHASE_IDLE )
    call lsmpi_barrier(infpar%lg_comm)

    if(collective)then
       call time_start_phase( PHASE_COMM )
       call lsmpi_allreduce(work,(i8*n1)*n2*n3*n4,infpar%lg_comm)
       call time_start_phase( PHASE_WORK )
       call tensor_convert(work,integral, wrk = w1, iwrk = w1size   )
    endif

#else

    call time_start_phase( PHASE_WORK )
    call tensor_convert(work,integral, wrk = w1, iwrk = w1size )

#endif


    if(collective.or.mem_saving)then
       if( use_bg_buf )then
          call mem_pseudo_dealloc( work )
       else
          call mem_dealloc( work )
       endif
    endif
    if( use_bg_buf )then
       call mem_pseudo_dealloc( w2 )
       call mem_pseudo_dealloc( w1 )
    else
       call mem_dealloc( w2 )
       call mem_dealloc( w1 )
    endif

    if(DECinfo%ccsolverskip)then
       call tensor_random(integral)
    endif


    if(.not.dynamic_load)then
       call mem_dealloc(jobdist)
    else
#ifdef VAR_MPI
#ifdef VAR_HAVE_MPI3
       call lsmpi_win_unlock_all(jobdistw)
#endif
       call lsmpi_win_free(jobdistw)
       call mem_dealloc(jobdist,jobdistc)
#endif
    endif

    !TIMING INFORMATION
    if(DECinfo%PL>2)then

       tot_intloop_min    = tot_intloop 
       time_t4fg_tot_min  = time_t4fg_tot   
       time_t3fa_tot_min  = time_t3fa_tot   
       time_int1_tot_min  = time_int1_tot   
       time_cont1_tot_min = time_cont1_tot   
       time_cont2_tot_min = time_cont2_tot   
       time_cont3_tot_min = time_cont3_tot   
       time_cont4_tot_min = time_cont4_tot   

#ifdef VAR_MPI
       call lsmpi_reduce_realk_min( tot_intloop_min   , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_t4fg_tot_min , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_t3fa_tot_min , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_int1_tot_min , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_cont1_tot_min, infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_cont2_tot_min, infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_cont3_tot_min, infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_cont4_tot_min, infpar%master, infpar%lg_comm )
#endif

       tot_intloop_max    = tot_intloop 
       time_t4fg_tot_max  = time_t4fg_tot   
       time_t3fa_tot_max  = time_t3fa_tot   
       time_int1_tot_max  = time_int1_tot   
       time_cont1_tot_max = time_cont1_tot   
       time_cont2_tot_max = time_cont2_tot   
       time_cont3_tot_max = time_cont3_tot   
       time_cont4_tot_max = time_cont4_tot   

#ifdef VAR_MPI
       call lsmpi_reduce_realk_max( tot_intloop_max   , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_t4fg_tot_max , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_t3fa_tot_max , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_int1_tot_max , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_cont1_tot_max, infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_cont2_tot_max, infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_cont3_tot_max, infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_cont4_tot_max, infpar%master, infpar%lg_comm )

       call lsmpi_local_reduction( tot_intloop   , infpar%master )
       call lsmpi_local_reduction( time_t4fg_tot , infpar%master )
       call lsmpi_local_reduction( time_t3fa_tot , infpar%master )
       call lsmpi_local_reduction( time_int1_tot , infpar%master )
       call lsmpi_local_reduction( time_cont1_tot, infpar%master )
       call lsmpi_local_reduction( time_cont2_tot, infpar%master )
       call lsmpi_local_reduction( time_cont3_tot, infpar%master )
       call lsmpi_local_reduction( time_cont4_tot, infpar%master )

       call lsmpi_local_reduction(phase_cntrs,nphases,infpar%master)
#endif
       unlock_time   = time_lsmpi_win_unlock - unlock_time
       waiting_time  = time_lsmpi_wait       - waiting_time
       flushing_time = time_lsmpi_win_flush  - flushing_time

       unlock_time_min    = unlock_time
       waiting_time_min   = waiting_time      
       flushing_time_min  = flushing_time 

       unlock_time_max    = unlock_time
       waiting_time_max   = waiting_time      
       flushing_time_max  = flushing_time 

#ifdef VAR_MPI
       call lsmpi_reduce_realk_min( unlock_time_min   , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( waiting_time_min  , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( flushing_time_min , infpar%master, infpar%lg_comm )

       call lsmpi_reduce_realk_max( unlock_time_max   , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( waiting_time_max  , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( flushing_time_max , infpar%master, infpar%lg_comm )

       call lsmpi_local_reduction( unlock_time   , infpar%master )
       call lsmpi_local_reduction( waiting_time  , infpar%master )
       call lsmpi_local_reduction( flushing_time , infpar%master )
#endif

       time_w_min = phase_cntrs( PHASE_WORK_IDX )
       time_c_min = phase_cntrs( PHASE_COMM_IDX )
       time_i_min = phase_cntrs( PHASE_IDLE_IDX )

       time_w_max = phase_cntrs( PHASE_WORK_IDX )
       time_c_max = phase_cntrs( PHASE_COMM_IDX )
       time_i_max = phase_cntrs( PHASE_IDLE_IDX )

#ifdef VAR_MPI
       call lsmpi_reduce_realk_min( time_w_min , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_c_min , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_min( time_i_min , infpar%master, infpar%lg_comm )

       call lsmpi_reduce_realk_max( time_w_max , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_c_max , infpar%master, infpar%lg_comm )
       call lsmpi_reduce_realk_max( time_i_max , infpar%master, infpar%lg_comm )

       call lsmpi_local_reduction(phase_cntrs,nphases,infpar%master)
#endif

       if(master)then
          write(*,'("INTEGRAL total time               ",g10.3,g10.3,g10.3)')&
             & tot_intloop_max     ,      tot_intloop      /dble(nnod),tot_intloop_min 
          write(*,'("INTEGRAL time_t4fg_tot           ",g10.3,g10.3,g10.3,g10.3)')&
             & time_t4fg_tot_max  ,  time_t4fg_tot   /dble(nnod),time_t4fg_tot_min  ,  time_t4fg_tot   / tot_intloop
          write(*,'("INTEGRAL time_t3fa_tot           ",g10.3,g10.3,g10.3,g10.3)')&
             & time_t3fa_tot_max  ,  time_t3fa_tot   /dble(nnod),time_t3fa_tot_min  ,  time_t3fa_tot   / tot_intloop
          write(*,'("INTEGRAL time_int1_tot            ",g10.3,g10.3,g10.3,g10.3)')&
             & time_int1_tot_max   ,  time_int1_tot    /dble(nnod),time_int1_tot_min   ,  time_int1_tot    / tot_intloop
          write(*,'("INTEGRAL time_cont1_tot           ",g10.3,g10.3,g10.3,g10.3)')&
             & time_cont1_tot_max  ,  time_cont1_tot   /dble(nnod),time_cont1_tot_min  ,  time_cont1_tot   / tot_intloop
          write(*,'("INTEGRAL time_cont2_tot           ",g10.3,g10.3,g10.3,g10.3)')&
             & time_cont2_tot_max  ,  time_cont2_tot   /dble(nnod),time_cont2_tot_min  ,  time_cont2_tot   / tot_intloop
          write(*,'("INTEGRAL time_cont3_tot           ",g10.3,g10.3,g10.3,g10.3)')&
             & time_cont3_tot_max  ,  time_cont3_tot   /dble(nnod),time_cont3_tot_min  ,  time_cont3_tot   / tot_intloop
          write(*,'("INTEGRAL time_cont4_tot           ",g10.3,g10.3,g10.3,g10.3)')&
             & time_cont4_tot_max  ,  time_cont4_tot   /dble(nnod),time_cont4_tot_min  ,  time_cont4_tot   / tot_intloop
          write(*,'("INTEGRAL time in lsmpi_win_unlock ",g10.3,g10.3,g10.3,g10.3)')&
             & unlock_time_max, unlock_time/dble(nnod),unlock_time_min,          unlock_time   / tot_intloop
          write(*,'("INTEGRAL time in lsmpi_wait       ",g10.3,g10.3,g10.3,g10.3)')&
             & waiting_time_max,   waiting_time  /dble(nnod),waiting_time_min,   waiting_time  / tot_intloop
          write(*,'("INTEGRAL time in lsmpi_win_flush  ",g10.3,g10.3,g10.3,g10.3)')&
             & flushing_time_max,  flushing_time /dble(nnod),flushing_time_min,  flushing_time / tot_intloop
          write(*,'("INTEGRAL time WORK                ",g10.3,g10.3,g10.3,g10.3)')&
             & time_w_max,phase_cntrs(PHASE_WORK_IDX)/dble(nnod),time_w_min,phase_cntrs(PHASE_WORK_IDX)/tot_intloop
          write(*,'("INTEGRAL time COMM                ",g10.3,g10.3,g10.3,g10.3)')&
             & time_c_max,phase_cntrs(PHASE_COMM_IDX)/dble(nnod),time_c_min,phase_cntrs(PHASE_COMM_IDX)/tot_intloop
          write(*,'("INTEGRAL time IDLE                ",g10.3,g10.3,g10.3,g10.3)')&
             & time_i_max,phase_cntrs(PHASE_IDLE_IDX)/dble(nnod),time_i_min,phase_cntrs(PHASE_IDLE_IDX)/tot_intloop
       endif
    endif



    if(DECinfo%PL>2)then
       call print_norm(integral," NORM of the integral :",print_=(me==0))
    endif

    if(.not.local)then
       integral%access_type = AT_MASTER_ACCESS
       trafo1%access_type = AT_MASTER_ACCESS
       trafo2%access_type = AT_MASTER_ACCESS
       trafo3%access_type = AT_MASTER_ACCESS
       trafo4%access_type = AT_MASTER_ACCESS
    endif



  end subroutine get_4_batched_mo_int_par





end module ccsd_left_trans
