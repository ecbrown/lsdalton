!> @file
!> Main CC driver (mp2, cc2 and ccsd are so far implemented)
!> \author Marcin Ziolkowski @ AU 2009,2010 teozio(at)gmail.com

!> General coupled-cluster solver for both full molecular and dec
!> calculations. This should depend only on the integral program and classes
!> related to storage of two- and four-dimensional arrays. All other parameters
!> should be passed as parameters.
module ccdriver

use precision
use lstiming!, only: lstimer
use typedeftype!,only:lsitem
use typedef
use files!,only:lsopen,lsclose
use memory_handling
use dec_typedef_module
use integralinterfaceMod
use IIABSVALINT
use lsparameters
#ifdef VAR_MPI
use infpar_module
use lsmpi_op
#endif
use reorder_frontend_module
use tensor_interface_module
use background_buffer_module
use ccsd_left_trans

! DEC DEPENDENCIES (within deccc directory)   
! *****************************************
use dec_fragment_utils!,only: get_density_from_occ_orbitals
use crop_tools_module
use array2_simple_operations
use array4_simple_operations
use mp2_module!,only: get_VOVO_integrals
use atomic_fragment_operations
use ccintegrals!,only:get_full_eri,getL_simple_from_gmo,&
!       & get_gmo_simple,get_h1
use cc_response_tools_module
use cc_response_solver_module
use ccsd_module!,only: getDoublesResidualMP2_simple, &
!       & getDoublesResidualCCSD_simple,getDoublesResidualCCSD_simple2, &
!       & precondition_doubles,get_ccsd_residual_integral_driven,&
!       & get_ccsd_residual_integral_driven_oldtensor_wrapper
use pno_ccsd_module
use ccsdpt_module
!endif mod_unreleased
use orbital_operations
use rpa_module
use cc_tools_module
use ricc2_module
use lofex_tools
use dec_tools_module
use dec_ccsdf12_routines_module


public :: fragment_ccsolver, ccsolver_justenergy, mp2_solver
public :: ccsolver, ccsolver_fort_interface, save_current_guess
public :: fullccsd_EnergyAndAmp

public :: SOLVE_AMPLITUDES
public :: SOLVE_AMPLITUDES_PNO
public :: SOLVE_GS_MULTIPLIERS
public :: SOLVE_EX_MULTIPLIERS
public :: SOLVE_EX_AMPLITUDES

private

! File names for cc_restart
character(4), dimension(3,2,4), parameter  :: cc_F_lab = reshape( &
   &(/'ta11','ta12','ta1f',&
   &  'ta21','ta22','ta2f',&
   &  'tb11','tb12','tb1f',&
   &  'tb21','tb22','tb2f',&
   &  'mb11','mb12','mb1f',&
   &  'mb21','mb22','mb2f',&
   &  'ex11','ex12','ex1f',&
   &  'ex21','ex22','ex2f'/), shape(cc_F_lab)) 
character(14), parameter :: cc_fn = "cc_nfo.restart"
integer, parameter       :: cc_fu = 9984
integer, parameter       :: singles = 1
integer, parameter       :: doubles = 2

interface mp2_solver
   module procedure mp2_solver_frag, mp2_solver_mol
end interface mp2_solver

contains

subroutine one_el_unrel_dens(nb,no,nv,t1f,t2f,m1f,m2f)

   implicit none
   integer, intent(in) :: nb,no,nv
   type(tensor), intent(inout) :: t1f,t2f
   type(tensor), intent(inout) :: m1f,m2f
   integer a,b,i,j
   integer, dimension(2)       :: dims
   integer, dimension(4)       :: dims4

   type(array4)                :: tbar, temp1, temp2, temp3
   type(array2)                :: Xij, Yba, Eai, temp
   type(array2) :: Dsd
   
   dims = [nb,nb]

   !Initialize SD density
   Dsd  = array2_init(dims)

   !1. virt-occ block
   !*****************
   !D^sd_ai = z^a_i
   do a=no+1,nb
      do i=1,no
          Dsd%val(a,i) = tensor_get_elm(m1f,[a-no,i])
      end do
   end do

   !2. virt-virt block
   !******************
   !D^sd_ab = Sum_ckl (t^cb_kl * z^ca_kl) = Y_ba

   !container for amps voov shape
   temp1 = array4_init([nv,no,no,nv])
   temp2 = array4_init([nv,no,no,nv])

   !sort amps(ckbl) -> bckl
   call array_reorder_4d(1.0E0_realk,m2f%p%p,nv,no,nv,no,[1,2,4,3],0.0E0_realk,temp1%val)
   call array_reorder_4d(1.0E0_realk,t2f%p%p,nv,no,nv,no,[1,2,4,3],0.0E0_realk,temp2%val)

   !form Y_ba intermediate
   Yba = array2_init([nv,nv])
   call array4_contract3(temp1,temp2,Yba)

   !clean up!
   call array4_free(temp1)
   call array4_free(temp2)

   !D^sd_ab = Yba
   do a=no+1,nb
      do b=no+1,nb
          Dsd%val(a,b) = 1.0*Yba%val(a-no,b-no)
      end do
   end do
   call array2_free(Yba)

   !3. occ-occ block
   !****************
   !D^sd_ij = 2*delta_ij - Sum_cdk (t^cd_ki * z^cd_kj) = 2*delta_ij - X_ij

   !container for amps vovo shape
   temp1 = array4_init([nv,no,nv,no])
   temp2 = array4_init([nv,no,nv,no])
   call array_reorder_4d(1.0E0_realk,m2f%p%p,nv,no,nv,no,[1,2,3,4],0.0E0_realk,temp1%val)
   call array_reorder_4d(1.0E0_realk,t2f%p%p,nv,no,nv,no,[1,2,3,4],0.0E0_realk,temp2%val)

   !form X intermediate
   Xij = array2_init([no,no])
   call array4_contract3(temp2,temp1,Xij)

   !clean up!
   call array4_free(temp1)
   call array4_free(temp2)

   !add to the SD density
   do i=1,no
      do j=1,no
         if(i==j)then
            Dsd%val(i,j) = Dsd%val(i,j) + 2 - Xij%val(i,j)
         else
            Dsd%val(i,j) = Dsd%val(i,j) - Xij%val(i,j)
         endif
      end do
   end do
   call array2_free(Xij)

   !4. occ-virt block
   !*****************
   !D^sd_ia = Sum_bj z^b_j*(2t^ab_ij - t^ba_ij) = Sum_bj z^b_j * tbar^ab_ij

   !intermediate container vovo shape
   tbar = array4_init([nv,no,nv,no])
   dims4 = tensor_get_dims(t2f)
   !Construct the tbar intermediate
   do j=1,dims4(4)
     do b=1,dims4(3)
        do i=1,dims4(2)
           do a=1,dims4(1)
              tbar%val(a,i,b,j) = tbar%val(a,i,b,j) + 2.0*tensor_get_elm(t2f,[a,i,b,j])&
                                   & - tensor_get_elm(t2f,[b,i,a,j])
           end do
        end do
     end do
   end do

   !form eai intermediate
   Eai = array2_init([nv,no])

   !container for amps
   temp = array2_init_data([nv,no],m1f%p%p)
   call array4_contract_array2(tbar,temp,Eai)
   call array2_free(temp)
   call array4_free(tbar)

   !add to the SD density
   do a=no+1,nb
      do i=1,no
          Dsd%val(i,a) = Eai%val(a-no,i)
      end do
   end do

   !print *, ""
   !print *, "Dsd in MO DEBUG Print: "
   !print *, ""
   !print *,no,nv
   !write(*, *) ''
   !do i=1,Dsd%dims(1)
   !  do j=1,Dsd%dims(2)
   !    write(*,'(f16.10)',advance='no') Dsd%val(i,j)
   !  end do
   !  write(*, *) ''
   !end do
   !print *, ""

end subroutine one_el_unrel_dens  


!> \brief: Driver for cc calculations using a CROP/DIIS solver or a Davidson solver
!          - Ground state amplitudes
!          - Ground state multipliers
!          - Transition multipliers
!          - Right excitation vectors
!          - Left excitation vectors
!
! If needed, add quantities like excitation energies or excitation vectors to be outputs
!
!> \authors: Patrick Ettenhuber, Pablo Baudin
subroutine ccsolver_job(ccmodel,Co,Cv,fock,nb,no,nv,lsit,ccPr,oof,vvf,ecorr, &
      & vovo,lrt1,loc,t1f,t2f,tb1f,tb2f,frag,mol,lofex_data)

   implicit none
   
   !> CC model, orb. dimensions and print level
   integer, intent(in) :: ccmodel, nb,no,nv, ccPr
   !> lsitem info
   type(lsitem), intent(inout) :: lsit
   !> long-range singles amplitudes
   logical, intent(in)    :: lrt1
   !> local calculation
   logical, intent(inout) :: loc
   !> transfo. and Fock matrices
   real(realk), intent(inout) :: Co(:,:), Cv(:,:), oof(:,:),  vvf(:,:), fock(:,:)
   !> correlation energy
   real(realk), intent(out) :: ecorr
   !> non T1-tranformed integrals and ground state amplitudes
   type(tensor), intent(inout) :: vovo, t1f, t2f
   !> ground state multipliers
   type(tensor), intent(inout), optional :: tb1f, tb2f
   !> fragment information
   type(decfrag), intent(inout), optional :: frag
   !> Full molecule info
   type(fullmolecule), intent(in), optional :: mol
   !> lofex information
   type(lofex_item), intent(inout), optional :: lofex_data

   !> excitation energies, right and left
   real(realk), pointer :: exc(:), lexc(:), cpsd_exc(:)
   !> transition moments, right and left
   real(realk), pointer :: rmom(:,:), lmom(:,:)
   !> excitation vectors, right and left
   type(tensor), pointer :: x1f(:), x2f(:), lx1f(:), lx2f(:)
   !> transition multipliers
   type(tensor), pointer :: mb1f(:), mb2f(:)
   !> second order singles excitation vectors (CPSD3)
   type(tensor), pointer :: x1_2(:)
   type(tensor) :: mp2_amp
   logical :: fj, bg, dolosp
   integer :: os,vs, solver_job, solver_ccmodel,nnod,i, nexc, funit
   real(realk) :: sc

   bg = mem_is_background_buf_init()
   nnod = 1
#ifdef VAR_MPI
   nnod = infpar%lg_nodtot
#endif

   ! lofex + spectrum ?
   dolosp = DECinfo%do_lofex .and. DECinfo%ccresp%spectrum &
      & .and. (.not. DECinfo%lofex%force_spectrum)
   dolosp = .false.


   ! Get ground state amplitudes and correlation energy
   ! --------------------------------------------------
   solver_ccmodel = ccmodel
   if(ccmodel == MODEL_CCSDpT) solver_ccmodel = MODEL_CCSD

   if (DECinfo%NAF .and. (solver_ccmodel == MODEL_RICC2)) then
      ! calculate NAFs and put transformation matrix to disk
      call get_ricc2_nafs(nb,no,nv,co,cv,lsit)
   end if

   select case(solver_ccmodel)
   case(MODEL_CCS, MODEL_CPSD2)
      ! ground state amplitudes are zero

   case default
      fj = present(frag)
      call get_symm_tensor_segmenting_simple(nnod,no,nv,os,vs,DECinfo%cc_solver_tile_mem, &
         & DECinfo%tensor_segmenting_scheme)

      if(DECinfo%use_pnos)then
         call ccsolver_fort_interface(MODEL_MP2,Co,Cv,fock,nb,no,nv,lsit,ccPr,&
            & ecorr,vovo,lrt1,loc,SOLVE_AMPLITUDES,p4=mp2_amp,frag=frag)
         if(fj)then
            !GET THE MP2 CORRELATION DENSITY FOR THE CENTRAL ATOM
            call calculate_MP2corrdens_frag(mp2_amp,frag) 
         endif
         solver_job = SOLVE_AMPLITUDES_PNO
      else
         solver_job = SOLVE_AMPLITUDES
      endif

      ! Main call 
      call ccsolver_fort_interface(solver_ccmodel,Co,Cv,fock,nb,no,nv,lsit,ccPr,ecorr,&
         & vovo,lrt1,loc,solver_job,p2=t1f,p4=t2f,p8=mp2_amp,frag=frag )

      if(DECinfo%use_pnos) call tensor_free( mp2_amp )
   end select


   ! Get ground state multipliers
   ! ----------------------------
   if(DECinfo%CCmultipliers)then

      ! MODIFY FOR NEW MODEL
      select case(solver_ccmodel)
      case(MODEL_CCSD)
         call ccsolver_fort_interface(solver_ccmodel,Co,Cv,fock,nb,no,nv,lsit,ccPr,ecorr,&
            & vovo,lrt1,loc,SOLVE_GS_MULTIPLIERS,p2=tb1f,p4=tb2f,p6=t1f,p8=t2f,frag=frag )

      case(MODEL_RICC2)
         call ccsolver_fort_interface(solver_ccmodel,Co,Cv,fock,nb,no,nv,lsit,ccPr,ecorr,&
            & vovo,lrt1,loc,SOLVE_GS_MULTIPLIERS,p2=tb1f,p6=t1f,frag=frag )

      case(MODEL_CCS)
         ! multipliers are zero

      case default
         call lsquit("ccsolver_job: unknown ccmodel for gs multipliers",DECinfo%output)
      end select

   endif


   ! Get excitation vectors and energies
   ! -----------------------------------
   if (DECinfo%CCexci) then
      ! for full calculation we always start by solving the CCS problem
      ! to provide a good starting guess
      if (DECinfo%full_molecular_cc .and. DECinfo%ccresp%CCS_start_guess) then
         write(DECinfo%output,'(/,x,a)') "Generate Starting guess from CCS model"
         call cc_response_solver_wrapper(MODEL_CCS,nb,no,nv,fock,Co,Cv,lsit,nexc,exc, &
            & bopt1=x1f,frag=frag,mol=mol,lofex_data=lofex_data)
         do i=1,nexc
            call tensor_free(x1f(i))
         end do
         call mem_dealloc(x1f)
         call mem_dealloc(exc)
         ! Calculate CCS NTOs
         if (DECinfo%ccresp%plot_ntos) call plot_CCS_NTOs(nexc,no,nv,nb,lsit)
      end if

      ! MODIFY FOR NEW MODEL
      select case(solver_ccmodel)
      case(MODEL_CCSD, MODEL_MP2, MODEL_CC2)
         ! TODO: remove x1f t1f for MP2 model and do not allocate in solver
         call cc_response_solver_wrapper(solver_ccmodel,nb,no,nv,fock,Co,Cv,lsit,nexc,exc, &
            & bopt1=x1f,bopt2=x2f,t1=t1f,t2=t2f,aibj=VOVO,frag=frag,mol=mol,lofex_data=lofex_data)
         do i=1,nexc
            call tensor_free(x1f(i))
            call tensor_free(x2f(i))
         end do
         call mem_dealloc(x1f)
         call mem_dealloc(x2f)
         call mem_dealloc(exc)

      case(MODEL_CCS)
         call cc_response_solver_wrapper(solver_ccmodel,nb,no,nv,fock,Co,Cv,lsit,nexc,exc, &
            & bopt1=x1f,frag=frag,mol=mol,lofex_data=lofex_data)

         ! for trans. moments calculation we need to keep the optimized vectors
         if (.not.DECinfo%ccresp%spectrum) then
            do i=1,nexc
               call tensor_free(x1f(i))
            end do
            call mem_dealloc(x1f)
            call mem_dealloc(exc)
         end if
         ! Calculate CCS NTOs
         if (.not. DECinfo%do_lofex .and. DECInfo%ccresp%plot_ntos) call plot_CCS_NTOs(nexc,no,nv,nb,lsit)

      case(MODEL_CPSD2)

         ! first get CCS excitation energies
         call cc_response_solver_wrapper(MODEL_CCS,nb,no,nv,fock,Co,Cv,lsit,nexc,exc, &
            & bopt1=x1f,frag=frag,mol=mol,lofex_data=lofex_data)

         ! get and print second order corrections to CCS excitation energies
         call mem_alloc(cpsd_exc,nexc)
         call mem_alloc(x1_2,nexc)
         do i=1,nexc
            call ccsolver_fort_interface(MODEL_CPSD2,Co,Cv,fock,nb,no,nv,lsit,ccPr,cpsd_exc(i),&
               & vovo,lrt1,loc,SOLVE_EX_AMPLITUDES,p2=x1_2(i),p6=x1f(i),frag=frag,excit=exc(i))
         end do
         call get_cpsd2_corrections(nexc,exc,cpsd_exc,x1f,x1_2,lofex_data=lofex_data)

         do i=1,nexc
            call tensor_free(x1f(i))
            call tensor_free(x1_2(i))
         end do
         call mem_dealloc(x1f)
         call mem_dealloc(x1_2)
         call mem_dealloc(exc)
         call mem_dealloc(cpsd_exc)

      case(MODEL_CPSD3)

         ! first get CCS excitation energies
         call cc_response_solver_wrapper(MODEL_CCS,nb,no,nv,fock,Co,Cv,lsit,nexc,exc, &
            & bopt1=x1f,frag=frag,mol=mol,lofex_data=lofex_data)

         ! get second order energy and singles excitation vector (for diagnostic)
         call mem_alloc(cpsd_exc,nexc)
         call mem_alloc(x1_2,nexc)
         do i=1,nexc
            call ccsolver_fort_interface(MODEL_CPSD2,Co,Cv,fock,nb,no,nv,lsit,ccPr,cpsd_exc(i),&
               & vovo,lrt1,loc,SOLVE_EX_AMPLITUDES,p2=x1_2(i),p6=x1f(i),frag=frag,excit=exc(i))
         end do

         ! get and print third order corrections to CCS excitation energies
         call get_cpsd3_corrections(no,nv,nb,nexc,exc,cpsd_exc,x1f,x1_2, &
            & t1f,co,cv,fock,lsit,lofex_data=lofex_data)

         call tensor_free(t1f)
         do i=1,nexc
            call tensor_free(x1f(i))
            call tensor_free(x1_2(i))
         end do
         call mem_dealloc(x1f)
         call mem_dealloc(x1_2)
         call mem_dealloc(exc)
         call mem_dealloc(cpsd_exc)

      case(MODEL_RICC2)
         ! for trans. moments calculation we first calculate the right eigenvectors
         if (DECinfo%ccresp%spectrum) DECinfo%ccresp%LHTR = .false.
         call cc_response_solver_wrapper(solver_ccmodel,nb,no,nv,fock,Co,Cv,lsit,nexc,exc, &
            & bopt1=x1f,t1=t1f,frag=frag,mol=mol,lofex_data=lofex_data)

         ! Use DIIS algorithm to obtain final vectors
         if (DECinfo%ccresp%use_diis) then
            do i=1,nexc
               call ccsolver_fort_interface(solver_ccmodel,Co,Cv,fock,nb,no,nv,lsit,ccPr,ecorr,&
                  & vovo,lrt1,loc,SOLVE_EX_AMPLITUDES,p2=x1f(i),p6=t1f,frag=frag,excit=exc(i))
            end do
            call print_cc_excit(solver_ccmodel,nexc,exc)
         end if

         ! for lofex + spectrum, check convergence before actually calculating spectrum,
         if (dolosp) then
            if (abs(lofex_data%oldx-lofex_data%excit(lofex_data%iexc)) >= DECinfo%lofex%thres) then
               ! excitation energy not converged so we don't calculate 
               ! the spectrum data in that iteration
               DECinfo%ccresp%spectrum = .false. ! turned back on at the end of this routine
            end if
         end if

         if ((DECinfo%lofex%nto_cc2) .and. DECinfo%full_molecular_cc) then
            ! calculate improved CC2 NTOs and store to disk
            call ricc2_nto(nb,no,nv,nexc,t1f,x1f,exc,fock,Co,Cv,lsit)
         end if

         ! for trans. moments calculation we need to keep the optimized vectors
         if (.not.DECinfo%ccresp%spectrum) then
            do i=1,nexc
               call tensor_free(x1f(i))
            end do
            call mem_dealloc(x1f)
            call mem_dealloc(exc)
         end if

      case default
         call lsquit("ccsolver_job: unknown ccmodel for response solver",DECinfo%output)
      end select

   end if


   ! Get transition moments
   ! ----------------------
   if (DECinfo%ccresp%spectrum) then

      select case (solver_ccmodel) 
      case(MODEL_CCS) 

         ! Get transition moments multipliers
         ! ----------------------------------
         call mem_alloc(mb1f,nexc)
         do i=1,nexc
            ! normalize vector
            sc = 1.0_realk/tensor_norm(x1f(i))
            call tensor_scale(x1f(i),sc)

            call ccsolver_fort_interface(solver_ccmodel,Co,Cv,fock,nb,no,nv,lsit,ccPr,ecorr,&
               & vovo,lrt1,loc,SOLVE_EX_MULTIPLIERS,p2=mb1f(i),p8=x1f(i),frag=frag,excit=exc(i))
         end do

         ! Get transition moments
         ! ----------------------
         call mem_alloc(rmom,nexc,3) ! right moments
         call mem_alloc(lmom,nexc,3) ! left moments
         call get_ccs_transition_moments(nb,no,nv,nexc,x1f,mb1f,exc,Co,Cv,rmom,lmom,lsit)

         call print_spectrum_info(solver_ccmodel,nexc,exc,rmom,lmom,lofex_data=lofex_data)

         ! free stuff
         ! ----------
         call mem_dealloc(rmom)
         call mem_dealloc(lmom)
         do i=1,nexc
            call tensor_free(x1f(i))
            call tensor_free(mb1f(i))
         end do
         call mem_dealloc(x1f)
         call mem_dealloc(mb1f)
         call mem_dealloc(exc)

      case(MODEL_RICC2)
         ! use right vectors as starting guess for the left vectors
         call mem_alloc(lx1f,nexc) 
         call mem_alloc(lexc,nexc)
         lexc = exc
         do i=1,nexc
            call tensor_minit(lx1f(i),[nv,no],local=loc,Ttype=TT_DenseReplicatedTensor,bg=bg,label='lx1f_ccsol')
            call tensor_cp_data(x1f(i),lx1f(i))
         end do

         ! Get left excitation amplitudes
         ! ------------------------------
         DECinfo%ccresp%LHTR = .true.
         call cc_response_solver_wrapper(solver_ccmodel,nb,no,nv,fock,Co,Cv,lsit,nexc,lexc, &
            & bopt1=lx1f,t1=t1f,frag=frag,mol=mol,start_guess_provided=.true.,lofex_data=lofex_data)

         ! Use DIIS algorithm to obtain final vectors
         if (DECinfo%ccresp%use_diis) then
            do i=1,nexc
               call ccsolver_fort_interface(solver_ccmodel,Co,Cv,fock,nb,no,nv,lsit,ccPr,ecorr,&
                  & vovo,lrt1,loc,SOLVE_EX_AMPLITUDES,p2=lx1f(i),p6=t1f,frag=frag,excit=lexc(i))
            end do
            call print_cc_excit(solver_ccmodel,nexc,exc)
         end if
         DECinfo%ccresp%LHTR = .false. ! restore

         ! normalize vector (L1,L2)*(R1,R2) = 1
         ! ------------------------------------
         call ricc2_normalize_excitation_vectors(nb,no,nv,nexc,t1f,x1f,lx1f,exc,lexc,fock,Co,Cv,lsit)
         call mem_dealloc(lexc)


         ! Get transition moments multipliers
         ! ----------------------------------
         call mem_alloc(mb1f,nexc)
         do i=1,nexc
            call ccsolver_fort_interface(solver_ccmodel,Co,Cv,fock,nb,no,nv,lsit,ccPr,ecorr,&
               & vovo,lrt1,loc,SOLVE_EX_MULTIPLIERS,p2=mb1f(i),p6=t1f,p7=tb1f,p8=x1f(i), &
               & frag=frag,excit=exc(i))
         end do


         ! Get transition moments
         ! -----------------------------
         call mem_alloc(rmom,nexc,3) ! right moments
         call mem_alloc(lmom,nexc,3) ! left moments
         call get_ricc2_transition_moments(nb,no,nv,nexc,t1f,tb1f,x1f,lx1f,mb1f,exc, &
            & fock,Co,Cv,rmom,lmom,lsit)

         call print_spectrum_info(solver_ccmodel,nexc,exc,rmom,lmom,lofex_data=lofex_data)


         ! free stuff
         ! ----------
         call mem_dealloc(rmom)
         call mem_dealloc(lmom)
         do i=1,nexc
            call tensor_free(x1f(i))
            call tensor_free(lx1f(i))
            call tensor_free(mb1f(i))
         end do
         call mem_dealloc(x1f)
         call mem_dealloc(lx1f)
         call mem_dealloc(mb1f)
         call mem_dealloc(exc)
      case default
         call lsquit("ccsolver_job: unknown ccmodel for spectrum",DECinfo%output)
      end select

   end if

   ! in case spectrum spectrum was turned off, we put it back on now
   if (dolosp) DECinfo%ccresp%spectrum = .true.

   ! delete NAF's file
   if (DECinfo%NAF .and. (solver_ccmodel == MODEL_RICC2)) then
      funit = -1
      call lsopen(funit,'NAF_transfo.mat','replace','unformatted')
      call lsclose(funit,'DELETE')
   end if


end subroutine ccsolver_job


subroutine get_cpsd2_corrections(nexc,exc,cpsd_exc,x1f,x1_2,lofex_data)
   implicit none
   integer, intent(in) :: nexc
   real(realk), intent(in) :: exc(nexc)
   real(realk), intent(inout) :: cpsd_exc(nexc)
   type(tensor), intent(in) :: x1f(nexc), x1_2(nexc)
   !> lofex information
   type(lofex_item), intent(inout), optional :: lofex_data

   real(realk) :: x1_1_norm, x1_2_norm, diag
   integer :: i, output,ix

   output = DECinfo%output
   write(output,*) ""
   write(6,*) ""

   do i=1,nexc
      ! calculate diagnostic
      ! ||x1_2|| / ||x1f + x1_2||
      !x1_1_norm = tensor_norm(x1f(i))
      !x1_2_norm = tensor_norm(x1_2(i))
      !diag = x1_2_norm / (x1_1_norm + x1_2_norm)
      diag = tensor_norm(x1_2(i))

      ! print CPSD2 energy
      ix=i
      if(DECinfo%do_lofex) ix=lofex_data%iexc
      write(output,'(/,X,a,i4,a,f15.7,a)') 'CPSD2: Second order correction, state ',ix,' = ', cpsd_exc(i)*hartree_to_eV,' eV'
      write(output,'(X,a,i4,a,f15.7)')     'CPSD2: Second order diagnostic, state ',ix,' = ', diag
      write(6,'(/,X,a,i4,a,f15.7,a)') 'CPSD2: Second order correction, state ',ix,' = ', cpsd_exc(i)*hartree_to_eV,' eV'
      write(6,'(X,a,i4,a,f15.7)')     'CPSD2: Second order diagnostic, state ',ix,' = ', diag

      ! get total energy: CCS + CPSD2
      cpsd_exc(i) = exc(i) + cpsd_exc(i)
   end do
   if (DECinfo%do_lofex) then
      lofex_data%excit(lofex_data%iexc) = cpsd_exc(1)
   else
      call print_cc_excit(MODEL_CCS,nexc,cpsd_exc,string='CIS(D)  ')
   end if

end subroutine get_cpsd2_corrections
subroutine get_cpsd3_corrections(no,nv,nb,nexc,exc,cpsd_exc,x1f,x1_2,t1f,co,cv,fock,lsit,lofex_data)
   implicit none
   integer, intent(in) :: no, nv, nb, nexc
   real(realk), intent(in) :: exc(nexc)
   real(realk), intent(inout) :: cpsd_exc(nexc)
   type(tensor), intent(inout) :: x1f(nexc)
   type(tensor), intent(in) :: x1_2(nexc)
   type(tensor), intent(inout) :: t1f
   real(realk), intent(in) :: co(nb,no), cv(nb,nv), fock(nb,nb)
   type(lsitem), intent(inout) :: lsit
   !> lofex information
   type(lofex_item), intent(inout), optional :: lofex_data

   real(realk) :: diag1_2, diag2_1, diag2_2, E, Etot
   integer :: i, output,ix

   output = DECinfo%output
   write(output,*) ""
   write(6,*) ""

   do i=1,nexc
      call cpsd3_excitation_energy(no,nv,nb,exc(i),x1f(i),t1f,co,cv,fock,lsit,E,diag2_1,diag2_2)

      ! calculate second order singles diagnostic = < R_1^(2) | R_1^(2) >
      diag1_2 = tensor_norm(x1_2(i))
      diag1_2 = diag1_2*diag1_2

      ! get total energy: CCS + CPSD2 + CPSD3
      Etot = exc(i) + cpsd_exc(i) + E

      ! print CPSD3 energy
      ix=i
      if(DECinfo%do_lofex) ix=lofex_data%iexc
      write(output,'(/,X,a,i4)')    'CPSD3: Analysis for state no. ', ix
      write(output,'(X,a)')         'CPSD3: ----------------------------'
      write(output,'(X,a,f15.7,a)') 'CPSD3:    Zero-th order energy, CIS/CCS         = ', exc(i)*hartree_to_eV,' eV'
      write(output,'(X,a,f15.7,a)') 'CPSD3:    Second order correction, CIS(D)/CPSD2 = ', cpsd_exc(i)*hartree_to_eV,' eV'
      write(output,'(X,a,f15.7,a)') 'CPSD3:    Third order correction, CPSD3         = ', E*hartree_to_eV,' eV'
      write(output,'(X,a,f15.7,a)') 'CPSD3:    Total third order excitation energy   = ', Etot*hartree_to_eV,' eV'
      write(output,'(X,a)')         'CPSD3:'
      write(output,'(X,a)')         'CPSD3: Diagnostics, (the smaller the better):'
      write(output,'(X,a,f15.7)')   'CPSD3:    < R_1^(2)   | R_1^(2)   >  = ', diag1_2
      write(output,'(X,a,f15.7)')   'CPSD3:    < R_2^(1)   | R_2^(1)   >  = ', diag2_1
      !write(output,'(X,a,f15.7)')   'CPSD3:    < R_2^(1,2) | R_2^(1,2) >  = ', diag2_1 + diag2_2

      write(6,'(/,X,a,i4)')    'CPSD3: Analysis for state no. ', ix
      write(6,'(X,a)')         'CPSD3: ----------------------------'
      write(6,'(X,a,f15.7,a)') 'CPSD3:    Zero-th order energy, CIS/CCS         = ', exc(i)*hartree_to_eV,' eV'
      write(6,'(X,a,f15.7,a)') 'CPSD3:    Second order correction, CIS(D)/CPSD2 = ', cpsd_exc(i)*hartree_to_eV,' eV'
      write(6,'(X,a,f15.7,a)') 'CPSD3:    Third order correction, CPSD3         = ', E*hartree_to_eV,' eV'
      write(6,'(X,a,f15.7,a)') 'CPSD3:    Total third order excitation energy   = ', Etot*hartree_to_eV,' eV'
      write(6,'(X,a)')         'CPSD3:'
      write(6,'(X,a)')         'CPSD3: Diagnostics, (the smaller the better):'
      write(6,'(X,a,f15.7)')   'CPSD3:    < R_1^(2)   | R_1^(2)   >  = ', diag1_2
      write(6,'(X,a,f15.7)')   'CPSD3:    < R_2^(1)   | R_2^(1)   >  = ', diag2_1
      !write(6,'(X,a,f15.7)')   'CPSD3:    < R_2^(1,2) | R_2^(1,2) >  = ', diag2_1 + diag2_2

      cpsd_exc(i) = Etot
   end do
   if (DECinfo%do_lofex) then
      lofex_data%excit(lofex_data%iexc) = cpsd_exc(1)
   else
      call print_cc_excit(MODEL_CCS,nexc,cpsd_exc,string='CPSD3   ')
   end if

end subroutine get_cpsd3_corrections


!> \brief get CC ground state energy
!> \author Janus Juul Eriksen, modified by Patrick Ettenhuber and TK
!> \date February 2013
function ccsolver_justenergy(ccmodel,MyMolecule,nbasis,nocc,nvirt,mylsitem,&
      & ccPrintLevel,fragment_job,Co_fc,ppfock_fc) result(ccenergy)

   implicit none

   !> CC model
   integer,intent(inout) :: ccmodel
   !> full molecule information
   type(fullmolecule), intent(inout) :: MyMolecule
   !> Number of occupied orbitals in full molecule/fragment AOS
   integer, intent(in) :: nocc
   !> Number of virtual orbitals in full molecule/fragment AOS
   integer, intent(in) :: nvirt
   !> Number of basis functions in full molecule/atomic extent
   integer, intent(in) :: nbasis
   !> Is this a fragment job (true) or a full molecular calculation (false)
   logical, intent(in) :: fragment_job
   !> LS item information
   type(lsitem), intent(inout) :: mylsitem
   !> How much to print? ( ccPrintLevel>0 --> print info stuff)
   integer, intent(in) :: ccPrintLevel
   !> Occupied MO coefficients  for fragment/full molecule (only used for Frozen core)
   real(realk), dimension(nbasis,nocc), intent(in),optional,target :: Co_fc
   !> Occ-occ block of Fock matrix in MO basis (only used for frozen core)
   real(realk), dimension(nocc,nocc), intent(in),optional,target :: ppfock_fc
   !type(array2) :: t1_final_arr2
   !type(array4) :: t2_final_arr4, VOVO_arr4
   type(tensor) :: t2_final,ccsdpt_t2,VOVO, mp2_amp
   type(tensor) :: t1_final,ccsdpt_t1,e4_mat_tot,e4_mat_tmp,e5_mat_tot
   type(tensor) :: t2f_local, VOVO_local
   type(tensor) :: m1_final, m2_final
   integer :: natoms,nfrags,ncore,nocc_tot,p,pdx,i
   type(decorbital), pointer :: occ_orbitals(:)
   type(decorbital), pointer :: virt_orbitals(:)
   logical, pointer :: orbitals_assigned(:)
   logical :: local,print_frags,abc
   ! Fragment and total energies as listed in decfrag type def "energies"
   real(realk), pointer :: FragEnergies(:,:,:), FragEnergies_tmp(:,:), ccenergies(:)
   real(realk) :: ccenergy
   integer :: nenergies, cc_sol_o, pT_4_o, pT_5_o, pT_full_o
   integer :: cc_sol_v, pT_4_v, pT_5_v, pT_full_v
   real(realk), pointer :: Co(:,:), Cv(:,:), oof(:,:),  vvf(:,:), fock(:,:),h(:)
   !> local variables 
   character(len=30) :: CorrEnergyString
   integer :: iCorrLen, nsingle, npair, njobs
   real(realk) :: norm_pt_1,norm_pt_2
   logical :: bg

   integer :: atom, j,a,b,job, job_n, atom_a, atom_b,imax,jmax,amax,bmax, dist
   real(realk) :: max_amp, dist_a1, dist_a2, dist_b1, dist_b2, dist_i1, the_dist, dist_j1, maxdist
   real(realk), pointer :: abs_overlap_oo(:,:)
   real(realk), pointer :: abs_overlap_vv(:,:)
   real(realk), pointer :: abs_overlap_ov(:,:)
   real(realk),pointer :: DistanceTableOrbAtomOcc(:,:),DistanceTableOrbAtomVirt(:,:)

   real(realk) :: time_CCSD_work, time_CCSD_comm, time_CCSD_idle
   real(realk) :: time_pT_work, time_pT_comm, time_pT_idle

   call time_start_phase(PHASE_WORK, swwork = time_CCSD_work, swcomm = time_CCSD_comm, swidle = time_CCSD_idle) 

   local= .true.
   bg   = mem_is_background_buf_init()
#ifdef VAR_MPI
   if(infpar%lg_nodtot>1)local=.false.
#endif
   h    => tensor_get_data_ptr(MyMolecule%Cv)
   Cv(1:nbasis,1:nvirt)   => h
   h    => tensor_get_data_ptr(MyMolecule%fock)
   fock(1:nbasis,1:nbasis) => h
   h    => tensor_get_data_ptr(MyMolecule%vvfock)
   vvf(1:nvirt,1:nvirt)  => h

   ! is this a frozen core calculation or not?
   if (DECinfo%frozencore) then

      ncore = MyMolecule%ncore

      if(.not. present(Co_fc)) then
         call lsquit('ccsolver_justenergy_pt: Occ MOs not present for frozencore!',-1)
      end if

      if(.not. present(ppfock_fc)) then
         call lsquit('ccsolver_justenergy_pt: Occ-occ Fock matrix not present for frozencore!',-1)
      end if

      Co  => Co_fc
      oof => ppfock_fc


   else
      ncore = 0
      h => tensor_get_data_ptr(MyMolecule%Co)
      Co(1:nbasis,1:nocc) => h
      h => tensor_get_data_ptr(MyMolecule%oofock)
      oof(1:nocc,1:nocc) => h
   end if

   ! nenergies is set to 8: a CC solver model plus pT corrections, 
   ! (4th order, 5th order and both), for both virt and occ partionings
   nenergies = 8
   call mem_alloc(ccenergies,nenergies)
   ccenergies = 0.0E0_realk
   cc_sol_o  = 1
   cc_sol_v  = 2
   pT_full_o = 3
   pT_full_v = 4
   pT_4_o    = 5
   pT_4_v    = 6
   pT_5_o    = 7
   pT_5_v    = 8

   print_frags = DECinfo%print_frags
   abc = DECinfo%abc
   
   if (print_frags) then ! should we print fragment energies?

      if (.not. DECinfo%pt_hack) then

         call ccsolver_job(ccmodel,Co,Cv,fock,nbasis,nocc,nvirt,mylsitem,ccPrintLevel, &
            & oof,vvf,ccenergies(cc_sol_o),VOVO,.false.,local,t1_final,t2_final, &
            & tb1f=m1_final, tb2f=m2_final)
   
         if(DECinfo%CCmultipliers)then
            ! MODIFY FOR NEW MODEL
            select case(ccmodel)
            case(MODEL_CCS)
               ! no ground state multipliers in CCS model
            case(MODEL_RICC2)
               call tensor_free(m1_final)
            case default
               call tensor_free(m2_final)
               if(DECinfo%use_singles)then
                  call tensor_free(m1_final)
               endif
            end select
         endif
      
         if(DECinfo%PL>1)then
            call time_start_phase(PHASE_WORK, dwwork = time_CCSD_work, dwcomm = time_CCSD_comm, dwidle = time_CCSD_idle, &
               &swwork = time_pT_work, swcomm = time_pT_comm, swidle = time_pT_idle, &
               &labeldwwork = 'MASTER WORK CC solver: ',&
               &labeldwcomm = 'MASTER COMM CC solver: ',&
               &labeldwidle = 'MASTER IDLE CC solver: ') 
         endif
      
         natoms   = MyMolecule%natoms
         nfrags   = MyMolecule%nfrags
         nocc_tot = MyMolecule%nocc

      endif

      if(ccmodel == MODEL_CCSDpT)then
 
         if (abc) then

            call tensor_init(ccsdpt_t1 , [nocc,nvirt], bg=bg)
            call tensor_init(ccsdpt_t2 , [nocc,nocc,nvirt,nvirt], bg=bg)

         else
 
            call tensor_init(ccsdpt_t1, [nvirt,nocc],bg=bg)
            call tensor_init(ccsdpt_t2, [nvirt,nvirt,nocc,nocc],bg=bg)
   
         endif

         call ccsdpt_driver(nocc,nvirt,nbasis,oof,vvf,Co,Cv,mylsitem,VOVO,t2_final,&
            & print_frags,abc,ccsdpt_singles=ccsdpt_t1,ccsdpt_doubles=ccsdpt_t2)

         if (DECinfo%pt_hack) then

            call tensor_print_norm_nrm(ccsdpt_t1,norm_pt_1)
            call tensor_print_norm_nrm(ccsdpt_t2,norm_pt_2)
            call tensor_free(ccsdpt_t1)
            call tensor_free(ccsdpt_t2)
            call mem_dealloc(ccenergies)
            ccenergy = (norm_pt_1 + norm_pt_2) * 1.0E-3_realk ! arbitrary value - only for testing...

            return

         endif
  
         ! now, reorder amplitude and integral arrays
         if (abc) then

            call tensor_reorder(ccsdpt_t1,[2,1]) ! order (i,a) --> (a,i)
            call tensor_reorder(ccsdpt_t2,[3,4,1,2]) ! order (i,j,a,b) --> (a,b,i,j)
     
         endif
 
         if(DECinfo%PL>1)then
            call time_start_phase(PHASE_WORK,dwwork = time_pT_work, dwcomm = time_pT_comm, dwidle = time_pT_idle, &
               &labeldwwork = 'MASTER WORK pT: ',&
               &labeldwcomm = 'MASTER COMM pT: ',&
               &labeldwidle = 'MASTER IDLE pT: ') 
         endif
   
      endif
  
      !FIXME: all the following should be implemented in PDM
      !THIS IS JUST A WORKAROUND, ccsolver_par gives PDM tensors if more than
      !one node is used
      call tensor_init(VOVO_local, tensor_get_dims(VOVO),     bg=bg)
      call tensor_init(t2f_local,  tensor_get_dims(t2_final), bg=bg)
      call tensor_cp_data( VOVO,     VOVO_local  )
      call tensor_cp_data( t2_final, t2f_local   )
      call tensor_reorder(t2f_local,[1,3,2,4]) ! t2 in the order (a,b,i,j)
      call tensor_reorder(VOVO_local,[1,3,2,4]) ! vovo integrals in the order (a,b,i,j)

      ! as we want to  print out fragment and pair interaction fourth-order energy contributions,
      ! then for locality analysis purposes we need occ_orbitals and
      ! virt_orbitals (adapted from fragment_energy.f90)
   
      ! -- Analyze basis and create orbitals
      call mem_alloc(occ_orbitals,nocc_tot)
      call mem_alloc(virt_orbitals,nvirt)
      call GenerateOrbitals_driver(MyMolecule,mylsitem,nocc_tot,nvirt,natoms, &
         & occ_orbitals,virt_orbitals)
   
      ! Orbital assignment
      call mem_alloc(orbitals_assigned,nfrags)
      orbitals_assigned=.false.
      if (DECinfo%onlyoccpart) then
         do p=1,nocc_tot
            pdx = occ_orbitals(p)%centralatom
            orbitals_assigned(pdx) = .true.
         end do
      else if (DECinfo%onlyvirtpart) then
         do p=1,nvirt
            pdx = virt_orbitals(p)%centralatom
            orbitals_assigned(pdx) = .true.
         end do
      else
         do p=1,nocc_tot
            pdx = occ_orbitals(p)%centralatom
            orbitals_assigned(pdx) = .true.
         end do
         do p=1,nvirt
            pdx = virt_orbitals(p)%centralatom
            orbitals_assigned(pdx) = .true.
         end do
      end if

      ! Summary print out
      nsingle = count(orbitals_assigned)
      npair   = nsingle*(nsingle-1)/2
      njobs   = nsingle + npair
      write(DECinfo%output,'(//,1X,a,i10)') 'FULL JOB SUMMARY: Number of single jobs = ', nsingle
      write(DECinfo%output,'(1X,a,i10)') 'FULL JOB SUMMARY: Number of pair jobs   = ', npair
      write(DECinfo%output,'(1X,a,i10,//)') 'FULL JOB SUMMARY: Total number of jobs  = ', njobs
   
      !DO NOT COMMIT THIS -- IF SOMEONE READS THIS, PLEASE MAKE ME (PETT) AWARE OF THIS ERROR
      !--------------------------------------------------------------------------------------
      !print *,"FOO THIS"
      !if( DECinfo%Hack2 )then
      !   ! Orbital-atom distances
      !   call mem_alloc(DistanceTableOrbAtomOcc,mymolecule%nocc,mymolecule%natoms)
      !   call mem_alloc(DistanceTableOrbAtomVirt,mymolecule%nvirt,mymolecule%natoms)
      !   call GetOrbAtomDistances(MyMolecule%nocc,MyMolecule%natoms,&
      !      & MyMolecule%Carmomocc,MyMolecule%AtomCenters,DistanceTableOrbAtomOcc)
      !   call GetOrbAtomDistances(MyMolecule%nvirt,MyMolecule%natoms,&
      !      & MyMolecule%Carmomvirt,MyMolecule%AtomCenters,DistanceTableOrbAtomVirt)

      !   maxdist = max(maxval(DistanceTableOrbAtomVirt),maxval(DistanceTableOrbAtomOcc))

      !   call mem_alloc(abs_overlap_vv,nvirt,nvirt)
      !   call II_absvalint(DECinfo%output,0,mylsitem%setting,Cv,Cv,nbasis,nvirt,nvirt,abs_overlap_vv,.true.,0.0E0_realk,.false.)
      !   call mem_alloc(abs_overlap_oo,nocc,nocc)
      !   call II_absvalint(DECinfo%output,0,mylsitem%setting,Co,Co,nbasis,nocc,nocc,abs_overlap_oo,.true.,0.0E0_realk,.false.)
      !   call mem_alloc(abs_overlap_ov,nocc,nvirt)
      !   call II_absvalint(DECinfo%output,0,mylsitem%setting,Co,Cv,nbasis,nocc,nvirt,abs_overlap_ov,.true.,0.0E0_realk,.false.)

      !   print *,"NOW THE PRINT SHOULD APPEAR"
      !   
      !   do job_n = 1, DECinfo%only_n_frag_jobs

      !      job = DECinfo%frag_job_nr(job_n)

      !      do atom=1,MyMolecule%natoms

      !         if(atom == job)then

      !            print*,"AMPLITUDE PRINT FOR ATOM",atom

      !            if( DECinfo%use_singles )then
      !               print*,""
      !               print*,"SINGLES:"
      !               do a = 1, nvirt
      !                  max_amp = 0.0E0_realk
      !                  do i = 1, nocc
      !                     if( occ_orbitals(ncore+i)%centralatom == atom .and.  abs(max_amp) < abs(t1_final%elm2(a,i)))then
      !                        max_amp = t1_final%elm2(a,i)
      !                     endif
      !                  enddo
      !                  print *,DistanceTableOrbAtomVirt(a,atom),max_amp
      !               enddo

      !               print*,"end"
      !               print*,""
      !               print*,"SINGLES SQUARED:"
      !               do a = 1, nvirt
      !                  atom_a  = virt_orbitals(a)%centralatom
      !                  dist_a1 = DistanceTableOrbAtomVirt(a,atom)
      !                  dist_a2 = MyMolecule%DistanceTable(atom,atom_a)
      !                  max_amp = 0.0E0_realk
      !                  do i = 1, nocc
      !                     if( occ_orbitals(ncore+i)%centralatom == atom )then
      !                        do j = 1, nocc
      !                           if( occ_orbitals(ncore+j)%centralatom == atom )then
      !                              do b = 1, nvirt
      !                                 atom_b  = virt_orbitals(b)%centralatom
      !                                 dist_b1 = DistanceTableOrbAtomVirt(b,atom)
      !                                 dist_b2 = MyMolecule%DistanceTable(atom,atom_b)
      !                                 if( dist_b1 <= dist_a1 .and. abs(max_amp) < abs(t1_final%elm2(a,i) * t1_final%elm2(b,j)))then
      !                                    max_amp = t1_final%elm2(a,i) * t1_final%elm2(b,j)
      !                                 endif
      !                              enddo
      !                           endif
      !                        enddo
      !                     endif
      !                  enddo
      !                  print *,dist_a1,max_amp
      !               enddo
      !               print*,"end"
      !            endif

      !            print*,""
      !            print*,"DOUBLES:"
      !            do a = 1, nvirt
      !               atom_a = virt_orbitals(a)%centralatom
      !               dist_a1 = DistanceTableOrbAtomVirt(a,atom)
      !               dist_a2 = MyMolecule%DistanceTable(atom,atom_a)
      !               max_amp = 0.0E0_realk
      !               do i = 1, nocc
      !                  if( occ_orbitals(ncore+i)%centralatom == atom )then
      !                     do j = 1, nocc
      !                        if( occ_orbitals(ncore+j)%centralatom == atom )then
      !                           do b = 1, nvirt
      !                              atom_b  = virt_orbitals(b)%centralatom
      !                              dist_b1 = DistanceTableOrbAtomVirt(b,atom)
      !                              dist_b2 = MyMolecule%DistanceTable(atom,atom_b)
      !                              if( dist_b1 <= dist_a1 .and. abs(max_amp) < abs(t2f_local%elm4(a,b,i,j)) )then
      !                                 max_amp = t2f_local%elm4(a,b,i,j) 
      !                              endif
      !                           enddo
      !                        endif
      !                     enddo
      !                  endif
      !               enddo
      !               print *,dist_a1, max_amp
      !            enddo
      !            print*,"end"

      !            print*,""
      !            print*,"DOUBLES VIRT:"
      !            do i = 1, nocc
      !               dist_i1 = DistanceTableOrbAtomOcc(ncore+i,atom)
      !               max_amp = 0.0E0_realk
      !               do j = 1, nocc
      !                  dist_j1 = DistanceTableOrbAtomOcc(ncore+j,atom)
      !                  if( dist_j1 <= dist_i1 )then
      !                     do b = 1, nvirt
      !                        if( virt_orbitals(b)%centralatom == atom )then
      !                           do a = 1, nvirt
      !                              if( virt_orbitals(a)%centralatom == atom .and.  abs(max_amp) < abs(t2f_local%elm4(a,b,i,j)))then
      !                                 max_amp = t2f_local%elm4(a,b,i,j) 
      !                              endif
      !                           enddo
      !                        endif
      !                     enddo
      !                  endif
      !               enddo
      !               print *,dist_i1,max_amp
      !            enddo
      !            print*,"end"

      !            print*,""
      !            print*,"CDmech:",VOVO_local%dims," no:",nocc,"nv:",nvirt
      !            do a=1,nvirt
      !               if( virt_orbitals(a)%centralatom /= atom )then
      !                  dist_a1 = DistanceTableOrbAtomVirt(a,atom)
      !                  max_amp = 0.0E0_realk
      !                  do i=1,nocc
      !                     if( occ_orbitals(ncore+i)%centralatom == atom )then
      !                        do j=1,nocc
      !                           if( occ_orbitals(ncore+j)%centralatom == atom )then
      !                              do b=1,nvirt
      !                                 if( virt_orbitals(b)%centralatom == atom )then
      !                                    if(abs(max_amp) < abs(VOVO_local%elm4(a,b,i,j)))then
      !                                       max_amp  = VOVO_local%elm4(a,b,i,j)
      !                                       imax = i
      !                                       jmax = j
      !                                       bmax = b
      !                                    endif
      !                                 endif
      !                              enddo
      !                           endif
      !                        enddo
      !                     endif
      !                  enddo
      !                  print *,dist_a1,max_amp
      !               endif
      !            enddo
      !            print*,"end"

      !            print*,""
      !            print*,"CDmech VIRT:"
      !            do i = 1, nocc
      !               dist_i1 = DistanceTableOrbAtomOcc(ncore+i,atom)
      !               max_amp = 0.0E0_realk
      !               do j = 1, nocc
      !                  dist_j1 = DistanceTableOrbAtomOcc(ncore+j,atom)
      !                  if( dist_j1 <= dist_i1 )then
      !                     do b = 1, nvirt
      !                        if( virt_orbitals(b)%centralatom == atom )then
      !                           do a = 1, nvirt
      !                              if( virt_orbitals(a)%centralatom == atom .and. &
      !                                 & abs(max_amp) < abs(VOVO_local%elm4(a,b,i,j)))then
      !                                 max_amp = VOVO_local%elm4(a,b,i,j) 
      !                              endif
      !                           enddo
      !                        endif
      !                     enddo
      !                  endif
      !               enddo
      !               print *,dist_i1,max_amp
      !            enddo
      !            print*,"end"

      !            print*,""
      !            print*,"LRmech:"
      !            do j=1,nocc
      !               if( occ_orbitals(ncore+j)%centralatom /= atom )then
      !                  dist_j1  = DistanceTableOrbAtomOcc(ncore+j,atom)
      !                  max_amp = 0.0E0_realk
      !                  do i=1,nocc
      !                     if( occ_orbitals(ncore+i)%centralatom == atom )then
      !                        do a=1,nvirt
      !                           if( virt_orbitals(a)%centralatom == atom )then
      !                              do b=1,nvirt
      !                                 if( virt_orbitals(b)%centralatom == occ_orbitals(ncore+j)%centralatom )then
      !                                    if(abs(max_amp) < abs(VOVO_local%elm4(a,b,i,j)))then
      !                                       max_amp  = VOVO_local%elm4(a,b,i,j)
      !                                    endif
      !                                 endif
      !                              enddo
      !                           endif
      !                        enddo
      !                     endif
      !                  enddo
      !                  print *,dist_j1,max_amp
      !               endif
      !            enddo
      !            print*,"end"


      !            print*,""
      !            print*,"OOFock:"
      !            do j=1,nocc
      !               dist_j1  = DistanceTableOrbAtomOcc(ncore+j,atom)
      !               max_amp = 0.0E0_realk
      !               do i=1,nocc
      !                  if( occ_orbitals(ncore+i)%centralatom == atom )then
      !                     if(abs(max_amp) < abs(oof(i,j)))then
      !                        max_amp = oof(i,j)
      !                     endif
      !                  endif
      !               enddo
      !               print *,dist_j1,max_amp
      !            enddo
      !            print*,"end"

      !            print*,""
      !            print*,"VVFock:"
      !            do a=1,nvirt
      !               dist_a1  = DistanceTableOrbAtomVirt(a,atom)
      !               max_amp = 0.0E0_realk
      !               do b=1,nvirt
      !                  if( virt_orbitals(b)%centralatom == atom )then
      !                     if(abs(max_amp) < abs(MyMolecule%vvfock%elm2(a,b)))then
      !                        max_amp  = MyMolecule%vvfock%elm2(a,b)
      !                     endif
      !                  endif
      !               end do
      !               print *,dist_a1,max_amp
      !            end do 
      !            print*,"end"

      !            print*,""
      !            print*,"AbsOverlapVV:"
      !            do a=1,nvirt
      !               dist_j1  = DistanceTableOrbAtomVirt(a,atom)
      !               max_amp = 0.0E0_realk
      !               do b=1,nvirt
      !                  if( virt_orbitals(b)%centralatom == atom )then
      !                     if(abs(max_amp) < abs(abs_overlap_vv(b,a)))then
      !                        max_amp = abs_overlap_vv(b,a)
      !                        imax = i
      !                     endif
      !                  endif
      !               enddo
      !               print *,dist_j1,max_amp
      !            enddo
      !            print*,"end"

      !            print*,""
      !            print*,"AbsOverlapOO:"
      !            do j=1,nocc
      !               dist_j1  = DistanceTableOrbAtomOcc(ncore+j,atom)
      !               max_amp = 0.0E0_realk
      !               do i=1,nocc
      !                  if( occ_orbitals(ncore+i)%centralatom == atom )then
      !                     if(abs(max_amp) < abs(abs_overlap_oo(i,j)))then
      !                        max_amp = abs_overlap_oo(i,j)
      !                        imax = i
      !                     endif
      !                  endif
      !               enddo
      !               print *,dist_j1,max_amp
      !            enddo
      !            print*,"end"

      !            print*,""
      !            print*,"AbsOverlap:"
      !            do a=1,nvirt
      !               dist_j1  = DistanceTableOrbAtomVirt(a,atom)
      !               max_amp = 0.0E0_realk
      !               do i=1,nocc
      !                  if( occ_orbitals(ncore+i)%centralatom == atom )then
      !                     if(abs(max_amp) < abs(abs_overlap_ov(i,a)))then
      !                        max_amp = abs_overlap_ov(i,a)
      !                        imax = i
      !                     endif
      !                  endif
      !               enddo
      !               print *,dist_j1,max_amp
      !            enddo
      !            print*,"end"
      !         endif
      !      enddo
      !   enddo
      !   call mem_dealloc(abs_overlap_vv)
      !   call mem_dealloc(abs_overlap_oo)
      !   call mem_dealloc(abs_overlap_ov)

      !endif
      !--------------------------------------------------------------------------------------

      ! Calculate single and pair fragments energies:
      call mem_alloc(FragEnergies,nfrags,nfrags,nenergies)
      call mem_alloc(FragEnergies_tmp,nfrags,nfrags)
   
      !if( DECinfo%Hack2 )then
      !   do job_n = 1, DECinfo%only_n_frag_jobs

      !      job = DECinfo%frag_job_nr(job_n)

      !      do atom=1,MyMolecule%natoms

      !         if(atom == job)then
      !            print *,"ENERGY PRINT FOR FRAGMENT",atom

      !            do dist=1,ceiling(max(maxval(DistanceTableOrbAtomOcc(:,atom)),maxval(DistanceTableOrbAtomVirt(:,atom))))

      !               FragEnergies     = 0.0E0_realk
      !               FragEnergies_tmp = 0.0E0_realk


      !               call solver_energy_full_mod(nocc,nvirt,nfrags,ncore,t2f_local,t1_final, &
      !                  & VOVO_local,occ_orbitals,virt_orbitals,FragEnergies(:,:,cc_sol_o), &
      !                  & FragEnergies(:,:,cc_sol_v),FragEnergies_tmp,dble(dist),DistanceTableOrbAtomOcc, &
      !                  & DistanceTableOrbAtomVirt,atom)


      !               if (.not.DECinfo%OnlyVirtPart) then
      !                  call print_atomic_fragment_energies_mod(atom,dble(dist),FragEnergies(atom,atom,1),&
      !                     &orbitals_assigned(atom), 'AF_HACK_OCC')
      !               end if
      !               if (.not.DECinfo%OnlyOccPart) then
      !                  call print_atomic_fragment_energies_mod(atom,dble(dist),FragEnergies(atom,atom,2),&
      !                     &orbitals_assigned(atom), 'AF_HACK_VIR')
      !               end if

      !            enddo
      !         endif
      !      enddo
      !   enddo
      !   call mem_dealloc(DistanceTableOrbAtomOcc)
      !   call mem_dealloc(DistanceTableOrbAtomVirt)
      !endif

      FragEnergies     = 0.0E0_realk
      FragEnergies_tmp = 0.0E0_realk

      if (DECinfo%DECNP) then
         call solver_decnp_full(nocc,nvirt,nfrags,ncore,t2f_local,t1_final, &
            & VOVO_local,occ_orbitals,virt_orbitals,FragEnergies(:,:,cc_sol_o), &
            & FragEnergies(:,:,cc_sol_v),FragEnergies_tmp)
      else
         call solver_energy_full(nocc,nvirt,nfrags,ncore,t2f_local,t1_final, &
            & VOVO_local,occ_orbitals,virt_orbitals,FragEnergies(:,:,cc_sol_o), &
            & FragEnergies(:,:,cc_sol_v),FragEnergies_tmp)
      end if


      if(ccmodel == MODEL_CCSDpT)then
         if (DECinfo%DECNP) then
            ! now we calculate fourth-order and fifth-order energies
            call ccsdpt_decnp_e4_full(nocc,nvirt,nfrags,ncore,t2f_local,ccsdpt_t2,occ_orbitals,&
               & virt_orbitals,FragEnergies(:,:,pT_4_o),FragEnergies(:,:,pT_4_v), &
               & FragEnergies_tmp,ccenergies(pT_4_o))

            call ccsdpt_decnp_e5_full(nocc,nvirt,nfrags,ncore,t1_final,ccsdpt_t1,&
               & occ_orbitals,virt_orbitals,FragEnergies(:,:,pT_5_o),FragEnergies(:,:,pT_5_v), &
               & ccenergies(pT_5_o))
         else
            ! now we calculate fourth-order and fifth-order energies
            call ccsdpt_energy_e4_full(nocc,nvirt,nfrags,ncore,t2f_local,ccsdpt_t2,occ_orbitals,&
               & virt_orbitals,FragEnergies(:,:,pT_4_o),FragEnergies(:,:,pT_4_v), &
               & FragEnergies_tmp,ccenergies(pT_4_o))

            call ccsdpt_energy_e5_full(nocc,nvirt,nfrags,ncore,t1_final,ccsdpt_t1,&
               & occ_orbitals,virt_orbitals,FragEnergies(:,:,pT_5_o),FragEnergies(:,:,pT_5_v), &
               & ccenergies(pT_5_o))
         end if

         ! calculate total (T) contributions:
         ccenergies(pT_full_o) = ccenergies(pT_4_o)+ccenergies(pT_5_o)
         FragEnergies(:,:,pT_full_o:pT_full_v) = FragEnergies(:,:,pT_4_o:pT_4_v) &
            & + FragEnergies(:,:,pT_5_o:pT_5_v)

      endif

      ! Print all fragment energies
      call print_fragment_energies_full(nfrags,FragEnergies,ccenergies,orbitals_assigned,&
         & mymolecule%DistanceTable)
   
      do i=1,nocc_tot
         call orbital_free(occ_orbitals(i))
      end do
   
      call mem_dealloc(occ_orbitals)
   
      do i=1,nvirt
         call orbital_free(virt_orbitals(i))
      end do
      call mem_dealloc(virt_orbitals)
      call mem_dealloc(orbitals_assigned)
   
      ! release stuff
      call mem_dealloc(FragEnergies)
      call mem_dealloc(FragEnergies_tmp)

      if (tensor_is_initialized(t2f_local)) call tensor_free(t2f_local)
      if (tensor_is_initialized(VOVO_local)) call tensor_free(VOVO_local)
   
   else ! we do not print fragment energies

      if (.not. DECinfo%pt_hack) then

         call ccsolver_job(ccmodel,Co,Cv,fock,nbasis,nocc,nvirt,mylsitem,ccPrintLevel, &
            & oof,vvf,ccenergies(cc_sol_o),VOVO,.false.,local,t1_final,t2_final, &
            & tb1f=m1_final, tb2f=m2_final)

         if(DECinfo%CCmultipliers)then
            ! MODIFY FOR NEW MODEL
            select case(ccmodel)
            case(MODEL_CCS)
               ! no ground state multipliers in CCS model
            case(MODEL_RICC2)
               call tensor_free(m1_final)
            case default
               call tensor_free(m2_final)
               if(DECinfo%use_singles)then
                  call tensor_free(m1_final)
               endif
            end select
         endif
   
         if(DECinfo%PL>1)then
            call time_start_phase(PHASE_WORK, dwwork = time_CCSD_work, dwcomm = time_CCSD_comm, dwidle = time_CCSD_idle, &
               &swwork = time_pT_work, swcomm = time_pT_comm, swidle = time_pT_idle, &
               &labeldwwork = 'MASTER WORK CC solver: ',&
               &labeldwcomm = 'MASTER COMM CC solver: ',&
               &labeldwidle = 'MASTER IDLE CC solver: ')
         endif
   
      else

         if (abc) then
            call tensor_init(t1_final,[nocc,nvirt])
         else
            call tensor_init(t1_final,[nvirt,nocc])
         endif
         call tensor_random(t1_final)
         call tensor_scale(t1_final,1.0E-1_realk)

      endif
 
      if(ccmodel == MODEL_CCSDpT)then

         if (abc) call tensor_reorder(t1_final,[2,1]) 

         call ccsdpt_driver(nocc,nvirt,nbasis,oof,vvf,Co,Cv,mylsitem,VOVO,t2_final,print_frags,&
            & abc,e4=ccenergies(pT_4_o),e5=ccenergies(pT_5_o),ccsd_singles=t1_final)

         ! sum up energies
         ccenergies(pT_full_o) = ccenergies(pT_4_o) + ccenergies(pT_5_o)

         if(DECinfo%PL>1)then
            call time_start_phase(PHASE_WORK,dwwork = time_pT_work, dwcomm = time_pT_comm, dwidle = time_pT_idle, &
               &labeldwwork = 'MASTER WORK pT: ',&
               &labeldwcomm = 'MASTER COMM pT: ',&
               &labeldwidle = 'MASTER IDLE pT: ')
         endif

      endif

      CorrEnergyString = 'correlation energy            '
      iCorrLen = 18
      write(DECinfo%output,*)
      write(DECinfo%output,*)
      write(DECinfo%output,*)
      !MODIFY FOR NEW MODEL
      if(ccmodel == MODEL_RPA)then
         write(DECinfo%output,'(1X,a,a,a,g20.10)') 'RPA ', &
            & CorrEnergyString(1:iCorrLen),' : ', ccenergies(cc_sol_o)
      elseif(ccmodel == MODEL_SOSEX)then
         write(DECinfo%output,'(1X,a,a,a,g20.10)') 'SOSEX ', &
            & CorrEnergyString(1:iCorrLen),' : ', ccenergies(cc_sol_o)
      else if(ccmodel == MODEL_MP2)then
         write(DECinfo%output,'(1X,a,a,a,g20.10)') 'MP2 ', &
            & CorrEnergyString(1:iCorrLen),' : ', ccenergies(cc_sol_o)
      else if(ccmodel == MODEL_CC2)then
         write(DECinfo%output,'(1X,a,a,a,g20.10)') 'CC2 ', &
            & CorrEnergyString(1:iCorrLen),' : ', ccenergies(cc_sol_o)
      else if(ccmodel == MODEL_RICC2)then
         write(DECinfo%output,'(1X,a,a,a,g20.10)') 'RICC2 ', &
            & CorrEnergyString(1:iCorrLen),' : ', ccenergies(cc_sol_o)
      else if(ccmodel == MODEL_CCSD)then
         write(DECinfo%output,'(1X,a,a,a,g20.10)') 'CCSD ', &
            & CorrEnergyString(1:iCorrLen),' : ', ccenergies(cc_sol_o)
      else if(ccmodel == MODEL_CCSDpT)then
         write(DECinfo%output,'(1X,a,a,a,g20.10)') 'CCSD ', &
            & CorrEnergyString(1:iCorrLen),' : ', ccenergies(cc_sol_o)
         write(DECinfo%output,'(1X,a,g20.10)') '(T) correlation energy  : ', &
            & ccenergies(pT_full_o)
         write(DECinfo%output,'(1X,a,g20.10)') '(T) 4th order energy    : ', &
            & ccenergies(pT_4_o)
         write(DECinfo%output,'(1X,a,g20.10)') '(T) 5th order energy    : ', &
            & ccenergies(pT_5_o)
         write(DECinfo%output,*)
         write(DECinfo%output,'(1X,a,a,a,g20.10)') 'Total CCSD(T) ', &
            & CorrEnergyString(1:iCorrLen),' : ', ccenergies(cc_sol_o)+ccenergies(pT_full_o)
      end if
      write(DECinfo%output,*)

   endif

   write(DECinfo%output,*)
   write(DECinfo%output,*)
   write(DECinfo%output,'(4X,a)') '******************************************************************************'
   write(DECinfo%output,'(4X,3a)') '*                      Full ',DECinfo%cc_models(ccmodel), &
      & ' calculation is done !                   *'
   write(DECinfo%output,'(4X,a)') '******************************************************************************'
   write(DECinfo%output,*)


   ! now update ccenergy with ccsd(t) correction
   ccenergy = ccenergies(cc_sol_o) + ccenergies(pT_full_o)


   if (ccmodel == MODEL_CCSDpT) then
      if (DECinfo%print_frags) then
         call tensor_free(ccsdpt_t2)
         call tensor_free(ccsdpt_t1)
      endif
   endif

   call mem_dealloc(ccenergies)
!else mod unreleased

   if (tensor_is_initialized(t1_final)) call tensor_free(t1_final)

   if (.not. DECinfo%pt_hack) then
      if (tensor_is_initialized(t2_final)) call tensor_free(t2_final)
      if (tensor_is_initialized(VOVO)) call tensor_free(VOVO)
   endif

end function ccsolver_justenergy

!> \brief get CCSD ground state energy and amplitudes in real format
!> \author TK
!> \date February 2013
function fullccsd_EnergyAndAmp(MyMolecule,nbasis,nocc,nvirt,mylsitem,&
      & ccPrintLevel,Taibj,Tai) result(ccenergy)
  implicit none
  !> full molecule information
  type(fullmolecule), intent(inout) :: MyMolecule
  !> Number of occupied orbitals in full molecule/fragment AOS
  integer, intent(in) :: nocc
  !> Number of virtual orbitals in full molecule/fragment AOS
  integer, intent(in) :: nvirt
  !> Number of basis functions in full molecule/atomic extent
  integer, intent(in) :: nbasis
  !> LS item information
  type(lsitem), intent(inout) :: mylsitem
  !> How much to print? ( ccPrintLevel>0 --> print info stuff)
  integer, intent(in) :: ccPrintLevel
  !> Doubles Amplitudes
  real(realk),pointer :: Taibj(:,:,:,:)
  !> Singles Amplitudes
  real(realk),pointer :: Tai(:,:)
  type(tensor) :: t2_final,VOVO,t1_final
  real(realk) :: ccenergy
  integer :: ncore,dims2(2),dims4(4)
  logical :: local,print_frags,abc
  real(realk), pointer :: Co(:,:), Cv(:,:), oof(:,:),  vvf(:,:), fock(:,:),h(:)
  local= .true.
#ifdef VAR_MPI
  if(infpar%lg_nodtot>1)local=.false.
#endif
  h    => tensor_get_data_ptr(MyMolecule%Cv)
  Cv(1:nbasis,1:nvirt)   => h
  h    => tensor_get_data_ptr(MyMolecule%fock)
  fock(1:nbasis,1:nbasis) => h
  h    => tensor_get_data_ptr(MyMolecule%vvfock)
  vvf(1:nvirt,1:nvirt)  => h
  ! is this a frozen core calculation or not?
  if (DECinfo%frozencore) call lsquit('frozen core not implemented ',-1)
  ncore = 0
  h => tensor_get_data_ptr(MyMolecule%Co)
  Co(1:nbasis,1:nocc) => h
  h => tensor_get_data_ptr(MyMolecule%oofock)
  oof(1:nocc,1:nocc) => h
  if (DECinfo%pt_hack) call lsquit('pt_hack not implemented ',-1)
  call ccsolver_job(MODEL_CCSD,Co,Cv,fock,nbasis,nocc,nvirt,mylsitem,&
       & ccPrintLevel,oof,vvf,ccenergy,VOVO,.false.,local,t1_final,t2_final)
  if(DECinfo%CCmultipliers)call lsquit('CCmultipliers not implemented',-1) 
  write(DECinfo%output,'(1X,a,g20.10)') 'CCSD correlation energy', ccenergy
  if (tensor_is_initialized(VOVO))then
     call tensor_free(VOVO)
  endif
  if (tensor_is_initialized(t2_final))then
     call mem_alloc(Taibj,nvirt,nocc,nvirt,nocc)
     call tensor_convert(t2_final,Taibj)
     call tensor_free(t2_final)
  endif
  if (tensor_is_initialized(t1_final))then
     call mem_alloc(Tai,nvirt,nocc)
     call tensor_convert(t1_final,Tai)
     call tensor_free(t1_final)
  endif

end function fullccsd_EnergyAndAmp


!> \brief For a given fragment, calculate singles and doubles amplitudes and
!> two-electron integrals (a i | bj ) required for CC energy.
!> Intended to be used for CC2 and CCSD (and NOT for MP2).
!> \author Kasper Kristensen, heavily modifed by PE
!> \date January 2012
subroutine fragment_ccsolver(frag,t1,t2,VOVO,tb1,tb2,mol,lofex_data)

   implicit none

   !> Fragment info (only t1 information in frag may be changed here)
   type(decfrag), intent(inout) :: frag
   !> Singles amplitudes t1(a,i)
   type(tensor),intent(inout) :: t1
   !> Doubles amplitudes t2(a,i,b,j)
   type(tensor),intent(inout) :: t2
   !> Two electron integrals (a i | b j) stored as (a,i,b,j)
   type(tensor),intent(inout) :: VOVO
   !> Singles multipliers tb1(a,i)
   type(tensor),intent(inout), optional :: tb1
   !> Doubles multipliers tb2(a,i,b,j)
   type(tensor),intent(inout), optional :: tb2
   !> Full molecule info
   type(fullmolecule), intent(in), optional :: mol
   !> lofex information
   type(lofex_item), intent(inout), optional :: lofex_data

   !INTERNAL PARAMETERS
   type(tensor) :: mp2_amp
   integer :: dims(2)
   real(realk) :: ccenergy
   logical :: local

   ! Sanity check: This routine is not intended for MP2 (except for DECNP)
   if(frag%ccmodel == MODEL_MP2 .and. (.not.DECinfo%DECNP)) then
      call lsquit('fragment_ccsolver cannot be used for MP2!',&
      & DECinfo%output)
   end if

   local=.true.
#ifdef VAR_MPI
   if(infpar%lg_nodtot>1) local = .false.
#endif


   ! If frag%t1_stored is TRUE, then we reuse the singles amplitudes
   ! from previous fragment calculations to describe long-range
   ! singles effects.
   ! In this case the fragment t1 amplitudes are stored in frag%t1
   if(frag%t1_stored) then
      dims(1) = frag%nvirtAOS
      dims(2) = frag%noccAOS
      call tensor_init(t1,dims)
      call tensor_convert(frag%t1,t1)
   end if

   call ccsolver_job(frag%ccmodel,frag%Co,frag%Cv,frag%fock,frag%nbasis,frag%noccAOS,&
      & frag%nvirtAOS,frag%mylsitem,DECinfo%PL,frag%ppfock,frag%qqfock,ccenergy,&
      & VOVO,frag%t1_stored,local,t1,t2,tb1f=tb1,tb2f=tb2,frag=frag,mol=mol,lofex_data=lofex_data)


   ! Save singles amplitudes in fragment structure
   if(DECinfo%SinglesPolari) then
      call save_fragment_t1_AOSAOSamplitudes(frag,t1%p%p)
   end if


end subroutine fragment_ccsolver


!> \brief Solve MP2 equation:
!> RHS_{bjai} =  - sum_{c} t_{bjci} F_{ca}
!>               - sum_{c} t_{aicj} F_{cb}
!>               + sum_{k} t_{bjak} F_{ki}
!>               + sum_{k} t_{aibk} F_{kj}
!> It is assumed that RHS_{bjai} = R_{aibj} !
!> \author Patrick Ettenhuber adapted from Kasper Kristensen
!> \date October 2014
subroutine mp2_solver_frag(frag,RHS,t2,rhs_input,mp2_energy)

   implicit none
   !> fragment
   type(decfrag), intent(inout) :: frag 
   !> RHS array
   type(tensor), intent(inout)  :: RHS
   !> Solution array
   type(tensor), intent(inout)  :: t2
   !> logical to specify whether to use the supplied RHS or calculate it in the
   !solver
   logical, intent(in)          :: rhs_input
   !> output mp2 energy
   real(realk), intent(out), optional   :: mp2_energy
   real(realk)  :: tcpu1,twall1,tcpu2,twall2
   real(realk) :: e
   integer :: Ncore, no, nv, nb
   logical :: local

   call LSTIMER('START',tcpu1,twall1,DECinfo%output)

   local = .true.
#ifdef VAR_MPI
   local = (infpar%lg_nodtot==1)
#endif

   !if(DECinfo%array4OnFile) then ! RHS and t2 values are stored on file
   !   call mp2_solver_file(nocc,nvirt,ppfock,qqfock,RHS,t2)
   !else ! RHS and t2 values are stored in memory
   !   call mp2_solver_mem(nocc,nvirt,ppfock,qqfock,RHS,t2)
   !end if

   nb    = frag%nbasis
   nv    = frag%nvirtAOS
   no    = frag%noccAOS
   Ncore = frag%ncore

   call ccsolver_fort_interface(MODEL_MP2,frag%Co,frag%Cv,frag%fock,nb,&
      & no,nv, frag%mylsitem,DECinfo%PL,e,RHS,.false.,local,SOLVE_AMPLITUDES,frag=frag,&
      &  p4=t2)

   if(present(mp2_energy)) mp2_energy = e

   call LSTIMER('START',tcpu2,twall2,DECinfo%output)

end subroutine mp2_solver_frag


!> \brief Solve MP2 equation:
!> RHS_{bjai} =  - sum_{c} t_{bjci} F_{ca}
!>               - sum_{c} t_{aicj} F_{cb}
!>               + sum_{k} t_{bjak} F_{ki}
!>               + sum_{k} t_{aibk} F_{kj}
!> It is assumed that RHS_{bjai} = R_{aibj} !
!> \author Patrick Ettenhuber adapted from Kasper Kristensen
!> \date October 2014
subroutine mp2_solver_mol(mol,mls,RHS,t2,rhs_input,mp2_energy)

   implicit none
   !> Full molecular information
   type(fullmolecule), intent(inout) :: mol 
   !corresponding lsitem info
   type(lsitem), intent(inout)  :: mls
   !> RHS array
   type(tensor), intent(inout)  :: RHS
   !> Solution array
   type(tensor), intent(inout)  :: t2
   !> logical to specify whether to use the supplied RHS or calculate it in the
   !solver
   logical, intent(in)          :: rhs_input
   !> output mp2 energy
   real(realk), intent(out), optional   :: mp2_energy

   !internal variables
   real(realk)  :: tcpu1,twall1,tcpu2,twall2
   real(realk)  :: e
   real(realk), pointer :: Co(:,:),oof(:,:)
   integer :: Ncore, no, nv, nb, i, j
   logical :: local

   call LSTIMER('START',tcpu1,twall1,DECinfo%output)

   if( mol%mem_distributed )then
      call lsquit("ERROR(mp2_solver_mol) not implemented for distributed mol",-1)
   endif

   local = .true.
#ifdef VAR_MPI
   local = (infpar%lg_nodtot==1)
#endif

   !if(DECinfo%array4OnFile) then ! RHS and t2 values are stored on file
   !   call mp2_solver_file(nocc,nvirt,ppfock,qqfock,RHS,t2)
   !else ! RHS and t2 values are stored in memory
   !   call mp2_solver_mem(nocc,nvirt,ppfock,qqfock,RHS,t2)
   !end if

   nb    = mol%nbasis
   nv    = mol%nvirt
   Ncore = mol%ncore

   if(DECinfo%frozencore) then

      no = mol%nval

      ! Only copy valence orbitals

      call mem_alloc(Co,nb,no)
      call mem_alloc(oof,no,no)

      do i=1,no
         do j=1,nb
            Co(j,i) = tensor_get_elm(mol%Co,[j,i+Ncore])
         enddo
      end do

      ! Fock valence
      do j=1,no
         do i=1,no
            oof(i,j) = tensor_get_elm(mol%oofock,[i+Ncore,j+Ncore])
         end do
      end do

   else
      ! No frozen core, simply copy elements for all occupied orbitals
      no = mol%nocc

      call mem_alloc(Co,nb,no)
      call mem_alloc(oof,no,no)

      call tensor_convert(mol%Co,Co)
      call tensor_convert(mol%oofock,oof)

   end if

   call ccsolver_fort_interface(MODEL_MP2,Co,mol%Cv%p%p,mol%fock%p%p,nb,no,nv,mls,DECinfo%PL,&
      & e,RHS,.false.,local,SOLVE_AMPLITUDES, p4=t2)

   if(present(mp2_energy)) mp2_energy = e

   call mem_dealloc(Co)
   call mem_dealloc(oof)

   call LSTIMER('START',tcpu2,twall2,DECinfo%output)
end subroutine mp2_solver_mol


!!> \brief Solve MP2 equation when RHS and t2 are values are stored in memory.
!!> See mp2_solver for details about the equation.
!!> \author Kasper Kristensen
!!> \date February 2011
!subroutine mp2_solver_mem(nocc,nvirt,ppfock,qqfock,RHS,t2)
!
!   implicit none
!   !> Number of occupied orbitals (dimension of ppfock)
!   integer, intent(in) :: nocc
!   !> Number of virtupied orbitals (dimension of qqfock)
!   integer, intent(in) :: nvirt
!   !> Occupied-occupied block of Fock matrix
!   real(realk) :: ppfock(nocc,nocc)
!   !> virtupied-virtupied block of Fock matrix
!   real(realk) :: qqfock(nvirt,nvirt)
!   !> RHS array
!   type(array4), intent(in) :: RHS
!   !> Solution array
!   type(array4), intent(inout) :: t2
!   type(array4) :: tmp1,tmp2
!   real(realk),pointer :: Cocc_data(:,:), Cvirt_data(:,:), Socc(:,:), Svirt(:,:)
!   real(realk),pointer :: EVocc(:), EVvirt(:)
!   type(array2) :: Cocc, Cvirt
!   integer :: I,J,A,B
!   real(realk) :: tcpu, twall, deltaF
!   integer :: dims(4), occdims(2), virtdims(2)
!   ! real(realk) :: test
!
!
!   ! Strategy for solving MP2 equation:
!   ! 1. Find basis where Fock matrix is diagonal
!   ! 2. Transform 2-electron integrals to diagonal basis
!   ! 3. In diagonal basis the solution is trivial and the amplitudes are found.
!   ! 4. Transform amplitudes in diagonal basis back to LCM basis.
!
!   call LSTIMER('START',tcpu,twall,DECinfo%output)
!
!
!   write(DECinfo%output,*)
!   write(DECinfo%output,*) 'Entering MP2 solver - store array values in memory'
!   write(DECinfo%output,*)
!
!
!   ! Sanity checks
!   ! *************
!   ! Check that nvirt /= 0.
!   if(nvirt<1 .or. nocc<1) then
!      write(DECinfo%output,*) 'Number of occupied orbitals = ', nocc
!      write(DECinfo%output,*) 'Number of virtupied orbitals = ', nvirt
!      call lsquit('Error in mp2_solver: Number of orbitals is smaller than one!', DECinfo%output)
!   endif
!
!
!
!
!   ! Initialize stuff
!   ! ****************
!   dims = [nvirt,nocc,nvirt,nocc]
!   occdims = [nocc,nocc]
!   virtdims = [nvirt,nvirt]
!
!
!
!
!   ! 1. Solve Fock eigenvalue problem - each block separately
!   ! ********************************************************
!
!   ! OCCUPIED-OCCUPIED BLOCK
!   ! '''''''''''''''''''''''
!
!   ! Eigenvectors
!   call mem_alloc(Cocc_data,nocc,nocc)
!
!   ! Eigenvalues
!   call mem_alloc(EVocc,nocc)
!
!   ! The overlap matrix is simply the unit matrix because
!   ! the LCM/MLM basis is orthogonal.
!   call mem_alloc(Socc,nocc,nocc)
!   Socc=0.0E0_realk
!   do i=1,nocc
!      Socc(i,i) = 1E0_realk
!   end do
!
!   ! Solve eigenvalue problem
!   call solve_eigenvalue_problem(nocc,ppfock,Socc,EVocc,Cocc_data)
!
!   ! For later, it is convenient to keep eigenvectors in array2 form
!   Cocc = array2_init(occdims,Cocc_data)
!
!   ! Done with some matrices
!   call mem_dealloc(Cocc_data)
!   call mem_dealloc(Socc)
!
!
!
!
!   ! VIRTUAL-VIRTUAL BLOCK
!   ! '''''''''''''''''''''
!
!   ! Eigenvectors
!   call mem_alloc(Cvirt_data,nvirt,nvirt)
!
!   ! Eigenvalues
!   call mem_alloc(EVvirt,nvirt)
!
!   ! Unit overlap for virtual space
!   call mem_alloc(Svirt,nvirt,nvirt)
!   Svirt=0.0E0_realk
!   do i=1,nvirt
!      Svirt(i,i) = 1E0_realk
!   end do
!
!   ! Solve eigenvalue problem
!   call solve_eigenvalue_problem(nvirt,qqfock,Svirt,EVvirt,Cvirt_data)
!
!   ! For later, it is convenient to keep eigenvectors in array2 form
!   Cvirt = array2_init(virtdims,Cvirt_data)
!
!   ! Done with some matrices
!   call mem_dealloc(Cvirt_data)
!   call mem_dealloc(Svirt)
!
!
!   call LSTIMER('SOLVE: EIVAL',tcpu,twall,DECinfo%output)
!
!
!
!   ! 2. Transform two-electron integrals to diagonal basis
!   ! *****************************************************
!
!   ! Using notation that (a,i,b,j) are LCM indices
!   ! and (A,I,B,J) are indices in the diagonal basis,
!   ! we want to carry out the transformations:
!   ! RHS_{AIBJ} = sum_{aibj} C_{aA} C_{iI} C_{bB} C_{jJ} RHS_{aibj} (*)
!
!   ! 1. Init temporary array
!   tmp1= array4_init(dims)
!
!   ! 2. Index A: RHS(a,i,b,j) --> tmp1(A,i,b,j)
!   call array4_contract1(RHS,Cvirt,tmp1,.true.)
!
!   ! 3. Index I: tmp1(A,i,b,j) --> tmp1(i,A,b,j) --> tmp2(I,A,b,j)
!   call array4_reorder(tmp1,[2,1,3,4])
!   tmp2= array4_init([nocc,nvirt,nvirt,nocc])
!
!   call array4_contract1(tmp1,Cocc,tmp2,.true.)
!   call array4_free(tmp1)
!
!   ! 4. Index J: tmp2(I,A,b,j) --> tmp2(j,b,A,I) --> tmp1(J,b,A,I)
!   call array4_reorder(tmp2,[4,3,2,1])
!   tmp1= array4_init([nocc,nvirt,nvirt,nocc])
!   call array4_contract1(tmp2,Cocc,tmp1,.true.)
!   call array4_free(tmp2)
!
!   ! 5. Index B: tmp1(J,b,A,I) --> tmp1(b,J,A,I) --> t2(B,J,A,I)
!   call array4_reorder(tmp1,[2,1,3,4])
!   t2 = array4_init(dims)
!   call array4_contract1(tmp1,Cvirt,t2,.true.)
!   call array4_free(tmp1)
!
!   ! Now t2 contains the two-electron integrals (AI|BJ) = (BJ|AI) in the order (B,J,A,I).
!   ! [Due to the symmetry it is not necessary to reorder t2 back to (A,I,B,J)].
!
!
!   call LSTIMER('SOLVE: TRANS 1',tcpu,twall,DECinfo%output)
!
!
!
!   ! 3. Solve MP2 equation in the diagonal basis
!   ! *******************************************
!
!   ! In the diagonal basis the solution to the MP2 equation is trivial!
!   ! The equation:
!   ! RHS_{bjai} =  - sum_{c} t_{bjci} F_{ca}
!   !               - sum_{c} t_{aicj} F_{cb}
!   !               + sum_{k} t_{bjak} F_{ki}
!   !               + sum_{k} t_{aibk} F_{kj}
!   !
!   ! simply becomes (using t_{BJAI} = t_{AIBJ}):
!   !
!   ! RHS_{BJAI} =  - t_{BJAI} F_{AA}
!   !               - t_{AIBJ} F_{BB}
!   !               + t_{BJAI} F_{II}
!   !               + t_{AIBJ} F_{JJ}
!   !            =  t_{BJAI} [ F_{II} + F_{JJ} - F_{AA} - F_{BB} ]
!   !
!   ! In other words:
!   !
!   ! t_{BJAI} = RHS_{BJAI} / [ F_{II} + F_{JJ} - F_{AA} - F_{BB} ] (**)
!   !
!
!   ! Recalling that currently t_{BJAI} = RHS_{BJAI} and that the
!   ! Fock matrix in the diagonal basis are the eigenvalues EVocc and EVvirt -
!   ! we simply modify the t2 elements as follows:
!
!   !    test=0E0_realk
!   do I=1,nocc
!      do A=1,nvirt
!         do J=1,nocc
!            do B=1,nvirt
!
!               ! deltaF = F_{II} + F_{JJ} - F_{AA} - F_{BB}
!               deltaF = EVocc(I) + EVocc(J) - EVvirt(A) - EVvirt(B)
!
!               ! Sanity check
!               if( abs(deltaF) < 1e-9_realk ) then
!                  write(DECinfo%output,*) 'WARNING: SMALL NUMBERS OCCURING IN SOLVER!!!'
!                  write(DECinfo%output,*) 'WARNING: SOLVER MAY BE UNSTABLE!!!'
!                  write(DECinfo%output,*) 'Delta epsilon value = ', deltaF
!               end if
!
!               ! Canonical energy check
!               ! test = test &
!               ! & + (2E0_realk*t2%val(B,J,A,I) - t2%val(B,I,A,J))*t2%val(B,J,A,I)/deltaF
!
!               ! t2 according to (**)
!               t2%val(B,J,A,I) = t2%val(B,J,A,I)/deltaF
!
!            end do
!         end do
!      end do
!   end do
!
!   call LSTIMER('SOLVE: CALC T2',tcpu,twall,DECinfo%output)
!
!
!
!
!   ! 4. Transform amplitudes back to LCM/MLM basis
!   ! *********************************************
!
!   ! Since LCM/MLM and the diagonal basis are connected by a unitary
!   ! transformation this basically corresponds to repeating step 2
!   ! above with the transposed transformation matrices:
!   !
!   ! t_{aibj} = sum_{AIBJ} C_{Aa} C_{Ia} C_{Bb} C_{Jj} t_{AIBJ}
!
!   ! 1. Transpose transformation matrices
!   call array2_transpose(Cocc)
!   call array2_transpose(Cvirt)
!
!   ! 2. Index A: t(A,I,B,J) --> tmp1(a,I,B,J)
!   tmp1= array4_init(dims)
!   call array4_contract1(t2,Cvirt,tmp1,.true.)
!   call array4_free(t2)
!
!   ! 3. Index I: tmp1(a,I,B,J) --> tmp1(I,a,B,J) --> tmp2(i,a,B,J)
!   call array4_reorder(tmp1,[2,1,3,4])
!   tmp2= array4_init([nocc,nvirt,nvirt,nocc])
!   call array4_contract1(tmp1,Cocc,tmp2,.true.)
!   call array4_free(tmp1)
!
!   ! 4. Index J: tmp2(i,a,B,J) --> tmp2(J,B,a,i) --> tmp1(j,B,a,i)
!   call array4_reorder(tmp2,[4,3,2,1])
!   tmp1 = array4_init([nocc,nvirt,nvirt,nocc])
!   call array4_contract1(tmp2,Cocc,tmp1,.true.)
!   call array4_free(tmp2)
!
!   ! 5. Index B: tmp1(j,B,a,i) --> tmp1(B,j,a,i) --> t2(b,j,a,i)
!   call array4_reorder(tmp1,[2,1,3,4])
!   t2 = array4_init(dims)
!   call array4_contract1(tmp1,Cvirt,t2,.true.)
!   call array4_free(tmp1)
!
!   call LSTIMER('SOLVE: TRANS 2',tcpu,twall,DECinfo%output)
!
!
!   ! Clean up
!   ! ********
!   call mem_dealloc(EVocc)
!   call mem_dealloc(EVvirt)
!   call array2_free(Cocc)
!   call array2_free(Cvirt)
!
!
!
!end subroutine mp2_solver_mem
!
!
!
!!> \brief Solve MP2 equation when RHS and t2 are values are stored on file.
!!> See mp2_solver for details about the equation.
!!> \author Kasper Kristensen
!!> \date February 2011
!subroutine mp2_solver_file(nocc,nvirt,ppfock,qqfock,RHS,t2)
!
!   implicit none
!   !> Number of occupied orbitals (dimension of ppfock)
!   integer, intent(in) :: nocc
!   !> Number of virtupied orbitals (dimension of qqfock)
!   integer, intent(in) :: nvirt
!   !> Occupied-occupied block of Fock matrix
!   real(realk) :: ppfock(nocc,nocc)
!   !> virtupied-virtupied block of Fock matrix
!   real(realk) :: qqfock(nvirt,nvirt)
!   !> RHS array, storing type 1 (see array4_init_file)
!   type(array4), intent(in) :: RHS
!   !> Solution array, storing type 1 (see array4_init_file)
!   type(array4), intent(inout) :: t2
!   type(array4) :: tmp1,tmp2
!   type(array4) :: RHSaib,RHSbaj,RHStmp,t2tmp
!   real(realk),pointer :: Cocc_data(:,:), Cvirt_data(:,:), Socc(:,:), Svirt(:,:)
!   real(realk),pointer :: EVocc(:), EVvirt(:)
!   type(array2) :: Cocc, Cvirt,CoccT,CvirtT
!   integer :: I,J,A,B
!   real(realk) :: tcpu, twall, deltaF
!   integer :: occdims(2), virtdims(2)
!
!
!
!   ! Strategy for solving MP2 equation:
!   ! 1. Find basis where Fock matrix is diagonal
!   ! 2. Transform 2-electron integrals to diagonal basis
!   ! 3. In diagonal basis the solution is trivial and the amplitudes are found.
!   ! 4. Transform amplitudes in diagonal basis back to LCM basis.
!
!   ! Steps 2-4 necessarily overlap when we store array values on file.
!   call LSTIMER('START',tcpu,twall,DECinfo%output)
!
!
!   write(DECinfo%output,*)
!   write(DECinfo%output,*) 'Entering MP2 solver - store array values on file'
!   write(DECinfo%output,*)
!
!
!   ! Sanity checks
!   ! *************
!   ! Check that nvirt /= 0.
!   if(nvirt<1 .or. nocc<1) then
!      write(DECinfo%output,*) 'Number of occupied orbitals = ', nocc
!      write(DECinfo%output,*) 'Number of virtupied orbitals = ', nvirt
!      call lsquit('Error in mp2_solver: Number of orbitals is smaller than one!', DECinfo%output)
!   endif
!
!
!   ! Initialize stuff
!   ! ****************
!   occdims = [nocc,nocc]
!   virtdims = [nvirt,nvirt]
!
!
!
!   ! 1. Solve Fock eigenvalue problem - each block separately
!   ! ********************************************************
!
!   ! OCCUPIED-OCCUPIED BLOCK
!   ! '''''''''''''''''''''''
!
!   ! Eigenvectors
!   call mem_alloc(Cocc_data,nocc,nocc)
!   ! Eigenvalues
!   call mem_alloc(EVocc,nocc)
!
!   ! The overlap matrix is simply the unit matrix because
!   ! the LCM/MLM basis is orthogonal.
!   call mem_alloc(Socc,nocc,nocc)
!   Socc=0.0E0_realk
!   do i=1,nocc
!      Socc(i,i) = 1E0_realk
!   end do
!
!   ! Solve eigenvalue problem
!   call solve_eigenvalue_problem(nocc,ppfock,Socc,EVocc,Cocc_data)
!
!   ! For later, it is convenient to keep eigenvectors in array2 form
!   ! and also to have the transposed matrices available
!   Cocc = array2_init(occdims,Cocc_data)
!   CoccT = array2_init(occdims)
!   call array2_copy(CoccT,Cocc)
!   call array2_transpose(CoccT)
!
!   ! Done with some matrices
!   call mem_dealloc(Cocc_data)
!   call mem_dealloc(Socc)
!
!
!
!
!   ! VIRTUAL-VIRTUAL BLOCK
!   ! '''''''''''''''''''''
!
!   ! Eigenvectors
!   call mem_alloc(Cvirt_data,nvirt,nvirt)
!
!   ! Eigenvalues
!   call mem_alloc(EVvirt,nvirt)
!
!   ! Unit overlap for virtual space
!   call mem_alloc(Svirt,nvirt,nvirt)
!   Svirt=0.0E0_realk
!   do i=1,nvirt
!      Svirt(i,i) = 1E0_realk
!   end do
!
!   ! Solve eigenvalue problem
!   call solve_eigenvalue_problem(nvirt,qqfock,Svirt,EVvirt,Cvirt_data)
!
!   ! For later, it is convenient to keep eigenvectors in array2 form
!   ! and also to have the transposed matrices available
!   Cvirt = array2_init(virtdims,Cvirt_data)
!   CvirtT = array2_init(virtdims)
!   call array2_copy(CvirtT,Cvirt)
!   call array2_transpose(CvirtT)
!
!
!   ! Done with some matrices
!   call mem_dealloc(Cvirt_data)
!   call mem_dealloc(Svirt)
!   call LSTIMER('SOLVE: EIVAL',tcpu,twall,DECinfo%output)
!
!
!
!   ! Transform three indices to diagonal basis (aib-->AIB)
!   ! *****************************************************
!
!   ! Using the notation that (a,i,b,j) are LCM indices
!   ! and (A,I,B,J) are indices in the diagonal basis,
!   ! we want to carry out the transformations:
!   ! RHS_{AIBJ} = sum_{aibj} C_{aA} C_{iI} C_{bB} C_{jJ} RHS_{aibj}
!
!   ! Since we cannot have full four-dimensional arrays in memory,
!   ! we do this in steps. First, for a fixed "j" we transform the other indices:
!   !
!   ! RHS_{AIBj} = sum_{aib} C_{aA} C_{iI} C_{bB} RHS_{aibj}
!
!   ! Temporary RHS where three indices are transformed, stored on file.
!   RHStmp = array4_init_file([nvirt,nvirt,nocc,nocc],2,.false.)
!   ! Temporary array for keeping RHS_{aibj} for a fixed j (last dimension is one).
!   RHSaib = array4_init([nvirt,nocc,nvirt,1])
!   call array4_open_file(RHS)
!   call array4_open_file(RHStmp)
!
!
!   do j=1,nocc
!
!      ! 1. Read in RHS_{aibj} for fixed j
!      call array4_read_file_type1(RHS,j,&
!         & RHSaib%val(1:nvirt,1:nocc,1:nvirt,1),nvirt,nocc,nvirt)
!
!      ! 2. Index A: RHS(a,i,b,j) --> tmp1(A,i,b,j)
!      tmp1= array4_init([nvirt,nocc,nvirt,1])
!      call array4_contract1(RHSaib,Cvirt,tmp1,.true.)
!
!      ! 3. Index I: tmp1(A,i,b,j) --> tmp1(i,A,b,j) --> tmp2(I,A,b,j)
!      call array4_reorder(tmp1,[2,1,3,4])
!      tmp2= array4_init([nocc,nvirt,nvirt,1])
!      call array4_contract1(tmp1,Cocc,tmp2,.true.)
!      call array4_free(tmp1)
!
!      ! 4. Index B: tmp2(I,A,b,j) --> tmp2(b,A,I,j) --> tmp1(B,A,I,j)
!      call array4_reorder(tmp2,[3,2,1,4])
!      tmp1= array4_init([nvirt,nvirt,nocc,1])
!      call array4_contract1(tmp2,Cvirt,tmp1,.true.)
!      call array4_free(tmp2)
!
!      ! 5. Write to file referenced by temporary RHS array (storing type 2)
!      do I=1,nocc
!         call array4_write_file_type2(RHStmp,I,j,tmp1%val(1:nvirt,1:nvirt,I,1),nvirt,nvirt)
!      end do
!      call array4_free(tmp1)
!
!   end do
!   call array4_close_file(RHS,'KEEP')
!   call array4_free(RHSaib)
!   call LSTIMER('SOLVE: STEP 1',tcpu,twall,DECinfo%output)
!   ! Now the file referenced by RHStmp contains RHS_{AIBj},
!   ! stored in the order (B,A,I,j) using storing type 2.
!
!
!
!   ! Transform j-->J; Solve equation in diag basis; Back transform ABJ-->abj
!   ! ***********************************************************************
!
!   ! Temporary array
!   t2tmp = array4_init_file([nvirt,nvirt,nocc,nocc],2,.false.)
!   call array4_open_file(t2tmp)
!
!
!   I_loop: do I=1,nocc
!
!
!      ! Read in RHS_{AIBj} for fixed I
!      ! ------------------------------
!      RHSbaj=array4_init([nvirt,nvirt,nocc,1])
!      do j=1,nocc
!         call array4_read_file_type2(RHStmp,I,j,&
!            & RHSbaj%val(1:nvirt,1:nvirt,j,1), nvirt,nvirt)
!      end do
!      ! Now RHSbaj contains elements RHS_{AIBj} for a fixed I
!      ! stored in the order (B,A,j,I)
!
!
!      ! Transform final index j-->J
!      ! ---------------------------
!      ! Reorder: RHSbaj(B,A,j,I) --> RHSbaj(j,B,A,I)
!      call array4_reorder(RHSbaj,[3,1,2,4])
!
!
!      ! Transform: RHSbaj(j,B,A,I) --> tmp1(J,B,A,I)
!      tmp1=array4_init([nocc,nvirt,nvirt,1])
!      call array4_contract1(RHSbaj,Cocc,tmp1,.true.)
!      call array4_free(RHSbaj)
!
!
!      ! Now tmp1 contains the RHS_{BJAI} in the diagonal basis
!      ! stored in the order (J,B,A,I) [fixed I].
!
!
!      ! Divide by deltaF (solve equation in diagonal basis)
!      ! ---------------------------------------------------
!      ! In the diagonal basis the t2 solution vector is simply:
!      ! t2_{BJAI} = RHS_{BJAI} / [ F_{II} + F_{JJ} - F_{AA} - F_{BB} ] (**)
!      ! [See (**) in subroutine mp2_solver_mem]
!      do A=1,nvirt
!         do B=1,nvirt
!            do J=1,nocc
!
!               ! deltaF = F_{II} + F_{JJ} - F_{AA} - F_{BB}
!               deltaF = EVocc(I) + EVocc(J) - EVvirt(A) - EVvirt(B)
!
!               ! Sanity check
!               if( abs(deltaF) < 1e-9_realk ) then
!                  write(DECinfo%output,*) 'WARNING: SMALL NUMBERS OCCURING IN SOLVER!!!'
!                  write(DECinfo%output,*) 'WARNING: SOLVER MAY BE UNSTABLE!!!'
!                  write(DECinfo%output,*) 'Delta epsilon value = ', deltaF
!               end if
!
!               ! Amplitude element according to (**)
!               tmp1%val(J,B,A,1) = tmp1%val(J,B,A,1)/deltaF
!
!            end do
!         end do
!      end do
!
!      ! Now tmp1 contains the t2_{BJAI} solution vector in the diagonal basis
!      ! stored in the order (J,B,A,I) [fixed I], and we "just"
!      ! need to transform back to the original basis.
!
!
!      ! Transform back three indices: JBA --> jba
!      ! -----------------------------------------
!      ! Note: Use Transposed transformation matrices to back transform
!
!      ! 1. Index j: tmp1(J,B,A,I) -->  tmp2(j,B,A,I)
!      tmp2= array4_init([nocc,nvirt,nvirt,1])
!      call array4_contract1(tmp1,CoccT,tmp2,.true.)
!      call array4_free(tmp1)
!
!      ! 2. Index b: tmp2(j,B,A,I) --> tmp2(B,A,j,I) --> tmp1(b,A,j,I)
!      call array4_reorder(tmp2,[2,3,1,4])
!      tmp1= array4_init([nvirt,nvirt,nocc,1])
!      call array4_contract1(tmp2,CvirtT,tmp1,.true.)
!      call array4_free(tmp2)
!
!      ! 3. Index a: tmp1(b,A,j,I) --> tmp1(A,b,j,I) --> tmp2(a,b,j,I)
!      call array4_reorder(tmp1,[2,1,3,4])
!      tmp2= array4_init([nvirt,nvirt,nocc,1])
!      call array4_contract1(tmp1,CvirtT,tmp2,.true.)
!      call array4_free(tmp1)
!
!
!      ! Write solution vector t2_{aIbj} to file using storing type 2, order: (a,b,j,I)
!      ! ------------------------------------------------------------------------------
!
!      ! Note: Now we only need to transform the last "I" index of t2 back.
!      ! To do this we need to save on file such that we later can read in the full set of "I's"
!      do j=1,nocc
!         call array4_write_file_type2(t2tmp,j,I,&
!            & tmp2%val(1:nvirt,1:nvirt,j,1), nvirt,nvirt )
!      end do
!      call array4_free(tmp2)
!
!   end do I_loop
!
!   call array4_close_file(RHStmp,'DELETE')
!   call array4_free(RHStmp)
!   call LSTIMER('SOLVE: STEP 2',tcpu,twall,DECinfo%output)
!   ! Now the file assosicated with t2tmp contains the final amplitudes,
!   ! except that the I index must be transformed back.
!
!
!
!   ! Transform final t2 index (I-->i) and write solution vector to file
!   ! ******************************************************************
!
!   ! Final t2 solution vector
!   t2 = array4_init_file([nvirt,nocc,nvirt,nocc],1,.false.)
!   call array4_open_file(t2)
!
!   do j=1,nocc
!
!      tmp1 = array4_init([nvirt,nvirt,nocc,1])
!      do I=1,nocc
!         call array4_read_file_type2(t2tmp,j,I,tmp1%val(1:nvirt,1:nvirt,I,1),nvirt,nvirt)
!      end do
!      ! tmp1 now contains amplitudes t2_{aIbj} in the order (a,b,I,j) for fixed j.
!
!
!      ! Transform final index I-->i
!      ! ---------------------------
!
!      ! tmp1(a,b,I,j) --> tmp1(I,a,b,j) --> tmp2(i,a,b,j)
!      call array4_reorder(tmp1,[3,1,2,4])
!      tmp2 = array4_init([nocc,nvirt,nvirt,1])
!      call array4_contract1(tmp1,CoccT,tmp2,.true.)
!      call array4_free(tmp1)
!      ! Reorder to final storing order: tmp2(i,a,b,j) --> tmp2(a,i,b,j)
!      call array4_reorder(tmp2,[2,1,3,4])
!
!
!      ! Write t2_{aibj} to file for each j
!      ! ----------------------------------
!      call array4_write_file_type1(t2,j,&
!         & tmp2%val(1:nvirt,1:nocc,1:nvirt,1),nvirt,nocc,nvirt)
!      call array4_free(tmp2)
!
!   end do
!
!   call array4_close_file(t2tmp,'DELETE')
!   call array4_free(t2tmp)
!   call array4_close_file(t2,'KEEP')
!   call LSTIMER('SOLVE: STEP 3',tcpu,twall,DECinfo%output)
!
!
!   ! Clean up
!   ! ********
!   call mem_dealloc(EVocc)
!   call mem_dealloc(EVvirt)
!   call array2_free(Cocc)
!   call array2_free(Cvirt)
!   call array2_free(CoccT)
!   call array2_free(CvirtT)
!
!
!
!end subroutine mp2_solver_file


!> \brief adaption of the ccsolver routine, rebuild for the 
! use of parallel distributed memory. This solver is acutally a bit
! complicated in structure if used in an MPI framework. Most of the work
! happens hidden in the type(tensor) structure. It is highly recommended to
! begin implementing new features with setting local=.true. at the beginning
! and running without .spawn_comm_procs in the **CC input section. On
! INPUT:
! Co_f,Cv_f : the occupied and virtual orbital transformation coefficients
! fock_f      : the ao fock matrix
! nb,no,nv    : number of atomic, occupied and virtual orbitals respectively
! mylsitem    : the typical lsitem structure
! ccPrintLevel: print level (might be removed due to DECinfo%PL)
! frag:         specify whether it is a fragment job or a full calc, if the
!               fragment is present it is a fragment job
! longrange_singles : the longrange singles correction for the fock matrix on input
! local       : boolean which steers whether everything should be treated locally
! JOB         : job is either SOLVE_AMPLITUDES, SOLVE_AMPLITUDES_PNO,
!               SOLVE_GS_MULTIPLIERS or SOLVE_EX_MULTIPLIERS. Different input is 
!               expected with each of these for the parameters p1...
! excit       : excitation energy
!
! INPUT AND/OR OUTPUT:
! VOVO        : mo-integral WITHOUT T1 trafo on output
! p1,p2 ...   : parameter sets for input and output
!
! OUTPUT:
! ccenergy    : output correlation energy
!> \author Patrick Ettenhuber (heavily adapted version from Marcin)
subroutine ccsolver_fort_interface(ccmodel,Co_f,Cv_f,fock_f,nb,no,nv, &
      & mylsitem,ccPrintLevel,ccenergy,VOVO,longrange_singles,local,JOB, &
      & frag,p1,p2,p3,p4,p5,p6,p7,p8,excit)

   implicit none

   !> CC model
   integer,intent(in) :: ccmodel
   !> Number of occupied orbitals in full molecule/fragment AOS
   integer, intent(in)                       :: no
   !> Number of virtual orbitals in full molecule/fragment AOS
   integer, intent(in)                       :: nv
   !> Number of basis functions in full molecule/atomic extent
   integer, intent(in)                       :: nb
   !> Fock matrix in AO basis for fragment or full molecule
   real(realk), target, intent(in) :: fock_f(nb,nb)
   !> Occupied MO coefficients for fragment/full molecule
   real(realk), target, intent(in) :: Co_f(nb,no)
   !> Virtual MO coefficients for fragment/full molecule
   real(realk), target, intent(in) :: Cv_f(nb,nv)
   !> LS item information
   type(lsitem), intent(inout)               :: mylsitem
   !> How much to print? ( ccPrintLevel>0 --> print info stuff)
   integer, intent(in)                       :: ccPrintLevel
   !> Coupled cluster energy for fragment/full molecule
   real(realk),intent(inout)                 :: ccenergy
   !> Two electron integrals (a i | b j) stored as (a,i,b,j)
   type(tensor),intent(inout)                :: VOVO
   !> Include long-range singles effects using singles amplitudes
   !> from previous fragment calculations.
   !> IMPORTANT: If this it TRUE, then the singles amplitudes for the fragment
   !> (from previous calculations) must be stored in t1_final at input!
   logical,intent(in)                        :: longrange_singles
   logical,intent(inout)                     :: local
   integer,intent(in)                        :: JOB
   !additional information and parameter set
   type(tensor), intent(inout), optional     :: p5,p6,p7,p8
   !final parameters 
   type(tensor), intent(inout), optional     :: p1,p2,p3,p4
   type(decfrag), intent(inout), optional    :: frag
   real(realk), intent(inout), optional :: excit

   integer :: i,j,a,b
   real(realk), pointer :: t2p(:,:,:,:),t1p(:,:),h(:)

   type(tensor) :: Co, Cv, fock, t1fock, yo, xv
   logical :: bg
   character             :: intspec(5),mospec(4)
   integer(kind=ls_mpik) :: nnod
   type(tensor), pointer :: RHS(:)

   bg = mem_is_background_buf_init()
   nnod = 1
#ifdef VAR_MPI
   nnod = infpar%lg_nodtot
#endif

   call tensor_minit(Co, [nb,no], local=local, Ttype=TT_DenseReplicatedTensor, bg=bg, label='FortWrapperCo' )
   call tensor_minit(Cv, [nb,nv], local=local, Ttype=TT_DenseReplicatedTensor, bg=bg, label='FortWrapperCv' )

   call tensor_convert(Co_f, Co)
   call tensor_convert(Cv_f,  Cv)

   call tensor_assoc(fock,fock_f,[nb,nb],label='FortWrapperFock')

   select case( JOB )
   case(SOLVE_AMPLITUDES,SOLVE_AMPLITUDES_PNO,SOLVE_EX_AMPLITUDES)

      ! construct the RHS for simple models
      call get_RHS_for_model_and_job(job,ccmodel,RHS,fock,Co,Cv,mylsitem,local,frag, &
         & r1=p6,excit=excit,corr=ccenergy)

   case(SOLVE_GS_MULTIPLIERS)

      ! check if everying is present
      if(.not.present(p6))then
         call lsquit("ERROR(ccsolver_fort_interface): singles not in p6",6)
      else
         if(2/=tensor_get_mode(p6))then
            call lsquit("ERROR(ccsolver_fort_interface): singles in p6 have the wrong mode",6)
         else
         endif
      endif

      ! call the RHS with p6 = ground state singles amplitudes
      call get_RHS_for_model_and_job(job,ccmodel,RHS,fock,Co,Cv,mylsitem,local,frag,t1=p6)

   case(SOLVE_EX_MULTIPLIERS)

      ! call the RHS with:
      !    p6 = ground state singles amplitudes (not present for CCS model)
      !    p7 = ground state singles multipliers (not present for CCS model)
      !    p8 = right excitation singles amplitudes
      call get_RHS_for_model_and_job(job,ccmodel,RHS,fock,Co,Cv,mylsitem,local, &
         & frag,t1=p6,tbar1=p7,r1=p8,excit=excit)

   end select

   ! The RHS is freed in the ccsolver! If you want to use it after the solver
   ! you will need to adapt the solver accordingly
   call ccsolver(ccmodel,Co,Cv,fock,mylsitem,ccPrintLevel,ccenergy,RHS,VOVO,longrange_singles,local,JOB, &
      & frag=frag,p1=p1,p2=p2,p3=p3,p4=p4,p5=p5,p6=p6,p7=p7,p8=p8,excit=excit)

   !YANG2

   !h => tensor_get_data_ptr(RHS(2))
   !t2p(1:nv,1:no,1:nv,1:no) => h

   !h => tensor_get_data_ptr(RHS(1))
   !t1p(1:nv,1:no) => h


  ! print *, "-----------AFTER THE CCSOLVER------------------"

   !do a=1, nv
   !   do i=1, no
   !      if(abs(tensor_get_elm(p1))>1E-10)then
   !         print *, "t1p(a,i)", a, i, t1p(a,i)
   !      endif
   !   enddo
   !enddo

  ! print *, "-----------AFTER THE CCSOLVER-------------------"

  ! do a=1, nv
  !    do i=1, no
  !       do b=1, nv
  !          do j=1, no
  !             if(abs(t2p(a,i,b,j))>1E-10) then
  !                print *, "t2p(a,i,b,j)", a, i, b, j, t2p(a,i,b,j)
  !             endif
  !          enddo
  !       enddo
  !    enddo
  ! enddo

   call tensor_deassoc(fock)
   call tensor_free(Cv)
   call tensor_free(Co)

end subroutine ccsolver_fort_interface


!> \author Patrick Ettenhuber (pettenhuber@gmail.com)
!> \date March, 2016
!> \brief calculate the right hand sides of the equations to be solved in the
!         ccsolver. MODIFY FOR NEW MODEL!
! Input:
!      - job: is either SOLVE_AMPLITUDES, SOLVE_AMPLITUDES_PNO SOLVE_GS_MULTIPLIERS or SOLVE_EX_MULTIPLIERS
!      - ccmodel: Is the requested model
!      - fock: the ao fock matrix
!      - Co: the occupied orbital coeffs
!      - Cv: the virtual orbital coeffs
!      - mylsitem: integral information
!      - local: force the tensors to be local dense tensors
!
! Optional input:
!      - t1: optimized singles amplitudes
!      - tbar1: optimized singles ground state multipliers
!      - r1: optimized singles right excitation vector
!      - excit: optimized excitation energy
!      - corr: second-order correction to excitation energies
!
! Output:
!      - RHS: will contain the appropriate right hand side on output
subroutine get_RHS_for_model_and_job(job,ccmodel,RHS,fock,Co,Cv,mylsitem,local, &
      & Myfragment,t1,tbar1,r1,excit,corr)
   implicit none
   integer, intent(in) :: job, ccmodel
   type(tensor), pointer, intent(inout) :: RHS(:)
   type(tensor), intent(in)    :: fock
   type(tensor), intent(inout) :: Co, Cv
   type(lsitem), intent(inout) :: mylsitem
   logical, intent(in) :: local
   type(decfrag),intent(inout) :: Myfragment
   type(tensor), intent(inout), optional :: t1, tbar1, r1
   real(realk), intent(in), optional :: excit
   real(realk), intent(inout), optional :: corr
   real(realk), pointer :: t2p(:,:,:,:),t1p(:,:),h(:)

   type(tensor) :: tmp, t1fock, yo, xv
   real(realk) :: proj
   integer(kind=ls_mpik) :: nnod
   integer :: nv, no, nb, vs, os
   logical :: bg
   character :: intspec(5), mospec(4)

   nb = tensor_get_dims_idx(Co,1)
   no = tensor_get_dims_idx(Co,2)
   nv = tensor_get_dims_idx(Cv,2)

   bg = mem_is_background_buf_init()
   if (mylsitem%setting%scheme%CAM) then
      intspec = ['R','R','R','R','E']
   else
      intspec = ['R','R','R','R','C']
   endif
   nnod = 1
#ifdef VAR_MPI
   nnod = infpar%lg_nodtot
#endif

   !get tensor segments
   call get_symm_tensor_segmenting_simple(int(nnod),no,nv,os,vs,DECinfo%cc_solver_tile_mem,DECinfo%tensor_segmenting_scheme)

   select case(job)
   case(SOLVE_AMPLITUDES,SOLVE_AMPLITUDES_PNO,SOLVE_EX_AMPLITUDES)
      !MODIFY FOR NEW MODEL, make sure the model is supported in the solver!
      select case(ccmodel)

      case(MODEL_CPSD2) 
         
         ! singles RHS for second order singles excitation vectors (for diagnostic)
         call mem_alloc(RHS,1)
         call tensor_minit(RHS(1), [nv,no], local=local, Ttype=TT_DenseReplicatedTensor, label='RHS_CPSD2')

         ! first get cpsd intermediate:
         call cpsd_second_order_intermediate(no,nv,nb,excit,r1,co,cv,fock,mylsitem,RHS(1))

         ! get second order energy:
         corr = tensor_ddot(r1,RHS(1))
         print*, "second order energy from RHS",corr*hartree_to_eV

         ! get final RHS
         call tensor_scale(RHS(1),-1.0_realk)
         call tensor_add(RHS(1),corr,r1)

         ! project out CCS vector from trial vector to avoid numerical instabilities
         proj = -tensor_ddot(RHS(1),r1)
         call tensor_add(RHS(1),proj,r1)

      case(MODEL_CPSD3) 
         
         ! Get RHS for second order ground state singles in CPSD3 model (use modified RICC2 code)
         call mem_alloc(RHS,1)
         call tensor_minit(RHS(1), [nv,no], local=local, Ttype=TT_DenseReplicatedTensor, label='RHS_CPSD3')
         call get_RHS_ricc2_gs_multipliers(no,nv,nb,fock,RHS(1),Co,Cv,mylsitem)

      case(MODEL_RICC2) ! ONLY SINGLES RESIDUAL

         call mem_alloc(RHS,1)

         ! The Singles RHS, could be done as in the case of CCSD, but here we
         ! just accept that the Fvo block is zero
         call tensor_minit(RHS(1), [nv,no], local=local, Ttype=TT_DenseReplicatedTensor, label='RHSRIcc2Singles')
         call tensor_zero(RHS(1))

      case(MODEL_MP2,MODEL_RPA,MODEL_SOSEX) !ONLY DOUBLES RESIDUAL

         call mem_alloc(RHS,1)

         ! The Doubles RHS, use symmetry in the integrals
         call tensor_minit(RHS(1), [nv,no,nv,no], local=local, Ttype=TT_TiledDistributedTensor, &
            &tdim=[vs,os,vs,os], bg=bg, label='RHSmp2Doubles')
         call tensor_zero(RHS(1))
         IF(DECinfo%RICCSDINTEGRALS)THEN
            MOSPEC(1) = 'V';  MOSPEC(2) = 'O';  MOSPEC(3) = 'V';  MOSPEC(4) = 'O'  
            call get_mo_riintegral_par(RHS(1), Cv, Co, Cv, Co, mylsitem, intspec, local, MOSPEC )
         ELSE
            call get_mo_integral_par(RHS(1), Cv, Co, Cv, Co, mylsitem, intspec, local )
         ENDIF
         call tensor_scale(RHS(1),-1.0E0_realk)

      case(MODEL_CCSD,MODEL_CC2) ! SINGLES AND DOUBLES RESIDUAL

         call mem_alloc(RHS,2)

         ! The Singles RHS is Fvo
         call tensor_minit(RHS(1), [nv,no], local=local, Ttype=TT_DenseReplicatedTensor, label='RHSccsdSingles')
         call tensor_init(tmp,[nb,no],label='RHSCCSDtmpS')
         call tensor_contract(tmp, 'T(Mi) = F(MN)C(Ni)',fock,Co)
         ! This is an expensive but general way to calculate a zero matrix
         call tensor_contract(RHS(1),'RHS(ai) = alpha * C(Ma) T(Mi)',Cv,tmp,alpha=-1.0E0_realk,force_sync=.true.)

#ifdef VAR_MPI
         if(.NOT.local) call tensor_sync_replicated(RHS(1))
#endif
         call tensor_free(tmp)

         ! The Doubles RHS govov (use symmetry in non-T1 transformed integrals)
         call tensor_minit(RHS(2), [nv,no,nv,no], local=local, Ttype=TT_TiledDistributedTensor, &
            &tdim=[vs,os,vs,os], label='RHSccsdDoubles')
         call tensor_zero(RHS(2))
         IF(DECinfo%RICCSDINTEGRALS)THEN
            MOSPEC(1) = 'V';  MOSPEC(2) = 'O';  MOSPEC(3) = 'V';  MOSPEC(4) = 'O'  
            call get_mo_riintegral_par(RHS(2), Cv, Co, Cv, Co, mylsitem, intspec, local , MOSPEC)
         ELSE
            call get_mo_integral_par(RHS(2), Cv, Co, Cv, Co, mylsitem, intspec, local )
         ENDIF
         call tensor_scale(RHS(2),-1.0E0_realk)

         ! YANG MODIFY RHS FOR F12 HERE !
!         h => tensor_get_data_ptr(RHS(2))
!         t2p(1:nv,1:no,1:nv,1:no) => h
!
!         h => tensor_get_data_ptr(RHS(1))
!         t1p(1:nv,1:no) => h

!         print *, "MODIFY RHS FOR F12 HERE !!!!!!!!"
         if(DECinfo%IterF12A) then
            call get_f12_singles_and_doubles(RHS(1),RHS(2),MyFragment)

#ifdef VAR_MPI
            if(.NOT.local) call tensor_sync_replicated(RHS(1))
#endif
         endif
         
      case default
         call lsquit("ERROR(get_RHS_for_model_and_job): model not supported in&
            & the ccsolver.",DECInfo%output)

      end select

   case(SOLVE_GS_MULTIPLIERS)

      !MODIFY FOR NEW MODEL, make sure the model is supported in the solver!
      select case(ccmodel)
      case(MODEL_CCSD) !SINGLES AND DOUBLES RESIDUAL

         call mem_alloc(RHS,2)
         call tensor_init(t1fock,[nb,nb],bg=bg)
         call tensor_init(yo,[nb,no],bg=bg)
         call tensor_init(xv,[nb,nv],bg=bg)

         call get_t1_matrices(MyLsitem,t1,Co,Cv,yo,xv,fock,t1fock,.false.,.true.)

         ! The Singles RHS
         call tensor_minit(RHS(1), [nv,no], local=local, Ttype=TT_DenseReplicatedTensor, label='RHSccsdSMult')
         call tensor_init(tmp,[no,nb],label='RHSMultCCSDtmpS')
         call tensor_contract(tmp, 'T(iN) = C(Mi)F(MN)',Co,t1fock)
         ! scaling is taken care of by the prefactors RHS is -2Fov  for zero order multipliers, 
         ! note that this is not zero since the AO fock needs to be the T1 transformed fock matrix for the multipliers
         call tensor_contract(RHS(1),'RHS(ai) = alpha * C(Na) T(iN)',Cv,tmp,alpha=-2.0E0_realk,force_sync=.true.)
         call tensor_free(tmp)
         call tensor_free(xv)
         call tensor_free(yo)
         call tensor_free(t1fock)

         ! The Doubles RHS
         call tensor_minit(RHS(2), [nv,no,nv,no], local=local, Ttype=TT_TiledDistributedTensor, &
            &tdim=[vs,os,vs,os], label='RHSccsdDMult')
         call tensor_zero(RHS(2))
         IF(DECinfo%RICCSDINTEGRALS)THEN
            MOSPEC(1) = 'V';  MOSPEC(2) = 'O';  MOSPEC(3) = 'V';  MOSPEC(4) = 'O'  
            call get_mo_riintegral_par(RHS(2), Cv, Co, Cv, Co, mylsitem, intspec, local , MOSPEC)
         ELSE
            call get_mo_integral_par(RHS(2), Cv, Co, Cv, Co, mylsitem, intspec, local )
         ENDIF
         call tensor_init(tmp,RHS(2),order=[1,4,3,2],bg=bg,label='RHSMultCCSDtmpD')
         ! scaling is taken care of by the prefactors RHS is -2Lovov  for zero order multipliers
         call tensor_add(RHS(2),2.0E0_realk,tmp,a=-4.0E0_tensor_dp,force_sync=.true.)
         call tensor_free(tmp)

         ! MODIFY THIS RHS FOR HIGHER ORDER MULTIPLIERS !

      case(MODEL_RICC2)

         ! get right hand side for ground state ricc2 multipliers
         call mem_alloc(RHS,1)
         call tensor_minit(RHS(1), [nv,no], local=local, Ttype=TT_DenseReplicatedTensor, label='RHS_ricc2_mult')
         call get_RHS_ricc2_gs_multipliers(no,nv,nb,fock,RHS(1),Co,Cv,mylsitem,t1=t1)

      case default
         call lsquit("ERROR(get_RHS_for_model_and_job): model not supported in&
         & the ccsolver. Implement the left-transfo and then add the model here! (1)",6)
      end select

   case(SOLVE_EX_MULTIPLIERS)

      !MODIFY FOR NEW MODEL, make sure the model is supported in the solver!
      select case(ccmodel)
      case(MODEL_RICC2)

         ! get right hand side for transition ricc2 multipliers
         call mem_alloc(RHS,1)
         call tensor_minit(RHS(1), [nv,no], local=local, Ttype=TT_DenseReplicatedTensor, label='RHS_ricc2_mult2')
         call get_RHS_ricc2_ex_multipliers(no,nv,nb,t1,tbar1,r1,fock,RHS(1),Co,Cv,excit,mylsitem)

      case(MODEL_CCS)

         ! get right hand side for transition CCS multipliers
         call mem_alloc(RHS,1)
         call tensor_minit(RHS(1), [nv,no], local=local, Ttype=TT_DenseReplicatedTensor, label='RHS_ccs_mult2')
         call get_ccs_b1_transfo_fock(nb,no,nv,RHS(1)%p%p,r1%p%p,co%p%p,cv%p%p,mylsitem,.true.)
         call tensor_scale(RHS(1),-2.0E0_realk)

      case default
         call lsquit("ERROR(get_RHS_for_model_and_job): model not supported in&
         & the ccsolver. Implement the left-transfo and then add the model here! (2)",6)
      end select

   case default
      call lsquit("ERROR(get_RHS_for_model_and_job): unknown job",6)
   end select

end subroutine get_RHS_for_model_and_job


!> \brief adaption of the ccsolver routine, rebuild for the 
! use of parallel distributed memory. This solver is acutally a bit
! complicated in structure if used in an MPI framework. Most of the work
! happens hidden in the type(tensor) structure. It is highly recommended to
! begin implementing new features with setting local=.true. at the beginning
! and running without .spawn_comm_procs in the **CC input section. On
! INPUT:
! ccmodel     : the coupled cluster model
! Co_i, Cv_i  : the occupied and virtual orbital transformation coefficients
! fock        : the ao fock matrix
! mylsitem    : the typical lsitem structure
! ccPrintLevel: print level (might be removed due to DECinfo%PL)
! frag:         specify whether it is a fragment job or a full calc, if the
!               fragment is present it is a fragment job
! longrange_singles : the longrange singles correction for the fock matrix on input
! RHS_i       : The input right hand sides for the coupled set of equations
!               to solve
! local       : boolean which steers whether everything should be treated locally
! JOB         : job is either SOLVE_AMPLITUDES, SOLVE_AMPLITUDES_PNO
!               SOLVE_GS_MULTIPLIERS or SOLVE_EX_MULTIPLIERS. Different input is 
!               expected with each of these for the parameters p1...
! excit       : excitation energy required for transition multipliers
!
! INPUT AND/OR OUTPUT:
! VOVO        : mo-integral WITHOUT T1 trafo on output, if allocated it is
!               assumed to hold the correct integrals
! p1,p2 ...   : parameter sets for input and output, p2 for singles, p4 for
!               doubles, input p6 for singles p8 for doubles, here the code is
!               the documentation, sorry
!
! OUTPUT:
! ccenergy    : output correlation energy
!> \author Patrick Ettenhuber (heavily adapted version from Marcin)
subroutine ccsolver(ccmodel,Co_i,Cv_i,fock, &
      & mylsitem,ccPrintLevel,ccenergy,RHS_i,VOVO,longrange_singles,local,JOB, &
      & frag,p1,p2,p3,p4,p5,p6,p7,p8,excit)

   implicit none

   !> CC model
   integer,intent(in) :: ccmodel
   !> Fock matrix in AO basis for fragment or full molecule
   type(tensor), intent(inout)               :: fock
   !> Occupied MO coefficients for fragment/full molecule
   type(tensor), intent(in)                  :: Co_i
   !> Virtual MO coefficients for fragment/full molecule
   type(tensor), intent(in)                  :: Cv_i
   !> LS item information
   type(lsitem), intent(inout)               :: mylsitem
   !> How much to print? ( ccPrintLevel>0 --> print info stuff)
   integer, intent(in)                       :: ccPrintLevel
   !> Coupled cluster energy for fragment/full molecule
   real(realk),intent(inout)                 :: ccenergy
   !> Two electron integrals (a i | b j) stored as (a,i,b,j)
   type(tensor),intent(inout)                :: VOVO
   !> The Right hand sides ordered in blocks of [vo] just as the integrals and amplitudes
   type(tensor),intent(inout), pointer       :: RHS_i(:)
   !> Include long-range singles effects using singles amplitudes
   !> from previous fragment calculations.
   !> IMPORTANT: If this it TRUE, then the singles amplitudes for the fragment
   !> (from previous calculations) must be stored in t1_final at input!
   logical,intent(in)                        :: longrange_singles
   logical,intent(inout)                     :: local
   integer,intent(in)                        :: JOB
   !additional information and parameter set
   type(tensor), intent(inout), optional     :: p5,p6,p7,p8
   !final parameters 
   type(tensor), intent(inout), optional     :: p1,p2,p3,p4
   type(decfrag), intent(inout), optional    :: frag
   real(realk), intent(inout), optional         :: excit

   !> Do an MO-based CCSD calculation?
   logical :: mo_ccsd
   !> full set of MO integrals (non-T1-transformed)
   type(tensor) :: pgmo_diag, pgmo_up
   type(MObatchInfo) :: MOinfo
   !
   !work stuff
   integer :: no!> Number of occupied orbitals in full molecule/fragment AOS
   integer :: nv!> Number of virtual orbitals in full molecule/fragment AOS
   integer :: nb!> Number of basis functions in full molecule/atomic extent
   real(realk),pointer :: focc(:),fvirt(:), h(:)
   real(realk) :: ccenergy_check
   integer, dimension(2) :: occ_dims, virt_dims, ao2_dims, ampl2_dims, ord2
   integer, dimension(4) :: ampl4_dims
   type(tensor)  :: Co,Cv,Uo,Uv
   type(tensor)  :: oofock,vvfock,ovfock,vofock, t1fock
   type(tensor)  :: iajb
   type(tensor), pointer :: RHS(:)
   type(tensor), pointer :: t2(:),omega2(:)
   type(tensor), pointer :: t1(:),omega1(:)

   !Hack
   real(realk), pointer :: t1p(:,:),t2p(:,:,:,:)
   integer a,bi

   type(tensor) :: omega1_opt, t1_opt, omega1_prec
   type(tensor) :: omega2_opt, t2_opt, omega2_prec, u
   type(tensor) :: yo,xv,h1,m2int
   type(tensor) :: Lmo, Co_orig, Cv_orig
   real(realk)             :: test_norm,two_norm_total, one_norm_total,one_norm1, one_norm2, prev_norm, s_norm, d_norm
   real(realk), pointer    :: B(:,:),c(:)
   integer                 :: iter,last_iter,i,j,k,l,iter_idx,next,nSS,ib,ie
   logical                 :: crop_ok,break_iterations,saferun, use_pseudo_diag_basis, use_pnos, get_multipliers
   type(ri)                :: l_ao
   type(tensor)            :: oof, vvf, vof, ovf
   real(realk)             :: tcpu, twall, ttotend_cpu, ttotend_wall, ttotstart_cpu, ttotstart_wall
   real(realk)             :: iter_cpu,iter_wall
   integer                 :: nnodes, t2idx, t1idx
   logical                 :: fragment_job
   type(PNOSpaceInfo), pointer :: pno_cv(:), pno_S(:)
   real(realk) :: time_work, time_comm, time_idle, time_fock_mat, time_prec1, t_init
   real(realk) :: time_start_guess,time_copy_opt,time_crop_mat,time_energy,time_iter 
   real(realk) :: time_main,time_mixing,time_mo_ints,time_new_guess,time_norm,time_residual
   real(realk) :: time_solve_crop,time_t1_trafo,time_write,time_finalize
   real(realk) :: t2fnorm2, t1fnorm2
   !SOME DUMMIES FOR TESTING
   type(array4) :: iajb_a4
   type(tensor)            :: tmp1,tmp2,tmp3
   character(tensor_MSG_LEN) :: msg
   integer(kind=8)        :: o2v2
   real(realk)            :: mem_o2v2, MemFree, proj
   integer                :: ii, jj, aa, bb, cc, old_iter, nspaces, os, vs, counter
   logical                :: restart, restart_from_converged,collective,use_singles,use_doubles
   logical                :: vovo_avail, bg_was_init, bg
   logical                :: trafo_p1_in, trafo_p1_out
   logical                :: trafo_p2_in, trafo_p2_out
   logical                :: trafo_p3_in, trafo_p3_out
   logical                :: trafo_p4_in, trafo_p4_out
   logical                :: trafo_p5_in, trafo_p5_out
   logical                :: trafo_p6_in, trafo_p6_out
   logical                :: trafo_p7_in, trafo_p7_out
   logical                :: trafo_p8_in, trafo_p8_out
   logical                :: prec, prec_not1, prec_in_b, decricc2, not_ccs, use_t1fock
   integer(4)             :: atype,m2_orig_atype,atypeTMP
   character              :: intspec(5),mospec(4)
   integer :: RHSdoubles_idx, RHSsingles_idx,ierr
   integer, pointer :: order(:)

   call time_start_phase(PHASE_WORK, twall = ttotstart_wall, tcpu = ttotstart_cpu )
   t_init = ttotstart_wall

   time_work        = 0.0E0_realk
   time_comm        = 0.0E0_realk
   time_idle        = 0.0E0_realk
   time_fock_mat    = 0.0E0_realk
   time_prec1       = 0.0E0_realk
   time_start_guess = 0.0E0_realk
   time_copy_opt    = 0.0E0_realk
   time_crop_mat    = 0.0E0_realk
   time_energy      = 0.0E0_realk
   time_iter        = 0.0E0_realk
   time_main        = 0.0E0_realk
   time_mixing      = 0.0E0_realk
   time_mo_ints     = 0.0E0_realk
   time_new_guess   = 0.0E0_realk
   time_norm        = 0.0E0_realk
   time_residual    = 0.0E0_realk
   time_solve_crop  = 0.0E0_realk
   time_t1_trafo    = 0.0E0_realk
   time_write       = 0.0E0_realk
   time_finalize    = 0.0E0_realk

   trafo_p1_in  = .false.
   trafo_p1_out = .false.
   trafo_p2_in  = .false.
   trafo_p2_out = .false.
   trafo_p3_in  = .false.
   trafo_p3_out = .false.
   trafo_p4_in  = .false.
   trafo_p4_out = .false.
   trafo_p5_in  = .false.
   trafo_p5_out = .false.
   trafo_p6_in  = .false.
   trafo_p6_out = .false.
   trafo_p7_in  = .false.
   trafo_p7_out = .false.
   trafo_p8_in  = .false.
   trafo_p8_out = .false.

   RHSdoubles_idx = -1
   RHSsingles_idx = -1

   collective       = .true.
   fragment_job     = present(frag)

   nb               = tensor_get_dims_idx(Co_i,1)
   no               = tensor_get_dims_idx(Co_i,2)
   nv               = tensor_get_dims_idx(Cv_i,2)
   o2v2             = (i8*nv**2)*no**2
   mem_o2v2         = (8.0E0_realk*o2v2)/(1.024E3_realk**3)

   ! Set integral info
   ! *****************
   !R = Regular Basis set on the 1th center 
   !R = Regular Basis set on the 2th center 
   !R = Regular Basis set on the 3th center 
   !R = Regular Basis set on the 4th center 
   !C = Coulomb operator
   !E = Long-Range Erf operator
   if (mylsitem%setting%scheme%CAM) then
      intspec = ['R','R','R','R','E']
   else
      intspec = ['R','R','R','R','C']
   endif


   call get_currently_available_memory(MemFree)

   !Set defaults
   restart          = .false.
   saferun          = .not.DECinfo%CCSDnosaferun
   prec             = .true.
   prec_not1        = .false.
   decricc2         = .false.
   not_ccs          = .true.

  

   nnodes      = 1
#ifdef VAR_MPI
   nnodes      = infpar%lg_nodtot
#ifndef COMPILER_UNDERSTANDS_FORTRAN_2003
   call lsquit("ERROR(ccsolver_par):Your compiler does not support certain&
      & features needed to run that part of the code. Use a compiler supporting&
      & Fortran 2003 features",-1)
#endif
#endif

   ! Sanity check 1: Number of orbitals
   if( (nv < 1) .or. (no < 1) ) then
      write(DECinfo%output,*) 'Number of occupied orbitals = ', no
      write(DECinfo%output,*) 'Number of virtual  orbitals = ', nv
      call lsquit('ccsolver: Empty occupied or virtual space!',DECinfo%output)
   endif

   ! Sanity check 2: Singles amplitudes initiated appropriately
   if(longrange_singles) then
      if(.not.present(p2))then
         call lsquit('ccsolver: Long range singles corrections requested, &
            & but p2 not present!',DECinfo%output)
      endif
      if(.not. tensor_is_initialized(p2)) then
         call lsquit('ccsolver: Long range singles corrections requested, &
            & but t1_final does not contain existing amplitudes!',DECinfo%output)
      end if
   end if

   !Settings for the models
   !MODIFY FOR NEW MODEL
   ModelSpecificSettings: select case(ccmodel)
   case( MODEL_MP2 )

      use_doubles = .true.
      use_singles = .false.
      use_t1fock = .false.
      atype = TT_DenseReplicatedTensor
      trafo_p4_out = .true.
      RHSdoubles_idx = 1

   case( MODEL_RIMP2,MODEL_LSTHCRIMP2, MODEL_LAOMP2, MODEL_SOSRIMP2 )

      call lsquit("ERROR(ccsolver_par): RI-MP2 is not implemented iteratively",-1)

      use_doubles = .true.
      use_singles = .false.
      use_t1fock = .false.
      atype = TT_DenseReplicatedTensor
      trafo_p4_out = .true.
      RHSdoubles_idx = 1

   case( MODEL_CC2, MODEL_CCSD )

      if(.not.present(p2))then
         call lsquit("ERROR(ccsolver_par): singles parameters need to be present in p2",-1)
      endif
      use_doubles = .true.
      use_singles = .true.
      use_t1fock = .true.
      atype = TT_DenseReplicatedTensor
      trafo_p2_out = .true.
      trafo_p4_out = .true.
      RHSsingles_idx = 1
      RHSdoubles_idx = 2

   case( MODEL_RICC2 )

      use_singles = .true.
      use_doubles = .false.
      use_t1fock = .true.
      if (JOB==SOLVE_AMPLITUDES) use_t1fock = .false.
      if (job==SOLVE_EX_AMPLITUDES) trafo_p2_in = .true.
      atype = TT_DenseReplicatedTensor
      trafo_p2_out = .true.
      RHSsingles_idx = 1
      decricc2 = (.not.DECinfo%full_molecular_cc).and.(.not.DECinfo%do_lofex)
      if (decricc2) trafo_p4_out = .true.

   case( MODEL_CCS )

      use_singles = .true.
      use_doubles = .false.
      use_t1fock = .false.
      atype = TT_DenseReplicatedTensor
      trafo_p2_out = .true.
      RHSsingles_idx = 1
      not_ccs = .false.

   case( MODEL_CPSD2 )

      ! optimization of second order singles excitation vectors
      use_singles = .true.
      use_doubles = .false.
      use_t1fock = .false.
      atype = TT_DenseReplicatedTensor
      trafo_p2_out = .true.
      RHSsingles_idx = 1
      trafo_p6_in  = .true.
      trafo_p6_out = .true.

   case( MODEL_CPSD3 )

      ! optimization of second order singles ground state amplitudes
      use_singles = .true.
      use_doubles = .false.
      use_t1fock = .false.
      atype = TT_DenseReplicatedTensor
      trafo_p2_out = .true.
      RHSsingles_idx = 1

   case(MODEL_RPA,MODEL_SOSEX)

      use_doubles = .true.
      use_singles = .false.
      use_t1fock = .false.
      atype = TT_DenseReplicatedTensor
      trafo_p4_out = .true.
      RHSdoubles_idx = 1

   case default

      call lsquit("ERROR(ccsolver_par): requested model not yet implemented",-1)

   end select ModelSpecificSettings

   ! Sanity check 3: use doubles and/or singles
   if ((.not.use_singles) .and. (.not.use_doubles)) then
      call lsquit("ccsolver: need to use singles and/or doubles",DECinfo%output)
   end if

   !set job related
   JobSpecificSettings: select case(JOB)
   case(SOLVE_AMPLITUDES)

      use_pnos        = .false.
      get_multipliers = .false.
      prec_in_b       = .true.

   case(SOLVE_AMPLITUDES_PNO)

      use_pnos        = .true.
      get_multipliers = .false.
      prec_in_b       = .true.

      if(.not.present(p8)) then
         call lsquit('ccsolver: When using PNOs make sure MP2 amplitudes are &
            & in p8',DECinfo%output)
      end if

      trafo_p8_in  = .true.
      trafo_p8_out = .true.

   case(SOLVE_GS_MULTIPLIERS)

      use_pnos        = .false.
      get_multipliers = .true.
      prec_in_b       = .true.

      if(use_doubles)then
         if(.not.present(p8)) then
            call lsquit('ccsolver: When solving for the multipliers, make sure the&
               & doubles amplitudes are given in p8',DECinfo%output)
         end if
         trafo_p8_in  = .true.
         trafo_p8_out = .true.
      end if

      if(use_singles)then
         if(.not.present(p6)) then
            call lsquit('ccsolver: When solving for the multipliers, make sure the&
               & singles amplitudes are given in p6',DECinfo%output)
         end if
         trafo_p6_in  = .true.
         trafo_p6_out = .true.
      endif

   case(SOLVE_EX_MULTIPLIERS,SOLVE_EX_AMPLITUDES)

      use_pnos        = .false.
      get_multipliers = .true.
      prec_in_b       = .true.
      if (.not.present(excit)) then
         call lsquit('ccsolver: When solving for the ex multipliers, make sure the&
            & excitation energy excit is input to the ccsolver',DECinfo%output)
      end if

      if(use_doubles)then
         if(.not.present(p8)) then
            call lsquit('ccsolver: When solving for the ex multipliers, make sure the&
               & doubles amplitudes are given in p8',DECinfo%output)
         end if
         trafo_p8_in  = .true.
         trafo_p8_out = .true.
      end if

      if(use_singles.and.not_ccs)then
         if(.not.present(p6)) then
            call lsquit('ccsolver: When solving for the ex multipliers, make sure the&
               & singles amplitudes are given in p6',DECinfo%output)
         end if
         trafo_p6_in  = .true.
         trafo_p6_out = .true.
      endif

   case default
      call lsquit("ERROR(ccsolver_par):unknown jobid",-1)
   end select JobSpecificSettings

   if( DECinfo%ccsolver_overwrite_prec )then
      prec      = DECinfo%use_preconditioner
      prec_not1 = DECinfo%precondition_with_full
      prec_in_b = DECinfo%use_preconditioner_in_b
   endif

   ! These need to be optimized outside
   !vs = tensor_get_tdim_idx(RHS_i(RHSdoubles_idx),1)
   !os = tensor_get_tdim_idx(RHS_i(RHSdoubles_idx),2)
   call ccdriver_set_tensor_segments_and_alloc_workspace(MyLsitem,nb,no,nv,os,vs,local,saferun,use_singles,JOB,ccmodel,bg_was_init)
   bg = mem_is_background_buf_init()
   !bg_was_init = .false.

   ! dimension vectors
   occ_dims   = [nb,no]
   virt_dims  = [nb,nv]
   ao2_dims   = [nb,nb]
   ampl4_dims = [nv,nv,no,no]
   ampl2_dims = [nv,no]
   vovo_avail = tensor_is_initialized(VOVO)

   if(DECinfo%PL>1)call time_start_phase(PHASE_work, at = time_work, ttot = t_init, twall = time_prec1,&
      &labelttot = 'CCSOL: Init :', output = DECinfo%output)

   ! initialize T1 matrices and fock transformed matrices for CC and singles
   ! amplitudes and residual
   if(use_singles)then

      call tensor_minit(yo, occ_dims, local=local, Ttype=TT_DenseReplicatedTensor, bg=bg, label = 'ccsol_yo')
      call tensor_minit(xv, virt_dims,local=local, Ttype=TT_DenseReplicatedTensor, bg=bg, label = 'ccsol_xv' )

      call mem_alloc( t1,     DECinfo%ccMaxIter )
      call mem_alloc( omega1, DECinfo%ccMaxIter )

      do i=1,DECinfo%ccMaxDIIS
         call tensor_minit(t1(i), ampl2_dims, local=local, Ttype=TT_DenseReplicatedTensor, &
            &bg=bg, label="SinglesAmp" )
      enddo

   end if

   ! initialize doubles amplitudes and residuals
   if (use_doubles) then

      call mem_alloc( t2,     DECinfo%ccMaxDIIS )
      call mem_alloc( omega2, DECinfo%ccMaxDIIS )

      do i=1,DECinfo%ccMaxDIIS
         call tensor_minit(t2(i), ampl4_dims, local=local, Ttype=TT_TiledDistributedTensor, &
            &tdim=[vs,vs,os,os], bg=bg, label="DoublesAmp" )
      enddo

   end if


   if( use_t1fock) call tensor_minit( t1fock, ao2_dims, local=local, Ttype=atype , bg=bg, label='ccsol_t1fock' )


   ! go to a (pseudo) canonical basis
   ! --------------------------------
   call tensor_minit( Uo,   [no,no], local=local, Ttype=TT_DenseReplicatedTensor, label='ccsol_Uo' )
   call tensor_minit( Uv,   [nv,nv], local=local, Ttype=TT_DenseReplicatedTensor, label='ccsol_Uv' )
   ! create transformation matrices and get the basis
   call tensor_minit( Co , occ_dims, local=local, Ttype=TT_DenseReplicatedTensor, bg=bg, label='ccsol_Co' )
   call tensor_minit( Cv , virt_dims,local=local, Ttype=TT_DenseReplicatedTensor, bg=bg, label='ccsol_Cv' )
   ! get the fock matrix blocks
   call tensor_minit(oof, [no,no], local=local, Ttype=TT_DenseReplicatedTensor, bg=bg, label='ccsol_oof' )
   call tensor_minit(vvf, [nv,nv], local=local, Ttype=TT_DenseReplicatedTensor, bg=bg, label='ccsol_vvf' )
   call tensor_minit(vof, [nv,no], local=local, Ttype=TT_DenseReplicatedTensor, label='ccsol_vof' )
   call tensor_minit(ovf, [no,nv], local=local, Ttype=TT_DenseReplicatedTensor, label='ccsol_ovf' )

   call ccsolver_get_basis(local,use_pnos,fock,Co_i,Cv_i,Uo,Uv,Co,Cv,oof,vvf,ovf,vof)

   ! Use diagonal fock matrix elements for RICC2 and CCS
   ! MODIFY FOR NEW MODEL
   select case(ccmodel)
   case(MODEL_RICC2, MODEL_CCS, MODEL_CPSD2, MODEL_CPSD3)
      call mem_alloc( focc,  no )
      call mem_alloc( fvirt, nv )
      do ii = 1, no; focc(ii)  = tensor_get_elm(oof,[ii,ii]); enddo
      do aa = 1, nv; fvirt(aa) = tensor_get_elm(vvf,[aa,aa]); enddo
   end select

   if(DECinfo%PL>1)call time_start_phase(PHASE_work, at = time_work, ttot = time_prec1,&
      &labelttot = 'CCSOL: GET BASIS :', output = DECinfo%output)

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
   !transform input to the diagonal basis!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   call mem_alloc(RHS,size(RHS_i))
   do ii=1,size(RHS_i)
      call mem_alloc(order,tensor_get_mode(RHS_i(ii)))
      select case(tensor_get_mode(RHS_i(ii)))
      case(2)
         order = [1,2]
         atypeTMP = TT_DenseReplicatedTensor
      case(4)
         order = [1,3,2,4]
         atypeTMP = TT_TiledDistributedTensor
      case(6)
         order = [1,5,4,2,3,6]
         atypeTMP = TT_TiledDistributedTensor
      end select
      call tensor_init(RHS(ii),RHS_i(ii), Ttype=atypeTMP, local=local, order=order )

      call mem_dealloc(order)
      call tensor_free(RHS_i(ii))

      call ccsolver_trafo_basis2(Uo,Uv,RHS(ii),.true.)

   enddo
   call mem_dealloc(RHS_i)


   if(trafo_p1_in) call ccsolver_trafo_basis(Uo,Uv,p1,.true.)
   if(trafo_p2_in) call ccsolver_trafo_basis(Uo,Uv,p2,.true.)
   if(trafo_p3_in) call ccsolver_trafo_basis(Uo,Uv,p3,.true.)
   if(trafo_p4_in) call ccsolver_trafo_basis(Uo,Uv,p4,.true.)
   if(trafo_p5_in) call ccsolver_trafo_basis(Uo,Uv,p5,.true.)
   if(trafo_p6_in) call ccsolver_trafo_basis(Uo,Uv,p6,.true.)
   if(trafo_p7_in) call ccsolver_trafo_basis(Uo,Uv,p7,.true.)
   if(trafo_p8_in) call ccsolver_trafo_basis(Uo,Uv,p8,.true.)
   if(vovo_avail)  call ccsolver_trafo_basis(Uo,Uv,VOVO,.true.)

   if(fragment_job.and.use_pnos)then
      call local_can_trans(no,nv,nb,Uo%p%p,Uv%p%p,vv=frag%VirtMat,oo=frag%OccMat)
   endif

   ! Get the T1 transformation outside of the iterations when the multipliers
   ! are to be obtained since the singles amplitudes do not change anymore
   if( get_multipliers .and. use_singles .and. not_ccs)then
      call get_t1_matrices(MyLsitem,p6,Co,Cv,yo,xv,fock,t1fock,.true.,use_t1fock)
   endif

   if(DECinfo%PL>1)call time_start_phase(PHASE_work, at = time_work, ttot = time_fock_mat, &
      &twall = time_prec1 , labelttot = 'CCSOL: AO FOCK MATRIX :', output = DECinfo%output)


   !Get OVOV integrals from non-T1 transformed VOVO integrals or generate
   !----------------------------------------------------------------------
   if (use_doubles) then

      call tensor_minit(iajb, [no,nv,no,nv], local=local, Ttype=TT_TiledDistributedTensor, tdim=[os,vs,os,vs], bg=bg )

      if(.not.vovo_avail)then

         call tensor_zero(iajb)
         IF(DECinfo%RICCSDINTEGRALS)THEN
            MOSPEC(1) = 'O';  MOSPEC(2) = 'V';  MOSPEC(3) = 'O';  MOSPEC(4) = 'V'  
            call get_mo_riintegral_par( iajb, Co, Cv, Co, Cv, mylsitem, intspec, local ,MOSPEC)
         ELSE
            call get_mo_integral_par( iajb, Co, Cv, Co, Cv, mylsitem, intspec, local )
         ENDIF
      else
         ! Check external VOVO (no T1 trafo present!!)
         if( nv/=tensor_get_dims_idx(VOVO,1).or.no/=tensor_get_dims_idx(VOVO,2) )then
            call lsquit("ERROR(ccsolver): the external VOVO is allocated but cannot be used 1",6)
         endif
         if( .not. tensor_is_Dense(VOVO) )then
            if( vs/=tensor_get_tdim_idx(VOVO,1).or.os/=tensor_get_tdim_idx(VOVO,2) )then
               call lsquit("ERROR(ccsolver): the external VOVO is allocated but cannot be used 2",6)
            endif
         endif

         ! Use external VOVO
         call tensor_cp_data(VOVO, iajb, order = [2,1,4,3])
         call tensor_free(VOVO)

      endif
   end if

   call mem_alloc( B, DECinfo%ccMaxDIIS, DECinfo%ccMaxDIIS )
   call mem_alloc( c, DECinfo%ccMaxDIIS                    )

   call time_start_phase( PHASE_work, at = time_work, twall = time_start_guess )

   ! get guess amplitude vectors in the first iteration --> generate or read t*.restart
   ! ----------------------------------------------------------------------------------
   old_iter = 0
   if(use_singles)then

      call get_guess_vectors_singles(ccmodel,JOB,prec,Uo,Uv,oof,vvf, &
         & RHS(RHSsingles_idx),t1(1),s_norm,ccenergy,restart,old_iter,mylsitem)
      if (job==SOLVE_EX_AMPLITUDES.and.ccmodel==MODEL_RICC2) call tensor_cp_data(p2,t1(1))

   else
      s_norm = 0.0E0_realk
   end if
   if (use_doubles) then

      call get_guess_vectors_doubles(ccmodel,JOB,prec,Uo,Uv,oof,vvf, &
          & RHS(RHSdoubles_idx),t2(1),d_norm,ccenergy,restart,old_iter,local,mylsitem)
   else
      d_norm = 0.0E0_realk
   end if

   ! check for convergence
   if( restart )then
      two_norm_total = sqrt( (s_norm)**2 + (d_norm)**2 )
   else
      two_norm_total = DECinfo%ccConvergenceThreshold + 1.0E0_realk
   endif
   restart_from_converged = (two_norm_total < DECinfo%ccConvergenceThreshold)

   call tensor_free(vof)
   call tensor_free(ovf)

   if(DECinfo%PL>1) then
      call time_start_phase( PHASE_WORK, at = time_work, ttot = time_start_guess,&
         &labelttot = 'CCSOL: STARTING GUESS :', output = DECinfo%output, twall = time_main  )
   else
      call time_start_phase( PHASE_WORK, at = time_work, ttot = time_start_guess,&
         & output = DECinfo%output, twall = time_main  )
   end if

   ! Print Job Header
   ! ----------------
   Call print_ccjob_header(ccmodel,ccPrintLevel,fragment_job,&
      & JOB,nb,no,nv,DECinfo%ccMaxDIIS,restart,restart_from_converged,old_iter)


   If_not_converged: if(.not.restart_from_converged)then

      !set special quantities, if the mos are precalculated set mos, if a PNO
      !calculation is requested, set the pno space information
      call ccsolver_get_special(ccmodel,mylsitem,no,nv,nb,use_pnos,mo_ccsd,Co,Cv,pgmo_diag,pgmo_up,&
         &MOinfo,nspaces,pno_cv,pno_S,m4=p8,frag=frag)

      break_iterations = .false.
      crop_ok          = .false.
      prev_norm        = huge(prev_norm)

      if(use_singles)then
         do i=1,DECinfo%ccMaxDIIS
            call tensor_minit(omega1(i), ampl2_dims, local=local, Ttype=TT_DenseReplicatedTensor,bg=bg )
         enddo
      endif

      if(use_doubles)then
         do i=1,DECinfo%ccMaxDIIS
            call tensor_minit(omega2(i), ampl4_dims, local=local,Ttype=TT_TiledDistributedTensor, tdim=[vs,vs,os,os], bg=bg )
         enddo
      endif

      ! Iterate the equations
      ! ---------------------
      CCIteration : do iter=1,DECinfo%ccMaxIter

         if(DECinfo%PL>1)call time_start_phase( PHASE_work, at = time_work, twall = time_iter ) 

         iter_idx = get_iter_idx(iter    )
         next     = get_iter_idx(iter + 1)
         nSS      = min(iter,DECinfo%ccMaxDIIS)

         ! Initialize residual vectors as r = 0
         ! ------------------------------------
         if(use_singles) call tensor_zero(omega1(iter_idx))
         if(use_doubles) call tensor_zero(omega2(iter_idx))

         if(DECinfo%PL>1)call time_start_phase( PHASE_work, at = time_work, twall = time_t1_trafo ) 

         ! Get special t1 matrices, else just the normal fock and trafo matrices
         ! ---------------------------------------------------------------------
         if(use_singles) then
            select case( JOB )
            case( SOLVE_AMPLITUDES, SOLVE_AMPLITUDES_PNO)
               call get_t1_matrices(MyLsitem,t1(iter_idx),Co,Cv,yo,xv,fock,t1fock,.true.,use_t1fock)
            case( SOLVE_GS_MULTIPLIERS, SOLVE_EX_MULTIPLIERS, SOLVE_EX_AMPLITUDES )
               ! Do nothing, the t1fock matrix and the yo and xv have been initialized
            end select
         end if

         if(DECinfo%PL>1) call time_start_phase( PHASE_work, at = time_work, ttot = time_t1_trafo, &
            &labelttot= 'CCIT: T1 TRAFO        :', output = DECinfo%output, twall = time_residual ) 

         ! Update get the transformation Ax and subtract the rhs b to obtain r = Ax - b
         !-----------------------------------------------------------------------------
         call ccsolver_get_residual(ccmodel,JOB,omega2,t2,fock,t1fock,iajb,no,nv, &
            & oof,vvf,Co,xv,yo,Cv,nb,MyLsItem,omega1,t1,pgmo_diag,pgmo_up,MOinfo,mo_ccsd, &
            & pno_cv,pno_s,nspaces,iter,local,use_pnos,restart,focc,fvirt,frag=frag,m1=p6, &
            & m2=p8,ec=ccenergy,excit=excit)

         if(use_singles) call tensor_add(omega1(iter_idx),-1.0E0_realk,RHS(RHSsingles_idx))
         if(use_doubles) call tensor_add(omega2(iter_idx),-1.0E0_realk,RHS(RHSdoubles_idx))

         if (ccmodel==MODEL_CPSD2) then
            ! project out CCS vector from trial vector to avoid numerical instabilities
            do ii=1,100
               proj = -tensor_ddot(omega1(iter_idx),p6)
               call tensor_add(omega1(iter_idx),proj,p6)
               if (proj < DECinfo%ccConvergenceThreshold) exit
            end do
            if (proj >= DECinfo%ccConvergenceThreshold) then
               write(DECinfo%output,*) "WARNING: CPSD2 second-order singles excitation vectors!"
               write(DECinfo%output,*) "WARNING: Projection not optimal =", proj
            end if
         end if

         if(DECinfo%PL>1) call time_start_phase( PHASE_work, at = time_work, ttot = time_residual, &
            &labelttot= 'CCIT: RESIDUAL        :', output = DECinfo%output, twall = time_crop_mat ) 

         !calculate crop matrix
         !---------------------
         call ccsolver_calculate_crop_matrix(B,nSS,omega2,omega1,oof,vvf,ccmodel,local,prec_in_b)

         if(DECinfo%PL>1) call time_start_phase( PHASE_work, at = time_work, ttot = time_crop_mat, &
            &labelttot= 'CCIT: CROP MATRIX     :', output = DECinfo%output, twall = time_solve_crop ) 

         ! solve crop/diis equation
         !-------------------------
         call CalculateDIIScoefficientsII(nSS,B,c,DECinfo%PL>3)

         if(DECinfo%PL>1) call time_start_phase( PHASE_work, at = time_work, ttot = time_solve_crop, &
            &labelttot= 'CCIT: SOLVE CROP      :', output = DECinfo%output, twall = time_mixing ) 


         ! Calculate linear combinations of the residual and parameter vectors
         ! -------------------------------------------------------------------
         if(use_singles) then
            call tensor_minit(omega1_opt, ampl2_dims, local=local, Ttype=TT_DenseTensor,bg=bg )
            call tensor_minit(t1_opt    , ampl2_dims, local=local, Ttype=TT_DenseTensor,bg=bg )
            call tensor_zero(omega1_opt)
            call tensor_zero(t1_opt    )
         end if

         if(use_doubles)then
            call tensor_minit(omega2_opt, ampl4_dims, local=local, Ttype=TT_TiledDistributedTensor, tdim=[vs,vs,os,os], bg=bg )
            call tensor_minit(t2_opt    , ampl4_dims, local=local, Ttype=TT_TiledDistributedTensor, tdim=[vs,vs,os,os], bg=bg )
            call tensor_zero( omega2_opt )
            call tensor_zero( t2_opt     )
         end if

         do i=1,nSS

            ! mix singles
            if(use_singles) then
               call tensor_add( omega1_opt, c(i), omega1(i), force_sync=(i==nSS) )
               call tensor_add( t1_opt,     c(i), t1(i),     force_sync=(i==nSS) )
               !print *,"singles opt",i,tensor_norm(omega1_opt),tensor_norm(t1_opt)
            end if

            ! mix doubles
            if(use_doubles)then
               call tensor_add( omega2_opt, c(i), omega2(i), force_sync=(i==nSS) )
               call tensor_add( t2_opt,     c(i), t2(i),     force_sync=(i==nSS) )
               !print *,"doubles opt",i,tensor_norm(omega2_opt),tensor_norm(t2_opt)
            end if

         end do

         if(DECinfo%PL>1) call time_start_phase( PHASE_work, at = time_work, ttot = time_mixing, &
            &labelttot= 'CCIT: MIXING          :', output = DECinfo%output, twall = time_norm )

         ! Check for the convergence
         ! -------------------------
         one_norm1 = 0.0E0_realk; one_norm2 = 0.0E0_realk
         if(use_singles) one_norm1 = tensor_norm(omega1(iter_idx))**2
         if(use_doubles) one_norm2 = tensor_norm(omega2(iter_idx))**2
         one_norm_total = one_norm1 + one_norm2
         two_norm_total = sqrt(one_norm_total)
         test_norm      = two_norm_total

         ! intentionally quit prematurely
         ! ------------------------------
         if(iter==5.and.((DECinfo%CRASHCALC.and.DECinfo%full_molecular_cc).or.DECinfo%ccsolverskip))then
            if(.not.DECinfo%ccsolverskip)then
               print*,'Calculation was intentionally crashed due to keyword .CRASHCALC'
               print*,'This keyword is only used for debug and testing purposes'
               print*,'We want to be able to test the .RESTART keyword'
               print*,'In the CC case only quit prematurely, then this keyword is even more handy'
               WRITE(DECinfo%output,*)'Calculation was intentionally crashed due to keyword .CRASHCALC'
               WRITE(DECinfo%output,*)'This keyword is only used for debug and testing purposes'
               WRITE(DECinfo%output,*)'We want to be able to test the .RESTART keyword'
               print*,"SETTING TEST_NORM TO QUIT"
            endif
            test_norm=0.9*DECinfo%ccConvergenceThreshold
         endif

         ! simple crop diagnostics
         if(two_norm_total < prev_norm) then
            crop_ok=.true.
         else
            crop_ok=.false.
            write(DECinfo%output,'(a)') ' warning :: total norm was smaller in previous iteration !!! '
         end if
         prev_norm=two_norm_total

         ! check if this is the last iteration
         if(iter == DECinfo%ccMaxIter .or. test_norm < DECinfo%ccConvergenceThreshold) &
            break_iterations=.true.

         if(DECinfo%PL>1) call time_start_phase( PHASE_work, at = time_work, ttot = time_norm, &
            &labelttot= 'CCIT: GET NORMS       :', output = DECinfo%output, twall = time_energy ) 

         if( JOB == SOLVE_AMPLITUDES.or.JOB == SOLVE_AMPLITUDES_PNO )then

            ! calculate the correlation energy and fragment energy
            ! ----------------------------------------------------

            ! MODIFY FOR NEW MODEL
            ! If you implement a new model, please insert call to energy routine here,
            ! or insert a call to get_cc_energy if your model uses the standard CC energy expression.

            EnergyForCCmodel: select case(CCmodel)
            case( MODEL_MP2, MODEL_RIMP2, MODEL_LSTHCRIMP2, MODEL_LAOMP2, MODEL_SOSRIMP2 )

               ccenergy = get_mp2_energy(t2(iter_idx),iajb)

            case( MODEL_RICC2, MODEL_CPSD2, MODEL_CPSD3)

               ! Do nothing, for ricc2 the energy is calculated in the residual routine.
               ! For CPSD2, ccenergy is the second-order correction to CIS excitation energies
               ! and it has been calculated together with the right-hand-side before entering the solver.
               ! For CPSD3 we are calculating second-order singles and no ground state energy is calculated.

            case( MODEL_CC2, MODEL_CCSD )

               ! CC2, CCSD, or CCSD(T) (for (T) calculate CCSD contribution here)
               ccenergy = get_cc_energy(t1(iter_idx),t2(iter_idx),iajb)

            case(MODEL_RPA)

               ccenergy = get_RPA_energy_arrnew(t2(iter_idx),iajb,no,nv)

               if(DECinfo%SOS) then
                  ccenergy =ccenergy+get_SOSEX_cont_arrnew(t2(iter_idx),iajb,no,nv)
               endif

            case(MODEL_SOSEX)
               ccenergy = get_RPA_energy_arrnew(t2(iter_idx),iajb,no,nv)
               ccenergy =ccenergy+get_SOSEX_cont_arrnew(t2(iter_idx),iajb,no,nv)

            case default
               ! MODEL RIMP2 defaults here since it shoule not use this solver

               call lsquit("ERROR(ccsolver_par):energy expression for your model&
                  & not yet implemented",-1)

            end select EnergyForCCmodel

         endif

         if(DECinfo%PL>1) call time_start_phase( PHASE_work, at = time_work, ttot = time_energy, &
            &labelttot= 'CCIT: GET ENERGY      :', output = DECinfo%output, twall = time_copy_opt) 

         ! if crop, put the optimal in place of trial (not for diis)
         ! ---------------------------------------------------------

         if(DECinfo%use_crop) then
            if(use_singles) then
               call tensor_cp_data( omega1_opt, omega1(iter_idx), force_sync=.true. )
               call tensor_cp_data( t1_opt,     t1(iter_idx),     force_sync=.true. )
            end if
            if(use_doubles) then
               call tensor_cp_data( omega2_opt, omega2(iter_idx), force_sync=.true. )
               call tensor_cp_data( t2_opt,     t2(iter_idx),     force_sync=.true. )
            end if
         end if

         if(DECinfo%PL>1) call time_start_phase( PHASE_work, at = time_work, ttot = time_copy_opt, &
            &labelttot= 'CCIT: COPY OPTIMALS   :', output = DECinfo%output, twall = time_new_guess ) 

         ! generate next trial vector if this is not the last iteration
         ! ------------------------------------------------------------
         if(.not.break_iterations) then
            if( prec ) then

               if(use_singles) then

                  omega1_prec = precondition_singles(omega1_opt,oof,vvf)

                  call tensor_cp_data(t1_opt,t1(next))
                  call tensor_add(t1(next),1.0E0_realk,omega1_prec, force_sync=.true.)
                  call tensor_free(omega1_prec)

               end if
               if(use_doubles) then

                  call precondition_doubles(omega2_prec,omega2_opt,oof,vvf,local,'vvoo')

                  call tensor_cp_data(t2_opt,t2(next))
                  call tensor_add(t2(next),1.0E0_realk,omega2_prec, force_sync=.true.)
                  call tensor_free(omega2_prec)

               end if

            else

               if(use_singles)then

                  call tensor_cp_data(t1_opt,t1(next))
                  call tensor_add(t1(next),1.0E0_realk,omega1_opt, force_sync=.true.)
#ifdef VAR_MPI
                  if( .not. local) call tensor_sync_replicated(t1(next))
#endif
               endif

               if(use_doubles) then

                  call tensor_cp_data(t2_opt,t2(next))
                  call tensor_add(t2(next),1.0E0_realk,omega2_opt, force_sync=.true.)

               end if

            end if
         end if

         if(DECinfo%PL>1) call time_start_phase( PHASE_work, at = time_work, ttot = time_new_guess, &
            &labelttot= 'CCIT: NEW GUESS VEC.  :', output = DECinfo%output ) 

         ! delete optimals
         ! ---------------
         if(use_doubles) then
            call tensor_free(t2_opt); call tensor_free(omega2_opt)
         end if
         if(use_singles) then
            if (ccmodel==MODEL_CPSD2) then
               ! project out CCS vector from trial vector to avoid numerical instabilities
               do ii=1,100
                  proj = -tensor_ddot(t1(next),p6)
                  call tensor_add(t1(next),proj,p6)
                  if (proj < DECinfo%ccConvergenceThreshold) exit
               end do
               if (proj >= DECinfo%ccConvergenceThreshold) then
                  write(DECinfo%output,*) "WARNING: CPSD2 second-order singles excitation vectors!"
                  write(DECinfo%output,*) "WARNING: Projection not optimal =", proj
               end if
            end if
            call tensor_free(t1_opt); call tensor_free(omega1_opt)
         end if

         ! Checkpoint the calculation
         ! --------------------------
         if(saferun.and..not.break_iterations)then

            if(DECinfo%PL>1) call time_start_phase( PHASE_work, at = time_work, twall = time_write ) 

            if(use_singles) call save_current_guess(singles,iter+old_iter,two_norm_total,ccenergy,Uo,Uv,t1(next),.false.,job)
            if(use_doubles) call save_current_guess(doubles,iter+old_iter,two_norm_total,ccenergy,Uo,Uv,t2(next),.false.,job)

            if(DECinfo%PL>1) call time_start_phase( PHASE_work, at = time_work, ttot = time_write, &
               &labelttot= ' CCIT: NEW GUESS WRITE :', output = DECinfo%output) 

         endif


         if(DECinfo%PL>1) call time_start_phase( PHASE_work, at = time_work, ttot = time_iter, &
            &labelttot= 'CCIT: ITERATION       :', output = DECinfo%output) 

         call print_ccjob_iterinfo(iter+old_iter,two_norm_total,ccenergy,get_multipliers,fragment_job)

         last_iter = iter
         if(break_iterations) exit

      end do CCIteration

      !Free residuals
      ib = DECinfo%ccMaxDIIS; ie = 1
      if(use_doubles) then
         do i=ib,ie,-1; iter_idx = get_iter_idx(i); call tensor_free(omega2(iter_idx)); end do
      end if
      if(use_singles) then
         do i=ib,ie,-1; iter_idx = get_iter_idx(i); call tensor_free(omega1(iter_idx)); end do
      endif

   else

      call print_ccjob_iterinfo(old_iter,two_norm_total,ccenergy,get_multipliers,fragment_job)

      break_iterations = .true.; last_iter = 1

   endif If_not_converged


   call time_start_phase( PHASE_work, at = time_work, ttot = time_main, labelttot = 'CCSOL: MAIN LOOP      :', &
      & output = DECinfo%output, twall = time_finalize )

   ! Free memory and save final amplitudes
   ! *************************************
   call ccsolver_free_special(pgmo_up,pgmo_diag,MOinfo,restart_from_converged,&
      &mo_ccsd,pno_cv,pno_S,nspaces,use_pnos,frag)

   ! Save two-electron integrals in the order (virt,occ,virt,occ), save the used RHS or restore the old rhs
   if (use_doubles) then
      call tensor_minit( tmp2, [nv,no,nv,no], local=local, tdim=[vs,os,vs,os],Ttype=TT_TiledDistributedTensor )
      call tensor_cp_data(iajb, tmp2, order = [2,1,4,3] )
      call tensor_free(iajb)
   end if

   iter_idx = get_iter_idx(last_iter)
   ! For DEC get RICC2 doubles explicitly
   if (decricc2) then
      ! integrals
      call tensor_minit(tmp2, [nv,no,nv,no], local=local, tdim=[vs,os,vs,os],Ttype=TT_TiledDistributedTensor )
      ! doubles amplitudes
      call tensor_minit(tmp1, [nv,no,nv,no], local=local, tdim=[vs,os,vs,os],Ttype=TT_TiledDistributedTensor )
      call dec_get_ricc2_doubles(nb,no,nv,tmp2,tmp1,focc,fvirt,Co,Cv,xv,yo,mylsitem)
   end if

   ! remove preconditioning matrices
   call tensor_free(oof)
   call tensor_free(vvf)

   call tensor_free(Cv)
   call tensor_free(Co)

   select case(ccmodel)
   case(MODEL_RICC2, MODEL_CCS, MODEL_CPSD2, MODEL_CPSD3)
      call mem_dealloc( focc  )
      call mem_dealloc( fvirt )
   end select


   if(use_t1fock) call tensor_free(t1fock)

   ! Save final double amplitudes (to file if saferun)
   if (use_doubles) then
      call tensor_minit( tmp1, [nv,no,nv,no], local=local, tdim = [vs,os,vs,os], Ttype=TT_TiledDistributedTensor )
      call tensor_cp_data(t2(iter_idx), tmp1, order = [1,3,2,4] )
   end if
   if(use_singles) then
      call tensor_minit(tmp3,[nv,no])
      call tensor_cp_data(t1(iter_idx), tmp3 )
   endif

   !SAFE THE FINAL AMPLITUDES, NOT YET REORDERED
   !                          ------------------
   if(saferun.and..not.restart_from_converged.and..not.DECinfo%CRASHCALC)then
      if (use_singles) call save_current_guess(singles,last_iter+old_iter,two_norm_total,ccenergy,Uo,Uv,t1(iter_idx),.true.,job)
      if (use_doubles) call save_current_guess(doubles,last_iter+old_iter,two_norm_total,ccenergy,Uo,Uv,t2(iter_idx),.true.,job)
   endif


   ! Free  amplitudes and residuals
   ib = DECinfo%ccMaxDIIS; ie = 1

   if(use_doubles) then
      do i=ib,ie,-1; iter_idx = get_iter_idx(i); call tensor_free(t2(iter_idx)); end do
      call mem_dealloc(t2); call mem_dealloc(omega2)
   end if

   if(use_singles) then
      do i=ib,ie,-1; iter_idx = get_iter_idx(i); call tensor_free(t1(iter_idx)); end do
      call mem_dealloc(t1); call mem_dealloc(omega1)
      call tensor_free(xv); call tensor_free(yo)
   end if

   call mem_dealloc(B)
   call mem_dealloc(c)

   call time_start_phase(PHASE_WORK,at = time_work, twall = ttotend_wall, tcpu = ttotend_cpu )

   if (use_doubles) t2fnorm2 = tensor_norm(tmp1)**2
   if (use_singles) t1fnorm2 = tensor_norm(tmp3)**2

   call print_ccjob_summary(break_iterations,get_multipliers,fragment_job,&
      &last_iter+old_iter,use_singles,use_doubles,ccenergy,ttotend_wall,&
      &ttotstart_wall,ttotend_cpu,ttotstart_cpu,t1fnorm2,t2fnorm2,nm1=t1fnorm2,nm2=t2fnorm2)

   call ccdriver_dealloc_workspace(saferun,local,bg_was_init)

   !initialize and copy data to output arrays
   if(use_doubles.or.decricc2)then
      call tensor_init(VOVO,tmp2, bg = bg_was_init)
      call tensor_free(tmp2)

      call tensor_init( p4, tmp1, bg = bg_was_init )
      call tensor_free(tmp1)
   end if

   if(use_singles) then
      if((.not.longrange_singles) .and. (.not.trafo_p2_in)) then 
         call tensor_minit(p2,[nv,no],local=local,Ttype=atype,bg=bg_was_init,label='p2_ccsolver')
      end if
      call tensor_cp_data(tmp3, p2 )
      call tensor_free(tmp3)
      call tensor_sync_replicated_wrap(local,p2) 
   endif

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !transform back to original basis!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   if(use_doubles.or.decricc2) then
      call ccsolver_trafo_basis(Uo,Uv,VOVO,.false.)
   end if
   
   ! Free the RHS, if the original RHS is to be restored, this is the place!
   do ii=1,size(RHS); call tensor_free(RHS(ii)); enddo
   call mem_dealloc(RHS)

   if(trafo_p1_out) call ccsolver_trafo_basis(Uo,Uv,p1,.false.)
   if(trafo_p2_out) call ccsolver_trafo_basis(Uo,Uv,p2,.false.)
   if(trafo_p3_out) call ccsolver_trafo_basis(Uo,Uv,p3,.false.)
   if(trafo_p4_out) call ccsolver_trafo_basis(Uo,Uv,p4,.false.)
   if(trafo_p5_out) call ccsolver_trafo_basis(Uo,Uv,p5,.false.)
   if(trafo_p6_out) call ccsolver_trafo_basis(Uo,Uv,p6,.false.)
   if(trafo_p7_out) call ccsolver_trafo_basis(Uo,Uv,p7,.false.)
   if(trafo_p8_out) call ccsolver_trafo_basis(Uo,Uv,p8,.false.)

   !ccenergy_check = 0.0E0_realk
   !do ii =1,no
   !do jj =1,no
   !do aa =1,nv
   !do bb =1,nv
   !   ccenergy_check = ccenergy_check + (tensor_get_elm(p4,[aa,ii,bb,jj]) +&
   !   & tensor_get_elm(p2,[aa,ii])*tensor_get_elm(p2,[bb,jj]) ) * &
   !   & (2*tensor_get_elm(VOVO,[aa,ii,bb,jj]) - tensor_get_elm(VOVO,[aa,jj,bb,ii]))
   !enddo
   !enddo
   !enddo
   !enddo
   !print *,"test energy",ccenergy,ccenergy_check


   if(fragment_job.and.use_pnos)then
      call can_local_trans(no,nv,nb,Uo%p%p,Uv%p%p,oo=frag%OccMat,vv=frag%VirtMat)
   endif

   call tensor_free(Uo)
   call tensor_free(Uv)


   if(DECinfo%PL>1)call time_start_phase( PHASE_work, at = time_work, ttot = time_finalize, &
      &labelttot = 'CCSOL: FINALIZATION   :', output = DECinfo%output )

   ! Print total wall time (min.) for everything
   call time_start_phase(PHASE_WORK, twall = ttotend_wall, tcpu = ttotend_cpu )
   write(DECinfo%output,'(1X,a,F18.5)') 'CCSOLVER - tot time (min.) ', &
        & (ttotend_wall-ttotstart_wall)/60.0_realk

end subroutine ccsolver

subroutine ccdriver_set_tensor_segments_and_alloc_workspace(MyLsitem,nb,no,nv,os,vs,local,saferun,&
     & use_singles,JOB,ccmodel,bg_was_init)
   implicit none
   type(lsitem), intent(inout) :: MyLsitem
   integer, intent(in)  :: nb, no, nv, JOB, ccmodel
   integer, intent(out) :: os,vs
   logical, intent(in)  :: local,saferun,use_singles
   logical, intent(inout) :: bg_was_init
   integer :: ntpm(4),nt, sch, buf
   integer(kind=ls_mpik) :: nnod
   real(realk) :: MemFree
   integer(kind=8) :: mem41,mem31,mem21
   integer(kind=8) :: mem42,mem32,mem22
   integer(kind=8) ::mem_out, mem_in, w1,w2, mem_o, mem_i, mem_in_basic,mem_out_basic
   integer(kind=8) :: bytes, Freebytes, bytes_to_alloc
   integer(kind=8) :: nelms_ccdriver, nelms_int0,nelms_int1,nelms_int2,nelms_int3, nelms_res_in, nelms_res_out
   logical :: use_bg
   integer(kind=8) :: elm
   integer :: MinAO,iAO,s,nbuffs, bs

   nnod = 1
#ifdef VAR_MPI
   nnod = infpar%lg_nodtot
#endif

   !get tensor segments
   call get_symm_tensor_segmenting_simple(int(nnod),no,nv,os,vs,DECinfo%cc_solver_tile_mem,DECinfo%tensor_segmenting_scheme)

   ! allocate the buffer in the background
   use_bg      = DECinfo%use_bg_buffer
   bg_was_init = mem_is_background_buf_init()
   !print *,"BG was initialized",bg_was_init

   if(use_bg)then

      bytes_to_alloc = int(DECinfo%bg_memory*(1024.0**3), kind=8)

      if( bg_was_init )then
         if( .not. local )then
#ifdef VAR_MPI
            call lspdm_init_global_buffer(.true.)
#endif
         endif
      endif
   endif

end subroutine ccdriver_set_tensor_segments_and_alloc_workspace
subroutine ccdriver_dealloc_workspace(saferun,local,bg_was_init)
   implicit none
   logical, intent(in)  :: saferun,local,bg_was_init
   integer :: ntpm(4),nt
   integer(kind=ls_mpik) :: nnod
   real(realk) :: bytes, Freebytes,bytes_to_alloc,mem4,mem3,mem2
   logical :: use_bg
   integer(kind=8) :: elm
   integer :: MinAO,iAO

   nnod = 1
#ifdef VAR_MPI
   nnod = infpar%lg_nodtot
#endif

   ! deallocate the buffer in the background
   use_bg = DECinfo%use_bg_buffer

   if(use_bg)then

      if (bg_was_init)then
#ifdef VAR_MPI
         if(.not. local)then
            call lspdm_free_global_buffer(.true.)
         endif
#endif
      else
         if( local )then
            call mem_free_background_alloc()
#ifdef VAR_MPI
         else
            call mem_free_background_alloc_all_nodes(infpar%lg_comm)
            call lspdm_free_global_buffer(.true.)
#endif
         endif
      endif
   endif

end subroutine ccdriver_dealloc_workspace


function get_iter_idx(iter) result(iter_idx)
   implicit none
   integer, intent(in) :: iter
   integer :: iter_idx
   iter_idx = mod(iter-1, DECinfo%ccMaxDIIS)+1
end function get_iter_idx

subroutine ccsolver_get_residual(ccmodel,JOB,omega2,t2,fock,t1fock,iajb,no,nv,&
      & ppfock_prec,qqfock_prec,co,xv,yo,cv,nb,MyLsItem,omega1,t1,pgmo_diag,pgmo_up, &
      & MOinfo,mo_ccsd,pno_cv,pno_s,nspaces,iter,local,use_pnos,restart,eocc,evir, &
      & frag,m1,m2,ec,excit)

   implicit none

   !> coupled cluster model
   integer,intent(in) :: ccmodel
   !> Type of JOB (energy residual, multipliers...)
   integer, intent(in) :: JOB
   !> doubles residual and amplitudes
   type(tensor), intent(inout) :: omega2(:),t2(:)
   !> AO fock and T1-transformed matrices
   type(tensor), intent(inout) :: fock,t1fock
   !> 2-electron intgrals (no T1-trans)
   type(tensor), intent(inout) :: iajb
   !> MO dimensions
   integer, intent(in) :: no, nv
   !> fock matrix preconditioner (?)
   type(tensor), intent(inout) :: ppfock_prec, qqfock_prec
   !> T1- transformation matrices
   type(tensor), intent(inout) :: co,xv,yo,cv
   !> number of basis function
   integer, intent(in) :: nb
   !> Integral information
   type(lsitem),intent(inout) :: MyLsItem
   !> singles residual and amplitudes
   type(tensor), intent(inout) :: omega1(:), t1(:)
   !> MO integrals
   type(tensor), intent(inout) :: pgmo_diag, pgmo_up
   !> information for batching of MO integrals
   type(MObatchInfo),intent(inout) :: MOinfo
   !> Use MO-based residual routine
   logical, intent(in) :: mo_ccsd
   !> PNO arays
   type(PNOSpaceInfo), intent(in), pointer :: pno_cv(:), pno_S(:)
   !> iteration index, and number of PNO spaces (?)
   integer, intent(in) :: iter, nspaces
   !> large quantities are kept locally
   logical, intent(in) :: local
   !> calc uses PNOs
   logical, intent(in) :: use_pnos
   !> This is a restarted calculation
   logical, intent(inout) :: restart
   !> Orbital energies (needed for RICC2)
   real(realk), intent(in), pointer :: eocc(:), evir(:)
   !> fragment in case of dec
   type(decfrag), intent(inout), optional    :: frag
   !> multipliers
   type(tensor), intent(inout), optional :: m1,m2
   !> correlation energy (from RI-CC2 residual routine)
   real(realk), intent(out), optional :: ec
   !> excitation energy for transition multipliers
   real(realk), intent(inout), optional :: excit

   integer :: use_i
   real(realk) :: exc, sc
   !FIXME: remove these by implementing a massively parallel version of the
   !multipliers residual
   type(tensor) :: o2,tl2,ml4, ppfock, qqfock,pqfock,qpfock
   ! readme : get residuals, so far this solver supports only singles and doubles
   !          amplitudes (extension to higher iterative model is trivial); differences
   !          are mainly based on the set of residual vectors to be evaluated
   integer :: os, vs
   integer :: a

   use_i = get_iter_idx(iter)

   ! MODIFY FOR NEW MODEL
   ! If you implement a new model, please insert call to your own residual routine here!
   SelectCoupledClusterModel : select case( ccmodel )
   case( MODEL_MP2 )

      select case(JOB)
      case( SOLVE_AMPLITUDES )
         call get_simple_parallel_mp2_residual(omega2(use_i),&
            &t2(use_i),ppfock_prec,qqfock_prec,iter,local)
      case default
         call lsquit("ERROR(ccsolver_get_residual): job not implemented for MP2",-1)
      end select

   case( MODEL_RIMP2,MODEL_LSTHCRIMP2, MODEL_LAOMP2, MODEL_SOSRIMP2)

      call lsquit('ERROR(get_residual): RI-MP2 has no residual - non iterative',-1)

   case( MODEL_CC2, MODEL_CCSD ) !CC2 or  CCSD

      select case(JOB)
      case( SOLVE_AMPLITUDES, SOLVE_AMPLITUDES_PNO )

         call ccsd_residual_wrapper(ccmodel,omega2(use_i),t2(use_i),&
            & fock,t1fock,iajb,no,nv,co,xv,yo,cv,nb,&
            & MyLsItem,omega1(use_i),t1(use_i),pgmo_diag,pgmo_up,MOinfo,mo_ccsd,&
            & pno_cv,pno_s,nspaces, iter,local,use_pnos,restart,frag=frag)


      case( SOLVE_GS_MULTIPLIERS )
         if (ccmodel == MODEL_CC2)then
            call lsquit("ERROR(ccsolver_get_residual): CC2 multipliers not implemented",-1)
         endif



         if(DECinfo%simple_multipler_residual)then
            if(.not. local)then
               print *,"WARNING(ccsolver_get_residual): the CCSD multiplier residual is not yet parallelized"
            endif
            !FIXME: remove this dirty workaround due to the noddy implementation
            call tensor_minit(o2,[nv,no,nv,no])
            call tensor_zero(o2)
            call tensor_minit(tl2,[nv,no,nv,no])
            call tensor_cp_data(t2(use_i),tl2,order=[1,3,2,4])
            call tensor_minit(ml4,[nv,no,nv,no])
            call tensor_cp_data(m2,ml4)
            call get_ccsd_multipliers_simple(omega1(use_i)%p%p,o2%p%p,m1%p%p&
               &,ml4%p%p,t1(use_i)%p%p,tl2%p%p,t1fock%p%p,co%p%p,yo%p%p,xv%p%p,cv%p%p&
               &,no,nv,nb,MyLsItem)

            !print *, "Debug print o2_aibj: "
            !do a=1,tensor_get_nelms(o2)
            !  if (ABS(o2%p%p(a))>0.00000001)then
            !    write (*,'(i5,F12.8)') a, o2%p%p(a)
            !  endif
            !end do
            !DEBUG DEBUG DEBUG

            call tensor_cp_data(o2,omega2(use_i),order=[1,3,2,4])

            !DEBUG DEBUG DEBUG
            !print *, "ON OUTPUT"
            !call print_norm(omega1(use_i),"omega1(use_i):",print_=.true.)
            !print *,"omega1(use_i):",tensor_norm(omega1(use_i))
            !call print_norm(o2,"o2:",print_=.true.)
            !print *,"o2:",tensor_norm(o2)
            !print *,"omega2 after copy back",tensor_norm(omega2(use_i))
            !DEBUG

            call tensor_free(o2)
            call tensor_free(tl2)
            call tensor_free(ml4)

         else

            vs = tensor_get_tdim_idx(t2(use_i),1)
            os = tensor_get_tdim_idx(t2(use_i),4)

            call tensor_minit(tl2,[nv,no,nv,no],tdim=[vs,os,vs,os],Ttype=tensor_get_type(t2(use_i)))
            call tensor_minit(o2, [nv,no,nv,no],tdim=[vs,os,vs,os],Ttype=tensor_get_type(t2(use_i)))
            call tensor_cp_data(t2(use_i),tl2,order=[1,3,2,4])
            call tensor_zero(o2)

            !DEBUG DEBUG DEBUG
            !print *, "ON INPUT"
            !call print_norm(omega1(use_i),"omega1(use_i):",print_=.true.)
            !print *,"omega1(use_i):",tensor_norm(omega1(use_i))
            !call print_norm(o2,"o2:",print_=.true.)
            !print *,"o2:",tensor_norm(o2)
            !call print_norm(m2,"m2:",print_=.true.)
            !call print_norm(m4,"m4:",print_=.true.)
            !call print_norm(m4,"m4:",print_=.true.)
            !call print_norm(t1(use_i),"t1(use_i):",print_=.true.)
            !call print_norm(tl2,"tl2:",print_=.true.)
            !DEBUG DEBUG DEBUG

            call get_ccsd_multipliers_parallel(omega1(use_i),o2,iajb,m1&
                &,m2,t1(use_i),tl2,t1fock,co,yo,xv,cv&
                &,no,nv,nb,iter,MyLsItem)

            !DEBUG
            !print *, "Debug print o2_aibj: "
            !do a=1,tensor_get_nelms(o2)
            !  if (ABS(o2%p%p(a))>0.00000001)then
            !    write (*,'(i5,F12.8)') a, o2%p%p(a)
            !  endif
            !end do
            !DEBUG DEBUG DEBUG

            !DEBUG DEBUG DEBUG
            !print *, "ON OUTPUT"
            !call print_norm(omega1(use_i),"omega1(use_i):",print_=.true.)
            !print *,"omega1(use_i):",tensor_norm(omega1(use_i))
            !call print_norm(o2,"o2:",print_=.true.)
            !print *,"o2:",tensor_norm(o2)
            !DEBUG

            call tensor_free(tl2)
            call tensor_cp_data(o2,omega2(use_i),order=[1,3,2,4],force_sync=.true.)
            !call tensor_cp_data(o2,omega2(use_i),order=[1,3,2,4])
            call tensor_free(o2)
            !DEBUG
            print *,"omega2 after copy back",tensor_norm(omega2(use_i))
            !DEBUG

            !print *,"The multipliers integral direct scheme is not implemented yet! Quitting..."
            !stop 0
         endif

      case default
         call lsquit("ERROR(ccsolver_get_residual): job not implemented for CC2, CCSD or CCSD(T)",-1)
      end select

   case( MODEL_RICC2 )

      select case(JOB)
      case(SOLVE_AMPLITUDES)
         call get_ricc2_residual(nb,no,nv,eocc,evir,omega1(use_i)%p%p,t1(use_i)%p%p, &
            & co%p%p,cv%p%p,xv%p%p,yo%p%p,MyLsItem,ec)

      case(SOLVE_GS_MULTIPLIERS)
         ! here m1 are the optimized singles amplitudes while t1 are the multipliers
         call get_ricc2_left_transfo(nb,no,nv,eocc,evir,omega1(use_i)%p%p,m1%p%p, &
            & t1(use_i)%p%p,co%p%p,cv%p%p,xv%p%p,yo%p%p,0.0_realk,mylsitem,t1fock%p%p)

      case(SOLVE_EX_MULTIPLIERS)
         ! need minus the excitation energy
         exc = -excit

         ! here m1 are the optimized singles amplitudes while t1 are the multipliers
         call get_ricc2_left_transfo(nb,no,nv,eocc,evir,omega1(use_i)%p%p,m1%p%p, &
            & t1(use_i)%p%p,co%p%p,cv%p%p,xv%p%p,yo%p%p,exc,mylsitem,t1fock%p%p)

         ! add excit*M1 to the residual (the RHS is added later)
         call tensor_add(omega1(use_i),excit,t1(use_i))

      case(SOLVE_EX_AMPLITUDES)

         ! get linear transformed vector
         ! here m1 are the optimized singles amplitudes while t1 are the trial vectors
         if (DECInfo%ccresp%LHTR) then
            call get_ricc2_left_transfo(nb,no,nv,eocc,evir,omega1(use_i)%p%p,m1%p%p, &
               & t1(use_i)%p%p,co%p%p,cv%p%p,xv%p%p,yo%p%p,excit,mylsitem,t1fock%p%p)
         else
            call get_ricc2_right_transfo(nb,no,nv,eocc,evir,omega1(use_i)%p%p,m1%p%p, &
               & t1(use_i)%p%p,co%p%p,cv%p%p,xv%p%p,yo%p%p,excit,mylsitem,t1fock%p%p)
         end if

         ! update excitation energy
         sc = tensor_norm(t1(use_i))
         excit = tensor_ddot(omega1(use_i),t1(use_i))/(sc*sc)

         ! get residual = sigma - excit * b
         exc = -excit
         call tensor_add(omega1(use_i),exc,t1(use_i))

      case default
         call lsquit("ERROR(ccsolver_get_residual): job not implemented for RICC2",DECinfo%output)
      end select

   case( MODEL_CCS )

      select case(JOB)
      case(SOLVE_GS_MULTIPLIERS)
         call lsquit("CCS ground states multipliers are zero, don't call this",DECinfo%output)

      case(SOLVE_EX_MULTIPLIERS)
         ! here t1 are the transition moments multipliers
         call get_ccs_transfo(nb,no,nv,eocc,evir,omega1(use_i)%p%p,t1(use_i)%p%p,co%p%p,cv%p%p,mylsitem)

         ! add excit*M1 to the residual (the RHS is added later)
         call tensor_add(omega1(use_i),excit,t1(use_i))

      case default
         call lsquit("ERROR(ccsolver_get_residual): job not implemented for CCS",DECinfo%output)
      end select

   case( MODEL_CPSD2 )

      select case(JOB)
      case(SOLVE_EX_AMPLITUDES)
         ! linear transformation Jacobian * singles
         call get_ccs_transfo(nb,no,nv,eocc,evir,omega1(use_i)%p%p,t1(use_i)%p%p,co%p%p,cv%p%p,mylsitem)

         ! get residual = Jacobian * singles - excit * singles
         exc = -excit
         call tensor_add(omega1(use_i),exc,t1(use_i))
      case default
         call lsquit("ERROR(ccsolver_get_residual): job not implemented for CPSD2",DECinfo%output)
      end select

   case( MODEL_CPSD3 )

      select case(JOB)
      case(SOLVE_AMPLITUDES)
         ! linear transformation Jacobian * singles
         call get_ccs_transfo(nb,no,nv,eocc,evir,omega1(use_i)%p%p,t1(use_i)%p%p,co%p%p,cv%p%p,mylsitem)
         ec = 0.0_realk ! zero correlation energy

      case default
         call lsquit("ERROR(ccsolver_get_residual): job not implemented for CPSD3",DECinfo%output)
      end select

   case( MODEL_RPA,MODEL_SOSEX )

      call RPA_residual_par(omega2(use_i),t2(use_i),iajb,ppfock_prec,qqfock_prec,no,nv,local)
      ! subtract the pure, non-t1 transformed gaibj integral here, since it is  added in the solver again
      call tensor_add(omega2(use_i),-1.0E0_realk,iajb,order=[3,1,4,2])

   case default

      call lsquit("ERROR(ccsolver_par):wrong choice of ccmodel",DECinfo%output)

   end select SelectCoupledClusterModel

end subroutine ccsolver_get_residual

subroutine ccsolver_calculate_crop_matrix(B,nSS,omega2,omega1,ppfock_prec,qqfock_prec,ccmodel,local,prec)
   implicit none
   real(realk), intent(out) :: B(nSS,nSS)
   integer, intent(in)      :: nSS
   type(tensor), intent(inout) :: omega2(:),omega1(:)
   type(tensor), intent(inout) :: ppfock_prec,qqfock_prec
   integer, intent(in)         :: ccmodel
   logical, intent(in)         :: local, prec
   !internal
   type(tensor) :: omega2_prec,omega1_prec
   integer :: i,j
   logical :: bg

   bg = mem_is_background_buf_init()

   ! calculate crop/diis matrix
   B=0.0E0_realk

   ! MODIFY FOR NEW MODEL
   ! If you implement a new model, please insert call to your own residual routine here!
   SelectCoupledClusterModel : select case( CCmodel )
   case( MODEL_RPA, MODEL_MP2,MODEL_SOSEX ) 

      do i=1,nSS
         do j=1,i
            ! just doubles
            if( prec ) then
               call precondition_doubles(omega2_prec,omega2(j),ppfock_prec,qqfock_prec,local,'vvoo',bg=bg)
               B(i,j) = tensor_ddot( omega2(i), omega2_prec )
               call tensor_free( omega2_prec )
            else
               B(i,j) = tensor_ddot( omega2(i), omega2(j) )
            end if
            B(j,i) = B(i,j)
         end do
      end do
   case( MODEL_RIMP2,MODEL_LSTHCRIMP2,MODEL_LAOMP2,MODEL_SOSRIMP2 ) 
      call lsquit('RIMP2 not implemented in ccsolver_calculate_crop_matrix',-1)
   case( MODEL_CC2, MODEL_CCSD ) 

      do i=1,nSS
         do j=1,i
            if( prec ) then
               omega1_prec = precondition_singles( omega1(j), ppfock_prec, qqfock_prec )
               call precondition_doubles(omega2_prec, omega2(j), ppfock_prec, qqfock_prec, local, 'vvoo', bg=bg )
               B(i,j) =          tensor_ddot( omega1(i), omega1_prec ) 
               B(i,j) = B(i,j) + tensor_ddot( omega2(i), omega2_prec )

               call tensor_free( omega1_prec )
               call tensor_free( omega2_prec )
            else
               B(i,j) =          tensor_ddot( omega1(i), omega1(j) ) 
               B(i,j) = B(i,j) + tensor_ddot( omega2(i), omega2(j) )
            end if
            B(j,i) = B(i,j)
         end do
      end do

   case( MODEL_RICC2, MODEL_CCS, MODEL_CPSD2, MODEL_CPSD3 ) 

      do i=1,nSS
         do j=1,i
            if( prec ) then
               omega1_prec = precondition_singles( omega1(j), ppfock_prec, qqfock_prec )
               B(i,j) = tensor_ddot( omega1(i), omega1_prec ) 
               call tensor_free( omega1_prec )
            else
               B(i,j) = tensor_ddot( omega1(i), omega1(j) ) 
            end if
            B(j,i) = B(i,j)
         end do
      end do

   case default
      call lsquit("ERROR(ccsolver_calculate_crop_matrix): ccmodel not known",-1)
   end select SelectCoupledClusterModel

end subroutine ccsolver_calculate_crop_matrix

subroutine ccsolver_get_special(ccmodel,mylsitem,no,nv,nb,use_pnos,mo_ccsd,Co,Cv,&
      &pgmo_diag,pgmo_up,MOinfo,nspaces,pno_cv,pno_S,m4,frag)
   implicit none
   integer, intent(in) :: ccmodel, no,nv,nb
   type(lsitem), intent(inout) :: mylsitem
   integer, intent(out) :: nspaces
   logical, intent(in) :: use_pnos
   logical, intent(out) :: mo_ccsd
   type(tensor), intent(inout) :: Co, Cv, pgmo_up, pgmo_diag
   type(MObatchInfo),intent(inout) :: MOinfo
   type(PNOSpaceInfo), intent(inout), pointer :: pno_cv(:), pno_S(:)
   type(tensor), optional, intent(inout) :: m4
   type(decfrag), optional :: frag
   type(tensor) :: tmp
   logical :: fragment_job
   real(realk) :: time_mo_ints, time_pno_setup

   fragment_job = present(frag)


   mo_ccsd = DECinfo%MO_CCSD

   if (DECinfo%force_scheme) then
      if (DECinfo%en_mem<5) then
         mo_ccsd            = .false.
         if (DECinfo%MO_CCSD) call lsquit('ERROR(CCSD): Inconsistent input, CCSD schemes &
            & < 5 require the AO based algorithm. (Remove MO_CCSD keyword)', DECinfo%output)
      else if (DECinfo%en_mem>=5) then 
         DECinfo%MO_CCSD    = .true.
         mo_ccsd            = .true.
      end if
   end if


   !============================================================================!
   !                          MO-CCSD initialization                            !
   !____________________________________________________________________________!
   ! Check if there is enough memory to performed an MO-CCSD calculation.
   !   YES: get full set of t1 free gmo and pack them
   !   NO:  returns mo_ccsd == .false. and switch to standard CCSD.
   if (mo_ccsd.and.(.not.ccmodel==MODEL_RPA).and.(.not.ccmodel==MODEL_MP2) &
     & .and. (.not.ccmodel==MODEL_SOSEX)) then
      if(DECinfo%PL>1)call time_start_phase( PHASE_work, twall = time_mo_ints ) 

      call get_t1_free_gmo(mo_ccsd,mylsitem,Co%p%p,Cv%p%p,pgmo_diag,pgmo_up, &
         & nb,no,nv,MOinfo)

      if(DECinfo%PL>1)call time_start_phase( PHASE_work, ttot = time_mo_ints,&
         &labelttot = 'CCSOL: INIT MO INTS   :', output = DECinfo%output )

   end if

   nspaces = 0
   set_pno_info:if(use_pnos)then

      if(DECinfo%PL>1)call time_start_phase( PHASE_work, twall = time_pno_setup ) 

      !FIXME: do the PNO construction in MPI parallel
      call tensor_init(tmp,[nv,no,nv,no])
      call tensor_cp_data(m4,tmp)

      !GET THE PNO TRANSFORMATION MATRICES
      if(fragment_job)then

         !COUNT PAIRS OUTSIDE EOS
         nspaces = ( no - frag%noccEOS ) * ( no - frag%noccEOS + 1) / 2 &
            !COUNT PAIRS WITH 1 IDX IN EOS          !EOS
         &+ frag%noccEOS * ( no - frag%noccEOS ) + 1

         frag%nspaces = nspaces

         call mem_alloc( frag%CLocPNO, nspaces )
         call get_pno_trafo_matrices(no,nv,nb,tmp%p%p,frag%CLocPNO,frag%nspaces,f=frag)
         pno_cv => frag%CLocPNO

      else
         !ALL PAIRS
         nspaces = no * ( no + 1 ) / 2
         call mem_alloc( pno_cv, nspaces )
         call get_pno_trafo_matrices(no,nv,nb,tmp%p%p,pno_cv,nspaces,f=frag)

      endif

      call tensor_free(tmp)

      !GET THE OVERLAP BETWEEN THE PNO SPACES
      call mem_alloc( pno_S , nspaces * (nspaces - 1)/2 )   
      !Get all the overlap matrices necessary
      call get_pno_overlap_matrices(no,nv,pno_cv,pno_S,nspaces,.true.)

      if(DECinfo%PL>1)call time_start_phase( PHASE_work, ttot = time_pno_setup,&
         &labelttot = 'CCSOL: PNO SPACE SETUP:', output = DECinfo%output )
   endif set_pno_info

end subroutine ccsolver_get_special

subroutine ccsolver_free_special(pgmo_up,pgmo_diag,MOinfo,restart,mo_ccsd,pno_cv,pno_S,nspaces,use_pnos,frag)
   implicit none
   type(tensor), intent(inout) :: pgmo_up,pgmo_diag
   type(MObatchInfo),intent(inout) :: MOinfo
   type(PNOSpaceInfo), intent(inout), pointer :: pno_cv(:), pno_S(:)
   logical, intent(in) :: restart, mo_ccsd, use_pnos
   integer, intent(in) :: nspaces
   type(decfrag), optional :: frag
   integer :: i,j,cc
   logical :: fragment_job

   fragment_job = present(frag)

   ! free memory from MO-based CCSD
   if(.not. restart)then
      if (mo_ccsd) then
!#ifdef VAR_PGI
         if (tensor_get_dims_idx(pgmo_diag,2)>1) call tensor_free(pgmo_up)
!#else
!         if (pgmo_diag%get_dims_idx(2)>1) call tensor_free(pgmo_up)
!#endif
         call tensor_free(pgmo_diag)
         call mem_dealloc(MOinfo%dimInd1)
         call mem_dealloc(MOinfo%dimInd2)
         call mem_dealloc(MOinfo%StartInd1)
         call mem_dealloc(MOinfo%StartInd2)
         call mem_dealloc(MOinfo%dimTot)
         call mem_dealloc(MOinfo%tileInd)
      end if
   endif

   !Free PNO information
   if(use_pnos)then

      if(.not.fragment_job)then

         do i = 1, nspaces

            if( pno_cv(i)%allocd )then
               call free_PNOSpaceInfo(pno_cv(i))
            endif

            do j = 1, i - 1
               cc = (j - i + 1) + i*(i-1)/2
               if( pno_S(cc)%allocd )  call free_PNOSpaceInfo( pno_S(cc) )
            enddo
         enddo

         call mem_dealloc( pno_cv )

      else

         do i = 1, nspaces

            if( frag%CLocPNO(i)%allocd )then
               call free_PNOSpaceInfo( frag%CLocPNO(i) )
            endif

            do j = 1, i - 1
               cc = (j - i + 1) + i*(i-1)/2
               if( pno_S(cc)%allocd )  call free_PNOSpaceInfo( pno_S(cc) )
            enddo
         enddo

         call mem_dealloc( frag%CLocPNO )
         pno_cv => null()

      endif

      call mem_dealloc( pno_S )

   endif


   if( .not. fragment_job .and. DECinfo%PL>2 )then
      call tensor_print_mem_info(DECinfo%output,.true.,.false.)
   endif
end subroutine ccsolver_free_special

!> \brief should be a general subroutine to get the guess amplitudes when
! starting up a CCSD or CC2 calculation and checks for files which contain
! amplitudes of a previous calculation.
! Input:
!       ccmodel    - the model specifier (CC2, CCSD ...)
!       job        - the job specifier (amplitudes or multipliers)
!       prec       - do we use preconditioning
!       oof        - occupied-occupied Fock block
!       vvf        - virtual-virtual Fock block
!       RHS        - singles RHS for the equations to solve (parameter independent part)
!       mylsitem   - integral info for generating the starting guess
! Output:
!       t1         - starting guess or restart amplitudes
!       norm       - untouched for a starting guess or the residual norm of the iteration of restart
!       energy     - untouched for a starting guess or the energy of the iteration of restart
!       restart    - if a restart has been requested, did we actually use restart amplitudes (or is it starting guess)
!       iter_start - the iteration of the restart
!
!> \author Patrick Ettenhuber 
!> \date January 2016
subroutine get_guess_vectors_singles(ccmodel,job,prec,Uo,Uv,oof,vvf,RHS,t1, &
      & norm,energy,restart,iter_start,mylsitem)

   implicit none
   !> coupled cluster model
   integer, intent(in) :: ccmodel
   !> JOB done by the solver
   integer, intent(in) :: JOB
   !>  Use preconditioner
   logical, intent(in) :: prec
   !> unitary transformation matrices - indices: (local,pseudo-canonical)
   type(tensor), intent(in) :: Uo,Uv
   !> MO fock matrix
   type(tensor), intent(inout) :: oof,vvf,RHS
   !> Guess doubles amplitudes on output
   type(tensor), intent(inout) :: t1
   !> norm of read amplitudes
   real(realk), intent(inout) :: norm
   !> energy corresponding to read amplitudes
   real(realk), intent(inout) :: energy
   !> restart from amplitudes
   logical,intent(out) :: restart
   !> index of restart iteration
   integer, intent(out) :: iter_start
   !> integral info
   type(lsitem), intent(inout) :: mylsitem

   !> local variables
   integer      :: i, a
   integer      :: cc_i1, cc_i2, errc, job_id
   real(realk)  :: cc_n1, cc_e1, cc_n2, cc_e2, factor
   character(4) :: lab
   logical      :: fn_exists, get_multipliers, tf_e, t1_e, t2_e

   select case(job)
   case(SOLVE_AMPLITUDES,SOLVE_AMPLITUDES_PNO)
      job_id = 1
      get_multipliers = .false.
   case(SOLVE_GS_MULTIPLIERS)
      job_id = 2
      get_multipliers = .true.
   case(SOLVE_EX_MULTIPLIERS)
      job_id = 3
      get_multipliers = .true.
   case(SOLVE_EX_AMPLITUDES)
      job_id = 4
      get_multipliers = .true.
   end select

   call check_restart_files(1,job_id,iter_start,norm,energy,lab,restart)
         
   if( restart )then
      errc = tensor_read(t1,label=lab)
      ! Transform to the basis used in the solver
      !call tensor_transform_basis([Uo,Uv],2, [t1], [[2,1]], [[1,1]], 2, 1,bg=mem_is_background_buf_init())
      call ccsolver_trafo_basis2(Uo,Uv,t1,.true.)
   else
      !This was an attempt to start with something else than 0 for CCSD, but
      !it does not seem worth it, even if the start is the amplitudes of the
      !second iteration
      call tensor_cp_data(RHS,t1)
      call tensor_scale(t1,-1.0E0_realk)

      ! TODO: write a tensor routine for this 
      if(prec)then
         do i=1,tensor_get_dims_idx(t1,2) 
            do a=1,tensor_get_dims_idx(t1,1)
               
               call tensor_upd_elm(t1,[a,i], tensor_get_elm(oof,[i,i]) - tensor_get_elm(vvf,[a,a]), op="/" ) 

            end do
         end do
      endif

   endif

end subroutine get_guess_vectors_singles

!> \brief check the restart files for which files are available and which are
!the ones required for a restart.
! 
! Input:
!       param_id   - the model specifier (CC2, CCSD ...)
!       job_id     - the job   specifier ( Amplitudes, multipliers ... )
! Output:
!       lab        - the label of the file to read
!       norm       - untouched for a starting guess or the residual norm of the iteration of restart
!       energy     - untouched for a starting guess or the energy of the iteration of restart
!       restart    - if a restart has been requested, did we actually use restart amplitudes (or is it starting guess)
!       iter_start - the iteration of the restart
!
!> \author Patrick Ettenhuber 
!> \date February 2016
subroutine check_restart_files(param_id,job_id,iter_start,norm,energy,lab,restart)
   implicit none
   integer,      intent(in)    :: param_id,job_id
   integer,      intent(out)   :: iter_start
   real(realk),  intent(inout) :: norm, energy
   character(4), intent(out)   :: lab
   logical,      intent(out)   :: restart

   !> local variables
   integer      :: i, a
   integer      :: cc_i1, cc_i2, errc
   real(realk)  :: cc_n1, cc_e1, cc_n2, cc_e2
   logical      :: fn_exists, tf_e, t1_e, t2_e
   iter_start = 0
   lab        = "    "
   DECrestart: if(DECinfo%DECrestart)then

      restart = .true.
      inquire(file=cc_fn, exist=fn_exists, iostat=errc)

      if( fn_exists ) then

         !check for converged and if the file exists
         errc = get_ccrestart_info(cc_F_lab(3,param_id,job_id),cc_i1,cc_n1,cc_e1)
         inquire(file=cc_F_lab(3,param_id,job_id)//".tns", exist=tf_e, iostat=errc)

         if( cc_i1 /= 0 .and. tf_e ) then

            lab        = cc_F_lab(3,param_id,job_id)
            iter_start = cc_i1
            norm       = cc_n1
            energy     = cc_e1

         else
            ! check the alternately saved amplitudes and use the ones with the
            ! higher iteration number
            errc = get_ccrestart_info(cc_F_lab(1,param_id,job_id),cc_i1,cc_n1,cc_e1)
            errc = get_ccrestart_info(cc_F_lab(2,param_id,job_id),cc_i2,cc_n2,cc_e2)

            inquire(file=cc_F_lab(1,param_id,job_id)//".tns", exist=t1_e, iostat=errc)
            inquire(file=cc_F_lab(2,param_id,job_id)//".tns", exist=t2_e, iostat=errc)

            if (cc_i1 == 0 .and.  cc_i2==0 .or. .not. (t1_e .and. t2_e) )then
               restart = .false.
            else if (cc_i1 > cc_i2 .and. t1_e )then
               lab        = cc_F_lab(1,param_id,job_id)
               iter_start = cc_i1
               norm       = cc_n1
               energy     = cc_e1
            else if (cc_i1 < cc_i2 .and. t2_e )then
               lab        = cc_F_lab(2,param_id,job_id)
               iter_start = cc_i2
               norm       = cc_n2
               energy     = cc_e2
            else
               call lsquit("ERROR(check_restart_files): this is not supposed to happen",DECinfo%output)
            endif
         endif

      else

         restart = .false.

      endif

   else

      restart = .false.

   endif DECrestart
end subroutine check_restart_files


!> \brief The current start vectors will generate (or read) a start vetor for
! the specified model and job (amplitudes or multipliers)
! 
! Input:
!       ccmodel    - the model specifier (CC2, CCSD ...)
!       job        - the job specifier (amplitudes or multipliers)
!       prec       - do we use preconditioning
!       oof        - occupied-occupied Fock block
!       vvf        - virtual-virtual Fock block
!       RHS        - right hand side (parameter independent parts) of the equation to solve
!       mylsitem   - integral info for generating the starting guess
! Output:
!       t2         - starting guess or restart amplitudes
!       norm       - untouched for a starting guess or the residual norm of the iteration of restart
!       energy     - untouched for a starting guess or the energy of the iteration of restart
!       restart    - if a restart has been requested, did we actually use restart amplitudes (or is it starting guess)
!       iter_start - the iteration of the restart
!
!> \author Patrick Ettenhuber 
!> \date January 2016
subroutine get_guess_vectors_doubles(ccmodel,JOB,prec,Uo,Uv,oof,vvf,RHS,t2, &
      & norm,energy,restart,iter_start,local,mylsitem)

   implicit none
   !> coupled cluster model
   integer, intent(in) :: ccmodel
   !> JOB done by the solver
   integer, intent(in) :: JOB
   !>  Use preconditioner
   logical, intent(in) :: prec
   !> unitary transformation matrices - indices: (local,pseudo-canonical)
   type(tensor), intent(in) :: Uo,Uv
   !> MO fock matrix
   type(tensor), intent(inout) :: oof,vvf
   !> Guess doubles amplitudes on output
   type(tensor), intent(inout) :: t2
   !> RHS
   type(tensor), intent(inout) :: RHS
   !> norm of read amplitudes
   real(realk), intent(inout) :: norm
   !> energy corresponding to read amplitudes
   real(realk), intent(inout) :: energy
   !> restart from amplitudes
   logical,intent(out) :: restart
   !> index of restart iteration
   integer, intent(out) :: iter_start
   !> keep large quantities locally
   logical, intent(in) :: local
   !> integral info
   type(lsitem), intent(inout) :: mylsitem

   !> local variables
   integer      :: cc_i1, cc_i2, errc, job_id
   real(realk)  :: cc_n1, cc_e1, cc_n2, cc_e2
   character(4) :: lab
   logical      :: fn_exists

   select case(job)
   case(SOLVE_AMPLITUDES,SOLVE_AMPLITUDES_PNO)
      job_id = 1
   case(SOLVE_GS_MULTIPLIERS)
      job_id = 2
   case(SOLVE_EX_MULTIPLIERS)
      job_id = 3
   case(SOLVE_EX_AMPLITUDES)
      job_id = 4
   end select

   call check_restart_files(2,job_id,iter_start,norm,energy,lab,restart)

   if( restart )then
      errc = tensor_read(t2,label=lab)
      ! Transform to the basis used in the solver
      call ccsolver_trafo_basis2(Uo,Uv,t2,.true.)
   else
      call tensor_cp_data( RHS, t2)
      call tensor_scale(t2,-1.0E0_realk)
      if(prec) call get_starting_guess( t2, oof, vvf, local )
   endif

end subroutine get_guess_vectors_doubles


!> \brief Subroutine to save cc restart information for general amplitudes, it
! performs an transformation to the original basis before storing the tensor and
! then transforms it back if the amplitudes are stored as vvv...ooo... 
! Input:
!      sdt : one of the parameters defined at the top of the module, referencing
!            a part of the cc_F_lab array where the file names are stored for
!            the parameters and model
!      iter: the current iteration number
!      res_norm: the current residual norm
!      energy:   the current energy
!      Uo: transformation matrix from the input basis to the solver basis occ
!      Uv: transformation matrix from the input basis to the solver basis virt
!      T: the amplitudes (or other parameters of your choice) ordered with the
!         virtual dimensions first then the occupied dimensions
!      final_ : do we save the final amplitudes -> different file name in
!               cc_F_lab
!      job: which kind of job? - different file name in cc_F_lab
!
!> \author Patrick Ettenhuber
!> \date January 2016
subroutine save_current_guess(sdt,iter,res_norm,energy,Uo,Uv,T,final_,job)

   implicit none
   !> iteration number
   integer,intent(in) :: sdt,iter, job
   !> write the corresponding residual norm into the file
   real(realk), intent(in)    :: res_norm,energy
   !> singles guess amplitudes for the next iteration
   type(tensor), intent(in)    :: Uo, Uv
   type(tensor), intent(inout) :: T

   logical, intent(in) :: final_
   character(4) :: lab
   integer :: job_id

   ! Transform to the original basis
   call ccsolver_trafo_basis2(Uo,Uv,T,.false.)

   select case(job)
   case(SOLVE_AMPLITUDES,SOLVE_AMPLITUDES_PNO)
      job_id = 1
   case(SOLVE_GS_MULTIPLIERS)
      job_id = 2
   case(SOLVE_EX_MULTIPLIERS)
      job_id = 3
   case(SOLVE_EX_AMPLITUDES)
      job_id = 4
   end select

   ! save
   if( final_) then
      lab = trim(cc_F_lab(3,sdt,job_id))
   else
      lab = trim(cc_F_lab(mod(iter,2)+1,sdt,job_id))
   endif
   call cc_save_guess_kernel(lab,iter,res_norm,energy,T)

   ! Transform to the basis used in the solver
   call ccsolver_trafo_basis2(Uo,Uv,T,.true.)

end subroutine save_current_guess


!> \brief Subroutine to save cc restart information for a general tensor, it
! should be made sure that the tensor is saved in the correct basis before
! calling this subroutine. (label,iter,res_norm and energy will be saved in
! cc_fn = "cc_nfo.restart" and the tensor will be named "lab".tns
!
! input : lab  - label correspding to one of the labels defined in cc_F_lab to 
!                identify the correct tensor (singles, doubles, even iteration 
!                uneven, or final amplitudes)
!         iter - the current iteration number
!         res_norm - the current residual norm
!         energy - the current energy
!         T - the tensor to store the information for
!
!> \author Patrick Ettenhuber
!> \date January 2016
subroutine cc_save_guess_kernel(lab,iter,res_norm,energy,T)

   implicit none
   !> iteration number
   character(4), intent(in)    :: lab
   integer,intent(in)          :: iter
   !> write the corresponding residual norm into the file
   real(realk), intent(in)     :: res_norm,energy
   !> singles guess amplitudes for the next iteration
   type(tensor), intent(inout) :: T

   !> local variables
   integer :: fu, err
   logical :: good
   character(tensor_MSG_LEN) :: msg
#ifdef SYS_AIX
   character(13) :: fnF, fn
   fn = lab//'.writing\0'; fnF=lab//'.restart\0'
#else
   character(12) :: fnF, fn
   fn = lab//'.writing';   fnF=lab//'.restart'
#endif

   ! Write tensor
   good = ( 0 == tensor_write(T,label=lab) )

   ! update cc info
   good = good .and. ( 0 == update_ccrestart_info(lab,iter,res_norm,energy) )

   if(.not.good) call lsquit("ERROR(cc_save_guess_kernel): saving not successful",DECinfo%output)

   call rename(fn,fnF)

end subroutine cc_save_guess_kernel

!> \brief Subroutine to save the cc restart information iter, norm, and energy
! for a given label
!
! input : label - label correspding to one of the labels defined in cc_F_lab to 
!                 identify the correct tensor (singles, doubles, even iteration 
!                 uneven, or final amplitudes)
!         iter - the current iteration number
!         norm - the current residual norm
!         e    - the current energy
!
!> \author Patrick Ettenhuber
!> \date January 2016
function update_ccrestart_info(label,iter,norm,e) result(errc)
   implicit none
   ! label to update
   character(4)  :: label
   !> iteration number
   integer,intent(in) :: iter
   !> write the corresponding residual norm into the file
   real(realk), intent(in)    :: norm,e
   integer :: errc

   ! indexing
   integer :: i, j, k, i_upd, j_upd, k_upd
   logical :: fn_existed, found_label

   ! intermediate storage for the info
   integer,     dimension(size(cc_F_lab,dim=1),size(cc_F_lab,dim=2),size(cc_F_lab,dim=3)) :: cc_i 
   real(realk), dimension(size(cc_F_lab,dim=1),size(cc_F_lab,dim=2),size(cc_F_lab,dim=3)) :: cc_n, cc_e
   character(4)       :: lab
   integer(kind=long) :: it

   inquire(file=cc_fn, exist=fn_existed, iostat=errc)
   if( errc /= 0 ) call lsquit("ERROR(update_ccrestart_info): inquire failed",decinfo%output)

   found_label=.false.
   ! Initialize the info and identify the label, then delete the old file
   cc_i = 0
   cc_n = 0.0E0_realk
   cc_e = 0.0E0_realk

   if( fn_existed )then

      ! Read the existing info and identify the label, then delete the old file,
      ! also find the label

      open(unit=cc_fu,file=cc_fn,access="stream",status='old',form='unformatted',action="read",iostat=errc)
      if( errc /= 0 ) call lsquit("ERROR(update_ccrestart_info): open 1 failed",decinfo%output)


      do k = 1, size(cc_F_lab,dim=3)
         do j = 1, size(cc_F_lab,dim=2)
            do i = 1, size(cc_F_lab,dim=1)

               ! Read information from file
               read(unit=cc_fu,iostat=errc) lab,it,cc_n(i,j,k),cc_e(i,j,k)
               cc_i(i,j,k) = it

               ! check for errors
               if( errc /= 0 )              call lsquit("ERROR(update_ccrestart_info): reading failed",decinfo%output)
               if( lab /= cc_F_lab(i,j,k) ) call lsquit("ERROR(update_ccrestart_info): file damaged",decinfo%output)

               ! get label indices
               if( lab  == label )then
                  i_upd = i
                  j_upd = j
                  k_upd = k
                  found_label=.true.
               endif

            enddo
         enddo
      enddo

      ! Delete the old file
      close(unit=cc_fu,status="delete",iostat=errc)
      if( errc /= 0 ) call lsquit("ERROR(update_ccrestart_info): delete failed",decinfo%output)

   else

      ! Find the label
      outer_loop: do k = 1, size(cc_F_lab,dim=3)
         do j = 1, size(cc_F_lab,dim=2)
            do i = 1, size(cc_F_lab,dim=1)

               if(cc_F_lab(i,j,k) == label)then
                  i_upd = i
                  j_upd = j
                  k_upd = k
                  found_label=.true.
                  exit outer_loop
               endif

            enddo
         enddo
      enddo outer_loop

   endif


   if(found_label)then
      ! Update info for this one
      cc_i(i_upd,j_upd,k_upd) = iter
      cc_n(i_upd,j_upd,k_upd) = norm
      cc_e(i_upd,j_upd,k_upd) = e
   else
      call lsquit("ERROR(update_ccrestart_info): label not present in cc_F_lab",decinfo%output)
   endif


   ! Write the new file with the updated info
   open(unit=cc_fu,file=cc_fn,access="stream",status='replace',form='unformatted',action="write",iostat=errc)
   if( errc /= 0 ) call lsquit("ERROR(update_ccrestart_info): open 2 failed",decinfo%output)

   do k = 1, size(cc_F_lab,dim=3)
      do j = 1, size(cc_F_lab,dim=2)
         do i = 1, size(cc_F_lab,dim=1)

            write(unit=cc_fu,iostat=errc) cc_F_lab(i,j,k),int(cc_i(i,j,k),kind=long),cc_n(i,j,k),cc_e(i,j,k)
            if( errc /= 0 ) call lsquit("ERROR(update_ccrestart_info): writing failed",decinfo%output)

         enddo
      enddo
   enddo

   close(unit=cc_fu,status="keep",iostat=errc)
   if( errc /= 0 ) call lsquit("ERROR(update_ccrestart_info): close failed",decinfo%output)

end function update_ccrestart_info

!> \brief Subroutine to read the cc restart information iter, norm, and energy
!
! input : label - label correspding to one of the labels defined in cc_F_lab to 
!                 identify the correct tensor (singles, doubles, even iteration 
!                 uneven, or final amplitudes)
!
! output: iter - the current iteration number
!         norm - the current residual norm
!         e    - the current energy
!
!> \author Patrick Ettenhuber
!> \date January 2016
function get_ccrestart_info(label,iter,norm,e) result(errc)
   implicit none
   ! label to update
   character(4), intent(in) :: label
   !> iteration number
   integer,intent(out) :: iter
   !> write the corresponding residual norm into the file
   real(realk), intent(out)    :: norm,e
   integer :: errc

   ! indexing
   integer :: i, j, k, i_upd, j_upd, k_upd
   logical :: fn_existed, is_open, is_read, lab_found

   ! intermediate storage for the info
   integer,     dimension(size(cc_F_lab,dim=1),size(cc_F_lab,dim=2),size(cc_F_lab,dim=3)) :: cc_i 
   real(realk), dimension(size(cc_F_lab,dim=1),size(cc_F_lab,dim=2),size(cc_F_lab,dim=3)) :: cc_n, cc_e
   character(4)       :: l
   integer(kind=long) :: iter_read
   real(realk)        :: norm_read, e_read
   character(20) :: rd

   inquire(file=cc_fn, exist=fn_existed, opened=is_open, read=rd,iostat=errc)
   if( errc /= 0 )      call lsquit("ERROR(get_ccrestart_info): inquire failed",decinfo%output)
   if(.not.fn_existed ) call lsquit("ERROR(get_ccrestart_info): no restart file found",decinfo%output)
   if(is_open.and.trim(rd)/=trim('YES'))call lsquit("ERROR(get_ccrestart_info): opened but not in read mode",decinfo%output)

   if( is_open )then
      rewind(unit=cc_fu,iostat=errc)
      if( errc /= 0 ) call lsquit("ERROR(get_ccrestart_info): rewind failed",decinfo%output)
   else
      open(unit=cc_fu,file=cc_fn,access="stream",status='old',form='unformatted',action="read",iostat=errc)
      if( errc /= 0 ) call lsquit("ERROR(get_ccrestart_info): open failed",decinfo%output)
   endif

   lab_found = .false.
   outer_dim:  do k = 1, size(cc_F_lab,dim=3)
      do j = 1, size(cc_F_lab,dim=2)
         do i = 1, size(cc_F_lab,dim=1)

            read(cc_fu,iostat=errc) l, iter_read, norm_read, e_read
            if( errc /= 0 ) call lsquit("ERROR(get_ccrestart_info): reading failed",decinfo%output)

            if( l  == label )then
               i_upd = i
               j_upd = j
               k_upd = k

               iter = iter_read
               norm = norm_read
               e    = e_read

               lab_found = .true.

               exit outer_dim
            endif

         enddo
      enddo
   enddo outer_dim

   if(.not. lab_found )then
      call lsquit("ERROR(get_ccrestart_info): label not found",decinfo%output)
   endif

   if(.not. is_open )then
      close(unit=cc_fu,status="keep",iostat=errc)
      if( errc /= 0 ) call lsquit("ERROR(get_ccrestart_info): close failed",decinfo%output)
   endif
end function get_ccrestart_info


end module ccdriver
