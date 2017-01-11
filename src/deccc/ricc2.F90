!> @file
!> CCS and RI-CC2 main routines
!
! - Ground state residual
! - Right and left linear transformations
! - Right-hand-side for ground state and transition multipliers
! - Transition moments from one-particle density matrices
!
!> \author Pablo Baudin

module ricc2_module

   ! Types
   use precision
   use typedeftype
   use dec_typedef_module
   use tensor_type_def_module
   use lsparameters
   use screen_mod
   use fundamental
   use TYPEDEF

#ifdef VAR_MPI
   use infpar_module
   use lsmpi_Bcast
   use lsmpi_Buffer 
   use lsmpi_Param
   use lsmpi_op
   use lsmpi_ReductionMod
#endif

   ! routines
   use ri_util_module
   use memory_handling
   use tensor_interface_module
   use reorder_frontend_module
   use lstiming
   use IntegralInterfaceMOD
   use IntegralInterfaceModuleDF
   use IntegralInterfaceDEC
   use background_buffer_module
   use BuildAOBatch

   ! local to deccc directory
   use dec_fragment_utils
   use cc_tools_module
   use dec_tools_module
   use crop_tools_module
   use ccintegrals
   use full_molecule
   use lofex_tools

   !temp!!!!
  use files
   !temp!!!!

   private

   public :: get_ccs_transfo
   public :: get_ccs_b1_transfo_fock
   public :: get_ricc2_residual
   public :: get_ricc2_right_transfo
   public :: get_ricc2_left_transfo
   public :: get_RHS_ricc2_gs_multipliers
   public :: get_RHS_ricc2_ex_multipliers
   public :: get_ricc2_transition_moments
   public :: get_ccs_transition_moments
   public :: dec_get_ricc2_doubles
   public :: ricc2_normalize_excitation_vectors
   public :: ricc2_nto_and_dens, riCISDp_nto_and_dens,riCISDp_nto_and_dens_from_file

   public :: hack_calc_diplen, hack_calc_dens

contains


!========================= PUBLIC ROUTINES ============================

!> Purpose: Calculate CCS linear transformed vector assuming canonical orbitals
!> Author:  Pablo Baudin
!> Date:    Jul. 2016
subroutine get_ccs_transfo(nb,no,nv,eocc,evir,sigma1,b1,co,cv,lsit)

   implicit none

   !> Number of basis functions
   integer, intent(in) :: nb
   !> Number of occupied orbitals
   integer, intent(in) :: no
   !> Number of virtual orbitals
   integer, intent(in) :: nv
   !> Orbital energies 
   real(realk), intent(in) :: eocc(no), evir(nv)
   !> the linear transformed vector
   real(realk), intent(inout) :: sigma1(nv,no)
   !> the singles trial excitation vector
   real(realk), intent(in) :: b1(nv,no)
   !> canonical MO coefficients 
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   !> Local variables
   !  ---------------
   real(realk), pointer :: w1(:), w2(:)
   integer :: a,i, pl
   ! Timings
   real(realk) :: dtw, ttot
   character(80) :: tlabel

   call time_start_phase(PHASE_INIT,twall=ttot)

   ! print timings?
   pl = DECinfo%PL

   call get_ccs_b1_transfo_fock(nb,no,nv,sigma1,b1,co,cv,lsit,.false.)

   ! Final contribution to transformed vector
   ! ----------------------------------------
   do a=1,nv
      do i=1,no
         sigma1(a,i) = sigma1(a,i) + (evir(a) - eocc(i))*b1(a,i)
      end do
   end do

   if (pl>0) then
      write(tlabel,'(a)') "CCS: Total time in linear transfo"
      call time_start_phase(PHASE_WORK,ttot=ttot,labelttot=tlabel)
   end if

end subroutine get_ccs_transfo


subroutine get_ccs_b1_transfo_fock(nb,no,nv,sigma1,b1,co,cv,lsit,trans)

   implicit none

   !> Number of basis functions
   integer, intent(in) :: nb
   !> Number of occupied orbitals
   integer, intent(in) :: no
   !> Number of virtual orbitals
   integer, intent(in) :: nv
   !> the linear transformed vector
   real(realk), intent(inout) :: sigma1(nv,no)
   !> the singles trial excitation vector
   real(realk), intent(in) :: b1(nv,no)
   !> canonical MO coefficients 
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit
   !> transpose of density matrix
   logical, intent(in) :: trans

   !> Local variables
   real(realk), pointer :: w1(:), w2(:)

   call mem_alloc(w1,nb*nb,"CCS w1")
   call mem_alloc(w2,nb*nb,"CCS w2")

   ! Get b1-transformed AO density matrix
   ! ------------------------------------
   if (trans) then
      ! P[lambda,sigma] = sum_{j,b} Co[lambda,j] b[b,j]^T Cv[sigma,b]^T
      !
      ! w1[lambda,b] <= sum_j Co[lambda,j] b[b,j]^T
      call dgemm('n','t',nb,nv,no,1.0_realk,Co,nb,b1,nv,0.0_realk,w1,nb)
      !
      ! w2[lambda,sigma] <= sum_b w1[lambda,b] Cv[sigma,b]^T
      call dgemm('n','t',nb,nb,nv,1.0_realk,w1,nb,Cv,nb,0.0_realk,w2,nb)
   else
      ! P[lambda,sigma] = sum_{j,b} Cv[lambda,b] b[b,j] Co[sigma,j]^T
      !
      ! w1[lambda,j] <= sum_b Cv[lambda,b] b[b,j]
      call dgemm('n','n',nb,no,nv,1.0_realk,Cv,nb,b1,nv,0.0_realk,w1,nb)
      !
      ! w2[lambda,sigma] <= sum_j w1[lambda,j] Co[sigma,j]^T
      call dgemm('n','t',nb,nb,no,1.0_realk,w1,nb,Co,nb,0.0_realk,w2,nb)
   end if


   ! get AO b1-transformed fock matrix in w1 (w2 contains the density matrix)
   ! ------------------------------------------------------------------------
   call ls_dzero(w1,nb*nb)
   call dec_fock_transformation_fortran_array(nb,w1,w2,lsit,.false.,.false.)
   
   ! Calculate MO b1-transformed Fock matrix
   ! ---------------------------------------
   ! w2[mu,i] <= sum_nu w1[mu,nu] Co[nu,i]
   call dgemm('n','n',nb,no,nb,1.0_realk,w1,nb,Co,nb,0.0_realk,w2,nb)
   !
   ! sigma1[a,i] <= sum_mu Cv[mu,a]^T w2[mu,i]
   call dgemm('t','n',nv,no,nb,1.0_realk,Cv,nb,w2,nb,0.0_realk,sigma1,nv)

   call mem_dealloc(w1)
   call mem_dealloc(w2)

end subroutine get_ccs_b1_transfo_fock


!> \brief  Get RI-CC2 residual based on J. Chem. Phys., 113, 5154, (2000)
!> \author Pablo Baudin
!> \date   Nov. 2015
subroutine get_ricc2_residual(nb,no,nv,eocc,evir,omega1,t1,Co,Cv,xv,yo,lsit,ecorr)

   implicit none

   !> Number of basis functions
   integer, intent(in) :: nb
   !> Number of occupied orbitals
   integer, intent(in) :: no
   !> Number of virtual orbitals
   integer, intent(in) :: nv
   !> Orbital energies
   real(realk), intent(in) :: eocc(no), evir(nv)
   !> the singles residual
   real(realk), intent(inout) :: omega1(nv,no)
   !> the singles amplitudes
   real(realk), intent(inout) :: t1(nv,no)
   !> canonical MO coefficients
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)
   !> transformation matrices for t1-transformed integrals
   real(realk), intent(in) :: xv(nb,nv),yo(nb,no)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   !> doubles contribution to correlation energy
   real(realk), intent(out), optional :: ecorr

   !> Local variables
   !  ---------------
   !> working arrays
   real(realk), pointer :: Boo(:,:,:), Bvo(:,:,:), Bov(:,:,:), Yinter(:,:,:)
   real(realk), pointer :: interQ(:), w1(:), w2(:), t1tmp(:,:), fov(:,:)
   real(realk) :: free_mem
   integer :: i, a, nx, pl
   logical :: dbg
   !> Timings
   real(realk) :: dtw, ttot
   character(80) :: tlabel


   ! Initialization
   ! --------------
   call time_start_phase(PHASE_INIT,twall=ttot)

   dbg = .false.
   nx = lsit%input%molecule%nbastAUX
   pl = DECinfo%PL

   if (pl>0) then
      call get_currently_available_memory(free_mem)
      write(DECinfo%output,*) "INFO: free memory in get_ricc2_residual = ",free_mem," GB"
   end if

   ! t1tmp[i,a] <= t1[a,i] (reordering)
   call mem_alloc(t1tmp,no,nv,'RI-CC2: t1tmp')
   call array_reorder_2d(1.0_realk,t1,nv,no,[2,1],0.0_realk,t1tmp)


   ! Get three center integrals in MO B^Q_pi 
   ! ---------------------------------------
   call get_ricc2_integrals(nx,nb,no,nv,co,yo,cv,xv,Bvo,Bov,lsit,Boo)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2: Get 3-center intergrals"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if


   ! Get t1-transformed MO fock matrix F_ia
   ! --------------------------------------
   call mem_alloc(interQ,nx,'RI-CC2: interQ')
   call mem_alloc(fov,no,nv,'RI-CC2: fov')
   call get_x1trans_mo_fock(nx,nb,no,nv,t1tmp,interQ,Bov,fov)


   ! Get Yinter and omega I contribution
   ! -----------------------------------
   call mem_alloc(Yinter,nx,nv,no,"RI-CC2: Yinter")
   if (DECinfo%do_lofex) then
      ! not interested in energy: call with job=1
      call get_Yinter_and_I_contribution(nx,nb,no,nv,eocc,evir,job=1,vector=omega1, &
         & fov=fov,Bvo=Bvo,Bov=Bov,Yinter=Yinter)
   else
      ! call with job=2 to get correlation energy
      call get_Yinter_and_I_contribution(nx,nb,no,nv,eocc,evir,job=2,ecorr=ecorr, &
         & vector=omega1,t1=t1tmp,fov=fov,Bvo=Bvo,Bov=Bov,Yinter=Yinter)
   end if
   call mem_dealloc(fov)
   call mem_dealloc(Bvo)
   call mem_dealloc(Bov)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2: get_Yinter_and_I_contribution"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
      if (dbg) call print_norm(omega1,int(no*nv,kind=8),"omega1 after I term")
   end if


   ! Get J and G contribution to residual
   ! ------------------------------------
   call get_J_and_G_contributions(nx,nb,no,nv,yo,Cv,xv,Boo,interQ,Yinter,omega1,t1tmp,lsit)
   call mem_dealloc(interQ)
   call mem_dealloc(t1tmp)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2: Gamma-intermediates and JG part"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
      if (dbg) call print_norm(omega1,int(no*nv,kind=8),"omega1 after JG term")
   end if


   ! Get full residual (H contribution)
   ! ----------------------------------
   call mem_alloc(w1,nv*nx*no,"ricc2 resid. w1")
   call mem_alloc(w2,nx*no*no,"ricc2 resid. w2")
   !
   ! w1[~a,Q,k] <= Yinter[Q,~a,k] (reordering)
   call array_reorder_3d(1.0_realk,Yinter,nx,nv,no,[2,1,3],0.0_realk,w1)
   !
   ! w2[Q,k,~i] <= Boo[Q,~i,k] (reordering)
   call array_reorder_3d(1.0_realk,Boo,nx,no,no,[1,3,2],0.0_realk,w2)
   !
   ! Omega1[a;i] <= Omega1[a;i] - w1[~a;Q,k] w2[Q,k,~i]
   call dgemm('n','n',nv,no,nx*no,-1.0_realk,w1,nv,w2,nx*no,1.0_realk,Omega1,nv)

   do a=1,nv
      do i=1,no
         omega1(a,i) = omega1(a,i) + (evir(a) - eocc(i))*t1(a,i)
      end do
   end do


   ! Finalization
   ! ------------
   call mem_dealloc(Yinter)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(Boo)

   if (pl>0) then
      write(tlabel,'(a)') "RI-CC2: Total time in residual"
      call time_start_phase(PHASE_WORK,ttot=ttot,labelttot=tlabel)
   end if

end subroutine get_ricc2_residual


!> \brief  Get RI-CC2 Right hand linear transformed vector.
!> \author Pablo Baudin
!> \date   Nov. 2015
!
! Similar to get_ricc2_residual
! Based on J. Chem. Phys., 113, 5154, (2000)
subroutine get_ricc2_right_transfo(nb,no,nv,eocc,evir,sigma1,t1,b1,co,cv,xv,yo, &
      & excit,lsit,t1fock)

   implicit none

   !> Number of basis functions
   integer, intent(in) :: nb
   !> Number of occupied orbitals
   integer, intent(in) :: no
   !> Number of virtual orbitals
   integer, intent(in) :: nv
   !> Orbital energies
   real(realk), intent(in) :: eocc(no), evir(nv)
   !> the linear transformed vector
   real(realk), intent(inout) :: sigma1(nv,no)
   !> the singles amplitudes
   real(realk), intent(in) :: t1(nv,no)
   !> the singles trial excitation vector
   real(realk), intent(in) :: b1(nv,no)
   !> canonical MO coefficients
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)
   !> transformation matrices for t1-transformed integrals
   real(realk), intent(in) :: xv(nb,nv), yo(nb,no)
   !> trial excitation energy
   real(realk), intent(in) :: excit
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit
   !> AO t1-transformed fock matrix
   real(realk), intent(in) :: t1fock(nb,nb)

   !> Local variables
   !  ---------------
   !> 3-center integral arrays
   real(realk), pointer :: Boo(:,:,:), Bvo(:,:,:), Bov(:,:,:)
   real(realk), pointer :: Bbar1(:,:,:), Bbar2(:,:,:)
   !> working arrays
   real(realk), pointer :: interQ(:), w1(:), w2(:), Yinter(:,:,:)
   !> T1 and B1 transformed MO fock matrix
   real(realk), pointer :: tfov(:,:), bfov(:,:)
   real(realk), pointer :: t1tmp(:,:), b1tmp(:,:)
   !> b1 transformation matrices
   real(realk), pointer :: xbv(:,:), ybo(:,:)
   !> E-intermediates
   real(realk), pointer :: Eab(:,:), Eij(:,:)
   integer :: nx, pl
   !> Timings
   real(realk) :: dtw, ttot
   character(80) :: tlabel


   ! Initialization
   ! --------------
   call time_start_phase(PHASE_INIT,twall=ttot)

   pl = DECinfo%PL
   nx = lsit%input%molecule%nbastAUX

   call mem_alloc(t1tmp,no,nv,'RI-CC2-RX: t1tmp')
   call mem_alloc(b1tmp,no,nv,'RI-CC2-RX: t1tmp')
   call mem_alloc(xbv,nb,nv,'RI-CC2-RX xbv')
   call mem_alloc(ybo,nb,no,'RI-CC2-RX ybo')

   ! t1tmp[i,a] <= t1[a,i] (reordering)
   call array_reorder_2d(1.0_realk,t1,nv,no,[2,1],0.0_realk,t1tmp)

   ! b1tmp[i,a] <= b1[a,i] (reordering)
   call array_reorder_2d(1.0_realk,b1,nv,no,[2,1],0.0_realk,b1tmp)
   
   ! Get b1 transformation matrices
   call get_b1_transformation_matrices_right(nb,no,nv,b1,Co,Cv,xbv,ybo)


   ! Get three center integrals in MO basis 
   ! --------------------------------------
   call get_ricc2_integrals(nx,nb,no,nv,co,yo,cv,xv,Bvo,Bov,lsit,Boo)

   call get_b1_ricc2_integrals_right(nx,nb,no,nv,Bbar1,xbv,yo,Bbar2,xv,ybo,lsit)
   call mem_dealloc(xbv)
   call mem_dealloc(ybo)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-RX: Get 3-center intergrals"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if


   ! Get (t1 and b1)-transformed MO fock matrix F_ia
   ! -----------------------------------------------
   call mem_alloc(interQ,nx,'RI-CC2-RX: interQ')
   call mem_alloc(tfov,no,nv,'RI-CC2-RX tfov')
   call mem_alloc(bfov,no,nv,'RI-CC2-RX bfov')

   call get_x1trans_mo_fock(nx,nb,no,nv,t1tmp,interQ,Bov,tfov)
   call mem_dealloc(t1tmp)

   call get_x1trans_mo_fock(nx,nb,no,nv,b1tmp,interQ,Bov,bfov)


   ! Get sigma I.1 contribution and E-intermediates
   ! ----------------------------------------------
   call ls_dzero(sigma1,nv*no)
   call mem_alloc(Eab,nv,nv,'RI-CC2-RX Eab')
   call mem_alloc(Eij,no,no,'RI-CC2-RX Eij')
   call mem_alloc(Yinter,nx,nv,no,'RI-CC2-RX Yinter')
   ! Only time in this routine where Yinter is used to store t[ai;bj] B[Q;jb]
   call get_Yinter_and_I_contribution(nx,nb,no,nv,eocc,evir,job=1,vector=sigma1, &
      & fov=bfov,Bvo=Bvo,Bov=Bov,Yinter=Yinter)

   call get_E_intermediates(nx,nb,no,nv,t1fock,Cv,Co,xv,yo,Eab,Eij,Yinter,Bov)


   ! Get 0 contribution to linear transformed vector
   ! -----------------------------------------------
   ! sigma1[a;i] <= Eab[a;b] b[b;i]
   call dgemm('n','n',nv,no,nv,1.0_realk,Eab,nv,b1,nv,1.0_realk,sigma1,nv)
   !
   ! sigma1[a;i] <= - b[a;j] Eij[j;i] + sigma1[a;i]
   call dgemm('n','n',nv,no,no,-1.0_realk,b1,nv,Eij,no,1.0_realk,sigma1,nv)
   call mem_dealloc(Eab)
   call mem_dealloc(Eij)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-RX: Sigma 0 contribution"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if


   ! Get Yinter and sigma I.2 contribution
   ! -------------------------------------
   call get_Yinter_and_I_contribution(nx,nb,no,nv,eocc,evir,job=4,excit=excit, &
      & vector=sigma1,fov=tfov,Bvo=Bvo,Bov=Bov,Bbar1_vo=Bbar1, &
      & Bbar2_vo=Bbar2,Yinter=Yinter)
   call mem_dealloc(Bvo)
   call mem_dealloc(Bov)
   call mem_dealloc(Bbar1)
   call mem_dealloc(Bbar2)
   call mem_dealloc(tfov)
   call mem_dealloc(bfov)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-RX: get_Yinter_and_I_contribution"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if


   ! sigma J and G contribution
   ! --------------------------
   call get_J_and_G_contributions(nx,nb,no,nv,yo,Cv,xv,Boo,interQ,Yinter,sigma1,b1tmp,lsit)
   call mem_dealloc(interQ)
   call mem_dealloc(b1tmp)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-RX: Gamma-intermediates and JG part"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if


   ! Get full residual (H contribution)
   ! ----------------------------------
   call mem_alloc(w1,nv*nx*no,"RI-CC2-RX w1")
   call mem_alloc(w2,nx*no*no,"RI-CC2-RX w2")
   ! 
   ! w1[a,Q,k] <= Yinter[Q,a,k] (reordering)
   call array_reorder_3d(1.0_realk,Yinter,nx,nv,no,[2,1,3],0.0_realk,w1)

   ! w2[Q,k,~i] <= Boo[Q,~i,k] (reordering)
   call array_reorder_3d(1.0_realk,Boo,nx,no,no,[1,3,2],0.0_realk,w2)
   !
   ! sigma1[a;i] <= sigma1[a;i] - w1[~a;Q,k] w2[Q,k,~i]
   call dgemm('n','n',nv,no,nx*no,-1.0_realk,w1,nv,w2,nx*no,1.0_realk,sigma1,nv)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(Boo)
   call mem_dealloc(Yinter)


   if (pl>0) then
      write(tlabel,'(a)') "RI-CC2-RX: Total time in residual"
      call time_start_phase(PHASE_WORK,ttot=ttot,labelttot=tlabel)
   end if

end subroutine get_ricc2_right_transfo


!> \brief  Get RI-CC2 left hand linear transformed vector.
!> \author Kasper Kristensen and Pablo Baudin
!> \date   March 2016
!
! Based on J. Chem. Phys., 117,6939 (2002)
subroutine get_ricc2_left_transfo(nb,no,nv,eocc,evir,sigma1,t1,b1,co,cv,xv,yo, &
      & excit,lsit,t1fock)

   implicit none

   !> Number of basis functions
   integer, intent(in) :: nb
   !> Number of occupied orbitals
   integer, intent(in) :: no
   !> Number of virtual orbitals
   integer, intent(in) :: nv
   !> Orbital energies
   real(realk), intent(in) :: eocc(no), evir(nv)
   !> the linear transformed vector
   real(realk), intent(inout) :: sigma1(nv,no)
   !> the singles amplitudes
   real(realk), intent(in) :: t1(nv,no)
   !> the singles trial excitation vector
   real(realk), intent(in) :: b1(nv,no)
   !> canonical MO coefficients
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)
   !> transformation matrices for t1-transformed integrals
   real(realk), intent(in) :: xv(nb,nv), yo(nb,no)
   !> trial excitation energy
   real(realk), intent(in) :: excit
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit
   !> AO t1-transformed fock matrix
   real(realk), intent(in) :: t1fock(nb,nb)

   !> Local variables
   !  ---------------
   !> 3-center integral arrays
   real(realk), pointer :: Boo(:,:,:), Bvo(:,:,:), Bov(:,:,:)
   real(realk), pointer :: Bbar1(:,:,:), Bbar2(:,:,:)
   !> working arrays
   real(realk), pointer :: interQ(:), w1(:), w2(:), Yinter(:,:,:), Cinter(:,:)
   !> T1 and B1 transformed MO fock matrix
   real(realk), pointer :: tfov(:,:)
   real(realk), pointer :: t1tmp(:,:), b1tmp(:,:)
   !> b1 transformation matrices
   real(realk), pointer :: xbo(:,:), ybv(:,:)
   !> E-intermediates
   real(realk), pointer :: Eab(:,:), Eij(:,:)
   integer :: nx, pl
   integer :: i,j,a,b,ii,jj

   ! Timings
   real(realk) :: dtw, ttot
   character(80) :: tlabel


   ! Initialization
   ! --------------
   call time_start_phase(PHASE_INIT,twall=ttot)

   pl = DECinfo%PL
   nx = lsit%input%molecule%nbastAUX

   call mem_alloc(t1tmp,no,nv,'RI-CC2-LX: t1tmp')
   call mem_alloc(b1tmp,no,nv,'RI-CC2-LX: t1tmp')
   call mem_alloc(xbo,nb,no,'RI-CC2-LX xbo')
   call mem_alloc(ybv,nb,nv,'RI-CC2-LX ybv')

   ! t1tmp[i,a] <= t1[a,i] (reordering)
   call array_reorder_2d(1.0_realk,t1,nv,no,[2,1],0.0_realk,t1tmp)

   ! b1tmp[i,a] <= b1[a,i] (reordering)
   call array_reorder_2d(1.0_realk,b1,nv,no,[2,1],0.0_realk,b1tmp)

   ! Get b1 transformation matrices
   ! ------------------------------
   call get_b1_transformation_matrices_left(nb,no,nv,b1,xv,yo,xbo,ybv)


   ! Get three center integrals in MO basis 
   ! --------------------------------------
   call get_ricc2_integrals(nx,nb,no,nv,co,yo,cv,xv,Bvo,Bov,lsit,Boo,right=.false.)

   call get_b1_ricc2_integrals_left(nx,nb,no,nv,Bbar1,xbo,cv,Bbar2,co,ybv,lsit)
   call mem_dealloc(xbo)
   call mem_dealloc(ybv)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-LX: Get 3-center intergrals"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if


   ! Get t1-transformed MO fock matrix F_ia
   ! --------------------------------------
   call mem_alloc(interQ,nx,'RI-CC2-LX: interQ')
   call mem_alloc(tfov,no,nv,'RI-CC2-LX tfov')
   call get_x1trans_mo_fock(nx,nb,no,nv,t1tmp,interQ,Bov,tfov)
   call mem_dealloc(t1tmp)


   ! Get sigma I.1 contribution and E-intermediates
   ! ----------------------------------------------
   call mem_alloc(Yinter,nx,nv,no,'RI-CC2-LX Yinter')
   call mem_alloc(Cinter,nv,no,'RI-CC2-LX Cinter')
   call ls_dzero(Cinter,nv*no)
   call mem_alloc(Eab,nv,nv,'RI-CC2-LX Eab')
   call mem_alloc(Eij,no,no,'RI-CC2-LX Eij')
   ! Only time in this routine where Yinter is used to store t[ai;bj] B[Q;jb]
   call get_Yinter_and_I_contribution(nx,nb,no,nv,eocc,evir,job=1,vector=Cinter, &
      & fov=b1tmp,Bvo=Bvo,Bov=Bov,Yinter=Yinter)

   call get_E_intermediates(nx,nb,no,nv,t1fock,Cv,Co,xv,yo,Eab,Eij,Yinter,Bov)


   ! Get sigma I contribution
   ! ------------------------
   call get_sigmaI_left(nx,nb,no,nv,Cinter,interQ,Bov,sigma1)
   call mem_dealloc(Cinter)


   ! Get 0 contribution to linear transformed vector
   ! -----------------------------------------------
   ! sigma1[a;i] <= sigma1[a;i] + Eab[b;a]^T b[b;i]
   call dgemm('t','n',nv,no,nv,1.0_realk,Eab,nv,b1,nv,1.0_realk,sigma1,nv)
   !
   ! sigma1[a;i] <= sigma1[a;i] - b[a;j] Eij[i;j]^T
   call dgemm('n','t',nv,no,no,-1.0_realk,b1,nv,Eij,no,1.0_realk,sigma1,nv)
   call mem_dealloc(Eab)
   call mem_dealloc(Eij)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-LX: Sigma 0 contribution"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if


   ! Get Yinter from doubles part of trial vector
   ! --------------------------------------------
   call get_Yinter_and_I_contribution(nx,nb,no,nv,eocc,evir,job=5,excit=excit, &
      & vector=sigma1,b1=b1tmp,fov=tfov,Bvo=Bvo,Bov=Bov,Bbar1_ov=Bbar1, &
      & Bbar2_ov=Bbar2,Yinter=Yinter)

   ! Get interQ for JG part before releasing Bvo integral
   ! interQ[Q] <= Bvo[Q,c,k] b1[c,k]
   call dgemv('n',nx,nv*no,1.0_realk,Bvo,nx,b1,1,0.0_realk,interQ,1)
   call mem_dealloc(Bvo)
   call mem_dealloc(Bov)
   call mem_dealloc(Bbar1)
   call mem_dealloc(Bbar2)
   call mem_dealloc(tfov)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-LX: get_Yinter_and_I_contribution"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if


   ! sigma J and G contribution
   ! --------------------------
   call get_J_and_G_contributions(nx,nb,no,nv,Co,xv,Cv,Boo,interQ,Yinter,sigma1,b1tmp,lsit)
   call mem_dealloc(interQ)
   call mem_dealloc(b1tmp)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-LX: Gamma-intermediates and JG part"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if


   ! Get full residual (H contribution)
   ! ----------------------------------
   call mem_alloc(w1,nv*nx*no,"RI-CC2-LX w1")
   call mem_alloc(w2,nx*no*no,"RI-CC2-LX w2")
   !
   ! w1[a,Q,k] <= Yinter[Q,a,k] (reordering)
   call array_reorder_3d(1.0_realk,Yinter,nx,nv,no,[2,1,3],0.0_realk,w1)
   !
   ! w2[Q,~k,i] <= Boo[Q,i,~k] (reordering)
   call array_reorder_3d(1.0_realk,Boo,nx,no,no,[1,3,2],0.0_realk,w2)
   !
   ! sigma1[a;i] <= sigma1[a;i] - w1[~a;Q,k] w2[Q,~k,i]
   call dgemm('n','n',nv,no,nx*no,-1.0_realk,w1,nv,w2,nx*no,1.0_realk,sigma1,nv)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(Boo)
   call mem_dealloc(Yinter)

   if (pl>0) then
      write(tlabel,'(a)') "RI-CC2-LX: Total time in residual"
      call time_start_phase(PHASE_WORK,ttot=ttot,labelttot=tlabel)
   end if

end subroutine get_ricc2_left_transfo


!> \brief:  Get right hand side for ricc2 ground state multipliers
!           This code is based on J. Chem. Phys. 117. 6939 (2002)
!
! RHS = - eta1^eff = - { 2 F_ia + sum_cdk eta2[ck;di] g[ck;da] - sum_ckl eta2[ck;al] g[ck;il] }
!
! eta2 = 2 { 2 g[ia;jb] - g[ib;ja] } / {e_i - e_a + e_j - e_b}
!           
!> \author: Pablo Baudin
!> \date:   Mar. 2016
subroutine get_RHS_ricc2_gs_multipliers(no,nv,nb,t1,fock,RHS,Co_l,Cv_l,lsit)
   
   implicit none

   integer, intent(in) :: no, nv, nb
   type(tensor), intent(inout) :: t1
   type(tensor), intent(in)    :: fock
   type(tensor), intent(inout) :: RHS
   type(tensor), intent(in) :: Co_l, Cv_l
   type(lsitem), intent(inout) :: lsit

   !> Local variables
   !  ---------------
   type(tensor) :: Uo, Uv, Co, Cv, yo, xv
   type(tensor) :: foo, fov, fvo, fvv, t1fock
   real(realk), pointer :: Boo(:,:,:), Bvo(:,:,:), Bov(:,:,:)
   real(realk), pointer :: eocc(:), evir(:)
   real(realk), pointer :: interQ(:), w1(:), w2(:), Yinter(:,:,:)
   integer :: ii,aa, nx
   integer(tensor_standard_int) :: type1
   logical :: bg, local


   ! Background buffering and local argument
   bg = mem_is_background_buf_init()
   local = set_default_local_argument()
   nx = lsit%input%molecule%nbastAUX

   ! Move to pseudo-canonical basis and get orbital energies
   ! -------------------------------------------------------
   type1=tensor_get_type(t1)
   call tensor_minit(Uo, [no,no], local=local, Ttype=type1, label='gs_mult_Uo' )
   call tensor_minit(Uv, [nv,nv], local=local, Ttype=type1, label='gs_mult_Uv' )
   ! create transformation matrices and get the basis
   call tensor_minit(Co, [nb,no], local=local, Ttype=type1, bg=bg, label='gs_mult_Co' )
   call tensor_minit(Cv, [nb,nv], local=local, Ttype=type1, bg=bg, label='gs_mult_Cv' )
   ! get the fock matrix blocks
   call tensor_minit(foo, [no,no], local=local, Ttype=type1, bg=bg, label='gs_mult_foo' )
   call tensor_minit(fvv, [nv,nv], local=local, Ttype=type1, bg=bg, label='gs_mult_fvv' )
   call tensor_minit(fvo, [nv,no], local=local, Ttype=type1, label='gs_mult_fvo' )
   call tensor_minit(fov, [no,nv], local=local, Ttype=type1, label='gs_mult_fov' )

   call ccsolver_get_basis(local,.false.,fock,Co_l,Cv_l,Uo,Uv,Co,Cv,foo,fvv,fov,fvo)

   ! get orbital energies
   call mem_alloc(eocc,no,'ricc2 RHS gs mult eocc')
   call mem_alloc(evir,nv,'ricc2 RHS gs mult evir')
   do ii = 1, no; eocc(ii) = tensor_get_elm(foo,[ii,ii]); enddo
   do aa = 1, nv; evir(aa) = tensor_get_elm(fvv,[aa,aa]); enddo
   call tensor_free(foo)
   call tensor_free(fvv)
   call tensor_free(fov)
   call tensor_free(fvo)


   ! get T1-transformed quantities
   ! -----------------------------
   call ccsolver_trafo_basis(Uo,Uv,t1,.true.)
   call tensor_minit(xv,[nb,nv],local=local,Ttype=type1,bg=bg,label='xv_gs_mult')
   call tensor_minit(yo,[nb,no],local=local,Ttype=type1,bg=bg,label='yo_gs_mult')
   call tensor_minit(t1fock,[nb,nb],local=local,Ttype=type1,bg=bg,label='t1fock_gs_mult')
   call get_t1_matrices(lsit,t1,Co,Cv,yo,xv,fock,t1fock,.true.)
   call tensor_free(t1fock) ! not needed here


   ! get Boo, Bov and Bvo integrals
   ! ------------------------------
   call get_ricc2_integrals(nx,nb,no,nv,co%p%p,yo%p%p,cv%p%p,xv%p%p,Bvo,Bov,lsit,Boo,right=.false.)


   ! Get t1-fock matrix contribution F_ia
   ! ------------------------------------
   call mem_alloc(interQ,nx,'ricc2 RHS gs mult interQ')
   call get_sigmaI_left(nx,nb,no,nv,t1%p%p,interQ,Bov,RHS%p%p)
   call mem_dealloc(interQ)

   ! scale RHS to get -2*F_ia
   call tensor_scale(RHS,-2.0_realk)


   ! get Yinter[Q;ci] = sum_dl eta[ci;dl] Bvo[Q;dl]^T
   ! -------------------------------------------------
   call mem_alloc(Yinter,nx,nv,no,'ricc2 RHS gs mult Yinter')
   call get_Yinter_and_I_contribution(nx,nb,no,nv,eocc,evir,job=6,Bvo=Bvo,Bov=Bov,Yinter=Yinter)
   call mem_dealloc(Bov)
   call mem_dealloc(Bvo)
   call mem_dealloc(eocc)
   call mem_dealloc(evir)


   ! Get G contribution to RHS
   ! -------------------------
   call get_G_term_RHS_mult(nx,nb,no,nv,cv%p%p,xv%p%p,Yinter,RHS%p%p,lsit)


   ! Get H contribution
   ! ------------------
   !
   call mem_alloc(w1,nx*nv*no,"ricc2 RHS gs mult w1")
   call mem_alloc(w2,nx*no*no,"ricc2 RHS gs mult w2")
   !
   ! w1[a,Q,k] <= Yinter[Q,a,k] (reordering)
   call array_reorder_3d(1.0_realk,Yinter,nx,nv,no,[2,1,3],0.0_realk,w1)
   !
   ! w2[Q,~k,i] <= Boo[Q,i,~k] (reordering)
   call array_reorder_3d(1.0_realk,Boo,nx,no,no,[1,3,2],0.0_realk,w2)
   !
   ! RHS[a;i] <= RHS[a;i] + w1[~a;Q,k] w2[Q,~k,i]
   call dgemm('n','n',nv,no,nx*no,1.0_realk,w1,nv,w2,nx*no,1.0_realk,RHS%p%p,nv)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(Boo)
   call mem_dealloc(Yinter)


   ! convert RHS back to original basis
   ! ----------------------------------
   call ccsolver_trafo_basis(Uo,Uv,t1,.false.)
   call ccsolver_trafo_basis(Uo,Uv,RHS,.false.)


   ! free everything
   ! ---------------
   call tensor_free(yo)
   call tensor_free(xv)
   call tensor_free(Co)
   call tensor_free(Cv)
   call tensor_free(Uo)
   call tensor_free(Uv)

end subroutine get_RHS_ricc2_gs_multipliers


!> \brief:  Get right hand side for ricc2 transition multipliers
!           This code is based on J. Chem. Phys. 117. 6939 (2002)
!
!> \author: Pablo Baudin
!> \date:   Jun. 2016
subroutine get_RHS_ricc2_ex_multipliers(no,nv,nb,t1,tbar1,r1,fock,RHS,Co_l,Cv_l,excit,lsit)
   
   implicit none

   integer, intent(in) :: no, nv, nb
   type(tensor), intent(inout) :: t1, tbar1, r1
   type(tensor), intent(in)    :: fock
   type(tensor), intent(inout) :: RHS
   type(tensor), intent(in) :: Co_l, Cv_l
   real(realk), intent(in) :: excit
   type(lsitem), intent(inout) :: lsit

   !> Local variables
   !  ---------------
   type(tensor) :: Uo, Uv, Co, Cv, yo, xv
   type(tensor) :: foo, fov, fvo, fvv, t1fock, rfov

   real(realk), pointer :: eocc(:), evir(:)
   real(realk), pointer :: t1tmp(:,:), tb1tmp(:,:), r1tmp(:,:)
   real(realk), pointer :: xbv(:,:), ybo(:,:)
   real(realk), pointer :: xbo(:,:), ybv(:,:)
   real(realk), pointer :: Yinter(:,:,:), Yinter2(:,:,:), Cinter(:,:)
   real(realk), pointer :: Bvo(:,:,:), Bov(:,:,:), Boo(:,:,:)
   real(realk), pointer :: Bbar1_vo(:,:,:), Bbar2_vo(:,:,:)
   real(realk), pointer :: Bbar1_ov(:,:,:), Bbar2_ov(:,:,:)
   real(realk), pointer :: Bbar2_oo(:,:,:), Bbarred(:,:,:)
   real(realk), pointer :: Eab(:,:), Eij(:,:), interQ(:)
   real(realk), pointer :: r1fock(:,:), dens(:,:), tfov(:,:)
   real(realk), pointer :: w1(:), w2(:), trans(:)

   integer :: nx, aa, ii, trsize
   integer(tensor_standard_int) :: type1
   logical :: bg, local


   ! Background buffering and local argument
   bg = mem_is_background_buf_init()
   local = set_default_local_argument()
   nx = lsit%input%molecule%nbastAUX

   ! Move to pseudo-canonical basis and get orbital energies
   ! -------------------------------------------------------
   type1=tensor_get_type(t1)
   call tensor_minit(Uo, [no,no], local=local, Ttype=type1, label='ex_mult_Uo' )
   call tensor_minit(Uv, [nv,nv], local=local, Ttype=type1, label='ex_mult_Uv' )
   ! create transformation matrices and get the basis
   call tensor_minit(Co, [nb,no], local=local, Ttype=type1, bg=bg, label='ex_mult_Co' )
   call tensor_minit(Cv, [nb,nv], local=local, Ttype=type1, bg=bg, label='ex_mult_Cv' )
   ! get the fock matrix blocks
   call tensor_minit(foo, [no,no], local=local, Ttype=type1, bg=bg, label='ex_mult_foo' )
   call tensor_minit(fvv, [nv,nv], local=local, Ttype=type1, bg=bg, label='ex_mult_fvv' )
   call tensor_minit(fvo, [nv,no], local=local, Ttype=type1, label='ex_mult_fvo' )
   call tensor_minit(fov, [no,nv], local=local, Ttype=type1, label='ex_mult_fov' )

   call ccsolver_get_basis(local,.false.,fock,Co_l,Cv_l,Uo,Uv,Co,Cv,foo,fvv,fov,fvo)

   ! get orbital energies
   call mem_alloc(eocc,no,"ricc2 RHS ex mult eocc")
   call mem_alloc(evir,nv,"ricc2 RHS ex mult evir")
   do ii = 1, no; eocc(ii) = tensor_get_elm(foo,[ii,ii]); enddo
   do aa = 1, nv; evir(aa) = tensor_get_elm(fvv,[aa,aa]); enddo
   call tensor_free(foo)
   call tensor_free(fvv)
   call tensor_free(fov)
   call tensor_free(fvo)


   ! get T1-transformed quantities
   ! -----------------------------
   call ccsolver_trafo_basis(Uo,Uv,t1,.true.)
   call ccsolver_trafo_basis(Uo,Uv,tbar1,.true.)
   call ccsolver_trafo_basis(Uo,Uv,r1,.true.)

   call tensor_minit(xv,[nb,nv],local=local,Ttype=type1,bg=bg,label='xv_ex_mult')
   call tensor_minit(yo,[nb,no],local=local,Ttype=type1,bg=bg,label='yo_ex_mult')
   call tensor_minit(t1fock,[nb,nb],local=local,Ttype=type1,bg=bg,label='t1fock_ex_mult')
   call get_t1_matrices(lsit,t1,Co,Cv,yo,xv,fock,t1fock,.true.)

   ! get transformation matrices
   ! ---------------------------
   call mem_alloc(xbv,nb,nv,"ricc2 RHS ex mult xbv")
   call mem_alloc(ybo,nb,no,"ricc2 RHS ex mult ybo")
   call get_b1_transformation_matrices_right(nb,no,nv,r1%p%p,Co%p%p,Cv%p%p,xbv,ybo)
   call mem_alloc(xbo,nb,no,"ricc2 RHS ex mult xbo")
   call mem_alloc(ybv,nb,nv,"ricc2 RHS ex mult ybv")
   call get_b1_transformation_matrices_left(nb,no,nv,tbar1%p%p,xv%p%p,yo%p%p,xbo,ybv)


   ! get 3 center integrals required to build right doubles vector
   ! -------------------------------------------------------------
   call get_ricc2_integrals(nx,nb,no,nv,co%p%p,yo%p%p,cv%p%p,xv%p%p,Bvo,Bov,lsit,Boo,right=.false.)
   call get_b1_ricc2_integrals_right(nx,nb,no,nv,Bbar1_vo,xbv,yo%p%p,Bbar2_vo,xv%p%p,ybo,lsit,Bbar2_oo,co%p%p)


   ! get Yinter built from right doubles vector and Cinter
   ! -----------------------------------------------------
   call mem_alloc(Yinter,nx,nv,no,"ricc2 RHS ex mult Yinter")
   call mem_alloc(Cinter,nv,no,"ricc2 RHS ex mult Cinter")
   Cinter = 0.0_realk

   ! tb1tmp[i,a] <= tbar1[a,i] (reordering)
   call mem_alloc(tb1tmp,no,nv,'ricc2 RHS ex mult tb1tmp')
   call array_reorder_2d(1.0_realk,tbar1%p%p,nv,no,[2,1],0.0_realk,tb1tmp)

   call get_Yinter_and_I_contribution(nx,nb,no,nv,eocc,evir,job=4,excit=excit,vector=Cinter, &
      & fov=tb1tmp,Bvo=Bvo,Bov=Bov,Bbar1_vo=Bbar1_vo,Bbar2_vo=Bbar2_vo,Yinter=Yinter)


   ! Get Eab and Eij barred intermediates
   ! ------------------------------------
   ! get r1-transformed fock matrix
   call mem_alloc(r1fock,nb,nb,"ricc2 RHS ex mult r1fock")
   call mem_alloc(dens,nb,nb,"ricc2 RHS ex mult dens")

   ! dens[alpha,beta] = sum_i ybo[alpha,i] co[beta,i]^T
   call dgemm('n','t',nb,nb,no,1.0_realk,ybo,nb,co%p%p,nb,0.0_realk,dens,nb)
   call dec_fock_transformation_fortran_array(nb,r1fock,dens,lsit,.false.,.false.)
   call mem_dealloc(dens)

   call mem_alloc(Eab,nv,nv,"ricc2 RHS ex mult Eab")
   call mem_alloc(Eij,no,no,"ricc2 RHS ex mult Eij")
   call get_Ebar_intermediates(nx,nb,no,nv,t1fock%p%p,r1fock,co%p%p,cv%p%p, &
      & yo%p%p,xv%p%p,ybo,xbv,Eab,Eij,Yinter,Bov)
   call tensor_free(t1fock)
   call mem_dealloc(r1fock)

   
   ! Get RHS I contributions
   ! -----------------------
   call tensor_zero(RHS)
   call mem_alloc(interQ,nx,"ricc2 RHS ex mult interQ")
   call get_sigmaI_left(nx,nb,no,nv,Cinter,interQ,Bov,RHS%p%p)
   call mem_dealloc(Cinter)
   !
   ! r1tmp[i,a] <= r1[a,i] (reordering)
   call mem_alloc(r1tmp,no,nv,'ricc2 RHS ex mult r1tmp')
   call array_reorder_2d(1.0_realk,r1%p%p,nv,no,[2,1],0.0_realk,r1tmp)
   call tensor_init(rfov,[no,nv])
   call get_x1trans_mo_fock(nx,nb,no,nv,r1tmp,interQ,Bov,rfov%p%p)
   call mem_dealloc(r1tmp)
   call tensor_add(RHS,2.0_realk,rfov,a=1.0_realk,order=[2,1])


   ! Get 0 contribution to linear transformed vector
   ! -----------------------------------------------
   ! RHS[a;i] <= RHS[a;i] + Eab[b;a]^T tbar1[b;i]
   call dgemm('t','n',nv,no,nv,1.0_realk,Eab,nv,tbar1%p%p,nv,1.0_realk,RHS%p%p,nv)
   !
   ! RHS[a;i] <= RHS[a;i] - tbar1[a;j] Eij[i;j]^T
   call dgemm('n','t',nv,no,no,-1.0_realk,tbar1%p%p,nv,Eij,no,1.0_realk,RHS%p%p,nv)
   call mem_dealloc(Eab)
   call mem_dealloc(Eij)


   ! Get Yinter from F tensor
   ! ------------------------
   ! get integrals needed to calculate F tensor
   trsize = max(no*no, nv*nv)
   call mem_alloc(trans,trsize,"ricc2 RHS ex mult trans")
   call mem_alloc(w1,nx*no*nv,"ricc2 RHS ex mult w1 1")
   call mem_alloc(w2,nx*no*nx,"ricc2 RHS ex mult w2 1")
   !
   ! trans[i,j] = tbar1[a;i]^T r1[a;j]
   call dgemm('t','n',no,no,nv,1.0_realk,tbar1%p%p,nv,r1%p%p,nv,0.0_realk,trans,no)
   !
   ! w1[j,P,a] <= Bov[P,j,a] (reordering)
   call array_reorder_3d(1.0_realk,Bov,nx,no,nv,[2,1,3],0.0_realk,w1)
   !
   ! w2[i;P,a] = trans[i;j] w1[j;P,a]
   call dgemm('n','n',no,nx*nv,no,1.0_realk,trans,no,w1,no,0.0_realk,w2,no)
   call mem_dealloc(w1)
   call mem_alloc(Bbar1_ov,nx,no,nv,"ricc2 RHS ex mult Bbar1_ov")
   !
   ! Bbar1_ov[P,i,a] <= -w2[i,P,a] (reordering)
   call array_reorder_3d(-1.0_realk,w2,no,nx,nv,[2,1,3],0.0_realk,Bbar1_ov)
   call mem_dealloc(w2)
   !
   ! trans[a,b] = tbar1[a,i] r1[b,i]^T
   call dgemm('n','t',nv,nv,no,1.0_realk,tbar1%p%p,nv,r1%p%p,nv,0.0_realk,trans,nv)
   call mem_alloc(Bbar2_ov,nx,no,nv,"ricc2 RHS ex mult Bbar2_ov")
   !
   ! Bbar2_ov[P,i,a] = -Bov[P,i;b] trans[b;a]^T
   call dgemm('n','t',nx*no,nv,nv,-1.0_realk,Bov,nx*no,trans,nv,0.0_realk,Bbar2_ov,nx*no)
   call mem_dealloc(trans)
   
   call get_Yinter_and_I_contribution(nx,nb,no,nv,eocc,evir,job=5,excit=-excit, &
      & b1=tb1tmp,fov=rfov%p%p,Bvo=Bvo,Bov=Bov,Bbar1_ov=Bbar1_ov, &
      & Bbar2_ov=Bbar2_ov,Yinter=Yinter)
   call tensor_free(rfov)
   call mem_dealloc(Bbar1_ov)
   call mem_dealloc(Bbar2_ov)

   ! Get G term from F tensor
   ! ------------------------
   call get_G_term_RHS_mult(nx,nb,no,nv,cv%p%p,xv%p%p,Yinter,RHS%p%p,lsit,1.0_realk)


   ! Get H term from F tensor
   ! ------------------------
   call mem_alloc(w1,nx*nv*no,"ricc2 RHS ex mult w1 2")
   call mem_alloc(w2,nx*no*no,"ricc2 RHS ex mult w2 2")
   !
   ! w1[a,Q,k] <= Yinter[Q,a,k] (reordering)
   call array_reorder_3d(1.0_realk,Yinter,nx,nv,no,[2,1,3],0.0_realk,w1)
   !
   ! w2[Q,~k,i] <= Boo[Q,i,~k] (reordering)
   call array_reorder_3d(1.0_realk,Boo,nx,no,no,[1,3,2],0.0_realk,w2)
   !
   ! RHS[a;i] <= RHS[a;i] - w1[~a;Q,k] w2[Q,~k,i]
   call dgemm('n','n',nv,no,nx*no,-1.0_realk,w1,nv,w2,nx*no,1.0_realk,RHS%p%p,nv)
   call mem_dealloc(w1)
   call mem_dealloc(w2)


   ! Get Yinter from doubles grounds state multipliers tbar2
   ! -------------------------------------------------------
   ! t1tmp[i,a] <= t1[a,i] (reordering)
   call mem_alloc(t1tmp,no,nv,'ricc2 RHS ex mult t1tmp')
   call array_reorder_2d(1.0_realk,t1%p%p,nv,no,[2,1],0.0_realk,t1tmp)
   call mem_alloc(tfov,no,nv,'ricc2 RHS ex mult tfov')
   call get_x1trans_mo_fock(nx,nb,no,nv,t1tmp,interQ,Bov,tfov)
   call mem_dealloc(t1tmp)

   call get_b1_ricc2_integrals_left(nx,nb,no,nv,Bbar1_ov,xbo,cv%p%p,Bbar2_ov,co%p%p,ybv,lsit)
   call mem_alloc(Yinter2,nx,nv,no,'ricc2 RHS ex mult Yinter2')
   call mem_alloc(Bbarred,nx,nv,no,'ricc2 RHS ex mult Bbarred')
   call dcopy(nx*nv*no,Bbar1_vo,1,Bbarred,1)
   call daxpy(nx*nv*no,1.0_realk,Bbar2_vo,1,Bbarred,1)

   call get_Yinter_and_I_contribution(nx,nb,no,nv,eocc,evir,job=7,b1=tb1tmp,fov=tfov, &
      & Bvo=Bvo,Bov=Bov,Bbarred=Bbarred,Bbar1_ov=Bbar1_ov,Bbar2_ov=Bbar2_ov, &
      & Yinter=Yinter,Yinter2=Yinter2)

   call mem_dealloc(tfov)
   call mem_dealloc(Bvo)
   call mem_dealloc(Bov)
   call mem_dealloc(Bbar1_ov)
   call mem_dealloc(Bbar2_ov)
   call mem_dealloc(Bbarred)
   
   ! interQ[Q] <= Bbar2_vo[Q,c,k] tbar1[c,k]
   call dgemv('n',nx,nv*no,1.0_realk,Bbar2_vo,nx,tbar1%p%p,1,0.0_realk,interQ,1)
   call get_J_and_G_contributions(nx,nb,no,nv,co%p%p,xv%p%p,cv%p%p,Bbar2_oo,interQ,Yinter2,RHS%p%p,tb1tmp,lsit)

   ! interQ[Q] <= Bbar1_vo[Q,c,k] tbar1[c,k]
   call dgemv('n',nx,nv*no,1.0_realk,Bbar1_vo,nx,tbar1%p%p,1,0.0_realk,interQ,1)
   call get_J_and_G_contributions(nx,nb,no,nv,co%p%p,xbv,cv%p%p,Boo,interQ,Yinter,RHS%p%p,tb1tmp,lsit)

   call mem_dealloc(Bbar1_vo)
   call mem_dealloc(Bbar2_vo)
   call mem_dealloc(tb1tmp)
   call mem_dealloc(interQ)


   ! Get H terms from tbar2
   ! ---------------------
   call mem_alloc(w1,nx*nv*no,"ricc2 RHS ex mult w1 3")
   call mem_alloc(w2,nx*no*no,"ricc2 RHS ex mult w2 3")
   !
   ! w1[a,Q,k] <= Yinter2[Q,a,k] (reordering)
   call array_reorder_3d(1.0_realk,Yinter2,nx,nv,no,[2,1,3],0.0_realk,w1)
   !
   ! w2[Q,~k,i] <= Boo[Q,i,~k] (reordering)
   call array_reorder_3d(1.0_realk,Boo,nx,no,no,[1,3,2],0.0_realk,w2)
   !
   ! RHS[a;i] <= RHS[a;i] - w1[~a;Q,k] w2[Q,~k,i]
   call dgemm('n','n',nv,no,nx*no,-1.0_realk,w1,nv,w2,nx*no,1.0_realk,RHS%p%p,nv)
   !
   ! w1[a,Q,k] <= Yinter[Q,a,k] (reordering)
   call array_reorder_3d(1.0_realk,Yinter,nx,nv,no,[2,1,3],0.0_realk,w1)
   !
   ! w2[Q,~k,i] <= Bbar2_oo[Q,i,~k] (reordering)
   call array_reorder_3d(1.0_realk,Bbar2_oo,nx,no,no,[1,3,2],0.0_realk,w2)
   !
   ! RHS[a;i] <= RHS[a;i] - w1[~a;Q,k] w2[Q,~k,i]
   call dgemm('n','n',nv,no,nx*no,-1.0_realk,w1,nv,w2,nx*no,1.0_realk,RHS%p%p,nv)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(Boo)
   call mem_dealloc(Bbar2_oo)
   call mem_dealloc(Yinter)
   call mem_dealloc(Yinter2)

   ! convert RHS back to original basis
   ! ----------------------------------
   call ccsolver_trafo_basis(Uo,Uv,t1,.false.)
   call ccsolver_trafo_basis(Uo,Uv,tbar1,.false.)
   call ccsolver_trafo_basis(Uo,Uv,r1,.false.)
   call tensor_scale(RHS,-1.0_realk)
   call ccsolver_trafo_basis(Uo,Uv,RHS,.false.)

   ! free everything
   ! ---------------
   call mem_dealloc(eocc)
   call mem_dealloc(evir)
   call mem_dealloc(xbv)
   call mem_dealloc(ybo)
   call mem_dealloc(xbo)
   call mem_dealloc(ybv)

   call tensor_free(yo)
   call tensor_free(xv)
   call tensor_free(Co)
   call tensor_free(Cv)
   call tensor_free(Uo)
   call tensor_free(Uv)

end subroutine get_RHS_ricc2_ex_multipliers


!> \brief  Calculate CCS transition moments from one-particle density matrices
!> \author Pablo Baudin
!> \date   Sep. 2016
subroutine get_ccs_transition_moments(nb,no,nv,nexc,x1,m1,excit,Co,Cv,rmom,lmom,lsit)

   implicit none

   !> Number of basis functions
   integer, intent(in) :: nb
   !> Number of occupied orbitals
   integer, intent(in) :: no
   !> Number of virtual orbitals
   integer, intent(in) :: nv
   !> Number of transition requested
   integer, intent(in) :: nexc
   !> the singles quantities
   type(tensor), intent(inout) :: x1(nexc), m1(nexc)
   !> excitation energies
   real(realk), intent(in) :: excit(nexc)
   !> canonical MO coefficients
   real(realk), intent(in) :: co(nb,no), cv(nb,nv)
   real(realk), intent(inout) :: rmom(nexc,3), lmom(nexc,3)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   !> local variables
   real(realk), pointer :: diplen_mo(:,:,:), dens(:,:)
   integer :: i,a, iexc, output, nm
   real(realk), external :: ddot

   ! Timings
   real(realk) :: dtw, ttot, dteta, dtxi
   character(80) :: tlabel

   call time_start_phase(PHASE_WORK,twall=ttot)
   output = DECinfo%output
   nm = no + nv

   ! get property integrals in MO-basis
   ! ----------------------------------
   call mem_alloc(diplen_mo,nm,nm,3,'ricc2 trans mom diplen_mo')
   call get_MO_prop_integrals(no,nv,nm,nb,co,cv,co,cv,diplen_mo,lsit)

   call mem_alloc(dens,nm,nm,'ricc2 trans mom dens')
   call ls_dzero(dens,nm*nm)
   call time_start_phase(PHASE_WORK,dt=dtw)
   dtxi = 0.0_realk
   dteta = 0.0_realk

   ! loop over each transition
   ! -------------------------
   exc_loop: do iexc=1,nexc

      ! get xi density matrix from transition moments multipliers
      ! just the actual singles transition moments mult. for CCS
      ! ---------------------------------------------------------
      do i=1,no
         do a=1,nv
            dens(no+a,i) = m1(iexc)%p%p(a + (i-1)*nv)
         end do
      end do
      call time_start_phase(PHASE_WORK,dt=dtw)
      dtxi = dtxi + dtw

      ! add eta density matrix from right eigenvectors
      ! twice the right excitation vector for CCS
      ! ----------------------------------------------
      do a=1,nv
         do i=1,no
            dens(i,no+a) = dens(i,no+a) + 2.0_realk*x1(iexc)%p%p(a + (i-1)*nv)
         end do
      end do
      call time_start_phase(PHASE_WORK,dt=dtw)
      dteta = dteta + dtw

      ! get left transition moments
      ! ---------------------------
      do i=1,3
         lmom(iexc,i) = ddot(nm*nm,dens,1,diplen_mo(:,:,i),1)
      end do

      ! get xi density matrix from left eigenvectors
      ! just the actual left excitation vector for CCS
      ! ----------------------------------------------
      call ls_dzero(dens,nm*nm)
      do i=1,no
         do a=1,nv
            dens(no+a,i) = x1(iexc)%p%p(a + (i-1)*nv)
         end do
      end do
      call time_start_phase(PHASE_WORK,dt=dtw)
      dtxi = dtxi + dtw

      ! get right transition moments
      ! ----------------------------
      do i=1,3
         rmom(iexc,i) = ddot(nm*nm,dens,1,diplen_mo(:,:,i),1)
      end do

   end do exc_loop


   ! free stuff
   ! ----------
   call mem_dealloc(diplen_mo)
   call mem_dealloc(dens)

   call time_start_phase(PHASE_WORK,ttot=ttot)
   write(output,'(/,x,a)') "CCS transition moments module:"
   write(output,'(x,a)')   "------------------------------"
   write(output,'(/,6x,a,f10.2,a)') "xi  density matrix: ",dtxi/60.0_realk," min."
   write(output,'(6x,a,f10.2,a)')   "eta density matrix: ",dteta/60.0_realk," min."
   write(output,'(6x,a,f10.2,a)')   "total wall time   : ",ttot/60.0_realk," min."

end subroutine get_ccs_transition_moments


!> \brief  Calculate RI-CC2 transition moments from one-particle density matrices
!> \author Pablo Baudin
!> \date   May 2016
subroutine get_ricc2_transition_moments(nb,no,nv,nexc,t1,tbar1,r1,l1,m1,excit, &
      & fock_f,Co_f,Cv_f,rmom,lmom,lsit)

   implicit none

   !> Number of basis functions
   integer, intent(in) :: nb
   !> Number of occupied orbitals
   integer, intent(in) :: no
   !> Number of virtual orbitals
   integer, intent(in) :: nv
   !> Number of transition requested
   integer, intent(in) :: nexc
   !> the singles quantities
   type(tensor), intent(inout) :: t1, tbar1
   type(tensor), intent(inout) :: r1(nexc), l1(nexc), m1(nexc)
   !> excitation energies
   real(realk), intent(in) :: excit(nexc)
   !> ao fock matrix
   real(realk), intent(in), target :: fock_f(nb,nb)
   !> transformation matrices to local basis
   real(realk), intent(in), target :: Co_f(nb,no), Cv_f(nb,nv)
   real(realk), intent(inout) :: rmom(nexc,3), lmom(nexc,3)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   !> local variables
   type(tensor) :: xv, yo, Co, Cv, Uo, Uv
   type(tensor) :: t1fock, foo, fvv, fov, fvo
   type(tensor) :: fock, Co_l, Cv_l
   real(realk), pointer :: eocc(:), evir(:)
   logical :: local, bg
   integer(tensor_standard_int) :: type1

   real(realk), pointer :: diplen_ao(:,:,:), diplen_mo(:,:,:)
   real(realk), pointer :: dens(:,:), w1(:)
   integer :: i,ii,aa, iexc, output, nm
   real(realk), external :: ddot

   ! Timings
   real(realk) :: dtw, ttot, dteta, dtxi
   character(80) :: tlabel

   call time_start_phase(PHASE_WORK,twall=ttot)

   ! Background buffering and local argument
   bg = mem_is_background_buf_init()
   local = set_default_local_argument()
   output = DECinfo%output

   ! get tensors
   call tensor_minit(Co_l, [nb,no], local=local, Ttype=TT_DenseReplicatedTensor, bg=bg, label='FortWrapperCo' )
   call tensor_minit(Cv_l, [nb,nv], local=local, Ttype=TT_DenseReplicatedTensor, bg=bg, label='FortWrapperCv' )
   call tensor_convert(Co_f,  Co_l)
   call tensor_convert(Cv_f,  Cv_l)
   call tensor_assoc(fock,fock_f,[nb,nb],label='FortWrapperFock')

   ! Move to pseudo-canonical basis and get orbital energies
   ! -------------------------------------------------------
   type1=tensor_get_type(t1)
   call tensor_minit(Uo, [no,no], local=local, Ttype=type1, label='osc_Uo' )
   call tensor_minit(Uv, [nv,nv], local=local, Ttype=type1, label='osc_Uv' )
   ! create transformation matrices and get the basis
   call tensor_minit(Co, [nb,no], local=local, Ttype=type1, bg=bg, label='osc_Co' )
   call tensor_minit(Cv, [nb,nv], local=local, Ttype=type1, bg=bg, label='osc_Cv' )
   ! get the fock matrix blocks
   call tensor_minit(foo, [no,no], local=local, Ttype=type1, bg=bg, label='osc_foo' )
   call tensor_minit(fvv, [nv,nv], local=local, Ttype=type1, bg=bg, label='osc_fvv' )
   call tensor_minit(fvo, [nv,no], local=local, Ttype=type1, label='osc_fvo' )
   call tensor_minit(fov, [no,nv], local=local, Ttype=type1, label='osc_fov' )

   call ccsolver_get_basis(local,.false.,fock,Co_l,Cv_l,Uo,Uv,Co,Cv,foo,fvv,fov,fvo)
   call tensor_free(Cv_l)
   call tensor_free(Co_l)

   ! get orbital energies
   call mem_alloc(eocc,no,'ricc2 trans mom eocc')
   call mem_alloc(evir,nv,'ricc2 trans mom evir')
   do ii = 1, no; eocc(ii) = tensor_get_elm(foo,[ii,ii]); enddo
   do aa = 1, nv; evir(aa) = tensor_get_elm(fvv,[aa,aa]); enddo
   call tensor_free(foo)
   call tensor_free(fvv)
   call tensor_free(fov)
   call tensor_free(fvo)


   ! get T1-transformed quantities
   ! -----------------------------
   call ccsolver_trafo_basis(Uo,Uv,t1,.true.)
   call ccsolver_trafo_basis(Uo,Uv,tbar1,.true.)
   do iexc=1,nexc
      call ccsolver_trafo_basis(Uo,Uv,r1(iexc),.true.)
      call ccsolver_trafo_basis(Uo,Uv,l1(iexc),.true.)
      call ccsolver_trafo_basis(Uo,Uv,m1(iexc),.true.)
   end do

   call tensor_minit(xv,[nb,nv],local=local,Ttype=type1,bg=bg,label='xv_osc')
   call tensor_minit(yo,[nb,no],local=local,Ttype=type1,bg=bg,label='yo_osc')
   call tensor_minit(t1fock,[nb,nb],local=local,Ttype=type1,bg=bg,label='t1fock_osc')
   call get_t1_matrices(lsit,t1,Co,Cv,yo,xv,fock,t1fock,.true.)
   call tensor_free(t1fock) ! not needed here
   call tensor_deassoc(fock)


   ! get property integrals in MO-basis
   ! ----------------------------------
   nm = no + nv
   call mem_alloc(diplen_mo,nm,nm,3,'ricc2 trans mom diplen_mo')
   call get_MO_prop_integrals(no,nv,nm,nb,co%p%p,cv%p%p,yo%p%p,xv%p%p,diplen_mo,lsit)

   call mem_alloc(dens,nm,nm,'ricc2 trans mom dens')
   call ls_dzero(dens,nm*nm)
   call time_start_phase(PHASE_WORK,dt=dtw)
   dtxi = 0.0_realk
   dteta = 0.0_realk

   ! loop over each transition
   ! -------------------------
   exc_loop: do iexc=1,nexc

      ! get xi density matrix from transition moments multipliers
      ! ---------------------------------------------------------
      call get_ricc2_xi_density_matrix(nb,no,nv,nm,dens,t1,m1(iexc),Co,Cv,xv,yo, &
         & eocc,evir,excit(iexc),lsit,tbar1,r1(iexc),.true.)
      call time_start_phase(PHASE_WORK,dt=dtw)
      dtxi = dtxi + dtw

      ! add eta density matrix from right eigenvectors
      ! ----------------------------------------------
      call get_ricc2_eta_density_matrix(nb,no,nv,nm,dens,t1,tbar1,r1(iexc),Co,Cv,xv,yo, &
         & eocc,evir,excit(iexc),lsit)
      call time_start_phase(PHASE_WORK,dt=dtw)
      dteta = dteta + dtw

      ! get left transition moments
      ! ---------------------------
      do i=1,3
         lmom(iexc,i) = ddot(nm*nm,dens,1,diplen_mo(:,:,i),1)
      end do

      ! get xi density matrix from left eigenvectors
      ! --------------------------------------------
      call get_ricc2_xi_density_matrix(nb,no,nv,nm,dens,t1,l1(iexc),Co,Cv,xv,yo, &
         & eocc,evir,excit(iexc),lsit)
      call time_start_phase(PHASE_WORK,dt=dtw)
      dtxi = dtxi + dtw

      ! get right transition moments
      ! ----------------------------
      do i=1,3
         rmom(iexc,i) = ddot(nm*nm,dens,1,diplen_mo(:,:,i),1)
      end do

   end do exc_loop


   ! transform back to original basis and free
   ! -----------------------------------------
   call ccsolver_trafo_basis(Uo,Uv,t1,.false.)
   call ccsolver_trafo_basis(Uo,Uv,tbar1,.false.)
   do iexc=1,nexc
      call ccsolver_trafo_basis(Uo,Uv,r1(iexc),.false.)
      call ccsolver_trafo_basis(Uo,Uv,l1(iexc),.false.)
      call ccsolver_trafo_basis(Uo,Uv,m1(iexc),.false.)
   end do

   ! free stuff
   ! ----------
   call mem_dealloc(eocc)
   call mem_dealloc(evir)
   call tensor_free(Uo)
   call tensor_free(Uv)
   call tensor_free(Co)
   call tensor_free(Cv)
   call tensor_free(xv)
   call tensor_free(yo)
   call mem_dealloc(diplen_mo)
   call mem_dealloc(dens)

   call time_start_phase(PHASE_WORK,ttot=ttot)
   write(output,'(/,x,a)') "RI-CC2 transition moments module:"
   write(output,'(x,a)')   "---------------------------------"
   write(output,'(/,6x,a,f10.2,a)') "xi  density matrix: ",dtxi/60.0_realk," min."
   write(output,'(6x,a,f10.2,a)')   "eta density matrix: ",dteta/60.0_realk," min."
   write(output,'(6x,a,f10.2,a)')   "total wall time   : ",ttot/60.0_realk," min."

end subroutine get_ricc2_transition_moments


!> Purpose: Transform one-electron integrals corresponding to Oper
!           from AO basis to (T1-transformed) MO basis
!> Author:  Pablo Baudin
!> Date:    Sep. 2016
subroutine get_MO_prop_integrals(no,nv,nm,nb,co,cv,yo,xv,array,lsit)

   implicit none

   ! orbital dimensions
   integer, intent(in) :: no,nv,nm,nb
   ! transformation matrices
   real(realk), intent(in) :: co(nb,no), cv(nb,nv)
   real(realk), intent(in) :: yo(nb,no), xv(nb,nv)
   ! one-electron integral array
   real(realk), intent(inout) :: array(nm,nm,3)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   integer :: i
   real(realk), pointer :: tmp1(:,:,:), tmp2(:)

   call mem_alloc(tmp1,nb,nb,3,'trans mom AO int')
   call mem_alloc(tmp2,nb*nb,'trans mom tmp2')
   tmp1 = 0.0_realk

   call II_get_prop_full(DECinfo%output,DECinfo%output,lsit%setting,tmp1,nb,3,DECinfo%ccresp%Oper)
   do i=1,3
      ! transform to T1-transformed MO basis
      !
      ! oo part
      call dgemm('t','n',no,nb,nb,1.0_realk,Co,nb,tmp1(:,:,i),nb,0.0_realk,tmp2,no)
      call dgemm('n','n',no,no,nb,1.0_realk,tmp2,no,yo,nb,0.0_realk,array(1:no,1:no,i),no)
      !
      ! ov part
      call dgemm('t','n',no,nb,nb,1.0_realk,Co,nb,tmp1(:,:,i),nb,0.0_realk,tmp2,no)
      call dgemm('n','n',no,nv,nb,1.0_realk,tmp2,no,Cv,nb,0.0_realk,array(1:no,no+1:nm,i),no)
      !
      ! vo part
      call dgemm('t','n',nv,nb,nb,1.0_realk,xv,nb,tmp1(:,:,i),nb,0.0_realk,tmp2,nv)
      call dgemm('n','n',nv,no,nb,1.0_realk,tmp2,nv,yo,nb,0.0_realk,array(no+1:nm,1:no,i),nv)
      !
      ! vv part 
      call dgemm('t','n',nv,nb,nb,1.0_realk,xv,nb,tmp1(:,:,i),nb,0.0_realk,tmp2,nv)
      call dgemm('n','n',nv,nv,nb,1.0_realk,tmp2,nv,Cv,nb,0.0_realk,array(no+1:nm,no+1:nm,i),nv)
   end do
   call mem_dealloc(tmp1)
   call mem_dealloc(tmp2)

end subroutine get_MO_prop_integrals

subroutine hack_calc_diplen(iexc,mol,lsit)
   implicit none
   integer, intent(in) :: iexc
   !> Full molecule info
   type(fullmolecule), intent(inout) :: mol
   !> Integral info
   type(lsitem), intent(inout) :: lsit

   integer :: no, nv, nm, nc, nb
   integer :: output, i, p, q, funit
   real(realk), pointer :: diplen_mo(:,:,:), diplen_ao(:,:,:)
   real(realk), pointer :: dist_orb(:,:), w1(:)
   character(40) :: filename


   no = mol%nocc
   nv = mol%nvirt
   nm = mol%nMO
   nc = mol%ncore
   nb = mol%nbasis
   output = DECinfo%output

   ! get length integrals in MO-basis
   ! ---------------------------------------
   call mem_alloc(diplen_ao,nb,nb,3)
   call mem_alloc(diplen_mo,nm,nm,3)
   call mem_alloc(w1,nb*nb)
   diplen_ao = 0.0_realk
   call II_get_prop_full(output,output,lsit%setting,diplen_ao,nb,3,DECinfo%ccresp%Oper)
   do i=1,3
      ! transform to MO basis
      !
      ! oo part
      call dgemm('t','n',no,nb,nb,1.0_realk,mol%co%p%p,nb,diplen_ao(:,:,i),nb,0.0_realk,w1,no)
      call dgemm('n','n',no,no,nb,1.0_realk,w1,no,mol%co%p%p,nb,0.0_realk,diplen_mo(1:no,1:no,i),no)
      !
      ! ov part
      call dgemm('t','n',no,nb,nb,1.0_realk,mol%co%p%p,nb,diplen_ao(:,:,i),nb,0.0_realk,w1,no)
      call dgemm('n','n',no,nv,nb,1.0_realk,w1,no,mol%cv%p%p,nb,0.0_realk,diplen_mo(1:no,no+1:nm,i),no)
      !
      ! vo part
      call dgemm('t','n',nv,nb,nb,1.0_realk,mol%cv%p%p,nb,diplen_ao(:,:,i),nb,0.0_realk,w1,nv)
      call dgemm('n','n',nv,no,nb,1.0_realk,w1,nv,mol%co%p%p,nb,0.0_realk,diplen_mo(no+1:nm,1:no,i),nv)
      !
      ! vv part 
      call dgemm('t','n',nv,nb,nb,1.0_realk,mol%cv%p%p,nb,diplen_ao(:,:,i),nb,0.0_realk,w1,nv)
      call dgemm('n','n',nv,nv,nb,1.0_realk,w1,nv,mol%cv%p%p,nb,0.0_realk,diplen_mo(no+1:nm,no+1:nm,i),nv)
   end do
   call mem_dealloc(diplen_ao)
   call mem_dealloc(w1)

   call mem_alloc(dist_orb,nb,nb)
   call general_distance_table(no,no,mol%carmomocc,mol%carmomocc,dist_orb(1:no,1:no))
   call general_distance_table(nv,no,mol%carmomvirt,mol%carmomocc,dist_orb(1+no:nm,1:no))
   call general_distance_table(no,nv,mol%carmomocc,mol%carmomvirt,dist_orb(1:no,1+no:nm))
   call general_distance_table(nv,nv,mol%carmomvirt,mol%carmomvirt,dist_orb(1+no:nm,1+no:nm))

   ! write it to disk
   write(filename,'(a,i3.3,a)') "hack_diplen_",iexc,".plt"
   funit =-1
   call lsopen(funit,filename,'unknown','formatted')

   write(funit,*) "ncor, nval, nvir, ntot", nc, (no-nc), nv, nm
   write(funit,*) "                                diplen (x,y,z)                                &
      &          p           q        distance"
   do p=1,nm
      do q=1,nm
         write(funit,*) diplen_mo(p,q,1), diplen_mo(p,q,2),diplen_mo(p,q,3), p,q, dist_orb(p,q)
      end do
   end do

   call lsclose(funit,'KEEP')

   call mem_dealloc(dist_orb)
   call mem_dealloc(diplen_mo)

end subroutine hack_calc_diplen

subroutine hack_calc_dens(iexc,frag,mol,lsit,no,nv,x1,m1)
   implicit none
   integer, intent(in) :: iexc, no, nv
   type(decfrag), intent(in) :: frag
   !> Full molecule info
   type(fullmolecule), intent(in) :: mol
   !> Integral info
   type(lsitem), intent(inout) :: lsit
   real(realk), intent(in) :: x1(nv,no), m1(nv,no)

   integer :: i, a, funit, io, iv
   real(realk), pointer :: dist_orb(:,:), dens_r(:,:), dens_l(:,:)
   character(40) :: filename

   call mem_alloc(dens_r,nv,no)
   call mem_alloc(dens_l,nv,no)

   call mem_alloc(dist_orb,nv,no)
   call general_distance_table(nv,no,mol%carmomvirt,mol%carmomocc,dist_orb)

   ! write it to diskA
   write(filename,'(a,i3.3,a)') "hack_dens_",iexc,".plt"
   funit =-1
   call lsopen(funit,filename,'unknown','formatted')

   write(funit,*) "nocc, nvir", no,nv
   write(funit,*) "          dens_r                   dens_l                     a           i        distance"

   do a=1,nv
      do i=1,no
         dens_r(a,i) = 2*x1(a,i) + m1(a,i)
         dens_l(a,i) = x1(a,i)
         io = frag%occAOSidx(i)
         iv = frag%virtAOSidx(a)
         write(funit,*) dens_r(a,i), dens_l(a,i), iv, io, dist_orb(iv,io)
      end do
   end do

   call lsclose(funit,'KEEP')

   call mem_dealloc(dist_orb)
   call mem_dealloc(dens_r)
   call mem_dealloc(dens_l)

end subroutine hack_calc_dens

!> \brief  Calculate doubles amplitudes and energy integrals for DEC-RI-CC2 model
!> \Author Pablo Baudin
!> \Date   May 2016
subroutine dec_get_ricc2_doubles(nb,no,nv,iajb,t2,eocc,evir,Co,Cv,xv,yo,lsit)

   implicit none

   !> orbital dimensions
   integer, intent(in) :: nb, no, nv
   !> energy integrals (non T1-transformed)
   type(tensor), intent(inout) :: iajb
   !> doubles amplitudes
   type(tensor), intent(inout) :: t2
   !> orbital energies
   real(realk), intent(in) :: eocc(no), evir(nv)
   !> orbital coef. matrices
   type(tensor), intent(in) :: xv, yo, Co, Cv
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   !> local variables
   real(realk), pointer :: Bvo(:,:,:), Bov(:,:,:)
   real(realk), pointer :: w1(:,:,:,:), w2(:,:,:,:)
   integer :: nx, i ,a, j, b

   nx = lsit%input%molecule%nbastAUX

   ! Get three center integrals in MO basis 
   ! --------------------------------------
   call get_ricc2_integrals(nx,nb,no,nv,co%p%p,yo%p%p,cv%p%p,xv%p%p,Bvo,Bov,lsit)
   call mem_alloc(w1,nv,no,nv,no,"decricc2 doubles w1")
   call mem_alloc(w2,nv,no,nv,no,"decricc2 doubles w2")
     
   ! Get full T1-transformed integral g_aibj = sum_Q B^Q_ai B^Q_bj
   !
   ! w1[a,i;b,j] <= Bvo[Q;a,i]^T Bvo[Q;b,j]
   call dgemm('t','n',nv*no,nv*no,nx,1.0_realk,Bvo,nx,Bvo,nx,0.0_realk,w1,nv*no)


   ! Get doubles amplitudes
   ! ----------------------
   !
   ! w2[a,i,b,j] <= w1[a,i,b,j]/(eo[i] - ev[a] + eo[j] - ev[b])
   !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(NONE) PRIVATE(i,a,j,b) &
   !$OMP SHARED(no,nv,eocc,evir,w1,w2) 
   do j=1,no
      do b=1,nv
         do i=1,no
            do a=1,nv
               w2(a,i,b,j) = w1(a,i,b,j)/(eocc(i) - evir(a) + eocc(j) - evir(b))
            end do
         end do
      end do
   end do
   !$OMP END PARALLEL DO
   call mem_dealloc(w1)
   call mem_alloc(w1,no,nv,no,nv,"decricc2 doubles w1 bis")

   ! Get full integral g_iajb = sum_Q B^Q_ia B^Q_jb
   !
   ! w1[i,a;j,b] <= Bov[Q;i,a]^T Bov[Q;j,b]
   call dgemm('t','n',no*nv,no*nv,nx,1.0_realk,Bov,nx,Bov,nx,0.0_realk,w1,no*nv)
   call mem_dealloc(Bov)
   call mem_dealloc(Bvo)


   ! convert to tensors
   ! ------------------
   call tensor_convert(w1,iajb,[2,1,4,3])
   call tensor_convert(w2,t2)
   call mem_dealloc(w1)
   call mem_dealloc(w2)


end subroutine dec_get_ricc2_doubles


!> \brief  Normalize right and left excitation vector such that:
! 
!          sum_{ai} r1[a,i] l1[a,i] + 0.5 sum_{aibj} r2[a,i,b,j] l2[a,i,b,j] = 1
!          sum_{ai} r1[a,i] r1[a,i] + 0.5 sum_{aibj} r2[a,i,b,j] r2[a,i,b,j] = 1
!
!          The half factor on the doubles part is there to be consistent
!          with the response equations in which the doubles r2 are also
!          contracted with a factor half.
!
!> \author Pablo Baudin
!> \date   Jun. 2016
subroutine ricc2_normalize_excitation_vectors(nb,no,nv,nexc,t1,r1,l1,rexc,lexc,fock_f,Co_f,Cv_f,lsit)

   implicit none

   !> orbital dimensions and number of states
   integer, intent(in) :: nb, no, nv, nexc
   !> singles ground states, right and left excitation amplitudes
   type(tensor), intent(inout) :: t1, r1(nexc), l1(nexc)
   !> right excitation energies
   real(realk), intent(in) :: rexc(nexc)
   !> left excitation energies
   real(realk), intent(in) :: lexc(nexc)
   !> ao fock matrix
   real(realk), intent(in), target :: fock_f(nb,nb)
   !> transformation matrices to local basis
   real(realk), intent(in), target :: Co_f(nb,no), Cv_f(nb,nv)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   !> Local variables
   !  ---------------
   !
   !> 3-center integral array
   real(realk), pointer :: Bvo(:,:,:), Bov(:,:,:), r2(:), l2(:)
   real(realk), pointer :: Bbar1_vo(:,:,:), Bbar2_vo(:,:,:)
   real(realk), pointer :: Bbar1_ov(:,:,:), Bbar2_ov(:,:,:)

   ! Other stuff
   type(tensor) :: Uo, Uv, Co, Cv, yo, xv
   type(tensor) :: foo, fov, fvo, fvv, t1fock
   type(tensor) :: fock, Co_l, Cv_l
   real(realk), pointer :: ybo(:,:), xbv(:,:), xbo(:,:), ybv(:,:)
   real(realk), pointer :: eocc(:), evir(:), tfov(:,:)
   real(realk), pointer :: t1tmp(:,:), r1tmp(:,:), l1tmp(:,:)
   real(realk), pointer :: interQ(:), w1(:)
   integer(kind=long) :: w1size, w2size

   real(realk) :: facr, facl, nrm1, nrm2, nrm3, nrm4, diff, singles
   integer :: aa, ii, iexc, bd, bdim, bsta
   integer :: ibat, nbat, bmax, nx, output
   logical :: bg, local

   integer(tensor_standard_int) :: type1
   real(realk), external :: ddot

   ! Timings
   real(realk) :: dtw, ttot
   character(80) :: tlabel

   call time_start_phase(PHASE_WORK,twall=ttot)

   ! Background buffering and local argument
   bg = mem_is_background_buf_init()
   local = set_default_local_argument()
   nx = lsit%input%molecule%nbastAUX
   output = DECinfo%output

   ! get tensors
   call tensor_minit(Co_l, [nb,no], local=local, Ttype=TT_DenseReplicatedTensor, bg=bg, label='FortWrapperCo' )
   call tensor_minit(Cv_l, [nb,nv], local=local, Ttype=TT_DenseReplicatedTensor, bg=bg, label='FortWrapperCv' )
   call tensor_convert(Co_f,  Co_l)
   call tensor_convert(Cv_f,  Cv_l)
   call tensor_assoc(fock,fock_f,[nb,nb],label='FortWrapperFock')


   ! check difference between right and left excitation energies
   ! -----------------------------------------------------------
   do ii=1, nexc
      diff = abs(lexc(ii)-rexc(ii))
      if ( diff > 2.0_realk*DECinfo%ccresp%macroThr ) then
         call lsquit("CC Spectrum: right and left eigenvalue do not agree!!",DECinfo%output)
      end if
   end do

   ! Move to pseudo-canonical basis and get orbital energies
   ! -------------------------------------------------------
   type1=tensor_get_type(t1)
   call tensor_minit(Uo, [no,no], local=local, Ttype=type1, label='normal_Uo' )
   call tensor_minit(Uv, [nv,nv], local=local, Ttype=type1, label='normal_Uv' )
   ! create transformation matrices and get the basis
   call tensor_minit(Co, [nb,no], local=local, Ttype=type1, bg=bg, label='normal_Co' )
   call tensor_minit(Cv, [nb,nv], local=local, Ttype=type1, bg=bg, label='normal_Cv' )
   ! get the fock matrix blocks
   call tensor_minit(foo, [no,no], local=local, Ttype=type1, bg=bg, label='normal_foo' )
   call tensor_minit(fvv, [nv,nv], local=local, Ttype=type1, bg=bg, label='normal_fvv' )
   call tensor_minit(fvo, [nv,no], local=local, Ttype=type1, label='normal_fvo' )
   call tensor_minit(fov, [no,nv], local=local, Ttype=type1, label='normal_fov' )

   call ccsolver_get_basis(local,.false.,fock,Co_l,Cv_l,Uo,Uv,Co,Cv,foo,fvv,fov,fvo)
   call tensor_free(Cv_l)
   call tensor_free(Co_l)

   ! get orbital energies
   call mem_alloc(eocc,no,"ricc2 normal eocc")
   call mem_alloc(evir,nv,"ricc2 normal evir")
   do ii = 1, no; eocc(ii) = tensor_get_elm(foo,[ii,ii]); enddo
   do aa = 1, nv; evir(aa) = tensor_get_elm(fvv,[aa,aa]); enddo
   call tensor_free(foo)
   call tensor_free(fvv)
   call tensor_free(fov)
   call tensor_free(fvo)


   ! get T1-transformed quantities
   ! -----------------------------
   call ccsolver_trafo_basis(Uo,Uv,t1,.true.)
   do iexc=1,nexc
      call ccsolver_trafo_basis(Uo,Uv,r1(iexc),.true.)
      call ccsolver_trafo_basis(Uo,Uv,l1(iexc),.true.)
   end do
   call tensor_minit(xv,[nb,nv],local=local,Ttype=type1,bg=bg,label='xv_normal')
   call tensor_minit(yo,[nb,no],local=local,Ttype=type1,bg=bg,label='yo_normal')
   call tensor_minit(t1fock,[nb,nb],local=local,Ttype=type1,bg=bg,label='t1fock_normal')
   call get_t1_matrices(lsit,t1,Co,Cv,yo,xv,fock,t1fock,.true.)
   call tensor_free(t1fock) ! not needed here
   call tensor_deassoc(fock)



   ! t1tmp[i,a] <= t1[a,i] (reordering)
   call mem_alloc(t1tmp,no,nv,"ricc2 normal t1tmp")
   call array_reorder_2d(1.0_realk,t1%p%p,nv,no,[2,1],0.0_realk,t1tmp)
   call mem_alloc(r1tmp,no,nv,"ricc2 normal r1tmp")
   call mem_alloc(l1tmp,no,nv,"ricc2 normal l1tmp")


   ! get Bov and Bvo integrals
   ! -------------------------
   call get_ricc2_integrals(nx,nb,no,nv,co%p%p,yo%p%p,cv%p%p,xv%p%p,Bvo,Bov,lsit)


   call mem_alloc(xbv,nb,nv,"ricc2 normal xbv")
   call mem_alloc(ybv,nb,nv,"ricc2 normal ybv")
   call mem_alloc(xbo,nb,no,"ricc2 normal xbo")
   call mem_alloc(ybo,nb,no,"ricc2 normal ybo")
   call mem_alloc(tfov,no,nv,"ricc2 normal tfov")
   call mem_alloc(interQ,nx,"ricc2 normal interQ")

   ! print info
   ! ----------
   write(output,'(//,x,a)')  "Normalize vectors such that <L|R> = 1 and <R|R> = 1"

   write(output,'(/,3x,a)') " State      E [eV]      % singles     w. time [min] "
   write(output,'(3x,a)')   "----------------------------------------------------"

   ! LOOP OVER FREQUENCIES
   ! =====================
   freq_loop: do iexc=1,nexc

      call time_start_phase(PHASE_WORK,dt=dtw)

      ! r1tmp[i,a] <= r1[a,i] (reordering)
      call array_reorder_2d(1.0_realk,r1(iexc)%p%p,nv,no,[2,1],0.0_realk,r1tmp)

      ! l1tmp[i,a] <= l1[a,i] (reordering)
      call array_reorder_2d(1.0_realk,l1(iexc)%p%p,nv,no,[2,1],0.0_realk,l1tmp)

      ! Get b1 transformation matrices
      ! ------------------------------
      call get_b1_transformation_matrices_right(nb,no,nv,r1(iexc)%p%p,Co%p%p,Cv%p%p,xbv,ybo)
      call get_b1_transformation_matrices_left(nb,no,nv,l1(iexc)%p%p,xv%p%p,yo%p%p,xbo,ybv)


      call get_b1_ricc2_integrals_right(nx,nb,no,nv,Bbar1_vo,xbv,yo%p%p,Bbar2_vo,xv%p%p,ybo,lsit)
      call get_b1_ricc2_integrals_left(nx,nb,no,nv,Bbar1_ov,xbo,cv%p%p,Bbar2_ov,co%p%p,ybv,lsit)


      call get_x1trans_mo_fock(nx,nb,no,nv,t1tmp,interQ,Bov,tfov)

      ! Batch over occupied index I
      ! ===========================
      call get_ricc2_doubles_batch_dim(nx,no,nv,nb,w1size,w2size,bdim,no,6)
      call mem_alloc(r2,w2size,"ricc2 normal r2")
      call mem_alloc(l2,w2size,"ricc2 normal l2")
      call mem_alloc(w1,w1size,"ricc2 normal w1")
      nrm2 = 0.0_realk
      nrm4 = 0.0_realk

      nbat=(no-1)/bdim + 1 ! number of batches
      bd = bdim ! batch dimension
      bsta = 1  ! starting index in full space
      BatchI: do ibat=1,nbat

         if (ibat==nbat) bd = no - bdim*(nbat-1) ! dimension of last batch

         ! get right excitation doubles amplitudes
         ! --------------------------------------
         call get_batched_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=4,w1=w1,w2=r2, &
            & excit=rexc(iexc),Bvo=Bvo,Bbar1_vo=Bbar1_vo,Bbar2_vo=Bbar2_vo,twocme=.false.)

         ! get left excitation doubles amplitudes
         ! --------------------------------------
         call get_batched_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=5,w1=w1,w2=l2, &
            & excit=rexc(iexc),b1=l1tmp,fov=tfov,Bov=Bov,Bbar1_ov=Bbar1_ov,Bbar2_ov=Bbar2_ov)

         ! The half factor on the doubles part is there to be consistent
         ! with the response equations in which the doubles R2 are also
         ! contracted with a factor half
         nrm2 = nrm2 + 0.5_realk*ddot(nv*bd*nv*no,r2,1,l2,1)
         nrm4 = nrm4 + 0.5_realk*ddot(nv*bd*nv*no,r2,1,r2,1)

         bsta = bsta + bd ! starting index for next iteration

      end do BatchI


      ! normalize excitation vectors
      ! ----------------------------
      nrm1 = ddot(nv*no,r1tmp,1,l1tmp,1) 
      nrm3 = ddot(nv*no,r1tmp,1,r1tmp,1)
      ! scaling for right vectors to satisfy:  R^T R = 1
      facr = 1.0_realk/( dsqrt(nrm3 + nrm4) ) 
      call tensor_scale(r1(iexc), facr)

      facl = 1.0_realk/( facr*(nrm1 + nrm2) )
      call tensor_scale(l1(iexc), facl)

      ! print info
      ! ----------
      singles = 1.0e2_realk*nrm1/(nrm1+nrm2)
      call time_start_phase(PHASE_WORK,dt=dtw)
      write(output,'(3x,i4,f14.5,2f14.2)') iexc, rexc(iexc)*hartree_to_eV, singles, dtw/60.0_realk

      ! deallocate transformed integrals
      ! --------------------------------
      call mem_dealloc(Bbar1_vo)
      call mem_dealloc(Bbar2_vo)
      call mem_dealloc(Bbar1_ov)
      call mem_dealloc(Bbar2_ov)
      call mem_dealloc(w1)
      call mem_dealloc(r2)
      call mem_dealloc(l2)
   end do freq_loop


   ! transform quantities back to the local basis
   ! --------------------------------------------
   call ccsolver_trafo_basis(Uo,Uv,t1,.false.)
   do iexc=1,nexc
      call ccsolver_trafo_basis(Uo,Uv,r1(iexc),.false.)
      call ccsolver_trafo_basis(Uo,Uv,l1(iexc),.false.)
   end do

   ! free everything
   ! ---------------
   call mem_dealloc(t1tmp)
   call mem_dealloc(r1tmp)
   call mem_dealloc(l1tmp)
   call mem_dealloc(Bov)
   call mem_dealloc(Bvo)
   call mem_dealloc(eocc)
   call mem_dealloc(evir)
   call mem_dealloc(interQ)
   call mem_dealloc(ybo)
   call mem_dealloc(xbv)
   call mem_dealloc(ybv)
   call mem_dealloc(xbo)
   call mem_dealloc(tfov)

   call tensor_free(yo)
   call tensor_free(xv)
   call tensor_free(Co)
   call tensor_free(Cv)
   call tensor_free(Uo)
   call tensor_free(Uv)

   call time_start_phase(PHASE_WORK,ttot=ttot)
   write(output,'(/,x,a,f14.2,a)') "RICC2: <L|R> normalization: ",ttot/60.0_realk," min."
   
end subroutine ricc2_normalize_excitation_vectors


!> Calculate CC2 natural transition orbitals using (doubles information)
!> November 2016
!> Pablo Baudin
subroutine ricc2_nto_and_dens(nb,no,nv,nexc,t1,r1,exc,fock_f,Co_f,Cv_f,lsit)

  implicit none

  !> orbital dimensions and number of states
  integer, intent(in) :: nb, no, nv, nexc
  !> singles ground states, right and left excitation amplitudes
  type(tensor), intent(inout) :: t1, r1(nexc)
  !> right excitation energies
  real(realk), intent(in) :: exc(nexc)
  !> ao fock matrix
  real(realk), intent(in), target :: fock_f(nb,nb)
  !> transformation matrices to local basis
  real(realk), intent(in), target :: Co_f(nb,no), Cv_f(nb,nv)
  !> LS item with information needed for integrals
  type(lsitem), intent(inout) :: lsit

  !> Local variables
  !  ---------------
  !
  !> 3-center integral array
  real(realk), pointer :: Bvo(:,:,:), Bov(:,:,:), r2(:), l2(:)
  real(realk), pointer :: Bbar1_vo(:,:,:), Bbar2_vo(:,:,:)

  ! Other stuff
  type(tensor) :: Uo, Uv, Co, Cv, yo, xv
  type(tensor) :: foo, fov, fvo, fvv, t1fock
  type(tensor) :: fock, Co_l, Cv_l
  real(realk), pointer :: ybo(:,:), xbv(:,:), xbo(:,:), ybv(:,:)
  real(realk), pointer :: eocc(:), evir(:),foo_tmp(:,:),fvv_tmp(:,:)
  real(realk), pointer :: w1(:), r1tmp(:)
  real(realk), pointer :: denso(:,:), densv(:,:), dtmp(:,:)
  integer(kind=long) :: w1size, w2size

  real(realk) :: facr, facl, nrm1, nrm2, nrm3, nrm4, diff, singles
  integer :: aa, ii, iexc, bd, bdim, bsta
  integer :: ibat, nbat, bmax, nx, output
  logical :: bg, local

  integer(tensor_standard_int) :: type1
  real(realk), external :: ddot
  integer :: pos1, pos2, i,j,k,a,b,c

  ! Timings
  real(realk) :: dtw, ttot
  character(80) :: tlabel

  call time_start_phase(PHASE_WORK,twall=ttot)

  ! Background buffering and local argument
  bg = mem_is_background_buf_init()
  local = set_default_local_argument()
  nx = lsit%input%molecule%nbastAUX
  output = DECinfo%output

  ! get tensors
  call tensor_minit(Co_l, [nb,no], local=local, Ttype=TT_DenseReplicatedTensor, bg=bg, label='FortWrapperCo' )
  call tensor_minit(Cv_l, [nb,nv], local=local, Ttype=TT_DenseReplicatedTensor, bg=bg, label='FortWrapperCv' )
  call tensor_convert(Co_f,  Co_l)
  call tensor_convert(Cv_f,  Cv_l)
  call tensor_assoc(fock,fock_f,[nb,nb],label='FortWrapperFock')


  ! Move to pseudo-canonical basis and get orbital energies
  ! -------------------------------------------------------
  type1=tensor_get_type(t1)
  call tensor_minit(Uo, [no,no], local=local, Ttype=type1, label='normal_Uo' )
  call tensor_minit(Uv, [nv,nv], local=local, Ttype=type1, label='normal_Uv' )
  ! create transformation matrices and get the basis
  call tensor_minit(Co, [nb,no], local=local, Ttype=type1, bg=bg, label='normal_Co' )
  call tensor_minit(Cv, [nb,nv], local=local, Ttype=type1, bg=bg, label='normal_Cv' )
  ! get the fock matrix blocks
  call tensor_minit(foo, [no,no], local=local, Ttype=type1, bg=bg, label='normal_foo' )
  call tensor_minit(fvv, [nv,nv], local=local, Ttype=type1, bg=bg, label='normal_fvv' )
  call tensor_minit(fvo, [nv,no], local=local, Ttype=type1, label='normal_fvo' )
  call tensor_minit(fov, [no,nv], local=local, Ttype=type1, label='normal_fov' )

  call ccsolver_get_basis(local,.false.,fock,Co_l,Cv_l,Uo,Uv,Co,Cv,foo,fvv,fov,fvo)
  call tensor_free(Cv_l)
  call tensor_free(Co_l)

  ! get orbital energies
  call mem_alloc(eocc,no,"ricc2 normal eocc")
  call mem_alloc(evir,nv,"ricc2 normal evir")
  do ii = 1, no 
     eocc(ii) = tensor_get_elm(foo,[ii,ii])
  enddo
  do aa = 1, nv 
     evir(aa) = tensor_get_elm(fvv,[aa,aa]) 
  enddo
  call tensor_free(foo)
  call tensor_free(fvv)
  call tensor_free(fov)
  call tensor_free(fvo)


  ! get T1-transformed quantities
  ! -----------------------------
  call ccsolver_trafo_basis(Uo,Uv,t1,.true.)
  do iexc=1,nexc
     call ccsolver_trafo_basis(Uo,Uv,r1(iexc),.true.)
  end do
  call tensor_minit(xv,[nb,nv],local=local,Ttype=type1,bg=bg,label='xv_normal')
  call tensor_minit(yo,[nb,no],local=local,Ttype=type1,bg=bg,label='yo_normal')
  call tensor_minit(t1fock,[nb,nb],local=local,Ttype=type1,bg=bg,label='t1fock_normal')
  call get_t1_matrices(lsit,t1,Co,Cv,yo,xv,fock,t1fock,.true.)
  call tensor_free(t1fock) ! not needed here
  call tensor_deassoc(fock)


  ! get Bov and Bvo integrals
  ! -------------------------
  call get_ricc2_integrals(nx,nb,no,nv,co%p%p,yo%p%p,cv%p%p,xv%p%p,Bvo,Bov,lsit)
  call mem_dealloc(Bov)

  call mem_alloc(xbv,nb,nv,"ricc2 normal xbv")
  call mem_alloc(ybo,nb,no,"ricc2 normal ybo")

  call mem_alloc(denso,no,no)
  call mem_alloc(densv,nv,nv)

  ! LOOP OVER FREQUENCIES
  ! =====================
  freq_loop: do iexc=1,nexc

     denso = 0.0_realk
     densv = 0.0_realk


     call time_start_phase(PHASE_WORK,dt=dtw)


     ! Get b1 transformation matrices
     ! ------------------------------
     call get_b1_transformation_matrices_right(nb,no,nv,r1(iexc)%p%p,Co%p%p,Cv%p%p,xbv,ybo)

     call get_b1_ricc2_integrals_right(nx,nb,no,nv,Bbar1_vo,xbv,yo%p%p,Bbar2_vo,xv%p%p,ybo,lsit)

     ! Batch over occupied index I
     ! ===========================
     call get_ricc2_doubles_batch_dim(nx,no,nv,nb,w1size,w2size,bdim,no,6)
     call mem_alloc(r2,w2size,"ricc2 normal r2")
     call mem_alloc(w1,w1size,"ricc2 normal w1")

     ! get density matrices (virtual part => batch over occupied orbs)
     ! ---------------------------------------------------------------
     nbat=(no-1)/bdim + 1 ! number of batches
     bd = bdim ! batch dimension
     bsta = 1  ! starting index in full space
     BatchI2: do ibat=1,nbat

        if (ibat==nbat) bd = no - bdim*(nbat-1) ! dimension of last batch

        ! get right excitation doubles amplitudes
        ! --------------------------------------
        call get_batched_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=4,w1=w1,w2=r2, &
             & excit=exc(iexc),Bvo=Bvo,Bbar1_vo=Bbar1_vo,Bbar2_vo=Bbar2_vo,twocme=.false.)

        r1tmp => r1(iexc)%p%p

        call mem_TurnONThread_Memory()
        ! get doubles contributions to density matrices
        !$OMP PARALLEL DEFAULT(NONE) PRIVATE(a,b,i,j,c,pos1,pos2,dtmp) &
        !$OMP SHARED(nv,no,bd,bsta,r1tmp,r2,densv)
        call init_threadmemvar()
        call mem_alloc(dtmp,nv,nv)
        dtmp = 0.0_realk
        !$OMP DO
        do b=1,nv
           do a=1,nv
              do i=1,bd
                 do j=1,no
                    do c=1,nv
                       pos1 = a + (i-1)*nv + (c-1)*nv*bd + (j-1)*nv*bd*nv
                       pos2 = b + (i-1)*nv + (c-1)*nv*bd + (j-1)*nv*bd*nv
                       dtmp(a,b) = dtmp(a,b) + 0.5_realk*r2(pos1)*r2(pos2)
                    end do
                 end do
                 pos1 = a + (bsta + i - 2)*nv
                 pos2 = b + (bsta + i - 2)*nv
                 dtmp(a,b) = dtmp(a,b) + r1tmp(pos1)*r1tmp(pos2)
              end do
           end do
        end do
        !$OMP END DO

        ! Update virtual density matrix
        !$OMP CRITICAL
        do b=1,nv
           do a=1,nv
              densv(a,b) = densv(a,b) + dtmp(a,b)
           end do
        end do
        !$OMP END CRITICAL
        call mem_dealloc(dtmp)
        call collect_thread_memory()
        !$OMP END PARALLEL
        call mem_TurnOffThread_Memory()


        bsta = bsta + bd ! starting index for next iteration

     end do BatchI2


     call mem_dealloc(r2)
     call mem_dealloc(w1)
     call get_ricc2_doubles_batch_dim(nx,no,nv,nb,w1size,w2size,bdim,nv,7)
     call mem_alloc(r2,w2size,"ricc2 normal r2")
     call mem_alloc(w1,w1size,"ricc2 normal w1")
     ! get density matrices (occupied part => batch over virtual orbs)
     ! ---------------------------------------------------------------
     nbat=(nv-1)/bdim + 1 ! number of batches
     bd = bdim ! batch dimension
     bsta = 1  ! starting index in full space
     BatchA: do ibat=1,nbat

        if (ibat==nbat) bd = nv - bdim*(nbat-1) ! dimenstion of last batch

        ! get right excitation doubles amplitudes
        ! ---------------------------------------
        call get_batched_vir_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=4,w1=w1,w2=r2, &
             & excit=exc(iexc),Bvo=Bvo,Bbar1_vo=Bbar1_vo,Bbar2_vo=Bbar2_vo,twocme=.false.)

        call mem_TurnONThread_Memory()
        ! get doubles contributions to density matrices
        !$OMP PARALLEL DEFAULT(NONE) PRIVATE(a,b,i,j,k,pos1,pos2,dtmp) &
        !$OMP SHARED(nv,no,bd,bsta,r1tmp,r2,denso)
        call init_threadmemvar()
        call mem_alloc(dtmp,no,no)
        dtmp = 0.0_realk
        !$OMP DO
        do j=1,no
           do i=1,no
              do a=1,bd
                 do b=1,nv
                    do k=1,no
                       pos1 = a + (i-1)*bd + (b-1)*bd*no + (k-1)*bd*no*nv
                       pos2 = a + (j-1)*bd + (b-1)*bd*no + (k-1)*bd*no*nv
                       dtmp(i,j) = dtmp(i,j) + 0.5_realk*r2(pos1)*r2(pos2)
                    end do
                 end do
                 pos1 = bsta + a - 1 + (i-1)*nv
                 pos2 = bsta + a - 1 + (j-1)*nv
                 dtmp(i,j) = dtmp(i,j) + r1tmp(pos1)*r1tmp(pos2)
              end do
           end do
        end do
        !$OMP END DO

        ! Update virtual density matrix
        !$OMP CRITICAL
        do j=1,no
           do i=1,no
              denso(i,j) = denso(i,j) + dtmp(i,j)
           end do
        end do
        !$OMP END CRITICAL
        call mem_dealloc(dtmp)
        call collect_thread_memory()
        !$OMP END PARALLEL
        call mem_TurnOffThread_Memory()

        bsta = bsta + bd ! starting index for next iteration

     end do BatchA

     ! get and store NTOs to disk
     ! --------------------------
     call get_and_store_ricc2_ntos(iexc,no,nv,nb,denso,densv,Co%p%p,Cv%p%p)

     ! deallocate transformed integrals
     ! --------------------------------
     call mem_dealloc(Bbar1_vo)
     call mem_dealloc(Bbar2_vo)
     call mem_dealloc(w1)
     call mem_dealloc(r2)
  end do freq_loop


  ! transform quantities back to the local basis
  ! --------------------------------------------
  call ccsolver_trafo_basis(Uo,Uv,t1,.false.)
  do iexc=1,nexc
     call ccsolver_trafo_basis(Uo,Uv,r1(iexc),.false.)
  end do

  ! free everything
  ! ---------------
  call mem_dealloc(denso)
  call mem_dealloc(densv)
  call mem_dealloc(Bvo)
  call mem_dealloc(eocc)
  call mem_dealloc(evir)
  call mem_dealloc(ybo)
  call mem_dealloc(xbv)

  call tensor_free(yo)
  call tensor_free(xv)
  call tensor_free(Co)
  call tensor_free(Cv)
  call tensor_free(Uo)
  call tensor_free(Uv)

end subroutine ricc2_nto_and_dens



! **********************************************************************
! KKHACK - old stuff, remove this routine if new approach works!!!!
! **********************************************************************
!> Calculate natural transition orbitals using density matrices with
!> CCS information, but also some CC2-like terms.     
!> November 2016
!> Kasper Kristensen
subroutine riCISDp_nto_and_dens_old(nb,no,nv,nexc,r1,exc,fock,Co,Cv,lsit)

  implicit none

  !> orbital dimensions and number of states
  integer, intent(in) :: nb, no, nv, nexc
  !> right singles excitation amplitudes
  type(tensor), intent(inout) :: r1(nexc)
  !> right excitation energies
  real(realk), intent(in) :: exc(nexc)
  !> ao fock matrix
  real(realk), intent(in), target :: fock(nb,nb)
  !> transformation matrices to local basis
  real(realk), intent(in), target :: Co(nb,no), Cv(nb,nv)
  !> LS item with information needed for integrals
  type(lsitem), intent(inout) :: lsit

  !> Local variables
  real(realk), pointer :: Lo(:,:), Lv(:,:),CoCCS(:,:),CvCCS(:,:)
  real(realk), pointer :: eocc(:), evir(:),foo_tmp(:,:),fvv_tmp(:,:)
  real(realk), pointer :: r1tmp(:),Uo(:,:),Uv(:,:),tmp(:,:)
  real(realk), pointer :: denso(:,:), densv(:,:),eivalo(:),eivalv(:), R1CCS(:,:)
  real(realk), pointer :: LfCr(:,:,:), CfLr(:,:,:), CfCr(:,:,:), &
       & LrCf(:,:,:), CrLf(:,:,:), CrCf(:,:,:)
  real(realk), pointer :: vir_int(:), occ_int(:), R2vir(:), R2occ(:),densv_tmp(:,:),denso_tmp(:,:)
  integer :: iexc, P,ooff,voff,output,aa,ii,nx
  real(realk), external :: ddot
  integer :: pos1, i,j,k,a,b,c,noRED,nvRED,nMIN
  real(realk) :: dtw, tw1,tw2,omega
  character(80) :: tlabel
  real(realk), pointer :: XLC(:,:,:), XCL(:,:,:), XCC(:,:,:)

  call time_start_phase(PHASE_WORK,twall=tw1)

  ! Init stuff and allocate
  nx = lsit%input%molecule%nbastAUX
  output = DECinfo%output
  call mem_alloc(Lo,nb,no,"ricc2 normal Lo")
  call mem_alloc(Lv,nb,nv,"ricc2 normal Lv")
  call mem_alloc(denso,no,no)
  call mem_alloc(densv,nv,nv)
  call mem_alloc(CoCCS,nb,no)
  call mem_alloc(CvCCS,nb,nv)
  call mem_alloc(R1CCS,nv,no)
  call mem_alloc(eocc,no,"ricc2 normal eocc")
  call mem_alloc(evir,nv,"ricc2 normal evir")


  ! LOOP OVER FREQUENCIES
  ! =====================
  freq_loop: do iexc=1,nexc

     ! Excitation energy
     omega = exc(iexc)


     ! Tranform to CCS-NTO basis
     ! *************************

     ! Get density matrices in current basis
     ! -------------------------------------

     ! CCS singles vector
     r1tmp => r1(iexc)%p%p
     ! Make copy of R1 
     pos1=0
     do i=1,no
        do a=1,nv
           pos1=pos1+1
           R1CCS(a,i) = r1tmp(pos1)
        end do
     end do
     denso = 0.0_realk
     densv = 0.0_realk
     ! CCS virtual density matrix
     call dec_simple_dgemm(nv,no,nv,R1tmp,R1CCS,densv,'n','t')
     ! CCS occupied density matrix
     call dec_simple_dgemm(no,nv,no,R1tmp,R1CCS,denso,'t','n')

     ! Get eigenvalues and eigenvectors of CCS density matrices
     call mem_alloc(Uo,no,no)
     call mem_alloc(eivalo,no)
     call solve_eigenvalue_problem_unitoverlap(no,denso,eivalo,Uo)
     call mem_alloc(Uv,nv,nv)
     call mem_alloc(eivalv,nv)
     call solve_eigenvalue_problem_unitoverlap(nv,densv,eivalv,Uv)

     ! Transforming to CCS-NTO basis
     ! -----------------------------

     ! Density matrices
     denso=0.0_realk
     densv=0.0_realk
     do i=1,no
        denso(i,i) = eivalo(i)
     end do
     do i=1,nv
        densv(i,i) = eivalv(i)
     end do


     ! Transform occ and virt MOs to CCS-NTO basis
     call dec_simple_dgemm(nb,no,no,Co,Uo,CoCCS,'n','n')
     call dec_simple_dgemm(nb,nv,nv,Cv,Uv,CvCCS,'n','n')

     ! Transform R1 singles vector to CCS-NTO basis
     call mem_alloc(tmp,nv,no)
     call dec_simple_dgemm(nv,nv,no,Uv,R1tmp,tmp,'t','n')  ! virtual index
     call dec_simple_dgemm(nv,no,no,tmp,Uo,R1CCS,'n','n')  ! occupied index
     call mem_dealloc(tmp)
     call mem_dealloc(Uo)
     call mem_dealloc(Uv)
     nullify(R1tmp)

     ! Calculate R1-transformed transformation matrices in CCS-NTO basis
     ! Lv[alpha;a] <= - Co[alpha;i] R1[a;i]^T 
     ! Lo[alpha;i] <=   Cv[alpha;a] R1[a;i] 
     call get_b1_transformation_matrices_right(nb,no,nv,R1CCS,CoCCS,CvCCS,Lv,Lo)

     ! Diagonal occ-occ and virt-virt Fock matrix elements in CCS-NTO basis
     call mem_alloc(foo_tmp,no,no)
     call dec_simple_basis_transform1(nb,no,CoCCS,fock,foo_tmp)
     do ii = 1, no 
        eocc(ii) = foo_tmp(ii,ii)
     enddo
     call mem_dealloc(foo_tmp)
     call mem_alloc(fvv_tmp,nv,nv)
     call dec_simple_basis_transform1(nb,nv,CvCCS,fock,fvv_tmp)
     do aa = 1, nv 
        evir(aa) = fvv_tmp(aa,aa)
     enddo
     call mem_dealloc(fvv_tmp)


     ! Screening - only conside occ and virt orbitals in CCS-NTO basis with "large" eigenvalues
     ! ----------------------------------------------------------------------------------------

     ! Number of occupied/virtual orbitals to include in summation for doubles contribution 
     ! to density matrix
     noRED=0
     do i=1,no
        if(eivalo(i) > DECinfo%lofex%ccsnto_thr) then
           noRED=noRED+1
        end if
     end do
     nvRED=0
     do i=1,nv
        if(eivalv(i) > DECinfo%lofex%ccsnto_thr) then
           nvRED=nvRED+1
        end if
     end do

     ! Minimum number of occupied/virtual orbitals to ensure nonzero eigenvalues
     nMIN = ceiling( abs(nv-no)**(1.0_realk/3.0_realk) )

     ! Sanity check to ensure that we have included enough
     if(nvRED<nMIN) then
        write(DECinfo%output,*) 'WARNING: Increasing nRED from ',  nvRED, ' to ', nMIN
        nvRED = nMIN
        noRED = nMIN
     end if
     nvred=nv

     write(DECinfo%output,'(1X,a,2i10)') 'LOFEX: Number of occ/virt CIS(Dp)-NTOS: ', noRED,nvRED
     write(DECinfo%output,'(1X,a,2i10)') 'LOFEX: CIS(Dp)-NTOS (V^2 O)red + V / O ', &
          & nvRED*nvRED*noRED+nv, no
     write(DECinfo%output,'(1X,a,2i10)') 'LOFEX: CIS(Dp)-NTOS (O^2 V)red + O / V ', &
          & noRED*noRED*nvRED+no, nv

     do i=1,no
        write(DECinfo%output,'(1X,a,2i8,F18.8)') 'CCS eival: state,idx,valocc',iexc,i,eivalo(i)
     end do
     do i=1,nv
        write(DECinfo%output,'(1X,a,2i8,F18.8)') 'CCS eival: state,idx,valvir',iexc,i,eivalv(i)
     end do
     call mem_dealloc(eivalo)
     call mem_dealloc(eivalv)

     ! Offsets for reduced occ and virt spaces
     ooff=no-noRED
     voff=nv-nvRED

     ! Get integrals (see notation in get_riCISDp_integrals)
     call get_riCISDp_integrals_old(nx,nb,no,nv,noRED,nvRED,CoCCS,CvCCS,Lo,Lv,&
          & LfCr, CfLr, CfCr,LrCf, CrLf, CrCf,lsit)

!!$     call get_riCISDp_integrals(nx,nb,no,nv,noRED,CoCCS,CvCCS,Lo,Lv,XLC, XCL, XCC,lsit)
!!$
!!$     do P=1,nx
!!$        do i=1,no
!!$           do a=1,nv
!!$              write(DECinfo%output,'(a,3i6,3F18.8)') 'XLC',P,i,a, XLC(P,i,a), CfLr(P,a,i),XLC(P,i,a)-CfLr(P,a,i)
!!$           end do
!!$        end do
!!$     end do
!!$
!!$     do P=1,nx
!!$        do i=1,no
!!$           do a=1,nv
!!$              write(DECinfo%output,'(a,3i6,3F18.8)') 'XCL',P,i,a, XCL(P,i,a), LfCr(P,a,i),XCL(P,i,a)-LfCr(P,a,i)
!!$           end do
!!$        end do
!!$     end do
!!$
!!$
!!$     do P=1,nx
!!$        do i=1,no
!!$           do a=1,nv
!!$              write(DECinfo%output,'(a,3i6,3F18.8)') 'XCC',P,i,a, XCC(P,i,a), CfCr(P,a,i),XCC(P,i,a)-CfCr(P,a,i)
!!$           end do
!!$        end do
!!$     end do


     ! Add doubles contribution to virt-virt density matrix
     ! ****************************************************
     call mem_TurnONThread_Memory()
     !$OMP PARALLEL DEFAULT(NONE) PRIVATE(a,b,i,j,c,P,vir_int,R2vir,densv_tmp) &
     !$OMP SHARED(ooff,voff,nx,nv,noRED,nvRED,densv,LfCr,CfLr,CfCr,eocc,evir,omega)
     call init_threadmemvar()
     call mem_alloc(vir_int,nv)
     call mem_alloc(R2vir,nv)
     call mem_alloc(densv_tmp,nv,nv)
     densv_tmp=0.0_realk
     !$OMP DO 
     do i=1,noRED
        do j=1,noRED
           do c=1,nvRED

              ! Generate doubles vector R_ij^ac for all "a" and fixed (i,j,c)
              ! -------------------------------------------------------------
              do a=1,nv

                 ! Calculate barred integral ( a i | c j) for all "a" and the given (i,j,c)
                 ! (a i | c j) = (-a i | c j) + (a -i | c j) + (a i | -c j) + ( a i | c -j)
                 vir_int(a) = 0.0_realk
                 do P=1,nx
                    vir_int(a) = vir_int(a) + LfCr(P,a,i)*CfCr(P,voff+c,j) &
                         & + CfLr(P,a,i)*CfCr(P,voff+c,j) &
                         & + CfCr(P,a,i)*LfCr(P,voff+c,j) &
                         & + CfCr(P,a,i)*CfLr(P,voff+c,j) 
                 end do

                 ! Get approximate doubles excitation vector R_ij^ac by dividing by 
                 ! Fock elements and exc. energy
                 R2vir(a)=vir_int(a) / (eocc(ooff+i) -evir(a) +eocc(ooff+j) -evir(voff+c) +omega )
              end do

              ! Doubles contribution to density matrix 
              do b=1,nv
                 do a=1,nv
                    densv_tmp(a,b) = densv_tmp(a,b) + 0.5_realk * R2vir(a)*R2vir(b)
                 end do
              end do

           end do
        end do
     end do
     !$OMP END DO

     ! Update virtual density matrix
     !$OMP CRITICAL
     do b=1,nv
        do a=1,nv
           densv(a,b) = densv(a,b) + densv_tmp(a,b)
        end do
     end do
     !$OMP END CRITICAL

     call mem_dealloc(vir_int)
     call mem_dealloc(R2vir)
     call mem_dealloc(densv_tmp)
     call collect_thread_memory()
     !$OMP END PARALLEL
     call mem_TurnOffThread_Memory()





     ! Add doubles contribution to occ-occ density matrix
     ! ****************************************************

     call mem_TurnONThread_Memory()
     !$OMP PARALLEL DEFAULT(NONE) PRIVATE(a,b,i,j,k,P,occ_int,R2occ,denso_tmp) &
     !$OMP SHARED(ooff,voff,nx,no,noRED,nvRED,denso,LrCf,CrLf,CrCf,eocc,evir,omega)
     call init_threadmemvar()
     call mem_alloc(occ_int,no)
     call mem_alloc(R2occ,no)
     call mem_alloc(denso_tmp,no,no)
     denso_tmp=0.0_realk
     !$OMP DO
     do k=1,noRED
        do b=1,nvRED
           do a=1,nvRED

              ! Generate doubles vector R_ik^ab for all "i" and fixed (a,b,k)
              ! -------------------------------------------------------------
              do i=1,no

                 ! Calculate barred integral ( a i | b k) for all "i" and the given (a,b,k)
                 ! (a i | b k) = (-a i | b k) + (a -i | b k) + (a i | -b k) + (a i | b -k)
                 occ_int(i) = 0.0_realk
                 do P=1,nx
                    occ_int(i) = occ_int(i) + LrCf(P,a,i)*CrCf(P,b,ooff+k) &
                         & + CrLf(P,a,i)*CrCf(P,b,ooff+k) &
                         & + CrCf(P,a,i)*LrCf(P,b,ooff+k) &
                         & + CrCf(P,a,i)*CrLf(P,b,ooff+k)
                 end do

                 ! Get approximate doubles excitation vector R_ik^ab by dividing by 
                 ! Fock elements and exc. energy
                 R2occ(i)=occ_int(i) / (eocc(i) -evir(voff+a) +eocc(ooff+k) -evir(voff+b) +omega )
              end do

              ! Doubles contribution to density matrix 
              do j=1,no
                 do i=1,no
                    denso_tmp(i,j) = denso_tmp(i,j) + 0.5_realk * R2occ(i)*R2occ(j)
                 end do
              end do

           end do
        end do
     end do
     !$OMP END DO

     ! Update occupied density matrix
     !$OMP CRITICAL
     do j=1,no
        do i=1,no
!           denso(i,j) = denso(i,j) + denso_tmp(i,j)
        end do
     end do
     !$OMP END CRITICAL    

     call mem_dealloc(occ_int)
     call mem_dealloc(R2occ)
     call mem_dealloc(denso_tmp)
     call collect_thread_memory()
     !$OMP END PARALLEL
     call mem_TurnOffThread_Memory()




     ! get and store NTOs to disk
     ! --------------------------
     call get_and_store_ricc2_ntos(iexc,no,nv,nb,denso,densv,CoCCS,CvCCS)

     ! deallocate transformed integrals
     ! --------------------------------
     call mem_dealloc(LfCr)
     call mem_dealloc(CfLr)
     call mem_dealloc(CfCr)
     call mem_dealloc(LrCf)
     call mem_dealloc(CrLf)
     call mem_dealloc(CrCf)

  end do freq_loop



  ! free everything
  ! ---------------
  call mem_dealloc(Lo)
  call mem_dealloc(Lv)
  call mem_dealloc(denso)
  call mem_dealloc(densv)
  call mem_dealloc(CoCCS)
  call mem_dealloc(CvCCS)
  call mem_dealloc(R1CCS)
  call mem_dealloc(eocc)
  call mem_dealloc(evir)

  call time_start_phase(PHASE_WORK,twall=tw2)
  dtw = tw2-tw1
  write(output,'(x,a,F10.2)') "LOFEX: CCS-NTO wall-time (min.) =",dtw/60.0_realk

end subroutine riCISDp_nto_and_dens_old



!> Wrapper for riCISDp_nto_and_dens, which reads all relevant information from file
!> (except lsitem).
!> January 2017
!> Kasper Kristensen
subroutine riCISDp_nto_and_dens_from_file(mylsitem)
  implicit none
  !> LSitem
  type(lsitem), intent(inout) :: mylsitem
  integer :: ix,nexc,no,nv,nel,nm,nb,nc,notot,job,funit,nrow,ncol,offset,i
  type(tensor), pointer :: r1(:)
  type(tensor) :: t1
  real(realk),pointer :: exc(:), S(:,:),Ctmp(:,:),C(:,:),Co(:,:),Cv(:,:),fock(:,:)
  logical :: local,bg,all_files_exist
  logical,pointer :: files_exist(:)
  character(len=40) :: filename


  ! Check if files already exist for all requested transitions
  ! **********************************************************
  nexc=DECinfo%ccresp%nexcit  ! # excitation energies
  call mem_alloc(files_exist,nexc)
  files_exist=.false.
  funit = -1
  do ix=1,nexc
     write(filename,'(a,i3.3)') "lofex_cisd_nto.",ix
     inquire(file=filename,exist=files_exist(ix))
  end do
  all_files_exist = all(files_exist)
  call mem_dealloc(files_exist)
  if(all_files_exist .and. DECinfo%DECrestart) then
     call mem_dealloc(files_exist)
     write(DECinfo%output,*) 'Correlated NTOs already exist, no need to calculate them...'
     return
  else
     write(DECinfo%output,*) 'Calculating correlated NTOs from scratch...'
  end if


  ! Init remaining dimenions etc.
  ! *****************************
  nb = get_num_basis_functions(mylsitem) ! basis functions
  nel= get_num_electrons(mylsitem) ! electrons
  notot = nel / 2  ! total occupied orbitals (assumes closed-shell!!!)
  nv = nb - notot ! virtual orbitals
  nc = count_ncore(mylsitem) ! core orbitals
  if(DECinfo%frozencore) then    
     ! Occupied --> only valence
     no = notot - nc
     offset = nc
  else
     ! All occupied
     no = notot
     offset=0
  end if
  nm = no + nv  ! molecular orbitals

  ! Tensor stuff
  bg = mem_is_background_buf_init()
  bg = .false. !FIXME: reactivate bg buffer if needed                                               
  local = set_default_local_argument()

  ! Job=1 --> read ccs_rsp_eigenvecs_ao.restart
  job = 1

  ! Calculate AO overlap matrix
  call mem_alloc(S,nb,nb)
  call II_get_mixed_overlap_full(DECinfo%output,DECinfo%output,MyLsitem%SETTING,&
       & S,nb,nb,AORdefault,AORdefault)

  ! Read AO Fock matrix
  call mem_alloc(fock,nb,nb)
  funit = -1
  call lsopen(funit,'fock.restart','old','unformatted')
  call read_64bit_to_int(funit,nrow)
  call read_64bit_to_int(funit,ncol)
  if (nrow==nb .and. ncol==nb ) then
     read(funit) fock
  else
     call lsquit('riCISDp_nto_and_dens_from_file: Fock dimension mismatch!',-1)
  end if
  call lsclose(funit,'KEEP')

  ! Read canonical MO coefficients
  call mem_alloc(Ctmp,nb,nb)
  funit = -1
  call lsopen(funit,'cmo_orbitals.u','old','unformatted')
  call read_64bit_to_int(funit,nrow)
  call read_64bit_to_int(funit,ncol)

  if (nrow==nb .and. ncol==nb ) then
     read(funit) Ctmp
  else
     call lsquit('riCISDp_nto_and_dens_from_file: C dimension mismatch!',-1)
  end if
  call lsclose(funit,'KEEP')

  ! Copy relevant MO coefficients (no core orbitals for frozen core)
  call mem_alloc(C,nb,nm)
  call mem_alloc(Co,nb,no)
  call mem_alloc(Cv,nb,nv)
  do i=1,no
     C(:,i) = Ctmp(:,offset+i)
     Co(:,i) = Ctmp(:,offset+i)
  end do
  do i=1,nv
     C(:,no+i) = Ctmp(:,notot+i)
     Cv(:,i) = Ctmp(:,notot+i)
  end do
  call mem_dealloc(Ctmp)


  ! Loop over transitions and read CCS excitation vector and exc. energy for each transition
  call mem_alloc(R1,nexc)
  call mem_alloc(exc,nexc)

  do ix=1,nexc
     call tensor_minit(R1(ix),[nv,no],local=local,Ttype=TT_DenseReplicatedTensor,bg=bg,label='r1_ix')
     call lofex_get_MO_excitation_vector(nb,nm,no,nv,S,C,ix,job,R1(ix)%p%p,exc(ix))
  end do
  call mem_dealloc(S)
  call mem_dealloc(C)

  ! Calculate NTOs and save to file
  if(DECinfo%lofex%nto_cisd) then
     ! CIS(D)
     call tensor_minit(t1,[nv,no],local=local,Ttype=TT_DenseReplicatedTensor,bg=bg,label='t1')
     call tensor_zero(t1)      ! Dummy t1
     call ricc2_nto_and_dens(nb,no,nv,nexc,t1,R1,exc,fock,Co,Cv,mylsitem)
     call tensor_free(t1)
  else
     ! CIS(D')
     call riCISDp_nto_and_dens(nb,no,nv,nexc,R1,exc,fock,Co,Cv,mylsitem)
  end if

  do ix=1,nexc
     call tensor_free(r1(ix))
  end do
  call mem_dealloc(r1)
  call mem_dealloc(fock)
  call mem_dealloc(Co)
  call mem_dealloc(Cv)
  call mem_dealloc(exc)

end subroutine riCISDp_nto_and_dens_from_file




!> Calculate natural transition orbitals using density matrices with
!> CCS information, but also some CC2-like terms.     
!> November 2016
!> Kasper Kristensen
subroutine riCISDp_nto_and_dens(nb,no,nv,nexc,r1,exc,fock,CoCAN,CvCAN,lsit)

  implicit none

  !> orbital dimensions and number of states
  integer, intent(in) :: nb, no, nv, nexc
  !> right singles excitation amplitudes
  type(tensor), intent(inout) :: r1(nexc)
  !> right excitation energies
  real(realk), intent(in) :: exc(nexc)
  !> ao fock matrix
  real(realk), intent(in), target :: fock(nb,nb)
  !> transformation matrices to canonical basis
  real(realk), intent(in), target :: CoCAN(nb,no), CvCAN(nb,nv)
  !> LS item with information needed for integrals
  type(lsitem), intent(inout) :: lsit

  !> Local variables
  real(realk), pointer :: LoCAN(:,:), LvCAN(:,:),CoCCS(:,:),CvCCS(:,:),LoCCS(:,:), LvCCS(:,:)
  real(realk), pointer :: eoccCAN(:), evirCAN(:),eoccCCS(:), evirCCS(:),foo_tmp(:,:),fvv_tmp(:,:)
  real(realk), pointer :: r1tmp(:),Uo(:,:),Uv(:,:),tmp(:,:)
  real(realk), pointer :: denso(:,:), densv(:,:),eivalo(:),eivalv(:), R1CCS(:,:)
  real(realk), pointer :: LfCr(:,:,:), CfLr(:,:,:), CfCr(:,:,:), &
       & LrCf(:,:,:), CrLf(:,:,:), CrCf(:,:,:)
  real(realk), pointer :: vir_int(:), occ_int(:), R2vir(:), R2occ(:),densv_tmp(:,:),denso_tmp(:,:)
  integer :: iexc, P,ooff,voff,output,aa,ii,nx
  real(realk), external :: ddot
  integer :: pos1, i,j,k,a,b,c,noRED,nvRED,nMIN
  real(realk) :: dtw, tw1,tw2,omega,thres,sum_occ,scale
  character(80) :: tlabel
  real(realk), pointer :: XLC(:,:,:), XCL(:,:,:), XCC(:,:,:)

  ! Sanity check
  if(no>nv) then
     print *, 'no,nv', no,nv
     call lsquit('riCISDp_nto_and_dens: no cannot be larger than no!',-1)
  end if

  call time_start_phase(PHASE_WORK,twall=tw1)

  ! Init stuff and allocate
  nx = lsit%input%molecule%nbastAUX
  output = DECinfo%output
  call mem_alloc(LoCAN,nb,no,"ricc2 LoCAN")
  call mem_alloc(LvCAN,nb,nv,"ricc2 LvCAN")
  call mem_alloc(LoCCS,nb,no,"ricc2 LoCCS")
  call mem_alloc(LvCCS,nb,nv,"ricc2 LvCCS")
  call mem_alloc(denso,no,no)
  call mem_alloc(densv,nv,nv)
  call mem_alloc(CoCCS,nb,no)
  call mem_alloc(CvCCS,nb,nv)
  call mem_alloc(R1CCS,nv,no)
  call mem_alloc(eoccCAN,no,"ricc2 eoccCAN")
  call mem_alloc(evirCAN,nv,"ricc2 evirCAN")
  call mem_alloc(eoccCCS,no,"ricc2 eoccCCS")
  call mem_alloc(evirCCS,nv,"ricc2 evirCCS")


  ! LOOP OVER FREQUENCIES
  ! =====================
  freq_loop: do iexc=1,nexc

     ! Excitation energy
     omega = exc(iexc)

     ! CCS singles vector (currently in canonical basis)
     r1tmp => r1(iexc)%p%p
     ! Make copy of R1 
     pos1=0
     do i=1,no
        do a=1,nv
           pos1=pos1+1
           R1CCS(a,i) = r1tmp(pos1)
        end do
     end do

     ! Calculate R1-transformed transformation matrices in canonical basis
     ! Lv[alpha;a] <= - Co[alpha;i] R1[a;i]^T 
     ! Lo[alpha;i] <=   Cv[alpha;a] R1[a;i] 
     call get_b1_transformation_matrices_right(nb,no,nv,R1CCS,CoCAN,CvCAN,LvCAN,LoCAN)


     ! Get density matrices in canonical basis
     ! ---------------------------------------

     denso = 0.0_realk
     densv = 0.0_realk
     ! CCS virtual density matrix in canonical basis
     call dec_simple_dgemm(nv,no,nv,R1tmp,R1CCS,densv,'n','t')
     ! CCS occupied density matrix in canonical basis
     call dec_simple_dgemm(no,nv,no,R1tmp,R1CCS,denso,'t','n')

     ! Get eigenvalues and eigenvectors of CCS density matrices
     call mem_alloc(Uo,no,no)
     call mem_alloc(eivalo,no)
     call solve_eigenvalue_problem_unitoverlap(no,denso,eivalo,Uo)
     call mem_alloc(Uv,nv,nv)
     call mem_alloc(eivalv,nv)
     call solve_eigenvalue_problem_unitoverlap(nv,densv,eivalv,Uv)

     ! Scale density matrices
     ! ----------------------
     ! Scale so they add up to one (should not be necessary but just in case...)

     ! Occupied
     scale = 1.0_realk/sum(eivalo)
     do j=1,no
        eivalo(j) = scale*eivalo(j)
        do i=1,no
           denso(i,j) = scale*denso(i,j)
        end do
     end do

     ! Virtual
     scale = 1.0_realk/sum(eivalv)
     do j=1,nv
        eivalv(j) = scale*eivalv(j)
        do i=1,nv
           densv(i,j) = scale*densv(i,j)
        end do
     end do



     ! Transforming to CCS-NTO basis
     ! -----------------------------

     ! Transform occ and virt MOs to CCS-NTO basis
     call dec_simple_dgemm(nb,no,no,CoCAN,Uo,CoCCS,'n','n')
     call dec_simple_dgemm(nb,nv,nv,CvCAN,Uv,CvCCS,'n','n')

     ! Transform R1 singles vector to CCS-NTO basis
     call mem_alloc(tmp,nv,no)
     call dec_simple_dgemm(nv,nv,no,Uv,R1tmp,tmp,'t','n')  ! virtual index
     call dec_simple_dgemm(nv,no,no,tmp,Uo,R1CCS,'n','n')  ! occupied index
     call mem_dealloc(tmp)
     call mem_dealloc(Uo)
     call mem_dealloc(Uv)
     nullify(R1tmp)

     ! Calculate R1-transformed transformation matrices in CCS-NTO basis
     ! Lv[alpha;a] <= - Co[alpha;i] R1[a;i]^T 
     ! Lo[alpha;i] <=   Cv[alpha;a] R1[a;i] 
     call get_b1_transformation_matrices_right(nb,no,nv,R1CCS,CoCCS,CvCCS,LvCCS,LoCCS)


     ! Note: Density matrices "denso" and "densv" are still in canonical basis and they should
     !       stay in the canonical basis throughout.



     ! Diagonal Fock matrix elements in canonical and CCS bases
     ! ********************************************************

     ! Occupied
     ! --------
     call mem_alloc(foo_tmp,no,no)
     ! Canonical basis (orbital energies)
     call dec_simple_basis_transform1(nb,no,CoCAN,fock,foo_tmp)
     do ii = 1, no 
        eoccCAN(ii) = foo_tmp(ii,ii)
     enddo
     ! CCS basis
     call dec_simple_basis_transform1(nb,no,CoCCS,fock,foo_tmp)
     do ii = 1, no 
        eoccCCS(ii) = foo_tmp(ii,ii)
     enddo
     call mem_dealloc(foo_tmp)

     ! Virtual
     ! -------
     call mem_alloc(fvv_tmp,nv,nv)
     ! Canonical basis (orbital energies)
     call dec_simple_basis_transform1(nb,nv,CvCAN,fock,fvv_tmp)
     do aa = 1, nv 
        evirCAN(aa) = fvv_tmp(aa,aa)
     enddo
     ! CCS basis
     call dec_simple_basis_transform1(nb,nv,CvCCS,fock,fvv_tmp)
     do aa = 1, nv 
        evirCCS(aa) = fvv_tmp(aa,aa)
     enddo
     call mem_dealloc(fvv_tmp)


     ! Screening - only consider occ and virt orbitals in CCS-NTO basis with "large" eigenvalues
     ! -----------------------------------------------------------------------------------------

     ! Number of orbitals to include in summation for doubles contribution to density matrix 
     ! (same for occ and virt)
     ! We include orbitals until the accumulated NTO eigenvalues are above thres
     thres = 1.0_realk - DECinfo%lofex%nto_thr
     noRED=0
     sum_occ=0.0_realk
     iloop: do i=no,1,-1   ! Start loop with the largest eigenvalues
        if(sum_occ > thres) exit iloop
        sum_occ = sum_occ + eivalo(i)
        noRED=noRED+1
     end do iloop
     nvRED=noRED

     write(DECinfo%output,'(1X,a,2i10)') 'LOFEX NTO generation: #orbitals', noRED
     sum_occ=1.0_realk
     do i=no,1,-1
        sum_occ = sum_occ - eivalo(i)
        write(DECinfo%output,'(1X,a,2i8,2F18.8)') 'CCS eival: ',iexc,no-i+1,eivalo(i),sum_occ
     end do
     call mem_dealloc(eivalo)
     call mem_dealloc(eivalv)

     ! Offsets for reduced occ and virt spaces
     ooff=no-noRED
     voff=nv-nvRED

     ! Get integrals (see notation in get_riCISDp_integrals)
     call get_riCISDp_integrals(nx,nb,no,nv,noRED,nvRED,CoCAN,CvCAN,LoCAN,LvCAN,&
          & CoCCS,CvCCS,LoCCS,LvCCS, LfCr, CfLr, CfCr,LrCf, CrLf, CrCf,lsit)




     ! **************************************************************************
     !            Add doubles contribution to virt-virt density matrix
     ! **************************************************************************
     ! Virtual indices in full canonical basis, 
     ! occupied indices in reduced CCS-NTO basis.

     call mem_TurnONThread_Memory()
     !$OMP PARALLEL DEFAULT(NONE) PRIVATE(a,b,i,j,c,P,vir_int,R2vir,densv_tmp) &
     !$OMP SHARED(ooff,nx,nv,noRED,nvRED,densv,LfCr,CfLr,CfCr,evirCAN,eoccCCS,omega)
     call init_threadmemvar()
     call mem_alloc(vir_int,nv)
     call mem_alloc(R2vir,nv)
     call mem_alloc(densv_tmp,nv,nv)
     densv_tmp=0.0_realk
     !$OMP DO 
     do i=1,noRED
        do j=1,noRED
           do c=1,nv

              ! Generate doubles vector R_ij^ac for all "a" and fixed (i,j,c)
              ! -------------------------------------------------------------
              do a=1,nv

                 ! Calculate barred integral ( a i | c j) for all "a" and the given (i,j,c)
                 ! (a i | c j) = (-a i | c j) + (a -i | c j) + (a i | -c j) + ( a i | c -j)
                 vir_int(a) = 0.0_realk
                 do P=1,nx
                    vir_int(a) = vir_int(a) + LfCr(P,a,i)*CfCr(P,c,j) &
                         & + CfLr(P,a,i)*CfCr(P,c,j) &
                         & + CfCr(P,a,i)*LfCr(P,c,j) &
                         & + CfCr(P,a,i)*CfLr(P,c,j) 
                 end do

                 ! Get approximate doubles excitation vector R_ij^ac by dividing by 
                 ! Fock elements and exc. energy
                 R2vir(a)=vir_int(a) / (eoccCCS(ooff+i)-evirCAN(a)+eoccCCS(ooff+j)-evirCAN(c)+omega)
              end do

              ! Doubles contribution to virtual density matrix (in canonical basis)
              do b=1,nv
                 do a=1,nv
                    densv_tmp(a,b) = densv_tmp(a,b) + 0.5_realk * R2vir(a)*R2vir(b)
                 end do
              end do

           end do
        end do
     end do
     !$OMP END DO

     ! Update virtual density matrix
     !$OMP CRITICAL
     do b=1,nv
        do a=1,nv
           densv(a,b) = densv(a,b) + densv_tmp(a,b)
        end do
     end do
     !$OMP END CRITICAL

     call mem_dealloc(vir_int)
     call mem_dealloc(R2vir)
     call mem_dealloc(densv_tmp)
     call collect_thread_memory()
     !$OMP END PARALLEL
     call mem_TurnOffThread_Memory()





     ! **************************************************************************
     !              Add doubles contribution to occ-occ density matrix
     ! **************************************************************************
     ! Occupied indices in full canonical basis, 
     ! virtual indices in reduced CCS-NTO basis.

     call mem_TurnONThread_Memory()
     !$OMP PARALLEL DEFAULT(NONE) PRIVATE(a,b,i,j,k,P,occ_int,R2occ,denso_tmp) &
     !$OMP SHARED(voff,nx,no,noRED,nvRED,denso,LrCf,CrLf,CrCf,eoccCAN,evirCCS,omega)
     call init_threadmemvar()
     call mem_alloc(occ_int,no)
     call mem_alloc(R2occ,no)
     call mem_alloc(denso_tmp,no,no)
     denso_tmp=0.0_realk
     !$OMP DO
     do k=1,no
        do b=1,nvRED
           do a=1,nvRED

              ! Generate doubles vector R_ik^ab for all "i" and fixed (a,b,k)
              ! -------------------------------------------------------------
              do i=1,no

                 ! Calculate barred integral ( a i | b k) for all "i" and the given (a,b,k)
                 ! (a i | b k) = (-a i | b k) + (a -i | b k) + (a i | -b k) + (a i | b -k)
                 occ_int(i) = 0.0_realk
                 do P=1,nx
                    occ_int(i) = occ_int(i) + LrCf(P,a,i)*CrCf(P,b,k) &
                         & + CrLf(P,a,i)*CrCf(P,b,k) &
                         & + CrCf(P,a,i)*LrCf(P,b,k) &
                         & + CrCf(P,a,i)*CrLf(P,b,k)
                 end do

                 ! Get approximate doubles excitation vector R_ik^ab by dividing by 
                 ! Fock elements and exc. energy
                 R2occ(i)=occ_int(i) / (eoccCAN(i) -evirCCS(voff+a) +eoccCAN(k) -evirCCS(voff+b)+omega)
              end do

              ! Doubles contribution to occupied density matrix (in canonical basis)
              do j=1,no
                 do i=1,no
                    denso_tmp(i,j) = denso_tmp(i,j) + 0.5_realk * R2occ(i)*R2occ(j)
                 end do
              end do

           end do
        end do
     end do
     !$OMP END DO

     ! Update occupied density matrix
     !$OMP CRITICAL
     do j=1,no
        do i=1,no
           denso(i,j) = denso(i,j) + denso_tmp(i,j)
        end do
     end do
     !$OMP END CRITICAL    

     call mem_dealloc(occ_int)
     call mem_dealloc(R2occ)
     call mem_dealloc(denso_tmp)
     call collect_thread_memory()
     !$OMP END PARALLEL
     call mem_TurnOffThread_Memory()




     ! get and store NTOs to disk
     ! --------------------------
     call get_and_store_ricc2_ntos(iexc,no,nv,nb,denso,densv,CoCAN,CvCAN)

     ! deallocate transformed integrals
     ! --------------------------------
     call mem_dealloc(LfCr)
     call mem_dealloc(CfLr)
     call mem_dealloc(CfCr)
     call mem_dealloc(LrCf)
     call mem_dealloc(CrLf)
     call mem_dealloc(CrCf)

  end do freq_loop



  ! free everything
  ! ---------------
  call mem_dealloc(LoCAN)
  call mem_dealloc(LvCAN)
  call mem_dealloc(LoCCS)
  call mem_dealloc(LvCCS)
  call mem_dealloc(denso)
  call mem_dealloc(densv)
  call mem_dealloc(CoCCS)
  call mem_dealloc(CvCCS)
  call mem_dealloc(R1CCS)
  call mem_dealloc(eoccCAN)
  call mem_dealloc(evirCAN)
  call mem_dealloc(eoccCCS)
  call mem_dealloc(evirCCS)


  call time_start_phase(PHASE_WORK,twall=tw2)
  dtw = tw2-tw1
  write(output,'(x,a,F10.2)') "LOFEX: CCS-NTO wall-time (min.) =",dtw/60.0_realk

end subroutine riCISDp_nto_and_dens





! KKHACK remove
!> Calculate natural transition orbitals using density matrices with
!> CCS information, but also some CC2-like terms.     
!> November 2016
!> Kasper Kristensen
subroutine riCISDp_nto_and_dens_onlyvirt(nb,no,nv,nexc,r1,exc,fock,Co,Cv,lsit)

  implicit none

  !> orbital dimensions and number of states
  integer, intent(in) :: nb, no, nv, nexc
  !> right singles excitation amplitudes
  type(tensor), intent(inout) :: r1(nexc)
  !> right excitation energies
  real(realk), intent(in) :: exc(nexc)
  !> ao fock matrix
  real(realk), intent(in), target :: fock(nb,nb)
  !> transformation matrices to local basis
  real(realk), intent(in), target :: Co(nb,no), Cv(nb,nv)
  !> LS item with information needed for integrals
  type(lsitem), intent(inout) :: lsit

  !> Local variables
  real(realk), pointer :: Lo(:,:), Lv(:,:),CoCCS(:,:)
  real(realk), pointer :: eocc(:), evir(:),foo_tmp(:,:),fvv_tmp(:,:)
  real(realk), pointer :: r1tmp(:),Uo(:,:)
  real(realk), pointer :: denso(:,:), densv(:,:),eivalo(:), R1CCS(:,:)
  real(realk), pointer :: XLC(:,:,:), XCL(:,:,:), XCC(:,:,:)
  real(realk), pointer :: vir_int(:), occ_int(:), R2vir(:), R2occ(:),densv_tmp(:,:),denso_tmp(:,:)
  integer :: iexc, P,ooff,output,aa,ii,nx
  real(realk), external :: ddot
  integer :: pos1, i,j,k,a,b,c,noRED,nMIN
  real(realk) :: dtw, tw1,tw2,omega,sum_occ,thres,scale
  character(80) :: tlabel

  ! Sanity check
  if(no>nv) then
     print *, 'no,nv', no,nv
     call lsquit('riCISDp_nto_and_dens: no cannot be larger than no!',-1)
  end if

  call time_start_phase(PHASE_WORK,twall=tw1)

  ! Init stuff and allocate
  nx = lsit%input%molecule%nbastAUX
  output = DECinfo%output
  call mem_alloc(Lo,nb,no,"ricc2 normal Lo")
  call mem_alloc(Lv,nb,nv,"ricc2 normal Lv")
  call mem_alloc(denso,no,no)
  call mem_alloc(densv,nv,nv)
  call mem_alloc(CoCCS,nb,no)
  call mem_alloc(R1CCS,nv,no)
  call mem_alloc(eocc,no,"ricc2 normal eocc")
  call mem_alloc(evir,nv,"ricc2 normal evir")


  ! LOOP OVER FREQUENCIES
  ! =====================
  freq_loop: do iexc=1,nexc

     ! Excitation energy
     omega = exc(iexc)


     ! Tranform to CCS-NTO basis
     ! *************************

     ! Get density matrices in current basis
     ! -------------------------------------

     ! CCS singles vector
     r1tmp => r1(iexc)%p%p
     ! Make copy of R1 
     pos1=0
     do i=1,no
        do a=1,nv
           pos1=pos1+1
           R1CCS(a,i) = r1tmp(pos1)
        end do
     end do
     denso = 0.0_realk
     densv = 0.0_realk
     ! CCS virtual density matrix
     call dec_simple_dgemm(nv,no,nv,R1tmp,R1CCS,densv,'n','t')
     ! CCS occupied density matrix
     call dec_simple_dgemm(no,nv,no,R1tmp,R1CCS,denso,'t','n')

     ! Get eigenvalues and eigenvectors of occ CCS density matrix
     call mem_alloc(Uo,no,no)
     call mem_alloc(eivalo,no)
     call solve_eigenvalue_problem_unitoverlap(no,denso,eivalo,Uo)
     ! Sanity check - make sure that the eigenvalues add up to one
     scale = 1.0_realk / sum(eivalo)
     do i=1,no
        eivalo(i) = scale * eivalo(i)
     end do

     ! Transform occupied orbitals to CCS-NTO basis
     ! ---------------------------------------------

     ! Occupied CCS density matrices in CCS-NTO basis (diagonal)
     denso=0.0_realk
     do i=1,no
        denso(i,i) = eivalo(i)
     end do


     ! Transform occ MOs to CCS-NTO basis
     call dec_simple_dgemm(nb,no,no,Co,Uo,CoCCS,'n','n')

     ! Transform occupied index of R1 singles vector to CCS-NTO basis
     call dec_simple_dgemm(nv,no,no,R1tmp,Uo,R1CCS,'n','n')  
     call mem_dealloc(Uo)
     nullify(R1tmp)

     ! Calculate R1-transformed transformation matrices in CCS-NTO basis
     ! Lv[alpha;a] <= - Co[alpha;i] R1[a;i]^T 
     ! Lo[alpha;i] <=   Cv[alpha;a] R1[a;i] 
     call get_b1_transformation_matrices_right(nb,no,nv,R1CCS,CoCCS,Cv,Lv,Lo)

     ! Diagonal occ-occ and virt-virt Fock matrix elements in CCS-NTO and canonical bases, respectively
     call mem_alloc(foo_tmp,no,no)
     call dec_simple_basis_transform1(nb,no,CoCCS,fock,foo_tmp)
     do ii = 1, no 
        eocc(ii) = foo_tmp(ii,ii)
     enddo
     call mem_dealloc(foo_tmp)
     call mem_alloc(fvv_tmp,nv,nv)
     call dec_simple_basis_transform1(nb,nv,Cv,fock,fvv_tmp)
     do aa = 1, nv 
        evir(aa) = fvv_tmp(aa,aa)
     enddo
     call mem_dealloc(fvv_tmp)


     ! Screening - only consider occ orbitals with eigenvalues above threshold
     ! -----------------------------------------------------------------------

     ! Number of occupied orbitals to include in summation for doubles contribution to density matrix
     ! We include orbitals until the accumulated NTO eigenvalues are above thres
     thres = 1.0_realk - DECinfo%lofex%nto_thr
     noRED=0
     sum_occ=0.0_realk
     iloop: do i=no,1,-1   ! Start loop with the largest eigenvalues
        if(sum_occ > thres) exit iloop
        sum_occ = sum_occ + eivalo(i)
        noRED=noRED+1
     end do iloop

     write(DECinfo%output,'(1X,a,2i10)') 'LOFEX NTO generation: #occ: ', noRED
     sum_occ=1.0_realk
     do i=no,1,-1
        sum_occ = sum_occ - eivalo(i)
        write(DECinfo%output,'(1X,a,2i8,2F18.8)') 'CCS eival: ',iexc,no-i+1,eivalo(i),sum_occ
     end do
     call mem_dealloc(eivalo)

     ! Offset for reduced occ space
     ooff=no-noRED

     ! Get integrals (see notation in get_riCISDp_integrals)
     call get_riCISDp_integrals_onlyvirt(nx,nb,no,nv,noRED,CoCCS,Cv,Lo,Lv,XLC, XCL, XCC,lsit)


     ! Add doubles contribution to virt-virt density matrix
     ! ****************************************************
     call mem_TurnONThread_Memory()
     !$OMP PARALLEL DEFAULT(NONE) PRIVATE(a,b,i,j,c,P,vir_int,R2vir,densv_tmp) &
     !$OMP SHARED(ooff,nx,nv,noRED,densv,XLC,XCL,XCC,eocc,evir,omega)
     call init_threadmemvar()
     call mem_alloc(vir_int,nv)
     call mem_alloc(R2vir,nv)
     call mem_alloc(densv_tmp,nv,nv)
     densv_tmp=0.0_realk
     !$OMP DO 
     do i=1,noRED
        do j=1,noRED
           do c=1,nv

              ! Generate doubles vector R_ij^ac for all "a" and fixed (i,j,c)
              ! -------------------------------------------------------------
              do a=1,nv

                 ! Calculate barred integral ( a i | c j) for all "a" and the given (i,j,c)
                 ! (a i | c j) = (-a i | c j) + (a -i | c j) + (a i | -c j) + ( a i | c -j)
                 vir_int(a) = 0.0_realk
                 do P=1,nx
                    vir_int(a) = vir_int(a) + XLC(P,i,a)*XCC(P,j,c) &
                         & + XCL(P,i,a)*XCC(P,j,c) &
                         & + XCC(P,i,a)*XLC(P,j,c) &
                         & + XCC(P,i,a)*XCL(P,j,c) 
                 end do

                 ! Get approximate doubles excitation vector R_ij^ac by dividing by 
                 ! Fock elements and exc. energy
                 R2vir(a)=vir_int(a) / (eocc(ooff+i) -evir(a) +eocc(ooff+j) -evir(c) +omega )
              end do

              ! Doubles contribution to density matrix 
              do b=1,nv
                 do a=1,nv
                    densv_tmp(a,b) = densv_tmp(a,b) + 0.5_realk * R2vir(a)*R2vir(b)
                 end do
              end do

           end do
        end do
     end do
     !$OMP END DO

     ! Update virtual density matrix
     !$OMP CRITICAL
     do b=1,nv
        do a=1,nv
           densv(a,b) = densv(a,b) + densv_tmp(a,b)
        end do
     end do
     !$OMP END CRITICAL

     call mem_dealloc(vir_int)
     call mem_dealloc(R2vir)
     call mem_dealloc(densv_tmp)
     call collect_thread_memory()
     !$OMP END PARALLEL
     call mem_TurnOffThread_Memory()



     ! get and store NTOs to disk
     ! --------------------------
     call get_and_store_ricc2_ntos(iexc,no,nv,nb,denso,densv,CoCCS,Cv)

     ! deallocate transformed integrals
     ! --------------------------------
     call mem_dealloc(XLC)
     call mem_dealloc(XCL)
     call mem_dealloc(XCC)

  end do freq_loop



  ! free everything
  ! ---------------
  call mem_dealloc(Lo)
  call mem_dealloc(Lv)
  call mem_dealloc(denso)
  call mem_dealloc(densv)
  call mem_dealloc(CoCCS)
  call mem_dealloc(R1CCS)
  call mem_dealloc(eocc)
  call mem_dealloc(evir)

  call time_start_phase(PHASE_WORK,twall=tw2)
  dtw = tw2-tw1
  write(output,'(x,a,F10.2)') "LOFEX: CCS-NTO wall-time (min.) =",dtw/60.0_realk

end subroutine riCISDp_nto_and_dens_onlyvirt




!========================= PRIVATE ROUTINES ============================

!> Purpose: Calculate NTOs from occupied and virtual one-particle density matrices
!           and store them on disk
! 
!> Author:  Pablo Baudin
!> Date:    November 2016
subroutine get_and_store_ricc2_ntos(iexc,no,nv,nb,denso,densv,Co,Cv)
  implicit none
  integer, intent(in) :: iexc, no, nv, nb
  real(realk), intent(in) :: denso(no,no), densv(nv,nv)
  real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)

  real(realk), pointer :: Uo(:,:), Uv(:,:), UoTMP(:,:), UvTMP(:,:)
  real(realk), pointer :: To(:,:), Tv(:,:)
  real(realk), pointer :: oval(:), vval(:), ovalTMP(:), vvalTMP(:)
  character(40) :: filename
  integer :: funit, i
  real(realk) :: scale

  ! solve eigenvalue problems
  ! *************************
  call mem_alloc(UoTMP,no,no)
  call mem_alloc(ovalTMP,no)
  call solve_eigenvalue_problem_unitoverlap(no,denso,ovalTMP,UoTMP)
  ! Order such that largest eigenvalue comes first
  ! AND scale them such that they add up to one
  call mem_alloc(Uo,no,no)
  call mem_alloc(oval,no)
  scale = 1.0_realk / sum(ovalTMP)
  do i=1,no
     Uo(:,i) = UoTMP(:,no-i+1)
     oval(i) = scale*ovalTMP(no-i+1)
  end do
  call mem_dealloc(UoTMP)
  call mem_dealloc(ovalTMP)

  call mem_alloc(UvTMP,nv,nv)
  call mem_alloc(vvalTMP,nv)
  call solve_eigenvalue_problem_unitoverlap(nv,densv,vvalTMP,UvTMP)
  ! Order such that largest eigenvalue comes first
  call mem_alloc(Uv,nv,nv)
  call mem_alloc(vval,nv)
  scale = 1.0_realk / sum(vvalTMP)
  do i=1,nv
     Uv(:,i) = UvTMP(:,nv-i+1)
     vval(i) = scale*vvalTMP(nv-i+1)
  end do
  call mem_dealloc(UvTMP)
  call mem_dealloc(vvalTMP)

  ! get transformation matrices
  call mem_alloc(To,nb,no)
  call dec_simple_dgemm(nb,no,no,Co,Uo,To,'n','n')
  call mem_dealloc(Uo)

  call mem_alloc(Tv,nb,nv)
  call dec_simple_dgemm(nb,nv,nv,Cv,Uv,Tv,'n','n')
  call mem_dealloc(Uv)

  !write(6,*)
  !write(6,*) "LOFEX: CC2 NTOs occ val: state =", iexc
  !do i=1,no
  !   write(6,*) oval(i)
  !end do
  !write(6,*)
  !write(6,*) "LOFEX: CC2 NTOs vir val: state =", iexc
  !do i=1,nv
  !   write(6,*) vval(i)
  !end do


  ! store on disk
  funit = -1
  if(DECinfo%lofex%nto_CISDp) then
     write(filename,'(a,i3.3)') "lofex_cisd_nto.",iexc
  else
     write(filename,'(a,i3.3)') "lofex_cc2_nto.",iexc
  end if
  call lsopen(funit,filename,'unknown','unformatted')

  write(funit) int(no,kind=long)
  write(funit) int(nv,kind=long)
  write(funit) int(nb,kind=long)
  write(funit) oval
  write(funit) vval
  write(funit) To
  write(funit) Tv

  ! KKHACK remove this after proper testing!
  do i=1,no
     write(DECinfo%output,*) 'oval',i,oval(i)
  end do
  write(DECinfo%output,*) 'SUM oval',sum(oval)
  do i=1,nv
     write(DECinfo%output,*) 'vval',i,vval(i)
  end do
  write(DECinfo%output,*) 'SUM vval',sum(vval)

  call lsclose(funit,'KEEP')

  call mem_dealloc(To)
  call mem_dealloc(Tv)
  call mem_dealloc(oval)
  call mem_dealloc(vval)

end subroutine get_and_store_ricc2_ntos


!> \brief  Wrapper to three center integral routine for ricc2 integrals
!> \author Pablo Baudin
!> \date   Jul. 2016
!
! Get Bpq quantities by transformation of C^P_alpha,beta = VPQ^{-1/2} (Q|alpha,beta)
! All Bpq quantities are allocated during this routine and needs to be deallocated
! outside. The Boo integrals is calculated if it is present in input and the order of
! the indices (particle-hole) depends on the "right" argument.
!
! if (right) then
!    reverse order  => hole-particle
! else
!    standard order => particle-hole
! end if
subroutine get_ricc2_integrals(nx,nb,no,nv,co,yo,cv,xv,Bvo,Bov,lsit,Boo,right)

   implicit none

   !> orbital dimensions
   integer, intent(in) :: nx, nb, no, nv
   !> transformation matrices
   real(realk), intent(in) :: co(nb,no), yo(nb,no), cv(nb,nv), xv(nb,nv)
   !> 3-center MO integrals
   real(realk), pointer, intent(inout) :: Bvo(:,:,:), Bov(:,:,:)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit
   !> 3-center MO integrals not always needed
   real(realk), pointer, intent(inout), optional :: Boo(:,:,:)
   !> called for left or right transfo (relevant for Boo order)
   logical, intent(in), optional :: right

   real(realk), pointer :: VPQ(:), w1(:), w2(:), w3(:), xtrans(:)
   real(realk), pointer :: Bop(:,:,:), temp(:,:,:)
   integer(kind=long) :: w1size, w2size
   integer :: nm, i

   ! integral batch stuff
   type(batchtoorb), pointer :: batch2orb(:)
   integer, pointer :: orb2batch(:), nshells(:), batchindex(:), batchdim(:), nsx(:), nsb(:)
   integer :: iCenter, real_max_dim, nbat, oper, output, bsta, bend, ibat, pos, bdim
   character :: intspec(5)
   type(DECscreenItem) :: screen_rhs
   logical :: do_screen_batch, fullRHS, do_boo, reverse


   ! Set 3-center integrals specifications
   ! -------------------------------------
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator

   output = DECinfo%output

   ! should we calculate Boo integral?
   do_boo = .false.
   if (present(Boo)) do_boo = .true.
   ! by default the Boo integrals is stored in reverse order (particle and hole indices)
   ! it depends wether the call is made for the left or right linear transformations
   reverse = .true. 
   if (present(right)) reverse = right


   ! Calculate (P|Q)^(-1/2)
   ! ----------------------
   call ricc2_get_VPQ(nx,VPQ,intspec,lsit)


   ! Get all necesary batch information and array sizes
   ! --------------------------------------------------
   call get_beta_loop_batch_info(2,nx,no,nv,nb,w1size,w2size,real_max_dim, &
      & fullRHS,nsx,nsb,nshells,nbat,batch2orb,orb2batch,batchindex,batchdim,intspec,lsit)

   nm = no+nv
   w1size = max(nx*real_max_dim*nb, nx*real_max_dim*no, nx*no*nm)
   w2size = nx*real_max_dim*no
   call mem_alloc(w1,w1size,"RICC2 int w1")
   call mem_alloc(w2,w2size,"RICC2 int w2")
   call mem_alloc(w3,nx*real_max_dim*no,"RICC2 int w3")
   call mem_alloc(Bov,nx,no,nv,"RICC2 int Bov")
   Bov = 0.0_realk
   if (do_boo) then
      call mem_alloc(xtrans,real_max_dim*nm,"RICC2 int xtrans")
      call mem_alloc(Bop,nx,no,nm,"RICC2 int Bop")
      Bop = 0.0_realk
   else
      call mem_alloc(Bvo,nx,nv,no,"RICC2 int Bvo")
      Bvo = 0.0_realk
   end if

   call setup_screening_for_beta_loop(nb,nbat,fullRHS,nshells,nsb,batchindex,batchdim, &
      & intspec,screen_rhs,do_screen_batch,lsit)
   

   ! Batch over basis set index beta
   ! -------------------------------
   batch_beta: do ibat=1,nbat  
      bdim = batchdim(ibat)                  ! Dimension of beta batch
      bsta = batch2orb(ibat)%orbindex(1)     ! First index in beta batch
      bend = batch2orb(ibat)%orbindex(bdim)  ! Last index in beta batch
      if (do_screen_batch) lsit%setting%lst_gab_rhs => screen_rhs%batchGab(ibat,1)%p

      if (do_boo) then
         ! build transformation matrix
         do i=1,no
            pos = 1 + (i-1)*bdim
            call dcopy(bdim,co(bsta,i),1,xtrans(pos),1)
         end do
         do i=1,nv
            pos = 1 + (i+no-1)*bdim
            call dcopy(bdim,xv(bsta,i),1,xtrans(pos),1)
         end do
      end if

      ! get 3 center integral (Q|beta alpha) batched over beta index only
      call II_GET_3CenterInt(output,output,lsit%setting,nx,bdim,nb,w1,1,batchindex(ibat), &
         & 1,nsx(1),nshells(ibat),nsb(1),fullRHS,intspec(1:4),DECinfo%IntegralThreshold,.true.)

      ! w2[Q;beta,~i] <= w1[Q;beta,alpha] yo[alpha,i]
      call dgemm('n','n',nx*bdim,no,nb,1.0_realk,w1,nx*bdim,yo,nb,0.0_realk,w2,nx*bdim)

      ! w3[Q;beta,i] <= w1[Q;beta,alpha] co[alpha,i]
      call dgemm('n','n',nx*bdim,no,nb,1.0_realk,w1,nx*bdim,co,nb,0.0_realk,w3,nx*bdim)

      ! w1[P;beta,~i] <= VPQ[P;Q] w2[Q;beta,~i]
      call dgemm('n','n',nx,bdim*no,nx,1.0_realk,VPQ,nx,w2,nx,0.0_realk,w1,nx)

      ! w2[P,~i,beta] <= w1[P,beta,~i] (reordering)
      call array_reorder_3d(1.0_realk,w1,nx,bdim,no,[1,3,2],0.0_realk,w2)
      
      if (do_boo) then
         ! Bop[P,~i,~p] <= w2[P,~i,beta] xtrans[beta,~p]
         call dgemm('n','n',nx*no,nm,bdim,1.0_realk,w2,nx*no,xtrans,bdim,1.0_realk,Bop,nx*no)
      else
         ! w1[P,~i,~a] <= w2[P,~i,beta] xv[beta,~a]
         call dgemm('n','n',nx*no,nv,bdim,1.0_realk,w2,nx*no,xv(bsta,1),nb,0.0_realk,w1,nx*no)

         ! Bvo[P,~a,~i] <= w1[P,~i,~a] (reordering)
         call array_reorder_3d(1.0_realk,w1,nx,no,nv,[1,3,2],1.0_realk,Bvo)
      end if

      ! w1[P;beta,i] <= VPQ[P;Q] w3[Q;beta,i]
      call dgemm('n','n',nx,bdim*no,nx,1.0_realk,VPQ,nx,w3,nx,0.0_realk,w1,nx)
       
      ! w2[P,i,beta] <= w1[P,beta,i] (reordering)
      call array_reorder_3d(1.0_realk,w1,nx,bdim,no,[1,3,2],0.0_realk,w2)
      !
      ! Bov[P,i,a] <= w2[P,i,beta] cv[beta,a]
      call dgemm('n','n',nx*no,nv,bdim,1.0_realk,w2,nx*no,cv(bsta,1),nb,1.0_realk,Bov,nx*no)

   end do batch_beta


   nullify(lsit%setting%lst_gab_lhs)
   nullify(lsit%setting%lst_gab_rhs)
   call free_decscreen(screen_rhs)

   ! free working arrays
   call mem_dealloc(VPQ)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(w3)

   ! free integral stuff
   call mem_dealloc(nsx)
   call mem_dealloc(nsb)
   call mem_dealloc(nshells)
   call mem_dealloc(orb2batch)
   call mem_dealloc(batchdim)
   call mem_dealloc(batchindex)
   do ibat=1,nbat
      call mem_dealloc(batch2orb(ibat)%orbindex)
   end do
   call mem_dealloc(batch2orb)


   ! extract Boo and Bvo integrals from Bop
   ! --------------------------------------
   if (do_boo) then
      call mem_dealloc(xtrans)
      ! Bop is in the "wrong" order based on T1-transformation 
      ! i.e. hole and particle indices are reversed.
      call mem_alloc(Boo,nx,no,no,"RICC2 int Boo")
      if (reverse) then
         ! for right transfo Boo should also be in the reverse order on output
         call dcopy(nx*no*no,Bop,1,Boo,1)
      else
         ! for left transfo Boo should be in the "correct" order on output
         temp => Bop(:,:,1:no)
         call array_reorder_3d(1.0_realk,temp,nx,no,no,[1,3,2],0.0_realk,Boo)
         nullify(temp)
      end if

      ! Bvo however should be in the "correct" order on output (always)
      temp => Bop(:,:,no+1:nv)
      call mem_alloc(Bvo,nx,nv,no,"RICC2 int Bvo 2") 
      call array_reorder_3d(1.0_realk,temp,nx,no,nv,[1,3,2],0.0_realk,Bvo)

      nullify(temp)
      call mem_dealloc(Bop)
   end if

end subroutine get_ricc2_integrals


! **********************************************************************
! KKHACK - old stuff, remove this routine if new approach works!!!!
! **********************************************************************
!> \brief  Wrapper to three center integral routine for getting 3-center integrals needed for
!>         generating RICIS(Dp) NTOs.
!          Get Bpq quantities by transformation of C^P_alpha,beta = VPQ^{-1/2} (Q|alpha,beta)
!          All Bpq quantities are allocated during this routine and needs to be deallocated outside. 
!
! Notation: 
!
! C: transformation matrices Co   and   Cv (MO coefficients)
! L: transformation matrices: Lo = - Co R1^T    and    Lv = Cv R1
! where R1 (dimension virt,occ) is the CCS singles vector
! f: Means that the index uses the full occ or virt orbital space.
! r: Means that the index uses the reduced occ or virt orbital space.
! The auxiliary index is always full and the order is always (auxiliary,virtual,occ)
!
! Example:
! LfCr =(full auxiliary,full virtual index transformed with Lv,reduced occ index transformed with Co)
!
! We calculate the following integrals:
! LfCr, CfLr, CfCr
! LrCf, CrLf, CrCf
!
! For the reduced spaces it is assumed that the important orbital indices are at the END of
! the coefficient matrices, e.g. the last noRED columns of Co define the reduced occupied space.
!
!> \author Kasper Kristensen
!> \date   November 2016
subroutine get_riCISDp_integrals_old(nx,nb,no,nv,noRED,nvRED,Co,Cv,Lo,Lv,&
     & LfCr, CfLr, CfCr,LrCf, CrLf, CrCf,lsit)
   implicit none

   !> dimensions (auxiliary,AO basis,full occ,full virt,reduced occ, reduced virt)
   integer, intent(in) :: nx, nb, no, nv, noRED, nvRED
   !> transformation matrices as defined above
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv), Lo(nb,no), Lv(nb,nv)
   !> 3-center MO integrals
   real(realk), pointer, intent(inout) :: LfCr(:,:,:), CfLr(:,:,:), CfCr(:,:,:), &
        & LrCf(:,:,:), CrLf(:,:,:), CrCf(:,:,:)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   real(realk), pointer :: VPQ(:), w1(:), w2(:), w3(:)
   integer(kind=long) :: w1size, w2size,w3size
   integer :: os,vs
   real(realk), pointer :: LfCrP(:,:,:), CfLrP(:,:,:), CfCrP(:,:,:), &
        & LrCfP(:,:,:), CrLfP(:,:,:), CrCfP(:,:,:)

   ! integral batch stuff
   type(batchtoorb), pointer :: batch2orb(:)
   integer, pointer :: orb2batch(:), nshells(:), batchindex(:), batchdim(:), nsx(:), nsb(:)
   integer :: real_max_dim, nbat, output, bsta, bend, ibat, bdim,job
   character :: intspec(5)
   type(DECscreenItem) :: screen_rhs
   logical :: do_screen_batch, fullRHS


   ! Set 3-center integrals specifications
   ! -------------------------------------
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator
   output = DECinfo%output

   ! Start indices for reduced occ and virt spaces
   os=no-noRED+1
   vs=nv-nvRED+1

   ! Allocate memory for integrals to be updated during the loop:
   ! LfCr, CfLr, CfCr, LrCf, CrLf, CrCf
   ! After the loop the auxiliary index is transformed with VPQ^{-1/2}
   ! and in some cases also a final reordering is necessary.
   ! Thus, these integrals are precursors for the final output integrals and get
   ! a "P" at the end of their name.
   call mem_alloc(LfCrP,nx,nv,noRED,"RICC2 int LfCrP")
   LfCrP=0.0_realk
   call mem_alloc(CfLrP,nx,nv,noRED,"RICC2 int CfLrP")
   CfLrP=0.0_realk
   call mem_alloc(CfCrP,nx,nv,noRED,"RICC2 int CfCrP")
   CfCrP=0.0_realk
   call mem_alloc(LrCfP,nx,nvRED,no,"RICC2 int LrCfP")
   LrCfP=0.0_realk
   call mem_alloc(CrLfP,nx,nvRED,no,"RICC2 int CrLfP")
   CrLfP=0.0_realk
   call mem_alloc(CrCfP,nx,nvRED,no,"RICC2 int CrCfP")
   CrCfP=0.0_realk


   ! Get all necesary batch information and array sizes
   ! --------------------------------------------------
   job=10
   call get_beta_loop_batch_info(job,nx,no,nv,nb,w1size,w2size,real_max_dim, &
        & fullRHS,nsx,nsb,nshells,nbat,batch2orb,orb2batch,batchindex,batchdim,intspec,lsit,&
        & noRED=noRED,nvRED=nvRED)
   w1size = max(nx*real_max_dim*nb,nx*nv*noRED)
   w2size = max(nx*real_max_dim*noRED,nx*real_max_dim*nvRED)
   w3size = w2size

   call mem_alloc(w1,w1size,"RICC2 int w1")
   call mem_alloc(w2,w2size,"RICC2 int w2")
   call mem_alloc(w3,w3size,"RICC2 int w3")

   call setup_screening_for_beta_loop(nb,nbat,fullRHS,nshells,nsb,batchindex,batchdim, &
      & intspec,screen_rhs,do_screen_batch,lsit)
   

   ! Batch over basis set index beta
   ! -------------------------------
   batch_beta: do ibat=1,nbat  
      bdim = batchdim(ibat)                  ! Dimension of beta batch
      bsta = batch2orb(ibat)%orbindex(1)     ! First index in beta batch
      bend = batch2orb(ibat)%orbindex(bdim)  ! Last index in beta batch
      if (do_screen_batch) lsit%setting%lst_gab_rhs => screen_rhs%batchGab(ibat,1)%p

      ! get 3 center integral (Q|beta alpha) batched over beta index only
      call II_GET_3CenterInt(output,output,lsit%setting,nx,bdim,nb,w1,1,batchindex(ibat), &
         & 1,nsx(1),nshells(ibat),nsb(1),fullRHS,intspec(1:4),DECinfo%IntegralThreshold,.true.)

      ! Notation: 
      ! ~ means reduced index
      ! - means transformation with L instead of C

      ! Integrals with reduced occupied index
      ! *************************************

      ! w2[Q;beta,~i] <= w1[Q;beta,alpha] Co[alpha,~i]
      call dgemm('n','n',nx*bdim,noRED,nb,1.0_realk,w1,nx*bdim,Co(1,os),nb,0.0_realk,w2,nx*bdim)

      ! w3[Q,~i,beta] <= w2[Q,beta,~i] (reordering)
      call array_reorder_3d(1.0_realk,w2,nx,bdim,noRED,[1,3,2],0.0_realk,w3)

      ! Note that the first/second label in the notation for the integrals (CfCrP and LfCrP)
      ! is always the virtual/occupied index, although
      ! the elements are stored in a different order here. Update:
      ! CfCrP[Q,~i,a] <= w3[Q,~i,beta] Cv[beta,a]
      call dgemm('n','n',nx*noRED,nv,bdim,1.0_realk,w3,nx*noRED,Cv(bsta,1),nb,1.0_realk,CfCrP,nx*noRED)

      ! LfCrP[Q,~i,-a] <= w3[Q,~i,beta] Lv[beta,-a]
      call dgemm('n','n',nx*noRED,nv,bdim,1.0_realk,w3,nx*noRED,Lv(bsta,1),nb,1.0_realk,LfCrP,nx*noRED)

      ! w2[Q;beta,~-i] <= w1[Q;beta,alpha] Lo[alpha,~-i]
      call dgemm('n','n',nx*bdim,noRED,nb,1.0_realk,w1,nx*bdim,Lo(1,os),nb,0.0_realk,w2,nx*bdim)

      ! w3[Q,~-i,beta] <= w2[Q,beta,~-i] (reordering)
      call array_reorder_3d(1.0_realk,w2,nx,bdim,noRED,[1,3,2],0.0_realk,w3)

      ! Note that the first/second label in the notation for the integrals CfLrP
      ! is always the virtual/occupied index, although
      ! the elements are stored in a different order here. Update:
      ! CfLrP[Q,~-i,a] <= w3[Q,~-i,beta] Cv[beta,a]
      call dgemm('n','n',nx*noRED,nv,bdim,1.0_realk,w3,nx*noRED,Cv(bsta,1),nb,1.0_realk,CfLrP,nx*noRED)



      ! Integrals with reduced virtual index
      ! ************************************

      ! w2[Q;beta,~a] <= w1[Q;beta,alpha] Cv[alpha,~a]
      call dgemm('n','n',nx*bdim,nvRED,nb,1.0_realk,w1,nx*bdim,Cv(1,vs),nb,0.0_realk,w2,nx*bdim)

      ! w3[Q,~a,beta] <= w2[Q,beta,~a] (reordering)
      call array_reorder_3d(1.0_realk,w2,nx,bdim,nvRED,[1,3,2],0.0_realk,w3)

      ! CrCfP[Q,~a,i] <= w3[Q,~a,beta] Co[beta,i]
      call dgemm('n','n',nx*nvRED,no,bdim,1.0_realk,w3,nx*nvRED,Co(bsta,1),nb,1.0_realk,CrCfP,nx*nvRED)

      ! CrLfP[Q,~a,-i] <= w3[Q,~a,beta] Lo[beta,-i]
      call dgemm('n','n',nx*nvRED,no,bdim,1.0_realk,w3,nx*nvRED,Lo(bsta,1),nb,1.0_realk,CrLfP,nx*nvRED)

      ! w2[Q;beta,~-a] <= w1[Q;beta,alpha] Lv[alpha,~-a]
      call dgemm('n','n',nx*bdim,nvRED,nb,1.0_realk,w1,nx*bdim,Lv(1,vs),nb,0.0_realk,w2,nx*bdim)

      ! w3[Q,~-a,beta] <= w2[Q,beta,~-a] (reordering)
      call array_reorder_3d(1.0_realk,w2,nx,bdim,nvRED,[1,3,2],0.0_realk,w3)

      ! LrCfP[Q,~-a,i] <= w3[Q,~-a,beta] Co[beta,i]
      call dgemm('n','n',nx*nvRED,no,bdim,1.0_realk,w3,nx*nvRED,Co(bsta,1),nb,1.0_realk,LrCfP,nx*nvRED)


   end do batch_beta

   ! Done with w2 and w3 working arrays
   call mem_dealloc(w2)
   call mem_dealloc(w3)



   ! Transform integrals with (P|Q)^(-1/2)
   ! *************************************

   ! Calculate VPQ^{-1/2} = (P|Q)^(-1/2)
   call ricc2_get_VPQ(nx,VPQ,intspec,lsit)

   ! Remember to also reorder integrals which currently have occ index before virt index
   ! (the ones with full virtual and reduced occ index)

   ! w1[Q,a,~i]  <= CfCrP[Q,~i,a]
   call array_reorder_3d(1.0_realk,CfCrP,nx,noRED,nv,[1,3,2],0.0_realk,w1)
   call mem_dealloc(CfCrP)
   call mem_alloc(CfCr,nx,nv,noRED,"RICC2 int CfCr")

   ! CfCr[P,a,~i] <= VPQ^{-1/2} w1[Q,a,~i]
   call dgemm('n','n',nx,nv*noRED,nx,1.0_realk,VPQ,nx,w1,nx,0.0_realk,CfCr,nx)   

   ! w1[Q,a,~-i]  <= LfCrP[Q,~-i,a]
   call array_reorder_3d(1.0_realk,LfCrP,nx,noRED,nv,[1,3,2],0.0_realk,w1)
   call mem_dealloc(LfCrP)
   call mem_alloc(LfCr,nx,nv,noRED,"RICC2 int LfCr")

   ! LfCr[P,a,~-i] <= VPQ^{-1/2} w1[Q,a,~-i]
   call dgemm('n','n',nx,nv*noRED,nx,1.0_realk,VPQ,nx,w1,nx,0.0_realk,LfCr,nx)   

   ! w1[Q,a,~-i]  <= CfLrP[Q,~-i,a]
   call array_reorder_3d(1.0_realk,CfLrP,nx,noRED,nv,[1,3,2],0.0_realk,w1)
   call mem_dealloc(CfLrP)
   call mem_alloc(CfLr,nx,nv,noRED,"RICC2 int CfLr")

   ! CfLr[P,a,~-i] <= VPQ^{-1/2} w1[Q,a,~-i]
   call dgemm('n','n',nx,nv*noRED,nx,1.0_realk,VPQ,nx,w1,nx,0.0_realk,CfLr,nx)   


   ! Not necessary to reorder integrals with reduced virtual and full occ indices
   ! so we're done with working array w1
   call mem_dealloc(w1)

   ! CrCf[P,~a,i] <= VPQ^{-1/2} CrCfP[Q,~a,i]
   call mem_alloc(CrCf,nx,nvRED,no,"RICC2 int CrCf")
   call dgemm('n','n',nx,nvRED*no,nx,1.0_realk,VPQ,nx,CrCfP,nx,0.0_realk,CrCf,nx)   
   call mem_dealloc(CrCfP)

   ! CrLf[P,~a,-i] <= VPQ^{-1/2} CrLfP[Q,~a,-i]
   call mem_alloc(CrLf,nx,nvRED,no,"RICC2 int CrLf")
   call dgemm('n','n',nx,nvRED*no,nx,1.0_realk,VPQ,nx,CrLfP,nx,0.0_realk,CrLf,nx)   
   call mem_dealloc(CrLfP)

   ! LrCf[P,~-a,i] <= VPQ^{-1/2} LrCfP[Q,~-a,i]
   call mem_alloc(LrCf,nx,nvRED,no,"RICC2 int LrCf")
   call dgemm('n','n',nx,nvRED*no,nx,1.0_realk,VPQ,nx,LrCfP,nx,0.0_realk,LrCf,nx)   
   call mem_dealloc(LrCfP)

   nullify(lsit%setting%lst_gab_lhs)
   nullify(lsit%setting%lst_gab_rhs)
   call free_decscreen(screen_rhs)
   call mem_dealloc(VPQ)

   ! free integral stuff
   call mem_dealloc(nsx)
   call mem_dealloc(nsb)
   call mem_dealloc(nshells)
   call mem_dealloc(orb2batch)
   call mem_dealloc(batchdim)
   call mem_dealloc(batchindex)
   do ibat=1,nbat
      call mem_dealloc(batch2orb(ibat)%orbindex)
   end do
   call mem_dealloc(batch2orb)


 end subroutine get_riCISDp_integrals_old










!> \brief  Wrapper to three center integral routine for getting 3-center integrals needed for
!>         generating RICIS(Dp) NTOs.
!          Get Bpq quantities by transformation of C^P_alpha,beta = VPQ^{-1/2} (Q|alpha,beta)
!          All Bpq quantities are allocated during this routine and needs to be deallocated outside. 
!
! Notation: 
!
! C: MO coefficients - CoCAN/CvCAN (occ/virt canonical basis) and CoCCS/CvCCS (occ/virt CCS-NTO basis)
! L: transformation matrices: Lo = - Co R1^T    and    Lv = Cv R1 
! where R1 (dimension virt,occ) is the CCS singles vector
!
! f: Means that the index uses the full occ or virt orbital space and CANONICAL BASIS.
! r: Means that the index uses the reduced occ or virt orbital space and CCS-NTO BASIS.
! The auxiliary index is always full and the order is always (auxiliary,virtual,occ)
!
! Example:
! LfCr = (full auxiliary,
!         full virtual canonical index transformed with Lv,
!         reduced occupied CCS-NTO index transformed with Co)
!
! We calculate the following integrals:
! LfCr, CfLr, CfCr
! LrCf, CrLf, CrCf
!
! For the reduced spaces it is assumed that the important orbital indices are at the END of
! the coefficient matrices, e.g. the last noRED columns of Co define the reduced occupied space.
!
!> \author Kasper Kristensen
!> \date   November 2016
subroutine get_riCISDp_integrals(nx,nb,no,nv,noRED,nvRED,CoCAN,CvCAN,LoCAN,LvCAN,&
     & CoCCS,CvCCS,LoCCS,LvCCS, LfCr, CfLr, CfCr,LrCf, CrLf, CrCf,lsit)
   implicit none

   !> dimensions (auxiliary,AO basis,full occ,full virt,reduced occ, reduced virt)
   integer, intent(in) :: nx, nb, no, nv, noRED, nvRED
   !> transformation matrices as defined above
   real(realk), intent(in) :: CoCAN(nb,no), CvCAN(nb,nv), LoCAN(nb,no), LvCAN(nb,nv)
   real(realk), intent(in) :: CoCCS(nb,no), CvCCS(nb,nv), LoCCS(nb,no), LvCCS(nb,nv)
   !> 3-center MO integrals
   real(realk), pointer, intent(inout) :: LfCr(:,:,:), CfLr(:,:,:), CfCr(:,:,:), &
        & LrCf(:,:,:), CrLf(:,:,:), CrCf(:,:,:)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   real(realk), pointer :: VPQ(:), w1(:), w2(:), w3(:)
   integer(kind=long) :: w1size, w2size,w3size
   integer :: os,vs
   real(realk), pointer :: LfCrP(:,:,:), CfLrP(:,:,:), CfCrP(:,:,:), &
        & LrCfP(:,:,:), CrLfP(:,:,:), CrCfP(:,:,:)

   ! integral batch stuff
   type(batchtoorb), pointer :: batch2orb(:)
   integer, pointer :: orb2batch(:), nshells(:), batchindex(:), batchdim(:), nsx(:), nsb(:)
   integer :: real_max_dim, nbat, output, bsta, bend, ibat, bdim,job
   character :: intspec(5)
   type(DECscreenItem) :: screen_rhs
   logical :: do_screen_batch, fullRHS


   ! Set 3-center integrals specifications
   ! -------------------------------------
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator
   output = DECinfo%output

   ! Start indices for reduced occ and virt spaces
   os=no-noRED+1
   vs=nv-nvRED+1

   ! Allocate memory for integrals to be updated during the loop:
   ! LfCr, CfLr, CfCr, LrCf, CrLf, CrCf
   ! After the loop the auxiliary index is transformed with VPQ^{-1/2}
   ! and in some cases also a final reordering is necessary.
   ! Thus, these integrals are precursors for the final output integrals and get
   ! a "P" at the end of their name.
   call mem_alloc(LfCrP,nx,noRED,nv,"RICC2 int LfCrP") ! different index order than output
   LfCrP=0.0_realk
   call mem_alloc(CfLrP,nx,noRED,nv,"RICC2 int CfLrP") ! different index order than output
   CfLrP=0.0_realk
   call mem_alloc(CfCrP,nx,noRED,nv,"RICC2 int CfCrP") ! different index order than output
   CfCrP=0.0_realk
   call mem_alloc(LrCfP,nx,nvRED,no,"RICC2 int LrCfP")
   LrCfP=0.0_realk
   call mem_alloc(CrLfP,nx,nvRED,no,"RICC2 int CrLfP")
   CrLfP=0.0_realk
   call mem_alloc(CrCfP,nx,nvRED,no,"RICC2 int CrCfP")
   CrCfP=0.0_realk


   ! Get all necesary batch information and array sizes
   ! --------------------------------------------------
   job=10
   call get_beta_loop_batch_info(job,nx,no,nv,nb,w1size,w2size,real_max_dim, &
        & fullRHS,nsx,nsb,nshells,nbat,batch2orb,orb2batch,batchindex,batchdim,intspec,lsit,&
        & noRED=noRED,nvRED=nvRED)
   w1size = max(nx*real_max_dim*nb,nx*nv*noRED)
   w2size = max(nx*real_max_dim*noRED,nx*real_max_dim*nvRED)
   w3size = w2size

   call mem_alloc(w1,w1size,"RICC2 int w1")
   call mem_alloc(w2,w2size,"RICC2 int w2")
   call mem_alloc(w3,w3size,"RICC2 int w3")

   call setup_screening_for_beta_loop(nb,nbat,fullRHS,nshells,nsb,batchindex,batchdim, &
      & intspec,screen_rhs,do_screen_batch,lsit)
   

   ! Batch over basis set index beta
   ! -------------------------------
   batch_beta: do ibat=1,nbat  
      bdim = batchdim(ibat)                  ! Dimension of beta batch
      bsta = batch2orb(ibat)%orbindex(1)     ! First index in beta batch
      bend = batch2orb(ibat)%orbindex(bdim)  ! Last index in beta batch
      if (do_screen_batch) lsit%setting%lst_gab_rhs => screen_rhs%batchGab(ibat,1)%p

      ! get 3 center integral (Q|beta alpha) batched over beta index only
      call II_GET_3CenterInt(output,output,lsit%setting,nx,bdim,nb,w1,1,batchindex(ibat), &
         & 1,nsx(1),nshells(ibat),nsb(1),fullRHS,intspec(1:4),DECinfo%IntegralThreshold,.true.)

      ! Notation: 
      ! ~ means reduced index
      ! - means transformation with L instead of C
      ! reduced/full index is always in CCS-NTO/canonical basis

      ! Integrals with reduced occupied index
      ! *************************************

      ! w2[Q;beta,~i] <= w1[Q;beta,alpha] CoCCS[alpha,~i]
      call dgemm('n','n',nx*bdim,noRED,nb,1.0_realk,w1,nx*bdim,CoCCS(1,os),nb,0.0_realk,w2,nx*bdim)

      ! w3[Q,~i,beta] <= w2[Q,beta,~i] (reordering)
      call array_reorder_3d(1.0_realk,w2,nx,bdim,noRED,[1,3,2],0.0_realk,w3)

      ! Note that the first/second label in the notation for the integrals (CfCrP and LfCrP)
      ! is always the virtual/occupied index, although
      ! the elements are stored in a different order here. Update:
      ! CfCrP[Q,~i,a] <= w3[Q,~i,beta] CvCAN[beta,a]
      call dgemm('n','n',nx*noRED,nv,bdim,1.0_realk,w3,nx*noRED,CvCAN(bsta,1),nb,1.0_realk,CfCrP,nx*noRED)

      ! LfCrP[Q,~i,-a] <= w3[Q,~i,beta] LvCAN[beta,-a]
      call dgemm('n','n',nx*noRED,nv,bdim,1.0_realk,w3,nx*noRED,LvCAN(bsta,1),nb,1.0_realk,LfCrP,nx*noRED)

      ! w2[Q;beta,~-i] <= w1[Q;beta,alpha] LoCCS[alpha,~-i]
      call dgemm('n','n',nx*bdim,noRED,nb,1.0_realk,w1,nx*bdim,LoCCS(1,os),nb,0.0_realk,w2,nx*bdim)

      ! w3[Q,~-i,beta] <= w2[Q,beta,~-i] (reordering)
      call array_reorder_3d(1.0_realk,w2,nx,bdim,noRED,[1,3,2],0.0_realk,w3)

      ! Note that the first/second label in the notation for the integrals CfLrP
      ! is always the virtual/occupied index, although
      ! the elements are stored in a different order here. Update:
      ! CfLrP[Q,~-i,a] <= w3[Q,~-i,beta] CvCAN[beta,a]
      call dgemm('n','n',nx*noRED,nv,bdim,1.0_realk,w3,nx*noRED,CvCAN(bsta,1),nb,1.0_realk,CfLrP,nx*noRED)



      ! Integrals with reduced virtual index
      ! ************************************

      ! w2[Q;beta,~a] <= w1[Q;beta,alpha] CvCCS[alpha,~a]
      call dgemm('n','n',nx*bdim,nvRED,nb,1.0_realk,w1,nx*bdim,CvCCS(1,vs),nb,0.0_realk,w2,nx*bdim)

      ! w3[Q,~a,beta] <= w2[Q,beta,~a] (reordering)
      call array_reorder_3d(1.0_realk,w2,nx,bdim,nvRED,[1,3,2],0.0_realk,w3)

      ! CrCfP[Q,~a,i] <= w3[Q,~a,beta] CoCAN[beta,i]
      call dgemm('n','n',nx*nvRED,no,bdim,1.0_realk,w3,nx*nvRED,CoCAN(bsta,1),nb,1.0_realk,CrCfP,nx*nvRED)

      ! CrLfP[Q,~a,-i] <= w3[Q,~a,beta] LoCAN[beta,-i]
      call dgemm('n','n',nx*nvRED,no,bdim,1.0_realk,w3,nx*nvRED,LoCAN(bsta,1),nb,1.0_realk,CrLfP,nx*nvRED)

      ! w2[Q;beta,~-a] <= w1[Q;beta,alpha] LvCCS[alpha,~-a]
      call dgemm('n','n',nx*bdim,nvRED,nb,1.0_realk,w1,nx*bdim,LvCCS(1,vs),nb,0.0_realk,w2,nx*bdim)

      ! w3[Q,~-a,beta] <= w2[Q,beta,~-a] (reordering)
      call array_reorder_3d(1.0_realk,w2,nx,bdim,nvRED,[1,3,2],0.0_realk,w3)

      ! LrCfP[Q,~-a,i] <= w3[Q,~-a,beta] CoCAN[beta,i]
      call dgemm('n','n',nx*nvRED,no,bdim,1.0_realk,w3,nx*nvRED,CoCAN(bsta,1),nb,1.0_realk,LrCfP,nx*nvRED)


   end do batch_beta

   ! Done with w2 and w3 working arrays
   call mem_dealloc(w2)
   call mem_dealloc(w3)



   ! Transform integrals with (P|Q)^(-1/2)
   ! *************************************

   ! Calculate VPQ^{-1/2} = (P|Q)^(-1/2)
   call ricc2_get_VPQ(nx,VPQ,intspec,lsit)

   ! Remember to also reorder integrals which currently have occ index before virt index
   ! (the ones with full virtual and reduced occ index)

   ! w1[Q,a,~i]  <= CfCrP[Q,~i,a]
   call array_reorder_3d(1.0_realk,CfCrP,nx,noRED,nv,[1,3,2],0.0_realk,w1)
   call mem_dealloc(CfCrP)
   call mem_alloc(CfCr,nx,nv,noRED,"RICC2 int CfCr")

   ! CfCr[P,a,~i] <= VPQ^{-1/2} w1[Q,a,~i]
   call dgemm('n','n',nx,nv*noRED,nx,1.0_realk,VPQ,nx,w1,nx,0.0_realk,CfCr,nx)   

   ! w1[Q,a,~-i]  <= LfCrP[Q,~-i,a]
   call array_reorder_3d(1.0_realk,LfCrP,nx,noRED,nv,[1,3,2],0.0_realk,w1)
   call mem_dealloc(LfCrP)
   call mem_alloc(LfCr,nx,nv,noRED,"RICC2 int LfCr")

   ! LfCr[P,a,~-i] <= VPQ^{-1/2} w1[Q,a,~-i]
   call dgemm('n','n',nx,nv*noRED,nx,1.0_realk,VPQ,nx,w1,nx,0.0_realk,LfCr,nx)   

   ! w1[Q,a,~-i]  <= CfLrP[Q,~-i,a]
   call array_reorder_3d(1.0_realk,CfLrP,nx,noRED,nv,[1,3,2],0.0_realk,w1)
   call mem_dealloc(CfLrP)
   call mem_alloc(CfLr,nx,nv,noRED,"RICC2 int CfLr")

   ! CfLr[P,a,~-i] <= VPQ^{-1/2} w1[Q,a,~-i]
   call dgemm('n','n',nx,nv*noRED,nx,1.0_realk,VPQ,nx,w1,nx,0.0_realk,CfLr,nx)   


   ! Not necessary to reorder integrals with reduced virtual and full occ indices
   ! so we're done with working array w1
   call mem_dealloc(w1)

   ! CrCf[P,~a,i] <= VPQ^{-1/2} CrCfP[Q,~a,i]
   call mem_alloc(CrCf,nx,nvRED,no,"RICC2 int CrCf")
   call dgemm('n','n',nx,nvRED*no,nx,1.0_realk,VPQ,nx,CrCfP,nx,0.0_realk,CrCf,nx)   
   call mem_dealloc(CrCfP)

   ! CrLf[P,~a,-i] <= VPQ^{-1/2} CrLfP[Q,~a,-i]
   call mem_alloc(CrLf,nx,nvRED,no,"RICC2 int CrLf")
   call dgemm('n','n',nx,nvRED*no,nx,1.0_realk,VPQ,nx,CrLfP,nx,0.0_realk,CrLf,nx)   
   call mem_dealloc(CrLfP)

   ! LrCf[P,~-a,i] <= VPQ^{-1/2} LrCfP[Q,~-a,i]
   call mem_alloc(LrCf,nx,nvRED,no,"RICC2 int LrCf")
   call dgemm('n','n',nx,nvRED*no,nx,1.0_realk,VPQ,nx,LrCfP,nx,0.0_realk,LrCf,nx)   
   call mem_dealloc(LrCfP)

   nullify(lsit%setting%lst_gab_lhs)
   nullify(lsit%setting%lst_gab_rhs)
   call free_decscreen(screen_rhs)
   call mem_dealloc(VPQ)

   ! free integral stuff
   call mem_dealloc(nsx)
   call mem_dealloc(nsb)
   call mem_dealloc(nshells)
   call mem_dealloc(orb2batch)
   call mem_dealloc(batchdim)
   call mem_dealloc(batchindex)
   do ibat=1,nbat
      call mem_dealloc(batch2orb(ibat)%orbindex)
   end do
   call mem_dealloc(batch2orb)


 end subroutine get_riCISDp_integrals







! KKHACK remove
!> \brief  Wrapper to three center integral routine for getting 3-center integrals needed for
!>         generating RICIS(Dp) NTOs.
!          Get Bpq quantities by transformation of C^P_alpha,beta = VPQ^{-1/2} (Q|alpha,beta)
!          All Bpq quantities are allocated during this routine and needs to be deallocated outside. 
!
! Notation: 
!
! C: transformation matrices Co   and   Cv (MO coefficients)
! L: transformation matrices: Lo = - Co R1^T    and    Lv = Cv R1
! where R1 (dimension virt,occ) is the CCS singles vector
! 
! The auxiliary index is always full and the order is always (auxiliary,occ,vir)
! The occupied index is reduced and the virtual index is full.
!
! We calculate the following integrals (X is auxiliary index):
! XLC, XCL, XCC
!
! For example, XLC is (auxiliary,occupied L,virtual C)
! 
! For the reduced occupied space it is assumed that the important orbital indices are at the END of
! the coefficient matrices, i.e., the last noRED columns of Co define the reduced occupied space.
!
!> \author Kasper Kristensen
!> \date   November 2016
subroutine get_riCISDp_integrals_onlyvirt(nx,nb,no,nv,noRED,Co,Cv,Lo,Lv,XLC, XCL, XCC,lsit)
   implicit none

   !> dimensions (auxiliary,AO basis,full occ,full virt,reduced occ)
   integer, intent(in) :: nx, nb, no, nv, noRED
   !> transformation matrices as defined above
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv), Lo(nb,no), Lv(nb,nv)
   !> 3-center MO integrals
   real(realk), pointer, intent(inout) :: XLC(:,:,:), XCL(:,:,:), XCC(:,:,:)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   real(realk), pointer :: VPQ(:), w1(:), w2(:), w3(:)
   integer(kind=long) :: w1size, w2size,w3size
   integer :: os

   real(realk), pointer :: XLCtmp(:,:,:), XCLtmp(:,:,:), XCCtmp(:,:,:)
   ! integral batch stuff
   type(batchtoorb), pointer :: batch2orb(:)
   integer, pointer :: orb2batch(:), nshells(:), batchindex(:), batchdim(:), nsx(:), nsb(:)
   integer :: real_max_dim, nbat, output, bsta, bend, ibat, bdim,job
   character :: intspec(5)
   type(DECscreenItem) :: screen_rhs
   logical :: do_screen_batch, fullRHS


   ! Set 3-center integrals specifications
   ! -------------------------------------
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator
   output = DECinfo%output

   ! Start indices for reduced occ space
   os=no-noRED+1

   ! Allocate memory for temporary integrals to be updated during the loop.
   ! After the loop the auxiliary index is transformed with VPQ^{-1/2}.
   ! Thus, these temporary integrals are precursors for the final output integrals and get
   ! a "tmp" at the end of their name.
   call mem_alloc(XLCtmp,nx,noRED,nv,"RICC2 int XLCtmp")
   XLCtmp=0.0_realk
   call mem_alloc(XCLtmp,nx,noRED,nv,"RICC2 int XCLtmp")
   XCLtmp=0.0_realk
   call mem_alloc(XCCtmp,nx,noRED,nv,"RICC2 int XCCtmp")
   XCCtmp=0.0_realk

   ! Get all necesary batch information and array sizes
   ! --------------------------------------------------
   job=10
   call get_beta_loop_batch_info(job,nx,no,nv,nb,w1size,w2size,real_max_dim, &
        & fullRHS,nsx,nsb,nshells,nbat,batch2orb,orb2batch,batchindex,batchdim,intspec,lsit,&
        & noRED=noRED,nvRED=noRED)
   w1size = nx*real_max_dim*nb
   w2size = nx*real_max_dim*noRED
   w3size = w2size

   call mem_alloc(w1,w1size,"RICC2 int w1")
   call mem_alloc(w2,w2size,"RICC2 int w2")
   call mem_alloc(w3,w3size,"RICC2 int w3")

   call setup_screening_for_beta_loop(nb,nbat,fullRHS,nshells,nsb,batchindex,batchdim, &
      & intspec,screen_rhs,do_screen_batch,lsit)
   

   ! Batch over basis set index beta
   ! -------------------------------
   batch_beta: do ibat=1,nbat  
      bdim = batchdim(ibat)                  ! Dimension of beta batch
      bsta = batch2orb(ibat)%orbindex(1)     ! First index in beta batch
      bend = batch2orb(ibat)%orbindex(bdim)  ! Last index in beta batch
      if (do_screen_batch) lsit%setting%lst_gab_rhs => screen_rhs%batchGab(ibat,1)%p

      ! get 3 center integral (Q|beta alpha) batched over beta index only
      call II_GET_3CenterInt(output,output,lsit%setting,nx,bdim,nb,w1,1,batchindex(ibat), &
         & 1,nsx(1),nshells(ibat),nsb(1),fullRHS,intspec(1:4),DECinfo%IntegralThreshold,.true.)

      ! Notation: 
      ! Occupied index is always reduced, virtual is full.
      ! - means transformation with L instead of C

      ! Occupied index transformed with C
      ! *********************************

      ! w2[Q;beta,i] <= w1[Q;beta,alpha] Co[alpha,i]
      call dgemm('n','n',nx*bdim,noRED,nb,1.0_realk,w1,nx*bdim,Co(1,os),nb,0.0_realk,w2,nx*bdim)

      ! w3[Q,i,beta] <= w2[Q,beta,i] (reordering)
      call array_reorder_3d(1.0_realk,w2,nx,bdim,noRED,[1,3,2],0.0_realk,w3)

      ! XCCtmp[Q,i,a] <= w3[Q,i,beta] Cv[beta,a]
      call dgemm('n','n',nx*noRED,nv,bdim,1.0_realk,w3,nx*noRED,Cv(bsta,1),nb,1.0_realk,XCCtmp,nx*noRED)

      ! XCLtmp[Q,i,-a] <= w3[Q,i,beta] Lv[beta,-a]
      call dgemm('n','n',nx*noRED,nv,bdim,1.0_realk,w3,nx*noRED,Lv(bsta,1),nb,1.0_realk,XCLtmp,nx*noRED)

      ! Occupied index transformed with L
      ! *********************************


      ! w2[Q;beta,-i] <= w1[Q;beta,alpha] Lo[alpha,-i]
      call dgemm('n','n',nx*bdim,noRED,nb,1.0_realk,w1,nx*bdim,Lo(1,os),nb,0.0_realk,w2,nx*bdim)

      ! w3[Q,-i,beta] <= w2[Q,beta,-i] (reordering)
      call array_reorder_3d(1.0_realk,w2,nx,bdim,noRED,[1,3,2],0.0_realk,w3)

      ! XLCtmp[Q,-i,a] <= w3[Q,-i,beta] Cv[beta,a]
      call dgemm('n','n',nx*noRED,nv,bdim,1.0_realk,w3,nx*noRED,Cv(bsta,1),nb,1.0_realk,XLCtmp,nx*noRED)


   end do batch_beta

   ! Done with w2 and w3 working arrays
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(w3)



   ! Transform integrals with (P|Q)^(-1/2)
   ! *************************************

   ! Calculate VPQ^{-1/2} = (P|Q)^(-1/2)
   call ricc2_get_VPQ(nx,VPQ,intspec,lsit)

   ! XCC[P,a,i] <= VPQ^{-1/2} XCCtmp[Q,a,i]
   call mem_alloc(XCC,nx,noRED,nv,"RICC2 int XLCtmp")
   call dgemm('n','n',nx,nv*noRED,nx,1.0_realk,VPQ,nx,XCCtmp,nx,0.0_realk,XCC,nx)   
   call mem_dealloc(XCCtmp)

   ! XLC[P,a,i] <= VPQ^{-1/2} XLCtmp[Q,a,i]
   call mem_alloc(XLC,nx,noRED,nv,"RICC2 int XLCtmp")
   call dgemm('n','n',nx,nv*noRED,nx,1.0_realk,VPQ,nx,XLCtmp,nx,0.0_realk,XLC,nx)   
   call mem_dealloc(XLCtmp)

   ! XCL[P,a,i] <= VPQ^{-1/2} XCLtmp[Q,a,i]
   call mem_alloc(XCL,nx,noRED,nv,"RICC2 int XCLtmp")
   call dgemm('n','n',nx,nv*noRED,nx,1.0_realk,VPQ,nx,XCLtmp,nx,0.0_realk,XCL,nx)   
   call mem_dealloc(XCLtmp)


   nullify(lsit%setting%lst_gab_lhs)
   nullify(lsit%setting%lst_gab_rhs)
   call free_decscreen(screen_rhs)
   call mem_dealloc(VPQ)

   ! free integral stuff
   call mem_dealloc(nsx)
   call mem_dealloc(nsb)
   call mem_dealloc(nshells)
   call mem_dealloc(orb2batch)
   call mem_dealloc(batchdim)
   call mem_dealloc(batchindex)
   do ibat=1,nbat
      call mem_dealloc(batch2orb(ibat)%orbindex)
   end do
   call mem_dealloc(batch2orb)


 end subroutine get_riCISDp_integrals_onlyvirt




!> \brief  Get 3-center integrals with b1 transformation for right transfo
!> \author Pablo Baudin
!> \date   Jul. 2016
!
! Bbar1[P;a,i] = xbv[alpha,a]^T C^P_alpha,beta yo[beta,i]
! Bbar2[P;a,i] = xv[alpha,a]^T  C^P_alpha,beta ybo[beta,i]
! Boo[P;i,j]   = co[alpha,i]^T  C^P_alpha,beta ybo[beta,i]
! C^P_alpha,beta = VPQ^{-1/2} (Q|alpha,beta)
!
! All integrals are allocated during this routine and needs to be deallocated outside.
subroutine get_b1_ricc2_integrals_right(nx,nb,no,nv,Bbar1,xbv,yo,Bbar2,xv,ybo,lsit,Boo,co)

   implicit none

   !> orbital dimensions
   integer, intent(in) :: nx, nb, no, nv
   !> transformation matrices
   real(realk), intent(in) :: yo(nb,no), ybo(nb,no), xv(nb,nv), xbv(nb,nv)
   !> 3-center MO integrals
   real(realk), pointer, intent(inout) :: Bbar1(:,:,:), Bbar2(:,:,:)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit
   !> 3-center MO integrals occ-occ
   real(realk), pointer, intent(inout), optional :: Boo(:,:,:)
   !> transformation matrix
   real(realk), intent(inout), optional :: co(nb,no)

   real(realk), pointer :: VPQ(:), w1(:), w2(:), w3(:)
   real(realk), pointer :: xtrans(:), Bop(:,:,:), temp(:,:,:)
   integer(kind=long) :: w1size, w2size

   ! integral batch stuff
   type(batchtoorb), pointer :: batch2orb(:)
   integer, pointer :: orb2batch(:), nshells(:), batchindex(:), batchdim(:), nsx(:), nsb(:)
   integer :: iCenter, real_max_dim, nbat, oper, output, bsta, bend, ibat, pos, bdim, i, nm
   character :: intspec(5)
   type(DECscreenItem) :: screen_rhs
   logical :: do_screen_batch, fullRHS, do_boo


   ! Set 3-center integrals specifications
   ! -------------------------------------
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator

   output = DECinfo%output

   ! should we calculate Boo integral?
   do_boo = .false.
   if (present(Boo)) do_boo = .true.

   ! Calculate (P|Q)^(-1/2)
   ! ----------------------
   call ricc2_get_VPQ(nx,VPQ,intspec,lsit)


   ! Get all necesary batch information and array sizes
   ! --------------------------------------------------
   call get_beta_loop_batch_info(5,nx,no,nv,nb,w1size,w2size,real_max_dim, &
      & fullRHS,nsx,nsb,nshells,nbat,batch2orb,orb2batch,batchindex,batchdim,intspec,lsit)

   nm = no+nv
   w1size = max(nx*real_max_dim*nb, nx*real_max_dim*no, nx*no*nm)
   w2size = nx*real_max_dim*no
   call mem_alloc(w1,w1size,"RICC2 right int w1")
   call mem_alloc(w2,w2size,"RICC2 right int w2")
   call mem_alloc(w3,nx*real_max_dim*no,"RICC2 right int w3")

   call mem_alloc(Bbar1,nx,nv,no,"RICC2 right int Bbar1")
   Bbar1 = 0.0_realk
   if (do_boo) then
      call mem_alloc(xtrans,real_max_dim*nm,"RICC2 right int xtrans")
      call mem_alloc(Bop,nx,no,nm,"RICC2 right int Bop")
      Bop = 0.0_realk
   else
      call mem_alloc(Bbar2,nx,nv,no,"RICC2 right int Bbar2")
      Bbar2 = 0.0_realk
   end if

   call setup_screening_for_beta_loop(nb,nbat,fullRHS,nshells,nsb,batchindex,batchdim, &
      & intspec,screen_rhs,do_screen_batch,lsit)
   

   ! Batch over basis set index beta
   ! -------------------------------
   batch_beta: do ibat=1,nbat  
      bdim = batchdim(ibat)                  ! Dimension of beta batch
      bsta = batch2orb(ibat)%orbindex(1)     ! First index in beta batch
      bend = batch2orb(ibat)%orbindex(bdim)  ! Last index in beta batch
      if (do_screen_batch) lsit%setting%lst_gab_rhs => screen_rhs%batchGab(ibat,1)%p

      ! get 3 center integral (Q|beta alpha) batched over beta index only
      call II_GET_3CenterInt(output,output,lsit%setting,nx,bdim,nb,w1,1,batchindex(ibat), &
         & 1,nsx(1),nshells(ibat),nsb(1),fullRHS,intspec(1:4),DECinfo%IntegralThreshold,.true.)

      ! w2[Q;beta,i] <= w1[Q;beta,alpha] yo[alpha,i]
      call dgemm('n','n',nx*bdim,no,nb,1.0_realk,w1,nx*bdim,yo,nb,0.0_realk,w2,nx*bdim)

      ! w3[Q;beta,~i] <= w1[Q;beta,alpha] ybo[alpha,~i]
      call dgemm('n','n',nx*bdim,no,nb,1.0_realk,w1,nx*bdim,ybo,nb,0.0_realk,w3,nx*bdim)

      ! w1[P;beta,i] <= VPQ[P;Q] w2[Q;beta,i]
      call dgemm('n','n',nx,bdim*no,nx,1.0_realk,VPQ,nx,w2,nx,0.0_realk,w1,nx)

      ! w2[P,i,beta] <= w1[P,beta,i] (reordering)
      call array_reorder_3d(1.0_realk,w1,nx,bdim,no,[1,3,2],0.0_realk,w2)

      ! w1[P,i,~a] <= w2[P,i,beta] xbv[beta,~a]
      call dgemm('n','n',nx*no,nv,bdim,1.0_realk,w2,nx*no,xbv(bsta,1),nb,0.0_realk,w1,nx*no)

      ! Bbar1[P,~a,i] += w1[P,i,~a] (reordering)
      call array_reorder_3d(1.0_realk,w1,nx,no,nv,[1,3,2],1.0_realk,Bbar1)


      if (do_boo) then
         ! build transformation matrix
         do i=1,no
            pos = 1 + (i-1)*bdim
            call dcopy(bdim,co(bsta,i),1,xtrans(pos),1)
         end do
         do i=1,nv
            pos = 1 + (i+no-1)*bdim
            call dcopy(bdim,xv(bsta,i),1,xtrans(pos),1)
         end do
      end if

      ! w1[P;beta,~i] <= VPQ[P;Q] w3[Q;beta,~i]
      call dgemm('n','n',nx,bdim*no,nx,1.0_realk,VPQ,nx,w3,nx,0.0_realk,w1,nx)

      ! w2[P,~i,beta] <= w1[P,beta,~i] (reordering)
      call array_reorder_3d(1.0_realk,w1,nx,bdim,no,[1,3,2],0.0_realk,w2)
      
      if (do_boo) then
         ! Bop[P,~i,~p] <= w2[P,~i,beta] xtrans[beta,~p]
         call dgemm('n','n',nx*no,nm,bdim,1.0_realk,w2,nx*no,xtrans,bdim,1.0_realk,Bop,nx*no)
      else
         ! w1[P,~i,a] <= w2[P,~i,beta] xv[beta,a]
         call dgemm('n','n',nx*no,nv,bdim,1.0_realk,w2,nx*no,xv(bsta,1),nb,0.0_realk,w1,nx*no)

         ! Bbar2[P,a,~i] += w1[P,~i,a] (reordering)
         call array_reorder_3d(1.0_realk,w1,nx,no,nv,[1,3,2],1.0_realk,Bbar2)
      end if

   end do batch_beta


   nullify(lsit%setting%lst_gab_lhs)
   nullify(lsit%setting%lst_gab_rhs)
   call free_decscreen(screen_rhs)

   ! free working arrays
   call mem_dealloc(VPQ)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(w3)

   ! free integral stuff
   call mem_dealloc(nsx)
   call mem_dealloc(nsb)
   call mem_dealloc(nshells)
   call mem_dealloc(orb2batch)
   call mem_dealloc(batchdim)
   call mem_dealloc(batchindex)
   do ibat=1,nbat
      call mem_dealloc(batch2orb(ibat)%orbindex)
   end do
   call mem_dealloc(batch2orb)


   ! extract Boo and Bvo integrals from Bop
   ! --------------------------------------
   if (do_boo) then
      call mem_dealloc(xtrans)
      ! Bop is in the "wrong" order based on T1-transformation 
      ! i.e. hole and particle indices are reversed.
      call mem_alloc(Boo,nx,no,no,"RICC2 int Boo")
      !if (reverse) then
      !   ! for right transfo Boo should also be in the reverse order on output
      !   call dcopy(nx*no*no,Bop,1,Boo,1)
      !else
         ! for left transfo Boo should be in the "correct" order on output
         temp => Bop(:,:,1:no)
         call array_reorder_3d(1.0_realk,temp,nx,no,no,[1,3,2],0.0_realk,Boo)
         nullify(temp)
      !end if

      ! Bvo however should be in the "correct" order on output (always)
      temp => Bop(:,:,no+1:nv)
      call mem_alloc(Bbar2,nx,nv,no,"RICC2 int Bbar2 2")
      call array_reorder_3d(1.0_realk,temp,nx,no,nv,[1,3,2],0.0_realk,Bbar2)

      nullify(temp)
      call mem_dealloc(Bop)
   end if

end subroutine get_b1_ricc2_integrals_right


!> \brief  Get 3-center integrals with b1 transformation for left transfo
!> \author Pablo Baudin
!> \date   Mar. 2016
!
! Bbar1[P;i,a] = xbo[alpha,i]^T C^P_alpha,beta Cv[beta,a]
! Bbar2[P;i,a] = Co[alpha,i]^T  C^P_alpha,beta ybv[beta,a]
! C^P_alpha,beta = VPQ^{-1/2} (Q|alpha,beta)
!
! All integrals are allocated during this routine and needs to be deallocated outside.
subroutine get_b1_ricc2_integrals_left(nx,nb,no,nv,Bbar1,xbo,cv,Bbar2,co,ybv,lsit)

   implicit none

   !> orbital dimensions
   integer, intent(in) :: nx, nb, no, nv
   !> transformation matrices
   real(realk), intent(in) :: xbo(nb,no), cv(nb,nv), co(nb,no), ybv(nb,nv)
   !> 3-center MO integrals
   real(realk), pointer, intent(inout) :: Bbar1(:,:,:), Bbar2(:,:,:)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   real(realk), pointer :: VPQ(:), w1(:), w2(:), w3(:), yv_bat(:)
   integer(kind=long) :: w1size, w2size

   ! integral batch stuff
   type(batchtoorb), pointer :: batch2orb(:)
   integer, pointer :: orb2batch(:), nshells(:), batchindex(:), batchdim(:), nsx(:), nsb(:)
   integer :: iCenter, real_max_dim, nbat, oper, output, bsta, bend, ibat, pos, bdim, i
   character :: intspec(5)
   type(DECscreenItem) :: screen_rhs
   logical :: do_screen_batch, fullRHS


   ! Set 3-center integrals specifications
   ! -------------------------------------
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator

   output = DECinfo%output


   ! Calculate (P|Q)^(-1/2)
   ! ----------------------
   call ricc2_get_VPQ(nx,VPQ,intspec,lsit)


   ! Get all necesary batch information and array sizes
   ! --------------------------------------------------
   call get_beta_loop_batch_info(5,nx,no,nv,nb,w1size,w2size,real_max_dim, &
      & fullRHS,nsx,nsb,nshells,nbat,batch2orb,orb2batch,batchindex,batchdim,intspec,lsit)

   w1size = max(nx*real_max_dim*nb, nx*real_max_dim*no, nx*no*nv)
   w2size = nx*real_max_dim*no
   call mem_alloc(w1,w1size,"RICC2 left int w1")
   call mem_alloc(w2,w2size,"RICC2 left int w2")
   call mem_alloc(w3,nx*real_max_dim*no,"RICC2 left int w3")

   call mem_alloc(Bbar1,nx,no,nv,"RICC2 left int Bbar1")
   call mem_alloc(Bbar2,nx,no,nv,"RICC2 left int Bbar2")
   call mem_alloc(yv_bat,real_max_dim*nv,"RICC2 left int yv_bat")
   Bbar1 = 0.0_realk
   Bbar2 = 0.0_realk

   call setup_screening_for_beta_loop(nb,nbat,fullRHS,nshells,nsb,batchindex,batchdim, &
      & intspec,screen_rhs,do_screen_batch,lsit)
   

   ! Batch over basis set index beta
   ! -------------------------------
   batch_beta: do ibat=1,nbat  
      bdim = batchdim(ibat)                  ! Dimension of beta batch
      bsta = batch2orb(ibat)%orbindex(1)     ! First index in beta batch
      bend = batch2orb(ibat)%orbindex(bdim)  ! Last index in beta batch
      if (do_screen_batch) lsit%setting%lst_gab_rhs => screen_rhs%batchGab(ibat,1)%p

      ! build transformation matrix
      do i=1,nv
         pos = 1 + (i-1)*bdim
         call dcopy(bdim,cv(bsta,i),1,yv_bat(pos),1)
      end do

      ! get 3 center integral (Q|beta alpha) batched over beta index only
      call II_GET_3CenterInt(output,output,lsit%setting,nx,bdim,nb,w1,1,batchindex(ibat), &
         & 1,nsx(1),nshells(ibat),nsb(1),fullRHS,intspec(1:4),DECinfo%IntegralThreshold,.true.)

      ! w2[Q;beta,~i] <= w1[Q;beta,alpha] xbo[alpha,~i]
      call dgemm('n','n',nx*bdim,no,nb,1.0_realk,w1,nx*bdim,xbo,nb,0.0_realk,w2,nx*bdim)

      ! w3[Q;beta,i] <= w1[Q;beta,alpha] co[alpha,i]
      call dgemm('n','n',nx*bdim,no,nb,1.0_realk,w1,nx*bdim,co,nb,0.0_realk,w3,nx*bdim)

      ! w1[P;beta,~i] <= VPQ[P;Q] w2[Q;beta,~i]
      call dgemm('n','n',nx,bdim*no,nx,1.0_realk,VPQ,nx,w2,nx,0.0_realk,w1,nx)

      ! w2[P,~i,beta] <= w1[P,beta,~i] (reordering)
      call array_reorder_3d(1.0_realk,w1,nx,bdim,no,[1,3,2],0.0_realk,w2)
      
      ! Bbar1[P,i~,a] <= w2[P,~i,beta] cv[beta,a]
      call dgemm('n','n',nx*no,nv,bdim,1.0_realk,w2,nx*no,yv_bat,bdim,1.0_realk,Bbar1,nx*no)

      ! build transformation matrix
      do i=1,nv
         pos = 1 + (i-1)*bdim
         call dcopy(bdim,ybv(bsta,i),1,yv_bat(pos),1)
      end do

      ! w1[P;beta,i] <= VPQ[P;Q] w3[Q;beta,i]
      call dgemm('n','n',nx,bdim*no,nx,1.0_realk,VPQ,nx,w3,nx,0.0_realk,w1,nx)

      ! w2[P,i,beta] <= w1[P,beta,i] (reordering)
      call array_reorder_3d(1.0_realk,w1,nx,bdim,no,[1,3,2],0.0_realk,w2)
      
      ! Bbar2[P,i,~a] <= w2[P,i,beta] ybv[beta,~a]
      call dgemm('n','n',nx*no,nv,bdim,1.0_realk,w2,nx*no,yv_bat,bdim,1.0_realk,Bbar2,nx*no)

   end do batch_beta


   nullify(lsit%setting%lst_gab_lhs)
   nullify(lsit%setting%lst_gab_rhs)
   call free_decscreen(screen_rhs)

   ! free working arrays
   call mem_dealloc(VPQ)
   call mem_dealloc(yv_bat)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(w3)

   ! free integral stuff
   call mem_dealloc(nsx)
   call mem_dealloc(nsb)
   call mem_dealloc(nshells)
   call mem_dealloc(orb2batch)
   call mem_dealloc(batchdim)
   call mem_dealloc(batchindex)
   do ibat=1,nbat
      call mem_dealloc(batch2orb(ibat)%orbindex)
   end do
   call mem_dealloc(batch2orb)


end subroutine get_b1_ricc2_integrals_left


!> purpose: Allocate and calculate VPQ (RI two center ERI)
!> author:  Pablo Baudin
!> date:    Jul. 2016
subroutine ricc2_get_VPQ(nx,VPQ,intspec,lsit)
   implicit none
   integer, intent(in) :: nx
   real(realk), pointer, intent(inout) :: VPQ(:)
   character, intent(in) :: intspec(5)
   type(lsitem), intent(inout) :: lsit

   real(realk), pointer :: Int2C(:)
   integer :: oper, output, dummyjob
   logical :: master

   output = DECinfo%output 
   master = .true.
#ifdef VAR_MPI
   master = (infpar%lg_mynum == infpar%master)
#endif
   

   call mem_alloc(VPQ,nx*nx,"RICC2 VPQ")
   call GetOperatorFromCharacter(oper,intspec(5),lsit%Setting)

   ! master get VPQ
   ! --------------
   if (master) then
      IF(DECinfo%RIMP2_lowdin)THEN
         call mem_alloc(Int2C,nx*nx,"RICC2 Int2C")
         call II_get_RI_AlphaBeta_2centerInt(output,output,Int2C,lsit%setting,nx,oper)
         call lowdin_diag_S_minus_sqrt(nx,Int2C,VPQ,output)
         call mem_dealloc(Int2C)
      else
         call II_get_RI_AlphaBeta_2centerInt(output,output,VPQ,lsit%setting,nx,oper)
         call Get_InverseCholeskyFactor(nx,VPQ,output)
      end if

   ! slaves help master in the construction of VPQ
   ! ---------------------------------------------
   else
#ifdef VAR_MPI
      call time_start_phase(PHASE_IDLE)
      call ls_mpibcast(dummyjob,infpar%master,infpar%lg_comm)
      if (dummyjob /= LSGETINT) then
         call lsquit('MPI error in ricc2_get_VPQ',output)
      end if
      call time_start_phase(PHASE_WORK)
      call lsmpi_getIntegrals_Slave(infpar%lg_comm)
#endif
   end if

   ! broadcast VPQ
   ! -------------
#ifdef VAR_MPI
   call ls_mpibcast(VPQ,nx*nx,infpar%master,infpar%lg_comm)
#endif

end subroutine ricc2_get_VPQ


!> Purpose: Setup screening information for the calculation of 3 center integrals
!           when batched over (only) one standard AO basis index
!> Author:  Pablo Baudin
!> Date:    Jul. 2016
subroutine setup_screening_for_beta_loop(nb,nbat,fullRHS,nshells,nsb,batchindex,batchdim, &
      & intspec,screen_rhs,do_screen_batch,lsit)

   implicit none

   !> orbital dimensions
   integer, intent(in) :: nb
   !> number of batches
   integer, intent(in) :: nbat
   !> Are we batching at all?
   logical, intent(in) :: fullRHS
   !> number of shells in batches or in full AO dimension
   integer, intent(in) :: nsb(1), nshells(nbat)
   integer, intent(in) :: batchindex(nbat), batchdim(nbat)
   !> Integral specifications
   character, intent(in) :: intspec(5)
   !> screening information
   type(DECscreenItem), intent(inout) :: screen_rhs
   logical, intent(inout) :: do_screen_batch
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   integer :: output, empty_ind(1), empty_dim(1)
   character :: screen_intspec(5)

   output = DECinfo%output

   screen_intspec(1)=intspec(1)
   screen_intspec(2)='E' !Empty
   screen_intspec(3)=intspec(2)
   screen_intspec(4)=intspec(3)
   screen_intspec(5)=intspec(4)

   ! dummy arrays for AO index which is not batched over
   empty_ind(1) = 1
   empty_dim(1) = nb

   ! Makes screen_rhs%masterGabLHS (CD|CD) and screen_rhs%masterGabRHS (CD|CD)
   ! and allocate screen_rhs%batchGab(nbat,1)
   call II_precalc_DECScreenMat(screen_rhs,output,output,lsit%setting,nbat,1, &
      & screen_intspec,DECinfo%IntegralThreshold)

   do_screen_batch = .false.
   nullify(lsit%setting%lst_gab_lhs)
   nullify(lsit%setting%lst_gab_rhs)

   ! Makes RHS
   if (lsit%setting%scheme%cs_screen.or.lsit%setting%scheme%ps_screen) then
      ! WARNING: we assume intspec(2)==intspec(3)
      if (screen_intspec(3)/=screen_intspec(4)) then
         call lsquit("Error intspec batchscreenin ricc2",output)
      end if

      call II_getBatchOrbitalScreen(screen_rhs,lsit%setting,nb,nbat,1,nshells, &
         & nsb,batchindex,empty_ind,batchdim,empty_dim,screen_intspec,output,output,2)

      if (fullRHS) then
         lsit%setting%lst_gab_rhs => screen_rhs%masterGabRHS
      else
         do_screen_batch = .true.        
      endif

      lsit%setting%lst_gab_lhs => screen_rhs%masterGabLHS
   endif

end subroutine setup_screening_for_beta_loop


!> \brief  Calculate b1 transformation matrices for right transformation
!> \author Pablo Baudin
!> \date   Nov. 2015
!
! Similar to T1-transformation except that singles amplitudes are
! replaced with singles trial vector.
subroutine get_b1_transformation_matrices_right(nb,no,nv,b1,Co,Cv,xbv,ybo)

   implicit none

   !> orbital dimentions
   integer, intent(in) :: nb, no, nv 
   !> trial vector ordered as [a,i]
   real(realk), intent(in) :: b1(nv,no)
   !> canonical MO coefficients
   real(realk), intent(in) :: Co(nb,no), Cv(nb,no)
   !> b1-transformed matrices
   real(realk), intent(out) :: xbv(nb,nv), ybo(nb,no)

   ! xbv[alpha;a] <= - Co[alpha;i] b1[a;i]^T
   call dgemm('n','t',nb,nv,no,-1.0_realk,Co,nb,b1,nv,0.0_realk,xbv,nb)

   ! ybo[alpha;i] <=   Cv[alpha;a] b1[a;i]
   call dgemm('n','n',nb,no,nv,1.0_realk,Cv,nb,b1,nv,0.0_realk,ybo,nb)

end subroutine get_b1_transformation_matrices_right


!> \brief  Calculate b1 transformation matrices for left transformation
!> \author Kasper Kristensen
!> \date   March 2016
!
! Similar to T1-transformation except that singles amplitudes are
! replaced with singles trial vector.
subroutine get_b1_transformation_matrices_left(nb,no,nv,b1,xv,yo,xbo,ybv)

   implicit none

   !> orbital dimentions
   integer, intent(in) :: nb, no, nv 
   !> trial vector ordered as [a,i]
   real(realk), intent(in) :: b1(nv,no)
   !> T1-transformed transformation matrices
   real(realk), intent(in) :: xv(nb,nv), yo(nb,no)
   !> T1b1-transformed matrices (see below Eq. 18 in JCP 117, 6939)
   real(realk), intent(out) :: xbo(nb,no), ybv(nb,nv)

   ! xbo[alpha;i] <= xv[alpha;a] b1[a;i]
   call dgemm('n','n',nb,no,nv,1.0_realk,xv,nb,b1,nv,0.0_realk,xbo,nb)

   ! ybv[alpha;a] <= - yo[alpha;i] b1[a;i]^T
   call dgemm('n','t',nb,nv,no,-1.0_realk,yo,nb,b1,nv,0.0_realk,ybv,nb)

end subroutine get_b1_transformation_matrices_left


!> \brief  Calculate E-intermediate for linear transformed vectors in RICC2.
!> \author Pablo Baudin
!> \date   Nov. 2015
!
! E_ab = ~F_ab - sum_{Q,k} Y[Q,a,i] B[Q,i,b]
! E_ij = ~F_ij + sum_{Q,a} Y[Q,a,i] B[Q,j,a]
! 
!~F is a t1-transformed fock matrix
! Y is a contraction of doubles amplitudes with 3 center integrals
! B is a 2 center integral
subroutine get_E_intermediates(nx,nb,no,nv,t1fock,Cv,Co,xv,yo,Eab,Eij,Yinter,Bov)

   implicit none

   !> orbital dimentions
   integer, intent(in) :: nx, nb, no, nv 
   !> t1-transformed fock matrix
   real(realk), intent(in) :: t1fock(nb,nb)
   !> canonical MO coefficients
   real(realk), intent(in) :: Co(nb,no), Cv(nb,no)
   !> t1-transformed matrices
   real(realk), intent(in) :: xv(nb,nv), yo(nb,no)
   !> E intermediates
   real(realk), intent(inout) :: Eab(nv,nv), Eij(no,no)
   !> Y intermediates from t2
   real(realk), intent(in) :: Yinter(nx,nv,no)
   !> Bov 3 center integral
   real(realk), intent(in) :: Bov(nx,no,nv)

   !> local variables
   real(realk), pointer :: w1(:)
   integer :: w1size

   w1size = max(nb*nv, nv*nx*no, nb*no, no*nx*nv)
   call mem_alloc(w1,w1size,"ricc2 Eint w1")

   ! Get T1-transformed fock matrix ~F_ab
   ! ------------------------------------
   !
   ! w1[alpha;b] <= t1fock[alpha;beta] Cv[beta;b]
   call dgemm('n','n',nb,nv,nb,1.0_realk,t1fock,nb,Cv,nb,0.0_realk,w1,nb)
   !
   ! Eab[a;b] <= xv[alpha;a]^T w1[alpha;b]
   call dgemm('t','n',nv,nv,nb,1.0_realk,xv,nb,w1,nb,0.0_realk,Eab,nv)


   ! Get rest of Eab contributions
   ! -----------------------------
   !
   ! w1[a,Q,k] <= Y[Q,a,k] (reordering)
   call array_reorder_3d(1.0_realk,Yinter,nx,nv,no,[2,1,3],0.0_realk,w1)
   !
   ! Eab[a;b] <= Eab[a;b] - w1[a;Q,k] B[Q,k;b]
   call dgemm('n','n',nv,nv,nx*no,-1.0_realk,w1,nv,Bov,nx*no,1.0_realk,Eab,nv)

   ! Get T1-transformed fock matrix ~F_ij
   ! ------------------------------------
   !
   ! w1[alpha;j] <= t1fock[alpha;beta] yo[beta;j]
   call dgemm('n','n',nb,no,nb,1.0_realk,t1fock,nb,yo,nb,0.0_realk,w1,nb)
   !
   ! Eij[i;j] <= Co[alpha;i]^T w1[alpha;j]
   call dgemm('t','n',no,no,nb,1.0_realk,Co,nb,w1,nb,0.0_realk,Eij,no)


   ! Get rest of Eij contributions
   ! -----------------------------
   !
   ! w1[j,Q,c] <= B[Q,j,c] (reordering)
   call array_reorder_3d(1.0_realk,Bov,nx,no,nv,[2,1,3],0.0_realk,w1)
   !
   ! Eij[i;j] <= Eij[i;j] + Y[Q,c;i]^T w1[j;Q,c]^T
   call dgemm('t','t',no,no,nx*nv,1.0_realk,Yinter,nx*nv,w1,no,1.0_realk,Eij,no)

   call mem_dealloc(w1)

end subroutine get_E_intermediates


!> \brief  Calculate Ebar-intermediate needed for the RHS of the transition mult.
!> \author Pablo Baudin
!> \date   Jul. 2016
!
! E_ab = ~F_ab - sum_{Q,k} Y[Q,a,i] B[Q,i,b]
! E_ij = ~F_ij + sum_{Q,a} B[Q,i,a] Y[Q,a,j]
!
subroutine get_Ebar_intermediates(nx,nb,no,nv,t1fock,r1fock,co,cv,yo,xv,ybo,xbv,Eab,Eij,Yinter,Bov)

   implicit none

   !> orbital dimentions
   integer, intent(in) :: nx, nb, no, nv 
   !> transformed AO fock matrices
   real(realk), intent(in) :: t1fock(nb,nb), r1fock(nb,nb)
   !> transformation matrices
   real(realk), intent(in) :: co(nb,no), cv(nb,nv)
   real(realk), intent(in) :: yo(nb,no), xv(nb,nv)
   real(realk), intent(in) :: ybo(nb,no), xbv(nb,nv)
   !> Ebar intermediates
   real(realk), intent(inout) :: Eab(nv,nv), Eij(no,no)
   !> Y intermediates from t2
   real(realk), intent(in) :: Yinter(nx,nv,no)
   !> Bov 3 center integral
   real(realk), intent(in) :: Bov(nx,no,nv)

   !> local variables
   real(realk), pointer :: w1(:)
   integer :: w1size

   w1size = max(nv*nb, nb*no, nx*nv*no)
   call mem_alloc(w1,w1size,"ricc2 Ebar int w1")

   ! Get transformed fock matrix ~F_ab
   ! ------------------------------------
   !
   ! w1[a,beta] = sum_alpha xbv[alpha,a]^T t1fock[alpha,beta]
   call dgemm('t','n',nv,nb,nb,1.0_realk,xbv,nb,t1fock,nb,0.0_realk,w1,nv)
   !
   ! w1[a,beta] += sum_alpha xv[alpha,a]^T r1fock[alpha,beta]
   call dgemm('t','n',nv,nb,nb,1.0_realk,xv,nb,r1fock,nb,1.0_realk,w1,nv)
   !
   ! Eab[a;b] = sum_beta w1[a,beta] cv[beta,b]
   call dgemm('n','n',nv,nv,nb,1.0_realk,w1,nv,cv,nb,0.0_realk,Eab,nv)


   ! Get rest of Eab contributions
   ! -----------------------------
   !
   ! w1[a,Q,k] <= Y[Q,a,k] (reordering)
   call array_reorder_3d(1.0_realk,Yinter,nx,nv,no,[2,1,3],0.0_realk,w1)
   !
   ! Eab[a;b] <= Eab[a;b] - w1[a;Q,k] B[Q,k;b]
   call dgemm('n','n',nv,nv,nx*no,-1.0_realk,w1,nv,Bov,nx*no,1.0_realk,Eab,nv)

   ! Get transformed fock matrix ~F_ij
   ! ------------------------------------
   !
   ! w1[alpha,j] = sum_beta t1fock[alpha,beta] ybo[beta,j]
   call dgemm('n','n',nb,no,nb,1.0_realk,t1fock,nb,ybo,nb,0.0_realk,w1,nb)
   !
   ! w1[alpha,j] += sum_beta r1fock[alpha,beta] yo[beta,j]
   call dgemm('n','n',nb,no,nb,1.0_realk,r1fock,nb,yo,nb,1.0_realk,w1,nb)
   !
   ! Eab[i;j] = sum_alpha co[alpha,i]^T w1[alpha,j] 
   call dgemm('t','n',no,no,nb,1.0_realk,co,nb,w1,nb,0.0_realk,Eij,no)


   ! Get rest of Eij contributions
   ! -----------------------------
   !
   ! w1[i,Q,c] <= B[Q,i,c] (reordering)
   call array_reorder_3d(1.0_realk,Bov,nx,no,nv,[2,1,3],0.0_realk,w1)
   !
   ! Eij[i;j] <= sum_{Q,c} w1[i;Q,c] Y[Q,c;j]
   call dgemm('n','n',no,no,nx*nv,1.0_realk,w1,no,Yinter,nx*nv,1.0_realk,Eij,no)

   call mem_dealloc(w1)

end subroutine get_Ebar_intermediates


!> \brief  Calculate t1 or b1 transformed MO fock matrix
!> \author Pablo Baudin
!> \date   Nov. 2015
!
! F_ia = 2 sum_Q interQ[Q] Bov[Q;i,a] - sum_{Q,j,b} Bov[Q,j;a] Bov[Q;i;b] x1[j;b]
!
! interQ[Q] = sum_{j,b} Bov[Q;j,b] x1[j,b]
subroutine get_x1trans_mo_fock(nx,nb,no,nv,x1,interQ,Bov,fov)

   implicit none

   !> orbital dimentions
   integer, intent(in) :: nx, nb, no, nv 
   !> Singles amplitudes or trial vector
   real(realk), intent(in) :: x1(no,nv)
   !> intermediates
   real(realk), intent(inout) :: interQ(nx)
   !> 3-center MO integral (occupied, virtual)
   real(realk), intent(in) :: Bov(nx,no,nv)
   !> T1/B1 transformed fock matrix
   real(realk), intent(inout) :: fov(no,nv)

   !> working arrays
   real(realk), pointer :: w1(:), w2(:)
   real(realk) :: fac, coul, exch

   fac = 1.0_realk
   coul = 2.0_realk*fac
   exch = -fac

   ! Get intermediate inter^Q = sum_kc B^Q_kc t_kc
   ! ---------------------------------------------
   !
   ! interQ[Q] <= Bov[Q,k,c] t[k,c]
   call dgemv('n',nx,no*nv,1.0_realk,Bov,nx,x1,1,0.0_realk,interQ,1)


   ! Get x1-transformed MO fock matrix F_ia
   ! --------------------------------------
   !
   call mem_alloc(w1,nx*no*no,"x1trans_mo_fock w1")
   call mem_alloc(w2,nx*no*no,"x1trans_mo_fock w2")
   !
   ! w1[Q,i;j] <=  Bov[Q,i;b] x1[j;b]^T
   call dgemm('n','t',nx*no,no,nv,1.0_realk,Bov,nx*no,x1,no,0.0_realk,w1,nx*no)
   !
   ! w2[i,Q,j] <= w1[Q,i,j] (reordering)
   call array_reorder_3d(1.0_realk,w1,nx,no,no,[2,1,3],0.0_realk,w2)
   !
   ! fov[i,a] <= w2[i;Q,j] Bov[Q,j;a]
   call dgemm('n','n',no,nv,nx*no,1.0_realk,w2,no,Bov,nx*no,0.0_realk,fov,no)
   !
   ! fov[i,a] <= 2 Bov[Q;i,a]^T interQ[Q] - fov[i,a]
   call dgemv('t',nx,no*nv,coul,Bov,nx,interQ,1,exch,fov,1)
   !
   call mem_dealloc(w1)
   call mem_dealloc(w2)

end subroutine get_x1trans_mo_fock


!> \brief  Calculate t1 or b1 transformed MO fock matrix
!> \author Pablo Baudin
!> \date   Mar. 2016
!
! Get sigma I contribution to left transformation
subroutine get_sigmaI_left(nx,nb,no,nv,Cinter,interQ,Bov,sigma1)

   implicit none

   !> orbital dimentions
   integer, intent(in) :: nx, nb, no, nv 
   !> C intermediate (t2 contracted with b1)
   real(realk), intent(in) :: Cinter(nv,no)
   !> intermediates
   real(realk), intent(inout) :: interQ(nx)
   !> 3-center MO integral (occupied, virtual)
   real(realk), intent(in) :: Bov(nx,no,nv)
   !> linear-transformed vector
   real(realk), intent(inout) :: sigma1(nv,no)

   !> working arrays
   real(realk), pointer :: w1(:), w2(:)
   integer :: wsize


   wsize = max(nv*no, nx*no*no, nx*no*nv)
   call mem_alloc(w1,wsize,"ricc2 sigmaI left w1")
   call mem_alloc(w2,nx*no*no,"ricc2 sigmaI left w1")

   ! Get intermediate inter^Q = sum_kc B^Q_kc C_kc
   ! ---------------------------------------------
   !
   ! w1[k,c] <= Cinter[c,k]
   call array_reorder_2d(1.0_realk,Cinter,nv,no,[2,1],0.0_realk,w1)
   !
   ! interQ[Q] <= Bov[Q,k,c] w1[k,c]
   call dgemv('n',nx,no*nv,1.0_realk,Bov,nx,w1,1,0.0_realk,interQ,1)


   ! Get linear-transformed contribution (Fock like)
   ! -----------------------------------------------
   !
   ! w1[Q,i;j] <=  Bov[Q,i;b] C[b;j]
   call dgemm('n','n',nx*no,no,nv,1.0_realk,Bov,nx*no,Cinter,nv,0.0_realk,w1,nx*no)
   !
   ! w2[Q,j,i] <= w1[Q,i,j] (reordering)
   call array_reorder_3d(1.0_realk,w1,nx,no,no,[1,3,2],0.0_realk,w2)
   !
   ! sigma1[a,i] <= Bov[Q,j;a]^T w2[Q,j;i]
   call dgemm('t','n',nv,no,nx*no,1.0_realk,Bov,nx*no,w2,nx*no,0.0_realk,sigma1,nv)
   !
   ! w1[a,i,Q] <= Bov[Q,i,a] (reordering)
   call array_reorder_3d(1.0_realk,Bov,nx,no,nv,[3,2,1],0.0_realk,w1)
   !
   ! sigma1[a,i] <= 2 w1[a,i;Q] interQ[Q] - sigma1[a,i]
   call dgemv('n',nv*no,nx,2.0_realk,w1,nv*no,interQ,1,-1.0_realk,sigma1,1)

   call mem_dealloc(w1)
   call mem_dealloc(w2)

end subroutine get_sigmaI_left


!> \brief  Calculate RI-CC2 Y intermediates and I contribution to the residual/vector
!> \author Pablo Baudin
!> \date   Nov. 2015
!
! This is a general routine for the calculation of Y intermediates
! in RI-CC2 it is valid for both residual calculation and left linear
! transformed vector (linear response).
! The I contribution to the residual or the linear transformed vector
! is also calculated if required.
!
! possibilities:
! --------------
!   job=1: called from residual to get Yintermediates I part 
!   job=2: like job=1 plus correlation energy
!   job=3: called from linear response to get I.1 part (from t2)
!   job=4: called from linear response to get I.2 part (from b2) and Yinter
!          also used in RHS trans. multipliers to get Yinter and Cinter
!   job=5: Same as 4 but for left transformation (I part is done outside)
!   job=6: Calculate Yinter for ground state multiplier's RHS
!   job=7: Calculate Yinter and Yinter2 from tbar2 for trans. mult. RHS
!
! When called for left-transformation with job=1,3, fov contains trial vector 
! and is contracted with doubles GS amplitudes to form Cinter in vector array.
! This is also done for job=4 when called for trans. mult. 
!
subroutine get_Yinter_and_I_contribution(nx,nb,no,nv,eocc,evir,job,ecorr,excit, &
      & vector,t1,b1,fov,Bvo,Bov,Bbarred,Bbar1_vo,Bbar2_vo,Bbar1_ov,Bbar2_ov,Yinter,Yinter2)

   implicit none

   !> orbital dimentions
   integer, intent(in) :: nx, nb, no, nv
   !> orbital energies
   real(realk), intent(in) :: eocc(no), evir(nv)
   !> what kind of job is it (see above):
   integer, intent(in) :: job

   !> correlation energy
   real(realk), intent(inout), optional :: ecorr
   !> guess excitation energy
   real(realk), intent(in), optional :: excit
   !> residual or linear transformed vector depending on job
   real(realk), intent(inout), optional :: vector(nv,no)
   !> singles amplitudes (ground state)
   real(realk), intent(in), optional :: t1(no,nv)
   !> singles amplitudes (transition)
   real(realk), intent(in), optional :: b1(no,nv)
   !> T1/B1 transformed fock matrix
   real(realk), intent(in), optional :: fov(no,nv)
   !> 3-center MO integral 
   real(realk), intent(in), optional :: Bvo(nx,nv,no)
   real(realk), intent(in), optional :: Bov(nx,no,nv)
   real(realk), intent(in), optional :: Bbarred(nx,nv,no)
   real(realk), intent(in), optional :: Bbar1_vo(nx,nv,no)
   real(realk), intent(in), optional :: Bbar2_vo(nx,nv,no)
   real(realk), intent(in), optional :: Bbar1_ov(nx,no,nv)
   real(realk), intent(in), optional :: Bbar2_ov(nx,no,nv)
   !> Y intermediates (outputs)
   real(realk), intent(inout), optional :: Yinter(nx,nv,no)
   real(realk), intent(inout), optional :: Yinter2(nx,nv,no)

   !> local variables
   !  ---------------
   real(realk), pointer :: w1(:), w2(:)
   real(realk) :: div, extra, factor
   integer(kind=long) :: w1size, w2size
   integer :: i,j,a,b,ii,jj,kk, bd, p
   integer :: nbat, ibat, bsta, pos1, pos2, bdim
   logical :: do_Yinter, do_Icont


   ! define what to do depending on job ID
   ! -------------------------------------
   select case(job)
   case(1,2,4)
      ! calculate both Yinter and I contribution
      do_Yinter = .true.
      do_Icont = .true.
   case(5,6,7)
      ! only calculate Yinter
      do_Yinter = .true.
      do_Icont = .false.
   case(3)
      ! only calculate I contribution
      do_Yinter = .false.
      do_Icont = .true.
   case default
      call lsquit("get_Yinter_and_I_contribution: job type unknown",DECinfo%output)
   end select


   ! Determine batch size based on available memory
   ! ----------------------------------------------
   if (job==2) then
      call get_ricc2_doubles_batch_dim(nx,no,nv,nb,w1size,w2size,bdim,no,4)
   else
      call get_ricc2_doubles_batch_dim(nx,no,nv,nb,w1size,w2size,bdim,no,3)
   end if
   call mem_alloc(w1,w1size,"RICC2 Yinter w1")
   call mem_alloc(w2,w2size,"RICC2 Yinter w2")


   ! Batch over occupied index I
   ! ---------------------------
   nbat=(no-1)/bdim + 1 ! number of batches
   bd = bdim ! batch dimension
   bsta = 1  ! starting index in full space
   if (job==2) ecorr = 0.0_realk
   BatchI: do ibat=1,nbat

      if (ibat==nbat) bd = no - bdim*(nbat-1) ! dimenstion of last batch

      ! Calculate relevant integrals depending on job
      ! ---------------------------------------------
      call get_batched_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job,w1,w2, &
         & ecorr,excit,t1,b1,fov,Bvo,Bbar1_vo,Bbar2_vo,Bov,Bbar1_ov,Bbar2_ov)


      ! Calculate Y-intermediates if required
      ! -------------------------------------
      if (do_Yinter) then
         select case(job)
         case(1,2,4)
            ! w1[b,j,P] <= Bov[P,j,b] (reordering)
            call array_reorder_3d(1.0_realk,Bov,nx,no,nv,[3,2,1],0.0_realk,w1)
         case(5,6,7)
            ! w1[b,j,P] <= Bvo[P,b,j] (reordering)
            call array_reorder_3d(1.0_realk,Bvo,nx,nv,no,[2,3,1],0.0_realk,w1)
         end select

         ! Yinter[P;a,I] <= w1[b,j;P]^T w2[a,I:b,j]^T
         call dgemm('t','t',nx,nv*bd,nv*no,1.0_realk,w1,nv*no,w2,nv*bd,0.0_realk,Yinter(1,1,bsta),nx)

         if (job==7) then
            ! Get Yinter2
            !
            ! w1[b,j,P] <= Bbarred[P,b,j] (reordering)
            call array_reorder_3d(1.0_realk,Bbarred,nx,nv,no,[2,3,1],0.0_realk,w1)
            !
            ! Yinter2[P;a,I] <= w1[b,j;P]^T w2[a,I:b,j]^T
            call dgemm('t','t',nx,nv*bd,nv*no,1.0_realk,w1,nv*no,w2,nv*bd,0.0_realk,Yinter2(1,1,bsta),nx)
         end if

      end if

      
      ! Calculate I contribution if required
      ! ------------------------------------
      if (do_Icont) then
         ! w1[b,j] <= fov[j,b] (reordering)
         call array_reorder_2d(1.0_realk,fov,no,nv,[2,1],0.0_realk,w1)

         ! vector[a,I] <= vector[a,I] + w2[a,I;b,j] w1[b,j]
         call dgemv('n',nv*bd,nv*no,1.0_realk,w2,nv*bd,w1,1,1.0_realk,vector(1,bsta),1)
      end if

      bsta = bsta + bd ! starting index for next iteration
   end do BatchI

   call mem_dealloc(w1)
   call mem_dealloc(w2)


end subroutine get_Yinter_and_I_contribution


!> \brief  General routine for the calculation of RI-CC2 doubles vectors in batches.
!          See get_Yinter_and_I_contribution routine for a job ID description.
!
!> \author Pablo Baudin
!> \date   May 2016
subroutine get_batched_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job,w1,w2, &
      & ecorr,excit,t1,b1,fov,Bvo,Bbar1_vo,Bbar2_vo,Bov,Bbar1_ov,Bbar2_ov,twocme)

   implicit none

   !> orbital dimentions
   integer, intent(in) :: nx, nb, no, nv, bd, bsta
   !> orbital energies
   real(realk), intent(in) :: eocc(no), evir(nv)
   !> Job ID, which type of doubles to compute
   integer, intent(in) :: job
   !> working array for integrals
   real(realk), intent(inout) :: w1(:) 
   !> working array, return doubles amplitudes
   real(realk), intent(inout) :: w2(:)

   !> correlation energy
   real(realk), intent(inout), optional :: ecorr
   !> guess excitation energy
   real(realk), intent(in), optional :: excit
   !> singles amplitudes (ground state)
   real(realk), intent(in), optional :: t1(no,nv)
   !> singles amplitudes (transition) or multipliers
   real(realk), intent(in), optional :: b1(no,nv)
   !> transformed fock-like matrix
   real(realk), intent(in), optional :: fov(no,nv)
   !> 3-center MO integrals vir-occ
   real(realk), intent(in), optional :: Bvo(nx,nv,no)
   real(realk), intent(in), optional :: Bbar1_vo(nx,nv,no)
   real(realk), intent(in), optional :: Bbar2_vo(nx,nv,no)
   !> 3-center MO integrals occ-vir
   real(realk), intent(in), optional, target :: Bov(nx,no,nv)
   real(realk), intent(in), optional, target :: Bbar1_ov(nx,no,nv)
   real(realk), intent(in), optional, target :: Bbar2_ov(nx,no,nv)
   !> calculate 2*coulomb - exchange contributions
   logical, intent(in), optional :: twocme

   !> local variables
   !  ---------------
   real(realk), pointer :: w3(:), temp(:,:,:)
   real(realk) :: exc, ec1, ec2, div, extra
   integer :: i,j,a,b,ii,jj,kk, p
   integer :: nbat, ibat, pos1, pos2
   integer :: funit
   logical :: master, do_twocme

   ec1 = 0.0_realk
   ec2 = 0.0_realk
   exc = 0.0_realk
   if (present(excit)) exc = excit

   ! Get CCS model by putting zeros in the doubles
   if (DECinfo%ccresp%CCS_HACK) then
      w2 = 0.0_realk
      return
   end if

   ! Calculate batch of 2 electron integrals depending on job ID
   ! -----------------------------------------------------------
   select case (job)
   case(1,2,3)
      ! Get T1-transformed integral g_aibj = sum_Q B^Q_ai B^Q_bj
      ! w1[a,I;b,j] <= Bvo[Q;a,I]^T Bvo[Q;b,j]
      call dgemm('t','n',nv*bd,nv*no,nx,1.0_realk,Bvo(1,1,bsta),nx,Bvo,nx,0.0_realk,w1,nv*bd)

   case(4)
      ! Calculate B1-transformed integrals for B2 vector (right-transfo)
      ! w1[a,I;b,j]
      call dgemm('t','n',nv*bd,nv*no,nx,1.0_realk,Bbar1_vo(1,1,bsta),nx,Bvo,nx,0.0_realk,w1,nv*bd)
      call dgemm('t','n',nv*bd,nv*no,nx,1.0_realk,Bbar2_vo(1,1,bsta),nx,Bvo,nx,1.0_realk,w1,nv*bd)
      call dgemm('t','n',nv*bd,nv*no,nx,1.0_realk,Bvo(1,1,bsta),nx,Bbar1_vo,nx,1.0_realk,w1,nv*bd)
      call dgemm('t','n',nv*bd,nv*no,nx,1.0_realk,Bvo(1,1,bsta),nx,Bbar2_vo,nx,1.0_realk,w1,nv*bd)

   case(5)
      ! Calculate B1-transformed integrals for B2 vector (left-transfo)
      ! w1[a,I;j,b]
      temp => Bbar1_ov(:,bsta:bsta+bd-1,:)
      call array_reorder_3d(1.0_realk,temp,nx,bd,nv,[1,3,2],0.0_realk,w2)
      call dgemm('t','n',nv*bd,no*nv,nx,1.0_realk,w2,nx,Bov,nx,0.0_realk,w1,nv*bd)
      nullify(temp)
      temp => Bbar2_ov(:,bsta:bsta+bd-1,:)
      call array_reorder_3d(1.0_realk,temp,nx,bd,nv,[1,3,2],0.0_realk,w2)
      call dgemm('t','n',nv*bd,no*nv,nx,1.0_realk,w2,nx,Bov,nx,1.0_realk,w1,nv*bd)
      nullify(temp)

      temp => Bov(:,bsta:bsta+bd-1,:)
      call array_reorder_3d(1.0_realk,temp,nx,bd,nv,[1,3,2],0.0_realk,w2)
      call dgemm('t','n',nv*bd,no*nv,nx,1.0_realk,w2,nx,Bbar1_ov,nx,1.0_realk,w1,nv*bd)
      call dgemm('t','n',nv*bd,no*nv,nx,1.0_realk,w2,nx,Bbar2_ov,nx,1.0_realk,w1,nv*bd)
      nullify(temp)

   case(6)
      ! Get integral g_iajb = sum_Q B^Q_ia B^Q_jb for ground state multipliers
      ! the factor two in front of the eta tensor is absorbed here
      temp => Bov(:,bsta:bsta+bd-1,:)
      call array_reorder_3d(1.0_realk,temp,nx,bd,nv,[1,3,2],0.0_realk,w2)
      ! w1[a,I;j,b] <= Bov[Q;a,I]^T Bov[Q;j,b]
      call dgemm('t','n',nv*bd,no*nv,nx,2.0_realk,w2,nx,Bov,nx,0.0_realk,w1,nv*bd)

   case(7)
      ! Calculate full tbar2, this is a combination of case 5 and 6
      !
      ! Calculate B1-transformed integrals for B2 vector (left-transfo)
      ! w1[a,I;j,b]
      temp => Bbar1_ov(:,bsta:bsta+bd-1,:)
      call array_reorder_3d(1.0_realk,temp,nx,bd,nv,[1,3,2],0.0_realk,w2)
      call dgemm('t','n',nv*bd,no*nv,nx,1.0_realk,w2,nx,Bov,nx,0.0_realk,w1,nv*bd)
      nullify(temp)
      temp => Bbar2_ov(:,bsta:bsta+bd-1,:)
      call array_reorder_3d(1.0_realk,temp,nx,bd,nv,[1,3,2],0.0_realk,w2)
      call dgemm('t','n',nv*bd,no*nv,nx,1.0_realk,w2,nx,Bov,nx,1.0_realk,w1,nv*bd)
      nullify(temp)

      temp => Bov(:,bsta:bsta+bd-1,:)
      call array_reorder_3d(1.0_realk,temp,nx,bd,nv,[1,3,2],0.0_realk,w2)
      call dgemm('t','n',nv*bd,no*nv,nx,1.0_realk,w2,nx,Bbar1_ov,nx,1.0_realk,w1,nv*bd)
      call dgemm('t','n',nv*bd,no*nv,nx,1.0_realk,w2,nx,Bbar2_ov,nx,1.0_realk,w1,nv*bd)
      nullify(temp)

      ! Get integral g_iajb = sum_Q B^Q_ia B^Q_jb for ground state multipliers
      ! the factor two in front of the eta tensor is absorbed here
      temp => Bov(:,bsta:bsta+bd-1,:)
      call array_reorder_3d(1.0_realk,temp,nx,bd,nv,[1,3,2],0.0_realk,w2)
      ! w1[a,I;j,b] <= Bov[Q;a,I]^T Bov[Q;j,b]
      call dgemm('t','n',nv*bd,no*nv,nx,2.0_realk,w2,nx,Bov,nx,1.0_realk,w1,nv*bd)

   case default
      call lsquit("get_batched_doubles_vectors: unkown job input",DECinfo%output)
   end select

   ! get non-T1 transformed integrals if correlation energy is required
   if (job==2) then
      call mem_alloc(w3,int(bd*nv*no*nv,kind=long),"RICC2 doubles w3")
      temp => Bov(:,bsta:bsta+bd-1,:)
      call array_reorder_3d(1.0_realk,temp,nx,bd,nv,[1,3,2],0.0_realk,w2)
      ! w3[a,I;j,b] <= w2[Q;a,I]^T Bov[Q;j,b]
      call dgemm('t','n',nv*bd,no*nv,nx,1.0_realk,w2,nx,Bov,nx,0.0_realk,w3,nv*bd)
   end if

   ! calculate 2*coulomb - exchange contribution by default
   do_twocme = .true.
   if (present(twocme)) do_twocme = twocme


   ! Get doubles amplitudes or excitation vector (in w2)
   ! ---------------------------------------------------
   !
   ! w2[a,I,b,j] <= (2 w1[a,I,b,j] - w1[a,j,b,I])/(eo[I] - ev[a] + eo[j] - ev[b] + (exc))
   !$OMP PARALLEL DEFAULT(NONE) PRIVATE(i,a,j,b,ii,jj,kk,div,pos1,pos2,extra) &
   !$OMP SHARED(no,nv,bd,bsta,job,b1,fov,eocc,evir,exc,do_twocme,w1,w2,w3,t1) &
   !$OMP REDUCTION(+:ec1,ec2)
   extra = 0.0_realk
   !$OMP DO COLLAPSE(3)
   do j=1,no
      do b=1,nv
         do i=1,bd
            do a=1,nv


               ! Fock matrix contributions for left-transformation
               ! -------------------------------------------------
               pos1 = i + bsta - 1

               select case(job)
               case(1,2,3,4)
                  ii = a + (i-1)*nv + (b-1)*nv*bd + (j-1)*nv*bd*nv
                  jj = b + (i-1)*nv + (a-1)*nv*bd + (j-1)*nv*bd*nv

               case(5,7)
                  extra = 2.0_realk*b1(pos1,a)*fov(j,b) - b1(pos1,b)*fov(j,a) &
                     & + 2.0_realk*b1(j,b)*fov(pos1,a) - b1(j,a)*fov(pos1,b)
                  ii = a + (i-1)*nv + (j-1)*bd*nv + (b-1)*bd*nv*no
                  jj = b + (i-1)*nv + (j-1)*bd*nv + (a-1)*bd*nv*no

               case(6)
                  ii = a + (i-1)*nv + (j-1)*bd*nv + (b-1)*bd*nv*no
                  jj = b + (i-1)*nv + (j-1)*bd*nv + (a-1)*bd*nv*no

               end select

               kk = a + (i-1)*nv + (b-1)*nv*bd + (j-1)*nv*bd*nv
               div = eocc(pos1) - evir(a) + eocc(j) - evir(b) + exc


               ! Main doubles vector
               ! -------------------
               if (do_twocme) then
                  w2(kk) = (2.0_realk*w1(ii) - w1(jj) + extra)/div
               else
                  w2(kk) = (w1(ii) + extra)/div
               end if


               ! Correlation energy
               ! ------------------
               if (job==2) then
                  pos2 = a + (i-1)*nv + (j-1)*bd*nv + (b-1)*bd*nv*no
                  ec1 = ec1 + (2.0_realk*t1(pos1,a)*t1(j,b) - t1(pos1,b)*t1(j,a))*w3(pos2)
                  ec2 = ec2 + w2(kk)*w3(pos2)
               end if

            end do
         end do
      end do
   end do
   !$OMP END DO
   !$OMP END PARALLEL

   if (job==2) then
      ecorr = ecorr + ec1 + ec2
      call mem_dealloc(w3)
   end if

end subroutine get_batched_doubles_vectors


!> \brief  General routine for the calculation of RI-CC2 doubles vectors in batches.
!          See get_Yinter_and_I_contribution routine for a job ID description.
!          adaptation of get_batched_doubles_vectors for batching over virtual index
!
!> \author Pablo Baudin
!> \date   May 2016
subroutine get_batched_vir_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job,w1,w2, &
      & ecorr,excit,t1,b1,fov,Bvo,Bbar1_vo,Bbar2_vo,Bov,Bbar1_ov,Bbar2_ov,twocme)

   implicit none

   !> orbital dimentions
   integer, intent(in) :: nx, nb, no, nv, bd, bsta
   !> orbital energies
   real(realk), intent(in) :: eocc(no), evir(nv)
   !> Job ID, which type of doubles to compute
   integer, intent(in) :: job
   !> working array for integrals
   real(realk), intent(inout) :: w1(:) 
   !> working array, return doubles amplitudes
   real(realk), intent(inout) :: w2(:)

   !> correlation energy
   real(realk), intent(inout), optional :: ecorr
   !> guess excitation energy
   real(realk), intent(in), optional :: excit
   !> singles amplitudes (ground state)
   real(realk), intent(in), optional :: t1(no,nv)
   !> singles amplitudes (transition) or multipliers
   real(realk), intent(in), optional :: b1(no,nv)
   !> transformed fock-like matrix
   real(realk), intent(in), optional :: fov(no,nv)
   !> 3-center MO integrals vir-occ
   real(realk), intent(in), optional, target :: Bvo(nx,nv,no)
   real(realk), intent(in), optional, target :: Bbar1_vo(nx,nv,no)
   real(realk), intent(in), optional, target :: Bbar2_vo(nx,nv,no)
   !> 3-center MO integrals occ-vir
   real(realk), intent(in), optional :: Bov(nx,no,nv)
   real(realk), intent(in), optional :: Bbar1_ov(nx,no,nv)
   real(realk), intent(in), optional :: Bbar2_ov(nx,no,nv)
   !> calculate 2*coulomb - exchange contributions
   logical, intent(in), optional :: twocme

   !> local variables
   !  ---------------
   real(realk), pointer :: w3(:), temp(:,:,:)
   real(realk) :: exc, ec1, ec2, div, extra
   integer :: i,j,a,b,ii,jj,kk, p
   integer :: nbat, ibat, pos1, pos2
   integer :: funit
   logical :: master, do_twocme

   ec1 = 0.0_realk
   ec2 = 0.0_realk
   exc = 0.0_realk
   if (present(excit)) exc = excit


   ! Calculate batch of 2 electron integrals depending on job ID
   ! -----------------------------------------------------------
   select case (job)
   case(1,2,3)
      ! Get T1-transformed integral g_aibj = sum_Q B^Q_ai B^Q_bj
      temp => Bvo(:,bsta:bsta+bd-1,:)
      call array_reorder_3d(1.0_realk,temp,nx,bd,no,[1,3,2],0.0_realk,w2)
      ! w1[i,A;b,j] <= Bvo[Q;A,i]^T Bvo[Q;b,j]
      call dgemm('t','n',bd*no,nv*no,nx,1.0_realk,w2,nx,Bvo,nx,0.0_realk,w1,bd*no)
      nullify(temp)

   case(4)
      ! Calculate B1-transformed integrals for B2 vector (right-transfo)
      ! w1[i,A;b,j]
      temp => Bbar1_vo(:,bsta:bsta+bd-1,:)
      call array_reorder_3d(1.0_realk,temp,nx,bd,no,[1,3,2],0.0_realk,w2)
      call dgemm('t','n',bd*no,nv*no,nx,1.0_realk,w2,nx,Bvo,nx,0.0_realk,w1,bd*no)
      nullify(temp)
      temp => Bbar2_vo(:,bsta:bsta+bd-1,:)
      call array_reorder_3d(1.0_realk,temp,nx,bd,no,[1,3,2],0.0_realk,w2)
      call dgemm('t','n',bd*no,nv*no,nx,1.0_realk,w2,nx,Bvo,nx,1.0_realk,w1,bd*no)
      nullify(temp)

      temp => Bvo(:,bsta:bsta+bd-1,:)
      call array_reorder_3d(1.0_realk,temp,nx,bd,no,[1,3,2],0.0_realk,w2)
      call dgemm('t','n',bd*no,nv*no,nx,1.0_realk,w2,nx,Bbar1_vo,nx,1.0_realk,w1,bd*no)
      call dgemm('t','n',bd*no,nv*no,nx,1.0_realk,w2,nx,Bbar2_vo,nx,1.0_realk,w1,bd*no)
      nullify(temp)

   case(5)
      ! Calculate B1-transformed integrals for B2 vector (left-transfo)
      ! w1[i,A;j,b]
      call dgemm('t','n',no*bd,no*nv,nx,1.0_realk,Bbar1_ov(1,1,bsta),nx,Bov,nx,0.0_realk,w1,no*bd)
      call dgemm('t','n',no*bd,no*nv,nx,1.0_realk,Bbar2_ov(1,1,bsta),nx,Bov,nx,1.0_realk,w1,no*bd)
      call dgemm('t','n',no*bd,no*nv,nx,1.0_realk,Bov(1,1,bsta),nx,Bbar1_ov,nx,1.0_realk,w1,no*bd)
      call dgemm('t','n',no*bd,no*nv,nx,1.0_realk,Bov(1,1,bsta),nx,Bbar2_ov,nx,1.0_realk,w1,no*bd)

   case(6)
      ! Get integral g_iajb = sum_Q B^Q_ia B^Q_jb for ground state multipliers
      ! the factor two in front of the eta tensor is absorbed here
      ! w1[i,A;j,b] <= Bov[Q;i,A]^T Bov[Q;j,b]
      call dgemm('t','n',no*bd,no*nv,nx,2.0_realk,Bov(1,1,bsta),nx,Bov,nx,0.0_realk,w1,no*bd)

   case(7)
      ! Calculate full tbar2, this is a combination of case 5 and 6
      !
      ! Calculate B1-transformed integrals for B2 vector (left-transfo)
      ! w1[i,A;j,b]
      call dgemm('t','n',no*bd,no*nv,nx,1.0_realk,Bbar1_ov(1,1,bsta),nx,Bov,nx,0.0_realk,w1,no*bd)
      call dgemm('t','n',no*bd,no*nv,nx,1.0_realk,Bbar2_ov(1,1,bsta),nx,Bov,nx,1.0_realk,w1,no*bd)
      call dgemm('t','n',no*bd,no*nv,nx,1.0_realk,Bov(1,1,bsta),nx,Bbar1_ov,nx,1.0_realk,w1,no*bd)
      call dgemm('t','n',no*bd,no*nv,nx,1.0_realk,Bov(1,1,bsta),nx,Bbar2_ov,nx,1.0_realk,w1,no*bd)

      call dgemm('t','n',no*bd,no*nv,nx,2.0_realk,Bov(1,1,bsta),nx,Bov,nx,1.0_realk,w1,no*bd)

   case default
      call lsquit("get_batched_vir_doubles_vectors: unkown job input",DECinfo%output)
   end select

   ! get non-T1 transformed integrals if correlation energy is required
   if (job==2) then
      call mem_alloc(w3,int(bd*nv*no*nv,kind=long),"RICC2 doubles w3")
      ! w3[i,A;j,b] <= Bov[Q;i,A]^T Bov[Q;j,b]
      call dgemm('t','n',no*bd,no*nv,nx,1.0_realk,Bov(1,1,bsta),nx,Bov,nx,0.0_realk,w3,no*bd)
   end if

   ! calculate 2*coulomb - exchange contribution by default
   do_twocme = .true.
   if (present(twocme)) do_twocme = twocme


   ! Get doubles amplitudes or excitation vector (in w2)
   ! ---------------------------------------------------
   !
   !$OMP PARALLEL DEFAULT(NONE) PRIVATE(i,a,j,b,ii,jj,kk,div,pos1,pos2,extra) &
   !$OMP SHARED(no,nv,bd,bsta,job,b1,fov,eocc,evir,exc,do_twocme,w1,w2,w3,t1) &
   !$OMP REDUCTION(+:ec1,ec2)
   extra = 0.0_realk
   !$OMP DO COLLAPSE(3)
   do j=1,no
      do b=1,nv
         do i=1,no
            do a=1,bd


               ! Fock matrix contributions for left-transformation
               ! -------------------------------------------------
               pos1 = a + bsta - 1

               select case(job)
               case(1,2,3,4)
                  ii = i + (a-1)*no + (b-1)*no*bd + (j-1)*no*bd*nv
                  jj = j + (a-1)*no + (b-1)*no*bd + (i-1)*no*bd*nv

               case(5,7)
                  extra = 2.0_realk*b1(i,pos1)*fov(j,b) - b1(j,pos1)*fov(i,b) &
                      & + 2.0_realk*b1(j,b)*fov(i,pos1) - b1(i,b)*fov(j,pos1)
                  ii = i + (a-1)*no + (j-1)*no*bd + (b-1)*no*bd*no
                  jj = j + (a-1)*no + (i-1)*no*bd + (b-1)*no*bd*no

               case(6)
                  ii = i + (a-1)*no + (j-1)*no*bd + (b-1)*no*bd*no
                  jj = j + (a-1)*no + (i-1)*no*bd + (b-1)*no*bd*no

               end select

               kk = a + (i-1)*bd + (b-1)*bd*no + (j-1)*bd*no*nv
               div = eocc(i) - evir(pos1) + eocc(j) - evir(b) + exc


               ! Main doubles vector
               ! -------------------
               if (do_twocme) then
                  w2(kk) = (2.0_realk*w1(ii) - w1(jj) + extra)/div
               else
                  w2(kk) = (w1(ii) + extra)/div
               end if


               ! Correlation energy (very expensive)
               ! -----------------------------------
               if (job==2) then
                  pos2 = i + (a-1)*no + (j-1)*no*bd + (b-1)*no*bd*no
                  ec1 = ec1 + (2.0_realk*t1(i,pos1)*t1(j,b) - t1(j,pos1)*t1(i,b))*w3(pos2)
                  ec2 = ec2 + w2(kk)*w3(pos2)
               end if

            end do
         end do
      end do
   end do
   !$OMP END DO
   !$OMP END PARALLEL

   if (job==2) then
      ecorr = ecorr + ec1 + ec2
      call mem_dealloc(w3)
   end if

end subroutine get_batched_vir_doubles_vectors


!> \brief  Calculate J and G contributions to RI-CC2 residual/linear trans. vector
!> \author Pablo Baudin
!> \date   Nov. 2015
!
! For left transformation this routine is called with (also used for trans. mult RHS):
!   interQ = sum_ck b[c,k] Bvo[Q,~c,~k]
!   Boo T1-transformation is reversed
!   yo => Co
!   Cv => xv (xbv for trans. mult RHS)
!   xv => Cv
subroutine get_J_and_G_contributions(nx,nb,no,nv,yo,Cv,xv,Boo,interQ,Yinter,vector,x1,lsit)

   implicit none

   !> orbital dimensions
   integer, intent(in) :: nx, nb, no, nv
   !> transformation matrices
   real(realk), intent(in) :: yo(nb,no), Cv(nb,nv), xv(nb,nv)
   !> 3-center MO integrals
   real(realk), intent(in) :: Boo(nx,no,no)
   !> I intermediates (B*x)
   real(realk), intent(in) :: interQ(nx)
   !> Y intermediates
   real(realk), intent(inout) :: Yinter(nx,nv,no)
   !> residual or linear transformed vector depending on job
   real(realk), intent(inout) :: vector(nv,no)
   !> Singles amplitudes or trial vector
   real(realk), intent(in) :: x1(no,nv)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   real(realk), pointer :: VPQ(:), w1(:), w2(:), Bxa(:)
   integer(kind=long) :: w1size, w2size
   logical :: fullRHS

   ! integral stuff
   type(batchtoorb), pointer :: batch2orb(:)
   integer, pointer :: orb2batch(:), nshells(:), batchindex(:), batchdim(:), nsx(:), nsb(:)
   integer :: iCenter, real_max_dim, nbat, oper, output, bsta, bend, ibat, pos, bdim
   character :: intspec(5)
   type(DECscreenItem) :: screen_rhs
   logical :: do_screen_batch


   ! Set 3-center integrals specifications
   ! -------------------------------------
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator

   output = DECinfo%output


   ! Calculate (P|Q)^(-1/2)
   ! ----------------------
   call ricc2_get_VPQ(nx,VPQ,intspec,lsit)


   ! Get all necesary batch information and array sizes
   ! --------------------------------------------------
   call get_beta_loop_batch_info(1,nx,no,nv,nb,w1size,w2size,real_max_dim, &
      & fullRHS,nsx,nsb,nshells,nbat,batch2orb,orb2batch,batchindex,batchdim,intspec,lsit)

   call mem_alloc(w1,w1size,"JG cont w1")
   call mem_alloc(w2,w2size,"JG cont w2")
   call mem_alloc(Bxa,int(nx*real_max_dim*nv,kind=long),"JG cont Bxa")

   call setup_screening_for_beta_loop(nb,nbat,fullRHS,nshells,nsb,batchindex,batchdim, &
      & intspec,screen_rhs,do_screen_batch,lsit)


   ! Batch over basis set index beta
   ! -------------------------------
   batch_beta: do ibat=1,nbat  
      bdim = batchdim(ibat)                  ! Dimension of beta batch
      bsta = batch2orb(ibat)%orbindex(1)     ! First index in beta batch
      bend = batch2orb(ibat)%orbindex(bdim)  ! Last index in beta batch
      if (do_screen_batch) lsit%setting%lst_gab_rhs => screen_rhs%batchGab(ibat,1)%p


      ! Get Bxa[Q,beta,~a] (the canonical order is [Q,~a,beta])
      ! -------------------------------------------------------
      ! get 3 center integral (Q|beta alpha) batched over beta index only
      call II_GET_3CenterInt(output,output,lsit%setting,nx,bdim,nb,w1,1,batchindex(ibat), &
         & 1,nsx(1),nshells(ibat),nsb(1),fullRHS,intspec(1:4),DECinfo%IntegralThreshold,.true.)

      ! transform last index to virtual MO
      call dgemm('n','n',nx*bdim,nv,nb,1.0_realk,w1,nx*bdim,xv,nb,0.0_realk,Bxa,nx*bdim)


      ! Get Lamda[Q,beta,i] intermediate to contract with Bxa[P,beta,~a]
      ! ----------------------------------------------------------------
      !
      ! w1[i,beta] = yo[beta,i] (reordering)  !! here beta is full
      call array_reorder_2d(1.0_realk,yo,nb,no,[2,1],0.0_realk,w1)
      !
      ! w2[Q;i,beta] = 2 interQ[Q;1] w1[1;i,beta]
      pos = (bsta-1)*no + 1
      call dgemm('n','n',nx,no*bdim,1,2.0_realk,interQ,nx,w1(pos),1,0.0_realk,w2,nx)
      !
      ! w1[Q,i;c] = - Boo[Q,~i;k] t1[k;c] (right-transfor)
      ! w1[Q,i;c] = - Boo[Q,i;~k] t1[k;c] (left-transfor)
      call dgemm('n','n',nx*no,nv,no,-1.0_realk,Boo,nx*no,x1,no,0.0_realk,w1,nx*no)
      !
      ! w1[Q,i,a] += Y[Q,a,i] (reordering)
      call array_reorder_3d(1.0_realk,Yinter,nx,nv,no,[1,3,2],1.0_realk,w1)
      !
      ! w2[Q,i;beta] += w1[Q,i;c] Cv[beta;c]^T 
      call dgemm('n','t',nx*no,bdim,nv,1.0_realk,w1,nx*no,Cv(bsta,1),nb,1.0_realk,w2,nx*no)
      !
      ! w1[Q,beta,i] = w2[Q,i,beta] (reordering)
      call array_reorder_3d(1.0_realk,w2,nx,no,bdim,[1,3,2],0.0_realk,w1)
      !
      ! w2[P,beta,i] = VPQ[P,Q] w1[Q,beta,i]
      call dgemm('n','n',nx,bdim*no,nx,1.0_realk,VPQ,nx,w1,nx,0.0_realk,w2,nx)


      ! Get JG contribution to singles vector
      ! -------------------------------------
      ! vector[a;i] += Bxa[P,beta;a]^T w2[P,beta;i]
      call dgemm('t','n',nv,no,nx*bdim,1.0_realk,Bxa,nx*bdim,w2,nx*bdim,1.0_realk,vector,nv)

   end do batch_beta


   nullify(lsit%setting%lst_gab_lhs)
   nullify(lsit%setting%lst_gab_rhs)
   call free_decscreen(screen_rhs)

   ! free working arrays
   call mem_dealloc(VPQ)
   call mem_dealloc(Bxa)
   call mem_dealloc(w1)
   call mem_dealloc(w2)

   ! free integral stuff
   call mem_dealloc(nsx)
   call mem_dealloc(nsb)
   call mem_dealloc(nshells)
   call mem_dealloc(orb2batch)
   call mem_dealloc(batchdim)
   call mem_dealloc(batchindex)
   do ibat=1,nbat
      call mem_dealloc(batch2orb(ibat)%orbindex)
   end do
   call mem_dealloc(batch2orb)

end subroutine get_J_and_G_contributions


!> \brief  Calculate G-like contribution to RI-CC2 RHS for multipliers
!> \author Pablo Baudin
!> \date   Nov. 2015
subroutine get_G_term_RHS_mult(nx,nb,no,nv,Cv,xv,Yinter,vector,lsit,factor)

   implicit none

   !> orbital dimensions
   integer, intent(in) :: nx, nb, no, nv
   !> transformation matrices
   real(realk), intent(in) :: cv(nb,nv), xv(nb,nv)
   !> Y intermediates
   real(realk), intent(inout) :: Yinter(nx,nv,no)
   !> residual or linear transformed vector depending on job
   real(realk), intent(inout) :: vector(nv,no)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit
   !> factor times G term
   real(realk), intent(in), optional :: factor

   real(realk), pointer :: VPQ(:), w1(:), w2(:), Bxa(:)
   real(realk) :: fac
   integer(kind=long) :: w1size, w2size
   logical :: fullRHS

   ! integral stuff
   type(batchtoorb), pointer :: batch2orb(:)
   integer, pointer :: orb2batch(:), nshells(:), batchindex(:), batchdim(:), nsx(:), nsb(:)
   integer :: iCenter, real_max_dim, nbat, oper, output, bsta, bend, ibat, pos, bdim
   character :: intspec(5)
   type(DECscreenItem) :: screen_rhs
   logical :: do_screen_batch


   ! Set 3-center integrals specifications
   ! -------------------------------------
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator

   output = DECinfo%output
   fac = -1.0_realk
   if (present(factor)) fac = factor


   ! Calculate (P|Q)^(-1/2)
   ! ----------------------
   call ricc2_get_VPQ(nx,VPQ,intspec,lsit)


   ! Get all necesary batch information and array sizes
   ! --------------------------------------------------
   call get_beta_loop_batch_info(1,nx,no,nv,nb,w1size,w2size,real_max_dim, &
      & fullRHS,nsx,nsb,nshells,nbat,batch2orb,orb2batch,batchindex,batchdim,intspec,lsit)

   call mem_alloc(w1,w1size,"G cont RHS gs w1")
   call mem_alloc(w2,w2size,"G cont RHS gs w2")
   call mem_alloc(Bxa,int(nx*real_max_dim*nv,kind=long),"G cont RHS gs Bxa")

   call setup_screening_for_beta_loop(nb,nbat,fullRHS,nshells,nsb,batchindex,batchdim, &
      & intspec,screen_rhs,do_screen_batch,lsit)


   ! Batch over basis set index beta
   ! -------------------------------
   batch_beta: do ibat=1,nbat  
      bdim = batchdim(ibat)                  ! Dimension of beta batch
      bsta = batch2orb(ibat)%orbindex(1)     ! First index in beta batch
      bend = batch2orb(ibat)%orbindex(bdim)  ! Last index in beta batch
      if (do_screen_batch) lsit%setting%lst_gab_rhs => screen_rhs%batchGab(ibat,1)%p


      ! Get Bxa[Q,beta,~a] (the canonical order is [Q,~a,beta])
      ! -------------------------------------------------------
      ! get 3 center integral (Q|beta alpha) batched over beta index only
      call II_GET_3CenterInt(output,output,lsit%setting,nx,bdim,nb,w1,1,batchindex(ibat), &
         & 1,nsx(1),nshells(ibat),nsb(1),fullRHS,intspec(1:4),DECinfo%IntegralThreshold,.true.)

      ! transform last index to virtual MO
      call dgemm('n','n',nx*bdim,nv,nb,1.0_realk,w1,nx*bdim,cv,nb,0.0_realk,Bxa,nx*bdim)

      
      ! Get Lamda[Q,beta,i] intermediate to contract with Bxa[Q,beta,~a]
      ! ----------------------------------------------------------------
      ! w1[Q,i,a] <= Y[Q,a,i] (reordering)
      call array_reorder_3d(1.0_realk,Yinter,nx,nv,no,[1,3,2],0.0_realk,w1)
      !
      ! w2[Q,i;beta] <= w1[Q,i;a] xv[beta;a]^T
      call dgemm('n','t',nx*no,bdim,nv,1.0_realk,w1,nx*no,xv(bsta,1),nb,0.0_realk,w2,nx*no)
      !
      ! w1[Q,beta,i] <= w2[Q,i,beta] (reordering)
      call array_reorder_3d(1.0_realk,w2,nx,no,bdim,[1,3,2],0.0_realk,w1)
      !
      ! w2[P,beta,i] = VPQ[P,Q] w1[Q,beta,i]
      call dgemm('n','n',nx,bdim*no,nx,1.0_realk,VPQ,nx,w1,nx,0.0_realk,w2,nx)


      ! Get G contribution to RHS
      ! -------------------------
      ! vector[a;i] <= vector[a;i] - Bxa[Q,beta;a]^T w1[Q,beta;i]
      call dgemm('t','n',nv,no,nx*bdim,fac,Bxa,nx*bdim,w2,nx*bdim,1.0_realk,vector,nv)

   end do batch_beta


   nullify(lsit%setting%lst_gab_lhs)
   nullify(lsit%setting%lst_gab_rhs)
   call free_decscreen(screen_rhs)

   ! free working arrays
   call mem_dealloc(VPQ)
   call mem_dealloc(Bxa)
   call mem_dealloc(w1)
   call mem_dealloc(w2)

   ! free integral stuff
   call mem_dealloc(nsx)
   call mem_dealloc(nsb)
   call mem_dealloc(nshells)
   call mem_dealloc(orb2batch)
   call mem_dealloc(batchdim)
   call mem_dealloc(batchindex)
   do ibat=1,nbat
      call mem_dealloc(batch2orb(ibat)%orbindex)
   end do
   call mem_dealloc(batch2orb)

end subroutine get_G_term_RHS_mult


!> Purpose: Get batching information for the calculation of 3 center integrals
!           when batching over only one standard AO index. Calculate batch size
!           depending on available and required memory (dependent on job).
!
!> Author:  Pablo Baudin
!> Date:    Jul. 2016
subroutine get_beta_loop_batch_info(job,nx,no,nv,nb,w1size,w2size,real_max_dim, &
     & fullRHS,nsx,nsb,nshells,nbat,batch2orb,orb2batch,batchindex,batchdim,intspec,lsit,noRED,nvRED)

  implicit none

  !> job index to decide how to calculate the memory requirments
  integer, intent(in) :: job
  !> orbital dimensions
  integer, intent(in) :: nx, no, nv, nb
  !> size of working arrays to be allocated
  integer(kind=long), intent(inout) :: w1size, w2size
  !> real maximum batch dimension
  integer, intent(inout) :: real_max_dim
  !> Are we batching at all?
  logical, intent(inout) :: fullRHS
  !> number of shells in batches or in full Aux/AO dimensions
  integer, pointer, intent(inout) :: nsx(:), nsb(:), nshells(:)
  !> batch information
  integer, intent(inout) :: nbat
  type(batchtoorb), pointer, intent(inout) :: batch2orb(:)
  integer, pointer, intent(inout) :: orb2batch(:), batchindex(:), batchdim(:)
  !> Integral specifications
  character, intent(in) :: intspec(5)
  !> LS item with information needed for integrals
  type(lsitem), intent(inout) :: lsit
  !> Reduced number of occupied and virtual orbitals (needed for CIS(Dp)-NTO integrals)
  integer,intent(in),optional :: noRED,nvRED

  integer :: output, est_max_dim, iCenter
  real(realk) :: factor, free_mem, mem


  output = DECinfo%output
  factor = 0.8_realk 
  fullRHS = .false.
  call get_currently_available_memory(free_mem)
  call determine_maxBatchOrbitalsize(output,lsit%Setting,est_max_dim,intspec(2))
  if(job==10) then
     if( (.not. present(noRED)) .or. (.not. present(nvRED)) ) then
        call lsquit('get_beta_loop_batch_info: noRED and nvRED must be present!',output)
     end if
     call get_ricc2_mem(nx,no,nv,nb,est_max_dim,w1size,w2size,mem,job,noRED=noRED,nvRED=nvRED)
  else
     call get_ricc2_mem(nx,no,nv,nb,est_max_dim,w1size,w2size,mem,job)
  end if

  ! check that memory can be allocated with minimal batch size
  if (mem >= factor*free_mem) then
     write(output,*) "Job type (loop) : ",job
     write(output,*) "Available memory: ",factor*free_mem," GB"
     write(output,*) "Required memory : ",mem," GB"
     call lsquit("Not enough memory in RICC2 beta loop",output)
  end if

  ! increase batch size as much as posible
  if(.not. DECinfo%lofex%minAObatch) then 
     ! Just keep minimum batch if requested

     do while (mem < factor*free_mem)
        est_max_dim = est_max_dim + 1
        if(job==10) then
           call get_ricc2_mem(nx,no,nv,nb,est_max_dim,w1size,w2size,mem,job,noRED=noRED,nvRED=nvRED)
        else
           call get_ricc2_mem(nx,no,nv,nb,est_max_dim,w1size,w2size,mem,job)
        end if

        ! quit loop if the full dim can be allocated
        if (est_max_dim >= nb) then
           fullRHS = .true.
           exit
        end if
     end do
  end if

  ! get total number of shells in the full  auxiliary and standard basis sets
  call get_nshells_in_full(nx,nb,nsx,nsb,intspec,lsit)

  iCenter = 3
  call SetBatchInfo(batch2orb,orb2batch,nshells,batchindex,batchdim,&
       & iCenter,intspec(2),est_max_dim,nb,real_max_dim,nbat,lsit%setting)

  if(job==10) then
     call get_ricc2_mem(nx,no,nv,nb,real_max_dim,w1size,w2size,mem,job,noRED=noRED,nvRED=nvRED)
  else
     call get_ricc2_mem(nx,no,nv,nb,real_max_dim,w1size,w2size,mem,job)
  end if

  if (DECinfo%pl>0) then
     print *, "RI-CC2: beta loop info:"
     print *, "   Job type (loop)        = ",job
     print *, "   Max. batch dimension   = ",real_max_dim
     print *, "   Tot. number of batches = ",nbat
     print *, "   Tot. Memory required   = ",mem," GB"
  end if

end subroutine get_beta_loop_batch_info


!> Purpose: Get batching information for the calculation of RI-CC2 doubles
!           quantities (and contraction of those to get Y-intermediates...)
!           Calculate batch size depending on available and required memory 
!           The required memory depends on the job type.
!
!> Author:  Pablo Baudin
!> Date:    Jul. 2016
subroutine get_ricc2_doubles_batch_dim(nx,no,nv,nb,w1size,w2size,bdim,bmax,job)
   implicit none
   integer, intent(in) :: nx, no, nv, nb
   integer(kind=long), intent(inout) :: w1size, w2size
   integer, intent(inout) :: bdim
   integer, intent(in) :: bmax, job
   real(realk) :: mem, free_mem, factor

   factor = 0.8_realk
   bdim = 1

   call get_currently_available_memory(free_mem)
   call get_ricc2_mem(nx,no,nv,nb,bdim,w1size,w2size,mem,job)

   if (mem >= factor*free_mem) then
      write(DECinfo%output,*) "Available memory: ",factor*free_mem," GB"
      write(DECinfo%output,*) "Required memory : ",mem," GB"
      write(DECinfo%output,*) "job type        : ",job
      call lsquit("get_ricc2_doubles_batch_dim: Not enough memory in residual",DECinfo%output)
   end if
   
   do while (mem < factor*free_mem)
      bdim = bdim + 1
      call get_ricc2_mem(nx,no,nv,nb,bdim,w1size,w2size,mem,job)

      ! quit loop if the full dim can be allocated
      if (bdim >= bmax) then
         bdim = bmax
         exit
      end if
   end do

   if (DECinfo%pl>0) then
      print *, "RI-CC2: doubles loop info:"
      print *, "   Max. batch dimension   = ",bdim
      print *, "   Tot. number of batches = ",(bmax-1)/bdim + 1 ! number of batches
      print *, "   Tot. Memory required   = ",mem," GB"
      print *, "   Job type               = ",job
   end if

end subroutine get_ricc2_doubles_batch_dim


!> Purpose: Depending on job in input, this routine returns the memory requirments
!           of a given part of the ricc2 code and the corresponding working arrays dimensions
!           job = 1: JG contribution routine
!           job = 2: Main (ground state) integral routine
!           job = 3: generation of doubles routine (most expensive loops) No corr energy
!           job = 4: generation of doubles routine (most expensive loops) With corr energy
!           job = 5: Integral routine for right transformation
!           job = 6: generation of doubles from ricc2_normalize_excitation_vectors
!                    also used in get_ricc2_xi_density_matrix (occupied loop)
!           job = 7: generation of doubles from get_ricc2_xi_density_matrix (virtual loop)
!           job = 8: generation of doubles from get_ricc2_eta_density_matrix (occupied loop)
!           job = 9: generation of doubles from get_ricc2_eta_density_matrix (virtual loop)
!           job =10: generation of integrals needed for CIS(Dp) NTOs 
!
!> Author:  Pablo Baudin
!> Date:    Jul. 2016
subroutine get_ricc2_mem(nx,no,nv,nb,bdim,w1size,w2size,mem,job,noRED,nvRED)
   implicit none

   integer, intent(in) :: job,nx,no,nv,nb,bdim
   integer(kind=long), intent(inout) :: w1size, w2size
   real(realk), intent(inout) :: mem
   !> Reduced number of occupied and virtual orbitals (needed for CIS(Dp)-NTO integrals)
   integer,intent(in),optional :: noRED,nvRED
   integer :: imem, nm

   select case(job)
   case(1)
      ! JG contribution routine
      imem = nx*bdim*nv ! Bxa
      w1size = max(nx*no*nv, no*nb, nx*bdim*no, nx*nb*bdim) ! working array 1
      w2size =nx*no*bdim ! working array 2
      imem = imem + w1size + w2size
   case(2)
      ! Main (ground state) integral routine
      nm = no + nv
      w1size = max(nx*bdim*nb, nx*bdim*no, nx*no*nm) ! working array 1
      w2size = nx*bdim*no ! working array 2
      imem = w1size + w2size
      imem = imem + nx*bdim*no ! working array 3
      imem = imem + nx*no*nm + nx*no*nv ! Bop and Bov integrals
      imem = imem + bdim*nm ! xtrans
   case(3)
      ! generation of doubles routine (most expensive loops) 
      ! NO calculation of correlation energy
      w1size = max(nx*no*nv, no*nv, nv*bdim*no*nv)
      w2size = max(nv*bdim*no*nv, nx*bdim*nv)
      imem = w1size + w2size
   case(4)
      ! generation of doubles routine (most expensive loops) 
      ! WITH calculation of correlation energy
      w1size = max(nx*no*nv, no*nv, nv*bdim*no*nv)
      w2size = max(nv*bdim*no*nv, nx*bdim*nv)
      imem = w1size + w2size
      imem = imem + bdim*nv*no*nv ! working array 3
   case(5)
      ! Integral routine for right transformation
      w1size = max(nx*bdim*nb, nx*bdim*no, nx*no*nv) ! working array 1
      w2size = nx*bdim*no ! working array 2
      imem = w1size + w2size
      imem = imem + nx*bdim*no ! working array 3
      imem = imem + nx*no*nv + nx*no*nv ! Bbar1 and Bbar2 integrals
      imem = imem + bdim*nv ! xv_bat 
   case(6)
      ! generation of doubles from ricc2_normalize_excitation_vectors
      ! also used in get_ricc2_xi_density_matrix (occupied loop)
      w1size = nv*bdim*no*nv
      w2size = max(nv*bdim*no*nv, nx*bdim*nv)
      imem = w1size + 2*w2size
   case(7)
      ! generation of doubles from get_ricc2_xi_density_matrix (virtual loop)
      w1size = bdim*no*no*nv
      w2size = max(bdim*no*no*nv, nx*bdim*no)
      imem = w1size + 3*w2size
   case(8)
      ! generation of doubles from get_ricc2_eta_density_matrix (occupied loop)
      w1size = nv*bdim*no*nv
      w2size = max(nv*bdim*no*nv, nx*bdim*nv)
      imem = w1size + 3*w2size
   case(9)
      ! generation of doubles from get_ricc2_eta_density_matrix (virtual loop)
      w1size = bdim*no*no*nv
      w2size = max(bdim*no*no*nv, nx*bdim*no)
      imem = w1size + 4*w2size
   case(10)
      ! generation of integrals needed for CIS(Dp) NTOs
      if( (.not. present(noRED)) .or. (.not. present(nvRED)) ) then
         call lsquit('get_ricc2_mem: noRED and nvRED must be present!',DECinfo%output)
      end if
      w1size = max(nx*bdim*nb,nx*nv*noRED)
      w2size = max(nx*bdim*noRED,nx*bdim*nvRED)
      ! There is also a w3 of the same size as w2 so we multiply by 2
      imem = w1size + 2*w2size
   case default
      call lsquit("get_ricc2_mem: unknow job ID",DECinfo%output)
   end select

   mem = imem*8.0e-9_realk ! in GB

end subroutine get_ricc2_mem


!> \brief  Calculate one-particle ricc2 density matrices for first order properties
!          [denoted with xi super-script in J. Chem. Phys. 117. 6939 (2002)]
!> \Author Pablo Baudin
!> \Date   May 2016
subroutine get_ricc2_xi_density_matrix(nb,no,nv,nm,dens,t1,b1,Co,Cv,xv,yo, &
      & eocc,evir,excit,lsit,tbar1,r1,from_mult)

   implicit none

   !> orbital dimensions
   integer, intent(in) :: nb, no, nv, nm
   !> one-particle (xi) density matrix
   real(realk), intent(inout) :: dens(nm,nm)
   !> singles amplitudes (b1 is either the left vector or the transition multipliers)
   type(tensor), intent(in) :: t1, b1
   !> orbital coef. matrices
   type(tensor), intent(in) :: xv, yo, Co, Cv
   !> orbital energies
   real(realk), intent(in) :: eocc(no), evir(nv)
   !> current excitation energy
   real(realk), intent(in) :: excit
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit
   !> multipliers and right vectors required for transition multipliers
   type(tensor), intent(in), optional :: tbar1, r1
   !> called with b1 = transition multipliers
   logical, intent(in), optional :: from_mult

   !> local variables
   real(realk), pointer :: xbo(:,:), ybv(:,:)
   real(realk), pointer :: Bvo(:,:,:), Bov(:,:,:)
   real(realk), pointer :: Bbar1(:,:,:), Bbar2(:,:,:)
   real(realk), pointer :: Bbar1F(:,:,:), Bbar2F(:,:,:)
   real(realk), pointer :: t1tmp(:,:), b1tmp(:,:), r1tmp(:,:), tb1tmp(:,:)
   real(realk), pointer :: tfov(:,:), rfov(:,:), interQ(:)
   real(realk), pointer :: w1(:), w2(:), t2(:), b2(:), trans(:)

   integer(kind=long) :: trsize, w1size, w2size
   integer :: nx, i, a, pos
   integer :: bdim, nbat, bd, bsta, ibat
   logical :: fm

   nx = lsit%input%molecule%nbastAUX
   dens = 0.0_realk
   fm = .false.
   if (present(from_mult)) fm = from_mult

   ! Get b1 transformation matrices
   ! ------------------------------
   call mem_alloc(xbo,nb,no,'RI-CC2-dens-xi xbo')
   call mem_alloc(ybv,nb,nv,'RI-CC2-dens-xi ybv')
   call get_b1_transformation_matrices_left(nb,no,nv,b1%p%p,xv%p%p,yo%p%p,xbo,ybv)

   ! Get three center integrals in MO basis 
   ! --------------------------------------
   call get_ricc2_integrals(nx,nb,no,nv,co%p%p,yo%p%p,cv%p%p,xv%p%p,Bvo,Bov,lsit)

   call get_b1_ricc2_integrals_left(nx,nb,no,nv,Bbar1,xbo,cv%p%p,Bbar2,co%p%p,ybv,lsit)
   call mem_dealloc(xbo)
   call mem_dealloc(ybv)

   if (fm) then
      ! get integrals needed to calculate F tensor
      ! ------------------------------------------
      trsize = max(no*no, nv*nv)
      call mem_alloc(trans,trsize,"RI-CC2-dens-xi: ex mult trans")
      call mem_alloc(w1,nx*no*nv,"RI-CC2-dens-xi: ex mult w1 1")
      call mem_alloc(w2,nx*no*nx,"RI-CC2-dens-xi: ex mult w2 1")
      !
      ! trans[i,j] = tbar1[a;i]^T r1[a;j]
      call dgemm('t','n',no,no,nv,1.0_realk,tbar1%p%p,nv,r1%p%p,nv,0.0_realk,trans,no)
      !
      ! w1[j,P,a] <= Bov[P,j,a] (reordering)
      call array_reorder_3d(1.0_realk,Bov,nx,no,nv,[2,1,3],0.0_realk,w1)
      !
      ! w2[i;P,a] = trans[i;j] w1[j;P,a]
      call dgemm('n','n',no,nx*nv,no,1.0_realk,trans,no,w1,no,0.0_realk,w2,no)
      call mem_dealloc(w1)
      call mem_alloc(Bbar1F,nx,no,nv,"RI-CC2-dens-xi: ex mult Bbar1F")
      !
      ! Bbar1F[P,i,a] <= -w2[i,P,a] (reordering)
      call array_reorder_3d(-1.0_realk,w2,no,nx,nv,[2,1,3],0.0_realk,Bbar1F)
      call mem_dealloc(w2)
      !
      ! trans[a,b] = tbar1[a,i] r1[b,i]^T
      call dgemm('n','t',nv,nv,no,1.0_realk,tbar1%p%p,nv,r1%p%p,nv,0.0_realk,trans,nv)
      call mem_alloc(Bbar2F,nx,no,nv,"RI-CC2-dens-xi: ex mult Bbar2F")
      !
      ! Bbar2F[P,i,a] = -Bov[P,i;b] trans[b;a]^T
      call dgemm('n','t',nx*no,nv,nv,-1.0_realk,Bov,nx*no,trans,nv,0.0_realk,Bbar2F,nx*no)
      call mem_dealloc(trans)

      ! get R1-transformed fock matrix
      ! ------------------------------
      call mem_alloc(r1tmp,no,nv,'RI-CC2-dens-xi: r1tmp')
      ! r1tmp[i,a] <= r1[a,i] (reordering)
      call array_reorder_2d(1.0_realk,r1%p%p,nv,no,[2,1],0.0_realk,r1tmp)
      call mem_alloc(rfov,no,nv,'RI-CC2-dens-xi rfov')
      call mem_alloc(interQ,nx,'RI-CC2-dens-xi interQ fm')
      call get_x1trans_mo_fock(nx,nb,no,nv,r1tmp,interQ,Bov,rfov)
      call mem_dealloc(interQ)
      call mem_dealloc(r1tmp)

      call mem_alloc(tb1tmp,no,nv,'RI-CC2-dens-xi: tb1tmp')
      ! tb1tmp[i,a] <= tbar1[a,i] (reordering)
      call array_reorder_2d(1.0_realk,tbar1%p%p,nv,no,[2,1],0.0_realk,tb1tmp)
   end if

   ! get t1 transformed fock matrix
   ! ------------------------------
   call mem_alloc(t1tmp,no,nv,'RI-CC2-dens-xi: t1tmp')
   call mem_alloc(b1tmp,no,nv,'RI-CC2-dens-xi: b1tmp')
   call mem_alloc(tfov,no,nv,'RI-CC2-dens-xi tfov')
   call mem_alloc(interQ,nx,'RI-CC2-dens-xi: interQ')

   ! b1tmp[i,a] <= b1[a,i] (reordering)
   call array_reorder_2d(1.0_realk,b1%p%p,nv,no,[2,1],0.0_realk,b1tmp)
   ! t1tmp[i,a] <= t1[a,i] (reordering)
   call array_reorder_2d(1.0_realk,t1%p%p,nv,no,[2,1],0.0_realk,t1tmp)
   call get_x1trans_mo_fock(nx,nb,no,nv,t1tmp,interQ,Bov,tfov)
   call mem_dealloc(interQ)
   call mem_dealloc(t1tmp)


   ! get optimal batch size
   call mem_alloc(w2,nv*no,'RI-CC2-dens-xi: w2')
   call get_ricc2_doubles_batch_dim(nx,no,nv,nb,w1size,w2size,bdim,no,6)
   call mem_alloc(w1,w1size,'RI-CC2-dens-xi: w1')
   call mem_alloc(t2,w2size,'RI-CC2-dens-xi: t2')
   call mem_alloc(b2,w2size,'RI-CC2-dens-xi: b2')

   ! Batch over occupied index I
   ! ===========================
   nbat=(no-1)/bdim + 1 ! number of batches
   bd = bdim ! batch dimension
   bsta = 1  ! starting index in full space
   BatchI: do ibat=1,nbat

      if (ibat==nbat) bd = no - bdim*(nbat-1) ! dimenstion of last batch

      if (fm) then
         ! get doubles transition multipliers
         ! ----------------------------------
         call get_batched_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=5,w1=w1,w2=b2, &
            & excit=-excit,b1=b1tmp,fov=tfov,Bov=Bov,Bbar1_ov=Bbar1,Bbar2_ov=Bbar2)

         ! add f2 matrix
         ! -------------
         ! Use t2 as intermediate
         call get_batched_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=5,w1=w1,w2=t2, &
            & excit=-excit,b1=tb1tmp,fov=rfov,Bov=Bov,Bbar1_ov=Bbar1F,Bbar2_ov=Bbar2F)

         ! add f2 (in t2) to b2
         call daxpy(nv*bd*nv*no,1.0_realk,t2,1,b2,1)

      else 
         ! get left excitation doubles amplitudes
         ! --------------------------------------
         call get_batched_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=5,w1=w1,w2=b2, &
            & excit=excit,b1=b1tmp,fov=tfov,Bov=Bov,Bbar1_ov=Bbar1,Bbar2_ov=Bbar2)

      end if

      ! get ground states doubles amplitudes
      ! ------------------------------------
      call get_batched_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=1,w1=w1,w2=t2, &
         & Bvo=Bvo,twocme=.false.)

      ! get vir-vir part
      ! ----------------
      ! dens[a,b] = b2[a;I,c,j] t2[b;I,c,j]^T
      call dgemm('n','t',nv,nv,bd*nv*no,1.0_realk,b2,nv,t2,nv,1.0_realk,dens(no+1,no+1),nm)

      ! get occ-vir and vir-occ parts
      ! -----------------------------
      ! get 2C-E for t2
      call dcopy(nv*bd*nv*no,t2,1,w1,1)
      call array_reorder_4d(-1.0_realk,t2,nv,bd,nv,no,[3,2,1,4],2.0_realk,w1)
      !
      ! w2[a,I] = w1[a,I;c,k] b1[c,k]
      call dgemv('n',nv*bd,nv*no,1.0_realk,w1,nv*bd,b1%p%p,1,0.0_realk,w2,1)
      !
      ! dens[I,a] <= w2[a,I] (reordering)
      do i=1,bd
         do a=1,nv
            pos = a + (i-1)*nv
            dens(bsta+i-1,no+a) = w2(pos)
         end do
      end do

      bsta = bsta + bd ! starting index for next iteration
   end do BatchI
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(t2)
   call mem_dealloc(b2)

   ! get optimal batch size
   call get_ricc2_doubles_batch_dim(nx,no,nv,nb,w1size,w2size,bdim,nv,7)
   call mem_alloc(w1,w1size,'RI-CC2-dens-xi 2: w1')
   call mem_alloc(w2,w2size,'RI-CC2-dens-xi 2: w2')
   call mem_alloc(t2,w2size,'RI-CC2-dens-xi 2: t2')
   call mem_alloc(b2,w2size,'RI-CC2-dens-xi 2: b2')


   ! Batch over virtual index A
   ! ==========================
   nbat=(nv-1)/bdim + 1 ! number of batches
   bd = bdim ! batch dimension
   bsta = 1  ! starting index in full space
   BatchA: do ibat=1,nbat

      if (ibat==nbat) bd = nv - bdim*(nbat-1) ! dimenstion of last batch

      if (fm) then
         ! get doubles transition multipliers
         ! ----------------------------------
         call get_batched_vir_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=5,w1=w1,w2=b2, &
            & excit=-excit,b1=b1tmp,fov=tfov,Bov=Bov,Bbar1_ov=Bbar1,Bbar2_ov=Bbar2)

         ! add f2 matrix
         ! -------------
         ! Use t2 as intermediate
         call get_batched_vir_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=5,w1=w1,w2=t2, &
            & excit=-excit,b1=tb1tmp,fov=rfov,Bov=Bov,Bbar1_ov=Bbar1F,Bbar2_ov=Bbar2F)

         ! add f2 (in t2) to b2
         call daxpy(bd*no*nv*no,1.0_realk,t2,1,b2,1)

      else 
         ! get left excitation doubles amplitudes
         ! --------------------------------------
         call get_batched_vir_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=5,w1=w1,w2=b2, &
            & excit=excit,b1=b1tmp,fov=tfov,Bov=Bov,Bbar1_ov=Bbar1,Bbar2_ov=Bbar2)

      end if

      ! get ground states doubles amplitudes
      ! ------------------------------------
      call get_batched_vir_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=1,w1=w1,w2=t2, &
         & Bvo=Bvo,twocme=.false.)

      ! get occ-occ part 
      ! ----------------
      call array_reorder_4d(1.0_realk,t2,bd,no,nv,no,[2,1,3,4],0.0_realk,w1)
      call array_reorder_4d(1.0_realk,b2,bd,no,nv,no,[2,1,3,4],0.0_realk,w2)
      !
      ! dens[i,j] = - w1[i;A,b,k] w2[j;A,b,k]^T
      call dgemm('n','t',no,no,bd*nv*no,-1.0_realk,w1,no,w2,no,1.0_realk,dens,nm)

      bsta = bsta + bd ! starting index for next iteration
   end do BatchA


   ! get vir-occ part
   ! ----------------
   do i=1,no
      do a=1,nv
         pos = a + (i-1)*nv
         dens(no+a,i) = b1%p%p(pos)
      end do
   end do

   ! free stuff
   ! ----------
   if (fm) then
      call mem_dealloc(tb1tmp)
      call mem_dealloc(rfov)
      call mem_dealloc(Bbar1F)
      call mem_dealloc(Bbar2F)
   end if
   call mem_dealloc(t2)
   call mem_dealloc(b2)
   call mem_dealloc(b1tmp)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(tfov)
   call mem_dealloc(Bov)
   call mem_dealloc(Bvo)
   call mem_dealloc(Bbar1)
   call mem_dealloc(Bbar2)

end subroutine get_ricc2_xi_density_matrix


!> \brief  Calculate one-particle ricc2 density matrices for first order properties
!          [denoted with eta super-script in J. Chem. Phys. 117. 6939 (2002)]
!          Note: The eta matrix is accumulated in the dens array!
!
!> \Author Pablo Baudin
!> \Date   Jul. 2016
subroutine get_ricc2_eta_density_matrix(nb,no,nv,nm,dens,t1,tbar1,r1,Co,Cv,xv,yo, &
         & eocc,evir,excit,lsit)

   implicit none

   !> orbital dimensions
   integer, intent(in) :: nb, no, nv, nm
   !> one-particle (xi) density matrix
   real(realk), intent(inout) :: dens(nm,nm)
   !> singles: ground state amplitudes and multipliers and transition amplitudes
   type(tensor), intent(in) :: t1, tbar1, r1
   !> orbital coef. matrices
   type(tensor), intent(in) :: xv, yo, Co, Cv
   !> orbital energies
   real(realk), intent(in) :: eocc(no), evir(nv)
   !> current excitation energy
   real(realk), intent(in) :: excit
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   !> local variables
   real(realk), pointer :: xbo(:,:), ybv(:,:)
   real(realk), pointer :: xbv(:,:), ybo(:,:)
   real(realk), pointer :: Bvo(:,:,:), Bov(:,:,:)
   real(realk), pointer :: Bbar1_vo(:,:,:), Bbar2_vo(:,:,:)
   real(realk), pointer :: Bbar1_ov(:,:,:), Bbar2_ov(:,:,:)

   real(realk), pointer :: t1tmp(:,:), tb1tmp(:,:)
   real(realk), pointer :: tfov(:,:), interQ(:)
   real(realk), pointer :: w1(:), w2(:), w3(:), r2(:), t2(:), tb2(:)

   integer(kind=long) :: w1size, w2size
   integer :: nx, i, a, pos1, pos2, pos3
   integer :: bdim, nbat, bd, bsta, ibat

   nx = lsit%input%molecule%nbastAUX

   ! Get r1 and tbar1 transformation matrices
   ! ----------------------------------------
   call mem_alloc(xbv,nb,nv,'RI-CC2-dens-eta xbv')
   call mem_alloc(ybo,nb,no,'RI-CC2-dens-eta ybo')
   call get_b1_transformation_matrices_right(nb,no,nv,r1%p%p,co%p%p,cv%p%p,xbv,ybo)

   call mem_alloc(xbo,nb,no,'RI-CC2-dens-eta xbo')
   call mem_alloc(ybv,nb,nv,'RI-CC2-dens-eta ybv')
   call get_b1_transformation_matrices_left(nb,no,nv,tbar1%p%p,xv%p%p,yo%p%p,xbo,ybv)
     
   ! Get three center integrals in MO basis 
   ! --------------------------------------
   call get_ricc2_integrals(nx,nb,no,nv,co%p%p,yo%p%p,cv%p%p,xv%p%p,Bvo,Bov,lsit)
     
   call get_b1_ricc2_integrals_right(nx,nb,no,nv,Bbar1_vo,xbv,yo%p%p,Bbar2_vo,xv%p%p,ybo,lsit)
   call get_b1_ricc2_integrals_left(nx,nb,no,nv,Bbar1_ov,xbo,cv%p%p,Bbar2_ov,co%p%p,ybv,lsit)
   call mem_dealloc(xbo)
   call mem_dealloc(ybv)
   call mem_dealloc(xbv)
   call mem_dealloc(ybo)

     
   ! get t1 transformed fock matrix
   ! ------------------------------
   call mem_alloc(t1tmp,no,nv,'RI-CC2-dens-eta: t1tmp')
   call mem_alloc(tb1tmp,no,nv,'RI-CC2-dens-eta: b1tmp')
   call mem_alloc(tfov,no,nv,'RI-CC2-dens-eta tfov')
   call mem_alloc(interQ,nx,'RI-CC2-dens-eta: interQ')

   ! tb1tmp[i,a] <= tbar1[a,i] (reordering)
   call array_reorder_2d(1.0_realk,tbar1%p%p,nv,no,[2,1],0.0_realk,tb1tmp)
   ! t1tmp[i,a] <= t1[a,i] (reordering)
   call array_reorder_2d(1.0_realk,t1%p%p,nv,no,[2,1],0.0_realk,t1tmp)
   call get_x1trans_mo_fock(nx,nb,no,nv,t1tmp,interQ,Bov,tfov)
   call mem_dealloc(interQ)
   call mem_dealloc(t1tmp)
    
   ! get optimal batch size
   call mem_alloc(w2,nv*no,'RI-CC2-dens-eta: w2')
   call get_ricc2_doubles_batch_dim(nx,no,nv,nb,w1size,w2size,bdim,no,8)
   call mem_alloc(w1,w1size,'RI-CC2-dens-eta: w1')
   call mem_alloc(r2,w2size,'RI-CC2-dens-eta: r2')
   call mem_alloc(t2,w2size,'RI-CC2-dens-eta: t2')
   call mem_alloc(tb2,w2size,'RI-CC2-dens-eta: tb2')

   ! Batch over occupied index I
   ! ===========================
   nbat=(no-1)/bdim + 1 ! number of batches
   bd = bdim ! batch dimension
   bsta = 1  ! starting index in full space
   BatchI: do ibat=1,nbat

      if (ibat==nbat) bd = no - bdim*(nbat-1) ! dimenstion of last batch

      ! get ground state doubles multipliers
      ! ------------------------------------
      call get_batched_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=7,w1=w1,w2=tb2, &
         & b1=tb1tmp,fov=tfov,Bov=Bov,Bbar1_ov=Bbar1_ov,Bbar2_ov=Bbar2_ov)

      ! get right doubles vector
      ! ------------------------
      call get_batched_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=4,w1=w1,w2=r2, &
         & excit=excit,Bvo=Bvo,Bbar1_vo=Bbar1_vo,Bbar2_vo=Bbar2_vo,twocme=.false.)

      ! get ground states doubles amplitudes
      ! ------------------------------------
      call get_batched_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=1,w1=w1,w2=t2, &
         & Bvo=Bvo,twocme=.false.)

      ! get density matrix
      ! ------------------
      ! dens[a,b] = tb2[a;I,c,j] r2[b;I,c,j]^T
      call dgemm('n','t',nv,nv,bd*nv*no,1.0_realk,tb2,nv,r2,nv,1.0_realk,dens(no+1,no+1),nm)

      ! get 2C-E for r2
      call dcopy(nv*bd*nv*no,r2,1,w1,1)
      call array_reorder_4d(-1.0_realk,r2,nv,bd,nv,no,[3,2,1,4],2.0_realk,w1)
      !
      ! w2[a,I] = w1[a,I;c,k] tbar1[c,k]
      call dgemv('n',nv*bd,nv*no,1.0_realk,w1,nv*bd,tbar1%p%p,1,0.0_realk,w2,1)
      !
      ! dens[I,a] <= w2[a,I] (reordering) + 2 r1[a,I] (reordering)
      do i=1,bd
         do a=1,nv
            pos1 = bsta + i - 1
            pos2 = a + (i-1)*nv
            pos3 = a + (pos1-1)*nv
            dens(pos1,no+a) = dens(pos1,no+a) + w2(pos2) + 2.0_realk*r1%p%p(pos3)
         end do
      end do
      !
      ! w1[b,a] = tb2[b;K,c,j] t2[a;K,c,j]^T
      call dgemm('n','t',nv,nv,bd*nv*no,1.0_realk,tb2,nv,t2,nv,0.0_realk,w1,nv)
      !
      ! dens[i,a] -= r1[b,i] w1[b,a] 
      call dgemm('t','n',no,nv,nv,-1.0_realk,r1%p%p,nv,w1,nv,1.0_realk,dens(1,no+1),nm)

      bsta = bsta + bd ! starting index for next iteration
   end do BatchI
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(r2)
   call mem_dealloc(t2)
   call mem_dealloc(tb2)


   call mem_alloc(w3,no*no,'RI-CC2-dens-eta: w3')
   ! get optimal batch size
   call get_ricc2_doubles_batch_dim(nx,no,nv,nb,w1size,w2size,bdim,nv,9)
   call mem_alloc(w1,w1size,'RI-CC2-dens-eta: w1 2')
   call mem_alloc(w2,w2size,'RI-CC2-dens-eta: w2')
   call mem_alloc(r2,w2size,'RI-CC2-dens-eta: r2 2')
   call mem_alloc(t2,w2size,'RI-CC2-dens-eta: t2 2')
   call mem_alloc(tb2,w2size,'RI-CC2-dens-eta: tb2 2')

   ! Batch over occupied index A
   ! ===========================
   nbat=(nv-1)/bdim + 1 ! number of batches
   bd = bdim ! batch dimension
   bsta = 1  ! starting index in full space
   BatchA: do ibat=1,nbat

      if (ibat==nbat) bd = nv - bdim*(nbat-1) ! dimenstion of last batch

      ! get ground state doubles multipliers
      ! ------------------------------------
      call get_batched_vir_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=7,w1=w1,w2=tb2, &
         & b1=tb1tmp,fov=tfov,Bov=Bov,Bbar1_ov=Bbar1_ov,Bbar2_ov=Bbar2_ov)

      ! get right doubles vector
      ! ------------------------
      call get_batched_vir_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=4,w1=w1,w2=r2, &
         & excit=excit,Bvo=Bvo,Bbar1_vo=Bbar1_vo,Bbar2_vo=Bbar2_vo,twocme=.false.)

      ! get ground states doubles amplitudes
      ! ------------------------------------
      call get_batched_vir_doubles_vectors(nx,nb,no,nv,bd,bsta,eocc,evir,job=1,w1=w1,w2=t2, &
         & Bvo=Bvo,twocme=.false.)

      ! get density matrix
      ! ------------------
      call array_reorder_4d(1.0_realk,r2,bd,no,nv,no,[2,1,3,4],0.0_realk,w1)
      call array_reorder_4d(1.0_realk,tb2,bd,no,nv,no,[2,1,3,4],0.0_realk,w2)
      !
      ! dens[i,j] += - w1[i;A,b,k] w2[j;A,b,k]^T
      call dgemm('n','t',no,no,bd*nv*no,-1.0_realk,w1,no,w2,no,1.0_realk,dens,nm)
      !
      call array_reorder_4d(1.0_realk,t2,bd,no,nv,no,[2,1,3,4],0.0_realk,w1)
      !
      ! w3[i,j] = - w1[i;A,b,k] w2[j;A,b,k]^T
      call dgemm('n','t',no,no,bd*nv*no,-1.0_realk,w1,no,w2,no,0.0_realk,w3,no)
      ! 
      ! dens[i,a] += w3[i,j] r1[a,j]^T
      call dgemm('n','t',no,nv,no,1.0_realk,w3,no,r1%p%p,nv,1.0_realk,dens(1,no+1),nm)

      bsta = bsta + bd ! starting index for next iteration
   end do BatchA


   ! last parts of density matrix
   ! ----------------------------
   !
   ! dens[i,j] -= r1[a,i]^T tbar1[a,j]
   call dgemm('t','n',no,no,nv,-1.0_realk,r1%p%p,nv,tbar1%p%p,nv,1.0_realk,dens,nm)
   !
   ! dens[a,b] += tbar1[a,i] r1[b,i]^T
   call dgemm('n','t',nv,nv,no,1.0_realk,tbar1%p%p,nv,r1%p%p,nv,1.0_realk,dens(no+1,no+1),nm)

   ! free stuff
   ! ----------
   call mem_dealloc(tfov)
   call mem_dealloc(tb1tmp)
   call mem_dealloc(r2)
   call mem_dealloc(t2)
   call mem_dealloc(tb2)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(w3)
   call mem_dealloc(Bov)
   call mem_dealloc(Bvo)
   call mem_dealloc(Bbar1_vo)
   call mem_dealloc(Bbar2_vo)
   call mem_dealloc(Bbar1_ov)
   call mem_dealloc(Bbar2_ov)

end subroutine get_ricc2_eta_density_matrix

end module ricc2_module


!========================= MPI ROUTINES ============================

!#ifdef VAR_MPI
!!> Purpose: Waking up slaves for get_ccs_transfo routine
!!> Author:  Pablo Baudin
!!> Date:    Feb. 2016
!subroutine slaves_get_ccs_transfo()
!   use precision
!   use ricc2_module
!   use dec_typedef_module
!   use tensor_interface_module
!   use typedeftype, only: lsitem
!   use memory_handling
!   use daltoninfo
!
!   use infpar_module
!   use lsmpi_Bcast
!   use lsmpi_Buffer 
!   use lsmpi_Param
!   use lsmpi_op
!
!   implicit none
!
!   !> Number of basis functions
!   integer :: nb
!   !> Number of occupied orbitals
!   integer :: no
!   !> Number of virtual orbitals
!   integer :: nv
!   !> Orbital energies
!   real(realk), pointer :: eocc(:), evir(:)
!   !> the linear transformed vector
!   type(tensor) :: sigma1
!   !> the singles trial excitation vector
!   type(tensor) :: b1
!   !> MO coefficients
!   real(realk), pointer :: Co(:,:), Cv(:,:)
!   !> LS item with information needed for integrals
!   type(lsitem) :: lsit
!   !> First iteration
!   logical :: first
!
!   ! get data from master
!   call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
!   call ls_mpi_buffer(nb,infpar%master)
!   call ls_mpi_buffer(no,infpar%master)
!   call ls_mpi_buffer(nv,infpar%master)
!   call ls_mpi_buffer(first,infpar%master)
!
!   call mem_alloc(eocc,no,'slave ccs eocc')
!   call mem_alloc(evir,nv,'slave ccs evir')
!   call mem_alloc(co,nb,no,'slave ccs co')
!   call mem_alloc(cv,nb,nv,'slave ccs cv')
!
!   call ls_mpi_buffer(eocc,no,infpar%master)
!   call ls_mpi_buffer(evir,nv,infpar%master)
!   call ls_mpi_buffer(co,nb,no,infpar%master)
!   call ls_mpi_buffer(cv,nb,nv,infpar%master)
!
!   call mpicopy_lsitem(lsit,infpar%lg_comm)
!   call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
!
!   ! initialize b1 and get it from master
!   call tensor_ainit(b1,[nv,no])
!   call ls_mpibcast(b1%p%p,i8*nv*no,infpar%master,infpar%lg_comm)
!
!   ! initialize sigma1
!   call tensor_ainit(sigma1,[nv,no])
!   call tensor_zero(sigma1)
!
!   ! call main routine
!   call get_ccs_transfo(nb,no,nv,eocc,evir,sigma1,b1,co,cv,lsit,first)
!
!   ! deallocate slave stuff:
!   call tensor_free(b1)
!   call tensor_free(sigma1)
!   call mem_dealloc(eocc)
!   call mem_dealloc(evir)
!   call mem_dealloc(co)
!   call mem_dealloc(cv)
!   call ls_free(lsit)
!
!end subroutine slaves_get_ccs_transfo
!
!
!subroutine slaves_get_ricc2_residual()
!   use precision
!   use ricc2_module
!   use dec_typedef_module
!   use tensor_interface_module
!   use typedeftype, only: lsitem
!   use memory_handling
!   use daltoninfo
!
!   use infpar_module
!   use lsmpi_Bcast
!   use lsmpi_Buffer 
!   use lsmpi_Param
!   use lsmpi_op
!
!   implicit none
!
!   !> Number of basis functions
!   integer :: nb
!   !> Number of occupied orbitals
!   integer :: no
!   !> Number of virtual orbitals
!   integer :: nv
!   !> Orbital energies
!   real(realk), pointer :: eocc(:), evir(:)
!   !> singles residual
!   type(tensor) :: omega1
!   !> the singles amplitudes
!   type(tensor) :: t1
!   !> MO coefficients
!   real(realk), pointer :: Co(:,:), Cv(:,:)
!   !> T1-transformed MO coef.
!   real(realk), pointer :: xv(:,:), yo(:,:)
!   !> LS item with information needed for integrals
!   type(lsitem) :: lsit
!   !> First iteration
!   logical :: first
!
!   ! get data from master
!   call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
!   call ls_mpi_buffer(nb,infpar%master)
!   call ls_mpi_buffer(no,infpar%master)
!   call ls_mpi_buffer(nv,infpar%master)
!   call ls_mpi_buffer(first,infpar%master)
!
!   call mem_alloc(eocc,no,'slave ricc2 eocc')
!   call mem_alloc(evir,nv,'slave ricc2 evir')
!   call mem_alloc(co,nb,no,'slave ricc2 co')
!   call mem_alloc(cv,nb,nv,'slave ricc2 cv')
!   call mem_alloc(xv,nb,nv,'slave ricc2 xv')
!   call mem_alloc(yo,nb,no,'slave ricc2 yo')
!
!   call ls_mpi_buffer(eocc,no,infpar%master)
!   call ls_mpi_buffer(evir,nv,infpar%master)
!   call ls_mpi_buffer(co,nb,no,infpar%master)
!   call ls_mpi_buffer(cv,nb,nv,infpar%master)
!   call ls_mpi_buffer(xv,nb,nv,infpar%master)
!   call ls_mpi_buffer(yo,nb,no,infpar%master)
!
!   call mpicopy_lsitem(lsit,infpar%lg_comm)
!   call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
!
!   ! initialize b1 and get it from master
!   call tensor_ainit(t1,[nv,no])
!   call ls_mpibcast(t1%p%p,i8*nv*no,infpar%master,infpar%lg_comm)
!
!   ! initialize sigma1
!   call tensor_ainit(omega1,[nv,no])
!   call tensor_zero(omega1)
!
!   ! call main routine
!   call get_ricc2_residual(nb,no,nv,eocc,evir,omega1,t1,co,cv,xv,yo,lsit,first)
!
!   ! deallocate slave stuff:
!   call tensor_free(t1)
!   call tensor_free(omega1)
!   call mem_dealloc(eocc)
!   call mem_dealloc(evir)
!   call mem_dealloc(co)
!   call mem_dealloc(cv)
!   call mem_dealloc(xv)
!   call mem_dealloc(yo)
!   call ls_free(lsit)
!
!end subroutine slaves_get_ricc2_residual
!#endif


