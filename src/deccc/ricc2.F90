!> @file
!> RI-CCS and RI-CC2 main routines
!> \author Pablo Baudin

module ricc2_module

   ! Types
   use precision
   use typedeftype
   use dec_typedef_module
   use tensor_type_def_module
   use lsparameters

#ifdef VAR_MPI
   use infpar_module
   use lsmpi_Bcast
   use lsmpi_Buffer 
   use lsmpi_Param
   !use lsmpi_typeParam ! for barrier
   use lsmpi_op
   use lsmpi_ReductionMod
#endif

   ! routines
   use ri_util_module
   use memory_handling
   use tensor_interface_module
   use reorder_frontend_module
   use lstiming
   use files
   use IntegralInterfaceMOD
   use background_buffer_module

   ! local to deccc directory
   use dec_fragment_utils
   use cc_tools_module
   use dec_tools_module
   use crop_tools_module

   ! temporary modules
   use matrix_module, only: matrix
   use matrix_operations
   use ccintegrals
   use array2_simple_operations
   use array4_simple_operations

   private

   public :: get_ricc2_residual, get_ricc2_right_transfo, get_riccs_transfo
   public :: get_ricc2_left_transfo, get_RHS_ricc2_multipliers
   public :: get_ricc2_oscillator_strength, dec_get_ricc2_doubles

contains


!> \brief  Get RI-CC2 residual based on J. Chem. Phys., 113, 5154, (2000)
!> \author Pablo Baudin
!> \date   Nov. 2015
subroutine get_ricc2_residual(nb,no,nv,eocc,evir,omega1,t1,Co,Cv,xv,yo, &
      & lsit,first,ecorr)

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
   type(tensor), intent(inout) :: omega1
   !> the singles amplitudes
   type(tensor), intent(inout) :: t1
   !> canonical MO coefficients
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)
   !> transformation matrices for t1-transformed integrals
   real(realk), intent(in) :: xv(nb,nv),yo(nb,no)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit
   !> First iteration
   logical, intent(in) :: first

   !> doubles contribution to correlation energy
   real(realk), intent(out), optional :: ecorr

   !> Local variables
   !  ---------------
   !
   !> 3-center integral array
   real(realk), pointer :: Boo(:), Bvo(:), Bov(:)
   integer :: nx, nm, nbx

   ! MPI stuff
   logical :: master
   integer :: myrank, nnodes

   ! Other stuff
   type(matrix) :: identity
   type(tensor) :: Yinter
   real(realk), pointer :: interQ(:), w1(:), w2(:), t1tmp(:,:), fov(:,:)
   integer :: w1size, w2size, bdim
   integer :: i,j,a,b,ii,jj
   real(realk) :: div, mem

   ! Timings
   real(realk) :: dtw, ttot
   character(80) :: tlabel

   logical :: dbg, prt


   call time_start_phase(PHASE_INIT,twall=ttot)

   dbg = .false.
   nx = lsit%input%molecule%nbastAUX
   nm = no + nv

   ! Set MPI related info
   ! --------------------
   myrank        = 0
   nnodes        = 1
   master        = .true.
#ifdef VAR_MPI
   myrank        = infpar%lg_mynum
   nnodes        = infpar%lg_nodtot
   master        = (myrank == infpar%master)


   ! Waking up Slaves and communicate data
   ! -------------------------------------
   call time_start_phase(PHASE_COMM)
   StartUpSlaves: if (master .and. (nnodes>1)) then
      call ls_mpibcast(COMM_RICC2_RESIDUAL,infpar%master,infpar%lg_comm)
      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call ls_mpi_buffer(nb,infpar%master)
      call ls_mpi_buffer(no,infpar%master)
      call ls_mpi_buffer(nv,infpar%master)
      call ls_mpi_buffer(first,infpar%master)
      call ls_mpi_buffer(eocc,no,infpar%master)
      call ls_mpi_buffer(evir,nv,infpar%master)
      call ls_mpi_buffer(co,nb,no,infpar%master)
      call ls_mpi_buffer(cv,nb,nv,infpar%master)
      call ls_mpi_buffer(xv,nb,nv,infpar%master)
      call ls_mpi_buffer(yo,nb,no,infpar%master)
      call mpicopy_lsitem(lsit,infpar%lg_comm)
      call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)

      call ls_mpibcast(t1%p%p,i8*nv*no,infpar%master,infpar%lg_comm)
   endif StartUpSlaves
#endif


   prt = (DECinfo%PL>0).and.master
   if (dbg.and.master) prt = .true.

   ! t1tmp[i,a] <= t1[a,i] (reordering)
   ! ----------------------------------
   call mem_alloc(t1tmp,no,nv,'RI-CC2: t1tmp')
   call array_reorder_2d(1.0e0_realk,t1%p%p,nv,no,[2,1],0.0e0_realk,t1tmp)

   if (prt) then
      write(tlabel,'(a)') "RI-CC2: Initialization"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if


   ! Get three center integrals in MO B^Q_pi 
   ! ---------------------------------------
   !It is assumed that you can have 3*(nbasisAux/numnodes,nvirt,nocc) + nbasisAux*nbasisAux  in memory 
   call get_ricc2_integrals(nx,nb,nm,no,nv,nbx,Boo,Bvo,Bov,Co,Cv,xv,yo,first,lsit,.true.)
   !if (dbg) call ricc2_dbg_check_integrals(nx,nb,no,nv,Boo,Bvo,Bov,Co,xv,yo,Cv,lsit)

   if (prt) then
      write(tlabel,'(a)') "RI-CC2: Get 3-center intergrals"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if



   ! Allocate working arrays and find out batch size
   ! -----------------------------------------------
   call get_ricc2_batch_dim(nx,nb,no,nv,w1size,w2size,bdim,.false.)
   if (first) print *,"RI-CC2: bdim, nbatch",bdim, (no-1)/bdim + 1
   call tensor_init(Yinter,[nv,no,nx])
   call tensor_zero(Yinter)
   call mem_alloc(interQ,nx,'RI-CC2: interQ')
   call mem_alloc(fov,no,nv,'RI-CC2: fov')
   interQ = 0.0e0_realk
   fov = 0.0e0_realk
   call mem_alloc(w1,w1size,'RI-CC2: work array 1')
   call mem_alloc(w2,w2size,'RI-CC2: work array 2')



   ! Get t1-transformed MO fock matrix F_ia
   ! --------------------------------------
   call get_x1trans_mo_fock(nx,nb,no,nv,t1tmp,interQ,Bov,fov,w1,w2)

   if (prt) then
      write(*,'(a,2i4)') " RI-CC2: Occ batch dimension:",bdim,no
      write(tlabel,'(a)') "RI-CC2: MO Fock matrix F_ia"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if



   ! Get Yinter and omega I contribution
   ! -----------------------------------
   if (DECinfo%do_lofex) then
      ! not interested in energy: call with job=1
      call get_Yinter_and_I_contribution(nx,nb,no,nv,nbx,bdim,Bvo,fov,eocc,evir,omega1,w1,w2,job=1, &
      & t1=t1tmp,Bov=Bov,Yinter=Yinter)
   else
      ! call with job=2 to get correlation energy
      call get_Yinter_and_I_contribution(nx,nb,no,nv,nbx,bdim,Bvo,fov,eocc,evir,omega1,w1,w2,job=2, &
      & ecorr=ecorr,t1=t1tmp,Bov=Bov,Yinter=Yinter)
   end if
   call mem_dealloc(Bvo)
   call mem_dealloc(Bov)


   if (prt) then
      write(tlabel,'(a)') "RI-CC2: get_Yinter_and_I_contribution"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
      if (dbg) call print_norm(omega1%p%p,int(no*nv,kind=8),"omega1 after I term")
   end if



   ! Get J and G contribution to residual
   ! ------------------------------------
   call get_J_and_G_contributions(nx,nb,no,nv,yo,Cv,xv,Boo,interQ,Yinter,omega1,t1tmp,w1,w2,lsit)

   if (prt) then
      write(tlabel,'(a)') "RI-CC2: Gamma-intermediates and JG part"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
      if (dbg) call print_norm(omega1%p%p,int(no*nv,kind=8),"omega1 after JG term")
   end if



   ! Get full residual (H contribution)
   ! ----------------------------------
   !
   ! w1[~a,Q,k] <= Yinter[Q,~a,k] (reordering)
   call array_reorder_3d(1.0e0_realk,Yinter%p%p,nx,nv,no,[2,1,3],0.0e0_realk,w1)
   !
   ! w2[Q,k,~i] <= Boo[Q,~i,k] (reordering)
   call array_reorder_3d(1.0e0_realk,Boo,nx,no,no,[1,3,2],0.0e0_realk,w2)
   !
   ! Omega1[a;i] <= Omega1[a;i] - w1[~a;Q,k] w2[Q,k,~i]
   call dgemm('n','n',nv,no,nx*no,-1.0E0_realk,w1,nv,w2,nx*no,1.0E0_realk,Omega1%p%p,nv)

   do a=1,nv
      do i=1,no
         call tensor_set_elm(omega1,[a,i],tensor_get_elm(omega1,[a,i]) + (evir(a) - eocc(i))*tensor_get_elm(t1,[a,i]))
      end do
   end do

   if (prt) then
      write(tlabel,'(a)') "RI-CC2: H part (last one)"
      call time_start_phase(PHASE_INIT,dt=dtw,labeldt=tlabel)
      if (dbg) call print_norm(omega1%p%p,int(no*nv,kind=8),"omega1 after all terms")
   end if



   ! Finalization
   ! ------------
   call tensor_free(Yinter)

   call mem_dealloc(interQ)
   call mem_dealloc(t1tmp)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(fov)

   ! integral stuff
   call mem_dealloc(Boo)

   if (prt) then
      write(tlabel,'(a)') "RI-CC2: Total time in residual"
      call time_start_phase(PHASE_WORK,ttot=ttot,labelttot=tlabel)
   end if

end subroutine get_ricc2_residual


!> \brief  Get working array size and batch dimension for RI-CC2 residual
!> \author Pablo Baudin
!> \date   Dec. 2015
!
! All integral arrays and transformation matrices are assumed to be
! already allocated.
subroutine get_ricc2_batch_dim(nx,nb,no,nv,w1size,w2size,bdim,rsp)
   implicit none
   integer, intent(in) :: nx, nb, no, nv
   integer, intent(inout) :: w1size, w2size, bdim
   logical, intent(in) :: rsp
   real(realk) :: mem, free_mem, factor

   factor = 0.8_realk
   bdim = 1

   call get_currently_available_memory(free_mem)
   call get_ricc2_mem(nx,nb,no,nv,bdim,w1size,w2size,mem,rsp)

   if (mem >= factor*free_mem) then
      write(DECinfo%output,*) "Available memory: ",factor*free_mem," GB"
      write(DECinfo%output,*) "Required memory : ",mem," GB"
      if (rsp) then
         call lsquit("get_ricc2_batch_dim: Not enough memory in RHTR",DECinfo%output)
      else
         call lsquit("get_ricc2_batch_dim: Not enough memory in residual",DECinfo%output)
      end if
   end if
   
   do while (mem < factor*free_mem)
      bdim = bdim + 1
      call get_ricc2_mem(nx,nb,no,nv,bdim,w1size,w2size,mem,rsp)
      if (bdim >= no) exit
   end do

end subroutine get_ricc2_batch_dim

subroutine get_ricc2_mem(nx,nb,no,nv,bdim,w1size,w2size,mem,rsp)
   implicit none
   integer, intent(in) :: nx,nb,no,nv,bdim
   integer, intent(inout) :: w1size, w2size
   real(realk), intent(inout) :: mem
   logical, intent(in) :: rsp

   integer :: nbites

   w1size = max(nx*no*no, nv*bdim*nv*no, nv*no*nx, no*nv, nx*no*nv, no*nb, nx*bdim*no)
   if (rsp) w1size = max(w1size, nb*nv, nv*nx*no, nb*no, no*nx*nv)
   w2size = max(nx*no*no, nv*bdim*nv*no, nx*no*bdim)

   ! Y intermediates, interQ, fov + arrays
   nbites = nv*no*nx + nx + no*nv + w1size + w2size

   ! for response: bfov, Eab, Eij
   if (rsp) nbites = nbites + no*nv + nv*nv + no*no

   mem = nbites*8.0e-9_realk

end subroutine get_ricc2_mem


!> \brief  Get RI-CC2 Right hand linear transformed vector.
!> \author Pablo Baudin
!> \date   Nov. 2015
!
! Similar to get_ricc2_residual
! Based on J. Chem. Phys., 113, 5154, (2000)
subroutine get_ricc2_right_transfo(nb,no,nv,eocc,evir,sigma1,t1,b1,co,cv,xv,yo, &
      & excit,lsit,first,t1fock)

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
   type(tensor), intent(inout) :: sigma1
   !> the singles amplitudes
   type(tensor), intent(in) :: t1
   !> the singles trial excitation vector
   type(tensor), intent(in) :: b1
   !> canonical MO coefficients
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)
   !> transformation matrices for t1-transformed integrals
   real(realk), intent(in) :: xv(nb,nv), yo(nb,no)
   !> trial excitation energy
   real(realk), intent(in) :: excit
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit
   !> First iteration
   logical, intent(in) :: first
   !> AO t1-transformed fock matrix
   type(tensor), intent(in), optional :: t1fock

   !> Local variables
   !  ---------------
   !
   !> 3-center integral array
   real(realk), pointer :: Boo(:), Bvo(:), Bov(:)
   real(realk), pointer :: Bbar1(:), Bbar2(:)
   integer :: nx, nm, nbx

   ! MPI stuff
   logical :: master
   integer :: myrank, nnodes

   ! Other stuff
   type(matrix) :: identity
   type(tensor) :: Yinter
   real(realk), pointer :: interQ(:), w1(:), w2(:)
   !> T1 and B1 transformed MO fock matrix
   real(realk), pointer :: tfov(:,:), bfov(:,:)
   real(realk), pointer :: t1tmp(:,:), b1tmp(:,:)
   !> b1 transformation matrices
   real(realk), pointer :: xbv(:,:), ybo(:,:)
   !> E-intermediates
   real(realk), pointer :: Eab(:,:), Eij(:,:)
   integer :: w1size, w2size, bdim
   integer :: i,j,a,b,ii,jj
   real(realk) :: div, mem
   integer :: pl
   logical :: dbg, dbg2

   ! Timings
   real(realk) :: dtw, ttot
   character(80) :: tlabel
   integer :: funit


   call time_start_phase(PHASE_INIT,twall=ttot)

   ! DBG 
   dbg = .false.
   dbg2 = .false.
   pl = DECinfo%PL
   nx = lsit%input%molecule%nbastAUX
   nm = no + nv
   nbx = nx


   ! Set MPI related info
   ! --------------------
   myrank        = 0
   nnodes        = 1
   master        = .true.
#ifdef VAR_MPI
   myrank        = infpar%lg_mynum
   nnodes        = infpar%lg_nodtot
   master        = (myrank == infpar%master)
#endif



   ! Memory allocation
   ! -----------------
   call mem_alloc(t1tmp,no,nv,'RI-CC2-RX: t1tmp')
   call mem_alloc(b1tmp,no,nv,'RI-CC2-RX: t1tmp')
   call mem_alloc(xbv,nb,nv,'RI-CC2-RX xbv')
   call mem_alloc(ybo,nb,no,'RI-CC2-RX ybo')

   ! t1tmp[i,a] <= t1[a,i] (reordering)
   call array_reorder_2d(1.0e0_realk,t1%p%p,nv,no,[2,1],0.0e0_realk,t1tmp)

   ! b1tmp[i,a] <= b1[a,i] (reordering)
   call array_reorder_2d(1.0e0_realk,b1%p%p,nv,no,[2,1],0.0e0_realk,b1tmp)
   


   ! Get b1 transformation matrices
   ! ------------------------------
   call get_b1_transformation_matrices_right(nb,no,nv,b1,Co,Cv,xbv,ybo)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-RX: Initialization"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if

   if (dbg) then
      write(DECinfo%output,'(//,a,f12.5,/)') "Trial vector with frequency",excit
      call ls_output(b1tmp, 1, no, 1, nv,no,nv,1, DECinfo%output)
      write(DECinfo%output,'(//,a,/)') "trans part virt"
      call ls_output(xv, 1, nb, 1, nv,nb,nv,1, DECinfo%output)
      write(DECinfo%output,'(//,a,/)') "trans hole occ"
      call ls_output(yo, 1, nb, 1, no,nb,no,1, DECinfo%output)
      write(DECinfo%output,'(//,a,/)') "trans bar part virt"
      call ls_output(xbv, 1, nb, 1, nv,nb,nv,1, DECinfo%output)
      write(DECinfo%output,'(//,a,/)') "trans bar hole occ"
      call ls_output(ybo, 1, nb, 1, no,nb,no,1, DECinfo%output)
      if (dbg2) call tensor_zero(sigma1)
   end if


   ! Get three center integrals in MO basis 
   ! --------------------------------------
   call get_ricc2_integrals(nx,nb,nm,no,nv,nbx,Boo,Bvo,Bov,Co,Cv,xv,yo,first,lsit,.true.)
   if (dbg2) call ricc2_dbg_check_integrals(nx,nb,no,nv,Boo,Bvo,Bov,Co,xv,yo,Cv,lsit)

   call get_b1_ricc2_integrals_right(nx,nb,nm,no,nv,Bbar1,Bbar2,xv,xbv,yo,ybo,lsit)

   if (pl>0) then
      write(tlabel,'(a)') "RI-CC2-RX: Get 3-center intergrals"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if


   ! Allocate working arrays and find out batch size
   ! -----------------------------------------------
   call get_ricc2_batch_dim(nx,nb,no,nv,w1size,w2size,bdim,.true.)
   if (first) print *,"RI-CC2-RX: bdim, nbatch",bdim, (no-1)/bdim + 1
   call tensor_init(Yinter,[nv,no,nx])
   call tensor_zero(Yinter)
   call mem_alloc(interQ,nx,'RI-CC2-RX: interQ')
   call mem_alloc(tfov,no,nv,'RI-CC2-RX tfov')
   call mem_alloc(bfov,no,nv,'RI-CC2-RX bfov')
   call mem_alloc(Eab,nv,nv,'RI-CC2-RX Eab')
   call mem_alloc(Eij,no,no,'RI-CC2-RX Eij')
   call mem_alloc(w1,w1size,'RI-CC2-RX work array 1')
   call mem_alloc(w2,w2size,'RI-CC2-RX work array 2')
   interQ = 0.0e0_realk
   tfov = 0.0e0_realk
   bfov = 0.0e0_realk
   Eab = 0.0e0_realk
   Eij = 0.0e0_realk
   w1 = 0.0e0_realk
   w2 = 0.0e0_realk


   ! Get (t1 and b1)-transformed MO fock matrix F_ia
   ! -----------------------------------------------
   call get_x1trans_mo_fock(nx,nb,no,nv,t1tmp,interQ,Bov,tfov,w1,w2)

   call get_x1trans_mo_fock(nx,nb,no,nv,b1tmp,interQ,Bov,bfov,w1,w2)

   if (pl>1) then
      write(*,'(a,2i4)') " RI-CC2-RX: Occ batch dimension:",bdim,no
      write(tlabel,'(a)') "RI-CC2-RX: (T1 and B1)-MO Fock matrix F_ia"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if

   if (dbg) then
      write(DECinfo%output,'(//,a,/)') "t1-fock matrix"
      call ls_output(tfov, 1, no, 1, nv,no,nv,1, DECinfo%output)
      call print_norm(tfov,int(nv*no,kind=8),"t1-perturbed fock jb")
      write(DECinfo%output,'(//,a,/)') "b1-fock matrix"
      call ls_output(bfov, 1, no, 1, nv,no,nv,1, DECinfo%output)
      call print_norm(bfov,int(nv*no,kind=8),"b1-perturbed fock jb")
   end if



   ! Get sigma I.1 contribution and E-intermediates
   ! ----------------------------------------------
   call tensor_zero(sigma1)
   if (first) then

      ! Only time in this routine where Yinter is used to store t[ai;bj] B[Q;jb]
      call get_Yinter_and_I_contribution(nx,nb,no,nv,nbx,bdim,Bvo,bfov,eocc,evir,sigma1,w1,w2, &
         & job=1,Bov=Bov,Yinter=Yinter)

      call get_E_intermediates(nx,nb,no,nv,t1fock,Cv,Co,xv,yo,w1,Eab,Eij,Yinter,Bov)
   else

      ! We just get sigma I.1 contribution.
      call get_Yinter_and_I_contribution(nx,nb,no,nv,nbx,bdim,Bvo,bfov,eocc,evir,sigma1,w1,w2,job=3)

      ! Read E-int from disk
      ! --------------------
      funit = -1
      call lsopen(funit,"ricc2_Eint.restart",'unknown','unformatted')
      read(funit) Eab
      read(funit) Eij
      call lsclose(funit,'KEEP')
   end if

   if (dbg) then
      !call print_norm(sigma1%p%p,int(nv*no,kind=8),"sigma1 norm after I.1 part:")
      write(DECinfo%output,'(//,a,/)') "linear transformed vector I.1"
      call ls_output(sigma1%p%p, 1, nv, 1, no,nv,no,1, DECinfo%output)
      if (dbg2) call tensor_zero(sigma1)
   end if


   ! Get 0 contribution to linear transformed vector
   ! -----------------------------------------------
   !
   ! sigma1[a;i] <= Eab[a;b] b[b;i]
   call dgemm('n','n',nv,no,nv,1.0E0_realk,Eab,nv,b1%p%p,nv,1.0E0_realk,sigma1%p%p,nv)
   !
   ! sigma1[a;i] <= - b[a;j] Eij[j;i] + sigma1[a;i]
   call dgemm('n','n',nv,no,no,-1.0E0_realk,b1%p%p,nv,Eij,no,1.0E0_realk,sigma1%p%p,nv)
   call mem_dealloc(Eab)
   call mem_dealloc(Eij)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-RX: Sigma 0 contribution"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if

   if (dbg) then
      !call print_norm(sigma1%p%p,int(nv*no,kind=8),"sigma1 norm after 0:")
      write(DECinfo%output,'(//,a,/)') "sigma1 0 part"
      call ls_output(sigma1%p%p, 1, nv, 1, no,nv,no,1, DECinfo%output)
   end if



   ! Get Yinter and sigma I.2 contribution
   ! -------------------------------------
   call get_Yinter_and_I_contribution(nx,nb,no,nv,nbx,bdim,Bvo,tfov,eocc,evir,sigma1, &
      & w1,w2,job=4,Bov=Bov,Bbar2=Bbar2,Bbar1=Bbar1,Yinter=Yinter,excit=excit)
   call mem_dealloc(Bvo)
   call mem_dealloc(Bov)
   call mem_dealloc(Bbar1)
   call mem_dealloc(Bbar2)

   if (dbg) then
      !call print_norm(sigma1%p%p,int(nv*no,kind=8),"sigma1 norm after I.2 part:")
      write(DECinfo%output,'(//,a,/)') "linear transformed vector I.2"
      call ls_output(sigma1%p%p, 1, nv, 1, no,nv,no,1, DECinfo%output)
      if (dbg2) call tensor_zero(sigma1)
   end if

   if (pl>0) then
      write(tlabel,'(a)') "RI-CC2-RX: get_Yinter_and_I_contribution"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if



   ! sigma J and G contribution
   ! --------------------------
   call get_J_and_G_contributions(nx,nb,no,nv,yo,Cv,xv,Boo,interQ,Yinter,sigma1,b1tmp,w1,w2,lsit)

   if (dbg) then
      write(DECinfo%output,'(//,a,/)') "linear transformed vector JG"
      call ls_output(sigma1%p%p, 1, nv, 1, no,nv,no,1, DECinfo%output)
      !call print_norm(sigma1%p%p,int(nv*no,kind=8),"sigma1 norm after JG:")
      if (dbg2) call tensor_zero(sigma1)
   end if

   if (pl>0) then
      write(tlabel,'(a)') "RI-CC2-RX: Gamma-intermediates and JG part"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if



   ! Get full residual (H contribution)
   ! ----------------------------------
   !
   ! w1[a,Q,k] <= Yinter[Q,a,k] (reordering)
   call array_reorder_3d(1.0e0_realk,Yinter%p%p,nx,nv,no,[2,1,3],0.0e0_realk,w1)

   ! w2[Q,k,~i] <= Boo[Q,~i,k] (reordering)
   call array_reorder_3d(1.0e0_realk,Boo,nx,no,no,[1,3,2],0.0e0_realk,w2)
   !
   ! sigma1[a;i] <= sigma1[a;i] - w1[~a;Q,k] w2[Q,k,~i]
   call dgemm('n','n',nv,no,nx*no,-1.0E0_realk,w1,nv,w2,nx*no,1.0E0_realk,sigma1%p%p,nv)


   if (dbg) then
      write(DECinfo%output,'(//,a,/)') "linear transformed vector H"
      call ls_output(sigma1%p%p, 1, nv, 1, no,nv,no,1, DECinfo%output)
      !call print_norm(sigma1%p%p,int(nv*no,kind=8),"sigma1 norm after H:")
      if (dbg2) call tensor_zero(sigma1)
   end if

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-RX: H part (last one)"
      call time_start_phase(PHASE_INIT,dt=dtw,labeldt=tlabel)
   end if


   ! Finalization
   ! ------------
   call tensor_free(Yinter)

   call mem_dealloc(interQ)
   call mem_dealloc(t1tmp)
   call mem_dealloc(b1tmp)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(tfov)
   call mem_dealloc(bfov)
   call mem_dealloc(xbv)
   call mem_dealloc(ybo)
   call mem_dealloc(Boo)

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
      & excit,lsit,first,t1fock)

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
   type(tensor), intent(inout) :: sigma1
   !> the singles amplitudes
   type(tensor), intent(in) :: t1
   !> the singles trial excitation vector
   type(tensor), intent(in) :: b1
   !> canonical MO coefficients
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)
   !> transformation matrices for t1-transformed integrals
   real(realk), intent(in) :: xv(nb,nv), yo(nb,no)
   !> trial excitation energy
   real(realk), intent(in) :: excit
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit
   !> First iteration
   logical, intent(in) :: first
   !> AO t1-transformed fock matrix
   type(tensor), intent(in), optional :: t1fock

   !> Local variables
   !  ---------------
   !
   !> 3-center integral array
   real(realk), pointer :: Boo(:), Bvo(:), Bov(:)
   real(realk), pointer :: Bbar1(:), Bbar2(:)
   integer :: nx, nm, nbx

   ! MPI stuff
   logical :: master
   integer :: myrank, nnodes

   ! Other stuff
   type(tensor) :: Yinter, Cinter
   real(realk), pointer :: interQ(:), w1(:), w2(:)
   !> T1 and B1 transformed MO fock matrix
   real(realk), pointer :: tfov(:,:)
   real(realk), pointer :: t1tmp(:,:), b1tmp(:,:)
   !> b1 transformation matrices
   real(realk), pointer :: xbo(:,:), ybv(:,:)
   !> E-intermediates
   real(realk), pointer :: Eab(:,:), Eij(:,:)
   integer :: w1size, w2size, bdim
   integer :: i,j,a,b,ii,jj
   real(realk) :: div, mem
   integer :: pl
   logical :: dbg, dbg2

   ! Timings
   real(realk) :: dtw, ttot
   character(80) :: tlabel
   integer :: funit


   call time_start_phase(PHASE_INIT,twall=ttot)

   ! DBG 
   dbg = .false.
   dbg2 = .false.
   pl = DECinfo%PL
   nx = lsit%input%molecule%nbastAUX
   nm = no + nv
   nbx = nx


   ! Set MPI related info
   ! --------------------
   myrank        = 0
   nnodes        = 1
   master        = .true.
#ifdef VAR_MPI
   myrank        = infpar%lg_mynum
   nnodes        = infpar%lg_nodtot
   master        = (myrank == infpar%master)
#endif



   ! Memory allocation
   ! -----------------
   call mem_alloc(t1tmp,no,nv,'RI-CC2-LX: t1tmp')
   call mem_alloc(b1tmp,no,nv,'RI-CC2-LX: t1tmp')
   call mem_alloc(xbo,nb,no,'RI-CC2-LX xbo')
   call mem_alloc(ybv,nb,nv,'RI-CC2-LX ybv')

   ! t1tmp[i,a] <= t1[a,i] (reordering)
   call array_reorder_2d(1.0e0_realk,t1%p%p,nv,no,[2,1],0.0e0_realk,t1tmp)

   ! b1tmp[i,a] <= b1[a,i] (reordering)
   call array_reorder_2d(1.0e0_realk,b1%p%p,nv,no,[2,1],0.0e0_realk,b1tmp)



   ! Get b1 transformation matrices
   ! ------------------------------
   call get_b1_transformation_matrices_left(nb,no,nv,b1,xv,yo,xbo,ybv)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-LX: Initialization"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if

   if (dbg) then
      write(DECinfo%output,'(//,a,f12.5,/)') "Trial vector with frequency",excit
      call ls_output(b1tmp, 1, no, 1, nv,no,nv,1, DECinfo%output)
      write(DECinfo%output,'(//,a,/)') "trans part virt"
      call ls_output(xv, 1, nb, 1, nv,nb,nv,1, DECinfo%output)
      write(DECinfo%output,'(//,a,/)') "trans hole occ"
      call ls_output(yo, 1, nb, 1, no,nb,no,1, DECinfo%output)
      write(DECinfo%output,'(//,a,/)') "trans bar part occ"
      call ls_output(xbo, 1, nb, 1, no,nb,no,1, DECinfo%output)
      write(DECinfo%output,'(//,a,/)') "trans bar hole virt"
      call ls_output(ybv, 1, nb, 1, nv,nb,nv,1, DECinfo%output)
      if (dbg2) call tensor_zero(sigma1)
   end if


   ! Get three center integrals in MO basis 
   ! --------------------------------------
   call get_ricc2_integrals(nx,nb,nm,no,nv,nbx,Boo,Bvo,Bov,Co,Cv,xv,yo,first,lsit,.false.)
   if (dbg2) call ricc2_dbg_check_integrals(nx,nb,no,nv,Boo,Bvo,Bov,Co,xv,yo,Cv,lsit)

   call get_b1_ricc2_integrals_left(nx,nb,nm,no,nv,Bbar1,Bbar2,Cv,ybv,Co,xbo,lsit)

   if (pl>0) then
      write(tlabel,'(a)') "RI-CC2-LX: Get 3-center intergrals"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if


   ! Allocate working arrays and find out batch size
   ! -----------------------------------------------
   call get_ricc2_batch_dim(nx,nb,no,nv,w1size,w2size,bdim,.true.)
   if (first) print *,"RI-CC2-LX: bdim, nbatch",bdim, (no-1)/bdim + 1
   call tensor_init(Yinter,[nv,no,nx])
   call tensor_zero(Yinter)
   call tensor_init(Cinter,[nv,no])
   call tensor_zero(Cinter)
   call mem_alloc(interQ,nx,'RI-CC2-LX: interQ')
   call mem_alloc(tfov,no,nv,'RI-CC2-LX tfov')
   call mem_alloc(Eab,nv,nv,'RI-CC2-LX Eab')
   call mem_alloc(Eij,no,no,'RI-CC2-LX Eij')
   call mem_alloc(w1,w1size,'RI-CC2-LX work array 1')
   call mem_alloc(w2,w2size,'RI-CC2-LX work array 2')
   interQ = 0.0e0_realk
   tfov = 0.0e0_realk
   Eab = 0.0e0_realk
   Eij = 0.0e0_realk
   w1 = 0.0e0_realk
   w2 = 0.0e0_realk


   ! Get (t1 and b1)-transformed MO fock matrix F_ia
   ! -----------------------------------------------
   call get_x1trans_mo_fock(nx,nb,no,nv,t1tmp,interQ,Bov,tfov,w1,w2)
   call mem_dealloc(t1tmp)


   if (pl>1) then
      write(*,'(a,2i4)') " RI-CC2-LX: Occ batch dimension:",bdim,no
      write(tlabel,'(a)') "RI-CC2-LX: (T1)-MO Fock matrix F_ia"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if

   if (dbg) then
      write(DECinfo%output,'(//,a,/)') "t1-fock matrix"
      call ls_output(tfov, 1, no, 1, nv,no,nv,1, DECinfo%output)
      call print_norm(tfov,int(nv*no,kind=8),"t1-perturbed fock jb")
   end if



   ! Get sigma I.1 contribution and E-intermediates
   ! ----------------------------------------------
   if (first) then

      ! Only time in this routine where Yinter is used to store t[ai;bj] B[Q;jb]
      call get_Yinter_and_I_contribution(nx,nb,no,nv,nbx,bdim,Bvo,b1tmp,eocc,evir,Cinter,w1,w2, &
         & job=1,Bov=Bov,Yinter=Yinter)

      call get_E_intermediates(nx,nb,no,nv,t1fock,Cv,Co,xv,yo,w1,Eab,Eij,Yinter,Bov)
   else
    
      ! We just get Cinter array
      call get_Yinter_and_I_contribution(nx,nb,no,nv,nbx,bdim,Bvo,b1tmp,eocc,evir,Cinter,w1,w2,job=3)
    
      ! Read E-int from disk
      ! --------------------
      funit = -1
      call lsopen(funit,"ricc2_Eint.restart",'unknown','unformatted')
      read(funit) Eab
      read(funit) Eij
      call lsclose(funit,'KEEP')
   end if


   ! Get sigma I contribution
   ! ------------------------
   call get_sigmaI_left(nx,nb,no,nv,Cinter,interQ,Bov,sigma1,w1,w2)


   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-LX: Sigma I contribution"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if

   if (dbg) then
      !call print_norm(sigma1%p%p,int(nv*no,kind=8),"sigma1 norm after I.1 part:")
      write(DECinfo%output,'(//,a,/)') "linear transformed vector I.1"
      call ls_output(sigma1%p%p, 1, nv, 1, no,nv,no,1, DECinfo%output)
      if (dbg2) call tensor_zero(sigma1)
   end if



   ! Get 0 contribution to linear transformed vector
   ! -----------------------------------------------
   !
   ! sigma1[a;i] <= sigma1[a;i] + Eab[b;a]^T b[b;i]
   call dgemm('t','n',nv,no,nv,1.0E0_realk,Eab,nv,b1%p%p,nv,1.0E0_realk,sigma1%p%p,nv)
   !
   ! sigma1[a;i] <= sigma1[a;i] - b[a;j] Eij[i;j]^T
   call dgemm('n','t',nv,no,no,-1.0E0_realk,b1%p%p,nv,Eij,no,1.0E0_realk,sigma1%p%p,nv)
   call mem_dealloc(Eab)
   call mem_dealloc(Eij)

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-LX: Sigma 0 contribution"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if

   if (dbg) then
      write(DECinfo%output,'(//,a,/)') "sigma1 0 part"
      call ls_output(sigma1%p%p, 1, nv, 1, no,nv,no,1, DECinfo%output)
   end if



   ! Get Yinter from doubles part of trial vector
   ! --------------------------------------------
   call get_Yinter_and_I_contribution(nx,nb,no,nv,nbx,bdim,Bvo,tfov,eocc,evir,sigma1, &
      & w1,w2,job=5,b1=b1tmp,Bov=Bov,Bbar2=Bbar2,Bbar1=Bbar1,Yinter=Yinter,excit=excit)


   ! Get interQ for JG part before releasing Bvo integral
   ! interQ[Q] <= Bvo[Q,c,k] b1[c,k]
   call dgemv('n',nx,nv*no,1.0E0_realk,Bvo,nx,b1%p%p,1,0.0E0_realk,interQ,1)
   call mem_dealloc(Bvo)
   call mem_dealloc(Bov)
   call mem_dealloc(Bbar1)
   call mem_dealloc(Bbar2)

   if (dbg) then
      !call print_norm(sigma1%p%p,int(nv*no,kind=8),"sigma1 norm after I.2 part:")
      write(DECinfo%output,'(//,a,/)') "linear transformed vector I.2"
      call ls_output(sigma1%p%p, 1, nv, 1, no,nv,no,1, DECinfo%output)
      if (dbg2) call tensor_zero(sigma1)
   end if

   if (pl>0) then
      write(tlabel,'(a)') "RI-CC2-LX: get_Yinter_and_I_contribution"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if



   ! sigma J and G contribution
   ! --------------------------
   !
   call get_J_and_G_contributions(nx,nb,no,nv,Co,xv,Cv,Boo,interQ,Yinter,sigma1,b1tmp,w1,w2,lsit)

   if (dbg) then
      write(DECinfo%output,'(//,a,/)') "linear transformed vector JG"
      call ls_output(sigma1%p%p, 1, nv, 1, no,nv,no,1, DECinfo%output)
      !call print_norm(sigma1%p%p,int(nv*no,kind=8),"sigma1 norm after JG:")
      if (dbg2) call tensor_zero(sigma1)
   end if

   if (pl>0) then
      write(tlabel,'(a)') "RI-CC2-LX: Gamma-intermediates and JG part"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if



   ! Get full residual (H contribution)
   ! ----------------------------------
   !
   ! w1[a,Q,k] <= Yinter[Q,a,k] (reordering)
   call array_reorder_3d(1.0e0_realk,Yinter%p%p,nx,nv,no,[2,1,3],0.0e0_realk,w1)
   !
   ! w2[Q,~k,i] <= Boo[Q,i,~k] (reordering)
   call array_reorder_3d(1.0e0_realk,Boo,nx,no,no,[1,3,2],0.0e0_realk,w2)
   !
   ! sigma1[a;i] <= sigma1[a;i] - w1[~a;Q,k] w2[Q,~k,i]
   call dgemm('n','n',nv,no,nx*no,-1.0E0_realk,w1,nv,w2,nx*no,1.0E0_realk,sigma1%p%p,nv)


   if (dbg) then
      write(DECinfo%output,'(//,a,/)') "linear transformed vector H"
      call ls_output(sigma1%p%p, 1, nv, 1, no,nv,no,1, DECinfo%output)
      !call print_norm(sigma1%p%p,int(nv*no,kind=8),"sigma1 norm after H:")
      if (dbg2) call tensor_zero(sigma1)
   end if

   if (pl>1) then
      write(tlabel,'(a)') "RI-CC2-LX: H part (last one)"
      call time_start_phase(PHASE_INIT,dt=dtw,labeldt=tlabel)
   end if


   ! Finalization
   ! ------------
   call tensor_free(Yinter)
   call tensor_free(Cinter)

   call mem_dealloc(interQ)
   call mem_dealloc(b1tmp)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(tfov)
   call mem_dealloc(xbo)
   call mem_dealloc(ybv)
   call mem_dealloc(Boo)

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
subroutine get_RHS_ricc2_multipliers(no,nv,nb,t1,fock,RHS,Co_i,Cv_i,yo_i,xv_i,lsit)
   
   implicit none

   integer, intent(in) :: no, nv, nb
   type(tensor), intent(inout) :: t1
   type(tensor), intent(in)    :: fock
   type(tensor), intent(inout) :: RHS
   type(tensor), intent(in) :: Co_i, Cv_i, yo_i, xv_i
   type(lsitem), intent(inout) :: lsit

   !> Local variables
   !  ---------------
   !
   !> 3-center integral array
   real(realk), pointer :: Bxa(:), Boo(:), Bvo(:), Bov(:), VPQ(:)
   integer :: nx, nm, nbx

   ! Other stuff
   type(tensor) :: Yinter, Uo, Uv
   type(tensor) :: Co, Cv, yo, xv, dummy2
   real(realk), pointer :: eocc(:), evir(:), foo(:,:), fvv(:,:)
   real(realk), pointer :: t1tmp(:,:), dummy1(:,:)
   real(realk), pointer :: interQ(:), w1(:), w2(:)
   integer :: w1size, w2size
   integer :: i,j,a,b,ii,jj,aa
   integer :: bd, bdim, bsta, ibat, nbat, bmax
   real(realk) :: div
   logical :: dbg, dbg2, create_VPQ
   real(realk) :: factor, free_mem, mem

   ! Timings
   real(realk) :: dtw, ttot
   character(80) :: tlabel
   integer :: funit


   nx = lsit%input%molecule%nbastAUX
   nm = no + nv
   nbx = nx

   ! move to (pseudo)-canonical basis
   ! -------------------------------- 
   call tensor_minit(Uo,[no,no])
   call tensor_minit(Uv,[nv,nv])
   ! create transformation matrices and get the basis
   call tensor_minit(Co,[nb,no])
   call tensor_minit(Cv,[nb,nv])
   call tensor_init(xv,[nb,nv])
   call tensor_init(yo,[nb,no])

   call mem_alloc(eocc,no)
   call mem_alloc(evir,nv)

   ! get the fock matrix blocks
   call mem_alloc(foo,no,no)
   call mem_alloc(fvv,nv,nv)
   call dec_simple_basis_transform1(nb,no,Co_i%p%p,fock%p%p,foo)
   call dec_simple_basis_transform1(nb,nv,Cv_i%p%p,fock%p%p,fvv)

   !if (DECinfo%use_canonical) then
   !   call tensor_cp_data( Co_i, Co )
   !   call tensor_cp_data( Cv_i, Cv )
   !   call tensor_cp_data( yo_i, yo )
   !   call tensor_cp_data( xv_i, xv )
   !   do i=1,no
   !      eocc(i) = foo(i,i)
   !   end do
   !   do i=1,nv
   !      evir(i) = fvv(i,i)
   !   end do
   !else
      call get_canonical_integral_transformation_matrices(no,nv,nb,foo,fvv,Co_i%p%p,Cv_i%p%p, &
         & Co%p%p,Cv%p%p,Uo%p%p,Uv%p%p,eocc,evir)

      ! transformed quantities to new basis
      ! -----------------------------------
      !call tensor_contract(xv,'A(Ma) = B(Mb) * C(ba)',xv_i,Uv)
      !call tensor_contract(yo,'A(Mi) = B(Mj) * C(ji)',yo_i,Uo)
      call tensor_transform_basis([Uo,Uv],2,[t1], [[2,1]],[[1,1]], 2, 1)

      ! T1 transformed quantities
      call tensor_cp_data(Cv,xv)
      call tensor_contract(xv,'xv(Ma)+=alpha*Co(Mi)t1(ai)',Co,t1,alpha=-1.0E0_realk)

      call tensor_cp_data(Co,yo)
      call tensor_contract(yo,'yo(Mi)+=Cv(Ma)t1(ai)',Cv,t1)


   !end if
   !write(DECinfo%output,*) " occ ener"
   !do i=1, no
   !   write(DECinfo%output,*) i, eocc(i)
   !end do
   !write(DECinfo%output,*) " vir ener"
   !do i=1, nv
   !   write(DECinfo%output,*) i, evir(i)
   !end do

   call mem_dealloc(foo)
   call mem_dealloc(fvv)


   ! get Boo, Bov and Bvo integrals
   ! ------------------------------
   call get_ricc2_integrals(nx,nb,nm,no,nv,nbx,Boo,Bvo,Bov,Co%p%p,Cv%p%p,xv%p%p,yo%p%p, &
      & .true.,lsit,.false.)
   !call ricc2_dbg_check_integrals(nx,nb,no,nv,Boo,Bvo,Bov,Co%p%p,xv%p%p,yo%p%p,Cv%p%p,lsit)


   call get_ricc2_batch_dim(nx,nb,no,nv,w1size,w2size,bdim,.true.)
   call tensor_init(Yinter,[nv,no,nx])
   call tensor_zero(Yinter)
   call mem_alloc(w1,w1size,'RI-CC2-LX work array 1')
   call mem_alloc(w2,w2size,'RI-CC2-LX work array 2')
   call mem_alloc(interQ,nx,'RI-CC2-RHS: interQ')
   interQ = 0.0e0_realk
   w1 = 0.0e0_realk
   w2 = 0.0e0_realk


   ! Get t1-fock matrix contribution F_ia
   ! ------------------------------------
   call tensor_zero(RHS)
   call get_sigmaI_left(nx,nb,no,nv,t1,interQ,Bov,RHS,w1,w2)
   !   write(DECinfo%output,'(//,a,/)') "T1-trans fock mat"
   !   call ls_output(RHS%p%p, 1, nv, 1, no,nv,no,1, DECinfo%output)
   !   write(DECinfo%output,'(//,a,/)') "trans mat particle virt"
   !   call ls_output(xv%p%p, 1, nb, 1, nv,nb,nv,1, DECinfo%output)
   !   write(DECinfo%output,'(//,a,/)') "trans mat hole occ"
   !   call ls_output(yo%p%p, 1, nb, 1, no,nb,no,1, DECinfo%output)
   call mem_dealloc(interQ)

   ! scale RHS to get -2*F_ia
   call tensor_scale(RHS,-2.0E0_realk)




   ! get Yinter[Q;ci] = sum_dl eta[ci;dl] Bvo[Q;dl]^T
   ! -------------------------------------------------
   ! FIXME: remove this dummy arrays
   call mem_alloc(dummy1,no,nv)
   call get_Yinter_and_I_contribution(nx,nb,no,nv,nbx,bdim,Bvo,dummy1,eocc,evir,dummy2,w1,w2, &
      & job=6,Bov=Bov,Yinter=Yinter)
   call mem_dealloc(dummy1)


   ! contract Yinter with three-center integrals to get GH contribution to RHS
   ! =========================================================================

   ! Get batch size for beta index
   ! -----------------------------
   !
   ! working arrays are already allocated:
   w1size = size(w1)
   w2size = size(w2)
   bmax = min(w1size/(nx*no), w2size/(nx*no), nb)
    
   ! It is assumed that you can allocate 3*(nx*bdim*nv) + bdim*nb + 2*nx*nx in memory
   call get_currently_available_memory(free_mem)
   factor = 0.8_realk
   bdim = 1
   mem = (3*nx*bdim*nv + bdim*nb + 2*nx*nx)*8.0e-9_realk ! in GB
    
   if (mem >= factor*free_mem) then
      write(DECinfo%output,*) "Available memory: ",factor*free_mem," GB"
      write(DECinfo%output,*) "Required memory : ",mem," GB"
      call lsquit("Not enough memory in get_J_and_G_contributions",DECinfo%output)
   end if
   
   do while (mem < factor*free_mem)
      bdim = bdim + 1
      mem = (3*nx*bdim*nv + bdim*nb + 2*nx*nx)*8.0e-9_realk ! in GB
      if (bdim >= bmax) exit
   end do

   nbat=(nb-1)/bdim + 1 ! number of batches
   bd = bdim ! batch dimension
   bsta = 1  ! starting index in full space

   create_VPQ = .true.  ! on first call we calculate VPQ and get it back
   call mem_alloc(VPQ,nx*nx)
   if (DECinfo%pl>0) print *, "RI-CC2: beta loop bdim, nbat",bdim,nbat


   ! Batch over basis set index beta
   ! -------------------------------
   batch_beta: do ibat=1,nbat

      if (ibat==nbat) bd = nb - bdim*(nbat-1) ! dimension of last batch

      ! w1[Q,i,a] <= Y[Q,a,i] (reordering)
      call array_reorder_3d(1.0e0_realk,Yinter%p%p,nx,nv,no,[1,3,2],0.0e0_realk,w1)
      !
      ! w2[Q,i;beta] <= w1[Q,i;a] xv[beta;a]^T
      call dgemm('n','t',nx*no,bd,nv,1.0E0_realk,w1,nx*no,xv%p%p(bsta),nb,0.0E0_realk,w2,nx*no)
      !
      ! w1[Q,beta,i] <= w2[Q,i,beta] (reordering)
      call array_reorder_3d(1.0e0_realk,w2,nx,no,bd,[1,3,2],0.0e0_realk,w1)
      !
      ! Get Bxa[Q,beta,a] (the canonical order is [Q,a,beta]; allocated inside)
      call get_Bxa_integral(nv,nb,nx,bd,bsta,Cv%p%p,create_VPQ,VPQ,Bxa,lsit)
      !
      ! RHS[a;i] <= RHS[a;i] - Bxa[Q,beta;a]^T w1[Q,beta;i]
      call dgemm('t','n',nv,no,nx*bd,-1.0E0_realk,Bxa,nx*bd,w1,nx*bd,1.0E0_realk,RHS%p%p,nv)

      call mem_dealloc(Bxa)

      bsta = bsta + bd
   end do batch_beta

   call mem_dealloc(VPQ)


   ! Get H contribution
   ! ------------------
   !
   ! w1[a,Q,k] <= Yinter[Q,a,k] (reordering)
   call array_reorder_3d(1.0e0_realk,Yinter%p%p,nx,nv,no,[2,1,3],0.0e0_realk,w1)
   !
   ! w2[Q,~k,i] <= Boo[Q,i,~k] (reordering)
   call array_reorder_3d(1.0e0_realk,Boo,nx,no,no,[1,3,2],0.0e0_realk,w2)
   !
   ! sigma1[a;i] <= sigma1[a;i] + w1[~a;Q,k] w2[Q,~k,i]
   call dgemm('n','n',nv,no,nx*no,1.0E0_realk,w1,nv,w2,nx*no,1.0E0_realk,RHS%p%p,nv)



   ! convert RHS back to original basis
   ! ----------------------------------
   !if (.not. DECinfo%use_canonical) then
      call tensor_transform_basis([Uo,Uv],2,[t1],  [[2,1]], [[2,2]], 2, 1)
      call tensor_transform_basis([Uo,Uv],2,[RHS], [[2,1]], [[2,2]], 2, 1)
   !end if


   ! free everything
   ! ---------------
   call mem_dealloc(Boo)
   call mem_dealloc(Bov)
   call mem_dealloc(Bvo)
   call mem_dealloc(eocc)
   call mem_dealloc(evir)
   call mem_dealloc(w1)
   call mem_dealloc(w2)

   call tensor_free(yo)
   call tensor_free(xv)
   call tensor_free(Co)
   call tensor_free(Cv)
   call tensor_free(Uo)
   call tensor_free(Uv)
   call tensor_free(Yinter)

end subroutine get_RHS_ricc2_multipliers


!> \brief  Get RI-CCS linear transformed vector.
!          1. Calculate or read 3-center integrals (Distributed)
!          2. Calculate b1-transformed AO density matrix on each node
!          3. Calculate parital b1-transformed AO fock matrix on each node
!          4. transformed to MO basis 
!          5. performed MPI reduction
!          6. add orbital energy contributions
!
!> \author Pablo Baudin
!> \date   Feb. 2016
subroutine get_riccs_transfo(nb,no,nv,eocc,evir,sigma1,b1,co,cv,lsit,first)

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
   type(tensor), intent(inout) :: sigma1
   !> the singles trial excitation vector
   type(tensor), intent(in) :: b1
   !> canonical MO coefficients 
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit
   !> First iteration
   logical, intent(in) :: first

   !> Local variables
   !  ---------------

   ! MPI stuff
   logical :: master, slaves
   integer :: myrank, nnodes

   ! Other stuff
   real(realk), pointer :: interQ(:), w1(:), w2(:)
   !> T1 and B1 transformed MO fock matrix
   real(realk), pointer :: bfov(:,:), bfao(:,:)
   integer :: w1size, w2size, bdim
   integer :: i,j,a,b,ii,jj
   real(realk) :: div, mem
   logical :: dbg, dbg2, time

   ! Timings
   real(realk) :: dtw, ttot
   character(80) :: tlabel

   !> Integral stuff
   real(realk), pointer :: Bint(:), VPQ(:)
   type(matrix) :: identity
   integer :: nx, nm, nbx
   integer :: funit
   logical :: file_exists
   logical :: create_VPQ
   character(25) :: filename
   character :: intspec(5)
   type(array2) :: l1,l2
   type(array4) :: gao, gmo1, gmo2


   call time_start_phase(PHASE_INIT,twall=ttot)

   ! DBG 
   dbg = .false.
   dbg2 = .false.
   nx = lsit%input%molecule%nbastAUX
   nm = no + nv

   ! print timings?
   time = (DECinfo%PL>0).and.master

   ! Set MPI related info
   ! --------------------
   myrank        = 0
   nnodes        = 1
   master        = .true.
   slaves = .false. ! is there local slaves
#ifdef VAR_MPI
   myrank        = infpar%lg_mynum
   nnodes        = infpar%lg_nodtot
   master        = (myrank == infpar%master)
   slaves = (nnodes>1)


   ! Waking up Slaves and communicate data
   ! -------------------------------------
   call time_start_phase(PHASE_COMM)
   StartUpSlaves: if (master .and. (nnodes>1)) then
      call ls_mpibcast(COMM_RICCS_TRANSFO,infpar%master,infpar%lg_comm)
      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
      call ls_mpi_buffer(nb,infpar%master)
      call ls_mpi_buffer(no,infpar%master)
      call ls_mpi_buffer(nv,infpar%master)
      call ls_mpi_buffer(first,infpar%master)
      call ls_mpi_buffer(eocc,no,infpar%master)
      call ls_mpi_buffer(evir,nv,infpar%master)
      call ls_mpi_buffer(co,nb,no,infpar%master)
      call ls_mpi_buffer(cv,nb,nv,infpar%master)
      call mpicopy_lsitem(lsit,infpar%lg_comm)
      call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)

      call ls_mpibcast(b1%p%p,i8*nv*no,infpar%master,infpar%lg_comm)
   endif StartUpSlaves
#endif


   ! Get three center integrals
   ! --------------------------
   if (time) then
      write(tlabel,'(a)') "RI-CCS: Initialization + MPI comm"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   else
      call time_start_phase(PHASE_WORK)
   end if


   ! Generate three-center AO integrals
   ! ----------------------------------
   funit = -1
   write(filename,'(a,i3.3,a)') "riccs_Bint_",myrank,".restart"
   if (first) then 
      ! calculate integral

      ! Set 3-center integrals specifications
      intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
      intspec(2) = 'R' !Regular AO basis function on center 3
      intspec(3) = 'R' !Regular AO basis function on center 4
      intspec(4) = 'C' !Coulomb Operator
      intspec(5) = 'C' !Coulomb Operator

      create_VPQ = .true.  ! on first call we calculate VPQ and get it back
      call mem_alloc(VPQ,nx*nx)
      call mat_init(identity,nb,nb)
      call mat_identity(identity)
      call build_CalphaMO2(lsit,master,nb,nb,nx,DECinfo%output,.false., &
         & slaves,identity%elms,nb,identity%elms,nb,myrank,nnodes,Bint,nbx,VPQ, &
         & create_VPQ,intspec,.false.)
      call mat_free(identity)
      call mem_dealloc(VPQ)

      ! store on disk
      call lsopen(funit,filename,'unknown','unformatted')
      write(funit) nbx, nb, nb
      write(funit) Bint
      call lsclose(funit,'KEEP')
   else
     
      ! sanity check
      inquire(file=filename,exist=file_exists)
      if (.not.file_exists) then
         call lsquit("get_riccs_integrals: file riccs_Bint_xxx.restart missing",DECinfo%output)
      end if
    
      ! read integral from disk
      call lsopen(funit,filename,'unknown','unformatted')
      read(funit) nbx, ii, jj
      if ((ii/=nb).or.(jj/=nb)) call lsquit("get_riccs_integrals: wrong file",DECinfo%output)
      call mem_alloc(Bint,nbx*nb*nb)
      read(funit) Bint
      call lsclose(funit,'KEEP')
   end if

   if (time) then
      write(tlabel,'(a)') "RI-CCS: Get integrals"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if

   ! Allocate working arrays and find out batch size
   ! -----------------------------------------------
   w1size = max(no*nb*i8, nb*nbx*nb*i8)
   w2size = max(nb*nb*i8, nbx*nb*nb*i8)
   call mem_alloc(interQ,nbx,'RI-CCS: interQ')
   call mem_alloc(bfao,nb,nb,'RI-CCS: bfao')
   call mem_alloc(w1,w1size,'RI-CCS: work array 1')
   call mem_alloc(w2,w2size,'RI-CCS: work array 2')
   interQ = 0.0e0_realk
   bfao = 0.0e0_realk
   w1 = 0.0e0_realk
   w2 = 0.0e0_realk


   ! Get b1-transformed AO density matrix
   ! ------------------------------------
   !
   ! P[lambda,sigma] = sum_{j,b} C[lambda,j] b[b,j] C[sigma,b]
   !
   ! w1[j,sigma] <= sum_b b[b,j]^T C[sigma,b]^T
   call dgemm('t','t',no,nb,nv,1.0E0_realk,b1%p%p,nv,Cv,nb,0.0E0_realk,w1,no)
   !
   ! w2[lambda,sigma] <= sum_j C[lambda,j] w1[j,sigma]
   call dgemm('n','n',nb,nb,no,1.0E0_realk,Co,nb,w1,no,0.0E0_realk,w2,nb)


   ! Calculate Coulomb part of AO b1-transformed Fock matrix
   ! -------------------------------------------------------
   !
   ! interQ[Q] <= sum_{lambda,sigma} Bint[Q,lambda,sigma] w2[lambda,sigma]
   call dgemv('n',nbx,nb*nb,1.0E0_realk,Bint,nbx,w2,1,0.0E0_realk,interQ,1)
   !
   ! bfao[mu,nu] <= 2.0 sum_Q Bint[Q,mu,nu]^T interQ[Q]
   !
   call dgemv('t',nbx,nb*nb,2.0E0_realk,Bint,nbx,interQ,1,0.0E0_realk,bfao,1)


   ! Calculate exchange part of AO b1-transformed Fock matrix
   ! --------------------------------------------------------
   !
   ! w1[sigma,Q,nu] = sum_lambda P[lambda,sigma]^T Bint[Q,nu,lambda]^T
   call dgemm('t','t',nb,nbx*nb,nb,1.0E0_realk,w2,nb,Bint,nbx*nb,0.0E0_realk,w1,nb)
   !
   ! w2[Q,sigma,nu] <= w1[sigma,Q,nu] (reordering)
   call array_reorder_3d(1.0e0_realk,w1,nb,nbx,nb,[2,1,3],0.0e0_realk,w2)
   !
   ! bfao[mu,nu] = bfao[mu,nu] - sum_{Q,sigma} Bint[Q,sigma,mu]^T w2[Q,sigma,nu]
   call dgemm('t','n',nb,nb,nbx*nb,-1.0E0_realk,Bint,nbx*nb,w2,nbx*nb,1.0E0_realk,bfao,nb)
   

   ! Calculate MO b1-transformed Fock matrix
   ! ---------------------------------------
   !
   ! w1[mu,i] <= sum_nu bfao[mu,nu] Co[nu,i]
   call dgemm('n','n',nb,no,nb,1.0E0_realk,bfao,nb,Co,nb,0.0E0_realk,w1,nb)
   !
   ! sigma1[a,i] <= sum_mu Cv[mu,a]^T w1[mu,i]
   call dgemm('t','n',nv,no,nb,1.0E0_realk,Cv,nb,w1,nb,0.0E0_realk,sigma1%p%p,nv)

   if (time) then
      write(tlabel,'(a)') "RI-CCS: Get b1-Fock Matrix"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if

   ! Perform reduction if required and send slaves home
   ! --------------------------------------------------
#ifdef VAR_MPI
   if (nbx<nx) then
      call time_start_phase(PHASE_COMM)
      call lsmpi_reduction(sigma1%p%p,nv*no,infpar%master,infpar%lg_comm)
      call time_start_phase(PHASE_WORK)
   end if

   if (.not. master) then
      call mem_dealloc(interQ)
      call mem_dealloc(w1)
      call mem_dealloc(w2)
      call mem_dealloc(bfao)
      call mem_dealloc(Bint)
      return
   end if
#endif

   ! Final contribution to transformed vector
   ! ----------------------------------------
   do a=1,nv
      do i=1,no
         call tensor_set_elm(sigma1,[a,i],tensor_get_elm(sigma1,[a,i]) + (evir(a) - eocc(i))*tensor_get_elm(b1,[a,i]))
      end do
   end do


   if (time) then
      write(tlabel,'(a)') "RI-CCS: Get last part of vector"
      call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
   end if

   ! Finalization
   ! ------------
   call mem_dealloc(interQ)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(bfao)

   ! integral stuff
   call mem_dealloc(Bint)

   if (time) then
      write(tlabel,'(a)') "RI-CCS: Total time in residual"
      call time_start_phase(PHASE_WORK,ttot=ttot,labelttot=tlabel)
   end if

end subroutine get_riccs_transfo


!> \brief  Calculate transition moments and oscilator strength.
!> \author Pablo Baudin
!> \date   May 2016
subroutine get_ricc2_oscillator_strength(nb,no,nv,nexc,t1,l1,excit,fock,Co_l,Cv_l,lsit)

   implicit none

   !> Number of basis functions
   integer, intent(in) :: nb
   !> Number of occupied orbitals
   integer, intent(in) :: no
   !> Number of virtual orbitals
   integer, intent(in) :: nv
   !> Number of transition requested
   integer, intent(in) :: nexc
   !> the singles amplitudes
   type(tensor), intent(inout) :: t1, l1(nexc)
   !> excitation energies
   real(realk), intent(in) :: excit(nexc)
   !> Fock matrix in AO basis
   type(tensor), intent(in) :: fock
   !> canonical MO coefficients
   type(tensor), intent(in) :: Co_l, Cv_l
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   !> local variables
   type(tensor) :: xv, yo, Co, Cv, Uo, Uv
   type(tensor) :: t1fock, foo, fvv, fov, fvo
   real(realk), pointer :: eocc(:), evir(:)
   logical :: local, bg
   integer(tensor_standard_int) :: type1

   real(realk), pointer :: diplen_ao(:,:,:), diplen_mo(:,:,:)
   real(realk), pointer :: dens(:,:), w1(:)
   real(realk), pointer :: rmom(:,:), lmom(:,:), strength(:)
   integer :: i,j,ii,aa, iexc, output, nm
   real(realk), external :: ddot

   ! Background buffering and local argument
   bg = mem_is_background_buf_init()
   local = set_default_local_argument()
   output = DECinfo%output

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

   ! get orbital energies
   call mem_alloc(eocc,no)
   call mem_alloc(evir,nv)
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
      call ccsolver_trafo_basis(Uo,Uv,l1(iexc),.true.)
   end do
   call tensor_minit(xv,[nb,nv],local=local,Ttype=type1,bg=bg,label='xv_osc')
   call tensor_minit(yo,[nb,no],local=local,Ttype=type1,bg=bg,label='yo_osc')
   call tensor_minit(t1fock,[nb,nb],local=local,Ttype=type1,bg=bg,label='t1fock_osc')
   call get_t1_matrices(lsit,t1,Co,Cv,yo,xv,fock,t1fock,.true.)
   call tensor_free(t1fock) ! not needed here


   ! get dipole length integrals in MO-basis
   ! ---------------------------------------
   nm = no + nv
   call mem_alloc(diplen_ao,nb,nb,3)
   call mem_alloc(diplen_mo,nm,nm,3)
   call mem_alloc(w1,nb*nb)
   diplen_ao = 0.0e0_realk
   diplen_mo = 0.0e0_realk
   call ii_get_integral_full(output,6,lsit%setting,diplen_ao,nb,3,'DIPLEN ')
   do i=1,3
      ! transform to T1-transformed MO basis
      !
      ! oo part
      call dgemm('t','n',no,nb,nb,1.0E0_realk,Co%p%p,nb,diplen_ao(:,:,i),nb,0.0E0_realk,w1,no)
      call dgemm('n','n',no,no,nb,1.0E0_realk,w1,no,yo%p%p,nb,0.0E0_realk,diplen_mo(1:no,1:no,i),no)
      !
      ! ov part
      call dgemm('t','n',no,nb,nb,1.0E0_realk,Co%p%p,nb,diplen_ao(:,:,i),nb,0.0E0_realk,w1,no)
      call dgemm('n','n',no,nv,nb,1.0E0_realk,w1,no,Cv%p%p,nb,0.0E0_realk,diplen_mo(1:no,no+1:nm,i),no)
      !
      ! vo part
      call dgemm('t','n',nv,nb,nb,1.0E0_realk,xv%p%p,nb,diplen_ao(:,:,i),nb,0.0E0_realk,w1,nv)
      call dgemm('n','n',nv,no,nb,1.0E0_realk,w1,nv,yo%p%p,nb,0.0E0_realk,diplen_mo(no+1:nm,1:no,i),nv)
      !
      ! vv part 
      call dgemm('t','n',nv,nb,nb,1.0E0_realk,xv%p%p,nb,diplen_ao(:,:,i),nb,0.0E0_realk,w1,nv)
      call dgemm('n','n',nv,nv,nb,1.0E0_realk,w1,nv,Cv%p%p,nb,0.0E0_realk,diplen_mo(no+1:nm,no+1:nm,i),nv)
   end do
   call mem_dealloc(diplen_ao)
   call mem_dealloc(w1)

   call mem_alloc(dens,nm,nm)
   call mem_alloc(rmom,nexc,3)
   call mem_alloc(lmom,nexc,3)
   call mem_alloc(strength,nexc)
   rmom = 0.0_realk
   lmom = 0.0_realk
   dens = 0.0_realk

      write(DECinfo%output,*) " vector t1 amp", iexc
      call ls_output(t1%p%p,1,nv,1,no,nv,no,1,DECinfo%output)

   ! loop over each transition
   ! -------------------------
   exc_loop: do iexc=1,nexc

      ! get eta density matrix from right eigenvectors
      ! ----------------------------------------------

      ! get xi density matrix from transition moments multipliers
      ! ---------------------------------------------------------

      ! get left transition moments
      ! ---------------------------
      !do i=1,3
      !   lmom(iexc,i) = ddot(nb*nb,dens,1,diplen(:,:,i),1)
      !end do

      ! get xi density matrix from left eigenvectors
      ! --------------------------------------------
      call get_ricc2_xi_density_matrix(nb,no,nv,nm,dens,diplen_mo,t1,l1(iexc),Co,Cv,xv,yo,eocc,evir,excit(iexc),lsit)

      write(DECinfo%output,*) " dens mat", iexc
      call ls_output(dens,1,nm,1,nm,nm,nm,1,DECinfo%output)

      write(DECinfo%output,*) " bopt1", iexc
      call ls_output(l1(iexc)%p%p,1,nv,1,no,nv,no,1,DECinfo%output)

      ! get right transition moments
      ! ----------------------------
      do i=1,3
         write(DECinfo%output,*) " diplen", i
         call ls_output(diplen_mo(:,:,i),1,nm,1,nm,nm,nm,1,DECinfo%output)
         print *, "rmom oo = ",i,iexc, ddot(no*no,dens(1:no,1:no),1,diplen_mo(1:no,1:no,i),1)
         print *, "rmom ov = ",i,iexc, ddot(no*nv,dens(1:no,1+no:nm),1,diplen_mo(1:no,1+no:nm,i),1)
         print *, "rmom vo = ",i,iexc, ddot(nv*no,dens(1+no:nm,1:no),1,diplen_mo(1+no:nm,1:no,i),1)
         print *, "rmom vv = ",i,iexc, ddot(nv*nv,dens(1+no:nm,1+no:nm),1,diplen_mo(1+no:nm,1+no:nm,i),1)
         print *, "total =",ddot(nm*nm,dens,1,diplen_mo(:,:,i),1)
         rmom(iexc,i) = ddot(nm*nm,dens,1,diplen_mo(:,:,i),1)
      end do

      ! get oscillator strength
      ! -----------------------
      lmom = rmom !temp
      strength(iexc) = ddot(3,rmom(iexc,:),1,lmom(iexc,:),1)

   end do exc_loop

   write(output,'(////6X,A)') 'Excitation              Transition Dipole Moments               Oscillator'
   write(output,'(6X,A)') ' Energies            x               y               z           Strengths'
   write(output,'(6X,A)') '=========================================================================='
   do iexc=1,nexc
      write(output,'(5f16.8)') excit(iexc), rmom(iexc,1:3), strength(iexc)
   end do
   write(output,*) 


   ! transform back to original basis and free
   ! -----------------------------------------
   call ccsolver_trafo_basis(Uo,Uv,t1,.false.)
   do iexc=1,nexc
      call ccsolver_trafo_basis(Uo,Uv,l1(iexc),.false.)
   end do
   call mem_dealloc(eocc)
   call mem_dealloc(evir)
   call tensor_free(Uo)
   call tensor_free(Uv)
   call tensor_free(Co)
   call tensor_free(Cv)
   call tensor_free(xv)
   call tensor_free(yo)
   call mem_dealloc(rmom)
   call mem_dealloc(lmom)
   call mem_dealloc(strength)
   call mem_dealloc(diplen_mo)
   call mem_dealloc(dens)

end subroutine get_ricc2_oscillator_strength


!> \brief  Calculate one-particle ricc2 density matrices for first order properties
!          [denoted with xi super-script in J. Chem. Phys. 117. 6939 (2002)]
!> \Author Pablo Baudin
!> \Date   May 2016
subroutine get_ricc2_xi_density_matrix(nb,no,nv,nm,dens,diplen_mo,t1,b1,Co,Cv,xv,yo,eocc,evir,excit,lsit)

   implicit none

   !> orbital dimensions
   integer, intent(in) :: nb, no, nv, nm
   !> one-particle (xi) density matrix
   real(realk), intent(inout) :: dens(nm,nm), diplen_mo(nm,nm,3)
   !> singles amplitudes 
   type(tensor), intent(in) :: t1, b1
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
   real(realk), pointer :: Boo(:), Bvo(:), Bov(:), Bbar1(:), Bbar2(:)
   real(realk), pointer :: t1tmp(:,:), b1tmp(:,:), tfov(:,:), interQ(:)
   real(realk), pointer :: w1(:), w2(:), t2(:), b2(:)
   real(realk) :: fac, norm
   real(realk), external :: ddot
   integer :: nx, nbx, i,a,j,b
   integer :: bdim, nbat, bd, bsta, ibat

   nx = lsit%input%molecule%nbastAUX
   nbx = nx
   dens = 0.0e0_realk

   ! Get b1 transformation matrices
   ! ------------------------------
   call mem_alloc(xbo,nb,no,'RI-CC2-dens-xi xbo')
   call mem_alloc(ybv,nb,nv,'RI-CC2-dens-xi ybv')
   call get_b1_transformation_matrices_left(nb,no,nv,b1,xv%p%p,yo%p%p,xbo,ybv)
     
   ! Get three center integrals in MO basis 
   ! --------------------------------------
   call get_ricc2_integrals(nx,nb,nm,no,nv,nbx,Boo,Bvo,Bov,Co%p%p,Cv%p%p, &
      & xv%p%p,yo%p%p,.true.,lsit,.false.)
   call mem_dealloc(Boo)
     
   call get_b1_ricc2_integrals_left(nx,nb,nm,no,nv,Bbar1,Bbar2,Cv%p%p,ybv,Co%p%p,xbo,lsit)
   call mem_dealloc(xbo)
   call mem_dealloc(ybv)
     
   ! get t1 transformed fock matrix
   ! ------------------------------
   call mem_alloc(t1tmp,no,nv,'RI-CC2-dens-xi: t1tmp')
   call mem_alloc(b1tmp,no,nv,'RI-CC2-dens-xi: b1tmp')
   call mem_alloc(tfov,no,nv,'RI-CC2-dens-xi tfov')
   call mem_alloc(interQ,nx,'RI-CC2-dens-xi: interQ')
   call mem_alloc(w1,max(nv*no*nv*no,nx*no*no))
   call mem_alloc(w2,max(nv*no*nv*no,nx*no*no))

   ! b1tmp[i,a] <= b1[a,i] (reordering)
   call array_reorder_2d(1.0e0_realk,b1%p%p,nv,no,[2,1],0.0e0_realk,b1tmp)
   ! t1tmp[i,a] <= t1[a,i] (reordering)
   call array_reorder_2d(1.0e0_realk,t1%p%p,nv,no,[2,1],0.0e0_realk,t1tmp)
   call get_x1trans_mo_fock(nx,nb,no,nv,t1tmp,interQ,Bov,tfov,w1,w2)

   call mem_dealloc(w2)
   call mem_dealloc(interQ)
    

   call mem_alloc(t2,nv*no*nv*no)
   call mem_alloc(b2,nv*no*nv*no)

   ! Batch over occupied index I
   ! ===========================
   bdim = no
   nbat=(no-1)/bdim + 1 ! number of batches
   bd = bdim ! batch dimension
   bsta = 1  ! starting index in full space
   BatchI: do ibat=1,nbat

      if (ibat==nbat) bd = no - bdim*(nbat-1) ! dimenstion of last batch

      ! get ground states doubles amplitudes
      ! ------------------------------------
      call get_batched_doubles_amplitudes(nx,nb,no,nv,nbx,bd,bsta,Bvo,tfov,eocc,evir, &
         & w1,t2,job=1,t1=t1tmp,twocme=.false.)

      ! get left excitation doubles amplitudes
      ! --------------------------------------
      call get_batched_doubles_amplitudes(nx,nb,no,nv,nbx,bd,bsta,Bvo,tfov,eocc,evir, &
         & w1,b2,job=5,t1=t1tmp,b1=b1tmp,Bov=Bov,Bbar2=Bbar2,Bbar1=Bbar1,excit=excit)

      ! normalize excitation vector
      ! should be normalized as L^T R = 1
      norm = 0.0e0_realk
      do i=1,no
         do j=1,no
            do a=1,nv
               do b=1,nv
                  if ((i==j).and.(a==b)) then
                     norm = norm + b2(a + (i-1)*nv + (b-1)*nv*no + (j-1)*nv*no*nv) &
                        & *b2(a + (i-1)*nv + (b-1)*nv*no + (j-1)*nv*no*nv)
                  else
                     norm = norm + 0.5_realk*b2(a + (i-1)*nv + (b-1)*nv*no + (j-1)*nv*no*nv) &
                        & *b2(a + (i-1)*nv + (b-1)*nv*no + (j-1)*nv*no*nv)
                  end if
               end do
            end do
         end do
      end do
      fac = 1.0e0_realk/( dsqrt(ddot(nv*no,b1tmp,1,b1tmp,1) + norm) )
      b1tmp = fac*b1tmp
      b2 = fac*b2
      call tensor_scale(b1,fac)
      write(DECinfo%output,*) " b1 in dens"
      call ls_output(b1%p%p,1,nv,1,no,nv,no,1,DECinfo%output)
      write(DECinfo%output,*) " b2 in dens"
      call ls_output(b2,1,nv*no,1,nv*no,nv*no,nv*no,1,DECinfo%output)

      ! get density matrix
      ! ------------------
      call workhorse_ricc2_xi_matrix_dbg(no,nv,nm,diplen_mo,b1,t2,b2)
      call workhorse_ricc2_xi_density_matrix_dbg(no,nv,nm,dens,b1tmp,t2,b2)

   end do BatchI


   ! free stuff
   ! ----------
   call mem_dealloc(t2)
   call mem_dealloc(b2)
   call mem_dealloc(b1tmp)
   call mem_dealloc(t1tmp)
   call mem_dealloc(w1)
   call mem_dealloc(tfov)
   call mem_dealloc(Bov)
   call mem_dealloc(Bvo)
   call mem_dealloc(Bbar1)
   call mem_dealloc(Bbar2)

end subroutine get_ricc2_xi_density_matrix

subroutine workhorse_ricc2_xi_density_matrix_dbg(no,nv,nm,dens,b1,t2,b2)
   implicit none
   integer, intent(in) :: no, nv, nm
   real(realk), intent(inout) :: dens(nm,nm)
   real(realk), intent(in) :: b1(no,nv)
   real(realk), intent(in) :: t2(nv*no*nv*no), b2(nv*no*nv*no)

   integer :: k,c,b,a,i,j,ii,jj

   ! oo part
   do k=1,no
      do b=1,nv
         do i=1,no
            do j=1,no
               do a=1,nv
                  ii = a + (j-1)*nv + (b-1)*nv*no + (k-1)*nv*no*nv
                  jj = a + (i-1)*nv + (b-1)*nv*no + (k-1)*nv*no*nv
                  dens(i,j) = dens(i,j) - b2(ii)*t2(jj)
                  !dens(i,j) = dens(i,j) - 2.0e0_realk*b2(ii)*t2(jj)
               end do
            end do
         end do
      end do
   end do

   ! ov part
   do k=1,no
      do c=1,nv
         do i=1,no
            do a=1,nv
               ii = a + (i-1)*nv + (c-1)*nv*no + (k-1)*nv*no*nv
               jj = a + (k-1)*nv + (c-1)*nv*no + (i-1)*nv*no*nv
               !if ((i==k).and.(c==a)) then
               !   dens(i,no+a) = dens(i,no+a) + 2.0e0_realk*b1(k,c)*(2.0e0_realk*t2(ii) - t2(jj))
               !else
                  dens(i,no+a) = dens(i,no+a) + b1(k,c)*(2.0e0_realk*t2(ii) - t2(jj))
               !end if
            end do
         end do
      end do
   end do

   ! vo part
   do i=1,no
      do a=1,nv
         dens(no+a,i) = b1(i,a)
      end do
   end do

   ! vv part
   do j=1,no
      do c=1,nv
         do i=1,no
            do b=1,nv
               do a=1,nv
                  ii = a + (i-1)*nv + (c-1)*nv*no + (j-1)*nv*no*nv
                  jj = b + (i-1)*nv + (c-1)*nv*no + (j-1)*nv*no*nv
                  dens(no+a,no+b) = dens(no+a,no+b) + b2(ii)*t2(jj)
                  !dens(no+a,no+b) = dens(no+a,no+b) + 2.0e0_realk*b2(ii)*t2(jj)
               end do
            end do
         end do
      end do
   end do

end subroutine workhorse_ricc2_xi_density_matrix_dbg


subroutine workhorse_ricc2_xi_matrix_dbg(no,nv,nm,diplen_mo,b1,t2,b2)
   implicit none
   integer, intent(in) :: no, nv, nm
   real(realk), intent(inout) :: diplen_mo(nm,nm,3)
   type(tensor),intent(in) :: b1
   real(realk), intent(in) :: t2(nv*no*nv*no), b2(nv*no*nv*no)

   real(realk), pointer :: x1(:,:), x2(:,:,:,:)
   real(realk) :: mom, fac

   integer :: k,c,b,a,i,j,ii,jj,p
   real(realk), external :: ddot

   call mem_alloc(x1,nv,no)
   call mem_alloc(x2,nv,no,nv,no)
   do p=1,3

      x1 = 0.0_realk
      x2 = 0.0_realk
      ! x_ai = V_ai + sum_ck V_kc (2*t[ai,ck] - t[ak,ci])
      do i=1,no
         do a=1,nv
            x1(a,i) = x1(a,i) + diplen_mo(no+a,i,p)
         end do
      end do

      do i=1,no
         do a=1,nv
            do c=1,nv
               do k=1,no
                  ii = c + (k-1)*nv + (a-1)*nv*no + (i-1)*nv*no*nv
                  jj = c + (i-1)*nv + (a-1)*nv*no + (k-1)*nv*no*nv
                  x1(a,i) = x1(a,i) + diplen_mo(k,no+c,p)*(2.0e0_realk*t2(ii) - t2(jj))
               end do
            end do
         end do
      end do

      ! print singles part
      write(decinfo%output,*) " Singles xi matrix", p
      call ls_output(x1,1,nv,1,no,nv,no,1,DECinfo%output)

      ! contract with singles left vector
      mom = ddot(nv*no,b1%p%p,1,x1,1)
      write(DECinfo%output,*) " RIGHT MOMENT singles : ", p, ddot(nv*no,b1%p%p,1,x1,1)

      ! x_aibj = sum_c V_ac t[ac,ij] - sum_k V_ik t[ai,bk] 
      do i=1,no
         do j=1,no
            do a=1,nv
               do b=1,nv
                  do c=1,nv
                     fac = 0.5e0_realk
                     if ((a==b).and.(i==j)) fac=1.e0_realk

                     ii = c + (i-1)*nv + (a-1)*nv*no + (j-1)*nv*no*nv
                     x2(a,i,b,j) = x2(a,i,b,j) + fac*diplen_mo(no+b,no+c,p)*t2(ii)
                     ii = c + (j-1)*nv + (b-1)*nv*no + (i-1)*nv*no*nv
                     x2(a,i,b,j) = x2(a,i,b,j) + fac*diplen_mo(no+a,no+c,p)*t2(ii)
                  end do
               end do
            end do
         end do
      end do

      do i=1,no
         do j=1,no
            do a=1,nv
               do b=1,nv
                  do k=1,no
                     fac = 0.5e0_realk
                     if ((a==b).and.(i==j)) fac=1.0e0_realk

                     ii = b + (k-1)*nv + (a-1)*nv*no + (j-1)*nv*no*nv
                     x2(a,i,b,j) = x2(a,i,b,j) - fac*diplen_mo(k,j,p)*t2(ii)
                     ii = a + (k-1)*nv + (b-1)*nv*no + (i-1)*nv*no*nv
                     x2(a,i,b,j) = x2(a,i,b,j) - fac*diplen_mo(k,i,p)*t2(ii)
                  end do
               end do
            end do
         end do
      end do

      ! print doubles part
      write(decinfo%output,*) " Doubles xi matrix", p
      call ls_output(x2,1,nv*no,1,no*nv,nv*no,no*nv,1,DECinfo%output)

      ! contract with doubles left vector
      mom = mom + ddot(nv*no*nv*no,b2,1,x2,1)

      write(DECinfo%output,*) " RIGHT MOMENT doubles : ", p, ddot(nv*no*nv*no,b2,1,x2,1)
      write(DECinfo%output,*) " RIGHT MOMENT : ", p, mom

   end do
   call mem_dealloc(x1)
   call mem_dealloc(x2)

end subroutine workhorse_ricc2_xi_matrix_dbg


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
   real(realk), pointer :: Boo(:), Bvo(:), Bov(:)
   real(realk), pointer :: w1(:,:,:,:), w2(:,:,:,:)
   integer :: nx, nbx, nm, i ,a, j, b, ii

   nx = lsit%input%molecule%nbastAUX
   nbx = nx
   nm = no + nv


   ! Get three center integrals in MO basis 
   ! --------------------------------------
   call get_ricc2_integrals(nx,nb,nm,no,nv,nbx,Boo,Bvo,Bov,Co%p%p,Cv%p%p, &
      & xv%p%p,yo%p%p,.true.,lsit,.true.)
   call mem_dealloc(Boo)
   call mem_alloc(w1,nv,no,nv,no)
   call mem_alloc(w2,nv,no,nv,no)
     
   ! Get full T1-transformed integral g_aibj = sum_Q B^Q_ai B^Q_bj
   !
   ! w1[a,i;b,j] <= Bvo[Q;a,i]^T Bvo[Q;b,j]
   call dgemm('t','n',nv*no,nv*no,nbx,1.0e0_realk,Bvo,nbx,Bvo,nbx,0.0e0_realk,w1,nv*no)


   ! Get doubles amplitudes
   ! ----------------------
   !
   ! w2[a,i,b,j] <= w1[a,i,b,j]/(eo[i] - ev[a] + eo[j] - ev[b])
   do j=1,no
      do b=1,nv
         do i=1,no
            do a=1,nv
               w2(a,i,b,j) = w1(a,i,b,j)/(eocc(i) - evir(a) + eocc(j) - evir(b))
            end do
         end do
      end do
   end do
   call mem_dealloc(w1)
   call mem_alloc(w1,no,nv,no,nv)

   ! Get full integral g_iajb = sum_Q B^Q_ia B^Q_jb
   !
   ! w1[i,a;j,b] <= Bov[Q;i,a]^T Bov[Q;j,b]
   call dgemm('t','n',no*nv,no*nv,nbx,1.0e0_realk,Bov,nbx,Bov,nbx,0.0e0_realk,w1,no*nv)
   call mem_dealloc(Bov)
   call mem_dealloc(Bvo)


   ! convert to tensors
   ! ------------------
   call tensor_convert(w1,iajb,[2,1,4,3])
   call tensor_convert(w2,t2)
   call mem_dealloc(w1)
   call mem_dealloc(w2)


end subroutine dec_get_ricc2_doubles


!> \brief  Wrapper to three center integral routine for ricc2 integrals
!> \author Pablo Baudin
!> \date   Nov. 2015
!
! Get Bpq quantities by transformation of C^P_alpha,beta = VPQ^{-1/2} (Q|alpha,beta)
! All Bpq quantities are allocated during this routine and needs to be deallocated
! outside.
!
! FIXME: We should calculate C^P_alpha,beta only once and then transform it.
subroutine get_ricc2_integrals(nx,nb,nm,no,nv,nbx,Boo,Bvo,Bov,Co,Cv,xv,yo,first,lsit,right)

   implicit none

   !> Number of auxiliary basis functions
   integer, intent(in) :: nx
   !> Number of basis functions
   integer, intent(in) :: nb
   !> Number of molecular orbitals
   integer, intent(in) :: nm
   !> Number of occupied orbitals
   integer, intent(in) :: no
   !> Number of virtual orbitals
   integer, intent(in) :: nv
   ! Batch dimension of Boo and Bvo on auxiliary set (output)
   integer, intent(inout) :: nbx
   !> three center integrals (allocated inside the routine)
   real(realk), pointer, intent(inout) :: Boo(:), Bvo(:), Bov(:)
   !> transformation matrices for t1-transformed integrals
   real(realk), intent(in) :: xv(nb,nv), yo(nb,no)
   !> canonical MO coefficients
   real(realk) :: Co(nb,no), Cv(nb,no)
   !> First iteration
   logical, intent(in) :: first
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit
   !> is it a call for right transformation
   logical, intent(in) :: right

   !> Local variables
   real(realk), pointer :: VPQ(:)
   integer :: myrank, nnodes
   integer :: nbatchx
   integer :: i,ii,jj
   integer :: funit
   logical :: file_exists
   logical :: create_VPQ
   logical :: master, slaves
   character(25) :: filename
   character :: intspec(5)


   ! Set MPI related info
   ! --------------------
   myrank = 0
   nnodes = 1
   master = .true.
   slaves = .false. ! is there local slaves
#ifdef VAR_MPI
   myrank = infpar%lg_mynum
   nnodes = infpar%lg_nodtot
   master = (myrank == infpar%master)
   slaves = (nnodes>1)
#endif


   ! Set 3-center integrals specifications
   ! -------------------------------------
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator

   create_VPQ = .true.  ! on first call we calculate VPQ and get it back
   call mem_alloc(VPQ,nx*nx)


   ! Get Bvo[Q,~a,~j]
   ! ----------------
   call build_CalphaMO2(lsit,master,nb,nb,nx,DECinfo%output,.false., &
      & slaves,xv,nv,yo,no,myrank,nnodes,Bvo,nbx,VPQ, &
      & create_VPQ,intspec,.false.)
   create_VPQ = .false. ! VPQ has been calculated


   if (right) then
      ! for right transformation

      ! Get Boo[Q,i,~j] ordered as Boo[Q,~j,i]
      ! --------------------------------------
      call build_CalphaMO2(lsit,.true.,nb,nb,nx,DECinfo%output,.false., &
         & .false.,yo,no,co,no,myrank,nnodes,Boo,nbatchx,VPQ, &
         & create_VPQ,intspec,.false.)
   else
      ! for left transformation (reversed)

      ! Get Boo[Q,i,~j] in that (canonical) order
      ! -----------------------------------------
      call build_CalphaMO2(lsit,.true.,nb,nb,nx,DECinfo%output,.false., &
         & .false.,Co,no,yo,no,myrank,nnodes,Boo,nbatchx,VPQ, &
         & create_VPQ,intspec,.false.)
   end if


   ! Get Bov[Q,i,a]
   ! --------------
   ! 
   ! This integral is not T1-transformed, therefore it is calculated in
   ! the first iteration and read from disk afterwards.
   funit = -1
   filename = "ricc2_Bint.restart"
   if (first) then 

      ! calculate integral
      call build_CalphaMO2(lsit,.true.,nb,nb,nx,DECinfo%output,.false., &
         & .false.,Co,no,Cv,nv,myrank,nnodes,Bov,nbatchx,VPQ, &
         & create_VPQ,intspec,.false.)

      ! store on disk
      call lsopen(funit,filename,'unknown','unformatted')
      write(funit) Bov
      call lsclose(funit,'KEEP')
   else

      ! sanity check
      inquire(file=filename,exist=file_exists)
      if (.not.file_exists) then
         call lsquit("get_ricc2_integrals: file ricc2_Bint.restart missing",DECinfo%output)
      end if

      ! read integral from disk
      call mem_alloc(Bov,nx*no*nv,'RI-CC2: Bov')
      call lsopen(funit,filename,'unknown','unformatted')
      read(funit) Bov
      call lsclose(funit,'KEEP')
   end if

   call mem_dealloc(VPQ)

end subroutine get_ricc2_integrals


!> \brief  Get 3-center integrals with b1 transformation for right transfo
!> \author Pablo Baudin
!> \date   Nov. 2015
!
! Bbar1[P;a,i] = xbv[alpha,a]^T C^P_alpha,beta yo[beta,i]
! Bbar2[P;a,i] = xv[alpha,a]^T C^P_alpha,beta ybo[beta,i]
! C^P_alpha,beta = VPQ^{-1/2} (Q|alpha,beta)
!
! All integrals are allocated during this routine and needs to be deallocated
! outside.
subroutine get_b1_ricc2_integrals_right(nx,nb,nm,no,nv,Bbar1,Bbar2,xv,xbv,yo,ybo,lsit)

   implicit none

   !> Number of auxiliary basis functions
   integer, intent(in) :: nx
   !> Number of basis functions
   integer, intent(in) :: nb
   !> Number of molecular orbitals
   integer, intent(in) :: nm
   !> Number of occupied orbitals
   integer, intent(in) :: no
   !> Number of virtual orbitals
   integer, intent(in) :: nv
   !> three center integrals (allocated inside the routine)
   real(realk), pointer, intent(inout) :: Bbar1(:), Bbar2(:)
   !> transformation matrices for t1-transformed integrals
   real(realk), intent(in) :: xv(nb,nv), yo(nb,no)
   !> transformation matrices for b1-transformed integrals
   real(realk), intent(in) :: xbv(nb,nv), ybo(nb,no)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   !> Local variables
   real(realk), pointer :: VPQ(:)
   integer :: myrank, nnodes
   integer :: nbatchx
   integer :: i,ii,jj
   logical :: create_VPQ
   logical :: master
   character :: intspec(5)


   ! Set MPI related info
   ! --------------------
   myrank = 0
   nnodes = 1
   master = .true.
#ifdef VAR_MPI
   myrank = infpar%lg_mynum
   nnodes = infpar%lg_nodtot
   master = (myrank == infpar%master)
#endif


   ! Set 3-center integrals specifications
   ! -------------------------------------
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator


   create_VPQ = .true.  ! on first call we calculate VPQ and get it back
   call mem_alloc(VPQ,nx*nx)

   call build_CalphaMO2(lsit,master,nb,nb,nx,DECinfo%output,.false., &
      & .false.,xv,nv,ybo,no,myrank,nnodes,Bbar2,nbatchx,VPQ, &
      & create_VPQ,intspec,.false.)

   create_VPQ = .false.
   call build_CalphaMO2(lsit,master,nb,nb,nx,DECinfo%output,.false., &
      & .false.,xbv,nv,yo,no,myrank,nnodes,Bbar1,nbatchx,VPQ, &
      & create_VPQ,intspec,.false.)

   call mem_dealloc(VPQ)

end subroutine get_b1_ricc2_integrals_right


!> \brief  Get 3-center integrals with b1 transformation for left transfo
!> \author Pablo Baudin
!> \date   Mar. 2016
!
! Bbar1[P;i,a] = xbo[alpha,i]^T C^P_alpha,beta Cv[beta,a]
! Bbar2[P;i,a] = Co[alpha,i]^T C^P_alpha,beta ybv[beta,a]
! C^P_alpha,beta = VPQ^{-1/2} (Q|alpha,beta)
!
! All integrals are allocated during this routine and needs to be deallocated
! outside.
subroutine get_b1_ricc2_integrals_left(nx,nb,nm,no,nv,Bbar1,Bbar2,Cv,ybv,Co,xbo,lsit)

   implicit none

   !> Number of auxiliary basis functions
   integer, intent(in) :: nx
   !> Number of basis functions
   integer, intent(in) :: nb
   !> Number of molecular orbitals
   integer, intent(in) :: nm
   !> Number of occupied orbitals
   integer, intent(in) :: no
   !> Number of virtual orbitals
   integer, intent(in) :: nv
   !> three center integrals (allocated inside the routine)
   real(realk), pointer, intent(inout) :: Bbar1(:), Bbar2(:)
   !> canonical transformation matrices 
   real(realk), intent(in) :: Cv(nb,nv), Co(nb,no)
   !> transformation matrices for b1-transformed integrals (left-transfo)
   real(realk), intent(in) :: xbo(nb,no), ybv(nb,nv)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   !> Local variables
   real(realk), pointer :: VPQ(:)
   integer :: myrank, nnodes
   integer :: nbatchx
   integer :: i,ii,jj
   logical :: create_VPQ
   logical :: master
   character :: intspec(5)


   ! Set MPI related info
   ! --------------------
   myrank = 0
   nnodes = 1
   master = .true.
#ifdef VAR_MPI
   myrank = infpar%lg_mynum
   nnodes = infpar%lg_nodtot
   master = (myrank == infpar%master)
#endif


   ! Set 3-center integrals specifications
   ! -------------------------------------
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator


   create_VPQ = .true.  ! on first call we calculate VPQ and get it back
   call mem_alloc(VPQ,nx*nx)

   call build_CalphaMO2(lsit,master,nb,nb,nx,DECinfo%output,.false., &
      & .false.,xbo,no,Cv,nv,myrank,nnodes,Bbar1,nbatchx,VPQ, &
      & create_VPQ,intspec,.false.)

   create_VPQ = .false.
   call build_CalphaMO2(lsit,master,nb,nb,nx,DECinfo%output,.false., &
      & .false.,Co,no,ybv,nv,myrank,nnodes,Bbar2,nbatchx,VPQ, &
      & create_VPQ,intspec,.false.)

   call mem_dealloc(VPQ)

end subroutine get_b1_ricc2_integrals_left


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
   type(tensor), intent(in) :: b1
   !> canonical MO coefficients
   real(realk), intent(in) :: Co(nb,no), Cv(nb,no)
   !> b1-transformed matrices
   real(realk), intent(out) :: xbv(nb,nv), ybo(nb,no)

   ! xbv[alpha;a] <= - Co[alpha;i] b1[a;i]^T
   call dgemm('n','t',nb,nv,no,-1.0E0_realk,Co,nb,b1%p%p,nv,0.0E0_realk,xbv,nb)

   ! ybo[alpha;i] <=   Cv[alpha;a] b1[a;i]
   call dgemm('n','n',nb,no,nv,1.0E0_realk,Cv,nb,b1%p%p,nv,0.0E0_realk,ybo,nb)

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
   type(tensor), intent(in) :: b1
   !> T1-transformed transformation matrices
   real(realk), intent(in) :: xv(nb,nv), yo(nb,no)
   !> T1b1-transformed matrices (see below Eq. 18 in JCP 117, 6939)
   real(realk), intent(out) :: xbo(nb,no), ybv(nb,nv)

   ! xbo[alpha;i] <= xv[alpha;a] b1[a;i]
   call dgemm('n','n',nb,no,nv,1.0E0_realk,xv,nb,b1%p%p,nv,0.0E0_realk,xbo,nb)

   ! ybv[alpha;a] <= - yo[alpha;i] b1[a;i]^T
   call dgemm('n','t',nb,nv,no,-1.0E0_realk,yo,nb,b1%p%p,nv,0.0E0_realk,ybv,nb)

 end subroutine get_b1_transformation_matrices_left



!> \brief  Calculate E-intermediate for left vectors in RICC2 linear response.
!> \author Pablo Baudin
!> \date   Nov. 2015
!
! E_ab = ~F_ab - sum_{Q,k} Y[Q,a,i] B[Q,i,b]
! E_ij = ~F_ij - sum_{Q,a} B[Q,i,a] Y[Q,a,j]
!
! Where the Y and B intermediates are expected to be on disk.
!
! w1size = max(nb*nv, nv*nx*no, nb*no, no*nx*nv)
subroutine get_E_intermediates(nx,nb,no,nv,t1fock,Cv,Co,xv,yo,w1,Eab,Eij,Yinter,Bov)

   implicit none

   !> orbital dimentions
   integer, intent(in) :: nx, nb, no, nv 
   !> t1-transformed fock matrix
   type(tensor), intent(in) :: t1fock
   !> canonical MO coefficients
   real(realk), intent(in) :: Co(nb,no), Cv(nb,no)
   !> t1-transformed matrices
   real(realk), intent(in) :: xv(nb,nv), yo(nb,no)
   !> working array
   real(realk), intent(inout) :: w1(:)
   !> E intermediates
   real(realk), intent(inout) :: Eab(nv,nv), Eij(no,no)
   !> Y intermediates from t2
   type(tensor), intent(in) :: Yinter
   !> Bov 3 center integral
   real(realk), intent(in) :: Bov(nx*no*nv)

   !> local variables
   integer :: funit
   character(25) :: filen

   funit = -1
   filen = "ricc2_Eint.restart"


   ! Get T1-transformed fock matrix ~F_ab
   ! ------------------------------------
   !
   ! w1[alpha;b] <= t1fock[alpha;beta] Cv[beta;b]
   call dgemm('n','n',nb,nv,nb,1.0E0_realk,t1fock%p%p,nb,Cv,nb,0.0E0_realk,w1,nb)
   !
   ! Eab[a;b] <= xv[alpha;a]^T w1[alpha;b]
   call dgemm('t','n',nv,nv,nb,1.0E0_realk,xv,nb,w1,nb,0.0E0_realk,Eab,nv)


   ! Get rest of Eab contributions
   ! -----------------------------
   !
   ! w1[a,Q,k] <= Y[Q,a,k] (reordering)
   call array_reorder_3d(1.0e0_realk,Yinter%p%p,nx,nv,no,[2,1,3],0.0e0_realk,w1)
   !
   ! Eab[a;b] <= Eab[a;b] - w1[a;Q,k] B[Q,k;b]
   call dgemm('n','n',nv,nv,nx*no,-1.0E0_realk,w1,nv,Bov,nx*no,1.0E0_realk,Eab,nv)

   ! Get T1-transformed fock matrix ~F_ij
   ! ------------------------------------
   !
   ! w1[alpha;j] <= t1fock[alpha;beta] yo[beta;j]
   call dgemm('n','n',nb,no,nb,1.0E0_realk,t1fock%p%p,nb,yo,nb,0.0E0_realk,w1,nb)
   !
   ! Eij[i;j] <= Co[alpha;i]^T w1[alpha;j]
   call dgemm('t','n',no,no,nb,1.0E0_realk,Co,nb,w1,nb,0.0E0_realk,Eij,no)


   ! Get rest of Eij contributions
   ! -----------------------------
   !
   ! w1[j,Q,c] <= B[Q,j,c] (reordering)
   call array_reorder_3d(1.0e0_realk,Bov,nx,no,nv,[2,1,3],0.0e0_realk,w1)
   !
   ! Eij[i;j] <= Y[Q,c;i]^T w1[j;Q,c]^T
   call dgemm('t','t',no,no,nx*nv,1.0E0_realk,Yinter%p%p,nx*nv,w1,no,1.0E0_realk,Eij,no)


   call lsopen(funit,filen,'unknown','unformatted')
   write(funit) Eab
   write(funit) Eij
   call lsclose(funit,'KEEP')

end subroutine get_E_intermediates


!> \brief  Calculate t1 or b1 transformed MO fock matrix
!> \author Pablo Baudin
!> \date   Nov. 2015
!
! F_ia = 2 sum_Q interQ[Q] Bov[Q;i,a] - sum_{Q,j,b} Bov[Q,j;a] Bov[Q;i;b] x1[j;b]
!
! interQ[Q] = sum_{j,b} Bov[Q;j,b] x1[j,b]
subroutine get_x1trans_mo_fock(nx,nb,no,nv,x1,interQ,Bov,fov,w1,w2)

   implicit none

   !> orbital dimentions
   integer, intent(in) :: nx, nb, no, nv 
   !> Singles amplitudes or trial vector
   real(realk), intent(in) :: x1(no,nv)
   !> intermediates
   real(realk), intent(inout) :: interQ(nx)
   !> 3-center MO integral (occupied, virtual)
   real(realk), intent(in) :: Bov(nx*no*nv)
   !> T1/B1 transformed fock matrix
   real(realk), intent(inout) :: fov(no,nv)
   !> working arrays
   real(realk), intent(inout) :: w1(:), w2(:)


   ! Get intermediate inter^Q = sum_kc B^Q_kc t_kc
   ! ---------------------------------------------
   !
   ! interQ[Q] <= Bov[Q,k,c] t[k,c]
   call dgemv('n',nx,no*nv,1.0E0_realk,Bov,nx,x1,1,0.0E0_realk,interQ,1)


   ! Get x1-transformed MO fock matrix F_ia
   ! --------------------------------------
   !
   ! w1[Q,i;j] <=  Bov[Q,i;b] x1[j;b]^T
   call dgemm('n','t',nx*no,no,nv,1.0e0_realk,Bov,nx*no,x1,no,0.0e0_realk,w1,nx*no)
   !
   ! w2[i,Q,j] <= w1[Q,i,j] (reordering)
   call array_reorder_3d(1.0e0_realk,w1,nx,no,no,[2,1,3],0.0e0_realk,w2)
   !
   ! fov[i,a] <= w2[i;Q,j] Bov[Q,j;a]
   call dgemm('n','n',no,nv,nx*no,1.0e0_realk,w2,no,Bov,nx*no,0.0e0_realk,fov,no)
   !
   ! fov[i,a] <= 2 Bov[Q;i,a]^T interQ[Q] - fov[i,a]
   call dgemv('t',nx,no*nv,2.0E0_realk,Bov,nx,interQ,1,-1.0E0_realk,fov,1)


end subroutine get_x1trans_mo_fock


!> \brief  Calculate t1 or b1 transformed MO fock matrix
!> \author Pablo Baudin
!> \date   Mar. 2016
!
! Get sigma I contribution to left transformation
subroutine get_sigmaI_left(nx,nb,no,nv,Cinter,interQ,Bov,sigma1,w1,w2)

   implicit none

   !> orbital dimentions
   integer, intent(in) :: nx, nb, no, nv 
   !> C intermediate (t2 contracted with b1)
   type(tensor), intent(in) :: Cinter
   !> intermediates
   real(realk), intent(inout) :: interQ(nx)
   !> 3-center MO integral (occupied, virtual)
   real(realk), intent(in) :: Bov(nx*no*nv)
   !> linear-transformed vector
   type(tensor), intent(inout) :: sigma1
   !> working arrays
   real(realk), intent(inout) :: w1(:), w2(:)


   ! Get intermediate inter^Q = sum_kc B^Q_kc C_kc
   ! ---------------------------------------------
   !
   ! w1[k,c] <= Cinter[c,k]
   call array_reorder_2d(1.0e0_realk,Cinter%p%p,nv,no,[2,1],0.0e0_realk,w1)
   !
   ! interQ[Q] <= Bov[Q,k,c] w1[k,c]
   call dgemv('n',nx,no*nv,1.0E0_realk,Bov,nx,w1,1,0.0E0_realk,interQ,1)


   ! Get linear-transformed contribution (Fock like)
   ! -----------------------------------------------
   !
   ! w1[Q,i;j] <=  Bov[Q,i;b] C[b;j]
   call dgemm('n','n',nx*no,no,nv,1.0e0_realk,Bov,nx*no,Cinter%p%p,nv,0.0e0_realk,w1,nx*no)
   !
   ! w2[Q,j,i] <= w1[Q,i,j] (reordering)
   call array_reorder_3d(1.0e0_realk,w1,nx,no,no,[1,3,2],0.0e0_realk,w2)
   !
   ! sigma1[a,i] <= Bov[Q,j;a]^T w2[Q,j;i]
   call dgemm('t','n',nv,no,nx*no,1.0e0_realk,Bov,nx*no,w2,nx*no,0.0e0_realk,sigma1%p%p,nv)
   !
   ! w1[a,i,Q] <= Bov[Q,i,a] (reordering)
   call array_reorder_3d(1.0e0_realk,Bov,nx,no,nv,[3,2,1],0.0e0_realk,w1)
   !
   ! sigma1[a,i] <= 2 w1[a,i;Q] interQ[Q] - sigma1[a,i]
   call dgemv('n',nv*no,nx,2.0E0_realk,w1,nv*no,interQ,1,-1.0E0_realk,sigma1%p%p,1)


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
!   job=5: Same as 4 but for left transformation (I part is done outside)
!   job=6: Calculate Yinter for ground state multiplier's RHS
!
! When called for left-transformation with job=1,3, fov contains trial vector 
! and is contracted with doubles GS amplitudes to form Cinter in vector array
!
! Memory requirment for working arrays:
!   w1size = max(nv*bdim*nv*no, nv*no*nx, no*nv)
!   w2size = max(nv*bdim*nv*no)
subroutine get_Yinter_and_I_contribution(nx,nb,no,nv,nbx,bdim,Bvo,fov,eocc,evir,vector, &
      & w1,w2,job,ecorr,t1,b1,Bov,Bbar2,Bbar1,Yinter,excit)

   implicit none

   !> orbital dimentions
   integer, intent(in) :: nx, nb, no, nv, nbx, bdim
   !> 3-center MO integral (virtual, occupied)
   real(realk), intent(in) :: Bvo(nbx*nv*no)
   !> T1/B1 transformed fock matrix
   real(realk), intent(in) :: fov(no,nv)
   !> orbital energies
   real(realk), intent(in) :: eocc(no), evir(nv)
   !> residual or linear transformed vector depending on job
   type(tensor), intent(inout) :: vector
   !> working arrays
   real(realk), intent(inout) :: w1(:), w2(:)
   !> what kind of job is it (see above):
   integer, intent(in) :: job

   !> correlation energy
   real(realk), intent(inout), optional :: ecorr
   !> singles amplitudes (ground state)
   real(realk), intent(in), optional :: t1(no,nv)
   !> singles amplitudes (transition)
   real(realk), intent(in), optional :: b1(no,nv)
   !> 3-center MO integral (virtual, occupied)
   real(realk), intent(in), optional :: Bov(nx*no*nv)
   real(realk), intent(in), optional :: Bbar1(nx*nv*no)
   real(realk), intent(in), optional :: Bbar2(nx*nv*no)
   !> Y intermediates (outputs)
   type(tensor), intent(inout), optional :: Yinter
   !> guess excitation energy
   real(realk), intent(in), optional :: excit

   !> local variables
   !  ---------------
   real(realk) :: div, extra, factor
   integer :: i,j,a,b,ii,jj,kk, bd, p
   integer :: nbat, ibat, bsta, pos1, pos2
   integer :: funit
   logical :: master
   character(25) :: filen


   master = .true.
#ifdef VAR_MPI
   master = (infpar%lg_mynum == infpar%master)
#endif

   ! Sanity checks
   ! -------------
   if (master.and.(job==2)) then
      if (.not.present(ecorr)) then ! variable for energy contribution must be present
         call lsquit("RICC2 get_Yinter_and_I_contribution: inconsistent input 1",DECinfo%output)
      end if
   end if

   if ((job==4) .and. (.not.present(excit))) then ! the trial excitation energy must be present
      call lsquit("RICC2 get_Yinter_and_I_contribution: inconsistent input 3.1",DECinfo%output)
   end if

   if ((job==5) .and. (.not.present(excit))) then ! the trial excitation energy must be present
      call lsquit("RICC2 get_Yinter_and_I_contribution: inconsistent input 3.2",DECinfo%output)
   end if

   if (job/=3) then
      if (.not.present(Yinter)) then ! the Yintermediates array must be present
         call lsquit("RICC2 get_Yinter_and_I_contribution: inconsistent input 4",DECinfo%output)
      end if
      if (.not.present(Bov)) then ! the Bov array must be present
         call lsquit("RICC2 get_Yinter_and_I_contribution: inconsistent input 5",DECinfo%output)
      end if
   end if


   ! Batch over occupied index I
   ! ===========================
   nbat=(no-1)/bdim + 1 ! number of batches
   bd = bdim ! batch dimension
   bsta = 1  ! starting index in full space
   if (job==2) ecorr = 0.0e0_realk
   BatchI: do ibat=1,nbat

      if (ibat==nbat) bd = no - bdim*(nbat-1) ! dimenstion of last batch

      ! Calculate relevant integrals depending on job
      ! ---------------------------------------------
      call get_batched_doubles_amplitudes(nx,nb,no,nv,nbx,bd,bsta,Bvo,fov,eocc,evir, &
         & w1,w2,job,ecorr,t1,b1,Bov,Bbar2,Bbar1,excit)

      !if (job==2) then
      !   write(DECinfo%output,*) " t2 in Yinter"
      !   call ls_output(w2,1,nv*no,1,nv*no,nv*no,nv*no,1,DECinfo%output)
      !end if
      if ((job==5).or.(job==4)) then
         write(DECinfo%output,*) " b2 in Yinter",job
         call ls_output(w2,1,nv*no,1,nv*no,nv*no,nv*no,1,DECinfo%output)
      end if


      ! Calculate Y-intermediates and store on disk
      ! -------------------------------------------
      select case(job)
      case(1,2,4)
         ! w1[b,j,P] <= Bov[P,j,b] (reordering)
         call array_reorder_3d(1.0e0_realk,Bov,nx,no,nv,[3,2,1],0.0e0_realk,w1)
         !
         ! Yinter[P;a,I] <= w1[b,j;P]^T w2[a,I:b,j]^T
         pos1=1+(bsta-1)*nx*nv
         call dgemm('t','t',nx,nv*bd,nv*no,1.0E0_realk,w1,nv*no,w2,nv*bd,0.0E0_realk,Yinter%p%p(pos1),nx)

      case(5,6)
         ! w1[b,j,P] <= Bvo[P,b,j] (reordering)
         call array_reorder_3d(1.0e0_realk,Bvo,nx,nv,no,[2,3,1],0.0e0_realk,w1)
         !
         ! Yinter[P;a,I] <= w1[b,j;P]^T w2[a,I:b,j]^T
         pos1=1+(bsta-1)*nx*nv
         call dgemm('t','t',nx,nv*bd,nv*no,1.0E0_realk,w1,nv*no,w2,nv*bd,0.0E0_realk,Yinter%p%p(pos1),nx)

         ! for left-transforamation, the I contribution is calculated outside
         bsta = bsta + bd ! starting index for next iteration
         cycle BatchI

      end select


      ! Calculate I contribution
      ! ------------------------
      !
      ! w1[b,j] <= fov[j,b] (reordering)
      call array_reorder_2d(1.0e0_realk,fov,no,nv,[2,1],0.0e0_realk,w1)

      pos1=1+(bsta-1)*nv
      ! vector[a,I] <= vector[a,I] + w2[a,I;b,j] w1[b,j]
      call dgemv('n',nv*bd,nv*no,1.0E0_realk,w2,nv*bd,w1,1,1.0E0_realk,vector%p%p(pos1),1)

      bsta = bsta + bd ! starting index for next iteration
   end do BatchI


#ifdef VAR_MPI
      if (nbx<nx) then
         call time_start_phase(PHASE_COMM)
         call lsmpi_reduction(Yinter%p%p,nx*nv*no,infpar%master,infpar%lg_comm)
         call lsmpi_reduction(vector%p%p,nv*no,infpar%master,infpar%lg_comm)
         if (job==2) call lsmpi_reduction(ecorr,infpar%master,infpar%lg_comm)
         call time_start_phase(PHASE_WORK)
      end if
#endif


end subroutine get_Yinter_and_I_contribution


!> \brief  Calculate RI-CC2 doubles amplitudes (not necessarily ground state)
!> \author Pablo Baudin
!> \date   May 2016

! possibilities:
! --------------
!   job=1: called from residual to get Yintermediates I part 
!   job=2: like job=1 plus correlation energy
!   job=3: called from linear response to get I.1 part (from t2)
!   job=4: called from linear response to get I.2 part (from b2) and Yinter
!   job=5: Same as 4 but for left transformation (I part is done outside)
!   job=6: Calculate Yinter for ground state multiplier's RHS
!
! When called for left-transformation with job=1,3, fov contains trial vector 
! and is contracted with doubles GS amplitudes to form Cinter in vector array
!
! Memory requirment for working arrays:
!   w1size = max(nv*bdim*nv*no, nv*no*nx, no*nv)
!   w2size = max(nv*bdim*nv*no)
subroutine get_batched_doubles_amplitudes(nx,nb,no,nv,nbx,bd,bsta,Bvo,fov,eocc,evir, &
      & w1,w2,job,ecorr,t1,b1,Bov,Bbar2,Bbar1,excit,twocme)

   implicit none

   !> orbital dimentions
   integer, intent(in) :: nx, nb, no, nv, nbx, bd, bsta
   !> 3-center MO integral (virtual, occupied)
   real(realk), intent(in) :: Bvo(nbx*nv*no)
   !> T1/B1 transformed fock matrix
   real(realk), intent(in) :: fov(no,nv)
   !> orbital energies
   real(realk), intent(in) :: eocc(no), evir(nv)
   !> working array for integrals
   real(realk), intent(inout) :: w1(:) 
   !> working array, return doubles amplitudes
   real(realk), intent(inout) :: w2(:)
   !> what kind of job is it (see above):
   integer, intent(in) :: job

   !> correlation energy
   real(realk), intent(inout), optional :: ecorr
   !> singles amplitudes (ground state)
   real(realk), intent(in), optional :: t1(no,nv)
   !> singles amplitudes (transition)
   real(realk), intent(in), optional :: b1(no,nv)
   !> 3-center MO integral (virtual, occupied)
   real(realk), intent(in), optional :: Bov(nx*no*nv)
   real(realk), intent(in), optional :: Bbar1(nx*nv*no)
   real(realk), intent(in), optional :: Bbar2(nx*nv*no)
   !> guess excitation energy
   real(realk), intent(in), optional :: excit
   !> calculate 2*coulomb - exchange contributions
   logical, intent(in), optional :: twocme

   !> local variables
   !  ---------------
   real(realk) :: exc, ec1, ec2, div, extra, factor
   integer :: i,j,a,b,ii,jj,kk, p
   integer :: nbat, ibat, pos1, pos2
   integer :: funit
   logical :: master, do_twocme
   character(25) :: filen

   ec1 = 0.0E0_realk
   ec2 = 0.0E0_realk
   exc = 0.0E0_realk
   if (present(excit)) exc = excit

   select case (job)
   case(1,2,3)
      ! Get T1-transformed integral g_aibj = sum_Q B^Q_ai B^Q_bj
      pos1 = 1+(bsta-1)*nbx*nv
      !
      ! w1[a,I;b,j] <= Bvo[Q;a,I]^T Bvo[Q;b,j]
      call dgemm('t','n',nv*bd,nv*no,nbx,1.0e0_realk,Bvo(pos1),nbx,Bvo,nbx,0.0e0_realk,w1,nv*bd)

   case(4)
      ! Calculate B1-transformed integrals for B2 vector (right-transfo)
      pos1 = 1+(bsta-1)*nx*nv
      call dgemm('t','n',nv*bd,nv*no,nx,1.0e0_realk,Bbar1(pos1),nx,Bvo,nx,0.0e0_realk,w1,nv*bd)
      call dgemm('t','n',nv*bd,nv*no,nx,1.0e0_realk,Bbar2(pos1),nx,Bvo,nx,1.0e0_realk,w1,nv*bd)
      call dgemm('t','n',nv*bd,nv*no,nx,1.0e0_realk,Bvo(pos1),nx,Bbar1,nx,1.0e0_realk,w1,nv*bd)
      call dgemm('t','n',nv*bd,nv*no,nx,1.0e0_realk,Bvo(pos1),nx,Bbar2,nx,1.0e0_realk,w1,nv*bd)

   case(5)
      ! Calculate B1-transformed integrals for B2 vector (left-transfo)
      call dgemm('t','n',bd*nv,no*nv,nx,1.0e0_realk,Bbar1(bsta),nx,Bov,nx,0.0e0_realk,w1,bd*nv)
      call dgemm('t','n',bd*nv,no*nv,nx,1.0e0_realk,Bbar2(bsta),nx,Bov,nx,1.0e0_realk,w1,bd*nv)
      call dgemm('t','n',bd*nv,no*nv,nx,1.0e0_realk,Bov(bsta),nx,Bbar1,nx,1.0e0_realk,w1,bd*nv)
      call dgemm('t','n',bd*nv,no*nv,nx,1.0e0_realk,Bov(bsta),nx,Bbar2,nx,1.0e0_realk,w1,bd*nv)

   case(6)
      ! Get integral g_iajb = sum_Q B^Q_ia B^Q_jb for ground state multipliers
      !
      ! w1[I,a;j,b] <= Bvo[Q;I,a]^T Bvo[Q;j,b]
      call dgemm('t','n',bd*nv,no*nv,nx,1.0e0_realk,Bov(bsta),nx,Bov,nbx,0.0e0_realk,w1,bd*nv)

   case default
      call lsquit("get_batched_doubles_amplitudes: wrong job input",DECinfo%output)
   end select


   ! calculate 2*coulomb - exchange contribution by default
   do_twocme = .true.
   if (present(twocme)) do_twocme = twocme

   extra = 0.0e0_realk
   factor = 1.0e0_realk
   ! Get doubles amplitudes or excitation vector (in w2)
   ! ---------------------------------------------------
   !
   ! w2[a,I,b,j] <= (2 w1[a,I,b,j] - w1[a,j,b,I])/(eo[I] - ev[a] + eo[j] - ev[b] + (exc))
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

               case(5)
                  extra = 2.0E0_realk*b1(pos1,a)*fov(j,b) - b1(pos1,b)*fov(j,a) &
                     & + 2.0E0_realk*b1(j,b)*fov(pos1,a) - b1(j,a)*fov(pos1,b)
                  ii = i + (a-1)*bd + (j-1)*bd*nv + (b-1)*bd*nv*no 
                  jj = i + (b-1)*bd + (j-1)*bd*nv + (a-1)*bd*nv*no 

               case(6)
                  factor = 2.0e0_realk
                  ii = i + (a-1)*bd + (j-1)*bd*nv + (b-1)*bd*nv*no 
                  jj = i + (b-1)*bd + (j-1)*bd*nv + (a-1)*bd*nv*no 

               end select

               kk = a + (i-1)*nv + (b-1)*nv*bd + (j-1)*nv*bd*nv
               div = eocc(pos1) - evir(a) + eocc(j) - evir(b) + exc


               ! Main doubles vector
               ! -------------------
               if (do_twocme) then
                  w2(kk) = factor*(2.0E0_realk*w1(ii) - w1(jj) + extra)/div
               else
                  ! scale diagonal
                  !if ((i==j).and.(a==b)) then
                  !   w2(kk) = 0.5e0_realk*factor*(w1(ii) + extra)/div
                  !else
                      w2(kk) = factor*(w1(ii) + extra)/div
                  !end if
               end if


               ! Correlation energy (very expensive)
               ! -----------------------------------
               if (job==2) then
                  do p=1,nx
                     pos1 = p + (i+bsta-2)*nx + (a-1)*nx*no
                     pos2 = p + (j-1)*nx + (b-1)*nx*no
                     ec1 = ec1 + (2.0E0_realk*t1(i+bsta-1,a)*t1(j,b) - &
                        & t1(i+bsta-1,b)*t1(j,a))*Bov(pos1)*Bov(pos2)
                     ec2 = ec2 + w2(ii)*Bov(pos1)*Bov(pos2)
                  end do
               end if

            end do
         end do
      end do
   end do

   if (job==2) ecorr = ecorr + ec1 + ec2

end subroutine get_batched_doubles_amplitudes


!> \brief  Calculate J and G contributions to RI-CC2 residual/linear trans. vector
!> \author Pablo Baudin
!> \date   Nov. 2015
!
! For left transformation this routine is called with:
!   interQ = sum_ck b[c,k] Bvo[Q,~c,~k]
!   Boo T1-transformation is reversed
!   yo => Co
!   Cv => xv
!   xv => Cv
!
! Memory requirment for working arrays:
!   w1size = max(nx*no*nv, nx*bdim*no)
!   w2size = nx*no*bdim
subroutine get_J_and_G_contributions(nx,nb,no,nv,yo,Cv,xv,Boo,interQ,Yinter, &
      & vector,x1,w1,w2,lsit)

   implicit none

   !> orbital dimensions
   integer, intent(in) :: nx, nb, no, nv
   !> transformation matrices
   real(realk), intent(in) :: yo(nb,no), Cv(nb,nv), xv(nb,nv)
   !> 3-center MO integrals
   real(realk), intent(in) :: Boo(nx*no*no)
   !> I intermediates (B*x)
   real(realk), intent(in) :: interQ(nx)
   !> Y intermediates
   type(tensor), intent(inout) :: Yinter
   !> residual or linear transformed vector depending on job
   type(tensor), intent(inout) :: vector
   !> Singles amplitudes or trial vector
   real(realk), intent(in) :: x1(no,nv)
   !> working arrays
   real(realk), intent(inout) :: w1(:), w2(:)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   logical :: create_VPQ
   real(realk), pointer :: VPQ(:), Bxa(:)
   integer :: nbat, bsta, ibat, bd, pos, bdim
   integer :: bmax, w1size, w2size
   real(realk) :: factor, free_mem, mem


   ! Get batch size for beta index
   ! -----------------------------
   !
   ! working arrays are already allocated:
   w1size = size(w1)
   w2size = size(w2)
   bmax = min(w1size/(nx*no), w2size/(nx*no), nb)

   ! It is assumed that you can allocate 3*(nx*bdim*nv) + bdim*nb + 2*nx*nx in memory
   call get_currently_available_memory(free_mem)
   factor = 0.7_realk ! in line with what is used in the integral routine
   bdim = 1
   mem = (3*nx*bdim*nv + bdim*nb + 2*nx*nx)*8.0e-9_realk ! in GB

   if (mem >= factor*free_mem) then
      write(DECinfo%output,*) "Available memory: ",factor*free_mem," GB"
      write(DECinfo%output,*) "Required memory : ",mem," GB"
      call lsquit("Not enough memory in get_J_and_G_contributions",DECinfo%output)
   end if
   
   do while (mem < factor*free_mem)
      bdim = bdim + 1
      mem = (3*nx*bdim*nv + bdim*nb + 2*nx*nx)*8.0e-9_realk ! in GB
      if (bdim >= bmax) exit
   end do

   nbat=(nb-1)/bdim + 1 ! number of batches
   bd = bdim ! batch dimension
   bsta = 1  ! starting index in full space

   create_VPQ = .true.  ! on first call we calculate VPQ and get it back
   call mem_alloc(VPQ,nx*nx)
   if (DECinfo%pl>0) print *, "RI-CC2: beta loop bdim, nbat",bdim,nbat


   ! Batch over basis set index beta
   ! -------------------------------
   batch_beta: do ibat=1,nbat

      if (ibat==nbat) bd = nb - bdim*(nbat-1) ! dimension of last batch

      ! w1[Q,i,a] <= Y[Q,a,i] (reordering)
      call array_reorder_3d(1.0e0_realk,Yinter%p%p,nx,nv,no,[1,3,2],0.0e0_realk,w1)
      !
      ! w2[Q,i;beta] <= w1[Q,i;a] Cv[beta;a]^T
      call dgemm('n','t',nx*no,bd,nv,1.0E0_realk,w1,nx*no,Cv(bsta,1),nb,0.0E0_realk,w2,nx*no)
      !
      ! w1[i,beta] <= yo[beta,i] (reordering)  !! here beta is full
      call array_reorder_2d(1.0e0_realk,yo,nb,no,[2,1],0.0e0_realk,w1)
      !
      ! TODO: Maybe DGER should replace DGEMM in next call 
      ! w2[Q;i,beta] <= w2[Q,i,beta] + 2 interQ[Q;1] w1[1;i,beta]
      pos = (bsta-1)*no + 1
      call dgemm('n','n',nx,no*bd,1,2.0E0_realk,interQ,nx,w1(pos),1,1.0E0_realk,w2,nx)
      !
      ! w1[Q,i;c] <= Boo[Q,~i;k] t1[k;c] (right-transfor)
      ! w1[Q,i;c] <= Boo[Q,i;~k] t1[k;c] (left-transfor)
      call dgemm('n','n',nx*no,nv,no,1.0E0_realk,Boo,nx*no,x1,no,0.0E0_realk,w1,nx*no)
      !
      ! w2[Q,i;beta] <= w2[Q,i;beta] - w1[Q,i;c] Cv[beta;c]^T 
      call dgemm('n','t',nx*no,bd,nv,-1.0E0_realk,w1,nx*no,Cv(bsta,1),nb,1.0E0_realk,w2,nx*no)
      !
      ! w1[Q,beta,i] <= w2[Q,i,beta] (reordering)
      call array_reorder_3d(1.0e0_realk,w2,nx,no,bd,[1,3,2],0.0e0_realk,w1)
      !
      ! Get Bxa[Q,beta,~a] (the canonical order is [Q,~a,beta]; allocated inside)
      call get_Bxa_integral(nv,nb,nx,bd,bsta,xv,create_VPQ,VPQ,Bxa,lsit)
      !
      ! vector[a;i] <= vector[a;i] + Bxa[Q,beta;a]^T w1[Q,beta;i]
      call dgemm('t','n',nv,no,nx*bd,1.0E0_realk,Bxa,nx*bd,w1,nx*bd,1.0E0_realk,vector%p%p,nv)

      call mem_dealloc(Bxa)

      bsta = bsta + bd
   end do batch_beta

   call mem_dealloc(VPQ)

end subroutine get_J_and_G_contributions


!> \brief:  Calculate 3-center integral Bxa[Q,beta,~a] batched over beta
!> \author: Pablo Baudin
!> <date:   Mar. 2016
!
! FIXME: not very elegant call to integral code with identity matrix
subroutine get_Bxa_integral(nv,nb,nx,bdim,bsta,xv,create_VPQ,VPQ,Bxa,lsit)

   implicit none

   !> Number of virtual orbitals
   integer, intent(in) :: nv
   !> Number of basis functions
   integer, intent(in) :: nb
   !> Number of auxiliary basis functions
   integer, intent(in) :: nx
   !> batch dimension and first index in full number of basis functions
   integer, intent(in) :: bdim, bsta
   !> transformation matrices for t1-transformed integrals
   real(realk), intent(in) :: xv(nb,nv)
   !> two center integrals 
   logical, intent(inout) :: create_VPQ
   real(realk), intent(inout) :: VPQ(nx*nx)
   !> three center integrals (allocated inside the routine)
   real(realk), pointer, intent(inout) :: Bxa(:)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: lsit

   !> Local variables
   real(realk), pointer :: identity(:,:)
   integer :: myrank, nnodes
   integer :: nbatchx, i, j
   logical :: master, slaves
   character :: intspec(5)


   ! Set MPI related info
   ! --------------------
   myrank = 0
   nnodes = 1
   master = .true.
   slaves = .false. ! is there local slaves
#ifdef VAR_MPI
   myrank = infpar%lg_mynum
   nnodes = infpar%lg_nodtot
   master = (myrank == infpar%master)
   slaves = (nnodes>1)
#endif


   ! Set 3-center integrals specifications
   ! -------------------------------------
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator


   ! Get Bxa[Q,beta,~a] (the canonical order is [Q,~a,beta])
   ! -------------------------------------------------------
   call mem_alloc(identity,nb,bdim)
   do i=1,nb
      do j=1,bdim
         if (i==(bsta+j-1)) then 
            identity(i,j) = 1.0e0_realk
         else
            identity(i,j) = 0.0e0_realk
         end if
      end do
   end do

   call build_CalphaMO2(lsit,.true.,nb,nb,nx,DECinfo%output,.false., &
      & .false.,identity,bdim,xv,nv,myrank,nnodes,Bxa,nbatchx,VPQ, &
      & create_VPQ,intspec,.false.)

   call mem_dealloc(identity)

   create_VPQ = .false.


end subroutine get_Bxa_integral

subroutine ricc2_dbg_check_integrals(nx,nb,no,nv,Boo,Bvo,Bov,Co,xv,yo,Cv,lsit)

   implicit none

   integer, intent(in) :: nx,nb,no,nv
   real(realk), intent(in) :: Boo(nx*no*no), Bvo(nx*nv*no), Bov(nx*no*nv)
   real(realk), intent(in) :: xv(nb,nv), yo(nb,no), Co(nb,no), Cv(nb,nv)
   type(lsitem), intent(inout) :: lsit

   type(array2) :: l1,l2,r1,r2
   type(array4) :: gao, gmo, gri
   real(realk) :: thres
   integer :: p,q,r,s, ipb
   logical :: pb, dbg

   dbg = .false.
   thres = 1.0E-5_realk

   call get_full_eri(lsit,nb,gao)


   ! check integral (o~o|o~o)
   ! ------------------------
   l1 = array2_init([nb,no],Co)
   l2 = array2_init([nb,no],yo)
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,no],yo)

   gri = array4_init([no,no,no,no])
   gmo = array4_init([no,no,no,no])
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   call dgemm('t','n',no*no,no*no,nx,1.0E0_realk,Boo,nx,Boo,nx,0.0E0_realk,gri%val,no*no)

   pb = .false.
   ipb = 0

   do s=1,no
      do r=1,no
         do q=1,no
            do p=1,no
               if (abs(gmo%val(p,q,r,s)-gri%val(p,q,r,s))> thres) then
                  pb = .true.
                  ipb = ipb + 1
               end if
            end do
         end do
      end do
   end do

   if (pb) then
      write(DECinfo%output,'(/,a)') "ricc2 dbg problem in integral check oooo"
      write(DECinfo%output,'(a,2i4)') "Number of wrong elmts", ipb,no*no*no*no
      write(DECinfo%output,'(a,E10.1)') "Threshold used", thres
      if (dbg) then
         write(DECinfo%output,'(/,a)') "print correct matrix"
         call ls_output(gmo%val, 1, no*no, 1, no*no, no*no, no*no, 1, DECinfo%output)
         write(DECinfo%output,'(/,a)') "print wrong (RI) matrix"
         call ls_output(gri%val, 1, no*no, 1, no*no, no*no, no*no, 1, DECinfo%output)
      end if
   else
      write(DECinfo%output,'(/,a)') "ricc2 dbg integrall oooo OK"
   end if

   call array4_free(gmo)
   call array4_free(gri)

   ! check integral (ov|ov)
   ! ------------------------
   l1 = array2_init([nb,no],Co)
   l2 = array2_init([nb,nv],Cv)
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,nv],Cv)

   gri = array4_init([no,nv,no,nv])
   gmo = array4_init([no,nv,no,nv])
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bov,nx,Bov,nx,0.0E0_realk,gri%val,no*nv)

   pb = .false.
   ipb = 0

   do s=1,nv
      do r=1,no
         do q=1,nv
            do p=1,no
               if (abs(gmo%val(p,q,r,s)-gri%val(p,q,r,s))> thres) then
                  pb = .true.
                  ipb = ipb + 1
               end if
            end do
         end do
      end do
   end do

   if (pb) then
      write(DECinfo%output,'(/,a)') "ricc2 dbg problem in integral check ovov"
      write(DECinfo%output,'(a,2i4)') "Number of wrong elmts", ipb,no*nv*no*nv
      write(DECinfo%output,'(a,E10.1)') "Threshold used", thres
      if (dbg) then
         write(DECinfo%output,'(/,a)') "print correct matrix"
         call ls_output(gmo%val, 1, no*nv, 1, no*nv, no*nv, no*nv, 1, DECinfo%output)
         write(DECinfo%output,'(/,a)') "print wrong (RI) matrix"
         call ls_output(gri%val, 1, no*nv, 1, no*nv, no*nv, no*nv, 1, DECinfo%output)
      end if
   else
      write(DECinfo%output,'(/,a)') "ricc2 dbg integrall ovov OK"
   end if

   call array4_free(gmo)
   call array4_free(gri)


   ! check integral (~v~o|~v~o)
   ! ------------------------
   l1 = array2_init([nb,nv],xv)
   l2 = array2_init([nb,no],yo)
   r1 = array2_init([nb,nv],xv)
   r2 = array2_init([nb,no],yo)

   gri = array4_init([nv,no,nv,no])
   gmo = array4_init([nv,no,nv,no])
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bvo,nx,Bvo,nx,0.0E0_realk,gri%val,no*nv)

   pb = .false.
   ipb = 0

   do s=1,no
      do r=1,nv
         do q=1,no
            do p=1,nv
               if (abs(gmo%val(p,q,r,s)-gri%val(p,q,r,s))> thres) then
                  pb = .true.
                  ipb = ipb + 1
               end if
            end do
         end do
      end do
   end do

   if (pb) then
      write(DECinfo%output,'(/,a)') "ricc2 dbg problem in integral check vovo"
      write(DECinfo%output,'(a,2i4)') "Number of wrong elmts", ipb,no*nv*no*nv
      write(DECinfo%output,'(a,E10.1)') "Threshold used", thres
      if (dbg) then
         write(DECinfo%output,'(/,a)') "print correct matrix"
         call ls_output(gmo%val, 1, no*nv, 1, no*nv, no*nv, no*nv, 1, DECinfo%output)
         write(DECinfo%output,'(/,a)') "print wrong (RI) matrix"
         call ls_output(gri%val, 1, no*nv, 1, no*nv, no*nv, no*nv, 1, DECinfo%output)
      end if
   else
      write(DECinfo%output,'(/,a)') "ricc2 dbg integrall vovo OK"
   end if

   call array4_free(gmo)
   call array4_free(gri)

   call array4_free(gao)

end subroutine ricc2_dbg_check_integrals

subroutine ricc2_dbg_check_integrals_left(nx,nb,no,nv,Bbar1,Bbar2,Bov,Co,Cv,xbo,ybv,lsit)

   implicit none

   integer, intent(in) :: nx,nb,no,nv
   real(realk), intent(in) :: Bbar1(nx*no*nv), Bbar2(nx*no*nv), Bov(nx*no*nv)
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)
   real(realk), intent(in) :: xbo(nb,no), ybv(nb,nv)
   type(lsitem), intent(inout) :: lsit

   type(array2) :: l1,l2,r1,r2
   type(array4) :: gao, gmo, gri
   real(realk) :: thres
   integer :: p,q,r,s, ipb
   logical :: pb, dbg

   dbg = .false.
   thres = 1.0E-5_realk

   call get_full_eri(lsit,nb,gao)


   ! check integral bar1
   ! ------------------------
   l1 = array2_init([nb,no],xbo)
   l2 = array2_init([nb,nv],Cv)
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,nv],Cv)

   gri = array4_init([no,nv,no,nv])
   gmo = array4_init([no,nv,no,nv])
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bbar1,nx,Bov,nx,0.0E0_realk,gri%val,no*nv)

   pb = .false.
   ipb = 0

   do s=1,nv
      do r=1,no
         do q=1,nv
            do p=1,no
               if (abs(gmo%val(p,q,r,s)-gri%val(p,q,r,s))> thres) then
                  pb = .true.
                  ipb = ipb + 1
               end if
            end do
         end do
      end do
   end do

   if (pb) then
      write(DECinfo%output,'(/,a)') "ricc2 dbg problem in integral check bar1"
      write(DECinfo%output,'(a,2i4)') "Number of wrong elmts", ipb,no*nv*no*nv
      write(DECinfo%output,'(a,E10.1)') "Threshold used", thres
      if (dbg) then
         write(DECinfo%output,'(/,a)') "print correct matrix"
         call ls_output(gmo%val, 1, no*no, 1, no*no, no*no, no*no, 1, DECinfo%output)
         write(DECinfo%output,'(/,a)') "print wrong (RI) matrix"
         call ls_output(gri%val, 1, no*no, 1, no*no, no*no, no*no, 1, DECinfo%output)
      end if
   else
      write(DECinfo%output,'(/,a)') "ricc2 dbg integrall bar1 OK"
   end if

   call array4_free(gmo)
   call array4_free(gri)

   ! check integral bar2
   ! ------------------------
   l1 = array2_init([nb,no],Co)
   l2 = array2_init([nb,nv],ybv)
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,nv],Cv)

   gri = array4_init([no,nv,no,nv])
   gmo = array4_init([no,nv,no,nv])
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bbar2,nx,Bov,nx,0.0E0_realk,gri%val,no*nv)

   pb = .false.
   ipb = 0

   do s=1,nv
      do r=1,no
         do q=1,nv
            do p=1,no
               if (abs(gmo%val(p,q,r,s)-gri%val(p,q,r,s))> thres) then
                  pb = .true.
                  ipb = ipb + 1
               end if
            end do
         end do
      end do
   end do

   if (pb) then
      write(DECinfo%output,'(/,a)') "ricc2 dbg problem in integral check bar2"
      write(DECinfo%output,'(a,2i4)') "Number of wrong elmts", ipb,no*nv*no*nv
      write(DECinfo%output,'(a,E10.1)') "Threshold used", thres
      if (dbg) then
         write(DECinfo%output,'(/,a)') "print correct matrix"
         call ls_output(gmo%val, 1, no*no, 1, no*no, no*no, no*no, 1, DECinfo%output)
         write(DECinfo%output,'(/,a)') "print wrong (RI) matrix"
         call ls_output(gri%val, 1, no*no, 1, no*no, no*no, no*no, 1, DECinfo%output)
      end if
   else
      write(DECinfo%output,'(/,a)') "ricc2 dbg integrall bar2 OK"
   end if

   call array4_free(gmo)
   call array4_free(gri)

   ! check integral complete
   ! ------------------------
   gri = array4_init([no,nv,no,nv])
   gmo = array4_init([no,nv,no,nv])

   l1 = array2_init([nb,no],xbo)
   l2 = array2_init([nb,nv],Cv)
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,nv],Cv)
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   l1 = array2_init([nb,no],Co)
   l2 = array2_init([nb,nv],ybv)
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,nv],Cv)
   gmo = gmo + get_gmo_simple(gao,l1,l2,r1,r2)

   l1 = array2_init([nb,no],Co)
   l2 = array2_init([nb,nv],Cv)
   r1 = array2_init([nb,no],xbo)
   r2 = array2_init([nb,nv],Cv)
   gmo = gmo + get_gmo_simple(gao,l1,l2,r1,r2)

   l1 = array2_init([nb,no],Co)
   l2 = array2_init([nb,nv],Cv)
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,nv],ybv)
   gmo = gmo + get_gmo_simple(gao,l1,l2,r1,r2)


   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bbar1,nx,Bov,nx,0.0E0_realk,gri%val,no*nv)
   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bbar2,nx,Bov,nx,1.0E0_realk,gri%val,no*nv)
   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bov,nx,Bbar1,nx,1.0E0_realk,gri%val,no*nv)
   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bov,nx,Bbar2,nx,1.0E0_realk,gri%val,no*nv)

   pb = .false.
   ipb = 0

   do s=1,nv
      do r=1,no
         do q=1,nv
            do p=1,no
               if (abs(gmo%val(p,q,r,s)-gri%val(p,q,r,s))> thres) then
                  pb = .true.
                  ipb = ipb + 1
               end if
            end do
         end do
      end do
   end do

   if (pb) then
      write(DECinfo%output,'(/,a)') "ricc2 dbg problem in integral check bar complete"
      write(DECinfo%output,'(a,2i4)') "Number of wrong elmts", ipb,no*nv*no*nv
      write(DECinfo%output,'(a,E10.1)') "Threshold used", thres
      !if (dbg) then
         write(DECinfo%output,'(/,a)') "print correct matrix"
         call ls_output(gmo%val, 1, no*nv, 1, no*nv, no*nv, no*nv, 1, DECinfo%output)
         write(DECinfo%output,'(/,a)') "print wrong (RI) matrix"
         call ls_output(gri%val, 1, no*nv, 1, no*nv, no*nv, no*nv, 1, DECinfo%output)
      !end if
   else
      write(DECinfo%output,'(/,a)') "ricc2 dbg integrall bar complete OK"
   end if

   call array4_free(gmo)
   call array4_free(gri)

end subroutine ricc2_dbg_check_integrals_left


subroutine get_GH_contribution_left_dbg(nb,no,nv,Co,Cv,yo,xv,lsit,w1,b2,sigma)
   implicit none

   integer, intent(in) :: nb,no,nv
   real(realk), intent(inout) :: w1(:), b2(nv*no*nv*no), sigma(nv,no)
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)
   real(realk), intent(in) :: yo(nb,no), xv(nb,nv)
   type(lsitem), intent(inout) :: lsit

   type(array2) :: l1,l2,r1,r2
   type(array4) :: gao, gmo, gri
   real(realk) :: thres
   real(realk), pointer :: sig(:,:)
   integer :: c,i,d,l,a,k, ii
   logical :: pb, dbg

   dbg = .false.
   thres = 1.0E-5_realk

   call get_full_eri(lsit,nb,gao)
   call mem_alloc(sig,nv,no)
   sig = 0.0e0_realk


   ! check integral for G contrib g_ldca [ov | ~vv]
   ! ----------------------------------------------
   l1 = array2_init([nb,no],yo) ! Co
   l2 = array2_init([nb,nv],xv) ! Cv
   r1 = array2_init([nb,nv],xv) ! xv
   r2 = array2_init([nb,nv],Cv)

   gmo = array4_init([no,nv,nv,nv])
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   ! contract integral with b2 and get G term
   do c=1,nv
      do i=1,no
         do d=1,nv
            do l=1,no
               do a=1,nv
                  ! index for b2
                  ii = c + (i-1)*nv + (d-1)*nv*no + (l-1)*nv*no*nv
                  sig(a,i) = sig(a,i) + b2(ii)*gmo%val(l,d,c,a)
               end do
            end do
         end do
      end do
   end do
   call array4_free(gmo)
   write(DEcinfo%output,*) " sigma G term dbg"
   call ls_output(sig, 1, nv, 1, no,nv,no,1, DECinfo%output)
   sigma = sigma + sig
   sig = 0.0e0_realk

   ! check integral for H contrib g_ldik [ov | o~o]
   ! ----------------------------------------------
   l1 = array2_init([nb,no],yo) ! co
   l2 = array2_init([nb,nv],xv) ! cv
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,no],yo) ! yo

   gmo = array4_init([no,nv,no,no])
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   ! contract integral with b2 and get G term
   do a=1,nv
      do k=1,no
         do d=1,nv
            do l=1,no
               do i=1,no
                  ! index for b2
                  ii = a + (k-1)*nv + (d-1)*nv*no + (l-1)*nv*no*nv
                  sig(a,i) = sig(a,i) - b2(ii)*gmo%val(l,d,i,k)
               end do
            end do
         end do
      end do
   end do
   write(DEcinfo%output,*) " sigma H term dbg"
   call ls_output(sig, 1, nv, 1, no,nv,no,1, DECinfo%output)
   sigma = sigma + sig

   call array4_free(gmo)
   call mem_dealloc(sig)
   call array4_free(gao)

end subroutine get_GH_contribution_left_dbg


end module ricc2_module

#ifdef VAR_MPI
!> Purpose: Waking up slaves for get_riccs_transfo routine
!> Author:  Pablo Baudin
!> Date:    Feb. 2016
subroutine slaves_get_riccs_transfo()
   use precision
   use ricc2_module
   use dec_typedef_module
   use tensor_interface_module
   use typedeftype, only: lsitem
   use memory_handling
   use daltoninfo

   use infpar_module
   use lsmpi_Bcast
   use lsmpi_Buffer 
   use lsmpi_Param
   use lsmpi_op

   implicit none

   !> Number of basis functions
   integer :: nb
   !> Number of occupied orbitals
   integer :: no
   !> Number of virtual orbitals
   integer :: nv
   !> Orbital energies
   real(realk), pointer :: eocc(:), evir(:)
   !> the linear transformed vector
   type(tensor) :: sigma1
   !> the singles trial excitation vector
   type(tensor) :: b1
   !> MO coefficients
   real(realk), pointer :: Co(:,:), Cv(:,:)
   !> LS item with information needed for integrals
   type(lsitem) :: lsit
   !> First iteration
   logical :: first

   ! get data from master
   call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
   call ls_mpi_buffer(nb,infpar%master)
   call ls_mpi_buffer(no,infpar%master)
   call ls_mpi_buffer(nv,infpar%master)
   call ls_mpi_buffer(first,infpar%master)

   call mem_alloc(eocc,no)
   call mem_alloc(evir,nv)
   call mem_alloc(co,nb,no)
   call mem_alloc(cv,nb,nv)

   call ls_mpi_buffer(eocc,no,infpar%master)
   call ls_mpi_buffer(evir,nv,infpar%master)
   call ls_mpi_buffer(co,nb,no,infpar%master)
   call ls_mpi_buffer(cv,nb,nv,infpar%master)

   call mpicopy_lsitem(lsit,infpar%lg_comm)
   call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)

   ! initialize b1 and get it from master
   call tensor_ainit(b1,[nv,no])
   call ls_mpibcast(b1%p%p,i8*nv*no,infpar%master,infpar%lg_comm)

   ! initialize sigma1
   call tensor_ainit(sigma1,[nv,no])
   call tensor_zero(sigma1)

   ! call main routine
   call get_riccs_transfo(nb,no,nv,eocc,evir,sigma1,b1,co,cv,lsit,first)

   ! deallocate slave stuff:
   call tensor_free(b1)
   call tensor_free(sigma1)
   call mem_dealloc(eocc)
   call mem_dealloc(evir)
   call mem_dealloc(co)
   call mem_dealloc(cv)
   call ls_free(lsit)

end subroutine slaves_get_riccs_transfo

subroutine slaves_get_ricc2_residual()
   use precision
   use ricc2_module
   use dec_typedef_module
   use tensor_interface_module
   use typedeftype, only: lsitem
   use memory_handling
   use daltoninfo

   use infpar_module
   use lsmpi_Bcast
   use lsmpi_Buffer 
   use lsmpi_Param
   use lsmpi_op

   implicit none

   !> Number of basis functions
   integer :: nb
   !> Number of occupied orbitals
   integer :: no
   !> Number of virtual orbitals
   integer :: nv
   !> Orbital energies
   real(realk), pointer :: eocc(:), evir(:)
   !> singles residual
   type(tensor) :: omega1
   !> the singles amplitudes
   type(tensor) :: t1
   !> MO coefficients
   real(realk), pointer :: Co(:,:), Cv(:,:)
   !> T1-transformed MO coef.
   real(realk), pointer :: xv(:,:), yo(:,:)
   !> LS item with information needed for integrals
   type(lsitem) :: lsit
   !> First iteration
   logical :: first

   ! get data from master
   call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
   call ls_mpi_buffer(nb,infpar%master)
   call ls_mpi_buffer(no,infpar%master)
   call ls_mpi_buffer(nv,infpar%master)
   call ls_mpi_buffer(first,infpar%master)

   call mem_alloc(eocc,no)
   call mem_alloc(evir,nv)
   call mem_alloc(co,nb,no)
   call mem_alloc(cv,nb,nv)
   call mem_alloc(xv,nb,nv)
   call mem_alloc(yo,nb,no)

   call ls_mpi_buffer(eocc,no,infpar%master)
   call ls_mpi_buffer(evir,nv,infpar%master)
   call ls_mpi_buffer(co,nb,no,infpar%master)
   call ls_mpi_buffer(cv,nb,nv,infpar%master)
   call ls_mpi_buffer(xv,nb,nv,infpar%master)
   call ls_mpi_buffer(yo,nb,no,infpar%master)

   call mpicopy_lsitem(lsit,infpar%lg_comm)
   call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)

   ! initialize b1 and get it from master
   call tensor_ainit(t1,[nv,no])
   call ls_mpibcast(t1%p%p,i8*nv*no,infpar%master,infpar%lg_comm)

   ! initialize sigma1
   call tensor_ainit(omega1,[nv,no])
   call tensor_zero(omega1)

   ! call main routine
   call get_ricc2_residual(nb,no,nv,eocc,evir,omega1,t1,co,cv,xv,yo,lsit,first)

   ! deallocate slave stuff:
   call tensor_free(t1)
   call tensor_free(omega1)
   call mem_dealloc(eocc)
   call mem_dealloc(evir)
   call mem_dealloc(co)
   call mem_dealloc(cv)
   call mem_dealloc(xv)
   call mem_dealloc(yo)
   call ls_free(lsit)

end subroutine slaves_get_ricc2_residual
#endif


