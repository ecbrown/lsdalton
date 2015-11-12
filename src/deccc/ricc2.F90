!> @file
!> Get RI-CC2 residual based on J. Chem. Phys., 113, 5154, (2000)
!> \author Pablo Baudin

module ricc2_module

   ! Types
   use precision
   use typedeftype
   use dec_typedef_module
   use tensor_type_def_module

#ifdef VAR_MPI
   use infpar_module
   use lsmpi_type
   use lsmpi_module
#endif

   ! routines
   use ri_util_module
   use memory_handling
   use tensor_interface_module
   use reorder_frontend_module
   use lstiming
   use files

   ! temporary modules
   use matrix_module, only: matrix
   use matrix_operations

   private

   public :: get_ricc2_residual

contains

!> \brief Get RI-CC2 residual based on J. Chem. Phys., 113, 5154, (2000)
!> \author Pablo Baudin
!> \date Nov. 2015
subroutine get_ricc2_residual(ccmodel,nb,no,nv,fock,omega1,t1,xo,xv,yo,yv, &
      & MyLsItem,first,iajb,ecorr_d)

   implicit none

   !> CC model
   integer, intent(in) :: ccmodel
   !> Number of basis functions
   integer, intent(in) :: nb
   !> Number of occupied orbitals
   integer, intent(in) :: no
   !> Number of virtual orbitals
   integer, intent(in) :: nv
   !> the ao-fock-matrix
   real(realk), intent(inout) :: fock(nb*nb)
   !> the singles residual
   type(tensor), intent(inout) :: omega1
   !> the singles amplitudes
   type(tensor), intent(inout) :: t1
   !> transformation matrices for t1-transformed integrals
   real(realk) :: xo(:,:),xv(:,:),yo(:,:),yv(:,:)
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: MyLsItem
   !> First iteration
   logical, intent(in) :: first

   !> integral needed in case of energy required
   type(tensor), intent(in), optional :: iajb
   !> doubles contribution to correlation energy
   real(realk), intent(out), optional :: ecorr_d

   !> Local variables
   !  ---------------
   !
   !> 3-center integral array
   real(realk), pointer :: Bba(:), Boo(:), Bvo(:), Bov(:)
   integer :: nx, nm

   ! MPI stuff
   logical :: master
   integer(kind=ls_mpik) :: myrank, nnodes

   ! T1-Fock matrices
   real(realk), pointer :: foo(:,:)
   real(realk), pointer :: fvv(:,:)
   real(realk), pointer :: fov(:,:)

   ! Other stuff
   type(matrix) :: identity
   type(tensor) :: Yinter
   real(realk), pointer :: interQ(:), GammaQ(:), w1(:), w2(:), t1tmp(:,:)
   integer :: w1size, w2size
   integer :: i,j,a,b,ii,jj
   real(realk) :: div, mem

   ! Timings
   real(realk) :: dtw, ttot
   character(80) :: tlabel


   call time_start_phase(PHASE_INIT,twall=ttot)


   ! Set MPI related info
   ! --------------------
   myrank        = int(0,kind=ls_mpik)
   nnodes        = 1
   master        = .true.
#ifdef VAR_MPI
   myrank        = infpar%lg_mynum
   nnodes        = infpar%lg_nodtot
   master        = (myrank == infpar%master)
#endif


   ! Memory allocation
   ! -----------------
   nx = mylsitem%input%molecule%nbastAUX
   nm = no + nv
   w1size = max(nx*no*no, no*nv*no*nv, nv*no*nx)
   w2size = max(no*no*nx, nv*nv, no*no, nv*no*nv*no, nx*no*nb, nb*no)

   mem = nx*nx + nv*no*nx + 3*no*nv + no*no + nv*nv + nx + nx*no*nb 
   mem = mem + nx*(no*no + 2*nv*no + nb*nv) ! 3-center integrals
   mem = mem + w1size + w2size

   write(DECinfo%output,'(x,a,f12.6,a)') "RICC2 DBG: Min. memory required = ", &
      & mem*8*1.0E-9_realk," GB"
   write(DECinfo%output,'(x,a,f12.6,a)') "RICC2 DBG: Working array memory = ", &
      & (w1size+w2size)*8*1.0E-9_realk," GB"

   call tensor_init(Yinter,[nv,no,nx],3)
   call tensor_zero(Yinter)

   call mem_alloc(GammaQ,nx*no*nb,'RI-CC2: GammaQ')
   call mem_alloc(t1tmp,no,nv,'RI-CC2: t1tmp')
   call mem_alloc(interQ,nx,'RI-CC2: interQ')
   call mem_alloc(fov,no,nv,'RI-CC2: fov')
   call mem_alloc(foo,no,no,'RI-CC2: foo')
   call mem_alloc(fvv,nv,nv,'RI-CC2: fvv')
   call mem_alloc(w1,w1size,'RI-CC2: work array 1')
   call mem_alloc(w2,w2size,'RI-CC2: work array 2')

   interQ = 0.0e0_realk
   t1tmp  = 0.0e0_realk
   GammaQ = 0.0e0_realk
   fov = 0.0e0_realk
   foo = 0.0e0_realk
   fvv = 0.0e0_realk
   w1 = 0.0e0_realk
   w2 = 0.0e0_realk

   ! t1tmp[i,a] <= t1[a,i] (reordering)
   call array_reorder_2d(1.0e0_realk,t1%elm1,nv,no,[2,1],0.0e0_realk,t1tmp)

   write(tlabel,'(a)') "RI-CC2: Initialization"
   call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)



   ! 2) Get three center integrals in MO B^Q_pi 
   ! ------------------------------------------
   call get_ricc2_integrals(nx,nb,nm,no,nv,Boo,Bvo,Bov,Bba,xo,xv,yo,yv,first,mylsitem)

   write(tlabel,'(a)') "RI-CC2: Get 3-center intergrals"
   call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)



   ! 3.1) Get intermediate inter^Q = sum_kc B^Q_kc t_kc
   ! --------------------------------------------------
   ! interQ[Q] <= Bov[Q,k,c] t[k,c]
   call dgemv('n',nx,no*nv,1.0E0_realk,Bov,nx,t1tmp,1,0.0E0_realk,interQ,1)


   ! 3.2) Get t1-transformed MO fock matrix F_ia
   ! -------------------------------------------
   ! F_ia = 2 sum_Q inter^Q B^Q_ia - sum_{Q,jb} B^Q_ja B^Q_ib t_jb
   !
   ! w1[Q,i;j] <=  Bov[Q,i;b] t[j;b]^T
   call dgemm('n','t',nx*no,no,nv,1.0e0_realk,Bov,nx*no,t1tmp,no,0.0e0_realk,w1,nx*no)
   !
   ! w2[i,Q,j] <= w1[Q,i,j] (reordering)
   call array_reorder_3d(1.0e0_realk,w1,nx,no,no,[2,1,3],0.0e0_realk,w2)
   !
   ! fov[i,a] <= w2[i;Q,j] Bov[Q,j;a]
   call dgemm('n','n',no,nv,nx*no,1.0e0_realk,w2,no,Bov,nx*no,0.0e0_realk,fov,no)
   !
   ! fov[i,a] <= 2 Bov[Q;i,a]^T interQ[Q] - fov[i,a]
   call dgemv('t',nx,no*nv,2.0E0_realk,Bov,nx,interQ,1,-1.0E0_realk,fov,1)
   !call print_norm(fov,i8*no*nv,"RICC2 DBG: norm fov",.true.)

   write(tlabel,'(a)') "RI-CC2: MO Fock matrix F_ia"
   call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)




   ! Get T1-transformed integral g_aibj = sum_Q B^Q_ai B^Q_bj
   !
   ! w1[a,i;b,j] <= Bvo[Q;a,i]^T Bvo[Q;b,j]
   call dgemm('t','n',nv*no,nv*no,nx,1.0e0_realk,Bvo,nx,Bvo,nx,0.0e0_realk,w1,nv*no)
   !
   ! foo[i;j] <= xo[alpha;i]^T fock[alpha; beta] yo[beta;j]
   call dgemm('t','n',no,nb,nb,1.0E0_realk,xo,nb,fock,nb,0.0E0_realk,w2,no)
   call dgemm('n','n',no,no,nb,1.0E0_realk,w2,no,yo,nb,0.0E0_realk,Foo,no)
   !
   ! fvv[a;b] <= xv[alpha;a]^T fock[alpha; beta] yv[beta;b]
   call dgemm('t','n',nv,nb,nb,1.0E0_realk,xv,nb,fock,nb,0.0E0_realk,w2,nv)
   call dgemm('n','n',nv,nv,nb,1.0E0_realk,w2,nv,yv,nb,0.0E0_realk,Fvv,nv)
   !
   ! w2 contains symmetrized doubles amplitudes:
   ! w2[a,i,b,j] <= (2 w1[a,i,b,j] - w1[a,j,b,i])/(foo[i,i] - fvv[a,a] + foo[j,j] - fvv[b,b])
   ecorr_d = 0.0E0_realk
   do j=1,no
      do b=1,nv
         do i=1,no
            do a=1,nv
               ii = a + (i-1)*nv + (b-1)*nv*no + (j-1)*nv*no*nv
               jj = a + (j-1)*nv + (b-1)*nv*no + (i-1)*nv*no*nv
               div = foo(i,i) - fvv(a,a) + foo(j,j) - fvv(b,b)
               w2(ii) = (2.0E0_realk*w1(ii) - w1(jj))/div
               ecorr_d = ecorr_d + w2(ii)*iajb%elm4(i,a,j,b)
            end do
         end do
      end do
   end do
   ! copy amplitudes to get energy
   !call print_norm(t2%elm1,i8*nv*no*nv*no,"RI-CC2 DBG: norm t2",.true.)
   write(tlabel,'(a)') "RI-CC2: T1-integrals and amplitudes"
   call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)


   ! 4) Y-intermediates and I contribution to residual
   ! -------------------------------------------------
   !
   ! w1[b,j,P] <= Bov[P,j,b] (reordering)
   call array_reorder_3d(1.0e0_realk,Bov,nx,no,nv,[3,2,1],0.0e0_realk,w1)
   !
   ! Yinter[P;a,i] <= w1[b,j;P]^T w2[a,i;b,j]^T
   call dgemm('t','t',nx,nv*no,nv*no,1.0E0_realk,w1,nv*no,w2,nv*no,0.0E0_realk,Yinter%elm1,nx)
   !
   ! w1[b,j] <= fov[j,b] (reordering)
   call array_reorder_2d(1.0e0_realk,fov,no,nv,[2,1],0.0e0_realk,w1)
   !
   ! Omega1[a,i] = w2[a,i;b,j] w1[b,j]
   call dgemv('n',nv*no,nv*no,1.0E0_realk,w2,nv*no,w1,1,0.0E0_realk,omega1%elm1,1)

   write(tlabel,'(a)') "RI-CC2: Y-intermediates and I part"
   call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)





   ! 5) Get Gamma intermediates and J and G contribution to residual
   ! ----------------------------------------------------------------
   !
   ! w1[Q,i,a] <= Y[Q,a,i] (reordering)
   call array_reorder_3d(1.0e0_realk,Yinter%elm1,nx,nv,no,[1,3,2],0.0e0_realk,w1)
   !
   ! GammaQ[Q,i;beta] <= w1[Q,i;a] yv[beta;a]^T
   call dgemm('n','t',nx*no,nb,nv,1.0E0_realk,w1,nx*no,yv,nb,0.0E0_realk,GammaQ,nx*no)
   !
   ! w2[i,beta] <= yo[beta,i] (reordering)
   call array_reorder_2d(1.0e0_realk,yo,nb,no,[2,1],0.0e0_realk,w2)
   !
   ! (Maybe DGER routine is better for next op)
   ! GammaQ[Q;i,beta] <= GammaQ[Q,i,beta] + 2 interQ[Q;1] w2[1;i,beta]
   call dgemm('n','n',nx,no*nb,1,2.0E0_realk,interQ,nx,w2,1,1.0E0_realk,GammaQ,nx)
   !
   ! w1[Q,i;c] <= Boo[Q,i;k] t1[k;c]
   call dgemm('n','n',nx*no,nv,no,1.0E0_realk,Boo,nx*no,t1tmp,no,0.0E0_realk,w1,nx*no)
   !
   ! GammaQ[Q,i;beta] <= GammaQ[Q,i;beta] - w1[Q,i;c] yv[beta;c]^T 
   call dgemm('n','t',nx*no,nb,nv,-1.0E0_realk,w1,nx*no,yv,nb,1.0E0_realk,GammaQ,nx*no)
   !
   ! w2[Q,beta,i] <= GammaQ[Q,i,beta] (reordering)
   call array_reorder_3d(1.0e0_realk,GammaQ,nx,no,nb,[1,3,2],0.0e0_realk,w2)
   !
   ! Omega1[a;i] <= Omega1[a;i] + Bba[Q,beta;a]^T w2[Q,beta;i]
   call dgemm('t','n',nv,no,nx*nb,1.0E0_realk,Bba,nx*nb,w2,nx*nb,1.0E0_realk,Omega1%elm1,nv)

   write(tlabel,'(a)') "RI-CC2: Gamma-intermediates and JG part"
   call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)


   ! 6) Get full residual (H contribution)
   ! -------------------------------------
   !
   ! w1[a,Q,k] <= Yinter[Q,a,k] (reordering)
   call array_reorder_3d(1.0e0_realk,Yinter%elm1,nx,nv,no,[2,1,3],0.0e0_realk,w1)

   ! Omega1[a;i] <= Omega1[a;i] - w1[a;Q,k] Boo[Q,k;i]
   call dgemm('n','n',nv,no,nx*no,-1.0E0_realk,w1,nv,Boo,nx*no,1.0E0_realk,Omega1%elm1,nv)

   do a=1,nv
      do i=1,no
         omega1%elm2(a,i) = omega1%elm2(a,i) + (fvv(a,a) - foo(i,i))*t1%elm2(a,i)
      end do
   end do

   write(tlabel,'(a)') "RI-CC2: H part (last one)"
   call time_start_phase(PHASE_INIT,dt=dtw,labeldt=tlabel)



   ! Finalization
   ! ------------
   call tensor_free(Yinter)

   call mem_dealloc(GammaQ)
   call mem_dealloc(interQ)
   call mem_dealloc(t1tmp)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(fov)
   call mem_dealloc(foo)
   call mem_dealloc(fvv)

   ! integral stuff
   call mem_dealloc(Bvo)
   call mem_dealloc(Boo)
   call mem_dealloc(Bov)
   call mem_dealloc(Bba)

   write(tlabel,'(a)') "RI-CC2: Total time in residual"
   call time_start_phase(PHASE_WORK,ttot=ttot,labelttot=tlabel)

end subroutine

!> \brief  Wrapper to three center integral routine for ricc2 integrals
!> \author Pablo Baudin
!> \date   Nov. 2015
!
! Get Bpq quantities by transformation of C^P_alpha,beta = VPQ^{-1} (Q|alpha,beta)
! All Bpq quantities are allocated during this routine and needs to be deallocated
! outside.
!
! FIXME: We should calculate C^P_alpha,beta only once and then transform it.
subroutine get_ricc2_integrals(nx,nb,nm,no,nv,Boo,Bvo,Bov,Bba,xo,xv,yo,yv,first,mylsitem)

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
   real(realk), pointer, intent(inout) :: Boo(:), Bvo(:), Bov(:), Bba(:)
   !> transformation matrices for t1-transformed integrals
   real(realk), intent(in) :: xo(:,:),xv(:,:),yo(:,:),yv(:,:)
   !> First iteration
   logical, intent(in) :: first
   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: MyLsItem

   !> Local variables
   !
   real(realk), pointer :: xp(:,:), Bpo(:), VPQ(:)
   integer :: nbatchx
   character :: intspec(5)
   logical :: create_VPQ

   ! MPI stuff
   logical :: master
   integer(kind=ls_mpik) :: myrank, nnodes

   ! Other stuff
   type(matrix) :: identity
   integer :: i,ii,jj

   ! Files
   integer :: funit
   character(25) :: filename


   ! Set MPI related info
   ! --------------------
   myrank = int(0,kind=ls_mpik)
   nnodes = 1
   master = .true.
#ifdef VAR_MPI
   myrank = infpar%lg_mynum
   nnodes = infpar%lg_nodtot
   master = (myrank == infpar%master)
#endif


   ! Get combined t1-transformation matrices
   ! ---------------------------------------
   call mem_alloc(xp,nm,nb,'RI-CC2: xp')
   xp(:,1:no) = xo
   xp(:,1+no:nm) = xv


   ! Set 3-center integrals specifications
   ! -------------------------------------
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator

   create_VPQ = .true.  ! on first call we calculate VPQ and get it back
   call mem_alloc(VPQ,nx*nx)


   ! Get Bpo[Q,~p,~j] and divide it into Bpo[Q,~a,~j] and Bpo[Q,i,~j]
   ! ----------------------------------------------------------------
   call build_CalphaMO2(myLSitem,master,nb,nb,nx,DECinfo%output,.false., &
      & .false.,xp,nm,yo,no,myrank,nnodes,Bpo,nbatchx,VPQ, &
      & create_VPQ,intspec,.false.)
   create_VPQ = .false. ! VPQ has been calculated
   call mem_dealloc(xp)
   call mem_alloc(Boo,nx*no*no,'RI-CC2: Boo')
   call mem_alloc(Bvo,nx*nv*no,'RI-CC2: Bvo')
   do i=1,no
      ii = (i-1)*nx*no
      jj = (i-1)*nx*nm
      Boo(1+ii : ii+nx*no) = Bpo(1+jj : jj+nx*no)

      ii = (i-1)*nx*nv
      jj = nx*no + (i-1)*nx*nm
      Bvo(1+ii : ii+nx*nv) = Bpo(1+jj : jj+nx*nv)
   end do
   call mem_dealloc(Bpo)


   ! Get Bba[Q,beta,~a] (the canonical order is [Q,~a,beta])
   ! -------------------------------------------------------
   call mat_init(identity,nb,nb)
   call mat_identity(identity)
   call build_CalphaMO2(myLSitem,master,nb,nb,nx,DECinfo%output,.false., &
      & .false.,identity%elms,nb,xv,nv,myrank,nnodes,Bba,nbatchx,VPQ, &
      & create_VPQ,intspec,.false.)
   call mat_free(identity)


   ! Get Bov[Q,i,a]
   ! --------------
   ! 
   ! This integral is not T1-transformed, therefore it is calculated in
   ! the first iteration and read from disk afterwards.
   funit = -1
   filename = "ricc2_int.restart"
   if (first) then 
      ! calculate and save to disk Bov
      call build_CalphaMO2(myLSitem,master,nb,nb,nx,DECinfo%output,.false., &
         & .false.,xo,no,yv,nv,myrank,nnodes,Bov,nbatchx,VPQ, &
         & create_VPQ,intspec,.false.)

      call lsopen(funit,filename,'unknown','unformatted')
      write(funit) Bov
      call lsclose(funit,'KEEP')
   else
      ! read integral from disk
      call mem_alloc(Bov,nx*no*nv,'RI-CC2: Bov')
      call lsopen(funit,filename,'unknown','unformatted')
      read(funit) Bov
      call lsclose(funit,'KEEP')
   end if

   call mem_dealloc(VPQ)

end subroutine get_ricc2_integrals


end module ricc2_module
