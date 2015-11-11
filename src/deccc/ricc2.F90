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

   ! temporary modules
   use matrix_module, only: matrix
   use matrix_operations
   !use lsdalton_matrix_backend

   private

   public :: get_ricc2_residual

contains

subroutine get_ricc2_residual(ccmodel,nb,no,nv,fock,t1fock,omega1,t1,t2, &
      & xo,xv,yo,yv,MyLsItem,iter,govov,local)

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
   real(realk), intent(inout) :: fock(nb*nb),t1fock(nb*nb)
   !> the singles residual
   type(tensor), intent(inout) :: omega1
   !> the doubles amplitudes (for the energy only)
   type(tensor), intent(inout) :: t2
   !> the singles amplitudes
   type(tensor), intent(inout) :: t1
   !> transformation matrices for t1-transformed integrals
   real(realk) :: xo(:),xv(:),yo(:),yv(:)

   !> LS item with information needed for integrals
   type(lsitem), intent(inout) :: MyLsItem

   !govov is passed from the dec ccsd driver and is returned,
   !only it is used in another shape here in the subroutine
   !real(realk), dimension(nvirt*nocc*nvirt*nocc) :: govov
   ! for the master iter is the iteration, mdimg = 0
   ! for the slaves iter contains maximum allowed dim alpha
   ! and mdimg maximum allowed dim gamma
   integer,intent(in) :: iter
   !real(realk),intent(inout) :: govov(nv*no*nv*no)
   type(tensor),intent(inout) :: govov
   !> Are large tensor kept locally or distributed?
   logical, intent(in) :: local

   !> Local variables
   !  ---------------

   !> Integral stuff
   type(tensor) :: VPQ
   real(realk), pointer :: Bint_ba(:), Bint_oo(:), Bint_vo(:), Bint_ov(:), t1tmp(:,:)
   integer :: nbatchx, nx
   character :: intspec(5)
   logical :: create_VPQ

   ! MPI stuff
   logical :: master
   integer(kind=ls_mpik) :: myrank, nnodes

   ! T1-Fock matrices
   real(realk), pointer :: foo(:,:)
   real(realk), pointer :: fvv(:,:)
   real(realk), pointer :: fov(:,:)
   real(realk), pointer :: fvo(:,:)

   ! Other stuff
   type(matrix) :: identity
   type(tensor) :: Yinter
   real(realk), pointer :: interQ(:), GammaQ(:), w1(:), w2(:)
   integer :: w1size, w2size
   integer :: i,j,a,b,ii,jj
   real(realk) :: div

   print *, "RICC2 DBG: Enter routine"

   ! Set MPI related info
   ! --------------------
   myrank        = int(0,kind=ls_mpik)
   nnodes        = 1
   master        = .true.
#ifdef VAR_MPI
   myrank        = infpar%lg_mynum
   nnodes        = infpar%lg_nodtot
   master        = (mynum == infpar%master)
#endif

   ! Set 3-center integrals specifications
   ! -------------------------------------
   intspec(1) = 'D' !Auxuliary DF AO basis function on center 1 (2 empty)
   intspec(2) = 'R' !Regular AO basis function on center 3
   intspec(3) = 'R' !Regular AO basis function on center 4
   intspec(4) = 'C' !Coulomb Operator
   intspec(5) = 'C' !Coulomb Operator
   nx = mylsitem%input%molecule%nbastAUX

   ! Allocation
   ! ----------
   call tensor_init(VPQ,[nx,nx],2)
   call tensor_zero(VPQ)
   call tensor_init(Yinter,[nv,no,nx],3)
   call tensor_zero(Yinter)
   call mem_alloc(t1tmp,no,nv,'RI-CC2: t1tmp')
   call mem_alloc(fov,no,nv,'RI-CC2: fov')
   call mem_alloc(fvo,nv,no,'RI-CC2: fvo')
   call mem_alloc(foo,no,no,'RI-CC2: foo')
   call mem_alloc(fvv,nv,nv,'RI-CC2: fvv')
   call mem_alloc(interQ,nx,'RI-CC2: interQ')
   call mem_alloc(GammaQ,nx*no*nb,'RI-CC2: GammaQ')
   w1size = max(nx*no*no, no*nv*no*nv, nv*no*nx)
   call mem_alloc(w1,w1size,'RI-CC2: work array 1')
   w2size = max(no*no*nx, nv*nv, no*no, nv*no*nv*no, nx*no*nb, nb*no)
   call mem_alloc(w2,w2size,'RI-CC2: work array 2')
   interQ = 0.0e0_realk
   GammaQ = 0.0e0_realk
   w1 = 0.0e0_realk
   w2 = 0.0e0_realk
   fov = 0.0e0_realk
   fvo = 0.0e0_realk
   foo = 0.0e0_realk
   fvv = 0.0e0_realk

   ! t1tmp[i,a] <= t1[a,i] (reordering)
   call array_reorder_2d(1.0e0_realk,t1%elm1,nv,no,[2,1],0.0e0_realk,t1tmp)




   ! 1) Get t1-transformed transformation matrices
   ! ---------------------------------------------


   print *, "RICC2 DBG: Get three center integrals"
   ! 2) Get three center integrals in MO B^Q_pi 
   ! ------------------------------------------
   ! FIXME: the B^Q_{alpha, beta} should be calculated only once
   create_VPQ = .true.
   call build_CalphaMO2(myLSitem,master,nb,nb,nx,DECinfo%output,.true., &
     & .false.,xo,no,yo,no,myrank,nnodes,Bint_oo,nbatchx,VPQ%elm1, &
     & create_VPQ,intspec,.false.)
     
   create_VPQ = .false.
   call build_CalphaMO2(myLSitem,master,nb,nb,nx,DECinfo%output,.true., &
     & .false.,xv,nv,yo,no,myrank,nnodes,Bint_vo,nbatchx,VPQ%elm1, &
     & create_VPQ,intspec,.false.)
     
   call build_CalphaMO2(myLSitem,master,nb,nb,nx,DECinfo%output,.true., &
     & .false.,xo,no,yv,nv,myrank,nnodes,Bint_ov,nbatchx,VPQ%elm1, &
     & create_VPQ,intspec,.false.)



   print *, "RICC2 DBG: Get interQ"
   ! 3.1) Get intermediate inter^Q = sum_kc B^Q_kc t_kc
   ! --------------------------------------------------
   ! interQ[Q] <= B[Q,k,c] t[k,c]
   call dgemv('n',nx,no*nv,1.0E0_realk,Bint_ov,nx,t1tmp,1,0.0E0_realk,interQ,1)


   print *, "RICC2 DBG: Get fov"
   ! 3.2) Get t1-transformed MO fock matrix F_ia
   ! -------------------------------------------
   ! F_ia = 2 sum_Q inter^Q B^Q_ia - sum_{Q,jb} B^Q_ja B^Q_ib t_jb
   !
   ! w1[Q,i;j] <=  B[Q,i;b] t[j;b]^T
   call dgemm('n','t',nx*no,no,nv,1.0e0_realk,Bint_ov,nx*no,t1tmp,no,0.0e0_realk,w1,nx*no)
   !
   ! w2[i,Q,j] <= w1[Q,i,j] (reordering)
   call array_reorder_3d(1.0e0_realk,w1,nx,no,no,[2,1,3],0.0e0_realk,w2)
   !
   ! fov[i,a] <= w2[i;Q,j] B[Q,j;a]
   call dgemm('n','n',no,nv,nx*no,1.0e0_realk,w2,no,Bint_ov,nx*no,0.0e0_realk,fov,no)
   !
   ! fov[i,a] <= 2 B[Q;i,a]^T interQ[Q] - fov[i,a]
   call dgemv('t',nx,no*nv,2.0E0_realk,Bint_ov,nx,interQ,1,-1.0E0_realk,fov,1)
   call print_norm(fov,i8*no*nv,"RI-CC2 DBG: norm fov",.true.)





   print *, "RICC2 DBG: Get t2 amplitudes"
   ! Get T1-transformed integral g_aibj = sum_Q B^Q_ai B^Q_bj
   !
   ! w1[a,i;b,j] <= B[Q;a,i]^T B[Q;b,j]
   call dgemm('t','n',nv*no,nv*no,nx,1.0e0_realk,Bint_vo,nx,Bint_vo,nx,0.0e0_realk,w1,nv*no)
   !
   ! foo[i;j] <= xo[alpha;i]^T fock[alpha; beta] yo[beta;j]
   call dgemm('t','n',no,nb,nb,1.0E0_realk,xo,nb,fock,nb,0.0E0_realk,w2,no)
   call dgemm('n','n',no,no,nb,1.0E0_realk,w2,no,yo,nb,0.0E0_realk,Foo,no)
   !
   ! fvv[a;b] <= xv[alpha;a]^T fock[alpha; beta] yv[beta;b]
   call dgemm('t','n',nv,nb,nb,1.0E0_realk,xv,nb,fock,nb,0.0E0_realk,w2,nv)
   call dgemm('n','n',nv,nv,nb,1.0E0_realk,w2,nv,yv,nb,0.0E0_realk,Fvv,nv)
   !
   ! t2 contains symmetrized doubles amplitudes:
   ! w2[a,i,b,j] <= (2 w1[a,i,b,j] - w1[a,j,b,i])/(foo[i,i] - fvv[a,a] + foo[j,j] - fvv[b,b])
   do j=1,no
      do b=1,nv
         do i=1,no
            do a=1,nv
               ii = a + (i-1)*nv + (b-1)*nv*no + (j-1)*nv*no*nv
               jj = a + (j-1)*nv + (b-1)*nv*no + (i-1)*nv*no*nv
               div = foo(i,i) - fvv(a,a) + foo(j,j) - fvv(b,b)
               w2(ii) = (2.0E0_realk*w1(ii) - w1(jj))/div
               t2%elm4(a,b,i,j) = w1(ii)/div
            end do
         end do
      end do
   end do
   ! copy amplitudes to get energy
   call print_norm(t2%elm1,i8*nv*no*nv*no,"RI-CC2 DBG: norm t2",.true.)

   ! 4) Y-intermediates and I contribution to residual
   ! -------------------------------------------------
   !
   ! w1[b,j,P] <= B[P,j,b] (reordering)
   call array_reorder_3d(1.0e0_realk,Bint_ov,nx,no,nv,[3,2,1],0.0e0_realk,w1)
   !
   ! Yinter[P;a,i] <= w1[b,j;P]^T w2[a,i;b,j]^T
   call dgemm('t','t',nx,nv*no,nv*no,1.0E0_realk,w1,nv*no,w2,nv*no,0.0E0_realk,Yinter%elm1,nx)

   print *, "RICC2 DBG: Get I part of residual"
   !
   ! w1[b,j] <= fov[j,b] (reordering)
   call array_reorder_2d(1.0e0_realk,fov,no,nv,[2,1],0.0e0_realk,w1)
   !
   ! Omega1[a,i] = w2[a,i;b,j] w1[b,j]
   call dgemv('n',nv*no,nv*no,1.0E0_realk,w2,nv*no,w1,1,0.0E0_realk,omega1%elm1,1)





   print *, "RICC2 DBG: Get J-G part of residual"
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
   ! w1[Q,i;c] <= B[Q,i;k] t1[k;c]
   call dgemm('n','n',nx*no,nv,no,1.0E0_realk,Bint_oo,nx*no,t1tmp,no,0.0E0_realk,w1,nx*no)
   !
   ! GammaQ[Q,i;beta] <= GammaQ[Q,i;beta] - w1[Q,i;c] yv[beta;c]^T 
   call dgemm('n','t',nx*no,nb,nv,-1.0E0_realk,w1,nx*no,yv,nb,1.0E0_realk,GammaQ,nx*no)
   !
   !
   ! FIXME: (This call should be replaced with a proper routine by TK)
   ! Get w1[Q,beta,a] <= B[Q,a,beta]
   call mat_init(identity,nb,nb)
   call mat_identity(identity)
   call build_CalphaMO2(myLSitem,master,nb,nb,nx,DECinfo%output,.true., &
     & .false.,identity%elms,nb,xv,nv,myrank,nnodes,Bint_ba,nbatchx,VPQ%elm1, &
     & create_VPQ,intspec,.false.)
   call mat_free(identity)
   !
   ! w2[Q,beta,i] <= GammaQ[Q,i,beta] (reordering)
   call array_reorder_3d(1.0e0_realk,GammaQ,nx,no,nb,[1,3,2],0.0e0_realk,w2)
   !
   ! Omega1[a;i] <= Omega1[a;i] + Bint_ba[Q,beta;a]^T w2[Q,beta;i]
   call dgemm('t','n',nv,no,nx*nb,1.0E0_realk,Bint_ba,nx*nb,w2,nx*nb,1.0E0_realk,Omega1%elm1,nv)
   call mem_dealloc(Bint_ba)



   ! 6) Get full residual (H contribution)
   ! -------------------------------------
   !
   ! w1[a,Q,k] <= Yinter[Q,a,k] (reordering)
   call array_reorder_3d(1.0e0_realk,Yinter%elm1,nx,nv,no,[2,1,3],0.0e0_realk,w1)

   ! Omega1[a;i] <= Omega1[a;i] - w1[a;Q,k] B[Q,k;i]
   call dgemm('n','n',nv,no,nx*no,-1.0E0_realk,w1,nv,Bint_oo,nx*no,1.0E0_realk,Omega1%elm1,nv)


   do a=1,nv
      do i=1,no
         omega1%elm2(a,i) = omega1%elm2(a,i) + (fvv(a,a) - foo(i,i))*t1%elm2(a,i)
      end do
   end do

   if (iter >= 25) call lsquit('RI-CC2 residual not completely in yet',DECinfo%output)


   ! print norm of integrals :
   call print_norm(govov%elm1,i8*nv*no*nv*no,"RI-CC2 DBG: govov from solver",.true.)
   !
   ! w1[i,a,j,b] = B[Q;i,a] * B [Q;j,b]
   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bint_ov,nx,Bint_ov,nx,0.0E0_realk,w1,no*nv)
   call print_norm(w1,i8*nv*no*nv*no,"RI-CC2 DBG: govov from RI",.true.)


   ! Finalization
   ! ------------
   call tensor_free(VPQ)
   call tensor_free(Yinter)
   call mem_dealloc(GammaQ)
   call mem_dealloc(interQ)
   call mem_dealloc(t1tmp)
   call mem_dealloc(w1)
   call mem_dealloc(w2)
   call mem_dealloc(fov)
   call mem_dealloc(fvo)
   call mem_dealloc(foo)
   call mem_dealloc(fvv)

   ! integral stuff
   call mem_dealloc(Bint_ov)
   call mem_dealloc(Bint_oo)
   call mem_dealloc(Bint_vo)

end subroutine

end module ricc2_module
