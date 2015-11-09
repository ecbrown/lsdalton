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

   private

   public :: get_ricc2_residual

contains

subroutine get_ricc2_residual(ccmodel,nb,no,nv,omega2,t2,ppfock,qqfock,pqfock,qpfock, &
      & fock,t1fock,omega1,xo,xv,yo,yv,MyLsItem,iter,govov,local)

   implicit none

   !> CC model
   integer,intent(in) :: ccmodel
   !> Number of basis functions
   integer,intent(in) :: nb
   !> Number of occupied orbitals
   integer,intent(in) :: no
   !> Number of virtual orbitals
   integer,intent(in) :: nv

   !> full doubles residual
   type(tensor),intent(inout) :: omega2
   !> the current guess doubles amplitudes
   type(tensor),intent(inout) :: t2
   !> on output this contains the occupied-occupied block of the t1-fock matrix
   real(realk),intent(inout) :: ppfock(no*no)
   !> on output this contains the virtual-virtual block of the t1-fock matrix
   real(realk),intent(inout) :: qqfock(nv*nv)
   !> on output this contains the occupied-virtual block of the t1-fock matrix
   real(realk),intent(inout) :: pqfock(no*nv)
   !> on output this contains the virtual-occupied block of the t1-fock matrix
   real(realk),intent(inout) :: qpfock(nv*no)
   !> the ao-fock-matrix
   real(realk),intent(inout) :: fock(nb*nb),t1fock(nb*nb)
   !> the singles residual
   real(realk),intent(inout) :: omega1(no*nv)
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
   real(realk), pointer :: VPQ(:,:), Bint_oo(:), Bint_vo(:)
   integer :: nbatchx, nx
   character :: intspec(5)
   logical :: create_VPQ

   ! MPI stuff
   logical :: master
   integer(kind=ls_mpik) :: myrank, nnodes

   print *, "RICC2 DBG: jusqu'ici tout va bien 1"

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

   ! 1) Get t1-transformed transformation matrices
   ! ---------------------------------------------

   ! 2) Get three center integrals in MO B^Q_pi 
   ! ------------------------------------------
   create_VPQ = .true.
   call mem_alloc(VPQ,nx,nx,'RI-CC2:VPQ')
   call build_CalphaMO2(myLSitem,master,nb,nb,nx,DECinfo%output,.true., &
     & .false.,xo,no,yo,no,myrank,nnodes,Bint_oo,nbatchx,VPQ, &
     & create_VPQ,intspec,.false.)
   print *, "RICC2 DBG: jusqu'ici tout va bien 2"

   create_VPQ = .false.
   call build_CalphaMO2(myLSitem,master,nb,nb,nx,DECinfo%output,.true., &
     & .false.,xv,nv,yo,no,myrank,nnodes,Bint_vo,nbatchx,VPQ, &
     & create_VPQ,intspec,.false.)


   ! 3.1) Get intermediate inter^Q = sum_kc B^Q_kc t_kc
   ! --------------------------------------------------

   ! 3.2) Get t1-transformed MO fock matrix F_ia
   ! -------------------------------------------

   ! 4) Y-intermediates and I contribution to residual
   ! -------------------------------------------------

   ! 5) Get Lambda intermediates and J and G contribution to residual
   ! ----------------------------------------------------------------

   ! 6) Get full residual
   ! --------------------

   call mem_dealloc(VPQ)
   call lsquit('RI-CC2 residual not completely in yet',DECinfo%output)


end subroutine

end module ricc2_module
