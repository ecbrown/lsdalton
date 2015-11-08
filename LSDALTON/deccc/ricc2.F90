!> @file
!> Get RI-CC2 residual based on J. Chem. Phys., 113, 5154, (2000)
!> \author Pablo Baudin

module ricc2_module

   use precision
   use dec_typedef_module
   use typedeftype
   use tensor_type_def_module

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
   !> contains the transformation matrices for t1-transformed integrals
   real(realk),pointer :: xo(:),xv(:),yo(:),yv(:)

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

   call lsquit('RI-CC2 residual not implemented yet',DECinfo%output)

end subroutine

end module ricc2_module
