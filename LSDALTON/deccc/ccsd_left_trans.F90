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
                                      &(rho1,rho2,&   !residuals 
                                      &t1,t2,m1,m2,&  !amps and mults
                                      &fo,&
                                      &xo,yo,xv,yv,&  !transform matricies
                                      &no,nv,nb)     !number of occ, virt, basis
                                      
  
    implicit none

    !INPUT declarations
    !******************
    type(tensor),intent(inout)    :: m1,m2
    type(tensor),intent(inout)    :: t1,t2
    type(tensor),intent(inout)    :: xo,yo,xv,yv
    type(tensor),intent(inout)    :: fo
    integer,intent(in)            :: no,nv,nb

    !OUTPUT
    !******
    type(tensor),intent(inout)    :: rho1,rho2

    !LOCAL INTERMEDIATES
    !*******************

    !Service variables
    integer           :: i,j,a

  end subroutine get_ccsd_multipliers_parallel

end module ccsd_left_trans
