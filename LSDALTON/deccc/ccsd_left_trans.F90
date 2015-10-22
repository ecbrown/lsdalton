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
                                      &no,nv,nb,&     !number of occ, virt, basis
                                      &MyLsItem)
  
    implicit none

    !INPUT declarations
    !******************
    type(tensor),intent(inout)    :: m1,m2
    type(tensor),intent(inout)    :: t1,t2
    type(tensor),intent(inout)    :: xo,yo,xv,yv
    type(tensor),intent(inout)    :: fo
    integer,intent(in)            :: no,nv,nb
    type(lsitem),intent(inout)    :: MyLsItem

    !OUTPUT
    !******
    type(tensor),intent(inout)    :: rho1,rho2

    !LOCAL INTERMEDIATES
    !*******************

    !Service variables
    integer       :: i,j,a
    integer       :: iprint
    Character     :: INTSPEC(5)
    logical       :: MoTrans, NoSymmetry,SameMol
    logical       :: doscreen
    integer       :: iAO,nAObatches
    integer       :: AOGammaStart,AOGammaEnd,AOAlphaStart,AOAlphaEnd

    ! Set integral info
    ! *****************
    INTSPEC(1)               = 'R' !R = Regular Basis set on the 1th center
    INTSPEC(2)               = 'R' !R = Regular Basis set on the 2th center
    INTSPEC(3)               = 'R' !R = Regular Basis set on the 3th center
    INTSPEC(4)               = 'R' !R = Regular Basis set on the 4th center
    INTSPEC(5)               = 'C' !C = Coulomb operator
    if(DECinfo%useIchor)then
       iprint = 0           !print level for Ichor Integral code
       MoTrans = .FALSE.    !Do not transform to MO basis! 
       NoSymmetry = .FALSE. !Use Permutational Symmetry! 
       SameMol = .TRUE.     !Same molecule on all centers of the 4 center 2 electron integral
       !Determine the full number of AO batches - not to be confused with the batches of AOs
       !Required by the MAIN_ICHORERI_DRIVER unless all four dimensions are batched 
       iAO = 1
       call determine_Ichor_nAObatches(mylsitem%setting,iAO,'R',nAObatches,DECinfo%output)
    else
       doscreen = MyLsItem%setting%scheme%cs_screen.OR.MyLsItem%setting%scheme%ps_screen
    endif

  end subroutine get_ccsd_multipliers_parallel

end module ccsd_left_trans
