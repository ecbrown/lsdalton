!> \brief ID of perturbations, for the time being they should be the same
!>        as those in external/openrsp/src/ao_dens/rsp_pert_table.F90
!> \author Bin Gao
!> \date 2015-02-20
module ls_openrsp_perturbations

    use precision, only: INTK

    implicit none

    integer(kind=INTK), public, parameter :: OPENRSP_GEO_PERT = 1_INTK
    integer(kind=INTK), public, parameter :: OPENRSP_EL_PERT = 2_INTK
    integer(kind=INTK), public, parameter :: OPENRSP_ELGR_PERT = 3_INTK
    integer(kind=INTK), public, parameter :: OPENRSP_MAG0_PERT = 4_INTK
    integer(kind=INTK), public, parameter :: OPENRSP_MAG_PERT = 5_INTK

end module ls_openrsp_perturbations
