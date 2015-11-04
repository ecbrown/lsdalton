!> \brief ID of perturbations, for the time being they should be the same
!>        as those in external/openrsp/src/ao_dens/rsp_pert_table.F90
!> \author Bin Gao
!> \date 2015-02-20
module ls_openrsp_perturbations

    use precision, only: INTK

    implicit none

    integer(kind=INTK), public, parameter :: OPENRSP_NUM_PERT = 5_INTK

    ! geometric derivatives
    integer(kind=INTK), public, parameter :: OPENRSP_GEO_PERT = 1_INTK
    ! electric dipole perturbations
    integer(kind=INTK), public, parameter :: OPENRSP_EL_PERT = 2_INTK
    ! electric dipole gradient perturbations
    integer(kind=INTK), public, parameter :: OPENRSP_ELGR_PERT = 3_INTK
    ! magnetic derivatives without LAOs
    integer(kind=INTK), public, parameter :: OPENRSP_MAG0_PERT = 4_INTK
    ! magnetic derivatives with LAOs
    integer(kind=INTK), public, parameter :: OPENRSP_MAG_PERT = 5_INTK

    ! labels of all perturbations
    integer(kind=INTK), public, parameter ::                         &
        OPENRSP_PERT_LABELS(OPENRSP_NUM_PERT) = (/OPENRSP_GEO_PERT,  &
                                                  OPENRSP_EL_PERT,   &
                                                  OPENRSP_ELGR_PERT, &
                                                  OPENRSP_MAG0_PERT, &
                                                  OPENRSP_MAG_PERT/)
    ! allowed maximal orders of all perturbations
    integer(kind=INTK), public, parameter ::                  & 
        OPENRSP_PERT_MAX_ORDERS(OPENRSP_NUM_PERT) = (/3_INTK, &
                                                      1_INTK, &
                                                      1_INTK, &
                                                      2_INTK, &
                                                      2_INTK/)

    public :: ls_openrsp_get_pert_concatenation
    public :: ls_openrsp_get_pert_orders

    contains

    subroutine ls_openrsp_get_pert_concatenation(pert_label,     &
                                                 first_cat_comp, &
                                                 num_cat_comps,  &
                                                 num_sub_tuples, &
                                                 len_sub_tuples, &
                                                 len_ctx,        &
                                                 user_ctx,       &
                                                 rank_sub_comps)
        integer(kind=INTK), intent(in) :: pert_label
        integer(kind=INTK), intent(in) :: first_cat_comp
        integer(kind=INTK), intent(in) :: num_cat_comps
        integer(kind=INTK), intent(in) :: num_sub_tuples
        integer(kind=INTK), intent(in) :: len_sub_tuples(num_sub_tuples)
        integer(kind=INTK), intent(in) :: len_ctx
        character(len=1), intent(in) :: user_ctx(len_ctx)
        integer(kind=INTK), intent(out) :: rank_sub_comps(num_cat_comps*num_sub_tuples)
        return
    end subroutine ls_openrsp_get_pert_concatenation

    ! gets the orders of geometric derivatives, electric dipole perturbations
    ! electric dipole gradient perturbations, magnetic derivatives without LAOs
    ! and magnetic derivatives with LAOs
    subroutine ls_openrsp_get_pert_orders(num_pert,    &
                                          pert_labels, &
                                          pert_orders, &
                                          order_geo,   &
                                          order_el,    &
                                          order_elgr,  &
                                          order_mag0,  &
                                          order_mag,   &
                                          lupri)
        integer(kind=INTK), intent(in) :: num_pert
        integer(kind=INTK), intent(in) :: pert_labels(num_pert)
        integer(kind=INTK), intent(in) :: pert_orders(num_pert)
        integer(kind=INTK), intent(out) :: order_geo
        integer(kind=INTK), intent(out) :: order_el
        integer(kind=INTK), intent(out) :: order_elgr
        integer(kind=INTK), intent(out) :: order_mag0
        integer(kind=INTK), intent(out) :: order_mag
        integer(kind=INTK), intent(in) :: lupri
        integer(kind=INTK) ilab
        order_geo = 0
        order_el = 0
        order_elgr = 0
        order_mag0 = 0
        order_mag = 0
        do ilab = 1, num_pert
            select case (pert_labels(ilab))
            case (OPENRSP_GEO_PERT)
                order_geo = order_geo+pert_orders(ilab)
            case (OPENRSP_EL_PERT)
                order_el = order_el+pert_orders(ilab)
            case (OPENRSP_ELGR_PERT)
                order_elgr = order_elgr+pert_orders(ilab)
            case (OPENRSP_MAG0_PERT)
                order_mag0 = order_mag0+pert_orders(ilab)
            case (OPENRSP_MAG_PERT)
                order_mag = order_mag+pert_orders(ilab)
            case default
                write(lupri,100) ilab, pert_labels(ilab)
                call lsquit('ls_openrsp_get_pert_orders>> unknown perturbations', &
                            lupri)
            end select
        end do
        return
100     format("ls_openrsp_get_pert_orders>> ",2I8)
    end subroutine ls_openrsp_get_pert_orders

end module ls_openrsp_perturbations
