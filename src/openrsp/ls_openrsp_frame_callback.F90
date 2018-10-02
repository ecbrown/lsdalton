!
! Module to communicate in the communication between OpenRSP and FraME, through LSDalton.
! Built up in very much the same way as the ls_openrsp_callback module by Bin Gao and Magnus Ringholm.
! Most of the routines in this module have used routines from their module as templates.
! Karen Dundas 3-18

module ls_openrsp_frame_callback

    use, intrinsic :: iso_c_binding
    use precision, only: INTK, realk
    use ls_openrsp_callback, only: openrsp_nucham_cfg_t, &
                                   openrsp_integral_cfg_t

    use ls_openrsp_perturbations
    use qcmatrix_f, only: QcMat,                  &
                          QcMatCreate_f,          &
                          QcMatDuplicate_f,       &
                          QcMatZeroEntries_f,     &
                          QcMatDestroy_f,         &
                          QcMatAXPY_f,            &
                          QcMatGetMatProdTrace_f, &
                          COPY_PATTERN_ONLY,      &
                          COPY_PATTERN_AND_VALUE, &
                          QcMatGetTrace_f,        &
                          QcMatScale_f

    use ls_qcmatrix_wrapper, only: NUM_COMPONENTS

    use frame_api, only: frame_pert_one_exp, &
                         frame_pert_one_mat, &
                         frame_pert_two_exp, &
                         frame_pert_two_mat, &
                         frame_pert_zero_exp


    integer(kind=INTK), private :: ls_pert_orders(OPENRSP_NUM_PERT)

    public :: ls_openrsp_frame_zero_exp
    public :: ls_openrsp_frame_one_mat
    public :: ls_openrsp_frame_one_exp
    public :: ls_openrsp_frame_two_mat
    public :: ls_openrsp_frame_two_exp

    contains

    ! Template: ls_openrsp_get_nuc_contrib
    ! Connection with FraME to find zero-order contributions to the perturbed PE-energy
    ! Output: val_exp
    ! Karen Dundas
    subroutine ls_openrsp_frame_zero_exp(nuc_num_pert, nuc_pert_labels, nuc_pert_orders, &
                                         user_ctx, size_pert, val_exp)

        integer(kind=INTK), intent(in)  :: nuc_num_pert
        integer(kind=QcPertInt), intent(in)  :: nuc_pert_labels(nuc_num_pert)
        integer(kind=INTK), intent(in)  :: nuc_pert_orders(nuc_num_pert)
        type(C_PTR), intent(in)    :: user_ctx
        integer(kind=INTK), intent(in)  :: size_pert
        real(kind=realk), intent(inout) :: val_exp(size_pert*2)! Only *2 QcMatrix opens for complex
                                                                  ! values
        ! configuration of nuclear Hamiltonian
        type(openrsp_nucham_cfg_t), pointer :: ls_nucham_cfg
        ! temporary results from LSDALTON
        real(kind=realk), allocatable   :: tmp_val(:)
        integer(kind=4)                 :: ierr
        ! array containing info about perturbations to be sent to Frame
        integer, allocatable            :: pert_info(:)
        integer                         :: i

        ! gets configuration of nuclear Hamiltonian
        call c_f_pointer(user_ctx, ls_nucham_cfg)
        select case (nuc_num_pert)
        ! calculates the nuclear repulsion energy contribution
        case (0)

             STOP 'h0 unpert is not an option'

        case default

            !gets orders of all LSDalton's defined perturbations from given perturbations
            call ls_openrsp_get_pert_orders(nuc_num_pert, nuc_pert_labels, nuc_pert_orders, &
                                           ls_pert_orders, ls_nucham_cfg%lupri)

            if (ls_pert_orders(OPENRSP_MAG0_PERT)/=0 .or. &
               ls_pert_orders(OPENRSP_MAG_PERT)/=0) then
               STOP 'Perturbation not implemented'
            else if (ls_pert_orders(OPENRSP_EL_PERT) > 1) then
               STOP '2nd order el not implemented for FraME'
            else
                call get_pert_info(nuc_num_pert, pert_info, nuc_pert_labels, nuc_pert_orders, &
                                   ls_pert_orders)


                allocate(tmp_val(size_pert))
                tmp_val = 0.0d0

                call frame_pert_zero_exp(pert_info, tmp_val)

                do i = 1, size_pert
                    val_exp(2*i-1) = val_exp(2*i-1)+tmp_val(i)
                end do
                deallocate(tmp_val)

                deallocate(pert_info)
            end if
        end select

        return
    end subroutine ls_openrsp_frame_zero_exp


    ! Template: ls_openrsp_one_oper_mat
    ! Connection to FraME to find the first-order perturbed PE-fock matrix F1
    ! Output: val_int
    ! Karen Dundas
    subroutine ls_openrsp_frame_one_mat(oper_num_pert, oper_pert_labels, oper_pert_orders, &
                                        user_ctx, num_int, val_int)

        integer(kind=INTK), intent(in) :: oper_num_pert
        integer(kind=QcPertInt), intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in) :: oper_pert_orders(oper_num_pert)
        type(C_PTR), intent(in)   :: user_ctx
        integer(kind=INTK), intent(in) :: num_int
        type(QcMat), intent(inout)     :: val_int(num_int)
        ! configuration of integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
        ! temporary matrices
        type(QcMat), pointer           :: tmp_val_int(:)
        ! Info about perturbation to send to PE
        integer, allocatable           :: pert_info(:)
        integer(kind=4)                :: ierr
        integer                        :: i

        call c_f_pointer(user_ctx, ls_integral_cfg)
        select case (oper_num_pert)

        case (0)
            ! This is not interesting since there are no density matrices to multiply with.
            ! Which means that the perturbation must be on the integral

            STOP 'Invalid unperturbed case for one-dept mat'

        case default

            call ls_openrsp_get_pert_orders(oper_num_pert, oper_pert_labels, oper_pert_orders, &
                                            ls_pert_orders, ls_integral_cfg%lupri)

            if (ls_pert_orders(OPENRSP_ELGR_PERT)/=0 .or. ls_pert_orders(OPENRSP_MAG0_PERT)/=0 .or. &
                ls_pert_orders(OPENRSP_MAG_PERT)/=0) then
                STOP 'perturbation not implemented'

            else if (ls_pert_orders(OPENRSP_EL_PERT) > 1) then
                STOP '2nd order electric pert not implemented in frame'
            else

                call get_pert_info(oper_num_pert, pert_info, oper_pert_labels, oper_pert_orders, &
                                   ls_pert_orders)

                allocate(tmp_val_int(num_int))
                do i = 1,num_int
                    ierr = QcMatCreate_f(tmp_val_int(i))
                    ierr = QcMatDuplicate_f(val_int(i), COPY_PATTERN_ONLY,tmp_val_int(i))
                    ierr = QcMatZeroEntries_f(tmp_val_int(i))
                end do

                call frame_pert_one_mat(pert_info, tmp_val_int)

                do i = 1, num_int
                    ierr = QcMatAXPY_f((/1.0d0,0.0d0/),tmp_val_int(i),val_int(i))
                end do

                do i = 1, num_int
                    ierr = QcMatDestroy_f(tmp_val_int(i))
                end do
                deallocate(tmp_val_int)
                deallocate(pert_info)
            end if

        end select
        return
    end subroutine ls_openrsp_frame_one_mat



    ! Template: ls_openrsp_one_oper_exp
    ! Links with FraME for the one-dept PE energies E1
    ! Output: val_exp
    ! Karen Dundas
    subroutine ls_openrsp_frame_one_exp(oper_num_pert, oper_pert_labels, oper_pert_orders, &
                                        num_dmat, dens_mat, user_ctx, num_exp, val_exp)

        integer(kind=INTK), intent(in)  :: oper_num_pert
        integer(kind=QcPertInt), intent(in)  :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in)  :: oper_pert_orders(oper_num_pert)
        integer(kind=INTK), intent(in)  :: num_dmat
        type(QcMat), intent(in)         :: dens_mat(num_dmat)
        type(C_PTR), intent(in)    :: user_ctx
        integer(kind=INTK), intent(in)  :: num_exp
        real(kind=realk), intent(inout) :: val_exp(2*num_exp)
        ! temporary results from LSDALTON
        real(kind=realk), allocatable   :: tmp_exp(:)
        ! configuration of integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
        integer(kind=4)                 :: ierr
        integer                         :: i
        type(QcMat), pointer            :: tmp_dens(:)
        ! info about perturbations to be sent into Frame
        integer, allocatable            :: pert_info(:)

        ! gets configuration of integrals
        call c_f_pointer(user_ctx, ls_integral_cfg)

        select case (oper_num_pert)
        ! one-electron Hamiltonian
        case (0)

           STOP 'No unperturbed case for one-dept PE-energies'

        case default

            ! gets orders of all LSDalton's defined perturbations from given perturbations
            call ls_openrsp_get_pert_orders(oper_num_pert, oper_pert_labels, oper_pert_orders, &
                                            ls_pert_orders, ls_integral_cfg%lupri)

            if (ls_pert_orders(OPENRSP_ELGR_PERT)/=0 .or. &
                ls_pert_orders(OPENRSP_MAG0_PERT)/=0 .or. &
                ls_pert_orders(OPENRSP_MAG_PERT)/=0) then

                  STOP 'Perturbations not implemented'

            else if (ls_pert_orders(OPENRSP_EL_PERT) > 1) then
               STOP '2nd order electric perturbations not implemented in FraME'
            else
                call get_pert_info(oper_num_pert, pert_info, oper_pert_labels, oper_pert_orders, &
                                   ls_pert_orders)

                allocate (tmp_dens(num_dmat))
                do i = 1, num_dmat
                   ierr = QcMatCreate_f(tmp_dens(i))
                   ierr = QcMatDuplicate_f(dens_mat(i), COPY_PATTERN_AND_VALUE, tmp_dens(i))
                   ierr = QcMatScale_f((/2.0d0, 0.0d0/), tmp_dens(i))
                end do

                allocate(tmp_exp(num_exp))
                tmp_exp = 0.0d0

                call frame_pert_one_exp(pert_info, tmp_dens, tmp_exp)

                do i = 1, num_exp
                    val_exp(2*i-1) = val_exp(2*i-1)+tmp_exp(i)
                end do

                do i = 1, num_dmat
                    ierr = QcMatDestroy_f(tmp_dens(i))
                end do
                deallocate(tmp_dens)
                deallocate(tmp_exp)

                deallocate(pert_info)
            end if

        end select
        return
    end subroutine ls_openrsp_frame_one_exp


    ! Template: ls_openrsp_two_oper_mat
    ! Connection to FraME for the 2nd-order perturbed PE-fock matrix F2
    ! Output: val_int
    ! Karen Dundas
    subroutine ls_openrsp_frame_two_mat(oper_num_pert, oper_pert_labels, oper_pert_orders, &
                                        num_dmat, dens_mat, user_ctx, num_int, val_int)

        integer(kind=INTK), intent(in) :: oper_num_pert
        integer(kind=QcPertInt), intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in) :: oper_pert_orders(oper_num_pert)
        integer(kind=INTK), intent(in) :: num_dmat
        type(QcMat), intent(in)        :: dens_mat(num_dmat)
        type(C_PTR), intent(in)   :: user_ctx
        integer(kind=INTK), intent(in) :: num_int
        type(QcMat), intent(inout)     :: val_int(num_int)
        ! configuration of integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
        type(QcMat), pointer           :: tmp_val_int(:)
        type(QcMat), pointer           :: tmp_dens(:)
        integer(kind=4)                :: ierr
        ! info about perturbations to be sent to Frame
        integer, allocatable           :: pert_info(:)
        integer                        :: i
        real(kind=realk), allocatable :: trace(:)

        call c_f_pointer(user_ctx, ls_integral_cfg)
        select case (oper_num_pert)
        ! unperturbed two-electron integrals
        case (0)

            allocate(trace(2))
            do i = 1, num_int
               trace = 0.0_realk
               ierr = QcMatGetTrace_f(A=val_int(i), num_blocks=NUM_COMPONENTS, trace=trace)
            end do
            deallocate(trace)

!             STOP 'IN THE UNPERTURBED FOR 2'

            allocate(tmp_val_int(num_int))
            do i = 1, num_int
               ierr = QcMatCreate_f(tmp_val_int(i))
               ierr = QcMatDuplicate_f(val_int(1), COPY_PATTERN_ONLY, tmp_val_int(i))
               ierr = QcMatZeroEntries_f(tmp_val_int(i))
            end do

            allocate(tmp_dens(num_dmat))
            do i = 1, num_dmat
               ierr = QcMatCreate_f(tmp_dens(i))
               ierr = QcMatDuplicate_f(dens_mat(i), COPY_PATTERN_AND_VALUE, tmp_dens(i))
               ierr = QcMatScale_f((/2.0d0, 0.0d0/), tmp_dens(i))
            end do

            ! Make pert_info of zero-lengt (no perts)
            call get_pert_info(oper_num_pert, pert_info)

            ! Call unperturbed PE contribs, with zero-length pert_info.
            call frame_pert_two_mat(pert_info, tmp_dens, tmp_val_int)

            do i = 1, num_int
                ierr = QcMatAXPY_f((/1.0d0, 0.0d0/),tmp_val_int(i), val_int(i))
            end do

            do i = 1, num_dmat
               ierr = QcMatDestroy_f(tmp_dens(i))
            end do
            deallocate(tmp_dens)

            do i = 1, num_int
               ierr = QcMatDestroy_f(tmp_val_int(i))
            end do
            deallocate(tmp_val_int)

            deallocate(pert_info)

            allocate(trace(2))
            do i = 1, num_int
               trace = 0.0_realk
               ierr = QcMatGetTrace_f(A=val_int(i), num_blocks=NUM_COMPONENTS, trace=trace)
            end do
            deallocate(trace)

!             STOP 'IN THE UNPERTURBED FOR 2 down'

        case default
            ! gets orders of all LSDalton's defined perturbations from given perturbations
            call ls_openrsp_get_pert_orders(oper_num_pert, oper_pert_labels, oper_pert_orders, &
                                            ls_pert_orders, ls_integral_cfg%lupri)


            if (ls_pert_orders(OPENRSP_MAG_PERT)==0 .and. ls_pert_orders(OPENRSP_ELGR_PERT)==0 .and. &
                ls_pert_orders(OPENRSP_MAG0_PERT)==0 .and. ls_pert_orders(OPENRSP_EL_PERT) < 2 ) then

                call get_pert_info(oper_num_pert, pert_info, oper_pert_labels, oper_pert_orders, &
                                   ls_pert_orders)

                allocate(tmp_val_int(num_int))
                do i = 1, num_int
                    ierr = QcMatCreate_f(tmp_val_int(i))
                    ierr = QcMatDuplicate_f(val_int(1), COPY_PATTERN_ONLY, tmp_val_int(i))
                    ierr = QcMatZeroEntries_f(tmp_val_int(i))
                end do

                allocate (tmp_dens(num_dmat))
                do i = 1, num_dmat
                   ierr = QcMatCreate_f(tmp_dens(i))
                   ierr = QcMatDuplicate_f(dens_mat(i), COPY_PATTERN_AND_VALUE, tmp_dens(i))
                   ierr = QcMatScale_f((/2.0d0, 0.0d0/), tmp_dens(i))
                end do

                call frame_pert_two_mat(pert_info, tmp_dens, tmp_val_int)

                do i = 1, num_int
                    ierr = QcMatAXPY_f((/1.0d0,0.0d0/),tmp_val_int(i),val_int(i))
                end do

                 do i = 1, num_dmat
                    ierr = QcMatDestroy_f(tmp_dens(i))
                end do
                deallocate(tmp_dens)

                do i = 1, num_int
                    ierr = QcMatDestroy_f(tmp_val_int(i))
                end do
                deallocate(tmp_val_int)

            else
               STOP 'These perturbations are not yet implemented'
            end if
            deallocate(pert_info)
        end select
        return
    end subroutine ls_openrsp_frame_two_mat




    ! Template: ls_openrsp_two_oper_exp
    ! Link to FraME to find perturbed 2-dept PE-energies
    ! Output: val_exp
    ! Karen Dundas
    subroutine ls_openrsp_frame_two_exp(oper_num_pert, oper_pert_labels, oper_pert_orders, &
                                        dmat_len_tuple, num_LHS_dmat, LHS_dens_mat, num_RHS_dmat, &
                                        RHS_dens_mat, user_ctx, num_exp, val_exp)


        integer(kind=INTK), intent(in)  :: oper_num_pert
        integer(kind=QcPertInt), intent(in)  :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in)  :: oper_pert_orders(oper_num_pert)
        integer(kind=INTK), intent(in)  :: dmat_len_tuple
        integer(kind=INTK), intent(in)  :: num_LHS_dmat(dmat_len_tuple)
        type(QcMat), intent(in)         :: LHS_dens_mat(sum(num_LHS_dmat))
        integer(kind=INTK), intent(in)  :: num_RHS_dmat(dmat_len_tuple)
        type(QcMat), intent(in)         :: RHS_dens_mat(sum(num_RHS_dmat))
        type(C_PTR), intent(in)    :: user_ctx
        integer(kind=INTK), intent(in)  :: num_exp
        real(kind=realk), intent(inout) :: val_exp(2*num_exp)
        ! temporary results from LSDALTON
        real(kind=realk), allocatable   :: tmp_exp(:)
        integer                         :: tmp_num_exp
        real(kind=realk), allocatable   :: tmp_tmp_exp(:)
        real(kind=realk), allocatable   :: tmp(:)
        ! configuration of integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
        integer                         :: num_int
        ! temporary matrices
        type(QcMat), pointer            :: val_int(:)
        integer                         :: num_tt_int
        integer                         :: exp_index
        integer(kind= intk)             :: dmat_index_LHS, dmat_index_RHS
        integer                         :: num_tot_dens_combo
        type(QcMat), pointer            :: scaled_LHS(:), scaled_RHS(:)
        integer(kind= intk)             :: tmp_num_LHS, tmp_num_RHS
        type(QcMat), pointer            :: tmp_LHS_dens(:), tmp_RHS_dens(:)
        ! info about perturbations to be sent to Frame
        integer, allocatable            :: pert_info(:)
        integer(kind=4)                 :: ierr
        integer(kind=INTK)              :: i, j, k, l

        call c_f_pointer(user_ctx, ls_integral_cfg)
        select case (oper_num_pert)
        ! unperturbed two-dep integrals
        case (0)

           STOP 'WE SHOULD NEVER BE HERE IN TWO EXP'

        case default
            ! gets orders of all LSDalton's defined perturbations from given perturbations

            call ls_openrsp_get_pert_orders(oper_num_pert, oper_pert_labels, oper_pert_orders, &
                                            ls_pert_orders, ls_integral_cfg%lupri)


            if (ls_pert_orders(OPENRSP_MAG_PERT)==0 .and. ls_pert_orders(OPENRSP_ELGR_PERT)==0 .and. &
                ls_pert_orders(OPENRSP_MAG0_PERT)==0 .and. ls_pert_orders(OPENRSP_EL_PERT) < 2) then

               call get_pert_info(oper_num_pert, pert_info, oper_pert_labels, oper_pert_orders, &
                                  ls_pert_orders)


               num_tot_dens_combo = 0
               do i = 1, dmat_len_tuple
                  num_tot_dens_combo = num_tot_dens_combo + num_LHS_dmat(i)*num_RHS_dmat(i)
               end do

               num_tt_int = num_exp/num_tot_dens_combo

               allocate(tmp_exp(num_exp*2))
               tmp_exp = 0.0_realk

               dmat_index_LHS = 1
               dmat_index_RHS = 1
               exp_index = 1

               allocate(scaled_LHS(sum(num_LHS_dmat)))
               do i = 1, sum(num_LHS_dmat)
                  ierr = QcMatCreate_f(scaled_LHS(i))
                  ierr = QcMatDuplicate_f(LHS_dens_mat(i), COPY_PATTERN_AND_VALUE, scaled_LHS(i))
                  ierr = QcMatScale_f((/2.0d0, 0.0d0/), scaled_LHS(i))
               end do
               allocate(scaled_RHS(sum(num_RHS_dmat)))
               do i = 1, sum(num_RHS_dmat)
                  ierr = QcMatCreate_f(scaled_RHS(i))
                  ierr = QcMatDuplicate_f(RHS_dens_mat(i), COPY_PATTERN_AND_VALUE, scaled_RHS(i))
                  ierr = QcMatScale_f((/2.0d0, 0.0d0/), scaled_RHS(i))
               end do

               do i = 1, dmat_len_tuple
                   !For a particular tuple, find the number of density matrices
                   tmp_num_LHS = num_LHS_dmat(i)
                   tmp_num_RHS = num_RHS_dmat(i)


                   !Allocate the length
                   allocate(tmp_LHS_dens(tmp_num_LHS))
                   allocate(tmp_RHS_dens(tmp_num_RHS))
!
                   !Copy the correct matrices
                   do j = 1, tmp_num_LHS
                       ierr = QcMatCreate_f(tmp_LHS_dens(j))
                       ierr = QcMatDuplicate_f(scaled_LHS(j + dmat_index_LHS - 1), &
                                               COPY_PATTERN_AND_VALUE,tmp_LHS_dens(j))
                   end do
                   do j = 1, tmp_num_RHS
                       ierr = QcMatCreate_f(tmp_RHS_dens(j))
                       ierr = QcMatDuplicate_f(scaled_RHS(j + dmat_index_RHS - 1), &
                                               COPY_PATTERN_AND_VALUE,tmp_RHS_dens(j))
                   end do

                   tmp_num_exp = num_tt_int * tmp_num_LHS * tmp_num_RHS

                   allocate(tmp_tmp_exp(tmp_num_exp))
                   tmp_tmp_exp = 0.0d0

                   if (tmp_num_LHS < tmp_num_RHS) then

                       num_int = tmp_num_LHS*num_tt_int
                       !Call with the particular tuple
                       call frame_pert_two_exp(pert_info, tmp_LHS_dens, tmp_RHS_dens, num_int, &
                                               tmp_tmp_exp)

                   else
                       num_int = tmp_num_RHS*num_tt_int
                       !Call with the particular tuple
                       call frame_pert_two_exp(pert_info, tmp_RHS_dens, tmp_LHS_dens, num_int, &
                                               tmp_tmp_exp)

                   end if

                   do j = 1, tmp_num_exp
                       tmp_exp(2*j + 2*(exp_index - 1) - 1) = tmp_exp(2*j + 2*(exp_index - 1) - 1) + &
                                                              tmp_tmp_exp(j)
                   end do

                   deallocate(tmp_tmp_exp)
                   do j = 1, tmp_num_LHS
                       ierr = QcMatDestroy_f(tmp_LHS_dens(j))
                   end do
                   do j = 1, tmp_num_RHS
                       ierr = QcMatDestroy_f(tmp_RHS_dens(j))
                   end do
                   deallocate(tmp_LHS_dens)
                   deallocate(tmp_RHS_dens)

                   dmat_index_LHS = dmat_index_LHS + tmp_num_LHS
                   dmat_index_RHS = dmat_index_RHS + tmp_num_RHS
                   exp_index = exp_index + tmp_num_exp

               end do

               do i = 1, sum(num_LHS_dmat)
                  ierr = QcMatDestroy_f(scaled_LHS(i))
               end do
               deallocate(scaled_LHS)

               do i = 1, sum(num_RHS_dmat)
                  ierr = QcMatDestroy_f(scaled_RHS(i))
               end do
               deallocate(scaled_RHS)

               do i = 1, num_exp*2
                   val_exp(i) = val_exp(i) + tmp_exp(i)
               end do

               deallocate(tmp_exp)

            else
               STOP 'These perturbations are not yet implemented'
            end if
            deallocate(pert_info)

        end select

        return

    end subroutine ls_openrsp_frame_two_exp

    ! Gets vector containing info about the perturbations.
    ! Length is the number of perturbations, and each type of perturbation then has a caracteristic
    ! number.  These are ordered in rising order, w/ GEO = 1, EL = 2 osv.  Example for two
    ! geomperts and one elpert: pert_info = [1,1,2].
    ! IMPT!!: pert_info is allocated, not deallocated here.  Therefore impt to deallocate in code
    ! calling this routine after use.
    ! KD Nov-16
    ! oper_num_pert: Number of perturbations on the two-electron operator
    ! oper_pert_labels: Labels of perturbations on the two-electron operator
    ! oper_pert_orders: Orders of perturbations on the two-electron operator
    ! pert_info: vector containing info
    subroutine get_pert_info(oper_num_pert, pert_info, oper_pert_labels, oper_pert_orders, &
                             pert_list)

        integer(kind=INTK), intent(in)           :: oper_num_pert
        integer, allocatable, intent(inout)      :: pert_info(:)
        integer(kind=QcPertInt), optional, intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), optional, intent(in) :: oper_pert_orders(oper_num_pert)
        integer, optional, intent(in)            :: pert_list(:) ! in place of ls_pert_orders
        integer(kind=INTK)                       :: i, j
        integer(kind=INTK)                       :: len_pert_info

        if (oper_num_pert == 0) then
            allocate(pert_info(0))
        else

            i = 1
            len_pert_info = 0
            do j = 1, oper_num_pert
               len_pert_info = len_pert_info + oper_pert_orders(j)
            end do

            allocate(pert_info(len_pert_info))
            if (pert_list(OPENRSP_GEO_PERT)/=0) then
                do j = i, pert_list(OPENRSP_GEO_PERT)
                    pert_info(j) = OPENRSP_GEO_PERT
                enddo
                i = i + pert_list(OPENRSP_GEO_PERT)
            endif
            if (pert_list(OPENRSP_EL_PERT)/=0) then
                do j = i, i + pert_list(OPENRSP_EL_PERT) - 1
                    pert_info(j) = OPENRSP_EL_PERT
                enddo
                i = i + pert_list(OPENRSP_EL_PERT)
            endif
            if (pert_list(OPENRSP_ELGR_PERT)/=0) then
                do j = i, i + pert_list(OPENRSP_ELGR_PERT) - 1
                    pert_info(j) = OPENRSP_ELGR_PERT
                enddo
                i = i + pert_list(OPENRSP_ELGR_PERT)
            endif
            if (pert_list(OPENRSP_MAG0_PERT)/=0) then
                do j = i, i + pert_list(OPENRSP_MAG0_PERT) - 1
                    pert_info(j) = OPENRSP_MAG0_PERT
                enddo
                i = i + pert_list(OPENRSP_MAG0_PERT)
            endif
            if (pert_list(OPENRSP_MAG_PERT)/=0) then
                do j = i, i + pert_list(OPENRSP_MAG_PERT) - 1
                    pert_info(j) = OPENRSP_MAG_PERT
                enddo
            endif
        endif

      return

    end subroutine get_pert_info


end module ls_openrsp_frame_callback
