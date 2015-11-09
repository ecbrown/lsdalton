!> \brief callback subroutines for OpenRSP library
!> \author Bin Gao
!> \date 2015-02-20
module ls_openrsp_callback

    use precision, only: INTK, realk
    use Matrix_module, only: Matrix
    use qcmatrix_f, only: QSUCCESS,               &
                          QSYMMAT,                &
                          QREALMAT,               &
                          QIMAGMAT,               &
                          QCMPLXMAT,              &
                          COPY_PATTERN_ONLY,      &
                          MAT_NO_OPERATION,       &
                          QcMat,                  &
                          QcMatCreate_f,          &
                          QcMatDuplicate_f,       &
                          QcMatIsAssembled_f,     &
                          QcMatBlockCreate_f,     &
                          QcMatSetSymType_f,      &
                          QcMatSetDataType_f,     &
                          QcMatSetDimMat_f,       &
                          QcMatAssemble_f,        &
                          QcMatGetDataType_f,     &
                          QcMatGetDimMat_f,       &
                          QcMatGetMatProdTrace_f, &
                          QcMatGetExternalMat_f,  &
                          QcMatZeroEntries_f,     &
                          QcMatDestroy_f
    use ls_qcmatrix_wrapper, only: ls_qcmatrix_zero_mat, &
                                   ls_qcmatrix_get_host_mat
    use ls_openrsp_perturbations
    
    ! MaR: FIXME: Change next line to add only routines that we will use
    use IntegralInterfaceMOD
    

    use RSPsolver, only: rsp_molcfg
    use TYPEDEFTYPE, only: LSSETTING

    implicit none

    ! configurations for linear response equation/response eigenvalue solvers
    type, public :: openrsp_solver_cfg_t
        private
        integer nbast
        integer lupri
        type(rsp_molcfg) molcfg
        type(Matrix), pointer :: D
        type(Matrix), pointer :: S
        type(Matrix), pointer :: F
    end type openrsp_solver_cfg_t

    ! configurations for integrals
    type, public :: openrsp_integral_cfg_t
        private
        integer nbast
        integer lupri
        integer luerr
        type(LSSETTING), pointer :: ls_setting
    end type openrsp_integral_cfg_t

!FIXME: leave perturbations and their orders of different integrals here
!FIXME: or put them into ls_openrsp_perturbations.F90?
    ! perturbations that nuclear Hamiltonian depend on
    integer(kind=INTK), parameter, public :: OPENRSP_NUCHAM_NUM_PERT = 5_INTK
    integer(kind=INTK), parameter, public ::                                       &
        OPENRSP_NUCHAM_PERT_LABELS(OPENRSP_NUCHAM_NUM_PERT) = (/OPENRSP_GEO_PERT,  &
                                                                OPENRSP_EL_PERT,   &
                                                                OPENRSP_ELGR_PERT, &
                                                                OPENRSP_MAG0_PERT, &
                                                                OPENRSP_MAG_PERT/)
    integer(kind=INTK), parameter, public ::                            &
        OPENRSP_NUCHAM_PERT_ORDERS(OPENRSP_NUCHAM_NUM_PERT) = (/3_INTK, &
                                                                1_INTK, &
                                                                1_INTK, &
                                                                2_INTK, &  !FIXME: to check
                                                                2_INTK/)
    ! perturbations that overlap integrals depend on
    integer(kind=INTK), parameter, public :: OPENRSP_OVERLAP_NUM_PERT = 2_INTK
    integer(kind=INTK), parameter, public ::                                        &
        OPENRSP_OVERLAP_PERT_LABELS(OPENRSP_OVERLAP_NUM_PERT) = (/OPENRSP_GEO_PERT, &
                                                                  OPENRSP_MAG_PERT/)
    integer(kind=INTK), parameter, public ::                              &
        OPENRSP_OVERLAP_PERT_ORDERS(OPENRSP_OVERLAP_NUM_PERT) = (/3_INTK, &
                                                                  2_INTK/)
    ! perturbations that one-electron operators depend on
    integer(kind=INTK), parameter, public :: OPENRSP_ONEOPER_NUM_PERT = 5_INTK
    integer(kind=INTK), parameter, public ::                                         &
        OPENRSP_ONEOPER_PERT_LABELS(OPENRSP_ONEOPER_NUM_PERT) = (/OPENRSP_GEO_PERT,  &
                                                                  OPENRSP_EL_PERT,   &
                                                                  OPENRSP_ELGR_PERT, &
                                                                  OPENRSP_MAG0_PERT, &
                                                                  OPENRSP_MAG_PERT/)
    integer(kind=INTK), parameter, public ::                              &
        OPENRSP_ONEOPER_PERT_ORDERS(OPENRSP_ONEOPER_NUM_PERT) = (/3_INTK, &
                                                                  1_INTK, &
                                                                  1_INTK, &
                                                                  2_INTK, &  !FIXME: to check
                                                                  2_INTK/)
    ! perturbations that two-electron operators depend on
    integer(kind=INTK), parameter, public :: OPENRSP_TWOOPER_NUM_PERT = 2_INTK
    integer(kind=INTK), parameter, public ::                                        &
        OPENRSP_TWOOPER_PERT_LABELS(OPENRSP_TWOOPER_NUM_PERT) = (/OPENRSP_GEO_PERT, &
                                                                 OPENRSP_MAG_PERT/)
    integer(kind=INTK), parameter, public :: &
        OPENRSP_TWOOPER_PERT_ORDERS(OPENRSP_TWOOPER_NUM_PERT) = (/3_INTK, &
                                                                2_INTK/)

    ! one component
!FIXME: moves to another module file (see also LSDALTON/qcmatrix/ls_qcmatrix.F90)?
    integer(kind=INTK), parameter, private :: NUM_COMPONENTS = 1_INTK
    integer(kind=INTK), parameter, private :: IDX_BLOCKS(2) = (/ &
        1_INTK,1_INTK/)

    public :: ls_openrsp_init_cfg
    public :: ls_openrsp_linear_rsp_solver
    public :: ls_openrsp_get_nuc_contrib
    public :: ls_openrsp_overlap_mat
    public :: ls_openrsp_overlap_exp
    public :: ls_openrsp_one_oper_mat
    public :: ls_openrsp_one_oper_exp
    public :: ls_openrsp_two_oper_mat
    public :: ls_openrsp_two_oper_exp

    contains

    ! initializes the configurations for callback subroutines
    subroutine ls_openrsp_init_cfg(num_atoms,         &
                                   nbast,             &
                                   lupri,             &
                                   luerr,             &
                                   ls_setting,        &
                                   decomp,            &
                                   rspsolverinput,    &
                                   F,                 &
                                   D,                 &
                                   S,                 &
                                   ls_rsp_solver_cfg, &
                                   ls_integral_cfg)
        use decompMod, only: DecompItem
        use response_wrapper_type_module, only: RSPSOLVERinputitem
        use RSPsolver, only: init_rsp_molcfg, &
                             rsp_init
        use rsp_util, only: util_save_MOinfo
        integer, intent(in) :: num_atoms
        integer, intent(in) :: nbast
        integer, intent(in) :: lupri
        integer, intent(in) :: luerr
        type(LSSETTING), target, intent(in) :: ls_setting
        type(DecompItem), intent(in) :: decomp
        type(RSPSOLVERinputitem), intent(in) :: rspsolverinput
        type(Matrix), target, intent(in) :: F
        type(Matrix), target, intent(in) :: D
        type(Matrix), target, intent(in) :: S
        type(openrsp_solver_cfg_t), intent(inout) :: ls_rsp_solver_cfg
        type(openrsp_integral_cfg_t), intent(inout) :: ls_integral_cfg
        ! sets the configuration for linear response equation/response eigenvalue solvers
        ls_rsp_solver_cfg%nbast = nbast
        ls_rsp_solver_cfg%lupri = lupri
!FIXME: add options to change the threshold for solver
!ls_rsp_solver_cfg%molcfg%solver%rsp_conv_factor = 0.00000001_realk
        call init_rsp_molcfg(ls_rsp_solver_cfg%molcfg, &
                             S,                        &
                             num_atoms,                &
                             lupri,                    &
                             luerr,                    &
                             ls_setting,               &
                             decomp,                   &
                             rspsolverinput)
        !FIXME: what should be used for the first and last arguments
        call rsp_init(0_INTK, 1_INTK, 1_INTK, 1_INTK, 0_INTK)
        ls_rsp_solver_cfg%F => F
        ls_rsp_solver_cfg%D => D
        ls_rsp_solver_cfg%S => S
        ! for MO preconditioning
        call util_save_MOinfo(F, S, decomp%nocc)
        ! sets the configuration for integrals
        ls_integral_cfg%nbast = nbast
        ls_integral_cfg%lupri = lupri
        ls_integral_cfg%luerr = luerr
        ls_integral_cfg%ls_setting => ls_setting
    end subroutine ls_openrsp_init_cfg

    ! callback subroutine of linear response equation solver
    subroutine ls_openrsp_linear_rsp_solver(num_freqs, &
                                            freqs,     &
                                            size_pert, &
                                            RHS_mat,   &
                                            len_ctx,   &
                                            user_ctx,  &
                                            X_sol)
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,   &
                                     mat_assign, &
                                     mat_scal,   &
                                     mat_free
        use RSPsolver, only: rsp_solver
        integer(kind=INTK), intent(in) :: num_freqs
        real(kind=realk), intent(in) :: freqs(2*num_freqs)
        integer(kind=INTK), intent(in) :: size_pert
        type(QcMat), intent(in) :: RHS_mat(num_freqs*size_pert)
        integer(kind=INTK), intent(in) :: len_ctx
        character(len=1), intent(in) :: user_ctx(len_ctx)
        type(QcMat), intent(inout) :: X_sol(num_freqs*size_pert)
        ! configuration of linear response solver
        type(openrsp_solver_cfg_t) :: ls_rsp_solver_cfg
        ! temporary frequency
        real(kind=realk) tmp_freqs(2)
        ! data type of RHS vector
        integer(kind=INTK) data_type(1)
        ! matrix pointer to the right hand side
        type(Matrix), pointer :: ptr_RHS_mat
        ! matrix pointer to the solution
        type(Matrix), pointer :: ptr_X_sol
        ! temporary matrices for the RHS vectors
        type(Matrix), pointer :: tmp_RHS_mat(:)
        ! temporary matrices for the solutions
        type(Matrix), pointer :: tmp_X_sol(:)
        ! incremental recorders
        integer(kind=INTK) imat, ifreq, jfreq, ipert
        ! error information
        integer(kind=4) ierr
        ! gets configuration of the linear response solver
        ls_rsp_solver_cfg = transfer(user_ctx, ls_rsp_solver_cfg)
        ! allocates memory for temporary matrices
        call mem_alloc(tmp_RHS_mat, 1_INTK)
        call mem_alloc(tmp_X_sol, 1_INTK)
        call mat_init(tmp_RHS_mat(1),          &
                      ls_rsp_solver_cfg%nbast, &
                      ls_rsp_solver_cfg%nbast)
        call mat_init(tmp_X_sol(1),            &
                      ls_rsp_solver_cfg%nbast, &
                      ls_rsp_solver_cfg%nbast)
        ! loops over all RHS and frequencies
        imat = 0
        jfreq = -1
        do ipert = 1, size_pert
            do ifreq = 1, num_freqs
                imat = imat+1
                jfreq = jfreq+2
!FIXME: to implement
!subroutine rsp_complex_solver(molcfg,F,D,S,ngd,GD,EIVAL,ifreq,XSOL,XSOLimg,gd_complex,gdi)
!in LSDALTON/responsesolver/rsp_complex.F90
                if (abs(freqs(jfreq+1))>epsilon(0.0_realk)) then
                    write(ls_rsp_solver_cfg%lupri, 100) jfreq, size_pert, num_freqs
                    call lsquit('ls_openrsp_linear_rsp_solver>> complex frequencies not implemented', &
                                ls_rsp_solver_cfg%lupri)
                end if
                ! destroys previous information of solution matrices if there is
                ierr = QcMatDuplicate_f(RHS_mat(imat), COPY_PATTERN_ONLY, X_sol(imat))
                if (ierr/=QSUCCESS) then
                    write(ls_rsp_solver_cfg%lupri, 100) imat, size_pert, num_freqs
                    call lsquit('ls_openrsp_linear_rsp_solver>> call QcMatDuplicate_f()', &
                                ls_rsp_solver_cfg%lupri)
                end if
                ! gets the data type of RHS vector
                ierr = QcMatGetDataType_f(A=RHS_mat(imat),               &
                                          num_blocks=NUM_COMPONENTS,     &
                                          idx_block_row=IDX_BLOCKS(1:1), &
                                          idx_block_col=IDX_BLOCKS(2:2), &
                                          data_type=data_type)
                if (ierr/=QSUCCESS) then
                    write(ls_rsp_solver_cfg%lupri,100) imat, size_pert, num_freqs
                    call lsquit('ls_openrsp_linear_rsp_solver>> call QcMatGetDataType_f()', &
                                ls_rsp_solver_cfg%lupri)
                end if
!FIXME: to implement
                if (data_type(1)/=QREALMAT) then
                    call lsquit('ls_openrsp_linear_rsp_solver>> only real RHS vector', &
                                ls_rsp_solver_cfg%lupri)
                end if
                ! converts QcMat to LSDALTON Matrix type
                call ls_qcmatrix_get_host_mat(RHS_mat(imat), data_type(1), ptr_RHS_mat)
                call mat_assign(tmp_RHS_mat(1), ptr_RHS_mat)
                ! calls the solver to solve the linear response equation
                tmp_freqs(1) = freqs(jfreq)
!FIXME: if rsp_solver accepts type(Matrixp), we can then save memory by
!FIXME: avoiding the use of tmp_RHS_mat and tmp_X_sol
                call rsp_solver(ls_rsp_solver_cfg%molcfg, &
                                ls_rsp_solver_cfg%D,      &
                                ls_rsp_solver_cfg%S,      &
                                ls_rsp_solver_cfg%F,      &
                                .true.,                   &
                                1,                        &
                                tmp_RHS_mat,              &
                                tmp_freqs(1:1),           &
                                tmp_X_sol)
                ! According to Andreas that Sonia's response solver,
                ! when passed an RHS=HDS-SDH returns half of what OpenRSP
                ! would have expected. It's a linear equation, so we have
                ! the choice between multiplying the RHS by 2 or the result X.
                ! Or essentially it means that Sonia's version of the electronic
                ! Hessian is 2*OpenRSP's
                call mat_scal(2.0_realk, tmp_X_sol(1))
                ! copies the solutions back
                call ls_qcmatrix_get_host_mat(X_sol(imat), data_type(1), ptr_X_sol)
                call mat_assign(ptr_X_sol, tmp_X_sol(1))
            end do
        end do
        ! cleans up
        call mat_free(tmp_RHS_mat(1))
        call mat_free(tmp_X_sol(1))
        call mem_dealloc(tmp_RHS_mat)
        call mem_dealloc(tmp_X_sol)
        return
100     format("ls_openrsp_linear_rsp_solver>> ",3I8)
    end subroutine ls_openrsp_linear_rsp_solver

    ! callback subroutine of (derivatives of) nuclear Hamiltonian
    subroutine ls_openrsp_get_nuc_contrib(nuc_num_pert,    &
                                          nuc_pert_labels, &
                                          nuc_pert_orders, &
                                          len_ctx,         &
                                          user_ctx,        &
                                          size_pert,       &
                                          val_nuc)
        use IntegralInterfaceMOD, only: II_get_nucpot,      &
                                        II_get_nn_gradient, &
                                        II_get_nuc_Quad,    &
                                        II_get_nucdip
        integer(kind=INTK), intent(in) :: nuc_num_pert
        integer(kind=INTK), intent(in) :: nuc_pert_labels(nuc_num_pert)
        integer(kind=INTK), intent(in) :: nuc_pert_orders(nuc_num_pert)
        integer(kind=INTK), intent(in) :: len_ctx
        character(len=1), intent(in) :: user_ctx(len_ctx)
        integer(kind=INTK), intent(in) :: size_pert
        real(kind=realk), intent(inout) :: val_nuc(2*size_pert)
        ! configuration of integrals
        type(openrsp_integral_cfg_t) :: ls_integral_cfg
        ! order of geometric derivatives
        integer(kind=INTK) nuc_order_geo
        ! order of electric dipole perturbations
        integer(kind=INTK) nuc_order_el
        ! order of electric dipole gradient perturbations
        integer(kind=INTK) nuc_order_elgr
        ! order of magnetic derivatives without LAOs
        integer(kind=INTK) nuc_order_mag0
        ! order of magnetic derivatives with LAOs
        integer(kind=INTK) nuc_order_mag
        ! temporary results from LSDALTON
        real(kind=realk), allocatable :: tmp_val(:)
        integer(kind=INTK) ival
        integer(kind=4) ierr
        ! gets configuration of integrals
        ls_integral_cfg = transfer(user_ctx, ls_integral_cfg)
        select case (nuc_num_pert)
        ! calculates the nuclear repulsion energy contribution
        case (0)
            allocate(tmp_val(size_pert), stat=ierr)
            if (ierr/=0) then
                call lsquit('ls_openrsp_get_nuc_contrib>> allocate memory for tmp_val', &
                            ls_integral_cfg%lupri)
            end if
            call II_get_nucpot(ls_integral_cfg%lupri,      &
                               ls_integral_cfg%luerr,      &
                               ls_integral_cfg%ls_setting, &
                               tmp_val(1))
            do ival = 1, size_pert
                val_nuc(2*ival-1) = val_nuc(2*ival-1)+tmp_val(ival)
            end do
            deallocate(tmp_val)
        case default
            ! gets the orders of geometric derivatives, electric dipole perturbations
            ! electric dipole gradient perturbations, magnetic derivatives without LAOs
            ! and magnetic derivatives with LAOs
            call ls_openrsp_get_pert_orders(nuc_num_pert,    &
                                            nuc_pert_labels, &
                                            nuc_pert_orders, &
                                            nuc_order_geo,   &
                                            nuc_order_el,    &
                                            nuc_order_elgr,  &
                                            nuc_order_mag0,  &
                                            nuc_order_mag,   &
                                            ls_integral_cfg%lupri)
            if (nuc_order_mag0/=0 .or. &
                nuc_order_mag/=0) then
                call lsquit('ls_openrsp_get_nuc_contrib>> perturbations not implemented', &
                            ls_integral_cfg%lupri)
            ! calculates the dipole moment contribution from the nuclei
            else if (nuc_order_geo==0 .and. nuc_order_el==1 .and. nuc_order_elgr==0) then
                allocate(tmp_val(size_pert), stat=ierr)
                if (ierr/=0) then
                    call lsquit('ls_openrsp_get_nuc_contrib>> allocate memory for tmp_val', &
                                ls_integral_cfg%lupri)
                end if
                call II_get_nucdip(ls_integral_cfg%ls_setting, &
                                   tmp_val)
                do ival = 1, size_pert
                    val_nuc(2*ival-1) = val_nuc(2*ival-1)+tmp_val(ival)
                end do
                deallocate(tmp_val)
            ! calculates the nuclear contribution to the quadrupole moment
            else if (nuc_order_geo==0 .and. nuc_order_el==0 .and. nuc_order_elgr==1) then
!FIXME
                call lsquit('ls_openrsp_get_nuc_contrib>> redundant -> non-redundant', &
                            ls_integral_cfg%lupri)
                allocate(tmp_val(size_pert), stat=ierr)
                if (ierr/=0) then
                    call lsquit('ls_openrsp_get_nuc_contrib>> allocate memory for tmp_val', &
                                ls_integral_cfg%lupri)
                end if
                call II_get_nuc_Quad(tmp_val,                    &
                                     ls_integral_cfg%ls_setting, &
                                     ls_integral_cfg%lupri,      &
                                     ls_integral_cfg%luerr)
                do ival = 1, size_pert
                    val_nuc(2*ival-1) = val_nuc(2*ival-1)+tmp_val(ival)
                end do
                deallocate(tmp_val)
            ! calculates the nuclear-nuclear contribution to the molecular gradient
            else if (nuc_order_geo/=0 .and. nuc_order_el==0 .and. nuc_order_elgr==0) then
                allocate(tmp_val(size_pert), stat=ierr)
                if (ierr/=0) then
                    call lsquit('ls_openrsp_get_nuc_contrib>> allocate memory for tmp_val', &
                                ls_integral_cfg%lupri)
                end if
                call II_get_nn_gradient(tmp_val,                    &
                                        ls_integral_cfg%ls_setting, &
                                        ls_integral_cfg%lupri,      &
                                        ls_integral_cfg%luerr)
                do ival = 1, size_pert
                    val_nuc(2*ival-1) = val_nuc(2*ival-1)+tmp_val(ival)
                end do
                deallocate(tmp_val)
            else if (nuc_order_geo/=0 .and. nuc_order_el==1 .and. nuc_order_elgr==0) then
                call lsquit('ls_openrsp_get_nuc_contrib>> geo. dipople not implemented', &
                            ls_integral_cfg%lupri)
            else if (nuc_order_geo/=0 .and. nuc_order_el==0 .and. nuc_order_elgr==1) then
                call lsquit('ls_openrsp_get_nuc_contrib>> geo. quadrupole not implemented', &
                            ls_integral_cfg%lupri)
            end if
        end select
        return
    end subroutine ls_openrsp_get_nuc_contrib

    ! callback subroutine of integral matrices of (derivatives of) overlap operator
    subroutine ls_openrsp_overlap_mat(bra_num_pert,     &
                                      bra_pert_labels,  &
                                      bra_pert_orders,  &
                                      ket_num_pert,     &
                                      ket_pert_labels,  &
                                      ket_pert_orders,  &
                                      oper_num_pert,    &
                                      oper_pert_labels, &
                                      oper_pert_orders, &
                                      len_ctx,          &
                                      user_ctx,         &
                                      num_int,          &
                                      val_int)
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,   &
                                     mat_daxpy,  &
                                     mat_free
        use IntegralInterfaceMOD, only: II_get_overlap
        integer(kind=INTK), intent(in) :: bra_num_pert
        integer(kind=INTK), intent(in) :: bra_pert_labels(bra_num_pert)
        integer(kind=INTK), intent(in) :: bra_pert_orders(bra_num_pert)
        integer(kind=INTK), intent(in) :: ket_num_pert
        integer(kind=INTK), intent(in) :: ket_pert_labels(ket_num_pert)
        integer(kind=INTK), intent(in) :: ket_pert_orders(ket_num_pert)
        integer(kind=INTK), intent(in) :: oper_num_pert
        integer(kind=INTK), intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in) :: oper_pert_orders(oper_num_pert)
        integer(kind=INTK), intent(in) :: len_ctx
        character(len=1), intent(in) :: user_ctx(len_ctx)
        integer(kind=INTK), intent(in) :: num_int
        type(QcMat), intent(inout) :: val_int(num_int)
        ! configuration of integrals
        type(openrsp_integral_cfg_t) :: ls_integral_cfg
        ! orders of geometric derivatives
        integer(kind=INTK) bra_order_geo, ket_order_geo, oper_order_geo
        ! orders of magnetic derivatives
        integer(kind=INTK) bra_order_mag, ket_order_mag, oper_order_mag
        ! order of electric dipole perturbations
        integer(kind=INTK) oper_order_el
        ! order of electric dipole gradient perturbations
        integer(kind=INTK) oper_order_elgr
        ! order of magnetic derivatives without LAOs
        integer(kind=INTK) oper_order_mag0
        ! matrix pointer to the integral matrices
        type(Matrix), pointer :: ptr_val_int, tmp_val_int(:)
        ! incremental recorder
        integer(kind=INTK) imat, jmat
        ! error information
        integer(kind=4) ierr
        ! gets configuration of integrals
        ls_integral_cfg = transfer(user_ctx, ls_integral_cfg)
        select case (bra_num_pert)
        case (0)
            select case (ket_num_pert)
            case (0)
                select case (oper_num_pert)
                ! overlap integrals
                case (0)
                    ! calculates overlap integrals
                    call mem_alloc(tmp_val_int, 1)
                    call mat_init(tmp_val_int(1),        &
                                  ls_integral_cfg%nbast, &
                                  ls_integral_cfg%nbast)
                    call II_get_overlap(ls_integral_cfg%lupri,      &
                                        ls_integral_cfg%luerr,      &
                                        ls_integral_cfg%ls_setting, &
                                        tmp_val_int(1))
                    ! converts QcMat to LSDALTON Matrix type
                    call ls_qcmatrix_get_host_mat(val_int(1), QREALMAT, ptr_val_int)
                    ! adds the overlap integrals
                    call mat_daxpy(1.0_realk, tmp_val_int(1), ptr_val_int)
                    ! cleans up
                    call mat_free(tmp_val_int(1))
                    call mem_dealloc(tmp_val_int)
                case default
                    ! gets the orders of geometric derivatives, electric dipole perturbations
                    ! electric dipole gradient perturbations, magnetic derivatives without LAOs
                    ! and magnetic derivatives with LAOs
                    call ls_openrsp_get_pert_orders(oper_num_pert,    &
                                                    oper_pert_labels, &
                                                    oper_pert_orders, &
                                                    oper_order_geo,   &
                                                    oper_order_el,    &
                                                    oper_order_elgr,  &
                                                    oper_order_mag0,  &
                                                    oper_order_mag,   &
                                                    ls_integral_cfg%lupri) 
                    if (oper_order_el==0 .and.   &
                        oper_order_elgr==0 .and. &
                        oper_order_mag0==0) then
                        ! MaR: Begin new geo. deriv. handling
                        if (oper_order_geo/=0 .and. oper_order_mag==0) then
                            call mem_alloc(tmp_val_int, num_int)
                            do imat = 1, num_int
                                call mat_init(tmp_val_int(imat),     &
                                              ls_integral_cfg%nbast, &
                                              ls_integral_cfg%nbast)
                            end do
                            call II_get_hodi_1el_mat(ls_integral_cfg%lupri,      &
                                                     ls_integral_cfg%luerr,      &
                                                     ls_integral_cfg%ls_setting, &
                                                     tmp_val_int,                &
                                                     'overlap',                  &
                                                     ls_integral_cfg%nbast,      &
                                                     ls_integral_cfg%nbast,      &
                                                     num_int,                    &
                                                     oper_order_geo)
                            jmat = 0
                            do imat = 1, num_int
                                ! converts QcMat to LSDALTON Matrix type
                                call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                              QREALMAT,      &
                                                              ptr_val_int)
                                jmat = jmat+1
                                call mat_daxpy(1.0_realk,         &
                                               tmp_val_int(jmat), &
                                               ptr_val_int)
                            end do
                            ! cleans up
                            do imat = 1, num_int
                                call mat_free(tmp_val_int(imat))
                            end do
                            call mem_dealloc(tmp_val_int)
                            ! MaR: End new geo. deriv. handling
                        else   
                            call lsquit('ls_openrsp_overlap_mat>> derivatives of overlap integrals not implemented', &
                                        ls_integral_cfg%lupri)
                        end if
                    end if
                end select
            ! perturbations on ket center
            case default
                ! gets the orders of geometric derivatives, electric dipole perturbations
                ! electric dipole gradient perturbations, magnetic derivatives without LAOs
                ! and magnetic derivatives with LAOs
                call ls_openrsp_get_pert_orders(ket_num_pert,    &
                                                ket_pert_labels, &
                                                ket_pert_orders, &
                                                ket_order_geo,   &
                                                oper_order_el,   &
                                                oper_order_elgr, &
                                                oper_order_mag0, &
                                                ket_order_mag,   &
                                                ls_integral_cfg%lupri)
                if (oper_order_el==0 .and.   &
                    oper_order_elgr==0 .and. &
                    oper_order_mag0==0) then
                    call lsquit('ls_openrsp_overlap_mat>> derivatives of overlap integrals (ket) not implemented', &
                                ls_integral_cfg%lupri)
                end if
            end select
        ! perturbations on bra center
        case default
            ! gets the orders of geometric derivatives, electric dipole perturbations
            ! electric dipole gradient perturbations, magnetic derivatives without LAOs
            ! and magnetic derivatives with LAOs
            call ls_openrsp_get_pert_orders(bra_num_pert,    &
                                            bra_pert_labels, &
                                            bra_pert_orders, &
                                            bra_order_geo,   &
                                            oper_order_el,   &
                                            oper_order_elgr, &
                                            oper_order_mag0, &
                                            bra_order_mag,   &
                                            ls_integral_cfg%lupri)
            if (oper_order_el==0 .and.   &
                oper_order_elgr==0 .and. &
                oper_order_mag0==0) then
                call lsquit('ls_openrsp_overlap_mat>> derivatives of overlap integrals (bra) not implemented', &
                            ls_integral_cfg%lupri)
            end if
        end select
        return
100     format("ls_openrsp_overlap_mat>> ",8I8)
    end subroutine ls_openrsp_overlap_mat

    ! callback subroutine of expectation values of (derivatives of) overlap operator
    subroutine ls_openrsp_overlap_exp(bra_num_pert,     &
                                      bra_pert_labels,  &
                                      bra_pert_orders,  &
                                      ket_num_pert,     &
                                      ket_pert_labels,  &
                                      ket_pert_orders,  &
                                      oper_num_pert,    &
                                      oper_pert_labels, &
                                      oper_pert_orders, &
                                      num_dens,         &
                                      ao_dens,          &
                                      len_ctx,          &
                                      user_ctx,         &
                                      num_exp,          &
                                      val_exp)
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,   &
                                     mat_assign, &
                                     mat_daxpy,  &
                                     mat_free
        integer(kind=INTK), intent(in) :: bra_num_pert
        integer(kind=INTK), intent(in) :: bra_pert_labels(bra_num_pert)
        integer(kind=INTK), intent(in) :: bra_pert_orders(bra_num_pert)
        integer(kind=INTK), intent(in) :: ket_num_pert
        integer(kind=INTK), intent(in) :: ket_pert_labels(ket_num_pert)
        integer(kind=INTK), intent(in) :: ket_pert_orders(ket_num_pert)
        integer(kind=INTK), intent(in) :: oper_num_pert
        integer(kind=INTK), intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in) :: oper_pert_orders(oper_num_pert)
        integer(kind=INTK), intent(in) :: num_dens
        type(QcMat), intent(in) :: ao_dens(num_dens)
        integer(kind=INTK), intent(in) :: len_ctx
        character(len=1), intent(in) :: user_ctx(len_ctx)
        integer(kind=INTK), intent(in) :: num_exp
        real(kind=realk), intent(inout) :: val_exp(2*num_exp)
        ! temporary results from LSDALTON
        real(kind=realk), allocatable :: tmp_exp(:)
        ! configuration of integrals
        type(openrsp_integral_cfg_t) :: ls_integral_cfg
        ! orders of geometric derivatives
        integer(kind=INTK) bra_order_geo, ket_order_geo, oper_order_geo
        ! orders of magnetic derivatives
        integer(kind=INTK) bra_order_mag, ket_order_mag, oper_order_mag
        ! order of electric dipole perturbations
        integer(kind=INTK) oper_order_el
        ! order of electric dipole gradient perturbations
        integer(kind=INTK) oper_order_elgr
        ! order of magnetic derivatives without LAOs
        integer(kind=INTK) oper_order_mag0
        ! temporary matrix
        type(QcMat) val_int(1)
        ! incremental recorder
        integer(kind=INTK) imat
        ! error information
        integer(kind=4) ierr
        integer i, j, k, n, num_exp_call
        
        ! matrix pointer to the AO density matrices
        type(Matrix), pointer :: ptr_dens
        type(Matrix), pointer :: tmp_dens(:)

        ! gets configuration of integrals
        ls_integral_cfg = transfer(user_ctx, ls_integral_cfg)
        select case (bra_num_pert)
        case (0)
            select case (ket_num_pert)
            case (0)
                select case (oper_num_pert)
                ! overlap integrals
                case (0)
                    ierr = QcMatCreate_f(A=val_int(1))
                    if (ierr/=QSUCCESS) then
                        call lsquit('ls_openrsp_overlap_exp>> call QcMatCreate_f()', &
                                    ls_integral_cfg%lupri)
                    end if
!FIXME: call LSDALTON routine to calculate expectation values
                    call ls_qcmatrix_zero_mat(val_int,               &       
                                              ls_integral_cfg%nbast, &
                                              ls_integral_cfg%nbast)
                    call ls_openrsp_overlap_mat(bra_num_pert,     &
                                                bra_pert_labels,  &
                                                bra_pert_orders,  &
                                                ket_num_pert,     &
                                                ket_pert_labels,  &
                                                ket_pert_orders,  &
                                                oper_num_pert,    &
                                                oper_pert_labels, &
                                                oper_pert_orders, &
                                                len_ctx,          &
                                                user_ctx,         &
                                                1_INTK,           &
                                                val_int)
                    allocate(tmp_exp(2))
                    do imat = 1, num_dens
                        ierr = QcMatGetMatProdTrace_f(A=val_int(1),              &
                                                      B=ao_dens(imat),           &
                                                      op_B=MAT_NO_OPERATION,     &
                                                      num_blocks=NUM_COMPONENTS, &
                                                      trace=tmp_exp)
                        val_exp(2*imat-1:2*imat) = val_exp(2*imat-1:2*imat) &
                                                 + tmp_exp
                        if (ierr/=QSUCCESS) then
                            write(ls_integral_cfg%lupri,100) imat, num_dens
                            call lsquit('ls_openrsp_overlap_exp>> call QcMatGetMatProdTrace_f()', &
                                        ls_integral_cfg%lupri)
                        end if
                    end do
                    ierr = QcMatDestroy_f(A=val_int(1))
                    if (ierr/=QSUCCESS) then
                        call lsquit('ls_openrsp_overlap_exp>> call QcMatDestroy_f()', &
                                    ls_integral_cfg%lupri)
                    end if
                    deallocate(tmp_exp)
                case default
                    ! gets the orders of geometric derivatives, electric dipole perturbations
                    ! electric dipole gradient perturbations, magnetic derivatives without LAOs
                    ! and magnetic derivatives with LAOs
                    call ls_openrsp_get_pert_orders(oper_num_pert,    &
                                                    oper_pert_labels, &
                                                    oper_pert_orders, &
                                                    oper_order_geo,   &
                                                    oper_order_el,    &
                                                    oper_order_elgr,  &
                                                    oper_order_mag0,  &
                                                    oper_order_mag,   &
                                                    ls_integral_cfg%lupri)
                    if (oper_order_el==0 .and.   &
                        oper_order_elgr==0 .and. &
                        oper_order_mag0==0) then
                        ! MaR: Begin new geo. deriv. handling
                        if (oper_order_geo/=0 .and. oper_order_mag==0) then
                            ! Set up the call
                            call mem_alloc(tmp_dens, num_dens)
                            do imat = 1, num_dens
                                call mat_init(tmp_dens(imat),        &
                                              ls_integral_cfg%nbast, &
                                              ls_integral_cfg%nbast)
                            end do
                            ! MaR: Using only num_var dens
                            do imat = 1, num_dens
                                call ls_qcmatrix_get_host_mat(ao_dens(imat), &
                                                              QREALMAT,      &
                                                              ptr_dens)
                                call mat_assign(tmp_dens(imat), ptr_dens)
                            end do                    
                            ! Make the call
                            if (oper_order_geo == 2) then
                                allocate(tmp_exp(num_exp*2))
                                num_exp_call = num_exp*2
                            else
                                allocate(tmp_exp(num_exp))
                                num_exp_call = num_exp
                            end if
                            tmp_exp = 0.0_realk
                            call II_get_hodi_1el_contract(ls_integral_cfg%lupri,      &
                                                          ls_integral_cfg%luerr,      &
                                                          ls_integral_cfg%ls_setting, &
                                                          tmp_exp,                    &
                                                          tmp_dens,                   &
                                                          num_dens,                   &
                                                          'overlap',                  &
                                                          ls_integral_cfg%nbast,      &
                                                          ls_integral_cfg%nbast,      &
                                                          num_exp_call,               &
                                                          oper_order_geo,             &
                                                          .false.)
                            n = int(-0.5+sqrt(0.25+2.0*float(num_exp))+0.0000001)
                            if (oper_order_geo==2) then
                                k = 1
                                do i = 1, n
                                    do j = i, n
                                        val_exp(2*k-1) = val_exp(2*k-1) &
                                                       + tmp_exp(n*(i-1)+j)
                                        k = k+1
                                    end do
                                end do
                            else
                                do k = 1, num_exp
                                    val_exp(2*k-1) = val_exp(2*k-1) &
                                                   + tmp_exp(k) 
                                end do
                            end if
                            ! cleans up
                            do imat = 1, num_dens
                                call mat_free(tmp_dens(imat))
                            end do
                            call mem_dealloc(tmp_dens)
                            deallocate(tmp_exp)
                            ! MaR: End new geo. deriv. handling   
                        else
                            call lsquit('ls_openrsp_overlap_exp>> derivatives of overlap integrals not implemented', &
                                         ls_integral_cfg%lupri)
                        end if
                    end if
                end select
            ! perturbations on ket center
            case default
                ! gets the orders of geometric derivatives, electric dipole perturbations
                ! electric dipole gradient perturbations, magnetic derivatives without LAOs
                ! and magnetic derivatives with LAOs
                call ls_openrsp_get_pert_orders(ket_num_pert,    &
                                                ket_pert_labels, &
                                                ket_pert_orders, &
                                                ket_order_geo,   &
                                                oper_order_el,   &
                                                oper_order_elgr, &
                                                oper_order_mag0, &
                                                ket_order_mag,   &
                                                ls_integral_cfg%lupri)
                if (oper_order_el==0 .and.   &
                    oper_order_elgr==0 .and. &
                    oper_order_mag0==0) then
                    call lsquit('ls_openrsp_overlap_exp>> derivatives of overlap integrals (ket) not implemented', &
                                ls_integral_cfg%lupri)
                end if
            end select
       ! perturbations on bra center
        case default
            ! gets the orders of geometric derivatives, electric dipole perturbations
            ! electric dipole gradient perturbations, magnetic derivatives without LAOs
            ! and magnetic derivatives with LAOs
            call ls_openrsp_get_pert_orders(bra_num_pert,    &
                                            bra_pert_labels, &
                                            bra_pert_orders, &
                                            bra_order_geo,   &
                                            oper_order_el,   &
                                            oper_order_elgr, &
                                            oper_order_mag0, &
                                            bra_order_mag,   &
                                            ls_integral_cfg%lupri)
            if (oper_order_el==0 .and.   &
                oper_order_elgr==0 .and. &
                oper_order_mag0==0) then
                call lsquit('ls_openrsp_overlap_exp>> derivatives of overlap integrals (bra) not implemented', &
                            ls_integral_cfg%lupri)
            end if
        end select
        return
100     format("ls_openrsp_overlap_exp>> ",8I8)
    end subroutine ls_openrsp_overlap_exp

    ! callback subroutine of integral matrices of (derivatives of) one-electron operators
    subroutine ls_openrsp_one_oper_mat(oper_num_pert,    &
                                       oper_pert_labels, &
                                       oper_pert_orders, &
                                       len_ctx,          &
                                       user_ctx,         &
                                       num_int,          &
                                       val_int)
        use lsparameters, only: AORdefault,     &
                                AOempty,        &
                                CARMOMOperator, &
                                RegularSpec,    &
                                ContractedInttype
        use integraloutput_type, only: initIntegralOutputDims
        use ls_Integral_Interface, only: ls_getIntegrals
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,  &
                                     mat_daxpy, &
                                     mat_free
        use TYPEDEF, only: retrieve_output
        integer(kind=INTK), intent(in) :: oper_num_pert
        integer(kind=INTK), intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in) :: oper_pert_orders(oper_num_pert)
        integer(kind=INTK), intent(in) :: len_ctx
        character(len=1), intent(in) :: user_ctx(len_ctx)
        integer(kind=INTK), intent(in) :: num_int
        type(QcMat), intent(inout) :: val_int(num_int)
        ! configuration of integrals
        type(openrsp_integral_cfg_t) :: ls_integral_cfg
        ! order of geometric derivatives
        integer(kind=INTK) oper_order_geo
        ! order of electric dipole perturbations
        integer(kind=INTK) oper_order_el
        ! order of electric dipole gradient perturbations
        integer(kind=INTK) oper_order_elgr
        ! order of magnetic derivatives without LAOs
        integer(kind=INTK) oper_order_mag0
        ! order of magnetic derivatives with LAOs
        integer(kind=INTK) oper_order_mag
        ! temporary matrices
        type(Matrix), pointer :: tmp_int(:), tmp_val_int(:)
        ! matrix pointer to the integrals
        type(Matrix), pointer :: ptr_val_int
        ! incremental recorder
        integer(kind=INTK) imat, jmat
        ! error information
        integer(kind=4) ierr
        ! gets configuration of integrals
        ls_integral_cfg = transfer(user_ctx, ls_integral_cfg)
        select case (oper_num_pert)
        ! one-electron Hamiltonian
        case (0)
            call lsquit('ls_openrsp_one_oper_mat>> one-electron Hamiltonian not implemented', &
                        ls_integral_cfg%lupri)
        case default
            ! gets the orders of geometric derivatives, electric dipole perturbations
            ! electric dipole gradient perturbations, magnetic derivatives without LAOs
            ! and magnetic derivatives with LAOs
            call ls_openrsp_get_pert_orders(oper_num_pert,    &
                                            oper_pert_labels, &
                                            oper_pert_orders, &
                                            oper_order_geo,   &
                                            oper_order_el,    &
                                            oper_order_elgr,  &
                                            oper_order_mag0,  &
                                            oper_order_mag,   &
                                            ls_integral_cfg%lupri)
            if (oper_order_elgr/=0 .or. &
                oper_order_mag0/=0 .or. &
                oper_order_mag/=0) then
                call lsquit('ls_openrsp_one_oper_mat>> perturbations not implemented', &
                            ls_integral_cfg%lupri)
            else
                ! MaR: Begin new geo. deriv. handling
                if (oper_order_geo/=0) then
                    if (oper_order_el==0) then
                        call mem_alloc(tmp_val_int, num_int)
                        do imat = 1, num_int
                           call mat_init(tmp_val_int(imat),     &
                                         ls_integral_cfg%nbast, &
                                         ls_integral_cfg%nbast)
                        end do
                        call II_get_hodi_1el_mat(ls_integral_cfg%lupri,      &
                                                 ls_integral_cfg%luerr,      &
                                                 ls_integral_cfg%ls_setting, &
                                                 tmp_val_int,                &
                                                 'kinetic',                  &
                                                 ls_integral_cfg%nbast,      &
                                                 ls_integral_cfg%nbast,      &
                                                 num_int,                    &
                                                 oper_order_geo)
                        call II_get_hodi_1el_mat(ls_integral_cfg%lupri,      &
                                                 ls_integral_cfg%luerr,      &
                                                 ls_integral_cfg%ls_setting, &
                                                 tmp_val_int,                &
                                                 'nucel',                    &
                                                 ls_integral_cfg%nbast,      &
                                                 ls_integral_cfg%nbast,      &
                                                 num_int,                    &
                                                 oper_order_geo)
                        jmat = 0
                        do imat = 1, num_int
                            ! converts QcMat to LSDALTON Matrix type
                            call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                          QREALMAT,      &
                                                          ptr_val_int)
                            jmat = jmat+1
                            call mat_daxpy(1.0_realk, tmp_val_int(jmat), ptr_val_int)
                        end do
                        ! cleans up
                        do imat = 1, num_int
                            call mat_free(tmp_val_int(imat))
                        end do
                        call mem_dealloc(tmp_val_int)
                        ! MaR: End new geo. deriv. handling
                    else
                        call lsquit('ls_openrsp_one_oper_mat>> geo. deriv. of diplen', &
                                    ls_integral_cfg%lupri)
                    end if
                ! dipole length integrals
                else if (oper_order_el==1) then
                    ! modified from the subroutine II_get_integral() in LSint/Integral_interface.F90
                    !
                    ! set threshold
                    ls_integral_cfg%ls_setting%SCHEME%intTHRESHOLD    &
                        = ls_integral_cfg%ls_setting%SCHEME%THRESHOLD &
                        * ls_integral_cfg%ls_setting%SCHEME%ONEEL_THR
                    call initIntegralOutputDims(ls_integral_cfg%ls_setting%output, &
                                                ls_integral_cfg%nbast,             &
                                                ls_integral_cfg%nbast,             &
                                                1_INTK,                            &
                                                1_INTK,                            &
                                                4_INTK)
                    ls_integral_cfg%ls_setting%SCHEME%CMORDER = 1
                    call ls_getIntegrals(AORdefault,                 &
                                         AORdefault,                 &
                                         AOempty,                    &
                                         AOempty,                    &
                                         CARMOMOperator,             &
                                         RegularSpec,                &
                                         ContractedInttype,          &
                                         ls_integral_cfg%ls_setting, &
                                         ls_integral_cfg%lupri,      &
                                         ls_integral_cfg%luerr)
                    ls_integral_cfg%ls_setting%SCHEME%CMORDER = 0
                    call mem_alloc(tmp_int, 4_INTK)
                    do imat = 1, 4
                        call mat_init(tmp_int(imat),         &
                                      ls_integral_cfg%nbast, &
                                      ls_integral_cfg%nbast)
                    end do
!FIXME: if retrieve_output() accepts type(Matrixp), we can avoid tmp_int
                    call retrieve_output(ls_integral_cfg%lupri,      &
                                         ls_integral_cfg%ls_setting, &
                                         tmp_int,                    &
                                         ls_integral_cfg%ls_setting%IntegralTransformGC)
                    do imat = 1, 3
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(val_int(imat), QREALMAT, ptr_val_int)
                        call mat_daxpy(1.0_realk, tmp_int(imat+1), ptr_val_int)
                    end do
                    do imat = 1, 4
                        call mat_free(tmp_int(imat))
                    end do
                    call mem_dealloc(tmp_int)
                end if
            end if
        end select
        return
100     format("ls_openrsp_one_oper_mat>> ",8I8)
    end subroutine ls_openrsp_one_oper_mat

    ! callback subroutine of expectation values of (derivatives of) one-electron operators
    subroutine ls_openrsp_one_oper_exp(oper_num_pert,    &
                                       oper_pert_labels, &
                                       oper_pert_orders, &
                                       num_dens,         &
                                       ao_dens,          &
                                       len_ctx,          &
                                       user_ctx,         &
                                       num_exp,          &
                                       val_exp)
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,   &
                                     mat_assign, &
                                     mat_daxpy,  &
                                     mat_free
        integer(kind=INTK), intent(in) :: oper_num_pert
        integer(kind=INTK), intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in) :: oper_pert_orders(oper_num_pert)
        integer(kind=INTK), intent(in) :: num_dens
        type(QcMat), intent(in) :: ao_dens(num_dens)
        integer(kind=INTK), intent(in) :: len_ctx
        character(len=1), intent(in) :: user_ctx(len_ctx)
        integer(kind=INTK), intent(in) :: num_exp
        real(kind=realk), intent(inout) :: val_exp(2*num_exp)
        ! temporary results from LSDALTON
        real(kind=realk), allocatable :: tmp_exp(:)
        ! configuration of integrals
        type(openrsp_integral_cfg_t) :: ls_integral_cfg
        ! order of geometric derivatives
        integer(kind=INTK) oper_order_geo
        ! order of electric dipole perturbations
        integer(kind=INTK) oper_order_el
        ! order of electric dipole gradient perturbations
        integer(kind=INTK) oper_order_elgr
        ! order of magnetic derivatives without LAOs
        integer(kind=INTK) oper_order_mag0
        ! order of magnetic derivatives with LAOs
        integer(kind=INTK) oper_order_mag
        ! temporary matrices
        type(QcMat), pointer :: val_int(:)
        ! offset of expectation values
        integer(kind=INTK) offset_exp
        ! incremental recorders
        integer(kind=INTK) imat, idens
        ! error information
        integer(kind=4) ierr
        integer num_exp_call, n, k, i, j
        
        ! matrix pointer to the AO density matrices
        type(Matrix), pointer :: ptr_dens
        type(Matrix), pointer :: tmp_dens(:)

        ! gets configuration of integrals
        ls_integral_cfg = transfer(user_ctx, ls_integral_cfg)
        select case (oper_num_pert)
        ! one-electron Hamiltonian
        case (0)
            call lsquit('ls_openrsp_one_oper_exp>> one-electron Hamiltonian not implemented', &
                        ls_integral_cfg%lupri)
        case default
            ! gets the orders of geometric derivatives, electric dipole perturbations
            ! electric dipole gradient perturbations, magnetic derivatives without LAOs
            ! and magnetic derivatives with LAOs
            call ls_openrsp_get_pert_orders(oper_num_pert,    &
                                            oper_pert_labels, &
                                            oper_pert_orders, &
                                            oper_order_geo,   &
                                            oper_order_el,    &
                                            oper_order_elgr,  &
                                            oper_order_mag0,  &
                                            oper_order_mag,   &
                                            ls_integral_cfg%lupri)
            if (oper_order_elgr/=0 .or. &
                oper_order_mag0/=0 .or. &
                oper_order_mag/=0) then
                call lsquit('ls_openrsp_one_oper_exp>> perturbations not implemented', &
                            ls_integral_cfg%lupri)
            else
                ! MaR: Begin new geo. deriv. handling
                if (oper_order_geo/=0) then
                    if (oper_order_el==0) then
                        ! Set up the call
                        call mem_alloc(tmp_dens, num_dens)
                        do imat = 1, num_dens
                            call mat_init(tmp_dens(imat),        &
                                          ls_integral_cfg%nbast, &
                                          ls_integral_cfg%nbast)
                        end do
                        ! MaR: Using only num_var dens
                        do imat = 1, num_dens
                            call ls_qcmatrix_get_host_mat(ao_dens(imat), &
                                                          QREALMAT,      &
                                                          ptr_dens)
                            call mat_assign(tmp_dens(imat), ptr_dens)
                        end do                    
                        if (oper_order_geo==2) then
                            allocate(tmp_exp(num_exp*2))
                            num_exp_call = num_exp*2
                        else
                            allocate(tmp_exp(num_exp))
                            num_exp_call = num_exp
                        end if
                        tmp_exp = 0.0        
                        ! Make the call
                        call II_get_hodi_1el_contract(ls_integral_cfg%lupri,      &
                                                      ls_integral_cfg%luerr,      &
                                                      ls_integral_cfg%ls_setting, &
                                                      tmp_exp,                    &
                                                      tmp_dens,                   &
                                                      num_dens,                   &
                                                      'nucel',                    &
                                                      ls_integral_cfg%nbast,      &
                                                      ls_integral_cfg%nbast,      &
                                                      num_exp_call,               &
                                                      oper_order_geo,             &
                                                      .false.)
                        n = int(-0.5+sqrt(0.25+2.0*float(num_exp))+0.0000001)
                        if (oper_order_geo==2) then
                            k = 1
                            do i = 1, n
                                do j = i, n
                                    val_exp(2*k-1) = val_exp(2*k-1) &
                                                   + tmp_exp(n*(i-1)+j)
                                    k = k+1
                                end do
                            end do
                        else
                            do k = 1, num_exp
                                val_exp(2*k-1) = val_exp(2*k-1) &
                                               + tmp_exp(k)
                            end do
                        end if
                        tmp_exp = 0.0
                        call II_get_hodi_1el_contract(ls_integral_cfg%lupri,      &
                                                      ls_integral_cfg%luerr,      &
                                                      ls_integral_cfg%ls_setting, &
                                                      tmp_exp,                    &
                                                      tmp_dens,                   &
                                                      num_dens,                   &
                                                      'kinetic',                  &
                                                      ls_integral_cfg%nbast,      &
                                                      ls_integral_cfg%nbast,      &
                                                      num_exp_call,               &
                                                      oper_order_geo,             &
                                                      .false.)
                        if (oper_order_geo==2) then
                            k = 1
                            do i = 1, n
                                do j = i, n
                                    val_exp(2*k-1) = val_exp(2*k-1) &
                                                   + tmp_exp(n*(i-1)+j)
                                    k = k+1
                                end do
                            end do
                        else
                            do k = 1, num_exp
                                val_exp(2*k-1) = val_exp(2*k-1) &
                                               + tmp_exp(k) 
                            end do
                        end if
                        ! cleans up
                        do imat = 1, num_dens
                            call mat_free(tmp_dens(imat))
                        end do
                        call mem_dealloc(tmp_dens)
                        deallocate(tmp_exp)
                        ! MaR: End new geo. deriv. handling            
                    else
                        call lsquit('ls_openrsp_one_oper_exp>> geo. deriv. of diplen', &
                                    ls_integral_cfg%lupri)
                    end if
                ! dipole length integrals
                else if (oper_order_el==1) then
                    allocate(val_int(3))
                    do imat = 1, 3
                        ierr = QcMatCreate_f(A=val_int(imat))
                        if (ierr/=QSUCCESS) then
                            write(ls_integral_cfg%lupri,100) imat
                            call lsquit('ls_openrsp_one_oper_exp>> call QcMatCreate_f()', &
                                        ls_integral_cfg%lupri)
                        end if
                    end do
!FIXME: call LSDALTON routine to calculate expectation values
                    call ls_qcmatrix_zero_mat(val_int,               &
                                              ls_integral_cfg%nbast, &
                                              ls_integral_cfg%nbast)
                    call ls_openrsp_one_oper_mat(oper_num_pert,    &
                                                 oper_pert_labels, &
                                                 oper_pert_orders, &
                                                 len_ctx,          &
                                                 user_ctx,         &
                                                 3_INTK,           &
                                                 val_int)
                    allocate(tmp_exp(2))
                    offset_exp = 0
                    do imat = 1, 3
                        do idens = 1, num_dens
                            ierr = QcMatGetMatProdTrace_f(A=val_int(imat),           &
                                                          B=ao_dens(idens),          &
                                                          op_B=MAT_NO_OPERATION,     &
                                                          num_blocks=NUM_COMPONENTS, &
                                                          trace=tmp_exp)
                            val_exp(offset_exp+2*idens-1:offset_exp+2*idens) = &
                                val_exp(offset_exp+2*idens-1:offset_exp+2*idens)+tmp_exp
                            if (ierr/=QSUCCESS) then
                                write(ls_integral_cfg%lupri,100) idens, num_dens, imat
                                call lsquit('ls_openrsp_one_oper_exp>> call QcMatGetMatProdTrace_f()', &
                                            ls_integral_cfg%lupri)
                            end if
                        end do
                        ierr = QcMatDestroy_f(A=val_int(imat))
                        if (ierr/=QSUCCESS) then
                            write(ls_integral_cfg%lupri,100) imat
                            call lsquit('ls_openrsp_one_oper_exp>> call QcMatDestroy_f()', &
                                        ls_integral_cfg%lupri)
                        end if
                        offset_exp = offset_exp+2*num_dens
                    end do
                    deallocate(tmp_exp)
                end if
            end if
        end select
        return
100     format("ls_openrsp_one_oper_exp>> ",8I8)
    end subroutine ls_openrsp_one_oper_exp

    ! callback subroutine of integral matrices of (derivatives of) two-electron operators
    subroutine ls_openrsp_two_oper_mat(oper_num_pert,    &
                                       oper_pert_labels, &
                                       oper_pert_orders, &
                                       num_dmat,         &
                                       dens_mat,         &
                                       len_ctx,          &
                                       user_ctx,         &
                                       num_int,          &
                                       val_int)
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,   &
                                     mat_assign, &
                                     mat_daxpy,  &
                                     mat_free
        use IntegralInterfaceMOD, only: II_get_Fock_mat
        integer(kind=INTK), intent(in) :: oper_num_pert
        integer(kind=INTK), intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in) :: oper_pert_orders(oper_num_pert)
        integer(kind=INTK), intent(in) :: num_dmat
        type(QcMat), intent(in) :: dens_mat(num_dmat)
        integer(kind=INTK), intent(in) :: len_ctx
        character(len=1), intent(in) :: user_ctx(len_ctx)
        integer(kind=INTK), intent(in) :: num_int
        type(QcMat), intent(inout) :: val_int(num_int)
        
        ! configuration of integrals
        type(openrsp_integral_cfg_t) :: ls_integral_cfg
        ! data type of AO density matrices
        integer(kind=INTK), pointer :: data_type(:)
        ! numbers of real and imaginary AO density matrices
        integer(kind=INTK) num_real_dens, num_imag_dens
        ! matrix pointer to the AO density matrices
        type(Matrix), pointer :: ptr_dens
        ! matrix pointer to the integrals
        type(Matrix), pointer :: ptr_val_int
        ! number of allocated temporary matrices
        integer(kind=INTK) num_alloc_dens
        ! temporary matrices for the AO density matrices
        type(Matrix), pointer :: tmp_dens(:)
        ! temporary matrices for the integrals
        type(Matrix), pointer :: tmp_val_int(:)
        ! order of geometric derivatives
        integer(kind=INTK) oper_order_geo
        ! order of magnetic derivatives with LAOs
        integer(kind=INTK) oper_order_mag
        ! incremental recorders
        integer(kind=INTK) imat, jmat, kmat
        ! error information
        integer(kind=4) ierr
        integer(kind=INTK) oper_order_el, oper_order_elgr, oper_order_mag0

        ! gets configuration of integrals
        ls_integral_cfg = transfer(user_ctx, ls_integral_cfg)
        select case (oper_num_pert)
        ! unperturbed two-electron integrals
        case (0)
            ! we should have \var{num_dmat}==\var{num_int}
            if (num_dmat/=num_int) then
                write(ls_integral_cfg%lupri,100) num_dmat, num_int
                call lsquit('ls_openrsp_two_oper_mat>> incorrect number of integral matrices', &
                            ls_integral_cfg%lupri)
            end if
            ! finds the number of real and imaginary density matrices
            num_real_dens = 0
            num_imag_dens = 0
            allocate(data_type(num_dmat))
            do imat = 1, num_dmat
                ierr = QcMatGetDataType_f(A=dens_mat(imat),              &
                                          num_blocks=NUM_COMPONENTS,     &
                                          idx_block_row=IDX_BLOCKS(1:1), &
                                          idx_block_col=IDX_BLOCKS(2:2), &
                                          data_type=data_type(imat:imat))
                if (ierr/=QSUCCESS) then
                    write(ls_integral_cfg%lupri,100) imat, num_dmat
                    call lsquit('ls_openrsp_two_oper_mat>> call QcMatGetDataType_f()', &
                                ls_integral_cfg%lupri)
                end if
                select case (data_type(imat))
                case (QREALMAT)
                    num_real_dens = num_real_dens+1
                case (QIMAGMAT)
                    num_imag_dens = num_imag_dens+1
                case (QCMPLXMAT)
                    num_real_dens = num_real_dens+1
                    num_imag_dens = num_imag_dens+1
                case default
                    write(ls_integral_cfg%lupri,100) data_type(1), imat, num_dmat
                    call lsquit('ls_openrsp_two_oper_mat>> unsupported data type', &
                                ls_integral_cfg%lupri)
                end select
!FIXME: check the data type of two-electron integrals
                !ierr = QcMatDuplicate_f(A=dens_mat(imat),                   &
                !                        duplicate_option=COPY_PATTERN_ONLY, &
                !                        B=val_int(imat))
                !if (ierr/=QSUCCESS) then
                !    write(ls_integral_cfg%lupri,100) imat, num_dmat
                !    call lsquit('ls_openrsp_two_oper_mat>> call QcMatDuplicate_f()', &
                !                ls_integral_cfg%lupri)
                !end if
            end do
            ! allocates memory for temporary matrices
            num_alloc_dens = max(num_real_dens, num_imag_dens)
            call mem_alloc(tmp_dens, num_alloc_dens)
            call mem_alloc(tmp_val_int, num_alloc_dens)
            do imat = 1, num_alloc_dens
                call mat_init(tmp_dens(imat),        &
                              ls_integral_cfg%nbast, &
                              ls_integral_cfg%nbast)
                call mat_init(tmp_val_int(imat),     &
                              ls_integral_cfg%nbast, &
                              ls_integral_cfg%nbast)
            end do
            if (num_real_dens>0) then
                ! copies the real part of AO density matrices
                jmat = 0
                do imat = 1, num_dmat
                    if (data_type(imat)==QREALMAT .or. data_type(imat)==QCMPLXMAT) then
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(dens_mat(imat), &
                                                      QREALMAT,       &
                                                      ptr_dens)
                        jmat = jmat+1
                        call mat_assign(tmp_dens(jmat), ptr_dens)
                    end if
                end do
                ! gets the real part of two-electron integrals
!FIXME: if II_get_Fock_mat() accepts type(Matrixp), we can avoid the use of
!FIXME: tmp_LHS_dens and probably tmp_val_int
                call II_get_Fock_mat(ls_integral_cfg%lupri,      &
                                     ls_integral_cfg%luerr,      &
                                     ls_integral_cfg%ls_setting, &
                                     tmp_dens,                   &
                                     .false.,                    &
                                     tmp_val_int,                &
                                     num_real_dens,              &
                                     .false.)
                ! adds the real part of two-electron integrals
                jmat = 0
                do imat = 1, num_dmat
                    if (data_type(imat)==QREALMAT .or. data_type(imat)==QCMPLXMAT) then
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                      QREALMAT,      &
                                                      ptr_val_int)
                        jmat = jmat+1
                        call mat_daxpy(1.0_realk, tmp_val_int(jmat), ptr_val_int)
                    end if
                end do
            end if
            if (num_imag_dens>0) then
                ! copies the imaginary part of AO density matrices
                jmat = 0
                do imat = 1, num_dmat
                    if (data_type(imat)==QIMAGMAT .or. data_type(imat)==QCMPLXMAT) then
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(dens_mat(imat), &
                                                      QIMAGMAT,       &
                                                      ptr_dens)
                        jmat = jmat+1
                        call mat_assign(tmp_dens(jmat), ptr_dens)
                    end if
                end do
                ! gets the imaginary part of two-electron integrals
                call II_get_Fock_mat(ls_integral_cfg%lupri,      &
                                     ls_integral_cfg%luerr,      &
                                     ls_integral_cfg%ls_setting, &
                                     tmp_dens,                   &
                                     .false.,                    &
                                     tmp_val_int,                &
                                     num_imag_dens,              &
                                     .false.)
                ! adds the imaginary part of two-electron integrals
                jmat = 0
                do imat = 1, num_dmat
                    if (data_type(imat)==QIMAGMAT .or. data_type(imat)==QCMPLXMAT) then
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                      QIMAGMAT,      &
                                                      ptr_val_int)
                        jmat = jmat+1
                        call mat_daxpy(1.0_realk, tmp_val_int(jmat), ptr_val_int)
                    end if
                end do
            end if
            ! cleans up
            do imat = 1, num_alloc_dens
                call mat_free(tmp_dens(imat))
                call mat_free(tmp_val_int(imat))
            end do
            call mem_dealloc(tmp_dens)
            call mem_dealloc(tmp_val_int)
            deallocate(data_type)
            nullify(data_type)
        case default
            ! gets the orders of geometric derivatives, electric dipole perturbations
            ! electric dipole gradient perturbations, magnetic derivatives without LAOs
            ! and magnetic derivatives with LAOs
            call ls_openrsp_get_pert_orders(oper_num_pert,    &
                                            oper_pert_labels, &
                                            oper_pert_orders, &
                                            oper_order_geo,   &
                                            oper_order_el,    &
                                            oper_order_elgr,  &
                                            oper_order_mag0,  &
                                            oper_order_mag,   &
                                            ls_integral_cfg%lupri)
            if (oper_order_el==0 .and. oper_order_elgr==0 .and. oper_order_mag0==0) then
                ! MaR: Begin new geo. deriv. handling
                if (oper_order_geo/=0 .and. oper_order_mag==0) then
                    ! MaR: Copied from "zero perturbations" case above
                    ! Much of these preliminaries should probably be put in a separate routine
                    !
                    ! we should have \var{num_dmat}==\var{num_int}
                    ! MaR: I don't think that holds if more than zero perturbations, so commented out
!                     if (num_dmat/=num_int) then
!                        write(ls_integral_cfg%lupri,100) num_dmat, num_int
!                        call lsquit('ls_openrsp_two_oper_mat>> incorrect number of integral matrices', &
!                                    ls_integral_cfg%lupri)
!                     end if
                    ! finds the number of real and imaginary density matrices
                    num_real_dens = 0
                    num_imag_dens = 0
                    allocate(data_type(num_dmat))
                    do imat = 1, num_dmat
                        ierr = QcMatGetDataType_f(A=dens_mat(imat),              &
                                                  num_blocks=NUM_COMPONENTS,     &
                                                  idx_block_row=IDX_BLOCKS(1:1), &
                                                  idx_block_col=IDX_BLOCKS(2:2), &
                                                  data_type=data_type(imat:imat))
                        if (ierr/=QSUCCESS) then
                            write(ls_integral_cfg%lupri,100) imat, num_dmat
                            call lsquit('ls_openrsp_two_oper_mat>> call QcMatGetDataType_f()', &
                                        ls_integral_cfg%lupri)
                        end if
                        select case (data_type(imat))
                        case (QREALMAT)
                            num_real_dens = num_real_dens+1
                        case (QIMAGMAT)
                            num_imag_dens = num_imag_dens+1
                        case (QCMPLXMAT)
                            num_real_dens = num_real_dens+1
                            num_imag_dens = num_imag_dens+1
                        case default
                            write(ls_integral_cfg%lupri,100) data_type(1), imat, num_dmat
                            call lsquit('ls_openrsp_two_oper_mat>> unsupported data type', &
                                        ls_integral_cfg%lupri)
                        end select
                    end do
                    ! allocates memory for temporary matrices
                    num_alloc_dens = max(num_real_dens, num_imag_dens)
                    call mem_alloc(tmp_dens, num_alloc_dens)
                    call mem_alloc(tmp_val_int, num_int)
                    do imat = 1, num_alloc_dens
                        call mat_init(tmp_dens(imat),        &
                                      ls_integral_cfg%nbast, &
                                      ls_integral_cfg%nbast)
                    end do
                    do imat = 1, num_int
                        call mat_init(tmp_val_int(imat),     &
                                      ls_integral_cfg%nbast, &
                                      ls_integral_cfg%nbast)
                    end do
                    if (num_real_dens>0) then
                        ! copies the real part of AO density matrices
                        jmat = 0
                        do imat = 1, num_dmat
                            if (data_type(imat)==QREALMAT .or. &
                                data_type(imat)==QCMPLXMAT) then
                               ! converts QcMat to LSDALTON Matrix type
                               call ls_qcmatrix_get_host_mat(dens_mat(imat), &
                                                             QREALMAT,       &
                                                             ptr_dens)
                               jmat = jmat+1
                               call mat_assign(tmp_dens(jmat), ptr_dens)
                            end if
                        end do                    
                        ! gets the real part of two-electron integrals
!FIXME: if II_get_Fock_mat() accepts type(Matrixp), we can avoid the use of
!FIXME: tmp_dens and probably tmp_val_int''
!FIXME (MaR): Add contributions together instead of overwriting
                        call II_get_hodi_eri_contract1(ls_integral_cfg%lupri,      &
                                                       ls_integral_cfg%luerr,      &
                                                       ls_integral_cfg%ls_setting, &
                                                       tmp_val_int,                &
                                                       tmp_dens,                   &
                                                       num_real_dens,              &
                                                       3,                          &
                                                       4,                          &
                                                       ls_integral_cfg%nbast,      &
                                                       ls_integral_cfg%nbast,      &
                                                       ls_integral_cfg%nbast,      &
                                                       ls_integral_cfg%nbast,      &
                                                       num_int,                    &
                                                       oper_order_geo,             &
                                                       .false.)
                        ! adds the real part of two-electron integrals
                        jmat = 0
                        do imat = 1, num_int
                            if (data_type(imat)==QREALMAT .or. &
                                data_type(imat)==QCMPLXMAT) then
                                ! converts QcMat to LSDALTON Matrix type
                                call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                              QREALMAT,      &
                                                              ptr_val_int)
                                jmat = jmat+1
                                call mat_daxpy(1.0_realk,         &
                                               tmp_val_int(jmat), &
                                               ptr_val_int)
                            end if
                        end do
                        call II_get_hodi_eri_contract1(ls_integral_cfg%lupri,      &
                                                       ls_integral_cfg%luerr,      &
                                                       ls_integral_cfg%ls_setting, &
                                                       tmp_val_int,                &
                                                       tmp_dens,                   &
                                                       num_real_dens,              &
                                                       2,                          &
                                                       4,                          &
                                                       ls_integral_cfg%nbast,      &
                                                       ls_integral_cfg%nbast,      &
                                                       ls_integral_cfg%nbast,      &
                                                       ls_integral_cfg%nbast,      &
                                                       num_int,                    &
                                                       oper_order_geo,             &
                                                       .false.)
                        ! adds the real part of two-electron integrals
                        jmat = 0
                        do imat = 1, num_int
                            if (data_type(imat)==QREALMAT .or. &
                                data_type(imat)==QCMPLXMAT) then
                                ! converts QcMat to LSDALTON Matrix type
                                call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                              QREALMAT,      &
                                                              ptr_val_int)
                                jmat = jmat+1
                                ! II_get_hodi_eri_contract1() returns exchange integrals with opposite sign
                                call mat_daxpy(-0.5_realk,        &
                                               tmp_val_int(jmat), &
                                               ptr_val_int)
                            end if
                        end do
                    end if
                    if (num_imag_dens>0) then
                        ! copies the imaginary part of AO density matrices
                        jmat = 0
                        do imat = 1, num_dmat
                            if (data_type(imat)==QIMAGMAT .or. &
                                data_type(imat)==QCMPLXMAT) then
                                ! converts QcMat to LSDALTON Matrix type
                                call ls_qcmatrix_get_host_mat(dens_mat(imat), &
                                                              QIMAGMAT,       &
                                                              ptr_dens)
                                jmat = jmat+1
                                call mat_assign(tmp_dens(jmat), ptr_dens)
                            end if
                        end do
                        ! gets the imaginary part of two-electron integrals
                        !FIXME (MaR): Add contributions together instead of overwriting
                        call II_get_hodi_eri_contract1(ls_integral_cfg%lupri,      &
                                                       ls_integral_cfg%luerr,      &
                                                       ls_integral_cfg%ls_setting, &
                                                       tmp_val_int,                &
                                                       tmp_dens,                   &
                                                       num_imag_dens,              &
                                                       3,                          &
                                                       4,                          &
                                                       ls_integral_cfg%nbast,      &
                                                       ls_integral_cfg%nbast,      &
                                                       ls_integral_cfg%nbast,      &
                                                       ls_integral_cfg%nbast,      &
                                                       num_int,                    &
                                                       oper_order_geo,             &
                                                       .false.)
                        ! adds the imaginary part of two-electron integrals
                        jmat = 0
                        do imat = 1, num_int
                            if (data_type(imat)==QIMAGMAT .or. &
                                data_type(imat)==QCMPLXMAT) then
                                ! converts QcMat to LSDALTON Matrix type
                                call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                              QIMAGMAT,      &
                                                              ptr_val_int)
                                jmat = jmat+1
                                call mat_daxpy(1.0_realk,         &
                                               tmp_val_int(jmat), &
                                               ptr_val_int)
                            end if
                        end do
                        call II_get_hodi_eri_contract1(ls_integral_cfg%lupri,      &
                                                       ls_integral_cfg%luerr,      &
                                                       ls_integral_cfg%ls_setting, &
                                                       tmp_val_int,                &
                                                       tmp_dens,                   &
                                                       num_imag_dens,              &
                                                       2,                          &
                                                       4,                          &
                                                       ls_integral_cfg%nbast,      &
                                                       ls_integral_cfg%nbast,      &
                                                       ls_integral_cfg%nbast,      &
                                                       ls_integral_cfg%nbast,      &
                                                       num_int,                    &
                                                       oper_order_geo,             &
                                                       .false.)
                        ! adds the imaginary part of two-electron integrals
                        jmat = 0
                        do imat = 1, num_int
                            if (data_type(imat)==QIMAGMAT .or. &
                                data_type(imat)==QCMPLXMAT) then
                                ! converts QcMat to LSDALTON Matrix type
                                call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                              QIMAGMAT,      &
                                                              ptr_val_int)
                                jmat = jmat+1
                                ! II_get_hodi_eri_contract1() returns exchange integrals with opposite sign
                                call mat_daxpy(-0.5_realk,        &
                                               tmp_val_int(jmat), &
                                               ptr_val_int)
                            end if
                        end do
                    end if
                    ! cleans up
                    do imat = 1, num_alloc_dens
                        call mat_free(tmp_dens(imat))
                    end do
                    do imat = 1, num_int
                        call mat_free(tmp_val_int(imat))
                    end do
                    call mem_dealloc(tmp_dens)
                    call mem_dealloc(tmp_val_int)
                    deallocate(data_type)
                    nullify(data_type)
                    ! MaR: End new geo. deriv. handling            
                else
                    call lsquit('ls_openrsp_two_oper_mat>> perturbations not implemented', &
                                ls_integral_cfg%lupri)
                end if
            end if
        end select
        return
100     format("ls_openrsp_two_oper_mat>> ",8I8)
    end subroutine ls_openrsp_two_oper_mat

    ! callback subroutine of expectation values of (derivatives of) two-electron operators
    subroutine ls_openrsp_two_oper_exp(oper_num_pert,    &
                                       oper_pert_labels, &
                                       oper_pert_orders, &
                                       dmat_len_tuple,   &
                                       num_LHS_dmat,     &
                                       LHS_dens_mat,     &
                                       num_RHS_dmat,     &
                                       RHS_dens_mat,     &
                                       len_ctx,          &
                                       user_ctx,         &
                                       num_exp,          &
                                       val_exp)
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,   &
                                     mat_assign, &
                                     mat_free
        integer(kind=INTK), intent(in) :: oper_num_pert
        integer(kind=INTK), intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in) :: oper_pert_orders(oper_num_pert)
        integer(kind=INTK), intent(in) :: dmat_len_tuple
        integer(kind=INTK), intent(in) :: num_LHS_dmat(dmat_len_tuple)
        type(QcMat), intent(in) :: LHS_dens_mat(sum(num_LHS_dmat))
        integer(kind=INTK), intent(in) :: num_RHS_dmat(dmat_len_tuple)
        type(QcMat), intent(in) :: RHS_dens_mat(sum(num_RHS_dmat))
        integer(kind=INTK), intent(in) :: len_ctx
        character(len=1), intent(in) :: user_ctx(len_ctx)
        integer(kind=INTK), intent(in) :: num_exp
        real(kind=realk), intent(inout) :: val_exp(2*num_exp)
        ! temporary results from LSDALTON
        real(kind=realk), allocatable :: tmp_exp(:)
        ! configuration of integrals
        type(openrsp_integral_cfg_t) :: ls_integral_cfg
        ! temporary matrices
        type(QcMat), pointer :: val_int(:)
        ! order of geometric derivatives
        integer(kind=INTK) oper_order_geo
        ! order of magnetic derivatives with LAOs
        integer(kind=INTK) oper_order_mag
        ! offset of expectation values
        integer(kind=INTK) offset_exp
        ! incremental recorders
        integer(kind=INTK) imat, idens
        ! error information
        integer(kind=4) ierr
        integer(kind=INTK) i, oper_order_el, oper_order_elgr, oper_order_mag0, j, k, n, num_exp_call
        ! gets configuration of integrals
        
        ! matrix pointer to the AO density matrices
        type(Matrix), pointer :: ptr_LHS_dens, ptr_RHS_dens
        ! temporary matrices for the AO density matrices
        type(Matrix), pointer :: tmp_LHS_dens(:), tmp_RHS_dens(:)
        
        ls_integral_cfg = transfer(user_ctx, ls_integral_cfg)
        select case (oper_num_pert)
        ! unperturbed two-electron integrals
        case (0)
            allocate(val_int(sum(num_LHS_dmat)))
            do imat = 1, sum(num_LHS_dmat)
                ierr = QcMatCreate_f(A=val_int(imat))
                if (ierr/=QSUCCESS) then
                    write(ls_integral_cfg%lupri,100) imat, sum(num_LHS_dmat)
                    call lsquit('ls_openrsp_two_oper_exp>> call QcMatCreate_f()', &
                                ls_integral_cfg%lupri)
                end if
            end do
!FIXME: call LSDALTON routine to calculate expectation values
            call ls_qcmatrix_zero_mat(val_int,               &
                                      ls_integral_cfg%nbast, &
                                      ls_integral_cfg%nbast)
            call ls_openrsp_two_oper_mat(oper_num_pert,     &
                                         oper_pert_labels,  &
                                         oper_pert_orders,  &
                                         sum(num_LHS_dmat), &
                                         LHS_dens_mat,      &
                                         len_ctx,           &
                                         user_ctx,          &
                                         sum(num_LHS_dmat), &
                                         val_int)
            allocate(tmp_exp(2))
            offset_exp = 0
            do imat = 1, sum(num_LHS_dmat)
                do idens = 1, sum(num_RHS_dmat)
                    ierr = QcMatGetMatProdTrace_f(A=val_int(imat),           &
                                                  B=RHS_dens_mat(idens),     &
                                                  op_B=MAT_NO_OPERATION,     &
                                                  num_blocks=NUM_COMPONENTS, &
                                                  trace=tmp_exp)
                    val_exp(offset_exp+2*idens-1:offset_exp+2*idens) = &
                        val_exp(offset_exp+2*idens-1:offset_exp+2*idens)+tmp_exp
                    if (ierr/=QSUCCESS) then
                        write(ls_integral_cfg%lupri,100) idens,             &
                                                         sum(num_RHS_dmat), &
                                                         imat,              &
                                                         sum(num_LHS_dmat)
                        call lsquit('ls_openrsp_two_oper_exp>> call QcMatGetMatProdTrace_f()', &
                                    ls_integral_cfg%lupri)
                    end if
                end do
                ierr = QcMatDestroy_f(A=val_int(imat))
                if (ierr/=QSUCCESS) then
                    write(ls_integral_cfg%lupri,100) imat, sum(num_LHS_dmat)
                    call lsquit('ls_openrsp_two_oper_exp>> call QcMatDestroy_f()', &
                                ls_integral_cfg%lupri)
                end if
                offset_exp = offset_exp+2*sum(num_RHS_dmat)
            end do
            deallocate(tmp_exp)
        case default
            ! gets the orders of geometric derivatives, electric dipole perturbations
            ! electric dipole gradient perturbations, magnetic derivatives without LAOs
            ! and magnetic derivatives with LAOs
            call ls_openrsp_get_pert_orders(oper_num_pert,    &
                                            oper_pert_labels, &
                                            oper_pert_orders, &
                                            oper_order_geo,   &
                                            oper_order_el,    &
                                            oper_order_elgr,  &
                                            oper_order_mag0,  &
                                            oper_order_mag,   &
                                            ls_integral_cfg%lupri)
            if (oper_order_el==0 .and. oper_order_elgr==0 .and. oper_order_mag0==0) then
                ! MaR: Begin new geo. deriv. handling
                if (oper_order_geo/=0 .and. oper_order_mag==0) then
                    ! Set up the call
                    call mem_alloc(tmp_LHS_dens, sum(num_LHS_dmat))
                    call mem_alloc(tmp_RHS_dens, sum(num_RHS_dmat))
                    do imat = 1, sum(num_LHS_dmat)
                        call mat_init(tmp_LHS_dens(imat),    &
                                      ls_integral_cfg%nbast, &
                                      ls_integral_cfg%nbast)
                    end do
                    do imat = 1, sum(num_RHS_dmat)
                        call mat_init(tmp_RHS_dens(imat),    &
                                      ls_integral_cfg%nbast, &
                                      ls_integral_cfg%nbast)
                    end do
                    ! MaR: See fixme at start of routine concerning num_LHS_dmat and num_RHS_dmat: Using only num_var dens
                    do imat = 1, sum(num_LHS_dmat)
                          call ls_qcmatrix_get_host_mat(LHS_dens_mat(imat), &
                                                        QREALMAT,           &
                                                        ptr_LHS_dens)
                          call mat_assign(tmp_LHS_dens(imat), ptr_LHS_dens)
                    end do                    
                    do imat = 1, sum(num_RHS_dmat)
                          call ls_qcmatrix_get_host_mat(RHS_dens_mat(imat), &
                                                        QREALMAT,           &
                                                        ptr_RHS_dens)
                          call mat_assign(tmp_RHS_dens(imat), ptr_RHS_dens)
                    end do                    
!FIXME: if II_get_Fock_mat() accepts type(Matrixp), we can avoid the use of
!FIXME: tmp_LHS_dens and tmp_RHS_dens''
                    if (oper_order_geo == 2) then
                        allocate(tmp_exp(num_exp*2))
                        num_exp_call = num_exp*2
                    else
                        allocate(tmp_exp(num_exp))
                        num_exp_call = num_exp
                    end if
                    tmp_exp = 0.0_realk
                    ! Make the call
                    if (sum(num_LHS_dmat)/=sum(num_RHS_dmat)) then
                        call lsquit('ls_openrsp_two_oper_exp>> diff. LHS and RHS dens.', &
                                    ls_integral_cfg%lupri)
                    end if
                    call II_get_hodi_eri_contract2(ls_integral_cfg%lupri,      &
                                                   ls_integral_cfg%luerr,      &
                                                   ls_integral_cfg%ls_setting, &
                                                   tmp_exp,                    &
                                                   tmp_LHS_dens,               &
                                                   tmp_RHS_dens,               &
!FIXME: density matrix with different size!
                                                   sum(num_LHS_dmat),          &
                                                   1,                          &
                                                   2,                          &
                                                   3,                          &
                                                   4 ,                         &
                                                   ls_integral_cfg%nbast,      &
                                                   ls_integral_cfg%nbast,      &
                                                   ls_integral_cfg%nbast,      &
                                                   ls_integral_cfg%nbast,      &
                                                   num_exp_call,               &
                                                   oper_order_geo,             &
                                                   .false.)
                    n = int(-0.5+sqrt(0.25+2.0*float(num_exp))+0.0000001)
                    if (oper_order_geo==2) then
                        k = 1
                        do i = 1, n
                            do j = i, n
                                val_exp(2*k-1) = val_exp(2*k-1) &
                                               + tmp_exp(n*(i-1)+j)
                                k = k+1
                            end do
                        end do
                    else
                        do k = 1, num_exp
                            val_exp(2*k-1) = val_exp(2*k-1) &
                                           + tmp_exp(k) 
                        end do
                    end if
                    tmp_exp = 0.0_realk
                    call II_get_hodi_eri_contract2(ls_integral_cfg%lupri,      &
                                                   ls_integral_cfg%luerr,      &
                                                   ls_integral_cfg%ls_setting, &
                                                   tmp_exp,                    &
                                                   tmp_LHS_dens,               &
                                                   tmp_RHS_dens,               &
                                                   sum(num_LHS_dmat),          &
                                                   1,                          &
                                                   3,                          &
                                                   2,                          &
                                                   4,                          &
                                                   ls_integral_cfg%nbast,      &
                                                   ls_integral_cfg%nbast,      &
                                                   ls_integral_cfg%nbast,      &
                                                   ls_integral_cfg%nbast,      &
                                                   num_exp_call,               &
                                                   oper_order_geo,             &
                                                   .false.)
                    if (oper_order_geo==2) then
                        k = 1
                        do i = 1, n
                            do j = i, n
                                ! II_get_hodi_eri_contract1() returns exchange integrals with opposite sign
                                val_exp(2*k-1) = val_exp(2*k-1) &
                                               - 0.5_realk*tmp_exp(n*(i-1)+j)
                                k = k+1
                            end do
                        end do
                    else
                        do k = 1, num_exp
                            ! II_get_hodi_eri_contract1() returns exchange integrals with opposite sign
                            val_exp(2*k-1) = val_exp(2*k-1) &
                                           - 0.5_realk*tmp_exp(k) 
                        end do
                    end if
                    ! cleans up
                    do imat = 1, sum(num_LHS_dmat)
                        call mat_free(tmp_LHS_dens(imat))
                    end do
                    do imat = 1, sum(num_RHS_dmat)
                        call mat_free(tmp_RHS_dens(imat))
                    end do
                    call mem_dealloc(tmp_LHS_dens)
                    call mem_dealloc(tmp_RHS_dens)
                    deallocate(tmp_exp)
 ! MaR: End new geo. deriv. handling
                else
                    call lsquit('ls_openrsp_two_oper_exp>> perturbations not implemented', &
                                ls_integral_cfg%lupri)
                end if
            end if
        end select
        return
100     format("ls_openrsp_two_oper_exp>> ",8I8)
    end subroutine ls_openrsp_two_oper_exp

end module ls_openrsp_callback
