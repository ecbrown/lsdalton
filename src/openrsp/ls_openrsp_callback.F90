!> @file
!> Module containing callback subroutines for OpenRSP library
!> \author Bin Gao and Magnus Ringholm
!> \date 2015-02-20
module ls_openrsp_callback

    use, intrinsic :: iso_c_binding
    use precision, only: INTK, realk
    use Matrix_module, only: Matrix
    use matrix_operations, only: mat_sqnorm2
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
                          QcMatZeroEntries_f,     &
                          QcMatDestroy_f
    use ls_qcmatrix_wrapper, only: NUM_COMPONENTS,       &
                                   IDX_BLOCKS,           &
                                   ls_qcmatrix_zero_mat, &
                                   ls_qcmatrix_get_host_mat
    use ls_openrsp_perturbations

    ! MaR: FIXME: Change next line to add only routines that we will use
    use IntegralInterfaceMOD

    use RSPsolver, only: rsp_molcfg
    use TYPEDEFTYPE, only: LSSETTING

    implicit none

    ! configurations for linear response equation solver
    type, public :: openrsp_solver_cfg_t
        private
        integer nbast
        integer lupri
        type(rsp_molcfg) molcfg
        type(Matrix), pointer :: D
        type(Matrix), pointer :: S
        type(Matrix), pointer :: F
    end type openrsp_solver_cfg_t

    type, public :: openrsp_nucham_cfg_t
        integer lupri
        integer luerr
        integer(kind=INTK) num_atoms
        type(LSSETTING), pointer :: ls_setting
    end type openrsp_nucham_cfg_t

    ! configurations for integral evaluation
    type, public :: openrsp_integral_cfg_t
        integer nbast
        integer lupri
        integer luerr
        integer(kind=INTK) num_atoms
        type(LSSETTING), pointer :: ls_setting
    end type openrsp_integral_cfg_t


!FIXME: leave perturbations and their orders of different integrals here
!FIXME: or put them into ls_openrsp_perturbations.F90?
    ! perturbations that nuclear Hamiltonian depend on
    integer(kind=INTK), parameter, public :: OPENRSP_NUCHAM_NUM_PERT = 5_INTK
    integer(kind=QcPertInt), parameter, public ::                                  &
        OPENRSP_NUCHAM_PERT_LABELS(OPENRSP_NUCHAM_NUM_PERT) = (/OPENRSP_GEO_PERT,  &
                                                                OPENRSP_EL_PERT,   &
                                                                OPENRSP_ELGR_PERT, &
                                                                OPENRSP_MAG0_PERT, &
                                                                OPENRSP_MAG_PERT/)
    integer(kind=INTK), parameter, public ::                             &
        OPENRSP_NUCHAM_PERT_ORDERS(OPENRSP_NUCHAM_NUM_PERT) = (/10_INTK, &
                                                                1_INTK,  &
                                                                1_INTK,  &
                                                                2_INTK,  &  !FIXME: to check
                                                                2_INTK/)
    ! perturbations that overlap integrals depend on
    integer(kind=INTK), parameter, public :: OPENRSP_OVERLAP_NUM_PERT = 2_INTK
    integer(kind=QcPertInt), parameter, public ::                                   &
        OPENRSP_OVERLAP_PERT_LABELS(OPENRSP_OVERLAP_NUM_PERT) = (/OPENRSP_GEO_PERT, &
                                                                  OPENRSP_MAG_PERT/)
    integer(kind=INTK), parameter, public ::                               &
        OPENRSP_OVERLAP_PERT_ORDERS(OPENRSP_OVERLAP_NUM_PERT) = (/10_INTK, &
                                                                  2_INTK/)
    ! perturbations that one-electron operators depend on
    integer(kind=INTK), parameter, public :: OPENRSP_ONEOPER_NUM_PERT = 5_INTK
    integer(kind=QcPertInt), parameter, public ::                                    &
        OPENRSP_ONEOPER_PERT_LABELS(OPENRSP_ONEOPER_NUM_PERT) = (/OPENRSP_GEO_PERT,  &
                                                                  OPENRSP_EL_PERT,   &
                                                                  OPENRSP_ELGR_PERT, &
                                                                  OPENRSP_MAG0_PERT, &
                                                                  OPENRSP_MAG_PERT/)
    integer(kind=INTK), parameter, public ::                               &
        OPENRSP_ONEOPER_PERT_ORDERS(OPENRSP_ONEOPER_NUM_PERT) = (/10_INTK, &
                                                                  1_INTK,  &
                                                                  1_INTK,  &
                                                                  2_INTK,  &  !FIXME: to check
                                                                  2_INTK/)
    ! perturbations that two-electron operators depend on
    integer(kind=INTK), parameter, public :: OPENRSP_TWOOPER_NUM_PERT = 2_INTK
    integer(kind=QcPertInt), parameter, public ::                                   &
        OPENRSP_TWOOPER_PERT_LABELS(OPENRSP_TWOOPER_NUM_PERT) = (/OPENRSP_GEO_PERT, &
                                                                 OPENRSP_MAG_PERT/)
    integer(kind=INTK), parameter, public :: &
        OPENRSP_TWOOPER_PERT_ORDERS(OPENRSP_TWOOPER_NUM_PERT) = (/10_INTK, &
                                                                  2_INTK/)
    ! perturbations that XC functionals depend on
    integer(kind=INTK), parameter, public :: OPENRSP_XCFUN_NUM_PERT = 6_INTK
    integer(kind=QcPertInt), parameter, public ::                                &
        OPENRSP_XCFUN_PERT_LABELS(OPENRSP_XCFUN_NUM_PERT) = (/OPENRSP_NULL_PERT, &
                                                              OPENRSP_GEO_PERT,  &
                                                              OPENRSP_EL_PERT,   &
                                                              OPENRSP_ELGR_PERT, &
                                                              OPENRSP_MAG0_PERT, &
                                                              OPENRSP_MAG_PERT/)
    integer(kind=INTK), parameter, public :: &
        OPENRSP_XCFUN_PERT_ORDERS(OPENRSP_XCFUN_NUM_PERT) = (/1_INTK,  &
                                                              10_INTK, &
                                                              10_INTK, &
                                                              1_INTK,  &
                                                              2_INTK,  &  !FIXME: to check
                                                              2_INTK/)

    ! orders of all LSDalton's defined perturbations from given perturbations of
    ! callback subroutines
    integer(kind=INTK), private :: ls_pert_orders(OPENRSP_NUM_PERT)

    integer, private :: num_atoms_in_mol
    
    public :: ls_openrsp_init_cfg
    public :: ls_openrsp_linear_rsp_solver
    public :: ls_openrsp_get_nuc_contrib
    public :: ls_openrsp_overlap_mat
    public :: ls_openrsp_overlap_exp
    public :: ls_openrsp_one_oper_mat
    public :: ls_openrsp_one_oper_exp
    public :: ls_openrsp_two_oper_mat
    public :: ls_openrsp_two_oper_exp
    public :: ls_openrsp_xc_mat
    public :: ls_openrsp_xc_exp

    contains

    !> \brief Initializes the configurations for callback subroutines
    !> \author Bin Gao
    !> \date 2016-10-19
    !> \param num_atoms Number of atoms
    !> \param nbast Number of basis sets
    !> \param lupri Default print unit
    !> \param luerr Default error print unit
    !> \param ls_setting Integral evaluation settings
    !> \param ls_decomp Contains settings for decomposition and OAO decomposed overlap
    !> \param ls_solver_input General information for response solver
    !> \param F Fock matrix
    !> \param D Density matrix
    !> \param S Overlap matrix
    !> \return ls_rsp_solver_cfg Configurations for linear response equation solver
    !> \return ls_nucham_cfg Configurations for nuclear Hamiltonian (will be removed)
    !> \return ls_integral_cfg Configurations for integral evaluation
    subroutine ls_openrsp_init_cfg(num_atoms,         &
                                   nbast,             &
                                   lupri,             &
                                   luerr,             &
                                   ls_setting,        &
                                   ls_decomp,         &
                                   ls_solver_input,   &
                                   F,                 &
                                   D,                 &
                                   S,                 &
                                   ls_rsp_solver_cfg, &
                                   ls_nucham_cfg,     &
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
        type(DecompItem), intent(in) :: ls_decomp
        type(RSPSOLVERinputitem), intent(in) :: ls_solver_input
        type(Matrix), target, intent(in) :: F
        type(Matrix), target, intent(in) :: D
        type(Matrix), target, intent(in) :: S
        type(openrsp_solver_cfg_t), intent(inout) :: ls_rsp_solver_cfg
        type(openrsp_nucham_cfg_t), intent(inout) :: ls_nucham_cfg
        type(openrsp_integral_cfg_t), intent(inout) :: ls_integral_cfg
        num_atoms_in_mol = num_atoms
        ! sets the configuration for linear response equation/response eigenvalue solvers
        ls_rsp_solver_cfg%nbast = nbast
        ls_rsp_solver_cfg%lupri = lupri
        call init_rsp_molcfg(ls_rsp_solver_cfg%molcfg, &
                             S,                        &
                             num_atoms,                &
                             lupri,                    &
                             luerr,                    &
                             ls_setting,               &
                             ls_decomp,                &
                             ls_solver_input)
        !FIXME: what should be used for the first and last arguments
        call rsp_init(0_INTK, 1_INTK, 1_INTK, 1_INTK, 0_INTK)
        ls_rsp_solver_cfg%F => F
        ls_rsp_solver_cfg%D => D
        ls_rsp_solver_cfg%S => S
        ! for MO preconditioning
        call util_save_MOinfo(F, S, ls_decomp%nocc)
        ! sets the configuration for nuclear Hamiltonian
        ls_nucham_cfg%lupri = lupri
        ls_nucham_cfg%luerr = luerr
        ls_nucham_cfg%num_atoms = num_atoms
        ls_nucham_cfg%ls_setting => ls_setting
        ! sets the configuration for integrals
        ls_integral_cfg%nbast = nbast
        ls_integral_cfg%lupri = lupri
        ls_integral_cfg%luerr = luerr
        ls_integral_cfg%num_atoms = num_atoms
        ls_integral_cfg%ls_setting => ls_setting
    end subroutine ls_openrsp_init_cfg

    !> \brief Callback subroutine of linear response equation solver
    !> \author Bin Gao
    !> \date 2015-02-20
    !> \param num_pert Number of different perturbations on the right-hand side
    !>                 of the linear response equation
    !> \param num_comps Number of components of each perturbation
    !> \param num_freq_sums For each perturbation, number of complex frequency
    !>                      sums on the left-hand side of the linear response
    !>                      equation
    !> \param freq_sums Complex frequency sums on the left-hand side of the
    !>                  linear response equation, the real and imaginary parts
    !>                  of each frequency sum are consecutive in memory
    !> \param RHS_mat Right-hand side matrices
    !> \param user_ctx Contains user-defined callback subroutine context,
    !>                 encoded as type C_PTR
    !> \return X_sol Solved response parameters
    subroutine ls_openrsp_linear_rsp_solver(num_pert,      &
                                            num_comps,     &
                                            num_freq_sums, &
                                            freq_sums,     &
                                            RHS_mat,       &
                                            user_ctx,      &
                                            X_sol)
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,   &
                                     mat_assign, &
                                     mat_scal,   &
                                     mat_free
        use RSPsolver, only: rsp_solver
        integer(kind=INTK), intent(in) :: num_pert
        integer(kind=INTK), intent(in) :: num_comps(num_pert)
        integer(kind=INTK), intent(in) :: num_freq_sums(num_pert)
        real(kind=realk), intent(in) :: freq_sums(2*sum(num_freq_sums))
        type(QcMat), intent(in) :: RHS_mat(dot_product(num_comps,num_freq_sums))
        type(C_PTR), intent(in) :: user_ctx
        type(QcMat), intent(inout) :: X_sol(dot_product(num_comps,num_freq_sums))
        ! configuration of linear response solver
        type(openrsp_solver_cfg_t), pointer :: ls_rsp_solver_cfg
        ! temporary frequency
        real(kind=realk) tmp_freq_sum(2)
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
        integer(kind=INTK) imat, ifreq, offset_freq, ipert, icomp
        ! error information
        integer(kind=4) ierr
        ! gets configuration of the linear response solver
        call c_f_pointer(user_ctx, ls_rsp_solver_cfg)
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
        offset_freq = 0
        do ipert = 1, num_pert
            do icomp = 1, num_comps(ipert)
                do ifreq = 1, num_freq_sums(ipert)
                    imat = imat+1
!FIXME: to implement
!subroutine rsp_complex_solver(molcfg,F,D,S,ngd,GD,EIVAL,ifreq,XSOL,XSOLimg,gd_complex,gdi)
!in LSDALTON/responsesolver/rsp_complex.F90
                    if (abs(freq_sums(offset_freq+2*ifreq))>epsilon(0.0_realk)) then
                        write(ls_rsp_solver_cfg%lupri, 100) ifreq, icomp, ipert
                        call lsquit('ls_openrsp_linear_rsp_solver>> complex frequencies not implemented', &
                                    ls_rsp_solver_cfg%lupri)
                    end if
                    ! destroys previous information of solution matrices if there is
                    ierr = QcMatDuplicate_f(RHS_mat(imat),     &
                                            COPY_PATTERN_ONLY, &
                                            X_sol(imat))
                    if (ierr/=QSUCCESS) then
                        write(ls_rsp_solver_cfg%lupri, 100) imat, ifreq, icomp, ipert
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
                        write(ls_rsp_solver_cfg%lupri,100) imat, ifreq, icomp, ipert
                        call lsquit('ls_openrsp_linear_rsp_solver>> call QcMatGetDataType_f()', &
                                    ls_rsp_solver_cfg%lupri)
                    end if
!FIXME: to implement
                    if (data_type(1)/=QREALMAT) then
                        call lsquit('ls_openrsp_linear_rsp_solver>> only real RHS vector', &
                                    ls_rsp_solver_cfg%lupri)
                    end if
                    ! converts QcMat to LSDALTON Matrix type
                    call ls_qcmatrix_get_host_mat(RHS_mat(imat), &
                                                  data_type(1),  &
                                                  ptr_RHS_mat)
                    call mat_assign(tmp_RHS_mat(1), ptr_RHS_mat)
                    ! calls the solver to solve the linear response equation
                    tmp_freq_sum(1) = freq_sums(offset_freq+2*ifreq-1)
!FIXME: if rsp_solver accepts type(Matrixp), we can then save memory by
!FIXME: avoiding the use of tmp_RHS_mat and tmp_X_sol
                    call rsp_solver(ls_rsp_solver_cfg%molcfg, &
                                    ls_rsp_solver_cfg%D,      &
                                    ls_rsp_solver_cfg%S,      &
                                    ls_rsp_solver_cfg%F,      &
                                    .true.,                   &
                                    1,                        &
                                    tmp_RHS_mat,              &
                                    tmp_freq_sum(1:1),        &
                                    tmp_X_sol)
                    ! According to Andreas that Sonia's response solver,
                    ! when passed an RHS=HDS-SDH returns half of what OpenRSP
                    ! would have expected. It's a linear equation, so we have
                    ! the choice between multiplying the RHS by 2 or the result X.
                    ! Or essentially it means that Sonia's version of the electronic
                    ! Hessian is 2*OpenRSP's
                    call mat_scal(2.0_realk, tmp_X_sol(1))
                    ! copies the solutions back
                    call ls_qcmatrix_get_host_mat(X_sol(imat),  &
                                                  data_type(1), &
                                                  ptr_X_sol)
                    call mat_assign(ptr_X_sol, tmp_X_sol(1))
                end do
            end do
            offset_freq = offset_freq+2*num_freq_sums(ipert)
        end do
        ! cleans up
        call mat_free(tmp_RHS_mat(1))
        call mat_free(tmp_X_sol(1))
        call mem_dealloc(tmp_RHS_mat)
        call mem_dealloc(tmp_X_sol)
        return
100     format("ls_openrsp_linear_rsp_solver>> ",4I8)
    end subroutine ls_openrsp_linear_rsp_solver

    !> \brief Callback subroutine of (derivatives of) nuclear Hamiltonian
    !> \author Bin Gao
    !> \date 2015-02-20
    !> \param nuc_num_pert Number of perturbations on the nuclear Hamiltonian
    !> \param nuc_pert_labels Labels of perturbations on the nuclear Hamiltonian
    !> \param nuc_pert_orders Orders of perturbations on the nuclear Hamiltonian
    !> \param user_ctx Contains user-defined callback subroutine context,
    !>                 encoded as type C_PTR
    !> \param size_pert Size of the perturbations on the nuclear Hamiltonian
    !> \return val_nuc Contribution of the nuclear Hamiltonian to be added
    subroutine ls_openrsp_get_nuc_contrib(nuc_num_pert,    &
                                          nuc_pert_labels, &
                                          nuc_pert_orders, &
                                          user_ctx,        &
                                          size_pert,       &
                                          val_nuc)
        use IntegralInterfaceMOD, only: II_get_nucpot,      &
                                        II_get_nn_gradient, &
                                        II_get_nuc_Quad,    &
                                        II_get_nucdip
        integer(kind=INTK), intent(in) :: nuc_num_pert
        integer(kind=QcPertInt), intent(in) :: nuc_pert_labels(nuc_num_pert)
        integer(kind=INTK), intent(in) :: nuc_pert_orders(nuc_num_pert)
        type(C_PTR), intent(in) :: user_ctx
        integer(kind=INTK), intent(in) :: size_pert
        real(kind=realk), intent(inout) :: val_nuc(2*size_pert)
        ! configuration of nuclear Hamiltonian
        type(openrsp_nucham_cfg_t), pointer :: ls_nucham_cfg
        ! temporary results from LSDALTON
        real(kind=realk), allocatable :: tmp_val(:)
        integer(kind=INTK) ival
        integer(kind=4) ierr
        ! gets configuration of nuclear Hamiltonian
        call c_f_pointer(user_ctx, ls_nucham_cfg)
        select case (nuc_num_pert)
        ! calculates the nuclear repulsion energy contribution
        case (0)
            allocate(tmp_val(size_pert), stat=ierr)
            if (ierr/=0) then
                call lsquit('ls_openrsp_get_nuc_contrib>> allocate memory for tmp_val', &
                            ls_nucham_cfg%lupri)
            end if
            call II_get_nucpot(ls_nucham_cfg%lupri,      &
                               ls_nucham_cfg%luerr,      &
                               ls_nucham_cfg%ls_setting, &
                               tmp_val(1))
            do ival = 1, size_pert
                val_nuc(2*ival-1) = val_nuc(2*ival-1)+tmp_val(ival)
            end do
            deallocate(tmp_val)
        case default
            ! gets orders of all LSDalton's defined perturbations from given perturbations
            call ls_openrsp_get_pert_orders(nuc_num_pert,    &
                                            nuc_pert_labels, &
                                            nuc_pert_orders, &
                                            ls_pert_orders,  &
                                            ls_nucham_cfg%lupri)
            if (ls_pert_orders(OPENRSP_MAG0_PERT)/=0 .or. &
                ls_pert_orders(OPENRSP_MAG_PERT)/=0) then
                call lsquit('ls_openrsp_get_nuc_contrib>> perturbations not implemented', &
                            ls_nucham_cfg%lupri)
            ! calculates the dipole moment contribution from the nuclei
            else if (ls_pert_orders(OPENRSP_EL_PERT)==1 .and. &
                     ls_pert_orders(OPENRSP_ELGR_PERT)==0) then
                if (ls_pert_orders(OPENRSP_GEO_PERT)<=1) then
                    allocate(tmp_val(size_pert), stat=ierr)
                    if (ierr/=0) then
                        call lsquit('ls_openrsp_get_nuc_contrib>> allocate memory for tmp_val', &
                                    ls_nucham_cfg%lupri)
                    end if
                    if (ls_pert_orders(OPENRSP_GEO_PERT)==0) then
                        call II_get_nucdip(ls_nucham_cfg%ls_setting, &
                                           tmp_val)
                        tmp_val = -1.0 * tmp_val
                    else
                        call rsp_nucpot(sum(nuc_pert_orders),                               &
                                        ls_pert_orders(OPENRSP_GEO_PERT),                   &
                                        ls_nucham_cfg%num_atoms,                            &
                                        ls_nucham_cfg%ls_setting,                           &
                                        (/'EL  ','NONE'/),                                  &
                                        3,                                                  &
                                        (/1, 2/), &
                                        size_pert,                                          &
                                        tmp_val)
                    end if
                    do ival = 1, size_pert
                        val_nuc(2*ival-1) = val_nuc(2*ival-1)+tmp_val(ival)
                    end do
                    deallocate(tmp_val)
                end if
            ! calculates the nuclear contribution to the quadrupole moment
            else if (ls_pert_orders(OPENRSP_EL_PERT)==0 .and. &
                     ls_pert_orders(OPENRSP_ELGR_PERT)==1) then
!FIXME
                call lsquit('ls_openrsp_get_nuc_contrib>> redundant -> non-redundant', &
                            ls_nucham_cfg%lupri)
                if (ls_pert_orders(OPENRSP_GEO_PERT)==0) then
                    allocate(tmp_val(size_pert), stat=ierr)
                    if (ierr/=0) then
                        call lsquit('ls_openrsp_get_nuc_contrib>> allocate memory for tmp_val', &
                                    ls_nucham_cfg%lupri)
                    end if
                    call II_get_nuc_Quad(tmp_val,                  &
                                         ls_nucham_cfg%ls_setting, &
                                         ls_nucham_cfg%lupri,      &
                                         ls_nucham_cfg%luerr)
                    do ival = 1, size_pert
                        val_nuc(2*ival-1) = val_nuc(2*ival-1)+tmp_val(ival)
                    end do
                    deallocate(tmp_val)
                else
                    call lsquit('ls_openrsp_get_nuc_contrib>> geo. quadrupole not implemented', &
                                ls_nucham_cfg%lupri)
                end if
            ! calculates the geometric derivatives of nuclear-nuclear contribution
            else if (ls_pert_orders(OPENRSP_GEO_PERT)/=0 .and. &
                     ls_pert_orders(OPENRSP_EL_PERT)==0 .and.  &
                     ls_pert_orders(OPENRSP_ELGR_PERT)==0) then
                allocate(tmp_val(size_pert), stat=ierr)
                if (ierr/=0) then
                    call lsquit('ls_openrsp_get_nuc_contrib>> allocate memory for tmp_val', &
                                ls_nucham_cfg%lupri)
                end if
                ! LSDalton subroutine used for molecular gradient
                if (ls_pert_orders(OPENRSP_GEO_PERT)==1) then
                    call II_get_nn_gradient(tmp_val,                  &
                                            ls_nucham_cfg%ls_setting, &
                                            ls_nucham_cfg%lupri,      &
                                            ls_nucham_cfg%luerr)
                else
                    call rsp_nucpot(sum(nuc_pert_orders),                               &
                                    ls_pert_orders(OPENRSP_GEO_PERT),                   &
                                    ls_nucham_cfg%num_atoms,                            &
                                    ls_nucham_cfg%ls_setting,                           &
                                    (/'NONE','NONE'/),                                  &
                                    1,                                                  &
                                    (/(ival,ival=1,ls_pert_orders(OPENRSP_GEO_PERT))/), &
                                    size_pert,                                          &
                                    tmp_val)
                end if
                do ival = 1, size_pert
                    val_nuc(2*ival-1) = val_nuc(2*ival-1)+tmp_val(ival)
                end do
                deallocate(tmp_val)
            end if
        end select
        return
    end subroutine ls_openrsp_get_nuc_contrib

    !> \brief Callback subroutine of integral matrices of (derivatives of) overlap operator
    !> \author Bin Gao
    !> \date 2015-02-20
    !> \param bra_num_pert Number of perturbations on the bra center
    !> \param bra_pert_labels Labels of perturbations on the bra center
    !> \param bra_pert_orders Orders of perturbations on the bra center
    !> \param ket_num_pert Number of perturbations on the ket center
    !> \param ket_pert_labels Labels of perturbations on the ket center
    !> \param ket_pert_orders Orders of perturbations on the ket center
    !> \param oper_num_pert Number of perturbations on the overlap operator
    !> \param oper_pert_labels Labels of perturbations on the overlap operator
    !> \param oper_pert_orders Orders of perturbations on the overlap operator
    !> \param user_ctx Contains user-defined callback subroutine context,
    !>                 encoded as type C_PTR
    !> \param num_int Number of the integral matrices
    !> \return val_int Integral matrices to be added
    subroutine ls_openrsp_overlap_mat(bra_num_pert,     &
                                      bra_pert_labels,  &
                                      bra_pert_orders,  &
                                      ket_num_pert,     &
                                      ket_pert_labels,  &
                                      ket_pert_orders,  &
                                      oper_num_pert,    &
                                      oper_pert_labels, &
                                      oper_pert_orders, &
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
        integer(kind=QcPertInt), intent(in) :: bra_pert_labels(bra_num_pert)
        integer(kind=INTK), intent(in) :: bra_pert_orders(bra_num_pert)
        integer(kind=INTK), intent(in) :: ket_num_pert
        integer(kind=QcPertInt), intent(in) :: ket_pert_labels(ket_num_pert)
        integer(kind=INTK), intent(in) :: ket_pert_orders(ket_num_pert)
        integer(kind=INTK), intent(in) :: oper_num_pert
        integer(kind=QcPertInt), intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in) :: oper_pert_orders(oper_num_pert)
        type(C_PTR), intent(in) :: user_ctx
        integer(kind=INTK), intent(in) :: num_int
        type(QcMat), intent(inout) :: val_int(num_int)
        ! configuration of integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
        ! orders of all LSDalton's defined perturbations from given perturbations
        ! on the bra and ket centers
        integer(kind=INTK) ls_bra_pert_orders(OPENRSP_NUM_PERT)
        integer(kind=INTK) ls_ket_pert_orders(OPENRSP_NUM_PERT)
        ! matrix pointer to the integral matrices
        type(Matrix), pointer :: ptr_val_int, tmp_val_int(:)
        ! incremental recorder
        integer(kind=INTK) imat, jmat
        ! error information
        integer(kind=4) ierr
        ! gets configuration of integrals
        call c_f_pointer(user_ctx, ls_integral_cfg)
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
                    ! gets orders of all LSDalton's defined perturbations from given perturbations
                    call ls_openrsp_get_pert_orders(oper_num_pert,    &
                                                    oper_pert_labels, &
                                                    oper_pert_orders, &
                                                    ls_pert_orders,   &
                                                    ls_integral_cfg%lupri) 
                    if (ls_pert_orders(OPENRSP_EL_PERT)==0 .and.   &
                        ls_pert_orders(OPENRSP_ELGR_PERT)==0 .and. &
                        ls_pert_orders(OPENRSP_MAG0_PERT)==0) then
                        ! MaR: Begin new geo. deriv. handling
                        if (ls_pert_orders(OPENRSP_GEO_PERT)/=0 .and. &
                            ls_pert_orders(OPENRSP_MAG_PERT)==0) then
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
                                                     1,                          &
                                                     ls_pert_orders(OPENRSP_GEO_PERT))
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
                ! gets orders of all LSDalton's defined perturbations from given perturbations
                call ls_openrsp_get_pert_orders(ket_num_pert,       &
                                                ket_pert_labels,    &
                                                ket_pert_orders,    &
                                                ls_ket_pert_orders, &
                                                ls_integral_cfg%lupri)
                if (ls_ket_pert_orders(OPENRSP_EL_PERT)==0 .and.   &
                    ls_ket_pert_orders(OPENRSP_ELGR_PERT)==0 .and. &
                    ls_ket_pert_orders(OPENRSP_MAG0_PERT)==0) then
                    call lsquit('ls_openrsp_overlap_mat>> derivatives of overlap integrals (ket) not implemented', &
                                ls_integral_cfg%lupri)
                end if
            end select
        ! perturbations on bra center
        case default
            ! gets orders of all LSDalton's defined perturbations from given perturbations
            call ls_openrsp_get_pert_orders(bra_num_pert,       &
                                            bra_pert_labels,    &
                                            bra_pert_orders,    &
                                            ls_bra_pert_orders, &
                                            ls_integral_cfg%lupri)
            if (ls_bra_pert_orders(OPENRSP_EL_PERT)==0 .and.   &
                ls_bra_pert_orders(OPENRSP_ELGR_PERT)==0 .and. &
                ls_bra_pert_orders(OPENRSP_MAG0_PERT)==0) then
                call lsquit('ls_openrsp_overlap_mat>> derivatives of overlap integrals (bra) not implemented', &
                            ls_integral_cfg%lupri)
            end if
        end select
        return
100     format("ls_openrsp_overlap_mat>> ",8I8)
    end subroutine ls_openrsp_overlap_mat

    !> \brief Callback subroutine of expectation values of (derivatives of) overlap operator
    !> \author Bin Gao and Magnus Ringholm
    !> \date 2015-02-20
    !> \param bra_num_pert Number of perturbations on the bra center
    !> \param bra_pert_labels Labels of perturbations on the bra center
    !> \param bra_pert_orders Orders of perturbations on the bra center
    !> \param ket_num_pert Number of perturbations on the ket center
    !> \param ket_pert_labels Labels of perturbations on the ket center
    !> \param ket_pert_orders Orders of perturbations on the ket center
    !> \param oper_num_pert Number of perturbations on the overlap operator
    !> \param oper_pert_labels Labels of perturbations on the overlap operator
    !> \param oper_pert_orders Orders of perturbations on the overlap operator
    !> \param num_dmat Number of atomic orbital based density matrices
    !> \param dens_mat Atomic orbital based density matrices
    !> \param user_ctx Contains user-defined callback subroutine context,
    !>                 encoded as type C_PTR
    !> \param num_exp Number of the expectation values
    !> \return val_exp Expectation values to be added
    subroutine ls_openrsp_overlap_exp(bra_num_pert,     &
                                      bra_pert_labels,  &
                                      bra_pert_orders,  &
                                      ket_num_pert,     &
                                      ket_pert_labels,  &
                                      ket_pert_orders,  &
                                      oper_num_pert,    &
                                      oper_pert_labels, &
                                      oper_pert_orders, &
                                      num_dmat,         &
                                      dens_mat,         &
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
        integer(kind=QcPertInt), intent(in) :: bra_pert_labels(bra_num_pert)
        integer(kind=INTK), intent(in) :: bra_pert_orders(bra_num_pert)
        integer(kind=INTK), intent(in) :: ket_num_pert
        integer(kind=QcPertInt), intent(in) :: ket_pert_labels(ket_num_pert)
        integer(kind=INTK), intent(in) :: ket_pert_orders(ket_num_pert)
        integer(kind=INTK), intent(in) :: oper_num_pert
        integer(kind=QcPertInt), intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in) :: oper_pert_orders(oper_num_pert)
        integer(kind=INTK), intent(in) :: num_dmat
        type(QcMat), intent(in) :: dens_mat(num_dmat)
        type(C_PTR), intent(in) :: user_ctx
        integer(kind=INTK), intent(in) :: num_exp
        real(kind=realk), intent(inout) :: val_exp(2*num_exp)
        ! temporary results from LSDALTON
        real(kind=realk), allocatable :: tmp_exp(:)
        ! configuration of integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
        ! orders of all LSDalton's defined perturbations from given perturbations
        ! on the bra and ket centers
        integer(kind=INTK) ls_bra_pert_orders(OPENRSP_NUM_PERT)
        integer(kind=INTK) ls_ket_pert_orders(OPENRSP_NUM_PERT)
        ! temporary matrix
        type(QcMat) val_int(1)
        ! incremental recorder
        integer(kind=INTK) imat
        ! error information
        integer(kind=4) ierr
        integer i, j, k, m, n, p, s, num_exp_call

        ! matrix pointer to the AO density matrices
        type(Matrix), pointer :: ptr_dens
        type(Matrix), pointer :: tmp_dens(:)

        ! gets configuration of integrals
        call c_f_pointer(user_ctx, ls_integral_cfg)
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
                                                user_ctx,         &
                                                1_INTK,           &
                                                val_int)
                    allocate(tmp_exp(2))
                    do imat = 1, num_dmat
                        ierr = QcMatGetMatProdTrace_f(A=val_int(1),              &
                                                      B=dens_mat(imat),          &
                                                      op_B=MAT_NO_OPERATION,     &
                                                      num_blocks=NUM_COMPONENTS, &
                                                      trace=tmp_exp)
                        val_exp(2*imat-1:2*imat) = val_exp(2*imat-1:2*imat) &
                                                 + tmp_exp
                        if (ierr/=QSUCCESS) then
                            write(ls_integral_cfg%lupri,100) imat, num_dmat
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
                    ! gets orders of all LSDalton's defined perturbations from given perturbations
                    call ls_openrsp_get_pert_orders(oper_num_pert,    &
                                                    oper_pert_labels, &
                                                    oper_pert_orders, &
                                                    ls_pert_orders,   &
                                                    ls_integral_cfg%lupri)
                    if (ls_pert_orders(OPENRSP_EL_PERT)==0 .and.   &
                        ls_pert_orders(OPENRSP_ELGR_PERT)==0 .and. &
                        ls_pert_orders(OPENRSP_MAG0_PERT)==0) then
                        ! MaR: Begin new geo. deriv. handling
                        if (ls_pert_orders(OPENRSP_GEO_PERT)/=0 .and. &
                            ls_pert_orders(OPENRSP_MAG_PERT)==0) then
                            ! Set up the call
                            call mem_alloc(tmp_dens, num_dmat)
                            do imat = 1, num_dmat
                                call mat_init(tmp_dens(imat),        &
                                              ls_integral_cfg%nbast, &
                                              ls_integral_cfg%nbast)
                            end do
                            ! MaR: Using only num_var dens
                            do imat = 1, num_dmat
                                call ls_qcmatrix_get_host_mat(dens_mat(imat), &
                                                              QREALMAT,       &
                                                              ptr_dens)
                                call mat_assign(tmp_dens(imat), ptr_dens)
                            end do
                            ! Make the call
                            if (ls_pert_orders(OPENRSP_GEO_PERT)==2) then
                                allocate(tmp_exp(num_exp*2))
                                num_exp_call = num_exp*2
                            else
                                allocate(tmp_exp(num_exp))
                                num_exp_call = num_exp
                            end if
                            tmp_exp = 0.0_realk
                            call II_get_hodi_1el_contract(ls_integral_cfg%lupri,            &
                                                          ls_integral_cfg%luerr,            &
                                                          ls_integral_cfg%ls_setting,       &
                                                          tmp_exp,                          &
                                                          tmp_dens,                         &
                                                          num_dmat,                         &
                                                          'overlap',                        &
                                                          ls_integral_cfg%nbast,            &
                                                          ls_integral_cfg%nbast,            &
                                                          num_exp_call/num_dmat,            &
                                                          1,                                &
                                                          ls_pert_orders(OPENRSP_GEO_PERT), &
                                                          .false.)
                            n = int(-0.5+sqrt(0.25+2.0*float(num_exp/num_dmat))+0.0000001)
                            p = num_dmat
                            s = 0
                            k = 1
                            if (ls_pert_orders(OPENRSP_GEO_PERT)==2) then
                                do m = 1, p
                                   do i = 1, n
                                      do j = i, n
    !                                    write(*,*) 'prop, tmp offset', 2*k-1, k + s
                                         val_exp(2*k-1) = val_exp(2*k-1) &
                                                         + tmp_exp(k + s)
                                         k = k+1
                                      end do
                                   end do
                                   s = s + (n*(n+1))/2
                                end do
                            else
                                do k = 1, num_exp
                                    val_exp(2*k-1) = val_exp(2*k-1) &
                                                   + tmp_exp(k) 
                                end do
                            end if
                            ! cleans up
                            do imat = 1, num_dmat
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
                ! gets orders of all LSDalton's defined perturbations from given perturbations
                call ls_openrsp_get_pert_orders(ket_num_pert,       &
                                                ket_pert_labels,    &
                                                ket_pert_orders,    &
                                                ls_ket_pert_orders, &
                                                ls_integral_cfg%lupri)
                if (ls_ket_pert_orders(OPENRSP_EL_PERT)==0 .and.   &
                    ls_ket_pert_orders(OPENRSP_ELGR_PERT)==0 .and. &
                    ls_ket_pert_orders(OPENRSP_MAG0_PERT)==0) then
                    call lsquit('ls_openrsp_overlap_exp>> derivatives of overlap integrals (ket) not implemented', &
                                ls_integral_cfg%lupri)
                end if
            end select
       ! perturbations on bra center
        case default
            ! gets orders of all LSDalton's defined perturbations from given perturbations
            call ls_openrsp_get_pert_orders(bra_num_pert,       &
                                            bra_pert_labels,    &
                                            bra_pert_orders,    &
                                            ls_bra_pert_orders, &
                                            ls_integral_cfg%lupri)
            if (ls_bra_pert_orders(OPENRSP_EL_PERT)==0 .and.   &
                ls_bra_pert_orders(OPENRSP_ELGR_PERT)==0 .and. &
                ls_bra_pert_orders(OPENRSP_MAG0_PERT)==0) then
                call lsquit('ls_openrsp_overlap_exp>> derivatives of overlap integrals (bra) not implemented', &
                            ls_integral_cfg%lupri)
            end if
        end select
        return
100     format("ls_openrsp_overlap_exp>> ",8I8)
    end subroutine ls_openrsp_overlap_exp

    !> \brief Callback subroutine of integral matrices of (derivatives of) one-electron operators
    !> \author Bin Gao and Magnus Ringholm
    !> \date 2015-02-20
    !> \param oper_num_pert Number of perturbations on the one-electron operators
    !> \param oper_pert_labels Labels of perturbations on the one-electron operators
    !> \param oper_pert_orders Orders of perturbations on the one-electron operators
    !> \param user_ctx Contains user-defined callback subroutine context,
    !>                 encoded as type C_PTR
    !> \param num_int Number of the integral matrices
    !> \return val_int Integral matrices to be added
    subroutine ls_openrsp_one_oper_mat(oper_num_pert,    &
                                       oper_pert_labels, &
                                       oper_pert_orders, &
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
#if defined(VAR_LSDEBUG)
        use files, only: lsopen, lsclose
        use qcmatrix_f, only: QcMatWrite_f, ASCII_VIEW
#endif
        integer(kind=INTK), intent(in) :: oper_num_pert
        integer(kind=QcPertInt), intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in) :: oper_pert_orders(oper_num_pert)
        type(C_PTR), intent(in) :: user_ctx
        integer(kind=INTK), intent(in) :: num_int
        type(QcMat), intent(inout) :: val_int(num_int)
        ! configuration of integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
        ! temporary matrices
        type(Matrix), pointer :: tmp_val_int(:)
        ! matrix pointer to the integrals
        type(Matrix), pointer :: ptr_val_int
        ! incremental recorder
        integer(kind=INTK) imat, jmat, kmat
        ! error information
        integer(kind=4) ierr
#if defined(VAR_LSDEBUG)
        ! unit number for writing debug information
        integer lunit
        ! file name of matrices
        character(len=1024) file_mat
#endif
        ! gets configuration of integrals
        call c_f_pointer(user_ctx, ls_integral_cfg)
        select case (oper_num_pert)
        ! one-electron Hamiltonian
        case (0)
            call lsquit('ls_openrsp_one_oper_mat>> one-electron Hamiltonian not implemented', &
                        ls_integral_cfg%lupri)
        case default
            ! gets orders of all LSDalton's defined perturbations from given perturbations
            call ls_openrsp_get_pert_orders(oper_num_pert,    &
                                            oper_pert_labels, &
                                            oper_pert_orders, &
                                            ls_pert_orders,   &
                                            ls_integral_cfg%lupri)
            if (ls_pert_orders(OPENRSP_ELGR_PERT)/=0 .or. &
                ls_pert_orders(OPENRSP_MAG0_PERT)/=0 .or. &
                ls_pert_orders(OPENRSP_MAG_PERT)/=0) then
                call lsquit('ls_openrsp_one_oper_mat>> perturbations not implemented', &
                            ls_integral_cfg%lupri)
            else

               ! MaR: Begin new geo. deriv. handling
               if (ls_pert_orders(OPENRSP_GEO_PERT)/=0) then

                  call mem_alloc(tmp_val_int, num_int)
                  do imat = 1, num_int
                     call mat_init(tmp_val_int(imat),  &
                                ls_integral_cfg%nbast, &
                                ls_integral_cfg%nbast)
                  end do

                  if (ls_pert_orders(OPENRSP_EL_PERT)==0) then

                     call II_get_hodi_1el_mat(ls_integral_cfg%lupri,      &
                                              ls_integral_cfg%luerr,      &
                                              ls_integral_cfg%ls_setting, &
                                              tmp_val_int,                &
                                              'kinetic',                  &
                                              ls_integral_cfg%nbast,      &
                                              ls_integral_cfg%nbast,      &
                                              num_int,                    &
                                              1,                          &
                                              ls_pert_orders(OPENRSP_GEO_PERT))
                     do imat = 1, num_int
                         ! converts QcMat to LSDALTON Matrix type
                         call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                       QREALMAT,      &
                                                       ptr_val_int)
                         call mat_daxpy(1.0_realk, tmp_val_int(imat), ptr_val_int)
                     end do

                     call II_get_hodi_1el_mat(ls_integral_cfg%lupri,      &
                                              ls_integral_cfg%luerr,      &
                                              ls_integral_cfg%ls_setting, &
                                              tmp_val_int,                &
                                              'nucel',                    &
                                              ls_integral_cfg%nbast,      &
                                              ls_integral_cfg%nbast,      &
                                              num_int,                    &
                                              1,                          &
                                              ls_pert_orders(OPENRSP_GEO_PERT))
                     do imat = 1, num_int
                         ! converts QcMat to LSDALTON Matrix type
                         call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                       QREALMAT,      &
                                                       ptr_val_int)
                         call mat_daxpy(1.0_realk, tmp_val_int(imat), ptr_val_int)
                     end do

                    ! MaR: End new geo. deriv. handling
                  else if (ls_pert_orders(OPENRSP_EL_PERT)==1) then

                     call II_get_hodi_1el_mat(ls_integral_cfg%lupri,      &
                                              ls_integral_cfg%luerr,      &
                                              ls_integral_cfg%ls_setting, &
                                              tmp_val_int,                &
                                              'dipole',                   &
                                              ls_integral_cfg%nbast,      &
                                              ls_integral_cfg%nbast,      &
                                              num_int/3,                  &
                                              3,                          &
                                              ls_pert_orders(OPENRSP_GEO_PERT))

                     do imat = 1, num_int

                           ! converts QcMat to LSDALTON Matrix type
                           call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                         QREALMAT,      &
                                                         ptr_val_int)
                           call mat_daxpy(1.0_realk, tmp_val_int(imat), ptr_val_int)

                     end do

                  else

                     ! Nothing happens: order_el > 1 means integrals are zero, this case kept
                     ! for now for the sake of clarity

                  end if

                  do imat = 1, num_int
                     call mat_free(tmp_val_int(imat))
                  end do
                  call mem_dealloc(tmp_val_int)

               else
                  ! dipole length integrals
                  if (ls_pert_orders(OPENRSP_EL_PERT)==1) then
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
                                                 3_INTK)
                     ls_integral_cfg%ls_setting%SCHEME%CMorder = 1
                     ls_integral_cfg%ls_setting%SCHEME%CMstart = 1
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
                     ls_integral_cfg%ls_setting%SCHEME%CMorder = 0
                     ls_integral_cfg%ls_setting%SCHEME%CMstart = 0

                     !MaR: Why 4 matrices?
                     call mem_alloc(tmp_val_int, 3_INTK)
                     do imat = 1, 3
                         call mat_init(tmp_val_int(imat),     &
                                       ls_integral_cfg%nbast, &
                                       ls_integral_cfg%nbast)
                     end do
 !FIXME: if retrieve_output() accepts type(Matrixp), we can avoid tmp_val_int
                     call retrieve_output(ls_integral_cfg%lupri,      &
                                          ls_integral_cfg%ls_setting, &
                                          tmp_val_int,                &
                                          ls_integral_cfg%ls_setting%IntegralTransformGC)
                     do imat = 1, 3
                         ! converts QcMat to LSDALTON Matrix type
                         call ls_qcmatrix_get_host_mat(val_int(imat), QREALMAT, ptr_val_int)
                         call mat_daxpy(1.0_realk, tmp_val_int(imat), ptr_val_int)
                     end do

                     do imat = 1, 3
                         call mat_free(tmp_val_int(imat))
                     end do
                     call mem_dealloc(tmp_val_int)

                  end if
               end if
            end if
        end select
#if defined(VAR_LSDEBUG)
        lunit = -1
        call lsopen(lunit, 'openrsp_one_oper_mat.dat', 'UNKNOWN', 'FORMATTED')
        write(lunit,*) oper_num_pert
        write(lunit,*) oper_pert_labels
        write(lunit,*) oper_pert_orders
        do imat = 1, num_int
            write(file_mat,"(A,I2.2,A,99I2.2)") "one_oper_mat_", oper_num_pert, "_", &
                                            oper_pert_labels, oper_pert_orders, imat
            write(lunit,*) trim(file_mat)
            ierr = QcMatWrite_f(val_int(imat), trim(file_mat), ASCII_VIEW)
        end do
        call lsclose(lunit, 'KEEP')
#endif
        return
100     format("ls_openrsp_one_oper_mat>> ",8I8)
    end subroutine ls_openrsp_one_oper_mat

    !> \brief Callback subroutine of expectation values of (derivatives of) one-electron operators
    !> \author Bin Gao and Magnus Ringholm
    !> \date 2015-02-20
    !> \param oper_num_pert Number of perturbations on the one-electron operators
    !> \param oper_pert_labels Labels of perturbations on the one-electron operators
    !> \param oper_pert_orders Orders of perturbations on the one-electron operators
    !> \param num_dmat Number of atomic orbital based density matrices
    !> \param dens_mat Atomic orbital based density matrices
    !> \param user_ctx Contains user-defined callback subroutine context,
    !>                 encoded as type C_PTR
    !> \param num_exp Number of the expectation values
    !> \return val_exp Expectation values to be added
    subroutine ls_openrsp_one_oper_exp(oper_num_pert,    &
                                       oper_pert_labels, &
                                       oper_pert_orders, &
                                       num_dmat,         &
                                       dens_mat,         &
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
        integer(kind=QcPertInt), intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in) :: oper_pert_orders(oper_num_pert)
        integer(kind=INTK), intent(in) :: num_dmat
        type(QcMat), intent(in) :: dens_mat(num_dmat)
        type(C_PTR), intent(in) :: user_ctx
        integer(kind=INTK), intent(in) :: num_exp
        real(kind=realk), intent(inout) :: val_exp(2*num_exp)
        ! temporary results from LSDALTON
        real(kind=realk), allocatable :: tmp_exp(:)
        ! configuration of integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
        ! temporary matrices
        type(QcMat), pointer :: val_int(:)
        ! offset of expectation values
        integer(kind=INTK) offset_exp
        ! incremental recorders
        integer(kind=INTK) imat, idens
        ! error information
        integer(kind=4) ierr
        integer num_exp_call, n, k, i, j, m, s, p, t

        ! matrix pointer to the AO density matrices
        type(Matrix), pointer :: ptr_dens
        type(Matrix), pointer :: tmp_dens(:)

        ! gets configuration of integrals
        call c_f_pointer(user_ctx, ls_integral_cfg)
        select case (oper_num_pert)
        ! one-electron Hamiltonian
        case (0)
            call lsquit('ls_openrsp_one_oper_exp>> one-electron Hamiltonian not implemented', &
                        ls_integral_cfg%lupri)
        case default
            ! gets orders of all LSDalton's defined perturbations from given perturbations
            call ls_openrsp_get_pert_orders(oper_num_pert,    &
                                            oper_pert_labels, &
                                            oper_pert_orders, &
                                            ls_pert_orders,   &
                                            ls_integral_cfg%lupri)
            if (ls_pert_orders(OPENRSP_ELGR_PERT)/=0 .or. &
                ls_pert_orders(OPENRSP_MAG0_PERT)/=0 .or. &
                ls_pert_orders(OPENRSP_MAG_PERT)/=0) then
                call lsquit('ls_openrsp_one_oper_exp>> perturbations not implemented', &
                            ls_integral_cfg%lupri)
            else
                ! MaR: Begin new geo. deriv. handling
                if (ls_pert_orders(OPENRSP_GEO_PERT)/=0) then

                   call mem_alloc(tmp_dens, num_dmat)
                   do imat = 1, num_dmat
                      call mat_init(tmp_dens(imat),        &
                                    ls_integral_cfg%nbast, &
                                    ls_integral_cfg%nbast)
                   end do
                   ! MaR: Using only num_var dens
                   do imat = 1, num_dmat
                      call ls_qcmatrix_get_host_mat(dens_mat(imat), &
                                                    QREALMAT,       &
                                                    ptr_dens)
                      call mat_assign(tmp_dens(imat), ptr_dens)
                   end do

                    if (ls_pert_orders(OPENRSP_EL_PERT)==0) then

                        if (ls_pert_orders(OPENRSP_GEO_PERT)==2) then
                            allocate(tmp_exp(num_exp*2))
                            num_exp_call = num_exp*2
                        else
                            allocate(tmp_exp(num_exp))
                            num_exp_call = num_exp
                        end if
                        tmp_exp = 0.0
                        ! Make the call
                        call II_get_hodi_1el_contract(ls_integral_cfg%lupri,            &
                                                      ls_integral_cfg%luerr,            &
                                                      ls_integral_cfg%ls_setting,       &
                                                      tmp_exp,                          &
                                                      tmp_dens,                         &
                                                      num_dmat,                         &
                                                      'nucel',                          &
                                                      ls_integral_cfg%nbast,            &
                                                      ls_integral_cfg%nbast,            &
                                                      num_exp_call/num_dmat,            &
                                                      1,                                &
                                                      ls_pert_orders(OPENRSP_GEO_PERT), &
                                                      .false.)
                        n = int(-0.5+sqrt(0.25+2.0*float(num_exp/num_dmat))+0.0000001)
                        p = num_dmat
                        s = 0
                        k = 1
                        if (ls_pert_orders(OPENRSP_GEO_PERT)==2) then
                           do m = 1, p
                              do i = 1, n
                                 do j = i, n
!                                    write(*,*) 'prop, tmp offset', 2*k-1, k + s
                                    val_exp(2*k-1) = val_exp(2*k-1) &
                                                   + 2.0*tmp_exp(k + s)
                                    k = k+1
                                 end do
                              end do
!                               write(*,*) 'end of one contraction'
                              s = s + (n*(n+1))/2
                           end do
                        else
                            do k = 1, num_exp
                                val_exp(2*k-1) = val_exp(2*k-1) &
                                               + 2.0*tmp_exp(k)
                            end do
                        end if
                        tmp_exp = 0.0
                        call II_get_hodi_1el_contract(ls_integral_cfg%lupri,            &
                                                      ls_integral_cfg%luerr,            &
                                                      ls_integral_cfg%ls_setting,       &
                                                      tmp_exp,                          &
                                                      tmp_dens,                         &
                                                      num_dmat,                         &
                                                      'kinetic',                        &
                                                      ls_integral_cfg%nbast,            &
                                                      ls_integral_cfg%nbast,            &
                                                      num_exp_call/num_dmat,            &
                                                      1,                                &
                                                      ls_pert_orders(OPENRSP_GEO_PERT), &
                                                      .false.)
                        s = 0
                        k = 1
                        if (ls_pert_orders(OPENRSP_GEO_PERT)==2) then
                           do m = 1, p
                              do i = 1, n
                                 do j = i, n
    !                               write(*,*) 'prop, tmp offset', 2*k-1, k + s
                                    val_exp(2*k-1) = val_exp(2*k-1) &
                                                   + 2.0*tmp_exp(k + s)
                                    k = k+1
                                 end do
                              end do
                              s = s + (n*(n+1))/2
                           end do
                        else
                            do k = 1, num_exp
                                val_exp(2*k-1) = val_exp(2*k-1) &
                                               + 2.0*tmp_exp(k)
                            end do
                        end if

                        ! MaR: End new geo. deriv. handling
                    else if (ls_pert_orders(OPENRSP_EL_PERT)==1) then

                       if (ls_pert_orders(OPENRSP_GEO_PERT)==2) then
                           allocate(tmp_exp(num_exp*2))
                           num_exp_call = num_exp*2
                       else
                           allocate(tmp_exp(num_exp))
                           num_exp_call = num_exp
                       end if
                       tmp_exp = 0.0
                       ! Make the call
                       call II_get_hodi_1el_contract(ls_integral_cfg%lupri,            &
                                                     ls_integral_cfg%luerr,            &
                                                     ls_integral_cfg%ls_setting,       &
                                                     tmp_exp,                          &
                                                     tmp_dens,                         &
                                                     num_dmat,                         &
                                                     'dipole',                         &
                                                     ls_integral_cfg%nbast,            &
                                                     ls_integral_cfg%nbast,            &
                                                     num_exp_call/num_dmat/3,          &
                                                     3,                                &
                                                     ls_pert_orders(OPENRSP_GEO_PERT), &
                                                     .false.)
                       n = int(-0.5+sqrt(0.25+2.0*float((num_exp/3)/num_dmat))+0.0000001)
                       p = num_dmat
                       s = 0
                       k = 1
                       if (ls_pert_orders(OPENRSP_GEO_PERT)==2) then
                          do m = 1, p
                             do i = 1, n
                                do j = i, n
                                   do t = 1, 3
!                                       write(*,*) 'prop, tmp offset', 2*k-1, k + s
                                      val_exp(2*k-1) = val_exp(2*k-1) &
                                                     + 2.0*tmp_exp(k + s)
                                      k = k+1
                                   end do
                                end do
                             end do
!                               write(*,*) 'end of one contraction'
                             s = s + 3 * (n*(n+1))/2
                          end do
                       else
                           do k = 1, num_exp
                               val_exp(2*k-1) = val_exp(2*k-1) &
                                              + 2.0*tmp_exp(k)
                           end do
                       end if
                    end if
                   ! cleans up
                   do imat = 1, num_dmat
                      call mat_free(tmp_dens(imat))
                   end do
                   call mem_dealloc(tmp_dens)
                   deallocate(tmp_exp)
                ! dipole length integrals
                else if (ls_pert_orders(OPENRSP_EL_PERT)==1) then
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
                                                 user_ctx,         &
                                                 3_INTK,           &
                                                 val_int)
                    allocate(tmp_exp(2))
                    offset_exp = 0
                    
                    k = 1
                    do idens = 1, num_dmat
                        do imat = 1, 3
                            ierr = QcMatGetMatProdTrace_f(A=val_int(imat),           &
                                                          B=dens_mat(idens),         &
                                                          op_B=MAT_NO_OPERATION,     &
                                                          num_blocks=NUM_COMPONENTS, &
                                                          trace=tmp_exp)
                                                          
                            val_exp(k:k + 1) = &
                                val_exp(k:k + 1)+ 2.0*tmp_exp
                            if (ierr/=QSUCCESS) then
                                write(ls_integral_cfg%lupri,100) idens, num_dmat, imat
                                call lsquit('ls_openrsp_one_oper_exp>> call QcMatGetMatProdTrace_f()', &
                                            ls_integral_cfg%lupri)
                            end if
                            k = k + 2
                        end do

                     end do
                     do imat = 1, 3
                        ierr = QcMatDestroy_f(A=val_int(imat))
                        if (ierr/=QSUCCESS) then
                           write(ls_integral_cfg%lupri,100) imat
                           call lsquit('ls_openrsp_one_oper_exp>> call QcMatDestroy_f()', &
                                        ls_integral_cfg%lupri)
                        end if
                     end do
                    
                    deallocate(tmp_exp)
                    deallocate(val_int)
                end if
            end if
        end select
        return
100     format("ls_openrsp_one_oper_exp>> ",8I8)
    end subroutine ls_openrsp_one_oper_exp

    !> \brief Callback subroutine of integral matrices of (derivatives of) two-electron operator
    !> \author Bin Gao and Magnus Ringholm
    !> \date 2015-02-20
    !> \param oper_num_pert Number of perturbations on the two-electron operator
    !> \param oper_pert_labels Labels of perturbations on the two-electron operator
    !> \param oper_pert_orders Orders of perturbations on the two-electron operator
    !> \param num_dmat Number of atomic orbital based density matrices
    !> \param dens_mat Atomic orbital based density matrices
    !> \param user_ctx Contains user-defined callback subroutine context,
    !>                 encoded as type C_PTR
    !> \param num_int Number of the integral matrices
    !> \return val_int Integral matrices to be added
    subroutine ls_openrsp_two_oper_mat(oper_num_pert,    &
                                       oper_pert_labels, &
                                       oper_pert_orders, &
                                       num_dmat,         &
                                       dens_mat,         &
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
        integer(kind=QcPertInt), intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in) :: oper_pert_orders(oper_num_pert)
        integer(kind=INTK), intent(in) :: num_dmat
        type(QcMat), intent(in) :: dens_mat(num_dmat)
        type(C_PTR), intent(in) :: user_ctx
        integer(kind=INTK), intent(in) :: num_int
        type(QcMat), intent(inout) :: val_int(num_int)

        ! configuration of integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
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
        ! incremental recorders
        integer(kind=INTK) imat, jmat, kmat
        ! error information
        integer(kind=4) ierr
        ! gets configuration of integrals
        call c_f_pointer(user_ctx, ls_integral_cfg)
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
            ! gets orders of all LSDalton's defined perturbations from given perturbations
            call ls_openrsp_get_pert_orders(oper_num_pert,    &
                                            oper_pert_labels, &
                                            oper_pert_orders, &
                                            ls_pert_orders,   &
                                            ls_integral_cfg%lupri)
            if (ls_pert_orders(OPENRSP_EL_PERT)==0 .and.   &
                ls_pert_orders(OPENRSP_ELGR_PERT)==0 .and. &
                ls_pert_orders(OPENRSP_MAG0_PERT)==0) then
                ! MaR: Begin new geo. deriv. handling
                if (ls_pert_orders(OPENRSP_GEO_PERT)/=0 .and. &
                    ls_pert_orders(OPENRSP_MAG_PERT)==0) then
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

                        call II_get_hodi_eri_contract1(ls_integral_cfg%lupri,            &
                                                       ls_integral_cfg%luerr,            &
                                                       ls_integral_cfg%ls_setting,       &
                                                       tmp_val_int,                      &
                                                       tmp_dens,                         &
                                                       num_real_dens,                    &
                                                       3,                                &
                                                       4,                                &
                                                       ls_integral_cfg%nbast,            &
                                                       ls_integral_cfg%nbast,            &
                                                       ls_integral_cfg%nbast,            &
                                                       ls_integral_cfg%nbast,            &
                                                       num_int/num_real_dens,            &
                                                       ls_pert_orders(OPENRSP_GEO_PERT), &
                                                       .false.)
                        ! adds the real part of two-electron integrals
                        jmat = 0
                        do imat = 1, num_int
!                             if (data_type(imat)==QREALMAT .or. &
!                                 data_type(imat)==QCMPLXMAT) then
                                ! converts QcMat to LSDALTON Matrix type
                                call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                              QREALMAT,      &
                                                              ptr_val_int)
                                jmat = jmat+1
                                call mat_daxpy(2.0_realk,         &
                                               tmp_val_int(jmat), &
                                               ptr_val_int)
!                             end if
                        end do
                        call II_get_hodi_eri_contract1(ls_integral_cfg%lupri,            &
                                                       ls_integral_cfg%luerr,            &
                                                       ls_integral_cfg%ls_setting,       &
                                                       tmp_val_int,                      &
                                                       tmp_dens,                         &
                                                       num_real_dens,                    &
                                                       2,                                &
                                                       4,                                &
                                                       ls_integral_cfg%nbast,            &
                                                       ls_integral_cfg%nbast,            &
                                                       ls_integral_cfg%nbast,            &
                                                       ls_integral_cfg%nbast,            &
                                                       num_int/num_real_dens,            &
                                                       ls_pert_orders(OPENRSP_GEO_PERT), &
                                                       .false.)
                        ! adds the real part of two-electron integrals
                        jmat = 0
                        do imat = 1, num_int
!                             if (data_type(imat)==QREALMAT .or. &
!                                 data_type(imat)==QCMPLXMAT) then
                                ! converts QcMat to LSDALTON Matrix type
                                call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                              QREALMAT,      &
                                                              ptr_val_int)
                                jmat = jmat+1
                                ! II_get_hodi_eri_contract1() returns exchange integrals with opposite sign
                                call mat_daxpy(-1.0_realk,        &
                                               tmp_val_int(jmat), &
                                               ptr_val_int)
!                             end if
                        end do
                    end if
                    if (num_imag_dens>0) then
                        ! copies the imaginary part of AO density matrices
                        jmat = 0
                        do imat = 1, num_dmat
!                             if (data_type(imat)==QIMAGMAT .or. &
!                                 data_type(imat)==QCMPLXMAT) then
                                ! converts QcMat to LSDALTON Matrix type
                                call ls_qcmatrix_get_host_mat(dens_mat(imat), &
                                                              QIMAGMAT,       &
                                                              ptr_dens)
                                jmat = jmat+1
                                call mat_assign(tmp_dens(jmat), ptr_dens)
!                             end if
                        end do
                        ! gets the imaginary part of two-electron integrals
                        !FIXME (MaR): Add contributions together instead of overwriting
                        call II_get_hodi_eri_contract1(ls_integral_cfg%lupri,            &
                                                       ls_integral_cfg%luerr,            &
                                                       ls_integral_cfg%ls_setting,       &
                                                       tmp_val_int,                      &
                                                       tmp_dens,                         &
                                                       num_imag_dens,                    &
                                                       3,                                &
                                                       4,                                &
                                                       ls_integral_cfg%nbast,            &
                                                       ls_integral_cfg%nbast,            &
                                                       ls_integral_cfg%nbast,            &
                                                       ls_integral_cfg%nbast,            &
                                                       num_int/num_real_dens,            &
                                                       ls_pert_orders(OPENRSP_GEO_PERT), &
                                                       .false.)
                        ! adds the imaginary part of two-electron integrals
                        jmat = 0
                        do imat = 1, num_int
!                             if (data_type(imat)==QIMAGMAT .or. &
!                                 data_type(imat)==QCMPLXMAT) then
                                ! converts QcMat to LSDALTON Matrix type
                                call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                              QIMAGMAT,      &
                                                              ptr_val_int)
                                jmat = jmat+1
                                call mat_daxpy(2.0_realk,         &
                                               tmp_val_int(jmat), &
                                               ptr_val_int)
!                             end if
                        end do
                        call II_get_hodi_eri_contract1(ls_integral_cfg%lupri,            &
                                                       ls_integral_cfg%luerr,            &
                                                       ls_integral_cfg%ls_setting,       &
                                                       tmp_val_int,                      &
                                                       tmp_dens,                         &
                                                       num_imag_dens,                    &
                                                       2,                                &
                                                       4,                                &
                                                       ls_integral_cfg%nbast,            &
                                                       ls_integral_cfg%nbast,            &
                                                       ls_integral_cfg%nbast,            &
                                                       ls_integral_cfg%nbast,            &
                                                       num_int/num_real_dens,            &
                                                       ls_pert_orders(OPENRSP_GEO_PERT), &
                                                       .false.)
                        ! adds the imaginary part of two-electron integrals
                        jmat = 0
                        do imat = 1, num_int
!                             if (data_type(imat)==QIMAGMAT .or. &
!                                 data_type(imat)==QCMPLXMAT) then
                                ! converts QcMat to LSDALTON Matrix type
                                call ls_qcmatrix_get_host_mat(val_int(imat), &
                                                              QIMAGMAT,      &
                                                              ptr_val_int)
                                jmat = jmat+1
                                ! II_get_hodi_eri_contract1() returns exchange integrals with opposite sign
                                call mat_daxpy(-1.0_realk,        &
                                               tmp_val_int(jmat), &
                                               ptr_val_int)
!                             end if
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

    !> \brief Callback subroutine of expectation values of (derivatives of) two-electron operator
    !> \author Bin Gao and Magnus Ringholm
    !> \date 2015-02-20
    !> \param oper_num_pert Number of perturbations on the two-electron operator
    !> \param oper_pert_labels Labels of perturbations on the two-electron operator
    !> \param oper_pert_orders Orders of perturbations on the two-electron operator
    !> \param dmat_len_tuple Length of different perturbation tuples of the
    !>                       left-hand-side (LHS) and right-hand-side (RHS)
    !>                       atomic orbital (AO) based density matrices passed
    !> \param num_LHS_dmat Number of LHS AO based density matrices passed for
    !>                     each LHS density matrix perturbation tuple
    !> \param LHS_dens_mat LHS AO based density matrices
    !> \param num_RHS_dmat Number of RHS AO based density matrices passed for
    !>                     each RHS density matrix perturbation tuple
    !> \param RHS_dens_mat RHS AO based density matrices
    !> \param user_ctx Contains user-defined callback subroutine context,
    !>                 encoded as type C_PTR
    !> \param num_exp Number of the expectation values
    !> \return val_exp Expectation values to be added
    subroutine ls_openrsp_two_oper_exp(oper_num_pert,    &
                                       oper_pert_labels, &
                                       oper_pert_orders, &
                                       dmat_len_tuple,   &
                                       num_LHS_dmat,     &
                                       LHS_dens_mat,     &
                                       num_RHS_dmat,     &
                                       RHS_dens_mat,     &
                                       user_ctx,         &
                                       num_exp,          &
                                       val_exp)
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,   &
                                     mat_assign, &
                                     mat_free
        integer(kind=INTK), intent(in) :: oper_num_pert
        integer(kind=QcPertInt), intent(in) :: oper_pert_labels(oper_num_pert)
        integer(kind=INTK), intent(in) :: oper_pert_orders(oper_num_pert)
        integer(kind=INTK), intent(in) :: dmat_len_tuple
        integer(kind=INTK), intent(in) :: num_LHS_dmat(dmat_len_tuple)
        type(QcMat), intent(in) :: LHS_dens_mat(sum(num_LHS_dmat))
        integer(kind=INTK), intent(in) :: num_RHS_dmat(dmat_len_tuple)
        type(QcMat), intent(in) :: RHS_dens_mat(sum(num_RHS_dmat))
        type(C_PTR), intent(in) :: user_ctx
        integer(kind=INTK), intent(in) :: num_exp
        real(kind=realk), intent(inout) :: val_exp(2*num_exp)
        ! temporary results from LSDALTON
        real(kind=realk), allocatable :: tmp_exp(:)
        ! configuration of integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
        ! temporary matrices
        type(QcMat), pointer :: val_int(:)
        ! offset of expectation values
        integer(kind=INTK) offset_exp
        ! incremental recorders
        integer(kind=INTK) imat, idens
        ! error information
        integer(kind=4) ierr
        integer(kind=INTK) i, j, k, m, n, p, s, num_exp_call
        integer(kind=INTK) num_contract_total, l_now, r_now

        ! matrix pointer to the AO density matrices
        type(Matrix), pointer :: ptr_LHS_dens, ptr_RHS_dens
        ! temporary matrices for the AO density matrices
        type(Matrix), pointer :: tmp_LHS_dens(:), tmp_RHS_dens(:)

        ! gets configuration of integrals
        call c_f_pointer(user_ctx, ls_integral_cfg)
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
                        val_exp(offset_exp+2*idens-1:offset_exp+2*idens)+ 4.0*tmp_exp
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
            deallocate(val_int)
        case default
            ! gets orders of all LSDalton's defined perturbations from given perturbations
            call ls_openrsp_get_pert_orders(oper_num_pert,    &
                                            oper_pert_labels, &
                                            oper_pert_orders, &
                                            ls_pert_orders,   &
                                            ls_integral_cfg%lupri)
            if (ls_pert_orders(OPENRSP_EL_PERT)==0 .and.   &
                ls_pert_orders(OPENRSP_ELGR_PERT)==0 .and. &
                ls_pert_orders(OPENRSP_MAG0_PERT)==0) then
                ! MaR: New setup of density matrices for contraction
                
                

                ! Get total size of LHS and RHS dmats and allocate

                num_contract_total = 0

                do i = 1, dmat_len_tuple
                   num_contract_total = num_contract_total + num_LHS_dmat(i) * num_RHS_dmat(i)
                end do

                call mem_alloc(tmp_LHS_dens, sum(num_LHS_dmat))
                call mem_alloc(tmp_RHS_dens, sum(num_RHS_dmat))

                m = 1
                l_now = 0
                r_now = 0

                do i = 1, sum(num_LHS_dmat)
                     call mat_init(tmp_LHS_dens(i),       &
                                   ls_integral_cfg%nbast, &
                                   ls_integral_cfg%nbast)
                     call ls_qcmatrix_get_host_mat(LHS_dens_mat(i), &
                                                   QREALMAT,        &
                                                   ptr_LHS_dens)
                     call mat_assign(tmp_LHS_dens(i), ptr_LHS_dens)
                end do
                do i = 1, sum(num_RHS_dmat)
                     call mat_init(tmp_RHS_dens(i),       &
                                   ls_integral_cfg%nbast, &
                                   ls_integral_cfg%nbast)
                     call ls_qcmatrix_get_host_mat(RHS_dens_mat(i), &
                                                   QREALMAT,        &
                                                   ptr_RHS_dens)
                     call mat_assign(tmp_RHS_dens(i), ptr_RHS_dens)
                end do

                ! End new

                ! MaR: Begin new geo. deriv. handling
                if (ls_pert_orders(OPENRSP_GEO_PERT)/=0 .and. &
                    ls_pert_orders(OPENRSP_MAG_PERT)==0) then
                    
                    allocate(tmp_exp(num_exp))
                    num_exp_call = num_exp
                    tmp_exp = 0.0_realk
                    
                    ! Make the call

                    call II_get_hodi_eri_contract2(ls_integral_cfg%lupri,            &
                                                   ls_integral_cfg%luerr,            &
                                                   ls_integral_cfg%ls_setting,       &
                                                   tmp_exp,                          &
                                                   dmat_len_tuple,                   &
                                                   num_RHS_dmat,                     &
                                                   num_LHS_dmat,                     &
                                                   tmp_RHS_dens,                     &
                                                   tmp_LHS_dens,                     &
                                                   2,                                &
                                                   1,                                &
                                                   3,                                &
                                                   4 ,                               &
                                                   ls_integral_cfg%nbast,            &
                                                   ls_integral_cfg%nbast,            &
                                                   ls_integral_cfg%nbast,            &
                                                   ls_integral_cfg%nbast,            &
                                                   num_exp_call/num_contract_total,  &
                                                   ls_pert_orders(OPENRSP_GEO_PERT), &
                                                   .false.)
                                                   

                    do k = 1, num_exp
                       val_exp(2*k-1) = val_exp(2*k-1) &
                                      + 4.0*tmp_exp(k) 
                    end do

                    tmp_exp = 0.0_realk
                    
                    call II_get_hodi_eri_contract2(ls_integral_cfg%lupri,            &
                                                   ls_integral_cfg%luerr,            &
                                                   ls_integral_cfg%ls_setting,       &
                                                   tmp_exp,                          &
                                                   dmat_len_tuple,                   &
                                                   num_RHS_dmat,                     &
                                                   num_LHS_dmat,                     &
                                                   tmp_RHS_dens,                     &
                                                   tmp_LHS_dens,                     &
                                                   3,                                &
                                                   1,                                &
                                                   2,                                &
                                                   4,                                &
                                                   ls_integral_cfg%nbast,            &
                                                   ls_integral_cfg%nbast,            &
                                                   ls_integral_cfg%nbast,            &
                                                   ls_integral_cfg%nbast,            &
                                                   num_exp_call/num_contract_total,  &
                                                   ls_pert_orders(OPENRSP_GEO_PERT), &
                                                   .false.)

                    do k = 1, num_exp
                        ! II_get_hodi_eri_contract1() returns exchange integrals with opposite sign
                        val_exp(2*k-1) = val_exp(2*k-1) &
                                       - 2.0_realk*tmp_exp(k) 
                    end do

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



!> \brief Make a subset of a perturbation tuple
!> \author M. Ringholm
!> \date 2016
!> \param pert Perturbation tuple
!> \return psub Resulting perturbation tuple subsets
  subroutine make_pid_tuple_subset(pert, psub)

    implicit none

    type(pid_tuple) :: pert
    type(pid_tuple), dimension(pert%npert) :: psub
    integer :: i, j, k, m

    do i = 1, pert%npert

       psub(i)%npert = pert%npert - 1

       allocate(psub(i)%pid(pert%npert - 1))

       k = i
       m = 1

       do j = 1, (pert%npert)

          if (.NOT.(j == k)) then

             psub(i)%pid(m) = pert%pid(j)

             m = m + 1

          end if

       end do
    end do
  end subroutine

  
!> \brief Determine if perturbation ID tuples pid1 and pid2 are equivalent
!> \author M. Ringholm
!> \date 2016
!> \param npert Number of perturbations in each tuple
!> \param pid1 Perturbation tuple 1
!> \param pid2 Perturbation tuple 2
!> \return pid_compare Comparison result
  function pid_compare(npert, pid1, pid2)
  
    logical :: pid_compare
    integer :: npert, i
    integer, dimension(npert) :: pid1, pid2
    
    pid_compare = .TRUE.
    
    do i = 1, npert
    
       if (.NOT.(pid1(i) == pid2(i))) then
       
          pid_compare = .FALSE.
       
       end if
    
    end do
    
  end function
  
!> \brief Take perturbation ID tuple p1 and clone it into p2
!> \author M. Ringholm
!> \date 2016
!> \param p1 Perturbation tuple 1
!> \return p2 Perturbation tuple 2
  subroutine pid1_cloneto_pid2(p1, p2)

    implicit none

    type(pid_tuple) :: p1, p2

    p2%npert = p1%npert

    allocate(p2%pid(p1%npert))

    p2%pid = p1%pid

  end subroutine
    
!> \brief Create (recursively) the powerset of of a perturbation tuple pert
!> \author M. Ringholm
!> \date 2016
!> \param pert The perturbation tuple
!> \param rec_prog Recursion progress counter
!> \param enc_len Length of answer array
!> \return enc_perts Answer array
  recursive subroutine ls_openrsp_powerset(pert,           &
                                           rec_prog,       &
                                           enc_len,        &
                                           enc_perts)
  
    implicit none
  
    type(pid_tuple), intent(in) :: pert
    integer,       intent(in) :: enc_len
    type(pid_tuple), intent(in) :: enc_perts(enc_len)
    integer, intent(inout) :: rec_prog
    integer       :: i
    integer       :: j
    logical       :: dmat_already
    type(pid_tuple) :: psub(pert%npert)

      dmat_already = .false.

      ! Unless at final recursion level, recurse further
      ! Make all size (n - 1) subsets of the perturbations and recurse
      
      if (pert%npert > 1) then

         call make_pid_tuple_subset(pert, psub)

         do i = size(psub), 1, -1

            dmat_already = .false.
            do j = 1, rec_prog
!                if (psub(i)%npert == dmat_perts(j)%npert) then
               if (psub(i)%npert == enc_perts(j)%npert) then
                  if (pid_compare(psub(i)%npert, psub(i)%pid, enc_perts(j)%pid)) then
                     dmat_already = .true.
                  end if
               end if
            end do

            if (.not. dmat_already) then
               call ls_openrsp_powerset(psub(i),        &
                                        rec_prog,       &
                                        enc_len,        &
                                        enc_perts)
            end if
         end do
      end if

      ! Then, see if tuple was encountered before, and if not, then add it
      
      dmat_already = .false.
      do j = 1, rec_prog
         if (pert%npert == enc_perts(j)%npert) then
            if (pid_compare(pert%npert, pert%pid, enc_perts(j)%pid)) then
               dmat_already = .true.
            end if
         end if
      end do

      if (.not. dmat_already) then
         rec_prog = rec_prog + 1
         
!          write(*,*) 'cloning at rec prog', rec_prog
!          write(*,*) 'npert', pert%npert
         call pid1_cloneto_pid2(pert, enc_perts(rec_prog))

      end if

   end subroutine
    
    
    
    

    
    
!> \brief Callback subroutine for matrix-type XC contributions
!> \author M. Ringholm
!> \date 2016
!> \param xc_len_tuple Number of perturbations in tuple
!> \param xc_pert_tuple Perturbation tuple
!> \param num_freq_configs Number of frequency configurations
!> \param pert_freq_category Frequency categories
!> \param dmat_num_tuple Number of subsets in density matrix tuple
!> \param dmat_idx_tuple Subset placement in canonically ordered superset
!> \param num_dmat Total number of perturbed density matrices
!> \param dens_mat Perturbed density matrices
!> \param user_ctx User context
!> \param num_int Length of returned matrix array
!> \return val_int Matrix-type XC contribution
    subroutine ls_openrsp_xc_mat(xc_len_tuple,       &
                                 xc_pert_tuple,      &
                                 num_freq_configs,   &
                                 pert_freq_category, &
                                 dmat_num_tuple,     &
                                 dmat_idx_tuple,     &
                                 num_dmat,           &
                                 dens_mat,           &
                                 user_ctx,           &
                                 num_int,            &
                                 val_int)
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,   &
                                     mat_assign, &
                                     mat_free,   &
                                     mat_daxpy,   &
                                     mat_set_from_full,   &
                                     mat_to_full
#if defined(ENABLE_XCINT)
        use lsdalton_xcint_interface, only: xcint_set_grid,  &
                                            xcint_integrate, &
                                            XCINT_MODE_RKS, &
                                            XCINT_PERT_EL, &
                                            XCINT_PERT_GEO, &
                                            XCINT_PERT_MAG_CGO, &
                                            XCINT_PERT_MAG_LAO
#endif
        integer(kind=INTK), intent(in) :: xc_len_tuple, num_freq_configs
        integer(kind=QcPertInt), intent(in) :: xc_pert_tuple(xc_len_tuple)
        integer(kind=INTK), intent(in) :: pert_freq_category(xc_len_tuple * num_freq_configs)
        integer(kind=INTK), intent(in) :: dmat_num_tuple, num_dmat
        integer(kind=INTK), intent(in) :: dmat_idx_tuple(dmat_num_tuple)
        type(QcMat), intent(in) :: dens_mat(num_dmat)
        type(C_PTR), intent(in) :: user_ctx
        integer(kind=INTK), intent(in) :: num_int
        type(QcMat), intent(inout) :: val_int(num_int)
#if defined(ENABLE_XCINT)
        ! data type of AO density matrices
        integer(kind=INTK)  data_type(1)
        ! configuration of integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
        ! temporary results from LSDALTON
        real(kind=realk), allocatable :: tmp_exp(:)
        ! offset of expectation values
        integer(kind=INTK) offset_exp
        ! error information, loop counters
        integer(kind=4) ierr
        integer(kind=INTK) i, j, k, m, n, p, s, t
        
        integer :: perts_for_xcint(xc_len_tuple)
        integer :: xc_num_pert, ans_offset, curr_nblks, curr_npert, curr_pid, nblks, nbast,nbsq
        integer, allocatable, dimension(:) :: geo_components, dmat_offsets, blk_sizes
        integer, allocatable, dimension(:) :: curr_offsets, curr_ind, curr_blk_sizes
        
        type(pid_tuple) :: pert
        type(pid_tuple), dimension(:), allocatable :: pert_powerset
        
        ! LSDalton Matrix pointer to the XC contribution
        type(Matrix), pointer :: ptr_val_int
        ! LSDalton Matrix pointer to the density matrix
        type(Matrix), pointer :: ptr_dens_mat
        
        ! Simplified integer perturbation tuple array
        integer, allocatable, dimension(:,:) :: perts_int, curr_pert_int, blk_info, indices
        integer, allocatable, dimension(:,:) :: curr_blk_info
           
        real(kind=realk) :: dummy
        real(kind=realk) :: num_electrons
        real(kind=realk), allocatable :: dmat(:)
        real(kind=realk), allocatable :: vxc(:)
        type(matrix)     :: vxc_mat
        
        real :: tmp_xc_val(1), dummy_real(1)
        
        write(*,*) 'Got into XC get mat routine'
        
        ! gets configuration of integrals
        call c_f_pointer(user_ctx, ls_integral_cfg)

!         return
        
        write(*,*) 'Going to set grid'
        
#if defined(ENABLE_XCINT)
        call xcint_set_grid()
#endif

        write(*,*) 'XC mat callback routine invoked'

        ! gets configuration of integrals
        call c_f_pointer(user_ctx, ls_integral_cfg)

        ! Special handling for null perturbation case:
        
        if (xc_len_tuple == 1) then
        
           if (xc_pert_tuple(1) == OPENRSP_NULL_PERT) then
           
              allocate(geo_components(0))
           
!               write(*,*) 'Null case in callback routine'
              
!               write(*,*) 'dmat num_tuple', dmat_num_tuple
!               write(*,*) 'dmat idx tuple', dmat_idx_tuple
!               write(*,*) 'geo components', geo_components
           
              ! allocates memory for density matrices used by XCint
              nbast = ls_integral_cfg%nbast
              allocate(dmat(2*nbast*nbast))
              dmat = 0.0d0
              
! write(*,*) 'A'            
              ! converts unperturbed density matrix to LSDALTON Matrix type
              !FIXME: the unperturbed density matrix should be always real, right?
              call ls_qcmatrix_get_host_mat(dens_mat(1), &
                                            QREALMAT,    &
                                            ptr_dens_mat)
              call mat_to_full(ptr_dens_mat,1E0_realk,dmat(1:nbast*nbast))

              ! this matrix will hold the output XC matrix or matrix
              ! derivatives
              ! it is OK to output this directly into an allocated matrix but
              ! note that XCint
              ! outputs vxc in double precision floats and assumes square,
              ! dense matrices
              allocate(vxc(nbast*nbast))
              call mat_init(vxc_mat,nbast,nbast)

              do i = 1, num_int
                               
!                  write(*,*) 'dmat offsets:', 1, i + 1
      
                 ! Initialize tmp matrix to hold answer (now dummy code)
!                  call mat_init(tmp_mat,     &
!                                ls_integral_cfg%nbast, &
!                                ls_integral_cfg%nbast)
                    
                 ! MaR: Will only work when XCINT_PERT_NULL is implemented in XCint
                 ! If left unimplemented, consider switch to XCINT_PERT_EL as a hack

                 ! gets the data type of the perturbed density matrix
                 ierr = QcMatGetDataType_f(A=dens_mat(i+1),               &
                                           num_blocks=NUM_COMPONENTS,     &
                                           idx_block_row=IDX_BLOCKS(1:1), &
                                           idx_block_col=IDX_BLOCKS(2:2), &
                                           data_type=data_type)
                 if (ierr/=QSUCCESS) then
                     write(ls_integral_cfg%lupri,100) i
                     call lsquit('ls_openrsp_xc_mat>> call QcMatGetDataType_f()', &
                                 ls_integral_cfg%lupri)
                 end if
                 if (data_type(1)/=QREALMAT) then
                     write(ls_integral_cfg%lupri,100) i
                     call lsquit('ls_openrsp_xc_mat>> only real density matrices allowed', &
                                 ls_integral_cfg%lupri)
                 end if
                 ! converts a perturbed density matrix to LSDALTON Matrix type
                 call ls_qcmatrix_get_host_mat(dens_mat(i+1), &
                                               data_type(1),  &
                                               ptr_dens_mat)
                 call mat_to_full(ptr_dens_mat,1E0_realk,dmat(nbast*nbast+1:2*nbast*nbast))

                 vxc = 0.0d0
                 call xcint_integrate(mode=XCINT_MODE_RKS,                   &
                                      num_perturbations=1,                   &
                                      perturbations=(/XCINT_PERT_EL/),       &
                                      components=geo_components,             &
                                      num_dmat=dmat_num_tuple,               &
                                      perturbation_indices=dmat_idx_tuple,   &
!                                     dmat=(/dens_mat(1), dens_mat(i + 1)/), &  ! now wrong since qcmatrix types are passed
                                      dmat=dmat, &
                                      get_exc=0,              &
                                      exc=dummy,                  &
                                      get_vxc=1,              &
                                      vxc=vxc,                  &
                                      num_electrons=num_electrons)

!FIXME: whenever XCint accepts complex density matrices, the following
!conversion and addition should be updated too
                 ! converts XC contribution to LSDALTON Matrix type
                 call ls_qcmatrix_get_host_mat(val_int(i), &
                                               QREALMAT,   &
                                               ptr_val_int)
                 call mat_set_from_full(vxc,1E0_realk,vxc_mat)
                 call mat_daxpy(1E0_realk,vxc_mat,ptr_val_int)

 
!               call xcint_integrate(XCINT_MODE_RKS,               &
!                                    1,                  &
!                                    XCINT_PERT_NULL,              &
!                                    geo_components,               &
!                                    dmat_num_tuple,               &
!                                    dmat_idx_tuple,               &
!                                    (/dens_mat(1), dens_mat(i + 1)/),            &
!                                    0,                            &
!                                    tmp_mat,                      &
!                                    1)
                 
                                     
                 ! Assign result to answer array
                 ! val_int(i) = val_int(i) + tmp_mat
                       
                 ! Deallocate/destroy tmp matrix (now dummy code)
                 ! call mat_deallocate(tmp_mat)
              
              end do
              
              call mat_free(vxc_mat)
              deallocate(dmat)              
              deallocate(vxc)
              deallocate(geo_components)
              
              return
              
           end if
        
        end if
        
        
        ! End null perturbation special handling
        
        xc_num_pert = xc_len_tuple
        
!FIXME: the determination of \var{ls_pert_orders} should be performed in ls_openrsp_perturbations.F90, such as the subroutine ls_openrsp_get_pert_orders()
        ! Setup perturbation information
        ! Includes setup of perturbation specification data for XCint

        ls_pert_orders = 0
        
        allocate(perts_int(xc_len_tuple, 3))
        
        do i = 1, xc_len_tuple
        
           perts_int(i, 1) = xc_pert_tuple(i)
        
           select case (xc_pert_tuple(i))
           
           ! It may be desirable to make some holder array for dimensionality
           ! of perturbations in an earlier setup phase and store that as a 
           ! global variable
           
           ! Reinstate perts_for_xcint assignments once connected
          
           case (OPENRSP_GEO_PERT)
           
                ls_pert_orders(OPENRSP_GEO_PERT) = ls_pert_orders(OPENRSP_GEO_PERT) + 1
                perts_int(i, 3) = 3 * num_atoms_in_mol
                perts_for_xcint(i) = XCINT_PERT_GEO
                
           case (OPENRSP_EL_PERT)
           
                ls_pert_orders(OPENRSP_EL_PERT) = ls_pert_orders(OPENRSP_EL_PERT) + 1
                perts_int(i, 3) = 3
                perts_for_xcint(i) = XCINT_PERT_EL
                
           case (OPENRSP_ELGR_PERT)
           
                ls_pert_orders(OPENRSP_ELGR_PERT) = ls_pert_orders(OPENRSP_ELGR_PERT) + 1
                perts_int(i, 3) = 6
!                 perts_for_xcint(i) = XCINT_PERT_ELGR
                
           case (OPENRSP_MAG_PERT)
           
                ls_pert_orders(OPENRSP_MAG_PERT) = ls_pert_orders(OPENRSP_MAG_PERT) + 1
                perts_int(i, 3) = 3
                perts_for_xcint(i) = XCINT_PERT_MAG_LAO
                
           case (OPENRSP_MAG0_PERT)
           
                ls_pert_orders(OPENRSP_MAG0_PERT) = ls_pert_orders(OPENRSP_MAG0_PERT) + 1
                perts_int(i, 3) = 3
                perts_for_xcint(i) = XCINT_PERT_MAG_CGO
           
           case default
           
              ! Error case: Unrecognized perturbation category
           
           end select
        
        end do


        
        ! Make offset array for density matrices to update upon completion of a freq config
        allocate(dmat_offsets(dmat_num_tuple))
        dmat_offsets = 0
        
        
        ! Call recursive routine (using only pids) to determine powerset subset ordering: 
        ! Answer is array of pid datatype instances
        
        allocate(pert_powerset(2**xc_len_tuple))
        k = 1
        m = 1
        
        pert%npert = xc_len_tuple
        allocate(pert%pid(xc_len_tuple))
        pert%pid = (/(i, i = 1, xc_len_tuple)/)
        pert_powerset(1)%npert = 0
        
        call ls_openrsp_powerset(pert, m, 2**xc_len_tuple, pert_powerset)
        

        m = 0
        
        ! Create initial "macro offsets" for dmat tuple
        ! For each frequency configuration:
        do i = 1, num_freq_configs
        
           ! Update perturbation array with correct frequency category information
           do j = 1, xc_len_tuple
           
              perts_int(j, 2) = pert_freq_category(m + j)
           
           end do
        
           dmat_offsets(1) = 1
           
           do j = 2, dmat_num_tuple
           
              ! Find pids, construct temp pert integer array, get size and increment
              curr_npert = pert_powerset(dmat_idx_tuple(j))%npert
              
              allocate(curr_pert_int(curr_npert, 3))
              
              do k = 1, curr_npert
              
                 curr_pid = pert_powerset(dmat_idx_tuple(j))%pid(k)
                 curr_pert_int(k, :) = perts_int(curr_pid, :)
                 
              end do
              
              ! Find property size
        
              nblks = get_num_blks(curr_npert, curr_pert_int)
              
              allocate(blk_sizes(nblks))
              allocate(blk_info(nblks, 3))
           
              blk_info = get_blk_info(nblks, curr_npert, curr_pert_int)
           
              blk_sizes = get_triangular_sizes(nblks, blk_info(1:nblks, 2), &
                                                      blk_info(1:nblks, 3))
                                                   

              ! Increase offsets                                                   
              dmat_offsets(j) = dmat_offsets(j) + product(blk_sizes)
                                                   
              deallocate(blk_info)
              deallocate(blk_sizes)
              
              deallocate(curr_pert_int)
              
           end do
           
           m = m + xc_len_tuple
           
        end do
        
        
        ! The previous loop gave size of each block of dmats
        ! Now make accumulated offset
        do i = dmat_num_tuple, 1, -1
        
           dmat_offsets(i) = (-1) * dmat_offsets(i) + sum(dmat_offsets(1:i))
           
        end do
        
!         write(*,*) 'Preparing to make xc call'
        
        ! Prepare and make XCint call
        
        ans_offset = 0
        
        m = 0

        ! Size of basis set and it square for indexing and allocation
        nbast = ls_integral_cfg%nbast
        nbsq = nbast*nbast
        
        ! allocates memory for density matrices used by XCint
        allocate(dmat(dmat_num_tuple*nbast*nbast))
        dmat = 0.0d0
        
        ! First matrix is always unperturbed D
        ! converts unperturbed density matrix to LSDALTON Matrix type
        ! Assuming real unperturbed density matrix
        call ls_qcmatrix_get_host_mat(dens_mat(1), &
                                      QREALMAT,    &
                                      ptr_dens_mat)
        call mat_to_full(ptr_dens_mat,1E0_realk,dmat(1:nbsq))

        ! allocates memory for results from XCint        
        allocate(vxc(nbast*nbast))
        call mat_init(vxc_mat,nbast,nbast)

        ! For each frequency configuration:
        do i = 1, num_freq_configs
        
           ! Update perturbation array with correct frequency category information
           do j = 1, xc_len_tuple
           
              perts_int(j, 2) = pert_freq_category(m + j)
           
           end do
        
           ! Find property size and block information and make indices
        
           nblks = get_num_blks(xc_len_tuple, perts_int)
           
           allocate(blk_sizes(nblks))
           allocate(blk_info(nblks, 3))
           
           blk_info = get_blk_info(nblks, xc_len_tuple, perts_int)
           
           blk_sizes = get_triangular_sizes(nblks, blk_info(1:nblks, 2), &
                                                   blk_info(1:nblks, 3))
                                                   
           allocate(indices(product(blk_sizes), xc_len_tuple))
           
           call make_triangulated_indices(nblks, blk_info, product(blk_sizes), indices)
           

!            write(*,*) 'I made indices', indices
           
           ! For each index in property:
           do j = 1, size(indices,1)
           
!               write(*,*) 'index is', indices(j,:)
           
              allocate(curr_offsets(dmat_num_tuple))           
           
              ! Get appropriate intra-block, intra-freq-cfg offsets for fetching from big dmat array
              do n = 2, dmat_num_tuple
              
                 curr_npert = pert_powerset(dmat_idx_tuple(n))%npert
                 
                 allocate(curr_pert_int(curr_npert, 3))
                 allocate(curr_ind(curr_npert))
              
                 do k = 1, curr_npert
              
                    curr_pid = pert_powerset(dmat_idx_tuple(n))%pid(k)
                    curr_ind(k) = indices(j,curr_pid)
                    curr_pert_int(k, :) = perts_int(curr_pid, :)
                    
                 end do
                 
                 curr_nblks = get_num_blks(curr_npert, curr_pert_int)
           
                 allocate(curr_blk_sizes(curr_nblks))
                 allocate(curr_blk_info(curr_nblks, 3))
          
                 curr_blk_info = get_blk_info(curr_nblks, curr_npert, curr_pert_int)
           
                 curr_blk_sizes = get_triangular_sizes(curr_nblks, blk_info(1:curr_nblks, 2), &
                                                       blk_info(1:curr_nblks, 3))
                 
                 curr_offsets(n) = get_triang_blks_offset(curr_nblks, curr_npert, curr_blk_info, &
                                                       curr_blk_sizes, curr_ind)
                 
                 deallocate(curr_blk_info)
                 deallocate(curr_blk_sizes)
                 deallocate(curr_pert_int)
                 deallocate(curr_ind)
                 
              end do
              
              ! Fill dmat holder array using available offset data for addressing
              do n = 2, dmat_num_tuple

                 write(*,*) 'dmat holder pos', n, 'from big dmat pos', dmat_offsets(n) + curr_offsets(n)
              
                 call ls_qcmatrix_get_host_mat(dens_mat(dmat_offsets(n) + curr_offsets(n)), &
                                               QREALMAT, ptr_dens_mat)
                 call mat_to_full(ptr_dens_mat,1E0_realk,dmat((n - 1) * nbsq + 1 : n * nbsq))
                            
              end do
           
              ! For GEO perturbations: Make "component" array from appropriate subset of current
              ! index to give XCint           
           
              allocate(geo_components(2*ls_pert_orders(OPENRSP_GEO_PERT)))
              
              k = 1
              
              do n = 1, xc_len_tuple
              
                 if (perts_int(n, 1) == OPENRSP_GEO_PERT) then
                    
                    geo_components(k) = indices(j,n)
                    geo_components(k + 1) = indices(j,n)
                 
                    k = k + 2
                 
                 end if
              
              end do
           
           
              ! Initialize tmp matrix for answer storage (now dummy code)
!               call mat_init(tmp_mat,     &
!                             ls_integral_cfg%nbast, &
!                             ls_integral_cfg%nbast)
                               
           
           
              ! Increment answer holder array counter by one
              ans_offset = ans_offset + 1
              
              ! Make XCint call
              
              ! FIXME (MaR): some arguments may not be c type
              ! (dmat_num_tuple, dmat_idx_tuple and more)
              ! Find out the best way to handle this
              ! Removed dmat_to_comp_argument
              
!               write(*,*) 'about to go oob'
!               write(*,*) size(dmat_idx_tuple)
!               write(*,*) dmat_idx_tuple(1:3)
!               write(*,*) 'passed oob'
!               
              
              do t = 1, dmat_num_tuple
              
                 write(*,*) 'dmat', t
                 write(*,*) dmat((t - 1)*nbast*nbast + 1:(t)*nbast*nbast)
                 write(*,*) ' '
              
              end do
              
              write(*,*) 'perturbations', perts_for_xcint
              write(*,*) 'perturbation indices', (/(dmat_idx_tuple(t) - 1, t = 1, size(dmat_idx_tuple))/)

              vxc = 0.0d0
              
              call xcint_integrate(mode=XCINT_MODE_RKS,               &
                                   num_perturbations=xc_num_pert,&
                                   perturbations=perts_for_xcint, &
                                   components=geo_components,               &
                                   num_dmat=dmat_num_tuple,               &
                                   perturbation_indices= &
                                   (/(dmat_idx_tuple(t) - 1, t = 1, size(dmat_idx_tuple))/),    &
                                   dmat=dmat,                         &
                                   get_exc=0,                            &
                                   exc=dummy,          &
                                   get_vxc=1,                            &
                                   vxc=vxc, &
                                   num_electrons=num_electrons)

              write(*,*) 'vxc result', vxc                     
                                   

              ! Assign result to answer array (now dummy code)
              ! val_int(ans_offset) = val_int(ans_offset) + tmp_mat

!FIXME: whenever XCint accepts complex density matrices, the following
!conversion and addition should be updated too
              ! converts XC contribution to LSDALTON Matrix type
              call ls_qcmatrix_get_host_mat(val_int(ans_offset), &
                                            QREALMAT,            &
                                            ptr_val_int)
              call mat_set_from_full(vxc,1E0_realk,vxc_mat)
              call mat_daxpy(1E0_realk,vxc_mat,ptr_val_int)

              
              ! Deallocate/destroy tmp matrix (now dummy code)
              ! call mat_deallocate(tmp_mat)
           
           
           
              deallocate(geo_components)
              deallocate(curr_offsets)
           
           end do
           
           deallocate(indices)
           deallocate(blk_info)
           deallocate(blk_sizes)
           
           ! Increment elements in block offset array for density matrices
           do j = 2, dmat_num_tuple
           
           
              ! Find pids, construct temp pert integer array, get size and increment
              curr_npert = pert_powerset(dmat_idx_tuple(j))%npert
              
              allocate(curr_pert_int(curr_npert, 3))
              
              do k = 1, curr_npert
              
                 curr_pid = pert_powerset(dmat_idx_tuple(j))%pid(k)
              
                 curr_pert_int(k, :) = perts_int(curr_pid, :)
                 
              end do
              
              ! Find property size
        
              nblks = get_num_blks(curr_npert, curr_pert_int)
           
              allocate(blk_sizes(nblks))
              allocate(blk_info(nblks, 3))
           
              blk_info = get_blk_info(nblks, curr_npert, curr_pert_int)
           
              blk_sizes = get_triangular_sizes(nblks, blk_info(1:nblks, 2), &
                                                      blk_info(1:nblks, 3))
                                                   
              dmat_offsets(j) = dmat_offsets(j) + product(blk_sizes)
                                                   
              deallocate(blk_info)
              deallocate(blk_sizes)
              
              deallocate(curr_pert_int)
              
           end do
           
           m = m + xc_len_tuple
           
        end do

        call mat_free(vxc_mat)
        deallocate(dmat)
        deallocate(vxc)
100     format("ls_openrsp_xc_mat>> ",4I8)
#else
        ! configuration of integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
        ! gets configuration of integrals
        call c_f_pointer(user_ctx, ls_integral_cfg)
        call lsquit('ls_openrsp_xc_mat>> not implemented without XCint', &
                    ls_integral_cfg%lupri)
#endif
    end subroutine
    
    
    !> \brief Callback subroutine for expectation value-type XC contributions
!> \author M. Ringholm
!> \date 2016
!> \param xc_len_tuple Number of perturbations in tuple
!> \param xc_pert_tuple Perturbation tuple
!> \param num_freq_configs Number of frequency configurations
!> \param pert_freq_category Frequency categories
!> \param dmat_num_tuple Number of subsets in density matrix tuple
!> \param dmat_idx_tuple Subset placement in canonically ordered superset
!> \param num_dmat Total number of perturbed density matrices
!> \param dens_mat Perturbed density matrices
!> \param user_ctx User context
!> \param num_exp Length of returned array
!> \return val_exp XC contribution to be returned
    subroutine ls_openrsp_xc_exp(xc_len_tuple,       &
                                 xc_pert_tuple,      &
                                 num_freq_configs,   &
                                 pert_freq_category, &
                                 dmat_num_tuple,     &
                                 dmat_idx_tuple,     &
                                 num_dmat,           &
                                 dens_mat,           &
                                 user_ctx,           &
                                 num_exp,            &
                                 val_exp)
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,   &
                                     mat_assign, &
                                     mat_free,   &
                                     mat_daxpy,   &
                                     mat_set_from_full,   &
                                     mat_to_full
#if defined(ENABLE_XCINT)
        use lsdalton_xcint_interface, only: xcint_set_grid, &
                                            xcint_integrate, &
                                            XCINT_MODE_RKS, &
                                            XCINT_PERT_EL, &
                                            XCINT_PERT_GEO, &
                                            XCINT_PERT_MAG_CGO, &
                                            XCINT_PERT_MAG_LAO
#endif
        integer(kind=INTK), intent(in) :: xc_len_tuple, num_freq_configs
        integer(kind=QcPertInt), intent(in) :: xc_pert_tuple(xc_len_tuple)
        integer(kind=INTK), intent(in) :: pert_freq_category(xc_len_tuple * num_freq_configs)
        integer(kind=INTK), intent(in) :: dmat_num_tuple, num_dmat
        integer(kind=INTK), intent(in) :: dmat_idx_tuple(dmat_num_tuple)
        type(QcMat), intent(in) :: dens_mat(num_dmat)
        type(C_PTR), intent(in) :: user_ctx
        integer(kind=INTK), intent(in) :: num_exp
        real(kind=realk), intent(inout) :: val_exp(2*num_exp)
#if defined(ENABLE_XCINT)
        ! configuration of integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
        ! temporary results from LSDALTON
        real(kind=realk), allocatable :: tmp_exp(:)
        ! offset of expectation values
        integer(kind=INTK) offset_exp
        ! error information, loop counters
        integer(kind=4) ierr
        integer(kind=INTK) i, j, k, m, n, p, s, t, v
        
        integer :: perts_for_xcint(xc_len_tuple)
        integer :: xc_num_pert, ans_offset, curr_nblks, curr_npert, curr_pid, nblks,nbast,nbsq
        integer, allocatable, dimension(:) :: geo_components, dmat_offsets, blk_sizes
        integer, allocatable, dimension(:) :: curr_offsets, curr_ind, curr_blk_sizes
        
        type(pid_tuple) :: pert
        type(pid_tuple), dimension(:), allocatable :: pert_powerset
        
        ! Simplified integer perturbation tuple array
        integer, allocatable, dimension(:,:) :: perts_int, curr_pert_int, blk_info, indices
        integer, allocatable, dimension(:,:) :: curr_blk_info
        
        ! LSDalton Matrix pointer to the density matrix
        type(Matrix), pointer :: ptr_dens_mat
        ! full array for density matrices used by XCint
        real(kind=realk), allocatable :: dmat(:)
        ! dummy matrix for passing to xcint
        real(kind=realk), allocatable :: dummy_vxc(:)
        

        real(kind=realk) :: tmp_xc_val, num_electrons
        
        integer :: mode
        
        ! gets configuration of integrals
        call c_f_pointer(user_ctx, ls_integral_cfg)

!         return
        
        call xcint_set_grid()
        
        ! gets configuration of integrals
        call c_f_pointer(user_ctx, ls_integral_cfg)

        xc_num_pert = xc_len_tuple
        
        ! Setup perturbation information
        ! Includes setup of perturbation specification data for XCint

!FIXME: the determination of \var{ls_pert_orders} should be performed in ls_openrsp_perturbations.F90, such as the subroutine ls_openrsp_get_pert_orders()
        ls_pert_orders = 0
        
        allocate(perts_int(xc_len_tuple, 3))
        
        do i = 1, xc_len_tuple
        
           perts_int(i, 1) = xc_pert_tuple(i)
        
           select case (xc_pert_tuple(i))
           
           ! It may be desirable to make some holder array for dimensionality
           ! of perturbations in an earlier setup phase and store that as a 
           ! global variable
           
           ! Reinstate perts_for_xcint assignments once connected
          
           case (OPENRSP_GEO_PERT)
           
                ls_pert_orders(OPENRSP_GEO_PERT) = ls_pert_orders(OPENRSP_GEO_PERT) + 1
                perts_int(i, 3) = 3 * num_atoms_in_mol
                perts_for_xcint(i) = XCINT_PERT_GEO
                
           case (OPENRSP_EL_PERT)
           
                ls_pert_orders(OPENRSP_EL_PERT) = ls_pert_orders(OPENRSP_EL_PERT) + 1
                perts_int(i, 3) = 3
                perts_for_xcint(i) = XCINT_PERT_EL
                
           case (OPENRSP_ELGR_PERT)
           
                ls_pert_orders(OPENRSP_ELGR_PERT) = ls_pert_orders(OPENRSP_ELGR_PERT) + 1
                perts_int(i, 3) = 6
!                 perts_for_xcint(i) = XCINT_PERT_ELGR
                
           case (OPENRSP_MAG_PERT)
           
                ls_pert_orders(OPENRSP_MAG_PERT) = ls_pert_orders(OPENRSP_MAG_PERT) + 1
                perts_int(i, 3) = 3
                perts_for_xcint(i) = XCINT_PERT_MAG_LAO
                
           case (OPENRSP_MAG0_PERT)
           
                ls_pert_orders(OPENRSP_MAG0_PERT) = ls_pert_orders(OPENRSP_MAG0_PERT) + 1
                perts_int(i, 3) = 3
                perts_for_xcint(i) = XCINT_PERT_MAG_CGO
           
           case default
           
              ! Error case: Unrecognized perturbation category
           
           end select
        
        end do


        
        ! Make offset array for density matrices to update upon completion of a freq config
        allocate(dmat_offsets(dmat_num_tuple))
        dmat_offsets = 0
        
        
        ! Call recursive routine (using only pids) to determine powerset subset ordering: 
        ! Answer is array of pid datatype instances
        
        allocate(pert_powerset(2**xc_len_tuple))
        k = 1
        m = 1
        
        pert%npert = xc_len_tuple
        allocate(pert%pid(xc_len_tuple))
        pert%pid = (/(i, i = 1, xc_len_tuple)/)
        pert_powerset(1)%npert = 0
        
        call ls_openrsp_powerset(pert, m, 2**xc_len_tuple, pert_powerset)
        

        m = 0
        
        ! Create initial "macro offsets" for dmat tuple
        ! For each frequency configuration:
        do i = 1, num_freq_configs
        
           ! Update perturbation array with correct frequency category information
           do j = 1, xc_len_tuple
           
              perts_int(j, 2) = pert_freq_category(m + j)
           
           end do
        
           dmat_offsets(1) = 1
           
           do j = 2, dmat_num_tuple
           
              ! Find pids, construct temp pert integer array, get size and increment
              curr_npert = pert_powerset(dmat_idx_tuple(j))%npert
              
              allocate(curr_pert_int(curr_npert, 3))
              
              do k = 1, curr_npert
              
                 curr_pid = pert_powerset(dmat_idx_tuple(j))%pid(k)
                 curr_pert_int(k, :) = perts_int(curr_pid, :)
                 
              end do
              
              ! Find property size
        
              nblks = get_num_blks(curr_npert, curr_pert_int)
              
              allocate(blk_sizes(nblks))
              allocate(blk_info(nblks, 3))
           
              blk_info = get_blk_info(nblks, curr_npert, curr_pert_int)
           
              blk_sizes = get_triangular_sizes(nblks, blk_info(1:nblks, 2), &
                                                      blk_info(1:nblks, 3))
                                                   

              ! Increase offsets                                                   
              dmat_offsets(j) = dmat_offsets(j) + product(blk_sizes)
                                                   
              deallocate(blk_info)
              deallocate(blk_sizes)
              
              deallocate(curr_pert_int)
              
           end do
           
           m = m + xc_len_tuple
           
        end do
        
        
        ! The previous loop gave size of each block of dmats
        ! Now make accumulated offset
        do i = dmat_num_tuple, 1, -1
        
           dmat_offsets(i) = (-1) * dmat_offsets(i) + sum(dmat_offsets(1:i))
           
        end do
        
!         write(*,*) 'Preparing to make xc call'
        
        ! Prepare and make XCint call
        
        ans_offset = 0
        
        m = 0
        
        
        
        
        ! Size of basis set and it square for indexing and allocation
        nbast = ls_integral_cfg%nbast
        nbsq = nbast*nbast
        
        ! allocates memory for density matrices used by XCint
        allocate(dmat(dmat_num_tuple*nbsq))
        dmat = 0.0d0
        
        ! First matrix is always unperturbed D
        ! converts unperturbed density matrix to LSDALTON Matrix type
        ! Assuming real unperturbed density matrix
        call ls_qcmatrix_get_host_mat(dens_mat(1), &
                                      QREALMAT,    &
                                      ptr_dens_mat)
        call mat_to_full(ptr_dens_mat,1E0_realk,dmat(1:nbsq))
        
        ! allocate dummy vxc argument
        allocate(dummy_vxc(nbast*nbast))
        dummy_vxc = 0.0d0
        
        


        ! For each frequency configuration:
        do i = 1, num_freq_configs
        
           ! Update perturbation array with correct frequency category information
           do j = 1, xc_len_tuple
           
              perts_int(j, 2) = pert_freq_category(m + j)
           
           end do
        
           ! Find property size and block information and make indices
        
           nblks = get_num_blks(xc_len_tuple, perts_int)
           
           allocate(blk_sizes(nblks))
           allocate(blk_info(nblks, 3))
           
           blk_info = get_blk_info(nblks, xc_len_tuple, perts_int)
           
           blk_sizes = get_triangular_sizes(nblks, blk_info(1:nblks, 2), &
                                                   blk_info(1:nblks, 3))
                                                   
           allocate(indices(product(blk_sizes), xc_len_tuple))
           
           call make_triangulated_indices(nblks, blk_info, product(blk_sizes), indices)
           

!            write(*,*) 'I made indices', indices
           
           ! For each index in property:
           do j = 1, size(indices,1)
           
!               write(*,*) 'index is', indices(j,:)
           
              allocate(curr_offsets(dmat_num_tuple))           
           
              ! Get appropriate intra-block, intra-freq-cfg offsets for fetching from big dmat array
              do n = 2, dmat_num_tuple
              
                 curr_npert = pert_powerset(dmat_idx_tuple(n))%npert
                 
                 allocate(curr_pert_int(curr_npert, 3))
                 allocate(curr_ind(curr_npert))
              
                 do k = 1, curr_npert
              
                    curr_pid = pert_powerset(dmat_idx_tuple(n))%pid(k)
                    curr_ind(k) = indices(j,curr_pid)
                    curr_pert_int(k, :) = perts_int(curr_pid, :)
                    
                 end do
                 
                 curr_nblks = get_num_blks(curr_npert, curr_pert_int)
           
                 allocate(curr_blk_sizes(curr_nblks))
                 allocate(curr_blk_info(curr_nblks, 3))
          
                 curr_blk_info = get_blk_info(curr_nblks, curr_npert, curr_pert_int)
           
                 curr_blk_sizes = get_triangular_sizes(curr_nblks, blk_info(1:curr_nblks, 2), &
                                                       blk_info(1:curr_nblks, 3))
                 
                 curr_offsets(n) = get_triang_blks_offset(curr_nblks, curr_npert, curr_blk_info, &
                                                       curr_blk_sizes, curr_ind)
                 
                 deallocate(curr_blk_info)
                 deallocate(curr_blk_sizes)
                 deallocate(curr_pert_int)
                 deallocate(curr_ind)
                 
              end do
              
              ! Fill dmat holder array using available offset data for addressing
              do n = 2, dmat_num_tuple

                 write(*,*) 'dmat holder pos', n, 'from big dmat pos', dmat_offsets(n) + curr_offsets(n)
              
                 call ls_qcmatrix_get_host_mat(dens_mat(dmat_offsets(n) + curr_offsets(n)), &
                                               QREALMAT, ptr_dens_mat)
                 call mat_to_full(ptr_dens_mat,1E0_realk,dmat((n - 1) * nbsq + 1 : n * nbsq))
                            
              end do
           
              ! For GEO perturbations: Make "component" array from appropriate subset of current
              ! index to give XCint           
           
              allocate(geo_components(2*ls_pert_orders(OPENRSP_GEO_PERT)))
              
              k = 1
              
              do n = 1, xc_len_tuple
              
                 if (perts_int(n, 1) == OPENRSP_GEO_PERT) then
                    
                    geo_components(k) = indices(j,n)
                    geo_components(k + 1) = indices(j,n)
                 
                    k = k + 2
                 
                 end if
              
              end do
           
           
           
           
              ! Increment answer holder array counter by one
              ans_offset = ans_offset + 1
              
              tmp_xc_val = 0.0d0
              
              
              write(*,*) 'XC exp argument summary:'
              write(*,*) 'num perturbations', xc_num_pert
              write(*,*) 'perturbations', perts_for_xcint
              write(*,*) 'components', geo_components
              write(*,*) 'num dmat', dmat_num_tuple
              
              do t = 1, dmat_num_tuple
              
                 write(*,*) 'dmat', t
                 write(*,*) dmat((t - 1)*nbast*nbast + 1:(t)*nbast*nbast)
                 write(*,*) ' '
              
              end do
              write(*,*) 'perturbation indices', (/(dmat_idx_tuple(t) - 1, t = 1, size(dmat_idx_tuple))/)
              

              call xcint_integrate(mode=XCINT_MODE_RKS,               &
                                   num_perturbations=xc_num_pert,&
                                   perturbations=perts_for_xcint, &
                                   components=geo_components,               &
                                   num_dmat=dmat_num_tuple,               &
!                                    perturbation_indices=dmat_idx_tuple,    &
                                   perturbation_indices= &
                                   (/(dmat_idx_tuple(t) - 1, t = 1, size(dmat_idx_tuple))/),    &
                                   dmat=dmat,                         &
                                   get_exc=1,                            &
                                   exc=tmp_xc_val,          &
                                   get_vxc=0,                            &
                                   vxc=dummy_vxc, &
                                   num_electrons=num_electrons)
              
              
              
              write(*,*) 'result from xc exp', tmp_xc_val
              
              
              ! FIXME (MaR): some arguments may not be c type
              ! (dmat_num_tuple, dmat_idx_tuple and more)
              ! Find out the best way to handle this
              ! Removed dmat_to_comp_argument
!               call xcint_wakeup_workers()
!               call xcint_integrate(XCINT_MODE_RKS,               &
!                                    xc_num_pert,                 &
!                                    perts_for_xcint,              &
!                                    geo_components,               &
!                                    dmat_num_tuple,               &
!                                    dmat_idx_tuple,               &
!                                    dmat,                         &
!                                    1,                            &
!                                    tmp_xc_val,                   &
!                                    0)
              
              
              ! Add returned data to appropriate answer holder array element
              val_exp(2 * ans_offset - 1) = val_exp(2 * ans_offset - 1 ) + tmp_xc_val


           
           
           
              deallocate(geo_components)
              deallocate(curr_offsets)
           
           end do
           
           deallocate(indices)
           deallocate(blk_info)
           deallocate(blk_sizes)
           
           ! Increment elements in block offset array for density matrices
           do j = 2, dmat_num_tuple
           
           
              ! Find pids, construct temp pert integer array, get size and increment
              curr_npert = pert_powerset(dmat_idx_tuple(j))%npert
              
              allocate(curr_pert_int(curr_npert, 3))
              
              do k = 1, curr_npert
              
                 curr_pid = pert_powerset(dmat_idx_tuple(j))%pid(k)
              
                 curr_pert_int(k, :) = perts_int(curr_pid, :)
                 
              end do
              
              ! Find property size
        
              nblks = get_num_blks(curr_npert, curr_pert_int)
           
              allocate(blk_sizes(nblks))
              allocate(blk_info(nblks, 3))
           
              blk_info = get_blk_info(nblks, curr_npert, curr_pert_int)
           
              blk_sizes = get_triangular_sizes(nblks, blk_info(1:nblks, 2), &
                                                      blk_info(1:nblks, 3))
                                                   
              dmat_offsets(j) = dmat_offsets(j) + product(blk_sizes)
                                                   
              deallocate(blk_info)
              deallocate(blk_sizes)
              
              deallocate(curr_pert_int)
              
           end do
           
           m = m + xc_len_tuple
           
        end do
        
        deallocate(dummy_vxc)
        
        deallocate(dmat)
        
        
!         xc_num_pert = xc_len_tuple
!         
!         ! Setup perturbation information
!         ! Includes setup of perturbation specification data for XCint
!
!FIXME: the determination of \var{ls_pert_orders} should be performed in ls_openrsp_perturbations.F90, such as the subroutine ls_openrsp_get_pert_orders()
!         ls_pert_orders = 0
!         
!         allocate(perts_int(xc_len_tuple, 3))
!         
!         do i = 1, xc_len_tuple
!         
!            perts_int(i, 1) = xc_pert_tuple(i)
!         
!            select case (xc_pert_tuple(i))
!            
!            ! It may be desirable to make some holder array for dimensionality
!            ! of perturbations in an earlier setup phase and store that as a 
!            ! global variable
!            
!            ! Reinstate perts_for_xcint assignments once connected
!           
!            case (OPENRSP_GEO_PERT)
!            
!                 ls_pert_orders(OPENRSP_GEO_PERT) = ls_pert_orders(OPENRSP_GEO_PERT) + 1
!                 perts_int(i, 3) = 3 ! * num_atoms ! Find how to get number of atoms
! !                 perts_for_xcint(i) = XCINT_PERT_GEO
!                 
!            case (OPENRSP_EL_PERT)
!            
!                 ls_pert_orders(OPENRSP_EL_PERT) = ls_pert_orders(OPENRSP_EL_PERT) + 1
!                 perts_int(i, 3) = 3
! !                 perts_for_xcint(i) = XCINT_PERT_EL
!                 
!            case (OPENRSP_ELGR_PERT)
!            
!                 ls_pert_orders(OPENRSP_ELGR_PERT) = ls_pert_orders(OPENRSP_ELGR_PERT) + 1
!                 perts_int(i, 3) = 6
! !                 perts_for_xcint(i) = XCINT_PERT_ELGR
!                 
!            case (OPENRSP_MAG_PERT)
!            
!                 ls_pert_orders(OPENRSP_MAG_PERT) = ls_pert_orders(OPENRSP_MAG_PERT) + 1
!                 perts_int(i, 3) = 3
! !                 perts_for_xcint(i) = XCINT_PERT_MAG
!                 
!            case (OPENRSP_MAG0_PERT)
!            
!                 ls_pert_orders(OPENRSP_MAG0_PERT) = ls_pert_orders(OPENRSP_MAG0_PERT) + 1
!                 perts_int(i, 3) = 3
! !                 perts_for_xcint(i) = XCINT_PERT_MAG0
!            
!            case default
!            
!               ! Error case: Unrecognized perturbation category
!            
!            end select
!         
!         end do
! 
! 
!         
!         ! Make offset array for density matrices to update upon completion of a freq config
!         allocate(dmat_offsets(dmat_num_tuple))
!         dmat_offsets = 0
!         
!         
!         ! Call recursive routine (using only pids) to determine powerset subset ordering: 
!         ! Answer is array of pid datatype instances
!         
!         allocate(pert_powerset(2**xc_len_tuple))
!         m = 1
!         
!         pert%npert = xc_len_tuple
!         allocate(pert%pid(xc_len_tuple))
!         pert%pid = (/(i, i = 1, xc_len_tuple)/)
!         
!         call ls_openrsp_powerset(pert, m, 2**xc_len_tuple, pert_powerset)
!         
! 
!         m = 0
!         
!         ! Create initial "macro offsets" for dmat tuple
!         ! For each frequency configuration:
!         do i = 1, num_freq_configs
!         
!            ! Update perturbation array with correct frequency category information
!            do j = 1, xc_len_tuple
!            
!               perts_int(j, 2) = pert_freq_category(m + j)
!            
!            end do
!         
!            
!            
!            do j = 1, dmat_num_tuple - 1
!            
!               ! Find pids, construct temp pert integer array, get size and increment
!               curr_npert = pert_powerset(dmat_idx_tuple(j))%npert
!               
!               allocate(curr_pert_int(curr_npert, 3))
!               
!               do k = 1, curr_npert
!               
!                  curr_pid = pert_powerset(dmat_idx_tuple(j))%pid(k)
!               
!                  curr_pert_int(k, :) = perts_int(curr_pid, :)
!                  
!               end do
!               
!               ! Find property size
!         
!               nblks = get_num_blks(xc_len_tuple, curr_pert_int)
!            
!               allocate(blk_sizes(nblks))
!               allocate(blk_info(nblks, 3))
!            
!               blk_info = get_blk_info(nblks, xc_len_tuple, curr_pert_int)
!            
!               blk_sizes = get_triangular_sizes(nblks, blk_info(1:nblks, 2), &
!                                                       blk_info(1:nblks, 3))
!                                                    
! 
!               ! Increase offsets                                                   
!               dmat_offsets(j) = dmat_offsets(j) + product(blk_sizes)
!                                                    
!               deallocate(blk_info)
!               deallocate(blk_sizes)
!               
!            end do
!            
!            m = m + xc_len_tuple
!            
!         end do
!         
!         ! The previous loop gave size of each block of dmats
!         ! Now make accumulated offset
!         do i = dmat_num_tuple, 1, -1
!         
!            dmat_offsets(i) = (-1) * dmat_offsets(i) + sum(dmat_offsets(1:i))
!         
!         end do
!         
!         
!         ! Prepare and make XCint call
!         
!         ans_offset = 0
!         ! For each frequency configuration:
!         do i = 1, num_freq_configs
!         
!            ! Update perturbation array with correct frequency category information
!            do j = 1, xc_len_tuple
!            
!               perts_int(j, 2) = pert_freq_category(m + j)
!            
!            end do
!         
!            ! Find property size and block information and make indices
!         
!            nblks = get_num_blks(xc_len_tuple, perts_int)
!            
!            allocate(blk_sizes(nblks))
!            allocate(blk_info(nblks, 3))
!            
!            blk_info = get_blk_info(nblks, xc_len_tuple, perts_int)
!            
!            blk_sizes = get_triangular_sizes(nblks, blk_info(1:nblks, 2), &
!                                                    blk_info(1:nblks, 3))
!                                                    
!            allocate(indices(product(blk_sizes), xc_len_tuple))
!            
!            call make_triangulated_indices(nblks, blk_info, product(blk_sizes), indices)
!            
! 
!            ! For each index in property:
!            do j = 1, size(indices,1)
!            
!               allocate(curr_offsets(dmat_num_tuple))           
!            
!               ! Get appropriate intra-block, intra-freq-cfg offsets for fetching from big dmat array
!               do n = 1, dmat_num_tuple
!               
!                  curr_npert = pert_powerset(dmat_idx_tuple(n))%npert
!                  
!                  allocate(curr_pert_int(curr_npert, 3))
!                  allocate(curr_ind(curr_npert))
!               
!                  do k = 1, curr_npert
!               
!                     curr_pid = pert_powerset(dmat_idx_tuple(n))%pid(k)
!                     curr_ind(k) = indices(j,curr_pid)
!                     curr_pert_int(k, :) = perts_int(curr_pid, :)
!                     
!                  end do
!                  
!                  
!                  curr_nblks = get_num_blks(xc_len_tuple, curr_pert_int)
!            
!                  allocate(curr_blk_sizes(curr_nblks))
!                  allocate(curr_blk_info(curr_nblks, 3))
!            
!                  curr_blk_info = get_blk_info(curr_nblks, curr_npert, curr_pert_int)
!            
!                  curr_blk_sizes = get_triangular_sizes(curr_nblks, blk_info(1:curr_nblks, 2), &
!                                                        blk_info(1:curr_nblks, 3))
!                                                    
!                  
!                  curr_offsets(n) = get_triang_blks_offset(curr_nblks, curr_npert, curr_blk_info, &
!                                                        curr_blk_sizes, curr_ind)
!                  
!                  
!                  deallocate(curr_blk_info)
!                  deallocate(curr_blk_sizes)
!                  deallocate(curr_pert_int)
!                  deallocate(curr_ind)
!                  
!               end do
!            
!               ! Create appropriate dmat holder array and fill using available offset data
!               ! for addressing
!            
!               allocate(dmat_holder_array(dmat_num_tuple))
!               
!               do n = 1, dmat_num_tuple
!               
!                  ! Or use QcMat assignment
!                  dmat_holder_array(n) = dens_mat(dmat_offsets(n) + curr_offsets(n))                 
!               
!               end do
!            
!               ! For GEO perturbations: Make "component" array from appropriate subset of current
!               ! index to give XCint           
!            
!               allocate(geo_components(2*ls_pert_orders(OPENRSP_GEO_PERT)))
!               
!               k = 1
!               
!               do n = 1, xc_len_tuple
!               
!                  if (perts_int(i, 1) == OPENRSP_GEO_PERT) then
!                     
!                     geo_components(k) = indices(j,n)
!                     geo_components(k + 1) = indices(j,n)
!                  
!                     k = k + 2
!                  
!                  end if
!               
!               end do
!            
!               ! Increment answer holder array counter by one
!               ans_offset = ans_offset + 1
!               
!               tmp_xc_val = (/0.0/)
!               
!               ! Make XCint call
!               
!               ! FIXME (MaR): some arguments may not be c type
!               ! (dmat_num_tuple, dmat_idx_tuple and more)
!               ! Find out the best way to handle this
!               ! Removed dmat_to_comp_argument
! !               call xcint_wakeup_workers()
! !               call xcint_integrate(XCINT_MODE_RKS,               &
! !                                    xc_num_pert,                 &
! !                                    perts_for_xcint,              &
! !                                    geo_components,               &
! !                                    dmat_num_tuple,               &
! !                                    dmat_idx_tuple,               &
! !                                    dmat_holder_array,            &
! !                                    1,                            &
! !                                    tmp_xc_val,                   &
! !                                    0)
!               
!               
!               ! Add returned data to appropriate answer holder array element
!               val_exp(ans_offset) = val_exp(ans_offset) + cmplx(tmp_xc_val(1), 0.0d0)
!            
!            
!               deallocate(geo_components)
!               deallocate(dmat_holder_array)
!               deallocate(curr_offsets)
!            
!            
!            end do
!            
!            
!            deallocate(indices)
!            deallocate(blk_info)
!            deallocate(blk_sizes)
!            
!               
!            ! Increment elements in block offset array for density matrices
!            do j = 1, dmat_num_tuple
!            
!               ! Find pids, construct temp pert integer array, get size and increment
!               curr_npert = pert_powerset(dmat_idx_tuple(j))%npert
!               
!               allocate(curr_pert_int(curr_npert, 3))
!               
!               do k = 1, curr_npert
!               
!                  curr_pid = pert_powerset(dmat_idx_tuple(j))%pid(k)
!               
!                  curr_pert_int(k, :) = perts_int(curr_pid, :)
!                  
!               end do
!               
!               ! Find property size
!         
!               nblks = get_num_blks(xc_len_tuple, curr_pert_int)
!            
!               allocate(blk_sizes(nblks))
!               allocate(blk_info(nblks, 3))
!            
!               blk_info = get_blk_info(nblks, curr_npert, curr_pert_int)
!            
!               blk_sizes = get_triangular_sizes(nblks, blk_info(1:nblks, 2), &
!                                                       blk_info(1:nblks, 3))
!                                                    
!               dmat_offsets(j) = dmat_offsets(j) + product(blk_sizes)
!                                                    
!               deallocate(blk_info)
!               deallocate(blk_sizes)
!               
!               deallocate(curr_pert_int)
!               
!            end do
!            
!            m = m + xc_len_tuple
!            
!         end do
100     format("ls_openrsp_xc_exp>> ",4I8)
#else
        ! configuration of integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
        ! gets configuration of integrals
        call c_f_pointer(user_ctx, ls_integral_cfg)
        call lsquit('ls_openrsp_xc_exp>> not implemented without XCint', &
                    ls_integral_cfg%lupri)
#endif
    end subroutine
    
        
    

end module ls_openrsp_callback
