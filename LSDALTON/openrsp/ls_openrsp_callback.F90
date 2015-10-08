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

    ! one component
!FIXME: moves to another module file (see also LSDALTON/qcmatrix/ls_qcmatrix.F90)?
    integer(kind=INTK), parameter, private :: NUM_COMPONENTS = 1_INTK
    integer(kind=INTK), parameter, private :: IDX_BLOCKS(2) = (/ &
        1_INTK,1_INTK/)

    public :: ls_openrsp_init_cfg
    public :: ls_openrsp_linear_rsp_solver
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

    ! callback subroutine of (derivatives of) overlap integrals
    subroutine ls_openrsp_overlap_mat(bra_num_pert,    &
                                      bra_pert_labels, &
                                      bra_pert_orders, &
                                      ket_num_pert,    &
                                      ket_pert_labels, &
                                      ket_pert_orders, &
                                      num_pert,        &
                                      pert_labels,     &
                                      pert_orders,     &
                                      len_ctx,         &
                                      user_ctx,        &
                                      num_int,         &
                                      val_int)
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,   &
                                     mat_assign, &
                                     mat_daxpy,  &
                                     mat_free                                      
        use IntegralInterfaceMOD, only: II_get_overlap
        integer(kind=INTK), intent(in) :: bra_num_pert
        integer(kind=INTK), intent(in) :: bra_pert_labels(bra_num_pert)
        integer(kind=INTK), intent(in) :: bra_pert_orders(bra_num_pert)
        integer(kind=INTK), intent(in) :: ket_num_pert
        integer(kind=INTK), intent(in) :: ket_pert_labels(ket_num_pert)
        integer(kind=INTK), intent(in) :: ket_pert_orders(ket_num_pert)
        integer(kind=INTK), intent(in) :: num_pert
        integer(kind=INTK), intent(in) :: pert_labels(num_pert)
        integer(kind=INTK), intent(in) :: pert_orders(num_pert)
        integer(kind=INTK), intent(in) :: len_ctx
        character(len=1), intent(in) :: user_ctx(len_ctx)
        integer(kind=INTK), intent(in) :: num_int
        type(QcMat), intent(inout) :: val_int(num_int)
        ! configuration of integrals
        type(openrsp_integral_cfg_t) :: ls_integral_cfg
        ! checks if the matrix is assembled or not
        logical(kind=4) assembled
        ! orders of geometric derivatives
        integer(kind=INTK) bra_order_geo, ket_order_geo, order_geo
        ! orders of magnetic derivatives
        integer(kind=INTK) bra_order_mag, ket_order_mag, order_mag
        integer order_el, order_elgr, order_mag0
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
                select case (num_pert)
                ! overlap integrals
                case (0)
                    ! checks if the matrix is assembled or not
                    ierr = QcMatIsAssembled_f(A=val_int(1), assembled=assembled)
                    if (ierr/=QSUCCESS) then
                        call lsquit('ls_openrsp_overlap_mat>> call QcMatIsAssembled_f()', &
                                    ls_integral_cfg%lupri)
                    end if
                    if (.not.assembled) then
                        ierr = QcMatBlockCreate_f(A=val_int(1), &
                                                  dim_block=NUM_COMPONENTS)
                        if (ierr/=QSUCCESS) then
                            call lsquit('ls_openrsp_overlap_mat>> call QcMatBlockCreate_f()', &
                                        ls_integral_cfg%lupri)
                        end if
                        ierr = QcMatSetSymType_f(A=val_int(1), sym_type=QSYMMAT)
                        if (ierr/=QSUCCESS) then
                            call lsquit('ls_openrsp_overlap_mat>> call QcMatSetSymType_f()', &
                                        ls_integral_cfg%lupri)
                        end if
                        ierr = QcMatSetDataType_f(A=val_int(1),                  &
                                                  num_blocks=NUM_COMPONENTS,     &
                                                  idx_block_row=IDX_BLOCKS(1:1), &
                                                  idx_block_col=IDX_BLOCKS(2:2), &
                                                  data_type=(/QREALMAT/))
                        if (ierr/=QSUCCESS) then
                            call lsquit('ls_openrsp_overlap_mat>> call QcMatSetDataType_f()', &
                                        ls_integral_cfg%lupri)
                        end if
                        ierr = QcMatSetDimMat_f(A=val_int(1),                  &
                                                num_row=ls_integral_cfg%nbast, &
                                                num_col=ls_integral_cfg%nbast)
                        if (ierr/=QSUCCESS) then
                            call lsquit('ls_openrsp_overlap_mat>> call QcMatSetDimMat_f()', &
                                        ls_integral_cfg%lupri)
                        end if
                        ierr = QcMatAssemble_f(A=val_int(1))
                        if (ierr/=QSUCCESS) then
                            call lsquit('ls_openrsp_overlap_mat>> call QcMatAssemble_f()', &
                                        ls_integral_cfg%lupri)
                        end if
                    end if
                    ! converts QcMat to LSDALTON Matrix type
                    call ls_qcmatrix_get_host_mat(val_int(1), QREALMAT, ptr_val_int)
!FIXME: to discuss, adding values or assigning new values?
                    call II_get_overlap(ls_integral_cfg%lupri,      &
                                        ls_integral_cfg%luerr,      &
                                        ls_integral_cfg%ls_setting, &
                                        ptr_val_int)
                case default
                
                 ! gets the orders of geometric derivatives, electric dipole perturbations
            ! electric dipole gradient perturbations, magnetic derivatives without LAOs
            ! and magnetic derivatives with LAOs
            order_geo = 0
            order_el = 0
            order_elgr = 0
            order_mag0 = 0
            order_mag = 0
            do imat = 1, num_pert
                select case (pert_labels(imat))
                case (OPENRSP_GEO_PERT)
                    order_geo = order_geo+pert_orders(imat)
                case (OPENRSP_EL_PERT)
                    order_el = order_el+pert_orders(imat)
                case (OPENRSP_ELGR_PERT)
                    order_elgr = order_elgr+pert_orders(imat)
                case (OPENRSP_MAG0_PERT)
                    order_mag0 = order_mag0+pert_orders(imat)
                case (OPENRSP_MAG_PERT)
                    order_mag = order_mag+pert_orders(imat)
                case default
                    write(ls_integral_cfg%lupri,100) imat, pert_labels(imat)
                    call lsquit('ls_openrsp_overlap_mat>> unknown perturbations', &
                                ls_integral_cfg%lupri)
                end select
            end do
                    ! zero integrals
                    if (any(pert_labels==OPENRSP_EL_PERT) .or.   &
                        any(pert_labels==OPENRSP_ELGR_PERT) .or. &
                        any(pert_labels==OPENRSP_MAG0_PERT)) then
!FIXME: to discuss, adding values or assigning new values?
                        call ls_qcmatrix_zero_mat(val_int,               &
                                                  ls_integral_cfg%nbast, &
                                                  ls_integral_cfg%nbast)
                    else
                    
                    ! MaR: Begin new geo. deriv. handling
               if (any(pert_labels==OPENRSP_GEO_PERT) .and. .not.(any(pert_labels==OPENRSP_EL_PERT))) then
               
              
               
                 
                  call mem_alloc(tmp_val_int, num_int)
                  do imat = 1, num_int
                     call mat_init(tmp_val_int(imat),     &
                                   ls_integral_cfg%nbast, &
                                   ls_integral_cfg%nbast)
                  end do
       
          call II_get_hodi_1el_mat(ls_integral_cfg%lupri, ls_integral_cfg%luerr, &
               ls_integral_cfg%ls_setting, tmp_val_int, 'overlap', ls_integral_cfg%nbast, &
               ls_integral_cfg%nbast, num_int, order_geo)
              

                jmat = 0
                do imat = 1, num_int
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(val_int(imat), QREALMAT, ptr_val_int)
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
                    
                        call lsquit('ls_openrsp_overlap_mat>> derivatives of overlap integrals not implemented', &
                                    ls_integral_cfg%lupri)
                        ! gets the orders of geometric and magnetic derivatives
                        order_geo = 0
                        order_mag = 0
                        do imat = 1, num_pert
                            select case (pert_labels(imat))
                            case (OPENRSP_GEO_PERT)
                                order_geo = order_geo+pert_orders(imat)
                            case (OPENRSP_MAG_PERT)
                                order_mag = order_mag+pert_orders(imat)
                            case default
                                write(ls_integral_cfg%lupri,100) imat, pert_labels(imat)
                                call lsquit('ls_openrsp_overlap_mat>> unknown perturbations', &
                                            ls_integral_cfg%lupri)
                            end select
                        end do
                    end if
                    
              end if
                end select
            ! perturbations on ket center
            case default
                ! zero integrals
                if (.not.(any(bra_pert_labels==OPENRSP_MAG_PERT))) then
!FIXME: to discuss, adding values or assigning new values?
                    call ls_qcmatrix_zero_mat(val_int,               &
                                              ls_integral_cfg%nbast, & 
                                              ls_integral_cfg%nbast)
                else
                    call lsquit('ls_openrsp_overlap_mat>> derivatives of overlap integrals (ket) not implemented', &
                                ls_integral_cfg%lupri)
                    ! gets the orders of geometric and magnetic derivatives on ket center
                    ket_order_geo = 0
                    ket_order_mag = 0
                    do imat = 1, ket_num_pert
                        select case (ket_pert_labels(imat))
                        case (OPENRSP_GEO_PERT)
                            ket_order_geo = ket_order_geo+ket_pert_orders(imat)
                        case (OPENRSP_MAG_PERT)
                            ket_order_mag = ket_order_mag+ket_pert_orders(imat)
                        case default
                            write(ls_integral_cfg%lupri,100) imat, ket_pert_labels(imat)
                            call lsquit('ls_openrsp_overlap_mat>> unknown perturbations (ket)', &
                                        ls_integral_cfg%lupri)
                        end select
                    end do
                end if
            end select
        ! perturbations on bra center
        case default
            ! zero integrals
            if (.not.(any(bra_pert_labels==OPENRSP_MAG_PERT))) then
!FIXME: to discuss, adding values or assigning new values?
                call ls_qcmatrix_zero_mat(val_int,               &
                                          ls_integral_cfg%nbast, & 
                                          ls_integral_cfg%nbast)
            else
                call lsquit('ls_openrsp_overlap_mat>> derivatives of overlap integrals (bra) not implemented', &
                            ls_integral_cfg%lupri)
                ! gets the orders of geometric and magnetic derivatives on bra center
                bra_order_geo = 0
                bra_order_mag = 0
                do imat = 1, bra_num_pert
                    select case (bra_pert_labels(imat))
                    case (OPENRSP_GEO_PERT)
                        bra_order_geo = bra_order_geo+bra_pert_orders(imat)
                    case (OPENRSP_MAG_PERT)
                        bra_order_mag = bra_order_mag+bra_pert_orders(imat)
                    case default
                        write(ls_integral_cfg%lupri,100) imat, bra_pert_labels(imat)
                        call lsquit('ls_openrsp_overlap_mat>> unknown perturbations (bra)', &
                                    ls_integral_cfg%lupri)
                    end select
                end do
            end if
        end select
        return
100     format("ls_openrsp_overlap_mat>> ",8I8)
    end subroutine ls_openrsp_overlap_mat

    ! callback subroutine of expectation values of (derivatives of) overlap integrals
    subroutine ls_openrsp_overlap_exp(bra_num_pert,    &
                                      bra_pert_labels, &
                                      bra_pert_orders, &
                                      ket_num_pert,    &
                                      ket_pert_labels, &
                                      ket_pert_orders, &
                                      num_pert,        &
                                      pert_labels,     &
                                      pert_orders,     &
                                      num_dens,        &
                                      ao_dens,         &
                                      len_ctx,         &
                                      user_ctx,        &
                                      num_exp,         &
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
        integer(kind=INTK), intent(in) :: num_pert
        integer(kind=INTK), intent(in) :: pert_labels(num_pert)
        integer(kind=INTK), intent(in) :: pert_orders(num_pert)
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
        integer(kind=INTK) bra_order_geo, ket_order_geo, order_geo
        ! orders of magnetic derivatives
        integer(kind=INTK) bra_order_mag, ket_order_mag, order_mag
        integer order_el, order_elgr, order_mag0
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

!FIXME: will be initialized by OpenRSP library        
        val_exp = 0.0

        ! gets configuration of integrals
        ls_integral_cfg = transfer(user_ctx, ls_integral_cfg)
        select case (bra_num_pert)
        case (0)
            select case (ket_num_pert)
            case (0)
                select case (num_pert)
                ! overlap integrals
                case (0)
                    ierr = QcMatCreate_f(A=val_int(1))
                    if (ierr/=QSUCCESS) then
                        call lsquit('ls_openrsp_overlap_exp>> call QcMatCreate_f()', &
                                    ls_integral_cfg%lupri)
                    end if
                    call ls_openrsp_overlap_mat(bra_num_pert,    &
                                                bra_pert_labels, &
                                                bra_pert_orders, &
                                                ket_num_pert,    &
                                                ket_pert_labels, &
                                                ket_pert_orders, &
                                                num_pert,        &
                                                pert_labels,     &
                                                pert_orders,     &
                                                len_ctx,         &
                                                user_ctx,        &
                                                1_INTK,          &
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
            order_geo = 0
            order_el = 0
            order_elgr = 0
            order_mag0 = 0
            order_mag = 0
            do imat = 1, num_pert
                select case (pert_labels(imat))
                case (OPENRSP_GEO_PERT)
                    order_geo = order_geo+pert_orders(imat)
                case (OPENRSP_EL_PERT)
                    order_el = order_el+pert_orders(imat)
                case (OPENRSP_ELGR_PERT)
                    order_elgr = order_elgr+pert_orders(imat)
                case (OPENRSP_MAG0_PERT)
                    order_mag0 = order_mag0+pert_orders(imat)
                case (OPENRSP_MAG_PERT)
                    order_mag = order_mag+pert_orders(imat)
                case default
                    write(ls_integral_cfg%lupri,100) imat, pert_labels(imat)
                    call lsquit('ls_openrsp_overlap_exp>> unknown perturbations', &
                                ls_integral_cfg%lupri)
                end select
            end do
               
                    ! zero integrals
                    if (any(pert_labels==OPENRSP_EL_PERT) .or.   &
                        any(pert_labels==OPENRSP_ELGR_PERT) .or. &
                        any(pert_labels==OPENRSP_MAG0_PERT)) then
!FIXME: return zero or do nothing?
                        !val_exp = 0
                    else
                    
               ! MaR: Begin new geo. deriv. handling
               if (any(pert_labels==OPENRSP_GEO_PERT) .and. .not.(any(pert_labels==OPENRSP_EL_PERT))) then
               
               
               ! Set up the call
               
               call mem_alloc(tmp_dens, num_dens)
             do imat = 1, num_dens
                call mat_init(tmp_dens(imat),    &
                              ls_integral_cfg%nbast, &
                              ls_integral_cfg%nbast)
             end do
             
             
             ! MaR: Using only num_var dens
             
                     do imat = 1, num_dens
                           call ls_qcmatrix_get_host_mat(ao_dens(imat), &
                                                         QREALMAT,          &
                                                         ptr_dens)
                           call mat_assign(tmp_dens(imat), ptr_dens)

                     end do                    
                                          
           
              ! Make the call
              
              if (order_geo == 2) then
                    
                    allocate(tmp_exp(num_exp * 2))
                    num_exp_call = num_exp * 2
                            
              else
              
                  allocate(tmp_exp(num_exp))
                  num_exp_call = num_exp
                  
              end if
              
    
               tmp_exp = 0.0_realk
               call II_get_hodi_1el_contract(ls_integral_cfg%lupri, ls_integral_cfg%luerr, &
                ls_integral_cfg%ls_setting, tmp_exp, tmp_dens, num_dens, 'overlap', &
               ls_integral_cfg%nbast, ls_integral_cfg%nbast, num_exp_call, &
               order_geo, .false.)
               
               n  =  int (-0.5 + sqrt(0.25  + 4.0 * 0.5 * float(num_exp)) + 0.0000001)
              
              if (order_geo == 2) then
                    
                    
                  k = 1
                  
                  do i = 1, n
                  
                     do j = i, n
               
                        val_exp(2 * (k)  - 1) = val_exp(2 * (k)  - 1) &
                                              + tmp_exp((n) * (i - 1) + j )
                  
                        k = k + 1
                  
                     end do
                                    
                  end do
                            
              else
              
                  do k = 1, num_exp
                  
                     val_exp(2 * (k)  - 1) = val_exp(2 * (k)  - 1) &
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
                        ! gets the orders of geometric and magnetic derivatives
                        order_geo = 0
                        order_mag = 0
                        do imat = 1, num_pert
                            select case (pert_labels(imat))
                            case (OPENRSP_GEO_PERT)
                                order_geo = order_geo+pert_orders(imat)
                            case (OPENRSP_MAG_PERT)
                                order_mag = order_mag+pert_orders(imat)
                            case default
                                write(ls_integral_cfg%lupri,100) imat, pert_labels(imat)
                                call lsquit('ls_openrsp_overlap_exp>> unknown perturbations', &
                                            ls_integral_cfg%lupri)
                            end select
                        end do
                    end if
                    
                    
                    
             end if
                end select
            ! perturbations on ket center
            case default
                ! zero integrals
                if (.not.(any(bra_pert_labels==OPENRSP_MAG_PERT))) then
!FIXME: return zero or do nothing?
                    !val_exp = 0
                else
                    call lsquit('ls_openrsp_overlap_exp>> derivatives of overlap integrals (ket) not implemented', &
                                ls_integral_cfg%lupri)
                    ! gets the orders of geometric and magnetic derivatives on ket center
                    ket_order_geo = 0
                    ket_order_mag = 0
                    do imat = 1, ket_num_pert
                        select case (ket_pert_labels(imat))
                        case (OPENRSP_GEO_PERT)
                            ket_order_geo = ket_order_geo+ket_pert_orders(imat)
                        case (OPENRSP_MAG_PERT)
                            ket_order_mag = ket_order_mag+ket_pert_orders(imat)
                        case default
                            write(ls_integral_cfg%lupri,100) imat, ket_pert_labels(imat)
                            call lsquit('ls_openrsp_overlap_exp>> unknown perturbations (ket)', &
                                        ls_integral_cfg%lupri)
                        end select
                    end do
                end if
            end select
       ! perturbations on bra center
        case default
            ! zero integrals
            if (.not.(any(bra_pert_labels==OPENRSP_MAG_PERT))) then
!FIXME: return zero or do nothing?
                !val_exp = 0
            else
                call lsquit('ls_openrsp_overlap_exp>> derivatives of overlap integrals (bra) not implemented', &
                            ls_integral_cfg%lupri)
                ! gets the orders of geometric and magnetic derivatives on bra center
                bra_order_geo = 0
                bra_order_mag = 0
                do imat = 1, bra_num_pert
                    select case (bra_pert_labels(imat))
                    case (OPENRSP_GEO_PERT)
                        bra_order_geo = bra_order_geo+bra_pert_orders(imat)
                    case (OPENRSP_MAG_PERT)
                        bra_order_mag = bra_order_mag+bra_pert_orders(imat)
                    case default
                        write(ls_integral_cfg%lupri,100) imat, bra_pert_labels(imat)
                        call lsquit('ls_openrsp_overlap_exp>> unknown perturbations (bra)', &
                                    ls_integral_cfg%lupri)
                    end select
                end do
            end if
        end select
        return
100     format("ls_openrsp_overlap_exp>> ",8I8)
    end subroutine ls_openrsp_overlap_exp

    ! callback subroutine of (derivatives of) different one-electron integrals
    subroutine ls_openrsp_one_oper_mat(num_pert,    &
                                       pert_labels, &
                                       pert_orders, &
                                       len_ctx,     &
                                       user_ctx,    &
                                       num_int,     &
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
        use matrix_operations, only: mat_init,   &
                                     mat_daxpy,  &
                                     mat_assign, &
                                     mat_free,   &
                                     mat_scal
        use TYPEDEF, only: retrieve_output
        integer(kind=INTK), intent(in) :: num_pert
        integer(kind=INTK), intent(in) :: pert_labels(num_pert)
        integer(kind=INTK), intent(in) :: pert_orders(num_pert)
        integer(kind=INTK), intent(in) :: len_ctx
        character(len=1), intent(in) :: user_ctx(len_ctx)
        integer(kind=INTK), intent(in) :: num_int
        type(QcMat), intent(inout) :: val_int(num_int)
        ! configuration of integrals
        type(openrsp_integral_cfg_t) :: ls_integral_cfg
        ! checks if the matrix is assembled or not
        logical(kind=4) assembled
        ! order of geometric derivatives
        integer(kind=INTK) order_geo
        ! order of electric dipole perturbations
        integer(kind=INTK) order_el
        ! order of electric dipole gradient perturbations
        integer(kind=INTK) order_elgr
        ! order of magnetic derivatives without LAOs
        integer(kind=INTK) order_mag0
        ! order of magnetic derivatives with LAOs
        integer(kind=INTK) order_mag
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
        select case (num_pert)
        ! one-electron Hamiltonian
        case (0)
            call lsquit('ls_openrsp_one_oper_mat>> one-electron Hamiltonian not implemented', &
                        ls_integral_cfg%lupri)
        case default
            ! gets the orders of geometric derivatives, electric dipole perturbations
            ! electric dipole gradient perturbations, magnetic derivatives without LAOs
            ! and magnetic derivatives with LAOs
            order_geo = 0
            order_el = 0
            order_elgr = 0
            order_mag0 = 0
            order_mag = 0
            do imat = 1, num_pert
                select case (pert_labels(imat))
                case (OPENRSP_GEO_PERT)
                    order_geo = order_geo+pert_orders(imat)
                case (OPENRSP_EL_PERT)
                    order_el = order_el+pert_orders(imat)
                case (OPENRSP_ELGR_PERT)
                    order_elgr = order_elgr+pert_orders(imat)
                case (OPENRSP_MAG0_PERT)
                    order_mag0 = order_mag0+pert_orders(imat)
                case (OPENRSP_MAG_PERT)
                    order_mag = order_mag+pert_orders(imat)
                case default
                    write(ls_integral_cfg%lupri,100) imat, pert_labels(imat)
                    call lsquit('ls_openrsp_one_oper_mat>> unknown perturbations', &
                                ls_integral_cfg%lupri)
                end select
            end do
            if (order_elgr/=0 .or. &
                order_mag0/=0 .or. &
                order_mag/=0) then
                call lsquit('ls_openrsp_one_oper_mat>> perturbations not implemented', &
                            ls_integral_cfg%lupri)
            else
            
                  ! MaR: Begin new geo. deriv. handling
               if (any(pert_labels==OPENRSP_GEO_PERT) .and. .not.(any(pert_labels==OPENRSP_EL_PERT))) then
               
              
               
                 
                  call mem_alloc(tmp_val_int, num_int)
                  do imat = 1, num_int
                     call mat_init(tmp_val_int(imat),     &
                                   ls_integral_cfg%nbast, &
                                   ls_integral_cfg%nbast)
                  end do

!FIXME (MaR): Make tmp val exp and add together                  
                     
          call II_get_hodi_1el_mat(ls_integral_cfg%lupri, ls_integral_cfg%luerr, &
                ls_integral_cfg%ls_setting, tmp_val_int, 'kinetic', ls_integral_cfg%nbast, &
               ls_integral_cfg%nbast, num_int, order_geo)

          call II_get_hodi_1el_mat(ls_integral_cfg%lupri, ls_integral_cfg%luerr, &
                ls_integral_cfg%ls_setting, tmp_val_int, 'nucel', ls_integral_cfg%nbast, &
               ls_integral_cfg%nbast, num_int, order_geo)

               
                jmat = 0
                do imat = 1, num_int
                                         ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(val_int(imat), QREALMAT, ptr_val_int)
                        jmat = jmat+1
                        call mat_daxpy(1.0_realk, tmp_val_int(jmat), ptr_val_int)
                end do

           ! cleans up
            do imat = 1, num_int
                call mat_free(tmp_val_int(imat))
            end do
            call mem_dealloc(tmp_val_int)
                  
               write(*,*) 'we do not want to go here in mat'                     
                     ! MaR: End new geo. deriv. handling
            
            
                ! dipole length integrals
               else if (order_el==1) then
               
               
               write(*,*) 'we want to go here in mat'
                    ! checks if matrices are assembled
                    do imat = 1, 3
                        ierr = QcMatIsAssembled_f(A=val_int(imat), &
                                                  assembled=assembled)
                        if (ierr/=QSUCCESS) then
                            write(ls_integral_cfg%lupri,100) imat, 3
                            call lsquit('ls_openrsp_one_oper_mat>> call QcMatIsAssembled_f()', &
                                        ls_integral_cfg%lupri)
                        end if
                        if (.not.assembled) then
                            ierr = QcMatBlockCreate_f(A=val_int(imat), &
                                                      dim_block=NUM_COMPONENTS)
                            if (ierr/=QSUCCESS) then
                                write(ls_integral_cfg%lupri,100) imat, 3
                                call lsquit('ls_openrsp_one_oper_mat>> call QcMatBlockCreate_f()', &
                                            ls_integral_cfg%lupri)
                            end if
                            ierr = QcMatSetSymType_f(A=val_int(imat), &
                                                     sym_type=QSYMMAT)
                            if (ierr/=QSUCCESS) then
                                write(ls_integral_cfg%lupri,100) imat, 3
                                call lsquit('ls_openrsp_one_oper_mat>> call QcMatSetSymType_f()', &
                                            ls_integral_cfg%lupri)
                            end if
                            ierr = QcMatSetDataType_f(A=val_int(imat),               &
                                                      num_blocks=NUM_COMPONENTS,     &
                                                      idx_block_row=IDX_BLOCKS(1:1), &
                                                      idx_block_col=IDX_BLOCKS(2:2), &
                                                      data_type=(/QREALMAT/))
                            if (ierr/=QSUCCESS) then
                                write(ls_integral_cfg%lupri,100) imat, 3
                                call lsquit('ls_openrsp_one_oper_mat>> call QcMatSetDataType_f()', &
                                            ls_integral_cfg%lupri)
                            end if
                            ierr = QcMatSetDimMat_f(A=val_int(imat),               &
                                                    num_row=ls_integral_cfg%nbast, &
                                                    num_col=ls_integral_cfg%nbast)
                            if (ierr/=QSUCCESS) then
                                write(ls_integral_cfg%lupri,100) imat, 3
                                call lsquit('ls_openrsp_one_oper_mat>> call QcMatSetDimMat_f()', &
                                            ls_integral_cfg%lupri)
                            end if
                            ierr = QcMatAssemble_f(A=val_int(imat))
                            if (ierr/=QSUCCESS) then
                                write(ls_integral_cfg%lupri,100) imat, 3
                                call lsquit('ls_openrsp_one_oper_mat>> call QcMatAssemble_f()', &
                                            ls_integral_cfg%lupri)
                            end if
                        end if
                    end do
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
!FIXME: add dipole length integrals or assign integrals?
                        !call mat_daxpy(1.0_realk, tmp_int(imat+1), ptr_val_int)
                        call mat_assign(ptr_val_int, tmp_int(imat+1))
                    end do
                    do imat = 1, 4
                        call mat_free(tmp_int(imat))
                    end do
                    call mem_dealloc(tmp_int)
                ! zero integrals
                else
!FIXME: return zero matrices or do nothing?
                    call ls_qcmatrix_zero_mat(val_int,               &
                                              ls_integral_cfg%nbast, & 
                                              ls_integral_cfg%nbast)
                end if
            end if
        end select
        return
100     format("ls_openrsp_one_oper_mat>> ",8I8)
    end subroutine ls_openrsp_one_oper_mat

    ! callback subroutine of expectation values of (derivatives of) different one-electron integrals
    subroutine ls_openrsp_one_oper_exp(num_pert,    &
                                       pert_labels, &
                                       pert_orders, &
                                       num_dens,    &
                                       ao_dens,     &
                                       len_ctx,     &
                                       user_ctx,    &
                                       num_exp,     &
                                       val_exp)
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,   &
                                     mat_assign, &
                                     mat_daxpy,  &
                                     mat_free
        integer(kind=INTK), intent(in) :: num_pert
        integer(kind=INTK), intent(in) :: pert_labels(num_pert)
        integer(kind=INTK), intent(in) :: pert_orders(num_pert)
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
        integer(kind=INTK) order_geo
        ! order of electric dipole perturbations
        integer(kind=INTK) order_el
        ! order of electric dipole gradient perturbations
        integer(kind=INTK) order_elgr
        ! order of magnetic derivatives without LAOs
        integer(kind=INTK) order_mag0
        ! order of magnetic derivatives with LAOs
        integer(kind=INTK) order_mag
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

!FIXME: this should be taken care by OpenRSP library
        val_exp = 0.0

        ! gets configuration of integrals
        ls_integral_cfg = transfer(user_ctx, ls_integral_cfg)
        select case (num_pert)
        ! one-electron Hamiltonian
        case (0)
            call lsquit('ls_openrsp_one_oper_exp>> one-electron Hamiltonian not implemented', &
                        ls_integral_cfg%lupri)
        case default
            ! gets the orders of geometric derivatives, electric dipole perturbations
            ! electric dipole gradient perturbations, magnetic derivatives without LAOs
            ! and magnetic derivatives with LAOs
            order_geo = 0
            order_el = 0
            order_elgr = 0
            order_mag0 = 0
            order_mag = 0
            do imat = 1, num_pert
                select case (pert_labels(imat))
                case (OPENRSP_GEO_PERT)
                    order_geo = order_geo+pert_orders(imat)
                case (OPENRSP_EL_PERT)
                    order_el = order_el+pert_orders(imat)
                case (OPENRSP_ELGR_PERT)
                    order_elgr = order_elgr+pert_orders(imat)
                case (OPENRSP_MAG0_PERT)
                    order_mag0 = order_mag0+pert_orders(imat)
                case (OPENRSP_MAG_PERT)
                    order_mag = order_mag+pert_orders(imat)
                case default
                    write(ls_integral_cfg%lupri,100) imat, pert_labels(imat)
                    call lsquit('ls_openrsp_one_oper_exp>> unknown perturbations', &
                                ls_integral_cfg%lupri)
                end select
            end do
            if (order_elgr/=0 .or. &
                order_mag0/=0 .or. &
                order_mag/=0) then
                call lsquit('ls_openrsp_one_oper_exp>> perturbations not implemented', &
                            ls_integral_cfg%lupri)
            else
            
            ! MaR: Begin new geo. deriv. handling
               if (any(pert_labels==OPENRSP_GEO_PERT) .and. .not.(any(pert_labels==OPENRSP_EL_PERT))) then
               
               
                         
               ! Set up the call
               
               call mem_alloc(tmp_dens, num_dens)
             do imat = 1, num_dens
                call mat_init(tmp_dens(imat),    &
                              ls_integral_cfg%nbast, &
                              ls_integral_cfg%nbast)
             end do
             
             
             ! MaR: Using only num_var dens
             
                     do imat = 1, num_dens
                           call ls_qcmatrix_get_host_mat(ao_dens(imat), &
                                                         QREALMAT,          &
                                                         ptr_dens)
                           call mat_assign(tmp_dens(imat), ptr_dens)

                     end do                    
                
                
                
                
                write(*,*) 'Detected a GEO call of order', order_geo
write(*,*) 'This was from a pert labels array', pert_labels

              if (order_geo == 2) then
                    
                    allocate(tmp_exp(num_exp * 2))
                    num_exp_call = num_exp * 2
                            
              else
              
                  allocate(tmp_exp(num_exp))
                  num_exp_call = num_exp
                  
              end if
                         
                 tmp_exp = 0.0        
                         
              ! Make the call
               call II_get_hodi_1el_contract(ls_integral_cfg%lupri, ls_integral_cfg%luerr, &
                ls_integral_cfg%ls_setting, tmp_exp, tmp_dens, num_dens, 'nucel', &
               ls_integral_cfg%nbast, ls_integral_cfg%nbast, num_exp_call, &
               order_geo, .false.)
               
               
               
               n  =  int (-0.5 + sqrt(0.25  + 4.0 * 0.5 * float(num_exp)) + 0.0000001)
!                  write(*,*) 'Detected n= ', n, float(num_exp), sqrt(0.25  + 4.0 * 0.5 * float(num_exp))

               
              if (order_geo == 2) then
                    
                    
                  k = 1
                  
                  do i = 1, n
                  
                     do j = i, n
                        val_exp(2 * (k)  - 1) = val_exp(2 * (k)  - 1) &
                                              + tmp_exp((n) * (i - 1) + j )
                  
                        k = k + 1
                  
                     end do
                                    
                  end do
                            
              else
              
                  do k = 1, num_exp
                     val_exp(2 * (k)  - 1) = val_exp(2 * (k)  - 1) &
                                           + tmp_exp(k)
                     
                  end do
                 
              end if
              
               
                 tmp_exp = 0.0
               
               call II_get_hodi_1el_contract(ls_integral_cfg%lupri, ls_integral_cfg%luerr, &
                ls_integral_cfg%ls_setting, tmp_exp, tmp_dens, num_dens, 'kinetic', &
               ls_integral_cfg%nbast, ls_integral_cfg%nbast, num_exp_call, &
               order_geo, .false.)
               
               if (order_geo == 2) then
                    
                    
                  k = 1
                  
                  do i = 1, n
                  
                     do j = i, n
                        val_exp(2 * (k)  - 1) = val_exp(2 * (k)  - 1) &
                                              + tmp_exp((n) * (i - 1) + j )
                        k = k + 1
                  
                     end do
                                    
                  end do
                            
              else
              
                  do k = 1, num_exp
                     val_exp(2 * (k)  - 1) = val_exp(2 * (k)  - 1) &
                                           + tmp_exp(k) 
                  end do
                 
              end if
               
                         ! cleans up
            do imat = 1, num_dens
                call mat_free(tmp_dens(imat))
            end do
            call mem_dealloc(tmp_dens)
            deallocate(tmp_exp)
          
                  
               write(*,*) 'we do not want to go here'
 ! MaR: End new geo. deriv. handling            
               
            
                ! dipole length integrals
               else if (order_el==1) then
               
               write(*,*) 'we want to go here'
                    allocate(val_int(3))
                    do imat = 1, 3
                        ierr = QcMatCreate_f(A=val_int(imat))
                        if (ierr/=QSUCCESS) then
                            write(ls_integral_cfg%lupri,100) imat
                            call lsquit('ls_openrsp_one_oper_exp>> call QcMatCreate_f()', &
                                        ls_integral_cfg%lupri)
                        end if
                    end do
                    call ls_openrsp_one_oper_mat(num_pert,    &
                                                 pert_labels, &
                                                 pert_orders, &
                                                 len_ctx,     &
                                                 user_ctx,    &
                                                 3_INTK,      &
                                                 val_int)
                    allocate(tmp_exp(2))
                    offset_exp = 0
                    do imat = 1, 3
                        do idens = 1, num_dens
!FIXME: add values or assign new values
                            ierr = QcMatGetMatProdTrace_f(A=val_int(imat),           &
                                                          B=ao_dens(idens),          &
                                                          op_B=MAT_NO_OPERATION,     &
                                                          num_blocks=NUM_COMPONENTS, &
                                                          trace=tmp_exp)
                            val_exp(offset_exp+2*idens-1:offset_exp+2*idens) = &
                            val_exp(offset_exp+2*idens-1:offset_exp+2*idens) + &
                            tmp_exp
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

                ! zero integrals
                else
!FIXME: return zero or do nothing?
                    !val_exp = 0
                end if
            end if
        end select
        return
100     format("ls_openrsp_one_oper_exp>> ",8I8)
    end subroutine ls_openrsp_one_oper_exp

    ! callback subroutine of (derivatives of) two-electron integrals
    subroutine ls_openrsp_two_oper_mat(num_pert,     &
                                       pert_labels,  &
                                       pert_orders,  &
                                       num_var_dens, &
                                       var_ao_dens,  &
                                       len_ctx,      &
                                       user_ctx,     &
                                       num_int,      &
                                       val_int)
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,   &
                                     mat_assign, &
                                     mat_daxpy,  &
                                     mat_free
        use IntegralInterfaceMOD, only: II_get_Fock_mat
        integer(kind=INTK), intent(in) :: num_pert
        integer(kind=INTK), intent(in) :: pert_labels(num_pert)
        integer(kind=INTK), intent(in) :: pert_orders(num_pert)
        integer(kind=INTK), intent(in) :: num_var_dens
        type(QcMat), intent(in) :: var_ao_dens(num_var_dens)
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
        type(Matrix), pointer :: ptr_var_dens
        ! matrix pointer to the integrals
        type(Matrix), pointer :: ptr_val_int
        ! number of allocated temporary matrices
        integer(kind=INTK) num_alloc_dens
        ! temporary matrices for the AO density matrices
        type(Matrix), pointer :: tmp_var_dens(:)
        ! temporary matrices for the integrals
        type(Matrix), pointer :: tmp_val_int(:)
        ! order of geometric derivatives
        integer(kind=INTK) order_geo
        ! order of magnetic derivatives with LAOs
        integer(kind=INTK) order_mag
        ! incremental recorders
        integer(kind=INTK) imat, jmat, kmat
        ! error information
        integer(kind=4) ierr
        integer order_el, order_elgr, order_mag0
        
        
        
        ! gets configuration of integrals
        ls_integral_cfg = transfer(user_ctx, ls_integral_cfg)
        select case (num_pert)
        ! unperturbed two-electron integrals
        case (0)
            ! we should have \var{num_var_dens}==\var{num_int}
            if (num_var_dens/=num_int) then
                write(ls_integral_cfg%lupri,100) num_var_dens, num_int
                call lsquit('ls_openrsp_two_oper_mat>> incorrect number of integral matrices', &
                            ls_integral_cfg%lupri)
            end if
            ! finds the number of real and imaginary density matrices
            num_real_dens = 0
            num_imag_dens = 0
            allocate(data_type(num_var_dens))
            do imat = 1, num_var_dens
                ierr = QcMatGetDataType_f(A=var_ao_dens(imat),           &
                                          num_blocks=NUM_COMPONENTS,     &
                                          idx_block_row=IDX_BLOCKS(1:1), &
                                          idx_block_col=IDX_BLOCKS(2:2), &
                                          data_type=data_type(imat:imat))
                if (ierr/=QSUCCESS) then
                    write(ls_integral_cfg%lupri,100) imat, num_var_dens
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
                    write(ls_integral_cfg%lupri,100) data_type(1), imat, num_var_dens
                    call lsquit('ls_openrsp_two_oper_mat>> unsupported data type', &
                                ls_integral_cfg%lupri)
                end select
!FIXME: check the data type of two-electron integrals
                !ierr = QcMatDuplicate_f(A=var_ao_dens(imat),                &
                !                        duplicate_option=COPY_PATTERN_ONLY, &
                !                        B=val_int(imat))
                !if (ierr/=QSUCCESS) then
                !    write(ls_integral_cfg%lupri,100) imat, num_var_dens
                !    call lsquit('ls_openrsp_two_oper_mat>> call QcMatDuplicate_f()', &
                !                ls_integral_cfg%lupri)
                !end if
            end do
            ! allocates memory for temporary matrices
            num_alloc_dens = max(num_real_dens, num_imag_dens)
            call mem_alloc(tmp_var_dens, num_alloc_dens)
            call mem_alloc(tmp_val_int, num_alloc_dens)
            do imat = 1, num_alloc_dens
                call mat_init(tmp_var_dens(imat),    &
                              ls_integral_cfg%nbast, &
                              ls_integral_cfg%nbast)
                call mat_init(tmp_val_int(imat),     &
                              ls_integral_cfg%nbast, &
                              ls_integral_cfg%nbast)
            end do
            if (num_real_dens>0) then
                ! copies the real part of AO density matrices
                jmat = 0
                do imat = 1, num_var_dens
                    if (data_type(imat)==QREALMAT .or. data_type(imat)==QCMPLXMAT) then
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(var_ao_dens(imat), &
                                                      QREALMAT,          &
                                                      ptr_var_dens)
                        jmat = jmat+1
                        call mat_assign(tmp_var_dens(jmat), ptr_var_dens)
                    end if
                end do
                ! gets the real part of two-electron integrals
!FIXME: if II_get_Fock_mat() accepts type(Matrixp), we can avoid the use of
!FIXME: tmp_var_dens and probably tmp_val_int
                call II_get_Fock_mat(ls_integral_cfg%lupri,      &
                                     ls_integral_cfg%luerr,      &
                                     ls_integral_cfg%ls_setting, &
                                     tmp_var_dens,               &
                                     .false.,                    &
                                     tmp_val_int,                &
                                     num_real_dens,              &
                                     .false.)
                ! adds the real part of two-electron integrals
                jmat = 0
                do imat = 1, num_var_dens
                    if (data_type(imat)==QREALMAT .or. data_type(imat)==QCMPLXMAT) then
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(val_int(imat), QREALMAT, ptr_val_int)
                        jmat = jmat+1
                        call mat_daxpy(1.0_realk, tmp_val_int(jmat), ptr_val_int)
                    end if
                end do
            end if
            if (num_imag_dens>0) then
                ! copies the imaginary part of AO density matrices
                jmat = 0
                do imat = 1, num_var_dens
                    if (data_type(imat)==QIMAGMAT .or. data_type(imat)==QCMPLXMAT) then
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(var_ao_dens(imat), &
                                                    QIMAGMAT,          &
                                                    ptr_var_dens)
                        jmat = jmat+1
                        call mat_assign(tmp_var_dens(jmat), ptr_var_dens)
                    end if
                end do
                ! gets the imaginary part of two-electron integrals
                call II_get_Fock_mat(ls_integral_cfg%lupri,      &
                                     ls_integral_cfg%luerr,      &
                                     ls_integral_cfg%ls_setting, &
                                     tmp_var_dens,               &
                                     .false.,                    &
                                     tmp_val_int,                &
                                     num_imag_dens,              &
                                     .false.)
                ! adds the imaginary part of two-electron integrals
                jmat = 0
                do imat = 1, num_var_dens
                    if (data_type(imat)==QIMAGMAT .or. data_type(imat)==QCMPLXMAT) then
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(val_int(imat), QIMAGMAT, ptr_val_int)
                        jmat = jmat+1
                        call mat_daxpy(1.0_realk, tmp_val_int(jmat), ptr_val_int)
                    end if
                end do
            end if
            ! cleans up
            do imat = 1, num_alloc_dens
                call mat_free(tmp_var_dens(imat))
                call mat_free(tmp_val_int(imat))
            end do
            call mem_dealloc(tmp_var_dens)
            call mem_dealloc(tmp_val_int)
            deallocate(data_type)
            nullify(data_type)
        case default
        
         ! gets the orders of geometric derivatives, electric dipole perturbations
            ! electric dipole gradient perturbations, magnetic derivatives without LAOs
            ! and magnetic derivatives with LAOs
            order_geo = 0
            order_el = 0
            order_elgr = 0
            order_mag0 = 0
            order_mag = 0
            do imat = 1, num_pert
                select case (pert_labels(imat))
                case (OPENRSP_GEO_PERT)
                    order_geo = order_geo+pert_orders(imat)
                case (OPENRSP_EL_PERT)
                    order_el = order_el+pert_orders(imat)
                case (OPENRSP_ELGR_PERT)
                    order_elgr = order_elgr+pert_orders(imat)
                case (OPENRSP_MAG0_PERT)
                    order_mag0 = order_mag0+pert_orders(imat)
                case (OPENRSP_MAG_PERT)
                    order_mag = order_mag+pert_orders(imat)
                case default
                    write(ls_integral_cfg%lupri,100) imat, pert_labels(imat)
                    call lsquit('ls_openrsp_two_oper_mat>> unknown perturbations', &
                                ls_integral_cfg%lupri)
                end select
            end do
        
            ! zero integrals
            if (any(pert_labels==OPENRSP_EL_PERT) .or.   &
                any(pert_labels==OPENRSP_ELGR_PERT) .or. &
                any(pert_labels==OPENRSP_MAG0_PERT)) then
!FIXME: return zero matrices or do nothing?
                !call ls_qcmatrix_zero_mat(val_int,               &
                !                          ls_integral_cfg%nbast, & 
                !                          ls_integral_cfg%nbast)
            else
               ! MaR: Begin new geo. deriv. handling
               if (any(pert_labels==OPENRSP_GEO_PERT)) then
               
              
               
                  ! MaR: Copied from "zero perturbations" case above
                  ! Much of these preliminaries should probably be put in a separate routine
                  
                  ! we should have \var{num_var_dens}==\var{num_int}
                  ! MaR: I don't think that holds if more than zero perturbations, so commented out
!                   if (num_var_dens/=num_int) then
!                      write(ls_integral_cfg%lupri,100) num_var_dens, num_int
!                      call lsquit('ls_openrsp_two_oper_mat>> incorrect number of integral matrices', &
!                                  ls_integral_cfg%lupri)
!                   end if
                  ! finds the number of real and imaginary density matrices
                  num_real_dens = 0
                  num_imag_dens = 0
                  allocate(data_type(num_var_dens))
                  do imat = 1, num_var_dens
                      ierr = QcMatGetDataType_f(A=var_ao_dens(imat),           &
                                                num_blocks=NUM_COMPONENTS,     &
                                                idx_block_row=IDX_BLOCKS(1:1), &
                                                idx_block_col=IDX_BLOCKS(2:2), &
                                                data_type=data_type(imat:imat))
                      if (ierr/=QSUCCESS) then
                          write(ls_integral_cfg%lupri,100) imat, num_var_dens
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
                          write(ls_integral_cfg%lupri,100) data_type(1), imat, num_var_dens
                          call lsquit('ls_openrsp_two_oper_mat>> unsupported data type', &
                                      ls_integral_cfg%lupri)
                      end select
                     
                  end do
                  ! allocates memory for temporary matrices
                  num_alloc_dens = max(num_real_dens, num_imag_dens)
                  call mem_alloc(tmp_var_dens, num_alloc_dens)
                  call mem_alloc(tmp_val_int, num_int)
                  do imat = 1, num_alloc_dens
                     call mat_init(tmp_var_dens(imat),    &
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
                     do imat = 1, num_var_dens
                        if (data_type(imat)==QREALMAT .or. data_type(imat)==QCMPLXMAT) then
                           ! converts QcMat to LSDALTON Matrix type
                           call ls_qcmatrix_get_host_mat(var_ao_dens(imat), &
                                                         QREALMAT,          &
                                                         ptr_var_dens)
                           jmat = jmat+1
                           call mat_assign(tmp_var_dens(jmat), ptr_var_dens)
                        end if
                     end do                    
                     
                     ! gets the real part of two-electron integrals
!FIXME: if II_get_Fock_mat() accepts type(Matrixp), we can avoid the use of
!FIXME: tmp_var_dens and probably tmp_val_int''

!FIXME (MaR): Add contributions together instead of overwriting

write(*,*) 'about to call hodi, order geo is', order_geo
                call II_get_hodi_eri_contract1(ls_integral_cfg%lupri, ls_integral_cfg%luerr, &
                ls_integral_cfg%ls_setting, tmp_val_int, tmp_var_dens, &
                num_real_dens, 3, 4, ls_integral_cfg%nbast, ls_integral_cfg%nbast, ls_integral_cfg%nbast, &
                ls_integral_cfg%nbast, num_int, order_geo, .false.)

                write(*,*) 'returned from hodi'
                
                ! adds the real part of two-electron integrals
                jmat = 0
                do imat = 1, num_int
                    if (data_type(imat)==QREALMAT .or. data_type(imat)==QCMPLXMAT) then
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(val_int(imat), QREALMAT, ptr_val_int)
                        jmat = jmat+1
                        call mat_daxpy(1.0_realk, tmp_val_int(jmat), ptr_val_int)
                    end if
                end do
                
                call II_get_hodi_eri_contract1(ls_integral_cfg%lupri, ls_integral_cfg%luerr, &
                ls_integral_cfg%ls_setting, tmp_val_int, tmp_var_dens, &
                num_real_dens, 2, 4, ls_integral_cfg%nbast, ls_integral_cfg%nbast, ls_integral_cfg%nbast, &
                ls_integral_cfg%nbast, num_int, order_geo, .false.)
                
                                
                ! adds the real part of two-electron integrals
                jmat = 0
                do imat = 1, num_int
                    if (data_type(imat)==QREALMAT .or. data_type(imat)==QCMPLXMAT) then
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(val_int(imat), QREALMAT, ptr_val_int)
                        jmat = jmat+1
                        ! II_get_hodi_eri_contract1() returns exchange integrals with opposite sign
                        call mat_daxpy(-0.5_realk, tmp_val_int(jmat), ptr_val_int)
                    end if
                end do
            end if
            if (num_imag_dens>0) then
                ! copies the imaginary part of AO density matrices
                jmat = 0
                do imat = 1, num_var_dens
                    if (data_type(imat)==QIMAGMAT .or. data_type(imat)==QCMPLXMAT) then
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(var_ao_dens(imat), &
                                                    QIMAGMAT,          &
                                                    ptr_var_dens)
                        jmat = jmat+1
                        call mat_assign(tmp_var_dens(jmat), ptr_var_dens)
                    end if
                end do
                ! gets the imaginary part of two-electron integrals

                !FIXME (MaR): Add contributions together instead of overwriting
                
                call II_get_hodi_eri_contract1(ls_integral_cfg%lupri, ls_integral_cfg%luerr, &
                ls_integral_cfg%ls_setting, tmp_val_int, tmp_var_dens, &
                num_imag_dens, 3, 4, ls_integral_cfg%nbast, ls_integral_cfg%nbast, ls_integral_cfg%nbast, &
                ls_integral_cfg%nbast, num_int, order_geo, .false.)

                 ! adds the imaginary part of two-electron integrals
                jmat = 0
                do imat = 1, num_int
                    if (data_type(imat)==QIMAGMAT .or. data_type(imat)==QCMPLXMAT) then
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(val_int(imat), QIMAGMAT, ptr_val_int)
                        jmat = jmat+1
                        call mat_daxpy(1.0_realk, tmp_val_int(jmat), ptr_val_int)
                    end if
                end do
                
                
                call II_get_hodi_eri_contract1(ls_integral_cfg%lupri, ls_integral_cfg%luerr, &
                ls_integral_cfg%ls_setting, tmp_val_int, tmp_var_dens, &
                num_imag_dens, 2, 4, ls_integral_cfg%nbast, ls_integral_cfg%nbast, ls_integral_cfg%nbast, &
                ls_integral_cfg%nbast, num_int, order_geo, .false.)
                
                ! adds the imaginary part of two-electron integrals
                jmat = 0
                do imat = 1, num_int
                    if (data_type(imat)==QIMAGMAT .or. data_type(imat)==QCMPLXMAT) then
                        ! converts QcMat to LSDALTON Matrix type
                        call ls_qcmatrix_get_host_mat(val_int(imat), QIMAGMAT, ptr_val_int)
                        jmat = jmat+1
                        ! II_get_hodi_eri_contract1() returns exchange integrals with opposite sign
                        call mat_daxpy(-0.5_realk, tmp_val_int(jmat), ptr_val_int)
                    end if
                end do
            end if
            ! cleans up
            do imat = 1, num_alloc_dens
                call mat_free(tmp_var_dens(imat))
            end do
            do imat = 1, num_int
                call mat_free(tmp_val_int(imat))
            end do
            call mem_dealloc(tmp_var_dens)
            call mem_dealloc(tmp_val_int)
            deallocate(data_type)
            nullify(data_type)
                     
                     
                     ! MaR: End new geo. deriv. handling            
               else
                  
                  call lsquit('ls_openrsp_two_oper_mat>> perturbations not implemented', &
                              ls_integral_cfg%lupri)
                  ! gets the orders of geometric and magnetic derivatives
                  order_geo = 0
                  order_mag = 0
                  do imat = 1, num_pert
                     select case (pert_labels(imat))
                     case (OPENRSP_GEO_PERT)
                         order_geo = order_geo+pert_orders(imat)
                     case (OPENRSP_MAG_PERT)
                         order_mag = order_mag+pert_orders(imat)
                     case default
                         write(ls_integral_cfg%lupri,100) imat, pert_labels(imat)
                         call lsquit('ls_openrsp_two_oper_mat>> unknown perturbations', &
                                    ls_integral_cfg%lupri)
                     end select
                  end do
               end if
            end if
        end select
        return
100     format("ls_openrsp_two_oper_mat>> ",8I8)

    end subroutine ls_openrsp_two_oper_mat

    ! callback subroutine of expectation values of (derivatives of) two-electron integrals
    ! FIXME: MaR: Shouldn't there be only one of num_var_dens and num_contr_dens (it's number
    ! of tuples of two density matrices to contract with, right?)
    subroutine ls_openrsp_two_oper_exp(num_pert,       &
                                       pert_labels,    &
                                       pert_orders,    &
                                       num_var_dens,   &
                                       var_ao_dens,    &
                                       num_contr_dens, &
                                       contr_ao_dens,  &
                                       len_ctx,        &
                                       user_ctx,       &
                                       num_exp,        &
                                       val_exp)
        use memory_handling, only: mem_alloc, &
                                   mem_dealloc
        use matrix_operations, only: mat_init,   &
                                     mat_assign, &
                                     mat_free
                                     
        integer(kind=INTK), intent(in) :: num_pert
        integer(kind=INTK), intent(in) :: pert_labels(num_pert)
        integer(kind=INTK), intent(in) :: pert_orders(num_pert)
        integer(kind=INTK), intent(in) :: num_var_dens
        type(QcMat), intent(in) :: var_ao_dens(num_var_dens)
        integer(kind=INTK), intent(in) :: num_contr_dens
        type(QcMat), intent(in) :: contr_ao_dens(num_contr_dens)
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
        integer(kind=INTK) order_geo
        ! order of magnetic derivatives with LAOs
        integer(kind=INTK) order_mag
        ! offset of expectation values
        integer(kind=INTK) offset_exp
        ! incremental recorders
        integer(kind=INTK) imat, idens
        ! error information
        integer(kind=4) ierr
        integer i, order_el, order_elgr, order_mag0, j, k, n, num_exp_call
        ! gets configuration of integrals
        
        ! matrix pointer to the AO density matrices
        type(Matrix), pointer :: ptr_var_dens, ptr_contr_dens
        ! temporary matrices for the AO density matrices
        type(Matrix), pointer :: tmp_var_dens(:), tmp_contr_dens(:)
        
!FIXME: this will be taken care by OpenRSP library
        val_exp = 0.0
        
        ls_integral_cfg = transfer(user_ctx, ls_integral_cfg)
        select case (num_pert)
        ! unperturbed two-electron integrals
        case (0)
            allocate(val_int(num_var_dens))
            do imat = 1, num_var_dens
                ierr = QcMatCreate_f(A=val_int(imat))
                if (ierr/=QSUCCESS) then
                    write(ls_integral_cfg%lupri,100) imat, num_var_dens
                    call lsquit('ls_openrsp_two_oper_exp>> call QcMatCreate_f()', &
                                ls_integral_cfg%lupri)
                end if
            end do
            call ls_openrsp_two_oper_mat(num_pert,     &
                                         pert_labels,  &
                                         pert_orders,  &
                                         num_var_dens, &
                                         var_ao_dens,  &
                                         len_ctx,      &
                                         user_ctx,     &
                                         num_var_dens, &
                                         val_int)
            allocate(tmp_exp(2))
            offset_exp = 0
            do imat = 1, num_var_dens
                do idens = 1, num_contr_dens
!FIXME: add values or assign new values?
                    ierr = QcMatGetMatProdTrace_f(A=val_int(imat),           &
                                                  B=contr_ao_dens(idens),    &
                                                  op_B=MAT_NO_OPERATION,     &
                                                  num_blocks=NUM_COMPONENTS, &
                                                  trace=tmp_exp)
                    val_exp(offset_exp+2*idens-1:offset_exp+2*idens) = &
                    val_exp(offset_exp+2*idens-1:offset_exp+2*idens) + &
                    tmp_exp
                    if (ierr/=QSUCCESS) then
                        write(ls_integral_cfg%lupri,100) idens,          &
                                                         num_contr_dens, &
                                                         imat,           &
                                                         num_var_dens
                        call lsquit('ls_openrsp_two_oper_exp>> call QcMatGetMatProdTrace_f()', &
                                    ls_integral_cfg%lupri)
                    end if
                end do
                ierr = QcMatDestroy_f(A=val_int(imat))
                if (ierr/=QSUCCESS) then
                    write(ls_integral_cfg%lupri,100) imat, num_var_dens
                    call lsquit('ls_openrsp_two_oper_exp>> call QcMatDestroy_f()', &
                                ls_integral_cfg%lupri)
                end if
                offset_exp = offset_exp+2*num_contr_dens
            end do
            deallocate(tmp_exp)
        case default
        
         ! gets the orders of geometric derivatives, electric dipole perturbations
            ! electric dipole gradient perturbations, magnetic derivatives without LAOs
            ! and magnetic derivatives with LAOs
            order_geo = 0
            order_el = 0
            order_elgr = 0
            order_mag0 = 0
            order_mag = 0
            do imat = 1, num_pert
                select case (pert_labels(imat))
                case (OPENRSP_GEO_PERT)
                    order_geo = order_geo+pert_orders(imat)
                case (OPENRSP_EL_PERT)
                    order_el = order_el+pert_orders(imat)
                case (OPENRSP_ELGR_PERT)
                    order_elgr = order_elgr+pert_orders(imat)
                case (OPENRSP_MAG0_PERT)
                    order_mag0 = order_mag0+pert_orders(imat)
                case (OPENRSP_MAG_PERT)
                    order_mag = order_mag+pert_orders(imat)
                case default
                    write(ls_integral_cfg%lupri,100) imat, pert_labels(imat)
                    call lsquit('ls_openrsp_two_oper_exp>> unknown perturbations', &
                                ls_integral_cfg%lupri)
                end select
            end do
        
            ! zero integrals
            if (any(pert_labels==OPENRSP_EL_PERT) .or.   &
                any(pert_labels==OPENRSP_ELGR_PERT) .or. &
                any(pert_labels==OPENRSP_MAG0_PERT)) then
!FIXME: return zero values or do nothing?
                !val_exp = 0.0
            else
! MaR: Begin new geo. deriv. handling
               if (any(pert_labels==OPENRSP_GEO_PERT)) then
               
               
               ! Set up the call
               
   
            

                         call mem_alloc(tmp_var_dens, num_var_dens)
            call mem_alloc(tmp_contr_dens, num_var_dens)
            do imat = 1, num_var_dens
                call mat_init(tmp_var_dens(imat),    &
                              ls_integral_cfg%nbast, &
                              ls_integral_cfg%nbast)
                call mat_init(tmp_contr_dens(imat),     &
                              ls_integral_cfg%nbast, &
                              ls_integral_cfg%nbast)
            end do
             
             
             ! MaR: See fixme at start of routine concerning num_var_dens and num_contr_dens: Using only num_var dens
             
                     do imat = 1, num_var_dens
                           call ls_qcmatrix_get_host_mat(var_ao_dens(imat), &
                                                         QREALMAT,          &
                                                         ptr_var_dens)
                           call mat_assign(tmp_var_dens(imat), ptr_var_dens)

                     end do                    
                                          
                     do imat = 1, num_var_dens
                           call ls_qcmatrix_get_host_mat(contr_ao_dens(imat), &
                                                         QREALMAT,          &
                                                         ptr_contr_dens)
                           call mat_assign(tmp_contr_dens(imat), ptr_contr_dens)

                     end do                    
                     

!FIXME: if II_get_Fock_mat() accepts type(Matrixp), we can avoid the use of
!FIXME: tmp_var_dens and tmp_contr_dens''


write(*,*) 'Detected a GEO call of order', order_geo
write(*,*) 'This was from a pert labels array', pert_labels

if (order_geo == 2) then
                    
                    allocate(tmp_exp(num_exp * 2))
                    num_exp_call = num_exp * 2
                            
              else
              
                  allocate(tmp_exp(num_exp))
                  num_exp_call = num_exp
                  
              end if
                         
                 tmp_exp = 0.0_realk


!                write(*,*) 'Initial val_exp', val_exp
! 
!                write(*,*) 'Before Coulomb call', tmp_exp
           
               ! Make the call
               call II_get_hodi_eri_contract2(ls_integral_cfg%lupri, ls_integral_cfg%luerr, &
                ls_integral_cfg%ls_setting, tmp_exp, tmp_var_dens, tmp_contr_dens, num_var_dens, &
               1, 2, 3, 4 , ls_integral_cfg%nbast,ls_integral_cfg%nbast, ls_integral_cfg%nbast, &
               ls_integral_cfg%nbast, num_exp_call, order_geo, .false.)

!                               write(*,*) 'After Coulomb call', tmp_exp
               
              n  =  int (-0.5 + sqrt(0.25  + 4.0 * 0.5 * float(num_exp)) + 0.0000001)
               
              if (order_geo == 2) then
                    
                    
                  k = 1
                  
                  do i = 1, n
                  
                     do j = i, n
                        val_exp(2 * (k)  - 1) = val_exp(2 * (k)  - 1) &
                                              + tmp_exp((n) * (i - 1) + j )
                  
                        k = k + 1
                  
                     end do
                                    
                  end do
                            
              else
              
                  do k = 1, num_exp
                     val_exp(2 * (k)  - 1) = val_exp(2 * (k)  - 1) &
                                           + tmp_exp(k) 
                     
                  end do
                 
              end if
               
                         
               tmp_exp = 0.0_realk
               call II_get_hodi_eri_contract2(ls_integral_cfg%lupri, ls_integral_cfg%luerr, &
                ls_integral_cfg%ls_setting, tmp_exp, tmp_var_dens, tmp_contr_dens, num_var_dens, &
               1, 3, 2, 4, ls_integral_cfg%nbast, ls_integral_cfg%nbast, ls_integral_cfg%nbast, &
               ls_integral_cfg%nbast, num_exp_call, order_geo, .false.)
             
!                             write(*,*) 'After exchange call', tmp_exp
!              
             
               
              if (order_geo == 2) then
                    
                    
                  k = 1
                  
                  do i = 1, n
                  
                     do j = i, n
                        ! II_get_hodi_eri_contract1() returns exchange integrals with opposite sign
                        val_exp(2 * (k)  - 1) = val_exp(2 * (k)  - 1) &
                                              - 0.5_realk*tmp_exp((n) * (i - 1) + j )
                  
                        k = k + 1
                  
                     end do
                                    
                  end do
                            
              else
              
                  do k = 1, num_exp
                     ! II_get_hodi_eri_contract1() returns exchange integrals with opposite sign
                     val_exp(2 * (k)  - 1) = val_exp(2 * (k)  - 1) &
                                           - 0.5_realk*tmp_exp(k) 
                     
                  end do
                 
              end if
!                               write(*,*) 'Final val_exp', val_exp
            
                         ! cleans up
            do imat = 1, num_var_dens
                call mat_free(tmp_var_dens(imat))
                call mat_free(tmp_contr_dens(imat))
            end do
            call mem_dealloc(tmp_var_dens)
            call mem_dealloc(tmp_contr_dens)
            deallocate(tmp_exp)
             
                  
 ! MaR: End new geo. deriv. handling            
               else
 
                  call lsquit('ls_openrsp_two_oper_exp>> perturbations not implemented', &
                              ls_integral_cfg%lupri)
                  ! gets the orders of geometric and magnetic derivatives
                  order_geo = 0
                  order_mag = 0
                  do imat = 1, num_pert
                     select case (pert_labels(imat))
                     case (OPENRSP_GEO_PERT)
                        order_geo = order_geo+pert_orders(imat)
                     case (OPENRSP_MAG_PERT)
                        order_mag = order_mag+pert_orders(imat)
                     case default
                        write(ls_integral_cfg%lupri,100) imat, pert_labels(imat)
                        call lsquit('ls_openrsp_two_oper_exp>> unknown perturbations', &
                                    ls_integral_cfg%lupri)
                     end select
                  end do
               end if
            end if
        end select
        return
100     format("ls_openrsp_two_oper_exp>> ",8I8)

    end subroutine ls_openrsp_two_oper_exp

end module ls_openrsp_callback
