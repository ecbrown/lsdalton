!> \brief wrappers of OpenRSP library
!> \author Bin Gao
!> \date 2015-02-10
module ls_openrsp_wrapper

    use precision, only: INTK, realk
    use qcmatrix_f, only: QSUCCESS,               &
                          QREALMAT,               &
                          COPY_PATTERN_AND_VALUE, &
                          QcMat,                  &
                          QcMatCreate_f,          &
                          QcMatBlockCreate_f,     &
                          QcMatSetExternalMat_f,  &
                          QcMatDestroy_f
    use openrsp_f
    use ls_openrsp_callback, only: openrsp_solver_cfg_t,         &
                                   openrsp_integral_cfg_t,       &
                                   ls_openrsp_init_cfg,          &
                                   ls_openrsp_linear_rsp_solver, &
                                   ls_openrsp_overlap_mat,       &
                                   ls_openrsp_overlap_exp,       &
                                   ls_openrsp_one_oper_mat,      &
                                   ls_openrsp_one_oper_exp,      &
                                   ls_openrsp_two_oper_mat,      &
                                   ls_openrsp_two_oper_exp
    use ls_openrsp_perturbations

    implicit none

    ! configuration for OpenRSP library wrappers
    type, public :: openrsp_cfg_t
!FIXME: only one type of property to be calculated for the time being
        private
        ! number of perturbation labels
        integer(kind=INTK) :: num_pert = 0
        ! perturbation labels
        integer, pointer :: pert_labels(:)
        ! number of frequencies
        integer(kind=INTK) :: num_freqs = 0
        ! frequencies
        real(kind=realk), pointer :: pert_freqs(:)
        ! k number of the kn rule
        integer(kind=INTK) :: kn_rule = 0
    end type openrsp_cfg_t

    public :: ls_openrsp_init
    public :: ls_openrsp_input
    public :: ls_openrsp_run
    public :: ls_openrsp_finalize

    contains

    ! initializes the context of calculations using OpenRSP library
    subroutine ls_openrsp_init(ls_openrsp_cfg)
        type(openrsp_cfg_t), intent(inout) :: ls_openrsp_cfg
        nullify(ls_openrsp_cfg%pert_labels)
        nullify(ls_openrsp_cfg%pert_freqs)
    end subroutine ls_openrsp_init

    ! processes the input file
    subroutine ls_openrsp_input(ls_openrsp_cfg, lucmd, lupri, readword, word)
        type(openrsp_cfg_t), intent(inout) :: ls_openrsp_cfg
!FIXME: uses (kind=4) for integers and logicals
        integer, intent(in) :: lucmd
        integer, intent(in) :: lupri
        logical, intent(inout) :: readword
        character(80), intent(inout) :: word
        character(2) prompt
        integer(kind=INTK) freq_first
        integer(kind=INTK) ipert, ifreq, jfreq
        do while (readword)
            read(lucmd,100,err=200,end=200) word
            if (word=='*END OF INPUT') then
                readword = .false.
                exit
            end if
            prompt = word(1:2)
            ! end of **OPENRSP
            if (prompt=='**') then
                readword = .false.
                exit
            ! comments
            else if ((prompt(1:1)=='!') .or. (prompt(1:1)=='#')) then
                cycle
            else if (prompt(1:1)=='*') then
                select case (trim(word))
                ! keywords for custom property specification
                case ('*CUSTOM')
                    do
                        read(lucmd,100,err=200,end=200) word
                        if (word(1:2)=='**' .or. word=='*END OF INPUT') then
                            readword = .false.
                            exit
                        else if (word(1:1)=='!' .or. word(1:1)=='#') then
                            cycle
                        else
                            select case (trim(word))
                            case ('.PERT_LABELS')
                                read(lucmd,*,err=200,end=200) ls_openrsp_cfg%num_pert
                                allocate(ls_openrsp_cfg%pert_labels(ls_openrsp_cfg%num_pert))
                                do ipert = 1, ls_openrsp_cfg%num_pert
                                    read(lucmd,100,err=200,end=200) word
                                    select case (trim(word))
                                    case ('EL')
                                        ls_openrsp_cfg%pert_labels(ipert) = OPENRSP_EL_PERT
                                    case ('GEO')
                                        ls_openrsp_cfg%pert_labels(ipert) = OPENRSP_GEO_PERT
                                    case default
                                        write(lupri,100) ' Label "'//trim(word)// &
                                                         '" not recognized in .PERT_LABELS.'
                                        call lsquit('ls_openrsp_input>> illegal label in .PERT_LABELS.', &
                                                    lupri)
                                    end select
                                end do
                            case ('.PERT_FREQS')
                                if (ls_openrsp_cfg%num_pert==0) then
                                    call lsquit('ls_openrsp_input>> .PERT_FREQS should be after .PERT_LABELS.', &
                                                lupri)
                                end if
                                read(lucmd,*,err=200,end=200) ls_openrsp_cfg%num_freqs
                                ! the first is the frequency of the first perturbation label,
                                ! as the sum of all other frequencies
                                allocate(ls_openrsp_cfg%pert_freqs(2*(ls_openrsp_cfg%num_freqs+1)*ls_openrsp_cfg%num_pert))
                                freq_first = 1
                                do ifreq = 1, ls_openrsp_cfg%num_freqs
                                    ls_openrsp_cfg%pert_freqs(freq_first) = 0.0
                                    jfreq = freq_first+1
                                    ls_openrsp_cfg%pert_freqs(jfreq) = 0.0
                                    do ipert = 2, ls_openrsp_cfg%num_pert
                                        jfreq = jfreq+1
                                        ! reads frequencies from the second perturbation
                                        read(lucmd,*,err=200,end=200) ls_openrsp_cfg%pert_freqs(jfreq)
                                        ls_openrsp_cfg%pert_freqs(freq_first) = ls_openrsp_cfg%pert_freqs(freq_first) &
                                                                              - ls_openrsp_cfg%pert_freqs(jfreq)
                                        jfreq = jfreq+1
                                        ls_openrsp_cfg%pert_freqs(jfreq) = 0.0
                                    end do
                                    freq_first = jfreq+1
                                end do
                            case ('.KN_RULE')
                                read(lucmd,*,err=200,end=200) ls_openrsp_cfg%kn_rule
                            case default
                                write(lupri,100) ' Keyword "'//trim(word)// &
                                                 '" not recognized in *CUSTOM.'
                                call lsquit('ls_openrsp_input>> illegal keyword in *CUSTOM.', &
                                            lupri)
                            end select
                        end if
                    end do
                case default
                    write(lupri,100) ' Keyword "'//trim(word)// &
                                     '" not recognized in **OPENRSP.'
                    call lsquit('ls_openrsp_input>> illegal keyword in **OPENRSP.', &
                                lupri)
                end select
            end if
        end do
        return
200     readword = .false.
        return
100     format(A)
    end subroutine ls_openrsp_input

    ! performs the calculations using OpenRSP library
    subroutine ls_openrsp_run(nbast,          &
                              lupri,          &
                              luerr,          &
                              mol_info,       &
                              ls_setting,     &
                              decomp,         &
                              rspsolverinput, &
                              ls_openrsp_cfg, &
                              F,              &
                              D,              &
                              S)
        use molecule_typetype, only: MOLECULEINFO
        use molecule_type, only: molecule_get_num_atoms,  &
                                 molecule_get_atom_coord, &
                                 molecule_get_atom_charge
        use TYPEDEFTYPE, only: LSSETTING
        use decompMod, only: DecompItem
        use response_wrapper_type_module, only: RSPSOLVERinputitem
        use Matrix_module, only: Matrix, &
                                 Matrixp
        use matrixp_operations, only: Matrixp_SetMat,    &
                                      Matrixp_Create,    &
                                      Matrixp_Duplicate, &
                                      Matrixp_Scale,     &
                                      Matrixp_Destroy
        integer, intent(in) :: nbast
        integer, intent(in) :: lupri
        integer, intent(in) :: luerr
        type(MOLECULEINFO), intent(in) :: mol_info
        type(LSSETTING), target, intent(in) :: ls_setting
        type(decompItem), intent(in) :: decomp
        type(RSPSOLVERinputitem), intent(in) :: rspsolverinput
        type(openrsp_cfg_t), intent(in) :: ls_openrsp_cfg
        type(Matrix), target, intent(in) :: F
        type(Matrix), target, intent(in) :: D
        type(Matrix), target, intent(in) :: S
        ! number of atoms
        integer num_atoms
        ! configuration for linear response equation/response eigenvalue solvers
        type(openrsp_solver_cfg_t) ls_rsp_solver_cfg
        ! configuration for integrals
        type(openrsp_integral_cfg_t) ls_integral_cfg
        ! encoded user context
        integer(kind=INTK) len_user_ctx
        ! accumulated perturbation marker
        integer(kind=INTK) acc_pert
        character(len=1), allocatable :: user_ctx(:)
        ! context of response theory calculations
        type(OpenRSP) open_rsp
        ! coordinates of atoms
        real(realk), allocatable :: coord_atoms(:,:)
        ! charges of atoms
        real(realk), allocatable :: charge_atoms(:)
!FIXME: leave perturbations and their orders of different integrals here
!FIXME: or put them into another (module) file, like ls_openrsp_perturbations.F90?
        ! perturbations that overlap integrals depend on
        integer(kind=INTK), parameter :: overlap_num_pert = 2_INTK
        integer(kind=INTK), parameter :: overlap_pert_labels(2) = (/OPENRSP_GEO_PERT, &
                                                                    OPENRSP_MAG_PERT/)
        integer(kind=INTK), parameter :: overlap_pert_orders(2) = (/99_INTK, &  !large number for infinite
                                                                    99_INTK/)
        ! perturbations that one-electron integrals depend on
        integer(kind=INTK), parameter :: one_int_num_pert = 5_INTK
        integer(kind=INTK), parameter :: one_int_pert_labels(5) = (/OPENRSP_GEO_PERT,  &
                                                                    OPENRSP_EL_PERT,   &
                                                                    OPENRSP_ELGR_PERT, &
                                                                    OPENRSP_MAG0_PERT, &
                                                                    OPENRSP_MAG_PERT/)
        integer(kind=INTK), parameter :: one_int_pert_orders(5) = (/99_INTK, &  !large number for infinite
                                                                    1_INTK,  &
                                                                    1_INTK,  &
                                                                    2_INTK,  &  !FIXME: to check
                                                                    99_INTK/)
        ! perturbations that two-electron integrals depend on
        integer(kind=INTK), parameter :: two_int_num_pert = 2_INTK
        integer(kind=INTK), parameter :: two_int_pert_labels(2) = (/OPENRSP_GEO_PERT, &
                                                                    OPENRSP_MAG_PERT/)
        integer(kind=INTK), parameter :: two_int_pert_orders(2) = (/99_INTK, &  !large number for infinite
                                                                    99_INTK/)
        ! pointers to the unperturbed matrices
        type(Matrixp), pointer :: F_ptr
        type(Matrixp), pointer :: D_ptr
        ! alpha part density matrix for closed shell
        type(Matrixp) D_alpha
        type(Matrixp), pointer :: S_ptr
        ! QcMat type matrices
        type(QcMat) F_unpert
        type(QcMat) D_unpert
        type(QcMat) S_unpert
        ! response functions
        integer(kind=INTK) size_rsp_funs
        real(kind=realk), pointer :: rsp_funs(:)
        ! incremental recorder over perturbations
        integer(kind=INTK) ipert
        ! error information
        integer(kind=4) ierr
        ! checks the context of calculations
        if (.not.associated(ls_openrsp_cfg%pert_labels)) then
            call lsquit('ls_openrsp_run>> perturbation labels not read', &
                        lupri)
        end if
        if (.not.associated(ls_openrsp_cfg%pert_freqs)) then
            call lsquit('ls_openrsp_run>> perturbation frequencies not read', &
                        lupri)
        end if
        ! gets the number of atoms
        call molecule_get_num_atoms(mol_info, num_atoms)
        ! sets the configurations for linear response equation/response eigenvalue
        ! solvers and integrals
        call ls_openrsp_init_cfg(num_atoms,         &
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
        ! creates the context of response theory calculations
        ierr = OpenRSPCreate_f(open_rsp)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call OpenRSPCreate_f()', &
                        lupri)
        end if
        ! gets the coordinates and charges of atoms
        allocate(coord_atoms(3,num_atoms), stat=ierr)
        if (ierr/=0) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> memory for coordinates of atoms', &
                        lupri)
        end if
        call molecule_get_atom_coord(mol_info, num_atoms, coord_atoms, lupri)
        allocate(charge_atoms(num_atoms), stat=ierr)
        if (ierr/=0) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> memory for charges of atoms', &
                        lupri)
        end if
        call molecule_get_atom_charge(mol_info, num_atoms, charge_atoms, lupri)
        ! sets the information of molecule
        ierr = OpenRSPSetNucGeoPerturbations_f(open_rsp,    &
                                               num_atoms,   &
                                               coord_atoms, &
                                               charge_atoms)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call OpenRSPSetNucGeoPerturbations_f()', &
                        lupri)
        end if
        deallocate(coord_atoms)
        deallocate(charge_atoms)
!FIXME: to implement
        !! sets the dipole origin
        !ierr = OpenRSPSetNucScalarPotential_f(open_rsp, DIPOLE_ORIGIN)
        !if (ierr/=QSUCCESS) then
        !    write(lupri,100) ierr
        !    call lsquit('ls_openrsp_run>> call OpenRSPSetNucScalarPotential_f()', &
        !                lupri)
        !end if
        !! sets the gauge origin
        !ierr = OpenRSPSetNucVectorPotential_f(open_rsp, GAUGE_ORIGIN)
        !if (ierr/=QSUCCESS) then
        !    write(lupri,100) ierr
        !    call lsquit('ls_openrsp_run>> call OpenRSPSetNucVectorPotential_f()', &
        !                lupri)
        !end if
        ! encodes the configuration of linear response equation solver
        len_user_ctx = size(transfer(ls_rsp_solver_cfg, user_ctx))
        allocate(user_ctx(len_user_ctx), stat=ierr)
        if (ierr/=0) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> memory for the configuration of linear response equation solver', &
                        lupri)
        end if
        user_ctx = transfer(ls_rsp_solver_cfg, user_ctx)
        ! sets the context of linear response equation solver
        ierr = OpenRSPSetLinearRSPSolver_f(open_rsp, &
                                           user_ctx, &
                                           ls_openrsp_linear_rsp_solver)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call OpenRSPSetLinearRSPSolver_f()', &
                        lupri)
        end if
        deallocate(user_ctx)
        ! encodes the configuration of integral calculations
        len_user_ctx = size(transfer(ls_integral_cfg, user_ctx))
        allocate(user_ctx(len_user_ctx), stat=ierr)
        if (ierr/=0) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> memory for the configuration of integral calculations', &
                        lupri)
        end if
        user_ctx = transfer(ls_integral_cfg, user_ctx)
        ! sets the context of perturbation dependent basis sets
        ierr = OpenRSPSetPDBS_f(open_rsp,               &
                                overlap_num_pert,       &
                                overlap_pert_labels,    &
                                overlap_pert_orders,    &
                                user_ctx,               &
                                ls_openrsp_overlap_mat, &
                                ls_openrsp_overlap_exp)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call OpenRSPSetPDBS_f()', &
                        lupri)
        end if
        ! adds one-electron integrals
        ierr = OpenRSPAddOneOper_f(open_rsp,                &
                                   one_int_num_pert,        &
                                   one_int_pert_labels,     &
                                   one_int_pert_orders,     &
                                   user_ctx,                &
                                   ls_openrsp_one_oper_mat, &
                                   ls_openrsp_one_oper_exp)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call OpenRSPAddOneOper_f()', &
                        lupri)
        end if
        ! adds two-electron integrals
        ierr = OpenRSPAddTwoOper_f(open_rsp,                &
                                   two_int_num_pert,        &
                                   two_int_pert_labels,     &
                                   two_int_pert_orders,     &
                                   user_ctx,                &
                                   ls_openrsp_two_oper_mat, &
                                   ls_openrsp_two_oper_exp)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call OpenRSPAddTwoOper_f()', &
                        lupri)
        end if
        deallocate(user_ctx)
        ! assembles the context of response theory calculations
        ierr = OpenRSPAssemble_f(open_rsp)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call OpenRSPAssemble_f()', &
                        lupri)
        end if
        ! writes the context of response theory calculations
        ierr = OpenRSPWrite_f(open_rsp, "ls_openrsp.log")
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call OpenRSPWrite_f()', lupri)
        end if
        ! sets the QcMat type unperturbed matrices
        allocate(F_ptr)
        call Matrixp_SetMat(F_ptr, F)
        ierr = QcMatCreate_f(A=F_unpert)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call QcMatCreate_f(F)', lupri)
        end if
        ierr = QcMatBlockCreate_f(A=F_unpert, dim_block=1_INTK)
        if (ierr/=QSUCCESS) then
            call lsquit('ls_openrsp_run>> call QcMatBlockCreate_f(F)', lupri)
        end if
        ierr = QcMatSetExternalMat_f(A=F_unpert,           &
                                     idx_block_row=1_INTK, &
                                     idx_block_col=1_INTK, &
                                     data_type=QREALMAT,   &
                                     A_ext=F_ptr)
        if (ierr/=QSUCCESS) then
            call lsquit('ls_openrsp_run>> call QcMatSetExternalMat_f(F)', lupri)
        end if
        allocate(D_ptr)
        !FIXME: only for closed shell
        call Matrixp_SetMat(D_alpha, D)
        call Matrixp_Create(D_ptr)
        call Matrixp_Duplicate(D_alpha, COPY_PATTERN_AND_VALUE, D_ptr)
        call Matrixp_Scale(1.0_realk, D_ptr)
        ierr = QcMatCreate_f(A=D_unpert)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call QcMatCreate_f(D)', lupri)
        end if
        ierr = QcMatBlockCreate_f(A=D_unpert, dim_block=1_INTK)
        if (ierr/=QSUCCESS) then
            call lsquit('ls_openrsp_run>> call QcMatBlockCreate_f(D)', lupri)
        end if
        ierr = QcMatSetExternalMat_f(A=D_unpert,           &
                                     idx_block_row=1_INTK, &
                                     idx_block_col=1_INTK, &
                                     data_type=QREALMAT,   &
                                     A_ext=D_ptr)
        if (ierr/=QSUCCESS) then
            call lsquit('ls_openrsp_run>> call QcMatSetExternalMat_f(D)', lupri)
        end if
        allocate(S_ptr)
        call Matrixp_SetMat(S_ptr, S)
        ierr = QcMatCreate_f(A=S_unpert)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call QcMatCreate_f(S)', lupri)
        end if
        ierr = QcMatBlockCreate_f(A=S_unpert, dim_block=1_INTK)
        if (ierr/=QSUCCESS) then
            call lsquit('ls_openrsp_run>> call QcMatBlockCreate_f()', lupri)
        end if
        ierr = QcMatSetExternalMat_f(A=S_unpert,           &
                                     idx_block_row=1_INTK, &
                                     idx_block_col=1_INTK, &
                                     data_type=QREALMAT,   &
                                     A_ext=S_ptr)
        if (ierr/=QSUCCESS) then
            call lsquit('ls_openrsp_run>> call QcMatSetExternalMat_f(S)', lupri)
        end if
        ! gets the size of response tensors
        size_rsp_funs = 1_INTK
       
       acc_pert = 0
        
       size_rsp_funs = 3**(count(ls_openrsp_cfg%pert_labels == OPENRSP_EL_PERT))
       acc_pert = acc_pert + count(ls_openrsp_cfg%pert_labels == OPENRSP_EL_PERT)
       
       
       do ipert = 1, count(ls_openrsp_cfg%pert_labels == OPENRSP_GEO_PERT)
       
          size_rsp_funs = size_rsp_funs * (3 * num_atoms + ipert -1)/ipert
             
       end do
             
       acc_pert = acc_pert + count(ls_openrsp_cfg%pert_labels == OPENRSP_GEO_PERT)
       
       if (.not.(acc_pert) == ls_openrsp_cfg%num_pert) then
       
          call lsquit('ls_openrsp_run>> perturbation tuple contained unsupported perturbations', &
                            lupri)
       
       end if
        
        
        allocate(rsp_funs(2*size_rsp_funs))
        ! run the calculations using OpenRSP library
        ierr = OpenRSPGetRSPFun_f(open_rsp,                     &
                                  F_unpert,                     &
                                  D_unpert,                     &
                                  S_unpert,                     &
                                  1_INTK,                       &
                                  (/ls_openrsp_cfg%num_pert/),  &
                                  ls_openrsp_cfg%pert_labels,   &
                                  (/ls_openrsp_cfg%num_freqs/), &
                                  ls_openrsp_cfg%pert_freqs,    &
                                  (/ls_openrsp_cfg%kn_rule/),   &
                                  size_rsp_funs,                &
                                  rsp_funs)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call OpenRSPGetRSPFun_f()', lupri)
        end if
!FIXME: check if closed shell restricted calculation
        write(lupri,"()")
        write(lupri,"(A)") "<<Response functions from OpenRSP>>="
        write(lupri,110) 2.0_realk*rsp_funs(1:2*size_rsp_funs)
        write(lupri,"(A)") "@"
        write(lupri,"()")
        ! cleans up
        deallocate(rsp_funs)
        nullify(rsp_funs)
        ierr = QcMatDestroy_f(A=F_unpert)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call QcMatDestroy_f(F)', lupri)
        end if
        ierr = QcMatDestroy_f(A=D_unpert)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call QcMatDestroy_f(D)', lupri)
        end if
        ierr = QcMatDestroy_f(A=S_unpert)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call QcMatDestroy_f(S)', lupri)
        end if
        deallocate(F_ptr)
        nullify(F_ptr)
        call Matrixp_Destroy(D_ptr)
        deallocate(D_ptr)
        nullify(D_ptr)
        deallocate(S_ptr)
        nullify(S_ptr)
        ! destroys the context of response theory calculations
        ierr = OpenRSPDestroy_f(open_rsp)
        if (ierr/=QSUCCESS) then
            write(lupri,100) ierr
            call lsquit('ls_openrsp_run>> call OpenRSPDestroy_f()', lupri)
        end if
100     format("ls_openrsp_run>> ",8I8)
110     format(3(" (",F16.10,",",F16.10,")"))
    end subroutine ls_openrsp_run

    ! destroys the context of calculations using OpenRSP library
    subroutine ls_openrsp_finalize(ls_openrsp_cfg)
        type(openrsp_cfg_t), intent(inout) :: ls_openrsp_cfg
        ls_openrsp_cfg%num_pert = 0
        if (associated(ls_openrsp_cfg%pert_labels)) then
            deallocate(ls_openrsp_cfg%pert_labels)
            nullify(ls_openrsp_cfg%pert_labels)
        end if
        ls_openrsp_cfg%num_freqs = 0
        if (associated(ls_openrsp_cfg%pert_freqs)) then
            deallocate(ls_openrsp_cfg%pert_freqs)
            nullify(ls_openrsp_cfg%pert_freqs)
        end if
        ls_openrsp_cfg%kn_rule = 0
    end subroutine ls_openrsp_finalize

end module ls_openrsp_wrapper
