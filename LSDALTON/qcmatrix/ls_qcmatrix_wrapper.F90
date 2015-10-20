!> \brief wrappers of QcMatrix library
!> \author Bin Gao
!> \date 2014-06-15
module ls_qcmatrix_wrapper
    use precision, only: INTK, realk
    use qcmatrix_backend
    use qcmatrix_f

    implicit none

    ! type of information of QcMatrix library wrappers
    type, public :: qcmat_cfg_t
        private
        logical(kind=4) :: do_test = .false.
        logical(kind=4) :: do_scf = .false.
        integer(kind=4) :: num_alpha_occ = 0
        integer(kind=4), pointer :: alpha_occ_num(:,:)
        integer(kind=4) :: num_beta_occ = 0
        integer(kind=4), pointer :: beta_occ_num(:,:)
    end type qcmat_cfg_t

    ! IO unit of standard output
    integer(kind=4), parameter, private :: STDOUT = 6
    ! one component
    integer(kind=INTK), parameter, private :: NUM_COMPONENTS = 1_INTK
    integer(kind=INTK), parameter, private :: IDX_BLOCKS(2) = (/ &
        1_INTK,1_INTK/)

    public :: ls_qcmatrix_init
    public :: ls_qcmatrix_input
    public :: ls_qcmatrix_test
    !public :: ls_qcmatrix_scf
    public :: ls_qcmatrix_finalize

    public :: ls_qcmatrix_zero_mat
    public :: ls_qcmatrix_get_host_mat

    interface ls_qcmatrix_get_host_mat
        module procedure ls_qcmatrix_get_host_Matrix, &
                         ls_qcmatrix_get_host_Matrixp
    end interface ls_qcmatrix_get_host_mat

    contains

    !> \brief initializes the QcMatrix library wrappers
    !> \author Bin Gao
    !> \date 2014-06-15
    subroutine ls_qcmatrix_init(ls_qcmat_cfg)
        type(qcmat_cfg_t), intent(inout) :: ls_qcmat_cfg
        ls_qcmat_cfg%do_test = .false.
        ls_qcmat_cfg%do_scf = .false.
        ls_qcmat_cfg%num_alpha_occ = 0
        nullify(ls_qcmat_cfg%alpha_occ_num)
        ls_qcmat_cfg%num_beta_occ = 0
        nullify(ls_qcmat_cfg%beta_occ_num)
        return
    end subroutine ls_qcmatrix_init

    !> \brief processes input
    !> \author Bin Gao
    !> \date 2014-06-15
    subroutine ls_qcmatrix_input(ls_qcmat_cfg, lucmd, lupri, readword, word)
        type(qcmat_cfg_t), intent(inout) :: ls_qcmat_cfg
!FIXME: uses (kind=4) for integers and logicals
        integer, intent(in) :: lucmd
        integer, intent(in) :: lupri
        logical, intent(inout) :: readword
        character(80), intent(inout) :: word
        character(2) prompt
        do while (readword)
            read(lucmd,100,err=200,end=200) word
            if (word=='*END OF INPUT') then
                readword = .false.
                exit
            end if
            prompt = word(1:2)
            ! end of **QCMATRIX
            if (prompt=='**') then
                readword = .false.
                exit
            ! comments
            else if ((prompt(1:1)=='!') .or. (prompt(1:1)=='#')) then
                cycle
            else if (prompt(1:1)=='*') then
                select case (trim(word))
                case ('*SCF')
                    ls_qcmat_cfg%do_scf = .true.
                    do
                        read(lucmd,100,err=200,end=200) word
                        if (word(1:2)=='**' .or. word=='*END OF INPUT') then
                            readword = .false.
                            exit
                        else if (word(1:1)=='!' .or. word(1:1)=='#') then
                            cycle
                        else
                            select case (trim(word))
                            case ('.ALPHA')
                                read(lucmd,*) ls_qcmat_cfg%num_alpha_occ
                                if (ls_qcmat_cfg%num_alpha_occ>0) then
                                    allocate(ls_qcmat_cfg%alpha_occ_num(2,ls_qcmat_cfg%num_alpha_occ))
                                    read(lucmd,*) ls_qcmat_cfg%alpha_occ_num
                                end if
                            case ('.BETA')
                                read(lucmd,*) ls_qcmat_cfg%num_beta_occ
                                if (ls_qcmat_cfg%num_beta_occ>0) then
                                    allocate(ls_qcmat_cfg%beta_occ_num(2,ls_qcmat_cfg%num_beta_occ))
                                    read(lucmd,*) ls_qcmat_cfg%beta_occ_num
                                end if
                            case default
                                write(lupri,100) ' Keyword "'//trim(word)// &
                                                 '" not recognized in **QCMATRIX.'
                                call lsquit('ls_qcmatrix_input>> illegal keyword in *SCF.', &
                                            lupri)
                            end select
                        end if
                    end do
                case default
                    write(lupri,100) ' Keyword "'//trim(word)// &
                                     '" not recognized in **QCMATRIX.'
                    call lsquit('ls_qcmatrix_input>> illegal keyword in **QCMATRIX.', &
                                lupri)
                end select
            else if (prompt(1:1)=='.') then
                select case (trim(word))
                case ('.TEST')
                    ls_qcmat_cfg%do_test = .true.
                case default
                    write(lupri,100) ' Keyword "'//trim(word)// &
                                     '" not recognized in **QCMATRIX.'
                    call lsquit('ls_qcmatrix_input>> illegal keyword in **QCMATRIX.', &
                                lupri)
                end select
            end if
        end do
        return
200     readword = .false.
        return
100     format(A)
    end subroutine ls_qcmatrix_input

    !> \brief performs the Fortran test of the QcMatrix library
    !> \author Bin Gao
    !> \date 2014-06-15
    subroutine ls_qcmatrix_test(lupri, ls_qcmat_cfg)
        integer, intent(in) :: lupri
        type(qcmat_cfg_t), intent(inout) :: ls_qcmat_cfg
        if (ls_qcmat_cfg%do_test) then
            write(lupri,100) ""
            write(lupri,100) "Fortran test of the QcMatrix library"
            write(lupri,100) "===================================="
            write(lupri,100) ""
            call test_f_QcMatrix(lupri)
            write(lupri,100) ""
            write(lupri,100) "End of the test of the QcMatrix library"
            write(lupri,100) "======================================="
            write(lupri,100) ""
        end if
        return
100     format(A)
    end subroutine ls_qcmatrix_test

    !> \brief finalizes the QcMatrix library wrappers
    !> \author Bin Gao
    !> \date 2014-06-15
    subroutine ls_qcmatrix_finalize(ls_qcmat_cfg)
        type(qcmat_cfg_t), intent(inout) :: ls_qcmat_cfg
        ls_qcmat_cfg%do_test = .false.
        ls_qcmat_cfg%do_scf = .false.
        ls_qcmat_cfg%num_alpha_occ = 0
        if (associated(ls_qcmat_cfg%alpha_occ_num)) then
            deallocate(ls_qcmat_cfg%alpha_occ_num)
            nullify(ls_qcmat_cfg%alpha_occ_num)
        end if
        ls_qcmat_cfg%num_beta_occ = 0
        if (associated(ls_qcmat_cfg%beta_occ_num)) then
            deallocate(ls_qcmat_cfg%beta_occ_num)
            nullify(ls_qcmat_cfg%beta_occ_num)
        end if
        return
    end subroutine ls_qcmatrix_finalize

    !> \brief returns zero matrices
    !> \author Bin Gao
    !> \date 2015-04-02
    subroutine ls_qcmatrix_zero_mat(A, num_row, num_col)
        type(QcMat), intent(inout) :: A(:)
        integer(kind=INTK), intent(in) :: num_row
        integer(kind=INTK), intent(in) :: num_col
        ! checks if the matrix is assembled or not
        logical(kind=4) assembled
        ! incremental recorder
        integer(kind=INTK) imat
        ! error information
        integer(kind=4) ierr
        do imat = 1, size(A)
            ! checks if the matrix is assembled or not
            ierr = QcMatIsAssembled_f(A=A(imat), &
                                      assembled=assembled)
            if (ierr/=QSUCCESS) then
                write(STDOUT,100) imat, size(A)
                call lsquit('ls_qcmatrix_zero_mat>> call QcMatIsAssembled_f()', &
                            -1_INTK)
            end if
            if (.not.assembled) then
                ierr = QcMatBlockCreate_f(A=A(imat), &
                                          dim_block=NUM_COMPONENTS)
                if (ierr/=QSUCCESS) then
                    write(STDOUT,100) imat, size(A)
                    call lsquit('ls_qcmatrix_zero_mat>> call QcMatBlockCreate_f()', &
                                -1_INTK)
                end if
                ierr = QcMatSetSymType_f(A=A(imat), &
                                         sym_type=QSYMMAT)
                if (ierr/=QSUCCESS) then
                    write(STDOUT,100) imat, size(A)
                    call lsquit('ls_qcmatrix_zero_mat>> call QcMatSetSymType_f()', &
                                -1_INTK)
                end if
                ierr = QcMatSetDataType_f(A=A(imat),                     &
                                          num_blocks=NUM_COMPONENTS,     &
                                          idx_block_row=IDX_BLOCKS(1:1), &
                                          idx_block_col=IDX_BLOCKS(2:2), &
                                          data_type=(/QREALMAT/))
                if (ierr/=QSUCCESS) then
                    write(STDOUT,100) imat, size(A)
                    call lsquit('ls_qcmatrix_zero_mat>> call QcMatSetDataType_f()', &
                                -1_INTK)
                end if
                ierr = QcMatSetDimMat_f(A=A(imat),       &
                                        num_row=num_row, &
                                        num_col=num_col)
                if (ierr/=QSUCCESS) then
                    write(STDOUT,100) imat, size(A)
                    call lsquit('ls_qcmatrix_zero_mat>> call QcMatSetDimMat_f()', &
                                -1_INTK)
                end if
                ierr = QcMatAssemble_f(A=A(imat))
                if (ierr/=QSUCCESS) then
                    write(STDOUT,100) imat, size(A)
                    call lsquit('ls_qcmatrix_zero_mat>> call QcMatAssemble_f()', &
                                -1_INTK)
                end if
            end if
            ierr = QcMatZeroEntries_f(A=A(imat))
            if (ierr/=QSUCCESS) then
                write(STDOUT,100) imat, size(A)
                call lsquit('ls_qcmatrix_zero_mat>> call QcMatZeroEntries_f()', &
                            -1_INTK)
            end if
        end do
        return
100     format("ls_qcmatrix_zero_mat>> ",2I8)
    end subroutine ls_qcmatrix_zero_mat

    !> \brief gets LSDALTON type(Matrix)
    !> \author Bin Gao
    !> \date 2015-04-02
    subroutine ls_qcmatrix_get_host_Matrix(A, data_type, A_mat)
        use Matrix_module, only: Matrix
        use matrixp_operations, only: Matrixp_GetMat
        type(QcMat), intent(in) :: A
        integer(kind=INTK), intent(in) :: data_type
        type(Matrix), pointer, intent(inout) :: A_mat
        type(Matrixp), pointer :: A_host
        integer(kind=4) ierr
        ierr = QcMatGetExternalMat_f(A=A,                         &
                                     idx_block_row=IDX_BLOCKS(1), &
                                     idx_block_col=IDX_BLOCKS(2), &
                                     data_type=data_type,         &
                                     A_ext=A_host)
        if (ierr/=QSUCCESS) then
            call lsquit('ls_qcmatrix_get_host_Matrix>> failed to call QcMatGetExternalMat_f()', &
                        -1_INTK)
        end if
        call Matrixp_GetMat(A_host, A_mat)
        return
    end subroutine ls_qcmatrix_get_host_Matrix

    !> \brief gets array of LSDALTON type(Matrixp)
    !> \author Bin Gao
    !> \date 2015-04-02
    subroutine ls_qcmatrix_get_host_Matrixp(A, data_type, A_matp)
        use Matrix_module, only: Matrixp
        use matrixp_operations, only: Matrixp_Associate
        type(QcMat), intent(in) :: A(:)
        integer(kind=INTK), intent(in) :: data_type(:)
        type(Matrixp), intent(inout) :: A_matp(:)
        type(Matrixp), pointer :: A_host
        integer(kind=INTK) imat
        integer(kind=4) ierr
        if (size(A)/=size(data_type) .or. size(A)/=size(A_matp)) then
            write(STDOUT,"(A,3I8)") "ls_qcmatrix_get_host_Matrixp>> ", &
                                    size(A), size(data_type), size(A_matp)
            call lsquit('ls_qcmatrix_get_host_Matrixp>> inconsistent sizes', &
                        -1_INTK)
        end if
        do imat = 1, size(A)
            ierr = QcMatGetExternalMat_f(A=A(imat),                   &
                                         idx_block_row=IDX_BLOCKS(1), &
                                         idx_block_col=IDX_BLOCKS(2), &
                                         data_type=data_type(imat),   &
                                         A_ext=A_host)
            if (ierr/=QSUCCESS) then
                call lsquit('ls_qcmatrix_get_host_Matrixp>> failed to call QcMatGetExternalMat_f()', &
                            -1_INTK)
            end if
            call Matrixp_Associate(A_matp(imat), A_host)
        end do
        return
    end subroutine ls_qcmatrix_get_host_Matrixp

end module ls_qcmatrix_wrapper
