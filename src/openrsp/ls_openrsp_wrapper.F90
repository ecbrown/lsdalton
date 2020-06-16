!> @file
!> Module containing wrapper functions for using OpenRSP library
!> \author Bin Gao and Magnus Ringholm
!> \date 2015-02-20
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
    use ls_qcmatrix_wrapper, only: NUM_COMPONENTS, &
                                   IDX_BLOCKS
    use OpenRSP_f
    use ls_openrsp_perturbations
#if defined(ENABLE_XCINT)
    use lsdalton_xcint_interface, only: print_basis_set_info, &
                                        xcint_init,           &
                                        xcint_finalize,       &
                                        xcint_set_basis,      &
                                        xcint_set_functional
#endif
    use Matrix_module, only: Matrix, &
                             Matrixp

    use response_wrapper_type_module, only: RSPSOLVERinputitem
    use decompMod, only: DecompItem

    implicit none

    ! Input information for general response functions
    type, public :: rspfun_input_t
        private
        ! Number of properties to be calculated
        integer(kind=INTK) :: num_props = 0
        ! Length of perturbation tuple for each property, size is the number of
        ! properties (num_props)
        integer(kind=INTK), pointer :: len_tuple(:)
        ! Ordered list of perturbation labels (perturbation tuple) for each
        ! property, size is sum(len_tuple), the first label of each property is
        ! the perturbation $a$
        integer(kind=QcPertInt), pointer :: pert_tuple(:)
        ! Number of different frequency configurations for each property, size
        ! is num_props
        integer(kind=INTK), pointer :: num_freq_configs(:)
        ! Complex frequencies of each perturbation label over all frequency
        ! configurations, size is 2*dot_product(len_tuple,num_freq_configs),
        ! and arranged as [num_freq_configs[i]][len_tuple[i]][2] (i runs from 0
        ! to num_props-1) and the real and imaginary parts of each frequency are
        ! consecutive in memory
        real(kind=realk), pointer :: pert_freqs(:)
        ! Number $k$ for the $(k, n)$ rule for each property (OpenRSP will
        ! determine the number $n$), size is the number of properties (num_props)
        integer(kind=INTK), pointer :: kn_rules(:)
        ! Restarting flag for resuming incomplete runs - currently supported values:
        ! 0 (default): Do not use any existing restarting information and do not
        ! save any new restarting information
        ! 3: Use any available restarting information and save all new restarting
        ! information
        integer(kind=INTK) :: r_flag = 0
        ! (Absolute) value threshold for printing element of result tensor
        ! Default is zero
        real(kind=realk) :: write_threshold = 0.0
    end type rspfun_input_t

    ! Input information for general residues
    type, public :: residue_input_t
        private
        ! Order of residues, that is also the length of each excitation tuple
        integer(kind=INTK) :: order_residue = 0
        ! Number of excitation tuples that will be used for residue calculations
        integer(kind=INTK) :: num_excit = 0
        ! Indices of excitations of all tuples, size is ``order_residue``
        ! :math:`\times` ``num_excit``, and arranged as
        ! ``[num_excit][order_residue]``, where ``num_excit`` is the number of
        ! excitation tuples that will be used for residue calculations; that is,
        ! there will be ``order_residue`` frequencies of perturbation labels (or
        ! sums of frequencies of perturbation labels) respectively equal to the
        ! ``order_residue`` excitation energies per tuple
        integer(kind=INTK), pointer :: idx_excit(:)
        ! Number of properties to be calculated
!FIXME: for now OpenRSP library only support 1 property in residue calculations
        integer(kind=INTK) :: num_props = 0
        ! Length of perturbation tuple for each property, size is the number of
        ! properties (num_props)
        integer(kind=INTK), pointer :: len_tuple(:)
        ! Ordered list of perturbation labels (perturbation tuple) for each
        ! property, size is sum(len_tuple), the first label of each property is
        ! the perturbation $a$
        integer(kind=QcPertInt), pointer :: pert_tuple(:)
        ! For each property and each excitation energy in the tuple, the number
        ! of perturbation labels whose sum of frequencies equals to that
        ! excitation energy, size is ``order_residue`` :math:`\times`
        ! ``num_props``, and arragned as ``[num_props][order_residue]``; a
        ! negative ``residue_num_pert[i][j]`` (``i`` runs from ``0`` to
        ! ``num_props-1``) means that the sum of frequencies of perturbation
        ! labels equals to ``-excit_energy[:][j]``
        integer(kind=INTK), pointer :: residue_num_pert(:)
        ! For each property and each excitation energy in the tuple, the indices
        ! of perturbation labels whose sum of frequencies equals to that
        ! excitation energy, size is ``sum(residue_num_pert)``, and arranged as
        ! ``[residue_num_pert]``
        integer(kind=INTK), pointer :: residue_idx_pert(:)
        ! Number of different frequency configurations for each property, size
        ! is num_props
        integer(kind=INTK), pointer :: num_freq_configs(:)
        ! Complex frequencies of each perturbation label (except for the
        ! perturbation $a$) over all frequency configurations and excitation
        ! tuples, size is
        ! 2*dot_product(len_tuple,num_freq_configs)*num_excit,
        ! and arranged as [num_excit][num_freq_configs[i]][len_tuple[i]][2] (i
        ! runs from 0 to num_props-1) and the real and imaginary parts of each
        ! frequency are consecutive in memory; notice that the (sums of)
        ! frequencies of perturbation labels specified by ``residue_idx_pert``
        ! should equal to the corresponding excitation energies for all
        ! frequency configurations and excitation tuples
        real(kind=realk), pointer :: pert_freqs(:)
        ! Number $k$ for the $(k, n)$ rule for each property (OpenRSP will
        ! determine the number $n$), size is the number of properties (num_props)
        integer(kind=INTK), pointer :: kn_rules(:)
        ! Restarting flag for resuming incomplete runs - currently supported values:
        ! 0 (default): Do not use any existing restarting information and do not
        ! save any new restarting information
        ! 3: Use any available restarting information and save all new restarting
        ! information
        integer(kind=INTK) :: r_flag = 0
        ! (Absolute) value threshold for printing element of result tensor
        ! Default is zero
        real(kind=realk) :: write_threshold = 0.0
    end type residue_input_t

    ! information read from LSDALON.INP for calculations using the OpenRSP library
    type, public :: openrsp_input_t
        private
!FIXME: not sure if the following memory management parameters should be here
! Run in memory-calibration mode (default: FALSE)?
logical :: mem_calibrate = .FALSE.
! Set maximum number of matrices allowed to be managed by OpenRSP (default: FALSE)?
logical :: use_max_mat = .FALSE.
! Maximum number of matrices allowed (default is zero):
integer(kind=INTK) :: max_mat = 0
        ! Input information for general response functions
        type(rspfun_input_t), pointer :: ls_rspfun_input
        ! Input information for general residues
        type(residue_input_t), pointer :: ls_residue_input
        ! Input information for response equation solver
        type(RSPSOLVERinputitem) ls_solver_input
        ! Settings for decomposition and OAO decomposed overlap
        type(decompItem), pointer :: ls_decomp
    end type openrsp_input_t

!FIXME: Gao: temporary solution to circumvent the missing array of pointers in
!Fortran language; in the future, type(Matrix) will be the host matrix instead
!of type(Matrixp) that means QcMatrix library will be changed in the future
    type, private :: MatrixpArray
        private
        type(Matrixp), pointer :: ptr_matp
    end type MatrixpArray

    public :: ls_openrsp_init
    public :: ls_openrsp_read
    public :: ls_openrsp_run
    public :: ls_openrsp_finalize

    private :: ls_openrsp_read_dims
    private :: ls_openrsp_read_general

    contains

    !> \brief Initializes the context of calculations using OpenRSP library
    !> \author Bin Gao
    !> \date 2015-02-20
    !> \param decomp Contains settings for decomposition and OAO decomposed overlap
    !> \return ls_openrsp_input Context of calculations using OpenRSP library
    subroutine ls_openrsp_init(ls_openrsp_input, ls_decomp)
        use response_wrapper_op_module, only: RSPSOLVERiputitem_set_default_config
        type(openrsp_input_t), intent(inout) :: ls_openrsp_input
        type(decompItem), target, intent(in) :: ls_decomp
        nullify(ls_openrsp_input%ls_rspfun_input)
        nullify(ls_openrsp_input%ls_residue_input)
        call RSPSOLVERiputitem_set_default_config(ls_openrsp_input%ls_solver_input)
        ls_openrsp_input%ls_decomp => ls_decomp
        !Set rsp_quiet to remove printing from the response solver (except when there are convergence problems)
        ls_openrsp_input%ls_solver_input%rsp_quiet = .true.
    end subroutine ls_openrsp_init

    !> \brief Reads the input file LSDALTON.INP
    !> \author Bin Gao
    !> \date 2016-10-20
    !> \param lucmd Default input unit
    !> \param lupri Default print unit
    !> \return ls_openrsp_input Context of calculations using OpenRSP library
!FIXME: LSDalton developers should be more familiar with readword and word
    !> \return readword
    !> \return word
    subroutine ls_openrsp_read(ls_openrsp_input, lucmd, lupri, readword, word)
        type(openrsp_input_t), intent(inout) :: ls_openrsp_input
!FIXME: uses (kind=4) for integers
        integer, intent(in) :: lucmd
        integer, intent(in) :: lupri
        logical, intent(inout) :: readword
        character(80), intent(inout) :: word
        ! local variables
        integer(kind=INTK) num_lines               !number of lines read
        integer(kind=INTK) len_tuple               !length of perturbation tuple of each property
        integer(kind=INTK) sum_len_tuple           !sum(len_tuple)
        integer(kind=INTK) max_len_tuple           !max(len_tuple)
        integer(kind=INTK) num_freq_configs        !number of different frequency configurations
        integer(kind=INTK) dot_product_tuple_freq  !dot_product(len_tuple,num_freq_configs)
        integer(kind=INTK) sum_residue_num_pert    !sum(residue_num_pert)
        logical order_residue_got                  !if .ORDER read in *RESIDUE
        logical idx_excit_got                      !if .EXCITATION read in *RESIDUE
        integer(kind=4) ierr
        do while (readword)
            read(lucmd,100,err=900,end=900) word
            if (word=='*END OF INPUT') then
                readword = .false.
                exit
            end if
            ! end of **OPENRSP
            if (word(1:2)=='**') then
                readword = .false.
                exit
            ! comments
            else if ((word(1:1)=='!') .or. (word(1:1)=='#')) then
                cycle
            else if (word(1:1)=='*') then
                select case (trim(word))
                ! keywords for general response functions
                case ('*RESPONSE FUNCTION')
                    if (associated(ls_openrsp_input%ls_rspfun_input)) then
                        call lsquit('ls_openrsp_read>> only one *RESPONSE FUNCTION allowed', &
                                    lupri)
                    end if
                    ! determines the number of properties to be calculated
                    allocate(ls_openrsp_input%ls_rspfun_input)
                    call ls_openrsp_read_dims(lucmd,                                      &
                                              lupri,                                      &
                                              readword,                                   &
                                              word,                                       &
                                              ls_openrsp_input%ls_rspfun_input%num_props, &
                                              sum_len_tuple,                              &
                                              max_len_tuple,                              &
                                              dot_product_tuple_freq)
                    ! no keyword provided for general response functions
                    if (ls_openrsp_input%ls_rspfun_input%num_props==0) then
                        write(lupri,200) 'ls_openrsp_read>> no keyword provided for general response functions'
                        deallocate(ls_openrsp_input%ls_rspfun_input)
                        nullify(ls_openrsp_input%ls_rspfun_input)
                    ! begins to read keywords for general response functions
                    else
                        ! allocates memory for properties
                        allocate(ls_openrsp_input%ls_rspfun_input%len_tuple(  &
                                 ls_openrsp_input%ls_rspfun_input%num_props), &
                                 stat=ierr)
                        if (ierr/=0) then
                            call lsquit('ls_openrsp_read>> failed to allocate ls_rspfun_input%len_tuple', &
                                        lupri)
                        end if
                        allocate(ls_openrsp_input%ls_rspfun_input%pert_tuple(sum_len_tuple), &
                                 stat=ierr)
                        if (ierr/=0) then
                            call lsquit('ls_openrsp_read>> failed to allocate ls_rspfun_input%pert_tuple', &
                                        lupri)
                        end if
                        allocate(ls_openrsp_input%ls_rspfun_input%num_freq_configs( &
                                 ls_openrsp_input%ls_rspfun_input%num_props),       &
                                 stat=ierr)
                        if (ierr/=0) then
                            call lsquit('ls_openrsp_read>> failed to allocate ls_rspfun_input%num_freq_configs', &
                                        lupri)
                        end if
                        allocate(ls_openrsp_input%ls_rspfun_input%pert_freqs( &
                                 2*dot_product_tuple_freq),                   &
                                 stat=ierr)
                        if (ierr/=0) then
                            call lsquit('ls_openrsp_read>> failed to allocate ls_rspfun_input%pert_freqs', &
                                        lupri)
                        end if
                        allocate(ls_openrsp_input%ls_rspfun_input%kn_rules(   &
                                 ls_openrsp_input%ls_rspfun_input%num_props), &
                                 stat=ierr)
                        if (ierr/=0) then
                            call lsquit('ls_openrsp_read>> failed to allocate ls_rspfun_input%kn_rules', &
                                        lupri)
                        end if
                        call ls_openrsp_read_general(lucmd,                                             &
                                                     lupri,                                             &
                                                     readword,                                          &
                                                     word,                                              &
                                                     ls_openrsp_input%ls_rspfun_input%num_props,        &
                                                     max_len_tuple,                                     &
                                                     ls_openrsp_input%ls_rspfun_input%len_tuple,        &
                                                     ls_openrsp_input%ls_rspfun_input%pert_tuple,       &
                                                     ls_openrsp_input%ls_rspfun_input%num_freq_configs, &
                                                     ls_openrsp_input%ls_rspfun_input%pert_freqs,       &
                                                     ls_openrsp_input%ls_rspfun_input%kn_rules,         &
                                                     ls_openrsp_input%ls_rspfun_input%r_flag,           &
                                                     ls_openrsp_input%ls_rspfun_input%write_threshold)
                    end if
                ! keywords for general residues
                case ('*RESIDUE')
                    if (associated(ls_openrsp_input%ls_residue_input)) then
                        call lsquit('ls_openrsp_read>> only one *RESIDUE allowed', &
                                    lupri)
                    end if
                    ! reads the order of residues and indices of excitations of
                    ! all tuples
                    allocate(ls_openrsp_input%ls_residue_input)
                    order_residue_got = .false.
                    idx_excit_got = .false.
                    do
                        read(lucmd,100,err=910,end=910) word
                        if (word(1:2)=='**' .or. word=='*END OF INPUT') then
                            readword = .false.
                            exit
                        else if (word(1:1)=='!' .or. word(1:1)=='#') then
                            cycle
                        else if (word(1:1)=='*') then
                            exit
                        ! probably we encounter $PROPERTY, so we backspace here
                        else if (word(1:1)=='$') then
                            backspace(lucmd)
                            exit
                        else
                            select case (trim(word))
                            case ('.ORDER')
                                read(lucmd,*,err=920,end=920) &
                                    ls_openrsp_input%ls_residue_input%order_residue
                                if (ls_openrsp_input%ls_residue_input%order_residue<1) then
                                    call lsquit('ls_openrsp_read>> invalid order of residues', &
                                                lupri)
                                end if
                                order_residue_got = .true.
                            case ('.EXCITATION')
                                if (.not. order_residue_got) then
                                    call lsquit('ls_openrsp_read>> .EXCITATION should be after .ORDER', &
                                                lupri)
                                end if
                                read(lucmd,*,err=930,end=930) &
                                    ls_openrsp_input%ls_residue_input%num_excit
                                if (ls_openrsp_input%ls_residue_input%num_excit<1) then
                                    call lsquit('ls_openrsp_read>> invalid number of excitation tuples', &
                                                lupri)
                                end if
                                allocate(ls_openrsp_input%ls_residue_input%idx_excit(      &
                                         ls_openrsp_input%ls_residue_input%num_excit*      &
                                         ls_openrsp_input%ls_residue_input%order_residue), &
                                         stat=ierr)
                                if (ierr/=0) then
                                    call lsquit('ls_openrsp_read>> failed to allocate idx_excit', &
                                                lupri)
                                end if
                                read(lucmd,*,err=940,end=940) &
                                    ls_openrsp_input%ls_residue_input%idx_excit
                                if (any(ls_openrsp_input%ls_residue_input%idx_excit<1)) then
                                    write(lupri,200) 'ls_openrsp_read>> .EXCITATION', &
                                                     ls_openrsp_input%ls_residue_input%idx_excit
                                    call lsquit('ls_openrsp_read>> illegal numbers in .EXCITATION', &
                                                lupri)
                                end if
                                idx_excit_got = .true.
                            case default
                                write(lupri,200) ' Keyword "'//trim(word)// &
                                                 '" not recognized in *RESIDUE'
                                call lsquit('ls_openrsp_read>> illegal keyword in *RESIDUE', &
                                            lupri)
                            end select
                        end if
                    end do
                    if (idx_excit_got) then
                        ! determines the number of properties to be calculated
                        call ls_openrsp_read_dims(lucmd,                                           &
                                                  lupri,                                           &
                                                  readword,                                        &
                                                  word,                                            &
                                                  ls_openrsp_input%ls_residue_input%num_props,     &
                                                  sum_len_tuple,                                   &
                                                  max_len_tuple,                                   &
                                                  dot_product_tuple_freq,                          &
                                                  ls_openrsp_input%ls_residue_input%order_residue, &
                                                  sum_residue_num_pert)
                        ! no keyword provided for general residues
                        if (ls_openrsp_input%ls_residue_input%num_props==0) then
                            write(lupri,200) 'ls_openrsp_read>> no keyword provided for general residues'
                            deallocate(ls_openrsp_input%ls_residue_input%idx_excit)
                            nullify(ls_openrsp_input%ls_residue_input%idx_excit)
                            deallocate(ls_openrsp_input%ls_residue_input)
                            nullify(ls_openrsp_input%ls_residue_input)
                        ! begins to read keywords for general residues
                        else
                            ! allocates memory for properties
                            allocate(ls_openrsp_input%ls_residue_input%len_tuple(  &
                                     ls_openrsp_input%ls_residue_input%num_props), &
                                     stat=ierr)
                            if (ierr/=0) then
                                call lsquit('ls_openrsp_read>> failed to allocate ls_residue_input%len_tuple', &
                                            lupri)
                            end if
                            allocate(ls_openrsp_input%ls_residue_input%pert_tuple(sum_len_tuple), &
                                     stat=ierr)
                            if (ierr/=0) then
                                call lsquit('ls_openrsp_read>> failed to allocate ls_residue_input%pert_tuple', &
                                            lupri)
                            end if
                            allocate(ls_openrsp_input%ls_residue_input%residue_num_pert( &
                                     ls_openrsp_input%ls_residue_input%order_residue*    &
                                     ls_openrsp_input%ls_residue_input%num_props),       &
                                     stat=ierr)
                            if (ierr/=0) then
                                call lsquit('ls_openrsp_read>> failed to allocate ls_residue_input%residue_num_pert', &
                                            lupri)
                            end if
                            allocate(ls_openrsp_input%ls_residue_input%residue_idx_pert( &
                                     sum_residue_num_pert),                              &
                                     stat=ierr)
                            if (ierr/=0) then
                                call lsquit('ls_openrsp_read>> failed to allocate ls_residue_input%residue_idx_pert', &
                                            lupri)
                            end if
                            allocate(ls_openrsp_input%ls_residue_input%num_freq_configs( &
                                     ls_openrsp_input%ls_residue_input%num_props),       &
                                     stat=ierr)
                            if (ierr/=0) then
                                call lsquit('ls_openrsp_read>> failed to allocate ls_residue_input%num_freq_configs', &
                                            lupri)
                            end if
                            allocate(ls_openrsp_input%ls_residue_input%pert_freqs( &
                                     2*dot_product_tuple_freq*                     &
                                     ls_openrsp_input%ls_residue_input%num_excit), &
                                     stat=ierr)
                            if (ierr/=0) then
                                call lsquit('ls_openrsp_read>> failed to allocate ls_residue_input%pert_freqs', &
                                            lupri)
                            end if
                            allocate(ls_openrsp_input%ls_residue_input%kn_rules(   &
                                     ls_openrsp_input%ls_residue_input%num_props), &
                                     stat=ierr)
                            if (ierr/=0) then
                                call lsquit('ls_openrsp_read>> failed to allocate ls_residue_input%kn_rules', &
                                            lupri)
                            end if
                            call ls_openrsp_read_general(lucmd,                                              &
                                                         lupri,                                              &
                                                         readword,                                           &
                                                         word,                                               &
                                                         ls_openrsp_input%ls_residue_input%num_props,        &
                                                         max_len_tuple,                                      &
                                                         ls_openrsp_input%ls_residue_input%len_tuple,        &
                                                         ls_openrsp_input%ls_residue_input%pert_tuple,       &
                                                         ls_openrsp_input%ls_residue_input%num_freq_configs, &
                                                         ls_openrsp_input%ls_residue_input%pert_freqs,       &
                                                         ls_openrsp_input%ls_residue_input%kn_rules,         &
                                                         ls_openrsp_input%ls_residue_input%r_flag,           &
                                                         ls_openrsp_input%ls_residue_input%write_threshold,  &
                                                         ls_openrsp_input%ls_residue_input%residue_num_pert, &
                                                         ls_openrsp_input%ls_residue_input%residue_idx_pert, &
                                                         ls_openrsp_input%ls_residue_input%order_residue,    &
                                                         ls_openrsp_input%ls_residue_input%num_excit)
                           if (ls_openrsp_input%ls_residue_input%num_props > 1) then
                                call lsquit('Only one $PROPERTY section currently supported with OpenRSP residues', &
                                            lupri)
                           end if
                           if (ls_openrsp_input%ls_residue_input%order_residue > 1) then
                                call lsquit('Only single (.ORDER = 1) residues currently supported with OpenRSP', &
                                            lupri)
                           end if 
                        end if
                    else
                        write(lupri,200) 'ls_openrsp_read>> .EXCITATION not read in *RESIDUE'
                        deallocate(ls_openrsp_input%ls_residue_input)
                        nullify(ls_openrsp_input%ls_residue_input)
                    end if
                ! Input for response equation solver, simply modified from the
                ! subroutine config_rsp_input() in lsdaltonsrc/configuration.F90
                case ('*SOLVER')
                    do
                        read(lucmd,'(A40)') word
                        if(word(1:1) == '!' .or. word(1:1) == '#') cycle
                        if(word(1:1) == '*') then ! New property or *END OF INPUT
                            backspace(lucmd)
                            exit
                        end if
                        select case(word)
                        case('.COMPLEX')
                            ls_openrsp_input%ls_solver_input%rsp_complex = .true.
                            read(lucmd,*) ls_openrsp_input%ls_solver_input%rsp_gamma
                        case('.CONVTHR')
                            read(lucmd,*) ls_openrsp_input%ls_solver_input%rsp_thresh
                        case('.SYM_SOLVER')
                            ls_openrsp_input%ls_solver_input%rsp_stdnew = .true.
                            ls_openrsp_input%ls_solver_input%rsp_cmplxnew = .true.
                            ls_openrsp_input%ls_solver_input%rsp_cpp = .false.
                        case('.PAIR_SOLVER')
                            ls_openrsp_input%ls_solver_input%rsp_cmplxnew = .false.
                            ls_openrsp_input%ls_solver_input%rsp_cpp = .false.
                        case('.MAXIT')
                            read(lucmd,*) ls_openrsp_input%ls_solver_input%rsp_maxit
                            ls_openrsp_input%ls_solver_input%rsp_maxred &
                                = 2*ls_openrsp_input%ls_solver_input%rsp_maxit
                        case('.MAXRED')
                            read(lucmd,*) ls_openrsp_input%ls_solver_input%rsp_maxred
                        case('.CONVDYN')
                            read(lucmd,*) ls_openrsp_input%ls_solver_input%rsp_convdyn_type
                            ls_openrsp_input%ls_solver_input%rsp_convdyn =.true.
                            select case(ls_openrsp_input%ls_solver_input%rsp_convdyn_type)
                            case('VTIGH')
                                ls_openrsp_input%ls_solver_input%rsp_conv_factor = 1.0E-4_realk
                            case('TIGHT')
                                ls_openrsp_input%ls_solver_input%rsp_conv_factor = 1.0E-3_realk
                            case('STAND')
                                ls_openrsp_input%ls_solver_input%rsp_conv_factor = 1.0E-2_realk
                            case('SLOPP')
                                ls_openrsp_input%ls_solver_input%rsp_conv_factor = 1.0E-1_realk
                            case default
                                write(lupri,200) ' Keyword "'// &
                                                 ls_openrsp_input%ls_solver_input%rsp_convdyn_type// &
                                                 '" not recognized with .CONVDYN'
                                write(lupri,200) ' Options are TIGHT, STANDARD, and SLOPPY.'
                                call lsquit('ls_openrsp_read>> Illegal keyword with .CONVDYN', lupri)
                            end select
                        case('.PRINT')
                            ls_openrsp_input%ls_solver_input%rsp_quiet = .false.
                        case('.AOPREC')
                            ls_openrsp_input%ls_solver_input%rsp_mo_precond = .false.
                        case('.AOSTART')
                            ls_openrsp_input%ls_solver_input%rsp_mostart = .false.
                        case('.NOPREC')
                            ls_openrsp_input%ls_solver_input%rsp_no_precond = .true.
                        case('.EXCVECLINEQ')
                            !use excitation vectors as additional initial guess for lineq
                            ls_openrsp_input%ls_solver_input%UseExcitationVecs = .true.
                        case('.SVD')
                            !use SVD decomposition on the Residual in order to improve conv.
                            ls_openrsp_input%ls_solver_input%doSVD = .true.
                            !This is not fully tested more test on bigger systems required.
                        case('.RESTEXC')
                            read (lucmd,*) ls_openrsp_input%ls_solver_input%rsp_restart_nexci
                            ls_openrsp_input%ls_solver_input%rsp_restart_exci = .true.
                        case ('.NSTART')
                            read(lucmd,*) ls_openrsp_input%ls_solver_input%rsp_no_of_startvectors
                            ls_openrsp_input%ls_solver_input%rsp_startvectors = .true.
                            ls_openrsp_input%ls_decomp%cfg_startvectors = .true.
                            ls_openrsp_input%ls_decomp%cfg_no_of_startvectors &
                                = ls_openrsp_input%ls_solver_input%rsp_no_of_startvectors
                        case('.DTHR')
                            !threshold for when excited states is considered degenerate
                            read(lucmd,*) ls_openrsp_input%ls_solver_input%degenerateTHR
                        case default
                            write (lupri,200) ' Keyword "'//trim(word)// &
                                              '" not recognized in *SOLVER.'
                            call lsquit('ls_openrsp_read>> Illegal keyword in *SOLVER.', lupri)
                        end select
                    end do
                case default
                    write(lupri,200) ' Keyword "'//trim(word)// &
                                     '" not recognized in **OPENRSP.'
                    call lsquit('ls_openrsp_read>> illegal keyword in **OPENRSP.', &
                                lupri)
                end select
            end if
        end do
        return
900     readword = .false.
        return
910     call lsquit('ls_openrsp_read>> failed to read information of *RESIDUE', &
                    lupri)
920     call lsquit('ls_openrsp_read>> failed to read order of residue', &
                    lupri)
930     call lsquit('ls_openrsp_read>> failed to read number of excitation tuples', &
                    lupri)
940     call lsquit('ls_openrsp_read>> failed to read indices of excitations of all tuples', &
                    lupri)
100     format(A)
200     format(A,60I6)
    end subroutine ls_openrsp_read

    !> \brief Reads the input file LSDALTON.INP, and gets dimension information of
    !>        general response functions or residues
    !> \author Bin Gao
    !> \date 2016-10-20
    !> \param lucmd Default input unit
    !> \param lupri Default print unit
    !> \param order_residue Order of residues
!FIXME: LSDalton developers should be more familiar with readword and word
    !> \return readword
    !> \return word
    !> \return num_props Number of properties to be calculated
    !> \return sum_len_tuple Sum of lengths of perturbation tuples
    !> \return max_len_tuple Maximum length of perturbation tuples
    !> \return dot_product_tuple_freq Dot product of lengths of perturbation tuples
    !>                                and numbers of frequency configurations
    !> \return sum_residue_num_pert Sum of numbers of perturbations involved
    !>                              in residue calculations
    subroutine ls_openrsp_read_dims(lucmd,                  &
                                    lupri,                  &
                                    readword,               &
                                    word,                   &
                                    num_props,              &
                                    sum_len_tuple,          &
                                    max_len_tuple,          &
                                    dot_product_tuple_freq, &
                                    order_residue,          &
                                    sum_residue_num_pert)
!FIXME: uses (kind=4) for integers
        integer, intent(in) :: lucmd
        integer, intent(in) :: lupri
        logical, intent(inout) :: readword
        character(80), intent(inout) :: word
        integer(kind=INTK), intent(out) :: num_props
        integer(kind=INTK), intent(out) :: sum_len_tuple
        integer(kind=INTK), intent(out) :: max_len_tuple
        integer(kind=INTK), intent(out) :: dot_product_tuple_freq
        integer(kind=INTK), optional, intent(in) :: order_residue
        integer(kind=INTK), optional, intent(out) :: sum_residue_num_pert
        ! local variables
        integer(kind=INTK) num_lines         !number of lines read
        integer(kind=INTK) len_tuple         !length of perturbation tuple of each property
        integer(kind=INTK) num_freq_configs  !number of different frequency configurations
        integer(kind=INTK) residue_num_pert  !for each property and each
                                             !excitation energy in the tuple,
                                             !the number of perturbation labels
                                             !whose sum of frequencies equals to
                                             !that excitation energy
        logical perturbation_got             !if .PERTURBATION read
        logical frequency_got                !if .FREQUENCY read
        logical kn_rule_got                  !if .KN-RULE read
        logical residue_got                  !if .residue_got read
        integer(kind=INTK) iorder            !incremental recorder over order of residue
        character(18) job_name               !name of the job
        if (present(sum_residue_num_pert)) then
            if (present(order_residue)) then
                job_name = '*RESIDUE'
            else
                call lsquit('ls_openrsp_read_dims>> LSDALTON developers forgot to give the order of residue', &
                            lupri)
            end if
        else
            job_name = '*RESPONSE FUNCTION'
        end if
        num_props = 0
        num_lines = 0
        sum_len_tuple = 0
        max_len_tuple = 0
        dot_product_tuple_freq = 0
        if (present(sum_residue_num_pert)) sum_residue_num_pert = 0
        do
            num_lines = num_lines+1
            read(lucmd,100,err=910,end=910) word
            if (word(1:2)=='**' .or. word=='*END OF INPUT') then
                ! it is important to set readword as .false. here in case that
                ! users do not provide any keyword in the secton of *RESPONSE
                ! FUNCTION and the code can exit
                readword = .false.
                exit
            else if (word(1:1)=='!' .or. word(1:1)=='#') then
                cycle
            else if (word(1:1)=='*') then
                exit
            ! we choose the following rule that every keyword $PROPERTY leads
            ! the information of a new property
            else if (trim(word)=='$PROPERTY') then
                ! reads information of the new property
                perturbation_got = .false.
                frequency_got = .false.
                num_freq_configs = 1  !default is a static property
                kn_rule_got = .false.
                if (present(sum_residue_num_pert)) residue_got = .false.
                do
                    num_lines = num_lines+1
                    read(lucmd,100,err=910,end=910) word
                    ! encounters the end of *RESPONSE FUNCTION, or the beginning
                    ! of another property
                    if (word(1:2)=='**' .or. &
                        word=='*END OF INPUT' .or. &
                        word(1:1)=='*' .or. &
                        trim(word)=='$PROPERTY') then
                        backspace(lucmd)
                        num_lines = num_lines-1
                        exit
                    else
                        select case (trim(word))
                        case ('.PERTURBATION')
                            if (perturbation_got) then
                                write(lupri,200) 'Line after '//trim(job_name), &
                                                 num_lines
                                call lsquit('ls_openrsp_read_dims>> only one .PERTURBATION allowed', &
                                            lupri)
                            end if
                            ! updates the sum of the length of perturbation
                            ! tuple
                            num_lines = num_lines+1
                            read(lucmd,*,err=901,end=901) len_tuple
                            if (len_tuple<1) then
                                write(lupri,200) 'Line after '//trim(job_name), &
                                                 num_lines
                                call lsquit('ls_openrsp_read_dims>> invalid length of perturbation tuple', &
                                            lupri)
                            end if
                            sum_len_tuple = sum_len_tuple+len_tuple
                            if (max_len_tuple<len_tuple) then
                                max_len_tuple = len_tuple
                            end if
                            perturbation_got = .true.
                        case ('.FREQUENCY')
                            if (frequency_got) then
                                write(lupri,200) 'Line after '//trim(job_name), &
                                                 num_lines
                                call lsquit('ls_openrsp_read_dims>> only one .FREQUENCY allowed', &
                                            lupri)
                            end if
                            if (.not. perturbation_got) then
                                write(lupri,200) 'Line after '//trim(job_name), &
                                                 num_lines
                                call lsquit('ls_openrsp_read_dims>> .FREQUENCY should be after .PERTURBATION', &
                                            lupri)
                            end if
                            ! updates the sum of the number of different
                            ! frequency configurations for each property
                            num_lines = num_lines+1
                            read(lucmd,*,err=902,end=902) num_freq_configs
                            if (num_freq_configs<1) then
                                write(lupri,200) 'Line after '//trim(job_name), &
                                                 num_lines
                                call lsquit('ls_openrsp_read_dims>> invalid number of frequency configurations', &
                                            lupri)
                            end if
                            frequency_got = .true.
                        case ('.KN-RULE')
                            if (kn_rule_got) then
                                write(lupri,200) 'Line after '//trim(job_name), &
                                                 num_lines
                                call lsquit('ls_openrsp_read_dims>> only one .KN-RULE allowed', &
                                            lupri)
                            end if
                            if (.not. perturbation_got) then
                                write(lupri,200) 'Line after '//trim(job_name), &
                                                 num_lines
                                call lsquit('ls_openrsp_read_dims>> .KN-RULE should be after .PERTURBATION', &
                                            lupri)
                            end if
                            kn_rule_got = .true.
                        case ('.RESIDUE')
                            if (present(sum_residue_num_pert)) then
                                do iorder = 1, order_residue
                                    num_lines = num_lines+1
                                    read(lucmd,*,err=903,end=903) residue_num_pert
                                    if (abs(residue_num_pert)==0) then
                                        write(lupri,200) 'Line after '//trim(job_name), &
                                                         num_lines
                                        call lsquit('ls_openrsp_read_dims>> invalid number of perturbation labels for residues', &
                                                    lupri)
                                    end if
                                    sum_residue_num_pert = sum_residue_num_pert &
                                                         + abs(residue_num_pert)
                                    num_lines = num_lines+1
                                    read(lucmd,100,err=903,end=903) word
                                end do
                            else
                                write(lupri,200) 'Line after *RESPONSE FUNCTION', &
                                                 num_lines
                                call lsquit('ls_openrsp_read_dims>> .RESIDUE not allowed in *RESPONSE FUNCTION', &
                                            lupri)
                            end if
                            residue_got = .true.
                        end select
                    end if
                end do
                ! the new property added only after the perturbation tuple is
                ! read
                if (perturbation_got) then
                    dot_product_tuple_freq = dot_product_tuple_freq &
                                           + len_tuple*num_freq_configs
                    num_props = num_props+1
                else
                    write(lupri,200) 'Line after '//trim(job_name), &
                                     num_lines
                    call lsquit('ls_openrsp_read_dims>> not found .PERTURBATION in $PROPERTY', &
                                lupri)
                end if
                ! we also need information in .RESIDUE for residues
                if (present(sum_residue_num_pert) .and. .not.residue_got) then
                    write(lupri,200) 'Line after *RESIDUE', num_lines
                    call lsquit('ls_openrsp_read_dims>> not found .RESIDUE in $PROPERTY', &
                                lupri)
                end if
            end if
        end do
        ! backs to the beginning of input as regarding the general response
        ! functions or residues
910     if (num_props>0) then
            do while (num_lines>0)
                num_lines = num_lines-1
                backspace(lucmd)
            end do
        end if
        return
901     write(lupri,200) 'Line after '//trim(job_name), num_lines
        call lsquit('ls_openrsp_read_dims>> failed to read length of perturbation tuple', &
                    lupri)
902     write(lupri,200) 'Line after '//trim(job_name), num_lines
        call lsquit('ls_openrsp_read_dims>> failed to read number of different frequency configurations', &
                    lupri)
903     write(lupri,200) 'Line after *RESIDUE', num_lines
        call lsquit('ls_openrsp_read_dims>> failed to read information in .RESIDUE', &
                    lupri)
100     format(A)
200     format(A,3I6)
    end subroutine ls_openrsp_read_dims

    !> \brief Reads the input file LSDALTON.INP, and gets information of general
    !>        response functions or residues
    !> \author Bin Gao
    !> \date 2016-10-20
    !> \param lucmd Default input unit
    !> \param lupri Default print unit
    !> \param num_props Number of properties to be calculated
    !> \param max_len_tuple Maximum length of perturbation tuples
    !> \param order_residue Order of residues
    !> \param num_excit Number of excitation tuples that will be used for
    !>                  residue calculations
!FIXME: LSDalton developers should be more familiar with readword and word
    !> \return readword
    !> \return word
    !> \return len_tuple Length of perturbation tuple for each property
    !> \return pert_tuple Ordered list of perturbation labels (perturbation
    !>                    tuple) for each property
    !> \return num_freq_configs Number of different frequency configurations
    !>                          for each property
    !> \return pert_freqs Complex frequencies of each perturbation label over
    !>                    all frequency configurations
    !> \return kn_rules Number $k$ for the $(k, n)$ rule for each property
    !> \return residue_num_pert For each property and each excitation energy
    !>                          in the tuple, the number of perturbation labels
    !>                          whose sum of frequencies equals to that excitation
    !>                          energy
    !> \return residue_idx_pert For each property and each excitation energy in
    !>                          the tuple, the indices of perturbation labels
    !>                          whose sum of frequencies equals to that excitation
    !>                          energy
    subroutine ls_openrsp_read_general(lucmd,            &
                                       lupri,            &
                                       readword,         &
                                       word,             &
                                       num_props,        &
                                       max_len_tuple,    &
                                       len_tuple,        &
                                       pert_tuple,       &
                                       num_freq_configs, &
                                       pert_freqs,       &
                                       kn_rules,         &
                                       r_flag,           &
                                       write_thres,      &
                                       residue_num_pert, &
                                       residue_idx_pert, &
                                       order_residue,    &
                                       num_excit)

!FIXME: uses (kind=4) for integers
        integer, intent(in) :: lucmd
        integer, intent(in) :: lupri
        logical, intent(inout) :: readword
        integer(kind=INTK), intent(inout) :: r_flag
        real(kind=realk), intent(inout) :: write_thres
        character(80), intent(inout) :: word
        integer(kind=INTK), intent(in) :: num_props
        integer(kind=INTK), intent(in) :: max_len_tuple
        integer(kind=INTK), intent(inout) :: len_tuple(:)
        integer(kind=QcPertInt), intent(inout) :: pert_tuple(:)
        integer(kind=INTK), intent(inout) :: num_freq_configs(:)
        real(kind=realk), intent(inout) :: pert_freqs(:)
        integer(kind=INTK), intent(inout) :: kn_rules(:)
        integer(kind=INTK), optional, intent(inout) :: residue_num_pert(:)
        integer(kind=INTK), optional, intent(inout) :: residue_idx_pert(:)
        integer(kind=INTK), optional, intent(in) :: order_residue
        integer(kind=INTK), optional, intent(in) :: num_excit
        ! local variables
        logical, allocatable :: static_pert(:)  !static perturbation or not
        logical pert_got                       !if number of perts. read for the present property
        logical frequency_got                   !if .FREQUENCY read
        logical kn_rule_got                     !if .KN-RULE read
        logical first_non_static_got            !first possibly non-static perturbation determined
        logical is_this_residue                 !Flag: Is this input for a residue calculation?
        integer(kind=INTK) loc_num_excit        !number of excitation tuples
        integer(kind=INTK) iorder               !incremental recorder over order of residue
        integer(kind=INTK) iprop
        integer(kind=INTK) ipert, jpert
        integer(kind=INTK) ifreq, jfreq, afreq
        integer(kind=INTK) iexcit
        integer(kind=INTK) ires, jres, kres, first_non_static, irfreq
        integer(kind=4) ierr
        real(kind=realk) :: freq_sum_this_cfg ! To hold perturbation frequency sums
        
        character(18) job_name                  !name of the job
        
        is_this_residue = .FALSE.
        
        if (present(residue_num_pert) .and. present(residue_idx_pert)) then
            if (present(order_residue) .and. present(num_excit)) then
                if (num_excit > 1) then
                    call lsquit('Only one excitation tuple currently supported with OpenRSP residues', &
                    lupri)
                end if 
                loc_num_excit = num_excit
                ires = 0
                jres = 1
                job_name = '*RESIDUE'
                is_this_residue = .TRUE.
            else
                call lsquit('ls_openrsp_read_general>> LSDALTON developers forgot to give the order of residue', &
                            lupri)
            end if
        else
            loc_num_excit = 1
            job_name = '*RESPONSE FUNCTION'
        end if
        ! static perturbation or not
        allocate(static_pert(max_len_tuple), stat=ierr)
        if (ierr/=0) then
            call lsquit('ls_openrsp_read_general>> failed to allocate static_pert', &
                        lupri)
        end if
        ! reads each property
        iprop = 0
        ipert = 0
        
        ! Set frequency array counter to initial value
        ifreq = 1

        do while (iprop<num_props)
            read(lucmd,100,err=900,end=900) word
            if (word(1:2)=='**' .or. word=='*END OF INPUT') then
                readword = .false.
                exit
            else if (word(1:1)=='!' .or. word(1:1)=='#') then
                cycle
            else if (word(1:1)=='*') then
                exit
            else if (trim(word)=='$RESTART_FLAG') then
                read(lucmd,*,err=908,end=908) r_flag
            else if (trim(word)=='$WRITE_THRES') then
                read(lucmd,*,err=909,end=909) write_thres
            else if (trim(word)=='$PROPERTY') then

                iprop = iprop+1
                ! reads information of a property
                pert_got = .false.
                frequency_got = .false.
                kn_rule_got = .false.
                do
                    read(lucmd,100,err=910,end=910) word
                    ! encounters the end of *RESPONSE FUNCTION or *RESIDUE, or
                    ! the beginning of another property
                    if (word(1:2)=='**' .or. &
                        word=='*END OF INPUT' .or. &
                        word(1:1)=='*' .or. &
                        trim(word)=='$PROPERTY') then
                        backspace(lucmd)
                        exit
                    else if (word(1:1)=='!' .or. word(1:1)=='#') then
                        cycle
                    else
                        select case (trim(word))
                        case ('.PERTURBATION')
                            read(lucmd,*,err=901,end=901) len_tuple(iprop)
                                                        
                            do jpert = 1, len_tuple(iprop)
                                read(lucmd,100,err=903,end=903) word
                                ipert = ipert+1
                                call ls_openrsp_get_pert_label(word, &
                                                               pert_tuple(ipert), &
                                                               lupri)
                                static_pert(jpert) = &
                                    OPENRSP_PERT_STATIC(pert_tuple(ipert))
                            end do
                            
                            pert_got = .true.
                            
                        case ('.FREQUENCY')
                        
                            ! Information about perturbing operators must be read before
                            ! information about perturbation frequencies
                            if (.NOT.(pert_got)) then
                               call lsquit(&
      'ls_openrsp_read_general>> .FREQUENCY section must be preceded by .PERTURBATION section', &
                               lupri)
                            end if
                            
                            
                            
                            ! Read number of frequency configurations for the current property
                            read(lucmd,*,err=902,end=902) num_freq_configs(iprop)
                            
                            if (is_this_residue) then
                               if (num_freq_configs(iprop) > 1) then
                                  call lsquit('Only one freq. config. supported with OpenRSP residues', &
                    lupri)                             
                               end if
                            end if
                            
                            ! Loop over number of excited states and number of frequency configs.
                            do iexcit = 1, loc_num_excit
                                do jfreq = 1, num_freq_configs(iprop)
                                
                                   ! Initalize accumulator for frequency sum
                                   freq_sum_this_cfg = 0.0
                                
                                   ! Initialize logical for encountering first non-static pert.
                                   first_non_static_got = .FALSE.
                                
                                   ! Loop over perturbations
                                   do jpert = 1, len_tuple(iprop)
                                   
                                      ! If the perturbation may only be static
                                      if (static_pert(jpert)) then
                                   
                                         ! Set (real part of) frequency to zero
                                         pert_freqs(ifreq) = 0.0
                                      
                                      ! Otherwise, the perturbation may be non-static
                                      else
                                      
                                         ! If first non-static not encountered yet, it is this
                                         if (.NOT.(first_non_static_got)) then
                                         
                                            first_non_static_got = .TRUE.
                                            ! Mark where real part of freq. for this pert
                                            ! should be recorded for later as negative sum of
                                            ! all other frequencies of perturbations in tuple
                                            first_non_static = ifreq
                                         
                                         ! Otherwise, read (real part of) frequency value
                                         else
                                         
                                            read(lucmd,*,err=904,end=904) pert_freqs(ifreq)
                                            
                                            ! Add to accumulated frequency sum
                                            freq_sum_this_cfg = freq_sum_this_cfg + pert_freqs(ifreq)
                                         
                                         end if
                                     
                                      end if 
                                      
                                      ! Set imaginary part of frequency to zero
                                      pert_freqs(ifreq + 1) = 0.0
                                      
                                      ! Increment array counter by two
                                      ! (one for each of real/imag. part)
                                      ifreq = ifreq + 2
                                      
                                   end do
                                   
                                   ! Finally, if any perturbation in tuple may be non-static
                                   if (first_non_static_got) then
                                   
                                      ! Set (real part of) frequency of the first such perturbation as the
                                      ! negative sum of all other frequencies of pertubations
                                      ! in tuple
                                      pert_freqs(first_non_static) = -1.0 * freq_sum_this_cfg
                                      ! Set imaginary part as zero
                                      pert_freqs(first_non_static + 1) = 0.0
                                   
                                   end if
                                   
                                   
                                   
                                end do   
                            end do
                                 
                            frequency_got = .true.

                        case ('.KN-RULE')
                            read(lucmd,*,err=905,end=905) kn_rules(iprop)
                            if (kn_rules(iprop)<0 .or. &
                                kn_rules(iprop)>(len_tuple(iprop)-mod(len_tuple(iprop),2))/2) then
                                write(lupri,200) 'ls_openrsp_read_general>> ', &
                                                 kn_rules(iprop)
                                call lsquit('ls_openrsp_read_general>> invalid k of (k,n) rule', &
                                            lupri)
                            end if
                            kn_rule_got = .true.
                        case ('.RESIDUE')
                            if (present(residue_num_pert) .and. &
                                present(residue_idx_pert)) then
                                do iorder = 1, order_residue
                                    ires = ires+1
                                    read(lucmd,*,err=906,end=906) residue_num_pert(ires)
                                    if (residue_num_pert(ires) > 1) then
                                       call lsquit('ls_openrsp_read_general>> > 1 residue pert. not yet supported ', &
                                            lupri)
                                    end if
                                    kres = jres+abs(residue_num_pert(ires))-1
                                    read(lucmd,*,err=907,end=907) residue_idx_pert(jres:kres)
                                    do irfreq = jres, kres
                                       if (residue_idx_pert(irfreq) <= 0) then
                        call lsquit('ls_openrsp_read_general>> Residue pert. labels must currently be > 0', &
                                            lupri)
                                       end if
                                    end do
                                    
                                    jres = kres+1
                                end do
                            else
                                call lsquit('ls_openrsp_read_general>> .RESIDUE not allowed in *RESPONSE FUNCTION', &
                                            lupri)
                            end if
                        case default
                            write(lupri,200) ' Keyword "'//trim(word)// &
                                             '" not recognized in $PROPERTY'
                            call lsquit('ls_openrsp_read_general>> illegal keyword in $PROPERTY', &
                                        lupri)
                        end select
                    end if
                end do
                ! When users do not specify any frequency section, then set all
                ! frequencies to zero as default
910             if (.not. frequency_got) then
                    num_freq_configs(iprop) = 1
                    do jpert = 1, len_tuple(iprop)
                        pert_freqs(ifreq) = 0.0
                        pert_freqs(ifreq+1) = 0.0
                        ifreq = ifreq+2
                    end do
                end if
                ! When users do not specify any (k,n) rule, then set k = 0
                ! (which is equivalent to using the (n + 1) rule)
                if (.not. kn_rule_got) then
                    !FIXME: Improved automatic rule choices may later be provided
                    ! by an OpenRSP routine
                    kn_rules(iprop) = 0
                end if
            end if
        end do
        return
900     readword = .false.
        return
901     write(lupri,200) '(Prop.) of '//trim(job_name), iprop
        call lsquit('ls_openrsp_read_general>> failed to read length of perturbation tuple', &
                    lupri)
902     write(lupri,200) '(Prop.) of '//trim(job_name), iprop
        call lsquit('ls_openrsp_read_general>> failed to read number of different frequency configurations', &
                    lupri)
903     write(lupri,200) '(Prop.,Pert.) of '//trim(job_name), iprop, jpert
        call lsquit('ls_openrsp_read_general>> failed to read perturbation label', &
                    lupri)
904     write(lupri,200) '(Prop.,Freq.,Pert.) of '//trim(job_name), iprop, jfreq, jpert
        call lsquit('ls_openrsp_read_general>> failed to read frequency', &
                    lupri)
905     write(lupri,200) '(Prop.) of '//trim(job_name), iprop
        call lsquit('ls_openrsp_read_general>> failed to read (k,n) rule', &
                    lupri)
906     write(lupri,200) '(Prop.,Pert.,Order) of '//trim(job_name), iprop, jpert, iorder
        call lsquit('ls_openrsp_read_general>> failed to read residue_num_pert', &
                    lupri)
907     write(lupri,200) '(Prop.,Pert.,Order) of '//trim(job_name), iprop, jpert, iorder
        call lsquit('ls_openrsp_read_general>> failed to read residue_idx_pert', &
                    lupri)
908     write(lupri,200) 'Job name '//trim(job_name)
        call lsquit('ls_openrsp_read_general>> failed to read restart setup flag', &
                    lupri)
909     write(lupri,200) 'Job name '//trim(job_name)
        call lsquit('ls_openrsp_read_general>> failed to read result tensor element write threshold', &
                    lupri)
100     format(A)
200     format(A,3I6)
    end subroutine ls_openrsp_read_general

    !> \brief Performs the calculations using OpenRSP library
    !> \author Bin Gao
    !> \date 2016-10-20
    !> \param nbast Number of basis sets
    !> \param lupri Default print unit
    !> \param luerr Default error print unit
!FIXME: LSDalton developers should know what mol_info exactly is
    !> \param mol_info
    !> \param ls_setting Integral evalualtion settings
    !> \param ls_openrsp_input Context of calculations using OpenRSP library
    !> \param F Fock matrix
    !> \param D Density matrix
    !> \param S Overlap matrix
    subroutine ls_openrsp_run(nbast,            &
                              lupri,            &
                              luerr,            &
                              mol_info,         &
                              ls_setting,       &
                              ls_openrsp_input, &
! TODO add logical to frame wrapper that can be used here instead of passing logical
                              doFraME,          &
                              F,                &
                              D,                &
                              S)
        use, intrinsic :: iso_c_binding
        use molecule_typetype, only: MOLECULEINFO
        use molecule_type, only: molecule_get_num_atoms
        use TYPEDEFTYPE, only: LSSETTING
        use response_wrapper_type_module, only: RSPSOLVERinputitem
        use matrix_operations, only: mat_init, &
                                     mat_free
        use matrixp_operations, only: Matrixp_SetMat,    &
                                      Matrixp_Create,    &
                                      Matrixp_Duplicate, &
                                      Matrixp_Scale,     &
                                      Matrixp_Destroy,   &
                                      Matrixp_Nullify
        ! reads excited states for residues
        use excitation_IO, only: read_excitation_energies_and_vectors
        use ls_openrsp_callback, only: openrsp_solver_cfg_t,         &
                                       openrsp_nucham_cfg_t,         &
                                       openrsp_integral_cfg_t,       &
                                       ls_openrsp_init_cfg,          &
                                       ls_openrsp_free_cfg,          &
                                       OPENRSP_NUCHAM_NUM_PERT,      &
                                       OPENRSP_NUCHAM_PERT_LABELS,   &
                                       OPENRSP_NUCHAM_PERT_ORDERS,   &
                                       ls_openrsp_get_nuc_contrib,   &
                                       OPENRSP_OVERLAP_NUM_PERT,     &
                                       OPENRSP_OVERLAP_PERT_LABELS,  &
                                       OPENRSP_OVERLAP_PERT_ORDERS,  &
                                       ls_openrsp_overlap_mat,       &
                                       ls_openrsp_overlap_exp,       &
                                       OPENRSP_ONEOPER_NUM_PERT,     &
                                       OPENRSP_ONEOPER_PERT_LABELS,  &
                                       OPENRSP_ONEOPER_PERT_ORDERS,  &
                                       ls_openrsp_one_oper_mat,      &
                                       ls_openrsp_one_oper_exp,      &
                                       OPENRSP_TWOOPER_NUM_PERT,     &
                                       OPENRSP_TWOOPER_PERT_LABELS,  &
                                       OPENRSP_TWOOPER_PERT_ORDERS,  &
                                       ls_openrsp_two_oper_mat,      &
                                       ls_openrsp_two_oper_exp,      &
                                       OPENRSP_XCFUN_NUM_PERT,       &
                                       OPENRSP_XCFUN_PERT_LABELS,    &
                                       OPENRSP_XCFUN_PERT_ORDERS,    &
                                       ls_openrsp_xc_mat,            &
                                       ls_openrsp_xc_exp,            &
                                       ls_openrsp_linear_rsp_solver
#ifdef ENABLE_FRAME
        ! Karen
        use ls_openrsp_frame_callback, only: ls_openrsp_frame_zero_exp, &
                                             ls_openrsp_frame_one_mat,  &
                                             ls_openrsp_frame_one_exp,  &
                                             ls_openrsp_frame_two_mat,  &
                                             ls_openrsp_frame_two_exp
#endif

        integer, intent(in) :: nbast
        integer, intent(in) :: lupri
        integer, intent(in) :: luerr
        type(MOLECULEINFO), intent(in) :: mol_info
        type(LSSETTING), target, intent(in) :: ls_setting
        type(openrsp_input_t), intent(in) :: ls_openrsp_input
        logical, intent(in) :: doFraME
        type(Matrix), target, intent(in) :: F
        type(Matrix), target, intent(in) :: D
        type(Matrix), target, intent(in) :: S
        ! number of atoms
        integer num_atoms
        ! configuration for linear response equation/response eigenvalue solvers
        type(openrsp_solver_cfg_t), pointer :: ls_rsp_solver_cfg
        ! configuration for nuclear Hamiltonian
        type(openrsp_nucham_cfg_t), pointer :: ls_nucham_cfg
        ! configuration for integrals
        type(openrsp_integral_cfg_t), pointer :: ls_integral_cfg
        ! context of response theory calculations
        type(OpenRSP) open_rsp
        ! number of components of perturbations up to their maximal orders
        integer(kind=INTK), allocatable :: pert_num_comps(:)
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
        ! values of properties (response functions or residues)
        integer(kind=INTK) size_props
        real(kind=realk), pointer :: val_props(:)
        ! number of excited states for residues reading from file
        integer(kind=INTK) num_excit_read
        ! checks if file containing excited states exists or not
        logical excit_file_exist
        ! Excitation energies of all tuples, size is ``order_residue``
        ! :math:`\times` ``num_excit``, and arranged as
        ! ``[num_excit][order_residue]``, where ``num_excit`` is the number of
        ! excitation tuples that will be used for residue calculations; that is,
        ! there will be ``order_residue`` frequencies of perturbation labels (or
        ! sums of frequencies of perturbation labels) respectively equal to the
        ! ``order_residue`` excitation energies per tuple ``excit_energy[i][:]``
        ! (``i`` runs from ``0`` to ``num_excit-1``)
        real(kind=realk), pointer :: excit_energy_read(:)
        real(kind=realk), pointer :: excit_energy(:)
        ! Eigenvectors (obtained from the generalized eigenvalue problem) of all
        ! excitation tuples, size is ``order_residue`` :math:`\times`
        ! ``num_excit``, and also arranged in memory as
        ! ``[num_excit][order_residue]`` so that each eigenvector has its
        ! corresponding excitation energy in ``excit_energy``
        type(Matrix), pointer :: eigen_vector_read(:)
        type(MatrixpArray), pointer :: eigen_vector_matrixp(:)
        type(QcMat), pointer :: eigen_vector(:)
        ! incremental recorders
        integer(kind=INTK) iext, jext, kext, iorder
        ! error information
        integer(kind=4) ierr
        
        integer :: iprp, jprt, gctr, kprp
        
        if (associated(ls_openrsp_input%ls_rspfun_input) .or. &
            associated(ls_openrsp_input%ls_residue_input)) then
            ! gets the number of atoms
            call molecule_get_num_atoms(mol_info, num_atoms)
            ! sets the configurations for linear response equation/response
            ! eigenvalue solvers and integrals
            allocate(ls_rsp_solver_cfg)
            allocate(ls_nucham_cfg)
            allocate(ls_integral_cfg)
            call ls_openrsp_init_cfg(num_atoms,                        &
                                     nbast,                            &
                                     lupri,                            &
                                     luerr,                            &
                                     ls_setting,                       &
                                     ls_openrsp_input%ls_decomp,       &
                                     ls_openrsp_input%ls_solver_input, &
                                     F,                                &
                                     D,                                &
                                     S,                                &
                                     ls_rsp_solver_cfg,                &
                                     ls_nucham_cfg,                    &
                                     ls_integral_cfg)
#if defined(ENABLE_XCINT)
            ! initializes XCint
            if (ls_setting%do_dft) then
                call xcint_init()
                call print_basis_set_info(ls_setting)
                call xcint_set_basis(ls_setting)
                call xcint_set_functional(trim(ls_setting%scheme%dft%dftfunc))
            end if
#endif
            ! creates the context of response theory calculations
            !FIXME: num_atoms will be removed, probably in next release
            ierr = OpenRSPCreate_f(open_rsp, num_atoms)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call OpenRSPCreate_f()', &
                            lupri)
            end if
            ! Temporary solution for printing
            call OpenRSPSetUserOutput_f(lupri)
            ! sets the information of perturbations
            allocate(pert_num_comps(sum(OPENRSP_PERT_MAX_ORDERS)), stat=ierr)
            if (ierr/=0) then
                call lsquit('ls_openrsp_run>> failed to allocate pert_num_comps', &
                            lupri)
            end if
            call ls_openrsp_get_pert_num_comps(num_atoms, pert_num_comps, lupri)
            ierr = OpenRSPSetPerturbations_f(open_rsp,                &
                                             OPENRSP_NUM_PERT,        &
                                             OPENRSP_PERT_LABELS,     &
                                             OPENRSP_PERT_MAX_ORDERS, &
                                             pert_num_comps,          &
                                             C_NULL_PTR,              &
                                             ls_openrsp_get_pert_concatenation)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call OpenRSPSetPerturbations_f()', &
                            lupri)
            end if
            deallocate(pert_num_comps)
            ! adds the nuclear Hamiltonian
            ierr = OpenRSPAddZeroOper_f(open_rsp,                   &
                                        OPENRSP_NUCHAM_NUM_PERT,    &
                                        OPENRSP_NUCHAM_PERT_LABELS, &
                                        OPENRSP_NUCHAM_PERT_ORDERS, &
                                        c_loc(ls_nucham_cfg),       &
                                        ls_openrsp_get_nuc_contrib)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call OpenRSPAddZeroOper_f()', &
                            lupri)
            end if
            !Karen: insert call to ls_openrsp_frame_zero_exp
            if (doFraME) then
#ifdef ENABLE_FRAME
                !Karen: adds the density independent parts of the embedding contribution to the expectation value
                ierr = OpenRSPAddZeroOper_f(open_rsp,                   &
                                            OPENRSP_NUCHAM_NUM_PERT,    &
                                            OPENRSP_NUCHAM_PERT_LABELS, &
                                            OPENRSP_NUCHAM_PERT_ORDERS, &
                                            c_loc(ls_nucham_cfg),       &
                                            ls_openrsp_frame_zero_exp)
                if (ierr/=QSUCCESS) then
                    write(lupri,100) ierr
                    call lsquit('ls_openrsp_run>> call OpenRSPAddZeroOper_f()', &
                                lupri)
                end if
#endif
            end if
            ! sets the context of overlap operator
            ierr = OpenRSPSetOverlap_f(open_rsp,                    &
                                       OPENRSP_OVERLAP_NUM_PERT,    &
                                       OPENRSP_OVERLAP_PERT_LABELS, &
                                       OPENRSP_OVERLAP_PERT_ORDERS, &
                                       c_loc(ls_integral_cfg),      &
                                       ls_openrsp_overlap_mat,      &
                                       ls_openrsp_overlap_exp)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call OpenRSPSetOverlap_f()', &
                            lupri)
            end if
            ! adds one-electron integrals
            ierr = OpenRSPAddOneOper_f(open_rsp,                    &
                                       OPENRSP_ONEOPER_NUM_PERT,    &
                                       OPENRSP_ONEOPER_PERT_LABELS, &
                                       OPENRSP_ONEOPER_PERT_ORDERS, &
                                       c_loc(ls_integral_cfg),      &
                                       ls_openrsp_one_oper_mat,     &
                                       ls_openrsp_one_oper_exp)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call OpenRSPAddOneOper_f()', &
                            lupri)
            end if
            !Karen: adds embedding contribs with single density dependence
            if (doFraME) then
#ifdef ENABLE_FRAME
                ierr = OpenRSPAddOneOper_f(open_rsp,                    &
                                           OPENRSP_ONEOPER_NUM_PERT,    &
                                           OPENRSP_ONEOPER_PERT_LABELS, &
                                           OPENRSP_ONEOPER_PERT_ORDERS, &
                                           c_loc(ls_integral_cfg),      &
                                           ls_openrsp_frame_one_mat,    &
                                           ls_openrsp_frame_one_exp)
                if (ierr/=QSUCCESS) then
                    write(lupri,100) ierr
                    call lsquit('ls_openrsp_run>> call OpenRSPAddOneOper_f()', &
                                lupri)
                end if
#endif
            end if
            ! adds two-electron integrals
            ierr = OpenRSPAddTwoOper_f(open_rsp,                    &
                                       OPENRSP_TWOOPER_NUM_PERT,    &
                                       OPENRSP_TWOOPER_PERT_LABELS, &
                                       OPENRSP_TWOOPER_PERT_ORDERS, &
                                       c_loc(ls_integral_cfg),      &
                                       ls_openrsp_two_oper_mat,     &
                                       ls_openrsp_two_oper_exp)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call OpenRSPAddTwoOper_f()', &
                            lupri)
            end if
            !Karen: adds embedding contribs with double density dependence
            if (doFraME) then
#ifdef ENABLE_FRAME
                ierr = OpenRSPAddTwoOper_f(open_rsp,                    &
                                           OPENRSP_TWOOPER_NUM_PERT,    &
                                           OPENRSP_TWOOPER_PERT_LABELS, &
                                           OPENRSP_TWOOPER_PERT_ORDERS, &
                                           c_loc(ls_integral_cfg),    &
                                           ls_openrsp_frame_two_mat,    &
                                           ls_openrsp_frame_two_exp)
                if (ierr/=QSUCCESS) then
                    write(lupri,100) ierr
                    call lsquit('ls_openrsp_run>> call OpenRSPAddTwoOper_f()', &
                                lupri)
               end if
#endif
            end if
            ! adds XC functionals
            if (ls_setting%do_dft) then
                ierr = OpenRSPAddXCFun_f(open_rsp,                  &
                                         OPENRSP_XCFUN_NUM_PERT,    &
                                         OPENRSP_XCFUN_PERT_LABELS, &
                                         OPENRSP_XCFUN_PERT_ORDERS, &
                                         c_loc(ls_integral_cfg),    &
                                         ls_openrsp_xc_mat,         &
                                         ls_openrsp_xc_exp)
                if (ierr/=QSUCCESS) then
                    write(lupri,100) ierr
                    call lsquit('ls_openrsp_run>> call OpenRSPAddXCFun_f()', &
                                lupri)
                end if
            end if
            ! sets the context of linear response equation solver
            ierr = OpenRSPSetLinearRSPSolver_f(open_rsp,                 &
                                               c_loc(ls_rsp_solver_cfg), &
                                               ls_openrsp_linear_rsp_solver)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call OpenRSPSetLinearRSPSolver_f()', &
                            lupri)
            end if
            ! assembles the context of response theory calculations
            ierr = OpenRSPAssemble_f(open_rsp)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call OpenRSPAssemble_f()', &
                            lupri)
            end if
            ! writes the context of response theory calculations
            ierr = OpenRSPWrite_f(open_rsp, 'ls_openrsp.log')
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
            ierr = QcMatBlockCreate_f(A=F_unpert, dim_block=NUM_COMPONENTS)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call QcMatBlockCreate_f(F)', lupri)
            end if
            ierr = QcMatSetExternalMat_f(A=F_unpert,                  &
                                         idx_block_row=IDX_BLOCKS(1), &
                                         idx_block_col=IDX_BLOCKS(2), &
                                         data_type=QREALMAT,          &
                                         A_ext=F_ptr)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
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
            ierr = QcMatBlockCreate_f(A=D_unpert, dim_block=NUM_COMPONENTS)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call QcMatBlockCreate_f(D)', lupri)
            end if
            ierr = QcMatSetExternalMat_f(A=D_unpert,                  &
                                         idx_block_row=IDX_BLOCKS(1), &
                                         idx_block_col=IDX_BLOCKS(2), &
                                         data_type=QREALMAT,          &
                                         A_ext=D_ptr)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call QcMatSetExternalMat_f(D)', lupri)
            end if
            allocate(S_ptr)
            call Matrixp_SetMat(S_ptr, S)
            ierr = QcMatCreate_f(A=S_unpert)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call QcMatCreate_f(S)', lupri)
            end if
            ierr = QcMatBlockCreate_f(A=S_unpert, dim_block=NUM_COMPONENTS)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call QcMatBlockCreate_f(S)', lupri)
            end if
            ierr = QcMatSetExternalMat_f(A=S_unpert,                  &
                                         idx_block_row=IDX_BLOCKS(1), &
                                         idx_block_col=IDX_BLOCKS(2), &
                                         data_type=QREALMAT,          &
                                         A_ext=S_ptr)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call QcMatSetExternalMat_f(S)', lupri)
            end if
        end if

        ! general response functions
        if (associated(ls_openrsp_input%ls_rspfun_input)) then
            ! gets the size of response tensors
            call ls_openrsp_get_size_props(ls_openrsp_input%ls_rspfun_input%num_props,        &
                                           ls_openrsp_input%ls_rspfun_input%len_tuple,        &
                                           ls_openrsp_input%ls_rspfun_input%pert_tuple,       &
                                           ls_openrsp_input%ls_rspfun_input%num_freq_configs, &
                                           ls_openrsp_input%ls_rspfun_input%pert_freqs,       &
                                           num_atoms,                                         &
                                           size_props,                                        &
                                           lupri)
            allocate(val_props(2*size_props), stat=ierr)
            if (ierr/=0) then
                write(lupri,200) 'size of response functions', 2*size_props
                call lsquit('ls_openrsp_run>> failed to allocate val_props', &
                            lupri)
            end if
            
            ! FIXME MaR: Extra handling to stop the calculation if more than 3 GEO orders
            ! are requested for any property
            ! This restriction to be lifted pending resolution of memory issues inside HODI
            ! 

            kprp = 0
            
            do iprp = 1, ls_openrsp_input%ls_rspfun_input%num_props
            
               gctr = 0
               
               do jprt = 1, ls_openrsp_input%ls_rspfun_input%len_tuple(iprp)
               
                  if (ls_openrsp_input%ls_rspfun_input%pert_tuple(kprp + jprt) == 1) then
                  
                     gctr = gctr + 1
                  
                  end if
                  
                  if (gctr >= 5) then
                  
    call lsquit('ls_openrsp_run>> OpenRSP with > 4 order of geometric pert. temp. disabled  ', &
                         lupri)
                  
                  end if
               
               end do
               
               kprp = kprp + ls_openrsp_input%ls_rspfun_input%len_tuple(iprp)
            
            end do

            ! END FIXME
            
            
            ! run the calculations using OpenRSP library
            ierr = OpenRSPGetRSPFun_f(open_rsp,                                          &
                                      F_unpert,                                          &
                                      D_unpert,                                          &
                                      S_unpert,                                          &
                                      ls_openrsp_input%ls_rspfun_input%num_props,        &
                                      ls_openrsp_input%ls_rspfun_input%len_tuple,        &
                                      ls_openrsp_input%ls_rspfun_input%pert_tuple,       &
                                      ls_openrsp_input%ls_rspfun_input%num_freq_configs, &
                                      ls_openrsp_input%ls_rspfun_input%pert_freqs,       &
                                      ls_openrsp_input%ls_rspfun_input%kn_rules,         &
                                      ls_openrsp_input%ls_rspfun_input%r_flag,           &
                                      ls_openrsp_input%ls_rspfun_input%write_threshold,  &
                                      size_props,                                        &
                                      val_props)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call OpenRSPGetRSPFun_f()', lupri)
            end if
!FIXME: check if closed shell restricted calculation
            !write(lupri,'()')
            !write(lupri,'(A)') '<<Response functions from OpenRSP>>='
            !write(lupri,300) val_props(1:2*size_props)
            !write(lupri,'(A)') '@'
            !write(lupri,'()')
            deallocate(val_props)
            nullify(val_props)
        end if

        ! general residues
        if (associated(ls_openrsp_input%ls_residue_input)) then
            ! checks the validity of excitations
            num_excit_read = maxval(ls_openrsp_input%ls_residue_input%idx_excit)
            if (ls_openrsp_input%ls_decomp%cfg_rsp_nexcit<num_excit_read) then
                write(lupri,200) 'number of solved excited states', &
                                 ls_openrsp_input%ls_decomp%cfg_rsp_nexcit
                write(lupri,200) 'required excited states for residues', &
                                 ls_openrsp_input%ls_residue_input%idx_excit
                call lsquit('ls_openrsp_run>> insufficient number of solved excited states', &
                            lupri)
            end if
            ! reads excited states
            inquire(file='scf_rsp_eigenvecs_ao.restart', exist=excit_file_exist)
            if (.not. excit_file_exist) then
                call lsquit('ls_openrsp_run>> scf_rsp_eigenvecs_ao.restart not exists', &
                            lupri)
            end if
            allocate(excit_energy_read(num_excit_read), stat=ierr)
            if (ierr/=0) then
                write(lupri,200) 'number of excited states reading from file', &
                                 num_excit_read
                call lsquit('ls_openrsp_run>> failed to allocate excit_energy_read', &
                            lupri)
            end if
            allocate(eigen_vector_read(num_excit_read), stat=ierr)
            if (ierr/=0) then
                write(lupri,200) 'number of excited states reading from file', &
                                 num_excit_read
                call lsquit('ls_openrsp_run>> failed to allocate eigen_vector_read', &
                            lupri)
            end if
            do iext = 1, num_excit_read
                call mat_init(eigen_vector_read(iext), nbast, nbast)
            end do
            call read_excitation_energies_and_vectors(eivecs=eigen_vector_read, &
                                                      eival=excit_energy_read,  &
                                                      nexci=num_excit_read)
            ! prepares the excitations for residue calculations
            allocate(excit_energy(ls_openrsp_input%ls_residue_input%num_excit*      &
                                  ls_openrsp_input%ls_residue_input%order_residue), &
                     stat=ierr)
            if (ierr/=0) then
                write(lupri,200) 'ls_openrsp_run>> number of excitation tuples', &
                                 ls_openrsp_input%ls_residue_input%num_excit
                write(lupri,200) 'ls_openrsp_run>> order of residues', &
                                 ls_openrsp_input%ls_residue_input%order_residue
                call lsquit('ls_openrsp_run>> failed to allocate excit_energy', &
                            lupri)
            end if
            allocate(eigen_vector_matrixp(num_excit_read), stat=ierr)
            if (ierr/=0) then
                write(lupri,200) 'number of excited states reading from file', &
                                 num_excit_read
                call lsquit('ls_openrsp_run>> failed to allocate eigen_vector_matrixp', &
                            lupri)
            end if
            allocate(eigen_vector(ls_openrsp_input%ls_residue_input%num_excit*      &
                                  ls_openrsp_input%ls_residue_input%order_residue), &
                     stat=ierr)
            if (ierr/=0) then
                write(lupri,200) 'ls_openrsp_run>> number of excitation tuples', &
                                 ls_openrsp_input%ls_residue_input%num_excit
                write(lupri,200) 'ls_openrsp_run>> order of residues', &
                                 ls_openrsp_input%ls_residue_input%order_residue
                call lsquit('ls_openrsp_run>> failed to allocate eigen_vector', &
                            lupri)
            end if
            ! we first save the Matrix of each excitation into a Matrixp type
            do iext = 1, num_excit_read
                allocate(eigen_vector_matrixp(iext)%ptr_matp)
                call Matrixp_SetMat(eigen_vector_matrixp(iext)%ptr_matp, &
                                    eigen_vector_read(iext))
            end do
            ! then set the Matrixp type of each excitation as an external matrix
            ! of QcMat
            jext = 0
            do iext = 1, ls_openrsp_input%ls_residue_input%num_excit
                do iorder = 1, ls_openrsp_input%ls_residue_input%order_residue
                    jext = jext+1
                    kext = ls_openrsp_input%ls_residue_input%idx_excit(jext)
                    excit_energy(jext) = excit_energy_read(kext)
                    ierr = QcMatCreate_f(A=eigen_vector(jext))
                    if (ierr/=QSUCCESS) then
                        write(lupri,100) ierr, jext
                        call lsquit('ls_openrsp_run>> call QcMatCreate_f(eigen_vector)', &
                                    lupri)
                    end if
                    ierr = QcMatBlockCreate_f(A=eigen_vector(jext), dim_block=NUM_COMPONENTS)
                    if (ierr/=QSUCCESS) then
                        write(lupri,100) ierr, jext
                        call lsquit('ls_openrsp_run>> call QcMatBlockCreate_f(eigen_vector)', &
                                    lupri)
                    end if
                    ierr = QcMatSetExternalMat_f(A=eigen_vector(jext),        &
                                                 idx_block_row=IDX_BLOCKS(1), &
                                                 idx_block_col=IDX_BLOCKS(2), &
                                                 data_type=QREALMAT,          &
                                                 A_ext=eigen_vector_matrixp(kext)%ptr_matp)
                    if (ierr/=QSUCCESS) then
                        write(lupri,100) ierr, jext, kext
                        call lsquit('ls_openrsp_run>> call QcMatSetExternalMat_f(eigen_vector)', &
                                    lupri)
                    end if
                end do
            end do
            deallocate(excit_energy_read)
            nullify(excit_energy_read)
            ! gets the size of residues
            call ls_openrsp_get_size_props(ls_openrsp_input%ls_residue_input%num_props,        &
                                           ls_openrsp_input%ls_residue_input%len_tuple,        &
                                           ls_openrsp_input%ls_residue_input%pert_tuple,       &
                                           ls_openrsp_input%ls_residue_input%num_freq_configs, &
                                           ls_openrsp_input%ls_residue_input%pert_freqs,       &
                                           num_atoms,                                          &
                                           size_props,                                         &
                                           lupri)
            size_props = size_props*ls_openrsp_input%ls_residue_input%num_excit
            allocate(val_props(2*size_props), stat=ierr)
            if (ierr/=0) then
                write(lupri,200) 'size of residues', 2*size_props
                call lsquit('ls_openrsp_run>> failed to allocate val_props', &
                            lupri)
            end if
            
            ! run the calculations using OpenRSP library
            ierr = OpenRSPGetResidue_f(open_rsp,                                           &
                                       F_unpert,                                           &
                                       D_unpert,                                           &
                                       S_unpert,                                           &
                                       ls_openrsp_input%ls_residue_input%order_residue,    &
                                       ls_openrsp_input%ls_residue_input%num_excit,        &
                                       excit_energy,                                       &
                                       eigen_vector,                                       &
                                       ls_openrsp_input%ls_residue_input%num_props,        &
                                       ls_openrsp_input%ls_residue_input%len_tuple,        &
                                       ls_openrsp_input%ls_residue_input%pert_tuple,       &
                                       ls_openrsp_input%ls_residue_input%residue_num_pert, &
                                       ls_openrsp_input%ls_residue_input%residue_idx_pert, &
                                       ls_openrsp_input%ls_residue_input%num_freq_configs, &
                                       ls_openrsp_input%ls_residue_input%pert_freqs,       &
                                       ls_openrsp_input%ls_residue_input%kn_rules,         &
                                       ls_openrsp_input%ls_residue_input%r_flag,           &
                                       ls_openrsp_input%ls_residue_input%write_threshold,  &
                                       size_props,                                         &
                                       val_props)
            if (ierr/=QSUCCESS) then
                write(lupri,100) ierr
                call lsquit('ls_openrsp_run>> call OpenRSPGetResidue_f()', lupri)
            end if
            ! cleans up
            do iext = 1, size(eigen_vector)
                ierr = QcMatDestroy_f(A=eigen_vector(iext))
                if (ierr/=QSUCCESS) then
                    write(lupri,100) ierr, iext
                    call lsquit('ls_openrsp_run>> call QcMatDestroy_f(eigen_vector)', &
                                lupri)
                end if
            end do
            deallocate(eigen_vector)
            nullify(eigen_vector)
            do iext = 1, num_excit_read
                call mat_free(eigen_vector_read(iext))
                call Matrixp_Nullify(eigen_vector_matrixp(iext)%ptr_matp)
                deallocate(eigen_vector_matrixp(iext)%ptr_matp)
                nullify(eigen_vector_matrixp(iext)%ptr_matp)
            end do
            deallocate(eigen_vector_read)
            nullify(eigen_vector_read)
            deallocate(eigen_vector_matrixp)
            nullify(eigen_vector_matrixp)
            deallocate(excit_energy)
            nullify(excit_energy)
!FIXME: check if closed shell restricted calculation
            !write(lupri,'()')
            !write(lupri,'(A)') '<<Residues from OpenRSP>>='
            !write(lupri,300) val_props(1:2*size_props)
            !write(lupri,'(A)') '@'
            !write(lupri,'()')
            deallocate(val_props)
            nullify(val_props)
        end if

        ! cleans up
        if (associated(ls_openrsp_input%ls_rspfun_input) .or. &
            associated(ls_openrsp_input%ls_residue_input)) then
            call ls_openrsp_free_cfg()
#if defined(ENABLE_XCINT)
            ! finalizes XCint
            if (ls_setting%do_dft) then
                call xcint_finalize()
            end if
#endif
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
            deallocate(ls_nucham_cfg)
            deallocate(ls_integral_cfg)
            deallocate(ls_rsp_solver_cfg)
        end if
100     format('ls_openrsp_run>> ',8I8)
200     format('ls_openrsp_run>> ',A,60I8)
300     format(3(' (',F16.10,',',F16.10,')'))
    end subroutine ls_openrsp_run

    !> \brief Destroys the context of calculations using OpenRSP library
    !> \author Bin Gao
    !> \date 2016-10-20
    !> \return ls_openrsp_input Context of calculations using OpenRSP library
    subroutine ls_openrsp_finalize(ls_openrsp_input)
        type(openrsp_input_t), intent(inout) :: ls_openrsp_input
        if (associated(ls_openrsp_input%ls_rspfun_input)) then
            ls_openrsp_input%ls_rspfun_input%num_props = 0
            if (associated(ls_openrsp_input%ls_rspfun_input%len_tuple)) then
                deallocate(ls_openrsp_input%ls_rspfun_input%len_tuple)
                nullify(ls_openrsp_input%ls_rspfun_input%len_tuple)
            end if
            if (associated(ls_openrsp_input%ls_rspfun_input%pert_tuple)) then
                deallocate(ls_openrsp_input%ls_rspfun_input%pert_tuple)
                nullify(ls_openrsp_input%ls_rspfun_input%pert_tuple)
            end if
            if (associated(ls_openrsp_input%ls_rspfun_input%num_freq_configs)) then
                deallocate(ls_openrsp_input%ls_rspfun_input%num_freq_configs)
                nullify(ls_openrsp_input%ls_rspfun_input%num_freq_configs)
            end if
            if (associated(ls_openrsp_input%ls_rspfun_input%pert_freqs)) then
                deallocate(ls_openrsp_input%ls_rspfun_input%pert_freqs)
                nullify(ls_openrsp_input%ls_rspfun_input%pert_freqs)
            end if
            if (associated(ls_openrsp_input%ls_rspfun_input%kn_rules)) then
                deallocate(ls_openrsp_input%ls_rspfun_input%kn_rules)
                nullify(ls_openrsp_input%ls_rspfun_input%kn_rules)
            end if
            deallocate(ls_openrsp_input%ls_rspfun_input)
            nullify(ls_openrsp_input%ls_rspfun_input)
        end if
        if (associated(ls_openrsp_input%ls_residue_input)) then
            ls_openrsp_input%ls_residue_input%num_props = 0
            if (associated(ls_openrsp_input%ls_residue_input%idx_excit)) then
                deallocate(ls_openrsp_input%ls_residue_input%idx_excit)
                nullify(ls_openrsp_input%ls_residue_input%idx_excit)
            end if
            if (associated(ls_openrsp_input%ls_residue_input%len_tuple)) then
                deallocate(ls_openrsp_input%ls_residue_input%len_tuple)
                nullify(ls_openrsp_input%ls_residue_input%len_tuple)
            end if
            if (associated(ls_openrsp_input%ls_residue_input%pert_tuple)) then
                deallocate(ls_openrsp_input%ls_residue_input%pert_tuple)
                nullify(ls_openrsp_input%ls_residue_input%pert_tuple)
            end if
            if (associated(ls_openrsp_input%ls_residue_input%residue_num_pert)) then
                deallocate(ls_openrsp_input%ls_residue_input%residue_num_pert)
                nullify(ls_openrsp_input%ls_residue_input%residue_num_pert)
            end if
            if (associated(ls_openrsp_input%ls_residue_input%residue_idx_pert)) then
                deallocate(ls_openrsp_input%ls_residue_input%residue_idx_pert)
                nullify(ls_openrsp_input%ls_residue_input%residue_idx_pert)
            end if
            if (associated(ls_openrsp_input%ls_residue_input%num_freq_configs)) then
                deallocate(ls_openrsp_input%ls_residue_input%num_freq_configs)
                nullify(ls_openrsp_input%ls_residue_input%num_freq_configs)
            end if
            if (associated(ls_openrsp_input%ls_residue_input%pert_freqs)) then
                deallocate(ls_openrsp_input%ls_residue_input%pert_freqs)
                nullify(ls_openrsp_input%ls_residue_input%pert_freqs)
            end if
            if (associated(ls_openrsp_input%ls_residue_input%kn_rules)) then
                deallocate(ls_openrsp_input%ls_residue_input%kn_rules)
                nullify(ls_openrsp_input%ls_residue_input%kn_rules)
            end if
            deallocate(ls_openrsp_input%ls_residue_input)
            nullify(ls_openrsp_input%ls_residue_input)
        end if
    end subroutine ls_openrsp_finalize

end module ls_openrsp_wrapper
