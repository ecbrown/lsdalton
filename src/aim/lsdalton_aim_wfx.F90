! Copyright (C) 2026 Eric C. Brown
!> @file
!> Standalone AIM-WFX-3.0 / PGA-WFX-2.0 wavefunction and field exporter for LSDalton.
module lsdalton_aim_wfx
  use, intrinsic :: iso_c_binding, only: c_char, c_double, c_int32_t, c_int64_t, c_null_char
  use precision
  use configurationType, only: ConfigItem
  use TYPEDEFTYPE, only: lsitem, lssetting
  use matrix_module, only: matrix
  use matrix_operations, only: mat_init, mat_free, mat_zero, mat_diag_f, &
       & mat_to_full, matrix_type, mtype_unres_dense
  use matrix_operations_aux, only: mat_to_full2
  use basis_typetype, only: RegBasParam, AUXBasParam, JKBasParam, NRPARIBasParam, ADMBasParam, &
       & BASINF => BASISSETINFO
  use molecule_typetype, only: MOLECULEINFO
  use GCtransMod, only: GCAO2AO_half_transform_matrixFull, GCAO2AO_half_transform_matrix, &
       & GCAO2AO_transform_matrixD2
  use SphCart_Matrices, only: Sph_to_Cart_matrix
  use math_fun, only: NCRT
  use integralinterfaceMod, only: II_get_overlap, II_get_kinetic, II_get_nucel_mat
  use files, only: lsopen, lsclose
  use lstiming, only: lstimer
  use dft_typetype, only: dftfunc_Default
  use ls_energy_terms, only: ET_NTERMS, ET_NAMES, ET_IDENTITY, ET_ONE_ELECTRON, ET_TOLERANCE, et_get_frozen
#ifdef VAR_AIM_DIRECT
  use aim_lsdalton_bridge, only: aim_direct_integrate
#endif
  implicit none

  private

  public :: aim_export_options, aim_wfn_snapshot
  public :: aim_reset_job, aim_read_input, aim_post_run_hook, aim_precheck
  public :: aim_extract_wfn_data, aim_free_snapshot, aim_write_wfx_file, aim_write_h5_file
  public :: aim_job_opts

  integer, parameter :: AIM_MAX_PATH = 512
  !> Longest list of declared two-electron approximations (Coulomb and exchange, each with a few variants).
  integer, parameter :: AIM_MAX_APPROX = 6
  !> Relative agreement required between the manifest total and the energy exported (the DIRAC rule).
  real(realk), parameter :: AIM_MANIFEST_TOLERANCE = 1.0E-8_realk
  !> The one-electron energy of the exported density may differ from the SCF record by this much (hartree) before
  !> the record is judged to belong to another density. A state that was merely converged loosely stays far below.
  real(realk), parameter :: AIM_RECORD_TOLERANCE = 1.0E-3_realk
  !> Canonical orbitals (eigenvectors of the final Fock matrix) are exported only when their density agrees with the
  !> SCF density to this element-wise tolerance per spin block, so the total density rebuilt from them stays within the
  !> 1e-7 check of aim_extract_wfn_data. A looser SCF falls back to the natural orbitals of the SCF density, which
  !> reproduce it to rounding.
  real(realk), parameter :: AIM_CANONICAL_TOLERANCE = 5.0E-8_realk

  type :: aim_export_options
     logical :: enabled = .false.
     logical :: write_wfx = .false.
     logical :: write_h5 = .false.
     logical :: run_direct = .false.
     character(len=AIM_MAX_PATH) :: output_stem = ''
     character(len=AIM_MAX_PATH) :: output_dir = ''
  end type aim_export_options

  type :: aim_wfn_snapshot
     integer :: n_atoms = 0
     integer :: n_ao = 0
     integer :: n_prims = 0
     integer :: n_basis_shell_records = 0
     integer :: n_basis_shell_primitives = 0
     integer :: n_mo = 0
     integer :: n_elec = 0
     integer :: n_alpha = 0
     integer :: n_beta = 0
     integer :: spin_mult = 1
     integer :: max_l = 0
     logical :: is_unrestricted = .false.
     real(realk) :: net_charge = 0.0_realk
     real(realk) :: e_total = 0.0_realk
     real(realk) :: e_nuc = 0.0_realk
     real(realk) :: e_kin = 0.0_realk
     real(realk) :: virial = 0.0_realk
     character(len=128) :: title = ''
     character(len=128) :: model = ''
     character(len=4), allocatable :: atom_names(:)
     integer, allocatable :: atomic_z(:)
     real(realk), allocatable :: nuclear_charges(:)
     real(realk), allocatable :: atom_xyz(:,:)
     integer, allocatable :: prim_centers(:)
     integer, allocatable :: prim_types(:)
     integer, allocatable :: prim_lxyz(:,:)
     real(realk), allocatable :: prim_exps(:)
     integer, allocatable :: basis_shell_centers_1based(:)
     integer, allocatable :: basis_shell_l(:)
     integer, allocatable :: basis_shell_cart(:)
     integer, allocatable :: basis_shell_group(:)
     integer, allocatable :: basis_shell_coeffs_normalized(:)
     integer, allocatable :: basis_shell_prim_off(:)
     real(realk), allocatable :: basis_shell_exps(:)
     real(realk), allocatable :: basis_shell_coeffs(:)
     real(realk), allocatable :: mo_occ(:)
     real(realk), allocatable :: mo_energy(:)
     integer, allocatable :: mo_spin(:)   ! 0=alpha+beta, 1=alpha, 2=beta
     real(realk), allocatable :: mo_prim(:,:) ! (n_prims, n_mo)
     real(realk), allocatable :: s_ao(:,:)    ! (n_ao, n_ao)
     real(realk), allocatable :: t_prim_ao(:,:) ! (n_prims, n_ao)
     real(realk), allocatable :: dm1_ao(:,:)    ! (n_ao, n_ao) total spin-summed
     real(realk), allocatable :: dm1_spin_ao(:,:) ! (n_ao, n_ao) alpha - beta
     ! Records that keep the exported state honestly labelled.
     logical :: is_ks = .false.               ! Kohn-Sham orbitals: the determinant pair density is not the pair density
     character(len=128) :: xc_functional = ''
     logical :: scf_converged = .true.
     logical :: has_manifest = .false.        ! the native energy terms of the exported SCF energy are known
     real(realk) :: manifest_values(ET_NTERMS) = 0.0_realk
     integer :: n_approx = 0                  ! declared approximations of the two-electron operator
     character(len=12) :: approx_component(AIM_MAX_APPROX) = ''
     character(len=24) :: approx_method(AIM_MAX_APPROX) = ''
     character(len=160) :: approx_aux(AIM_MAX_APPROX) = ''
     integer :: approx_robust(AIM_MAX_APPROX) = 0
  end type aim_wfn_snapshot

  type(aim_export_options), save :: aim_job_opts

#ifdef VAR_AIM_H5
  interface
     integer(c_int32_t) function lsdalton_aim_write_h5_c( &
          path, title, model, n_atoms, n_ao, n_prims, n_mo, n_elec, n_alpha, n_beta, &
          spin_mult, is_unrestricted, net_charge, e_total, e_nuc, e_kin, virial, &
          atomic_z_f64, nuclear_charges, atom_xyz, atom_names_fixed, &
          prim_centers_1based, prim_types, prim_lxyz, prim_exps, &
          mo_occ, mo_energy, mo_spin, mo_prim, t_prim_ao_colmajor, s_ao, dm1_ao, &
          dm1_spin_ao, n_basis_shell_records, n_basis_shell_primitives, &
          basis_shell_centers_1based, basis_shell_l, basis_shell_cart, basis_shell_group, &
          basis_shell_coeffs_normalized, basis_shell_prim_off, basis_shell_exps, basis_shell_coeffs, &
          raw_wfx_text, raw_wfx_len, is_ks, xc_functional, n_terms, term_state, term_identity, term_names, &
          term_values, n_approx, approx_component, approx_method, approx_aux, approx_robust) &
          bind(C, name='lsdalton_aim_write_h5')
       import :: c_char, c_double, c_int32_t, c_int64_t
       character(kind=c_char), intent(in) :: path(*), title(*), model(*)
       integer(c_int32_t), value :: n_atoms, n_ao, n_prims, n_mo
       integer(c_int32_t), value :: n_elec, n_alpha, n_beta, spin_mult, is_unrestricted
       integer(c_int32_t), value :: n_basis_shell_records, n_basis_shell_primitives
       real(c_double), value :: net_charge, e_total, e_nuc, e_kin, virial
       real(c_double), intent(in) :: atomic_z_f64(*), nuclear_charges(*), atom_xyz(*)
       character(kind=c_char), intent(in) :: atom_names_fixed(*)
       integer(c_int32_t), intent(in) :: prim_centers_1based(*), prim_types(*), prim_lxyz(*)
       real(c_double), intent(in) :: prim_exps(*), mo_occ(*), mo_energy(*)
       integer(c_int32_t), intent(in) :: mo_spin(*)
       integer(c_int32_t), intent(in) :: basis_shell_centers_1based(*), basis_shell_l(*)
       integer(c_int32_t), intent(in) :: basis_shell_cart(*), basis_shell_group(*)
       integer(c_int32_t), intent(in) :: basis_shell_coeffs_normalized(*), basis_shell_prim_off(*)
       real(c_double), intent(in) :: mo_prim(*), t_prim_ao_colmajor(*), s_ao(*), dm1_ao(*), dm1_spin_ao(*)
       real(c_double), intent(in) :: basis_shell_exps(*), basis_shell_coeffs(*)
       character(kind=c_char), intent(in) :: raw_wfx_text(*)
       integer(c_int64_t), value :: raw_wfx_len
       integer(c_int32_t), value :: is_ks, n_terms, n_approx
       character(kind=c_char), intent(in) :: xc_functional(*), term_state(*), term_identity(*), term_names(*)
       real(c_double), intent(in) :: term_values(*)
       character(kind=c_char), intent(in) :: approx_component(*), approx_method(*), approx_aux(*)
       integer(c_int32_t), intent(in) :: approx_robust(*)
     end function lsdalton_aim_write_h5_c
  end interface
#endif

contains

  subroutine aim_reset_job()
    aim_job_opts%enabled = .false.
    aim_job_opts%write_wfx = .false.
    aim_job_opts%write_h5 = .false.
    aim_job_opts%run_direct = .false.
    aim_job_opts%output_stem = ''
    aim_job_opts%output_dir = ''
  end subroutine aim_reset_job

  subroutine aim_read_input(lucmd, lupri, readword, word)
    integer, intent(in) :: lucmd, lupri
    logical, intent(inout) :: readword
    character(len=80), intent(inout) :: word
    character(len=80) :: rawline
    character(len=12) :: key

    aim_job_opts%enabled = .true.
    aim_job_opts%write_wfx = .true.

    do
       if (readword) then
          read(lucmd, '(A80)', end=900) rawline
          word = rawline
          call aim_upper(word)
          readword = .true.
       else
          rawline = word
          call aim_upper(word)
          readword = .true.
       end if

       if (word(1:1) == '!' .or. word(1:1) == '#') cycle
       if (word(1:2) == '**' .or. word(1:3) == '*EN') then
          readword = .false.
          exit
       end if

       key = adjustl(word(1:12))
       select case (trim(key))
       case ('.WFX', '.AIMWFX')
          aim_job_opts%write_wfx = .true.
       case ('.NOWFX')
          aim_job_opts%write_wfx = .false.
       case ('.H5', '.AIMH5')
          aim_job_opts%write_h5 = .true.
       case ('.DIRECT')
          aim_job_opts%run_direct = .true.
       case ('.BIE3D', '.IQA3D')
          ! The in-process bridge integrates the zero-flux basins and prints populations and kinetic energies.
          ! It does not compute basin interaction energies, so this keyword is only an alias of .DIRECT.
          ! .IQA3D is the former spelling, kept so that old input decks still run.
          aim_job_opts%run_direct = .true.
          write(lupri, '(A)') 'NOTE: **AIM .BIE3D / .IQA3D only runs the direct basin bridge (.DIRECT); '// &
               & 'no basin interaction energies are computed in process.'
       case ('.STEM')
          read(lucmd, '(A80)', end=900) rawline
          aim_job_opts%output_stem = adjustl(rawline)
       case ('.DIR')
          read(lucmd, '(A80)', end=900) rawline
          aim_job_opts%output_dir = adjustl(rawline)
       case default
          write(lupri, '(A,A)') 'WARNING: Unknown keyword in **AIM ignored: ', trim(word)
       end select
    end do
    return
900 continue
    readword = .true.
  end subroutine aim_read_input

  logical function aim_env_truthy(varname)
    character(len=*), intent(in) :: varname
    character(len=64) :: val
    integer :: stat, L
    aim_env_truthy = .false.
    call get_environment_variable(varname, value=val, length=L, status=stat)
    if (stat /= 0 .or. L <= 0) return
    val = adjustl(val)
    call aim_upper(val)
    select case (trim(val))
    case ('1', 'TRUE', 'YES', 'ON', 'T', 'Y')
       aim_env_truthy = .true.
    end select
  end function aim_env_truthy

  subroutine aim_upper(str)
    character(len=*), intent(inout) :: str
    integer :: i, ic
    do i = 1, len(str)
       ic = iachar(str(i:i))
       if (ic >= iachar('a') .and. ic <= iachar('z')) then
          str(i:i) = achar(ic - 32)
       end if
    end do
  end subroutine aim_upper

  subroutine aim_env_value(varname, outval, present_flag)
    character(len=*), intent(in) :: varname
    character(len=*), intent(out) :: outval
    logical, intent(out) :: present_flag
    integer :: stat, L
    outval = ''
    present_flag = .false.
    call get_environment_variable(varname, value=outval, length=L, status=stat)
    if (stat == 0 .and. L > 0) then
       outval = adjustl(outval)
       present_flag = .true.
    end if
  end subroutine aim_env_value

  pure function aim_element_symbol(z) result(sym)
    integer, intent(in) :: z
    character(len=2) :: sym
    character(len=2), parameter :: tab(118) = (/ &
         'H ', 'He', 'Li', 'Be', 'B ', 'C ', 'N ', 'O ', 'F ', 'Ne', &
         'Na', 'Mg', 'Al', 'Si', 'P ', 'S ', 'Cl', 'Ar', 'K ', 'Ca', &
         'Sc', 'Ti', 'V ', 'Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn', &
         'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr', 'Rb', 'Sr', 'Y ', 'Zr', &
         'Nb', 'Mo', 'Tc', 'Ru', 'Rh', 'Pd', 'Ag', 'Cd', 'In', 'Sn', &
         'Sb', 'Te', 'I ', 'Xe', 'Cs', 'Ba', 'La', 'Ce', 'Pr', 'Nd', &
         'Pm', 'Sm', 'Eu', 'Gd', 'Tb', 'Dy', 'Ho', 'Er', 'Tm', 'Yb', &
         'Lu', 'Hf', 'Ta', 'W ', 'Re', 'Os', 'Ir', 'Pt', 'Au', 'Hg', &
         'Tl', 'Pb', 'Bi', 'Po', 'At', 'Rn', 'Fr', 'Ra', 'Ac', 'Th', &
         'Pa', 'U ', 'Np', 'Pu', 'Am', 'Cm', 'Bk', 'Cf', 'Es', 'Fm', &
         'Md', 'No', 'Lr', 'Rf', 'Db', 'Sg', 'Bh', 'Hs', 'Mt', 'Ds', &
         'Rg', 'Cn', 'Nh', 'Fl', 'Mc', 'Lv', 'Ts', 'Og' /)
    if (z >= 1 .and. z <= 118) then
       sym = tab(z)
    else
       sym = 'Bq'
    end if
  end function aim_element_symbol

  pure integer function aim_lxyz_to_keith_type(lx, ly, lz) result(ptype)
    integer, intent(in) :: lx, ly, lz
    integer :: ltot
    integer, parameter :: t5(3, 5:10) = reshape((/ &
         2,0,0, 0,2,0, 0,0,2, 1,1,0, 1,0,1, 0,1,1 /), (/3, 6/))
    integer, parameter :: t11(3, 11:20) = reshape((/ &
         3,0,0, 0,3,0, 0,0,3, 2,1,0, 2,0,1, 0,2,1, &
         1,2,0, 1,0,2, 0,1,2, 1,1,1 /), (/3, 10/))
    integer, parameter :: t21(3, 21:35) = reshape((/ &
         4,0,0, 0,4,0, 0,0,4, 3,1,0, 3,0,1, 1,3,0, 0,3,1, 1,0,3, 0,1,3, &
         2,2,0, 2,0,2, 0,2,2, 2,1,1, 1,2,1, 1,1,2 /), (/3, 15/))
    integer :: k

    ltot = lx + ly + lz
    ptype = 0
    if (ltot == 0) then
       ptype = 1
    else if (ltot == 1) then
       if (lx == 1) ptype = 2
       if (ly == 1) ptype = 3
       if (lz == 1) ptype = 4
    else if (ltot == 2) then
       do k = 5, 10
          if (t5(1,k) == lx .and. t5(2,k) == ly .and. t5(3,k) == lz) then
             ptype = k
             return
          end if
       end do
    else if (ltot == 3) then
       do k = 11, 20
          if (t11(1,k) == lx .and. t11(2,k) == ly .and. t11(3,k) == lz) then
             ptype = k
             return
          end if
       end do
    else if (ltot == 4) then
       do k = 21, 35
          if (t21(1,k) == lx .and. t21(2,k) == ly .and. t21(3,k) == lz) then
             ptype = k
             return
          end if
       end do
    else if (ltot == 5) then
       ptype = 36 + (lx * (13 - lx)) / 2 + ly
    else if (ltot == 6) then
       ptype = 57 + (lx * (15 - lx)) / 2 + ly
    else
       ptype = 1 + (ltot * (ltot + 1) * (ltot + 2)) / 6 + (lx * (2 * ltot + 3 - lx)) / 2 + ly
    end if
  end function aim_lxyz_to_keith_type

  pure real(realk) function aim_double_fact(m) result(res)
    integer, intent(in) :: m
    integer :: k
    res = 1.0_realk
    if (m <= 1) return
    do k = m, 2, -2
       res = res * real(k, realk)
    end do
  end function aim_double_fact

  real(realk) function aim_prim_pair_overlap(c1, l1, a1, c2, l2, a2) result(ov)
    real(realk), intent(in) :: c1(3), a1, c2(3), a2
    integer, intent(in) :: l1(3), l2(3)
    real(realk), parameter :: pi = 3.1415926535897932384626433832795_realk
    real(realk) :: p, mu, dx, rab2, pre, pcoord(3), pax, pbx
    real(realk) :: acc, ax_term, bin1, bin2, eprod
    integer :: dir, ia, ib, i2

    p = a1 + a2
    mu = a1 * a2 / p
    dx = c1(1) - c2(1)
    rab2 = dx*dx + (c1(2)-c2(2))**2 + (c1(3)-c2(3))**2
    pre = exp(-mu * rab2) * (pi / p)**1.5_realk
    pcoord = (a1 * c1 + a2 * c2) / p
    ov = pre

    do dir = 1, 3
       pax = pcoord(dir) - c1(dir)
       pbx = pcoord(dir) - c2(dir)
       acc = 0.0_realk
       do ia = 0, l1(dir)
          bin1 = aim_binom(l1(dir), ia)
          do ib = 0, l2(dir)
             if (mod(ia + ib, 2) /= 0) cycle
             i2 = ia + ib
             bin2 = aim_binom(l2(dir), ib)
             ax_term = 1.0_realk
             if (l1(dir) - ia > 0) ax_term = ax_term * pax**(l1(dir) - ia)
             if (l2(dir) - ib > 0) ax_term = ax_term * pbx**(l2(dir) - ib)
             eprod = aim_double_fact(i2 - 1) / ((2.0_realk * p)**(i2 / 2))
             acc = acc + bin1 * bin2 * ax_term * eprod
          end do
       end do
       ov = ov * acc
    end do
  end function aim_prim_pair_overlap

  pure real(realk) function aim_binom(n, k) result(val)
    integer, intent(in) :: n, k
    integer :: i
    val = 1.0_realk
    if (k < 0 .or. k > n) then
       val = 0.0_realk
       return
    end if
    do i = 1, min(k, n - k)
       val = val * real(n - i + 1, realk) / real(i, realk)
    end do
  end function aim_binom

  subroutine aim_matrix_to_blocks(mat, ndim, is_unres, block_a, block_b)
    type(Matrix), intent(in) :: mat
    integer, intent(in) :: ndim
    logical, intent(in) :: is_unres
    real(realk), intent(out) :: block_a(ndim, ndim)
    real(realk), intent(out), optional :: block_b(ndim, ndim)
    real(realk), allocatable :: buf(:)
    integer :: n2

    n2 = ndim * ndim
    if (is_unres .and. matrix_type == mtype_unres_dense) then
       allocate(buf(2 * n2))
       call mat_to_full2(mat, 1.0_realk, buf)
       block_a = reshape(buf(1:n2), (/ndim, ndim/))
       if (present(block_b)) block_b = reshape(buf(n2+1:2*n2), (/ndim, ndim/))
       deallocate(buf)
    else
       call mat_to_full(mat, 1.0_realk, block_a)
       if (present(block_b)) block_b = block_a
    end if
  end subroutine aim_matrix_to_blocks

  subroutine aim_dsyev_wrapper(n, A, eig, vecs, lupri)
    integer, intent(in) :: n, lupri
    real(realk), intent(in) :: A(n, n)
    real(realk), intent(out) :: eig(n), vecs(n, n)
    real(realk), allocatable :: work(:)
    real(realk) :: work_q(1)
    integer :: lwork, info

    vecs = A
    lwork = -1
    call dsyev('V', 'U', n, vecs, n, eig, work_q, lwork, info)
    lwork = max(1, int(work_q(1)) + 16)
    allocate(work(lwork))
    call dsyev('V', 'U', n, vecs, n, eig, work, lwork, info)
    deallocate(work)
    if (info /= 0) then
       call lsquit('aim_dsyev_wrapper: DSYEV failed in AIM exporter', lupri)
    end if
  end subroutine aim_dsyev_wrapper

  subroutine aim_build_natural_orbitals(n_ao, S_ao, D_spin, F_spin, occ_scale, &
       & n_keep, C_out, occ_out, eps_out, lupri)
    integer, intent(in) :: n_ao, lupri
    real(realk), intent(in) :: S_ao(n_ao, n_ao), D_spin(n_ao, n_ao), F_spin(n_ao, n_ao)
    real(realk), intent(in) :: occ_scale
    integer, intent(out) :: n_keep
    real(realk), intent(out) :: C_out(n_ao, n_ao), occ_out(n_ao), eps_out(n_ao)
    real(realk), allocatable :: seig(:), svec(:,:), shalf(:,:), shalf_inv(:,:)
    real(realk), allocatable :: W1(:,:), D_orth(:,:), neig(:), nvec(:,:), FC(:,:)
    real(realk) :: invs, sh
    integer :: i, j, k

    allocate(seig(n_ao), svec(n_ao, n_ao), shalf(n_ao, n_ao), shalf_inv(n_ao, n_ao))
    allocate(W1(n_ao, n_ao), D_orth(n_ao, n_ao), neig(n_ao), nvec(n_ao, n_ao), FC(n_ao, n_ao))

    call aim_dsyev_wrapper(n_ao, S_ao, seig, svec, lupri)
    shalf = 0.0_realk
    shalf_inv = 0.0_realk
    do i = 1, n_ao
       if (seig(i) > 1.0e-12_realk) then
          sh = sqrt(seig(i))
          invs = 1.0_realk / sh
       else
          sh = 0.0_realk
          invs = 0.0_realk
       end if
       do j = 1, n_ao
          W1(j, i) = svec(j, i) * sh
          FC(j, i) = svec(j, i) * invs
       end do
    end do
    call dgemm('N', 'T', n_ao, n_ao, n_ao, 1.0_realk, W1, n_ao, svec, n_ao, 0.0_realk, shalf, n_ao)
    call dgemm('N', 'T', n_ao, n_ao, n_ao, 1.0_realk, FC, n_ao, svec, n_ao, 0.0_realk, shalf_inv, n_ao)

    call dgemm('N', 'N', n_ao, n_ao, n_ao, 1.0_realk, shalf, n_ao, D_spin, n_ao, 0.0_realk, W1, n_ao)
    call dgemm('N', 'N', n_ao, n_ao, n_ao, 1.0_realk, W1, n_ao, shalf, n_ao, 0.0_realk, D_orth, n_ao)
    D_orth = 0.5_realk * (D_orth + transpose(D_orth))

    call aim_dsyev_wrapper(n_ao, D_orth, neig, nvec, lupri)
    call dgemm('N', 'N', n_ao, n_ao, n_ao, 1.0_realk, shalf_inv, n_ao, nvec, n_ao, 0.0_realk, W1, n_ao)
    call dgemm('N', 'N', n_ao, n_ao, n_ao, 1.0_realk, F_spin, n_ao, W1, n_ao, 0.0_realk, FC, n_ao)

    n_keep = 0
    C_out = 0.0_realk
    occ_out = 0.0_realk
    eps_out = 0.0_realk
    do k = n_ao, 1, -1
       if (abs(neig(k)) * occ_scale <= 1.0e-12_realk) cycle
       n_keep = n_keep + 1
       occ_out(n_keep) = occ_scale * neig(k)
       C_out(:, n_keep) = W1(:, k)
       eps_out(n_keep) = dot_product(W1(:, k), FC(:, k))
    end do

    ! Orbitals of one occupation span a subspace in which any basis gives the same density. Take the eigenvectors of
    ! the Fock matrix there, so that the orbital energies are eigenvalues and not expectation values.
    call aim_semicanonicalize(n_ao, F_spin, n_keep, C_out, occ_out, eps_out, lupri)

    deallocate(seig, svec, shalf, shalf_inv, W1, D_orth, neig, nvec, FC)
  end subroutine aim_build_natural_orbitals

  !> Rotate each group of orbitals of equal occupation to the eigenvectors of the AO Fock matrix F_ao in the subspace of
  !> the group (ascending eigenvalues). The density sum_i n_i |C_i><C_i| does not change.
  subroutine aim_semicanonicalize(n_ao, F_ao, n_keep, C, occ, eps, lupri)
    integer, intent(in) :: n_ao, n_keep, lupri
    real(realk), intent(in) :: F_ao(n_ao, n_ao)
    real(realk), intent(inout) :: C(n_ao, n_ao), occ(n_ao), eps(n_ao)
    real(realk), allocatable :: Cg(:,:), FC(:,:), Fg(:,:), U(:,:), e(:), Cnew(:,:)
    integer :: i0, i1, m

    i0 = 1
    do while (i0 <= n_keep)
       i1 = i0
       do while (i1 < n_keep)
          if (abs(occ(i1 + 1) - occ(i0)) > 1.0e-8_realk * max(1.0_realk, abs(occ(i0)))) exit
          i1 = i1 + 1
       end do
       m = i1 - i0 + 1
       if (m > 1) then
          allocate(Cg(n_ao, m), FC(n_ao, m), Fg(m, m), U(m, m), e(m), Cnew(n_ao, m))
          Cg = C(:, i0:i1)
          call dgemm('N', 'N', n_ao, m, n_ao, 1.0_realk, F_ao, n_ao, Cg, n_ao, 0.0_realk, FC, n_ao)
          call dgemm('T', 'N', m, m, n_ao, 1.0_realk, Cg, n_ao, FC, n_ao, 0.0_realk, Fg, m)
          Fg = 0.5_realk * (Fg + transpose(Fg))
          call aim_dsyev_wrapper(m, Fg, e, U, lupri)
          call dgemm('N', 'N', n_ao, m, m, 1.0_realk, Cg, n_ao, U, m, 0.0_realk, Cnew, n_ao)
          C(:, i0:i1) = Cnew
          eps(i0:i1) = e
          deallocate(Cg, FC, Fg, U, e, Cnew)
       end if
       i0 = i1 + 1
    end do
  end subroutine aim_semicanonicalize

  subroutine aim_build_ao_basis(ls, contang, snap, lupri)
    type(lsitem), intent(in) :: ls
    logical, intent(in) :: contang
    type(aim_wfn_snapshot), intent(inout) :: snap
    integer, intent(in) :: lupri

    type(MOLECULEINFO), pointer :: mol
    type(BASINF), pointer :: basis
    integer, allocatable :: atom_map(:), lx_tab(:), ly_tab(:), lz_tab(:), kxyz_map(:)
    real(realk), allocatable :: scmat(:,:), u_cart(:,:)
    integer :: iat, nat_q, itype, iang, L, nXYZ, nLM, ncomp, iseg, nprim, ncont
    integer :: ip, ic, icomp, kxyz, iao_off, iprim_off, p_idx, a_idx, zval
    integer :: lx, ly, lz, maxL, n_ao, n_prims, n_shell_records, n_shell_primitives, ixyz, j
    integer :: shell_record_off, shell_primitive_off, shell_group
    character(len=2) :: sym

    mol => ls%input%molecule
    basis => ls%input%basis%BINFO(RegBasParam)

    allocate(atom_map(mol%nAtoms))
    atom_map = 0
    nat_q = 0
    do iat = 1, mol%nAtoms
       if (mol%ATOM(iat)%Pointcharge) cycle
       nat_q = nat_q + 1
       atom_map(iat) = nat_q
    end do

    snap%n_atoms = nat_q
    allocate(snap%atom_names(nat_q), snap%atomic_z(nat_q), snap%nuclear_charges(nat_q))
    allocate(snap%atom_xyz(3, nat_q))

    do iat = 1, mol%nAtoms
       if (atom_map(iat) == 0) cycle
       a_idx = atom_map(iat)
       zval = mol%ATOM(iat)%Atomic_number
       if (mol%ATOM(iat)%Phantom .or. zval <= 0) then
          zval = 0
          snap%nuclear_charges(a_idx) = 0.0_realk
          sym = 'Bq'
       else
          snap%nuclear_charges(a_idx) = mol%ATOM(iat)%Charge
          sym = aim_element_symbol(zval)
       end if
       snap%atomic_z(a_idx) = zval
       write(snap%atom_names(a_idx), '(A,I0)') trim(sym), a_idx
       snap%atom_xyz(:, a_idx) = mol%ATOM(iat)%CENTER(1:3)
    end do

    ! First pass: count primitives, AOs, native shell contraction records, and max L.
    n_ao = 0
    n_prims = 0
    n_shell_records = 0
    n_shell_primitives = 0
    maxL = 0
    do iat = 1, mol%nAtoms
       if (atom_map(iat) == 0) cycle
       itype = mol%ATOM(iat)%IDtype(RegBasParam)
       do iang = 1, basis%ATOMTYPE(itype)%nAngmom
          L = iang - 1
          if (basis%ATOMTYPE(itype)%SHELL(iang)%nsegments == 0) cycle
          maxL = max(maxL, L)
          nXYZ = (L + 1) * (L + 2) / 2
          nLM = 2 * L + 1
          ncomp = merge(nLM, nXYZ, basis%SPHERICAL)
          do iseg = 1, basis%ATOMTYPE(itype)%SHELL(iang)%nsegments
             nprim = basis%ATOMTYPE(itype)%SHELL(iang)%segment(iseg)%nrow
             ncont = basis%ATOMTYPE(itype)%SHELL(iang)%segment(iseg)%ncol
             n_prims = n_prims + nprim * nXYZ
             n_ao = n_ao + ncont * ncomp
             n_shell_records = n_shell_records + ncont
             n_shell_primitives = n_shell_primitives + nprim * ncont
          end do
       end do
    end do

    snap%n_ao = n_ao
    snap%n_prims = n_prims
    snap%n_basis_shell_records = n_shell_records
    snap%n_basis_shell_primitives = n_shell_primitives
    snap%max_l = maxL
    allocate(snap%prim_centers(n_prims), snap%prim_types(n_prims))
    allocate(snap%prim_lxyz(3, n_prims), snap%prim_exps(n_prims))
    allocate(snap%basis_shell_centers_1based(n_shell_records), snap%basis_shell_l(n_shell_records))
    allocate(snap%basis_shell_cart(n_shell_records), snap%basis_shell_group(n_shell_records))
    allocate(snap%basis_shell_coeffs_normalized(n_shell_records), snap%basis_shell_prim_off(n_shell_records + 1))
    allocate(snap%basis_shell_exps(n_shell_primitives), snap%basis_shell_coeffs(n_shell_primitives))
    snap%basis_shell_prim_off(1) = 0
    allocate(snap%t_prim_ao(n_prims, n_ao))
    snap%t_prim_ao = 0.0_realk

    ! Second pass: populate primitives and contraction/spherical transformation T(n_prims, n_ao)
    iao_off = 0
    iprim_off = 0
    shell_record_off = 0
    shell_primitive_off = 0
    shell_group = 0
    do iat = 1, mol%nAtoms
       if (atom_map(iat) == 0) cycle
       a_idx = atom_map(iat)
       itype = mol%ATOM(iat)%IDtype(RegBasParam)
       do iang = 1, basis%ATOMTYPE(itype)%nAngmom
          L = iang - 1
          if (basis%ATOMTYPE(itype)%SHELL(iang)%nsegments == 0) cycle
          nXYZ = (L + 1) * (L + 2) / 2
          nLM = 2 * L + 1
          ncomp = merge(nLM, nXYZ, basis%SPHERICAL)

          allocate(lx_tab(nXYZ), ly_tab(nXYZ), lz_tab(nXYZ), kxyz_map(nXYZ))
          allocate(u_cart(nXYZ, ncomp))
          u_cart = 0.0_realk

          do lx = L, 0, -1
             do ly = L - lx, 0, -1
                lz = L - lx - ly
                ixyz = NCRT(lx, ly, lz)
                lx_tab(ixyz) = lx
                ly_tab(ixyz) = ly
                lz_tab(ixyz) = lz
             end do
          end do

          if (basis%SPHERICAL) then
             allocate(scmat(nLM, nXYZ))
             scmat = 0.0_realk
             call Sph_to_Cart_matrix(L, scmat, nLM, nXYZ, lupri, 0)
             do icomp = 1, nLM
                do ixyz = 1, nXYZ
                   u_cart(ixyz, icomp) = scmat(icomp, ixyz)
                end do
             end do
             deallocate(scmat)
          else
             do ixyz = 1, nXYZ
                u_cart(ixyz, ixyz) = 1.0_realk
             end do
          end if

          do iseg = 1, basis%ATOMTYPE(itype)%SHELL(iang)%nsegments
             nprim = basis%ATOMTYPE(itype)%SHELL(iang)%segment(iseg)%nrow
             ncont = basis%ATOMTYPE(itype)%SHELL(iang)%segment(iseg)%ncol

             ! Preserve each native contraction vector separately. Columns from one
             ! exponent segment share a group ID; the normalized/unrolled primitive
             ! representation remains authoritative for the wavefunction itself.
             do ic = 1, ncont
                shell_record_off = shell_record_off + 1
                snap%basis_shell_centers_1based(shell_record_off) = a_idx
                snap%basis_shell_l(shell_record_off) = L
                snap%basis_shell_cart(shell_record_off) = merge(0, 1, basis%SPHERICAL)
                snap%basis_shell_group(shell_record_off) = shell_group
                ! T_prim_ao uses these same coefficients against unnormalized Cartesian
                ! primitives, so keep the archive normalization flag at zero.
                snap%basis_shell_coeffs_normalized(shell_record_off) = 0
                snap%basis_shell_prim_off(shell_record_off) = shell_primitive_off
                do ip = 1, nprim
                   shell_primitive_off = shell_primitive_off + 1
                   snap%basis_shell_exps(shell_primitive_off) = &
                        basis%ATOMTYPE(itype)%SHELL(iang)%segment(iseg)%Exponents(ip)
                   snap%basis_shell_coeffs(shell_primitive_off) = &
                        basis%ATOMTYPE(itype)%SHELL(iang)%segment(iseg)%elms(ip + (ic - 1) * nprim)
                end do
                snap%basis_shell_prim_off(shell_record_off + 1) = shell_primitive_off
             end do
             shell_group = shell_group + 1

             do ip = 1, nprim
                do ixyz = 1, nXYZ
                   p_idx = iprim_off + (ip - 1) * nXYZ + ixyz
                   snap%prim_centers(p_idx) = a_idx
                   snap%prim_lxyz(1, p_idx) = lx_tab(ixyz)
                   snap%prim_lxyz(2, p_idx) = ly_tab(ixyz)
                   snap%prim_lxyz(3, p_idx) = lz_tab(ixyz)
                   snap%prim_types(p_idx) = aim_lxyz_to_keith_type( &
                        & lx_tab(ixyz), ly_tab(ixyz), lz_tab(ixyz))
                   snap%prim_exps(p_idx) = basis%ATOMTYPE(itype)%SHELL(iang)%segment(iseg)%Exponents(ip)
                end do
             end do

             if (.not. contang) then
                do ic = 1, ncont
                   do icomp = 1, ncomp
                      iao_off = iao_off + 1
                      do ip = 1, nprim
                         do ixyz = 1, nXYZ
                            p_idx = iprim_off + (ip - 1) * nXYZ + ixyz
                            snap%t_prim_ao(p_idx, iao_off) = &
                                 & basis%ATOMTYPE(itype)%SHELL(iang)%segment(iseg)%elms(ip + (ic - 1) * nprim) * &
                                 & u_cart(ixyz, icomp)
                         end do
                      end do
                   end do
                end do
             else
                do icomp = 1, ncomp
                   do ic = 1, ncont
                      iao_off = iao_off + 1
                      do ip = 1, nprim
                         do ixyz = 1, nXYZ
                            p_idx = iprim_off + (ip - 1) * nXYZ + ixyz
                            snap%t_prim_ao(p_idx, iao_off) = &
                                 & basis%ATOMTYPE(itype)%SHELL(iang)%segment(iseg)%elms(ip + (ic - 1) * nprim) * &
                                 & u_cart(ixyz, icomp)
                         end do
                      end do
                   end do
                end do
             end if

             iprim_off = iprim_off + nprim * nXYZ
          end do

          deallocate(lx_tab, ly_tab, lz_tab, kxyz_map, u_cart)
       end do
    end do

    deallocate(atom_map)
  end subroutine aim_build_ao_basis

  !> Replace characters that would break a tag or a dataset (controls, angle brackets) by underscores.
  subroutine aim_sanitize_text(str)
    character(len=*), intent(inout) :: str
    integer :: i, ic
    do i = 1, len(str)
       ic = iachar(str(i:i))
       if (ic < 32 .or. ic > 126 .or. str(i:i) == '<' .or. str(i:i) == '>') str(i:i) = '_'
    end do
  end subroutine aim_sanitize_text

  !> Refuse an export that would describe another system than the one LSDalton solved. The refusal stops the run
  !> with a machine-readable reason, never a file that carries an RHF or KS label of a different state.
  subroutine aim_refuse_unsupported(ls, config)
    type(lsitem), intent(in) :: ls
    type(ConfigItem), intent(in) :: config
    integer :: iat, n_pc
    character(len=512) :: msg

    ! A counterpoise job runs the SCF of each subsystem with the Fock matrix of the run, and the ADMM basis
    ! optimization repeats the SCF without ADMM into the density and Fock matrix of the run: in both the matrices
    ! the hook is handed are no longer those of the system and the approximation that the job reports.
    if (config%InteractionEnergy) then
       call lsquit('AIM EXPORT REFUSED (reason=interaction_energy): the counterpoise job overwrites the Fock matrix' // &
            & ' of the run with those of its subsystems, so no consistent state of the full system is left to' // &
            & ' export. Run the full system without .INTERACTIONENERGY.', ls%lupri)
    end if
    if (ls%input%dalton%ADMMBASISFILE) then
       call lsquit('AIM EXPORT REFUSED (reason=admm_basis_optimization): the ADMM basis optimization repeats the SCF' // &
            & ' with another exchange treatment and leaves its density and Fock matrix in place, so the exported' // &
            & ' state would not be the one whose energy and approximation the job reports.', ls%lupri)
    end if

    n_pc = 0
    do iat = 1, ls%input%molecule%nAtoms
       if (ls%input%molecule%ATOM(iat)%Pointcharge) n_pc = n_pc + 1
    end do
    if (n_pc == 0) return
    write(msg, '(A,I0,A)') 'AIM EXPORT REFUSED (reason=point_charges): the molecule has ', n_pc, &
         & ' point-charge center(s). They polarize the density and enter the nuclear repulsion and the' // &
         & ' one-electron energy, and AIM has no external-charge record, so the export would describe another' // &
         & ' system. Remove the point charges or the **AIM section.'
    call lsquit(trim(msg), ls%lupri)
  end subroutine aim_refuse_unsupported

  !> Energy of the exported SCF state and the manifest of its native energy terms.
  !>
  !> The exported density and orbitals are those of the SCF. A method that runs after the SCF may have changed the
  !> energy the hook is handed (an excited-state gradient optimization adds the excitation energy, DEC replaces it by
  !> EHF + Ecorr); the energy exported is the energy frozen at the end of the SCF, never that changed value. Jobs that
  !> also change the density or the Fock matrix of the run are refused (aim_refuse_unsupported). The manifest is
  !> written only when its total is the energy exported, so it can never describe a different state.
  subroutine aim_collect_scf_record(e_hook, ls, snap)
    real(realk), intent(in) :: e_hook
    type(lsitem), intent(in) :: ls
    type(aim_wfn_snapshot), intent(inout) :: snap
    real(realk) :: terms(ET_NTERMS), e_scf, potnuc_scf
    logical :: terms_ok, scf_known, scf_conv

    snap%e_total = e_hook
    snap%has_manifest = .false.
    snap%scf_converged = .true.
    terms_ok = et_get_frozen(terms, e_scf, scf_known, scf_conv, potnuc_scf)

    if (.not. scf_known) then
       write(ls%lupri, '(4X,A)') 'WARNING: AIM Exporter: no SCF finished in this run, so the energy handed to the'// &
            & ' export is used as it is and no native energy-term manifest is written.'
       return
    end if

    if (abs(potnuc_scf - ls%input%potnuc) > 1.0E-9_realk * max(1.0_realk, abs(ls%input%potnuc))) then
       call lsquit('AIM EXPORT REFUSED (reason=scf_record_other_geometry): the last SCF of this run was' // &
            & ' evaluated for another nuclear repulsion than the molecule now held (a later job changed the' // &
            & ' geometry or ran another system), so the density, energy and energy terms do not describe the' // &
            & ' exported system.', ls%lupri)
    end if

    snap%scf_converged = scf_conv
    if (.not. scf_conv) then
       write(ls%lupri, '(4X,A)') 'WARNING: AIM Exporter: the SCF did not converge; the exported state is not' // &
            & ' stationary and the title of the export says so.'
    end if

    if (abs(e_hook - e_scf) > ET_TOLERANCE * max(1.0_realk, abs(e_scf))) then
       snap%e_total = e_scf
       write(ls%lupri, '(4X,A,F24.12)') 'WARNING: AIM Exporter: the energy handed to the export is ', e_hook
       write(ls%lupri, '(4X,A,F24.12,A)') '         but the final SCF energy is ', e_scf, '. A method after the SCF'// &
            & ' has changed it (an excited-state gradient adds the excitation energy, DEC the correlation energy).'
       write(ls%lupri, '(4X,A)') '         The export is the SCF reference state (density, orbitals and <Energy>);'// &
            & ' the post-SCF energy is not exported.'
    end if

    if (.not. terms_ok) then
       write(ls%lupri, '(4X,A)') 'WARNING: AIM Exporter: the energy terms of the final SCF were not recorded in a'// &
            & ' form that adds up to its energy; no energy-term manifest is written.'
    else if (abs(terms(1) - snap%e_total) > AIM_MANIFEST_TOLERANCE * max(1.0_realk, abs(snap%e_total))) then
       write(ls%lupri, '(4X,A)') 'WARNING: AIM Exporter: the manifest total is not the exported energy; no'// &
            & ' energy-term manifest is written.'
    else
       snap%has_manifest = .true.
       snap%manifest_values = terms
    end if
  end subroutine aim_collect_scf_record

  !> Keep the manifest only if its one-electron energy is that of the exported density, and report the difference.
  !> d_ao is the total AO density rebuilt from the exported orbitals; the difference reported is the first-order
  !> one-electron residual that AIM sees against the manifest (it cancels in the total at convergence).
  subroutine aim_check_manifest_density(snap, d_ao, h_ao, lupri)
    type(aim_wfn_snapshot), intent(inout) :: snap
    real(realk), intent(in) :: d_ao(:,:), h_ao(:,:)
    integer, intent(in) :: lupri
    real(realk) :: e1_export, delta

    if (.not. snap%has_manifest) return
    e1_export = sum(d_ao * h_ao)
    delta = e1_export - snap%manifest_values(ET_ONE_ELECTRON)
    write(lupri, '(4X,A,ES12.4)') 'AIM Exporter: Tr(D_orbitals h) - one_electron of the SCF record = ', delta
    if (abs(delta) > AIM_RECORD_TOLERANCE) then
       call lsquit('AIM EXPORT REFUSED (reason=scf_record_other_density): the one-electron energy of the' // &
            & ' exported density differs from the one recorded at the end of the SCF by more than 1e-3 hartree,' // &
            & ' so the record belongs to another density.', lupri)
    end if
  end subroutine aim_check_manifest_density

  !> Comma-separated distinct names of the basis sets ibas(1:n) that are in use.
  subroutine aim_basis_names(ls, n, ibas, names)
    type(lsitem), intent(in) :: ls
    integer, intent(in) :: n, ibas(n)
    character(len=*), intent(out) :: names
    character(len=80) :: nm
    integer :: ib, i, k

    names = ''
    do ib = 1, n
       if (.not. ls%input%basis%WBASIS(ibas(ib))) cycle
       if (.not. associated(ls%input%basis%BINFO(ibas(ib))%ATOMTYPE)) cycle
       do i = 1, ls%input%basis%BINFO(ibas(ib))%natomtypes
          nm = adjustl(ls%input%basis%BINFO(ibas(ib))%ATOMTYPE(i)%NAME)
          call aim_sanitize_text(nm)
          do k = 1, len_trim(nm)
             if (nm(k:k) == ' ' .or. nm(k:k) == ',') nm(k:k) = '_'
          end do
          if (len_trim(nm) == 0) cycle
          if (index(',' // trim(names) // ',', ',' // trim(nm) // ',') > 0) cycle
          if (len_trim(names) + len_trim(nm) + 1 > len(names)) cycle
          if (len_trim(names) == 0) then
             names = trim(nm)
          else
             names = trim(names) // ',' // trim(nm)
          end if
       end do
    end do
  end subroutine aim_basis_names

  subroutine aim_add_approximation(snap, component, method, aux, robust)
    type(aim_wfn_snapshot), intent(inout) :: snap
    character(len=*), intent(in) :: component, method, aux
    logical, intent(in) :: robust

    if (snap%n_approx >= AIM_MAX_APPROX) return
    snap%n_approx = snap%n_approx + 1
    snap%approx_component(snap%n_approx) = component
    snap%approx_method(snap%n_approx) = method
    snap%approx_aux(snap%n_approx) = aux
    snap%approx_robust(snap%n_approx) = merge(1, 0, robust)
  end subroutine aim_add_approximation

  !> Declare every approximation of the two-electron operator that was active: density fitting (DF), the pair-atomic
  !> resolution of the identity (PARI), the auxiliary density matrix method (ADMM) and the fast multipole method (FMM).
  !> Each record gives the operator component, the method, the identity of the auxiliary basis set(s) and whether the
  !> fit is robust (an error that is second order in the fitting error). An exact treatment has no record.
  subroutine aim_collect_approximations(ls, snap)
    type(lsitem), intent(in) :: ls
    type(aim_wfn_snapshot), intent(inout) :: snap
    character(len=160) :: aux_fit, aux_admm

    snap%n_approx = 0
    call aim_basis_names(ls, 3, (/ AUXBasParam, JKBasParam, NRPARIBasParam /), aux_fit)
    call aim_basis_names(ls, 1, (/ ADMBasParam /), aux_admm)
    if (len_trim(aux_fit) == 0) aux_fit = 'UNSPECIFIED'
    if (len_trim(aux_admm) == 0) aux_admm = 'UNSPECIFIED'

    if (ls%setting%scheme%PARI_J) then
       call aim_add_approximation(snap, 'COULOMB', 'PARI', aux_fit, .not. (ls%setting%scheme%NON_ROBUST_PARI .or. &
            & ls%setting%scheme%NON_ROBUST2_PARI .or. ls%setting%scheme%NON_ROBUST2_PARI_J))
    else if (ls%setting%scheme%DENSFIT) then
       call aim_add_approximation(snap, 'COULOMB', 'DF', aux_fit, .true.)
    end if
    if (ls%setting%scheme%FMM) call aim_add_approximation(snap, 'COULOMB', 'FMM', 'NONE', .false.)

    if (ls%setting%scheme%MOPARI_K) then
       call aim_add_approximation(snap, 'EXCHANGE', 'MOPARI', aux_fit, .not. (ls%setting%scheme%NON_ROBUST_PARI .or. &
            & ls%setting%scheme%NON_ROBUST2_MOPARI_K))
    else if (ls%setting%scheme%PARI_K) then
       call aim_add_approximation(snap, 'EXCHANGE', 'PARI', aux_fit, .not. (ls%setting%scheme%NON_ROBUST_PARI .or. &
            & ls%setting%scheme%NON_ROBUST2_PARI .or. ls%setting%scheme%NON_ROBUST2_PARI_K))
    else if (ls%setting%scheme%DF_K) then
       call aim_add_approximation(snap, 'EXCHANGE', 'DF', aux_fit, .true.)
    end if
    if (ls%setting%scheme%LR_EXCHANGE_DF) call aim_add_approximation(snap, 'EXCHANGE', 'DF-LONG-RANGE', aux_fit, .true.)
    if (ls%setting%scheme%LR_EXCHANGE_PARI) call aim_add_approximation(snap, 'EXCHANGE', 'PARI-LONG-RANGE', aux_fit, .false.)
    if (ls%setting%scheme%ADMM_EXCHANGE .or. ls%input%dalton%ADMM_EXCHANGE) then
       call aim_add_approximation(snap, 'EXCHANGE', 'ADMM', aux_admm, .false.)
    end if

    if (snap%n_approx == 0) then
       write(ls%lupri, '(4X,A)') 'AIM Exporter: two-electron operator treated exactly (no approximation declared).'
    else
       call aim_print_approximations(snap, ls%lupri)
    end if
  end subroutine aim_collect_approximations

  subroutine aim_print_approximations(snap, lupri)
    type(aim_wfn_snapshot), intent(in) :: snap
    integer, intent(in) :: lupri
    integer :: i
    do i = 1, snap%n_approx
       write(lupri, '(4X,A,A,A,A,A,A,A,I0)') 'AIM Exporter: declared approximation ', trim(snap%approx_component(i)), &
            & ': ', trim(snap%approx_method(i)), ', auxiliary basis ', trim(snap%approx_aux(i)), ', robust ', &
            & snap%approx_robust(i)
    end do
  end subroutine aim_print_approximations


  !> Occupied and virtual orbitals of both spins in the AO basis, from the orbitals Cmo in the grand-canonical
  !> (GCAO) basis, through the matrix interface of the GC transformation.
  subroutine aim_gc_orbitals_unrestricted(Cmo, ls, nao, ndim, C_ao_a, C_ao_b)
    type(Matrix), intent(inout) :: Cmo
    type(lsitem), intent(inout) :: ls
    integer, intent(in) :: nao, ndim
    real(realk), intent(out) :: C_ao_a(nao, ndim), C_ao_b(nao, ndim)
    type(Matrix) :: Cmo_ao
    real(realk), allocatable :: buf(:)
    integer :: n

    n = nao * ndim
    call mat_init(Cmo_ao, nao, ndim)
    call mat_zero(Cmo_ao)
    call GCAO2AO_half_transform_matrix(Cmo, ls%setting, ls%lupri, 1, Cmo_ao)
    allocate(buf(2 * n))
    call mat_to_full2(Cmo_ao, 1.0_realk, buf)
    C_ao_a = reshape(buf(1:n), (/nao, ndim/))
    C_ao_b = reshape(buf(n + 1:2 * n), (/nao, ndim/))
    deallocate(buf)
    call mat_free(Cmo_ao)
  end subroutine aim_gc_orbitals_unrestricted


  subroutine aim_extract_wfn_data(E, config, F, D, S, ls, snap)
    real(realk), intent(in) :: E(1)
    type(ConfigItem), intent(in) :: config
    type(Matrix), intent(in) :: F(1), D(1), S
    type(lsitem), intent(inout) :: ls
    type(aim_wfn_snapshot), intent(out) :: snap

    type(Matrix) :: Cmo, S_ao_m, T_ao_m, D_ao_m, V_ao_m
    real(realk), allocatable :: eival(:), S_prim(:,:), W_pa(:,:), S_ao_calc(:,:)
    real(realk), allocatable :: C_gcao_a(:,:), C_gcao_b(:,:), C_ao_a(:,:), C_ao_b(:,:)
    real(realk), allocatable :: F_gcao_a(:,:), F_gcao_b(:,:), F_ao_a(:,:), F_ao_b(:,:)
    real(realk), allocatable :: D_ao_a(:,:), D_ao_b(:,:), T_ao(:,:), V_ao(:,:), D_canon(:,:)
    real(realk), allocatable :: C_keep_a(:,:), C_keep_b(:,:), occ_a(:), occ_b(:), eps_a(:), eps_b(:)
    real(realk), allocatable :: C_ao_final(:,:), C_occ_ao(:,:), D_recon_ao(:,:)
    integer :: ndim, nao, nprim, i, j, nocc_a, nocc_b, nkeep_a, nkeep_b, nmo_tot
    logical :: unres, gc_save, use_canon_a, use_canon_b
    real(realk) :: ov_err, ortho_err, d_err_a, d_err_b, density_err, tmp_v
    character(len=128) :: func_str

    unres = config%decomp%cfg_unres
    snap%is_unrestricted = unres
    call aim_build_ao_basis(ls, config%integral%CONTANG, snap, ls%lupri)

    nao = snap%n_ao
    nprim = snap%n_prims
    ndim = S%nrow

    allocate(snap%s_ao(nao, nao), snap%dm1_ao(nao, nao), snap%dm1_spin_ao(nao, nao))
    allocate(T_ao(nao, nao), V_ao(nao, nao), D_ao_a(nao, nao), D_ao_b(nao, nao))
    allocate(F_ao_a(nao, nao), F_ao_b(nao, nao), C_ao_a(nao, ndim), C_ao_b(nao, ndim))
    allocate(C_gcao_a(ndim, ndim), C_gcao_b(ndim, ndim))
    allocate(F_gcao_a(ndim, ndim), F_gcao_b(ndim, ndim))
    allocate(eival(2 * ndim))

    ! Obtain MO coefficients in solver basis (AO or GCAO)
    call mat_init(Cmo, ndim, ndim)
    call mat_zero(Cmo)
    call mat_diag_f(F(1), S, eival, Cmo)

    call aim_matrix_to_blocks(Cmo, ndim, unres, C_gcao_a, C_gcao_b)
    call aim_matrix_to_blocks(F(1), ndim, unres, F_gcao_a, F_gcao_b)

    ! Transform density & MOs & integrals into regular AO basis if GCAO is active
    gc_save = ls%setting%integraltransformGC
    if (gc_save) then
       if (unres) then
          ! The full-array transform below extracts the transformation matrix with mat_to_full, which for an
          ! unrestricted matrix fills a block-diagonal array twice as large in each dimension and overruns the
          ! work array. The unrestricted orbitals therefore go through the matrix interface, which has both spins.
          call aim_gc_orbitals_unrestricted(Cmo, ls, nao, ndim, C_ao_a, C_ao_b)
       else
          call GCAO2AO_half_transform_matrixFull(C_gcao_a, ndim, ndim, ls%setting, ls%lupri, 1, C_ao_a, nao, ndim)
       end if
       call mat_init(D_ao_m, nao, nao)
       call GCAO2AO_transform_matrixD2(D(1), D_ao_m, ls%setting, ls%lupri)
       call aim_matrix_to_blocks(D_ao_m, nao, unres, D_ao_a, D_ao_b)
       call mat_free(D_ao_m)

       ls%setting%integraltransformGC = .false.
       call mat_init(S_ao_m, nao, nao)
       call II_get_overlap(ls%lupri, ls%luerr, ls%setting, S_ao_m)
       call aim_matrix_to_blocks(S_ao_m, nao, unres, snap%s_ao)
       call mat_free(S_ao_m)

       call mat_init(T_ao_m, nao, nao)
       call II_get_kinetic(ls%lupri, ls%luerr, ls%setting, T_ao_m)
       call aim_matrix_to_blocks(T_ao_m, nao, unres, T_ao)
       call mat_free(T_ao_m)
       call mat_init(V_ao_m, nao, nao)
       call II_get_nucel_mat(ls%lupri, ls%luerr, ls%setting, V_ao_m)
       call aim_matrix_to_blocks(V_ao_m, nao, unres, V_ao)
       call mat_free(V_ao_m)
       ls%setting%integraltransformGC = gc_save

       ! Reconstruct F_ao = S_ao * C_ao * eps * C_ao^T * S_ao only when needed for Rayleigh-Ritz
       F_ao_a = 0.0_realk
       F_ao_b = 0.0_realk
       call aim_project_fock_from_mo(nao, ndim, snap%s_ao, C_ao_a, eival(1:ndim), F_ao_a)
       if (unres) then
          call aim_project_fock_from_mo(nao, ndim, snap%s_ao, C_ao_b, eival(ndim+1:2*ndim), F_ao_b)
       end if
    else
       if (ndim /= nao) then
          call lsquit('AIM exporter: AO dimension mismatch against basis', ls%lupri)
       end if
       C_ao_a = C_gcao_a
       if (unres) C_ao_b = C_gcao_b
       F_ao_a = F_gcao_a
       if (unres) F_ao_b = F_gcao_b
       call aim_matrix_to_blocks(D(1), nao, unres, D_ao_a, D_ao_b)
       call aim_matrix_to_blocks(S, nao, unres, snap%s_ao)
       call mat_init(T_ao_m, nao, nao)
       call II_get_kinetic(ls%lupri, ls%luerr, ls%setting, T_ao_m)
       call aim_matrix_to_blocks(T_ao_m, nao, unres, T_ao)
       call mat_free(T_ao_m)
       call mat_init(V_ao_m, nao, nao)
       call II_get_nucel_mat(ls%lupri, ls%luerr, ls%setting, V_ao_m)
       call aim_matrix_to_blocks(V_ao_m, nao, unres, V_ao)
       call mat_free(V_ao_m)
    end if
    call mat_free(Cmo)

    ! Spin-summed and spin-difference AO 1-RDMs
    if (unres) then
       snap%dm1_ao = D_ao_a + D_ao_b
       snap%dm1_spin_ao = D_ao_a - D_ao_b
    else
       snap%dm1_ao = 2.0_realk * D_ao_a
       snap%dm1_spin_ao = 0.0_realk
    end if

    ! Energies. The exported state is the SCF state; its energy and energy terms come from the record frozen
    ! at the end of the SCF (see aim_collect_scf_record), not from whatever E has become since.
    call aim_collect_scf_record(E(1), ls, snap)
    snap%e_nuc = ls%input%potnuc
    snap%e_kin = sum(snap%dm1_ao * T_ao)
    if (abs(snap%e_kin) > 1.0e-12_realk) then
       snap%virial = 1.0_realk - snap%e_total / snap%e_kin
    else
       snap%virial = 0.0_realk
    end if

    ! Electron counts and spin
    if (unres) then
       nocc_a = config%decomp%nocca
       nocc_b = config%decomp%noccb
    else
       nocc_a = config%decomp%nocc
       nocc_b = nocc_a
    end if
    snap%n_alpha = nocc_a
    snap%n_beta = nocc_b
    snap%n_elec = nocc_a + nocc_b
    snap%spin_mult = abs(nocc_a - nocc_b) + 1
    snap%net_charge = sum(snap%nuclear_charges) - real(snap%n_elec, realk)

    ! Verify canonical C_occ * C_occ^T vs D_ao; fall back to natural orbitals if non-canonical
    allocate(D_canon(nao, nao))
    allocate(C_keep_a(nao, nao), C_keep_b(nao, nao), occ_a(nao), occ_b(nao), eps_a(nao), eps_b(nao))

    d_err_a = 0.0_realk
    d_err_b = 0.0_realk
    use_canon_a = .false.
    if (nocc_a > 0 .and. nocc_a <= ndim) then
       call dgemm('N', 'T', nao, nao, nocc_a, 1.0_realk, C_ao_a(:,1:nocc_a), nao, &
            & C_ao_a(:,1:nocc_a), nao, 0.0_realk, D_canon, nao)
       d_err_a = maxval(abs(D_ao_a - D_canon))
       if (d_err_a < AIM_CANONICAL_TOLERANCE) use_canon_a = .true.
    else if (nocc_a == 0 .and. maxval(abs(D_ao_a)) < 1.0e-10_realk) then
       use_canon_a = .true.
    end if

    if (use_canon_a) then
       write(ls%lupri, '(4X,A,A,ES10.3)') 'AIM Exporter: ', merge('alpha orbitals', 'orbitals      ', unres) // &
            & ' are the canonical ones (eigenvectors of the final Fock matrix); max|D_canonical - D_SCF| = ', d_err_a
       nkeep_a = nocc_a
       if (nkeep_a > 0) then
          C_keep_a(:, 1:nkeep_a) = C_ao_a(:, 1:nkeep_a)
          occ_a(1:nkeep_a) = merge(1.0_realk, 2.0_realk, unres)
          eps_a(1:nkeep_a) = eival(1:nkeep_a)
       end if
    else
       write(ls%lupri, '(4X,A,A,ES10.3,A)') 'AIM Exporter: ', merge('alpha orbitals', 'orbitals      ', unres) // &
            & ' are the natural orbitals of the SCF density, rotated to semicanonical ones; the canonical density'// &
            & ' differs from it by ', d_err_a, ' (limit 5e-8).'
       call aim_build_natural_orbitals(nao, snap%s_ao, D_ao_a, F_ao_a, &
            & merge(1.0_realk, 2.0_realk, unres), nkeep_a, C_keep_a, occ_a, eps_a, ls%lupri)
    end if

    nkeep_b = 0
    if (unres) then
       use_canon_b = .false.
       if (nocc_b > 0 .and. nocc_b <= ndim) then
          call dgemm('N', 'T', nao, nao, nocc_b, 1.0_realk, C_ao_b(:,1:nocc_b), nao, &
               & C_ao_b(:,1:nocc_b), nao, 0.0_realk, D_canon, nao)
          d_err_b = maxval(abs(D_ao_b - D_canon))
          if (d_err_b < AIM_CANONICAL_TOLERANCE) use_canon_b = .true.
       else if (nocc_b == 0 .and. maxval(abs(D_ao_b)) < 1.0e-10_realk) then
          use_canon_b = .true.
       end if

       if (use_canon_b) then
          write(ls%lupri, '(4X,A,ES10.3)') 'AIM Exporter: beta orbitals are the canonical ones;'// &
            & ' max|D_canonical - D_SCF| = ', d_err_b
          nkeep_b = nocc_b
          if (nkeep_b > 0) then
             C_keep_b(:, 1:nkeep_b) = C_ao_b(:, 1:nkeep_b)
             occ_b(1:nkeep_b) = 1.0_realk
             eps_b(1:nkeep_b) = eival(ndim+1:ndim+nkeep_b)
          end if
       else
          write(ls%lupri, '(4X,A,ES10.3,A)') 'AIM Exporter: beta orbitals are the natural orbitals of the SCF density, '// &
               & 'rotated to semicanonical ones; the canonical density differs from it by ', d_err_b, ' (limit 5e-8).'
          call aim_build_natural_orbitals(nao, snap%s_ao, D_ao_b, F_ao_b, &
               & 1.0_realk, nkeep_b, C_keep_b, occ_b, eps_b, ls%lupri)
       end if
    end if

    nmo_tot = nkeep_a + nkeep_b
    snap%n_mo = nmo_tot
    allocate(snap%mo_occ(nmo_tot), snap%mo_energy(nmo_tot), snap%mo_spin(nmo_tot))
    allocate(snap%mo_prim(nprim, nmo_tot), C_ao_final(nao, nmo_tot))

    if (nkeep_a > 0) then
       snap%mo_occ(1:nkeep_a) = occ_a(1:nkeep_a)
       snap%mo_energy(1:nkeep_a) = eps_a(1:nkeep_a)
       snap%mo_spin(1:nkeep_a) = merge(1, 0, unres)
       C_ao_final(:, 1:nkeep_a) = C_keep_a(:, 1:nkeep_a)
    end if
    if (unres .and. nkeep_b > 0) then
       snap%mo_occ(nkeep_a+1:nmo_tot) = occ_b(1:nkeep_b)
       snap%mo_energy(nkeep_a+1:nmo_tot) = eps_b(1:nkeep_b)
       snap%mo_spin(nkeep_a+1:nmo_tot) = 2
       C_ao_final(:, nkeep_a+1:nmo_tot) = C_keep_b(:, 1:nkeep_b)
    end if

    ! Contract into primitive Cartesian MO coefficients: C_prim = T_prim_ao * C_ao
    if (nmo_tot > 0) then
       call dgemm('N', 'N', nprim, nmo_tot, nao, 1.0_realk, snap%t_prim_ao, nprim, &
            & C_ao_final, nao, 0.0_realk, snap%mo_prim, nprim)
    end if

    ! Verify that the exported orbital occupations and AO expansion reproduce
    ! the native solver's spin-summed AO 1-RDM before flattening it to primitives.
    allocate(C_occ_ao(nao, nmo_tot), D_recon_ao(nao, nao))
    do i = 1, nmo_tot
       C_occ_ao(:, i) = snap%mo_occ(i) * C_ao_final(:, i)
    end do
    call dgemm('N', 'T', nao, nao, nmo_tot, 1.0_realk, C_occ_ao, nao, &
         & C_ao_final, nao, 0.0_realk, D_recon_ao, nao)
    density_err = maxval(abs(D_recon_ao - snap%dm1_ao))
    write(ls%lupri, '(4X,A,ES12.4)') 'AIM Exporter: max|C_AO n C_AO^T - D_native| = ', density_err
    if (density_err > 1.0e-7_realk) then
       write(ls%lupri, '(4X,A)') 'ERROR: Exported AO density mismatch exceeded 1e-7!'
       call lsquit('AIM exported density mismatch against native solver density', ls%lupri)
    end if
    call aim_check_manifest_density(snap, D_recon_ao, T_ao + V_ao, ls%lupri)
    deallocate(C_occ_ao, D_recon_ao)

    ! Exact analytic overlap check: T^T S_prim T vs II_get_overlap, plus MO orthonormality
    allocate(S_prim(nprim, nprim), W_pa(nprim, nao), S_ao_calc(nao, nao))
    do i = 1, nprim
       do j = i, nprim
          tmp_v = aim_prim_pair_overlap( &
               & snap%atom_xyz(:, snap%prim_centers(i)), snap%prim_lxyz(:, i), snap%prim_exps(i), &
               & snap%atom_xyz(:, snap%prim_centers(j)), snap%prim_lxyz(:, j), snap%prim_exps(j))
          S_prim(i, j) = tmp_v
          S_prim(j, i) = tmp_v
       end do
    end do

    call dgemm('N', 'N', nprim, nao, nprim, 1.0_realk, S_prim, nprim, snap%t_prim_ao, nprim, 0.0_realk, W_pa, nprim)
    call dgemm('T', 'N', nao, nao, nprim, 1.0_realk, snap%t_prim_ao, nprim, W_pa, nprim, 0.0_realk, S_ao_calc, nao)
    ov_err = maxval(abs(S_ao_calc - snap%s_ao))
    write(ls%lupri, '(4X,A,ES12.4)') 'AIM Exporter: max|T^T S_prim T - S_ao| = ', ov_err
    if (ov_err > 1.0e-7_realk) then
       write(ls%lupri, '(4X,A)') 'ERROR: Primitive AO overlap mismatch exceeded 1e-7 in AIM exporter!'
       call lsquit('AIM primitive overlap mismatch against II_get_overlap', ls%lupri)
    end if

    if (nmo_tot > 0) then
       ortho_err = aim_check_mo_ortho(nprim, nkeep_a, S_prim, snap%mo_prim(:,1:max(1,nkeep_a)))
       if (unres .and. nkeep_b > 0) then
          ortho_err = max(ortho_err, aim_check_mo_ortho(nprim, nkeep_b, S_prim, snap%mo_prim(:,nkeep_a+1:nmo_tot)))
       end if
       write(ls%lupri, '(4X,A,ES12.4)') 'AIM Exporter: max|C_prim^T S_prim C_prim - I| = ', ortho_err
    end if

    snap%title = 'LSDalton AIM Wavefunction Export'
    if (.not. snap%scf_converged) snap%title = trim(snap%title) // ' (SCF NOT CONVERGED)'
    ! Kohn-Sham orbitals give a determinant whose exchange is not the exchange of the functional: AIM must not
    ! build a pair density from them, so the export carries the KS tags and the functional name.
    snap%is_ks = config%solver%do_dft .or. ls%setting%do_dft
    if (snap%is_ks) then
       func_str = adjustl(ls%input%dalton%DFT%DFTfuncObject(dftfunc_Default))
       if (len_trim(func_str) == 0) func_str = 'DFT'
       write(snap%model, '(A,1X,A)') merge('UKS', 'RKS', unres), trim(func_str(1:80))
       call aim_sanitize_text(func_str)
       snap%xc_functional = trim(func_str)
       write(ls%lupri, '(4X,A,A,A)') 'AIM Exporter: Kohn-Sham state (functional ', trim(snap%xc_functional), &
            & '): the export is tagged pair-density-unavailable; no basin interaction energies can be formed.'
    else
       snap%model = merge('UHF', 'RHF', unres)
    end if
    call aim_collect_approximations(ls, snap)

    deallocate(S_prim, W_pa, S_ao_calc, C_ao_final, D_canon)
    deallocate(C_keep_a, C_keep_b, occ_a, occ_b, eps_a, eps_b)
    deallocate(T_ao, V_ao, D_ao_a, D_ao_b, F_ao_a, F_ao_b, C_ao_a, C_ao_b)
    deallocate(C_gcao_a, C_gcao_b, F_gcao_a, F_gcao_b, eival)
  end subroutine aim_extract_wfn_data

  subroutine aim_project_fock_from_mo(nao, nmo, S_ao, C_ao, eps, F_ao)
    integer, intent(in) :: nao, nmo
    real(realk), intent(in) :: S_ao(nao, nao), C_ao(nao, nmo), eps(nmo)
    real(realk), intent(out) :: F_ao(nao, nao)
    real(realk), allocatable :: SC(:,:), SCe(:,:)
    integer :: i, k
    allocate(SC(nao, nmo), SCe(nao, nmo))
    call dgemm('N', 'N', nao, nmo, nao, 1.0_realk, S_ao, nao, C_ao, nao, 0.0_realk, SC, nao)
    do k = 1, nmo
       do i = 1, nao
          SCe(i, k) = SC(i, k) * eps(k)
       end do
    end do
    call dgemm('N', 'T', nao, nao, nmo, 1.0_realk, SCe, nao, SC, nao, 0.0_realk, F_ao, nao)
    deallocate(SC, SCe)
  end subroutine aim_project_fock_from_mo

  real(realk) function aim_check_mo_ortho(nprim, nmo, S_prim, C_prim) result(err)
    integer, intent(in) :: nprim, nmo
    real(realk), intent(in) :: S_prim(nprim, nprim), C_prim(nprim, nmo)
    real(realk), allocatable :: W(:,:), M(:,:)
    integer :: i
    err = 0.0_realk
    if (nmo <= 0) return
    allocate(W(nprim, nmo), M(nmo, nmo))
    call dgemm('N', 'N', nprim, nmo, nprim, 1.0_realk, S_prim, nprim, C_prim, nprim, 0.0_realk, W, nprim)
    call dgemm('T', 'N', nmo, nmo, nprim, 1.0_realk, C_prim, nprim, W, nprim, 0.0_realk, M, nmo)
    do i = 1, nmo
       M(i, i) = M(i, i) - 1.0_realk
    end do
    err = maxval(abs(M))
    deallocate(W, M)
  end function aim_check_mo_ortho

  subroutine aim_free_snapshot(snap)
    type(aim_wfn_snapshot), intent(inout) :: snap
    if (allocated(snap%atom_names)) deallocate(snap%atom_names)
    if (allocated(snap%atomic_z)) deallocate(snap%atomic_z)
    if (allocated(snap%nuclear_charges)) deallocate(snap%nuclear_charges)
    if (allocated(snap%atom_xyz)) deallocate(snap%atom_xyz)
    if (allocated(snap%prim_centers)) deallocate(snap%prim_centers)
    if (allocated(snap%prim_types)) deallocate(snap%prim_types)
    if (allocated(snap%prim_lxyz)) deallocate(snap%prim_lxyz)
    if (allocated(snap%prim_exps)) deallocate(snap%prim_exps)
    if (allocated(snap%basis_shell_centers_1based)) deallocate(snap%basis_shell_centers_1based)
    if (allocated(snap%basis_shell_l)) deallocate(snap%basis_shell_l)
    if (allocated(snap%basis_shell_cart)) deallocate(snap%basis_shell_cart)
    if (allocated(snap%basis_shell_group)) deallocate(snap%basis_shell_group)
    if (allocated(snap%basis_shell_coeffs_normalized)) deallocate(snap%basis_shell_coeffs_normalized)
    if (allocated(snap%basis_shell_prim_off)) deallocate(snap%basis_shell_prim_off)
    if (allocated(snap%basis_shell_exps)) deallocate(snap%basis_shell_exps)
    if (allocated(snap%basis_shell_coeffs)) deallocate(snap%basis_shell_coeffs)
    if (allocated(snap%mo_occ)) deallocate(snap%mo_occ)
    if (allocated(snap%mo_energy)) deallocate(snap%mo_energy)
    if (allocated(snap%mo_spin)) deallocate(snap%mo_spin)
    if (allocated(snap%mo_prim)) deallocate(snap%mo_prim)
    if (allocated(snap%s_ao)) deallocate(snap%s_ao)
    if (allocated(snap%t_prim_ao)) deallocate(snap%t_prim_ao)
    if (allocated(snap%dm1_ao)) deallocate(snap%dm1_ao)
    if (allocated(snap%dm1_spin_ao)) deallocate(snap%dm1_spin_ao)
    snap%n_atoms = 0
    snap%n_ao = 0
    snap%n_prims = 0
    snap%n_basis_shell_records = 0
    snap%n_basis_shell_primitives = 0
    snap%n_mo = 0
  end subroutine aim_free_snapshot

  subroutine aim_write_wfx_file(snap, filepath, lupri)
    type(aim_wfn_snapshot), intent(in) :: snap
    character(len=*), intent(in) :: filepath
    integer, intent(in) :: lupri
    integer :: iu, i, j, col, idx, n_shell_prim
    character(len=24) :: spin_lbl

    iu = -1
    call lsopen(iu, trim(filepath), 'UNKNOWN', 'FORMATTED')

    write(iu, '(A)') '<Title>'
    write(iu, '(A)') ' ' // trim(snap%title)
    write(iu, '(A)') '</Title>'

    write(iu, '(A)') '<Keywords>'
    write(iu, '(A)') ' GTO'
    write(iu, '(A)') '</Keywords>'

    write(iu, '(A)') '<AIM Extended WFX Version>'
    write(iu, '(A)') ' 3.0'
    write(iu, '(A)') '</AIM Extended WFX Version>'

    write(iu, '(A)') '<Number of Nuclei>'
    write(iu, '(1X,I0)') snap%n_atoms
    write(iu, '(A)') '</Number of Nuclei>'

    write(iu, '(A)') '<Number of Occupied Molecular Orbitals>'
    write(iu, '(1X,I0)') snap%n_mo
    write(iu, '(A)') '</Number of Occupied Molecular Orbitals>'

    write(iu, '(A)') '<Number of Perturbations>'
    write(iu, '(1X,I0)') 0
    write(iu, '(A)') '</Number of Perturbations>'

    write(iu, '(A)') '<Net Charge>'
    write(iu, '(1X,ES23.15E3)') snap%net_charge
    write(iu, '(A)') '</Net Charge>'

    write(iu, '(A)') '<Number of Electrons>'
    write(iu, '(1X,I0)') snap%n_elec
    write(iu, '(A)') '</Number of Electrons>'

    write(iu, '(A)') '<Number of Alpha Electrons>'
    write(iu, '(1X,I0)') snap%n_alpha
    write(iu, '(A)') '</Number of Alpha Electrons>'

    write(iu, '(A)') '<Number of Beta Electrons>'
    write(iu, '(1X,I0)') snap%n_beta
    write(iu, '(A)') '</Number of Beta Electrons>'

    write(iu, '(A)') '<Electronic Spin Multiplicity>'
    write(iu, '(1X,I0)') snap%spin_mult
    write(iu, '(A)') '</Electronic Spin Multiplicity>'

    write(iu, '(A)') '<Number of Core Electrons>'
    write(iu, '(1X,I0)') 0
    write(iu, '(A)') '</Number of Core Electrons>'

    write(iu, '(A)') '<Number of Primitives>'
    write(iu, '(1X,I0)') snap%n_prims
    write(iu, '(A)') '</Number of Primitives>'

    write(iu, '(A)') '<Nuclear Names>'
    do i = 1, snap%n_atoms
       write(iu, '(1X,A)') trim(snap%atom_names(i))
    end do
    write(iu, '(A)') '</Nuclear Names>'

    write(iu, '(A)') '<Atomic Numbers>'
    do i = 1, snap%n_atoms
       write(iu, '(1X,I0)') snap%atomic_z(i)
    end do
    write(iu, '(A)') '</Atomic Numbers>'

    write(iu, '(A)') '<Nuclear Charges>'
    do i = 1, snap%n_atoms
       write(iu, '(1X,ES23.15E3)') snap%nuclear_charges(i)
    end do
    write(iu, '(A)') '</Nuclear Charges>'

    write(iu, '(A)') '<Nuclear Cartesian Coordinates>'
    do i = 1, snap%n_atoms
       write(iu, '(3(1X,ES23.15E3))') snap%atom_xyz(1, i), snap%atom_xyz(2, i), snap%atom_xyz(3, i)
    end do
    write(iu, '(A)') '</Nuclear Cartesian Coordinates>'

    write(iu, '(A)') '<Primitive Centers>'
    do i = 1, snap%n_prims, 10
       write(iu, '(10(1X,I0))') (snap%prim_centers(j), j = i, min(i + 9, snap%n_prims))
    end do
    write(iu, '(A)') '</Primitive Centers>'

    write(iu, '(A)') '<Primitive Types>'
    do i = 1, snap%n_prims, 10
       write(iu, '(10(1X,I0))') (snap%prim_types(j), j = i, min(i + 9, snap%n_prims))
    end do
    write(iu, '(A)') '</Primitive Types>'

    if (snap%max_l >= 5) then
       write(iu, '(A)') '<Primitive Exponents Lx Ly Lz>'
       do i = 1, snap%n_prims
          write(iu, '(3(1X,I0))') snap%prim_lxyz(1, i), snap%prim_lxyz(2, i), snap%prim_lxyz(3, i)
       end do
       write(iu, '(A)') '</Primitive Exponents Lx Ly Lz>'
    end if

    write(iu, '(A)') '<Primitive Exponents>'
    do i = 1, snap%n_prims, 5
       write(iu, '(5(1X,ES23.15E3))') (snap%prim_exps(j), j = i, min(i + 4, snap%n_prims))
    end do
    write(iu, '(A)') '</Primitive Exponents>'

    if (snap%n_basis_shell_records > 0) then
       write(iu, '(A)') '<AIM Basis Shell Record Count>'
       write(iu, '(1X,I0)') snap%n_basis_shell_records
       write(iu, '(A)') '</AIM Basis Shell Record Count>'

       write(iu, '(A)') '<AIM Basis Shell Records>'
       do i = 1, snap%n_basis_shell_records
          n_shell_prim = snap%basis_shell_prim_off(i + 1) - snap%basis_shell_prim_off(i)
          write(iu, '(6(1X,I0))') snap%basis_shell_centers_1based(i), snap%basis_shell_l(i), &
               snap%basis_shell_cart(i), snap%basis_shell_group(i), &
               snap%basis_shell_coeffs_normalized(i), n_shell_prim
       end do
       write(iu, '(A)') '</AIM Basis Shell Records>'

       write(iu, '(A)') '<AIM Basis Shell Primitive Offsets>'
       do i = 1, snap%n_basis_shell_records + 1, 8
          write(iu, '(8(1X,I0))') &
               (snap%basis_shell_prim_off(j), j = i, min(i + 7, snap%n_basis_shell_records + 1))
       end do
       write(iu, '(A)') '</AIM Basis Shell Primitive Offsets>'

       write(iu, '(A)') '<AIM Basis Shell Primitive Exponents>'
       do i = 1, snap%n_basis_shell_primitives, 5
          write(iu, '(5(1X,ES23.15E3))') &
               (snap%basis_shell_exps(j), j = i, min(i + 4, snap%n_basis_shell_primitives))
       end do
       write(iu, '(A)') '</AIM Basis Shell Primitive Exponents>'

       write(iu, '(A)') '<AIM Basis Shell Contraction Coefficients>'
       do i = 1, snap%n_basis_shell_primitives, 5
          write(iu, '(5(1X,ES23.15E3))') &
               (snap%basis_shell_coeffs(j), j = i, min(i + 4, snap%n_basis_shell_primitives))
       end do
       write(iu, '(A)') '</AIM Basis Shell Contraction Coefficients>'
    end if

    write(iu, '(A)') '<Molecular Orbital Occupation Numbers>'
    do i = 1, snap%n_mo
       write(iu, '(1X,ES23.15E3)') snap%mo_occ(i)
    end do
    write(iu, '(A)') '</Molecular Orbital Occupation Numbers>'

    write(iu, '(A)') '<Molecular Orbital Energies>'
    do i = 1, snap%n_mo
       write(iu, '(1X,ES23.15E3)') snap%mo_energy(i)
    end do
    write(iu, '(A)') '</Molecular Orbital Energies>'

    write(iu, '(A)') '<Molecular Orbital Spin Types>'
    do i = 1, snap%n_mo
       if (snap%mo_spin(i) == 1) then
          spin_lbl = 'Alpha'
       else if (snap%mo_spin(i) == 2) then
          spin_lbl = 'Beta'
       else
          spin_lbl = 'Alpha and Beta'
       end if
       write(iu, '(1X,A)') trim(spin_lbl)
    end do
    write(iu, '(A)') '</Molecular Orbital Spin Types>'

    write(iu, '(A)') '<Molecular Orbital Primitive Coefficients>'
    do idx = 1, snap%n_mo
       write(iu, '(A)') '<MO Number>'
       write(iu, '(1X,I0)') idx
       write(iu, '(A)') '</MO Number>'
       do i = 1, snap%n_prims, 5
          write(iu, '(5(1X,ES23.15E3))') (snap%mo_prim(col, idx), col = i, min(i + 4, snap%n_prims))
       end do
    end do
    write(iu, '(A)') '</Molecular Orbital Primitive Coefficients>'

    write(iu, '(A)') '<Energy = T + Vne + Vee + Vnn>'
    write(iu, '(1X,ES23.15E3)') snap%e_total
    write(iu, '(A)') '</Energy = T + Vne + Vee + Vnn>'

    write(iu, '(A)') '<Virial Ratio (-V/T)>'
    write(iu, '(1X,ES23.15E3)') snap%virial
    write(iu, '(A)') '</Virial Ratio (-V/T)>'

    write(iu, '(A)') '<Model>'
    write(iu, '(1X,A)') trim(snap%model)
    write(iu, '(A)') '</Model>'

    ! Kohn-Sham orbitals: AIM must not form a pair density from them (see aim_extract_wfn_data).
    if (snap%is_ks) then
       write(iu, '(A)') '<AIM Exchange-Correlation Functional>'
       write(iu, '(1X,A)') trim(snap%xc_functional)
       write(iu, '(A)') '</AIM Exchange-Correlation Functional>'
       write(iu, '(A)') '<AIM Pair Density Unavailable>'
       write(iu, '(A)') ' 1'
       write(iu, '(A)') '</AIM Pair Density Unavailable>'
    end if

    ! Approximations of the two-electron operator, one block each (absent: exact).
    do i = 1, snap%n_approx
       write(iu, '(A)') '<AIM Two-Electron Approximation>'
       write(iu, '(1X,A,1X,A)') 'COMPONENT', trim(snap%approx_component(i))
       write(iu, '(1X,A,1X,A)') 'METHOD', trim(snap%approx_method(i))
       write(iu, '(1X,A,1X,A)') 'AUXILIARY_BASIS', trim(snap%approx_aux(i))
       write(iu, '(1X,A,1X,I0)') 'ROBUST', snap%approx_robust(i)
       write(iu, '(A)') '</AIM Two-Electron Approximation>'
    end do

    ! Native energy terms of the exported SCF energy, written only when they add up to it.
    if (snap%has_manifest) then
       write(iu, '(A)') '<AIM Native Energy Terms>'
       write(iu, '(A)') ' STATE SCF'
       write(iu, '(A)') ' IDENTITY ' // ET_IDENTITY
       do i = 1, ET_NTERMS
          write(iu, '(1X,A,1X,ES24.16)') trim(ET_NAMES(i)), snap%manifest_values(i)
       end do
       write(iu, '(A)') '</AIM Native Energy Terms>'
    end if

    write(iu, '(A)') '<End of WFX File>'

    call lsclose(iu, 'KEEP')
    write(lupri, '(4X,A,A)') 'AIM Exporter: Wrote WFX file -> ', trim(filepath)
  end subroutine aim_write_wfx_file

  subroutine aim_str_to_c(fstr, cbuf)
    character(len=*), intent(in) :: fstr
    character(kind=c_char), allocatable, intent(out) :: cbuf(:)
    integer :: i, L
    L = len_trim(fstr)
    allocate(cbuf(L + 1))
    do i = 1, L
       cbuf(i) = fstr(i:i)
    end do
    cbuf(L + 1) = c_null_char
  end subroutine aim_str_to_c

  !> Copy fstr into slot idx (1-based) of a C buffer of fixed-width, NUL-terminated fields.
  subroutine aim_put_fixed(buf, stride, idx, fstr)
    character(kind=c_char), intent(inout) :: buf(*)
    integer, intent(in) :: stride, idx
    character(len=*), intent(in) :: fstr
    integer :: j, L
    L = min(stride - 1, len_trim(fstr))
    do j = 1, L
       buf((idx - 1) * stride + j) = fstr(j:j)
    end do
    buf((idx - 1) * stride + L + 1) = c_null_char
  end subroutine aim_put_fixed

  subroutine aim_write_h5_file(snap, filepath, wfx_path_opt, lupri)
    type(aim_wfn_snapshot), intent(in) :: snap
    character(len=*), intent(in) :: filepath, wfx_path_opt
    integer, intent(in) :: lupri
#ifdef VAR_AIM_H5
    character(kind=c_char), allocatable :: c_path(:), c_title(:), c_model(:)
    character(kind=c_char), allocatable :: names_fixed(:), raw_wfx(:)
    real(c_double), allocatable :: z_f64(:), q_f64(:), xyz_f64(:,:), pexp_f64(:)
    real(c_double), allocatable :: occ_f64(:), ene_f64(:), mop_f64(:,:), tpa_f64(:,:)
    real(c_double), allocatable :: shell_exps_f64(:), shell_coeffs_f64(:)
    real(c_double), allocatable :: s_f64(:,:), d1_f64(:,:), d1s_f64(:,:)
    integer(c_int32_t), allocatable :: pct_32(:), ptyp_32(:), lxyz_32(:,:), mspin_32(:)
    integer(c_int32_t), allocatable :: shell_ctr_32(:), shell_l_32(:), shell_cart_32(:), shell_group_32(:)
    integer(c_int32_t), allocatable :: shell_norm_32(:), shell_off_32(:)
    character(kind=c_char), allocatable :: c_xc(:), c_state(:), c_identity(:), term_names_c(:)
    character(kind=c_char), allocatable :: app_comp_c(:), app_meth_c(:), app_aux_c(:)
    real(c_double) :: term_vals_c(ET_NTERMS)
    integer(c_int32_t) :: app_rob_c(AIM_MAX_APPROX), n_terms_c
    integer(c_int32_t) :: rc
    integer(c_int64_t) :: raw_len
    logical :: wfx_exists
    integer :: i, j, k, L, iu, fsize, ios

    call aim_str_to_c(filepath, c_path)
    call aim_str_to_c(snap%title, c_title)
    call aim_str_to_c(snap%model, c_model)
    if (snap%is_ks) then
       call aim_str_to_c(snap%xc_functional, c_xc)
    else
       call aim_str_to_c('', c_xc)
    end if
    call aim_str_to_c('SCF', c_state)
    call aim_str_to_c(ET_IDENTITY, c_identity)

    ! Energy-term manifest: names in 32-byte fixed fields, as the AIM-H5 reader expects.
    allocate(term_names_c(32 * ET_NTERMS))
    term_names_c = c_null_char
    term_vals_c = 0.0_c_double
    n_terms_c = 0_c_int32_t
    if (snap%has_manifest) then
       n_terms_c = int(ET_NTERMS, c_int32_t)
       do i = 1, ET_NTERMS
          call aim_put_fixed(term_names_c, 32, i, trim(ET_NAMES(i)))
          term_vals_c(i) = real(snap%manifest_values(i), c_double)
       end do
    end if

    ! Declared approximations of the two-electron operator (component 12, method 24, auxiliary basis 160 characters).
    allocate(app_comp_c(16 * AIM_MAX_APPROX), app_meth_c(32 * AIM_MAX_APPROX), app_aux_c(192 * AIM_MAX_APPROX))
    app_comp_c = c_null_char
    app_meth_c = c_null_char
    app_aux_c = c_null_char
    app_rob_c = 0_c_int32_t
    do i = 1, snap%n_approx
       call aim_put_fixed(app_comp_c, 16, i, trim(snap%approx_component(i)))
       call aim_put_fixed(app_meth_c, 32, i, trim(snap%approx_method(i)))
       call aim_put_fixed(app_aux_c, 192, i, trim(snap%approx_aux(i)))
       app_rob_c(i) = int(snap%approx_robust(i), c_int32_t)
    end do

    allocate(names_fixed(8 * snap%n_atoms))
    names_fixed = c_null_char
    do i = 1, snap%n_atoms
       L = min(7, len_trim(snap%atom_names(i)))
       do j = 1, L
          names_fixed((i - 1) * 8 + j) = snap%atom_names(i)(j:j)
       end do
    end do

    allocate(z_f64(snap%n_atoms), q_f64(snap%n_atoms), xyz_f64(3, snap%n_atoms))
    do i = 1, snap%n_atoms
       z_f64(i) = real(snap%atomic_z(i), c_double)
       q_f64(i) = real(snap%nuclear_charges(i), c_double)
       xyz_f64(1:3, i) = real(snap%atom_xyz(1:3, i), c_double)
    end do

    allocate(pct_32(snap%n_prims), ptyp_32(snap%n_prims), lxyz_32(3, snap%n_prims), pexp_f64(snap%n_prims))
    do i = 1, snap%n_prims
       pct_32(i) = int(snap%prim_centers(i), c_int32_t)
       ptyp_32(i) = int(snap%prim_types(i), c_int32_t)
       lxyz_32(1:3, i) = int(snap%prim_lxyz(1:3, i), c_int32_t)
       pexp_f64(i) = real(snap%prim_exps(i), c_double)
    end do

    allocate(occ_f64(snap%n_mo), ene_f64(snap%n_mo), mspin_32(snap%n_mo))
    allocate(mop_f64(snap%n_prims, snap%n_mo))
    do i = 1, snap%n_mo
       occ_f64(i) = real(snap%mo_occ(i), c_double)
       ene_f64(i) = real(snap%mo_energy(i), c_double)
       mspin_32(i) = int(snap%mo_spin(i), c_int32_t)
       mop_f64(:, i) = real(snap%mo_prim(:, i), c_double)
    end do

    allocate(tpa_f64(snap%n_prims, snap%n_ao))
    allocate(s_f64(snap%n_ao, snap%n_ao), d1_f64(snap%n_ao, snap%n_ao), d1s_f64(snap%n_ao, snap%n_ao))
    do j = 1, snap%n_ao
       do k = 1, snap%n_prims
          tpa_f64(k, j) = real(snap%t_prim_ao(k, j), c_double)
       end do
       do k = 1, snap%n_ao
          s_f64(k, j) = real(snap%s_ao(k, j), c_double)
          d1_f64(k, j) = real(snap%dm1_ao(k, j), c_double)
          d1s_f64(k, j) = real(snap%dm1_spin_ao(k, j), c_double)
       end do
    end do

    allocate(shell_ctr_32(max(1, snap%n_basis_shell_records)), &
         shell_l_32(max(1, snap%n_basis_shell_records)), shell_cart_32(max(1, snap%n_basis_shell_records)), &
         shell_group_32(max(1, snap%n_basis_shell_records)), shell_norm_32(max(1, snap%n_basis_shell_records)), &
         shell_off_32(max(1, snap%n_basis_shell_records + 1)))
    allocate(shell_exps_f64(max(1, snap%n_basis_shell_primitives)), &
         shell_coeffs_f64(max(1, snap%n_basis_shell_primitives)))
    shell_ctr_32 = 0_c_int32_t
    shell_l_32 = 0_c_int32_t
    shell_cart_32 = 0_c_int32_t
    shell_group_32 = 0_c_int32_t
    shell_norm_32 = 0_c_int32_t
    shell_off_32 = 0_c_int32_t
    shell_exps_f64 = 0.0_c_double
    shell_coeffs_f64 = 0.0_c_double
    do i = 1, snap%n_basis_shell_records
       shell_ctr_32(i) = int(snap%basis_shell_centers_1based(i), c_int32_t)
       shell_l_32(i) = int(snap%basis_shell_l(i), c_int32_t)
       shell_cart_32(i) = int(snap%basis_shell_cart(i), c_int32_t)
       shell_group_32(i) = int(snap%basis_shell_group(i), c_int32_t)
       shell_norm_32(i) = int(snap%basis_shell_coeffs_normalized(i), c_int32_t)
    end do
    do i = 1, snap%n_basis_shell_records + 1
       shell_off_32(i) = int(snap%basis_shell_prim_off(i), c_int32_t)
    end do
    do i = 1, snap%n_basis_shell_primitives
       shell_exps_f64(i) = real(snap%basis_shell_exps(i), c_double)
       shell_coeffs_f64(i) = real(snap%basis_shell_coeffs(i), c_double)
    end do

    raw_len = 0_c_int64_t
    if (len_trim(wfx_path_opt) > 0) then
       inquire(file=trim(wfx_path_opt), exist=wfx_exists, size=fsize)
       if (wfx_exists .and. fsize > 0) then
          allocate(raw_wfx(fsize))
          open(newunit=iu, file=trim(wfx_path_opt), access='stream', form='unformatted', &
               & status='old', action='read', iostat=ios)
          if (ios == 0) then
             read(iu, iostat=ios) raw_wfx
             close(iu)
             if (ios == 0) raw_len = int(fsize, c_int64_t)
          end if
       end if
    end if
    if (.not. allocated(raw_wfx)) then
       allocate(raw_wfx(1))
       raw_wfx(1) = c_null_char
    end if

    rc = lsdalton_aim_write_h5_c( &
         c_path, c_title, c_model, &
         int(snap%n_atoms, c_int32_t), int(snap%n_ao, c_int32_t), &
         int(snap%n_prims, c_int32_t), int(snap%n_mo, c_int32_t), &
         int(snap%n_elec, c_int32_t), int(snap%n_alpha, c_int32_t), &
         int(snap%n_beta, c_int32_t), int(snap%spin_mult, c_int32_t), &
         int(merge(1, 0, snap%is_unrestricted), c_int32_t), &
         real(snap%net_charge, c_double), real(snap%e_total, c_double), &
         real(snap%e_nuc, c_double), real(snap%e_kin, c_double), real(snap%virial, c_double), &
         z_f64, q_f64, xyz_f64, names_fixed, &
         pct_32, ptyp_32, lxyz_32, pexp_f64, &
         occ_f64, ene_f64, mspin_32, mop_f64, tpa_f64, s_f64, d1_f64, d1s_f64, &
         int(snap%n_basis_shell_records, c_int32_t), int(snap%n_basis_shell_primitives, c_int32_t), &
         shell_ctr_32, shell_l_32, shell_cart_32, shell_group_32, shell_norm_32, shell_off_32, &
         shell_exps_f64, shell_coeffs_f64, &
         raw_wfx, raw_len, &
         int(merge(1, 0, snap%is_ks), c_int32_t), c_xc, n_terms_c, c_state, c_identity, term_names_c, &
         term_vals_c, int(snap%n_approx, c_int32_t), app_comp_c, app_meth_c, app_aux_c, app_rob_c)

    if (rc /= 0_c_int32_t) then
       write(lupri, '(4X,A,I0)') 'WARNING: AIM HDF5 export failed with code ', int(rc)
    else
       write(lupri, '(4X,A,A)') 'AIM Exporter: Wrote AIM HDF5 file -> ', trim(filepath)
    end if

    deallocate(c_path, c_title, c_model, names_fixed, raw_wfx)
    deallocate(c_xc, c_state, c_identity, term_names_c, app_comp_c, app_meth_c, app_aux_c)
    deallocate(z_f64, q_f64, xyz_f64, pexp_f64, occ_f64, ene_f64, mop_f64, tpa_f64)
    deallocate(s_f64, d1_f64, d1s_f64, pct_32, ptyp_32, lxyz_32, mspin_32)
    deallocate(shell_ctr_32, shell_l_32, shell_cart_32, shell_group_32, shell_norm_32, shell_off_32)
    deallocate(shell_exps_f64, shell_coeffs_f64)
#else
    write(lupri, '(4X,A,A)') 'WARNING: AIM HDF5 disabled at configure time, skipping ', trim(filepath)
#endif
  end subroutine aim_write_h5_file

  !> What the job asks of the AIM export: the **AIM section of the input and the LSDALTON_* environment variables.
  subroutine aim_requests(env_dir, has_env_dir, env_stem, has_env_stem, want_wfx, want_h5, want_direct)
    character(len=*), intent(out) :: env_dir, env_stem
    logical, intent(out) :: has_env_dir, has_env_stem, want_wfx, want_h5, want_direct
    logical :: env_wfx, env_h5, env_direct

    call aim_env_value('LSDALTON_AIM_EXPORT_DIR', env_dir, has_env_dir)
    call aim_env_value('LSDALTON_AIM_EXPORT_STEM', env_stem, has_env_stem)
    env_wfx = aim_env_truthy('LSDALTON_EXPORT_WFX')
    env_h5 = aim_env_truthy('LSDALTON_EXPORT_AIMH5')
    env_direct = aim_env_truthy('LSDALTON_AIM_DIRECT')

    want_wfx = (aim_job_opts%enabled .and. aim_job_opts%write_wfx) .or. has_env_dir .or. env_wfx
    want_h5 = (aim_job_opts%enabled .and. aim_job_opts%write_h5) .or. has_env_dir .or. env_h5
    want_direct = (aim_job_opts%enabled .and. aim_job_opts%run_direct) .or. env_direct
  end subroutine aim_requests

  !> Called before the SCF. An export that would be refused afterwards is refused now, before the SCF is spent on it.
  subroutine aim_precheck(ls, config)
    type(lsitem), intent(in) :: ls
    type(ConfigItem), intent(in) :: config
    character(len=AIM_MAX_PATH) :: env_dir, env_stem
    logical :: has_env_dir, has_env_stem, want_wfx, want_h5, want_direct

    call aim_requests(env_dir, has_env_dir, env_stem, has_env_stem, want_wfx, want_h5, want_direct)
    if (.not. want_wfx .and. .not. want_h5 .and. .not. want_direct) return
    call aim_refuse_unsupported(ls, config)
  end subroutine aim_precheck

  subroutine aim_post_run_hook(E, config, F, D, S, ls)
    real(realk), intent(in) :: E(1)
    type(ConfigItem), intent(in) :: config
    type(Matrix), intent(in) :: F(1), D(1), S
    type(lsitem), intent(inout) :: ls

    type(aim_wfn_snapshot) :: snap
    character(len=AIM_MAX_PATH) :: env_dir, env_stem, out_dir, stem, wfx_path, h5_path
    logical :: has_env_dir, has_env_stem, want_wfx, want_h5, want_direct

    call aim_requests(env_dir, has_env_dir, env_stem, has_env_stem, want_wfx, want_h5, want_direct)
    if (.not. want_wfx .and. .not. want_h5 .and. .not. want_direct) return

    out_dir = trim(aim_job_opts%output_dir)
    if (len_trim(out_dir) == 0 .and. has_env_dir) out_dir = trim(env_dir)

    stem = trim(aim_job_opts%output_stem)
    if (len_trim(stem) == 0 .and. has_env_stem) stem = trim(env_stem)
    if (len_trim(stem) == 0) stem = 'LSDALTON'

    call aim_refuse_unsupported(ls, config)
    call aim_extract_wfn_data(E, config, F, D, S, ls, snap)

    if (len_trim(out_dir) > 0) then
       wfx_path = trim(out_dir) // '/' // trim(stem) // '.wfx'
       h5_path = trim(out_dir) // '/' // trim(stem) // '.aimh5'
    else
       wfx_path = trim(stem) // '.wfx'
       h5_path = trim(stem) // '.aimh5'
    end if

    if (want_wfx) then
       call aim_write_wfx_file(snap, trim(wfx_path), ls%lupri)
    end if
    if (want_h5) then
       if (want_wfx) then
          call aim_write_h5_file(snap, trim(h5_path), trim(wfx_path), ls%lupri)
       else
          call aim_write_h5_file(snap, trim(h5_path), '', ls%lupri)
       end if
    end if
    if (want_direct) then
#ifdef VAR_AIM_DIRECT
       if (.not. want_h5) h5_path = ''
       call aim_direct_integrate( &
            snap%n_atoms, snap%atom_names, snap%atomic_z, snap%nuclear_charges, snap%atom_xyz, &
            snap%n_prims, snap%prim_centers, snap%prim_types, snap%prim_lxyz, snap%prim_exps, &
            snap%n_mo, snap%mo_occ, snap%mo_prim, &
            snap%n_basis_shell_records, snap%n_basis_shell_primitives, &
            snap%basis_shell_centers_1based, snap%basis_shell_l, snap%basis_shell_cart, &
            snap%basis_shell_group, snap%basis_shell_coeffs_normalized, snap%basis_shell_prim_off, &
            snap%basis_shell_exps, snap%basis_shell_coeffs, &
            trim(h5_path), ls%lupri)
#else
       write(ls%lupri, '(4X,A)') 'WARNING: .DIRECT requested, but LSDalton was built with AIM_DIRECT=OFF.'
#endif
    end if
    call aim_free_snapshot(snap)
  end subroutine aim_post_run_hook

end module lsdalton_aim_wfx
