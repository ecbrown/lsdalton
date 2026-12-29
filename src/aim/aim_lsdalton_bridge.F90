! Copyright (C) 2026 Eric C. Brown
!> @file
!> Optional direct libaim 0.0.2 C17 Fortran bridge (AIM_DIRECT=ON).
module aim_lsdalton_bridge
  use, intrinsic :: iso_c_binding, only: c_char, c_double, c_int32_t, c_null_char
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  use precision
  implicit none

  private
  public :: aim_direct_integrate

  !> aim status code of an integration that returned raw, unconverged results (enum aim_status in aim.h).
  integer(c_int32_t), parameter :: AIM_ERR_CONVERGE = -6_c_int32_t
  !> Status of aim_host_basins.c when a nucleus has no density maximum of its own.
  integer(c_int32_t), parameter :: AIM_HOST_REFUSED = -101_c_int32_t

#ifdef VAR_AIM_DIRECT
  interface
     integer(c_int32_t) function lsdalton_aim_run_direct_c( &
          n_atoms, atomic_number, nuclear_charges, atom_xyz, n_prims, &
          prim_centers_1based, prim_types, prim_lxyz, prim_exps, &
          n_mo, mo_occ, mo_prim, n_basis_shell_records, n_basis_shell_primitives, &
          basis_shell_centers_1based, basis_shell_l, basis_shell_cart, basis_shell_group, &
          basis_shell_coeffs_normalized, basis_shell_prim_off, basis_shell_exps, basis_shell_coeffs, &
          n_threads, h5_path_opt, &
          counts_nbrc_out4, euler_out, sum_N_out, closure_residual_out, &
          max_abs_L_out, n_unconverged_out, row_capacity, n_rows_out, row_atom_out, row_center_out, &
          out_N, out_q, out_G, out_L, out_vol, nucleus_gap_out) &
          bind(C, name='lsdalton_aim_run_direct')
       import :: c_char, c_double, c_int32_t
       integer(c_int32_t), value :: n_atoms, n_prims, n_mo, n_threads
       integer(c_int32_t), value :: n_basis_shell_records, n_basis_shell_primitives, row_capacity
       integer(c_int32_t), intent(in) :: atomic_number(*)
       real(c_double), intent(in) :: nuclear_charges(*), atom_xyz(*), prim_exps(*)
       real(c_double), intent(in) :: mo_occ(*), mo_prim(*)
       integer(c_int32_t), intent(in) :: prim_centers_1based(*), prim_types(*), prim_lxyz(*)
       integer(c_int32_t), intent(in) :: basis_shell_centers_1based(*), basis_shell_l(*)
       integer(c_int32_t), intent(in) :: basis_shell_cart(*), basis_shell_group(*)
       integer(c_int32_t), intent(in) :: basis_shell_coeffs_normalized(*), basis_shell_prim_off(*)
       real(c_double), intent(in) :: basis_shell_exps(*), basis_shell_coeffs(*)
       character(kind=c_char), intent(in) :: h5_path_opt(*)
       integer(c_int32_t), intent(out) :: counts_nbrc_out4(4), euler_out, n_unconverged_out
       real(c_double), intent(out) :: sum_N_out, closure_residual_out, max_abs_L_out
       integer(c_int32_t), intent(out) :: n_rows_out, row_atom_out(*)
       real(c_double), intent(out) :: row_center_out(*), out_N(*), out_q(*), out_G(*), out_L(*), out_vol(*)
       real(c_double), intent(inout) :: nucleus_gap_out(*)
     end function lsdalton_aim_run_direct_c
  end interface
#endif

contains

  subroutine aim_direct_integrate( &
       n_atoms, atom_names, atomic_z, nuclear_charges, atom_xyz, &
       n_prims, prim_centers, prim_types, prim_lxyz, prim_exps, &
       n_mo, mo_occ, mo_prim, n_basis_shell_records, n_basis_shell_primitives, &
       basis_shell_centers_1based, basis_shell_l, basis_shell_cart, basis_shell_group, &
       basis_shell_coeffs_normalized, basis_shell_prim_off, basis_shell_exps, basis_shell_coeffs, &
       h5_path_opt, lupri)
    integer, intent(in) :: n_atoms, n_prims, n_mo, n_basis_shell_records, n_basis_shell_primitives, lupri
    character(len=*), intent(in) :: atom_names(n_atoms), h5_path_opt
    integer, intent(in) :: atomic_z(n_atoms)
    real(realk), intent(in) :: nuclear_charges(n_atoms), atom_xyz(3, n_atoms)
    integer, intent(in) :: prim_centers(n_prims), prim_types(n_prims), prim_lxyz(3, n_prims)
    real(realk), intent(in) :: prim_exps(n_prims), mo_occ(n_mo), mo_prim(n_prims, n_mo)
    integer, intent(in) :: basis_shell_centers_1based(n_basis_shell_records)
    integer, intent(in) :: basis_shell_l(n_basis_shell_records), basis_shell_cart(n_basis_shell_records)
    integer, intent(in) :: basis_shell_group(n_basis_shell_records)
    integer, intent(in) :: basis_shell_coeffs_normalized(n_basis_shell_records)
    integer, intent(in) :: basis_shell_prim_off(n_basis_shell_records + 1)
    real(realk), intent(in) :: basis_shell_exps(n_basis_shell_primitives)
    real(realk), intent(in) :: basis_shell_coeffs(n_basis_shell_primitives)

#ifdef VAR_AIM_DIRECT
    real(c_double), allocatable :: c_chg(:), c_xyz(:,:), c_exp(:), c_occ(:), c_mo(:,:)
    real(c_double), allocatable :: out_N(:), out_q(:), out_G(:), out_L(:), out_vol(:)
    integer(c_int32_t), allocatable :: c_ctr(:), c_typ(:), c_lxyz(:,:), c_anum(:), row_atom(:)
    real(c_double), allocatable :: row_center(:,:), gap(:,:)
    integer(c_int32_t), allocatable :: c_shell_ctr(:), c_shell_l(:), c_shell_cart(:), c_shell_group(:)
    integer(c_int32_t), allocatable :: c_shell_norm(:), c_shell_off(:)
    real(c_double), allocatable :: c_shell_exps(:), c_shell_coeffs(:)
    character(kind=c_char), allocatable :: c_h5(:)
    integer(c_int32_t) :: nbrc(4), euler, rc, n_unconverged, n_rows, row_capacity
    real(c_double) :: sum_N, closure_res, max_abs_L
    integer :: i, b, row, L

    allocate(c_chg(n_atoms), c_xyz(3, n_atoms), c_anum(n_atoms), gap(4, n_atoms))
    allocate(c_ctr(n_prims), c_typ(n_prims), c_lxyz(3, n_prims), c_exp(n_prims))
    allocate(c_occ(n_mo), c_mo(n_prims, n_mo))
    allocate(c_shell_ctr(max(1, n_basis_shell_records)), c_shell_l(max(1, n_basis_shell_records)))
    allocate(c_shell_cart(max(1, n_basis_shell_records)), c_shell_group(max(1, n_basis_shell_records)))
    allocate(c_shell_norm(max(1, n_basis_shell_records)), c_shell_off(max(1, n_basis_shell_records + 1)))
    allocate(c_shell_exps(max(1, n_basis_shell_primitives)), c_shell_coeffs(max(1, n_basis_shell_primitives)))
    c_shell_ctr = 0_c_int32_t
    c_shell_l = 0_c_int32_t
    c_shell_cart = 0_c_int32_t
    c_shell_group = 0_c_int32_t
    c_shell_norm = 0_c_int32_t
    c_shell_off = 0_c_int32_t
    c_shell_exps = 0.0_c_double
    c_shell_coeffs = 0.0_c_double
    ! one row per density maximum: the atoms' basins and any maximum that belongs to no nucleus
    row_capacity = int(n_atoms + 16, c_int32_t)
    allocate(row_atom(row_capacity), row_center(3, row_capacity))
    allocate(out_N(row_capacity), out_q(row_capacity), out_G(row_capacity), out_L(row_capacity), out_vol(row_capacity))

    do i = 1, n_atoms
       c_anum(i) = int(atomic_z(i), c_int32_t)
       c_chg(i) = real(nuclear_charges(i), c_double)
       c_xyz(1:3, i) = real(atom_xyz(1:3, i), c_double)
    end do
    do i = 1, n_prims
       c_ctr(i) = int(prim_centers(i), c_int32_t)
       c_typ(i) = int(prim_types(i), c_int32_t)
       c_lxyz(1:3, i) = int(prim_lxyz(1:3, i), c_int32_t)
       c_exp(i) = real(prim_exps(i), c_double)
    end do
    do i = 1, n_mo
       c_occ(i) = real(mo_occ(i), c_double)
       c_mo(:, i) = real(mo_prim(:, i), c_double)
    end do
    do i = 1, n_basis_shell_records
       c_shell_ctr(i) = int(basis_shell_centers_1based(i), c_int32_t)
       c_shell_l(i) = int(basis_shell_l(i), c_int32_t)
       c_shell_cart(i) = int(basis_shell_cart(i), c_int32_t)
       c_shell_group(i) = int(basis_shell_group(i), c_int32_t)
       c_shell_norm(i) = int(basis_shell_coeffs_normalized(i), c_int32_t)
    end do
    do i = 1, n_basis_shell_records + 1
       c_shell_off(i) = int(basis_shell_prim_off(i), c_int32_t)
    end do
    do i = 1, n_basis_shell_primitives
       c_shell_exps(i) = real(basis_shell_exps(i), c_double)
       c_shell_coeffs(i) = real(basis_shell_coeffs(i), c_double)
    end do

    L = len_trim(h5_path_opt)
    allocate(c_h5(L + 1))
    do i = 1, L
       c_h5(i) = h5_path_opt(i:i)
    end do
    c_h5(L + 1) = c_null_char

    out_N = 0.0_c_double
    out_q = 0.0_c_double
    out_G = 0.0_c_double
    out_L = 0.0_c_double
    out_vol = 0.0_c_double
    nbrc = 0_c_int32_t
    euler = 0_c_int32_t
    n_unconverged = 0_c_int32_t
    n_rows = 0_c_int32_t
    row_atom = -1_c_int32_t
    row_center = 0.0_c_double
    gap = -1.0_c_double
    sum_N = 0.0_c_double
    closure_res = 0.0_c_double
    max_abs_L = 0.0_c_double

    ! A thread count of 0 lets the C side use AIM_TEST_THREAD_COUNT, else every processor.
    rc = lsdalton_aim_run_direct_c( &
         int(n_atoms, c_int32_t), c_anum, c_chg, c_xyz, int(n_prims, c_int32_t), &
         c_ctr, c_typ, c_lxyz, c_exp, int(n_mo, c_int32_t), c_occ, c_mo, &
         int(n_basis_shell_records, c_int32_t), int(n_basis_shell_primitives, c_int32_t), &
         c_shell_ctr, c_shell_l, c_shell_cart, c_shell_group, c_shell_norm, c_shell_off, &
         c_shell_exps, c_shell_coeffs, &
         0_c_int32_t, c_h5, nbrc, euler, sum_N, closure_res, max_abs_L, n_unconverged, &
         row_capacity, n_rows, row_atom, row_center, out_N, out_q, out_G, out_L, out_vol, gap)

    if (rc == AIM_HOST_REFUSED) then
       ! No table: a nucleus without a density maximum of its own has no basin (AIM CONVENTIONS.md, K3).
       write(lupri, '(4X,A,I0,A)') 'WARNING: AIM_DIRECT REFUSED (status ', int(rc), &
            '): no atomic basins for this wavefunction.'
       do i = 1, n_atoms
          if (gap(1, i) < -2.5_c_double) then
             write(lupri, '(4X,3A,3F12.6,A)') 'Atom ', trim(atom_names(i)), ' at (', atom_xyz(1:3, i), &
                  ') bohr was given no basin of its own by the integration.'
          else if (gap(1, i) < -1.5_c_double) then
             write(lupri, '(4X,3A,3F12.6,A)') 'Atom ', trim(atom_names(i)), ' at (', atom_xyz(1:3, i), &
                  ') bohr has no density maximum of its own in this wavefunction (none is listed).'
          else if (gap(1, i) >= 0.0_c_double) then
             write(lupri, '(4X,3A,3F12.6,A)') 'Atom ', trim(atom_names(i)), ' at (', atom_xyz(1:3, i), &
                  ') bohr has no density maximum of its own in this wavefunction.'
             write(lupri, '(4X,A,3F12.6,A,F10.6,A)') 'The nearest listed maximum is at (', gap(2:4, i), &
                  ') bohr, ', gap(1, i), ' bohr away; an atom needs one of its own within 0.3 bohr.'
          end if
       end do
       write(lupri, '(4X,A)') 'No atomic table is given.'
       write(lupri, '(4X,A)') &
            '`aim run` on a WFX export of this run (LSDALTON_EXPORT_WFX=1) reports the multinuclear basin.'
    else if (rc /= 0_c_int32_t .and. rc /= AIM_ERR_CONVERGE) then
       write(lupri, '(4X,A,I0)') 'WARNING: AIM_DIRECT bridge returned status ', int(rc)
    else
       if (rc == AIM_ERR_CONVERGE) then
          write(lupri, '(4X,A,I0,A)') 'WARNING: AIM_DIRECT basin integration did not converge for ', &
               int(n_unconverged), ' basin(s).'
          write(lupri, '(4X,A)') 'The populations below are raw, unconverged results; they are not written to the AIM-H5.'
       end if
       write(lupri, '(4X,A,4(I0,1X),A,I0)') &
            'AIM_DIRECT CPs (n,b,r,c) = ', nbrc(1), nbrc(2), nbrc(3), nbrc(4), 'Euler = ', euler
       write(lupri, '(4X,A,F12.6,A,ES12.4,A,ES12.4)') &
            'AIM_DIRECT sum_N = ', sum_N, ' closure_res = ', closure_res, ' max|L| = ', max_abs_L
       write(lupri, '(4X,A)') '  Atom    Z      N(Omega)      q(Omega)      G(Omega)      L(Omega)        Volume'
       do i = 1, n_atoms
          row = 0
          do b = 1, int(n_rows)
             if (row_atom(b) == int(i - 1, c_int32_t)) row = b
          end do
          if (row == 0) then
             write(lupri, '(4X,A6,1X,I3,1X,A)') trim(atom_names(i)), atomic_z(i), 'no basin (ghost centre)'
          else
             call aim_write_row(lupri, trim(atom_names(i)), atomic_z(i), &
                  out_N(row), out_q(row), out_G(row), out_L(row), out_vol(row))
          end if
       end do
       if (any(row_atom(1:n_rows) < 0_c_int32_t)) then
          write(lupri, '(4X,A)') 'Density maxima at no nucleus; their electrons belong to no atom:'
          do b = 1, int(n_rows)
             if (row_atom(b) >= 0_c_int32_t) cycle
             call aim_write_row(lupri, 'NNA', 0, out_N(b), out_q(b), out_G(b), out_L(b), out_vol(b))
             write(lupri, '(4X,A,3F12.6,A)') '       at (', row_center(1:3, b), ') bohr'
          end do
       end if
    end if

    deallocate(c_chg, c_xyz, c_ctr, c_typ, c_lxyz, c_exp, c_occ, c_mo, c_h5)
    deallocate(c_shell_ctr, c_shell_l, c_shell_cart, c_shell_group, c_shell_norm, c_shell_off)
    deallocate(c_shell_exps, c_shell_coeffs)
    deallocate(out_N, out_q, out_G, out_L, out_vol)
    deallocate(c_anum, row_atom, row_center, gap)
#else
    write(lupri, '(4X,A,I0,1X,I0,1X,I0,1X,A)') &
         'WARNING: AIM_DIRECT is OFF at configure time; skipping direct run ', &
         n_atoms, n_prims, n_mo, trim(h5_path_opt)
#endif
  end subroutine aim_direct_integrate

#ifdef VAR_AIM_DIRECT
  !> One row of the atomic table.
  subroutine aim_write_row(lupri, name, z, n_omega, q_omega, g_omega, l_omega, volume)
    integer, intent(in) :: lupri, z
    character(len=*), intent(in) :: name
    real(c_double), intent(in) :: n_omega, q_omega, g_omega, l_omega, volume

    if (ieee_is_nan(volume)) then
       ! The flow integrator does not compute the basin volume (the library leaves the field NaN).
       write(lupri, '(4X,A6,1X,I3,4(1X,F13.6),1X,A13)') name, z, n_omega, q_omega, g_omega, l_omega, 'n/a'
    else
       write(lupri, '(4X,A6,1X,I3,5(1X,F13.6))') name, z, n_omega, q_omega, g_omega, l_omega, volume
    end if
  end subroutine aim_write_row
#endif

end module aim_lsdalton_bridge
