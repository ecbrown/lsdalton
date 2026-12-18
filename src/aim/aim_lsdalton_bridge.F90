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

#ifdef VAR_AIM_DIRECT
  interface
     integer(c_int32_t) function lsdalton_aim_run_direct_c( &
          n_atoms, nuclear_charges, atom_xyz, n_prims, &
          prim_centers_1based, prim_types, prim_lxyz, prim_exps, &
          n_mo, mo_occ, mo_prim, n_basis_shell_records, n_basis_shell_primitives, &
          basis_shell_centers_1based, basis_shell_l, basis_shell_cart, basis_shell_group, &
          basis_shell_coeffs_normalized, basis_shell_prim_off, basis_shell_exps, basis_shell_coeffs, &
          n_threads, h5_path_opt, &
          counts_nbrc_out4, euler_out, sum_N_out, closure_residual_out, &
          max_abs_L_out, n_unconverged_out, out_N, out_q, out_G, out_L, out_vol) &
          bind(C, name='lsdalton_aim_run_direct')
       import :: c_char, c_double, c_int32_t
       integer(c_int32_t), value :: n_atoms, n_prims, n_mo, n_threads
       integer(c_int32_t), value :: n_basis_shell_records, n_basis_shell_primitives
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
       real(c_double), intent(out) :: out_N(*), out_q(*), out_G(*), out_L(*), out_vol(*)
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
    integer(c_int32_t), allocatable :: c_ctr(:), c_typ(:), c_lxyz(:,:)
    integer(c_int32_t), allocatable :: c_shell_ctr(:), c_shell_l(:), c_shell_cart(:), c_shell_group(:)
    integer(c_int32_t), allocatable :: c_shell_norm(:), c_shell_off(:)
    real(c_double), allocatable :: c_shell_exps(:), c_shell_coeffs(:)
    character(kind=c_char), allocatable :: c_h5(:)
    integer(c_int32_t) :: nbrc(4), euler, rc, n_unconverged
    real(c_double) :: sum_N, closure_res, max_abs_L
    integer :: i, L

    allocate(c_chg(n_atoms), c_xyz(3, n_atoms))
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
    allocate(out_N(n_atoms), out_q(n_atoms), out_G(n_atoms), out_L(n_atoms), out_vol(n_atoms))

    do i = 1, n_atoms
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
    sum_N = 0.0_c_double
    closure_res = 0.0_c_double
    max_abs_L = 0.0_c_double

    ! A thread count of 0 lets the C side use AIM_TEST_THREAD_COUNT, else every processor.
    rc = lsdalton_aim_run_direct_c( &
         int(n_atoms, c_int32_t), c_chg, c_xyz, int(n_prims, c_int32_t), &
         c_ctr, c_typ, c_lxyz, c_exp, int(n_mo, c_int32_t), c_occ, c_mo, &
         int(n_basis_shell_records, c_int32_t), int(n_basis_shell_primitives, c_int32_t), &
         c_shell_ctr, c_shell_l, c_shell_cart, c_shell_group, c_shell_norm, c_shell_off, &
         c_shell_exps, c_shell_coeffs, &
         0_c_int32_t, c_h5, nbrc, euler, sum_N, closure_res, max_abs_L, n_unconverged, &
         out_N, out_q, out_G, out_L, out_vol)

    if (rc /= 0_c_int32_t .and. rc /= AIM_ERR_CONVERGE) then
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
          if (ieee_is_nan(out_vol(i))) then
             ! The flow integrator does not compute the basin volume (the library leaves the field NaN).
             write(lupri, '(4X,A6,1X,I3,4(1X,F13.6),1X,A13)') &
                  trim(atom_names(i)), atomic_z(i), out_N(i), out_q(i), out_G(i), out_L(i), 'n/a'
          else
             write(lupri, '(4X,A6,1X,I3,5(1X,F13.6))') &
                  trim(atom_names(i)), atomic_z(i), out_N(i), out_q(i), out_G(i), out_L(i), out_vol(i)
          end if
       end do
    end if

    deallocate(c_chg, c_xyz, c_ctr, c_typ, c_lxyz, c_exp, c_occ, c_mo, c_h5)
    deallocate(c_shell_ctr, c_shell_l, c_shell_cart, c_shell_group, c_shell_norm, c_shell_off)
    deallocate(c_shell_exps, c_shell_coeffs)
    deallocate(out_N, out_q, out_G, out_L, out_vol)
#else
    write(lupri, '(4X,A,I0,1X,I0,1X,I0,1X,A)') &
         'WARNING: AIM_DIRECT is OFF at configure time; skipping direct run ', &
         n_atoms, n_prims, n_mo, trim(h5_path_opt)
#endif
  end subroutine aim_direct_integrate

end module aim_lsdalton_bridge
