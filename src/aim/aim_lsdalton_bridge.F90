! Copyright (C) 2026 Eric Brown
!> @file
!> Optional direct libaim 0.0.1 C17 Fortran bridge (AIM_DIRECT=ON).
module aim_lsdalton_bridge
  use, intrinsic :: iso_c_binding, only: c_char, c_double, c_int32_t, c_null_char
  use precision
  implicit none

  private
  public :: aim_direct_integrate

#ifdef VAR_AIM_DIRECT
  interface
     integer(c_int32_t) function lsdalton_aim_run_direct_c( &
          n_atoms, nuclear_charges, atom_xyz, n_prims, &
          prim_centers_1based, prim_types, prim_lxyz, prim_exps, &
          n_mo, mo_occ, mo_prim, n_threads, h5_path_opt, &
          counts_nbrc_out4, euler_out, sum_N_out, closure_residual_out, &
          max_abs_L_out, out_N, out_q, out_G, out_L, out_vol) &
          bind(C, name='lsdalton_aim_run_direct')
       import :: c_char, c_double, c_int32_t
       integer(c_int32_t), value :: n_atoms, n_prims, n_mo, n_threads
       real(c_double), intent(in) :: nuclear_charges(*), atom_xyz(*), prim_exps(*)
       real(c_double), intent(in) :: mo_occ(*), mo_prim(*)
       integer(c_int32_t), intent(in) :: prim_centers_1based(*), prim_types(*), prim_lxyz(*)
       character(kind=c_char), intent(in) :: h5_path_opt(*)
       integer(c_int32_t), intent(out) :: counts_nbrc_out4(4), euler_out
       real(c_double), intent(out) :: sum_N_out, closure_residual_out, max_abs_L_out
       real(c_double), intent(out) :: out_N(*), out_q(*), out_G(*), out_L(*), out_vol(*)
     end function lsdalton_aim_run_direct_c
  end interface
#endif

contains

  subroutine aim_direct_integrate( &
       n_atoms, atom_names, atomic_z, nuclear_charges, atom_xyz, &
       n_prims, prim_centers, prim_types, prim_lxyz, prim_exps, &
       n_mo, mo_occ, mo_prim, h5_path_opt, lupri)
    integer, intent(in) :: n_atoms, n_prims, n_mo, lupri
    character(len=*), intent(in) :: atom_names(n_atoms), h5_path_opt
    integer, intent(in) :: atomic_z(n_atoms)
    real(realk), intent(in) :: nuclear_charges(n_atoms), atom_xyz(3, n_atoms)
    integer, intent(in) :: prim_centers(n_prims), prim_types(n_prims), prim_lxyz(3, n_prims)
    real(realk), intent(in) :: prim_exps(n_prims), mo_occ(n_mo), mo_prim(n_prims, n_mo)

#ifdef VAR_AIM_DIRECT
    real(c_double), allocatable :: c_chg(:), c_xyz(:,:), c_exp(:), c_occ(:), c_mo(:,:)
    real(c_double), allocatable :: out_N(:), out_q(:), out_G(:), out_L(:), out_vol(:)
    integer(c_int32_t), allocatable :: c_ctr(:), c_typ(:), c_lxyz(:,:)
    character(kind=c_char), allocatable :: c_h5(:)
    integer(c_int32_t) :: nbrc(4), euler, rc
    real(c_double) :: sum_N, closure_res, max_abs_L
    integer :: i, L

    allocate(c_chg(n_atoms), c_xyz(3, n_atoms))
    allocate(c_ctr(n_prims), c_typ(n_prims), c_lxyz(3, n_prims), c_exp(n_prims))
    allocate(c_occ(n_mo), c_mo(n_prims, n_mo))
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

    rc = lsdalton_aim_run_direct_c( &
         int(n_atoms, c_int32_t), c_chg, c_xyz, int(n_prims, c_int32_t), &
         c_ctr, c_typ, c_lxyz, c_exp, int(n_mo, c_int32_t), c_occ, c_mo, &
         0_c_int32_t, c_h5, nbrc, euler, sum_N, closure_res, max_abs_L, &
         out_N, out_q, out_G, out_L, out_vol)

    if (rc /= 0_c_int32_t) then
       write(lupri, '(4X,A,I0)') 'WARNING: AIM_DIRECT bridge returned status ', int(rc)
    else
       write(lupri, '(4X,A,4(I0,1X),A,I0)') &
            'AIM_DIRECT CPs (n,b,r,c) = ', nbrc(1), nbrc(2), nbrc(3), nbrc(4), 'Euler = ', euler
       write(lupri, '(4X,A,F12.6,A,ES12.4,A,ES12.4)') &
            'AIM_DIRECT sum_N = ', sum_N, ' closure_res = ', closure_res, ' max|L| = ', max_abs_L
       write(lupri, '(4X,A)') '  Atom    Z      N(Omega)      q(Omega)      G(Omega)      L(Omega)        Volume'
       do i = 1, n_atoms
          write(lupri, '(4X,A6,1X,I3,5(1X,F13.6))') &
               trim(atom_names(i)), atomic_z(i), out_N(i), out_q(i), out_G(i), out_L(i), out_vol(i)
       end do
    end if

    deallocate(c_chg, c_xyz, c_ctr, c_typ, c_lxyz, c_exp, c_occ, c_mo, c_h5)
    deallocate(out_N, out_q, out_G, out_L, out_vol)
#else
    write(lupri, '(4X,A,I0,1X,I0,1X,I0,1X,A)') &
         'WARNING: AIM_DIRECT is OFF at configure time; skipping direct run ', &
         n_atoms, n_prims, n_mo, trim(h5_path_opt)
#endif
  end subroutine aim_direct_integrate

end module aim_lsdalton_bridge
