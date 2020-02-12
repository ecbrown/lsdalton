module lsdalton_xcint_interface

   use, intrinsic :: iso_c_binding, only: c_ptr

   use files, only: lsopen, lsclose
   use xcint, only: XCINT_MODE_RKS, &
                    XCINT_PERT_EL, &
                    XCINT_PERT_GEO, &
                    XCINT_PERT_MAG_CGO, &
                    XCINT_PERT_MAG_LAO

   implicit none

   public print_basis_set_info
   public xcint_init
   public xcint_finalize
   public xcint_set_basis
   public xcint_set_functional
   public xcint_set_grid
   public xcint_deallocate_grid
   public xcint_integrate

   public XCINT_MODE_RKS
   public XCINT_PERT_EL
   public XCINT_PERT_GEO
   public XCINT_PERT_MAG_CGO
   public XCINT_PERT_MAG_LAO

   private

   logical :: is_initialized = .false.
   type(c_ptr) :: xcint_context
   integer :: num_points
   real(8), allocatable :: grid_x_bohr(:)
   real(8), allocatable :: grid_y_bohr(:)
   real(8), allocatable :: grid_z_bohr(:)
   real(8), allocatable :: grid_w(:)

contains

   subroutine xcint_init()
      use xcint, only: xcint_new_context

      if (is_initialized) then
         call xcint_finalize()
      end if
      xcint_context = xcint_new_context()
      is_initialized = .true.
   end subroutine


   subroutine xcint_finalize()
      use xcint, only: xcint_free_context

      if (.not. is_initialized) return
      call xcint_free_context(xcint_context)
      is_initialized = .false.
   end subroutine


   subroutine xcint_integrate(mode,                 &
                              num_perturbations,    &
                              perturbations,        &
! components: coordinate, but only for geo perturbations
!             for electric perturbations there is "nothing"
!             either missing element or a dummy
                              components,           &
                              num_dmat,             &
! perturbation_indices: maps perturbations to density matrices
!                       length is num_dmat
!                       map density matrices to positions in the "canonical ordering"
!                       example "canonical ordering" for abc: a b ab c ac bc
!                       perturbation_indices [0, 1, 2, 4] would correspond to matrices D, Da, Db, Dc
!                       perturbation_indices [0, 2, 4, 6] would correspond to matrices D, Db, Dc, Dbc
                              perturbation_indices, &
                              dmat,                 &
                              get_exc,              &
                              exc,                  &
                              get_vxc,              &
                              vxc,                  &
                              num_electrons)

      use xcint, only: integrate => xcint_integrate
         integer, intent(in)    :: mode
         integer, intent(in)    :: num_perturbations
         integer, intent(in)    :: perturbations(*)
         integer, intent(in)    :: components(*)
         integer, intent(in)    :: num_dmat
         integer, intent(in)    :: perturbation_indices(*)
         real(8), intent(in)    :: dmat(*)
         integer, intent(in)    :: get_exc
         real(8), intent(inout) :: exc
         integer, intent(in)    :: get_vxc
         real(8), intent(inout) :: vxc(*)
         real(8), intent(inout) :: num_electrons

         integer :: ierr

         integer :: i

         ierr = integrate(xcint_context,        &
                          mode,                 &
                          num_points,           &
                          grid_x_bohr,          &
                          grid_y_bohr,          &
                          grid_z_bohr,          &
                          grid_w,               &
                          num_perturbations,    &
                          perturbations,        &
                          components,           &
                          num_dmat,             &
                          perturbation_indices, &
                          dmat,                 &
                          get_exc,              &
                          exc,                  &
                          get_vxc,              &
                          vxc,                  &
                          num_electrons)

   end subroutine


   subroutine print_basis_set_info(setting)
      use typedeftype, only: lssetting
      use ls_shells, only: shell_info_type, init_shell_info, free_shell_info
      use basis_typetype, only: regbasparam

      type(lssetting), intent(in) :: setting
      type(shell_info_type)       :: shell_info
      integer :: i, j, k

      call init_shell_info(shell_info, setting%basis(1)%p, regbasparam, setting%molecule(1)%p, setting%scheme%uncont)

      print *, 'Number of centers:    ',shell_info%ncents
      print *, 'Number of shells:     ',shell_info%nshells
      print *, 'Number of primitives: ',shell_info%nprim_tot

      print *, '> Shell information:'
      print *, 'Shell','Center','Ang.Mom','# Prim','Start prim'
      DO i=1,shell_info%nshells
        print *, i,shell_info%icent(i),shell_info%ang_mom(i),shell_info%nprim(i),shell_info%start_prim(i)
      ENDDO

      print *, '> Center information:'
      print *, 'Center','X','Y','Z'
      DO i=1,shell_info%ncents
        print *, i,(shell_info%center(j,i),j=1,3)
      ENDDO

      print *, '> Exponents and contraction coefficients:'
      print *, 'Shell','Primitive','iPrim','Exponent','Cont.coeff'
      DO i=1,shell_info%nshells
        k=shell_info%start_prim(i)
        DO j=1,shell_info%nprim(i)
          print *, i,k,j,shell_info%exponents(k),shell_info%cont_coeff(k)
          k=k+1
        ENDDO
      ENDDO

      call free_shell_info(shell_info)

   end subroutine


   subroutine xcint_deallocate_grid()
       num_points = 0
       deallocate(grid_x_bohr)
       deallocate(grid_y_bohr)
       deallocate(grid_z_bohr)
       deallocate(grid_w)
   end subroutine


   subroutine xcint_set_grid()
      integer :: i, k, io_unit, num_points_batch
      real(8) :: x, y, z, w

      call lsopen(io_unit, 'XC_GRID_FORMATTED', 'unknown', 'formatted')

      ! first we scan through the entire file to figure out how many grid points
      ! there are
      rewind(io_unit)
      num_points = 0
      num_points_batch = 0
      do while (num_points_batch > -1)
         read(io_unit, *) num_points_batch
         if (num_points_batch > -1) then
            num_points = num_points + num_points_batch
            do i = 1, num_points_batch
               read(io_unit, *) x, y, z, w
            end do
         end if
      end do

      ! safeguard for multiple calls
      if (allocated(grid_x_bohr)) deallocate(grid_x_bohr)
      if (allocated(grid_y_bohr)) deallocate(grid_y_bohr)
      if (allocated(grid_z_bohr)) deallocate(grid_z_bohr)
      if (allocated(grid_w))      deallocate(grid_w)

      allocate(grid_x_bohr(num_points))
      allocate(grid_y_bohr(num_points))
      allocate(grid_z_bohr(num_points))
      allocate(grid_w(num_points))

      ! now that we have allocated the arrays, we read the points again
      rewind(io_unit)
      k = 1
      num_points_batch = 0
      do while (num_points_batch > -1)
         read(io_unit, *) num_points_batch
         if (num_points_batch > -1) then
            do i = 1, num_points_batch
               read(io_unit, *) grid_x_bohr(k), &
                                grid_y_bohr(k), &
                                grid_z_bohr(k), &
                                grid_w(k)
               k = k + 1
            end do
         end if
      end do

      call lsclose(io_unit, 'KEEP')

   end subroutine


   subroutine xcint_set_basis(setting)

      use xcint, only: set_basis => xcint_set_basis
      use typedeftype, only: lssetting
      use ls_shells, only: shell_info_type, init_shell_info, free_shell_info
      use basis_typetype, only: regbasparam

      type(lssetting), intent(in) :: setting
      type(shell_info_type)       :: shell_info

      integer              :: num_centers
      real(8), allocatable :: center_coordinates(:)
      integer              :: num_shells
      integer, allocatable :: shell_centers(:)
      integer, allocatable :: shell_l_quantum_numbers(:)
      integer, allocatable :: shell_num_primitives(:)
      real(8), allocatable :: primitive_exponents(:)
      real(8), allocatable :: contraction_coefficients(:)
      integer              :: n
      integer              :: ixyz
      integer              :: icenter
      integer              :: ierr

      call init_shell_info(shell_info, setting%basis(1)%p, regbasparam, setting%molecule(1)%p, setting%scheme%uncont)

      allocate(center_coordinates(3*shell_info%ncents))

      n = 1
      do icenter = 1, shell_info%ncents
         do ixyz = 1, 3
            center_coordinates(n) = shell_info%center(ixyz, icenter)
            n = n + 1
         end do
      end do

      ierr = set_basis(xcint_context,         &
                       0,                     &
!                      XCINT_BASIS_SPHERICAL, &  FIXME
                       shell_info%ncents,     &
                       center_coordinates,    &
                       shell_info%nshells,    &
                       shell_info%icent,      &
                       shell_info%ang_mom,    &
                       shell_info%nprim,      &
                       shell_info%exponents,  &
                       shell_info%cont_coeff)

      deallocate(center_coordinates)

      call free_shell_info(shell_info)

   end subroutine


   subroutine xcint_set_functional(line)

      use xcint, only: set_functional => xcint_set_functional
      use, intrinsic :: iso_c_binding, only: c_null_char

      character(*), intent(in) :: line

      integer :: ierr

      ierr = set_functional(xcint_context, trim(adjustl(line))//c_null_char)

      if (ierr /= 0) then
         print *, 'ERROR: problem in xcint_set_functional'
         stop 1
      end if

   end subroutine

end module
