module lsdalton_python_wrapper
   use, intrinsic :: iso_c_binding, only: c_double, c_ptr
   use precision
   use lslib_state
   implicit none

   private

   public lspy_create, lspy_destroy, lspy_natoms, lspy_nbasis, lspy_nelectrons, &
     &    lspy_overlap_matrix, lspy_kinetic_energy_matrix, &
     &    lspy_nuclear_electron_attraction_matrix, lspy_coulomb_matrix, &
     &    lspy_exchange_matrix, lspy_exchange_correlation_matrix, &
     &    lspy_fock_matrix, lspy_diagonalize, lspy_eri

contains

   
   !> \brief Creates an lsdalton instance by reading the LSDALTON.INP and MOLECULE.INP 
   !> \author S. Reine
   !> \date 2019-11-13
   subroutine lspy_create() bind(c)
   implicit none
   integer :: lupri, luerr
   logical :: OnMaster

   OnMaster       = .TRUE.
   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   call LSlib_init(OnMaster,lupri,luerr)

   end subroutine lspy_create

   !> \brief Destroys the lsdalton instance
   !> \author S. Reine
   !> \date 2019-11-13
   subroutine lspy_destroy() bind(c)
   implicit none
   integer :: lupri, luerr
   logical :: OnMaster

   OnMaster       = .TRUE.
   call LSlib_free(OnMaster,LSlibconfig%lupri,LSlibconfig%luerr)

   end subroutine lspy_destroy

   !> \brief Return the number of atoms (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-13
   integer function lspy_natoms() bind(c)
   implicit none
   integer :: nbast,natoms,nelectrons

   call LSlib_get_dimensions(nbast,natoms,nelectrons,LSlibconfig%lupri,LSlibconfig%luerr)
   lspy_natoms = natoms

   end function lspy_natoms

   !> \brief Return the number of AO basis functions (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-13
   integer function lspy_nbasis() bind(c)
   implicit none
   integer :: nbast,natoms,nelectrons

   call LSlib_get_dimensions(nbast,natoms,nelectrons,LSlibconfig%lupri,LSlibconfig%luerr)
   lspy_nbasis = nbast

   end function lspy_nbasis

   !> \brief Return the number of atoms (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-13
   integer function lspy_nauxbasis() bind(c)
   implicit none
   integer, external :: LSlib_get_nAux
   integer :: nbast,natoms,nelectrons

   lspy_nauxbasis = LSlib_get_nAux(LSlibconfig%lupri,LSlibconfig%luerr)

   end function lspy_nauxbasis

   !> \brief Return the number of electrons (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-13
   integer function lspy_nelectrons() bind(c)
   implicit none
   integer :: nbast,natoms,nelectrons

   call LSlib_get_dimensions(nbast,natoms,nelectrons,LSlibconfig%lupri,LSlibconfig%luerr)
   lspy_nelectrons = nelectrons

   end function lspy_nelectrons

   !> \brief Calculates the overlap matrix (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-13
   !> \param S The overlap matrix (allocated outside)
   !> \param nbasis The number of AO basis functions
   subroutine lspy_overlap_matrix(S, nbasis) bind(c)
   use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_loc
   implicit none
   integer(c_int), intent(in), value :: nbasis
   integer :: lupri, luerr
   real(c_double) :: S(nbasis,nbasis)

   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   call LSlib_get_overlap(S,nbasis,lupri,luerr)
   end subroutine lspy_overlap_matrix

   !> \brief Calculates the kinetic-energy matrix (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-14
   !> \param k The kinetic-energy matrix (allocated outside)
   !> \param nbasis The number of AO basis functions
   subroutine lspy_kinetic_energy_matrix(k, nbasis) bind(c)
   use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_loc
   implicit none
   integer(c_int), intent(in), value :: nbasis
   integer :: lupri, luerr
   real(c_double) :: k(nbasis,nbasis)

   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   call LSlib_get_kinetic_mat(k,nbasis,lupri,luerr)
   end subroutine lspy_kinetic_energy_matrix

   !> \brief Calculates the nuclear-electron-attraction matrix (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-14
   !> \param h The nuclear-electron-attraction matrix (allocated outside)
   !> \param nbasis The number of AO basis functions
   subroutine lspy_nuclear_electron_attraction_matrix(h, nbasis) bind(c)
   use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_loc
   implicit none
   integer(c_int), intent(in), value :: nbasis
   real(c_double) :: h(nbasis,nbasis)
   !
   integer :: lupri, luerr

   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   call LSlib_get_nucel_mat(h,nbasis,lupri,luerr)
   end subroutine lspy_nuclear_electron_attraction_matrix
   
   !> \brief Calculates the Coulumb AO matrix (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-14
   !> \param J The AO Coulomb matrices (allocated outside)
   !> \param D The AO density matrices (allocated outside)
   !> \param nbasis The number of AO basis functions
   !> \param ndmat The number of AO density matrices functions
   subroutine lspy_coulomb_matrix(J, D, nbasis, ndmat) bind(c)
   use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_loc
   implicit none
   integer(c_int), intent(in), value :: nbasis
   integer(c_int), intent(in), value :: ndmat
   real(c_double) :: J(nbasis,nbasis,ndmat)
   real(c_double) :: D(nbasis,nbasis,ndmat)
   !
   integer :: lupri, luerr

   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   call LSlib_get_Coulomb(J,D,nbasis,ndmat,lupri,luerr)
   end subroutine lspy_coulomb_matrix

   !> \brief Calculates the exchange AO matrix (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-14
   !> \param K The AO exchange matrices (allocated outside)
   !> \param D The AO density matrices (allocated outside)
   !> \param nbasis The number of AO basis functions
   !> \param ndmat The number of AO density matrices functions
   subroutine lspy_exchange_matrix(K, D, nbasis, ndmat) bind(c)
   use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_loc
   implicit none
   integer(c_int), intent(in), value :: nbasis
   integer(c_int), intent(in), value :: ndmat
   real(c_double) :: K(nbasis,nbasis,ndmat)
   real(c_double) :: D(nbasis,nbasis,ndmat)
   !
   integer :: lupri, luerr

   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   call LSlib_get_exchange(K,D,nbasis,ndmat,lupri,luerr)
   end subroutine lspy_exchange_matrix

   !> \brief Calculates the XC AO matrix (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-14
   !> \param X The AO exchange-correlation matrices (allocated outside)
   !> \param D The AO density matrices (allocated outside)
   !> \param EXC The exchange-correlation energy
   !> \param nbasis The number of AO basis functions
   !> \param ndmat The number of AO density matrices functions
   !> \param test_electrons Test whether electron density integrates to the number of electrons
   !> ToDo: how do we deal with unrestricted case
   subroutine lspy_exchange_correlation_matrix(X, D, nbasis, ndmat, EXC, testElectrons) bind(c)
   use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_loc
   implicit none
   integer(c_int), intent(in), value :: nbasis
   integer(c_int), intent(in), value :: ndmat
   real(c_double), intent(inout)     :: EXC(ndmat)
   real(c_double), intent(inout)     :: X(nbasis,nbasis,ndmat)
   real(c_double), intent(in)        :: D(nbasis,nbasis,ndmat)
   integer(c_int), intent(in), value :: testElectrons
   !
   integer                    :: lupri, luerr
   integer(kind=4), parameter :: true = 1
   logical                    :: testEl

   testEl = testElectrons .EQ. true
   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   call LSlib_get_XC(X,D,EXC,nbasis,ndmat,lupri,luerr,testEl)
   end subroutine lspy_exchange_correlation_matrix

   !> \brief Calculates the AO Fock matrix (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-14
   !> \param F The AO Fock matrices (allocated outside)
   !> \param D The AO density matrices (allocated outside)
   !> \param nbasis The number of AO basis functions
   !> \param ndmat The number of AO density matrices functions
   subroutine lspy_fock_matrix(F, D, nbasis, ndmat, testElectrons) bind(c)
   use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_loc
   implicit none
   integer(c_int), intent(in), value :: nbasis
   integer(c_int), intent(in), value :: ndmat
   real(c_double) :: F(nbasis,nbasis,ndmat)
   real(c_double) :: D(nbasis,nbasis,ndmat)
   integer(c_int), intent(in), value :: testElectrons
   !
   integer                    :: lupri, luerr
   integer(kind=4), parameter :: true = 1
   logical                    :: testEl

   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   testEl = testElectrons .EQ. true

   call LSlib_get_fock(F,D,nbasis,ndmat,.TRUE.,lupri,luerr,testEl)

   end subroutine lspy_fock_matrix

   !> \brief Calculates the MOs by diagonalization (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-20
   !> \param C The molecular-orbital coefficients (allocated outside)
   !> \param E The molecular-orbital energies (allocated outside)
   !> \param H The AO Hamiltonian matrix (allocated outside)
   !> \param S The AO overlap matrix (allocated outside)
   !> \param nbasis The number of AO basis functions
   subroutine lspy_diagonalize(C, E, H, S, nbasis) bind(c)
   use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_loc
   implicit none
   integer(c_int), intent(in), value :: nbasis
   real(c_double) :: C(nbasis,nbasis)
   real(c_double) :: E(nbasis)
   real(c_double) :: H(nbasis,nbasis)
   real(c_double) :: S(nbasis,nbasis)
   !
   integer                    :: lupri, luerr

   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   call LSlib_diagonalize(C,E,H,S,nbasis,lupri,luerr)

   end subroutine lspy_diagonalize

   !> \brief Calculates the electron-repulsion integrals (ERIs) (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-25
   !> \param eri The integral tensor
   !> \param dims The integral-tensor dimensions 5-dim (allocated outside)
   !> \param spec AO and operator specifications 
   subroutine lspy_eri(eri, dims, spec) bind(c)
   use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_char, c_loc
   implicit none
   integer(c_int), intent(in)      :: dims(5)
   real(c_double)                  :: eri(dims(1),dims(2),dims(3),dims(4),dims(5))
   character(kind = c_char, len=1) :: spec(6)
   !
   integer   :: lupri, luerr

   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   call LSlib_get_eri(eri,dims,spec(1:5),.FALSE.,lupri,luerr)

   end subroutine lspy_eri

end module lsdalton_python_wrapper
