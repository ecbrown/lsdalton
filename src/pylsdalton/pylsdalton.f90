module pylsdalton
  use, intrinsic :: iso_c_binding
  use lslib_state
  use lslib
  use precision
  use ls_string

  implicit none

  private

  interface
     ! This function is provided by the Python/C interface layer
     subroutine logger(message, level) bind(C)
       use, intrinsic :: iso_c_binding, only: c_char, c_int
       implicit none
       character(kind=c_char, len=1), intent(in) :: message(*)
       integer(c_int), intent(in), value :: level
     end subroutine logger
  end interface

  public pylsd_create, pylsd_destroy, pylsd_natoms, pylsd_nbasis, pylsd_nelectrons, &
         pylsd_overlap_matrix, pylsd_kinetic_energy_matrix, &
         pylsd_nuclear_electron_attraction_matrix, pylsd_coulomb_matrix, &
         pylsd_exchange_matrix, pylsd_exchange_correlation_matrix, &
         pylsd_fock_matrix, pylsd_diagonalize, pylsd_eri

contains

  subroutine pylsd_logger(message, level)
  use, intrinsic :: iso_c_binding, only: c_int
  use ls_string, only: fstring_to_carray
  implicit none
  character(len=*), intent(in) :: message
  integer, intent(in) :: level

  call logger(fstring_to_carray(message), int(level, kind=c_int))
  end subroutine pylsd_logger

  !> \brief Creates an lsdalton instance by reading the LSDALTON.INP and MOLECULE.INP
  !> \author S. Reine
  !> \date 2019-11-13
  subroutine pylsd_create(dalfile, len_dalfile, molfile, len_molfile) bind(c)
  use logging, only: logger_init
  integer(c_int), value, intent(in) :: len_dalfile, len_molfile
  character(kind=c_char, len=1), intent(in) :: dalfile(len_dalfile), molfile(len_molfile)
  integer :: lupri, luerr
  logical :: OnMaster

  OnMaster       = .TRUE.
  luerr = LSlibconfig%luerr
  lupri = LSlibconfig%lupri

  call logger_init(pylsd_logger)

  call LSlib_init(OnMaster,lupri,luerr, &
       & carray_to_fstring(dalfile, len_dalfile), &
       & carray_to_fstring(molfile, len_molfile))

  end subroutine pylsd_create

  !> \brief Destroys the lsdalton instance
  !> \author S. Reine
  !> \date 2019-11-13
  subroutine pylsd_destroy() bind(c)
  integer :: lupri, luerr
  logical :: OnMaster

  OnMaster       = .TRUE.
  luerr = LSlibconfig%luerr
  lupri = LSlibconfig%lupri
  call LSlib_free(OnMaster,lupri,luerr, .FALSE.)

  end subroutine pylsd_destroy

  !> \brief Return the number of atoms (from the lsdalton instance)
  !> \author S. Reine
  !> \date 2019-11-13
  function pylsd_natoms() result(natoms) bind(c)
  integer(c_int) :: natoms
  integer :: nbast,natoms_,nelectrons

  call LSlib_get_dimensions(nbast,natoms_,nelectrons,LSlibconfig%lupri,LSlibconfig%luerr)
  natoms = int(natoms_, kind=c_int)

  end function pylsd_natoms

  !> \brief Return the number of AO basis functions (from the lsdalton instance)
  !> \author S. Reine
  !> \date 2019-11-13
  function pylsd_nbasis() result(nbast) bind(c)
  integer(c_int) :: nbast
  integer :: natoms,nelectrons,nbast_

  call LSlib_get_dimensions(nbast_,natoms,nelectrons,LSlibconfig%lupri,LSlibconfig%luerr)
  nbast = int(nbast_, kind=c_int)

  end function pylsd_nbasis

  !> \brief Return the number of atoms (from the lsdalton instance)
  !> \author S. Reine
  !> \date 2019-11-13
  function pylsd_nauxbasis() result(nbast) bind(c)
  integer(c_int) :: nbast

  nbast = int(LSlib_get_nAux(LSlibconfig%lupri,LSlibconfig%luerr), kind=c_int)

  end function pylsd_nauxbasis

  !> \brief Return the number of electrons (from the lsdalton instance)
  !> \author S. Reine
  !> \date 2019-11-13
  function pylsd_nelectrons() result(nelectrons) bind(c)
  integer(c_int) :: nelectrons
  integer :: nbast,natoms,nelectrons_

  call LSlib_get_dimensions(nbast,natoms,nelectrons_,LSlibconfig%lupri,LSlibconfig%luerr)
  nelectrons = int(nelectrons_, kind=c_int)

  end function pylsd_nelectrons

  !> \brief Calculates the overlap matrix (from the lsdalton instance)
  !> \author S. Reine
  !> \date 2019-11-13
  !> \param S The overlap matrix (allocated outside)
  !> \param nbasis The number of AO basis functions
  subroutine pylsd_overlap_matrix(S, nbasis) bind(c)
  integer(c_int), intent(in), value :: nbasis
  real(c_double), intent(inout) :: S(nbasis,nbasis)

  integer :: lupri, luerr, nbasis_

  luerr = LSlibconfig%luerr
  lupri = LSlibconfig%lupri
  nbasis_ = int(nbasis, kind=intk)
  call LSlib_get_overlap(S,nbasis_,lupri,luerr)
  end subroutine pylsd_overlap_matrix

  !> \brief Calculates the kinetic-energy matrix (from the lsdalton instance)
  !> \author S. Reine
  !> \date 2019-11-14
  !> \param k The kinetic-energy matrix (allocated outside)
  !> \param nbasis The number of AO basis functions
  subroutine pylsd_kinetic_energy_matrix(k, nbasis) bind(c)
  integer(c_int), intent(in), value :: nbasis
  real(c_double), intent(inout) :: k(nbasis,nbasis)

  integer :: lupri, luerr, nbasis_

  luerr = LSlibconfig%luerr
  lupri = LSlibconfig%lupri
  nbasis_ = int(nbasis, kind=intk)
  call LSlib_get_kinetic_mat(k,nbasis_,lupri,luerr)
  end subroutine pylsd_kinetic_energy_matrix

  !> \brief Calculates the nuclear-electron-attraction matrix (from the lsdalton instance)
  !> \author S. Reine
  !> \date 2019-11-14
  !> \param h The nuclear-electron-attraction matrix (allocated outside)
  !> \param nbasis The number of AO basis functions
  subroutine pylsd_nuclear_electron_attraction_matrix(h, nbasis) bind(c)
  integer(c_int), intent(in), value :: nbasis
  real(c_double), intent(inout) :: h(nbasis,nbasis)
  !
  integer :: lupri, luerr, nbasis_

  luerr = LSlibconfig%luerr
  lupri = LSlibconfig%lupri
  nbasis_ = int(nbasis, kind=intk)
  call LSlib_get_nucel_mat(h,nbasis_,lupri,luerr)
  end subroutine pylsd_nuclear_electron_attraction_matrix

  !> \brief Calculates the Coulumb AO matrix (from the lsdalton instance)
  !> \author S. Reine
  !> \date 2019-11-14
  !> \param J The AO Coulomb matrices (allocated outside)
  !> \param D The AO density matrices (allocated outside)
  !> \param nbasis The number of AO basis functions
  !> \param ndmat The number of AO density matrices functions
  subroutine pylsd_coulomb_matrix(J, D, nbasis, ndmat) bind(c)
  integer(c_int), intent(in), value :: nbasis
  integer(c_int), intent(in), value :: ndmat
  real(c_double), intent(inout) :: J(nbasis,nbasis,ndmat)
  real(c_double), intent(in) :: D(nbasis,nbasis,ndmat)
  !
  integer :: lupri, luerr, nbasis_, ndmat_

  luerr = LSlibconfig%luerr
  lupri = LSlibconfig%lupri
  nbasis_ = int(nbasis, kind=intk)
  ndmat_ = int(ndmat, kind=intk)
  call LSlib_get_Coulomb(J,D,nbasis_,ndmat_,lupri,luerr)
  end subroutine pylsd_coulomb_matrix

  !> \brief Calculates the exchange AO matrix (from the lsdalton instance)
  !> \author S. Reine
  !> \date 2019-11-14
  !> \param K The AO exchange matrices (allocated outside)
  !> \param D The AO density matrices (allocated outside)
  !> \param nbasis The number of AO basis functions
  !> \param ndmat The number of AO density matrices functions
  !> \param dsym True if all density matrices are symmetric
  !> \param testElectrons Test whether electron density integrates to the number of electrons
  subroutine pylsd_exchange_matrix(K, D, nbasis, ndmat, dsym, testElectrons) bind(c)
  integer(c_int), intent(in), value :: nbasis
  integer(c_int), intent(in), value :: ndmat
  real(c_double), intent(inout) :: K(nbasis,nbasis,ndmat)
  real(c_double), intent(in) :: D(nbasis,nbasis,ndmat)
  logical(c_bool), intent(in), value :: dsym
  logical(c_bool), intent(in), value :: testElectrons
  !
  integer :: lupri, luerr, nbasis_, ndmat_

  luerr = LSlibconfig%luerr
  lupri = LSlibconfig%lupri
  nbasis_ = int(nbasis, kind=intk)
  ndmat_ = int(ndmat, kind=intk)
  call LSlib_get_exchange(K,D,nbasis_,ndmat_,logical(dsym),lupri,luerr,logical(testElectrons))
  end subroutine pylsd_exchange_matrix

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
  subroutine pylsd_exchange_correlation_matrix(X, D, nbasis, ndmat, EXC, testElectrons) bind(c)
  integer(c_int), intent(in), value :: nbasis
  integer(c_int), intent(in), value :: ndmat
  real(c_double), intent(inout)     :: EXC(ndmat)
  real(c_double), intent(inout)     :: X(nbasis,nbasis,ndmat)
  real(c_double), intent(in)        :: D(nbasis,nbasis,ndmat)
  logical(c_bool), intent(in), value :: testElectrons
  !
  integer                    :: lupri, luerr, nbasis_, ndmat_

  luerr = LSlibconfig%luerr
  lupri = LSlibconfig%lupri
  nbasis_ = int(nbasis, kind=intk)
  ndmat_ = int(ndmat, kind=intk)
  call LSlib_get_XC(X,D,EXC,nbasis_,ndmat_,lupri,luerr,logical(testElectrons))
  end subroutine pylsd_exchange_correlation_matrix

  !> \brief Calculates the AO Fock matrix (from the lsdalton instance)
  !> \author S. Reine
  !> \date 2019-11-14
  !> \param F The AO Fock matrices (allocated outside)
  !> \param D The AO density matrices (allocated outside)
  !> \param nbasis The number of AO basis functions
  !> \param ndmat The number of AO density matrices functions
  subroutine pylsd_fock_matrix(F, D, nbasis, ndmat, testElectrons) bind(c)
  integer(c_int), intent(in), value :: nbasis
  integer(c_int), intent(in), value :: ndmat
  real(c_double), intent(inout) :: F(nbasis,nbasis,ndmat)
  real(c_double), intent(in) :: D(nbasis,nbasis,ndmat)
  logical(c_bool), intent(in), value :: testElectrons
  !
  integer                    :: lupri, luerr, nbasis_, ndmat_

  luerr = LSlibconfig%luerr
  lupri = LSlibconfig%lupri

  nbasis_ = int(nbasis, kind=intk)
  ndmat_ = int(ndmat, kind=intk)
  call LSlib_get_fock(F,D,nbasis_,ndmat_,.TRUE.,lupri,luerr,logical(testElectrons))

  end subroutine pylsd_fock_matrix

  !> \brief Calculates the MOs by diagonalization (from the lsdalton instance)
  !> \author S. Reine
  !> \date 2019-11-20
  !> \param C The molecular-orbital coefficients (allocated outside)
  !> \param E The molecular-orbital energies (allocated outside)
  !> \param H The AO Hamiltonian matrix (allocated outside)
  !> \param S The AO overlap matrix (allocated outside)
  !> \param nbasis The number of AO basis functions
  subroutine pylsd_diagonalize(C, E, H, S, nbasis) bind(c)
  integer(c_int), intent(in), value :: nbasis
  real(c_double), intent(inout) :: C(nbasis,nbasis)
  real(c_double), intent(inout) :: E(nbasis)
  real(c_double), intent(in) :: H(nbasis,nbasis)
  real(c_double), intent(in) :: S(nbasis,nbasis)
  !
  integer                    :: lupri, luerr, nbasis_

  luerr = LSlibconfig%luerr
  lupri = LSlibconfig%lupri
  nbasis_ = int(nbasis, kind=intk)
  call LSlib_diagonalize(C,E,H,S,nbasis_,lupri,luerr)

  end subroutine pylsd_diagonalize

  !> \brief Calculates the AO density from MOs obtained by diagonalization (from the lsdalton instance)
  !> \author S. Reine
  !> \date 2020-02-12
  !> \param D The AO density matrix (allocated outside)
  !> \param H The AO Hamiltonian matrix (allocated outside)
  !> \param S The AO overlap matrix (allocated outside)
  !> \param nbasis The number of AO basis functions
  subroutine pylsd_diagonal_density(D, H, S, nbasis) bind(c)
  integer(c_int), intent(in), value :: nbasis
  real(c_double), intent(inout) :: D(nbasis,nbasis)
  real(c_double), intent(in) :: H(nbasis,nbasis)
  real(c_double), intent(in) :: S(nbasis,nbasis)
  !
  integer                    :: lupri, luerr, nbasis_

  luerr = LSlibconfig%luerr
  lupri = LSlibconfig%lupri
  nbasis_ = int(nbasis, kind=intk)
  call LSlib_diagonal_density(D, H, S, nbasis_, lupri, luerr)

  end subroutine pylsd_diagonal_density

  !> \brief Calculates the electron-repulsion integrals (ERIs) (from the lsdalton instance)
  !> \author S. Reine
  !> \date 2019-11-25
  !> \param eri The integral tensor
  !> \param dims The integral-tensor dimensions 5-dim (allocated outside)
  !> \param spec AO and operator specifications 
  subroutine pylsd_eri(eri, dims, spec) bind(c)
  integer(c_int), intent(in)      :: dims(5)
  real(c_double)                  :: eri(dims(1),dims(2),dims(3),dims(4),dims(5))
  character(kind = c_char, len=1) :: spec(6)
  !
  integer   :: lupri, luerr, dims_(5)

  luerr = LSlibconfig%luerr
  lupri = LSlibconfig%lupri
  dims_ = int(dims, kind=intk)
  call LSlib_get_eri(eri,dims_,spec(1:5),.FALSE.,lupri,luerr)

  end subroutine pylsd_eri
end module pylsdalton
