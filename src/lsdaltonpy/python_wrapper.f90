module lsdalton_python_wrapper

   use, intrinsic :: iso_c_binding

   use lslib_state
   use precision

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
   subroutine lspy_create(dalfile, len_dalfile, molfile, len_molfile) bind(c)
   integer(c_int), value, intent(in) :: len_dalfile, len_molfile
   character(kind=c_char, len=1), intent(in) :: dalfile(len_dalfile), molfile(len_molfile)
   integer :: lupri, luerr
   logical :: OnMaster

   OnMaster       = .TRUE.
   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri

   call LSlib_init(OnMaster,lupri,luerr, &
        & carray_to_fstring(dalfile, len_dalfile), &
        & carray_to_fstring(molfile, len_molfile))

   end subroutine lspy_create

   !> \brief Destroys the lsdalton instance
   !> \author S. Reine
   !> \date 2019-11-13
   subroutine lspy_destroy() bind(c)
   integer :: lupri, luerr
   logical :: OnMaster

   OnMaster       = .TRUE.
   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   call LSlib_free(OnMaster,lupri,luerr)

   end subroutine lspy_destroy

   !> \brief Return the number of atoms (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-13
   function lspy_natoms() result(natoms) bind(c)
   integer(c_int) :: natoms
   integer :: nbast,natoms_,nelectrons

   call LSlib_get_dimensions(nbast,natoms_,nelectrons,LSlibconfig%lupri,LSlibconfig%luerr)
   natoms = int(natoms_, kind=c_int)

   end function lspy_natoms

   !> \brief Return the number of AO basis functions (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-13
   function lspy_nbasis() result(nbast) bind(c)
   integer(c_int) :: nbast
   integer :: natoms,nelectrons,nbast_

   call LSlib_get_dimensions(nbast_,natoms,nelectrons,LSlibconfig%lupri,LSlibconfig%luerr)
   nbast = int(nbast_, kind=c_int)

   end function lspy_nbasis

   !> \brief Return the number of atoms (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-13
   function lspy_nauxbasis() result(nbast) bind(c)
   integer, external :: lslib_get_naux
   integer(c_int) :: nbast
   integer :: natoms,nelectrons

   nbast = int(LSlib_get_nAux(LSlibconfig%lupri,LSlibconfig%luerr), kind=c_int)

   end function lspy_nauxbasis

   !> \brief Return the number of electrons (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-13
   function lspy_nelectrons() result(nelectrons) bind(c)
   integer(c_int) :: nelectrons
   integer :: nbast,natoms,nelectrons_

   call LSlib_get_dimensions(nbast,natoms,nelectrons_,LSlibconfig%lupri,LSlibconfig%luerr)
   nelectrons = int(nelectrons_, kind=c_int)

   end function lspy_nelectrons

   !> \brief Calculates the overlap matrix (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-13
   !> \param S The overlap matrix (allocated outside)
   !> \param nbasis The number of AO basis functions
   subroutine lspy_overlap_matrix(S, nbasis) bind(c)
   integer(c_int), intent(in), value :: nbasis
   real(c_double), intent(inout) :: S(nbasis,nbasis)

   integer :: lupri, luerr, nbasis_

   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   nbasis_ = int(nbasis, kind=intk)
   call LSlib_get_overlap(S,nbasis_,lupri,luerr)
   end subroutine lspy_overlap_matrix

   !> \brief Calculates the kinetic-energy matrix (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-14
   !> \param k The kinetic-energy matrix (allocated outside)
   !> \param nbasis The number of AO basis functions
   subroutine lspy_kinetic_energy_matrix(k, nbasis) bind(c)
   integer(c_int), intent(in), value :: nbasis
   real(c_double), intent(inout) :: k(nbasis,nbasis)

   integer :: lupri, luerr, nbasis_

   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   nbasis_ = int(nbasis, kind=intk)
   call LSlib_get_kinetic_mat(k,nbasis_,lupri,luerr)
   end subroutine lspy_kinetic_energy_matrix

   !> \brief Calculates the nuclear-electron-attraction matrix (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-14
   !> \param h The nuclear-electron-attraction matrix (allocated outside)
   !> \param nbasis The number of AO basis functions
   subroutine lspy_nuclear_electron_attraction_matrix(h, nbasis) bind(c)
   integer(c_int), intent(in), value :: nbasis
   real(c_double), intent(inout) :: h(nbasis,nbasis)
   !
   integer :: lupri, luerr, nbasis_

   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   nbasis_ = int(nbasis, kind=intk)
   call LSlib_get_nucel_mat(h,nbasis_,lupri,luerr)
   end subroutine lspy_nuclear_electron_attraction_matrix

   !> \brief Calculates the Coulumb AO matrix (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-14
   !> \param J The AO Coulomb matrices (allocated outside)
   !> \param D The AO density matrices (allocated outside)
   !> \param nbasis The number of AO basis functions
   !> \param ndmat The number of AO density matrices functions
   subroutine lspy_coulomb_matrix(J, D, nbasis, ndmat) bind(c)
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
   end subroutine lspy_coulomb_matrix

   !> \brief Calculates the exchange AO matrix (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-14
   !> \param K The AO exchange matrices (allocated outside)
   !> \param D The AO density matrices (allocated outside)
   !> \param nbasis The number of AO basis functions
   !> \param ndmat The number of AO density matrices functions
   !> \param dsym True if all density matrices are symmetric
   !> \param testElectrons Test whether electron density integrates to the number of electrons
   subroutine lspy_exchange_matrix(K, D, nbasis, ndmat, dsym, testElectrons) bind(c)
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
   end subroutine lspy_exchange_correlation_matrix

   !> \brief Calculates the AO Fock matrix (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-14
   !> \param F The AO Fock matrices (allocated outside)
   !> \param D The AO density matrices (allocated outside)
   !> \param nbasis The number of AO basis functions
   !> \param ndmat The number of AO density matrices functions
   subroutine lspy_fock_matrix(F, D, nbasis, ndmat, testElectrons) bind(c)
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

   end subroutine lspy_diagonalize

   !> \brief Calculates the electron-repulsion integrals (ERIs) (from the lsdalton instance)
   !> \author S. Reine
   !> \date 2019-11-25
   !> \param eri The integral tensor
   !> \param dims The integral-tensor dimensions 5-dim (allocated outside)
   !> \param spec AO and operator specifications 
   subroutine lspy_eri(eri, dims, spec) bind(c)
   integer(c_int), intent(in)      :: dims(5)
   real(c_double)                  :: eri(dims(1),dims(2),dims(3),dims(4),dims(5))
   character(kind = c_char, len=1) :: spec(6)
   !
   integer   :: lupri, luerr, dims_(5)

   luerr = LSlibconfig%luerr
   lupri = LSlibconfig%lupri
   dims_ = int(dims, kind=intk)
   call LSlib_get_eri(eri,dims_,spec(1:5),.FALSE.,lupri,luerr)

   end subroutine lspy_eri

   ! \brief Convert a C string into a Fortran string.
   ! \param[in] array_c a null-terminated C string in a character array.
   ! \return string_f03 Fortran character string (without null termination).
   pure function carray_to_fstring(array_c, len_array_c) result(string_f03)
     integer(c_int), intent(in) :: len_array_c
     character(kind=c_char, len=1), intent(in) :: array_c(len_array_c)
     character(len=len_array_c-1) :: string_f03

     integer(c_int) :: i

     ! Don't copy any (presumably garbage) from beyond the null character.
     string_f03 = ''
     do i = 1, len_array_c-1
        if (array_c(i) == c_null_char) exit
        string_f03(i:i) = array_c(i)
     end do
   end function

 end module lsdalton_python_wrapper
