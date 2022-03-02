!> @file
!> Contains general library routines for integral evaluation

!> \brief Used to initialize LSlib functionality- must be called prior to other LSlib calls
!> \author S. Reine
!> \date 2014-01-22
!> \param lupri The print unit
!> \param luerr The error unit
SUBROUTINE LSlib_init(OnMaster,lupri,luerr,dalfile,molfile,use_mpicomm, lsmpicomm)
use precision
use lslib_state
use configuration, only: config_set_default_config, config_read_input
use daltoninfo, only: ls_init
implicit none
logical,intent(IN),optional :: OnMaster
logical,intent(IN) :: use_mpicomm
integer,intent(IN) :: lsmpicomm
integer,intent(INOUT)     :: lupri,luerr
character(len=*),intent(in) :: dalfile, molfile
!
logical :: dodft, main_process

! For the origin of this contraption: http://www.cs.rpi.edu/~szymansk/OOF90/bugs.html#1
main_process = .false.
if (present(onmaster)) then
   if (onmaster) main_process = .true.
endif

if (use_mpicomm) then
#ifndef VAR_MPI
  call lsquit('Error in LSlib_init. Use of MPICOMM only premitted for MPI builds', lupri)
#else
  call LSlib_set_external_comm(lsmpicomm)
#endif
endif

call lsinit_all(main_process,lupri,luerr,tstart,tend)

IF (main_process) THEN
  call config_set_default_config(LSlibconfig)
  call config_read_input(LSlibconfig,lupri,luerr,dalfile,molfile)
  doDFT = LSlibconfig%opt%calctype.EQ.LSlibconfig%opt%dftcalc
  call ls_init(ls,lupri,luerr,nbasis,LSlibconfig%integral,dodft,.false.,.false.,&
       & dalfile,molfile)
  state_set = .TRUE.
ENDIF

END SUBROUTINE LSlib_init

SUBROUTINE LSlib_free(OnMaster,lupri,luerr,meminfo_slaves)
use precision
use lslib_state
use configuration, only: config_shutdown, config_free
use daltoninfo, only: ls_free
implicit none
logical,intent(IN),optional :: OnMaster
integer,intent(INOUT)       :: lupri,luerr
Logical,optional            :: meminfo_slaves
!
logical :: memslave, main_process

main_process = .false.
if (present(onmaster)) then
   if (onmaster) main_process = .true.
endif

IF (main_process) THEN
  call ls_free(ls)
  call config_shutdown(LSlibconfig)
  call config_free(LSlibconfig)
  state_set = .FALSE.
ENDIF

memslave = .FALSE.
IF (present(meminfo_slaves)) then
   if (meminfo_slaves) memslave = meminfo_slaves
endif

call lsfree_all(main_process,lupri,luerr,tstart,tend,memslave)

END SUBROUTINE LSlib_free

#ifdef VAR_MPI
SUBROUTINE LSlib_set_external_comm(external_comm)
use infpar_module, only : call_mpi_init
use lsmpi_param,    only : MPI_COMM_LSDALTON
use precision,     only : ls_mpik
implicit none
integer(kind=ls_mpik),intent(IN) :: external_comm

MPI_COMM_LSDALTON = external_comm
call_mpi_init = .FALSE.

END SUBROUTINE LSlib_set_external_comm

SUBROUTINE LSlib_exit_slave()
use infpar_module,      only : infpar
use lsmpi_Bcast,         only : ls_mpibcast
use LSparameters, only : LSMPIQUIT
use lslib_state
implicit none

CALL ls_mpibcast(LSMPIQUIT,infpar%master,ls%setting%comm)

END SUBROUTINE LSlib_exit_slave
#endif

!> \brief Returns the number of basis functions
!> \author S. Reine
!> \date 2013-01-20
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_dimensions(nbast,natoms,nelectrons,lupri,luerr)
  use precision
  use TYPEDEF  
  use TYPEDEFTYPE  
  use Matrix_module
  use Matrix_Operations
  use ls_Integral_Interface
  use daltonInfo
  use integralinterfaceMod
  use memory_handling
  use lslib_state
IMPLICIT NONE
Integer,intent(OUT) :: nbast,natoms,nelectrons
Integer,intent(IN)  :: lupri,luerr
!
IF (.NOT.state_set) CALL LSQUIT('LSlib_get_dimensions error: LSlib not initialized',lupri)
!
nbast      = nbasis
natoms     = ls%input%MOLECULE%nAtoms
nelectrons = ls%input%MOLECULE%nelectrons

END SUBROUTINE LSlib_get_dimensions

!> \brief Read and return an LSDalton matrix from file
!> \author S. Reine
!> \date 2020-11-03
!> \param full_mat return matrix
!> \param filename name of the matrix file
!> \param N matrix dimension
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_read_matrix(full_mat,filename,N,lupri,luerr)
  use precision
  use TYPEDEF  
  use TYPEDEFTYPE  
  use Matrix_module
  use Matrix_Operations
  use ls_Integral_Interface
  use daltonInfo
  use integralinterfaceMod
  use memory_handling
  use lslib_state
  use files, only:lsopen,lsclose
IMPLICIT NONE
Integer,intent(IN)          :: N,lupri,luerr
real(realk), intent(INOUT)  :: full_mat(N,N)
character(len=*),intent(in) :: filename
!
type(matrix) :: mat
integer      :: nbast, iunit
logical      :: mat_exsist, OnMaster

INQUIRE(file=filename,EXIST=mat_exsist)
!
IF (.NOT.state_set) CALL LSQUIT('LSlib_read_matrix error: LSlib not initialized',lupri)
IF (N.NE.nbasis) CALL LSQUIT('LSlib_read_matrix error: mismatching dimensions',lupri)
If (.NOT. mat_exsist) CALL LSQUIT('LSlib_read_matrix error: file does not exsist',lupri)

call mat_init(mat,N,N)

iunit = -1
call lsopen(iunit,filename,'OLD','UNFORMATTED')
rewind iunit
OnMaster = .TRUE.
call mat_read_from_disk(iunit,mat,OnMaster)
call lsclose(iunit,'KEEP')

call mat_to_full(mat,1E0_realk,full_mat)

call mat_free(mat)

END SUBROUTINE LSlib_read_matrix

!> \brief Write matrix as LSDalton matrix file
!> \author S. Reine
!> \date 2020-11-03
!> \param full_mat matrix to be written to file
!> \param filename name of the matrix file
!> \param N matrix dimension
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_write_matrix(full_mat,filename,overwrite,N,lupri,luerr)
  use precision
  use TYPEDEF  
  use TYPEDEFTYPE  
  use Matrix_module
  use Matrix_Operations
  use ls_Integral_Interface
  use daltonInfo
  use integralinterfaceMod
  use memory_handling
  use lslib_state
  use files, only:lsopen,lsclose
IMPLICIT NONE
Integer,intent(IN)           :: N,lupri,luerr
Logical,intent(IN)           :: overwrite
real(realk), intent(IN)      :: full_mat(N,N)
character(len=*),intent(in) :: filename
!
type(matrix) :: mat
integer      :: nbast, iunit
logical      :: mat_exsist, OnMaster

INQUIRE(file=filename,EXIST=mat_exsist)
!
IF (.NOT.state_set) CALL LSQUIT('LSlib_write_matrix error: LSlib not initialized',lupri)
IF (N.NE.nbasis) CALL LSQUIT('LSlib_write_matrix error: mismatching dimensions',lupri)
If (mat_exsist.AND..NOT.overwrite) CALL LSQUIT('LSlib_write_matrix error: file already exsist',lupri)

call mat_init(mat,N,N)

call mat_set_from_full(full_mat,1E0_realk,mat)

iunit = -1
call lsopen(iunit,filename,'NEW','UNFORMATTED')
rewind iunit
OnMaster = .TRUE.
call mat_write_to_disk(iunit,mat,OnMaster)
call lsclose(iunit,'KEEP')

call mat_free(mat)

END SUBROUTINE LSlib_write_matrix


!> \brief Returns the number of auxiliary-basis functions (used for density fitting; Aux= in molecule input)
!> \author S. Reine
!> \date 2019-11-25
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
INTEGER FUNCTION LSlib_get_nAux(lupri,luerr)
use precision
use lslib_state
use molecule_module, only : getMolecularDimensions
IMPLICIT NONE
integer,intent(IN) :: lupri,luerr
!
integer :: nAtoms,nBast,nAux
!
IF (.NOT.state_set) CALL LSQUIT('LSlib_get_dimensions error: LSlib not initialized',lupri)

call getMolecularDimensions(ls%input%MOLECULE,nAtoms,nBast,nAux)
LSlib_get_nAux = nAux

END FUNCTION LSlib_get_nAux

!> \brief Calculates the overlap AO-matrix
!> \author S. Reine
!> \date 2013-01-20
!> \param S The overlap AO-matrix
!> \param nbast The number of oribtals
!> \param nderiv The total number of derivative components (geometric and magnetic)
!> \param geoOrder The geometrical derivative order
!> \param magOrder The magnetic derivative order
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_overlap(S,nbast,nderiv,geoOrder,magOrder,lupri,luerr)
  use precision
  use Matrix_module
  use Matrix_Operations
  use integralinterfaceMod
  use memory_handling
  use lslib_state
IMPLICIT NONE
Integer,intent(in)      :: nbast,lupri,luerr,geoOrder,magOrder,nderiv
Real(realk),intent(out) :: S(nbast,nbast,nderiv)
!
TYPE(MATRIX),pointer :: h(:)
Integer              :: mtype_save, mynum, nodtot, ierr, ideriv, nAtoms
logical :: dogeo, domag
integer, external :: num_geo_packed

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_overlap error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_get_overlap. Basis-function mismatch',lupri)


dogeo = geoOrder.GE.1
domag = magOrder.GE.1

IF (dogeo.AND.domag) CALL LSQUIT('LSlib_get_overlap error: Mixed geometrical and magnetic derivatives not implemented',lupri)
IF (magOrder.GT.1) CALL LSQUIT('LSlib_get_overlap error: Magnetic derivative order higher than 1 not implemented',lupri)

!this will most likely fail for MPI ask Thomas (or call call mat_select_type)
mtype_save = matrix_type
matrix_type = mtype_dense
allocate(h(nderiv))
DO ideriv=1,nderiv
  CALL mat_init(h(ideriv),nbast,nbast)
  CALL mat_zero(h(ideriv))
ENDDO

IF (domag) THEN !Magnetic deriavtive
  if (nderiv.NE.3) CALL LSQUIT('LSlib_get_overlap error: magnetic nderiv mismatch',lupri)
  call II_get_magderivOverlap(h,ls%setting,lupri,luerr)
ELSE IF (dogeo) THEN !Geometric deriavtive
  if (num_geo_packed(ls%input%MOLECULE%nAtoms,geoOrder).NE.nderiv) &
     & CALL LSQUIT('LSlib_get_overlap error: geometric nderiv mismatch',lupri)
  call II_get_hodi_1el_mat(lupri,luerr,ls%setting,h,'overlap',nbast,nbast,nderiv,1,geoOrder)
ELSE !Default, not derivative order
  if (nderiv.NE.1) CALL LSQUIT('LSlib_get_overlap error: nderiv not 1 for undifferentiated case',lupri)
  call II_get_overlap(lupri,luerr,ls%setting,h(1))
ENDIF

DO ideriv=1,nderiv
  call dcopy(nbast*nbast,h(ideriv)%elms,1,S(1,1,ideriv),1)
  CALL mat_free(h(ideriv))
ENDDO
deallocate(h)
matrix_type = mtype_save

END SUBROUTINE LSlib_get_overlap

!> \brief Calculates the Fock/Kohn-Sham AO-matrix
!> \author S. Reine
!> \date 2013-01-22
!> \param F The Fock/KS AO-matrix
!> \param D The AO density-matrix
!> \param nbast The number of oribtals
!> \param ndmat The number of density matrices
!> \param dsym True if all density matrices are symmetric
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The default error-unit. If -1 on input it opens default LSDALTON.ERR
!> \param testElectrons Test # of electons for XC quadrature
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_Fock(F,D,nbast,ndmat,nderiv,geoOrder,magOrder,dsym,lupri,luerr,testElectrons)
  use precision
  use Matrix_module
  use Matrix_Operations
  use integralinterfaceMod
  use memory_handling
  use lslib_state
  use dal_interface, only: di_get_fock_lsdalton
IMPLICIT NONE
Integer,intent(in)      :: nbast,ndmat,nderiv,geoOrder,magOrder,lupri,luerr
Real(realk),intent(inout) :: F(nbast,nbast,ndmat)
Real(realk),intent(in)  :: D(nbast,nbast,ndmat)
Logical,intent(IN)      :: Dsym
Logical,optional        :: testElectrons
!
TYPE(MATRIX),target  :: Fmat(ndmat),Dmat(ndmat)
Integer              :: mtype_save, idmat
Real(realk)          :: Etotal(ndmat)
Type(matrix)         :: h1mat
logical              :: dogeo, domag

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_Fock error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_get_Fock. Basis-function mismatch',lupri)

dogeo = geoOrder.GE.1
domag = magOrder.GE.1

IF (dogeo.AND.domag) CALL LSQUIT('LSlib_get_Fock error: Mixed geometrical and magnetic derivatives not implemented',lupri)
IF (magOrder.GT.0) CALL LSQUIT('LSlib_get_Fock error: Magnetic derivative order higher than 0 not implemented',lupri)
IF (geoOrder.GT.0) CALL LSQUIT('LSlib_get_Fock error: Geometric derivative order higher than 0 not implemented',lupri)

!this will most likely fail for ScaLapack
mtype_save = matrix_type
matrix_type = mtype_dense
DO idmat=1,ndmat
  CALL mat_init(Fmat(idmat),nbast,nbast)
  call mat_zero(Fmat(idmat))
  CALL mat_init(Dmat(idmat),nbast,nbast)
  call dcopy(nbast*nbast,D(1,1,idmat),1,Dmat(idmat)%elms,1)
ENDDO

CALL mat_init(h1mat,nbast,nbast)
call II_get_h1(lupri,luerr,ls%setting,h1mat) 

IF (PRESENT(testElectrons)) ls%setting%scheme%dft%testNelectrons = testElectrons

call di_get_fock_LSDALTON(Dmat,h1mat,Fmat,ndmat,Etotal,lupri,luerr,ls)
CALL mat_free(h1mat)

DO idmat=1,ndmat
  call dcopy(nbast*nbast,Fmat(idmat)%elms,1,F(1,1,idmat),1)
  CALL mat_free(Fmat(idmat))
  CALL mat_free(Dmat(idmat))
ENDDO

matrix_type = mtype_save

END SUBROUTINE LSlib_get_Fock

!> \brief Calculates the Coulomb AO-matrix
!> \author S. Reine
!> \date 2013-01-22
!> \param J The Coulomb AO-matrix
!> \param D The AO density-matrix
!> \param nbast The number of oribtals
!> \param ndmat The number of density matrices
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_Coulomb(J,D,nbast,ndmat,nderiv,geoOrder,magOrder,lupri,luerr)
  use precision
  use Matrix_module
  use Matrix_Operations
  use integralinterfaceMod
  use memory_handling
  use lslib_state
IMPLICIT NONE
Integer,intent(in)      :: nbast,ndmat,nderiv,geoOrder,magOrder,lupri,luerr
Real(realk),intent(out) :: J(nbast,nbast,nderiv*ndmat)
Real(realk),intent(in)  :: D(nbast,nbast,ndmat)
!
TYPE(MATRIX),pointer  :: Jmat(:)
TYPE(MATRIX),target   :: Dmat(ndmat)
TYPE(MATRIX),pointer  :: Jp(:),Dp(:)
Integer               :: mtype_save, idmat, ideriv, iderivmat
logical               :: dogeo, domag
integer, external     :: num_geo_packed
real(realk),parameter :: D05 = 0.5_realk

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_Coulomb error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_get_Coulomb. Basis-function mismatch',lupri)

dogeo = geoOrder.GE.1
domag = magOrder.GE.1

IF (dogeo.AND.domag) CALL LSQUIT('LSlib_get_Coulomb error: Mixed geometrical and magnetic derivatives not implemented',lupri)
IF (magOrder.GT.1) CALL LSQUIT('LSlib_get_Coulomb error: Magnetic derivative order higher than 1 not implemented',lupri)

!this will most likely fail for ScaLapack
mtype_save = matrix_type
matrix_type = mtype_dense

allocate(Jmat(nderiv*ndmat))
iderivmat = 0
DO idmat=1,ndmat
  CALL mat_init(Dmat(idmat),nbast,nbast)
  call dcopy(nbast*nbast,D(1,1,idmat),1,Dmat(idmat)%elms,1)
  DO ideriv=1,nderiv
    iderivmat = iderivmat + 1
    CALL mat_init(Jmat(iderivmat),nbast,nbast)
  ENDDO
ENDDO

IF (domag) THEN !Magnetic deriavtive
  if (nderiv.NE.3) CALL LSQUIT('LSlib_get_Coulomb error: magnetic nderiv mismatch',lupri)
  DO idmat=1,ndmat
    Jp => Jmat(1+(idmat-1)*nderiv:idmat*nderiv)
    Dp => Dmat(idmat:idmat)
    call II_get_magderivJ(lupri,luerr,ls%setting,nbast,Dp,Jp)
  ENDDO
ELSE IF (dogeo) THEN !Geometric deriavtive
  if (num_geo_packed(ls%input%MOLECULE%nAtoms,geoOrder).NE.nderiv) &
     & CALL LSQUIT('LSlib_get_Coulomb error: geometric nderiv mismatch',lupri)
  call II_get_hodi_eri_contract1(lupri,luerr,ls%setting,Jmat,Dmat,ndmat,3,4,&
     &                           nbast,nbast,nbast,nbast,nderiv,geoOrder,.FALSE.)
ELSE !Default, not derivative order
  if (nderiv.NE.1) CALL LSQUIT('LSlib_get_Coulomb error: nderiv not 1 for undifferentiated case',lupri)
  CALL II_get_coulomb_mat(lupri,luerr,ls%setting,Dmat,Jmat,ndmat)
ENDIF



iderivmat = 0
DO idmat=1,ndmat
  DO ideriv=1,nderiv
    iderivmat = iderivmat + 1
    call dcopy(nbast*nbast,Jmat(iderivmat)%elms,1,J(1,1,iderivmat),1)
    CALL mat_free(Jmat(iderivmat))
  ENDDO
  CALL mat_free(Dmat(idmat))
ENDDO
deallocate(Jmat)

!Scale to remove the factor two assumed for closed-shelled system (internally in II_get_coulomb_mat)
call dscal(nbast*nbast*nderiv*ndmat,D05,J,1)

matrix_type = mtype_save

END SUBROUTINE LSlib_get_Coulomb

!> \brief Calculates the Exchange AO-matrix
!> \author S. Reine
!> \date 2013-01-22
!> \param K The Exchange AO-matrix
!> \param D The AO density-matrix
!> \param nbast The number of oribtals
!> \param ndmat The number of density matrices
!> \param dsym True if all density matrices are symmetric
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_Exchange(K,D,nbast,ndmat,dsym,nderiv,geoOrder,magOrder,lupri,luerr,testElectrons)
  use precision
!  use TYPEDEF  
!  use TYPEDEFTYPE  
  use Matrix_module
  use Matrix_Operations
!  use ls_Integral_Interface
!  use daltonInfo
  use integralinterfaceMod
  use memory_handling
  use lslib_state
IMPLICIT NONE
Integer,intent(in)      :: nbast,ndmat,nderiv,geoOrder,magOrder,lupri,luerr
Real(realk),intent(out) :: K(nbast,nbast,nderiv*ndmat)
Real(realk),intent(in)  :: D(nbast,nbast,ndmat)
Logical,intent(IN)      :: Dsym
Logical,optional        :: testElectrons
!
TYPE(MATRIX),pointer :: Kmat(:)
TYPE(MATRIX),target  :: Dmat(ndmat),dXCmat
Integer              :: mtype_save, idmat, iderivmat, ideriv
real(realk)          :: EdXC,Econt(5)
logical              :: dogeo, domag
TYPE(MATRIX),pointer :: Kp(:),Dp(:)
integer, external    :: num_geo_packed

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_Exchange error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_get_Exchange. Basis-function mismatch',lupri)

dogeo = geoOrder.GE.1
domag = magOrder.GE.1

IF (dogeo.AND.domag) CALL LSQUIT('LSlib_get_exchange error: Mixed geometrical and magnetic derivatives not implemented',lupri)
IF (magOrder.GT.1) CALL LSQUIT('LSlib_get_exchange error: Magnetic derivative order higher than 1 not implemented',lupri)

!this will most likely fail for ScaLapack
mtype_save = matrix_type
matrix_type = mtype_dense
allocate(Kmat(nderiv*ndmat))
iderivmat = 0
DO idmat=1,ndmat
  CALL mat_init(Dmat(idmat),nbast,nbast)
  call dcopy(nbast*nbast,D(1,1,idmat),1,Dmat(idmat)%elms,1)
  DO ideriv=1,nderiv
    iderivmat = iderivmat + 1
    CALL mat_init(Kmat(iderivmat),nbast,nbast)
    call mat_zero(Kmat(iderivmat))
  ENDDO
ENDDO

IF (domag) THEN !Magnetic deriavtive
  IF (ls%input%dalton%ADMM_EXCHANGE) &
     & CALL LSQUIT('LSlib_get_exchange error: ADMM not available for magnetic derivative case',lupri)
  if (nderiv.NE.3) CALL LSQUIT('LSlib_get_exchange error: magnetic nderiv mismatch',lupri)
  DO idmat=1,ndmat
    Kp => Kmat(1+(idmat-1)*nderiv:idmat*nderiv)
    Dp => Dmat(idmat:idmat)
    call II_get_magderivK(lupri,luerr,ls%setting,nbast,Dp,Kp)
  ENDDO
ELSE IF (dogeo) THEN !Geometric deriavtive
  IF (ls%input%dalton%ADMM_EXCHANGE) &
     & CALL LSQUIT('LSlib_get_exchange error: ADMM not available for geometric derivative case',lupri)
  if (num_geo_packed(ls%input%MOLECULE%nAtoms,geoOrder).NE.nderiv) &
     & CALL LSQUIT('LSlib_get_exchange error: geometric nderiv mismatch',lupri)
  call II_get_hodi_eri_contract1(lupri,luerr,ls%setting,Kmat,Dmat,ndmat,2,4,&
     &                           nbast,nbast,nbast,nbast,nderiv,geoOrder,.FALSE.)
ELSE !Default, not derivative order
  if (nderiv.NE.1) CALL LSQUIT('LSlib_get_exchange error: nderiv not 1 for undifferentiated case',lupri)
  IF (ls%input%dalton%ADMM_EXCHANGE) THEN
    IF (present(testElectrons)) ls%setting%scheme%dft%testNelectrons = testElectrons
    call mat_init(dXCmat,nbast,nbast)
    DO idmat=1,ndmat
      CALL II_get_admm_exchange_mat(LUPRI,LUERR,ls%SETTING,ls%optlevel,Dmat(idmat),Kmat(idmat),dXCmat,1,EdXC,Dsym,Econt,.FALSE.)
      call mat_daxpy(1.E0_realk,dXCmat,Kmat(idmat))
    ENDDO
    CALL mat_free(dXCmat)
  ELSE
    CALL II_get_exchange_mat(lupri,luerr,ls%setting,Dmat,ndmat,Dsym,Kmat)
  ENDIF
ENDIF

iderivmat = 0
DO idmat=1,ndmat
  DO ideriv=1,nderiv
    iderivmat = iderivmat + 1
    call dcopy(nbast*nbast,Kmat(iderivmat)%elms,1,K(1,1,iderivmat),1)
    CALL mat_free(Kmat(iderivmat))
  ENDDO
  CALL mat_free(Dmat(idmat))
ENDDO
deallocate(Kmat)

matrix_type = mtype_save

END SUBROUTINE LSlib_get_Exchange

!> \brief Calculates the exchange-correlation AO-matrix
!> \author S. Reine
!> \date 2013-01-23
!> \param XC The AO XC-matrix
!> \param D The AO density-matrix
!> \param EXC The XC energy
!> \param testElectrons The number of oribtals
!> \param nbast The number of oribtals
!> \param ndmat The number of density matrices
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_XC(XC,D,EXC,nbast,ndmat,nderiv,geoOrder,magOrder,lupri,luerr,testElectrons)
  use precision
  use Matrix_module
  use Matrix_Operations
  use memory_handling
  use II_XC_interfaceModule
  use lslib_state
IMPLICIT NONE
Integer,intent(in)      :: nbast,ndmat,nderiv,geoOrder,magOrder,lupri,luerr
Real(realk),intent(out) :: XC(nbast,nbast,ndmat),EXC(ndmat)
Real(realk),intent(in)  :: D(nbast,nbast,ndmat)
logical,intent(in)      :: testElectrons
!
TYPE(MATRIX),target  :: XCmat(ndmat),Dmat(ndmat)
Integer              :: mtype_save, idmat
logical              :: dogeo, domag

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_XC error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_get_XC. Basis-function mismatch',lupri)

dogeo = geoOrder.GE.1
domag = magOrder.GE.1

IF (dogeo.AND.domag) CALL LSQUIT('LSlib_get_XC error: Mixed geometrical and magnetic derivatives not implemented',lupri)
IF (magOrder.GT.0) CALL LSQUIT('LSlib_get_XC error: Magnetic derivative order higher than 0 not implemented',lupri)
IF (geoOrder.GT.0) CALL LSQUIT('LSlib_get_XC error: Geometric derivative order higher than 0 not implemented',lupri)

!this will most likely fail for ScaLapack
mtype_save = matrix_type
matrix_type = mtype_dense
DO idmat=1,ndmat
  CALL mat_init(XCmat(idmat),nbast,nbast)
  call mat_zero(XCmat(idmat))
  CALL mat_init(Dmat(idmat),nbast,nbast)
  call dcopy(nbast*nbast,D(1,1,idmat),1,Dmat(idmat)%elms,1)
ENDDO

ls%setting%scheme%dft%testNelectrons = testElectrons
IF (ls%setting%do_dft) THEN
  CALL II_get_xc_Fock_mat(lupri,luerr,ls%setting,nbast,Dmat,XCmat,EXC,ndmat)
ENDIF

DO idmat=1,ndmat
  call dcopy(nbast*nbast,XCmat(idmat)%elms,1,XC(1,1,idmat),1)
  CALL mat_free(XCmat(idmat))
  CALL mat_free(Dmat(idmat))
ENDDO

matrix_type = mtype_save

END SUBROUTINE LSlib_get_XC


!> \brief Calculates the one-electron AO-matrix
!> \author S. Reine
!> \date 2010-02-26
!> \param h1 The one-electron AO-matrix
!> \param nbast The number of oribtals
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_h1(h1,nbast,lupri,luerr)
  use precision
  use TYPEDEF  
  use TYPEDEFTYPE  
  use Matrix_module
  use Matrix_Operations
  use ls_Integral_Interface
  use daltonInfo
  use integralinterfaceMod
  use memory_handling
  use lslib_state
IMPLICIT NONE
Integer,intent(in)      :: nbast,lupri,luerr
Real(realk),intent(out) :: h1(nbast,nbast)
!
TYPE(MATRIX),target :: h
Integer             :: mtype_save

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_h1 error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_get_h1. Basis-function mismatch',lupri)

!this will most likely fail for MPI ask Thomas (or call call mat_select_type)
mtype_save = matrix_type
matrix_type = mtype_dense
CALL mat_init(h,nbast,nbast)

CALL II_get_h1(lupri,luerr,ls%setting,h)

call dcopy(nbast*nbast,h%elms,1,h1,1)

CALL mat_free(h)
matrix_type = mtype_save

END SUBROUTINE LSlib_get_h1

!> \brief Calculates the kinetic-energy AO-matrix
!> \author S. Reine
!> \date 2019-11-14
!> \param h1 The kinetic-energy AO-matrix
!> \param nbast The number of oribtals
!> \param nDeriv The number of derivative components
!> \param geoOrder The geometrical-derivative order
!> \param magOrder The magnetical-derivative order
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_kinetic_mat(h1,nbast,nDeriv,geoOrder,magOrder,lupri,luerr)
  use precision
  use TYPEDEF  
  use TYPEDEFTYPE  
  use Matrix_module
  use Matrix_Operations
  use ls_Integral_Interface
  use daltonInfo
  use integralinterfaceMod
  use memory_handling
  use lslib_state
IMPLICIT NONE
Integer,intent(in)      :: nbast,nDeriv,geoOrder,magOrder,lupri,luerr
Real(realk),intent(out) :: h1(nbast,nbast,nDeriv)
!
TYPE(MATRIX)      :: h(nDeriv)
Integer           :: mtype_save, ideriv
logical           :: dogeo,domag
integer, external :: num_geo_packed

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_kinetic_mat error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_get_kinetic_mat. Basis-function mismatch',lupri)

dogeo = geoOrder.GE.1
domag = magOrder.GE.1

IF (dogeo.AND.domag) CALL LSQUIT('LSlib_get_kinetic_mat error: Mixed geometrical and magnetic derivatives not implemented',lupri)
IF (magOrder.GT.1) CALL LSQUIT('LSlib_get_kinetic_mat error: Magnetic derivative order higher than 1 not implemented',lupri)

mtype_save = matrix_type
matrix_type = mtype_dense
DO ideriv=1,nderiv
  CALL mat_init(h(ideriv),nbast,nbast)
  CALL mat_zero(h(ideriv))
ENDDO

IF (domag) THEN !Magnetic deriavtive
  if (nderiv.NE.3) CALL LSQUIT('LSlib_get_kinetic_mat error: magnetic nderiv mismatch',lupri)
  call LSQUIT('LSlib_get_kinetic_mat, magnetic derivatives not available',lupri)
  !Simen: Some combination of ANGMOM and LONMOM
ELSE IF (dogeo) THEN !Geometric deriavtive
  if (num_geo_packed(ls%input%MOLECULE%nAtoms,geoOrder).NE.nderiv) &
     & CALL LSQUIT('LSlib_get_kinetic_mat error: geometric nderiv mismatch',lupri)
  call II_get_hodi_1el_mat(lupri,luerr,ls%setting,h,'kinetic',nbast,nbast,nderiv,1,geoOrder)
ELSE !Default, not derivative order
  if (nderiv.NE.1) CALL LSQUIT('LSlib_get_kinetic_mat error: nderiv not 1 for undifferentiated case',lupri)
  CALL II_get_kinetic(lupri,luerr,ls%setting,h(1))
ENDIF

DO ideriv=1,nderiv
  call dcopy(nbast*nbast,h(ideriv)%elms,1,h1(1,1,ideriv),1)
  CALL mat_free(h(ideriv))
ENDDO

matrix_type = mtype_save

END SUBROUTINE LSlib_get_kinetic_mat

!> \brief Calculates the nuclear-electron-attraction AO-matrix
!> \author S. Reine
!> \date 2019-11-14
!> \param h1 The nuclear-electron-attraction AO-matrix
!> \param nbast The number of oribtals
!> \param nDeriv The number of derivative components
!> \param geoOrder The geometrical-derivative order
!> \param magOrder The magnetical-derivative order
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_nucel_mat(h1,nbast,nDeriv,geoOrder,magOrder,lupri,luerr)
  use precision
  use TYPEDEF  
  use TYPEDEFTYPE  
  use Matrix_module
  use Matrix_Operations
  use ls_Integral_Interface
  use daltonInfo
  use integralinterfaceMod
  use memory_handling
  use lslib_state
IMPLICIT NONE
Integer,intent(in)      :: nbast,nDeriv,geoOrder,magOrder,lupri,luerr
Real(realk),intent(out) :: h1(nbast,nbast,nDeriv)
!
TYPE(MATRIX)      :: h(nDeriv)
Integer           :: mtype_save, ideriv
logical           :: dogeo,domag
integer, external :: num_geo_packed

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_nucel_mat error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_get_nucel_mat. Basis-function mismatch',lupri)

dogeo = geoOrder.GE.1
domag = magOrder.GE.1

IF (dogeo.AND.domag) CALL LSQUIT('LSlib_get_nucel_mat error: Mixed geometrical and magnetic derivatives not implemented',lupri)
IF (magOrder.GT.1) CALL LSQUIT('LSlib_get_nucel_mat error: Magnetic derivative order higher than 1 not implemented',lupri)

!this will most likely fail for MPI ask Thomas (or call call mat_select_type)
mtype_save = matrix_type
matrix_type = mtype_dense
DO ideriv=1,nderiv
  CALL mat_init(h(ideriv),nbast,nbast)
  CALL mat_zero(h(ideriv))
ENDDO

IF (domag) THEN !Magnetic deriavtive
  if (nderiv.NE.3) CALL LSQUIT('LSlib_get_nucel_mat error: magnetic nderiv mismatch',lupri)
  call LSQUIT('LSlib_get_nucel_mat, magnetic derivatives not available',lupri)
  !Simen: Some combination of ANGMOM and LONMOM
ELSE IF (dogeo) THEN !Geometric deriavtive
  if (num_geo_packed(ls%input%MOLECULE%nAtoms,geoOrder).NE.nderiv) &
     & CALL LSQUIT('LSlib_get_nucel_mat error: geometric nderiv mismatch',lupri)
  call II_get_hodi_1el_mat(lupri,luerr,ls%setting,h,'nucel',nbast,nbast,nderiv,1,geoOrder)
ELSE !Default, not derivative order
  if (nderiv.NE.1) CALL LSQUIT('LSlib_get_nucel_mat error: nderiv not 1 for undifferentiated case',lupri)
  call II_get_nucel_mat(lupri,luerr,ls%setting,h(1))
ENDIF

DO ideriv=1,nderiv
  call dcopy(nbast*nbast,h(ideriv)%elms,1,h1(1,1,ideriv),1)
  CALL mat_free(h(ideriv))
ENDDO

matrix_type = mtype_save

END SUBROUTINE LSlib_get_nucel_mat
!> \brief Calculates the 4-center 2-electron AO electron-repulsion integrals (ERI)
!> \author S. Reine
!> \date 2013-01-20
!> \param eri The 4-center 2-electron AO integrals
!> \param nbast The number of oribtals
!> \param dirac Specifies Dirac or Mulliken notation
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_eri(eri,dims,intspec,dirac,lupri,luerr)
  use precision
  use TYPEDEF  
  use TYPEDEFTYPE  
  use Matrix_module
  use Matrix_Operations
  use ls_Integral_Interface
  use daltonInfo
  use integralinterfaceMod
  use memory_handling
  use lslib_state
IMPLICIT NONE
Integer,intent(in)      :: lupri,luerr
integer, intent(in)     :: dims(5)
character,intent(in)    :: intspec(5)
Real(realk),intent(out) :: eri(dims(1),dims(2),dims(3),dims(4),dims(5))
Logical,intent(IN)      :: dirac

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_4center_eri error: LSlib not initialized',lupri)

CALL II_get_4center_eri(lupri,luerr,ls%setting,eri,&
     & dims(1),dims(2),dims(3),dims(4),intspec,dirac)

END SUBROUTINE LSlib_get_eri

!> \brief Calculates the differentiated 4-center 2-electron AO electron-repulsion integrals (ERI)
!> \author S. Reine
!> \date 2013-01-20
!> \param eri The 4-center 2-electron AO integrals
!> \param nbast The number of oribtals
!> \param geoOrder The the geometry differential order (0 regular integrals, 1 first order integral derivatives, etc.)
!> \param nGeoComp The number of derivative components (1 for 0th order, 3*nAtoms for 1st order, (3*nAtoms)**2 for 2nd, etc.)
!> \param dirac Specifies Dirac or Mulliken notation
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_4center_eri_geoderiv(eri,nbast,geoOrder,nGeoComp,dirac,lupri,luerr)
  use precision
  use TYPEDEF  
  use TYPEDEFTYPE  
  use Matrix_module
  use Matrix_Operations
  use ls_Integral_Interface
  use daltonInfo
  use integralinterfaceMod
  use memory_handling
  use lslib_state
IMPLICIT NONE
Integer,intent(in)      :: nbast,lupri,luerr
Real(realk),intent(out) :: eri(nbast,nbast,nbast,nbast,nGeoComp)
Integer,intent(IN)      :: geoOrder,nGeoComp
Logical,intent(IN)      :: dirac

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_4center_eri_geoderiv error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_get_4center_eri_geoderiv. Basis-function mismatch',lupri)

CALL II_get_hodi_eri_4center(lupri,luerr,ls%setting,eri,nbast,nbast,nbast,nbast,nGeoComp,dirac=dirac,geoderiv=geoOrder)

END SUBROUTINE LSlib_get_4center_eri_geoderiv

!> \brief Calculates the differentiated 1-electron AO integrals
!> \author S. Reine
!> \date 2013-01-20
!> \param 1el The 2-center 1-electron AO integrals (for nucel the nucei are implictly summed)
!> \param nbast The number of oribtals
!> \param geoOrder The the geometry differential order (0 regular integrals, 1 first order integral derivatives, etc.)
!> \param nDeriv The number of derivative components (1 for 0th order, 3*nAtoms for 1st order, (3*nAtoms)**2 for 2nd, etc.)
!> \param nComp The number of operator components
!> \param dirac Specifies Dirac or Mulliken notation
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_1el_geoderiv(oneEl,oneElType,nbast,nAtoms,geoOrder,nDeriv,nComp,lupri,luerr)
  use precision
  use TYPEDEF  
  use TYPEDEFTYPE  
  use Matrix_module
  use Matrix_Operations
  use ls_Integral_Interface
  use daltonInfo
  use integralinterfaceMod
  use memory_handling
  use lslib_state
IMPLICIT NONE
Integer,intent(in)      :: nbast,nAtoms,lupri,luerr
Integer,intent(IN)      :: geoOrder,nDeriv,nComp
Real(realk),intent(out) :: oneEl(nbast,nbast,1,1,nDeriv,nComp)
Character(*),intent(IN) :: oneElType

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_1el_geoderiv error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_get_1el_geoderiv. Basis-function mismatch',lupri)

CALL II_get_hodi_1el(lupri,luerr,ls%setting,oneEl,oneElType,nbast,nbast,nDeriv,nComp,geoderiv=geoOrder)

END SUBROUTINE LSlib_get_1el_geoderiv

!> \brief Calculates the AO electrostatic potential matrix
!> \author S. Reine
!> \date 2020-05-20
!> \param ep_mat Electrostatic-potential matrix
!> \param moments Multipole moments
!> \param nbasis The number of AO basis functions
!> \param points Multipole expansion points
!> \param nPoints The number of points
!> \param nEPcomp The number of electrostatic-potential components
!> \param startEP The start order of the EP moments - 0 charge, 1 dipole, etc
!> \param endEP The end order of the EP moments - 0 charge, 1 dipole, etc
!> \param nderiv The total number of derivative components (geometric and magnetic)
!> \param geoOrder The geometrical derivative order
!> \param magOrder The magnetic derivative order
!> \param lupri The default output unit
!> \param luerr The error output unit
!> Calculates the Coulomb interaction between AO products and an expansion of point 
!> multipole moments, where (startEP, endEP) sets the range of multipole-moment 
!> orders --- endEP must be greater than or equal to startEP
!> Matrix elements: ep_ab = \sum_C (ab|C) q_C
subroutine LSlib_get_ep_matrix(ep_mat, moments, nbast, points, nPoints, nEPcomp, startEP, endEP, &
     &                         nDeriv, geoOrder, magOrder, lupri, luerr)
  use precision
  use TYPEDEF  
  use TYPEDEFTYPE  
  use Matrix_module
  use Matrix_operations
  use integralinterfaceMod
  use lslib_state
  implicit none
integer, intent(in)        :: nbast, nPoints, nEPcomp, startEP, endEP, nDeriv, geoOrder, magOrder, lupri, luerr
real(realk), intent(inout) :: ep_mat(nbast,nbast,nDeriv)
real(realk), intent(in)    :: moments(nPoints, nEPcomp) 
real(realk), intent(in)    :: points(3, nPoints)
!
Integer      :: mtype_save,iDeriv
type(matrix) :: ep(nDeriv)

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_ep_matrix error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_get_ep_matrix. Basis-function mismatch',lupri)

!this will most likely fail for ScaLapack
mtype_save = matrix_type
matrix_type = mtype_dense

IF (magOrder .GE. 1) THEN
  call LSQUIT('Error in LSlib_get_ep_matrix. magOrder > 0 not implemented',lupri)
ELSE
  DO iDeriv=1,nDeriv
    call mat_init(ep(iDeriv),nbast,nbast)
    call mat_zero(ep(iDeriv))
  ENDDO

  call II_get_ep_mat(lupri,luerr,ls%setting,ep,npoints,points,moments,startEP,endEP,nEPcomp,geoOrder,nDeriv)

  DO iDeriv=1,nDeriv
    call mat_to_full(ep(iDeriv),1E0_realk,ep_mat(:,:,iDeriv))
    call mat_free(ep(iDeriv))
  ENDDO
ENDIF

matrix_type = mtype_save

end subroutine LSlib_get_ep_matrix

!> \brief Calculates the electronic electrostatic-potential vector
!> \author S. Reine
!> \date 2020-05-20
!> \param ep_vec Electrostatic-potential vector
!> \param Dmat AO density matrix
!> \param nbast The number of AO basis functions
!> \param ndmat The number AO density matrices
!> \param points Multipole expansion points
!> \param nPoints The number of points
!> \param nEPcomp The number of electrostatic-potential components
!> \param startEP The start order of the EP moments - 0 charge, 1 dipole, etc
!> \param endEP The end order of the EP moments - 0 charge, 1 dipole, etc
!> \param nderiv The total number of derivative components (geometric and magnetic)
!> \param geoOrder The geometrical derivative order
!> \param magOrder The magnetic derivative order
!> \param lupri The default output unit
!> \param luerr The error output unit
!> Calculates the Coulomb interaction between the electron density and point 
!> multipole moments, where (startEP, endEP) sets the range of multipole-moment 
!> orders --- endEP must be greater than or equal to startEP
!> Vector elements: ep_C = \sum_ab D_ab (ab|C)
subroutine LSlib_get_ep_vector(ep_vec, Dmat, nbast, ndmat, points, nPoints, nEPcomp, startEP, endEP, &
 &                         nDeriv, geoOrder, magOrder, lupri, luerr) 
  use precision
  use TYPEDEF  
  use TYPEDEFTYPE  
  use Matrix_module
  use Matrix_operations
  use integralinterfaceMod
  use lslib_state
  implicit none
integer, intent(in)        :: nbast, ndmat, nPoints, nEPcomp, startEP, endEP, nDeriv
integer, intent(in)        :: geoOrder, magOrder, lupri, luerr
real(realk), intent(inout), target :: ep_vec(nPoints, nDeriv, nEPcomp, ndmat)
real(realk), intent(in)    :: Dmat(nbast, nbast, ndmat)
real(realk), intent(in)    :: points(3, nPoints)
!
Integer      :: mtype_save, idmat
type(matrix) :: D(ndmat)
real(realk),pointer :: ep_elements(:)

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_ep_vector error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_get_ep_vector. Basis-function mismatch',lupri)

!this will most likely fail for ScaLapack
mtype_save = matrix_type
matrix_type = mtype_dense

DO idmat=1,ndmat
  call mat_init(D(idmat),nbast,nbast)
  call mat_set_from_full(Dmat(:,:,idmat),1E0_realk,D(idmat))
ENDDO

IF (magOrder .GE. 1) THEN
  call LSQUIT('Error in LSlib_get_ep_vector. magOrder > 0 not implemented',lupri)
ELSE
  DO idmat=1,ndmat
    !ep_elements(1:nPoints*nDeriv*nEPcomp) =>  ep_vec(1:nPoints, 1:nDeriv, 1:nEPcomp, idmat)
    ep_elements(1:nPoints*nDeriv*nEPcomp) =>  ep_vec(:, :, :, idmat)
    call II_get_ep_potential(lupri,luerr,ls%setting,points,npoints,D(idmat),&
       &                     ep_elements,startEP,endEP,nEPcomp,geoOrder,nDeriv)
  ENDDO
ENDIF

DO idmat=1,ndmat
  call mat_free(D(idmat))
ENDDO

matrix_type = mtype_save

end subroutine LSlib_get_ep_vector

!> \brief Calculates the AO electrostatic potential integrals
!> \author S. Reine
!> \date 2020-05-20
!> \param ep_int Electrostatic-potential integrals
!> \param nbast The number of AO basis functions
!> \param points Multipole expansion points
!> \param nPoints The number of points
!> \param nEPcomp The number of electrostatic-potential components
!> \param startEP The start order of the EP moments - 0 charge, 1 dipole, etc
!> \param endEP The end order of the EP moments - 0 charge, 1 dipole, etc
!> \param nderiv The total number of derivative components (geometric and magnetic)
!> \param geoOrder The geometrical derivative order
!> \param magOrder The magnetic derivative order
!> Calculates Coulomb interaction between AO products and point multipole moments, 
!> where (startEP, endEP) sets the range of multipole-moment orders --- endEP must 
!> be greater than or equal to startEP
!> Integral elements: (C|ab)
!> i.e. the Coulomb interaction between a point multipole C, and the product between 
!> the two AO basis functions a and b
subroutine LSlib_get_ep_integrals(ep_int, nbast, points, nPoints, nEPcomp, startEP, endEP, &
 &                                nDeriv, geoOrder, magOrder, lupri, luerr)
  use precision
  use molecule_typetype, only: moleculeinfo
  use molecule_type, only: build_pointMolecule, free_moleculeinfo
  use typedef, only: typedef_setMolecules
  use TYPEDEFTYPE  
  use Matrix_module
  use Matrix_operations
  use integralinterfaceMod
  use ls_Integral_Interface, only: ls_setDefaultFragments
  use lsparameters
  use lslib_state
  implicit none
integer, intent(in)        :: nbast, nPoints, nEPcomp, startEP, endEP, nDeriv, geoOrder, magOrder, lupri, luerr
real(realk), intent(inout),target :: ep_int(nbast,nbast,nPoints,nDeriv,nEPcomp)
real(realk), intent(in)    :: points(3, nPoints)
!
Integer                    :: mtype_save
type(moleculeinfo)         :: R
type(moleculeinfo),pointer :: molecule
real(realk), pointer       :: ep_elements(:)

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_ep_integrals error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_get_ep_integrals. Basis-function mismatch',lupri)

!this will most likely fail for ScaLapack
mtype_save = matrix_type
matrix_type = mtype_dense

IF (magOrder .GE. 1) THEN
  call LSQUIT('Error in LSlib_get_ep_integrals. magOrder > 0 not implemented',lupri)
ELSE
  molecule => ls%setting%molecule(1)%p

  call build_pointMolecule(R,points,npoints,lupri)
  call typedef_setMolecules(ls%setting,molecule,1,2,R,3)
  CALL ls_setDefaultFragments(ls%setting)

  ep_elements(1:nbast*nbast*nPoints*nDeriv*nEPcomp) => ep_int(:,:,:,:,:)
  call II_get_ep_integrals_ab(ep_elements,ls%setting,AORdefault,AORdefault,nbasis,nbasis,npoints,&
    &                         (/startEP,endEP,nEPcomp/),lupri,luerr,geoOrder,nDeriv)

  call free_Moleculeinfo(R)
  call typedef_setMolecules(ls%setting,molecule,1,2,3,4)
ENDIF

matrix_type = mtype_save

end subroutine LSlib_get_ep_integrals


!> \brief Calculates the MOs by diagonalization
!> \author S. Reine
!> \date 2019-11-20
!> \param C The molecular-orbital coefficients
!> \param E The molecular-orbital energies
!> \param H The AO hamiltonian matrix
!> \param S The AO overlap matrix
!> \param nbast The number of AO basis functions
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!>
!> Solves
!>    H C = E S C
!>
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_diagonalize(C, E, H, S, nbast, lupri, luerr)
  use precision
  use Matrix_module
  use Matrix_Operations
  use integralinterfaceMod
  use memory_handling
  use lslib_state
IMPLICIT NONE
Integer,intent(in)      :: nbast,lupri,luerr
Real(realk),intent(out) :: C(nbast,nbast)
Real(realk),intent(out) :: E(nbast)
Real(realk),intent(in)  :: H(nbast,nbast)
Real(realk),intent(in)  :: S(nbast,nbast)
!
TYPE(MATRIX),target   :: Cmat,Hmat,Smat
Integer               :: mtype_save

IF (.NOT.state_set) CALL LSQUIT('LSlib_diagonalize error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_diagonalize. Basis-function mismatch',lupri)

!this will most likely fail for ScaLapack
mtype_save = matrix_type
matrix_type = mtype_dense

CALL mat_init(Cmat,nbast,nbast)
CALL mat_init(Hmat,nbast,nbast)
CALL mat_init(Smat,nbast,nbast)
call dcopy(nbast*nbast,H,1,Hmat%elms,1)
call dcopy(nbast*nbast,S,1,Smat%elms,1)

CALL mat_diag_f(Hmat,Smat,E,Cmat)

call dcopy(nbast*nbast,Cmat%elms,1,C,1)

CALL mat_free(Smat)
CALL mat_free(Hmat)
CALL mat_free(Cmat)

matrix_type = mtype_save

END SUBROUTINE LSlib_diagonalize

!> \brief Calculates the AO density by diagonalization, and construction from the occupied MOs
!> \author S. Reine
!> \date 2019-11-20
!> \param D The AO density matrix
!> \param H The AO hamiltonian matrix
!> \param S The AO overlap matrix
!> \param nbast The number of AO basis functions
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The default error-unit. If -1 on input it opens default LSDALTON.ERR
!>
!> Solves
!>    H C = E S C, and constructs D = C C^T
!>
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_diagonal_density(D, H, S, nbast, lupri, luerr)
  use precision
  use Matrix_module
  use Matrix_Operations
  use integralinterfaceMod
  use memory_handling
  use lslib_state
  use matrix_operations_aux, only: mat_density_from_orbs
IMPLICIT NONE
Integer,intent(in)      :: nbast,lupri,luerr
Real(realk),intent(out) :: D(nbast,nbast)
Real(realk),intent(in)  :: H(nbast,nbast)
Real(realk),intent(in)  :: S(nbast,nbast)
!
TYPE(MATRIX),target   :: Cmat,Dmat,Hmat,Smat
Integer               :: mtype_save, nocc
real(realk), pointer  :: E(:)

IF (.NOT.state_set) CALL LSQUIT('LSlib_diagonal_density error: LSlib not initialized',lupri)
IF (nbasis.NE.nbast) CALL lsQUIT('Error in LSlib_diagonal_density. Basis-function mismatch',lupri)
IF (matrix_type.EQ.mtype_unres_dense) &
     & CALL lsQUIT('Error in LSlib_diagonal_density. Unrestricted not implemented', lupri)

nocc = LSlibconfig%integral%nelectrons/2

!this will most likely fail for ScaLapack
mtype_save = matrix_type
matrix_type = mtype_dense

call mem_alloc(E,nbast)
CALL mat_init(Cmat,nbast,nbast)
CALL mat_init(Dmat,nbast,nbast)
CALL mat_init(Hmat,nbast,nbast)
CALL mat_init(Smat,nbast,nbast)
call dcopy(nbast*nbast,H,1,Hmat%elms,1)
call dcopy(nbast*nbast,S,1,Smat%elms,1)

CALL mat_diag_f(Hmat,Smat,E,Cmat)
CALL mat_density_from_orbs(Cmat,Dmat,nocc,nocc,nocc)

call dcopy(nbast*nbast,Dmat%elms,1,D,1)

CALL mat_free(Smat)
CALL mat_free(Hmat)
CALL mat_free(Dmat)
CALL mat_free(Cmat)
call mem_dealloc(E)

matrix_type = mtype_save

END SUBROUTINE LSlib_diagonal_density

!> \brief Calculates the gradient of the nuclear potential
!> \author S. Reine
!> \date 2010-02-26
!> \param nucGrad The nuclear potential gradient
!> \param nAtoms The number of atoms
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_nn_gradient(nucGrad,nAtoms,lupri,luerr)
use TYPEDEF
use TYPEDEFTYPE
use daltonInfo
use integralinterfaceMod
use memory_handling
use lslib_state
implicit none
Integer,intent(IN)      :: nAtoms,lupri,luerr
Real(realk),intent(OUT) :: nucGrad(3,nAtoms)

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_nn_gradient error: LSlib not initialized',lupri)

call II_get_nn_gradient(nucGrad,ls%setting,lupri,luerr)

END SUBROUTINE LSlib_get_nn_gradient

!> \brief Calculates the one-electron gradient contribution
!> \author S. Reine
!> \date 2010-03-22
!> \param oneGrad Nuclear-electronic-attraction gradient
!> \param D The density matrix
!> \param nbast The number of orbitals/basis functions
!> \param nAtoms The number of atoms
!> \param lupri Default output unit
!> \param luerr Default error output unit
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_oneElectron_gradient(oneGrad,D,nbast,nAtoms,lupri,luerr)
use TYPEDEF
use TYPEDEFTYPE
use daltonInfo
use matrix_module
use matrix_operations
use integralinterfaceMod
use memory_handling
use lslib_state
implicit none
Integer,intent(IN)      :: nAtoms,lupri,luerr,nbast
Integer,parameter       :: ndmat = 1
Real(realk),intent(OUT) :: oneGrad(3,nAtoms)
Real(realk),intent(IN)  :: D(nbast,nbast,ndmat)
!
type(matrixp)       :: Dmat(ndmat)
type(matrix),target :: Dtarget(ndmat)
integer             :: idmat

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_oneElectron_gradient error: LSlib not initialized',lupri)
IF (ndmat.lt. 1) CALL lsQUIT('ndmat<1 in LSlib_get_oneElectron_gradient',lupri)
IF (nAtoms.lt.ls%setting%molecule(1)%p%nAtoms) CALL lsQUIT('nAtoms inconsistency in LSlib_get_oneElectron_gradient',lupri)
IF (nbasis.ne.nbast) CALL lsQUIT('nbasis .NE. nbast in LSlib_get_oneElectron_gradient',lupri)

!Copy density-matrices from D to Dmat (using Dtarget)
DO idmat=1,ndmat
  Dmat(idmat)%p => Dtarget(idmat)
  call mat_init(Dmat(idmat)%p,nbast,nbast)
  call mat_set_from_full(D(:,:,idmat),1E0_realk,Dmat(idmat)%p)
ENDDO

!Calculate the nuclear-electron attraction gradient
CALL II_get_oneElectron_gradient(oneGrad,Dmat,ndmat,ls%setting,lupri,luerr)

!Free density-matrices Dmat
DO idmat=1,ndmat
  call mat_free(Dmat(idmat)%p)
ENDDO

END SUBROUTINE LSlib_get_oneElectron_gradient

!> \brief Calculates the nuclear-electronic-attraction gradient
!> \author S. Reine
!> \date 2010-03-22
!> \param neGrad Nuclear-electronic-attraction gradient
!> \param D The density matrix
!> \param nbast The number of orbitals/basis functions
!> \param nAtoms The number of atoms
!> \param lupri Default output unit
!> \param luerr Default error output unit
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_ne_gradient(neGrad,D,nbast,nAtoms,lupri,luerr)
use TYPEDEF
use TYPEDEFTYPE
use daltonInfo
use matrix_module
use matrix_operations
use integralinterfaceMod
use memory_handling
use lslib_state
implicit none
Integer,intent(IN)      :: nAtoms,lupri,luerr,nbast
Integer,parameter       :: ndmat = 1
Real(realk),intent(OUT) :: neGrad(3,nAtoms)
Real(realk),intent(IN)  :: D(nbast,nbast,ndmat)
!
type(matrixp)       :: Dmat(ndmat)
type(matrix),target :: Dtarget(ndmat)
integer             :: idmat

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_ne_gradient error: LSlib not initialized',lupri)
IF (ndmat.lt. 1) CALL lsQUIT('ndmat<1 in LSlib_get_ne_gradient',lupri)
IF (nbast.lt. 1) CALL lsQUIT('nbast<1 in LSlib_get_ne_gradient',lupri)
IF (nAtoms.lt. 1) CALL lsQUIT('nAtoms<1 in LSlib_get_ne_gradient',lupri)
IF (nbasis.ne.nbast) CALL lsQUIT('nbasis .NE. nbast in LSlib_get_ne_gradient',lupri)

!Copy density-matrices from D to Dmat (using Dtarget)
DO idmat=1,ndmat
  Dmat(idmat)%p => Dtarget(idmat)
  call mat_init(Dmat(idmat)%p,nbast,nbast)
  call mat_set_from_full(D(:,:,idmat),1E0_realk,Dmat(idmat)%p)
ENDDO

!Calculate the nuclear-electron attraction gradient
CALL II_get_ne_gradient(neGrad,Dmat,ndmat,ls%setting,lupri,luerr)

!Free density-matrices Dmat
DO idmat=1,ndmat
  call mat_free(Dmat(idmat)%p)
ENDDO

END SUBROUTINE LSlib_get_ne_gradient

!> \brief Calculates the electron-electron repulsion gradient
!> \author S. Reine
!> \date 2010-04-06
!> \param eeGrad The exchange gradient contribution
!> \param DLHS The density matrix of the first electron (or left-hand-side)
!> \param DRHS The density matrix of the second electron (or right-hand-side)
!> \param nbast The number of orbitals/basis functions
!> \param ndlhs The number of density LHS matrices
!> \param ndrhs The number of density RHS matrices
!> \param nAtoms The number of atoms
!> \param lupri Default output unit
!> \param luerr Default error output unit
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_twoElectron_gradient(eeGrad,DLHS,DRHS,nbast,ndlhs,ndrhs,nAtoms,lupri,luerr,testElectrons)
use TYPEDEF
use TYPEDEFTYPE
use daltonInfo
use matrix_module
use matrix_operations
use integralinterfaceMod
use memory_handling
use io
use lslib_state
implicit none
Integer,intent(IN)      :: nAtoms,lupri,luerr,nbast,ndlhs,ndrhs
Real(realk),intent(OUT) :: eeGrad(3,nAtoms)
Real(realk),intent(IN)  :: DLHS(nbast,nbast,ndlhs)
Real(realk),intent(IN)  :: DRHS(nbast,nbast,ndrhs)
Logical,optional        :: testElectrons
!
type(matrixp)       :: DmatLHS(ndlhs),DmatRHS(ndrhs)
type(matrix),target :: DtargetLHS(ndlhs),DtargetRHS(ndrhs)
integer             :: idmat
logical             :: coeff
Character(80)       :: Filename

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_twoElectron_gradient error: LSlib not initialized',lupri)
IF (ndlhs.lt. 1) CALL lsQUIT('ndlhs<1 in LSlib_get_twoElectron_gradient',lupri)
IF (ndrhs.lt. 1) CALL lsQUIT('ndrhs<1 in LSlib_get_twoElectron_gradient',lupri)
IF (nbast.lt. 1) CALL lsQUIT('nbast<1 in LSlib_get_twoElectron_gradient',lupri)
IF (nAtoms.lt. 1) CALL lsQUIT('nAtoms<1 in LSlib_get_twoElectron_gradient',lupri)
IF (nbasis.ne.nbast) CALL lsQUIT('nbasis .NE. nbast in LSlib_get_twoElectron_gradient',lupri)

!Copy density-matrices from DLHS to DmatLHS (using DtargetLHS)
DO idmat=1,ndlhs
  DmatLHS(idmat)%p => DtargetLHS(idmat)
  call mat_init(DmatLHS(idmat)%p,nbast,nbast)
  call mat_set_from_full(DLHS(:,:,idmat),1E0_realk,DmatLHS(idmat)%p)
ENDDO
!Copy density-matrices from DRHS to DmatRHS (using DtargetRHS)
DO idmat=1,ndrhs
  DmatRHS(idmat)%p => DtargetRHS(idmat)
  call mat_init(DmatRHS(idmat)%p,nbast,nbast)
  call mat_set_from_full(DRHS(:,:,idmat),1E0_realk,DmatRHS(idmat)%p)
ENDDO

IF (present(testElectrons)) ls%setting%scheme%dft%testNelectrons = testElectrons

CALL II_get_twoElectron_gradient(eeGrad,nAtoms,DmatLHS,DmatRHS,ndlhs,ndrhs,ls%setting,lupri,luerr)

!Free density-matrices DmatLHS and DmatRHS
DO idmat=1,ndlhs
  call mat_free(DmatLHS(idmat)%p)
ENDDO
DO idmat=1,ndrhs
  call mat_free(DmatRHS(idmat)%p)
ENDDO

END SUBROUTINE LSlib_get_twoElectron_gradient

!> \brief Calculates the exchange-correlation contribution to the molecular gradient
!> \author T. Kjaergaard
!> \date 2010-04-26
!> \param exGrad The exchange-correlation gradient contribution
!> \param DMAT The density matrix
!> \param nbast The number of orbitals/basis functions
!> \param nAtoms The number of atoms
!> \param lupri Default output unit
!> \param luerr Default error output unit
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_xc_gradient(exGrad,Dmat,nbast,nAtoms,lupri,luerr,testElectrons)
use TYPEDEF
use TYPEDEFTYPE
use daltonInfo
use matrix_module
use matrix_operations
use integralinterfaceMod
use memory_handling
use II_XC_interfaceModule
use lslib_state
implicit none
Integer,intent(IN)      :: nAtoms,lupri,luerr,nbast
Real(realk),intent(OUT) :: exGrad(3,nAtoms)
Real(realk),intent(IN)  :: DMAT(nbast,nbast)
Logical,optional        :: testElectrons
!
type(matrix) :: D
logical      :: doDFT,testNel_save

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_xc_gradient error: LSlib not initialized',lupri)
IF (nbast.lt. 1) CALL lsQUIT('nbast<1 in LSlib_get_xc_gradient',lupri)
IF (nAtoms.lt. 1) CALL lsQUIT('nAtoms<1 in LSlib_get_xc_gradient',lupri)
IF (nbasis.ne.nbast) CALL lsQUIT('nbasis .NE. nbast in LSlib_get_xc_gradient',lupri)

call mat_init(D,nbast,nbast)
call mat_set_from_full(DMAT,1E0_realk,D)

IF (present(testElectrons)) THEN
  testNel_save = ls%setting%scheme%dft%testNelectrons
  ls%setting%scheme%dft%testNelectrons = testElectrons
ENDIF

!Calculate the exchange-correlation gradient
doDFT = LSlibconfig%opt%calctype.EQ.LSlibconfig%opt%dftcalc
IF (doDFT) THEN
  CALL II_get_xc_geoderiv_molgrad(lupri,luerr,ls%setting,nbast,D,exGrad,natoms)
ENDIF

call mat_free(D)

IF (present(testElectrons)) THEN
  ls%setting%scheme%dft%testNelectrons = testNel_save
ENDIF

END SUBROUTINE LSlib_get_xc_gradient

!> \brief Calculates the Coulomb contribution to the gradient
!> \author S. Reine
!> \date 2010-04-06
!> \param coulombGrad The Coulomb gradient contribution
!> \param DLHS The density matrix of the first electron (or left-hand-side)
!> \param DRHS The density matrix of the second electron (or right-hand-side)
!> \param nbast The number of orbitals/basis functions
!> \param ndlhs The number of density LHS matrices
!> \param ndrhs The number of density RHS matrices
!> \param nAtoms The number of atoms
!> \param lupri Default output unit
!> \param luerr Default error output unit
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_J_gradient(coulombGrad,DLHS,DRHS,nbast,ndlhs,ndrhs,nAtoms,lupri,luerr)
use TYPEDEF
use TYPEDEFTYPE
use daltonInfo
use matrix_module
use matrix_operations
use integralinterfaceMod
use memory_handling
use io
use lslib_state
implicit none
Integer,intent(IN)        :: nAtoms,lupri,luerr,nbast,ndlhs,ndrhs
Real(realk),intent(INOUT) :: coulombGrad(3,nAtoms)
Real(realk),intent(IN)    :: DLHS(nbast,nbast,ndlhs)
Real(realk),intent(IN)    :: DRHS(nbast,nbast,ndrhs)
!
type(matrixp)       :: DmatLHS(ndlhs),DmatRHS(ndrhs)
type(matrix),target :: DtargetLHS(ndlhs),DtargetRHS(ndrhs)
integer             :: idmat
Character(80)       :: Filename
Logical             :: coeff

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_J_gradient error: LSlib not initialized',lupri)
IF (ndlhs.lt. 1) CALL lsQUIT('ndlhs<1 in LSlib_get_J_gradient',lupri)
IF (ndrhs.lt. 1) CALL lsQUIT('ndrhs<1 in LSlib_get_J_gradient',lupri)
IF (nbast.lt. 1) CALL lsQUIT('nbast<1 in LSlib_get_J_gradient',lupri)
IF (nAtoms.lt. 1) CALL lsQUIT('nAtoms<1 in LSlib_get_J_gradient',lupri)
IF (nbasis.ne.nbast) CALL lsQUIT('nbasis .NE. nbast in LSlib_get_J_gradient',lupri)

!Copy density-matrices from DLHS to DmatLHS (using DtargetLHS)
DO idmat=1,ndlhs
  call mat_init(DtargetLHS(idmat),nbast,nbast)
  call mat_set_from_full(DLHS(:,:,idmat),1E0_realk,DtargetLHS(idmat))
  DmatLHS(idmat)%p => DtargetLHS(idmat)
ENDDO
!Copy density-matrices from DRHS to DmatRHS (using DtargetRHS)
DO idmat=1,ndrhs
  call mat_init(DtargetRHS(idmat),nbast,nbast)
  call mat_set_from_full(DRHS(:,:,idmat),1E0_realk,DtargetRHS(idmat))
  DmatRHS(idmat)%p => DtargetRHS(idmat)
ENDDO

!Calculate the nuclear-electron attraction gradient
CALL II_get_J_gradient(coulombGrad,DmatLHS,DmatRHS,ndlhs,ndrhs,ls%setting,lupri,luerr)

!Free density-matrices DmatLHS and DmatRHS
DO idmat=1,ndlhs
  call mat_free(DtargetLHS(idmat))
ENDDO
DO idmat=1,ndrhs
  call mat_free(DtargetRHS(idmat))
ENDDO

END SUBROUTINE LSlib_get_J_gradient

!> \brief Calculates the exchange contribution to the gradient
!> \author S. Reine
!> \date 2010-04-06
!> \param exchangeGrad The exchange gradient contribution
!> \param DLHS The density matrix of the first electron (or left-hand-side)
!> \param DRHS The density matrix of the second electron (or right-hand-side)
!> \param nbast The number of orbitals/basis functions
!> \param ndlhs The number of density LHS matrices
!> \param ndrhs The number of density RHS matrices
!> \param nAtoms The number of atoms
!> \param lupri Default output unit
!> \param luerr Default error output unit
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_K_gradient(exchangeGrad,DLHS,DRHS,nbast,ndlhs,ndrhs,nAtoms,lupri,luerr)
use TYPEDEF
use TYPEDEFTYPE
use daltonInfo
use matrix_module
use matrix_operations
use integralinterfaceMod
use memory_handling
use lslib_state
implicit none
Integer,intent(IN)      :: nAtoms,lupri,luerr,nbast,ndlhs,ndrhs
Real(realk),intent(OUT) :: exchangeGrad(3,nAtoms)
Real(realk),intent(IN)  :: DLHS(nbast,nbast,ndlhs)
Real(realk),intent(IN)  :: DRHS(nbast,nbast,ndrhs)
!
type(matrixp)       :: DmatLHS(ndlhs),DmatRHS(ndrhs)
type(matrix),target :: DtargetLHS(ndlhs),DtargetRHS(ndrhs)
integer             :: idmat

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_K_gradient error: LSlib not initialized',lupri)
IF (nbast.lt. 1) CALL lsQUIT('nbast<1 in LSlib_get_K_gradient',lupri)
IF (nAtoms.lt. 1) CALL lsQUIT('nAtoms<1 in LSlib_get_K_gradient',lupri)
IF (nbasis.ne.nbast) CALL lsQUIT('nbasis .NE. nbast in LSlib_get_K_gradient',lupri)

!Copy density-matrices from DLHS to DmatLHS (using DtargetLHS)
DO idmat=1,ndlhs
  DmatLHS(idmat)%p => DtargetLHS(idmat)
  call mat_init(DmatLHS(idmat)%p,nbast,nbast)
  call mat_set_from_full(DLHS(:,:,idmat),1E0_realk,DmatLHS(idmat)%p)
ENDDO
!Copy density-matrices from DRHS to DmatRHS (using DtargetRHS)
DO idmat=1,ndrhs
  DmatRHS(idmat)%p => DtargetRHS(idmat)
  call mat_init(DmatRHS(idmat)%p,nbast,nbast)
  call mat_set_from_full(DRHS(:,:,idmat),1E0_realk,DmatRHS(idmat)%p)
ENDDO

!Calculate the exchange contribution gradient
CALL II_get_K_gradient(exchangeGrad,DmatLHS,DmatRHS,ndlhs,ndrhs,ls%setting,lupri,luerr)

!Free density-matrices DmatLHS and DmatRHS
DO idmat=1,ndlhs
  call mat_free(DmatLHS(idmat)%p)
ENDDO
DO idmat=1,ndrhs
  call mat_free(DmatRHS(idmat)%p)
ENDDO

END SUBROUTINE LSlib_get_K_gradient

!> \brief Calculates the kinetic energy gradient
!> \author S. Reine
!> \date 2010-03-22
!> \param kinGrad Kinetic energy gradient
!> \param D The density matrix
!> \param nbast The number of orbitals/basis functions
!> \param nAtoms The number of atoms
!> \param lupri Default output unit
!> \param luerr Default error output unit
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_kinetic_gradient(kinGrad,D,nbast,nAtoms,lupri,luerr)
use TYPEDEF
use TYPEDEFTYPE
use daltonInfo
use matrix_module
use matrix_operations
use integralinterfaceMod
use memory_handling
use lslib_state
implicit none
Integer,intent(IN)      :: nAtoms,lupri,luerr,nbast
Real(realk),intent(OUT) :: kinGrad(3,nAtoms)
Integer,parameter       :: ndmat = 1
Real(realk),intent(IN)  :: D(nbast,nbast,ndmat)
!
type(matrixp)       :: Dmat(ndmat)
type(matrix),target :: Dtarget(ndmat)
integer             :: idmat

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_kinetic_gradient error: LSlib not initialized',lupri)
IF (ndmat.lt. 1) CALL lsQUIT('ndmat<1 in LSlib_get_kinetic_gradient',lupri)
IF (nbast.lt. 1) CALL lsQUIT('nbast<1 in LSlib_get_kinetic_gradient',lupri)
IF (nAtoms.lt. 1) CALL lsQUIT('nAtoms<1 in LSlib_get_kinetic_gradient',lupri)
IF (nbasis.ne.nbast) CALL lsQUIT('nbasis .NE. nbast in LSlib_get_kinetic_gradient',lupri)

!Copy density-matrices from D to Dmat (using Dtarget)
DO idmat=1,ndmat
  Dmat(idmat)%p => Dtarget(idmat)
  call mat_init(Dmat(idmat)%p,nbast,nbast)
  call mat_set_from_full(D(:,:,idmat),1E0_realk,Dmat(idmat)%p)
ENDDO

!Calculate the kinetic energy gradient
CALL II_get_kinetic_gradient(kinGrad,Dmat,ndmat,ls%setting,lupri,luerr)

!Free density-matrices Dmat
DO idmat=1,ndmat
  call mat_free(Dmat(idmat)%p)
ENDDO

END SUBROUTINE LSlib_get_kinetic_gradient

!> \brief Calculates the reorthonormalization gradient term
!> \author S. Reine
!> \date 2010-03-22
!> \param reOrtho The reorthonormalization gradient term
!> \param DFD The matrix product DFD = - D F D
!> \param nbast The number of orbital (basis functions)
!> \param ndmat The number of density matrices
!> \param nAtom The number of atoms
!> \param lupri Default output unit
!> \param luerr Default error print unit
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_get_reorthoNormalization(reOrtho,DFD,nbast,ndmat,nAtoms,lupri,luerr)
use TYPEDEF
use TYPEDEFTYPE
use daltonInfo
use matrix_operations
use matrix_module
use integralinterfaceMod
use memory_handling
use lslib_state
implicit none
Integer,intent(IN)      :: nAtoms,lupri,luerr,nbast,ndmat
Real(realk),intent(OUT) :: reOrtho(3,nAtoms)
Real(realk),intent(IN)  :: DFD(nbast,nbast,ndmat)
!
type(matrixp)       :: DFDmat(ndmat)
type(matrix),target :: DFDtarget(ndmat)
integer             :: idmat

IF (.NOT.state_set) CALL LSQUIT('LSlib_get_reorthoNormalization error: LSlib not initialized',lupri)
IF (ndmat.lt. 1) CALL lsQUIT('ndmat<1 in LSlib_get_reorthoNormalization',lupri)
IF (nbast.lt. 1) CALL lsQUIT('nbast<1 in LSlib_get_reorthoNormalization',lupri)
IF (nAtoms.lt. 1) CALL lsQUIT('nAtoms<1 in LSlib_get_reorthoNormalization',lupri)
IF (nbasis.ne.nbast) CALL lsQUIT('nbasis .NE. nbast in LSlib_get_reorthoNormalization',lupri)

!Copy density-matrices from D to Dmat (using Dtarget)
DO idmat=1,ndmat
  call mat_init(DFDtarget(idmat),nbast,nbast)
  call mat_set_from_full(DFD(:,:,idmat),1E0_realk,DFDtarget(idmat))
  DFDmat(idmat)%p => DFDtarget(idmat)
ENDDO

!Calculate the nuclear-electron attraction gradient
CALL II_get_reorthoNormalization(reOrtho,DFDmat,ndmat,ls%setting,lupri,luerr)

!Free density-matrices Dmat
DO idmat=1,ndmat
  call mat_free(DFDtarget(idmat))
ENDDO

END SUBROUTINE LSlib_get_reorthoNormalization


!> \brief Calculates the exchange matrix and nothing else. Used for performance testing
!> \author T. Kjaergaard
!> \date 2010-03-17
! this routine can be call directly from lsdalton_wrapper
SUBROUTINE LSlib_build_exchange()
  use configurationType, only: configitem
  use configuration, only: config_set_default_config, config_read_input, config_shutdown, config_free, set_final_config_and_print
  use TYPEDEF  
  use TYPEDEFTYPE  
  use Matrix_module
  use Matrix_Operations
  use ls_Integral_Interface
  use daltonInfo
  use integralinterfaceMod
  use memory_handling
  use files
  use lstiming
IMPLICIT NONE
Integer      :: lupri,luerr
!
integer      :: nbast,restart_lun
TYPE(MATRIX) :: K,D
type(lsitem) :: ls
logical :: Dsym,dens_exsist,gcbasis,doDFT,OnMaster
real(realk) :: t1,t2
type(configItem)    :: config
OnMaster=.TRUE.
LUPRI=-1
LUERR=-1
CALL LSOPEN(LUPRI,'DALTON.OUT','NEW','FORMATTED')
CALL LSOPEN(LUERR,'DALTON.ERR','UNKNOWN','FORMATTED')

call LSTIMER('START',t1,t2,LUPRI)

call config_set_default_config(config)
config%opt%cfg_start_guess = 'ATOMS'
call config_read_input(config,lupri,luerr)
ls%input%dalton = config%integral
doDFT = config%opt%calctype.EQ.config%opt%dftcalc
call ls_init(ls,lupri,luerr,nbast,config%integral,doDFT,.false.,.true.)
call set_final_config_and_print(lupri,config,ls,nbast)

!get inital density 
INQUIRE(file='dens.restart',EXIST=dens_exsist) 
if (dens_exsist) then
   call mat_init(D,nbast,nbast)
   restart_lun = -1  !initialization
   call lsopen(restart_lun,'dens.restart','OLD','UNFORMATTED')
   rewind restart_lun
   call mat_read_from_disk(restart_lun,D,OnMaster)
   call mat_read_info_from_disk(restart_lun,gcbasis)
   call lsclose(restart_lun,'KEEP')
   WRITE(LUPRI,*)
   WRITE(LUPRI,*) '*** RESTART FROM DENSITY ON DISK - READ FROM dens.restart  ***'
   WRITE(LUPRI,*)
   WRITE(*,*)
   WRITE(*,*) '*** RESTART FROM DENSITY ON DISK - READ FROM dens.restart  ***'
   WRITE(*,*)
   if (gcbasis) then
      WRITE(LUPRI,*) 'Your dens.restart was constructed using the grand-canonical (GC) basis,'
      WRITE(LUPRI,*) 'while LSlib_build_exchange uses the standard basis. '
      WRITE(LUPRI,*) 'The GC basis is default when running TRILEVEL or ATOMS.' 
      WRITE(LUPRI,*) 'Contruct a new dens.restart with '
      WRITE(LUPRI,*) '.START'
      WRITE(LUPRI,*) 'H1DIAG'
      call lsquit('Calculation in standard basis, dens.restart in GC basis!',lupri)
   endif
else
   call lsquit('Calculation using LSlib_build_exchange requires a dens.restart!',lupri)
endif

Dsym = .TRUE. !symmetric Density matrix
call mat_init(K,nbast,nbast)
call mat_zero(K)
call II_get_exchange_mat(LUPRI,LUERR,ls%SETTING,D,1,Dsym,K)
WRITE(lupri,*)'The Exchange energy:',mat_dotproduct(D,K)
CALL mat_free(D)
CALL mat_free(K)
call ls_free(ls)
call stats_mem(lupri)
call LSTIMER('LSlib_build_exc',t1,t2,LUPRI)
call config_shutdown(config)
call config_free(config)

END SUBROUTINE LSlib_build_exchange

!> \brief Debug the LSlib routines in this file
!> \author T. Kjaergaard
!> \date 2012-08
!> \param Overlap The one-electron AO-matrix
!> \param nbast The number of oribtals
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE LSlib_debug(lupri,luerr,setting,nbast)
  use precision
  use typedeftype
!  use typedef
  use matrix_util
  use matrix_module
  use matrix_operations
  use memory_handling
  use integralinterfaceMod
IMPLICIT NONE
Integer,intent(in)      :: lupri,luerr,nbast
type(lssetting)   :: setting
!
TYPE(MATRIX)      :: OverlapMat,S
type(matrix)      :: DIPLENmat,DIPLEN(3)
real(realk) :: THR
integer :: nAtoms,I
real(realk),pointer :: Coord(:,:),Charge(:)
THR = 1E-15_realk
nAtoms = setting%molecule(1)%p%nAtoms
call mem_alloc(Coord,3,nAtoms)
call mem_alloc(Charge,nAtoms)
DO I = 1,nAtoms
   Coord(1,I) = setting%molecule(1)%p%ATOM(I)%CENTER(1)
   Coord(2,I) = setting%molecule(1)%p%ATOM(I)%CENTER(2)
   Coord(3,I) = setting%molecule(1)%p%ATOM(I)%CENTER(3)
   Charge(I) = setting%molecule(1)%p%ATOM(I)%CHARGE
ENDDO

call mat_init(S,nbast,nbast)
CALL II_get_overlap(lupri,luerr,setting,S)
call mat_init(OverlapMat,nbast,nbast)
call lsdalton_get_Overlap(Overlapmat%elms,nbast,nAtoms,Coord,Charge,'ccD',lupri)
call VerifyMatrices(S,OverlapMat,'LSlib_debug: lsdalton_get_overlap',THR,lupri)
call mat_free(S)
call mat_free(OverlapMat)

call mat_init(DIPLEN(1),nbast,nbast)
call mat_init(DIPLEN(2),nbast,nbast)
call mat_init(DIPLEN(3),nbast,nbast)
call II_get_prop(LUPRI,LUERR,SETTING,DIPLEN,3,'DIPLEN ')

call mat_init(DIPLENMat,nbast,nbast)
call lsdalton_get_XDIPLEN(DIPLENmat%elms,nbast,nAtoms,Coord,Charge,'ccD',lupri)
call VerifyMatrices(DIPLEN(1),DIPLENmat,'LSlib_debug: lsdalton_get_XDIPLEN',THR,lupri)
call lsdalton_get_YDIPLEN(DIPLENmat%elms,nbast,nAtoms,Coord,Charge,'ccD',lupri)
call VerifyMatrices(DIPLEN(2),DIPLENmat,'LSlib_debug: lsdalton_get_YDIPLEN',THR,lupri)
call lsdalton_get_ZDIPLEN(DIPLENmat%elms,nbast,nAtoms,Coord,Charge,'ccD',lupri)
call VerifyMatrices(DIPLEN(3),DIPLENmat,'LSlib_debug: lsdalton_get_ZDIPLEN',THR,lupri)

call mat_free(DIPLENMat)
call mat_free(DIPLEN(1))
call mat_free(DIPLEN(2))
call mat_free(DIPLEN(3))
call mem_dealloc(Coord)
call mem_dealloc(Charge)
WRITE(lupri,'(A)')'LSlib Test Successful'

END SUBROUTINE LSlib_debug

!> \brief Calculates the AO-Overlap matrix
!> \author T. Kjaergaard
!> \date 2012-08
!> \param Overlap The one-electron AO-matrix
!> \param nbast The number of oribtals
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE lsdalton_get_Overlap(Overlapmat,nbast,nAtoms,Coord,Charge,BasisString,lupri)
  use precision
  use Matrix_module
  use Matrix_Operations
  use typedeftype
  use typedef
  use daltonInfo
  use integralinterfaceMod
IMPLICIT NONE
character(len=3) :: BasisString
Integer,intent(in)      :: nbast,lupri,nAtoms
Real(realk),intent(inout) :: OverlapMat(nbast,nbast)
Real(realk),intent(in) :: Charge(nAtoms),Coord(3,nAtoms)
!
TYPE(DALTONINPUT) :: input
TYPE(MATRIX)      :: OverlapMat1
Integer           :: mtype_save
type(lssetting)   :: setting
call build_setting_from_scratch(input,setting,nbast,nAtoms,Coord,Charge,BasisString,lupri)
!CALL PRINT_MOLECULE_AND_BASIS(LUPRI,input%MOLECULE,input%BASIS%REGULAR)

mtype_save = matrix_type
!matrix_type = mtype_dense
CALL mat_select_type(mtype_dense,lupri)

CALL mat_init(OverlapMat1,nbast,nbast)
CALL II_get_Overlap(lupri,lupri,setting,OverlapMat1)
call dcopy(nbast*nbast,OverlapMat1%elms,1,OverlapMat,1)
CALL mat_free(OverlapMat1)

CALL dalton_finalize(input,lupri,lupri)
call typedef_free_setting(SETTING)
CALL mat_select_type(mtype_save,lupri)
!matrix_type = mtype_save
END SUBROUTINE Lsdalton_get_Overlap

!> \brief Calculates the AO-Overlap matrix
!> \author T. Kjaergaard
!> \date 2012-08
!> \param Overlap The one-electron AO-matrix
!> \param nbast The number of oribtals
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE lsdalton_get_XDIPLEN(XDIPLENmat,nbast,nAtoms,Coord,Charge,BasisString,lupri)
  use precision
  use Matrix_module
  use Matrix_Operations
  use typedef
  use typedeftype
  use daltonInfo
  use integralinterfaceMod
IMPLICIT NONE
character(len=3) :: BasisString
Integer,intent(in)      :: nbast,lupri,nAtoms
Real(realk),intent(inout) :: XDIPLENMat(nbast,nbast)
Real(realk),intent(in) :: Charge(nAtoms),Coord(3,nAtoms)
!
TYPE(DALTONINPUT) :: input
TYPE(MATRIX)      :: Mat1(3)
Integer           :: mtype_save
type(lssetting)   :: setting
call build_setting_from_scratch(input,setting,nbast,nAtoms,Coord,Charge,BasisString,lupri)
!CALL PRINT_MOLECULE_AND_BASIS(LUPRI,input%MOLECULE,input%BASIS%REGULAR)

mtype_save = matrix_type
!matrix_type = mtype_dense
CALL mat_select_type(mtype_dense,lupri)
CALL mat_init(Mat1(1),nbast,nbast)
CALL mat_init(Mat1(2),nbast,nbast)
CALL mat_init(Mat1(3),nbast,nbast)

call II_get_prop(LUPRI,LUPRI,SETTING,mat1,3,'DIPLEN ')

call dcopy(nbast*nbast,Mat1(1)%elms,1,XdiplenMat,1)
CALL mat_free(Mat1(1))
CALL mat_free(Mat1(2))
CALL mat_free(Mat1(3))

CALL dalton_finalize(input,lupri,lupri)
call typedef_free_setting(SETTING)
!matrix_type = mtype_save
CALL mat_select_type(mtype_save,lupri)
END SUBROUTINE Lsdalton_get_XDIPLEN

!> \brief Calculates the AO-Overlap matrix
!> \author T. Kjaergaard
!> \date 2012-08
!> \param Overlap The one-electron AO-matrix
!> \param nbast The number of oribtals
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE lsdalton_get_YDIPLEN(YDIPLENmat,nbast,nAtoms,Coord,Charge,BasisString,lupri)
  use precision
  use Matrix_module
  use Matrix_Operations
  use daltonInfo
  use typedef
  use typedeftype
  use integralinterfaceMod
IMPLICIT NONE
character(len=3) :: BasisString
Integer,intent(in)      :: nbast,lupri,nAtoms
Real(realk),intent(inout) :: YDIPLENMat(nbast,nbast)
Real(realk),intent(in) :: Charge(nAtoms),Coord(3,nAtoms)
!
TYPE(DALTONINPUT) :: input
TYPE(MATRIX)      :: Mat1(3)
Integer           :: mtype_save
type(lssetting)   :: setting
call build_setting_from_scratch(input,setting,nbast,nAtoms,Coord,Charge,BasisString,lupri)
!CALL PRINT_MOLECULE_AND_BASIS(LUPRI,input%MOLECULE,input%BASIS%REGULAR)

mtype_save = matrix_type
!matrix_type = mtype_dense
CALL mat_select_type(mtype_dense,lupri)
CALL mat_init(Mat1(1),nbast,nbast)
CALL mat_init(Mat1(2),nbast,nbast)
CALL mat_init(Mat1(3),nbast,nbast)

call II_get_prop(LUPRI,LUPRI,SETTING,mat1,3,'DIPLEN ')

call dcopy(nbast*nbast,Mat1(2)%elms,1,YdiplenMat,1)
CALL mat_free(Mat1(1))
CALL mat_free(Mat1(2))
CALL mat_free(Mat1(3))

CALL dalton_finalize(input,lupri,lupri)
call typedef_free_setting(SETTING)
!matrix_type = mtype_save
CALL mat_select_type(mtype_save,lupri)
END SUBROUTINE Lsdalton_get_YDIPLEN

!> \brief Calculates the AO-Overlap matrix
!> \author T. Kjaergaard
!> \date 2012-08
!> \param Overlap The one-electron AO-matrix
!> \param nbast The number of oribtals
!> \param lupri The default print-unit. If -1 on input it opens default LSDALTON.OUT
!> \param luerr The dafault error-unit. If -1 on input it opens default LSDALTON.ERR
!> Note that if both LSDALTON.OUT and LSDALTON.ERR are already open, and the -1 
!> unit-numbers are provided, the code will crash (when attemting to reopen
!> a file that is already open).
SUBROUTINE lsdalton_get_ZDIPLEN(ZDIPLENmat,nbast,nAtoms,Coord,Charge,BasisString,lupri)
  use precision
  use Matrix_module
  use Matrix_Operations
  use typedef
  use typedeftype
  use daltonInfo
  use integralinterfaceMod
IMPLICIT NONE
character(len=3) :: BasisString
Integer,intent(in)      :: nbast,lupri,nAtoms
Real(realk),intent(inout) :: ZDIPLENMat(nbast,nbast)
Real(realk),intent(in) :: Charge(nAtoms),Coord(3,nAtoms)
!
TYPE(DALTONINPUT) :: input
TYPE(MATRIX)      :: Mat1(3)
Integer           :: mtype_save
type(lssetting)   :: setting
call build_setting_from_scratch(input,setting,nbast,nAtoms,Coord,Charge,BasisString,lupri)
!CALL PRINT_MOLECULE_AND_BASIS(LUPRI,input%MOLECULE,input%BASIS%REGULAR)

mtype_save = matrix_type
!matrix_type = mtype_denseC
CALL mat_select_type(mtype_dense,lupri)
CALL mat_init(Mat1(1),nbast,nbast)
CALL mat_init(Mat1(2),nbast,nbast)
CALL mat_init(Mat1(3),nbast,nbast)

call II_get_prop(LUPRI,LUPRI,SETTING,mat1,3,'DIPLEN ')

call dcopy(nbast*nbast,Mat1(3)%elms,1,ZdiplenMat,1)
CALL mat_free(Mat1(1))
CALL mat_free(Mat1(2))
CALL mat_free(Mat1(3))

CALL dalton_finalize(input,lupri,lupri)
call typedef_free_setting(SETTING)
!matrix_type = mtype_save
CALL mat_select_type(mtype_save,lupri)
END SUBROUTINE Lsdalton_get_ZDIPLEN

subroutine build_setting_from_scratch(input,setting,nbast,nAtoms,Coord,Charge,&
     & BasisString,lupri)
  use precision
  use configurationType, only: configitem
  use configuration, only: config_set_default_config, config_read_input, config_shutdown, config_free
  use Matrix_module
  use Matrix_Operations
  use ls_Integral_Interface
  use daltonInfo
  use molecule_type
  use BUILDBASISSET
  use typedef
  use typedeftype
  use integral_type
  use memory_handling
  use io
  use basis_typetype
#ifdef VAR_MPI
  use lsmpi_typeParam
  use lsmpi_type
  use lsmpi_param
#endif
  implicit none
  TYPE(DALTONINPUT)    :: input
  character(len=3) :: BasisString
  Integer,intent(in)      :: nbast,lupri,nAtoms
  type(lssetting) :: setting
  Real(realk),intent(in) :: Charge(nAtoms),Coord(3,nAtoms)
  !
  TYPE(integralconfig)   :: integral
  character(len=80) :: BasisString2
  TYPE(BASISSETLIBRARYITEM) :: LIBRARY(nBasisBasParam)  
  integer,pointer     :: UNIQUECHARGES(:)
  Integer             :: nbas,I,J,nUCharge
  integer(kind=ls_mpik)::ierr,mynum,nodtot
  call integral_set_default_config(integral)
  input%DALTON = integral
  do I=1,80
     BasisString2(I:I) = ' '
  enddo
  NULLIFY(input%AUXMOLECULE)
  NULLIFY(input%MOLECULE)
  NULLIFY(input%BASIS)
  ALLOCATE(input%AUXMOLECULE)
  ALLOCATE(input%MOLECULE)
  ALLOCATE(input%BASIS)
  input%AUXMOLECULE%nAtoms=0
  input%AUXMOLECULE%nSubSystems=0
  CALL io_init(input%IO)
  call build_Molecule_From_coordList(input%MOLECULE,coord,natoms,charge,lupri)
  SELECT CASE(BasisString)
  CASE('ccd'); BasisString2(1:7) = 'cc-pVDZ'
  CASE('ccD'); BasisString2(1:7) = 'cc-pVDZ'
  CASE('CCD'); BasisString2(1:7) = 'cc-pVDZ'
  CASE('cct'); BasisString2(1:7) = 'cc-pVTZ'
  CASE('ccT'); BasisString2(1:7) = 'cc-pVTZ'
  CASE('CCT'); BasisString2(1:7) = 'cc-pVTZ'
  CASE('ccq'); BasisString2(1:7) = 'cc-pVQZ'
  CASE('ccQ'); BasisString2(1:7) = 'cc-pVQZ'
  CASE('CCQ'); BasisString2(1:7) = 'cc-pVQZ'
  CASE('cc5'); BasisString2(1:7) = 'cc-pV5Z'
  CASE('CC5'); BasisString2(1:7) = 'cc-pV5Z'
  CASE('cc6'); BasisString2(1:7) = 'cc-pV6Z'
  CASE('CC6'); BasisString2(1:7) = 'cc-pV6Z'
  CASE DEFAULT
   print*,'STRING GIVEN:',BasisString
   print*,'unknown basis only ccd to cc6 implemented'
   call lsquit('unknown basis',-1)
  END SELECT
  nUCharge=0
  DO J=1,50
     ATOMloop: DO I=1,nAtoms
        IF(NINT(CHARGE(I)).EQ.J)THEN
           nUCharge=nUCharge+1
           EXIT ATOMloop
        ENDIF
     ENDDO ATOMloop
  ENDDO
  call mem_alloc(UNIQUECHARGES,nUCharge)
  nUCharge=0
  DO J=1,50
     ATOMloop2: DO I=1,nAtoms
        IF(NINT(CHARGE(I)).EQ.J)THEN
           nUCharge=nUCharge+1
           UNIQUECHARGES(nUCharge) = J
           EXIT ATOMloop2
        ENDIF
     ENDDO ATOMloop2
  ENDDO

  call nullifyMainBasis(input%BASIS)
  LIBRARY(RegBasParam)%BASISSETNAME = BasisString2
  LIBRARY(RegBasParam)%nbasissets = 1
  LIBRARY(RegBasParam)%nCharges(1) = nUCharge
  LIBRARY(RegBasParam)%Charges(1,1:nUCharge) = UNIQUECHARGES(1:nUCharge)
  LIBRARY(RegBasParam)%pointcharges = .FALSE.
  LIBRARY(RegBasParam)%phantom = .FALSE.
  LIBRARY(RegBasParam)%DunningsBasis = .TRUE.
  LIBRARY(RegBasParam)%GeminalScalingFactor = 1.0E0_realk
  call mem_dealloc(UNIQUECHARGES)  
  call Build_BASIS(LUPRI,0,input%MOLECULE,input%BASIS%BINFO(RegBasParam),LIBRARY,&
       &'REGULAR  ',.FALSE.,.FALSE.,.FALSE.,.TRUE.,RegBasParam)
  input%BASIS%WBASIS(RegBasParam)=.TRUE.

  CALL typedef_init_setting(setting)
  CALL typedef_set_default_setting(setting,input)
  setting%SCHEME%DoSpherical = .TRUE.
#ifdef VAR_MPI
  call get_rank_for_comm(MPI_COMM_LSDALTON,mynum)
  CALL get_size_for_comm(MPI_COMM_LSDALTON,nodtot)
  setting%numNodes = nodtot 
  setting%node = mynum
  setting%comm = MPI_COMM_LSDALTON
#endif

end subroutine build_setting_from_scratch

!> \brief The number of unique geometrical derivative components for a given order
!> \author Simen Reine
!> \date 26/2-2017
!> \param N  The number of atoms
!> \param order Geometrical deriavative order
INTEGER FUNCTION num_geo_packed(N,order)
implicit none
integer, intent(IN) :: N, order
!
integer :: i, num, den, nn
integer :: nGeo

IF (order.EQ.0) THEN
  nGeo = 1
ELSE
  ! The number of derivative components are given as 3N*(3N+1)*...(3N+k)/(k+1)!
  ! with k is the geometrical derivative order
  nn = 3*N

  !Collect numerator and denumerator separatly, to avoid round-off errors
  num = 1
  den = 1
  DO i=1,order
    num = num*nn
    den = den*i
    nn = nn + 1
  ENDDO
  !At this stage the division returns a pure integer
  nGeo = num/den
ENDIF
num_geo_packed = nGeo
END FUNCTION num_geo_packed

