!> @file
!> Write a molecule input/output file
MODULE WRITEMOLEFILE
use files
  use precision
  use TYPEDEF
  use molecule_module
  use fundamental
  use lattice_type
  use molecule_typetype
  use basis_typetype
  use ls_util, only: lower_case_string, sed_string, augment_string
  use fundamental, only: bohr_to_angstrom, element_symbol
  private 

  public :: WRITE_MOLECULE_OUTPUT

contains
!> \brief builds a molecule input or output file
!> \author T. Kjaergaard
!> \date 2010
!> \param filename name of the molecule file to be written
!> \param molecule the molecule structure to be built
!> \param basis the basisinfo structure - info on basis sets 
!> \param lupri the logical unit number for the output file
!>  - 2019-10-30 (Simen Reine): Print xyz-file by default
SUBROUTINE WRITE_MOLECULE_OUTPUT(filename,MOLECULE,BASIS,lupri,xyz)
implicit none
Character*(*)        :: filename
INTEGER,intent(in)            :: LUPRI
TYPE(MOLECULEINFO),intent(in) :: MOLECULE
TYPE(BASISINFO),intent(in)    :: BASIS
LOGICAL,optional              :: xyz
!
LOGICAL :: print_xyz
character(len=80) :: xyzfile
!
print_xyz = .TRUE.
IF (present(xyz)) print_xyz = xyz

call WRITE_MOLECULE_OUTPUT_FILE(filename,MOLECULE,BASIS,lupri)
IF (print_xyz) THEN

  !Generate xyz filename
  xyzfile = filename
  call lower_case_string(xyzfile)     !Make lowercase 
  call sed_string(xyzfile,'.','_')    !Replace . with _
  call augment_string(xyzfile,'.xyz') !Add .xyz to the filename

  call WRITE_MOLECULE_XYZ_FILE(xyzfile,MOLECULE,BASIS,lupri)
ENDIF

END SUBROUTINE WRITE_MOLECULE_OUTPUT

!> \brief builds a molecule input or output file
!> \author T. Kjaergaard
!> \date 2010
!> \param filename name of the molecule file to be written
!> \param molecule the molecule structure to be built
!> \param basis the basisinfo structure - info on basis sets 
!> \param lupri the logical unit number for the output file
!>  - 2019-10-30 (Simen Reine): Keep original atom order
SUBROUTINE WRITE_MOLECULE_OUTPUT_FILE(filename,MOLECULE,BASIS,lupri)
implicit none
Character*(*)        :: filename
INTEGER,intent(in)            :: LUPRI
TYPE(MOLECULEINFO),intent(in) :: MOLECULE
TYPE(BASISINFO),intent(in)    :: BASIS
!
integer :: LUMOL,R,A,IATOMTYPE,natomsOfAtomtype,I,J,type,natomtypes,icharge,jcharge
logical :: moleculefile_exist,AUXBASIS,ADMMBASIS
real(realk) :: CHARGE
character(len=5)  :: natomsstring
character(len=6)  :: chargestring
character(len=3)  :: chargestring2

INQUIRE(file=filename,EXIST=moleculefile_exist) 
IF(moleculefile_exist)THEN
   WRITE(lupri,*)'WARNING WRITE_MOLECULE_OUTPUT_FILE subroutine is overwriting file'
   WRITE(lupri,*)'with filename:',filename
ENDIF
LUMOL=-1
CALL LSOPEN(LUMOL,filename,'UNKNOWN','FORMATTED')

!we use ATOMBASIS format as default as all BASIS formats can be written 
!in ATOMBASIS format, but not all ATOMBASIS formats can be written in BASIS
WRITE(lumol,'(A)')'ATOMBASIS' 
WRITE(lumol,'(A)')'This file have been generated using the WRITE_MOLECULE_OUTPUT_FILE subroutine'
WRITE(lumol,'(A)')'Output is in Bohr'
natomtypes = BASIS%BINFO(RegBasParam)%natomtypes
IF(natomtypes.LT. 10)THEN
   WRITE(natomsstring,'(I1,A)')natomtypes,'    '
ELSEIF(natomtypes.LT. 100)THEN
   WRITE(natomsstring,'(I2,A)')natomtypes,'   '
ELSEIF(natomtypes.LT. 1000)THEN
   WRITE(natomsstring,'(I3,A)')natomtypes,'  '
ELSEIF(natomtypes.LT. 10000)THEN
   WRITE(natomsstring,'(I4,A)')natomtypes,' '
ELSEIF(natomtypes.LT. 100000)THEN
   WRITE(natomsstring,'(I5)')natomtypes,' '
ELSE
   WRITE(lupri,*)'Error in WRITE_MOLECULE_OUTPUT_FILE 100.000 atoms or more of a single type.'
ENDIF
iCharge=INT(MOLECULE%charge)
IF(icharge.LT.-9)THEN
   WRITE(chargestring2,'(A,I2)') '-',ABS(icharge)
ELSEIF(icharge.LT. 0)THEN
   WRITE(chargestring2,'(A,I1,A)') '-',ABS(icharge),' '
ELSEIF(icharge.LT. 10)THEN
   WRITE(chargestring2,'(I1,A)') icharge,'  '
ELSEIF(icharge.LT. 100)THEN
   WRITE(chargestring2,'(I2,A)') icharge,' '
ELSEIF(icharge.LT. 1000)THEN
   WRITE(chargestring2,'(I3)') icharge
ELSE
   WRITE(lupri,*)'Error in WRITE_MOLECULE_OUTPUT_FILE charge .gt. 1000?'
ENDIF

WRITE(lumol,'(A,A5,A,A3,A)')'Atomtypes=',natomsstring,'Charge=',chargestring2,' Nosymmetry'

R = BASIS%BINFO(RegBasParam)%Labelindex
A = BASIS%BINFO(AuxBasParam)%Labelindex
IF(BASIS%BINFO(AuxBasParam)%natomtypes.EQ. 0)THEN
   AUXBASIS = .FALSE.
ELSE
   AUXBASIS = .TRUE.
ENDIF
IF(BASIS%BINFO(ADMBasParam)%natomtypes.EQ. 0)THEN
   ADMMBASIS = .FALSE.
ELSE
   ADMMBASIS = .TRUE.
ENDIF

IATOMTYPE = -99
DO I=1,MOLECULE%natoms   
  IF(R.EQ. 0)THEN
    ICHARGE = INT(MOLECULE%ATOM(I)%CHARGE)
    type = BASIS%BINFO(REGBASPARAM)%CHARGEINDEX(ICHARGE)
  ELSE
    type = MOLECULE%ATOM(I)%IDtype(R)
  ENDIF
  CHARGE = MOLECULE%ATOM(I)%CHARGE
  IF(type.NE.IATOMTYPE)THEN ! New atomic type
     IATOMTYPE        = type
     ! Determine number of consecutive atoms of the same type (charge and basis). These will 
     ! then be printed in the same block of the output molecule file
     natomsOfAtomtype = 1
     DO J=I+1,MOLECULE%natoms
       IF(R.EQ. 0)THEN
         JCHARGE = INT(MOLECULE%ATOM(J)%CHARGE)
         type = BASIS%BINFO(REGBASPARAM)%CHARGEINDEX(JCHARGE)
       ELSE
         type = MOLECULE%ATOM(J)%IDtype(R)
       ENDIF
       IF(type.EQ.IATOMTYPE)THEN
         natomsOfAtomtype = natomsOfAtomtype + 1
       ELSE
         EXIT
       ENDIF
     ENDDO

     IF(natomsOfAtomtype.LT. 10)THEN
        WRITE(natomsstring,'(I1,A)')natomsOfAtomtype,'    '
     ELSEIF(natomsOfAtomtype.LT. 100)THEN
        WRITE(natomsstring,'(I2,A)')natomsOfAtomtype,'   '
     ELSEIF(natomsOfAtomtype.LT. 1000)THEN
        WRITE(natomsstring,'(I3,A)')natomsOfAtomtype,'  '
     ELSEIF(natomsOfAtomtype.LT. 10000)THEN
        WRITE(natomsstring,'(I4,A)')natomsOfAtomtype,' '
     ELSEIF(natomsOfAtomtype.LT. 100000)THEN
        WRITE(natomsstring,'(I5)')natomsOfAtomtype,' '
     ELSE
        WRITE(lupri,*)'Error in WRITE_MOLECULE_OUTPUT_FILE 100.000 atoms or more of a single type.'
     ENDIF
     IF(charge.LT. 100)THEN
        WRITE(chargestring,'(F5.2,A)') charge,' '
     ELSEIF(charge.LT. 1000)THEN
        WRITE(chargestring,'(F6.2)') charge
     ELSE
        WRITE(lupri,*)'Error in WRITE_MOLECULE_OUTPUT_FILE charge .gt. 1000?'
     ENDIF

     IF(AUXBASIS)THEN
       IF (ADMMBASIS) THEN
           WRITE(lumol,'(A,A6,A,A5,6A)')'Charge=',chargestring,' Atoms=',natomsString,&
            & ' Basis=',TRIM(BASIS%BINFO(REGBASPARAM)%ATOMTYPE(iatomtype)%NAME),&
            & ' Aux=',TRIM(BASIS%BINFO(AUXBASPARAM)%ATOMTYPE(iatomtype)%NAME),&
            & ' ADMM=',TRIM(BASIS%BINFO(ADMBASPARAM)%ATOMTYPE(iatomtype)%NAME)
       ELSE
         WRITE(lumol,'(A,A6,A,A5,4A)')'Charge=',chargestring,' Atoms=',natomsString,&
              & ' Basis=',TRIM(BASIS%BINFO(REGBASPARAM)%ATOMTYPE(iatomtype)%NAME),&
              & ' Aux=',TRIM(BASIS%BINFO(AUXBASPARAM)%ATOMTYPE(iatomtype)%NAME)
       ENDIF
     ELSE
       IF (ADMMBASIS) THEN
         WRITE(lumol,'(A,A6,A,A5,4A)')'Charge=',Chargestring,' Atoms=',natomsString,&
            & ' Basis=',TRIM(BASIS%BINFO(REGBASPARAM)%ATOMTYPE(iatomtype)%NAME),&
            & ' ADMM=',TRIM(BASIS%BINFO(ADMBASPARAM)%ATOMTYPE(iatomtype)%NAME)
       ELSE
         WRITE(lumol,'(A,A6,A,A5,2A)')'Charge=',Chargestring,' Atoms=',natomsString,&
              & ' Basis=',TRIM(BASIS%BINFO(REGBASPARAM)%ATOMTYPE(iatomtype)%NAME)
       ENDIF
     ENDIF
  ENDIF
  CHARGE = MOLECULE%ATOM(I)%CHARGE
  WRITE(lumol,'(A4,1X,3F16.8)') MOLECULE%ATOM(I)%NAME,&
      & MOLECULE%ATOM(I)%CENTER(1),&
      & MOLECULE%ATOM(I)%CENTER(2),MOLECULE%ATOM(I)%CENTER(3)
ENDDO

CALL LSCLOSE(LUMOL,'KEEP')

END SUBROUTINE WRITE_MOLECULE_OUTPUT_FILE

!> \brief builds an xyz input/output file
!> \author Simen Reine
!> \date 2019-10-30
!> \param filename name of the molecule file to be written
!> \param molecule the molecule structure to be built
!> \param basis the basisinfo structure - info on basis sets 
!> \param lupri the logical unit number for the output file
SUBROUTINE WRITE_MOLECULE_XYZ_FILE(filename,MOLECULE,BASIS,lupri)
implicit none
Character*(*)        :: filename
INTEGER,intent(in)            :: LUPRI
TYPE(MOLECULEINFO),intent(in) :: MOLECULE
TYPE(BASISINFO),intent(in)    :: BASIS
!
integer :: LUMOL,natoms,I,J,icharge
logical :: moleculefile_exist
character(len=5)  :: natomsstring
character(len=3)  :: chargestring
character(len=2)  :: symbol


INQUIRE(file=filename,EXIST=moleculefile_exist) 
IF(moleculefile_exist)THEN
   WRITE(lupri,*)'WARNING WRITE_MOLECULE_XYZ_FILE subroutine is overwriting file'
   WRITE(lupri,*)'with filename:',filename
ENDIF
LUMOL=-1
CALL LSOPEN(LUMOL,filename,'UNKNOWN','FORMATTED')

nAtoms = MOLECULE%nAtoms
IF(nAtoms.LT. 10)THEN
   WRITE(natomsstring,'(I1,A)')nAtoms,'    '
ELSEIF(nAtoms.LT. 100)THEN
   WRITE(natomsstring,'(I2,A)')nAtoms,'   '
ELSEIF(nAtoms.LT. 1000)THEN
   WRITE(natomsstring,'(I3,A)')nAtoms,'  '
ELSEIF(nAtoms.LT. 10000)THEN
   WRITE(natomsstring,'(I4,A)')nAtoms,' '
ELSEIF(nAtoms.LT. 100000)THEN
   WRITE(natomsstring,'(I5)')nAtoms,' '
ELSE
   WRITE(lupri,*)'Error in WRITE_MOLECULE_XYZ_FILE 100.000 atoms or more.'
ENDIF
iCharge=INT(MOLECULE%charge)
IF(icharge.LT.-99)THEN
   WRITE(lupri,*)'Error in WRITE_MOLECULE_XYZ_FILE charge .lt. -100?'
ELSEIF(icharge.LT.-9)THEN
   WRITE(chargestring,'(A,I2)') '-',ABS(icharge)
ELSEIF(icharge.LT. 0)THEN
   WRITE(chargestring,'(A,I1,A)') '-',ABS(icharge),' '
ELSEIF(icharge.LT. 10)THEN
   WRITE(chargestring,'(I1,A)') icharge,'  '
ELSEIF(icharge.LT. 100)THEN
   WRITE(chargestring,'(I2,A)') icharge,' '
ELSEIF(icharge.LT. 1000)THEN
   WRITE(chargestring,'(I3)') icharge
ELSE
   WRITE(lupri,*)'Error in WRITE_MOLECULE_XYZ_FILE charge .gt. 1000?'
ENDIF  
WRITE(lumol,'(A)') natomsstring
WRITE(lumol,'(A,A3,A)') 'Charge=',chargestring,' ---  generated by LSDalton'

DO I=1,MOLECULE%natoms   
  symbol = element_symbol(int(MOLECULE%ATOM(I)%charge))
  WRITE(lumol,'(A2,1X,3F24.16)') symbol,(MOLECULE%ATOM(I)%CENTER(J)*bohr_to_angstrom,J=1,3)
ENDDO

CALL LSCLOSE(LUMOL,'KEEP')

END SUBROUTINE WRITE_MOLECULE_XYZ_FILE

END MODULE
