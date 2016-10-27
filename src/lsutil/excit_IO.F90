module excitation_IO

use precision
use matrix_module, only: matrix
use matrix_operations, only: mat_write_to_disk, mat_read_from_disk
use files, only: lsopen, lsclose
use memory_handling, only: mem_alloc,mem_dealloc

public :: write_excitation_energies_and_vectors,read_excitation_energies_and_vectors

private
CONTAINS

!> Subroutine to write the calculated excitation energies and vectors to file
!> \param eivecs the excitation eigenvetors
!> \param eival the excitation energies
!> \param nexci the number of excitation
!> \param nexci the number of excitation
subroutine  write_excitation_energies_and_vectors(eivecs,eival,nexci)
implicit none
type(matrix),intent(IN) :: eivecs(nexci)
real(realk),intent(IN)  :: eival(nexci)
integer,intent(IN)      :: nexci
!
logical :: onMaster
integer :: lurestart,i
   
OnMaster=.TRUE.
lurestart = -1

CALL LSOPEN(lurestart,'scf_rsp_eigenvecs_ao.restart','unknown','UNFORMATTED')
rewind(lurestart)
write(lurestart) int(nexci,kind=long)
do i = 1,nexci
   write(lurestart) int(i,kind=long), eival(i)
   call mat_write_to_disk(lurestart,eivecs(i),OnMaster)
enddo
CALL LSCLOSE(lurestart,'KEEP')
end subroutine  write_excitation_energies_and_vectors

!> Subroutine to read the calculated excitation energies and vectors to file
!> \param eivecs the excitation eigenvetors
!> \param eival the excitation energies
!> \param nexci the number of excitation
!> \param nexci the number of excitation
!> \param selectedExci a selected set of excitation enerergies (assumed to be ordered from low to high)
!> \param delete the number of excitation
subroutine read_excitation_energies_and_vectors(eivecs,eival,nexci,selectedExci,delete)
implicit none
type(matrix),intent(INOUT) :: eivecs(nexci)
real(realk),intent(OUT)    :: eival(nexci)
integer,intent(IN)         :: nexci
integer,optional,target    :: selectedExci(nexci)
logical,optional           :: delete
!
logical :: onMaster,doDelete
integer :: lurestart,i,max_exci,i_current
integer(kind=long) :: nexci_disk,i_long
Integer,pointer    :: exci(:)
   
doDelete = .FALSE.
IF (present(delete)) doDelete = delete

max_exci = nexci
IF (present(selectedExci)) THEN
  DO i=2,nexci
    IF (selectedExci(I) .LE. selectedExci(i-1)) CALL &
    & LSQUIT('Error in read_excitation_energies_and_vectors. selectedExci not ordered from low to high.',-1)
  ENDDO
  max_exci = selectedExci(nexci)
  exci => selectedExci
ELSE
  call mem_alloc(exci,nexci)
  DO i=1,nexci
   exci(i) = i
  ENDDO
ENDIF

OnMaster=.TRUE.
lurestart = -1

CALL LSOPEN(lurestart,'scf_rsp_eigenvecs_ao.restart','unknown','UNFORMATTED')
rewind(lurestart)
read(lurestart) nexci_disk
IF (nexci_disk.LT.int(max_exci,kind=long)) THEN
  call lsquit('Error in read_excitation_energies_and_vectors. Asking for too many/high eigenvectors/-values.',-1)
ENDIF

!In the case of selectedExci use the next eigenvector/-value to read intermediate vectors/values
i_current = 1
do i = 1,max_exci
   read(lurestart) i_long, eival(i_current)
   call mat_read_from_disk(lurestart,eivecs(i_current),OnMaster)
   IF (exci(i_current).EQ.i) THEN 
     i_current = i_current+1
   ENDIF
enddo

IF (.NOT.present(selectedExci)) call mem_dealloc(exci)

IF (doDelete) THEN
  print*,'REMOVE solutions to disk for restart molcfg%solver%rsp_restart_exci'
  CALL LSCLOSE(lurestart,'DELETE')
ELSE
  CALL LSCLOSE(lurestart,'KEEP')
ENDIF
end subroutine  read_excitation_energies_and_vectors

end module excitation_IO
