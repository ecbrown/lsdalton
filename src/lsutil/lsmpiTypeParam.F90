module lsmpi_typeParam
  use precision
#ifdef VAR_MPI
  use lsmpi_module
#endif
!!!!!!!!!!!!!!!!!!!!!!!!!!!
!integer conversion factor!
!!!!!!!!!!!!!!!!!!!!!!!!!!!
  integer,parameter :: MaxIncreaseSize = 50000000 !0.4 GB

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!Checking and measuring variables!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  logical                     :: AddToBuffer
  integer(kind=long)          :: iLog,iDP,iInt4,iInt8,iCha,iSho
  integer(kind=long)          :: nLog,nDP,nInteger4,nInteger8,nCha,nShort
  real(realk),pointer         :: lsmpibufferDP(:)
  integer(kind=4),pointer     :: lsmpibufferInt4(:)
  integer(kind=8),pointer     :: lsmpibufferInt8(:)
  !note lsmpibufferSho is needed because the reduction is different for short integer
  !then for integer. lsmpi_int_reduction is used for lsmpibufferInt4 which uses MPI_SUM
  !lsmpi_sho_reduction is used for lsmpibufferSho which uses MPI_MAX
  integer(kind=short),pointer :: lsmpibufferSho(:) 
  logical,pointer             :: lsmpibufferLog(:)
  character,pointer           :: lsmpibufferCha(:)
  integer,parameter           :: incremLog=169,incremDP=100,incremInteger=626
  integer,parameter           :: incremCha             = 1510
  real(realk)                 :: poketime              = 0.0E0_realk
  integer(kind=long)          :: poketimes             = 0
  real(realk)                 :: time_lsmpi_win_unlock = 0.0E0_realk
  real(realk)                 :: time_lsmpi_wait       = 0.0E0_realk
  real(realk)                 :: time_lsmpi_win_flush  = 0.0E0_realk

  integer(kind=long),save :: incremLogSave,incremDPSave,incremIntegerSave,incremChaSave

!$OMP THREADPRIVATE(AddToBuffer,iLog,iDP,iInt4,iInt8,iCha,iSho,&
!$OMP nLog,nDP,nInteger4,nInteger8,nCha,lsmpibufferDP,lsmpibufferInt4,&
!$OMP lsmpibufferInt8,lsmpibufferLog,lsmpibufferCha,nShort,lsmpibufferSho)

public :: NullifyMPIbuffers,lsmpi_buffer_set_increm,lsmpi_buffer_get_increm,&
     & PrintMPIbuffersizes,GET_MPI_COMM_SELF,AddToBuffer,iLog,iDP,iInt4,iInt8,iCha,iSho,&
     & nLog,nDP,nInteger4,nInteger8,nCha,lsmpibufferDP,lsmpibufferInt4,&
     & lsmpibufferInt8,lsmpibufferLog,lsmpibufferCha,nShort,lsmpibufferSho,&
     & time_lsmpi_win_flush,time_lsmpi_wait,time_lsmpi_win_unlock,poketimes,&
     & poketime,incremCha,incremLog,incremDP,incremInteger,MaxIncreaseSize

private

contains
  SUBROUTINE NullifyMPIbuffers()
    implicit none
    nullify(lsmpibufferDP)
    nullify(lsmpibufferInt4)
    nullify(lsmpibufferInt8)
    nullify(lsmpibufferLog)
    nullify(lsmpibufferCha)
    nLog=0
    nDP=0
    nInteger4=0
    nInteger8=0
    nCha=0
    iLog=0
    iDP=0
    iInt4=0
    iInt8=0
    iCha=0
    incremLogSave=incremLog
    incremDPSave=incremDP
    incremIntegerSave=incremInteger
  END SUBROUTINE NULLIFYMPIBUFFERS

  SUBROUTINE LSMPI_BUFFER_SET_INCREM(incremLogIn,incremDPIn,incremIntegerIn,incremChaIn)
    implicit none
    integer(kind=long),intent(in) :: incremLogIn,incremDPIn,incremIntegerIn,incremChaIN

    incremLogSave=incremLogIn
    incremDPSave=incremDPIn
    incremIntegerSave=incremIntegerIn
    incremChaSave = incremChaIn

  END SUBROUTINE LSMPI_BUFFER_SET_INCREM

  SUBROUTINE LSMPI_BUFFER_GET_INCREM(incremLogIn,incremDPIn,incremIntegerIn,incremChaIn)
    implicit none
    integer(kind=long),intent(inout) :: incremLogIn,incremDPIn,incremIntegerIn,incremChaIn

    incremLogIn = incremLogSave
    incremDPIn = incremDPSave
    incremIntegerIn = incremIntegerSave
    incremChaIn = incremChaSave

  END SUBROUTINE LSMPI_BUFFER_GET_INCREM

  SUBROUTINE PrintMPIbuffersizes()
    implicit none
    print*,'# DoublePrecison elements',nDP
    print*,'# Integer 4 elements     ',nInteger4
    print*,'# Integer 8 elements     ',nInteger8
    print*,'# Logical elements       ',nLog
    print*,'# Character elements     ',nCha
  END SUBROUTINE PRINTMPIBUFFERSIZES

#ifdef VAR_MPI
    SUBROUTINE GET_MPI_COMM_SELF(outputcomm)
      implicit none
      integer(kind=ls_mpik),intent(inout) :: OutputComm   
      OutputComm = MPI_COMM_SELF !Predefined Communicator - the local processor
    END SUBROUTINE GET_MPI_COMM_SELF
#endif

  end module lsmpi_typeParam


