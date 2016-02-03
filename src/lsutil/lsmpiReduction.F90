module lsmpi_ReductionMod
  use lsmpi_param
  use precision
  use lsmpi_typeParam
  use,intrinsic :: iso_c_binding,only:c_ptr,c_f_pointer,c_associated,&
       & c_null_ptr,c_loc
  use LSparameters
  use memory_handling, only: mem_alloc,mem_dealloc, max_mem_used_global,&
       & longintbuffersize, print_maxmem, stats_mem, copy_from_mem_stats,&
       & init_globalmemvar, stats_mpi_mem, copy_to_mem_stats, &
       & MemModParamPrintMemory, Print_Memory_info, &
       & MemModParamPrintMemorylupri, mem_allocated_global
#ifdef VAR_MPI
  use infpar_module
  use lsmpi_module
#endif

  INTERFACE lsmpi_reduction
     MODULE PROCEDURE lsmpi_reduction_realk_single, &
          &           lsmpi_reduction_realk, &
          &           lsmpi_reduction_realk_wrapper8, &
          &           lsmpi_reduction_realkM4,lsmpi_reduction_realkM8, &
          &           lsmpi_reduction_realkT4,lsmpi_reduction_realkT8, &
          &           lsmpi_reduction_realk4D4,lsmpi_reduction_realk4D8, &
          &           lsmpi_reduction_integer4,lsmpi_reduction_integer4_wrapper8, &
          &           lsmpi_reduction_integer8,lsmpi_reduction_integer8_wrapper8, &
          &           lsmpi_reduction_integer4M4,lsmpi_reduction_integer4M8,&
          &           lsmpi_reduction_integer8M4,lsmpi_reduction_integer8M8
  END INTERFACE lsmpi_reduction

  INTERFACE lsmpi_int_reduction
    MODULE PROCEDURE lsmpi_int8_reduction,lsmpi_int4_reduction
  END INTERFACE lsmpi_int_reduction

  INTERFACE lsmpi_sho_reduction
    MODULE PROCEDURE lsmpi_shoV_reduction,lsmpi_shoV_reduction_wrapper8
  END INTERFACE lsmpi_sho_reduction

  INTERFACE lsmpi_local_reduction
     MODULE PROCEDURE lsmpi_local_reduction_realkVN4,&
          & lsmpi_local_reduction_realkVN8,&
          & lsmpi_local_reduction_realkM,lsmpi_local_reduction_realkT,&
          & lsmpi_local_reduction_realkQ,lsmpi_local_reduction_intV,&
          & lsmpi_local_reduction_realk,lsmpi_local_reduction_int, &
          & lsmpi_local_reduction_realkVN8_parts, &
          & lsmpi_local_reduction_realkVN4_parts
  END INTERFACE lsmpi_local_reduction

  INTERFACE lsmpi_allreduce
     MODULE PROCEDURE lsmpi_allreduce_D,&
          & lsmpi_allreduce_D1N4,lsmpi_allreduce_D1N8,&
          & lsmpi_allreduce_D2,&
          & lsmpi_allreduce_D3,lsmpi_allreduce_D4,&
          & lsmpi_allreduce_int4V,lsmpi_allreduce_int4V_wrapper8, &
          & lsmpi_allreduce_int8V,lsmpi_allreduce_int8V_wrapper8, &
          & lsmpi_allreduce_D1N8_parts, lsmpi_allreduce_D1N4_parts
  END INTERFACE lsmpi_allreduce

  interface lsmpi_reduce_min
     module procedure lsmpi_reduce_realk_min,lsmpi_reduce_i8_min
  end interface lsmpi_reduce_min
  interface lsmpi_reduce_max
     module procedure lsmpi_reduce_realk_max,lsmpi_reduce_i8_max
  end interface lsmpi_reduce_max

public :: lsmpi_reduction,lsmpi_int_reduction,&
     & lsmpi_sho_reduction,lsmpi_local_reduction,lsmpi_allreduce,&
     & lsmpi_reduce_min,lsmpi_reduce_max,lsmpi_reduce_realk_min,&
     & lsmpi_reduce_realk_max,lsmpi_max_realk_reduction

private

contains

    subroutine lsmpi_reduction_integer4_wrapper8(buffer,n,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=8) :: n
    integer(kind=4) :: buffer(:)
#ifdef VAR_MPI
    integer(kind=ls_mpik) :: ierr,mynum,nMPI,DATATYPE
    integer(kind=8) :: i,k
    real(realk) :: null 
    IERR=0
    DATATYPE=MPI_INTEGER4
    k=SPLIT_MPI_MSG
    call get_rank_for_comm(comm,mynum)
    do i=1,n,k
       nMPI=k
       !if((n-i)<k)nMPI=mod(n,k)
       if(((n-i)<k).and.(mod(n-i+1,k)/=0))nMPI=mod(n,k)
       IF(mynum.EQ.master) THEN
          CALL MPI_REDUCE(MPI_IN_PLACE,BUFFER(i:i+nMPI-1),nMPI,DATATYPE,MPI_SUM,&
               & master,comm,IERR)
       ELSE
          CALL MPI_REDUCE(BUFFER(i:i+nMPI-1),NULL,nMPI,DATATYPE,MPI_SUM,&
               &master,comm,IERR)
       ENDIF
       IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)       
    enddo
#endif
    end subroutine lsmpi_reduction_integer4_wrapper8
  
    subroutine lsmpi_reduction_integer4(buffer,n,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik) :: master
    integer(kind=4) :: n
    integer(kind=4) :: buffer(:)
#ifdef VAR_MPI
    integer(kind=8) :: n1
    n1 = n
    call lsmpi_reduction_integer4_wrapper8(buffer,n1,master,comm)
#endif
  end subroutine lsmpi_reduction_integer4

  subroutine lsmpi_reduction_integer8_wrapper8(buffer,n,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=8) :: n
    integer(kind=8) :: buffer(:)
#ifdef VAR_MPI
    integer(kind=ls_mpik) :: ierr,mynum,nMPI,DATATYPE
    integer(kind=8) :: i,k
    real(realk) :: null 
    IERR=0
    DATATYPE=MPI_INTEGER8
    k=SPLIT_MPI_MSG
    call get_rank_for_comm(comm,mynum)
    do i=1,n,k
       nMPI=k
       !if((n-i)<k)nMPI=mod(n,k)
       if(((n-i)<k).and.(mod(n-i+1,k)/=0))nMPI=mod(n,k)
       IF(mynum.EQ.master) THEN
          CALL MPI_REDUCE(MPI_IN_PLACE,BUFFER(i:i+nMPI-1),nMPI,DATATYPE,MPI_SUM,&
               & master,comm,IERR)
       ELSE
          CALL MPI_REDUCE(BUFFER(i:i+nMPI-1),NULL,nMPI,DATATYPE,MPI_SUM,&
               &master,comm,IERR)
       ENDIF
       IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)       
    enddo
#endif
    end subroutine lsmpi_reduction_integer8_wrapper8

    subroutine lsmpi_reduction_integer8(buffer,n,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=4) :: n
    integer(kind=8) :: buffer(:)
#ifdef VAR_MPI
    integer(kind=8) :: n1
    n1 = n
    call lsmpi_reduction_integer8_wrapper8(buffer,n1,master,comm)
#endif
  end subroutine lsmpi_reduction_integer8

  subroutine lsmpi_reduction_integer4M4(buffer,n1,n2,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=4) :: n1,n2
    integer(kind=4),target :: buffer(n1,n2)
#ifdef VAR_MPI
    integer(kind=8) :: n
    integer(kind=4), pointer :: buf(:)
    n=n1*n2
#ifdef VAR_PTR_RESHAPE
    buf(1:n) => buffer
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
    call c_f_pointer(c_loc(buffer(1,1)),buf,[n])
#else
    call lsquit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
    call lsmpi_reduction_integer4_wrapper8(buf,n,master,comm)
    nullify(buf)
#endif
  end subroutine lsmpi_reduction_integer4M4
  subroutine lsmpi_reduction_integer4M8(buffer,n1,n2,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=8) :: n1,n2
    integer(kind=4),target :: buffer(n1,n2)
#ifdef VAR_MPI
    integer(kind=8) :: n
    integer(kind=4), pointer :: buf(:)
    n=n1*n2
#ifdef VAR_PTR_RESHAPE
    buf(1:n) => buffer
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
    call c_f_pointer(c_loc(buffer(1,1)),buf,[n])
#else
    call lsquit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
    call lsmpi_reduction_integer4_wrapper8(buf,n,master,comm)
    nullify(buf)
#endif
  end subroutine lsmpi_reduction_integer4M8
  subroutine lsmpi_reduction_integer8M4(buffer,n1,n2,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=4) :: n1,n2
    integer(kind=8),target :: buffer(n1,n2)
#ifdef VAR_MPI
    integer(kind=8) :: n
    integer(kind=4) :: n4
    integer(kind=8), pointer :: buf(:)
    n=n1*n2
#ifdef VAR_PTR_RESHAPE
    buf(1:n) => buffer
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
    call c_f_pointer(c_loc(buffer(1,1)),buf,[n])
#else
    call lsquit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
    call lsmpi_reduction_integer8_wrapper8(buf,n,master,comm)
    nullify(buf)
#endif
  end subroutine lsmpi_reduction_integer8M4
  subroutine lsmpi_reduction_integer8M8(buffer,n1,n2,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=8) :: n1,n2
    integer(kind=8),target :: buffer(n1,n2)
#ifdef VAR_MPI
    integer(kind=8) :: n
    integer(kind=8), pointer :: buf(:)
    n=n1*n2
#ifdef VAR_PTR_RESHAPE
    buf(1:n) => buffer
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
    call c_f_pointer(c_loc(buffer(1,1)),buf,[n])
#else
    call lsquit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
    call lsmpi_reduction_integer8_wrapper8(buf,n,master,comm)
    nullify(buf)
#endif
  end subroutine lsmpi_reduction_integer8M8

  subroutine lsmpi_reduction_realk_single(buffer,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik),intent(in) :: master
    real(realk) :: buffer
#ifdef VAR_MPI
    integer(kind=ls_mpik) :: ierr,datatype,n
    real(realk) :: null
    integer(kind=ls_mpik) :: mynum,cnt
      IERR=0
    call get_rank_for_comm(comm,mynum)    
    datatype=MPI_DOUBLE_PRECISION  
    n=1
    IF(mynum.EQ.master) THEN
      CALL MPI_REDUCE(MPI_IN_PLACE,BUFFER,n,datatype,MPI_SUM,&
           &master,comm,IERR)
      IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    ELSE
      CALL MPI_REDUCE(BUFFER,NULL,n,datatype,MPI_SUM,&
           &master,comm,IERR)
      IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    ENDIF
#endif
  end subroutine lsmpi_reduction_realk_single


  subroutine lsmpi_reduction_realk_wrapper8(buffer,n,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=8),intent(in) :: n
    real(realk)                :: buffer(n)
#ifdef VAR_MPI
    integer(kind=8)    :: i,k
    integer(kind=ls_mpik) :: ierr,mynum,nMPI,DATATYPE
    real(realk) :: null
    IERR=0
    DATATYPE = MPI_DOUBLE_PRECISION
    call get_rank_for_comm(comm,mynum)
    k=SPLIT_MPI_MSG
    do i=1,n,k
       nMPI=k
       if(((n-i)<k).and.(mod(n-i+1,k)/=0))nMPI=mod(n,k)
!       call lsmpi_reduction_realk(buffer(i:i+nMPI-1),nMPI,master,comm)
       IF(mynum.EQ.master) THEN
          CALL MPI_REDUCE(MPI_IN_PLACE,BUFFER(i:i+nMPI-1),nMPI,MPI_DOUBLE_PRECISION,MPI_SUM,&
               &master,comm,IERR)
       ELSE
          CALL MPI_REDUCE(BUFFER(i:i+nMPI-1),NULL,nMPI,MPI_DOUBLE_PRECISION,MPI_SUM,&
               &master,comm,IERR)
       ENDIF
       IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    enddo
#endif
  end subroutine lsmpi_reduction_realk_wrapper8

  subroutine lsmpi_reduction_realk(buffer,n,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=4) :: n
    real(realk) :: buffer(:)
#ifdef VAR_MPI
    integer(kind=8)    :: n1
    n1 = n
    call lsmpi_reduction_realk_wrapper8(buffer,n1,master,comm)
#endif
  end subroutine lsmpi_reduction_realk

  subroutine lsmpi_reduction_realkM4(buffer,n1,n2,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=4) ::n1,n2
    real(realk),target :: buffer(n1,n2)
#ifdef VAR_MPI
    integer(kind=8) :: n
    real(realk),pointer :: buf(:)
    n=n1*n2
#ifdef VAR_PTR_RESHAPE
    buf(1:n) => buffer
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
    call c_f_pointer(c_loc(buffer(1,1)),buf,[n])
#else
    call lsquit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
    call lsmpi_reduction_realk_wrapper8(buf,n,master,comm)
    nullify(buf)
#endif
  end subroutine lsmpi_reduction_realkM4
  subroutine lsmpi_reduction_realkM8(buffer,n1,n2,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=8) ::n1,n2
    real(realk),target :: buffer(n1,n2)
#ifdef VAR_MPI
    integer(kind=8) :: n
    real(realk),pointer :: buf(:)
    n=n1*n2
#ifdef VAR_PTR_RESHAPE
    buf(1:n) => buffer
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
    call c_f_pointer(c_loc(buffer(1,1)),buf,[n])
#else
    call lsquit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
    call lsmpi_reduction_realk_wrapper8(buf,n,master,comm)
    nullify(buf)
#endif
  end subroutine lsmpi_reduction_realkM8

  subroutine lsmpi_reduction_realkT4(buffer,n1,n2,n3,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=4) ::n1,n2,n3
    real(realk),target :: buffer(n1,n2,n3)
#ifdef VAR_MPI
    integer(kind=8) :: n
    real(realk),pointer :: buf(:)
    n=n1*n2*n3
#ifdef VAR_PTR_RESHAPE
    buf(1:n) => buffer
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
    call c_f_pointer(c_loc(buffer(1,1,1)),buf,[n])
#else
    call lsquit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
    call lsmpi_reduction_realk_wrapper8(buf,n,master,comm)
    nullify(buf)
#endif
  end subroutine lsmpi_reduction_realkT4
  subroutine lsmpi_reduction_realkT8(buffer,n1,n2,n3,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=8) ::n1,n2,n3
    real(realk),target :: buffer(n1,n2,n3)
#ifdef VAR_MPI
    integer(kind=8) :: n
    real(realk),pointer :: buf(:)
    n=n1*n2*n3
#ifdef VAR_PTR_RESHAPE
    buf(1:n) => buffer
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
    call c_f_pointer(c_loc(buffer(1,1,1)),buf,[n])
#else
    call lsquit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
    call lsmpi_reduction_realk_wrapper8(buf,n,master,comm)
    nullify(buf)
#endif
  end subroutine lsmpi_reduction_realkT8

  subroutine lsmpi_reduction_realk4D4(buffer,n1,n2,n3,n4,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=4) ::n1,n2,n3,n4
    real(realk),target :: buffer(n1,n2,n3,n4)
#ifdef VAR_MPI
    integer(kind=8) :: n
    real(realk),pointer :: buf(:)
    n=n1*n2*n3*n4
#ifdef VAR_PTR_RESHAPE
    buf(1:n) => buffer
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
    call c_f_pointer(c_loc(buffer(1,1,1,1)),buf,[n])
#else
    call lsquit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
    call lsmpi_reduction_realk_wrapper8(buf,n,master,comm)
    nullify(buf)
#endif
  end subroutine lsmpi_reduction_realk4D4
  subroutine lsmpi_reduction_realk4D8(buffer,n1,n2,n3,n4,master,comm)
    implicit none
    integer(kind=ls_mpik),intent(in) :: comm   ! communicator
    integer(kind=ls_mpik),intent(in) :: master
    integer(kind=8) ::n1,n2,n3,n4
    real(realk),target :: buffer(n1,n2,n3,n4)
#ifdef VAR_MPI
    integer(kind=8) :: n
    real(realk),pointer :: buf(:)
    n=n1*n2*n3*n4
#ifdef VAR_PTR_RESHAPE
    buf(1:n) => buffer
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
    call c_f_pointer(c_loc(buffer(1,1,1,1)),buf,[n])
#else
    call lsquit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
    call lsmpi_reduction_realk_wrapper8(buf,n,master,comm)
    nullify(buf)
#endif
  end subroutine lsmpi_reduction_realk4D8

  subroutine lsmpi_reduce_realk_min(buffer,dest,comm)
    implicit none
    real(realk), intent(inout):: buffer
    integer(kind=ls_mpik),intent(in) :: comm,dest
    integer(kind=ls_mpik) :: one_el, IERR
    real(realk) :: sendbuffer
    IERR = 0
    one_el = int(1,kind=ls_mpik)
#ifdef VAR_MPI

    sendbuffer = buffer
    CALL MPI_REDUCE(sendbuffer,BUFFER,one_el,MPI_DOUBLE_PRECISION,MPI_MIN,&
           & dest,comm, IERR)
#endif
  end subroutine lsmpi_reduce_realk_min
  subroutine lsmpi_reduce_i8_min(buffer,dest,comm)
    implicit none
    integer(kind=8), intent(inout):: buffer
    integer(kind=ls_mpik),intent(in) :: comm,dest
    integer(kind=ls_mpik) :: one_el, IERR
    integer(kind=8) :: sendbuffer
    IERR = 0
    one_el = int(1,kind=ls_mpik)
#ifdef VAR_MPI

    sendbuffer = buffer
    CALL MPI_REDUCE(sendbuffer,BUFFER,one_el,MPI_INTEGER8,MPI_MIN,&
           & dest,comm, IERR)
#endif
  end subroutine lsmpi_reduce_i8_min
  subroutine lsmpi_reduce_realk_max(buffer,dest,comm)
    implicit none
    real(realk), intent(inout):: buffer
    integer(kind=ls_mpik),intent(in) :: comm,dest
    integer(kind=ls_mpik) :: one_el, IERR
    real(realk) :: sendbuffer
    IERR = 0
    one_el = int(1,kind=ls_mpik)
#ifdef VAR_MPI

    sendbuffer = buffer
    CALL MPI_REDUCE(sendbuffer,BUFFER,one_el,MPI_DOUBLE_PRECISION,MPI_MAX,&
           & dest,comm, IERR)
#endif
  end subroutine lsmpi_reduce_realk_max
  subroutine lsmpi_reduce_i8_max(buffer,dest,comm)
    implicit none
    integer(kind=8), intent(inout):: buffer
    integer(kind=ls_mpik),intent(in) :: comm,dest
    integer(kind=ls_mpik) :: one_el, IERR
    integer(kind=8) :: sendbuffer
    IERR = 0
    one_el = int(1,kind=ls_mpik)
#ifdef VAR_MPI

    sendbuffer = buffer
    CALL MPI_REDUCE(sendbuffer,BUFFER,one_el,MPI_INTEGER8,MPI_MAX,&
           & dest,comm, IERR)
#endif
  end subroutine lsmpi_reduce_i8_max

  ! MPI all reduce within local group (infpar%lg_comm communicator)
  subroutine lsmpi_allreduce_int8V_wrapper8(rbuffer,n1,comm)
    implicit none
    integer(kind=8)                  :: n1
    integer(kind=8)                  :: rbuffer(n1)
    integer(kind=ls_mpik),intent(in) :: comm
#ifdef VAR_MPI
    integer(kind=8) :: k,i
    integer(kind=ls_mpik) :: ierr,nelms,nMPI
    IERR=0
    k=SPLIT_MPI_MSG
    do i=1,n1,k
       nMPI=k
       if(((n1-i)<k).and.(mod(n1-i+1,k)/=0))nMPI=mod(n1,k)
       CALL MPI_ALLREDUCE(MPI_IN_PLACE,RBUFFER(i:i+nMPI-1),nMPI,&
            & MPI_INTEGER8,MPI_SUM,comm, IERR)
       IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    enddo
#endif
  end subroutine lsmpi_allreduce_int8V_wrapper8
  subroutine lsmpi_allreduce_int8V(rbuffer,n1,comm)
    implicit none
    integer(kind=4)                  :: n1
    integer(kind=8)                  :: rbuffer(n1)
    integer(kind=ls_mpik),intent(in) :: comm
#ifdef VAR_MPI
    integer(kind=8)                  :: n
    n = n1
    call lsmpi_allreduce_int8V_wrapper8(rbuffer,n,comm)
#endif
  end subroutine lsmpi_allreduce_int8V
  subroutine lsmpi_allreduce_int4V_wrapper8(rbuffer,n1,comm)
    implicit none
    integer(kind=8)                  :: n1
    integer(kind=4)                  :: rbuffer(n1)
    integer(kind=ls_mpik),intent(in) :: comm
#ifdef VAR_MPI
    integer(kind=8) :: k,i
    integer(kind=ls_mpik) :: ierr,nMPI
    IERR=0
    k=SPLIT_MPI_MSG
    do i=1,n1,k
       nMPI=k
       if(((n1-i)<k).and.(mod(n1-i+1,k)/=0))nMPI=mod(n1,k)
       CALL MPI_ALLREDUCE(MPI_IN_PLACE,RBUFFER(i:i+nMPI-1),nMPI,&
            & MPI_INTEGER4,MPI_SUM,comm,IERR)
       IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    enddo
#endif
  end subroutine lsmpi_allreduce_int4V_wrapper8
  subroutine lsmpi_allreduce_int4V(rbuffer,n1,comm)
    implicit none
    integer(kind=4)                  :: n1
    integer(kind=4)                  :: rbuffer(n1)
    integer(kind=ls_mpik),intent(in) :: comm
#ifdef VAR_MPI
    integer(kind=8) :: n
    n=n1
    call lsmpi_allreduce_int4V_wrapper8(rbuffer,n,comm)
#endif
  end subroutine lsmpi_allreduce_int4V

  ! MPI all reduce within local group (infpar%lg_comm communicator)
  subroutine lsmpi_allreduce_D(rbuffer,comm)
    implicit none
    real(realk)                      :: sbuffer,rbuffer
    integer(kind=ls_mpik),intent(in) :: comm
#ifdef VAR_MPI
    integer(kind=ls_mpik) :: ierr,nel
    IERR=0
    nel=1
    sbuffer=rbuffer
    CALL MPI_ALLREDUCE(SBUFFER,RBUFFER,nel,MPI_DOUBLE_PRECISION&
    &,MPI_SUM,comm,IERR)
    IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
#endif
  end subroutine lsmpi_allreduce_D

  subroutine lsmpi_allreduce_D1N4(rbuffer,n1,comm)
    implicit none
    integer(kind=4)                  :: n1
    real(realk)                      :: rbuffer(n1)
    integer(kind=ls_mpik),intent(in) :: comm
#ifdef VAR_MPI
    integer(ls_mpik) :: ierr,nel
    IERR=0
    nel=n1
    CALL MPI_ALLREDUCE(MPI_IN_PLACE,RBUFFER,nel,MPI_DOUBLE_PRECISION,&
         &MPI_SUM,comm,IERR)
    IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
#endif
  end subroutine lsmpi_allreduce_D1N4

  subroutine lsmpi_allreduce_D1N8_parts(rbuffer,nelms,comm,split)
    implicit none
    integer(kind=8),intent(in)       :: nelms
    real(realk)                      :: rbuffer(nelms)
    integer(kind=ls_mpik),intent(in) :: comm
    integer,intent(in) :: split
#ifdef VAR_MPI
    integer(kind=8) :: n,i
    integer(kind=8) :: n1,n2
    n2 = int(split,kind=8)
    do i=1,nelms,split
      n=split
      n1 = nelms-i+1
      if(((nelms-i)<split).and.(mod(n1,n2)/=0))n=mod(nelms,split)
      call lsmpi_allreduce_D1N8(rbuffer(i:i+n-1),n,comm)
    enddo
#endif
  end subroutine lsmpi_allreduce_D1N8_parts

  subroutine lsmpi_allreduce_D1N4_parts(rbuffer,nelms,comm,split)
    implicit none
    integer(kind=4),intent(in)       :: nelms
    real(realk)                      :: rbuffer(nelms)
    integer(kind=ls_mpik),intent(in) :: comm
    integer,intent(in)               :: split
#ifdef VAR_MPI
    integer(kind=8) :: n,i
    integer(kind=8) :: n1,n2
    n2 = int(split,kind=8)
    do i=1,nelms,split
      n=split
      n1 = nelms-i+1
      if(((nelms-i)<split).and.(mod(n1,n2)/=0))n=mod(nelms,split)
      call lsmpi_allreduce_D1N8(rbuffer(i:i+n-1),n,comm)
    enddo
#endif
  end subroutine lsmpi_allreduce_D1N4_parts

  subroutine lsmpi_allreduce_D1N8(rbuffer,n,comm)
    implicit none
    integer(kind=8)                  :: n
    real(realk)                      :: rbuffer(n)
    integer(kind=ls_mpik),intent(in) :: comm
#ifdef VAR_MPI
    integer(ls_mpik) :: ierr,nel
    integer(kind=8)  :: i,k
    integer(kind=4)  :: n4
    if(ls_mpik==4)then
      k=SPLIT_MPI_MSG
      do i=1,n,k
        n4=k
        !if((n-i)<k)n4=mod(n,k)
        if(((n-i)<k).and.(mod(n-i+1,k)/=0))n4=mod(n,k)
        call lsmpi_allreduce_D1N4(rbuffer(i:i+n4-1),n4,comm)
      enddo
    else
      IERR=0
      nel=n
      CALL MPI_ALLREDUCE(MPI_IN_PLACE,RBUFFER,nel,MPI_DOUBLE_PRECISION,&
           &MPI_SUM,comm,IERR)
      IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    endif
#endif
  end subroutine lsmpi_allreduce_D1N8

  subroutine lsmpi_allreduce_D2(rbuffer,n1,n2,comm)
    implicit none
    integer                          :: n1,n2
    real(realk), dimension(n1,n2)    :: rbuffer
    integer(kind=ls_mpik),intent(in) :: comm
    integer(kind=8) :: n
#ifdef VAR_MPI
    n=n1*n2
    call lsmpi_allreduce_D1N8(rbuffer,n,comm)
#endif
  end subroutine lsmpi_allreduce_D2

  subroutine lsmpi_allreduce_D3(rbuffer,n1,n2,n3,comm)
    implicit none
    integer                          :: n1,n2,n3
    real(realk), dimension(n1,n2,n3) :: rbuffer
    integer(kind=ls_mpik),intent(in) :: comm
    integer(kind=8) :: n
#ifdef VAR_MPI
    n=(i8*n1)*n2*n3
    call lsmpi_allreduce_D1N8(rbuffer,n,comm)
#endif
  end subroutine lsmpi_allreduce_D3

  subroutine lsmpi_allreduce_D4(rbuffer,n1,n2,n3,n4,comm)
    implicit none
    integer                             :: n1,n2,n3,n4
    real(realk), dimension(n1,n2,n3,n4) :: rbuffer
    integer(kind=ls_mpik),intent(in)    :: comm
    integer(kind=8) :: n
#ifdef VAR_MPI
    n=(i8*n1)*n2*n3*n4
    call lsmpi_allreduce_D1N8(rbuffer,n,comm)
#endif
  end subroutine lsmpi_allreduce_D4

  subroutine lsmpi_local_reduction_int(buffer,master)
    implicit none
    integer(kind=ls_mpik) :: master
    integer :: buffer
#ifdef VAR_MPI
    integer(kind=ls_mpik) :: ierr,n1
    real(realk) :: null
    IERR=0
    n1=1
    IF(infpar%lg_mynum.EQ.master) THEN
      CALL MPI_REDUCE(MPI_IN_PLACE,BUFFER,n1,MPI_INTEGER,MPI_SUM,&
           &master,infpar%lg_comm,IERR)
      IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    ELSE
      CALL MPI_REDUCE(BUFFER,NULL,n1,MPI_INTEGER,MPI_SUM,&
           &master,infpar%lg_comm,IERR)
      IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    ENDIF
#endif
  end subroutine lsmpi_local_reduction_int

  subroutine lsmpi_local_reduction_intV(buffer,n1,master)
    implicit none
    integer(kind=ls_mpik) :: master
    integer :: n1
    integer :: buffer(:)
#ifdef VAR_MPI
    integer(kind=ls_mpik) :: ierr,nel
    real(realk) :: null
    IERR=0
    nel=n1
    IF(infpar%lg_mynum.EQ.master) THEN
      CALL MPI_REDUCE(MPI_IN_PLACE,BUFFER,nel,MPI_INTEGER,MPI_SUM,&
           &master,infpar%lg_comm,IERR)
      IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    ELSE
      CALL MPI_REDUCE(BUFFER,NULL,nel,MPI_INTEGER,MPI_SUM,&
           &master,infpar%lg_comm,IERR)
      IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    ENDIF
#endif
  end subroutine lsmpi_local_reduction_intV

  ! MPI reduction within local group (infpar%lg_comm communicator)
  subroutine lsmpi_local_reduction_realk(buffer,master)
    implicit none
    integer(kind=ls_mpik) :: master
    real(realk) :: buffer
#ifdef VAR_MPI
    integer(kind=ls_mpik) :: ierr,nel
    real(realk) :: null
    IERR=0
    nel=1
    IF(infpar%lg_mynum.EQ.master) THEN
      CALL MPI_REDUCE(MPI_IN_PLACE,BUFFER,nel,MPI_DOUBLE_PRECISION,MPI_SUM,&
           &master,infpar%lg_comm,IERR)
      IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    ELSE
      CALL MPI_REDUCE(BUFFER,NULL,nel,MPI_DOUBLE_PRECISION,MPI_SUM,&
           &master,infpar%lg_comm,IERR)
      IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    ENDIF
#endif
  end subroutine lsmpi_local_reduction_realk

  subroutine lsmpi_local_reduction_realkVN8_parts(rbuffer,nelms,master,split)
    implicit none
    integer(kind=8),intent(in) :: nelms
    real(realk) :: rbuffer(nelms)
    integer(kind=ls_mpik) :: master
    integer,intent(in) :: split
#ifdef VAR_MPI
    integer(kind=8) :: n,i,n1,n2
    n2 = split
    do i=1,nelms,split
      n=split
      n1 = nelms-i+1
      if(((nelms-i)<split).and.&
        &(mod(n1,n2)/=0))n=mod(nelms,split)
      call lsmpi_local_reduction_realkVN8(rbuffer(i:i+n-1),n,master)
    enddo
#endif
  end subroutine lsmpi_local_reduction_realkVN8_parts

  subroutine lsmpi_local_reduction_realkVN4_parts(rbuffer,nelms,master,split)
    implicit none
    integer(kind=4),intent(in) :: nelms
    real(realk) :: rbuffer(nelms)
    integer(kind=ls_mpik) :: master
    integer,intent(in) :: split
#ifdef VAR_MPI
    integer(kind=8) :: n,i,n1,n2
    n2 = split
    do i=1,nelms,split
      n=split
      n1 = nelms-i+1
      if(((nelms-i)<split).and.&
        &(mod(n1,n2)/=0))n=mod(nelms,split)
      call lsmpi_local_reduction_realkVN8(rbuffer(i:i+n-1),n,master)
    enddo
#endif
  end subroutine lsmpi_local_reduction_realkVN4_parts
  ! MPI reduction within local group (infpar%lg_comm communicator)
  subroutine lsmpi_local_reduction_realkVN8(buffer,n,master)
    implicit none
    integer(kind=ls_mpik) :: master
    integer(kind=8) :: n
    real(realk) :: buffer(n)
#ifdef VAR_MPI
    integer(kind=ls_mpik) :: ierr,nel
    integer(kind=8)  :: i,k
    integer(kind=4)  :: n4
    real(realk) :: null
    if(ls_mpik==4)then
      k=SPLIT_MPI_MSG
      do i=1,n,k
        n4=k
        !if((n-i)<k)n4=mod(n,k)
        if(((n-i)<k).and.(mod(n-i+1,k)/=0))n4=mod(n,k)
        call lsmpi_local_reduction_realkVN4(buffer(i:i+n4-1),n4,master)
      enddo
    else
      IERR=0
      nel=n
      IF(infpar%lg_mynum.EQ.master) THEN
        CALL MPI_REDUCE(MPI_IN_PLACE,BUFFER,nel,MPI_DOUBLE_PRECISION,MPI_SUM,&
             &master,infpar%lg_comm,IERR)
        IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
      ELSE
        CALL MPI_REDUCE(BUFFER,NULL,nel,MPI_DOUBLE_PRECISION,MPI_SUM,&
             &master,infpar%lg_comm,IERR)
        IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
      ENDIF
    endif
#endif
  end subroutine lsmpi_local_reduction_realkVN8

  subroutine lsmpi_local_reduction_realkVN4(buffer,n1,master)
    implicit none
    integer(kind=ls_mpik) :: master
    integer(kind=4) :: n1
    real(realk) :: buffer(n1)
#ifdef VAR_MPI
    integer(kind=ls_mpik) :: ierr,nel
    real(realk) :: null
    IERR=0
    nel=n1
    IF(infpar%lg_mynum.EQ.master) THEN
      CALL MPI_REDUCE(MPI_IN_PLACE,BUFFER,nel,MPI_DOUBLE_PRECISION,MPI_SUM,&
           &master,infpar%lg_comm,IERR)
      IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    ELSE
      CALL MPI_REDUCE(BUFFER,NULL,nel,MPI_DOUBLE_PRECISION,MPI_SUM,&
           &master,infpar%lg_comm,IERR)
      IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    ENDIF
#endif
  end subroutine lsmpi_local_reduction_realkVN4

  ! MPI reduction within local group (infpar%lg_comm communicator)
  subroutine lsmpi_local_reduction_realkM(buffer,n1,n2,master)
    implicit none
    integer(kind=ls_mpik) :: master
    integer               :: n1,n2
    real(realk),target :: buffer(n1,n2)
#ifdef VAR_MPI
    real(realk),pointer :: buf(:)
    integer(kind=8) :: n
    n=(i8*n1)*n2
#ifdef VAR_PTR_RESHAPE
    buf(1:n) => buffer
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
    call c_f_pointer(c_loc(buffer(1,1)),buf,[n])
#else
    call lsquit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
    call lsmpi_local_reduction_realkVN8(buf,n,master)
    nullify(buf)
#endif
  end subroutine lsmpi_local_reduction_realkM

  ! MPI reduction within local group (infpar%lg_comm communicator)
    subroutine lsmpi_local_reduction_realkT(buffer,n1,n2,n3,master)
    implicit none
    integer(kind=ls_mpik) :: master
    integer :: n1,n2,n3
    real(realk),target :: buffer(n1,n2,n3)
#ifdef VAR_MPI
    real(realk),pointer :: buf(:)
    integer(kind=8) :: n
    n=(i8*n1)*n2*n3
#ifdef VAR_PTR_RESHAPE
    buf(1:n) => buffer
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
    call c_f_pointer(c_loc(buffer(1,1,1)),buf,[n])
#else
    call lsquit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
    call lsmpi_local_reduction_realkVN8(buf,n,master)
    nullify(buf)
#endif
  end subroutine lsmpi_local_reduction_realkT

  ! MPI reduction within local group (infpar%lg_comm communicator)
    subroutine lsmpi_local_reduction_realkQ(buffer,n1,n2,n3,n4,master)
    implicit none
    integer(kind=ls_mpik) :: master
    integer :: n1,n2,n3,n4
    real(realk),target :: buffer(n1,n2,n3,n4)
#ifdef VAR_MPI
    real(realk),pointer :: buf(:)
    integer(kind=8) :: n
    n=((i8*n1)*n2)*n3*n4
#ifdef VAR_PTR_RESHAPE
    buf(1:n) => buffer
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
    call c_f_pointer(c_loc(buffer(1,1,1,1)),buf,[n])
#else
    call lsquit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
    call lsmpi_local_reduction_realkVN8(buf,n,master)
    nullify(buf)
#endif
  end subroutine lsmpi_local_reduction_realkQ

  subroutine lsmpi_int4_reduction(buffer,n1,master,comm)
    implicit none
    integer(kind=ls_mpik) :: master,comm
    integer(kind=8) :: n1
    integer(kind=8) :: i,k
    integer(kind=ls_mpik) :: n4
    integer(kind=4) :: buffer(:)
#ifdef VAR_MPI
    integer(kind=4),pointer :: buffer2(:)
    integer(kind=ls_mpik) :: mynum
    integer(kind=ls_mpik) :: cnt,ierr
      IERR=0

    k=SPLIT_MPI_MSG

    call mem_alloc(buffer2,n1)
    call get_rank_for_comm(comm,mynum)

    IF(mynum.EQ.master)THEN
      buffer2=0
    ENDIF    
    cnt = n1
    if(ls_mpik==4)then
      do i=1,n1,k
        n4=k
        if(((n1-i)<k).and.(mod(n1-i+1,k)/=0))n4=mod(n1,k)
        CALL MPI_REDUCE(BUFFER(i:i+n4-1),BUFFER2(i:i+n4-1),n4,MPI_INTEGER4,MPI_SUM,&
           &master,COMM,IERR)
        IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
      enddo
    else
      CALL MPI_REDUCE(BUFFER,BUFFER2,cnt,MPI_INTEGER4,MPI_SUM,&
          &master,COMM,IERR)
    endif

    IF(mynum.EQ.master)THEN
       DO I=1,n1
          buffer(I)=buffer2(I)
       ENDDO
    ENDIF    
    call mem_dealloc(buffer2)
#endif
  end subroutine lsmpi_int4_reduction

  subroutine lsmpi_int8_reduction(buffer,n1,master,comm)
    implicit none
    integer(kind=ls_mpik) :: master,comm
    integer(kind=8) :: n1
    integer(kind=8) :: i,k
    integer(kind=ls_mpik) :: n4
    integer(kind=8) :: buffer(:)
#ifdef VAR_MPI
    integer(kind=8),pointer :: buffer2(:)
    integer(kind=ls_mpik) :: mynum
    integer(kind=ls_mpik) :: cnt,ierr
      IERR=0

    k=SPLIT_MPI_MSG

    call mem_alloc(buffer2,n1)
    call get_rank_for_comm(comm,mynum)

    IF(mynum.EQ.master)THEN
      buffer2=0
    ENDIF    
    cnt = n1
    if(ls_mpik==4)then
      do i=1,n1,k
        n4=k
        if(((n1-i)<k).and.(mod(n1-i+1,k)/=0))n4=mod(n1,k)
        CALL MPI_REDUCE(BUFFER(i:i+n4-1),BUFFER2(i:i+n4-1),n4,MPI_INTEGER8,MPI_SUM,&
           &master,COMM,IERR)
        IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
      enddo
    else
      CALL MPI_REDUCE(BUFFER,BUFFER2,cnt,MPI_INTEGER8,MPI_SUM,&
           &master,COMM,IERR)
      IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    endif

    IF(mynum.EQ.master)THEN
       DO I=1,n1
          buffer(I)=buffer2(I)
       ENDDO
    ENDIF    
    call mem_dealloc(buffer2)
#endif
  end subroutine lsmpi_int8_reduction

  subroutine lsmpi_shoV_reduction(buffer,n1,master,comm)
    implicit none
    integer(kind=ls_mpik):: master,comm
    integer(kind=4)     :: n1
    integer(kind=short) :: buffer(*)
#ifdef VAR_MPI
    integer(kind=8)     :: n
    n=n1
    call lsmpi_shoV_reduction_wrapper8(buffer,n,master,comm)
#endif
  end subroutine lsmpi_shoV_reduction

  subroutine lsmpi_shoV_reduction_wrapper8(buffer,n,master,comm)
    implicit none
    integer(kind=ls_mpik):: master,comm
    integer(kind=8)     :: n
    integer(kind=short) :: buffer(*)
#ifdef VAR_MPI
    integer(kind=4),pointer :: buffer2(:),buffer1(:)
    integer(kind=8)     :: i,k
    integer(kind=ls_mpik) :: mynum,nMPI,ierr
    IERR=0
    k=SPLIT_MPI_MSG
    call get_rank_for_comm(comm,mynum)
    call mem_alloc(buffer1,n)
    call mem_alloc(buffer2,n)
    DO I=1,n
       buffer1(I)=buffer(I)
    ENDDO
    IF(mynum.EQ.master)THEN
       DO I=1,n
          buffer2(I)=shortzero
       ENDDO
    ENDIF  
    do i=1,n,k
       nMPI=k
       if(((n-i)<k).and.(mod(n-i+1,k)/=0))nMPI=mod(n,k)
       CALL MPI_REDUCE(BUFFER1(i:i+nMPI-1),BUFFER2(i:i+nMPI-1),nMPI,&
            & MPI_INTEGER4,MPI_MAX,master,COMM,IERR)
       IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    enddo
    IF(mynum.EQ.master)THEN
       DO I=1,n
          buffer(I)=INT(buffer2(I),kind=short)
       ENDDO
    ENDIF    
    call mem_dealloc(buffer1)
    call mem_dealloc(buffer2)
#endif
  end subroutine lsmpi_shoV_reduction_wrapper8

  subroutine lsmpi_max_int4_reduction(buffer,master,comm)
    implicit none
    integer(kind=ls_mpik) :: master,comm
    integer(kind=4) :: buffer
#ifdef VAR_MPI
    integer(kind=4) :: buffer2
    integer(kind=ls_mpik) :: ierr,datatype,cnt,mynum
    IERR=0
    call get_rank_for_comm(comm,mynum)
    buffer2=0
    DATATYPE = MPI_INTEGER4
    cnt = 1
    CALL MPI_REDUCE(BUFFER,BUFFER2,cnt,MPI_INTEGER,MPI_MAX,&
         &master,COMM,IERR)
    IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    IF(mynum.EQ.master)buffer = buffer2
#endif
  end subroutine lsmpi_max_int4_reduction

  subroutine lsmpi_max_int8_reduction(buffer,master,comm)
    implicit none
    integer(kind=ls_mpik) :: master,comm
    integer(kind=8) :: buffer
#ifdef VAR_MPI
    integer(kind=8) :: buffer2
    integer(kind=ls_mpik) :: ierr,datatype,cnt,mynum
    IERR=0
    call get_rank_for_comm(comm,mynum)
    buffer2=0
    DATATYPE = MPI_INTEGER8
    cnt = 1
    CALL MPI_REDUCE(BUFFER,BUFFER2,cnt,MPI_INTEGER,MPI_MAX,&
         &master,COMM,IERR)
    IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    IF(mynum.EQ.master)buffer = buffer2
#endif
  end subroutine lsmpi_max_int8_reduction

  subroutine lsmpi_add_real_local_reduction(buffer,master)
    implicit none
    integer(kind=ls_mpik) :: master
    real(realk) :: buffer
#ifdef VAR_MPI
    real(realk) :: buffer2
    integer(kind=ls_mpik) :: ierr,datatype,cnt
    IERR=0
    buffer2=0.0E0_realk
    cnt=1
    DATATYPE = MPI_DOUBLE_PRECISION
    CALL MPI_REDUCE(BUFFER,BUFFER2,cnt,DATATYPE,MPI_SUM,&
         &master,infpar%lg_comm,IERR)
    IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    IF(infpar%mynum.EQ.infpar%master)buffer = buffer2
#endif
  end subroutine lsmpi_add_real_local_reduction

  subroutine lsmpi_max_realk_reduction(buffer,master,comm)
    implicit none
    integer(kind=ls_mpik) :: master,comm
    real(realk) :: buffer
#ifdef VAR_MPI
    real(realk) :: buffer2
    integer(kind=ls_mpik) :: ierr,datatype,cnt,mynum!,myop
    IERR=0
    call get_rank_for_comm(comm,mynum)
    buffer2=0.0E0_realk
    DATATYPE = MPI_INTEGER
    cnt = 1
    CALL MPI_REDUCE(BUFFER,BUFFER2,cnt,MPI_DOUBLE_PRECISION,MPI_MAX,&
         &master,COMM,IERR)
    IF (IERR.GT. 0) CALL LSMPI_MYFAIL(IERR)
    IF(mynum.EQ.master)buffer = buffer2
#endif
  end subroutine lsmpi_max_realk_reduction

end module lsmpi_ReductionMod


