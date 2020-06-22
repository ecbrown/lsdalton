!> @file
!> Contains scalapack matrix module.
!> 
!> All functions are derived from their dense counterparts (mat_dense.f90) 
!> and adapted to the scalapack matrix format. The module requires scalapack.

module matrix_operations_scalapack

  use memory_handling,only: mem_alloc,mem_dealloc,&
       & mem_allocated_mem_type_matrix, mem_realsize,&
       & mem_deallocated_mem_type_matrix
  use matrix_module,only: matrix
  use LSmatrix_type,only: lsmatrix
  use precision
  use lsparameters  
  use files
#ifdef VAR_MPI
  use infpar_module
  use lsmpi_type
  use lsmpi_typeParam
  use lsmpi_SendRecv
  use lsmpi_Bcast
  use lsmpi_ReductionMod
  use lsmpi_param,only: MPI_COMM_LSDALTON
  use lsmpi_module
#endif

!  use module_scalapack_aux, if mpi is on 32bits, then blacs is most probably
!  too
  integer(kind=ls_mpik) :: scalapack_nodtot
  integer(kind=ls_mpik) :: scalapack_mynum
  integer(kind=ls_mpik) :: scalapack_comm
  logical :: scalapack_mpi_set
  logical :: scalapack_member
  Type Grid
     integer(kind=ls_mpik) :: ictxt !Blacs context
     integer(kind=ls_mpik) :: Masterictxt !Blacs system context
     integer(kind=ls_mpik) :: nprow !nprocess row = Number of process rows in the current process grid
     integer(kind=ls_mpik) :: npcol !nprocess col = Number of process columns in the current process grid
     integer(kind=ls_mpik) :: myrow !Row coordinate of the calling process in the process grid.
     integer(kind=ls_mpik) :: mycol !Column coordinate of the calling process in the process grid.
     integer(kind=ls_mpik) :: nprocs !number of MPI processors
     integer(kind=ls_mpik) :: mynum  !rank or process ID
     integer(kind=ls_mpik) :: comm  !grid MPI communicator
  end type Grid
  integer,parameter  :: Job_gridinit = 1
  integer,parameter  :: Job_init = 2
  integer,parameter  :: Job_free = 3
  integer,parameter  :: Job_from_full = 4
  integer,parameter  :: Job_to_full = 5
  integer,parameter  :: Job_assign = 6
  integer,parameter  :: Job_trans = 7
  integer,parameter  :: Job_trace = 8
  integer,parameter  :: Job_set = 9
  integer,parameter  :: Job_dotproduct = 10
  integer,parameter  :: Job_scal = 11
  integer,parameter  :: Job_daxpy = 12
  integer,parameter  :: Job_mul = 13
  integer,parameter  :: Job_max = 14
  integer,parameter  :: Job_maxdiag = 15
  integer,parameter  :: Job_outdia_sqnrm2 = 16 
  integer,parameter  :: Job_extract_diag = 17
  integer,parameter  :: Job_ao_precond = 18
  integer,parameter  :: Job_add_identity = 19
  integer,parameter  :: Job_scal_diag = 20
  integer,parameter  :: Job_zerohalf = 21
  integer,parameter  :: Job_get_column = 22
  integer,parameter  :: Job_set_column = 23
  integer,parameter  :: Job_write_unit = 24
  integer,parameter  :: Job_read_unit = 25
  integer,parameter  :: Job_gpopen = 26
  integer,parameter  :: Job_gpclose = 27
  integer,parameter  :: Job_gprewind = 28
  integer,parameter  :: Job_eig = 29
  integer,parameter  :: Job_gridexit = 30
  integer,parameter  :: Job_absmax = 31
  integer,parameter  :: Job_diag_f = 32
  integer,parameter  :: Job_rand = 33
  integer,parameter  :: Job_retrieve_block = 34
  integer,parameter  :: Job_density_from_orbs = 35
  integer,parameter  :: Job_dsyev = 36
  integer,parameter  :: Job_dpotrf = 37
  integer,parameter  :: Job_dpotrs = 38
  integer,parameter  :: Job_test_to_full = 39
  integer,parameter  :: Job_add_block = 40
  integer,parameter  :: Job_print_global = 41
  integer,parameter  :: Job_dsyevx = 42
  integer,parameter  :: Job_setlowertriangular_zero=43
  integer,parameter  :: Job_scal_dia=44
  integer,parameter  :: Job_dmul = 45
  integer,parameter  :: Job_hmul = 46
  integer,parameter  :: Job_dger = 47
  integer,parameter  :: Job_create_block = 48
  integer,parameter  :: Job_hdiv = 49
  integer,parameter  :: Job_min = 50
  integer,parameter  :: Job_scal_dia_vec = 51
  integer,parameter  :: Job_to_full3D = 52
  integer,parameter  :: Job_add_to_diag = 53
  integer,parameter  :: Job_read_from_disk = 54
  integer,parameter  :: Job_write_to_disk = 55
  integer,parameter  :: Job_inv = 56
  integer,parameter  :: Job_swaprow = 57
  integer,parameter  :: Job_dgemm = 58
  integer,parameter  :: Job_section = 59
  integer,parameter  :: Job_dgesvd = 60
  integer,parameter  :: Job_insert_section = 61
  integer,parameter  :: Job_sparsity = 62
  integer,parameter  :: Job_vecmul = 63
  integer,parameter  :: Job_orbshesslin = 64
  integer,parameter  :: Job_chol = 65
  Type(Grid) :: SLGrid
  Type(Matrix) :: darray(500)
  integer  :: BLOCK_SIZE
  integer, parameter :: BLOCK_CYCLIC_2D = 1, DLEN_ = 9, DTYPE_ = 1
  integer, parameter :: CTXT_ = 2, M_ = 3, N_ = 4, MB_ = 5, NB_ = 6
  integer, parameter :: RSRC_ = 7, CSRC_ = 8, LLD_ = 9
!
  integer :: gridinfo_nBlocks,gridinfo_nBlockssqrt
  integer,pointer :: gridinfo_blocks(:,:) !7,nBlocks the 7:globalrowstart,globalcolstart,localrowstart,localcolstart,owner,ownerrow,ownercol
  integer :: gridinfo_mynblocks
  integer,pointer :: gridinfo_myblocks(:) 

  private

  public :: DARRAY_NULLIFY,DARRAY_FREEALL,FREE_IN_DARRAY,PDM_SYNC,PDM_MATRIXSYNC,&
       & mat_scalapack_init,mat_scalapack_random,mat_scalapack_free,&
       & mat_scalapack_set_from_full,mat_scalapack_to_full,mat_scalapack_to_full3D,&
       & mat_scalapack_add_block,mat_scalapack_retrieve_block,scalapack_transform_aux,&
       & mat_scalapack_setlowertriangular_zero,&
       & scalapack_setlowertriangular_zero_aux,mat_scalapack_scal_dia,mat_scalapack_scal_dia_vec,&
       & mat_scalapack_scal,mat_scalapack_copy,mat_scalapack_assign,mat_scalapack_trans,&
       & mat_scalapack_daxpy, mat_scalapack_print_local,mat_scalapack_print_global,&
       & mat_scalapack_add,mat_scalapack_mul,mat_scalapack_dger,mat_scalapack_hmul,&
       & mat_scalapack_hdiv,mat_scalapack_dmul,mat_scalapack_density_from_orbs,&
       & mat_scalapack_abs_max_elm,mat_scalapack_max_elm,mat_scalapack_min_elm,&
       & mat_scalapack_max_diag_elm,mat_scalapack_extract_diagonal,mat_scalapack_add_identity,&
       & mat_scalapack_zero,mat_scalapack_diag_f,mat_scalapack_diag_f_aux,mat_scalapack_dsyev,&
       & mat_scalapack_dsyev_aux,mat_scalapack_dsyevx,mat_scalapack_dpotrf,mat_scalapack_dpotrs,&
       & mat_scalapack_ao_precond,mat_scalapack_inv,Job_inv,&
       & mat_scalapack_tr,mat_scalapack_trAB,mat_scalapack_dotproduct,mat_scalapack_sqnorm2, &
       & mat_scalapack_outdia_sqnorm2,SLGrid,scalapack_nodtot,scalapack_mynum,scalapack_comm,&
       & scalapack_mpi_set,scalapack_member,Grid,Job_gridinit, Job_init, Job_free, Job_from_full, &
       & Job_to_full, Job_assign, Job_trans, Job_trace, Job_set, Job_dotproduct, Job_scal, &
       & Job_daxpy, Job_mul, Job_max, Job_maxdiag, Job_outdia_sqnrm2, Job_extract_diag, &
       & Job_ao_precond, Job_add_identity, Job_scal_diag, Job_zerohalf, Job_get_column, &
       & Job_set_column, Job_write_unit, Job_read_unit, Job_gpopen, Job_gpclose, Job_gprewind, &
       & Job_eig, Job_gridexit, Job_absmax, Job_diag_f, Job_rand, Job_retrieve_block, &
       & Job_density_from_orbs, Job_dsyev, Job_dpotrf, Job_dpotrs, Job_test_to_full, &
       & Job_add_block, Job_print_global, Job_dsyevx, Job_setlowertriangular_zero, Job_scal_dia, &
       & Job_dmul, Job_hmul, Job_dger, Job_create_block, Job_hdiv, Job_min, Job_scal_dia_vec, &
       & Job_to_full3D,BLOCK_SIZE, ALLOC_IN_DARRAY,&
       & DLEN_, mat_scalapack_create_block, GRIDINFO_FREE, GRIDINFO_SETUP,&
       & PDM_DSCINIT, mat_scalapack_dsyevx_aux, mat_scalapack_dpotrf_aux,&
       & mat_scalapack_dpotrs_aux, mat_scalapack_ao_precond_aux, scalapack_scal_dia_aux,&
       & scalapack_scal_dia_vec_aux, Job_add_to_diag, Job_read_from_disk,&
       & Job_write_to_disk, mat_scalapack_write_single_mat_to_disk,&
       & mat_scalapack_read_single_mat_from_disk,mat_scalapack_add_to_diagonal,&
       & mat_scalapack_read_single_mat_from_disk_aux, &
       & mat_scalapack_write_single_mat_to_disk_aux, mat_scalapack_inv_aux, &
       & mat_scalapack_add_block_owner,mat_scalapack_add_block_notowner,&
       & scalapack_nlocal_blocks, scalapack_local_blocks, Job_swaprow, &
       & mat_scalapack_swaprow, Job_dgemm, mat_scalapack_dgemm, Job_section,&
       & mat_scalapack_section,Job_dgesvd,mat_scalapack_dgesvd, Job_insert_section,&
       & mat_scalapack_insert_section, mat_scalapack_dgesvd_aux, Job_sparsity,&
       & mat_scalapack_report_sparsity,mat_scalapack_vecmul,Job_vecmul,scalapack_vecmul,&
       & mat_scalapack_orbspread_hesslin, scalapack_orbspread_hesslin, &
       & Job_orbshesslin, mat_scalapack_chol, mat_scalapack_chol_aux, Job_chol

#ifdef VAR_SCALAPACK
  public :: fillVisual,indxl2g,pdladiag,PDM_SYNC2,PLUGIN_ADD,PLUGIN_ADD2,&
       & PLUGIN_EXTRACT,PLUGIN_MAX,PLUGIN_SQ2,STA_BuildAllBufferFromFull,&
       & STA_BuildBufferFromAlocal,STA_BuildFullFromAllBuffer,STA_BuildBufferFromFull,&
       & STA_null,STA_BuildAlocalFromBuffer
#endif

  contains
    SUBROUTINE DARRAY_NULLIFY
      IMPLICIT NONE
      INTEGER :: I
#ifdef VAR_SCALAPACK  
      DO I=1, UBOUND(darray,1)
         NULLIFY(darray(I)%p, darray(I)%addr_on_grid)
      ENDDO
#endif
    END SUBROUTINE DARRAY_NULLIFY

    SUBROUTINE DARRAY_FREEALL
      IMPLICIT NONE
      INTEGER :: I
#ifdef VAR_SCALAPACK  
      DO I=1, UBOUND(darray,1)
         IF (ASSOCIATED(darray(I)%p)) &
              & DEALLOCATE(darray(I)%p, darray(I)%addr_on_grid)
      ENDDO
#endif      
    END SUBROUTINE DARRAY_FREEALL

    INTEGER FUNCTION ALLOC_IN_DARRAY(A)
      IMPLICIT NONE
      Type(Matrix), target :: A
      INTEGER I, NUMROC
#ifdef VAR_SCALAPACK  
      EXTERNAL NUMROC
      ALLOC_IN_DARRAY = 0
      
      !NUMROC computes the NUMber of Rows Or Columns of a distributed
      !matrix owned by the process indicated by SLGrid%myrow/SLGrid%mycol.
      !infpar%master possesses the first row or column of the distributed matrix
      A%localnrow=NUMROC(A%nrow,BLOCK_SIZE,SLGrid%myrow,infpar%master,SLGrid%nprow)
      A%localncol=NUMROC(A%ncol,BLOCK_SIZE,SLGrid%mycol,infpar%master,SLGrid%npcol)

      IF(SLGrid%mynum.eq.infpar%master) THEN
         ALLOCATE(A%addr_on_grid(0:SLGrid%nprow-1,&
              &0:SLGrid%npcol-1))
      ELSE
         ALLOCATE(A%addr_on_grid(&
              & SLGrid%myrow:SLGrid%myrow,&
              & SLGrid%mycol:SLGrid%mycol))
      ENDIF
      A%addr_on_grid = 0             
      IF (A%localnrow*A%localncol.gt. 0)THEN
         ALLOCATE(A%p(A%localnrow,A%localncol))
      else
         ALLOCATE(A%p(1,1))
      endif
      DO I=1, UBOUND(darray,1)
         IF (.NOT.ASSOCIATED(darray(I)%p)) THEN
            EXIT
         ENDIF
      ENDDO
      A%addr_on_grid(SLGrid%myrow,SLGrid%mycol)=I
      darray(I) = A
      ALLOC_IN_DARRAY = I
#else
      ALLOC_IN_DARRAY = 0
#endif

     END FUNCTION ALLOC_IN_DARRAY
     
     SUBROUTINE FREE_IN_DARRAY(A)
       IMPLICIT NONE
       Type(Matrix), target :: A
       INTEGER I, NUMROC
#ifdef VAR_SCALAPACK  
       I=A%addr_on_grid(SLGrid%myrow,SLGrid%mycol)
       DEALLOCATE(A%p)
       DEALLOCATE(A%addr_on_grid)
       NULLIFY(A%p,darray(I)%p,&
            &A%addr_on_grid,darray(I)%addr_on_grid)
#endif       
     END SUBROUTINE FREE_IN_DARRAY     

#ifdef VAR_SCALAPACK  
      SUBROUTINE PDLADIAG( N, A, IA, JA, DESCA, FUNC, FDATA )
!     .. Scalar Arguments ..                                                                   
      INTEGER            IA, JA, N
!     ..                                                                                       
!     .. Array Arguments ..                                                                    
      INTEGER            DESCA( * )
      DOUBLE PRECISION   A( * )
      DOUBLE PRECISION   FDATA( * )
!     ..                                                                                       
!                                                                                              
!  Purpose                                                                                     
!  =======                                                                                     
!                                                                                              
!  PDLADIAG returns diagonal of an N-by-N distributed matrix sub( A )                          
!  denoting A( IA:IA+N-1, JA:JA+N-1 ). The result is left on every                             
!  process of the grid.                                                                        
!                                                                                              
!  Arguments                                                                                   
!  =========                                                                                   
!                                                                                              
!  N       (global input) INTEGER                                                              
!          The number of rows and columns to be operated on i.e the                            
!          order of the distributed submatrix sub( A ).  N >= 0.                               
!                                                                                              
!  A       (local input) DOUBLE PRECISION pointer into the local memory                        
!          to an array of dimension ( LLD_A, LOCc(JA+N-1) ). This array                        
!          contains the local pieces of the distributed matrix the trace                       
!          is to be computed.                                                                  
!                                                                                              
!  IA      (global input) INTEGER                                                              
!          The row index in the global array A indicating the first                            
!          row of sub( A ).                                                                    
!                                                                                              
!  JA      (global input) INTEGER                                                              
!          The column index in the global array A indicating the                               
!          first column of sub( A ).                                                           
!                                                                                              
!  DESCA   (global and local input) INTEGER array of dimension DLEN_.                          
!          The array descriptor for the distributed matrix A.                                  
!                                                                                              
!  DIAG    output dimension (N)                                                                
!                                                                                              
!  ====================================================================                        
!                                                                                              
!     .. Parameters ..                                                                         
      DOUBLE PRECISION   ZERO
      PARAMETER          ( ZERO = 0.0E+0_realk )
!     ..                                                                                       
!     .. Local Scalars ..                                                                      
      INTEGER            ICURCOL, ICURROW, II, IOFFA, J, JB, JJ, JN,&
     &                   LDA, LL, MYCOL, MYROW, NPCOL, NPROW, ID
      DOUBLE PRECISION   TRACE
!     ..                                                                                       
!     .. External Subroutines ..                                                               
      EXTERNAL           BLACS_GRIDINFO, DGSUM2D, INFOG2L
!     ..                                                                                       
!     .. External Functions ..                                                                 
      INTEGER            ICEIL
      EXTERNAL           ICEIL
!     ..                                                                                       
!     .. Intrinsic Functions ..                                                                
      INTRINSIC          MIN, MOD
!     ..                                                                                       
!     .. Executable Statements ..                                                              
!                                                                                              
!     Get grid parameters                                                                      
!                                                                                              
      CALL BLACS_GRIDINFO( DESCA( CTXT_ ), NPROW, NPCOL, MYROW, MYCOL )
!                                                                                              
      DIAG = ZERO

      IF( N.EQ. 0 ) THEN
         RETURN
      END IF
!                                                                                              
      CALL INFOG2L( IA, JA, DESCA, NPROW, NPCOL, MYROW, MYCOL, II, JJ,&
     &              ICURROW, ICURCOL )
!                                                                                              
      JN = MIN( ICEIL( JA, DESCA( NB_ ) ) * DESCA( NB_ ), JA+N-1 )
      JB = JN-JA+1
      LDA = DESCA( LLD_ )
      IOFFA = II + ( JJ - 1 ) * LDA
!                                                                                              
!     Handle first diagonal block separately                                                   
!                                                                                        
      IF( MYROW.EQ.ICURROW .AND. MYCOL.EQ.ICURCOL ) THEN
         DO 10 LL = IOFFA, IOFFA + (JB-1)*(LDA+1), LDA+1
!            ID=INDXL2G(ICEIL(LL,LDA),DESCA( NB_ ),MYROW, DESCA(RSRC_),NPROW)                  
!            DIAG(ID) = A( LL )                                                                
             CALL FUNC(DESCA,A,LL,FDATA)
   10    CONTINUE
      END IF
      IF( MYROW.EQ.ICURROW )&
     &   IOFFA = IOFFA + JB
      IF( MYCOL.EQ.ICURCOL )&
     &   IOFFA = IOFFA + JB*LDA
      ICURROW = MOD( ICURROW+1, NPROW )
      ICURCOL = MOD( ICURCOL+1, NPCOL )
!                                                                                              
!     Loop over the remaining block of columns                                                 
!                                                                                              
      DO 30 J = JN+1, JA+N-1, DESCA( NB_ )
         JB = MIN( JA+N-J, DESCA( NB_ ) )
!                                                                                              
         IF( MYROW.EQ.ICURROW .AND. MYCOL.EQ.ICURCOL ) THEN
            DO 20 LL = IOFFA, IOFFA + (JB-1)*(LDA+1), LDA+1
!            ID=INDXL2G(ICEIL(LL,LDA),DESCA( NB_ ),MYROW, DESCA(RSRC_),NPROW)                  
!            DIAG(ID) = A( LL )                                                                
            CALL FUNC(DESCA,A,LL,FDATA)
   20       CONTINUE
         END IF
         IF( MYROW.EQ.ICURROW )&
     &      IOFFA = IOFFA + JB
         IF( MYCOL.EQ.ICURCOL )&
     &      IOFFA = IOFFA + JB*LDA
         ICURROW = MOD( ICURROW+1, NPROW )
         ICURCOL = MOD( ICURCOL+1, NPCOL )
   30 CONTINUE
!                                                                                              
!      CALL DGSUM2D( DESCA( CTXT_ ), 'All', 'I', N, 1, DIAG, N, -1,&                           
!     &              MYCOL )                                                                   
!                                                                                              
      END SUBROUTINE

! Plugins for PDLADIAG                                                                      

     SUBROUTINE PLUGIN_EXTRACT(DESCA,A,LL,FDATA)
     IMPLICIT NONE
     INTEGER  :: DESCA(DLEN_), LL
     REAL(8)  :: A(*), FDATA(DESCA(M_))
     INTEGER  :: ID, INDXL2G, ICEIL
     EXTERNAL :: INDXL2G, ICEIL
     ID=INDXL2G(ICEIL(LL,DESCA(LLD_)),DESCA( NB_ ),&
          &        SLGrid%mycol,DESCA(RSRC_),SLGrid%npcol)
     FDATA(ID) = A( LL )
     END SUBROUTINE

     SUBROUTINE PLUGIN_MAX(DESCA,A,LL,FDATA)
     IMPLICIT NONE
     INTEGER  :: DESCA(DLEN_), LL
     REAL(REALK)  :: A(*), FDATA
     FDATA = MAX(FDATA,A(LL))
     END SUBROUTINE

     SUBROUTINE PLUGIN_SQ2(DESCA,A,LL,FDATA)
     IMPLICIT NONE
     INTEGER  :: DESCA(DLEN_), LL
     REAL(REALK)  :: A(*), FDATA
     FDATA = FDATA + A(LL)*A(LL)
     END SUBROUTINE

     SUBROUTINE PLUGIN_ADD(DESCA,A,LL,FDATA)
     IMPLICIT NONE
     INTEGER  :: DESCA(DLEN_), LL
     REAL(REALK)  :: A(*), FDATA
     A(LL) = A(LL) + FDATA
     END SUBROUTINE

    SUBROUTINE PLUGIN_ADD2(DESCA,A,LL,FDATA)
     IMPLICIT NONE
     INTEGER  :: DESCA(DLEN_), LL
     REAL(REALK)  :: A(*), FDATA(DESCA(M_))
     INTEGER  :: ID, INDXL2G, ICEIL
     ID=INDXL2G(ICEIL(LL,DESCA(LLD_)),DESCA( NB_ ),&
          &        SLGrid%mycol,DESCA(RSRC_),SLGrid%npcol)
     A(LL) = A(LL) + FDATA(ID)
     END SUBROUTINE

     SUBROUTINE PLUGIN_SCAL(DESCA,A,LL,FDATA)
     IMPLICIT NONE
     INTEGER  :: DESCA(DLEN_), LL
     REAL(REALK)  :: A(*), FDATA
     A(LL) = A(LL)*FDATA
     END SUBROUTINE
#endif

     SUBROUTINE PDM_SYNC(JOB,A,B,C,matD,matE,matF,matG,matH,matI,matJ,matK,matL,matM)
       IMPLICIT NONE
       INTEGER :: TMP(40), i,j, JOB, IERR
       TYPE(Matrix) :: A
       TYPE(Matrix), optional :: B, C,matD,matE,matF,matG,matH,matI,matJ,matK,matL,matM
#ifdef VAR_SCALAPACK  
      
       TMP(1:40) = 0      
       IF(scalapack_mynum.eq.infpar%master) then !code for master                              
          !Wake up ALL slaves 
          call ls_mpibcast(PDMSLAVE,infpar%master,MPI_COMM_LSDALTON)
          TMP(1)=A%nrow ; TMP(2)=A%ncol
          IF (PRESENT(B)) THEN
             TMP(4)=B%nrow ; TMP(5)=B%ncol
          ENDIF
          IF (PRESENT(C)) THEN
             TMP(7)=C%nrow ; TMP(8)=C%ncol
          ENDIF
          TMP(10)=JOB;
          IF (PRESENT(matD)) THEN
             TMP(12)=matD%nrow ; TMP(13)=matD%ncol
             IF (PRESENT(matE)) THEN
                TMP(15)=matE%nrow ; TMP(16)=matE%ncol
             ENDIF
             IF (PRESENT(matF)) THEN
                TMP(18)=matF%nrow ; TMP(19)=matF%ncol
             ENDIF
             IF (PRESENT(matG)) THEN
                TMP(21)=matG%nrow ; TMP(22)=matG%ncol
             ENDIF
             IF (PRESENT(matH)) THEN
                TMP(24)=matH%nrow ; TMP(25)=matH%ncol
             ENDIF
             IF (PRESENT(matI)) THEN
                TMP(27)=matI%nrow ; TMP(28)=matI%ncol
             ENDIF
             IF (PRESENT(matJ)) THEN
                TMP(30)=matJ%nrow ; TMP(31)=matJ%ncol
             ENDIF
             IF (PRESENT(matK)) THEN
                TMP(33)=matK%nrow ; TMP(34)=matK%ncol
             ENDIF
             IF (PRESENT(matL)) THEN
                TMP(36)=matL%nrow ; TMP(37)=matL%ncol
             ENDIF
             IF (PRESENT(matM)) THEN
                TMP(39)=matM%nrow ; TMP(40)=matM%ncol
             ENDIF
          ENDIF
          
          ! Sends info about Job, and Matrices involved in Job
          ! IGESD2D Takes a general rectangular matrix [here a (10,1)] and sends it to 
          ! the destination process
          ! i is the The process row coordinate of the process to send the message to
          ! j is the The process col coordinate of the process to send the message to
         do i=0,SLGrid%nprow-1
            do j=0,SLGrid%npcol-1
               TMP(3) = A%addr_on_grid(i,j)
               IF (PRESENT(B)) TMP(6) = B%addr_on_grid(i,j)
               IF (PRESENT(C)) TMP(9) = C%addr_on_grid(i,j)
               IF (PRESENT(matD)) THEN
                  TMP(11) = matD%addr_on_grid(i,j)
                  IF (PRESENT(matE))TMP(14) = matE%addr_on_grid(i,j)
                  IF (PRESENT(matF))TMP(17) = matF%addr_on_grid(i,j)
                  IF (PRESENT(matG))TMP(20) = matG%addr_on_grid(i,j)
                  IF (PRESENT(matH))TMP(23) = matH%addr_on_grid(i,j)
                  IF (PRESENT(matI))TMP(26) = matI%addr_on_grid(i,j)
                  IF (PRESENT(matJ))TMP(29) = matJ%addr_on_grid(i,j)
                  IF (PRESENT(matK))TMP(32) = matK%addr_on_grid(i,j)
                  IF (PRESENT(matL))TMP(35) = matL%addr_on_grid(i,j)
                  IF (PRESENT(matM))TMP(38) = matM%addr_on_grid(i,j)
               ENDIF
               if (.not.((i.eq. 0).and.(j.eq. 0))) then
                  CALL IGESD2D(SLGrid%ictxt,40,1,TMP,40,i,j)
               endif
            enddo
         enddo
      else !code for slaves
         !recieves TMP array
         CALL IGERV2D(SLGrid%ictxt,40,1,TMP,40,0,0)
         JOB = TMP(10) !slaves needs to know what to do
         IF (TMP(3).gt. 0) THEN 
            A = darray(TMP(3))
         ELSE
            A%nrow = TMP(1); A%ncol = TMP(2)
         ENDIF
         IF (TMP(6).gt. 0) THEN !B Present
            B = darray(TMP(6))
         ENDIF
         IF (TMP(9).gt. 0) THEN !C Present
            C = darray(TMP(9))
         ENDIF
         IF (TMP(11).gt. 0) THEN !D Present
            matD = darray(TMP(11))
            IF (TMP(14).gt. 0) matE = darray(TMP(14))
            IF (TMP(17).gt. 0) matF = darray(TMP(17))
            IF (TMP(20).gt. 0) matG = darray(TMP(20))
            IF (TMP(23).gt. 0) matH = darray(TMP(23))
            IF (TMP(26).gt. 0) matI = darray(TMP(26))
            IF (TMP(29).gt. 0) matJ = darray(TMP(29))
            IF (TMP(32).gt. 0) matK = darray(TMP(32))
            IF (TMP(35).gt. 0) matL = darray(TMP(35))
            IF (TMP(38).gt. 0) matM = darray(TMP(38))
         ENDIF         
      endif
#endif
    END SUBROUTINE PDM_SYNC

    
    !this is for when the slaves is already awake
     SUBROUTINE PDM_MATRIXSYNC(A,B,C)
       IMPLICIT NONE
       INTEGER :: TMP(10), i,j, IERR
       TYPE(Matrix), optional :: A, B, C
#ifdef VAR_SCALAPACK  
      
       TMP(1:10) = 0      
       IF(scalapack_mynum.eq.infpar%master) then !code for master                              
          IF (PRESENT(A)) THEN
             TMP(1)=A%nrow ; TMP(2)=A%ncol
          ENDIF
          IF (PRESENT(B)) THEN
             TMP(4)=B%nrow ; TMP(5)=B%ncol
          ENDIF
          IF (PRESENT(C)) THEN
             TMP(7)=C%nrow ; TMP(8)=C%ncol
          ENDIF
          ! Sends info about Job, and Matrices involved in Job
          ! IGESD2D Takes a general rectangular matrix [here a (10,1)] and sends it to 
          ! the destination process
          ! i is the The process row coordinate of the process to send the message to
          ! j is the The process col coordinate of the process to send the message to
         do i=0,SLGrid%nprow-1
            do j=0,SLGrid%npcol-1
               IF (PRESENT(A)) TMP(3) = A%addr_on_grid(i,j)
               IF (PRESENT(B)) TMP(6) = B%addr_on_grid(i,j)
               IF (PRESENT(C)) TMP(9) = C%addr_on_grid(i,j)
               if (.not.((i.eq. 0).and.(j.eq. 0))) then
                  CALL IGESD2D(SLGrid%ictxt,10,1,TMP,10,i,j)
               endif
            enddo
         enddo
      else !code for slaves
         !recieves TMP array
         CALL IGERV2D(SLGrid%ictxt,10,1,TMP,10,0,0)
         IF(present(A))THEN
            IF (TMP(3).gt. 0) THEN
               A = darray(TMP(3))
            ELSE
               A%nrow = TMP(1); A%ncol = TMP(2)
            ENDIF
         ENDIF
         IF(present(B))THEN
            IF (TMP(6).gt. 0) THEN
               B = darray(TMP(6))
            ELSE
               B%nrow = TMP(4); B%ncol = TMP(5)
            ENDIF
         ENDIF
         IF(present(C))THEN
            IF (TMP(9).gt. 0) THEN
               C = darray(TMP(9))
            ELSE
               C%nrow = TMP(7); C%ncol = TMP(8)
            ENDIF
         ENDIF
      endif
#endif
    END SUBROUTINE PDM_MATRIXSYNC

    SUBROUTINE PDM_DSCINIT(DESC, A, BSnrow, BSncol)
      IMPLICIT NONE
      INTEGER           :: DESC(9), LLD, INFO, NUMROC
      INTEGER, optional :: BSnrow, BSncol
      INTEGER           :: bnrow, bncol 
      Type(Matrix)      :: A
#ifdef VAR_SCALAPACK  
      EXTERNAL NUMROC
      bnrow = BLOCK_SIZE
      bncol = BLOCK_SIZE
      IF (PRESENT(BSnrow)) bnrow = BSnrow
      IF (PRESENT(BSncol)) bncol = BSncol
      LLD=MAX(1,NUMROC(A%nrow, bnrow, SLGrid%myrow,0,SLGrid%nprow))
      !DESCINIT initializes the descriptor vector DESC
      !WARNING I think the two zeros should be infpar%master
      CALL DESCINIT(DESC,A%nrow,A%ncol,bnrow,bncol,0,0,SLGrid%ictxt,LLD,INFO)
      IF(INFO.NE. 0)THEN
         print*,'ERROR IN DESCINIT   INFO = ',INFO
         call lsquit('ERROR IN DESCINIT',-1)
      ENDIF
#endif
    END SUBROUTINE PDM_DSCINIT

    SUBROUTINE PDM_SCAL(ALPHA,A)
      IMPLICIT NONE
      Type(Matrix) :: A
      REAL(REALK)      :: ALPHA
#ifdef VAR_SCALAPACK  
      
      CALL PDM_SYNC(Job_scal,A)
      CALL DGEBS2D(SLGrid%ictxt,'A','I',1,1,ALPHA,1)
      if (A%localnrow*A%localncol.NE. 0)THEN
         CALL DSCAL(A%localnrow*A%localncol,ALPHA, A%p, 1)
      endif
#endif
    END SUBROUTINE PDM_SCAL

    !assigns B to be equal to A (B=A)
    SUBROUTINE PDM_ASSIGN(B,A)
      IMPLICIT NONE
      TYPE(Matrix), INTENT(INOUT) :: B
      TYPE(Matrix), INTENT(IN)    :: A
      INTEGER      :: DESC_AB(9)
#ifdef VAR_SCALAPACK  
      CALL PDM_SYNC(Job_assign,A,B)
      CALL PDM_DSCINIT(DESC_AB,A)
      ! copy A to B
      ! PDLACPY copies all or part of a distributed matrix A to another
      ! distributed matrix B.
      CALL PDLACPY('All',A%nrow,A%ncol,A%p,1,1,DESC_AB,&
           &B%p,1,1,DESC_AB)
#endif      
    END SUBROUTINE PDM_ASSIGN
    
    SUBROUTINE PDM_TRANS(A,B)
      IMPLICIT NONE
      Type(Matrix) :: A, B
      INTEGER      :: DESC_A(9), DESC_B(9)
#ifdef VAR_SCALAPACK  
      CALL PDM_SYNC(Job_trans,A,B)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL PDM_DSCINIT(DESC_B,B)
      CALL PDTRAN(A%ncol,A%nrow,1.0E0_realk,A%p,1,1,DESC_A,&
           & 0.0E0_realk,B%p,1,1,DESC_B)
#endif
    END SUBROUTINE PDM_TRANS
      
    SUBROUTINE PDM_SET(A, ALPHA, BETA)
      IMPLICIT NONE
      Type(Matrix) :: A
      INTEGER      :: DESC_A(9)
      REAL(REALK)      :: ALPHA, BETA, AB(2)
#ifdef VAR_SCALAPACK  
      CALL PDM_SYNC(Job_set,A)
      CALL PDM_DSCINIT(DESC_A,A)
      AB(1)=ALPHA; AB(2)=BETA
      CALL DGEBS2D(SLGrid%ictxt,'A','I',2,1,AB,2)
      CALL PDLASET('A',A%nrow,A%ncol,ALPHA,BETA,A%p,&
           &       1,1,DESC_A)
#endif
    END SUBROUTINE PDM_SET

    SUBROUTINE PDM_IDENTITY(A)
      IMPLICIT NONE
      Type(Matrix) :: A
      CALL PDM_SET(A,0.0E0_realk,1.0E0_realk)
      
    END SUBROUTINE PDM_IDENTITY

!> \brief See mat_init in mat-operations.f90
  subroutine mat_scalapack_init(A,nrow,ncol)
     implicit none
     TYPE(Matrix) :: A
     integer, intent(in) :: nrow, ncol
     integer :: i,j,k
     integer(kind=long) :: nsizeFULL,nsizeLOCAL
#ifdef VAR_SCALAPACK        
     A%nrow = nrow
     A%ncol = ncol
     K = ALLOC_IN_DARRAY(A)
     !call ls_izero(A%addr_on_grid(0:SLGrid%nprow-1,0:SLGrid%npcol-1),SLGrid%nprow*SLGrid%npcol)
     call ls_izero(A%addr_on_grid,SLGrid%nprow*SLGrid%npcol)
     A%addr_on_grid(0,0) = K
     CALL PDM_SYNC(Job_init,A)
#if 0
     !Receives a message from the process into the general rectangular matrix.
     do i=0,SLGrid%nprow-1
        do j=0,SLGrid%npcol-1
           if (.not.((i.eq. 0).and.(j.eq. 0)))then
              CALL IGERV2D(SLGrid%ictxt,1,1,A%addr_on_grid(i,j),1,i,j)
           endif
        enddo
     enddo
#else
!    CALL lsmpi_reduction(A%addr_on_grid(0:SLGrid%nprow-1,0:SLGrid%npcol-1),SLGrid%nprow,&
!         & SLGrid%npcol,infpar%master,scalapack_comm)
     CALL lsmpi_reduction(A%addr_on_grid,SLGrid%nprow,SLGrid%npcol,infpar%master,scalapack_comm)
#endif
     nsizeFULL = A%nrow*A%ncol*mem_realsize
     nsizeLOCAL= A%localnrow*A%localncol*mem_realsize
     call mem_allocated_mem_type_matrix(nsizeLOCAL,nsizeFULL)
#endif     
   end subroutine mat_scalapack_init

  subroutine mat_scalapack_random(A)
     implicit none
     TYPE(Matrix) :: A
     integer :: i,j
#ifdef VAR_SCALAPACK             
     do i=1,A%localnrow
        do j=1,A%localncol
           A%p(i,j)=scalapack_mynum+1
        enddo
     enddo
     CALL PDM_SYNC(Job_rand,A)
#endif
   end subroutine mat_scalapack_random

!> \brief See mat_free in mat-operations.f90
  subroutine mat_scalapack_free(A)
     implicit none
     TYPE(Matrix) :: A
     integer(kind=long) :: nsizeFULL,nsizeLOCAL
#ifdef VAR_SCALAPACK        
     nsizeFULL = A%nrow*A%ncol*mem_realsize
     nsizeLOCAL= A%localnrow*A%localncol*mem_realsize
     call mem_deallocated_mem_type_matrix(nsizeLOCAL,nsizeFULL)
     CALL PDM_SYNC(Job_free,A)
     CALL FREE_IN_DARRAY(A)
#endif
   end subroutine mat_scalapack_free

!> \brief See mat_set_from_full in mat-operations.f90
   subroutine mat_scalapack_set_from_full(afull,alpha,a)
     implicit none
     TYPE(Matrix)               :: a
     real(realk), INTENT(IN)    :: afull(a%nrow,a%ncol)
     real(realk), intent(in) :: alpha
     INTEGER      :: DESC_AF(9), DESC_A(9), I,nsize,n1,n2,shift
     INTEGER :: J,IP,IQ,P,Q,ip2,iq2,NBJ,NBI,iproc,preproc,nprow,npcol
#ifdef VAR_SCALAPACK        
     integer :: localnrow(0:infpar%nodtot-1),BS
     integer :: localncol(0:infpar%nodtot-1)
     TYPE(matrix),pointer :: localA(:)
     real(realk) :: beta
     IF(infpar%ScalapackForceMemDist)THEN
        n1 = infpar%ScalapackForceMemDistnbast
        IF(A%nrow.EQ.n1.AND.A%ncol.EQ.n1)THEN
           call LsTraceBack('mat_scalapack_set_from_full called with infpar%ScalapackForceMemDist')
!           call lsquit('mat_scalapack_set_from_full called with infpar%ScalapackForceMemDist',-1)
        ENDIF
     ENDIF
     CALL PDM_SYNC(Job_from_full,A)
     ! Set up descriptors                                                      
     CALL PDM_DSCINIT(DESC_AF,A,A%nrow,A%ncol)
     CALL PDM_DSCINIT(DESC_A,A)
     !    DESC_AF(CTXT_) = SLGrid%Masterictxt
     ! Master Part: Distributes a full matrix AFull (on master) to 
     ! SCALAPACK distributed matrix A
     call ls_mpibcast(ALPHA,infpar%master,scalapack_comm)
     beta = 0.0E0_realk
     BS = BLOCK_SIZE
     Call PDGEADD('N',A%nrow,A%ncol,alpha,AFull,1,1,DESC_AF,beta,A%p,1,1,DESC_A)
#endif
   end subroutine mat_scalapack_set_from_full

!> \brief See mat_to_full in mat-operations.f90
  subroutine mat_scalapack_to_full(a,alpha,afull)
     implicit none
    TYPE(Matrix),intent(in) :: a 
    real(realk), intent(in) :: alpha
    real(realk)  :: afull(a%nrow,a%ncol)
    INTEGER      :: DESC_AF(9), DESC_A(9), I,nsize,n1,n2,shift
    INTEGER :: J,IP,IQ,P,Q,ip2,iq2,NBJ,NBI,iproc,preproc,nprow,npcol
#ifdef VAR_SCALAPACK
    real(realk) :: beta
    integer :: localnrow(0:infpar%nodtot-1)
    integer :: localncol(0:infpar%nodtot-1)
    TYPE(matrix),pointer :: localA(:)
    IF(infpar%ScalapackForceMemDist)THEN
       n1 = infpar%ScalapackForceMemDistnbast
       IF(A%nrow.EQ.n1.AND.A%ncol.EQ.n1)THEN
          call LsTraceBack('mat_scalapack_to_full called with infpar%ScalapackForceMemDist')
!          call lsquit('mat_scalapack_to_full called with infpar%ScalapackForceMemDist',-1)
       ENDIF
    ENDIF
    CALL PDM_SYNC(Job_to_full,A)
    CALL PDM_DSCINIT(DESC_AF,A,A%nrow,A%ncol)
    CALL PDM_DSCINIT(DESC_A, A)
    ! Master Part: Collects full matrix AFull (on master) from 
    ! SCALAPACK distributed matrix A
    call ls_mpibcast(ALPHA,infpar%master,scalapack_comm)
    beta = 0.0E0_realk
    Call PDGEADD('N',A%nrow,A%ncol,alpha,A%p,1,1,&
         & DESC_A,beta,AFull,1,1,DESC_AF)
#endif
  end subroutine mat_scalapack_to_full

!> \brief See mat_to_full in mat-operations.f90
  subroutine mat_scalapack_to_full3D(a,alpha,afull,n1,n2,n3,i3)
     implicit none
    integer, INTENT(IN)     :: n1,n2,n3,i3
    TYPE(Matrix),intent(in) :: a 
    real(realk), intent(in) :: alpha
    real(realk)  :: afull(n1,n2,n3)
    !
    INTEGER      :: DESC_AF(9), DESC_A(9), I,nsize
    INTEGER      :: J,n,m,mp1,OFFSET
    real(realk)  :: beta,alpha2
    real(realk),pointer :: Afulltmp(:)
#ifdef VAR_SCALAPACK
    IF(infpar%ScalapackForceMemDist)THEN
       n = infpar%ScalapackForceMemDistnbast
       IF(A%nrow.EQ.n.AND.A%ncol.EQ.n)THEN
          call LsTraceBack('mat_scalapack_to_full3D called with infpar%ScalapackForceMemDist')
!          call lsquit('mat_scalapack_to_full3D called with infpar%ScalapackForceMemDist',-1)
       ENDIF
    ENDIF
    nsize = a%nrow*a%ncol
    IF(n1*n2.NE.nsize)call lsquit('dim mismatch mat_scalapack_to_full3D',-1)
!    integer :: localnrow(0:infpar%nodtot-1)
!    integer :: localncol(0:infpar%nodtot-1)
!    TYPE(matrix),pointer :: localA(:)
    CALL PDM_SYNC(Job_to_full3D,A)
    CALL PDM_DSCINIT(DESC_AF,A,A%nrow,A%ncol)
    CALL PDM_DSCINIT(DESC_A, A)
    ! Master Part: Collects full matrix AFull (on master) from SCALAPACK distributed matrix A
    call mem_alloc(Afulltmp,n1*n2)
    
!    CALL PDGEMR2D(A%nrow,A%ncol,A%p,1,1,DESC_A,&
!         &AFulltmp,1,1,DESC_AF,SLGrid%ictxt)    
    alpha2 = 1.0E0_realk
    beta = 0.0E0_realk
    Call PDGEADD('N',A%nrow,A%ncol,alpha2,A%p,1,1,&
         & DESC_A,beta,AFulltmp,1,1,DESC_AF)
    N = a%nrow    !change diff
    M = MOD(N,7)  !change diff
    IF (M.NE.0) THEN
       do j = 1,a%ncol
          offset = (j-1)*N
          DO I = 1,M
             afull(i,j,i3) = alpha*afulltmp(i+offset)              
          ENDDO
       enddo
       MP1 = M + 1
       IF (N.GE.7)THEN
          do j = 1,a%ncol
             offset = (j-1)*N
             DO I = MP1,N,7
                afull(i,j,i3) = alpha*afulltmp(i+offset)
                afull(i+1,j,i3) = alpha*afulltmp(i+1+offset)
                afull(i+2,j,i3) = alpha*afulltmp(i+2+offset)
                afull(i+3,j,i3) = alpha*afulltmp(i+3+offset)
                afull(i+4,j,i3) = alpha*afulltmp(i+4+offset)
                afull(i+5,j,i3) = alpha*afulltmp(i+5+offset)
                afull(i+6,j,i3) = alpha*afulltmp(i+6+offset)
             END DO
          enddo
       ENDIF
    ELSE
       do j = 1,a%ncol
          offset = (j-1)*N
          DO I = 1,N,7
             afull(i,j,i3) = alpha*afulltmp(i+offset)
             afull(i+1,j,i3) = alpha*afulltmp(i+1+offset)
             afull(i+2,j,i3) = alpha*afulltmp(i+2+offset)
             afull(i+3,j,i3) = alpha*afulltmp(i+3+offset)
             afull(i+4,j,i3) = alpha*afulltmp(i+4+offset)
             afull(i+5,j,i3) = alpha*afulltmp(i+5+offset)
             afull(i+6,j,i3) = alpha*afulltmp(i+6+offset)
          END DO
       ENDDO
    ENDIF
    call mem_dealloc(Afulltmp)
#endif

  end subroutine mat_scalapack_to_full3D

  !> \brief See mat_swap in mat-operations-aux.F90
  subroutine mat_scalapack_swaprow(A,j,i)
    implicit none
    TYPE(Matrix), INTENT(INOUT)    :: A
    integer,intent(in) :: i,j
    !
#ifdef VAR_SCALAPACK
    integer :: IWORK
    INTEGER      :: DESC_A(9),TMP2(2)
    CALL PDM_SYNC(Job_swaprow,A)
    CALL PDM_DSCINIT(DESC_A, A)
    IF(I.LT.J)THEN
       TMP2(1)=I
       TMP2(2)=J
    ELSE
       TMP2(1)=J
       TMP2(2)=I
    ENDIF
    call ls_mpibcast(TMP2,2,infpar%mynum,scalapack_comm)
    Call PDSWAP(A%ncol,A%p,TMP2(1),1,DESC_A,A%nrow,A%p,TMP2(2),1,DESC_A,A%nrow)
#endif
  end subroutine mat_scalapack_swaprow

  subroutine GRIDINFO_SETUP(nbast)
    implicit none
    integer,intent(in) :: nbast
    !
#ifdef VAR_SCALAPACK
    integer :: nRowBlocks,mynum,iBlock
    integer :: local_j,local_i,i,j,prowcoord,pcolcoord

    mynum = scalapack_mynum

    IF(MOD(nbast,BLOCK_SIZE).EQ.0)THEN
       nRowBlocks = (nbast/BLOCK_SIZE)
    ELSE
       nRowBlocks = (nbast/BLOCK_SIZE)+1
    ENDIF
    gridinfo_nBlocks = nRowBlocks*nRowBlocks
    gridinfo_nBlockssqrt = nRowBlocks
!    print*,'nBlocks:',gridinfo_nBlocks,'mynum',scalapack_mynum
    allocate(gridinfo_blocks(7,gridinfo_nBlocks))
    iBlock = 0
!    print*,'nbast',nbast
    do j=1,nbast,BLOCK_SIZE
       pcolcoord = INDXG2P(j,BLOCK_SIZE,0,0,slgrid%npcol)
       do i=1,nbast,BLOCK_SIZE
          prowcoord = INDXG2P(i,BLOCK_SIZE,0,0,slgrid%nprow)
!          print*,'global index',i,j
          local_i = INDXG2L(i,BLOCK_SIZE,0,0,slgrid%nprow)
          local_j = INDXG2L(j,BLOCK_SIZE,0,0,slgrid%nprow)
          iBlock = iBlock+1
!          print*,'iblock',iblock
          gridinfo_blocks(1,iBlock) = i
          gridinfo_blocks(2,iBlock) = j
          gridinfo_blocks(3,iBlock) = local_i
          gridinfo_blocks(4,iBlock) = local_j
          gridinfo_blocks(5,iBlock) = (pcolcoord+1+prowcoord*slgrid%npcol)-1
          gridinfo_blocks(6,iBlock) = prowcoord
          gridinfo_blocks(7,iBlock) = pcolcoord
!          print*,'local index',local_i,local_j,' on grid ',prowcoord,pcolcoord,'mynum=',(pcolcoord+1+prowcoord*slgrid%npcol)-1
       enddo
    enddo
    if(iBlock.NE.gridinfo_nBlocks)call lsquit('error in determining gridinfo in GRIDINFO_SETUP',-1)
    gridinfo_mynblocks = 0
    do iBlock = 1,gridinfo_nBlocks
       if(gridinfo_blocks(5,iBlock).EQ.mynum) gridinfo_mynblocks = gridinfo_mynblocks+1
    enddo
    allocate(gridinfo_myblocks(gridinfo_mynBlocks))
    gridinfo_mynblocks = 0
    do iBlock = 1,gridinfo_nBlocks
       if(gridinfo_blocks(5,iBlock).EQ.mynum)then
          gridinfo_mynblocks = gridinfo_mynblocks+1
          gridinfo_myblocks(gridinfo_mynblocks) = iBlock
       endif
    enddo
!    print*,'mynum',mynum,'gridinfo_mynblocks',gridinfo_mynblocks,'gridinfo_myblocks',gridinfo_myblocks
#endif
  end subroutine GRIDINFO_SETUP

  subroutine GRIDINFO_FREE()
    implicit none
    deallocate(gridinfo_blocks)
    deallocate(gridinfo_myblocks)
  end subroutine GRIDINFO_FREE

  !Add block to matrix 
  subroutine mat_scalapack_add_block(A,Afullblock,fullrow,fullcol,insertrow,insertcol)
    implicit none
    integer, intent(in) :: fullrow,fullcol,insertrow,insertcol
    real(Realk),target :: Afullblock(fullrow,fullcol)
    type(Matrix) :: A  !, intent(inout)
    real(realk) :: alpha,beta
#ifdef VAR_SCALAPACK
    alpha=1.0E0_realk
    beta=1.0E0_realk
    CALL PDM_SYNC(Job_add_block,A)
    call mat_scalapack_add_block1(A,Afullblock,fullrow,fullcol,insertrow,insertcol,alpha,beta)
#endif
  end subroutine mat_scalapack_add_block

  !Cmat = Alpha*Afull + beta*Cmat
  subroutine mat_scalapack_add_block1(A,Afullblock,fullrow,fullcol,insertrow,insertcol,alpha,beta)
    implicit none
    integer, intent(in) :: fullrow,fullcol,insertrow,insertcol
    real(Realk),target :: Afullblock(fullrow,fullcol)
    real(Realk),pointer :: Atmp(:,:)
    real(realk) :: alpha,beta
    type(Matrix) :: A  !, intent(inout)
    INTEGER      :: DESC_A(9), DESC_AF(9)
    INTEGER      :: LLD, INFO, TMP(4),I,J
    integer, external :: NUMROC
#ifdef VAR_SCALAPACK
    CALL PDM_DSCINIT(DESC_A, A)
    TMP(1) = fullrow
    TMP(2) = fullcol
    TMP(3) = insertrow
    TMP(4) = insertcol
    call ls_mpibcast(TMP,4,infpar%master,scalapack_comm)

    LLD =  MAX(1,NUMROC(A%nrow,A%nrow,SLGrid%myrow,0,SLGrid%nprow))
    CALL DESCINIT(DESC_AF,A%nrow,A%ncol,A%nrow,A%ncol,0,0,SLGrid%ictxt,LLD,INFO)
    IF(INFO.NE. 0)THEN
       print*,'ERROR IN DESCINIT   INFO = ',INFO
       call lsquit('ERROR IN DESCINIT',-1)
    ENDIF

    IF(LLD.LT.fullrow)call lsquit('Error in mat_scalapack_add_block',-1)
    call mem_alloc(Atmp,LLD,fullcol)
    !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(I,J) SHARED(fullcol,&
    !$OMP fullrow,Afullblock,Atmp)
    DO J=1,fullcol
       DO I=1,fullrow
          Atmp(I,J) = Afullblock(I,J)
       ENDDO
    ENDDO
    !$OMP END PARALLEL DO
    CALL PDGEADD('N',fullrow,fullcol,alpha,Atmp,1,1,DESC_AF, &
               & beta,A%p,insertrow,insertcol,DESC_A)
    call mem_dealloc(Atmp)
#endif
  end subroutine mat_scalapack_add_block1

  subroutine mat_scalapack_add_block_owner(A,Afullblock,fullrow,fullcol,insertrow,insertcol)
    implicit none
    integer, intent(in) :: fullrow,fullcol,insertrow,insertcol
    real(Realk),target :: Afullblock(fullrow,fullcol)
    type(Matrix) :: A  
    type(Matrix) :: Aslave  
    INTEGER      :: DESC_A(9), DESC_AF(9),IPROC,ISRCPROC,I,J
    INTEGER      :: LLD, INFO, TMP(6),ia1,ia2,ja1,ja2,mm,nn,djob,nbast
    integer, external :: NUMROC
    real(Realk),pointer :: Atmp(:,:)
    integer,parameter :: nout=16
    real(realk) :: work(10000)
#ifdef VAR_SCALAPACK
    IF(infpar%mynum.EQ.infpar%master)THEN
       CALL PDM_SYNC(Job_add_block,A)
       CALL PDM_DSCINIT(DESC_A, A)       
       nbast = A%nrow
    ELSE
       !recieve the dummy PDMSLAVE integer 
       call ls_mpibcast(djob,infpar%master,MPI_COMM_LSDALTON)
       IF(PDMSLAVE.NE.djob)THEN
          call lsquit('MPI sync error in mat_scalapack_add_block_owner',-1)
       ENDIF
       IF(scalapack_member)THEN   
          CALL PDM_SYNC(DJOB,Aslave)
       ELSE
          RETURN
       ENDIF
       CALL PDM_DSCINIT(DESC_A,Aslave)       
       nbast = Aslave%nrow
    ENDIF
    TMP(1) = fullrow
    TMP(2) = fullcol
    TMP(3) = insertrow
    TMP(4) = insertcol
    TMP(5) = SLGrid%myrow
    TMP(6) = SLGrid%mycol

    call ls_mpibcast(TMP,6,infpar%mynum,scalapack_comm)

    LLD =  MAX(1,NUMROC(nbast,nbast,SLGrid%myrow,SLGrid%myrow,SLGrid%nprow))
    CALL DESCINIT(DESC_AF,nbast,nbast,nbast,nbast,&
         & SLGrid%myrow,SLGrid%mycol,SLGrid%ictxt,LLD,INFO)
    IF(INFO.NE. 0)THEN
       print*,'ERROR IN DESCINIT   INFO = ',INFO
       call lsquit('ERROR IN DESCINIT',-1)
    ENDIF

    IF(LLD.LT.fullrow)call lsquit('Error in mat_scalapack_add_block_owner',-1)
    call mem_alloc(Atmp,LLD,fullcol)
    !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(I,J) SHARED(fullcol,&
    !$OMP fullrow,Afullblock,Atmp)
    DO J=1,fullcol
       DO I=1,fullrow
          Atmp(I,J) = Afullblock(I,J)
       ENDDO
    ENDDO
    !$OMP END PARALLEL DO
    IF(infpar%mynum.EQ.infpar%master)THEN
       CALL PDGEADD('N',fullrow,fullcol,1.0_realk,Atmp,1,1,DESC_AF, &
            & 1.0_realk,A%p,insertrow,insertcol,DESC_A)
!       call blacs_barrier(SLGrid%ictxt, 'All')
!       call pdlaprnt(A%nrow,A%ncol,A%p,1,1,desc_A,0,0,'A',nout,work)
    ELSE
       CALL PDGEADD('N',fullrow,fullcol,1.0_realk,Atmp,1,1,DESC_AF, &
            & 1.0_realk,Aslave%p,insertrow,insertcol,DESC_A)
!       call blacs_barrier(SLGrid%ictxt, 'All')
!       call pdlaprnt(Aslave%nrow,Aslave%ncol,Aslave%p,1,1,desc_A,0,0,'A',nout,work)
    ENDIF
    call mem_dealloc(Atmp)
#endif
  end subroutine mat_scalapack_add_block_owner

  subroutine mat_scalapack_add_block_notowner(A,owner)
    implicit none
    type(Matrix) :: A  
    integer(kind=ls_mpik),intent(in) :: owner
    !
    integer :: fullrow,fullcol,insertrow,insertcol
    type(Matrix) :: Aslave  
    real(Realk) :: AF
    INTEGER     :: DESC_A(9), DESC_AF(9),ia1,ia2,ja1,ja2
    INTEGER     :: LLD, INFO, TMP(6),rowID,colID,mm,nn,djob
    INTEGER     :: IPROC,ISRCPROC,I,J,nbast
    integer, external :: NUMROC
    integer,parameter :: nout=16
    real(realk) :: work(10000)
#ifdef VAR_SCALAPACK
    IF(infpar%mynum.EQ.infpar%master)THEN
       CALL PDM_SYNC(Job_add_block,A)
       CALL PDM_DSCINIT(DESC_A, A)       
       nbast = A%nrow
    ELSE
       !recieve the dummy job integer 
       call ls_mpibcast(djob,infpar%master,MPI_COMM_LSDALTON)
       IF(PDMSLAVE.NE.djob)THEN
          call lsquit('MPI sync error in mat_scalapack_add_block_notowner',-1)
       ENDIF
       IF(scalapack_member)THEN   
          CALL PDM_SYNC(DJOB,Aslave)
       ELSE
          RETURN
       ENDIF
       CALL PDM_DSCINIT(DESC_A, Aslave)       
       nbast = Aslave%nrow
    ENDIF
    TMP = 0 
    call ls_mpibcast(TMP,6,owner,scalapack_comm)
    fullrow = TMP(1)
    fullcol = TMP(2)
    insertrow = TMP(3)
    insertcol = TMP(4)
    rowID = TMP(5)
    colID = TMP(6)

    LLD =  MAX(1,NUMROC(nbast,nbast,SLGrid%myrow,rowID,SLGrid%nprow))
    CALL DESCINIT(DESC_AF,nbast,nbast,nbast,nbast,&
         & rowID,colID,SLGrid%ictxt,LLD,INFO)
    IF(INFO.NE. 0)THEN
       print*,'ERROR IN DESCINIT   INFO = ',INFO
       call lsquit('ERROR IN DESCINIT',-1)
    ENDIF

!    IF(LLD.GT.1)call lsquit('Error in mat_scalapack_add_block_notowner',-1)
    IF(infpar%mynum.EQ.infpar%master)THEN
       CALL PDGEADD('N',fullrow,fullcol,1.0_realk,AF,1,1,DESC_AF, &
            & 1.0_realk,A%p,insertrow,insertcol,DESC_A)
!       call blacs_barrier(SLGrid%ictxt, 'All')
!       call pdlaprnt(A%nrow,A%ncol,A%p,1,1,desc_A,0,0,'A',nout,work)
    ELSE
       CALL PDGEADD('N',fullrow,fullcol,1.0_realk,AF,1,1,DESC_AF, &
            & 1.0_realk,Aslave%p,insertrow,insertcol,DESC_A)
!       call blacs_barrier(SLGrid%ictxt, 'All')
!       call pdlaprnt(Aslave%nrow,Aslave%ncol,Aslave%p,1,1,desc_A,0,0,'A',nout,work)
    ENDIF
#endif
  end subroutine mat_scalapack_add_block_notowner

!> \brief See mat_retrieve_block in mat-operations.f90
  subroutine mat_scalapack_retrieve_block(A,Afullblock,fullrow,fullcol,insertrow,insertcol)
    implicit none
    integer, intent(in) :: fullrow,fullcol,insertrow,insertcol
    real(Realk),target :: Afullblock(fullrow,fullcol)
    type(Matrix) :: A  !, intent(inout)
    INTEGER      :: DESC_A(9), DESC_AF(9)
    INTEGER      :: LLD, INFO, TMP(4),i,j
    integer, external :: NUMROC
    real(realk), pointer :: Atmp(:,:)
#ifdef VAR_SCALAPACK
    CALL PDM_SYNC(Job_retrieve_block,A)
    CALL PDM_DSCINIT(DESC_A, A)
    TMP(1) = fullrow
    TMP(2) = fullcol
    TMP(3) = insertrow
    TMP(4) = insertcol
    call ls_mpibcast(TMP,4,infpar%master,scalapack_comm)

    LLD =  MAX(1,NUMROC(fullrow, fullrow, SLGrid%myrow,0,SLGrid%nprow))
    CALL DESCINIT(DESC_AF,fullrow,fullcol,fullrow,fullcol,0,0,SLGrid%ictxt,LLD,INFO)
    IF(INFO.NE. 0)THEN
       print*,'ERROR IN DESCINIT   INFO = ',INFO
       call lsquit('ERROR IN DESCINIT',-1)
    ENDIF

    IF(LLD.LT.fullrow)call lsquit('Error in mat_scalapack_add_block',-1)
    call mem_alloc(Atmp,LLD,fullcol)
!    Atmp = 0.0E0_realk
    CALL PDGEADD('N',fullrow,fullcol,1.0_realk,A%p,insertrow,insertcol,DESC_A, &
               & 0.0_realk,Atmp,1,1,DESC_AF)

    !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(I,J) SHARED(fullcol,&
    !$OMP fullrow,Afullblock,Atmp)
    DO J=1,fullcol
       DO I=1,fullrow
          Afullblock(I,J) = Atmp(I,J)
       ENDDO
    ENDDO
    !$OMP END PARALLEL DO

    call mem_dealloc(Atmp)
#endif
  end subroutine mat_scalapack_retrieve_block

  !> \brief See mat_section in mat-operations.f90
  subroutine mat_scalapack_section(A,from_row,to_row,from_col,to_col,Asec)
    implicit none
    integer, intent(in) :: from_row,to_row,from_col,to_col
    type(Matrix) :: Asec  !dim: fullrow,fullcol
    type(Matrix) :: A  !, intent(inout)
    INTEGER      :: DESC_A(9), DESC_Asec(9)
    INTEGER      :: LLD, INFO, TMP2(2),i,j
    integer, external :: NUMROC
    real(realk), pointer :: Atmp(:,:)
    integer :: fullrow,fullcol
#ifdef VAR_SCALAPACK
    fullrow = to_row - from_row + 1
    fullcol = to_col - from_col + 1
    CALL PDM_SYNC(Job_section,A,Asec)
    CALL PDM_DSCINIT(DESC_A, A)
    CALL PDM_DSCINIT(DESC_Asec, Asec)
    TMP2(1) = from_row
    TMP2(2) = from_col
    call ls_mpibcast(TMP2,2,infpar%master,scalapack_comm)
    CALL PDGEADD('N',fullrow,fullcol,1.0_realk,A%p,from_row,from_col,DESC_A, &
         & 0.0_realk,Asec%p,1,1,DESC_Asec)
#endif
  end subroutine mat_scalapack_section

  !> \brief See mat_insert_section in mat-operations.f90
  subroutine mat_scalapack_insert_section(Asec,from_row,to_row,from_col,to_col,A)
    implicit none
    integer, intent(in) :: from_row,to_row,from_col,to_col
    type(Matrix) :: A  !, intent(inout)
    type(Matrix) :: Asec  !dim: fullrow,fullcol
    INTEGER      :: DESC_A(9), DESC_Asec(9)
    INTEGER      :: LLD, INFO, TMP2(2),i,j
    integer, external :: NUMROC
    real(realk), pointer :: Atmp(:,:)
    integer :: fullrow,fullcol
#ifdef VAR_SCALAPACK
    fullrow = to_row - from_row + 1
    fullcol = to_col - from_col + 1
    CALL PDM_SYNC(Job_insert_section,A,Asec)
    CALL PDM_DSCINIT(DESC_A, A)
    CALL PDM_DSCINIT(DESC_Asec, Asec)
    TMP2(1) = from_row
    TMP2(2) = from_col
    call ls_mpibcast(TMP2,2,infpar%master,scalapack_comm)
    CALL PDGEADD('N',fullrow,fullcol,1.0_realk,Asec%p,1,1,DESC_Asec, &
         & 0.0_realk,A%p,from_row,from_col,DESC_A)
#endif
  end subroutine mat_scalapack_insert_section

  subroutine mat_scalapack_create_block(A,Afull,fullrow,fullcol,insertrow,insertcol)
    implicit none
    integer, intent(in) :: fullrow,fullcol,insertrow,insertcol
    real(Realk),target :: Afull(fullrow,fullcol)
    real(Realk),pointer :: Atmp(:,:)
    type(Matrix) :: A  !, intent(inout)
    INTEGER      :: DESC_A(9), DESC_AF(9)
    INTEGER      :: LLD, INFO, TMP(4)
    integer, external :: NUMROC
    real(realk) :: alpha,beta 
#ifdef VAR_SCALAPACK
    alpha=1.0E0_realk
    beta=0.0E0_realk
    CALL PDM_SYNC(Job_create_block,A)
    call mat_scalapack_add_block1(A,Afull,fullrow,fullcol,insertrow,insertcol,alpha,beta)
#endif
  end subroutine mat_scalapack_create_block

  subroutine scalapack_nLocal_blocks(nLocalBlocks,nMaxRow,nMaxCol,&
       & nbastRHS1,nbastRHS2)
    implicit none
    integer,intent(inout) :: nLocalBlocks,nMaxRow,nMaxCol
    integer,intent(in)    :: nbastRHS1,nbastRHS2
#ifdef VAR_SCALAPACK
    !local variables
    integer :: RowSize,ColSize,imyblock,iBlock
    integer :: iglobalstartrow,iglobalstartcol
    nLocalBlocks = gridinfo_mynblocks
    nMaxRow=0
    nMaxCol=0
    do imyblock=1,gridinfo_mynblocks
       iBlock = gridinfo_myblocks(imyblock)
       iglobalstartrow = gridinfo_blocks(1,iBlock)
       iglobalstartcol = gridinfo_blocks(2,iBlock)
       RowSize = MIN(BLOCK_SIZE,(nbastRHS1-(iglobalstartrow-1)))
       ColSize = MIN(BLOCK_SIZE,(nbastRHS2-(iglobalstartcol-1)))
       nMaxRow = MAX(nMaxRow,RowSize)
       nMaxCol = MAX(nMaxCol,ColSize)
    enddo
#endif
  end subroutine scalapack_nLocal_blocks

  subroutine scalapack_Local_blocks(nLocalBlocks,nMaxRow,nMaxCol,&
       & nbastRHS1,nbastRHS2,ATMP,Rowindex,Colindex,nRow,nCol,A)
    implicit none
    integer,intent(in) :: nLocalBlocks,nMaxRow,nMaxCol
    integer,intent(in) :: nbastRHS1,nbastRHS2
    real(realk),intent(inout) :: ATMP(nMaxRow,nMaxCol,nLocalBlocks)
    integer,intent(inout) :: Rowindex(nLocalBlocks)
    integer,intent(inout) :: Colindex(nLocalBlocks)
    integer,intent(inout) :: nRow(nLocalBlocks)
    integer,intent(inout) :: nCol(nLocalBlocks)
    type(matrix),optional :: A
    !local variables
    integer :: RowSize,ColSize,imyblock,iBlock,djob
    integer :: iglobalstartrow,iglobalstartcol,API,APJ,i,j,APJ2
    type(matrix) :: Aslave
#ifdef VAR_SCALAPACK
    IF(infpar%mynum.EQ.infpar%master)THEN
       CALL PDM_SYNC(Job_add_block,A)
    ELSE
       !recieve the dummy PDMSLAVE integer 
       call ls_mpibcast(djob,infpar%master,MPI_COMM_LSDALTON)
       IF(PDMSLAVE.NE.djob)THEN
          call lsquit('MPI sync error in mat_scalapack_add_block_owner',-1)
       ENDIF
       IF(scalapack_member)THEN   
          CALL PDM_SYNC(DJOB,Aslave)
       ELSE
          RETURN
       ENDIF
    ENDIF

    do imyblock=1,gridinfo_mynblocks
       iBlock = gridinfo_myblocks(imyblock)
       iglobalstartrow = gridinfo_blocks(1,iBlock)
       iglobalstartcol = gridinfo_blocks(2,iBlock)
       API = INDXG2L(iglobalstartrow,BLOCK_SIZE,0,0,slgrid%nprow)  !local index 
       APJ = INDXG2L(iglobalstartcol,BLOCK_SIZE,0,0,slgrid%npcol)  !local index 
       RowSize = MIN(BLOCK_SIZE,(nbastRHS1-(iglobalstartrow-1)))
       ColSize = MIN(BLOCK_SIZE,(nbastRHS2-(iglobalstartcol-1)))
       IF(infpar%mynum.EQ.infpar%master)THEN
          DO J=0,ColSize-1
             APJ2 = APJ+J
             DO I=0,RowSize-1
                ATMP(I+1,J+1,imyblock) = A%p(API+I,APJ2) 
             ENDDO
          ENDDO
       ELSE
          DO J=0,ColSize-1
             APJ2 = APJ+J
             DO I=0,RowSize-1
                ATMP(I+1,J+1,imyblock) = Aslave%p(API+I,APJ2) 
             ENDDO
          ENDDO
       ENDIF
       Rowindex(imyblock) = iglobalstartrow
       Colindex(imyblock) = iglobalstartcol
       nRow(imyblock) = RowSize
       nCol(imyblock) = ColSize
    enddo
#endif
  end subroutine scalapack_Local_blocks

  subroutine scalapack_transform_aux(A,Afullblock,fulldim1,fulldim2,fullrow,fullcol,insertrow,insertcol,&
       & CommunicationNodes,localnrow2,localncol,Abuffer,nbuffer,bufferoffset,debug,bufferproc,nodes,funccall)
    implicit none
    integer, intent(in) :: fullrow,fullcol,insertrow,insertcol,nbuffer,fulldim1,fulldim2,bufferproc,nodes
    real(Realk)  :: Afullblock(fulldim1,fulldim2)
    type(Matrix) :: A  !, intent(inout)
    type(lsMatrix) :: Abuffer(0:nbuffer)  !, intent(inout)
    logical :: CommunicationNodes(0:nodes),debug    
    integer :: localnrow2(0:nodes),bufferoffset(0:nodes)
    integer :: localncol(0:nodes)
    EXTERNAL funccall !NAME OF SUBROUTINE TO CALL    
    !
#ifdef VAR_SCALAPACK
    integer :: localnrow(0:infpar%nodtot-1)
    INTEGER      :: DESC_AF(9), DESC_A(9), I,nsize,n1,n2,shift
    INTEGER :: J,IP,IQ,P,Q,ip2,iq2,NBJ,NBI,iproc,preproc,nprow,npcol
    integer :: ndim1,ndim2,TMP(4),RowSize,ColSize
    integer :: nRowBlocks,nColBlocks,iBlock,local_i,local_j,RowSource,ColSource
    integer :: pcolcoord,prowcoord,mynum,target_ndim,startblock,nBlocksRow,nBlocksCol
    integer :: jBlock,nblocks,II,tmpI,nunique,srow2,srow1,scol2,scol1
    integer,pointer :: blocks(:),blocks2(:),blocks3(:)
    TYPE(matrix),pointer :: localA(:)
    real(realk),pointer :: Bfull(:,:)
    integer :: VI,VJ,L,K,iblocksRow,iBlocksCol,Vndim1,Vndim2,iBlockOffset,jBlockOffset
    logical :: AddBlock(0:infpar%nodtot-1)    
    logical :: AddRowBlock(0:infpar%nodtot-1)    
    logical :: AddRowBlock2(0:infpar%nodtot-1)    
    integer :: Global_I,Global_J,Buffer_I,Buffer_J,startRowSize,startColSize
    integer :: localnrow3(0:infpar%nodtot-1),localncol3(0:infpar%nodtot-1)
!    real(realk),pointer :: VISUAL(:,:)
    !initialization
    CommunicationNodes=.FALSE.
    localnrow3 = 0
    localncol3 = 0
    localnrow = 0
    localncol = 0
    shift=infpar%nodtot/SLGrid%nprow
    Vndim1 = 0
    Vndim2 = 0
    TMP(1) = insertrow
    TMP(2) = insertrow+fullrow-1
    TMP(3) = insertcol
    TMP(4) = insertcol+fullcol-1
    ndim1 = TMP(2)-TMP(1)+1
    ndim2 = TMP(4)-TMP(3)+1
!    if(debug)then
!       if(fulldim1.NE.ndim1.AND.fulldim2.NE.ndim2)call lsquit('error visual1',-1)
!       call mem_alloc(VISUAL,fulldim1,fulldim2)
!    endif

    IF(MOD(TMP(1),BLOCK_SIZE).EQ.0)THEN
       startRowSize = 1
    ELSE
       startRowsize = BLOCK_SIZE-MOD(TMP(1),BLOCK_SIZE)+1
    ENDIF
    IF(MOD(TMP(3),BLOCK_SIZE).EQ.0)THEN
       startColSize = 1
    ELSE
       startColsize = BLOCK_SIZE-MOD(TMP(3),BLOCK_SIZE)+1
    ENDIF
    
    !step 1 determine start block 
    iBlock=0
    do i=1,TMP(1),BLOCK_SIZE
       iBlock = iBlock+1
    enddo
    jBlock=0
    do i=1,TMP(3),BLOCK_SIZE
       jBlock = jBlock+1
    enddo
    !this is the Matrix block that have the element
    !corresponding to the element Afullblock(1,1) 
    !which correspond to Aglobalfull(insertrow,insertcol)
    startblock = iBlock+(jBlock-1)*gridinfo_nBlockssqrt
    iBlockOffset = iBlock-1
    jBlockOffset = jBlock-1
    !step 2 determine number of row blocks and number of collum blocks 
    IF(gridinfo_blocks(1,startblock).EQ.TMP(1))THEN
       !start of block
       IF(MOD(ndim1,BLOCK_SIZE).EQ.0)THEN
          nBlocksRow = ndim1/BLOCK_SIZE
       ELSE
          nBlocksRow = ndim1/BLOCK_SIZE+1
       ENDIF
    ELSE
       nBlocksRow=1
       I = gridinfo_blocks(1,startblock)
       DO 
          IF(I+BLOCK_SIZE.LE.TMP(2))THEN
             !include one more block
             I = I+BLOCK_SIZE
             nBlocksRow = nBlocksRow+1
          ELSE
             EXIT
          ENDIF
       ENDDO
    ENDIF
    IF(gridinfo_blocks(2,startblock).EQ.TMP(3))THEN
       !start of block
       IF(MOD(ndim2,BLOCK_SIZE).EQ.0)THEN
          nBlocksCol = ndim2/BLOCK_SIZE
       ELSE
          nBlocksCol = ndim2/BLOCK_SIZE+1
       ENDIF
    ELSE
       nBlocksCol=1
       I = gridinfo_blocks(2,startblock)
       DO 
          IF(I+BLOCK_SIZE.LE.TMP(4))THEN
             !include one more block
             I = I+BLOCK_SIZE
             nBlocksCol = nBlocksCol+1
          ELSE
             EXIT
          ENDIF
       ENDDO
    ENDIF
!    if(debug)then
!       print*,'nBlocksRow',nBlocksRow
!       print*,'nBlocksCol',nBlocksCol
!    endif
    IF(nBlocksRow.EQ.1.AND.nBlocksCol.EQ.1)THEN
       VI=1
       VJ=1
       iproc = gridinfo_blocks(5,startblock)
       Global_I = insertrow!gridinfo_blocks(1,startblock)
       Global_J = insertcol!gridinfo_blocks(2,startblock)
       RowSize = ndim1
       ColSize = ndim2
       Buffer_I = 1
       Buffer_J = 1
!       print*,'A GI,GJ,BI,BJ',Global_I,Global_J,Buffer_I,Buffer_J,'iproc',iproc
!       if(debug)call fillVisual(VISUAL,Global_I,Global_J,RowSize,ColSize,iproc,fulldim1,fulldim2)
       CALL funccall(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
            & Abuffer,nbuffer,iproc,Global_I,Global_J,Buffer_I,Buffer_J,VI,VJ,localnrow2,bufferoffset,bufferproc,debug)!,VISUAL)
       CommunicationNodes(iproc)=.TRUE.
       localnrow(iproc) = ndim1
       localncol(iproc) = ndim2
    ELSE
!       print*,'FIRST ROW BLOCK '
!       print*,'iBlocksRow',1,'iBlocksCol',1
       AddRowBlock=.TRUE.
       VI=1
       VJ=1
       iproc = gridinfo_blocks(5,startblock)
       Global_I = insertrow!gridinfo_blocks(1,startblock)
       Global_J = insertcol!gridinfo_blocks(2,startblock)
       IF(nBlocksRow.EQ.1)THEN
          RowSize = ndim1-VI+1
       ELSE
          RowSize = startRowSize
       ENDIF
       IF(nBlocksCol.EQ.1)THEN
          ColSize = ndim2-VJ+1
       ELSE
          ColSize = startColSize
       ENDIF

       Buffer_I = 1
       Buffer_J = 1
       !First row and collom Block
!       print*,'B GI,GJ,BI,BJ',Global_I,Global_J,Buffer_I,Buffer_J,iproc
!       if(debug)call fillVisual(VISUAL,Global_I,Global_J,RowSize,ColSize,iproc,fulldim1,fulldim2)
       CALL funccall(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
            & Abuffer,nbuffer,iproc,Global_I,Global_J,Buffer_I,Buffer_J,VI,VJ,&
            & localnrow2,bufferoffset,bufferproc,debug)

       CommunicationNodes(iproc)=.TRUE.
       localnrow(iproc) = RowSize
       localnrow3(iproc) = RowSize
       AddRowBlock(iproc)=.FALSE.
       localncol(iproc) = ColSize

       VI=VI+RowSize
       Global_I = Global_I + RowSize
       IF(nBlocksRow.GT.1)THEN
          RowSize = BLOCK_SIZE
          DO iBlocksRow = 2,nBlocksRow-1
!             print*,'iBlocksRow',iBlocksRow
             iproc = iproc + shift
             IF(iproc.GT.infpar%nodtot-1)iproc = iproc-infpar%nodtot

             Buffer_I = localnrow3(iproc)+1
             Buffer_J = 1

             !full row block and first collom Block
!             if(debug)call fillVisual(VISUAL,Global_I,Global_J,RowSize,ColSize,iproc,fulldim1,fulldim2)
!             print*,'C GI,GJ,BI,BJ',Global_I,Global_J,Buffer_I,Buffer_J,iproc
             CALL funccall(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
                  & Abuffer,nbuffer,iproc,Global_I,Global_J,Buffer_I,Buffer_J,VI,VJ,&
                  & localnrow2,bufferoffset,bufferproc,debug)

             CommunicationNodes(iproc)=.TRUE.
             localnrow(iproc) = localnrow(iproc) + RowSize             
             localnrow3(iproc) = localnrow3(iproc) + RowSize             
             AddRowBlock(iproc)=.FALSE.
             localncol(iproc) = ColSize

             VI=VI+RowSize
             Global_I = Global_I + RowSize
          ENDDO
          iBlocksRow = nBlocksRow
!          print*,'Final iBlocksRow',iBlocksRow
          RowSize = ndim1-VI+1
          iproc = iproc + shift
          IF(iproc.GT.infpar%nodtot-1)iproc = iproc-infpar%nodtot

          Buffer_I = localnrow3(iproc)+1
          Buffer_J = 1

          !last row block and first collom Block
!          if(debug)call fillVisual(VISUAL,Global_I,Global_J,RowSize,ColSize,iproc,fulldim1,fulldim2)
!          print*,'D GI,GJ,BI,BJ',Global_I,Global_J,Buffer_I,Buffer_J,iproc

          CALL funccall(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
               & Abuffer,nbuffer,iproc,Global_I,Global_J,Buffer_I,Buffer_J,VI,VJ,localnrow2,bufferoffset,bufferproc,debug)

          CommunicationNodes(iproc)=.TRUE.
          localnrow3(iproc) = localnrow3(iproc) + RowSize             
          localnrow(iproc) = localnrow(iproc) + RowSize             
          AddRowBlock(iproc)=.FALSE.
          localncol(iproc) = ColSize
       ENDIF
       IF(nBlocksCol.GT.1)THEN          
          VJ=VJ+Colsize
          Global_J = Global_J + Colsize
          ColSize = BLOCK_SIZE
          DO iBlocksCol = 2,nBlocksCol-1
!             print*,'iBlocksCol',iBlocksCol
             localncol3 = localncol
             AddRowBlock2=AddRowBlock
             AddBlock=.TRUE.
             iBlocksRow=1
!             print*,'START iBlocksRow',iBlocksRow
             localnrow3 = 0
             Global_I = insertrow!gridinfo_blocks(1,startblock)
             VI=1
             IF(nBlocksRow.EQ.1)THEN
                RowSize = ndim1-VI+1
             ELSE
                RowSize = startRowSize
             ENDIF
             iproc = gridinfo_blocks(5,iBlocksRow+iBlockOffset+(iBlocksCol+jBlockOffset-1)*gridinfo_nBlockssqrt)
             Buffer_I = 1
             Buffer_J = localncol3(iproc)+1
             !first row block and full collom Block
!             if(debug)call fillVisual(VISUAL,Global_I,Global_J,RowSize,ColSize,iproc,fulldim1,fulldim2)
!             print*,'E GI,GJ,BI,BJ',Global_I,Global_J,Buffer_I,Buffer_J,iproc
             CALL funccall(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
                  & Abuffer,nbuffer,iproc,Global_I,Global_J,Buffer_I,Buffer_J,&
                  & VI,VJ,localnrow2,bufferoffset,bufferproc,debug)
             CommunicationNodes(iproc)=.TRUE.
             localnrow3(iproc) = localnrow3(iproc) + RowSize             
             IF(AddRowBlock2(iproc))THEN
                localnrow(iproc) = localnrow(iproc) + RowSize             
                AddRowBlock(iproc)=.FALSE.
             ENDIF
             IF(AddBlock(iProc))THEN
                localncol(iproc) = localncol(iproc) + ColSize
                AddBlock(iProc)=.FALSE.
             ENDIF
             VI=VI+Rowsize
             Global_I = Global_I + Rowsize
             IF(nBlocksRow.GT.1)THEN
                Rowsize = BLOCK_SIZE
                DO iBlocksRow = 2,nBlocksRow-1
!                   print*,'iBlocksRow',iBlocksRow
                   iproc = iproc + shift
                   IF(iproc.GT.infpar%nodtot-1)iproc = iproc-infpar%nodtot

                   Buffer_I = localnrow3(iproc)+1
                   Buffer_J = localncol3(iproc)+1
                   !full row block and full collom Block
!                   if(debug)call fillVisual(VISUAL,Global_I,Global_J,RowSize,ColSize,iproc,fulldim1,fulldim2)
!                   print*,'F GI,GJ,BI,BJ',Global_I,Global_J,Buffer_I,Buffer_J,iproc
                   CALL funccall(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
                        & Abuffer,nbuffer,iproc,Global_I,Global_J,Buffer_I,Buffer_J,VI,VJ,localnrow2,bufferoffset,bufferproc,debug)
                   CommunicationNodes(iproc)=.TRUE.
                   localnrow3(iproc) = localnrow3(iproc) + RowSize             
                   IF(AddRowBlock2(iproc))THEN
                      localnrow(iproc) = localnrow(iproc) + RowSize             
                      AddRowBlock(iproc)=.FALSE.
                   ENDIF
                   IF(AddBlock(iProc))THEN
                      localncol(iproc) = localncol(iproc) + ColSize
                      AddBlock(iProc)=.FALSE.
                   ENDIF

                   VI=VI+Rowsize
                   Global_I = Global_I + Rowsize
                ENDDO
                iBlocksRow = nBlocksRow
!                print*,'FINAL iBlocksRow',iBlocksRow
                iproc = iproc + shift
                IF(iproc.GT.infpar%nodtot-1)iproc = iproc-infpar%nodtot
                Rowsize = ndim1-VI+1

                Buffer_I = localnrow3(iproc)+1
                Buffer_J = localncol3(iproc)+1
                !last row block and full collom Block
!                if(debug)call fillVisual(VISUAL,Global_I,Global_J,RowSize,ColSize,iproc,fulldim1,fulldim2)
!                print*,'G GI,GJ,BI,BJ',Global_I,Global_J,Buffer_I,Buffer_J,iproc
                CALL funccall(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
                     & Abuffer,nbuffer,iproc,Global_I,Global_J,Buffer_I,Buffer_J,VI,VJ,localnrow2,bufferoffset,bufferproc,debug)
                CommunicationNodes(iproc)=.TRUE.
                localnrow3(iproc) = localnrow3(iproc) + RowSize             
                IF(AddRowBlock2(iproc))THEN
                   localnrow(iproc) = localnrow(iproc) + RowSize             
                   AddRowBlock(iproc)=.FALSE.
                ENDIF
                IF(AddBlock(iProc))THEN
                   localncol(iproc) = localncol(iproc) + ColSize
                   AddBlock(iProc)=.FALSE.
                ENDIF

             ENDIF
             VJ=VJ+ColSize
             Global_J = Global_J + Colsize
          ENDDO
          iBlocksCol = nBlocksCol
!          print*,'FINAL iBlocksCol',iBlocksCol
          localncol3 = localncol
          AddRowBlock2=AddRowBlock
          AddBlock=.TRUE.
          ColSize = ndim2-VJ+1
          iBlocksRow=1
!          print*,'FIRST iBlocksRow',iBlocksRow
          localnrow3 = 0
          VI=1
          Global_I = insertrow!gridinfo_blocks(1,startblock) 
          IF(nBlocksRow.EQ.1)THEN
             RowSize = ndim1-VI+1
          ELSE
             RowSize = startRowSize
!             Rowsize = BLOCK_SIZE-MOD(TMP(1),BLOCK_SIZE)+1
!             RowSize = (BLOCK_SIZE-(TMP(1)-Global_I))
          ENDIF
          iproc = gridinfo_blocks(5,iBlocksRow+iBlockOffset+(iBlocksCol+jBlockOffset-1)*gridinfo_nBlockssqrt)

          Buffer_I = 1
          Buffer_J = localncol3(iproc)+1
!          print*,'Buffer_J',Buffer_J,'localncol3(iproc)',localncol3(iproc)
!          print*,'Global_I,Global_J',Global_I,Global_J
!          print*,'RowSize,ColSize',RowSize,ColSize
          !fist row block and last collom Block
!          if(debug)call fillVisual(VISUAL,Global_I,Global_J,RowSize,ColSize,iproc,fulldim1,fulldim2)
!          print*,'H GI,GJ,BI,BJ',Global_I,Global_J,Buffer_I,Buffer_J,iproc
          CALL funccall(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
               & Abuffer,nbuffer,iproc,Global_I,Global_J,Buffer_I,Buffer_J,VI,VJ,localnrow2,bufferoffset,bufferproc,debug)
          CommunicationNodes(iproc)=.TRUE.          
          localnrow3(iproc) = localnrow3(iproc) + RowSize             
          IF(AddRowBlock2(iproc))THEN
             localnrow(iproc) = localnrow(iproc) + RowSize             
             AddRowBlock(iproc)=.FALSE.
          ENDIF
          IF(AddBlock(iProc))THEN
             localncol(iproc) = localncol(iproc) + ColSize
             AddBlock(iProc)=.FALSE.
          ENDIF

          VI=VI+RowSize
          Global_I = Global_I + RowSize
          IF(nBlocksRow.GT.1)THEN
             Rowsize = BLOCK_SIZE
             DO iBlocksRow = 2,nBlocksRow-1
!                print*,'iBlocksRow',iBlocksRow
                iproc = iproc + shift
                IF(iproc.GT.infpar%nodtot-1)iproc = iproc-infpar%nodtot

                Buffer_I = localnrow3(iproc)+1
                Buffer_J = localncol3(iproc)+1
                !full row block and last collom Block
!                if(debug)call fillVisual(VISUAL,Global_I,Global_J,RowSize,ColSize,iproc,fulldim1,fulldim2)
!                print*,'I GI,GJ,BI,BJ',Global_I,Global_J,Buffer_I,Buffer_J,iproc
                CALL funccall(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
                     & Abuffer,nbuffer,iproc,Global_I,Global_J,Buffer_I,Buffer_J,VI,VJ,localnrow2,bufferoffset,bufferproc,debug)
                CommunicationNodes(iproc)=.TRUE.
                localnrow3(iproc) = localnrow3(iproc) + RowSize             
                IF(AddRowBlock2(iproc))THEN
                   localnrow(iproc) = localnrow(iproc) + RowSize             
                   AddRowBlock(iproc)=.FALSE.
                ENDIF
                IF(AddBlock(iProc))THEN
                   localncol(iproc) = localncol(iproc) + ColSize
                   AddBlock(iProc)=.FALSE.
                ENDIF

                VI=VI+RowSize
                Global_I = Global_I + RowSize
             ENDDO
             iBlocksRow = nBlocksRow
!             print*,'Final iBlocksRow',iBlocksRow
             RowSize = ndim1-VI+1
             iproc = iproc + shift
             IF(iproc.GT.infpar%nodtot-1)iproc = iproc-infpar%nodtot

             Buffer_I = localnrow3(iproc)+1
             Buffer_J = localncol3(iproc)+1
             !last row block and last collom Block
!             if(debug)call fillVisual(VISUAL,Global_I,Global_J,RowSize,ColSize,iproc,fulldim1,fulldim2)
!             print*,'J GI,GJ,BI,BJ',Global_I,Global_J,Buffer_I,Buffer_J,iproc
             CALL funccall(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
                  & Abuffer,nbuffer,iproc,Global_I,Global_J,Buffer_I,Buffer_J,VI,VJ,localnrow2,bufferoffset,bufferproc,debug)
             CommunicationNodes(iproc)=.TRUE.
             localnrow3(iproc) = localnrow3(iproc) + RowSize             
             IF(AddRowBlock2(iproc))THEN
                localnrow(iproc) = localnrow(iproc) + RowSize             
                AddRowBlock(iproc)=.FALSE.
             ENDIF
             IF(AddBlock(iProc))THEN
                localncol(iproc) = localncol(iproc) + ColSize
                AddBlock(iProc)=.FALSE.
             ENDIF

          ENDIF
       ENDIF
    ENDIF
!    do iproc=0,infpar%nodtot-1
!       print*,'iproc',iproc,'localnrow,localncol:',localnrow(iproc),localncol(iproc),CommunicationNodes(iproc)
!    enddo
!    if(debug)then
!       print*,'VISUAL'
!       call ls_output(VISUAL,1,ndim1,1,ndim2,ndim1,ndim2,1,6)
!    endif
    localnrow2 = localnrow
#endif
  end subroutine scalapack_transform_aux

!========================================================================================
! Scalapack_transform_aux (STA) funccalls
! STA_null
!           Does nothing
! STA_BuildAlocalFromFull
!           build up info in Alocal(iproc)%p for all procs 
!========================================================================================
#ifdef VAR_SCALAPACK

  subroutine fillVisual(VISUAL,GI,GJ,RowSize,ColSize,iproc,fulldim1,fulldim2)
    implicit none    
    integer, intent(in) :: RowSize,ColSize,iproc,fulldim1,fulldim2
    integer,intent(in)  :: Gi,Gj     !global row and collum index 
    real(Realk),optional :: VISUAL(fulldim1,fulldim2)
    logical :: debug
    !
    integer :: I,J,API,APJ,AFJ2,APJ2,ABJ2,OFFSET

    DO J=0,ColSize-1
       DO I=0,RowSize-1
          VISUAL(GI+I,GJ+J) = iproc
       ENDDO
    ENDDO
  end subroutine fillVisual
  
  !different funccalls
  subroutine STA_null(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
       & Abuffer,nbuffer,iproc,GI,GJ,ABI,ABJ,AFI,AFJ,ABndim1,bufferoffset,bufferproc,debug)
    implicit none    
    integer, intent(in) :: fulldim1,fulldim2,RowSize,ColSize,nbuffer,iproc,bufferproc
    integer,intent(in)  :: Gi,Gj     !global row and collum index 
    integer,intent(in)  :: ABI,ABJ !row and collum index in the buffer  
    integer,intent(in)  :: ABndim1(0:infpar%nodtot-1) !row dimension of buffer 
    integer,intent(in)  :: AFI,AFJ !row and collum index in the full Afullblock matrix
    integer,intent(in)  :: bufferoffset(0:infpar%nodtot-1)  !offset in Abuffer (0)
    real(Realk) :: Afullblock(fulldim1,fulldim2)
!    real(Realk),optional :: VISUAL(fulldim1,fulldim2)
    type(Matrix)        :: A 
    logical :: debug
    type(lsMatrix)      :: Abuffer(0:nbuffer)  
    !
    integer :: I,J,API,APJ,AFJ2,APJ2,ABJ2,OFFSET
    !do nothing
  end subroutine STA_null

  subroutine STA_BuildBufferFromFull(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
       & Abuffer,nbuffer,iproc,GI,GJ,ABI,ABJ,AFI,AFJ,ABndim1,bufferoffset,bufferproc,debug)
    implicit none    
    integer, intent(in) :: fulldim1,fulldim2,RowSize,ColSize,nbuffer,iproc,bufferproc
    integer,intent(in)  :: Gi,Gj     !global row and collum index 
    integer,intent(in)  :: ABI,ABJ !row and collum index in the buffer  
    integer,intent(in)  :: ABndim1(0:infpar%nodtot-1) !row dimension of buffer 
    integer,intent(in)  :: AFI,AFJ !row and collum index in the full Afullblock matrix
    integer,intent(in)  :: bufferoffset(0:infpar%nodtot-1)  !offset in Abuffer (0)
    real(Realk) :: Afullblock(fulldim1,fulldim2)
!    real(Realk),optional :: VISUAL(fulldim1,fulldim2)
    type(Matrix)        :: A 
    type(lsMatrix)      :: Abuffer(0:nbuffer)  
    logical :: debug
    !
    integer :: I,J,API,APJ,AFJ2,APJ2,ABJ2,OFFSET,boffset,ABndim2
    boffset = bufferoffset(iproc)
    ABndim2 = ABndim1(bufferproc)
    DO J=0,ColSize-1
       AFJ2 = AFJ+J
       ABJ2 = ABJ+J
       OFFSET = ABI+(ABJ2-1)*ABndim2 + boffset
       DO I=0,RowSize-1
          Abuffer(iproc)%elms(I+OFFSET) = AfullBlock(AFI+I,AFJ2)
       ENDDO
    ENDDO
  end  subroutine STA_BuildBufferFromFull

  subroutine STA_BuildAllBufferFromFull(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
       & Abuffer,nbuffer,iproc,GI,GJ,ABI,ABJ,AFI,AFJ,ABndim1,bufferoffset,bufferproc,debug)
    implicit none    
    integer, intent(in) :: fulldim1,fulldim2,RowSize,ColSize,nbuffer,iproc,bufferproc
    integer,intent(in)  :: Gi,Gj     !global row and collum index 
    integer,intent(in)  :: ABI,ABJ !row and collum index in the buffer  
    integer,intent(in)  :: ABndim1(0:infpar%nodtot-1) !row dimension of buffer 
    integer,intent(in)  :: AFI,AFJ !row and collum index in the full Afullblock matrix
    integer,intent(inout):: bufferoffset(0:infpar%nodtot-1)  !offset in Abuffer (0)
    real(Realk) :: Afullblock(fulldim1,fulldim2)
!    real(Realk),optional :: VISUAL(fulldim1,fulldim2)
    type(Matrix)        :: A 
    type(lsMatrix)      :: Abuffer(0:nbuffer)  
    logical :: debug
    !
    integer :: I,J,API,APJ,AFJ2,APJ2,ABJ2,OFFSET,boffset,ABndim2
    boffset = bufferoffset(iproc)
    ABndim2 = ABndim1(iproc)
    DO J=0,ColSize-1
       AFJ2 = AFJ+J
       ABJ2 = ABJ+J
       OFFSET = ABI+(ABJ2-1)*ABndim2 + boffset
       DO I=0,RowSize-1
!          print*,'ALL2 Abuffer(',iproc,')%elms(',&
!               & I+OFFSET,'), OFFSET',OFFSET,'I=',I,'boffset',boffset,'iproc',iproc
          Abuffer(iproc)%elms(I+OFFSET) = AfullBlock(AFI+I,AFJ2)
!          print*,'TOALL2 AfullBlock(',AFI+I,',',&
!               & AFJ2,')=',AfullBlock(AFI+I,AFJ2)
!          print*,'TOALL2 Abuffer(',iproc,')%elms(',&
!               & I+OFFSET,')=',Abuffer(iproc)%elms(I+OFFSET)
       ENDDO
    ENDDO
!    print*,'ALL bufferOffset(iproc)',bufferOffset(iproc)
!    bufferOffset(iproc) = bufferOffset(iproc) + RowSize*ColSize
!    print*,'ALL bufferOffset(',iproc,')=',bufferOffset(iproc)

  end  subroutine STA_BuildAllBufferFromFull

  subroutine STA_BuildFullFromBuffer(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
       & Abuffer,nbuffer,iproc,GI,GJ,ABI,ABJ,AFI,AFJ,ABndim1,bufferoffset,bufferproc,debug)!,VISUAL)
    implicit none    
    integer, intent(in) :: fulldim1,fulldim2,RowSize,ColSize,nbuffer,iproc,bufferproc
    integer,intent(in)  :: Gi,Gj     !global row and collum index 
    integer,intent(in)  :: ABI,ABJ !row and collum index in the buffer  
    integer,intent(in)  :: ABndim1(0:infpar%nodtot-1) !row dimension of buffer 
    integer,intent(in)  :: AFI,AFJ !row and collum index in the full Afullblock matrix
    integer,intent(in)  :: bufferoffset(0:infpar%nodtot-1)  !offset in Abuffer (0)
    real(Realk) :: Afullblock(fulldim1,fulldim2)
!    real(Realk),optional :: VISUAL(fulldim1,fulldim2)
    type(Matrix)        :: A 
    type(lsMatrix)      :: Abuffer(0:nbuffer)  
    logical :: debug
    !
    integer :: I,J,API,APJ,AFJ2,APJ2,ABJ2,OFFSET,boffset,ABndim2
    boffset = bufferoffset(iproc)
!    ABndim2 = ABndim1(bufferproc) !is this not wrong????
    ABndim2 = ABndim1(iproc)
    DO J=0,ColSize-1
       AFJ2 = AFJ+J
       ABJ2 = ABJ+J
       OFFSET = ABI+(ABJ2-1)*ABndim2 + boffset
       DO I=0,RowSize-1
          AfullBlock(AFI+I,AFJ2) = Abuffer(iproc)%elms(I+OFFSET)
!          print*,'AfullBlock(',AFI+I,',',AFJ2,')=',AfullBlock(AFI+I,AFJ2)
!          print*,'Abuffer(',iproc,')%elms(',I+OFFSET,')=',Abuffer(iproc)%elms(I+OFFSET)
       ENDDO
    ENDDO
  end  subroutine STA_BuildFullFromBuffer

  subroutine STA_BuildFullFromAllBuffer(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
       & Abuffer,nbuffer,iproc,GI,GJ,ABI,ABJ,AFI,AFJ,ABndim1,bufferoffset,bufferproc,debug)!,VISUAL)
    implicit none    
    integer, intent(in) :: fulldim1,fulldim2,RowSize,ColSize,nbuffer,iproc,bufferproc
    integer,intent(in)  :: Gi,Gj     !global row and collum index 
    integer,intent(in)  :: ABI,ABJ !row and collum index in the buffer  
    integer,intent(in)  :: ABndim1(0:infpar%nodtot-1) !row dimension of buffer 
    integer,intent(in)  :: AFI,AFJ !row and collum index in the full Afullblock matrix
    integer,intent(inout)  :: bufferoffset(0:infpar%nodtot-1)  !offset in Abuffer (0)
    real(Realk) :: Afullblock(fulldim1,fulldim2)
!    real(Realk),optional :: VISUAL(fulldim1,fulldim2)
    type(Matrix)        :: A 
    type(lsMatrix)      :: Abuffer(0:nbuffer)  
    logical :: debug
    !
    integer :: I,J,API,APJ,AFJ2,APJ2,ABJ2,OFFSET,boffset,ABndim2
    !iproc is the processor that owns this matrix block 
    IF(debug)print*,'iproc owns the matrix block',iproc
!    print*,'not used here : bufferproc',bufferproc
    boffset = bufferoffset(iproc)
    ABndim2 = ABndim1(iproc)
    IF(debug)print*,'ABndim2',ABndim2,'bufferoffset(iproc)',bufferoffset(iproc)
    DO J=0,ColSize-1
       AFJ2 = AFJ+J
       ABJ2 = ABJ+J
       OFFSET = ABI+(ABJ2-1)*ABndim2 + boffset
       IF(debug)print*,'OFFSET=',OFFSET
       IF(debug)print*,'ABI',ABI,'ABJ',ABJ,'ABndim2',ABndim2
       DO I=0,RowSize-1
          AfullBlock(AFI+I,AFJ2) = Abuffer(iproc)%elms(I+OFFSET)
          IF(debug)print*,'FROMALL AfullBlock(',AFI+I,',',AFJ2,')=',AfullBlock(AFI+I,AFJ2)
          IF(debug)print*,'FROMALL Abuffer(',iproc,')%elms(',I+OFFSET,')=',Abuffer(iproc)%elms(I+OFFSET)
       ENDDO
    ENDDO
!    print*,'ALL bufferOffset(iproc)',bufferOffset(iproc)
!    bufferOffset(iproc) = bufferOffset(iproc) + RowSize*ColSize
!    print*,'ALL bufferOffset(',iproc,')=',bufferOffset(iproc)

  end  subroutine STA_BuildFullFromAllBuffer

!!$  subroutine STA_BuildFullFromBuffer2(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
!!$       & Abuffer,nbuffer,iproc,GI,GJ,ABI,ABJ,AFI,AFJ,ABndim1,bufferoffset,bufferproc,debug)!,VISUAL)
!!$    implicit none    
!!$    integer, intent(in) :: fulldim1,fulldim2,RowSize,ColSize,nbuffer,iproc,bufferproc
!!$    integer,intent(in)  :: Gi,Gj     !global row and collum index 
!!$    integer,intent(in)  :: ABI,ABJ !row and collum index in the buffer  
!!$    integer,intent(in)  :: ABndim1(0:infpar%nodtot-1) !row dimension of buffer 
!!$    integer,intent(in)  :: AFI,AFJ !row and collum index in the full Afullblock matrix
!!$    integer,intent(in)  :: bufferoffset(0:infpar%nodtot-1)  !offset in Abuffer (0)
!!$    real(Realk) :: Afullblock(fulldim1,fulldim2)
!!$!    real(Realk),optional :: VISUAL(fulldim1,fulldim2)
!!$    type(Matrix)        :: A 
!!$    type(lsMatrix)      :: Abuffer(0:nbuffer)  
!!$    !
!!$    integer :: I,J,API,APJ,AFJ2,APJ2,ABJ2,OFFSET,boffset,ABndim2
!!$    boffset = bufferoffset(bufferproc)
!!$    ABndim2 = ABndim1(bufferproc)
!!$    DO J=0,ColSize-1
!!$       AFJ2 = AFJ+J
!!$       ABJ2 = ABJ+J
!!$       OFFSET = ABI+(ABJ2-1)*ABndim2 + boffset
!!$       DO I=0,RowSize-1
!!$          AfullBlock(AFI+I,AFJ2) = Abuffer(bufferproc)%elms(I+OFFSET)
!!$          if(scalapack_mynum.EQ.1)print*,'AfullBlock(',AFI+I,',',AFJ2,')=',AfullBlock(AFI+I,AFJ2)
!!$          if(scalapack_mynum.EQ.1)print*,'Abuffer(',iproc,')%elms(',I+OFFSET,')=',Abuffer(iproc)%elms(I+OFFSET)
!!$       ENDDO
!!$    ENDDO
!!$  end  subroutine STA_BuildFullFromBuffer2

  subroutine STA_BuildFullFromSingleBuffer(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
       & Abuffer,nbuffer,iproc,GI,GJ,ABI,ABJ,AFI,AFJ,ABndim1,bufferoffset,bufferproc,debug)!,VISUAL)
    implicit none    
    integer, intent(in) :: fulldim1,fulldim2,RowSize,ColSize,nbuffer,iproc,bufferproc
    integer,intent(in)  :: Gi,Gj     !global row and collum index 
    integer,intent(in)  :: ABI,ABJ !row and collum index in the buffer  
    integer,intent(in)  :: ABndim1(0:infpar%nodtot-1) !row dimension of buffer 
    integer,intent(in)  :: AFI,AFJ !row and collum index in the full Afullblock matrix
    integer,intent(in)  :: bufferoffset(0:infpar%nodtot-1)  !offset in Abuffer (0)
    real(Realk) :: Afullblock(fulldim1,fulldim2)
!    real(Realk),optional :: VISUAL(fulldim1,fulldim2)
    type(Matrix)        :: A 
    logical :: debug
    type(lsMatrix)      :: Abuffer(0:nbuffer)  
    !
    integer :: I,J,API,APJ,AFJ2,APJ2,ABJ2,OFFSET,boffset
    IF(iproc.EQ.scalapack_mynum)THEN 
       !iproc is the node that has the matrix block
       !bufferproc the buffer index that has the contribution to the 
       !replace iproc with bufferproc to retrieve from Abuffer(bufferproc) instead of Abuffer(iproc)
       CALL STA_BuildFullFromBuffer(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
            & Abuffer,nbuffer,bufferproc,GI,GJ,ABI,ABJ,AFI,AFJ,ABndim1,bufferoffset,bufferproc,debug)
    ENDIF

  end  subroutine STA_BuildFullFromSingleBuffer

  subroutine STA_BuildAlocalFromBuffer(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
       & Abuffer,nbuffer,iproc,GI,GJ,ABI,ABJ,AFI,AFJ,ABndim1,bufferoffset,bufferproc,debug)
    implicit none    
    integer, intent(in) :: fulldim1,fulldim2,RowSize,ColSize,nbuffer,iproc,bufferproc
    integer,intent(in)  :: Gi,Gj   !global row and collum index 
    integer,intent(in)  :: ABI,ABJ !row and collum index in the buffer  
    integer,intent(in)  :: ABndim1(0:infpar%nodtot-1) !row dimension of buffer 
    integer,intent(in)  :: AFI,AFJ !row and collum index in the full Afullblock matrix
    integer,intent(in)  :: bufferoffset(0:infpar%nodtot-1)  !offset in Abuffer (0)
    real(Realk) :: Afullblock(fulldim1,fulldim2)
!    real(Realk),optional :: VISUAL(fulldim1,fulldim2)
    type(Matrix)        :: A 
    type(lsMatrix)      :: Abuffer(0:nbuffer)  
    logical :: debug
    !
    integer :: I,J,API,APJ,AFJ2,APJ2,ABJ2,OFFSET,boffset,ABndim2
    IF(iproc.EQ.scalapack_mynum)THEN 
       !if the owner of the block (iproc) is the same as my rank (if I own the block)
       boffset = bufferoffset(bufferproc)
       ABndim2 = ABndim1(bufferproc)
       API = INDXG2L(GI,BLOCK_SIZE,0,0,slgrid%nprow)  !local index 
       APJ = INDXG2L(GJ,BLOCK_SIZE,0,0,slgrid%npcol)  !local index 
       DO J=0,ColSize-1
          APJ2 = APJ+J
          ABJ2 = ABJ+J
          OFFSET = ABI+(ABJ2-1)*ABndim2 + boffset
          DO I=0,RowSize-1
             A%p(API+I,APJ2) = Abuffer(bufferproc)%elms(I+OFFSET)
!             if(scalapack_mynum.EQ.1)print*,'A%p(',API+I,',',APJ2,')=',A%p(API+I,APJ2)
!             if(scalapack_mynum.EQ.1)print*,'Abuffer(',bufferproc,')%elms(',I+OFFSET,')=',Abuffer(bufferproc)%elms(I+OFFSET)
          ENDDO
       ENDDO
    ENDIF
  end subroutine STA_BuildAlocalFromBuffer

  subroutine STA_BuildBufferFromAlocal(A,Afullblock,fulldim1,fulldim2,RowSize,ColSize,&
       & Abuffer,nbuffer,iproc,GI,GJ,ABI,ABJ,AFI,AFJ,ABndim1,bufferoffset,bufferproc,debug)
    implicit none    
    integer, intent(in) :: fulldim1,fulldim2,RowSize,ColSize,nbuffer,iproc,bufferproc
    integer,intent(in)  :: Gi,Gj     !global row and collum index 
    integer,intent(in)  :: ABI,ABJ !row and collum index in the buffer  
    integer,intent(in)  :: ABndim1(0:infpar%nodtot-1) !row dimension of buffer 
    integer,intent(in)  :: AFI,AFJ !row and collum index in the full Afullblock matrix
    integer,intent(in)  :: bufferoffset(0:infpar%nodtot-1) 
    real(Realk) :: Afullblock(fulldim1,fulldim2)
    logical :: debug
!    real(Realk),optional :: VISUAL(fulldim1,fulldim2)
    type(Matrix)        :: A 
    type(lsMatrix)      :: Abuffer(0:nbuffer)  
    !
    integer :: I,J,API,APJ,AFJ2,APJ2,ABJ2,OFFSET,boffset,ABndim2
!    print*,'iproc',iproc,'scalapack_mynum',scalapack_mynum
    IF(iproc.EQ.scalapack_mynum)THEN 
       boffset = bufferoffset(bufferproc)
!       print*,'bufferoffset(bufferproc)',bufferoffset(bufferproc)
!       print*,'RowSize',RowSize,'ColSize',ColSize
       ABndim2 = ABndim1(bufferproc)
       !if the owner of the block (iproc) is the same as my rank (if I own the block)
       API = INDXG2L(GI,BLOCK_SIZE,0,0,slgrid%nprow)  !local index 
       APJ = INDXG2L(GJ,BLOCK_SIZE,0,0,slgrid%npcol)  !local index 
       DO J=0,ColSize-1
          APJ2 = APJ+J
          ABJ2 = ABJ+J
          OFFSET = ABI+(ABJ2-1)*ABndim2 + boffset
          DO I=0,RowSize-1
             Abuffer(bufferproc)%elms(I+OFFSET) = A%p(API+I,APJ2)
!             print*,'TK1 Abuffer(',bufferproc,')%elms(',I+OFFSET,')=',Abuffer(bufferproc)%elms(I+OFFSET)
!             print*,'TK1 A%p(',API+I,',',APJ2,')=',A%p(API+I,APJ2)
          ENDDO
       ENDDO
!    ELSE
!       print*,'no cont iproc',iproc,'scalapack_mynum',scalapack_mynum
    ENDIF
  end  subroutine STA_BuildBufferFromAlocal

#endif
!========================================================================================
  subroutine mat_scalapack_setlowertriangular_zero(A)
    implicit none
    type(Matrix) :: A  
    INTEGER      :: DESC_A(9)
#ifdef VAR_SCALAPACK
    CALL PDM_SYNC(Job_setlowertriangular_zero,A)
    CALL PDM_DSCINIT(DESC_A, A)
    call scalapack_setlowertriangular_zero_aux(A,DESC_A)
#endif
  end subroutine mat_scalapack_setlowertriangular_zero

  subroutine scalapack_setlowertriangular_zero_aux(A,DESC_A)
    implicit none
    type(Matrix) :: A  
    INTEGER      :: DESC_A(9)
#ifdef VAR_SCALAPACK
    integer :: imyblock,iBlock,iglobalstartrow,iglobalstartcol,API,APJ,RowSize,ColSize
    integer :: j,i,apj2,GI,GJ
    do imyblock=1,gridinfo_mynblocks
       iBlock = gridinfo_myblocks(imyblock)
       iglobalstartrow = gridinfo_blocks(1,iBlock)
       iglobalstartcol = gridinfo_blocks(2,iBlock)
       API = INDXG2L(iglobalstartrow,BLOCK_SIZE,0,0,slgrid%nprow)  !local index 
       APJ = INDXG2L(iglobalstartcol,BLOCK_SIZE,0,0,slgrid%npcol)  !local index 
       RowSize = MIN(BLOCK_SIZE,(A%nrow-(iglobalstartrow-1)))
       ColSize = MIN(BLOCK_SIZE,(A%ncol-(iglobalstartcol-1)))
       DO J=0,ColSize-1
          APJ2 = APJ+J
          GJ = INDXL2G( APJ2, BLOCK_SIZE, SLgrid%mycol, 0, SLgrid%npcol ) 
          DO I=0,RowSize-1
             GI = INDXL2G( API+I, BLOCK_SIZE, SLgrid%myrow, 0, SLgrid%nprow ) 
             IF(GI.GT.GJ)THEN
                A%p(API+I,APJ2) = 0.0E0_realk
             ENDIF
          ENDDO
       ENDDO
    enddo
#endif
  end subroutine scalapack_setlowertriangular_zero_aux

  subroutine mat_scalapack_scal_dia(alpha,A)
    implicit none
    type(Matrix) :: A  
    INTEGER      :: DESC_A(9)
    real(realk) :: alpha
#ifdef VAR_SCALAPACK
    CALL PDM_SYNC(Job_scal_dia,A)
    CALL PDM_DSCINIT(DESC_A, A)
    call ls_mpibcast(alpha,infpar%master,scalapack_comm)
    call scalapack_scal_dia_aux(alpha,A,DESC_A)
#endif
  end subroutine mat_scalapack_scal_dia

  subroutine scalapack_scal_dia_aux(alpha,A,DESC_A)
    implicit none
    type(Matrix) :: A  
    INTEGER      :: DESC_A(9)
    real(realk) :: alpha
#ifdef VAR_SCALAPACK
    integer :: imyblock,iBlock,iglobalstartrow,iglobalstartcol,API,APJ,RowSize,ColSize
    integer :: j,i,apj2,GI,GJ
    do imyblock=1,gridinfo_mynblocks
       iBlock = gridinfo_myblocks(imyblock)
       iglobalstartrow = gridinfo_blocks(1,iBlock)
       iglobalstartcol = gridinfo_blocks(2,iBlock)
       API = INDXG2L(iglobalstartrow,BLOCK_SIZE,0,0,slgrid%nprow)  !local index 
       APJ = INDXG2L(iglobalstartcol,BLOCK_SIZE,0,0,slgrid%npcol)  !local index 
       RowSize = MIN(BLOCK_SIZE,(A%nrow-(iglobalstartrow-1)))
       ColSize = MIN(BLOCK_SIZE,(A%ncol-(iglobalstartcol-1)))
       DO J=0,ColSize-1
          APJ2 = APJ+J
          GJ = INDXL2G( APJ2, BLOCK_SIZE, SLgrid%mycol, 0, SLgrid%npcol ) 
          DO I=0,RowSize-1
             GI = INDXL2G( API+I, BLOCK_SIZE, SLgrid%myrow, 0, SLgrid%nprow ) 
             IF(GI.EQ.GJ)THEN
                A%p(API+I,APJ2) = alpha*A%p(API+I,APJ2)
             ENDIF
          ENDDO
       ENDDO
    enddo
#endif
  end subroutine scalapack_scal_dia_aux

  subroutine mat_scalapack_scal_dia_vec(alpha,A,ndim)
    implicit none
    integer      :: ndim
    type(Matrix) :: A  
    INTEGER      :: DESC_A(9)
    real(realk) :: alpha(ndim)
#ifdef VAR_SCALAPACK
    IF(ndim.NE.A%nrow)call lsquit('mat_scalapack_scal_dia_vec error',-1)
    CALL PDM_SYNC(Job_scal_dia_vec,A)
    CALL PDM_DSCINIT(DESC_A, A)
    call ls_mpibcast(alpha,ndim,infpar%master,scalapack_comm)
    call scalapack_scal_dia_vec_aux(alpha,A,DESC_A,ndim)
#endif
  end subroutine mat_scalapack_scal_dia_vec

  subroutine scalapack_scal_dia_vec_aux(alpha,A,DESC_A,ndim)
    implicit none
    integer      :: ndim
    type(Matrix) :: A  
    INTEGER      :: DESC_A(9)
    real(realk) :: alpha(ndim)
#ifdef VAR_SCALAPACK
    integer :: imyblock,iBlock,iglobalstartrow,iglobalstartcol,API,APJ,RowSize,ColSize
    integer :: j,i,apj2,GI,GJ
    do imyblock=1,gridinfo_mynblocks
       iBlock = gridinfo_myblocks(imyblock)
       iglobalstartrow = gridinfo_blocks(1,iBlock)
       iglobalstartcol = gridinfo_blocks(2,iBlock)
       API = INDXG2L(iglobalstartrow,BLOCK_SIZE,0,0,slgrid%nprow)  !local index 
       APJ = INDXG2L(iglobalstartcol,BLOCK_SIZE,0,0,slgrid%npcol)  !local index 
       RowSize = MIN(BLOCK_SIZE,(A%nrow-(iglobalstartrow-1)))
       ColSize = MIN(BLOCK_SIZE,(A%ncol-(iglobalstartcol-1)))
       DO J=0,ColSize-1
          APJ2 = APJ+J
          GJ = INDXL2G( APJ2, BLOCK_SIZE, SLgrid%mycol, 0, SLgrid%npcol ) 
          DO I=0,RowSize-1
             GI = INDXL2G( API+I, BLOCK_SIZE, SLgrid%myrow, 0, SLgrid%nprow ) 
             IF(GI.EQ.GJ)THEN
                A%p(API+I,APJ2) = alpha(GI)*A%p(API+I,APJ2)
             ENDIF
          ENDDO
       ENDDO
    enddo
#endif
  end subroutine scalapack_scal_dia_vec_aux

!> \brief See mat_scal in mat-operations.f90
  subroutine mat_scalapack_scal(alpha,a)
    real(realk), intent(in) :: alpha
    type(Matrix), intent(inout) :: A
    call PDM_SCAL(ALPHA,A)
  end subroutine mat_scalapack_scal

!> \brief See mat_copy in mat-operations.f90
  subroutine mat_scalapack_copy(alpha,a,b)
     implicit none
    real(realk), intent(in) :: alpha
    TYPE(Matrix), INTENT(IN)    :: a
    TYPE(Matrix), INTENT(INOUT) :: b
    INTEGER      :: DESC_AF(9), DESC_A(9), I,nsize
    CALL mat_scalapack_assign(B,A)
    if (alpha.ne. 1.0E0_realk) call mat_scalapack_scal(alpha,b)
  end subroutine mat_scalapack_copy

  !> \brief See mat_assign in mat-operations.f90
  subroutine mat_scalapack_assign(a,b)
     implicit none
     TYPE(Matrix), INTENT(INOUT) :: a
     TYPE(Matrix), INTENT(IN)    :: b
     CALL PDM_ASSIGN(A,B)
   end subroutine mat_scalapack_assign

  !> \brief See mat_trans in mat-operations.f90
  subroutine mat_scalapack_trans(a,b)
     implicit none
     TYPE(Matrix), INTENT(IN)    :: a
     TYPE(Matrix), INTENT(INOUT) :: b
     CALL PDM_TRANS(A,B)
   end subroutine mat_scalapack_trans

  !> \brief See mat_daxpy in mat-operations.f90
  subroutine mat_scalapack_daxpy(alpha,A,B)
     implicit none
     real(realk),intent(in)      :: alpha
     TYPE(Matrix), INTENT(IN)    :: A
     TYPE(Matrix), INTENT(INOUT) :: B
     !
     INTEGER      :: DESC_A(DLEN_), DESC_B(DLEN_)
     REAL(REALK)  :: AB(2)
#ifdef VAR_SCALAPACK

     CALL PDM_SYNC(Job_daxpy,A,B)

     CALL PDM_DSCINIT(DESC_A,A)
     CALL PDM_DSCINIT(DESC_B,B)

     AB(1)=ALPHA; AB(2)=1.0E0_realk
     CALL DGEBS2D(SLGrid%ictxt,'A','I',2,1,AB,2)
     CALL PDMATADD(A%nrow,A%ncol,ALPHA,A%p,1,1,DESC_A,&
          &        1.0E0_realk, B%p,1,1,DESC_B )
#endif
   end subroutine mat_scalapack_daxpy


  !> \brief print the local part of the matrix. This routine have no MPI sync
  subroutine mat_scalapack_print_local(a)
     implicit none
     TYPE(Matrix), intent(IN) :: a
     INTEGER      :: DESC_A(DLEN_)
#ifdef VAR_SCALAPACK
     CALL PDM_DSCINIT(DESC_A,A)
     write(*,'("I am number ",I3," at postion (",I3,",",I3,")")')scalapack_mynum,SLGrid%myrow,SLGrid%mycol
     write(*,'("and this is my block:A%localnrow,A%localncol:",I3,",",I3)')A%localnrow,A%localncol
     IF(A%localnrow*A%localncol.GT.0)THEN
        call ls_output(A%p,1,A%localnrow,1,A%localncol,A%localnrow,A%localncol,1,6)
     ELSE
        write(*,*)'I have no block'
     ENDIF
#endif
   end subroutine mat_scalapack_print_local

  !> \brief all nodes print their local parts of the matrix
   subroutine mat_scalapack_print_global(a)
     implicit none
     TYPE(Matrix), intent(IN) :: a
     INTEGER      :: DESC_A(DLEN_)
#ifdef VAR_SCALAPACK
     CALL PDM_SYNC(Job_print_global,A)
     call mat_scaLapack_print_local(A)
     call lsmpi_barrier(scalapack_comm)
#endif
   end subroutine mat_scalapack_print_global

  !> \brief See mat_report_sparsity in mat-operations.f90
  subroutine mat_scalapack_report_sparsity(A,sparsity)
     implicit none
     type(Matrix) :: A
     real(realk)  :: sparsity
     !
#ifdef VAR_SCALAPACK
     real(realk)  :: nnz
     INTEGER      :: DESC_A(9)
     integer      :: i,j
     CALL PDM_SYNC(Job_sparsity,A)
     CALL PDM_DSCINIT(DESC_A,A)
     nnz=0E0_realk
     do j=1,A%localncol
        do i=1,A%localnrow
           if (abs(A%p(i,j)).gt. 1E-9_realk) nnz = nnz+1.0E0_realk
        enddo
     enddo
     CALL lsmpi_reduction(nnz,infpar%master,scalapack_comm)
     !reduction
     sparsity = nnz/(A%ncol*A%nrow)
#endif
   end subroutine mat_scalapack_report_sparsity

  !> \brief See mat_add in mat-operations.f90
  subroutine mat_scalapack_add(alpha, a, beta, b, c)
     implicit none
     TYPE(Matrix), intent(IN) :: a, b
     REAL(realk), INTENT(IN)  :: alpha, beta
     TYPE(Matrix)             :: c
     !
     IF(beta.EQ. 0E0_realk)then
        call mat_scalapack_copy(alpha,A,C)
     ELSE
        call mat_scalapack_copy(beta,B,C)
        IF(alpha.NE. 0E0_realk)call mat_scalapack_daxpy(alpha,A,C)
     ENDIF
!     call mat_scalapack_copy(1E0_realk,B,C)
!     CALL PDM_SYNC(Job_daxpy,A,C)
!     CALL PDM_DSCINIT(DESC_ABC,A)
!     AB(1)=ALPHA; AB(2)=BETA
!     CALL DGEBS2D(SLGrid%ictxt,'A','I',2,1,AB,2)
!     CALL PDMATADD(A%nrow,A%ncol,ALPHA,A%p,1,1,DESC_ABC,&
!          &        BETA, C%p,1,1,DESC_ABC )

   end subroutine mat_scalapack_add

  !> \brief See mat_mul in mat-operations.f90
   subroutine mat_scalapack_mul(a, b, ta, tb, alpha, beta, c)
     implicit none
     TYPE(Matrix), intent(IN) :: a, b
     character, intent(in)    :: ta, tb
     REAL(realk), INTENT(IN)  :: alpha, beta
     TYPE(Matrix), intent(inout):: c
     !
     INTEGER      :: DESC_A(9),DESC_B(9),DESC_C(9)
     REAL(REALK)  :: AB(2)
     CHARACTER    :: T(2)
     integer      :: m,k,n
     if (ta == 'n' .or. ta == 'N') then
       m = a%nrow
       k = a%ncol
     elseif (ta == 't' .or. ta == 'T') then
       m = a%ncol
       k = a%nrow
     endif
     
     if (tb == 'n' .or. tb == 'N') then
       n = b%ncol
     elseif (tb == 't' .or. tb == 'T') then
       n = b%nrow
     endif

#ifdef VAR_SCALAPACK

     CALL PDM_SYNC(Job_mul,A,B,C)
     
     CALL PDM_DSCINIT(DESC_A,A)
     CALL PDM_DSCINIT(DESC_B,B)
     CALL PDM_DSCINIT(DESC_C,C)
     
     AB(1)=ALPHA; AB(2)=BETA
     CALL DGEBS2D(SLGrid%ictxt,'A','I',2,1,AB,2)
     
     T(1) = TA; T(2) = TB
     call ls_mpibcast(T,2,infpar%master,scalapack_comm)
     CALL PDGEMM(TA,TB,m,n,k,ALPHA,A%p,1,1,DESC_A,&
          B%p,1,1,DESC_B,BETA,C%p,1,1,DESC_C)
#endif     
   end subroutine mat_scalapack_mul
   
  !> \brief General Matrix Mulitpilication C(M,N) = alpha*A(LDA,*)*B(LDB,*) + beta*C(M,N)
   subroutine mat_scalapack_dgemm(ta,tb,M,N,K,alpha,A,LDA,B,LDB,beta,C,LDC)
     implicit none
     character, intent(in)    :: ta, tb
     integer, INTENT(IN)      :: m,k,n,LDA,LDB,LDC
     TYPE(Matrix), intent(IN) :: a, b
     REAL(realk), INTENT(IN)  :: alpha, beta
     TYPE(Matrix), intent(inout):: c
     !
     INTEGER      :: DESC_A(9),DESC_B(9),DESC_C(9)
     REAL(REALK)  :: AB(2)
     integer      :: Tmp5(5)
#ifdef VAR_SCALAPACK

     CALL PDM_SYNC(Job_dgemm,A,B,C)     
     CALL PDM_DSCINIT(DESC_A,A)
     CALL PDM_DSCINIT(DESC_B,B)
     CALL PDM_DSCINIT(DESC_C,C)
     
     AB(1)=ALPHA; AB(2)=BETA
     CALL DGEBS2D(SLGrid%ictxt,'A','I',2,1,AB,2)
     
     if (ta == 'n' .or. ta == 'N') then
        Tmp5(1) = 1
     elseif (ta == 't' .or. ta == 'T') then
        Tmp5(1) = 2
     endif
     
     if (tb == 'n' .or. tb == 'N') then
        Tmp5(2) = 1
     elseif (tb == 't' .or. tb == 'T') then
        Tmp5(2) = 2
     endif
     Tmp5(3) = M
     Tmp5(4) = N
     Tmp5(5) = K
     call ls_mpibcast(Tmp5,5,infpar%master,scalapack_comm)

     CALL PDGEMM(TA,TB,M,N,K,ALPHA,A%p,1,1,DESC_A,&
          B%p,1,1,DESC_B,BETA,C%p,1,1,DESC_C)
#endif     
   end subroutine mat_scalapack_dgemm

  !> \brief See mat_density_from_orbs in mat-operations.f90
   subroutine mat_scalapack_density_from_orbs(a, b,ndim,nocc)
     implicit none
     TYPE(Matrix), intent(IN) :: a
     TYPE(Matrix), intent(inout):: b
     integer,intent(in) :: ndim,nocc
     !
     INTEGER      :: DESC_A(9),DESC_B(9)
#ifdef VAR_SCALAPACK

     CALL PDM_SYNC(Job_density_from_orbs,A,B)
     CALL PDM_DSCINIT(DESC_A,A)
     CALL PDM_DSCINIT(DESC_B,B)
     !B(M,N) = A(M,K)*A^T(K,N)
     call ls_mpibcast(nocc,infpar%master,scalapack_comm)
     CALL PDGEMM('N','T',A%nrow,A%ncol,nocc,1E0_realk,A%p,1,1,DESC_A,&
          A%p,1,1,DESC_A,0E0_realk,B%p,1,1,DESC_B)
#endif     
   end subroutine mat_scalapack_density_from_orbs

   !> \brief calculate the outer product of two vectors and store them in a matrix
   !> \autor Patrick Ettenhuber
   !> \date May, 2012
   subroutine mat_scalapack_dger(alpha,x,y,A)
     implicit none
     TYPE(Matrix), intent(IN) :: A
     REAL(realk), INTENT(IN)  :: alpha
     real(realk) :: x(A%nrow),y(A%ncol)
     INTEGER      :: DESC_A(9),DESC_X(9),DESC_Y(9),ierr,LLD,NUMROC
     REAL(REALK)  :: AB(2)
     EXTERNAL NUMROC
#ifdef VAR_SCALAPACK
     CALL PDM_SYNC(Job_dger,A) 
     AB(1)=alpha
     AB(2)=0.0E0_realk
     call PDM_DSCINIT(DESC_A,A)
     CALL DGEBS2D(SLGrid%ictxt,'A','I',2,1,AB,2)
     LLD=MAX(1,NUMROC(A%nrow,A%nrow,0,0,1))
     CALL DESCINIT(DESC_X,A%nrow,1,A%nrow,1,0,0,SLGrid%ictxt,LLD,ierr)
     IF(IERR.NE. 0)THEN
        print*,'ERROR IN DESCINIT   INFO = ',IERR
        call lsquit('ERROR IN DESCINIT',-1)
     ENDIF    
     LLD=MAX(1,NUMROC(A%ncol,A%ncol,0,0,1))
     CALL DESCINIT(DESC_Y,A%ncol,1,A%ncol,1,0,0,SLGrid%ictxt,LLD,ierr)
     IF(IERR.NE. 0)THEN
        print*,'ERROR IN DESCINIT   INFO = ',IERR
        call lsquit('ERROR IN DESCINIT',-1)
     ENDIF
!     CALL IGEBS2D(SLGrid%ictxt,'A','I',9,1,DESC_X,9)
!     CALL IGEBS2D(SLGrid%ictxt,'A','I',9,1,DESC_Y,9)
     call pdger(A%nrow,A%ncol,AB(1),x,1,1,DESC_X,1,y,1,1,DESC_Y,1,A%p,1,1,DESC_A,ierr)
#endif     
   end subroutine mat_scalapack_dger

   !> \brief Cholesky factorization of an N-by-N real sym pos def Mat
   !> \autor Thomas Kjaergaard
   !> \date Feb, 2017
   subroutine mat_scalapack_chol(A)
     implicit none
     TYPE(Matrix), intent(INOUT) :: A
     INTEGER      :: DESC_A(9)
#ifdef VAR_SCALAPACK
     CALL PDM_SYNC(Job_chol,A) 
     call PDM_DSCINIT(DESC_A,A)
     call mat_scalapack_chol_aux(A,DESC_A)
#endif
   end subroutine mat_scalapack_chol

   subroutine mat_scalapack_chol_aux(A,DESC_A)
     implicit none
     TYPE(Matrix), intent(INOUT) :: A
     integer,intent(IN)          :: DESC_A(9)
     !
     integer :: INFO
#ifdef VAR_SCALAPACK
     !   Finds the Cholesky factorization of A 
     CALL PDPOTRF('U',A%nrow,A%p,1,1,DESC_A,INFO)
     IF(INFO.NE. 0)THEN
        print*,'INFO = ',INFO
        CALL LSQUIT('matop_scalapack mat_dpotrf_aux: PDPOTRF Failed',-1)
     ENDIF
#endif
   end subroutine mat_scalapack_chol_aux   

   !> \brief calculate the hadamard product for pdms
   !> \autor Patrick Ettenhuber
   !> \date May, 2012
   subroutine mat_scalapack_hmul(alpha,a,b,beta,c)
     implicit none
     TYPE(Matrix), intent(IN) :: a,b
     REAL(realk), INTENT(IN)  :: alpha,beta
     TYPE(Matrix), intent(inout):: c
     INTEGER      :: DESC_A(9),DESC_B(9),DESC_C(9)
     REAL(REALK)  :: AB(2)
     logical :: check
#ifdef VAR_SCALAPACK
     !check the sizes of the matrices
     check =  (((A%nrow/=B%nrow).or.(A%ncol/=B%ncol)).or.((B%nrow/=C%nrow).or.(B%ncol/=C%ncol)))
     if (check) then
       print *,"salapack hadamard prodcut (hmul), matrix sizes are not matching to each other"
       call lsquit("salapack hadamard prodcut (hmul), matrix sizes are not matching to each other", -1)
     endif
     CALL PDM_SYNC(Job_hmul,A,B,C) 
     AB(1)=alpha
     AB(2)=beta
     CALL DGEBS2D(SLGrid%ictxt,'A','I',2,1,AB,2)
     C%p=alpha*A%p*B%p+beta*C%p
#endif     
   end subroutine mat_scalapack_hmul

   subroutine mat_scalapack_hdiv(a,b,mu)
     implicit none
     TYPE(Matrix), intent(inout):: a
     TYPE(Matrix), intent(IN) :: b
     REAL(realk), INTENT(IN)  :: mu
     REAL(REALK)  :: AB(2), denom
     integer      :: i,j
#ifdef VAR_SCALAPACK
     CALL PDM_SYNC(Job_hdiv,A,B) 
     AB(1)=mu
     CALL DGEBS2D(SLGrid%ictxt,'A','I',2,1,AB,2)
     do j=1,A%localncol
      do i=1,A%localnrow
      denom = B%p(i,j) - mu
      if (denom.ne.0.0_realk) A%p(i,j) = A%p(i,j)/denom
      enddo
     enddo
#endif     
   end subroutine mat_scalapack_hdiv


   !> \brief matrix multiply with one diagonal matrix
   subroutine mat_scalapack_dmul(a,b,tb,alpha,beta,c)
     implicit none
     real(realk) :: a(:)
     TYPE(Matrix), intent(IN) :: b
     character, intent(in)    :: tb
     REAL(realk), INTENT(IN)  :: alpha, beta
     TYPE(Matrix), intent(inout):: c
     TYPE(Matrix) :: BT
     INTEGER      :: DESC_B(9),DESC_C(9),DESC_BT(9),a_dim,i,j,loc,glb,l,max_block_idx
     REAL(REALK)  :: AB(2),val
     CHARACTER    :: T(2)
     logical :: check
#ifdef VAR_SCALAPACK
     integer(kind=ls_mpik) :: zero
     zero=0

     !check the sizes of the matrices
     check = (((tb=='n').or.(tb=='N')).and.((B%nrow/=C%nrow).or.(B%ncol/=C%ncol)))
     check = check.or.(((tb=='t').or.(tb=='T')).and.((B%ncol/=C%nrow).or.(B%nrow/=C%ncol)))
     if (check) then
       print *,"salapack dmul, matrix sizes are not matching to each other with current transp"
       call lsquit("salapack dmul, matrix sizes are not matching to each other with current transp", -1)
     endif

     ! create storing matrix for transposition and dummy if not transposed
     if ((tb=='t').or.(tb=='T'))then
      call mat_scalapack_init(BT,C%nrow,C%ncol)
     else
      call mat_scalapack_init(BT,1,1)
     endif
     !synchronize the slaves
     CALL PDM_SYNC(Job_dmul,B,C,BT) 
     AB(1)=alpha
     AB(2)=beta
     T(1)=tb
     T(2)='X'
     CALL DGEBS2D(SLGrid%ictxt,'A','I',2,1,AB,2)
     CALL SGEBS2D(SLGrid%ictxt,'A','I',2,1,T,2)
     !CALL DGEBS2D(SLGrid%ictxt,'A','I',B%nrow,1,a,B%nrow)
     call ls_mpibcast(a,B%nrow,infpar%master,SLGrid%comm)    
     !scale c if needed
     if (ABS(AB(2)) .LT. 1.0E-20_realk)THEN
        CALL LS_DZERO(C%p,C%localnrow*C%localncol)
     elseif ((C%localnrow*C%localncol.NE. 0) .and. (AB(2)/= 1.0E0_realk))THEN
        CALL DSCAL(C%localnrow*C%localncol,AB(2),C%p,1)
     endif

     !transpose in a halfway efficient way, thus it is recommended to rewrite the
     !code to avoid transpositions
     if ((tb=='t').or.(tb=='T')) then
       CALL PDM_DSCINIT(DESC_B,B)
       CALL PDM_DSCINIT(DESC_BT,BT)
       CALL PDTRAN(BT%nrow,BT%ncol,1.0E0_realk,B%p,1,1,DESC_B,&
           & 0.0E0_realk,BT%p,1,1,DESC_BT)
     endif
     ! calculate the multiplication locally

     !C(i,j) = C(i,j) 
     l=0
     do i=1,C%localnrow,BLOCK_SIZE
       if((l+1)*BLOCK_SIZE > C%localnrow)then
         max_block_idx = mod(C%localnrow,BLOCK_SIZE)
       else
         max_block_idx=BLOCK_SIZE
       endif
       do j=1,max_block_idx
         loc=l*BLOCK_SIZE + j
         glb=(l*SLGrid%nprow+SLGrid%myrow)*BLOCK_SIZE+j 
         if((T(1)=='n') .or. (T(1)=='N'))then
           CALL daxpy(C%localncol,a(glb)*AB(1),B%p(loc,1),B%localnrow,C%p(loc,1),C%localnrow)
         else if((T(1)=='t').or.(T(1)=='T')) then
           CALL daxpy(C%localncol,a(glb)*AB(1),BT%p(loc,1),BT%localnrow,C%p(loc,1),C%localnrow)
         endif
       enddo
       l=l+1
     enddo
     call mat_scalapack_free(BT)
#endif     
   end subroutine mat_scalapack_dmul

   
   !> \brief matrix multiply with one diagonal matrix
   subroutine mat_scalapack_vecmul(a,b,tb,alpha,beta,c)
     implicit none
     real(realk) :: a(:)
     TYPE(Matrix), intent(IN) :: b
     character, intent(in)    :: tb
     REAL(realk), INTENT(IN)  :: alpha, beta
     TYPE(Matrix), intent(inout):: c
     TYPE(Matrix) :: BT
     INTEGER      :: DESC_B(9),DESC_C(9),DESC_BT(9),a_dim,i,j,loc,glb,l,max_block_idx
     REAL(REALK)  :: AB(2),val
     CHARACTER    :: T(2)
     logical :: check
#ifdef VAR_SCALAPACK
     integer(kind=ls_mpik) :: zero
     zero=0

     !check the sizes of the matrices
     check = (((tb=='n').or.(tb=='N')).and.((B%nrow/=C%nrow).or.(B%ncol/=C%ncol)))
     check = check.or.(((tb=='t').or.(tb=='T')).and.((B%ncol/=C%nrow).or.(B%nrow/=C%ncol)))
     if (check) then
       print *,"salapack dmul, matrix sizes are not matching to each other with current transp"
       call lsquit("salapack dmul, matrix sizes are not matching to each other with current transp", -1)
     endif

     ! create storing matrix for transposition and dummy if not transposed
     if ((tb=='t').or.(tb=='T'))then
      call mat_scalapack_init(BT,C%nrow,C%ncol)
     else
      call mat_scalapack_init(BT,1,1)
     endif
     !synchronize the slaves
     CALL PDM_SYNC(Job_vecmul,B,C,BT) 
     AB(1)=alpha
     AB(2)=beta
     T(1)=tb
     T(2)='X'
     CALL DGEBS2D(SLGrid%ictxt,'A','I',2,1,AB,2)
     CALL SGEBS2D(SLGrid%ictxt,'A','I',2,1,T,2)
     !CALL DGEBS2D(SLGrid%ictxt,'A','I',B%nrow,1,a,B%nrow)
     call ls_mpibcast(a,B%nrow,infpar%master,SLGrid%comm)    
     !scale c if needed
     if (ABS(AB(2)) .LT. 1.0E-20_realk)THEN
        CALL LS_DZERO(C%p,C%localnrow*C%localncol)
     elseif ((C%localnrow*C%localncol.NE. 0) .and. (AB(2)/= 1.0E0_realk))THEN
        CALL DSCAL(C%localnrow*C%localncol,AB(2),C%p,1)
     endif

     !transpose in a halfway efficient way, thus it is recommended to rewrite the
     !code to avoid transpositions
     if ((tb=='t').or.(tb=='T')) then
       CALL PDM_DSCINIT(DESC_B,B)
       CALL PDM_DSCINIT(DESC_BT,BT)
       CALL PDTRAN(BT%nrow,BT%ncol,1.0E0_realk,B%p,1,1,DESC_B,&
           & 0.0E0_realk,BT%p,1,1,DESC_BT)
     endif
     ! calculate the multiplication locally

     !C(i,j) = C(i,j) + A(i)*B(i,j)
     if((T(1)=='n') .or. (T(1)=='N'))then
        call scalapack_vecmul(A,C,B,AB(1))
     else
        call scalapack_vecmul(A,C,BT,AB(1))
     endif
     call mat_scalapack_free(BT)

#endif     
   end subroutine mat_scalapack_vecmul

   subroutine scalapack_vecmul(A,C,B,alpha)
     implicit none
     real(realk) :: a(:)
     TYPE(Matrix), intent(IN) :: b
     TYPE(Matrix), intent(inout):: c
     REAL(REALK)  :: alpha
#ifdef VAR_SCALAPACK
     !
     INTEGER :: a_dim,i,j,locI,glb,l,max_block_idx
     INTEGER :: lk,k,max_block_jdx,jk,locJ,offsetlocI,glboff
     
     lk=0
     do k=1,C%localncol,BLOCK_SIZE
        if((lk+1)*BLOCK_SIZE > C%localncol)then
           max_block_jdx = mod(C%localncol,BLOCK_SIZE)
        else
           max_block_jdx=BLOCK_SIZE
        endif
        do jk=1,max_block_jdx
           locJ=lk*BLOCK_SIZE + jk
           
           l=0
           do i=1,C%localnrow,BLOCK_SIZE
              if((l+1)*BLOCK_SIZE > C%localnrow)then
                 max_block_idx = mod(C%localnrow,BLOCK_SIZE)
              else
                 max_block_idx=BLOCK_SIZE
              endif
              
              offsetlocI=l*BLOCK_SIZE
              glboff = (l*SLGrid%nprow+SLGrid%myrow)*BLOCK_SIZE
              do j=1,max_block_idx
                 C%p(offsetlocI + j,locJ) = C%p(offsetlocI + j,locJ) + &
                      & a(glboff+j)*alpha*B%p(offsetlocI + j,locJ)
              enddo
              l=l+1
           enddo
        enddo
        lk=lk+1
     enddo
#endif
   end subroutine scalapack_vecmul

   subroutine mat_scalapack_orbspread_hesslin(HV,Rx,Ry,Rz,Q,QV,&
        & inptmpMx,inptmpMy,inptmpMz,&
        & diagRx,diagRy,diagRz,m,spread2,norb)
     implicit none
     Type(Matrix), intent(inout) :: Hv
     Type(Matrix), intent(in)  :: Q,QV,Rx,Ry,Rz,inptmpMx,inptmpMy,inptmpMz
     integer, intent(in)       :: m,norb
     real(realk), intent(in)   :: spread2(norb)
     real(realk), intent(in)   :: diagRx(norb)
     real(realk), intent(in)   :: diagRy(norb)
     real(realk), intent(in)   :: diagRz(norb)
#ifdef VAR_SCALAPACK
     INTEGER      :: DESC_QV(9),DESC_QVT(9),DESC_inptmpMx(9),DESC_inptmpMxT(9)
     INTEGER      :: DESC_inptmpMy(9),DESC_inptmpMyT(9)
     INTEGER      :: DESC_inptmpMz(9),DESC_inptmpMzT(9)
     Type(Matrix)  :: QVT,inptmpMxT,inptmpMyT,inptmpMzT
     integer :: i
     real(realk)   :: TmpBuf(4*norb+1)
     real(realk),pointer :: diagQV(:),diagRVx(:),diagRVy(:),diagRVz(:)

     call mat_scalapack_init(QVT,Hv%nrow,Hv%ncol)
     call mat_scalapack_init(inptmpMxT,Hv%nrow,Hv%ncol)
     call mat_scalapack_init(inptmpMyT,Hv%nrow,Hv%ncol)
     call mat_scalapack_init(inptmpMzT,Hv%nrow,Hv%ncol)

     !synchronize the slaves
     CALL PDM_SYNC(Job_orbshesslin,Hv,Rx,Ry,Rz,Q,QV,QVT,&
          & inptmpMx,inptmpMy,inptmpMz,inptmpMxT,inptmpMyT,inptmpMzT)

     !Bcast info about diagRx,diagRy,diagRz,spread2
     call ls_mpibcast(norb,infpar%master,SLGrid%comm)    

     do i=1,norb
        TmpBuf(i) = diagRx(i)
     enddo
     do i=1,norb
        TmpBuf(norb+i) = diagRy(i)
     enddo
     do i=1,norb
        TmpBuf(2*norb+i) = diagRz(i)
     enddo
     do i=1,norb
        TmpBuf(3*norb+i) = spread2(i)
     enddo
     TmpBuf(4*norb+1) = m*1.0E0_realk

     call ls_mpibcast(TmpBuf,4*norb+1,infpar%master,SLGrid%comm)    

     !Transpose 4 matrices
     CALL PDM_DSCINIT(DESC_QV,QV)
     CALL PDM_DSCINIT(DESC_QVT,QVT)
     CALL PDTRAN(QVT%nrow,QVT%ncol,1.0E0_realk,QV%p,1,1,DESC_QV,&
          & 0.0E0_realk,QVT%p,1,1,DESC_QVT)

     CALL PDM_DSCINIT(DESC_inptmpMx,inptmpMx)
     CALL PDM_DSCINIT(DESC_inptmpMxT,inptmpMxT)
     CALL PDTRAN(inptmpMxT%nrow,inptmpMxT%ncol,1.0E0_realk,inptmpMx%p,1,1,DESC_inptmpMx,&
          & 0.0E0_realk,inptmpMxT%p,1,1,DESC_inptmpMxT)

     CALL PDM_DSCINIT(DESC_inptmpMy,inptmpMy)
     CALL PDM_DSCINIT(DESC_inptmpMyT,inptmpMyT)
     CALL PDTRAN(inptmpMyT%nrow,inptmpMyT%ncol,1.0E0_realk,inptmpMy%p,1,1,DESC_inptmpMy,&
          & 0.0E0_realk,inptmpMyT%p,1,1,DESC_inptmpMyT)

     CALL PDM_DSCINIT(DESC_inptmpMz,inptmpMz)
     CALL PDM_DSCINIT(DESC_inptmpMzT,inptmpMzT)
     CALL PDTRAN(inptmpMzT%nrow,inptmpMzT%ncol,1.0E0_realk,inptmpMz%p,1,1,DESC_inptmpMz,&
          & 0.0E0_realk,inptmpMzT%p,1,1,DESC_inptmpMzT)

     !Extract Diagonal 
     call mem_alloc(diagQV,norb)
     call mem_alloc(diagRVx,norb)
     call mem_alloc(diagRVy,norb)
     call mem_alloc(diagRVz,norb)
     diagQV = 0.0E0_realk     
     diagRVx = 0.0E0_realk     
     diagRVy = 0.0E0_realk     
     diagRVz = 0.0E0_realk     
     CALL PDLADIAG(QV%nrow,QV%p,1,1,DESC_QV, PLUGIN_EXTRACT, diagQV)
     CALL PDLADIAG(inptmpMx%nrow,inptmpMx%p,1,1,DESC_inptmpMx, PLUGIN_EXTRACT, diagRVx)
     CALL PDLADIAG(inptmpMy%nrow,inptmpMy%p,1,1,DESC_inptmpMy, PLUGIN_EXTRACT, diagRVy)
     CALL PDLADIAG(inptmpMz%nrow,inptmpMz%p,1,1,DESC_inptmpMz, PLUGIN_EXTRACT, diagRVz)
 
     call lsmpi_allreduce(diagQV,norb,SLGrid%comm)
     call lsmpi_allreduce(diagRVx,norb,SLGrid%comm)
     call lsmpi_allreduce(diagRVy,norb,SLGrid%comm)
     call lsmpi_allreduce(diagRVz,norb,SLGrid%comm)

     !Calculate the linear transformation
     call scalapack_orbspread_hesslin(HV,Rx,Ry,Rz,Q,QV,QVT,&
        & inptmpMx,inptmpMy,inptmpMz,&
        & inptmpMxT,inptmpMyT,inptmpMzT,&
        & diagRx,diagRy,diagRz,m,spread2,norb,&
        & diagQV,diagRVx,diagRVy,diagRVz)
     
     call mem_dealloc(diagQV)
     call mem_dealloc(diagRVx)
     call mem_dealloc(diagRVy)
     call mem_dealloc(diagRVz)

     call mat_scalapack_free(QVT)
     call mat_scalapack_free(inptmpMxT)
     call mat_scalapack_free(inptmpMyT)
     call mat_scalapack_free(inptmpMzT)
#endif     

   end subroutine mat_scalapack_orbspread_hesslin

   subroutine scalapack_orbspread_hesslin(HV,Rx,Ry,Rz,Q,QV,QVT,&
        & inptmpMx,inptmpMy,inptmpMz,&
        & inptmpMxT,inptmpMyT,inptmpMzT,&
        & diagRx,diagRy,diagRz,m,spread2,norb,&
        & diagQV,diagRVx,diagRVy,diagRVz)
     implicit none
     Type(Matrix), intent(inout) :: Hv
     Type(Matrix), intent(in)  :: Q,QV,Rx,Ry,Rz,inptmpMx,inptmpMy,inptmpMz
     Type(Matrix), intent(in)  :: QVT,inptmpMxT,inptmpMyT,inptmpMzT
     integer, intent(in)       :: m,norb
     real(realk), intent(in)   :: spread2(norb), diagQV(norb)
     real(realk), intent(in)   :: diagRx(norb),diagRVx(norb)
     real(realk), intent(in)   :: diagRy(norb),diagRVy(norb)
     real(realk), intent(in)   :: diagRz(norb),diagRVz(norb)
#ifdef VAR_SCALAPACK
     real(realk)  :: tmp1(HV%localnrow),tmp2(HV%localnrow)
     real(realk)  :: tmp3(HV%localnrow),tmp4(HV%localnrow)
     real(realk)  :: tmp5(HV%localnrow),tmp6(HV%localnrow)
     real(realk)  :: tmp7(HV%localnrow),tmp8(HV%localnrow)
     !
     INTEGER :: a_dim,i,j,locI,glb,l,max_block_idx
     INTEGER :: lk,k,max_block_jdx,jk,locJ,offsetlocI,glboff

     !only build the parts needed
     
     l=0
     do i=1,HV%localnrow,BLOCK_SIZE
        if((l+1)*BLOCK_SIZE > HV%localnrow)then
           max_block_idx = mod(HV%localnrow,BLOCK_SIZE)
        else
           max_block_idx=BLOCK_SIZE
        endif
        
        offsetlocI=l*BLOCK_SIZE
        glboff = (l*SLGrid%nprow+SLGrid%myrow)*BLOCK_SIZE
        !$OMP PARALLEL DO PRIVATE(J) DEFAULT(SHARED)
        do j=1,max_block_idx
           
           tmp1(offsetlocI + j) = 8E0_realk*m*(m-1)*diagRx(glboff+j)*diagQV(glboff+j)*(spread2(glboff+j)**(m-2))&
                &  -16E0_realk*m*(m-1)*diagRx(glboff+j)*diagRx(glboff+j)*&
                & diagRVx(glboff+j)*(spread2(glboff+j)**(m-2))&
                &  -16E0_realk*m*(m-1)*diagRy(glboff+j)*diagRx(glboff+j)*&
                & diagRVy(glboff+j)*(spread2(glboff+j)**(m-2))&
                &  -16E0_realk*m*(m-1)*diagRz(glboff+j)*diagRx(glboff+j)*&
                & diagRVz(glboff+j)*(spread2(glboff+j)**(m-2))&         
                & + 8E0_realk*m*diagRVx(glboff+j)*(spread2(glboff+j)**(m-1))
           
           tmp2(offsetlocI + j) = 8E0_realk*m*(m-1)*diagRy(glboff+j)*diagQV(glboff+j)*(spread2(glboff+j)**(m-2))&
                &  -16E0_realk*m*(m-1)*diagRx(glboff+j)*diagRy(glboff+j)*&
                & diagRVx(glboff+j)*(spread2(glboff+j)**(m-2))&
                &  -16E0_realk*m*(m-1)*diagRy(glboff+j)*diagRy(glboff+j)*&
                & diagRVy(glboff+j)*(spread2(glboff+j)**(m-2))&
                &  -16E0_realk*m*(m-1)*diagRz(glboff+j)*diagRy(glboff+j)*&
                & diagRVz(glboff+j)*(spread2(glboff+j)**(m-2))&
                & + 8E0_realk*m*diagRVy(glboff+j)*(spread2(glboff+j)**(m-1))
           
           tmp3(offsetlocI + j) = 8E0_realk*m*(m-1)*diagRz(glboff+j)*diagQV(glboff+j)*(spread2(glboff+j)**(m-2))&
                &  -16E0_realk*m*(m-1)*diagRx(glboff+j)*diagRz(glboff+j)*&
                & diagRVx(glboff+j)*(spread2(glboff+j)**(m-2))&
                &  -16E0_realk*m*(m-1)*diagRy(glboff+j)*diagRz(glboff+j)*&
                & diagRVy(glboff+j)*(spread2(glboff+j)**(m-2))&
                &  -16E0_realk*m*(m-1)*diagRz(glboff+j)*diagRz(glboff+j)*&
                & diagRVz(glboff+j)*(spread2(glboff+j)**(m-2))&
                & + 8E0_realk*m*diagRVz(glboff+j)*(spread2(glboff+j)**(m-1))
           
           tmp4(offsetlocI + j) = 4E0_realk*m*diagRx(glboff+j)*(spread2(glboff+j)**(m-1))
           tmp5(offsetlocI + j) = 4E0_realk*m*diagRy(glboff+j)*(spread2(glboff+j)**(m-1))
           tmp6(offsetlocI + j) = 4E0_realk*m*diagRz(glboff+j)*(spread2(glboff+j)**(m-1))
           
           tmp7(offsetlocI + j) = - 4E0_realk*m*(m-1)*diagQV(glboff+j)*(spread2(glboff+j)**(m-2)) &
                &    + 8E0_realk*m*(m-1)*diagRx(glboff+j)*diagRVx(glboff+j)*(spread2(glboff+j)**(m-2))&
                &    + 8E0_realk*m*(m-1)*diagRy(glboff+j)*diagRVy(glboff+j)*(spread2(glboff+j)**(m-2))&
                &    + 8E0_realk*m*(m-1)*diagRz(glboff+j)*diagRVz(glboff+j)*(spread2(glboff+j)**(m-2))
           tmp8(offsetlocI + j) = -2E0_realk*m*(spread2(glboff+j)**(m-1))
        enddo
        !$OMP END PARALLEL DO
     enddo
     
     lk=0
     do k=1,HV%localncol,BLOCK_SIZE
        if((lk+1)*BLOCK_SIZE > HV%localncol)then
           max_block_jdx = mod(HV%localncol,BLOCK_SIZE)
        else
           max_block_jdx=BLOCK_SIZE
        endif
        
        l=0
        do i=1,HV%localnrow,BLOCK_SIZE
           if((l+1)*BLOCK_SIZE > HV%localnrow)then
              max_block_idx = mod(HV%localnrow,BLOCK_SIZE)
           else
              max_block_idx=BLOCK_SIZE
           endif
              
           offsetlocI=l*BLOCK_SIZE
           glboff = (l*SLGrid%nprow+SLGrid%myrow)*BLOCK_SIZE
           !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(jk,locJ,j) 
           do jk=1,max_block_jdx
              locJ=lk*BLOCK_SIZE + jk
              do j=1,max_block_idx
                 Hv%p(offsetlocI + j,locJ) = &
                      & + tmp1(offsetlocI+j)*Rx%p(offsetlocI + j,locJ) &
                      & + tmp2(offsetlocI+j)*Ry%p(offsetlocI + j,locJ) &
                      & + tmp3(offsetlocI+j)*Rz%p(offsetlocI + j,locJ) &
                      & + tmp4(offsetlocI+j)*inptmpMx%p(offsetlocI + j,locJ) &
                      & + tmp5(offsetlocI+j)*inptmpMy%p(offsetlocI + j,locJ) &
                      & + tmp6(offsetlocI+j)*inptmpMz%p(offsetlocI + j,locJ) &
                      & + tmp4(offsetlocI+j)*inptmpMxT%p(offsetlocI + j,locJ) &
                      & + tmp5(offsetlocI+j)*inptmpMyT%p(offsetlocI + j,locJ) &
                      & + tmp6(offsetlocI+j)*inptmpMzT%p(offsetlocI + j,locJ) &
                      & + tmp7(offsetlocI+j)*Q%p(offsetlocI + j,locJ) &
                      & + tmp8(offsetlocI+j)*QV%p(offsetlocI + j,locJ) &
                      & + tmp8(offsetlocI+j)*QVT%p(offsetlocI + j,locJ) 
              enddo
           enddo
           !$OMP END PARALLEL DO
           l=l+1
        enddo
        lk=lk+1
     enddo
#endif
   end subroutine scalapack_orbspread_hesslin
   
!> \brief See mat_tr in mat-operations.f90
  function mat_scalapack_tr(A)
     implicit none
     TYPE(Matrix), intent(IN) :: A
     REAL(realk) :: mat_scalapack_tr 
     INTEGER      :: DESC_A(9),I
#ifdef VAR_SCALAPACK
     REAL(REALK)      :: PDLATRA, OUTP
     EXTERNAL     :: PDLATRA

     CALL PDM_SYNC(Job_trace,A)
     CALL PDM_DSCINIT(DESC_A,A)
     mat_scalapack_tr = PDLATRA(A%nrow,A%p,1,1,DESC_A)
#else
     mat_scalapack_tr = 0
#endif
   end function mat_scalapack_tr

!> \brief See mat_trAB in mat-operations.f90
  function mat_scalapack_trAB(A,B)
     implicit none
     TYPE(Matrix), intent(IN) :: A,B
     TYPE(Matrix) :: BT
     REAL(realk)  :: mat_scalapack_trAB 
     CALL mat_scalapack_init(BT,A%ncol,A%nrow)
     CALL mat_scalapack_trans(B,BT)
     mat_scalapack_trAB = mat_scalapack_DOTPRODUCT(A,BT)
     CALL mat_scalapack_free(BT)
   end function mat_scalapack_trAB

!> \brief See mat_dotproduct in mat-operations.f90
  function mat_scalapack_dotproduct(A,B)
     implicit none
     TYPE(Matrix), intent(IN) :: A,B
     REAL(REALK) :: mat_scalapack_dotproduct
     real(realk) :: DOT
     real(realk), external :: ddot
     DOT = 0.0E0_realk
#ifdef VAR_SCALAPACK
     CALL PDM_SYNC(Job_dotproduct,A,B)
     IF (A%localnrow*A%localncol.NE. 0) THEN
        DOT = DDOT(A%localnrow*A%localncol,A%p,1, B%p,1)
     ENDIF
     CALL DGSUM2D(SLGrid%ictxt,'A','I',1,1,DOT,1,0,0)
#endif
     mat_scalapack_dotproduct = DOT
   end function mat_scalapack_dotproduct

!> \brief See mat_trAB in mat-operations.f90
  function mat_scalapack_sqnorm2(A)
     implicit none
     TYPE(Matrix), intent(IN) :: A
     REAL(realk)  :: mat_scalapack_sqnorm2
     mat_scalapack_sqnorm2 = mat_scalapack_DOTPRODUCT(A,A)
   end function mat_scalapack_sqnorm2

!> \brief See mat_trAB in mat-operations.f90
  function mat_scalapack_outdia_sqnorm2(A)
     implicit none
     TYPE(Matrix), intent(IN) :: A
     REAL(realk)  :: mat_scalapack_outdia_sqnorm2
     !
     INTEGER      :: DESC_A(9), i,j,li,lj,lpi,lpj
     REAL(realk)  :: TR2(1)
#ifdef VAR_SCALAPACK
     CALL PDM_SYNC(Job_outdia_sqnrm2,A)
     CALL PDM_DSCINIT(DESC_A,A)
     TR2=0.0E0_realk
     CALL PDLADIAG(A%nrow,A%p,1,1,DESC_A,PLUGIN_SQ2,TR2)
     CALL DGSUM2D( SLGrid%ictxt,'A','I',1,1,TR2,1,0,0)
     mat_scalapack_outdia_sqnorm2 = mat_scalapack_sqnorm2(A) - TR2(1)
#else
     mat_scalapack_outdia_sqnorm2 = 0
#endif
   end function mat_scalapack_outdia_sqnorm2

  !> \brief See mat_abs_max_elms in mat-operations.f90
  subroutine mat_scalapack_abs_max_elm(A,val)
     implicit none
     TYPE(Matrix), INTENT(IN)    :: A
     real(realk),intent(inout)   :: val
     !
     INTEGER      :: DESC_A(9), i,j
     REAL(REALK)  :: MAXA
#ifdef VAR_SCALAPACK

     CALL PDM_SYNC(Job_absmax,A)
     val=0.0E0_realk
     !max localy
     DO j=1,A%localncol
        DO i=1,A%localnrow
           val = MAX(val,ABS(A%p(i,j)))
        ENDDO
     ENDDO
     CALL lsmpi_max_realk_reduction(val,infpar%master,scalapack_comm)
#endif
   end subroutine mat_scalapack_abs_max_elm

  !> \brief See mat_max_elms in mat-operations.f90
  subroutine mat_scalapack_max_elm(A,val,pos)
     implicit none
     TYPE(Matrix), INTENT(IN)    :: A
     real(realk),intent(inout)     :: val
     integer, intent(inout)        :: pos(2)
     !
     real(realk), allocatable    :: vals(:)
     integer(kind=ls_mpik), allocatable        :: poss(:)
     INTEGER      :: DESC_A(9), i,j
     REAL(REALK)  :: MAXA
     !mpi stuff:
     integer(kind=ls_mpik) :: ierr, comm, one,two,zero,pos_mpi(2)
     pos=0
#ifdef VAR_SCALAPACK
     one=1
     two=2
     zero=0

     CALL PDM_SYNC(Job_max,A)

     val=-huge(0.0)

     !max localy
     DO j=1,A%localncol
        DO i=1,A%localnrow
           if (A%p(i,j) > val) then
              val = A%p(i,j)
              pos_mpi(1)=i; pos_mpi(2)=j
           endif
        ENDDO
     ENDDO

     !convert local positions into global positions
     pos_mpi(1) = indxl2g(pos_mpi(1),BLOCK_SIZE,SLGrid%myrow,zero,SLGrid%nprow)
     pos_mpi(2) = indxl2g(pos_mpi(2),BLOCK_SIZE,SLGrid%mycol,zero,SLGrid%npcol)

     !allocate space
     allocate(vals(SLGrid%nprocs),poss(2*SLGrid%nprocs))
 
     !gather local max values and ther position
     call MPI_GATHER(val,one,MPI_DOUBLE_PRECISION,vals,one,MPI_DOUBLE_PRECISION,zero,SLGrid%comm,ierr)
     call MPI_GATHER(pos_mpi,two,MPI_INTEGER,poss,two,MPI_INTEGER,zero,SLGrid%comm,ierr)

     !find max element
     val=-huge(0.0)
     do i=1,SLGrid%nprocs
       if (vals(i) > val) then
          val = vals(i)
          pos_mpi = poss((i*2) -1: i*2);
       endif
     enddo
     
     !free arrays
     deallocate(vals,poss)
     pos=pos_mpi

#endif
   end subroutine mat_scalapack_max_elm

  subroutine mat_scalapack_min_elm(A,val,pos)
     implicit none
     TYPE(Matrix), INTENT(IN)    :: A
     real(realk),intent(inout)     :: val
     integer, intent(inout)        :: pos(2)
     !
     real(realk), allocatable    :: vals(:)
     integer(kind=ls_mpik), allocatable :: poss(:)
     INTEGER      :: DESC_A(9), i,j
     REAL(REALK)  :: MAXA
     integer(kind=ls_mpik) :: ierr, comm, one,two,zero,pos_mpi(2)
     pos=0
#ifdef VAR_SCALAPACK
     one=1
     two=2
     zero=0

     CALL PDM_SYNC(Job_min,A)

     val=huge(0.0)
     pos_mpi = 0
     !min localy
     DO j=1,A%localncol
        DO i=1,A%localnrow
           if (A%p(i,j) .LT. val) then
              val = A%p(i,j)
              pos_mpi(1)=i; pos_mpi(2)=j
           endif
        ENDDO
     ENDDO
     !convert local positions into global positions
     pos_mpi(1) = indxl2g(pos_mpi(1),BLOCK_SIZE,SLGrid%myrow,zero,SLGrid%nprow)
     pos_mpi(2) = indxl2g(pos_mpi(2),BLOCK_SIZE,SLGrid%mycol,zero,SLGrid%npcol)

     !allocate space
     allocate(vals(SLGrid%nprocs),poss(2*SLGrid%nprocs))
     vals = huge(0.0)
     poss = 0

     !gather local max values and ther position
     call MPI_GATHER(val,one,MPI_DOUBLE_PRECISION,vals,one,MPI_DOUBLE_PRECISION,zero,SLGrid%comm,ierr)
     call MPI_GATHER(pos_mpi,two,MPI_INTEGER,poss,two,MPI_INTEGER,zero,SLGrid%comm,ierr)

     !find max element
     val=huge(0.0)
     do i=1,SLGrid%nprocs
       if (vals(i) < val) then
          val = vals(i)
          pos_mpi = poss((i*2) -1: i*2);
       endif
     enddo
     
     !free arrays
     deallocate(vals,poss)
     pos=pos_mpi

#endif
   end subroutine mat_scalapack_min_elm


  !> \brief See mat_max_diag_elm in mat-operations.f90
  subroutine mat_scalapack_max_diag_elm(A,pos,val)
     implicit none
     TYPE(Matrix), INTENT(IN)    :: A
     real(realk),intent(inout)   :: val
     integer,intent(inout)       :: pos
     !
     INTEGER      :: DESC_A(9),i,j
     REAL(REALK)  :: MAXA(1)
#ifdef VAR_SCALAPACK

     CALL PDM_SYNC(Job_maxdiag,A)

     CALL PDM_DSCINIT(DESC_A,A)
     
     CALL PDLADIAG(A%nrow,A%p,1,1,DESC_A,PLUGIN_MAX,MAXA)
     val=MAXA(1)
     CALL lsmpi_max_realk_reduction(val,infpar%master,scalapack_comm)
     pos = 0
#endif
   end subroutine mat_scalapack_max_diag_elm

  !> \brief See mat_extract_diagonal in mat-operations.f90
  subroutine mat_scalapack_extract_diagonal(diag_a,A)
     implicit none
     type(Matrix), intent(in)   :: A
     real(realk), intent(inout) :: diag_a(A%nrow)
     INTEGER :: DESC_A(9)
     !
#ifdef VAR_SCALAPACK
     CALL PDM_SYNC(Job_extract_diag,A)
     CALL PDM_DSCINIT(DESC_A, A)
     diag_a = 0.0E0_realk     
     CALL PDLADIAG(A%nrow,A%p,1,1,DESC_A, PLUGIN_EXTRACT, diag_a)
     CALL DGSUM2D(SLGrid%ictxt, 'A', 'I', A%nrow, 1, diag_a, A%nrow, 0,0)
#endif
   end subroutine mat_scalapack_extract_diagonal

  !> \brief See mat_add_to_diagonal in mat-operations.f90
  subroutine mat_scalapack_add_to_diagonal(diag_a,A)
     implicit none
     type(Matrix), intent(inout)   :: A
     real(realk), intent(in) :: diag_a(A%nrow)
     INTEGER :: DESC_A(9)
     !
#ifdef VAR_SCALAPACK
     CALL PDM_SYNC(Job_add_to_diag,A)
     CALL PDM_DSCINIT(DESC_A, A)
     call ls_mpibcast(diag_a,A%nrow,infpar%master,scalapack_comm)
     CALL PDLADIAG(A%nrow,A%p,1,1,DESC_A, PLUGIN_ADD2, diag_a)
#endif
   end subroutine mat_scalapack_add_to_diagonal


  !> \brief See mat_add_identity in mat-operations.f90
  !> A = alpha*I + beta*B
  subroutine mat_scalapack_add_identity(alpha, beta, B, A)
    implicit none
    TYPE(Matrix), intent(IN) :: B
    REAL(realk), INTENT(IN)  :: alpha, beta
    TYPE(Matrix)             :: A
    !
    INTEGER      :: DESC_A(DLEN_)
    REAL(realk)      :: AL(2)
#ifdef VAR_SCALAPACK

    IF(beta.EQ. 0E0_realk)then
       call mat_scalapack_zero(A)
    ELSE
       call mat_scalapack_copy(beta,B,A)
    ENDIF
    IF(alpha.NE. 0E0_realk)THEN
       CALL PDM_SYNC(Job_add_identity,A)
       CALL PDM_DSCINIT(DESC_A,A)
       AL(1) = ALPHA
       CALL DGEBS2D(SLGrid%ictxt,'A','I',2,1,AL,2)
       CALL PDLADIAG(A%nrow,A%p,1,1,DESC_A,PLUGIN_ADD,AL)
    ENDIF
#endif
  end subroutine mat_scalapack_add_identity

  !> \brief See mat_zero in mat-operations.f90
  subroutine mat_scalapack_zero(A)
    implicit none
    TYPE(Matrix) :: A
#ifdef VAR_SCALAPACK
    CALL PDM_SET(A,0.0E0_realk,0.0E0_realk)
#endif
  end subroutine mat_scalapack_zero

  !> \brief See mat_diag_f in mat-operations.f90
  subroutine mat_scalapack_diag_f(A,B,eival,C)
    !solves AC = eBC   (A=F, B=S)
    implicit none
    TYPE(Matrix), intent(IN)  :: A,B
    type(matrix)              :: C          !output
    real(realk),intent(INOUT) :: eival(:) !output
    !
    real(realk),pointer :: WORK(:),GAP(:)
    integer,pointer :: IWORK(:),IFAIL(:),ICLUSTR(:)
    real(realk) :: ABSTOL,ORFAC,DDUMMY
    integer :: LWORK,LIWORK,INFO,IDUMMY,DESC_A(9),DESC_B(9),DESC_C(9)
    integer :: neigenvalues,neigenvectors
#ifdef VAR_SCALAPACK
    REAL(REALK),EXTERNAL :: PDLAMCH

    CALL PDM_SYNC(Job_diag_f,A,B,C)

    CALL PDM_DSCINIT(DESC_A,A)
    CALL PDM_DSCINIT(DESC_B,B)
    CALL PDM_DSCINIT(DESC_C,C)

    call mat_scalapack_diag_f_aux(A,B,eival,C,DESC_A,DESC_B,DESC_C)
#endif
  end subroutine mat_scalapack_diag_f

  subroutine mat_scalapack_diag_f_aux(A,B,eival,C,DESC_A,DESC_B,DESC_C)
    !solves AC = eBC   (A=F, B=S)
    implicit none
    TYPE(Matrix), intent(IN)  :: A,B
    type(matrix)              :: C          !output
    real(realk),intent(INOUT) :: eival(:) !output
    integer,intent(IN) :: DESC_A(9),DESC_B(9),DESC_C(9)
    !
    real(realk),pointer :: WORK(:),GAP(:),Atmp(:,:),Btmp(:,:)
    integer,pointer :: IWORK(:),IFAIL(:),ICLUSTR(:)
    real(realk) :: ABSTOL,ORFAC,DDUMMY
    integer :: LWORK,LIWORK,INFO,IDUMMY,LWORK_SAVE
    integer :: neigenvalues,neigenvectors,LIWORK_SAVE
!    INTEGER :: NUMROC
#ifdef VAR_SCALAPACK
!    INTEGER            ICEIL
!    EXTERNAL           ICEIL
    REAL(REALK),EXTERNAL :: PDLAMCH
!    EXTERNAL NUMROC

    call mem_alloc(WORK,10)
    call mem_alloc(iWORK,10)
    call mem_alloc(iFAIL,A%nrow)
    call mem_alloc(iCLUSTR,2*SLgrid%nprow*SLgrid%npcol)
    call mem_alloc(GAP,SLgrid%nprow*SLgrid%npcol)
    DDUMMY=0E0_realk
    IDUMMY=0
    ORFAC=1.0E-3_realk
    ABSTOL = PDLAMCH(SLGrid%ictxt, 'U')
    LWORK = -1  !A workspace query is assumed
    LIWORK = -1 !A workspace query is assumed
    CALL PDSYGVX(1,'V','A','L',A%nrow,A%p,1,1,DESC_A,&
               & B%p,1,1,DESC_B,DDUMMY,DDUMMY,IDUMMY,IDUMMY,&
               & ABSTOL,neigenvalues,neigenvectors,eival,&
               & ORFAC,C%p,1,1,DESC_C,WORK,LWORK,IWORK,LIWORK,&
               & ifail,iclustr,gap,INFO)
    IF(INFO.NE. 0)THEN
       CALL LSQUIT('matop_scalapack mat_diag_f: PDSYGVX Failed A ',-1)
    ENDIF
    LWORK  = MAX(INT(WORK(1)),5)
    LIWORK = MAX(IWORK(1),5)
    LWORK_SAVE  = LWORK
    LIWORK_SAVE = LIWORK
    call mem_dealloc(WORK)
    call mem_dealloc(IWORK)
    call mem_alloc(WORK,LWORK)
    call mem_alloc(IWORK,LIWORK)

    call mem_alloc(Atmp,size(A%p,1),size(A%p,2))
    call mem_alloc(Btmp,size(B%p,1),size(B%p,2))
    Atmp = A%p
    Btmp = B%p

    CALL PDSYGVX(1,'V','A','L',A%nrow,Atmp,1,1,DESC_A,&
               & Btmp,1,1,DESC_B,DDUMMY,DDUMMY,IDUMMY,IDUMMY,&
               & ABSTOL,neigenvalues,neigenvectors,eival,&
               & ORFAC,C%p,1,1,DESC_C,WORK,LWORK,IWORK,LIWORK,&
               & ifail,iclustr,gap,INFO)
    call mem_dealloc(WORK)
    call mem_dealloc(IWORK)
    
    IF(INFO.NE. 0)THEN
#ifndef VAR_PDSYGVX_SAFE
       IF (MOD(INFO/2,2).NE.0)  THEN
         ! Unless VAR_PDSYGVX_SAFE is provided at build-time, we allow
         ! the eigenvalues to not be fulle reorthonormalize
         !
         ! eigenvectors corresponding to one or more clusters of 
         ! eigenvalues could not be reorthogonalized because of 
         ! insufficient workspace. The indices of the clusters 
         ! are stored in the array ICLUSTR.         
         !
         print*,'WARNING: ignoring lack of orthogonal eigenvectors from PDSYGVX. ', &
     &          'Safe but slow version activated with -DVAR_PDSYGVX_SAFE.'

         INFO = 0

       ENDIF
#else
       ! For VAR_PDSYGVX_SAFE we increase the workarray and try again.
       ! By default this option is turned off, because its application
       ! is typically slower than a serial run, and because strick
       ! reorthogonalization does not typically influence the result in 
       ! any way. If you would still like to confirm this, activate 
       ! VAR_PDSYGVX_SAFE, to go for the slow and safe option
       !
       print*,'PDSYGVX Failed: Increasing WorkArray INFO',INFO
       INFO = 0 
       !For PDSYGVX, the computed eigenvectors may not be orthogonal 
       !if the minimum workspace is supplied and ortol is too small; 
       !therefore, if you want to guarantee orthogonality 
       !(at the cost of potentially compromising performance), 
       !you should add the following to lwork: (clustersize-1)(n)
       !where clustersize is the number of eigenvalues in the largest cluster
       !, where a cluster is defined as a set of close eigenvalues: 
       !       LWORK  = LWORK + A%nrow*A%nrow
       Atmp = A%p
       Btmp = B%p

       LWORK  = LWORK_SAVE + A%nrow*A%nrow
       LIWORK = LIWORK_SAVE
       call mem_alloc(WORK,LWORK)
       call mem_alloc(IWORK,LIWORK)
       CALL PDSYGVX(1,'V','A','L',A%nrow,Atmp,1,1,DESC_A,&
            & Btmp,1,1,DESC_B,DDUMMY,DDUMMY,IDUMMY,IDUMMY,&
            & ABSTOL,neigenvalues,neigenvectors,eival,&
            & ORFAC,C%p,1,1,DESC_C,WORK,LWORK,IWORK,LIWORK,&
            & ifail,iclustr,gap,INFO)
       call mem_dealloc(WORK)
       call mem_dealloc(IWORK)
#endif
    ENDIF
    IF(INFO.NE. 0)THEN
       print*,'PDSYGVX Failed: INFO',INFO
       IF(INFO.GT. 0)THEN
          IF(MOD(INFO,2).NE. 0)THEN
             print*,'one or more eigenvectors failed to converge.'
             print*,'Their indices are stored in IFAIL.'
          ELSEIF(MOD(INFO/2,2).NE. 0)THEN
             print*,'eigenvectors corresponding to one or more clusters of eigenvalues'
             print*,'could not be reorthogonalized because of insufficient workspace.'
             print*,'The indices of the clusters are stored in the array ICLUSTR.'
          ELSEIF(MOD(INFO/4,2).NE. 0)then
             print*,'space limit prevented PDSYGVX from computing all of' 
             print*,'the eigenvectors between VL and VU. The number of eigenvectors'
             print*,'computed is returned in NZ.'
          ELSEIF(MOD(INFO/8,2).NE. 0)Then 
             print*,'PDSTEBZ failed to compute eigenvalues.'
          ELSEIF(MOD(INFO/16,2).NE. 0)then 
             print*,'B was not positive definite.'  
             print*,'IFAIL(1) indicates the order of'
             print*,'the smallest minor which is not positive definite.'
          ELSE
             print*,'Unknown reason'
          ENDIF
       ENDIF
       CALL LSQUIT('matop_scalapack mat_diag_f: PDSYGVX Failed B2 ',-1)
    ENDIF
    call mem_dealloc(Atmp)
    call mem_dealloc(Btmp)
    call mem_dealloc(IFAIL)
    call mem_dealloc(ICLUSTR)
    call mem_dealloc(GAP)
#endif
  end subroutine mat_scalapack_diag_f_aux

  !> \brief See mat_dsyev in mat-operations.f90
  subroutine mat_scalapack_dsyev(A,B,eival,ndim)
    !B will be eigenvectors and eival the eigenvalues  
    implicit none
    TYPE(Matrix), intent(IN)  :: A
    TYPE(Matrix), intent(INOUT)  :: B
    real(realk),intent(INOUT) :: eival(ndim) !output
    integer,intent(in) :: ndim
    !
    real(realk),pointer :: WORK(:),GAP(:)
    integer,pointer :: IWORK(:),IFAIL(:),ICLUSTR(:)
    real(realk) :: ABSTOL,ORFAC,DDUMMY
    integer :: LWORK,LIWORK,INFO,IDUMMY,DESC_A(9),DESC_B(9),DESC_C(9)
    integer :: neigenvalues,neigenvectors
#ifdef VAR_SCALAPACK
    REAL(REALK),EXTERNAL :: PDLAMCH

    CALL PDM_SYNC(Job_dsyev,A,B)
    CALL PDM_DSCINIT(DESC_A,A)
    CALL PDM_DSCINIT(DESC_B,B)
    call mat_scalapack_dsyev_aux(A,B,eival,ndim,DESC_A,DESC_B)
#endif
  end subroutine mat_scalapack_dsyev

  subroutine mat_scalapack_dsyev_aux(A,B,eival,ndim,DESC_A,DESC_B)
    !B will be eigenvectors and eival the eigenvalues  
    implicit none
    TYPE(Matrix), intent(IN)     :: A
    TYPE(Matrix), intent(INOUT)  :: B
    real(realk),intent(INOUT) :: eival(ndim) !output
    integer,intent(IN) :: DESC_A(9),DESC_B(9),ndim
    !
    real(realk),pointer :: WORK(:),Atmp(:,:)
    integer :: LWORK,INFO
#ifdef VAR_SCALAPACK
    REAL(REALK),EXTERNAL :: PDLAMCH

    call mem_alloc(WORK,10)
    LWORK = -1  !A workspace query is assumed
    CALL PDSYEV('V','U',A%nrow,A%p,1,1,DESC_A,&
               & eival,B%p,1,1,DESC_B,WORK,LWORK,INFO)
    IF(INFO.NE. 0)THEN
       CALL LSQUIT('matop_scalapack mat_dsyev: PDSYEV Failed A ',-1)
    ENDIF
    LWORK = MAX(INT(WORK(1)),5)
    call mem_dealloc(WORK)
    call mem_alloc(WORK,LWORK)
    call mem_alloc(Atmp,size(A%p,1),size(A%p,2))
    Atmp = A%p
    CALL PDSYEV('V','U',A%nrow,Atmp,1,1,DESC_A,&
               & eival,B%p,1,1,DESC_B,WORK,LWORK,INFO)
    call mem_dealloc(Atmp)
    IF(INFO.NE. 0)THEN
       print*,'INFO',INFO
       CALL LSQUIT('matop_scalapack mat_dsyev: PDSYEV Failed B',-1)
    ENDIF
    call mem_dealloc(WORK)
#endif
  end subroutine mat_scalapack_dsyev_aux

  !> \brief See mat_dsyevx in mat-operations.f90
  subroutine mat_scalapack_dsyevx(A,eival,ieig)
    !B will be eigenvectors and eival the eigenvalues  
    implicit none
    TYPE(Matrix), intent(INOUT)  :: A
    real(realk),intent(INOUT)    :: eival
    integer,intent(in)           :: ieig
    !
#ifdef VAR_SCALAPACK
    integer :: ndim
    integer :: DESC_A(9)

    CALL PDM_SYNC(Job_dsyevx,A)
    CALL PDM_DSCINIT(DESC_A,A)
    CALL ls_mpibcast(ieig,infpar%master,scalapack_comm)
    call mat_scalapack_dsyevx_aux(A,eival,ieig,DESC_A)
#endif
  end subroutine mat_scalapack_dsyevx

  subroutine mat_scalapack_dsyevx_aux(A,eival,ieig,DESC_A)
    !B will be eigenvectors and eival the eigenvalues  
    implicit none
    TYPE(Matrix), intent(INOUT) :: A
    real(realk),intent(INOUT)   :: eival
    integer,intent(IN) :: DESC_A(9),ieig
    !
#ifdef VAR_SCALAPACK
    real(realk),pointer :: choltemp(:),eivec(:)
    integer,pointer     :: icholtemp(:),IFAIL(:),ICLUSTR(:)
    integer             :: ndim,neig,info,VL,VU
    real(realk),pointer :: eivalTmp(:),GAP(:),Atmp(:,:)
    integer :: lwork,liwork


    ndim = A%nrow
    neig = 1
    VL = 0
    VU = 0
    lwork = -1   !A workspace query is assumed
    liwork = -1  !A workspace query is assumed
    call mem_alloc(choltemp,10)
    call mem_alloc(icholtemp,10)
    call mem_alloc(ifail,ndim)
    call mem_alloc(eivalTmp,ndim)
    call mem_alloc(eivec,ndim)
    call mem_alloc(GAP,ndim)
    call mem_alloc(ICLUSTR,ndim)
!   Inquire to get the size of lwork and liwork
    call mem_alloc(Atmp,size(A%p,1),size(A%p,2))
    Atmp = A%p
    call PDSYEVX('N', 'I', 'U', ndim, Atmp, 1, 1, DESC_A, VL, VU, ieig, ieig, &
       &  0.0E0_realk, neig, 0, eivalTmp, 0.0E0_realk, eivec, 1, 1, DESC_A, &
       &  choltemp, lwork, icholtemp, liwork, &
       &  IFAIL, ICLUSTR, GAP, INFO )
    call mem_dealloc(Atmp)
    lwork =  MAX(INT(choltemp(1)),5)
    liwork = MAX(icholtemp(1),5)
    call mem_dealloc(choltemp)
    call mem_dealloc(icholtemp)
    call mem_alloc(choltemp,lwork)
    call mem_alloc(icholtemp,liwork)
!   Actual calculation of the given eigenvalue
    call PDSYEVX('N', 'I', 'U', ndim, A%p, 1, 1, DESC_A, VL, VU, ieig, ieig, &
       &  0.0E0_realk, neig, 0, eivalTmp, 0.0E0_realk, eivec, 1, 1, DESC_A, &
       &  choltemp, lwork, icholtemp, liwork, &
       &  IFAIL, ICLUSTR, GAP, INFO )
    eival = eivalTmp(1)
    if(info.ne. 0) then
       print*,'mat_scalapack_dsyevx_aux: pdsyevx failed, info=',info
       call lsquit('mat_scalapack_dsyevx_aux: diagonalization failed.',-1)
    end if
    call mem_dealloc(choltemp)
    call mem_dealloc(icholtemp)
    call mem_dealloc(ifail)
    call mem_dealloc(eivalTmp)
    call mem_dealloc(eivec)
    call mem_dealloc(GAP)
    call mem_dealloc(ICLUSTR)
#endif
  end subroutine mat_scalapack_dsyevx_aux

  subroutine mat_scalapack_dgesvd(A,U,VT,nS,S)
    implicit none
    integer :: nS
    TYPE(Matrix), intent(INOUT) :: A,VT,U
    real(realk), intent(INOUT) :: S(nS)
#ifdef VAR_SCALAPACK
    integer :: DESC_A(9),DESC_U(9),DESC_VT(9)
    CALL PDM_SYNC(Job_dgesvd,A,U,VT)
    CALL PDM_DSCINIT(DESC_A,A)
    CALL PDM_DSCINIT(DESC_U,U)
    CALL PDM_DSCINIT(DESC_VT,VT)
    call mat_scalapack_dgesvd_aux(A,DESC_A,U,DESC_U,VT,DESC_VT,nS,S)
#endif
  end subroutine mat_scalapack_dgesvd

  subroutine mat_scalapack_dgesvd_aux(A,DESC_A,U,DESC_U,VT,DESC_VT,nS,S)
    implicit none
    integer :: nS
    TYPE(Matrix), intent(INOUT) :: A,VT,U
    real(realk), intent(INOUT) :: S(nS)
    integer :: DESC_A(9),DESC_U(9),DESC_VT(9)
#ifdef VAR_SCALAPACK
    !local
    integer :: LWORK,INFO
    real(realk),pointer :: WORK(:)
    ! PDGESVD computes the singular value decomposition (SVD) of an
    ! M-by-N matrix A, optionally computing the left and/or right
    ! singular vectors. The SVD is written as A = U * SIGMA * transpose(V)
    ! where SIGMA is an M-by-N matrix which is zero except for its
    ! min(M,N) diagonal elements, U is an M-by-M orthogonal matrix, and
    ! V is an N-by-N orthogonal matrix. The diagonal elements of SIGMA
    ! are the singular values of A and the columns of U and V are the
    ! corresponding right and left singular vectors, respectively. The
    ! singular values are returned in array S in decreasing order and
    ! only the first min(M,N) columns of U and rows of VT = V**T are
    ! computed.
    LWORK = -1  !workspace query
    call mem_alloc(WORK,5)
    call  PDGESVD('V','V',A%nrow,A%ncol,A%p,1,1,DESC_A,S,U%p,1,1,DESC_U,&
         &        VT%p,1,1,DESC_VT,WORK,LWORK,INFO)
    LWORK = MAX(NINT(WORK(1)),5)
    call mem_dealloc(WORK)
    call mem_alloc(WORK,LWORK)
    call  PDGESVD('V','V',A%nrow,A%ncol,A%p,1,1,DESC_A,S,U%p,1,1,DESC_U,&
         &        VT%p,1,1,DESC_VT,WORK,LWORK,INFO)
    call mem_dealloc(WORK)
#endif
  end subroutine mat_scalapack_dgesvd_aux

  !> \brief See mat_dpotrf in mat-operations.f90
  subroutine mat_scalapack_dpotrf(A)
    implicit none
    TYPE(Matrix), intent(INOUT) :: A
    !
    integer :: DESC_A(9)
#ifdef VAR_SCALAPACK

    CALL PDM_SYNC(Job_dpotrf,A)
    CALL PDM_DSCINIT(DESC_A,A)
    call mat_scalapack_dpotrf_aux(A,DESC_A)
#endif
  end subroutine mat_scalapack_dpotrf

  subroutine mat_scalapack_dpotrf_aux(A,DESC_A)
    !B will be eigenvectors and eival the eigenvalues  
    implicit none
    TYPE(Matrix), intent(INOUT) :: A
    integer,intent(IN)          :: DESC_A(9)
    !
    integer :: INFO
#ifdef VAR_SCALAPACK

!   Finds the Cholesky factorization of A 
    CALL PDPOTRF('U',A%nrow,A%p,1,1,DESC_A,INFO)
    IF(INFO.NE. 0)THEN
       print*,'INFO = ',INFO
       CALL LSQUIT('matop_scalapack mat_dpotrf_aux: PDPOTRF Failed',-1)
    ENDIF
#endif
  end subroutine mat_scalapack_dpotrf_aux

  !> \brief See mat_inv in mat-operations.f90
  subroutine mat_scalapack_inv(A)
    implicit none
    TYPE(Matrix), intent(INOUT) :: A
    !
    integer :: DESC_A(9)
#ifdef VAR_SCALAPACK

    CALL PDM_SYNC(Job_inv,A)
    CALL PDM_DSCINIT(DESC_A,A)
    call mat_scalapack_inv_aux(A,DESC_A)
!   call mat_scalapack_setlowertriangular_zero(A)
#endif
  end subroutine mat_scalapack_inv

  subroutine mat_scalapack_inv_aux(A,DESC_A)
    !B will be eigenvectors and eival the eigenvalues  
    implicit none
    TYPE(Matrix), intent(INOUT) :: A
    integer,intent(IN)          :: DESC_A(9)
    !
    integer :: INFO,IPIV(3*A%nrow)
    real(realk),pointer :: WORK(:)
    integer,pointer :: IWORK(:)
    integer :: LWORK,LIWORK

#ifdef VAR_SCALAPACK
    !Finds the Cholesky factorization of A
    INFO=0
    CALL PDGETRF(A%nrow,A%ncol,A%p,1,1,DESC_A,IPIV,INFO)
    IF(INFO.NE. 0)THEN
       print*,'INFO = ',INFO
       CALL LSQUIT('matop_scalapack mat_inv_aux: PDGETRF Failed A',-1)
    ENDIF

    LWORK = -1  !A workspace query is assumed
    LIWORK = -1 !A workspace query is assumed
    call mem_alloc(WORK,5)
    call mem_alloc(IWORK,5)
    CALL PDGETRI(A%nrow,A%p,1,1,DESC_A,IPIV,WORK,LWORK,IWORK,LIWORK,INFO)
    IF(INFO.NE. 0)THEN
       CALL LSQUIT('matop_scalapack mat_inv_aux: PDGETRI Failed B',-1)
    ENDIF
    !The workspace query functionality is broken!
    LWORK  = MAX(NINT(WORK(1))+(A%localnrow*A%ncol+A%nrow*A%localncol),5)
    LIWORK = MAX(IWORK(1)+(A%localnrow*A%ncol+A%nrow*A%localncol),5)
    call mem_dealloc(WORK)
    call mem_dealloc(IWORK)
    call mem_alloc(WORK,LWORK)
    call mem_alloc(IWORK,LIWORK)
    !
    INFO=0
    CALL PDGETRI(A%nrow,A%p,1,1,DESC_A,IPIV,WORK,LWORK,IWORK,LIWORK,INFO)
    IF(INFO.NE. 0)THEN
       print*,'INFO = ',INFO
       CALL LSQUIT('matop_scalapack mat_inv_aux: PDGETRI Failed C',-1)
    ENDIF
    call mem_dealloc(WORK)
    call mem_dealloc(IWORK)
#endif
  end subroutine mat_scalapack_inv_aux

  !> \brief See mat_dpotrs in mat-operations.f90
  subroutine mat_scalapack_dpotrs(A,B)
    !B will be eigenvectors and eival the eigenvalues  
    implicit none
    TYPE(Matrix), intent(IN)    :: A
    TYPE(Matrix), intent(INOUT) :: B
    !
    integer :: DESC_A(9),DESC_B(9)
#ifdef VAR_SCALAPACK

    CALL PDM_SYNC(Job_dpotrs,A,B)
    CALL PDM_DSCINIT(DESC_A,A)
    CALL PDM_DSCINIT(DESC_B,B)
    call mat_scalapack_dpotrs_aux(A,B,DESC_A,DESC_B)
#endif
  end subroutine mat_scalapack_dpotrs

  subroutine mat_scalapack_dpotrs_aux(A,B,DESC_A,DESC_B)
    !B will be eigenvectors and eival the eigenvalues  
    implicit none
    TYPE(Matrix), intent(IN)    :: A
    TYPE(Matrix), intent(INOUT) :: B
    integer,intent(IN)          :: DESC_A(9),DESC_B(9)
    !
    integer :: INFO
#ifdef VAR_SCALAPACK

!   Finds the Cholesky factorization of A 
    CALL PDPOTRS('U',A%nrow,B%ncol,A%p,1,1,DESC_A,B%p,1,1,DESC_B,INFO)
    IF(INFO.NE. 0)THEN
       CALL LSQUIT('matop_scalapack mat_dpotrs_aux: PDPOTRS Failed',-1)
    ENDIF
#endif
  end subroutine mat_scalapack_dpotrs_aux

  !> \brief See mat_ao_precond in mat-operations-aux.f90
!> \param symm Symmetry indicator: symmetric = 1, antisymmetric = 2, nonsymmetric = 0
!> \param omega Level shift
!> \param P Fock/KS matrix in OAO basis, occupied part (virtual part projected out)
!> \param Q Fock/KS matrix in OAO basis, virtual part (occupied part projected out)
!> \param U Density matrix in OAO basis
!> \param X_AO Matrix to be preconditioned
!> 
!> Preconditioning with orbital energy difference. This is done by using the occupied and virtual 
!> parts of the Fock/KS matrix: 
!> X_prec(i,j) = X(i,j) / [Q(j,j)-P(j,j) + Q(i,i)-P(i,i) - omega*(U(j,j)-U(i,i))]
!> taking care not to divide by zero and exploiting symmetry if X is symm or antisymm
  subroutine mat_scalapack_ao_precond(symm,omega,P,Q,U,A)
    implicit none
    integer, intent(in)         :: symm
    real(realk), intent(in)     :: omega
    type(Matrix), intent(in)    :: P,Q,U
    type(Matrix), intent(inout) :: A
    !
#ifdef VAR_SCALAPACK
    integer :: DESC_A(9)
    Real(REALK),pointer :: diagQP(:),diagU(:)
    integer :: i,isymm
    real(realk) :: romega
    call mem_alloc(diagU,A%nrow)
    call mem_alloc(diagQP,A%nrow)

    !Master only
    call mat_scalapack_extract_diagonal(diagU,P)
    call mat_scalapack_extract_diagonal(diagQP,Q)
    DO i=1,A%nrow
      diagQP(i) = diagQP(i) - diagU(i)
    ENDDO
    call mat_scalapack_extract_diagonal(diagU,U)

    isymm  = symm   !Due to intent(IN) of symm
    romega = omega  !Due to intent(IN) of omega
    !END Master only

    CALL PDM_SYNC(Job_ao_precond,A)
    CALL PDM_DSCINIT(DESC_A,A)
    CALL mat_scalapack_ao_precond_aux(A,A%nrow,DESC_A,isymm,romega,diagQP,diagU)

    call mem_dealloc(diagQP)
    call mem_dealloc(diagU)
#endif
  end subroutine mat_scalapack_ao_precond

 
  SUBROUTINE mat_scalapack_ao_precond_aux(A,nrow,DESC_A,symm,omega,diagQP,diagU)
  implicit none
  integer, intent(inout)      :: symm
  real(realk), intent(inout)  :: omega
  type(Matrix), intent(inout) :: A
  integer, intent(IN)         :: DESC_A(9)
  integer,intent(IN)          :: nrow
  Real(REALK),intent(INOUT)   :: diagQP(nrow),diagU(nrow)
  !
#ifdef VAR_SCALAPACK
    integer :: i
    Real(REALK),pointer :: vrow(:),vcol(:),wrow(:),wcol(:)
    integer :: irow,icol,prow,pcol,grow,gcol
    real(realk) :: denom

    call ls_mpibcast(symm,infpar%master,scalapack_comm)
    call ls_mpibcast(omega,infpar%master,scalapack_comm)
    call ls_mpibcast(diagQP,nrow,infpar%master,scalapack_comm)
    call ls_mpibcast(diagU,nrow,infpar%master,scalapack_comm)

    call mem_alloc(vrow,A%localnrow)
    call mem_alloc(wrow,A%localnrow)
    call mem_alloc(vcol,A%localncol)
    call mem_alloc(wcol,A%localncol)
    DO irow=1,A%localnrow
      grow = INDXL2G( irow, BLOCK_SIZE, SLgrid%myrow, 0, SLgrid%nprow ) !find global row index
      vrow(irow) = diagQP(grow)
      wrow(irow) = diagU(grow)
    ENDDO
    DO icol=1,A%localncol
      gcol = INDXL2G( icol, BLOCK_SIZE,SLgrid%mycol , 0, SLgrid%npcol ) !find global col index
      vcol(icol) = diagQP(gcol)
      wcol(icol) = diagU(gcol)
    ENDDO
!   Symmetric or Anti-symmetric case
    IF ((symm == 1) .OR. (symm == 2)) THEN
      DO icol=1,A%localncol
        DO irow=1,A%localnrow
          denom = vcol(icol)+vrow(irow) - omega
          if (ABS(denom) > 1.0E-10_realk) then
              A%p(irow,icol) = A%p(irow,icol)/(denom)
           endif
        ENDDO
      ENDDO
!   Non-symmetric case (I do not see why this case is different, but I here copy the mat_dense_ao_precond SR)
    ELSE
      DO icol=1,A%localncol
        DO irow=1,A%localnrow
          denom = vrow(irow)+vcol(icol) - omega*(wcol(icol)-wrow(irow))
          if (abs(denom) < 1.0E-1_realk) then !Do not divide by too small elements
             denom = denom*1.0E-1_realk/(abs(denom)) !Keep the sign on denominator
          endif
          A%p(irow,icol) = A%p(irow,icol)/(denom)
        ENDDO
      ENDDO
    ENDIF

    call mem_dealloc(vrow)
    call mem_dealloc(wrow)
    call mem_dealloc(vcol)
    call mem_dealloc(wcol)
#endif
  END SUBROUTINE mat_scalapack_ao_precond_aux

  subroutine mat_scalapack_read_single_mat_from_disk(A,filename,gcbasis)
    implicit none
    type(Matrix), intent(inout) :: A
    character(len=30) :: filename 
    logical,intent(inout) :: gcbasis  
    !gcbasis on input : should last logical be read?
    !gcbasis on output: Value of last logical read from disk
    !
#ifdef VAR_SCALAPACK
    CALL PDM_SYNC(Job_read_from_disk,A)
    call ls_mpibcast(filename,30,infpar%master,scalapack_comm)
    call ls_mpibcast(gcbasis,infpar%master,scalapack_comm)
    CALL mat_scalapack_read_single_mat_from_disk_aux(A,filename,gcbasis)
#endif
  end subroutine mat_scalapack_read_single_mat_from_disk

  subroutine mat_scalapack_read_single_mat_from_disk_aux(A,filename,gcbasis)
    implicit none
    type(Matrix),intent(inout) :: A
    character(len=30),intent(in) :: filename 
    logical,intent(inout) :: gcbasis
    !
#ifdef VAR_SCALAPACK
    integer(kind=ls_mpik) :: ierr,infile,pdims(2),nelements,dimsMPI(2)
    integer(kind=ls_mpik) :: distribs(2),dargs(2),locsize,darray2
    integer, dimension(MPI_STATUS_SIZE) :: mpistatus
    integer(kind=MPI_ADDRESS_KIND) :: lb, locextent
    integer(kind=MPI_OFFSET_KIND) :: disp
    !integer(kind=MPI_File) :: infile
    integer(kind=long) :: dims(2)
    integer(kind=long) :: gcbasis8
    integer(kind=ls_mpik) :: datatype
    integer(kind=MPI_ADDRESS_KIND) :: mpi_logical_extent

    !Step 1 read the 2 dimensions

    !open in read only mode
    call MPI_File_open(scalapack_comm,trim(filename),MPI_MODE_RDONLY,&
         & MPI_INFO_NULL,infile,ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err1',-1)
    disp=0
    call MPI_File_set_view(infile, disp, MPI_INTEGER,MPI_INTEGER8,&
         & "native", MPI_INFO_NULL,ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err2',-1)
    call MPI_File_read_all(infile,dims,2,MPI_INTEGER8,MPISTATUS,ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err3',-1)
    call MPI_File_close(infile,ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err4',-1)

    IF(dims(1).NE.A%nrow .AND. dims(2).NE.A%ncol)THEN
       print*,'Dimensions read from disk=',dims
       print*,'Dimensions expected=      ',A%nrow,A%ncol
       call lsquit('dim mismatch in mat_scalapack_read_single_mat_from_disk_aux',-1)
    ENDIF

    !Step 2 create the darray that will read in the data

    pdims(1) = SLGrid%nprow
    pdims(2) = SLGrid%npcol
    dimsMPI = [A%nrow,A%ncol]
    distribs = [MPI_DISTRIBUTE_CYCLIC, MPI_DISTRIBUTE_CYCLIC]
    dargs = [BLOCK_SIZE,BLOCK_SIZE]
    call MPI_Type_create_darray(scalapack_nodtot,scalapack_mynum,2,dimsMPI,&
         & distribs,dargs,pdims, MPI_ORDER_FORTRAN, MPI_DOUBLE_PRECISION, &
         & darray2, ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err5',-1)
    call MPI_Type_commit(darray2,ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err6',-1)
    call MPI_Type_size(darray2, locsize, ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err7',-1)
    nelements = locsize/8
    call MPI_Type_get_extent(darray2, lb, locextent, ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err8',-1)

    !Step 3 readin the data (READONLY MODE) 
   call MPI_File_open(scalapack_comm,trim(filename),MPI_MODE_RDONLY,&
        & MPI_INFO_NULL, infile, ierr)
   IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err9',-1)
   disp = 16
   call MPI_File_set_view(infile,disp,MPI_DOUBLE_PRECISION,darray2,"native",&
        & MPI_INFO_NULL,ierr)
   IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err10',-1)
   A%p = 0.0E0_realk
   call MPI_File_read_all(infile, A%p,nelements,MPI_DOUBLE_PRECISION,&
        & MPISTATUS,ierr)
   IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err11',-1)
   call MPI_File_close(infile,ierr)
   IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err12',-1)

   IF(Gcbasis)THEN
      !open in read only mode
      call MPI_File_open(scalapack_comm,trim(filename),MPI_MODE_RDONLY,&
           & MPI_INFO_NULL,infile,ierr)
      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err1',-1)
      disp=16+A%nrow*A%ncol*8 !2 8 byte integers and A%nrow*A%ncol 8 byte real(realk)
      call MPI_File_set_view(infile, disp, MPI_INTEGER,MPI_INTEGER8,&
           & "native", MPI_INFO_NULL,ierr)
      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err2',-1)
      call MPI_File_read_all(infile,gcbasis8,1,MPI_INTEGER8,MPISTATUS,ierr)
      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err3',-1)
      call MPI_File_close(infile,ierr)
      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err4',-1)
      Gcbasis = gcbasis8.NE.0
   ENDIF

#endif
 end subroutine mat_scalapack_read_single_mat_from_disk_aux

  subroutine mat_scalapack_write_single_mat_to_disk(A,filename)
    implicit none
    type(Matrix), intent(inout) :: A
    character(len=30) :: filename 
    integer(kind=long) :: n8,m8
    !    
#ifdef VAR_SCALAPACK
    integer :: funit
    logical :: file_exist

    funit=-1
    ! Delete existing file if it exists
    inquire(file=trim(filename),exist=file_exist)
    funit=-1
    if(file_exist) then        
       call lsopen(funit,trim(filename),'OLD','UNFORMATTED')
       call lsclose(funit,'DELETE')
    end if

    !Step 1 write the 2 dimensions
    funit=-1
    call lsopen(funit,trim(filename),'NEW','UNFORMATTED')
    m8 = A%nrow
    n8 = A%ncol
    write(funit) m8,n8
    call lsclose(funit,'KEEP')

    CALL PDM_SYNC(Job_write_to_disk,A)
    call ls_mpibcast(filename,30,infpar%master,scalapack_comm)
    CALL mat_scalapack_write_single_mat_to_disk_aux(A,filename)
#endif
  end subroutine mat_scalapack_write_single_mat_to_disk

  subroutine mat_scalapack_write_single_mat_to_disk_aux(A,filename)
    implicit none
    type(Matrix), intent(inout) :: A
    character(len=30) :: filename 
#ifdef VAR_SCALAPACK
    !local variables
    integer(kind=ls_mpik) :: ierr,infile,pdims(2),nelements,dimsMPI(2)
    integer(kind=ls_mpik) :: distribs(2),dargs(2),locsize,darray2
    integer, dimension(MPI_STATUS_SIZE) :: mpistatus
    integer(kind=MPI_ADDRESS_KIND) :: lb, locextent
    integer(kind=MPI_OFFSET_KIND) :: disp
    !integer(kind=MPI_File) :: infile
    integer(kind=long) :: dims(2)

    !Step 2 create the darray that will read in the data

    pdims(1) = SLGrid%nprow
    pdims(2) = SLGrid%npcol
    dimsMPI(1) = A%nrow 
    dimsMPI(2) = A%ncol
    distribs = [MPI_DISTRIBUTE_CYCLIC, MPI_DISTRIBUTE_CYCLIC]
    dargs = [BLOCK_SIZE,BLOCK_SIZE]
    call MPI_Type_create_darray(scalapack_nodtot,scalapack_mynum,2,dimsMPI,&
         & distribs,dargs,pdims, MPI_ORDER_FORTRAN, MPI_DOUBLE_PRECISION, &
         & darray2, ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_write_single_mat_to_disk_aux err1',-1)
    call MPI_Type_commit(darray2,ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_write_single_mat_to_disk_aux err2',-1)
    call MPI_Type_size(darray2, locsize, ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_write_single_mat_to_disk_aux err3',-1)
    nelements = locsize/8
    call MPI_Type_get_extent(darray2, lb, locextent, ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_write_single_mat_to_disk_aux err4',-1)
    
    !Step 3 write the data
    
    call MPI_File_open(scalapack_comm,trim(filename),MPI_MODE_WRONLY,&
         & MPI_INFO_NULL, infile, ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_write_single_mat_to_disk_aux err5',-1)
    disp = 16 !write after the 2 long integers 
    call MPI_File_set_view(infile,disp,MPI_DOUBLE_PRECISION,darray2,"native",&
         & MPI_INFO_NULL,ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_write_single_mat_to_disk_aux err6',-1)
    call MPI_File_write_all(infile, A%p,nelements,MPI_DOUBLE_PRECISION,&
         & MPISTATUS,ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_write_single_mat_to_disk_aux err7',-1)
    call MPI_File_close(infile,ierr)
    IF(ierr.NE.0)call lsquit('mat_scalapack_write_single_mat_to_disk_aux err8',-1)

#endif
 end subroutine mat_scalapack_write_single_mat_to_disk_aux

#ifdef VAR_SCALAPACK  
      INTEGER FUNCTION INDXL2G( INDXLOC, NB, IPROC, ISRCPROC, NPROCS )
!
!  -- ScaLAPACK tools routine (version 1.7) --
!     University of Tennessee, Knoxville, Oak Ridge National Laboratory,
!     and University of California, Berkeley.
!     May 1, 1997
!
!     .. Scalar Arguments ..
      INTEGER            INDXLOC, IPROC, ISRCPROC, NB, NPROCS
!     ..
!
!  Purpose
!  =======
!
!  INDXL2G computes the global index of a distributed matrix entry
!  pointed to by the local index INDXLOC of the process indicated by
!  IPROC.
!
!  Arguments
!  =========
!
!  INDXLOC   (global input) INTEGER
!            The local index of the distributed matrix entry.
!
!  NB        (global input) INTEGER
!            Block size, size of the blocks the distributed matrix is
!            split into.
!
!  IPROC     (local input) INTEGER
!            The coordinate of the process whose local array row or
!            column is to be determined.
!
!  ISRCPROC  (global input) INTEGER
!            The coordinate of the process that possesses the first
!            row/column of the distributed matrix.
!
!  NPROCS    (global input) INTEGER
!            The total number processes over which the distributed
!            matrix is distributed.
!
!  =====================================================================
!
!     .. Intrinsic Functions ..
      INTRINSIC            MOD
!     ..
!     .. Executable Statements ..
!
      INDXL2G = NPROCS*NB*((INDXLOC-1)/NB) + MOD(INDXLOC-1,NB) + &
     &          MOD(NPROCS+IPROC-ISRCPROC, NPROCS)*NB + 1
!
      RETURN
!
!     End of INDXL2G
!
      END FUNCTION INDXL2G

      INTEGER FUNCTION INDXG2P( INDXGLOB, NB, IPROC, ISRCPROC, NPROCS )
!
!  -- ScaLAPACK tools routine (version 1.7) --
!     University of Tennessee, Knoxville, Oak Ridge National Laboratory,
!     and University of California, Berkeley.
!     May 1, 1997
!
!     .. Scalar Arguments ..
      INTEGER            INDXGLOB, IPROC, ISRCPROC, NB, NPROCS
!     ..
!
!  Purpose
!  =======
!
!  INDXG2P computes the process coordinate which posseses the entry of a
!  distributed matrix specified by a global index INDXGLOB.
!
!  Arguments
!  =========
!
!  INDXGLOB  (global input) INTEGER
!            The global index of the element.
!
!  NB        (global input) INTEGER
!            Block size, size of the blocks the distributed matrix is
!            split into.
!
!  IPROC     (local dummy) INTEGER
!            Dummy argument in this case in order to unify the calling
!            sequence of the tool-routines.
!
!  ISRCPROC  (global input) INTEGER
!            The coordinate of the process that possesses the first
!            row/column of the distributed matrix.
!
!  NPROCS    (global input) INTEGER
!            The total number processes over which the matrix is
!            distributed.
!
!  =====================================================================
!
!     .. Intrinsic Functions ..
      INTRINSIC          MOD
!     ..
!     .. Executable Statements ..
!
      INDXG2P = MOD( ISRCPROC + (INDXGLOB - 1) / NB, NPROCS )
!
      RETURN
!
!     End of INDXG2P
!
      END FUNCTION INDXG2P

      INTEGER FUNCTION INDXG2L( INDXGLOB, NB, IPROC, ISRCPROC, NPROCS )
!
!  -- ScaLAPACK tools routine (version 1.7) --
!     University of Tennessee, Knoxville, Oak Ridge National Laboratory,
!     and University of California, Berkeley.
!     May 1, 1997
!
!     .. Scalar Arguments ..
      INTEGER            INDXGLOB, IPROC, ISRCPROC, NB, NPROCS
!     ..
!
!  Purpose
!  =======
!
!  INDXG2L computes the local index of a distributed matrix entry
!  pointed to by the global index INDXGLOB.
!
!  Arguments
!  =========
!
!  INDXGLOB  (global input) INTEGER
!            The global index of the distributed matrix entry.
!
!  NB        (global input) INTEGER
!            Block size, size of the blocks the distributed matrix is
!            split into.
!
!  IPROC     (local dummy) INTEGER
!            Dummy argument in this case in order to unify the calling
!            sequence of the tool-routines.
!
!  ISRCPROC  (local dummy) INTEGER
!            Dummy argument in this case in order to unify the calling
!            sequence of the tool-routines.
!
!  NPROCS    (global input) INTEGER
!            The total number processes over which the distributed
!            matrix is distributed.
!
!  =====================================================================
!
!     .. Intrinsic Functions ..
      INTRINSIC          MOD
!     ..
!     .. Executable Statements ..
!
      INDXG2L = NB*((INDXGLOB-1)/(NB*NPROCS))+MOD(INDXGLOB-1,NB)+1
!
      RETURN
!
!     End of INDXG2L
!
    END FUNCTION INDXG2L
#endif
 end module matrix_operations_scalapack

! SUbroutines that must be places OUTSIDE the module and calls the module.
! These are MPI routines that activate the slaves. 

 SUBROUTINE PDM_GRIDINIT(PR,PC,NBAST)
   use matrix_operations_scalapack
   use memory_handling
   use matrix_module
   use lsparameters
#ifdef VAR_MPI
   use infpar_module
   use lsmpi_type
   use lsmpi_Bcast
   use lsmpi_param
#endif
   IMPLICIT NONE
   INTEGER :: PR, PC, TMP(4), IERR, I, NBAST
#ifdef VAR_SCALAPACK
   integer, external :: blacs2sys_handle
   call ls_mpibcast(GRIDINIT,infpar%master,MPI_COMM_LSDALTON)   
   TMP(1)=PR; TMP(2)=PC; TMP(3)=NBAST; TMP(4)=infpar%inputblocksize
  
  
   ENTRY PDM_GRIDINIT_SLAVE
   SLGrid%mynum = scalapack_mynum
   SLGrid%nprocs = infpar%nodtot   
   call ls_mpibcast(TMP,4,infpar%master,scalapack_comm)
   !SLGrid%ICTXT specifies the BLACS context handle identifying the

   !created process grid.
   ! In MPIBLACS the BLACS system contexts are MPI communicators so 
   ! we can assign them directly.
   ! SL_INIT (more specifically blacs_get) should not be called
   ! as it can only return a global context (i.e. world communicator)
   ! The calculation will therefore crash in the call to SL_INIT 
   ! if scalapack_comm is not equal to MPI_COMM_WORLD.
   ! In the case of CHEM_SHELL, scalapack_comm is not equal to
   ! MPI_COMM_WORLD and SL_INIT should not be called directly
   SLGrid%ictxt = scalapack_comm
   ! Set up the process grid - sets ictxt to a BLACS handle

   CALL BLACS_GRIDINIT(SLGrid%ictxt, 'R', TMP(1), TMP(2))
   ! Again, do not call blacs_get. The BLACS system context
   ! and corresponding communicator are simply MPI communicators.
   SLGrid%Masterictxt = scalapack_comm
   SLGrid%comm = scalapack_comm

   IF(TMP(4).EQ.0)THEN
      IF(TMP(3).GT.200)THEN  !nbast > 200
         !set 80 to be minimum block size 
         BLOCK_SIZE = MAX(80,TMP(3)/(MAX(TMP(1),TMP(2))))
         !     print*,'BLOCK_SIZE=',BLOCK_SIZE
         !     print*,'NBAST     =',TMP(3)
      ELSE
         !for debugging purposes it is nice to not have a minumum 
         !block size
         BLOCK_SIZE = TMP(3)/(MAX(TMP(1),TMP(2)))
      ENDIF
   ELSE
      BLOCK_SIZE = TMP(4)
!     print*,'TMP4 BLOCK_SIZE=',BLOCK_SIZE
!     print*,'NBAST     =',TMP(3)
   ENDIF
   !OUTPUT from BLACS_GRIDINFO:
   !SLGrid%nprow, SLGrid%npcol, SLGrid%myrow, SLGrid%mycol
   CALL BLACS_GRIDINFO(SLGrid%ictxt ,SLGrid%nprow,&
        & SLGrid%npcol, SLGrid%myrow, SLGrid%mycol )
   CALL DARRAY_NULLIFY

   CALL GRIDINFO_SETUP(TMP(3))
#endif      
 END SUBROUTINE PDM_GRIDINIT

 SUBROUTINE PDM_SLAVE
   use precision
   use matrix_operations_scalapack
   use memory_handling
   use matrix_module
   use lsparameters
   use LSmatrix_type
#ifdef VAR_MPI
   use infpar_module
   use lsmpi_type
   use lsmpi_typeParam
   use lsmpi_SendRecv
   use lsmpi_Bcast
   use lsmpi_ReductionMod
   use lsmpi_param
   use lsmpi_module
#endif
   IMPLICIT NONE
   TYPE(Matrix) :: A, B, C,matD,matE,matF,matG,matH,matI,matJ,matK,matL,matM, AUX
   CHARACTER :: T(2)
   CHARACTER(len=30) :: filename
   INTEGER JOB, i, J
   INTEGER DESC_A(DLEN_), DESC_B(DLEN_), DESC_C(DLEN_), DESC_AF(DLEN_)
   INTEGER DESC_D(DLEN_), DESC_E(DLEN_), DESC_F(DLEN_), DESC_G(DLEN_)
   INTEGER DESC_H(DLEN_), DESC_I(DLEN_), DESC_J(DLEN_), DESC_K(DLEN_)
   INTEGER DESC_L(DLEN_), DESC_M(DLEN_)
   real(REALK) :: AF, AB(2)
   real(REALK),allocatable :: AF2(:)
   real(REALK),pointer :: diag(:),diag2(:)
   real(REALK),pointer :: diag3(:)
   logical :: logi
   INTEGER :: n1,n2,TMP(4),nocc,symm,mynum,nbuffer,bufferproc,tmp2(2),norb
   real(REALK) :: PDLATRA, DDOT,omega
#ifdef VAR_SCALAPACK
   integer :: localnrow(0:infpar%nodtot-1),loc,glb,l,nelemst,max_block_idx
   integer :: localncol(0:infpar%nodtot-1),tmp5(5)
   integer :: bufferOffset(0:infpar%nodtot-1)
   integer :: fullrow,fullcol,insertrow,insertcol,nsize,fulldim1,fulldim2,ieig
   logical :: Communicationnodes(0:infpar%nodtot-1),debug,gcbasis
   real(realk),pointer :: Afullblock(:,:),TmpBuf(:),diagRx(:),diagRy(:),diagRz(:)
   real(realk),pointer :: spread2(:),diagRVx(:),diagRVy(:),diagRVz(:),diagQV(:)
   real(realk) :: eival,beta,alpha,nnz
   type(lsmatrix) :: Abuffer(0:0)
   integer,pointer :: address_on_grid(:,:)
   integer :: m,n,k
   integer(kind=long) :: nsize1,nsize2
   integer(kind=ls_mpik) :: tmpi(4),ierr,one=1,two=2,zero=0
   INTEGER :: LLD, INFO, BS
   integer, external :: numroc
   character :: ta,tb
   EXTERNAL PDLATRA, DDOT
   CALL PDM_SYNC(JOB,A,B,C,matD,matE,matF,matG,matH,matI,matJ,matK,matL,matM) !Job is output

!   CALL PDM_DSCINIT(DESC_A,A)
!   CALL PDM_DSCINIT(DESC_B,B)
!   CALL PDM_DSCINIT(DESC_C,C)
   
   SELECT CASE(JOB)
   CASE(Job_init)
      CALL PDM_DSCINIT(DESC_A,A)
      I = ALLOC_IN_DARRAY(A)
#if 0
      !Takes a general rectangular matrix and sends it to the destination process
      CALL IGESD2D(SLGrid%ictxt,1,1,I,1,0,0)
#else
      call mem_alloc(address_on_grid,SLGrid%nprow,SLGrid%npcol)
      call ls_izero(address_on_grid,SLGrid%nprow*SLGrid%npcol)
      address_on_grid(SLGrid%myrow+1,SLGrid%mycol+1) = I
      CALL lsmpi_reduction(address_on_grid,SLGrid%nprow,SLGrid%npcol,infpar%master,scalapack_comm)
      call mem_dealloc(address_on_grid)
#endif
      nsize1=A%localnrow*A%localncol*mem_realsize
      nsize2=A%nrow*A%ncol*mem_realsize
      call mem_allocated_mem_type_matrix(nsize1,nsize2)
   CASE(Job_rand)
      CALL PDM_DSCINIT(DESC_A,A)
      do i=1,A%localnrow
         do j=1,A%localncol
            A%p(i,j)=scalapack_mynum+1
         enddo
      enddo
   CASE(Job_from_full)
      CALL PDM_DSCINIT(DESC_AF,A,A%nrow,A%ncol)
!      DESC_AF(1:9)=0
!      DESC_AF(2)=-1
      CALL PDM_DSCINIT(DESC_A,A)
      ! Slave Part: Distributes a full matrix AFull (on master) 
      ! to SCALAPACK distributed matrix A
      call ls_mpibcast(ALPHA,infpar%master,scalapack_comm)
      beta = 0.0E0_realk
      BS = BLOCK_SIZE
      Call PDGEADD('N',A%nrow,A%ncol,alpha,AF,1,1,DESC_AF,beta,A%p,1,1,DESC_A)
   CASE(Job_to_full3D)
      CALL PDM_DSCINIT(DESC_AF,A,A%nrow,A%ncol)
      CALL PDM_DSCINIT(DESC_A,A)
      ! Slave Part: Collects full matrix AFull (on master) from 
      ! SCALAPACK distributed matrix A
!      CALL PDGEMR2D(A%nrow,A%ncol,A%p,1,1,DESC_A,&
!           &AF,1,1,DESC_AF,SLGrid%ictxt)
      alpha = 1.0E0_realk
      beta = 0.0E0_realk
      Call PDGEADD('N',A%nrow,A%ncol,alpha,A%p,1,1,&
           & DESC_A,beta,AF,1,1,DESC_AF)
   CASE(Job_to_full)
      CALL PDM_DSCINIT(DESC_AF,A,A%nrow,A%ncol)
      CALL PDM_DSCINIT(DESC_A,A)
      ! Slave Part: Collects full matrix AFull (on master) from 
      ! SCALAPACK distributed matrix A
      beta = 0.0E0_realk
      call ls_mpibcast(ALPHA,infpar%master,scalapack_comm)
      Call PDGEADD('N',A%nrow,A%ncol,alpha,A%p,1,1,DESC_A,beta,AF,1,1,DESC_AF)
   CASE(Job_scal)
      CALL DGEBR2D(SLGrid%ictxt,'A','I',1,1,AF,1,&
           &SLGrid%myrow,SLGrid%mycol)
      if (A%localnrow*A%localncol.NE. 0)then
         CALL DSCAL(A%localnrow*A%localncol,AF, A%p, 1)
      endif
   CASE(Job_assign)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL PDM_DSCINIT(DESC_B,B)
      CALL PDLACPY('All',A%nrow,A%ncol,A%p,1,1,DESC_A,&
                     &B%p,1,1,DESC_B)
   CASE(Job_sparsity)
      CALL PDM_DSCINIT(DESC_A,A)
      nnz=0E0_realk
      do j=1,A%localncol
         do i=1,A%localnrow
            if (abs(A%p(i,j)).gt. 1E-9_realk) nnz = nnz+1.0E0_realk
         enddo
      enddo
      CALL lsmpi_reduction(nnz,infpar%master,scalapack_comm)
   CASE(Job_trans)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL PDM_DSCINIT(DESC_B,B)
      CALL PDTRAN(A%ncol,A%nrow,1.0E0_realk,A%p,1,1,DESC_A,&
                  &0.0E0_realk,B%p,1,1,DESC_B)
   CASE(Job_trace)
      CALL PDM_DSCINIT(DESC_A,A)
      AF = PDLATRA(A%nrow,A%p,1,1,DESC_A)
   CASE(Job_dotproduct)
      AF = 0.0E0_realk
      IF (A%localnrow*A%localncol.NE. 0)then
         AF = DDOT(A%localnrow*A%localncol, A%p,1, B%p,1)
      endif
      CALL DGSUM2D( SLGrid%ictxt,'A','I',1,1,AF,1,0,0)
   CASE(Job_daxpy)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL PDM_DSCINIT(DESC_B,B)
      CALL DGEBR2D(SLGrid%ictxt,'A','I',2,1,AB,2,&
           &       SLGrid%myrow,SLGrid%mycol)
      CALL PDMATADD(A%nrow,A%ncol,AB(1),A%p,1,1,DESC_A,&
           &        AB(2), B%p,1,1,DESC_B )
   CASE(Job_mul)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL PDM_DSCINIT(DESC_B,B)
      CALL PDM_DSCINIT(DESC_C,C)
      CALL DGEBR2D(SLGrid%ictxt,'A','I',2,1,AB,2,&
           &SLGrid%myrow,SLGrid%mycol)
      call ls_mpibcast(T,2,infpar%master,scalapack_comm)
     if (T(1) == 'n' .or. T(1) == 'N') then
       m = a%nrow
       k = a%ncol
     elseif (T(1) == 't' .or. T(1) == 'T') then
       m = a%ncol
       k = a%nrow
     endif

     if (T(2) == 'n' .or. T(2) == 'N') then
       n = b%ncol
     elseif (T(2) == 't' .or. T(2) == 'T') then
       n = b%nrow
     endif

      CALL PDGEMM(T(1),T(2),m,n,k,AB(1),A%p,1,1,DESC_A,&
           &B%p,1,1,DESC_B,AB(2),C%p,1,1,DESC_C)
   CASE(Job_dgemm)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL PDM_DSCINIT(DESC_B,B)
      CALL PDM_DSCINIT(DESC_C,C)
      CALL DGEBR2D(SLGrid%ictxt,'A','I',2,1,AB,2,&
           &SLGrid%myrow,SLGrid%mycol)
      call ls_mpibcast(Tmp5,5,infpar%master,scalapack_comm)
      if (Tmp5(1).EQ.1) then
         ta = 'n'
      else
         ta = 't'
      endif
      if (Tmp5(2).EQ.1) then
         tb = 'n'
      else
         tb = 't'
      endif
      CALL PDGEMM(TA,TB,Tmp5(3),Tmp5(4),Tmp5(5),AB(1),A%p,1,1,DESC_A,&
           B%p,1,1,DESC_B,AB(2),C%p,1,1,DESC_C)
   CASE(Job_dger)
      call PDM_DSCINIT(DESC_A,A)
      !Recieve AB
      CALL DGEBR2D(SLGrid%ictxt,'A','I',2,1,AB,2,&
           &SLGrid%myrow,SLGrid%mycol)
      LLD=MAX(1,NUMROC(A%nrow,A%nrow,0,0,1))
      CALL DESCINIT(DESC_B,A%nrow,1,A%nrow,1,0,0,SLGrid%ictxt,LLD,ierr)
      LLD=MAX(1,NUMROC(A%ncol,A%ncol,0,0,1))
      CALL DESCINIT(DESC_C,A%ncol,1,A%ncol,1,0,0,SLGrid%ictxt,LLD,ierr)
 !     CALL IGEBR2D(SLGrid%ictxt,'A','I',9,1,DESC_B,9,&
 !          &SLGrid%myrow,SLGrid%mycol)
 !     CALL IGEBR2D(SLGrid%ictxt,'A','I',9,1,DESC_C,9,&
 !          &SLGrid%myrow,SLGrid%mycol)
      call mem_alloc(diag,A%nrow)
      call mem_alloc(diag2,A%ncol)
      call pdger(A%nrow,A%ncol,AB(1),diag,1,1,DESC_B, &
           & 1,diag2,1,1,DESC_C,1,A%p,1,1,DESC_A,ierr)
      call mem_dealloc(diag)
      call mem_dealloc(diag2)
   CASE(Job_hmul)
      CALL DGEBR2D(SLGrid%ictxt,'A','I',2,1,AB,2,&
           &SLGrid%myrow,SLGrid%mycol)
      C%p=AB(1)*A%p*B%p+AB(2)*C%p

   CASE(Job_hdiv)
      CALL DGEBR2D(SLGrid%ictxt,'A','I',2,1,AB,2,&
           &SLGrid%myrow,SLGrid%mycol)

      do j=1,A%localncol
       do i=1,A%localnrow
       AB(2) = B%p(i,j) - AB(1)
       if (AB(2).ne.0.0_realk) A%p(i,j) = A%p(i,j)/AB(2)
       enddo
      enddo

   CASE(Job_dmul)
      CALL DGEBR2D(SLGrid%ictxt,'A','I',2,1,AB,2,&
           &SLGrid%myrow,SLGrid%mycol)
      CALL SGEBR2D(SLGrid%ictxt,'A','I',2,1,T,2,&
           &SLGrid%myrow,SLGrid%mycol)
      call mem_alloc(diag,B%nrow)
      !CALL DGEBR2D(SLGrid%ictxt,'A','I',B%nrow,1,diag,B%nrow,&
      !   &SLGrid%myrow,SLGrid%mycol)
      call ls_mpibcast(diag,B%nrow,infpar%master,SLGrid%comm)

      if (ABS(AB(2)) .LT. 1.0E-20_realk)THEN
         CALL LS_DZERO(B%p,B%localnrow*B%localncol)
      elseif (B%localnrow*B%localncol.NE. 0 .and. (AB(2) /= 1.0E0_realk))THEN
         CALL DSCAL(B%localnrow*B%localncol,AB(2),B%p,1)
      endif

      if ((T(1)=='t').or.(T(1)=='T')) then
        CALL PDM_DSCINIT(DESC_A,A)
        CALL PDM_DSCINIT(DESC_C,C)
        CALL PDTRAN(C%nrow,C%ncol,1.0E0_realk,A%p,1,1,DESC_A,&
            & 0.0E0_realk,C%p,1,1,DESC_C)
      endif
      l=0

      do i=1,B%localnrow,BLOCK_SIZE
        if((l+1)*BLOCK_SIZE > B%localnrow)then
          max_block_idx = mod(B%localnrow,BLOCK_SIZE)
        else
          max_block_idx=BLOCK_SIZE
        endif
        do j=1,max_block_idx
          glb=(l*SLGrid%nprow+SLGrid%myrow)*BLOCK_SIZE+j
          loc=l*BLOCK_SIZE + j
          if((T(1)=='n') .or. (T(1)=='N'))then
             IF(B%localncol.GT.1)THEN
                CALL daxpy(B%localncol,diag(glb)*AB(1),A%p(loc,1),&
                     & A%localnrow,B%p(loc,1),B%localnrow)
             ENDIF
          else if((T(1)=='t').or.(T(1)=='T')) then
             IF(B%localncol.GT.1)THEN
                CALL daxpy(B%localncol,diag(glb)*AB(1),C%p(loc,1),C%localnrow,B%p(loc,1),B%localnrow)
             ENDIF
          endif
        enddo
        l=l+1
      enddo
      call mem_dealloc(diag)
   CASE(Job_vecmul)
      CALL DGEBR2D(SLGrid%ictxt,'A','I',2,1,AB,2,&
           &SLGrid%myrow,SLGrid%mycol)
      CALL SGEBR2D(SLGrid%ictxt,'A','I',2,1,T,2,&
           &SLGrid%myrow,SLGrid%mycol)
      call mem_alloc(diag,B%nrow)
      !CALL DGEBR2D(SLGrid%ictxt,'A','I',B%nrow,1,diag,B%nrow,&
      !   &SLGrid%myrow,SLGrid%mycol)
      call ls_mpibcast(diag,B%nrow,infpar%master,SLGrid%comm)
      
      if (ABS(AB(2)) .LT. 1.0E-20_realk)THEN
         CALL LS_DZERO(B%p,B%localnrow*B%localncol)
      elseif (B%localnrow*B%localncol.NE. 0 .and. (AB(2) /= 1.0E0_realk))THEN
         CALL DSCAL(B%localnrow*B%localncol,AB(2),B%p,1)
      endif
      
      if ((T(1)=='t').or.(T(1)=='T')) then
         CALL PDM_DSCINIT(DESC_A,A)
         CALL PDM_DSCINIT(DESC_C,C)
         CALL PDTRAN(C%nrow,C%ncol,1.0E0_realk,A%p,1,1,DESC_A,&
              & 0.0E0_realk,C%p,1,1,DESC_C)
      endif
      if((T(1)=='n') .or. (T(1)=='N'))then
         call scalapack_vecmul(diag,B,C,AB(1))
      else
         call scalapack_vecmul(diag,B,C,AB(1))
      endif
      call mem_dealloc(diag)
   CASE(Job_density_from_orbs)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL PDM_DSCINIT(DESC_B,B)
      call ls_mpibcast(nocc,infpar%master,scalapack_comm)
      CALL PDGEMM('N','T',A%nrow,A%ncol,nocc,1E0_realk,A%p,1,1,DESC_A,&
           A%p,1,1,DESC_A,0E0_realk,B%p,1,1,DESC_B)

   CASE(Job_orbshesslin)
      call ls_mpibcast(norb,infpar%master,SLGrid%comm)
      call mem_alloc(TmpBuf,4*norb+1)
      call ls_mpibcast(TmpBuf,4*norb+1,infpar%master,SLGrid%comm)
      call mem_alloc(diagRx,norb)
      call mem_alloc(diagRy,norb)
      call mem_alloc(diagRz,norb)
      call mem_alloc(spread2,norb)
      do i=1,norb
         diagRx(i) = TmpBuf(i)
      enddo
      do i=1,norb
         diagRy(i) = TmpBuf(norb+i)
      enddo
      do i=1,norb
         diagRz(i) = TmpBuf(2*norb+i)
      enddo
      do i=1,norb
         spread2(i) = TmpBuf(3*norb+i)
      enddo
      m = NINT(TmpBuf(4*norb+1))

      call mem_dealloc(TmpBuf)
      !QV^T
      CALL PDM_DSCINIT(DESC_F,matF)
      CALL PDM_DSCINIT(DESC_G,matG)
      CALL PDTRAN(matG%nrow,matG%ncol,1.0E0_realk,matF%p,1,1,DESC_F,0.0E0_realk,matG%p,1,1,DESC_G)

      !inptmpMx^T
      CALL PDM_DSCINIT(DESC_H,matH)
      CALL PDM_DSCINIT(DESC_K,matK)
      CALL PDTRAN(matK%nrow,matK%ncol,1.0E0_realk,matH%p,1,1,DESC_H,0.0E0_realk,matK%p,1,1,DESC_K)

      !inptmpMy^T
      CALL PDM_DSCINIT(DESC_I,matI)
      CALL PDM_DSCINIT(DESC_L,matL)
      CALL PDTRAN(matL%nrow,matL%ncol,1.0E0_realk,matI%p,1,1,DESC_I,0.0E0_realk,matL%p,1,1,DESC_L)

      !inptmpMz^T
      CALL PDM_DSCINIT(DESC_J,matJ)
      CALL PDM_DSCINIT(DESC_M,matM)
      CALL PDTRAN(matM%nrow,matM%ncol,1.0E0_realk,matJ%p,1,1,DESC_J,0.0E0_realk,matM%p,1,1,DESC_M)
      
      call mem_alloc(diagQV,norb)
      call mem_alloc(diagRVx,norb)
      call mem_alloc(diagRVy,norb)
      call mem_alloc(diagRVz,norb)
      diagQV = 0.0E0_realk     
      diagRVx = 0.0E0_realk     
      diagRVy = 0.0E0_realk     
      diagRVz = 0.0E0_realk
      CALL PDLADIAG(matF%nrow,matF%p,1,1,DESC_F, PLUGIN_EXTRACT, diagQV)
      CALL PDLADIAG(matH%nrow,matH%p,1,1,DESC_H, PLUGIN_EXTRACT, diagRVx)
      CALL PDLADIAG(matI%nrow,matI%p,1,1,DESC_I, PLUGIN_EXTRACT, diagRVy)
      CALL PDLADIAG(matJ%nrow,matJ%p,1,1,DESC_J, PLUGIN_EXTRACT, diagRVz)

      call lsmpi_allreduce(diagQV,norb,SLGrid%comm)
      call lsmpi_allreduce(diagRVx,norb,SLGrid%comm)
      call lsmpi_allreduce(diagRVy,norb,SLGrid%comm)
      call lsmpi_allreduce(diagRVz,norb,SLGrid%comm)

      call scalapack_orbspread_hesslin(A,B,C,matD,matE,matF,matG,matH,matI,matJ,matK,matL,matM,&
           & diagRx,diagRy,diagRz,m,spread2,norb,diagQV,diagRVx,diagRVy,diagRVz)

      call mem_dealloc(diagQV)
      call mem_dealloc(diagRVx)
      call mem_dealloc(diagRVy)
      call mem_dealloc(diagRVz)
      call mem_dealloc(diagRx)
      call mem_dealloc(diagRy)
      call mem_dealloc(diagRz)
      call mem_dealloc(spread2)      
      
   CASE(Job_max)
   ! using AF for val and tmp(1:2) for pos to reuse variables
   ! tmp(3) for comm and tmp(4) for ierr 
     AF=-huge(0.0)
     tmp2(1)=1; tmp2(2)=1
     !max localy
     DO j=1,A%localncol
        DO i=1,A%localnrow
           if (A%p(i,j) > AF) then
              AF = A%p(i,j)
              tmp2(1)=i; tmp2(2)=j
           endif
        ENDDO
     ENDDO

     !convert local positions into global positions
     tmp2(1) = indxl2g(tmp2(1),BLOCK_SIZE,SLGrid%myrow,0,SLGrid%nprow)
     tmp2(2) = indxl2g(tmp2(2),BLOCK_SIZE,SLGrid%mycol,0,SLGrid%npcol)
     tmpi=tmp

     !gather local max values and ther position
     call MPI_GATHER(AF,one,MPI_DOUBLE_PRECISION,AB,one,MPI_DOUBLE_PRECISION,zero,SLGrid%comm,ierr)
     call MPI_GATHER(tmp2,two,MPI_INTEGER,n1,two,MPI_INTEGER,zero,SLGrid%comm,ierr)
   CASE(Job_min)
   ! using AF for val and tmp(1:2) for pos to reuse variables
   ! tmp(3) for comm and tmp(4) for ierr 
     AF=huge(0.0)
     tmp2(1)=1; tmp2(2)=1

     !min localy
     DO j=1,A%localncol
        DO i=1,A%localnrow
           if (A%p(i,j) < AF) then
              AF = A%p(i,j)
              tmp2(1)=i; tmp2(2)=j
           endif
        ENDDO
     ENDDO
     !convert local positions into global positions
     tmp2(1) = indxl2g(tmp2(1),BLOCK_SIZE,SLGrid%myrow,0,SLGrid%nprow)
     tmp2(2) = indxl2g(tmp2(2),BLOCK_SIZE,SLGrid%mycol,0,SLGrid%npcol)
     tmpi=tmp

     !gather local max values and ther position
     call MPI_GATHER(AF,one,MPI_DOUBLE_PRECISION,AB,one,MPI_DOUBLE_PRECISION,zero,SLGrid%comm,ierr)
     call MPI_GATHER(tmp2,two,MPI_INTEGER,n1,two,MPI_INTEGER,zero,SLGrid%comm,ierr)

   CASE(Job_absmax)
      AF = 0.0E0_realk
      DO j=1,A%localncol
         DO i=1,A%localnrow
            AF = MAX(AF,ABS(A%p(i,j)))
         ENDDO
      ENDDO
      CALL lsmpi_max_realk_reduction(AF,infpar%master,scalapack_comm)
   CASE(Job_maxdiag)
      CALL PDM_DSCINIT(DESC_A,A)
      AB = 0.0E0_realk
      CALL PDLADIAG(A%nrow,A%p,1,1,DESC_A,PLUGIN_MAX,AB)
      CALL lsmpi_max_realk_reduction(AF,infpar%master,scalapack_comm)
   CASE(Job_outdia_sqnrm2)
      CALL PDM_DSCINIT(DESC_A,A)
      AB = 0.0E0_realk
      CALL PDLADIAG(A%nrow,A%p,1,1,DESC_A,PLUGIN_SQ2,AB)
      CALL DGSUM2D( SLGrid%ictxt,'A','I',1,1,AB,1,0,0)
   CASE(Job_extract_diag)
      CALL PDM_DSCINIT(DESC_A,A)
      call mem_alloc(diag,A%nrow)
      diag = 0.0E0_realk
      CALL PDLADIAG(A%nrow,A%p,1,1,DESC_A,PLUGIN_EXTRACT,diag)
      CALL DGSUM2D( SLGrid%ictxt,'A','I',A%nrow,1,diag,A%ncol,0,0)
      call mem_dealloc(diag)
   CASE(Job_add_to_diag)
      CALL PDM_DSCINIT(DESC_A, A)
      call mem_alloc(diag,A%nrow)
      call ls_mpibcast(diag,A%nrow,infpar%master,scalapack_comm)
      CALL PDLADIAG(A%nrow,A%p,1,1,DESC_A, PLUGIN_ADD2, diag)
      call mem_dealloc(diag)
   CASE(Job_add_identity)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL DGEBR2D(SLGrid%ictxt,'A','I',2,1,AB,2,&
           &SLGrid%myrow,SLGrid%mycol)
      CALL PDLADIAG(A%nrow,A%p,1,1,DESC_A,PLUGIN_ADD,AB)
   CASE(Job_set)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL DGEBR2D(SLGrid%ictxt,'A','I',2,1,AB,2,&
           &SLGrid%myrow,SLGrid%mycol)
      CALL PDLASET('A',A%nrow,A%ncol,AB(1),AB(2),A%p,1,1,DESC_A)
   CASE(Job_diag_f)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL PDM_DSCINIT(DESC_B,B)
      CALL PDM_DSCINIT(DESC_C,C)
      call mem_alloc(diag,A%nrow)
      call mat_scalapack_diag_f_aux(A,B,diag,C,DESC_A,DESC_B,DESC_C)
      call mem_dealloc(diag)
   CASE(Job_dsyev)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL PDM_DSCINIT(DESC_B,B)
      call mem_alloc(diag,A%nrow)
      call mat_scalapack_dsyev_aux(A,B,diag,A%nrow,DESC_A,DESC_B)
      call mem_dealloc(diag)
   CASE(Job_dsyevx)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL ls_mpibcast(ieig,infpar%master,scalapack_comm)
      call mat_scalapack_dsyevx_aux(A,eival,ieig,DESC_A)
   CASE(Job_dpotrf)
      CALL PDM_DSCINIT(DESC_A,A)
      call mat_scalapack_dpotrf_aux(A,DESC_A)
   CASE(Job_chol)
      CALL PDM_DSCINIT(DESC_A,A)
      call mat_scalapack_chol_aux(A,DESC_A)
   CASE(Job_dpotrs)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL PDM_DSCINIT(DESC_B,B)
      call mat_scalapack_dpotrs_aux(A,B,DESC_A,DESC_B)
   CASE(Job_inv)
      CALL PDM_DSCINIT(DESC_A,A)
      call mat_scalapack_inv_aux(A,DESC_A)
   CASE(Job_ao_precond)
      call mem_alloc(diag,A%nrow)
      call mem_alloc(diag2,A%nrow)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL mat_scalapack_ao_precond_aux(A,A%nrow,DESC_A,symm,omega,diag,diag2)
      call mem_dealloc(diag)
      call mem_dealloc(diag2)
   CASE(Job_add_block)
      CALL PDM_DSCINIT(DESC_A, A)
      call ls_mpibcast(TMP,4,infpar%master,scalapack_comm)
      fullrow = TMP(1)
      fullcol = TMP(2)
      insertrow = TMP(3)
      insertcol = TMP(4)
      LLD =  MAX(1,NUMROC(A%nrow,A%nrow,SLGrid%myrow,0,SLGrid%nprow))
      CALL DESCINIT(DESC_AF,A%nrow,A%ncol,A%nrow,A%ncol,0,0,SLGrid%ictxt,LLD,INFO)
      IF(INFO.NE. 0)THEN
         print*,'ERROR IN DESCINIT   INFO = ',INFO
         call lsquit('ERROR IN DESCINIT',-1)
      ENDIF     
      CALL PDGEADD('N',fullrow,fullcol,1.0E0_realk,AF,1,1,DESC_AF, &
           & 1.0E0_realk,A%p,insertrow,insertcol,DESC_A)
   CASE(Job_create_block)
      CALL PDM_DSCINIT(DESC_A, A)
      call ls_mpibcast(TMP,4,infpar%master,scalapack_comm)
      fullrow = TMP(1)
      fullcol = TMP(2)
      insertrow = TMP(3)
      insertcol = TMP(4)
      LLD =  MAX(1,NUMROC(A%nrow,A%nrow,SLGrid%myrow,0,SLGrid%nprow))
      CALL DESCINIT(DESC_AF,A%nrow,A%ncol,A%nrow,A%ncol,0,0,SLGrid%ictxt,LLD,INFO)
      IF(INFO.NE. 0)THEN
         print*,'ERROR IN DESCINIT   INFO = ',INFO
         call lsquit('ERROR IN DESCINIT',-1)
      ENDIF     
      CALL PDGEADD('N',fullrow,fullcol,1.0E0_realk,AF,1,1,DESC_AF, &
           & 0.0E0_realk,A%p,insertrow,insertcol,DESC_A)
   CASE(Job_retrieve_block)
      CALL PDM_DSCINIT(DESC_A,A)
      call ls_mpibcast(TMP,4,infpar%master,scalapack_comm)
      fullrow = TMP(1)
      fullcol = TMP(2)
      insertrow = TMP(3)
      insertcol = TMP(4)
      LLD =  MAX(1,NUMROC(fullrow, A%nrow, SLGrid%myrow,0,SLGrid%nprow))
      CALL DESCINIT(DESC_AF,fullrow,fullcol,fullrow,fullcol,0,0,SLGrid%ictxt,LLD,INFO)
      IF(INFO.NE. 0)THEN
         print*,'ERROR IN DESCINIT   INFO = ',INFO
         call lsquit('ERROR IN DESCINIT',-1)
      ENDIF     
      CALL PDGEADD('N',fullrow,fullcol,1.0_realk,A%p,insertrow,insertcol,DESC_A, &
           & 0.0_realk,AF,1,1,DESC_AF)
   CASE(Job_section)
      CALL PDM_DSCINIT(DESC_A, A)
      CALL PDM_DSCINIT(DESC_B, B) !subA
      call ls_mpibcast(TMP2,2,infpar%master,scalapack_comm)
      CALL PDGEADD('N',B%nrow,B%ncol,1.0_realk,A%p,TMP2(1),TMP2(2),DESC_A, &
               & 0.0_realk,B%p,1,1,DESC_B)
   CASE(Job_insert_section)
      CALL PDM_DSCINIT(DESC_A, A)
      CALL PDM_DSCINIT(DESC_B, B) !subA
      call ls_mpibcast(TMP2,2,infpar%master,scalapack_comm)
      CALL PDGEADD('N',B%nrow,B%ncol,1.0_realk,B%p,1,1,DESC_B, &
               & 0.0_realk,A%p,TMP2(1),TMP2(2),DESC_A)
   CASE(Job_print_global)
      call sleep(scalapack_mynum) !so first slave wait 1 sec, second slave wait for 2 sec
                                  !hopefully the matrix is then printet one block at a time
      call mat_scaLapack_print_local(A)
      call lsmpi_barrier(scalapack_comm)
   CASE(Job_setlowertriangular_zero)
      CALL PDM_DSCINIT(DESC_A, A)
      call scalapack_setlowertriangular_zero_aux(A,DESC_A)
   CASE(Job_scal_dia)
      CALL PDM_DSCINIT(DESC_A, A)
      call ls_mpibcast(AF,infpar%master,scalapack_comm)
      call scalapack_scal_dia_aux(AF,A,DESC_A)
   CASE(Job_scal_dia_vec)
      CALL PDM_DSCINIT(DESC_A, A)
      call mem_alloc(diag3,A%nrow)
      call ls_mpibcast(diag3,A%nrow,infpar%master,scalapack_comm)
      call scalapack_scal_dia_vec_aux(diag3,A,DESC_A,A%nrow)
      call mem_dealloc(diag3)
   CASE(Job_free)
      CALL FREE_IN_DARRAY(A)      
      nsize1=A%localnrow*A%localncol*mem_realsize
      nsize2=A%nrow*A%ncol*mem_realsize
      call mem_deallocated_mem_type_matrix(nsize1,nsize2)
   CASE(Job_read_from_disk)
      call ls_mpibcast(filename,30,infpar%master,scalapack_comm)
      call ls_mpibcast(gcbasis,infpar%master,scalapack_comm) 
      CALL mat_scalapack_read_single_mat_from_disk_aux(A,filename,gcbasis)
   CASE(Job_write_to_disk)
      call ls_mpibcast(filename,30,infpar%master,scalapack_comm)
      CALL mat_scalapack_write_single_mat_to_disk_aux(A,filename)
   CASE(Job_swaprow)
      CALL PDM_DSCINIT(DESC_A, A)
      call ls_mpibcast(TMP2,2,infpar%master,scalapack_comm)
      Call PDSWAP(A%ncol,A%p,TMP2(1),1,DESC_A,A%nrow,A%p,TMP2(2),1,DESC_A,A%nrow)
   CASE(Job_dgesvd)
      CALL PDM_DSCINIT(DESC_A,A)
      CALL PDM_DSCINIT(DESC_B,B)
      CALL PDM_DSCINIT(DESC_C,C)
      n = MIN(A%nrow,A%ncol)
      call mem_alloc(diag,n)
      call mat_scalapack_dgesvd_aux(A,DESC_A,B,DESC_B,C,DESC_C,n,diag)
      call mem_dealloc(diag)
   CASE DEFAULT
      print *,'PDM_SLAVE Job unknown: ',job
   END SELECT
   
#endif
 END SUBROUTINE PDM_SLAVE

 SUBROUTINE PDM_GRIDEXIT()
   use matrix_operations_scalapack
   use memory_handling
   use matrix_module
   use lsparameters
#ifdef VAR_MPI
   use infpar_module
   use lsmpi_type
   use lsmpi_Bcast
   use lsmpi_param
#endif
   IMPLICIT NONE
   INTEGER :: IERR   
#ifdef VAR_SCALAPACK  
   call ls_mpibcast(GRIDEXIT,infpar%master,MPI_COMM_LSDALTON)
   ENTRY PDM_GRIDEXIT_SLAVE
   CALL BLACS_GRIDEXIT( SLGrid%ictxt )
   CALL BLACS_EXIT( 1 )
   CALL DARRAY_FREEALL
   CALL DARRAY_NULLIFY
#endif      
   call GRIDINFO_FREE()
 END SUBROUTINE PDM_GRIDEXIT

