!> @file 
!> contains a Matrix used to save info for scalapack
MODULE lsutil_ScalapackMod
 use precision
 use matrix_module
 use matrix_operations
 use matrix_operations_scalapack
 use LSTENSOR_OPERATIONSMOD
 use LSTENSOR_TYPETYPE
 use infpar_module

 private
 
 public :: lsutil_Scalapack_init_master,&
      & lsutil_Scalapack_init_slave,&
      & lsutil_scalapack_retrieve,&
      & lsutil_lstensor_to_scalapack,&
      & lsutil_Scalapack_print_master,&
      & lsutil_Scalapack_print_slave,&
      & lsutil_symMat_from_triangularMat

 INTERFACE lsutil_scalapack_retrieve
    MODULE PROCEDURE lsutil_scalapack_retrieve1,&
         & lsutil_scalapack_retrieve2
 END INTERFACE lsutil_scalapack_retrieve

 type(matrix),pointer,save :: TmpScalapackMat(:) !FIXME NEED TO EXPAND TO ARRAY
 logical :: TmpScalapackMatAllocated
 integer :: nTmpScalapackMat
 type(matrix):: TmpScalapackMatDummy
Contains

subroutine lsutil_scalapack_init_master(n1,n2,nmat)
implicit none
integer,intent(in) :: n1,n2,nmat
!
integer :: I
#ifdef VAR_MPI
#ifdef VAR_SCALAPACK  
TmpScalapackMatAllocated = .TRUE.
nTmpScalapackMat = nmat
call mem_alloc(TmpScalapackMat,nmat)
do I=1,nmat
   call mat_nullify(TmpScalapackMat(I))
   call mat_set_magic_tag(TmpScalapackMat(I))
   call mat_scalapack_init(TmpScalapackMat(I),n1,n2)
   call mat_scalapack_zero(TmpScalapackMat(I))
enddo
#else
call lsquit('lsutil_scalapack_init_master require ScaLapack',-1)
#endif
#endif
end subroutine lsutil_scalapack_init_master

subroutine lsutil_scalapack_init_slave(nmat)
implicit none
integer,intent(in) :: nmat
!
integer :: job,I
#ifdef VAR_MPI
#ifdef VAR_SCALAPACK  
TmpScalapackMatAllocated = .TRUE.
nTmpScalapackMat = nmat
do I=1,nmat
   !call mat_scalapack_init(TmpScalapackMat,n1,n2)
   call ls_mpibcast(job,infpar%master,MPI_COMM_LSDALTON)
   IF(PDMSLAVE.NE.job)call lsquit('MPI sync error1 in lsutil_scalapack_init_slave',-1)
   IF(scalapack_member)THEN   
      call PDM_SLAVE()
   ENDIF

   !call mat_scalapack_zero(TmpScalapackMat)
   call ls_mpibcast(job,infpar%master,MPI_COMM_LSDALTON)
   IF(PDMSLAVE.NE.job)call lsquit('MPI sync error2 in lsutil_scalapack_init_slave',-1)
   IF(scalapack_member)THEN   
      call PDM_SLAVE()
   ENDIF
enddo
#else
call lsquit('lsutil_scalapack_init_slave require ScaLapack',-1)
#endif
#endif
end subroutine lsutil_scalapack_init_slave

subroutine lsutil_scalapack_retrieve1(A)
implicit none
type(matrix) :: A
#ifdef VAR_MPI
#ifdef VAR_SCALAPACK  
IF(TmpScalapackMatAllocated)THEN
   IF(nTmpScalapackMat.NE.1)THEN
      call lsquit('dim mismatch LSUTIL_SCALAPACK_RETRIEVE',-1)
   ENDIF
   call mat_assign(A,TmpScalapackMat(1))
   call mat_free(TmpScalapackMat(1))
   TmpScalapackMatAllocated = .FALSE.
ELSE
   call lsquit('LSUTIL_SCALAPACK_RETRIEVE1 error ',-1)
ENDIF
#else
call lsquit('LSUTIL_SCALAPACK_RETRIEVE1 require ScaLapack',-1)
#endif
#endif
end subroutine LSUTIL_SCALAPACK_RETRIEVE1

subroutine lsutil_scalapack_retrieve2(A)
implicit none
type(matrix) :: A(nTmpScalapackMat)
!
integer :: I
#ifdef VAR_MPI
#ifdef VAR_SCALAPACK  
IF(TmpScalapackMatAllocated)THEN
   DO I=1,nTmpScalapackMat
      call mat_assign(A(I),TmpScalapackMat(I))
      call mat_free(TmpScalapackMat(I))
   ENDDO
   TmpScalapackMatAllocated = .FALSE.
ELSE
   call lsquit('LSUTIL_SCALAPACK_RETRIEVE2 error ',-1)
ENDIF
#else
call lsquit('LSUTIL_SCALAPACK_RETRIEVE2 require ScaLapack',-1)
#endif
#endif
end subroutine LSUTIL_SCALAPACK_RETRIEVE2

subroutine lsutil_lstensor_to_scalapack(tensor,mynum,comm,II,JJ)
implicit none
type(lstensor) :: tensor
INTEGER(kind=ls_mpik),intent(in)   :: comm,mynum
integer :: II,JJ
!
integer :: TMP(tensor%nLSAO),I,n1,n2,maxBat,maxAng,s1,s2,mynum2,job,S1A,S2A,J
TYPE(LSAOTENSOR),pointer    :: lsao
REAL(REALK),pointer     :: elms(:)
integer :: DIM,nelms,IATOM1,IATOM2
#ifdef VAR_MPI
#ifdef VAR_SCALAPACK  
call lsmpi_barrier(scalapack_comm)
!IF(infpar%mynum.EQ.0)THEN
!   print*,'XXX PRINT GLOBAL BEFORE :  '
!   call mat_scalapack_print_global(TmpScalapackMat)
!ELSE
!   call ls_mpibcast(job,infpar%master,MPI_COMM_LSDALTON)
!   IF(PDMSLAVE.NE.job)call lsquit('MPI sync error2 in lsutil_scalapack_init_slave',-1)
!   IF(scalapack_member)THEN   
!      call PDM_SLAVE()
!   ENDIF
!ENDIF

!call lsmpi_barrier(scalapack_comm)

DO I=1,tensor%nLSAO   
   TMP(I) = 0
ENDDO
MYNUM2 = MYNUM
DO I=1,tensor%nLSAO   
   IF(tensor%LSAO(I)%GLSAOindex.NE.0)TMP(I) = MYNUM2
ENDDO
!call lsmpi_reduction(TMP,tensor%nLSAO,infpar%master,comm)
!call ls_mpibcast(TMP,tensor%nLSAO,infpar%master,comm)
call lsmpi_allreduce(TMP,tensor%nLSAO,comm)

DO I=1,tensor%nLSAO

!   print*,'XXX I=',I,'TMP(I)',TMP(I),'infpar%mynum',infpar%mynum,'mynum',mynum
   IF(TMP(I).EQ.infpar%mynum)THEN
!      print*,'XXX I mynum=',mynum,' OWNER'

      n1 = tensor%LSAO(I)%nLocal(II)
      n2 = tensor%LSAO(I)%nLocal(JJ)
      maxBat = tensor%LSAO(I)%maxBat
      maxAng = tensor%LSAO(I)%maxAng 
      s1A = tensor%LSAO(I)%startLocalOrb(1+(II-1)*maxAng*maxBat)
      s2A = tensor%LSAO(I)%startLocalOrb(1+(JJ-1)*maxAng*maxBat)
      s1 = tensor%LSAO(I)%startGlobalOrb(1+(II-1)*maxAng*maxBat)
      s2 = tensor%LSAO(I)%startGlobalOrb(1+(JJ-1)*maxAng*maxBat)
      IATOM1 = tensor%LSAO(I)%ATOM(II)
      IATOM2 = tensor%LSAO(I)%ATOM(JJ)
!      print*,'XXX II,JJ',II,JJ,'IATOM1,IATOM2',IATOM1,IATOM2

!      print*,'XXX n1,n2,s1,s2',n1,n2,s1,s2

      !This is my block
!      print*,'XXX GLOBAL DIMS:',size(tensor%LSAO(I)%elms),tensor%LSAO(I)%nelms
!      print*,'XXX GLOBAL s1,s2',s1,s2
!      print*,'XXX OWNER',TMP(I),'   ',n1,n2
!      call ls_output(tensor%LSAO(I)%elms,1,n1,1,n2,n1,n2,1,6)
!      print*,'XXX OWNER  elms:',tensor%LSAO(I)%elms

!      Then Loop over collums 
      lsao => TENSOR%LSAO(I) 
      elms => lsao%elms
      DIM = size(lsao%elms)
      nelms = lsao%nelms
!      print*,'XXX nelms',nelms,'DIM',DIM
      IF(maxAng.EQ.1)THEN 
         IF(infpar%mynum.EQ.infpar%master)THEN
            IF(nTmpScalapackMat.GT.1)THEN
               DO J=1,nTmpScalapackMat
                  call mat_scalapack_add_block_owner(TmpScalapackMat(J),&
                       & tensor%LSAO(I)%elms(1+(J-1)*nelms:J*nelms),n1,n2,s1,s2)
               ENDDO
            ELSE
               call mat_scalapack_add_block_owner(TmpScalapackMat(1),tensor%LSAO(I)%elms,&
                    & n1,n2,s1,s2)
            ENDIF
         ELSE
            IF(nTmpScalapackMat.GT.1)THEN
               DO J=1,nTmpScalapackMat
                  call mat_scalapack_add_block_owner(TmpScalapackMatDummy,&
                       & tensor%LSAO(I)%elms(1+(J-1)*nelms:J*nelms),n1,n2,s1,s2)
               ENDDO
            ELSE
               call mat_scalapack_add_block_owner(TmpScalapackMatDummy,tensor%LSAO(I)%elms,&
                    & n1,n2,s1,s2)
            ENDIF
         ENDIF
      ELSE
         !May need to reorder block 
!         nbat1 = TENSOR%nAOBATCH(IATOM,1)
!         nbat2 = TENSOR%nAOBATCH(JATOM,2)
!         DO IMAT = 1,nmat
!          DO Jbat = 1,nbat2
!           offset2 = (Jbat-1)*maxAng+maxBat*maxAng
!           DO Jangmom = 1,lsao%nAngmom(Jbat+maxBat)
!            nOrbB = lsao%nOrb(Jangmom+offset2)
!            sB = lsao%startGlobalOrb(Jangmom+offset2)
!            DO JORB = 0,nOrbB-1
!             MATINDEX(2)=sB+JORB
!             DO Ibat = 1,nbat1
!              offset1 = (Ibat-1)*maxAng
!              DO Iangmom = 1,lsao%nAngmom(Ibat)
!               nOrbA = lsao%nOrb(Iangmom+offset1)
!               sA = lsao%startGlobalOrb(Iangmom+offset1)
!               call mat_scalapack_add_block_owner(TmpScalapackMat,tensor%LSAO(I)%elms,&
!                    & n1,n2,s1,s2)!
!
!                    call FuncLstSub(nOrbA,sA,sB+JORB,IMAT,IELM,elms,dim,&
!                         & DIMI,DIMJ,nROW,MATINDEX,nelms,LSTAUX)
         call lsquit('family ',-1)
      ENDIF
   ELSE
!      print*,'XXX I mynum=',mynum,'NOT OWNER'

      !      print*,'XXX mat_scalapack_add_block_notowner   OWNER',TMP(I)
      IF(infpar%mynum.EQ.infpar%master)THEN
         IF(nTmpScalapackMat.GT.1)THEN
            DO J=1,nTmpScalapackMat
               call mat_scalapack_add_block_notowner(TmpScalapackMat(J),TMP(I))
            ENDDO
         ELSE
            call mat_scalapack_add_block_notowner(TmpScalapackMat(1),TMP(I))
         ENDIF
      ELSE
         IF(nTmpScalapackMat.GT.1)THEN
            DO J=1,nTmpScalapackMat
               call mat_scalapack_add_block_notowner(TmpScalapackMatDummy,TMP(I))
            ENDDO
         ELSE
            call mat_scalapack_add_block_notowner(TmpScalapackMatDummy,TMP(I))
         ENDIF
      ENDIF
   ENDIF
!   call lsmpi_barrier(scalapack_comm)
!   print*,'XXX I=',I,' og nLSAO',tensor%nLSAO
ENDDO
#else
call lsquit('lsutil_lstensor_to_scalapack require ScaLapack',-1)
#endif
#endif

!call lsmpi_barrier(scalapack_comm)
!print*,'FINISHED INSIDE lsutil_lstensor_to_scalapack  MYNUM',mynum
!call lsquit('lsutil_lstensor_to_scalapack TEST DONE',-1)

end subroutine lsutil_lstensor_to_scalapack

subroutine lsutil_scalapack_print_master()
implicit none
#ifdef VAR_MPI
#ifdef VAR_SCALAPACK  
print*,'MASTER print mat_print:  '
call lsmpi_barrier(scalapack_comm)
call mat_scalapack_print_global(TmpScalapackMat(1))
#else
call lsquit('lsutil_scalapack_print_master require ScaLapack',-1)
#endif
#endif
end subroutine lsutil_scalapack_print_master

subroutine lsutil_scalapack_print_slave()
implicit none
integer :: job
#ifdef VAR_MPI
#ifdef VAR_SCALAPACK  
call lsmpi_barrier(scalapack_comm)

print*,'SLAVE print mat_print_global:  '
call ls_mpibcast(job,infpar%master,MPI_COMM_LSDALTON)
IF(PDMSLAVE.NE.job)call lsquit('MPI sync error2 in lsutil_scalapack_init_slave',-1)
IF(scalapack_member)THEN   
   call PDM_SLAVE()
ENDIF
#else
call lsquit('lsutil_scalapack_print_slave require ScaLapack',-1)
#endif
#endif
end subroutine lsutil_scalapack_print_slave

END MODULE Lsutil_ScalapackMod



