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
      & lsutil_lstensor_to_scalapackACC,&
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
   call mem_dealloc(TmpScalapackMat)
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
   call mem_dealloc(TmpScalapackMat)
   TmpScalapackMatAllocated = .FALSE.
ELSE
   call lsquit('LSUTIL_SCALAPACK_RETRIEVE2 error ',-1)
ENDIF
#else
call lsquit('LSUTIL_SCALAPACK_RETRIEVE2 require ScaLapack',-1)
#endif
#endif
end subroutine LSUTIL_SCALAPACK_RETRIEVE2

subroutine lsutil_lstensor_to_scalapack(tensor,mynum,comm,II,JJ,PermuteResultTensor)
implicit none
type(lstensor) :: tensor
INTEGER(kind=ls_mpik),intent(in)   :: comm,mynum
integer :: II,JJ
logical :: PermuteResultTensor
!
integer :: TMP(tensor%nLSAO),I,n1,n2,maxBat,maxAng,s1,s2,mynum2,job,S1A,S2A,J
TYPE(LSAOTENSOR),pointer    :: lsao
REAL(REALK),pointer     :: elms(:)
REAL(REALK),pointer     :: elms2(:,:,:)
integer :: DIM,nelms,IATOM1,IATOM2
integer :: nbat1,nbat2,Jbat,Ibat,offset2,offset1,JORB
integer :: Iangmom,Jangmom,nOrbA,nOrbB,sA,sB,IMAT,IELM,IORB
integer :: II2,JJ2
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

      maxBat = tensor%LSAO(I)%maxBat
      maxAng = tensor%LSAO(I)%maxAng 
      s1 = tensor%LSAO(I)%startGlobalOrb(1+(II-1)*maxAng*maxBat)
      s2 = tensor%LSAO(I)%startGlobalOrb(1+(JJ-1)*maxAng*maxBat)
      IF(PermuteResultTensor)THEN
         IF(s1.GT.s2)THEN !Lower triangular part 
            !We switch 
            II2 = JJ
            JJ2 = II
            s1 = tensor%LSAO(I)%startGlobalOrb(1+(II2-1)*maxAng*maxBat)
            s2 = tensor%LSAO(I)%startGlobalOrb(1+(JJ2-1)*maxAng*maxBat)
         ELSE !upper triangular part
            II2 = II
            JJ2 = JJ
         ENDIF
      ELSE !upper triangular part
         II2 = II
         JJ2 = JJ
      ENDIF
      n1 = tensor%LSAO(I)%nLocal(II2)
      n2 = tensor%LSAO(I)%nLocal(JJ2)


      IATOM1 = tensor%LSAO(I)%ATOM(II2)
      IATOM2 = tensor%LSAO(I)%ATOM(JJ2)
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
      IF(maxAng.NE.1)THEN
         !In the case of family type basis set we need to reorder the TENSOR%LSAO(I)%elms 
         !to correspond to the family basisset orientation. 
         call mem_alloc(elms2,n1,n2,nTmpScalapackMat)
         IF(PermuteResultTensor)THEN
            IF(s1.EQ.s2)THEN 
               !the Matrix have had its lower tridiagonal part set to zero
               !when we reorder this could/will affect in a Matrix which nolonger have that 
               !property. This is only a problem on the diagonal so in this case we set
               !the lower diagnal part to the upper diagonal part and 
               !after the reordering we could set it to zero again but no need. 
               call FULL_SYMelms_FROM_TRIANGULARelms3(elms,n1,n2,nTmpScalapackMat)
            ENDIF
         ENDIF
         nbat1 = TENSOR%nAOBATCH(IATOM1,II2)
         nbat2 = TENSOR%nAOBATCH(IATOM2,JJ2)
         IELM = 0
         DO IMAT = 1,nTmpScalapackMat
          DO Jbat = 1,nbat2
           offset2 = (Jbat-1)*maxAng+(JJ2-1)*maxBat*maxAng
           DO Jangmom = 1,lsao%nAngmom(Jbat+(JJ2-1)*maxBat)
            nOrbB = lsao%nOrb(Jangmom+offset2)
            sB = lsao%startGlobalOrb(Jangmom+offset2)&
                 & - lsao%startGlobalOrb(1+(JJ2-1)*maxBat*maxAng)

            DO JORB = 1,nOrbB
             DO Ibat = 1,nbat1
              offset1 = (Ibat-1)*maxAng+(II2-1)*maxBat*maxAng
              DO Iangmom = 1,lsao%nAngmom(Ibat+(II2-1)*maxBat)
               nOrbA = lsao%nOrb(Iangmom+offset1)
               sA = lsao%startGlobalOrb(Iangmom+offset1)&
                    & - lsao%startGlobalOrb(1+(II2-1)*maxBat*maxAng)
               DO IORB = 1,nOrbA
                  IELM = IELM+1
                  elms2(sA+IORB,sB+JORB,IMAT) = elms(IELM)
 
               ENDDO
              ENDDO
             ENDDO
            ENDDO
           ENDDO
          ENDDO
         ENDDO
         IELM = 0
         DO IMAT = 1,nTmpScalapackMat
            DO JORB = 1,n2
               DO IORB = 1,n1
                  IELM = IELM + 1
                  elms(IELM) = elms2(IORB,JORB,IMAT)
               ENDDO
            ENDDO
         ENDDO
         call mem_dealloc(elms2)
      ENDIF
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
ENDDO
#else
call lsquit('lsutil_lstensor_to_scalapack require ScaLapack',-1)
#endif
#endif

!call lsmpi_barrier(scalapack_comm)
!print*,'FINISHED INSIDE lsutil_lstensor_to_scalapack  MYNUM',mynum
!call lsquit('lsutil_lstensor_to_scalapack TEST DONE',-1)

end subroutine lsutil_lstensor_to_scalapack

!All nodes may have contribution to the same block Therefore this version
!builds a block containing several atoms (ndimA,ndimB < BLOCK_SIZE**2)
!Performs a reduction on the block followed by a add_block
subroutine lsutil_lstensor_to_scalapackACC(tensor,mynum,comm,II,JJ,PermuteResultTensor)
implicit none
type(lstensor) :: tensor
INTEGER(kind=ls_mpik),intent(in)   :: comm,mynum
integer :: II,JJ
logical :: PermuteResultTensor
!
integer :: TMP(tensor%nLSAO),I,n1,n2,maxBat,maxAng,s1,s2,mynum2,job,S1A,S2A,J
TYPE(LSAOTENSOR),pointer    :: lsao
REAL(REALK),pointer     :: elms(:)
REAL(REALK),pointer     :: elms2(:,:,:),TmpBlock(:,:,:)
integer :: DIM,nelms
integer :: nbat1,nbat2,Jbat,Ibat,offset2,offset1,JORB
integer :: Iangmom,Jangmom,nOrbA,nOrbB,sA,sB,IMAT,IELM,IORB
integer :: IIn(4),nbastII,JATOM,ndimJ,IATOM
#ifdef VAR_MPI
#ifdef VAR_SCALAPACK  
call lsmpi_barrier(scalapack_comm)

IIn(1)=1
IIn(2)=1
IIn(3)=1
IIn(4)=1

nbastII = TENSOR%nBast(II) 
DO JATOM = 1,TENSOR%nAtom(JJ)
   IIn(JJ)=JATOM
   ndimJ = 0
   FindndimJLoop: DO IATOM=1,TENSOR%nAtom(II) 
      IIn(II)=IATOM
      I = TENSOR%INDEX(IIn(1),IIn(2),IIn(3),IIn(4))
      IF(I.NE.0)THEN
         ndimJ = TENSOR%LSAO(I)%nLocal(JJ)
         maxBat = tensor%LSAO(I)%maxBat
         maxAng = tensor%LSAO(I)%maxAng 
         s2 = tensor%LSAO(I)%startGlobalOrb(1+(JJ-1)*maxAng*maxBat)
         EXIT FindndimJLoop
      ENDIF
   ENDDO FindndimJLoop
   IF(ndimJ.EQ.0)THEN
      call lsquit('ndimJ =0 in lsutil_lstensor_to_scalapackACC',-1)
   ENDIF
   !Build Block(nbastII,ndimJ)
   call mem_alloc(TmpBlock,nbastII,ndimJ,nTmpScalapackMat)
   DO IMAT = 1,nTmpScalapackMat
      DO JORB = 1,ndimJ
         DO IORB = 1,nbastII
            TmpBlock(IORB,JORB,IMAT) = 0.0E0_realk
         ENDDO
      ENDDO
   ENDDO
   DO IATOM = 1,TENSOR%nAtom(II) 
      IIn(II)=IATOM
      I = TENSOR%INDEX(IIn(1),IIn(2),IIn(3),IIn(4))
      IF(I.NE.0)THEN
         lsao => TENSOR%LSAO(I) 
         elms => lsao%elms
         maxBat = tensor%LSAO(I)%maxBat
         maxAng = tensor%LSAO(I)%maxAng 
         s1 = tensor%LSAO(I)%startGlobalOrb(1+(II-1)*maxAng*maxBat)
         n1 = tensor%LSAO(I)%nLocal(II)

         DIM = size(lsao%elms)
         nelms = lsao%nelms
         IF(maxAng.NE.1)THEN
            !In the case of family type basis set we need to reorder the TENSOR%LSAO(I)%elms 
            !to correspond to the family basisset ordering
            nbat1 = TENSOR%nAOBATCH(IATOM,II)
            nbat2 = TENSOR%nAOBATCH(JATOM,JJ)
            
            IELM = 0
            DO IMAT = 1,nTmpScalapackMat
             DO Jbat = 1,nbat2
              offset2 = (Jbat-1)*maxAng+(JJ-1)*maxBat*maxAng
              DO Jangmom = 1,lsao%nAngmom(Jbat+(JJ-1)*maxBat)
               nOrbB = lsao%nOrb(Jangmom+offset2)
               sB = lsao%startGlobalOrb(Jangmom+offset2)&
                    & - lsao%startGlobalOrb(1+(JJ-1)*maxBat*maxAng)
               DO JORB = 1,nOrbB
                DO Ibat = 1,nbat1
                 offset1 = (Ibat-1)*maxAng+(II-1)*maxBat*maxAng
                 DO Iangmom = 1,lsao%nAngmom(Ibat+(II-1)*maxBat)
                  nOrbA = lsao%nOrb(Iangmom+offset1)
                  sA = lsao%startGlobalOrb(Iangmom+offset1)&
                       & - lsao%startGlobalOrb(1+(II-1)*maxBat*maxAng)
                  DO IORB = 1,nOrbA
                   IELM = IELM+1
                   TmpBlock(s1-1+(sA+IORB),sB+JORB,IMAT) = elms(IELM)
                  ENDDO
                 ENDDO
                ENDDO
               ENDDO
              ENDDO
             ENDDO
            ENDDO
         ELSE
            IELM=0
            DO IMAT = 1,nTmpScalapackMat
             DO JORB = 1,ndimJ
              DO IORB = 0,n1-1
                 IELM = IELM + 1
                 TmpBlock(s1+IORB,JORB,IMAT) = elms(IELM)
              ENDDO
             ENDDO
            ENDDO
         ENDIF
      ENDIF
   ENDDO
   !Reduction
   !WARNING WILL NOT WORK WITH AUTO
   call lsmpi_reduction(TmpBlock,nbastII,ndimJ,nTmpScalapackMat,&
        & infpar%master,scalapack_comm)

   IF(infpar%mynum.EQ.infpar%master)THEN
      s1 = 1
      IF(nTmpScalapackMat.GT.1)THEN
         DO J=1,nTmpScalapackMat
            call mat_scalapack_add_block_owner(TmpScalapackMat(J),TmpBlock,nbastII,ndimJ,s1,s2)
         ENDDO
      ELSE
         call mat_scalapack_add_block_owner(TmpScalapackMat(1),TmpBlock,nbastII,ndimJ,s1,s2)
      ENDIF
   ELSE
      IF(nTmpScalapackMat.GT.1)THEN
         DO J=1,nTmpScalapackMat
            call mat_scalapack_add_block_notowner(TmpScalapackMatDummy,infpar%master)
         ENDDO
      ELSE
         call mat_scalapack_add_block_notowner(TmpScalapackMatDummy,infpar%master)
      ENDIF
   ENDIF
   call mem_dealloc(TmpBlock)
ENDDO
#else
call lsquit('lsutil_lstensor_to_scalapack require ScaLapack',-1)
#endif
#endif

!call lsmpi_barrier(scalapack_comm)
!print*,'FINISHED INSIDE lsutil_lstensor_to_scalapack  MYNUM',mynum
!call lsquit('lsutil_lstensor_to_scalapack TEST DONE',-1)

end subroutine lsutil_lstensor_to_scalapackACC

subroutine FULL_SYMelms_FROM_TRIANGULARelms3(elms,dimenA,dimenB,nmat)
  implicit none
  integer :: dimenA,dimenB,nmat
  real(realk),intent(inout) :: elms(dimenA,dimenB,nmat)
  !
  integer :: A,B,IMAT
  Do IMAT = 1,NMAT
     DO B=1,dimenB
        DO A=1,B-1
           elms(B,A,IMAT) = elms(A,B,IMAT)
        ENDDO
     ENDDO
  ENDDO
END subroutine FULL_SYMELMS_FROM_TRIANGULARELMS3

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



