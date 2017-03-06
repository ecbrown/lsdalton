!> @file
!> Perform several energy contractions of F12 fitting coefficients
!> \author Thomas Kjaergaard

module f12ri_energycontraction_module
  use precision
!  use lstiming
#ifdef VAR_MPI
  use infpar_module
  use lsmpi_bcast,only: ls_mpibcast
#endif
  use memory_handling

!DEC DEPENDENCISE
  use ri_util_module

  private

  public :: F12RIUTILCoef1112,F12RIUTILCoef1232,&
       & F12RIUTILCoef1234, extractSub3dimAOS2EOS, &
       & extractSub3dim, extractSub3dimSpecial,&
       & F12RIUTILSingle,F12RIUTILSingle2,&
       & F12UTIL_B2B3, F12RIUTIL_CCSDF12_V1b,&
       & F12RIUTIL_CCSDF12_V1a, F12RIUTIL_CCSDF12_V2a,&
       & F12RIUTIL_CCSDF12_V2b, F12RIUTIL_CCSDF12_V3aV4a,&
       & F12RIUTIL_CCSDF12_V3bV4b, F12RIUTIL_CCSDF12_C1aC2a,&
       & F12RIUTIL_MP2F12_C1C2_canonical, F12RIUTIL_MP2F12_C3,&
       & F12RIUTIL_MP2F12_C1C2_dec, BuildF12RtildeCoef
  
!,contractcoeff1112v2

!TODO: GPU - UseGPU 
!      OpenMP/OpenACC
!      Lij, Rij,... as input 
contains
  
  ! (Calpha1*Calpha1)*(Calpha1*Calpha2)
  !  Contracted like this
  !  sum_ijrq  [sum_alpha (ri|alpha)(alpha|qj)]*[sum_beta (ri|beta)(beta|qj)]
  !  sum_ijrq  [sum_alpha (ri|alpha)(alpha|qj)]*[sum_beta (rj|beta)(beta|qi)]
  !  sum_ijrq  [sum_alpha (rj|alpha)(alpha|qi)]*[sum_beta (rj|beta)(beta|qi)]
  !  sum_ijrq  [sum_alpha (rj|alpha)(alpha|qi)]*[sum_beta (ri|beta)(beta|qj)]
  !
  !  sum_ijrq  Lij(r,q) * Rij(r,q) 
  !  sum_ijrq  Lij(r,q) * Rji(r,q) 
  !  sum_ijrq  Lji(r,q) * Rji(r,q) 
  !  sum_ijrq  Lji(r,q) * Rij(r,q) 
  
  !  Lij(r,q) = sum_alpha (ri|alpha)(alpha|qj)
  !  Rij(r,q) = sum_alpha (ri|alpha)(alpha|qj)
  
  ! in case of MPI we MPI parallize beta - each node calculate the contribution
  ! which arise from the betas it has assigned. 
  ! This means each node have to build the full alpha summation 
  ! So we Bcast Calpha1 in this case
!> \brief Perform F12 energy contraction (Calpha1*Calpha1)*(Calpha1*Calpha2) 
!> \author Thomas Kjaergaard
!> \date Marts 2017
  subroutine F12RIUTILCoef1112(NBA,&
       & Calpha1,ndim12,ndim13,Calpha2,ndim22,ndim23,&
       & Energy,offset1,offset2,SlavesAwake,use_bg_buf,&
       & numnodes,nAuxMPI,mynum,KVAL,noccpair,do1122,doX2)
    implicit none
    integer,intent(in) :: ndim12,ndim13,ndim22,ndim23,NBA
    integer,intent(in) :: numnodes,mynum,offset1,offset2,noccpair
    integer,intent(in) :: KVAL(3,noccpair)
    real(realk),intent(inout) :: Calpha1(NBA*ndim12*ndim13)
    real(realk),intent(in)    :: Calpha2(NBA*ndim22*ndim23)
    real(realk),intent(inout) :: Energy
    logical,intent(in) :: SlavesAwake,use_bg_buf,do1122,doX2
    integer,intent(in) :: nAuxMPI(numnodes)    
    !local variables
#ifdef VAR_MPI
    integer :: inode,nbuf1,NBA2
    integer(kind=ls_mpik) :: node
    integer(kind=long) :: nsize1
    real(realk) :: EnergyTmp
    real(realk),pointer :: CalphaMPI1(:)
#endif
    IF(SlavesAwake)THEN
#ifdef VAR_MPI
       Energy  = 0.0E0_realk
       DO inode = 1,numnodes
          nbuf1 = nAuxMPI(inode)
          NBA2 = nAuxMPI(inode)           !dimension of chunk we are working on 
          nsize1 = nbuf1*ndim12*ndim13    !Calpha1(NBA,ndim12,ndim13)
          IF(mynum.EQ.inode-1)THEN
             !I Bcast My Own Calpha1
             node = mynum            
             call ls_mpibcast(Calpha1,nsize1,node,infpar%lg_comm)
             call ContractCoeff1112(nBA,Calpha1,ndim12,ndim13,Calpha2,ndim22,ndim23,EnergyTmp,&
                  & offset1,offset2,Kval,noccpair,do1122,doX2)
          ELSE
             node = inode-1
             !recieve Calpha1 from a different node
             IF(use_bg_buf)THEN
                call mem_pseudo_alloc(CalphaMPI1,nsize1) 
             ELSE
                call mem_alloc(CalphaMPI1,nsize1)
             ENDIF
             call ls_mpibcast(CalphaMPI1,nsize1,node,infpar%lg_comm)
             call ContractCoeff1112MPI(nBA,Calpha1,ndim12,ndim13,Calpha2,ndim22,ndim23,&
                  & EnergyTmp,offset1,offset2,kval,noccpair,do1122,doX2,&
                  & NBA2,CalphaMPI1)
             IF(use_bg_buf)THEN
                call mem_pseudo_dealloc(CalphaMPI1)
             ELSE
                call mem_dealloc(CalphaMPI1)
             ENDIF
          ENDIF
          Energy = Energy + EnergyTmp
       ENDDO
#else
       call lsquit('F12RIUTILCoef1112 SlavesAwake=.TRUE. require MPI',-1)
#endif
    ELSE
       call ContractCoeff1112(nBA,Calpha1,ndim12,ndim13,Calpha2,ndim22,ndim23,&
            & Energy,offset1,offset2,Kval,noccpair,do1122,doX2)
    ENDIF
  end subroutine F12RIUTILCoef1112

  ! (Calpha1*Calpha2)*(Calpha2*Calpha3)
  ! Bcast Calpha1,Calpha2
  !> \brief Perform F12 energy contraction (Calpha1*Calpha2)*(Calpha2*Calpha3) 
  !> \author Thomas Kjaergaard
  !> \date Marts 2017
  subroutine F12RIUTILCoef1232(nBA,&
       & Calpha1,ndim12,ndim13,Calpha2,ndim22,ndim23,&
       & Calpha3,ndim32,ndim33,Energy,offset1,offset2,SlavesAwake,use_bg_buf,&
       & numnodes,nAuxMPI,mynum,Kval,noccpair)
    implicit none
    integer,intent(in) :: ndim12,ndim13,ndim22,ndim23,ndim32,ndim33,NBA,noccpair
    integer,intent(in) :: KVAL(3,noccpair)
    real(realk),intent(inout) :: Calpha1(NBA*ndim12*ndim13)
    real(realk),intent(inout) :: Calpha2(NBA*ndim22*ndim23)
    real(realk),intent(in) :: Calpha3(NBA*ndim32*ndim33)
    real(realk),intent(inout) :: Energy
    logical,intent(in) :: SlavesAwake,use_bg_buf
    integer,intent(in) :: numnodes,mynum,offset1,offset2    
    integer,intent(in) :: nAuxMPI(numnodes)
    !local variables
#ifdef VAR_MPI
    integer :: nbuf1,NBA2,inode
    integer(kind=ls_mpik) :: node
    integer(kind=long) :: nsize1,nsize2
    real(realk) :: EnergyTmp
    real(realk),pointer :: CalphaMPI1(:),CalphaMPI2(:)
#endif
    IF(SlavesAwake)THEN
#ifdef VAR_MPI
       Energy  = 0.0E0_realk
       DO inode = 1,numnodes
          nbuf1 = nAuxMPI(inode)
          NBA2 = nAuxMPI(inode)           !dimension of chunk we are working on 
          nsize1 = nbuf1*ndim12*ndim13    !Calpha1(NBA,ndim12,ndim13)
          nsize2 = nbuf1*ndim22*ndim23    !Calpha2(NBA,ndim22,ndim23)          
          IF(mynum.EQ.inode-1)THEN
             !I Bcast My Own Calpha1,Calpha2
             node = mynum            
             call ls_mpibcast(Calpha1,nsize1,node,infpar%lg_comm)
             call ls_mpibcast(Calpha2,nsize2,node,infpar%lg_comm)
             call ContractCoeff1232(nBA,Calpha1,ndim12,ndim13,Calpha2,ndim22,ndim23,&
                  & Calpha3,ndim32,ndim33,EnergyTmp,offset1,offset2,Kval,noccpair)
          ELSE
             node = inode-1
             !recieve Calpha1 and Calpha2 from a different node
             IF(use_bg_buf)THEN
                call mem_pseudo_alloc(CalphaMPI1,nsize1) 
                call mem_pseudo_alloc(CalphaMPI2,nsize2)
             ELSE
                call mem_alloc(CalphaMPI1,nsize1)
                call mem_alloc(CalphaMPI2,nsize2)
             ENDIF
             call ls_mpibcast(CalphaMPI1,nsize1,node,infpar%lg_comm)
             call ls_mpibcast(CalphaMPI2,nsize2,node,infpar%lg_comm)
             call ContractCoeff1232MPI(nBA,Calpha1,ndim12,ndim13,Calpha2,ndim22,ndim23,&
                  & Calpha3,ndim32,ndim33,EnergyTmp,offset1,offset2,Kval,noccpair,&
                  & NBA2,CalphaMPI1,CalphaMPI2)             
             IF(use_bg_buf)THEN
                call mem_pseudo_dealloc(CalphaMPI2)
                call mem_pseudo_dealloc(CalphaMPI1)
             ELSE
                call mem_dealloc(CalphaMPI1)
                call mem_dealloc(CalphaMPI2)
             ENDIF
          ENDIF
          Energy = Energy + EnergyTmp
       ENDDO
#else
       call lsquit('GeneralTwo4CenterDECF12RICoef1223 SlavesAwake=.TRUE. require MPI',-1)
#endif
    ELSE
       call ContractCoeff1232(nBA,Calpha1,ndim12,ndim13,Calpha2,ndim22,ndim23,&
            & Calpha3,ndim32,ndim33,Energy,offset1,offset2,Kval,noccpair)
    ENDIF
 end subroutine F12RIUTILCoef1232

  !> \brief Perform F12 energy contraction (Calpha1*Calpha2)*(Calpha3*Calpha4) 
  !> \author Thomas Kjaergaard
  !> \date Marts 2017
  subroutine F12RIUTILCoef1234(nBA,&
       & Calpha1,ndim12,ndim13,Calpha2,ndim22,ndim23,&
       & Calpha3,ndim32,ndim33,Calpha4,ndim42,ndim43,&
       & Energy1,Energy2,offset1,offset2,SlavesAwake,use_bg_buf,&
       & numnodes,nAuxMPI,mynum,Kval,noccpair,doX3X4)
    implicit none
    integer,intent(in) :: ndim12,ndim13,ndim22,ndim23,ndim32,ndim33,NBA,noccpair
    integer,intent(in) :: KVAL(3,noccpair),ndim42,ndim43
    real(realk),intent(inout) :: Calpha1(NBA*ndim12*ndim13)
    real(realk),intent(inout) :: Calpha2(NBA*ndim22*ndim23)
    real(realk),intent(in) :: Calpha3(NBA*ndim32*ndim33)
    real(realk),intent(in) :: Calpha4(NBA*ndim42*ndim43)
    real(realk),intent(inout) :: Energy1,Energy2
    logical,intent(in) :: SlavesAwake,use_bg_buf,doX3X4
    integer,intent(in) :: numnodes,mynum,offset1,offset2    
    integer,intent(in) :: nAuxMPI(numnodes)
    !local variables
#ifdef VAR_MPI
    integer :: nbuf1,NBA2,inode
    integer(kind=ls_mpik) :: node
    integer(kind=long) :: nsize1,nsize2
    real(realk) :: Energy1Tmp,Energy2Tmp
    real(realk),pointer :: CalphaMPI1(:),CalphaMPI2(:)
#endif
    IF(SlavesAwake)THEN
#ifdef VAR_MPI
       Energy1  = 0.0E0_realk
       Energy2  = 0.0E0_realk
       DO inode = 1,numnodes
          nbuf1 = nAuxMPI(inode)
          NBA2 = nAuxMPI(inode)           !dimension of chunk we are working on 
          nsize1 = nbuf1*ndim12*ndim13    !Calpha1(NBA,ndim12,ndim13)
          nsize2 = nbuf1*ndim22*ndim23    !Calpha2(NBA,ndim22,ndim23)          
          IF(mynum.EQ.inode-1)THEN
             !I Bcast My Own Calpha1,Calpha2
             node = mynum            
             call ls_mpibcast(Calpha1,nsize1,node,infpar%lg_comm)
             call ls_mpibcast(Calpha2,nsize2,node,infpar%lg_comm)
             call ContractCoeff1234(nBA,Calpha1,ndim12,ndim13,Calpha2,ndim22,ndim23,&
                  & NBA,Calpha3,ndim32,ndim33,Calpha4,ndim42,ndim43,&
                  & Energy1Tmp,Energy2Tmp,offset1,offset2,Kval,noccpair,doX3X4)
          ELSE
             node = inode-1
             !recieve Calpha1 and Calpha2 from a different node
             IF(use_bg_buf)THEN
                call mem_pseudo_alloc(CalphaMPI1,nsize1) 
                call mem_pseudo_alloc(CalphaMPI2,nsize2)
             ELSE
                call mem_alloc(CalphaMPI1,nsize1)
                call mem_alloc(CalphaMPI2,nsize2)
             ENDIF
             call ls_mpibcast(CalphaMPI1,nsize1,node,infpar%lg_comm)
             call ls_mpibcast(CalphaMPI2,nsize2,node,infpar%lg_comm)
             IF(doX3X4)THEN
                call ContractCoeff1234X3X4MPI(nBA,Calpha1,ndim12,ndim13,Calpha2,ndim22,ndim23,&
                     & NBA,Calpha3,ndim32,ndim33,Calpha4,ndim42,ndim43,&
                     & Energy1Tmp,Energy2Tmp,offset1,offset2,Kval,noccpair,doX3X4,&
                     & nBA2,CalphaMPI1,CalphaMPI2)
             ELSE
                call ContractCoeff1234(nBA2,CalphaMPI1,ndim12,ndim13,CalphaMPI2,ndim22,ndim23,&
                     & NBA,Calpha3,ndim32,ndim33,Calpha4,ndim42,ndim43,&
                     & Energy1Tmp,Energy2Tmp,offset1,offset2,Kval,noccpair,doX3X4)
             ENDIF
             IF(use_bg_buf)THEN
                call mem_pseudo_dealloc(CalphaMPI2)
                call mem_pseudo_dealloc(CalphaMPI1)
             ELSE
                call mem_dealloc(CalphaMPI1)
                call mem_dealloc(CalphaMPI2)
             ENDIF
          ENDIF
          Energy1 = Energy1 + Energy1Tmp
          Energy2 = Energy2 + Energy2Tmp
       ENDDO
#else
       call lsquit('GeneralTwo4CenterDECF12RICoef1223 SlavesAwake=.TRUE. require MPI',-1)
#endif
    ELSE
       call ContractCoeff1234(nBA,Calpha1,ndim12,ndim13,Calpha2,ndim22,ndim23,&
            & NBA,Calpha3,ndim32,ndim33,Calpha4,ndim42,ndim43,&
            & Energy1,Energy2,offset1,offset2,Kval,noccpair,doX3X4)
    ENDIF
  end subroutine F12RIUTILCoef1234

  !> \brief Perform F12 energy contraction Calpha1*Calpha1
  !> \author Thomas Kjaergaard
  !> \date Marts 2017
  subroutine F12RIUTILSingle(NBA,n2,n3,Calpha,Kval,noccpair,EJ,EK)
    implicit none
    integer,intent(in)        :: nBA,n2,n3,noccpair
    integer,intent(in)        :: KVAL(3,noccpair)
    real(realk),intent(in)    :: Calpha(nBA,n2,n3)
    real(realk),intent(inout) :: EJ,EK
    !local variables
    integer :: IJ,I,ALPHA,J
    EK = 0.0E0_realk
    EJ = 0.0E0_realk
    !$OMP PARALLEL DO DEFAULT(none) PRIVATE(IJ,I,J,&
    !$OMP ALPHA) SHARED(Calpha,nba,kval,noccpair) REDUCTION(+:EK,EJ)
    DO ij=1,noccpair
       I=KVAL(1,ij)
       J=KVAL(2,ij)
       DO ALPHA = 1, NBA
          EJ = EJ + KVAL(3,IJ)*Calpha(ALPHA,I,I)*Calpha(ALPHA,J,J)
          EK = EK + KVAL(3,IJ)*Calpha(ALPHA,I,J)*Calpha(ALPHA,J,I)
       ENDDO
    ENDDO
    !$OMP END PARALLEL DO
  end subroutine F12RIUTILSingle

  !> \brief Perform F12 energy contraction Calpha1*Calpha2
  !> \author Thomas Kjaergaard
  !> \date Marts 2017
  subroutine F12RIUTILSingle2(NBA,n2,n3,Calpha1,Calpha2,Kval,noccpair,EJ,EK)
    implicit none
    integer,intent(in)        :: nBA,n2,n3,noccpair
    integer,intent(in)        :: KVAL(3,noccpair)
    real(realk),intent(in)    :: Calpha1(nBA,n2,n3)
    real(realk),intent(in)    :: Calpha2(nBA,n2,n3)
    real(realk),intent(inout) :: EJ,EK
    !local variables
    integer :: IJ,I,ALPHA,J
    EJ = 0.0E0_realk
    EK = 0.0E0_realk
    !$OMP PARALLEL DO DEFAULT(none) PRIVATE(IJ,I,J,&
    !$OMP ALPHA) SHARED(Calpha1,Calpha2,kval,noccpair,nba) REDUCTION(+:EK,EJ)
    DO ij=1,noccpair
       I=KVAL(1,ij)
       J=KVAL(2,ij)
       DO ALPHA = 1, NBA
          EJ = EJ + KVAL(3,ij)*(Calpha1(ALPHA,I,I)*Calpha2(ALPHA,J,J) &
               &              + Calpha1(ALPHA,J,J)*Calpha2(ALPHA,I,I))
          EK = EK + KVAL(3,ij)*(Calpha1(ALPHA,J,I)*Calpha2(ALPHA,I,J) &
               &              + Calpha1(ALPHA,I,J)*Calpha2(ALPHA,J,I))
       ENDDO
    ENDDO
    !$OMP END PARALLEL DO
  end subroutine F12RIUTILSingle2

  !> \brief Perform F12 energy contraction 
  ! non diagonal
  ! CalphaG(alpha,j,j)*CalphaR(alpha,i,c)*hJir(i,c) = CalphaG(alpha,j,j)*Tmp(alpha)
  ! CalphaR(alpha,j,c)*CalphaG(alpha,i,j)*hJir(i,c) = CalphaT(alpha,j,i)*CalphaG(alpha,i,j)
  ! CalphaR(alpha,j,c)*CalphaG(alpha,i,i)*hJir(j,c) = Tmp(alpha)*CalphaG(alpha,i,i) 
  ! CalphaR(alpha,i,c)*CalphaG(alpha,i,j)*hJir(j,c) = CalphaT(alpha,i,j)*CalphaG(alpha,i,j)
  !> \author Thomas Kjaergaard
  !> \date Marts 2017
  subroutine F12UTIL_B2B3(nBA,CalphaR,nR2,nocc,CalphaG,nG2,nG3,HJir,Kval,noccpair,EB2,EB3)
    implicit none
    integer,intent(in)        :: nBA,nR2,nocc,nG2,nG3,noccpair
    real(realk),intent(in)    :: CalphaR(nBA,nR2,nocc),CalphaG(nBA,nG2,nG3)
    integer,intent(in)        :: KVAL(3,noccpair)
    real(realk),intent(inout) :: EB2,EB3
    real(realk),intent(IN)    :: HJir(nocc,nR2)
    !local variables
    real(realk)               :: ED2,EJ2,EJ3,EK2,EK3
    integer :: c,i,j,alpha,IJ
    real(realk) :: tmpR2,tmpR21,tmpR22,tmpR31,tmpR32
#ifdef VAR_LSDEBUG
    IF(nG3.NE.nocc) call lsquit('F12UTIL_B2B3 nocc.NE.nG3',-1)
    IF(nG2.NE.nG3) call lsquit('F12UTIL_B2B3 nG2.NE.nG3',-1)
#endif    
    ED2 = 0.0E0_realk
    EJ2 = 0.0E0_realk
    EK2 = 0.0E0_realk
    EJ3 = 0.0E0_realk
    EK3 = 0.0E0_realk 
    !$OMP PARALLEL DO DEFAULT(none) PRIVATE(IJ,I,J,tmpR2,tmpR21,tmpR22,tmpR31,tmpR32, &
    !$OMP C,ALPHA) SHARED(HJir,CalphaR,CalphaG,kval,noccpair,nba,nR2) REDUCTION(+:ED2,EK2,EJ2,EK3,EJ3)
    DO IJ=1,noccpair
       I=KVAL(1,ij)
       J=KVAL(2,ij)
       IF(I.EQ.J)THEN
          DO c=1,nR2
             !Diagonal
             tmpR2 = 0.0E0_realk
             DO alpha = 1,nBA
                tmpR2 = tmpR2 + CalphaR(alpha,c,J)*CalphaG(alpha,J,J)
             ENDDO
             ED2 = ED2 + tmpR2*hJir(J,c)
          ENDDO
       ELSE
          !Non Diagonal
          DO c=1,nR2
             tmpR21 = 0.0E0_realk
             tmpR22 = 0.0E0_realk
             tmpR31 = 0.0E0_realk
             tmpR32 = 0.0E0_realk
             DO alpha = 1,nBA
                tmpR21 = tmpR21 + CalphaR(alpha,c,i)*CalphaG(alpha,j,j)
                tmpR22 = tmpR22 + CalphaR(alpha,c,j)*CalphaG(alpha,i,j)
                tmpR31 = tmpR31 + CalphaR(alpha,c,j)*CalphaG(alpha,i,i)
                tmpR32 = tmpR32 + CalphaR(alpha,c,i)*CalphaG(alpha,i,j)
             ENDDO
             EJ2 = EJ2 + tmpR21*hJir(i,c)
             EK2 = EK2 + tmpR22*hJir(i,c)
             EJ3 = EJ3 + tmpR31*hJir(j,c)
             EK3 = EK3 + tmpR32*hJir(j,c)
          ENDDO
       ENDIF
    ENDDO
    !$OMP END PARALLEL DO
    EB2 = ED2*1.0E0_realk/4.0E0_realk + (EJ2*(7.0E0_realk/16.0E0_realk) + EK2*(1.0E0_realk/16.0E0_realk))
    EB3 = ED2*1.0E0_realk/4.0E0_realk + (EJ3*(7.0E0_realk/16.0E0_realk) + EK3*(1.0E0_realk/16.0E0_realk)) 

  end subroutine F12UTIL_B2B3

  !> \brief Perform F12 energy contraction 
  !( Calpha1(beta,i,r)*Calpha1(beta,j,q) ) * ( Calpha1(beta,j,r)*Calpha2(beta,i,q))
  ![(ri|alpha)(alpha|qj)]*[(ri|beta)(beta|qj)]
  ![(ri|alpha)(alpha|qj)]*[(rj|beta)(beta|qi)]
  ![(rj|alpha)(alpha|qi)]*[(rj|beta)(beta|qi)]
  ![(rj|alpha)(alpha|qi)]*[(ri|beta)(beta|qj)]
  !> \author Thomas Kjaergaard
  !> \date Marts 2017
  subroutine ContractCoeff1112(nBA,Calpha1,n1,nocc,Calpha2,nD1,nD2,EJK,offset1,offset2,Kval,noccpair,&
       & do1122,doX2)
    implicit none
    integer,intent(in)        :: nBA,nocc,n1,nD1,nD2,offset1,offset2
    integer,intent(in)        :: noccpair
    integer,intent(in)        :: KVAL(3,noccpair)
    real(realk),intent(in)    :: Calpha1(nBA*n1*nocc)
    real(realk),intent(in)    :: Calpha2(nBa*n1*nocc)
    real(realk),intent(inout) :: EJK
    logical,intent(in)        :: do1122,doX2
    !local variables
    real(realk),pointer :: Rij(:),Rji(:),Lij(:),Lji(:)
    real(realk)               :: EJ, EK, ED
    integer :: ij,i,j,offsetI,offsetJ,M,N,K
    real(realk), external :: ddot
#ifdef VAR_LSDEBUG
    IF(n1.NE.nD1) call lsquit('ContractCoeff1112 n1.NE.nD1',-1)
    IF(nocc.NE.nD2) call lsquit('ContractCoeff1112 nocc.NE.nD2',-1)
#endif    
    IF(offset1+offset2.EQ.0)THEN
       ED = 0.0E0_realk
       EJ = 0.0E0_realk
       EK = 0.0E0_realk
       M = n1   !rows of Output Matrix
       N = n1   !columns of Output Matrix
       K = NBA !summation dimension
       call mem_TurnONThread_Memory()
       !$OMP PARALLEL DEFAULT(none) PRIVATE(IJ,I,J,OFFSETJ,OFFSETI,Lij,Rij,Rji) SHARED(M,N,K,&
       !$OMP Calpha1,Calpha2,doX2,do1122,kval,noccpair,nba,n1) REDUCTION(+:ED,EJ,EK)
       call init_threadmemvar()
       call mem_alloc(Rij,M*N)
       call mem_alloc(Rji,M*N)
       call mem_alloc(Lij,M*N)
       !$OMP DO 
       DO ij=1,noccpair
          I=KVAL(1,ij)
          J=KVAL(2,ij)
          offsetJ = 1+(j-1)*NBA*n1
          IF(I.EQ.J)THEN
             !Diagonal          
             !Lij(r,q)=Calpha1(alpha,r,j)*Calpha1(alpha,q,j)
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                  & Calpha1(offsetJ),K,0.0E0_realk,Lij,M)
             IF(doX2)THEN
                !Rij(r,q) = Calpha1(beta,r,j)*Calpha2(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                     & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)            
             ELSEIF(do1122)THEN
                !Rmat(r,q)=Calpha2(beta,r,j)*Calpha2(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha2(offsetJ),K,&
                     & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)
             ELSE
                !Rmat(r,q)=Calpha1(beta,r,j)*Calpha2(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                     & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)
             ENDIF
             ED = ED + KVAL(3,ij)*DDOT(M*N,Lij,1,Rij,1)
          ELSE
             !Non Diagonal
             offsetI = 1+(i-1)*NBA*n1
             IF(doX2)THEN
                !Lij(r,q) = Calpha1(beta,r,i)*Calpha1(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetI),K,&
                     & Calpha1(offsetJ),K,0.0E0_realk,Lij,M)
                
                !Rij(r,q) = Calpha1(beta,r,i)*Calpha2(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetI),K,&
                     & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)            
                !Rji(r,q) = Calpha1(alpha,r,j)*Calpha2(alpha,q,i)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                     & Calpha2(offsetI),K,0.0E0_realk,Rji,M)
                
                EJ = EJ + KVAL(3,ij)*DDOT(M*N,Lij,1,Rij,1)
                EK = EK + KVAL(3,ij)*DDOT(M*N,Lij,1,Rji,1)
                !Transpose Rij 
                EK = EK + KVAL(3,ij)*SPECIALTRANS(n1,n1,Lij,Rij)
                EJ = EJ + KVAL(3,ij)*SPECIALTRANS(n1,n1,Lij,Rji)
             ELSEIF(do1122)THEN
                !Lij(r,q) = Calpha1(beta,r,i)*Calpha1(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetI),K,&
                     & Calpha1(offsetJ),K,0.0E0_realk,Lij,M)
                !Rij(r,q) = Calpha2(beta,r,i)*Calpha2(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha2(offsetI),K,&
                     & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)            
                !Rji(r,q) = Calpha2(alpha,r,j)*Calpha2(alpha,q,i)
                !Rij = transpose(Rji)
!                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha2(offsetJ),K,&
!                     & Calpha2(offsetI),K,0.0E0_realk,Rji,M)
                EJ = EJ + KVAL(3,ij)*DDOT(M*N,Lij,1,Rij,1)
                EK = EK + KVAL(3,ij)*SPECIALTRANS(M,N,Lij,Rij)
             ELSE
                !Lij(r,q) = Calpha1(beta,r,i)*Calpha1(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetI),K,&
                     & Calpha1(offsetJ),K,0.0E0_realk,Lij,M)
                !Rij(r,q) = Calpha1(beta,r,i)*Calpha2(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetI),K,&
                     & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)            
                !Rji(r,q) = Calpha1(alpha,r,j)*Calpha2(alpha,q,i)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                     & Calpha2(offsetI),K,0.0E0_realk,Rji,M)
                EK = EK + KVAL(3,ij)*SPECIALTRANS(M,N,Lij,Rij)
                EJ = EJ + KVAL(3,ij)*SPECIALTRANS(M,N,Lij,Rji)
                EJ = EJ + KVAL(3,ij)*DDOT(M*N,Lij,1,Rij,1)
                EK = EK + KVAL(3,ij)*DDOT(M*N,Lij,1,Rji,1)
             ENDIF
          ENDIF
       ENDDO
       !$OMP END DO
       call mem_dealloc(Rij)
       call mem_dealloc(Rji)
       call mem_dealloc(Lij)
       call collect_thread_memory()
       !$OMP END PARALLEL
       call mem_TurnOffThread_Memory()
       IF(doX2)THEN
          EJK = ED*0.5E0_realk + 7.0E0_realk/32.0E0_realk*EJ + 1.0E0_realk/32.0E0_realk*EK
       ELSEIF(do1122)THEN
          EJK = ED + 5.0E0_realk/4.0E0_realk*EJ - 1.0E0_realk/4.0E0_realk*EK 
       ELSE
          EJK = ED*0.5E0_realk + 7.0E0_realk/32.0E0_realk*EJ + 1.0E0_realk/32.0E0_realk*EK 
       ENDIF
    ELSE
       ED = 0.0E0_realk
       EJ = 0.0E0_realk
       EK = 0.0E0_realk
       M = n1   !rows of Output Matrix
       N = n1   !columns of Output Matrix
       K = NBA !summation dimension
       call mem_TurnONThread_Memory()
       !$OMP PARALLEL DEFAULT(none) PRIVATE(IJ,I,J,OFFSETJ,OFFSETI,Lij,Rij,Lji,Rji) SHARED(M,N,K,&
       !$OMP Calpha1,Calpha2,doX2,do1122,kval,noccpair,nba,n1,offset1,offset2) REDUCTION(+:ED,EJ,EK)
       call init_threadmemvar()
       call mem_alloc(Rij,M*N)
       call mem_alloc(Rji,M*N)
       call mem_alloc(Lij,M*N)
       call mem_alloc(Lji,M*N)
       !$OMP DO 
       DO ij=1,noccpair
          I=KVAL(1,ij)
          J=KVAL(2,ij)
          offsetJ = 1+(j-1)*NBA*n1
          IF(I.EQ.J)THEN
             !Diagonal          
             !Lij(r,q)=Calpha1(alpha,r,j)*Calpha1(alpha,q,j)
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                  & Calpha1(offsetJ),K,0.0E0_realk,Lij,M)
             IF(doX2)THEN
                !Rij(r,q) = Calpha1(beta,r,j)*Calpha2(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                     & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)            
             ELSEIF(do1122)THEN
                !Rmat(r,q)=Calpha2(beta,r,j)*Calpha2(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha2(offsetJ),K,&
                     & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)
             ELSE
                !Rmat(r,q)=Calpha1(beta,r,j)*Calpha2(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                     & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)
             ENDIF
             !ED = ED + KVAL(3,ij)*DDOT(M*N,Lij,1,Rij,1)
             ED = ED + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
          ELSE
             !Non Diagonal
             offsetI = 1+(i-1)*NBA*n1
             !Todo is Lij^T = Lji so that Tr(Lij,Rij) = DDOT(Lij^T,Rij) ....
             
             IF(doX2)THEN
                !Lij(r,q) = Calpha1(beta,r,i)*Calpha1(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetI),K,&
                     & Calpha1(offsetJ),K,0.0E0_realk,Lij,M)
                
                !Rij(r,q) = Calpha1(beta,r,i)*Calpha2(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetI),K,&
                     & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)            
                !Rji(r,q) = Calpha1(alpha,r,j)*Calpha2(alpha,q,i)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                     & Calpha2(offsetI),K,0.0E0_realk,Rji,M)
                
                EJ = EJ + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
                EK = EK + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
                !Transpose Rij 
                EK = EK + KVAL(3,ij)*SPECIALTRANS(n1,n1,Lij,Rij)
                EJ = EJ + KVAL(3,ij)*SPECIALTRANS(n1,n1,Lij,Rji)
             ELSEIF(do1122)THEN
                !Lij(r,q) = Calpha1(beta,r,i)*Calpha1(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetI),K,&
                     & Calpha1(offsetJ),K,0.0E0_realk,Lij,M)
                !FIXME: 1122 Rij = Rji^T
                !Rij(r,q) = Calpha1(beta,r,i)*Calpha2(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha2(offsetI),K,&
                     & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)            
                !Rji(r,q) = Calpha1(alpha,r,j)*Calpha2(alpha,q,i)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha2(offsetJ),K,&
                     & Calpha2(offsetI),K,0.0E0_realk,Rji,M)
                EJ = EJ + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
                !DDOT(M*N,Lij,1,Rij,1)
                EK = EK + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
                !DDOT(M*N,Lij,1,Rji,1)
             ELSE
                !Lij(r,q) = Calpha1(beta,r,i)*Calpha1(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetI),K,&
                     & Calpha1(offsetJ),K,0.0E0_realk,Lij,M)
                !Lji(r,q) = Calpha1(beta,r,j)*Calpha1(beta,q,i)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                     & Calpha1(offsetI),K,0.0E0_realk,Lji,M)
                
                !Rij(r,q) = Calpha1(beta,r,i)*Calpha2(beta,q,j)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetI),K,&
                     & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)            
                !Rji(r,q) = Calpha1(alpha,r,j)*Calpha2(alpha,q,i)
                call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                     & Calpha2(offsetI),K,0.0E0_realk,Rji,M)

                EK = EK + KVAL(3,ij)*SPECIALDDOT(M,N,Lji,Rij,offset1,offset2)
                EJ = EJ + KVAL(3,ij)*SPECIALDDOT(M,N,Lji,Rji,offset1,offset2)
                EJ = EJ + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
                EK = EK + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
             ENDIF
          ENDIF
       ENDDO
       !$OMP END DO
       call mem_dealloc(Rij)
       call mem_dealloc(Rji)
       call mem_dealloc(Lij)
       call mem_dealloc(Lji)
       call collect_thread_memory()
       !$OMP END PARALLEL
       call mem_TurnOffThread_Memory()
       IF(doX2)THEN
          EJK = ED*0.5E0_realk + 7.0E0_realk/32.0E0_realk*EJ + 1.0E0_realk/32.0E0_realk*EK
       ELSEIF(do1122)THEN
          EJK = ED + 5.0E0_realk/4.0E0_realk*EJ - 1.0E0_realk/4.0E0_realk*EK 
       ELSE
          EJK = ED*0.5E0_realk + 7.0E0_realk/32.0E0_realk*EJ + 1.0E0_realk/32.0E0_realk*EK 
       ENDIF
    ENDIF
  end subroutine CONTRACTCOEFF1112

  !> \brief special DDOT routine (with offset)
  !> \author Thomas Kjaergaard
  !> \date Marts 2017
  real(realk) function SPECIALDDOT(n1,n2,Rmat,G1mat,offset1,offset2)
    implicit none
    integer,intent(in) :: n1,n2,offset1,offset2
    real(realk),intent(in) :: Rmat(n1,n2),G1mat(n1,n2)
    !
    real(realk) :: TMP
    integer :: q,r

    TMP = 0.0E0_realk
    !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(Q,R) SHARED(Rmat,G1mat,&
    !$OMP offset1,offset2,n1,n2) REDUCTION(+:TMP)
    DO q=offset2+1,n2
       DO r=offset1+1,n1
          TMP = TMP + Rmat(r,q)*G1mat(r,q)
       ENDDO
    ENDDO
    !$OMP END PARALLEL DO
    SPECIALDDOT = TMP
  end function SPECIALDDOT

  !> \brief special trans ddot routine (with offset)
  !> \author Thomas Kjaergaard
  !> \date Marts 2017
  real(realk) function SPECIALTRANS(n1,n2,Rmat,G1mat)
    implicit none
    integer,intent(in) :: n1,n2
    real(realk),intent(in) :: Rmat(n1*n2),G1mat(n1*n2)
    !
    real(realk) :: TMP
    integer :: q,r
    real(realk), external :: ddot

    TMP = 0.0E0_realk
    !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(Q,R) SHARED(Rmat,G1mat,&
    !$OMP n1,n2) REDUCTION(+:TMP)
    DO q=1,n2
       TMP = TMP + DDOT(n1,Rmat(1+(q-1)*n1),1,G1mat(q),n2)
    ENDDO
    !$OMP END PARALLEL DO
    SPECIALTRANS = TMP
  end function SPECIALTRANS

  !> \brief Perform F12 energy contraction 
  ! Calpha1(alpha1,q,i)*Calpha2(alpha1,m,j) * Calpha3(alpha2,q,i)*Calpha2(alpha2,m,j)
  !> \author Thomas Kjaergaard
  !> \date Marts 2017
  subroutine ContractCoeff1232(nBA,Calpha1,n1,nocc,Calpha2,ndim22,ndim23,&
       & Calpha3,ndim32,ndim33,EJK,offset1,offset2,Kval,noccpair)
    implicit none
    integer,intent(in)        :: nBA,nocc,n1,offset1,offset2
    integer,intent(in)        :: noccpair,ndim22,ndim23,ndim32,ndim33
    integer,intent(in)        :: KVAL(3,noccpair)
    real(realk),intent(in)    :: Calpha1(nBA*n1*nocc)
    real(realk),intent(in)    :: Calpha2(nBa*ndim22*nocc)
    real(realk),intent(in)    :: Calpha3(nBa*n1*nocc)
    real(realk),intent(inout) :: EJK
    !local variables
    real(realk)               :: EJ, EK, ED
    integer :: ij,i,j,offset1I,offset1J,offset2I,offset2J,M,N,K
    real(realk),pointer :: Lij(:),Lji(:),Rij(:),Rji(:)
#ifdef VAR_LSDEBUG
    IF(n1.NE.ndim32) call lsquit('ContractCoeff1232 nocc.NE.ndim23',-1)
    IF(nocc.NE.ndim23) call lsquit('ContractCoeff1232 nocc.NE.ndim23',-1)
    IF(nocc.NE.ndim33) call lsquit('ContractCoeff1232 nocc.NE.ndim33',-1)
#endif    
    ED = 0.0E0_realk
    EJ = 0.0E0_realk
    EK = 0.0E0_realk
    M = n1       !rows of Output Matrix
    N = ndim22   !columns of Output Matrix
    K = NBA      !summation dimension
    call mem_TurnONThread_Memory()
    !$OMP PARALLEL DEFAULT(none) PRIVATE(IJ,I,J,OFFSET1J,OFFSET2J,OFFSET1I,OFFSET2I,Lij,Rij,Lji,&
    !$OMP Rji) SHARED(M,N,K,Calpha1,Calpha2,Calpha3,kval,noccpair,nba,n1,ndim22,offset1,offset2) REDUCTION(+:ED,EJ,EK)
    call init_threadmemvar()
    call mem_alloc(Rij,M*N)
    call mem_alloc(Rji,M*N)
    call mem_alloc(Lij,M*N)
    call mem_alloc(Lji,M*N)
    !$OMP DO 
    DO ij=1,noccpair
       I=KVAL(1,ij)
       J=KVAL(2,ij)
       offset1J = 1+(j-1)*NBA*n1
       offset2J = 1+(j-1)*NBA*ndim22
       IF(I.EQ.J)THEN
          !Diagonal          
          !Lij(n1,ndim22) = Calpha1(nba,n1,j)*Calpha2(nba,ndim22,j)
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offset1J),K,&
               & Calpha2(offset2J),K,0.0E0_realk,Lij,M)
          !Rij(n1,ndim22) = Calpha3(nba,n1,j)*Calpha2(nba,ndim22,j)
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3(offset1J),K,&
               & Calpha2(offset2J),K,0.0E0_realk,Rij,M)
          ED = ED + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
       ELSE
          !Non Diagonal
          offset1I = 1+(i-1)*NBA*n1
          offset2I = 1+(i-1)*NBA*ndim22

          !Lij(n1,ndim22) = Calpha1(nba,n1,i)*Calpha2(nba,ndim22,j) 
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offset1I),K,&
               & Calpha2(offset2J),K,0.0E0_realk,Lij,M)
          !Rij(n1,ndim22) = Calpha3(nba,n1,i)*Calpha2(nba,ndim22,j)
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3(offset1I),K,&
               & Calpha2(offset2J),K,0.0E0_realk,Rij,M)

          !Lji(n1,ndim22) = Calpha1(nba,n1,j)*Calpha2(nba,ndim22,i) 
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offset1J),K,&
               & Calpha2(offset2I),K,0.0E0_realk,Lji,M)
          !Rji(n1,ndim22) = Calpha3(nba,n1,j)*Calpha2(nba,ndim22,i)
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3(offset1J),K,&
               & Calpha2(offset2I),K,0.0E0_realk,Rji,M)

          EJ = EJ + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
          EK = EK + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
          EK = EK + KVAL(3,ij)*SPECIALDDOT(M,N,Lji,Rij,offset1,offset2)
          EJ = EJ + KVAL(3,ij)*SPECIALDDOT(M,N,Lji,Rji,offset1,offset2)
       ENDIF
    ENDDO
    !$OMP END DO
    call mem_dealloc(Rij)
    call mem_dealloc(Rji)
    call mem_dealloc(Lij)
    call mem_dealloc(Lji)
    call collect_thread_memory()
    !$OMP END PARALLEL
    call mem_TurnOffThread_Memory()
    EJK = -1.0E0_realk*(ED + 7.0E0_realk/16.0E0_realk*EJ + 1.0E0_realk/16.0E0_realk*EK) 
  end subroutine CONTRACTCOEFF1232

  !> \brief Perform F12 energy contraction 
  !Calpha1(alpha1,p,i)*Calpha2(alpha1,q,j) * Calpha3(alpha2,p,i)*Calpha4(alpha2,q,j)
  !> \author Thomas Kjaergaard
  !> \date Marts 2017
  subroutine ContractCoeff1234(nBA,Calpha1,n1,nocc,Calpha2,ndim22,ndim23,&
       & nBA4,Calpha3,ndim32,ndim33,Calpha4,ndim42,ndim43,&
       & EJK3,EJK4,offset1,offset2,Kval,noccpair,doX3X4)
    implicit none
    integer,intent(in)        :: nBA,nocc,n1,offset1,offset2,ndim42,ndim43
    integer,intent(in)        :: noccpair,ndim22,ndim23,ndim32,ndim33,nBA4
    integer,intent(in)        :: KVAL(3,noccpair)
    real(realk),intent(in)    :: Calpha1(nBA*n1*nocc)
    real(realk),intent(in)    :: Calpha2(nBa*ndim22*nocc)
    real(realk),intent(in)    :: Calpha3(nBA4*n1*nocc)
    real(realk),intent(in)    :: Calpha4(nBA4*ndim22*nocc)
    real(realk),intent(inout) :: EJK3,EJK4
    logical,intent(in)        :: doX3X4
    !local variables
    real(realk)               :: EJ3, EK3, EJ4, EK4,ED
    integer :: ij,i,j,offset1I,offset1J,offset2I,offset2J,M,N,K
    integer :: offset3I,offset3J,offset4I,offset4J
    real(realk),pointer :: Lij(:),Lji(:),Rij(:),Rji(:)
#ifdef VAR_LSDEBUG
    IF(n1.NE.ndim32) call lsquit('ContractCoeff1234 nocc.NE.ndim23',-1)
    IF(ndim22.NE.ndim42) call lsquit('ContractCoeff1234 ndim22.NE.ndim42',-1)
    IF(nocc.NE.ndim23) call lsquit('ContractCoeff1234 nocc.NE.ndim23',-1)
    IF(nocc.NE.ndim33) call lsquit('ContractCoeff1234 nocc.NE.ndim33',-1)
    IF(nocc.NE.ndim43) call lsquit('ContractCoeff1234 nocc.NE.ndim43',-1)
#endif    
    ED = 0.0E0_realk
    EJ3 = 0.0E0_realk
    EK3 = 0.0E0_realk
    EJ4 = 0.0E0_realk
    EK4 = 0.0E0_realk
    M = n1       !rows of Output Matrix
    N = ndim22   !columns of Output Matrix
    call mem_TurnONThread_Memory()
    !$OMP PARALLEL DEFAULT(none) PRIVATE(IJ,I,J,OFFSET1J,OFFSET2J,OFFSET1I,OFFSET2I,OFFSET3J,&
    !$OMP OFFSET4J,OFFSET3I,OFFSET4I,Lij,Rij,Lji,Rji,K) SHARED(M,N,Calpha1,Calpha2,Calpha3,Calpha4,&
    !$OMP kval,noccpair,nba,n1,ndim22,offset1,offset2,doX3X4,nBA4) REDUCTION(+:EJ3,EK3,EJ4,EK4,ED)
    call init_threadmemvar()
    call mem_alloc(Rij,M*N)
    call mem_alloc(Rji,M*N)
    call mem_alloc(Lij,M*N)
    call mem_alloc(Lji,M*N)
    !$OMP DO 
    DO ij=1,noccpair
       I=KVAL(1,ij)
       J=KVAL(2,ij)
       offset1J = 1+(j-1)*NBA*n1
       offset2J = 1+(j-1)*NBA*ndim22
       offset3J = 1+(j-1)*NBA4*n1
       offset4J = 1+(j-1)*NBA4*ndim22
       !       IF(I.EQ.J)THEN
       !          !Diagonal          
       !          !Lij(n1,ndim22) = Calpha1(nba,n1,j)*Calpha2(nba,ndim22,j)
       !          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offset1J),K,&
       !               & Calpha2(offset2J),K,0.0E0_realk,Lij,M)
       !          !Rij(n1,ndim22) = Calpha3(nba,n1,j)*Calpha4(nba,ndim22,j)
       !          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3(offset1J),K,&
       !               & Calpha4(offset2J),K,0.0E0_realk,Rij,M)
       !          ED = ED + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
       !       ELSE
       !Non Diagonal
       offset1I = 1+(i-1)*NBA*n1
       offset2I = 1+(i-1)*NBA*ndim22
       offset3I = 1+(i-1)*NBA4*n1
       offset4I = 1+(i-1)*NBA4*ndim22
       !Lij(n1,ndim22) = Calpha1(nba,n1,i)*Calpha2(nba,ndim22,j) 
       K = NBA      !summation dimension
       call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offset1I),K,&
            & Calpha2(offset2J),K,0.0E0_realk,Lij,M)
       IF(doX3X4)THEN
          !Rij(n1,ndim22) = Calpha1(nba,n1,i)*Calpha4(nba,ndim22,j)
          K = NBA4      !summation dimension
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offset1I),K,&
               & Calpha4(offset4J),K,0.0E0_realk,Rij,M)
          EJ3 = EJ3 + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
          !             EJ3 = EJ3 + SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
          !             E1 = E1 + SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
          !Rij(n1,ndim22) = Calpha3(nba,n1,i)*Calpha2(nba,ndim22,j)
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3(offset3I),K,&
               & Calpha2(offset2J),K,0.0E0_realk,Rij,M)
          EJ3 = EJ3 + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
          !             EJ3 = EJ3 + SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
          !             E2 = E2 + SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)

          !Rji(n1,ndim22) = Calpha3(nba,n1,j)*Calpha2(nba,ndim22,i)
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3(offset3J),K,&
               & Calpha2(offset2I),K,0.0E0_realk,Rji,M)
          EK3 = EK3 + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
          !             EK3 = EK3 + SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
          !             E3 = E3 + SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)

          !Rji(n1,ndim22) = Calpha1(nba,n1,j)*Calpha4(nba,ndim22,i)
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offset1J),K,&
               & Calpha4(offset4I),K,0.0E0_realk,Rji,M)
          EK3 = EK3 + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
          !             EK3 = EK3 + SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
          !             E4 = E4 + SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)

       ELSE
          !Lji(n1,ndim22) = Calpha1(nba,n1,j)*Calpha2(nba,ndim22,i) 
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offset1J),K,&
               & Calpha2(offset2I),K,0.0E0_realk,Lji,M)

          K = NBA4      !summation dimension
          !Rij(n1,ndim22) = Calpha3(nba,n1,i)*Calpha4(nba,ndim22,j)
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3(offset3I),K,&
               & Calpha4(offset4J),K,0.0E0_realk,Rij,M)
          !Rji(n1,ndim22) = Calpha3(nba,n1,j)*Calpha4(nba,ndim22,i)
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3(offset3J),K,&
               & Calpha4(offset4I),K,0.0E0_realk,Rji,M)
          EJ3 = EJ3 + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
          EK3 = EK3 + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
          EK4 = EK4 + KVAL(3,ij)*SPECIALDDOT(M,N,Lji,Rij,offset1,offset2)
          EJ4 = EJ4 + KVAL(3,ij)*SPECIALDDOT(M,N,Lji,Rji,offset1,offset2)
       ENDIF
       !       ENDIF
    ENDDO
    !$OMP END DO
    call mem_dealloc(Rij)
    call mem_dealloc(Rji)
    call mem_dealloc(Lij)
    call mem_dealloc(Lji)
    call collect_thread_memory()
    !$OMP END PARALLEL
    call mem_TurnOffThread_Memory()
    IF(doX3X4)THEN
       EJK3 = 7.0E0_realk/32.0E0_realk*EJ3+1.0_realk/32.0E0_realk*EK3
       EJK4 = EJK3
    ELSE
       !V3V4
       EJK3 = 2.0E0_realk*ED + 2.5E0_realk*EJ3-0.5E0_realk*EK3
       EJK4 = 2.0E0_realk*ED + 2.5E0_realk*EJ4-0.5E0_realk*EK4
    ENDIF

  end subroutine CONTRACTCOEFF1234

  !> \brief Perform F12 energy contraction MPI spec
  !Calpha1(alpha1,p,i)*Calpha2(alpha1,q,j) * Calpha3(alpha2,p,i)*Calpha4(alpha2,q,j)
  !> \author Thomas Kjaergaard
  !> \date Marts 2017
  subroutine ContractCoeff1234X3X4MPI(nBA,Calpha1,n1,nocc,Calpha2,ndim22,ndim23,&
       & nBA4,Calpha3,ndim32,ndim33,Calpha4,ndim42,ndim43,&
       & EJK3,EJK4,offset1,offset2,Kval,noccpair,doX3X4,&
       & nBAMPI,Calpha1MPI,Calpha2MPI)
    implicit none
    integer,intent(in)        :: nBA,nocc,n1,offset1,offset2,ndim42,ndim43
    integer,intent(in)        :: noccpair,ndim22,ndim23,ndim32,ndim33,nBA4,NBAMPI
    integer,intent(in)        :: KVAL(3,noccpair)
    real(realk),intent(in)    :: Calpha1(nBA*n1*nocc)
    real(realk),intent(in)    :: Calpha2(nBa*ndim22*nocc)
    real(realk),intent(in)    :: Calpha1MPI(NBAMPI*n1*nocc)
    real(realk),intent(in)    :: Calpha2MPI(NBAMPI*ndim22*nocc)
    real(realk),intent(in)    :: Calpha3(nBA4*n1*nocc)
    real(realk),intent(in)    :: Calpha4(nBA4*ndim22*nocc)
    real(realk),intent(inout) :: EJK3,EJK4
    logical,intent(in)        :: doX3X4
    !local variables
    real(realk)               :: EJ3, EK3, EJ4, EK4,ED
    integer :: ij,i,j,offset1I,offset1J,offset2I,offset2J,offset1IMPI,offset1JMPI
    integer :: offset3I,offset3J,offset4I,offset4J,M,N,K,offset2IMPI,offset2JMPI
    real(realk),pointer :: Rij(:),Rji(:),Lij(:),Lji(:)
#ifdef VAR_LSDEBUG
    IF(n1.NE.ndim32) call lsquit('ContractCoeff1234 nocc.NE.ndim23',-1)
    IF(ndim22.NE.ndim42) call lsquit('ContractCoeff1234 ndim22.NE.ndim42',-1)
    IF(nocc.NE.ndim23) call lsquit('ContractCoeff1234 nocc.NE.ndim23',-1)
    IF(nocc.NE.ndim33) call lsquit('ContractCoeff1234 nocc.NE.ndim33',-1)
    IF(nocc.NE.ndim43) call lsquit('ContractCoeff1234 nocc.NE.ndim43',-1)
#endif    
    ED = 0.0E0_realk
    EJ3 = 0.0E0_realk
    EK3 = 0.0E0_realk
    EJ4 = 0.0E0_realk
    EK4 = 0.0E0_realk
    M = n1       !rows of Output Matrix
    N = ndim22   !columns of Output Matrix
    call mem_TurnONThread_Memory()
    !$OMP PARALLEL DEFAULT(none) PRIVATE(IJ,I,J,OFFSET1J,OFFSET2J,OFFSET1I,OFFSET2I,OFFSET3J,&
    !$OMP OFFSET4J,OFFSET3I,OFFSET4I,OFFSET1JMPI,OFFSET2JMPI,OFFSET1IMPI,OFFSET2IMPI,Lij,Rij,Lji,&
    !$OMP Rji,K) SHARED(M,N,Calpha1,Calpha2,Calpha3,Calpha4,kval,noccpair,nba,n1,ndim22,offset1,&
    !$OMP offset2,doX3X4,nBA4,NBAMPI,Calpha1MPI,Calpha2MPI) REDUCTION(+:EJ3,EK3,EJ4,EK4,ED)
    call init_threadmemvar()
    call mem_alloc(Rij,M*N)
    call mem_alloc(Rji,M*N)
    call mem_alloc(Lij,M*N)
    call mem_alloc(Lji,M*N)
    !$OMP DO 
    DO ij=1,noccpair
       I=KVAL(1,ij)
       J=KVAL(2,ij)
       offset1J = 1+(j-1)*NBA*n1
       offset2J = 1+(j-1)*NBA*ndim22
       offset3J = 1+(j-1)*NBA4*n1
       offset4J = 1+(j-1)*NBA4*ndim22
       offset1JMPI = 1+(j-1)*NBAMPI*n1
       offset2JMPI = 1+(j-1)*NBAMPI*ndim22
       !       IF(I.EQ.J)THEN
       !          !Diagonal          
       !          !Lij(n1,ndim22) = Calpha1(nba,n1,j)*Calpha2(nba,ndim22,j)
       !          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offset1J),K,&
       !               & Calpha2(offset2J),K,0.0E0_realk,Lij,M)
       !          !Rij(n1,ndim22) = Calpha3(nba,n1,j)*Calpha4(nba,ndim22,j)
       !          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3(offset1J),K,&
       !               & Calpha4(offset2J),K,0.0E0_realk,Rij,M)
       !          ED = ED + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
       !       ELSE
       !Non Diagonal
       offset1I = 1+(i-1)*NBA*n1
       offset2I = 1+(i-1)*NBA*ndim22
       offset3I = 1+(i-1)*NBA4*n1
       offset4I = 1+(i-1)*NBA4*ndim22
       offset1IMPI = 1+(i-1)*NBAMPI*n1
       offset2IMPI = 1+(i-1)*NBAMPI*ndim22
       !Lij(n1,ndim22) = Calpha1(nba,n1,i)*Calpha2(nba,ndim22,j) 
       K = NBAMPI      !summation dimension
       call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1MPI(offset1IMPI),K,&
            & Calpha2MPI(offset2JMPI),K,0.0E0_realk,Lij,M)

       !Rij(n1,ndim22) = Calpha1(nba,n1,i)*Calpha4(nba,ndim22,j)
       K = NBA4      !summation dimension
       call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offset1I),K,&
            & Calpha4(offset4J),K,0.0E0_realk,Rij,M)
       EJ3 = EJ3 + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
       !             EJ3 = EJ3 + SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
       !             E1 = E1 + SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
       !Rij(n1,ndim22) = Calpha3(nba,n1,i)*Calpha2(nba,ndim22,j)
       call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3(offset3I),K,&
            & Calpha2(offset2J),K,0.0E0_realk,Rij,M)
       EJ3 = EJ3 + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
       !             EJ3 = EJ3 + SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
       !             E2 = E2 + SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
       
       !Rji(n1,ndim22) = Calpha3(nba,n1,j)*Calpha2(nba,ndim22,i)
       call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3(offset3J),K,&
            & Calpha2(offset2I),K,0.0E0_realk,Rji,M)
       EK3 = EK3 + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
       !             EK3 = EK3 + SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
       !             E3 = E3 + SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
       
       !Rji(n1,ndim22) = Calpha1(nba,n1,j)*Calpha4(nba,ndim22,i)
       call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offset1J),K,&
            & Calpha4(offset4I),K,0.0E0_realk,Rji,M)
       EK3 = EK3 + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
       !             EK3 = EK3 + SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
       !             E4 = E4 + SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
       
    ENDDO
    !$OMP END DO 
    call mem_dealloc(Rij)
    call mem_dealloc(Rji)
    call mem_dealloc(Lij)
    call mem_dealloc(Lji)
    call collect_thread_memory()
    !$OMP END PARALLEL
    call mem_TurnOffThread_Memory()
    EJK3 = 7.0E0_realk/32.0E0_realk*EJ3+1.0_realk/32.0E0_realk*EK3
    EJK4 = EJK3

  end subroutine CONTRACTCOEFF1234X3X4MPI


  !> \brief Perform F12 energy contraction MPI spec
  !( Calpha1(beta,i,r)*Calpha1(beta,j,q) ) * ( Calpha1(beta,j,r)*Calpha2(beta,i,q))
  ![(ri|alpha)(alpha|qj)]*[(ri|beta)(beta|qj)]
  ![(ri|alpha)(alpha|qj)]*[(rj|beta)(beta|qi)]
  ![(rj|alpha)(alpha|qi)]*[(rj|beta)(beta|qi)]
  ![(rj|alpha)(alpha|qi)]*[(ri|beta)(beta|qj)]
  !> \author Thomas Kjaergaard
  !> \date Marts 2017
  subroutine ContractCoeff1112MPI(nBA,Calpha1,n1,nocc,Calpha2,nD1,nD2,EJK,offset1,offset2,Kval,noccpair,&
       & do1122,doX2,NBA2,Calpha1MPI)
    implicit none
    integer,intent(in)        :: nBA,nocc,n1,nD1,nD2,offset1,offset2,NBA2
    integer,intent(in)        :: noccpair
    integer,intent(in)        :: KVAL(3,noccpair)
    real(realk),intent(in)    :: Calpha1(nBA*n1*nocc)
    real(realk),intent(in)    :: Calpha1MPI(nBA2*n1*nocc)
    real(realk),intent(in)    :: Calpha2(nBa*n1*nocc)
    real(realk),intent(inout) :: EJK
    logical,intent(in)        :: do1122,doX2
    !local variables
    real(realk)               :: EJ, EK, ED
    integer :: ij,i,j,offsetI,offsetJ,M,N,K,offsetIMPI,offsetJMPI
    real(realk),pointer :: Rij(:),Rji(:),Lij(:),Lji(:)
!    real(realk), external :: ddot
#ifdef VAR_LSDEBUG
    IF(n1.NE.nD1) call lsquit('F12RIB4TERM n1.NE.nD1',-1)
    IF(nocc.NE.nD2) call lsquit('F12RIB4TERM nocc.NE.nD2',-1)
#endif    
    ED = 0.0E0_realk
    EJ = 0.0E0_realk
    EK = 0.0E0_realk
    call mem_TurnONThread_Memory()
    !$OMP PARALLEL DEFAULT(none) PRIVATE(IJ,I,J,OFFSETJ,OFFSETI,OFFSETJMPI,OFFSETIMPI,&
    !$OMP Lij,Rij,Lji,Rji,M,N,K) SHARED(Calpha1,Calpha2,doX2,do1122,kval,noccpair,&
    !$OMP nba,n1,offset1,offset2,NBA2,Calpha1MPI) REDUCTION(+:ED,EJ,EK)
    call init_threadmemvar()
    M = n1   !rows of Output Matrix
    N = n1   !columns of Output Matrix
    K = NBA !summation dimension    
    call mem_alloc(Rij,M*N)
    call mem_alloc(Rji,M*N)
    call mem_alloc(Lij,M*N)
    call mem_alloc(Lji,M*N)
    !$OMP DO 
    DO ij=1,noccpair
       I=KVAL(1,ij)
       J=KVAL(2,ij)
       offsetJ = 1+(j-1)*NBA*n1
       offsetJMPI = 1+(j-1)*NBA2*n1
       IF(I.EQ.J)THEN
          !Diagonal          
          !Lij(r,q)=Calpha1(alpha,r,j)*Calpha1(alpha,q,j)
          K = NBA2 !summation dimension
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1MPI(offsetJMPI),K,&
               & Calpha1MPI(offsetJMPI),K,0.0E0_realk,Lij,M)
          K = NBA !summation dimension
          IF(doX2)THEN
             !Rij(r,q) = Calpha1(beta,r,j)*Calpha2(beta,q,j)
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                  & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)            
          ELSEIF(do1122)THEN
             !Rmat(r,q)=Calpha2(beta,r,j)*Calpha2(beta,q,j)
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha2(offsetJ),K,&
                  & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)
          ELSE
             !Rmat(r,q)=Calpha1(beta,r,j)*Calpha2(beta,q,j)
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                  & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)
          ENDIF
          !ED = ED + KVAL(3,ij)*DDOT(M*N,Lij,1,Rij,1)
          ED = ED + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
       ELSE
          !Non Diagonal
          offsetI = 1+(i-1)*NBA*n1
          offsetIMPI = 1+(i-1)*NBA2*n1
          !Todo is Lij^T = Lji so that Tr(Lij,Rij) = DDOT(Lij^T,Rij) ....

          IF(doX2)THEN
             !Lij(r,q) = Calpha1(beta,r,i)*Calpha1(beta,q,j)
             K = NBA2 !summation dimension
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1MPI(offsetIMPI),K,&
                  & Calpha1MPI(offsetJMPI),K,0.0E0_realk,Lij,M)

             K = NBA !summation dimension
             !Rij(r,q) = Calpha1(beta,r,i)*Calpha2(beta,q,j)
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetI),K,&
                  & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)            
             !Rji(r,q) = Calpha1(alpha,r,j)*Calpha2(alpha,q,i)
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                  & Calpha2(offsetI),K,0.0E0_realk,Rji,M)

             EJ = EJ + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
             EK = EK + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
             !Transpose Rij 
             EK = EK + KVAL(3,ij)*SPECIALTRANS(n1,n1,Lij,Rij)
             EJ = EJ + KVAL(3,ij)*SPECIALTRANS(n1,n1,Lij,Rji)
          ELSEIF(do1122)THEN
             !Lij(r,q) = Calpha1(beta,r,i)*Calpha1(beta,q,j)
             K = NBA2 !summation dimension
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1MPI(offsetIMPI),K,&
                  & Calpha1MPI(offsetJMPI),K,0.0E0_realk,Lij,M)

             K = NBA !summation dimension
                !FIXME: 1122 Rij = Rji^T if offset1+offset2 = 0
             !Rij(r,q) = Calpha1(beta,r,i)*Calpha2(beta,q,j)
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha2(offsetI),K,&
                  & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)            
             !Rji(r,q) = Calpha1(alpha,r,j)*Calpha2(alpha,q,i)
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha2(offsetJ),K,&
                  & Calpha2(offsetI),K,0.0E0_realk,Rji,M)
             EJ = EJ + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
             EK = EK + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
          ELSE
             !FIXME: 1112 Lij = Lji^T if offset1+offset2 = 0 
             !Lij(r,q) = Calpha1(beta,r,i)*Calpha1(beta,q,j)
             K = NBA2 !summation dimension
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1MPI(offsetIMPI),K,&
                  & Calpha1MPI(offsetJMPI),K,0.0E0_realk,Lij,M)

             !Lji(r,q) = Calpha1(beta,r,j)*Calpha1(beta,q,i)
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1MPI(offsetJMPI),K,&
                  & Calpha1MPI(offsetIMPI),K,0.0E0_realk,Lji,M)

             K = NBA !summation dimension
             !Rij(r,q) = Calpha1(beta,r,i)*Calpha2(beta,q,j)
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetI),K,&
                  & Calpha2(offsetJ),K,0.0E0_realk,Rij,M)            
             !Rji(r,q) = Calpha1(alpha,r,j)*Calpha2(alpha,q,i)
             call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1(offsetJ),K,&
                  & Calpha2(offsetI),K,0.0E0_realk,Rji,M)
             EK = EK + KVAL(3,ij)*SPECIALDDOT(M,N,Lji,Rij,offset1,offset2)
             EJ = EJ + KVAL(3,ij)*SPECIALDDOT(M,N,Lji,Rji,offset1,offset2)
             EJ = EJ + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
             EK = EK + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
          ENDIF
       ENDIF
    ENDDO
    !$OMP END DO
    call mem_dealloc(Rij)
    call mem_dealloc(Rji)
    call mem_dealloc(Lij)
    call mem_dealloc(Lji)
    call collect_thread_memory()
    !$OMP END PARALLEL
    call mem_TurnOffThread_Memory()
    IF(doX2)THEN
       EJK = ED*0.5E0_realk + 7.0E0_realk/32.0E0_realk*EJ + 1.0E0_realk/32.0E0_realk*EK
    ELSEIF(do1122)THEN
       EJK = ED + 5.0E0_realk/4.0E0_realk*EJ - 1.0E0_realk/4.0E0_realk*EK 
    ELSE
       EJK = ED*0.5E0_realk + 7.0E0_realk/32.0E0_realk*EJ + 1.0E0_realk/32.0E0_realk*EK 
    ENDIF
  end subroutine CONTRACTCOEFF1112MPI

  !> \brief Perform F12 energy contraction MPI spec
  !Calpha1(alpha1,q,i)*Calpha2(alpha1,m,j) * Calpha3(alpha2,q,i)*Calpha2(alpha2,m,j)
  !> \author Thomas Kjaergaard
  !> \date Marts 2017
  subroutine ContractCoeff1232MPI(nBA,Calpha1,n1,nocc,Calpha2,ndim22,ndim23,&
       & Calpha3,ndim32,ndim33,EJK,offset1,offset2,Kval,noccpair,NBA2,Calpha1MPI,Calpha2MPI)
    implicit none
    integer,intent(in)        :: nBA,nocc,n1,offset1,offset2,NBA2
    integer,intent(in)        :: noccpair,ndim22,ndim23,ndim32,ndim33
    integer,intent(in)        :: KVAL(3,noccpair)
    real(realk),intent(in)    :: Calpha1(nBA*n1*nocc)
    real(realk),intent(in)    :: Calpha2(nBa*ndim22*nocc)
    real(realk),intent(in)    :: Calpha1MPI(nBA2*n1*nocc)
    real(realk),intent(in)    :: Calpha2MPI(nBa2*ndim22*nocc)
    real(realk),intent(in)    :: Calpha3(nBa*n1*nocc)
    real(realk),intent(inout) :: EJK
    !local variables
    real(realk)               :: EJ, EK, ED
    integer :: ij,i,j,offset1I,offset1J,offset2I,offset2J,M,N,K
    integer :: offset1IMPI,offset1JMPI,offset2IMPI,offset2JMPI
    real(realk),pointer :: Rij(:),Rji(:),Lij(:),Lji(:)
#ifdef VAR_LSDEBUG
    IF(n1.NE.ndim32) call lsquit('ContractCoeff1232 nocc.NE.ndim23',-1)
    IF(nocc.NE.ndim23) call lsquit('ContractCoeff1232 nocc.NE.ndim23',-1)
    IF(nocc.NE.ndim33) call lsquit('ContractCoeff1232 nocc.NE.ndim33',-1)
#endif    
    ED = 0.0E0_realk
    EJ = 0.0E0_realk
    EK = 0.0E0_realk
    M = n1       !rows of Output Matrix
    N = ndim22   !columns of Output Matrix
    call mem_TurnONThread_Memory()
    !$OMP PARALLEL DEFAULT(none) PRIVATE(IJ,I,J,OFFSET1J,OFFSET2J,OFFSET1I,OFFSET2I,OFFSET1JMPI,&
    !$OMP OFFSET2JMPI,OFFSET1IMPI,OFFSET2IMPI,Lij,Rij,Lji,Rji,K) SHARED(M,N,Calpha1,Calpha2,Calpha3,&
    !$OMP kval,noccpair,nba,n1,ndim22,offset1,offset2,NBA2,Calpha1MPI,Calpha2MPI) REDUCTION(+:ED,EJ,EK)
    call init_threadmemvar()
    call mem_alloc(Rij,M*N)
    call mem_alloc(Rji,M*N)
    call mem_alloc(Lij,M*N)
    call mem_alloc(Lji,M*N)
    !$OMP DO 
    DO ij=1,noccpair
       I=KVAL(1,ij)
       J=KVAL(2,ij)
       offset1J = 1+(j-1)*NBA*n1
       offset2J = 1+(j-1)*NBA*ndim22
       offset1JMPI = 1+(j-1)*NBA2*n1
       offset2JMPI = 1+(j-1)*NBA2*ndim22
       IF(I.EQ.J)THEN
          !Diagonal          
          !Lij(n1,ndim22) = Calpha1(nba,n1,j)*Calpha2(nba,ndim22,j)
          K = NBA2      !summation dimension
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1MPI(offset1JMPI),K,&
               & Calpha2MPI(offset2JMPI),K,0.0E0_realk,Lij,M)
          !Rij(n1,ndim22) = Calpha3(nba,n1,j)*Calpha2(nba,ndim22,j)
          K = NBA      !summation dimension
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3(offset1J),K,&
               & Calpha2(offset2J),K,0.0E0_realk,Rij,M)
          ED = ED + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
       ELSE
          !Non Diagonal
          offset1I = 1+(i-1)*NBA*n1
          offset2I = 1+(i-1)*NBA*ndim22
          offset1IMPI = 1+(i-1)*NBA2*n1
          offset2IMPI = 1+(i-1)*NBA2*ndim22

          !Lij(n1,ndim22) = Calpha1(nba,n1,i)*Calpha2(nba,ndim22,j) 
          K = NBA2      !summation dimension
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1MPI(offset1IMPI),K,&
               & Calpha2MPI(offset2JMPI),K,0.0E0_realk,Lij,M)
          !Lji(n1,ndim22) = Calpha1(nba,n1,j)*Calpha2(nba,ndim22,i) 
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha1MPI(offset1JMPI),K,&
               & Calpha2MPI(offset2IMPI),K,0.0E0_realk,Lji,M)

          !Rij(n1,ndim22) = Calpha3(nba,n1,i)*Calpha2(nba,ndim22,j)
          K = NBA      !summation dimension
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3(offset1I),K,&
               & Calpha2(offset2J),K,0.0E0_realk,Rij,M)
          !Rji(n1,ndim22) = Calpha3(nba,n1,j)*Calpha2(nba,ndim22,i)
          call dgemm('T','N',M,N,K,1.0E0_realk,Calpha3(offset1J),K,&
               & Calpha2(offset2I),K,0.0E0_realk,Rji,M)

          EJ = EJ + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rij,offset1,offset2)
          EK = EK + KVAL(3,ij)*SPECIALDDOT(M,N,Lij,Rji,offset1,offset2)
          EK = EK + KVAL(3,ij)*SPECIALDDOT(M,N,Lji,Rij,offset1,offset2)
          EJ = EJ + KVAL(3,ij)*SPECIALDDOT(M,N,Lji,Rji,offset1,offset2)
       ENDIF
    ENDDO
    !$OMP END DO
    call mem_dealloc(Rij)
    call mem_dealloc(Rji)
    call mem_dealloc(Lij)
    call mem_dealloc(Lji)
    call collect_thread_memory()
    !$OMP END PARALLEL
    call mem_TurnOffThread_Memory()
    EJK = -1.0E0_realk*(ED + 7.0E0_realk/16.0E0_realk*EJ + 1.0E0_realk/16.0E0_realk*EK) 
  end subroutine CONTRACTCOEFF1232MPI

  !> \brief extract part of 3 dim array into another 3 dim array
  !> \author Thomas Kjaergaard
  !> \date Sep 2016
  subroutine extractSub3dim(CalphaG,nG1,nG2,nG3,CalphaOut,nO1,nO2,nO3,&
       & st1,e1,st2,e2,st3,e3)
    implicit none
    integer,intent(in) :: nG1,nG2,nG3,nO1,nO2,nO3,st1,e1,st2,e2,st3,e3
    real(realk),intent(in) :: CalphaG(nG1*nG2*nG3)
    real(realk),intent(inout) :: CalphaOut(nO1*nO2*nO3)
    !local variables
    integer :: J,K,OFFO,OFFG
    IF(e1.EQ.nG1)THEN
       IF(st2.EQ.1)THEN
          DO K=st3,e3
             OFFG=1+(K-1)*nG1*nG2
             OFFO=1+(K-st3)*nO1*nO2
             CALL DCOPY(nG1*e2,CalphaG(OFFG),1,CalphaOut(OFFO),1)
          ENDDO
       ELSE
          DO K=st3,e3
             DO J=st2,e2
                OFFG=1+(J-1)*nG1+(K-1)*nG1*nG2
                OFFO=1+(J-st2)*nO1+(K-st3)*nO1*nO2
                CALL DCOPY(nG1,CalphaG(OFFG),1,CalphaOut(OFFO),1)
             ENDDO
          ENDDO
       ENDIF
    ELSE
       call lsquit('extractSub3dim option2 not tested',-1)
!       DO K=st3,e3
!          DO J=st2,e2
!             OFFG=st1+(J-1)*nG1+(K-1)*nG1*nG2
!             OFFO=1+(J-1)*nO1+(K-1)*nO1*nO2
!             CALL DCOPY(nO1,CalphaG(OFFG),1,CalphaOut(OFFO),1)
!          ENDDO
!       ENDDO
    ENDIF

  end subroutine extractSub3dim

  !> \brief extract part of 3 dim array into another 3 dim array
  !> \author Thomas Kjaergaard
  !> \date Sep 2016
  subroutine extractSub3dimAOS2EOS(CalphaG,nG1,nG2,CalphaOut,nO1,nO2,&
       & st1,e1,st2,e2,idxo,noccEOS,noccAOS)
    implicit none
    integer,intent(in) :: nG1,nG2,nO1,nO2,st1,e1,st2,e2,noccEOS,noccAOS
    integer,intent(in) :: idxo(noccEOS)
    real(realk),intent(in) :: CalphaG(nG1*nG2*noccAOS)
    real(realk),intent(inout) :: CalphaOut(nO1*nO2*noccEOS)
    !local variables
    integer :: J,K,OFFO,OFFG,Kx
    IF(e1.EQ.nG1)THEN
       IF(st2.EQ.1)THEN
          DO K=1,nocceos
             Kx = idxo(K)
             OFFG=1+(Kx-1)*nG1*nG2  !AOS index
             OFFO=1+(K-1)*nO1*nO2 !EOS index
             CALL DCOPY(nG1*e2,CalphaG(OFFG),1,CalphaOut(OFFO),1)
          ENDDO
       ELSE
          DO K=1,nocceos
             Kx = idxo(K)
             DO J=st2,e2
                OFFG=1+(J-1)*nG1+(Kx-1)*nG1*nG2     !AOS index
                OFFO=1+(J-st2)*nO1+(K-1)*nO1*nO2  !EOS index
                CALL DCOPY(nG1,CalphaG(OFFG),1,CalphaOut(OFFO),1)
             ENDDO
          ENDDO
       ENDIF
    ELSE
       call lsquit('extractSub3dimAOS2EOS option2 not tested',-1)
    ENDIF

  end subroutine extractSub3dimAOS2EOS

  !> \brief extract part of 3 dim array into another 3 dim array
  !> \author Thomas Kjaergaard
  !> \date Sep 2016
  subroutine extractSub3dimSpecial(CalphaR,nBA,nocvAOS,noccEOS,CalphaTmp,&
       & idxo,offset)
    implicit none
    integer,intent(in) :: nBA,nocvAOS,noccEOS,offset
    integer,intent(in) :: idxo(noccEOS)
!    real(realk),intent(in) :: CalphaR(nBA,nocvAOS,noccEOS)
!    real(realk),intent(inout) :: CalphaTmp(nBA,noccEOS,noccEOS)
    real(realk),intent(in) :: CalphaR(nBA*nocvAOS*noccEOS)
    real(realk),intent(inout) :: CalphaTmp(nBA*noccEOS*noccEOS)
    !local 
    integer :: I,J,Jx,OFFR,OFFO,A
    DO I=1,noccEOS
       DO J=1,noccEOS
          Jx = idxo(J)
          OFFR=1+(offset+Jx-1)*NBA+(I-1)*NBA*nocvAOS 
          OFFO=1+(J-1)*NBA+(I-1)*NBA*noccEOS           
          CALL DCOPY(NBA,CalphaR(OFFR),1,CalphaTmp(OFFO),1)
!          DO A=1,NBA
!             CalphaTmp(A,J,I) = CalphaR(A,offset+Jx,I)
!          ENDDO
       ENDDO
    ENDDO
  end subroutine extractSub3dimSpecial
  

!CCSD routines

!> \brief Calculate the energy contribution for one of the V_A-terms denoted EV1A
!> See Eq. (25) in the DEC-CCSD(2)_/F12 paper
!>
!> \author Yang Min Wang and Thomas Kjaergaard
!> \date May 2016
subroutine F12RIUTIL_CCSDF12_V1a(nBA,nocc,nvirt,nocv,noccfull,Calpha,Taibj,EJK,Kval,noccpair)
   implicit none
   integer,intent(in)        :: nBA,nocc,nvirt,nocv,noccfull
   real(realk),intent(in)    :: Calpha(nBA,nocc,nocv)
   real(realk),intent(in)    :: Taibj(nvirt,nocc,nvirt,nocc)
   integer,intent(in)        :: noccpair
   integer,intent(in)        :: KVAL(3,noccpair)
   real(realk),intent(inout) :: EJK

   !local variables
   real(realk) :: EJ,EK,EJ1,EK1,tmpEJ,tmpEJ1,tmpEK1
   integer :: I,ALPHA,J,A,B,IJ

   EK = 0.0E0_realk
   EJ = 0.0E0_realk
   !$OMP PARALLEL DO DEFAULT(none) PRIVATE(I,J,IJ,ALPHA,tmpEJ,tmpEJ1,&
   !$OMP tmpEK1) SHARED(KVAL,Taibj,Calpha,nocc,nvirt,nocv,noccfull,nba,&
   !$OMP noccpair) REDUCTION(+:EK,EJ)
   DO ij=1,noccpair
      I=KVAL(1,ij)
      J=KVAL(2,ij)
      tmpEJ1 = 0.0E0_realk 
      tmpEK1 = 0.0E0_realk 
      DO B=1,nvirt
         DO A=1,nvirt
            tmpEJ = 0.0E0_realk
            DO ALPHA = 1, NBA
               tmpEJ = tmpEJ + Calpha(ALPHA,I,A+noccfull)*Calpha(ALPHA,J,B+noccfull)
            ENDDO
            tmpEJ1 = tmpEJ1 + tmpEJ*Taibj(A,I,B,J) 
            tmpEK1 = tmpEK1 + tmpEJ*Taibj(A,J,B,I) 
         ENDDO
      ENDDO
      EJ = EJ + KVAL(3,ij)*tmpEJ1
      EK = EK + KVAL(3,ij)*tmpEK1
   ENDDO
   !$OMP END PARALLEL DO
   EJK = -1.25E0_realk*EJ+0.25E0_realk*EK

 end subroutine F12RIUTIL_CCSDF12_V1a

 !> \brief Calculate the energy contribution for one of the V_B-terms denoted EV1B 
 !> See Eq. (A11) in the DEC-CCSD(2)_/F12 paper
 !>
 !> \author Yang Min Wang
 !> \date May 2016
 subroutine F12RIUTIL_CCSDF12_V1b(nBA,offset,nocc,nvirt,nocv,noccfull,Calpha,Tai,EJK,dopair_occ_in)
   implicit none
   integer,intent(in)        :: nBA,nocc,nvirt,nocv,noccfull,offset
   real(realk),intent(in)    :: Calpha(nBA,nocc,nocv)
   real(realk),intent(in)    :: Tai(nvirt,nocc)
   real(realk),intent(inout) :: EJK
   logical,intent(in),optional :: dopair_occ_in(nocc,nocc)
   !local variables
   real(realk) :: EJ,EK,tmpEJ,tmpEK
   integer :: I,ALPHA,J,A
   if(present(dopair_occ_in)) then
      EK = 0.0E0_realk
      EJ = 0.0E0_realk
      !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(I,J,A,ALPHA,tmpEJ,&
      !$OMP tmpEK) SHARED(Tai,Calpha,nocc,nvirt,noccfull,nba,offset,&
      !$OMP dopair_occ_in) REDUCTION(+:EK,EJ)
      DO j=1,nocc
         DO A=1,nvirt
            tmpEJ = 0.0E0_realk
            tmpEK = 0.0E0_realk
            DO i=1,nocc
               IF(dopair_occ_in(I,J))THEN
                  DO ALPHA = 1, NBA
                     tmpEJ = tmpEJ + Calpha(ALPHA,I,I+offset)*Calpha(ALPHA,J,A+noccfull)
                     tmpEK = tmpEK + Calpha(ALPHA,I,A+noccfull)*Calpha(ALPHA,J,I+offset)
                  ENDDO
               ENDIF
            ENDDO
            EJ = EJ + tmpEJ*Tai(a,j)
            EK = EK + tmpEK*Tai(a,j)
         ENDDO
      ENDDO
      !$OMP END PARALLEL DO
      EJK = -1.25E0_realk*EJ+0.25E0_realk*EK
   else
      EK = 0.0E0_realk
      EJ = 0.0E0_realk
      !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(I,J,A,ALPHA,tmpEJ,&
      !$OMP tmpEK) SHARED(Tai,Calpha,nocc,nvirt,noccfull,nba,offset) REDUCTION(+:EK,EJ)
      DO j=1,nocc
         DO A=1,nvirt
            tmpEJ = 0.0E0_realk
            tmpEK = 0.0E0_realk
            DO i=1,nocc
               DO ALPHA = 1, NBA
                  tmpEJ = tmpEJ + Calpha(ALPHA,I,I+offset)*Calpha(ALPHA,J,A+noccfull)
                  tmpEK = tmpEK + Calpha(ALPHA,I,A+noccfull)*Calpha(ALPHA,J,I+offset)
               ENDDO
            ENDDO
            EJ = EJ + tmpEJ*Tai(a,j)
            EK = EK + tmpEK*Tai(a,j)
         ENDDO
      ENDDO
      !$OMP END PARALLEL DO
      EJK = -1.25E0_realk*EJ+0.25E0_realk*EK
   endif   
end subroutine F12RIUTIL_CCSDF12_V1b

!> \brief Perform F12 CCSD energy contraction V2A 
!> \author Thomas Kjaergaard
!> \date Marts 2017
subroutine F12RIUTIL_CCSDF12_V2a(nBA,nocc,nvirt,nocv,noccfull, &
     & CalphaR,CalphaG,Taibj,Energy,SlavesAwake,use_bg_buf,numnodes,&
     & nAuxMPI,mynum,Kval,noccpair)
  implicit none
  integer,intent(in)        :: nBA,nocc,nvirt,nocv,noccfull,numnodes,mynum
  real(realk),intent(in)    :: CalphaR(nBA*nocv*nocv)
  real(realk),intent(in)    :: CalphaG(nBA*nocc*nocv)
  real(realk),intent(in)    :: Taibj(nvirt,nocc,nvirt,nocc)
  integer,intent(in)        :: noccpair
  integer,intent(in)        :: KVAL(3,noccpair)
  integer,intent(in)        :: nAuxMPI(numnodes)    
  real(realk),intent(inout) :: Energy
  logical,intent(in)        :: SlavesAwake,use_bg_buf
#ifdef VAR_MPI
  integer :: inode,nbuf1,NBA2
  integer(kind=ls_mpik) :: node
  integer(kind=long) :: nsize1
  real(realk) :: EnergyTmp
  real(realk),pointer :: CalphaMPI1(:)
#endif
  IF(SlavesAwake)THEN
#ifdef VAR_MPI
     Energy  = 0.0E0_realk
     DO inode = 1,numnodes
        nbuf1 = nAuxMPI(inode)
        NBA2 = nAuxMPI(inode)           !dimension of chunk we are working on 
        nsize1 = nbuf1*nocc*nocv        !CalphaG(NBA,nocc,nocv)
        IF(mynum.EQ.inode-1)THEN
           !I Bcast My Own CalphaG
           node = mynum            
           call ls_mpibcast(CalphaG,nsize1,node,infpar%lg_comm)
           call F12RIUTIL_CCSDF12_V2aSerial(nBA,nBA,nocc,nvirt,nocv,noccfull, &
                & CalphaR,CalphaG,Taibj,EnergyTmp,Kval,noccpair)
        ELSE
           node = inode-1
           !recieve Calpha1 from a different node
           IF(use_bg_buf)THEN
              call mem_pseudo_alloc(CalphaMPI1,nsize1) 
           ELSE
              call mem_alloc(CalphaMPI1,nsize1)
           ENDIF
           call ls_mpibcast(CalphaMPI1,nsize1,node,infpar%lg_comm)
           call F12RIUTIL_CCSDF12_V2aSerial(nBA,nBA2,nocc,nvirt,nocv,noccfull, &
                & CalphaR,CalphaMPI1,Taibj,EnergyTmp,Kval,noccpair)
           IF(use_bg_buf)THEN
              call mem_pseudo_dealloc(CalphaMPI1)
           ELSE
              call mem_dealloc(CalphaMPI1)
           ENDIF
        ENDIF
        Energy = Energy + EnergyTmp
     ENDDO
#else
     call lsquit('F12RIUTILCoef1112 SlavesAwake=.TRUE. require MPI',-1)
#endif
  ELSE
     call F12RIUTIL_CCSDF12_V2aSerial(nBA,nBA,nocc,nvirt,nocv,noccfull, &
          & CalphaR,CalphaG,Taibj,Energy,Kval,noccpair)
  ENDIF

end subroutine F12RIUTIL_CCSDF12_V2a

!> \brief Calculate the energy contribution for one of the V_a-terms denoted EV2A
!> See Eq. (26) in the DEC-CCSD(2)_/F12 paper
!>
!> \author Yang Min Wang
!> \date May 2016
subroutine F12RIUTIL_CCSDF12_V2aSerial(nBA,nBA2,nocc,nvirt,nocv,noccfull, &
     & CalphaR,CalphaG,Taibj,EJK,Kval,noccpair)
  implicit none
   integer,intent(in)        :: nBA,nBA2,nocc,nvirt,nocv,noccfull
   real(realk),intent(in)    :: CalphaR(nBA,nocv,nocv)
   real(realk),intent(in)    :: CalphaG(nBA2,nocc,nocv)
   real(realk),intent(in)    :: Taibj(nvirt,nocc,nvirt,nocc)
   integer,intent(in)        :: noccpair
   integer,intent(in)        :: KVAL(3,noccpair)

   real(realk),intent(inout) :: EJK
   real(realk)               :: EJ,EK,tmpEJ,tmpEK,tmpJ,tmpK
   !local variables
   integer :: q,p,i,j,alpha,a,b,beta,IJ
   real(realk) :: Lpqij,tmpR
   real(realk),pointer :: Rpq(:,:)
   
   EJ =  0.0E0_realk
   EK =  0.0E0_realk
   call mem_TurnONThread_Memory()
   !$OMP PARALLEL DEFAULT(none) PRIVATE(q,p,b,a,alpha,ij,i,j,tmpR,Rpq,&
   !$OMP Lpqij) SHARED(Kval,Taibj,CalphaR,CalphaG,nocv,nvirt,noccfull,nba,noccpair,nba2) REDUCTION(+:EK,EJ)
   call init_threadmemvar()
   call mem_alloc(Rpq,nvirt,nvirt)
   !$OMP DO COLLAPSE(2) 
   DO q=1,nocv 
      DO p=1,nocv
         !Rpq(a,b) = CalphaR(alpha,a,p)*CalphaR(alpha,b,q)
         DO b=1,nvirt 
            DO a=1,nvirt 
               tmpR = 0.0E0_realk
               DO alpha=1,NBA
                  tmpR = tmpR + CalphaR(alpha,p,a+noccfull)*CalphaR(alpha,q,b+noccfull)
               ENDDO
               Rpq(a,b) = tmpR
            ENDDO
         ENDDO
         !Lpq(i,j)
         DO ij=1,noccpair
            I=KVAL(1,ij)
            J=KVAL(2,ij)
            Lpqij =0.0E0_realk
            DO beta =1,NBA2
               Lpqij = Lpqij + CalphaG(beta,i,p)*CalphaG(beta,j,q)
            ENDDO
            Lpqij = Lpqij*KVAL(3,ij)            
            !Energy =+ Taibj(a,i,b,j)*Lpq(ij)*Rpq(a,b)
            !FIXME ADD VIRTUAL PERMUTATIONAL SYMMETRY
            DO b=1,nvirt 
               DO a=1,nvirt 
                  EJ = EJ + Taibj(a,i,b,j)*Lpqij*Rpq(a,b)
                  EK = EK + Taibj(a,j,b,i)*Lpqij*Rpq(a,b)
               ENDDO
            ENDDO
         ENDDO
      ENDDO
   ENDDO
   !$OMP END DO 
   call mem_dealloc(Rpq)
   call collect_thread_memory()
   !$OMP END PARALLEL 
   call mem_TurnOffThread_Memory()
   EJK = 1.25E0_realk*EJ - 0.25E0_realk*EK 
 end subroutine F12RIUTIL_CCSDF12_V2aSerial

!> \brief Calculate the energy contribution for one of the V_B-terms denoted EV2B
!> See Eq. (A12) in the DEC-CCSD(2)_/F12 paper
!>
!> \author Yang Min Wang
!> \date May 2016
subroutine F12RIUTIL_CCSDF12_V2b(nBA,offset,nocc,nvirt,nocv,noccfull,CalphaR,&
     & CalphaG,Tai,Energy,SlavesAwake,use_bg_buf,numnodes,nAuxMPI,mynum,dopair_occ)
   implicit none
   integer,intent(in)        :: nBA,nocc,nvirt,nocv,noccfull,offset
   integer,intent(in)        :: mynum,numnodes
   real(realk),intent(in)    :: CalphaR(nBA*nocv*nocv)
   real(realk),intent(in)    :: CalphaG(nBA*nocc*nocv)
   real(realk),intent(in)    :: Tai(nvirt,nocc)
   integer,intent(in)        :: nAuxMPI(numnodes)    
   real(realk),intent(inout) :: Energy
   logical,intent(in)        :: SlavesAwake,use_bg_buf
   logical,intent(in),optional :: dopair_occ(nocc,nocc)
   !local variable
#ifdef VAR_MPI
   integer :: inode,nbuf1,NBA2
   integer(kind=ls_mpik) :: node
   integer(kind=long) :: nsize1
   real(realk) :: EnergyTmp
   real(realk),pointer :: CalphaMPI1(:)
#endif
   IF(SlavesAwake)THEN
#ifdef VAR_MPI
      Energy  = 0.0E0_realk
      DO inode = 1,numnodes
         nbuf1 = nAuxMPI(inode)
         NBA2 = nAuxMPI(inode)           !dimension of chunk we are working on 
         nsize1 = nbuf1*nocc*nocv        !CalphaG(NBA,nocc,nocv)
         IF(mynum.EQ.inode-1)THEN
            !I Bcast My Own CalphaG
            node = mynum            
            call ls_mpibcast(CalphaG,nsize1,node,infpar%lg_comm)
            call F12RIUTIL_CCSDF12_V2bSerial(nBA,nBA,offset,nocc,nvirt,nocv,noccfull,&
                 & CalphaR,CalphaG,Tai,EnergyTmp,dopair_occ)
         ELSE
            node = inode-1
            !recieve Calpha1 from a different node
            IF(use_bg_buf)THEN
               call mem_pseudo_alloc(CalphaMPI1,nsize1) 
            ELSE
               call mem_alloc(CalphaMPI1,nsize1)
            ENDIF
            call ls_mpibcast(CalphaMPI1,nsize1,node,infpar%lg_comm)
            call F12RIUTIL_CCSDF12_V2bSerial(nBA,nBA2,offset,nocc,nvirt,nocv,noccfull,&
                 & CalphaR,CalphaMPI1,Tai,EnergyTmp,dopair_occ)
            IF(use_bg_buf)THEN
               call mem_pseudo_dealloc(CalphaMPI1)
            ELSE
               call mem_dealloc(CalphaMPI1)
            ENDIF
         ENDIF
         Energy = Energy + EnergyTmp
      ENDDO
#else
      call lsquit('F12RIUTILCoef1112 SlavesAwake=.TRUE. require MPI',-1)
#endif
   ELSE
      call F12RIUTIL_CCSDF12_V2bSerial(nBA,nBA,offset,nocc,nvirt,nocv,noccfull,&
           & CalphaR,CalphaG,Tai,Energy,dopair_occ)
   ENDIF
 end subroutine F12RIUTIL_CCSDF12_V2b

!> \brief Calculate the energy contribution for one of the V_B-terms denoted EV2B
!> See Eq. (A12) in the DEC-CCSD(2)_/F12 paper
!>
!> \author Yang Min Wang
!> \date May 2016
subroutine F12RIUTIL_CCSDF12_V2bSerial(nBA,nBA2,offset,nocc,nvirt,nocv,noccfull,&
     & CalphaR,CalphaG,Tai,EJK,dopair_occ)
   implicit none
   integer,intent(in)        :: nBA,nBA2,nocc,nvirt,nocv,noccfull,offset
   real(realk),intent(in)    :: CalphaR(nBA,nocv,nocv)
   real(realk),intent(in)    :: CalphaG(nBA2,nocc,nocv)
   real(realk),intent(in)    :: Tai(nvirt,nocc)
   real(realk),intent(inout) :: EJK
   real(realk)               :: EJ,EK
   logical,intent(in),optional :: dopair_occ(nocc,nocc)
   !local variable
   integer :: q,p,i,j,alpha,a,beta,IJ
   real(realk) :: tmpR1,tmpR2,Rpqij
!   real(realk) :: Lpq1(nvirt,nocc),Lpq2(nvirt,nocc)
   real(realk),pointer :: Lpq1(:,:),Lpq2(:,:)
   real(realk) :: tmpG(nocc),tmpEJ,tmpEK,tmpG1

   if(present(dopair_occ)) then
      EJ =  0.0E0_realk
      EK =  0.0E0_realk
      !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(q,p,a,i,j,alpha,tmpR1,tmpR2,tmpG1,tmpEJ,&
      !$OMP tmpEK) SHARED(Tai,CalphaR,CalphaG,nocv,nvirt,noccfull,nba,nba2,nocc,offset,dopair_occ) REDUCTION(+:EK,EJ)
      DO J=1,nocc
         DO a=1,nvirt
            tmpEJ = 0.0E0_realk
            tmpEK = 0.0E0_realk
            DO I=1,nocc
               if(dopair_occ(I,J)) then          
                  DO p=1,nocv
                     DO q=1,nocv
                        tmpR1 = 0.0E0_realk
                        tmpR2 = 0.0E0_realk
                        DO alpha = 1, NBA
                           tmpR1 = tmpR1 + CalphaR(alpha,i+offset,p)*CalphaR(alpha,a+noccfull,q)
                           tmpR2 = tmpR2 + CalphaR(alpha,i+offset,q)*CalphaR(alpha,a+noccfull,p)
                        ENDDO
                        tmpG1 = 0.0E0_realk
                        DO beta = 1, NBA2
                           tmpG1 = tmpG1 + CalphaG(beta,i,p)*CalphaG(beta,j,q)
                        ENDDO
                        tmpEJ = tmpEJ + tmpR1*tmpG1
                        tmpEK = tmpEK + tmpR2*tmpG1
                     ENDDO
                  ENDDO
               endif
            ENDDO
            EJ = EJ + tmpEJ*Tai(a,j)
            EK = EK + tmpEK*Tai(a,j)
         ENDDO
      ENDDO
      !$OMP END PARALLEL DO
      EJK = 1.25E0_realk*EJ - 0.25E0_realk*EK
   ELSE
      EJ =  0.0E0_realk
      EK =  0.0E0_realk
      call mem_TurnONThread_Memory()
      !$OMP PARALLEL DEFAULT(none) PRIVATE(q,p,a,i,j,alpha,tmpR1,tmpR2,Lpq1,Lpq2,tmpG,tmpEJ,&
      !$OMP tmpEK) SHARED(Tai,CalphaR,CalphaG,nocv,nvirt,noccfull,nba,nba2,nocc,offset) REDUCTION(+:EK,EJ)
      call init_threadmemvar()
      call mem_alloc(Lpq1,nvirt,nocc)
      call mem_alloc(Lpq2,nvirt,nocc)
      !sum over alpha
      !$OMP DO COLLAPSE(2) 
      DO p=1,nocv
         DO q=1,nocv 
            !Lpq(a,i)
            DO i=1,nocc
               DO a=1,nvirt
                  tmpR1 = 0.0E0_realk
                  tmpR2 = 0.0E0_realk
                  DO alpha = 1, NBA
                     tmpR1 = tmpR1 + CalphaR(alpha,i+offset,p)*CalphaR(alpha,a+noccfull,q)
                     tmpR2 = tmpR2 + CalphaR(alpha,i+offset,q)*CalphaR(alpha,a+noccfull,p)
                  ENDDO
                  Lpq1(a,i) = tmpR1
                  Lpq2(a,i) = tmpR2
               ENDDO
            ENDDO
            !sum over beta
            DO j=1,nocc 
               DO i=1,nocc
                  tmpG(i) = 0.0E0_realk
                  DO beta = 1,NBA2
                     tmpG(i) = tmpG(i) + CalphaG(beta,i,p)*CalphaG(beta,j,q)
                  ENDDO
               ENDDO
               DO a=1,nvirt 
                  tmpEJ = 0.0E0_realk
                  tmpEK = 0.0E0_realk
                  DO i=1,nocc
                     tmpEJ = tmpEJ + Lpq1(a,i)*tmpG(i)
                     tmpEK = tmpEK + Lpq2(a,i)*tmpG(i)
                  ENDDO
                  EJ = EJ + tmpEJ*Tai(a,j)  
                  EK = EK + tmpEK*Tai(a,j)
               ENDDO
            ENDDO
         ENDDO
      ENDDO
      !$OMP END DO
      call mem_dealloc(Lpq1)
      call mem_dealloc(Lpq2)
      call collect_thread_memory()
      !$OMP END PARALLEL 
      call mem_TurnOffThread_Memory()
      EJK = 1.25E0_realk*EJ - 0.25E0_realk*EK
   ENDIF
 end subroutine F12RIUTIL_CCSDF12_V2bSerial

!> \brief Calculate the energy contribution for two of the V_a-terms denoted EV3A and EV4A 
!> See Eqs. (26) and (28) in the DEC-CCSD(2)_/F12 paper
!>
!> \author Yang Min Wang
!> \date May 2016
subroutine F12RIUTIL_CCSDF12_V3aV4a(nBA,nocc,nvirt,nocv,noccfull,ncabsMO,&
      & CalphaRcabs,CalphaGcabs,CalphaR,CalphaG,Taibj,EJK3,EJK4,&
      & SlavesAwake,use_bg_buf,numnodes,nAuxMPI,mynum,Kval,noccpair)
   implicit none
   integer,intent(in)        :: nBA,nocc,nvirt,nocv,noccfull,ncabsMO
   integer,intent(in)        :: mynum,numnodes
   real(realk),intent(in)    :: CalphaRcabs(nBA*nocv*ncabsMO)
   real(realk),intent(in)    :: CalphaGcabs(nBA*nocc*ncabsMO)
   real(realk),intent(in)    :: CalphaR(nBA*nocv*nocv)
   real(realk),intent(in)    :: CalphaG(nBA*nocc*nocv)
   real(realk),intent(in)    :: Taibj(nvirt,nocc,nvirt,nocc)
   real(realk),intent(inout) :: EJK3,EJK4
   integer,intent(in)        :: noccpair
   integer,intent(in)        :: nAuxMPI(numnodes)    
   logical,intent(in)        :: SlavesAwake,use_bg_buf
   integer,intent(in)        :: KVAL(3,noccpair)
   !local variable
#ifdef VAR_MPI
   integer :: inode,nbuf1,NBA2
   integer(kind=ls_mpik) :: node
   integer(kind=long) :: nsize1,nsize2
   real(realk) :: EJK3TMP,EJK4TMP
   real(realk),pointer :: CalphaMPI1(:),CalphaMPI2(:)
#endif
   IF(SlavesAwake)THEN
#ifdef VAR_MPI
      EJK3 = 0.0E0_realk
      EJK4 = 0.0E0_realk
      DO inode = 1,numnodes
         nbuf1 = nAuxMPI(inode)
         NBA2 = nAuxMPI(inode)           !dimension of chunk we are working on 
         nsize1 = nbuf1*nocc*nocv        !size CalphaG
         nsize2 = nbuf1*nocc*ncabsMO     !size CalphaGcabs
         IF(mynum.EQ.inode-1)THEN
            !I Bcast My Own CalphaG
            node = mynum            
            call ls_mpibcast(CalphaG,nsize1,node,infpar%lg_comm)
            call ls_mpibcast(CalphaGcabs,nsize2,node,infpar%lg_comm)
            call F12RIUTIL_CCSDF12_V3aV4aSerial(nBA,nBA,nocc,nvirt,nocv,&
                 & noccfull,ncabsMO,CalphaRcabs,CalphaGcabs,CalphaR,&
                 & CalphaG,Taibj,EJK3Tmp,EJK4Tmp,Kval,noccpair)
         ELSE
            node = inode-1
            !recieve Calpha1 from a different node
            IF(use_bg_buf)THEN
               call mem_pseudo_alloc(CalphaMPI1,nsize1) 
               call mem_pseudo_alloc(CalphaMPI2,nsize2) 
            ELSE
               call mem_alloc(CalphaMPI1,nsize1)
               call mem_alloc(CalphaMPI2,nsize2)
            ENDIF
            call ls_mpibcast(CalphaMPI1,nsize1,node,infpar%lg_comm)
            call ls_mpibcast(CalphaMPI2,nsize2,node,infpar%lg_comm)
            call F12RIUTIL_CCSDF12_V3aV4aSerial(nBA,nBA2,nocc,nvirt,nocv,&
                 & noccfull,ncabsMO,CalphaRcabs,CalphaMPI2,CalphaR,&
                 & CalphaMPI1,Taibj,EJK3TMP,EJK4TMP,Kval,noccpair)
            IF(use_bg_buf)THEN
               call mem_pseudo_dealloc(CalphaMPI1)
               call mem_pseudo_dealloc(CalphaMPI2)
            ELSE
               call mem_dealloc(CalphaMPI1)
               call mem_dealloc(CalphaMPI2)
            ENDIF
         ENDIF
         EJK3 = EJK3 + EJK3TMP
         EJK4 = EJK4 + EJK4TMP 
      ENDDO
#else
      call lsquit('F12RIUTILCoef1112 SlavesAwake=.TRUE. require MPI',-1)
#endif
   ELSE
      call F12RIUTIL_CCSDF12_V3aV4aSerial(nBA,nBA,nocc,nvirt,nocv,noccfull,ncabsMO,&
           & CalphaRcabs,CalphaGcabs,CalphaR,CalphaG,Taibj,EJK3,EJK4,Kval,noccpair)
   ENDIF

 end subroutine F12RIUTIL_CCSDF12_V3aV4a

!> \brief Calculate the energy contribution for two of the V_a-terms denoted EV3A and EV4A 
!> See Eqs. (26) and (28) in the DEC-CCSD(2)_/F12 paper
!>
!> \author Yang Min Wang
!> \date May 2016
subroutine F12RIUTIL_CCSDF12_V3aV4aSerial(nBA,nBA2,nocc,nvirt,nocv,noccfull,ncabsMO,&
      & CalphaRcabs,CalphaGcabs,CalphaR,CalphaG,Taibj,EJK3,EJK4,Kval,noccpair)
   implicit none
   integer,intent(in)        :: nBA,nBA2,nocc,nvirt,nocv,noccfull,ncabsMO
   real(realk),intent(in)    :: CalphaRcabs(nBA,nocv,ncabsMO)
   real(realk),intent(in)    :: CalphaGcabs(nBA2,nocc,ncabsMO)
   real(realk),intent(in)    :: CalphaR(nBA,nocv,nocv)
   real(realk),intent(in)    :: CalphaG(nBA2,nocc,nocv)
   real(realk),intent(in)    :: Taibj(nvirt,nocc,nvirt,nocc)
   real(realk),intent(inout) :: EJK3,EJK4
   integer,intent(in)        :: noccpair
   integer,intent(in)        :: KVAL(3,noccpair)
   !local variables
   integer     :: m,c,i,j,a,b,alpha,beta,IJ
   real(realk) :: EJ3,tmpJ,Rcmij,Rcmji,Jfac,Kfac
!   real(realk) :: Lcm(nvirt,nvirt) !FIXME ALLOCATE ON HEAP MEMORY
   real(realk),pointer :: Lcm(:,:)
   EJ3 = 0.0E0_realk
   call mem_TurnONThread_Memory()
   !$OMP PARALLEL DEFAULT(none) PRIVATE(m,c,i,j,a,b,alpha,beta,IJ,tmpJ,&
   !$OMP Rcmij,Rcmji,Jfac,Kfac,Lcm) SHARED(nBA,nBA2,nocc,nvirt,noccfull,ncabsMO,&
   !$OMP CalphaRcabs,CalphaGcabs,CalphaR,CalphaG,Taibj,kval,noccpair) REDUCTION(+:EJ3)
   call init_threadmemvar()
   call mem_alloc(Lcm,nvirt,nvirt)
   !$OMP DO COLLAPSE(2)
   DO c=1,ncabsMO
      DO m=1,noccfull
         DO b=1,nvirt 
            DO a=1,nvirt 
               Lcm(a,b) = 0.0E0_realk
               DO alpha = 1,NBA
                  Lcm(a,b) = Lcm(a,b) + CalphaR(alpha,a+noccfull,m)*CalphaRcabs(alpha,b+noccfull,c)
               ENDDO
            ENDDO
         ENDDO
         tmpJ=0.0E0_realk         
         do ij = 1,noccpair
            i=KVAL(1,ij)
            j=KVAL(2,ij)
            IF(i.EQ.j)THEN
               Rcmij = 0.0E0_realk
               DO beta = 1,NBA2
                  Rcmij = Rcmij + CalphaG(beta,i,m)*CalphaGcabs(beta,i,c)
               ENDDO
               DO b=1,nvirt 
                  DO a=1,nvirt 
                     tmpJ = tmpJ + Rcmij*Lcm(a,b)*Taibj(a,i,b,i)
                  ENDDO
               ENDDO
            ELSE
               Rcmij = 0.0E0_realk
               Rcmji = 0.0E0_realk
               DO beta = 1,NBA2
                  Rcmij = Rcmij + CalphaG(beta,i,m)*CalphaGcabs(beta,j,c)
                  Rcmji = Rcmji + CalphaG(beta,j,m)*CalphaGcabs(beta,i,c)
               ENDDO
               Jfac = 1.25E0_realk*Rcmij - 0.25E0_realk*Rcmji
               Kfac = 1.25E0_realk*Rcmji - 0.25E0_realk*Rcmij
               !Running through Taibj(a,i,b,j)  ncabsMO*noccfull times
               DO b=1,nvirt 
                  DO a=1,nvirt 
                     tmpJ = tmpJ + Jfac*Lcm(a,b)*Taibj(a,i,b,j) 
                     tmpJ = tmpJ + Kfac*Lcm(a,b)*Taibj(a,j,b,i) 
                  ENDDO
               ENDDO
            ENDIF
         enddo
         EJ3 = EJ3 + tmpJ
      ENDDO
   ENDDO
   !$OMP END DO
   call mem_dealloc(Lcm)
   call collect_thread_memory()
   !$OMP END PARALLEL 
   call mem_TurnOffThread_Memory()
   EJK3 = EJ3
   EJK4 = EJK3

 end subroutine F12RIUTIL_CCSDF12_V3aV4aSerial

!> \brief Calculate the energy contribution for two of the V_B-terms denoted EV3B and EV4B
!> See Eqs. (A13)-(A14) in the DEC-CCSD(2)_/F12 paper
!>
!> \author Yang Min Wang
!> \date May 2016
subroutine F12RIUTIL_CCSDF12_V3bV4b(nBA,offset,nocc,nvirt,nocv,noccfull,ncabsMO,&
      & CalphaRcabs,CalphaGcabs,CalphaR,CalphaG,Tai,EJK3,EJK4,&
      & SlavesAwake,use_bg_buf,numnodes,nAuxMPI,mynum,Kval,noccpair)
   implicit none
   integer,intent(in)        :: nBA,nocc,nvirt,nocv,noccfull,ncabsMO,offset
   integer,intent(in)        :: mynum,numnodes
   real(realk),intent(in)    :: CalphaRcabs(nBA*nocv*ncabsMO)
   real(realk),intent(in)    :: CalphaGcabs(nBA*nocc*ncabsMO)
   real(realk),intent(in)    :: CalphaR(nBA*nocv*nocv)
   real(realk),intent(in)    :: CalphaG(nBA*nocc*nocv)
   real(realk),intent(in)    :: Tai(nvirt,nocc)
   real(realk),intent(inout) :: EJK3,EJK4
   integer,intent(in)        :: noccpair
   integer,intent(in)        :: nAuxMPI(numnodes)    
   logical,intent(in)        :: SlavesAwake,use_bg_buf
   integer,intent(in)        :: KVAL(3,noccpair)
   !local variable
#ifdef VAR_MPI
   integer :: inode,nbuf1,NBA2
   integer(kind=ls_mpik) :: node
   integer(kind=long) :: nsize1,nsize2
   real(realk) :: EJK3TMP,EJK4TMP
   real(realk),pointer :: CalphaMPI1(:),CalphaMPI2(:)
#endif
   IF(SlavesAwake)THEN
#ifdef VAR_MPI
      EJK3 = 0.0E0_realk
      EJK4 = 0.0E0_realk
      DO inode = 1,numnodes
         nbuf1 = nAuxMPI(inode)
         NBA2 = nAuxMPI(inode)           !dimension of chunk we are working on 
         nsize1 = nbuf1*nocc*nocv        !size CalphaG
         nsize2 = nbuf1*nocc*ncabsMO     !size CalphaGcabs
         IF(mynum.EQ.inode-1)THEN
            !I Bcast My Own CalphaG
            node = mynum            
            call ls_mpibcast(CalphaG,nsize1,node,infpar%lg_comm)
            call ls_mpibcast(CalphaGcabs,nsize2,node,infpar%lg_comm)
            call F12RIUTIL_CCSDF12_V3bV4bSerial(nBA,nBA2,offset,nocc,nvirt,nocv,noccfull,&
                 & ncabsMO,CalphaRcabs,CalphaGcabs,CalphaR,CalphaG,Tai,EJK3Tmp,EJK4Tmp,&
                 & Kval,noccpair)
         ELSE
            node = inode-1
            !recieve Calpha1 from a different node
            IF(use_bg_buf)THEN
               call mem_pseudo_alloc(CalphaMPI1,nsize1) 
               call mem_pseudo_alloc(CalphaMPI2,nsize2) 
            ELSE
               call mem_alloc(CalphaMPI1,nsize1)
               call mem_alloc(CalphaMPI2,nsize2)
            ENDIF
            call ls_mpibcast(CalphaMPI1,nsize1,node,infpar%lg_comm)
            call ls_mpibcast(CalphaMPI2,nsize2,node,infpar%lg_comm)
            call F12RIUTIL_CCSDF12_V3bV4bSerial(nBA,nBA2,offset,nocc,nvirt,nocv,noccfull,&
                 & ncabsMO,CalphaRcabs,CalphaMPI2,CalphaR,CalphaMPI1,Tai,EJK3Tmp,EJK4Tmp,&
                 & Kval,noccpair)
            IF(use_bg_buf)THEN
               call mem_pseudo_dealloc(CalphaMPI1)
               call mem_pseudo_dealloc(CalphaMPI2)
            ELSE
               call mem_dealloc(CalphaMPI1)
               call mem_dealloc(CalphaMPI2)
            ENDIF
         ENDIF
         EJK3 = EJK3 + EJK3TMP
         EJK4 = EJK4 + EJK4TMP 
      ENDDO
#else
      call lsquit('F12RIUTILCoef1112 SlavesAwake=.TRUE. require MPI',-1)
#endif
   ELSE
      call F12RIUTIL_CCSDF12_V3bV4bSerial(nBA,nBA,offset,nocc,nvirt,nocv,noccfull,ncabsMO,&
           & CalphaRcabs,CalphaGcabs,CalphaR,CalphaG,Tai,EJK3,EJK4,Kval,noccpair)
   ENDIF

 end subroutine F12RIUTIL_CCSDF12_V3bV4b

!> \brief Calculate the energy contribution for two of the V_B-terms denoted EV3B and EV4B
!> See Eqs. (A13)-(A14) in the DEC-CCSD(2)_/F12 paper
!>
!> \author Yang Min Wang
!> \date May 2016
subroutine F12RIUTIL_CCSDF12_V3bV4bSerial(nBA,nBA2,offset,nocc,nvirt,nocv,noccfull,ncabsMO,&
      & CalphaRcabs,CalphaGcabs,CalphaR,CalphaG,Tai,EJK3,EJK4,Kval,noccpair)
   implicit none
   integer,intent(in)        :: nBA,nBA2,nocc,nvirt,nocv,noccfull,ncabsMO,offset
   real(realk),intent(in)    :: CalphaRcabs(nBA,nocv,ncabsMO)
   real(realk),intent(in)    :: CalphaGcabs(nBA2,nocc,ncabsMO)
   real(realk),intent(in)    :: CalphaR(nBA,nocv,nocv)
   real(realk),intent(in)    :: CalphaG(nBA2,nocc,nocv)
   real(realk),intent(in)    :: Tai(nvirt,nocc)
   real(realk),intent(inout) :: EJK3,EJK4
   integer,intent(in)        :: noccpair
   integer,intent(in)        :: KVAL(3,noccpair)
   !local variables
   integer     :: m,c,i,j,a,alpha,beta,IJ
   real(realk) :: tmpR3,Rcmji1,Rcmji2,tmpR4
   real(realk) :: EK3, EK4, EJ3, EJ4
   real(realk),pointer :: Lcm1(:,:),Lcm2(:,:) 
   EJ3 =  0.0E0_realk
   EK3 =  0.0E0_realk
   EJ4 =  0.0E0_realk
   EK4 =  0.0E0_realk
   call mem_TurnONThread_Memory()
   !$OMP PARALLEL DEFAULT(none) PRIVATE(a,m,c,i,j,ij,alpha,beta,Lcm1,Lcm2,&
   !$OMP tmpR3,tmpR4,Rcmji1,Rcmji2) SHARED(nBA,nBA2,nocc,nvirt,ncabsMO,&
   !$OMP noccfull,offset,CalphaRcabs,CalphaGcabs,CalphaR,CalphaG,Tai,kval,&
   !$OMP noccpair) REDUCTION(+:EJ3,EK3,EJ4,EK4)
   call init_threadmemvar()
   call mem_alloc(Lcm1,nvirt,nocc)
   call mem_alloc(Lcm2,nvirt,nocc)
   !$OMP DO COLLAPSE(2)
   DO c=1,ncabsMO
      DO m=1,noccfull
         do i=1,nocc
            DO a=1,nvirt
               tmpR3 = 0.0E0_realk
               tmpR4 = 0.0E0_realk
               DO alpha = 1,NBA
                  tmpR3 = tmpR3 + CalphaR(alpha,i+offset,m)*CalphaRcabs(alpha,a+noccfull,c)
                  tmpR4 = tmpR4 + CalphaR(alpha,a+noccfull,m)*CalphaRcabs(alpha,i+offset,c)
               ENDDO
               Lcm1(a,i) = tmpR3
               Lcm2(a,i) = tmpR4
            ENDDO
         enddo
         DO ij=1,noccpair
            I=KVAL(1,ij)
            J=KVAL(2,ij)
            !Rcmji
            Rcmji1 = 0.0E0_realk
            Rcmji2 = 0.0E0_realk
            DO beta = 1,NBA2
               Rcmji1 = Rcmji1 + CalphaG(beta,i,m)*CalphaGcabs(beta,j,c)
               Rcmji2 = Rcmji2 + CalphaG(beta,j,m)*CalphaGcabs(beta,i,c)
            ENDDO
            IF(I.EQ.J)THEN
               DO a=1,nvirt
                  EJ3 = EJ3 + Lcm1(a,i)*Tai(a,j)*Rcmji1
                  EK3 = EK3 + Lcm2(a,i)*Tai(a,j)*Rcmji1
                  EJ4 = EJ4 + Lcm2(a,i)*Tai(a,j)*Rcmji2
                  EK4 = EK4 + Lcm1(a,i)*Tai(a,j)*Rcmji2
               ENDDO
            ELSE
               DO a=1,nvirt
                  EJ3 = EJ3 + Lcm1(a,i)*Tai(a,j)*Rcmji1 + Lcm1(a,j)*Tai(a,i)*Rcmji2
                  EK3 = EK3 + Lcm2(a,i)*Tai(a,j)*Rcmji1 + Lcm2(a,j)*Tai(a,i)*Rcmji2
                  EJ4 = EJ4 + Lcm2(a,i)*Tai(a,j)*Rcmji2 + Lcm2(a,j)*Tai(a,i)*Rcmji1
                  EK4 = EK4 + Lcm1(a,i)*Tai(a,j)*Rcmji2 + Lcm1(a,j)*Tai(a,i)*Rcmji1
               ENDDO
            ENDIF
         ENDDO
      enddo
   ENDDO
   !$OMP END DO
   call mem_dealloc(Lcm1)
   call mem_dealloc(Lcm2)
   call collect_thread_memory()
   !$OMP END PARALLEL 
   call mem_TurnOffThread_Memory()
   EJK3 = 1.25E0_realk*EJ3-0.25E0_realk*EK3
   EJK4 = 1.25E0_realk*EJ4-0.25E0_realk*EK4
 end subroutine F12RIUTIL_CCSDF12_V3bV4bSerial

 !> \brief Calculate the energy contribution for two of the C-terms denoted EC1 and EC2
 !> See Eqs. (A1)-(A2) in the DEC-CCSD(2)_/F12 paper
 !>
 !> \author Yang Min Wang
 !> \date May 2016
 subroutine F12RIUTIL_CCSDF12_C1aC2a(nBA,nocc,nvirt,nocv,noccfull &
      & ,CalphaC,CalphaD,Taibj,EJK,Kval,noccpair)
   
   implicit none
   integer,intent(in)        :: nBA,nocc,nvirt,nocv,noccfull
   real(realk),intent(in)    :: CalphaC(nBA,nocc,nocv)
   real(realk),intent(in)    :: CalphaD(nBA,nocc,nvirt)
   real(realk),intent(in)    :: Taibj(nvirt,nocc,nvirt,nocc)
   real(realk),intent(inout) :: EJK
   integer,intent(in)        :: noccpair
   integer,intent(in)        :: KVAL(3,noccpair)
   ! local variables
   integer :: a,b,i,j,alpha,IJ
   real(realk) :: tmp,tmpJ,tmpK
   real(realk) :: EJ,EK
   EJ =  0.0E0_realk
   EK =  0.0E0_realk
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(a,b,i,j,alpha,&
   !$OMP tmp,ij) SHARED(KVAL,noccpair,nBA,nvirt,Taibj,&
   !$OMP CalphaC,CalphaD,noccfull) REDUCTION(+:EJ,EK)
   DO ij=1,noccpair
      DO b=1,nvirt
         I=KVAL(1,ij)
         J=KVAL(2,ij)
         DO a=1,nvirt
            tmp  = 0.0E0_realk
            DO alpha = 1,nBA
               tmp = tmp + CalphaC(alpha,i,a+noccfull)*CalphaD(alpha,j,b) + &
                    & CalphaC(alpha,j,b+noccfull)*CalphaD(alpha,i,a)
            ENDDO
            EJ = EJ + KVAL(3,ij)*tmp*Taibj(a,i,b,j)
            EK = EK + KVAL(3,ij)*tmp*Taibj(a,j,b,i)
         ENDDO
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
   EJK = -1.25E0_realk*EJ + 0.25E0_realk*EK

 end subroutine F12RIUTIL_CCSDF12_C1aC2a

 !> \brief Calculate the energy contribution for two of the C-terms denoted EC1 and EC2
 !> See Eqs. (A1)-(A2) in the DEC-CCSD(2)_/F12 paper
 !>
 !> \author Yang Min Wang
 !> \date May 2016
 subroutine F12RIUTIL_MP2F12_C1C2_dec(nBA,nocc,nvirt, &
      & CalphaV,CalphaD,Taibj,EJK,Kval,noccpair,dopair_occ)
   implicit none
   integer,intent(in)        :: nBA,nocc,nvirt
   real(realk),intent(in)    :: CalphaV(nBA,nvirt,nocc)
   real(realk),intent(in)    :: CalphaD(nBA,nvirt,nocc)
   real(realk),intent(in)    :: Taibj(nvirt,nocc,nvirt,nocc)
   real(realk),intent(inout) :: EJK
   integer,intent(in)        :: noccpair
   integer,intent(in)        :: KVAL(3,noccpair)
   logical,intent(in)        :: dopair_occ(nocc,nocc)
   ! local variables
   integer :: b,j,i,a,alpha,ij
   real(realk) :: tmpR,tmpG,EJ,EK
   EJ =  0.0E0_realk
   EK =  0.0E0_realk
   !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(none) PRIVATE(b,a,i,j,alpha,&
   !$OMP tmpR,tmpG) SHARED(nBA,nocc,nvirt,CalphaV,CalphaD,Taibj,&
   !$OMP kval,noccpair) REDUCTION(+:EJ,EK)
   DO b=1,nvirt
      DO ij=1,noccpair
         i=KVAL(1,ij)
         j=KVAL(2,ij)
!FIXME make this with DGEMMS
         DO a=1,nvirt 
            tmpR = 0.0E0_realk
            tmpG = 0.0E0_realk
            DO alpha = 1,NBA
               tmpR=tmpR + CalphaV(alpha,a,i)*CalphaD(alpha,b,j) + CalphaV(alpha,b,j)*CalphaD(alpha,a,i)
               tmpG=tmpG + CalphaV(alpha,a,j)*CalphaD(alpha,b,i) + CalphaV(alpha,b,i)*CalphaD(alpha,a,j)
            ENDDO
            EJ = EJ + KVAL(3,ij)*tmpR*Taibj(a,i,b,j)
            EK = EK + KVAL(3,ij)*tmpG*Taibj(a,i,b,j)
         ENDDO
      ENDDO
   ENDDO
   !$OMP END PARALLEL DO
   EJK = -5.0E0_realk/4.0E0_realk*EJ + 1.0E0_realk/4.0E0_realk*EK 

 end subroutine F12RIUTIL_MP2F12_C1C2_dec

!> \brief Calculate the energy contribution for two of the C-terms denoted EC1 and EC2
!> See Eqs. (A3) and (A4) in the DEC-RIMP2-F12 paper
!>
!> \author Yang Min Wang
!> \date May 2016
subroutine F12RIUTIL_MP2F12_C1C2_canonical(offset,nBA,nocc,nvirt,CalphaG,CalphaT,&
     & CalphaR,Energy,EpsOcc,EpsVirt,SlavesAwake,use_bg_buf,numnodes,&
     & nAuxMPI,mynum,Kval,noccpair) 
   implicit none 
   integer,intent(in)        :: nBA,nocc,nvirt,offset
   integer,intent(in)        :: mynum,numnodes
   real(realk),intent(in)    :: CalphaG(nBA*nvirt*nocc),CalphaT(nBA*nvirt*nocc)
   real(realk),intent(in)    :: CalphaR(nBA*nvirt*nocc),EpsOcc(nocc),EpsVirt(nvirt)
   real(realk),intent(inout) :: Energy
   integer,intent(in)        :: noccpair
   logical,intent(in)        :: SlavesAwake,use_bg_buf
   integer,intent(in)        :: KVAL(3,noccpair)
   integer,intent(in)        :: nAuxMPI(numnodes)    
   ! local variables
#ifdef VAR_MPI
   integer :: inode,nbuf1,NBA2
   integer(kind=ls_mpik) :: node
   integer(kind=long) :: nsize1
   real(realk) :: EnergyTMP
   real(realk),pointer :: CalphaMPI1(:)
#endif
   IF(SlavesAwake)THEN
#ifdef VAR_MPI
      Energy = 0.0E0_realk
      DO inode = 1,numnodes
         nbuf1 = nAuxMPI(inode)
         NBA2 = nAuxMPI(inode)           !dimension of chunk we are working on 
         nsize1 = nbuf1*nvirt*nocc       !size CalphaR
         IF(mynum.EQ.inode-1)THEN
            !I Bcast My Own CalphaR
            node = mynum            
            call ls_mpibcast(CalphaR,nsize1,node,infpar%lg_comm)
            call F12RIUTIL_MP2F12_C1C2Serial(offset,nBA,nocc,nvirt,CalphaG,CalphaT,&
                 & CalphaR,NBA,EnergyTmp,EpsOcc,EpsVirt,Kval,noccpair) 
         ELSE
            node = inode-1
            !recieve Calpha1 from a different node
            IF(use_bg_buf)THEN
               call mem_pseudo_alloc(CalphaMPI1,nsize1) 
            ELSE
               call mem_alloc(CalphaMPI1,nsize1)
            ENDIF
            call ls_mpibcast(CalphaMPI1,nsize1,node,infpar%lg_comm)
            call F12RIUTIL_MP2F12_C1C2Serial(offset,nBA,nocc,nvirt,CalphaG,CalphaT,&
                 & CalphaMPI1,NBA2,EnergyTmp,EpsOcc,EpsVirt,Kval,noccpair) 
            IF(use_bg_buf)THEN
               call mem_pseudo_dealloc(CalphaMPI1)
            ELSE
               call mem_dealloc(CalphaMPI1)
            ENDIF
         ENDIF
         Energy = Energy + EnergyTmp
      ENDDO
#else
      call lsquit('F12RIUTILCoef1112 SlavesAwake=.TRUE. require MPI',-1)
#endif
   ELSE
      call F12RIUTIL_MP2F12_C1C2Serial(offset,nBA,nocc,nvirt,CalphaG,CalphaT,&
           & CalphaR,NBA,Energy,EpsOcc,EpsVirt,Kval,noccpair) 
   ENDIF
 end subroutine F12RIUTIL_MP2F12_C1C2_CANONICAL

!> \brief Calculate the energy contribution for two of the C-terms denoted EC1 and EC2
!> See Eqs. (A3) and (A4) in the DEC-RIMP2-F12 paper
!>
!> \author Yang Min Wang
!> \date May 2016
subroutine F12RIUTIL_MP2F12_C1C2Serial(offset,nBA,nocc,nvirt,CalphaG,CalphaT,&
     & CalphaR,NBA2,EJK,EpsOcc,EpsVirt,Kval,noccpair) 
   implicit none 
   integer,intent(in)        :: nBA,nocc,nvirt,offset,NBA2
   real(realk),intent(in)    :: CalphaG(nBA*nvirt*nocc),CalphaT(nBA*nvirt*nocc)
   real(realk),intent(in)    :: CalphaR(nBA2*nvirt*nocc),EpsOcc(nocc),EpsVirt(nvirt)
   real(realk),intent(inout) :: EJK
   integer,intent(in)        :: noccpair
   integer,intent(in)        :: KVAL(3,noccpair)
   ! local variables
   integer :: a,b,i,j,M,N,K,ij,offsetI,offsetJ
   real(realk) :: epsOccij,EJ,EK
   real(realk),pointer  :: Rij(:),Lij(:),Lji(:)!,Rji(:)

   EJ =  0.0E0_realk
   EK =  0.0E0_realk
   M = nvirt   !rows of Output Matrix
   N = nvirt   !columns of Output Matrix
    call mem_TurnONThread_Memory()
   !$OMP PARALLEL DEFAULT(none) PRIVATE(ij,i,j,offsetI,offsetJ,K,epsOccij,Lij,Lji,&
   !$OMP Rij) SHARED(noccpair,KVAL,NBA,nvirt,CalphaG,CalphaT,CalphaR,EpsOcc,EpsVirt,&
   !$OMP M,N,NBA2) REDUCTION(+:EJ,EK)
    call init_threadmemvar()
    call mem_alloc(Rij,M*N)
    call mem_alloc(Lij,M*N)
    call mem_alloc(Lji,M*N)    
    !$OMP DO 
    DO ij=1,noccpair
       I=KVAL(1,ij)
       J=KVAL(2,ij)
       offsetI = 1+(I-1)*NBA*nvirt
       offsetJ = 1+(J-1)*NBA*nvirt
       K = NBA     !summation dimension
       call dgemm('T','N',M,N,K,1.0E0_realk,CalphaG(offsetI),K,&
            & CalphaT(offsetJ),K,0.0E0_realk,Lij,M)
       call dgemm('T','N',M,N,K,1.0E0_realk,CalphaG(offsetJ),K,&
            & CalphaT(offsetI),K,0.0E0_realk,Lji,M)
       K = NBA2     !summation dimension
       offsetI = 1+(I-1)*NBA2*nvirt
       offsetJ = 1+(J-1)*NBA2*nvirt
       call dgemm('T','N',M,N,K,1.0E0_realk,CalphaR(offsetI),K,&
            & CalphaR(offsetJ),K,0.0E0_realk,Rij,M)                   
       EpsOccij = epsOcc(I) + EpsOcc(J)
       call F12RIUTIL_subC1C2(nvirt,EpsOccij,EpsVirt,Lij,Lji,Rij,KVAL(3,ij),EJ,EK)
    ENDDO
    !$OMP END DO
    call mem_dealloc(Rij)
    call mem_dealloc(Lij)
    call mem_dealloc(Lji)
    call collect_thread_memory()
    !$OMP END PARALLEL
    call mem_TurnOffThread_Memory()
   EJK = -5.0E0_realk/4.0E0_realk*EJ + 1.0E0_realk/4.0E0_realk*EK    
 end subroutine F12RIUTIL_MP2F12_C1C2Serial

 !> \brief Perform F12 CCSD energy contraction C1C2  
 !> \author Thomas Kjaergaard
 !> \date Marts 2017
 subroutine F12RIUTIL_subC1C2(nvirt,EpsOccij,EpsVirt,Lij,Lji,Rij,KVAL,EJ1,EK1)
   implicit none
   integer,intent(in) :: nvirt,KVAL
   real(realk),intent(in) :: EpsOccij,EpsVirt(nvirt)
   real(realk),intent(in) :: Lij(nvirt,nvirt)
   real(realk),intent(in) :: Lji(nvirt,nvirt)
   real(realk),intent(in) :: Rij(nvirt,nvirt)
   real(realk),intent(inout) :: EJ1,EK1
   !local variables
   real(realk) :: eps,TmpJ,tmpK
   integer :: a,b
   TmpJ = 0.0E0_realk
   TmpK = 0.0E0_realk
   DO b=1,nvirt
      DO a=1,nvirt 
         eps = EpsOccij - EpsVirt(A) - EpsVirt(B)
         TmpJ = TmpJ + (Lij(a,b) + Lji(b,a))*Rij(a,b)/eps
         TmpK = TmpK + (Lji(a,b) + Lij(b,a))*Rij(a,b)/eps
      ENDDO
   ENDDO
   EJ1 = EJ1 + KVAL*TmpJ
   EK1 = EK1 + KVAL*TmpK
 end subroutine F12RIUTIL_subC1C2

 !> \brief Perform F12 CCSD energy contraction C3
 !> \author Thomas Kjaergaard
 !> \date Marts 2017
 subroutine F12RIUTIL_MP2F12_C3(NBA,nocc,nvirt,Galpha,&
      & Galpha2,Energy,EpsOcc,EpsVirt,SlavesAwake,use_bg_buf,numnodes,&
      & nAuxMPI,mynum,Kval,noccpair)
   implicit none
   integer,intent(in) :: NBA,nocc,nvirt
   integer,intent(in)        :: mynum,numnodes
   real(realk),intent(inout) :: Energy
   real(realk),intent(in) :: Galpha(NBA*nvirt*nocc),Galpha2(NBA*nvirt*nocc)
   real(realk),intent(in) :: EpsOcc(nocc),EpsVirt(nvirt)
   integer,intent(in)        :: noccpair
   integer,intent(in)        :: KVAL(3,noccpair)
   logical,intent(in)        :: SlavesAwake,use_bg_buf
   integer,intent(in)        :: nAuxMPI(numnodes)    
   !local variables
#ifdef VAR_MPI
   integer :: inode,nbuf1,NBA2
   integer(kind=ls_mpik) :: node
   integer(kind=long) :: nsize1
   real(realk) :: EnergyTMP
   real(realk),pointer :: CalphaMPI1(:),CalphaMPI2(:)
#endif
   IF(SlavesAwake)THEN
#ifdef VAR_MPI
      Energy = 0.0E0_realk
      DO inode = 1,numnodes
         nbuf1 = nAuxMPI(inode)
         NBA2 = nAuxMPI(inode)
         nsize1 = nbuf1*nvirt*nocc
         IF(mynum.EQ.inode-1)THEN
            node = mynum            
            IF(size(Galpha).NE.nsize1)call lsquit('MPI Bcast error in Full RIMP2F12 B1',-1)
            call ls_mpibcast(Galpha,nsize1,node,infpar%lg_comm)   !CalphaTmp(NBA,nocv,nocc)
            IF(size(Galpha2).NE.nsize1)call lsquit('MPI Bcast error in Full RIMP2F12 B2',-1)
            call ls_mpibcast(Galpha2,nsize1,node,infpar%lg_comm) !CalphaTmp(NBA,nocc,nvirt)
            call F12RIUTIL_MP2F12_C3Serial(NBA,nocc,nvirt,Galpha,&
                 & Galpha2,EnergyTmp,EpsOcc,EpsVirt,Kval,noccpair)
         ELSE
            node = inode-1
            !recieve
            IF(use_bg_buf)THEN
               call mem_pseudo_alloc(CalphaMPI1,nsize1)
               call mem_pseudo_alloc(CalphaMPI2,nsize1)
            ELSE
               call mem_alloc(CalphaMPI1,nsize1)
               call mem_alloc(CalphaMPI2,nsize1)
            ENDIF
            call ls_mpibcast(CalphaMPI1,nsize1,node,infpar%lg_comm)
            call ls_mpibcast(CalphaMPI2,nsize1,node,infpar%lg_comm)
            call F12RIUTIL_MP2F12_C3MPI(NBA,nocc,nvirt,CalphaMPI1,&
                 & CalphaMPI2,NBA2,Galpha,Galpha2,Energytmp,EpsOcc,EpsVirt,&
                 & Kval,noccpair)
            IF(use_bg_buf)THEN
               call mem_pseudo_dealloc(CalphaMPI2)
               call mem_pseudo_dealloc(CalphaMPI1)
            ELSE
               call mem_dealloc(CalphaMPI1)
               call mem_dealloc(CalphaMPI2)
            ENDIF
         ENDIF
         Energy = Energy + Energytmp
      ENDDO
#else
      call lsquit('F12RIUTIL_MP2F12_C3 SlavesAwake=.TRUE. require MPI',-1)
#endif
   ELSE
      call F12RIUTIL_MP2F12_C3Serial(NBA,nocc,nvirt,Galpha,&
           & Galpha2,Energy,EpsOcc,EpsVirt,Kval,noccpair)
   ENDIF   
 end subroutine F12RIUTIL_MP2F12_C3

 !> \brief Perform F12 CCSD energy contraction C3 MPI spec
 !> \author Thomas Kjaergaard
 !> \date Marts 2017
 subroutine F12RIUTIL_MP2F12_C3MPI(NBA,nocc,nvirt,GalphaMPI,&
      & Galpha2MPI,NBA2,Galpha,Galpha2,E,EpsOcc,EpsVirt,Kval,noccpair)
   implicit none
   real(realk),intent(inout) :: E
   integer,intent(in) :: NBA,nocc,nvirt,NBA2
   real(realk),intent(in) :: GalphaMPI(NBA2*nvirt*nocc)
   real(realk),intent(in) :: Galpha2MPI(NBA2*nvirt*nocc)
   real(realk),intent(in) :: Galpha(NBA*nvirt*nocc)
   real(realk),intent(in) :: Galpha2(NBA*nvirt*nocc)
   real(realk),intent(in) :: EpsOcc(nocc),EpsVirt(nvirt)
   integer,intent(in)        :: noccpair
   integer,intent(in)        :: KVAL(3,noccpair)
   !local variables
   integer :: A,B,J,I,M,N,K,offsetI,offsetJ,ij,offsetI2,offsetJ2,K2
   real(realk) :: TMP,TMPIJ,eps
   real(realk),pointer :: Lij(:,:),Lji(:,:),Rij(:,:),Rji(:,:)
   TMP = 0.0E0_realk
   M = nvirt
   N = nvirt
   K = NBA
   K2 = NBA2
   call mem_TurnONThread_Memory()
   !$OMP PARALLEL DEFAULT(none) PRIVATE(A,B,J,I,IJ,TMPIJ,eps,Lij,&
   !$OMP Lji,offsetI,offsetJ,Rij,Rji,offsetI2,offsetJ2) SHARED(noccpair,&
   !$OMP kval,Galpha,Galpha2,GalphaMPI,Galpha2MPI,M,N,K,NBA,nvirt,EpsOcc,EpsVirt,&
   !$OMP NBA2,K2) REDUCTION(+:TMP)
   call init_threadmemvar()
   call mem_alloc(Lij,nvirt,nvirt)
   call mem_alloc(Lji,nvirt,nvirt)
   call mem_alloc(Rij,nvirt,nvirt)
   call mem_alloc(Rji,nvirt,nvirt)
   !$OMP DO 
   DO ij=1,noccpair
      I=KVAL(1,ij)
      J=KVAL(2,ij)
      offsetI2 = 1+(I-1)*NBA2*nvirt
      offsetJ2 = 1+(J-1)*NBA2*nvirt
      offsetI = 1+(I-1)*NBA*nvirt
      offsetJ = 1+(J-1)*NBA*nvirt
      call dgemm('T','N',M,N,K2,1.0E0_realk,GalphaMPI(offsetI2),K2,&
           & Galpha2MPI(offsetJ2),K2,0.0E0_realk,Lij,M)
      call dgemm('T','N',M,N,K2,1.0E0_realk,GalphaMPI(offsetJ2),K2,&
           & Galpha2MPI(offsetI2),K2,0.0E0_realk,Lji,M)
      call dgemm('T','N',M,N,K,1.0E0_realk,Galpha(offsetI),K,&
           & Galpha2(offsetJ),K,0.0E0_realk,Rij,M)
      call dgemm('T','N',M,N,K,1.0E0_realk,Galpha(offsetJ),K,&
           & Galpha2(offsetI),K,0.0E0_realk,Rji,M)
      TMPIJ = 0.0E0_realk
      DO B=1,nvirt
         DO A=1,nvirt
            eps = EpsOcc(I) + EpsOcc(J) - EpsVirt(A) - EpsVirt(B)
            TMPIJ=TMPIJ+(7.0E0_realk*(Lij(a,b)+Lji(b,a))*(Rij(a,b)+Rji(b,a))&
                 & + 1.0E0_realk*(Lij(a,b)+Lji(b,a))*(Rij(b,a)+Rji(a,b)))/eps
         ENDDO
      ENDDO
      TMP = TMP + KVAL(3,ij)*TMPIJ       
   ENDDO
   !$OMP END DO
   call mem_dealloc(Lij)
   call mem_dealloc(Lji)
   call mem_dealloc(Rij)
   call mem_dealloc(Rji)
   call collect_thread_memory()
   !$OMP END PARALLEL
   call mem_TurnOffThread_Memory()
   E = TMP/32.0E0_realk   
 end subroutine F12RIUTIL_MP2F12_C3MPI

 !> \brief Perform F12 CCSD energy contraction C3 serial
 !> \author Thomas Kjaergaard
 !> \date Marts 2017
 subroutine F12RIUTIL_MP2F12_C3Serial(NBA,nocc,nvirt,Galpha,&
      & Galpha2,E,EpsOcc,EpsVirt,Kval,noccpair)
   implicit none
   real(realk),intent(inout) :: E
   integer,intent(in) :: NBA,nocc,nvirt
   real(realk),intent(in) :: Galpha(NBA*nvirt*nocc),Galpha2(NBA*nvirt*nocc)
   real(realk),intent(in) :: EpsOcc(nocc),EpsVirt(nvirt)
   integer,intent(in)        :: noccpair
   integer,intent(in)        :: KVAL(3,noccpair)
   !local variables
   integer :: A,B,J,I,M,N,K,offsetI,offsetJ,ij
   real(realk) :: TMP,TMPIJ,eps
   real(realk),pointer :: Lij(:,:),Lji(:,:)
   TMP = 0.0E0_realk
   M = nvirt
   N = nvirt
   K = NBA
   call mem_TurnONThread_Memory()
   !$OMP PARALLEL DEFAULT(none) PRIVATE(A,B,J,I,IJ,TMPIJ,eps,Lij,&
   !$OMP Lji,offsetI,offsetJ) SHARED(noccpair,kval,Galpha,Galpha2,&
   !$OMP M,N,K,NBA,nvirt,EpsOcc,EpsVirt) REDUCTION(+:TMP)
   call init_threadmemvar()
   call mem_alloc(Lij,nvirt,nvirt)
   call mem_alloc(Lji,nvirt,nvirt)
   !$OMP DO 
   DO ij=1,noccpair
      I=KVAL(1,ij)
      J=KVAL(2,ij)
      offsetI = 1+(I-1)*NBA*nvirt
      offsetJ = 1+(J-1)*NBA*nvirt
      call dgemm('T','N',M,N,K,1.0E0_realk,Galpha(offsetI),K,&
           & Galpha2(offsetJ),K,0.0E0_realk,Lij,M)
      call dgemm('T','N',M,N,K,1.0E0_realk,Galpha(offsetJ),K,&
           & Galpha2(offsetI),K,0.0E0_realk,Lji,M)
      TMPIJ = 0.0E0_realk
      DO B=1,nvirt
         DO A=1,nvirt
            eps = EpsOcc(I) + EpsOcc(J) - EpsVirt(A) - EpsVirt(B)
            TMPIJ=TMPIJ+(7.0E0_realk*(Lij(a,b)+Lji(b,a))*(Lij(a,b)+Lji(b,a))&
                 & + 1.0E0_realk*(Lij(a,b)+Lji(b,a))*(Lij(b,a)+Lji(a,b)))/eps
         ENDDO
      ENDDO
      TMP = TMP + KVAL(3,ij)*TMPIJ       
   ENDDO
   !$OMP END DO
   call mem_dealloc(Lij)
   call mem_dealloc(Lji)
   call collect_thread_memory()
   !$OMP END PARALLEL
   call mem_TurnOffThread_Memory()
   E = TMP/32.0E0_realk   
 end subroutine F12RIUTIL_MP2F12_C3Serial

 !> \brief Build the R tilde coefficient of Eq. 89 of J Comput Chem 32: 2492–2513, 2011
 !> \author Thomas Kjaergaard
 !> \date Marts 2017
  subroutine BuildF12RtildeCoef(Umat,nAux,CalphaTmp,NBA,ndim2,CalphaD,wakeslaves,&
       & TensorTiling3C,numnodesstd,mynum,numnodes,nAuxMPI,use_bg_buf)
    implicit none
    integer,intent(in) :: nAux,NBA,ndim2,numnodesstd,mynum
    integer,intent(in) :: nAuxMPI(numnodesstd)
    real(realk),intent(in) :: Umat(nAux*nAux) 
    real(realk),intent(inout) :: CalphaTmp(NBA*ndim2) !MPI bcast 
    real(realk),intent(inout) :: CalphaD(NBA*ndim2) 
    logical,intent(in) :: wakeslaves,TensorTiling3C,use_bg_buf
    integer(kind=ls_mpik),intent(in) :: numnodes
#ifdef VAR_MPI
    !local variables 
    integer(kind=ls_mpik) :: node,nbuf1
    integer :: inode,NBA2,AuxMPIstartMPI,iAuxMPIextraMPI,AuxMPIstartMy,iAuxMPIextraMy,M,N,K
    integer(kind=8) :: nsize
    real(realk) :: factor
    real(realk),pointer :: UmatTmp(:,:),CalphaMPI(:)

    M = NBA          !rows of Output Matrix
    N = ndim2    !columns of Output Matrix
    !We need to do:
    !CalphaD(NBA,nocc,nocc) = -0.5*CalphaD(NBA,nocc,nocc) + Loop_NBA2 Umat(NBA,NBA2)*CalphaR(NBA2,nocc,nocc)
    !Where NBA is the Auxiliary assigned to this node, while NBA2 can be assigned to another node
    IF(wakeslaves)THEN
       IF(TensorTiling3C)THEN
          call lsquit('TensorTiling3C not implemented',-1)
       ELSE
          call BuildnAuxMPIUsedRIinfo(nAux,numnodesstd,mynum,&
               & AuxMPIstartMy,iAuxMPIextraMy)
       ENDIF
       DO inode = 1,numnodes
          nbuf1 = nAuxMPI(inode)
          NBA2  = nAuxMPI(inode)
          nsize = nbuf1*ndim2 !ndim2 = nocc*nocc
          IF(inode.EQ.1)THEN
             factor = -0.5E0_realk
          ELSE
             factor = 1.0E0_realk
          ENDIF
          IF(TensorTiling3C)THEN
             call lsquit('TensorTiling3C not implemented',-1)
          ELSE
             call BuildnAuxMPIUsedRIinfo(nAux,numnodesstd,inode-1,&
                  & AuxMPIstartMPI,iAuxMPIextraMPI)
          ENDIF
          IF(use_bg_buf)THEN
             call mem_pseudo_alloc(UmatTmp,NBA*i8,NBA2*i8)
          ELSE
             call mem_alloc(UmatTmp,NBA,NBA2)
          ENDIF
          Call BuilDUmatTmpRIF12(Umat,nAux,UmatTmp,NBA,NBA2,AuxMPIstartMy,iAuxMPIextraMy,&
               & AuxMPIstartMPI,iAuxMPIextraMPI)
          IF(mynum.EQ.inode-1)THEN
             !I Bcast My Own CalphaTmp
             node = mynum
             call ls_mpibcast(CalphaTmp,nsize,node,infpar%lg_comm)
             K = NBA          !summation dimension
             call dgemm('N','N',M,N,K,1.0E0_realk,UmatTmp,M,CalphaTmp,K,factor,CalphaD,M)
          ELSE
             node = inode-1
             !recieve
             IF(use_bg_buf)THEN
                call mem_pseudo_alloc(CalphaMPI,nsize)
             ELSE
                call mem_alloc(CalphaMPI,nsize)
             ENDIF
             call ls_mpibcast(CalphaMPI,nsize,node,infpar%lg_comm)
             K = NBA2          !summation dimension
             call dgemm('N','N',M,N,K,1.0E0_realk,UmatTmp,M,CalphaMPI,K,factor,CalphaD,M)
             IF(use_bg_buf)THEN
                call mem_pseudo_dealloc(CalphaMPI)
             ELSE
                call mem_dealloc(CalphaMPI)
             ENDIF
          ENDIF
          IF(use_bg_buf)THEN
             call mem_pseudo_dealloc(UmatTmp)
          ELSE
             call mem_dealloc(UmatTmp)
          ENDIF
       ENDDO
    ELSE
       M = NBA          !rows of Output Matrix
       K = NBA          !summation dimension
       N = ndim2        !columns of Output Matrix
       !CalphaD(NBA,nocc,nocc) = -0.5*Umat(NBA,NBA)*CalphaR(NBA,nocc,nocc)+CalphaD(NBA,nocc,nocc)
       call dgemm('N','N',M,N,K,1.0E0_realk,Umat,M,CalphaTmp,K,-0.5E0_realk,CalphaD,M)
    ENDIF
#endif
  end subroutine BuildF12RtildeCoef

end module f12ri_energycontraction_module
