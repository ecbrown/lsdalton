!> @file
!> Contains Purification of first-order density matrix subroutines 
!> Also called one electron reduced density matrix (1-RDM) purification 
!> \author T. Kjaergaard
!> \date March 2017

!!$  INFO: 
!!$  All the methods require that the eigenvalues of the starting guess
!!$  Density is in the range [0:1] so you cannot just purify any matrix with
!!$  these methods and the algorithm may diverge, or stall.
!!$  it is possible to find an estimated value of the largest and smallest
!!$  eigenvalues (Dmax and Dmin using a call to
!!$  DetermineGershgorinFminmax(Dmin,Dmax,Dbar,ndim) but test that
!!$  they are in the correct range, but that test have not been implemented  
module Densitypurificationmod

  use precision
  use Matrix_module  
  use matrix_operations
  use matrix_operations_aux
  use memory_handling
  use matrix_util
  use lstiming
  use lapackmod
  use lowdin_module
!  use TYPEDEFTYPE
!  use basis_typetype
  use purificationType
  public :: DensityPurification, oao_purify

  private
  real(realk) :: CONVTHR
  LOGICAL :: LOWDIN
contains

  !> \brief Purification of the density matrix D 
  !> \date 2016
  !> \author T. Kjaergaard and Ida-marie Høyvik
  !> 
  subroutine DensityPurification(D,S,h1,purify_failed,Nelectrons,purifyItem,lupri)
    implicit none
    !> Input: AO Fock matrix or AO H1 matrix 
    type(matrix), intent(in) :: h1
    !> Input: AO Density matrix
    type(matrix), intent(inout) :: D
    !> Input: AO Overlap matrix 
    type(matrix), intent(in) :: S
    !> True if density matrix could not be purified in 100 iterations
    logical, intent(inout) :: purify_failed
    !> number of electrons in system
    integer,intent(in) :: Nelectrons
    !> logical unit number
    integer,intent(in) :: lupri
    !local variables
    integer :: ndim,Istart,Ialgo
    type(matrix) :: TMP,TMP3,Smh,Sph,Dbar,h1oao
    real(realk) :: scalingfactor
    type(purificationInfo) :: purifyItem
    logical :: BuildFoao

    CONVTHR = purifyItem%CONVTHR
    LOWDIN = .TRUE.!.FALSE.
    ndim=S%nrow

    IF(purifyItem%OAO)THEN
       !Transform to the OAO basis 

       call mat_init(TMP,ndim,ndim) 
       call mat_init(H1OAO,ndim,ndim)

       call mat_init(Smh,ndim,ndim) !S^(minus half)  
       call mat_init(Sph,ndim,ndim) !S^(plus half)  
       call mat_init(Dbar,ndim,ndim) 

       call lowdin_diag(S%nrow,S%elms,Sph%elms,Smh%elms, lupri)
       !h1OAO = S^(-1/2) h1 S^(-1/2)
       !so that Tr(h1*D) = Tr(h1OAO*Dbar)
       !using Sph as tmp matrix to hold H1OAO
       BuildFoao = .TRUE.       
       IF(purifyitem%purifyStart .EQ. IdemPuInputDensity)THEN
          !F not used
          BuildFoao = .FALSE.
       ENDIF
       IF(BuildFoao)THEN
          IF(LOWDIN)THEN
             call Robust_Mcweeny_Build_Delta_from_J(h1,Smh,H1OAO,TMP)
          ELSE
             call lsquit('test done',-1)
             !       call Robust_Mcweeny_Chol_Sph(D,Chol,Dbar,TMP)
          ENDIF
       ENDIF
       IF(purifyitem%purifyStart .EQ. IdemPuInputDensity)THEN
          !The initial density is the input density so the
          !input density is transfomed to OAO 
          !Dbar  = S^(1/2) D S^(1/2)
          !Otherwise it is not needed as Dbar is overwritten.
          IF(LOWDIN)THEN
             call Robust_Mcweeny_Build_Delta_from_J(D,Sph,Dbar,TMP)
          ELSE
             call lsquit('test done',-1)
             !       call Robust_Mcweeny_Chol_Sph(D,Chol,Dbar,TMP)
          ENDIF
       ENDIF

       call mat_free(Sph)
       call mat_free(TMP)

       call Main_oao_purification_driver(Dbar,H1OAO,purify_failed,&
            & Nelectrons,purifyItem,lupri)

       !D = S^(-1/2) Dbar S^(-1/2)
       IF(LOWDIN)THEN
          !H1OAO used as scratch matrix 
          call Robust_Mcweeny_Build_Delta_from_J(Dbar,Smh,D,H1OAO)
       ELSE
          call lsquit('test done',-1)
          !       call Robust_Mcweeny_Chol_Sph(D,Chol,Dbar,TMP)
       ENDIF
       call mat_free(Smh)
       call mat_free(Dbar)
       call mat_free(H1OAO)
    ELSE
       call lsquit('DensityPurification: AO version not implemented yet. ',-1)
    ENDIF
  end subroutine DensityPurification

  subroutine Robust_Mcweeny_Build_Delta_from_J(J,Smh,Delta,scr)
    implicit none
    type(matrix),intent(in) :: J,Smh
    type(matrix),intent(inout) :: DELTA,scr
    !
    call mat_mul(J,Smh,'n','n',1E0_realk,0E0_realk,scr)
    call mat_mul(Smh,scr,'n','n',1E0_realk,0E0_realk,Delta)

  end subroutine Robust_Mcweeny_Build_Delta_from_J

  subroutine Main_oao_purification_driver(Dbar,H1OAO,purify_failed,Nelectrons,&
       & purifyItem,lupri)
    implicit none
    !> Input: OAO density matrix
    type(matrix), intent(inout) :: Dbar
    !> Input: one electron fock matrix 
    type(matrix), intent(in) :: h1OAO
    !> True if the algorithm failed to purify the density 
    logical, intent(inout) :: purify_failed
    !> number of electrons in system
    integer,intent(in) :: Nelectrons
    !> logical unit number of outputfile
    integer :: lupri
    !> OBJECT CONTAINING INFORMATION ABOUT PURIFICATION ALGORITHM
    type(purificationInfo) :: purifyItem
    logical :: Balas,ConStrained!,PreOpt
    purify_failed = .FALSE.
    call BuildInitialDensity(Dbar,H1OAO,Dbar%nrow,Nelectrons,purifyItem,lupri)

!    PreOpt = purifyItem%preopt
!    IF(purifyItem%purifystart.EQ.IdemPuInputDensity)THEN
!       !In this case the starting guess is not guaranteed
!       !to have eigenvalues in the range from 0 to 1. 
!       PreOpt = .TRUE.
!    ENDIF    
!    IF(PreOpt)THEN
!       call preopt_oao_purify(Dbar,lupri,purifyItem%printinfo)
!    ENDIF
    
    SELECT CASE(purifyItem%purifyalgo)
    CASE(IdemPuBasicMcWeeny)
       call McWeeny_oao_purify(Dbar,lupri,purifyItem%printinfo)
       call TestNelectrons(Dbar,Nelectrons,purify_failed,lupri)
    CASE(IdemPuTraceConserving)
       !The Trace Conserving PM purification method
       !print*,'Trace Conserving PM purification method'
       !Method require Trace Condition to be fullfilled before calculation
       call TestNelectrons(Dbar,Nelectrons,purify_failed,lupri)
       IF(purify_failed)THEN
          IF(purifyItem%printinfo)THEN
             WRITE(lupri,*)'Input Density to Trace Conserving PM method do not fullfill the Trace Condition'
          ENDIF
       ELSE
          call oao_trace_conserving_purify(Dbar,purify_failed,lupri,purifyItem%printinfo)
          call TestNelectrons(Dbar,Nelectrons,purify_failed,lupri)
       ENDIF
    CASE(IdemPuTraceResetting)
       call oao_trace_resetting_purify(Dbar,Nelectrons,purify_failed,lupri,purifyItem%printinfo)
    CASE(IdemPuGenMcWeeny)
       call GenCanonPurificationConstrained(Dbar,purify_failed,Nelectrons,lupri,purifyItem%printinfo)
    CASE DEFAULT
       call lsquit('unknown case in Main_oao_purification_driver',-1)
    END SELECT

  end subroutine Main_oao_purification_driver

  subroutine TestNelectrons(Dbar,Nelectrons,purify_failed,lupri)
    implicit none
    !> Input: OAO density matrix
    type(matrix), intent(inout) :: Dbar
    !> True if the algorithm failed to purify the density 
    logical, intent(inout) :: purify_failed
    !> number of electrons in system
    integer,intent(in) :: Nelectrons,lupri

    IF(ABS(Nelectrons-2.0E0_realk*mat_Tr(Dbar)).GT.CONVTHR)THEN
       !Converged to a wrong number of electrons
       WRITE(lupri,'(4X,A,I6)')'Converged to a wrong number of electrons Nelectrons=',Nelectrons
       WRITE(lupri,'(4X,A,F22.11)')'Tr(D^oao) = ',2.0E0_realk*mat_Tr(Dbar)
       purify_failed = .TRUE.
    ENDIF
  end subroutine TestNelectrons

  subroutine BuildInitialDensity(Dnew,H,ndim,Nelectrons,purifyItem,lupri)
    implicit none
    type(purificationInfo) :: purifyItem
    type(matrix) :: Dnew,H
    integer :: ndim,Nelectrons,lupri,ii,trackH(ndim)
    real(realk) :: mu,beta,alpha,scalingfactor,alpha1,alpha2,diagH1(ndim)
    real(realk) :: Fmin,Fmax,Test,deltaMu,alphaprime,mu1,mu2,TrF

    !For weak idempotency the eigenvalues must be between 0 and 1.
    !(not fullfilled by input Atoms in Molecule Density)

    SELECT CASE(purifyItem%purifystart)
    CASE(IdemPuInputDensity)
       IF(purifyItem%printinfo)THEN
          Write(lupri,'(4X,A)')'Use the input Density as initial guess for purification'
       ENDIF
    CASE(IdemPuPMmethodstart)
       IF(purifyItem%printinfo)THEN
          Write(lupri,'(4X,A)')'Build Initial Density From Fock/H1 matrix alpha*(mu*I - F) + beta*I'
       ENDIF
       !This method exploit that
       !the  reduced  Hamiltonian(Fock matrix) and the idempotent  1-RDM  share
       !the same eigenfunctions.  1-RDM = one-particle reduced density matrix      

       !It produces a Density that fullfill the Trace Condition and
       !eigenvalues is between 0 and 1.
       !In the Palser-Manolopoulos (PM) method also called
       !Trace Conserving Method this initial guess is used
       call DetermineGershgorinFminmax(Fmin,Fmax,H,ndim)

       call mat_identity(Dnew)
       !Eq. 9c of JCP 118, 8611 (2003) 
       mu = mat_Tr(H)/(ndim*1.0E0_realk)
       !Eq. 9b of JCP 118, 8611 (2003)  NOTE THERE IS A FACTOR 1/2 DIFFERENT 
       beta = ((Nelectrons/2.0E0_realk)*1.0E0_realk)/ndim
       !Eq. 9a of JCP 118, 8611 (2003) 
       alpha = 1.0E0_realk/Ndim*MIN( (Nelectrons/2.0E0_realk)*1.0E0_realk/(Fmax-mu), &
            & (Ndim-(Nelectrons/2.0E0_realk))*1.0E0_realk/(mu-Fmin))
       !Palser-Manolopoulos (PM) method (Eq. 7 of JCP 118, 8611 (2003) )
       !Build X = alpha*(mu*I - F) + beta*I 
!       Write(lupri,*)'PM: Build Initial Density From Fock matric alpha*(mu*I - F) + beta*I '
!       Write(lupri,*)'Fmin = ', Fmin
!       Write(lupri,*)'Fmax = ', Fmax
!       Write(lupri,*)'alpha = ', alpha
!       Write(lupri,*)'beta  = ', beta
!       Write(lupri,*)'mu    = ', mu,'    mat_tr(H)',mat_tr(H),'ndim',ndim
       call mat_scal(alpha*mu+beta,Dnew)      
       call mat_daxpy(-alpha, H, Dnew)
!       Write(lupri,*)'Tr(D0) = ', 2.0E0_realk*Mat_TR(Dnew)
    CASE(IdemPuGershgorin)
       IF(purifyItem%printinfo)THEN
          Write(lupri,'(4X,A)')'Build Initial Density From Fock/H1 matrix (Fmax*I - F)/(Fmax-Fmin)'
       ENDIF
       !This Initial Guess is used for the 
       !Trace Resetting purification method
       !JCP 118, 8611 (2003)       
       call DetermineGershgorinFminmax(Fmin,Fmax,H,ndim)
       call mat_identity(Dnew)
       !Build X = (Fmax*I - F)/(Fmax-Fmin)
       !Eq. 15 (the algorithm)
 !      Write(lupri,*)'Build Initial Density From Fock matric  (Fmax*I - F)/(Fmax-Fmin)'
 !      Write(lupri,*)'Fmax = ', Fmax
 !      Write(lupri,*)'Fmin = ', Fmin
       call mat_scal(Fmax/(Fmax-Fmin),Dnew)      
       call mat_daxpy(-1.0E0_realk/(Fmax-Fmin),H,Dnew)
 !      Write(lupri,*)'Tr(D0) = ', 2.0E0_realk*Mat_TR(Dnew)

       !The eigenvalues of this procedure should lie in the interval
       !between 0 and 1.
       !Warning: The Trace condition is not necesarry fullfilled.  
    CASE DEFAULT      
       call lsquit('unknown Case in BuildInitialDensity ',-1)
    END SELECT

!    WRITE(lupri,*)'Initial Density Diag 2*Tr(D0)=',2.0E0_realk*Mat_TR(Dnew)
!    call diag_Matrix(Dnew,H%nrow,lupri)

  end subroutine BuildInitialDensity

  subroutine DetermineGershgorinFminmax(GershgorinFmin,GershgorinFmax,H,ndim)
    implicit none
    real(realk) :: GershgorinFmin,GershgorinFmax
    integer :: ndim
    type(matrix) :: H
    !
    real(realk),pointer :: FOAOfull(:,:)
    integer :: I,J
    real(realk) :: Fii,Fijsum
    !Eq. 11 and 12 of PHYSICAL REVIEW B VOLUME 58, NUMBER 19 Page 12704
    call mem_alloc(FOAOfull,ndim,ndim)
    call mat_to_full(H, 1.0E0_realk, FOAOfull)
    GershgorinFmin = Huge(1.0E0_realk)
    GershgorinFmax = -Huge(1.0E0_realk)
    DO I=1,ndim
       Fii = FOAOfull(i,i)
       Fijsum = 0.0E0_realk
       DO J=1,I-1
          Fijsum = Fijsum + ABS(FOAOfull(j,i))
       ENDDO
       DO J=I+1,ndim
          Fijsum = Fijsum + ABS(FOAOfull(j,i))
       ENDDO
       IF(Fii-Fijsum.LT.GershgorinFmin)GershgorinFmin=Fii-Fijsum
       IF(Fii+Fijsum.GT.GershgorinFmax)GershgorinFmax=Fii+Fijsum
    ENDDO
    call mem_dealloc(FOAOfull)
  end subroutine DetermineGershgorinFminmax

  !> \brief preoptimize/pre-purify the density matrix D 
  !> \date 2017
  !> \author T. Kjaergaard
  !> 
!!$  subroutine preopt_oao_purify(Dbar,lupri,printinfo)
!!$    implicit none
!!$    !> Input: OAO density matrix
!!$    type(matrix), intent(inout) :: Dbar
!!$    !> logical unit number of outputfile
!!$    integer :: lupri
!!$    logical :: printinfo
!!$    !local variables
!!$    type(Matrix) :: G,TMP2
!!$    integer :: ndim,i
!!$    logical :: PerformPurify
!!$    real(realk) :: FunctionValue,TS,TE,Dmin,Dmax
!!$    call LSTIMER('START ',TS,TE,LUPRI)
!!$    ndim = Dbar%nrow
!!$    IF(printinfo)THEN
!!$       WRITE(lupri,'(4X,A)')'Pre-Optimizing Purification Algorithm'
!!$       call DetermineGershgorinFminmax(Dmin,Dmax,Dbar,ndim)
!!$       WRITE(lupri,'(4X,A,F16.8)')'Initial Dmin = ',Dmin
!!$       WRITE(lupri,'(4X,A,F16.8)')'Initial Dmax = ',Dmax
!!$       call diag_Matrix(Dbar,ndim,lupri)
!!$    ENDIF
!!$
!!$    call mat_init(G,ndim,ndim) 
!!$    call mat_init(TMP2,ndim,ndim) 
!!$    IF(printinfo)THEN
!!$       WRITE(lupri,'(4X,A12,A16,A25,A4)')   '        McW:','     2*Trace(DS)',&
!!$            & '   Tr((DSDS-DS)(DSDS-DS))',' Sym'
!!$    ENDIF
!!$    PreOptMcW: do i=1,100
!!$       !output new D
!!$       call Basic_Mcweeny_OAO_Gradient(Dbar,G,TMP2)
!!$       call mat_scal_dia(0.0E0_realk,G)
!!$       call mat_daxpy(1.0E0_realk,G,Dbar)
!!$
!!$       if(sqrt(mat_sqnorm2(G)) .LT. 1E-3_realk) then
!!$          IF(printinfo)THEN
!!$             WRITE(LUPRI,'(4X,A)')'Pre-Purification Converged'
!!$             WRITE(LUPRI,'(A)')' '
!!$          ENDIF
!!$          exit PreOptMcW
!!$       ENDIF
!!$       !G used as scratch matrix 
!!$       FunctionValue = Robust_Mcweeny_FuncEvalDbar(Dbar,G,TMP2) 
!!$       IF(printinfo)THEN
!!$          WRITE(LUPRI,'(4X,A12,F16.11,F25.11,I4)')' preopt McW:',2.0E0_realk*mat_Tr(Dbar),&
!!$               & FunctionValue,mat_get_isym(Dbar)
!!$       ENDIF
!!$    enddo PreOptMcW
!!$    call mat_free(G) 
!!$    call mat_free(TMP2) 
!!$    IF(printinfo)THEN
!!$       call DetermineGershgorinFminmax(Dmin,Dmax,Dbar,ndim)
!!$       WRITE(lupri,'(4X,A,F16.8)')'Initial Dmin = ',Dmin
!!$       WRITE(lupri,'(4X,A,F16.8)')'Initial Dmax = ',Dmax
!!$       call diag_Matrix(Dbar,ndim,lupri)
!!$    ENDIF
!!$    call LSTIMER('PREOPT OAO Mcweeny ',TS,TE,LUPRI)
!!$  end subroutine preopt_oao_purify

  !> \brief Basic McWeeny Purification of the density matrix D 
  !> \date 2015
  !> \author T. Kjaergaard
  !> 
  subroutine Mcweeny_oao_purify(Dbar,lupri,printinfo)
    implicit none
    !> Input: OAO density matrix
    type(matrix), intent(inout) :: Dbar
    !> logical unit number of outputfile
    integer :: lupri
    logical :: printinfo
    !local variables
    type(Matrix) :: TMP,TMP2
    integer :: ndim,i
    logical :: PerformPurify
    real(realk) :: FunctionValue,TS,TE
    call LSTIMER('START ',TS,TE,LUPRI)
    IF(printinfo)THEN
       WRITE(lupri,'(4X,A)')'Basic McWeeny Purification Algorithm'
    ENDIF
    ndim = Dbar%nrow

    call mat_init(TMP,ndim,ndim) 
    call mat_init(TMP2,ndim,ndim) 
    IF(printinfo)THEN
       WRITE(lupri,'(4X,A12,A16,A25,A4)')   '        McW:','     2*Trace(DS)',&
            & '   Tr((DSDS-DS)(DSDS-DS))',' Sym'
    ENDIF
    BasicMcW: do i=1,100
       !output new D
       call Mcweeny_purification_OAO_step2(Dbar,TMP,TMP2)
       FunctionValue = Robust_Mcweeny_FuncEvalDbar(Dbar,TMP,TMP2) 
       IF(printinfo)THEN
          WRITE(LUPRI,'(4X,A12,F16.11,F25.11,I4)')' basic  McW:',2.0E0_realk*mat_Tr(Dbar),&
               & FunctionValue,mat_get_isym(Dbar)
       ENDIF
       IF(FunctionValue.GT.1.0E+6_realk)THEN
          !Divergence
          IF(printinfo)WRITE(LUPRI,'(4X,A)')'Divergence of basic McWeeny steps'
          exit BasicMcW
       ELSEIF(FunctionValue.LT.CONVTHR)THEN
          IF(ABS(NINT(mat_Tr(Dbar))*1.0E0_realk-mat_Tr(Dbar)).GT.CONVTHR)CYCLE
          IF(printinfo)THEN
             WRITE(LUPRI,'(4X,A)')'Purification Converged'
             WRITE(LUPRI,'(A)')' '
          ENDIF
          exit BasicMcW
       ENDIF
    enddo BasicMcW
    call mat_free(TMP) 
    call mat_free(TMP2) 
    call LSTIMER('Basic OAO Mcweeny ',TS,TE,LUPRI)
  end subroutine Mcweeny_oao_purify
  
  subroutine Mcweeny_purification_OAO_step2(D,scr1,scr2)
    implicit none
    type(matrix),intent(inout) :: D
    !scratch matrices 
    type(matrix),intent(inout) :: scr1,scr2
    ! d_(n+1) = 3d_n*d_n - 2 d_n*d_n*d_n
    call mat_mul(D,D,'n','n',1E0_realk,0E0_realk,scr1)
    call mat_mul(D,scr1,'n','n',1E0_realk,0E0_realk,scr2)
    call mat_add(3E0_realk,scr1,-2E0_realk,scr2,D)
  end subroutine Mcweeny_purification_OAO_step2

  subroutine Basic_Mcweeny_OAO_Gradient(D,G,TMP2)
    implicit none
    type(matrix),intent(in) :: D
    type(matrix),intent(inout) :: G 
    type(matrix),intent(inout) :: TMP2
    !Build Gradient  G = 4*D**3 - 6*D**2 + 2*D
    call mat_mul(D,D,'n','n',1E0_realk,0E0_realk,TMP2)    !TMP2= DD
    call mat_mul(TMP2,D,'n','n',-2.0E0_realk,0E0_realk,G)  !G = 4*DDD
    call mat_daxpy(3.0E0_realk,TMP2,G)                   !G =+ -6*DD
    call mat_daxpy(-1.0E0_realk,D,G)                       !G =+  2*D
  end subroutine Basic_Mcweeny_OAO_Gradient

  !no test on Nelectrons, use at own risk
  subroutine oao_purify(D,Dpur)
    implicit none
    !> Density matrix to be purified (in OAO basis)
    type(Matrix), intent(in) :: D
    !> Purified density matrix (in OAO basis) (output)
    type(matrix),intent(inout) :: Dpur 
    type(Matrix) :: DD,DDD,scr1
    integer :: i,ndim

    call mat_assign(Dpur,D)
    ndim = D%nrow
    call mat_init(DD,ndim,ndim)
    call mat_init(DDD,ndim,ndim)
    call mat_init(scr1,ndim,ndim)
    ! 
    !  this subroutine purifies the density
    !  d_(n+1) = 3d_n*d_n - 2 d_n*d_n*d_n i spin-orbitalbase
    ! 
    call mat_assign(Dpur,D)
    do i = 1, 100
       call mat_mul(Dpur,Dpur,'n','n',1E0_realk,0E0_realk,DD)
       call mat_mul(DD,Dpur,'n','n',1E0_realk,0E0_realk,DDD)
       !if (debug_dd_purify) then
       !  !test for convergence
       call mat_add(1E0_realk,DD,-1E0_realk,Dpur,scr1)
       !WRITE(lupri,*) 'Error in purification of it. ',i,' = ',sqrt(mat_sqnorm2(scr1)),' MAT_TR(D)',MAT_TR(Dpur)
       !endif
       call mat_add(3E0_realk,DD,-2E0_realk,DDD,scr1)
       ! 
       !  check for convergence
       !                                 scr1 is the new density 
       call mat_add(1E0_realk,scr1,-1E0_realk,Dpur,DDD) !DDD = error matrix
       call mat_assign(Dpur,scr1)
       if (sqrt(mat_sqnorm2(DDD)) < 1E-10_realk) then
          !if (info_dens) then
          !   WRITE(LUPRI,*) 'Purification converged in ',i,' iterations'
          !endif
          exit
       endif

       if (i == 100) then
          WRITE(*,*) 'Density matrix not purified in 100 iterations (oao_purify)'         
          call mat_assign(Dpur,D)
          exit
          !         call lsquit(' Density matrix not purified (oao_purify)',-1)
       end if
    enddo
    call mat_free(DD)
    call mat_free(DDD)
    call mat_free(scr1)

  end subroutine oao_purify
  
  !> \brief Purify the density matrix D by Mcweeny purification in OAO basis.
  !> \date 2007
  !> \author S. Host
  !> 
  !> This subroutine purifies the density: \n
  !> d_(n+1) = 3d_n*d_n - 2 d_n*d_n*d_n (in orthonormal AO basis)
  !> conserves the trace This also the
  !> Palser-Manolopoulos (PM) method Phys. Rev. B 58, 12704 (1998)
  !> Since this suborutine conserves the trace condition it must be fullfilled
  !> before it starts
  subroutine oao_trace_conserving_purify(Dpur,purify_failed,lupri,printinfo)
    implicit none
    !> Purified density matrix (in OAO basis) (output)
    type(matrix),intent(inout) :: Dpur
    !> Print Info ? 
    logical, intent(in) :: printinfo
    !> 
    logical, intent(inout) :: purify_failed
    type(Matrix) :: DD,DDD,scr1,scr2,Dold
    real(realk) :: Cn,factorD2,factorD3,factorD1,FunctionValue,TS,TE
    integer :: i,ndim,lupri
    call LSTIMER('START',TS,TE,lupri)
    IF(printinfo)WRITE(lupri,'(4X,A)')'Trace Conserving Purification Algorithm Phys. Rev. B. 58, 12704 (1998)'
    ndim = Dpur%nrow
    call mat_init(Dold,ndim,ndim)
    purify_failed = .FALSE.
    call mat_init(DD,ndim,ndim)
    call mat_init(DDD,ndim,ndim)
    call mat_init(scr1,ndim,ndim)
    call mat_init(scr2,ndim,ndim)
    ! 
    !  this subroutine purifies the density
    !  d_(n+1) = 3d_n*d_n - 2 d_n*d_n*d_n i spin-orbitalbase
    ! 
    call mat_assign(Dold,Dpur)
    IF(printinfo)THEN
       WRITE(lupri,'(4X,A12,A16,A25,A4)')   '        McW:','     2*Trace(DS)',&
            & '   Tr((DSDS-DS)(DSDS-DS))',' Sym'
       FunctionValue = Robust_Mcweeny_FuncEvalDbar(Dpur,scr1,scr2) 
       WRITE(LUPRI,'(4X,A12,F16.11,F25.11,I4)')'initial McW:',2.0E0_realk*mat_Tr(Dpur),&
               & FunctionValue,mat_get_isym(Dpur)
          
    ENDIF
    do i = 1, 100

       IF(printinfo)THEN
          FunctionValue = Robust_Mcweeny_FuncEvalDbar(Dpur,scr1,scr2) 
          WRITE(LUPRI,'(4X,A12,F16.11,F25.11,I4)')' cons   McW:',2.0E0_realk*mat_Tr(Dpur),&
               & FunctionValue,mat_get_isym(Dpur)
          
          IF(ABS(FunctionValue).GT.1.0E+6_realk)THEN
             !Divergence
             WRITE(LUPRI,'(4X,A)')'Divergence of conserving algorithm'
             exit
          ENDIF
       ENDIF

       call mat_mul(Dpur,Dpur,'n','n',1E0_realk,0E0_realk,DD)
       call mat_mul(DD,Dpur,'n','n',1E0_realk,0E0_realk,DDD)

       call mat_add(1E0_realk,DD,-1E0_realk,Dpur,scr1)
       !WRITE(6,*) 'Error in purification of it. ',i,' = ',sqrt(mat_sqnorm2(scr1)),'mat_tr(Dpur)',mat_tr(Dpur),'E=',mat_dotproduct(F,Dpur)

       !Eq. 11 of JCP 118, 8611 (2003) 
       call mat_add(1.0E0_realk,DD,-1.0E0_realk,DDD,scr1)
       call mat_add(1.0E0_realk,Dpur,-1.0E0_realk,DD,scr2)
       Cn = mat_tr(scr1)/mat_tr(scr2)

       !Eq. 10 of JCP 118, 8611 (2003) 
       IF(Cn.GE.0.5E0_realk)THEN
          factorD2 = (1.0E0_realk + Cn)/Cn
          factorD3 = -1.0E0_realk/Cn
          call mat_add(factorD2,DD,factorD3,DDD,scr1)
       ELSE
          factorD1 = (1.0E0_realk - 2.0E0_realk*Cn)/(1.0E0_realk-Cn)
          factorD2 = (1.0E0_realk + Cn)/(1.0E0_realk-Cn)
          factorD3 = -1.0E0_realk/(1.0E0_realk-Cn)
          call mat_add(factorD2,DD,factorD3,DDD,scr2)
          call mat_add(factorD1,Dpur,1.0E0_realk,scr2,scr1)
       ENDIF
       ! 
       !  check for convergence
       !  scr1 is the new density 
       call mat_add(1E0_realk,scr1,-1E0_realk,Dpur,DDD) !DDD = error matrix
       call mat_assign(Dpur,scr1)      
       if (sqrt(mat_sqnorm2(DDD)) < 1E-10_realk) then
          IF(printinfo)THEN
             WRITE(LUPRI,'(4X,A,ES16.8)') 'Change in purification = ',sqrt(mat_sqnorm2(DDD))
             WRITE(LUPRI,'(4X,A,I3,A)') 'Purification converged in ',i,' iterations'
          ENDIF
          exit
       endif

       if (i == 100) then
          WRITE(*,*) 'Density matrix not purified in 100 iterations (oao_purify)'
          call mat_assign(Dpur,Dold)
          !         call lsquit(' Density matrix not purified (oao_purify)',-1)
          purify_failed=.TRUE.
       end if
    enddo
    call mat_free(Dold)
    call mat_free(DD)
    call mat_free(DDD)
    call mat_free(scr1)
    call mat_free(scr2)

    call LSTIMER('TRACE_CONS',TS,TE,lupri)
  end subroutine oao_trace_conserving_purify

  !> \brief Purify the density matrix D by Mcweeny purification in OAO basis.
  !> \date 2007
  !> \author T. Kjaergaard
  !> 
  !> This subroutine purifies the density: \n
  !> d_(n+1) = 3d_n*d_n - 2 d_n*d_n*d_n (in orthonormal AO basis)
  !>
  subroutine oao_trace_resetting_purify(Dpur,Nelectrons,purify_failed,lupri,printinfo)
    implicit none
    !> number of electrons in system
    integer,intent(in) :: Nelectrons
    !> Density matrix to be purified (in OAO basis)
    type(Matrix), intent(inout) :: Dpur
    !> Print Info ? 
    logical, intent(in) :: printinfo
    !> 
    logical, intent(inout) :: purify_failed
    type(Matrix) :: DD,scr1,scr2,Fmat,G
    real(realk) :: Cn,factorD2,factorD3,factorD1,Ne,gamma,gammaMin,gammaMax
    real(realk) :: FunctionValue,TS,TE
    integer :: i,ndim,lupri,gammaval
    call LSTIMER('START',TS,TE,lupri)
    IF(printinfo)THEN
       WRITE(lupri,'(4X,A)')'Trace Resetting Purification Algorithm JCP 118, 8611 (2003)'
    ENDIF
    ndim = Dpur%nrow
    purify_failed = .FALSE.
    call mat_init(DD,ndim,ndim)
    call mat_init(scr1,ndim,ndim)
    call mat_init(scr2,ndim,ndim)
    call mat_init(Fmat,ndim,ndim)
    call mat_init(G,ndim,ndim)
    ! 
    !  this subroutine purifies the density
    !  d_(n+1) = 3d_n*d_n - 2 d_n*d_n*d_n i spin-orbitalbase
    !
    Ne = Nelectrons/2.0E0_realk
    !The TRS4 algorithm is used where gamma = [0:6]
    gammaMin = 0
    gammaMax = 6
    IF(printinfo)THEN
       WRITE(lupri,'(4X,A12,A16,A25,A4)')   '        McW:','     2*Trace(DS)',&
            & '   Tr((DSDS-DS)(DSDS-DS))',' Sym'
       FunctionValue = Robust_Mcweeny_FuncEvalDbar(Dpur,scr1,scr2) 
       WRITE(LUPRI,'(4X,A12,F16.11,F25.11,I4)')'initial McW:',2.0E0_realk*mat_Tr(Dpur),&
               & FunctionValue,mat_get_isym(Dpur)
    ENDIF
    do i = 1, 100

       IF(printinfo)THEN
          FunctionValue = Robust_Mcweeny_FuncEvalDbar(Dpur,scr1,scr2)
          IF(i.EQ.1)THEN
             WRITE(LUPRI,'(4X,A12,F16.11,F25.11,I4)')' TRS4   McW:',2.0E0_realk*mat_Tr(Dpur),&
                  & FunctionValue,mat_get_isym(Dpur)
          ELSE
             IF(GammaVal.EQ.1)THEN
                WRITE(LUPRI,'(4X,A12,F16.11,F25.11,I4,A)')' TRS4   McW:',2.0E0_realk*mat_Tr(Dpur),&
                     & FunctionValue,mat_get_isym(Dpur),' gamma > gammaMax'
             ELSEIF(GammaVal.EQ.2)THEN
                WRITE(LUPRI,'(4X,A12,F16.11,F25.11,I4,A)')' TRS4   McW:',2.0E0_realk*mat_Tr(Dpur),&
                     & FunctionValue,mat_get_isym(Dpur),' gamma < gammaMin'
             ELSEIF(GammaVal.EQ.3)THEN
                WRITE(LUPRI,'(4X,A12,F16.11,F25.11,I4,A)')' TRS4   McW:',2.0E0_realk*mat_Tr(Dpur),&
                     & FunctionValue,mat_get_isym(Dpur),' gammaMin < gamma < gammaMax'
             ENDIF
          ENDIF
          IF(ABS(FunctionValue).GT.1.0E+6_realk)THEN
             !Divergence
             WRITE(LUPRI,'(4X,A)')'Divergence of resetting algorithm (TRS4)'
             exit
          ENDIF
       ENDIF
       call mat_mul(Dpur,Dpur,'n','n',1E0_realk,0E0_realk,DD)
       call mat_add(1E0_realk,DD,-1E0_realk,Dpur,scr1)
!       WRITE(6,*) 'Error in purification of it. ',i,' = ',&
!            & sqrt(mat_sqnorm2(scr1)),'mat_tr(Dpur)',mat_tr(Dpur)
       call build_purification_polynomial_F(Dpur,DD,Fmat,scr1)
       call build_reoccupation_polynomial_G(Dpur,DD,G,scr1,scr2)
       gamma = (Ne-mat_tr(Fmat))/mat_tr(G)
!       print*, 'gamma',gamma,'mat_tr(Fmat)',mat_tr(Fmat),'mat_tr(G)',mat_tr(G)
       IF(gamma.GT.gammaMax)THEN
          GammaVal = 1
          call mat_add(2.0E0_realk,Dpur,-1.0E0_realk,DD,scr1)
       ELSEIF(gamma.LT.gammaMin)THEN
          GammaVal = 2
          call mat_assign(scr1,DD)
       ELSE
          GammaVal = 3
          call mat_add(1.0E0_realk,Fmat,gamma,G,scr1)
       ENDIF
       ! 
       !  check for convergence
       !  scr1 is the new density 
       call mat_add(1E0_realk,scr1,-1E0_realk,Dpur,DD) !DD = error matrix
       call mat_assign(Dpur,scr1)      
       if (sqrt(mat_sqnorm2(DD)) < 1E-10_realk) then
          IF(printinfo)THEN
             WRITE(LUPRI,'(4X,A,ES16.8)') 'Change in purification = ',sqrt(mat_sqnorm2(DD))
             WRITE(LUPRI,'(4X,A,I3,A)') 'Purification converged in ',i,' iterations'
          ENDIF
          exit
       endif

       if (i == 100) then
          WRITE(*,*) 'Density matrix not purified in 100 iterations (TRS4)'
          purify_failed = .TRUE.
          !         call lsquit(' Density matrix not purified (oao_purify)',-1)
       end if
    enddo
    call mat_free(DD)
    call mat_free(scr1)
    call mat_free(scr2)
    call mat_free(Fmat)
    call mat_free(G)

    call LSTIMER('TRACE_RESET',TS,TE,lupri)
  end subroutine oao_trace_resetting_purify

  subroutine build_purification_polynomial_F(D,DD,F,scr1)
    implicit none
    type(matrix),intent(in) :: D,DD
    type(matrix),intent(inout) :: F,scr1

    !scr1 = 4X - 3X*X
    call mat_add(4E0_realk,D,-3E0_realk,DD,scr1)
    !F = X*X*scr
    call mat_mul(DD,scr1,'n','n',1E0_realk,0E0_realk,F)

  end subroutine build_purification_polynomial_F

  subroutine build_reoccupation_polynomial_G(D,DD,G,scr1,scr2)
    implicit none
    type(matrix),intent(in) :: D,DD
    type(matrix),intent(inout) :: G,scr1,scr2

    call mat_identity(scr1)
    !scr2 = (1-X)
    call mat_add(1E0_realk,scr1,-1E0_realk,D,scr2)
    !scr1 = (1-X)*(1-X)
    call mat_mul(scr2,scr2,'n','n',1E0_realk,0E0_realk,scr1)
    !G = X*X*scr1
    call mat_mul(DD,scr1,'n','n',1E0_realk,0E0_realk,G)

  end subroutine build_reoccupation_polynomial_G

  !> \brief Generalized Canonical Purification of the density matrix D Constrained to Nelectrons
  !> \date 2017
  !> \author T. Kjaergaard
  subroutine GenCanonPurificationConstrained(Dbar,Robustfailed,Nelectrons,lupri,printinfo)
    implicit none
    !> Input: OAO density matrix
    type(matrix), intent(inout) :: Dbar
    !> True if density matrix could not be purified in 100 iterations
    logical, intent(inout) :: Robustfailed
    !> number of electrons in system
    integer,intent(in) :: Nelectrons
    !> logical unit number of outputfile
    integer :: lupri
    !> Print Info ? 
    logical, intent(in) :: printinfo    
    !local variables
    type(Matrix) :: TMP2,TMP3,G
    real(realk) :: FunctionValue,gradnorm,gamma,TS,TE
    integer :: ndim,it,MaxMacroIt
    call LSTIMER('START ',TS,TE,LUPRI)
    IF(printinfo)THEN
       WRITE(lupri,'(4X,A)')'Generalized Canonical Purification of the density matrix D Constrained to Nelectrons'
       WRITE(lupri,'(4X,A)')'JCP 144, 091102 (2016)'
    ENDIF
    Robustfailed = .false.
    ndim = Dbar%nrow
    
    call mat_init(TMP2,Dbar%nrow,Dbar%ncol)
    call mat_init(TMP3,Dbar%nrow,Dbar%ncol)
    call mat_init(G,Dbar%nrow,Dbar%ncol)
    IF(printinfo)THEN
       FunctionValue = Robust_Mcweeny_FuncEvalDbar(Dbar,TMP2,TMP3) 
       WRITE(lupri,'(4X,A12,A16,A25,A4)')   '        McW:','     2*Trace(DS)',&
            & '   Tr((DSDS-DS)(DSDS-DS))',' Sym'
       WRITE(LUPRI,'(4X,A12,F16.11,F25.11,I4)')'initial McW:',2.0E0_realk*mat_Tr(Dbar),&
               & FunctionValue,mat_get_isym(Dbar)
    ENDIF
    !macro iterations
    MaxMacroIt = 100
    !MaxMacroIt = 30
    GenCanMcWD: DO It=1,MaxMacroIt
       call Basic_Mcweeny_OAO_Gradient(Dbar,G,TMP2)
       !Add the additon Lagranian term from the constraint. JCP 144, 091102
       call mat_mul(Dbar,Dbar,'n','n',1E0_realk,0E0_realk,TMP2)       
       call mat_add(1E0_realk,Dbar,-1E0_realk,TMP2,TMP3)
       gamma = mat_tr(G)/(6.0E0_realk*(mat_tr(TMP3)))
       call mat_daxpy(-6.0E0_realk*gamma,TMP3,G)
       call mat_daxpy(0.5E0_realk,G,Dbar)

       FunctionValue = Robust_Mcweeny_FuncEvalDbar(Dbar,TMP3,TMP2) 
       IF(printinfo)THEN
          WRITE(LUPRI,'(4X,A12,F16.11,F25.11,I4)')' kappa  McW:',2.0E0_realk*mat_Tr(Dbar),&
               & FunctionValue,mat_get_isym(Dbar)
       ENDIF
       IF(FunctionValue.GT.1.0E+6_realk)THEN
          !Divergence
          IF(printinfo)WRITE(LUPRI,'(4X,A)')'Divergence'
          Robustfailed = .TRUE.
          exit GenCanMcWD 
       ELSEIF(ABS(FunctionValue).LT.CONVTHR)THEN
          call Basic_Mcweeny_OAO_Gradient(Dbar,TMP2,TMP3)
          gradnorm = ABS(mat_sqnorm2(TMP2))
          IF(printinfo)THEN
             WRITE(LUPRI,'(4X,A,F22.11)')'Gradient norm=',gradnorm
             WRITE(*,'(4X,A,F22.11)')'Gradient norm=',gradnorm
          ENDIF
          IF(gradnorm.LT.CONVTHR)THEN
             IF(printinfo)THEN
                WRITE(LUPRI,'(4X,A,I3,A)') 'Purification converged in ',it,' iterations'
             ENDIF
             exit GenCanMcWD            
          ENDIF
       ENDIF
       IF(It.EQ.MaxMacroIt-1)THEN
          Robustfailed = .TRUE.
          print*,'EXIT Failed to converge'
          exit GenCanMcWD
       ENDIF
    enddo GenCanMcWD

    call mat_free(TMP2) 
    call mat_free(TMP3) 
    call mat_free(G) 
    call LSTIMER('GenCanonPurificationConstrained',TS,TE,LUPRI)
  end subroutine GenCanonPurificationConstrained

  !> \brief Robust Purification of the density matrix D 
  !> \date 2015
  !> \author T. Kjaergaard
  !> 
  subroutine Robust_Mcweeny_purify2(Dbar,h1,Robustfailed,Nelectrons,Balas,ConStrained,lupri,printinfo)
    implicit none
    !> Input: OAO density matrix
    type(matrix), intent(inout) :: Dbar
    !> Input: one electron fock matrix 
    type(matrix), intent(in) :: h1
    !> True if density matrix could not be purified in 100 iterations
    logical, intent(inout) :: Robustfailed
    !> number of electrons in system
    integer,intent(in) :: Nelectrons
    !> Use Balas algorithm for diagonal
    logical :: Balas
    !> Constrain number of electrons
    logical :: ConStrained
    !> logical unit number of outputfile
    integer :: lupri
    !> Print Info ? 
    logical, intent(in) :: printinfo    
    !local variables
    logical :: failed,CalcSimpleMcWeeny,TryMcWeeny,CommenceDIIS
    type(Matrix) :: TMP5,TMP4,TMP,TMP2,TMP3,OldD,TMP6
    real(realk),parameter :: D2 = 2.0E0_realk,D3=3.0E0_realk,D1=1.0E0_realk
    real(realk),parameter :: D0 = 0.0E0_realk,D4=4.0E0_realk,D6=6.0E0_realk
    real(realk),parameter :: mD2 = -2.0E0_realk,mD3=-3.0E0_realk,mD1=-1.0E0_realk
    real(realk) :: TraceDS,scalingfactor,CurrentNorm,TS,TE,OldFunctionValue2
    real(realk) :: FunctionValue,BasicMcWthreshold,OldFunctionValue,gradnorm
    integer :: i,ndim,output,j,it
    real(realk),pointer :: Bred(:,:),RHSred(:)
    integer,pointer :: IPIV(:)
    integer,parameter :: maxnDIISTrialsPu = 100    
    integer,parameter :: nDIISvec = 4
    type(Matrix) :: DIISTrialsPu(nDIISvec+1),Chol,CholInv,Smh,Sph
    integer :: nDIISTrialsPu,nrhs,ierr,IndexFval(nDIISvec+1),II,JJ
    integer :: nDimDIIS,Ivec,CurrentFree,iRemove,MaxMacroIt
    real(realk) :: FvalMcW,Fval(nDIISvec+1),InitFVal
    logical :: allocMat(nDIISvec+1),FULLDIIS,ConvWrongNelectrons
    logical :: GradientAsTrialVector,conv
    logical :: nondiag,diag,PerformPurify
    call LSTIMER('START ',TS,TE,LUPRI)
    IF(printinfo)THEN
       WRITE(lupri,*)'Robust Purification Algorithm New'
    ENDIF
    BasicMcWthreshold = 1.0E-3_realk
    Robustfailed = .false.
    ndim = Dbar%nrow

    call mat_init(TMP,ndim,ndim) 
    call mat_init(TMP2,ndim,ndim) 
    call mat_init(TMP3,ndim,ndim) 
    call mat_init(TMP4,ndim,ndim) 
    call mat_init(TMP5,ndim,ndim) 
    call mat_init(TMP6,ndim,ndim) 
    call mat_init(OldD,ndim,ndim) 

    nondiag = .TRUE.
    diag = .TRUE.
    FunctionValue = Robust_Mcweeny_FuncEvalDbar(Dbar,TMP3,TMP)
    OldFunctionValue2 = FunctionValue
    IF(printinfo)THEN
       WRITE(lupri,'(4X,A12,A16,A25,A4)')   '        McW:','     2*Trace(DS)',&
            & '   Tr((DSDS-DS)(DSDS-DS))',' Sym'
       WRITE(LUPRI,'(4X,A12,F16.11,F25.11,I4)')'initial McW:',2.0E0_realk*mat_Tr(Dbar),&
            & FunctionValue,mat_get_isym(Dbar)
    ENDIF
    PerformPurify = .TRUE.
    IF(FunctionValue.LT.CONVTHR)THEN
       call Basic_Mcweeny_OAO_Gradient(Dbar,TMP,TMP2)
       IF(ABS(mat_sqnorm2(TMP)).LT.CONVTHR)THEN
          IF(printinfo)THEN
             WRITE(LUPRI,'(4X,A)')'Purification Converged (Zero gradient)'
             WRITE(LUPRI,'(A)')' '
          ENDIF
          PerformPurify = .FALSE.
       ENDIF
    ENDIF

    IF(PerformPurify)THEN
       !macro iterations
       MaxMacroIt = 100
       !MaxMacroIt = 30
       robustMcWD: DO It=1,MaxMacroIt
          !Output Kappa
          !         write(51,*)'The Current Dbar'
          !         call mat_print(Dbar,1,Dbar%nrow,1,Dbar%ncol,51)         


          !         call LNV_driver(TMP,TMP2,Dbar,H1,TMP3,TMP4,TMP5)
          print*,'Nelectrons',Nelectrons
          call Robust_Mcweeny_purificationLineSearch(Dbar,h1,TMP,&
               & TMP2,TMP3,TMP4,TMP5,TMP6,Nelectrons,Balas,ConStrained,lupri)         

          FunctionValue = Robust_Mcweeny_FuncEvalDbar(Dbar,TMP3,TMP) 
          IF(printinfo)THEN
             WRITE(LUPRI,'(4X,A12,F16.11,F25.11,I4)')' kappa  McW:',2.0E0_realk*mat_Tr(Dbar),&
                  & FunctionValue,mat_get_isym(Dbar)
          ENDIF
          !         print*,'BasicMcWthreshold',BasicMcWthreshold

          IF(FunctionValue.LT.BasicMcWthreshold)THEN
             IF(printinfo)THEN
                WRITE(LUPRI,'(4X,A)') 'ATTEMPT A FEW TRACE RESETTING STEPS'
             ENDIF
             call oao_trace_resetting_purify(Dbar,Nelectrons,Robustfailed,&
                  & lupri,printinfo)
             IF(Robustfailed)THEN
                BasicMcWthreshold = BasicMcWthreshold*0.1E0_realk
                Robustfailed = .FALSE.
                FunctionValue = Huge(1.0E0_realk)             
             ENDIF
!             IF(printinfo)THEN
!                WRITE(LUPRI,'(4X,A)') 'ATTEMPT MCWEENY STEPS'
!             ENDIF

!!$             ConvWrongNelectrons = .FALSE.
!!$             OldFunctionValue = FunctionValue
!!$             call mat_assign(TMP5,Dbar)         
!!$             BasicMcW: do i=1,100
!!$                !output new D
!!$                call Mcweeny_purification_OAO_step2(Dbar,TMP2,TMP3)
!!$                FunctionValue = Robust_Mcweeny_FuncEvalDbar(Dbar,TMP3,TMP) 
!!$                IF(printinfo)THEN
!!$                   WRITE(LUPRI,'(4X,A12,F16.11,F25.11,I4)')' basic  McW:',2.0E0_realk*mat_Tr(Dbar),&
!!$                        & FunctionValue,mat_get_isym(Dbar)
!!$                ENDIF
!!$                IF(FunctionValue.GT.1.0E+6_realk)THEN
!!$                   !Divergence
!!$                   IF(printinfo)WRITE(LUPRI,'(4X,A)')'Divergence of basic McWeeny steps'
!!$                   exit BasicMcW
!!$                ELSEIF(FunctionValue.LT.CONVTHR)THEN
!!$                   !convergence maybe
!!$                   IF(ABS(Nelectrons-2.0E0_realk*mat_Tr(Dbar)).GT.CONVTHR)THEN
!!$                      IF(ABS(Nelectrons-2.0E0_realk*mat_Tr(Dbar)).LT.1.0E-2_realk)cycle BasicMcW
!!$                      print*,'Nelectrons',Nelectrons
!!$                      print*,'2.0E0_realk*mat_dotproduct(D,S)',2.0E0_realk*mat_Tr(Dbar)
!!$                      print*,'ABS(Nelectrons-2.0E0_realk*mat_dotproduct(D,S))',ABS(Nelectrons-2.0E0_realk*mat_Tr(Dbar))
!!$                      IF(ConvWrongNelectrons)THEN
!!$                         IF(printinfo)THEN
!!$                            WRITE(LUPRI,'(4X,A)')'Convergence to wrong number of electrons'
!!$                            WRITE(*,'(4X,A)')'Convergence to wrong number of electrons'
!!$                         ENDIF
!!$                         BasicMcWthreshold = BasicMcWthreshold*0.1E0_realk
!!$                         IF(printinfo)THEN
!!$                            WRITE(LUPRI,'(4X,A,F22.11)')'Set swith to use basic McWeeny to :',BasicMcWthreshold
!!$                            WRITE(*,'(4X,A,F22.11)')'Set swith to use basic McWeeny to :',BasicMcWthreshold
!!$                         ENDIF
!!$                         !                        write(6,*)'The Wrong Dbar'
!!$                         !                        call mat_print(Dbar,1,Dbar%nrow,1,Dbar%ncol,6)         
!!$
!!$                         exit BasicMcW
!!$                      ENDIF
!!$                      ConvWrongNelectrons = .TRUE.                     
!!$                   ELSE
!!$                      IF(printinfo)THEN
!!$                         WRITE(LUPRI,'(4X,A)')'Purification Converged'
!!$                         WRITE(LUPRI,'(A)')' '
!!$                      ENDIF
!!$                      exit robustMcWD
!!$                   ENDIF
!!$                ENDIF
!!$             enddo BasicMcW
!!$             !revert
!!$             IF(printinfo)THEN
!!$                WRITE(LUPRI,'(4X,A)')'Roll back basic McWeeny Steps'
!!$             ENDIF
!!$             !            call mat_assign(TMP2,Dbar)
!!$             call mat_assign(Dbar,TMP5)
!!$             !The wrong solution will have a wrong structure and a simple scaling
!!$             !will not bring us back to the correct structure (Think diagonal example)
!!$             !            call ConstructInitialDbar(Dbar,TMP2,Nelectrons)
          ENDIF
          IF(ABS(FunctionValue).LT.CONVTHR)THEN
             call Basic_Mcweeny_OAO_Gradient(Dbar,TMP,TMP2)
             gradnorm = ABS(mat_sqnorm2(TMP))
             IF(printinfo)THEN
                WRITE(LUPRI,'(4X,A,F22.11)')'Gradient norm=',gradnorm
                WRITE(*,'(4X,A,F22.11)')'Gradient norm=',gradnorm
             ENDIF
             IF(gradnorm.LT.CONVTHR)THEN
                print*,'Purification Converged '
                exit robustMcWD            
             ENDIF
          ENDIF
          !         print*,'ABS(OldFunctionValue2-FunctionValue)',ABS(OldFunctionValue2-FunctionValue)
          !         write(6,*)'ABS(OldFunctionValue2-FunctionValue)',ABS(OldFunctionValue2-FunctionValue)
          !         IF(ABS(OldFunctionValue2-FunctionValue).LT.1.0E-8_realk)THEN
          !            !stall
          !         ENDIF
          OldFunctionValue2 = FunctionValue
          IF(It.EQ.MaxMacroIt-1)THEN
             Robustfailed = .TRUE.
             print*,'EXIT Failed to converge'
             exit robustMcWD
          ENDIF

       enddo robustMcWD
    ENDIF

    call mat_free(TMP) 
    call mat_free(TMP2) 
    call mat_free(TMP3) 
    call mat_free(TMP4) 
    call mat_free(TMP5) 
    call mat_free(TMP6) 
    call mat_free(OldD) 
    call LSTIMER('Robust_Mcweeny ',TS,TE,LUPRI)
  end subroutine Robust_Mcweeny_purify2

  subroutine Robust_Mcweeny_purificationLineSearch(Dbar,h1,&
       & TMP,TMP2,TMP3,TMP4,G,Delta,Nelectrons,Balas,ConStrained,lupri)
    implicit none
    type(matrix),intent(in) :: h1
    type(matrix),intent(inout) :: Dbar
    !scratch matrices 
    type(matrix),intent(inout) :: TMP,TMP2,TMP3,G,Delta,TMP4
    integer,intent(in) :: Nelectrons,lupri
    logical,intent(in) :: Balas,ConStrained
    !
    integer,parameter :: nDimredMax = 10
    type(Matrix) :: Trial(nDimredMax+1),KAPPA
    real(realk) :: ErrorVal(nDimredMax+1),ErrorVal2(nDimredMax+1)
    logical :: allocmat(nDimredMax+1),FULLREDMID
    integer :: nTrials,CurrentFree,JJ,II,IndexFval(nDimredMax+1)
    type(Matrix) :: OldResidual,TMP5,TMP6
    integer :: i,ndim,j,nrhs,ierr,ndimRed,INFO,lwork,pl
    real(realk) :: alpha,TraceDS,Staticfac,TraceKS
    real(realk) :: h,beta,ResidualNorm
    real(realk) :: PenaltyFactor,a,aprime,ResidualNorm1
    real(realk) :: TraceForDelta,ScalingFactor,TT,Gp,Gm,TraceThr
    real(realk),pointer :: Hred(:,:),Gred(:),SV(:),TmpRed(:,:),TmpRed2(:,:),Hred2(:,:),optwrk(:),diag(:)
    real(realk) :: lambda,factor,TraceCond,normG,gamma
    logical :: Flat, Conv, Ered, SPECIAL,EnforceTrace,PerformLineSearch

    ndim = Dbar%nrow    
    allocmat = .FALSE.      
    call mat_init(TMP5,ndim,ndim)
    call Basic_Mcweeny_OAO_Gradient(Dbar,G,TMP2)

    IF(ConStrained)THEN
       print*,'Constrained '
       print*,'Tr(G)',mat_tr(G)
       call mat_mul(Dbar,Dbar,'n','n',1E0_realk,0E0_realk,TMP2)       
       call mat_add(1E0_realk,Dbar,-1E0_realk,TMP2,TMP3)
       gamma = mat_tr(G)/(6.0E0_realk*(mat_tr(TMP3)))
       print*,'gamma',gamma
       call mat_daxpy(-6.0E0_realk*gamma,TMP3,G)
       print*,'Tr(newG)',mat_tr(G)
 !      
 !      !add the additon Lagranian term from the constraint. JCP 144, 091102
 !      call lsquit('not implemented yet',-1)       
       call mat_daxpy(0.5E0_realk,G,Dbar)
    ELSEIF(Balas)THEN
       call mat_scal_dia(0.0E0_realk,G)
       call LineSearch(G,Dbar,TMP2,TMP3,TMP4,TMP5,lambda,Flat,conv,Ered)
       ndimRed = 0
       call mat_daxpy(lambda,G,Dbar)
       IF(.NOT.Ered.OR.ABS(mat_sqnorm2(G)).LT.0.01E0_realk)THEN
          call mat_zero(G)
          call Robust_Mcweeny_purification_diag_Balas(Dbar,h1,&
               & TMP,TMP2,TMP3,TMP4,G,Delta,Nelectrons,lupri)
          call LineSearch(G,Dbar,TMP2,TMP3,TMP4,TMP5,lambda,Flat,conv,Ered)
          call mat_daxpy(lambda,G,Dbar)
       ENDIF
    ELSE
       !Pure steepest descent Version from CPL 360, 117-122 (2002)
       call LineSearch(G,Dbar,TMP2,TMP3,TMP4,TMP5,lambda,Flat,conv,Ered)
       call mat_daxpy(lambda,G,Dbar)
    ENDIF
    call mat_free(TMP5)
  end subroutine Robust_Mcweeny_purificationLineSearch

  !Based on Balas additive algorithm
  subroutine Robust_Mcweeny_purification_diag_balas(Dbar,h1,&
       & TMP,TMP2,TMP3,C,A,Delta,Nelectrons,lupri)
    implicit none
    type(matrix),intent(in) :: h1
    type(matrix),intent(inout) :: Dbar,A
    !scratch matrices 
    type(matrix),intent(inout) :: TMP,TMP2,TMP3,Delta,C
    integer,intent(in) :: Nelectrons,lupri
    !
    logical :: MinimizeEnergyFunc,MinimizeGradChange,Feasable
    integer :: N,i,j,k,l
    real(realk),pointer :: diagDA(:),diagAD(:),diagC(:),diagC2(:)
    real(realk),pointer :: X(:,:),diagA(:),diagH(:),sumHAH(:)!,diagAH(:)
    real(realk) :: Aplus,Aminus,SumChosen,x1,SumChosen1,SumNotChosen
    real(realk) :: tmpH(h1%nrow),Discriminant,Bound1,Bound2
    integer :: Notpref(h1%nrow),pref(h1%nrow)
    integer,pointer :: trackH(:)
    MinimizeEnergyFunc  = .FALSE.
    MinimizeGradChange = .TRUE.
    call mat_assign(C,Dbar)
    call mat_daxpy(1.0E0_realk,A,C)

    N = h1%nrow
    call mem_alloc(diagA,N) !to be filled in 
    call mem_alloc(diagC,N)
    call mem_alloc(diagC2,N)
    call mem_alloc(diagH,N)
    call mem_alloc(sumHAH,N)
    call mem_alloc(trackH,N)

    call mat_extract_diagonal(diagC,C)
    call mat_diagAB(N,diagC2,C,C)
    call mat_extract_diagonal(diagH,H1)

    !Build X(2,N)
    call mem_alloc(X,N,2)
    !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(I,Aplus,Aminus)
    do i=1,N
       Discriminant = (2.0E0_realk*DiagC(i)-1.0E0_realk)**2 &
            & - 4.0E0_realk*(diagC2(i) - diagC(i))
       IF( Discriminant.GT.0.0E0_realk)THEN
          Aplus = - 0.5E0_realk*(2.0E0_realk*DiagC(i)-1.0E0_realk) &
               & + 0.5E0_realk*sqrt( (2.0E0_realk*DiagC(i)-1.0E0_realk)**2 &
               & - 4.0E0_realk*(diagC2(i) - diagC(i)))
          IF(ABS(Aplus).LT.1.0E-14_realk) Aplus = 0.0E0_realk 
          Aminus = - 0.5E0_realk*(2.0E0_realk*DiagC(i)-1.0E0_realk) &
               & - 0.5E0_realk*sqrt( (2.0E0_realk*DiagC(i)-1.0E0_realk)**2 &
               & - 4.0E0_realk*(diagC2(i) - diagC(i)))
          IF(ABS(Aminus).LT.1.0E-14_realk) Aminus = 0.0E0_realk
          !place the element in X(i,1) that minimize the energy functional  
          IF(Aplus*diagH(i).LE.Aminus*diagH(i))THEN
             X(i,1) = Aplus
             X(i,2) = Aminus
          ELSE
             X(i,1) = Aminus
             X(i,2) = Aplus
          ENDIF
          diagA(I) = 0.0E0_realk
       ELSEIF( ABS(Discriminant).LT.1.0E-2_realk )THEN
          !approximate with Discriminant=0
          Aplus = - 0.5E0_realk*(2.0E0_realk*DiagC(i)-1.0E0_realk)
          X(i,1) = Aplus
          X(i,2) = Aplus
       ELSE
          X(i,1) = 0.0E0_realk
          X(i,2) = 0.0E0_realk
          print*,'WARNING COMPLEX'
       ENDIF
    enddo
    !$OMP END PARALLEL DO

    !   print*,'THE X MATRIX'
    !   call ls_output(X,1,N,1,2,N,2,1,6)

    !Option 1: minimize energy functional Tr(H1*D) 
    do I=1,N
       sumHAH(i) = diagH(i)+diagH(i)*X(i,1)-diagH(i)*X(i,2)
    enddo
    call HPSORT(N,sumHAH,trackH)

    SumChosen = 0.0E0_realk
    DO I=1,N-1
       J=trackH(I)
       !Test X(J,1) the option which minimize A*H1
       x1 = X(J,1)
       SumChosen1 = SumChosen + x1
       Bound1 = 0.0E0_realk
       Bound2 = 0.0E0_realk
       DO K=I+1,N
          L=trackH(K)
          Bound1 = Bound1 + X(L,1)
          Bound2 = Bound2 + X(L,2)
       ENDDO
       IF(SumChosen1.LT. 0.0E0_realk )THEN
          IF(ABS(SumChosen1).LE.Bound1+1.0E-14_realk)THEN
             !Feasables
             Feasable = .TRUE.
          ELSE
             !Not Feasables
             Feasable = .FALSE.
          ENDIF
       ELSE
          IF(SumChosen1.LE.-Bound2+1.0E-14_realk)THEN
             !Feasables
             Feasable = .TRUE.
          ELSE
             !Not Feasables
             Feasable = .FALSE.
          ENDIF
       ENDIF
       IF(Feasable)THEN
          !Feasable
          diagA(J) = x1
       ELSE
          !Not feasable
          diagA(J) = X(J,2)
       ENDIF
       SumChosen = SumChosen + diagA(J)
    ENDDO

    !set last element of A such that the trace is exactly zero
    J=trackH(N)
    diagA(J) = -SumChosen
    call mat_add_to_diagonal(diagA,A)

    call mem_dealloc(X) 
    call mem_dealloc(trackH)
    call mem_dealloc(diagH)
    call mem_dealloc(diagC2)
    call mem_dealloc(diagC)
    call mem_dealloc(diagA) 

  end subroutine Robust_Mcweeny_purification_diag_balas

  real(realk) function Robust_Mcweeny_FuncEvalDbar(Dbar,TMP2,TMP3)
    implicit none
    type(matrix),intent(in) :: Dbar
    type(matrix),intent(inout) :: TMP2,TMP3
    !Tr(DbarDbarDbarDbar) - 2*Tr(DbarDbarDbar) + Tr(DbarDbar) 
    call mat_mul(Dbar,Dbar,'n','n',1E0_realk,0E0_realk,TMP3)!TMP3=D*S*D*S
    call mat_daxpy(-1.0E0_realk,Dbar,TMP3)                  !DbarDbar-Dbar
    Robust_Mcweeny_FuncEvalDbar = 0.5E0_realk*mat_trAB(TMP3,TMP3) !Trace((DbarDbar-Dbar)^2)
  end function Robust_Mcweeny_FuncEvalDbar

  subroutine LineSearch(G,Dbar,DSDS,GSGS,DSGS,GSDS,lambda,Flat,conv,Ered)
    implicit none
    type(matrix),intent(in) :: G,Dbar
    type(matrix),intent(inout) :: DSDS,GSGS,DSGS,GSDS
    real(realk),intent(inout) :: lambda
    logical,intent(inout) :: Flat,Conv,Ered
    !
    real(realk) :: A_CARDANO,B_CARDANO,C_CARDANO,Discriminant
    real(realk) :: IdempotencyErrorTest,TraceGS
    real(realk) :: TraceDS,scalingfactor,IdempotencyError
    real(realk) :: A_Lambda,B_Lambda,C_Lambda,D_Lambda,E_Lambda
    real(realk) :: A_SQ,B_SQ,C_SQ,tmpL
    real(realk) :: lambda1,lambda2,lambda3,lambda4,f,f1,f2,f3,f0
    real(realk),parameter :: D2 = 2.0E0_realk,D3=3.0E0_realk,D1=1.0E0_realk
    real(realk),parameter :: D0 = 0.0E0_realk,D4=4.0E0_realk,D6=6.0E0_realk
    integer :: output
    logical :: PRINTINF
    PRINTINF = .TRUE.
    conv = .FALSE.
    A_Lambda = 0.0E0_realk
    B_Lambda = 0.0E0_realk
    C_Lambda = 0.0E0_realk
    D_Lambda = 0.0E0_realk
    E_Lambda = 0.0E0_realk

    call mat_mul(Dbar,Dbar,'n','n',D1,D0,DSDS)    
    call mat_mul(G,G,'n','n',D1,D0,GSGS)    
    call mat_mul(Dbar,G,'n','n',D1,D0,DSGS)    
    call mat_mul(G,Dbar,'n','n',D1,D0,GSDS)    

    !A = Tr(GSGSGSGS) 
    A_Lambda = mat_TrAB(GSGS,GSGS)   
    !B = Tr(DSGSGSGS) + Tr(GSDSGSGS) + Tr(GSGSDSGS) + Tr(GSGSGSDS) - 2*Tr(GSGSGS)
    B_Lambda = mat_TrAB(DSGS,GSGS) + mat_TrAB(GSDS,GSGS) + mat_TrAB(GSGS,DSGS) + mat_TrAB(GSGS,GSDS) &
         & - 2.0E0_realk*mat_TrAB(G,GSGS)
    !C = Tr(GSGSDSDS) + Tr(GSDSGSDS) + Tr(GSDSDSGS) + Tr(DSGSGSDS) + Tr(DSGSDSGS) 
    !  + Tr(DSDSGSGS) - 2*Tr(DSGSGS)  - 2*Tr(GSDSGS)  - 2*Tr(GSGSDS) + Tr(GSGS)
    C_Lambda = mat_TrAB(GSGS,DSDS) + mat_TrAB(GSDS,GSDS) + mat_TrAB(GSDS,DSGS) + mat_TrAB(DSGS,GSDS) &
         & + mat_TrAB(DSGS,DSGS) + mat_TrAB(DSDS,GSGS) - 2.0E0_realk*mat_TrAB(Dbar,GSGS)  &
         & - 2.0E0_realk*mat_TrAB(G,DSGS)  - 2.0E0_realk*mat_TrAB(G,GSDS) + mat_TrAB(G,G) 
    !D = Tr(GSDSDSDS) + Tr(DSGSDSDS) + Tr(DSDSGSDS) + Tr(DSDSDSGS) - 2*Tr(GSDSDS)
    !  - 2*Tr(DSGSDS) - 2*Tr(DSDSGS) + Tr(GSDS) + Tr(DSGS)
    D_Lambda = mat_TrAB(GSDS,DSDS) + mat_TrAB(DSGS,DSDS) + mat_TrAB(DSDS,GSDS) + mat_TrAB(DSDS,DSGS) &
         & - 2.0E0_realk*mat_TrAB(G,DSDS) - 2.0E0_realk*mat_TrAB(Dbar,GSDS) &
         & - 2.0E0_realk*mat_TrAB(Dbar,DSGS) + mat_TrAB(G,Dbar) + mat_TrAB(Dbar,G) !&
    !E = Tr(DSDSDSDS) - 2*Tr(DSDSDS) + Tr(DSDS) 
    E_Lambda = mat_TrAB(DSDS,DSDS) - 2.0E0_realk*mat_TrAB(Dbar,DSDS) &
         & + mat_TrAB(Dbar,Dbar) 
    !The extrema of the polynomial equation ( D = D + lambda*G) 
    !can be obtained by solving (Eq. 20) 
    !A*lambda**4 + B*lambda**3 + C*lambda**2 + D*lambda + E = 0
    !differentiate with respect to lambda and set to zero 
    !4*A*lambda**3 + 3*B*lambda**2 + 2*C*lambda + D = 0
    !How flat is the 4 degree polynomial

    lambda=1.0E0_realk
    f0 = evalFunction(A_Lambda,B_Lambda,C_Lambda,D_Lambda,E_Lambda,lambda)
    IF(PRINTINF)print*,'For lambda=1   f',f0

    tmpL = ABS(A_Lambda)+ABS(B_Lambda)+ABS(C_Lambda)+ABS(D_Lambda)
    IF(tmpL.LT.10.0E-8_realk)THEN
       !This may happen in case of saddle points (gradient=0) or when a bad direction is chosen
       IF(PRINTINF)print*,'FLAT CURVE NOMATTER WHICH LAMBDA NO EFFECT '
       Flat = .TRUE.
       lambda=1.0E0_realk
       Ered = .FALSE.
    ELSE      
       Flat = .FALSE.
       lambda=0.0E0_realk
       f0 = evalFunction(A_Lambda,B_Lambda,C_Lambda,D_Lambda,E_Lambda,lambda)
       IF(PRINTINF)print*,'For lambda=0   f',f0
       lambda=1.0E0_realk

       !CARDANO produces the roots of the equation x³+ax²+bx+c=0.
       !This means 
       IF(ABS(A_Lambda).GT.10.0E-8_realk)THEN
          A_CARDANO = 3.0E0_realk*B_Lambda/(D4*A_Lambda)
          B_CARDANO = 2.0E0_realk*C_Lambda/(D4*A_Lambda)
          C_CARDANO = D_Lambda/(D4*A_Lambda)

          !         print*,'A_CARDANO',A_CARDANO
          !         print*,'B_CARDANO',B_CARDANO
          !         print*,'C_CARDANO',C_CARDANO

          output = 0 !request the discriminant D which classifies the solution
          !        D>0: one real y(1) and two complex conjugate solutions
          !             y(2)+y(3)i and y(2)-y(3)i
          !        D=0: three real solutions including one double solution (y(3)=0)
          !        D<0: three distinct real solutions y(1)<y(2)<y(3)       
          Discriminant = wy_cardano(A_CARDANO,B_CARDANO,C_CARDANO,output)
          IF(Discriminant.GT.0.0E0_realk)THEN
             output = 1 !the real solution
             lambda = wy_cardano(A_CARDANO,B_CARDANO,C_CARDANO,output)
             f = evalFunction(A_Lambda,B_Lambda,C_Lambda,D_Lambda,E_Lambda,lambda)
             Ered = f.LT.(f0-1.0E-8_realk)
             IF(PRINTINF)print*,'lambda',lambda,'f',f
          ELSEIF(ABS(Discriminant).LT.1.0E-14_realk)THEN
             output = 1 !the real solution
             lambda = wy_cardano(A_CARDANO,B_CARDANO,C_CARDANO,output)
             f = evalFunction(A_Lambda,B_Lambda,C_Lambda,D_Lambda,E_Lambda,lambda)
             Ered = f.LT.(f0-1.0E-8_realk)
             IF(PRINTINF)print*,'lambda',lambda,'f',f
          ELSEIF(Discriminant.LT.0.0E0_realk)THEN
             output = 1 !a real solution
             lambda1 = wy_cardano(A_CARDANO,B_CARDANO,C_CARDANO,output)
             f1 = evalFunction(A_Lambda,B_Lambda,C_Lambda,D_Lambda,E_Lambda,lambda1)
             IF(PRINTINF)print*,'lambda1',lambda1,'f1',f1
             output = 2 !a real solution
             lambda2 = wy_cardano(A_CARDANO,B_CARDANO,C_CARDANO,output)
             f2 = evalFunction(A_Lambda,B_Lambda,C_Lambda,D_Lambda,E_Lambda,lambda2)
             IF(PRINTINF)print*,'lambda2',lambda2,'f2',f2
             output = 3 !a real solution
             lambda3 = wy_cardano(A_CARDANO,B_CARDANO,C_CARDANO,output)
             f3 = evalFunction(A_Lambda,B_Lambda,C_Lambda,D_Lambda,E_Lambda,lambda3)
             IF(PRINTINF)print*,'lambda3',lambda3,'f3',f3
             IF(ABS(f1).LT.MIN(ABS(f2),ABS(f3)))THEN
                lambda = lambda1
                Ered = f1.LT.(f0-1.0E-8_realk)
             ELSEIF(ABS(f2).LT.MIN(ABS(f1),ABS(f3)))THEN
                lambda = lambda2         
                Ered = f2.LT.(f0-1.0E-8_realk)
             ELSEIF(ABS(f3).LT.MIN(ABS(f1),ABS(f2)))THEN
                lambda = lambda3
                Ered = f3.LT.(f0-1.0E-8_realk)
             ELSE
                call lsquit('Robust_Mcweeny_purify: no proper solution in wy_cardano',-1)
             ENDIF
          ENDIF
       ELSE
          !Solving ax²+bx+c=0.
          !3*B*lambda**2 + 2*C*lambda + D = 0
          !This means 
          !      print*,'B_Lambda',B_Lambda,'C_Lambda',C_Lambda
          IF (ABS(B_Lambda) .GT. 1.0E-10_realk) THEN 
             A_SQ = 3.0E0_realk*B_Lambda
             B_SQ = 2.0E0_realk*C_Lambda
             C_SQ = D_Lambda
             Discriminant = b_SQ*b_SQ - 4.0E0_realk*a_SQ*c_SQ
             IF(PRINTINF)print*,'Discriminant',Discriminant
             IF (ABS(Discriminant) .GT. 1.0E-14_realk) THEN 
                Discriminant     = SQRT(Discriminant)
                lambda1 = (-b_SQ + Discriminant)/(2.0E0_realk*a_SQ) ! first root
                lambda2 = (-b_SQ - Discriminant)/(2.0E0_realk*a_SQ) ! second root
                f1 = evalFunction(A_Lambda,B_Lambda,C_Lambda,D_Lambda,E_Lambda,lambda1)
                IF(PRINTINF)print*,'lambda1',lambda1,'f1',f1
                f2 = evalFunction(A_Lambda,B_Lambda,C_Lambda,D_Lambda,E_Lambda,lambda2)
                IF(PRINTINF)print*,'lambda2',lambda2,'f2',f2

                IF(ABS(f1).LT.ABS(f2))THEN
                   lambda = lambda1                  
                   Ered = f1.LT.(f0-1.0E-8_realk)
                ELSE
                   lambda = lambda2         
                   Ered = f2.LT.(f0-1.0E-8_realk)
                ENDIF
             ELSE                            ! complex roots
                IF (ABS(Discriminant) .LT. 1.0E-14_realk) THEN 
                   lambda = 0.0E0_realk
                   conv = .TRUE.
                   Ered = .FALSE.
                ELSE
                   call lsquit('no real solutions in robust mcweeny purification',-1)
                ENDIF
             END IF
          ELSE
             IF (ABS(C_Lambda) .GT. 1.0E-14_realk) THEN 
                !Solving bx+c=0.
                !2*C*lambda + D = 0
                !This means
                lambda = -D_Lambda/(2.0E0_realk*C_Lambda)
             ELSE
                lambda = 1.0E0_realk
             ENDIF
             f = evalFunction(A_Lambda,B_Lambda,C_Lambda,D_Lambda,E_Lambda,lambda)
             IF(PRINTINF)print*,'lambda',lambda,'f',f
             Ered = f.LT.(f0-1.0E-8_realk)
          ENDIF
       ENDIF
    ENDIF
  end subroutine LineSearch

  function evalfunction(A_Lambda,B_Lambda,C_Lambda,D_Lambda,E_Lambda,lambda)
    implicit none
    real(realk),intent(in) :: A_Lambda,B_Lambda,C_Lambda,D_Lambda,E_Lambda
    real(realk),intent(in) :: lambda
    real(realk) :: evalfunction
    !
    real(realk) :: lambda2,lambda3,lambda4
    evalfunction = E_Lambda + D_Lambda*lambda
    lambda2 = lambda*lambda
    evalfunction = evalfunction + C_Lambda*lambda2
    lambda3 = lambda2*lambda
    evalfunction = evalfunction + B_Lambda*lambda3
    lambda4 = lambda3*lambda
    evalfunction = 0.5E0_realk*(evalfunction + A_Lambda*lambda4)
  end function evalfunction

  !CARDANO produces the roots of the equation x³+ax²+bx+c=0.
  !output: 0 : discriminant D which classifies the solution:
  !        D>0: one real y(1) and two complex conjugate solutions
  !             y(2)+y(3)i and y(2)-y(3)i
  !        D=0: three real solutions including one double solution (y(3)=0)
  !        D<0: three distinct real solutions y(1)<y(2)<y(3)
  !output: 1,2,3 : y(output)
  !reference: Harris/Stocker, Handbook of Mathematics and Computational Science,
  !           Springer 1998, Chapter 2.5 Cubic Equations
  !-----------------------------------------------------------------------------
  real(realk) function wy_cardano(a,b,c,output)
    real(realk) ::  a,b,c
    real(realk) :: p, q, D, phi, u, v
    real(realk) :: x(3)
    real(realk) :: y(3)
    real(realk) :: radicand
    integer :: output
    real(realk),parameter :: epsilon = 0.000001E0_realk
    p=(3.0E0_realk*b-a*a)/3.0E0_realk
    q=c+2.0E0_realk*a*a*a/27.0E0_realk-a*b/3.0E0_realk
    D=(P/3.0E0_realk)**3.0E0_realk+q*q/4.0E0_realk
    if (D .LT. 0.) then !the irreducible case has a trigonometric form:
       phi=acos(-q/(2*sqrt((abs(p)/3)**3)))
       x(1)=-a/3.0E0_realk+2*sqrt(abs(p)/3)*cos(phi/3.0E0_realk)
       x(2)=-a/3.0E0_realk-2*sqrt(abs(p)/3)*cos((phi-3.141592654)/3.0E0_realk)
       x(3)=-a/3.0E0_realk-2*sqrt(abs(p)/3)*cos((phi+3.141592654)/3.0E0_realk)
       !                sort solutions according to order:
       y(1) = min(x(1),x(2),x(3))
       y(3) = max(x(1),x(2),x(3))
       y(2) = x(1)+x(2)+x(3)-y(1)-y(3)
    else
       radicand =abs(-q/2.0E0_realk+sqrt(D))
       if (radicand .ge. epsilon) then
          u=sign(1.0E0_realk,-q/2.0E0_realk+sqrt(D))*exp(log(radicand)/3.0E0_realk)
       else
          u=0
       end if
       radicand =abs(-q/2.0E0_realk-sqrt(D))
       if (radicand .ge. epsilon) then
          v=sign(1.0E0_realk,-q/2.0E0_realk-sqrt(D))*exp(log(radicand)/3.0E0_realk)
       else
          v=0
       end if
       y(1)=-a/3.0E0_realk+u+v
       y(2)=-a/3.0E0_realk-(u+v)/2.0E0_realk
       y(3)=sqrt(3.0E0_realk)*(u-v)/2.0E0_realk
    end if
    select case (output)
    case (0)
       wy_cardano = D
    case (1:3)
       wy_cardano = y(output)
    end select
  end function wy_cardano

  !==========================================================
  !AO Routines 
  !==========================================================

  real(realk) function Robust_Mcweeny_FuncEval(D,S,TMP2,TMP3)
    implicit none
    type(matrix),intent(in) :: D,S
    type(matrix),intent(inout) :: TMP2,TMP3
    !Tr(DSDSDSDS) - 2*Tr(DSDSDS) + Tr(DSDS) 
    call mat_mul(D,S,'n','n',1E0_realk,0E0_realk,TMP2)      !TMP2=D*S
    call mat_mul(TMP2,TMP2,'n','n',1E0_realk,0E0_realk,TMP3)!TMP3=D*S*D*S
    call mat_daxpy(-1.0E0_realk,TMP2,TMP3)                  !DSDS-DS
    Robust_Mcweeny_FuncEval = 0.5E0_realk*mat_trAB(TMP3,TMP3)    !Trace((DSDS-DS)(DSDS-DS))
  end function Robust_Mcweeny_FuncEval

  subroutine Mcweeny_purification_step2(D,S,DSD,scr1,scr2)
    implicit none
    type(matrix),intent(inout) :: D
    type(matrix),intent(in) :: S
    !scratch matrices 
    type(matrix),intent(inout) :: DSD,scr1,scr2
    ! d_(n+1) = 3d_n*s*d_n - 2 d_n*s*d_n*s*d_n
    call mat_mul(D,S,'n','n',1E0_realk,0E0_realk,scr1)
    call mat_mul(scr1,D,'n','n',1E0_realk,0E0_realk,DSD)
    call mat_mul(DSD,S,'n','n',1E0_realk,0E0_realk,scr1)
    call mat_mul(scr1,D,'n','n',1E0_realk,0E0_realk,scr2)
    call mat_assign(scr1,D)                  !scr2 = DSDSD 
    call mat_add(3E0_realk,DSD,-2E0_realk,scr2,D)
  end subroutine Mcweeny_purification_step2

  subroutine Basic_Mcweeny_Gradient(D,S,G,TMP,TMP2,TMP3)
    implicit none
    type(matrix),intent(in) :: D,S
    type(matrix),intent(inout) :: G 
    type(matrix),intent(inout) :: TMP,TMP2,TMP3
    !Build Gradient  G = 4*SDSDSDS - 6*SDSDS + 2*SDS 
    call mat_mul(S,D,'n','n',1E0_realk,0E0_realk,TMP)       !TMP = SD
    call mat_mul(TMP,TMP,'n','n',1E0_realk,0E0_realk,TMP2)  !TMP2= SDSD
    call mat_mul(TMP2,TMP,'n','n',1E0_realk,0E0_realk,TMP3) !TMP2= SDSDSD
    call mat_mul(TMP3,S,'n','n',-2E0_realk,0E0_realk,G)      !G = 4*SDSDSDS     
    call mat_mul(TMP2,S,'n','n',3E0_realk,1E0_realk,G)     !G =+ -6*SDSDS
    call mat_mul(TMP,S,'n','n',-1E0_realk,1E0_realk,G)       !G =+ 2*SDS    
  end subroutine Basic_Mcweeny_Gradient

  subroutine diag_Matrix(H1OAO,N,lupri)
    implicit none
    integer,intent(in) :: N,lupri
    type(matrix) :: H1OAO
    real(realk) :: eival(N)
    type(matrix) :: TMP
    
    call mat_init(TMP,N,N)
    call mat_assign(TMP,H1OAO)
    call mat_dsyev(TMP,eival,N)
    WRITE(lupri,*)'Eigenvalues'
    call ls_output(eival,1,N,1,1,N,1,1,lupri)
    call mat_free(TMP)
    
  end subroutine diag_Matrix

end module Densitypurificationmod
