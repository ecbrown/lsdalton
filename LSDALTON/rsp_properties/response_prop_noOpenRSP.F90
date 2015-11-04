!> @fileddd
!> Contains property subroutines
!> \author Thomas Kjaergaard
!> \date 2014
module response_noOpenRSP_module
  use precision
  use configurationType, only: configitem
  use TYPEDEFTYPE,   only: LSSETTING,lsitem
  use memory_handling, only: mem_alloc, mem_dealloc
  use files, only: lsopen, lsclose
  use lstiming
  use matrix_module, only: matrix
  use matrix_operations
  use matrix_operations_aux 
  use matrix_util
  use rspsolver
  use decompMod, only: decompItem
  use IntegralInterfaceMOD
  use II_XC_interfaceModule
  use dal_interface
  use rsp_util
  use response_wrapper_type_module, only: ALPHAinputItem,NMRinputItem
  use ls_Integral_Interface
  use nuclei_selected_shielding_mod  
  !***********************************************************************
  ! For LCCX:
  use TYPEDEF
  use optimlocMOD, only: optimloc
  use DEC_typedef_module, only: DECinfo!, dec_set_default_config
#ifdef VAR_DEC
  use dec_main_mod, only: dec_main_prog_input
#endif
  !***********************************************************************
  ! Driver routine for linear response (polarizability), NMR shielding and 
  ! excitation energies (quadratic response and hessian in the future)
  !
  ! This driver is to be used as a test code. 
  ! It serves as a way to test for instance new density fitting integrals 
  ! in the context of response. 
  ! It may serve as an easy way to test the response solver for several 
  ! frequencies at a time or several RHS at a time.  
  ! This driver therefor have limited functionality. 
  ! OpenRSP is used as default and have to be used to treat exotic properties. 
  !  
  ! If a new development show alot of promise you can consider making
  ! a new driver using this development throughout or implement it in
  ! OpenRSP. LSDALTON is a platform to develop new methods and as 
  ! such this linear response code serve as such a platform. 
  ! So keep it simpel. 
  !
  ! Be aware that the Code uses the same input types and input reading 
  ! as the OpenRSP drivers and framework. 
  !
  ! Written by Thomas Kjaergard 2014 based on work of Sonia Coriani 
  ! and Stinne Hoest 
  !***********************************************************************

  public lsdalton_response_noOpenRSP

  private

Contains
subroutine lsdalton_response_noOpenRSP(ls,config,F,D,S)
  implicit none
  TYPE(lsitem),target     :: ls
  type(configItem),target :: config
  TYPE(Matrix)            :: F(1),D(1),S
  type(rsp_molcfg)        :: molcfg
  real(realk)             :: Tstart,Tend,t1,t2 !,ten,tstr,E,gradnrm

  call CPU_TIME(tstart)
  call LSTIMER('START',t1,t2,config%LUPRI)
  IF(config%response%tasks%doResponse)THEN
     if(config%response%RSPSOLVERinput%rsp_mo_precond) then
        call util_save_MOinfo(F(1),S,config%decomp%nocc) 
     endif
     
     call init_rsp_molcfg(molcfg,S,ls%setting%MOLECULE(1)%p%Natoms, &
          & config%decomp%lupri,config%decomp%luerr, &
          & ls%setting,config%decomp,config%response%rspsolverinput)     
     
     if(config%response%tasks%doNMRshield) then
        WRITE(config%LUPRI,*)'NMRshieldresponse_noOpenRSP'
        call LSTIMER('START',t1,t2,config%LUPRI)
        call NMRshieldresponse_noOpenRSP(molcfg,F,D,S,&
             & config%response%NMRinput)
        call LSTIMER('NMRshield',t1,t2,config%LUPRI)
     endif
     if(config%response%tasks%doNMRshield_selected) then
!        WRITE(config%LUPRI,*)'NMRshieldresponse_IANS'
        call LSTIMER('START',t1,t2,config%LUPRI)     
        call NMRshieldresponse_RSTNS(ls,molcfg,F,D,S,&
             & config%response%NMRinput)
        call LSTIMER('NMRshield',t1,t2,config%LUPRI)
     endif
     if(config%response%tasks%doALPHA)then
        call alpha_driver(molcfg,F,D,S,config%response%alphainput)
     endif
     if(config%response%tasks%doOPA)then
        !one-photon absorption driver (OPA)
        call excitation_energy_driver(molcfg,F,D,S,ls,config)

        ! Calculate excitation energies using local approximations:
        if (config%response%tasks%doLCCX) then
           call local_cc_excitation_energy_driver(F(1),D(1),S,ls,molcfg,config)
        end if
     endif
     if(config%response%RSPSOLVERinput%rsp_mo_precond)then
        call util_free_MOstuff()
     endif
  ENDIF
  call LSTIMER('LSDALTON RSP',t1,t2,config%LUPRI,.TRUE.)
  call CPU_TIME(tend)
  WRITE(config%lupri,*) "*****************************************************"
  Write(config%lupri,*) "**     CPU-TIME USED IN LSDALTON RESPONSE: ",tend-tstart,"   **"
  WRITE(config%lupri,*) "*****************************************************"

end subroutine lsdalton_response_noOpenRSP


!> \brief Driver for calculating polarizabilites for frequencies defined in input.
!> If no frequencies are specified the frequency is set to zero.
!> \author Thomas Kjaergaard
!> \date 2014
subroutine alpha_driver(molcfg,F,D,S,alphainput)
  implicit none
  !> Info on molecule needed by solver and integral programs
  type(rsp_molcfg),intent(inout) :: molcfg
  !> Unperturbed Fock, Density and Overlap matrix
  type(Matrix),intent(in)        :: F(1),D(1),S
  !> Contains alpha input
  type(ALPHAinputItem),intent(inout) :: ALPHAinput
  !Local variables
  type(Matrix)         :: Bgrad(3),DIPLEN(3),XSOL(1)
  type(Matrix)         :: tempm1,tempm2
  real(realk),pointer  :: linrspfunc(:,:,:) !Array for response functions
  logical              :: lineq_x
  integer              :: i,j,ifreq,nfreq,ndim,lupri,luerr
  integer              :: ntrial,nrhs,nsol,nomega,nstart
  ndim = S%nrow
  lupri = molcfg%lupri
  luerr = molcfg%lupri

  IF(alphainput%imag_frequencies_in_input)THEN
     CALL LSQUIT('Error Imaginary frequencies in alpha_driver',-1)
  ENDIF

  nfreq = alphainput%nfreq
  lineq_x = .TRUE.

  call mat_init(DIPLEN(1),ndim,ndim)
  call mat_init(DIPLEN(2),ndim,ndim)
  call mat_init(DIPLEN(3),ndim,ndim)
  call II_get_integral(LUPRI,LUERR,molcfg%SETTING,DIPLEN,3,'DIPLEN ')
  !BDS-SDB
  call mat_init(tempm1,ndim,ndim)
  call mat_mul(D(1),S,'n','n',1.0E0_realk,0.0E0_realk,tempm1)
  DO I = 1,3
     call mat_init(Bgrad(I),ndim,ndim)
     call mat_mul(DIPLEN(I),tempm1,'N','N',1.0E0_realk,0.0E0_realk,Bgrad(I))
     call mat_mul(tempm1,DIPLEN(I),'T','N',-1.0E0_realk,1.0E0_realk,Bgrad(I))
     call mat_free(DIPLEN(I))
     call util_scriptPx('T',D(1),S,Bgrad(I))
  ENDDO
  call mat_free(tempm1)

  call mat_init(XSOL(1),ndim,ndim)
  call mem_alloc(linrspfunc,3,nfreq,3)
  do i = 1, 3
   !FIXME try to solve response equations for more frequencies at a time
   if ( mat_dotproduct(Bgrad(i),Bgrad(i)) > 1.0E-10_realk) then 
      do ifreq = 1, nfreq
         !Solve Linear response equation
         ntrial = 1 !# of trial vectors in a given iteration (number of RHS)
         nrhs = 1   !# of RHS only relevant for linear equations (lineq_x = TRUE)
         nsol = 1   !# of solution (output) vectors
         nomega = 1 !If lineq_x, number of laser freqs (input)
                    !Otherwise number of excitation energies (output) 
         nstart = 1 !Number of start vectors. Only relevant for eigenvalue problem
         !ntrial and nstart seem to be obsolete 
         call rsp_init(ntrial,nrhs,nsol,nomega,nstart)
         call rsp_solver(molcfg,D(1),S,F(1),lineq_x,nrhs,Bgrad(I:I),&
              & alphainput%bfreq(ifreq:ifreq),XSOL)
         ! <<GD_A,GD_B>>_omega
         DO J = 1,3        
            linrspfunc(J,ifreq,I) = -4.E0_realk*mat_dotproduct(Bgrad(J),XSOL(1))
         ENDDO
      enddo
   else
      !XSOL is zero
      do ifreq = 1, nfreq
         DO J = 1,3        
            linrspfunc(J,ifreq,I) = 0.0E0_realk
         ENDDO
      enddo
   endif
  enddo
  call mat_free(XSOL(1))
  do i = 1, 3
     call mat_free(Bgrad(i))
  enddo
  
  ! Print the results
  call print_alpha(linrspfunc,ALPHAinput,nfreq,lupri)
  call mem_dealloc(linrspfunc)
  
end subroutine alpha_driver

!> \brief Driver routine for excitation energy & trans. moments 
!> \author Thomas Kjaergaard
!> \date 2014
subroutine excitation_energy_driver(molcfg,F,D,S,ls,config)
  implicit none
  !> Info on molecule needed by solver and integral programs
  type(rsp_molcfg),intent(inout) :: molcfg
  !> Unperturbed Fock, Density and Overlap matrix
  type(Matrix),intent(in)        :: F(1),D(1),S
  type(lsitem), intent(inout) :: ls
  type(configItem),target :: config
  !Local variables
  type(Matrix)         :: Bgrad(3),DIPLEN(3),GDB(1)
  type(Matrix),pointer :: XSOL(:)
  type(Matrix)         :: tempm1,tempm2
  real(realk),pointer  :: eival(:),ExciMoments(:,:)
  logical              :: lineq_x
  integer              :: i,j,ifreq,nfreq,ndim,lupri,luerr,nexci,lueigvec
  integer              :: ntrial,nrhs,nsol,nomega,nstart

  ! 1. Set number of excitation energies
  ! ''''''''''''''''''''''''''''''''''''
  ! (Defined by .NEXCIT in input)
  nexci = molcfg%decomp%cfg_rsp_nexcit

  ndim = S%nrow
  lupri = molcfg%lupri
  luerr = molcfg%luerr
  lineq_x = .FALSE.

  call mem_alloc(xsol,nexci)
  do i = 1,nexci
     call mat_init(xsol(i),ndim,ndim)
  enddo
  call mem_alloc(eival,nexci)

  ntrial = 1     !# of trial vectors in a given iteration (number of RHS)
  nrhs = 1       !# of RHS only relevant for linear equations (lineq_x = TRUE)
  nsol = nexci   !# of solution (output) vectors
  nomega = nexci !If lineq_x, number of laser freqs (input)
                 !Otherwise number of excitation energies (output) 
  nstart = nexci !Number of start vectors. Only relevant for eigenvalue problem

  !ntrial and nstart seem to be obsolete 
  call rsp_init(ntrial,nrhs,nsol,nomega,nstart)
  call rsp_solver(molcfg,D(1),S,F(1),lineq_x,nexci,GDB,eival,xsol)

!  lueigvec = -1
!  CALL GPOPEN(lueigvec,'rsp_eigenvecs','unknown','SEQUENTIAL','UNFORMATTED',i,j)
!  do i = 1, nexci
!     write(lueigvec) i, EIVAL(i)
!     call mat_write_to_disk(lueigvec,xsol(i))
!  enddo
!  call GPCLOSE(lueigvec,'KEEP') !Might be used for exc state stuff

  call mat_init(DIPLEN(1),ndim,ndim)
  call mat_init(DIPLEN(2),ndim,ndim)
  call mat_init(DIPLEN(3),ndim,ndim)
  call II_get_integral(LUPRI,LUERR,molcfg%SETTING,DIPLEN,3,'DIPLEN ')
  call mat_init(tempm1,ndim,ndim)
  call mat_mul(D(1),S,'n','n',1.0E0_realk,0.0E0_realk,tempm1)
  DO I = 1,3
     call mat_init(Bgrad(I),ndim,ndim)
     call mat_mul(DIPLEN(I),tempm1,'N','N',1.0E0_realk,0.0E0_realk,Bgrad(I))
     call mat_mul(tempm1,DIPLEN(I),'T','N',-1.0E0_realk,1.0E0_realk,Bgrad(I))
     call mat_free(DIPLEN(I))
     call util_scriptPx('T',D(1),S,Bgrad(I))
  ENDDO
  call mat_free(tempm1)
  call mem_alloc(ExciMoments,nexci,3)
  DO J = 1,3        
     do I = 1, nexci     
        ExciMoments(I,J) = -2.E0_realk*mat_dotproduct(Bgrad(J),XSOL(I))
     enddo
     call mat_free(Bgrad(J))
  ENDDO

  ! Get Natural Transition orbitals
  if (config%response%tasks%getNTOs) then
     call get_natural_transition_orbitals(D(1),S,xsol,ls,molcfg,config)
  end if

  do i = 1,nexci
     call mat_free(xsol(i))
  enddo
  call mem_dealloc(xsol)
  call print_excit(ExciMoments,eival,config%response%alphainput,nexci,lupri)
  call mem_dealloc(eival)
  call mem_dealloc(ExciMoments)
  
end subroutine excitation_energy_driver


!> Purpose: Get natural transition orbitals from SVD of the 
!           TD-SCF transition density matrix.
!           The core orbital are kept frozen.
!           J. Chem. Phys. 118, 4775 (2003)
!           J. Chem. Phys. 142, 244103 (2015)
!
!> Author:  Pablo Baudin
!> Date:    Oct. 2015
subroutine get_natural_transition_orbitals(D,S,xsol,ls,molcfg,config)

   implicit none

   type(Matrix), intent(in) :: D, S
   type(Matrix), intent(inout) :: xsol(:)
   type(lsitem), intent(inout) :: ls
   type(rsp_molcfg), intent(in) :: molcfg
   type(configItem), intent(in) :: config

   ! Local variables
   type(Matrix) :: Uocc, Vvir, NTO, C
   type(Matrix) :: tempm1, tempm2

   real(realk) :: norm, xvec, yvec
   real(realk), pointer :: optwrk(:), sv(:)

   integer :: nexci,nocc,nvir,ndim,ncor,nval,nsv
   integer :: lupri,luerr,lun
   integer :: p,q,a,i,n
   integer :: INFO, lwork, PL
   integer, pointer :: iwork(:)

   character(len=30) :: filename

   PL = config%response%PL ! print level
   lupri = molcfg%lupri
   luerr = molcfg%luerr

   ndim = S%nrow
   ncor = count_ncore(ls)
   nocc = config%decomp%nocc
   nval = nocc - ncor
   nvir = ndim - nocc
   nsv = min(nval,nvir)
   nexci = molcfg%decomp%cfg_rsp_nexcit
     
   call mat_init(C,ndim,ndim)
   call util_get_cmo(C)
   call mem_alloc(sv,nsv)
   call mem_alloc(iwork,8*nvir)
   call mat_init(Vvir,nvir,nvir)
   call mat_init(Uocc,nval,nval)
   call mat_init(NTO,ndim,ndim)

   if (PL>1) then
      write(lupri,'(//,5x,a)') "GENERATION OF NATURAL TRANSITION ORBITALS"
      write(lupri,'(5x,a)') "========================================="
   end if

   do n=1,nexci
      ! Get Excitation vector in MO basis:
      ! **********************************
      call util_scriptPx('N',D,S,xsol(n))

      if (PL>6) then 
         write(lupri,'(/,x,a,i5)') "Transition Density Matrix state no.",n
         write(lupri,'(x,a,/)')    "*****************************************"
         call mat_print(xsol(n),1,ndim,1,ndim,lupri)
      end if

      ! X_mo = C^T S X_ao S C
      ! ********************* 
      call mat_init(tempm1,ndim,ndim)
      call util_ao_to_mo(S,xsol(n),tempm1,.false.)
      call mat_trans(tempm1,xsol(n))
      call mat_free(tempm1)


      ! Get transition density matrix
      ! *****************************
      call mat_init(tempm2,nval,nvir)
      do i=1,nval
         do a=1,nvir
            p = ncor + i
            q = a + nocc
            xvec = xsol(n)%elms(q + (p-1)*ndim)
            yvec = xsol(n)%elms(p + (q-1)*ndim)
            norm = (xvec + yvec)/dabs(xvec + yvec)
            tempm2%elms(i + (a-1)*nval) = norm*dsqrt(2.0E0_realk*(xvec*xvec + yvec*yvec))
         end do
      end do


      ! Get NTOs by SVD of transition density matrix
      ! (Core orbitals are kept frozen)
      ! ********************************************
      call mem_alloc(optwrk,1)
      call dgesdd('A',nval,nvir,tempm2%elms,nval, &
         & SV,Uocc%elms,nval,Vvir%elms,nvir,optwrk,-1,iwork,INFO)
      lwork = optwrk(1)
      call mem_dealloc(optwrk)
      call mem_alloc(optwrk,lwork)
      call dgesdd('A',nval,nvir,tempm2%elms,nval, &
         & SV,Uocc%elms,nval,Vvir%elms,nvir,optwrk,lwork,iwork,INFO)
      call mem_dealloc(optwrk)
      call mat_free(tempm2)
      !print*,'mat_sqnorm(Uvir) =',mat_sqnorm2(Uvir)
      !print*,'mat_sqnorm(Vocc) =',mat_sqnorm2(Vocc)

      if (INFO<0) then
         print *, "SVD Illlegal value for argument ",-i," for excitation",n
         call lsquit("ERROR(get_natural_transition_orbitals): SVD Illlegal value",-1)
      else if (INFO>0) then
         print *, "SVD did not converge for excitation",n
         call lsquit("ERROR(get_natural_transition_orbitals): SVD did not converge",-1)
      end if

      ! Get transformation matrices from basis to NTOs
      ! **********************************************

      ! The core part is canonical
      NTO%elms(1:ncor*ndim) = C%elms(1:ncor*ndim)

      ! The valence part: sum_i C_[alpha,i] U_[j,i]
      i = 1 + ncor*ndim
      a = ndim*nocc
      call dgemm('n','n',ndim,nval,nval,1.0E0_realk,C%elms(i:a),ndim, &
         & Uocc%elms,nval,0.0E0_realk,NTO%elms(i:a),ndim)

      ! The virtual part: sum_a C_[alpha,a] V_[a,b]
      i = 1 + nocc*ndim
      a = ndim*ndim
      call dgemm('n','t',ndim,nvir,nvir,1.0E0_realk,C%elms(i:a),ndim, &
         & Vvir%elms,nvir,0.0E0_realk,NTO%elms(i:a),ndim)

      if (PL>1) then
         write(lupri,'(/,x,a,i5)') 'Squared singular values of NTOs of excited state no.',n
         write(lupri,'(x,a,/)') '(Only values greater than 1% are printed)'
         norm = 0.0e0_realk
         do i=1,nsv
            norm = norm + sv(i)*sv(i)
         end do
         do i=1,nsv
            if (100*(sv(i)*sv(i))/norm > 1.0e0_realk) then
               write(lupri,'(i5,f14.5,f14.5,a2)') i, sv(i)*sv(i), 100*sv(i)*sv(i)/norm,' %'
            else
               exit
            endif
         enddo
      end if

      ! Check orthonormality:
      !call mat_init(tempm1,ndim,ndim)
      !call mat_init(tempm2,ndim,ndim)
      !call mat_mul(NTO,S,'t','n',1E0_realk,0E0_realk,tempm1)
      !call mat_mul(tempm1,NTO,'n','n',1E0_realk,0E0_realk,tempm2)
      !!S should now be the identity
      !call mat_identity(tempm1)
      !call mat_add(1E0_realk,tempm2,-1E0_realk,tempm1,tempm2)
      !print*,'mat_sqnorm(NTO^T*S*NTO - I) =',mat_sqnorm2(tempm2)/tempm2%nrow
      !call mat_free(tempm1)
      !call mat_free(tempm2)


      ! write NTOs and singulra values to disk 
      ! **************************************
      lun = -1
      write(filename,'(a,i3.3,a)') 'nto',n,'_orbitals.restart'
      call lsopen(lun,filename,'unknown','unformatted')
      write(lun) sv
      call mat_write_to_disk(lun,NTO)
      call lsclose(lun,'KEEP')
      if (PL>1) write(lupri,'(/,x,a,i5,2a,/)') 'NTOs of state ',n,' writen to disk: ',filename

      !write(filename,'(a,i3.3,a)') 'nto',n,'_orbitals.toplt'
      !call lsopen(lun,filename,'unknown','unformatted')
      !call mat_write_to_disk(lun,NTO)
      !call lsclose(lun,'KEEP')

   end do

   call mem_dealloc(sv)
   call mat_free(Vvir)
   call mat_free(Uocc)
   call mat_free(C)
   call mem_dealloc(iwork)
   call mat_free(NTO)

end subroutine get_natural_transition_orbitals


!> Purpose: Driver for the calculation of coupled cluster
!           excitation energies using local approximation.
!           Requires CIS or TD-HF excitation energies and 
!           corresponding NTOs written to disk.
!
!> Author:  Pablo Baudin
!> Date:    Oct. 2015
subroutine local_cc_excitation_energy_driver(F,D,S,ls,molcfg,config)

   implicit none

   type(Matrix), intent(inout) :: F, D, S
   type(lsitem), intent(inout) :: ls
   type(rsp_molcfg), intent(in) :: molcfg
   type(configItem), intent(in) :: config

   ! Local variables
   type(Matrix),pointer :: trans(:)
   type(Matrix) :: Uocc, Vvir, NTO, C
   type(Matrix) :: tempm1, tempm2

   real(realk) :: norm, xvec, yvec, ener
   real(realk), pointer :: optwrk(:), sv(:)

   integer :: p,q,a,i,n,nsv,ncor,nval
   integer :: nexci,nocc,nvir,ndim,nolmo, nvlmo
   integer :: lupri,luerr,lun
   integer :: INFO, lwork, PL
   integer, pointer :: iwork(:)

   character(len=30) :: filename
   character(len=80) :: word

   PL = config%response%PL ! print level
   lupri = molcfg%lupri
   luerr = molcfg%luerr

   ndim = S%nrow
   ncor = count_ncore(ls)
   nocc = config%decomp%nocc
   nval = nocc - ncor
   nvir = ndim - nocc
   nsv = min(nval,nvir)
   nexci = molcfg%decomp%cfg_rsp_nexcit

   call mem_alloc(sv,nsv)
   call mat_init(NTO,ndim,ndim)

   ! Loop over required excitation energies
   ! **************************************
   exci: do n=1,nexci


      ! Read natural transition orbitals (NTO) from disk.
      ! *************************************************
      lun = -1
      write(filename,'(a,i3.3,a)') 'nto',n,'_orbitals.restart'
      call lsopen(lun,filename,'unknown','unformatted')
      read (lun) sv
      call mat_read_from_disk(lun,NTO)
      call lsclose(lun,'KEEP')


      ! Get list of important NTOs (if the relative squared singular 
      ! value is greater than 1% it is considered important).
      ! ************************************************************
      norm = 0.0e0_realk
      do i=1,nsv
         norm = norm + sv(i)*sv(i)
      end do
      do i=1,nsv
         if (100*sv(i)*sv(i)/norm < 1.0e0_realk) then
            exit
         endif
      enddo
      i = i -1
      if (i<1) then
         call lsquit("ERROR: NTOs singular values do not make sence in LCCX",lupri)
      else
         write(lupri,'(/,x,a,i5,a)') "The first ",i," NTO are frozen, the rest are localized"
         write(lupri,'(x,a,F8.3,/)') "smallest frozen NTO's relative sv^2",100*sv(i)*sv(i)/norm,"%"
      end if


      ! Localize all but most important NTOs.
      ! *************************************
      nolmo = nocc - i
      nvlmo = nvir - i 
      call mat_init(tempm1,ndim,nolmo+nvlmo)
      ! copy frozen core orbital (nothing to do with frozen core approx)
      tempm1%elms(1:ndim*ncor) = NTO%elms(1:ndim*ncor)
      ! copy valence orbitals minus occupied NTOs
      tempm1%elms(1+ndim*ncor:ndim*nolmo) = NTO%elms(1+ndim*(ncor+i):nocc*ndim)
      ! copy virtual orbitals minus virtual NTOs
      tempm1%elms(1+ndim*nolmo:ndim*(nolmo+nvlmo)) = NTO%elms(1+ndim*(nocc+i):ndim*ndim)

      call optimloc(tempm1,nolmo,config%decomp%cfg_mlo_m,ls,config%davidOrbLoc)

      ! copy back localized part to NTO matrix which now is a mixed NTO/localized space
      NTO%elms(1:ndim*ncor) = tempm1%elms(1:ndim*ncor)
      NTO%elms(1+ndim*(ncor+i):nocc*ndim) = tempm1%elms(1+ndim*ncor:ndim*nolmo)
      NTO%elms(1+ndim*(nocc+i):ndim*ndim) = tempm1%elms(1+ndim*nolmo:ndim*(nolmo+nvlmo))
      call mat_free(tempm1)


      ! Get excitation energy:
      ! **********************
#ifdef VAR_DEC
      DECinfo%JacobianNumEival = n
      DECinfo%nNTO_pairs=i
      DECinfo%LCCX_norb=ndim
      call dec_main_prog_input(ls,config,F,D,NTO,ener)
#else
      call lsquit('DEC requires -DVAR_DEC (-DENABLE_DEC=ON) ',-1)
#endif

   end do exci

   call mem_dealloc(sv)
   call mat_free(NTO)

end subroutine local_cc_excitation_energy_driver

subroutine print_excit(ExciMoments,e_excit,AlphaInput,nexci,lupri)
  implicit none
  !> Contains alpha input
  type(ALPHAinputItem),intent(inout) :: AlphaInput
  integer, intent(in) :: nexci,lupri
  real(realk), intent(in) :: ExciMoments(nexci,3),e_excit(nexci)
  integer :: i,j
  real(realk) :: OscillatorStrength(nexci)

  do i=1,nexci
     OscillatorStrength(i) = 0E0_realk
     do j=1,3
        OscillatorStrength(i) = OscillatorStrength(i) + ExciMoments(i,j)**2
     end do
     OscillatorStrength(i) = (2E0_realk/3E0_realk)*e_excit(i)*OscillatorStrength(i)
  enddo

  write(lupri,*) 
  write(lupri,*) 
  write(lupri,'(2X,A)') '********************************************************&
       &**********************'
  write(lupri,'(2X,A)') '*                   ONE-PHOTON ABSORPTION RESULTS (in a.u.)&
       &                  *'
  write(lupri,'(2X,A)') '********************************************************&
       &**********************'
  write(lupri,*)
  write(lupri,*) 
  write(lupri,*) 
  write(lupri,*) '     Excitation              Transition Dipole Moments      &
       &         Oscillator'
  write(lupri,*) '      Energies            x               y               z  &
       &         Strengths'
  write(lupri,*) '===================================================================&
       &============'
  
  do i=1,nexci
     write(lupri,'(5f16.8)') e_excit(i), ExciMoments(i,1:3), OscillatorStrength(i)
  end do
  write(lupri,*) 
  write(lupri,*) 
  write(lupri,'(1X,A)') ' End of excitation energy calculation'
end subroutine print_excit

subroutine print_alpha(alpha,ALPHAinput,nfreq,lupri)
  implicit none
  !> Contains alpha input
  type(ALPHAinputItem),intent(inout) :: ALPHAinput
  integer, intent(in) :: nfreq,lupri
  real(realk), intent(in) :: alpha(3,nfreq,3)
  integer :: i
  write(lupri,*) 
  write(lupri,*) 
  write(lupri,*) 
  write(lupri,'(1X,A)') '*************************************************************'
  write(lupri,'(1X,A)') '*          POLARIZABILITY TENSOR RESULTS (in a.u.)          *'
  write(lupri,'(1X,A)') '*************************************************************'
  write(lupri,*) 
  write(lupri,*)
  write(lupri,*) 
  write(lupri,*) 
  PrintFrequencyLoop: do i=1,nfreq

     write(lupri,'(1X,A,g12.5)')  'Frequency = ', alphainput%bfreq(i)
     write(lupri,*) '=================='
     write(lupri,*) 
     write(lupri,*) "                Ex               Ey               Ez"
     write(lupri,'(1X,A, 3g18.8)') "Ex    ", real(alpha(1,i,:))
     write(lupri,'(1X,A, 3g18.8)') "Ey    ", real(alpha(2,i,:))
     write(lupri,'(1X,A, 3g18.8)') "Ez    ", real(alpha(3,i,:))
     write(lupri,*) 
     write(lupri,'(1X,A,g18.8)') 'Isotropic polarizability = ', &
          & ( alpha(1,i,1) + alpha(2,i,2) + alpha(3,i,3) )/3E0_realk

     write(lupri,*) 
     write(lupri,*) 
     write(lupri,*) 
     write(lupri,*) 
     write(lupri,*) 
     
  end do PrintFrequencyLoop
  write(lupri,'(1X,A)') ' End of polarizability calculation'
end subroutine print_alpha


subroutine NMRshieldresponse_noOpenRSP(molcfg,F,D,S,NMRinput)
  implicit none
  type(rsp_molcfg), intent(inout) :: molcfg
  type(Matrix),intent(in) :: F(1),D(1),S
  type(NMRinputItem),intent(in) :: NMRinput
  !
  real(realk),pointer          :: NMST(:,:),expval(:,:)
  real(realk)                  :: Factor,eival(1),eivalkF(3)
  integer                      :: natoms,icoor,jcoor,k,lupri,nbast,luerr,n_rhs
  Character(len=4),allocatable :: atomName(:)
  real(realk)                  :: TS,TE
  type(Matrix)                 :: Dx(3),Fx(3),Sx(3),tempm1,RHS(3),GbDs(3),Xx(3)
!  type(Matrix),pointer :: ChandanMat(:)
  integer              :: ntrial,nrhs,nsol,nomega,nstart,NNZ,nnonZero
  character(len=1)        :: CHRXYZ(-3:3)
  logical :: Dsym 
  DATA CHRXYZ /'z','y','x',' ','X','Y','Z'/
  Factor=53.2513539566280 !1e6*alpha^2 

  nbast = D(1)%nrow
  lupri = molcfg%lupri
  luerr = lupri
  natoms = molcfg%natoms
  CALL LSTIMER('START ',TS,TE,LUPRI)

  WRITE(LUPRI,*) '=========================================================='
  WRITE(LUPRI,*) '      NUCLEAR MAGNETIC SHIELDING(NMS) TENSOR RESULTS   ST '
  WRITE(LUPRI,*) '=========================================================='

  !#############################################################################
  !##      Calc RHS of eq 70 JCP 115 page 10349                               ## 
  !##      Note that we have used the notation: FX = hX+GX(D)                 ##
  !##                                                                         ## 
  !##      Using First formula                                                ##
  !##                                                                         ## 
  !##       ! RHS = -P_anti(FxDS + FDSx + FD0xS + G(D0x)DS)                   ##
  !##                                                                         ## 
  !#############################################################################

  call mat_init(SX(1),nbast,nbast)
  call mat_init(SX(2),nbast,nbast)
  call mat_init(SX(3),nbast,nbast)                                     !# Matrices Allocated 3
  call II_get_magderivOverlap(Sx,molcfg%setting,lupri,luerr)

  !RHSX = FDSx
  call mat_init(tempm1,nbast,nbast)                                    !# Matrices Allocated 4
  call mat_mul(F(1),D(1),'n','n',1.0E0_realk,0.0E0_realk,tempm1)
  do icoor = 1,3 
     call mat_init(RHS(icoor),nbast,nbast)
     call mat_mul(tempm1,SX(icoor),'n','n',1.0E0_realk,0.0E0_realk,RHS(icoor))  !RHS = FDSx
  enddo                                                                !# Matrices Allocated 7

  !Generate D0X = -D*SX*D
  do icoor = 1,3 
     call mat_mul(SX(icoor),D(1),'n','n',1E0_realk,0.E0_realk,tempm1)     !tempm1 = SX*D
     call mat_free(SX(icoor))                    
     call mat_init(DX(icoor),nbast,nbast)        
     call mat_mul(D(1),tempm1,'n','n',-1.0E0_realk,0.E0_realk,DX(icoor))  !DX = -D*SX*D

  enddo

  do icoor = 1,3 
     call mat_mul(F(1),Dx(icoor),'n','n',1.0E0_realk,0.0E0_realk,tempm1)
     call mat_mul(tempm1,S,'n','n',1.0E0_realk,1.E0_realk,RHS(icoor))    !RHS = FDSx + FD0xS
  enddo
  call mat_free(tempm1) 


!  INFO
!  call mem_alloc(NMST,3*NATOMS,3)
!  !expval(3,NATOM,ndmat) X,Y,Z comp for each atom for each B derivate Density Matrix
!  call II_get_prop_expval(LUPRI,LUERR,molcfg%SETTING,NMST,Dx,3,3*NATOMS,'PSO    ')  
!  do icoor=1,3
!     do jcoor=1,3*natoms  ! magnetic moment koordinate
!        WRITE(lupri,*)'PURE D0b*hk NMST:',- 2*factor*NMST(jcoor,icoor)
!     enddo
!  enddo
!  call mem_dealloc(NMST)

  call mat_init(GbDs(1),nbast,nbast)
  call mat_init(GbDs(2),nbast,nbast)  
  call mat_init(GbDs(3),nbast,nbast)                                   !# Matrices Allocated 9 (DX,RHS,GbDs)

  ! Generate G(DX):  The 2-e contribution to sigma vector in RSP
  ! G(DX) = J(DX) + K(DX)
  IF(molcfg%setting%scheme%densfit.AND.NMRinput%CalcDFJcont)THEN 
     call di_GET_GbDs(lupri,luerr,DX,GbDs,3,molcfg%setting)
  ELSE
     call mat_zero(GbDs(1))
     call mat_zero(GbDs(2))
     call mat_zero(GbDs(3))
     !Only do the K part since the DX is anti Symmetric and J(DX)=0
     Dsym = .TRUE. !Dsym means SYM or ANTISYM 
     call II_get_exchange_mat(LUPRI,LUERR,molcfg%SETTING,DX,3,Dsym,GbDs)
  ENDIF

  !RHSX = G(D0X)DS
  call mat_init(tempm1,nbast,nbast)                                    !# Matrices Allocated 10 (DX,RHS,GbDs,tempm1)
  call mat_mul(D(1),S,'n','n',1.0E0_realk,0.0E0_realk,tempm1)
  do icoor = 1,3 
     call mat_mul(GbDs(icoor),tempm1,'n','n',1.0E0_realk,1.0E0_realk,RHS(icoor))
  enddo
  call mat_free(tempm1)

  IF(molcfg%setting%do_dft)THEN
     ! Generate G(DX):  The xc cont to the linear response
     ! Gxc(DX)
     call II_get_xc_linrsp(lupri,luerr,molcfg%setting,nbast,DX,D(1),GbDs,3) 
     ! RHSX = Gxc(D0X)DS
     call mat_init(tempm1,nbast,nbast)
     call mat_mul(D(1),S,'n','n',1.0E0_realk,0.0E0_realk,tempm1)
     do icoor = 1,3 
        call mat_mul(GbDs(icoor),tempm1,'n','n',1.0E0_realk,1.0E0_realk,RHS(icoor))
     enddo
     call mat_free(tempm1)
  ENDIF

  !  Calculate the one electron Magnetic derivative Fock matrix contribution (dh/dBX) to RHS
  call II_get_prop(LUPRI,LUERR,molcfg%SETTING,GbDs,3,'MAGMOM ')
  ! [dh/dBX,S]_D) 
  call mat_init(tempm1,nbast,nbast)
  call mat_mul(D(1),S,'n','n',1.0E0_realk,0.0E0_realk,tempm1)
  do icoor = 1,3 
     call mat_mul(GbDs(icoor),tempm1,'n','n',1.0E0_realk,1.0E0_realk,RHS(icoor))
  enddo
  call mat_free(tempm1)

  !Calculate the two electron Magnetic derivative Coulomb matrix contribution to RHS
  call II_get_magderivJ(LUPRI,LUERR,molcfg%SETTING,nbast,D,GbDs)

  ![JX,S]_D) 
  call mat_init(tempm1,nbast,nbast)
  call mat_mul(D(1),S,'n','n',1.0E0_realk,0.0E0_realk,tempm1)
  do icoor = 1,3            
     call mat_mul(GbDs(icoor),tempm1,'n','n',1.0E0_realk,1.0E0_realk,RHS(icoor))
  enddo
  call mat_free(tempm1)
  !Calculate the two electron Magnetic derivative Exchange matrix contribution to RHS
  call mat_zero(GbDs(1))
  call mat_zero(GbDs(2))
  call mat_zero(GbDs(3))
  call II_get_magderivK(LUPRI,LUERR,molcfg%SETTING,nbast,D,GbDs)
  ! [KX,S]_D) 
  call mat_init(tempm1,nbast,nbast)
  call mat_mul(D(1),S,'n','n',1.0E0_realk,0.0E0_realk,tempm1)
  do icoor = 1,3 
     call mat_mul(GbDs(icoor),tempm1,'n','n',1.0E0_realk,1.0E0_realk,RHS(icoor))
  enddo
  call mat_free(tempm1)

  if(molcfg%setting%do_dft)then
     !  Adding DFT contribution to G^x(D)  
     call II_get_xc_magderiv_kohnsham_mat(LUPRI,LUERR,molcfg%SETTING,nbast,D(1),GbDs)
     ! [FxcX,S]_D) 
     call mat_init(tempm1,nbast,nbast)
     call mat_mul(D(1),S,'n','n',1.0E0_realk,0.0E0_realk,tempm1)
     do icoor = 1,3 
        call mat_mul(GbDs(icoor),tempm1,'n','n',1.0E0_realk,1.0E0_realk,RHS(icoor))
     enddo
     call mat_free(tempm1)
  endif

  call mat_free(GbDs(1))
  call mat_free(GbDs(2))
  call mat_free(GbDs(3))                                        !# Matrices Allocated 6 (DX,RHS)

  do icoor = 1,3 
     call mat_scal(-1.0d0,RHS(icoor))
     call util_get_symm_part(RHS(icoor)) !Eq. 60 in the paper
  enddo

  !#############################################################################
  !##      Solve K([D,Xa]s) = RHS is now ready                                ## 
  !##      Solve to get Da=[D,Xa]_S + D0^a --> Xa (Eq. 70)                    ##
  !## We can use the RSP solver, since K([D,Xa]s) = sigma = -1/2 * E[2]Xa     ##
  !#############################################################################
  IF(NMRinput%SolveNMRResponseSimultan)THEN
     nnonZero = 0
     eivalkF=0.0E0_realk
     do icoor=1,3
        call mat_init(Xx(icoor),nbast,nbast)                           
        call util_scriptPx('T',D(1),S,RHS(icoor))
        if ( mat_dotproduct(RHS(icoor),RHS(icoor))>1.0d-10) then 
           nnonZero = nnonZero + 1
        else
           print*,'WARNING RHS(icoor=',icoor,') = Zero '
        endif
        if (molcfg%solver%info_rsp_sparsity) then
           call mat_report_sparsity(RHS(icoor),'NMRshield RHS',nnz,lupri)
           Write(lupri,'(A,I3,A,I9)')'RHS(',icoor,') NNZ=',NNZ
        endif
     enddo
     IF(nnonZero .EQ. 0)THEN
        !All RHS = 0 
        write(lupri,*) 'WARNING: All RHS norms are less than threshold'
        write(lupri,*) 'LIN RSP equations NOT solved for these RHS    '
        do icoor=1,3
           call mat_zero(Xx(icoor))
        enddo
     ELSE
        ntrial = 3 !# of trial vectors in a given iteration (number of RHS)
        nrhs = 3   !# of RHS only relevant for linear equations (lineq_x = TRUE)
        nsol = 3   !# of solution (output) vectors
        nomega = 3 !If lineq_x, number of laser freqs (input)
        !Otherwise number of excitation energies (output) 
        nstart = 3 !Number of start vectors. Only relevant for eigenvalue problem
        !ntrial and nstart seem to be obsolete 
        call rsp_init(ntrial,nrhs,nsol,nomega,nstart)
        call rsp_solver(molcfg,D(1),S,F(1),.true.,nrhs,RHS,eivalkF,Xx)
     ENDIF
     do icoor = 1,3         
        call mat_free(RHS(icoor))
     enddo
     call mat_init(tempm1,nbast,nbast)
     do icoor = 1,3         
        call ABCcommutator(nbast,D(1),Xx(icoor),S,tempm1)
        call mat_free(Xx(icoor))
        call mat_daxpy(-4.0d0,tempm1,Dx(icoor))
     enddo
     call mat_free(tempm1)
  ELSE
     do icoor = 1,3         
        eival(1)=0.0E0_realk
        write(lupri,*)'Calling rsp solver for Xa  '
        call mat_init(Xx(1),nbast,nbast)                            !# Matrices Allocated 7 (DX,RHS,Xx)
        call util_scriptPx('T',D(1),S,RHS(icoor))
        if ( mat_dotproduct(RHS(icoor),RHS(icoor))>1.0d-10) then 
           
           ntrial = 1 !# of trial vectors in a given iteration (number of RHS)
           nrhs = 1   !# of RHS only relevant for linear equations (lineq_x = TRUE)
           nsol = 1   !# of solution (output) vectors
           nomega = 1 !If lineq_x, number of laser freqs (input)
           !Otherwise number of excitation energies (output) 
           nstart = 1 !Number of start vectors. Only relevant for eigenvalue problem
           !ntrial and nstart seem to be obsolete 
           call rsp_init(ntrial,nrhs,nsol,nomega,nstart)
           
           if (molcfg%solver%info_rsp_sparsity) then
              call mat_report_sparsity(RHS(icoor),'NMRshield RHS',nnz,lupri)
              Write(lupri,'(A,I3,A,I9)')'RHS(',icoor,') NNZ=',NNZ
           endif
           call rsp_solver(molcfg,D(1),S,F(1),.true.,nrhs,RHS(icoor:icoor),EIVAL,Xx)
        else
           write(lupri,*) 'WARNING: RHS norm is less than threshold'
           write(lupri,*) 'LIN RSP equations NOT solved for this RHS    '
           call mat_zero(Xx(1))
        end if
        call mat_free(RHS(icoor))
        
        !############################################################################
        !##      STEP 2: Make D^b=D_0^b+[D_0,X^b]_s                                ## 
        !############################################################################   
        !Generate [D_0,X^b]_s
        
        call mat_init(tempm1,nbast,nbast)
        call ABCcommutator(nbast,D(1),Xx(1),S,tempm1)
        call mat_free(Xx(1))
        call mat_daxpy(-4.0d0,tempm1,Dx(icoor))
        call mat_free(tempm1)

     enddo !B-field komponen
  ENDIF

!  call mem_alloc(NMST,3*NATOMS,3)
!  do icoor=1,3
!     !expval(3,NATOM,ndmat) X,Y,Z comp for each atom for each B derivate Density Matrix
!     call II_get_prop_expval(LUPRI,LUERR,molcfg%SETTING,NMST,GbDs,3,3*NATOMS,'PSO    ')  
!     do jcoor=1,3*natoms  ! magnetic moment koordinate
!        WRITE(lupri,*)'PURE [D,Xb]*hk NMST:',- 2*factor*NMST(jcoor,icoor)
!     enddo
!  enddo
!  call mem_dealloc(NMST)
!  call mat_free(GbDs(1))
!  call mat_free(GbDs(2))
!  call mat_free(GbDs(3))

  ! now all 3 DX is known and lies in Dx(1),Dx(2) and Dx(3) 
  



  !############################################################################
  !##      STEP 3: Make NMST = Tr D^b*h^k + Tr D*h^kb                        ## 
  !############################################################################

  write(lupri,*) '---------------------------------------------------------'
  write(lupri,*) 'NUCLEA MAGNETIC TENSOR                                   '
  write(lupri,*) '---------------------------------------------------------'


  !Now compute the nuclear magnetic shield tensor (ACCORDING TO EQ 83.)
  !NMST = tr D* h^kb + tr D^b*h^k +Tr D*h^bk
 
  !#############################################################################
  !##     Tr D^b*h^k
  !#############################################################################

  !h^k er det det samme som (.PSO) paramagnetic spin-orbit integrals se ref. 61
  !jcp 96:6120, 1992 (PSO abc )

  call mem_alloc(NMST,3*NATOMS,3)
  !expval(3,NATOM,ndmat) X,Y,Z comp for each atom for each B derivate Density Matrix
  call II_get_prop_expval(LUPRI,LUERR,molcfg%SETTING,NMST,Dx,3,3*NATOMS,'PSO    ')  
  do icoor=1,3
     call mat_free(DX(icoor))
  enddo
  IF(NMRinput%PRINTALL)THEN
     WRITE(lupri,*)'NMRPRINT PSO contribution (missing factor -2*53.2513539566280)'
     CALL LS_OUTPUT(NMST,1,3*NATOMS,1,3,3*NATOMS,3,1,lupri)
  ENDIF

  !#############################################################################
  !##      Tr D* h^kb
  !#############################################################################

  !expval(3,3*NATOM) (magnetic X,Y,Z, atomic moment X,Y,Z, for each Atom)
   call mem_alloc(expval,3,3*NATOMS)
   call II_get_prop_expval(LUPRI,LUERR,molcfg%SETTING,expval,D,1,9*NATOMS,'NST    ')
   IF(NMRinput%PRINTALL)THEN
      WRITE(lupri,*)'NMRPRINT NST contribution (missing factor 2*53.2513539566280)'
      CALL LS_OUTPUT(EXPVAL,1,3*NATOMS,1,3,3*NATOMS,3,1,lupri)
   ENDIF

  do icoor=1,3
     do jcoor=1,3*natoms  ! magnetic moment koordinate
!        WRITE(lupri,*)'NMST:',- 2*factor*NMST(jcoor,icoor), 2*factor*expval(icoor,jcoor),'=',&
!             & 2*factor*(- NMST(jcoor,icoor) + expval(icoor,jcoor))
        NMST(jcoor,icoor) = 2*factor*(- NMST(jcoor,icoor) +expval(icoor,jcoor))
     enddo
  enddo

   IF(NMRinput%PRINTALL)THEN
      WRITE(lupri,*)'NMRPRINT NST+PSO'
      CALL LS_OUTPUT(NMST,1,3*NATOMS,1,3,3*NATOMS,3,1,lupri)
   ENDIF

  call mem_dealloc(expval)

  allocate(atomname(natoms))    
  do jcoor=1,natoms  
     atomname(jcoor)=molcfg%setting%molecule(1)%p%ATOM(jcoor)%Name
  enddo

  WRITE(LUPRI,*) " Total shielding tensor"

  do jcoor=1,natoms  
     WRITE (LUPRI,'(20X,3(A,13X),/)') 'Bx', 'By', 'Bz'
     WRITE (LUPRI,'(2X,A8,3F15.8)')  atomname(jcoor)//CHRXYZ(1),(NMST(3*jCOOR-2,K),K=1,3)
     WRITE (LUPRI,'(2X,A8,3F15.8)')  atomname(jcoor)//CHRXYZ(2),(NMST(3*jCOOR-1,K),K=1,3)
     WRITE (LUPRI,'(2X,A8,3F15.8)')  atomname(jcoor)//CHRXYZ(3),(NMST(3*jCOOR,K),K=1,3)
  enddo

  WRITE(LUPRI,*) "      Absolute chemical shift"
  WRITE(LUPRI,'(A,I12)') "number of atoms:",natoms
  do jcoor=1,natoms  
   WRITE (LUPRI,'(2X,A8,f15.8,A8)')  atomname(jcoor), &
        & 1.0E0_realk/3.0E0_realk*(NMST(3*jCOOR-2,1)+NMST(3*jCOOR-1,2)+NMST(3*jCOOR,3))
  enddo
  deallocate(atomname)
  call mem_dealloc(NMST)
  WRITE(LUPRI,*) " Done with shielding tensor calculation"

end subroutine NMRshieldresponse_noOpenRSP

subroutine GetXfromRHS(molcfg,RHS,Dx,D,S,F,lupri)
  implicit none
  type(rsp_molcfg), intent(inout) :: molcfg
  integer :: lupri
  type(matrix),intent(in) :: D(1),S,F(1)
  type(matrix),intent(inout) :: RHS(3)
  type(matrix),intent(inout) :: Dx(3)
  !
  real(realk) :: eival(1)    
  type(matrix) :: Xx(1),tempm1
  integer :: ntrial,nrhs,nsol,nomega,nstart,icoor,nbast
  nbast = S%nrow
  do icoor = 1,3
     call mat_zero(DX(icoor))
     call mat_scal(-1.0d0,RHS(icoor))
     call util_get_symm_part(RHS(icoor)) !Eq. 60 in the paper
  enddo
  
  !#############################################################################
  !##      Solve K([D,Xa]s) = RHS is now ready                                ## 
  !##      Solve to get Da=[D,Xa]_S + D0^a --> Xa (Eq. 70)                    ##
  !## We can use the RSP solver, since K([D,Xa]s) = sigma = -1/2 * E[2]Xa     ##
  !#############################################################################
  !FIXME try to solve response equations for more RHS at a time
  do icoor = 1,3 
     
     eival(1)=0.0E0_realk
     write(lupri,*)'Calling rsp solver for Xa  '
     call mat_init(Xx(1),nbast,nbast)                            !# Matrices Allocated 7 (DX,RHS,Xx)
     call util_scriptPx('T',D(1),S,RHS(icoor))
     if ( mat_dotproduct(RHS(icoor),RHS(icoor))>1.0d-10) then 
        ntrial = 1 !# of trial vectors in a given iteration (number of RHS)
        nrhs = 1   !# of RHS only relevant for linear equations (lineq_x = TRUE)
        nsol = 1   !# of solution (output) vectors
        nomega = 1 !If lineq_x, number of laser freqs (input)
        !Otherwise number of excitation energies (output) 
        nstart = 1 !Number of start vectors. Only relevant for eigenvalue problem
        !ntrial and nstart seem to be obsolete 
        call rsp_init(ntrial,nrhs,nsol,nomega,nstart)
        call rsp_solver(molcfg,D(1),S,F(1),.true.,nrhs,RHS(icoor:icoor),EIVAL,Xx)
     else
        write(lupri,*) 'WARNING: RHS norm is less than threshold'
        write(lupri,*) 'LIN RSP equations NOT solved for this RHS    '
        call mat_zero(Xx(1))
     end if
     
     !############################################################################
     !##      STEP 2: Make D^b=D_0^b+[D_0,X^b]_s                                ## 
     !############################################################################   
     !Generate [D_0,X^b]_s
     
     call mat_init(tempm1,nbast,nbast)
     call ABCcommutator(nbast,D(1),Xx(1),S,tempm1)
     call mat_free(Xx(1))
     call mat_daxpy(-4.0d0,tempm1,Dx(icoor))
     call mat_free(tempm1)
     call mat_zero(RHS(icoor))
  enddo
end subroutine GetXfromRHS


end module response_noOpenRSP_module
