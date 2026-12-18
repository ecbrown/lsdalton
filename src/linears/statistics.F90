!> @file
!> Contains SCF statistics module.

!> \brief Statistics for SCF optimization.
!> \author L. Thogersen. Documented by S. Host.
!> \date 2003
MODULE scf_stats
   !FIXME:       Without the stat_tab information, the computation crashes
   use opttype
   use ls_energy_terms, only: et_freeze
#ifdef HAS_PCMSOLVER
   use pcm_scf, only: get_pcm_energy
   use pcm_config
#endif
   public
   private :: scf_stats_print_table_header,stat_ao_grad,stat_oao_grad,et_freeze!,scf_stats_print_table !Stinne comment
   ! we do not try to collect data from more than 100 iterations.
   !INTEGER, PARAMETER :: max_iterations = 100
   INTEGER,parameter :: trilevel_max_linscf_iterations=100
   !> Current SCF iteration   
   INTEGER,save :: stat_current_iteration
   !> Table for info about SCF iterations
   real(realk),dimension(:,:),pointer,save :: stat_tab
   !> Table for AO and OAO gradient norms for each SCF iteration
   real(realk),dimension(:,:),pointer,save :: stat_gradnorm
   !> SCF energy for each SCF iteration
   real(realk),dimension(:),pointer,save   :: stat_energy
   integer,parameter :: stat_ao_grad=2,stat_oao_grad=1
   contains

   !> \brief Initialize statistics tables.
   !> \author L. Thogersen
   !> \date 2003
   subroutine scf_stats_init(opt)
      implicit none
      !> Contains general settings for SCF optimization
      type(OptItem), intent(in) :: opt
      integer :: maxit,i,j

      maxit = MAX(trilevel_max_linscf_iterations,opt%cfg_max_linscf_iterations)

      NULLIFY(stat_tab,stat_gradnorm,stat_energy)
      ALLOCATE(stat_tab(0:maxit+1,11),stat_gradnorm(0:maxit+1,2),stat_energy(0:maxit+1))
      stat_energy = 0.0E0_realk
      do j = 1,11
        do i = 0,maxit+1
          stat_tab(i,j) = 0.0E0_realk
        enddo
      enddo

      do i = 0, maxit+1
         stat_gradnorm(i,1) = 0.0E0_realk
         stat_gradnorm(i,2) = 0.0E0_realk
      enddo
   end subroutine scf_stats_init

   !> \brief For debug. When doing ARH (in OAO basis), use this routine to print also AO gradient norm.
   !> \author S. Host
   !> \date February 2010
!!$   subroutine scf_stats_ao_gradnorm(iteration,gradnrm)
!!$      implicit none
!!$      !> Current SCF iteration
!!$      integer, intent(in) :: iteration
!!$      !> Gradient norm in AO basis
!!$      real(realk), intent(in) :: gradnrm
!!$
!!$      stat_current_iteration = iteration
!!$      stat_gradnorm(stat_current_iteration,stat_ao_grad) = gradnrm
!!$   end subroutine scf_stats_ao_gradnorm

   !> \brief Fills statistics tables for current SCF iteration. 
   !> \author L. Thogersen
   !> \date 2003
   subroutine scf_stats_update(iteration,gradnrm,E,opt)
      implicit none
      !> Current SCF iteration
      integer, intent(in) :: iteration
      !> Current SCF AO gradient norm
      real(realk), intent(in) :: gradnrm
      !> Current SCF energy
      real(realk), intent(in) :: E
      !> Contains general settings for SCF optimization
      type(optItem), intent(in) :: opt     
      integer :: j

      stat_current_iteration = iteration
      stat_energy(stat_current_iteration) = E
      IF(opt%cfg_oao_gradnrm)THEN
         stat_gradnorm(stat_current_iteration,stat_oao_grad) = gradnrm
      ELSE
         stat_gradnorm(stat_current_iteration,stat_ao_grad) = gradnrm
      ENDIF
      stat_tab(stat_current_iteration,1) = E
      if (iteration > 1) then
        stat_tab(iteration,2) = stat_tab(iteration,1)-stat_tab(iteration-1,1)
        call scf_stats_print_table(opt,iteration)
      else
        call scf_stats_print_table_header(opt)
        call scf_stats_print_table(opt,iteration)
!        if (opt%do_trustregion) then
!           call scf_stats_trustradius_header(opt%lupri)
!        endif
      endif
   end subroutine scf_stats_update

   !> \brief Print the header for the statistics table.
   !> \author L. Thogersen
   !> \date 2003
   subroutine scf_stats_print_table_header(opt)
      implicit none
      !> Contains general settings for SCF optimization
      type(optItem), intent(in) :: opt
      character(len=3) :: ItString
      character(len=4) :: ExString
      character(len=5) :: ASTRING
      character(len=6) :: EString,RHinfoString
      character(len=7) :: dEString,RHstring
      character(len=12) :: gradstringOAO,gradstringAO
      ItString = ' it'
      Estring  = 'E(SCF)'
      dEstring = 'dE(SCF)'
      exstring = 'exit'
      astring  = 'alpha'
      RHstring = 'RHshift'
      RHinfoString = 'RHinfo'
      gradstringOAO = 'OAO gradient'
      gradstringAO  = ' AO gradient'
      if (opt%cfg_density_method == opt%cfg_f2d_arh) then
        WRITE(*,'(4X,A)')"*********************************************************************************"
        WRITE(opt%LUPRI,'(4X,A)')"******************************************************************************** ###"
        IF(opt%cfg_oao_gradnrm)THEN
           WRITE(*,'(4X,A3,12X,A6,10X,A7,4X,A4,8X,A5,1X,A7,1X,A12)')&
                & ItString,Estring,dEstring,exstring,astring,RHstring,gradstringOAO
           WRITE(opt%LUPRI,'(4X,A3,12X,A6,10X,A7,4X,A4,8X,A5,1X,A7,1X,A12,A)')&
                & ItString,Estring,dEstring,exstring,astring,RHstring,gradstringOAO,' ###'
        ELSE
           WRITE(*,'(4X,A3,12X,A6,10X,A7,4X,A4,8X,A5,1X,A7,1X,A12,A)')&
                & ItString,Estring,dEstring,exstring,astring,RHstring,gradstringAO
           WRITE(opt%LUPRI,'(4X,A3,12X,A6,10X,A7,4X,A4,8X,A5,1X,A7,1X,A12,A)')&
                & ItString,Estring,dEstring,exstring,astring,RHstring,gradstringAO,' ###'
        ENDIF
        WRITE(*,'(4X,A)')"*********************************************************************************"        
        WRITE(opt%LUPRI,'(4X,A)')"******************************************************************************** ###"
      else
        WRITE(*,'(4X,A)')"*********************************************************************************"
        WRITE(opt%LUPRI,'(4X,A)')"*********************************************************************************** ###"
        IF(opt%cfg_oao_gradnrm)THEN
           WRITE(*,'(4X,A3,12X,A6,10X,A7,4X,A4,8X,A5,1X,A7,7X,A6,1X,A12)')&
                & ItString,Estring,dEstring,exstring,astring,RHstring,RHinfoString,gradstringOAO
           WRITE(opt%LUPRI,'(4X,A3,12X,A6,10X,A7,4X,A4,8X,A5,1X,A7,7X,A6,1X,A12,A)')&
                & ItString,Estring,dEstring,exstring,astring,RHstring,RHinfoString,gradstringOAO,' ###'
        ELSE
           WRITE(*,'(4X,A3,12X,A6,10X,A7,4X,A4,8X,A5,1X,A7,7X,A6,1X,A12)')&
                & ItString,Estring,dEstring,exstring,astring,RHstring,RHinfoString,gradstringAO
           WRITE(opt%LUPRI,'(4X,A3,12X,A6,10X,A7,4X,A4,8X,A5,1X,A7,7X,A6,1X,A12,A)')&
                & ItString,Estring,dEstring,exstring,astring,RHstring,RHinfoString,gradstringAO,' ###'
        ENDIF
        WRITE(*,'(4X,A)')"*********************************************************************************"
        WRITE(opt%LUPRI,'(4X,A)')"*********************************************************************************** ###"
      endif
   end subroutine scf_stats_print_table_header

   !> \brief Print the header for trust-radius info (for ARH and 2nd order optimization only).
   !> \author S. Host
   !> \date 2007
   subroutine scf_stats_trustradius_header(lupri)
      implicit none
      !> Logical unit number for output file.
      integer,intent(in) :: lupri

        WRITE(LUPRI,'("***********************************************************************************************%%%")')
        WRITE(LUPRI,'(" Trust Radius   Max element     Norm     RHshift       Ratio  Dpar/Dtot  Ndens(FIFO)    SCF it %%%")')
        WRITE(LUPRI,'("***********************************************************************************************%%%")')

   end subroutine scf_stats_trustradius_header

   !> \brief Print the header for ARH debug info.
   !> \author S. Host
   !> \date 2007
   subroutine scf_stats_arh_header(lupri)
      implicit none
      !> Logical unit number for output file.
      integer,intent(in) :: lupri
                                                                                                                         
        WRITE(LUPRI,'("**********************************************************************///")')
        WRITE(LUPRI,'(" SCF it  GapDiag     GapIter   RedspLowEig  OnestEival  HessianEival  ///")')
        WRITE(LUPRI,'("**********************************************************************///")')
   end subroutine scf_stats_arh_header

   !> \brief Print the statistics info for given iteration.
   !> \author L. Thogersen
   !> \date 2003
   subroutine scf_stats_print_table(opt,iteration)
      implicit none
      !> Contains general settings for SCF optimization
      type(optItem), intent(in) :: opt
      !> Print statistics for this iteration
      integer, intent(in) :: iteration
      integer :: j,igrad

      IF(opt%cfg_oao_gradnrm)THEN
         igrad = stat_oao_grad
      ELSE
         igrad = stat_ao_grad
      ENDIF
      if (opt%cfg_density_method == opt%cfg_f2d_arh) then
         print '(4X,i3,f18.10,f17.11,f8.2,f13.5,f8.2,1es13.3)', iteration,stat_tab(iteration,1),&
              &stat_tab(iteration,2),stat_tab(iteration,6),stat_tab(iteration,11),stat_tab(iteration,7),&
              &stat_gradnorm(iteration,igrad)
         WRITE(opt%LUPRI,'(4X,i3,f18.10,f17.11,f8.2,f13.5,f8.2,1es13.3," ###")') iteration,stat_tab(iteration,1),&
              &stat_tab(iteration,2),stat_tab(iteration,6),stat_tab(iteration,11),stat_tab(iteration,7),&
              &stat_gradnorm(iteration,igrad)
      else
         print '(4X,i3,f18.10,f17.11,f8.2,f13.5,f8.2,f13.7,es13.3)', iteration,stat_tab(iteration,1),&
              &stat_tab(iteration,2),stat_tab(iteration,6),stat_tab(iteration,11),(stat_tab(iteration,j),j=7,8),&
              &stat_gradnorm(iteration,igrad)
         WRITE(opt%LUPRI,'(4X,i3,f18.10,f17.11,f8.2,f13.5,f8.2,f13.7,es13.3," ###")') iteration,stat_tab(iteration,1),&
              &stat_tab(iteration,2),stat_tab(iteration,6),stat_tab(iteration,11),(stat_tab(iteration,j),j=7,8),&
              &stat_gradnorm(iteration,igrad)
      endif
      !  print '(i3,f18.10,f17.11,f8.2,f13.5,f8.2,f13.7,e12.2)', iteration-1,stat_tab(iteration-1,1),&
      !       &stat_tab(iteration-1,2),stat_tab(iteration-1,6),stat_tab(iteration-1,11),(stat_tab(iteration-1,j),j=7,8),&
      !       &stat_gradnorm(iteration-1)
      !  WRITE(LUPRI,'(4X,i3,f18.10,f17.11,f8.2,f13.5,f8.2,f13.7,e12.2,"  ###")') iteration-1,stat_tab(iteration-1,1),&
      !       &stat_tab(iteration-1,2),stat_tab(iteration-1,6),stat_tab(iteration-1,11),(stat_tab(iteration-1,j),j=7,8),&
      !       &stat_gradnorm(iteration-1)
   end subroutine scf_stats_print_table

   !> \brief Print all statistics info after SCF optimization is finished.
   !> \author L. Thogersen
   !> \date 2003
   subroutine scf_stats_end_print(opt)
      implicit none
      !> Contains general settings for SCF optimization
      type(optItem), intent(in)  :: opt
      integer :: i,j,igrad
      real(realk) :: Epcm

      if (stat_current_iteration>=opt%cfg_max_linscf_iterations) then
         stat_current_iteration = opt%cfg_max_linscf_iterations
      endif

      WRITE(opt%LUPRI,*)
      WRITE(opt%LUPRI,'(4X,A)')'********************************************************'
      WRITE(opt%LUPRI,'(4X,A)')' it       dE(HF)          exit   RHshift    RHinfo '
      WRITE(opt%LUPRI,'(4X,A)')'********************************************************'
      do i=1,stat_current_iteration
         WRITE(opt%LUPRI,"(4X,i3,f17.11,2f10.4,f13.7)") i,stat_tab(i,2),(stat_tab(i,j),j=6,8)
      enddo

      IF(opt%cfg_oao_gradnrm)THEN
         igrad = stat_oao_grad
      ELSE
         igrad = stat_ao_grad
      ENDIF

      WRITE(opt%LUPRI,*)
      WRITE(opt%LUPRI,'(4X,A)')'======================================================================'
      WRITE(opt%LUPRI,'(4X,A)')'                   LINSCF ITERATIONS:'
      IF(opt%cfg_oao_gradnrm)THEN
         WRITE(opt%LUPRI,'(4X,A)')'  It.nr.               Energy                 OAO Gradient norm'
      ELSE
         WRITE(opt%LUPRI,'(4X,A)')'  It.nr.               Energy                 AO Gradient norm'
      ENDIF
      WRITE(opt%LUPRI,'(4X,A)')'======================================================================'
      IF(stat_energy(0).LT.-1.0E-16_realk)THEN
         WRITE(opt%LUPRI,'(4X,2x,A5,3x,f30.20,5x,d22.15)') 'Atoms',stat_energy(0),stat_gradnorm(0,igrad)
      ENDIF
      do i=1,stat_current_iteration
         WRITE(opt%LUPRI,'(4X,2x,i3,5x,f30.20,5x,d22.15)') i,stat_energy(i),stat_gradnorm(i,igrad)
      enddo
      WRITE(opt%LUPRI,*)
      if (stat_current_iteration < opt%cfg_max_linscf_iterations) then
        WRITE(opt%LUPRI,'(4X,A)')"      SCF converged !!!! "
        print*,"      SCF converged !!!! "
        !if (cfg_reduced_conv_scf) then
        !    write (lupri,*) 'NOTE: SCF converged to only', cfg_convergence_threshold
        !    write (lupri,*) 'because this is all that can be obtained within numerical accuracy'
        !    write (lupri,*) '(reduced Hessian is only symmetrical to this accuracy).'
        !endif
      else
         if(opt%cfg_max_linscf_iterations.EQ.1)THEN
            WRITE(opt%LUPRI,'(4X,A,i3,A)')"      SCF has failed to converge in ",stat_current_iteration," iterations"
         elseif(.not. opt%opt_quit)THEN
            WRITE(opt%LUPRI,'(4X,A,i3,A)')"      SCF has failed to converge in ",stat_current_iteration," iterations"
         ELSE
            WRITE(opt%LUPRI,'(4X,A,i3,A)')"      SCF has failed to converge in ",stat_current_iteration," iterations"
            IF(opt%optlevel.EQ.2)THEN
               ! The SCF failed to converge at the second level in the Trilevel scheme. 
               ! move dens.restart file to vdens.restart, otherwise the restart option 
               ! will not work
#ifdef SYS_AIX
               call rename('dens.restart\0','vdens.restart\0')
#else
               call rename('dens.restart','vdens.restart')
#endif
            ENDIF
            CALL lsQUIT('Computation terminated - convergence NOT obtained!!!!',opt%lupri)
         ENDIF
      endif
      WRITE(opt%LUPRI,'(4X,A)')"         >>> Final SCF results from LSDALTON <<<"
      WRITE(opt%LUPRI,*)
      WRITE(opt%LUPRI,*) 
      if (opt%calctype == opt%dftcalc) then
         WRITE(opt%LUPRI,'(4X,A,f24.12)')"      Final DFT energy:              ", stat_energy(stat_current_iteration)
      else if (opt%calctype == opt%hfcalc) then
         WRITE(opt%LUPRI,'(4X,A,f24.12)')"      Final HF energy:               ", stat_energy(stat_current_iteration)
      else
         call lsquit('Calculation type has not been set',opt%lupri)
      endif
      Epcm = 0.0_realk
#ifdef HAS_PCMSOLVER
      if (pcm_cfg%do_pcm) then
         Epcm = get_pcm_energy()
         WRITE(opt%LUPRI,'(4X,A,f24.12)')"      PCM polarization energy:       ",Epcm 
      endif
#endif  
      WRITE(opt%LUPRI,'(4X,A,f24.12)')"      Nuclear repulsion:             ",opt%potnuc                                          
      WRITE(opt%LUPRI,'(4X,A,f24.12)')"      Electronic energy:             ",stat_energy(stat_current_iteration)-opt%potnuc-Epcm
      WRITE(opt%LUPRI,*)

      ! Keep the terms of this final energy for the AIM export (ls_energy_terms).
      call et_freeze(stat_energy(stat_current_iteration), stat_current_iteration < opt%cfg_max_linscf_iterations)

   end subroutine scf_stats_end_print

   !> \brief Deallocate statistics tables.
   !> \author L. Thogersen
   !> \date 2003
   subroutine scf_stats_shutdown()

     DEALLOCATE(stat_tab,stat_gradnorm,stat_energy)
     NULLIFY(stat_tab,stat_gradnorm,stat_energy)
   end subroutine scf_stats_shutdown

END MODULE scf_stats

