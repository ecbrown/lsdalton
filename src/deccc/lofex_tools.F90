!> @file
!> collection of lofex specific routines
!> \author Pablo Baudin

module lofex_tools

   use fundamental
   use lsparameters
   use precision
   use typedeftype
   use dec_typedef_module
   use configurationType

   use files
   use memory_handling
   use matrix_module
   use matrix_operations
   use plt_driver_module
   use optimlocMOD, only: optimloc
   use tensor_interface_module
   use IntegralInterfaceMOD
   use II_XC_interfaceModule
   use dft_typetype
#ifdef VAR_MPI
  use infpar_module
  use lsmpi_param
  use lsparameters
  use lsmpi_Bcast
  use decmpi_module
#endif


   ! DEC DEPENDENCIES (within deccc directory) 
   ! *****************************************
   use dec_fragment_utils
   use dec_tools_module
   use orbital_operations

   public :: setup_lofex_data
   public :: free_lofex_data
   public :: write_lofex_data
   public :: read_lofex_data
   public :: lofex_update_wall_time
   public :: cc_response_get_tdscf_start_guess
   public :: lofex_get_starting_guess
   public :: lofex_transform_previous_roots
   public :: lofex_generate_mixed_orbital_space
   public :: lofex_final_print
   public :: lofex_append_new_root_to_file
   public :: lofex_init_orbital_space
   public :: lofex_set_orbital_space1
   public :: lofex_set_orbital_space2
   public :: lofex_write_singles_amplitudes
   public :: lofex_driver_mpi
   public :: lofex_setup_ccs_full_strength
   public :: get_lofex_cc_nto_list
   public :: lofex_set_orbital_nto_eigenvalue,lofex_get_ntos
   public :: lofex_get_MO_excitation_vector
   public :: get_CIS_coeff_for_CC_vector
   public :: lofex_write_cc_vector_ao
   public :: lofex_build_inv_overlap_matrix
   public :: lofex_project_out_previous_roots
   public :: project_out_previous_states_full
   public :: cisdp_nto_list
   public :: contravariant_transfo, generate_ccs_lmo_space_for_cisdp_ntos

   private

contains

!> \brief:  Set up the lofex data structure based on DECinfo
!> \author: Pablo Baudin
!> \date:   Jul. 2016
subroutine setup_lofex_data(lofex_data)
   implicit none
   type(lofex_item), intent(inout) :: lofex_data
   integer :: n,i,nCCS
   logical :: do_last_spectrum, no_last_step
   integer :: date(8)

   ! FIXME: This info is not really used right now, consider deleting
   lofex_data%nNTO_pairs = 0
   lofex_data%nocc = 0
   lofex_data%nvir = 0

   ! total wall time spent in lofex up to last check point (including restart)
   lofex_data%tot_time = 0.0_realk 
   ! initialize check point wall time
   call date_and_time(values=date)
   call ls_get_walltime(date,lofex_data%chk_time)

   n = DECinfo%ccresp%nexcit
   nCCS = DECinfo%ccresp%nexcitCCS
   lofex_data%nexc = n ! total number of excited states to consider
   lofex_data%iexc = 1 ! index of current state
   lofex_data%imacro = 1  ! current macro-iteration
   lofex_data%oldx = 0.0_realk ! old excitation energy used for convergence checks
   call mem_alloc(lofex_data%conv,n) ! convergence status of all states
   call mem_alloc(lofex_data%excit,n) ! excitation energy for all states at target level
   call mem_alloc(lofex_data%exc_guess,n) ! excitation energy for all states at start guess level
   call mem_alloc(lofex_data%exc_hf,n) ! excitation energy for all states at TDHF/CCS level
   call mem_alloc(lofex_data%osc_guess,n) ! oscillator strength for all states at start guess level
   call mem_alloc(lofex_data%osc_str,n) ! oscillator strength for all states
   call mem_alloc(lofex_data%overlap,n) ! overlap with start guess for all states
   call mem_alloc(lofex_data%coeff,nCCS,n) ! Coefficients when expanding in term of low-level states

   ! in some cases a last step after the XOS optimization is required
   ! last_step_done is thus true for a given state whenever the last step
   ! has already been done or if it is not required
   call mem_alloc(lofex_data%last_step_done,n) 

   ! The step where the XOS is converged for each state.
   ! For example, if the difference between the excitation energies 
   ! of the 3rd and 4th XOS calculations for the 1st excited state is below the LoFEx threshold, 
   ! then iter(1) = 3.
   ! iter is also updated for restart info before the state is converged
   call mem_alloc(lofex_data%iter,n) 

   do i=1,n
      lofex_data%conv(i) = .false.
      lofex_data%last_step_done(i) = .false.
      lofex_data%excit(i) = 0.0_realk
      lofex_data%exc_guess(i) = 0.0_realk
      lofex_data%exc_hf(i) = 0.0_realk
      lofex_data%osc_guess(i) = 0.0_realk
      lofex_data%osc_str(i) = 0.0_realk
      lofex_data%overlap(i) = 0.0_realk
      lofex_data%coeff(:,i) = 0.0_realk
      lofex_data%iter(i) = 0
   end do

   ! if the optimization model is the same as the target model
   ! and no spectrum calculation is required after the optimization
   ! then the "last step" is not required and we set last_step_done = true
   do_last_spectrum = DECinfo%ccresp%spectrum .and. (.not.DECinfo%lofex%force_spectrum)
   no_last_step = (DECinfo%ccmodel==DECinfo%lofex%xos_opt_model) .and. (.not. do_last_spectrum)
   if (no_last_step) then
      do i=1,n
         lofex_data%last_step_done(i) = .true.
      end do
   end if


end subroutine setup_lofex_data


!> \brief:  Free memory in lofex data structure
!> \author: Pablo Baudin
!> \date:   Jul. 20167
subroutine free_lofex_data(lofex_data)
   implicit none
   type(lofex_item), intent(inout) :: lofex_data

   call mem_dealloc(lofex_data%conv) 
   call mem_dealloc(lofex_data%last_step_done) 
   call mem_dealloc(lofex_data%excit) 
   call mem_dealloc(lofex_data%exc_guess) 
   call mem_dealloc(lofex_data%exc_hf) 
   call mem_dealloc(lofex_data%osc_guess) 
   call mem_dealloc(lofex_data%osc_str) 
   call mem_dealloc(lofex_data%overlap) 
   call mem_dealloc(lofex_data%coeff) 
   call mem_dealloc(lofex_data%iter) 

end subroutine free_lofex_data


!> \brief:  write lofex data structure to disk for restart
!> \author: Pablo Baudin
!> \date:   Sep. 2016
subroutine write_lofex_data(lofex_data)
   implicit none
   type(lofex_item), intent(inout) :: lofex_data
   integer :: funit, i
   character(40) :: filename

   ! updat lofex time info before writing to file
   call lofex_update_wall_time(lofex_data)

   ! to avoid stupid problems
   if (lofex_data%iexc>lofex_data%nexc) lofex_data%iexc=lofex_data%nexc

   funit = -1
   filename = "lofex_data.restart"
   call lsopen(funit,filename,'unknown','unformatted')

   rewind(funit)
   write(funit) int(lofex_data%nNTO_pairs, kind=long)
   write(funit) int(lofex_data%nocc, kind=long)
   write(funit) int(lofex_data%nvir, kind=long)
   write(funit) lofex_data%tot_time
                 
   write(funit) int(lofex_data%nexc, kind=long)
   write(funit) int(lofex_data%iexc, kind=long)
   write(funit) int(lofex_data%imacro, kind=long)
   do i=1,lofex_data%nexc
      write(funit) lofex_data%conv(i)
      write(funit) lofex_data%last_step_done(i)
      write(funit) lofex_data%excit(i)
      write(funit) lofex_data%exc_guess(i)
      write(funit) lofex_data%exc_hf(i)
      write(funit) lofex_data%osc_guess(i)
      write(funit) lofex_data%osc_str(i)
      write(funit) lofex_data%overlap(i)
      write(funit) lofex_data%coeff(:,i)
      write(funit) int(lofex_data%iter(i), kind=long)
   end do

   call lsclose(funit,'KEEP')

end subroutine write_lofex_data


!> \brief:  read lofex data structure from disk for restart
!
!  THIS ROUTINE NEEDS TO MATCH WITH write_lofex_data ABOVE !!!!
!
!> \author: Pablo Baudin
!> \date:   Sep. 2016
subroutine read_lofex_data(lofex_data)
   implicit none
   type(lofex_item), intent(inout) :: lofex_data
   integer :: funit, i, iexc
   character(40) :: filename
   logical :: file_exists
   real(realk) :: ttot

   funit = -1
   filename = "lofex_data.restart"
   inquire(file=filename,exist=file_exists)

   if (file_exists) then

      call lsopen(funit,filename,'unknown','unformatted')

      rewind(funit)
      call read_64bit_to_int(funit,lofex_data%nNTO_pairs)
      call read_64bit_to_int(funit,lofex_data%nocc)
      call read_64bit_to_int(funit,lofex_data%nvir)
      read(funit) ttot
      lofex_data%tot_time = lofex_data%tot_time + ttot

      call read_64bit_to_int(funit,lofex_data%nexc)
      if (lofex_data%nexc /= DECinfo%ccresp%nexcit) then
         call lsquit("Inconsistency in LoFEx data for restart!",DECinfo%output)
      end if

      call read_64bit_to_int(funit,lofex_data%iexc)
      call read_64bit_to_int(funit,lofex_data%imacro)

      do i=1,lofex_data%nexc
         read(funit) lofex_data%conv(i)
         read(funit) lofex_data%last_step_done(i)
         read(funit) lofex_data%excit(i)
         read(funit) lofex_data%exc_guess(i)
         read(funit) lofex_data%exc_hf(i)
         read(funit) lofex_data%osc_guess(i)
         read(funit) lofex_data%osc_str(i)
         read(funit) lofex_data%overlap(i)
         read(funit) lofex_data%coeff(:,i)
         call read_64bit_to_int(funit,lofex_data%iter(i))
      end do

      ! if the current state is already converged start with the next one
      iexc = lofex_data%iexc
      if ( lofex_data%conv(iexc) .and. lofex_data%last_step_done(iexc)) then 
         lofex_data%iexc = lofex_data%iexc + 1
      end if

      call lsclose(funit,'KEEP')

      ! printings
      write(DECinfo%output,'(/x,a)') "LOFEX: Restart information:"
      write(DECinfo%output,'(x,a,i4)') "LOFEX: Total number of states to compute  =",lofex_data%nexc
      write(DECinfo%output,'(x,a,i4)') "LOFEX: Number of remaining states         =",lofex_data%nexc-(lofex_data%iexc-1)
      write(DECinfo%output,'(x,a,f10.2)') "LOFEX: Time spent in previous runs (min.) =",lofex_data%tot_time/60.0_realk

   else
      write(DECinfo%output,*) 'Calculating lofex_data.restart from scratch...'

   end if


end subroutine read_lofex_data


!> \brief:  update total wall time information in lofex_data structure
!> \author: Pablo Baudin
!> \date:   Sep. 2016
subroutine lofex_update_wall_time(lofex_data)
   implicit none
   type(lofex_item), intent(inout) :: lofex_data
   real(realk) oldt
   integer :: date(8)

   ! save wall time at last check point
   oldt = lofex_data%chk_time

   ! get current wall time
   call date_and_time(values=date)
   call ls_get_walltime(date,lofex_data%chk_time)

   ! update total wall time in lofex
   lofex_data%tot_time = lofex_data%tot_time + (lofex_data%chk_time - oldt)

end subroutine lofex_update_wall_time


subroutine lofex_setup_ccs_full_strength(lofex_data)
   implicit none
   type(lofex_item), intent(inout) :: lofex_data
   integer :: funit, i, ii, nexc
   character(40) :: filename
   logical :: file_exists

   funit = -1
   filename = "oscillator_strengths.ccs"
   inquire(file=filename,exist=file_exists)

   if (file_exists) then
      call lsopen(funit,filename,'unknown','unformatted')

      rewind(funit)
      call read_64bit_to_int(funit,nexc)
      do i=1,nexc
         call read_64bit_to_int(funit,ii)
         if (ii/=i) call lsquit("problem in lofex_setup_ccs_full_strength",DECinfo%output)
         read(funit) lofex_data%osc_guess(i)
      end do
      call lsclose(funit,'DELETE')

   else
      call lsquit("problem in lofex_setup_ccs_full_strength 2",DECinfo%output)
   end if

end subroutine lofex_setup_ccs_full_strength

!> \brief:  Read TDSCF excitation vectors from disk in AO basis,
!           transform to MO basis and put on disk for starting guess.
!
!> \author: Pablo Baudin
!> \date:   Apr. 2016
subroutine cc_response_get_tdscf_start_guess(mol,lsit)

   implicit none

   !> full molecule info
   type(fullmolecule), intent(inout) :: mol
   !> LS item info
   type(lsitem), intent(inout) :: lsit

   ! local variables
   real(realk), pointer :: S(:,:), C(:,:), vector(:,:)
   real(realk) :: energy
   integer :: nb, nm, no, nv, nexc, funit, ix, job, i, j
   logical :: file_exists
   character(40) :: filename

   ! check that scf_rsp_eigenvecs_ao.restart file is on disk
   ! -------------------------------------------------------
   inquire(file="scf_rsp_eigenvecs_ao.restart",exist=file_exists)
   if (.not.file_exists) then
      write(DECinfo%output,*) "CC excit: No starting guess from file"
      return
   else
      write(DECinfo%output,*) "CC excit: Starting guess read from scf_rsp_eigenvecs_ao.restart"
   end if
   job = 2


   ! get dimensions
   nb = mol%nbasis
   nv = mol%nvirt

   ! get AO overlap
   call mem_alloc(S,nb,nb)
   call II_get_mixed_overlap_full(DECinfo%output,DECinfo%output,lsit%setting,&
      & S,nb,nb,AORdefault,AORdefault)

   ! get Orbital coefficients
   if (DECinfo%frozencore) then
      no = mol%nval
      nm = no + nv
      call mem_alloc(C,nb,nm)
      do j=1,no
         do i=1,nb
            C(i,j) = tensor_get_elm(mol%Co,[i,mol%ncore+j])
         end do
      end do
   else
      no = mol%nocc
      nm = no + nv
      call mem_alloc(C,nb,nm)
      call tensor_convert(mol%Co, C(1:nb,1:no) )
   end if
   call tensor_convert(mol%Cv, C(1:nb,no+1:nm) )

   nexc = DECinfo%ccresp%nexcit

   ! write MO vectors to disk
   ! ------------------------
   funit = -1
   filename = "cc_rsp_eigenvecs_mo.restart"
   call lsopen(funit,filename,'unknown','unformatted')
   rewind(funit)
   write(funit) int(nexc,kind=long) ! number of vectors
   call mem_alloc(vector,nv,no) 

   ! loop over roots
   do ix=1,nexc

      ! get MO vector from AO vector on disk
      call lofex_get_MO_excitation_vector(nb,nm,no,nv,S,C,ix,job,vector,energy)
      write(funit) int(ix,kind=long) ! State corresponding to vector
      write(funit) energy ! excitation energy 
      write(funit) int(nv,kind=long), int(no,kind=long)
      write(funit) vector
   end do
   call lsclose(funit,'KEEP')

   call mem_dealloc(vector)
   call mem_dealloc(C)
   call mem_dealloc(S)

end subroutine cc_response_get_tdscf_start_guess


!> \brief:  Read TDSCF or CC excitation vectors from disk in AO basis and
!           transform to MO basis. Only the vector corresponding to transition 
!           "ix" is read and transformed.
!
!> \author: Pablo Baudin
!> \date:   Apr. 2016
subroutine lofex_get_MO_excitation_vector(nb,nm,no,nv,S,C,ix,job,vector,energy)

   implicit none

   !> number of orbitals
   integer, intent(in) :: nb,nm,no,nv
   !> overlap, and MO coefficient matrices
   real(realk), intent(in) :: S(nb,nb), C(nb,nm)
   !> transition of interest
   integer, intent(in) :: ix
   !> which file should be read
   integer, intent(in) :: job
   !> output matrix containing excitation vector in MO basis
   real(realk), intent(inout) :: vector(nv,no)
   !> excitation energy
   real(realk), intent(inout) :: energy

   real(realk), pointer :: tmp1(:,:), tmp2(:,:)
   real(realk) :: val, xvec, yvec
   integer :: i, a, k, p, q, funit, nrow, ncol
   logical :: file_exists
   character(40) :: filename

   select case(job)
   case(1)
      filename = "ccs_rsp_eigenvecs_ao.restart"
   case(2)
      filename = "scf_rsp_eigenvecs_ao.restart"
   case(3)
      filename = "cc_rsp_eigenvecs_ao.restart"
   case default
      call lsquit("lofex_get_MO_excitation_vector: inconsistent input",DECinfo%output)
   end select

   ! Read excitation vector
   ! ----------------------
   call mem_alloc(tmp1,nb,nb)
   inquire(file=filename,exist=file_exists)
   if (file_exists) then

      ! Read AO eigenvectors from disk
      funit = -1
      call lsopen(funit,filename,'old','unformatted')
      rewind(funit)

      ! read total number of vectors on file
      call read_64bit_to_int(funit,k)
      if (k<ix.and.(job<3)) call lsquit("lofex_get_MO_excitation_vector: & 
         & file dimension don't match",DECinfo%output)

      ! loop until the vector corresponding to ix is read 
      ! (in the correlated file there is only one vector)
      do i=1,min(k,ix)
         call read_64bit_to_int(funit,q) ! dummy
         read(funit) energy ! excitation energy corresponding to vector
         call read_64bit_to_int(funit,nrow) 
         call read_64bit_to_int(funit,ncol) 
         if (nrow==nb .and. ncol==nb ) then
            read(funit) tmp1
         else
            call lsquit("lofex_get_MO_excitation_vector: read vector from disk, dimension mismatch",DECinfo%output)
         end if
      end do
      call lsclose(funit,'KEEP') 

   else
      call lsquit("LOFEX: requires "//filename//" file to be on disk",DECinfo%output)
   end if


   ! X_mo = C^T S X_ao S C
   ! ---------------------
   call mem_alloc(tmp2,nm,nm)
   call contravariant_transfo(nm,nb,S,C,tmp1,tmp2)
   call mem_dealloc(tmp1)


   ! Get transition density matrix in MO basis
   ! -----------------------------------------
   if (job==2) then

      ! for SCF we need to take into account the dexcitation part of the vector
      do i=1,no  ! no might be occupied or valence orbitals
         do a=1,nv
            p = a + no 
            xvec = tmp2(p,i)
            yvec = tmp2(i,p)
            vector(a,i) = (xvec + yvec)/dabs(xvec + yvec) * &
                 & dsqrt(2.0E0_realk*(xvec*xvec + yvec*yvec))
         end do
      end do

   else
      ! Just copy data (no deexcitation part)

      do i=1,no  ! no might be occupied or valence orbitals
         do a=1,nv
            p = a + no 
            vector(a,i) = tmp2(p,i)
         end do
      end do

   end if


   call mem_dealloc(tmp2)

   ! Normalize vector before writing to file
   call normalize_matrix_real(nv,no,vector)

end subroutine lofex_get_MO_excitation_vector


!> \brief:  Generate lofex_start_guess.restart containing excitation
!           vector in MO (mixed space) basis for starting guess.
!
!> \author: Pablo Baudin
!> \date:   Apr. 2016
subroutine lofex_get_starting_guess(nb,nm,no,nv,S,C,nto_ccs,iter,lofex_data)

   implicit none

   !> number of orbitals
   integer, intent(in) :: nb,nm,no,nv
   !> overlap, and MO coefficient matrices
   real(realk), intent(in) :: S(nb,nb), C(nb,nm)
   !> using CCS or TDSCF info
   logical, intent(in) :: nto_ccs 
   !> counter for lofex macro iterations
   integer, intent(in) :: iter
   !> lofex info
   type(lofex_item), intent(inout) :: lofex_data

   real(realk), pointer :: vector(:,:)
   integer :: job, funit, ix
   character(40) :: filename

   ix = lofex_data%iexc
   ! define which vector should be read
   ! ----------------------------------
   if (iter==1) then
      if (nto_ccs) then
         job=1 ! read ccs vector
         filename = "ccs_rsp_eigenvecs_ao.restart"
      else
         job=2 ! read tdscf vector
         filename = "scf_rsp_eigenvecs_ao.restart"
      end if
   else
      job=3 ! read cc correlated vector
      filename = "cc_rsp_eigenvecs_ao.restart"
   end if

   call mem_alloc(vector,nv,no) 
   call lofex_get_MO_excitation_vector(nb,nm,no,nv,S,C,ix,job,vector,lofex_data%exc_guess(ix))

   ! write MO vector to disk
   ! -----------------------
   funit = -1
   filename = "lofex_start_guess.restart"
   call lsopen(funit,filename,'unknown','unformatted')
   rewind(funit)
   write(funit) int(1,kind=long) ! only write one vector
   write(funit) int(ix,kind=long) ! State corresponding to vector
   write(funit) lofex_data%exc_guess(ix) ! excitation energy 
   write(funit) int(nv,kind=long), int(no,kind=long)
   write(funit) vector
   call lsclose(funit,'KEEP')

   call mem_dealloc(vector)

end subroutine lofex_get_starting_guess


!> \brief:  Genereate NTOs by SVD of transition density matrix from file
!> \author: Pablo Baudin
!> \date:   Mar. 2016
subroutine lofex_get_ntos(nb,nm,nc,no,nv,nsv,sv,energy,S,NTO,ix,nto_ccs,iter,lsit)

   implicit none

   !> dimensions
   integer, intent(in) :: nb,nm,nc,no,nv
   !> number of singular values
   integer, intent(inout) :: nsv
   !> singular values on output
   real(realk), pointer, intent(inout) :: sv(:)
   !> excitation energy on ouput
   real(realk), intent(inout) :: energy
   !> overlap matrix
   real(realk), intent(in) :: S(nb,nb)
   !> Matrix containing NTOs on output
   real(realk), intent(inout) :: NTO(nb,nm)
   !> target excitation energy
   integer, intent(in) :: ix
   !> using CCS or TDSCF info
   logical, intent(in) :: nto_ccs
   !> lofex macro iteration counter
   integer, intent(in) :: iter
   !> Integral settings
   type(lsitem), intent(inout) :: lsit

   ! Local variables
   real(realk), pointer :: optwrk(:), Uocc(:,:), Uvir(:,:), CMO(:,:), vector(:,:)
   type(matrix) :: NTO_mat
   type(pltinfo) :: myplt

   integer :: nval, funit, INFO, lwork, job, nrow, ncol, dim2
   integer, pointer :: iwork(:)

   character(len=40) :: filename
   logical :: file_exists



   ! define which vector should be read
   ! ----------------------------------
   if (iter==1) then
      if (nto_ccs) then
         job=1 ! read ccs vector
         filename = "ccs_rsp_eigenvecs_ao.restart"
      else
         job=2 ! read tdscf vector
         filename = "scf_rsp_eigenvecs_ao.restart"
      end if
   else
      job=3 ! read cc correlated vector
      filename = "cc_rsp_eigenvecs_ao.restart"
   end if


   ! get MO excitation vector from disk
   ! ----------------------------------
   nval = no-nc
   call mem_alloc(vector,nv,nval) 
   call mem_alloc(CMO,nb,nm)
   funit = -1
   call lsopen(funit,'cmo_orbitals.u','old','unformatted')
   call read_64bit_to_int(funit,nrow) 
   call read_64bit_to_int(funit,ncol) 
   if (nrow==nb .and. ncol==nm ) then
      read(funit) CMO
   else
      call lsquit("lofex_get_ntos: read CMOs from disk, dimension mismatch",DECinfo%output)
   end if
   call lsclose(funit,'KEEP')
   dim2 = nm - nc  ! effective second dimension of CMO
   call lofex_get_MO_excitation_vector(nb,dim2,nval,nv,S,CMO(:,nc+1:nm),ix,job,vector,energy)


   ! Get NTOs by SVD of response vector
   ! ----------------------------------
   call mem_alloc(optwrk,1)
   call mem_alloc(Uocc,nval,nval)
   call mem_alloc(Uvir,nv,nv)
   nsv= min(nval,nv)
   call mem_alloc(sv,nsv)
   call dgesvd('A','A',nv,nval,vector,nv,SV,Uvir,nv,Uocc,nval,optwrk,-1,INFO)
   lwork = optwrk(1)
   call mem_dealloc(optwrk)
   call mem_alloc(optwrk,lwork)
   call dgesvd('A','A',nv,nval,vector,nv,SV,Uvir,nv,Uocc,nval,optwrk,lwork,INFO)
   call mem_dealloc(optwrk)
   call mem_dealloc(vector)


   if (INFO<0) then
      print *, "SVD Illegal value for argument ",-INFO," for excitation",ix
      call lsquit("ERROR(get_natural_transition_orbitals): SVD Illlegal value",-1)
   else if (INFO>0) then
      print *, "SVD did not converge for excitation",ix
      call lsquit("ERROR(get_natural_transition_orbitals): SVD did not converge",-1)
   end if


   ! Get transformation matrices from basis to NTOs
   ! ----------------------------------------------
   ! The core part is canonical
   NTO(:,1:nc) = CMO(:,1:nc)

   ! Uocc is in fact Uocc^T !!!
   ! The valence part: sum_i CMO_[alpha,i] Uocc_[j,i]
   call dec_simple_dgemm(nb,nval,nval,CMO(:,nc+1:no),Uocc,NTO(:,nc+1:no),'n','t')

   ! The virtual part: sum_a CMO_[alpha,a] Uvir_[a,b]
   call dec_simple_dgemm(nb,nv,nv,CMO(:,no+1:nm),Uvir,NTO(:,no+1:nm),'n','n')

   call mem_dealloc(Uocc)
   call mem_dealloc(Uvir)
   call mem_dealloc(CMO)


   ! Plot dominant pair of NTOs
   ! --------------------------
   if (DECinfo%lofex%plot_ntos) then

      ! Sorry, I know it's uggly...
      call mat_init(NTO_mat,nb,nm)
      call mat_set_from_full(NTO,1.0_realk,NTO_mat)

      call pltinfo_set_default_config(MyPlt)
      myplt%frmt = 'ORB'
      ! create occupied NTO file
      myplt%iorb = nc + 1
      write(myplt%outputfile,'(a,i3.3,a,i3.3,a)') 'nto_occ',myplt%iorb,'_exc',ix,'.plt'
      call construct_plt_file_driver(MyPlt,NTO_mat,lsit)

      ! create virtual NTO file
      myplt%iorb = no + 1
      write(myplt%outputfile,'(a,i3.3,a,i3.3,a)') 'nto_vir',myplt%iorb,'_exc',ix,'.plt'
      call construct_plt_file_driver(MyPlt,NTO_mat,lsit)

      call mat_free(NTO_mat)
   end if


end subroutine lofex_get_ntos


subroutine lofex_transform_previous_roots(nb,nm,no,nv,S,C,nroots_on_disk)

   implicit none

   !> number of orbitals
   integer, intent(in) :: nb,nm,no,nv
   !> overlap, and MO coefficient matrices
   real(realk), intent(in) :: S(nb,nb), C(nb,nm)
   !> number of roots on disk
   integer, intent(in) :: nroots_on_disk

   real(realk), pointer :: tempm1(:,:), tempm2(:,:), eivec(:,:)
   integer :: fu_ao, fu_mo, i, a, k, p, q, nrow, ncol
   logical :: file_exists
   character(40) :: fn_ao, fn_mo


   ! read previous vectors
   fn_ao = "lofex_opt_roots_ao.restart"
   fn_mo = "lofex_opt_roots_mo.restart"
   inquire(file=fn_ao,exist=file_exists)
   if (file_exists) then

      ! open files
      fu_ao = -1
      fu_mo = -1
      call lsopen(fu_ao,fn_ao,'old','unformatted')
      call lsopen(fu_mo,fn_mo,'unknown','unformatted')
      rewind(fu_ao)
      rewind(fu_mo)

      call mem_alloc(eivec,nb,nb)
      call mem_alloc(tempm1,nm,nm)
      call mem_alloc(tempm2,nv,no)

      ! write to MO files the current number of roots
      write(fu_mo) int(nroots_on_disk,kind=long)


      ! loop over roots on disk
      ! =======================
      do k=1,nroots_on_disk

         ! read AO root

         call read_64bit_to_int(fu_ao,nrow) 
         call read_64bit_to_int(fu_ao,ncol) 
         if (nrow==nb .and. ncol==nb ) then
            read(fu_ao) eivec
         else
            call lsquit("lofex_transform_previous_roots: read vector from disk, dimension mismatch",DECinfo%output)
         end if

         ! convert root to MO basis
         ! ========================
         !
         ! X_mo = C^T S X_ao S C
         call contravariant_transfo(nm,nb,S,C,eivec,tempm1)

         ! Get transition density matrix
         do i=1,no
            do a=1,nv
               q = a + no
               tempm2(a,i) = tempm1(q,i)
            end do
         end do

         ! Write vector to MO file
         write(fu_mo) int(nv,kind=long), int(no,kind=long)
         write(fu_mo) tempm2

      end do

      call lsclose(fu_ao,'KEEP')
      call lsclose(fu_mo,'KEEP')
      call mem_dealloc(eivec)
      call mem_dealloc(tempm1)
      call mem_dealloc(tempm2)

   else
      call lsquit("LOFEX: requires lofex_opt_roots_ao.restart file to be on disk",DECinfo%output)
   end if

end subroutine lofex_transform_previous_roots


! Read previously determined CC singles excitation vectors in AO basis and return them in MO basis
! Kasper Kristensen
! Janurary 2017
subroutine lofex_read_previous_roots_ao_to_mo(nb,nm,no,nv,S,C,nroots_on_disk,b1_prev)

  implicit none

  !> number of orbitals
  integer, intent(in) :: nb,nm,no,nv
  !> overlap, and MO coefficient matrices
  real(realk), intent(in) :: S(nb,nb), C(nb,nm)
  !> number of roots on disk
  integer, intent(in) :: nroots_on_disk
  !> Previously determined CC singles excitation vectors in MO basis defined by C input
  ! (assumed to be initialized with dimensions (nv,no) before calling this routine)
  type(tensor) :: b1_prev(nroots_on_disk)
  real(realk), pointer :: tempm1(:,:), tempm2(:,:), eivec(:,:)
  integer :: fu_ao, i, a, k, p, q, nrow, ncol
  logical :: file_exists
  character(40) :: fn_ao


  ! read previous vectors
  fn_ao = "lofex_opt_roots_ao.restart"
  inquire(file=fn_ao,exist=file_exists)
  if(.not. file_exists) then
     call lsquit("lofex_read_previous_roots_ao_to_mo: lofex_opt_roots_ao.restart does not exist!",-1)
  end if

  ! open file
  fu_ao = -1
  call lsopen(fu_ao,fn_ao,'old','unformatted')
  rewind(fu_ao)

  call mem_alloc(eivec,nb,nb)
  call mem_alloc(tempm1,nm,nm)
  call mem_alloc(tempm2,nv,no)


  ! loop over roots on disk
  ! =======================
  do k=1,nroots_on_disk

     ! read singles excitation vector in AO basis
     call read_64bit_to_int(fu_ao,nrow) 
     call read_64bit_to_int(fu_ao,ncol) 
     if (nrow==nb .and. ncol==nb ) then
        read(fu_ao) eivec
     else
        call lsquit("lofex_read_previous_roots_ao_to_mo: read vector from disk, dimension mismatch",-1)
     end if


     ! convert root to MO basis
     ! ========================
     !
     ! X_mo = C^T S X_ao S C
     call contravariant_transfo(nm,nb,S,C,eivec,tempm1)

     ! Get transition density matrix for the relevant nonzero (virt,occ) block
     do i=1,no
        do a=1,nv
           q = a + no
           tempm2(a,i) = tempm1(q,i)
        end do
     end do

     ! Convert to output tensor format
     call tensor_convert(tempm2,b1_prev(k))

  end do

  call lsclose(fu_ao,'KEEP')
  call mem_dealloc(eivec)
  call mem_dealloc(tempm1)
  call mem_dealloc(tempm2)

end subroutine lofex_read_previous_roots_ao_to_mo





!> \brief:  Genereate mixed orbital space (NTO/LMO).
!           Try reading it from disk
!           Or read NTOs from disk and localize the rest
!
!> \author: Pablo Baudin
!> \date:   Feb. 2016
subroutine lofex_generate_mixed_orbital_space(iexc,nc,no,nv,nm,nb,S,NTLMO, &
      & restart,nto_ccs,omega,lsit,config,iter)

   implicit none

   !> index of current excited state
   integer, intent(in) :: iexc
   !> number of core, occupied, virtual and atomic orbitals
   integer, intent(in) :: nc,no,nv,nm,nb
   !> overlap matrix
   real(realk), intent(in) :: S(nb,nb)
   !> Mixed orbital space coef
   real(realk), intent(inout) :: NTLMO(nb,nm)
   !> Try to read files from disk
   logical, intent(in) :: restart
   !> Use vector to get NTOs
   logical, intent(in) :: nto_ccs
   !> CCS excitation energy (output)
   real(realk), intent(inout) :: omega
   !> Integral settings
   type(lsitem), intent(inout) :: lsit
   !> General configuration settings
   type(configItem), intent(inout) :: config
   !> lofex macro iterations counter
   integer, intent(in) :: iter

   ! Local variables
   real(realk) :: norm, dummy
   real(realk), pointer :: sv(:), tmp(:,:)
   type(matrix) :: tmp_mat
   integer :: i, nsv, nolmo, nvlmo, funit, output, nrow, ncol
   logical :: exists
   character(len=30) :: filename

   output = DECinfo%output

   if (DECinfo%lofex%nto_cc2 .or. DECinfo%lofex%nto_CISD .or. DECinfo%lofex%nto_CISDp) then
      call read_lofex_cc_nto(nb,nm,nc,no,nv,iexc,NTLMO)
      return
   end if


   ! try to read space from file
   ! ---------------------------
   if (restart.and.(iter==1)) then
      funit = -1
      write(filename,'(a,i3.3,a)') 'lofex',iexc,'_orbitals.restart'
      inquire(file=filename,exist=exists)
      if (exists) then
         call lsopen(funit,filename,'old','unformatted')
         call read_64bit_to_int(funit,nrow) 
         call read_64bit_to_int(funit,ncol) 
         if (nrow==nb .and. ncol==nm ) then
            read(funit) NTLMO
         else
            call lsquit("lofex_generate_mixed_orbital_space: read from disk, dimension mismatch",output)
         end if
         call lsclose(funit,'KEEP')
         return
      end if
   end if


   ! if hybrid NTO/LMO space not read from file then build it
   ! ========================================================
   !
   ! Generate NTOs from CC/CCS/TDSCF response vector
   ! -----------------------------------------------
   call lofex_get_ntos(nb,nm,nc,no,nv,nsv,sv,omega,S,NTLMO,iexc,nto_ccs,iter,lsit)


   ! Keep only dominant pair of NTOs
   ! -------------------------------
   norm = 0.0e0_realk
   do i=1,nsv
      norm = norm + sv(i)*sv(i)
   end do
   i = 1
   write(output,'(/,x,a,f10.6,a/)') "LOFEX: Relative importance of dominant pair of NTOs: sv^2 =",&
      & 100*sv(i)*sv(i)/norm,"%" 
   call mem_dealloc(sv)


   ! Localize all but dominant pair of  NTOs.
   ! ----------------------------------------
   nolmo = no - i
   nvlmo = nv - i 

   call mem_alloc(tmp,nb,nolmo+nvlmo)
   ! copy frozen core orbital (nothing to do with frozen core approx)
   tmp(:,1:nc) = NTLMO(:,1:nc)
   ! copy valence orbitals minus occupied NTOs
   tmp(:,1+nc:nolmo) = NTLMO(:,1+nc+i:no)
   ! copy virtual orbitals minus virtual NTOs
   tmp(:,1+nolmo:nolmo+nvlmo) = NTLMO(:,1+no+i:nm)

   if (DECinfo%lofex%list/=6) then
      ! Sorry, I know it's uggly...
      call mat_init(tmp_mat,nb,nolmo+nvlmo)
      call mat_set_from_full(tmp,1.0_realk,tmp_mat)

      call optimloc(tmp_mat,nolmo,config%decomp%cfg_mlo_m,lsit,config%davidOrbLoc)

      call mat_to_full(tmp_mat,1.0_realk,tmp)
      call mat_free(tmp_mat)
   end if

   ! copy back localized part to NTLMO matrix which now is a mixed NTO/localized space
   NTLMO(:,1:nc) = tmp(:,1:nc)
   NTLMO(:,1+nc+i:no) = tmp(:,1+nc:nolmo)
   NTLMO(:,1+no+i:nm) = tmp(:,1+nolmo:nolmo+nvlmo)
   call mem_dealloc(tmp)


   ! write hybrid NTO/LMO coef to file
   ! ---------------------------------
   funit = -1
   write(filename,'(a,i3.3,a)') 'lofex',iexc,'_orbitals.restart'
   call lsopen(funit,filename,'unknown','unformatted')
   write(funit) int(nb,kind=long), int(nm,kind=long)
   write(funit) NTLMO
   call lsclose(funit,'KEEP')


end subroutine lofex_generate_mixed_orbital_space

subroutine read_lofex_cc_nto(nb,nm,nc,no,nv,iexc,NTLMO)
   implicit none
   integer, intent(in) :: nb,nm,nc,no,nv,iexc
   real(realk), intent(inout) :: NTLMO(nb,nm)

   integer :: funit, dimo, dimv, dimb, nval, output, nfc
   real(realk), pointer :: oval(:), vval(:), To(:,:), Tv(:,:), CMO(:,:)
   character(len=40) :: filename
   logical :: exists

   output = DECinfo%output
   funit = -1
   if(DECinfo%lofex%nto_CISDp) then 
      write(filename,'(a,i3.3)') "lofex_cisd_nto.",iexc
   else
      write(filename,'(a,i3.3)') "lofex_cc2_nto.",iexc
   end if
   write(DECinfo%output,*) 'LOFEX read file: ', filename
   inquire(file=filename,exist=exists)
   if (exists) then

      call lsopen(funit,filename,'old','unformatted')
      call read_64bit_to_int(funit,dimo) 
      call read_64bit_to_int(funit,dimv) 
      call read_64bit_to_int(funit,dimb) 
      call mem_alloc(oval,dimo)
      call mem_alloc(vval,dimv)

      read(funit) oval, vval
      call mem_dealloc(oval)
      call mem_dealloc(vval)
      call mem_alloc(To,dimb,dimo)
      call mem_alloc(Tv,dimb,dimv)
      read(funit) To
      read(funit) Tv

      call lsclose(funit,'KEEP')
   else
      call lsquit("read_lofex_cc_nto file missing "//filename,output)
   end if

   nval = no - nc
   if (dimb /= nb) then
      call lsquit("read_lofex_cc_nto dim mismatch 1",output)
   end if
   if (dimv /= nv) then
      call lsquit("read_lofex_cc_nto dim mismatch 2",output)
   end if
   if ((dimo /= no) .and. (dimo /= nval))  then
      call lsquit("read_lofex_cc_nto dim mismatch 3",output)
   end if

   nfc = 0
   if (DECInfo%frozencore) then
      nfc = nc
      !get core part from CMOs
      call mem_alloc(CMO,nb,nm)
      funit = -1
      call lsopen(funit,'cmo_orbitals.u','old','unformatted')
      call read_64bit_to_int(funit,dimo) 
      call read_64bit_to_int(funit,dimv) 
      if (dimo==nb .and. dimv==nm ) then
         read(funit) CMO
      else
         call lsquit("read_lofex_cc_nto: read CMOs, dimension mismatch",DECinfo%output)
      end if
      call lsclose(funit,'KEEP')
      NTLMO(:,1:nfc) = CMO(:,1:nfc)
      call mem_dealloc(CMO)
   end if

   NTLMO(:,nfc+1:no) = To
   NTLMO(:,no+1:nm) = Tv

   call mem_dealloc(To)
   call mem_dealloc(Tv)

   if(DECinfo%lofex%nto_CISDp) then
      write(output,*) "LOFEX: CIS(Dp) NTOs succesfully read from file"
   else
      write(output,*) "LOFEX: CC2 NTOs succesfully read from file"
   end if

end subroutine read_lofex_cc_nto
subroutine get_lofex_cc_nto_list(iexc,nm,nc,no,nv,track,list)
   implicit none
   integer, intent(in) :: iexc, nm, nc, no, nv
   integer, intent(inout) :: track(nm)
   real(realk), intent(inout) :: list(nm)

   integer :: funit, dimo, dimv, dimb, i, nval
   real(realk), pointer :: oval(:), vval(:)
   logical :: exists
   character(len=40) :: filename

   funit = -1
   if(DECinfo%lofex%nto_CISDp) then 
      write(filename,'(a,i3.3)') "lofex_cisd_nto.",iexc
   else
      write(filename,'(a,i3.3)') "lofex_cc2_nto.",iexc
   end if
   inquire(file=filename,exist=exists)
   if (exists) then

      call lsopen(funit,filename,'old','unformatted')
      call read_64bit_to_int(funit,dimo) 
      call read_64bit_to_int(funit,dimv) 
      call read_64bit_to_int(funit,dimb) 
      call mem_alloc(oval,dimo)
      call mem_alloc(vval,dimv)

      read(funit) oval, vval
      call lsclose(funit,'KEEP')
   else
      if (DECinfo%lofex%nto_CISDp) then
         call lsquit("get_lofex_cc_nto_list: file missing "//filename,DECInfo%output)
      else
         call lsquit("get_lofex_cc_nto_list: file missing "//filename,DECInfo%output)
      end if
   end if

   if (dimv /= nv) then
      call lsquit("get_lofex_cc_nto_list: dim mismatch 1",DECInfo%output)
   end if

   ! set up list
   nval = no - nc
   if (dimo == no)  then
      ! assuming no frozencore
      do i=1,no
         track(i) = i
         list(i) = oval(i)
      end do
   else if(dimo == nval) then
      ! assuming frozen core
      do i=1,nc
         track(i) = i
         list(i) = 0.0_realk
      end do
      do i=1,nval
         track(nc+i) = nc + i
         list(nc+i) = oval(i)
      end do
   else
      call lsquit("get_lofex_cc_nto_list: dim mismatch 2",DECInfo%output)
   end if

   do i=1,nv
      track(no+i) = no + i
      list(no+i) = vval(i)
   end do

   call mem_dealloc(oval)
   call mem_dealloc(vval)

   ! sort list, largest elmts first
   call real_inv_sort_with_tracking(list, track, nm)

   write(DECinfo%output,*) 
   write(DECinfo%output,'(1X,a,i8)') "LOFEX: Using following ordered list for state:",iexc
   do i=1,nm
      write(DECinfo%output,'(1X,a,i10,g15.5,i10)') 'THELIST', iexc,list(i),i
   end do

 end subroutine get_lofex_cc_nto_list

!> \brief: final print of lofex information
!> \author: Pablo Baudin
!> \date: Feb. 2016
subroutine lofex_final_print(lofex_data,nto_ccs,funit)
   implicit none
   type(lofex_item), intent(in) :: lofex_data
   logical, intent(in) :: nto_ccs
   integer, intent(in) :: funit

   real(realk) :: ordered_exc(lofex_data%nexc), exc
   integer :: i,idx, trackvec(lofex_data%nexc), tmptrack(lofex_data%nexc)

   ! Order excitation energies with smallest first
   ordered_exc = lofex_data%excit
   call real_inv_sort_with_tracking(ordered_exc,tmptrack,lofex_data%nexc)
   do i=1,lofex_data%nexc
      trackvec(i) = tmptrack(lofex_data%nexc-i+1)
   end do

   ! print to LSDALTON.OUT
   write(funit,*)
   write(funit,*)
   write(funit,*)
   write(funit,*)"                 $$\                $$$$$$$$\ $$$$$$$$\           "
   write(funit,*)"                 $$ |               $$  _____|$$  _____|          "
   write(funit,*)"                 $$ |      $$$$$$\  $$ |      $$ |      $$\   $$\ "
   write(funit,*)"                 $$ |     $$  __$$\ $$$$$\    $$$$$\    \$$\ $$  |"
   write(funit,*)"                 $$ |     $$ /  $$ |$$  __|   $$  __|    \$$$$  / "
   write(funit,*)"                 $$ |     $$ |  $$ |$$ |      $$ |       $$  $$<  "
   write(funit,*)"                 $$$$$$$$\\$$$$$$  |$$ |      $$$$$$$$\ $$  /\$$\ "
   write(funit,*)"                 \________|\______/ \__|      \________|\__/  \__|"
   write(funit,*)
   write(funit,*)
   write(funit,*)
   write(funit,'(6x,a)')   '******************************************************************************'
   if (nto_ccs) then
      write(funit,'(6x,a)')   '*                           CCS excitation energies                          *'
   else
      write(funit,'(6x,a)')   '*                           TDHF excitation energies                         *'
   end if
   write(funit,'(6x,a)')   '******************************************************************************'
   write(funit,'(/,6x,a)') '      Exci.    Hartree           eV            cm-1'
   do i=1,lofex_data%nexc
      exc = lofex_data%exc_hf(i)
      write(funit,'(8x,i7,4X,3g15.7)') i, exc, exc*hartree_to_eV, exc*hartree_to_cm1
   end do
   write(funit,'(//6x,a)') '******************************************************************************'
   write(funit,'(6x,a,22x,2a,20x,a)') '*',DECinfo%cc_models(DECinfo%ccmodel),'LoFEx  excitation energies','*'
   write(funit,'(6x,a)') '******************************************************************************'
   if (DECinfo%ccresp%spectrum) then 
      write(funit,'(/,6x,a)') '      Exci.    Hartree           eV       Overlap w. guess   Osc. Strength   '
   else
      write(funit,'(/,6x,a)') '      Exci.    Hartree           eV            cm-1       Overlap w. guess   '
   end if
   do i=1,lofex_data%nexc
      idx = trackvec(i)
      if (.not.lofex_data%conv(idx)) then
         write(funit,'(8x,i7,4X,a)') idx, "WARNING: State not converged!!"
         cycle
      end if
      exc = lofex_data%excit(idx)
      if (DECinfo%ccresp%spectrum) then 
         write(funit,'(8x,i7,4X,3g15.7,f15.7)') idx, exc, exc*hartree_to_eV, lofex_data%overlap(idx), lofex_data%osc_str(idx)
      else
         write(funit,'(8x,i7,4X,4g15.7)') idx, exc, exc*hartree_to_eV, exc*hartree_to_cm1, lofex_data%overlap(idx)
      end if
   end do
   write(funit,*)

end subroutine lofex_final_print


subroutine lofex_append_new_root_to_file(first_state,nb,nroots_on_disk)

   implicit none

   logical, intent(in) :: first_state
   integer, intent(in) :: nb
   integer, intent(inout) :: nroots_on_disk

   real(realk), pointer :: eivec(:,:)
   real(realk) :: eival
   integer :: funit, i, a, k, p, q, nrow, ncol, output
   logical :: file_exists
   character(40) :: filename

   output = DECinfo%output

   ! read last cc vector containing only the last root
   filename = "cc_rsp_eigenvecs_ao.restart"
   inquire(file=filename,exist=file_exists)
   if (file_exists) then

      ! Read AO eigenvectors from disk
      funit = -1
      call lsopen(funit,filename,'old','unformatted')
      rewind(funit)
      call mem_alloc(eivec,nb,nb)

      call read_64bit_to_int(funit,k)
      if (k>1) call lsquit("lofex_append_new_root_to_file: file dimension&
         & don't match",output)

      call read_64bit_to_int(funit,k)
      read(funit) eival ! excitation energy corresponding to vector
      call read_64bit_to_int(funit,nrow)
      call read_64bit_to_int(funit,ncol)
      if (nrow==nb .and. ncol==nb) then
         read(funit) eivec
      else
         call lsquit("lofex_append_new_root_to_file: read from disk:&
            & dimension mismatch",output)
      end if
      call lsclose(funit,'KEEP') 

      ! append optimized vector to file
      filename = "lofex_opt_roots_ao.restart"
      funit = -1
      inquire(file=filename,exist=file_exists)
      if(first_state) then
         nroots_on_disk = 0
         call lsopen(funit,filename,'REPLACE','UNFORMATTED')
         rewind(funit)
      else if (file_exists) then
         call lsopen(funit,filename,'OLD','UNFORMATTED',POSIN='APPEND')
      else
         call lsquit("lofex_append_new_root_to_file: inconsistency 1",output)
      end if

      write(funit) int(nb,kind=long), int(nb,kind=long)
      write(funit) eivec
      call lsclose(funit,'KEEP') 
      call mem_dealloc(eivec)

      ! update counter of roots on disk
      nroots_on_disk = nroots_on_disk + 1

   else
      call lsquit("lofex_append_new_root_to_file: inconsistency 2",output)
   end if

   ! delete MO file to avoid restart issues
   funit = -1
   filename = "lofex_opt_roots_mo.restart"
   call lsopen(funit,filename,'unknown','unformatted')
   call lsclose(funit,'DELETE')

end subroutine lofex_append_new_root_to_file


!> \brief:  Initialize XOS via the occ_list and vir_list logicals
!> \author: Pablo Baudin
!> \date:   Sep. 2016
subroutine lofex_init_orbital_space(ncor,nfco,nocc,nvir,central_site,nto_oidx,nto_vidx, &
      & OccOrbitals,VirOrbitals,occ_list,vir_list)

   implicit none

   !> dimenssions
   integer, intent(in) :: ncor, nfco, nocc, nvir
   integer, intent(inout) :: central_site, nto_oidx, nto_vidx
   !> Occupied orbitals in DEC format
   type(decorbital), intent(inout) :: OccOrbitals(nocc)
   !> virtual orbitals in DEC format
   type(decorbital), intent(inout) :: VirOrbitals(nvir)
   !> orbitals included in fragment
   logical, intent(inout) :: occ_list(nocc), vir_list(nvir)

   !> local variables
   integer :: i

   ! make sure the lists are empty
   occ_list = .false.
   vir_list = .false.

   ! Set central site to be the one where the occupied NTO is assigned.
   central_site = OccOrbitals(ncor+1)%centralatom

   ! By definition we include the EOS orbitals (except frozen core)
   ! 1) For Occupied orbitals:
   do i=1,nocc
      if ((OccOrbitals(i)%centralatom == central_site) .and. (i > nfco)) then      
         occ_list(i) = .true.
      end if
   end do
   ! 2) For Virtual orbitals:
   do i=1,nvir
      if (VirOrbitals(i)%centralatom == central_site) then      
         vir_list(i) = .true.
      end if
   end do

   ! All NTOs also need to be included
   nto_oidx = ncor + 1
   nto_vidx = nocc + 1
   occ_list(nto_oidx) = .true.
   vir_list(1) = .true.

end subroutine lofex_init_orbital_space


!> \brief:  Get XOS for specific iteration based on a combined orbital list
!> \author: Pablo Baudin
!> \date:   Feb. 2016
subroutine lofex_set_orbital_space1(nato,nfco,nocc,nvir,norb,iter,track_ntos, &
      & priority_list,occ_list,vir_list)

   implicit none

   !> dimenssions
   integer, intent(in) :: nato, nfco, nocc, nvir, norb
   !> true iteration index (including restarts...)
   integer, intent(in) :: iter
   !> tracking list of orbitals
   integer, intent(in) :: track_ntos(norb)
   !> priority list of orbitals
   real(realk), intent(in) :: priority_list(norb)
   !> orbitals included in fragment
   logical, intent(inout) :: occ_list(nocc), vir_list(nvir)

   !> local variables
   integer :: nincl, norb_in_xos, j, k, output, add, it
   real(realk) :: thres


   output = DECinfo%output
   ! --------------------------------------------------------
   ! The occ_list and vir_list are reset in each iteration
   ! and contain only the minimal required orbitals EOS + NTOs
   ! we add a number of orbitals depending on NAVAT and ITER
   ! with an additional condition for list 4.
   ! --------------------------------------------------------

   if (DECinfo%lofex%list==4) then

      ! List 4 is special; for each iteration we add a number of orbital 
      ! corresponding to the max between the value defined by NAVAT and the 
      ! number of orbitals in the list with a value above THRES.

      thres = DECinfo%lofex%list_thres
      do it=1,iter

         nincl = 0
         add = ceiling(real(norb*DECinfo%lofex%navat)/nato)
         norb_in_xos = count(occ_list) + count(vir_list) + add

         do j=1,norb
            ! if measure larger than threshold and enough orbs are included, exit
            if ((priority_list(j)>DECinfo%lofex%list_thres) .and. (nincl>norb_in_xos)) exit

            ! else include orbital to XOS:
            k=track_ntos(j)
            if (k <= nfco) then
               cycle ! do not include frozen core
            else if (k<=nocc) then
               occ_list(k) = .true.
               nincl = nincl + 1
            else
               vir_list(k-nocc) = .true.
               nincl = nincl + 1
            end if
         end do

         ! set threshold for next iteration to measure of last
         ! included orbital times factor
         thres = priority_list(j-1) + DECinfo%lofex%list_step
      end do

   else

      nincl = 0
      add = iter*ceiling(real(norb*DECinfo%lofex%navat)/nato)
      norb_in_xos = count(occ_list) + count(vir_list) + add
      do j=1,norb
         ! if enough orbs are included, exit
         if (nincl > norb_in_xos) exit

         ! else include orbital to XOS:
         k=track_ntos(j)
         if (k <= nfco) then
            cycle ! do not include frozen core
         else if (k<=nocc) then
            occ_list(k) = .true.
            nincl = nincl + 1
         else
            vir_list(k-nocc) = .true.
            nincl = nincl + 1
         end if
      end do

   end if

end subroutine lofex_set_orbital_space1


!> \brief:  Get XOS for specific iteration based on atomic extend info
!> \author: Pablo Baudin
!> \dare:   Feb. 2016
subroutine lofex_set_orbital_space2(nato,nfco,nocc,nvir,norb,occ_list, &
      & vir_list,OccOrbitals,virOrbitals,mymolecule,iter)

   implicit none

   !> dimenssions
   integer, intent(in) :: nato, nfco, nocc, nvir, norb, iter
   !> orbitals included in fragment
   logical, intent(inout) :: occ_list(nocc), vir_list(nvir)
   !> Occupied orbitals in DEC format
   type(decorbital), intent(in) :: OccOrbitals(nocc)
   !> virtual orbitals in DEC format
   type(decorbital), intent(in) :: VirOrbitals(nvir)
   !> Full molecule info
   type(fullmolecule), intent(in) :: MyMolecule

   !> local variables
   integer :: nincl, norb_in_xos, i, j, k, ncount, idx, check, it
   logical, pointer :: atomic_extent(:)

   ! get list of atoms in atomic extent
   call mem_alloc(atomic_extent,nato)

   ! Increase XOS step by step until iter
   iter_loop: do it=1,iter
      atomic_extent = .false.

      ! current number of orbitals in fragment
      check = count(occ_list) + count(vir_list)

      ! loop over occ orbitals included in previous fragment
      do k=nfco+1,nocc

         ! if orbital not included: cycle
         if (.not.occ_list(k)) cycle

         ! loop over atomic orbitals used for orbital k
         do i=1,OccOrbitals(k)%numberofaos
            idx = OccOrbitals(k)%aos(i)

            ! find atom
            ncount = 0
            find_atom1: do j=1,nato
               ncount = ncount + mymolecule%atom_size(j)
               if (ncount>=idx) then
                  atomic_extent(j) = .true.
                  exit find_atom1
               end if
            end do find_atom1

         end do
      end do

      ! loop over vir orbitals included in previous fragment
      do k=1,nvir

         ! if orbital not included: cycle
         if (.not.vir_list(k)) cycle

         ! loop over atomic orbitals used for orbital k
         do i=1,VirOrbitals(k)%numberofaos
            idx = VirOrbitals(k)%aos(i)

            ! find atom
            ncount = 0
            find_atom2: do j=1,nato
               ncount = ncount + mymolecule%atom_size(j)
               if (ncount>=idx) then
                  atomic_extent(j) = .true.
                  exit find_atom2
               end if
            end do find_atom2

         end do
      end do

      ! loop over occ orbitals and include those assigned to selected atoms
      do i=nfco+1,nocc
         if (atomic_extent(occorbitals(i)%centralatom)) then
            occ_list(i) = .true.
         end if
      end do
      ! loop over vir orbitals and include those assigned to selected atoms
      do i=1,nvir
         if (atomic_extent(virorbitals(i)%centralatom)) then
            vir_list(i) = .true.
         end if
      end do

      ! check that more orbitals were included
      if (check >= count(occ_list) + count(vir_list)) then
         call lsquit("LOFEX: XOS constant. Decrease .SIMPLEORBITALTHRESH or &
            & use a different .LIST under *LOFEX",DECinfo%output)
      end if

   end do iter_loop
   call mem_dealloc(atomic_extent)

end subroutine lofex_set_orbital_space2



!> \brief:  Get XOS for specific iteration based on NTO eigenvalues
!> \author: Kasper Kristensen
!> \date:   November 2016
subroutine lofex_set_orbital_nto_eigenvalue(nato,nfco,nocc,nvir,norb,thisiter,track_ntos, &
     & priority_list,occ_list,vir_list)

  implicit none

  !> dimensions (number of atoms, frozen core, occ, virt, MOs)
  integer, intent(in) :: nato,nfco, nocc, nvir, norb
  !> true iteration index (including restarts...)
  integer, intent(in) :: thisiter
  !> tracking list of orbitals
  integer, intent(in) :: track_ntos(norb)
  !> priority list of orbitals
  real(realk), intent(in) :: priority_list(norb)
  !> orbitals included in fragment
  logical, intent(inout) :: occ_list(nocc), vir_list(nvir)

  !> local variables
  integer :: j, k
  real(realk) :: thres, sum_occ,sum_vir

  ! We include orbitals until the accumulated NTO eigenvalues are above thres
  thres = 1.0_realk - DECinfo%lofex%nto_thr

  sum_occ = 0.0_realk
  sum_vir = 0.0_realk
  jloop: do j=1,norb

     ! If accumulated value of occ and virt NTO eigenvalues are above threshold, then exit
     if (sum_occ > thres .and. sum_vir > thres) exit jloop

     ! else include orbital to XOS:
     k=track_ntos(j)
     if (k <= nfco) then
        cycle ! do not include frozen core
     else if (k<=nocc) then
        if(sum_occ <= thres) then
           sum_occ = sum_occ + priority_list(j)
           occ_list(k) = .true.
        end if
     else
        if(sum_vir <= thres) then
           sum_vir = sum_vir + priority_list(j)
           vir_list(k-nocc) = .true.
        end if
     end if

  end do jloop


end subroutine lofex_set_orbital_nto_eigenvalue




!> \brief:  Write optimized singles amplitude from current
!           iterations to disk after projection on full orbital space.
!           The amplitudes are written to disk outside the solver.
!
!> \author: Pablo Baudin
!> \date:   Mar. 2016
subroutine lofex_write_singles_amplitudes(nof,nvf,t1,frag)

   implicit none

   !> Number of occupied/virtual orbitals in  full molecule
   integer,intent(in) :: nof,nvf
   !> Singles components of start vectors
   type(tensor),intent(inout) :: t1
   !> DEC/LoFEx fragment
   type(decfrag), intent(in) :: frag

   real(realk), pointer :: vector(:,:)
   integer :: dim1, dim2, io, fullio, iv, fulliv, funit
   logical :: file_exists
   character(25) :: filename


   dim1 = tensor_get_dims_idx(t1,1)
   dim2 = tensor_get_dims_idx(t1,2)

   ! read vector from disk
   ! ---------------------
   funit = -1
   filename = "t1_lofex.restart"
   call lsopen(funit,filename,'unknown','unformatted')
   rewind(funit)

   write(funit) int(nvf,kind=long) ! first dimension of vector
   write(funit) int(nof,kind=long) ! second dimension of vector

   call mem_alloc(vector,nvf,nof) ! allocate vector in full dim
   vector = 0.0e0_realk

   ! loop over reduced dim
   do io=1,dim2
      fullio = frag%occAOSidx(io)
      do iv=1,dim1
         fulliv = frag%virtAOSidx(iv)
         ! Set quantity in full vector
         vector(fulliv,fullio) = tensor_get_elm(t1,[iv,io])
      end do
   end do

   write(funit) vector ! write vector to disk

   call mem_dealloc(vector)
   call lsclose(funit,'KEEP')

end subroutine lofex_write_singles_amplitudes


!> purpose: Transform from the AO contravariant basis to the MO basis
!           X_mo = C^T S X_ao S C
!> author:  Pablo Baudin
!> date:    Jul. 2016
subroutine contravariant_transfo(nm,nb,S,C,X_ao,X_mo)
   implicit none
   integer, intent(in) :: nm, nb
   real(realk), intent(in) :: S(nb,nb), X_ao(nb,nb), C(nb,nm)
   real(realk), intent(inout) :: X_mo(nm,nm)  !output
   real(realk), pointer :: X(:,:), SC(:,:)

   call mem_alloc(X,nb,nm)
   call mem_alloc(SC,nb,nm)

   call dec_simple_dgemm(nb,nb,nm,S,C,SC,'n','n')
   call dec_simple_dgemm(nb,nb,nm,X_ao,SC,X,'n','n')
   call dec_simple_dgemm(nm,nb,nm,SC,X,X_mo,'t','n')

   call mem_dealloc(X)
   call mem_dealloc(SC)

end subroutine contravariant_transfo


!> \brief Send relevant information to slaves for LoFEx calculations
!> \author Kasper Kristensen
!> \date May 2016
subroutine lofex_driver_mpi()
   implicit none
   integer(kind=ls_mpik)  :: master
   master = 0
#ifdef VAR_MPI

   if(infpar%mynum==master) then ! wake up slaves
      call ls_mpibcast(LOFEXDRIVER,master,MPI_COMM_LSDALTON)
   end if

   ! Send DEC input information to slaves
   ! ------------------------------------
   ! Just in case, initialize to default values first
   if(infpar%mynum/=master) then 
      call dec_set_default_config(0)
   end if
   call mpibcast_dec_settings(DECinfo,MPI_COMM_LSDALTON)

#endif
end subroutine lofex_driver_mpi


! Calculate expansion coefficients of current optimial CC vector with all CIS vectors
! and determine new (normalized) vector to track from these coefficients - i.e.,
! R1track = sum_{CIS states} coefficent * R1CIS
! where R1CIS lives in the full orbital space.
! Note: R1track is always expressed in CANONICAL BASIS!
! Kasper Kristensen
! January 2017
subroutine get_CIS_coeff_for_CC_vector(mylsitem,mol,lofex_data,R1track)
  implicit none
  !> LSitem for full molecule
  type(lsitem), intent(inout) :: mylsitem
  !> Full molecule information
  type(fullmolecule), intent(in) :: mol
  !> lofex information (calculated coefficients are stored in lofex_data%coeff(:,ix)
  type(lofex_item), intent(inout) :: lofex_data
  !> New vector to track:
  !> Current CC vector expanded in the all CIS vectors in the full space
  !> NOTE 1: THIS TENSOR IS INITIALIZED INSIDE THIS SUBROUTINE AND SHOULD BE FREED OUTSIDE!
  !> NOTE 2: R1TRACK IS EXPRESSED IN CANONICAL BASIS!
  type(tensor),intent(inout) :: R1track(1)
  type(tensor),pointer :: b1_prev(:)
  real(realk),pointer :: R1CIS(:,:),R1CCcurrent(:,:)
  integer :: nexcCIS,nb,nm,iCC,iCIS,no,nv,nprev
  integer :: job,i,idx,j,M
  real(realk),pointer :: S(:,:),C(:,:)
  real(realk) :: exc,tmp,overlap,excCC(1),check
  logical :: bg,local
  type(tensor) :: Co,Cv
  logical, pointer :: incl(:)
  real(realk), pointer :: Sinv(:,:)
  
  ! Dimensions
  nb = mol%nbasis
  nv = mol%nvirt
  if(DECinfo%frozencore) then
     ! Occupied is only valence for frozen core
     no = mol%nval
  else
     ! All occupied                                                                                    
     no=mol%nocc
  end if
  nm = no + nv  ! molecular orbitals 
  ! Number of CIS states (same as CCS)
  nexcCIS = DECinfo%ccresp%nexcitCCS
  ! Current CC state 
  iCC = lofex_data%iexc

  ! Calculate AO overlap matrix
  call mem_alloc(S,nb,nb)
  call II_get_mixed_overlap_full(DECinfo%output,DECinfo%output,MyLsitem%SETTING,&
       & S,nb,nb,AORdefault,AORdefault)

  ! Read canonical MO coefficients (no core orbitals for frozen core)
  call mem_alloc(C,nb,nm)
  call get_canonical_orbitals_from_file_real(mol%ncore,no,nv,nb,C)

  ! Initialize and zero new tracking vector
  bg = .false. !FIXME: reactivate bg buffer if needed 
  local = set_default_local_argument()
  call tensor_minit(R1track(1),[nv,no],local=local,Ttype=TT_DenseReplicatedTensor,bg=bg,label='R1track')
  call tensor_zero(R1track(1))

  ! Get current CC excitation vector 
  call mem_alloc(R1CCcurrent,nv,no)
  ! Job=3 --> read cc_rsp_eigenvecs_ao.restart (current CC vector)
  job=3
  call lofex_get_MO_excitation_vector(nb,nm,no,nv,S,C,iCC,job,R1CCcurrent,exc)


  ! Get CIS coefficients and new tracking vector
  ! ********************************************
  write(DECinfo%output,*) 'LOFEX: Calculate new tracking vector'

  call mem_alloc(R1CIS,nv,no)
  do iCIS=1,nexcCIS ! Loop over CIS states
     ! Job=1 --> read ccs_rsp_eigenvecs_ao.restart (CIS vector for state "iCIS")
     job = 1
     call lofex_get_MO_excitation_vector(nb,nm,no,nv,S,C,iCIS,job,R1CIS,exc)
     tmp = 0.0_realk
     do j=1,no
        do i=1,nv
           tmp = tmp + R1CIS(i,j)*R1CCcurrent(i,j)
        end do
     end do
     lofex_data%coeff(iCIS,iCC) = tmp
     ! New tracking vector:
     ! R1track = sum_{iCIS} R1CIS(iCIS)   ! sum over all CIS states 
     idx=0
     do j=1,no
        do i=1,nv
           idx=idx+1
           R1track(1)%p%p(idx) = R1track(1)%p%p(idx) + tmp*R1CIS(i,j)
        end do
     end do
  end do


  write(DECinfo%output,*) 'CIS coefficients for CC state ', iCC
  overlap = 0.0_realk
  do iCIS=1,nexcCIS
     write(DECinfo%output,'(1X,i6,F20.10)') iCIS,lofex_data%coeff(iCIS,iCC)
     overlap = overlap + lofex_data%coeff(iCIS,iCC)**2
  end do
  write(DECinfo%output,'(1X,a,F20.10)') 'CIS states overlap ', overlap
  check = 0.9_realk
  if(overlap < check) then
     write(DECinfo%output,*) 'LOFEX: Overlap with CIS states is too small!', overlap
     write(DECinfo%output,*) 'LOFEX: Please increase the number of CIS states!'
     call lsquit('LOFEX: Overlap with CIS states is too small!',-1)
  end if


  ! Project out previously determined roots from new tracking vector and normalize
  call project_out_previous_states_full(iCC,nb,no,nv,S,C,R1track(1))
  call mem_dealloc(S)
  call mem_dealloc(R1CCcurrent)
  call mem_dealloc(R1CIS)

  
  ! Save R1track to file in the AO basis (cc_rsp_eigenvecs_ao.restart)
  ! ******************************************************************
  ! Co and Cv in tensor format
  call tensor_minit(Co,[nb,no],local=local,Ttype=TT_DenseReplicatedTensor,bg=bg,label='Co')
  call tensor_convert(C(:,1:no),Co)
  call tensor_minit(Cv,[nb,nv],local=local,Ttype=TT_DenseReplicatedTensor,bg=bg,label='Cv')
  call tensor_convert(C(:,no+1:nb),Cv)

  ! Save to file
  M=1
  excCC(1) = lofex_data%excit(iCC)
  call lofex_write_cc_vector_ao(R1track,M,DECinfo%ccmodel,excCC, nb,Co,Cv,StateIdx=iCC)
  call mem_dealloc(C)
  call tensor_free(Co)
  call tensor_free(Cv)


end subroutine get_CIS_coeff_for_CC_vector


   !> \brief:  Write singles excitation vectors to disk
   !> \author: Pablo Baudin
   !> \date:   Mar. 2016
subroutine lofex_write_cc_vector_ao(b1,M,ccmodel,eival,nb,Co,Cv,frag,mol,lofex_data,StateIdx)

  implicit none

  !> Number of converged vector and ccmodel
  integer,intent(in) :: M, ccmodel
  !> Singles components of start vectors
  type(tensor),intent(inout) :: b1(M)
  !> Eigenvalues for start vectors
  real(realk),intent(inout) :: eival(M)
  !> Number of basis function
  integer,intent(in) :: nb
  !> transformation matrices from pseudo-canonical space to AO
  type(tensor),intent(in) :: Co, Cv
  !> DEC/LoFEx fragment
  type(decfrag), intent(in), optional :: frag
  !> Full molecule info
  type(fullmolecule), intent(in), optional :: mol
  !> lofex info
  type(lofex_item), intent(in), optional :: lofex_data
  !> b1 only contains one state with full dimensions corresponding to this state index
  integer, intent(in),optional :: StateIdx

  real(realk), pointer :: vector(:,:), tmp(:,:)
  integer :: funit, ivec, nv, no, nbf, i1, i2, fulli1, fulli2
  character(40) :: filename


  funit = -1
  ! The CCS file needs to have a different name not to be overwritten
  ! in the first lofex iteration as it is needed to generate the 
  ! orbital space (NTLMO) and starting vector for each new state.
  if ((ccmodel==MODEL_CCS).and.(DECinfo%full_molecular_cc)) then
     filename = "ccs_rsp_eigenvecs_ao.restart"
  else if ((DECinfo%lofex%nto_cc2) .and. (DECinfo%full_molecular_cc)) then
     filename = "ccs_rsp_eigenvecs_ao.restart"
  else
     filename = "cc_rsp_eigenvecs_ao.restart"
  end if
  call lsopen(funit,filename,'unknown','unformatted')
  rewind(funit)

  nv = tensor_get_dims_idx(b1(1),1)
  no = tensor_get_dims_idx(b1(1),2)

  ! Write information to file
  OneState: if(present(StateIdx)) then
     ! Write one state with index "StateIdx" to file
     write(funit) int(1,kind=long) ! number of vectors written
     write(funit) int(StateIdx,kind=long) ! state correponding to vector
     write(funit) eival(1) ! excitation energy corresponding to vector
     write(funit) int(nb,kind=long) ! first dimension of vector
     write(funit) int(nb,kind=long) ! second dimension of vector
     call mem_alloc(vector,nb,nb)
     call dec_diff_basis_transform2(nb,nv,no,Cv%p%p,Co%p%p,b1(1)%p%p,vector)
     write(funit) vector ! vector itself
     call mem_dealloc(vector) 

  else
     ! StateIdx not present, distiguish between LoFEx and full

     if (DECinfo%do_lofex) then
        if (.not.present(frag)) call lsquit("cc_write_singles_vector: &
             &inconsistent input with LoFEx 1",DECinfo%output)
        if (.not.present(mol)) call lsquit("cc_write_singles_vector: &
             &inconsistent input with LoFEx 2",DECinfo%output)
        if (.not.present(lofex_data)) call lsquit("cc_write_singles_vector: &
             &inconsistent input with LoFEx 3",DECinfo%output)

        nbf = mol%nbasis

        ! write only first vector
        write(funit) int(1,kind=long) ! number of vectors written
        write(funit) int(lofex_data%iexc,kind=long) ! state correponsding to vector
        write(funit) eival(1) ! excitation energy corresponding to vector
        write(funit) int(nbf,kind=long) ! first dimension of vector
        write(funit) int(nbf,kind=long) ! second dimension of vector

        ! allocate vector in frag dim and transform to AO basis
        call mem_alloc(vector,nb,nb) 
        call dec_diff_basis_transform2(nb,nv,no,Cv%p%p,Co%p%p,b1(1)%p%p,vector)
        ! vector written to disk needs to have full dimenssions
        call mem_alloc(tmp,nbf,nbf) 
        tmp = 0.0_realk

        ! loop over reduced dim
        do i2=1,nb
           fulli2 = frag%basis_idx(i2)
           do i1=1,nb
              fulli1 = frag%basis_idx(i1)
              ! Set quantity in full vector
              tmp(fulli1,fulli2) = vector(i1,i2)
           end do
        end do

        write(funit) tmp ! write vector to disk
        call mem_dealloc(tmp) 
        call mem_dealloc(vector) 

     else
        call mem_alloc(vector,nb,nb)

        ! write all vectors
        write(funit) int(M,kind=long) ! number of vectors written

        do ivec=1,M
           write(funit) int(ivec,kind=long) ! state correponding to vector
           write(funit) eival(ivec) ! excitation energy corresponding to vector
           write(funit) int(nb,kind=long) ! first dimension of vector
           write(funit) int(nb,kind=long) ! second dimension of vector

           call dec_diff_basis_transform2(nb,nv,no,Cv%p%p,Co%p%p,b1(ivec)%p%p,vector)
           write(funit) vector ! vector itself
        end do
        call mem_dealloc(vector) 

     end if

  end if OneState

  call lsclose(funit,'KEEP')

end subroutine lofex_write_cc_vector_ao


   subroutine lofex_build_inv_overlap_matrix(n,incl,B,Sinv)

      implicit none

      !> number of vectors in B
      integer, intent(in) :: n
      !> which vector to consider
      logical, pointer, intent(inout) :: incl(:)
      !> set of previous vectors
      type(tensor), intent(in) :: B(:)
      !> Invert of overlap matrix of previous roots
      real(realk), pointer, intent(inout) :: Sinv(:,:)

      real(realk), pointer :: S(:,:)
      integer :: i,j, ii,jj,Neff

      if (n<1) return

      ! find vectors with significant contribution in current space
      call mem_alloc(incl,n)
      incl = .false.
      Neff = 0
      do i=1,n
         if (tensor_norm(B(i))>DECinfo%lofex%proj_thres) then 
            incl(i) = .true.
            Neff = Neff + 1
         end if
      end do

      call  mem_alloc(S,Neff,Neff)
      S = 0.0e0_realk

      ! get overlap matrix
      jj = 0
      do j=1,n
         if (.not.incl(j)) cycle
         jj = jj + 1

         ii = 0
         do i=1,n
            if (.not.incl(i)) cycle
            ii = ii + 1

            S(ii,jj) = tensor_ddot(B(i),B(j))

         end do
      end do

      ! invert matrix
      call  mem_alloc(Sinv,Neff,Neff)
      Sinv = 0.0_realk
      if (Neff>0) call invert_matrix(S,Sinv,Neff)
      call mem_dealloc(S)

   end subroutine lofex_build_inv_overlap_matrix


   !> \brief:  Project out n vectors B(i) from a given vector V
   !        
   !           V := V - sum_ij B(i) S_ij^-1 B(j)^T V
   !           S_ij = B(i)^T B(j)  ! denoted div
   !           B(j)^T V            ! denoted coef
   !
   !> \author: Pablo Baudin
   !> \date:   Apr. 2016
   subroutine lofex_project_out_previous_roots(n,incl,B,Sinv,V)

      implicit none

      !> number of vectors in B
      integer, intent(in) :: n
      !> which vector to consider
      logical, intent(in) :: incl(n)
      !> set of vectors to project out
      type(tensor), intent(in) :: B(n)
      !> Invert of overlap matrix of previous roots
      real(realk), intent(in) :: Sinv(:,:)
      !> vector to be orthogonalized
      type(tensor), intent(inout) :: V

      real(realk) :: div, coef, factor
      integer :: i,j, ii, jj

      jj = 0
      do j=1,n
         if (.not.incl(j)) cycle
         jj = jj + 1
         coef = tensor_ddot(B(j),V)

         ii = 0
         do i=1,n
            if (.not.incl(i)) cycle
            ii = ii + 1

            ! the previous vector are not usually orthonormal in the
            ! current space, so we use the inverse of the overlap matrix 
            factor = -coef*Sinv(ii,jj)
            call tensor_add(V, factor, B(i))
         end do
      end do

   end subroutine lofex_project_out_previous_roots



! Project out previously determined states from input singles vector AND normalize
! input singles vector after that. All quantities are in the full basis.
! If iexc=1, we just normalize since there is no previous roots to project out.
! Kasper Kristensen
! January 2017
subroutine project_out_previous_states_full(iexc,nb,no,nv,S,C,R1track)
  implicit none
  !> Index for transition corresponding R1track output vector
  integer,intent(in) :: iexc
  !> Number of basis functions, occupied MOs, virtual MOs (no is #valence orbitals for frozen core)
  integer,intent(in) :: nb,no,nv
  !> Overlap matrix in AO basis
  real(realk),intent(in) :: S(nb,nb)
  !> MO coefficients in MO basis
  real(realk),intent(in) :: C(nb,no+nv)
  !> Vector for which we want to project out previous roots
  type(tensor),intent(inout) :: R1track
  type(tensor),pointer :: b1_prev(:)
  integer :: nprev,i,nm
  logical :: bg,local
  logical, pointer :: incl(:)
  real(realk), pointer :: Sinv(:,:)
  
  ! Initialize stuff
  bg = .false. !FIXME: reactivate bg buffer if needed 
  local = set_default_local_argument()
  nm = no+nv

  ! Project out previously determined roots from new tracking vector
  ! (this will probably change things very little since the CC vector
  !  is already orthogonal to the previously determined states within the XOS
  ! So it should also be orthogonal in the full space - but we do it here to make sure
  ! that the new tracking vector is exactly orthogonal to the precious roots.
  if(iexc>1) then
     ! Number of previously determined roots (current state index minus 1)
     nprev = iexc - 1
     call mem_alloc(b1_prev,nprev)
     do i=1,nprev
        call tensor_minit(b1_prev(i),[nv,no],local=local,&
             & Ttype=TT_DenseReplicatedTensor,bg=bg,label='b1_prev')
     end do
     ! Get previous roots in canonical MO basis by reading from file
     call lofex_read_previous_roots_ao_to_mo(nb,nm,no,nv,S,C,nprev,b1_prev)

     ! Build inverse overlap matrix for previous solutions
     ! (it is in principle the unit matrix but there can be a little noise
     !  because we fit the MOs so we do it to be sure the projection is clean)
     call lofex_build_inv_overlap_matrix(nprev,incl,b1_prev,Sinv)

     ! Sanity check - all CC vectors should be included in the full space
     if(.not. all(incl)) then
        print *, 'incl ', incl
        call lsquit('project_out_previous_states_full: Not all CC states are included.',-1)
     end if

     ! Project out previous vectors from R1track
     call lofex_project_out_previous_roots(nprev,incl,b1_prev,Sinv,R1track)

     do i=1,nprev
        call tensor_free(b1_prev(i))
     end do
     call mem_dealloc(b1_prev)
     call mem_dealloc(Sinv)
     call mem_dealloc(incl)
  end if


  ! Normalize new tracking vector
  call normalize_matrix_real(nv,no,R1track%p%p)

end subroutine project_out_previous_states_full



! Generate reduced CCS-NTO/LMO orbital space to used CIS(D')-NTO genetation by:
! 1. Define set of atomic orbitals for the "important" CCS-NTOs 
! 2. Occupied orbitals
!    a) Localize the "unimportant" CCS-NTOs
!    b) include localized occ orbitals based on their overlap with the AOs in (1) and Fock elements
! 3. Virtual orbitals
!    a) Generate projected atomic orbitals (PAOs) for "unimportant" CCS-NTOs
!    b) choose subset of PAOs based on their overlap with the AOs in (1) 
!    c) Remove redundancies and orthonormalize subset of PAOs (--> OPAOs)
!    d) include OPAOs based on Fock matrix elements
!
! Kasper Kristensen
! February 2017
subroutine generate_ccs_lmo_space_for_cisdp_ntos(no,nv,nb,eivalo,eivalv,S,fock,&
     & lsit,config,noRED,nvRED,CoCCS,CvCCS)
  implicit none
  ! Number of occupied/virtual orbitals and basis functions
  ! (no is only valence orbitals for frozen core)
  integer,intent(in) :: no,nv,nb
  ! Occupied/virtual CCS-NTO eigenvalues
  real(realk),intent(in) :: eivalo(no), eivalv(nv)
  ! AO overlap matrix S
  real(realk),intent(in) :: S(nb,nb)
  !> ao fock matrix
  real(realk), intent(in) :: fock(nb,nb)
  !> LS item with information needed for localization
  type(lsitem), intent(inout) :: lsit
  !> General configuration settings
  type(configItem), intent(inout) :: config
  !> Reduced number of occ/virt orbitals
  integer,intent(inout) :: noRED,nvRED
  !> Input: Occupied/virtual MO coefficients in CCS-NTO basis
  !> Output: the first noRED/nvRED columns contain the relevant occ/virt MO coefficients in red space.
  !>         (the last no-RED/nv-nvRED columns are zero)
  real(realk),intent(inout) :: CoCCS(nb,no), CvCCS(nb,nv)
  logical :: occ_listCCS(no), vir_listCCS(nv)
  integer :: i,j,a, noCCS,nvCCS,idx,nmCCS,nolmo,dummy,nOPAO
  real(realk) :: thres,thesum
  real(realk),pointer:: CmCCS(:,:),Shalf(:,:),Clmo(:,:),f_tmp(:,:),CvSUB(:,:),CPAO(:,:),tmp(:,:)
  logical,pointer :: CCS_AE(:),orbital_extents(:,:),PAO_list(:)
  type(matrix) :: tmp_mat
  logical :: include_orb

  if(no >= nv) then
     write(DECinfo%output,*) 'WARNING - more occupied than virtual orbitals'
     write(DECinfo%output,*) 'WARNING - no savings possible in NTO summation restriction!'
     noRED=no
     nvRED=nv
     return
  end if
  

  ! *************************************************************
  ! 1. Define set of atomic orbitals for the "important" CCS-NTOs
  ! *************************************************************

  ! Init stuff
  occ_listCCS=.false.
  vir_listCCS=.false.
  thres = 1.0_realk - DECinfo%lofex%nto_thr

  ! Include occupied orbitals until CCS-NTO eigenvalues sum up to threshold
  thesum=0.0_realk
  iloop: do i=no,1,-1   ! Start loop with the largest eigenvalues
     thesum = thesum + eivalo(i)
     occ_listCCS(i) = .true.
     if(thesum > thres) exit iloop
  end do iloop

  ! Include virtual orbitals until CCS-NTO eigenvalues sum up to threshold
  thesum=0.0_realk
  aloop: do a=nv,1,-1   ! Start loop with the largest eigenvalues
     thesum = thesum + eivalv(a)
     vir_listCCS(a) = .true.
     if(thesum > thres) exit aloop
  end do aloop

  ! Number of important occ/vir CCS-NTOs 
  noCCS= count(occ_listCCS)
  nvCCS= count(vir_listCCS)

  if(noCCS==no .and. nvCCS==nv) then
     ! No savings possible
     write(DECinfo%output,*) 'No savings possible in NTO summation restriction'
     noRED=no
     nvRED=nv
     return
  end if

  ! Calculate Lowdin charges of important CCS-NTOs
  ! ----------------------------------------------
  ! Number of important CCS-NTOs
  nmCCS = noCCS + nvCCS

  ! Subset of important CCS-NTOs
  call mem_alloc(CmCCS,nb,nmCCS)
  idx=0
  do i=1,no
     if(occ_listCCS(i)) then
        idx=idx+1
        CmCCS(:,idx) = CoCCS(:,i)
     end if
  end do
  do i=1,nv
     if(vir_listCCS(i)) then
        idx=idx+1
        CmCCS(:,idx) = CvCCS(:,i)
     end if
  end do

  ! Get S^{1/2} matrix 
  call mem_alloc(Shalf,nb,nb)
  call get_power_of_symmetric_matrix(nb,0.5E0_realk,S,Shalf)

  ! Find orbital extents for the important CCS-NTOs
  call mem_alloc(orbital_extents,nb,nmCCS)
  call lofex_orbital_extents(nmCCS,nb,Shalf,CmCCS,orbital_extents)
  call mem_dealloc(CmCCS)

  ! Union of orbital extents --> CCS atomic extent
  call mem_alloc(CCS_AE,nb)
  CCS_AE=.false.
  do i=1,nmCCS
     do j=1,nb
        if(orbital_extents(j,i)) then
           CCS_AE(j) = .true.
        end if
     end do
  end do
  call mem_dealloc(orbital_extents)
  write(DECinfo%output,'(1X,a,2i8)') 'Total number of AOs / CCS atomic extent', nb,count(CCS_AE)




  ! ************************************************
  ! 2. Occupied orbitals: Localize and choose subset
  ! ************************************************

  ! a) Localize the "unimportant" CCS-NTOs
  ! --------------------------------------

  ! Number of occ orbitals to localize: Total occ - important CCS-NTOs
  nolmo = no - noCCS

LocalizeOcc1: if(nolmo>0) then

  ! Copy occ orbitals to be localized and convert to matrix format (yes it's ugly...)
  call mem_alloc(Clmo,nb,nolmo)
  idx=0
  do i=1,no
     if(.not. occ_listCCS(i)) then
        idx=idx+1
        Clmo(:,idx) = CoCCS(:,i)
     end if
  end do
  call mat_init(tmp_mat,nb,nolmo)
  call mat_set_from_full(Clmo,1.0_realk,tmp_mat)

  ! Localize 
  ! (use trick where we set second argument to zero such that it localizes all input orbitals together,
  !  i.e., no core-valence-virtual separation)
  dummy=0
  call optimloc(tmp_mat,dummy,config%decomp%cfg_mlo_m,lsit,config%davidOrbLoc)

  ! Convert back to Fortran format
  call mat_to_full(tmp_mat,1.0_realk,Clmo)
  call mat_free(tmp_mat)

end if LocalizeOcc1



  ! b) include localized occ orbitals based on their overlap with the AOs in (1) and Fock elements
  ! ----------------------------------------------------------------------------------------------

  ! Put the important occupied CCS-NTO first in output matrix
  call mem_alloc(tmp,nb,noCCS)
  idx=0
  do i=1,no
     if(occ_listCCS(i)) then
        idx=idx+1
        tmp(:,idx) = CoCCS(:,i)
     end if
     CoCCS(:,i) = 0.0_realk
  end do
  do i=1,noCCS
     CoCCS(:,i) = tmp(:,i)
  end do
  call mem_dealloc(tmp)

LocalizeOcc2: if(nolmo>0) then

  ! Calculate orbital extents of the localized occ orbitals
  call mem_alloc(orbital_extents,nb,nolmo)
  call lofex_orbital_extents(nolmo,nb,Shalf,Clmo,orbital_extents)

  ! Fock matrix block for localized occ orbitals
  call mem_alloc(f_tmp,nolmo,nolmo)
  call dec_simple_basis_transform1(nb,nolmo,Clmo,fock,f_tmp)

  ! Include occupied LMOs if they have at least one atomic function in common with the
  ! atomic extent for the important CCS-NTOs AND the Fock matrix element is below threshold
  idx=noCCS
  do i=1,nolmo

     include_orb=.false.
     do j=1,nb
        if(    ( orbital_extents(j,i) .and. CCS_AE(j) ) .and. &
             & ( abs(f_tmp(i,i)) < DECinfo%lofex%Fd_thr) ) then
           ! Overlap of orbital extents and diagonal Fock element below threshold
           ! ---> include orbital "i"
           include_orb=.true.
        end if
     end do

     ! Put localized orbital "i" into next position in occupied output matrix CoCCS
     if(include_orb) then
        idx=idx+1
        CoCCS(:,idx)= Clmo(:,i)
     end if

  end do
  ! Number of occupied orbitals in reduced space
  noRED = idx

  call mem_dealloc(f_tmp)
  call mem_dealloc(Clmo)
  call mem_dealloc(orbital_extents)

else
   noRED=no
end if LocalizeOcc2


  ! ****************************************************************************
  ! 3. Virtual orbitals: Get PAO subset, remove redundancies, and orthonormalize
  ! ****************************************************************************


  ! a) Generate projected atomic orbitals (PAOs) for "unimportant" CCS-NTOs
  ! -----------------------------------------------------------------------

  ! Copy subset of important virtual orbitals in CCS-NTO basis
  call mem_alloc(CvSUB,nb,nvCCS)
  idx=0
  do i=1,nv
     if(vir_listCCS(i)) then
        idx=idx+1
        CvSUB(:,idx) = CvCCS(:,i)
     end if
  end do

  ! Generate redudant and nonortogonal PAOs 
  call mem_alloc(CPAO,nb,nb)
  call generate_CCS_PAOs(no,nv,nb,nvCCS,S,CvSUB,CPAO)
  call mem_dealloc(CvSUB)


  ! b) choose subset of PAOs based on their overlap with the AOs in (1) 
  ! -------------------------------------------------------------------

  ! Get orbital extents for PAOs
  call mem_alloc(orbital_extents,nb,nb)
  call lofex_orbital_extents(nb,nb,Shalf,CPAO,orbital_extents)


  call mem_alloc(PAO_list,nb)
  PAO_list=.false.

  ! Include PAO if it has at least one atomic function in common with the
  ! atomic extent for the important CCS-NTOs
  do i=1,nb  ! PAO index
     do j=1,nb  ! AO index
        if(  ( orbital_extents(j,i) .and. CCS_AE(j) ) ) then
           ! Overlap of orbital extents ---> include PAO "i"
           PAO_list(i) = .true.
        end if
     end do
  end do
  call mem_dealloc(orbital_extents)


  ! c) Remove redundancies and orthonormalize subset of PAOs (--> OPAOs)
  ! --------------------------------------------------------------------

  if(nv > nvCCS) then
     call PAO_subset_nonredudant_orthonormal(nb,S,PAO_list,nOPAO,CPAO)
  else
     nOPAO=0
  end if
  ! --> Now the first nOPAO columns of CPAO contains orthonormalized, nonredudant PAOs (OPAOs)


  ! d) include OPAOs based on their overlap with the AOs in (1) and Fock elements
  ! -----------------------------------------------------------------------------

  ! Put the important virtual CCS-NTO first in output matrix
  call mem_alloc(tmp,nb,nvCCS)
  idx=0
  do i=1,nv
     if(vir_listCCS(i)) then
        idx=idx+1
        tmp(:,idx) = CvCCS(:,i)
     end if
     CvCCS(:,i) = 0.0_realk
  end do
  do i=1,nvCCS
     CvCCS(:,i) = tmp(:,i)
  end do
  call mem_dealloc(tmp)


IncludeOPAOs: if(nv > nvCCS) then

  ! Calculate orbital extents of the OPAOs
  call mem_alloc(orbital_extents,nb,nOPAO)
  call lofex_orbital_extents(nOPAO,nb,Shalf,CPAO(:,1:nOPAO),orbital_extents)

  ! Fock matrix block for OPAOs
  call mem_alloc(f_tmp,nOPAO,nOPAO)
  call dec_simple_basis_transform1(nb,nOPAO,CPAO(:,1:nOPAO),fock,f_tmp)

  ! Include OPAOs if they have at least one atomic function in common with the
  ! atomic extent for the important CCS-NTOs AND the Fock matrix element is below threshold
  idx=nvCCS
  do i=1,nOPAO

     include_orb=.false.
     do j=1,nb
        if(    ( orbital_extents(j,i) .and. CCS_AE(j) ) .and. &
             & ( abs(f_tmp(i,i)) < DECinfo%lofex%Fd_thr) ) then
           ! Overlap of orbital extents and diagonal Fock element below threshold
           ! ---> include orbital "i"
           include_orb=.true.
        end if
     end do

     ! Put OPAO "i" into next position in virtual output matrix CvCCS
     if(include_orb) then
        idx=idx+1
        CvCCS(:,idx)= CPAO(:,i)
     end if

  end do
  ! Number of virtual orbitals in reduced space
  nvRED = idx

  write(DECinfo%output,'(1X,a,2i7)') 'RED. DIMENSIONS OCC CCS/TOT ', noCCS,noRED
  write(DECinfo%output,'(1X,a,2i7)') 'RED. DIMENSIONS VIR CCS/TOT ', nvCCS,nvRED

  call mem_dealloc(orbital_extents)
  call mem_dealloc(f_tmp)

else
   nvRED=nv
end if IncludeOPAOs

  call mem_dealloc(PAO_list)
  call mem_dealloc(CPAO)
  call mem_dealloc(CCS_AE)
  call mem_dealloc(Shalf)

end subroutine generate_ccs_lmo_space_for_cisdp_ntos





! Define orbital extents for general set of MOs using the standard DEC style 
! (see appendix in The Journal of Chemical Physics 144, 164116 (2016))
! Kasper Kristensen
! February 2017
subroutine lofex_orbital_extents(nm,nb,Shalf,Cm,orbital_extents)

  implicit none
  ! Number of atomic functions and MOs to consider
  integer,intent(in) :: nb,nm
  ! AO overlap matrix S to power 1/2, S^{1/2}
  real(realk),intent(in) :: Shalf(nb,nb)
  !> MO coefficients 
  real(realk),intent(in) :: Cm(nb,nm)
  ! List of atomic orbitals to include for each of the nm orbitals
  logical,intent(inout) :: orbital_extents(nb,nm)
  integer :: i,j,idx
  real(realk) :: acc,err
  real(realk),pointer:: tmp(:,:),Lowdin(:)
  integer,pointer :: basis_idx(:)


  ! tmp = S^{1/2} Cm
  call mem_alloc(tmp,nb,nm)
  call dec_simple_dgemm(nb,nb,nm,Shalf,Cm,tmp,'n','n')

  ! Find orbital extent for all MOs and determine union
  call mem_alloc(lowdin,nb)
  call mem_alloc(basis_idx,nb)
  orbital_extents=.false.
  do i=1,nm
     ! Calculate Lowdin charges for orbital "i"
     call GetLowdinVector(i,nb,nm,tmp,lowdin)
     ! Sort according to charges
     call real_inv_sort_with_tracking(lowdin,basis_idx,nb)

     ! Include atomic functions in atomic extent until Lowdin charges sum op to 1 - threshold
     acc = 0.0_realk
     IncludeAO: do j=1,nb
        idx = basis_idx(j)  ! Index for basis function
        acc = acc + lowdin(idx)  ! accumulated sum
        err = 1.0_realk - acc  ! error with current accumulated sum
        orbital_extents(idx,i) = .true.
        if(err < DECinfo%simple_orbital_threshold) then
           exit IncludeAO
        end if
     end do IncludeAO
  end do

  call mem_dealloc(tmp)
  call mem_dealloc(basis_idx)
  call mem_dealloc(Lowdin)

end subroutine lofex_orbital_extents






! Calculate logical lists defining which occupied/virtual orbitals should be 
! included in the summation restriction when the CIS(D') density matrices
! are calculated. All quantities are expressed in CCS-NTO basis. 
! Criterion for including orbitals:
! 
! 1. Include orbitals until until CCS-NTO eigenvalues sum up one minus nto_thr
! 2. Include additional orbital "i" if 
!    a) max absolute overlap of "i" with an orbital included in point 1 is above
!       abso-threshold
!    AND
!    b) diagonal Fock element for "i" minus Fermi energy is below Fd-threshold      
! Kasper Kristensen
! February 2017
subroutine cisdp_nto_list(nb,no,nv,eoccCCS,evirCCS,eivalo,eivalv,lsit,&
     & CoCCS,CvCCS,occ_list,vir_list)
  implicit none
  ! Number of basis functions and occupied/virtual orbitals in full molecule 
  ! (nocc is only valence orbitals for frozen core)
  integer,intent(in) :: nb,no,nv
  ! Diagonal Fock matrix eigenvalues in CCS-NTO basis
  real(realk),intent(in) :: eoccCCS(no), evirCCS(nv)
  ! Occupied/virtual CIS-NTO eigenvalues (should be identical but we keep it general)
  real(realk),intent(in) :: eivalo(no), eivalv(nv)
  !> LS item with information needed for integrals
  type(lsitem), intent(inout) :: lsit
  !> Occupied/virtual MO coefficients in CCS-NTO basis
  real(realk),intent(in) :: CoCCS(nb,no), CvCCS(nb,nv)
  ! List of which occupied/virtual orbitals should be summation when CIS(D') density
  ! matrices are calculated.
  logical,intent(inout) :: occ_list(no), vir_list(nv)
  logical :: occ_list1(no), vir_list1(nv)
  integer :: i,j,a,b
  real(realk) :: eHOMO, eLUMO, eF,thres,thesum,maxABSO
  logical :: DOI
  real(realk),pointer :: ov_abs_overlap(:,:),oo_abs_overlap(:,:),vv_abs_overlap(:,:)

  ! Init stuff
  occ_list=.false.
  vir_list=.false.
  thres = 1.0_realk - DECinfo%lofex%nto_thr

  ! Include occupied orbitals until CCS-NTO eigenvalues sum up to threshold
  thesum=0.0_realk
  iloop: do i=no,1,-1   ! Start loop with the largest eigenvalues
     thesum = thesum + eivalo(i)
     occ_list(i) = .true.
     if(thesum > thres) exit iloop
  end do iloop

  ! Include virtual orbitals until CCS-NTO eigenvalues sum up to threshold
  thesum=0.0_realk
  aloop: do a=nv,1,-1   ! Start loop with the largest eigenvalues
     thesum = thesum + eivalv(a)
     vir_list(a) = .true.
     if(thesum > thres) exit aloop
  end do aloop

  ! Save occ and virt lists based on CCS-NTO eigenvalues
  occ_list1 = occ_list
  vir_list1 = vir_list


  ! Calculate absolute overlap integrals
  ! ************************************
  call mem_alloc(ov_abs_overlap,no,nv)
  call mem_alloc(oo_abs_overlap,no,no)
  call mem_alloc(vv_abs_overlap,nv,nv)
  ov_abs_overlap=0.0E0_realk
  oo_abs_overlap=0.0E0_realk
  vv_abs_overlap=0.0E0_realk
  DOI = .FALSE.

  ! KK quick fix to DFT grid issue (better solution is under construction by TK)
  lsit%SETTING%scheme%DFT%GridObject(grid_absval)%GRIDDONE = 0
  lsit%SETTING%scheme%DFT%GridDone = 0
  call II_get_AbsoluteValue_overlap(DECinfo%output,6,lsit%SETTING,nb,&
       & no,nv,CoCCS,CvCCS,ov_abs_overlap,DOI)
  call II_get_AbsoluteValue_overlap(DECinfo%output,6,lsit%SETTING,nb,&
       & no,no,CoCCS,CoCCS,oo_abs_overlap,DOI)
  call II_get_AbsoluteValue_overlap(DECinfo%output,6,lsit%SETTING,nb,&
       & nv,nv,CvCCS,CvCCS,vv_abs_overlap,DOI)

  do i=1,no
     do j=1,no
        write(DECinfo%output,'(1X,a,2i6,F20.10)') 'ABSOO', i,j,oo_abs_overlap(i,j)
     end do
  end do
  do i=1,no
     do j=1,nv
        write(DECinfo%output,'(1X,a,2i6,F20.10)') 'ABSOV', i,j,ov_abs_overlap(i,j)
     end do
  end do
  do i=1,nv
     do j=1,nv
        write(DECinfo%output,'(1X,a,2i6,F20.10)') 'ABSVV', i,j,vv_abs_overlap(i,j)
     end do
  end do


  ! Fermi energy in CCS-NTO basis
  ! *****************************

  ! "HOMO" in CCS-NTO basis (largest diagonal occupied Fock element)
  eHOMO=eoccCCS(1)
  do i=2,no
     eHOMO = max(eHOMO,eoccCCS(i))
  end do
  ! "LUMO" in CCS-NTO basis (smallest diagonal virtual Fock element)
  eLUMO=evirCCS(1)
  do i=2,nv
     eLUMO = min(eLUMO,evirCCS(i))
  end do
  ! "Fermi" energy in CCS-NTO basis (energy halfway between "HOMO" and "LUMO")
  eF = eHOMO + 0.5_realk * (eLUMO - eHOMO)


  do i=1,no
     write(DECinfo%output,'(1X,a,i6,F20.10)') 'FOO', i, eoccCCS(i)-eF
  end do
  do i=1,nv
     write(DECinfo%output,'(1X,a,i6,F20.10)') 'FVV', i, evirCCS(i)-eF
  end do

  
  ! Include more occupied orbitals
  ! ******************************

  do i=1,no

     ! If occupied orbital "i" is not included already, check whether to include it
     IsOccIncluded: if(.not. occ_list1(i)) then

        ! find maxium absolute overlap between occupied "i"
        ! and one of the orbitals included based on CCS-NTO eigenvalues
        maxABSO=0.0_realk
        do j=1,no
           if(occ_list1(j)) then ! occupied "j" is included based on CCS-NTO
              maxABSO = max(maxABSO,oo_abs_overlap(j,i))
           end if
        end do
        do a=1,nv
           if(vir_list1(a)) then ! virtual "a" is included based on CCS-NTO
              maxABSO = max(maxABSO,ov_abs_overlap(i,a))
           end if
        end do

        ! Include occupied "i" if maximum absolute overlap is above abso-threshold
        ! and diagonal Fock element minus Fermi energy is below Fd-threshold
        if( ( abs(eoccCCS(i)-eF) < DECinfo%lofex%Fd_thr ) .and. &
             & ( maxABSO > DECinfo%lofex%abso_thr ) ) then
           occ_list(i) = .true.
        end if

     end if IsOccIncluded

  end do



  ! Include more virtual orbitals
  ! ******************************

  do a=1,nv

     ! If virtual orbital "a" is not included already, check whether to include it
     IsVirIncluded: if(.not. vir_list1(a)) then

        ! find maxium absolute overlap between virtual "a"
        ! and one of the orbitals included based on CCS-NTO eigenvalues
        maxABSO=0.0_realk
        do j=1,no
           if(occ_list1(j)) then ! occupied "j" is included based on CCS-NTO
              maxABSO = max(maxABSO,ov_abs_overlap(j,a))
           end if
        end do
        do b=1,nv
           if(vir_list1(b)) then ! virtual "b" is included based on CCS-NTO
              maxABSO = max(maxABSO,vv_abs_overlap(b,a))
           end if
        end do

        ! Include virtual "a" if maximum absolute overlap is above abso-threshold
        ! and diagonal Fock element minus Fermi energy is below Fd-threshold
        if( ( abs(evirCCS(a)-eF) < DECinfo%lofex%Fd_thr ) .and. &
             & ( maxABSO > DECinfo%lofex%abso_thr ) ) then
           vir_list(a) = .true.
        end if

     end if IsVirIncluded

  end do

  write(DECinfo%output,'(1X,a,2i8)') 'CISDP OCC before/after', &
       & count(occ_list1),count(occ_list)
  write(DECinfo%output,'(1X,a,2i8)') 'CISDP VIR before/after', &
       & count(vir_list1),count(vir_list)


  call mem_dealloc(ov_abs_overlap)
  call mem_dealloc(oo_abs_overlap)
  call mem_dealloc(vv_abs_overlap)

end subroutine cisdp_nto_list


! Generate virtual orbitals spanning the part of the virtual space with
! zero CCS-NTO eigenvalues by projecting all occupied orbitals 
! AND "important" virtual orbitals in CCS-NTO basis
! Kasper Kristensen
! February 2017
subroutine generate_CCS_PAOs(no,nv,nb,nvCCS,S,CvCCS,CPAO)
  implicit none
  ! Number of occupied/virtual orbitals and basis functions
  ! (no is only valence orbitals for frozen core)
  integer,intent(in) :: no,nv,nb
  ! Number of important virtual CCS-orbitals (nvCCS must be below or equal to no)
  integer,intent(in) :: nvCCS
  ! AO overlap matrix S
  real(realk),intent(in) :: S(nb,nb)
  ! Virtual MO coefficients for important CCS-NTOs
  real(realk),intent(in) :: CvCCS(nb,nvCCS)
  ! Nonorthogonal and redundant PAOs
  real(realk),intent(inout) :: CPAO(nb,nb)
  real(realk),pointer :: Docc(:,:), Dvir(:,:), CvCCS2(:,:),D(:,:),DS(:,:)
  integer :: funit,nrow,ncol,i,j


  ! Read (occupied) HF density matrix from file
  ! -------------------------------------------
  call mem_alloc(Docc,nb,nb)
  funit = -1
  call lsopen(funit,'dens.restart','old','unformatted')
  call read_64bit_to_int(funit,nrow)
  call read_64bit_to_int(funit,ncol)
  if (nrow==nb .and. ncol==nb ) then
     read(funit) Docc
  else
     call lsquit('generate_CCS_PAOs: Density matrix dimension mismatch!',-1)
  end if
  call lsclose(funit,'KEEP')


  ! Construct virtual density matrix for the important virtual CCS-NTOs
  ! -------------------------------------------------------------------

  ! Copy of virtual orbitals with nonzero eigenvalues
  call mem_alloc(CvCCS2,nb,nvCCS)
  do i=1,nvCCS
     CvCCS2(:,i) = CvCCS(:,i)
  end do

  ! Virtual density matrix
  call mem_alloc(Dvir,nb,nb)
  call dec_simple_dgemm(nb,nvCCS,nb,CvCCS,CvCCS2,Dvir,'n','t')
  call mem_dealloc(CvCCS2)

  ! Density matrix for both occupied orbitals and virtuals with nonzero eigenvalues
  call mem_alloc(D,nb,nb)
  do j=1,nb
     do i=1,nb
        D(i,j) = Docc(i,j) + Dvir(i,j)
     end do
  end do
  call mem_dealloc(Docc)
  call mem_dealloc(Dvir)

  ! Projector onto the occ-vir space with nonzero eigenvalues: DS
  call mem_alloc(DS,nb,nb)
  call dec_simple_dgemm(nb,nb,nb,D,S,DS,'n','n')
  call mem_dealloc(D)

  ! Coefficient matrix for nonorthogonal, redundant PAOs: CPAO = 1 -DS
  CPAO = 0.0_realk
  do j=1,nb
     do i=1,nb
        CPAO(i,j) = - DS(i,j)
     end do
     CPAO(j,j) = 1.0_realk + CPAO(j,j) 
  end do
  call mem_dealloc(DS)

end subroutine generate_CCS_PAOs




! For subset of PAOs, remove redundancies and make them orthonormal
! Kasper Kristensen
! February 2017
subroutine PAO_subset_nonredudant_orthonormal(nb,S,PAO_list,nOPAO,CPAO)
  implicit none
  ! Number of basis functions
  ! (no is only valence orbitals for frozen core)
  integer,intent(in) :: nb
  ! AO overlap matrix S
  real(realk),intent(in) :: S(nb,nb)
  ! Logical list defining the subset of PAOs of interest
  logical,intent(in) :: PAO_list(nb)
  ! Number of nonredundant ortogonalized PAOs (OPAOs)
  integer,intent(inout) :: nOPAO
  ! Input: Nonorthogonal and redundant PAOs
  ! Output: The first nOPAO columns contain the coefficients for the nonredundant
  !         and orthonormalized PAOs
  !         (the last nb-nOPAO columns contain zeroes)
  real(realk),intent(inout) :: CPAO(nb,nb)
  real(realk),pointer :: U(:,:),lambda(:),tmp(:,:), CPAOsub(:,:), Cort(:,:)
  logical,pointer :: nonred_list(:)
  real(realk) :: scal,thr
  integer :: i,j,nSUB,idx


  ! PAO subset of interest
  nSUB = count(PAO_list)
  call mem_alloc(CPAOsub,nb,nSUB)
  idx=0
  do i=1,nb
     if(PAO_list(i)) then
        idx = idx + 1
        CPAOsub(:,idx) = CPAO(:,i)
     end if
  end do

  ! Calculate overlap matrix for PAO subset: CPAOsub^T S CPAOsub
  call mem_alloc(tmp,nSUB,nSUB)
  call dec_simple_basis_transform1(nb,nSUB,CPAOsub,S,tmp)

  ! Diagonalize PAO subset overlap matrix
  call mem_alloc(lambda,nSUB)
  call mem_alloc(U,nSUB,nSUB)
  call solve_eigenvalue_problem_unitoverlap(nSUB,tmp,lambda,U)
  call mem_dealloc(tmp)

  do i=1,nb
     write(DECinfo%output,'(1X,a,i6,F22.12)') 'lambda ',i, lambda(i)
  end do

  ! Coefficients for PAOs in orthogonal (but still redundant) basis: Cort = CPAOsub U
  call mem_alloc(Cort,nb,nSUB)
  call dec_simple_dgemm(nb,nSUB,nSUB,CPAOsub,U,Cort,'n','n')  
  call mem_dealloc(CPAOsub)

  ! List of nonredudant orbitals (eigenvalues below 1.0e-3)
  thr = 1.0E-3_realk
  call mem_alloc(nonred_list,nSUB)
  nonred_list=.false.
  do i=1,nSUB
     if(lambda(i) > thr) then
        nonred_list(i) = .true.
     end if
  end do
  nOPAO = count(nonred_list)   ! number of nonredundant orbitals


  ! Set output matrix as described above
  ! ------------------------------------
  do i=1,nb
     CPAO(:,i) = 0.0_realk
  end do
  idx=0
  do i=1,nSUB  ! loop over PAO subset

     if(nonred_list(i)) then ! only consider nonredudant PAOs
        idx=idx+1

        ! Scaling factor to normalize
        scal = 1.0_realk / ( sqrt(lambda(i)) )

        ! Scale column "i" of Cort and put into column "idx" of output CPAO
        do j=1,nb
           CPAO(j,idx) = scal*Cort(j,i)
        end do

     end if

  end do


  call mem_dealloc(nonred_list)
  call mem_dealloc(lambda)
  call mem_dealloc(U)
  call mem_dealloc(Cort)


end subroutine PAO_subset_nonredudant_orthonormal




end module lofex_tools

