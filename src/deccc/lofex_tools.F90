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
   use matrix_operations_aux
   use plt_driver_module
   use optimlocMOD, only: optimloc
   use tensor_interface_module
   use IntegralInterfaceMOD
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

   public :: cc_response_get_tdscf_start_guess
   public :: lofex_get_starting_guess
   public :: lofex_transform_previous_roots
   public :: lofex_generate_mixed_orbital_space
   public :: lofex_final_print
   public :: lofex_append_new_root_to_file
   public :: lofex_set_orbital_space1
   public :: lofex_set_orbital_space2
   public :: lofex_write_singles_amplitudes
   public :: lofex_driver_mpi

   private

contains

   !> \brief:  Read TDSCF excitation vectors from disk in AO basis,
   !           transform to MO basis and put on disk for starting guess.
   !
   !> \author: Pablo Baudin
   !> \date:   Apr. 2016
   subroutine cc_response_get_tdscf_start_guess(D,mol,lsit)

      implicit none

      !> HF density matrix 
      type(matrix),intent(in) :: D
      !> full molecule info
      type(fullmolecule), intent(inout) :: mol
      !> LS item info
      type(lsitem), intent(inout) :: lsit

      ! local variables
      type(matrix) :: S, C, vector
      real(realk) :: energy
      real(realk), pointer :: tmp(:,:)
      integer :: nb, no, nv, nexc, funit, ix, job
      logical :: file_exists
      character(40) :: filename

      ! check that scf_rsp_eigenvecs_ao.restart file is on disk
      ! -------------------------------------------------------
      inquire(file="scf_rsp_eigenvecs_ao.restart",exist=file_exists)
      if (.not.file_exists) return
      job = 2


      ! get dimensions
      nb = mol%nbasis
      no = mol%nocc
      nv = mol%nvirt

      ! get AO overlap
      call mat_init(S,nb,nb)
      call II_get_mixed_overlap_full(DECinfo%output,DECinfo%output,lsit%setting,&
         & S%elms,nb,nb,AORdefault,AORdefault)

      ! get Orbital coefficients
      call mat_init(C,nb,nb)
      call mem_alloc(tmp,nb,nb)
      call tensor_convert(mol%Co, tmp(1:nb,1:no) )
      call tensor_convert(mol%Cv, tmp(1:nb,no+1:no+nv) )
      call mat_set_from_full(tmp,1.0_realk,C)
      call mem_dealloc(tmp)

      nexc = DECinfo%ccresp%nexcit


      ! write MO vectors to disk
      ! ------------------------
      funit = -1
      filename = "cc_rsp_eigenvecs_mo.restart"
      call lsopen(funit,filename,'unknown','unformatted')
      rewind(funit)
      write(funit) int(nexc,kind=long) ! number of vectors
      call mat_init(vector,nv,no) 

      ! loop over roots
      do ix=1,nexc

         ! get MO vector from AO vector on disk
         call lofex_get_MO_excitation_vector(nb,no,nv,D,S,C,ix,job,vector,energy)
         write(funit) int(ix,kind=long) ! State corresponding to vector
         write(funit) energy ! excitation energy 
         call mat_write_to_disk(funit,vector)
      end do
      call lsclose(funit,'KEEP')

      call mat_free(vector)
      call mat_free(C)
      call mat_free(S)

   end subroutine cc_response_get_tdscf_start_guess


   !> \brief:  Read TDSCF or CC excitation vectors from disk in AO basis and
   !           transform to MO basis. Only the vector corresponding to transition 
   !           "ix" is read and transformed.
   !
   !> \author: Pablo Baudin
   !> \date:   Apr. 2016
   subroutine lofex_get_MO_excitation_vector(nb,no,nv,D,S,C,ix,job,vector,energy)

      implicit none

      !> number of orbitals
      integer, intent(in) :: nb,no,nv
      !> AO density, overlap, and MO coefficient matrices
      type(matrix), intent(in) :: D, S, C
      !> transition of interest
      integer, intent(in) :: ix
      !> which file should be read
      integer, intent(in) :: job
      !> output matrix containing excitation vector in MO basis
      type(matrix), intent(inout) :: vector
      !> excitation energy
      real(realk), intent(inout) :: energy

      type(matrix) :: tmp1, tmp2
      real(realk) :: val, xvec, yvec
      integer :: i, a, k, p, q, funit, ncol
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
      call mat_init(tmp1,nb,nb)
      inquire(file=filename,exist=file_exists)
      if (file_exists) then

         ! Read AO eigenvectors from disk
         funit = -1
         call lsopen(funit,filename,'old','unformatted')
         rewind(funit)

         ! read total number of vectors on file
         ! (only available in cc files)
         if (job==2) then
            k=ix
         else
            call read_64bit_to_int(funit,k)
         end if
         if (k<ix.and.(job<3)) call lsquit("lofex_get_MO_excitation_vector: & 
            & file dimension don't match",DECinfo%output)

         ! loop until the vector corresponding to ix is read 
         ! (in the correlated file there is only one vector)
         do i=1,min(k,ix)
            call read_64bit_to_int(funit,q) ! dummy
            read(funit) energy ! excitation energy corresponding to vector
            call mat_read_from_disk(funit,tmp1,.true.)
         end do
         call lsclose(funit,'KEEP') 

      else
         call lsquit("LOFEX: requires "//filename//" file to be on disk",DECinfo%output)
      end if


      ! X_mo = C^T S X_ao S C
      ! ---------------------
      if (job==2) call rm_redundancies_vector('N',D,S,tmp1)
      call mat_init(tmp2,nb,nb)
      call special_AO_to_MO(S,C,tmp1,tmp2,.false.)
      call mat_free(tmp1)


      ! Get transition density matrix in MO basis
      ! -----------------------------------------
      ncol =  vector%ncol ! might be occupied or valence orbitals
      do i=1,ncol
         do a=1,nv

            p = a + no 
            q = (no-ncol) + i

            if (job==2) then
               ! for SCF we need to take into account the dexcitation part of the vector
               call mat_get_elm(tmp2,p,q,xvec)
               call mat_get_elm(tmp2,q,p,yvec)
               val = (xvec + yvec)/dabs(xvec + yvec) * &
                  & dsqrt(2.0E0_realk*(xvec*xvec + yvec*yvec))
               call mat_create_elm(a,i,val,vector)
            else
               call mat_get_elm(tmp2,p,q,val)
               call mat_create_elm(a,i,val,vector)
            end if

         end do
      end do
      call mat_free(tmp2)

   end subroutine lofex_get_MO_excitation_vector


   !> \brief:  Generate lofex_start_guess.restart containing excitation
   !           vector in MO (mixed space) basis for starting guess.
   !
   !> \author: Pablo Baudin
   !> \date:   Apr. 2016
   subroutine lofex_get_starting_guess(nb,no,nv,D,S,C,ix,use_ccs,iter)

      implicit none

      !> number of orbitals
      integer, intent(in) :: nb,no,nv
      !> AO density, overlap, and MO coefficient matrices
      type(matrix), intent(in) :: D, S, C
      !> transition of interest
      integer, intent(in) :: ix
      !> using CCS or TDSCF info
      logical, intent(in) :: use_ccs 
      !> counter for lofex macro iterations
      integer, intent(in) :: iter

      type(matrix) :: vector
      real(realk) :: energy
      integer :: job, funit
      character(40) :: filename

      ! define which vector should be read
      ! ----------------------------------
      if (iter==1) then
         if (use_ccs) then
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

      call mat_init(vector,nv,no) 
      call lofex_get_MO_excitation_vector(nb,no,nv,D,S,C,ix,job,vector,energy)

      ! write MO vector to disk
      ! -----------------------
      funit = -1
      filename = "lofex_start_guess.restart"
      call lsopen(funit,filename,'unknown','unformatted')
      rewind(funit)
      write(funit) int(1,kind=long) ! only write one vector
      write(funit) int(ix,kind=long) ! State corresponding to vector
      write(funit) energy ! excitation energy 
      call mat_write_to_disk(funit,vector)
      call lsclose(funit,'KEEP')

      call mat_free(vector)

      ! Set first guess for lofex excitation energy
      DECinfo%lofex%exci=energy

   end subroutine lofex_get_starting_guess


   !> \brief:  Genereate NTOs by SVD of transition density matrix from file
   !> \author: Pablo Baudin
   !> \date:   Mar. 2016
   subroutine lofex_get_ntos(nb,nc,no,nv,nsv,sv,energy,D,S,NTO,ix,use_ccs,iter,lsit)

      implicit none

      !> dimensions
      integer, intent(in) :: nb,nc,no,nv
      !> number of singular values
      integer, intent(inout) :: nsv
      !> singular values on output
      real(realk), pointer, intent(inout) :: sv(:)
      !> excitation energy on ouput
      real(realk), intent(inout) :: energy
      !> density and overlap matrices
      type(matrix), intent(in) :: D,S
      !> Matrix containing NTOs on output
      type(matrix), intent(inout) :: NTO
      !> target excitation energy
      integer, intent(in) :: ix
      !> using CCS or TDSCF info
      logical, intent(in) :: use_ccs
      !> lofex macro iteration counter
      integer, intent(in) :: iter
      !> Integral settings
      type(lsitem), intent(inout) :: lsit

      ! Local variables
      real(realk), pointer :: optwrk(:), Uocc(:,:), Uvir(:,:)
      type(matrix) :: tempm1, eivec, CMO, vector
      type(pltinfo) :: myplt

      integer :: nval, i, a, k, q, funit
      integer :: INFO, lwork, job
      integer, pointer :: iwork(:)

      character(len=40) :: filename
      logical :: file_exists



      ! define which vector should be read
      ! ----------------------------------
      if (iter==1) then
         if (use_ccs) then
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
      call mat_init(vector,nv,nval) 
      call mat_init(CMO,nb,nb)
      funit = -1
      call lsopen(funit,'cmo_orbitals.u','old','unformatted')
      call mat_read_from_disk(funit,CMO,.true.)
      call lsclose(funit,'KEEP')
      call lofex_get_MO_excitation_vector(nb,no,nv,D,S,CMO,ix,job,vector,energy)


      ! Get NTOs by SVD of response vector
      ! ----------------------------------
      call mem_alloc(optwrk,1)
      call mem_alloc(Uocc,nval,nval)
      call mem_alloc(Uvir,nv,nv)
      nsv= min(nval,nv)
      call mem_alloc(sv,nsv)
      call dgesvd('A','A',nv,nval,vector%elms,nv,SV,Uvir,nv,Uocc,nval,optwrk,-1,INFO)
      lwork = optwrk(1)
      call mem_dealloc(optwrk)
      call mem_alloc(optwrk,lwork)
      call dgesvd('A','A',nv,nval,vector%elms,nv,SV,Uvir,nv,Uocc,nval,optwrk,lwork,INFO)
      call mem_dealloc(optwrk)
      call mat_free(vector)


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
      NTO%elms(1:nc*nb) = CMO%elms(1:nc*nb)

      ! Uocc is in fact Uocc^T !!!
      ! The valence part: sum_i CMO_[alpha,i] Uocc_[j,i]
      i = 1 + nb*nc
      a = nb*no
      call dgemm('n','t',nb,nval,nval,1.0E0_realk,CMO%elms(i:a),nb, &
         & Uocc,nval,0.0E0_realk,NTO%elms(i:a),nb)

      ! The virtual part: sum_a CMO_[alpha,a] Uvir_[a,b]
      i = 1 + nb*no
      a = nb*(no+nv)
      call dgemm('n','n',nb,nv,nv,1.0E0_realk,CMO%elms(i:a),nb, &
         & Uvir,nv,0.0E0_realk,NTO%elms(i:a),nb)

      call mem_dealloc(Uocc)
      call mem_dealloc(Uvir)
      call mat_free(CMO)


      ! Plot dominant pair of NTOs
      ! --------------------------
      if (DECinfo%lofex%plot_ntos) then
         call pltinfo_set_default_config(MyPlt)
         myplt%frmt = 'ORB'
         ! create occupied NTO file
         a = nc + 1
         write(myplt%outputfile,'(a,i3.3,a,i3.3,a)') 'nto_occ',a,'_exc',ix,'.plt'
         myplt%iorb = a
         call construct_plt_file_driver(MyPlt,NTO,lsit)

         ! create virtual NTO file
         a = no + 1
         write(myplt%outputfile,'(a,i3.3,a,i3.3,a)') 'nto_vir',a,'_exc',ix,'.plt'
         myplt%iorb = a
         call construct_plt_file_driver(MyPlt,NTO,lsit)
      end if


   end subroutine lofex_get_ntos


   subroutine lofex_transform_previous_roots(nb,no,nv,S,C,nroots_on_disk)

      implicit none

      !> number of orbitals
      integer, intent(in) :: nb,no,nv
      !> overlap, and MO coefficient matrices
      type(matrix), intent(in) :: S, C
      !> number of roots on disk
      integer, intent(in) :: nroots_on_disk

      type(matrix) :: tempm1, tempm2, eivec
      integer :: fu_ao, fu_mo, i, a, k, p, q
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

         call mat_init(eivec,nb,nb)
         call mat_init(tempm1,nb,nb)
         call mat_init(tempm2,nv,no)

         ! write to MO files the current number of roots
         write(fu_mo) int(nroots_on_disk,kind=long)


         ! loop over roots on disk
         ! =======================
         do k=1,nroots_on_disk

            ! read AO root
            call mat_read_from_disk(fu_ao,eivec,.true.)

            ! convert root to MO basis
            ! ========================
            !
            ! X_mo = C^T S X_ao S C
            call special_AO_to_MO(S,C,eivec,tempm1,.false.)

            ! Get transition density matrix
            do i=1,no
               do a=1,nv
                  q = a + no
                  tempm2%elms(a + (i-1)*nv) = tempm1%elms(q + (i-1)*nb)
               end do
            end do

            ! Write vector to MO file
            call mat_write_to_disk(fu_mo,tempm2)

         end do

         call lsclose(fu_ao,'KEEP')
         call lsclose(fu_mo,'KEEP')
         call mat_free(eivec)
         call mat_free(tempm1)
         call mat_free(tempm2)

      else
         call lsquit("LOFEX: requires lofex_opt_roots_ao.restart file to be on disk",DECinfo%output)
      end if

   end subroutine lofex_transform_previous_roots


   !> \brief:  Genereate mixed orbital space (NTO/LMO).
   !           Try reading it from disk
   !           Or read NTOs from disk and localize the rest
   !
   !> \author: Pablo Baudin
   !> \date:   Feb. 2016
   subroutine lofex_generate_mixed_orbital_space(iexc,nc,no,nv,nx,nb,D,S,NTLMO, &
         & restart,use_ccs,omega,lsit,config,iter)

      implicit none

      !> index of current excited state
      integer, intent(in) :: iexc
      !> number of core, occupied, virtual and atomic orbitals
      integer, intent(in) :: nc,no,nv,nx,nb
      !> density and overlap matrices
      type(matrix), intent(in) :: D,S
      !> Mixed orbital space coef
      type(matrix), intent(inout) :: NTLMO
      !> Try to read files from disk
      logical, intent(in) :: restart
      !> Use vector to get NTOs
      logical, intent(in) :: use_ccs
      !> CCS excitation energy (output)
      real(realk), intent(inout) :: omega
      !> Integral settings
      type(lsitem), intent(inout) :: lsit
      !> General configuration settings
      type(configItem), intent(inout) :: config
      !> lofex macro iterations counter
      integer, intent(in) :: iter

      ! Local variables
      type(Matrix) :: tmp
      real(realk) :: norm, dummy
      real(realk), pointer :: sv(:)
      integer :: i, nsv, nolmo, nvlmo, funit, output
      logical :: exists
      character(len=30) :: filename

      output = DECinfo%output

      ! try to read space from file
      ! ---------------------------
      if (restart.and.(iter==1)) then
         funit = -1
         write(filename,'(a,i3.3,a)') 'lofex',iexc,'_orbitals.restart'
         inquire(file=filename,exist=exists)
         if (exists) then
            call lsopen(funit,filename,'old','unformatted')
            call mat_read_from_disk(funit,NTLMO)
            call lsclose(funit,'KEEP')
            print *, filename," succesfuly read from disk"
            return
         end if
      end if


      ! if hybrid NTO/LMO space not read from file then build it
      ! ========================================================
      !
      ! Generate NTOs from CC/CCS/TDSCF response vector
      ! -----------------------------------------------
      call lofex_get_ntos(nb,nc,no,nv,nsv,sv,omega,D,S,NTLMO,iexc,use_ccs,iter,lsit)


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

      ! TODO: avoid using %elms with mat type
      call mat_init(tmp,nb,nolmo+nvlmo)
      ! copy frozen core orbital (nothing to do with frozen core approx)
      tmp%elms(1:nb*nc) = NTLMO%elms(1:nb*nc)
      ! copy valence orbitals minus occupied NTOs
      tmp%elms(1+nb*nc:nb*nolmo) = NTLMO%elms(1+nb*(nc+i):nb*no)
      ! copy virtual orbitals minus virtual NTOs
      tmp%elms(1+nb*nolmo:nb*(nolmo+nvlmo)) = NTLMO%elms(1+nb*(no+i):nb*nx)

      if (DECinfo%lofex%list/=6) then
         call optimloc(tmp,nolmo,config%decomp%cfg_mlo_m,lsit,config%davidOrbLoc)
      end if

      ! copy back localized part to NTLMO matrix which now is a mixed NTO/localized space
      NTLMO%elms(1:nb*nc) = tmp%elms(1:nb*nc)
      NTLMO%elms(1+nb*(nc+i):nb*no) = tmp%elms(1+nb*nc:nb*nolmo)
      NTLMO%elms(1+nb*(no+i):nb*nx) = tmp%elms(1+nb*nolmo:nb*(nolmo+nvlmo))
      call mat_free(tmp)


      ! write hybrid NTO/LMO coef to file
      ! ---------------------------------
      funit = -1
      write(filename,'(a,i3.3,a)') 'lofex',iexc,'_orbitals.restart'
      call lsopen(funit,filename,'unknown','unformatted')
      call mat_write_to_disk(funit,NTLMO)
      call lsclose(funit,'KEEP')


   end subroutine lofex_generate_mixed_orbital_space


   !> \brief: final print of lofex information
   !> \author: Pablo Baudin
   !> \date: Feb. 2016
   subroutine lofex_final_print(exc,ove,nexc,use_ccs,conv)
      implicit none
      integer, intent(in) :: nexc
      real(realk), intent(in) :: exc(nexc,2), ove(nexc)
      logical, intent(in) :: use_ccs, conv(nexc)
      integer :: n, funit

      ! print to LSDALTON.OUT
      write(DECinfo%output,*)
      write(DECinfo%output,*)
      write(DECinfo%output,*)
      write(DECinfo%output,*)"                 $$\                $$$$$$$$\ $$$$$$$$\           "
      write(DECinfo%output,*)"                 $$ |               $$  _____|$$  _____|          "
      write(DECinfo%output,*)"                 $$ |      $$$$$$\  $$ |      $$ |      $$\   $$\ "
      write(DECinfo%output,*)"                 $$ |     $$  __$$\ $$$$$\    $$$$$\    \$$\ $$  |"
      write(DECinfo%output,*)"                 $$ |     $$ /  $$ |$$  __|   $$  __|    \$$$$  / "
      write(DECinfo%output,*)"                 $$ |     $$ |  $$ |$$ |      $$ |       $$  $$<  "
      write(DECinfo%output,*)"                 $$$$$$$$\\$$$$$$  |$$ |      $$$$$$$$\ $$  /\$$\ "
      write(DECinfo%output,*)"                 \________|\______/ \__|      \________|\__/  \__|"
      write(DECinfo%output,*)
      write(DECinfo%output,*)
      write(DECinfo%output,*)
      write(DECinfo%output,'(6x,a)')   '******************************************************************************'
      if (use_ccs) then
         write(DECinfo%output,'(6x,a)')   '*                           CCS excitation energies                          *'
      else
         write(DECinfo%output,'(6x,a)')   '*                           TDHF excitation energies                         *'
      end if
      write(DECinfo%output,'(6x,a)')   '******************************************************************************'
      write(DECinfo%output,'(/,6x,a)') '      Exci.    Hartree           eV            cm-1'
      do n=1,nexc
         write(DECinfo%output,'(8x,i7,4X,3g15.7)') n,exc(n,1),exc(n,1)*hartree_to_eV,exc(n,1)*hartree_to_cm1
      end do
      write(DECinfo%output,'(//6x,a)') '******************************************************************************'
      write(DECinfo%output,'(6x,a,22x,2a,20x,a)') '*',DECinfo%cc_models(DECinfo%ccmodel),'LoFEx  excitation energies','*'
      write(DECinfo%output,'(6x,a)') '******************************************************************************'
      write(DECinfo%output,'(/,6x,a)') '      Exci.    Hartree           eV            cm-1       Overlap w. guess   '
      do n=1,nexc
         if (.not.conv(n)) cycle
         write(DECinfo%output,'(8x,i7,4X,4g15.7)') n,exc(n,2),exc(n,2)*hartree_to_eV,exc(n,2)*hartree_to_cm1,ove(n)
      end do
      write(DECinfo%output,*)
      write(DECinfo%output,*)
      write(DECinfo%output,*)

      ! print to standard out
      funit = 6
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
      if (use_ccs) then
         write(funit,'(6x,a)')   '*                           CCS excitation energies                          *'
      else
         write(funit,'(6x,a)')   '*                           TDHF excitation energies                         *'
      end if
      write(funit,'(6x,a)')   '******************************************************************************'
      write(funit,'(/,6x,a)') '      Exci.    Hartree           eV            cm-1'
      do n=1,nexc
         write(funit,'(8x,i7,4X,3g15.7)') n,exc(n,1),exc(n,1)*hartree_to_eV,exc(n,1)*hartree_to_cm1
      end do
      write(funit,'(//6x,a)') '******************************************************************************'
      write(funit,'(6x,a,22x,2a,20x,a)') '*',DECinfo%cc_models(DECinfo%ccmodel),'LoFEx  excitation energies','*'
      write(funit,'(6x,a)') '******************************************************************************'
      write(funit,'(/,6x,a)') '      Exci.    Hartree           eV            cm-1       Overlap w. guess   '
      do n=1,nexc
         if (.not.conv(n)) cycle
         write(funit,'(8x,i7,4X,4g15.7)') n,exc(n,2),exc(n,2)*hartree_to_eV,exc(n,2)*hartree_to_cm1,ove(n)
      end do
      write(funit,*)
      write(funit,*)
      write(funit,*)

   end subroutine lofex_final_print


   subroutine lofex_append_new_root_to_file(first_state,nb,nroots_on_disk)

      implicit none

      logical, intent(in) :: first_state
      integer, intent(in) :: nb
      integer, intent(inout) :: nroots_on_disk

      type(matrix) :: eivec
      real(realk) :: eival
      integer :: funit, i, a, k, p, q
      logical :: file_exists
      character(40) :: filename


      ! read last cc vector containing only the last root
      filename = "cc_rsp_eigenvecs_ao.restart"
      inquire(file=filename,exist=file_exists)
      if (file_exists) then

         ! Read AO eigenvectors from disk
         funit = -1
         call lsopen(funit,filename,'old','unformatted')
         rewind(funit)
         call mat_init(eivec,nb,nb)

         call read_64bit_to_int(funit,k)
         if (k>1) call lsquit("lofex_append_new_root_to_file: file dimension&
            & don't match",DECinfo%output)

         call read_64bit_to_int(funit,k)
         read(funit) eival ! excitation energy corresponding to vector
         call mat_read_from_disk(funit,eivec,.true.)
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
            call lsquit("lofex_append_new_root_to_file: inconsistency 1")
         end if

         call mat_write_to_disk(funit,eivec)
         call lsclose(funit,'KEEP') 
         call mat_free(eivec)

         ! update counter of roots on disk
         nroots_on_disk = nroots_on_disk + 1

      else
         call lsquit("lofex_append_new_root_to_file: inconsistency 2")
      end if

      ! delete MO file to avoid restart issues
      funit = -1
      filename = "lofex_opt_roots_mo.restart"
      call lsopen(funit,filename,'unknown','unformatted')
      call lsclose(funit,'DELETE')

   end subroutine lofex_append_new_root_to_file


   !> \brief:  Get XOS for specific iteration and initialize fragment
   !> \author: Pablo Baudin
   !> \date:   Feb. 2016
   subroutine lofex_set_orbital_space1(nato,nfco,nocc,nvir,norb,track_ntos, &
         & priority_list,occ_list,vir_list)

      implicit none

      !> dimenssions
      integer, intent(in) :: nato, nfco, nocc, nvir, norb
      !> tracking list of orbitals
      integer, intent(in) :: track_ntos(norb)
      !> priority list of orbitals
      real(realk), intent(in) :: priority_list(norb)
      !> orbitals included in fragment
      logical, intent(inout) :: occ_list(nocc), vir_list(nvir)

      !> local variables
      integer :: nincl, norb_in_xos, j, k, output, add


      ! increase size of XOS
      ! --------------------
      output = DECinfo%output
      nincl = 0
      add = ceiling(real(norb*DECinfo%lofex%navat*DECinfo%lofex%norb)/nato)
      norb_in_xos = count(occ_list) + count(vir_list) + add
      if (DECinfo%lofex%list==4) then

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
         DECinfo%lofex%list_thres = priority_list(j-1) + DECinfo%lofex%list_step

      else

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


   !> \brief:  Expand lofex fragment based on the atomic orbital extend of the
   !           previous fragment
   !> \author: Pablo Baudin
   !> \dare:   Feb. 2016
   subroutine lofex_set_orbital_space2(nato,nfco,nocc,nvir,norb,occ_list, &
         & vir_list,OccOrbitals,virOrbitals,mymolecule)

      implicit none

      !> dimenssions
      integer, intent(in) :: nato, nfco, nocc, nvir, norb
      !> orbitals included in fragment
      logical, intent(inout) :: occ_list(nocc), vir_list(nvir)
      !> Occupied orbitals in DEC format
      type(decorbital), intent(in) :: OccOrbitals(nocc)
      !> virtual orbitals in DEC format
      type(decorbital), intent(in) :: VirOrbitals(nvir)
      !> Full molecule info
      type(fullmolecule), intent(in) :: MyMolecule

      !> local variables
      integer :: nincl, norb_in_xos, i, j, k, ncount, idx, check
      logical, pointer :: atomic_extent(:)

      ! get list of atoms in atomic extent
      call mem_alloc(atomic_extent,nato)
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

   end subroutine lofex_set_orbital_space2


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


   ! This is a copy of util_scriptPx from rsp_utilities 
   ! to avoid dependency problems
   !*******************
   !** Projecting PXQ^T + QXP^T
   !*******************************
   !If trans = T or t scriptPT is made:
   !scriptP^T(X) = P^T X Q + Q^T X P in orbitalbase
   !If trans = N or n scriptP is made:
   !scriptP(X) = P X Q^T + Q X P^T in orbitalbase
   subroutine rm_redundancies_vector(trans,D,S,X)
      implicit none
      character, intent(in) :: trans
      type(Matrix), intent(in) :: D,S
      type(Matrix), intent(inout) :: x
      double precision :: norm
      type(Matrix) :: P, Q, scr1,scr2,scr3

      call mat_init(P,d%nrow,D%ncol)
      call mat_init(Q,D%nrow,D%ncol)
      call mat_init(scr1,D%nrow,D%ncol)
      call mat_init(scr2,D%nrow,D%ncol)
      call mat_init(scr3,D%nrow,D%ncol)
      call mat_mul(D,S,'n','n',1E0_realk,0E0_realk,P)    
      call mat_add_identity(1.0E0_realk,-1.0E0_realk,P,Q)  !Q = I-P
      if (trans == 'T' .or. trans == 't') then
         !** scr2 = P^TXQ
         call mat_mul(P,x,'t','n',1E0_realk,0E0_realk,scr1)
         call mat_mul(scr1,Q,'n','n',1E0_realk,0E0_realk,scr2)
         !** scr3 = Q^TXP
         call mat_mul(Q,X,'t','n',1E0_realk,0E0_realk,scr1)
         call mat_mul(scr1,P,'n','n',1E0_realk,0E0_realk,scr3)
         !** X = P^TXQ + Q^TXP
         call mat_add(1E0_realk,scr2,1E0_realk,scr3,X)
      elseif (trans == 'N' .or. trans == 'n') then
         !** scr2 = PXQ^T
         call mat_mul(P,x,'n','n',1E0_realk,0E0_realk,scr1)
         call mat_mul(scr1,Q,'n','t',1E0_realk,0E0_realk,scr2)
         !** scr3 = QXP^T
         call mat_mul(Q,X,'n','n',1E0_realk,0E0_realk,scr1)
         call mat_mul(scr1,P,'n','t',1E0_realk,0E0_realk,scr3)
         !** X = PXQ^T + QXP^T
         call mat_add(1E0_realk,scr2,1E0_realk,scr3,X)
      else
         WRITE(6,*) 'unknown transformation in rm_redundancies_vector',trans
         STOP 'unknown transformation in rm_redundancies_vector'
      endif
      call mat_free(P)
      call mat_free(Q)
      call mat_free(scr1)
      call mat_free(scr2)
      call mat_free(scr3)

   end subroutine rm_redundancies_vector

   ! This is a copy of util_AO_to_MO from rsp_utilities 
   ! to avoid dependency problems
   subroutine special_AO_to_MO(S,C,X_ao,X_mo,cov)
      ! if covariant
      !Transform from the AO covariant basis to the MO basis
      !X_mo = C^T X_ao C
      ! else contravariant
      !Transform from the AO contravariant basis to the MO basis
      !X_mo = C^T S X_ao S C
      implicit none
      logical :: cov
      type(Matrix), intent(in) :: S,X_ao,C
      type(Matrix), intent(inout) :: X_mo  !output
      type(Matrix) :: X,SC
      integer :: ndim

      call mat_init(X,S%nrow,S%ncol)
      call mat_init(SC,S%nrow,S%ncol)
      ndim = S%nrow
      if (cov) then
         call mat_assign(SC,C)
      else
         call mat_mul(S,C,'n','n',1E0_realk,0E0_realk,SC)
      endif
      call mat_mul(X_ao,SC,'n','n',1E0_realk,0E0_realk,X)
      call mat_mul(SC,X,'t','n',1E0_realk,0E0_realk,X_mo)

      call mat_free(X)
      call mat_free(SC)

   end subroutine special_AO_to_MO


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

end module lofex_tools

