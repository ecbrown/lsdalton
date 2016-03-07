module wannier_localisation
  use precision
  use wannier_types, only: &
       wannier_config, &
       bravais_lattice
  use molecule_typetype, only: &
       moleculeinfo
  use typedeftype, only: &
       daltoninput, &
       lssetting
  use wlattice_domains, only: ltdom_init, &
       ltdom_free, &
       lattice_domains_type, &
       ltdom_getdomain
  use lattice_storage
  use matrix_module, only: &
       matrix
  use timings_module, only: &
	  timings_start, &
	  timings_stop, &
	  timings_type
  use wannier_utils, only: &
       wu_indxtolatvec
  use matrix_operations, only: &
       mat_daxpy, &
       mat_free, &
       mat_init, &
       mat_mul, &
       mat_zero
  use configurationType
  use davidson_settings
  use decompMod, only: orbspread_data
  use orbspread_utilMod
  use optimlocMOD

  implicit none
  
contains
  
  !> @brief Localize the orbitals within the space spanned by the virtual and occupied orbitals 
  !> separately. The orbitals will be reorganized in the mo - matrix after the subroutine is finalized.
  !
  ! note:
  ! - orbloc_info%m(1) = power of variance for occupied
  !   orbloc_info%m(2) = power of variance for virtual 
  ! - if you want to use carmoms in local MO basis for something,
  !   you will have to do that before you call orbspread_free which
  !   dealloc. the cartesian moment tensors are stored as orbloc_info%orbspread_inp%r(1:3)
  !   (x, y, z )and orbloc_info%orbspread_inp%q (x^2 + y^2 + z^2).
  subroutine w_localisation( &
       & mos, nbast, nocc, daltoninp, wconf, lsset, orbloc_info, timings, lupri, luerr)
    type(lmatrixp),intent(inout)        :: mos
    type(wannier_config), intent(inout) :: wconf
    type(RedSpaceItem)                  :: orbloc_info
    type(daltoninput), intent(inout)    :: daltoninp
    type(lssetting), intent(inout)      :: lsset
    type(timings_type), intent(inout)   :: timings
    integer, intent(in)                 :: lupri, luerr, nbast, nocc
    
    integer :: ncell, i, ndim, nvirt
    type(matrix) :: fullmos, occmos, virtmos
    
    ncell = 1
    do i=1, mos%periodicdims
       ncell = ncell * (2*mos%cutoffs(i))
    enddo
    ndim = ncell * nbast
    
    call mat_init(fullmos, ndim, nbast)
    call lts_tofull(mos, fullmos, maxval(mos%cutoffs))
    
    call timings_start(timings, 'Localization: occupied')
    call orbspread_init(orbloc_info%orbspread_inp, orbloc_info%m(1), nocc)
    call w_calc_cartesian_moments( &
         & mos, 1, nocc, daltoninp%molecule, wconf%blat, lsset, &
         & orbloc_info%orbspread_inp, lupri, luerr)
    !call mat_print(fullmos,1,ndim,1,nbast,6)
    call w_localize_section( &
         & nbast, 1, nocc, fullmos, orbloc_info,  orbloc_info%m(1), lupri)
!!$    call mat_print(fullmos,1,ndim,1,nbast,6)
!!$    write (*, *) 'carmom: x'
!!$    call mat_print( &
!!$         & orbloc_info%orbspread_inp%R(1), 1, &
!!$         & orbloc_info%orbspread_inp%R(1)%nrow, &
!!$         & 1, orbloc_info%orbspread_inp%R(1)%ncol, 6)
!!$    write (*, *) 'carmom: y'
!!$    call mat_print( &
!!$         & orbloc_info%orbspread_inp%R(2), 1, &
!!$         & orbloc_info%orbspread_inp%R(2)%nrow, &
!!$         & 1, orbloc_info%orbspread_inp%R(2)%ncol, 6)
!!$    write (*, *) 'carmom: z'
!!$    call mat_print( &
!!$         & orbloc_info%orbspread_inp%R(3), 1, &
!!$         & orbloc_info%orbspread_inp%R(3)%nrow, &
!!$         & 1, orbloc_info%orbspread_inp%R(3)%ncol, 6)
!!$    write (*, *) 'carmom: x^2 + y^2 + z^2'
!!$    call mat_print( &
!!$         & orbloc_info%orbspread_inp%q, 1, &
!!$         & orbloc_info%orbspread_inp%q%nrow, &
!!$         & 1, orbloc_info%orbspread_inp%q%ncol, 6)
    call orbspread_free(orbloc_info%orbspread_inp) ! w.centers are diag(R(i)), i = 1, 2, 3 
    call timings_stop(timings, 'Localization: occupied')
    
    if ( .not. (nocc == nbast)) then
       
       call timings_start(timings, 'Localization: virtual')
       call orbspread_init(orbloc_info%orbspread_inp, orbloc_info%m(2), mos%nrow - nocc)
       call w_calc_cartesian_moments( &
            & mos, nocc + 1, mos%ncol, daltoninp%molecule, wconf%blat, lsset, &
            & orbloc_info%orbspread_inp, lupri, luerr)
       call w_localize_section( &
            & nbast, nocc+1, mos%ncol, fullmos, orbloc_info,  orbloc_info%m(2), lupri)
       !call mat_print(fullmos,1,ndim,1,nbast,6)
       call orbspread_free(orbloc_info%orbspread_inp)
       call timings_stop(timings, 'Localization: virtual')
    endif
       
    call lts_fromfull(fullmos,mos) 
    call mat_free(fullmos)

! debug
       		

		! Debug : compare with get_wannier_overlap
		! call w_print_s00(mol_mos, aoint%smat, wconf%blat, nbast, mos)

end subroutine w_localisation

!> @brief Localize within a subspace spanned by the orbitals #cstart to #cend.
! todo Not optimal memorywise
subroutine w_localize_section(nbast, cstart, cend, fullmos, orbloc_info, m, lupri)
  
  type(matrix), intent(inout) :: fullmos
  type(RedSpaceItem) :: orbloc_info
  integer, intent(in) :: cstart, cend, nbast, m, lupri
  
  type(matrix) :: mos_section
  
  call mat_init(mos_section, nbast, cend-cstart+1)
  call mat_section(fullmos, 1, nbast, cstart, cend, mos_section) 
  
  call wannier_localization_drv(mos_section, m, orbloc_info, lupri)
		
  call mat_insert_section(mos_section, 1, nbast, cstart, cend, fullmos)
  call mat_free(mos_section)
  
end subroutine w_localize_section


  !> @brief Get the mo basis cartesian moments <0p| \hat o |0q> for o = x, y, z, x^2+y^2+z^2.
  !>   O_{lm} = sum_{l,m\in L_{AO}} C_{l,0}^\dagger o_{l,m} C_{m,0},
  !> where 
  !>   [o_{l,m}]_{\mu,\nu} = <l\mu| \hat o |m\nu>,
  !>   [C_{l,0}]_{\mu, \nu} = C_{l\mu,0\nu}
  !>
  !> @param
  !> @param cmofirst start at this cmo p, q \in {cmofirst, cmolast}
  !> @param cmolast stop at this cmo p, q \in {cmofirst, cmolast}
  !> @param 
  !> @param
  !> @param
  !> @param
  !> @param
  !>
  !> todo This s.r. probably needs a little optimizaiton. 
  !> Eg:
  !>   - x_{l, m} = x_{0, m-l}
  !>   - lts_get instead of lts_copy
  !>   - make slower but memory efficient version with
  !>     II_get_single_carmom(LUPRI,LUERR,SETTING,carmom,imat,nderiv,X,Y,Z)
  !>   - ...
 subroutine w_calc_cartesian_moments( & 
      & cmo, cmofirst, cmolast, refcell, blat, setting, orbspread_inp, lupri, luerr)

   ! todo are all of these imports are necc??
   use matrix_operations, only: mat_assign
   use molecule_type, only: copy_molecule, free_moleculeinfo, init_moleculeinfo
   use typedef, only: typedef_setmolecules
   use wannier_utils, only: wcopy_atompositions, wtranslate_molecule
   use integralinterfacemod, only: ii_get_carmom
   use decompmod, only: orbspread_data

   type(lmatrixp), intent(inout) :: cmo
   type(moleculeinfo), intent(in) :: refcell
   type(bravais_lattice), intent(in) :: blat
   type(lssetting), intent(inout) :: setting
   type(orbspread_data), intent(inout) :: orbspread_inp
   integer :: lupri, luerr, cmofirst, cmolast

   type(matrix) :: carmom_tmp(10) 
   type(matrix) :: tmp, tmp2, cmo1, cmo2
   type(matrix), pointer :: w
   type(lattice_domains_type) :: dom
   integer :: i1, indx1, i2, indx2, n, m
   logical :: lstat
   type(moleculeinfo), target :: mol1, mol2
   character :: str

   m = cmolast - cmofirst + 1
   n = cmo%ncol

#ifdef assertions
   str = 'mod: wannier_localization, s.r: w_calc_cartesian_moments: &
        & values of cmofirst, cmolast or carmom matrix dimensions.'
   call ls_assert((cmofirst > 0 .and. cmofirst < cmolast), str)
   call ls_assert((cmolast > cmofirst .and. <= mos%ncol), str)
   do i1 = 1, 3
      call ls_assert((orbspread_inp%R(i1)%nrow == m), str)
      call ls_assert((orbspread_inp%R(i1)%col == m), str)
   enddo
   call ls_assert((orbspread_inp%q%nrow == m), str)
   call ls_assert((orbspread_inp%q%col == m), str)
#endif

   ! init stuff
   do i1 = 1, 10
      call mat_init(carmom_tmp(i1), n, n)
   enddo
   allocate(w)
   call mat_init(w, n, m)
   call mat_init(tmp, m, n)
   call mat_init(tmp2, n, n)
   call mat_init(cmo1, n, m)
   call mat_init(cmo2, n, m)
   call copy_molecule(refcell, mol1, lupri)
   call copy_molecule(refcell, mol2, lupri)
   call ltdom_init(dom, blat%dims, maxval(cmo%cutoffs))
   call ltdom_getdomain(dom, cmo%cutoffs, incl_redundant=.true.)

   ! calculate cartesian moments
   do i1 = 1, 3
      call mat_zero(orbspread_inp%R(i1))
   enddo
   call mat_zero(orbspread_inp%Q)

   do i1 = 1, dom%nelms; indx1 = dom%indcs(i1)  ! loop over AO - basis
      call lts_section(cmo, indx1, lstat, cmo1, 1, n, cmofirst, cmolast, work=w)

      if (.not. lstat) cycle
      call wcopy_atompositions(mol1, refcell)
      call wtranslate_molecule(mol1, wu_indxtolatvec(blat, -indx1))

      do i2 = 1, dom%nelms; indx2 = dom%indcs(i2)

         call lts_section(cmo, indx2, lstat, cmo2, 1, n, cmofirst, cmolast, work=w)
         if (.not. lstat) cycle
         call wcopy_atompositions(mol2, refcell)
         call wtranslate_molecule(mol2, wu_indxtolatvec(blat, -indx2))
         call typedef_setmolecules(setting, mol1, 1, mol2, 2)

         ! get X_12 
         call ii_get_carmom(lupri, luerr, setting, carmom_tmp, 10, 2, &
              & 0.0_realk, 0.0_realk, 0.0_realk)
         ! <0p|x|0q> matrix = carmom(1),  x_12 = carmom_tmp(2)
         call mat_mul(cmo1, carmom_tmp(2), 'T', 'N', 1.0_realk, 0.0_realk, tmp)
         call mat_mul(tmp, cmo2, 'N', 'N', 1.0_realk, 1.0_realk, orbspread_inp%R(1))
         ! <0p|y|0q> matrix = carmom(2),  x_12 = carmom_tmp(3)
         call mat_mul(cmo1, carmom_tmp(3), 'T', 'N', 1.0_realk, 0.0_realk, tmp)
         call mat_mul(tmp, cmo2, 'N', 'N', 1.0_realk, 1.0_realk, orbspread_inp%R(2))
         ! <0p|z|0q> matrix = carmom(3),  x_12 = carmom_tmp(4)
         call mat_mul(cmo1, carmom_tmp(4), 'T', 'N', 1.0_realk, 0.0_realk, tmp)
         call mat_mul(tmp, cmo2, 'N', 'N', 1.0_realk, 1.0_realk, orbspread_inp%R(3))
         ! tmp2 <- x^2 + y^2 + z^2
         call mat_assign(tmp2, carmom_tmp(5))  ! 
         call mat_daxpy(1.0_realk, carmom_tmp(8), tmp2)  !
         call mat_daxpy(1.0_realk, carmom_tmp(10), tmp2)  !
         ! <0p|x^2 + y^2 + z^2|0q> matrix = carmom(1),  x_12 = carmom_tmp(2)
         call mat_mul(cmo1, tmp2, 'T', 'N', 1.0_realk, 0.0_realk, tmp)
         call mat_mul(tmp, cmo2, 'N', 'N', 1.0_realk, 1.0_realk, orbspread_inp%Q)
      enddo
   enddo

   do i1 = 1, 10
      call mat_free(carmom_tmp(i1))
   enddo
   call mat_free(w)
   deallocate(w)
   call mat_free(tmp)
   call mat_free(tmp2)
   call mat_free(cmo1)
   call mat_free(cmo2)
   call free_moleculeinfo(mol1)
   call free_moleculeinfo(mol2)
   call ltdom_free(dom)

 end subroutine w_calc_cartesian_moments

  subroutine ls_assert(assertcond, str)
	  logical, intent(in) :: assertcond
	  character, intent(in) :: str

	  if (.not. assertcond) then
		  call lsquit(-1, 'str')
	  endif
  end subroutine







!
!  TO BE DELETED at a later stage
!     |
!     |
!     V   	
	









  !> @brief Get the mo basis cartesian moments <0p| \hat o |0q> for o = x, y, z, x^2+y^2+z^2.
  !>   O_{lm} = sum_{l,m\in L_{AO}} C_{l,0}^\dagger o_{l,m} C_{m,0},
  !> where 
  !>   [o_{l,m}]_{\mu,\nu} = <l\mu| \hat o |m\nu>,
  !>   [C_{l,0}]_{\mu, \nu} = C_{l\mu,0\nu}
  !>
  !> @param
  !> @param
  !> @param
  !> @param
  !> @param
  !> @param
  !> @param
  !>
  !> todo This s.r. probably needs a little optimizaiton. 
  !> Eg:
  !>   - x_{l, m} = x_{0, m-l}
  !>   - lts_get instead of lts_copy
  !>   - ...
  subroutine w_calc_cartesian_moments_full(& 
		  & cmo, refcell, blat, setting, carmom, lupri, luerr)

	  use matrix_operations, only: mat_assign
	  use molecule_type, only: copy_molecule, free_moleculeinfo, init_moleculeinfo
	  use typedef, only: typedef_setmolecules
  	  use wannier_utils, only: wcopy_atompositions, wtranslate_molecule
	  use integralinterfacemod, only: ii_get_carmom

	  type(lmatrixp), intent(inout) :: cmo
	  type(moleculeinfo), intent(in) :: refcell
	  type(bravais_lattice), intent(in) :: blat
	  type(lssetting), intent(inout) :: setting
	  type(matrix), intent(inout) :: carmom(4)
	  integer :: lupri, luerr

	  type(matrix) :: carmom_tmp(10), tmp, tmp2, cmo1, cmo2
	  type(lattice_domains_type) :: dom
	  integer :: i1, indx1, i2, indx2, n, m
	  logical :: lstat
	  type(moleculeinfo), target :: mol1, mol2

	  call copy_molecule(refcell, mol1, lupri)
	  call copy_molecule(refcell, mol2, lupri)
	  
	  m = cmo%nrow
	  n = cmo%ncol

	  do i1 = 1, 4
		  call mat_init(carmom(i1), m, m)
		  call mat_zero(carmom(i1))
	  enddo

	  do i1 = 1, 10
		  call mat_init(carmom_tmp(i1), m, m)
	  enddo
	  call mat_init(tmp, n, m)
	  call mat_init(tmp2, n, n)
	  call mat_init(cmo1, m, n)
	  call mat_init(cmo2, m, n)
	  
	  call ltdom_init(dom, blat%dims, maxval(cmo%cutoffs))
	  call ltdom_getdomain(dom, cmo%cutoffs, incl_redundant=.true.)

	  do i1 = 1, dom%nelms; indx1 = dom%indcs(i1)
		  call lts_copy(cmo, indx1, lstat, cmo1)
		  if (.not. lstat) cycle
        call wcopy_atompositions(mol1, refcell)
		  call wtranslate_molecule(mol1, wu_indxtolatvec(blat, -indx1))
		  
		  do i2 = 1, dom%nelms; indx2 = dom%indcs(i2)
			  call lts_copy(cmo, indx2, lstat, cmo2)
			  if (.not. lstat) cycle
			  call wcopy_atompositions(mol2, refcell)
			  call wtranslate_molecule(mol2, wu_indxtolatvec(blat, -indx2))
			  ! call typedef_setmolecules(setting, refcell, 1, 3)
			  !call typedef_setmolecules(setting, mol1, 2, mol2, 4)
			  !call typedef_setmolecules(setting, mol1, 1, mol2, 3)
			  call typedef_setmolecules(setting, mol1, 1, mol2, 2)
			  !call typedef_setmolecules(setting, mol1, 1, mol1, 1, mol2, 2, mol2, 2)
			  
			  ! get X_12 
			  call ii_get_carmom(lupri, luerr, setting, carmom_tmp, 10, 2, &
				  & 0.0_realk, 0.0_realk, 0.0_realk)

			  ! <0p|x|0q> matrix = carmom(1),  x_12 = carmom_tmp(2)
			  call mat_mul(cmo1, carmom_tmp(2), 'T', 'N', 1.0_realk, 0.0_realk, tmp)
			  ! test: this line will give the overlap matrix 
			  ! call mat_mul(cmo1, carmom_tmp(1), 'T', 'N', 1.0_realk, 0.0_realk, tmp)
			  call mat_mul(tmp, cmo2, 'N', 'N', 1.0_realk, 1.0_realk, carmom(1))
			  ! <0p|y|0q> matrix = carmom(2),  x_12 = carmom_tmp(3)
			  call mat_mul(cmo1, carmom_tmp(3), 'T', 'N', 1.0_realk, 0.0_realk, tmp)
			  call mat_mul(tmp, cmo2, 'N', 'N', 1.0_realk, 1.0_realk, carmom(2))
			  ! <0p|z|0q> matrix = carmom(3),  x_12 = carmom_tmp(4)
			  call mat_mul(cmo1, carmom_tmp(4), 'T', 'N', 1.0_realk, 0.0_realk, tmp)
			  call mat_mul(tmp, cmo2, 'N', 'N', 1.0_realk, 1.0_realk, carmom(3))
			  ! tmp2 <- x^2 + y^2 + z^2
			  call mat_assign(tmp2, carmom_tmp(5))  ! 
			  call mat_daxpy(1.0_realk, carmom_tmp(8), tmp2)  !
			  call mat_daxpy(1.0_realk, carmom_tmp(10), tmp2)  !
			  ! <0p|x^2 + y^2 + z^2|0q> matrix = carmom(1),  x_12 = carmom_tmp(2)
			  call mat_mul(cmo1, tmp2, 'T', 'N', 1.0_realk, 0.0_realk, tmp)
			  call mat_mul(tmp, cmo2, 'N', 'N', 1.0_realk, 1.0_realk, carmom(4))
		  enddo
	  enddo

	  do i1 = 1, 10
		  call mat_free(carmom_tmp(i1))
	  enddo
	  call mat_free(tmp)
	  call mat_free(tmp2)
	  call mat_free(cmo1)
	  call mat_free(cmo2)
	  call free_moleculeinfo(mol1)
	  call free_moleculeinfo(mol2)
	  call ltdom_free(dom)
  
  end subroutine

 
  ! tmp for debugging. Print the matrix[S_{00}] in the mo basis
  subroutine w_print_s00(mos, smat, blat, nbast, orth_mos)
    use matrix_operations 

    type(lmatrixp), intent(inout) :: mos, smat
    type(bravais_lattice), intent(in) :: blat
    type(lmatrixp), intent(out) :: orth_mos
    integer, intent(in) :: nbast
    
    integer :: cutoff
    type(lattice_domains_type) :: dom_d0
    type(lmatrixp) :: smat_wannier
    type(matrix) :: mo, tmp
    logical :: lstat
    
	 call mat_init(tmp, mos%nrow, mos%ncol)

    cutoff = maxval(mos%cutoffs)

    call lts_init(smat_wannier, blat%dims, 2*mos%cutoffs, smat%nrow, smat%ncol, .false.)
    call lts_zero(smat_wannier)

    call mat_init(mo, mos%nrow, mos%ncol)
!    call mat_zero(mo)
    call lts_copy(mos, 0, lstat, mo)
	 if (.not. lstat) then
		 call lsquit(-1, 'matrix not initiated. mod: wanniermain, sr. w_print_s00.')
	 endif
    
    call ltdom_init(dom_d0, blat%dims,cutoff)
    call ltdom_getdomain(dom_d0, mos%cutoffs, incl_redundant=.true.)
    call get_wannier_overlap(smat_wannier, dom_d0, smat, mo)

    call lts_copy(smat_wannier, 0, lstat, tmp)
	 if (.not. lstat) then
		 call lsquit(-1, 'matrix not initiated. mod: wanniermain, sr. w_print_s00.')
	 endif
	 write (*, *) 'The overlap matrix in MO basis'
	 call mat_print(tmp, 1, tmp%nrow, 1, tmp%ncol, 6)
  
  end subroutine

  
  subroutine get_wannier_overlap(smat_wannier,dom_d0,smat,MO)

    use matrix_operations, only: mat_assign, mat_print
    
    type(lmatrixp),intent(out) :: smat_wannier
    type(lmatrixp),intent(in) :: smat
    type(lattice_domains_type),intent(in) :: dom_d0
    type(matrix),intent(in) :: MO

    !Local variables
    integer :: l1, l2, indx_l1, indx_l2
    type(matrix) :: SL1L2, tmp, tmp2
    logical :: lstat_SL1L2
    type(matrix), pointer :: ptr

!    write (*,*) 'Cutoffs overlap MO',smat_wannier%cutoffs
    
    loop_l1: do l1=1,dom_d0%nelms
       indx_l1 = dom_d0%indcs(l1)
       loop_l2: do l2=l1,dom_d0%nelms
          indx_l2 = dom_d0%indcs(l2)

          if (abs(indx_l2 - indx_l1) > maxval(smat_wannier%cutoffs)) cycle 
          
          call mat_init(SL1L2,smat%nrow,smat%ncol)
          call mat_zero(SL1L2)
!          write(*,*) 'get_SL1l2',indx_l1, indx_l2
          call lts_copy(Smat,(indx_l2 - indx_l1),lstat_SL1L2,SL1L2)
          if (.not. lstat_SL1L2) cycle

          call mat_init(tmp,MO%nrow,smat%ncol)
          call mat_init(tmp2,smat%ncol,MO%ncol)
          call mat_mul(MO,SL1L2,'T','N',1.0_realk,0.0_realk,tmp)
          call mat_mul(tmp,MO,'N','N',1.0_realk,0.0_realk,tmp2)

          !Fill Smat_Wannier
          
          ptr => lts_get(smat_wannier,indx_l2-indx_l1)
          if (.not. associated(ptr)) then
             call lts_mat_init(smat_wannier,indx_l2-indx_l1)
             ptr => lts_get(smat_wannier,indx_l2-indx_l1)
          endif
          call mat_assign(ptr, tmp2)

          call mat_free(tmp)
          call mat_free(tmp2)
          call mat_free(SL1L2)
       enddo loop_l2
    enddo loop_l1


    !write(*,*) 'Overlap on the Wannier basis'
    !call lts_print(smat_wannier,6)
    
  end subroutine get_wannier_overlap

  
end module wannier_localisation
