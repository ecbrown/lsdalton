module wannier_startguess_module
  use precision
  use wannier_types, only: &
       wannier_config, &
       bravais_lattice
  use wannier_complex_utils
  use lattice_storage
  use memory_handling, only: mem_alloc, mem_dealloc
  use wannier_test_module, only:wtest_orthonormality_wspace
  use matrix_module, only: matrix
  use matrix_operations!
  use wlattice_domains, only: ltdom_init, ltdom_free, ltdom_getdomain, &
       & lattice_domains_type
  implicit none
  private
  
  public :: wannier_orthogonalisation

  
  !type :: bloch_arrays
  !  complex(complexk), pointer, dimension(:,:) :: bloch_array
  !end type bloch_arrays 

contains


  !> @brief Orthogonalisation of the Wannier starting guess MO coefficients
  !> @author E. Rebolini, A. S. Hansen, K. R. Leikanger
  !> @date Jan. 2016
  !
  !> @param[inout] mos Starting guess MO coefficients in real space
  !> @param[inout] wconf Wannier configuration settings
  !> @param[inout] smat Overlap matrix in real space
  !> @param[in] nbast Number of basis functions
  subroutine wannier_orthogonalisation(mos,wconf,smat, nbast, lupri, luerr)

    use wannier_utils, only: w_set_kmesh 

    type(lmatrixp), intent(inout)       :: mos, smat
    type(wannier_config), intent(inout) :: wconf
    integer,intent(in)                  :: nbast, lupri, luerr
    
    real(realk), pointer                      :: kpoint_array(:, :)
    integer                                   :: n_bvk(3), nkpoint, i
    type(bloch_arrays), dimension(:), pointer :: bloch_mos

    !wconf%debug = .true.
    
    write(lupri,*) '*** Orthogonalisation of the starting guess MO ***'
    
    n_bvk = wconf%n_bvk
        
    if (n_bvk(1) == -1) then
       call lsquit(-1, 'Error: n_bvk not set, needed in  sr:wannier_orthogonalisation')
    endif
        
    nkpoint = 1
    do i = 1, wconf%blat%dims
       nkpoint = nkpoint * n_bvk(i)
    enddo

    call w_set_kmesh(kpoint_array, nkpoint, wconf%blat, n_bvk)  

    !initialize bloch_arrays "manually" (type not supported in mat_alloc)
    !each element of bloch_mos is a pointer to the Fourier transform of the
    !MOs at a given k-point
    allocate(bloch_mos(nkpoint))
    do i = 1, nkpoint
       allocate(bloch_mos(i)%bloch_array(nbast, nbast))
    enddo

    !call lts_print(mos,6)
    
    do i = 1, nkpoint
       !write (*,*) 'k-point',kpoint_array(:, i)
       call bloch_transform(mos, bloch_mos(i)%bloch_array, &
            & kpoint_array(:, i), nkpoint, nbast, wconf)
       call wannier_kspace_lowdin(bloch_mos(i)%bloch_array, nbast, smat, &
            & kpoint_array(:,i), nkpoint, wconf, lupri, luerr )
   enddo

    !back transform performed outside the loop
    call wannier_transform_mos(mos, bloch_mos, kpoint_array, nkpoint, nbast, wconf) 

    call wannier_normalization(mos,smat,nbast,wconf,lupri,luerr)
    
    if (wconf%debug) then
       write (luerr,*) 'Orthonormalised MOS in wspace' 
       call lts_print(mos,luerr)
    endif
       
    !deallocate bloch_arrays
    do i = 1, nkpoint
       deallocate(bloch_mos(i)%bloch_array)
    enddo
    deallocate(bloch_mos)
    
    call mem_dealloc(kpoint_array)
    
    if (wconf%debug) then
       call wtest_orthonormality_wspace(mos,smat,nbast,wconf,lupri,luerr)
    endif
       
  end subroutine wannier_orthogonalisation

  !> @brief Lowdin orthogonalisation in k-space
  !> Return the orthogonalised MO at a given k-point
  !> @author Elisa Rebolini
  !> @date Jan. 2016
  !> @param[inout] mos_k MO at a given k-point
  !> @param[in] nbast Number of basis functions
  !> @param[in] smat Overlap matrix in real space
  !> @param[in] kpoint Coordinates of the k-point
  !> @param[in] nkpoint Number of k-points 
  !> @param[inout] wconf Configurtion settings for Wannier module
  subroutine wannier_kspace_lowdin(mos_k,nbast,smat, kpoint, nkpoint, wconf, lupri, luerr)
    integer, intent(in)                 :: nbast, lupri, luerr
    complex(complexk), intent(inout)    :: mos_k(nbast,nbast)
    type(wannier_config), intent(inout) :: wconf
    type(lmatrixp), intent(in)          :: smat
    real(realk), intent(in)             :: kpoint(3)
    integer, intent(in)                 :: nkpoint

    complex(complexk), parameter :: c1 = cmplx(1.0), c0 = cmplx(0.0)
    complex(complexk) :: norm
         
    complex(complexk), pointer, dimension(:,:)  :: smat_k, smat_k_inv, smat_k_pq
    complex(complexk), pointer, dimension(:,:)  :: tmp, tmp2, inv_sqrt_smat_k
    integer                                     :: i, j, info
    real(realk)                                 :: norm_const

    norm = cmplx(sqrt(real(nkpoint, realk)))
    norm_const = 1._realk / sqrt(real(nkpoint, realk))
    
    !Initialization
    call mem_alloc(smat_k, nbast, nbast) !Overlap matrix in k-space
    call mem_alloc(smat_k_inv, nbast, nbast) !Invert overlap matrix in k-space
    call mem_alloc(inv_sqrt_smat_k,nbast,nbast) !Square root of the inverse overlap matrix in k-space
    
    smat_k(:,:) = 0.0_complexk
    smat_k_inv(:,:) = 0.0_complexk
    inv_sqrt_smat_k(:,:) = 0.0_complexk
    
    !Bloch transform of the overlap matrix S_mu,nu -> S(k)_mu,nu 
    call bloch_transform(smat,smat_k,kpoint, nkpoint, nbast, wconf)

    call mem_alloc(tmp,nbast,nbast)
    tmp(:,:) = 0.0_complexk
    call mem_alloc(smat_k_pq,nbast,nbast)
    smat_k_pq(:,:) = 0.0_complexk
    call zgemm('c','n',nbast,nbast,nbast,c1,mos_k,nbast,smat_k,nbast,&
         & c0,tmp,nbast)
    call zgemm('n','n',nbast,nbast,nbast,norm, &
         & tmp,nbast,mos_k,nbast,&
         & c0,smat_k_pq,nbast)
    call mem_dealloc(tmp)

    
    if (wconf%debug) then
       write(luerr,*) "transform k-point:", kpoint
       write(luerr,*) mos_k
       write(luerr,*) smat_k
       write(luerr,*) smat_k_pq
       call wannier_complex_print(smat_k_pq, nbast)

       write (luerr,*) 'S in k-space'
       do i =1,nbast
          write (luerr,*) smat_k(i,:)
       enddo
    endif
    
    !Invert overlap matrix
    call wannier_invert(smat_k_pq, smat_k_inv, nbast, wconf%debug)
    
    !Compute the sqaure root
    call wannier_sqrt(smat_k_inv,inv_sqrt_smat_k,nbast,wconf)
        
    !Orthogonalise the mos 
    call mem_alloc(tmp,nbast,nbast)
    tmp(:,:) = 0.0_complexk
    call zgemm('n','n',nbast,nbast,nbast,c1,mos_k,nbast,inv_sqrt_smat_k,nbast,&
         & c0,tmp,nbast) !transpose?
    mos_k(:,:) = tmp(:,:)
    call mem_dealloc(tmp)

    !Test Orthogonalisation
    if (wconf%debug) then
       call mem_alloc(tmp,nbast,nbast)
       tmp(:,:) = 0.0_complexk
       call mem_alloc(tmp2,nbast,nbast)
       tmp2(:,:) = 0.0_complexk
       call zgemm('c','n',nbast,nbast,nbast,c1,mos_k,nbast,smat_k,nbast,&
            & c0,tmp,nbast)
       call zgemm('n','n',nbast,nbast,nbast,c1,tmp,nbast,mos_k,nbast,&
            & c0,tmp2,nbast)
       write (luerr,*) 'Test Orthogonalisation in k space'
       do i=1,nbast
          write (luerr,*) tmp2(i,:)
       enddo
       write (luerr,*) ''
       call mem_dealloc(tmp2)
       call mem_dealloc(tmp)
    endif

    !Free memory
    call mem_dealloc(smat_k)
    call mem_dealloc(smat_k_pq)
    call mem_dealloc(smat_k_inv)
    call mem_dealloc(inv_sqrt_smat_k)

  end subroutine wannier_kspace_lowdin

!> @brief Normalize the transformed mos
!> @author Audun Skau Hansen
!> @date January 2016
!> @param[inout] mos MOs 
!> @param[in] nbast Number of basis functions
!> @param[in] smat Overlap matrix in real space
!> @param[inout] wconf Configurtion settings for Wannier module
  subroutine wannier_normalization(mos,smat,nbast,wconf,lupri,luerr)
    use wannier_types
    
    type(lmatrixp), intent(inout)       :: mos
    type(lmatrixp), intent(in)          :: smat
    type(wannier_config), intent(inout) :: wconf
    integer,intent(in)                  :: nbast,lupri,luerr

    type(lattice_domains_type) :: dom
    type(matrix) :: c_n,c_m, s_nm,tmp,mat_test
    type(matrix), pointer :: c_n_ptr
    logical :: lstat_n, lstat_m, lstat_s
    integer :: n, m, indx_n, indx_m, i,j
    integer :: l1, l2, indx_l1, indx_l2
    integer :: indx_ml1, indx_ml2

    !Initailization of the domain d0
    call ltdom_init(dom, wconf%blat%dims, maxval(mos%cutoffs))
    call ltdom_getdomain(dom, mos%cutoffs, incl_redundant=.true.)

    !Allocation of the lattice matrices
    call mat_init(c_n, mos%nrow, mos%ncol)
    call mat_init(c_m, mos%nrow, mos%ncol)
    call mat_init(s_nm, mos%nrow, mos%ncol)
    call mat_init(tmp, mos%nrow, mos%ncol)
    call mat_init(mat_test, mos%nrow, mos%ncol)
    call mat_zero(mat_test)

    !calculate inner product of wannier funcs.
    do n = 1, dom%nelms
      do m = 1, dom%nelms
        indx_n = dom%indcs(n)
        indx_m = dom%indcs(m)
        
        call mat_zero(c_n) 
        call mat_zero(c_m)

        call lts_copy(mos,indx_n,lstat_n,c_n)
        call lts_copy(mos,indx_m,lstat_m,c_m)
        
        call mat_zero(s_nm)
        call lts_copy(smat,indx_n-indx_m,lstat_s,s_nm)
     
        !write(*,*) lstat_n, lstat_m, lstat_s
        if (.not. (lstat_M .and. lstat_N .and. lstat_S)) cycle

        call mat_mul(c_n, s_nm,'T','N',1.0_realk,0.0_realk,tmp)
        call mat_mul(tmp,c_m,'N','N',1.0_realk,1.0_realk,mat_test)
      enddo
    enddo

    if (wconf%debug) then
       write(luerr,*) "Current normalization"
       !call mat_print(mat_test,1,mos%nrow, 1,mos%ncol,6)
       write(luerr,*) mat_test%elms
    endif
    
    !normalize the coefficients
    do n = 1, dom%nelms
      indx_n = dom%indcs(n)

      c_n_ptr => lts_get(mos, indx_n)
      if (.not. associated(c_n_ptr)) cycle
 
      write(luerr,*) c_n_ptr%elms
      do i=1, nbast
        do j=1, nbast
          !write(*,*) (i-1)*nbast + j,&
          !& i,j,c_n_ptr%elms((i-1)*nbast + j),"/", sqrt(mat_test%elms((i-1)*nbast + i))
          c_n_ptr%elms((i-1)*nbast + j) = & 
          & c_n_ptr%elms((i-1)*nbast + j)/sqrt(mat_test%elms((i-1)*nbast + i))
        enddo
      enddo

      !write(*,*) c_n_ptr%elms
      !write(*,*) " "
    enddo
    
    !Free the lattice matrices
    call mat_free(c_n)
    call mat_free(c_m)
    call mat_free(s_nm)
    call mat_free(tmp)
    call mat_free(mat_Test)
    
    !Free the domain
    call ltdom_free(dom)

  end subroutine wannier_normalization
  
  
end module wannier_startguess_module
