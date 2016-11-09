!> @file 
!> Contains wrappers for complex Lapack functions 
!> Should ideally be replaced by extending the matrix type to complex
!arrays.

module wannier_complex_utils
  use precision
  use wannier_types, only: &
       wannier_config, &
       bravais_lattice
  use matrix_module, only: &
       matrix
  use wlattice_domains, only: &
       ltdom_init, &
       ltdom_free, &
       ltdom_getlayer, &
       lattice_domains_type, &
       ltdom_getdomain, &
       ltdom_getintersect, &
       ltdom_contains
  use lattice_storage
  !use memory_handling, only: mem_dealloc
  use wannier_utils, only: &
       wu_indxtocoor, &
       wu_indxtolatvec, &
       wtranslate_molecule, &
       wcopy_atompositions
  use matrix_operations, only: &
       mat_daxpy, &
       mat_free, &
       mat_init, &
       mat_mul, &
       mat_zero, &
       mat_dotproduct, &
       mat_abs_max_elm, &
       mat_trans, &
       mat_dsyev, &
       mat_add, &
       mat_print, &
       mat_copy
  use memory_handling, only: mem_alloc, mem_dealloc
  use TYPEDEFTYPE
  use configurationType
  use av_utilities
  !use wannier_startguess, only: bloch_arrays
  
  implicit none
  private
  complex(complexk), parameter :: c1 = cmplx(1.0), c0 = cmplx(0.0)
  public :: wannier_zheev, &
            wannier_similarity_transform, &
            wannier_array_to_mat, &
            wannier_mat_to_array, &
            wannier_get_unitary, &
            wannier_invert, &
            wannier_invert_svd,&
            wannier_sqrtinvert_svd,&
            wannier_invert_test, &
            bloch_transform, &
            bloch_transform_mos, &
            wannier_transform, &
            bloch_arrays, &
            wannier_complex_print, &
            wannier_sqrt, &
            wannier_transform_mos, &
            ba_print
 
  type :: bloch_arrays
    complex(complexk), pointer, dimension(:,:) :: bloch_array
  end type bloch_arrays 
contains

  subroutine ba_print(mat,dim,iounit)
    complex(complexk), intent(in) :: mat(:,:)
    integer, intent(in)           :: dim,iounit

    integer :: i

    write(iounit,*) ''
    do i = 1,dim
       write(iounit,*) mat(i,:)
    enddo
    write(iounit,*) ''
    
  end subroutine ba_print
  
  !> @brief Find the inverse of a complex array
  subroutine wannier_invert(u_array, u_array_inverted,  nbast, debug)

    complex(complexk), intent(in)    :: u_array(nbast,nbast)
    complex(complexk), intent(inout) :: u_array_inverted(nbast,nbast)
    integer, intent(in)              :: nbast
    logical, intent(in)              :: debug
    
    complex(complexk), pointer, dimension(:,:) :: a,tmp
    complex(complexk), pointer, dimension(:)   :: work
    integer, pointer, dimension(:) :: ipiv
    integer :: i, j, info, error
    complex(complexk) :: trace
    
    call mem_alloc(a,nbast,nbast)
    call mem_alloc(work,nbast)
    call mem_alloc(ipiv,nbast)
    
    a(:,:) = u_array(:,:)
    
    call zgetrf(nbast, nbast, a, nbast, ipiv, info)
 !   write (*,*) ''
 !   do i=1,nbast
 !      write(*,*) a(i,:)
 !   enddo
    call zgetri(nbast, a, nbast, ipiv, work, nbast, info)
 !   write (*,*) ''
 !   write (*,*) 'info',info
 !   do i=1,nbast
 !      write(*,*) a(i,:)
 !   enddo
    
    
    u_array_inverted = a
   
    call mem_dealloc(a)
    call mem_dealloc(work)
    call mem_dealloc(ipiv)
        
    if (debug) then
       call mem_alloc(tmp,nbast,nbast)
       tmp(:,:) = 0.0_complexk
       call zgemm('n','n',nbast,nbast,nbast, c1, u_array, nbast, u_array_inverted, nbast, &
            & c0, tmp, nbast)

       trace = c0
       !write (*,*) 'S * S^-1'
       do i = 1, nbast
          trace = trace + tmp(i,i)
          !write (*,*) tmp(i,:)
       enddo
       if (abs(real(trace) - nbast) > 1d-12) then
          call lsquit('S * S^-1 /= Id', -1)
       endif
       call mem_dealloc(tmp)
       
    endif
    
  end subroutine wannier_invert

  !> @brief Find the inverse of a rank-deficient complex array
  subroutine wannier_invert_svd(u_array, u_array_inverted,  nbast, debug)

    complex(complexk), intent(in)    :: u_array(nbast,nbast)
    complex(complexk), intent(inout) :: u_array_inverted(nbast,nbast)
    integer, intent(in)              :: nbast
    logical, intent(in)              :: debug

    real(realk),pointer                        :: s(:),rwork(:)
    complex(complexk), pointer, dimension(:,:) :: a,tmp,u,vt,s2d
    complex(complexk), pointer, dimension(:)   :: work
    integer                                    :: i, j, info
    real(realk),parameter :: thr = 1e-5_realk
    
    call mem_alloc(a,nbast,nbast)
    call mem_alloc(s,nbast)
    call mem_alloc(u,nbast,nbast)
    call mem_alloc(vt,nbast,nbast)
    call mem_alloc(work,3*nbast)
    call mem_alloc(rwork,5*nbast)
    call mem_alloc(s2d,nbast,nbast)
    call mem_alloc(tmp,nbast,nbast)

    
    a(:,:) = u_array(:,:)
    u(:,:) = c0
    vt(:,:) = c0
    s(:) = 0.0_realk
    s2d(:,:) = c0

    call zgesvd('A','A',nbast,nbast,a,nbast,s,u,nbast,vt,nbast,work,3*nbast,rwork,info)
!    write(*,*) ''
!    write(*,*) 'SVD Overlap',s
    
    do i = 1,nbast
       if (s(i) < thr) then
          write (*,*) 'Overlap critically small',s(i)
       else
          s2d(i,i) = 1/s(i)
       endif
    enddo

    tmp(:,:) = 0.0_complexk
    call zgemm('c','n',nbast,nbast,nbast,c1,vt,nbast,s2d,nbast,c0,tmp,nbast)
    call zgemm('n','c',nbast,nbast,nbast,c1,tmp,nbast,u,nbast,c0,u_array_inverted,nbast)
    
!    write(*,*) 'S^-1 SVD',u_array_inverted
    
    
    call mem_dealloc(a)
    call mem_dealloc(s)
    call mem_dealloc(u)
    call mem_dealloc(vt)
    call mem_dealloc(work)
    call mem_dealloc(rwork)
    call mem_dealloc(s2d)
    call mem_dealloc(tmp)
            
  end subroutine wannier_invert_svd

   !> @brief Find the inverse of a rank-deficient complex array
  subroutine wannier_sqrtinvert_svd(u_array, u_array_inverted,  nbast, debug)

    complex(complexk), intent(in)    :: u_array(nbast,nbast)
    complex(complexk), intent(inout) :: u_array_inverted(nbast,nbast)
    integer, intent(in)              :: nbast
    logical, intent(in)              :: debug

    real(realk),pointer                        :: s(:),rwork(:)
    complex(complexk), pointer, dimension(:,:) :: a,tmp,u,vt,s2d
    complex(complexk), pointer, dimension(:)   :: work
    integer                                    :: i, j, info
    real(realk),parameter :: thr = 1e-5_realk
    
    call mem_alloc(a,nbast,nbast)
    call mem_alloc(s,nbast)
    call mem_alloc(u,nbast,nbast)
    call mem_alloc(vt,nbast,nbast)
    call mem_alloc(work,3*nbast)
    call mem_alloc(rwork,5*nbast)
    call mem_alloc(s2d,nbast,nbast)
    call mem_alloc(tmp,nbast,nbast)

    
    a(:,:) = u_array(:,:)
    u(:,:) = c0
    vt(:,:) = c0
    s(:) = 0.0_realk
    s2d(:,:) = c0

    call zgesvd('A','A',nbast,nbast,a,nbast,s,u,nbast,vt,nbast,work,3*nbast,rwork,info)
    !write(*,*) ''
    !write(*,*) 'SVD Overlap',s
    
    do i = 1,nbast
       if (s(i) < thr) then
          write (*,*) 'Overlap critically small',s(i)
       else
          s2d(i,i) = 1.0_realk / (sqrt(s(i)))
       endif
    enddo

    tmp(:,:) = 0.0_complexk
    call zgemm('c','n',nbast,nbast,nbast,c1,vt,nbast,s2d,nbast,c0,tmp,nbast)
    call zgemm('n','c',nbast,nbast,nbast,c1,tmp,nbast,u,nbast,c0,u_array_inverted,nbast)
    
!    write(*,*) 'S^-1 SVD',u_array_inverted
    
    
    call mem_dealloc(a)
    call mem_dealloc(s)
    call mem_dealloc(u)
    call mem_dealloc(vt)
    call mem_dealloc(work)
    call mem_dealloc(rwork)
    call mem_dealloc(s2d)
    call mem_dealloc(tmp)
            
  end subroutine wannier_sqrtinvert_svd


  
  !> @brief Perform a unitary transformation V' = U^-1 V U
  subroutine wannier_similarity_transform(vtilde_array, u_array, v_array)
    complex(complexk), intent(inout) :: vtilde_array(:,:)
    
    complex(complexk), intent(in) :: u_array(:,:), v_array(:,:)

    !vtilde_array = u_array
  end subroutine wannier_similarity_transform

  subroutine wannier_mat_to_array(data_mat, data_array)
    complex(complexk), intent(inout) :: data_mat(:,:), data_array(:,:)
  end subroutine wannier_mat_to_array

  subroutine wannier_get_unitary()
  end subroutine wannier_get_unitary


!> @brief Array to LSDalton mat converter
  subroutine wannier_array_to_mat(data_array, data_mat)
    complex(complexk), intent(inout) :: data_array(:,:), data_mat(:,:)
    
  end subroutine wannier_array_to_mat

!> @brief Wrappper for Lapack hermitean eigenvalue solver (zheev) for complex arrays
!> @author Audun Skau Hansen
!> @date 2015
  subroutine wannier_zheev(complex_array, nbast, eigenvalues)
    integer, intent(in) :: nbast 
    complex(complexk), intent(inout)  :: complex_array(nbast,nbast)
    real(realk),  intent(inout)  :: eigenvalues(nbast)
    
    complex(complexk), dimension(:), pointer   :: work
    real(realk), dimension(:), pointer      :: rwork, w
    integer :: info, lwork, i

    lwork = max(1, 2*nbast - 1) 
   
    call mem_alloc(w, nbast)
    call mem_alloc(rwork, max(1, 3*nbast-2))
    call mem_alloc(work, max(1, lwork))
   
    !calculate eigenvalues
    call zheev('n', 'l', nbast, complex_array, nbast, &
               & eigenvalues, work, lwork, rwork, info)  

    call mem_dealloc(w)
    call mem_dealloc(rwork)
    call mem_dealloc(work)

  end subroutine wannier_zheev


!> @brief Transformation from k-space to wannier space
!> @author Audun Skau Hansen
!> @date   January, 2016
!> @param  wannier_mat  lattice of coefficients in wannier space 
!> @param  bloch_mats a set of coefficients in k-space 
!> @param  kpoints a 3 x npoints array containing the k-points
!> @param  nkpoints the number of k-points
!> @param  nbast size of the basis
!> @param  wconf wannier configuration
  subroutine wannier_transform(wannier_mat,bloch_mats,kpoints,nkpoints,nbast,wconf,norm)

    integer,intent(in)                  :: nbast, nkpoints
    type(lmatrixp), intent(inout)       :: wannier_mat
    real(realk), intent(in)             :: kpoints(3, nkpoints)
    real(realk)                         :: kpoint(3)
    type(wannier_config), intent(inout) :: wconf
    type(bloch_arrays), intent(in)      :: bloch_mats(nkpoints)
    complex(complexk), optional         :: norm
    
    type(lattice_domains_type) :: dom
    integer                    :: i,indx_l, j, k, l, kl
    type(matrix)               :: mat_L,wannier_i,wannier_r !reusing names
    type(matrix), pointer      :: ptr
    logical                    :: lstat
    real(realk)                :: latvec(3)
    real(realk)                :: k_dot_r, expon_kr_real, expon_kr_imag, norm_const
    complex(complexk)          :: expon_kr!, k_mat(nbast, nbast) 
    complex(complexk), pointer, dimension(:,:) :: wannier_mat_k
    complex(complexk), pointer, dimension(:,:) :: k_mat,tmp
    
    allocate(k_mat(nbast, nbast))
    call mem_alloc(wannier_mat_k, nbast, nbast)
    wannier_mat_k = 0.0_complexk
    if (present(norm)) then
       norm_const = norm
    else
       norm_const = 1._realk / sqrt(real(nkpoints, realk))
    endif
    
    !Initialization
    call mat_init(wannier_r,nbast,nbast)
    call mat_init(wannier_i,nbast,nbast)
    call mat_init(mat_L,nbast,nbast)
    call mat_zero(wannier_r)
    call mat_zero(wannier_i)
    
    call ltdom_init(dom, wannier_mat%periodicdims, maxval(wannier_mat%cutoffs))
    call ltdom_getdomain(dom, wannier_mat%cutoffs, incl_redundant=.true.)

    !Loop over the cells in the domain dom
    do i = 1, dom%nelms 
       indx_l = dom%indcs(i)
              
       
       call mat_zero(mat_L)
       
       latvec = wu_indxtolatvec(wconf%blat, indx_l)

       !sum over all k-points (or rather, only positive ones?)
       do j = 1, nkpoints
         kpoint = kpoints(:, j)

         !MO coeffs for the given k-point
         k_mat = bloch_mats(j)%bloch_array
          
         k_dot_r = kpoint(1)*latvec(1) + kpoint(2)*latvec(2) + &
                 & kpoint(3)*latvec(3)

         expon_kr = norm_const * exp(-cmplx(0,1)*k_dot_r) 

         
         call mem_alloc(tmp,nbast,nbast)
         tmp(:,:) = 0.0_complexk
         call zaxpy(nbast*nbast, expon_kr, k_mat, 1, tmp, 1)
         do k=1,nbast        
            do l=1,nbast
               kl = (l-1) * nbast + k
               mat_L%elms(kl) = mat_L%elms(kl) + real(tmp(k,l))
            enddo
         enddo
         call mem_dealloc(tmp)
         !note: mat_L%elms is a real array, but are we sure no imaginary parts
         !remains? --> well obviously it is not the case !!!!
         !> @todo Sum k-points by pair k, -k in order to get a real 


         !Compute and accumulate the real and imaginary part of the Bloch matrix
         !call mat_daxpy(expon_kr_imag, k_mat, wannier_i)
         !call mat_daxpy(expon_kr_real, k_mat, wannier_r)

       enddo

      
       !MOs in the wannier basis now contained in mat_L%elms
       !set the coefficients and assert that wannier_i == 0
       !check the following with Karl:

       
       ptr => lts_get(wannier_mat, indx_l)
       if (.not.associated(ptr)) then
          call lts_mat_init(wannier_mat, indx_l)
          ptr => lts_get(wannier_mat, indx_l)
       endif
       !write(*,*) "transformed elms:", mat_L%elms, indx_l
       !write(*,*) "-----------------------------"
       call mat_copy(1.0_realk,mat_L,ptr)
       !write(*,*) "elements copied"
              
    enddo

    
    !combine the real and imaginary parts
    !bloch_mat = reshape(cmplx(1,0)*bloch_r%elms + &
    !     & cmplx(0,1)*bloch_i%elms, (/nbast, nbast/))

    
    call ltdom_free(dom)
    call mat_free(wannier_r)
    call mat_free(wannier_i)
    call mat_free(mat_L)

    call mem_dealloc(wannier_mat_k)
    deallocate(k_mat)
  end subroutine wannier_transform

  !> @brief Transformation from k-space to wannier space for the MOS
  !> @author Elisa Rebolini
  !> @date   January, 2016
  !> @param  mos_w  lattice of coefficients in wannier space 
  !> @param  mos_k_array Array of the MO coefficients in all k-points 
  !> @param  kpoints a 3 x npoints array containing the k-points
  !> @param  nkpoints the number of k-points
  !> @param  nbast size of the basis
  !> @param  wconf wannier configuration
  subroutine wannier_transform_mos(mos_w,mos_k_array,kpoints,nkpoints,nbast,wconf)

    integer,intent(in)                  :: nbast, nkpoints
    type(lmatrixp), intent(inout)       :: mos_w
    real(realk), intent(in)             :: kpoints(3, nkpoints)
    type(wannier_config), intent(inout) :: wconf
    type(bloch_arrays), intent(in)      :: mos_k_array(nkpoints)

    type(lattice_domains_type) :: dom
    real(realk)                :: vecM(3), vecK(3)
    integer                    :: m, indx_m, k, i, j, ij, norb
    real(realk)                :: k_dot_M
    complex(complexk)          :: exp_ikM
    complex(complexk), pointer, dimension(:,:)  :: mos_k, tmp
    type(matrix)               :: tmp_real
    type(matrix), pointer      :: ptr

    complex(complexk), parameter :: c1 = cmplx(1.0), c0 = cmplx(0.0)

    norb = mos_w%ncol
    
    !Allocation of the intermediate matrices
    call mem_alloc(mos_k, nbast, norb)
    call mem_alloc(tmp, nbast, norb)
    call mat_init(tmp_real,nbast, norb)
    
    !Initialisation of the domain d_0
    call ltdom_init(dom, mos_w%periodicdims, maxval(mos_w%cutoffs))
    call ltdom_getdomain(dom, mos_w%cutoffs, incl_redundant=.true.)

    !Loop over the lattice cells
    loop_m: do m=1,dom%nelms 
       indx_m = dom%indcs(m)

       !Coordinates of the lattice vector vec(M)
       vecM = wu_indxtolatvec(wconf%blat, indx_M)

       !Initialization of the sum over the k-points
       tmp(:,:) = 0.0_complexk
       
       !Loop over the k-points
       loop_k: do k=1,nkpoints
          !Coordinates of the k-point k
          vecK = kpoints(:, k)
          !Scalar product vec(K).vec(M)
          k_dot_M = vecK(1)*vecM(1) + vecK(2)*vecM(2) + vecK(3)*vecM(3)
          !Exponential prefactor exp(ikM)/N_BvK
          exp_ikM = exp(cmplx(0,1)*k_dot_M) / real(nkpoints,realk)
          !MO coefficient at k-point k
          mos_k(:,:) = c0
          mos_k = mos_k_array(k)%bloch_array
          !Nultiplication of the MO by the exponential prefactor for k-point k
          !add it to the tmp matrix
          call zaxpy(nbast*norb, exp_ikM, mos_k, 1, tmp, 1)
       enddo loop_k
       !copy the real part of tmp into tmp_real
       do i=1,nbast
          do j=1,norb
             ij = (j-1) * nbast + i
             tmp_real%elms(ij) = real(tmp(i,j),realk)
          enddo
       enddo
       !Assign a pointer to the transformed mos to the corresponding block os mos_w
       ptr => lts_get(mos_w, -indx_M)
       call mat_copy(1.0_realk,tmp_real,ptr)
       
       !write(*,*) 'MOS W-space',indx_m
       !do i=1,nbast
       !   write(*,*) tmp(i,:)
       !enddo
       !write(*,*) ''
    enddo loop_m

    !Deallocation of the intermediate matrices
    call mem_dealloc(mos_k)
    call mem_dealloc(tmp)
    call mat_free(tmp_real)
    
    !Free domain
    call ltdom_free(dom)
    
  end subroutine wannier_transform_mos

  !> @brief transform the intial Wannier functions to Bloch functions
  !> |kp> = 1/sqrt(N_BvK) sum_L exp(ik.L) |Lp> with |Lp> = sum_mu |L mu> C_0mu,0p
  subroutine bloch_transform_mos(wannier_mat,bloch_mat,kpoint,nkpoint,nbast,wconf,lupri,luerr)

    integer,intent(in)                      :: nbast,lupri,luerr
    type(lmatrixp), intent(in)              :: wannier_mat
    complex(complexk), pointer, intent(out) :: bloch_mat(:,:)!(nbast,nbast)
    real(realk), intent(in)                 :: kpoint(3)
    type(wannier_config), intent(inout)     :: wconf

    type(lattice_domains_type) :: dom
    integer                    :: i,indx_l,nkpoint,norb
    type(matrix)               :: mat_L,bloch_i,bloch_r
    logical                    :: lstat
    real(realk)                :: latvec(3)
    real(realk)                :: k_dot_r, expon_kr_real, expon_kr_imag, norm_const
    complex(complexk)          :: expon_kr
	 
    norm_const = 1._realk / sqrt(real(nkpoint, realk))
    norb = wannier_mat%ncol
    
    !Initialization
    call mat_init(bloch_r,nbast,norb)
    call mat_init(bloch_i,nbast,norb)
    call mat_init(mat_L,nbast,norb)
    call mat_zero(bloch_r)
    call mat_zero(bloch_i)
    
    call ltdom_init(dom, wannier_mat%periodicdims, maxval(wannier_mat%cutoffs))
    call ltdom_getdomain(dom, wannier_mat%cutoffs, incl_redundant=.true.)
    !Loop over the cells in the domain dom
    do i = 1, dom%nelms 
       indx_l = dom%indcs(i)

       call mat_zero(mat_L)
       call lts_copy(wannier_mat, -indx_L, lstat, mat_L)
       if (.not. lstat)  cycle

       latvec = wu_indxtolatvec(wconf%blat, indx_l)

       k_dot_r = kpoint(1)*latvec(1) + kpoint(2)*latvec(2) + &
            & kpoint(3)*latvec(3)

       expon_kr = norm_const * exp(cmplx(0,-1)*k_dot_r)
       expon_kr_real = real(expon_kr)
       expon_kr_imag = imag(expon_kr)
       
       !Compute and accumulate the real and imaginary part of the Bloch matrix
       call mat_daxpy(expon_kr_imag, mat_L, bloch_i)
       call mat_daxpy(expon_kr_real, mat_L, bloch_r)
       
    enddo

    !combine the real and imaginary parts
    bloch_mat = reshape(cmplx(1,0)*bloch_r%elms + &
         & cmplx(0,1)*bloch_i%elms, (/nbast, norb/))

    call ltdom_free(dom)
    call mat_free(bloch_r)
    call mat_free(bloch_i)
    call mat_free(mat_L)

  end subroutine bloch_transform_mos


  !> @brief transform from Wannier to Bloch space
  !> S^k_mu nu = sum_L exp(ik.L) S^L_mu nu
  subroutine bloch_transform(wannier_mat,bloch_mat,kpoint,nkpoint,nbast,wconf,lupri,luerr)

    integer,intent(in)                  :: nbast,lupri,luerr
    type(lmatrixp), intent(in)          :: wannier_mat
    complex(complexk), intent(out)      :: bloch_mat(nbast,nbast)
    real(realk), intent(in)             :: kpoint(3)
    type(wannier_config), intent(inout) :: wconf

    type(lattice_domains_type) :: dom
    integer                    :: i,indx_l,nkpoint
    type(matrix)               :: mat_L,bloch_i,bloch_r
    logical                    :: lstat
    real(realk)                :: latvec(3)
    real(realk)                :: k_dot_r, expon_kr_real, expon_kr_imag, norm_const
    complex(complexk)          :: expon_kr
	 
    norm_const = 1._realk 

    !Initialization
    call mat_init(bloch_r,nbast,nbast)
    call mat_init(bloch_i,nbast,nbast)
    call mat_init(mat_L,nbast,nbast)
    call mat_zero(bloch_r)
    call mat_zero(bloch_i)
    
    call ltdom_init(dom, wannier_mat%periodicdims, maxval(wannier_mat%cutoffs))
    call ltdom_getdomain(dom, wannier_mat%cutoffs, incl_redundant=.true.)
    !Loop over the cells in the domain dom
    do i = 1, dom%nelms 
       indx_l = dom%indcs(i)

       call mat_zero(mat_L)
       call lts_copy(wannier_mat, indx_L, lstat, mat_L)
       if (.not. lstat)  cycle

       latvec = wu_indxtolatvec(wconf%blat, indx_l)

       k_dot_r = kpoint(1)*latvec(1) + kpoint(2)*latvec(2) + &
            & kpoint(3)*latvec(3)

       expon_kr = norm_const * exp(cmplx(0,1)*k_dot_r)
       expon_kr_real = real(expon_kr)
       expon_kr_imag = imag(expon_kr)
       
       !Compute and accumulate the real and imaginary part of the Bloch matrix
       call mat_daxpy(expon_kr_imag, mat_L, bloch_i)
       call mat_daxpy(expon_kr_real, mat_L, bloch_r)
       
    enddo

    !combine the real and imaginary parts
    bloch_mat = reshape(cmplx(1,0)*bloch_r%elms + &
         & cmplx(0,1)*bloch_i%elms, (/nbast, nbast/))

    call ltdom_free(dom)
    call mat_free(bloch_r)
    call mat_free(bloch_i)
    call mat_free(mat_L)

  end subroutine bloch_transform
  
!> @brief Manual test of complex array inversion, to be removed later on
  subroutine wannier_invert_test()
      complex(complexk) :: mat_a(2,2), mat_ai(2,2)

      mat_a(1,1) = cmplx(0.5, 0.5)
      mat_a(2,1) = cmplx(0.0, 0.7)
      mat_a(1,2) = cmplx(1.0, 1.1)
      mat_a(2,2) = cmplx(0.5,-0.4)


      call wannier_invert(mat_a, mat_ai, 2, .true.)

      !write(*,*) mat_ai

  end subroutine wannier_invert_test

!> @brief Print complex array properly
  subroutine wannier_complex_print(zarray, nbast)
    integer, intent(in) :: nbast
    
    complex(complexk), intent(in) :: zarray(nbast, nbast)
    integer :: i
    do i = 1, nbast
      write(*,*) zarray(:, i)
    enddo

  end subroutine wannier_complex_print


  !> @brief Computes the square root of a square complex matrix
  !> N.B. the square root of a matrix is not uniquely defined!
  !> @author E. Rebolini
  !> @date Jan 2016
  !> @param mat Square complex matrix
  !> @param sqrt_mat Square root of mat
  !> @param nbast Number of basis functions
  !> @param wconf Wannier configuration settigs
  subroutine wannier_sqrt(mat,sqrt_mat,nbast,wconf)
    integer, intent(in)                 :: nbast
    complex(complexk), intent(inout)    :: mat(nbast,nbast),sqrt_mat(nbast,nbast)
    type(wannier_config), intent(inout) :: wconf

    complex(complexk), pointer, dimension(:,:)  :: cholesky, matU, matVT
    complex(complexk), pointer, dimension(:,:)  :: tmp, tmp2, tmp_debug, mat_copy, mat_diff, mat_copy2
    complex(complexk), pointer, dimension(:)    :: work
    real(realk), pointer, dimension(:)          :: matSigma, rwork
    complex(complexk), pointer, dimension(:,:)  :: matSigma2D
    integer                                     :: i, j, info, lwork
    real(realk)                                 :: dzasum,sum

    lwork = 5*nbast
    
    call mem_alloc(cholesky,nbast,nbast)
    cholesky(:,:) = 0.0_complexk

    call mem_alloc(tmp,nbast,nbast)
    call mem_alloc(matSigma,nbast)
    call mem_alloc(matU,nbast,nbast)
    call mem_alloc(matVT,nbast,nbast)
    call mem_alloc(work,lwork)
    call mem_alloc(rwork,lwork)
    call mem_alloc(matSigma2D,nbast,nbast)
    matSigma2D(:,:) = 0.0_complexk
    matSigma(:) = 0.0_realk
    matU(:,:) = 0.0_complexk
    matVT(:,:) = 0.0_complexk

    
    
    !Copy invS to test the Cholesky deco;position
    if (wconf%debug) then
       call mem_alloc(mat_copy,nbast,nbast)
       call mem_alloc(mat_copy2,nbast,nbast)
       call mem_alloc(tmp_debug,nbast,nbast)
       call mem_alloc(tmp2,nbast,nbast)
       call mem_alloc(mat_diff,nbast,nbast)
       mat_copy(:,:) = mat(:,:)
       !write (*,*) ''
       !write (*,*) '*** S^-1'
       !do i=1,nbast
       !   write (*,*) mat(i,:)
       !enddo
    endif
       
    
    !Cholesky decomposition
    call zpotrf('u', nbast, mat, nbast, info)
    if (.not. (info == 0)) then
       write (*,*) 'ZPOTRF failed with INFO =', INFO
    endif
    do i = 1, nbast
       do j=i, nbast
          cholesky(i,j) = mat(i,j)
       enddo
    enddo
        
    !Test Cholesky
    !Test if copy of S^-1 - G^T * G = 0
    if (wconf%debug) then
       
       tmp_debug(:,:) = 0.0_complexk
       sum = c0
       
       call zgemm('c','n',nbast,nbast,nbast,c1,cholesky,nbast,cholesky,nbast, &
            & c0,tmp_debug,nbast)

       mat_diff(:,:) = mat_copy(:,:) - tmp_debug(:,:)
       do i =1,nbast
          do j = 1,nbast
             sum = sum + abs(mat_diff(i,j)) 
          enddo
       enddo

       if (real(sum) > 1d-12) call lsquit('Cholesky S^-1', -1)
    endif
    
    !SVD decomposition
    !copy for test of SVD
    if (wconf%debug) then
       mat_copy2(:,:) = cholesky(:,:)
    endif
       
    call zgesvd('A','A',nbast,nbast,cholesky,nbast,matSigma,matU,nbast,matVT,nbast, &
         & WORK,lwork,rwork,INFO)
    if (.not. (info == 0)) then
       write (*,*) 'ZGESVD failed with INFO =', INFO
    endif
    
    do i=1,nbast
       matSigma2D(i,i) = matSigma(i)
    enddo
    
    !Test SVD
    if (wconf%debug) then
       tmp_debug(:,:) = 0.0_complexk
       tmp2(:,:) = 0.0_complexk

       call zgemm('n','n',nbast,nbast,nbast,c1,matU,nbast,matSigma2D,nbast, &
            & c0,tmp_debug,nbast)
       call zgemm('n','n',nbast,nbast,nbast,c1,tmp_debug,nbast,matVT,nbast, &
            & c0,tmp2,nbast)

       !Test if U * Sigma * V^T gives G back
       mat_diff(:,:) = mat_copy2(:,:) - tmp2(:,:)
       sum = c0
       do i = 1,nbast
          do j= 1, nbast
             sum = sum + abs(mat_diff(i,j))
          enddo
       enddo
       if (real(sum) > 1d-12) call lsquit('SVD decomposition', -1)
    endif
        
    !Construction of the square root V * Sigma * V^T
    !For some reason, the convention for the Cholesky decomp. is different for complex matrices
    !Thus one has to take V * Sigma * V^T instead of U * Sigma * U^T
    
    tmp(:,:) = 0.0_complexk
    call zgemm('c','n',nbast,nbast,nbast,c1,matVT,nbast,matSigma2D,nbast,c0,tmp,nbast)
    call zgemm('n','n',nbast,nbast,nbast,c1,tmp,nbast,matVT,nbast,c0,sqrt_mat,nbast)

    !Test square root
    if (wconf%debug) then
       
       tmp2(:,:) = 0.0_complexk
       call zgemm('n','n',nbast,nbast,nbast,c1,sqrt_mat,nbast, &
            & sqrt_mat,nbast,c0,tmp2,nbast)
       
       mat_diff(:,:) = mat_copy(:,:) - tmp2(:,:)
       !Test if S^{-1/2} * S^{-1/2} = S^-1

       sum = dzasum(nbast*nbast,mat_diff,1) / (nbast*nbast)
       if (sum > 1d-12) call lsquit('S^-1/2',-1)
       
    endif

    call mem_dealloc(cholesky)
    call mem_dealloc(matSigma2D)
    call mem_dealloc(matVT)
    call mem_dealloc(matSigma)
    call mem_dealloc(matU)
    call mem_dealloc(work)
    call mem_dealloc(rwork)
    call mem_dealloc(tmp)
    
    if (wconf%debug) then
       call mem_dealloc(tmp_debug)
       call mem_dealloc(tmp2)
       call mem_dealloc(mat_diff)
       call mem_dealloc(mat_copy)
       call mem_dealloc(mat_copy2)
    endif
    
  end subroutine wannier_sqrt
  
end module wannier_complex_utils
