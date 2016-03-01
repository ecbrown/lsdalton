module wannier_HF

  use precision
  use wannier_types
  use lattice_storage
  use wlattice_domains
  use matrix_module, only: &
       matrix
  use matrix_operations, only: &
       mat_daxpy, &
       mat_free, &
       mat_init, &
       mat_mul, &
       mat_zero, &
       mat_tr, &
       mat_add
  
  implicit none
  private
  public :: wannier_HF_energy

contains

  function wannier_HF_energy(dens, fockmat, enn, oneptoper, wconf, lupri, luerr) result(EHF)
    
    implicit none
    type(lmatrixp), intent(inout)       :: dens, fockmat, oneptoper
    real(realk), intent(in)             :: enn
    type(wannier_config), intent(inout) :: wconf
    real(realk)                         :: EHF
    integer,intent(in)                  :: lupri, luerr

    type(lattice_domains_type) :: dom
    integer                    :: m, indx_m, nbast, i
    type(matrix)               :: F_0M, H_0M, D_M0, tmp, tmp2
    logical                    :: lstat_0M, lstat_M0
    real(realk)                :: trace
    
    !Initailization of the domain on 2d0
    call ltdom_init(dom, wconf%blat%dims, maxval(dens%cutoffs))
    call ltdom_getdomain(dom, dens%cutoffs, incl_redundant=.true.)

    !Allocation of the lattice matrices
    nbast=dens%nrow
    
    call mat_init(D_M0,nbast,nbast)
    call mat_init(F_0M,nbast,nbast)
    call mat_init(H_0M,nbast,nbast)
    call mat_init(tmp,nbast,nbast)
    call mat_zero(tmp)
    call mat_init(tmp2,nbast,nbast)
    call mat_zero(tmp2)
    
    loop_m: do m=1, dom%nelms
       indx_m = dom%indcs(m)
       
       call mat_zero(F_0M)
       call lts_copy(fockmat,indx_m,lstat_0M,F_0M)

       call mat_zero(H_0M)
       call lts_copy(oneptoper,indx_m,lstat_0M,H_0M)

       call mat_zero(D_M0)
       call lts_copy(dens,-indx_m,lstat_M0,D_M0)

       if (.not.(lstat_0M .and. lstat_M0)) cycle

       call mat_add(1.0_realk,F_0M,1.0_realk,H_0M,tmp)
       call mat_mul(tmp,D_M0,'N','N',0.5_realk,1.0_realk,tmp2)
       
    enddo loop_m
    
    EHF = mat_tr(tmp2) + enn

    write(lupri,*) ''
    write(lupri,*) 'Electronic Contribution', mat_tr(tmp2)
    write(lupri,*) 'Nuclear contribution   ', enn
    write(lupri,*) 'HF energy              ', EHF
       
    !Free the lattice matrices
    call mat_free(F_0M)
    call mat_free(H_0M)
    call mat_free(D_M0)
    call mat_free(tmp)
    call mat_free(tmp2)
        
    !Free the domain
    call ltdom_free(dom)
    
  end function wannier_HF_energy
  
end module wannier_HF
