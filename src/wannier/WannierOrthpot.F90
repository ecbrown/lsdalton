!> @file Module for computing the Wannier orthogonalising potential
module wannier_orthpot

  use precision
  use wannier_types, only: &
       bravais_lattice
  use wlattice_domains, only: ltdom_init, &
       ltdom_free, &
       lattice_domains_type, &
       ltdom_getdomain, &
       ltdom_getlayer
  use lattice_storage!, only: lmatrixp, lts_init, lts_free, lts_get
  use matrix_module, only: &
       matrix
  use wannier_utils, only: &
       wu_indxtocoor
  use wannier_test_module
  use matrix_operations, only: &
       mat_daxpy, &
       mat_free, &
       mat_init, &
       mat_mul, &
       mat_zero, &
       mat_trans

  implicit none

contains

  
  subroutine my_w_calc_orthpot_alternative(mos, blat, orthpot, smat, thr)

    use matrix_operations, only: &
         mat_assign, mat_print
    
    type(lmatrixp), intent(in) :: mos, smat
    type(bravais_lattice), intent(in) :: blat
    type(llmatrixp), intent(inout) :: orthpot
    real(realk), intent(in) :: thr

    type(lattice_domains_type) :: dom_d0, dom_l, dom_s
    integer :: cutoff,scutoff
    integer :: l1, l2, indx_l1, indx_l2, layer, l, indx_l
    integer :: m, n, indx_m, indx_n, ml1, indx_ml1, nl2, indx_nl2
    type(matrix) :: S_ML1, C_ML, C_NL, S_L2N, tmp_M, tmp_N, P_L1L2
    logical :: lstat, lstat_ML1, lstat_L2N, lstat_ML, lstat_NL
    type(matrix), pointer :: ptr

    cutoff=maxval(mos%cutoffs)
    scutoff=maxval(smat%cutoffs)
    
    call lts_zero(orthpot)
    
    ! domain definition for M, N, L1 and L2
    call ltdom_init(dom_d0, blat%dims, cutoff)
    call ltdom_getdomain(dom_d0, mos%cutoffs, incl_redundant=.true.)
    call ltdom_init(dom_s, blat%dims, scutoff)
    call ltdom_getdomain(dom_s, smat%cutoffs, incl_redundant=.true.)

    call ltdom_init(dom_l, blat%dims, scutoff+2*cutoff)
    
    loopl1: do l1=1, dom_d0%nelms
       indx_l1 = dom_d0%indcs(l1)
       loopl2: do l2=1, dom_d0%nelms
          indx_l2 = dom_d0%indcs(l2)

          !write (*,*) ''
          !write (*,*) 'Block of the orthogonalising potential for cells'
          !write (*,*) '--- Cell L1 coor: ', wu_indxtocoor(indx_l1), ' ---'
          !write (*,*) '--- Cell L2 coor: ', wu_indxtocoor(indx_l2), ' ---'

          !Compute matrix element P_(L1L2)
          call mat_init(P_L1L2, orthpot%nrow, orthpot%ncol)
          call mat_zero(P_L1L2)

          !Loop over M such that |M-L1|<= d_S
          loopml1: do ml1 = 1, dom_s%nelms
             indx_ml1 = dom_s%indcs(ml1)
             indx_m = indx_ml1 + indx_l1
             !Loop over N such that |N-L2| <= d_S
             loopnl2: do nl2 = 1, dom_s%nelms
                indx_nl2 = dom_s%indcs(nl2)
                indx_n = indx_nl2 + indx_l2
                
                !Loop over all layers except the refcell (layer=0) for L
                looplayer: do layer=1, scutoff+2*cutoff
                   call ltdom_getlayer(dom_l,layer, incl_redundant=.true.)
                   loopl: do l=1, dom_l%nelms
                      indx_l = dom_l%indcs(l)
                
                      !Allocation
                      call mat_init(S_ML1, smat%nrow, smat%ncol)
                      call mat_init(S_L2N, smat%nrow, smat%ncol)
                      call mat_init(C_ML, mos%nrow, mos%ncol)
                      call mat_init(C_NL, mos%nrow, mos%ncol)
                      call mat_init(tmp_M, smat%nrow, mos%ncol)
                      call mat_init(tmp_N, mos%ncol, smat%ncol)
                      
                      !Initialisation
                      call mat_zero(S_ML1)
                      call mat_zero(S_L2N)
                      call mat_zero(C_ML)
                      call mat_zero(C_NL)
                      call mat_zero(tmp_M)
                      call mat_zero(tmp_N)
                      
                      !Get the relevant subblocks of S and C
                      call lts_copy(Smat,(indx_m-indx_l1),lstat_ML1,S_ML1)
                      call lts_copy(Smat,(indx_l2-indx_n),lstat_L2N,S_L2N)
                      call lts_copy(mos,(indx_m-indx_l),lstat_ML,C_ML)
                      call lts_copy(mos,(indx_n-indx_l),lstat_NL,C_NL)

                      if (.not. (lstat_ML1 .and. lstat_L2N .and. lstat_ML .and. lstat_NL)) cycle

                      !Compute S_(0,M-L1).C_(M-L,0)
                      call mat_mul(S_ML1,C_ML,'N','N',1.0_realk,0.0_realk,tmp_M)
                      
                      !Compute transpose(C_(N-L,0).S_(0,L2-N)
                      call mat_mul(C_NL,S_L2N,'T','N',1.0_realk,0.0_realk,tmp_N)
                      
                      !add to P_L1L2
                      call mat_mul(tmp_M,tmp_N,'N','N',1.0_realk,1.0_realk,P_L1L2)

                      !Deallocation
                      call mat_free(S_ML1)
                      call mat_free(S_L2N)
                      call mat_free(C_ML)
                      call mat_free(C_NL)
                      call mat_free(tmp_M)
                      call mat_free(tmp_N)
                   enddo loopl
                enddo looplayer
                
             enddo loopnl2
          enddo loopml1
          !call mat_print(P_L1L2,1,orthpot%nrow,1,orthpot%ncol,6)

          !Fill orthogonalising potential
          ptr => lts_get(orthpot,indx_l1,indx_l2)
          if (.not. associated(ptr)) then
             call lts_mat_init(orthpot,indx_l1,indx_l2)
             ptr => lts_get(orthpot,indx_l1,indx_l2)
          endif
          call mat_assign(ptr, P_L1L2)
          
          call mat_free(P_L1L2)
       enddo loopl2
    enddo loopl1

    call ltdom_free(dom_d0)
    call ltdom_free(dom_l)
  end subroutine my_w_calc_orthpot_alternative



  !> @brief
  !> @param
  !> @param
  !> @author
  !> @date
  subroutine w_calc_orthpot_alternative(mos, blat, orthpot, smat, thr)
    type(lmatrixp), intent(in) :: mos, smat
    type(bravais_lattice), intent(in) :: blat
    type(llmatrixp), intent(inout) :: orthpot
    real(realk), intent(in) :: thr

    type(lattice_domains_type) :: dom_m, dom_b, dom_n, dom_ld, dom_l1, dom_l2
    integer :: i, j, k, l1, l2, indx_n, indx_m, indx_b, indx_l1, indx_l2
    type(matrix), pointer :: mos_bmn_ptr, mos_bmm_ptr, orthpot_pt, smat_pt1, smat_pt2
    type(matrix) :: dnm_mattmp, mattmp
    character(len = 1) :: c1, c2

    call mat_init(dnm_mattmp, mos%nrow, mos%ncol)
    call mat_init(mattmp, mos%nrow, mos%ncol)
    call ltdom_init(dom_m, blat%dims, maxval(mos%cutoffs))
    call ltdom_init(dom_n, blat%dims, maxval(smat%cutoffs))  ! t
    call ltdom_init(dom_b, blat%dims, maxval(mos%cutoffs))
    call ltdom_init(dom_ld, blat%dims, 2*maxval(mos%cutoffs))
    call ltdom_init(dom_l1, blat%dims, 2*maxval(mos%cutoffs))
    call ltdom_init(dom_l2, blat%dims, 2*maxval(mos%cutoffs))

    call lts_zero(orthpot)

    ! we want to calculate all [P_0]_{l1, l2} = S_{0,N-l1} d_{NM} S^\dagger_{0,M-l2}

    ! todo double check with equations
    call ltdom_getdomain(dom_ld, 2*mos%cutoffs, incl_redundant=.true.)  ! todo !! fixme 2xmos%cutoffs ??

    call ltdom_getdomain(dom_l1, &
         & 2*mos%cutoffs, incl_redundant=.true.)
    do l1 = 1, dom_l1%nelms; indx_l1 = dom_l1%indcs(l1)

       ! loop over all cells indx_n in the layer (N=indx_n)
       call ltdom_getdomain(dom_n, smat%cutoffs, wu_indxtocoor(l1), incl_redundant=.true.)
       do k = 1, dom_n%nelms; indx_n = dom_n%indcs(k)

          ! Domain : b = L_D + N \cap L_D + M
          call ltdom_getdomain( dom_b, &
               & mos%cutoffs, wu_indxtocoor(indx_n), incl_redundant=.true.)
          do j = 1, dom_b%nelms; indx_b = dom_b%indcs(j)
             if (indx_b == 0) cycle

             call ltdom_getdomain(dom_m, &  ! TODO
                  & mos%cutoffs, wu_indxtocoor(-indx_b), incl_redundant=.true.)
             do i = 1, dom_m%nelms; indx_m = dom_m%indcs(i)

                call ltdom_getdomain(dom_l2, &
                     & 2*mos%cutoffs, incl_redundant=.true.)
                do l2 = 1, dom_ld%nelms; indx_l2 = dom_ld%indcs(l2)

                   if (.not. all( &
                        & abs(wu_indxtocoor(indx_m - indx_l2)) < abs(2*mos%cutoffs)) &
                        & ) cycle

                   mos_bmn_ptr => lts_get(mos, abs(indx_b - indx_n))
                   mos_bmm_ptr => lts_get(mos, abs(indx_b - indx_m))

                   if (associated(mos_bmm_ptr) .and. associated(mos_bmn_ptr)) then
                      if (indx_b - indx_n >= 0) then
                         c1 = 'N'
                      else
                         c1 = 'T'
                      endif
                      if (indx_b - indx_m >= 0) then
                         c2 = 'T'
                      else
                         c2 = 'N'
                      endif
                      call mat_mul( &
                           & mos_bmn_ptr, mos_bmm_ptr, c1, c2, &
                           & 1.0_realk, 0.0_realk, dnm_mattmp)
                   else 
                      cycle ! ??
                   endif


                   smat_pt1 => lts_get(smat, abs(indx_n - indx_l1))
                   smat_pt2 =>  lts_get(smat, abs(indx_m - indx_l2))
                   if (associated(smat_pt1) .and. associated(smat_pt2)) then

                      if (indx_n - indx_l1 >= 0) then
                         c1 = 'N'
                      else
                         c1 = 'T'
                      endif
                      if (indx_m - indx_l2 >= 0) then
                         c2 = 'T'
                      else
                         c2 = 'N'
                      endif

                      orthpot_pt => lts_get(orthpot, indx_l1, indx_l2)
                      if (.not. associated(orthpot_pt)) then
                         call lts_mat_init(orthpot, indx_l1, indx_l2)
                         orthpot_pt => lts_get(orthpot, indx_l1, indx_l2)
                         call mat_zero(orthpot_pt)
                      endif

                      call mat_mul(&
                           & smat_pt1, dnm_mattmp, c1, 'N', 1.0_realk, 0.0_realk, mattmp)
                      call mat_mul(&
                           & mattmp, smat_pt2, 'N', c2, 1.0_realk, 1.0_realk, orthpot_pt)
                   endif

                enddo
             enddo
          enddo
       enddo
    enddo

    call ltdom_free(dom_ld)
    call ltdom_free(dom_l1)
    call ltdom_free(dom_l2)
    call ltdom_free(dom_m)
    call ltdom_free(dom_n)
    call ltdom_free(dom_b)
    call mat_free(dnm_mattmp)
    call mat_free(mattmp)
  end subroutine w_calc_orthpot_alternative


  !> @brief
  !> @param
  !> @param
  !> @author
  !> @date
  !> Compute the matrix elements of the orthogonalising potential as 
  !> P_0 = 1 - sum_p |W_{0 p} > < W_{0 p}|
  !> [P_0]_{l1 mu, l2 nu} = S_{0 mu, (l2-l1) nu} 
  !>   - sum_{M N kappa lambda} C_{0 kappa, -N p} S_{0 mu, (N-l1) kappa} 
  !>                            S_{0 lambda, (l2-M) nu} C_{0 p,M lambda}
  subroutine w_calc_orthpot(mos, blat, orthpot, smat, thr)

    use matrix_operations, only: mat_print  ! delete

    implicit none

    type(lmatrixp), intent(inout) :: mos, smat
    type(bravais_lattice), intent(in) :: blat
    type(llmatrixp), intent(inout) :: orthpot
    real(realk) :: thr

    type(lattice_domains_type) :: dom_m, dom_b, dom_n, dom_d0
    integer :: i, k, l1, l2, indx_n, indx_m, indx_b, indx_l1, indx_l2
    type(matrix), pointer :: matpt_m, matpt_n, orthpot_pt, smat_pt1, smat_pt2
    type(matrix) :: dnm_mattmp, mattmp, smattmp
    character(len = 1) :: c1, c2

    call mat_init(dnm_mattmp, mos%nrow, mos%ncol)
    call mat_init(mattmp, mos%nrow, mos%ncol)
    call mat_init(smattmp, smat%nrow, smat%ncol)

    call ltdom_init(dom_m, blat%dims, maxval(mos%cutoffs))
    call ltdom_init(dom_n, blat%dims, maxval(mos%cutoffs))
    call ltdom_init(dom_d0, blat%dims, maxval(mos%cutoffs))

    call ltdom_getdomain(dom_d0, mos%cutoffs, incl_redundant=.true.)

    call lts_zero(orthpot)

    ! Domain  L_AO
    call ltdom_getdomain(dom_n, mos%cutoffs, incl_redundant=.true.)
    do k = 1, dom_n%nelms; indx_n = dom_n%indcs(k)

       ! Domain : L_AO
       call ltdom_getdomain(dom_m,mos%cutoffs, incl_redundant=.true.)

       do i = 1, dom_m%nelms; indx_m = dom_m%indcs(i)

          matpt_n => lts_get(mos, indx_n)
          if (.not. associated(matpt_n)) cycle
          matpt_m => lts_get(mos, indx_m)

          if (.not. associated(matpt_m)) cycle

          call mat_mul( &
               & matpt_n, matpt_m, 'N', 'T', 1.0_realk, 0.0_realk, dnm_mattmp)

          ! Add contributions to the orthogonalizing potential P_0
          ! both loops loop over all cells in the expansion area of the MOs
          do l1 = 1, dom_d0%nelms; indx_l1 = dom_d0%indcs(l1)
             do l2 = 1, dom_d0%nelms; indx_l2 = dom_d0%indcs(l2)
                ! calculate [P_0]_{l1,l2} += S_{0,N-l1} [C_{M,0}C_{N,0}^\dagger] S_{0,l2-M}
                smat_pt1 => lts_get(smat, abs(indx_n - indx_l1))
                smat_pt2 => lts_get(smat, abs(indx_m - indx_l2))
                if (associated(smat_pt1) .and. associated(smat_pt2)) then

                   if (indx_n - indx_l1 >= 0) then  ! todo or the negative
                      c1 = 'N'
                   else
                      c1 = 'T'
                   endif
                   if (indx_l2 - indx_m >= 0) then  ! todo or the negative
                      c2 = 'N'
                   else
                      c2 = 'T'
                   endif

                   orthpot_pt => lts_get(orthpot, indx_l1, indx_l2)
                   if (.not. associated(orthpot_pt)) then
                      call lts_mat_init(orthpot, indx_l1, indx_l2)
                      orthpot_pt => lts_get(orthpot, indx_l1, indx_l2)
                      call mat_zero(orthpot_pt)
                   endif

                   call mat_mul(&
                        & smat_pt1, dnm_mattmp, c1, 'N', 1.0_realk, 0.0_realk, mattmp)

                   call mat_mul(&
                        & mattmp, smat_pt2, 'N', c2, -1.0_realk, 1.0_realk, orthpot_pt)

                endif
             enddo
          enddo
       enddo  ! indx_m
    enddo  ! indx_n

    ! add S_{0,l2-l1} to all cells in [P_0]

    do l1 = 1, dom_d0%nelms; indx_l1 = dom_d0%indcs(l1)
       do l2 = 1, dom_d0%nelms; indx_l2 = dom_d0%indcs(l2)	

          smat_pt1 => lts_get(smat, abs(indx_l2 - indx_l1))
          if (.not. associated(smat_pt1)) cycle

          orthpot_pt => lts_get(orthpot, indx_l1, indx_l2)

          if (.not. associated(orthpot_pt)) then
             call lts_mat_init(orthpot, indx_l1, indx_l2)
             orthpot_pt => lts_get(orthpot, indx_l1, indx_l2)
             call mat_zero(orthpot_pt)
          endif

          if (indx_l2 - indx_l1 >= 0) then
             call mat_daxpy(1.0_realk, smat_pt1, orthpot_pt)
          else
             call mat_trans(smat_pt1, smattmp)
             call mat_daxpy(1.0_realk, smattmp, orthpot_pt)
          endif
       enddo
    enddo

    call ltdom_free(dom_d0)
    call ltdom_free(dom_m)
    call ltdom_free(dom_n)
    call mat_free(dnm_mattmp)
    call mat_free(mattmp)
    call mat_free(smattmp)
  end subroutine w_calc_orthpot


  !> @brief Naive implementation of the orthogonalising potential
  !> @author Elisa Rebolini
  !> @date Dec. 2015
  subroutine my_w_calc_orthpot(mos, blat,orthpot,smat,thr)

    use matrix_operations

    implicit none

    type(lmatrixp), intent(inout) :: mos, smat
    type(bravais_lattice), intent(in) :: blat
    type(llmatrixp), intent(inout) :: orthpot
    real(realk) :: thr

    type(lattice_domains_type) :: dom_d0
    integer :: l1, l2, indx_l1, indx_l2 
    integer :: m, n, indx_m, indx_n
    type(matrix) :: S_ML1, C_M, C_N, S_L2N, tmp_M, tmp_N, P_L1L2
    logical :: lstat, lstat_ML1, lstat_L2N, lstat_M, lstat_N
    type(matrix), pointer :: ptr


    ! domain definition for M, N, L1 and L2
    call ltdom_init(dom_d0, blat%dims, maxval(mos%cutoffs))
    call ltdom_getdomain(dom_d0, mos%cutoffs, incl_redundant=.true.)

    loopl1: do l1=1, dom_d0%nelms
       indx_l1 = dom_d0%indcs(l1)
       loopl2: do l2=1, dom_d0%nelms
          indx_l2 = dom_d0%indcs(l2)
          !write (*,*) ''
          !write (*,*) 'Block of the orthogonalising potential for cells'
          !write (*,*) '--- Cell L1 coor: ', wu_indxtocoor(indx_l1), ' ---'
          !write (*,*) '--- Cell L2 coor: ', wu_indxtocoor(indx_l2), ' ---'

          !Compute matrix element P_(L1L2)
          call mat_init(P_L1L2, orthpot%nrow, orthpot%ncol)
          call mat_zero(P_L1L2)

          call lts_copy(Smat,indx_l2-indx_l1,lstat,P_L1L2)

          !call mat_print(P_L1L2,1,orthpot%nrow,1,orthpot%ncol,6)

          loopm: do m=1, dom_d0%nelms
             indx_m = dom_d0%indcs(m)
             loopn: do n=1, dom_d0%nelms
                indx_n = dom_d0%indcs(n)

                !Allocation
                call mat_init(S_ML1, smat%nrow, smat%ncol)
                call mat_init(S_L2N, smat%nrow, smat%ncol)
                call mat_init(C_M, mos%nrow, mos%ncol)
                call mat_init(C_N, mos%nrow, mos%ncol)
                call mat_init(tmp_M, smat%nrow, mos%ncol)
                call mat_init(tmp_N, mos%ncol, smat%ncol)

                !Initialisation
                call mat_zero(S_ML1)
                call mat_zero(S_L2N)
                call mat_zero(C_M)
                call mat_zero(C_N)
                call mat_zero(tmp_M)
                call mat_zero(tmp_N)

                !Get the relevant subblocks of S and C
                call lts_copy(Smat,(indx_m-indx_l1),lstat_ML1,S_ML1)
                call lts_copy(Smat,(indx_l2-indx_n),lstat_L2N,S_L2N)
                call lts_copy(mos,indx_m,lstat_M,C_M)
                call lts_copy(mos,indx_n,lstat_N,C_N)

                !write (*,*) '--- Cell M coor: ', wu_indxtocoor(indx_M), ' ---'
                !write (*,*) '--- Cell N coor: ', wu_indxtocoor(indx_N), ' ---'

                !write (*,*) 'S M-L1', lstat_ML1
                !write (*,*) 'S L2-N', lstat_L2N
                !write (*,*) 'C M', lstat_M
                !write (*,*) 'C N', lstat_N

                if (.not. (lstat_ML1 .and. lstat_L2N .and. lstat_M .and. lstat_N)) cycle


                !Compute S_(0,M-L1).C_(M,0)
                call mat_mul(S_ML1,C_M,'N','N',1.0_realk,0.0_realk,tmp_M)

                !Compute transpose(C_(N,0).S_(0,L2-N)
                call mat_mul(C_N,S_L2N,'T','N',1.0_realk,0.0_realk,tmp_N)

                !add to P_L1L2
                call mat_mul(tmp_M,tmp_N,'N','N',-1.0_realk,1.0_realk,P_L1L2)

                !Deallocation
                call mat_free(S_ML1)
                call mat_free(S_L2N)
                call mat_free(C_M)
                call mat_free(C_N)
                call mat_free(tmp_M)
                call mat_free(tmp_N)
             enddo loopn
          enddo loopm

          !call mat_print(P_L1L2,1,orthpot%nrow,1,orthpot%ncol,6)

          !Fill orthogonalising potential
          ptr => lts_get(orthpot,indx_l1,indx_l2)
          if (.not. associated(ptr)) then
             call lts_mat_init(orthpot,indx_l1,indx_l2)
             ptr => lts_get(orthpot,indx_l1,indx_l2)
          endif
          call mat_assign(ptr, P_L1L2)

          call mat_free(P_L1L2)
       enddo loopl2
    enddo loopl1
    call ltdom_free(dom_d0)

  end subroutine my_w_calc_orthpot

  subroutine w_calc_orthpot_alternative_2(mos, blat, orthpot, smat, thr)

    use matrix_operations, only: mat_print  ! delete

    type(lmatrixp), intent(inout) :: mos, smat
    type(bravais_lattice), intent(in) :: blat
    type(llmatrixp), intent(inout) :: orthpot
    real(realk) :: thr

    type(lattice_domains_type) :: dom_m, dom_b, dom_n, dom_d0
    integer :: i, k, l1, l2, indx_n, indx_m, indx_b, indx_l1, indx_l2
    type(matrix), pointer :: matpt_m, matpt_n, orthpot_pt, smat_pt1, smat_pt2
    type(matrix) :: dnm_mattmp, mattmp, smattmp
    character(len = 1) :: c1, c2

    call mat_init(dnm_mattmp, mos%nrow, mos%ncol)
    call mat_init(mattmp, mos%nrow, mos%ncol)
    call mat_init(smattmp, smat%nrow, smat%ncol)

    call ltdom_init(dom_m, blat%dims, 2*maxval(mos%cutoffs))
    call ltdom_init(dom_n, blat%dims, 2*maxval(mos%cutoffs))
    call ltdom_init(dom_d0, blat%dims, maxval(mos%cutoffs))

    !TODO this domain needs to be checked !!!!
    call ltdom_getdomain(dom_d0, mos%cutoffs, incl_redundant=.true.)

    call lts_zero(orthpot)

    ! Domain  L_AO
    call ltdom_getdomain(dom_n, 2*mos%cutoffs, incl_redundant=.true.)
    do k = 1, dom_n%nelms; indx_n = dom_n%indcs(k)
       ! Domain : L_AO
       call ltdom_getdomain(dom_m, 2*mos%cutoffs, incl_redundant=.true.)  ! todo -indx_n or indx_n ?

       do i = 1, dom_m%nelms; indx_m = dom_m%indcs(i)

          call mat_zero(dnm_mattmp)

          !
          !
          do l1 = 1, dom_m%nelms; indx_l1 = dom_m%indcs(l1)
             if (indx_l1 == 0) cycle

             matpt_n => lts_get(mos, indx_n - indx_l1)
             if (.not. associated(matpt_n)) cycle
             matpt_m => lts_get(mos, indx_m - indx_l1)
             if (.not. associated(matpt_m)) cycle

             call mat_mul( &
                  & matpt_n, matpt_m, 'N', 'T', 1.0_realk, 1.0_realk, dnm_mattmp)
          enddo

          ! Add contributions to the orthogonalizing potential P_0
          ! both loops loop over all cells in the expansion area of the MOs
          do l1 = 1, dom_d0%nelms; indx_l1 = dom_d0%indcs(l1)
             do l2 = 1, dom_d0%nelms; indx_l2 = dom_d0%indcs(l2)

                smat_pt1 => lts_get(smat, abs(indx_n - indx_l1))
                smat_pt2 => lts_get(smat, abs(indx_m - indx_l2))
                if (associated(smat_pt1) .and. associated(smat_pt2)) then

                   if (indx_n - indx_l1 >= 0) then  ! todo or the negative
                      c1 = 'N'
                   else
                      c1 = 'T'
                   endif
                   if (indx_m - indx_l2 >= 0) then  ! todo or the negative
                      c2 = 'T'
                   else
                      c2 = 'N'
                   endif

                   orthpot_pt => lts_get(orthpot, indx_l1, indx_l2)
                   if (.not. associated(orthpot_pt)) then
                      call lts_mat_init(orthpot, indx_l1, indx_l2)
                      orthpot_pt => lts_get(orthpot, indx_l1, indx_l2)
                      call mat_zero(orthpot_pt)
                   endif

                   call mat_mul(&
                        & smat_pt1, dnm_mattmp, c1, 'N', 1.0_realk, 0.0_realk, mattmp)
                   call mat_mul(&
                        & mattmp, smat_pt2, 'N', c2, 1.0_realk, 1.0_realk, orthpot_pt)

                endif
             enddo
          enddo
       enddo  ! indx_m
    enddo  ! indx_n

    call ltdom_free(dom_d0)
    call ltdom_free(dom_m)
    call ltdom_free(dom_n)
    call mat_free(dnm_mattmp)
    call mat_free(mattmp)
    call mat_free(smattmp)
  end subroutine w_calc_orthpot_alternative_2

end module wannier_orthpot
