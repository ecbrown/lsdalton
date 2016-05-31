!> @file
!> RI-CCS and RI-CC2 debug/noddy routines
!> \author Pablo Baudin

module ricc2_noddy_module

   ! Types
   use precision
   use typedeftype
   use dec_typedef_module
   use tensor_type_def_module
   use lsparameters

   ! routines
   use ri_util_module
   use memory_handling
   use tensor_interface_module
   use reorder_frontend_module
   use lstiming
   use files
   use IntegralInterfaceMOD
   use background_buffer_module

   ! local to deccc directory
   use dec_fragment_utils
   use cc_tools_module
   use dec_tools_module
   use crop_tools_module

   ! temporary modules
   use matrix_module, only: matrix
   use matrix_operations
   use ccintegrals
   use array2_simple_operations
   use array4_simple_operations

   private 

   public :: workhorse_ricc2_xi_density_matrix_dbg
   public :: workhorse_ricc2_xi_matrix_dbg
   public :: ricc2_dbg_check_integrals
   public :: ricc2_dbg_check_integrals_left
   public :: get_GH_contribution_left_dbg
   public :: get_RHS_ricc2_multipliers_dbg

contains


subroutine get_RHS_ricc2_multipliers_dbg(nb,no,nv,eocc,evir,Co,Cv,xv,yo,RHS,lsit)

   integer, intent(in) :: nb, no, nv
   real(realk), intent(in) :: eocc(no), evir(nv)
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)
   real(realk), intent(in) :: Yo(nb,no), Xv(nb,nv)
   real(realk), intent(inout) :: RHS(nv,no)
   type(lsitem), intent(inout) :: lsit 

   type(array2) :: aCo, aCv, aXv, aYo
   type(array4) :: gao, govov, gvovv, gvooo
   real(realk), pointer :: eta(:,:,:,:)
   real(realk) :: fac
   integer :: i,a,j,b,c,k,l,d

   call get_full_eri(lsit,nb,gao)


   aCo = array2_init([nb,no],Co)
   aYo = array2_init([nb,no],yo)
   aCv = array2_init([nb,nv],Cv)
   aXv = array2_init([nb,nv],xv)

   ! get (ov|ov) integrals (non T1-transformed)
   govov = array4_init([no,nv,no,nv])
   govov = get_gmo_simple(gao,aco,acv,aco,acv)
   !govov = get_gmo_simple(gao,ayo,axv,ayo,axv) ! wrong

   ! get (vo|vv) integrals
   gvovv = array4_init([nv,no,nv,nv])
   gvovv = get_gmo_simple(gao,axv,ayo,axv,acv)
   !gvovv = get_gmo_simple(gao,acv,aco,acv,axv) ! wrong

   ! get (vo|oo) integrals
   gvooo = array4_init([nv,no,no,no])
   gvooo = get_gmo_simple(gao,axv,ayo,aco,ayo)
   !gvooo = get_gmo_simple(gao,acv,aco,ayo,aco) ! wrong

   ! get eta matrix
   call mem_alloc(eta,nv,no,nv,no)
   eta = 0.0e0_realk
   do i=1,no
      do a=1,nv
         do j=1,no
            do b=1,nv
               div = eocc(i) - evir(a) + eocc(j) - evir(b)
               eta(a,i,b,j) = eta(a,i,b,j) + ( 4.0_realk*govov%val(i,a,j,b) &
                  & - 2.0_realk*govov%val(i,b,j,a) )/div
            end do
         end do
      end do
   end do

   ! contract eta with integrals
   fac = 1.0_realk
   do i=1,no
      do a=1,nv
         do c=1,nv
            do d=1,nv
               do k=1,no
                  RHS(a,i) = RHS(a,i) - fac*eta(c,k,d,i)*gvovv%val(c,k,d,a) 
               end do
            end do
         end do
      end do
   end do

   do i=1,no
      do a=1,nv
         do c=1,nv
            do l=1,no
               do k=1,no
                  RHS(a,i) = RHS(a,i) + fac*eta(c,k,a,l)*gvooo%val(c,k,i,l) 
               end do
            end do
         end do
      end do
   end do

   call mem_dealloc(eta)
   call array2_free(aco)
   call array2_free(acv)
   call array2_free(axv)
   call array2_free(ayo)
   call array4_free(govov)
   call array4_free(gvovv)
   call array4_free(gvooo)
   call array4_free(gao)

end subroutine get_RHS_ricc2_multipliers_dbg

subroutine workhorse_ricc2_xi_density_matrix_dbg(no,nv,nm,dens,b1,t2,b2)
   implicit none
   integer, intent(in) :: no, nv, nm
   real(realk), intent(inout) :: dens(nm,nm)
   real(realk), intent(in) :: b1(no,nv)
   real(realk), intent(in) :: t2(nv*no*nv*no), b2(nv*no*nv*no)

   integer :: k,c,b,a,i,j,ii,jj

   ! oo part
   do k=1,no
      do b=1,nv
         do i=1,no
            do j=1,no
               do a=1,nv
                  ii = a + (j-1)*nv + (b-1)*nv*no + (k-1)*nv*no*nv
                  jj = a + (i-1)*nv + (b-1)*nv*no + (k-1)*nv*no*nv
                  dens(i,j) = dens(i,j) - b2(ii)*t2(jj)
                  !dens(i,j) = dens(i,j) - 2.0e0_realk*b2(ii)*t2(jj)
               end do
            end do
         end do
      end do
   end do

   ! ov part
   do k=1,no
      do c=1,nv
         do i=1,no
            do a=1,nv
               ii = a + (i-1)*nv + (c-1)*nv*no + (k-1)*nv*no*nv
               jj = a + (k-1)*nv + (c-1)*nv*no + (i-1)*nv*no*nv
               !if ((i==k).and.(c==a)) then
               !   dens(i,no+a) = dens(i,no+a) + 2.0e0_realk*b1(k,c)*(2.0e0_realk*t2(ii) - t2(jj))
               !else
                  dens(i,no+a) = dens(i,no+a) + b1(k,c)*(2.0e0_realk*t2(ii) - t2(jj))
               !end if
            end do
         end do
      end do
   end do

   ! vo part
   do i=1,no
      do a=1,nv
         dens(no+a,i) = b1(i,a)
      end do
   end do

   ! vv part
   do j=1,no
      do c=1,nv
         do i=1,no
            do b=1,nv
               do a=1,nv
                  ii = a + (i-1)*nv + (c-1)*nv*no + (j-1)*nv*no*nv
                  jj = b + (i-1)*nv + (c-1)*nv*no + (j-1)*nv*no*nv
                  dens(no+a,no+b) = dens(no+a,no+b) + b2(ii)*t2(jj)
                  !dens(no+a,no+b) = dens(no+a,no+b) + 2.0e0_realk*b2(ii)*t2(jj)
               end do
            end do
         end do
      end do
   end do

end subroutine workhorse_ricc2_xi_density_matrix_dbg


subroutine workhorse_ricc2_xi_matrix_dbg(no,nv,nm,diplen_mo,b1,t2,b2)
   implicit none
   integer, intent(in) :: no, nv, nm
   real(realk), intent(inout) :: diplen_mo(nm,nm,3)
   type(tensor),intent(in) :: b1
   real(realk), intent(in) :: t2(nv*no*nv*no), b2(nv*no*nv*no)

   real(realk), pointer :: x1(:,:), x2(:,:,:,:)
   real(realk) :: mom, fac

   integer :: k,c,b,a,i,j,ii,jj,p
   real(realk), external :: ddot

   call mem_alloc(x1,nv,no)
   call mem_alloc(x2,nv,no,nv,no)
   do p=1,3

      x1 = 0.0_realk
      x2 = 0.0_realk
      ! x_ai = V_ai + sum_ck V_kc (2*t[ai,ck] - t[ak,ci])
      do i=1,no
         do a=1,nv
            x1(a,i) = x1(a,i) + diplen_mo(no+a,i,p)
         end do
      end do

      do i=1,no
         do a=1,nv
            do c=1,nv
               do k=1,no
                  ii = c + (k-1)*nv + (a-1)*nv*no + (i-1)*nv*no*nv
                  jj = c + (i-1)*nv + (a-1)*nv*no + (k-1)*nv*no*nv
                  x1(a,i) = x1(a,i) + diplen_mo(k,no+c,p)*(2.0e0_realk*t2(ii) - t2(jj))
               end do
            end do
         end do
      end do

      ! print singles part
      write(decinfo%output,*) " Singles xi matrix", p
      call ls_output(x1,1,nv,1,no,nv,no,1,DECinfo%output)

      ! contract with singles left vector
      mom = ddot(nv*no,b1%p%p,1,x1,1)
      write(DECinfo%output,*) " RIGHT MOMENT singles : ", p, ddot(nv*no,b1%p%p,1,x1,1)

      ! x_aibj = sum_c V_ac t[ac,ij] - sum_k V_ik t[ai,bk] 
      do i=1,no
         do j=1,no
            do a=1,nv
               do b=1,nv
                  do c=1,nv
                     fac = 0.5e0_realk
                     if ((a==b).and.(i==j)) fac=1.e0_realk

                     ii = c + (i-1)*nv + (a-1)*nv*no + (j-1)*nv*no*nv
                     x2(a,i,b,j) = x2(a,i,b,j) + fac*diplen_mo(no+b,no+c,p)*t2(ii)
                     ii = c + (j-1)*nv + (b-1)*nv*no + (i-1)*nv*no*nv
                     x2(a,i,b,j) = x2(a,i,b,j) + fac*diplen_mo(no+a,no+c,p)*t2(ii)
                  end do
               end do
            end do
         end do
      end do

      do i=1,no
         do j=1,no
            do a=1,nv
               do b=1,nv
                  do k=1,no
                     fac = 0.5e0_realk
                     if ((a==b).and.(i==j)) fac=1.0e0_realk

                     ii = b + (k-1)*nv + (a-1)*nv*no + (j-1)*nv*no*nv
                     x2(a,i,b,j) = x2(a,i,b,j) - fac*diplen_mo(k,j,p)*t2(ii)
                     ii = a + (k-1)*nv + (b-1)*nv*no + (i-1)*nv*no*nv
                     x2(a,i,b,j) = x2(a,i,b,j) - fac*diplen_mo(k,i,p)*t2(ii)
                  end do
               end do
            end do
         end do
      end do

      ! print doubles part
      write(decinfo%output,*) " Doubles xi matrix", p
      call ls_output(x2,1,nv*no,1,no*nv,nv*no,no*nv,1,DECinfo%output)

      ! contract with doubles left vector
      mom = mom + ddot(nv*no*nv*no,b2,1,x2,1)

      write(DECinfo%output,*) " RIGHT MOMENT doubles : ", p, ddot(nv*no*nv*no,b2,1,x2,1)
      write(DECinfo%output,*) " RIGHT MOMENT : ", p, mom

   end do
   call mem_dealloc(x1)
   call mem_dealloc(x2)

end subroutine workhorse_ricc2_xi_matrix_dbg


subroutine ricc2_dbg_check_integrals(nx,nb,no,nv,Boo,Bvo,Bov,Co,xv,yo,Cv,lsit)

   implicit none

   integer, intent(in) :: nx,nb,no,nv
   real(realk), intent(in) :: Boo(nx*no*no), Bvo(nx*nv*no), Bov(nx*no*nv)
   real(realk), intent(in) :: xv(nb,nv), yo(nb,no), Co(nb,no), Cv(nb,nv)
   type(lsitem), intent(inout) :: lsit

   type(array2) :: l1,l2,r1,r2
   type(array4) :: gao, gmo, gri
   real(realk) :: thres
   integer :: p,q,r,s, ipb
   logical :: pb, dbg

   dbg = .false.
   thres = 1.0E-5_realk

   call get_full_eri(lsit,nb,gao)


   ! check integral (o~o|o~o)
   ! ------------------------
   l1 = array2_init([nb,no],Co)
   l2 = array2_init([nb,no],yo)
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,no],yo)

   gri = array4_init([no,no,no,no])
   gmo = array4_init([no,no,no,no])
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   call dgemm('t','n',no*no,no*no,nx,1.0E0_realk,Boo,nx,Boo,nx,0.0E0_realk,gri%val,no*no)

   pb = .false.
   ipb = 0

   do s=1,no
      do r=1,no
         do q=1,no
            do p=1,no
               if (abs(gmo%val(p,q,r,s)-gri%val(p,q,r,s))> thres) then
                  pb = .true.
                  ipb = ipb + 1
               end if
            end do
         end do
      end do
   end do

   if (pb) then
      write(DECinfo%output,'(/,a)') "ricc2 dbg problem in integral check oooo"
      write(DECinfo%output,'(a,2i4)') "Number of wrong elmts", ipb,no*no*no*no
      write(DECinfo%output,'(a,E10.1)') "Threshold used", thres
      if (dbg) then
         write(DECinfo%output,'(/,a)') "print correct matrix"
         call ls_output(gmo%val, 1, no*no, 1, no*no, no*no, no*no, 1, DECinfo%output)
         write(DECinfo%output,'(/,a)') "print wrong (RI) matrix"
         call ls_output(gri%val, 1, no*no, 1, no*no, no*no, no*no, 1, DECinfo%output)
      end if
   else
      write(DECinfo%output,'(/,a)') "ricc2 dbg integrall oooo OK"
   end if

   call array4_free(gmo)
   call array4_free(gri)

   ! check integral (ov|ov)
   ! ------------------------
   l1 = array2_init([nb,no],Co)
   l2 = array2_init([nb,nv],Cv)
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,nv],Cv)

   gri = array4_init([no,nv,no,nv])
   gmo = array4_init([no,nv,no,nv])
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bov,nx,Bov,nx,0.0E0_realk,gri%val,no*nv)

   pb = .false.
   ipb = 0

   do s=1,nv
      do r=1,no
         do q=1,nv
            do p=1,no
               if (abs(gmo%val(p,q,r,s)-gri%val(p,q,r,s))> thres) then
                  pb = .true.
                  ipb = ipb + 1
               end if
            end do
         end do
      end do
   end do

   if (pb) then
      write(DECinfo%output,'(/,a)') "ricc2 dbg problem in integral check ovov"
      write(DECinfo%output,'(a,2i4)') "Number of wrong elmts", ipb,no*nv*no*nv
      write(DECinfo%output,'(a,E10.1)') "Threshold used", thres
      if (dbg) then
         write(DECinfo%output,'(/,a)') "print correct matrix"
         call ls_output(gmo%val, 1, no*nv, 1, no*nv, no*nv, no*nv, 1, DECinfo%output)
         write(DECinfo%output,'(/,a)') "print wrong (RI) matrix"
         call ls_output(gri%val, 1, no*nv, 1, no*nv, no*nv, no*nv, 1, DECinfo%output)
      end if
   else
      write(DECinfo%output,'(/,a)') "ricc2 dbg integrall ovov OK"
   end if

   call array4_free(gmo)
   call array4_free(gri)


   ! check integral (~v~o|~v~o)
   ! ------------------------
   l1 = array2_init([nb,nv],xv)
   l2 = array2_init([nb,no],yo)
   r1 = array2_init([nb,nv],xv)
   r2 = array2_init([nb,no],yo)

   gri = array4_init([nv,no,nv,no])
   gmo = array4_init([nv,no,nv,no])
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bvo,nx,Bvo,nx,0.0E0_realk,gri%val,no*nv)

   pb = .false.
   ipb = 0

   do s=1,no
      do r=1,nv
         do q=1,no
            do p=1,nv
               if (abs(gmo%val(p,q,r,s)-gri%val(p,q,r,s))> thres) then
                  pb = .true.
                  ipb = ipb + 1
               end if
            end do
         end do
      end do
   end do

   if (pb) then
      write(DECinfo%output,'(/,a)') "ricc2 dbg problem in integral check vovo"
      write(DECinfo%output,'(a,2i4)') "Number of wrong elmts", ipb,no*nv*no*nv
      write(DECinfo%output,'(a,E10.1)') "Threshold used", thres
      if (dbg) then
         write(DECinfo%output,'(/,a)') "print correct matrix"
         call ls_output(gmo%val, 1, no*nv, 1, no*nv, no*nv, no*nv, 1, DECinfo%output)
         write(DECinfo%output,'(/,a)') "print wrong (RI) matrix"
         call ls_output(gri%val, 1, no*nv, 1, no*nv, no*nv, no*nv, 1, DECinfo%output)
      end if
   else
      write(DECinfo%output,'(/,a)') "ricc2 dbg integrall vovo OK"
   end if

   call array4_free(gmo)
   call array4_free(gri)

   call array4_free(gao)

end subroutine ricc2_dbg_check_integrals

subroutine ricc2_dbg_check_integrals_left(nx,nb,no,nv,Bbar1,Bbar2,Bov,Co,Cv,xbo,ybv,lsit)

   implicit none

   integer, intent(in) :: nx,nb,no,nv
   real(realk), intent(in) :: Bbar1(nx*no*nv), Bbar2(nx*no*nv), Bov(nx*no*nv)
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)
   real(realk), intent(in) :: xbo(nb,no), ybv(nb,nv)
   type(lsitem), intent(inout) :: lsit

   type(array2) :: l1,l2,r1,r2
   type(array4) :: gao, gmo, gri
   real(realk) :: thres
   integer :: p,q,r,s, ipb
   logical :: pb, dbg

   dbg = .false.
   thres = 1.0E-5_realk

   call get_full_eri(lsit,nb,gao)


   ! check integral bar1
   ! ------------------------
   l1 = array2_init([nb,no],xbo)
   l2 = array2_init([nb,nv],Cv)
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,nv],Cv)

   gri = array4_init([no,nv,no,nv])
   gmo = array4_init([no,nv,no,nv])
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bbar1,nx,Bov,nx,0.0E0_realk,gri%val,no*nv)

   pb = .false.
   ipb = 0

   do s=1,nv
      do r=1,no
         do q=1,nv
            do p=1,no
               if (abs(gmo%val(p,q,r,s)-gri%val(p,q,r,s))> thres) then
                  pb = .true.
                  ipb = ipb + 1
               end if
            end do
         end do
      end do
   end do

   if (pb) then
      write(DECinfo%output,'(/,a)') "ricc2 dbg problem in integral check bar1"
      write(DECinfo%output,'(a,2i4)') "Number of wrong elmts", ipb,no*nv*no*nv
      write(DECinfo%output,'(a,E10.1)') "Threshold used", thres
      if (dbg) then
         write(DECinfo%output,'(/,a)') "print correct matrix"
         call ls_output(gmo%val, 1, no*no, 1, no*no, no*no, no*no, 1, DECinfo%output)
         write(DECinfo%output,'(/,a)') "print wrong (RI) matrix"
         call ls_output(gri%val, 1, no*no, 1, no*no, no*no, no*no, 1, DECinfo%output)
      end if
   else
      write(DECinfo%output,'(/,a)') "ricc2 dbg integrall bar1 OK"
   end if

   call array4_free(gmo)
   call array4_free(gri)

   ! check integral bar2
   ! ------------------------
   l1 = array2_init([nb,no],Co)
   l2 = array2_init([nb,nv],ybv)
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,nv],Cv)

   gri = array4_init([no,nv,no,nv])
   gmo = array4_init([no,nv,no,nv])
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bbar2,nx,Bov,nx,0.0E0_realk,gri%val,no*nv)

   pb = .false.
   ipb = 0

   do s=1,nv
      do r=1,no
         do q=1,nv
            do p=1,no
               if (abs(gmo%val(p,q,r,s)-gri%val(p,q,r,s))> thres) then
                  pb = .true.
                  ipb = ipb + 1
               end if
            end do
         end do
      end do
   end do

   if (pb) then
      write(DECinfo%output,'(/,a)') "ricc2 dbg problem in integral check bar2"
      write(DECinfo%output,'(a,2i4)') "Number of wrong elmts", ipb,no*nv*no*nv
      write(DECinfo%output,'(a,E10.1)') "Threshold used", thres
      if (dbg) then
         write(DECinfo%output,'(/,a)') "print correct matrix"
         call ls_output(gmo%val, 1, no*no, 1, no*no, no*no, no*no, 1, DECinfo%output)
         write(DECinfo%output,'(/,a)') "print wrong (RI) matrix"
         call ls_output(gri%val, 1, no*no, 1, no*no, no*no, no*no, 1, DECinfo%output)
      end if
   else
      write(DECinfo%output,'(/,a)') "ricc2 dbg integrall bar2 OK"
   end if

   call array4_free(gmo)
   call array4_free(gri)

   ! check integral complete
   ! ------------------------
   gri = array4_init([no,nv,no,nv])
   gmo = array4_init([no,nv,no,nv])

   l1 = array2_init([nb,no],xbo)
   l2 = array2_init([nb,nv],Cv)
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,nv],Cv)
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   l1 = array2_init([nb,no],Co)
   l2 = array2_init([nb,nv],ybv)
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,nv],Cv)
   gmo = gmo + get_gmo_simple(gao,l1,l2,r1,r2)

   l1 = array2_init([nb,no],Co)
   l2 = array2_init([nb,nv],Cv)
   r1 = array2_init([nb,no],xbo)
   r2 = array2_init([nb,nv],Cv)
   gmo = gmo + get_gmo_simple(gao,l1,l2,r1,r2)

   l1 = array2_init([nb,no],Co)
   l2 = array2_init([nb,nv],Cv)
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,nv],ybv)
   gmo = gmo + get_gmo_simple(gao,l1,l2,r1,r2)


   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bbar1,nx,Bov,nx,0.0E0_realk,gri%val,no*nv)
   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bbar2,nx,Bov,nx,1.0E0_realk,gri%val,no*nv)
   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bov,nx,Bbar1,nx,1.0E0_realk,gri%val,no*nv)
   call dgemm('t','n',no*nv,no*nv,nx,1.0E0_realk,Bov,nx,Bbar2,nx,1.0E0_realk,gri%val,no*nv)

   pb = .false.
   ipb = 0

   do s=1,nv
      do r=1,no
         do q=1,nv
            do p=1,no
               if (abs(gmo%val(p,q,r,s)-gri%val(p,q,r,s))> thres) then
                  pb = .true.
                  ipb = ipb + 1
               end if
            end do
         end do
      end do
   end do

   if (pb) then
      write(DECinfo%output,'(/,a)') "ricc2 dbg problem in integral check bar complete"
      write(DECinfo%output,'(a,2i4)') "Number of wrong elmts", ipb,no*nv*no*nv
      write(DECinfo%output,'(a,E10.1)') "Threshold used", thres
      !if (dbg) then
         write(DECinfo%output,'(/,a)') "print correct matrix"
         call ls_output(gmo%val, 1, no*nv, 1, no*nv, no*nv, no*nv, 1, DECinfo%output)
         write(DECinfo%output,'(/,a)') "print wrong (RI) matrix"
         call ls_output(gri%val, 1, no*nv, 1, no*nv, no*nv, no*nv, 1, DECinfo%output)
      !end if
   else
      write(DECinfo%output,'(/,a)') "ricc2 dbg integrall bar complete OK"
   end if

   call array4_free(gmo)
   call array4_free(gri)

end subroutine ricc2_dbg_check_integrals_left


subroutine get_GH_contribution_left_dbg(nb,no,nv,Co,Cv,yo,xv,lsit,w1,b2,sigma)
   implicit none

   integer, intent(in) :: nb,no,nv
   real(realk), intent(inout) :: w1(:), b2(nv*no*nv*no), sigma(nv,no)
   real(realk), intent(in) :: Co(nb,no), Cv(nb,nv)
   real(realk), intent(in) :: yo(nb,no), xv(nb,nv)
   type(lsitem), intent(inout) :: lsit

   type(array2) :: l1,l2,r1,r2
   type(array4) :: gao, gmo, gri
   real(realk) :: thres
   real(realk), pointer :: sig(:,:)
   integer :: c,i,d,l,a,k, ii
   logical :: pb, dbg

   dbg = .false.
   thres = 1.0E-5_realk

   call get_full_eri(lsit,nb,gao)
   call mem_alloc(sig,nv,no)
   sig = 0.0e0_realk


   ! check integral for G contrib g_ldca [ov | ~vv]
   ! ----------------------------------------------
   l1 = array2_init([nb,no],yo) ! Co
   l2 = array2_init([nb,nv],xv) ! Cv
   r1 = array2_init([nb,nv],xv) ! xv
   r2 = array2_init([nb,nv],Cv)

   gmo = array4_init([no,nv,nv,nv])
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   ! contract integral with b2 and get G term
   do c=1,nv
      do i=1,no
         do d=1,nv
            do l=1,no
               do a=1,nv
                  ! index for b2
                  ii = c + (i-1)*nv + (d-1)*nv*no + (l-1)*nv*no*nv
                  sig(a,i) = sig(a,i) + b2(ii)*gmo%val(l,d,c,a)
               end do
            end do
         end do
      end do
   end do
   call array4_free(gmo)
   write(DEcinfo%output,*) " sigma G term dbg"
   call ls_output(sig, 1, nv, 1, no,nv,no,1, DECinfo%output)
   sigma = sigma + sig
   sig = 0.0e0_realk

   ! check integral for H contrib g_ldik [ov | o~o]
   ! ----------------------------------------------
   l1 = array2_init([nb,no],yo) ! co
   l2 = array2_init([nb,nv],xv) ! cv
   r1 = array2_init([nb,no],Co)
   r2 = array2_init([nb,no],yo) ! yo

   gmo = array4_init([no,nv,no,no])
   gmo = get_gmo_simple(gao,l1,l2,r1,r2)

   ! contract integral with b2 and get G term
   do a=1,nv
      do k=1,no
         do d=1,nv
            do l=1,no
               do i=1,no
                  ! index for b2
                  ii = a + (k-1)*nv + (d-1)*nv*no + (l-1)*nv*no*nv
                  sig(a,i) = sig(a,i) - b2(ii)*gmo%val(l,d,i,k)
               end do
            end do
         end do
      end do
   end do
   write(DEcinfo%output,*) " sigma H term dbg"
   call ls_output(sig, 1, nv, 1, no,nv,no,1, DECinfo%output)
   sigma = sigma + sig

   call array4_free(gmo)
   call mem_dealloc(sig)
   call array4_free(gao)

end subroutine get_GH_contribution_left_dbg


end module ricc2_noddy_module


