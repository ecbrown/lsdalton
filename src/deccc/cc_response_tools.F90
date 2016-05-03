module cc_response_tools_module

  use fundamental
  use precision
  use typedef
  use typedeftype
  use dec_typedef_module
  use IntegralInterfaceMOD
  use tensor_interface_module
  use screen_mod
  use IntegralInterfaceDEC
  use IchorErimoduleHost
  use BUILDAOBATCH
  use reorder_frontend_module
  use iso_c_binding,only: c_ptr
  use LSTIMING
  use matrix_module
  use lsparameters
  use memory_handling
  use files
  use background_buffer_module
  use ccsd_module, only: precondition_doubles

#ifdef VAR_MPI
  use infpar_module
  use lsmpi_type
  use lsmpi_OneSided
  use infpar_module
#endif

  ! DEC DEPENDENCIES (within deccc directory)   
  ! *****************************************
  use full_molecule
  use array2_simple_operations
  use array4_simple_operations
  use cc_tools_module
  use ccintegrals
  use dec_fragment_utils
  use dec_tools_module
  use crop_tools_module
  use ricc2_module
  use ccsd_left_trans

  public :: get_ccsd_multipliers_simple, cc_response_solver
  private

contains

   !> \author Patrick Ettenhuber
   !> \Date September 2013
   !> \brief This debug routine calculates the residual of the CCSD left
   !transformations rho1 and rho2, on input, the converged CCSD amplitudes t1f
   !and t2f must be given, furthermore a first guess for the multipliers m1 and
   !m2, the full ao integrals as array4 the t1 transformation matrices xo yo xv
   !and yv being the occupied and virtual particle and hole matrices, the number
   !of occupied orbitals no, the number of virtual orbitals nv and the number of
   !basis functions nb, MyLsItem is required to calculate the Fock matrix in
   !here
   subroutine get_ccsd_multipliers_simple(rho1,rho2,t1f,t2f,m1,m2,fo,xo,yo,xv,yv,no,nv,nb,MyLsItem,gao_ex)
     implicit none

     type(lsitem), intent(inout) :: MyLsItem
     integer, intent(in)       :: no,nv,nb
     real(realk),intent(inout) :: rho1(nv,no),rho2(nv,no,nv,no)
     real(realk),intent(inout) :: t1f(nv,no),t2f(nv,no,nv,no),m1(nv,no),m2(nv,no,nv,no),fo(nb,nb)
     real(realk),intent(in)    :: xo(nb,no),yo(nb,no),xv(nb,nv),yv(nb,nv)
     type(array4),intent(inout),optional:: gao_ex
     real(realk), pointer      :: w1(:), w2(:), w3(:), w4(:)
     real(realk), pointer      :: Lovov(:),Lvoov(:), Lovoo(:)
     real(realk), pointer      :: gvovv(:), gvooo(:), govvv(:), gooov(:), govov(:)
     real(realk), pointer      :: goovv(:)
     real(realk), pointer      :: oof(:),ovf(:),vof(:),vvf(:)
     character(tensor_MSG_LEN)    :: msg
     integer                   :: v4,o4,o3v,ov3,o2v2,ov,b2,v2,o2
     type(matrix)              :: iFock, Dens
     integer                   :: i,a,j,b,ctr
     real(realk)               :: norm,nrmt2,nrmm2
     type(array4)              :: gao

     if(present(gao_ex))then
        gao = gao_ex
     else
        call get_full_eri(mylsitem,nb,gao)
     endif

     b2   = nb*nb
     v2   = nv*nv
     o2   = no*no
     ov   = no*nv
     o2v2 = ov*ov
     ov3  = ov*v2
     o3v  = ov*o2
     o4   = o2*o2
     v4   = v2*v2

     if( DECinfo%PL>2 )then 

        write (msg,*)"t1 n**2 n"
        call print_norm(t1f,int(ov,kind=8),norm,.true.)
        print *,msg,norm,sqrt(norm)

        write (msg,*)"z1 n**2 n"
        call print_norm(m1,int(ov,kind=8),norm,.true.)
        print *,msg,norm,sqrt(norm)

        write (msg,*)"t2 n**2 n pn**2"
        call print_norm(t2f,int(o2v2,kind=8),norm,.true.)
        nrmt2 = 0.0E0_realk
        nrmm2 = 0.0E0_realk
        do j = 1, no
          do b = 1, nv
            do i = 1, no
              do a = 1,nv
                if(a+(i-1)*nv<=b+(j-1)*nv)then
                  nrmt2 = nrmt2 + t2f(a,i,b,j)**2
                  nrmm2 = nrmm2 + m2(a,i,b,j)**2
                endif
              enddo
            enddo
          enddo
        enddo
        print *,msg,norm,sqrt(norm),nrmt2
        
        write (msg,*)"z2 n**2 n pn**2 pn"
        call print_norm(m2,int(o2v2,kind=8),norm,.true.)
        print *,msg,norm,sqrt(norm),nrmm2,sqrt(nrmm2)
     endif

     call mem_alloc(w2,max(max(no,nv)*nb**3,max(max(max(max(o2v2,ov3),v4),o2*v2),o4)))

     call mem_alloc(oof,o2)
     call mem_alloc(ovf,ov)
     call mem_alloc(vof,ov)
     call mem_alloc(vvf,v2)

     call mem_alloc(govov,o2v2)
     call mem_alloc(goovv,o2v2)
     call mem_alloc(Lovov,o2v2)
     call mem_alloc(Lvoov,o2v2)


     call mem_alloc(gvovv,ov3)
     call mem_alloc(govvv,ov3)

     call mem_alloc(Lovoo,o3v)
     call mem_alloc(gvooo,o3v)
     call mem_alloc(gooov,o3v)


     !construct Ls from gs

     !govov
     call array4_read(gao)
     call successive_4ao_mo_trafo(nb,gao%val,xo,no,yv,nv,xo,no,yv,nv,w2)
     call dcopy(o2v2,gao%val,1,govov,1)

     call array_reorder_4d(2.0E0_realk,gao%val,no,nv,no,nv,[1,2,3,4],0.0E0_realk,Lovov)
     call array_reorder_4d(-1.0E0_realk,gao%val,no,nv,no,nv,[1,4,3,2],1.0E0_realk,Lovov)

     call array4_dealloc(gao)
     call array4_read(gao)

     !gvoov
     call successive_4ao_mo_trafo(nb,gao%val,xv,nv,yo,no,xo,no,yv,nv,w2)
     !Lvoov (a i j b) += gvoov (a i j b)
     call array_reorder_4d(2.0E0_realk,gao%val,nv,no,no,nv,[1,2,3,4],0.0E0_realk,Lvoov)

     call array4_dealloc(gao)
     call array4_read(gao)

     !gvvoo
     call successive_4ao_mo_trafo(nb,gao%val,xv,nv,yv,nv,xo,no,yo,no,w2)
     !write (msg,*)"gvvoo"
     !call print_norm(gao%val,int(no**2*nv**2,kind=8),msg)
     !Lvoov (a i j b) += gvvoo (a b i j)
     call array_reorder_4d(-1.0E0_realk,gao%val,nv,nv,no,no,[1,4,3,2],1.0E0_realk,Lvoov)

     call array_reorder_4d(1.0E0_realk,gao%val,nv,nv,no,no,[3,4,1,2],0.0E0_realk,goovv)

     call array4_dealloc(gao)
     call array4_read(gao)

     !gvvov
     call successive_4ao_mo_trafo(nb,gao%val,xv,nv,yv,nv,xo,no,yv,nv,w2)
     call array_reorder_4d(1.0E0_realk,gao%val,nv,nv,no,nv,[3,4,1,2],0.0E0_realk,govvv)

     call array4_dealloc(gao)
     call array4_read(gao)

     !gvovv
     call successive_4ao_mo_trafo(nb,gao%val,xv,nv,yo,no,xv,nv,yv,nv,w2)
     call dcopy(no*nv**3,gao%val,1,gvovv,1)

     call array4_dealloc(gao)
     call array4_read(gao)

     !gooov
     call successive_4ao_mo_trafo(nb,gao%val,xo,no,yo,no,xo,no,yv,nv,w2)

     call dcopy(nv*no**3,gao%val,1,gooov,1)


     call array_reorder_4d(2.0E0_realk,gao%val,no,no,no,nv,[3,4,1,2],0.0E0_realk,Lovoo)
     call array_reorder_4d(-1.0E0_realk,gao%val,no,no,no,nv,[1,4,3,2],1.0E0_realk,Lovoo)

     call array4_dealloc(gao)
     call array4_read(gao)

     !gvooo
     call successive_4ao_mo_trafo(nb,gao%val,xv,nv,yo,no,xo,no,yo,no,w2)
     call dcopy(nv*no**3,gao%val,1,gvooo,1)

     call array4_dealloc(gao)

     call mem_alloc(w1,max(max(max(max(o2v2,ov3),v4),o2*v2),o4))

     !Transform inactive Fock matrix into the different mo subspaces
     ! -> Foo

     call dgemm('t','n',no,nb,nb,1.0E0_realk,xo,nb,fo,nb,0.0E0_realk,w1,no)
     call dgemm('n','n',no,no,nb,1.0E0_realk,w1,no,yo,nb,0.0E0_realk,oof,no)
     ! -> Fov
     call dgemm('n','n',no,nv,nb,1.0E0_realk,w1,no,yv,nb,0.0E0_realk,ovf,no)
     ! -> Fvo
     call dgemm('t','n',nv,nb,nb,1.0E0_realk,xv,nb,fo,nb,0.0E0_realk,w1,nv)
     call dgemm('n','n',nv,no,nb,1.0E0_realk,w1,nv,yo,nb,0.0E0_realk,vof,nv)
     ! -> Fvv
     call dgemm('n','n',nv,nv,nb,1.0E0_realk,w1,nv,yv,nb,0.0E0_realk,vvf,nv)

     call mem_alloc(w3,max(max(max(max(o2v2,ov3),v4),o2*v2),o4))
     call mem_alloc(w4,max(max(ov3,o3v),o2v2))


     !The notation in this routine is according to Halkier et. al. J. chem. phys.,
     !Vol 107. No.3 15 july 1997, and the order of terms is according to the
     !DALTON program  for simple comparison of the terms

     !SINGLES EXPRESSIONS
     !*******************

     !rho f
     !-----
     rho1 = 0.0E0_realk

     ! part1
     !sort amps(dkfj) -> dkjf
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[1,2,4,3],0.0E0_realk,w2)
     ! w3 : \sum_{fj} t^{df}_{kj} (d k f j) Lovvv (j f e a)

     call array_reorder_4d(2.0E0_realk,govvv,no,nv,nv,nv,[1,2,3,4],0.0E0_realk,w1)
     call array_reorder_4d(-1.0E0_realk,govvv,no,nv,nv,nv,[1,4,3,2],1.0E0_realk,w1)
     call dgemm('n','n',ov,v2,ov,1.0E0_realk,w2,ov,w1,ov,0.0E0_realk,w3,ov)
     !write(msg,*)"rho f 1"
     !call print_norm(w3,int(ov3,kind=8),msg)
     ! part2

     ! sort t2f (e j f k) -[1,4,2,3]> t2f (e k j f)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[1,4,2,3],0.0E0_realk,w2)
     ! sort govvv(j a d f) -[1,4,2,3]> govvv (j f a d) 
     call array_reorder_4d(1.0E0_realk,govvv,no,nv,nv,nv,[1,4,2,3],0.0E0_realk,w1)
     ! w1 : \sum_{jf} t^{ef}_{jk}(e k j f) govvv_{jadf}(j f a d)
     call dgemm('n','n',ov,v2,ov,1.0E0_realk,w2,ov,w1,ov,0.0E0_realk,w4,ov)
     !write(msg,*)"rho f 2"
     !call print_norm(w4,int(ov3,kind=8),msg)
     ! sort result w4(e k a d) -[4,2,1,3]+> w3 (d k e a)
     call array_reorder_4d(-1.0E0_realk,w4,nv,no,nv,nv,[4,2,1,3],1.0E0_realk,w3)
     !write(msg,*)"rho f 2 - added"
     !call print_norm(w3,int(ov3,kind=8),msg)
     ! part3

     ! sort t2f (d j f k) -[1,4,2,3]> t2f (d k j f)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[1,4,2,3],0.0E0_realk,w2)
     ! \sum_{jf} t^{df}_{jk} (d k j f)(still in w2) govvv(j f e a)
     call dgemm('n','n',ov,v2,ov,-1.0E0_realk,w2,ov,govvv,ov,1.0E0_realk,w3,ov)
     !write(msg,*)"rho f 3"
     !call print_norm(w3,int(ov3,kind=8),msg)

     !\sum_{dke} \zeta^{d e}_{k i}(d k e , i)^T w3(d k e a)
     call dgemm('t','n',no,nv,v2*no,1.0E0_realk,m2,v2*no,w3,v2*no,0.0E0_realk,w2,no)
     !write(msg,*)"rho f1-3(LT21I)"
     !call print_norm(w2,int(ov,kind=8),msg)
     !rho1 += w2(i a)^T

     call mat_transpose(no,nv,1.0E0_realk,w2,1.0E0_realk,rho1)
     if( DECinfo%PL > 2) then
        write(msg,*)"rho1 after (LT21I)"
        call print_norm(rho1,int(ov,kind=8),msg)
     endif

     !rho c - 1
     !-----
     ! part1
     ! sort \zeta^{df}_{kl} (d k f l) -[3 1 2 4]> w1(f d k l)
     call array_reorder_4d(1.0E0_realk,m2,nv,no,nv,no,[3,1,2,4],0.0E0_realk,w1)
     ! sort t^{de}_{kl} (d k e l) -[1,2,4,3]> w2(d k l e)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[1,2,4,3],0.0E0_realk,w2)
     ! w3 : \sum_{dkl} w1 (f d k l) w2 (d k l e)
     call dgemm('n','n',nv,nv,no*no*nv,1.0E0_realk,w1,nv,w2,nv*no*no,0.0E0_realk,w3,nv)
     ! w1 : \sum_{fe} w3 (fe) L_{feia} (f e i a)
     call array_reorder_4d(2.0E0_realk,govvv,no,nv,nv,nv,[3,4,1,2],0.0E0_realk,w1)
     call array_reorder_4d(-1.0E0_realk,govvv,no,nv,nv,nv,[3,2,1,4],1.0E0_realk,w1)
     call dgemv('t',v2,ov,1.0E0_realk,w1,v2,w3,1,0.0E0_realk,w2,1)
     !write(msg,*)"rho c - 1(LT21A)"
     !call print_norm(w2,int(ov,kind=8),msg)
     !rho1 += w2(i a)^T
     call mat_transpose(no,nv,1.0E0_realk,w2,1.0E0_realk,rho1)

     if( DECinfo%PL > 2) then
        write(msg,*)"rho1 after (LT21A)"
        call print_norm(rho1,int(ov,kind=8),msg)
     endif

     !rho g 1-3
     !-----
     ! part1
     ! sort Lovoo (j f i l) -[2,1,3,4]> (f j i l)
     call array_reorder_4d(1.0E0_realk,Lovoo,no,nv,no,no,[2,1,3,4],0.0E0_realk,w2)
     ! -\sum_{jf} t^{df}_{kj} (d k f j) Lovoo (f j i l)
     call dgemm('n','n',ov,o2,ov,-1.0E0_realk,t2f,ov,w2,ov,0.0E0_realk,w3,ov)
     ! part2
     ! sort gooov (jkif) -[1,4,2,3]> (jfki)
     call array_reorder_4d(1.0E0_realk,gooov,no,no,no,nv,[1,4,2,3],0.0E0_realk,w2)
     ! sort t^{df}_{jl} (d j f l) -[1,4,2,3]> (dljf)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[1,4,2,3],0.0E0_realk,w1)
     ! \sum_{jf} t^{df}_{jl} gooov_{jkif}(jfki)
     call dgemm('n','n',ov,o2,ov,1.0E0_realk,w1,ov,w2,ov,0.0E0_realk,w4,ov)
     ! sort result w4(d l k i) -[1,3,4,2]+> w3 (d k i l)
     call array_reorder_4d(1.0E0_realk,w4,nv,no,no,no,[1,3,4,2],1.0E0_realk,w3)
     ! part3
     ! govoo from gooov through 3,4,1,2
     call array_reorder_4d(1.0E0_realk,gooov,no,no,no,nv,[3,4,1,2],0.0E0_realk,w2)
     !\sum_{jf} t^{df}_{jk}(d k j f)in w1 govoo_{jfil}(jfil)
     call dgemm('n','n',ov,o2,ov,1.0E0_realk,w1,ov,w2,ov,1.0E0_realk,w3,ov)

     ! sort w3 (d k i l) -[1,2,4,3]> w2 (d k l i)
     call array_reorder_4d(1.0E0_realk,w3,nv,no,no,no,[1,2,4,3],0.0E0_realk,w2)
     ! sort \zeta^{da}_{kl} (d k a l} -[3,1,2,4]> w1(a d k l)
     call array_reorder_4d(1.0E0_realk,m2,nv,no,nv,no,[3,1,2,4],0.0E0_realk,w1)
     ! \sum_{dkl} \zeta^{da}_{kl} w2(dkli)
     call dgemm('n','n',nv,no,o2*nv,1.0E0_realk,w1,nv,w2,o2*nv,0.0E0_realk,w4,nv)
     !write(msg,*)"rho g terms 1-3 (21H)"
     !call print_norm(w4,int(ov,kind=8),msg)
     !rho1 += w2(i a)
     call daxpy(ov,1.0E0_realk,w4,1,rho1,1)


     !rho e
     !-----
     ! part1
     ! \sum_{dke} \zeta^{de}_{ki}(d k e, i)^T g_{dkea} (d k e a)
     call dgemm('t','n',no,nv,v2*no,1.0E0_realk,m2,v2*no,gvovv,v2*no,0.0E0_realk,w2,no)
     !write(msg,*)"rho e - 1 (21DC)" 
     !call print_norm(w2,int(ov,kind=8),msg)
     !rho1 += w2(i a)^T
     call mat_transpose(no,nv,1.0E0_realk,w2,1.0E0_realk,rho1)

     if( DECinfo%PL > 2) then
        write(msg,*)"singles after loop" 
        call print_norm(rho1,int(ov,kind=8),msg)
     endif


     ! f-term
     ! part4
     ! sort t^{de}_{jl} (d j e l) -[1,3,2,4]> (d e j l)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[1,3,2,4],0.0E0_realk,w1)
     ! sort m^{de}_{ki} (d k e i) -[2,4,1,3]> (k i d e)
     call array_reorder_4d(1.0E0_realk,m2,nv,no,nv,no,[2,4,1,3],0.0E0_realk,w2)
     ! \sum_{de} m2(k i d e)  t^{de}_{jl} (d e j l)
     call dgemm('n','n',o2,o2,v2,1.0E0_realk,w2,o2,w1,v2,0.0E0_realk,w3,o2)
     ! w3 (k i j l) -> w2 (i j l k)
     call array_reorder_4d(1.0E0_realk,w3,no,no,no,no,[2,3,4,1],0.0E0_realk,w2)
    
     ! sort gooov(jkla) -[1,3,2,4]> (j l k a)
     call array_reorder_4d(1.0E0_realk,gooov,no,no,no,nv,[1,3,2,4],0.0E0_realk,w1)
     ! \sum_{jl} w3(i j l k) gooov_{jkla} (j l k a)
     call dgemm('n','n',no,nv,o2*no,1.0E0_realk,w2,no,w1,no*o2,0.0E0_realk,w3,no)
     !write(msg,*)"rho f 4(LT21G)"
     !call print_norm(w3,int(ov,kind=8),msg)
     call mat_transpose(no,nv,1.0E0_realk,w3,1.0E0_realk,rho1)

     if( DECinfo%PL > 2) then
        write(msg,*)"rho 4.f(21G):" 
        call print_norm(rho1,int(ov,kind=8),msg)
     endif

     !rho g
     !-----
     ! part 4
     ! sort t^{fe}_{kl} (f k e l) -[2,4,1,3]> (k l f e)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[2,4,1,3],0.0E0_realk,w1)
     ! sort govvv_{iedf} -[3,4,1,2]> gvvov_{dfie} (d f i e) -[2,4,1,3]> (f e d i)
     ! : [4,2,3,1]
     call array_reorder_4d(1.0E0_realk,govvv,no,nv,nv,nv,[4,2,3,1],0.0E0_realk,w2)
     ! \sum_{ef} t^{fe}_{kl}(k l f e)  gvvov_{dfie} (f e d i)
     call dgemm('n','n',o2,ov,v2,1.0E0_realk,w1,o2,w2,v2,0.0E0_realk,w4,o2)
     ! sort result w4(k l d i) -[3,1,2,4]> w3 (d k l i)
     call array_reorder_4d(1.0E0_realk,w4,no,no,nv,no,[3,1,2,4],0.0E0_realk,w3)
     ! sort \zeta^{da}_{kl} (d k a l} -[3,1,2,4]> w1(a d k l)
     call array_reorder_4d(1.0E0_realk,m2,nv,no,nv,no,[3,1,2,4],0.0E0_realk,w1)
     ! \sum_{dkl} \zeta^{da}_{kl} (a d k l) w3(dkli)
     call dgemm('n','n',nv,no,o2*nv,1.0E0_realk,w1,nv,w3,o2*nv,0.0E0_realk,w4,nv)

     !rho e
     !-----
     ! part2
     ! sort: \zeta^{da}_{kl} (d k a l) -[3,1,2,4]> w1 (a, d k l)
     call array_reorder_4d(1.0E0_realk,m2,nv,no,nv,no,[3,1,2,4],0.0E0_realk,w1)
     ! sort: gvooo_{dkil} -[1,2,4,3]> (dkli)
     call array_reorder_4d(1.0E0_realk,gvooo,nv,no,no,no,[1,2,4,3],0.0E0_realk,w3)
     ! \sum_{dke} \zeta^{da}_{kl}(a, dkl) g_{dkil} (d k l i)
     call dgemm('n','n',nv,no,o2*nv,1.0E0_realk,w1,nv,w3,o2*nv,0.0E0_realk,w2,nv)
     !w4 += w2(i a)^T
     call daxpy(ov,1.0E0_realk,w2,1,w4,1)
     !write(msg,*)"4.g+2.e 21BF:"
     !call print_norm(w4,int(ov,kind=8),msg)
     call daxpy(ov,-1.0E0_realk,w4,1,rho1,1)

     if( DECinfo%PL > 2) then
        write(msg,*)"rho 4.g +2.e(21BF):" 
        call print_norm(rho1,int(ov,kind=8),msg)
     endif

     !rho a
     !-----
     ! sort \hat{L}_{bkia} (b k i a) -> w1
     call dcopy(o2v2,Lvoov,1,w1,1)
     ! sort u2^{bd}_{kl} (b k d l) -[1,2,4,3]> (b k l d)
     call array_reorder_4d(2.0E0_realk,t2f,nv,no,nv,no,[1,2,4,3],0.0E0_realk,w2)
     call array_reorder_4d(-1.0E0_realk,t2f,nv,no,nv,no,[1,4,2,3],1.0E0_realk,w2)
     ! w1 : \sum_{dl} u^{bd}_{kl}(b k l d) \hat{L}_{ldia} (l d i a) + \hat{L}_{bkia} (b k i a)
     call dgemm('n','n',ov,ov,ov,1.0E0_realk,w2,ov,Lovov,ov,1.0E0_realk,w1,ov)
     ! w2 : \sum_{bk}  w1(b k , i a)^T \zeta_k^b (b k)
     call dgemv('t',ov,ov,1.0E0_realk,w1,ov,m1,1,0.0E0_realk,w2,1)
     !write(msg,*)"rho a (11A)"
     !call print_norm(w2,int(ov,kind=8),msg)
     !rho1 += w2(i a)^T
     call mat_transpose(no,nv,1.0E0_realk,w2,1.0E0_realk,rho1)
     
     if( DECinfo%PL > 2) then
        write(msg,*)"rho a (11A):" 
        call print_norm(rho1,int(ov,kind=8),msg)
     endif

     !rho b
     !-----
     !part2
     ! w2 : sort t(d j b k) -[3,1,4,2]> t (b d k j)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[3,1,4,2],0.0E0_realk,w2)
     ! w3 : sort \hat{L}_{kbid} (k b i d} -[3,2,4,1]> \hat{L}_{kbid} (i b d k)
     call array_reorder_4d(1.0E0_realk,Lovov,no,nv,no,nv,[3,2,4,1],0.0E0_realk,w3)
     ! w1 : sort  F_{ij} -> w1
     call dcopy(o2,oof,1,w1,1)
     ! w1 : \sum_{bdk} \hat{L}_{kbid}(i b d k) t^{db}_{jk} (b d k j) + \hat{F}_{ij}
     call dgemm('n','n',no,no,no*v2,1.0E0_realk,w3,no,w2,no*v2,1.0E0_realk,w1,no)
     ! w2 : \sum_{j} \zeta_{j}^{a} (a j) w1(ij)^T = w2
     call dgemm('n','t',nv,no,no,1.0E0_realk,m1,nv,w1,no,0.0E0_realk,w2,nv) 
     !write(msg,*)"rho b - 2"
     !call print_norm(w2,int(ov,kind=8),msg)
     call daxpy(ov,-1.0E0_realk,w2,1,rho1,1)
     !part1
     ! w2 : sort t(d l b k) -[3,2,1,4]> t (b l d k)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[3,2,1,4],0.0E0_realk,w2)
     ! w1 : sort  F_{ba} -> w1
     call dcopy(v2,vvf,1,w1,1)
     ! w1 : \sum_{bdk} t^{db}_{lk} (b l d k)\hat{L}_{ldka}(l d k a)  + \hat{F}_{ba}
     call dgemm('n','n',nv,nv,o2*nv,-1.0E0_realk,w2,nv,Lovov,o2*nv,1.0E0_realk,w1,nv)
     ! w2 : \sum_{j} w1(b a)^T \zeta_{j}^{b} (b j) = w2
     call dgemm('t','n',nv,no,nv,1.0E0_realk,w1,nv,m1,nv,0.0E0_realk,w2,nv) 
     !write(msg,*)"rho b - 1"
     !call print_norm(w2,int(ov,kind=8),msg)
     call daxpy(ov,1.0E0_realk,w2,1,rho1,1)

     if( DECinfo%PL > 2) then
        write(msg,*)"rho b (11B):"
        call print_norm(rho1,int(ov,kind=8),msg)
     endif
     
     !rho c - part2
     !-------------
     ! w3 : \sum_{dke} t^{de}_{kl} (d k e ,l)^T \zeta^{de}_{kj} (d k e j)
     call dgemm('t','n',no,no,no*v2,1.0E0_realk,t2f,v2*no,m2,v2*no,0.0E0_realk,w3,no)
     ! w1 : \sum_{lj} w3 (lj) L_{l j i a} (l j i a)
     call array_reorder_4d(2.0E0_realk,gooov,no,no,no,nv,[1,2,3,4],0.0E0_realk,w1)
     call array_reorder_4d(-1.0E0_realk,gooov,no,no,no,nv,[3,2,1,4],1.0E0_realk,w1)
     call dgemv('t',o2,ov,1.0E0_realk,w1,o2,w3,1,0.0E0_realk,w2,1)
     !rho1 += w2(i a)^T
     call mat_transpose(no,nv,-1.0E0_realk,w2,1.0E0_realk,rho1)

     if( DECinfo%PL > 2) then
        write(msg,*)"rho c - 2(LT21B)"
        call print_norm(rho1,int(ov,kind=8),msg)
     endif

     !rho d
     !-----
     ! part1
     ! sort \zeta^{da}_{kl} (d k a l) -[3 1 2 4]> w1(a d k l)
     call array_reorder_4d(1.0E0_realk,m2,nv,no,nv,no,[3,1,2,4],0.0E0_realk,w1)
     ! sort t^{de}_{kl} (d k e l) -[1,2,4,3]> w2(d k l e)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[1,2,4,3],0.0E0_realk,w2)
     ! w3 : \sum_{dkl} w1 (a d k l) w2 (d k l e)
     call dgemm('n','n',nv,nv,o2*nv,1.0E0_realk,w1,nv,w2,nv*o2,0.0E0_realk,w3,nv)
     ! w1 : \sum_{e} w3 (ae) F_{ie} (i e)^T
     call dgemm('n','t',nv,no,nv,1.0E0_realk,w3,nv,ovf,no,0.0E0_realk,w2,nv)
     !write(msg,*)"rho d - 1"
     !call print_norm(w2,int(ov,kind=8),msg)
     !rho1 += w2(i a)^T
     call daxpy(ov,-1.0E0_realk,w2,1,rho1,1)
     ! part2
     ! w3 : \sum_{dke} zeta^{de}_{ki} (d k e ,i)^T t^{de}_{kl} (d k e ,l)
     call dgemm('t','n',no,no,no*v2,1.0E0_realk,m2,v2*no,t2f,v2*no,0.0E0_realk,w3,no)
     ! w1 : \sum_{e} w3 (il) F_{la} (l a)
     call dgemm('n','n',no,nv,no,1.0E0_realk,w3,no,ovf,no,0.0E0_realk,w2,no)
     !write(msg,*)"rho d - 2"
     !call print_norm(w2,int(ov,kind=8),msg)
     !rho1 += w2(i a)^T
     call mat_transpose(no,nv,-1.0E0_realk,w2,1.0E0_realk,rho1)

     if( DECinfo%PL > 2) then
        write(msg,*)"rho d(LT2EFM)"
        call print_norm(rho1,int(ov,kind=8),msg)

        write(msg,*)"singles end" 
        call print_norm(rho1,int(ov,kind=8),msg)
     endif

     call mem_dealloc(w4)
     
   
     !DOUBLES EXPRESSIONS
     !*******************

     !rho B
     !-----
     rho2 = 0.0E0_realk
     !gvvvv
     call array4_read(gao)
     call successive_4ao_mo_trafo(nb,gao%val,xv,nv,yv,nv,xv,nv,yv,nv,w2)
     ! sort gvvvv_{cadb} (cadb) -> (cd ab)
     call array_reorder_4d(1.0E0_realk,gao%val,nv,nv,nv,nv,[1,3,2,4],0.0E0_realk,w1)
     call array4_dealloc(gao)
     ! sort \zeta^{cd}_{ij} (c i d j) -> (i j c d)
     call array_reorder_4d(1.0E0_realk,m2,nv,no,nv,no,[2,4,1,3],0.0E0_realk,w2)
     ! \sum_{cd} \zeta{cd}_{ij} (ij cd) gvvvv_{cadb} (cd ab)
     call dgemm('n','n',o2,v2,v2,1.0E0_realk,w2,o2,w1,v2,0.0E0_realk,w3,o2)
     !write(msg,*)"rho B"
     !call print_norm(w3,int(o2v2,kind=8),msg)
     ! order w3(i j a b) and add to residual rho2 (a i b j)
     call array_reorder_4d(0.5E0_realk,w3,no,no,nv,nv,[3,1,4,2],1.0E0_realk,rho2)

     !rho 2. H part 
     ! \sum_{c} \zeta_{j}^{c} (c,j)^T Lvvov_{cbia} (cbia)
     call array_reorder_4d(2.0E0_realk,govvv,no,nv,nv,nv,[3,4,1,2],0.0E0_realk,w2)
     call array_reorder_4d(-1.0E0_realk,govvv,no,nv,nv,nv,[3,2,1,4],1.0E0_realk,w2)
     call dgemm('t','n',no,v2*no,nv,1.0E0_realk,m1,nv,w2,nv,0.0E0_realk,w1,no)
     !write(msg,*)"rho H - 2"
     !call print_norm(w1,int(o2v2,kind=8),msg)
     ! order w1(j b i a) and add to residual rho2 (a i b j)
     call array_reorder_4d(1.0E0_realk,w1,no,nv,no,nv,[4,3,2,1],1.0E0_realk,rho2)

     if( DECinfo%PL > 2) then
        write (msg,*)"H(B-TERM)"
        print *,msg,symmetrized_packed_1norm(rho2,nv,no)
     endif

     !rho E
     !----- 
     ! sort t^{cd}_{mn} (c m d n) -[1,3,2,4]> (c d m n)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[1,3,2,4],0.0E0_realk,w1)
     ! sort govov_{manb} (m a n b) -[1,3,2,4]> (m n a b)
     call array_reorder_4d(1.0E0_realk,govov,no,nv,no,nv,[1,3,2,4],0.0E0_realk,w2)
     ! \sum_{mn} t^{cd}_{mn} (c d m n) govov_{manb} (m n a b)
     call dgemm('n','n',v2,v2,o2,1.0E0_realk,w1,v2,w2,o2,0.0E0_realk,w3,v2)
     ! sort \zeta^{cd}_{ij} (c i d j) -[2,4,1,3]> (i j c d)
     call array_reorder_4d(1.0E0_realk,m2,nv,no,nv,no,[2,4,1,3],0.0E0_realk,w2)
     ! \sum_{cd} \zeta^{cd}_{ij} (i j c d) w3 (c d a b)
     call dgemm('n','n',o2,v2,v2,0.5E0_realk,w2,o2,w3,v2,0.0E0_realk,w1,o2)
     !write(msg,*)"rho E"
     !call print_norm(w1,int(o2v2,kind=8),msg)
     ! order w1(i j  a b) and add to residual rho2 (a i b j)
     call array_reorder_4d(1.0E0_realk,w1,no,no,nv,nv,[3,1,4,2],1.0E0_realk,rho2)

     if( DECinfo%PL > 2) then
        write (msg,*)"E(AM-TERM)"
        print *,msg,symmetrized_packed_1norm(rho2,nv,no)
     endif


     !rho F
     !-----
     !part1
     ! \sum_{efm} \zeta^{ef}_{mj} (e m f , j)^T t^{ef}_{mn} (e m f , n)
     call dgemm('t','n',no,no,v2*no,1.0E0_realk,m2,v2*no,t2f,v2*no,0.0E0_realk,w1,no)
     ! sort Lovov{ianb} (i a n b) -[2,1,4,3]> (a i b n)
     call array_reorder_4d(1.0E0_realk,Lovov,no,nv,no,nv,[2,1,4,3],0.0E0_realk,w2)
     ! \sum_{n} Lovov_{ianb} (aibn) w1 (j n)^T
     call dgemm('n','t',v2*no,no,no,1.0E0_realk,w2,v2*no,w1,no,0.0E0_realk,w3,v2*no)
     !write(msg,*)"rho F - 1"
     !call print_norm(w3,int(o2v2,kind=8),msg)
     !rho2 += w1(a i b j)
     call daxpy(o2v2,-1.0E0_realk,w3,1,rho2,1)
     !part2
     ! sort \zeta^{ea}_{mn} (e m a n) -[3,1,2,4]> (a e m n)
     call array_reorder_4d(1.0E0_realk,m2,nv,no,nv,no,[3,1,2,4],0.0E0_realk,w1)
     ! sort \t^{ef}_{mn} (e m f n) -[1,2,4,3]> (e m n f)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[1,2,4,3],0.0E0_realk,w2)
     ! \sum_{emn} \zeta^{ea}_{mn}(a e m n) t^{ef}_{mn} (e m n f)
     call dgemm('n','n',nv,nv,o2*nv,1.0E0_realk,w1,nv,w2,o2*nv,0.0E0_realk,w3,nv)
     ! sort Lovov{ifjb} (i f j b) -> (f i b j)
     call array_reorder_4d(1.0E0_realk,Lovov,no,nv,no,nv,[2,1,4,3],0.0E0_realk,w2)
     ! \sum_{f} w3 (a f) Lovov_{ifjb} (f i b j) 
     call dgemm('n','n',nv,o2*nv,nv,1.0E0_realk,w3,nv,w2,nv,0.0E0_realk,w1,nv)
     !write(msg,*)"rho F - 2"
     !call print_norm(w1,int(o2v2,kind=8),msg)
     !rho2 += w1(a i b j)
     call daxpy(o2v2,-1.0E0_realk,w1,1,rho2,1)

     if( DECinfo%PL > 2) then
        write (msg,*)"F(EM-TRM)"
        print *,msg,symmetrized_packed_1norm(rho2,nv,no)
     endif


     !rho G
     !-----
     ! part1
     ! copy vv F to w3
     call dcopy(v2,vvf,1,w3,1)
     ! sort t^{fe}_{nm} (f n e m) -[3,2,1,4]> (e n f m)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[3,2,1,4],0.0E0_realk,w1)
     ! vv F - \sum_{fmn} t^{fe}_{nm}(e n f m) Lovov_{nfmb} (n f m b)
     call dgemm('n','n',nv,nv,o2*nv,-1.0E0_realk,w1,nv,Lovov,o2*nv,1.0E0_realk,w3,nv)
     ! sort \zeta^{ae}_{ij} (a i e j) -> (a i j e)
     call array_reorder_4d(1.0E0_realk,m2,nv,no,nv,no,[1,2,4,3],0.0E0_realk,w1)
     ! \sum_{e} \zeta^{ae}_{ij} (a i j e) w3 (e a)
     call dgemm('n','n',o2*nv,nv,nv,1.0E0_realk,w1,o2*nv,w3,nv,0.0E0_realk,w2,o2*nv)
     !write(msg,*)"rho G - 1"
     !call print_norm(w2,int(o2v2,kind=8),msg)
     ! order w1(a i j b) and add to residual rho2 (a i b j)
     call array_reorder_4d(1.0E0_realk,w2,nv,no,no,nv,[1,2,4,3],1.0E0_realk,rho2)
     !part2
     ! copy oo F to w3
     call dcopy(o2,oof,1,w3,1)
     ! sort t^{fe}_{nm} (f n e m) -[4,3,1,2]> (m e f n)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[4,3,1,2],0.0E0_realk,w2)
     ! sort Lovov_{mejf} (mejf} -[3,1,2,4]> (j m e f)
     call array_reorder_4d(1.0E0_realk,Lovov,no,nv,no,nv,[3,1,2,4],0.0E0_realk,w1)
     ! oo F + \sum_{efm} Lovov_{mejf} (j mef) t^{fe}_{nm}(mef n) 
     call dgemm('n','n',no,no,v2*no,1.0E0_realk,w1,no,w2,v2*no,1.0E0_realk,w3,no)
     ! \sum_{n} \zeta^{ab}_{in} (a i b n) w3 (j n)^T
     call dgemm('n','t',v2*no,no,no,1.0E0_realk,m2,v2*no,w3,no,0.0E0_realk,w2,v2*no)
     !write(msg,*)"rho G - 2"
     !call print_norm(w2,int(o2v2,kind=8),msg)
     ! order w1(a i b j) and add to residual rho2 (a i b j)
     call array_reorder_4d(-1.0E0_realk,w2,nv,no,nv,no,[1,2,3,4],1.0E0_realk,rho2)

     if( DECinfo%PL > 2) then
        write (msg,*)"G(22E-TERM)"
        print *,msg,symmetrized_packed_1norm(rho2,nv,no)
     endif


     !rho A
     !-----
     ! copy goooo[j n i m ]  -[2,4,3,1]> w1[n m i j]
     !goooo
     call array4_read(gao)
     call successive_4ao_mo_trafo(nb,gao%val,xo,no,yo,no,xo,no,yo,no,w2)
     call array_reorder_4d(1.0E0_realk,gao%val,no,no,no,no,[2,4,3,1],0.0E0_realk,w1)
     call array4_dealloc(gao)
     ! sort govov{jfie}(jfie) -[4,2,3,1]> (e f i j)
     call array_reorder_4d(1.0E0_realk,govov,no,nv,no,nv,[4,2,3,1],0.0E0_realk,w2)
     ! sort t^{fe}_{nm} (f n e m) -[2,4,3,1]> (n m e f)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[2,4,3,1],0.0E0_realk,w3)
     !\sum_{ef} t^{fe}_{nm} (n m e f) govov_{jfie} (ef ij) + goooo
     call dgemm('n','n',o2,o2,v2,1.0E0_realk,w3,o2,w2,v2,1.0E0_realk,w1,o2)
     ! sort \zeta^{ab}_{mn} (a m b n) -[1,3,4,2]> (a b n m)
     call array_reorder_4d(1.0E0_realk,m2,nv,no,nv,no,[1,3,4,2],0.0E0_realk,w2)
     !\frac{1}{2} \sum_{mn} w2:\zeta^{ab}_{mn} (a b n m} w1(n m i j)
     call dgemm('n','n',v2,o2,o2,0.5E0_realk,w2,v2,w1,o2,0.0E0_realk,w3,v2)
     !write(msg,*)"rho A"
     !call print_norm(w3,int(o2v2,kind=8),msg)
     ! order and add (a b i j) to residual rho2 (a i b j)
     call array_reorder_4d(1.0E0_realk,w3,nv,nv,no,no,[1,3,2,4],1.0E0_realk,rho2)

     if( DECinfo%PL > 2) then
        write (msg,*)"A(22A-TERM)"
        print *,msg,symmetrized_packed_1norm(rho2,nv,no)
     endif

     !rho D
     !-----
     ! copy Lvoov in w3 
     call dcopy(o2v2,Lvoov,1,w3,1)
     ! sort u2^{ef}_{mn} (emfn) -> em nf
     call array_reorder_4d(2.0E0_realk,t2f,nv,no,nv,no,[1,2,4,3],0.0E0_realk,w1)
     call array_reorder_4d(-1.0E0_realk,t2f,nv,no,nv,no,[1,4,2,3],1.0E0_realk,w1)
     ! \sum_{fn} u2^{ef}_{mn} (emnf) Lovov_{nfjb} (nfjb) + Lvoov_{emjb} (emjb)
     call dgemm('n','n',ov,ov,ov,1.0E0_realk,w1,ov,Lovov,ov,1.0E0_realk,w3,ov)
     ! \sum_{em} \zeta^{ae}_{im} (a i e m) w3 (e m j b)
     call dgemm('n','n',ov,ov,ov,1.0E0_realk,m2,ov,w3,ov,0.0E0_realk,w2,ov)
     !write(msg,*)"rho D"
     !call print_norm(w2,int(o2v2,kind=8),msg)
     ! order w1(a i j b) and add to residual rho2 (a i b j)
     call array_reorder_4d(1.0E0_realk,w2,nv,no,no,nv,[1,2,4,3],1.0E0_realk,rho2)
     ! order w1(a j i b) and add to residual rho2 (a i b j)
     call array_reorder_4d(-0.5E0_realk,w2,nv,no,no,nv,[1,3,4,2],1.0E0_realk,rho2)

     if( DECinfo%PL > 2) then
        write (msg,*)"D(22D-TERM)"
        print *,msg,symmetrized_packed_1norm(rho2,nv,no)
     endif

     !rho C
     !-----
     ! sort govov(nbif) -[4,1,2,3]> (fnbi)
     call array_reorder_4d(1.0E0_realk,govov,no,nv,no,nv,[4,1,2,3],0.0E0_realk,w1)
     ! sort t^{ef}_{nm} (enfm) -[1,4,3,2]> (emfn)
     call array_reorder_4d(1.0E0_realk,t2f,nv,no,nv,no,[1,4,3,2],0.0E0_realk,w2)
     ! sort goovv(imeb) -[3,2,4,1]> (e m b i)
     call array_reorder_4d(1.0E0_realk,goovv,no,no,nv,nv,[3,2,4,1],0.0E0_realk,w3)
     ! \sum_{fn} t^{ef)_{nm}(em fn) govov_{nbif} (fn bi) + goovv
     call dgemm('n','n',ov,ov,ov,-1.0E0_realk,w2,ov,w1,ov,1.0E0_realk,w3,ov)
     ! sort make anti-u2 analog of \zeta^{ae}_{mj} (a m e j) as 2 (a j e m) + (a m e j)
     call array_reorder_4d(2.0E0_realk,m2,nv,no,nv,no,[1,4,3,2],0.0E0_realk,w2)
     call array_reorder_4d(1.0E0_realk,m2,nv,no,nv,no,[1,2,3,4],1.0E0_realk,w2)
     ! \sum_{em} w2(a j e m) w3(em bi)
     call dgemm('n','n',ov,ov,ov,1.0E0_realk,w2,ov,w3,ov,0.0E0_realk,w1,ov)
     !write(msg,*)"rho C"
     !call print_norm(w1,int(o2v2,kind=8),msg)
     ! order w1(a j b i) and add to residual rho2 (a i b j)
     call array_reorder_4d(-0.5E0_realk,w1,nv,no,nv,no,[1,4,3,2],1.0E0_realk,rho2)

     if( DECinfo%PL > 2) then
        write (msg,*)"C(22C-TERM)"
        print *,msg,symmetrized_packed_1norm(rho2,nv,no)
     endif

     !rho H
     !-----
     ! 2*\zeta_i^a * F_{jb} - \zeta_j^b F_{ib}
     do j = 1, no
       do b = 1, nv
         do i = 1, no
           do a = 1 ,nv
             rho2(a,i,b,j) = rho2(a,i,b,j) + 2*m1(a,i)*ovf(j+(b-1)*no) - m1(a,j)*ovf(i+(b-1)*no)
           enddo
         enddo
       enddo
     enddo

     if( DECinfo%PL > 2) then
        write (msg,*)"H(A12-TERM)"
        print *,msg,symmetrized_packed_1norm(rho2,nv,no)
     endif


     !\sum_{k} Lovoo_{jbik} \zeta_{k}^{a} (a k)^T
     call dgemm('n','t',o2*nv,nv,no,1.0E0_realk,Lovoo,o2*nv,m1,nv,0.0E0_realk,w1,o2*nv)
     ! order w1(j b i a) and add to residual rho2 (a i b j)
     call array_reorder_4d(-1.0E0_realk,w1,no,nv,no,nv,[4,3,2,1],1.0E0_realk,rho2)

     if( DECinfo%PL > 2) then
       write (msg,*)"H(C12-TERM)"
       print *,msg,symmetrized_packed_1norm(rho2,nv,no)
     endif


     !END OF CONTRIBUTIONS
     !********************


     !PERMUTE RHO 2
     call array_reorder_4d(1.0E0_realk,rho2,nv,no,nv,no,[1,2,3,4],0.0E0_realk,w1)
     call array_reorder_4d(1.0E0_realk,w1,nv,no,nv,no,[3,4,1,2],1.0E0_realk,rho2)

     if( DECinfo%PL > 2) then
        write(msg,*)"rho end"
        call print_norm(rho2,int(o2v2,kind=8),msg)
     endif

     if( DECinfo%PL > 2) then
        write(*,*)"rho + RHS"
        call print_norm(rho1,int(no*nv,kind=8),"R1+RHS")
        call print_norm(rho2,int(o2v2,kind=8),"R2+RHS")
        write(*,*)"---------"
     endif

     call mem_dealloc(oof)
     call mem_dealloc(ovf)
     call mem_dealloc(vof)
     call mem_dealloc(vvf)

     call mem_dealloc(govov)
     call mem_dealloc(goovv)
     call mem_dealloc(Lovov)
     call mem_dealloc(Lvoov)


     call mem_dealloc(gvovv)
     call mem_dealloc(govvv)

     call mem_dealloc(Lovoo)
     call mem_dealloc(gvooo)
     call mem_dealloc(gooov)

     call mem_dealloc(w1)
     call mem_dealloc(w2)
     call mem_dealloc(w3)

     if(.not.present(gao_ex))then
        call array4_free(gao)
     endif

    end subroutine get_ccsd_multipliers_simple

    !This function calculates the norm according to how it should be compared to
    !DALTON, because they construct the symmetrization for each term
    !individually and store the packed residual, furthermore they only print the
    !square of the 2 norm
    function symmetrized_packed_1norm(m,nv,no)result(nrm)
      implicit none
      integer,intent(in)     :: nv,no
      real(realk),intent(in) :: m(nv,no,nv,no)
      integer                :: a,i,b,j
      real(realk)            :: nrm

      nrm = 0.0E0_realk
      do b = 1, nv
        do j = 1, no
          do a = 1,nv
            do i = 1, no
              if(a+(i-1)*nv<=b+(j-1)*nv)then
                nrm = nrm + (m(a,i,b,j) + m(b,j,a,i) )**2
              endif
            enddo
          enddo
        enddo
      enddo

    end function symmetrized_packed_1norm


    !> \brief Wrapper to calculate Calculate CCSD Jacobian left-hand transformation.
    !> \author Kasper Kristensen
    !> \date June 2015
    subroutine cc_jacobian_lhtr(mylsitem,Co,Cv,xo,xv,yo,yv,t1fock,&
         & t1,t2,iajb,L1,L2,rho1,rho2,iter)
      implicit none
      !> LS item structure
      type(lsitem), intent(inout) :: MyLsItem      
      !> Occ and virt MO coefficients. Note: Co=xo (particle) and Cv=yv (hole)
      !> (in practice intent(in))
      type(tensor),intent(inout) :: Co,Cv
      !> Particle (x) and hole (y) transformation matrices
      !> (in practice intent(in))
      type(tensor),intent(inout) :: xo,xv,yo,yv
      ! T1-transformed Fock matrix in AO basis
      !> (in practice intent(in))
      type(tensor) :: t1fock
      !> Singles and doubles amplitudes  (in practice these are intent(in))
      !> (in practice intent(in))
      type(tensor),intent(inout) :: t1,t2
      !> Two-electron integrals (ia|jb) stored as (i,a,j,b) (NO T1-transformation)
      type(tensor),intent(inout) :: iajb
      !> Singles (L1) and doubles (L2) components of trial vector
      !> (in practice intent(in))
      type(tensor),intent(inout) :: L1,L2
      !> Output: Singles (rho1) and doubles (rho2) components of Jacobian transformation
      !> on trial vector (L1,L2).
      type(tensor),intent(inout) :: rho1,rho2
      !> Current iteration
      integer,intent(in) :: iter
      integer :: nbasis,nocc,nvirt
      real(realk), pointer :: r1p(:), r2p(:), t1p(:), t2p(:), L1p(:), L2p(:), t1f(:),  xop(:), yop(:), xvp(:), yvp(:)
      real(realk), pointer :: r1p2(:,:)
      real(realk), pointer :: r2p4(:,:,:,:)
      real(realk), pointer :: t1p2(:,:)
      real(realk), pointer :: t2p4(:,:,:,:)
      real(realk), pointer :: L1p2(:,:)
      real(realk), pointer :: L2p4(:,:,:,:)
      real(realk), pointer :: t1f2(:,:)
      real(realk), pointer :: xop2(:,:)
      real(realk), pointer :: yop2(:,:)
      real(realk), pointer :: xvp2(:,:)
      real(realk), pointer :: yvp2(:,:)

      nbasis = tensor_get_dims_idx(Co,1)
      nocc   = tensor_get_dims_idx(Co,2)
      nvirt  = tensor_get_dims_idx(Cv,2)

      if(DECinfo%simple_multipler_residual) then

#ifdef VAR_MPI
         call lsquit('DEBUG_MULTIPLIERS_SIMPLE is not implemented for MPI!',-1)
#endif

         r1p => tensor_get_data_ptr(rho1)
         r2p => tensor_get_data_ptr(rho2)
         t1p => tensor_get_data_ptr(t1)
         t2p => tensor_get_data_ptr(t2)
         L1p => tensor_get_data_ptr(L1)
         L2p => tensor_get_data_ptr(L2)
         t1f => tensor_get_data_ptr(t1fock)
         xop => tensor_get_data_ptr(xo)
         yop => tensor_get_data_ptr(yo)
         xvp => tensor_get_data_ptr(xv)
         yvp => tensor_get_data_ptr(yv)

         r1p2(1:nvirt,1:nocc)                => r1p
         r2p4(1:nvirt,1:nocc,1:nvirt,1:nocc) => r2p
         t1p2(1:nvirt,1:nocc)                => t1p
         t2p4(1:nvirt,1:nocc,1:nvirt,1:nocc) => t2p
         L1p2(1:nvirt,1:nocc)                => L1p
         L2p4(1:nvirt,1:nocc,1:nvirt,1:nocc) => L2p
         t1f2(1:nbasis,1:nbasis) => t1f
         xop2(1:nbasis,1:nocc)   => xop
         yop2(1:nbasis,1:nocc)   => yop
         xvp2(1:nbasis,1:nvirt)  => xvp
         yvp2(1:nbasis,1:nvirt)  => yvp

         ! Calculate left-hand transformation for Jacobian using noddy implementation
         call get_ccsd_multipliers_simple(r1p2,r2p4,t1p2,t2p4,&
              & L1p2,L2p4,t1f2,xop2,yop2,xvp2,yvp2,nocc,nvirt,nbasis,MyLsItem)

      else
         
         ! Calculate left-hand transformation for Jacobian using MPI parallel implementation
         ! (also works when compiled without MPI)
         call get_ccsd_multipliers_parallel(rho1,rho2, iajb, t1,t2,L1,L2,t1fock, &
              & xo,yo,xv,yv, nocc,nvirt,nbasis,iter, MyLsItem)

      end if


      ! Add contribution to get LW1 model
      if(DECinfo%ccModel==MODEL_MP2 .and. DECinfo%ccresp%LW1) then
         if(.not. DECinfo%simple_multipler_residual) then
            call lsquit('LW1 contribution only implemented for debug version of CCSD left trans',-1)
         else
            call add_lw1_contribution(nbasis,mylsitem,xo,&
                 & yv,t2,L1,L2,rho1,rho2,.false.)
         end if
      end if

    end subroutine cc_jacobian_lhtr


    !> \brief Calculate CCSD Jacobian right-hand transformation.
    !> \author Kasper Kristensen
    !> \date June 2015
    subroutine cc_jacobian_rhtr(mylsitem,xo,xv,yo,&
         & yv,t1,t2,R1,R2,rho1,rho2)
      implicit none
      !> LS item structure
      type(lsitem), intent(inout) :: MyLsItem      
      !> Particle (x) and hole (y) transformation matrices for occ (dimension nbasis,nocc)
      !> and virt (dimension nbasis,nvirt) transformations
      type(tensor),intent(in) :: xo,xv,yo,yv
      !> Singles and doubles amplitudes
      type(tensor),intent(in) :: t1,t2 
      !> Singles (R1) and doubles (R2) components of trial vector
      type(tensor),intent(in) :: R1,R2
      !> Singles (rho1) and doubles (rho2) components of Jacobian transformation on trial vector.
      type(tensor),intent(inout) :: rho1,rho2
      type(tensor) :: rho11,rho12,rho21,rho22
      integer :: nbasis,nocc,nvirt,whattodo

      ! Dimensions
      nbasis = tensor_get_dims_idx(xo,1)
      nocc   = tensor_get_dims_idx(xo,2)
      nvirt  = tensor_get_dims_idx(xv,2)

      call tensor_init(rho11,[nvirt,nocc])
      call tensor_init(rho12,[nvirt,nocc,nvirt,nocc])
      call tensor_init(rho21,[nvirt,nocc])
      call tensor_init(rho22,[nvirt,nocc,nvirt,nocc])


      ! Calculate 1^rho components for Jacobian RHS transformation,
      ! see Eqs. 55 and 57 in JCP 105, 6921 (1996)     
      ! Singles component: rho11  (Eq. 55)
      ! Doubles component: rho12  (Eq. 57)
      whattodo=1
      call jacobian_rhtr_workhorse(mylsitem,xo,xv,yo,&
           & yv,t2,R1,R2,rho11,rho12,whattodo)

      ! Calculate 2^rho components for Jacobian RHS transformation,
      ! see Eqs. 56 and 58 in JCP 105, 6921 (1996)     
      ! Singles component: rho21  (Eq. 56)
      ! Doubles component: rho22  (Eq. 58)
      whattodo=2
      call jacobian_rhtr_workhorse(mylsitem,xo,xv,yo,&
           & yv,t2,R1,R2,rho21,rho22,whattodo)

      ! Add rho contributions (Eq. 34 in JCP 105, 6921 (1996))
      call tensor_zero(rho1)
      call tensor_zero(rho2)
      call tensor_add(rho1,1.0_realk,rho11)
      call tensor_add(rho1,1.0_realk,rho21)
      call tensor_add(rho2,1.0_realk,rho12)
      call tensor_add(rho2,1.0_realk,rho22)

      call tensor_free(rho11)
      call tensor_free(rho12)
      call tensor_free(rho21)
      call tensor_free(rho22)


    end subroutine cc_jacobian_rhtr


    !> \brief Noddy implementation of CCSD residual made more general such that the components of 
    !> the Jacobian right-hand transformation can also be calculated.
    !> \author Kasper Kristensen
    !> \date June 2015
    subroutine jacobian_rhtr_workhorse(mylsitem,xo,xv,yo,&
         & yv,t2,R1,R2,rho1,rho2,whattodo)
      implicit none
      !> LS item structure
      type(lsitem), intent(inout) :: MyLsItem      
      !> Particle (x) and hole (y) transformation matrices for occ (dimension nbasis,nocc)
      !> and virt (dimension nbasis,nvirt) transformations
      type(tensor),intent(in) :: xo,xv,yo,yv
      !> Doubles amplitudes
      type(tensor),intent(in),target :: t2 
      !> Singles (R1) and doubles (R2) components of trial vector
      type(tensor),intent(in),target :: R1,R2
      !> Singles (rho1) and doubles (rho2) components of Jacobian transformation on trial vector.
      type(tensor),intent(inout) :: rho1,rho2
      !> What to do?
      !> 1. Calculate 1^rho components for Jacobian RH transformation (singles and doubles), 
      !>    see Eqs. 55 and 57 in JCP 105, 6921 (1996)
      !> 2. Calculate 2^rho components for Jacobian RH transformation (singles and doubles), 
      !>    see Eqs. 56 and 58 in JCP 105, 6921 (1996)
      !> 3. Calculate standard CCSD residual (then R1=CCSD singles, R2=CCSD doubles=t2), 
      !>    see Eqs. 13.7.80-83 and 13.7.101-105 in THE BOOK 
      integer,intent(in) :: whattodo
      type(array2) :: fvo,fov,fvv,foo
      type(array4) :: gvvov,gooov,gvovo,gvvvv,goooo,govov,goovv,gvoov
      integer :: nbasis,nocc,nvirt,i,j,k,l,m,a,b,c,d,e
      real(realk) :: uA,uB,Lldkc,fac
      real(realk),pointer :: tmp(:,:,:,:),tmp2(:,:,:,:),rho2CDE(:,:,:,:),tmpvv(:,:),tmpoo(:,:)
      logical :: somethingwrong,includeterm
      real(realk),pointer :: A2(:,:,:,:), B2(:,:,:,:), h1(:), h2(:)
      type(tensor) :: ttmp


      ! Dimensions
      nbasis = tensor_get_dims_idx(xo,1)
      nocc   = tensor_get_dims_idx(xo,2)
      nvirt  = tensor_get_dims_idx(xv,2)

      ! Sanity check 1
      if(whattodo/=1 .and. whattodo/=2 .and. whattodo/=3) then
         print *, 'whattodo ', whattodo
         call lsquit('jacobian_rhtr_workhorse: Ill-defined whattodo!',-1)
      end if

      ! Sanity check 2: Dimensions
      somethingwrong=.false.
      if(tensor_get_dims_idx(t2,1)/=nvirt .or. tensor_get_dims_idx(t2,3)/=nvirt) somethingwrong=.true.
      if(tensor_get_dims_idx(t2,2)/=nocc .or.  tensor_get_dims_idx(t2,4)/=nocc) somethingwrong=.true.
      if(tensor_get_dims_idx(R2,1)/=nvirt .or. tensor_get_dims_idx(R2,3)/=nvirt) somethingwrong=.true.
      if(tensor_get_dims_idx(R2,2)/=nocc .or.  tensor_get_dims_idx(R2,4)/=nocc) somethingwrong=.true.
      if(tensor_get_dims_idx(rho2,1)/=nvirt .or. tensor_get_dims_idx(rho2,3)/=nvirt) somethingwrong=.true.
      if(tensor_get_dims_idx(rho2,2)/=nocc .or.  tensor_get_dims_idx(rho2,4)/=nocc) somethingwrong=.true.
      if(tensor_get_dims_idx(R1,1)/=nvirt .or.   tensor_get_dims_idx(R1,2)/=nocc) somethingwrong=.true.
      if(tensor_get_dims_idx(rho1,1)/=nvirt .or. tensor_get_dims_idx(rho1,2)/=nocc) somethingwrong=.true.
      if(somethingwrong) then
         print *, 't2   ', tensor_get_dims(t2)
         print *, 'R2   ', tensor_get_dims(R2)
         print *, 'rho2 ', tensor_get_dims(rho2)
         print *, 'rho1 ', tensor_get_dims(rho1)
         print *, 'R1   ', tensor_get_dims(R1)
         call lsquit('jacobian_rhtr_workhorse: Dimension error!',-1)
      end if


      ! Calculate all integrals 
      call jacobian_rhtr_workhorse_integrals(mylsitem,xo,xv,yo,&
           & yv,R1,gvvov,gooov,gvovo,gvvvv,goooo,govov,goovv,gvoov, &
           & fvo,fov,fvv,foo,whattodo)


      ! Calculate terms in CCSD residual or Jacobian right transformation
      ! *****************************************************************
      ! Notation according to THE BOOK
      ! Corresponding notation in Table I of JCP 105, 6921 (1996) is given in parenthesis
      call tensor_zero(rho1)
      call tensor_zero(rho2)


      ! SINGLES contributions
      ! =====================

      ! We use generic doubles array A2, see Table I of JCP 105, 6921 (1996):
      ! whattodo = 1: Doubles array is t2
      ! whattodo = 2: Doubles array is R2
      ! whattodo = 3: Doubles array is t2
      if(whattodo==1 .or. whattodo==3) h1  => tensor_get_data_ptr(t2)
      if(whattodo==2)                  h1  => tensor_get_data_ptr(R2)
      A2(1:nvirt,1:nocc,1:nvirt,1:nocc) => h1

      do i=1,nocc
         do a=1,nvirt

            ! A1 term (G term in JCP 105, 6921 (1996))
            do c=1,nvirt
               do d=1,nvirt
                  do k=1,nocc
                     uA = 2.0_realk*A2(c,k,d,i) - A2(c,i,d,k)
                     call tensor_upd_elm(rho1,[a,i],uA*gvvov%val(a,d,k,c))
                  end do
               end do
            end do

            ! B1 term (H)
            do c=1,nvirt
               do k=1,nocc
                  do l=1,nocc
                     uA = -(2.0_realk*A2(a,k,c,l) - A2(a,l,c,k))
                     call tensor_upd_elm(rho1,[a,i],uA*gooov%val(k,i,l,c))
                  end do
               end do
            end do

            ! C1 term (I)
            do c=1,nvirt
               do k=1,nocc
                  uA = 2.0_realk*A2(a,i,c,k) - A2(a,k,c,i)
                  call tensor_upd_elm(rho1,[a,i],uA*fov%val(k,c))
               end do
            end do

         end do
      end do

      ! D1 term (J)
      if(whattodo/=2) then
         ! Not include zero-order term for 2^rho singles component 
         ! (Eq. 37 in JCP 105, 6921 (1996))
         do i=1,nocc
            do a=1,nvirt
               call tensor_upd_elm(rho1,[a,i],fvo%val(a,i))
            end do
         end do
      end if


      ! DOUBLES RESIDUAL
      ! ================

      ! We use generic doubles arrays A2 and B2, see Table I of JCP 105, 6921 (1996):
      ! whattodo = 1: Doubles arrays A2 and B2 are both t2
      ! whattodo = 2: Doubles arrays A2 and B2 are R2 and t2, respectively
      ! whattodo = 3: Doubles arrays A2 and B2 are both t2
      if(whattodo==1 .or. whattodo==3) then
         h1 => tensor_get_data_ptr(t2)
         h2 => tensor_get_data_ptr(t2)
      else
         h1 => tensor_get_data_ptr(R2)
         h2 => tensor_get_data_ptr(t2)
      end if
      A2(1:nvirt,1:nocc,1:nvirt,1:nocc) => h1
      B2(1:nvirt,1:nocc,1:nvirt,1:nocc) => h2


      ! A2 (F and B)
      ! ************

      ! A2.1 term (F term in JCP 105, 6921 (1996))
      if(whattodo/=2) then
         ! Not include zero-order term for 2^rho doubles component 
         ! (Eq. 38 in JCP 105, 6921 (1996))
         call tensor_convert(gvovo%val,rho2)
         !do i=1,nocc
         !   do a=1,nvirt
         !      do j=1,nocc
         !         do b=1,nvirt

         !            rho2%elm4(a,i,b,j) = gvovo%val(a,i,b,j)

         !         end do
         !      end do
         !   end do
         !end do
      end if

      ! For whattodo=1 combined with second-order singles approximation,
      ! the remaining terms are skipped
      CalculateTerms: if( whattodo/=1 .or. (.not. DECinfo%ccresp%SinglesEW1) ) then

         ! For P_EOM_MBPT2 and doubles-doubles block (whattodo=2),
         ! only include orbital energy contribution
         ! For second-order singles approximation, 
         ! only include orbital energy contribution for doubles-doubles block (whattodo=2),
         ! and only include bare two-electron integral for singles-doubles block (whattodo=1).
         ! This is controlled by includeterm keyword.
         includeterm=.true.
         if(DECinfo%ccresp%P_EOM_MBPT2 .and. whattodo==2) includeterm=.false.
         if(DECinfo%ccresp%SinglesEw1) includeterm=.false.

         ! Only orbital energy contribution for doubles-doubles block of Jacobian
         ! is included for P_EOM_MBPT2 model and for second-order singles approx.
         Skip2: if(.not. includeterm) then
            call mem_alloc(rho2CDE,nvirt,nocc,nvirt,nocc)
            rho2CDE=0.0_realk
         else

            ! A2.2 term (B)
            do i=1,nocc
               do a=1,nvirt
                  do j=1,nocc
                     do b=1,nvirt

                        do c=1,nvirt
                           do d=1,nvirt
                              call tensor_upd_elm(rho2,[a,i,b,j],A2(c,i,d,j)*gvvvv%val(a,c,b,d))
                           end do
                        end do

                     end do
                  end do
               end do
            end do


            ! B2 (A)
            ! ******
            ! Scaling of quadratic term (not present for 1^rho)
            if(whattodo==1) fac=0.0_realk
            if(whattodo==2 .or. whattodo==3) fac=1.0_realk

            call mem_alloc(tmp,nocc,nocc,nocc,nocc)
            do i=1,nocc
               do j=1,nocc

                  do k=1,nocc
                     do l=1,nocc

                        ! Temporary quantity: 
                        ! tmp(k,i,l,j) = g(k,i,l,j) + fac * sum_{cd} B2(c,i,d,j) * g(k,c,l,d)
                        tmp(k,i,l,j) = goooo%val(k,i,l,j)

                        do c=1,nvirt
                           do d=1,nvirt
                              tmp(k,i,l,j) = tmp(k,i,l,j) + fac*B2(c,i,d,j)*govov%val(k,c,l,d)
                           end do
                        end do

                        ! rho2(a,b,i,j) += sum_{kl} A2(a,k,b,l) tmp(k,i,l,j)
                        ! Note that the linear term is then included with A2, not B2:
                        ! sum_{kl} A2(a,k,b,l) g(k,i,l,j)
                        do a=1,nvirt
                           do b=1,nvirt
                              call tensor_upd_elm(rho2,[a,i,b,j],A2(a,k,b,l)*tmp(k,i,l,j))
                           end do
                        end do

                     end do
                  end do

               end do
            end do



            ! For 2^rho, add quadratic term with B2 and A2 switched around,
            ! see Table I in JCP 105, 6921 (1996)
            Bquadratic: if(whattodo==2) then
               do i=1,nocc
                  do j=1,nocc

                     do k=1,nocc
                        do l=1,nocc

                           ! Temporary quantity: tmp(k,i,l,j) = sum_{cd} A2(c,i,d,j) * g(k,c,l,d)
                           tmp(k,i,l,j) = 0.0_realk
                           do c=1,nvirt
                              do d=1,nvirt
                                 tmp(k,i,l,j) = tmp(k,i,l,j) + fac*A2(c,i,d,j)*govov%val(k,c,l,d)
                              end do
                           end do

                           ! rho2(a,i,b,j) += sum_{kl} B2(a,k,b,l) tmp(k,i,l,j)
                           do a=1,nvirt
                              do b=1,nvirt
                                 call tensor_upd_elm(rho2,[a,i,b,j],B2(a,k,b,l)*tmp(k,i,l,j))
                              end do
                           end do

                        end do
                     end do

                  end do
               end do
            end if Bquadratic
            call mem_dealloc(tmp)


            ! C2 (C)
            ! ******
            ! NOTE: Here the quadratic term is scaled by 0.5 for CCSD residual, 
            ! by 1.0 for 2^rho, and it is not present for 1^rho, see Table I in JCP 105, 6921 (1996)
            ! 
            if(whattodo==1) fac=0.0_realk
            if(whattodo==2) fac=1.0_realk
            if(whattodo==3) fac=0.5_realk
            call mem_alloc(tmp,nocc,nocc,nvirt,nvirt)
            call mem_alloc(tmp2,nvirt,nvirt,nocc,nocc)
            tmp2=0.0_realk
            do i=1,nocc
               do a=1,nvirt

                  do k=1,nocc
                     do c=1,nvirt

                        ! tmp(k,i,a,c) = g(k,i,a,c) - fac * sum_{dl} B2(a,l,d,i) * govov(k,d,l,c)
                        tmp(k,i,a,c) = goovv%val(k,i,a,c)
                        do l=1,nocc
                           do d=1,nvirt
                              tmp(k,i,a,c) = tmp(k,i,a,c) - fac*B2(a,l,d,i)*govov%val(k,d,l,c)
                           end do
                        end do

                        ! tmp2(a,b,i,j) += - sum_{kc} A2(b,k,c,j) * tmp(k,i,a,c)
                        do j=1,nocc
                           do b=1,nvirt
                              tmp2(a,b,i,j) = tmp2(a,b,i,j) - A2(b,k,c,j) * tmp(k,i,a,c)
                           end do
                        end do

                     end do
                  end do

               end do
            end do

            ! Add component with i<-->j scaled properly to get final C2 component
            ! (although still missing final symmetrization which is done commonly for C,D, and E
            !  terms at the very end)
            ! rho2CDE(a,i,b,j) = (0.5 + P_{ij}) * tmp2(a,b,i,j)
            call mem_alloc(rho2CDE,nvirt,nocc,nvirt,nocc)
            do j=1,nocc
               do i=1,nocc
                  do a=1,nvirt
                     do b=1,nvirt
                        rho2CDE(a,i,b,j) = 0.5_realk*tmp2(a,b,i,j) + tmp2(a,b,j,i)
                     end do
                  end do
               end do
            end do
            call mem_dealloc(tmp)
            call mem_dealloc(tmp2)


            ! D2 (D)
            ! ******  
            call mem_alloc(tmp,nvirt,nocc,nocc,nvirt)
            do i=1,nocc
               do a=1,nvirt


                  do c=1,nvirt
                     do k=1,nocc

                        ! tmp(a,i,k,c) = L(a,i,k,c) + fac * sum_{dl} uB(a,i,d,l)*L(l,d,k,c)
                        ! ----------------------------------------------------------------

                        ! L(a,i,k,c) = 2*g(a,i,k,c) - g(a,c,k,i) = 2*g(a,i,k,c) - g(k,i,a,c) 
                        tmp(a,i,k,c) = 2.0_realk*gvoov%val(a,i,k,c) - goovv%val(k,i,a,c)
                        do d=1,nvirt
                           do l=1,nocc
                              ! L(l,d,k,c) = 2*g(l,d,k,c) - g(l,c,k,d)
                              Lldkc = 2.0_realk*govov%val(l,d,k,c) - govov%val(l,c,k,d)
                              ! uB(a,d,i,l) = 2*B2(a,i,d,l) - B2(a,l,d,i)
                              uB = 2.0_realk*B2(a,i,d,l) - B2(a,l,d,i)
                              ! tmp(a,i,k,c) = L(a,i,k,c) + fac * sum_{dl} uB(a,i,d,l)*L(l,d,k,c) 
                              tmp(a,i,k,c) = tmp(a,i,k,c) + fac*uB*Lldkc
                           end do
                        end do

                        ! Update:
                        ! rho2(a,b,i,j) += rho2(a,b,i,j) + 0.5 * sum_{ck} uA(b,j,c,k) * tmp(a,i,k,c)
                        do b=1,nvirt
                           do j=1,nocc
                              uA = 2.0_realk*A2(b,j,c,k) - A2(b,k,c,j)
                              rho2CDE(a,i,b,j) = rho2CDE(a,i,b,j) + 0.5_realk*uA*tmp(a,i,k,c)
                           end do
                        end do

                     end do
                  end do


               end do
            end do
            call mem_dealloc(tmp)

         end if Skip2


         ! E2 (E1 and E2)
         ! **************
         ! Scaling of quadratic term (not present for 1^rho)
         if(whattodo==1) fac=0.0_realk
         if(whattodo==2 .or. whattodo==3) fac=1.0_realk

         ! Construct 2-dimensional intermediates
         call mem_alloc(tmpoo,nocc,nocc)
         call mem_alloc(tmpvv,nvirt,nvirt)

         ! tmpoo(k,j) = F(k,j) + sum_{cdl} uB(c,l,d,j) * g(k,d,l,c)
         do j=1,nocc
            do k=1,nocc
               tmpoo(k,j) = foo%val(k,j)

               if(includeterm) then
                  do l=1,nocc
                     do d=1,nvirt
                        do c=1,nvirt
                           uB = 2.0_realk*B2(c,l,d,j) - B2(c,j,d,l)
                           tmpoo(k,j) = tmpoo(k,j) + fac * uB * govov%val(k,d,l,c)
                        end do
                     end do
                  end do
               end if

            end do
         end do

         ! tmpvv(b,c) = F(b,c) - sum_{dkl} uB(b,k,d,l) * g(l,d,k,c)
         do b=1,nvirt
            do c=1,nvirt
               tmpvv(b,c) = fvv%val(b,c)

               if(includeterm) then
                  do l=1,nocc
                     do d=1,nvirt
                        do k=1,nocc
                           uB = 2.0_realk*B2(b,k,d,l) - B2(b,l,d,k)
                           tmpvv(b,c) = tmpvv(b,c) - fac * uB * govov%val(l,d,k,c)
                        end do
                     end do
                  end do
               end if

            end do
         end do

         ! E2.1 (E1)
         do j=1,nocc
            do c=1,nvirt
               do b=1,nvirt
                  do i=1,nocc
                     do a=1,nvirt
                        rho2CDE(a,i,b,j) = rho2CDE(a,i,b,j) + A2(a,i,c,j)*tmpvv(b,c)
                     end do
                  end do
               end do
            end do
         end do

         ! E2.2 (E2)
         do j=1,nocc
            do k=1,nocc
               do b=1,nvirt
                  do i=1,nocc
                     do a=1,nvirt
                        rho2CDE(a,i,b,j) = rho2CDE(a,i,b,j) - A2(a,i,b,k)*tmpoo(k,j)
                     end do
                  end do
               end do
            end do
         end do



         ! Add quadratic E terms with B2 and A2 switched around
         ! ----------------------------------------------------
         Equadratic: if(whattodo==2 .and. includeterm) then
            ! tmpoo(k,j) = sum_{cdl} uA(c,l,d,j) * g(k,d,l,c)
            do j=1,nocc
               do k=1,nocc
                  tmpoo(k,j) = 0.0_realk
                  do l=1,nocc
                     do d=1,nvirt
                        do c=1,nvirt
                           uA = 2.0_realk*A2(c,l,d,j) - A2(c,j,d,l)
                           tmpoo(k,j) = tmpoo(k,j) + fac * uA * govov%val(k,d,l,c)
                        end do
                     end do
                  end do
               end do
            end do

            ! tmpvv(b,c) = - sum_{dkl} uA(b,k,d,l) * g(l,d,k,c)
            do b=1,nvirt
               do c=1,nvirt
                  tmpvv(b,c) = 0.0_realk

                  do l=1,nocc
                     do d=1,nvirt
                        do k=1,nocc
                           uA = 2.0_realk*A2(b,k,d,l) - A2(b,l,d,k)
                           tmpvv(b,c) = tmpvv(b,c) - fac * uA * govov%val(l,d,k,c)
                        end do
                     end do
                  end do
               end do
            end do

            ! E2.1 (E1)
            do j=1,nocc
               do c=1,nvirt
                  do b=1,nvirt
                     do i=1,nocc
                        do a=1,nvirt
                           rho2CDE(a,i,b,j) = rho2CDE(a,i,b,j) + B2(a,i,c,j)*tmpvv(b,c)
                        end do
                     end do
                  end do
               end do
            end do

            ! E2.2 (E2)
            do j=1,nocc
               do k=1,nocc
                  do b=1,nvirt
                     do i=1,nocc
                        do a=1,nvirt
                           rho2CDE(a,i,b,j) = rho2CDE(a,i,b,j) - B2(a,i,b,k)*tmpoo(k,j)
                        end do
                     end do
                  end do
               end do
            end do

         end if Equadratic


         ! Symmetrize C, D, and E terms and add to A and B terms
         ! *****************************************************
         do j=1,nocc
            do b=1,nvirt
               do i=1,nocc
                  do a=1,nvirt
                     call tensor_upd_elm(rho2,[a,i,b,j],rho2CDE(a,i,b,j) + rho2CDE(b,j,a,i))
                  end do
               end do
            end do
         end do
         call mem_dealloc(rho2CDE)
         call mem_dealloc(tmpoo)
         call mem_dealloc(tmpvv)

      end if CalculateTerms


      ! Add contribution to get LW1 model
      if(DECinfo%ccModel==MODEL_MP2 .and. whattodo==1 .and. DECinfo%ccresp%LW1) then
         call add_lw1_contribution(nbasis,mylsitem,xo,&
              & yv,t2,R1,R2,rho1,rho2,.true.)
      end if


      ! Clean up
      call array4_free(gvvov)
      call array4_free(gooov)
      call array4_free(gvovo)
      call array4_free(gvvvv)
      call array4_free(goooo)
      call array4_free(govov)
      call array4_free(goovv)
      call array4_free(gvoov)
      call array2_free(foo)
      call array2_free(fov)
      call array2_free(fvo)
      call array2_free(fvv)
      nullify(A2)
      nullify(B2)


    end subroutine jacobian_rhtr_workhorse


    !> \brief Calculate integrals for jacobian_rhtr_workhorse.
    !> \author Kasper Kristensen
    !> \date June 2015
    subroutine jacobian_rhtr_workhorse_integrals(mylsitem,xo_tensor,xv_tensor,yo_tensor,&
         & yv_tensor,R1_tensor,gvvov,gooov,gvovo,gvvvv,goooo,govov,goovv,gvoov, &
         & fvo,fov,fvv,foo,whattodo)
      implicit none
      !> LS item structure
      type(lsitem), intent(inout) :: MyLsItem      
      !> Particle (x) and hole (y) transformation matrices for occ (dimension nbasis,nocc)
      !> and virt (dimension nbasis,nvirt) transformations
      type(tensor),intent(in) :: xo_tensor,xv_tensor,yo_tensor,yv_tensor
      !> Singles (R1) component of trial vector
      type(tensor),intent(in) :: R1_tensor
      !> Two-electron integrals in obvious notation (e.g. gvvov = (a b | i c) integrals)
      !> These are allocated inside this subroutine!
      type(array4),intent(inout) :: gvvov,gooov,gvovo,gvvvv,goooo,govov,goovv,gvoov
      !> Fock matrix elements in MO basis, e.g. fvo = < a | F | i >,
      !> using either T1-transformed integrals or trial-T1 transformed integrals (see below).
      !> These are allocated inside this subroutine!
      type(array2),intent(inout) :: fvo,fov,fvv,foo
      !> What to do? See jacobian_rhtr_workhorse.
      !> whattodo=1: Use trial-T1 transformed integrals 
      !>             (Hamiltonian is Eq. 45 in JCP 105, 6921 (1996))
      !> whattodo=2: Use T1-transformed integrals
      !> whattodo=3: Use T1-transformed integrals
      integer,intent(in) :: whattodo
      type(array2) :: xo,xv,yo,yv,fao,Dt1,hao,hoo,hvo,hov,hvv,xoR,xvR,yoR,yvR,R1
      type(array4) :: gao,gvooo
      integer :: nbasis,nocc,nvirt,i,j,a,b,k
      integer,dimension(2) :: bo,bv,bb,oo,ov,vo,vv
      real(realk) :: s

      ! Dimensions
      nbasis = tensor_get_dims_idx(xo_tensor,1)
      nocc   = tensor_get_dims_idx(xo_tensor,2)
      nvirt  = tensor_get_dims_idx(xv_tensor,2)
      bo(1) = nbasis; bo(2) = nocc
      bv(1) = nbasis; bv(2) = nvirt
      bb(1) = nbasis; bb(2)=nbasis
      oo(1)=nocc; oo(2)=nocc
      ov(1)=nocc; ov(2)=nvirt
      vo(1)=nvirt; vo(2)=nocc
      vv(1)=nvirt; vv(2)=nvirt

      ! Transformation matrices in array2 format
      xo = array2_init_data(bo,xo_tensor%p%p)
      xv = array2_init_data(bv,xv_tensor%p%p)
      yo = array2_init_data(bo,yo_tensor%p%p)
      yv = array2_init_data(bv,yv_tensor%p%p)
      R1 = array2_init_data(vo,R1_tensor%p%p)

      ! Calculate full AO integrals
      call get_full_eri(mylsitem,nbasis,gao)

      ! Get MO integrals
      ! ****************
      ResidualT1_twoel: if(whattodo==1) then  ! Residual-T1 transformed integrals

         ! See Eq. 47 in JCP 105, 6921 (1996) for two-electron trial-T1 transformed integrals

         ! Residual-transformed coefficient matrices (Eqs. 49 and 50 in JCP 105, 6921 (1996))
         xoR = array2_init(bo)   ! zero, see Eqs. 49-51 in JCP 105, 6921 (1996) 
         xvR = array2_init(bv)
         yoR = array2_init(bo)   
         yvR = array2_init(bv)   ! zero, see Eqs. 49-51 in JCP 105, 6921 (1996) 
         call array2_matmul(xo,R1,xvR,'N','T',-1.0_realk,0.0_realk)
         call array2_matmul(yv,R1,yoR,'N','N',1.0_realk,0.0_realk)

         ! Calculate integrals according to Eq. 47 in JCP 105, 6921 (1996)
         call two_electron_trial_T1_integrals(gao,xv,yv,xo,yv,xvR,yvR,xoR,yvR,gvvov)
         call two_electron_trial_T1_integrals(gao,xo,yo,xo,yv,xoR,yoR,xoR,yvR,gooov)
         call two_electron_trial_T1_integrals(gao,xv,yo,xv,yo,xvR,yoR,xvR,yoR,gvovo)
         call two_electron_trial_T1_integrals(gao,xv,yv,xv,yv,xvR,yvR,xvR,yvR,gvvvv)
         call two_electron_trial_T1_integrals(gao,xo,yo,xo,yo,xoR,yoR,xoR,yoR,goooo)
         call two_electron_trial_T1_integrals(gao,xo,yv,xo,yv,xoR,yvR,xoR,yvR,govov)
         call two_electron_trial_T1_integrals(gao,xo,yo,xv,yv,xoR,yoR,xvR,yvR,goovv)
         call two_electron_trial_T1_integrals(gao,xv,yo,xo,yv,xvR,yoR,xoR,yvR,gvoov)
         call two_electron_trial_T1_integrals(gao,xv,yo,xo,yo,xvR,yoR,xoR,yoR,gvooo)


      else ! T1-transformed integrals

         gvvov = get_gmo_simple(gao,xv,yv,xo,yv)
         gooov = get_gmo_simple(gao,xo,yo,xo,yv)
         gvovo = get_gmo_simple(gao,xv,yo,xv,yo)
         gvvvv = get_gmo_simple(gao,xv,yv,xv,yv)
         goooo = get_gmo_simple(gao,xo,yo,xo,yo)
         govov = get_gmo_simple(gao,xo,yv,xo,yv)
         goovv = get_gmo_simple(gao,xo,yo,xv,yv)
         gvoov = get_gmo_simple(gao,xv,yo,xo,yv)
         gvooo = get_gmo_simple(gao,xv,yo,xo,yo)

      end if ResidualT1_twoel

      call array4_free(gao)


      ! Fock matrix
      ! ***********

      ! One-electron contribution
      hao = array2_init(bb)
      call ii_get_h1_mixed_full(DECinfo%output,DECinfo%output,MyLsItem%setting,&
           & hao%val,nbasis,nbasis,AORdefault,AORdefault)

      ResidualT1_oneel: if(whattodo==1) then  ! Residual-T1 transformed integrals
         call one_electron_trial_T1_integrals(hao,xo,yo,xoR,yoR,hoo)
         call one_electron_trial_T1_integrals(hao,xo,yv,xoR,yvR,hov)
         call one_electron_trial_T1_integrals(hao,xv,yo,xvR,yoR,hvo)
         call one_electron_trial_T1_integrals(hao,xv,yv,xvR,yvR,hvv)
      else
         hoo = array2_similarity_transformation(xo,hao,yo,oo)
         hov = array2_similarity_transformation(xo,hao,yv,ov)
         hvo = array2_similarity_transformation(xv,hao,yo,vo)
         hvv = array2_similarity_transformation(xv,hao,yv,vv)
      end if ResidualT1_oneel

      ! Occ-occ Fock matrix
      s = 2.0_realk
      foo = array2_init(oo,hoo%val)
      do j=1,nocc
         do i=1,nocc
            do k=1,nocc
               foo%val(i,j) = foo%val(i,j) + (s*goooo%val(i,j,k,k) - goooo%val(i,k,k,j))
            end do
         end do
      end do

      ! Occ-virt Fock matrix
      fov = array2_init(ov,hov%val)
      do a=1,nvirt
         do i=1,nocc
            do k=1,nocc
               fov%val(i,a) = fov%val(i,a) + (s*gooov%val(k,k,i,a) - gooov%val(i,k,k,a))
            end do
         end do
      end do

      ! Virt-occ Fock matrix
      fvo = array2_init(vo,hvo%val)
      do i=1,nocc
         do a=1,nvirt
            do k=1,nocc
               fvo%val(a,i) = fvo%val(a,i) + (s*gvooo%val(a,i,k,k) - gvooo%val(a,k,k,i))
            end do
         end do
      end do

      ! Virt-virt Fock matrix
      fvv = array2_init(vv,hvv%val)
      do b=1,nvirt
         do a=1,nvirt
            do k=1,nocc
               fvv%val(a,b) = fvv%val(a,b) + (s*goovv%val(k,k,a,b) - gvoov%val(a,k,k,b))
            end do
         end do
      end do

      call array2_free(hao)
      call array2_free(hoo)
      call array2_free(hov)
      call array2_free(hvo)
      call array2_free(hvv)
      if(whattodo==1) then  ! Residual-T1 transformed integrals
         call array2_free(xoR)
         call array2_free(xvR)
         call array2_free(yoR)
         call array2_free(yvR)
      end if


!!$         ! Fock matrix from T1-transformed density (not needed now but keep it commented out)
!!$
!!$         ! T1-transformed density: 
!!$         ! Dt1(rho,sigma) = sum_i Y_{rho i} X_{sigma i}
!!$         ! (some might say that this is the transposed of the T1-transposed density matrix,
!!$         !  however, this convention is chosen in accordance with the way Fock matrices
!!$         !  are built for nonsymmetric density matrices)
!!$         Dt1 = array2_init(bb)
!!$         call array2_matmul(yo,xo,Dt1,'N','T',1.0_realk,0.0_realk)
!!$         ! T1-transformed Fock matrix in AO basis
!!$         fao = array2_init(bb)
!!$         call dec_fock_transformation_fortran_array(nbasis,fao%val,Dt1%val,MyLsitem,.false.,incl_h=.true.)
!!$
!!$         ! T1-transformed Fock matrix in MO basis partioned into the four blocks
!!$         foo = array2_similarity_transformation(xo,fao,yo,oo)
!!$         fov = array2_similarity_transformation(xo,fao,yv,ov)
!!$         fvo = array2_similarity_transformation(xv,fao,yo,vo)
!!$         fvv = array2_similarity_transformation(xv,fao,yv,vv)
!!$
!!$         call array2_free(Dt1)
!!$         call array2_free(fao)


      ! Clean up
      call array2_free(xo)
      call array2_free(xv)
      call array2_free(yo)
      call array2_free(yv)
      call array2_free(R1)
      call array4_free(gvooo)

    end subroutine jacobian_rhtr_workhorse_integrals


    !> \brief Calculate two-electron trial-T1 transformed integrals, 
    !>        see Eq. 47 in JCP 105, 6921 (1996):
    !>
    !> g(p,q,r,s) = g1(p',q,r,s) + g2(p,q',r,s) + g3(p,q,r',s) + g4(p,q,r,s') 
    !>
    !> where primed index "n" is transformed with the znR transformation matrix,
    !> while the nonprimed indices are transformed with the z1,z2,z3,z4 input matrices.
    !>
    !> \author Kasper Kristensen
    !> \date June 2015
    subroutine two_electron_trial_T1_integrals(gao,z1,z2,z3,z4,z1R,z2R,z3R,z4R,g)

      implicit none
      !> Two-electron integrals in AO basis (not modified although intent(inout))
      type(array4),intent(inout) :: gao
      !> Transformation matrices as described above
      type(array2),intent(in) :: z1,z2,z3,z4,z1R,z2R,z3R,z4R
      !> Output two-electron integrals as described above
      !> Note: Also initialized here!
      type(array4),intent(inout) :: g
      type(array4) :: g1,g2,g3,g4
      integer :: i,j,k,l
      logical :: somethingwrong


      ! Sanity check
      somethingwrong=.false.
      if(z1%dims(1)/=z1R%dims(1) .or. z1%dims(2)/=z1R%dims(2)) somethingwrong=.true.
      if(z2%dims(1)/=z2R%dims(1) .or. z2%dims(2)/=z2R%dims(2)) somethingwrong=.true.
      if(z3%dims(1)/=z3R%dims(1) .or. z3%dims(2)/=z3R%dims(2)) somethingwrong=.true.
      if(z4%dims(1)/=z4R%dims(1) .or. z4%dims(2)/=z4R%dims(2)) somethingwrong=.true.
      if(somethingwrong) then
         call lsquit('two_electron_trial_T1_integrals: dimension mismatch!',-1)
      end if

      ! Calculate g1,g2,g3,g4 as described above
      g1 = get_gmo_simple(gao,z1R,z2,z3,z4)
      g2 = get_gmo_simple(gao,z1,z2R,z3,z4)
      g3 = get_gmo_simple(gao,z1,z2,z3R,z4)
      g4 = get_gmo_simple(gao,z1,z2,z3,z4R)


      ! Add up contributions to construct final two-electron integrals
      g = array4_init([z1%dims(2),z2%dims(2),z3%dims(2),z4%dims(2)])
      do l=1,z4%dims(2)
         do k=1,z3%dims(2)
            do j=1,z2%dims(2)
               do i=1,z1%dims(2)
                  g%val(i,j,k,l) = g1%val(i,j,k,l) + g2%val(i,j,k,l) + &
                       & g3%val(i,j,k,l) + g4%val(i,j,k,l)
               end do
            end do
         end do
      end do
      call array4_free(g1)
      call array4_free(g2)
      call array4_free(g3)
      call array4_free(g4)

    end subroutine two_electron_trial_T1_integrals



    !> \brief Calculate one-electron trial-T1 transformed integrals, 
    !>        see Eq. 46 in JCP 105, 6921 (1996):
    !>
    !> h(p,q) = h1(p',q) + h2(p,q') 
    !>
    !> where primed index "n" is transformed with the znR transformation matrix,
    !> while the nonprimed indices are transformed with the z1 and z2 input matrices.
    !>
    !> \author Kasper Kristensen
    !> \date June 2015
    subroutine one_electron_trial_T1_integrals(hao,z1,z2,z1R,z2R,h)

      implicit none
      !> One-electron integrals in AO basis (not modified although intent(inout))
      type(array2),intent(inout) :: hao
      !> Transformation matrices as described above (not modified although intent(inout))
      type(array2),intent(inout) :: z1,z2,z1R,z2R
      !> Output one-electron integrals as described above
      !> Note: Also initialized here!
      type(array2),intent(inout) :: h
      type(array2) :: h1,h2
      integer :: i,j
      logical :: somethingwrong


      ! Sanity check
      somethingwrong=.false.
      if(z1%dims(1)/=z1R%dims(1) .or. z1%dims(2)/=z1R%dims(2)) somethingwrong=.true.
      if(z2%dims(1)/=z2R%dims(1) .or. z2%dims(2)/=z2R%dims(2)) somethingwrong=.true.
      if(somethingwrong) then
         call lsquit('one_electron_trial_T1_integrals: dimension mismatch!',-1)
      end if

      ! Calculate h1 and h2 as described above
      h1 = array2_similarity_transformation(z1R,hao,z2,[z1%dims(2),z2%dims(2)])
      h2 = array2_similarity_transformation(z1,hao,z2R,[z1%dims(2),z2%dims(2)])

      ! Add up contributions to construct final one-electron integrals
      h = array2_add(h1,h2)

      call array2_free(h1)
      call array2_free(h2)

    end subroutine one_electron_trial_T1_integrals


    !> \brief Noddy code implementation of Davidson eigenvalue solver (J. Comp. Phys. 17, 87 (1975))
    !> for Jacobian eigenvalue problem to get CCSD and CC2 excitation energies.
    !> \author Kasper Kristensen, Pablo Baudin
    !> \date June 2015
    subroutine cc_response_solver(ccmodel,nb,no,nv,fAO,Co_l,Cv_l,mylsitem,t1orig,t2,aibj,frag,mol)
      implicit none
      !> coupled cluster model
      integer, intent(in) :: ccmodel
      !> Number of atomic/occupied/virtual orbitals
      integer,intent(in) :: nb,no,nv
      !> Fock matrix in AO basis
      real(realk),intent(in) :: fAO(nb,nb)
      !> LS item structure
      type(lsitem), intent(inout) :: MyLsItem
      !> Occupied and virtual MO coefficients
      !> (in practice these are intent(in))
      real(realk),intent(inout) :: Co_l(nb,no),Cv_l(nb,nv)
      !> Singles and doubles amplitudes
      !> (effectively intent(in) but need to be intent(inout) for practical purposes)
      type(tensor),intent(inout) :: t1orig,t2
      !> Two-electron integrals (ai|bj) stored as (a,i,b,j) (NO T1-transformation!)
      type(tensor),intent(inout) :: aibj
      !> DEC/LoFEx fragment
      type(decfrag), intent(in), optional :: frag
      !> Full molecule info
      type(fullmolecule), intent(in), optional :: mol

      !> number of excitation energies required
      integer :: nexc
      !> Initial dimension of subspace
      integer :: subdim
      !> excitation energies
      real(realk), pointer :: eival(:)
      !> part of singles in excitation vector
      real(realk), pointer :: singlescomp(:)

      integer :: p,i,j,iter,pl,maxnumeival
      type(tensor), pointer :: b1(:), b2(:), bopt1(:), b1_prev(:)
      type(tensor) :: bopt2,xv,yo,t1fock,Co,Cv,Uo,Uv,t1,iajb
      real(realk) :: overlap,sc
      real(realk),pointer :: foo(:,:),fvv(:,:),eocc(:),evir(:),dummy(:)
      logical,pointer :: conv(:),singleex(:)
      logical :: allconv, use_singles, use_doubles
      logical :: read_file, non_linear
      integer(tensor_standard_int) :: type1,type2,aibj_type
      logical :: local,bg
      integer :: os,vs
      ! For timings
      real(realk) :: dtw, ttot
      character(80) :: tlabel

      ! Start clock for initialization
      call time_start_phase(PHASE_INIT,twall=ttot)

      ! Background buffering and local argument
      bg = mem_is_background_buf_init()
      local = set_default_local_argument()

      ! MODIFY FOR NEW MODEL
      ! Use singles/doubles?
      select case (ccmodel)
      case(MODEL_RICCS)
         non_linear = .false.
         use_doubles = .false.
      case(MODEL_RICC2)
         non_linear = .true.
         use_doubles = .false.
      case default
         non_linear = .false.
         use_doubles = .true.
      end select
      use_singles = DECinfo%use_singles


      ! Convert input t1 to desired tensor type
      ! ---------------------------------------
      call tensor_minit(t1,[nv,no],local=local,Ttype=TT_DenseReplicatedTensor,bg=bg,label='t1_rsp')
      if ((.not. use_singles).or.(ccmodel==MODEL_RICCS)) then
         !FIXME: If the model does not use singles, we simply initialize the singles
         ! are and set the singles to zero
         call tensor_zero(t1)
      else
         ! Copy data to have t1 in the desired tensor format
         call tensor_cp_data(t1orig,t1)
      end if
      call tensor_sync_replicated_wrap(local,t1) 

      ! Tensor types to use for singles and doubles
      type1=tensor_get_type(t1)

      if(use_doubles) then
         type2=tensor_get_type(t2)
         os = tensor_get_tdim_idx(t2,4)
         vs = tensor_get_tdim_idx(t2,1)
      end if


      ! Convert input integrals to desired type: (a,i,b,j) --> (i,a,j,b)
      ! ----------------------------------------------------------------
      if(use_doubles) then
         aibj_type = tensor_get_type(aibj)
         call tensor_minit(iajb, [no,nv,no,nv], local=local, Ttype=type2, tdim=[os,vs,os,vs], bg=bg )
         ! Reorder (a,i,b,j) --> (i,a,j,b)
         call tensor_cp_data(aibj, iajb, order = [2,1,4,3])
         call tensor_free(aibj)   ! avoid storing the same data twice (reset at the end)
      end if


      ! print level
      pl = DECinfo%PL


      ! Sanity checks
      ! -------------
      if(DECinfo%ccresp%SinglesEW1 .and. DECinfo%ccresp%Lhtr) then
         call lsquit('Second-order singles approximation not implemented for &
              & Jacobian left-hand transformation!',-1)
      end if


      ! Move to pseudo-canonical basis and get orbital energies
      ! -------------------------------------------------------
      call mem_alloc(foo,no,no)
      call mem_alloc(fvv,nv,nv)
      call dec_simple_basis_transform1(nb,no,Co_l,fAO,foo)
      call dec_simple_basis_transform1(nb,nv,Cv_l,fAO,fvv)
      call mem_alloc(eocc,no)
      call mem_alloc(evir,nv)
      call tensor_minit(Co,[nb,no],local=local,Ttype=type1,bg=bg,label='Co_rsp')
      call tensor_minit(Cv,[nb,nv],local=local,Ttype=type1,bg=bg,label='Cv_rsp')

      if (DECinfo%use_canonical) then
         call tensor_convert( Co_l, Co )
         call tensor_convert( Cv_l, Cv )
         do i=1,no
            eocc(i) = foo(i,i)
         end do
         do i=1,nv
            evir(i) = fvv(i,i)
         end do
      else

         call tensor_minit( Uo,[no,no],local=local,Ttype=type1,bg=bg,label='Uo_rsp')
         call tensor_minit( Uv,[nv,nv],local=local,Ttype=type1,bg=bg,label='Uo_rsp')
         call get_canonical_integral_transformation_matrices(no,nv,nb,foo,fvv,Co_l,Cv_l, &
              & Co%p%p,Cv%p%p,Uo%p%p,Uv%p%p,eocc,evir)

         ! Sync transformation matrices
         call tensor_sync_replicated_wrap(local,Uo) 
         call tensor_sync_replicated_wrap(local,Uv)
         call tensor_sync_replicated_wrap(local,Co) 
         call tensor_sync_replicated_wrap(local,Cv)

         ! Transform amplitudes to canonical basis
         call tensor_transform_basis([Uo,Uv],2,[t1], [[2,1]],[[1,1]], 2, 1)
         if (use_doubles) call tensor_transform_basis([Uo,Uv],2,[t2], [[2,1,2,1]],[[1,1,1,1]], 4, 1)
         call tensor_sync_replicated_wrap(local,t1) 

         if (use_doubles) call tensor_transform_basis([Uo,Uv],2,[iajb], [[1,2,1,2]],[[1,1,1,1]], 4, 1)

      end if
      call mem_dealloc(foo)
      call mem_dealloc(fvv)

      ! T1 transformed quantities
      call get_T1_transformed_for_eigenvalue_solver(nb,no,nv,mylsitem,Co%p%p,Cv%p%p,fAO,t1,xv,yo,t1fock)
      ! Sync T1-transformed  matrices
      call tensor_sync_replicated_wrap(local,xv)
      call tensor_sync_replicated_wrap(local,yo) 
      call tensor_sync_replicated_wrap(local,t1fock)


      !********************************************************************************
      !                        INITIALIZATION BEFORE SOLVER LOOP                      !
      !********************************************************************************

      ! Set dimensions needed for the davidson solver
      ! ---------------------------------------------
      call set_cc_davidson_solver_dims(nexc,subdim,no,nv,maxnumeival,use_doubles)

      ! allocate trial vectors and optimized vector here
      ! ------------------------------------------------
      call mem_alloc(bopt1,nexc) ! keep all singles bopt for restart
      do i=1,nexc
         call tensor_minit(bopt1(i),[nv,no],local=local,Ttype=type1,bg=bg,label='bopt1_rsp')
         call tensor_zero(bopt1(i))
      end do
      call mem_alloc(b1,maxnumeival)
      if (use_doubles) then
         call tensor_minit(bopt2,[nv,no,nv,no],local=local, Ttype=type2, tdim=[vs,os,vs,os], bg=bg )
         call mem_alloc(b2,maxnumeival)
      end if
      do i=1,subdim
         call tensor_minit(b1(i),[nv,no],local=local,Ttype=type1,bg=bg,label='b1i_rsp')
         call tensor_zero(b1(i))
         if (use_doubles) then
            call tensor_minit(b2(i),[nv,no,nv,no],local=local, Ttype=type2, tdim=[vs,os,vs,os], bg=bg)
            call tensor_zero(b2(i))
         end if
      end do

      ! set eival arrays to include all trial frequencies
      call mem_alloc(eival,subdim)
      call mem_alloc(singleex,subdim)
      call mem_alloc(singlescomp,nexc)
      eival = 0.0e0_realk


      ! Try reading singles starting guess from file
      ! --------------------------------------------
      call singles_startguess_from_files(subdim,no,nv,nb,b1(1:subdim),eival,Uo,Uv,Co,Cv, &
         & read_file,frag=frag)
      singleex = read_file

      ! If nothing was read then start from orbital energy diff.
      ! --------------------------------------------------------
      if (.not. read_file) then
         if (use_doubles) then
            call cc_response_solver_startguess(nb,mylsitem,Co,xv,yo,Cv,subdim,no,nv,eocc,evir, &
               & b1(1:subdim),b2(1:subdim),eival,singleex,use_doubles)
         else
            call singles_startguess_orbs(nb,subdim,no,nv,eocc,evir,b1(1:subdim),eival)
         end if
      end if
      ! For lofex we use last excitation as starting guess
      ! except for first iter where CCS/TDHF energy is used
      if (DECinfo%do_lofex) eival(1) = DECinfo%lofex%exci


      ! LOFEX ONLY: read previous optimized excitation vectors
      ! ------------------------------------------------------
      if (DECinfo%do_lofex.and.(.not.DECinfo%lofex%track_roots)) then
         call lofex_read_previous_roots(no,nv,nb,b1_prev,Uo,Uv,frag)
      end if


      ! Call solver
      ! -----------
      if (non_linear) then
         call non_linear_davidson_ccsolver(nb,no,nv,maxnumeival,nexc,subdim, &
              & Co,Cv,xv,yo,eocc,evir,t1fock,t1,t2,iajb,b1,b2,bopt1,bopt2,b1_prev, &
              & eival,ccmodel,mylsitem,use_doubles,singleex,pl)
      else
         call standard_davidson_ccsolver(nb,no,nv,maxnumeival,nexc,subdim,Co,Cv,xv,yo, &
              & eocc,evir,t1fock,t1,t2,iajb,b1,b2,bopt1,bopt2,b1_prev,eival,ccmodel,mylsitem, &
              & use_doubles,singleex,pl+1,iter,non_linear=non_linear,singlescomp=singlescomp)
      end if


      ! compute overlap of optimized vector with CCS/TDHF vector for lofex
      if (DECinfo%do_lofex) then
         ! Set reference excitation energy (or optimized for next iter)
         DECinfo%lofex%exci = eival(1)
         call mem_alloc(dummy,nexc)
         call singles_startguess_from_files(nexc,no,nv,nb,b1(1:nexc),dummy,Uo,Uv,Co,Cv, &
              & read_file,job=1,frag=frag)
         call mem_dealloc(dummy)

         ! normalize read vector
         sc = 1.0_realk/tensor_norm(b1(1))
         call tensor_scale(b1(1),sc)

         overlap = dabs(tensor_ddot(bopt1(1),b1(1)))
         DECinfo%lofex%overlap = overlap*overlap

         if (.not.DECinfo%lofex%track_roots) then
            ! free b1_prev
            do i=1,size(b1_prev)
               call tensor_free(b1_prev(i))
            end do
            call mem_dealloc(b1_prev)
         end if

      else

         ! final print of excitation energies
         ! ----------------------------------
         ! MODIFY FOR NEW MODEL
         select case(ccmodel)
         case(MODEL_RICCS,MODEL_RICC2)
            call print_cc_excit(ccmodel,nexc,eival(1:nexc))
         case default
            call print_cc_excit(ccmodel,nexc,eival(1:nexc),singlescomp=singlescomp(1:nexc))
         end select
      end if


      if (DECinfo%lofex%save_ao_vectors) then
         ! write CC vector in AO basis for LoFEx
         call lofex_write_cc_vector_ao(bopt1(1:nexc),nexc,ccmodel,eival(1:nexc),nb,Co,Cv,frag,mol)
      end if


      ! Transform amplitudes back to local basis
      ! ----------------------------------------
      if (.not.DECinfo%use_canonical) then
         call tensor_transform_basis([Uo,Uv],2,[t1], [[2,1]], [[2,2]], 2, 1)
         if (use_doubles) call tensor_transform_basis([Uo,Uv],2,[t2], [[2,1,2,1]], [[2,2,2,2]], 4, 1)
         if (use_doubles) call tensor_transform_basis([Uo,Uv],2,[iajb], [[1,2,1,2]], [[2,2,2,2]], 4, 1)

         if (DECinfo%ccresp%save_vectors) then
            do i=1,nexc
               call tensor_transform_basis([Uo,Uv],2,[bopt1(i)], [[2,1]], [[2,2]], 2, 1)
            end do
         end if
         call tensor_free(Uo)
         call tensor_free(Uv)
      end if


      if (DECinfo%ccresp%save_vectors) then
         ! write singles eigenvectors to disk 
         ! ----------------------------------
         call cc_write_singles_vector(bopt1(1:nexc),nexc,eival(1:nexc),frag,mol)
      end if


      do i=1,nexc
         call tensor_free(bopt1(i))
      end do

      do i=1,subdim
         call tensor_free(b1(i))
         if (use_doubles) then
            call tensor_free(b2(i))
         end if
      end do

      call mem_dealloc(bopt1)
      call mem_dealloc(b1)

      call mem_dealloc(eival)
      call mem_dealloc(eocc)
      call mem_dealloc(evir)
      call mem_dealloc(singleex)
      call mem_dealloc(singlescomp)
      call tensor_free(xv)
      call tensor_free(yo)
      call tensor_free(t1fock)
      call tensor_free(Co)
      call tensor_free(Cv)
      call tensor_free(t1)
      if (use_doubles) then
         call mem_dealloc(b2)
         call tensor_free(bopt2)
         ! Reinitialize (ai|bj) integrals in (a,i,b,j) order
         call tensor_minit(aibj, [nv,no,nv,no], local=local, Ttype=aibj_type,tdim=[vs,os,vs,os],bg=bg)
         call tensor_cp_data(iajb, aibj, order = [2,1,4,3])
         call tensor_free(iajb)
      end if

      if (pl>1) then
         tlabel = "JAC-TIME: Finalization"
         call time_start_phase(PHASE_INIT,dt=dtw,labeldt=tlabel)

         ! get final total time for eigenvalue solver
         tlabel = "JAC-TIME: Total time spend in solver"
         call time_start_phase(PHASE_INIT,ttot=ttot,labelttot=tlabel)
      end if

    end subroutine cc_response_solver

   
    !> \brief  Wrapper to Davidson solver for non linear eigenvalue problems
    !> \author Pablo Baudin
    !> \date   Nov. 2015
    subroutine non_linear_davidson_ccsolver(nb,no,nv,maxnumeival,nexc,subdim, &
            & Co,Cv,xv,yo,eocc,evir,t1fock,t1,t2,iajb,b1,b2,bopt1,bopt2,b1_prev, &
            & eival,ccmodel,mylsitem,use_doubles,singleex,pl)

      implicit none

      !> Number of atomic/occupied/virtual orbitals
      integer,intent(in) :: nb,no,nv
      !> Max size of subspace
      integer, intent(in) :: maxnumeival
      !> Number of requested excitation energies
      integer, intent(in) :: nexc
      !> Size of davidson subspace
      integer, intent(inout) :: subdim
      !> (pseudo)-canonical MO coefficients
      !> (in practice these are intent(in))
      type(tensor), intent(inout) :: Co,Cv
      !> (pseudo)-canonical T1-transformed MO coefficients
      !> (in practice these are intent(in))
      type(tensor), intent(inout) :: yo,xv
      !> (pseudo)-canonical orbital energies
      real(realk), intent(in) :: eocc(no), evir(nv)
      !> T1-transformed AO fock matrix
      type(tensor), intent(in) :: t1fock
      !> Singles and doubles amplitudes
      !> (effectively intent(in) but need to be intent(inout) for practical purposes)
      type(tensor),intent(inout) :: t1,t2
      !> Two-electron integrals (ia|jb) stored as (i,a,j,b) (NO T1-transformation)
      type(tensor),intent(inout) :: iajb
      !> Singles and doubles trial and optimized vectors
      type(tensor),intent(inout) :: b1(maxnumeival), b2(:)
      type(tensor),intent(inout) :: bopt1(nexc), bopt2
      type(tensor),intent(inout) :: b1_prev(:)
      !> Guess (in) and optimized (out) excitation energies
      real(realk), intent(inout) :: eival(subdim)
      !> coupled cluster model
      integer, intent(in) :: ccmodel
      !> LS item structure
      type(lsitem), intent(inout) :: MyLsItem
      !> Does ccmodel use doubles?
      logical, intent(in) :: use_doubles
      !> part of singles in excitation vector
      logical, intent(in) :: singleex(subdim)
      !> print level
      integer, intent(in) :: pl

      real(realk), pointer :: final_eival(:)
      real(realk) :: dif, RefX
      integer :: i, iexc, macroiter, microiter
      logical :: converged


      call mem_alloc(final_eival,nexc)
      final_eival = 0.0e0_realk

      if (subdim/=nexc) call lsquit("non-linear Davidson solver require init subspace&
         & to have dimension nexcit",DECinfo%output)

      ! Print header
      ! ------------
      write(DECinfo%output,'(//,x,a)') '----------------------------'
      write(DECinfo%output,'(x,a)')   '  Coupled-cluster Jacobian  '
      write(DECinfo%output,'(x,a)')   '----------------------------'
      write(DECinfo%output,'(/,x,a,e10.3)') 'Self-consistency threshold = ',DECinfo%ccresp%macroThr
      if (DECinfo%do_lofex) write(DECinfo%output,'(x,a,e10.3)')  'Input excitation energy    = ',eival(1)
      write(DECinfo%output,'(/,x,a)') '### Starting Davidson Macro-iterations'
      write(DECinfo%output,'(x,a)')   '### ----------------------------------'
      write(DECinfo%output,'(x,a)')   '###'
      write(DECinfo%output,'(x,a)')   '### State no.  Macro-it   # Micro-it  delta(freq.)     freq. (a.u.)'
      print '(/,x,a)', '### Starting Davidson Macro-iterations'
      print '(x,a)',   '### ----------------------------------'
      print '(x,a)',   '###'
      print '(x,a)',   '### State no.  Macro-it   # Micro-it  delta(freq.)     freq. (a.u.)'


      ! Loop over excitation energies
      ! -----------------------------
      do iexc=1,nexc

         write(DECinfo%output,'(x,a)') '### ---------------------------------------------------------------'
         print '(x,a)', '### ---------------------------------------------------------------'


         ! Macroiteration loops until self-consistency
         ! -------------------------------------------
         do macroiter=1,DECinfo%ccresp%macro_maxit


            Refx = eival(iexc)

            ! Solve eigenvalue problem for given freq
            ! ---------------------------------------
            call standard_davidson_ccsolver(nb,no,nv,maxnumeival,nexc,subdim, &
               & Co,Cv,xv,yo,eocc,evir,t1fock,t1,t2,iajb,b1,b2,bopt1,bopt2,b1_prev, &
               & eival,ccmodel,mylsitem,use_doubles,singleex,pl,microiter, &
               & non_linear=.true.,Refx=Refx)

            ! check convergence
            ! -----------------
            dif = abs(Refx-eival(iexc))
            write(DECinfo%output,'(x,a,3x,i3,8x,i3,10x,i3,4x,e13.6,5x,f11.8)') &
               & '###',iexc,macroiter,microiter,dif,eival(iexc)
            print '(x,a,3x,i3,8x,i3,10x,i3,4x,e13.6,5x,f11.8)', &
               & '###',iexc,macroiter,microiter,dif,eival(iexc)
            if (dif < DECinfo%ccresp%macrothr) then
               converged = .true.
               exit
            end if

            ! copy optimized vector to trial space
            ! ------------------------------------
            do i=nexc+1,subdim
               call tensor_free(b1(i))
               if (use_doubles) call tensor_free(b2(i))
            end do
            do i=1,nexc
               call tensor_cp_data(bopt1(i),b1(i))
            end do
            subdim = nexc


         end do

         ! Check convergence
         ! -----------------
         if (.not. converged) then
            call lsquit("non_linear_davidson_solver did not converged!",DECinfo%output)
         end if

         final_eival(iexc) = eival(iexc)
      end do

      ! copy back converged eigenvalues to eival
      eival(1:nexc) = final_eival
      call mem_dealloc(final_eival)


    end subroutine non_linear_davidson_ccsolver


    ! Notation and implementation is exactly like p. 91 of J. Comp. Phys. 17, 87 (1975), 
    ! except that we may solve for more than one eigenvalue at the same time.
    ! Also the convergence check is different and simply based on the residual.
    subroutine standard_davidson_ccsolver(nb,no,nv,maxnumeival,k,M,Co,Cv,xv,yo,eocc,evir, &
          & t1fock,t1,t2,iajb,b1,b2,bopt1,bopt2,b1_prev,eival,ccmodel,mylsitem,use_doubles, &
          & singleex,pl,iter,non_linear,singlescomp,refX)

       implicit none

       !> Number of atomic/occupied/virtual orbitals
       integer,intent(in) :: nb,no,nv
       !> Max size of subspace
       integer, intent(in) :: maxnumeival
       !> Number of requested excitation energies
       integer, intent(in) :: k
       !> Size of davidson subspace
       integer, intent(inout) :: M
       !> (pseudo)-canonical MO coefficients
       !> (in practice these are intent(in))
       type(tensor), intent(inout) :: Co,Cv
       !> (pseudo)-canonical T1-transformed MO coefficients
       !> (in practice these are intent(in))
       type(tensor), intent(inout) :: yo,xv
       !> (pseudo)-canonical orbital energies
       real(realk), intent(in) :: eocc(no), evir(nv)
       !> T1-transformed AO fock matrix
       type(tensor), intent(in) :: t1fock
       !> Singles and doubles amplitudes
       !> (effectively intent(in) but need to be intent(inout) for practical purposes)
       type(tensor),intent(inout) :: t1,t2
       !> Two-electron integrals (ia|jb) stored as (i,a,j,b) (NO T1-transformation)
       type(tensor),intent(inout) :: iajb
       !> Singles and doubles trial and optimized vectors
       type(tensor),intent(inout) :: b1(maxnumeival), b2(:)
       type(tensor),intent(inout) :: bopt1(k), bopt2
       !> (lofex only), optimized excitation vector from previous iterations
       type(tensor), intent(in) :: b1_prev(:)
       !> Guess (in) and optimized (out) excitation energies
       real(realk), intent(inout) :: eival(M)
       !> coupled cluster model
       integer, intent(in) :: ccmodel
       !> LS item structure
       type(lsitem), intent(inout) :: MyLsItem
       !> Does ccmodel use doubles?
       logical, intent(in) :: use_doubles
       !> part of singles in excitation vector
       logical, intent(in) :: singleex(M)
       !> print level
       integer, intent(in) :: pl
       !> number of davidson iteration (out)
       integer, intent(inout) :: iter
       !> non linear eigenvalue problem?
       logical, intent(in) :: non_linear
       !> part of singles in excitation vector
       real(realk), intent(inout), optional :: singlescomp(k)
       !> Reference excitation energy for effective Jacobian only
       real(realk), intent(in), optional :: RefX

       real(realk) :: tmp1,tmp2,fac,bTzeta,bnorm,sc
       real(realk) :: overlap,overtmp, thres, check_norm
       real(realk), pointer :: Arbig(:,:),alphaR(:,:),alphaL(:,:),Ar(:,:),alpha(:,:)
       real(realk), pointer :: res(:),lambdaREAL(:), lambdaIMAG(:), Sinv(:,:)
       type(tensor), pointer :: Ab1(:),Ab2(:)
       type(tensor) :: q1,zeta1,q2,zeta2,btmp
       integer :: Mold,p,i,j,ii,oldtarg, newtarg, idx, nprev
       logical, pointer :: conv(:), incl(:)
       logical :: allconv
       integer(tensor_standard_int) :: type1,type2
       logical :: local,bg
       integer :: os,vs

       ! For timings
       real(realk) :: dtw, ttot
       character(80) :: tlabel

       ! Tensor info for singles and doubles
       bg = mem_is_background_buf_init()
       local = set_default_local_argument()
       type1=tensor_get_type(t1)
       if(use_doubles) then 
          type2=tensor_get_type(t2)
          os = tensor_get_tdim_idx(t2,4)
          vs = tensor_get_tdim_idx(t2,1)
       end if

       ! meaninful vector should have norm higher than check_norm
       check_norm = 1.0e-1
       nprev = 0


       if (DECinfo%do_lofex) then
          if (DECinfo%lofex%track_roots) then
             ! keep track of which vector is the target vector in trial space
             newtarg = 1
             oldtarg = newtarg
          else
             nprev = size(b1_prev) ! might be zero
             ! get inverse of the overlap matrix between previous vectors
             call lofex_build_inv_overlap_matrix(nprev,incl,b1_prev,Sinv,check_norm)
          end if
       end if


       ! Sanity check: Orthonormalize trial vectors
       ! ------------------------------------------
       do i=1,M

          if (nprev>0) then
             call lofex_project_out_previous_roots(nprev,incl,b1_prev,Sinv,b1(i),check_norm)
          end if

          ! Normalize b(i)
          if (use_doubles) then
             bnorm = SD_dotproduct(b1(i),b2(i))
             bnorm = sqrt(bnorm)
          else
             bnorm = tensor_norm(b1(i))
          end if

          if (bnorm<check_norm) then
             ! FIXME: we should do something if it happen
             write(DECinfo%output,*) "WARNING: norm of starting guess vector is too small",i
          end if

          sc = 1.0_realk/bnorm
          call tensor_scale(b1(i),sc)
          if (use_doubles) call tensor_scale(b2(i),sc)

          do j=i+1,M
             ! remove component in b(i) direction
             bTzeta = -tensor_ddot(b1(j),b1(i))
             if (use_doubles) bTzeta = bTzeta - tensor_ddot(b2(j),b2(i))
             call tensor_add(b1(j),bTzeta,b1(i))
             if (use_doubles) call tensor_add(b2(j),bTzeta,b2(i))
          end do

       end do
       

       ! Allocate space for residual-related stuff
       ! -----------------------------------------
       call tensor_minit(btmp,[nv,no],local=local,Ttype=type1,bg=bg,label='btmp_rsp')
       call tensor_minit(q1,[nv,no],local=local,Ttype=type1,bg=bg,label='q1_rsp')
       call tensor_minit(zeta1,[nv,no],local=local,Ttype=type1,bg=bg,label='zeta1_rsp')
       if (use_doubles) then
          call tensor_minit(q2,[nv,no,nv,no],local=local, Ttype=type2, tdim=[vs,os,vs,os], bg=bg)
          call tensor_minit(zeta2,[nv,no,nv,no],local=local, Ttype=type2, tdim=[vs,os,vs,os], bg=bg )
       end if
       call mem_alloc(res,k)
       call mem_alloc(conv,k)
       conv=.false.
       allconv=.false.

       call mem_alloc(Ab1,maxnumeival)
       if (use_doubles) then
          call mem_alloc(Ab2,maxnumeival)
       end if
       do i=1,M
          call tensor_minit(Ab1(i),[nv,no],local=local,Ttype=type1,bg=bg,label='Ab1i_rsp')
          call tensor_zero(Ab1(i))
          if (use_doubles) then
             call tensor_minit(Ab2(i),[nv,no,nv,no],local=local, Ttype=type2, tdim=[vs,os,vs,os], bg=bg)
             call tensor_zero(Ab2(i))
          end if
       end do

       ! Set real part of reduced eigenvalue problem to guessed eigenvalues
       call mem_alloc(lambdaREAL,M)
       lambdaREAL = eival
       call mem_alloc(Arbig,maxnumeival,maxnumeival)

       if (pl>1) then
          tlabel = "JAC-TIME: Initialization"
          call time_start_phase(PHASE_INIT,dt=dtw,labeldt=tlabel)
       end if


       ! ***************************************************************************************
       ! *                                MAIN SOLVER ITERATIONS                               *
       ! ***************************************************************************************
       if (pl>0) then
          write(DECinfo%output,'(//,X,a)') 'JAC ********************************************************'
          write(DECinfo%output,'(1X,a)') 'JAC        Information for Jacobian eigenvalue solver       '
          write(DECinfo%output,'(1X,a)') 'JAC        ------------------------------------------       '
          write(DECinfo%output,'(1X,a)') 'JAC '
          write(DECinfo%output,*) 'JAC Number of eigenvalues      ',k
          write(DECinfo%output,*) 'JAC Initial subspace dimension ',M
          write(DECinfo%output,*) 'JAC Maximum subspace dimension ',maxnumeival
          write(DECinfo%output,'(1X,a)') 'JAC '
          write(DECinfo%output,'(1X,a)') 'JAC Start guess for eigenvalues'
          write(DECinfo%output,'(1X,a)') 'JAC ---------------------------'
          do i=1,k
             if(singleex(i)) then
                write(DECinfo%output,'(1X,a,i7,g20.10,1X,a)') 'JAC ',i,lambdaREAL(i), '  (singles ex.)'
             else
                write(DECinfo%output,'(1X,a,i7,g20.10,1X,a)') 'JAC ',i,lambdaREAL(i), '  (doubles ex.)'
             end if
          end do
          write(DECinfo%output,'(1X,a)') 'JAC '
          write(DECinfo%output,'(1X,a)') 'JAC ********************************************************'
          write(DECinfo%output,'(1X,a)') 'JAC'
          write(DECinfo%output,'(1X,a)') 'JAC Jacobian eigenvalue solver'
          write(DECinfo%output,'(1X,a)') 'JAC'
          write(DECinfo%output,'(1X,a)') 'JAC Which   Subspace     Eigenvalue           Residual       Conv?  '
          write(*,'(1X,a)') 'JAC Which   Subspace     Eigenvalue           Residual       Conv?  '

       end if
       if (use_doubles) singlescomp = 0.0_realk
       call mem_dealloc(lambdaREAL)


       Mold=0
       SolverLoop: do iter=1,DECinfo%ccresp%MaxIter

          ! Get linear transformed vectors:
          ! -------------------------------
          ! MODIFY FOR NEW MODEL
          do i=Mold+1,M
             call tensor_sync_replicated_wrap(local,b1(i)) 
             call tensor_sync_replicated_wrap(local,Ab1(i)) 

             if(DECinfo%ccresp%Lhtr) then
                select case (ccmodel)
                case (MODEL_CCSD)
                   call cc_jacobian_lhtr(mylsitem,Co,Cv,Co,xv,yo,Cv,t1fock,&
                      & t1,t2,iajb,b1(i),b2(i),Ab1(i),Ab2(i),iter)
                case (MODEL_RICC2)
                   call get_ricc2_left_transfo(nb,no,nv,eocc,evir,Ab1(i),t1,b1(i),Co%p%p,Cv%p%p, &
                      & xv%p%p,yo%p%p,refX,mylsitem,first=(iter==1),t1fock=t1fock)
                case default
                   print *, "ERROR(eigenvalue solver): Left hand transformation not&
                      & implemented for input cc model",DECinfo%cc_models(ccmodel)
                   call lsquit("eigenvalue solver: Left hand transformation not&
                      & implemented for input cc model",DECinfo%output)
                end select
             else
                select case (ccmodel)
                case (MODEL_CCSD,MODEL_MP2)
                   call cc_jacobian_rhtr(mylsitem,Co,xv,yo,Cv,t1,t2,b1(i),b2(i),Ab1(i),Ab2(i))
                case (MODEL_RICC2)
                   call get_ricc2_right_transfo(nb,no,nv,eocc,evir,Ab1(i),t1,b1(i),Co%p%p,Cv%p%p, &
                      & xv%p%p,yo%p%p,refX,mylsitem,first=(iter==1),t1fock=t1fock)
                case (MODEL_RICCS)
                   call get_riccs_transfo(nb,no,nv,eocc,evir,Ab1(i),b1(i),Co%p%p,Cv%p%p, &
                      & mylsitem,first=(iter==1))
                case default
                   print *, "ERROR(eigenvalue solver): right hand transformation not&
                      & implemented for input cc model",DECinfo%cc_models(ccmodel)
                   call lsquit("eigenvalue solver: right hand transformation not&
                      & implemented for input cc model",DECinfo%output)
                end select
             end if

          end do

          ! Constructed reduced Jacobian
          ! ----------------------------
          Arbig=0.0_realk
          do j=1,M
             do i=1,M
                ! Note that b(i) and Ab(i) both have structures (singles, doubles).
                ! The reduced matrix is the dotproduct <b(i),Ab(j)>,
                ! and it therefore becomes a sum of dot products of the singles
                ! and doubles components
                if(DECinfo%ccresp%Lhtr) then
                   ! For left-hand transformation, Ab is really b^T A where
                   ! b^T is a row vector and A is a matrix. We therefore effectively
                   ! get entry (j,i) of the reduced Jacobian when we calculate b(i) "dot" Ab(j) which is
                   ! really equal to {b^T A}(j) b(i).
                   ! (***)
                   Arbig(j,i) = tensor_ddot(b1(i),Ab1(j))
                   if (use_doubles) Arbig(j,i) = Arbig(j,i) + tensor_ddot(b2(i),Ab2(j))
                else
                   Arbig(i,j) = tensor_ddot(b1(i),Ab1(j))
                   if (use_doubles) Arbig(i,j) = Arbig(i,j) + tensor_ddot(b2(i),Ab2(j))
                end if
             end do
          end do


          ! Copy elements of reduced Jacobian into array having the proper dimensions
          ! -------------------------------------------------------------------------
          call mem_alloc(Ar,M,M)
          do j=1,M
             do i=1,M
                Ar(i,j) = Arbig(i,j)
             end do
          end do


          ! Diagonalize reduced matrix Ar
          ! -----------------------------
          ! A alphaR = lambda alphaR
          ! alphaL A = alphaL lambda
          ! lambda is a diagonal matrix with eigenvalues on the diagonal
          ! 
          ! Note: We only consider real part of lambda! Imaginary part is simply removed
          ! but a warning is issued if the imaginary part is sizable.
          call mem_alloc(alphaR,M,M)
          call mem_alloc(alphaL,M,M)
          call mem_alloc(lambdaREAL,M)
          call mem_alloc(lambdaIMAG,M)
          call solve_nonsymmetric_eigenvalue_problem_unitoverlap(M,Ar,lambdaREAL,&
             & lambdaIMAG,alphaR,alphaL)
          call mem_dealloc(Ar)

          ! Any imaginary eigenvalue component? Print a warning if this is the case.
          call cc_eigenvalue_check(k,M,lambdaREAL,lambdaIMAG)


          ! NOTE: In general, for the Jacobian A we have:
          !
          ! A R = lambda A R 
          ! L A = lambda L A
          !
          ! where A is a matrix, R/L is the right/left column/row eigenvector for eigenvalue lambda. 
          ! For left/right eigenvectors, we need to work with left/right eigenvalues.
          call mem_alloc(alpha,M,M)
          do j=1,M
             do i=1,M
                if(DECinfo%ccresp%Lhtr) then
                   alpha(i,j) = alphaL(i,j)
                else
                   alpha(i,j) = alphaR(i,j)
                end if
             end do
          end do
          call mem_dealloc(alphaR)
          call mem_dealloc(alphaL)


          ! Subspace didn't increase probably because linear dependencies
          ! (quiting)
          if (Mold==M) exit SolverLoop
          ! Save current subspace dimension
          Mold = M

          if (pl>1) then
             write(tlabel,'(a,i3)') "JAC-TIME: Solve reduce eigenvalue problem | it:",iter
             call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
          end if


          ! Calculate singles optimal eigenvectors 
          ! --------------------------------------
          if (DECinfo%do_lofex.and.DECinfo%lofex%track_roots) then
             overlap = 0.0e0_realk
             boptlofex: do p=1,M

                ! only one bopt1 should be allocated with lofex
                call tensor_zero(btmp)
                ! bopt = sum_i^M alpha(i,p) b(i) 
                do i=1,Mold
                   call tensor_add(btmp,alpha(i,p),b1(i))
                end do

                ! calculate overlap with target vector to check for root flipping
                ! Normalize bopt1
                sc = 1.0_realk/tensor_norm(btmp)
                call tensor_scale(btmp,sc)
                overtmp = dabs(tensor_ddot(btmp,b1(1)))
                overtmp = overtmp*overtmp

                if (overtmp > overlap) then
                   overlap = overtmp
                   newtarg = p
                   call tensor_cp_data(btmp,bopt1(1))
                end if
             end do boptlofex

             ! check for root flipping
             if (newtarg/=oldtarg) then
                print *, "Root flipping in davidson solver, new/old&
                   & target state",newtarg,oldtarg
                oldtarg = newtarg
             end if
          else
             bopt: do p=1,k

                call tensor_zero(bopt1(p))
                ! bopt = sum_i^M alpha(i,p) b(i) 
                do i=1,Mold
                   call tensor_add(bopt1(p),alpha(i,p),b1(i))
                end do

             end do bopt
          end if




          ! Residual, preconditioning and new trial vectors
          ! -----------------------------------------------
          ! Note. Here we check for k residuals (p=1,k), while in J. Comp. Phys. 17, 87 (1975)
          ! only the k'th eigenvalue is considered.
          ExcitationEnergyLoop: do p=1,k


             ! for lofex compute residual and new directions only for
             ! the target eigenvalue (newtarg). But index p is still used 
             ! for quantities of dimension k (i.e. one for lofex)
             idx = p
             if (DECinfo%do_lofex.and.DECinfo%lofex%track_roots) idx = newtarg


             ! Residual q:
             ! '''''''''''
             ! q = A bopt - eival bopt
             ! 
             ! Residual contains two components: singles (q1) and doubles (q2)
             ! 
             call tensor_zero(q1)
             if (use_doubles) then
                call tensor_zero(q2)
                call tensor_zero(bopt2)
             end if

             do i=1,Mold
                ! Update A bopt part
                call tensor_add(q1,alpha(i,idx),Ab1(i))
                if (use_doubles) then 
                   call tensor_add(q2,alpha(i,idx),Ab2(i))
                   call tensor_add(bopt2,alpha(i,idx),b2(i))
                end if
             end do


             ! Residual: A bopt - eival bopt  
             ! q = q + fac * bopt
             fac = - lambdaREAL(idx)
             call tensor_add(q1,fac,bopt1(p))
             if (use_doubles) then
                call tensor_add(q2,fac,bopt2)

                ! Singles component of optimal vector: |bopt1| / |bopt|
                tmp1 = tensor_norm(bopt1(p))**2.0_realk
                tmp2 = SD_dotproduct(bopt1(p),bopt2)
                singlescomp(p) = (sqrt(tmp1) / sqrt(tmp2) )*100.0_realk
             end if

             ! project out previous roots from residual
             if (nprev>0) then
                call lofex_project_out_previous_roots(nprev,incl,b1_prev,Sinv,q1,check_norm)
             end if

             ! Residual norm
             if (use_doubles) then
                res(p) = SD_dotproduct(q1,q2)
                res(p) = sqrt(res(p))
             else
                res(p) = tensor_norm(q1)
             end if


             ! Check for convergence
             thres = DECinfo%ccresp%Thres
             if (non_linear) thres = max(thres,abs(RefX-lambdaREAL(idx)))
             conv(p) = (res(p)<thres) 
             if (pl>0) then
                write(*,'(1X,a,i6,2X,i6,4X,g18.8,1X,g18.8,3X,L2)') &
                   & 'JAC',idx,M,lambdaREAL(idx),res(p),conv(p)
                write(DECinfo%output,'(1X,a,i6,2X,i6,4X,g18.8,1X,g18.8,3X,L2)') &
                   & 'JAC',idx,M,lambdaREAL(idx),res(p),conv(p)
             end if
             eival(p) = lambdaREAL(idx)

             if(conv(p)) then
                ! Do not include new vectors for eigenvalue p if it is already converged
                cycle ExcitationEnergyLoop
             else
                ! Update M
                M=M+1
                !FIXME: implement restart with optimal vectors
                if (M>maxnumeival) call lsquit("cc_eigenvalue_solver:: Jacobian dim &
                   &dimension is too large",DECinfo%output)
             end if

             ! Sanity check for dimensions
             if(M > maxnumeival) then
                call lsquit('cc_eigenvalue_solver: M is too large! Not possible to &
                &extend subspace!',DECinfo%output)
             end if

             ! Preconditioning
             if(DECinfo%ccresp%Precond) then
                call precondition_jacobian_residual(no,nv,eocc,evir,lambdaREAL(idx), &
                   & q1,q2,zeta1,zeta2,use_doubles)
             else
                ! Simply copy elements
                call tensor_cp_data(q1,zeta1)
                if (use_doubles) call tensor_cp_data(q2,zeta2)
             end if


             ! Component of precondioned residual orthogonal to current trial vectors:
             !
             ! b(M) = [ 1 - sum_{i=1}^{M-1} b(i) b(i)^T ] zeta
             !
             call tensor_minit(b1(M),[nv,no],local=local,Ttype=type1,bg=bg,label='b1M_rsp')
             call tensor_zero(b1(M))
             ! b(M) = zeta
             call tensor_add(b1(M),1.0_realk,zeta1)
             if (use_doubles) then
                call tensor_minit(b2(M),[nv,no,nv,no],local=local, Ttype=type2, tdim=[vs,os,vs,os], bg=bg)
                call tensor_zero(b2(M))
                ! b(M) = zeta
                call tensor_add(b2(M),1.0_realk,zeta2)
             end if


             ! Make sure that new direction M is orthonormal to trial space
             ortho2: do j=1,100
                do i=1,M-1
                   ! b(i)^T zeta  (just a number when b(i) and zeta are considered as vectors)
                   bTzeta = -tensor_ddot(b1(i),b1(M))
                   if (use_doubles) bTzeta = bTzeta - tensor_ddot(b2(i),b2(M))
                   ! b(M) += - b(i) { b(i)^T zeta }
                   call tensor_add(b1(M),bTzeta,b1(i))
                   if (use_doubles) call tensor_add(b2(M),bTzeta,b2(i))
                end do

                if (nprev>0) then
                   call lofex_project_out_previous_roots(nprev,incl,b1_prev,Sinv,b1(M),check_norm)
                end if

                ! Normalize b(M)
                if (use_doubles) then
                   bnorm = sqrt(SD_dotproduct(b1(M),b2(M)))
                else
                   bnorm = tensor_norm(b1(M))
                end if

                sc = 1.0_realk/bnorm
                call tensor_scale(b1(M),sc)
                if (use_doubles) call tensor_scale(b2(M),sc)

                if (bnorm>check_norm) exit ortho2
             end do ortho2

             ! check that orthonormalization converged
             ! and remove direction if not
             if (bnorm<check_norm) then
                ! FIXME: restart from optimal vector if this happen
                write(DECinfo%output,*) "WARNING: new direction is basically &
                   &noise and will not be considered"
                print *, "WARNING: new direction is basically &
                   &noise and will not be considered"
                call tensor_free(b1(M))
                if (use_doubles) call tensor_free(b2(M))
                M = M-1
                cycle ExcitationEnergyLoop
             end if


             if (pl>1) then
                write(tlabel,'(a,i3,a,i3)') "JAC-TIME: residual part | it:",iter," | exc:",idx
                call time_start_phase(PHASE_WORK,dt=dtw,labeldt=tlabel)
             end if

             ! Form Ab(M)
             call tensor_minit(Ab1(M),[nv,no],local=local,Ttype=type1,bg=bg,label='Ab1M_rsp')
             call tensor_zero(Ab1(M))
             if (use_doubles)then
                call tensor_minit(Ab2(M),[nv,no,nv,no],local=local, Ttype=type2, tdim=[vs,os,vs,os], bg=bg)
                call tensor_zero(Ab2(M))
             endif


          end do ExcitationEnergyLoop

          ! Free stuff
          call mem_dealloc(alpha)
          call mem_dealloc(lambdaREAL)
          call mem_dealloc(lambdaIMAG)


          ! Are all eigenvalues converged?
          allconv = all(conv)

          if(allconv) then
             exit SolverLoop
          end if

       end do SolverLoop


       if(.not. allconv) then
          call lsquit('Jacobian eigenvalue solver did not converge!',-1)
       end if


       ! deallocate stuff
       ! ----------------
       call mem_dealloc(Arbig)
       call tensor_free(btmp)
       call tensor_free(q1)
       call tensor_free(zeta1)
       if (use_doubles) then
          call tensor_free(q2)
          call tensor_free(zeta2)
       end if
       call mem_dealloc(res)
       call mem_dealloc(conv)

       do i=1,M
          call tensor_free(Ab1(i))
          if (use_doubles) then
             call tensor_free(Ab2(i))
          end if
       end do
       call mem_dealloc(Ab1)
       if (use_doubles) then
          call mem_dealloc(Ab2)
       end if

       if (DECinfo%do_lofex.and.(.not.DECinfo%lofex%track_roots).and.(nprev>0)) then
          call mem_dealloc(Sinv)
          call mem_dealloc(incl)
       end if

    end subroutine standard_davidson_ccsolver


    !> \brief:  Project out n vectors B(i) from a given vector V
    !        
    !           V := V - sum_ij B(i) S_ij^-1 B(j)^T V
    !           S_ij = B(i)^T B(j)  ! denoted div
    !           B(j)^T V            ! denoted coef
    !
    !> \author: Pablo Baudin
    !> \date:   Apr. 2016
    subroutine lofex_project_out_previous_roots(n,incl,B,Sinv,V,check_norm)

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
        !> criterion for significant norm value
        real(realk), intent(in) :: check_norm
         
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


    subroutine lofex_build_inv_overlap_matrix(n,incl,B,Sinv,check_norm)

        implicit none
         
        !> number of vectors in B
        integer, intent(in) :: n
        !> which vector to consider
        logical, pointer, intent(inout) :: incl(:)
        !> set of previous vectors
        type(tensor), intent(in) :: B(n)
        !> Invert of overlap matrix of previous roots
        real(realk), pointer, intent(inout) :: Sinv(:,:)
        !> criterion for significant norm value
        real(realk), intent(in) :: check_norm
         
        real(realk), pointer :: S(:,:)
        integer :: i,j, ii,jj,Neff

        if (n<1) return

        ! find vectors with significant contribution in current space
        call mem_alloc(incl,n)
        incl = .false.
        Neff = 0
        do i=1,n
           if (tensor_norm(B(i))>check_norm) then 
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
        call invert_matrix(S,Sinv,Neff)
        call mem_dealloc(S)

    end subroutine lofex_build_inv_overlap_matrix


    !> \brief: Get dimension for Davidson solver:
    !  k = Number of target excitation energies
    !  M = Initial dimension of subspace
    !  maxnumeival = Maximu dimension of subspace (min of theoretical and computational value)
    !
    !> \Author: Pablo Baudin
    !> \Date:   Jan. 2016
    subroutine set_cc_davidson_solver_dims(k,M,no,nv,maxnumeival,use_doubles)

       implicit none
       integer, intent(inout) :: k,M
       integer, intent(in) :: no,nv
       integer,intent(inout) :: maxnumeival
       logical, intent(in) :: use_doubles
       integer(kind=long) :: O,V,maxn

       if (DECinfo%do_lofex) then
          ! lofex targets only one eigenvalue at a time
          k = 1
          M = k
       else
          k = DECinfo%ccresp%nexcit
          ! Size of zero-order orthonormal subspace M (M must be equal to or larger than k)
          M = DECinfo%ccresp%InitialSubspace
       end if

       if(M==0) then
          ! M was not set by input, set it equal to the number of requested excitation energies
          M=DECinfo%ccresp%nexcit
       else
          ! M set by input, only modify it if it is too small
          if(M < k) then
             write(DECinfo%output,*) 'WARNING! Initial Jacobian subspace set to',M
             M=DECinfo%ccresp%nexcit
             write(DECinfo%output,*) 'WARNING! This is smaller than the number of excitation energies',M
             write(DECinfo%output,*) 'WARNING! I overrule input and set initial Jacobian subspace to',M
          end if
       end if

       ! Sanity check: Requested number of initial eigenvalues/start vectors is not
       ! larger than the maximum possible number of singles+doubles excitations.
       O = int(no,kind=long)
       V = int(nv,kind=long)
       if (use_doubles) then
          ! Different unique exciations (i/=j and a/=b):
          ! Singles: t_i^a  --> O*V
          ! Doubles: t_ii^aa --> O*V
          !          t_ij^aa --> O*(O-1)*V / 2
          !          t_ii^ab --> O*V*(V-1) / 2
          !          t_ij^ab --> O*(O-1)*V*(V-1) / 2
          !          
          ! Division by 2 is due to symmetry: t_ij^ab = t_ji^ba
          ! 
          maxn = O*V + O*V + O*(O-1)*V/2 + O*V*(V-1)/2 + O*(O-1)*V*(V-1)/2
       else
          ! Different unique exciations (i/=j and a/=b):
          ! Singles: t_i^a  --> O*V
          maxn = O*V
       end if

       maxnumeival = min(int(maxn,kind=4),DECinfo%ccresp%MaxSubspace)

       if( M > maxnumeival) then
          print *, 'Number of startvectors ', M
          print *, 'Max number of eigenvalues ',maxnumeival
          call lsquit('cc_eigenvalue_solver: Number of requested &
             & start vectors is too large!',-1)
       end if

    end subroutine set_cc_davidson_solver_dims


    !> \Brief: Print cc excitation energies
    !> \Author: Pablo Baudin
    !> \Date:  Jan. 2016
    subroutine print_cc_excit(ccmodel,nexc,eival,singlescomp)

       implicit none
       integer, intent(in) :: ccmodel, nexc
       real(realk), intent(in) :: eival(nexc)
       real(realk), intent(in), optional :: singlescomp(nexc)

       integer :: p

       if (present(singlescomp)) then
          write(DECinfo%output,'(//,x,a)')   '******************************************************************************'
          write(DECinfo%output,'(x,a,24x,2a,24x,a)')   '*',DECinfo%cc_models(ccmodel),' excitation energies','*'
          write(DECinfo%output,'(x,a)')   '******************************************************************************'
          write(DECinfo%output,'(/,x,a)') '      Exci.    Hartree           eV            cm-1           ||T1|| (%)'
          do p=1,nexc
             write(DECinfo%output,'(2x,i7,4X,3g15.7,F10.2)') p,eival(p),eival(p)*hartree_to_eV,&
                & eival(p)*hartree_to_cm1, singlescomp(p)
          end do
       else
          write(DECinfo%output,'(//6x,a)')   '************************************************************'
          write(DECinfo%output,'(6x,a,15x,2a,15x,a)') '*',DECinfo%cc_models(ccmodel),' excitation energies','*'
          write(DECinfo%output,'(6x,a)')   '************************************************************'
          write(DECinfo%output,'(/,6x,a)') '      Exci.    Hartree           eV            cm-1         '
          do p=1,nexc
             write(DECinfo%output,'(8x,i7,4X,3g15.7)') p,eival(p),eival(p)*hartree_to_eV,&
                & eival(p)*hartree_to_cm1
          end do
       end if

    end subroutine print_cc_excit

    !> Precondition singles and doubles block for Jacobian trial vectors.
    !> This corresponds to step D of J. Comp. Phys. 17, 87 (1975) where we simply use
    !> Fock matrix differences to represent Jacobian diagonal.
    subroutine precondition_jacobian_residual(nocc,nvirt,eocc,evir,lambda,q1,q2, &
          & zeta1,zeta2,use_doubles)
      implicit none
      !> Number of occupied/virtual orbitals in molecule
      integer,intent(in) :: nocc,nvirt
      !> Occ-occ and virt-virt Fock matrix blocks in MO basis
      real(realk),intent(in) ::  eocc(nocc),evir(nvirt)
      !> Eigenvalue lambda
      real(realk),intent(in) :: lambda
      !> Residual before preconditioning (singles "1" and doubles "2" components)
      type(tensor),intent(in) :: q1,q2
      !> Preconditioned residual (singles "1" and doubles "2" components)
      type(tensor),intent(inout) :: zeta1,zeta2
      !> ccmodel use doubles
      logical, intent(in) :: use_doubles
      integer :: i,j,a,b
      real(realk) :: Aelm
      type(tensor) :: oof, vvf

      logical :: local

      local = .true.
#ifdef VAR_MPI
      local = (infpar%lg_nodtot==1)
#endif
      ! Singles preconditioning
      do i=1,nocc
         do a=1,nvirt
            Aelm = evir(a) - eocc(i)
            if(abs(Aelm-lambda)<1.0e-10) then  
               print *, 'a,i,A,lambda',a,i,Aelm,lambda
               call lsquit('singles: unstable Jacobian residual',-1) 
            end if
            call tensor_set_elm(zeta1,[a,i],tensor_get_elm(q1,[a,i])/(lambda-Aelm))
         end do
      end do

      if (use_doubles) then
         ! Doubles preconditioning
         call tensor_assoc(oof,eocc,[nocc],label='jac oof'); call tensor_assoc(vvf,evir,[nvirt],label='jac vvf')
         call precondition_doubles(zeta2,q2,oof,vvf,local,'vovo',freq=lambda)
         call tensor_deassoc(oof); call tensor_deassoc(vvf)

         !do j=1,nocc
         !   do b=1,nvirt
         !      do i=1,nocc
         !         do a=1,nvirt
         !            Aelm = evir(a) + evir(b) - eocc(i) - eocc(j)
         !            if(abs(Aelm-lambda)<1.0e-10) then 
         !               print *, 'a,i,b,j,A,lambda',a,i,b,j,Aelm,lambda
         !               call lsquit('doubles: unstable Jacobian residual',-1) 
         !            end if
         !            call tensor_set_elm(zeta2,[a,i,b,j],tensor_get_elm(q2,[a,i,b,j])/(lambda-Aelm))
         !         end do
         !      end do
         !   end do
         !end do
      end if

    end subroutine precondition_jacobian_residual


    !> \brief Calculate start vector and associated eigenvalues for davidson solver.
    !> \author Pablo Baudin (From KK routine for singles and doubles)
    !> \date   Nov. 2015
    !
    !> We simply take the lowest M orbital energies differences in singles space. 
    subroutine singles_startguess_orbs(nb,M,no,nv,eocc,evir,b1,eival)

      implicit none

      integer,intent(in) :: nb
      !> Number of start vectors requested
      integer,intent(in) :: M
      !> Number of occupied/virtual orbitals in molecule
      integer,intent(in) :: no,nv
      !> Occ-occ and virt-virt Fock matrix blocks in MO basis
      real(realk),intent(in) ::  eocc(no),evir(nv)
      !> Singles components of start vectors
      type(tensor),intent(inout) :: b1(M)
      !> Eigenvalues (orbital energy differences) for start vectors
      real(realk),intent(inout) :: eival(M)

      !> local variables
      integer :: i,j,a,b,maxidx(1),MS,idxS
      real(realk) :: ex,maxeival,eivalS(M),mineivalS
      integer,dimension(M) :: s1,s2
      logical,dimension(M) :: inclS

      ! M lowest singles excitation energies
      ! ************************************
      eivalS = huge(1.0)
      maxeival = huge(1.0)
      maxidx=1
      s1=0; s2=0
      do i=1,no
         do a=1,nv

            ! Zero-order excitation energy (orbital difference)
            ex = evir(a) - eocc(i) 

            ! Is excitation energy lower than current maximum eigenvalue?
            if(ex < maxeival) then
               ! Replace largest excitation energy by excitation energy under consideration
               ! and also save indices
               eivalS( maxidx(1) ) = ex  
               s1( maxidx(1) ) = a
               s2( maxidx(1) ) = i

               ! New maximum eigenvalue and position of it
               maxeival = maxval(eivalS)
               maxidx = maxloc(eivalS)
            end if

         end do
      end do


      ! M lowest excitation energies - singles
      ! **************************************
      inclS = .false.

      do i=1,M  
         ! Find i'th lowest eigenvalue
         mineivalS = huge(1.0)

         do j=1,M

            ! Find minimum singles eigenvalue and corresponding index not already included
            if(.not. inclS(j)) then
               if(eivalS(j) < mineivalS) then
                  idxS = j   
                  mineivalS = eivalS(j)
               end if
            end if

         end do

         ! Initialize singles and doubles start vectors
         call tensor_zero(b1(i))

         ! Set i'th eigenvalue
         ! -------------------
         ! this eigenvalue is now included and cannot be considered again
         inclS(idxS) = .true.  
         eival(i) = mineivalS

         ! Singles vector - 1 in position of eigenvalue, zero elsewhere
         call tensor_set_elm(b1(i),[s1(idxS),s2(idxS)], 1.0E0_realk )

      end do

    end subroutine singles_startguess_orbs


    !> \brief:  Read starting guess from previous iterations or lower models
    !           job is optional and lofex specific:
    !           job = 0 read only from cc file (cc_rsp_eigenvecs_mo.restart)
    !           job = 1 read only from lofex file (lofex_start_guess.restart)
    !                   The lofex file contains optimized vector from CCS or TDHF
    !
    !> \author: Pablo Baudin
    !> \date:   Jan. 2016
    subroutine singles_startguess_from_files(M,no,nv,nb,b1,eival,Uo,Uv,Co,Cv,read_file,job,frag)

       implicit none

       !> Number of start vectors requested
       integer,intent(in) :: M
       !> Number of occupied/virtual orbitals in molecule
       integer,intent(in) :: no,nv, nb
       !> Singles components of start vectors
       type(tensor),intent(inout) :: b1(M)
       !> Eigenvalues for start vectors
       real(realk),intent(inout) :: eival(M)
       !> transformation matrices from local to canonical basis
       type(tensor), intent(in) :: Uo, Uv
       !> transformation matrices from atomic to canonical basis
       type(tensor), intent(in) :: Co, Cv
       !> Was information correctly read from file?
       logical, intent(inout) :: read_file
       !> what to read
       integer, intent(in), optional :: job
       !> DEC/LoFEx fragment
       type(decfrag), intent(in), optional :: frag

       real(realk), pointer :: vector(:,:)
       integer :: nvector, state, ivec, dim1, dim2, nread
       integer :: io, fullio, iv, fulliv
       integer :: funit
       logical :: file_exists
       character(40) :: filename

       read_file = .false.

       ! for lofex, M=1 but we need to read a number of vectors
       ! corresponding to the target state in the whole space
       ! which is given by DECinfo%ccresp%nexcit.
       if (DECinfo%do_lofex) then
          nread = DECinfo%ccresp%nexcit
       else 
          nread = M
       end if


       ! Check for vectors on disk
       ! -------------------------
       if (DECinfo%do_lofex) then

          ! For lofex to files are possible depending on input
          ! --------------------------------------------------
          if (present(job)) then
             select case(job)
             case(0)
                filename = "cc_rsp_eigenvecs_mo.restart"
                inquire(file=filename,exist=file_exists)

                if (.not.file_exists) then
                   ! No vectors on disk starting guess will be calculated
                   read_file = .false.
                   return
                end if
             case(1)
                filename = "lofex_start_guess.restart"
                inquire(file=filename,exist=file_exists)

                if (.not.file_exists) then
                   ! No vectors on disk starting guess will be calculated
                   read_file = .false.
                   return
                end if
             case default
                call lsquit("singles_startguess_from_files: LoFEx, wrong job input",DECinfo%output)
             end select
          else
             filename = "cc_rsp_eigenvecs_mo.restart"
             inquire(file=filename,exist=file_exists)

             if (.not.file_exists) then
                filename = "lofex_start_guess.restart"
                inquire(file=filename,exist=file_exists)
             end if

             if (.not.file_exists) then
                ! No vectors on disk starting guess will be calculated
                read_file = .false.
                return
             end if
          end if
       else
          ! Just try to read cc_rsp_eigenvecs_mo.restart
          ! -----------------------------------------
          filename = "cc_rsp_eigenvecs_mo.restart"
          inquire(file=filename,exist=file_exists)

          if (.not.file_exists) then
             ! No vectors on disk starting guess will be calculated
             read_file = .false.
             return
          end if
       end if


       ! read vector from disk
       ! ---------------------
       funit = -1
       call lsopen(funit,filename,'old','unformatted')
       rewind(funit)

       if (DECinfo%do_lofex) then

          if (.not.present(frag)) then
             if (DECinfo%PL>0) write(DECinfo%output,*) "singles_startguess_from_files: &
                &Reading starting guess vectors failed, frag not present with lofex"
             read_file = .false.
             call lsclose(funit,"KEEP")
             return
          end if 

          call read_64bit_to_int(funit,nvector) ! number of vectors written in file

          ! read the first vector information
          call read_64bit_to_int(funit,state) ! index of the state of the vector written
          read(funit) eival(1) ! excitation energy corresponding to vector
          call read_64bit_to_int(funit,dim1) ! first dimension of vector
          call read_64bit_to_int(funit,dim2) ! second dimension of vector

          ! It is assume that all vector have the same dimensions
          call mem_alloc(vector,dim1,dim2)
          read(funit) vector

          ! Is it the right state?
          if (state==nread) then

             ! project vector down to fragment basis
             do io=1,no
                fullio = frag%occAOSidx(io)
                do iv=1,nv
                   fulliv = frag%virtAOSidx(iv)
                   call tensor_set_elm(b1(1),[iv,io], vector(fulliv,fullio))
                end do
             end do
             if (.not.DECinfo%use_canonical) then
                call tensor_transform_basis([Uo,Uv],2,[b1(1)], [[2,1]],[[1,1]], 2, 1)
             end if
             call mem_dealloc(vector)
             read_file = .true.

          else

             ! read other vectors
             loop1: do ivec = 2, nvector
                call read_64bit_to_int(funit,state) ! index of the state of the vector written
                read(funit) eival(1) ! excitation energy corresponding to vector
                call read_64bit_to_int(funit,dim1) ! first dimension of vector
                call read_64bit_to_int(funit,dim2) ! second dimension of vector
                read(funit) vector

                ! Is it the right state?
                if (state/=nread) cycle

                ! project vector down to fragment basis
                do io=1,no
                   fullio = frag%occAOSidx(io)
                   do iv=1,nv
                      fulliv = frag%virtAOSidx(iv)
                      call tensor_set_elm(b1(1),[iv,io], vector(fulliv,fullio))
                   end do
                end do
                if (.not.DECinfo%use_canonical) then
                   ! convert vector to canonical basis
                   call tensor_transform_basis([Uo,Uv],2,[b1(1)], [[2,1]],[[1,1]], 2, 1)
                end if
                call mem_dealloc(vector)
                read_file = .true.
                exit loop1

             end do loop1

          end if

       else 

          call read_64bit_to_int(funit,nvector) ! number of vectors written in file

          ! It is assume that all vector have the same dimensions
          ! and that the vectors are in order and corresponds to states 1,2,3...

          ! read other vectors
          call mem_alloc(vector,nv,no)
          do ivec = 1, nvector
             call read_64bit_to_int(funit,state) ! index of the state of the vector written
             read(funit) eival(ivec) ! excitation energy corresponding to vector
             call read_64bit_to_int(funit,dim1) ! first dimension of vector
             call read_64bit_to_int(funit,dim2) ! second dimension of vector

             ! sanity checks
             if ( (nvector<nread) .or. (dim1/=nv) .or. (dim2/=no) ) then
                if (DECinfo%PL>0) write(DECinfo%output,*) "singles_startguess_from_files: &
                   &Reading starting guess vectors failed, dimensions don't match"
                read_file = .false.
                call lsclose(funit,'KEEP')
                return
             end if 

             read(funit) vector
             call tensor_convert(vector,b1(ivec))
             if (.not.DECinfo%use_canonical) then
                ! convert vector to canonical basis
                call tensor_transform_basis([Uo,Uv],2,[b1(ivec)], [[2,1]],[[1,1]], 2, 1)
             end if

          end do

          call mem_dealloc(vector)
          read_file = .true.

       end if 

       if (read_file) print *, "JAC: Starting guess from: ",filename

       call lsclose(funit,'KEEP')

    end subroutine singles_startguess_from_files


    !> \brief:  Read optimized lofex singles excitation vectors from
    !           previous (lower) roots/states, later used to project 
    !           out from the excitation space for the next roots
    !> \author: Pablo Baudin
    !> \date:   Apr. 2016
    subroutine lofex_read_previous_roots(no,nv,nb,b1_prev,Uo,Uv,frag)

       implicit none

       !> Number of occupied/virtual orbitals in molecule
       integer,intent(in) :: no,nv,nb
       !> tensor containing previous excitation vectors
       type(tensor), pointer, intent(inout) :: b1_prev(:)
       !> transformation matrices from local to canonical basis
       type(tensor), intent(in) :: Uo, Uv
       !> DEC/LoFEx fragment
       type(decfrag), intent(in) :: frag

       real(realk), pointer :: vector(:,:)
       integer :: dim1, dim2, io, fullio, iv, fulliv, nprev, i
       integer :: funit
       logical :: file_exists
       character(40) :: filename


       ! read previous vectors
       filename = "lofex_opt_roots_mo.restart"
       inquire(file=filename,exist=file_exists)
       if (file_exists) then

          funit = -1
          call lsopen(funit,filename,'unknown','unformatted')
          rewind(funit)

          call read_64bit_to_int(funit,nprev) ! number of vectors written in file
          call mem_alloc(b1_prev,nprev)

          ! read vector dimensions
          call read_64bit_to_int(funit,dim1) ! first dimension of vector
          call read_64bit_to_int(funit,dim2) ! second dimension of vector

          ! It is assume that all vector have the same dimensions
          call mem_alloc(vector,dim1,dim2)
          call tensor_init(b1_prev(1),[nv,no])
          call tensor_zero(b1_prev(1))
          read(funit) vector

          ! project vector down to fragment basis
          do io=1,no
             fullio = frag%occAOSidx(io)
             do iv=1,nv
                fulliv = frag%virtAOSidx(iv)
                call tensor_set_elm(b1_prev(1),[iv,io], vector(fulliv,fullio))
             end do
          end do
          if (.not.DECinfo%use_canonical) then
             call tensor_transform_basis([Uo,Uv],2,[b1_prev(1)], [[2,1]],[[1,1]], 2, 1)
          end if

          ! read other vectors
          do i=2,nprev
             ! read vector dimensions
             call read_64bit_to_int(funit,dim1) ! first dimension of vector
             call read_64bit_to_int(funit,dim2) ! second dimension of vector
             call tensor_init(b1_prev(i),[nv,no])
             call tensor_zero(b1_prev(i))

             read(funit) vector

             ! project vector down to fragment basis
             do io=1,no
                fullio = frag%occAOSidx(io)
                do iv=1,nv
                   fulliv = frag%virtAOSidx(iv)
                   call tensor_set_elm(b1_prev(i),[iv,io], vector(fulliv,fullio))
                end do
             end do
             if (.not.DECinfo%use_canonical) then
                call tensor_transform_basis([Uo,Uv],2,[b1_prev(i)], [[2,1]],[[1,1]], 2, 1)
             end if
          end do

          call mem_dealloc(vector)
          call lsclose(funit,'KEEP')

       else
          ! if the file is not on disk that means its the lowest root
          ! and nothing has to be projected out of the space
          call mem_alloc(b1_prev,0) ! allocate empty array
       end if

    end subroutine lofex_read_previous_roots


    !> \brief:  Write singles excitation vectors to disk
    !> \author: Pablo Baudin
    !> \date:   Mar. 2016
    subroutine lofex_write_cc_vector_ao(b1,M,ccmodel,eival,nb,Co,Cv,frag,mol)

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

       real(realk), pointer :: vector(:,:), tmp(:,:)
       integer :: funit, ivec, nv, no, nbf, i1, i2, fulli1, fulli2
       character(40) :: filename


       funit = -1
       ! The CCS file needs to have a different name not to be overwritten
       ! in the first lofex iteration as it is needed to generate the 
       ! orbital space (NTLMO) and starting vector for each new state.
       if (ccmodel==MODEL_RICCS) then
          filename = "ccs_rsp_eigenvecs_ao.restart"
       else
          filename = "cc_rsp_eigenvecs_ao.restart"
       end if
       call lsopen(funit,filename,'unknown','unformatted')
       rewind(funit)

       nv = tensor_get_dims_idx(b1(1),1)
       no = tensor_get_dims_idx(b1(1),2)

       ! Write information to file
       if (DECinfo%do_lofex) then
          if (.not.present(frag)) call lsquit("cc_write_singles_vector: &
             &inconsistent input with LoFEx 1",DECinfo%output)
          if (.not.present(mol)) call lsquit("cc_write_singles_vector: &
             &inconsistent input with LoFEx 2",DECinfo%output)

          nbf = mol%nbasis

          ! write only first vector
          write(funit) int(1,kind=long) ! number of vectors written
          write(funit) int(DECinfo%ccresp%nexcit,kind=long) ! state correponding to vector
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

       call lsclose(funit,'KEEP')

    end subroutine lofex_write_cc_vector_ao
    

    !> \brief:  Write singles excitation vectors to disk
    !> \author: Pablo Baudin
    !> \date:   Jan. 2016
    subroutine cc_write_singles_vector(b1,M,eival,frag,mol)

       implicit none

       !> Number of converged vector
       integer,intent(in) :: M
       !> Singles components of start vectors
       type(tensor),intent(inout) :: b1(M)
       !> Eigenvalues for start vectors
       real(realk),intent(inout) :: eival(M)
       !> DEC/LoFEx fragment
       type(decfrag), intent(in), optional :: frag
       !> Full molecule info
       type(fullmolecule), intent(in), optional :: mol

       real(realk), pointer :: vector(:,:)
       integer :: funit, ivec, io, iv, nof, nvf, fulliv, fullio, nv, no
       character(40) :: filename
       !integer :: funit2, dummy
       !real(realk) :: dumreal

       funit = -1

       filename = "cc_rsp_eigenvecs_mo.restart"
       call lsopen(funit,filename,'unknown','unformatted')
       rewind(funit)

       ! Write information to file
       if (DECinfo%do_lofex) then
          if (.not.present(frag)) call lsquit("cc_write_singles_vector: &
             &inconsistent input with LoFEx 1",DECinfo%output)
          if (.not.present(mol)) call lsquit("cc_write_singles_vector: &
             &inconsistent input with LoFEx 2",DECinfo%output)

          nvf = mol%nvirt
          nof = mol%nocc
          nv = tensor_get_dims_idx(b1(1),1)
          no = tensor_get_dims_idx(b1(1),2)

          ! write only first vector
          write(funit) int(1,kind=long) ! number of vectors written
          write(funit) int(DECinfo%ccresp%nexcit,kind=long) ! state correponding to vector
          write(funit) eival(1) ! excitation energy corresponding to vector
          write(funit) int(nvf,kind=long) ! first dimension of vector
          write(funit) int(nof,kind=long) ! second dimension of vector

          call mem_alloc(vector,nvf,nof) ! allocate vector in full dim
          vector = 0.0E0_realk

          ! loop over reduced dim
          do io=1,no
             fullio = frag%occAOSidx(io)
             do iv=1,nv
                fulliv = frag%virtAOSidx(iv)
                ! Set quantity in full vector
                vector(fulliv,fullio) = tensor_get_elm(b1(1),[iv,io])
             end do
          end do

          write(funit) vector ! write vector to disk
          call mem_dealloc(vector) 
          
       else
          ! write all vectors
          write(funit) int(M,kind=long) ! number of vectors written
          nv = tensor_get_dims_idx(b1(1),1)
          no = tensor_get_dims_idx(b1(1),2)
          call mem_alloc(vector,nv,no)

          do ivec=1,M
             write(funit) int(ivec,kind=long) ! state correponding to vector
             write(funit) eival(ivec) ! excitation energy corresponding to vector
             write(funit) int(nv,kind=long) ! first dimension of vector
             write(funit) int(no,kind=long) ! second dimension of vector

             call tensor_convert(b1(ivec),vector)
             write(funit) vector ! vector itself
          end do

          call mem_dealloc(vector) 

       end if

       call lsclose(funit,'KEEP')

    end subroutine cc_write_singles_vector
    

    !> \brief Calculate start vector and associated eigenvalues for CCSD eigenvalue solver.
    !> We simply take the lowest M orbital energies differences in singles and doubles spaces. Correction - also add dominating two-electron integrals.
    !> \author Kasper Kristensen
    !> \date June 2015
    subroutine cc_response_solver_startguess(nb,mylsitem,xo_tensor,xv_tensor, &
          & yo_tensor,yv_tensor,M,no,nv,eocc,evir,b1,b2,eival,singleex,use_doubles)
      implicit none
      integer,intent(in) :: nb
      type(lsitem) :: mylsitem
      type(tensor) :: xo_tensor,xv_tensor,yo_tensor,yv_tensor
      !> Number of start vectors requested
      integer,intent(in) :: M
      !> Number of occupied/virtual orbitals in molecule
      integer,intent(in) :: no,nv
      !> Occ-occ and virt-virt Fock matrix blocks in MO basis
      real(realk),intent(in) ::  eocc(no),evir(nv)
      !> Singles and Doubles components of start vectors
      type(tensor),intent(inout) :: b1(M), b2(M)
      !> Eigenvalues (orbital energy differences) for start vectors
      real(realk),intent(inout) :: eival(M)
      !> Is the initial eigenvalue a single excitation (true) or double excitation (false)
      logical,intent(inout) :: singleex(M)
      !> CC model use doubles
      logical, intent(in) :: use_doubles
      integer :: i,j,a,b,maxidx(1),MS,MD,idxS,idxD
      real(realk) :: ex,maxeival,eivalS(M),eivalD(M),mineivalD,mineivalS
      integer,dimension(M) :: s1,s2,d1,d2,d3,d4,sd
      logical,dimension(M) :: inclS, inclD
      type(array4) :: gao,gvoov,gvvoo
      type(array2) :: xo,xv,yo,yv

      singleex=.true.


      ! M lowest singles excitation energies
      ! ************************************
      eivalS = huge(1.0)
      maxeival = huge(1.0)
      maxidx=1
      s1=0; s2=0
      do i=1,no
         do a=1,nv

            ! Zero-order excitation energy (orbital difference)
            ex = evir(a) - eocc(i) ! + 2.0_realk*gvoov%val(a,i,i,a) - gvvoo%val(a,a,i,i)

            ! Is excitation energy lower than current maximum eigenvalue?
            if(ex < maxeival) then
               ! Replace largest excitation energy by excitation energy under consideration
               ! and also save indices
               eivalS( maxidx(1) ) = ex  
               s1( maxidx(1) ) = a
               s2( maxidx(1) ) = i

               ! New maximum eigenvalue and position of it
               maxeival = maxval(eivalS)
               maxidx = maxloc(eivalS)
            end if

         end do
      end do

      doubles: if (use_doubles) then
         ! M lowest doubles excitation energies: Same strategy as for singles
         ! ******************************************************************
         eivalD = huge(1.0)
         maxeival = huge(1.0)
         maxidx=1
         d1=0; d2=0; d3=0; d4=0
         iloop: do i=1,no
            jloop: do j=1,no
               aloop: do a=1,nv
                  bloop: do b=a,nv

                     ! avoid taking (a,i,a,j) combination twice
                     if(a==b .and. i>j) cycle bloop  


                     ex = evir(a) + evir(b) - eocc(i) - eocc(j)

                     if(ex < maxeival) then
                        eivalD( maxidx(1) ) = ex
                        d1( maxidx(1) ) = a
                        d2( maxidx(1) ) = i
                        d3( maxidx(1) ) = b
                        d4( maxidx(1) ) = j

                        maxeival = maxval(eivalD)
                        maxidx = maxloc(eivalD)
                     end if

                  end do bloop
               end do aloop
            end do jloop
         end do iloop


         ! M lowest excitation energies - singles OR doubles
         ! *************************************************
         inclS = .false.
         inclD = .false.

         do i=1,M  
            ! Find i'th lowest eigenvalue, regardless of whether it's singles or doubles
            mineivalS = huge(1.0)
            mineivalD = huge(1.0)


            do j=1,M

               ! Find minimum singles eigenvalue and corresponding index not already included
               if(.not. inclS(j)) then
                  if(eivalS(j) < mineivalS) then
                     idxS = j   
                     mineivalS = eivalS(j)
                  end if
               end if

               ! Find minimum doubles eigenvalue and corresponding index not already included
               if(.not. inclD(j)) then
                  if(eivalD(j) < mineivalD) then
                     idxD = j
                     mineivalD = eivalD(j)
                  end if
               end if

            end do

            ! Initialize singles and doubles start vectors
            call tensor_zero(b1(i))
            call tensor_zero(b2(i))

            ! Set i'th eigenvalue
            ! -------------------
            if(mineivalS < mineivalD) then ! the singles eigenvalue is the lowest

               ! this eigenvalue is now included and cannot be considered again
               inclS(idxS) = .true.  
               eival(i) = mineivalS
               singleex(i) = .true.

               ! Singles vector - 1 in position of eigenvalue, zero elsewhere
               ! Doubles vector - zero 
               call tensor_set_elm(b1(i),[s1(idxS),s2(idxS)], 1.0_realk)

            else ! the doubles eigenvalue is the lowest

               ! this eigenvalue is now included and cannot be considered again
               inclD(idxD) = .true.
               eival(i) = mineivalD
               singleex(i) = .false.

               ! Singles vector - zero
               ! Doubles vector - 1 in position of eigenvalue, zero elsewhere
               ! However, since doubles vector must have symmetry:
               ! X_bjai = X_aibj
               ! we need to set X_bjai = X_aibj = 1/sqrt(2)
               ! unless a=b and i=j
               if(d1(idxD)==d3(idxD) .and. d2(idxD)==d4(idxD)) then
                  call tensor_set_elm(b2(i),[d1(idxD),d2(idxD),d3(idxD),d4(idxD)], 1.0_realk)
               else
                  call tensor_set_elm(b2(i),[d1(idxD),d2(idxD),d3(idxD),d4(idxD)], 1.0_realk/sqrt(2.0_realk))
                  call tensor_set_elm(b2(i),[d3(idxD),d4(idxD),d1(idxD),d2(idxD)], 1.0_realk/sqrt(2.0_realk))
               end if

            end if


         end do
      end if doubles

    end subroutine cc_response_solver_startguess


    !> The "reality" of CCSD eigenvalues and print warnings if any eigenvalue contains a significant
    !> imaginary component.
    !> \author Kasper Kristensen
    !> \date June 2015
    subroutine cc_eigenvalue_check(k,M,lambdaREAL,lambdaIMAG)
      implicit none
      !> Number of target excitation energies
      integer,intent(in) :: k
      !> Dimension of current subspace
      integer,intent(in) :: M
      !> Real/imaginary components of the M eigenvalues
      real(realk),dimension(M),intent(in) :: lambdaREAL, lambdaIMAG
      !> If the imaginary eigenvalue component is above this threshold we print a warning
      real(realk),parameter :: eivalthr=1.0e-9
      integer :: i

      ! Target eigenvalues
      do i=1,k
         if( abs(lambdaIMAG(i))>eivalthr) then
            write(DECinfo%output,*) 'WARNING! Target eigenvalue contains imaginary component!'
            write(DECinfo%output,*) 'WARNING! We ignore the imaginary component and proceed.'
            write(DECinfo%output,*) 'WARNING! Be very careful when interpreting results!'
            write(DECinfo%output,'(1X,a,i7)') 'Eigenvalue number:     ',i
            write(DECinfo%output,'(1X,a,2g20.10)') 'Real/imag components:  ',&
                 & lambdaREAL(i),lambdaIMAG(i)
         end if
      end do

      ! Eigenvalues also present in subspace but which are not a target of calculation
      do i=k+1,M
         if( abs(lambdaIMAG(i))>eivalthr) then
            write(DECinfo%output,*) 'WARNING! Eigenvalue in subspace contains imaginary component!'
            write(DECinfo%output,*) 'WARNING! However, this is not a target eigenvalue'
            write(DECinfo%output,*) 'WARNING! so it is probably not a problem...'
            write(DECinfo%output,'(1X,a,i7)') 'Eigenvalue number:     ',i
            write(DECinfo%output,'(1X,a,2g20.10)') 'Real/imag components:  ',&
                 & lambdaREAL(i),lambdaIMAG(i)
         end if
      end do

    end subroutine cc_eigenvalue_check


    !> \brief Wrapper to calculate the necessary T1-transformed quantity used for
    !> CC Jacobian eigenvalue problem.
    !> Note: The tensors are also initialized here!
    !> \author Kasper Kristensen
    !> \date June 2015
    subroutine get_T1_transformed_for_eigenvalue_solver(nbasis,nocc,nvirt,mylsitem,Co,Cv,fAO,t1,&
         & xv,yo,t1fock)
      implicit none
      !> Number of atomic/occupied/virtual orbitals
      integer,intent(in) :: nbasis,nocc,nvirt
      !> Fock matrix in AO basis
      real(realk),intent(in) :: fAO(nbasis,nbasis)
      !> LS item structure
      type(lsitem), intent(inout) :: MyLsItem      
      !> Occ and virt MO coefficients. Note: Co=xo (particle) and Cv=yv (hole)
      !> (in practice these are intent(in))
      real(realk),intent(inout) :: Co(nbasis,nocc), Cv(nbasis,nvirt)
      !> Singles amplitudes  (in practice this is intent(in))
      type(tensor),intent(inout) :: t1
      !> Particle (x) and hole (y) matrices for occ and virt spaces (INITIALIZED HERE!)
      type(tensor),intent(inout) :: xv,yo
      !> T1 transformed Fock matrix in AO basis (INITIALIZED HERE!)
      type(tensor),intent(inout) :: t1fock
      type(tensor) :: fAO_tensor,Co_tensor,Cv_tensor
      integer(tensor_standard_int) :: type1
      logical :: local,bg

      ! Basic settings
      type1=tensor_get_type(t1)
      local=set_default_local_argument()
      bg = mem_is_background_buf_init()

      ! Init tensors for hole and particle transformation coefficients + T1-transformed Fock
      call tensor_minit(xv,[nbasis,nvirt],local=local,Ttype=type1,bg=bg,label='xv_rsp')
      call tensor_minit(yo,[nbasis,nocc],local=local,Ttype=type1,bg=bg,label='yo_rsp')
      call tensor_minit(t1fock,[nbasis,nbasis],local=local,Ttype=type1,bg=bg,label='t1fock_rsp')

      ! Dirty workaround due to input in get_t1_matrices
      call tensor_minit(fAO_tensor,[nbasis,nbasis],local=local,Ttype=type1,bg=bg,label='fao_rsp')
      call tensor_minit(Co_tensor,[nbasis,nocc],local=local,Ttype=type1,bg=bg,label='Cot1_rsp')
      call tensor_minit(Cv_tensor,[nbasis,nvirt],local=local,Ttype=type1,bg=bg,label='Cvt1_rsp')
      call tensor_convert(fAO,fAO_tensor)
      call tensor_convert(Co,Co_tensor)
      call tensor_convert(Cv,Cv_tensor)

      ! Calculate T1-transformed Fock matrix
      call get_t1_matrices(MyLsitem,t1,Co_tensor,Cv_tensor,yo,xv,fAO_tensor,t1fock,.false.)

      call tensor_free(fAO_tensor)
      call tensor_free(Co_tensor)
      call tensor_free(Cv_tensor)

    end subroutine get_T1_transformed_for_eigenvalue_solver


    !> \brief Add contribution to Jacobian trial vector to get linear LW1 model 
    !> rather than exponential EW1 model.
    !> Note: For the Jacobian A only the doubles-singles block
    !> differs between LW1 and EW1.
    !> For right transformation, we get:
    !>
    !> (rho1) = ( A11 A12 )  (V1)     ( A11 V1 + A12 V2 )
    !> (rho2) = ( A21 A22 )  (V2)  =  ( A21 V1 + A22 V2 ) 
    !> 
    !> Here, only the A21 V1 contribution differs between EW1 and LW1. 
    !> The input rho2 is updated with this difference, i.e.:
    !>
    !> rho2 --> rho2 + (A21 V1)_{LW1} - (A21 V1)_{EW1}
    !> 
    !> rho1 is not modified for right transformation. 
    !> 
    !> For left transformation we only change V2 A21 contribution.
    !> Thus, rho1 is changed, while rho2 is not.
    !> 
    !> \author Kasper Kristensen
    !> \date July 2015
    subroutine add_lw1_contribution(nbasis,mylsitem,Co_tensor,&
         & Cv_tensor,t2,V1,V2,rho1,rho2,righttrans)
      implicit none
      !> Number of basis functions
      integer,intent(in) :: nbasis
      !> LSitem
      type(lsitem) :: mylsitem
      !> Occ and virt MO coefficients
      type(tensor) :: Co_tensor,Cv_tensor
      !> Doubles amplitudes
      type(tensor),intent(in) :: t2 
      !> Singles (V1) and doubles (V2) component of trial vector
      type(tensor),intent(in) :: V1,V2
      !> rho1 and rho2 vectors corresponding to Jacobian transf. on trial vectors
      type(tensor),intent(inout) :: rho1,rho2
      !> Right transformation (true) or left (false)
      logical,intent(in) :: righttrans
      integer :: nocc,nvirt,i,j,k,l,a,b,c,d
      real(realk),pointer :: Q(:,:),Y(:,:),deltaNS(:,:,:,:)
      real(realk) :: Lljkc, Lbdkc, Rai
      type(array4) :: gao,gooov,gvvov
      type(array2) :: Co,Cv

      ! Never do this for second-order singles approximation
      if(DECinfo%ccresp%SinglesEW1) return

      ! Sanity check - LW1 only meaningful for MP2 model
      if(DECinfo%ccModel/=MODEL_MP2) then
         call lsquit('add_lw1_contribution: Only implemented for MP2 model!',-1)
      end if

      ! Dimensions
      nvirt = tensor_get_dims_idx(t2,1)
      nocc  = tensor_get_dims_idx(t2,2)

      ! Calculate necessary MO integrals
      Co = array2_init_data([nbasis,nocc],Co_tensor%p%p)
      Cv = array2_init_data([nbasis,nvirt],Cv_tensor%p%p)
      ! PETT NOTE: DO YOU KNOW THAT THERE IS A PARALLEL DISTRIBUTED FUNCTION
      ! WHICH CAN CALCULATE THESE INTEGRALS? NO NEED FOR ARRAY2 OR ARRAY4
      call get_full_eri(mylsitem,nbasis,gao)
      gooov = get_gmo_simple(gao,Co,Co,Co,Cv)
      gvvov = get_gmo_simple(gao,Cv,Cv,Co,Cv)
      call array4_free(gao)


      ! For right-hand vector correction delta (LW1 - EW1) is:
      !
      ! delta_{aibj} = P_{ij}^{ab} [ - R_ai sum_{klc} t_kl^cb L_ljkc
      !                              + R_ai sum_{cdk} t_{kj}^{cd} L_{bdkc} ]
      !

      !  Q_bj = sum_{klc} t_kl^cb L_ljkc  
      call mem_alloc(Q,nvirt,nocc)
      Q = 0.0_realk
      do c=1,nvirt
         do k=1,nocc
            do j=1,nocc
               do l=1,nocc
                  Lljkc = 2.0_realk*gooov%val(l,j,k,c) - gooov%val(k,j,l,c)
                  do b=1,nvirt
                     Q(b,j) = Q(b,j) + tensor_get_elm(t2,[c,k,b,l]) * Lljkc
                  end do
               end do
            end do
         end do
      end do

      !  Y_jb = sum_{cdk} t_{kj}^{cd} L_{bdkc}
      call mem_alloc(Y,nocc,nvirt)
      Y = 0.0_realk
      do k=1,nocc
         do d=1,nvirt
            do c=1,nvirt
               do b=1,nvirt
                  Lbdkc = 2.0_realk*gvvov%val(b,d,k,c) - gvvov%val(b,c,k,d)
                  do j=1,nocc
                     Y(j,b) = Y(j,b) + tensor_get_elm(t2,[c,k,d,j]) * Lbdkc
                  end do
               end do
            end do
         end do
      end do

      RightOrLeft: if(righttrans) then  ! right-hand side

         ! Non-symmetrized deltaNS_{bjai} = R_ai [ - sum_{klc} t_kl^cb L_jlkc
         !                                         + sum_{cdk} t_{kj}^{cd} L_{bdkc} ]
         call mem_alloc(deltaNS,nvirt,nocc,nvirt,nocc)
         do a=1,nvirt
            do i=1,nocc
               Rai = tensor_get_elm(V1,[a,i])
               do b=1,nvirt
                  do j=1,nocc
                     deltaNS(b,j,a,i) = Rai * ( -Q(b,j) + Y(j,b) )
                  end do
               end do
            end do
         end do

         ! Update rho with symmetrized delta: 
         ! rho2_{aibj} --> rho2_{aibj} + P_{ij}^{ab} [ deltaNS(a,i,b,j) + deltaNS(b,j,a,i) ]
         do j=1,nocc
            do b=1,nvirt
               do i=1,nocc
                  do a=1,nvirt
                     call tensor_upd_elm(rho2,[a,i,b,j],  deltaNS(a,i,b,j) + deltaNS(b,j,a,i))
                     !rho2%elm4(a,i,b,j) = rho2%elm4(a,i,b,j) + deltaNS(a,i,b,j) + deltaNS(b,j,a,i) 
                  end do
               end do
            end do
         end do
         call mem_dealloc(deltaNS)

      else

         ! Left-hand side
         do i=1,nocc
            do a=1,nvirt
               do j=1,nocc
                  do b=1,nvirt
                     call tensor_upd_elm(rho1,[a,i], ( Y(j,b) - Q(b,j) ) * tensor_get_elm(V2,[b,j,a,i]))
                     !rho1%elm2(a,i) = rho1%elm2(a,i)  + ( Y(j,b) - Q(b,j) ) * tensor_get_elm(V2,[b,j,a,i])
                  end do
               end do
            end do
         end do

      end if RightOrLeft

      call mem_dealloc(Q)
      call mem_dealloc(Y)

      call array2_free(Co)
      call array2_free(Cv)
      call array4_free(gooov)
      call array4_free(gvvov)

    end subroutine add_lw1_contribution


  end module cc_response_tools_module
