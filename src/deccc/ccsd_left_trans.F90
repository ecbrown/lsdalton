!> @file

!> Subroutines related to the construction of the CCSD residual
!> of the left transformation using tensor framework
!> \author Dmytro Bykov and Dmitry Lyakh 
!> \date   OCT 2015

module ccsd_left_trans

  ! ================= Declarations / Specifications =================
  use fundamental
  use precision
  use tensor_interface_module
  use dec_typedef_module
  use typedeftype
  use screen_mod
  use iso_c_binding,only:c_ptr
  use lstiming!, only: lstimer
  use cc_tools_module
  use background_buffer_module
  use ccintegrals
  use reorder_frontend_module
  use BUILDAOBATCH
  use IchorErimoduleHost
  use decmpi_module
  use dec_fragment_utils
  use IntegralInterfaceDEC
  use memory_handling

#ifdef VAR_MPI
  use infpar_module
  use lsmpi_type
  use lsmpi_module
  use lsmpi_param
  use lsmpi_Buffer
  use lsmpi_ReductionMod
#endif
  ! ========================= Implementation ========================
  public :: get_ccsd_multipliers_parallel
  private

  contains

  !> ----------------------------------------------------------------
  !> \brief Calculate contributions to the left transformation 
  !>        residual
  !> ON INPUT
  !>            t1, t2          - converged CCSD amplitudes
  !>            m1, m2          - guess for Lagrange multipliers
  !> ON OUTPUT
  !>            rho1,rho2       - residuals 
  !> \author Dmytro Bykov
  !> \start date   OCT 2015
  !> ----------------------------------------------------------------
  subroutine get_ccsd_multipliers_parallel&
                                      &(rho1,rho2,&    !residuals 
                                      & govov,&        !integrals
                                      & t1,t2,m1,m2,&  !amps and mults
                                      & fo,&           !AO Fock matrix 
                                      & xo,yo,xv,yv,&  !transform matricies
                                      & no,nv,nb,&     !number of occ, virt, basis
                                      & iter,&
                                      & MyLsItem)

    implicit none
 
    !INPUT declarations
    !******************
    !type(decfrag), intent(inout)  :: MyFragment
    type(tensor),intent(inout)    :: m1,m2
    type(tensor),intent(inout)    :: t1,t2
    type(tensor),intent(inout)    :: govov
    !type(tensor),intent(in)    :: xo,yo,xv,yv
    type(tensor),intent(inout)    :: xo,yo,xv,yv
    type(tensor),intent(inout)    :: fo
    integer,intent(in)            :: no,nv,nb
    type(lsitem),intent(inout)    :: MyLsItem
    integer,intent(in)            :: iter 

    !OUTPUT
    !******
    type(tensor),intent(inout)    :: rho1,rho2
 
    !LOCAL INTERMEDIATES
    !*******************
    type(tensor)                  :: tmp1
    type(tensor)                  :: tmp2
    type(tensor)                  :: goovv,gooov,gvooo,goooo,gvoov
    type(tensor)                  :: lovov,lvoov,lovoo
    type(tensor)                  :: t1Fov,t1Fvv,t1Foo
    type(tensor)                  :: R2
    type(tensor)                  :: X1,X2,X3
    type(tensor)                  :: X4
    type(tensor)                  :: X5,X6,X7
    type(tensor)                  :: R1
    type(tensor)                  :: integral
    type(tensor)                  :: gvvvv, govvv
    type(mpi_realk)               :: w1
    integer(kind=ls_mpik)         :: lg_me, mode
    character                     :: intspec(5)
    integer(kind=ls_mpik)         :: me,nnod
 
    !Service variables
    integer                       :: i,j,a,os,vs
    integer                       :: ABatched,BBatched
    integer                       :: blocklen
    logical                       :: master,local,bg,collective
 
    !INITIALIZE LOCAL INTERMEDIATES
    !******************************
    intspec = ['R','R','R','R','C']
    local   = .true.
    collective = .false.

#ifdef VAR_MPI
    local = infpar%lg_nodtot==1
#endif

    !DEBUG DEBUG DEBUG
    !Zero out omegas - only for debug!!!
    call tensor_zero(rho1)
    call tensor_zero(rho2)
    !DEBUG DEBUG DEBUG
    print *,'Safely arrived at get_ccsd_multipliers_parallel'
    print *,'On Input we have:'
    call print_norm(fo,"fo:",print_=.true.)
    call print_norm(rho1,"rho1:",print_=.true.)
    call print_norm(rho2,"rho2:",print_=.true.)
    call print_norm(m1,"m1:",print_=.true.)
    call print_norm(m2,"m2:",print_=.true.)
    call print_norm(t1,"t1:",print_=.true.)
    call print_norm(t2,"t2:",print_=.true.)
    !DEBUG DEBUG DEBUG

    !GET SLAVES
#ifdef VAR_MPI
    me   = infpar%lg_mynum
    nnod = infpar%lg_nodtot
    mode = MPI_MODE_NOCHECK
    if(.not.local.and.me == infpar%master)then
      call get_slaves_ccsd_multipliers_parallel(rho1,rho2,integral,&
                                           &t1,t2,m1,m2,&
                                           &xo,yo,xv,yv,&
                                           &fo,iter)
    endif 
    print *,"TEST rho1",associated(rho1%access_type)
    rho1%access_type       = AT_ALL_ACCESS
    print *,"TEST rho2",associated(rho2%access_type)
    rho2%access_type       = AT_ALL_ACCESS
    !print *,"TEST tmp1",associated(tmp1%access_type)
    !tmp1%access_type       = AT_ALL_ACCESS
    !print *,"TEST rho2",associated(rho2%access_type)
    !integral%access_type   = AT_ALL_ACCESS
    t1%access_type         = AT_ALL_ACCESS
    t2%access_type         = AT_ALL_ACCESS
    m1%access_type         = AT_ALL_ACCESS
    m2%access_type         = AT_ALL_ACCESS
    xo%access_type         = AT_ALL_ACCESS
    yo%access_type         = AT_ALL_ACCESS
    xv%access_type         = AT_ALL_ACCESS
    yv%access_type         = AT_ALL_ACCESS
    fo%access_type         = AT_ALL_ACCESS
    if(.not.local) call tensor_lock_local_wins(rho2,'e',mode)
#endif

    !********************************
    !Get all intermediates
    !******************************** 
    !Get X5 and X2 initialized 
    call tensor_ainit(X5, [nv,no,no,no], 4, local=local, atype="TDAR", tdims=[nv,no,no,no] )
    call tensor_ainit(X2, [nv,nv], 2, local=local, atype="TDAR", tdims=[nv,nv] )
    call tensor_contract(X2,'X2(fe)=z2(dkfl)t2(dkel)',m2,t2)
    
    !Get needed Fock intermediates
    call tensor_ainit(tmp1, [nb,no], 2, local=local, atype='TDAR',tdims=[nb,no])
    call tensor_ainit(tmp2, [nb,nv], 2, local=local, atype='TDAR',tdims=[nb,nv])
    call tensor_ainit(t1Foo, [no,no], 2, local=local, atype='TDAR',tdims=[no,no])
    call tensor_ainit(t1Fov, [no,nv], 2, local=local, atype='TDAR',tdims=[no,nv])
    call tensor_ainit(t1Fvv, [nv,nv], 2, local=local, atype='TDAR',tdims=[nv,nv])
    call tensor_contract(tmp1,'T(alpha,i) = F(alpha,beta)*X(beta,i)',fo,yo)
    call tensor_contract(t1Foo,'F(i,j) = X(alpha,i)*T(alpha,j)',xo,tmp1)
    call tensor_contract(tmp2,'T(alpha,a) = F(alpha,beta)*X(beta,a)',fo,yv)
    call tensor_contract(t1Fov,'F(i,a) = X(alpha,i)*T(alpha,a)',xo,tmp2)
    call tensor_contract(t1Fvv,'F(a,b) = X(alpha,a)*T(alpha,b)',xv,tmp2)
    call print_norm(t1Foo,"t1Foo:",print_=.true.)
    call print_norm(t1Fov,"t1Fov:",print_=.true.)
    call print_norm(t1Fvv,"t1Fvv:",print_=.true.)
    call tensor_free(tmp2)
    call tensor_free(tmp1)

    !Get classes of MO integrals
    call print_norm(govov,"govov on input:",print_=.true.)
    call tensor_ainit(goovv, [no,no,nv,nv], 4, local=local, atype="TDAR", tdims=[no,no,nv,nv] )
    call get_mo_integral_par(goovv,xo,yo,xv,yv,mylsitem,intspec,local,collective)
    call print_norm(goovv,"goovv:",print_=.true.)
    call tensor_ainit(gooov, [no,no,no,nv], 4, local=local, atype="TDAR", tdims=[no,no,no,nv] )
    call get_mo_integral_par(gooov,xo,yo,xo,yv,mylsitem,intspec,local,collective)
    call print_norm(gooov,"gooov:",print_=.true.)
    call tensor_ainit(gvooo, [nv,no,no,no], 4, local=local, atype="TDAR", tdims=[nv,no,no,no] )
    call get_mo_integral_par(gvooo,xv,yo,xo,yo,mylsitem,intspec,local,collective)
    call print_norm(gvooo,"gvooo:",print_=.true.)
    call tensor_ainit(goooo, [no,no,no,no], 4, local=local, atype="TDAR", tdims=[no,no,no,no] )
    call get_mo_integral_par(goooo,xo,yo,xo,yo,mylsitem,intspec,local,collective)
    call print_norm(goooo,"goooo:",print_=.true.)
    
    !Get classes of L
    call tensor_ainit(lovov, [no,nv,no,nv], 4, local=local, atype="TDAR", tdims=[no,nv,no,nv] )
    call tensor_add(lovov, 2.0E0_realk,govov, a = 0.0E0_realk)
    call tensor_add(lovov,-1.0E0_realk,govov, order=[1,4,3,2] )
    call print_norm(lovov,"lovov:",print_=.true.)

    call tensor_ainit(gvoov, [nv,no,no,nv], 4, local=local, atype="TDAR", tdims=[nv,no,no,nv] )
    call get_mo_integral_par(gvoov,xv,yo,xo,yv,mylsitem,intspec,local,collective)
    call print_norm(gvoov,"gvoov:",print_=.true.)
    call tensor_ainit(lvoov, [nv,no,no,nv], 4, local=local, atype="TDAR", tdims=[nv,no,no,nv] )
    call tensor_add(lvoov, 2.0E0_realk,gvoov, a = 0.0E0_realk)
    call tensor_free(gvoov)
    !call tensor_ainit(gvvoo, [nv,nv,no,no], 4, local=local, atype="TDAR", tdims=[nv,nv,no,no] )
    !call get_mo_integral_par(gvvoo,xv,yv,xo,yo,mylsitem,intspec,local,collective)
    !call print_norm(gvvoo,"gvvoo:",print_=.true.)
    !call tensor_add(lvoov,-1.0E0_realk,gvvoo, order=[1,4,3,2] )
    call tensor_add(lvoov,-1.0E0_realk,goovv, order=[3,2,1,4] )
    call print_norm(lvoov,"lvoov:",print_=.true.)
    !call tensor_free(gvvoo)

    !Redundant by symmetry
    !call tensor_ainit(looov, [no,no,no,nv], 4, local=local, atype="TDAR", tdims=[no,no,no,nv] )
    !call tensor_add(looov, 2.0E0_realk,gooov, a = 0.0E0_realk)
    !call tensor_ainit(govoo, [no,nv,no,no], 4, local=local, atype="TDAR", tdims=[no,nv,no,no] )
    !call get_mo_integral_par(govoo,xo,yv,xo,yo,mylsitem,intspec,local,collective)
    !call print_norm(govoo,"govoo:",print_=.true.)
    !call tensor_add(looov,-1.0E0_realk,govoo, order=[1,4,3,2] )
    !call print_norm(looov,"looov:",print_=.true.)

    call tensor_ainit(lovoo, [no,nv,no,no], 4, local=local, atype="TDAR", tdims=[no,nv,no,no] )
    call tensor_add(lovoo, 2.0E0_realk,gooov, order=[3,4,1,2], a = 0.0E0_realk)
    call tensor_add(lovoo,-1.0E0_realk,gooov, order=[1,4,3,2] )
    call print_norm(lovoo,"lovoo:",print_=.true.)

    !********************************
    !Do the contructions in batches
    !******************************** 

    !Here loop over two batched virtual indices must be started
    !DEBUG - so far:  
    blocklen = nb
 
    !start loop over 2 batced MO virtual indecies 
    do ABatched = 1, nb, blocklen
      do BBatched = 1, nb, blocklen

        !Calculate 4 batched MO integrals
        !******************************** 
        bg = mem_is_background_buf_init()
        !call tensor_ainit(integral, [no,nv,no,nv], 4, local=local, atype='TDAR', tdims=[os,vs,os,vs], bg=bg )
        !call tensor_zero(integral)
        !call get_4_batched_mo_int_par_debug(integral,xo,xv,yo,yv,MyLsItem,intspec,local)

        !DEBUG DEBUG DEBUG
        if(master.and.DECinfo%print_small_calc)then
        write(DECinfo%output,*) 'Before get_4_batched_mo_int_par'
        endif
        !DEBUG DEBUG DEBUG

        call get_4_batched_mo_int_par(gvvvv,govvv,xo,xv,yo,yv,X4,MyLsItem,intspec,local)

        call print_norm(m2%elm1,nv*no*nv*no*i8,"m2:")
        call print_norm(govvv%elm1,no*nv*nv*nv*i8,"govvv:")
        call print_norm(gvvvv%elm1,nv*nv*nv*nv*i8,"gvvvv:")
        call print_norm(X4%elm1,nv*no*nv*nv*i8,"X4 after batching:")

        !DEBUG DEBUG DEBUG
        if(master.and.DECinfo%print_small_calc)then
        write(DECinfo%output,*) 'After get_4_batched_mo_int_par'
        endif
        !DEBUG DEBUG DEBUG
      
        !Calculate the intermediates
        !******************************** 
        print *,rho2%itype,m2%itype,gvvvv%itype, TT_DENSE
        print *,rho2%mode,m2%mode,gvvvv%mode
        call tensor_contract(rho2,'R2(aibj)+=alpha*m2(cidj)g(cadb)',m2,gvvvv,alpha=0.5E0_realk)
        !call tensor_contract(rho2,'R2(baji)+=m2(cidj)g(cadb)*alpha',m2,gvvvv,alpha=0.5E0_realk) 
        call print_norm(rho2,"rho2:",print_=.true.)
        !destroy integral gcadb now!
        call tensor_free(gvvvv)
       
        !X4 intermediate 
        call tensor_contract(X4,'X4(dkea)+=t2(djfk)g(jfea)*alpha',t2,govvv,alpha=-1.0E0_realk)
        call tensor_contract(X4,'X4(dkea)+=t2(ejfk)g(jadf)*alpha',t2,govvv,alpha=-1.0E0_realk)
        call tensor_contract(X4,'X4(dkea)+=t2(dkfj)g(jfea)*alpha',t2,govvv,alpha= 2.0E0_realk) 
        call tensor_contract(X4,'X4(dkea)+=t2(dkfj)g(jaef)*alpha',t2,govvv,alpha=-1.0E0_realk) 
        call print_norm(X4,"rho f 3",print_=.true.)

        !R2 intermediate 
        call tensor_contract(rho2,'R2(aibj)+=m1(cj)g(iacb)*alpha',m1,govvv,alpha= 2.0E0_realk)
        call tensor_contract(rho2,'R2(aibj)+=m1(cj)g(ibca)*alpha',m1,govvv,alpha=-1.0E0_realk)
        !call tensor_contract(rho2,'R2(abij)+=m1(cj)g(iacb)*alpha',m1,govvv,alpha= 2.0E0_realk) 
        !call tensor_contract(rho2,'R2(abij)+=m1(cj)g(ibca)*alpha',m1,govvv,alpha=-1.0E0_realk) 
        call print_norm(rho2,"rho2:",print_=.true.)

        !R1 intermediate
        call tensor_contract(rho1,'R1(ai)+=X2(cb)g(iacb)*alpha',X2,govvv,alpha= 2.0E0_realk)
        call tensor_contract(rho1,'R1(ai)+=X2(cb)g(ibca)*alpha',X2,govvv,alpha=-1.0E0_realk)
        call print_norm(rho1,"rho f 1:",print_=.true.)
        call tensor_contract(rho1,'R1(ai)+=m2(dkei)X4(dkea)',m2,X4,force_sync=.true.) 
        call print_norm(rho1,"rho e - 1 (21DC)",print_=.true.)

        !if (v4!=v2) 
        !call tensor_contract(rho1,'R1(ai)+=m2(dkei)X4(dkea)',m2,X4,force_sync=.true.) 
        !call print_norm(rho1,"rho1:",print_=.true.)
        !destroy X4(dkea)
        call tensor_free(X4)

        !X5 intermediate
        call tensor_contract(X5,'X5(dkil)=t2(fkel)g(iedf)*alpha',t2,govvv,alpha=-1.0E0_realk,force_sync=.true.) 
        call print_norm(X5,"X5:",print_=.true.)
        !destroy g(jfea) 
        call tensor_free(govvv)

      enddo 
    enddo

    call tensor_contract(rho1,'R1(ai)+=F(ei)X2(ae)*alpha',t1Fov,X2,alpha=-1.0E0_realk)
    call print_norm(rho1,"rho1:",print_=.true.)

    !o3v3 contractions:
    !******************
    call tensor_ainit(X1,[nv,no,no,nv],4,local=local,atype="TDAR",tdims=[nv,no,no,nv] )
    !L:o2v2(ovov)
    call tensor_contract(X1,'X1(bkia)= t2(bkdl)L(ldia)*alpha',t2,lovov,alpha=2.0E0_realk)    
    call tensor_contract(X1,'X1(bkia)+=t2(bldk)L(ldia)*alpha',t2,lovov,alpha=-1.0E0_realk)
    !L:o2v2(voov)
    call tensor_add(X1,1.0E0_realk,lvoov)
    call tensor_contract(rho1,'R1(ai)+=z1(bk)X1(bkia)',m1,X1)
    call print_norm(rho1,"rho1:",print_=.true.)

    call tensor_contract(X1,'X1(eimb)=t2(enfm)g(nbif)*alpha',t2,govov,alpha=-1.0E0_realk)
    !Patrick - how the order works?
    call tensor_add(X1,1.0E0_realk,goovv,order=[2,3,1,4])
    call tensor_contract(rho2,'R2(aibj)+=z2(amej)X1(eimb)*alpha',m2,X1,alpha=-1.0E0_realk)
    !call tensor_contract(rho2,'R2(abij)+=z2(bmei)X1(ejma)*alpha',m2,X1,alpha=-1.0E0_realk)
    call tensor_contract(rho2,'R2(aibj)+=z2(ajem)X1(eimb)*alpha',m2,X1,alpha=-0.5E0_realk)
    !call tensor_contract(rho2,'R2(abij)+=z2(biem)X1(ejma)*alpha',m2,X1,alpha=-0.5E0_realk)
 
    call tensor_contract(X1,'X1(emjb) =t2(emfn)L(nfjb)*alpha',t2,lovov,alpha=2.0E0_realk)
    call tensor_contract(X1,'X1(emjb)+=t2(enfm)L(nfjb)*alpha',t2,lovov,alpha=-1.0E0_realk)
    call tensor_add(X1,1.0E0_realk,lvoov)
    call tensor_contract(rho2,'R2(aibj)+=z2(aiem)X1(emjb)',m2,X1)
    !call tensor_contract(rho2,'R2(abij)+=z2(bjem)X1(emia)',m2,X1)
    call tensor_contract(rho2,'R2(aibj)+=z2(ajem)X1(emib)*alpha',m2,X1,alpha=-0.5E0_realk)
    !call tensor_contract(rho2,'R2(abij)+=z2(biem)X1(emja)*alpha',m2,X1,alpha=-0.5E0_realk)
    call tensor_free(X1)

    !# o4v2 contractions:
    !********************
    call tensor_contract(X5,'X5(dkil)+=t2(dkfj)L(jfil)*alpha',t2,lovoo,alpha=-1.0E0_realk)
    call tensor_contract(X5,'X5(dkil)+=t2(djfl)g(jkif)',t2,gooov)
    call tensor_contract(X5,'X5(dkil)+=t2(djfk)g(iljf)',t2,gooov)
    !call tensor_free(gooov)
    call tensor_add(X5,-1.0E0_realk,gvooo)
    call tensor_contract(rho1,'R1(ai)+=z2(dkal)X5(dkil)',m2,X5)
    call print_norm(rho1,"rho g terms 1-3 (21H)",print_=.true.)
    call tensor_free(X5)

    call tensor_ainit(X6,[no,no,no,no],4,local=local,atype="TDAR",tdims=[no,no,no,no] )
    call tensor_contract(X6,'X6(kijl)=z2(dkei)t2(djel)',m2,t2)
    call tensor_contract(rho1,'R1(ai)+=X6(kijl)g(jkla)',X6,gooov)

    call tensor_contract(X6,'X6(jnim)=t2(fnem)g(jfie)',t2,govov)
    call tensor_add(X6,1.0E0_realk,goooo)
    call tensor_contract(rho2,'R2(aibj)+=z2(ambn)X6(jnim)*alpha',m2,X6,alpha=0.5E0_realk)
    !call tensor_contract(rho2,'R2(abij)+=z2(bman)X6(injm)*alpha',m2,X6,alpha=0.5E0_realk)

    call tensor_contract(X6,'X6(ijmn)=z2(cidj)t2(cmdn)',m2,t2)
    call tensor_contract(rho2,'R2(aibj)+=X6(ijmn)g(manb)*alpha',X6,govov,alpha=0.5E0_realk)
    !call tensor_contract(rho2,'R2(abij)+=X6(jimn)g(mbna)*alpha',X6,govov,alpha=0.5E0_realk)
    call tensor_free(X6)

    !# 5th power contractions:
    !*************************
    !#L:o2v2(ovov)
    call tensor_contract(X2,'X2(ba)=t2(dlbk)L(ldka)*alpha',t2,lovov,alpha=-1.0E0_realk)        
    call tensor_add(X2,1.0E0_realk,t1Fvv)
    call tensor_contract(rho1,'R1(ai)+=z1(bi)X2(ba)',m1,X2)

    call tensor_contract(X2,'X2(af)=z2(eman)t2(emfn)',m2,t2)
    call tensor_contract(rho2,'R2(aibj)+=L(ifjb)X2(af)*alpha',lovov,X2,alpha=-1.0E0_realk)
    !call tensor_contract(rho2,'R2(abij)+=L(jfia)X2(bf)*alpha',lovov,X2,alpha=-1.0E0_realk)

    call tensor_contract(X2,'X2(eb)=t2(fnem)L(nfmb)*alpha',t2,lovov,alpha=-1.0E0_realk)
    call tensor_add(X2,1.0E0_realk,t1Fvv)
    call tensor_contract(rho2,'R2(aibj)+=z2(aiej)X2(eb)',m2,X2)
    !call tensor_contract(rho2,'R2(abij)+=z2(bjei)X2(ea)',m2,X2)
    call tensor_free(X2)

    call tensor_ainit(X3,[no,no],2,local=local,atype="TDAR",tdims=[no,no] )
    !#L:o2v2(ovov)
    call tensor_contract(X3,'X3(ij)=t2(djbk)L(kbid)',t2,lovov)            
    call tensor_add(X3,1.0E0_realk,t1Foo)
    call tensor_contract(rho1,'R1(ai)+=z1(aj)X3(ij)*alpha',m1,X3,alpha=-1.0E0_realk)

    call tensor_contract(X3,'X3(jl)=z2(dkej)t2(dkel)',m2,t2)
    !#L:o3v1(ooov)
    call tensor_contract(rho1,'R1(ai)+=L(ialj)X3(jl)*alpha',lovoo,X3,alpha=-1.0E0_realk)           
    call tensor_contract(rho1,'R1(ai)+=F(la)X3(il)*alpha',t1Fov,X3,alpha=-1.0E0_realk)
    call print_norm(rho1,"rho1 L*X3:",print_=.true.)

    call tensor_contract(X3,'X3(jn)=z2(emfj)t2(emfn)',m2,t2)
    call tensor_contract(rho2,'R2(aibj)+=L(ianb)X3(jn)*alpha',lovov,X3,alpha=-1.0E0_realk)
    !call tensor_contract(rho2,'R2(abij)+=L(jbna)X3(in)*alpha',lovov,X3,alpha=-1.0E0_realk)

    call tensor_contract(X3,'X3(jn)=t2(fnem)L(mejf)',t2,lovov)
    call tensor_add(X3,1.0E0_realk,t1Foo)
    call tensor_contract(rho2,'R2(aibj)+=z2(aibn)X3(jn)*alpha',m2,X3,alpha=-1.0E0_realk)
    !call tensor_contract(rho2,'R2(abij)+=z2(bjan)X3(in)*alpha',m2,X3,alpha=-1.0E0_realk)
    call tensor_free(X3)

    call tensor_contract(rho2,'R2(aibj)+=z1(ak)L(jbik)*alpha',m1,lovoo,alpha=-1.0E0_realk)
    !call tensor_contract(rho2,'R2(abij)+=z1(bk)L(iajk)*alpha',m1,lovoo,alpha=-1.0E0_realk)

    !# 4th power contractions:
    !*************************
    call tensor_contract(rho2,'R2(aibj)+=z1(ai)F(jb)*alpha',m1,t1Fov,alpha=2.0E0_realk) 
    !call tensor_contract(rho2,'R2(abij)+=z1(bj)F(ia)*alpha',m1,t1Fov,alpha=2.0E0_realk)
    call tensor_contract(rho2,'R2(aibj)+=z1(aj)F(ib)*alpha',m1,t1Fov,alpha=-1.0E0_realk)
    !call tensor_contract(rho2,'R2(abij)+=z1(bi)F(ja)*alpha',m1,t1Fov,alpha=-1.0E0_realk)

    print *,'Done with computations'
    
    !PERMUTE
    !*********************
    call tensor_ainit(X6,[nv,no,nv,no],4,local=local,atype="TDAR",tdims=[no,no,no,no] )
    call tensor_cp_data(rho2, X6)
    call tensor_add(rho2,1.0E0_realk,X6,order=[3,4,1,2])
    call tensor_free(X6)

    !ADD RIGHT HAND SIDES 
    !********************
    call print_norm(rho1,"singles end",print_=.true.)
    call print_norm(rho2,"rho2 without RHS:",print_=.true.)
    call tensor_add(rho2,2.0E0_realk,Lovov,order=[2,1,4,3])
    call tensor_add(rho1,2.0E0_realk,t1Fov)
    call print_norm(rho1,"R1+RHS",print_=.true.)
    call print_norm(rho2,"R2+RHS",print_=.true.)


#ifdef VAR_MPI
    if(.not.local) call tensor_unlock_local_wins(rho2)
    rho1%access_type       = AT_MASTER_ACCESS
    rho2%access_type       = AT_MASTER_ACCESS
    !tmp1%access_type       = AT_MASTER_ACCESS
    !integral%access_type   = AT_MASTER_ACCESS
    t1%access_type         = AT_MASTER_ACCESS
    t2%access_type         = AT_MASTER_ACCESS
    m1%access_type         = AT_MASTER_ACCESS
    m2%access_type         = AT_MASTER_ACCESS
    xo%access_type         = AT_MASTER_ACCESS
    yo%access_type         = AT_MASTER_ACCESS
    xv%access_type         = AT_MASTER_ACCESS
    yv%access_type         = AT_MASTER_ACCESS
    fo%access_type         = AT_MASTER_ACCESS
#endif

  end subroutine get_ccsd_multipliers_parallel
 
  !> ----------------------------------------------------------------
  !> \brief Construct the 4 index batched MO integrals 
  !> ON INPUT
  !>            trafo1-trafo4   - transformation matricies
  !>            mylsitem        - integral specs
  !>            m1, m2          - 
  !>            m1, m2          - 
  !> ON OUTPUT
  !>            integral        - 4-index-batched integrals 
  !> \author Dmytro Bykov and Patrick Ettenhuber 
  !> \start date   JAN 2016
  !> ----------------------------------------------------------------
  subroutine get_4_batched_mo_int_par(gvvvv,govvv,trafo1,trafo2,trafo3,trafo4,X4,mylsitem,INTSPEC,local)

    implicit none

    !INPUT declarations
    !******************
    type(tensor), intent(in)     :: trafo1,trafo2,trafo3,trafo4
    !type(tensor), intent(inout)  :: trafo1,trafo2,trafo3,trafo4
    type(lsitem), intent(inout)  :: mylsitem
    character,    intent(inout)  :: INTSPEC(5)
    logical,      intent(in)     :: local
    
    !OUTPUT
    !******
    type(tensor), intent(inout)  :: gvvvv
    type(tensor), intent(inout)  :: govvv
    type(tensor), intent(inout)  :: X4

    !LOCAL INTERMEDIATES
    !*******************
    !Integral stuff
    logical :: save_cs_screen, save_ps_screen
    integer :: alphaB,gammaB,dimAlpha,dimGamma
    integer :: MinAObatch
    integer :: idx,nb,no,nv,n1,n2,n3,n4
    integer :: m,n,j
    integer :: fa,fg,la,lg,i,k,myload,nba,nbg,biA,biG,bsA,bsG
    logical :: doscreen
    type(DecAObatchinfo),pointer :: AOGammabatchinfo(:)
    type(DecAObatchinfo),pointer :: AOAlphabatchinfo(:)
    integer :: iAO,nAObatches,AOGammaStart,AOGammaEnd,AOAlphaStart,AOAlphaEnd,iprint
    logical :: MoTrans, NoSymmetry,SameMol
    type(batchtoorb), pointer :: batch2orbAlpha(:)
    type(batchtoorb), pointer :: batch2orbGamma(:)
    integer, pointer :: orb2batchAlpha(:), batchsizeAlpha(:), batchindexAlpha(:)
    integer, pointer :: orb2batchGamma(:), batchsizeGamma(:), batchindexGamma(:)
    logical :: fullRHS
    integer :: MaxAllowedDimAlpha,MaxActualDimAlpha,nbatchesAlpha
    integer :: MaxAllowedDimGamma,MaxActualDimGamma,nbatchesGamma
    real(realk), pointer :: w1(:),w2(:)
    real(realk), pointer :: g1v(:),g2v(:)
    real(realk), pointer :: g1vtmp(:),g2vtmp(:)
    real(realk) :: MemFree,nrm, MemToUse
    integer(kind=long) :: maxsize
    logical :: master
    integer(kind=ls_mpik) :: me, nnod
    integer               :: lenI2, modeBidx(2), modeBdim(2), el,jobidx,pos, bidx, bpos
    integer, pointer      :: jobdist(:)
    type(c_ptr)           :: jobdistc
    integer(kind=ls_mpik) :: jobdistw
    integer(kind=long) :: w1size, w2size
    logical :: use_bg_buf, mem_saving
    integer :: nbuffs

    type(tensor) :: Cint, int1, int2 

    integer :: ndimA,  ndimB,  ndimC,  ndimD
    integer :: ndimAs, ndimBs, ndimCs, ndimDs
    integer :: startA, startB, startC, startD
    integer :: dims(4), tdim(4), starts(4), order4(4), buf_done, buf_sent, tilenr
    integer(kind=8) :: nbu
    integer(kind=ls_mpik),pointer :: req(:)
#ifdef VAR_MPI
    integer(kind=ls_mpik), parameter :: mode = MPI_MODE_NOCHECK
#endif
    integer :: blocklen
    !integer :: NewAlpha, NewBeta, NewGamma, NewDelta
    integer :: AlphaBatched, BetaBatched
    integer :: GammaBatched, DeltaBatched
    integer :: BatchdimAlpha, BatchdimBeta, BatchdimGamma, BatchdimDelta

    !INITIALIZATIONS
    !***************
    master        = .true.
    me            = 0
    nnod          = 1
#ifdef VAR_MPI
    master        = (infpar%lg_mynum == infpar%master)
    me            = infpar%lg_mynum
    nnod          = infpar%lg_nodtot
#endif

    if(.not.local)then
       nbuffs         = gvvvv%ntpm(4)
    else
       nbuffs         = 2
    endif

    !initialize the batch dimensions
    !DEBUG DEBUG DEBUG
    !so far just without any batching
    nb = trafo1%dims(1)
    n1 = trafo1%dims(2)
    n2 = trafo2%dims(2)
    n3 = trafo3%dims(2)
    n4 = trafo4%dims(2)
    !DEBUG DEBUG DEBUG

    IF(DECinfo%useIchor)THEN
       iprint     = 0       !print level for Ichor Integral code
       MoTrans    = .FALSE. !Do not transform to MO basis! 
       NoSymmetry = .FALSE. !Use Permutational Symmetry! 
       SameMol    = .TRUE.  !Same molecule on all centers of the 4 center 2 electron integral
       !Determine the full number of AO batches - not to be confused with the batches of AOs
       !Required by the MAIN_ICHORERI_DRIVER unless all four dimensions are batched 
       iAO = 1
       call determine_Ichor_nAObatches(mylsitem%setting,iAO,'R',nAObatches,DECinfo%output)
       nullify(AOGammabatchinfo)
       nullify(AOalphabatchinfo)    
    ELSE
       doscreen = MyLsItem%setting%scheme%cs_screen.OR.MyLsItem%setting%scheme%ps_screen
       nullify(orb2batchAlpha)
       !nullify(batchdimAlpha)
       nullify(batchsizeAlpha)
       nullify(batch2orbAlpha)
       nullify(batchindexAlpha)
       nullify(orb2batchGamma)
       !nullify(batchdimGamma)
       nullify(batchsizeGamma)
       nullify(batch2orbGamma)
       nullify(batchindexGamma)
    ENDIF
#ifdef VAR_MPI
    if(master)then
       print *,"IMPLEMENT YOUR OWN GET_SLAVES_HERE routine"
    endif
#endif
    !==================================================
    !                  Batch construction             !
    !==================================================

    use_bg_buf = mem_is_background_buf_init()
    if(use_bg_buf)then
       nbu = mem_get_bg_buf_free()
#ifdef VAR_MPI
       call lsmpi_reduce_min(nbu,infpar%master,infpar%lg_comm)
#endif
    else
       nbu = 0
    endif
    
    ! Get free memory and determine maximum batch sizes
    ! -------------------------------------------------
    if(master)then

       IF(DECinfo%useIchor)THEN
          !Determine the minimum allowed AObatch size MinAObatch
          !In case of pure Helium atoms in cc-pVDZ ((4s,1p) -> [2s,1p]) MinAObatch = 3 (Px,Py,Pz)
          !In case of pure Carbon atoms in cc-pVDZ ((9s,4p,1d) -> [3s,2p,1d]) MinAObatch = 6 (the 2*(Px,Py,Pz))
          !In case of pure Carbon atoms in 6-31G   ((10s,4p) -> [3s,2p]) MinAObatch = 3 (Px,Py,Pz) 
          !'R'  !Specifies that it is the Regular AO basis that should be batched
          iAO = 4 !the center that the batching should occur on (they are all the same in this case)  
          call determine_MinimumAllowedAObatchSize(MyLsItem%setting,iAO,'R',MinAObatch)
       ELSE
          call determine_maxBatchOrbitalsize(DECinfo%output,MyLsItem%setting,MinAObatch,'R')
       ENDIF

       call get_currently_available_memory(MemFree)
       
       print *,"Implement your own memory estimation here if necessary"
    endif

    if(.not.local)then
       gvvvv%access_type = AT_ALL_ACCESS
       govvv%access_type = AT_ALL_ACCESS
       trafo1%access_type   = AT_ALL_ACCESS
       trafo2%access_type   = AT_ALL_ACCESS
       trafo3%access_type   = AT_ALL_ACCESS
       trafo4%access_type   = AT_ALL_ACCESS
#ifdef VAR_MPI
       call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
       call ls_mpi_buffer(nbuffs,infpar%master)
       call ls_mpi_buffer(INTSPEC,5,infpar%master)
       call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
#endif
    endif

    !DEBUG
    !full basis dim so far
    MaxActualDimAlpha = nb
    MaxActualDimGamma = nb
    save_cs_screen = mylsitem%setting%SCHEME%CS_SCREEN
    save_ps_screen = mylsitem%setting%SCHEME%PS_SCREEN
    !DEBUG DEBUG DEBUG
    !strange way saying doscreen = false?
    mylsitem%setting%SCHEME%CS_SCREEN = .FALSE.
    mylsitem%setting%SCHEME%PS_SCREEN = .FALSE.
    doscreen = mylsitem%setting%SCHEME%CS_SCREEN.OR.mylsitem%setting%SCHEME%PS_SCREEN

    w1size = nb**4
    w2size = nb**4

    maxsize = w1size + w2size
    
    if(master)then
       print *,"INFO(get_lhtr_test): Getting Alpha:",MaxActualDimGamma," Gamma:",MaxActualDimGamma
       print *,"INFO(get_lhtr_test): with elements:",maxsize,"in buffer",nbu
    endif

    if( use_bg_buf ) then
       if(maxsize > nbu) then
          print *, "Warning(get_lhtr_test):  This should not happen, if the memory counting is correct&
             &, Node:",me," requests ",maxsize," in buffer ",nbu
          !call mem_change_background_alloc(maxsize*8_long)
       endif

       call mem_pseudo_alloc( w1, w1size )
       call mem_pseudo_alloc( w2, w2size )
    else
       call mem_alloc( w1, w1size )
       call mem_alloc( w2, w2size )
    endif

    !First touch
    w1(1) = 0.0E0_realk
    w2(1) = 0.0E0_realk
    
    do i=1,w1size
      w1(i)=0.0E0_realk
    enddo

    !DEBUG DEBUG DEBUG
    nbatchesAlpha = 1
    nbatchesGamma = 1
    !DEBUG DEBUG DEBUG
    !ALL nodes go through the loops together
    lenI2 = nbatchesAlpha*nbatchesGamma
    call mem_alloc(jobdist,lenI2)
    myload   = 0
    jobdist  = me

    call mem_alloc(jobdist,nbatchesAlpha*nbatchesGamma)
    jobdist = 0

    myload = 0
    fullRHS = nbatchesGamma.EQ.1.AND.nbatchesAlpha.EQ.1

    gammaB   = 0
    alphaB   = 0
    modeBdim = [nbatchesAlpha,nbatchesGamma]
    jobidx   = 0
    buf_sent = 0
    buf_done = 0

    !DEBUG DEBUG DEBUG
    !only one go through the integral loop 
    !must be changed accordingly to avail memory
    blocklen = nb
    !DEBUG DEBUG DEBUG

    !DEBUG 
    !So far just the size of a basis
    ndimA = nb
    ndimB = nb
    ndimC = nb
    ndimD = nb

    no = n1
    nv = n2

    print *, "no and nv", n1, "and", n2

    print *,"are we distributed",local
    call tensor_ainit( Cint, [nb,nb,nb,nb], 4, local=local, atype="TDAR", tdims=[nb,nb,nb,nb] )

    do AlphaBatched = 1, nb, blocklen
       do BetaBatched = 1, nb, blocklen

         call tensor_ainit( X4, [nv,no,nv,nv], 4, local=local, atype="TDAR", tdims=[nv,no,nv,nv] ) 
         call tensor_zero(X4)

       !if(DECinfo%PL>2)then
       !      write (*, '("Rank",I3," starting job (",I3,"/",I3,",",I3,"/",I3,")")') &
       !         & me,alphaB,nbatchesAlpha,gammaB,nbatchesGamma
       !endif

       !call time_start_phase(PHASE_WORK, twall = time_int1 )

       !start loop over 2 batced AO indecies 
       do GammaBatched = 1, nb, blocklen
          do DeltaBatched = 1, nb, blocklen

             BatchDimAlpha  = blocklen
             BatchDimBeta   = blocklen
             BatchDimGamma  = blocklen
             BatchDimDelta  = blocklen

             !DEBUG 
             !must be changed to proper starting values
             startA = AlphaBatched
             startB = BetaBatched
             startC = GammaBatched
             startD = DeltaBatched

             call II_GET_ERI_INTEGRALBLOCK_INQUIRE(DECinfo%output,DECinfo%output,Mylsitem%setting,&
                & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
                & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC)

             call II_GET_ERI_INTEGRALBLOCK(DECinfo%output,DECinfo%output,Mylsitem%setting,&
                  & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
                  & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC,Cint%elm1,w2,&
                  & DECinfo%IntegralThreshold,DECinfo%useIchor)

             call print_norm(Cint%elm1,nb**4*i8,"Test norm:")

             m  = nb*nb*nb
             !nv = trafo4%dims(2)
             !no = trafo1%dims(2)
             
             !call mem_alloc( g1vtmp, nb*nb*nb*nv )
             !call mem_alloc( g1v, nb*nb*nb*nv )
             !call tensor_ainit( int1, [nb,nb,nb,nv], 4, local=local, atype="TDAR", tdims=[nb,nb,nb,nv] ) 
             !call dgemm('n','t',m,nv,nb,1.0E0_realk,Cint%elm1,m,trafo4%elm1,nv,0.0E0_realk,int1%elm1,m)
             !call array_reorder_4d(1.0E0_realk,g1vtmp,nv,nb,nb,nb,[3,1,2,4],0.0E0_realk,g1v)
             !call mem_dealloc( g1vtmp )
             !call mem_alloc( g2v, nb*nb*nv*nv )
             !call dgemm('t','n',m,n,k,1.0E0_realk,g1v,m,trafo4%elm2,nb,0.0E0_realk,g2v,m)
             !call mem_dealloc( g1v )

             !DEBUG - Full dimensions everywhere so far 
             call print_norm(trafo3,"trafo:",print_=.true.)
             !call print_norm(Cint,"AOs:",print_=.true.)
             call tensor_ainit( int1, [nb,nb,nb,nv], 4, local=local, atype="TDAR", tdims=[nb,nb,nb,nv] ) 
             call tensor_contract(int1,'int1(ABGb)=Cint(ABGD)trafo4(Db)',Cint,trafo4,force_sync=.true.)
             call tensor_free(Cint)

             call print_norm(int1,"Test norm 1:",print_=.true.)

             call tensor_ainit( int2, [nb,nb,nv,nv], 4, local=local, atype="TDAR", tdims=[nb,nb,nv,nv] ) 
             call tensor_contract(int2,'int2(mndb)=int1(mnrb)trafo2(rd)',int1,trafo2)
             call tensor_free(int1)

             call print_norm(int2%elm1,nb*nb*nv*nv*i8,"Test norm 2:")

             call tensor_ainit( int1, [nb,no,nv,nv], 4, local=local, atype="TDAR", tdims=[nb,no,nv,nv] ) 
             call tensor_contract(int1,'int1(mkea)=int2(mnea)trafo3(nk)',int2,trafo3)
             call tensor_contract(X4,'X4(dkea)+=int1(Mkea)trafo2(Md)',int1,trafo2)
             call tensor_free(int1)

             call print_norm(X4%elm1,nv*no*nv*nv*i8," X4 test norm 2:")

             call tensor_ainit( int1, [nb,nv,nv,nv], 4, local=local, atype="TDAR", tdims=[nb,nv,nv,nv] ) 
             call tensor_contract(int1,'int1(madb)=int2(mndb)trafo4(na)',int2,trafo4)
             call tensor_free(int2)

             call print_norm(int1%elm1,nb*nv*nv*nv*i8,"Test norm 3:")

             call tensor_ainit( gvvvv, [nv,nv,nv,nv], 4, local=local, atype="TDAR", tdims=[nv,nv,nv,nv] ) 
             call tensor_contract(gvvvv,'gvvvv(cadb)=int1(madb)trafo2(mc)',int1,trafo2)

             call print_norm(gvvvv%elm1,nv*nv*nv*nv*i8,"Test norm 4:")

             call tensor_ainit( govvv, [no,nv,nv,nv], 4, local=local, atype="TDAR", tdims=[no,nv,nv,nv] ) 
             call tensor_contract(govvv,'govvv(jfea)=int1(mfea)trafo1(mj)',int1,trafo1)
             call tensor_free(int1)

             call print_norm(govvv%elm1,no*nv*nv*nv*i8,"Test norm 5:")

          enddo
       enddo

       enddo
    enddo

    print *,"TEST DONE"
    !stop 737

    ! Free integral stuff
    ! *******************
    mylsitem%setting%SCHEME%CS_SCREEN = save_cs_screen
    mylsitem%setting%SCHEME%PS_SCREEN = save_ps_screen

    if( use_bg_buf )then
       call mem_pseudo_dealloc( w2 )
       call mem_pseudo_dealloc( w1 )
    else
       call mem_dealloc( w2 )
       call mem_dealloc( w1 )
    endif

    call mem_dealloc(jobdist)

    if(.not.local)then
       gvvvv%access_type = AT_MASTER_ACCESS
       govvv%access_type = AT_MASTER_ACCESS
       trafo1%access_type = AT_MASTER_ACCESS
       trafo2%access_type = AT_MASTER_ACCESS
       trafo3%access_type = AT_MASTER_ACCESS
       trafo4%access_type = AT_MASTER_ACCESS
    endif

  end subroutine get_4_batched_mo_int_par

  !> ----------------------------------------------------------------
  !> \brief Service function to calculte MO integrals batched in all 
  !>        four indices 
  !> ON INPUT
  !>            trafo1-4        - transformation matrices 
  !>            mylsitem        - 
  !>            INTSPEC         -
  !>            local           -
  !> ON OUTPUT
  !>            integral        - MO integrals batched 
  !> \author Dmytro Bykov
  !> \date   DEC 2015
  !> ----------------------------------------------------------------
  subroutine get_4_batched_mo_int_par_debug(integral,&
                                      &trafo1,trafo2,trafo3,trafo4,&
                                      &mylsitem,&
                                      &INTSPEC,&
                                      &local)
                                     
 
    implicit none
 
    !INPUT
    !*******************
    type(tensor),intent(inout)  :: trafo1,trafo2,trafo3,trafo4
    type(lsitem), intent(inout) :: mylsitem
    character, intent(inout)    :: INTSPEC(5)
    logical, intent(in)         :: local
    logical                     :: collective
    
    !OUTPUT
    !*******************
    type(tensor),intent(inout)  :: integral
 
 !   !LOCAL INTERMEDIATES
 !   !*******************
 !   !Integral stuff
 !   logical :: save_cs_screen, save_ps_screen
 !
 !   integer :: alphaB, betaB,dimAlpha,dimBeta
 !   integer :: deltaB,gammaB,dimDelta,dimGamma
 !   integer :: GammaStart, GammaEnd, AlphaStart, AlphaEnd
 !   integer :: DeltaStart, DeltaEnd,  BetaStart, BetaEnd
 !
 !   integer :: dim1,dim2,dim3,MinAObatch
 !
 !   integer :: iorb,nthreads
 !   integer :: idx,nb,n1,n2,n3,n4,fa,fg,la,lg,i,j,k,myload,nba,nbg,biA,biG,bsA,bsG
 !   logical :: FoundInMem,doscreen
 !   type(DecAObatchinfo),pointer :: AOGammabatchinfo(:)
 !   type(DecAObatchinfo),pointer :: AOAlphabatchinfo(:)
 !   integer :: iAO,nAObatches,AOGammaStart,AOGammaEnd,AOAlphaStart,AOAlphaEnd,iprint
 !   logical :: MoTrans, NoSymmetry,SameMol
 !   type(batchtoorb), pointer :: batch2orbAlpha(:)
 !   type(batchtoorb), pointer :: batch2orbGamma(:)
 !   Character(80)        :: FilenameCS,FilenamePS
 !   Character(80),pointer:: BatchfilenamesCS(:,:)
 !   Character(80),pointer:: BatchfilenamesPS(:,:)
 !   integer, pointer :: orb2batchAlpha(:), batchsizeAlpha(:), batchindexAlpha(:)
 !   integer, pointer :: orb2batchGamma(:), batchsizeGamma(:), batchindexGamma(:)
 !   TYPE(DECscreenITEM)  :: DecScreen
 !   integer, pointer :: batchdimAlpha(:),batchdimGamma(:)
 !   logical :: fullRHS
 !
 !   integer :: MaxAllowedDimAlpha,MaxActualDimAlpha,nbatchesAlpha
 !   integer :: MaxAllowedDimBeta ,MaxActualDimBeta ,nbatchesBeta
 !   integer :: MaxAllowedDimGamma,MaxActualDimGamma,nbatchesGamma
 !   integer :: MaxAllowedDimDelta,MaxActualDimDelta,nbatchesDelta
 !
 !   real(realk), pointer :: w1(:),w2(:)
 !   real(realk) :: MemFree,nrm, MemToUse
 !   integer(kind=long) :: maxsize, addsize
 !   logical :: master
 !   integer(kind=ls_mpik) :: me, nnod
 !   integer               :: lenI2, modeBidx(2), modeBdim(2), el,jobidx,pos, bidx, bpos
 !   integer, pointer      :: jobdist(:)
 !   type(c_ptr)           :: jobdistc
 !   integer(kind=ls_mpik) :: jobdistw
 !   real(realk), pointer :: work(:)
 !   integer(kind=long) :: w1size, w2size
 !   real(realk), parameter :: fraction_of = 0.8E0_realk
 !   logical :: dynamic_load,completely_distributed, use_bg_buf, mem_saving
 !   integer :: nbuffs
 !   type(tensor) :: Cint, int1, int2, int3, t1_par, t2_par, t3_fa, t4_fg
 !   integer :: ndimA,  ndimB,  ndimC,  ndimD
 !   integer :: ndimAs, ndimBs, ndimCs, ndimDs
 !   integer :: startA, startB, startC, startD
 !   integer :: dims(4), tdim(4), starts(4), order4(4), buf_done, buf_sent, tilenr
 !   integer :: bs,as,gs,n1s,n2s,n3s,n4s, inc,b,e,m,n,t1,t2,t3,t4, scheme
 !   real(realk), pointer :: one(:),two(:),thr(:)
 !   integer              :: onen,  twon,  thrn
 !   integer(kind=8) :: nbu
 !   real(realk) :: tot_intloop,         tot_intloop_min,     tot_intloop_max
 !   real(realk) :: time_t4fg_tot_max,   time_t4fg_tot_min,   time_t4fg_tot,    time_t4fg 
 !   real(realk) :: time_t3fa_tot_max,   time_t3fa_tot_min,   time_t3fa_tot,    time_t3fa
 !   real(realk) :: time_int1_tot_max,   time_int1_tot_min,   time_int1_tot ,   time_int1
 !   real(realk) :: time_cont1_tot_max,  time_cont1_tot_min,  time_cont1_tot,   time_cont1 
 !   real(realk) :: time_cont2_tot_max,  time_cont2_tot_min,  time_cont2_tot,   time_cont2
 !   real(realk) :: time_cont3_tot_max,  time_cont3_tot_min,  time_cont3_tot,   time_cont3
 !   real(realk) :: time_cont4_tot_max,  time_cont4_tot_min,  time_cont4_tot,   time_cont4
 !   real(realk) :: phase_cntrs(nphases), total_integral_time
 !   real(realk) :: flushing_time, flushing_time_min, flushing_time_max 
 !   real(realk) :: unlock_time,   unlock_time_min,   unlock_time_max
 !   real(realk) :: waiting_time,  waiting_time_min,  waiting_time_max
 !   real(realk) :: time_w_min, time_w_max
 !   real(realk) :: time_c_min, time_c_max
 !   real(realk) :: time_i_min, time_i_max
 !   integer(kind=ls_mpik),pointer :: req(:)
 !#ifdef VAR_MPI
 !   integer(kind=ls_mpik), parameter :: mode = MPI_MODE_NOCHECK
 !#endif
 !
 !   call time_start_phase( PHASE_WORK, twall = total_integral_time )
 !
 !   !DEBUG DEBUG DEBUG
 !   if(master.and.DECinfo%print_small_calc)then
 !   write(DECinfo%output,*) 'Safely arrived at get_4_batched_mo_int_par'
 !   endif
 !   !DEBUG DEBUG DEBUG
 !
 !
 !   !DEBUG DEBUG DEBUG
 !   write(*, *) ''
 !   write(*, *) 'Trafo1 matrix: '
 !   k=1
 !   do i=1,Trafo1%dims(2)
 !     do j=1,Trafo1%dims(2)
 !       write(*,'(f16.10)',advance='no') Trafo1%elm2(j,i)
 !       k=k+1
 !     end do
 !     write(*, *) ''
 !   end do
 !   write(*, *) ''
 !   write(*, *) 'Trafo2 matrix: '
 !   k=1
 !   do i=1,Trafo2%dims(2)
 !     do j=1,Trafo2%dims(2)
 !       write(*,'(f16.10)',advance='no') Trafo2%elm2(j,i)
 !       k=k+1
 !     end do
 !     write(*, *) ''
 !   end do
 !   write(*, *) ''
 !   write(*, *) 'Trafo3 matrix: '
 !   k=1
 !   do i=1,Trafo3%dims(2)
 !     do j=1,Trafo3%dims(2)
 !       write(*,'(f16.10)',advance='no') Trafo3%elm2(j,i)
 !       k=k+1
 !     end do
 !     write(*, *) ''
 !   end do
 !   write(*, *) ''
 !   write(*, *) 'Trafo4 matrix: '
 !   k=1
 !   do i=1,Trafo4%dims(2)
 !     do j=1,Trafo4%dims(2)
 !       write(*,'(f16.10)',advance='no') Trafo4%elm2(j,i)
 !       k=k+1
 !     end do
 !     write(*, *) ''
 !   end do
 !   !DEBUG DEBUG DEBUG
 !
 !   master        = .true.
 !   me            = 0
 !   nnod          = 1
 !   dynamic_load  = DECinfo%dyn_load
 !   unlock_time   = 0.0E0_realk 
 !   waiting_time  = 0.0E0_realk
 !   flushing_time = 0.0E0_realk
 !#ifdef VAR_MPI
 !   master        = (infpar%lg_mynum == infpar%master)
 !   me            = infpar%lg_mynum
 !   nnod          = infpar%lg_nodtot
 !   unlock_time   = time_lsmpi_win_unlock 
 !   waiting_time  = time_lsmpi_wait
 !   flushing_time = time_lsmpi_win_flush
 !#endif
 !   completely_distributed = .false.
 !   if(.not.local)then
 !      nbuffs         = integral%ntpm(4)
 !   else
 !      nbuffs         = 2
 !   endif
 !   time_t4fg_tot  = 0.0E0_realk
 !   time_t3fa_tot  = 0.0E0_realk
 !   time_cont1_tot = 0.0E0_realk
 !   time_int1_tot  = 0.0E0_realk
 !   time_cont2_tot = 0.0E0_realk
 !   time_cont3_tot = 0.0E0_realk
 !   time_cont4_tot = 0.0E0_realk
 !
 !   !DEBUG DEBUG DEBUG
 !   if(master.and.DECinfo%print_small_calc)then
 !   write(*, *) ''
 !   write(DECinfo%output,*) 'Initialized some local intermediates '
 !   endif
 !   !DEBUG DEBUG DEBUG
 !
 !   nb = trafo1%dims(1)
 !   n1 = trafo1%dims(2)
 !   n2 = trafo2%dims(2)
 !   n3 = trafo3%dims(2)
 !   n4 = trafo4%dims(2)
 !   !Get default splits, they should never be the ones used later
 !   n1s = get_split_scheme_0(n1)
 !   n2s = get_split_scheme_0(n2)
 !   n3s = get_split_scheme_0(n3)
 !   n4s = get_split_scheme_0(n4)
 !
 !   !If the dim in the trafo matrix corresponds to the trafo dim then the
 !   !segmets are set to the same lengths. Same dimensions are required to
 !   !have the same segmenting, therefore it may be overwritten several times
 !   do i = 1, integral%mode
 !      if(integral%dims(i) == n1) n1s = integral%tdim(i)
 !      if(integral%dims(i) == n2) n2s = integral%tdim(i)
 !      if(integral%dims(i) == n3) n3s = integral%tdim(i)
 !      if(integral%dims(i) == n4) n4s = integral%tdim(i)
 !   enddo
 !
 !   !DEBUG DEBUG DEBUG
 !   if(master.and.DECinfo%print_small_calc)then
 !   write(DECinfo%output,*) 'Initialized integral dimentions '
 !   endif
 !   !DEBUG DEBUG DEBUG
 !
 !   if( integral%dims(1) /= n1 .or. integral%dims(2) /= n2 .or. &
 !        & integral%dims(3) /= n3 .or. integral%dims(4) /= n4)then
 !      call lsquit("ERROR(get_mo_integral_par)wrong dimensions of the integrals&
 !           & or the transformation matrices",-1)
 !   endif
 !   bs = get_split_scheme_0(nb)
 !
 !   !DEBUG DEBUG DEBUG
 !   if(master.and.DECinfo%print_small_calc)then
 !   write(DECinfo%output,*) 'Initialized integral dimentions '
 !   endif
 !   !DEBUG DEBUG DEBUG
 !
 !   IF(DECinfo%useIchor)THEN
 !      iprint     = 0       !print level for Ichor Integral code
 !      MoTrans    = .FALSE. !Do not transform to MO basis! 
 !      NoSymmetry = .FALSE. !Use Permutational Symmetry! 
 !      SameMol    = .TRUE.  !Same molecule on all centers of the 4 center 2 electron integral
 !      !Determine the full number of AO batches - not to be confused with the batches of AOs
 !      !Required by the MAIN_ICHORERI_DRIVER unless all four dimensions are batched 
 !      iAO = 1
 !      call determine_Ichor_nAObatches(mylsitem%setting,iAO,'R',nAObatches,DECinfo%output)
 !      nullify(AOGammabatchinfo)
 !      nullify(AOalphabatchinfo)    
 !   ELSE
 !      doscreen = MyLsItem%setting%scheme%cs_screen.OR.MyLsItem%setting%scheme%ps_screen
 !      nullify(orb2batchAlpha)
 !      nullify(batchdimAlpha)
 !      nullify(batchsizeAlpha)
 !      nullify(batch2orbAlpha)
 !      nullify(batchindexAlpha)
 !      nullify(orb2batchGamma)
 !      nullify(batchdimGamma)
 !      nullify(batchsizeGamma)
 !      nullify(batch2orbGamma)
 !      nullify(batchindexGamma)
 !   ENDIF
 !#ifdef VAR_MPI
 !   if(master)then
 !      call time_start_phase( PHASE_COMM )
 !      if(.not.local)call wake_slaves_for_simple_mo(integral,trafo1,trafo2,trafo3,&
 !           &trafo4,mylsitem,collective)
 !      call time_start_phase( PHASE_WORK )
 !   endif
 !#endif
 !   !==================================================
 !   !                  Batch construction             !
 !   !==================================================
 !
 !   use_bg_buf = mem_is_background_buf_init()
 !   if(use_bg_buf)then
 !      nbu = mem_get_bg_buf_free()
 !#ifdef VAR_MPI
 !      call lsmpi_reduce_min(nbu,infpar%master,infpar%lg_comm)
 !#endif
 !   else
 !      nbu = 0
 !   endif
 !   
 !
 !    !Get free memory and determine maximum batch sizes
 !    !TODO 
 !    !*************************************************
 !    if(master)then
 !
 !       IF(DECinfo%useIchor)THEN
 !          !Determine the minimum allowed AObatch size MinAObatch
 !          !In case of pure Helium atoms in cc-pVDZ ((4s,1p) -> [2s,1p]) MinAObatch = 3 (Px,Py,Pz)
 !          !In case of pure Carbon atoms in cc-pVDZ ((9s,4p,1d) -> [3s,2p,1d]) MinAObatch = 6 (the 2*(Px,Py,Pz))
 !          !In case of pure Carbon atoms in 6-31G   ((10s,4p) -> [3s,2p]) MinAObatch = 3 (Px,Py,Pz) 
 !          !'R'  !Specifies that it is the Regular AO basis that should be batched
 !          iAO = 4 !the center that the batching should occur on (they are all the same in this case)  
 !         call determine_MinimumAllowedAObatchSize(MyLsItem%setting,iAO,'R',MinAObatch)
 !      ELSE
 !         call determine_maxBatchOrbitalsize(DECinfo%output,MyLsItem%setting,MinAObatch,'R')
 !      ENDIF
 !   
 !      !DEBUG DEBUG DEBUG
 !      if(DECinfo%PL>3)then
 !         write(*,'("get_4_batched_mo_int_par: MinAObatch",g9.2,"AO")')MinAObatch
 !      endif
 !      !DEBUG DEBUG DEBUG
 !
 !      call get_currently_available_memory(MemFree)
 !      
 !      MemToUse = fraction_of * MemFree
 !      if( use_bg_buf )then
 !         MemToUse = MemToUse + (dble(nbu)*8.0E0_realk)/(1024.0E0_realk**3)
 !      endif
 !
 !      if(DECinfo%PL>3)then
 !         write(*,'("get_4_batched_mo_int_par: operating with ",g9.2,"GB")')MemToUse
 !      endif
 !
 !      call get_max_batch_and_scheme_ccintegral(maxsize,MinAObatch,scheme,MaxAllowedDimAlpha,MaxAllowedDimGamma,&
 !      & n1,n2,n3,n4,n1s,n2s,n3s,n4s,nb,bs,nbuffs,nbu,MyLsItem%setting,MemToUse,use_bg_buf)
 !
 !      if(DECinfo%PL>2)then
 !         print *,"INFO(get_4_batched_mo_int_par): with Alpha:",MaxAllowedDimAlpha,"  Beta:",MaxAllowedDimBeta
 !         print *,"                                with Gamma:",MaxAllowedDimGamma," Delta:",MaxAllowedDimDelta
 !      endif
 !   endif
 !
 !
 !   if(.not.local)then
 !      integral%access_type = AT_ALL_ACCESS
 !      trafo1%access_type   = AT_ALL_ACCESS
 !      trafo2%access_type   = AT_ALL_ACCESS
 !      trafo3%access_type   = AT_ALL_ACCESS
 !      trafo4%access_type   = AT_ALL_ACCESS
 !#ifdef VAR_MPI
 !      call time_start_phase( PHASE_COMM )
 !      call ls_mpiInitBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
 !      call ls_mpi_buffer(MaxAllowedDimAlpha,infpar%master)
 !      call ls_mpi_buffer(MaxAllowedDimGamma,infpar%master)
 !      call ls_mpi_buffer(scheme,infpar%master)
 !      call ls_mpi_buffer(nbuffs,infpar%master)
 !      call ls_mpi_buffer(INTSPEC,5,infpar%master)
 !      call ls_mpiFinalizeBuffer(infpar%master,LSMPIBROADCAST,infpar%lg_comm)
 !      call time_start_phase( PHASE_WORK )
 !#endif
 !   endif
 !
 !
 !   select case(scheme)
 !   case(0)
 !      collective             = .true.
 !      mem_saving             = .false.
 !      completely_distributed = .false.
 !   case(1)
 !      collective             = .false.
 !      mem_saving             = .false.
 !      completely_distributed = .false.
 !   case(2)
 !      collective             = .false.
 !      mem_saving             = .true.
 !      completely_distributed = .false.
 !   case(3)
 !      collective             = .false.
 !      mem_saving             = .false.
 !      completely_distributed = .true.
 !   end select
 !
 !   if(completely_distributed) then
 !      dynamic_load = .false.
 !      if( collective ) call lsquit("ERROR(get_mo_integral_par)&
 !      & completly_distributed and collective is impossible",-1)
 !   endif
 !
 !   if(.not.completely_distributed)then
 !      ! ************************************************
 !      ! * Determine batch information for Gamma batch  *
 !      ! ************************************************
 !      IF(DECinfo%useIchor)THEN
 !         iAO = 4 !Gamma is the 4. Center of the 4 center two electron coulomb integral
 !         !Determine how many batches of AOS based on the MaxAllowedDimGamma, the requested
 !         !size of the AO batches. iAO is the center that the batching should occur on. 
 !         !'R'  !Specifies that it is the Regular AO basis that should be batched 
 !         call determine_Ichor_nbatchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimGamma,&
 !              & nbatchesGamma,DECinfo%output)
 !         call mem_alloc(AOGammabatchinfo,nbatchesGamma)
 !         !Construct the batches of AOS based on the MaxAllowedDimGamma, the requested
 !         !size of the AO batches - MaxAllowedDimGamma must be unchanged since the call 
 !         !to determine_Ichor_nbatchesofAOS
 !         !MaxActualDimGamma is an output parameter indicating How big the biggest batch was, 
 !         !So MaxActualDimGamma must be less og equal to MaxAllowedDimGamma
 !         call determine_Ichor_batchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimGamma,&
 !              & nbatchesGamma,AOGammabatchinfo,MaxActualDimGamma,DECinfo%output)
 !      ELSE
 !         ! Orbital to batch information
 !         ! ----------------------------
 !         call mem_alloc(orb2batchGamma,nb)
 !         call build_batchesofAOS(DECinfo%output,mylsitem%setting,MaxAllowedDimGamma,&
 !              & nb,MaxActualDimGamma,batchsizeGamma,batchdimGamma,batchindexGamma,&
 !              &nbatchesGamma,orb2BatchGamma,'R')
 !      ENDIF
 !
 !      if(master.and.DECinfo%PL>1)write(DECinfo%output,*) 'BATCH: Number of Gamma batches   = ', nbatchesGamma,&
 !         & 'with maximum size',MaxActualDimGamma
 !
 !      IF(.NOT.DECinfo%useIchor)THEN
 !         ! Translate batchindex to orbital index
 !         ! -------------------------------------
 !         call mem_alloc(batch2orbGamma,nbatchesGamma)
 !         do idx=1,nbatchesGamma
 !            call mem_alloc(batch2orbGamma(idx)%orbindex,batchdimGamma(idx))
 !            batch2orbGamma(idx)%orbindex = 0
 !            batch2orbGamma(idx)%norbindex = 0
 !         end do
 !         do iorb=1,nb
 !            idx = orb2batchGamma(iorb)
 !            batch2orbGamma(idx)%norbindex = batch2orbGamma(idx)%norbindex+1
 !            K = batch2orbGamma(idx)%norbindex
 !            batch2orbGamma(idx)%orbindex(K) = iorb
 !         end do
 !      ENDIF
 !
 !      ! ************************************************
 !      ! * Determine batch information for Alpha batch  *
 !      ! ************************************************
 !
 !      IF(DECinfo%useIchor)THEN
 !         iAO = 3 !Alpha is the 3. Center of the 4 center two electron coulomb integral
 !         !Determine how many batches of AOS based on the MaxAllowedDimAlpha, the requested
 !         !size of the AO batches. iAO is the center that the batching should occur on. 
 !         !'R'  !Specifies that it is the Regular AO basis that should be batched 
 !         call determine_Ichor_nbatchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimAlpha,&
 !              & nbatchesAlpha,DECinfo%output)
 !         call mem_alloc(AOAlphabatchinfo,nbatchesAlpha)
 !         !Construct the batches of AOS based on the MaxAllowedDimAlpha, the requested
 !         !size of the AO batches - MaxAllowedDimAlpha must be unchanged since the call 
 !         !to determine_Ichor_nbatchesofAOS
 !         !MaxActualDimAlpha is an output parameter indicating How big the biggest batch was, 
 !         !So MaxActualDimAlpha must be less og equal to MaxAllowedDimAlpha
 !         call determine_Ichor_batchesofAOS(mylsitem%setting,iAO,'R',MaxAllowedDimAlpha,&
 !              & nbatchesAlpha,AOAlphabatchinfo,MaxActualDimAlpha,DECinfo%output)
 !      ELSE
 !         ! Orbital to batch information
 !         ! ----------------------------
 !         call mem_alloc(orb2batchAlpha,nb)
 !         call build_batchesofAOS(DECinfo%output,mylsitem%setting,MaxAllowedDimAlpha,&
 !              & nb,MaxActualDimAlpha,batchsizeAlpha,batchdimAlpha,batchindexAlpha,nbatchesAlpha,orb2BatchAlpha,'R')
 !      ENDIF
 !
 !      if(master.and.DECinfo%PL>1)write(DECinfo%output,*) 'BATCH: Number of Alpha batches   = ', nbatchesAlpha&
 !         &, 'with maximum size',MaxActualDimAlpha
 !
 !      IF(.NOT.DECinfo%useIchor)THEN
 !         ! Translate batchindex to orbital index
 !         ! -------------------------------------
 !         call mem_alloc(batch2orbAlpha,nbatchesAlpha)
 !         do idx=1,nbatchesAlpha
 !            call mem_alloc(batch2orbAlpha(idx)%orbindex,batchdimAlpha(idx) )
 !            batch2orbAlpha(idx)%orbindex = 0
 !            batch2orbAlpha(idx)%norbindex = 0
 !         end do
 !         do iorb=1,nb
 !            idx = orb2batchAlpha(iorb)
 !            batch2orbAlpha(idx)%norbindex = batch2orbAlpha(idx)%norbindex+1
 !            K = batch2orbAlpha(idx)%norbindex
 !            batch2orbAlpha(idx)%orbindex(K) = iorb
 !         end do
 !      ENDIF
 !   else
 !
 !      MaxActualDimAlpha = MaxAllowedDimAlpha
 !      MaxActualDimGamma = MaxAllowedDimGamma
 !      save_cs_screen = mylsitem%setting%SCHEME%CS_SCREEN
 !      save_ps_screen = mylsitem%setting%SCHEME%PS_SCREEN
 !      mylsitem%setting%SCHEME%CS_SCREEN = .FALSE.
 !      mylsitem%setting%SCHEME%PS_SCREEN = .FALSE.
 !      doscreen = mylsitem%setting%SCHEME%CS_SCREEN.OR.mylsitem%setting%SCHEME%PS_SCREEN
 !
 !
 !       call tensor_ainit( t1_par, [nb,n1], 2, local=local, atype="TDAR", tdims=[bs,n1s] )
 !       call tensor_convert(trafo1%elm1,t1_par)
 !       call tensor_ainit( t2_par, [nb,n2], 2, local=local, atype="TDAR", tdims=[bs,n2s] )
 !       call tensor_convert(trafo2%elm1,t2_par)
 !
 !       nbatchesAlpha = nb / MaxActualDimAlpha
 !       if( mod( nb, MaxActualDimAlpha ) > 0 ) nbatchesAlpha = nbatchesAlpha + 1
 !       nbatchesGamma = nb / MaxActualDimGamma
 !       if( mod( nb, MaxActualDimGamma ) > 0 ) nbatchesGamma = nbatchesGamma + 1
 !
 !    endif
 !
 !    w1size=get_work_array_size(1,n1,n2,n3,n4,n1s,n2s,n3s,n4s,nb,bs,MaxActualDimAlpha,MaxActualDimGamma,&
 !       & scheme,nbuffs,MyLsItem%setting)
 !    w2size=get_work_array_size(2,n1,n2,n3,n4,n1s,n2s,n3s,n4s,nb,bs,MaxActualDimAlpha,MaxActualDimGamma,&
 !       & scheme,nbuffs,MyLsItem%setting)
 !
 !   onen = (n1s*nb)*MaxActualDimAlpha*MaxActualDimGamma
 !   twon = (n1s*n2s)*MaxActualDimAlpha*MaxActualDimGamma
 !   thrn = (n1s*n2s)*n3s*MaxActualDimGamma
 !
 !   maxsize = w1size + w2size
 !   addsize = 0
 !   if( collective ) addsize = (i8*n1)*n2*n3*n4
 !   if( mem_saving ) addsize = nbuffs*(i8*n1s)*n2s*n3s*n4s
 !   maxsize = maxsize + addsize
 !   
 !   if(master)then
 !      print *,"INFO(get_mo_integral_par): Getting Alpha:",MaxActualDimGamma," Gamma:",MaxActualDimGamma
 !      print *,"INFO(get_mo_integral_par): with elements:",maxsize,"in buffer",nbu
 !   endif
 !
 !   if( use_bg_buf ) then
 !      if(maxsize > nbu) then
 !         print *, "Warning(get_mo_integral_par):  This should not happen, if the memory counting is correct&
 !            &, Node:",me," requests ",maxsize," in buffer ",nbu
 !         !call mem_change_background_alloc(maxsize*8_long)
 !      endif
 !
 !      call mem_pseudo_alloc( w1, w1size )
 !      call mem_pseudo_alloc( w2, w2size )
 !   else
 !      call mem_alloc( w1, w1size )
 !      call mem_alloc( w2, w2size )
 !   endif
 !
 !   !First touch
 !   w1(1) = 0.0E0_realk
 !   w2(1) = 0.0E0_realk
 !
 !   if(collective.or.mem_saving)then
 !
 !      if(mem_saving)call mem_alloc(req,nbuffs)
 !
 !       if( use_bg_buf ) then
 !          call mem_pseudo_alloc(work,addsize)
 !       else
 !          call mem_alloc(work,addsize)
 !       endif
 !
 !       work = 0.0E0_realk
 !
 !    endif
 !
 !
 !    ! ************************************************
 !    ! *  precalculate the full schreening matrix     *
 !    ! ************************************************
 !    if(.not.completely_distributed)then
 !       IF(DECinfo%useIchor)THEN
 !          !Calculate Screening integrals 
 !         SameMOL = .TRUE. !Specifies same molecule on all centers 
 !         call SCREEN_ICHORERI_DRIVER(DECinfo%output,iprint,mylsitem%setting,INTSPEC,SameMOL)
 !      ELSE
 !         ! This subroutine builds the full screening matrix.
 !         call II_precalc_DECScreenMat(DECscreen,DECinfo%output,6,mylsitem%setting,&
 !              & nbatchesAlpha,nbatchesGamma,INTSPEC,DECinfo%IntegralThreshold)
 !         if(mylsitem%setting%scheme%cs_screen .OR. mylsitem%setting%scheme%ps_screen)THEN
 !            call II_getBatchOrbitalScreen(DecScreen,mylsitem%setting,&
 !                 & nb,nbatchesAlpha,nbatchesGamma,&
 !                 & batchsizeAlpha,batchsizeGamma,batchindexAlpha,batchindexGamma,&
 !                 & batchdimAlpha,batchdimGamma,INTSPEC,DECinfo%output,DECinfo%output)
 !            call II_getBatchOrbitalScreenK(DecScreen,mylsitem%setting,&
 !                 & nb,nbatchesAlpha,nbatchesGamma,batchsizeAlpha,batchsizeGamma,&
 !                 & batchindexAlpha,batchindexGamma,&
 !                 & batchdimAlpha,batchdimGamma,INTSPEC,DECinfo%output,DECinfo%output)
 !         endif
 !      ENDIF
 !   endif
 !
 !
 !#ifdef VAR_MPI
 !    if(.not.completely_distributed)then
 !       IF(DECinfo%useIchor)THEN
 !          call mem_alloc(batchdimAlpha,nbatchesAlpha)
 !          do idx=1,nbatchesAlpha
 !             batchdimAlpha(idx) = AOAlphabatchinfo(idx)%dim 
 !          enddo
 !          call mem_alloc(batchdimGamma,nbatchesGamma)
 !          do idx=1,nbatchesGamma
 !             batchdimGamma(idx) = AOGammabatchinfo(idx)%dim 
 !          enddo
 !       ENDIF
 !       !JOB distribution
 !       if(.not.dynamic_load)then
 !          lenI2 = nbatchesAlpha*nbatchesGamma
 !          call mem_alloc(jobdist,lenI2)
 !         myload   = 0
 !         jobdist  = 0
 !         call distribute_mpi_jobs(jobdist,nbatchesAlpha,nbatchesGamma,batchdimAlpha,&
 !            &batchdimGamma,myload,nnod,me)
 !      else
 !         lenI2 = 1
 !         call mem_alloc( jobdist, jobdistc, lenI2 ) 
 !         jobdist = 0
 !         if(me == infpar%master) jobdist(1) = nnod + 1
 !
 !         call lsmpi_win_create(jobdist,jobdistw,1,infpar%lg_comm)
 !#ifdef VAR_HAVE_MPI3
 !         call lsmpi_win_lock_all(jobdistw,ass=mode)
 !#endif
 !
 !      endif
 !      IF(DECinfo%useIchor)THEN
 !         call mem_dealloc(batchdimAlpha)
 !         call mem_dealloc(batchdimGamma)
 !      ENDIF
 !   else
 !      !ALL nodes go through the loops together
 !      lenI2 = nbatchesAlpha*nbatchesGamma
 !      call mem_alloc(jobdist,lenI2)
 !      myload   = 0
 !      jobdist  = me
 !   endif
 !#else
 !   call mem_alloc(jobdist,nbatchesAlpha*nbatchesGamma)
 !   jobdist = 0
 !#endif
 !
 !   myload = 0
 !   fullRHS = nbatchesGamma.EQ.1.AND.nbatchesAlpha.EQ.1
 !
 !#ifdef VAR_MPI
 !   if(.not.collective .and. alloc_in_dummy)then
 !      call tensor_lock_wins(integral, 's', all_nodes = .true. )
 !   endif
 !#endif
 !
 !
 !   gammaB   = 0
 !   alphaB   = 0
 !   modeBdim = [nbatchesAlpha,nbatchesGamma]
 !   jobidx   = 0
 !   buf_sent = 0
 !   buf_done = 0
 !
 !   call time_start_phase( PHASE_WORK, twall = tot_intloop )
 !   call time_phases_get_current(current_wt=phase_cntrs)
 !
 !   BatchLoop: do while(gammaB <= nbatchesGamma.or.alphaB<= nbatchesAlpha)  ! AO batches
 !
 !
 !       !SET ALPHAB AND GAMMAB
 !       if(.not.dynamic_load)then
 !
 !          jobidx = jobidx + 1
 !
 !          if( jobidx > nbatchesGamma * nbatchesAlpha ) exit BatchLoop
 !
 !          call get_midx(jobidx,modeBidx,modeBdim,2)
 !
 !          gammaB = modeBidx(2)
 !          alphaB = modeBidx(1)
 !
 !          if( me /= jobdist(gammaB + (alphaB-1) *nbatchesGamma) ) cycle BatchLoop
 !
 !       else
 !
 !          if(alphaB == 0)then
 !            call get_midx(int(me + 1),modeBidx,modeBdim,2)
 !            gammaB = modeBidx(2)
 !            alphaB = modeBidx(1)
 !         else
 !#ifdef VAR_MPI
 !            el  = 1
 !            pos = 1
 !#ifdef VAR_HAVE_MPI3
 !            call lsmpi_get_acc(el,jobidx,infpar%master,pos,jobdistw)
 !            call lsmpi_win_flush(jobdistw,rank = infpar%master, local=.true.)
 !#else
 !            call lsmpi_win_lock(infpar%master,jobdistw,'e')
 !            call lsmpi_get_acc(el,jobidx,infpar%master,pos,jobdistw)
 !            call lsmpi_win_unlock(infpar%master,jobdistw)
 !#endif
 !#endif
 !
 !            if( jobidx > nbatchesGamma * nbatchesAlpha ) exit BatchLoop
 !
 !             call get_midx(jobidx,modeBidx,modeBdim,2)
 !             gammaB = modeBidx(2)
 !             alphaB = modeBidx(1)
 !
 !          endif
 !
 !
 !
 !       endif
 !
 !
 !       if(alphaB > nbatchesAlpha .or. gammaB > nbatchesGamma)then
 !          write (*, '("Rank",I3," has invalid job (",I3,"/",I3,",",I3,"/",I3,")")') &
 !             & me,alphaB,nbatchesAlpha,gammaB,nbatchesGamma
 !          call lsquit("ERROR(get_mo_integral_par) error in jobassignment",-1)
 !       endif
 !
 !
 !       if(DECinfo%PL>2)then
 !          if(completely_distributed)then
 !             if( me == 0 )then
 !                write (*, '("Starting job (",I3,"/",I3,",",I3,"/",I3,")")') &
 !                   & alphaB,nbatchesAlpha,gammaB,nbatchesGamma
 !             endif
 !          else
 !             write (*, '("Rank",I3," starting job (",I3,"/",I3,",",I3,"/",I3,")")') &
 !                & me,alphaB,nbatchesAlpha,gammaB,nbatchesGamma
 !          endif
 !       endif
 !
 !       if(DECinfo%ccsolverskip)then
 !          call random_number(w1)
 !          call random_number(w2)
 !       else
 !       if(.not.completely_distributed)then
 !         IF(DECinfo%useIchor)THEN
 !            lg = AOGammabatchinfo(gammaB)%dim               ! Dimension of gamma batch
 !            fg = AOGammabatchinfo(gammaB)%orbstart          ! First orbital index in gamma batch
 !            GammaEnd = AOGammabatchinfo(gammaB)%orbEnd      ! Last orbital index in gamma batch
 !            AOGammaStart = AOGammabatchinfo(gammaB)%AOstart ! First AO batch index in gamma batch
 !            AOGammaEnd = AOGammabatchinfo(gammaB)%AOEnd     ! Last AO batch index in gamma batch
 !         ELSE
 !            lg  = batchdimGamma(gammaB)                     ! Dimension of gamma batch
 !            fg  = batch2orbGamma(gammaB)%orbindex(1)        ! First index in gamma batch
 !            biG = batchindexGamma(gammaB)
 !            bsG = batchsizeGamma(gammaB)
 !         ENDIF
 !
 !         IF(DECinfo%useIchor)THEN
 !            la = AOAlphabatchinfo(alphaB)%dim               ! Dimension of alpha batch
 !            fa = AOAlphabatchinfo(alphaB)%orbstart          ! First orbital index in alpha batch
 !            AlphaEnd = AOAlphabatchinfo(alphaB)%orbEnd      ! Last orbital index in alpha batch
 !            AOAlphaStart = AOAlphabatchinfo(alphaB)%AOstart ! First AO batch index in alpha batch
 !            AOAlphaEnd = AOAlphabatchinfo(alphaB)%AOEnd     ! Last AO batch index in alpha batch
 !         ELSE
 !            la  = batchdimAlpha(alphaB)                              ! Dimension of alpha batch
 !            fa  = batch2orbAlpha(alphaB)%orbindex(1)                 ! First index in alpha batch
 !            biA = batchindexAlpha(alphaB)
 !            bsA = batchsizeAlpha(alphaB)
 !         ENDIF
 !         !print '(I3,"have",8I7)',me,lg,fg,biG,bsG,la,fa,biA,bsA
 !         !call lsmpi_barrier(infpar%lg_comm)
 !
 !         myload     = myload + la * lg
 !
 !
 !         call time_start_phase(PHASE_WORK, twall = time_int1 )
 !         IF(DECinfo%useIchor)THEN
 !            call MAIN_ICHORERI_DRIVER(DECinfo%output,iprint,Mylsitem%setting,nb,nb,la,lg,&
 !                 & w1,INTSPEC,FULLRHS,1,nAObatches,1,nAObatches,AOAlphaStart,AOAlphaEnd,&
 !                 & AOGammaStart,AOGammaEnd,MoTrans,nb,nb,la,lg,NoSymmetry,DECinfo%IntegralThreshold)
 !         ELSE
 !            IF(doscreen) Mylsitem%setting%LST_GAB_LHS => DECSCREEN%masterGabLHS
 !            IF(doscreen) mylsitem%setting%LST_GAB_RHS => DECSCREEN%batchGab(alphaB,gammaB)%p
 !            
 !            call II_GET_DECPACKED4CENTER_J_ERI(DECinfo%output,DECinfo%output, Mylsitem%setting, w1,biA,&
 !                 &biG,bsA,bsG,nb,nb,la,lg,fullRHS,INTSPEC,DECinfo%IntegralThreshold)
 !         ENDIF
 !         call time_start_phase(PHASE_WORK, ttot = time_int1 )
 !         time_int1_tot = time_int1_tot + time_int1
 !
 !
 !#ifdef VAR_MPI
 !         if( .not.(collective.or.mem_saving).and.alloc_in_dummy )then
 !            call lsmpi_win_flush(integral%wi(1),local=.true.)
 !         endif
 !#endif
 !
 !
 !
 !          if(mem_saving)then
 !
 !#ifdef VAR_MPI
 !
 !
 !             one => w2(1:onen)
 !             two => w2(onen+1:onen+twon)
 !             thr => w2(onen+twon+1:onen+twon+thrn)
 !
 !             !TODO: introduce OMP in order to speed up the routine
 !             do t1 = 1, integral%ntpm(1)
 !
 !                startA = 1 + (t1-1)*integral%tdim(1)
 !                if(((n1-(t1-1)*n1s)/n1s)>=1)then
 !                   ndimA=n1s
 !                else
 !                   ndimA=mod(n1,n1s)
 !               endif
 !
 !               m = nb*la*lg
 !               n = ndimA
 !               k = nb
 !               call time_start_phase(PHASE_WORK, twall = time_cont1 )
 !               call dgemm('t','n',m,n,k,1.0E0_realk,w1,k,trafo1%elm2(1,startA),nb,0.0E0_realk,one,m)
 !               call time_start_phase(PHASE_WORK, ttot = time_cont1 )
 !               time_cont1_tot = time_cont1_tot + time_cont1
 !
 !               do t2 = 1, integral%ntpm(2)
 !
 !                  startB = 1 + (t2-1)*integral%tdim(2)
 !                  if(((n2-(t2-1)*n2s)/n2s)>=1)then
 !                     ndimB=n2s
 !                  else
 !                     ndimB=mod(n2,n2s)
 !                  endif
 !
 !                   m = la*lg*ndimA
 !                   n = ndimB
 !                   k = nb
 !                   call time_start_phase(PHASE_WORK, twall = time_cont2 )
 !                   call dgemm('t','n',m,n,k,1.0E0_realk,one,k,trafo2%elm2(1,startB),nb,0.0E0_realk,two,m)
 !                   call time_start_phase(PHASE_WORK, ttot = time_cont2 )
 !                   time_cont2_tot = time_cont2_tot + time_cont2
 !
 !                   do t3 = 1, integral%ntpm(3)
 !
 !                      startC = 1 + (t3-1)*integral%tdim(3)
 !                      if(((n3-(t3-1)*n3s)/n3s)>=1)then
 !                         ndimC=n3s
 !                      else
 !                         ndimC=mod(n3,n3s)
 !                      endif
 !                      m = lg*ndimA*ndimB
 !                     n = ndimC
 !                     k = la
 !
 !                     call time_start_phase(PHASE_WORK, twall = time_cont3 )
 !                     call dgemm('t','n',m,n,k,1.0E0_realk,two,k,trafo3%elm2(fa,startC),nb,0.0E0_realk,thr,m)
 !                     call time_start_phase(PHASE_WORK, ttot = time_cont3 )
 !                     time_cont3_tot = time_cont3_tot + time_cont3
 !
 !                     do t4 = 1, integral%ntpm(4)
 !
 !                        startD = 1 + (t4-1)*integral%tdim(4)
 !                        if(((n4-(t4-1)*n4s)/n4s)>=1)then
 !                           ndimD=n4s
 !                        else
 !                           ndimD=mod(n4,n4s)
 !                        endif
 !
 !                        m = ndimA*ndimB*ndimC
 !                        n = ndimD
 !                        k = lg
 !
 !
 !                        tilenr=get_cidx([t1,t2,t3,t4],integral%ntpm,integral%mode)
 !
 !                        bidx = mod(buf_sent,nbuffs)+1
 !
 !                        bpos = 1 + (bidx-1) * n1s*n2s*n3s*n4s
 !
 !                        if(alloc_in_dummy .and. buf_sent>=nbuffs)then
 !                           call lsmpi_wait(req(bidx))
 !                           buf_done = buf_done + 1
 !                        endif
 !   
 !
 !                        call dgemm('t','n',m,n,k,1.0E0_realk,thr,k,trafo4%elm2(fg,startD),nb,0.0E0_realk,work(bpos),m)
 !                        !accumulate TODO, meeds to be optimized
 !#ifdef VAR_MPI
 !#ifdef VAR_HAVE_MPI3
 !                        call tensor_acc_tile(integral,[t1,t2,t3,t4],work(bpos:bpos+m*n-1),m*n,&
 !                           &req=req(bidx))
 !#else
 !                        call tensor_acc_tile(integral,tilenr,work(bpos:bpos+m*n-1),m*n,&
 !                           &)
 !#endif
 !#endif
 !                        buf_sent = buf_sent + 1
 !                     enddo
 !                  enddo
 !               enddo
 !            enddo
 !#else
 !            call lsquit("ERROR(get_mo_integral_par):this option is MPI only",-1)
 !#endif
 !
 !
 !          else
 !             ndimA  = n1
 !             ndimB  = n2
 !             ndimC  = n3
 !             ndimD  = n4
 !
 !             startA = 1
 !             startB = 1
 !             startC = 1
 !             startD = 1
 !
 !             one => w2
 !             two => w1
 !             thr => w2
 !
 !             !something more sophisticated can be implemented here
 !             m = nb*la*lg
 !            n = ndimA
 !            k = nb
 !            call time_start_phase(PHASE_WORK, twall = time_cont1 )
 !            call dgemm('t','n',m,n,k,1.0E0_realk,w1,k,trafo1%elm2(1,startA),nb,0.0E0_realk,one,m)
 !            call time_start_phase(PHASE_WORK, ttot = time_cont1 )
 !            time_cont1_tot = time_cont1_tot + time_cont1
 !
 !            m = la*lg*ndimA
 !            n = ndimB
 !            k = nb
 !            call time_start_phase(PHASE_WORK, twall = time_cont2 )
 !            call dgemm('t','n',m,n,k,1.0E0_realk,one,k,trafo2%elm2(1,startB),nb,0.0E0_realk,two,m)
 !            call time_start_phase(PHASE_WORK, ttot = time_cont2 )
 !            time_cont2_tot = time_cont2_tot + time_cont2
 !
 !            m = lg*ndimA*ndimB
 !            n = ndimC
 !            k = la
 !            call time_start_phase(PHASE_WORK, twall = time_cont3 )
 !            call dgemm('t','n',m,n,k,1.0E0_realk,two,k,trafo3%elm2(fa,startC),nb,0.0E0_realk,thr,m)
 !            call time_start_phase(PHASE_WORK, ttot = time_cont3 )
 !            time_cont3_tot = time_cont3_tot + time_cont3
 !
 !            m = ndimA*ndimB*ndimC
 !            n = ndimD
 !            k = lg
 !
 !            call time_start_phase(PHASE_WORK, twall = time_cont4 )
 !            if(collective) then
 !               call dgemm('t','n',m,n,k,1.0E0_realk,thr,k,trafo4%elm1(fg),nb,1.0E0_realk,work,m)
 !            else
 !               call dgemm('t','n',m,n,k,1.0E0_realk,thr,k,trafo4%elm1(fg),nb,0.0E0_realk,w1,m)
 !
 !               call time_start_phase( PHASE_COMM )
 !               call tensor_add(integral,1.0E0_realk,w1,wrk=w2,iwrk=w2size)
 !               call time_start_phase( PHASE_WORK )
 !            endif
 !            call time_start_phase(PHASE_WORK, ttot = time_cont4 )
 !            time_cont4_tot = time_cont4_tot + time_cont4
 !         endif
 !
 !
 !
 !      else
 !
 !         !short hand notation
 !         fg = 1 + (gammaB-1)*MaxActualDimGamma
 !         lg = nb - fg + 1
 !         if( lg >= MaxActualDimGamma )then
 !            lg = MaxActualDimGamma
 !         endif
 !
 !         if( lg > bs )then
 !            gs = bs
 !         else
 !            gs = lg
 !         endif
 !         
 !         call time_start_phase(PHASE_WORK, twall = time_t4fg )
 !         call tensor_ainit(t4_fg, [lg,n4], 2, local=local, atype="TDAR", tdims=[gs,n4s])
 !         call copy_stripe_from_full_matrix(trafo4%elm1,w1,fg,lg,nb,n4)
 !         call tensor_convert(w1,t4_fg)
 !         call time_start_phase(PHASE_WORK, ttot = time_t4fg )
 !         time_t4fg_tot = time_t4fg_tot + time_t4fg
 !
 !         !short hand notation
 !         fa = 1 + (alphaB-1)*MaxActualDimAlpha
 !         la = nb - fa + 1
 !         if( la >= MaxActualDimAlpha )then
 !            la = MaxActualDimAlpha
 !         endif
 !
 !         if( la > bs )then
 !            as = bs
 !         else
 !            as = la
 !         endif
 !
 !         myload = myload + la * lg
 !
 !         call time_start_phase(PHASE_WORK, twall = time_t3fa )
 !         call tensor_ainit(t3_fa, [la,n3], 2, local=local, atype="TDAR", tdims=[as,n3s])
 !         call copy_stripe_from_full_matrix(trafo3%elm1,w1,fa,la,nb,n3)
 !         call tensor_convert(w1,t3_fa)
 !         call time_start_phase(PHASE_WORK, ttot = time_t3fa )
 !         time_t3fa_tot = time_t3fa_tot + time_t3fa
 !
 !         call time_start_phase(PHASE_WORK, twall = time_int1 )
 !         call tensor_ainit(Cint, [nb,nb,la,lg], 4, local=local, atype="TDAR", tdims=[bs,bs,as,gs])
 !         do i = 1, Cint%nlti
 !
 !             call get_midx(Cint%ti(i)%gt,starts,Cint%ntpm,Cint%mode)
 !
 !             ndimA  = Cint%ti(i)%d(1)
 !             ndimB  = Cint%ti(i)%d(2)
 !             ndimC  = Cint%ti(i)%d(3)
 !             ndimD  = Cint%ti(i)%d(4)
 !
 !             startA = 1  + (starts(1)-1)*Cint%tdim(1)
 !             startB = 1  + (starts(2)-1)*Cint%tdim(2)
 !             startC = fa + (starts(3)-1)*Cint%tdim(3)
 !             startD = fg + (starts(4)-1)*Cint%tdim(4)
 !
 !             call II_GET_ERI_INTEGRALBLOCK_INQUIRE(DECinfo%output,DECinfo%output,Mylsitem%setting,&
 !                & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
 !                & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC)
 !
 !             call II_GET_ERI_INTEGRALBLOCK(DECinfo%output,DECinfo%output,Mylsitem%setting,&
 !                 & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
 !                 & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC,Cint%ti(i)%t,w1,&
 !                 & DECinfo%IntegralThreshold,DECinfo%useIchor)
 !
 !         enddo
 !         call time_start_phase(PHASE_WORK, ttot = time_int1 )
 !         time_int1_tot = time_int1_tot + time_int1
 !
 !         !call print_norm(Cint,"Integral",print_on_rank=0)
 !
 !         call time_start_phase(PHASE_WORK, twall = time_cont1 )
 !         call tensor_ainit( int1, [nb,la,lg,n1], 4, local=local, atype="TDAR", tdims=[bs,as,gs,n1s] )
 !         order4 = [2,3,4,1]
 !         call tensor_contract( 1.0E0_realk, t1_par,Cint,[1],[1],1,0.0E0_realk, int1, order4, &
 !            & force_sync=.true.,wrk=w1,iwrk=w1size)
 !         call time_start_phase(PHASE_WORK, ttot = time_cont1 )
 !         time_cont1_tot = time_cont1_tot + time_cont1
 !
 !         !call print_norm(int1,"int1",print_on_rank=0)
 !
 !         call time_start_phase(PHASE_WORK, twall = time_cont2 )
 !         call tensor_ainit( int2, [la,lg,n1,n2], 4, local=local, atype="TDAR", tdims=[as,gs,n1s,n2s] )
 !         call tensor_free( Cint )
 !         order4 = [2,3,4,1]
 !         call tensor_contract( 1.0E0_realk, t2_par,int1,[1],[1],1,0.0E0_realk, int2, order4, &
 !            & force_sync=.true.,wrk=w1,iwrk=w1size)
 !         call time_start_phase(PHASE_WORK, ttot = time_cont2 )
 !         time_cont2_tot = time_cont2_tot + time_cont2
 !
 !         !call print_norm(int2,"int2",print_on_rank=0)
 !
 !         call time_start_phase(PHASE_WORK, twall = time_cont3 )
 !         call tensor_ainit( int3, [lg,n1,n2,n3], 4, local=local, atype="TDAR", tdims=[gs,n1s,n2s,n3s] )
 !         call tensor_free(int1)
 !         order4 = [2,3,4,1]
 !         call tensor_contract( 1.0E0_realk, t3_fa,int2,[1],[1],1,0.0E0_realk, int3, order4, &
 !            & force_sync=.true.,wrk=w1,iwrk=w1size)
 !         call time_start_phase(PHASE_WORK, ttot = time_cont3 )
 !         time_cont3_tot = time_cont3_tot + time_cont3
 !
 !         !call print_norm(int3,"int3",print_on_rank=0)
 !
 !         call time_start_phase(PHASE_WORK, twall = time_cont4 )
 !         call tensor_free(int2)
 !         order4 = [2,3,4,1]
 !         call tensor_contract( 1.0E0_realk, t4_fg,int3,[1],[1],1,1.0E0_realk, integral, order4, &
 !            & force_sync=.true.,wrk=w1,iwrk=w1size)
 !         call time_start_phase(PHASE_WORK, ttot = time_cont4 )
 !         time_cont4_tot = time_cont4_tot + time_cont4
 !
 !         !call print_norm(integral,"integral",print_on_rank=0)
 !
 !         call tensor_free( int3 )
 !
 !         call tensor_free( t3_fa )
 !         call tensor_free( t4_fg )
 !      endif
 !      endif
 !
 !   enddo BatchLoop
 !
 !   call time_phases_get_diff(current_wt=phase_cntrs)
 !   call time_start_phase( PHASE_WORK, ttot = tot_intloop )
 !
 !   ! Free integral stuff
 !   ! *******************
 !   if( .not. completely_distributed )then
 !
 !      IF(DECinfo%useIchor)THEN
 !         call FREE_SCREEN_ICHORERI()
 !         call mem_dealloc(AOGammabatchinfo)
 !         call mem_dealloc(AOAlphabatchinfo)
 !      ELSE
 !         nullify(Mylsitem%setting%LST_GAB_LHS)
 !         nullify(Mylsitem%setting%LST_GAB_RHS)
 !         call free_decscreen(DECSCREEN)
 !         
 !         ! Free gamma stuff
 !         call mem_dealloc(orb2batchGamma)
 !         call mem_dealloc(batchdimGamma)
 !         call mem_dealloc(batchsizeGamma)
 !         call mem_dealloc(batchindexGamma)
 !         do i=1,nbatchesGamma
 !            call mem_dealloc(batch2orbGamma(i)%orbindex)
 !            batch2orbGamma(i)%orbindex => null()
 !         end do
 !         call mem_dealloc(batch2orbGamma)
 !         
 !         ! Free alpha stuff
 !         call mem_dealloc(orb2batchAlpha)
 !         call mem_dealloc(batchdimAlpha)
 !         call mem_dealloc(batchsizeAlpha)
 !         call mem_dealloc(batchindexAlpha)
 !         do i=1,nbatchesAlpha
 !            call mem_dealloc(batch2orbAlpha(i)%orbindex)
 !            batch2orbAlpha(i)%orbindex => null()
 !         end do
 !         call mem_dealloc(batch2orbAlpha)
 !      ENDIF
 !
 !   else
 !
 !      mylsitem%setting%SCHEME%CS_SCREEN = save_cs_screen
 !      mylsitem%setting%SCHEME%PS_SCREEN = save_ps_screen
 !      call tensor_free( t1_par )
 !      call tensor_free( t2_par )
 !
 !   endif
 !
 !
 !#ifdef VAR_MPI
 !    if(.not.collective .and. alloc_in_dummy)then
 !       if(mem_saving)then
 !
 !          do t1 = buf_done+1, buf_sent
 !             bidx = mod(t1-1,nbuffs)+1
 !             call lsmpi_wait(req(bidx))
 !          enddo
 !
 !          call mem_dealloc(req)
 !
 !       endif
 !
 !       call tensor_unlock_wins(integral, all_nodes = .true. )
 !
 !    endif
 !
 !    call time_start_phase( PHASE_IDLE )
 !    call lsmpi_barrier(infpar%lg_comm)
 !
 !    if(collective)then
 !       call time_start_phase( PHASE_COMM )
 !       call lsmpi_allreduce(work,(i8*n1)*n2*n3*n4,infpar%lg_comm)
 !       call time_start_phase( PHASE_WORK )
 !       call tensor_convert(work,integral, wrk = w1, iwrk = w1size   )
 !    endif
 !
 !#else
 !
 !    call time_start_phase( PHASE_WORK )
 !    call tensor_convert(work,integral, wrk = w1, iwrk = w1size )
 !
 !#endif
 !
 !
 !    if(collective.or.mem_saving)then
 !       if( use_bg_buf )then
 !          call mem_pseudo_dealloc( work )
 !       else
 !          call mem_dealloc( work )
 !       endif
 !    endif
 !    if( use_bg_buf )then
 !       call mem_pseudo_dealloc( w2 )
 !       call mem_pseudo_dealloc( w1 )
 !    else
 !       call mem_dealloc( w2 )
 !       call mem_dealloc( w1 )
 !    endif
 !
 !    if(DECinfo%ccsolverskip)then
 !       call tensor_random(integral)
 !   endif
 !
 !
 !   if(.not.dynamic_load)then
 !      call mem_dealloc(jobdist)
 !   else
 !#ifdef VAR_MPI
 !#ifdef VAR_HAVE_MPI3
 !      call lsmpi_win_unlock_all(jobdistw)
 !#endif
 !      call lsmpi_win_free(jobdistw)
 !      call mem_dealloc(jobdist,jobdistc)
 !#endif
 !   endif
 !
 !   !TIMING INFORMATION
 !   if(DECinfo%PL>2)then
 !
 !      tot_intloop_min    = tot_intloop 
 !      time_t4fg_tot_min  = time_t4fg_tot   
 !      time_t3fa_tot_min  = time_t3fa_tot   
 !      time_int1_tot_min  = time_int1_tot   
 !      time_cont1_tot_min = time_cont1_tot   
 !      time_cont2_tot_min = time_cont2_tot   
 !      time_cont3_tot_min = time_cont3_tot   
 !      time_cont4_tot_min = time_cont4_tot   
 !
 !#ifdef VAR_MPI
 !      call lsmpi_reduce_realk_min( tot_intloop_min   , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_t4fg_tot_min , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_t3fa_tot_min , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_int1_tot_min , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_cont1_tot_min, infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_cont2_tot_min, infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_cont3_tot_min, infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_cont4_tot_min, infpar%master, infpar%lg_comm )
 !#endif
 !
 !      tot_intloop_max    = tot_intloop 
 !      time_t4fg_tot_max  = time_t4fg_tot   
 !      time_t3fa_tot_max  = time_t3fa_tot   
 !      time_int1_tot_max  = time_int1_tot   
 !      time_cont1_tot_max = time_cont1_tot   
 !      time_cont2_tot_max = time_cont2_tot   
 !      time_cont3_tot_max = time_cont3_tot   
 !      time_cont4_tot_max = time_cont4_tot   
 !
 !#ifdef VAR_MPI
 !      call lsmpi_reduce_realk_max( tot_intloop_max   , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_t4fg_tot_max , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_t3fa_tot_max , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_int1_tot_max , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_cont1_tot_max, infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_cont2_tot_max, infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_cont3_tot_max, infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_cont4_tot_max, infpar%master, infpar%lg_comm )
 !
 !      call lsmpi_local_reduction( tot_intloop   , infpar%master )
 !      call lsmpi_local_reduction( time_t4fg_tot , infpar%master )
 !      call lsmpi_local_reduction( time_t3fa_tot , infpar%master )
 !      call lsmpi_local_reduction( time_int1_tot , infpar%master )
 !      call lsmpi_local_reduction( time_cont1_tot, infpar%master )
 !      call lsmpi_local_reduction( time_cont2_tot, infpar%master )
 !      call lsmpi_local_reduction( time_cont3_tot, infpar%master )
 !      call lsmpi_local_reduction( time_cont4_tot, infpar%master )
 !
 !      call lsmpi_local_reduction(phase_cntrs,nphases,infpar%master)
 !#endif
 !      unlock_time   = time_lsmpi_win_unlock - unlock_time
 !      waiting_time  = time_lsmpi_wait       - waiting_time
 !      flushing_time = time_lsmpi_win_flush  - flushing_time
 !
 !      unlock_time_min    = unlock_time
 !      waiting_time_min   = waiting_time      
 !      flushing_time_min  = flushing_time 
 !
 !      unlock_time_max    = unlock_time
 !      waiting_time_max   = waiting_time      
 !      flushing_time_max  = flushing_time 
 !
 !#ifdef VAR_MPI
 !      call lsmpi_reduce_realk_min( unlock_time_min   , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( waiting_time_min  , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( flushing_time_min , infpar%master, infpar%lg_comm )
 !
 !      call lsmpi_reduce_realk_max( unlock_time_max   , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( waiting_time_max  , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( flushing_time_max , infpar%master, infpar%lg_comm )
 !
 !      call lsmpi_local_reduction( unlock_time   , infpar%master )
 !      call lsmpi_local_reduction( waiting_time  , infpar%master )
 !      call lsmpi_local_reduction( flushing_time , infpar%master )
 !#endif
 !
 !      time_w_min = phase_cntrs( PHASE_WORK_IDX )
 !      time_c_min = phase_cntrs( PHASE_COMM_IDX )
 !      time_i_min = phase_cntrs( PHASE_IDLE_IDX )
 !
 !      time_w_max = phase_cntrs( PHASE_WORK_IDX )
 !      time_c_max = phase_cntrs( PHASE_COMM_IDX )
 !      time_i_max = phase_cntrs( PHASE_IDLE_IDX )
 !
 !#ifdef VAR_MPI
 !      call lsmpi_reduce_realk_min( time_w_min , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_c_min , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_min( time_i_min , infpar%master, infpar%lg_comm )
 !
 !      call lsmpi_reduce_realk_max( time_w_max , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_c_max , infpar%master, infpar%lg_comm )
 !      call lsmpi_reduce_realk_max( time_i_max , infpar%master, infpar%lg_comm )
 !
 !      call lsmpi_local_reduction(phase_cntrs,nphases,infpar%master)
 !#endif
 !
 !      if(master)then
 !         write(*,'("INTEGRAL total time               ",g10.3,g10.3,g10.3)')&
 !            & tot_intloop_max     ,      tot_intloop      /dble(nnod),tot_intloop_min 
 !         write(*,'("INTEGRAL time_t4fg_tot           ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_t4fg_tot_max  ,  time_t4fg_tot   /dble(nnod),time_t4fg_tot_min  ,  time_t4fg_tot   / tot_intloop
 !         write(*,'("INTEGRAL time_t3fa_tot           ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_t3fa_tot_max  ,  time_t3fa_tot   /dble(nnod),time_t3fa_tot_min  ,  time_t3fa_tot   / tot_intloop
 !         write(*,'("INTEGRAL time_int1_tot            ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_int1_tot_max   ,  time_int1_tot    /dble(nnod),time_int1_tot_min   ,  time_int1_tot    / tot_intloop
 !         write(*,'("INTEGRAL time_cont1_tot           ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_cont1_tot_max  ,  time_cont1_tot   /dble(nnod),time_cont1_tot_min  ,  time_cont1_tot   / tot_intloop
 !         write(*,'("INTEGRAL time_cont2_tot           ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_cont2_tot_max  ,  time_cont2_tot   /dble(nnod),time_cont2_tot_min  ,  time_cont2_tot   / tot_intloop
 !         write(*,'("INTEGRAL time_cont3_tot           ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_cont3_tot_max  ,  time_cont3_tot   /dble(nnod),time_cont3_tot_min  ,  time_cont3_tot   / tot_intloop
 !         write(*,'("INTEGRAL time_cont4_tot           ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_cont4_tot_max  ,  time_cont4_tot   /dble(nnod),time_cont4_tot_min  ,  time_cont4_tot   / tot_intloop
 !         write(*,'("INTEGRAL time in lsmpi_win_unlock ",g10.3,g10.3,g10.3,g10.3)')&
 !            & unlock_time_max, unlock_time/dble(nnod),unlock_time_min,          unlock_time   / tot_intloop
 !         write(*,'("INTEGRAL time in lsmpi_wait       ",g10.3,g10.3,g10.3,g10.3)')&
 !            & waiting_time_max,   waiting_time  /dble(nnod),waiting_time_min,   waiting_time  / tot_intloop
 !         write(*,'("INTEGRAL time in lsmpi_win_flush  ",g10.3,g10.3,g10.3,g10.3)')&
 !            & flushing_time_max,  flushing_time /dble(nnod),flushing_time_min,  flushing_time / tot_intloop
 !         write(*,'("INTEGRAL time WORK                ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_w_max,phase_cntrs(PHASE_WORK_IDX)/dble(nnod),time_w_min,phase_cntrs(PHASE_WORK_IDX)/tot_intloop
 !         write(*,'("INTEGRAL time COMM                ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_c_max,phase_cntrs(PHASE_COMM_IDX)/dble(nnod),time_c_min,phase_cntrs(PHASE_COMM_IDX)/tot_intloop
 !         write(*,'("INTEGRAL time IDLE                ",g10.3,g10.3,g10.3,g10.3)')&
 !            & time_i_max,phase_cntrs(PHASE_IDLE_IDX)/dble(nnod),time_i_min,phase_cntrs(PHASE_IDLE_IDX)/tot_intloop
 !      endif
 !   endif
 !
 !
 !
 !   if(DECinfo%PL>2)then
 !      call print_norm(integral," NORM of the integral :",print_=(me==0))
 !   endif
 !
 !   if(.not.local)then
 !      integral%access_type = AT_MASTER_ACCESS
 !      trafo1%access_type = AT_MASTER_ACCESS
 !      trafo2%access_type = AT_MASTER_ACCESS
 !      trafo3%access_type = AT_MASTER_ACCESS
 !      trafo4%access_type = AT_MASTER_ACCESS
 !   endif
 !
 !
 !
  end subroutine get_4_batched_mo_int_par_debug





end module ccsd_left_trans
