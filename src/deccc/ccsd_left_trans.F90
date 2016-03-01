!> @file

!> Subroutines related to the construction of the CCSD residual
!> of the left transformation using tensor framework
!> \author Dmytro Bykov and Dmitry Lyakh 
!> \date   OCT 2015

module ccsd_left_trans

  ! ================= Declarations / Specifications =================
  use lsmpi_Bcast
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
  !>            govov           - mo integrals
  !>            fo              - ao fock matrix
  !>            xo,yo,xv,yv     - transformation matricies 
  !>            no,nv,nb        - dimentions 
  !>            iter            - current iteration 
  !>            MyLsItem        - integral info stuff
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
                                      & xo,yo,xv,yv,&  !transformation matricies
                                      & no,nv,nb,&     !number of occ, virt, basis
                                      & iter,&
                                      & MyLsItem)

    implicit none
 
    !INPUT declarations
    !******************
    type(tensor),intent(inout)    :: m1,m2
    type(tensor),intent(inout)    :: t1,t2
    type(tensor),intent(inout)    :: govov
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
    type(tensor)                  :: gvvvv, govvv
    type(mpi_realk)               :: w1
    integer(kind=ls_mpik)         :: lg_me, mode
    character                     :: intspec(5)
    integer(kind=ls_mpik)         :: me,nnod
 
    !Service variables
    integer                       :: i,j,a,os,vs,bs
    integer                       :: V2Batched,V4Batched
    integer                       :: blv2,blv4,bl
    logical                       :: master,local,bg,collective
 
    !INITIALIZE LOCAL INTERMEDIATES
    !******************************
    intspec = ['R','R','R','R','C']
    local   = .true.
    collective = .true.
    vs = t2%tdim(1)
    os = t2%tdim(4)
    bs = vs

#ifdef VAR_MPI
    local = infpar%lg_nodtot==1
#endif

    !Zero out omegas
    !call tensor_zero(rho1)
    !call tensor_zero(rho2)
    !DEBUG DEBUG DEBUG
    print *,'Safely arrived at get_ccsd_multipliers_parallel'
    !print *,'On Input we have:'
    !call print_norm(fo,"fo:",print_=.true.)
    !call print_norm(rho1,"rho1:",print_=.true.)
    !call print_norm(rho2,"rho2:",print_=.true.)
    !call print_norm(m1,"m1:",print_=.true.)
    !call print_norm(m2,"m2:",print_=.true.)
    !call print_norm(t1,"t1:",print_=.true.)
    !call print_norm(t2,"t2:",print_=.true.)
    print *,"rho2 access", rho2%access_type
    print *,"rho1 access", rho1%access_type
    print *,"fo access", fo%access_type
    print *,me,"m1 access1", m1%access_type,associated(m1%elm1),norm2(m1%elm1)
    print *,"m2 access", m2%access_type
    print *,"t1 access", t1%access_type
    print *,"t2 access", t2%access_type
    !DEBUG DEBUG DEBUG

    !GET SLAVES
#ifdef VAR_MPI
    me   = infpar%lg_mynum
    nnod = infpar%lg_nodtot
    mode = MPI_MODE_NOCHECK
    if(.not.local.and.me == infpar%master)then
      call get_slaves_ccsd_multipliers_parallel(rho1,rho2,govov,&
                                           &t1,t2,m1,m2,&
                                           &xo,yo,xv,yv,&
                                           &fo,iter,&
                                           & no,nv,nb,&
                                           & MyLsItem)
    endif 
    rho1%access_type       = AT_ALL_ACCESS
    rho2%access_type       = AT_ALL_ACCESS
    govov%access_type      = AT_ALL_ACCESS
    !tmp1%access_type       = AT_ALL_ACCESS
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
#endif

    write(*,*) 'I am here 1',infpar%lg_mynum,",",m2%dims,",",t2%dims


    !********************************
    !Get all intermediates
    !******************************** 
    !Get X5 and X2 initialized 
    call tensor_ainit(X5, [nv,no,no,no], 4, local=local, atype="TDAR", tdims=[vs,os,os,os] )
    call tensor_ainit(X2, [nv,nv], 2, local=local, atype="TDAR", tdims=[vs,vs] )
    call tensor_ainit(R1, [nv,no], 2, local=local, atype="TDAR", tdims=[vs,os] )
    call tensor_zero(R1)
    call tensor_contract(X2,'X2(fe)=z2(dkfl)t2(dkel)',m2,t2)
call print_norm(X2,"X2 norm:",print_=.true.)
    
    write(*,*) 'I am here 2'

    !Get needed Fock intermediates
    call tensor_ainit(tmp1,  [nb,no], 2, atype='LDAR')
    print *, 'I am here 2.1'
    call tensor_ainit(tmp2,  [nb,nv], 2, atype='LDAR')
    print *, 'I am here 2.2'
    call tensor_ainit(t1Foo, [no,no], 2, atype='LDAR')
    print *, 'I am here 2.3'
    call tensor_ainit(t1Fov, [no,nv], 2, atype='LDAR')
    print *, 'I am here 2.4'
    call tensor_ainit(t1Fvv, [nv,nv], 2, atype='LDAR')
    print *, 'I am here 2.5'
    call tensor_contract(tmp1,'T(alpha,i) = F(alpha,beta)*X(beta,i)',fo,yo)
    print *, 'I am here 2.6'
    call tensor_contract(t1Foo,'F(i,j) = X(alpha,i)*T(alpha,j)',xo,tmp1)
    write(*,*) 'I am here 2.7'
    call tensor_contract(tmp2,'T(alpha,a) = F(alpha,beta)*X(beta,a)',fo,yv)
    write(*,*) 'I am here 2.8'
    call tensor_contract(t1Fov,'F(i,a) = X(alpha,i)*T(alpha,a)',xo,tmp2)
    write(*,*) 'I am here 2.9'
    call tensor_contract(t1Fvv,'F(a,b) = X(alpha,a)*T(alpha,b)',xv,tmp2)
    write(*,*) 'I am here 2.10'
    call tensor_free(tmp2)
    write(*,*) 'I am here 2.11'
    call tensor_free(tmp1)

call print_norm(t1Fov,"t1Fov norm:",print_=.true.)
call print_norm(t1Fvv,"t1Fvv norm:",print_=.true.)
call print_norm(t1Foo,"t1Foo norm:",print_=.true.)

    print *, 'I am here 3'

    !Get classes of MO integrals
    call tensor_ainit(goovv, [no,no,nv,nv], 4, local=local, atype="TDAR", tdims=[os,os,vs,vs] )
    call tensor_zero(goovv)
    call get_mo_integral_par(goovv,xo,yo,xv,yv,mylsitem,intspec,local,collective)
call print_norm(goovv,"goovv norm:",print_=.true.)

    call tensor_ainit(gooov, [no,no,no,nv], 4, local=local, atype="TDAR", tdims=[os,os,os,vs] )
    call get_mo_integral_par(gooov,xo,yo,xo,yv,mylsitem,intspec,local,collective)
    call tensor_ainit(gvooo, [nv,no,no,no], 4, local=local, atype="TDAR", tdims=[vs,os,os,os] )
    call get_mo_integral_par(gvooo,xv,yo,xo,yo,mylsitem,intspec,local,collective)
    call tensor_ainit(goooo, [no,no,no,no], 4, local=local, atype="TDAR", tdims=[os,os,os,os] )
    call get_mo_integral_par(goooo,xo,yo,xo,yo,mylsitem,intspec,local,collective)
    
call print_norm(gooov,"gooov norm:",print_=.true.)
call print_norm(gvooo,"gvooo norm:",print_=.true.)
call print_norm(goooo,"goooo norm:",print_=.true.)

    write(*,*) 'I am here 4'
    !Get classes of L
    call tensor_ainit(lovov, [no,nv,no,nv], 4, local=local, atype="TDAR", tdims=[os,vs,os,vs] )
    call tensor_add(lovov, 2.0E0_realk,govov, a = 0.0E0_realk)
    call tensor_add(lovov,-1.0E0_realk,govov, order=[1,4,3,2] )

    write(*,*) 'I am here 5'
    call tensor_ainit(gvoov, [nv,no,no,nv], 4, local=local, atype="TDAR", tdims=[vs,os,os,vs] )
    call get_mo_integral_par(gvoov,xv,yo,xo,yv,mylsitem,intspec,local,collective)
    call tensor_ainit(lvoov, [nv,no,no,nv], 4, local=local, atype="TDAR", tdims=[vs,os,os,vs] )
    call tensor_add(lvoov, 2.0E0_realk,gvoov, a = 0.0E0_realk)
    call tensor_free(gvoov)
    call tensor_add(lvoov,-1.0E0_realk,goovv, order=[3,2,1,4] )

    write(*,*) 'I am here 6'
    call tensor_ainit(lovoo, [no,nv,no,no], 4, local=local, atype="TDAR", tdims=[os,vs,os,os] )
    call tensor_add(lovoo, 2.0E0_realk,gooov, order=[3,4,1,2], a = 0.0E0_realk)
    call tensor_add(lovoo,-1.0E0_realk,gooov, order=[1,4,3,2] )
    write(*,*) 'I am here 7'

call print_norm(lovov,"lovov norm:",print_=.true.)
call print_norm(lovoo,"lovoo norm:",print_=.true.)
call print_norm(lvoov,"lvoov norm:",print_=.true.)
    !********************************
    !Do the contructions in batches
    !******************************** 

    !Here loop over two batched virtual indices must be started
    !DEBUG - so far:  
    bl   = nv

    !start loop over 2 batced MO virtual indecies 
    do V2Batched = 1, nv, bl
      do V4Batched = 1, nv, bl

        !Calculate 4 batched MO integrals
        !******************************** 
        bg = mem_is_background_buf_init()
             
             if(nv-V2Batched<bl)then 
               blv2 = nv-V2Batched+1
             else
               blv2 = bl
             endif 

             if(nv-V4Batched<bl)then 
               blv4 = nv-V4Batched+1
             else
               blv4 = bl
             endif 
    
    print *,"blv2, blv4 ",blv2,blv4     

    call tensor_ainit( gvvvv, [nv,blv2,nv,blv4], 4, local=local, atype="TDAR", tdims=[vs,vs,vs,vs] ) 
    call tensor_ainit( govvv, [no,blv2,nv,blv4], 4, local=local, atype="TDAR", tdims=[os,vs,vs,vs] ) 
    !call tensor_ainit( X4, [nv,no,nv,nv], 4, local=local, atype="TDAR", tdims=[vs,os,vs,vs] ) 
    call tensor_ainit( X4, [nv,no,nv,blv4], 4, local=local, atype="TDAR", tdims=[vs,os,vs,vs] ) 
    !call tensor_ainit( X4v2, [nv,no,nv,blv2], 4, local=local, atype="TDAR", tdims=[vs,os,vs,vs] ) 
    !call tensor_ainit( X4v4, [nv,no,nv,blv4], 4, local=local, atype="TDAR", tdims=[vs,os,vs,vs] ) 

        !DEBUG DEBUG DEBUG
        write(*,*) 'Before get_4_batched_mo_int_par'
        !DEBUG DEBUG DEBUG

        call get_4_batched_mo_int_par(gvvvv,govvv,xo,xv,yo,yv,X4,V2Batched,&
                                      &V4Batched,blv2,blv4,MyLsItem,intspec,local,os,vs,bs)

        !DEBUG DEBUG DEBUG
        !call print_norm(m2,"m2:",print_=(infpar%lg_mynum==0))
        !call print_norm(gvvvv,"gvvvv:",print_=(infpar%lg_mynum==0))
        !call print_norm(govvv,"govvv:",print_=(infpar%lg_mynum==0))
        !call print_norm(X4,"X4:",print_=(infpar%lg_mynum==0))
        call print_norm(m2,"m2:",print_=.true.)
        call print_norm(gvvvv,"gvvvv:",print_=.true.)
        call print_norm(govvv,"govvv:",print_=.true.)
        call print_norm(X4,"X4:",print_=.true.)
        !DEBUG DEBUG DEBUG

        !DEBUG DEBUG DEBUG
        write(*,*) 'After get_4_batched_mo_int_par'
        !DEBUG DEBUG DEBUG
      
        !Calculate the intermediates
        !******************************** 
        call tensor_contract(rho2,'R2(aibj)+=alpha*m2(cidj)g(cadb)',m2,gvvvv,alpha=0.5E0_realk,force_sync=.true.)
        !destroy integral gcadb now!
call print_norm(rho2,"R2 1:",print_=.true.)
        call tensor_free(gvvvv)
    write(*,*) 'I am here 8'
       
        !X4 intermediate 
        call tensor_contract(X4,'X4(dkea)+=t2(djfk)g(jfea)*alpha',t2,govvv,alpha=-1.0E0_realk,force_sync=.true.)
        call tensor_contract(X4,'X4(dkea)+=t2(ejfk)g(jadf)*alpha',t2,govvv,alpha=-1.0E0_realk,force_sync=.true.)
        call tensor_contract(X4,'X4(dkea)+=t2(dkfj)g(jfea)*alpha',t2,govvv,alpha= 2.0E0_realk,force_sync=.true.) 
        call tensor_contract(X4,'X4(dkea)+=t2(dkfj)g(jaef)*alpha',t2,govvv,alpha=-1.0E0_realk,force_sync=.true.) 
call print_norm(t2,"t2 check:",print_=.true.)
call print_norm(X4,"X4 check:",print_=.true.)
    write(*,*) 'I am here 9'

        !R2 intermediate 

call print_norm(rho2,"R2 before :",print_=(me==0))
    !DEBUG - syncronize on the spot!
    call tensor_sync_replicated(m1)
call print_norm(m1,"m1 before :",print_=.true.)
call print_norm(govvv,"govvv before :",print_=.true.)
        call tensor_contract(rho2,'R2(aibj)+=m1(cj)g(iacb)*alpha',m1,govvv,alpha= 2.0E0_realk,force_sync=.true.)
        call tensor_contract(rho2,'R2(aibj)+=m1(cj)g(ibca)*alpha',m1,govvv,alpha=-1.0E0_realk,force_sync=.true.)
call print_norm(rho2,"R2 2:",print_=(me==0))
    write(*,*) 'I am here 10'
!stop 0

        !R1 intermediate
        call tensor_contract(R1,'R1(ai)+=X2(cb)g(iacb)*alpha',X2,govvv,alpha= 2.0E0_realk)
        call tensor_contract(R1,'R1(ai)+=X2(cb)g(ibca)*alpha',X2,govvv,alpha=-1.0E0_realk)
        call tensor_contract(R1,'R1(ai)+=m2(dkei)X4(dkea)',m2,X4,force_sync=.true.) 

call print_norm(R1,"R1 X2*giacb:",print_=.true.)

        !TODO this must be handled properly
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

    print *,'i am here 1',no,nv

    call tensor_contract(R1,'R1(ai)+=F(ie)X2(ae)*alpha',t1Fov,X2,alpha=-1.0E0_realk,force_sync=.true.)
call print_norm(R1,"R1 F*X2:",print_=.true.)

    print *,'i am here 2'
    !o3v3 contractions:
    !******************
    call tensor_ainit(X1,[nv,no,no,nv],4,local=local,atype="TDAR",tdims=[vs,os,os,vs] )
    !L:o2v2(ovov)
    call tensor_contract(X1,'X1(bkia)= t2(bkdl)L(ldia)*alpha',t2,lovov,alpha=2.0E0_realk,force_sync=.true.)    
    print *,'i am here 2.1'
    call tensor_contract(X1,'X1(bkia)+=t2(bldk)L(ldia)*alpha',t2,lovov,alpha=-1.0E0_realk,force_sync=.true.)
    !L:o2v2(voov)
    call tensor_add(X1,1.0E0_realk,lvoov)
    print *,'i am here 2.2'
    call tensor_contract(R1,'R1(ai)+=X1(bkia)z1(bk)',X1,m1,force_sync=.true.)
    print *,'i am here 2.3'

call print_norm(R1,"R1 X1*z1:",print_=.true.)
    call tensor_contract(X1,'X1(eimb)=t2(enfm)g(nbif)*alpha',t2,govov,alpha=-1.0E0_realk,force_sync=.true.)
    call tensor_add(X1,1.0E0_realk,goovv,order=[2,3,1,4])
    call tensor_contract(rho2,'R2(aibj)+=z2(amej)X1(eimb)*alpha',m2,X1,alpha=-1.0E0_realk,force_sync=.true.)
    call tensor_contract(rho2,'R2(aibj)+=z2(ajem)X1(eimb)*alpha',m2,X1,alpha=-0.5E0_realk,force_sync=.true.)
 
    call tensor_contract(X1,'X1(emjb) =t2(emfn)L(nfjb)*alpha',t2,lovov,alpha=2.0E0_realk,force_sync=.true.)
    call tensor_contract(X1,'X1(emjb)+=t2(enfm)L(nfjb)*alpha',t2,lovov,alpha=-1.0E0_realk,force_sync=.true.)
    call tensor_add(X1,1.0E0_realk,lvoov)
    call tensor_contract(rho2,'R2(aibj)+=z2(aiem)X1(emjb)',m2,X1,force_sync=.true.)
    call tensor_contract(rho2,'R2(aibj)+=z2(ajem)X1(emib)*alpha',m2,X1,alpha=-0.5E0_realk,force_sync=.true.)
    call tensor_free(X1)

call print_norm(rho2,"rho2 z2*X1:",print_=.true.)
    print *,'i am here 3'
    !# o4v2 contractions:
    !********************
    call tensor_contract(X5,'X5(dkil)+=t2(dkfj)L(jfil)*alpha',t2,lovoo,alpha=-1.0E0_realk,force_sync=.true.)
    call tensor_contract(X5,'X5(dkil)+=t2(djfl)g(jkif)',t2,gooov,force_sync=.true.)
    call tensor_contract(X5,'X5(dkil)+=t2(djfk)g(iljf)',t2,gooov,force_sync=.true.)
    call tensor_add(X5,-1.0E0_realk,gvooo)
    call tensor_contract(R1,'R1(ai)+=z2(dkal)X5(dkil)',m2,X5,force_sync=.true.)
    call tensor_free(X5)

    call tensor_ainit(X6,[no,no,no,no],4,local=local,atype="TDAR",tdims=[os,os,os,os] )
    call tensor_contract(X6,'X6(kijl)=z2(dkei)t2(djel)',m2,t2,force_sync=.true.)
    call tensor_contract(R1,'R1(ai)+=X6(kijl)g(jkla)',X6,gooov,force_sync=.true.)

    call tensor_contract(X6,'X6(jnim)=t2(fnem)g(jfie)',t2,govov,force_sync=.true.)
    call tensor_add(X6,1.0E0_realk,goooo)
    call tensor_contract(rho2,'R2(aibj)+=z2(ambn)X6(jnim)*alpha',m2,X6,alpha=0.5E0_realk,force_sync=.true.)

    call tensor_contract(X6,'X6(ijmn)=z2(cidj)t2(cmdn)',m2,t2,force_sync=.true.)
    call tensor_contract(rho2,'R2(aibj)+=X6(ijmn)g(manb)*alpha',X6,govov,alpha=0.5E0_realk,force_sync=.true.)
    call tensor_free(X6)

call print_norm(R1,"rho1 z2*X5:",print_=.true.)
call print_norm(rho2,"rho2 X6*g:",print_=.true.)
    print *,'i am here 4'
    !# 5th power contractions:
    !*************************
    !#L:o2v2(ovov)
    call tensor_cp_data(t1Fvv,X2)
    call tensor_contract(X2,'X2(ba)+=t2(dlbk)L(ldka)*alpha',t2,lovov,alpha=-1.0E0_realk,force_sync=.true.)        
    call tensor_contract(R1,'R1(ai)+=z1(bi)X2(ba)',m1,X2,force_sync=.true.)

    call tensor_contract(X2,'X2(af)=z2(eman)t2(emfn)',m2,t2,force_sync=.true.)
    call tensor_contract(rho2,'R2(aibj)+=L(ifjb)X2(af)*alpha',lovov,X2,alpha=-1.0E0_realk,force_sync=.true.)

    call tensor_cp_data(t1Fvv,X2)
    call tensor_contract(X2,'X2(eb)+=t2(fnem)L(nfmb)*alpha',t2,lovov,alpha=-1.0E0_realk,force_sync=.true.)
    call tensor_contract(rho2,'R2(aibj)+=z2(aiej)X2(eb)',m2,X2,force_sync=.true.)
    call tensor_free(X2)

    call tensor_ainit(X3,[no,no],2,local=local,atype="TDAR",tdims=[os,os] )
    !#L:o2v2(ovov)
    call tensor_cp_data(t1Foo,X3)
    call tensor_contract(X3,'X3(ij)+=t2(djbk)L(kbid)',t2,lovov,force_sync=.true.)            
    call tensor_contract(R1,'R1(ai)+=z1(aj)X3(ij)*alpha',m1,X3,alpha=-1.0E0_realk,force_sync=.true.)

    call tensor_contract(X3,'X3(jl)=z2(dkej)t2(dkel)',m2,t2,force_sync=.true.)
    !#L:o3v1(ooov)
    call tensor_contract(R1,'R1(ai)+=L(ialj)X3(jl)*alpha',lovoo,X3,alpha=-1.0E0_realk,force_sync=.true.)           
    call tensor_contract(R1,'R1(ai)+=F(la)X3(il)*alpha',t1Fov,X3,alpha=-1.0E0_realk,force_sync=.true.)

    call tensor_contract(X3,'X3(jn)=z2(emfj)t2(emfn)',m2,t2,force_sync=.true.)
    call tensor_contract(rho2,'R2(aibj)+=L(ianb)X3(jn)*alpha',lovov,X3,alpha=-1.0E0_realk,force_sync=.false.)

    call tensor_cp_data(t1Foo,X3)
    call tensor_contract(X3,'X3(jn)+=t2(fnem)L(mejf)',t2,lovov,force_sync=.true.)
    call tensor_contract(rho2,'R2(aibj)+=z2(aibn)X3(jn)*alpha',m2,X3,alpha=-1.0E0_realk,force_sync=.false.)
    call tensor_free(X3)

    call tensor_contract(rho2,'R2(aibj)+=z1(ak)L(jbik)*alpha',m1,lovoo,alpha=-1.0E0_realk,force_sync=.false.)
    print *,'i am here 5'

call print_norm(R1,"rho1 F*X3:",print_=.true.)
call print_norm(rho2,"rho2 z1*L:",print_=.true.)
    !# 4th power contractions:
    !*************************
    call tensor_contract(rho2,'R2(aibj)+=z1(ai)F(jb)*alpha',m1,t1Fov,alpha=2.0E0_realk,force_sync=.false.) 
    call tensor_contract(rho2,'R2(aibj)+=z1(aj)F(ib)*alpha',m1,t1Fov,alpha=-1.0E0_realk,force_sync=.true.)
    
    !DEBUG DEBUG DEBUG
    !print *,'Done with computations'
    !DEBUG DEBUG DEBUG
    
    print *,'i am here 6'
    !PERMUTE
    !*********************
    call tensor_ainit(X7,[nv,no,nv,no],4,local=local,atype="TDAR",tdims=[vs,os,vs,os] )
    call tensor_cp_data(rho2, X7)
    call tensor_add(rho2,1.0E0_realk,X7,order=[3,4,1,2])
    call tensor_free(X7)

    print *,'i am here 7'
    !ADD RIGHT HAND SIDES 
    !********************
    !DEBUG DEBUG DEBUG
    call print_norm(rho1,"singles end",print_=.true.)
    call print_norm(rho2,"rho2 without RHS:",print_=.true.)
    !DEBUG DEBUG DEBUG
    call tensor_add(rho2,2.0E0_realk,Lovov,order=[2,1,4,3])
    print *,me,'i am here 8',R1%itype,rho1%itype,TT_DENSE,TT_REPLICATED,TT_TILED_DIST
    call tensor_add(rho1,1.0E0_realk,R1)
    print *,'i am here 9'
    call tensor_add(rho1,2.0E0_realk,t1Fov,order=[2,1])
    print *,'i am here 10'
    !DEBUG DEBUG DEBUG
    call print_norm(rho1,"R1+RHS",print_=.true.)
    call print_norm(rho2,"R2+RHS",print_=.true.)
    !DEBUG DEBUG DEBUG
    
    !Deallocations 
    !********************
    call tensor_free(R1)

    print *,'i am here 11'


#ifdef VAR_MPI
    rho1%access_type       = AT_MASTER_ACCESS
    rho2%access_type       = AT_MASTER_ACCESS
    !tmp1%access_type       = AT_MASTER_ACCESS
    govov%access_type      = AT_MASTER_ACCESS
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
  subroutine get_4_batched_mo_int_par(gvvvv,govvv,trafo1,trafo2,trafo3,trafo4,X4,V2Batched,&
                                      &V4Batched,blv2,blv4,mylsitem,INTSPEC,local,os,vs,bs)

    implicit none

    !INPUT declarations
    !******************
    type(tensor), intent(in)     :: trafo1,trafo2,trafo3,trafo4
    type(lsitem), intent(inout)  :: mylsitem
    character,    intent(inout)  :: INTSPEC(5)
    logical,      intent(in)     :: local
    integer                      :: V2Batched,V4Batched
    integer                      :: blv2,blv4
    integer, intent(in)          :: os,vs,bs
    
    !OUTPUT
    !******
    type(tensor), intent(inout)  :: gvvvv
    type(tensor), intent(inout)  :: govvv
    type(tensor), intent(inout)  :: X4

    !LOCAL INTERMEDIATES
    !*******************
    !Integral stuff
    type(tensor)   :: xo,xv,yo,yv
    logical :: save_cs_screen, save_ps_screen
    integer :: alphaB,gammaB,dimAlpha,dimGamma
    integer :: MinAObatch
    integer :: idx,nb,no,nv,n1,n2,n3,n4
    integer :: m,n,j
    integer :: fa,fg,la,lg,i,k,l,myload,nba,nbg,biA,biG,bsA,bsG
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
    integer :: lt
    integer :: a
    integer :: ndimAs, ndimBs, ndimCs, ndimDs
    integer :: startA, startB, startC, startD
    integer :: dims(4), tdim(4), mtidx(4), order4(4), buf_done, buf_sent, tilenr
    integer(kind=8) :: nbu
    integer(kind=ls_mpik),pointer :: req(:)
#ifdef VAR_MPI
    integer(kind=ls_mpik), parameter :: mode = MPI_MODE_NOCHECK
#endif
    integer :: bl,bla,blb,blg,bld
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
       
    !DEBUG DEBUG DEBUG
    print *,"In the integral routine"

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

    ! This is the place
    save_cs_screen = mylsitem%setting%SCHEME%CS_SCREEN
    save_ps_screen = mylsitem%setting%SCHEME%PS_SCREEN
    mylsitem%setting%SCHEME%CS_SCREEN = .FALSE.
    mylsitem%setting%SCHEME%PS_SCREEN = .FALSE.
    doscreen = mylsitem%setting%SCHEME%CS_SCREEN.OR.mylsitem%setting%SCHEME%PS_SCREEN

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

    print *,"We are here 1"

    myload = 0

    gammaB   = 0
    alphaB   = 0
    modeBdim = [nbatchesAlpha,nbatchesGamma]
    jobidx   = 0
    buf_sent = 0
    buf_done = 0

    !DEBUG DEBUG DEBUG
    !only one go through the integral loop 
    !must be changed accordingly to avail memory
    bl = 5
    !DEBUG DEBUG DEBUG

    !DEBUG 
    !So far just the size of a basis

    no = n1
    nv = n2

    print *, "nb and bl", nb, bl
    print *, "no and nv", no, nv


    print *,"We are here 2",local
    
    print *,"We are here 3"
    call tensor_zero(gvvvv)
    call tensor_zero(govvv)

    call tensor_zero(X4)

    print *,"We are here 4"
    do AlphaBatched = 1, nb, bl
       do BetaBatched = 1, nb, bl
    print *,"We are here 5"

       !if(DECinfo%PL>2)then
       !      write (*, '("Rank",I3," starting job (",I3,"/",I3,",",I3,"/",I3,")")') &
       !         & me,alphaB,nbatchesAlpha,gammaB,nbatchesGamma
       !endif

       !call time_start_phase(PHASE_WORK, twall = time_int1 )

       !start loop over 2 batced AO indecies 
       do GammaBatched = 1, nb, bl
          do DeltaBatched = 1, nb, bl

             if(nb-AlphaBatched<bl)then 
               bla = nb-AlphaBatched+1
             else
               bla = bl
             endif 
             if(nb-BetaBatched<bl)then 
               blb = nb-BetaBatched+1
             else
               blb = bl
             endif 
             if(nb-GammaBatched<bl)then 
               blg = nb-GammaBatched+1
             else
               blg = bl
             endif 
             if(nb-DeltaBatched<bl)then 
               bld = nb-DeltaBatched+1
             else
               bld = bl
             endif 
    print *, "bla blb blg bld", bla, blb, blg, bld
             BatchDimAlpha  = bla
             BatchDimBeta   = blb
             BatchDimGamma  = blg
             BatchDimDelta  = bld
    
    call tensor_ainit( Cint, [bla,blb,blg,bld], 4, local=local, atype="TDAR", tdims=[bs,bs,bs,bs] )
    call tensor_zero(Cint)

             !DEBUG 
             !must be changed to proper starting values
             if(Cint%itype==TT_DENSE)then
    print *, "TT_DENSE CASE"
                ndimA = bla
                ndimB = blb
                ndimC = blg
                ndimD = bld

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
             else
    print *, "else then TT_DENSE CASE"
                 do lt=1,Cint%nlti
                    call get_midx(Cint%ti(lt)%gt,mtidx,Cint%ntpm,Cint%mode)
                    
                    startA = AlphaBatched + (mtidx(1)-1)*tensor_get_tdim_idx(Cint,1)
                    startB = BetaBatched  + (mtidx(2)-1)*tensor_get_tdim_idx(Cint,2)
                    startC = GammaBatched + (mtidx(3)-1)*tensor_get_tdim_idx(Cint,3)
                    startD = DeltaBatched + (mtidx(4)-1)*tensor_get_tdim_idx(Cint,4)

                    ndimA = Cint%ti(lt)%d(1)
                    ndimB = Cint%ti(lt)%d(2)
                    ndimC = Cint%ti(lt)%d(3)
                    ndimD = Cint%ti(lt)%d(4)

                    call II_GET_ERI_INTEGRALBLOCK_INQUIRE(DECinfo%output,DECinfo%output,Mylsitem%setting,&
                       & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
                       & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC)


                    call II_GET_ERI_INTEGRALBLOCK(DECinfo%output,DECinfo%output,Mylsitem%setting,&
                         & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
                         & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC,Cint%ti(lt)%t,w2,&
                         & DECinfo%IntegralThreshold,DECinfo%useIchor)
                 enddo
             endif

#ifdef VAR_MPI
    call tensor_barrier(.false.) 
#endif
    call print_norm(Cint,"Test norm Cint:",print_=.true.)

    !call tensor_ainit(yv, [bld,nv], 2, local=local, atype="TDAR", tdims=[bs,vs])
    !call copy_stripe_from_full_matrix(trafo4%elm1,w1,DeltaBatched,bld,nb,nv)
    !call tensor_convert(w1,yv)
    call tensor_ainit(yv, [bld,blv4], 2, atype="LDAR")
    call copy_block_from_full_matrix(trafo4%elm1,w1,DeltaBatched,bld,V4Batched,blv4,nb,nv)
    call tensor_convert(w1,yv)

    !DEBUG
    !print *, "Debug print trafo4: "
    !do a=1,trafo4%nelms
    ! if (ABS(trafo4%elm1(a))>0.00000001)then
    !   write (*,'(i5,F12.8)') a, trafo4%elm1(a)
    ! endif
    !end do
    !write(*, *) ''
!    do i=1,trafo4%dims(1)
!      do j=1,trafo4%dims(2)
!        write(*,'(f16.10)',advance='no') trafo4%elm2(i,j)
!      end do
!      write(*, *) ''
!    end do
!    write(*, *) ''
!    do i=1,yv%dims(1)
!      do j=1,yv%dims(2)
!        write(*,'(f16.10)',advance='no') tensor_get_elm(yv,[i,j])
!      end do
!      write(*, *) ''
!    end do
    !DEBUG
    !print *, "Debug print yv: "
    !do a=1,yv%nelms
    ! if (ABS(trafo4%elm1(a))>0.00000001)then
    !   write (*,'(i5,F12.8)') a, yv%elm1(a)
    ! endif
    !end do

             !call tensor_ainit( int1, [bla,blb,blg,nv], 4, local=local, atype="TDAR", tdims=[bs,bs,bs,vs]) 
             !call tensor_contract(int1,'int1(ABGb)=Cint(ABGD)trafo4(Db)',Cint,yv,force_sync=.true.)
             !call tensor_free(Cint)
             call tensor_ainit( int1, [bla,blb,blg,blv4], 4, local=local, atype="TDAR", tdims=[bs,bs,bs,vs]) 
             call tensor_contract(int1,'int1(ABGb)=Cint(ABGD)trafo4(Db)',Cint,yv,force_sync=.true.)
             call tensor_free(Cint)
    call print_norm(yv,"NORM(yv):",print_=.true.)
    call print_norm(int1,"NORM(int1):",print_=.true.)
    print *,"We are here 9"
    
    call tensor_ainit(xv, [blg,nv], 2, atype="LDAR")
    call copy_stripe_from_full_matrix(trafo2%elm1,w1,GammaBatched,blg,nb,nv)
    call tensor_convert(w1,xv)

             !call tensor_ainit( int2, [bla,blb,nv,nv], 4, local=local, atype="TDAR", tdims=[bs,bs,vs,vs] ) 
             !call tensor_contract(int2,'int2(mndb)=int1(mnrb)trafo2(rd)',int1,xv)
             !call tensor_free(int1)
             call tensor_ainit( int2, [bla,blb,nv,blv4], 4, local=local, atype="TDAR", tdims=[bs,bs,vs,vs] ) 
             call tensor_contract(int2,'int2(mndb)=int1(mnrb)trafo2(rd)',int1,xv,force_sync=.true.)
             call tensor_free(int1)
    
    print *,"We are here 10",trafo3%itype,TT_DENSE,TT_REPLICATED
    call tensor_ainit(yo, [blb,no], 2, atype="LDAR")
    call copy_stripe_from_full_matrix(trafo3%elm1,w1,BetaBatched,blb,nb,no)
    call tensor_convert(w1,yo)
    print *,"We are here 10.1"

    call tensor_free(xv)
    call tensor_ainit(xv, [bla,nv], 2, atype="LDAR")
    call copy_stripe_from_full_matrix(trafo2%elm1,w1,AlphaBatched,bla,nb,nv)
    call tensor_convert(w1,xv)
    print *,"We are here 10.2"

             !call tensor_ainit( int1, [bla,no,nv,nv], 4, local=local, atype="TDAR", tdims=[bs,os,vs,vs] ) 
             !call tensor_contract(int1,'int1(mkea)=int2(mnea)trafo3(nk)',int2,yo)
             !call tensor_contract(X4,'X4(dkea)+=int1(Mkea)trafo2(Md)',int1,xv)
             !call tensor_free(int1)
             call tensor_ainit( int1, [bla,no,nv,blv4], 4, local=local, atype="TDAR", tdims=[bs,os,vs,vs] ) 
             call tensor_contract(int1,'int1(mkea)=int2(mnea)trafo3(nk)',int2,yo,force_sync=.true.)
             call tensor_contract(X4,'X4(dkea)+=int1(Mkea)trafo2(Md)',int1,xv,force_sync=.true.)
             call tensor_free(int1)

    !call tensor_free(yv)
    !call tensor_ainit(yv, [blb,nv], 2, local=local, atype="TDAR", tdims=[bs,vs])
    !call copy_stripe_from_full_matrix(trafo4%elm1,w1,BetaBatched,blb,nb,nv)
    !call tensor_convert(w1,yv)
    call tensor_free(yv)
    call tensor_ainit(yv, [blb,blv2], 2, atype="LDAR")
    call copy_block_from_full_matrix(trafo4%elm1,w1,BetaBatched,blb,V2Batched,blv2,nb,nv)
    call tensor_convert(w1,yv)
    print *,"We are here 10.3"
    
             !call tensor_ainit( int1, [bla,nv,nv,nv], 4, local=local, atype="TDAR", tdims=[bs,vs,vs,vs] ) 
             !call tensor_contract(int1,'int1(madb)=int2(mndb)trafo4(na)',int2,yv)
             !call tensor_free(int2)
             call tensor_ainit( int1, [bla,blv2,nv,blv4], 4, local=local, atype="TDAR", tdims=[bs,vs,vs,vs] ) 
    print *,"We are here 10.4"
             call tensor_contract(int1,'int1(madb)=int2(mndb)trafo4(na)',int2,yv,force_sync=.true.)
    print *,"We are here 10.5"
             call tensor_free(int2)
    print *,"We are here 10.6"

             call tensor_contract(gvvvv,'gvvvv(cadb)+=int1(madb)trafo2(mc)',int1,xv,force_sync=.true.)
    print *,"We are here 10.7"
    
    call tensor_ainit(xo, [bla,no], 2, atype="LDAR")
    print *,"We are here 10.8"
    call copy_stripe_from_full_matrix(trafo1%elm1,w1,AlphaBatched,bla,nb,no)
    print *,"We are here 10.9"
    call tensor_convert(w1,xo)
    call print_norm(xo,"NORM(xo):",print_=.true.)
    call print_norm(int1,"NORM(int1):",print_=.true.)
    print *,"We are here 10.10",int1%ntiles,int1%nlti,int1%ntpm
    print *,"We are here 10.10.1",govvv%ntiles,govvv%nlti,govvv%ntpm
    print *,"We are here 10.10.2",gvvvv%ntiles,gvvvv%nlti,gvvvv%ntpm

             !call tensor_contract(govvv,'govvv(jfea)+=int1(mfea)trafo1(mj)',int1,xo,force_sync=.true.)
             mtidx = [4,1,2,3]
             call tensor_contract(1.0E0_realk,int1,xo,[1],[1],1,1.0E0_realk,govvv,mtidx,force_sync=.true.)
    print *,"We are here 10.11"

             call tensor_free(int1)
             call tensor_free(xo)
             call tensor_free(yo)
             call tensor_free(xv)
             call tensor_free(yv)
    print *,"We are here 11"

    !write(*, *) 'Gvvvv'
    !write(*, *) ''
    !do i=1,gvvvv%dims(1)
    !  do j=1,gvvvv%dims(2)
    !do k=1,gvvvv%dims(3)
    !  do l=1,gvvvv%dims(4)
    !    write(*,'(f16.10)',advance='no') gvvvv%elm4(i,j,k,l)
    !  end do
    !  write(*, *) ''
    !end do
    !  write(*, *) ''
    !end do
    !  write(*, *) ''
    !end do
    !write(*, *) ''

          enddo
       enddo

       enddo
    enddo


    !write(*, *) 'Gvvvv full'
    !write(*, *) ''
    !do i=1,gvvvv%dims(1)
    !  do j=1,gvvvv%dims(2)
    !do k=1,gvvvv%dims(3)
    !  do l=1,gvvvv%dims(4)
    !    write(*,'(f16.10)',advance='no') gvvvv%elm4(i,j,k,l)
    !  end do
    !  write(*, *) ''
    !end do
    !  write(*, *) ''
    !end do
    !  write(*, *) ''
    !end do
    !write(*, *) ''
    !STOP 737    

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

  end subroutine get_4_batched_mo_int_par

end module ccsd_left_trans

subroutine get_ccsd_multipliers_parallel_slave()
use tensor_interface_module
use typedeftype
use ccsd_left_trans
use decmpi_module

   implicit none
    
    !INPUT declarations
    !******************
    type(tensor)    :: m1,m2
    type(tensor)    :: t1,t2
    type(tensor)    :: govov
    type(tensor)    :: xo,yo,xv,yv
    type(tensor)    :: fo
    integer         :: no,nv,nb
    type(lsitem)    :: MyLsItem
    integer         :: iter 
    type(tensor)    :: rho1,rho2


   call get_slaves_ccsd_multipliers_parallel(rho1,rho2,govov,&
                                        &t1,t2,m1,m2,&
                                        &xo,yo,xv,yv,&
                                        &fo,iter,&
                                        &no,nv,nb,&
                                        &MyLsItem)
   call get_ccsd_multipliers_parallel&
                                      &(rho1,rho2,&    !residuals 
                                      & govov,&        !integrals
                                      & t1,t2,m1,m2,&  !amps and mults
                                      & fo,&           !AO Fock matrix 
                                      & xo,yo,xv,yv,&  !transformation matricies
                                      & no,nv,nb,&     !number of occ, virt, basis
                                      & iter,&
                                      & MyLsItem)
end subroutine get_ccsd_multipliers_parallel_slave

