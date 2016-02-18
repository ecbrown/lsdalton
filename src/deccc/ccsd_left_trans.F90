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
    type(tensor)                  :: integral
    type(tensor)                  :: gvvvv, govvv
    type(mpi_realk)               :: w1
    integer(kind=ls_mpik)         :: lg_me, mode
    character                     :: intspec(5)
    integer(kind=ls_mpik)         :: me,nnod
 
    !Service variables
    integer                       :: i,j,a,os,vs
    integer                       :: V2Batched,V4Batched
    integer                       :: blv2,blv4
    logical                       :: master,local,bg,collective
 
    !INITIALIZE LOCAL INTERMEDIATES
    !******************************
    intspec = ['R','R','R','R','C']
    local   = .true.
    collective = .false.

#ifdef VAR_MPI
    local = infpar%lg_nodtot==1
#endif

    !Zero out omegas
    call tensor_zero(rho1)
    call tensor_zero(rho2)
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
    rho1%access_type       = AT_ALL_ACCESS
    rho2%access_type       = AT_ALL_ACCESS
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
    if(.not.local) call tensor_lock_local_wins(rho2,'e',mode)
#endif

    write(*,*) 'I am here 1'

    !********************************
    !Get all intermediates
    !******************************** 
    !Get X5 and X2 initialized 
    call tensor_ainit(X5, [nv,no,no,no], 4, local=local, atype="TDAR", tdims=[nv,no,no,no] )
    call tensor_ainit(X2, [nv,nv], 2, local=local, atype="TDAR", tdims=[nv,nv] )
    call tensor_contract(X2,'X2(fe)=z2(dkfl)t2(dkel)',m2,t2)
    
    write(*,*) 'I am here 2'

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
    call tensor_free(tmp2)
    call tensor_free(tmp1)

    write(*,*) 'I am here 3'

    !Get classes of MO integrals
    call tensor_ainit(goovv, [no,no,nv,nv], 4, local=local, atype="TDAR", tdims=[no,no,nv,nv] )
    call get_mo_integral_par(goovv,xo,yo,xv,yv,mylsitem,intspec,local,collective)
    call tensor_ainit(gooov, [no,no,no,nv], 4, local=local, atype="TDAR", tdims=[no,no,no,nv] )
    call get_mo_integral_par(gooov,xo,yo,xo,yv,mylsitem,intspec,local,collective)
    call tensor_ainit(gvooo, [nv,no,no,no], 4, local=local, atype="TDAR", tdims=[nv,no,no,no] )
    call get_mo_integral_par(gvooo,xv,yo,xo,yo,mylsitem,intspec,local,collective)
    call tensor_ainit(goooo, [no,no,no,no], 4, local=local, atype="TDAR", tdims=[no,no,no,no] )
    call get_mo_integral_par(goooo,xo,yo,xo,yo,mylsitem,intspec,local,collective)
    
    write(*,*) 'I am here 4'
    !Get classes of L
    call tensor_ainit(lovov, [no,nv,no,nv], 4, local=local, atype="TDAR", tdims=[no,nv,no,nv] )
    call tensor_add(lovov, 2.0E0_realk,govov, a = 0.0E0_realk)
    call tensor_add(lovov,-1.0E0_realk,govov, order=[1,4,3,2] )

    write(*,*) 'I am here 5'
    call tensor_ainit(gvoov, [nv,no,no,nv], 4, local=local, atype="TDAR", tdims=[nv,no,no,nv] )
    call get_mo_integral_par(gvoov,xv,yo,xo,yv,mylsitem,intspec,local,collective)
    call tensor_ainit(lvoov, [nv,no,no,nv], 4, local=local, atype="TDAR", tdims=[nv,no,no,nv] )
    call tensor_add(lvoov, 2.0E0_realk,gvoov, a = 0.0E0_realk)
    call tensor_free(gvoov)
    call tensor_add(lvoov,-1.0E0_realk,goovv, order=[3,2,1,4] )

    write(*,*) 'I am here 6'
    call tensor_ainit(lovoo, [no,nv,no,no], 4, local=local, atype="TDAR", tdims=[no,nv,no,no] )
    call tensor_add(lovoo, 2.0E0_realk,gooov, order=[3,4,1,2], a = 0.0E0_realk)
    call tensor_add(lovoo,-1.0E0_realk,gooov, order=[1,4,3,2] )
    write(*,*) 'I am here 7'

    !********************************
    !Do the contructions in batches
    !******************************** 

    !Here loop over two batched virtual indices must be started
    !DEBUG - so far:  
    blv2 = nv
    blv4 = nv
 
    !start loop over 2 batced MO virtual indecies 
    do V2Batched = 1, nv, blv2
      do V4Batched = 1, nv, blv4

        !Calculate 4 batched MO integrals
        !******************************** 
        bg = mem_is_background_buf_init()

        !DEBUG DEBUG DEBUG
        write(*,*) 'Before get_4_batched_mo_int_par'
        !DEBUG DEBUG DEBUG

        call get_4_batched_mo_int_par(gvvvv,govvv,xo,xv,yo,yv,X4,V2Batched,&
                                      &V4Batched,blv2,blv4,MyLsItem,intspec,local)

        !DEBUG DEBUG DEBUG
        call print_norm(m2%elm1,nv*no*nv*no*i8,"m2:")
        call print_norm(govvv%elm1,no*nv*nv*nv*i8,"govvv:")
        call print_norm(gvvvv%elm1,nv*nv*nv*nv*i8,"gvvvv:")
        call print_norm(X4%elm1,nv*no*nv*nv*i8,"X4 after batching:")
        !DEBUG DEBUG DEBUG

        !DEBUG DEBUG DEBUG
        write(*,*) 'After get_4_batched_mo_int_par'
        !DEBUG DEBUG DEBUG
      
        !Calculate the intermediates
        !******************************** 
        call tensor_contract(rho2,'R2(aibj)+=alpha*m2(cidj)g(cadb)',m2,gvvvv,alpha=0.5E0_realk)
        !destroy integral gcadb now!
        call tensor_free(gvvvv)
       
        !X4 intermediate 
        call tensor_contract(X4,'X4(dkea)+=t2(djfk)g(jfea)*alpha',t2,govvv,alpha=-1.0E0_realk)
        call tensor_contract(X4,'X4(dkea)+=t2(ejfk)g(jadf)*alpha',t2,govvv,alpha=-1.0E0_realk)
        call tensor_contract(X4,'X4(dkea)+=t2(dkfj)g(jfea)*alpha',t2,govvv,alpha= 2.0E0_realk) 
        call tensor_contract(X4,'X4(dkea)+=t2(dkfj)g(jaef)*alpha',t2,govvv,alpha=-1.0E0_realk) 

        !R2 intermediate 
        call tensor_contract(rho2,'R2(aibj)+=m1(cj)g(iacb)*alpha',m1,govvv,alpha= 2.0E0_realk)
        call tensor_contract(rho2,'R2(aibj)+=m1(cj)g(ibca)*alpha',m1,govvv,alpha=-1.0E0_realk)

        !R1 intermediate
        call tensor_contract(rho1,'R1(ai)+=X2(cb)g(iacb)*alpha',X2,govvv,alpha= 2.0E0_realk)
        call tensor_contract(rho1,'R1(ai)+=X2(cb)g(ibca)*alpha',X2,govvv,alpha=-1.0E0_realk)
        call tensor_contract(rho1,'R1(ai)+=m2(dkei)X4(dkea)',m2,X4,force_sync=.true.) 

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

    call tensor_contract(rho1,'R1(ai)+=F(ie)X2(ae)*alpha',t1Fov,X2,alpha=-1.0E0_realk)

    print *,'i am here 2'
    !o3v3 contractions:
    !******************
    call tensor_ainit(X1,[nv,no,no,nv],4,local=local,atype="TDAR",tdims=[nv,no,no,nv] )
    !L:o2v2(ovov)
    call tensor_contract(X1,'X1(bkia)= t2(bkdl)L(ldia)*alpha',t2,lovov,alpha=2.0E0_realk)    
    call tensor_contract(X1,'X1(bkia)+=t2(bldk)L(ldia)*alpha',t2,lovov,alpha=-1.0E0_realk)
    !L:o2v2(voov)
    call tensor_add(X1,1.0E0_realk,lvoov)
    call tensor_contract(rho1,'R1(ai)+=z1(bk)X1(bkia)',m1,X1)

    call tensor_contract(X1,'X1(eimb)=t2(enfm)g(nbif)*alpha',t2,govov,alpha=-1.0E0_realk)
    call tensor_add(X1,1.0E0_realk,goovv,order=[2,3,1,4])
    call tensor_contract(rho2,'R2(aibj)+=z2(amej)X1(eimb)*alpha',m2,X1,alpha=-1.0E0_realk)
    call tensor_contract(rho2,'R2(aibj)+=z2(ajem)X1(eimb)*alpha',m2,X1,alpha=-0.5E0_realk)
 
    call tensor_contract(X1,'X1(emjb) =t2(emfn)L(nfjb)*alpha',t2,lovov,alpha=2.0E0_realk)
    call tensor_contract(X1,'X1(emjb)+=t2(enfm)L(nfjb)*alpha',t2,lovov,alpha=-1.0E0_realk)
    call tensor_add(X1,1.0E0_realk,lvoov)
    call tensor_contract(rho2,'R2(aibj)+=z2(aiem)X1(emjb)',m2,X1)
    call tensor_contract(rho2,'R2(aibj)+=z2(ajem)X1(emib)*alpha',m2,X1,alpha=-0.5E0_realk)
    call tensor_free(X1)

    print *,'i am here 3'
    !# o4v2 contractions:
    !********************
    call tensor_contract(X5,'X5(dkil)+=t2(dkfj)L(jfil)*alpha',t2,lovoo,alpha=-1.0E0_realk)
    call tensor_contract(X5,'X5(dkil)+=t2(djfl)g(jkif)',t2,gooov)
    call tensor_contract(X5,'X5(dkil)+=t2(djfk)g(iljf)',t2,gooov)
    call tensor_add(X5,-1.0E0_realk,gvooo)
    call tensor_contract(rho1,'R1(ai)+=z2(dkal)X5(dkil)',m2,X5)
    call tensor_free(X5)

    call tensor_ainit(X6,[no,no,no,no],4,local=local,atype="TDAR",tdims=[no,no,no,no] )
    call tensor_contract(X6,'X6(kijl)=z2(dkei)t2(djel)',m2,t2)
    call tensor_contract(rho1,'R1(ai)+=X6(kijl)g(jkla)',X6,gooov)

    call tensor_contract(X6,'X6(jnim)=t2(fnem)g(jfie)',t2,govov)
    call tensor_add(X6,1.0E0_realk,goooo)
    call tensor_contract(rho2,'R2(aibj)+=z2(ambn)X6(jnim)*alpha',m2,X6,alpha=0.5E0_realk)

    call tensor_contract(X6,'X6(ijmn)=z2(cidj)t2(cmdn)',m2,t2)
    call tensor_contract(rho2,'R2(aibj)+=X6(ijmn)g(manb)*alpha',X6,govov,alpha=0.5E0_realk)
    call tensor_free(X6)

    print *,'i am here 4'
    !# 5th power contractions:
    !*************************
    !#L:o2v2(ovov)
    call tensor_contract(X2,'X2(ba)=t2(dlbk)L(ldka)*alpha',t2,lovov,alpha=-1.0E0_realk)        
    call tensor_add(X2,1.0E0_realk,t1Fvv)
    call tensor_contract(rho1,'R1(ai)+=z1(bi)X2(ba)',m1,X2)

    call tensor_contract(X2,'X2(af)=z2(eman)t2(emfn)',m2,t2)
    call tensor_contract(rho2,'R2(aibj)+=L(ifjb)X2(af)*alpha',lovov,X2,alpha=-1.0E0_realk)

    call tensor_contract(X2,'X2(eb)=t2(fnem)L(nfmb)*alpha',t2,lovov,alpha=-1.0E0_realk)
    call tensor_add(X2,1.0E0_realk,t1Fvv)
    call tensor_contract(rho2,'R2(aibj)+=z2(aiej)X2(eb)',m2,X2)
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

    call tensor_contract(X3,'X3(jn)=z2(emfj)t2(emfn)',m2,t2)
    call tensor_contract(rho2,'R2(aibj)+=L(ianb)X3(jn)*alpha',lovov,X3,alpha=-1.0E0_realk)

    call tensor_contract(X3,'X3(jn)=t2(fnem)L(mejf)',t2,lovov)
    call tensor_add(X3,1.0E0_realk,t1Foo)
    call tensor_contract(rho2,'R2(aibj)+=z2(aibn)X3(jn)*alpha',m2,X3,alpha=-1.0E0_realk)
    call tensor_free(X3)

    call tensor_contract(rho2,'R2(aibj)+=z1(ak)L(jbik)*alpha',m1,lovoo,alpha=-1.0E0_realk)
    print *,'i am here 5'

    !# 4th power contractions:
    !*************************
    call tensor_contract(rho2,'R2(aibj)+=z1(ai)F(jb)*alpha',m1,t1Fov,alpha=2.0E0_realk) 
    call tensor_contract(rho2,'R2(aibj)+=z1(aj)F(ib)*alpha',m1,t1Fov,alpha=-1.0E0_realk)
    
    !DEBUG DEBUG DEBUG
    !print *,'Done with computations'
    !DEBUG DEBUG DEBUG
    
    print *,'i am here 6'
    !PERMUTE
    !*********************
    call tensor_ainit(X7,[nv,no,nv,no],4,local=local,atype="TDAR",tdims=[nv,no,nv,no] )
    call tensor_cp_data(rho2, X7)
    call tensor_add(rho2,1.0E0_realk,X7,order=[3,4,1,2])
    call tensor_free(X7)

    print *,'i am here 7'
    !ADD RIGHT HAND SIDES 
    !********************
    !DEBUG DEBUG DEBUG
    !call print_norm(rho1,"singles end",print_=.true.)
    !call print_norm(rho2,"rho2 without RHS:",print_=.true.)
    !DEBUG DEBUG DEBUG
    call tensor_add(rho2,2.0E0_realk,Lovov,order=[2,1,4,3])
    print *,'i am here 8'
    call tensor_add(rho1,2.0E0_realk,t1Fov,order=[2,1])
    !DEBUG DEBUG DEBUG
    !call print_norm(rho1,"R1+RHS",print_=.true.)
    !call print_norm(rho2,"R2+RHS",print_=.true.)
    !DEBUG DEBUG DEBUG
    
    !Deallocations 
    !********************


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
  subroutine get_4_batched_mo_int_par(gvvvv,govvv,trafo1,trafo2,trafo3,trafo4,X4,V2Batched,&
                                      &V4Batched,blv2,blv4,mylsitem,INTSPEC,local)

    implicit none

    !INPUT declarations
    !******************
    type(tensor), intent(in)     :: trafo1,trafo2,trafo3,trafo4
    type(lsitem), intent(inout)  :: mylsitem
    character,    intent(inout)  :: INTSPEC(5)
    logical,      intent(in)     :: local
    integer                      :: V2Batched,V4Batched
    integer                      :: blv2,blv4
    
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
    integer :: vs,os,bs
    integer :: a
    integer :: ndimAs, ndimBs, ndimCs, ndimDs
    integer :: startA, startB, startC, startD
    integer :: dims(4), tdim(4), starts(4), order4(4), buf_done, buf_sent, tilenr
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
    bl = nb/2
    !DEBUG DEBUG DEBUG

    !DEBUG 
    !So far just the size of a basis

    no = n1
    nv = n2

    vs = nv
    os = no
    bs = nb

    !bl = nb/2
    print *, "nb and bl", nb, bl
    print *, "no and nv", no, nv


    print *,"We are here 2",local
    call tensor_ainit( gvvvv, [nv,nv,nv,nv], 4, local=local, atype="TDAR", tdims=[vs,vs,vs,vs] ) 
    call tensor_ainit( govvv, [no,nv,nv,nv], 4, local=local, atype="TDAR", tdims=[os,vs,vs,vs] ) 
    call tensor_ainit( X4, [nv,no,nv,nv], 4, local=local, atype="TDAR", tdims=[nv,no,nv,nv] ) 
    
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
    
    ndimA = bla
    ndimB = blb
    ndimC = blg
    ndimD = bld

    call tensor_ainit( Cint, [bla,blb,blg,bld], 4, local=local, atype="TDAR" )

             !DEBUG 
             !must be changed to proper starting values
             startA = AlphaBatched
             startB = BetaBatched
             startC = GammaBatched
             startD = DeltaBatched
    
    print *,"We are here 6",AlphaBatched,BetaBatched,GammaBatched,DeltaBatched

             call II_GET_ERI_INTEGRALBLOCK_INQUIRE(DECinfo%output,DECinfo%output,Mylsitem%setting,&
                & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
                & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC)

    print *,"We are here 7"
    print *,"ndimA, B, C, D",ndimA,ndimB,ndimC,ndimD
    print *,"ndimAs,Bs,Cs,Ds",ndimAs,ndimBs,ndimCs,ndimDs
    print *,"startA, B, C, D",startA,startB,startC,startD

             call II_GET_ERI_INTEGRALBLOCK(DECinfo%output,DECinfo%output,Mylsitem%setting,&
                  & startA,startB,startC,startD,ndimA,ndimB,ndimC,ndimD,&
                  & ndimAs,ndimBs,ndimCs,ndimDs,INTSPEC,Cint%elm1,w2,&
                  & DECinfo%IntegralThreshold,DECinfo%useIchor)
    print *,"We are here 8"

             !call print_norm(Cint%elm1,bl**4*i8,"Test norm:")
    
    call tensor_ainit(yv, [bld,nv], 2, local=local, atype="TDAR", tdims=[bs,vs])
    call copy_stripe_from_full_matrix(trafo4%elm1,w1,DeltaBatched,bld,nb,nv)
    call tensor_convert(w1,yv)

    !DEBUG
    print *, "Debug print trafo4: "
    !do a=1,trafo4%nelms
    ! if (ABS(trafo4%elm1(a))>0.00000001)then
    !   write (*,'(i5,F12.8)') a, trafo4%elm1(a)
    ! endif
    !end do
    write(*, *) ''
    do i=1,trafo4%dims(1)
      do j=1,trafo4%dims(2)
        write(*,'(f16.10)',advance='no') trafo4%elm2(i,j)
      end do
      write(*, *) ''
    end do
    write(*, *) ''
    do i=1,yv%dims(1)
      do j=1,yv%dims(2)
        write(*,'(f16.10)',advance='no') yv%elm2(i,j)
      end do
      write(*, *) ''
    end do
    !DEBUG
    !print *, "Debug print yv: "
    !do a=1,yv%nelms
    ! if (ABS(trafo4%elm1(a))>0.00000001)then
    !   write (*,'(i5,F12.8)') a, yv%elm1(a)
    ! endif
    !end do

             call tensor_ainit( int1, [bla,blb,blg,nv], 4, local=local, atype="TDAR", tdims=[bs,bs,bs,vs]) 
             call tensor_contract(int1,'int1(ABGb)=Cint(ABGD)trafo4(Db)',Cint,yv,force_sync=.true.)
             call tensor_free(Cint)
    print *,"We are here 9"
    
    call tensor_ainit(xv, [blg,nv], 2, local=local, atype="TDAR", tdims=[bs,vs])
    call copy_stripe_from_full_matrix(trafo2%elm1,w1,GammaBatched,blg,nb,nv)
    call tensor_convert(w1,xv)

             call tensor_ainit( int2, [bla,blb,nv,nv], 4, local=local, atype="TDAR", tdims=[bs,bs,vs,vs] ) 
             call tensor_contract(int2,'int2(mndb)=int1(mnrb)trafo2(rd)',int1,xv)
             call tensor_free(int1)
    
    print *,"We are here 10"
    call tensor_ainit(yo, [blb,no], 2, local=local, atype="TDAR", tdims=[bs,os])
    call copy_stripe_from_full_matrix(trafo3%elm1,w1,BetaBatched,blb,nb,no)
    call tensor_convert(w1,yo)

    call tensor_free(xv)
    call tensor_ainit(xv, [bla,nv], 2, local=local, atype="TDAR", tdims=[bs,vs])
    call copy_stripe_from_full_matrix(trafo2%elm1,w1,AlphaBatched,bla,nb,nv)
    call tensor_convert(w1,xv)

             call tensor_ainit( int1, [bla,no,nv,nv], 4, local=local, atype="TDAR", tdims=[bs,os,vs,vs] ) 
             call tensor_contract(int1,'int1(mkea)=int2(mnea)trafo3(nk)',int2,yo)
             call tensor_contract(X4,'X4(dkea)+=int1(Mkea)trafo2(Md)',int1,xv)
             call tensor_free(int1)

    call tensor_free(yv)
    call tensor_ainit(yv, [blb,nv], 2, local=local, atype="TDAR", tdims=[bs,vs])
    call copy_stripe_from_full_matrix(trafo4%elm1,w1,BetaBatched,blb,nb,nv)
    call tensor_convert(w1,yv)
    
             call tensor_ainit( int1, [bla,nv,nv,nv], 4, local=local, atype="TDAR", tdims=[bs,vs,vs,vs] ) 
             call tensor_contract(int1,'int1(madb)=int2(mndb)trafo4(na)',int2,yv)
             call tensor_free(int2)

             call tensor_contract(gvvvv,'gvvvv(cadb)+=int1(madb)trafo2(mc)',int1,xv)
    
    call tensor_ainit(xo, [bla,no], 2, local=local, atype="TDAR", tdims=[bs,os])
    call copy_stripe_from_full_matrix(trafo1%elm1,w1,AlphaBatched,bla,nb,no)
    call tensor_convert(w1,xo)

             call tensor_contract(govvv,'govvv(jfea)+=int1(mfea)trafo1(mj)',int1,xo)

             call tensor_free(int1)
             call tensor_free(xo)
             call tensor_free(yo)
             call tensor_free(xv)
             call tensor_free(yv)
    print *,"We are here 11"

    write(*, *) 'Gvvvv'
    write(*, *) ''
    do i=1,gvvvv%dims(1)
      do j=1,gvvvv%dims(2)
    do k=1,gvvvv%dims(3)
      do l=1,gvvvv%dims(4)
        write(*,'(f16.10)',advance='no') gvvvv%elm4(i,j,k,l)
      end do
      write(*, *) ''
    end do
      write(*, *) ''
    end do
      write(*, *) ''
    end do
    write(*, *) ''

          enddo
       enddo

       enddo
    enddo

    write(*, *) 'Gvvvv full'
    write(*, *) ''
    do i=1,gvvvv%dims(1)
      do j=1,gvvvv%dims(2)
    do k=1,gvvvv%dims(3)
      do l=1,gvvvv%dims(4)
        write(*,'(f16.10)',advance='no') gvvvv%elm4(i,j,k,l)
      end do
      write(*, *) ''
    end do
      write(*, *) ''
    end do
      write(*, *) ''
    end do
    write(*, *) ''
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

    if(.not.local)then
       gvvvv%access_type = AT_MASTER_ACCESS
       govvv%access_type = AT_MASTER_ACCESS
       trafo1%access_type = AT_MASTER_ACCESS
       trafo2%access_type = AT_MASTER_ACCESS
       trafo3%access_type = AT_MASTER_ACCESS
       trafo4%access_type = AT_MASTER_ACCESS
    endif

  end subroutine get_4_batched_mo_int_par

end module ccsd_left_trans
