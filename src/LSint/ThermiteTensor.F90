!> Module for internal integral and matrix storage and operations  (contractions or transformations)
!>
!> \author Simen Reine
!> \date   end 2016 - early 2018
!>
!> This module is meant for generic integral contractions. Each Thermite tensor contain
!> atomic, batchwise and orbital information. Tensor contractions are handeled automatically
!> by summing over joint indeces. The integrals have default indeces 1-4, tt_geo, tt_oper in the way:
!>
!>       (ab|cd)^x = (12|34)^{tt_geo,tt_oper}
!> 
!> with indeces 1-4 the four AO indeces, tt_geo the derivative index and tt_oper the operator-
!> component index. For and exchange type contraction we countract with a density matrix 
!> D_24^6 to get K_13^{tt_geo,tt_oper,6}
!> 
!>    K_13^{tt_geo,tt_oper,6} = sum_24 (12|34)^{tt_geo,tt_oper} D_24^6
!>  
!> with 6 is the index for potential multiple density matrices. The multiple contractions are handled by rules
!> (see tt_add_rule_double for an example of a double contraction).
!> 
!> In order to limit the recalculation of integrals we can set up several rules. For instance we can combine Coulomb 
!> and exchange matrix construction by adding two rules, one for Coulomb D_34^6 and one for exchange D_24^6
!> 
!> Some care must be taken. The full structures can be made without any reference to any actual elements. This has 
!> several advantages, like for instance when distributed (SCALAPACK) type matrices are used, then we predict certain
!> patterns before ever referencing any elements. We can also set up the structure for the full integral tensor, but 
!> never use the memory for it. The DISADVANTAGE however, is that some care must be taken by the programmer to 
!> assign exsisting, or allocate and zeroing, elements (through tt_assign_elms, tt_allocate_elms, tt_zero)
!>
!> ToDo  the code is not yet tested for more than two contractions, nor basis set transformation type contraction
MODULE ThermiteTensor
use precision
use typeDefType, only: lssetting
use ls_inputAO_mod
use ao_typetype, only: aoitem
use memory_handling, only: mem_alloc, mem_dealloc
use lsparameters
use thermiteTensor_type
use thermiteTensor_contract

public :: tt_contract_integrals
public :: tt_init,tt_free,tt_print,tt_assign,tt_allocate_elms,tt_copy,tt_copy_elms,tt_zero,&
     &    tt_contract,tt_axpby,tt_test,tt_init_contraction,tt_init_rule,tt_add_rule,&
     &    tt_add_cont_double,tt_add_cont_single,tt_add_cont_empty,tt_free_contraction, &
     &    tt_print_contraction

PRIVATE

INTERFACE tt_init
   MODULE PROCEDURE tt_init4,tt_initn,tt_init0,tt_init_batch_subblock
END INTERFACE tt_init

INTERFACE tt_copy_elms
   MODULE PROCEDURE tt_copy_elms_full
END INTERFACE tt_copy_elms

INTERFACE tt_axpby
   MODULE PROCEDURE tt_axpby_tt_full,tt_axpby_elms_subblock,tt_axpby_tt_subblock,tt_axpby_tt_subblock1_full,&
     &              tt_axpby_tt_subblock2_full
END INTERFACE tt_axpby

INTERFACE tt_assign
   MODULE PROCEDURE tt_assign_elms1,tt_assign_elms3,tt_assign_elms5
END INTERFACE tt_assign

INTERFACE tt_contract
   MODULE PROCEDURE tt_contract_subblock
END INTERFACE tt_contract

INTERFACE tt_add_rule
   MODULE PROCEDURE tt_add_rule_empty,tt_add_rule_single,tt_add_rule_double
END INTERFACE tt_add_rule
CONTAINS 

!> \brief Initialize Thermite tensor contraction rule
!> \param tt_cont The contraction rule object 
!> \param nrules  Specifies the number of contraction rules
!> \param add     Specifies if the various rules should add to the same output (only possible for rules with same output size)
!> \param AO1     String specifier for AO 1 (see lsutil/ls_parameters.F90)
!> \param AO2     String specifier for AO 2 (see lsutil/ls_parameters.F90)
!> \param AO3     String specifier for AO 3 (see lsutil/ls_parameters.F90)
!> \param AO4     String specifier for AO 4 (see lsutil/ls_parameters.F90)
!> \param nDeriv  The number of derivative components
!> \param nOper   The number of operator components
!> \param intType String specifier for the integral type (see lsutil/ls_parameters.F90)
!> \param setting The lssetting structure containing molecule and basis set information
!> \param iunit   Print unit
!> \param iprint  Print level
!> 
!> Mulliken like notation (12|34)^{nDeriv,nOper}, with 1-4 the four AOs with 1-2 functions of electron 1 
!> and 3-4 electron 2 with nDeriv the derivative and nOper the operator components
!> 
SUBROUTINE tt_init_contraction(tt_cont,nrules,add,AO1,AO2,AO3,AO4,nDeriv,nOper,intType,Setting,iunit,iprint)
implicit none
TYPE(TT_CONTRACTION),intent(INOUT) :: tt_cont
INTEGER,intent(IN)                 :: nrules,iunit,iprint,AO1,AO2,AO3,AO4,nDeriv,nOper,intType
Logical,intent(IN)                 :: add
TYPE(LSSETTING),intent(INOUT)      :: Setting
!
Integer :: nOut

! initialize full integral tensor - but only allocate and use its elements for explicit integrals
allocate(tt_cont%ABCD)

call tt_init4(tt_cont%ABCD,AO1,AO2,AO3,AO4,(/nDeriv,nOper/),2,intType,Setting,iunit,iunit)

tt_cont%nrules = nrules
tt_cont%add    = add
nOut = nrules
IF (add) nOut = 1
allocate(tt_cont%output(nOut))
allocate(tt_cont%order(nOut))
allocate(tt_cont%tt_rule(nRules))

END SUBROUTINE tt_init_contraction

!> Frees Thermite tensor contraction
!> \param tt_cont The contraction object 
SUBROUTINE tt_free_contraction(tt_cont)
implicit none
TYPE(TT_CONTRACTION),intent(INOUT) :: tt_cont
!
Integer :: i,nOut

call tt_free(tt_cont%ABCD)
deallocate(tt_cont%ABCD)

DO i=1,tt_cont%nrules
  call tt_free_rule(tt_cont%tt_rule(i))
ENDDO
nOut = tt_cont%nrules
IF (tt_cont%add) nOut = 1
DO i=1,nOut
  IF (tt_cont%tt_rule(i)%nTensors.GT.0) THEN
    call tt_free(tt_cont%output(i)%p)
    deallocate(tt_cont%output(i)%p)
  ENDIF
  call mem_dealloc(tt_cont%order(i)%p)
ENDDO
deallocate(tt_cont%order)
deallocate(tt_cont%output)
deallocate(tt_cont%tt_rule)
END SUBROUTINE tt_free_contraction

!> Frees Thermite tensor contraction rule
!> \param tt_rule A contraction rule object
SUBROUTINE tt_free_rule(tt_rule)
implicit none
TYPE(TT_CONT_RULE),intent(INOUT) :: tt_rule
!
Integer :: i

DO i=1,tt_rule%nTensors
  IF (tt_rule%set) THEN
    call tt_free_cont(tt_rule%tt_cont(i))
  ELSE
    write(*,*) 'WARNING: programming error. Rule freed before it is set, number ',i
  ENDIF
ENDDO
IF (tt_rule%nTensors.GT.0) deallocate(tt_rule%tt_cont)
END SUBROUTINE tt_free_rule

!> Frees Thermite single tensor contraction
!> \param tt_cont A single contraction object
SUBROUTINE tt_free_cont(tt_con)
implicit none
TYPE(TT_CONT),intent(INOUT) :: tt_con
!
Integer :: i

!call tt_free(tt_con%TT) Not needed due to target/pointer
IF (tt_con%nIndeces.GE.1) call mem_dealloc(tt_con%indeces)

END SUBROUTINE tt_free_cont

!> Adds an empty contraction, i.e explicit integrals
!> \param tt Thermite tensor
!> \param iRule The rule number
!> \param order Integral order
!> \param elements Output elements
!> Default order is Mulliken: (/ 1,2,3,4,nDeriv,nOper /), with 1-4 the corresponding AO indeces, nDeriv
!> the derivative and nOper the operator component indeces. Index 5 and 6 must be fixed, but AO 1-4 can be in any order, for example 
!> Dirac order: (/ 1,3,2,4,nDeriv,nOper /)
SUBROUTINE tt_add_cont_empty(tt_cont,iRule,order,elements)
implicit none
Type(TT_contraction),intent(INOUT) :: tt_cont
Integer, intent(IN)                :: iRule
Integer, intent(IN), optional      :: order(6)
Real(realk),pointer,optional       :: elements(:)
!
logical :: doadd
Integer :: ord(6),i,AO(4)
!
IF (iRule.GT.tt_cont%nRules) call lsquit('Programming error tt_add_cont_empty: called with iRule>nRule',-1)
DO i=1,6
  ord(i) = i
ENDDO
if (present(order)) THEN
  ord(:) = order(:)
  IF (ord(5).NE.tt_geo) call lsquit('Error in tt_add_cont_empty: order(5) must be 5',-1)
  IF (ord(6).NE.tt_oper) call lsquit('Error in tt_add_cont_empty: order(6) must be -1',-1)
  DO i=1,4
    IF (ord(i).LE.0.OR.ord(i).GE.5) call lsquit('Error in tt_add_cont_empty: order(1-4) must be between 1 and 4',-1)
  ENDDO
endif
!
doadd = tt_cont%add.AND.(iRule.GT.1)
!
call tt_add_rule_empty(tt_cont%tt_rule(iRule))

IF (.NOT.doadd) THEN
  call mem_alloc(tt_cont%order(iRule)%p,6)
  tt_cont%order(iRule)%p(:) = ord(:)
ENDIF

IF ((.NOT.doadd).OR.(iRule.EQ.1)) THEN
  IF (present(elements)) THEN
    call tt_assign(tt_cont%ABCD,elements)
  ELSE
    call tt_allocate_elms(tt_cont%ABCD)
    call tt_zero(tt_cont%ABCD)
  ENDIF
ENDIF

tt_cont%output(iRule)%p => tt_cont%ABCD

END SUBROUTINE tt_add_cont_empty

!> Adds an single contraction rule
!> \param tt_cont Thermite contraction object
!> \param iRule The rule number
!> \param AO1 Specify the type of AO number 1
!> \param AO2 Specify the type of AO number 2
!> \param AO3 Specify the type of AO number 3
!> \param AO4 Specify the type of AO number 4
!> \param intType Contracted or primitive
!> \param Setting Integral setting with molecule and basis set info
!> \param lupri Default print unit
!> \param luerr Error print unit
!> \param tt The tensor to contract with order
!> \param indeces The tensor contraction pattern
!> \param fac Multiplicative factor for contraction rule
!> \param txt Indentifying text string for printing
!> \param order The output order
SUBROUTINE tt_add_cont_single(tt_cont,iRule,AO1,AO2,AO3,AO4,intType,Setting,lupri,luerr,&
     &                        tt,indeces,fac,txt,order)
implicit none
Type(TT_contraction),intent(INOUT) :: tt_cont
Type(LSSETTING),intent(INOUT)      :: Setting
Integer, intent(IN)                :: iRule,AO1,AO2,AO3,AO4,intType,lupri,luerr
TYPE(TT_TYPE),intent(IN)           :: tt
Integer, intent(IN)                :: indeces(tt%ndim)
real(realk),intent(IN)             :: fac
Character*(*),intent(IN)           :: txt
Integer,pointer,optional           :: order(:)
!
logical :: doadd,ok,found
Integer :: nOut,nI(6),ntt(tt%ndim)
integer,pointer :: iO(:),nO(:)
!
!
IF (iRule.GT.tt_cont%nRules) call lsquit('Programming error tt_add_cont_single: called with iRule>nRule',-1)
!
doadd = tt_cont%add.AND.(iRule.GT.1)
!
call tt_get_size(tt,ntt)
call tt_get_size(tt_cont%ABCD,nI)
nOut = tt_output_order(iO,nO,(/1,2,3,4,tt_geo,tt_oper/),indeces,nI,ntt,6,tt%ndim)
!If order present check consistency and replace iO with order
IF (present(order)) THEN
  call tt_output_order_consistency(iO,order,nOut,'tt_add_cont_single order',.FALSE.) 
  call tt_output_swap(iO,order,nO,nOut) !Swap dimensions to concur with provided output order
ENDIF

IF (.NOT.doadd) THEN
  call tt_init_out(tt_cont%output(iRule)%p,iO,nO,nOut,AO1,AO2,AO3,AO4,intType,Setting,lupri,luerr)
  call mem_alloc(tt_cont%order(iRule)%p,nOut)
  tt_cont%order(iRule)%p(:) = iO(:)
  call tt_add_rule_single(tt_cont%tt_rule(iRule),tt,indeces,fac,txt)
ELSE
  call tt_output_order_consistency(tt_cont%order(1)%p,iO,nOut,'tt_add_cont_single add',.TRUE.) 
  call tt_add_rule_single(tt_cont%tt_rule(iRule),tt,indeces,fac,txt)
ENDIF

call mem_dealloc(nO)
call mem_dealloc(iO)

END SUBROUTINE tt_add_cont_single

!> Adds a double contraction rule
!> \param tt_cont Thermite contraction object
!> \param iRule The rule number
!> \param AO1 Specify the type of AO number 1
!> \param AO2 Specify the type of AO number 2
!> \param AO3 Specify the type of AO number 3
!> \param AO4 Specify the type of AO number 4
!> \param intType Contracted or primitive
!> \param Setting Integral setting with molecule and basis set info
!> \param lupri Default print unit
!> \param luerr Error print unit
!> \param t1 The first tensor to contract with order
!> \param t2 The second tensor to contract with order
!> \param i1 Tensor 1 contraction pattern
!> \param i2 Tensor 2 contraction pattern
!> \param fac Multiplicative factor for contraction rule
!> \param txt Indentifying text string for printing
!> \param order The output order
SUBROUTINE tt_add_cont_double(tt_cont,iRule,AO1,AO2,AO3,AO4,intType,Setting,lupri,luerr, &
     &                        t1,t2,i1,i2,fac,txt,order)
implicit none
Type(TT_contraction),intent(INOUT) :: tt_cont
Type(LSSETTING),intent(INOUT)      :: Setting
Integer, intent(IN)                :: iRule,AO1,AO2,AO3,AO4,intType,lupri,luerr
TYPE(TT_TYPE),intent(IN)           :: t1,t2
Integer, intent(IN)                :: i1(t1%ndim),i2(t2%ndim)
real(realk),intent(IN)             :: fac
Character*(*),intent(IN)           :: txt
Integer,pointer,optional           :: order(:)
!
logical :: doadd,ok,found
Integer :: nOut1,nOut2,nI(6),n1(t1%ndim),n2(t2%ndim)
integer,pointer :: iO1(:),iO2(:),nO1(:),nO2(:)
!
IF (iRule.GT.tt_cont%nRules) call lsquit('Programming error tt_add_cont_single: called with iRule>nRule',-1)
!
doadd = tt_cont%add.AND.(iRule.GT.1)
!
call tt_get_size(tt_cont%ABCD,nI)
call tt_get_size(t1,n1)
call tt_get_size(t2,n2)
nOut1 = tt_output_order(iO1,nO1,(/1,2,3,4,tt_geo,tt_oper/),i1,nI,n1,6,t1%ndim)
nOut2 = tt_output_order(iO2,nO2,iO1,i2,nO1,n2,nOut1,t2%ndim)
call mem_dealloc(iO1)
call mem_dealloc(nO1)
!If order present check consistency and replace iO with order
IF (present(order)) THEN
  call tt_output_order_consistency(iO2,order,nOut2,'tt_add_cont_double order',.FALSE.) 
  call tt_output_swap(iO2,order,nO2,nOut2) !Swap dimensions to concur with provided output order
ENDIF

IF (.NOT.doadd) THEN
  call tt_init_out(tt_cont%output(iRule)%p,iO2,nO2,nOut2,AO1,AO2,AO3,AO4,intType,Setting,lupri,luerr)
  call mem_alloc(tt_cont%order(iRule)%p,nOut2)
  tt_cont%order(iRule)%p(:) = iO2(:)
ELSE
  call tt_output_order_consistency(tt_cont%order(1)%p,iO2,nOut2,'tt_add_cont_double add',.TRUE.) 
ENDIF
call tt_add_rule_double(tt_cont%tt_rule(iRule),t1,t2,i1,i2,fac,txt)

call mem_dealloc(iO2)
call mem_dealloc(nO2)

END SUBROUTINE tt_add_cont_double

!> Returns the size of each dimension
!> \param tt The Thermite tensor
!> \param n  The size of each dimension
SUBROUTINE tt_get_size(tt,n)
implicit none
TYPE(TT_TYPE),intent(IN) :: tt
Integer,intent(OUT)      :: n(tt%ndim)
!
Integer :: i
DO i=1,tt%ndim
  n(i) = tt%AO_info(i)%p%norb
ENDDO
END SUBROUTINE tt_get_size

!> Swaps dimensions to concur with provided output order
!> \param iO original order on input, and the new order on output
!> \param order new ordering
!> \param nO dimension sizes, original on input, new on output
!> \param nOut number of dimensions
SUBROUTINE tt_output_swap(iO,order,nO,nOut)
implicit none
Integer,intent(INOUT) :: iO(nOut),nO(nOut)
Integer,intent(IN)    :: order(nOut),nOut
!
Integer :: i,j,nswap
!Swap dimensions to concur with provided output order
DO i=1,nOut
  DO j=i,nOut
    IF (iO(i).EQ.order(j)) THEN
      nswap = nO(i)
      nO(i) = nO(j)
      nO(j) = nswap
      EXIT
    ENDIF
  ENDDO
ENDDO
iO(:) = order(:)
END SUBROUTINE tt_output_swap

!> Initialize the 5-dim output tensor object
!> \param o Thermite tensor
!> \param iO The output indeces
!> \param nO The output size
!> \param nOut The output dimension
!> \param AO1 Specify the type of AO number 1
!> \param AO2 Specify the type of AO number 2
!> \param AO3 Specify the type of AO number 3
!> \param AO4 Specify the type of AO number 4
!> \param dim5 non-AO dimensions, ie. operator component, derivtive and contraction indeces
!> \param intType Contracted or primitive
!> \param Setting Integral setting with molecule and basis set info
!> \param lupri Default print unit
!> \param luerr Error print unit
SUBROUTINE tt_init_out(o,iO,nO,nOut,AO1,AO2,AO3,AO4,intType,Setting,lupri,luerr)
implicit none
Type(TT_type),pointer         :: o
Type(LSSETTING),intent(INOUT) :: Setting
Integer, intent(IN)           :: iO(nOut),nO(nOut),nOut,AO1,AO2,AO3,AO4,intType,lupri,luerr
!
integer :: nAO,ndim5,idim5,i,AOs(4)
integer,pointer :: AO(:),dim5(:),indAO(:)

AOs(1) = AO1
AOs(2) = AO2
AOs(3) = AO3
AOs(4) = AO4

nAO = 0
DO i=1,nOut
  IF (iO(i).GE.1 .AND. iO(i).LE.4) nAO = nAO+1
ENDDO
ndim5 = nOut-nAO
call mem_alloc(AO,nAO)
call mem_alloc(indAO,nAO)
call mem_alloc(dim5,ndim5)
nAO     = 0
idim5   = 0
DO i=1,nOut
  IF (iO(i).GE.1 .AND. iO(i).LE.4) THEN
    nAO = nAO+1
    AO(nAO) = AOs(iO(i))
    indAO(nAO) = iO(i)
  ELSE
    idim5       = idim5 + 1
    dim5(idim5) = nO(i)
  ENDIF
ENDDO

allocate(o)
call tt_initn(o,AO,indAO,nAO,dim5,ndim5,intType,Setting,lupri,luerr)
call tt_allocate_elms(o)
call tt_zero(o)
call mem_dealloc(AO)
call mem_dealloc(indAO)
call mem_dealloc(dim5)
    
END SUBROUTINE tt_init_out

!> Checks that two indeces has the same size, has the same entries, and may check that the order match
!> \param o          first indeces
!> \param order      second indeces
!> \param nOut       size of first indeces
!> \param txt        indentifying string for printing
!> \param indentical specfies if the order should match
SUBROUTINE tt_output_order_consistency(o,order,nOut,txt,identical)
implicit none
integer,intent(IN)       :: o(nOut)
integer,intent(IN)       :: nOut
integer,pointer          :: order(:)
Character*(*),intent(IN) :: txt
logical,intent(IN)       :: identical
!
Character(80) :: quitmsg
Logical       :: ok,found
Integer       :: i,j

IF (size(order).NE.nOut) THEN
  write(quitmsg,'(A18,A34,A28)') 'Programming error ',txt,': mismatching dim order,nOut'
  call lsquit(quitmsg,-1)
ENDIF
!Consistency check
ok = .TRUE.
DO i=1,nOut
  found = .FALSE.
  IF (identical) then
    IF (o(i).EQ.order(i)) found = .TRUE.
  ELSE
    DO j=1,nOut
      IF (o(i).EQ.order(j)) THEN
        found = .TRUE.
        EXIT
      ENDIF
    ENDDO
  ENDIF
  IF (.NOT.found) ok=.FALSE.
ENDDO
IF (.not.ok) THEN
  write(quitmsg,'(A18,A27,A35)') 'Programming error ',txt,'o and order has mismatching indeces'
  call lsquit(quitmsg,-1)
ENDIF
END SUBROUTINE tt_output_order_consistency

!> Returns the output dimension and order for a tensor contraction
!> \param o Output indeces
!> \param no dimension of the output tensor
!> \param i1 indeces of tensor 1
!> \param i2 indeces of tensor 2
!> \param n1 sizes of tensor 1
!> \param n2 sizes of tensor 2
!> \param dim1 dimension of tensor 1
!> \param dim2 dimension of tensor 2
!>
!> Picks up the dimentionality of a tt contraction. As an example consider the exchange contraction
!>     K(1,3)^5 = sum_24 (12|34)^5 D(2,4)
!> by providing i1 = (1,2,3,4,5) and i2 = (2,4), This function will return the dimension of the output 
!> tensor tt_output_order = 3, the indeces of the output tensor o = (1,3,5) and the corresponding 
!> dimensions for indeces 1, 3 and 5 in no
!>
INTEGER FUNCTION tt_output_order(o,no,i1,i2,n1,n2,dim1,dim2)
implicit none
integer,pointer :: o(:),no(:)
integer,intent(IN)  :: dim1,dim2,i1(dim1),i2(dim2),n1(dim1),n2(dim2)
!
logical :: free1(dim1),free2(dim2)
integer :: nShared,nOut,iOut,i,j

free1(:) = .TRUE.
free2(:) = .TRUE.
nShared = 0
DO i=1,dim1
  DO j=1,dim2
    IF (i1(i).EQ.i2(j)) THEN
      free1(i) = .FALSE.
      free2(j) = .FALSE.
      nShared = nShared + 1
      EXIT
    ENDIF
  ENDDO
ENDDO
nOut = dim1+dim2-2*nShared
call mem_alloc(o,nOut)
call mem_alloc(no,nOut)
iOut=0
DO i=1,dim1
  IF (free1(i)) THEN
    iOut=iOut+1
    o(iOut)  = i1(i)
    no(iOut) = n1(i)
  ENDIF
ENDDO
DO i=1,dim2
  IF (free2(i)) THEN
    iOut=iOut+1
    o(iOut)  = i2(i)
    no(iOut) = n2(i)
  ENDIF
ENDDO
tt_output_order = nOut
END FUNCTION tt_output_order

!> Empty contraction, i.e. explicit integrals
!> \param tt_rule The thermite tensor rule
!> \param order Integral order. 
!> Default order is Mulliken: (/ 1,2,3,4,5 /), with 1-4 the corresponding AO indeces and 5 a 
!> joint derivative index. Index 5 must be fixed, but AO 1-4 can be in any order, for example 
!> Dirac order: (/ 1,3,2,4,5 /)
SUBROUTINE tt_add_rule_empty(tt_rule)
implicit none
TYPE(TT_CONT_RULE) :: tt_rule
call tt_init_rule(tt_rule,0,1E0_realk,'explicit integrals')
tt_rule%set      = .TRUE.
END SUBROUTINE tt_add_rule_empty

!> Add tt integral contraction rule with a single tt
!> \param tt_rule The thermite tensor rule
!> \param tt      The thermite tensor to contract the integrals with
!> \param indeces The indeces specifying contractions (1-4 means contraction with AO, 6+ means free index)
!> \param fac     Multiplicative factor for this contraction
!> \param txt     Text specifier to identify contraction rule
!> Remember, the default integral order of (ab|cd)^x is (/1,2,3,4,tt_geo,tt_oper/) with 1-4 AO (a,b,c,d) and 
!> x = {tt_geo,tt_oper} - with tt_geo the derivative and tt_oper the tt_oper the operator component indeces. 
!> For example a Coulomb matrix type contraction with ndmat density matrices is handled by
!> by indeces = (/ 3,4,6 /) with 6 the ndmat dimension and 3,4 AO dimension (nBast,nBast)
!> For multiple contractions combine tt_init_rule with tt_add_cont
SUBROUTINE tt_add_rule_single(tt_rule,tt,indeces,fac,txt)
implicit none
TYPE(TT_CONT_RULE),intent(INOUT) :: tt_rule
TYPE(TT_TYPE),intent(IN),target  :: tt
integer,intent(IN)               :: indeces(tt%ndim)
Real(realk),intent(IN)           :: fac
Character*(*),optional           :: txt
call tt_init_rule(tt_rule,1,fac,txt)
call tt_add_cont(tt_rule%tt_cont(1),tt,indeces,tt%ndim)
tt_rule%set = .TRUE.
END SUBROUTINE tt_add_rule_single

!> Add tt integral contraction rule with two thermite tensors
!> \param tt_rule The thermite tensor rule
!> \param t1      The first thermite tensor to contract the integrals with
!> \param t2      The second thermite tensor to contract the integrals with
!> \param i1      The contraction indeces of t1
!> \param i2      The contraction indeces of t2
!> \param fac     Multiplicative factor for this contraction
!> \param txt     Text specifier to identify contraction rule
!> Remember, the default integral order of (ab|cd)^x is (/1,2,3,4,tt_geo,tt_oper/) with 1-4 AO (a,b,c,d) and 
!> x = {tt_geo,tt_oper} - with tt_geo the derivative and tt_oper the tt_oper the operator component indeces. 
!> For example a Coulomb matrix type contraction with ndmat density matrices is handled by
!> by indeces = (/ 3,4,6 /) with 6 the ndmat dimension and 3,4 AO dimension (nBast,nBast)
!> For multiple contractions combine tt_init_rule with tt_add_cont
SUBROUTINE tt_add_rule_double(tt_rule,t1,t2,i1,i2,fac,txt)
implicit none
TYPE(TT_CONT_RULE),intent(INOUT) :: tt_rule
TYPE(TT_TYPE),intent(IN),target  :: t1,t2
integer,intent(IN)               :: i1(t1%ndim),i2(t2%ndim)
Real(realk),intent(IN)           :: fac
Character*(*),optional           :: txt
call tt_init_rule(tt_rule,2,fac,txt)
call tt_add_cont(tt_rule%tt_cont(1),t1,i1,t1%ndim)
call tt_add_cont(tt_rule%tt_cont(2),t2,i2,t2%ndim)
tt_rule%set = .TRUE.
END SUBROUTINE tt_add_rule_double

!> Inits tt integral contraction rule
!> \param tt_rule  The thermite tensor rule
!> \param nTensors The number of tensors to contract with
!> \param fac      Multiplicative factor for this contraction
!> \param txt      Text specifier to identify contraction rule
!> Remember, the default integral order of (ab|cd)^x is (/1,2,3,4,5/) with 1-4 AO (a,b,c,d) and 
!> 5 the joint derivative index x. Coulomg matrix type contraction with ndmat density matrices
!> handled by indeces = (/ 3,4,6 /) with 6 the ndmat dimension and 3,4 AO dimension (nBast,nBast)
SUBROUTINE tt_init_rule(tt_rule,nTensors,fac,txt)
implicit none
TYPE(TT_CONT_RULE),intent(INOUT) :: tt_rule
integer,intent(IN)               :: nTensors
Real(realk),intent(IN)           :: fac
Character*(*),optional           :: txt
tt_rule%set      = .FALSE.
tt_rule%fac      = fac
tt_rule%nTensors = nTensors
IF (present(txt)) THEN
   tt_rule%txt = txt
ELSE
   write(tt_rule%txt,'(A25,I3,A8)') 'Integrals contracted with',nTensors,' tensors'
ENDIF
allocate(tt_rule%tt_cont(nTensors))
END SUBROUTINE tt_init_rule

!> Add tt contraction 
!> \param tt_con   The object for tensor contraction
!> \param tt       The thermite tensor to contract with
!> \param indeces  The indeces specifying contractions (1-4 means contraction with AO, 6+ means free index)
!> \param nindeces the number of indeces (should equal the dimension of the tensor)
SUBROUTINE tt_add_cont(tt_con,tt,indeces,nindeces)
implicit none
TYPE(TT_CONT),intent(INOUT)      :: tt_con
TYPE(TT_TYPE),intent(IN),target  :: tt
integer,intent(IN)               :: nindeces,indeces(nindeces)
call mem_alloc(tt_con%indeces,nindeces)
tt_con%tt         => tt
tt_con%nIndeces   = nindeces
tt_con%indeces(:) = indeces(:)
END SUBROUTINE tt_add_cont

!> Initialilze an imtermediate contraction output, it's index and dimension
!> \param o The output tensor
!> \param io The output index
!> \param so The output start index
!> \param no The number of output blocks (according to tt_sb)
!> \param tt_sb The partioning type (according to parameter tt_sb_XXX)
!> \param nOut The output dimension
!> \param t1 Tensor 1
!> \param t2 Tensor 2
!> \param i1 Tensor 1 index
!> \param i2 Tensor 2 index
!> \param n1 Size of each dimension of tensor 1 
!> \param n2 Size of each dimension of tensor 2
!>
!> Example: i1 = (/ 1 5 7 /)
!>          i2 = (/ 8 5 3 /)
!> 
!>          Here there is a contraction over index 5, giving
!>
!>          io = (/ 1 7 8 3 /)
!>          nOut = 4
!>
SUBROUTINE tt_init_intermediate_output(o,io,tt_sb,nOut,t1,t2,i1,i2,s1,s2,n1,n2)
implicit none
TYPE(TT_TYPE),intent(INOUT),pointer  :: o
Integer,pointer                      :: io(:)
Integer,intent(OUT)                  :: nOut
TYPE(TT_TYPE),intent(IN)             :: t1,t2
Integer,intent(IN)                   :: tt_sb
Integer,intent(IN)                   :: i1(t1%ndim),i2(t2%ndim)
Integer,intent(IN),optional          :: s1(t1%ndim),s2(t2%ndim)
Integer,intent(IN),optional          :: n1(t1%ndim),n2(t2%ndim)
!
Integer :: i,j,nShared,nelms
Logical :: free1(t1%ndim),free2(t2%ndim),AO,full
Integer,pointer :: dim5(:),so(:),no(:)
!
allocate(o)
free1(:) = .TRUE.
free2(:) = .TRUE.
nShared = 0
DO i=1,t1%ndim
  DO j=1,t2%ndim
    IF (i1(i).EQ.i2(j)) THEN
      free1(i) = .FALSE.
      free2(j) = .FALSE.
      nShared = nShared + 1
      EXIT
    ENDIF
  ENDDO
ENDDO
nOut = t1%ndim+t2%ndim-2*nShared
o%ndim = nOut
allocate(o%AO_info(nOut))
DO i=1,nOut
  allocate(o%AO_info(i)%p)
ENDDO
call mem_alloc(io,nOut)
call mem_alloc(so,nOut)
call mem_alloc(no,nOut)
call mem_alloc(dim5,nOut)
j=0
nelms=1
DO i=1,t1%ndim
  IF (free1(i)) THEN
    j=j+1
    io(j) = i1(i)
    AO = (i1(i).GE.1).AND.(i1(i).LE.4) !Index between 1-4 indicates integral AO
    so(j) = 1
    no(j) = 1
    full = .FALSE.
    IF (present(s1)) THEN
      so(j) = s1(i)
      full = so(j) .EQ.0
      IF (full) so(j) = 1
    ENDIF
    IF ((.NOT.AO).OR.full) THEN
      SELECT CASE(tt_sb)
      CASE (tt_sb_orbital); no(j) = t1%AO_info(i)%p%norb
      CASE (tt_sb_batch);   no(j) = t1%AO_info(i)%p%nbatches
      CASE (tt_sb_atom);    no(j) = t1%AO_info(i)%p%natoms
      END SELECT
    ENDIF
    IF (present(n1)) THEN
      IF (present(s1)) THEN
        IF (s1(i).NE.0) no(j) = n1(i)
      ELSE
        call lsquit('Error tt_init_intermediate_output, n1 but no s1',-1)
      ENDIF
    ENDIF
    nelms = nelms*tt_AO_info_init_subblock(o%AO_info(j)%p,t1%AO_info(i)%p,so(j),no(j),tt_sb)
  ENDIF
ENDDO
DO i=1,t2%ndim
  IF (free2(i)) THEN
    j=j+1
    io(j) = i2(i)
    AO = (i2(i).GE.1).AND.(i2(i).LE.4) !Index between 1-4 indicates integral AO
    so(j) = 1
    no(j) = 1
    full = .FALSE.
    IF (present(s2)) THEN
      so(j) = s2(i)
      full = so(j) .EQ.0
      IF (full) so(j) = 1
    ENDIF
    IF ((.NOT.AO).OR.full) THEN
      SELECT CASE(tt_sb)
      CASE (tt_sb_orbital); no(j) = t2%AO_info(i)%p%norb
      CASE (tt_sb_batch);   no(j) = t2%AO_info(i)%p%nbatches
      CASE (tt_sb_atom);    no(j) = t2%AO_info(i)%p%natoms
      END SELECT
    ENDIF
    IF (present(n2)) THEN
      IF (present(s2)) THEN
        IF (s2(i).NE.0) no(j) = n2(i)
      ELSE
        call lsquit('Error tt_init_intermediate_output, n2 but no s2',-1)
      ENDIF
    ENDIF
    nelms = nelms*tt_AO_info_init_subblock(o%AO_info(j)%p,t2%AO_info(i)%p,so(j),no(j),tt_sb)
  ENDIF
ENDDO
o%nelms = nelms
o%elms_status = elms_status_unassigned
call tt_allocate_elms(o)
call tt_zero(o)
call mem_dealloc(so)
call mem_dealloc(no)
call mem_dealloc(dim5)
END SUBROUTINE tt_init_intermediate_output

!> Frees an imtermediate contraction output, it's index and dimension
!> \param o The output tensor
!> \param io The output index
SUBROUTINE tt_free_intermediate_output(o,io)
implicit none
TYPE(TT_TYPE),pointer,intent(INOUT) :: o
Integer,pointer,intent(INOUT)       :: io(:)
!
call mem_dealloc(io)
call tt_free(o)
deallocate(o)
END SUBROUTINE tt_free_intermediate_output


INTEGER FUNCTION tt_AO_info_init_subblock(info1,info2,s,n,tt_sb)
implicit none
TYPE(TT_AO_info),intent(INOUT) :: info1
TYPE(TT_AO_info),intent(IN)    :: info2
Integer,intent(IN)             :: s,n,tt_sb
!
Integer :: nAtoms,nBatches,norb,patype,AOtype,i,j,nAngmom_max,iBatch,iAtom,iAngmom,iOrb
!
nAngmom_max = 1
SELECT CASE(tt_sb)
CASE(tt_sb_orbital)
  nAtoms   = 1
  nBatches = 1
  nOrb     = n
  AOtype   = AOtype_dim5
  call tt_map_alloc(info1,natoms,nbatches,norb,nAngmom_max,AOtype)
  info1%patype = patype_orbital_partition
  info1%atom_num_orb(1)      = 1
  info1%atom_start_orb(1)    = 1
  info1%batch_num_orb(1,1)   = 1
  info1%batch_start_orb(1,1) = 1
  info1%batch_atom(1)        = 1
  info1%batch_nAngmom(1)     = 1
CASE(tt_sb_batch)
  nBatches = n
  nAtoms   = 1
  iAtom    = info2%batch_atom(s)
  nOrb     = 0
  DO i=s,s+n-1
    DO iAngmom=1,info2%batch_nAngmom(i)
      nOrb = nOrb + info2%batch_num_orb(i,iAngmom)
      IF (info2%batch_atom(i).NE.iAtom) THEN
         nAtoms = nAtoms+1
         iAtom = info2%batch_atom(i)
      ENDIF
      nAngmom_max = max(nAngmom_max,info2%batch_nAngmom(i))
    ENDDO
  ENDDO
  call tt_map_alloc(info1,natoms,nbatches,norb,nAngmom_max,AOtype_AO)
  info1%patype = patype_batch_partition
  iAtom  = 0
  nAtoms = 0
  iOrb = 1 
  info1%atom_num_orb(:) = 0
  DO i=1,n
    info1%batch_atom(i) = info2%batch_atom(s+i-1)     
    IF (info1%batch_atom(i).NE.iAtom) THEN
      iAtom  = iAtom + 1
      nAtoms = nAtoms + 1
      info1%atom_start_orb(iAtom) = iOrb
    ENDIF
    info1%batch_nAngmom(i) = info2%batch_nAngmom(s+i-1)  
    DO iAngmom=1,info1%batch_nAngmom(i)
      nOrb = info2%batch_num_orb(s+i-1,iAngmom)
      info1%batch_num_orb(i,iAngmom)   = nOrb
      info1%batch_start_orb(i,iAngmom) = iOrb
      iOrb = iOrb + nOrb
      info1%atom_num_orb(iAtom) = info1%atom_num_orb(iAtom) + nOrb
    ENDDO
  ENDDO
CASE(tt_sb_atom)
  call lsquit('Error in tt_AO_info_init_subblock: tt_sb_atom not implemented',-1)
CASE DEFAULT
  call lsquit('Error in tt_AO_info_init_subblock: unknown case tt_sb',-1)
END SELECT

tt_AO_info_init_subblock = nOrb
  
END FUNCTION tt_AO_info_init_subblock

!> Initialilze an full contraction output
!> \param o The output tensor
!> \param io The output index
!> \param nOut The output dimension
!> \param t1 Tensor 1
!> \param t2 Tensor 2
!> \param i1 Tensor 1 index
!> \param i2 Tensor 2 index
!>
!> Example: i1 = (/ 1 5 7 /)
!>          i2 = (/ 8 5 3 /)
!> 
!>          Here there is a contraction over index 5, giving
!>
!>          io = (/ 1 7 8 3 /)
!>          nOut = 4
!>
SUBROUTINE tt_init_full_output(o,io,nOut,t1,t2,i1,i2)
implicit none
TYPE(TT_TYPE),intent(INOUT)  :: o
Integer,pointer              :: io(:)
Integer,intent(OUT)          :: nOut
TYPE(TT_TYPE),intent(IN)     :: t1,t2
Integer,intent(IN)           :: i1(t1%ndim),i2(t2%ndim)
!
Integer :: i,j,nShared,nelms
Logical :: free1(t1%ndim),free2(t2%ndim)
Integer,pointer :: dim5(:)
!
free1(:) = .TRUE.
free2(:) = .TRUE.
nShared = 0
DO i=1,t1%ndim
  DO j=1,t2%ndim
    IF (i1(i).EQ.i2(j)) THEN
      free1(i) = .FALSE.
      free2(j) = .FALSE.
      nShared = nShared + 1
      EXIT
    ENDIF
  ENDDO
ENDDO
nOut = t1%ndim+t2%ndim-2*nShared
o%ndim = nOut
allocate(o%AO_info(nOut))
DO i=1,nOut
  allocate(o%AO_info(i)%p)
ENDDO
call mem_alloc(io,nOut)
call mem_alloc(dim5,nOut)
j=0
nelms=1
DO i=1,t1%ndim
  IF (free1(i)) THEN
    j=j+1
    io(j) = i1(i)
    call tt_AO_info_copy(o%AO_info(j)%p,t1%AO_info(i)%p)
    nelms = nelms*o%AO_info(j)%p%norb
  ENDIF
ENDDO
DO i=1,t2%ndim
  IF (free2(i)) THEN
    j=j+1
    io(j) = i2(i)
    call tt_AO_info_copy(o%AO_info(j)%p,t2%AO_info(i)%p)
    nelms = nelms*o%AO_info(j)%p%norb
  ENDIF
ENDDO
o%nelms = nelms
o%elms_status = elms_status_unassigned
END SUBROUTINE tt_init_full_output

SUBROUTINE tt_AO_info_copy(info1,info2)
implicit none
TYPE(TT_AO_info),intent(INOUT) :: info1
TYPE(TT_AO_info),intent(IN)    :: info2
!
info1%AOtype      = info2%AOtype         
info1%patype      = info2%patype         
info1%norb        = info2%norb         
info1%natoms      = info2%natoms         
info1%nbatches    = info2%nbatches         
info1%nAngmom_max = info2%nAngmom_max         
call mem_alloc(info1%atom_num_orb,    info1%natoms)
call mem_alloc(info1%atom_start_orb,  info1%natoms)
call mem_alloc(info1%batch_num_orb,   info1%nbatches,info1%nAngmom_max)
call mem_alloc(info1%batch_start_orb, info1%nbatches,info1%nAngmom_max)
call mem_alloc(info1%batch_atom,      info1%nbatches)
call mem_alloc(info1%batch_nAngmom,   info1%nbatches)
info1%allocated   = .TRUE.
info1%atom_num_orb(:)      = info2%atom_num_orb(:)       
info1%atom_start_orb(:)    = info2%atom_start_orb(:)   
info1%batch_num_orb(:,:)   = info2%batch_num_orb(:,:)   
info1%batch_start_orb(:,:) = info2%batch_start_orb(:,:)
info1%batch_atom(:)        = info2%batch_atom(:)           
info1%batch_nAngmom(:)     = info2%batch_nAngmom(:)       
END SUBROUTINE tt_AO_info_copy

!> Initialize Thermite tensor object with a reduced set of AOs
!> \param tt Thermite tensor
!> \param AO Specify the type of AOs
!> \param indAO Specify the index of each AO
!> \param nAO The number of AOs
!> \param dim5 Joint dimension for integral components/#of contractions/matrices
!> \param ndim5 Number of such joint dimensions
!> \param intType Contracted or primitive
!> \param Setting Integral setting with molecule and basis set info
!> \param lupri Default print unit
!> \param luerr Error print unit
SUBROUTINE tt_initn(tt,AO,indAO,nAO,dim5,ndim5,intType,Setting,lupri,luerr)
implicit none
Type(TT_type),intent(INOUT)   :: tt
Type(LSSETTING),intent(INOUT) :: Setting
Integer, intent(IN)           :: AO(nAO),indAO(nAO),nAO,dim5(ndim5),ndim5,intType,lupri,luerr
!
Integer :: AOtype(4),iAO,order(4+ndim5),emptyAO(4),i,numAO
Integer,parameter :: localEmptyAO = -99

IF (nAO.GT.4) THEN
  write(*,*) 'Programming error. tt_initn called with nAO =',nAO
  call lsquit('Programming error. tt_initn called with nAO > 4',-1)
ENDIF

DO iAO=1,nAO
  IF ((indAO(iAO).LE.0).OR.(indAO(iAO).GT.4)) THEN
    write(*,*) 'Programming error. tt_initn called with indAO =',indAO(iAO),' for iAO =',iAO
    call lsquit('Programming error. tt_initn called with indAO outside the interval 1-4',-1)
  ENDIF
ENDDO

!Set up the AOs according to indAO, emptying the missing ones
AOtype(1:4) = localEmptyAO
DO iAO=1,nAO
  AOtype(indAO(iAO)) = AO(iAO)
ENDDO


!Store the missing ones
i=0
DO iAO=1,4
  IF (AOtype(iAO).EQ.localEmptyAO) THEN
    i=i+1
    emptyAO(i) = iAO
    AOtype(iAO) = AOempty
  ENDIF
ENDDO

IF (nAO+i.NE.4) call lsquit('Programming error. Something wrong with indeces in tt_initn',-1)

call tt_init4(tt,AOtype(1),AOtype(2),AOtype(3),AOtype(4),dim5,ndim5,intType,Setting,lupri,luerr)

!Reorder tt according to indAO
order(1:nAO)   = indAO(:)
DO i=1,ndim5
  order(nAO+i) = 4+i
ENDDO
order(nAO+ndim5+1:4+ndim5) = emptyAO(1:4-nAO)
call tt_reorder(tt,order,4+ndim5)

!Remove the empty AOs
call  tt_remove_AOinfo(tt,nAO+ndim5)

END SUBROUTINE tt_initn

!
!> Initialize the 5-dim Thermite tensor object
!> \param tt Thermite tensor
!> \param AO1 Specify the type of AO number 1
!> \param AO2 Specify the type of AO number 2
!> \param AO3 Specify the type of AO number 3
!> \param AO4 Specify the type of AO number 4
!> \param dim5 Joint dimension for integral components/#of contractions/matrices
!> \param ndim5 Number of such joint dimensions
!> \param intType Contracted or primitive
!> \param Setting Integral setting with molecule and basis set info
!> \param lupri Default print unit
!> \param luerr Error print unit
SUBROUTINE tt_init4(tt,AO1,AO2,AO3,AO4,dim5,ndim5,intType,Setting,lupri,luerr)
implicit none
Type(TT_type),intent(INOUT)   :: tt
Type(LSSETTING),intent(INOUT) :: Setting
Integer, intent(IN)           :: AO1,AO2,AO3,AO4,dim5(ndim5),ndim5,intType,lupri,luerr
!
Logical              :: CSint,LHSGAB,sameLHSaos,sameRHSaos,sameODs
TYPE(AOITEM),target  :: AObuild(4)
Integer              :: nAObuilds,indAO(4),ndim(4)
Integer              :: natoms,nbatches,iAO,iBuild,nelms,iAtom,nOrb,iAngmom,iBatch,start,AOtype,idim5
Integer              :: nAngmom_max,nAngmom
Integer,pointer      :: atom_num_orb(:),atom_start_orb(:),batch_num_orb(:,:)
Integer,pointer      :: batch_start_orb(:,:),batch_atom(:),batch_nAngmom(:),one1(:),one2(:,:)

tt%ndim = 4+ndim5
allocate(tt%AO_info(tt%ndim))
DO iAO=1,tt%ndim
  allocate(tt%AO_info(iAO)%p)
ENDDO
tt%elms_status = elms_status_unassigned
nullify(tt%elms)

CSint  = .FALSE.
LHSGAB = .FALSE.
!Build orbital information

CALL setDefaultFragments(setting)
call BuildInputAO(AO1,AO2,AO3,AO4,intType,AObuild,nAObuilds,indAO,ndim,CSint,LHSGAB,&
    &             sameLHSaos,sameRHSaos,sameODs,SETTING,LUPRI,LUERR)

!Calculate the number of elements
nelms=1
DO iAO=1,4
  nelms=nelms*ndim(indAO(iAO))
ENDDO
DO idim5=1,ndim5
  nelms=nelms*dim5(idim5)
ENDDO
tt%nelms = nelms

DO iBuild=1,nAObuilds

  !Set up mapping for each AO_build
  natoms   = AObuild(iBuild)%natoms
  nbatches = AObuild(iBuild)%nbatches

  !Find the maximum number of angular shells per batch for given build
  nAngmom_max = 0
  DO iBatch=1,nbatches
    nAngmom_max = max(nAngmom_max,AObuild(iBuild)%BATCH(iBatch)%nAngmom)
  ENDDO

  call mem_alloc(atom_num_orb,natoms)
  call mem_alloc(atom_start_orb,natoms)
  call mem_alloc(batch_num_orb,nbatches,nAngmom_max)
  call mem_alloc(batch_start_orb,nbatches,nAngmom_max)
  call mem_alloc(batch_nAngmom,nbatches)
  call mem_alloc(batch_atom,nbatches)
  call ls_izero(atom_num_orb,natoms)
  call ls_izero(atom_start_orb,natoms)
  call ls_izero(batch_num_orb,nbatches*nAngmom_max)
  call ls_izero(batch_start_orb,nbatches*nAngmom_max)
  call ls_izero(batch_nAngmom,nbatches)
  call ls_izero(batch_atom,nbatches)
  DO iBatch=1,nbatches
    iAtom   = AObuild(iBuild)%BATCH(iBatch)%atom
    nAngmom = AObuild(iBuild)%BATCH(iBatch)%nAngmom
    batch_atom(iBatch)    = iAtom
    batch_nAngmom(iBatch) = nAngmom
    DO iAngmom=1,nAngmom
      nOrb   = AObuild(iBuild)%BATCH(iBatch)%nOrbitals(iAngmom)
      start  = AObuild(iBuild)%BATCH(iBatch)%startOrbital(iAngmom)
      batch_num_orb(iBatch,iAngmom)   = nOrb
      batch_start_orb(iBatch,iAngmom) = start
      atom_num_orb(iAtom)             = atom_num_orb(iAtom) + nOrb
      IF(atom_start_orb(iAtom).EQ.0) atom_start_orb(iAtom) = start
    ENDDO
  ENDDO

  !Allocate and build tt mapping
  DO iAO=1,4
    IF (indAO(iAO) .EQ. iBuild) THEN
      AOtype = AOtype_AO
      IF (AObuild(iBuild)%empty) THEN
        call mem_alloc(one1,1)
        call mem_alloc(one2,1,1)
        one1(1) = 1
        one2(1,1) = 1
        call tt_map_alloc(tt%ao_info(iAO)%p,1,1,1,1,AOtype_empty)
        call tt_AOmap_set(tt%ao_info(iAO)%p,one1,one1,one2,one2,one1,one1)
        call mem_dealloc(one1)
        call mem_dealloc(one2)
      ELSE
        call tt_map_alloc(tt%ao_info(iAO)%p,natoms,nbatches,ndim(iBuild),nAngmom_max,AOtype_AO)
        call tt_AOmap_set(tt%ao_info(iAO)%p,atom_num_orb,atom_start_orb,batch_num_orb,&
     &                    batch_start_orb,batch_atom,batch_nAngmom)
      ENDIF
    ENDIF
  ENDDO
  call mem_dealloc(atom_num_orb)
  call mem_dealloc(atom_start_orb)
  call mem_dealloc(batch_num_orb)
  call mem_dealloc(batch_start_orb)
  call mem_dealloc(batch_nAngmom)
  call mem_dealloc(batch_atom)
ENDDO
DO idim5=1,ndim5
  call tt_map_alloc(tt%ao_info(4+idim5)%p,1,1,dim5(idim5),1,AOtype_dim5)
  call tt_AOmap_set_dim5(tt%ao_info(4+idim5)%p,dim5(idim5))
ENDDO
CALL FreeInputAO(AObuild,nAObuilds,lupri)

CONTAINS
  SUBROUTINE setDefaultFragments(setting)
  implicit none
  TYPE(LSSETTING),intent(inout) :: setting
  Integer :: iao
  DO iao=1,4
    setting%fragment(iao)%p => setting%molecule(iao)%p
  ENDDO
  setting%sameFrag = setting%sameMol
  END SUBROUTINE setDefaultFragments
END SUBROUTINE tt_init4

!> Initialize the Thermite tensor object with no AO indeces
!> \param tt Thermite tensor
!> \param dim5 Joint dimension for integral components/#of contractions/matrices
!> \param ndim5 Number of such joint dimensions
!> \param intType Contracted or primitive
!> \param Setting Integral setting with molecule and basis set info
!> \param lupri Default print unit
!> \param luerr Error print unit
SUBROUTINE tt_init0(tt,dim5,ndim5)
implicit none
Type(TT_type),intent(INOUT)   :: tt
Integer, intent(IN)           :: dim5(ndim5),ndim5
!
Integer              :: idim5,iAO,nelms

tt%ndim = ndim5
allocate(tt%AO_info(tt%ndim))
DO iAO=1,tt%ndim
  allocate(tt%AO_info(iAO)%p)
ENDDO
tt%elms_status = elms_status_unassigned
nullify(tt%elms)

nelms = 1
DO idim5=1,ndim5
  call tt_map_alloc(tt%ao_info(idim5)%p,1,1,dim5(idim5),1,AOtype_dim5)
  call tt_AOmap_set_dim5(tt%ao_info(idim5)%p,dim5(idim5))
  nelms = nelms * tt%ao_info(idim5)%p%norb
ENDDO

tt%nelms = nelms

END SUBROUTINE tt_init0

!> Initialize Thermite subblock tensor from full tensor
!> \param tsub         The subblock tensor
!> \param t            The full tensor
!> \param batches      The batches in order 1-4
!> \param reduced_AO   Specifying AO dimension with reduced size (aka to handle dim5 internal/global size difference for geometrical derivatives)
!> \param norb_reduced The size of the reduces dimension
SUBROUTINE tt_init_batch_subblock(tsub,t,batches,order,reduced_AO,norb_reduced)
implicit none
Type(TT_type),intent(INOUT)   :: tsub
Type(TT_type),intent(IN)      :: t
Integer, intent(IN)           :: batches(4)
Integer, intent(IN),optional  :: order(t%ndim)
Integer, intent(IN),optional  :: reduced_AO,norb_reduced
!
Integer :: norb(t%ndim),i,j,k,oi,nloop

norb(:)=0
DO i=1,t%ndim
  j=1
  oi = order(i)
  IF ((oi.GE.1).AND.(oi.LE.4)) j=batches(oi)
  DO k=1,t%AO_info(oi)%p%batch_nAngmom(j)
    norb(i) = norb(i) + t%AO_info(oi)%p%batch_num_orb(j,k)
  ENDDO
ENDDO
IF (present(reduced_AO)) THEN
  IF (.NOT.present(norb_reduced)) &
     &call lsquit('Error in tt_init_batch_subblock: reduced_AO provided without norb_reduced',-1)
  DO i=1,t%ndim
    IF (order(i).EQ.reduced_AO) norb(i) = norb_reduced
  ENDDO
ENDIF
call tt_init0(tsub,norb,t%ndim)
          
END SUBROUTINE tt_init_batch_subblock

!> Reorders AO_info
!> \param tt Thermite tensor
!> \param order The order the AOs should appear in
!> \param ndim The dimensionality of the tt tensor
SUBROUTINE tt_reorder(tt,order,ndim)
implicit none
Type(TT_type),intent(INOUT)   :: tt
integer,intent(IN)            :: order(ndim),ndim
!
Type(tt_ao_info_pt) :: aoinfo_orig(ndim)
Integer             :: i

!Consistency tests
IF (tt%ndim.NE.ndim) call lsquit('Programming error. tt_reorder ndim mismatch',-1)

DO i=1,ndim
  IF ((order(i).LE.0).OR.(order(i).GT.ndim)) THEN
    write(*,*) 'Programming error. tt_reorder call with order outside 1-ndim: order=',order(i),' i=',i
    call lsquit('Programming error. tt_reorder call with order outside 1-ndim',-1)
  ENDIF
ENDDO

!Store original order
DO i=1,ndim
  aoinfo_orig(i)%p => tt%ao_info(i)%p
ENDDO

!Set up new order according to order
DO i=1,ndim
  tt%ao_info(i)%p => aoinfo_orig(order(i))%p
ENDDO

END SUBROUTINE tt_reorder


!> Removes AO_info information and reduce dimensionality
!> \param tt Thermite tensor
!> \param keep Indicate which dimension to keep
SUBROUTINE tt_remove_AOinfo(tt,keep)
implicit none
Type(TT_type),intent(INOUT)   :: tt
integer,intent(IN)            :: keep
!
Integer :: idim
!Consistency tests
IF (tt%ndim.LT.keep) call lsquit('Programming error. tt_remove_AOinfo keep > ndim',-1)

DO idim=keep+1,tt%ndim
  IF (tt%ao_info(idim)%p%norb.NE.1) call lsquit('Programming error. Wrong use of tt_remove_AOinfo',-1)
  call tt_map_dealloc(tt%ao_info(idim)%p)
  deallocate(tt%ao_info(idim)%p)
ENDDO

tt%ndim = keep

END SUBROUTINE tt_remove_AOinfo

!> Frees the Thermite tensor object
!> \param tt Thermite tensor
SUBROUTINE tt_free(tt)
implicit none
Type(TT_type),intent(INOUT)   :: tt
!
Integer :: iAO

IF (tt%elms_status .EQ. elms_status_allocated) call mem_dealloc(tt%elms)
DO iAO=1,tt%ndim
  call tt_map_dealloc(tt%ao_info(iAO)%p)
  deallocate(tt%ao_info(iAO)%p)
ENDDO
deallocate(tt%AO_info)

END SUBROUTINE tt_free

!> Allocates the tt orbital mapping for one AO
!> \param ao_info The AO_info
!> \param natoms The number of atoms
!> \param nbatches The number of batches
!> \param norb The number of orbitals
!> \param nAngmom_max The maximal number of angular momentum shells per batch
!> \param AOtype The type of AO (from parameter list AOtype_XXX)
SUBROUTINE tt_map_alloc(ao_info,natoms,nbatches,norb,nAngmom_max,AOtype)
implicit none
Type(tt_ao_info),intent(INOUT) :: ao_info
Integer,intent(IN)             :: natoms,nbatches,norb,nAngmom_max,AOtype
AO_info%AOtype       = AOtype
AO_info%patype       = patype_full
IF (AOtype.EQ.AOtype_dim5) AO_info%patype = patype_none
AO_info%norb         = norb
AO_info%natoms       = natoms
AO_info%nbatches     = nbatches
AO_info%nAngmom_max  = nAngmom_max
call mem_alloc(AO_info%atom_num_orb,natoms)
call mem_alloc(AO_info%atom_start_orb,natoms)
call mem_alloc(AO_info%batch_num_orb,nbatches,nAngmom_max)
call mem_alloc(AO_info%batch_start_orb,nbatches,nAngmom_maX)
call mem_alloc(AO_info%batch_nAngmom,nbatches)
call mem_alloc(AO_info%batch_atom,nbatches)
END SUBROUTINE tt_map_alloc

!> Deallocates the tt orbital mapping for one AO
!> \papam ao_info The AO_info
SUBROUTINE tt_map_dealloc(ao_info)
implicit none
Type(tt_ao_info),intent(INOUT) :: ao_info
AO_info%AOtype    = 0
AO_info%patype    = 0
AO_info%norb      = 0
AO_info%natoms    = 0
AO_info%nbatches  = 0
call mem_dealloc(AO_info%atom_num_orb)
call mem_dealloc(AO_info%atom_start_orb)
call mem_dealloc(AO_info%batch_num_orb)
call mem_dealloc(AO_info%batch_start_orb)
call mem_dealloc(AO_info%batch_nAngmom)
call mem_dealloc(AO_info%batch_atom)
END SUBROUTINE tt_map_dealloc

!> Sets the tt orbital mapping for one AO
!> \papam ao_info The AO_info
!> \papam atom_num_orb The number of orbitals per atom
!> \papam atom_start_orb The starting orbital index for each atom
!> \papam batch_num_orb The number of orbital per batch
!> \papam batch_start_orb The starting orbital index for each batch
!> \papam batch_nAngmom The number of angular momenta for each batch
!> \papam batch_atom The atom index for each batch
SUBROUTINE tt_AOmap_set(ao_info,atom_num_orb,atom_start_orb,batch_num_orb,batch_start_orb,&
     &                  batch_atom,batch_nAngmom)
implicit none
Type(tt_ao_info),intent(INOUT) :: ao_info
Integer,pointer                :: atom_num_orb(:),atom_start_orb(:),batch_num_orb(:,:)
Integer,pointer                :: batch_start_orb(:,:),batch_atom(:),batch_nAngmom(:)
ao_info%atom_num_orb(:)      = atom_num_orb(:)
ao_info%atom_start_orb(:)    = atom_start_orb(:)
ao_info%batch_num_orb(:,:)   = batch_num_orb(:,:)
ao_info%batch_start_orb(:,:) = batch_start_orb(:,:)
ao_info%batch_nAngmom(:)     = batch_nAngmom(:)
ao_info%batch_atom(:)        = batch_atom(:)
END SUBROUTINE tt_AOmap_set

!> Sets the tt orbital mapping for a dim5 AO
!> \papam ao_info The AO_info
!> \papam ndim5 The dimension of this AO
SUBROUTINE tt_AOmap_set_dim5(ao_info,ndim5)
implicit none
Type(tt_ao_info),intent(INOUT) :: ao_info
Integer,intent(IN)             :: ndim5
ao_info%atom_num_orb(1)      = ndim5
ao_info%atom_start_orb(1)    = 1
ao_info%batch_num_orb(1,1)   = ndim5
ao_info%batch_start_orb(1,1) = 1
ao_info%batch_nAngmom(1)     = 1
ao_info%batch_atom(1)        = 1
END SUBROUTINE tt_AOmap_set_dim5

!> Prints the thermite tensor
!> \param tt Thermite tensor
!> \param iunit The print unit to print to (for example lupri pointing to LSDALTON.OUT)
!> \param print_elms Specifies if the tensor elements should be printed
!> \param txt Specifies identification string to print
SUBROUTINE tt_print(tt,iunit,print_elms,txt)
implicit none
type string_array
Character (len=9),dimension(max_AOdims) :: string
end type string_array

Type(TT_type),intent(IN) :: tt
Integer,intent(IN)       :: iunit
Logical,intent(IN)       :: print_elms
Character*(*)            :: txt
!
Integer      :: i,j,ndim_max,max_atoms,max_batches,iAngmom,nAngmom_max
Character (len=9),dimension(tt%ndim) :: string
type(string_array),allocatable :: array(:)

ndim_max = min(tt%ndim,max_AOdims)

Write(iunit,'(A28,A40,A3)') '*** Thermite Tensor output, ',txt,' ***'
if (tt%ndim.GT.max_AOdims) write(iunit,'(A,I9,A,I2,A)') 'Printout warning, ndim =',tt%ndim,&
    &                          '. Printing only first ',max_AOdims,' AO_infos'

!AO
Write(iunit,'(A20,5X,10I9)') 'AO index         ',(i,i=1,ndim_max)
!AO type
nAngmom_max = 0
DO i=1,ndim_max
  nAngmom_max = max(nAngmom_max,tt%AO_info(i)%p%nAngmom_max)
  SELECT CASE(tt%AO_info(i)%p%AOtype)
  CASE(AOtype_Empty); string(i)='    Empty'
  CASE(AOtype_AO);    string(i)='       AO'
  CASE(AOtype_dim5);  string(i)='     dim5'
  CASE DEFAULT
    WRITE(iunit) '  n.a.'
  END SELECT
ENDDO
Write(iunit,'(A20,5X,10A9)') 'AO types         ',(string(i),i=1,ndim_max)

!Partitioning type
DO i=1,ndim_max
  SELECT CASE(tt%AO_info(i)%p%patype)
  CASE(patype_full);             string(i)='     Full'
  CASE(patype_atom_partition);   string(i)='     Atom'
  CASE(patype_batch_partition);  string(i)='    Batch'
  CASE(patype_none);             string(i)='     None'
  CASE DEFAULT
    WRITE(iunit) '  n.a.'
  END SELECT
ENDDO
Write(iunit,'(A20,5X,10A9)') 'Partitioning type',(string(i),i=1,ndim_max)

Write(iunit,'(A20,5X,10I9)') '# of atoms       ',(tt%AO_info(i)%p%nAtoms,i=1,ndim_max)
Write(iunit,'(A20,5X,10I9)') '# of batches     ',(tt%AO_info(i)%p%nBatches,i=1,ndim_max)
Write(iunit,'(A20,5X,10I9)') '# of orbitals    ',(tt%AO_info(i)%p%nOrb,i=1,ndim_max)
Write(iunit,'(A20,5X,10I9)') 'Max # of angmoms ',(tt%AO_info(i)%p%nAngmom_max,i=1,ndim_max)

max_atoms=0
max_batches=0
DO i=1,ndim_max
  max_atoms=max(max_atoms,tt%AO_info(i)%p%nAtoms)
  max_batches=max(max_batches,tt%AO_info(i)%p%nBatches)
ENDDO
allocate(array(max_atoms))

!Number of orbitals per atom
DO i=1,ndim_max
  DO j=1,tt%AO_info(i)%p%nAtoms
    write(array(j)%string(i),'(I9)') tt%AO_info(i)%p%atom_num_orb(j)
  ENDDO
  DO j=tt%AO_info(i)%p%nAtoms+1,max_atoms
     write(array(j)%string(i),'(9X)')
  ENDDO
ENDDO
write(iunit,'(1X)')  !Blank Line
write(iunit,'(A40)') '* Number of orbitals per atom *         '
write(iunit,'(A25,10I9)') '   Atom                AO',(i,i=1,ndim_max)
DO j=1,max_atoms
  Write(iunit,'(I5,20X,10A9)') j,(array(j)%string(i),i=1,ndim_max)
ENDDO

!Starting orbital for each atom
DO i=1,ndim_max
  DO j=1,tt%AO_info(i)%p%nAtoms
    write(array(j)%string(i),'(I9)') tt%AO_info(i)%p%atom_start_orb(j)
  ENDDO
  DO j=tt%AO_info(i)%p%nAtoms+1,max_atoms
     write(array(j)%string(i),'(9X)')
  ENDDO
ENDDO
write(iunit,'(1X)')  !Blank Line
write(iunit,'(A40)') '* Starting orbital for each atom *      '
write(iunit,'(A25,10I9)') '   Atom                AO',(i,i=1,ndim_max)
DO j=1,max_atoms
  Write(iunit,'(I5,20X,10A9)') j,(array(j)%string(i),i=1,ndim_max)
ENDDO

deallocate(array)
allocate(array(max_batches))

!Number of orbitals per batch
DO iAngmom=1,nAngmom_max
  DO i=1,ndim_max
    DO j=1,tt%AO_info(i)%p%nBatches
      IF (tt%AO_info(i)%p%batch_nAngmom(j).GE.iAngmom) THEN
        write(array(j)%string(i),'(I9)') tt%AO_info(i)%p%batch_num_orb(j,iAngmom)
      ELSE
         write(array(j)%string(i),'(9X)')
      ENDIF
    ENDDO
    DO j=tt%AO_info(i)%p%nBatches+1,max_batches
       write(array(j)%string(i),'(9X)')
    ENDDO
  ENDDO
  write(iunit,'(1X)')  !Blank Line
  write(iunit,'(A44,I3)') '* Number of orbitals per batch for iAngmom =',iAngmom
  write(iunit,'(A25,10I9)') '   Batch               AO',(i,i=1,ndim_max)
  DO j=1,max_batches
    Write(iunit,'(I5,20X,10A9)') j,(array(j)%string(i),i=1,ndim_max)
  ENDDO
ENDDO

!Starting orbital for each batch
DO iAngmom=1,nAngmom_max
  DO i=1,ndim_max
    DO j=1,tt%AO_info(i)%p%nBatches
      IF (tt%AO_info(i)%p%batch_nAngmom(j).GE.iAngmom) THEN
        write(array(j)%string(i),'(I9)') tt%AO_info(i)%p%batch_start_orb(j,iAngmom)
      ELSE
         write(array(j)%string(i),'(9X)')
      ENDIF
    ENDDO
    DO j=tt%AO_info(i)%p%nBatches+1,max_batches
       write(array(j)%string(i),'(9X)')
    ENDDO
  ENDDO
  write(iunit,'(1X)')  !Blank Line
  write(iunit,'(A47,I3)') '* Starting orbital for each batch for iAngmom =',iAngmom
  write(iunit,'(A25,10I9)') '   Batch               AO',(i,i=1,ndim_max)
  DO j=1,max_batches
    Write(iunit,'(I5,20X,10A9)') j,(array(j)%string(i),i=1,ndim_max)
  ENDDO
ENDDO

!Atomic index for each batch
DO i=1,ndim_max
  DO j=1,tt%AO_info(i)%p%nBatches
    write(array(j)%string(i),'(I9)') tt%AO_info(i)%p%batch_atom(j)
  ENDDO
  DO j=tt%AO_info(i)%p%nBatches+1,max_batches
     write(array(j)%string(i),'(9X)')
  ENDDO
ENDDO
write(iunit,'(1X)')  !Blank Line
write(iunit,'(A40)') '* Map between batch and atom *          '
write(iunit,'(A25,10I9)') '   Batch               AO',(i,i=1,ndim_max)
DO j=1,max_batches
  Write(iunit,'(I5,20X,10A9)') j,(array(j)%string(i),i=1,ndim_max)
ENDDO

!Number of angular momenta shells per batch
DO i=1,ndim_max
  DO j=1,tt%AO_info(i)%p%nBatches
    write(array(j)%string(i),'(I9)') tt%AO_info(i)%p%batch_nAngmom(j)
  ENDDO
  DO j=tt%AO_info(i)%p%nBatches+1,max_batches
     write(array(j)%string(i),'(9X)')
  ENDDO
ENDDO
write(iunit,'(1X)')  !Blank Line
write(iunit,'(A46)') '* Number of angular momenta shells per batch *'
write(iunit,'(A25,10I9)') '   Batch               AO',(i,i=1,ndim_max)
DO j=1,max_batches
  Write(iunit,'(I5,20X,10A9)') j,(array(j)%string(i),i=1,ndim_max)
ENDDO
deallocate(array)

write(iunit,'(1X)')  !Blank Line
SELECT CASE(tt%elms_status)
CASE(elms_status_unassigned)
  write(iunit,'(A,I2)') 'The tensor elements are unassigned'
CASE(elms_status_assigned)
  write(iunit,'(A,I2)') 'The tensor elements have been assigned (to externally allocated memory)'
  if (print_elms) THEN
    write(iunit,'(1X)')  !Blank Line
    call tt_elms_print(tt,iunit)
  endif
CASE(elms_status_allocated)
  write(iunit,'(A,I2)') 'The tensor elements have been allocated'
  if (print_elms) THEN
    write(iunit,'(1X)')  !Blank Line
    call tt_elms_print(tt,iunit)
  endif
CASE DEFAULT
  write(iunit,'(A,I2)') 'Error in tt: elms_status incorrectly set to ',tt%elms_status
END SELECT
write(iunit,'(1X)')  !Blank Line
write(iunit,'(A30)')  '******************************'
write(iunit,'(1X)')  !Blank Line

END SUBROUTINE tt_print

!> Prints the thermite tensor elements
!> \param tt Thermite tensor
!> \param iunit The print unit to print to
!> \param txt   Identifying text string for printing
!> \param s     Start entry for printing
!> \param n     Number of block to print
!> \param tt_sb The mapping for s and n according to parameter tt_sb_XXX
SUBROUTINE tt_elms_print(tt,iunit,txt,s,n,tt_sb)
implicit none
Type(TT_type),intent(IN)    :: tt
Integer,intent(IN)          :: iunit
Character*(*),optional      :: txt
Integer,intent(IN),optional :: s(tt%ndim),n(tt%ndim),tt_sb
!
Integer :: I(tt%ndim),nelms(tt%ndim)
Integer :: start(tt%ndim),nelm(tt%ndim)

IF (present(txt)) THEN
  WRITE(iunit,'(A35,A)') 'Printing the elements of tt-tensor ',txt
ELSE
  WRITE(iunit,'(A35)')   'Printing the elements of tt-tensor '
ENDIF

call tt_elms_print_loop(tt,iunit,I,nelm,tt%ndim,tt%ndim,s,n,tt_sb)

END SUBROUTINE tt_elms_print

!> Loop and priting of the thermite tensor elements
!> \param tt Thermite tensor
!> \param iunit The print unit to print to
!> \param I Loop indeces
!> \param N Dimension sizes
!> \param ndim The dimension of the tensor
!> \param idim The current tensor index to loop over (decremental)
!> \param s     Start entry for printing
!> \param n     Number of block to print
!> \param tt_sb The mapping for s and n according to parameter tt_sb_XXX
RECURSIVE SUBROUTINE tt_elms_print_loop(tt,iunit,I,nelm,ndim,idim,s,n,tt_sb)
implicit none
Type(TT_type),intent(IN)    :: tt
Integer,intent(IN)          :: iunit,ndim,idim
Integer,intent(inout)       :: I(ndim),nelm(ndim)
Integer,intent(IN),optional :: s(tt%ndim),n(tt%ndim),tt_sb
!
Integer :: elmstart,start,mult,nloop,num,j,k,tt_sb_opt

nelm(idim) = tt%AO_info(idim)%p%nOrb

tt_sb_opt = tt_sb_orbital
IF (present(tt_sb)) tt_sb_opt = tt_sb

start = 1
nloop = 1
IF (present(n)) THEN
  IF (.NOT.present(s)) call lsquit('Error in tt_elms_print_loop. n provided and no s provided',-1)
  nloop = n(idim)
ELSE
  num   = tt%AO_info(idim)%p%norb !Default is full printing, unless s is provided (See below)
ENDIF

IF (present(s)) THEN
  IF (s(idim).EQ.0) THEN
    start = 1
    num   = tt%AO_info(idim)%p%norb
  ELSE
    SELECT CASE (tt_sb)
    CASE (tt_sb_orbital)
      start = s(idim)
      num = nloop
    CASE (tt_sb_batch)
      start = tt%AO_info(idim)%p%batch_start_orb(s(idim),1)
      num = 0
      DO j=s(idim),s(idim)+nloop-1
        IF (tt%AO_info(idim)%p%batch_nAngmom(j).GT.1) call lsquit('Error in tt_elms_print_loop. nAngmom>1',-1)
        DO k=1,tt%AO_info(idim)%p%batch_nAngmom(j)
          num = num + tt%AO_info(idim)%p%batch_num_orb(j,k)
        ENDDO
      ENDDO
    CASE (tt_sb_atom)
      num = 0
      DO j=s(idim),s(idim)+nloop-1
        num = num + tt%AO_info(idim)%p%atom_num_orb(j)
      ENDDO
    CASE DEFAULT
      call lsquit('Error in tt_elms_print_loop: unknown tt_sb case',-1)
    END SELECT
  ENDIF
ENDIF

IF (idim.EQ.1) THEN
  I(1) = start + num - 1
  elmstart = start - 1
  mult = 1
  DO k=2,ndim
    mult  = mult*nelm(k-1)
    elmstart = elmstart + (I(k)-1)*mult
  ENDDO
  write(iunit,'(A12,I5,A3,I5,9I9)') 'Index       ', start,' to',(I(k),k=1,ndim)
  write(iunit,'(10X,10F22.6)') (tt%elms(elmstart+k),k=1,num)
ELSE
  DO k=start,start+num-1 !k is here an orbital index
    I(idim) = k
    call tt_elms_print_loop(tt,iunit,I,nelm,ndim,idim-1,s,n,tt_sb)
  ENDDO
ENDIF
END SUBROUTINE tt_elms_print_loop

!> Assigns the Thermite tensor elements (to point to memory allocated elsewhere)
!> \param tt Thermite tensor
!> \param elms The elements to point to
SUBROUTINE tt_assign_elms1(tt,elms)
implicit none
TYPE(TT_TYPE),intent(INOUT) :: tt
real(realk),pointer         :: elms(:)
integer :: ndim
IF (.NOT.associated(elms)) call lsquit('Error in tt_assign_elms1: elms not assigned',-1)
ndim = size(elms)
IF (tt%nelms.NE.ndim) THEN
  write(*,*) 'Error in tt_assign_elms1: nelms=',tt%nelms,' ndim=',ndim
  call lsquit('Error in tt_assign_elms1: mismatch of nelms and ndim',-1)
ENDIF
tt%elms => elms
tt%elms_status = elms_status_assigned
END SUBROUTINE tt_assign_elms1

!> Assigns the Thermite tensor elements (to point to memory allocated elsewhere)
!> \param tt Thermite tensor
!> \param elms The elements to point to
SUBROUTINE tt_assign_elms3(tt,elms)
implicit none
TYPE(TT_TYPE),intent(INOUT)    :: tt
real(realk),pointer,contiguous :: elms(:,:,:)
integer :: ndim,n(3),i
IF (.NOT.associated(elms)) call lsquit('Error in tt_assign_elms3: elms not assigned',-1)
n = shape(elms)
ndim = 1
DO i=1,3
  ndim = ndim*n(i)
ENDDO
IF (tt%nelms.NE.ndim) THEN
  write(*,*) 'Error in tt_assign_elms3: nelms=',tt%nelms,' ndim=',ndim
  call lsquit('Error in tt_assign_elms3: mismatch of nelms and ndim',-1)
ENDIF
tt%elms(1:ndim) => elms
!tt%elms(1:ndim) => elms(1:n(1),1:n(2),1:n(3))
tt%elms_status = elms_status_assigned
END SUBROUTINE tt_assign_elms3

!> Assigns the Thermite tensor elements (to point to memory allocated elsewhere)
!> \param tt Thermite tensor
!> \param elms The elements to point to
SUBROUTINE tt_assign_elms5(tt,elms)
implicit none
TYPE(TT_TYPE),intent(INOUT)    :: tt
real(realk),pointer,contiguous :: elms(:,:,:,:,:)
integer :: ndim,n(5),i
IF (.NOT.associated(elms)) call lsquit('Error in tt_assign_elms5: elms not assigned',-1)
n = shape(elms)
ndim = 1
DO i=1,5
  ndim = ndim*n(i)
ENDDO
IF (tt%nelms.NE.ndim) THEN
  write(*,*) 'Error in tt_assign_elms5: nelms=',tt%nelms,' ndim=',ndim
  call lsquit('Error in tt_assign_elms5: mismatch of nelms and ndim',-1)
ENDIF
tt%elms(1:ndim) => elms
!tt%elms(1:ndim) => elms(1:n(1),1:n(2),1:n(3))
tt%elms_status = elms_status_assigned
END SUBROUTINE tt_assign_elms5

!> Allocates the Thermite tensor elements
!> \param tt Thermite tensor
SUBROUTINE tt_allocate_elms(tt)
implicit none
TYPE(TT_TYPE),intent(INOUT) :: tt
real(realk),pointer         :: elms(:)
integer :: ndim
IF (.NOT.(tt%elms_status.EQ.elms_status_unassigned)) THEN
  call lsquit('Error in tt_allocate_elms: elements already assigned/allocated',-1)
ENDIF
call mem_alloc(tt%elms,tt%nelms)
tt%elms_status = elms_status_allocated
END SUBROUTINE tt_allocate_elms

!> Copies the elements into the Thermite tensor elements
!> \param tt Thermite tensor
!> \param elms The elements to be copied
SUBROUTINE tt_copy_elms_full(tt,elms)
implicit none
TYPE(TT_TYPE),intent(INOUT) :: tt
real(realk),pointer         :: elms(:)
!
integer :: ndim
!
IF (.NOT.associated(elms)) call lsquit('Error in tt_copy_elms_full: elms not assigned',-1)
ndim = sizeof(elms)
IF (.NOT.tt%nelms.NE.ndim) THEN
  write(*,*) 'Error in tt_copy_elms_full: nelms=',tt%nelms,' ndim=',ndim
  call lsquit('Error in tt_copy_elms_full: mismatch of nelms and ndim',-1)
ENDIF
IF (tt%elms_status.EQ.elms_status_unassigned) THEN
  call lsquit('Error in tt_copy_elms_full: tt elements unassigned',-1)
ENDIF
call dcopy(tt%nelms,elms,1,tt%elms,1)
END SUBROUTINE tt_copy_elms_full

!> Zeros the Thermite tensor elements
!> \param tt Thermite tensor
SUBROUTINE tt_zero(tt)
implicit none
TYPE(TT_TYPE),intent(INOUT) :: tt
!
integer :: ndim
!
IF (tt%elms_status.EQ.elms_status_unassigned) THEN
  call lsquit('Error in tt_zero: tt elements unassigned',-1)
ENDIF
call ls_dzero(tt%elms,tt%nelms)
END SUBROUTINE tt_zero

!> daxpy and/or dscal and/or dcopy of two full Thermite tensors, with possible reordering
!> In short hand notation:
!>
!> t1 = a * t2 + b * t1 
!> 
!> \param t1    Output thermite tensor
!> \param t2    Thermite tensor to add
!> \param a     The factor of elms to add
!> \param b     The scaling factor to scale tt with before adding a*elms
!> \param order The the order of t2 to add to t1 - (/1,2,3,.../) means same order
!>
!> example: tt_axpby_elms_subblock
SUBROUTINE tt_axpby_tt_full(t1,t2,a,b,order)
implicit none
TYPE(TT_TYPE),intent(INOUT) :: t1
TYPE(TT_TYPE),intent(IN)    :: t2
real(realk),intent(IN)      :: a,b
integer,optional            :: order(t1%ndim)
!
integer :: n(t1%ndim),s1(t1%ndim),s2(t1%ndim),i

IF (t2%ndim.NE.t1%ndim) call lsquit('Error in tt_axpby_tt_full: mismatching ndim for t1 and t2',-1)

DO i=1,t1%ndim
  s1(i) = 1
  s2(i) = 1
  n(i)  = t1%AO_info(i)%p%norb
ENDDO

call tt_axpby_tt_subblock(t1,t2,n,s1,s2,a,b,order)

END SUBROUTINE  tt_axpby_tt_full

!> daxpy and/or dscal and/or dcopy of a subblock of full Thermite tensor t2 into a subblock of t1,
!> with possible reordering. In short hand notation:
!>
!> t1(1,2,3,...) = b * t1(1,2,3,...) + a * t2 (order(1),order(2),order(3),...)
!> 
!> with rev the reverse of order. Eg. 
!>
!> t1(1,2,3,4,5) = t1(1,2,3,4,5) + t2(3,4,2,1,5)
!>
!> with order=(3,4,2,1,5) and a = b = 1. 
!>
!> \param t1           Output thermite tensor
!> \param s1           The start indeces for the t1 
!> \param t2           Thermite tensor to add
!> \param a            The factor of elms to add
!> \param b            The scaling factor to scale tt with before adding a*elms
!> \param tt_sb        Indicating whether s1 is refering to orbital, batdch or atom index
!> \param single_AO    Specifies single orbital tensor dimension index
!> \param single1      Specifies the index of the single orbital (for given dim) of tensor 1
!> \param single2      Specifies the index of the single orbital (for given dim) of tensor 2
!>
!> example: tt_axpby_elms_subblock
SUBROUTINE tt_axpby_tt_subblock1_full(t1,s1,t2,a,b,tt_sb,order,single_AO,single1,single2)
implicit none
TYPE(TT_TYPE),intent(INOUT) :: t1
TYPE(TT_TYPE),intent(IN)    :: t2
integer,intent(IN)          :: s1(t1%ndim),tt_sb
real(realk),intent(IN)      :: a,b
integer,optional            :: order(t1%ndim)
integer,intent(IN),optional :: single_AO,single1,single2
!
!integer :: n(t1%ndim),ss(t1%ndim),s2(t2%ndim),i,j,ord(t1%ndim)
integer :: n(max_AOdims),ss(max_AOdims),s2(max_AOdims),i,j,ord(max_AOdims)
logical :: full,single

#if TT_consistency
IF (t2%ndim.NE.t1%ndim) call lsquit('Error in tt_axpby_tt_subblock1_full: mismatching ndim for t1 and t2',-1)
IF (t1%ndim.GT.max_AOdims) call lsquit('Error in tt_axpby_tt_subblock1_full: ndim > max_dim. Increase max_dim and recompile',-1)
#endif

IF (present(order)) THEN
  ord(1:t1%ndim) = order(:)
ELSE
  DO i=1,t1%ndim
    ord(i) = i
  ENDDO
ENDIF

DO i=1,t1%ndim
  s2(i) = 1
  n(ord(i))  = t2%AO_info(i)%p%norb
  full  = s1(i).EQ.0
  IF (full) THEN
    ss(i) = 1
#if TT_consistency
    single = .FALSE.
    IF (present(single_AO)) THEN
      IF (single_AO.EQ.i) single = .TRUE.
    ENDIF
    IF (.NOT.t1%AO_info(i)%p%norb.EQ.n(i).AND..NOT.single) THEN
      write(*,*) 'Error in tt_axpby_tt_subblock1_full: mismatching size for full'
      write(*,*) ' - i:    ',i
      write(*,*) ' - order:',ord
      write(*,*) ' - norb: ',(t1%AO_info(j)%p%norb,j=1,t1%ndim)
      write(*,*) ' - n:    ',(n(j),j=1,t1%ndim)
      call lsquit('Error in tt_axpby_tt_subblock1_full: mismatching size for full',-1)
    ENDIF
#endif
  ELSE
    SELECT CASE(tt_sb)
    CASE(tt_sb_orbital)
      ss(i) = s1(i)
    CASE(tt_sb_batch)
      ss(i) = t1%AO_info(i)%p%batch_start_orb(s1(i),1)
#if TT_consistency
      IF (t1%AO_info(i)%p%batch_nAngmom(s1(i)).NE.1) THEN
        write(*,*) 'Error in tt_axpby_tt_subblock1_full: family'
        write(*,*) ' - i:    ',i
        write(*,*) ' - order:',ord
        write(*,*) ' - norb: ',(t1%AO_info(j)%p%norb,j=1,t1%ndim)
        write(*,*) ' - norb2 ',(t2%AO_info(ord(j))%p%norb,j=1,t1%ndim)
        write(*,*) ' - n:    ',(n(j),j=1,t1%ndim)
        write(*,*) ' - s1:   ',(s1(j),j=1,t1%ndim)
        write(*,*) ' - nAng: ',(t1%AO_info(j)%p%batch_nAngmom(s1(j)),j=1,t1%ndim)
        CALL LSQUIT('tt_axpby_tt_subblock1_full not implemented for family basis sets',-1)
      ENDIF
#endif
    CASE(tt_sb_atom)
      ss(i) = t1%AO_info(i)%p%atom_start_orb(s1(i))
    CASE DEFAULT
      CALL LSQUIT('tt_axpby_tt_subblock1_full unknown tt_sb case',-1)
    END SELECT
  ENDIF
ENDDO

call tt_axpby_tt_subblock(t1,t2,n,ss,s2,a,b,ord,single_AO,single1,single2)

END SUBROUTINE  tt_axpby_tt_subblock1_full


!> daxpy and/or dscal and/or dcopy of a subblock of full Thermite tensor into a subblock of another,with possible reordering
!> In short hand notation:
!>
!> t1(1,2,3,...) = b * t1(1,2,3,...) + a * t2(order(1),order(2),order(3),...)
!> 
!> \param t1           Output thermite tensor
!> \param t2           Thermite tensor to add
!> \param s2           The start indeces for the t2
!> \param tt_sb        Indicating whether s2 is refering to orbital, batch or atom index
!> \param a            The factor of elms to add
!> \param b            The scaling factor to scale tt with before adding a*elms
!> \param single_AO    Specifies single orbital tensor dimension index
!> \param single1      Specifies the index of the single orbital (for given dim) of tensor 1
!> \param single2      Specifies the index of the single orbital (for given dim) of tensor 2
!>
!> example: tt_axpby_elms_subblock
SUBROUTINE  tt_axpby_tt_subblock2_full(t1,t2,s2,a,b,tt_sb,order,single_AO,single1,single2)
implicit none
TYPE(TT_TYPE),intent(INOUT) :: t1
TYPE(TT_TYPE),intent(IN)    :: t2
integer,intent(IN)          :: s2(t1%ndim),tt_sb
real(realk),intent(IN)      :: a,b
integer,optional            :: order(t1%ndim)
integer,intent(IN),optional :: single_AO,single1,single2
!
integer :: n(max_AOdims),s1(max_AOdims),i,j,ss(max_AOdims),rev(max_AOdims),ord(max_AOdims)


IF (t2%ndim.NE.t1%ndim) call lsquit('Error in tt_axpby_tt_subblock2_full: mismatching ndim for t1 and t2',-1)

IF (present(order)) THEN
  ord(1:t1%ndim) = order
ELSE
  DO i=1,t2%ndim
    ord(i) = i
  ENDDO
ENDIF

!Sets up the reverse permutation to get t2 back to normal ordered, 12345..., so that
!Looping is according to order, t1 is according to order, and t2 in the end is normal ordered
DO i=1,t2%ndim
  DO j=1,t2%ndim
    IF (ord(j).EQ.i) THEN
      rev(i) = j
      EXIT
    ENDIF
  ENDDO
ENDDO

DO i=1,t1%ndim
  s1(i) = 1
  n(i)  = t1%AO_info(i)%p%norb
  SELECT CASE(tt_sb)
  CASE(tt_sb_orbital)
    ss(i) = s2(i)
  CASE(tt_sb_batch)
    IF (t2%AO_info(i)%p%batch_nAngmom(s2(i)).NE.1) THEN
      write(*,*) 'Error in tt_axpby_tt_subblock1_full: family'
      write(*,*) ' - i:    ',i
      write(*,*) ' - order:',ord
      write(*,*) ' - norb1 ',(t1%AO_info(j)%p%norb,j=1,t1%ndim)
      write(*,*) ' - norb2 ',(t2%AO_info(ord(j))%p%norb,j=1,t1%ndim)
      write(*,*) ' - n:    ',(n(j),j=1,t1%ndim)
      write(*,*) ' - s2:   ',(s2(j),j=1,t1%ndim)
      write(*,*) ' - nAng: ',(t2%AO_info(j)%p%batch_nAngmom(s2(j)),j=1,t1%ndim)
      CALL LSQUIT('tt_axpby_tt_subblock2_full not implemented for family basis sets',-1)
    ENDIF
    ss(i) = t2%AO_info(i)%p%batch_start_orb(s2(i),1)
  CASE(tt_sb_atom)
    ss(i) = t2%AO_info(i)%p%atom_start_orb(s2(i))
  CASE DEFAULT
    CALL LSQUIT('tt_axpby_tt_subblock1_full unknown tt_sb case',-1)
  END SELECT
ENDDO
  
call tt_axpby_tt_subblock(t1,t2,n,s1,ss,a,b,ord,single_AO,single1,single2)

END SUBROUTINE  tt_axpby_tt_subblock2_full

!> daxpy and/or dscal and/or dcopy of a subblock of one Thermite tensor into another, with possible reordering. 
!> In short hand notation:
!>
!> t1(1,2,3,...) =  b * t1(1,2,3,...) + a * t2(order(1),order(2),order(3),...)
!> 
!> \param t1           Output thermite tensor
!> \param t2           Thermite tensor to add
!> \param n            The number of elements to be copied for the various dimension, in order according to t1
!> \param st           The start indeces for the tt, in order of appearance in t1
!> \param s2           The start indeces for the tt2, in order of appearance in t2
!> \param a            The factor of elms to add
!> \param b            The scaling factor to scale tt with before adding a*elms
!> \param order        The order elms should be reorderer to
!> \param single_AO    Specifies single orbital tensor dimension index
!> \param single1      Specifies the index of the single orbital (for given dim) of tensor 1
!> \param single2      Specifies the index of the single orbital (for given dim) of tensor 2
!>
!> All quantities are here in orbital basis
!>
SUBROUTINE tt_axpby_tt_subblock(t1,t2,n,s1,s2,a,b,order,single_AO,single1,single2)
implicit none
TYPE(TT_TYPE),intent(INOUT) :: t1
TYPE(TT_TYPE),intent(IN)    :: t2
integer,intent(IN)          :: n(t1%ndim)
integer,intent(IN)          :: s1(t1%ndim)
integer,intent(IN)          :: s2(t1%ndim)
real(realk),intent(IN)      :: a,b
integer,optional            :: order(t1%ndim)
integer,intent(IN),optional :: single_AO,single1,single2
!
Integer     :: n2(max_AOdims),i,j,ord(max_AOdims),ndim
logical     :: single
!

ndim = t1%ndim
IF (present(order)) THEN
  ord(1:ndim) = order(:)
ELSE
  DO i=1,ndim
    ord(i) = i
  ENDDO
ENDIF

! Consistency testing start
#if TT_consistency
IF (t2%ndim.NE.ndim) call lsquit('Error in tt_axpby_tt_subblock: mismatching ndim for t1 and t2',-1)
IF (t1%elms_status.EQ.elms_status_unassigned) &
     &call lsquit('Error in tt_axpby_tt_subblock: programming error: t1 elmements unassigned',-1)
IF (t2%elms_status.EQ.elms_status_unassigned) &
     &call lsquit('Error in tt_axpby_tt_subblock: programming error: t2 elmements unassigned',-1)

DO i=1,ndim
  single = .FALSE.
  IF (present(single_AO)) THEN !Special case for single orbital index for one AO (used for derivative/component indeces)
    IF (single_AO.EQ.i) single = .TRUE.
  ENDIF
  if (s1(i).LE.0) call lsquit('Error in tt_axpby_tt_subblock: programming error: s1.le.0',-1)
  if (s2(i).LE.0) call lsquit('Error in tt_axpby_tt_subblock: programming error: s2.le.0',-1)
  IF (.not.single) THEN
    if (n(i)+s1(i)-1.GT.t1%AO_info(i)%p%norb) then
       write(*,*) 'Error in tt_axpby_tt_subblock: programming error: outside t1 bounds'
       write(*,*) 'i    = ',i
       write(*,*) 'n    = ',n
       write(*,*) 'ord  = ',ord
       write(*,*) 's1   = ',s1
       write(*,*) 's2   = ',s2
       write(*,*) 'orb1 = ',(t1%AO_info(j)%p%norb,j=1,ndim)
       call lsquit('Error in tt_axpby_tt_subblock: programming error: outside t1 bounds',-1)
    endif
    if ((n(ord(i))+s2(i)-1).GT.t2%AO_info(i)%p%norb) then
       write(*,*) 'Error in tt_axpby_tt_subblock: programming error: outside t2 bounds'
       write(*,*) 'i    = ',i
       write(*,*) 'n    = ',n
       write(*,*) 'ord  = ',ord
       write(*,*) 's1   = ',s1
       write(*,*) 's2   = ',s2
       write(*,*) 'norb = ',(t2%AO_info(j)%p%norb,j=1,ndim)
       call lsquit('Error in tt_axpby_tt_subblock: programming error: outside t2 bounds',-1)
    endif
  ENDIF
ENDDO
#endif
! Consistency testing end

DO i=1,ndim
  n2(i) = t2%AO_info(i)%p%norb
ENDDO

call tt_axpby_elms_subblock(t1,t2%elms,ndim,n2,n,s1,s2,a,b,ord,single_AO,single1,single2)

END SUBROUTINE tt_axpby_tt_subblock

!> daxpy and/or dscal and/or dcopy of a subblock of elements into the Thermite tensor, with possible reordering. 
!> In short hand notation:
!>
!> y = b * y + a * x 
!> 
!> y = tt%elms(st:st+n-1)
!> x = elms(se:se+n-1)
!>
!> \param tt           Thermite tensor
!> \param elms         The elements to be copied
!> \param ndim         The number of dimensions
!> \param ne           The size of each elms dimension 
!> \param n            The number of elements to be copied for the various dimension
!> \param st           The start indeces for the tt
!> \param se           The start indeces for the elms
!> \param a            The factor of elms to add
!> \param b            The scaling factor to scale tt with before adding a*elms
!> \param order        The order elms should be reorderer to
!> \param single_AO    Specifies single orbital tensor dimension index
!> \param single1      Specifies the index of the single orbital (for given dim) of tensor 1
!> \param single2      Specifies the index of the single orbital (for given dim) of tensor 2
!>
!> example: copy elements of batch-wise derivative integrals into the full integral tensor (ab|cd)^x = (cd|ab)^y:
!>
!> ndim = 5
!> ne   = (nRegA,nRegB,nRegC,nRegD,nDerivInternal)
!> n    = (nRegA,nRegB,nRegC,nRegD,1)
!> st   = (startA,startB,startC,startD,iderivX)
!> se   = (1,1,1,1,iderivY)
!> a    = 1E0_realk
!> b    = 0E0_realk
!> order= (/3,4,1,2,5/)
!>
SUBROUTINE tt_axpby_elms_subblock(tt,elms,ndim,ne,n,st,se,a,b,order,single_AO,single1,single2)
implicit none
TYPE(TT_TYPE),intent(INOUT) :: tt
real(realk),pointer         :: elms(:)
integer,intent(IN)          :: ndim
integer,intent(IN)          :: ne(ndim)
integer,intent(IN),target   :: n(ndim)
integer,intent(IN),target   :: st(ndim)
integer,intent(IN),target   :: se(ndim)
integer,intent(IN)          :: order(ndim)
integer,intent(IN),optional :: single_AO,single1,single2
real(realk),intent(IN)      :: a,b
!
integer :: nelms,i,ind(max_AOdims),nt(max_AOdims)
logical :: single,specific
integer :: nn(max_AOdims),s1(max_AOdims),s2(max_AOdims)
!
! Consistency testing start
#if TT_consistency
IF (tt%elms_status.EQ.elms_status_unassigned) &
     &call lsquit('Error in tt_axpby_elms_subblock: programming error: tt elmements unassigned',-1)
IF (.NOT.associated(elms)) call lsquit('Error in tt_axpby_elms_subblock: elms not assigned',-1)
!IF (nelms.NE.size(elms)) call lsquit('Error in tt_axpby_elms_subblock: programming error: nelms.ne.size(elms)',-1)
IF (present(single_AO)) THEN
  IF (.NOT.present(single1)) &
     & call lsquit('Error in tt_axpby_elms_subblock: single_AO but no single1',-1)
  IF ((single_AO.LE.0).OR.(single_AO.GT.ndim)) &
     & call lsquit('Error in tt_axpby_elms_subblock: single_AO outside allowed range',-1)
  IF ((single1.LE.0).OR.(single1.GT.tt%AO_info(single_AO)%p%norb)) &
     & call lsquit('Error in tt_axpby_elms_subblock: single1 outside allowed range',-1)
  IF (present(single2)) THEN
    IF ((single2.LE.0).OR.(single2.GT.ne(single_AO))) &
     & call lsquit('Error in tt_axpby_elms_subblock: single2 outside allowed range',-1)
  ENDIF
ENDIF

DO i=1,ndim
  single = .FALSE.
  IF (present(single_AO)) THEN
    IF (single_AO.EQ.i) single = .TRUE.
  ENDIF
  if (st(i).LE.0) call lsquit('Error in tt_axpby_elms_subblock: programming error: st.le.0',-1)
  if (se(i).LE.0) call lsquit('Error in tt_axpby_elms_subblock: programming error: se.le.0',-1)
  IF (.not.single) THEN
    if (n(i)+st(i)-1.GT.tt%AO_info(i)%p%norb) &
     &  call lsquit('Error in tt_axpby_elms_subblock: programming error: outside tt bounds',-1)
    if (n(order(i))+se(i)-1.GT.ne(i)) &
     &  call lsquit('Error in tt_axpby_elms_subblock: programming error: outside elms bounds',-1)
  ENDIF
ENDDO
#endif
! Consistency testing end

!Set up dimension of tt_elms
DO i=1,ndim
  nt(i) = tt%AO_info(i)%p%norb
ENDDO

nn(1:ndim) = n(:)
s1(1:ndim) = st(:)
s2(1:ndim) = se(:)

single = present(single_AO)
IF (single) THEN
  nn(single_AO) = 1
  s1(single_AO) = single1
  s2(order(single_AO)) = single2
ENDIF

specific = .FALSE.
IF (ndim.EQ.1) THEN
  specific = tt_axpby_elms_subblock_1(tt%elms,elms,nn,nt,s1,ne,s2,a,order)
ELSE IF (ndim.EQ.2) THEN
  specific = tt_axpby_elms_subblock_2(tt%elms,elms,nn,nt,s1,ne,s2,a,order)
ELSE IF (ndim.EQ.3) THEN
  specific = tt_axpby_elms_subblock_3(tt%elms,elms,nn,nt,s1,ne,s2,a,order)
ELSE IF (ndim.EQ.4) THEN
  specific = tt_axpby_elms_subblock_4(tt%elms,elms,nn,nt,s1,ne,s2,a,order)
ELSE IF (ndim.EQ.5) THEN
  specific = tt_axpby_elms_subblock_5(tt%elms,elms,nn,nt,s1,ne,s2,a,order)
ELSE IF (ndim.EQ.6) THEN
  specific = tt_axpby_elms_subblock_6(tt%elms,elms,nn,nt,s1,ne,s2,a,order)
ENDIF

! Generic routine. It is slow and should be avoided. Thus a warning is printed
! each time it is called, and special cases like the two above should be added
IF (.not.specific) THEN
  write(*,*) 'WARNING: slow tt_axpby_tt_subblock, order=',order
  call tt_axpby_elms_subblock_loop(tt%elms,elms,ndim,n,nt,st,ne,se,ndim,ind,a,b,order,single_AO,single1,single2)
ENDIF

END SUBROUTINE tt_axpby_elms_subblock


!> Contracts t1 with t2 to construct output o
!> 
!> \param o Output tensor
!> \param io Output contraction indeces
!> \param so Start index of output block
!> \param no The number of elements in output block
!> \param t1 Tensor 1
!> \param i1 Tensor 1 contraction indeces
!> \param s1 Start index of t1 block
!> \param n1 The number of elements in t1 block
!> \param t2 Tensor 2
!> \param i2 Tensor 2 contraction indeces
!> \param s2 Start index of t2 block
!> \param n2 The number of elements in t2 block
!> \param fac Contraction factor
!> \param tt_sb The type of sub-block selection (from parameter list tt_sb_XXX)
!> \param iprint Print level
!> \param iunit Printing output unit
!>
!> example: Coulomb type contraction
!> 
!> io = (/ 1,2,tt_geo,tt_oper,6 /)      !Coulomb matrix for density matrix (6)
!> i1 = (/ 1,2,3,4,tt_geo,tt_oper /)    !Integrals
!> i2 = (/ 3,4,6 /)        !Density matrices
!> 
SUBROUTINE tt_contract_subblock(o,io,t1,i1,t2,i2,fac,iunit,iprint,tt_sb,so,no,s1,n1,s2,n2)
implicit none
TYPE(TT_TYPE),intent(INOUT),target :: o
TYPE(TT_TYPE),intent(IN),target    :: t1,t2
Integer,intent(IN)          :: io(o%ndim),i1(t1%ndim),i2(t2%ndim)
Integer,intent(IN),optional :: so(o%ndim),s1(t1%ndim),s2(t2%ndim)
Integer,intent(IN),optional :: no(o%ndim),n1(t1%ndim),n2(t2%ndim)
Integer,intent(IN)          :: iunit,iprint
Integer,intent(IN),optional :: tt_sb
real(realk),intent(IN)      :: fac
!
Logical               :: fullo,full1,full2
TYPE(TT_TYPE),pointer :: p0,p1,p2
Integer               :: tt_sb_opt
integer               :: start(max_AOdims),i

tt_sb_opt = tt_sb_orbital
IF (present(tt_sb)) tt_sb_opt = tt_sb

fullo = tt_full_sub_consistency(o,p0,io,so,no,.FALSE.,tt_sb_opt)
full1 = tt_full_sub_consistency(t1,p1,i1,s1,n1,.TRUE.,tt_sb_opt)
full2 = tt_full_sub_consistency(t2,p2,i2,s2,n2,.TRUE.,tt_sb_opt)

call tt_contract_full(p0,io,p1,i1,p2,i2,fac,iunit,iprint)

IF (.not.full2) THEN
  call tt_free(p2)
  deallocate(p2)
ENDIF
IF (.not.full1) THEN
  call tt_free(p1)
  deallocate(p1)
ENDIF
IF (.not.fullo) THEN
  !Add subblock back into the full tensor
  start(1:o%ndim) = so(:)
  DO i=1,o%ndim
    IF (so(i).EQ.0) start(i) = 1
  ENDDO
  call tt_axpby(o,start,p0,1E0_realk,1E0_realk,tt_sb_opt)
  call tt_free(p0)
  deallocate(p0)
ENDIF

CONTAINS
  LOGICAL FUNCTION tt_full_sub_consistency(t,p,i,s,n,extract,tt_sb)
  implicit none
  TYPE(TT_TYPE),target,intent(IN)     :: t
  TYPE(TT_TYPE),pointer,intent(INOUT) :: p
  Integer,intent(IN)                  :: tt_sb,i(t%ndim)
  Logical,intent(IN)                  :: extract
  Integer,intent(IN),optional         :: s(t%ndim),n(t%ndim)
  !

  IF (present(s)) THEN
    call tt_index_consistency(t,i,s,n,tt_sb)
    tt_full_sub_consistency = tt_full_subblock(t,p,s,n,extract,tt_sb)
  ELSE
    tt_full_sub_consistency = .TRUE.
    p => t
  ENDIF
  END FUNCTION tt_full_sub_consistency
    
  SUBROUTINE tt_index_consistency(tt,ind,start,num,tt_sb)
  implicit none
  TYPE(TT_TYPE)    :: tt
  Integer          :: ind(tt%ndim),start(tt%ndim),tt_sb
  Integer,optional :: num(tt%ndim)
  !
  integer :: i,j,s,n
  logical :: full
  !
  DO i=1,tt%ndim
    DO j=i+1,tt%ndim
     IF (ind(i).EQ.ind(j)) THEN
      write(*,*) 'Error in tt_contract_subblock: index should have different contraction indeces, ind=',ind
      call lsquit('Error in tt_contract_subblock: index1 ndexshould have different contraction indeces',-1)
     ENDIF
    ENDDO
  ENDDO
  DO i=1,tt%ndim
    IF (start(i).LT.0) THEN
       write(*,*) 'Error in tt_contract_subblock: start cannot be negative, start(',i,')=',start(i)
       call lsquit('Error in tt_contract_subblock: start cannot be negative',-1)
    ENDIF
  ENDDO
  DO i=1,tt%ndim
    full = .FALSE.
    IF (start(i).EQ.0) THEN
      full = .TRUE.
      start(i) = 1
    ENDIF
    select case(tt_sb)
    CASE(tt_sb_orbital)
      s = start(i)
      n = 1
      IF (present(num)) n=num(i)
      IF (full) n = tt%ao_info(i)%p%norb
    case(tt_sb_batch)
      IF (tt%AO_info(i)%p%nAngmom_max.GT.1) &
    &  call lsquit('Error in tt_contract_subblock: familiy basis sets not yet implemented',-1)
      s = tt%ao_info(i)%p%batch_start_orb(start(i),1)
      n = tt%ao_info(i)%p%batch_num_orb(start(i),1)
      IF (present(num)) THEN
        n=0
        DO j=1,num(i)
          n = n + tt%ao_info(i)%p%batch_num_orb(start(i)+j-1,1)
        ENDDO
      ENDIF
      IF (full) n = tt%ao_info(i)%p%nbatches
    CASE(tt_sb_atom)
      s = tt%ao_info(i)%p%atom_start_orb(start(i))
      n = tt%ao_info(i)%p%atom_num_orb(start(i))
      IF (present(num)) THEN
        n=0
        DO j=1,num(i)
          n = n + tt%ao_info(i)%p%atom_num_orb(start(i)+j-1)
        ENDDO
      ENDIF
      IF (full) n = tt%ao_info(i)%p%natoms
    CASE DEFAULT
      call lsquit('Error in tt_contract_subblock: unknown tt_sb case',-1)
    END SELECT
    IF (s+n-1.GT.tt%ao_info(i)%p%norb) THEN
       write(*,*) 'Error in tt_contract_subblock: dimension out of bounds for i=',i,': ',&
     &            start(i)+num(i)-1,' > ',tt%ao_info(i)%p%norb
       call lsquit('Error in tt_contract_subblock: dimension out of bounds',-1)
    ENDIF
  ENDDO
  END SUBROUTINE tt_index_consistency

  LOGICAL FUNCTION tt_full_subblock(t,p,s,n,extract,tt_sb)
  implicit none
  TYPE(TT_TYPE),target,intent(IN)     :: t
  TYPE(TT_TYPE),pointer,intent(INOUT) :: p
  Integer,intent(IN)                  :: s(t%ndim),tt_sb
  Logical,intent(IN)                  :: extract
  Integer,intent(IN),optional         :: n(t%ndim)
  !
  Logical :: full,fullAO
  Integer :: i,j,start(t%ndim)
  Integer :: norb(t%ndim),nopt(t%ndim)
  
  nopt(:) = 1
  start(:) = s(:)
  IF (present(n)) nopt(:) = n(:)
  full = .TRUE.
  DO i=1,t%ndim
    fullAO = .FALSE.
    IF (s(i).EQ.0) THEN
      fullAO = .TRUE.
      start(i) = 1
    ENDIF
    IF (start(i).NE.1) THEN
      full = .FALSE.
      EXIT
    ENDIF
    SELECT CASE(tt_sb)
    CASE (tt_sb_orbital)
      IF (fullAO) THEN
        nopt(i) = t%AO_info(i)%p%norb
      ELSE IF (nopt(i).NE.t%AO_info(i)%p%norb) THEN
        full = .FALSE.
        EXIT
      ENDIF
    CASE (tt_sb_batch)
      IF (fullAO) THEN
        nopt(i) = t%AO_info(i)%p%nbatches
      ELSE IF (nopt(i).NE.t%AO_info(i)%p%nbatches) THEN
         full = .FALSE.
        EXIT
      ENDIF
    CASE (tt_sb_atom)
      IF (fullAO) THEN
        nopt(i) = t%AO_info(i)%p%natoms
      ELSE IF (nopt(i).NE.t%AO_info(i)%p%natoms) THEN
         full = .FALSE.
        EXIT
      ENDIF
    CASE DEFAULT
      call lsquit('Error in tt_full_subblock: unknown tt_sb case',-1)
    END SELECT
  ENDDO
  
  IF (full) THEN
    p => t
  ELSE
    allocate(p)
    SELECT CASE(tt_sb)
    CASE (tt_sb_orbital)
      norb(:) = nopt(:)
    CASE (tt_sb_batch)
      norb(:) = 0
      DO i=1,t%ndim
        IF (t%AO_info(i)%p%nAngmom_max.GT.1) &
     &   CALL lsquit('Error in tt_full_subblock: family basis sets not yet implemented',-1)
        DO j=start(i),start(i)+nopt(i)-1
          norb(i) = norb(i) + t%ao_info(i)%p%batch_num_orb(j,1)
        ENDDO
      ENDDO
    CASE (tt_sb_atom)
      norb(:) = 0
      DO i=1,t%ndim
        DO j=start(i),start(i)+nopt(i)-1
          norb(i) = norb(i) + t%ao_info(i)%p%atom_num_orb(j)
        ENDDO
      ENDDO
    CASE DEFAULT
      call lsquit('Error in tt_full_subblock: unknown tt_sb case',-1)
    END SELECT
    call tt_init(p,norb,t%ndim)
    call tt_allocate_elms(p)
    call tt_zero(p)
    IF (extract) call tt_axpby(p,t,start,1E0_realk,0E0_realk,tt_sb)
  ENDIF
  tt_full_subblock = full
  END FUNCTION tt_full_subblock
END SUBROUTINE tt_contract_subblock

!> Contracts t1 with t2 to construct output o
!> 
!> \param o Output tensor
!> \param io Output contraction indeces
!> \param t1 Tensor 1
!> \param i1 Tensor 1 contraction indeces
!> \param t2 Tensor 2
!> \param i2 Tensor 2 contraction indeces
!> \param fac Contraction factor
!> \param iunit Printing output unit
!> \param iprint Print level
!>
!> o = o + fac * ( t1 * t2 )
!>
!> example: Coulomb type contraction
!> 
!> io = (/ 1,2,5,6 /)      !Coulomb matrix for density matrix (6)
!> i1 = (/ 1,2,3,4,5 /)    !Integrals
!> i2 = (/ 3,4,6 /)        !Density matrices
!> 
SUBROUTINE tt_contract_full(o,io,t1,i1,t2,i2,fac,iunit,iprint)
implicit none
TYPE(TT_TYPE),intent(INOUT) :: o
TYPE(TT_TYPE),intent(IN)    :: t1,t2
Integer,intent(IN)          :: io(o%ndim),i1(t1%ndim),i2(t2%ndim),iunit,iprint
real(realk),intent(IN)      :: fac
!
Integer         :: i,j,k,nShared,nContract,nOut,iAO,no(o%ndim),n1(t1%ndim),n2(t2%ndim)
Integer,pointer :: order(:,:),n(:),ind(:)
Logical         :: used1(t1%ndim),used2(t2%ndim),specific

Character(len=10) :: c1,c2,c3
Character(len=38) :: nn

!Extract sizes
DO i=1,o%ndim
  no(i) = o%AO_info(i)%p%norb
ENDDO
DO i=1,t1%ndim
  n1(i) = t1%AO_info(i)%p%norb
ENDDO
DO i=1,t2%ndim
  n2(i) = t2%AO_info(i)%p%norb
ENDDO

!Count the shared indeces, and check that only indeces are not shared
nshared = 0
DO i=1,t1%ndim
  DO j=1,t2%ndim
    IF (i2(j).EQ.i1(i)) THEN
      nshared=nshared+1
    ENDIF
  ENDDO
ENDDO

nOut      = t1%ndim+t2%ndim-2*nShared
nContract = t1%ndim+t2%ndim-nShared

IF(nOut.NE.o%ndim) CALL LSQUIT('Programming error: tt_contract_full called incorrectly nOut.NE.o%ndim',-1)

!Set up loop order, reverse output first, then free summations (reverse for t1). For the example above:
!
! io = (1,2,5,6  )
! i1 = (1,2,3,4,5)
! i2 = (3,4,6    )
!
! There are 4 output dimensions and 2 free contraction summations:
!
! order = 4 0 3
!         3 5 0
!         2 2 0
!         1 1 0
!         0 4 2
!         0 3 1
!
call mem_alloc(order,nContract,3)
call mem_alloc(n,nContract)
call mem_alloc(ind,nContract)
used1(:)   = .FALSE.
used2(:)   = .FALSE.
order(:,:) = 0
DO i=1,nOut
  iAO = nOut-i+1 !Reversed output AO index
  order(i,1) = iAO
  n(i)       = o%AO_info(iAO)%p%norb
  DO j=1,t1%ndim
    IF (io(iAO).EQ.i1(j)) THEN
      order(i,2) = j
      used1(j) = .TRUE.
      IF(n(i).NE.t1%AO_info(j)%p%norb) THEN
        write(iunit,'(A)') 'Error in tt_contract_full: Mismatching dimensions o1,t1'
        write(iunit,'(A,9I5)') 'i',i
        write(iunit,'(A,9I5)') 'j',j
        write(iunit,'(A,9I5)') 'n',n
        write(iunit,'(A,9I5)') 'io',io
        write(iunit,'(A,9I5)') 'i1',i1
        write(iunit,'(A,9I5)') 'o dim',(o%AO_info(k)%p%norb,k=1,o%ndim)
        write(iunit,'(A,9I5)') 't1 dim',(t1%AO_info(k)%p%norb,k=1,t1%ndim)
        CALL LSQUIT('Error in tt_contract_full: Mismatching dimensions o,t1',-1)
      ENDIF
    ENDIF
  ENDDO
  DO j=1,t2%ndim
    IF (io(iAO).EQ.i2(j)) THEN
      order(i,3) = j
      used2(j) = .TRUE.
      IF(n(i).NE.t2%AO_info(j)%p%norb) THEN
        write(iunit,'(A)') 'Error in tt_contract_full: Mismatching dimensions o,t2'
        write(iunit,'(A,9I5)') 'o dim',(o%AO_info(k)%p%norb,k=1,o%ndim)
        write(iunit,'(A,9I5)') 't2 dim',(t2%AO_info(k)%p%norb,k=1,t2%ndim)
        CALL LSQUIT('Error in tt_contract_full: Mismatching dimensions o,t2',-1)
      ENDIF
    ENDIF
  ENDDO
ENDDO
i=nOut+1
DO j=t1%ndim,1,-1
  IF (used1(j)) CYCLE
  order(i,2) = j
  used1(j)   = .TRUE.
  n(i)       = t1%AO_info(j)%p%norb
  DO k=t2%ndim,1,-1
    IF (used2(k)) CYCLE
    IF (i2(k).EQ.i1(j)) THEN
      order(i,3) = k
      used2(k) = .TRUE.
      IF(n(i).NE.t2%AO_info(k)%p%norb) THEN
        write(iunit,'(A)') 'Error in tt_contract_full: Mismatching dimensions t1,t2'
        write(iunit,'(A,9I5)') 'nContract,nOut,nShared',nContract,nOut,nShared
        write(iunit,'(A,9I5)') 'io',io
        write(iunit,'(A,9I5)') 'i1',i1
        write(iunit,'(A,9I5)') 'i2',i2
        write(iunit,'(A,9I5)') 'i,j,k',i,j,k
        write(iunit,'(A,9I5)') 'n',n,size(n)
        write(iunit,'(A,9I5)') 't1 dim',(t1%AO_info(i)%p%norb,i=1,t1%ndim)
        write(iunit,'(A,9I5)') 't2 dim',(t2%AO_info(i)%p%norb,i=1,t2%ndim)
        DO i=1,nOut+1
          write(iunit,*) 'order',order(i,:),n(i)
        ENDDO
        CALL LSQUIT('Error in tt_contract_full: Mismatching dimensions t1,t2',-1)
      ENDIF
      EXIT
    ENDIF
  ENDDO
  i=i+1
ENDDO

IF (iprint.GE.5) THEN
  write(iunit,'(A)') '* Output from tt_contract_full'
  write(iunit,'(3X,A)') 'Input contraction indeces:'
  write(iunit,'(9X,A,9I5)') 'io =',io(:)
  write(iunit,'(9X,A,9I5)') 'i1 =',i1(:)
  write(iunit,'(9X,A,9I5)') 'i2 =',i2(:)
  write(iunit,'(3X,A)') 'Contraction order and dimensions:'
  write(iunit,'(5X,A)') 'order    o   t1   t2    n'
  DO i=1,nContract
    write(iunit,'(5X,5I5)') i,order(i,:),n(i)
  ENDDO
ENDIF

specific = .FALSE.
IF (o%ndim.EQ.5 .AND. t1%ndim.EQ.6 .AND. t2%ndim.EQ.1) THEN
  specific = tt_contract_5_6_1(o%elms,no,t1%elms,n1,t2%elms,n2,fac,n,order)
ELSE IF (o%ndim.EQ.5 .AND. t1%ndim.EQ.6 .AND. t2%ndim.EQ.3) THEN
  specific = tt_contract_5_6_3(o%elms,no,t1%elms,n1,t2%elms,n2,fac,n,order)
ELSE IF (o%ndim.EQ.4 .AND. t1%ndim.EQ.6 .AND. t2%ndim.EQ.2) THEN
  specific = tt_contract_4_6_2(o%elms,no,t1%elms,n1,t2%elms,n2,fac,n,order)
ELSE IF (o%ndim.EQ.4 .AND. t1%ndim.EQ.5 .AND. t2%ndim.EQ.3) THEN
  specific = tt_contract_4_5_3(o%elms,no,t1%elms,n1,t2%elms,n2,fac,n,order)
ELSEIF (o%ndim.EQ.4 .AND. t1%ndim.EQ.5 .AND. t2%ndim.EQ.1) THEN
  specific = tt_contract_4_5_1(o%elms,no,t1%elms,n1,t2%elms,n2,fac,n,order)
ELSEIF (o%ndim.EQ.3 .AND. t1%ndim.EQ.4 .AND. t2%ndim.EQ.3) THEN
  specific = tt_contract_3_4_3(o%elms,no,t1%elms,n1,t2%elms,n2,fac,n,order)
ELSEIF (o%ndim.EQ.3 .AND. t1%ndim.EQ.4 .AND. t2%ndim.EQ.1) THEN
  specific = tt_contract_3_4_1(o%elms,no,t1%elms,n1,t2%elms,n2,fac,n,order)
ENDIF 

IF (.NOT.specific) THEN
  !*** GENERAL CASE
  !* 
  !* Should be avoided by adding similar contraction routines as tt_contract_4_5_3
  !* above. Thus warnings are printed with the given order to specify which types
  !* of contractions need to be added. See tt_contract_4_5_3 and subroutine calls
  !* within for examples
  !* 
  write(c1,'(9I1,X)') (order(i,1),i=1,nContract)
  write(c2,'(9I1,X)') (order(i,2),i=1,nContract)
  write(c3,'(9I1,X)') (order(i,3),i=1,nContract)
  write(nn,'(I3,2I8,6I3,X)') (n(i),i=1,nContract)
  
  write(*,*) 'WARNING: slow tt_contract_full_loop ',nn,c1,c2,c3

  call tt_contract_full_loop(o%elms,o%nelms,o%ndim,t1%elms,t1%nelms,t1%ndim,t2%elms,t2%nelms,t2%ndim,&
       &                     fac,order,n,ind,1,nContract)
ENDIF
    
call mem_dealloc(ind)
call mem_dealloc(n)
call mem_dealloc(order)

END SUBROUTINE tt_contract_full

!> Emulate innermost integral contraction from full integral tensor
!> \param   tI      Full intregral tensor
!> tt_cont  tt_cont Integral contraction rules
!> tt_cont  orderPQ Specifies integral order (ab|cd)^x (true) or (cd|ab)^x (false)
!> iunit    print unit
!> iprint   print level
SUBROUTINE tt_emulate_batchwise_4eri_contraction(tI,tt_cont,orderPQ,iunit,iprint)
implicit none
TYPE(TT_TYPE),intent(IN)           :: tI
TYPE(TT_CONTRACTION),intent(INOUT) :: tt_cont
Integer,intent(IN)                 :: iunit,iprint
Logical,intent(IN)                 :: orderPQ
!
real(realk),pointer :: integralsABCD(:)
type(TT_TYPE)       :: ABCD
integer             :: i,j,k,l,m,nBatches,nInternal,order(6),batches(6),AObatch(4),permuteOrder(4),nOdd,nEven
logical             :: permuteP,permuteQ,permutePQ
integer,pointer     :: idxOdd(:),idxEven(:)
real(realk),pointer :: facOdd(:),facEven(:)
integer             :: iI(6),ord(6)
integer,pointer     :: sI(:)
!
nBatches = tI%AO_info(1)%p%nBatches
DO i=2,4
  IF (nBatches.NE.tI%AO_info(i)%p%nBatches) CALL lsquit('Programming error tt_emulate_batchwise_4eri_contraction: nBatches',-1)
ENDDO

IF (orderPQ) THEN
  order = (/1,2,3,4,5,6/)        
ELSE
  order = (/3,4,1,2,5,6/)
ENDIF

nInternal = tI%AO_info(5)%p%norb
nOdd  = (nInternal+1)/2 !1 and 2 gives 1, 3 and 4 gives 2, etc
nEven = nInternal/2     !1 gives 0, 2 and 3 gives 1, etc
call mem_alloc(idxOdd,nOdd)
call mem_alloc(idxEven,nEven)
call mem_alloc(facOdd,nOdd)
call mem_alloc(facEven,nEven)
DO i=1,nOdd
  idxOdd(i) = 2*i-1
ENDDO
DO i=1,nEven
  idxEven(i) = 2*i
ENDDO
facOdd(:) = 1E0_realk
facEven(:) = 1E0_realk

DO l=1,nBatches
 DO k=l,nBatches
   permuteQ  = l.NE.k
    DO j=l,nBatches
      DO i=j,nBatches
        permuteP  = i.NE.j
        permutePQ = (i.NE.k).OR.(j.NE.l)
        IF ((j.EQ.l).AND.(i.LT.k)) CYCLE

        AObatch = (/i,j,k,l/)
        call tt_init(ABCD,tI,AObatch,order=order,reduced_AO=5,norb_reduced=nEven)
        call tt_allocate_elms(ABCD)
        call tt_zero(ABCD)

        iI (1:4) = order(1:4)
        iI (5)   = tt_geo
        iI (6)   = tt_oper
        sI => tt_get_start_batch(iI,AObatch,6)
        sI(5)    = 1
        sI(6)    = 1

        ord = order(1:6)
        ord(6) = tt_oper

        !EVEN ndim5
        DO m=1,nEven
           call tt_axpby(ABCD,tI,sI,1E0_realk,0E0_realk,tt_sb_batch,order,single_AO=5,single1=m,single2=idxEven(m))
        ENDDO
        integralsABCD => ABCD%elms
        call tt_contract_integrals(integralsABCD,ord,AObatch,tt_cont,permuteP,permuteQ,permutePQ,&
     &                             nEven,idxEven,facEven,iunit,iprint)
        call tt_free(ABCD)

        !ODD ndim5
        call tt_init(ABCD,tI,sI,order=order,reduced_AO=5,norb_reduced=nOdd)
        call tt_allocate_elms(ABCD)
        call tt_zero(ABCD)
        DO m=1,nOdd
           call tt_axpby(ABCD,tI,sI,1E0_realk,0E0_realk,tt_sb_batch,order,single_AO=5,single1=m,single2=idxOdd(m))
        ENDDO
        integralsABCD => ABCD%elms
        call tt_contract_integrals(integralsABCD,ord,AObatch,tt_cont,permuteP,permuteQ,permutePQ,&
     &                             nOdd,idxOdd,facOdd,iunit,iprint)
        call tt_free(ABCD)
        call mem_dealloc(sI)

      ENDDO
    ENDDO
  ENDDO
ENDDO
call mem_dealloc(facOdd)
call mem_dealloc(facEven)
call mem_dealloc(idxOdd)
call mem_dealloc(idxEven)
CONTAINS
  FUNCTION tt_get_batch_order(order,AObatch)
  implicit none
  Integer,intent(IN) :: order(6),AObatch(4)
  Integer            :: tt_get_batch_order(6)
  !
  integer :: i
  DO i=1,4
    tt_get_batch_order(i) = AObatch(order(i))
  ENDDO
  tt_get_batch_order(5) = 1
  tt_get_batch_order(6) = 1
  END FUNCTION tt_get_batch_order
END SUBROUTINE tt_emulate_batchwise_4eri_contraction

!> Contract integrals with (any number of) tensors according to tt_cont rules (explicit integrals are possible
!> adding an "empty" rule)
!> 
!> \param integralsABCD Derivative integrals (12|34)^5, for order 1-5
!> \param order         The integral order, eg. (3,4,1,2,5) means (34|12)^5
!> \param batches       The AO batches corresponding of the current ERI integrals, for AO indeces order (1,2,3,4,5)
!> \param tt_cont       The tt contraction rules (and the corresponding outputs)
!> \param permuteP      Specifies that AO 1 and 2 should be permuted
!> \param permuteQ      Specifies that AO 3 and 4 should be permuted
!> \param permutePQ     Specifies that OD 12 and 23 should be permuted
!> \param nInternal     The internal number of ndim5 entries
!> \param idxGlobal     The global ndim5 entry (joint entry for integral derivatives/operator component)
!> \param facGlobal     The factor associated with the ndim5 entry
!> \param tt_cont       orderPQ Specifies integral order (ab|cd)^x (true) or (cd|ab)^x (false)
!> \param iunit         print unit
!> \param iprint        print level
SUBROUTINE tt_contract_integrals(integralsABCD,order,batches,tt_cont,permuteP,permuteQ,permutePQ,&
     &                           nInternal,idxGlobal,facGlobal,iunit,iprint)
implicit none
real(realk),pointer                :: integralsABCD(:)
type(TT_CONTRACTION),intent(INOUT) :: tt_cont
Integer,intent(IN)                 :: order(6),batches(4),nInternal,idxGlobal(nInternal),iunit,iprint
real(realk),intent(IN)             :: facGlobal(nInternal)  
Logical,intent(IN)                 :: permuteP,permuteQ,permutePQ
!
TYPE(TT_TYPE) :: ABCD
Integer       :: iRule,iOut,nPermuteP,nPermuteQ,nPermutePQ,iP,iQ,iPQ,permuteOrder(4),ord(6)

ord(:) = order(:)
ord(6) = 6
call tt_init_batch_subblock(ABCD,tt_cont%ABCD,batches,order=ord,reduced_AO=tt_geo,norb_reduced=nInternal)
call tt_assign(ABCD,integralsABCD)

nPermuteP = 1
IF (permuteP) nPermuteP=2
nPermuteQ = 1
IF (permuteQ) nPermuteQ=2
nPermutePQ = 1
IF (permutePQ) nPermutePQ=2

IF (iprint.GT.5) THEN
  write(iunit,*) '* Output from tt_contract_integrals'
  write(iunit,*) ' - batches ',batches
  write(iunit,*) ' - order   ',order
  write(iunit,*) ' - permutes',permuteP,permuteQ,permutePQ
ENDIF
!Permutations are handled by swapping indeces of the integral (ab|cd)^x. Default for orderPQ is (12|34)^tt_geo
!P-permutation can be handled by (21|34)^tt_geo, so that contraction with D_24 gives two contributions:
!
!   - the unpermuted K_13 = sum_24 (12|34)^tt_geo D_24
!   - the permuted   K_13 = sum_24  (21|34)^tt_geo D_24
!
!   For full permutation it generates the sequence:
!     1234, 1243, 2143, 2134, 3412, 4312, 4321, 3421
DO iPQ=1,nPermutePQ
 permuteOrder = (/1,2,3,4/)
 IF (iPQ.EQ.2) call tt_permute2(permuteOrder,(/1,2/),(/3,4/))
 DO iP=1,nPermuteP
  IF (iP.EQ.2) call tt_permute1(permuteOrder,1,2)
  DO iQ=1,nPermuteQ
   IF (iQ.EQ.2) call tt_permute1(permuteOrder,3,4)
   DO iRule=1,tt_cont%nRules !Loop over rules, each of wich can consist of zero or more contractions
    iOut = iRule
    IF (tt_cont%add) iOut=1
    IF (iprint.GT.10) THEN
      write(iunit,*) '   > iPermute and iRule',iP,iQ,iPQ,iRule
    ENDIF
    call tt_contract_integrals_rule(tt_cont%Output(iOut)%p,tt_cont%order(iOut)%p,ABCD,tt_cont%tt_rule(iRule),&
       &                            batches,order,permuteOrder,nInternal,idxGlobal,facGlobal,iunit,iprint)
   ENDDO
  ENDDO
 ENDDO
ENDDO

call tt_free(ABCD)

CONTAINS
  !> \brief Make contraction according to rule
  !> \param o            Output tensor
  !> \param outorder     The order the output should appear in
  !> \param tt_rule      The contraction (or no contraction) rule
  !> \param ABCD         The integrals to contract with
  !> \param batches      The list of batches, in order according to the order of ABCD
  !> \param order        The ordering of the integrals ABCD
  !> \param permute1234  Permutation: (/1,2,3,4/) means no permutation, (/4,3,1,2/) means permutePQ followed by permuteQ
  !> \param nInternal    Number of internal (integral derivative/operator) components to contract for
  !> \param idxGlobal    The global index for each internal index, i.e. one o index for each ABCD internal index
  !> \param facGlobal    An additive factor for each global index
  !> \param iunit        Print unit
  !> \param iprint       Integer print level (>0 for printout, the higher the more detailed)
  !> 
  !> Makes the contraction(s) over the given batch-tuple of ABCD according to the rule
  !>
  !> example
  !>   - o has dimension (N,N,X,Y) and outorder is (3,2,tt_geo,6), with N=12, X=12 and Y=3
  !>   - ABCD has dimension (n,m,j,l,x) with order (3,4,1,2,tt_geo)
  !>   - batches is a tuple of batches (5,4,3,2,1), indicating which batches are represented in the 
  !>     ABCD integral tensor. The batch order is given by the Mulliken notation indeces (12|34)^tt_geo,
  !>     so in this example it's batch number tt_geo for AO 1, batch number 4 of AO 2, etc.
  !>   - nInternal = 3, with idxGlobal = (1,3,tt_geo) and facGlobal = (2E0, 1E0, 3E0)
  !>   - in the rule, we have the contraction with one tensor t1 over indeces (1,4,6)
  !> 
  !> we thus need to make the contraction for the given batch-tuple
  !>
  !> loop iInternal
  !>   o(3,2,idxGlobal(iInternal),6) = facGlobal(iInternal) * ABCD(3,4,1,2,iInternal) * t1(1,4,tt_geo)
  !>
  !> with index 6 running over the full dimension Y, index X as given by the loop, and the integral AO 
  !> indeces 1-4 running only over the orbitals in the respective batches
  !>
  !> With permute1234=(4,3,1,2) and the above example would instead do the following contraction
  !>
  !> loop iInternal
  !>   o(1,3,idxGlobal(iInternal),6) = facGlobal(iInternal) * ABCD(1,2,4,3,iInternal) * t1(4,2,tt_geo)
  !>
  !> thereby exploiting the permutational symmetry of the integrals (ab|cd) = (dc|ab)
  !>
  SUBROUTINE tt_contract_integrals_rule(o,outorder,ABCD,tt_rule,batches,ABCDorder,permuteOrder,&
     &                                  nInternal,idxGlobal,facGlobal,iunit,iprint)
  implicit none
  TYPE(TT_TYPE),pointer           :: o
  TYPE(TT_TYPE),intent(IN),target :: ABCD
  integer,intent(IN),target       :: outorder(o%ndim),batches(4),ABCDorder(6),permuteOrder(4)
  integer,intent(IN)              :: nInternal,idxGlobal(nInternal),iunit,iprint
  real(realk),intent(IN)          :: facGlobal(nInternal)
  TYPE(TT_CONT_RULE),intent(IN)   :: tt_rule
  !
  Integer :: axpby_order(max_AOdims)
  Integer,pointer :: is1(:),is2(:),i1(:),i2(:),io(:),iso(:),ord(:),permOutOrder(:)
  Integer         :: idim5,i,j,AObatch(4),nOut,iCont,singleAO
  TYPE(TT_TYPE),pointer :: t1,t2,oo
  real(realk)           :: fac

  nullify(oo)

  axpby_order(1:o%ndim) = 0


  IF (tt_rule%nTensors.EQ.0) THEN !**** Explicit integrals, ie. return full integral tensor - possibly reordered

    oo => ABCD
    io => ABCDorder

  ELSE !**** Contractions, order according to (...((ABCD*t1)*t2)*t3)*...)

    ! In the first contraction t1 is given by the ABCD integrals in fixed order (provided by the integral code)
    t1 => ABCD
    i1 => ABCDorder       !In LSDALTON: default (34|12), reverse (12|34)
    call mem_alloc(is1,6)
    is1 = (/ 0,0,0,0,0,0 /) !Zero means full contraction over the explicit integral block

    DO iCont=1,tt_rule%nTensors

      t2  => tt_rule%tt_cont(iCont)%TT
      ! Replace AOs 1-4 according to current permutation
      i2  => get_permuted_order(tt_rule%tt_cont(iCont)%indeces,permuteOrder,t2%ndim)
      ! Picks up the start batches for (permuted) AOs 1-4, zero (full contraction) otherwise
      is2 => tt_get_start_batch(i2,batches,t2%ndim)

      ! Set up the contraction result/output: oo and io 
      call tt_init_intermediate_output(oo,io,tt_sb_batch,nOut,t1,t2,i1,i2,is1,is2)

      ! All the intermediate dimensions are condsidered full index (as only the subblock batch tuples are 
      ! included for AOs 1-4)
      call mem_alloc(iso,oo%ndim)
      iso(:) = 0

      !Make contraction for batch tuple and iCont
      call tt_contract(oo,io,t1,i1,t2,i2,1E0_realk,iunit,iprint,tt_sb_batch,so=iso,s1=is1,s2=is2)

      ! Deallocations
      call mem_dealloc(is1)
      call mem_dealloc(is2) ! From tt_get_start_batch above
      call mem_dealloc(i2)  ! From get_permuted_order above
      ! The output is the next t1 (if any)
      IF (iCont.GE.2) call tt_free_intermediate_output(t1,i1)

      !The current output is the next t1
      t1  => oo
      i1  => io
      is1 => iso

    ENDDO
    call mem_dealloc(iso)

  ENDIF!**** End of contractions

  !**** Aftermath
  !*
  !*    Contractions (if any) have been carried out. The job now is to distribute the (contracted) integrals
  !*    in the right order to the output tensor according to outorder. This is easiest done by replacing
  !*    AO indeces in outorder according to the permutation, and then finally match the indeces of the io
  !*    and permuted outorder.
  !*    
  !*    Example: consider the contraction ABCD(3,4,1,2,tt_geo,tt_oper) * t1(2,4,6), with permuteOrder=(4,3,1,2), ie.
  !*             permutePQ and permuteQ
  !*    
  !*    There are two ways to address this. The first involves reordering the integrals, and make the 
  !*    contraction O(1,3,tt_geo,tt_oper,6) = ABCD(1,2,4,3,tt_geo,tt_oper) * t1(2,4,6) the second is to 
  !*    instead reorder the contration indeces O(4,1,tt_geo,tt_oper,6) = ABCD(3,4,1,2,tt_geo,tt_oper) * t1(3,2,6). 
  !*    We go for the second option, ie. replace AOs 1-4 according to the permutation of for and O. Afterwards 
  !*    we need to distribute the (contracted) integrals to the correct block, and note that the order after the 
  !*    contraction does not neccessarily match the permuted output order we want to end up with.
  !*

  ! Replace AOs 1-4 according to current permutation
  permOutOrder => get_permuted_order(outorder,permuteOrder,oo%ndim)
  ! Picks up the start batches for (permuted) AOs 1-4, zero (full contraction) otherwise
  iso          => tt_get_start_batch(permOutOrder,batches,oo%ndim)

  !Pick up the output dimension corresponding derivative index number tt_geo
  singleAO = 0
  DO i=1,o%ndim
    IF (io(i).EQ.tt_geo) singleAO = i
  ENDDO
  IF (singleAO.EQ.0) call lsquit('Error in tt_contract_integrals_rule: dim5 for singleAO not found',-1)

  ! Set up proper axpby order, to reshuffle integrals/contracted integrals to the output tensor. 
  ! For example:
  !
  !   io           = ( 3,4,1,2,tt_geo,tt_oper )    !Default QP ordering
  !   permOutOrder = ( 2,1,3,4,tt_geo,tt_oper )    !mulliken-type output with permuteP=.true.
  !
  ! give
  !
  !   axpby_order     = ( 3,4,2,1,tt_geo,tt_oper )    
  !
  ! Which means index 1 in the output should be taken from index 3 in ABCD, index 2 from 4, 
  ! index 3 from 2, index 4 from 1
  !                                
  DO i=1,oo%ndim
    DO j=1,oo%ndim
      IF (permOutOrder(j).EQ.io(i)) THEN
        axpby_order(i) = j
      ENDIF
    ENDDO
  ENDDO
  call mem_dealloc(permOutOrder)

  ! Loop over the internal derivative components and add the batch-tuple contraction to the corresponsing
  ! global derivative component
  DO idim5=1,nInternal
    !Scale, add and reorder to the correct output format
    fac = tt_rule%fac*facGlobal(idim5)
    call tt_axpby(o,iso,oo,fac,1E0_realk,tt_sb_batch,axpby_order,single_AO=singleAO,single1=idxGlobal(idim5),single2=idim5)
  ENDDO
  IF (tt_rule%nTensors.GE.1) THEN
    call tt_free_intermediate_output(oo,iso)
  ELSE
    call mem_dealloc(iso)
  ENDIF
  IF (tt_rule%nTensors.GE.1) call mem_dealloc(i1)
  
  END SUBROUTINE tt_contract_integrals_rule

  !> Returns the permuted order, where indeces 1-4 have been permuted according to permute
  !> order    Tensor index 
  !> permute  Permutations of AOs 1-4
  !> ndim     The size of order
  !>
  !> Example: order=(1,3,4,5,6), permute=(4,3,1,2)
  !> returns: get_permuted_order=(4,1,2,5,6)
  !> i.e. index 1->4, 3->1, 4->2 and 5,6 unchanged
  FUNCTION get_permuted_order(order,permute,ndim)
  implicit none
  Integer,intent(IN) :: ndim
  Integer,intent(IN) :: order(ndim)
  Integer,intent(IN) :: permute(4)
  !
  Integer,pointer    :: get_permuted_order(:)
  Integer            :: i,oi

  call mem_alloc(get_permuted_order,ndim)
  DO i=1,ndim
    oi = order(i)
    IF ((oi.GE.1).AND.(oi.LE.4)) THEN
      get_permuted_order(i) = permute(oi)
    ELSE
      get_permuted_order(i) = order(i)
    ENDIF
  ENDDO
  END FUNCTION get_permuted_order
  
  
  
END SUBROUTINE tt_contract_integrals

INTEGER FUNCTION get_full_index(i,n,ndim)
implicit none
Integer,intent(IN) :: i(ndim),n(ndim),ndim

Integer :: mult,full,j

full = i(1)
mult = n(1)
DO j=2,ndim
  full = full + (i(j)-1)*mult
  mult = mult*n(j)
ENDDO
get_full_index = full
END FUNCTION get_full_index
  
!> Picks the (start) batch corresponding the indeces i and order
!> i       The indeces (of given tensor), e.g. (3,4,1,2,5)
!> batches The batches for AO 1-4 (in that order)
!> n       The tensor dimension
!
FUNCTION tt_get_start_batch(i,batches,n)
implicit none
Integer,intent(IN) :: n,i(n),batches(4)
Integer,pointer    :: tt_get_start_batch(:)
!
Integer :: j,k

call mem_alloc(tt_get_start_batch,n)

!Defaults to full contraction
tt_get_start_batch(:) = 0 

!Except for regular AO integral index, then pick the correct batch
DO j=1,n
  IF ((i(j).GE.1).AND.(i(j).LE.4)) tt_get_start_batch(j) = batches(i(j))
ENDDO

END FUNCTION tt_get_start_batch
  
!> Permutes one index with another
!> \param o The index array
!> \param i The first index
!> \param j The second index
SUBROUTINE tt_permute1(o,i,j)
implicit none
Integer :: o(4),i,j
!
Integer :: s,ao1,ao2,k

DO k=1,4
  IF (o(k).EQ.i) ao1=k
  IF (o(k).EQ.j) ao2=k
ENDDO
s = o(ao1)
o(ao1) = o(ao2)
o(ao2) = s
END SUBROUTINE tt_permute1

!> Permutes one index pair with another
!> \param o The index array
!> \param i The first index pair
!> \param j The second index pair
SUBROUTINE tt_permute2(o,i,j)
implicit none
Integer :: o(4),i(2),j(2)
!
Integer :: s(2)

s(1) = o(i(1))
s(2) = o(i(2))
o(i(1)) = o(j(1))
o(i(2)) = o(j(2))
o(j(1)) = s(1)
o(j(2)) = s(2)
END SUBROUTINE tt_permute2
  
!> \brief Prints the contraction object
!> \param tt_cont The contraction rule object 
!> \param unit    Specifies the logical unit of the file to print to
!> \param iprint  Print level, the higher the more is printed
SUBROUTINE tt_print_contraction(tt_cont,iunit,iprint)
implicit none
TYPE(TT_CONTRACTION),intent(INOUT) :: tt_cont
INTEGER,intent(IN)                 :: iunit,iprint

integer :: i,j,nOut

nOut = tt_cont%nRules
IF (tt_cont%add) nOut = 1

IF (iprint.GE.1) THEN
  WRITE(iunit,'(A)')      '*** Output of contraction rule object ***'
  WRITE(iunit,'(A,I2)')   '    nRules           = ', tt_cont%nRules
  WRITE(iunit,'(A,L)')    '    add              = ', tt_cont%add
  WRITE(iunit,'(A,10I8)') '    Integral dims    = ', (tt_cont%ABCD%AO_info(i)%p%norb,i=1,tt_cont%ABCD%ndim)
  WRITE(iunit,'(A,10I8)') '    Integral indeces = ', (i,i=1,tt_cont%ABCD%ndim)
  DO j=1,nOut
    WRITE(iunit,'(A,I2)')   ' -- output #'        , j
    WRITE(iunit,'(A,10I8)') '    Output dims      = ', (tt_cont%Output(j)%p%AO_info(i)%p%norb,i=1,tt_cont%Output(j)%p%ndim)
    WRITE(iunit,'(A,10I8)') '    Output indeces   = ', (tt_cont%order(j)%p(i),i=1,tt_cont%Output(j)%p%ndim)
  ENDDO
  DO j=1,tt_cont%nRules
    WRITE(iunit,'(A,I2)')   ' -- rule #'          , j
    call tt_print_rule(tt_cont%tt_rule(j),iunit,iprint)
  ENDDO
ENDIF
END SUBROUTINE tt_print_contraction

!> \brief Prints the contraction object
!> \param tt_rule The contraction rule object 
!> \param iunit   Specifies the logical unit of the file to print to
!> \param iprint  Print level, the higher the more is printed
SUBROUTINE tt_print_rule(tt_rule,iunit,iprint)
implicit none
TYPE(TT_CONT_RULE),intent(INOUT) :: tt_rule
INTEGER,intent(IN)               :: iunit,iprint

Integer :: i,j
logical :: print_elms

IF (iprint.GE.1) THEN
  IF (tt_rule%set) THEN
    WRITE(iunit,'(A,A)')    '    txt      = '       , tt_rule%txt
    WRITE(iunit,'(A,f5.2)') '    fac      ='        , tt_rule%fac
    WRITE(iunit,'(A,I2)')   '    nTensors ='        , tt_rule%nTensors
 
    DO i=1,tt_rule%nTensors
      WRITE(iunit,'(A,I2)')   '    - tensor #'          , i
      WRITE(iunit,'(A,10I8)') '      dims    =', (tt_rule%tt_cont(i)%tt%AO_info(j)%p%norb,j=1,tt_rule%tt_cont(i)%tt%ndim)
      WRITE(iunit,'(A,10I8)') '      indeces =', (tt_rule%tt_cont(i)%indeces(j),j=1,tt_rule%tt_cont(i)%nIndeces)
      IF (iprint.GE.5) THEN
        print_elms = iprint.GE.10
        call tt_print(tt_rule%tt_cont(i)%tt,iunit,print_elms,'')
      ENDIF
    ENDDO
  ELSE
    write(iunit,'(A)') 'The rule has not been generated'
  ENDIF
ENDIF

END SUBROUTINE tt_print_rule

!> Testing framework for the Thermite Tensor (without any call to integral routines)
!> \param Setting the lssetting structure (containing molecular and basis set info, and various other setup
!> \param nbast the number of basis functions
!> \param lupri standard print unit
!> \param luerr error print unit
SUBROUTINE tt_test(Setting,nbast,lupri,luerr)
implicit none
Type(LSSETTING),intent(INOUT) :: Setting
Integer, intent(IN)           :: nbast,lupri,luerr
!
type(tt_contraction)  :: tt_contact
type(TT_type)         :: t1,t2,t3,o4,o5,o6,o7,ABCD
type(TT_type),pointer :: o4sub
Integer               :: i,j,k,l,m,n,v,i6
Integer               :: n1(6),n2(3),n3(3),n4(5),n5(2),n6(2),n7(6)
real(realk),pointer   :: elms1(:),elms2(:),elms3(:),elms4(:),elms5(:),elms6(:),elms7(:)
integer,pointer       :: io(:),so(:),no(:)
integer               :: nOut,nderiv,ncomp,ndmat1,ndmat2
logical               :: permuteP,permuteQ,permutePQ
real(realk)           :: sumInt


nderiv = 3       !Number of derivative components
ndmat1 = 2       !Number of density matrices 1
ndmat2 = ndmat1  !Number of density matrices 2
ncomp = 1        !Number of operator components
n1 = (/ nbast,nbast,nbast,nbast,nderiv,ncomp /)
n2 = (/ nbast,nbast,ndmat1 /)
n3 = (/ nbast,nbast,ndmat2 /)
n4 = (/ nbast,nbast,nderiv,ncomp,ndmat1 /)
n5 = (/ nderiv,ncomp /)
n6 = (/ ndmat2,ndmat1 /)
n7 = (/ nbast,nbast,nbast,nbast,nderiv,ncomp /)

call mem_alloc(elms1,n1(1)*n1(2)*n1(3)*n1(4)*n1(5)*n1(6))
call mem_alloc(elms2,n2(1)*n2(2)*n2(3))
call mem_alloc(elms3,n3(1)*n3(2)*n3(3))
call mem_alloc(elms4,n4(1)*n4(2)*n4(3)*n4(4)*n4(5))
call mem_alloc(elms5,n5(1)*n5(2))
call mem_alloc(elms6,n6(1)*n6(2))
call mem_alloc(elms7,n1(1)*n1(2)*n1(3)*n1(4)*n1(5)*n1(6))
v=0
n=0
DO i6=1,n1(6)
DO m=1,n1(5)
DO l=1,n1(4)
DO k=l,n1(3)
DO j=l,n1(2)
DO i=j,n1(1)
  IF ((j.EQ.l).AND.(i.LT.k)) CYCLE !To mimic OD P .GE. OD Q
  v=v+1
  !Emulate full permutational ERI symmetry
  n=get_full_index((/i,j,k,l,m,i6/),n1,6)
  elms1(n) = v*1E0_realk
  n=get_full_index((/j,i,k,l,m,i6/),n1,6)
  elms1(n) = v*1E0_realk
  n=get_full_index((/j,i,l,k,m,i6/),n1,6)
  elms1(n) = v*1E0_realk
  n=get_full_index((/i,j,l,k,m,i6/),n1,6)
  elms1(n) = v*1E0_realk
  n=get_full_index((/k,l,i,j,m,i6/),n1,6)
  elms1(n) = v*1E0_realk
  n=get_full_index((/k,l,j,i,m,i6/),n1,6)
  elms1(n) = v*1E0_realk
  n=get_full_index((/l,k,i,j,m,i6/),n1,6)
  elms1(n) = v*1E0_realk
  n=get_full_index((/l,k,j,i,m,i6/),n1,6)
  elms1(n) = v*1E0_realk
ENDDO
ENDDO
ENDDO
ENDDO
ENDDO
ENDDO
v=0
n = 0
DO k=1,n2(3)
DO j=1,n2(2)
DO i=j,n2(1)
  v=v+1
  n=get_full_index((/i,j,k/),n2,3)
  elms2(n) = v*1E0_realk
  n=get_full_index((/j,i,k/),n2,3)
  elms2(n) = v*1E0_realk
ENDDO
ENDDO
ENDDO
v=0
n = 0
DO k=1,n3(3)
DO j=1,n3(2)
DO i=j,n3(1)
  v=v+1
  n=get_full_index((/i,j,k/),n3,3)
  elms3(n) = v*1E0_realk
  n=get_full_index((/j,i,k/),n3,3)
  elms3(n) = v*1E0_realk
ENDDO
ENDDO
ENDDO

call tt_init(t1,AORdefault,AORdefault,AORdefault,AORdefault,(/ n1(5),n1(6)/),2,ContractedInttype,Setting,lupri,luerr)
call tt_init(t2,(/ AORdefault,AORdefault /),(/ 2,4 /),2,(/ n2(3) /),1,ContractedInttype,Setting,lupri,luerr)
call tt_init(t3,(/ AORdefault,AORdefault /),(/ 1,3 /),2,(/ n3(3) /),1,ContractedInttype,Setting,lupri,luerr)
call tt_init(o4,(/ AORdefault,AORdefault /),(/ 1,3 /),2,(/ n4(3), n4(4), n4(5) /),3,ContractedInttype,Setting,lupri,luerr)
call tt_init(o5,n5,2)
call tt_init(o6,n6,2)
call tt_init(o7,AORdefault,AORdefault,AORdefault,AORdefault,(/ n1(5),n1(6) /),2,ContractedInttype,Setting,lupri,luerr)

call tt_assign(t1,elms1)
call tt_assign(t2,elms2)
call tt_assign(t3,elms3)
call tt_assign(o4,elms4)
call tt_assign(o5,elms5)
call tt_assign(o6,elms6)
call tt_assign(o7,elms7)

call tt_zero(o4)
call tt_zero(o5)
call tt_zero(o6)
call tt_zero(o7)

WRITE(LUPRI,'(A)') 'Emulating batchwise explicit integral extraction'
DO l=1,t1%AO_info(4)%p%nbatches
  DO k=l,t1%AO_info(3)%p%nbatches
    permuteQ = l.NE.k
    DO j=l,t1%AO_info(2)%p%nbatches
      DO i=j,t1%AO_info(1)%p%nbatches
        IF ((j.EQ.l).AND.(i.LT.k)) CYCLE
        permuteP  = i.NE.j
        permutePQ = (i.NE.k).OR.(j.NE.l)
        call tt_init(ABCD,t1,(/i,j,k,l,1,1/),order=(/1,2,3,4,5,6/))
!       call tt_init(ABCD,t1,(/l,k,i,j,1/),order=(/4,3,1,2,5,6/))
        call tt_allocate_elms(ABCD)
        call tt_zero(ABCD)
!       call tt_axpby(ABCD,t1,(/l,k,i,j,1/),1E0_realk,0E0_realk,tt_sb_batch,(/4,3,1,2,tt_geo/))
        call tt_axpby(ABCD,t1,(/i,j,k,l,1,1/),1E0_realk,0E0_realk,tt_sb_batch,(/1,2,3,4,tt_geo,6/))
        call tt_axpby(o7,(/i,j,k,l,1,1/),ABCD,1E0_realk,1E0_realk,tt_sb_batch,(/1,2,3,4,tt_geo,6/))
        IF (permuteP) THEN
          call tt_axpby(o7,(/j,i,k,l,1,1/),ABCD,1E0_realk,1E0_realk,tt_sb_batch,(/2,1,3,4,tt_geo,6/))
        ENDIF
        IF (permuteQ) THEN
          call tt_axpby(o7,(/i,j,l,k,1,1/),ABCD,1E0_realk,1E0_realk,tt_sb_batch,(/1,2,4,3,tt_geo,6/))
        ENDIF
        IF (permuteP.AND.permuteQ) THEN
          call tt_axpby(o7,(/j,i,l,k,1,1/),ABCD,1E0_realk,1E0_realk,tt_sb_batch,(/2,1,4,3,tt_geo,6/))
        ENDIF
        IF (PermutePQ) THEN
          call tt_axpby(o7,(/k,l,i,j,1,1/),ABCD,1E0_realk,1E0_realk,tt_sb_batch,(/3,4,1,2,tt_geo,6/))
          IF (permuteP) THEN
            call tt_axpby(o7,(/k,l,j,i,1,1/),ABCD,1E0_realk,1E0_realk,tt_sb_batch,(/3,4,2,1,tt_geo,6/))
          ENDIF
          IF (permuteQ) THEN
            call tt_axpby(o7,(/l,k,i,j,1,1/),ABCD,1E0_realk,1E0_realk,tt_sb_batch,(/4,3,1,2,tt_geo,6/))
          ENDIF
          IF (permuteP.AND.permuteQ) THEN
            call tt_axpby(o7,(/l,k,j,i,1,1/),ABCD,1E0_realk,1E0_realk,tt_sb_batch,(/4,3,2,1,tt_geo,6/))
          ENDIF
        ENDIF
        call tt_free(ABCD)
      ENDDO
    ENDDO
  ENDDO
ENDDO
sumInt = sum(o7%elms-t1%elms)
write(lupri,*) 'Integral error:',sumInt
IF (abs(sumInt).GT.1E-9) THEN
  write(lupri,*) 'Extracted integrals:',o7%elms
  write(lupri,*) 'Original integrals: ',t1%elms
  call lsquit('Error in tt_test: batchwise integral extraction failing',-1)
ENDIF
          
call tt_contract(o6,(/ 3,4 /),t3,(/ 1,2,3 /),t2,(/ 1,2,4 /), 1E0_realk,lupri,0)
call tt_elms_print(o6,lupri,'o6 1,2 full')

WRITE(LUPRI,'(A)') 'Emulating batchwise 1,2 contraction'
call tt_zero(o6)
DO j=1,t2%AO_info(2)%p%nbatches
  DO i=1,t2%AO_info(1)%p%nbatches
    call tt_contract(o6,(/ 3,4 /),t3,(/ 1,2,3 /),t2,(/ 1,2,4 /),1E0_realk,lupri,0,&
    &                tt_sb=tt_sb_batch,s1=(/i,j,1/),s2=(/i,j,1/))
  ENDDO
ENDDO
call tt_elms_print(o6,lupri,'o6 1,2 batchwise')

WRITE(LUPRI,'(A)') 'Emulating atomwise 1,2 contraction'
call tt_zero(o6)
DO j=1,t2%AO_info(2)%p%natoms
  DO i=1,t2%AO_info(1)%p%natoms
    call tt_contract(o6,(/ 3,4 /),t3,(/ 1,2,3 /),t2,(/ 1,2,4 /),1E0_realk,lupri,0,&
    &                tt_sb=tt_sb_atom,s1=(/i,j,1/),s2=(/i,j,1/))
  ENDDO
ENDDO
call tt_elms_print(o6,lupri,'o6 1,2 atomwise')


call tt_zero(o6)
call tt_contract(o6,(/ 3,4 /),t3,(/ 2,1,3 /),t2,(/ 1,2,4 /), 1E0_realk,lupri,0)
call tt_elms_print(o6,lupri,'o6 2,1 full')

WRITE(LUPRI,'(A)') 'Emulating batchwise 2,1 contraction'
call tt_zero(o6)
DO j=1,t2%AO_info(2)%p%nbatches
  DO i=1,t2%AO_info(1)%p%nbatches
    call tt_contract(o6,(/ 3,4 /),t3,(/ 2,1,3 /),t2,(/ 1,2,4 /),1E0_realk,lupri,0,&
    &                tt_sb=tt_sb_batch,s1=(/j,i,1/),s2=(/i,j,1/))
  ENDDO
ENDDO
call tt_elms_print(o6,lupri,'o6 2,1 batchwise')

WRITE(LUPRI,'(A)') 'Emulating atomwise 2,1 contraction'
call tt_zero(o6)
DO j=1,t2%AO_info(2)%p%natoms
  DO i=1,t2%AO_info(1)%p%natoms
    call tt_contract(o6,(/ 3,4 /),t3,(/ 2,1,3 /),t2,(/ 1,2,4 /),1E0_realk,lupri,0,&
    &                tt_sb=tt_sb_atom,s1=(/j,i,1/),s2=(/i,j,1/))
  ENDDO
ENDDO
call tt_elms_print(o6,lupri,'o6 2,1 atomwise')


call tt_contract(o4,(/ 1,3,tt_geo,tt_oper,6 /),t1,(/ 1,2,3,4,tt_geo,tt_oper/),t2,(/ 2,4,6/), 1E0_realk,lupri,0)
call tt_contract(o5,(/ tt_geo,tt_oper/),o4,(/ 1,3,tt_geo,tt_oper,6 /),t3,(/ 1,3,6/), 1E0_realk,lupri,0)

call tt_elms_print(o5,lupri,'o5 full')

write(lupri,'(A)') 'Emulating batchwise o5 contraction'
call tt_zero(o4)
call tt_zero(o5)
DO l=1,t1%AO_info(4)%p%nbatches
  DO k=1,t1%AO_info(3)%p%nbatches
    DO j=1,t1%AO_info(2)%p%nbatches
      DO i=1,t1%AO_info(1)%p%nbatches
        call tt_init_intermediate_output(o4sub,io,tt_sb_batch,nOut,&
      &       t1,t2,(/ 1,2,3,4,tt_geo,tt_oper/),(/ 2,4,6/),s1=(/i,j,k,l,1,1/),s2=(/j,l,1/))
        call tt_contract(o4sub,(/ 1,3,tt_geo,tt_oper,6 /),t1,(/ 1,2,3,4,tt_geo,tt_oper/),t2,(/ 2,4,6/), 1E0_realk,lupri,0,&
     &                   tt_sb=tt_sb_batch,s1=(/i,j,k,l,1,1/),s2=(/j,l,1/))
        call tt_contract(o5,(/ tt_geo,tt_oper /),o4sub,(/ 1,3,tt_geo,tt_oper,6 /),t3,(/ 1,3,6/), 1E0_realk,lupri,0,&
     &                   tt_sb=tt_sb_batch,s2=(/i,k,1/))
        call tt_free_intermediate_output(o4sub,io)
      ENDDO
    ENDDO
  ENDDO
ENDDO
call tt_elms_print(o5,lupri,'o5 batchwise')
write(lupri,'(A)') 'Emulating tt_contraction rule'

!Set up contraction rules
call tt_init_contraction(tt_contact,2,.FALSE.,AORdefault,AORdefault,AORdefault,AORdefault, n1(5),n1(6),&
     &                   ContractedInttype,Setting,lupri,1)

call tt_add_cont_double(tt_contact,1,AORdefault,AORdefault,AORdefault,AORdefault,ContractedInttype,Setting,lupri,luerr, &
     &                  t2,t3,(/ 2,4,6 /),(/ 1,3,6/),1E0_realk,'Double contraction with t2 and t3')
call tt_add_cont_empty(tt_contact,2,(/1,2,3,4,tt_geo,tt_oper/))

!Emulate integral contraction according to the rules
call tt_emulate_batchwise_4eri_contraction(t1,tt_contact,.TRUE.,lupri,0)

!Print and free the output results
call tt_elms_print(tt_contact%output(1)%p,lupri,'o5 emulated batchwise')
call tt_elms_print(tt_contact%output(2)%p,lupri,'explicit emulated batchwise')
call tt_free_contraction(tt_contact)


call tt_free(t1)
call tt_free(t2)
call tt_free(t3)
call tt_free(o4)
call tt_free(o5)
call tt_free(o6)
call tt_free(o7)

call mem_dealloc(elms1)
call mem_dealloc(elms2)
call mem_dealloc(elms3)
call mem_dealloc(elms4)
call mem_dealloc(elms5)
call mem_dealloc(elms6)
call mem_dealloc(elms7)


END SUBROUTINE tt_test


END MODULE ThermiteTensor
