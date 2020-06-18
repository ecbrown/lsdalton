!> Module for thermite tensor contraction
!>
!> \author Simen Reine
!> \date   end 2016 - early 2018
!>
MODULE thermiteTensor_contract
use precision
public :: tt_contract_3_4_3, tt_contract_3_4_1, tt_contract_5_6_1, tt_contract_5_6_3, &
      &   tt_contract_4_5_3, tt_contract_4_5_1, tt_contract_4_6_2, &
      &   tt_contract_full_loop, tt_axpby_elms_subblock_1, tt_axpby_elms_subblock_2, &
      &   tt_axpby_elms_subblock_3, tt_axpby_elms_subblock_4, tt_axpby_elms_subblock_5,&
      &   tt_axpby_elms_subblock_6, tt_axpby_elms_subblock_loop
private

CONTAINS
 
  !> \brief Contracts a 4-index tensor with a 1-index tensor
  !> \author S. Reine
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    1-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  !> \param order The order of the contraction, by specifying the index of o,
  !>              t1 and tt2 starting from outer loop and ending with the
  !>              innermost loop
  LOGICAL FUNCTION tt_contract_3_4_1(o,no,t1,n1,t2,n2,fac,n,order)
  implicit none
  integer,intent(IN)        :: no(3),n1(4),n2(3),order(5,3),n(5)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4))
  real(realk),intent(IN)    :: t2(n2(1))
  real(realk),intent(IN)    :: fac
  
  tt_contract_3_4_1 = .TRUE.
  call tt_contract_3_4_1_1(o,no,t1,n1,t2,n2,fac,n) ! 3210 4321 0001
  END FUNCTION tt_contract_3_4_1

  !> \brief Contracts a 4-index tensor with a 1-index tensor, for order 3210
  !>        4321 0001
  !> \author S. Reine
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    1-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  SUBROUTINE tt_contract_3_4_1_1(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(3),n1(4),n2(1),n(4)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4))
  real(realk),intent(IN)    :: t2(n2(1))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i4=1,n(1)
   DO i3=1,n(2)
    DO i2=1,n(3)
     tmp = zero
     DO i1=1,n(4)
      tmp = tmp + t1(i1,i2,i3,i4) * t2(i1)
     ENDDO
     o(i2,i3,i4) = o(i2,i3,i4) + fac*tmp
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_3_4_1_1

  !> \brief Contracts a 4-index tensor with a 3-index tensor to form a 3-index tensor
  !> \author S. Reine
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  !> \param order The order of the contraction, by specifying the index of o,
  !>              t1 and tt2 starting from outer loop and ending with the
  !>              innermost loop
  LOGICAL FUNCTION tt_contract_3_4_3(o,no,t1,n1,t2,n2,fac,n,order)
  implicit none
  integer,intent(IN)        :: no(3),n1(4),n2(3),order(5,3),n(5)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  
  tt_contract_3_4_3 = .TRUE.
  IF (sum(abs(order(4:5,3)-(/2,1/))).EQ.0) THEN ! 32100 04321 30021
    call tt_contract_3_4_3_21(o,no,t1,n1,t2,n2,fac,n)
  ELSE                                          ! 32100 04321 30012
    call tt_contract_3_4_3_12(o,no,t1,n1,t2,n2,fac,n)
  ENDIF
  END FUNCTION tt_contract_3_4_3

  !> \brief Contracts a 4-index tensor with a 3-index tensor to form a 3-index tensor, for order 32100 04321 30012
  !> \author S. Reine
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  SUBROUTINE tt_contract_3_4_3_12(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(3),n1(4),n2(3),n(5)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i5=1,n(1)
   DO i4=1,n(2)
    DO i3=1,n(3)
     tmp = zero
     DO i2=1,n(4)
      DO i1=1,n(5)
       tmp = tmp + t1(i1,i2,i3,i4) * t2(i2,i1,i5)
      ENDDO
     ENDDO
      o(i3,i4,i5) = o(i3,i4,i5) + fac*tmp
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_3_4_3_12

  !> \brief Contracts a 4-index tensor with a 3-index tensor to form a 3-index tensor, for order 32100 04321 30021
  !> \author S. Reine
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  SUBROUTINE tt_contract_3_4_3_21(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(3),n1(4),n2(3),n(5)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i5=1,n(1)
   DO i4=1,n(2)
    DO i3=1,n(3)
     tmp = zero
     DO i2=1,n(4)
      DO i1=1,n(5)
       tmp = tmp + t1(i1,i2,i3,i4) * t2(i1,i2,i5)
      ENDDO
     ENDDO
      o(i3,i4,i5) = o(i3,i4,i5) + fac*tmp
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_3_4_3_21

  !> \brief Contracts a 6-index tensor with a 3-index tensor to form a 5-index tensor
  !> \author S. Reine
  !> \date 2019-09-30
  !> \param o     Output 5-index tensor
  !> \param no    Dimensions of o
  !> \param t1    6-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  !> \param order The order of the contraction, by specifying the index of o,
  !>              t1 and tt2 starting from outer loop and ending with the
  !>              innermost loop
  LOGICAL FUNCTION tt_contract_5_6_3(o,no,t1,n1,t2,n2,fac,n,order)
  implicit none
  integer,intent(IN)        :: no(5),n1(6),n2(3),order(7,3),n(7)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4),no(5))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5),n1(6))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer :: nno(4),nn1(5),norder(6,3),nn(6)
  
  tt_contract_5_6_3 = .TRUE.
  IF (sum(abs(order(1:2,1)-(/5,4/))).EQ.0 .AND. sum(abs(order(2:3,2)-(/6,5/))).EQ.0) THEN 
    !Two outermost contractions are consecutive, reduce order by one and use 4_5_3 instead
    nno(1:2)      = no(1:2)
    nno(3)        = no(3)*no(4)
    nno(4)        = no(5)
    nn1(1:4)      = n1(1:4)
    nn1(5)        = n1(5)*n1(6)
    norder(1:6,1) = order(2:7,1)
    norder(1,2)   = order(1,2)
    norder(2:6,2) = order(3:7,2)
    norder(1,3)   = order(1,3)
    norder(2:6,3) = order(3:7,3)
    nn(1)         = n(1)
    nn(2)         = n(2)*n(3)
    nn(3:6)       = n(4:7)
    tt_contract_5_6_3 = tt_contract_4_5_3(o,nno,t1,nn1,t2,n2,fac,nn,norder)
  ELSE
    tt_contract_5_6_3 = .FALSE.
  ENDIF
  END FUNCTION tt_contract_5_6_3

  !> \brief Contracts a 6-index tensor with a 1-index tensor to form a 5-index tensor
  !> \author S. Reine
  !> \date 2019-09-30
  !> \param o     Output 5-index tensor
  !> \param no    Dimensions of o
  !> \param t1    6-index contraction tensor
  !> \param t2    1-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  !> \param order The order of the contraction, by specifying the index of o,
  !>              t1 and tt2 starting from outer loop and ending with the
  !>              innermost loop
  LOGICAL FUNCTION tt_contract_5_6_1(o,no,t1,n1,t2,n2,fac,n,order)
  implicit none
  integer,intent(IN)        :: no(5),n1(6),n2(1),order(6,3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4),no(5))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5),n1(6))
  real(realk),intent(IN)    :: t2(n2(1))
  real(realk),intent(IN)    :: fac
  !
  integer :: nno(4),nn1(5),norder(5,3),nn(5)
  
  tt_contract_5_6_1 = .TRUE.
  IF (sum(abs(order(2:6,2)-(/5,4,3,2,1/))).EQ.0) THEN ! 543210, 654321, 000001
    !Two next innermost contractions are consecutive, reduce order by one and use 4_5_1 instead
    nno(1)        = no(1)*no(2)
    nno(2:4)      = no(3:5)
    nn1(1)        = n1(1)*n1(2)
    nn1(2:5)      = n1(3:6)
    norder(1:5,1) = order(2:6,1)
    norder(1:5,2) = order(2:6,2)
    norder(1:5,3) = order(2:6,3)
    nn(1:4)       = n(1:4)
    nn(5)         = n(5)*n(6)
    tt_contract_5_6_1 = tt_contract_4_5_1(o,nno,t1,nn1,t2,n2,fac,nn,norder)
  ELSE
    tt_contract_5_6_1 = .FALSE.
  ENDIF
  END FUNCTION tt_contract_5_6_1

  !> \brief Contracts a 6-index tensor with a 2-index tensor to form a 4-index tensor
  !> \author S. Reine
  !> \date 2019-09-30
  !> \param o     Output 4-index tensor
  !> \param no    Dimensions of o
  !> \param t1    6-index contraction tensor
  !> \param t2    2-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  !> \param order The order of the contraction, by specifying the index of o,
  !>              t1 and tt2 starting from outer loop and ending with the
  !>              innermost loop
  LOGICAL FUNCTION tt_contract_4_6_2(o,no,t1,n1,t2,n2,fac,n,order)
  implicit none
  integer,intent(IN)        :: no(4),n1(6),n2(2),order(6,3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5),n1(6))
  real(realk),intent(IN)    :: t2(n2(1),n2(2))
  real(realk),intent(IN)    :: fac
  !
  Integer :: i1,i2,i3,i4,i5,i6
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  tt_contract_4_6_2 = .TRUE.
  IF (sum(abs(order(1:6,2)-(/5,4,3,2,6,1/))).EQ.0 .AND. sum(abs(order(5:6,3)-(/2,1/))).EQ.0) THEN 
    DO i6=1,n(1)
     DO i5=1,n(2)
      DO i4=1,n(3)
       DO i3=1,n(4)
        tmp = zero
        DO i2=1,n(5)
         DO i1=1,n(6)
           tmp = tmp + t1(i1,i3,i4,i5,i6,i2)*t2(i1,i2)
         ENDDO
        ENDDO
        o(i3,i4,i5,i6) = o(i3,i4,i5,i6) + fac * tmp
       ENDDO
      ENDDO
     ENDDO
    ENDDO
  ELSE
    tt_contract_4_6_2 = .FALSE.
  ENDIF
  END FUNCTION tt_contract_4_6_2

  !> \brief Contracts a 5-index tensor with a 3-index tensor to form a 4-index tensor
  !> \author S. Reine
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  !> \param order The order of the contraction, by specifying the index of o,
  !>              t1 and tt2 starting from outer loop and ending with the
  !>              innermost loop
  LOGICAL FUNCTION tt_contract_4_5_3(o,no,t1,n1,t2,n2,fac,n,order)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(3),order(6,3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer :: i1,i2,i3,i4,i5,i6
  
  tt_contract_4_5_3 = .TRUE.
  IF (sum(abs(order(3:6,2)-(/4,3,2,1/))).EQ.0) THEN
    IF (sum(abs(order(5:6,3)-(/2,1/))).EQ.0) THEN ! 432100 054321 300021
      call tt_contract_4_5_3_4321_21(o,no,t1,n1,t2,n2,fac,n)
    ELSE                                     ! 432100 054321 300012
      call tt_contract_4_5_3_4321_12(o,no,t1,n1,t2,n2,fac,n)
    ENDIF
  ELSEIF (sum(abs(order(3:6,2)-(/4,2,3,1/))).EQ.0) THEN
    IF (sum(abs(order(5:6,3)-(/2,1/))).EQ.0) THEN ! 432100 054231 300021
      call tt_contract_4_5_3_4231_21(o,no,t1,n1,t2,n2,fac,n)
    ELSE                                     ! 432100 054231 300012
      call tt_contract_4_5_3_4231_12(o,no,t1,n1,t2,n2,fac,n)
    ENDIF
  ELSEIF (sum(abs(order(3:6,2)-(/4,1,3,2/))).EQ.0) THEN
    IF (sum(abs(order(5:6,3)-(/2,1/))).EQ.0) THEN ! 432100 054132 300021
      call tt_contract_4_5_3_4132_21(o,no,t1,n1,t2,n2,fac,n)
    ELSE                                     ! 432100 054132 300012
      call tt_contract_4_5_3_4132_12(o,no,t1,n1,t2,n2,fac,n)
    ENDIF
  ELSEIF (sum(abs(order(3:6,2)-(/3,2,4,1/))).EQ.0) THEN
    IF (sum(abs(order(5:6,3)-(/2,1/))).EQ.0) THEN ! 432100 053241 300021
      call tt_contract_4_5_3_3241_21(o,no,t1,n1,t2,n2,fac,n)
    ELSE                                     ! 432100 053241 300012
      call tt_contract_4_5_3_3241_12(o,no,t1,n1,t2,n2,fac,n)
    ENDIF
  ELSEIF (sum(abs(order(3:6,2)-(/3,1,4,2/))).EQ.0) THEN
    IF (sum(abs(order(5:6,3)-(/2,1/))).EQ.0) THEN ! 432100 053142 300021
      call tt_contract_4_5_3_3142_21(o,no,t1,n1,t2,n2,fac,n)
    ELSE                                     ! 432100 053142 300012
      call tt_contract_4_5_3_3142_12(o,no,t1,n1,t2,n2,fac,n)
    ENDIF
  ELSEIF (sum(abs(order(3:6,2)-(/2,1,4,3/))).EQ.0) THEN
    IF (sum(abs(order(5:6,3)-(/2,1/))).EQ.0) THEN ! 432100 052143 300021
      call tt_contract_4_5_3_2143_21(o,no,t1,n1,t2,n2,fac,n)
    ELSE                                     ! 432100 052143 300012
      call tt_contract_4_5_3_2143_12(o,no,t1,n1,t2,n2,fac,n)
    ENDIF
  ELSE
    tt_contract_4_5_3 = .FALSE.
  ENDIF
  END FUNCTION tt_contract_4_5_3

  !> \brief Contracts a 5-index tensor with a 3-index tensor to form a 4-index tensor
  !>        for order 432100 054321 300021
  !> \author S. Reine
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  SUBROUTINE tt_contract_4_5_3_4321_21(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5,i6
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i6=1,n(1)
   DO i5=1,n(2)
    DO i4=1,n(3)
     DO i3=1,n(4)
      tmp = zero
      DO i2=1,n(5)
       DO i1=1,n(6)
        tmp = tmp + t1(i1,i2,i3,i4,i5) * t2(i1,i2,i6)
       ENDDO
      ENDDO
      o(i3,i4,i5,i6) = o(i3,i4,i5,i6) + fac*tmp
     ENDDO
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_4_5_3_4321_21

  !> \brief Contracts a 5-index tensor with a 3-index tensor to form a 4-index tensor
  !>        for order 432100 054321 300012
  !> \author S. Reine
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  SUBROUTINE tt_contract_4_5_3_4321_12(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5,i6
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i6=1,n(1)
   DO i5=1,n(2)
    DO i4=1,n(3)
     DO i3=1,n(4)
      tmp = zero
      DO i2=1,n(5)
       DO i1=1,n(6)
        tmp = tmp + t1(i1,i2,i3,i4,i5) * t2(i2,i1,i6)
       ENDDO
      ENDDO
      o(i3,i4,i5,i6) = o(i3,i4,i5,i6) + fac*tmp
     ENDDO
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_4_5_3_4321_12

  !> \brief Contracts a 5-index tensor with a 3-index tensor to form a 4-index tensor
  !>        for order 432100 054231 300021
  !> \author S. Reine
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  SUBROUTINE tt_contract_4_5_3_4231_21(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5,i6
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i6=1,n(1)
   DO i5=1,n(2)
    DO i4=1,n(3)
     DO i3=1,n(4)
      tmp = zero
      DO i2=1,n(5)
       DO i1=1,n(6)
        tmp = tmp + t1(i1,i3,i2,i4,i5) * t2(i1,i2,i6)
       ENDDO
      ENDDO
      o(i3,i4,i5,i6) = o(i3,i4,i5,i6) + fac*tmp
     ENDDO
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_4_5_3_4231_21

  !> \brief Contracts a 5-index tensor with a 3-index tensor to form a 4-index
  !tensor
  !>        for order 432100 054231 300012
  !> \author S. Reine
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  SUBROUTINE tt_contract_4_5_3_4231_12(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5,i6
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i6=1,n(1)
   DO i5=1,n(2)
    DO i4=1,n(3)
     DO i3=1,n(4)
      tmp = zero
      DO i2=1,n(5)
       DO i1=1,n(6)
        tmp = tmp + t1(i1,i3,i2,i4,i5) * t2(i2,i1,i6)
       ENDDO
      ENDDO
      o(i3,i4,i5,i6) = o(i3,i4,i5,i6) + fac*tmp
     ENDDO
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_4_5_3_4231_12

  !> \brief Contracts a 5-index tensor with a 3-index tensor to form a 4-index
  !>        tensor for order 432100 054132 300021
  !> \author S. Reine
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  !> Contraction order: 
  !> o  432100   - i6 at position 4, i5 at position 3, etc.
  !> t1 054132   - i5 at position 5, i4 at position 4, etc.
  !> t2 300021   - i6 at position 3, i2 at position 2, etc.
  !> i.e. o(i3,i4,i5,i6) += fac * t1(i3,i1,i2,i4,i5) * t2(i2,i1,i6) 
  SUBROUTINE tt_contract_4_5_3_4132_21(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5,i6
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i6=1,n(1)
   DO i5=1,n(2)
    DO i4=1,n(3)
     DO i3=1,n(4)
      tmp = zero
      DO i2=1,n(5)
       DO i1=1,n(6)
        tmp = tmp + t1(i3,i1,i2,i4,i5) * t2(i1,i2,i6)
       ENDDO
      ENDDO
      o(i3,i4,i5,i6) = o(i3,i4,i5,i6) + fac*tmp
     ENDDO
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_4_5_3_4132_21

  !> \brief Contracts a 5-index tensor with a 3-index tensor to form a 4-index
  !>        tensor for order 432100 054132 300012
  !> \author S. Reine
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  !> Contraction order: 
  !> o  432100   - i6 at position 4, i5 at position 3, etc.
  !> t1 054132   - i5 at position 5, i4 at position 4, etc.
  !> t2 300012   - i6 at position 3, i2 at position 1, etc.
  !> i.e. o(i3,i4,i5,i6) += fac * t1(i3,i1,i2,i4,i5) * t2(i2,i1,i6) 
  SUBROUTINE tt_contract_4_5_3_4132_12(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5,i6
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i6=1,n(1)
   DO i5=1,n(2)
    DO i4=1,n(3)
     DO i3=1,n(4)
      tmp = zero
      DO i2=1,n(5)
       DO i1=1,n(6)
        tmp = tmp + t1(i3,i1,i2,i4,i5) * t2(i2,i1,i6)
       ENDDO
      ENDDO
      o(i3,i4,i5,i6) = o(i3,i4,i5,i6) + fac*tmp
     ENDDO
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_4_5_3_4132_12

  !> \brief Contracts a 5-index tensor with a 3-index tensor to form a 4-index
  !>        tensor for order 432100 053241 300021
  !> \author S. Reine
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  SUBROUTINE tt_contract_4_5_3_3241_21(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5,i6
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i6=1,n(1)
   DO i5=1,n(2)
    DO i4=1,n(3)
     DO i3=1,n(4)
      tmp = zero
      DO i2=1,n(5)
       DO i1=1,n(6)
        tmp = tmp + t1(i1,i3,i4,i2,i5) * t2(i1,i2,i6)
       ENDDO
      ENDDO
      o(i3,i4,i5,i6) = o(i3,i4,i5,i6) + fac*tmp
     ENDDO
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_4_5_3_3241_21

  !> \brief Contracts a 5-index tensor with a 3-index tensor to form a 4-index
  !>        tensor for order 432100 053241 300012
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  SUBROUTINE tt_contract_4_5_3_3241_12(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5,i6
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i6=1,n(1)
   DO i5=1,n(2)
    DO i4=1,n(3)
     DO i3=1,n(4)
      tmp = zero
      DO i2=1,n(5)
       DO i1=1,n(6)
        tmp = tmp + t1(i1,i3,i4,i2,i5) * t2(i2,i1,i6)
       ENDDO
      ENDDO
      o(i3,i4,i5,i6) = o(i3,i4,i5,i6) + fac*tmp
     ENDDO
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_4_5_3_3241_12

  !> \brief Contracts a 5-index tensor with a 3-index tensor to form a 4-index
  !>        tensor for order 432100 053142 300021
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  SUBROUTINE tt_contract_4_5_3_3142_21(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5,i6
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i6=1,n(1)
   DO i5=1,n(2)
    DO i4=1,n(3)
     DO i3=1,n(4)
      tmp = zero
      DO i2=1,n(5)
       DO i1=1,n(6)
        tmp = tmp + t1(i3,i1,i4,i2,i5) * t2(i1,i2,i6)
       ENDDO
      ENDDO
      o(i3,i4,i5,i6) = o(i3,i4,i5,i6) + fac*tmp
     ENDDO
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_4_5_3_3142_21

  !> \brief Contracts a 5-index tensor with a 3-index tensor to form a 4-index
  !>        tensor for order 432100 053142 300012
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  SUBROUTINE tt_contract_4_5_3_3142_12(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5,i6
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i6=1,n(1)
   DO i5=1,n(2)
    DO i4=1,n(3)
     DO i3=1,n(4)
      tmp = zero
      DO i2=1,n(5)
       DO i1=1,n(6)
        tmp = tmp + t1(i3,i1,i4,i2,i5) * t2(i2,i1,i6)
       ENDDO
      ENDDO
      o(i3,i4,i5,i6) = o(i3,i4,i5,i6) + fac*tmp
     ENDDO
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_4_5_3_3142_12

  !> \brief Contracts a 5-index tensor with a 3-index tensor to form a 4-index
  !>        tensor for order 432100 052143 300021
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  SUBROUTINE tt_contract_4_5_3_2143_21(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5,i6
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i6=1,n(1)
   DO i5=1,n(2)
    DO i4=1,n(3)
     DO i3=1,n(4)
      tmp = zero
      DO i2=1,n(5)
       DO i1=1,n(6)
        tmp = tmp + t1(i3,i4,i1,i2,i5) * t2(i1,i2,i6)
       ENDDO
      ENDDO
      o(i3,i4,i5,i6) = o(i3,i4,i5,i6) + fac*tmp
     ENDDO
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_4_5_3_2143_21

  !> \brief Contracts a 5-index tensor with a 3-index tensor to form a 4-index
  !>        tensor for order 432100 052143 300012
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param o     Output 3-index tensor
  !> \param no    Dimensions of o
  !> \param t1    4-index contraction tensor
  !> \param t2    3-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  SUBROUTINE tt_contract_4_5_3_2143_12(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(3),n(6)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5,i6
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i6=1,n(1)
   DO i5=1,n(2)
    DO i4=1,n(3)
     DO i3=1,n(4)
      tmp = zero
      DO i2=1,n(5)
       DO i1=1,n(6)
        tmp = tmp + t1(i3,i4,i1,i2,i5) * t2(i2,i1,i6)
       ENDDO
      ENDDO
      o(i3,i4,i5,i6) = o(i3,i4,i5,i6) + fac*tmp
     ENDDO
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_4_5_3_2143_12

  !> \brief Contracts a 5-index tensor with a 1-index tensor to form a 4-index tensor
  !> \author S. Reine
  !> \date 14-11-2018
  !> \param o     Output 4-index tensor
  !> \param no    Dimensions of o
  !> \param t1    5-index contraction tensor
  !> \param t2    1-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  !> \param order The order of the contraction, by specifying the index of o,
  !>              t1 and tt2 starting from outer loop and ending with the
  !>              innermost loop
  LOGICAL FUNCTION tt_contract_4_5_1(o,no,t1,n1,t2,n2,fac,n,order)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(1),order(5,3),n(5)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1))
  real(realk),intent(IN)    :: fac
  !
  integer :: i1,i2,i3,i4,i5
  
  tt_contract_4_5_1 = .TRUE.
  IF (sum(abs(order(2:5,2)-(/4,3,2,1/))).EQ.0) THEN
    IF (sum(abs(order(5:5,3)-(/1/))).EQ.0) THEN ! 43210 54321 00001
      call tt_contract_4_5_1_4321_1(o,no,t1,n1,t2,n2,fac,n)
    ELSE
      tt_contract_4_5_1 = .FALSE.
    ENDIF
  ELSE
    tt_contract_4_5_1 = .FALSE.
  ENDIF
  END FUNCTION tt_contract_4_5_1

  !> \brief Contracts a 5-index tensor with a 1-index tensor to form a 4-index
  !>        tensor for order 43210 054321 00001
  !> \author S. Reine       
  !> \date 14-11-2018
  !> \param o     Output 4-index tensor
  !> \param no    Dimensions of o
  !> \param t1    5-index contraction tensor
  !> \param t2    1-index contraction tensor
  !> \param n1    Dimensions of t1
  !> \param n2    Dimensions of t2
  !> \param fac   Contraction factor
  !> \param n     Dimensions according to order of contraction
  SUBROUTINE tt_contract_4_5_1_4321_1(o,no,t1,n1,t2,n2,fac,n)
  implicit none
  integer,intent(IN)        :: no(4),n1(5),n2(1),n(5)
  real(realk),intent(INOUT) :: o(no(1),no(2),no(3),no(4))
  real(realk),intent(IN)    :: t1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)    :: t2(n2(1))
  real(realk),intent(IN)    :: fac
  !
  integer               :: i1,i2,i3,i4,i5
  real(realk)           :: tmp
  real(realk),parameter :: zero = 0E0_realk
  
  DO i5=1,n(1)
   DO i4=1,n(2)
    DO i3=1,n(3)
     DO i2=1,n(4)
      tmp = zero
      DO i1=1,n(5)
       tmp = tmp + t1(i1,i2,i3,i4,i5) * t2(i1)
      ENDDO
      o(i2,i3,i4,i5) = o(i2,i3,i4,i5) + fac*tmp
     ENDDO
    ENDDO
   ENDDO
  ENDDO
  END SUBROUTINE tt_contract_4_5_1_4321_1

  !> \brief daxby for a subblock of a 1-dimensional tensors
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  !> \param order Swapping order
  LOGICAL FUNCTION tt_axpby_elms_subblock_1(elms1,elms2,n,n1,s1,n2,s2,a,order)
  implicit none
  integer,intent(IN)          :: n(1),n1(1),s1(1),n2(1),s2(1),order(1)
  real(realk),intent(INOUT)   :: elms1(n1(1))
  real(realk),intent(IN)      :: elms2(n2(1))
  real(realk),intent(IN)      :: a
  !
  integer :: i1
  !
  tt_axpby_elms_subblock_1 = .TRUE.
  DO i1=0,n(1)-1
    !$OMP ATOMIC UPDATE
    elms1(s1(1)+i1) = elms1(s1(1)+i1) + a * elms2(s2(1)+i1)
    !$OMP END ATOMIC
  ENDDO
  END FUNCTION tt_axpby_elms_subblock_1

  !> \brief daxby for a subblock of a 2-dimensional tensors
  !> \author S. Reine       
  !> \date 2019-09-30
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  !> \param order Swapping order, (/1,2/) means the same order
  LOGICAL FUNCTION tt_axpby_elms_subblock_2(elms1,elms2,n,n1,s1,n2,s2,a,order)
  implicit none
  integer,intent(IN)          :: n(2),n1(2),s1(2),n2(2),s2(2),order(2)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2))
  real(realk),intent(IN)      :: a
  !
  integer :: i1,i2
  !
  tt_axpby_elms_subblock_2 = .TRUE.
  IF (sum(abs(order(1:2) - (/1,2/))).EQ.0) THEN
    IF (n(1).EQ.1) THEN
       DO i2=0,n(2)-1
        !$OMP ATOMIC UPDATE
        elms1(s1(1),s1(2)+i2) = elms1(s1(1),s1(2)+i2) &
      &    + a * elms2(s2(1),s2(2)+i2)
        !$OMP END ATOMIC
       ENDDO
    ELSE
       DO i2=0,n(2)-1
        DO i1=0,n(1)-1
         !$OMP ATOMIC UPDATE
         elms1(s1(1)+i1,s1(2)+i2) = elms1(s1(1)+i1,s1(2)+i2) &
       &    + a * elms2(s2(1)+i1,s2(2)+i2)
         !$OMP END ATOMIC
        ENDDO
       ENDDO
    ENDIF
  ELSE
    tt_axpby_elms_subblock_2 = .FALSE.
  ENDIF
  END FUNCTION tt_axpby_elms_subblock_2

  !> \brief daxby for a subblock of a 3-dimensional tensors
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  !> \param order Swapping order, (/1,2,3/) means the same order
  LOGICAL FUNCTION tt_axpby_elms_subblock_3(elms1,elms2,n,n1,s1,n2,s2,a,order)
  implicit none
  integer,intent(IN)          :: n(3),n1(3),s1(3),n2(3),s2(3),order(3)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3))
  real(realk),intent(IN)      :: a
  !
  integer :: i1,i2,i3
  !
  tt_axpby_elms_subblock_3 = .TRUE.
  IF (sum(abs(order(1:3) - (/1,2,3/))).EQ.0) THEN
    IF (n(1).EQ.1) THEN
      IF (n(2).EQ.1) THEN ! Two innermost loops over single element
        DO i3=0,n(3)-1
          !$OMP ATOMIC UPDATE
          elms1(s1(1),s1(2),s1(3)+i3) = elms1(s1(1),s1(2),s1(3)+i3) &
     &       + a * elms2(s2(1),s2(2),s2(3)+i3)
          !$OMP END ATOMIC
        ENDDO
      ELSE ! Innermost loop over single element
        DO i3=0,n(3)-1
         DO i2=0,n(2)-1
          !$OMP ATOMIC UPDATE
          elms1(s1(1),s1(2)+i2,s1(3)+i3) = elms1(s1(1),s1(2)+i2,s1(3)+i3) &
        &    + a * elms2(s2(1),s2(2)+i2,s2(3)+i3)
          !$OMP END ATOMIC
         ENDDO
        ENDDO
      ENDIF
    ELSE
      DO i3=0,n(3)-1
       DO i2=0,n(2)-1
        DO i1=0,n(1)-1
         !$OMP ATOMIC UPDATE
         elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3) = elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3) &
       &    + a * elms2(s2(1)+i1,s2(2)+i2,s2(3)+i3)
         !$OMP END ATOMIC
        ENDDO
       ENDDO
      ENDDO
    ENDIF
  ELSE
    tt_axpby_elms_subblock_3 = .FALSE.
  ENDIF
  END FUNCTION tt_axpby_elms_subblock_3

  !> \brief daxby for a subblock of a 4-dimensional tensors
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  !> \param order Swapping order
  LOGICAL FUNCTION tt_axpby_elms_subblock_4(elms1,elms2,n,n1,s1,n2,s2,a,order)
  implicit none
  integer,intent(IN)          :: n(4),n1(4),s1(4),n2(4),s2(4),order(4)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3),n1(4))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3),n2(4))
  real(realk),intent(IN)      :: a
  !
  tt_axpby_elms_subblock_4 = .TRUE.
  IF (sum(abs(order(1:4) - (/1,2,3,4/))).EQ.0) THEN
    call tt_axpby_elms_subblock_4_1234(elms1,elms2,n,n1,s1,n2,s2,a)
  ELSEIF (sum(abs(order(1:4) - (/2,1,3,4/))).EQ.0) THEN
    call tt_axpby_elms_subblock_4_2134(elms1,elms2,n,n1,s1,n2,s2,a)
  ELSEIF (sum(abs(order(1:4) - (/3,1,2,4/))).EQ.0) THEN
    call tt_axpby_elms_subblock_4_3124(elms1,elms2,n,n1,s1,n2,s2,a)
  ELSE
    tt_axpby_elms_subblock_4 = .FALSE.
  ENDIF
  END FUNCTION tt_axpby_elms_subblock_4

  !> \brief daxby for a subblock of a 4-dimensional tensors, same output
  !>        ordering
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  SUBROUTINE tt_axpby_elms_subblock_4_1234(elms1,elms2,n,n1,s1,n2,s2,a)
  implicit none
  integer,intent(IN)          :: n(4),n1(4),s1(4),n2(4),s2(4)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3),n1(4))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3),n2(4))
  real(realk),intent(IN)      :: a
  integer :: i1,i2,i3,i4
  real(realk),parameter :: one = 1E0_realk
  IF (n(1).EQ.1) THEN
   IF (n(2).EQ.1) THEN
    IF (n(3).EQ.1) THEN
     DO i4=0,n(4)-1
      !$OMP ATOMIC UPDATE
      elms1(s1(1),s1(2),s1(3),s1(4)+i4) = elms1(s1(1),s1(2),s1(3),s1(4)+i4) &
     &    + a * elms2(s2(1),s2(2),s2(3),s2(4)+i4)
      !$OMP END ATOMIC
     ENDDO
    ELSE
     DO i4=0,n(4)-1
      DO i3=0,n(3)-1
       !$OMP ATOMIC UPDATE
       elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4) = elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4) &
      &    + a * elms2(s2(1),s2(2),s2(3)+i3,s2(4)+i4)
       !$OMP END ATOMIC
      ENDDO
     ENDDO
    ENDIF
   ELSE
    DO i4=0,n(4)-1
     DO i3=0,n(3)-1
      DO i2=0,n(2)-1
       !$OMP ATOMIC UPDATE
       elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4) = elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4) &
      &    + a * elms2(s2(1),s2(2)+i2,s2(3)+i3,s2(4)+i4)
       !$OMP END ATOMIC
      ENDDO
     ENDDO
    ENDDO
   ENDIF
  ELSE
   DO i4=0,n(4)-1
    DO i3=0,n(3)-1
     DO i2=0,n(2)-1
      DO i1=0,n(1)-1
       !$OMP ATOMIC UPDATE
       elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4) = elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4) &
      &    + a * elms2(s2(1)+i1,s2(2)+i2,s2(3)+i3,s2(4)+i4)
       !$OMP END ATOMIC
      ENDDO
     ENDDO
    ENDDO
   ENDDO
  ENDIF
  END SUBROUTINE tt_axpby_elms_subblock_4_1234

  !> \brief daxby for a subblock of a 4-dimensional tensors, swap ordering for
  !>        first and second row
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  SUBROUTINE tt_axpby_elms_subblock_4_2134(elms1,elms2,n,n1,s1,n2,s2,a)
  implicit none
  integer,intent(IN)          :: n(4),n1(4),s1(4),n2(4),s2(4)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3),n1(4))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3),n2(4))
  real(realk),intent(IN)      :: a
  integer :: i1,i2,i3,i4
  IF (n(1).EQ.1) THEN
   IF (n(2).EQ.1) THEN
    IF (n(3).EQ.1) THEN
     DO i4=0,n(4)-1
      !$OMP ATOMIC UPDATE
      elms1(s1(1),s1(2),s1(3),s1(4)+i4) = elms1(s1(1),s1(2),s1(3),s1(4)+i4) &
     &    + a * elms2(s2(2),s2(1),s2(3),s2(4)+i4)
      !$OMP END ATOMIC
     ENDDO
    ELSE
     DO i4=0,n(4)-1
      DO i3=0,n(3)-1
       !$OMP ATOMIC UPDATE
       elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4) = elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4) &
      &    + a * elms2(s2(2),s2(1),s2(3)+i3,s2(4)+i4)
       !$OMP END ATOMIC
      ENDDO
     ENDDO
    ENDIF
   ELSE
    DO i4=0,n(4)-1
     DO i3=0,n(3)-1
      DO i2=0,n(2)-1
       !$OMP ATOMIC UPDATE
       elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4) = elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4) &
      &    + a * elms2(s2(2)+i2,s2(1),s2(3)+i3,s2(4)+i4)
       !$OMP END ATOMIC
      ENDDO
     ENDDO
    ENDDO
   ENDIF
  ELSE
   DO i4=0,n(4)-1
    DO i3=0,n(3)-1
     DO i2=0,n(2)-1
      DO i1=0,n(1)-1
       !$OMP ATOMIC UPDATE
       elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4) = elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4) &
      &    + a * elms2(s2(2)+i2,s2(1)+i1,s2(3)+i3,s2(4)+i4)
       !$OMP END ATOMIC
      ENDDO
     ENDDO
    ENDDO
   ENDDO
  ENDIF
  END SUBROUTINE tt_axpby_elms_subblock_4_2134

  !> \brief daxby for a subblock of a 4-dimensional tensors, swap ordering for
  !>        first and second row
  !> \author S. Reine       
  !> \date 14-11-2018
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  SUBROUTINE tt_axpby_elms_subblock_4_3124(elms1,elms2,n,n1,s1,n2,s2,a)
  implicit none
  integer,intent(IN)          :: n(4),n1(4),s1(4),n2(4),s2(4)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3),n1(4))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3),n2(4))
  real(realk),intent(IN)      :: a
  integer :: i1,i2,i3,i4
  IF (n(1).EQ.1) THEN
   IF (n(2).EQ.1) THEN
    IF (n(3).EQ.1) THEN
     DO i4=0,n(4)-1
      !$OMP ATOMIC UPDATE
      elms1(s1(1),s1(2),s1(3),s1(4)+i4) = elms1(s1(1),s1(2),s1(3),s1(4)+i4) &
     &    + a * elms2(s2(3),s2(1),s2(2),s2(4)+i4)
      !$OMP END ATOMIC
     ENDDO
    ELSE
     DO i4=0,n(4)-1
      DO i3=0,n(3)-1
       !$OMP ATOMIC UPDATE
       elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4) = elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4) &
      &    + a * elms2(s2(3)+i3,s2(1),s2(2),s2(4)+i4)
       !$OMP END ATOMIC
      ENDDO
     ENDDO
    ENDIF
   ELSE
    DO i4=0,n(4)-1
     DO i3=0,n(3)-1
      DO i2=0,n(2)-1
       !$OMP ATOMIC UPDATE
       elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4) = elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4) &
      &    + a * elms2(s2(3)+i3,s2(1),s2(2)+i2,s2(4)+i4)
       !$OMP END ATOMIC
      ENDDO
     ENDDO
    ENDDO
   ENDIF
  ELSE
   DO i4=0,n(4)-1
    DO i3=0,n(3)-1
     DO i2=0,n(2)-1
      DO i1=0,n(1)-1
       !$OMP ATOMIC UPDATE
       elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4) = elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4) &
      &    + a * elms2(s2(3)+i3,s2(1)+i1,s2(2)+i2,s2(4)+i4)
       !$OMP END ATOMIC
      ENDDO
     ENDDO
    ENDDO
   ENDDO
  ENDIF
  END SUBROUTINE tt_axpby_elms_subblock_4_3124

  !> \brief daxby for a subblock of a 5-dimensional tensors
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  !> \param order Swapping order
  LOGICAL FUNCTION tt_axpby_elms_subblock_5(elms1,elms2,n,n1,s1,n2,s2,a,order)
  implicit none
  integer,intent(IN)          :: n(5),n1(5),s1(5),n2(5),s2(5),order(5)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3),n2(4),n2(5))
  real(realk),intent(IN)      :: a
  !
  tt_axpby_elms_subblock_5 = .TRUE.
  !IF (sum(abs(order(1:5) - (/1,2,3,4,5/))).EQ.0) THEN
  !  call tt_axpby_elms_subblock_5_12345(elms1,elms2,n,n1,s1,n2,s2,a)
  IF (sum(abs(order(1:5) - (/3,4,1,2,5/))).EQ.0) THEN
    call tt_axpby_elms_subblock_5_34125(elms1,elms2,n,n1,s1,n2,s2,a)
  ELSE IF (sum(abs(order(1:5) - (/3,4,2,1,5/))).EQ.0) THEN
    call tt_axpby_elms_subblock_5_34215(elms1,elms2,n,n1,s1,n2,s2,a)
  ELSE IF (sum(abs(order(1:5) - (/1,2,3,4,5/))).EQ.0) THEN
    call tt_axpby_elms_subblock_5_12345(elms1,elms2,n,n1,s1,n2,s2,a)
  ELSE IF (sum(abs(order(1:5) - (/2,1,3,4,5/))).EQ.0) THEN
    call tt_axpby_elms_subblock_5_21345(elms1,elms2,n,n1,s1,n2,s2,a)
  ELSE IF (sum(abs(order(1:5) - (/3,1,2,4,5/))).EQ.0) THEN
    call tt_axpby_elms_subblock_5_31245(elms1,elms2,n,n1,s1,n2,s2,a)
  ELSE
    tt_axpby_elms_subblock_5 = .FALSE.
  ENDIF

  END FUNCTION tt_axpby_elms_subblock_5

  !> \brief daxby for a subblock of a 5-dimensional tensors, for order 34125
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  SUBROUTINE tt_axpby_elms_subblock_5_34125(elms1,elms2,n,n1,s1,n2,s2,a)
  implicit none
  integer,intent(IN)          :: n(5),n1(5),s1(5),n2(5),s2(5)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3),n2(4),n2(5))
  real(realk),intent(IN)      :: a
  integer :: i1,i2,i3,i4,i5
  real(realk),parameter :: one = 1E0_realk
  IF (n(1).EQ.1) THEN
   IF (n(2).EQ.1) THEN
    IF (n(3).EQ.1) THEN
     IF (n(4).EQ.1) THEN
      DO i5=0,n(5)-1
       !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5) = elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5) &
        &    + a * elms2(s2(3),s2(4),s2(1),s2(2),s2(5)+i5)
       !$OMP END ATOMIC
      ENDDO
     ELSE !n(4).NE.1
      DO i5=0,n(5)-1
       DO i4=0,n(4)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(3),s2(4)+i4,s2(1),s2(2),s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDIF
    ELSE !n3.NE.1
     DO i5=0,n(5)-1
      DO i4=0,n(4)-1
       DO i3=0,n(3)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(3)+i3,s2(4)+i4,s2(1),s2(2),s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDIF
   ELSE !n2.NE.1
    DO i5=0,n(5)-1
     DO i4=0,n(4)-1
      DO i3=0,n(3)-1
       DO i2=0,n(2)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(3)+i3,s2(4)+i4,s2(1),s2(2)+i2,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDIF
  ELSE !n1.NE.1
   DO i5=0,n(5)-1
    DO i4=0,n(4)-1
     DO i3=0,n(3)-1
      DO i2=0,n(2)-1
       DO i1=0,n(1)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(3)+i3,s2(4)+i4,s2(1)+i1,s2(2)+i2,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDDO
  ENDIF
  END SUBROUTINE tt_axpby_elms_subblock_5_34125

  !> \brief daxby for a subblock of a 5-dimensional tensors, for order 34125
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  SUBROUTINE tt_axpby_elms_subblock_5_34215(elms1,elms2,n,n1,s1,n2,s2,a)
  implicit none
  integer,intent(IN)          :: n(5),n1(5),s1(5),n2(5),s2(5)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3),n2(4),n2(5))
  real(realk),intent(IN)      :: a
  integer :: i1,i2,i3,i4,i5
  real(realk),parameter :: one = 1E0_realk
  IF (n(1).EQ.1) THEN
   IF (n(2).EQ.1) THEN
    IF (n(3).EQ.1) THEN
     IF (n(4).EQ.1) THEN
      DO i5=0,n(5)-1
       !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5) = elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5) &
        &    + a * elms2(s2(3),s2(4),s2(2),s2(1),s2(5)+i5)
       !$OMP END ATOMIC
      ENDDO
     ELSE !n(4).NE.1
      DO i5=0,n(5)-1
       DO i4=0,n(4)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(3),s2(4)+i4,s2(2),s2(1),s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDIF
    ELSE !n3.NE.1
     DO i5=0,n(5)-1
      DO i4=0,n(4)-1
       DO i3=0,n(3)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(3)+i3,s2(4)+i4,s2(2),s2(1),s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDIF
   ELSE !n2.NE.1
    DO i5=0,n(5)-1
     DO i4=0,n(4)-1
      DO i3=0,n(3)-1
       DO i2=0,n(2)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(3)+i3,s2(4)+i4,s2(2)+i2,s2(1),s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDIF
  ELSE !n1.NE.1
   DO i5=0,n(5)-1
    DO i4=0,n(4)-1
     DO i3=0,n(3)-1
      DO i2=0,n(2)-1
       DO i1=0,n(1)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(3)+i3,s2(4)+i4,s2(2)+i2,s2(1)+i1,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDDO
  ENDIF
  END SUBROUTINE tt_axpby_elms_subblock_5_34215

  !> \brief daxby for a subblock of a 5-dimensional tensors, for order 12345
  !> \author S. Reine       
  !> \date 14-11-2018
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  SUBROUTINE tt_axpby_elms_subblock_5_12345(elms1,elms2,n,n1,s1,n2,s2,a)
  implicit none
  integer,intent(IN)          :: n(5),n1(5),s1(5),n2(5),s2(5)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3),n2(4),n2(5))
  real(realk),intent(IN)      :: a
  integer :: i1,i2,i3,i4,i5
  real(realk),parameter :: one = 1E0_realk
  IF (n(1).EQ.1) THEN
   IF (n(2).EQ.1) THEN
    IF (n(3).EQ.1) THEN
     IF (n(4).EQ.1) THEN
      DO i5=0,n(5)-1
       !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5) = elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5) &
        &    + a * elms2(s2(1),s2(2),s2(3),s2(4),s2(5)+i5)
       !$OMP END ATOMIC
      ENDDO
     ELSE !n(4).NE.1
      DO i5=0,n(5)-1
       DO i4=0,n(4)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(1),s2(2),s2(3),s2(4)+i4,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDIF
    ELSE !n3.NE.1
     DO i5=0,n(5)-1
      DO i4=0,n(4)-1
       DO i3=0,n(3)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(1),s2(2),s2(3)+i3,s2(4)+i4,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDIF
   ELSE !n2.NE.1
    DO i5=0,n(5)-1
     DO i4=0,n(4)-1
      DO i3=0,n(3)-1
       DO i2=0,n(2)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(1),s2(2)+i2,s2(3)+i3,s2(4)+i4,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDIF
  ELSE !n1.NE.1
   DO i5=0,n(5)-1
    DO i4=0,n(4)-1
     DO i3=0,n(3)-1
      DO i2=0,n(2)-1
       DO i1=0,n(1)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(1)+i1,s2(2)+i2,s2(3)+i3,s2(4)+i4,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDDO
  ENDIF
  END SUBROUTINE tt_axpby_elms_subblock_5_12345

  !> \brief daxby for a subblock of a 5-dimensional tensors, for order 21345
  !> \author S. Reine       
  !> \date 30-11-2019
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  SUBROUTINE tt_axpby_elms_subblock_5_21345(elms1,elms2,n,n1,s1,n2,s2,a)
  implicit none
  integer,intent(IN)          :: n(5),n1(5),s1(5),n2(5),s2(5)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3),n2(4),n2(5))
  real(realk),intent(IN)      :: a
  integer :: i1,i2,i3,i4,i5
  real(realk),parameter :: one = 1E0_realk
  IF (n(1).EQ.1) THEN
   IF (n(2).EQ.1) THEN
    IF (n(3).EQ.1) THEN
     IF (n(4).EQ.1) THEN
      DO i5=0,n(5)-1
       !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5) = elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5) &
        &    + a * elms2(s2(1),s2(2),s2(3),s2(4),s2(5)+i5)
       !$OMP END ATOMIC
      ENDDO
     ELSE !n(4).NE.1
      DO i5=0,n(5)-1
       DO i4=0,n(4)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(1),s2(2),s2(3),s2(4)+i4,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDIF
    ELSE !n3.NE.1
     DO i5=0,n(5)-1
      DO i4=0,n(4)-1
       DO i3=0,n(3)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(1),s2(2),s2(3)+i3,s2(4)+i4,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDIF
   ELSE !n2.NE.1
    DO i5=0,n(5)-1
     DO i4=0,n(4)-1
      DO i3=0,n(3)-1
       DO i2=0,n(2)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(2)+i2,s2(1),s2(3)+i3,s2(4)+i4,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDIF
  ELSE !n1.NE.1
   DO i5=0,n(5)-1
    DO i4=0,n(4)-1
     DO i3=0,n(3)-1
      DO i2=0,n(2)-1
       DO i1=0,n(1)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(2)+i2,s2(1)+i1,s2(3)+i3,s2(4)+i4,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDDO
  ENDIF
  END SUBROUTINE tt_axpby_elms_subblock_5_21345

  !> \brief daxby for a subblock of a 5-dimensional tensors, for order 21345
  !> \author S. Reine       
  !> \date 11-10-2019
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  SUBROUTINE tt_axpby_elms_subblock_5_31245(elms1,elms2,n,n1,s1,n2,s2,a)
  implicit none
  integer,intent(IN)          :: n(5),n1(5),s1(5),n2(5),s2(5)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3),n1(4),n1(5))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3),n2(4),n2(5))
  real(realk),intent(IN)      :: a
  integer :: i1,i2,i3,i4,i5
  real(realk),parameter :: one = 1E0_realk
  IF (n(1).EQ.1) THEN
   IF (n(2).EQ.1) THEN
    IF (n(3).EQ.1) THEN
     IF (n(4).EQ.1) THEN
      DO i5=0,n(5)-1
       !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5) = elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5) &
        &    + a * elms2(s2(1),s2(2),s2(3),s2(4),s2(5)+i5)
       !$OMP END ATOMIC
      ENDDO
     ELSE !n(4).NE.1
      DO i5=0,n(5)-1
       DO i4=0,n(4)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(1),s2(2),s2(3),s2(4)+i4,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDIF
    ELSE !n3.NE.1
     DO i5=0,n(5)-1
      DO i4=0,n(4)-1
       DO i3=0,n(3)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(1),s2(2),s2(2)+i2,s2(4)+i4,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDIF
   ELSE !n2.NE.1
    DO i5=0,n(5)-1
     DO i4=0,n(4)-1
      DO i3=0,n(3)-1
       DO i2=0,n(2)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(3)+i3,s2(1),s2(2)+i2,s2(4)+i4,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDIF
  ELSE !n1.NE.1
   DO i5=0,n(5)-1
    DO i4=0,n(4)-1
     DO i3=0,n(3)-1
      DO i2=0,n(2)-1
       DO i1=0,n(1)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) = elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5) &
        &    + a * elms2(s2(3)+i3,s2(1)+i1,s2(2)+i2,s2(4)+i4,s2(5)+i5)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDDO
  ENDIF
  END SUBROUTINE tt_axpby_elms_subblock_5_31245

  !> \brief daxby for a subblock of a 6-dimensional tensors
  !> \author S. Reine       
  !> \date 2019-09-27
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  !> \param order Swapping order
  LOGICAL FUNCTION tt_axpby_elms_subblock_6(elms1,elms2,n,n1,s1,n2,s2,a,order)
  implicit none
  integer,intent(IN)          :: n(6),n1(6),s1(6),n2(6),s2(6),order(6)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3),n1(4),n1(5),n1(6))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3),n2(4),n2(5),n2(6))
  real(realk),intent(IN)      :: a
  
  tt_axpby_elms_subblock_6 = .TRUE.
  IF (sum(abs(order(1:6) - (/3,4,1,2,5,6/))).EQ.0) THEN
    call tt_axpby_elms_subblock_6_341256(elms1,elms2,n,n1,s1,n2,s2,a)
  ELSE IF (sum(abs(order(1:6) - (/3,4,2,1,5,6/))).EQ.0) THEN
    call tt_axpby_elms_subblock_6_342156(elms1,elms2,n,n1,s1,n2,s2,a)
  ELSE IF (sum(abs(order(1:6) - (/1,2,3,4,5,6/))).EQ.0) THEN
    call tt_axpby_elms_subblock_6_123456(elms1,elms2,n,n1,s1,n2,s2,a)
  ELSE
    tt_axpby_elms_subblock_6 = .FALSE.
  ENDIF

  END FUNCTION tt_axpby_elms_subblock_6

  !> \brief daxby for a subblock of a 6-dimensional tensors, for order 341256
  !> \author S. Reine       
  !> \date 2019-09-27
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  SUBROUTINE tt_axpby_elms_subblock_6_341256(elms1,elms2,n,n1,s1,n2,s2,a)
  implicit none
  integer,intent(IN)          :: n(6),n1(6),s1(6),n2(6),s2(6)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3),n1(4),n1(5),n1(6))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3),n2(4),n2(5),n2(6))
  real(realk),intent(IN)      :: a
  integer :: i1,i2,i3,i4,i5,i6
  real(realk),parameter :: one = 1E0_realk
  IF (n(1).EQ.1) THEN
   IF (n(2).EQ.1) THEN
    IF (n(3).EQ.1) THEN
     IF (n(4).EQ.1) THEN
      IF (n(5).EQ.1) THEN
        DO i6=0,n(6)-1
         !$OMP ATOMIC UPDATE
           elms1(s1(1),s1(2),s1(3),s1(4),s1(5),s1(6)+i6) = elms1(s1(1),s1(2),s1(3),s1(4),s1(5),s1(6)+i6) &
          &    + a * elms2(s2(3),s2(4),s2(1),s2(2),s2(5),s2(6)+i6)
         !$OMP END ATOMIC
        ENDDO
      ELSE !n(5).NE.1
       DO i6=0,n(6)-1
        DO i5=0,n(5)-1
         !$OMP ATOMIC UPDATE
           elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5,s1(6)+i6) = elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5,s1(6)+i6) &
          &    + a * elms2(s2(3),s2(4),s2(1),s2(2),s2(5)+i5,s2(6)+i6)
         !$OMP END ATOMIC
        ENDDO
       ENDDO
      ENDIF
     ELSE !n(4).NE.1
      DO i6=0,n(6)-1
       DO i5=0,n(5)-1
        DO i4=0,n(4)-1
         !$OMP ATOMIC UPDATE
          elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5,s1(6)+i6) = elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5,s1(6)+i6) &
        &     + a * elms2(s2(3),s2(4)+i4,s2(1),s2(2),s2(5)+i5,s2(6)+i6)
         !$OMP END ATOMIC
        ENDDO
       ENDDO
      ENDDO
     ENDIF
    ELSE !n3.NE.1
     DO i6=0,n(6)-1
      DO i5=0,n(5)-1
       DO i4=0,n(4)-1
        DO i3=0,n(3)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) = elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) &
        &    + a * elms2(s2(3)+i3,s2(4)+i4,s2(1),s2(2),s2(5)+i5,s2(6)+i6)
        !$OMP END ATOMIC
        ENDDO
       ENDDO
      ENDDO
     ENDDO
    ENDIF
   ELSE !n2.NE.1
    DO i6=0,n(6)-1
     DO i5=0,n(5)-1
      DO i4=0,n(4)-1
       DO i3=0,n(3)-1
        DO i2=0,n(2)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) = elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) &
        &    + a * elms2(s2(3)+i3,s2(4)+i4,s2(1),s2(2)+i2,s2(5)+i5,s2(6)+i6)
        !$OMP END ATOMIC
        ENDDO
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDIF
  ELSE !n1.NE.1
   DO i6=0,n(6)-1
    DO i5=0,n(5)-1
     DO i4=0,n(4)-1
      DO i3=0,n(3)-1
       DO i2=0,n(2)-1
        DO i1=0,n(1)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) = &
        &    elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) &
        &    + a * elms2(s2(3)+i3,s2(4)+i4,s2(1)+i1,s2(2)+i2,s2(5)+i5,s2(6)+i6)
        !$OMP END ATOMIC
        ENDDO
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDDO
  ENDIF
  END SUBROUTINE tt_axpby_elms_subblock_6_341256

  !> \brief daxby for a subblock of a 6-dimensional tensors, for order 341256
  !> \author S. Reine       
  !> \date 2019-09-27
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  SUBROUTINE tt_axpby_elms_subblock_6_342156(elms1,elms2,n,n1,s1,n2,s2,a)
  implicit none
  integer,intent(IN)          :: n(6),n1(6),s1(6),n2(6),s2(6)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3),n1(4),n1(5),n1(6))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3),n2(4),n2(5),n2(6))
  real(realk),intent(IN)      :: a
  integer :: i1,i2,i3,i4,i5,i6
  real(realk),parameter :: one = 1E0_realk
  IF (n(1).EQ.1) THEN
   IF (n(2).EQ.1) THEN
    IF (n(3).EQ.1) THEN
     IF (n(4).EQ.1) THEN
      IF (n(5).EQ.1) THEN
        DO i6=0,n(6)-1
         !$OMP ATOMIC UPDATE
           elms1(s1(1),s1(2),s1(3),s1(4),s1(5),s1(6)+i6) = elms1(s1(1),s1(2),s1(3),s1(4),s1(5),s1(6)+i6) &
          &    + a * elms2(s2(3),s2(4),s2(1),s2(2),s2(5),s2(6)+i6)
         !$OMP END ATOMIC
        ENDDO
      ELSE !n(5).NE.1
       DO i6=0,n(6)-1
        DO i5=0,n(5)-1
         !$OMP ATOMIC UPDATE
           elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5,s1(6)+i6) = elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5,s1(6)+i6) &
          &    + a * elms2(s2(3),s2(4),s2(1),s2(2),s2(5)+i5,s2(6)+i6)
         !$OMP END ATOMIC
        ENDDO
       ENDDO
      ENDIF
     ELSE !n(4).NE.1
      DO i6=0,n(6)-1
       DO i5=0,n(5)-1
        DO i4=0,n(4)-1
         !$OMP ATOMIC UPDATE
          elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5,s1(6)+i6) = elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5,s1(6)+i6) &
        &     + a * elms2(s2(3),s2(4)+i4,s2(1),s2(2),s2(5)+i5,s2(6)+i6)
         !$OMP END ATOMIC
        ENDDO
       ENDDO
      ENDDO
     ENDIF
    ELSE !n3.NE.1
     DO i6=0,n(6)-1
      DO i5=0,n(5)-1
       DO i4=0,n(4)-1
        DO i3=0,n(3)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) = elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) &
        &    + a * elms2(s2(3)+i3,s2(4)+i4,s2(1),s2(2),s2(5)+i5,s2(6)+i6)
        !$OMP END ATOMIC
        ENDDO
       ENDDO
      ENDDO
     ENDDO
    ENDIF
   ELSE !n2.NE.1
    DO i6=0,n(6)-1
     DO i5=0,n(5)-1
      DO i4=0,n(4)-1
       DO i3=0,n(3)-1
        DO i2=0,n(2)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) = elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) &
        &    + a * elms2(s2(3)+i3,s2(4)+i4,s2(2)+i2,s2(1),s2(5)+i5,s2(6)+i6)
        !$OMP END ATOMIC
        ENDDO
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDIF
  ELSE !n1.NE.1
   DO i6=0,n(6)-1
    DO i5=0,n(5)-1
     DO i4=0,n(4)-1
      DO i3=0,n(3)-1
       DO i2=0,n(2)-1
        DO i1=0,n(1)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) = &
        &    elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) &
        &    + a * elms2(s2(3)+i3,s2(4)+i4,s2(2)+i2,s2(1)+i1,s2(5)+i5,s2(6)+i6)
        !$OMP END ATOMIC
        ENDDO
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDDO
  ENDIF
  END SUBROUTINE tt_axpby_elms_subblock_6_342156

  !> \brief daxby for a subblock of a 6-dimensional tensors, for order 123456
  !> \author S. Reine       
  !> \date 11-10-2019
  !> \param elms1 Elements of the output tensor
  !> \param elms2 Elements of the tensor to be copied
  !> \param n     Dimensions of subblock, according to the order of output
  !> \param n1    Full dimensions of the output tensor
  !> \param n2    Full dimensions of the tensor to be scaled and copied
  !> \param s1    Start indeces the subblock for the output tensor
  !> \param s2    Start indeces the subblock for the tensor to be copied
  !> \param a     Scaling factor
  SUBROUTINE tt_axpby_elms_subblock_6_123456(elms1,elms2,n,n1,s1,n2,s2,a)
  implicit none
  integer,intent(IN)          :: n(6),n1(6),s1(6),n2(6),s2(6)
  real(realk),intent(INOUT)   :: elms1(n1(1),n1(2),n1(3),n1(4),n1(5),n1(6))
  real(realk),intent(IN)      :: elms2(n2(1),n2(2),n2(3),n2(4),n2(5),n2(6))
  real(realk),intent(IN)      :: a
  integer :: i1,i2,i3,i4,i5,i6
  real(realk),parameter :: one = 1E0_realk
  IF (n(1).EQ.1) THEN
   IF (n(2).EQ.1) THEN
    IF (n(3).EQ.1) THEN
     IF (n(4).EQ.1) THEN
      IF (n(5).EQ.1) THEN
       DO i6=0,n(6)-1
        !$OMP ATOMIC UPDATE
          elms1(s1(1),s1(2),s1(3),s1(4),s1(5),s1(6)+i6) = elms1(s1(1),s1(2),s1(3),s1(4),s1(5),s1(6)+i6) &
         &    + a * elms2(s2(1),s2(2),s2(3),s2(4),s2(5),s2(6)+i6)
        !$OMP END ATOMIC
       ENDDO
      ELSE
       DO i6=0,n(6)-1
       DO i5=0,n(5)-1
        !$OMP ATOMIC UPDATE
          elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5,s1(6)+i6) = elms1(s1(1),s1(2),s1(3),s1(4),s1(5)+i5,s1(6)+i6) &
         &    + a * elms2(s2(1),s2(2),s2(3),s2(4),s2(5)+i5,s2(6)+i6)
        !$OMP END ATOMIC
       ENDDO
       ENDDO
      ENDIF
     ELSE !n(4).NE.1
      DO i6=0,n(6)-1
      DO i5=0,n(5)-1
       DO i4=0,n(4)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5,s1(6)+i6) = elms1(s1(1),s1(2),s1(3),s1(4)+i4,s1(5)+i5,s1(6)+i6) &
        &    + a * elms2(s2(1),s2(2),s2(3),s2(4)+i4,s2(5)+i5,s2(6)+i6)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
      ENDDO
     ENDIF
    ELSE !n3.NE.1
     DO i6=0,n(6)-1
     DO i5=0,n(5)-1
      DO i4=0,n(4)-1
       DO i3=0,n(3)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) = elms1(s1(1),s1(2),s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) &
        &    + a * elms2(s2(1),s2(2),s2(3)+i3,s2(4)+i4,s2(5)+i5,s2(6)+i6)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
     ENDDO
    ENDIF
   ELSE !n2.NE.1
    DO i6=0,n(6)-1
    DO i5=0,n(5)-1
     DO i4=0,n(4)-1
      DO i3=0,n(3)-1
       DO i2=0,n(2)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) = elms1(s1(1),s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) &
        &    + a * elms2(s2(1),s2(2)+i2,s2(3)+i3,s2(4)+i4,s2(5)+i5,s2(6)+i6)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDDO
    ENDDO
   ENDIF
  ELSE !n1.NE.1
   DO i6=0,n(6)-1
   DO i5=0,n(5)-1
    DO i4=0,n(4)-1
     DO i3=0,n(3)-1
      DO i2=0,n(2)-1
       DO i1=0,n(1)-1
        !$OMP ATOMIC UPDATE
         elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) &
     &     = elms1(s1(1)+i1,s1(2)+i2,s1(3)+i3,s1(4)+i4,s1(5)+i5,s1(6)+i6) &
        &    + a * elms2(s2(1)+i1,s2(2)+i2,s2(3)+i3,s2(4)+i4,s2(5)+i5,s2(6)+i6)
        !$OMP END ATOMIC
       ENDDO
      ENDDO
     ENDDO
    ENDDO
   ENDDO
   ENDDO
  ENDIF
  END SUBROUTINE tt_axpby_elms_subblock_6_123456

  !> \brief Recursive (and slow) general daxby for a subblock of two ndim-dimensional tensors
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param elms1     Elements of the output tensor
  !> \param elms2     Elements of the tensor to be copied
  !> \param ndim      The number of dimensions
  !> \param n         Dimensions of subblock, according to the order of output
  !> \param n1        Full dimensions of the output tensor
  !> \param n2        Full dimensions of the tensor to be scaled and copied
  !> \param s1        Start indeces the subblock for the output tensor
  !> \param s2        Start indeces the subblock for the tensor to be copied
  !> \param idim      The current dimension, starting from ndim and going down to 1
  !>                  (when the actual daxby is carried out)
  !> \param ind       Subblock loop inceces
  !> \param a         Scaling factor
  !> \param b         Redundant here
  !> \param order     Swapping order
  !> \param single_AO Specifies single index for one of the dimensions
  !> \param single1   Specifies the single index for the output tensor
  !> \param single1   Specifies the single index for the tensor to be scaled and
  !>                  copied
  RECURSIVE SUBROUTINE tt_axpby_elms_subblock_loop(elms1,elms2,ndim,n,n1,s1,n2,s2,idim,ind,a,b,order,single_AO,single1,single2)
  implicit none
  real(realk),pointer         :: elms1(:),elms2(:)
  integer,intent(IN)          :: ndim,idim
  integer,intent(IN)          :: n(ndim),n1(ndim),s1(ndim),n2(ndim),s2(ndim),order(ndim)
  integer,intent(INOUT)       :: ind(ndim)
  real(realk),intent(IN)      :: a,b
  integer,intent(IN),optional :: single_AO,single1,single2
  
  !
  integer :: i,j,off1,off2,inc2,num1,num2,s,e,single_off
  real(realk),parameter :: one = 1D0

  !Sets up start and end of orbital loop index. For single_AO loop is limited to only one 
  !element (single1,single2) for the given tensor dimension (single_AO)
  s = 1
  e = n(idim)
  IF (present(single_AO)) THEN
    IF (idim.EQ.single_AO) THEN
      s = single1
      e = single1
    ENDIF
  ENDIF

  IF (idim.EQ.1) THEN !Innermost loop, actual copying here
    !Set up pointer to elms1 (increment is always 1)
    off1 = s1(1)-1  !pointer to elms1(:,i(2),i(3),...)
    num1 = n1(1) 
    DO i=2,ndim 
      off1 = off1 + num1*(s1(i)+ind(i)-2)
      num1=num1*n1(i)
    ENDDO
    !Set up pointer and increment to elms2
    off2 = 0
    num2 = 1
    ind(1) = 0
    DO i=1,ndim
      single_off = 0
      IF (present(single_AO).AND.present(single2)) THEN
        IF (single_AO.EQ.order(i)) single_off = single2-single1
      ENDIF
      IF (i.EQ.1) THEN
        off2 = off2 + num2*(s2(i)+single_off+ind(order(i))-1)
      ELSE
        off2 = off2 + num2*(s2(i)+single_off+ind(order(i))-2)
      ENDIF
      IF (order(i).EQ.1) inc2=num2
      !num2=num2*n2(order(i))
      num2=num2*n2(i)
    ENDDO
    !scale elms1 with b and add elms2 multiplied with a 
    DO i=s,e
      !$OMP ATOMIC UPDATE
      elms1(i+off1) = elms1(i+off1) + a*elms2(i*inc2+off2)
      !$OMP END ATOMIC
    ENDDO
  ELSE
    DO i=s,e !Single loop per call and update indeces according to the current increment
     ind(idim) = i
      call tt_axpby_elms_subblock_loop(elms1,elms2,ndim,n,n1,s1,n2,s2,idim-1,ind,a,b,order,single_AO,single1,single2)
    ENDDO
  ENDIF
  END SUBROUTINE tt_axpby_elms_subblock_loop

  !> \brief Recursive (and slow) general contraction routine
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param o         Output tensor
  !> \param no        Dimensions of o
  !> \param dimo      The number of dimensions of o
  !> \param t1        4-index contraction tensor
  !> \param t2        1-index contraction tensor
  !> \param n1        Dimensions of t1
  !> \param n2        Dimensions of t2
  !> \param dim1      The number of dimensions of t1
  !> \param dim2      The number of dimensions of t2
  !> \param fac       Contraction factor
  !> \param n         Dimensions according to order of contraction
  !> \param order     The order of the contraction, by specifying the index of o,
  !>                  t1 and tt2 starting from outer loop and ending with the
  !>                  innermost loop
  !> \param ind       Subblock loop inceces
  !> \param i         The current dimension, starting from ndim and going down to 1
  !>                  (when the actual daxby is carried out)
  !> \param ncontract The total number of dimentions to loop over (free and
  !>                  contraction indeces)
  RECURSIVE SUBROUTINE tt_contract_full_loop(o,no,dimo,t1,n1,dim1,t2,n2,dim2,fac,order,n,ind,i,nContract)
  implicit none
  real(realk),intent(INOUT) :: o(no)
  integer,intent(INOUT)     :: ind(nContract)
  real(realk),intent(IN)    :: t1(n1),t2(n2)
  integer,intent(IN)        :: no,n1,n2,dimo,dim1,dim2,i,nContract
  real(realk),intent(IN)    :: fac
  integer,intent(IN)        :: order(nContract,3),n(nContract)
  !
  integer :: j,offo,off1,off2,inco,inc1,inc2
  IF (i.EQ.nContract) THEN
    ind(i) = 0
    call get_inc_off(offo,inco,order,n,ind,1,nContract,dimo)
    call get_inc_off(off1,inc1,order,n,ind,2,nContract,dim1)
    call get_inc_off(off2,inc2,order,n,ind,3,nContract,dim2)
    DO j=1,n(i)
      o(offo+inco*j) = o(offo+inco*j) + fac*t1(off1+inc1*j)*t2(off2+inc2*j)
    ENDDO
  ELSE
    DO j=1,n(i)
      ind(i) = j
      CALL tt_contract_full_loop(o,no,dimo,t1,n1,dim1,t2,n2,dim2,fac,order,n,ind,i+1,nContract)
    ENDDO
  ENDIF
  
  END SUBROUTINE tt_contract_full_loop

  !> \brief Calculates the offset and increment for the innermost contraction
  !>        for given tensor
  !> \author S. Reine       
  !> \date 2016-2018
  !> \param off       the offset for the first element
  !> \param inc       the increment between each element
  !> \param order     The order of the contraction, by specifying the index of o,
  !>                  t1 and tt2 starting from outer loop and ending with the
  !>                  innermost loop
  !> \param n         Dimensions according to order of contraction
  !> \param ind       Subblock loop inceces
  !> \param i         The innermost dimension
  !> \param ncontract The total number of dimentions to loop over (free and
  !>                  contraction indeces)
  !> \param ndim      The number of dimensions of the tensor
  SUBROUTINE get_inc_off(off,inc,order,n,ind,i,nContract,ndim)
  implicit none
  Integer,intent(OUT) :: off,inc
  Integer,intent(IN)  :: order(nContract,3),n(nContract),ind(nContract),i,nContract,ndim
  !
  Integer :: j,k,mult

  off = 0
  inc = 0
  mult = 1
  DO j=1,ndim
    DO k=1,nContract
      IF (order(k,i).EQ.j) THEN
        IF (k.EQ.nContract) THEN
          inc = mult
          IF (j.NE.1) off = off - mult
        ELSE IF (j.EQ.1) THEN
          off = off+ind(k)
        ELSE
          off = off + (ind(k)-1)*mult
        ENDIF
        mult = mult*n(k)
        EXIT !k-loop
      ENDIF
    ENDDO
  ENDDO
  
  END SUBROUTINE get_inc_off

END MODULE thermiteTensor_contract
