FUNCTION pythag(avalue,bvalue)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PYTHAG
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 29-OCT-2012:  CREATED

! DESCRIPTION
! -----------
! COMPUTES (A^2 + B^2)^1/2 WITHOUT DESTRUCTIVE UNDERFLOW OR OVERFLOW

! BASED ON NUMERICAL RECIPES FUNCTION PYTHAG

! *****************************************************************************

! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: zero = 0.0D0
DOUBLE PRECISION, PARAMETER :: one = 1.0D0


! FUNCTION VALUE
! ==============
DOUBLE PRECISION :: pythag


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)             :: avalue
DOUBLE PRECISION, INTENT(IN)             :: bvalue


! LOCAL DATA
! ==========
DOUBLE PRECISION :: absa,absb


! BEGIN
! =====
absa = ABS(avalue)
absb = ABS(bvalue)
IF(absa > absb)THEN
  pythag = absa*SQRT(one+(absb/absa)**2)
ELSE
  IF(absb == zero)THEN
    pythag = zero
  ELSE
    pythag = absb*SQRT(one+(absa/absb)**2)
  END IF
END IF


RETURN
END FUNCTION pythag
