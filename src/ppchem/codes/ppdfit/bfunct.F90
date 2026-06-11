SUBROUTINE bfunct(xpoint,abfunc,mcoeff)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! BFUNCT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 13-OCT-2012:  CREATED

! DESCRIPTION
! -----------
! EVALUATES THE FITTING BASIS FUNCTIONS AT A POINT

! *****************************************************************************


! PARAMETER
! =========
DOUBLE PRECISION, PARAMETER :: one = 1.0D0


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)             :: xpoint
DOUBLE PRECISION, INTENT(OUT)            :: abfunc(mcoeff)
INTEGER, INTENT(IN)                      :: mcoeff


! LOCAL DATA
! ==========
DOUBLE PRECISION :: fornow
INTEGER :: ic


! BEGIN
! =====
! BASIS FUNCTIONS ARE MONOMIALS
fornow = one
abfunc(1) = fornow
DO ic = 2, mcoeff
  fornow = fornow*xpoint
  abfunc(ic) = fornow
END DO


RETURN
END SUBROUTINE bfunct
