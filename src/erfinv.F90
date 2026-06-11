FUNCTION erfinv(argmnt)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! ERFINV
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-SEP-2018:  CREATED

! DESCRIPTION
! -----------
! COMPUTES THE INVERSE ERROR FUNCTION
! REF: ABRAMOWITZ AND STEGUN p299 sec 7.1.26
! AHEM: ALSO WIKIPEDIA...

! *****************************************************************************


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: one = 1.0D0
DOUBLE PRECISION, PARAMETER :: four = 4.0D0
DOUBLE PRECISION, PARAMETER :: half = 5.0D-1
INTEGER, PARAMETER :: ncoeff = 5
INTEGER, PARAMETER :: ncofm1 = ncoeff-1


! FUNCTION
! ========
DOUBLE PRECISION :: erfinv


! ARGUMENT
! ========
DOUBLE PRECISION, INTENT(IN) :: argmnt


! LOCAL DATA
! ==========
DOUBLE PRECISION :: ccoeff(ncoeff)
DOUBLE PRECISION :: pcoeff
DOUBLE PRECISION :: etotal,tvalue
DOUBLE PRECISION :: pi
INTEGER :: icoeff


! BEGIN
! =====

! =============================================================================

! PI
pi = four*ATAN(one)

! SET THE COEFFICIENTS
pcoeff = half*SQRT(pi)
ccoeff(1) = 1.0D0/1.2D1
ccoeff(2) = 7.0D0/4.80D2
ccoeff(3) = 1.27D2/4.0320D4
ccoeff(4) = 4.369D3/5.806080D6
ccoeff(5) = 3.4807D4/1.82476800D8

! EVALUATE ERROR FUNCTION
tvalue = pi*argmnt*argmnt

etotal = ccoeff(ncoeff)*tvalue
DO icoeff = ncofm1,1,-1
  etotal = ccoeff(icoeff) + etotal*tvalue
END DO
etotal = etotal + one

erfinv = etotal*pcoeff*argmnt

! =============================================================================


RETURN
END FUNCTION erfinv
