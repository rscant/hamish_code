FUNCTION erfunc(argmnt)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! ERFUNC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 09-JAN-2005:  CREATED
! 28-FEB-2025:  RSC PROTECTION AGAINST UNDERFLOW

! DESCRIPTION
! -----------
! COMPUTES THE ERROR FUNCTION
! REF: ABRAMOWITZ AND STEGUN p299 sec 7.1.26

! *****************************************************************************


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: zero=0.0D0
DOUBLE PRECISION, PARAMETER :: one=1.0D0
DOUBLE PRECISION, PARAMETER :: half=5.0D-1
DOUBLE PRECISION, PARAMETER :: zvalmx=1.0D1
INTEGER, PARAMETER :: ncoeff = 5
INTEGER, PARAMETER :: ncofm1 = ncoeff-1


! FUNCTION
! ========
DOUBLE PRECISION :: erfunc


! ARGUMENT
! ========
DOUBLE PRECISION, INTENT(IN) :: argmnt


! LOCAL DATA
! ==========
DOUBLE PRECISION :: ecoeff(ncoeff)
DOUBLE PRECISION :: pcoeff
DOUBLE PRECISION :: etotal,zvalue,zvalsq,tvalue
INTEGER :: icoeff


! BEGIN
! =====

! =============================================================================

! SET THE COEFFICIENTS
pcoeff = 0.3275911D0
ecoeff(1) = 0.254829592D0
ecoeff(2) =-0.284496736D0
ecoeff(3) = 1.421413741D0
ecoeff(4) =-1.453152027D0
ecoeff(5) = 1.061405429D0

! EVALUATE ERROR FUNCTION
zvalue = ABS(argmnt)
tvalue = one/(one+pcoeff*zvalue)

etotal = ecoeff(ncoeff)
DO icoeff = ncofm1,1,-1
  etotal = ecoeff(icoeff) + etotal*tvalue
END DO
etotal = etotal*tvalue

zvalsq = zvalue*zvalue
zvalsq = MIN(zvalue,zvalmx)

erfunc = one - etotal*EXP(-zvalsq)
IF(argmnt < zero)erfunc = -erfunc

! =============================================================================


RETURN
END FUNCTION erfunc
