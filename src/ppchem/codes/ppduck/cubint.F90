FUNCTION cubint(xarray,yarray,narray,xreqrd)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! CUBINT
! ======

! AUTHOR
! ------
! R.S.CANT, AFTER NUMERICAL RECIPES

! CHANGE RECORD
! -------------
! 23-JUL-1990: CREATED
! 22-JUL-1994: RSC MODIFIED FOR NEW RUNS AT CTR 1994
! 17-OCT-2012: RSC MODIFIED FOR MOLECULAR TRANSPORT EVALUATION

! DESCRIPTION
! -----------
! EVALUATES THE KNOTS FOR A SPLINE FIT TO MAX. 261 DATA POINTS

! *****************************************************************************


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: zero = 0.0D0
DOUBLE PRECISION, PARAMETER :: one = 1.0D0
DOUBLE PRECISION, PARAMETER :: two = 2.0D0
DOUBLE PRECISION, PARAMETER :: six = 6.0D0
INTEGER, PARAMETER :: nwrkmx = 1000


! RETURN VALUE
! ============
DOUBLE PRECISION :: cubint


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)             :: xarray(narray)
DOUBLE PRECISION, INTENT(IN)             :: yarray(narray)
INTEGER, INTENT(IN)                      :: narray
DOUBLE PRECISION, INTENT(IN)             :: xreqrd


! LOCAL DATA
DOUBLE PRECISION :: sknots(nwrkmx),worksp(nwrkmx)
DOUBLE PRECISION :: supper,wupper,sig,pval
DOUBLE PRECISION :: deltax,acoeff,bcoeff
INTEGER :: icount
INTEGER :: kcount,klo,khi


! BEGIN
! =====

! =============================================================================

! CALCULATE THE KNOTS
! -------------------

! SET NATURAL BCS
sknots(1) = zero
worksp(1) = zero
supper = zero
wupper = zero

! DECOMPOSITION LOOP OF TRID ALGORITHM
DO  icount = 2,narray-1
  sig = (xarray(icount)-xarray(icount-1)) /(xarray(icount+1)-xarray(icount-1))
  pval = sig*sknots(icount-1)+two
  sknots(icount) = (sig-one)/pval
  worksp(icount) = (six*((yarray(icount+1)-yarray(icount))  &
                        /(xarray(icount+1)-xarray(icount))  &
                        -(yarray(icount)-yarray(icount-1))  &
                        /(xarray(icount)-xarray(icount-1)))  &
                        /(xarray(icount+1)-xarray(icount-1))  &
                        -sig*worksp(icount-1))/pval
END DO

sknots(narray) = (wupper-supper*worksp(narray-1))  &
                /(supper*sknots(narray-1)+one)

! BACKSUBSTITUTION
DO  icount = narray-1,1,-1
  sknots(icount) = sknots(icount)*sknots(icount+1)+worksp(icount)
END DO

! =============================================================================

! EVALUATE THE SPLINE
! -------------------

! BISECTION
klo = 1
khi = narray

3000  CONTINUE
IF(khi-klo > 1)THEN
  kcount = (khi+klo)/2
  IF(xarray(kcount) > xreqrd)THEN
    khi = kcount
  ELSE
    klo = kcount
  END IF
  GO TO 3000
END IF
! END OF BISECTION LOOP 3000

deltax = xarray(khi) - xarray(klo)
acoeff = (xarray(khi)-xreqrd)/deltax
bcoeff = (xreqrd-xarray(klo))/deltax

cubint = acoeff*yarray(klo) + bcoeff*yarray(khi)  &
        +((acoeff**3-acoeff)*sknots(klo)  &
         +(bcoeff**3-bcoeff)*sknots(khi))*(deltax**2)/six

! =============================================================================


RETURN
END FUNCTION cubint
