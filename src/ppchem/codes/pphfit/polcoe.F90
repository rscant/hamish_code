SUBROUTINE polcoe(xpoint,ypoint,npoint,acoefs)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! POLCOE
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 18-MAY-2017:  CREATED

! DESCRIPTION
! -----------
! FITS A POLYNOMIAL TO THE CP TRANSPORT DATA FOR PPTHRM

! *****************************************************************************


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: zero = 0.0D0
DOUBLE PRECISION, PARAMETER :: one = 1.0D0
INTEGER, PARAMETER :: nfitmx = 20


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)             :: xpoint(npoint)
DOUBLE PRECISION, INTENT(IN)             :: ypoint(npoint)
INTEGER, INTENT(IN)                      :: npoint
DOUBLE PRECISION, INTENT(OUT)            :: acoefs(npoint)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: svectr(nfitmx)
DOUBLE PRECISION :: phival,bvalue,fratio
INTEGER :: ipoint,jpoint,kpoint


! BEGIN
! =====

! =============================================================================

! INITIALISE
DO ipoint = 1, npoint
  svectr(ipoint) = zero
  acoefs(ipoint) = zero
END DO

! COEFFICIENTS OF LAGRANGE POLYNOMIAL BY RECURRENCE
svectr(npoint) = -xpoint(1)
DO ipoint = 2, npoint
  DO jpoint = npoint+1-ipoint, npoint-1
    svectr(jpoint) = svectr(jpoint) - xpoint(ipoint)*svectr(jpoint+1)
  END DO
  svectr(npoint) = svectr(npoint) - xpoint(ipoint)
END DO

DO jpoint = 1, npoint
  phival = REAL(npoint)
  DO kpoint = npoint-1,1,-1
    phival = REAL(kpoint)*svectr(kpoint+1) + xpoint(jpoint)*phival
  END DO
  fratio = ypoint(jpoint)/phival
  bvalue = one
  DO kpoint = npoint,1,-1
    acoefs(kpoint) = acoefs(kpoint) + bvalue*fratio
    bvalue = svectr(kpoint) + xpoint(jpoint)*bvalue
  END DO
END DO


RETURN
END SUBROUTINE polcoe
