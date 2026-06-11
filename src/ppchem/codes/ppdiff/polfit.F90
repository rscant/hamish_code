SUBROUTINE polfit(xpoint,ypoint,npoint,nfitmx,  &
                  acoefs,ncoefs,nfcomx,chisqr)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! POLFIT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 07-OCT-2012:  CREATED

! DESCRIPTION
! -----------
! FITS A POLYNOMIAL TO THE MOLECULAR TRANSPORT DATA FOR PPDIFF

! *****************************************************************************


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: zero = 0.0D0
DOUBLE PRECISION, PARAMETER :: one = 1.0D0


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)             :: xpoint(nfitmx)
DOUBLE PRECISION, INTENT(IN)             :: ypoint(nfitmx)
INTEGER, INTENT(IN)                      :: npoint
INTEGER, INTENT(IN)                      :: nfitmx
DOUBLE PRECISION, INTENT(OUT)            :: acoefs(nfcomx)
INTEGER, INTENT(IN)                      :: ncoefs
INTEGER, INTENT(IN)                      :: nfcomx
DOUBLE PRECISION, INTENT(OUT)            :: chisqr


! LOCAL DATA
! ==========
DOUBLE PRECISION :: umatrx(nfitmx,nfcomx)
DOUBLE PRECISION :: vmatrx(nfcomx,nfcomx)
DOUBLE PRECISION :: wvectr(nfcomx)
DOUBLE PRECISION :: sigdev(nfitmx)
INTEGER :: icoeff


! BEGIN
! =====

! =============================================================================

! INITIALISE
! -----------

! PRESET THE "MEASUREMENT ERRORS"
DO ipoint = 1, npoint
  sigdev(ipoint) = one
END DO

! INITIALISE THE COEFFICIENTS
DO icoeff = 1, ncoefs
  acoefs(icoeff) = zero
END DO

! INITIALISE THE GOODNESS-OF-FIT PARAMETER
chisqr = zero

! =============================================================================

! FIT USING SINGULAR VALUE DECOMPOSITION
! --------------------------------------
CALL svdfit(xpoint,ypoint,sigdev,npoint,acoefs,ncoefs,  &
            umatrx,vmatrx,wvectr,nfitmx,nfcomx,chisqr)

! =============================================================================


RETURN
END SUBROUTINE polfit
