SUBROUTINE svdfit(xpoint,ypoint,sigdev,npoint,acoeff,mcoeff,  &
                  umatrx,vmatrx,wvectr,mphys,nphys,chisqr)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! SVDFIT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-OCT-2012:  CREATED

! DESCRIPTION
! -----------
! DOES A GENERAL LINEAR LEAST-SQUARES FIT
! TO THE DATASET SPECIFIED BY THE NPOINT VALUES (XPOINT,YPOINT)
! USING THE MCOEFF BASIS FUNCTIONS
! SPECIFIED BY THE EXTERNAL SUBROUTINE BFUNCT(XPOINT,ABFUNC,MCOEFF).
! USES SINGULAR VALUE DECOMPOSITION
! RETURNS THE MCOEFF COEFFICIENTS ACOEFF
!       THE GOODNESS-OF-FIT PARAMETER CHISQR
!       THE SVD OF THE DESIGN MATRIX IN UMATRX,VMATRX,WVECTR
! NOTE: MUST HAVE MPHYS >= NPOINT AND NPHYS >= MCOEFF

! BASED ON NUMERICAL RECIPES SUBROUTINE SVDFIT

! *****************************************************************************


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: zero = 0.0D0
DOUBLE PRECISION, PARAMETER :: one = 1.0D0
DOUBLE PRECISION, PARAMETER :: tolsvd = 1.0D-5
INTEGER, PARAMETER :: mcofmx = 10
INTEGER, PARAMETER :: nptmax = 1000


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)             :: xpoint(npoint)
DOUBLE PRECISION, INTENT(IN)             :: ypoint(npoint)
DOUBLE PRECISION, INTENT(IN)             :: sigdev(npoint)
INTEGER, INTENT(IN)                      :: npoint
DOUBLE PRECISION, INTENT(OUT)            :: acoeff(mcoeff)
INTEGER, INTENT(IN)                      :: mcoeff
DOUBLE PRECISION, INTENT(OUT)            :: umatrx(mphys,nphys)
DOUBLE PRECISION, INTENT(OUT)            :: vmatrx(nphys,nphys)
DOUBLE PRECISION, INTENT(OUT)            :: wvectr(nphys)
INTEGER, INTENT(IN)                      :: mphys
INTEGER, INTENT(IN)                      :: nphys
DOUBLE PRECISION, INTENT(OUT)            :: chisqr


! LOCAL DATA
! ==========
DOUBLE PRECISION :: bvectr(nptmax)
DOUBLE PRECISION :: abfunc(mcofmx)
DOUBLE PRECISION :: chisum,thresh,fornow,wvcmax
INTEGER :: ic,jc


! BEGIN
! =====

! ACCUMULATE COEFFICIENTS OF THE FITTING MATRIX
DO ic = 1,npoint
  CALL bfunct(xpoint(ic),abfunc,mcoeff)
  fornow = one/sigdev(ic)
  DO jc = 1,mcoeff
    umatrx(ic,jc) = abfunc(jc)*fornow
  END DO
  bvectr(ic) = ypoint(ic)*fornow
END DO

! SINGULAR VALUE DECOMPOSITION
CALL svdcmp(umatrx,npoint,mcoeff,mphys,nphys,wvectr,vmatrx)

! EDIT THE SINGULAR VALUES, GIVEN TOLSVD
wvcmax = zero
DO jc = 1,mcoeff
  IF(wvectr(jc) > wvcmax)wvcmax = wvectr(jc)
END DO
thresh = tolsvd*wvcmax
DO jc = 1,mcoeff
  IF(wvectr(jc) < thresh)wvectr(jc) = zero
END DO
CALL svbksb(umatrx,wvectr,vmatrx,npoint,mcoeff,mphys,nphys, bvectr,acoeff)

! EVALUATE CHI-SQUARE
chisqr  =  zero
DO ic = 1,npoint
  CALL bfunct(xpoint(ic),abfunc,mcoeff)
  chisum = zero
  DO jc = 1,mcoeff
    chisum = chisum + acoeff(jc)*abfunc(jc)
  END DO
  chisqr  =  chisqr + ((ypoint(ic)-chisum)/sigdev(ic))**2
END DO


RETURN
END SUBROUTINE svdfit
