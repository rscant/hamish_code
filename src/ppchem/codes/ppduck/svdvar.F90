SUBROUTINE svdvar(vmatrx,mcoeff,nphys,wvectr,covars,ncovmx)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! SVDVAR
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 29-OCT-2012:  CREATED

! DESCRIPTION
! -----------
! GENERAL LINEAR LEAST-SQUARES FIT
! FINDS VARIANCES AND COVARIANCES OF THE FIT PARAMETERS
! TAKES THE MATRIX V AND VECTOR W FROM THE SVD OF THE DESIGN MATRIX
! RETURNS THE COVARIANCE MATRIX COVARS
! NOTE: MUST HAVE NPHYS >= MCOEFF
!                NCOVMX >= NPOINT

! BASED ON NUMERICAL RECIPES SUBROUTINE SVDVAR

! *****************************************************************************

! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: zero = 0.0D0
DOUBLE PRECISION, PARAMETER :: one = 1.0D0
INTEGER, PARAMETER :: mcofmx = 10


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)             :: vmatrx(nphys,nphys)
INTEGER, INTENT(IN)                      :: mcoeff
INTEGER, INTENT(IN)                      :: nphys
DOUBLE PRECISION, INTENT(IN)             :: wvectr(nphys)
DOUBLE PRECISION, INTENT(OUT)            :: covars(ncovmx,ncovmx)
INTEGER, INTENT(IN)                      :: ncovmx


! LOCAL DATA
! ==========
DOUBLE PRECISION :: ovwsqr(mcofmx)
DOUBLE PRECISION :: varsum
INTEGER :: ic,jc,kc


! BEGIN
! =====
DO ic = 1,mcoeff
  ovwsqr(ic) = zero
  IF(wvectr(ic) /= zero)ovwsqr(ic) = one/(wvectr(ic)*wvectr(ic))
END DO

! SUM CONTRIBUTIONS TO COVARIANCE MATRIX
DO ic = 1,mcoeff
  DO jc = 1,ic
    varsum = zero
    DO kc = 1,mcoeff
      varsum = varsum + vmatrx(ic,kc)*vmatrx(jc,kc)*ovwsqr(kc)
    END DO
    covars(ic,jc) = varsum
    covars(jc,ic) = varsum
  END DO
END DO


RETURN
END SUBROUTINE svdvar
