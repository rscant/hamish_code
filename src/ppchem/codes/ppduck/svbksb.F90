SUBROUTINE svbksb(umatrx,wvectr,vmatrx,msize,nsize,mphys,nphys,  &
                  bvectr,xvectr)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! SVBKSB
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-OCT-2012:  CREATED

! DESCRIPTION
! -----------
! SOLVES A.X = B USING THE SINGULAR VALUE DECOMPOSITION OF THE MATRIX

! IN THE FORM A = U.W.V^T

! INPUT:
! MATRIX UMATRX(MSIZE,NSIZE) OF PHYSICAL DIMENSIONS MPHYS,NPHYS
! MATRIX VMATRX(NSIZE,NSIZE) OF PHYSICAL DIMENSIONS NPHYS,NPHYS
! VECTOR WMATRX(NSIZE) OF PHYSICAL DIMENSION NPHYS
! VECTOR BMATRX(NSIZE) OF PHYSICAL DIMENSION NPHYS

! OUTPUT:
! VECTOR XVECTR(NSIZE) OF PHYSICAL DIMENSION NPHYS

! BASED ON NUMERICAL RECIPES SUBROUTINE SVDCMP

! *****************************************************************************


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: zero = 0.0D0
INTEGER, PARAMETER :: nmax = 500


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)             :: umatrx(mphys,nphys)
DOUBLE PRECISION, INTENT(IN)             :: wvectr(nphys)
DOUBLE PRECISION, INTENT(IN)             :: vmatrx(nphys,nphys)
INTEGER, INTENT(IN)                      :: msize
INTEGER, INTENT(IN)                      :: nsize
INTEGER, INTENT(IN)                      :: mphys
INTEGER, INTENT(IN)                      :: nphys
DOUBLE PRECISION, INTENT(IN)             :: bvectr(mphys)
DOUBLE PRECISION, INTENT(OUT)            :: xvectr(nphys)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: tmp(nmax)
DOUBLE PRECISION :: svar
INTEGER :: ic,jc,jj


! BEGIN
! =====
! CALCULATE U^T.B
DO jc = 1,nsize
  svar = zero
! NONZERO RESULT ONLY IF W(J) IS NONZERO
  IF(wvectr(jc) /= zero)THEN
    DO ic = 1,msize
      svar = svar + umatrx(ic,jc)*bvectr(ic)
    END DO
!   THIS IS THE DIVIDE BY W(J)
    svar = svar/wvectr(jc)
  END IF
  tmp(jc) = svar
END DO

! MATRIX MULTIPLY BY V TO GET THE ANSWER
DO jc = 1,nsize
  svar = zero
  DO jj = 1,nsize
    svar = svar + vmatrx(jc,jj)*tmp(jj)
  END DO
  xvectr(jc) = svar
END DO


RETURN
END SUBROUTINE svbksb
