SUBROUTINE svdcmp(amatrx,msize,nsize,mphys,nphys,wvectr,vmatrx)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! SVDCMP
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-OCT-2012:  CREATED

! DESCRIPTION
! -----------
! COMPUTES THE SINGULAR VALUE DECOMPOSITION OF A MATRIX

! IN THE FORM A = U.W.V^T

! INPUT:
! MATRIX AMATRX(MSIZE,NSIZE) OF PHYSICAL DIMENSIONS MPHYS,NPHYS

! OUTPUT:
! MATRIX U(MSIZE,NSIZE) STORED IN AMATRX
! MATRIX W = DIAG(NSIZE) STORED AS WVECTR OF PHYSICAL DIMENSION NPHYS
! MATRIX V(NSIZE,NSIZE) (NOT THE TRANSPOSE) STORED IN VMATRX(NPHYS,NPHYS)

! BASED ON NUMERICAL RECIPES SUBROUTINE SVDCMP

! *****************************************************************************


! PARAMETERS
! ==========

DOUBLE PRECISION, INTENT(OUT)            :: amatrx(mphys,nphys)
INTEGER, INTENT(IN)                      :: msize
INTEGER, INTENT(IN)                      :: nsize
INTEGER, INTENT(IN OUT)                  :: mphys
INTEGER, INTENT(IN OUT)                  :: nphys
DOUBLE PRECISION, INTENT(OUT)            :: wvectr(nphys)
DOUBLE PRECISION, INTENT(OUT)            :: vmatrx(nphys,nphys)

DOUBLE PRECISION, PARAMETER :: zero = 0.0D0
DOUBLE PRECISION, PARAMETER :: one = 1.0D0
DOUBLE PRECISION, PARAMETER :: two = 2.0D0

INTEGER, PARAMETER :: nmax=500


! ARGUMENTS
! =========






! EXTERNAL FUNCTION
! =================
DOUBLE PRECISION :: pythag
EXTERNAL pythag


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rv1(nmax)
DOUBLE PRECISION :: anorm,cvar,fvar,gvar,hvar,svar,sscale
DOUBLE PRECISION :: xvar,yvar,zvar
INTEGER :: ic,its,jc,jj,kc,lc,nm


! BEGIN
! =====
! HOUSEHOLDER REDUCTION TO BIDIAGONAL FORM
gvar = zero
sscale = zero
anorm = zero
DO ic = 1,nsize
  lc = ic + 1
  rv1(ic) = sscale*gvar
  gvar = zero
  svar = zero
  sscale = zero
  IF(ic <= msize)THEN
    DO kc = ic,msize
      sscale = sscale + ABS(amatrx(kc,ic))
    END DO
    IF(sscale /= zero)THEN
      DO kc = ic,msize
        amatrx(kc,ic) = amatrx(kc,ic)/sscale
        svar = svar + amatrx(kc,ic)*amatrx(kc,ic)
      END DO
      fvar = amatrx(ic,ic)
      gvar = -SIGN(SQRT(svar),fvar)
      hvar = fvar*gvar - svar
      amatrx(ic,ic) = fvar - gvar
      DO jc = lc,nsize
        svar = zero
        DO kc = ic,msize
          svar = svar + amatrx(kc,ic)*amatrx(kc,jc)
        END DO
        fvar = svar/hvar
        DO kc = ic,msize
          amatrx(kc,jc) = amatrx(kc,jc) + fvar*amatrx(kc,ic)
        END DO
      END DO
      DO kc = ic,msize
        amatrx(kc,ic) = sscale*amatrx(kc,ic)
      END DO
    END IF
  END IF
  wvectr(ic) = sscale*gvar
  gvar = zero
  svar = zero
  sscale = zero
  IF((ic <= msize).AND.(ic /= nsize))THEN
    DO kc = lc,nsize
      sscale = sscale + ABS(amatrx(ic,kc))
    END DO
    IF(sscale /= zero)THEN
      DO kc = lc,nsize
        amatrx(ic,kc) = amatrx(ic,kc)/sscale
        svar = svar + amatrx(ic,kc)*amatrx(ic,kc)
      END DO
      fvar = amatrx(ic,lc)
      gvar = -SIGN(SQRT(svar),fvar)
      hvar = fvar*gvar - svar
      amatrx(ic,lc) = fvar - gvar
      DO kc = lc,nsize
        rv1(kc)=amatrx(ic,kc)/hvar
      END DO
      DO jc = lc,msize
        svar = zero
        DO kc = lc,nsize
          svar = svar + amatrx(jc,kc)*amatrx(ic,kc)
        END DO
        DO kc = lc,nsize
          amatrx(jc,kc) = amatrx(jc,kc) + svar*rv1(kc)
        END DO
      END DO
      DO kc = lc,nsize
        amatrx(ic,kc)=sscale*amatrx(ic,kc)
      END DO
    END IF
  END IF
  anorm = MAX(anorm,(ABS(wvectr(ic))+ABS(rv1(ic))))
END DO

! ACCUMULATION OF RIGHT-HAND TRANSFORMATIONS
DO ic = nsize,1,-1
  IF(ic < nsize)THEN
    IF(gvar /= zero)THEN
!     DOUBLE DIVISION TO AVOID POSSIBLE UNDERFLOW
      DO jc = lc,nsize
        vmatrx(jc,ic) = (amatrx(ic,jc)/amatrx(ic,lc))/gvar
      END DO
      DO jc = lc,nsize
        svar = zero
        DO kc = lc,nsize
          svar = svar + amatrx(ic,kc)*vmatrx(kc,jc)
        END DO
        DO kc = lc,nsize
          vmatrx(kc,jc) = vmatrx(kc,jc) + svar*vmatrx(kc,ic)
        END DO
      END DO
    END IF
    DO jc = lc,nsize
      vmatrx(ic,jc) = zero
      vmatrx(jc,ic) = zero
    END DO
  END IF
  vmatrx(ic,ic) = one
  gvar = rv1(ic)
  lc = ic
END DO

! ACCUMULATION OF LEFT-HAND TRANSFORMATIONS
DO ic = MIN(msize,nsize),1,-1
  lc = ic + 1
  gvar = wvectr(ic)
  DO jc = lc,nsize
    amatrx(ic,jc) = zero
  END DO
  IF(gvar /= zero)THEN
    gvar = one/gvar
    DO jc=lc,nsize
      svar = zero
      DO kc = lc,msize
        svar = svar + amatrx(kc,ic)*amatrx(kc,jc)
      END DO
      fvar = (svar/amatrx(ic,ic))*gvar
      DO kc = ic,msize
        amatrx(kc,jc) = amatrx(kc,jc) + fvar*amatrx(kc,ic)
      END DO
    END DO
    DO jc = ic,msize
      amatrx(jc,ic) = amatrx(jc,ic)*gvar
    END DO
  ELSE
    DO jc= ic,msize
      amatrx(jc,ic) = zero
    END DO
  END IF
  amatrx(ic,ic) = amatrx(ic,ic) + one
END DO

! DIAGONALIZATION OF THE BIDIAGONAL FORM
! LOOP OVER SINGULAR VALUES
nm = 1
DO kc = nsize,1,-1
! LOOP OVER ALLOWED ITERATIONS
  DO its = 1,30
    DO lc = kc,1,-1
!     TEST FOR SPLITTING
      nm = lc-1
!     NOTE THAT RV1(1) IS ALWAYS ZERO
      IF((ABS(rv1(lc))+anorm) == anorm) GO TO 2000
      IF((ABS(wvectr(nm))+anorm) == anorm) GO TO 1000
    END DO

!   CANCELLATION OF RV1(LC) IF LC > 1
    1000      cvar = zero
    svar = one
    DO ic = lc,kc
      fvar = svar*rv1(ic)
      rv1(ic) = cvar*rv1(ic)
      IF((ABS(fvar)+anorm) == anorm) GO TO 2000
      gvar = wvectr(ic)
      hvar = pythag(fvar,gvar)
      wvectr(ic) = hvar
      hvar = one/hvar
      cvar =  (gvar*hvar)
      svar = -(fvar*hvar)
      DO jc = 1,msize
        yvar = amatrx(jc,nm)
        zvar = amatrx(jc,ic)
        amatrx(jc,nm) =  (yvar*cvar)+(zvar*svar)
        amatrx(jc,ic) = -(yvar*svar)+(zvar*cvar)
      END DO
    END DO

    2000      zvar = wvectr(kc)
    IF(lc == kc)THEN
!     CONVERGENCEHEN
      IF(zvar < zero)THEN
!       SINGULAR VALUE IS MADE NONNEGATIVE
        wvectr(kc) = -zvar
        DO jc = 1,nsize
          vmatrx(jc,kc) = -vmatrx(jc,kc)
        END DO
      END IF
      GO TO 3000
    END IF
    IF(its == 30)THEN
      WRITE(6,*)'SVDCMP: no convergence'
      STOP
    END IF

!   SHIFT FROM BOTTOM 2-BY-2 MINOR
    xvar = wvectr(lc)
    nm = kc-1
    yvar = wvectr(nm)
    gvar = rv1(nm)
    hvar = rv1(kc)
    fvar = ((yvar-zvar)*(yvar+zvar)  &
        +  (gvar-hvar)*(gvar+hvar))/(two*hvar*yvar)
    gvar = pythag(fvar,one)
    fvar = ((xvar-zvar)*(xvar+zvar)  &
        +  hvar*((yvar/(fvar+SIGN(gvar,fvar)))-hvar))/xvar
!   NEXT QR TRANSFORMATION
    cvar = one
    svar = one
    DO jc = lc,nm
      ic = jc+1
      gvar = rv1(ic)
      yvar = wvectr(ic)
      hvar = svar*gvar
      gvar = cvar*gvar
      zvar = pythag(fvar,hvar)
      rv1(jc) = zvar
      cvar = fvar/zvar
      svar = hvar/zvar
      fvar =  (xvar*cvar)+(gvar*svar)
      gvar = -(xvar*svar)+(gvar*cvar)
      hvar = yvar*svar
      yvar = yvar*cvar
      DO jj = 1,nsize
        xvar = vmatrx(jj,jc)
        zvar = vmatrx(jj,ic)
        vmatrx(jj,jc) =  (xvar*cvar)+(zvar*svar)
        vmatrx(jj,ic) = -(xvar*svar)+(zvar*cvar)
      END DO
      zvar = pythag(fvar,hvar)
      wvectr(jc) = zvar
!     ROTATION CAN BE ARBITRARY IF ZVAR = 0
      IF(zvar /= zero)THEN
        zvar = one/zvar
        cvar = fvar*zvar
        svar = hvar*zvar
      END IF
      fvar =  (cvar*gvar)+(svar*yvar)
      xvar = -(svar*gvar)+(cvar*yvar)
      DO jj = 1,msize
        yvar = amatrx(jj,jc)
        zvar = amatrx(jj,ic)
        amatrx(jj,jc) =  (yvar*cvar)+(zvar*svar)
        amatrx(jj,ic) = -(yvar*svar)+(zvar*cvar)
      END DO
    END DO
    rv1(lc) = zero
    rv1(kc) = fvar
    wvectr(kc) = xvar
  END DO

  3000    CONTINUE

END DO


RETURN
END SUBROUTINE svdcmp

