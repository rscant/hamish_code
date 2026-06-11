SUBROUTINE svdcmp(amatrx,msize,nsize,mphys,nphys,wvectr,vmatrx)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! SVDCMP
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-OCT-2012:  CREATED
! 22-JUL-2024:  RSC UPDATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! COMPUTES THE SINGULAR VALUE DECOMPOSITION OF A MATRIX

! IN THE FORM A = U.W.V^T

! INPUT:
! MATRIX amatrx(msize,nsize) OF PHYSICAL DIMENSIONS mphys,nphys

! OUTPUT:
! MATRIX U(msize,nsize) STORED IN amatrx
! MATRIX W = DIAG(nsize) STORED AS wvectr OF PHYSICAL DIMENSION nphys
! MATRIX V(nsize,nsize) (NOT THE TRANSPOSE) STORED IN vmatrx(nphys,nphys)

! BASED ON NUMERICAL RECIPES SUBROUTINE SVDCMP

! *****************************************************************************


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: zero = 0.0D0
DOUBLE PRECISION, PARAMETER :: one = 1.0D0
DOUBLE PRECISION, PARAMETER :: two = 2.0D0

INTEGER, PARAMETER :: nmax=500


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN OUT) :: amatrx(mphys,nphys)
INTEGER, INTENT(IN)              :: msize
INTEGER, INTENT(IN)              :: nsize
INTEGER, INTENT(IN)              :: mphys
INTEGER, INTENT(IN)              :: nphys
DOUBLE PRECISION, INTENT(IN OUT) :: wvectr(nphys)
DOUBLE PRECISION, INTENT(IN OUT) :: vmatrx(nphys,nphys)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rv1(nmax)
DOUBLE PRECISION :: anorm,cvar,fvar,gvar,hvar,svar,sscale
DOUBLE PRECISION :: xvar,yvar,zvar
DOUBLE PRECISION :: ovscal,ovgvar,ovhvar
INTEGER :: ic,its,jc,jj,kc,lc,nm


! BEGIN
! =====

! =============================================================================

! HOUSEHOLDER REDUCTION TO BIDIAGONAL FORM
! ----------------------------------------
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
      ovscal = one/sscale
      DO kc = ic,msize
        amatrx(kc,ic) = amatrx(kc,ic)*ovscal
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
      ovscal = one/sscale
      DO kc = lc,nsize
        amatrx(ic,kc) = amatrx(ic,kc)*ovscal
        svar = svar + amatrx(ic,kc)*amatrx(ic,kc)
      END DO
      fvar = amatrx(ic,lc)
      gvar = -SIGN(SQRT(svar),fvar)
      hvar = fvar*gvar - svar
      amatrx(ic,lc) = fvar - gvar
      ovhvar = one/hvar
      DO kc = lc,nsize
        rv1(kc)=amatrx(ic,kc)*ovhvar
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
      ovgvar = one/gvar
      DO jc = lc,nsize
        vmatrx(jc,ic) = (amatrx(ic,jc)/amatrx(ic,lc))*ovgvar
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
    DO jc = lc,nsize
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

! =============================================================================

! DIAGONALIZATION OF THE BIDIAGONAL FORM
! --------------------------------------

! LOOP OVER SINGULAR VALUES
nm = 1
DO kc = nsize,1,-1

! LOOP OVER ALLOWED ITERATIONS
  DO its = 1,30

!   LOOP OVER TEST FOR SPLITTING
    DO lc = kc,1,-1

      nm = lc-1
!     NOTE THAT RV1(1) IS ALWAYS ZERO
      IF((ABS(rv1(lc))+anorm) == anorm)EXIT
      IF((ABS(wvectr(nm))+anorm) == anorm)THEN

!       CANCELLATION OF RV1(LC) IF LC > 1
        cvar = zero
        svar = one
        DO ic = lc,kc
          fvar = svar*rv1(ic)
          rv1(ic) = cvar*rv1(ic)
          IF((ABS(fvar)+anorm) == anorm)EXIT
          gvar = wvectr(ic)
          hvar = SQRT(fvar*fvar + gvar*gvar)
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
        EXIT
!       CANCELLATION OF RV1(LC) IF LC > 1

      END IF
    END DO
!   LOOP OVER TEST FOR SPLITTING

    zvar = wvectr(kc)
    IF(lc == kc)THEN
!     CONVERGENCE
      IF(zvar < zero)THEN
!       SINGULAR VALUE IS MADE NONNEGATIVE
        wvectr(kc) = -zvar
        DO jc = 1,nsize
          vmatrx(jc,kc) = -vmatrx(jc,kc)
        END DO
      END IF
      EXIT
    END IF

!    IF(ITS.EQ.30)THEN
    IF(its == 50)THEN
      WRITE(6,*)'SVDCMP: no convergence'
      WRITE(6,'(4I7)')msize,nsize,mphys,nphys
      DO ic = 1,msize
        WRITE(6,'(19(1PE15.7))')(amatrx(ic,jc),jc=1,nsize)
      END DO
      WRITE(6,*)
      DO ic = 1,nsize
        WRITE(6,'(1PE15.7)')wvectr(ic)
      END DO
      WRITE(6,*)
      DO ic = 1,nsize
        WRITE(6,'(19(1PE15.7))')(vmatrx(ic,jc),jc=1,nsize)
      END DO
      WRITE(6,*)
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
    gvar = SQRT(one + fvar*fvar)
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
      zvar = SQRT(fvar*fvar + hvar*hvar)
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
      zvar = SQRT(fvar*fvar + hvar*hvar)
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
! LOOP OVER ALLOWED ITERATIONS

END DO
! LOOP OVER SINGULAR VALUES

! =============================================================================


RETURN
END SUBROUTINE svdcmp

