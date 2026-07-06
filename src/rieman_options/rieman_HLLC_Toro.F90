SUBROUTINE rieman(devall,uevall,pevall,yevall,gammal,aevall,  &
                  devalr,uevalr,pevalr,yevalr,gammar,aevalr,  &
                  devalf,uevalf,pevalf,yevalf,idirn)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-29  Time: 10:22:56


! *****************************************************************************

! RIEMAN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
!
! CHANGE RECORD
! -------------
! 19-OCT-2014:  CREATED
! 28-FEB-2025:  RSC UPDATED FOR EXTRA PERFORMANCE
! 26-MAY-2026:  UA INTRODUCED HLLC SOLVER (BASED ON TORO ET AL 1994 SHOCK WAVES)
!
! DESCRIPTION
! -----------
! DNS CODE HAMISH
! HLLC APPROXIMATE RIEMANN SOLVER
!
! Notes:
!   This routine preserves the original RIEMAN interface.  It returns an
!   approximate face primitive state sampled from the HLLC wave pattern.  The
!   caller-facing pressure convention is unchanged: pevall/pevalr enter as
!   HAMISH relative pressures, while the internal HLLC calculation uses absolute
!   pressure p + prefer.  Unlike the exact-solver implementation, pevall and
!   pevalr are not modified in-place.
!
! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: tinyhllc = 1.0D-14


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)             :: devall
DOUBLE PRECISION, INTENT(IN)             :: uevall(ncmpmx)
DOUBLE PRECISION, INTENT(IN OUT)         :: pevall
DOUBLE PRECISION, INTENT(IN)             :: yevall(nspcmx)
DOUBLE PRECISION, INTENT(IN)             :: gammal
DOUBLE PRECISION, INTENT(IN)             :: aevall
DOUBLE PRECISION, INTENT(IN)             :: devalr
DOUBLE PRECISION, INTENT(IN)             :: uevalr(ncmpmx)
DOUBLE PRECISION, INTENT(IN OUT)         :: pevalr
DOUBLE PRECISION, INTENT(IN)             :: yevalr(nspcmx)
DOUBLE PRECISION, INTENT(IN)             :: gammar
DOUBLE PRECISION, INTENT(IN)             :: aevalr
DOUBLE PRECISION, INTENT(OUT)            :: devalf
DOUBLE PRECISION, INTENT(OUT)            :: uevalf(ncmpmx)
DOUBLE PRECISION, INTENT(OUT)            :: pevalf
DOUBLE PRECISION, INTENT(OUT)            :: yevalf(nspcmx)
INTEGER, INTENT(IN)                      :: idirn


! LOCAL DATA
! ==========
DOUBLE PRECISION :: pleft,prght
DOUBLE PRECISION :: unleft,unrght
DOUBLE PRECISION :: slwave,srwave,smwave
DOUBLE PRECISION :: denom,pstar
DOUBLE PRECISION :: rhostr
DOUBLE PRECISION :: pstar_l,pstar_r
DOUBLE PRECISION :: qleft,qrght
INTEGER :: icomp,jspec


! BEGIN
! =====

! Convert HAMISH relative pressures to absolute pressures for the Riemann solve.
pleft = pevall + prefer
prght = pevalr + prefer

! Guard only the internal calculation against non-positive reconstructed pressure.
! The returned pressure remains in the original relative-pressure convention.
pleft = MAX(pleft,tinyhllc)
prght = MAX(prght,tinyhllc)

unleft = uevall(idirn)
unrght = uevalr(idirn)

! Toro-style HLLC wave-speed estimate.  First form a positive PVRS pressure
! estimate, then use shock/rarefaction q-factors to set SL and SR.
pstar = half*(pleft + prght) - half*(unrght - unleft)  &
       * half*(devall + devalr) * half*(aevall + aevalr)
pstar = MAX(pstar,tinyhllc)

IF(pstar <= pleft)THEN
  qleft = one
ELSE
  qleft = SQRT(one + half*(gammal + one)/gammal*(pstar/pleft - one))
END IF

IF(pstar <= prght)THEN
  qrght = one
ELSE
  qrght = SQRT(one + half*(gammar + one)/gammar*(pstar/prght - one))
END IF

slwave = unleft - aevall*qleft
srwave = unrght + aevalr*qrght

! Contact-wave speed from Rankine-Hugoniot conditions.
denom = devall*(slwave-unleft) - devalr*(srwave-unrght)
IF(ABS(denom) <= tinyhllc)THEN
  smwave = half*(unleft+unrght)
ELSE
  smwave = (prght - pleft + devall*unleft*(slwave-unleft)  &
            - devalr*unrght*(srwave-unrght))/denom
END IF

! HLLC star pressure from the left and right contact relations.  The average
! only removes round-off asymmetry; analytically the two values are identical.
pstar_l = pleft + devall*(slwave-unleft)*(smwave-unleft)
pstar_r = prght + devalr*(srwave-unrght)*(smwave-unrght)
pstar = half*(pstar_l+pstar_r)
pstar = MAX(pstar,tinyhllc)

! Sample the HLLC wave pattern at x/t = 0 and return a primitive face state.
IF(zero <= slwave)THEN

! Left data state.
  devalf = devall
  DO icomp = 1,ncomp
    uevalf(icomp) = uevall(icomp)
  END DO
  pevalf = pleft
  DO jspec = 1,nspec
    yevalf(jspec) = yevall(jspec)
  END DO

ELSE IF(zero <= smwave)THEN

! Left star state.
  denom = slwave - smwave
  IF(ABS(denom) <= tinyhllc)THEN
    rhostr = devall
  ELSE
    rhostr = devall*(slwave-unleft)/denom
  END IF
  devalf = MAX(rhostr,tinyhllc)
  DO icomp = 1,ncomp
    uevalf(icomp) = uevall(icomp)
  END DO
  uevalf(idirn) = smwave
  pevalf = pstar
  DO jspec = 1,nspec
    yevalf(jspec) = yevall(jspec)
  END DO

ELSE IF(zero <= srwave)THEN

! Right star state.
  denom = srwave - smwave
  IF(ABS(denom) <= tinyhllc)THEN
    rhostr = devalr
  ELSE
    rhostr = devalr*(srwave-unrght)/denom
  END IF
  devalf = MAX(rhostr,tinyhllc)
  DO icomp = 1,ncomp
    uevalf(icomp) = uevalr(icomp)
  END DO
  uevalf(idirn) = smwave
  pevalf = pstar
  DO jspec = 1,nspec
    yevalf(jspec) = yevalr(jspec)
  END DO

ELSE

! Right data state.
  devalf = devalr
  DO icomp = 1,ncomp
    uevalf(icomp) = uevalr(icomp)
  END DO
  pevalf = prght
  DO jspec = 1,nspec
    yevalf(jspec) = yevalr(jspec)
  END DO

END IF

! Restore HAMISH relative pressure convention for the returned face pressure.
pevalf = pevalf - prefer

RETURN
END SUBROUTINE rieman
