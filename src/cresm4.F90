SUBROUTINE cresm4(smindd,smindu,sminde,smindy)

! *****************************************************************************

! CRESM4
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-FEB-2025:  CREATED
! 31-MAY-2026:  UA BUG FIX NSPEC

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES SMOOTHNESS INDICATORS
! FOURTH ORDER

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: smitol = 1.0D-20
DOUBLE PRECISION, PARAMETER :: ctspow = 6.0D0
DOUBLE PRECISION, PARAMETER :: ctspar = 1.0D-6


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN OUT)  :: smindd(0:nfacmx)
DOUBLE PRECISION, INTENT(IN OUT)  :: smindu(ncmpmx,0:nfacmx)
DOUBLE PRECISION, INTENT(IN OUT)  :: sminde(0:nfacmx)
DOUBLE PRECISION, INTENT(IN OUT)  :: smindy(nspcmx,0:nfacmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: weigty(nspcmx,0:nfacmx)
DOUBLE PRECISION :: deltcy(nspcmx,0:nfacmx)
DOUBLE PRECISION :: gammcy(nspcmx,0:nfacmx)
DOUBLE PRECISION :: weigtu(ncmpmx,0:nfacmx)
DOUBLE PRECISION :: deltcu(ncmpmx,0:nfacmx)
DOUBLE PRECISION :: gammcu(ncmpmx,0:nfacmx)
DOUBLE PRECISION :: weigtd(0:nfacmx),weigte(0:nfacmx)
DOUBLE PRECISION :: deltcd(0:nfacmx),deltce(0:nfacmx)
DOUBLE PRECISION :: gammcd(0:nfacmx),gammce(0:nfacmx)
DOUBLE PRECISION :: delsmy(nspcmx)
DOUBLE PRECISION :: delsmu(ncmpmx)
DOUBLE PRECISION :: delsmd,delsme
DOUBLE PRECISION :: gamsmy(nspcmx)
DOUBLE PRECISION :: gamsmu(ncmpmx)
DOUBLE PRECISION :: gamsmd,gamsme
DOUBLE PRECISION :: fornow
INTEGER :: jsecno,jndsmi,jkpoly,jkpol1,jkpol2,jcomp,jspec


! =============================================================================

! BEGIN
! =====

! =============================================================================

! SMOOTHNESS INDICATORS FOR THE CENTRAL STENCIL
smindd(0) = zero
smindu(1:ncomp,0) = zero
sminde(0) = zero
smindy(1:nspec,0) = zero

DO jndsmi = 1, nndsm4

  jkpol1 = indsm4(1,jndsmi)
  jkpol2 = indsm4(2,jndsmi)
  smindd(0) = smindd(0) + bsimat(jndsmi)*pcoefd(jkpol1)*pcoefd(jkpol2)
  DO jcomp = 1, ncomp
    smindu(jcomp,0) = smindu(jcomp,0)  &
      + bsimat(jndsmi)*pcoefu(jkpol1,jcomp)*pcoefu(jkpol2,jcomp)
  END DO
  sminde(0) = sminde(0) + bsimat(jndsmi)*pcoefe(jkpol1)*pcoefe(jkpol2)
  DO jspec = 1, nspec
    smindy(jspec,0) = smindy(jspec,0)  &
      + bsimat(jndsmi)*pcoefy(jkpol1,jspec)*pcoefy(jkpol2,jspec)
  END DO

END DO

! =============================================================================

! TENO
! ----

! NORMALISE THE SMOOTHNESS INDICATORS
gamsmd = zero
gamsmu = zero
gamsme = zero
gamsmy = zero

gammcd = zero
gammcu = zero
gammce = zero
gammcy = zero

DO jsecno = 0, nface

  fornow = smindd(jsecno) + smitol
  fornow = EXP(-ctspow*LOG(fornow))
  gammcd(jsecno) = fornow
  gamsmd = gamsmd + gammcd(jsecno)

  DO jcomp = 1, ncomp
    fornow = smindu(jcomp,jsecno) + smitol
    fornow = EXP(-ctspow*LOG(fornow))
    gammcu(jcomp,jsecno) = fornow
    gamsmu(jcomp) = gamsmu(jcomp) + gammcu(jcomp,jsecno)
  END DO

  fornow = sminde(jsecno) + smitol
  fornow = EXP(-ctspow*LOG(fornow))
  gammce(jsecno) = fornow
  gamsme = gamsme + gammce(jsecno)

! UA BUG FIX NSPEC
!  DO jspec = 1, ncomp
  DO jspec = 1, nspec
    fornow = smindy(jspec,jsecno) + smitol
    fornow = EXP(-ctspow*LOG(fornow))
    gammcy(jspec,jsecno) = fornow
    gamsmy(jspec) = gamsmy(jspec) + gammcy(jspec,jsecno)
  END DO

END DO

! -----------------------------------------------------------------------------

! TENO WEIGHTS AND MEASURES
weigtd = zero
weigtu = zero
weigte = zero
weigty = zero

delsmd = zero
delsmu = zero
delsme = zero
delsmy = zero

deltcd = zero
deltcu = zero
deltce = zero
deltcy = zero

IF(gammcd(0) < ctspar*gamsmd)THEN
  DO jsecno = 1, nface
    IF(gammcd(jsecno) >= ctspar*gamsmd)deltcd(jsecno) = one
    delsmd = delsmd + deltcd(jsecno)
  END DO
  pcoefd(0:npcfmx) = zero
  DO jsecno = 1, nface
    weigtd(jsecno) = deltcd(jsecno)/delsmd
    DO jkpoly = 0, npcac2
      pcoefd(jkpoly) = pcoefd(jkpoly) + weigtd(jsecno)*pcosfd(jkpoly,jsecno)
    END DO
  END DO
END IF

DO jcomp = 1, ncomp
  IF(gammcu(jcomp,0) < ctspar*gamsmu(jcomp))THEN
    DO jsecno = 1, nface
      IF(gammcu(jcomp,jsecno) >= ctspar*gamsmu(jcomp))deltcu(jcomp,jsecno)=one
      delsmu(jcomp) = delsmu(jcomp) + deltcu(jcomp,jsecno)
    END DO
    pcoefu(0:npcfmx,jcomp) = zero
    DO jsecno = 1, nface
      weigtu(jcomp,jsecno) = deltcu(jcomp,jsecno)/delsmu(jcomp)
      DO jkpoly = 0, npcac2
        pcoefu(jkpoly,jcomp) = pcoefu(jkpoly,jcomp)  &
                             + weigtu(jcomp,jsecno)*pcosfu(jkpoly,jcomp,jsecno)
      END DO
    END DO
  END IF
END DO

IF(gammce(0) < ctspar*gamsme)THEN
  DO jsecno = 1, nface
    IF(gammce(jsecno) >= ctspar*gamsme)deltce(jsecno) = one
    delsme = delsme + deltce(jsecno)
  END DO
  pcoefe(0:npcfmx) = zero
  DO jsecno = 1, nface
    weigte(jsecno) = deltce(jsecno)/delsme
    DO jkpoly = 0, npcac2
      pcoefe(jkpoly) = pcoefe(jkpoly) + weigte(jsecno)*pcosfe(jkpoly,jsecno)
    END DO
  END DO
END IF

DO jspec = 1, nspec
  IF(gammcy(jspec,0) < ctspar*gamsmy(jspec))THEN
    DO jsecno = 1, nface
      IF(gammcy(jspec,jsecno) >= ctspar*gamsmy(jspec))deltcy(jspec,jsecno)=one
      delsmy(jspec) = delsmy(jspec) + deltcy(jspec,jsecno)
    END DO
    pcoefy(0:npcfmx,jspec) = zero
    DO jsecno = 1, nface
      weigty(jspec,jsecno) = deltcy(jspec,jsecno)/delsmy(jspec)
      DO jkpoly = 0, npcac2
        pcoefy(jkpoly,jspec) = pcoefy(jkpoly,jspec)  &
                             + weigty(jspec,jsecno)*pcosfy(jkpoly,jspec,jsecno)
      END DO
    END DO
  END IF
END DO

! =============================================================================


RETURN
END SUBROUTINE cresm4
