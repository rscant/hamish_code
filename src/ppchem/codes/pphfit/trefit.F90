SUBROUTINE trefit

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! TREFIT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-MAY-2017:  CREATED

! DESCRIPTION
! -----------
! FILTERS THE THERMOCHEMICAL DATA
! TO USE ONLY A SINGLE TEMPERATURE INTERVAL

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_pphfit
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========


! BEGIN
! =====

! =============================================================================


! PARAMETERS
! ==========
DOUBLE PRECISION :: tsnglo,tsnghi
PARAMETER(tsnglo = 3.0D2, tsnghi = 3.0D3)
DOUBLE PRECISION :: acptol
PARAMETER(acptol = 1.0D-6)
INTEGER :: ntmax
PARAMETER(ntmax = 1000)
INTEGER :: ncpmax
PARAMETER(ncpmax = 15)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: tvalue(ntmax),cpmval(ntmax),cpmdrv(ntmax)
DOUBLE PRECISION :: acoefs(ncpmax)
DOUBLE PRECISION :: ttemp,tlower,tupper,tincrm
DOUBLE PRECISION :: fornow
INTEGER :: ncpcof,ntemps
INTEGER :: ic,ispec,itemp,itint


! BEGIN
! =====

! =============================================================================

! RUN THROUGH ALL SPECIES
DO ispec = 1,nspec

! =============================================================================

! CHECK ORIGINAL COEFFICIENTS ON EACH INTERVAL
! --------------------------------------------

! RUN THROUGH INTERVALS
  WRITE(ncrept,'("Species no:",I5)')ispec
  WRITE(ncrept,*)'Checking original coefficients:'
  DO itint = 1, ntint(ispec)

    ncpcof = ncofcp(itint,ispec) - 2
    tlower = tintlo(itint,ispec)
    tupper = tinthi(itint,ispec)
    tincrm = (tupper - tlower)/REAL(ncpcof-1)
    DO itemp = 1, ncpcof

      tvalue(itemp) = tlower + tincrm*REAL(itemp-1)
      ttemp = tvalue(itemp)

!     MOLAR CP
      fornow = amolcp(ncpoly(itint,ispec),itint,ispec)
      DO ic = ncpom1(itint,ispec),1,-1
        fornow = fornow*ttemp + amolcp(ic,itint,ispec)
      END DO
      cpmval(itemp) = fornow

    END DO

    CALL polcoe(tvalue,cpmval,ncpcof,acoefs)

!   CHECK ORIGINAL COEFFICIENTS
    DO ic = 1, ncpcof

      fornow = amolcp(ic,itint,ispec) - acoefs(ic)
      fornow = ABS(fornow/(amolcp(ic,itint,ispec)+acptol))
      IF(fornow > acptol)THEN
        WRITE(ncrept,*)'PPHFIT: warning: coefficient error too large'
        WRITE(ncrept,*)ispec,itint,ic,amolcp(ic,itint,ispec),acoefs(ic)
      END IF

    END DO
!   CHECK ORIGINAL COEFFICIENTS

  END DO

! RUN THROUGH INTERVALS

! =============================================================================

! REFIT THE DATA TO A SINGLE INTERVAL
! -----------------------------------
  ncpcof = 9
  tvalue(1) = 300.0
  tvalue(2) = 533.3
  tvalue(3) = 766.7
  tvalue(4) = 1000.0
  tvalue(5) = 1500.0
  tvalue(6) = 2000.0
  tvalue(7) = 2500.0
  tvalue(8) = 2750.0
  tvalue(9) = 3000.0

  tlower = tsnglo
  tupper = tsnghi
  tincrm = (tupper - tlower)/REAL(ncpcof-1)
  DO itemp = 1, ncpcof

    ttemp = tvalue(itemp)

!   LOCATE TEMPERATURE IN AN INTERVAL
    itint = 1
    1000      CONTINUE
    IF(ttemp > tinthi(itint,ispec))THEN
      IF(itint < ntint(ispec))THEN
        itint = itint + 1
        GO TO 1000
      END IF
    END IF
!   END OF LOOP 1000

!   MOLAR CP
    fornow = amolcp(ncpoly(itint,ispec),itint,ispec)
    DO ic = ncpom1(itint,ispec),1,-1
      fornow = fornow*ttemp + amolcp(ic,itint,ispec)
    END DO
    cpmval(itemp) = fornow

  END DO

  CALL polcoe(tvalue,cpmval,ncpcof,acoefs)

! SINGLE INTERVAL COEFFICIENTS
  WRITE(ncrept,*)'Computing single interval coefficients:'

! =============================================================================

! TEST MOLAR CP FIT
! -----------------
  tlower = tsnglo
  tupper = tsnghi
  tincrm = 5.0D1
  ntemps = 1 + nint((tupper - tlower)/tincrm)

! ORIGINAL MOLAR CP
  DO itemp = 1, ntemps

    tvalue(itemp) = tlower + tincrm*REAL(itemp-1)
    ttemp = tvalue(itemp)

!   LOCATE TEMPERATURE IN AN INTERVAL
    itint = 1
    1010      CONTINUE
    IF(ttemp > tinthi(itint,ispec))THEN
      IF(itint < ntint(ispec))THEN
        itint = itint + 1
        GO TO 1010
      END IF
    END IF
!   END OF LOOP 1010

!   MOLAR CP
    fornow = amolcp(ncpoly(itint,ispec),itint,ispec)
    DO ic = ncpom1(itint,ispec),1,-1
      fornow = fornow*ttemp + amolcp(ic,itint,ispec)
    END DO
    cpmval(itemp) = fornow

  END DO

! REFITTED MOLAR CP
  DO itemp = 1, ntemps

    tvalue(itemp) = tlower + tincrm*REAL(itemp-1)
    ttemp = tvalue(itemp)

!   NEW MOLAR CP
    fornow = acoefs(ncpcof)
    DO ic = ncpcof-1,1,-1
      fornow = fornow*ttemp + acoefs(ic)
    END DO
    cpmdrv(itemp) = fornow

  END DO

! EVALUATE THE POINTWISE ERROR IN THE MOLAR CP
  WRITE(ncrept,*)'Checking pointwise error in molar Cp'
  DO itemp = 1, ntemps

    cpmdrv(itemp) = (cpmdrv(itemp)-cpmval(itemp))/cpmval(itemp)

  END DO

! =============================================================================

! RE-EVALUATE MOLAR ENTHALPY CONSTANT
! -----------------------------------
  ttemp = tsnglo
  itemp = 1
  itint = 1

! ORIGINAL MOLAR ENTHALPY AT 300K
  ic = ncpoly(itint,ispec)
  fornow = amolcp(ic,itint,ispec)/REAL(ic)
  DO ic = ncpom1(itint,ispec),1,-1
    fornow = fornow*ttemp + amolcp(ic,itint,ispec)/REAL(ic)
  END DO
  ic = ncenth(itint,ispec)
  cpmval(itemp) = fornow*ttemp + amolcp(ic,itint,ispec)

! NEW MOLAR ENTHALPY AT 300K
  fornow = acoefs(ncpcof)/REAL(ncpcof)
  DO ic = ncpcof-1,1,-1
    fornow = fornow*ttemp + acoefs(ic)/REAL(ic)
  END DO
  ic = ncenth(itint,ispec)
  cpmdrv(itemp) = fornow*ttemp + amolcp(ic,itint,ispec)

! NEW MOLAR ENTHALPY CONSTANT
  acoefs(ncpcof+1) = amolcp(ic,itint,ispec) - (cpmdrv(itemp) - cpmval(itemp))

! =============================================================================

! TEST MOLAR ENTHALPY FIT
! -----------------------
  DO itemp = 1, ntemps

    tvalue(itemp) = tlower + tincrm*REAL(itemp-1)
    ttemp = tvalue(itemp)

!   LOCATE TEMPERATURE IN AN INTERVAL
    itint = 1
    1030      CONTINUE
    IF(ttemp > tinthi(itint,ispec))THEN
      IF(itint < ntint(ispec))THEN
        itint = itint + 1
        GO TO 1030
      END IF
    END IF
!   END OF LOOP 1030

!   ORIGINAL MOLAR ENTHALPY
    ic = ncpoly(itint,ispec)
    fornow = amolcp(ic,itint,ispec)/REAL(ic)
    DO ic = ncpom1(itint,ispec),1,-1
      fornow = fornow*ttemp + amolcp(ic,itint,ispec)/REAL(ic)
    END DO
    ic = ncenth(itint,ispec)
    cpmval(itemp) = fornow*ttemp + amolcp(ic,itint,ispec)

  END DO

! NEW MOLAR ENTHALPY
  DO itemp = 1, ntemps

    tvalue(itemp) = tlower + tincrm*REAL(itemp-1)
    ttemp = tvalue(itemp)

    fornow = acoefs(ncpcof)/REAL(ncpcof)
    DO ic = ncpcof-1,1,-1
      fornow = fornow*ttemp + acoefs(ic)/REAL(ic)
    END DO
    cpmdrv(itemp) = fornow*ttemp + acoefs(ncpcof+1)

  END DO

! EVALUATE THE POINTWISE ERROR IN THE MOLAR ENTHALPY
  WRITE(ncrept,*)'Checking pointwise error in molar H'
  DO itemp = 1, ntemps

    cpmdrv(itemp) = (cpmdrv(itemp)-cpmval(itemp))/cpmval(itemp)

  END DO

! =============================================================================

! RE-EVALUATE MOLAR ENTROPY CONSTANT
  ttemp = tsnglo
  itemp = 1
  itint = 1

! ORIGINAL MOLAR ENTROPY AT 300K
  ic = ncpoly(itint,ispec)
  fornow = amolcp(ic,itint,ispec)/REAL(ic-1)
  DO ic = ncpom1(itint,ispec),2,-1
    fornow = fornow*ttemp + amolcp(ic,itint,ispec)/REAL(ic-1)
  END DO
  ic = ncenpy(itint,ispec)
  cpmval(itemp) = fornow*ttemp + amolcp(1,itint,ispec)*LOG(ttemp)  &
      + amolcp(ic,itint,ispec)

! NEW MOLAR ENTROPY AT 300K
  fornow = acoefs(ncpcof)/REAL(ncpcof-1)
  DO ic = ncpcof-1,2,-1
    fornow = fornow*ttemp + acoefs(ic)/REAL(ic-1)
  END DO
  ic = ncenpy(itint,ispec)
  cpmdrv(itemp) = fornow*ttemp + acoefs(1)*LOG(ttemp)  &
      + amolcp(ic,itint,ispec)

! NEW MOLAR ENTROPY CONSTANT
  acoefs(ncpcof+2) = amolcp(ic,itint,ispec) - (cpmdrv(itemp) - cpmval(itemp))

! =============================================================================

! TEST MOLAR ENTROPY FIT
  DO itemp = 1, ntemps

    tvalue(itemp) = tlower + tincrm*REAL(itemp-1)
    ttemp = tvalue(itemp)

!   LOCATE TEMPERATURE IN AN INTERVAL
    itint = 1
    1040      CONTINUE
    IF(ttemp > tinthi(itint,ispec))THEN
      IF(itint < ntint(ispec))THEN
        itint = itint + 1
        GO TO 1040
      END IF
    END IF
!   END OF LOOP 1040

!   ORIGINAL MOLAR ENTROPY
    ic = ncpoly(itint,ispec)
    fornow = amolcp(ic,itint,ispec)/REAL(ic-1)
    DO ic = ncpom1(itint,ispec),2,-1
      fornow = fornow*ttemp + amolcp(ic,itint,ispec)/REAL(ic-1)
    END DO
    ic = ncenpy(itint,ispec)
    cpmval(itemp) = fornow*ttemp + amolcp(1,itint,ispec)*LOG(ttemp)  &
        + amolcp(ic,itint,ispec)

  END DO

! NEW MOLAR ENTROPY
  DO itemp = 1, ntemps

    tvalue(itemp) = tlower + tincrm*REAL(itemp-1)
    ttemp = tvalue(itemp)

    fornow = acoefs(ncpcof)/REAL(ncpcof-1)
    DO ic = ncpcof-1,2,-1
      fornow = fornow*ttemp + acoefs(ic)/REAL(ic-1)
    END DO
    cpmdrv(itemp) = fornow*ttemp + acoefs(1)*LOG(ttemp)  &
        + acoefs(ncpcof+2)

  END DO

  ! EVALUATE THE POINTWISE ERROR IN THE MOLAR ENTROPY
  WRITE(ncrept,*)'Checking pointwise error in molar S'
  DO itemp = 1, ntemps

    cpmdrv(itemp) = (cpmdrv(itemp)-cpmval(itemp))/cpmval(itemp)

  END DO
  WRITE(ncrept,*)

! =============================================================================

! STORE NEW COEFFICIENTS
! ----------------------
  nftint(ispec) = 1
  nfitcp(1,ispec) = ncpcof + 2
  nfpoly(1,ispec) = ncpcof
  nfpom1(1,ispec) = ncpcof - 1
  tfntlo(1,ispec) =  3.0D2
  tfnthi(1,ispec) =  3.0D3
  DO ic = 1, ncpcof
    afitcp(ic,1,ispec) = acoefs(ic)
  END DO
  ic = ncpcof + 1
  nfenth(1,ispec) = ic
  afitcp(ic,1,ispec) = acoefs(ic)
  ic = ncpcof + 2
  nfenpy(1,ispec) = ic
  afitcp(ic,1,ispec) = acoefs(ic)

! =============================================================================

END DO
! RUN THROUGH ALL SPECIES

! =============================================================================


RETURN
END SUBROUTINE trefit
