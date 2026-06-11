SUBROUTINE adaptt

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! ADAPTT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-JUN-2008:  CREATED
! 31-JUL-2020:  RSC MODIFIED FOR MIXTURE AVERAGED TRANSPORT
! 24-OCT-2020:  RSC BUG FIX NON-ADAPTIVE TIME STEPPING
! 06-NOV-2023:  RSC TIGHTEN UP DIFFUSIVE STABILITY CRITERION
! 28-FEB-2025:  RSC RENO+ IMPLEMENTATION: REVISED TIME STEP CRITERIA
! 02-SEP-2025:  RSC INTRODUCE ADAPTIVE INTERVALS

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! ADAPTS THE TIMESTEP FOR RK TIME STEPPING SCHEME

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION :: tfactr
PARAMETER(tfactr = 9.9D-1)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: yetime(nspcmx)
DOUBLE PRECISION :: dftime(nspcmx)
DOUBLE PRECISION :: tdrtim(nspcmx)
DOUBLE PRECISION :: erynr2(nspcmx)
DOUBLE PRECISION :: uetime(ncmpmx)
DOUBLE PRECISION :: tetime,petime,detime,aetime
DOUBLE PRECISION :: cptime,cvtime,rgtime,wmtime
DOUBLE PRECISION :: gatime,uetmag,tctime
DOUBLE PRECISION :: vstime,cotime,dftmax,tdtime
DOUBLE PRECISION :: errmax,tratio,tstloc,tgtime
DOUBLE PRECISION :: ckappa
DOUBLE PRECISION :: ccsize,thrato,thrmax
DOUBLE PRECISION :: tstold
DOUBLE PRECISION :: erdnr2,erunr2,ervnr2,erwnr2,erenr2
DOUBLE PRECISION :: chsiz3,ovldom
INTEGER :: jryloc(nspcmx)
INTEGER :: jrdloc,jruloc,jrvloc,jrwloc,jreloc,jthloc
INTEGER :: jcell,jspec
INTEGER :: jlevel


! BEGIN
! =====

! =============================================================================

! CHECK ADAPTION FLAG
! -------------------
IF(fladpt)THEN

! =============================================================================

! ERK MAX ERROR EVALUATION
! ------------------------

! INITIALISE THE ERROR TOTALS AND LOCATIONS
  erdtot = zero
  jrdloc = 0
  erutot = zero
  jruloc = 0
  ervtot = zero
  jrvloc = 0
  erwtot = zero
  jrwloc = 0
  eretot = zero
  jreloc = 0
  DO jspec = 1,nspec
    erytot(jspec) = zero
    jryloc(jspec) = 0
  END DO

! ADAPTIVE INTERVALS
  erdnr2 = zero
  erunr2 = zero
  ervnr2 = zero
  erwnr2 = zero
  erenr2 = zero
  erynr2 = zero
!  ovldom = one/(xgphyr*ygphyr*zgphyr)
  ovldom = hcsize(nblevl)/xgphyr
  IF(ndims == 2)ovldom = ovldom*hcsize(nblevl)/ygphyr
  IF(ndims == 3)ovldom = ovldom*hcsize(nblevl)/zgphyr
!  ovldom = one/REAL(ncell)

! LOOP OVER CELLS
  thrmax = zero
  jthloc = 0
  DO jcell = 1, ncell

!   ERROR 2-NORMS
    jlevel = nlevel(jcell)
    ccsize = hcsize(jlevel)*ovsize(nblevl)
    chsiz3 = ccsize**ndims
!    chsiz3 = ccsize
!    chsiz3 = one
    erdnr2 = erdnr2 + derr(jcell)*derr(jcell)*chsiz3
    erunr2 = erunr2 + uerr(1,jcell)*uerr(1,jcell)*chsiz3
    ervnr2 = ervnr2 + uerr(2,jcell)*uerr(2,jcell)*chsiz3
    erwnr2 = erwnr2 + uerr(3,jcell)*uerr(3,jcell)*chsiz3
    erenr2 = erenr2 + eerr(jcell)*eerr(jcell)*chsiz3
    DO jspec = 1, nspec
    erynr2(jspec) = erynr2(jspec) + yerr(jspec,jcell)*yerr(jspec,jcell)*chsiz3
    END DO

!   FIND CELL WITH LIMITING CONVECTIVE OR DIFFUSIVE STABILITY
    ccsize = ccsize*ccsize
    thrato = trun(jcell)/ccsize
    IF(thrato > thrmax)jthloc = jcell
    thrmax = MAX(thrato,thrmax)

  END DO
  erdnr2 = sqrt(erdnr2*ovldom)*erdnrm
  erunr2 = sqrt(erunr2*ovldom)*erunrm
  ervnr2 = sqrt(ervnr2*ovldom)*ervnrm
  erwnr2 = sqrt(erwnr2*ovldom)*erwnrm
  erenr2 = sqrt(erenr2*ovldom)*erenrm
  DO jspec = 1, nspec
    erynr2(jspec) = sqrt(erynr2(jspec)*ovldom)*erynrm(jspec)
  END DO
!  erdnr2 = sqrt(erdnr2)*erdnrm*ovldom
!  erunr2 = sqrt(erunr2)*erunrm*ovldom
!  ervnr2 = sqrt(ervnr2)*ervnrm*ovldom
!  erwnr2 = sqrt(erwnr2)*erwnrm*ovldom
!  erenr2 = sqrt(erenr2)*erenrm*ovldom
!  DO jspec = 1, nspec
!    erynr2(jspec) = sqrt(erynr2(jspec))*erynrm(jspec)*ovldom
!  END DO
!  WRITE(6,'(I5,5(1PE12.4))')itime,erdnr2,erunr2,erenr2,erynr2(1),erynr2(2)
! END OF LOOP OVER CELLS

    
! MAX ERROR
  errmax = erdnr2
  IF(errmax > erdtot)jrdloc = jcell
  erdtot = MAX(erdtot,errmax)

  errmax = erunr2
  IF(errmax > erutot)jruloc = jcell
  erutot = MAX(erutot,errmax)

  errmax = erunr2
  IF(errmax > ervtot)jrvloc = jcell
  ervtot = MAX(ervtot,errmax)

  errmax = erunr2
  IF(errmax > erwtot)jrwloc = jcell
  erwtot = MAX(erwtot,errmax)

  errmax = erenr2
  IF(errmax > eretot)jreloc = jcell
  eretot = MAX(eretot,errmax)

  DO jspec = 1,nspec
    errmax = erynr2(jspec)
    IF(errmax > erytot(jspec))jryloc(jspec) = jcell
    erytot(jspec) = MAX(erytot(jspec),errmax)
  END DO

! RE-INITIALISE THE ERROR ARRAYS
  derr = zero
  uerr = zero
  eerr = zero
  yerr = zero

! =============================================================================

! FIND THE MAXIMUM
! ----------------
  errmax = zero
  jindic = 0
  IF(erdtot > errmax)THEN
    jindic = -4
    jerloc = jrdloc
  END IF
  errmax = MAX(errmax,erdtot)
! VELOCITIES EXCLUDED DUE TO HIGH SENSITIVITY
! UNCOMMENT TO RESTORE THEM
!  IF(erutot == errmax)THEN
!    jerloc = jruloc
!    jindic = -1
!  ENDIF
!  errmax = MAX(errmax,erutot)
!  IF(ervtot == errmax)THEN
!    jerloc = jrvloc
!    jindic = -2
!  ENDIF
!  errmax = MAX(errmax,ervtot)
!  IF(erwtot == errmax)THEN
!    jerloc = jrwloc
!    jindic = -3
!  ENDIF
!  errmax = MAX(errmax,erwtot)
  IF(eretot > errmax)THEN
    jerloc = jreloc
    jindic = -5
  END IF
  errmax = MAX(errmax,eretot)
  DO jspec = 1,nspec
    IF(erytot(jspec) > errmax)THEN
      jerloc = jryloc(jspec)
      jindic = jspec
    END IF
    errmax = MAX(errmax,erytot(jspec))
  END DO

! =============================================================================

  ! GLOBAL MAX ERROR
  tstloc = errmax
  CALL p_gmax(tstloc,errmax)

! =============================================================================

! EVALUATE THE NEW TIME STEP
! --------------------------
! ZERO CHECK
  IF(errmax < errlow)errmax = errlow

! -----------------------------------------------------------------------------

!  I-CONTROLLER
!  tratio = ctmult*EXP(ctalph*LOG(errtol/errmax))

! -----------------------------------------------------------------------------

! PI-CONTROLLER
  tratio = ctmult*EXP(ctalph*LOG(errtol/errmax) + ctbeta*LOG(errold/errtol))

! -----------------------------------------------------------------------------

! ANTI-WINDUP
  ckappa = one
  tratio = one + ckappa*ATAN((tratio - one)/ckappa)

! -----------------------------------------------------------------------------

! SET THE NEW TIME STEP
  tstold = tstep
  tstep = tstep*tratio

! LIMIT THE TIME STEP BASED ON COURANT CRITERION
  tetime = trun(jthloc)
  petime = prun(jthloc) + prefer
  detime = drun(jthloc)
  DO jspec = 1, nspec
    yetime(jspec) = yrun(jspec,jthloc)/drun(jthloc)
  END DO
  uetime(1) = urun(1,jthloc)/drun(jthloc)
  uetime(2) = urun(2,jthloc)/drun(jthloc)
  uetime(3) = urun(3,jthloc)/drun(jthloc)
  uetmag = uetime(1)*uetime(1)  &
         + uetime(2)*uetime(2)  &
         + uetime(3)*uetime(3)
  uetmag = SQRT(uetmag)
  CALL cpmval(tetime,yetime,cptime,rgtime)
! RSC 06-NOV-2023
  cvtime = cptime - rgtime
  gatime = cptime/cvtime
  aetime = SQRT(gatime*rgtime*tetime)
  wmtime = rguniv/rgtime
  jlevel = nlevel(jthloc)
  ccsize = hcsize(jlevel)
  tctime = ccsize/(uetmag + aetime)/REAL(ndims)

! LIMIT THE TIME STEP BASED ON DIFFUSIVE CRITERION
  CALL tranco(tetime,petime,detime,cptime,wmtime,yetime,  &
              vstime,cotime,dftime,tdrtim)

  dftmax = vstime
! RSC 06-NOV-2023
!  dftmax = MAX(dftmax,cotime/cptime)
  dftmax = MAX(dftmax,cotime/cvtime)
  DO jspec = 1, nspec
    dftmax = MAX(dftmax,dftime(jspec))
  END DO
  tdtime = ccsize*ccsize/(two*dftmax)/REAL(ndims)

! GLOBAL COURANT/DIFFUSIVE TIME STEP
  tstloc = MIN(tctime,tdtime)

  CALL p_gmin(tstloc,tgtime)
  IF(tstep > tgtime)tstep = tgtime

! LIMIT THE TIME STEP
  IF(tstep > tsmax)tstep = tsmax
  IF(tstep < tsmin)tstep = tsmin

! =============================================================================

! UPDATE THE TIME ADVANCEMENT COEFFICIENTS
! ----------------------------------------
  DO irkstp = 1, nrkstp
    rklhs(irkstp) = rklhc(irkstp)*tstep
    rkrhs(irkstp) = rkrhc(irkstp)*tstep
    rkerr(irkstp) = rkerc(irkstp)*tstep
    rktim(irkstp) = rktmc(irkstp)*tstep
  END DO

! =============================================================================

! CHECK FOR REJECTED TIME STEP
  IF(tratio < one)THEN

!   REJECT THE TIME STEP
    flacts = .false.
    etime = etime - tstep/tratio

!   RESET THE TIME STEP
    tstep = tstep*tfactr

!   GLOBALLY
    tstloc = tstep
    CALL p_gmin(tstloc,tctime)
    tstep = tctime

!   RESET THE SOLUTION FROM THE SAVED-SOLUTION ARRAYS
    DO jcell = 1, ncell

      drun(jcell) = dsav(jcell)
      urun(1,jcell) = usav(1,jcell)
      urun(2,jcell) = usav(2,jcell)
      urun(3,jcell) = usav(3,jcell)
      erun(jcell) = esav(jcell)
      DO jspec = 1, nspec
        yrun(jspec,jcell) = ysav(jspec,jcell)
      END DO

      drhs(jcell) = dsav(jcell)
      urhs(1,jcell) = usav(1,jcell)
      urhs(2,jcell) = usav(2,jcell)
      urhs(3,jcell) = usav(3,jcell)
      erhs(jcell) = esav(jcell)
      DO jspec = 1, nspec
        yrhs(jspec,jcell) = ysav(jspec,jcell)
      END DO

    END DO

  ELSE

!   ACCEPT THE TIME STEP
    flacts = .true.

!   UPDATE THE SAVED-SOLUTION ARRAYS
    DO jcell = 1, ncell
      dsav(jcell) = drun(jcell)
      usav(1,jcell) = urun(1,jcell)
      usav(2,jcell) = urun(2,jcell)
      usav(3,jcell) = urun(3,jcell)
      esav(jcell) = erun(jcell)
      DO jspec = 1, nspec
        ysav(jspec,jcell) = yrun(jspec,jcell)
      END DO
    END DO

!   ROLL OVER PREVIOUS MAX ERRORS
    errldr = errold
    errold = errmax

  END IF
! CHECK FOR REJECTED TIME STEP

! =============================================================================

! SYNCHRONISE THE TIME-DEPENDENT BCS
  CALL bcstep

! =============================================================================

ELSE

! =============================================================================

! UPDATE THE SAVED-SOLUTION ARRAYS
! RSC 24-OCT-2020 BUG FIX NON-ADAPTIVE TIME STEPPING
  DO jcell = 1, ncell
    dsav(jcell) = drun(jcell)
    usav(1,jcell) = urun(1,jcell)
    usav(2,jcell) = urun(2,jcell)
    usav(3,jcell) = urun(3,jcell)
    esav(jcell) = erun(jcell)
    DO jspec = 1, nspec
      ysav(jspec,jcell) = yrun(jspec,jcell)
    END DO
  END DO

! =============================================================================

! SYNCHRONISE THE TIME-DEPENDENT BCS
  CALL bcstep

! =============================================================================

END IF
! ADAPTION FLAG

! =============================================================================

! RSC 02-SEP-2025 ADAPTIVE INTERVALS
IF(fladnt)CALL crestt

! =============================================================================


RETURN
END SUBROUTINE adaptt
