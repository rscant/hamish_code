SUBROUTINE bcinit

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! BCINIT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-JUN-2008:  CREATED
! 11-JUN-2020:  RSC MODIFIED FOR NSCBC INFLOW
! 19-JUN-2020:  RSC BUG FIX TIME ORDERING OF RK SUBSTEPS
! 26-JUN-2020:  RSC/LHC INTRODUCE THIRD FOURIER-SPACE DIMENSION
! 05-JUL-2021:  RSC MODIFIED FOR NSCBC TRANSVERSE, REACTION AND DIFFUSION TERMS
! 12-SEP-2023:  RSC MODIFIED FOR NSCBC INFLOW TRANSVERSE TERMS
! 17-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 02-DEC-2024:  RSC BUG FIX GLOBAL DOMAIN LENGTH
! 02-SEP-2025:  RSC BUG FIX PCOUNT ARRAY MISMATCH

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! INITIALISES THE BOUNDARY CONDITIONS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! FUNCTION
! ========
DOUBLE PRECISION :: rangab
EXTERNAL rangab


! PARAMETERS
! ==========
DOUBLE PRECISION :: ubctol,dbctol,tbctol
PARAMETER(ubctol = 1.0D-6, dbctol = 1.0D-6, tbctol = 1.0D-6)
DOUBLE PRECISION :: rmgtol
PARAMETER(rmgtol = 1.0D-6)
DOUBLE PRECISION :: tdrtol
PARAMETER(tdrtol = 1.0D-6)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rnstat(nrngmx)
DOUBLE PRECISION :: ubppre(ncmpmx),ubpmre(ncmpmx)
DOUBLE PRECISION :: ubppim(ncmpmx),ubpmim(ncmpmx)
DOUBLE PRECISION :: ubmpre(ncmpmx),ubmmre(ncmpmx)
DOUBLE PRECISION :: ubmpim(ncmpmx),ubmmim(ncmpmx)
DOUBLE PRECISION :: tmcorr
DOUBLE PRECISION :: rmode1,rmode2,rmode3,rmaglo,rmaghi,rmagsq,rmagni
DOUBLE PRECISION :: pcount(1)
INTEGER :: jface,jspec,jbspec,jcomp,jdirn,jdrp1,jdrp2,iglobc
INTEGER :: kmode1,kmode2,kmode3,kmaglo,kmaghi,iklist
INTEGER :: ncount,iroot
LOGICAL :: flftrb(nfacmx)


! BEGIN
! =====

! =============================================================================

! GLOBAL TURBULENT INFLOW FLAG
flntrb = .false.

! INITIALISE DFT ARRAYS
DO jcomp = 1, ncomp
  ubppre(jcomp) = zero
  ubppim(jcomp) = zero
  ubpmre(jcomp) = zero
  ubpmim(jcomp) = zero
  ubmpre(jcomp) = zero
  ubmpim(jcomp) = zero
  ubmmre(jcomp) = zero
  ubmmim(jcomp) = zero
END DO

! =============================================================================

! RUN THROUGH THE FACES OF THE GLOBAL DOMAIN
! ------------------------------------------
DO jface = 1, nface

! =============================================================================

! LOCAL TURBULENT INFLOW FLAG
  flftrb(jface) = .false.

! DIRECTIONS
  jdirn = mdirn(jface)
  jdrp1 = mnvist(1,jdirn)
  jdrp2 = mnvist(2,jdirn)

! CHECK GLOBAL BC CODE
  iglobc = nglobc(jface)
  IF(iglobc == nsbco1)THEN

!   ---------------------------------------------------------------------------

!   SUBSONIC NON-REFLECTING OUTFLOW WITH PRESSURE-AT-INFINITY
!   ---------------------------------------------------------
!   SET CONSTANT PRESSURE-AT-INFINITY FOR EACH FACE
    pbcset(jface) = rgbprm(1,jface)
!   RSC BUG FIX GLOBAL DOMAIN LENGTH
!    pbcnst(jface) = rgbprm(2,jface)*(one-rgbprm(3,jface)) /(two*xgdlen)
    pbcnst(jface) = rgbprm(2,jface)*(one-rgbprm(3,jface)) /(two*xgphyr)

!   ---------------------------------------------------------------------------

  ELSE IF(iglobc == nsbco2)THEN

!   ---------------------------------------------------------------------------

!   SUBSONIC REFLECTING OUTFLOW WITH SPECIFIED PRESSURE
!   ---------------------------------------------------
!   SET CONSTANT PRESSURE FOR EACH FACE
    pbcset(jface) = rgbprm(1,jface)
    pbcnst(jface) = zero

!   ---------------------------------------------------------------------------

  ELSE IF(iglobc == nsbco3)THEN

!   ---------------------------------------------------------------------------

!   SUBSONIC NON-REFLECTING OUTFLOW WITH VELOCITY-AT-INFINITY
!   ---------------------------------------------------------
!   SET CONSTANT PRESSURE-AT-INFINITY FOR EACH FACE
    pbcset(jface) = rgbprm(1,jface)
!   RSC BUG FIX GLOBAL DOMAIN LENGTH
!    pbcnst(jface) = rgbprm(2,jface)*(one-rgbprm(3,jface)) /(two*xgdlen)
    pbcnst(jface) = rgbprm(2,jface)*(one-rgbprm(3,jface)) /(two*xgphyr)

!   ---------------------------------------------------------------------------

  ELSE IF(iglobc == nsbco4)THEN

!   ---------------------------------------------------------------------------

!   SUBSONIC NON-REFLECTING OUTFLOW WITH PRESSURE-AT-INFINITY
!   ---------------------------------------------------------
!   RSC MODIFIED FOR NSCBC TRANSVERSE, REACTION AND DIFFUSION TERMS

!   CHECK OUTFLOW BC CODE
    IF(ngbprm(1,jface) == 0)THEN

!     STANDARD LODI APPROXIMATION

!     SET CONSTANT PRESSURE-AT-INFINITY FOR EACH FACE
      pbcset(jface) = rgbprm(1,jface)
!     RSC BUG FIX GLOBAL DOMAIN LENGTH
!      pbcnst(jface) = rgbprm(2,jface)*(one-rgbprm(3,jface)) /(two*xgdlen)
      pbcnst(jface) = rgbprm(2,jface)*(one-rgbprm(3,jface)) /(two*xgphyr)

      aftran(jface) = one
      afreac(jface) = one
      afdiff(jface) = one

      fltran(jface) = .false.
      fldiff(jface) = .false.
      flreac(jface) = .false.

    ELSE IF(ngbprm(1,jface) == 1)THEN

!     INCLUDE NSCBC TRANSVERSE, REACTION AND DIFFUSION TERMS

!     SET CONSTANT PRESSURE-AT-INFINITY FOR EACH FACE
!     SECOND REAL PARAMETER NOW INCORPORATES MACH NUMBER TERM
      pbcset(jface) = rgbprm(1,jface)
!     RSC BUG FIX GLOBAL DOMAIN LENGTH
!      pbcnst(jface) = rgbprm(2,jface)/(two*xgdlen)
      pbcnst(jface) = rgbprm(2,jface)/(two*xgphyr)

      aftran(jface) = one - rgbprm(3,jface)
      afreac(jface) = one - rgbprm(4,jface)
      afdiff(jface) = one - rgbprm(5,jface)

      fltran(jface) = .false.
      fldiff(jface) = .false.
      flreac(jface) = .false.
      IF(rgbprm(3,jface) > tdrtol)fltran(jface) = .true.
      IF(rgbprm(4,jface) > tdrtol)fldiff(jface) = .true.
      IF(rgbprm(5,jface) > tdrtol)flreac(jface) = .true.

    ELSE

      CALL erhand('BCINIT','invalid BC code for outflow 24.',4)

    END IF
!   CHECK OUTFLOW INLET BC CODE

!   ---------------------------------------------------------------------------

  ELSE IF(iglobc == nsbci1)THEN

!   ---------------------------------------------------------------------------

!   SUBSONIC NSCBC NON-REFLECTING INFLOW
!   ------------------------------------

!   INITIALISE VELOCITIES
    ubcset(1,jface) = zero
    ubcset(2,jface) = zero
    ubcset(3,jface) = zero
!   RSC BUG FIX GLOBAL DOMAIN LENGTH
!    ubcnst(1,jface) = rgbprc(3,jface)/xgdlen
    ubcnst(1,jface) = rgbprc(3,jface)/xgphyr
    ubcnst(2,jface) = ubcnst(1,jface)
    ubcnst(3,jface) = ubcnst(1,jface)

!   CHECK INLET BC CODE
    IF(ngbprm(1,jface) == 1)THEN

!     CONSTANT INLET NORMAL VELOCITY
!     PARAMETERS: I1=1; R1=VELOCITY
      ubcset(jdirn,jface) = rgbprm(1,jface)
      ubcnst(jdirn,jface) = rgbprc(1,jface)
!     RSC BUG FIX GLOBAL DOMAIN LENGTH
!      ubcnst(jdirn,jface) = rgbprc(1,jface)*(one-rgbprc(5,jface))/(two*xgdlen)
      ubcnst(jdirn,jface) = rgbprc(1,jface)*(one-rgbprc(5,jface))/(two*xgphyr)

!     SET THE TRANSVERSE VELOCITY COMPONENTS
      ubcset(jdrp1,jface) = vrin
      IF(ABS(rgbprm(2,jface)) > ubctol) ubcset(jdrp1,jface) = rgbprm(2,jface)
      ubcset(jdrp2,jface) = wrin
      IF(ABS(rgbprm(3,jface)) > ubctol) ubcset(jdrp2,jface) = rgbprm(3,jface)

      aftran(jface) = one - rgbprm(4,jface)

      fltran(jface) = .false.
      IF(rgbprm(4,jface) > tdrtol)fltran(jface) = .true.

    ELSE IF(ngbprm(1,jface) == 2)THEN

!     SINUSOIDAL INLET NORMAL VELOCITY
!     PARAMETERS: I1=2;
!     R1=MEAN VELOCITY, R2=AMPLITUDE, R3=ANGULAR FREQ, R4=PHASE OFFSET
      ubcset(jdirn,jface) = rgbprm(1,jface)
      ubcmax = rgbprm(2,jface)
      ubcfrq = two*pi/rgbprm(3,jface)
      ubcpha = rgbprm(4,jface)
!     RSC BUG FIX GLOBAL DOMAIN LENGTH
!      ubcnst(jdirn,jface) = rgbprc(1,jface)*(one-rgbprc(5,jface))/xgdlen
      ubcnst(jdirn,jface) = rgbprc(1,jface)*(one-rgbprc(5,jface))/xgphyr

    ELSE IF(ngbprm(1,jface) == 3)THEN

!     TURBULENT INLET VELOCITY FIELD
      flftrb(jface) = .true.
      ubcset(jdirn,jface) = rgbprm(1,jface)
!     RSC BUG FIX GLOBAL DOMAIN LENGTH
!      ubcnst(jdirn,jface) = rgbprc(1,jface)*(one-rgbprc(5,jface))/xgdlen
      ubcnst(jdirn,jface) = rgbprc(1,jface)*(one-rgbprc(5,jface))/xgphyr

    ELSE

      CALL erhand('BCINIT','invalid BC code for inlet 11.',4)

    END IF
!   CHECK INLET BC CODE

!   SET THE TEMPERATURE AND MASS FRACTIONS
    tbcset(jface) = rgbprm(5,jface)
!   RSC BUG FIX GLOBAL DOMAIN LENGTH
!    tbcnst(jface) = rgbprc(2,jface)/xgdlen
    tbcnst(jface) = rgbprc(2,jface)/xgphyr
    DO jspec = 1, nspec
      ybcset(jspec,jface) = yrin(jspec)
    END DO
    nbcspc(jface) = ngbprm(5,jface)
    IF(nbcspc(jface) > 0)THEN
      DO jbspec = 1, nbcspc(jface)
        jspec = ngbpry(jbspec,jface)
        ybcset(jspec,jface) = rgbpry(jbspec,jface)
      END DO
    END IF
!   RSC BUG FIX GLOBAL DOMAIN LENGTH
!    ybcnst(jface) = rgbprc(4,jface)/xgdlen
    ybcnst(jface) = rgbprc(4,jface)/xgphyr

!   ---------------------------------------------------------------------------

  ELSE IF(iglobc == nsbci2)THEN

!   ---------------------------------------------------------------------------

!   SUBSONIC REFLECTING INFLOW WITH SPECIFIED VELOCITY AND TEMPERATURE
!   ------------------------------------------------------------------------

!   INITIALISE VELOCITIES
    ubcset(1,jface) = zero
    ubcset(2,jface) = zero
    ubcset(3,jface) = zero
    ubcnst(1,jface) = zero
    ubcnst(2,jface) = zero
    ubcnst(3,jface) = zero

!   CHECK INLET BC CODE
    IF(ngbprm(1,jface) == 1)THEN

!     CONSTANT INLET NORMAL VELOCITY
!     PARAMETERS: I1=1; R1=VELOCITY
      ubcset(jdirn,jface) = rgbprm(1,jface)

!     SET THE TRANSVERSE VELOCITY COMPONENTS
      ubcset(jdrp1,jface) = vrin
      IF(ABS(rgbprm(2,jface)) > ubctol) ubcset(jdrp1,jface) = rgbprm(2,jface)
      ubcset(jdrp2,jface) = wrin
      IF(ABS(rgbprm(3,jface)) > ubctol) ubcset(jdrp1,jface) = rgbprm(3,jface)

    ELSE IF(ngbprm(1,jface) == 2)THEN

!     SINUSOIDAL INLET NORMAL VELOCITY
!     PARAMETERS: I1=2;
!     R1=MEAN VELOCITY, R2=AMPLITUDE, R3=ANGULAR FREQ, R4=PHASE OFFSET
      ubcset(jdirn,jface) = rgbprm(1,jface)
      ubcmax = rgbprm(2,jface)
      ubcfrq = two*pi/rgbprm(3,jface)
      ubcpha = rgbprm(4,jface)

    ELSE IF(ngbprm(1,jface) == 3)THEN

!     TURBULENT INLET VELOCITY FIELD
      flftrb(jface) = .true.
      ubcset(jdirn,jface) = rgbprm(1,jface)

    ELSE

      CALL erhand('BCINIT','invalid BC code for inlet 12.',4)

    END IF
!   CHECK INLET BC CODE

!   SET THE TEMPERATURE AND MASS FRACTIONS
    tbcset(jface) = trin
    IF(rgbprm(5,jface) > tbctol)tbcset(jface) = rgbprm(5,jface)
    tbcnst(jface) = zero
    DO jspec = 1, nspec
      ybcset(jspec,jface) = yrin(jspec)
    END DO
    nbcspc(jface) = ngbprm(5,jface)
    IF(nbcspc(jface) > 0)THEN
      DO jbspec = 1, nbcspc(jface)
        jspec = ngbpry(jbspec,jface)
        ybcset(jspec,jface) = rgbpry(jbspec,jface)
      END DO
    END IF
    ybcnst(jface) = zero

!   ---------------------------------------------------------------------------

  ELSE IF(iglobc == nsbci3)THEN

!   ---------------------------------------------------------------------------
!   SUBSONIC REFLECTING INFLOW WITH SPECIFIED VELOCITY AND DENSITY
!   --------------------------------------------------------------------

!   INITIALISE VELOCITIES
    ubcset(1,jface) = zero
    ubcset(2,jface) = zero
    ubcset(3,jface) = zero
    ubcnst(1,jface) = zero
    ubcnst(2,jface) = zero
    ubcnst(3,jface) = zero

!   CHECK INLET BC CODE
    IF(ngbprm(1,jface) == 1)THEN

!     CONSTANT INLET NORMAL VELOCITY
!     PARAMETERS: I1=1; R1=VELOCITY
      ubcset(jdirn,jface) = rgbprm(1,jface)

!     SET THE TRANSVERSE VELOCITY COMPONENTS
      ubcset(jdrp1,jface) = vrin
      IF(ABS(rgbprm(2,jface)) > ubctol) ubcset(jdrp1,jface) = rgbprm(2,jface)
      ubcset(jdrp2,jface) = wrin
      IF(ABS(rgbprm(3,jface)) > ubctol) ubcset(jdrp1,jface) = rgbprm(3,jface)

    ELSE IF(ngbprm(1,jface) == 2)THEN

!     SINUSOIDAL INLET NORMAL VELOCITY
!     PARAMETERS: I1=2;
!     R1=MEAN VELOCITY, R2=AMPLITUDE, R3=ANGULAR FREQ, R4=PHASE OFFSET
      ubcset(jdirn,jface) = rgbprm(1,jface)
      ubcmax = rgbprm(2,jface)
      ubcfrq = two*pi/rgbprm(3,jface)
      ubcpha = rgbprm(4,jface)

    ELSE IF(ngbprm(1,jface) == 3)THEN

!     TURBULENT INLET VELOCITY FIELD
      flftrb(jface) = .true.
      ubcset(jdirn,jface) = rgbprm(1,jface)

    ELSE

      CALL erhand('BCINIT','invalid BC code for inlet 13.',4)

    END IF
!   CHECK INLET BC CODE

!   SET THE DENSITY AND MASS FRACTIONS
    dbcset(jface) = drin
    IF(rgbprm(5,jface) > dbctol)dbcset(jface) = rgbprm(5,jface)
    dbcnst(jface) = zero
    DO jspec = 1, nspec
      ybcset(jspec,jface) = yrin(jspec)
    END DO
    nbcspc(jface) = ngbprm(5,jface)
    IF(nbcspc(jface) > 0)THEN
      DO jbspec = 1, nbcspc(jface)
        jspec = ngbpry(jbspec,jface)
        ybcset(jspec,jface) = rgbpry(jbspec,jface)
      END DO
    END IF
    ybcnst(jface) = zero

!   ---------------------------------------------------------------------------

  ELSE IF(iglobc == nsbcw1)THEN

!   ---------------------------------------------------------------------------

!   BOUNDARY CONDITION: ADIABATIC WALL
!   ----------------------------------
!   NOTHING TO SET AT THIS POINT
    CONTINUE

!   ---------------------------------------------------------------------------

  ELSE IF(iglobc == nsbcw2)THEN

!   ---------------------------------------------------------------------------

!   BOUNDARY CONDITION: ISOTHERMAL WALL
!   -----------------------------------
!   SET CONSTANT WALL TEMPERATURE
!   PARAMETERS: R5=WALL TEMPERATURE
    tbcset(jface) = trin
    IF(rgbprm(5,jface) > tbctol)tbcset(jface) = rgbprm(5,jface)
    tbcnst(jface) = zero

  ELSE IF(iglobc == nsbcw3)THEN

!   ---------------------------------------------------------------------------

!   BOUNDARY CONDITION: ADIABATIC SLIP WALL
!   ---------------------------------------
!   NOTHING TO SET AT THIS POINT
    CONTINUE

!   ---------------------------------------------------------------------------

  END IF
! CHECK GLOBAL BC CODE

! =============================================================================

! TURBULENT INFLOW
  IF(flftrb(jface))THEN

!   GLOBAL TURBULENT INFLOW FLAG
    flntrb = .true.

!   CHECK FOR TYPE OF START
    IF(MOD(icflag,2) == 0)THEN

!     COLD START

!     INLET TURBULENCE PARAMETERS
      kmaglo = ngbprm(2,jface)
      kmaghi = ngbprm(3,jface)
      ibseed = ngbprm(4,jface)
      gsigma = rgbprm(2,jface)
      tincor = rgbprm(3,jface)
      omtcor = one/tincor

!     BUILD THE LIST OF FORCED WAVENUMBERS
      rmaglo = REAL(kmaglo) - rmgtol
      rmaghi = REAL(kmaghi) + rmgtol
      iklist = 0
      DO kmode3 = 0,kmaghi
        DO kmode2 = 0,kmaghi
          DO kmode1 = 0,kmaghi
            rmode1 = REAL(kmode1)
            rmode2 = REAL(kmode2)
            rmode3 = REAL(kmode3)
            rmagsq = rmode1*rmode1 + rmode2*rmode2 + rmode3*rmode3
            rmagni = SQRT(rmagsq)
            IF((rmagni > rmaglo).AND.(rmagni < rmaghi))THEN
              iklist = iklist + 1
              kmlist(1,iklist) = kmode1
              kmlist(2,iklist) = kmode2
              kmlist(3,iklist) = kmode3
            END IF
          END DO
        END DO
      END DO
      nklist = iklist
      tovrnk = four*two/REAL(nklist)

!     INITIALISE THE GAUSSIAN RANDOM NUMBER GENERATOR
      CALL rangib(ibseed)

!     INITIALISE THE INLET VELOCITY FIELD
      tmcorr = gsigma
      DO iklist = 1, nklist

        DO jcomp = 1, ncomp
          suppre(jcomp,iklist) = rangab(ibseed)*tmcorr
          suppim(jcomp,iklist) = rangab(ibseed)*tmcorr
          supmre(jcomp,iklist) = rangab(ibseed)*tmcorr
          supmim(jcomp,iklist) = rangab(ibseed)*tmcorr
          sumpre(jcomp,iklist) = rangab(ibseed)*tmcorr
          sumpim(jcomp,iklist) = rangab(ibseed)*tmcorr
          summre(jcomp,iklist) = rangab(ibseed)*tmcorr
          summim(jcomp,iklist) = rangab(ibseed)*tmcorr
        END DO

      END DO

    ELSE

!     WARM START

!     TURBULENT INLET VELOCITY DATA FROM BC I/O FILE

!     LOWEST RANKED PROCESSOR
      IF(iproc == 0)THEN

        IF(ndofmt == 0)THEN

!         UNFORMATTED DUMP
          OPEN(UNIT=ncbcio,FILE=fnbcio,FORM='UNFORMATTED')
          REWIND(ncbcio)
          READ(ncbcio)nklist
          READ(ncbcio)kmlist
          READ(ncbcio)rnstat
          READ(ncbcio)suppre
          READ(ncbcio)suppim
          READ(ncbcio)supmre
          READ(ncbcio)supmim
          READ(ncbcio)sumpre
          READ(ncbcio)sumpim
          READ(ncbcio)summre
          READ(ncbcio)summim
          CLOSE(ncbcio)

        ELSE

!         FORMATTED DUMP
          OPEN(UNIT=ncbcio,FILE=fnbcio,FORM='FORMATTED')
          REWIND(ncbcio)
          READ(ncbcio,*)nklist
          READ(ncbcio,*)(kmlist(1,iklist),iklist=1,nklist)
          READ(ncbcio,*)(kmlist(2,iklist),iklist=1,nklist)
          READ(ncbcio,*)(kmlist(3,iklist),iklist=1,nklist)
          READ(ncbcio,*)(rnstat(iklist),iklist=1,nrngmx)
          DO jcomp = 1, ncomp
            READ(ncbcio,*)(suppre(jcomp,iklist),iklist=1,nklist)
            READ(ncbcio,*)(suppim(jcomp,iklist),iklist=1,nklist)
            READ(ncbcio,*)(supmre(jcomp,iklist),iklist=1,nklist)
            READ(ncbcio,*)(supmim(jcomp,iklist),iklist=1,nklist)
            READ(ncbcio,*)(sumpre(jcomp,iklist),iklist=1,nklist)
            READ(ncbcio,*)(sumpim(jcomp,iklist),iklist=1,nklist)
            READ(ncbcio,*)(summre(jcomp,iklist),iklist=1,nklist)
            READ(ncbcio,*)(summim(jcomp,iklist),iklist=1,nklist)
          END DO
          CLOSE(ncbcio)

        END IF

!       COMPRESS THE DATA
        ncount = 1
        parray(ncount) = REAL(nklist)
        DO iklist = 1,nklist
          DO jcomp = 1,3
            ncount = ncount + 1
            parray(ncount) = REAL(kmlist(jcomp,iklist))
          END DO
        END DO
        DO iklist = 1,nrngmx
          ncount = ncount + 1
          parray(ncount) = rnstat(iklist)
        END DO
        DO iklist = 1,nklist
          DO jcomp = 1,ncomp
            ncount = ncount + 1
            parray(ncount) = suppre(jcomp,iklist)
            ncount = ncount + 1
            parray(ncount) = suppim(jcomp,iklist)
            ncount = ncount + 1
            parray(ncount) = supmre(jcomp,iklist)
            ncount = ncount + 1
            parray(ncount) = supmim(jcomp,iklist)
            ncount = ncount + 1
            parray(ncount) = sumpre(jcomp,iklist)
            ncount = ncount + 1
            parray(ncount) = sumpim(jcomp,iklist)
            ncount = ncount + 1
            parray(ncount) = summre(jcomp,iklist)
            ncount = ncount + 1
            parray(ncount) = summim(jcomp,iklist)
          END DO
        END DO

      END IF

!     BROADCAST (OR RECEIVE) THE COUNTER
      iroot = 0
      pcount(1) = REAL(ncount)
      CALL p_bcst(pcount(1),1,1,iroot)
      ncount = nint(pcount(1))

!     BROADCAST (OR RECEIVE) THE DATA
!     RSC 17-JUN-2024
      CALL p_bcst(parray,nsizmx,ncount,iroot)

!     NOT THE LOWEST RANKED PROCESSOR
      IF(iproc /= 0)THEN

!       UNCOMPRESS THE DATA
        ncount = 1
        nklist = nint(parray(ncount))
        DO iklist = 1,nklist
          DO jcomp = 1,3
            ncount = ncount + 1
            kmlist(jcomp,iklist) = nint(parray(ncount))
          END DO
        END DO
        DO iklist = 1,nrngmx
          ncount = ncount + 1
          rnstat(iklist) = parray(ncount)
        END DO
        DO iklist = 1,nklist
          DO jcomp = 1,ncomp
            ncount = ncount + 1
            suppre(jcomp,iklist) = parray(ncount)
            ncount = ncount + 1
            suppim(jcomp,iklist) = parray(ncount)
            ncount = ncount + 1
            supmre(jcomp,iklist) = parray(ncount)
            ncount = ncount + 1
            supmim(jcomp,iklist) = parray(ncount)
            ncount = ncount + 1
            sumpre(jcomp,iklist) = parray(ncount)
            ncount = ncount + 1
            sumpim(jcomp,iklist) = parray(ncount)
            ncount = ncount + 1
            summre(jcomp,iklist) = parray(ncount)
            ncount = ncount + 1
            summim(jcomp,iklist) = parray(ncount)
          END DO
        END DO

      END IF

!     INLET TURBULENCE PARAMETERS FROM CONTROL FILE
      ibseed = ngbprm(4,jface)
      gsigma = rgbprm(2,jface)
      tincor = rgbprm(3,jface)
      omtcor = one/tincor

      tovrnk = four*two/REAL(nklist)

!     RESET THE GAUSSIAN RANDOM NUMBER GENERATOR
      CALL ranseb(rnstat)

    END IF

!   INITIALISE THE U-O PROCESSES
    DO iklist = 1, nklist

      DO jcomp = 1,ncomp
        uoppre(jcomp,iklist,1) = suppre(jcomp,iklist)
        uoppim(jcomp,iklist,1) = suppim(jcomp,iklist)
        uopmre(jcomp,iklist,1) = supmre(jcomp,iklist)
        uopmim(jcomp,iklist,1) = supmim(jcomp,iklist)
        uompre(jcomp,iklist,1) = sumpre(jcomp,iklist)
        uompim(jcomp,iklist,1) = sumpim(jcomp,iklist)
        uommre(jcomp,iklist,1) = summre(jcomp,iklist)
        uommim(jcomp,iklist,1) = summim(jcomp,iklist)
      END DO

    END DO

!   SET THE TURBULENT VELOCITIES
    DO iklist = 1, nklist

      DO jcomp = 1, ncomp
        ubppre(jcomp) = uoppre(jcomp,iklist,1)
        ubppim(jcomp) = uoppim(jcomp,iklist,1)
        ubpmre(jcomp) = uopmre(jcomp,iklist,1)
        ubpmim(jcomp) = uopmim(jcomp,iklist,1)
        ubmpre(jcomp) = uompre(jcomp,iklist,1)
        ubmpim(jcomp) = uompim(jcomp,iklist,1)
        ubmmre(jcomp) = uommre(jcomp,iklist,1)
        ubmmim(jcomp) = uommim(jcomp,iklist,1)
      END DO

!     SYMMETRY AND PROJECTION
      CALL bcssym(ubppre,ubppim,ubpmre,ubpmim,  &
          ubmpre,ubmpim,ubmmre,ubmmim,iklist)

!     COMBINE TERMS FOR DFT
      DO jcomp = 1, ncomp
        usumre(jcomp,iklist) = ubppre(jcomp) + ubpmre(jcomp)  &
                             + ubmpre(jcomp) + ubmmre(jcomp)
        udifre(jcomp,iklist) = ubppre(jcomp) - ubpmre(jcomp)  &
                             - ubmpre(jcomp) + ubmmre(jcomp)
        usumim(jcomp,iklist) = ubppim(jcomp) - ubpmim(jcomp)  &
                             + ubmpim(jcomp) + ubmmim(jcomp)
        udifim(jcomp,iklist) = ubppim(jcomp) + ubpmim(jcomp)  &
                             - ubmpim(jcomp) + ubmmim(jcomp)
      END DO

    END DO

!   STATISTICS
    nbcave = 0
    ubcave(1) = zero
    ubcave(2) = zero
    ubcave(3) = zero
    ubcvar(1) = zero
    ubcvar(2) = zero
    ubcvar(3) = zero

  END IF
! TURBULENT INFLOW

END DO
! RUN THROUGH FACES

! =============================================================================


RETURN
END SUBROUTINE bcinit
