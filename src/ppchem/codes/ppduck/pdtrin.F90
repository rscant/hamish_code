SUBROUTINE pdtrin(ncfile,flnspc,ntspec,fldbas,fltall)

! *****************************************************************************

! PDTRIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED
! 06-FEB-2026:  RSC BUG FIX "END" KEYWORD

! DESCRIPTION
! -----------
! PREPROCESSES MOLECULAR TRANSPORT DATA FOR PPCHKN
! BY READING EITHER A CHEMKIN TRANSPORT DATA FILE
! OR THE DIFFUSION DATABASE FILE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_diffin
use com_ppdcom
! -----------------------------------------------------------------------------


! EXTERNAL FUNCTIONS
! ==================
CHARACTER*50 :: allcap
EXTERNAL allcap
INTEGER :: elmchk
EXTERNAL elmchk
LOGICAL :: chkstr
EXTERNAL chkstr


! PARAMETERS
! ==========
CHARACTER*28 errsth
PARAMETER(errsth = 'CHEMKIN transport data file:')
CHARACTER*24 errsdb
PARAMETER(errsdb = 'Diffusion database file:')


! ARGUMENTS
! =========
INTEGER :: ncfile
LOGICAL :: flnspc(nspcmx)
INTEGER :: ntspec
LOGICAL :: fldbas,fltall


! LOCAL DATA
! ==========
INTEGER :: lenstr(nstrmx)
INTEGER :: nparse,iparse
INTEGER :: numstr,istotl
INTEGER :: ilthrm,ilbloc,ilterr
INTEGER :: ispec,jspec,jchar,lenchk,lenerr

CHARACTER (LEN=200) :: aline
CHARACTER (LEN=50) :: parstr(nstrmx)
CHARACTER (LEN=50) :: capstr
CHARACTER (LEN=50) :: errstr
CHARACTER (LEN=20) :: symchk

LOGICAL :: valids,flthrm,flspec


! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------
ilthrm = 0
ilbloc = 0
ispec = 0
flthrm = .false.
fltall = .false.
IF(fldbas)THEN
  lenerr = 24
  errstr(1:lenerr) = errsdb
ELSE
  lenerr = 28
  errstr(1:lenerr) = errsth
ENDIF
nselec = 0

! =============================================================================

! RUN THROUGH THE MOLECULAR TRANSPORT DATA
! ----------------------------------------
DO

! READ A LINE
  READ(ncfile,'(A)',END=1010)aline
  nparse = LEN_TRIM(aline)
  ilthrm = ilthrm + 1
  ilterr = ilthrm

! CHECK FOR BLANK LINE AND IGNORE
  IF(nparse > 0)THEN

!   CHECK FOR COMMENT AND IGNORE
    iparse = 0
    DO WHILE (iparse < nparse)
      iparse = iparse + 1
      IF(aline(iparse:iparse) == '!')THEN
        nparse = iparse - 1
        EXIT
      END IF
    END DO
!   CHECK FOR COMMENTS AND IGNORE

  END IF
! CHECK FOR BLANK LINE AND IGNORE

! CHECK AGAIN FOR BLANK LINE
  IF(nparse > 0)THEN

!   LINE HAS SOME CONTENT
    ilcont = ilcont + 1

!   PARSE THE LINE
    CALL parser(aline,nparse,nstrmx,lenstr,parstr,numstr,istotl)

!   CHECK THE FIRST STRING FOR CHARACTER STRING
!   RSC BUG FIX "END" KEYWORD
!    valids = chkstr(parstr(1),lenstr(1),ichars)
    valids = chkstr(parstr(1),lenstr(1),ichend)
    IF(valids)THEN

!     CHECK FOR KEYWORD
      lencap = lenstr(1)
      capstr(1:lencap) = allcap(parstr(1),lenstr(1))
      IF((lencap == 3).AND.(capstr(1:lencap) == 'END'))THEN

!       END OF TRANSPORT DATA
        ilbloc = 0
        EXIT

      END IF
!     CHECK FOR KEYWORD

    ELSE

!     CHECK THE FIRST STRING FOR SPECIES NAME
      flspec = (lenstr(1) >= 1).AND.(lenstr(1) <= nspsym)
      flspec = flspec.AND.((parstr(1)(1:1) <= "0").OR.(parstr(1)(1:1) >= "9"))
      flspec = flspec.AND.(parstr(1)(1:1) /= "+")
      flspec = flspec.AND.(parstr(1)(1:1) /= "=")
      IF(flspec)THEN

!       POSSIBLE SPECIES NAME

!       EXTRACT THE SPECIES NAME
        jchar = 1
        DO WHILE (jchar <= nspsym)
          IF(parstr(1)(jchar:jchar) == ' ')EXIT
          symchk(jchar:jchar) = parstr(1)(jchar:jchar)
          jchar = jchar + 1
        END DO
        IF(jchar > nspsym)THEN
          errstr = errstr(1:lenerr)//'species name too long:'
          CALL erline(errstr,ilterr,iefatl)
        END IF
        lenchk = jchar - 1

!       COMPARE WITH SPECIES LIST
        ispec = 0
        jspec = 0
        DO WHILE (jspec < nspec)

          jspec = jspec + 1
          IF((lenchk == lensym(jspec))  &
          .AND.(symchk(1:lenchk) == spcsym(jspec)(1:lensym(jspec))))THEN
            ispec = jspec
            EXIT
          END IF
   
        END DO

        IF(ispec > 0)THEN

!         SPECIES IS IN THE LIST
!         CHECK FOR PREEXISTING TRANSPORT DATA
          IF(flnspc(ispec))THEN

!           TRANSPORT DATA ALREADY PROCESSED FOR THIS SPECIES
            CONTINUE

          ELSE

!           NEW SPECIES TRANSPORT DATA
            flnspc(ispec) = .true.
            ntspec = ntspec + 1
            ilbloc = ilbloc + 1

!           INTERPRET THE DATA

!           ITEM 2: INTEGER = 0, 1 OR 2
            valids = chkstr(parstr(2),lenstr(2),ichint)
            IF(valids)THEN
!             MOLECULAR GEOMETRY INDICATOR
              READ(parstr(2),*)imgeom(ispec)
              IF((imgeom(ispec) < 0).OR.(imgeom(ispec) > 2))THEN
                errstr = errstr(1:lenerr)//'mol geom out of range:'
                CALL erline(errstr,ilterr,iefatl)
              END IF
            ELSE
              errstr = errstr(1:lenerr)//'invalid mol geom:'
              CALL erline(errstr,ilterr,iefatl)
            END IF

!           ITEM 3: REAL NUMBER IN F FORMAT
            valids = chkstr(parstr(3),lenstr(3),ichfno)
            IF(valids)THEN
!             LENNARD-JONES POTENTIAL WELL DEPTH IN DEGREES KELVIN
              READ(parstr(3),*)epsokb(ispec)
            ELSE
              errstr = errstr(1:lenerr)//'invalid LJ depth:'
              CALL erline(errstr,ilterr,iefatl)
            END IF

!           ITEM 4: REAL NUMBER IN F FORMAT
            valids = chkstr(parstr(4),lenstr(4),ichfno)
            IF(valids)THEN
!             LENNARD-JONES COLLISION DIAMETER IN ANGSTROMS
              READ(parstr(4),*)sigmad(ispec)
            ELSE
              errstr = errstr(1:lenerr)//'invalid LJ diam:'
              CALL erline(errstr,ilterr,iefatl)
            END IF

!           ITEM 5: REAL NUMBER IN F FORMAT
            valids = chkstr(parstr(5),lenstr(5),ichfno)
            IF(valids)THEN
!             DIPOLE MOMENT IN DEBYE
              READ(parstr(5),*)dimomu(ispec)
            ELSE
              errstr = errstr(1:lenerr)//'invalid dipole mom:'
              CALL erline(errstr,ilterr,iefatl)
            END IF

!           ITEM 6: REAL NUMBER IN F FORMAT
            valids = chkstr(parstr(6),lenstr(6),ichfno)
            IF(valids)THEN
!             POLARISABILITY IN CUBIC ANGSTROMS
              READ(parstr(6),*)polalf(ispec)
            ELSE
              errstr = errstr(1:lenerr)//'invalid polar:'
              CALL erline(errstr,ilterr,iefatl)
            END IF

!           ITEM 7: REAL NUMBER IN F FORMAT
            valids = chkstr(parstr(7),lenstr(7),ichfno)
            IF(valids)THEN
!             ROTATIONAL RELAXATION COLLISION NUMBER AT 298K
              READ(parstr(7),*)zedrot(ispec)
            ELSE
              errstr = errstr(1:lenerr)//'invalid rot col no:'
              CALL erline(errstr,ilterr,iefatl)
            END IF

          END IF
!         CHECK FOR PREEXISTING TRANSPORT DATA

        ELSE

!         SPECIES NOT IN THE LIST: IGNORE
          ilbloc = 0

        END IF
!       COMPARE WITH SPECIES LIST

      END IF
!     CHECK THE FIRST STRING FOR SPECIES NAME

    END IF
!   CHECK THE FIRST STRING FOR CHARACTER STRING
              
  END IF
! CHECK AGAIN FOR BLANK LINE

END DO
! RUN THROUGH THE TRANSPORT DATA

! =============================================================================

! END-OF-FILE CONDITION: IGNORE
1010 CONTINUE

RETURN

! =============================================================================

END SUBROUTINE pdtrin
