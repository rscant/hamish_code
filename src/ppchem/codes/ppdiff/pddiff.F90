SUBROUTINE pddiff

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PDDIFF
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 23-SEP-2012:  CREATED

! DESCRIPTION
! -----------
! PREPROCESSES MOLECULAR DIFFUSION DATA FOR PPDIFF

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_diffin
use com_ppdcom
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
INTEGER :: numstr
PARAMETER(numstr=12)


! EXTERNAL FUNCTION
! ==================
LOGICAL :: chkstr
EXTERNAL chkstr


! LOCAL DATA
! ==========
INTEGER :: lenstr(numstr)
INTEGER :: ispec
INTEGER :: nparse
INTEGER :: istr,istotl
INTEGER :: lenchk

CHARACTER (LEN=80) :: aline
CHARACTER (LEN=50) :: parstr(numstr)
CHARACTER (LEN=50) :: errstr
CHARACTER (LEN=10) :: symchk

LOGICAL :: spcflg(nspcmx)
LOGICAL :: valids


! BEGIN
! =====

! =============================================================================

! REPORT
WRITE(ncrept,*)'Read the diffusion data:'
WRITE(ncrept,*)

! =============================================================================

! READ THE DIFFUSION DATA
! -----------------------
OPEN(UNIT=ncdiff,FILE=fndiff,STATUS='OLD',FORM='FORMATTED', ERR=1010)

! FIVE LINES OF COMMENT ARE IGNORED
! ---------------------------------
READ(ncdiff,'(A)',END=1020)aline
READ(ncdiff,'(A)',END=1020)aline
READ(ncdiff,'(A)',END=1020)aline
READ(ncdiff,'(A)',END=1020)aline
READ(ncdiff,'(A)',END=1020)aline

! INITIALISE THE SPECIES-DETECTED FLAGS
DO ispec = 1, nspec
  spcflg(ispec) = .false.
END DO

! IGNORE HEADER LINE
READ(ncdiff,'(A)',END=1020)aline

1000  CONTINUE

! READ LINE AND INITIALISE PARSER
1100    CONTINUE
READ(ncdiff,'(A)',END=1020)aline
nparse = LEN(aline)
CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
IF(istotl == 0)THEN
  errstr = 'blank line in diffusion data'
  CALL erhand(errstr,iewarn)
  GO TO 1100
END IF
! END OF LOOP 1100

! CHECK FOR END OF LIST
valids = chkstr(parstr(1),lenstr(1),ichend)
IF(valids)THEN

! END OF LIST DETECTED
! CHECK THAT DATA HAS BEEN COLLECTED FOR ALL SPECIES
  ispec = 1
  1200      CONTINUE
  IF(spcflg(ispec))THEN
    IF(ispec < nspec)THEN
      ispec = ispec + 1
      GO TO 1200
    END IF
  ELSE
    errstr = 'end of diffusion data list: data incomplete'
    CALL erhand(errstr,iefatl)
  END IF
! END OF LOOP 1200

ELSE

! CHECK NUMBER OF ITEMS
  IF(numstr < 7)THEN
    errstr = 'invalid diffusion data format'
    CALL erhand(errstr,iefatl)
  END IF

! CHECK SPECIES SYMBOL
  lenchk = lenstr(1)
  symchk(1:lenchk) = parstr(1)(1:lenchk)

  ispec = 1
  1300      CONTINUE
  IF(symchk(1:lenchk) == spcsym(ispec)(1:lensym(ispec)))THEN

!   SPECIES SYMBOL RECOGNISED

!   SET SPECIES FLAG
    spcflg(ispec) = .true.

!   PROCEED TO READ THE SPECIES DATA
    errstr = 'invalid diffusion data format'

!   INTERPRET DATA LINE

!   ITEM 2: INTEGER = 0, 1 OR 2
    valids = chkstr(parstr(2),lenstr(2),ichint)
    IF(valids)THEN
!     MOLECULAR GEOMETRY INDICATOR
      READ(parstr(2),*)imgeom(ispec)
      IF((imgeom(ispec) < 0).OR.(imgeom(ispec) > 2))  &
          CALL erhand(errstr,iefatl)
    ELSE
      CALL erhand(errstr,iefatl)
    END IF

!   ITEM 3: REAL NUMBER IN F FORMAT
    valids = chkstr(parstr(3),lenstr(3),ichfno)
    IF(valids)THEN
!     LENNARD-JONES POTENTIAL WELL DEPTH IN DEGREES KELVIN
      READ(parstr(3),*)epsokb(ispec)
    ELSE
      CALL erhand(errstr,iefatl)
    END IF

!   ITEM 4: REAL NUMBER IN F FORMAT
    valids = chkstr(parstr(4),lenstr(4),ichfno)
    IF(valids)THEN
!     LENNARD-JONES COLLISION DIAMETER IN ANGSTROMS
      READ(parstr(4),*)sigmad(ispec)
    ELSE
      CALL erhand(errstr,iefatl)
    END IF

!   ITEM 5: REAL NUMBER IN F FORMAT
    valids = chkstr(parstr(5),lenstr(5),ichfno)
    IF(valids)THEN
!     DIPOLE MOMENT IN DEBYE
      READ(parstr(5),*)dimomu(ispec)
    ELSE
      CALL erhand(errstr,iefatl)
    END IF

!   ITEM 6: REAL NUMBER IN F FORMAT
    valids = chkstr(parstr(6),lenstr(6),ichfno)
    IF(valids)THEN
!     POLARISABILITY IN CUBIC ANGSTROMS
      READ(parstr(6),*)polalf(ispec)
    ELSE
      CALL erhand(errstr,iefatl)
    END IF

!   ITEM 7: REAL NUMBER IN F FORMAT
    valids = chkstr(parstr(7),lenstr(7),ichfno)
    IF(valids)THEN
!     ROTATIONAL RELAXATION COLLISION NUMBER AT 298K
      READ(parstr(7),*)zedrot(ispec)
    ELSE
      CALL erhand(errstr,iefatl)
    END IF

  ELSE

!   SPECIES SYMBOL NOT RECOGNISED

    IF(ispec < nspec)THEN

!     CHECK THE NEXT SPECIES SYMBOL
      ispec = ispec + 1
      GO TO 1300

    ELSE

!     ALL SPECIES CHECKED - NO MATCH
!     IGNORE THE SPECIES DATA
      CONTINUE

    END IF

!   END OF LOOP 1300

  END IF
! CHECK SPECIES SYMBOL

! READ ANOTHER LINE
  GO TO 1000

END IF
! CHECK FOR END OF FILE

! END OF LOOP 1000

! =============================================================================

! READ THE CONVERSION FACTORS
! ---------------------------
! IGNORE TITLE LINE
READ(ncdiff,'(A)',END=1020)aline

! READ CONVERSION FACTOR DATA
2000  CONTINUE
READ(ncdiff,'(A)',END=1020)aline

nparse = LEN(aline)
!  WRITE(NCREPT,'(A)')ALINE
CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
IF(istotl == 0)THEN
  errstr = 'blank line in conversion factor data'
  CALL erhand(errstr,iewarn)
  GO TO 2000
END IF
! END OF LOOP 2000

! CHECK NUMBER OF ITEMS
IF(numstr < 4)THEN
  errstr = 'invalid conversion factor data format'
  CALL erhand(errstr,iefatl)
END IF

! ITEM 1: REAL NUMBER IN E FORMAT
valids = chkstr(parstr(1),lenstr(1),ichrno)
IF(valids)THEN
! CONVERSION FOR LENNARD-JONES POTENTIAL WELL DEPTH TO DEGREES KELVIN
  READ(parstr(1),*)cljp2k
ELSE
  CALL erhand(errstr,iefatl)
END IF

! ITEM 2: REAL NUMBER IN E FORMAT
valids = chkstr(parstr(2),lenstr(2),ichrno)
IF(valids)THEN
! CONVERSION FOR LENNARD-JONES COLLISION DIAMETER TO METRES
  READ(parstr(2),*)cljd2m
ELSE
  CALL erhand(errstr,iefatl)
END IF

! ITEM 3: REAL NUMBER IN E FORMAT
valids = chkstr(parstr(3),lenstr(3),ichrno)
IF(valids)THEN
! CONVERSION FOR DIPOLE MOMENT IN DEBYE
  READ(parstr(3),*)cdm2si
ELSE
  CALL erhand(errstr,iefatl)
END IF

! ITEM 4: REAL NUMBER IN E FORMAT
valids = chkstr(parstr(4),lenstr(4),ichrno)
IF(valids)THEN
! CONVERSION FOR POLARISABILITY TO CUBIC METRES
  READ(parstr(4),*)cpl2m3
ELSE
  CALL erhand(errstr,iefatl)
END IF

! =============================================================================

! CLOSE THE DIFFUSION DATA FILE
! -----------------------------
CLOSE(ncdiff)

! =============================================================================

! CONVERT UNITS TO SI
DO ispec = 1, nspec

  epsokb(ispec) = epsokb(ispec)*cljp2k
  sigmad(ispec) = sigmad(ispec)*cljd2m
  dimomu(ispec) = dimomu(ispec)*cdm2si
  polalf(ispec) = polalf(ispec)*cpl2m3

END DO

! =============================================================================

! FILE ERROR HANDLER
GO TO 1030
1010  errstr = 'Error opening diffusion data file:'
CALL erhand(errstr,iefatl)
1020  errstr = 'unexpected end of diffusion data file'
CALL erhand(errstr,iefatl)
1030  CONTINUE
! END OF FILE ERROR HANDLER

! =============================================================================

!! OPTIONAL REPORT
! WRITE(ncrept,*)'Molecular data (in SI units)'
! WRITE(ncrept,'(I5)')nspec
! WRITE(ncrept,9010)')
!9010  FORMAT(17X,'  LJ well   ','  col.diam  ','  dip.mom   ',
! +           '  polariz.')
! DO ispec = 1, nspec
!  WRITE(ncrept,'(I5,2X,A10,4(1PE12.4))')ispec,spcsym(ispec),
! +        epsokb(ispec),sigmad(ispec),dimomu(ispec),
! +        polalf(ispec)
! ENDDO
! WRITE(ncrept,*)

! =============================================================================


RETURN
END SUBROUTINE pddiff
