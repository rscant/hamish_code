SUBROUTINE ppspec

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PPSPEC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 23-SEP-2002:  CREATED
! 28-JUL-2023:  RSC FIX THE REFERENCE PRESSURE

! DESCRIPTION
! -----------
! PREPROCESSES SPECIES DATA FOR PPCHEM

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_chemin
use com_ppccom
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
INTEGER :: ic,jc
INTEGER :: itint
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

! READ THE SPECIES DATA
! ---------------------
OPEN(UNIT=ncthrm,FILE=fnthrm,STATUS='OLD',FORM='FORMATTED', ERR=1010)

! FIVE LINES OF COMMENT ARE IGNORED
! ---------------------------------
READ(ncthrm,'(A)',END=1020)aline
READ(ncthrm,'(A)',END=1020)aline
READ(ncthrm,'(A)',END=1020)aline
READ(ncthrm,'(A)',END=1020)aline
READ(ncthrm,'(A)',END=1020)aline

! READ THE REFERENCE PRESSURE
READ(ncthrm,*)prefgb

! SPECIES-DETECTED FLAGS
DO ispec = 1, nspcmx
  spcflg(ispec) = .false.
END DO

WRITE(ncrept,*)'Species data found for:'
1000  CONTINUE

! READ LINE AND INITIALISE PARSER
1100    CONTINUE
READ(ncthrm,'(A)',END=1020)aline
nparse = LEN(aline)
WRITE(ncrept,'(A)')aline
CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
IF(istotl == 0)THEN
  errstr = 'blank line in species data'
  CALL erhand(errstr,iewarn)
  GO TO 1100
END IF
! END OF LOOP 1100

! CHECK FOR END OF FILE
valids = chkstr(parstr(1),lenstr(1),ichend)
IF(valids)THEN

! END OF FILE DETECTED
! CHECK THAT DATA HAS BEEN COLLECTED FOR ALL SPECIES
  ispec = 1
  1200      CONTINUE
  IF(spcflg(ispec))THEN
    IF(ispec < nspec)THEN
      ispec = ispec + 1
      GO TO 1200
    END IF
  ELSE
    errstr = 'end of species file: species data incomplete'
    CALL erhand(errstr,iefatl)
  END IF
! END OF LOOP 1200

ELSE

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
    errstr = 'invalid species data format'

!   LINE 1: WMOLAR
    READ(ncthrm,'(A)',END=1020)aline
    nparse = LEN(aline)
!    WRITE(NCREPT,'(A)')ALINE
    CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
    IF(istr < 1)THEN
      CALL erhand(errstr,iefatl)
    ELSE
      valids = chkstr(parstr(1),lenstr(1),ichrno)
      IF(.NOT.valids)CALL erhand(errstr,iefatl)
    END IF
    READ(parstr(1),*)wmolar(ispec)

!   LINE 2: CLEWIS
    READ(ncthrm,'(A)',END=1020)aline
    nparse = LEN(aline)
!    WRITE(NCREPT,'(A)')ALINE
    CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
    IF(istr < 1)THEN
      CALL erhand(errstr,iefatl)
    ELSE
      valids = chkstr(parstr(1),lenstr(1),ichrno)
      IF(.NOT.valids)CALL erhand(errstr,iefatl)
    END IF
    READ(parstr(1),*)clewis(ispec)

!   LINE 3: NTINT
    READ(ncthrm,'(A)',END=1020)aline
    nparse = LEN(aline)
!    WRITE(NCREPT,'(A)')ALINE
    CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
    IF(istr < 1)THEN
      CALL erhand(errstr,iefatl)
    ELSE
      valids = chkstr(parstr(1),lenstr(1),ichint)
      IF(.NOT.valids)CALL erhand(errstr,iefatl)
    END IF
    READ(parstr(1),*)ntint(ispec)

!   LINE 4 TO END-OF-SPECIES
    DO ic = 1,ntint(ispec)
      READ(ncthrm,'(A)',END=1020)aline
      nparse = LEN(aline)
!      WRITE(NCREPT,'(A)')ALINE
      CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
      IF(istr < 4)THEN
        CALL erhand(errstr,iefatl)
      ELSE
        valids = chkstr(parstr(1),lenstr(1),ichint)
        IF(.NOT.valids)CALL erhand(errstr,iefatl)
        valids = chkstr(parstr(2),lenstr(2),ichrno)
        IF(.NOT.valids)CALL erhand(errstr,iefatl)
        valids = chkstr(parstr(3),lenstr(3),ichrno)
        IF(.NOT.valids)CALL erhand(errstr,iefatl)
        valids = chkstr(parstr(4),lenstr(4),ichint)
        IF(.NOT.valids)CALL erhand(errstr,iefatl)
      END IF
      READ(parstr(1),*)itint
      READ(parstr(2),*)tintlo(itint,ispec)
      READ(parstr(3),*)tinthi(itint,ispec)
      READ(parstr(4),*)ncofcp(itint,ispec)
      DO jc = 1,ncofcp(itint,ispec)
        READ(ncthrm,'(A)',END=1020)aline
        nparse = LEN(aline)
!        WRITE(NCREPT,'(A)')ALINE
        CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
        IF(istr < 1)THEN
          CALL erhand(errstr,iefatl)
        ELSE
          valids = chkstr(parstr(1),lenstr(1),ichrno)
          IF(.NOT.valids)CALL erhand(errstr,iefatl)
        END IF
        READ(parstr(1),*)acofcp(jc,ic,ispec)
      END DO
    END DO

!   END-OF-SPECIES LINE
    READ(ncthrm,'(A)',END=1020)aline
    nparse = LEN(aline)
!    WRITE(NCREPT,'(A)')ALINE
    CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
    valids = chkstr(parstr(1),lenstr(1),ichend)
    IF(.NOT.valids)THEN
      errstr = 'species file: missing END'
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
!     READ AND IGNORE THE SPECIES DATA

!     READ ON UNTIL END OF SPECIES DATA BLOCK
      1400            CONTINUE
      READ(ncthrm,'(A)',END=1020)aline
      nparse = LEN(aline)
!      WRITE(NCREPT,'(A)')ALINE
      CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
      valids = chkstr(parstr(1),lenstr(1),ichend)
      IF(.NOT.valids)GO TO 1400
!     END OF LOOP 1400 1400

    END IF

!   END OF LOOP 1300

  END IF
! CHECK SPECIES SYMBOL

! READ ANOTHER LINE
  GO TO 1000

END IF
! CHECK FOR END OF FILE

! END OF LOOP 1000
WRITE(ncrept,*)

! =============================================================================

! CLOSE THE SPECIES FILE
! ----------------------
CLOSE(ncthrm)

! =============================================================================

! SPECIES FILE ERROR HANDLER
GO TO 1030
1010  errstr = 'Error opening species file:'
CALL erhand(errstr,iefatl)
1020  errstr = 'unexpected end of species data file'
CALL erhand(errstr,iefatl)
1030  CONTINUE
! END OF SPECIES FILE ERROR HANDLER

! =============================================================================


RETURN
END SUBROUTINE ppspec
