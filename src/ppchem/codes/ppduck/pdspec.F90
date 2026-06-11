SUBROUTINE pdspec

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PDSPEC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 23-SEP-2012:  CREATED
! 30-SEP-2024:  RSC MODIFIED FOR PPDUCK

! DESCRIPTION
! -----------
! PREPROCESSES SPECIES DATA FOR PPDUCK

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
PARAMETER(numstr=4)


! EXTERNAL FUNCTION
! ==================
LOGICAL :: chkstr
EXTERNAL chkstr


! LOCAL DATA
! ==========
INTEGER :: lenstr(numstr)
INTEGER :: nparse
INTEGER :: istr,jstr,istotl
INTEGER :: lenchk
INTEGER :: ispec

CHARACTER (LEN=80) :: aline
CHARACTER (LEN=50) :: parstr(numstr)
CHARACTER (LEN=50) :: errstr
CHARACTER (LEN=16) :: symchk

LOGICAL :: valids


! BEGIN
! =====

! REPORT
WRITE(ncrept,*)'Read the species data:'
WRITE(ncrept,*)

! =============================================================================

! READ THE SPECIES DATA FILE
! --------------------------
OPEN(UNIT=ncspec,FILE=fnspec,STATUS='OLD',FORM='FORMATTED', ERR=1000)

! FIVE LINES OF COMMENT ARE IGNORED
! ---------------------------------
READ(ncspec,'(A)',END=1000)aline
READ(ncspec,'(A)',END=1000)aline
READ(ncspec,'(A)',END=1000)aline
READ(ncspec,'(A)',END=1000)aline
READ(ncspec,'(A)',END=1000)aline

! =============================================================================

! READ THE SPECIES LIST
! ---------------------

! READ AND IGNORE HEADER LINE
READ(ncspec,'(A)',END=1000)aline

! READ AND PARSE EACH LINE OF THE SPECIES LIST
nspec = 0
lenchk = 0
2000  CONTINUE

! INCREMENT SPECIES COUNTER AND CHECK
nspec = nspec + 1
IF(nspec > nspcmx)THEN
  errstr = 'max no. of species exceeded'
  CALL erhand(errstr,iefatl)
END IF

! READ LINE AND INITIALISE PARSER
READ(ncspec,'(A)',END=1000)aline
nparse = LEN(aline)

CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)

! CONDITION FOR END OF SPECIES LIST
valids = chkstr(parstr(1),lenstr(1),ichend)

IF(valids)THEN

! SPECIES LIST FINISHED
  nspec = nspec - 1

ELSE

  IF(istotl == 0)THEN

    errstr = 'blank line in species list'
    CALL erhand(errstr,iewarn)

  ELSE

!   CONVERT STRINGS TO SPECIES DATA

!   SPECIES NUMBER
!   CHECK FOR VALID NUMBERS
    DO jstr = 1, lenstr(1)
      IF((parstr(1)(jstr:jstr) < '0') .OR.(parstr(1)(jstr:jstr) > '9'))THEN
        errstr = 'species number format incorrect'
        CALL erhand(errstr,iefatl)
      END IF
    END DO
    READ(parstr(1)(1:lenstr(1)),*)ispec
    IF(ispec /= nspec)THEN
      errstr = 'species number out of order'
      CALL erhand(errstr,iefatl)
    END IF
    numspc(nspec) = ispec

!   SPECIES SYMBOL
    lenchk = lenstr(2)
    symchk(1:lenchk) = parstr(2)(1:lenchk)

!!   CHECK SPECIES SYMBOL DOES NOT END WITH "D" OR "E"
!!   REQUIRED TO AVOID CONFLICT WITH RATE DATA FORMAT
!    IF((symchk(lenchk:lenchk) == 'D') .OR.(symchk(lenchk:lenchk) == 'E'))THEN
!      errstr = 'species name cannot end with D or E'
!      CALL erhand(errstr,iefatl)
!    END IF

!   CHECK SPECIES SYMBOL IS NOT REPEATED
    ispec = 1
    2030        CONTINUE
    IF(ispec < nspec)THEN
      IF(symchk(1:lenchk) == spcsym(ispec)(1:lensym(ispec)))THEN
        errstr = 'species symbol duplicated'
        CALL erhand(errstr,iefatl)
      ELSE
        ispec = ispec + 1
        GO TO 2030
      END IF
    ELSE
      spcsym(nspec) = symchk(1:lenchk)
      lensym(nspec) = lenchk
    END IF
!   END OF LOOP 2030

!   SPECIES MOLAR MASS
    valids = chkstr(parstr(3),lenstr(3),ichrno)
    IF(valids)THEN
      READ(parstr(3)(1:lenstr(3)),*)wmolar(nspec)
    ELSE
      errstr = 'molar mass data format incorrect'
      CALL erhand(errstr,iefatl)
    END IF

!   SPECIES LEWIS NUMBER
    valids = chkstr(parstr(4),lenstr(4),ichrno)
    IF(valids)THEN
      READ(parstr(4)(1:lenstr(4)),*)clewis(nspec)
    ELSE
      errstr = 'Lewis no. data format incorrect'
      CALL erhand(errstr,iefatl)
    END IF

  END IF

! READ ANOTHER LINE
  GO TO 2000

END IF

! END OF LOOP 2000

! NSPEC NOW CONTAINS THE NUMBER OF SPECIES

! =============================================================================

! FILE ERROR HANDLER
GO TO 1010
1000  WRITE(ncrept,*)'Error in species data file:'
WRITE(ncrept,*)fnspec
WRITE(ncrept,*)'Premature end of file'
WRITE(ncrept,*)'- exiting from PPDUCK'
WRITE(ncrept,*)
STOP
1010  CONTINUE
! END OF FILE ERROR HANDLER

! =============================================================================

! READ THE LAST LINE
! ------------------
READ(ncspec,'(A)')aline

! CLOSE THE SPECIES DATA FILE
! ---------------------------
CLOSE(ncspec)

! =============================================================================

! INITIALISE THE SPECIES-DETECTED FLAGS
DO ispec = 1, nspec
  spcfld(ispec) = .false.
END DO

! =============================================================================


RETURN
END SUBROUTINE pdspec
