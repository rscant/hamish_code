SUBROUTINE ppmspc

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PPMSPC

! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 23-SEP-2002:  CREATED

! DESCRIPTION
! -----------
! PREPROCESSES CHEMICAL MECHANISM SPECIES DATA FOR PPCHEM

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
INTEGER :: istr,jstr,istotl
INTEGER :: namlen
INTEGER :: lenchk

CHARACTER (LEN=80) :: aline
CHARACTER (LEN=50) :: parstr(numstr)
CHARACTER (LEN=50) :: errstr
CHARACTER (LEN=10) :: symchk

LOGICAL :: valids


! BEGIN
! =====

! =============================================================================

! READ THE SPECIES LIST
! ---------------------
! READ AND IGNORE HEADER LINE
READ(ncmech,'(A)',END=1010)aline
WRITE(ncrept,'(A)')aline

! READ AND PARSE EACH LINE OF THE SPECIES LIST
nspec = 0
1000  CONTINUE

! INCREMENT SPECIES COUNTER AND CHECK
nspec = nspec + 1
IF(nspec > nspcmx)THEN
  errstr = 'max no. of species exceeded'
  CALL erhand(errstr,iefatl)
END IF

! READ LINE AND INITIALISE PARSER
READ(ncmech,'(A)',END=1010)aline
nparse = LEN(aline)
WRITE(ncrept,'(A)')aline

CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)

! CONDITION FOR END OF SPECIES LIST
valids = chkstr(parstr(1),lenstr(1),ichend)
IF(valids)THEN

!   SPECIES LIST FINISHED - DROP THROUGH TO MECHANISM LIST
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

!   CHECK SPECIES SYMBOL DOES NOT END WITH "D" OR "E"
!   REQUIRED TO AVOID CONFLICT WITH RATE DATA FORMAT"
    IF((symchk(lenchk:lenchk) == 'D') .OR.(symchk(lenchk:lenchk) == 'E'))THEN
      errstr = 'species name cannot end with D or E'
      CALL erhand(errstr,iefatl)
    END IF

!   CHECK SPECIES SYMBOL IS NOT REPEATED
    ispec = 1
    1100        CONTINUE
    IF(symchk(1:lenchk) == spcsym(ispec)(1:lensym(ispec)))THEN
      errstr = 'species symbol duplicated'
      CALL erhand(errstr,iefatl)
    ELSE
      IF(ispec < nspec)THEN
        ispec = ispec + 1
        GO TO 1100
      ELSE
        spcsym(nspec) = symchk(1:lenchk)
        lensym(nspec) = lenchk
      END IF
    END IF
!   END OF LOOP 1100

!   SPECIES NAME
    spcnam(nspec) = parstr(3)(1:lenstr(3))
    namlen = lenstr(3)
    DO jstr = 4,istr
      spcnam(nspec) = spcnam(nspec)(1:namlen)  &
          //' '//parstr(jstr)(1:lenstr(jstr))
      namlen = namlen + 1 + lenstr(istr)
    END DO
    lennam(nspec) = namlen

  END IF

! READ ANOTHER LINE
  GO TO 1000

END IF

! END OF LOOP 1000
WRITE(ncrept,*)

! NSPEC NOW CONTAINS THE NUMBER OF SPECIES

! =============================================================================

! END-OF-FILE ERROR HANDLER
GO TO 1020
1010  errstr = 'unexpected end of mechanism file'
CALL erhand(errstr,iefatl)
1020  CONTINUE
! END OF END-OF-FILE ERROR HANDLER

! =============================================================================


RETURN
END SUBROUTINE ppmspc
