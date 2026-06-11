SUBROUTINE ppmbdy

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PPMBDY
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 26-SEP-2002:  CREATED

! DESCRIPTION
! -----------
! PREPROCESSES CHEMICAL MECHANISM THIRD BODY DATA FOR PPCHEM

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
INTEGER :: numstr,lenmax
PARAMETER(numstr=12, lenmax=50)


! EXTERNAL FUNCTION
! =================
LOGICAL :: chkstr
EXTERNAL chkstr


! LOCAL DATA
! ==========
INTEGER :: lensbc(nbdymx)
INTEGER :: lenstr(numstr)
INTEGER :: ispec,jspec
INTEGER :: ibody,nspbc
INTEGER :: nparse
INTEGER :: istr,istotl
INTEGER :: lens3b

CHARACTER (LEN=10) :: sbcsym(nspcmx)
CHARACTER (LEN=80) :: aline
CHARACTER (LEN=50) :: parstr(numstr)
CHARACTER (LEN=50) :: errstr
CHARACTER (LEN=10) :: sym3bl

LOGICAL :: valids


! BEGIN
! =====

! =============================================================================

! READ THE THIRD BODY LIST
! ------------------------
! READ AND IGNORE HEADER LINE
READ(ncmech,'(A)',END=1010)aline
WRITE(ncrept,'(A)')aline

! READ AND PARSE EACH LINE OF THE THIRD BODY LIST
nbody = 0
nspbc = 0
1100  CONTINUE

! READ LINE AND INITIALISE PARSER
READ(ncmech,'(A)',END=1010)aline
nparse = LEN(aline)
WRITE(ncrept,'(A)')aline

CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)

! CONDITION FOR END OF THIRD BODY LIST
valids = chkstr(parstr(1),lenstr(1),ichend)
IF(valids)THEN

! THIRD BODY LIST FINISHED - DROP THROUGH TO MECHANISM LIST
  CONTINUE

ELSE

  IF(istotl == 0)THEN

    errstr = 'blank line in third body list'
    CALL erhand(errstr,iewarn)

  ELSE

!   CONVERT STRINGS TO THIRD BODY DATA
    IF((parstr(1)(1:1) >= '0') .AND.(parstr(1)(1:1) <= '9'))THEN

!     1ST STRING BEGINS WITH A NUMBER => NEW THIRD BODY
!     INCREMENT THIRD BODY COUNTER AND CHECK THIRD BODY
      nbody = nbody + 1
      IF(nbody > nbdymx)THEN
        errstr = 'max no. of third bodies exceeded'
        CALL erhand(errstr,iefatl)
      END IF

!     CHECK FOR VALID NUMBERS
      valids = chkstr(parstr(1),lenstr(1),ichint)
      IF(.NOT.valids)THEN
        errstr = 'third body number incorrect'
        CALL erhand(errstr,iefatl)
      END IF
      READ(parstr(1)(1:lenstr(1)),*)ibody
      IF(ibody /= nbody)THEN
        errstr = 'third body number out of order'
        CALL erhand(errstr,iefatl)
      END IF
      numbdy(nbody) = ibody

!     2ND STRING MUST BE THE THIRD BODY SYMBOL
      lens3b = lenstr(2)
      sym3bl(1:lens3b) = parstr(2)(1:lens3b)
!     CHECK THIRD BODY SYMBOL IS NOT REPEATED
      ibody = 1
      1200          CONTINUE
      IF(sym3bl(1:lens3b) == bdysym(ibody)(1:lenbdy(ibody)))THEN
        errstr = 'third body symbol duplicated'
        CALL erhand(errstr,iefatl)
      ELSE
        IF(ibody < nbody)THEN
          ibody = ibody + 1
          GO TO 1200
        ELSE
!         DROP THROUGH TO SPECIES SYMBOL CHECK
          CONTINUE
        END IF
      END IF
!     END OF LOOP 1200
!     CHECK THIRD BODY SYMBOL IS NOT A SPECIES SYMBOL
      ispec = 1
      1300          CONTINUE
      IF(sym3bl(1:lens3b) == spcsym(ispec)(1:lensym(ispec)))THEN
        errstr = 'third body symbol same as a species symbol'
        CALL erhand(errstr,iefatl)
      ELSE
        IF(ispec < nspec)THEN
          ispec = ispec + 1
          GO TO 1300
        ELSE
          bdysym(nbody) = sym3bl(1:lens3b)
          lenbdy(nbody) = lens3b
        END IF
      END IF
!     END OF LOOP 1300

!     CLEAR THE SPECIES CHECKING STRINGS
      DO ispec = 1, nspec
        sbcsym(ispec) = '          '
        lensbc(ispec) = 0
      END DO
      nspbc = 0

    ELSE

!     1ST STRING MUST BE A SPECIES SYMBOL
      lens3b = lenstr(1)
      sym3bl(1:lens3b) = parstr(1)(1:lens3b)

!     CHECK SPECIES SYMBOL IS VALID AND ENUMERATE
      ispec = 1
      1400          CONTINUE
      IF(sym3bl(1:lens3b) == spcsym(ispec)(1:lensym(ispec)))THEN
        CONTINUE
      ELSE
        IF(ispec < nspec)THEN
          ispec = ispec + 1
          GO TO 1400
        ELSE
          errstr = 'species not found'
          CALL erhand(errstr,iefatl)
        END IF
      END IF
!     END OF LOOP 1400
      jspec = ispec

!     CHECK SPECIES SYMBOL IS NOT REPEATED
      ispec = 1
      1500          CONTINUE
      IF(sym3bl(1:lens3b) == sbcsym(ispec)(1:lensbc(ispec)))THEN
        errstr = 'species duplicated in 3rd body efficiency list'
        CALL erhand(errstr,iefatl)
      ELSE
        IF(ispec < nspbc)THEN
          ispec = ispec + 1
          GO TO 1500
        ELSE
          IF(nspbc < nspec)THEN
            nspbc = nspbc + 1
          ELSE
            errstr = 'too many species in 3rd body efficiency list'
            CALL erhand(errstr,iefatl)
          END IF
          sbcsym(nspbc)(1:lens3b) = sym3bl(1:lens3b)
          lensbc(nspbc) = lens3b
        END IF
      END IF
!     END OF LOOP 1500

!     2ND STRING MUST BE A THIRD BODY EFFICIENCY - CONVERT
!     CHECK FOR VALID NUMBERSIRD BODY EFFICIENCY - CONVERT
      valids = chkstr(parstr(2),lenstr(2),ichrno)
      IF(.NOT.valids)THEN
        errstr = 'third body efficiency format incorrect'
        CALL erhand(errstr,iefatl)
      END IF
      READ(parstr(2)(1:lenstr(2)),*)effy3b(jspec,nbody)

    END IF

  END IF

! READ ANOTHER LINE
  GO TO 1100

END IF

! END OF LOOP 1100
WRITE(ncrept,*)

! NBODY NOW CONTAINS THE NUMBER OF THIRD BODIES

! =============================================================================

! MECHANISM END-OF-FILE ERROR HANDLER
GO TO 1020
1010  errstr = 'unexpected end of mechanism file'
CALL erhand(errstr,iefatl)
1020  CONTINUE
! END OF MECHANISM END-OF-FILE ERROR HANDLER

! =============================================================================


RETURN
END SUBROUTINE ppmbdy
