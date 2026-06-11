SUBROUTINE ppspec

! *****************************************************************************

! PPSPEC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! PREPROCESSES SPECIES DATA
! USING A MECHANISM FILE IN CHEMKIN FORMAT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
USE com_ppchkn
! -----------------------------------------------------------------------------


! EXTERNAL FUNCTIONS
! ==================
CHARACTER*50 :: allcap
EXTERNAL allcap
LOGICAL :: chkstr
EXTERNAL chkstr


! LOCAL DATA
! ==========
INTEGER :: lenstr(nstrmx)
INTEGER :: nparse,iparse
INTEGER :: numstr,ifrstr,istotl
INTEGER :: ispec,ibloc

CHARACTER (LEN=80) :: aline
CHARACTER (LEN=50) :: parstr(nstrmx)
CHARACTER (LEN=50) :: capstr
CHARACTER (LEN=50) :: errstr

LOGICAL :: valids


! BEGIN
! =====

! =============================================================================

! READ THE MECHANISM FILE
! -----------------------
ispec = 0
ibloc = 0

! LOOP OVER LINES
nspec = 0
DO

! READ THE INPUT FILE
  READ(ncinpt,'(A)',END=1010)aline
  nparse = LEN_TRIM(aline)
  ilread = ilread + 1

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
    CALL parspc(aline,nparse,nstrmx,lenstr,parstr,numstr,istotl)
    DO jstr = 1, numstr
      parstr(jstr) = ADJUSTL(parstr(jstr))
      lenstr(jstr) = LEN_TRIM(parstr(jstr))
    END DO
    
!   CHECK THE FIRST STRING
    valids = chkstr(parstr(1),lenstr(1),ichsym)
    IF(.NOT.valids)THEN
      errstr = 'SPECIES data: error at start of line:'
      CALL erline(errstr,ilread,iefatl)
    ENDIF

!   CHECK FOR SPECIES KEYWORD
    lencap = lenstr(1)
    capstr(1:lencap) = allcap(parstr(1),lenstr(1))
    IF(((lencap == 7).AND.(capstr(1:lencap) == 'SPECIES'))  &
      .OR.((lencap == 4).AND.(capstr(1:lencap) == 'SPEC')))THEN

!     START OF SPECIES BLOCK
      ibloc = ibloc + 1

!     CHECK REST OF LINE
      IF(numstr > 1)THEN
        ifrstr = 2
        CALL ppspin(parstr,lenstr,numstr,ifrstr,ispec,ibloc)
      ENDIF

    ELSE IF((lencap == 3).AND.(capstr(1:lencap) == 'END'))THEN

!     END OF SPECIES BLOCK
      IF(ibloc > 0)THEN
        ibloc = 0
      ELSE
        errstr = 'SPECIES data: misplaced END:'
        CALL erline(errstr,ilread,iefatl)
      ENDIF
      
    ELSE IF((lencap >= 1).AND.(lencap <= nspsym))THEN

      IF((lencap == 6).AND.(capstr(1:lencap) == 'THERMO'))THEN

!       END OF SPECIES DATA
        BACKSPACE(ncinpt)
        ilread = ilread - 1
        ilcont = ilcont - 1
        EXIT

      ELSE IF(((lencap == 9).AND.(capstr(1:lencap) == 'REACTIONS'))  &
             .OR.((lencap == 4).AND.(capstr(1:lencap) == 'REAC')))THEN

!       END OF SPECIES DATA
        BACKSPACE(ncinpt)
        ilread = ilread - 1
        ilcont = ilcont - 1
        EXIT

      ELSE
              
!       POSSIBLE SPECIES NAME
        ifrstr = 1
        CALL ppspin(parstr,lenstr,numstr,ifrstr,ispec,ibloc)

      END IF

    ELSE

!     ERROR CONDITION
      errstr = 'SPECIES data: invalid line:'
      CALL erline(errstr,ilread,iefatl)

    END IF
!   CHECK FOR SPECIES KEYWORD

  END IF
! CHECK AGAIN FOR BLANK LINE

END DO
! LOOP OVER LINES

nspec = ispec
DO ispec = 1, nspec
  numspc(ispec) = ispec
END DO

! SET DEFAULT LEWIS NUMBERS
DO ispec = 1, nspec
  clewis(ispec) = one
END DO

! REPORT
WRITE(ncrept,*)'Species list:'
WRITE(ncrept,*)'------------'
WRITE(ncrept,*)'  No.     Species'
DO ispec = 1, nspec
  WRITE(ncrept,'(I5,7X,A,I5)')ispec,spcsym(ispec),lensym(ispec)
END DO
WRITE(ncrept,*)

RETURN

! =============================================================================

! END-OF-FILE ERROR HANDLER
1010  errstr = 'SPECIES data: unexpected end of mechanism file:'
CALL erline(errstr,ilread,iefatl)

! =============================================================================

END SUBROUTINE ppspec
