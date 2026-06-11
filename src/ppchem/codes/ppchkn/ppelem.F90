SUBROUTINE ppelem

! *****************************************************************************

! PPELEM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! PREPROCESSES ELEMENT DATA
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
INTEGER :: ielem,ibloc
INTEGER :: lcarry

CHARACTER (LEN=80) :: aline
CHARACTER (LEN=50) :: parstr(nstrmx)
CHARACTER (LEN=50) :: capstr
CHARACTER (LEN=50) :: errstr
CHARACTER (LEN=2)  :: pcarry

LOGICAL :: valids


! BEGIN
! =====

! =============================================================================

! READ THE MECHANISM FILE
! -----------------------
ielem = 0
ibloc = 0
lcarry = 0

! LOOP OVER LINES
nelem = 0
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
    CALL parelm(aline,nparse,nstrmx,lenstr,parstr,numstr,istotl)
    DO jstr = 1, numstr
      kstr = LEN_TRIM(parstr(jstr))
    END DO
    
!   CHECK THE FIRST STRING
    valids = chkstr(parstr(1),lenstr(1),ichard)
    IF(.NOT.valids)THEN
      errstr = 'ELEMENT data: error at start of line'
      CALL erline(errstr,ilread,iefatl)
    ENDIF

!   CHECK FOR ELEMENT KEYWORD
    lencap = lenstr(1)
    capstr(1:lencap) = allcap(parstr(1),lenstr(1))
    IF(((lencap == 8).AND.(capstr(1:lencap) == 'ELEMENTS'))  &
      .OR.((lencap == 4).AND.(capstr(1:lencap) == 'ELEM')))THEN

!     START OF ELEMENT BLOCK
      ibloc = 1

!     CHECK REST OF LINE
      IF(numstr > 1)THEN
        ifrstr = 2
        CALL ppelin(parstr,lenstr,numstr,ifrstr,ielem,ibloc,pcarry,lcarry)
      ENDIF

    ELSE IF((lencap == 3).AND.(capstr(1:lencap) == 'END'))THEN

!     END OF ELEMENT BLOCK
      IF(ibloc > 0)THEN
        ibloc = 0
      ELSE
        errstr = 'ELEMENT data: misplaced END'
        CALL erline(errstr,ilread,iefatl)
      ENDIF
      
    ELSE IF((lencap >= 1).AND.(lencap <= 2))THEN

!     CHECK FOR DELIMITER
      IF((lencap == 1).AND.(capstr(1:1) == '/'))THEN

!       DELIMITER INDICATING A NUMERIC DATA ITEM
        IF(lcarry > 0)THEN
          ifrstr = 1
          CALL ppelin(parstr,lenstr,numstr,ifrstr,ielem,ibloc,pcarry,lcarry)
        ELSE
          errstr = 'ELEMENT data: misplaced numeric item'
          CALL erline(errstr,ilread,iefatl)
        ENDIF

      ELSE
            
!       NO DELIMITER: POSSIBLE ELEMENT NAME
        ifrstr = 1
        CALL ppelin(parstr,lenstr,numstr,ifrstr,ielem,ibloc,pcarry,lcarry)

      ENDIF
!     CHECK FOR DELIMITER

    ELSE IF((capstr(1:lencap) == 'SPECIES')  &
           .OR.(capstr(1:lencap) == 'SPEC'))THEN

!     END OF ELEMENT DATA
      BACKSPACE(ncinpt)
      ilread = ilread - 1
      ilcont = ilcont - 1
      EXIT

    ELSE

!     ERROR CONDITION
      errstr = 'ELEMENT data: invalid line'
      CALL erline(errstr,ilread,iefatl)

    ENDIF
!   CHECK FOR ELEMENT KEYWORD

  ENDIF
! CHECK AGAIN FOR BLANK LINE

END DO
! LOOP OVER LINES

nelem = ielem

! REPORT
WRITE(ncrept,*)'Element list:'
WRITE(ncrept,*)'------------'
WRITE(ncrept,*)'  No.    Element     Atomic weight'
DO ielem = 1, nelem
 WRITE(ncrept,'(I5,7X,A2,8X,F10.4)')ielem,elmsym(ielem),elmmas(ielem)
END DO
WRITE(ncrept,*)

RETURN

! =============================================================================

! END-OF-FILE ERROR HANDLER
1010  errstr = 'ELEMENT data: unexpected end of mechanism file'
CALL erline(errstr,ilread,iefatl)

! =============================================================================

END SUBROUTINE ppelem
