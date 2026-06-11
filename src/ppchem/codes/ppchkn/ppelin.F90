SUBROUTINE ppelin(parstr,lenstr,numstr,ifrstr,ielem,ibloc,pcarry,lcarry)

! *****************************************************************************

! PPELIN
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
! PROCESSES A LINE OF DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use com_ppchkn
! -----------------------------------------------------------------------------


! EXTERNAL FUNCTION
! =================
CHARACTER*50 :: allcap
EXTERNAL allcap
INTEGER :: elfind,elmchk
EXTERNAL elfind,elmchk
LOGICAL :: chkstr
EXTERNAL chkstr


! ARGUMENTS
! =========
CHARACTER (LEN=50), INTENT(IN)    :: parstr(*)
INTEGER, INTENT(IN)               :: lenstr(*)
INTEGER, INTENT(IN)               :: numstr,ifrstr
INTEGER, INTENT(IN OUT)           :: ielem,ibloc
CHARACTER (LEN=2), INTENT(IN OUT) :: pcarry
INTEGER, INTENT(IN OUT)           :: lcarry


! LOCAL DATA
! ==========
INTEGER :: jstr,ifound,jelem

CHARACTER (LEN=50) :: capstr
CHARACTER (LEN=50) :: errstr
LOGICAL :: valids,flelem


! BEGIN
! =====

! =============================================================================

! RUN THROUGH THE DATA ITEMS
flelem = .false.
jstr = ifrstr
DO WHILE (jstr <= numstr)

! CHECK FOR ELEMENT NAME
  valids = chkstr(parstr(jstr),lenstr(jstr),ichars)
  IF(valids)THEN

!   ---------------------------------------------------------------------------

!   CAPITALISE
    lencap = lenstr(jstr)
    capstr(1:lencap) = allcap(parstr(jstr),lenstr(jstr))

!   CHECK FOR END
    IF((lencap == 3).AND.(capstr(1:lencap) == 'END'))THEN

!     END OF ELEMENT BLOCK
      IF(ibloc > 0)THEN
        ibloc = 0
      ELSE
        errstr = 'ELEMENT data: misplaced END'
        CALL erline(errstr,ilread,iefatl)
      ENDIF

    ELSE

!     PROCESS THE ELEMENT NAME
      IF((lencap == 1).OR.(lencap == 2))THEN

!       ELEMENT NAME IS VALID
        flelem = .true.

!       CHECK THE LIST OF REQUIRED ELEMENTS
        ifound = elmchk(capstr(1:2),lencap,ielem)
        IF(ifound > 0)THEN

!         ELEMENT IS ALREADY IN THE LIST
          jelem = ifound

        ELSE

!         ELEMENT IS NOT ALREADY IN THE LIST
          ielem = ielem + 1
          elmsym(ielem) = capstr(1:lencap)
          lenelm(ielem) = lencap
      
!         CHECK THE LIST OF STORED ELEMENTS
          ifound = elfind(capstr(1:2),lencap)
          IF(ifound > 0)THEN

!           ELEMENT APPEARS IN THE LIST Of STORED ELEMENTS
            elmmas(ielem) = elsmas(ifound)

          ELSE

!           NEW ELEMENT
            elmmas(ielem) = zero

          ENDIF
          jelem = ielem

        ENDIF
!       CHECK THE LIST OF REQUIRED ELEMENTS

!       CARRY THE LAST ELEMENT
        IF(jstr == numstr)THEN
          lcarry = lencap
          pcarry = capstr(1:lencap)
        ENDIF

      ELSE

        errstr = 'ELEMENT data: invalid element name:'
        CALL erline(errstr,ilread,iefatl)

      ENDIF

    ENDIF

!   ---------------------------------------------------------------------------

  ELSE

!   ---------------------------------------------------------------------------

!   CHECK FOR DELIMITER
    valids = chkstr(parstr(jstr),lenstr(jstr),ichdel)
    IF(valids)THEN

!     DELIMITER FOUND

!     CHECK FIRST ITEM
      IF(jstr == ifrstr)THEN

!       CHECK FOR CARRIED ELEMENT
        IF(lcarry > 0)THEN

          capstr = pcarry(1:lcarry)
          lencap = lcarry
          ifound = elmchk(capstr(1:2),lencap,ielem)
          IF(ifound > 0)THEN

            flelem = .true.
            jelem = ifound

          ELSE
      
            errstr = 'ELEMENT data: carried element not found:'
            CALL erline(errstr,ilread,iefatl)

          ENDIF

        ELSE

          errstr = 'ELEMENT data: invalid numeric data:'
          CALL erline(errstr,ilread,iefatl)

        ENDIF
                
      ENDIF
                
!     CHECK FOR PREVIOUS ELEMENT
      IF(flelem)THEN

!       CHECK FOR END OF LINE
        IF(jstr <= numstr-2)THEN

!         CHECK FOR NUMERIC DATA ITEM
          valids = chkstr(parstr(jstr+1),lenstr(jstr+1),ichrno)
          IF(valids)THEN

!           CHECK FOR CLOSING DELIMITER
            valids = chkstr(parstr(jstr+2),lenstr(jstr+2),ichdel)
            IF(valids)THEN

!             NUMERIC DATA ITEM IS VALID
              READ(parstr(jstr+1),*)elmmas(jelem)
              flelem = .false.
              jstr = jstr + 2

            ELSE

              errstr = 'ELEMENT data: invalid delimiter:'
              CALL erline(errstr,ilread,iefatl)

            ENDIF
!           CHECK FOR CLOSING DELIMITER

          ELSE

            errstr = 'ELEMENT data: invalid numeric data item:'
            CALL erline(errstr,ilread,iefatl)

          ENDIF
!         CHECK FOR NUMERIC DATA ITEM

        ELSE

!         DELIMITER NOT FOUND
          errstr = 'ELEMENT data: invalid numeric data item:'
          CALL erline(errstr,ilread,iefatl)

        ENDIF
!       CHECK FOR END OF LINE

      ELSE
        
        errstr = 'ELEMENT data: misplaced numeric data:'
        CALL erline(errstr,ilread,iefatl)

      ENDIF
!     CHECK FOR PREVIOUS ELEMENT

    ELSE
        
      errstr = 'ELEMENT data: invalid string:'
      CALL erline(errstr,ilread,iefatl)

    ENDIF
!   CHECK FOR DELIMITER

!   ---------------------------------------------------------------------------

  ENDIF
! CHECK FOR ELEMENT NAME
  
! INCREMENT STRING COUNTER
  jstr = jstr + 1

END DO
! RUN THROUGH THE DATA ITEMS

! =============================================================================

RETURN


END SUBROUTINE ppelin
