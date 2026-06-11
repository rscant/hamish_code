SUBROUTINE parelm(aline,nparse,nstrmx,lenstr,parstr,istr,istotl)

! *****************************************************************************

! PARELM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! PARSES A LINE OF DATA FOR PPCHKN
! ELEMENT DATA

! *****************************************************************************


! PARAMETERS
! ==========
CHARACTER (LEN=50), PARAMETER ::  &
  blanks='                                                  '


! ARGUMENTS
! =========
CHARACTER (LEN=80), INTENT(IN)           :: aline
INTEGER, INTENT(IN)                      :: nparse
INTEGER, INTENT(IN)                      :: nstrmx
INTEGER, INTENT(OUT)                     :: lenstr(nstrmx)
CHARACTER (LEN=50), INTENT(OUT)          :: parstr(nstrmx)
INTEGER, INTENT(OUT)                     :: istr
INTEGER, INTENT(OUT)                     :: istotl


! LOCAL DATA
! ==========
INTEGER :: iparse,ilen
CHARACTER (LEN=1) :: parchr
LOGICAL :: onword


! BEGIN
! =====

! INITIALISE PARSER
onword = .false.
iparse = 1
istotl = 0
istr = 0
ilen = 0
DO iparse =1, nparse

! PICK THE NEXT CHARACTER
  parchr = aline(iparse:iparse)

  IF(onword)THEN

!   CURRENTLY BUILDING A STRING
    IF(parchr <= ' ')THEN

!     STRING IS FINISHED
      onword = .false.
      lenstr(istr) = ilen
      istotl = istotl + lenstr(istr)

    ELSE IF(parchr == '/')THEN

!     DELIMITER: STRING IS FINISHED
      onword = .false.
      lenstr(istr) = ilen
      istotl = istotl + lenstr(istr)

!     CAPTURE THE DELIMITER
      istr = istr + 1
      parstr(istr) = blanks
      parstr(istr)(1:1) = parchr
      lenstr(istr) = 1
      istotl = istotl + lenstr(istr)

    ELSE IF(iparse == nparse)THEN

!     END OF LINE: STRING IS FINISHED
      onword = .false.
      ilen = ilen + 1
      parstr(istr)(ilen:ilen) = parchr
      lenstr(istr) = ilen
      istotl = istotl + lenstr(istr)

    ELSE

!     STRING IS NOT FINISHED
      ilen = ilen + 1
      parstr(istr)(ilen:ilen) = parchr

    END IF

  ELSE

!   NOT CURRENTLY BUILDING A STRING
!   NOTE THAT BLANKS ARE STRIPPED AUTOMATICALLY
    IF(parchr > ' ')THEN

!     BEGIN A NEW STRING
      onword = .true.
      istr = istr + 1
      ilen = 1
      parstr(istr) = blanks
      parstr(istr)(1:1) = parchr
      lenstr(istr) = 1

!     CHECK FOR DELIMITER
      IF(parchr == '/')THEN
        istr = istr + 1
        ilen = 0
        parstr(istr) = blanks
      END IF

    END IF

  END IF

! END OF LINE


END DO


RETURN
END SUBROUTINE parelm
