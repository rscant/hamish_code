SUBROUTINE parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PARSER
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 18-SEP-2002:  CREATED

! DESCRIPTION
! -----------
! PARSES A LINE OF DATA FOR PPTHRM

! *****************************************************************************


! PARAMETERS
! ==========
CHARACTER (LEN=50), PARAMETER ::  &
  blanks = '                                                  '


! ARGUMENTS
! =========
CHARACTER (LEN=80), INTENT(IN)           :: aline
INTEGER, INTENT(IN)                      :: nparse
INTEGER, INTENT(IN)                      :: numstr
INTEGER, INTENT(OUT)                     :: lenstr(numstr)
CHARACTER (LEN=50), INTENT(OUT)          :: parstr(numstr)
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
1000  CONTINUE

! PICK THE NEXT CHARACTER
parchr = aline(iparse:iparse)

IF(onword)THEN

! CURRENTLY BUILDING A STRING
  IF(parchr == ' ')THEN

!   STRING IS FINISHED
    onword = .false.
    lenstr(istr) = ilen
    istotl = istotl + lenstr(istr)

  ELSE

!   STRING IS NOT FINISHED
    ilen = ilen + 1
    parstr(istr)(ilen:ilen) = parchr

  END IF

ELSE

! NOT CURRENTLY BUILDING A STRING
  IF(parchr == ' ')THEN

!   STRIP THE BLANK
    CONTINUE

  ELSE

!   BEGIN A NEW STRING
    onword = .true.
    istr = istr + 1
    ilen = 1
    parstr(istr) = blanks
    parstr(istr)(1:1) = parchr

  END IF

END IF

! PREPARE FOR NEXT CHARACTER
iparse = iparse + 1
IF(iparse <= nparse)THEN
  GO TO 1000
ELSE
! END OF LINE - DROP THROUGH
  CONTINUE
END IF

! END OF LOOP 1000


RETURN
END SUBROUTINE parser
