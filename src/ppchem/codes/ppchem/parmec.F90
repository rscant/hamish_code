SUBROUTINE parmec(aline,nparse,numstr,lenstr,parstr,istr,istotl)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PARMEC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 21-SEP-2002:  CREATED

! DESCRIPTION
! -----------
! PARSES A LINE OF DATA IN THE REACTION MECHANISM FOR PPCHEM

! *****************************************************************************


! PARAMETERS
! ==========
INTEGER, PARAMETER :: iefatl=5
CHARACTER (LEN=50), PARAMETER ::  &
  blanks='                                                  '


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
INTEGER                                  :: iparse,ilen
CHARACTER (LEN=50)                       :: errstr
CHARACTER (LEN=1)                        :: parchr
LOGICAL                                  :: onword,onsign


! BEGIN
! =====

! CLEAR ALL STRINGS
DO istr = 1,numstr
  parstr(istr) = blanks
END DO

onword = .false.
onsign = .false.
iparse = 1
istotl = 0
istr = 0
ilen = 0
1000  CONTINUE

! PICK THE NEXT CHARACTER
parchr = aline(iparse:iparse)

IF(onsign)THEN
  IF(parchr == '>')THEN
    istr = istr + 1
    ilen = 2
    parstr(istr) = blanks
    parstr(istr)(1:2) = '=>'
    lenstr(istr) = ilen
    onsign = .false.
  ELSE IF(parchr == '=')THEN
    istr = istr + 1
    ilen = 2
    parstr(istr) = blanks
    parstr(istr)(1:2) = '=='
    lenstr(istr) = ilen
    parchr = '>'
    onsign = .false.
  ELSE
    errstr = 'malformed sign in mechanism list'
    CALL erhand(errstr,iefatl)
  END IF
END IF

IF(onword)THEN

! CURRENTLY BUILDING A STRING
  IF(parchr == ' ')THEN

!   STRING IS FINISHED
    onword = .false.
    lenstr(istr) = ilen
    istotl = istotl + lenstr(istr)

  ELSE IF(parchr == '+')THEN

!   CHECK CONTEXT
    IF((parstr(istr)(ilen:ilen) == 'D')  &
          .OR.(parstr(istr)(ilen:ilen) == 'E'))THEN

!     RATE DATA FORMAT - STRING IS NOT FINISHED
      ilen = ilen + 1
      parstr(istr)(ilen:ilen) = parchr

    ELSE

!     STRING IS FINISHED
      onword = .false.
      lenstr(istr) = ilen
      istotl = istotl + lenstr(istr)

    END IF

  ELSE IF(parchr == '=')THEN

!   STRING IS FINISHED, BEGUN ARROW
    onword = .false.
    onsign = .true.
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

  ELSE IF(parchr == '+')THEN

!   STRIP THE PLUS SIGN
    CONTINUE

  ELSE IF(parchr == '=')THEN

!   BEGUN ARROW
    onsign = .true.

  ELSE IF(parchr == '>')THEN

!   STRIP THE ARROWHEAD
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
!   END OF LINE
  CONTINUE
END IF

! END OF LOOP 1000


RETURN
END SUBROUTINE parmec
