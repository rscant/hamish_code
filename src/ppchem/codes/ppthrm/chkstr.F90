FUNCTION chkstr(string,lenstr,icheck)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! CHKSTR
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 21-SEP-2002:  CREATED

! DESCRIPTION
! -----------
! CHECKS FORMAT OF CHARACTER STRING IN PPTHRM

! *****************************************************************************


! PARAMETERS
! ==========

CHARACTER (LEN=50), INTENT(IN)           :: string
INTEGER, INTENT(IN)                      :: lenstr
INTEGER, INTENT(IN)                      :: icheck

INTEGER, PARAMETER :: ichnul=0
INTEGER, PARAMETER :: ichars=1
INTEGER, PARAMETER :: ichend=2
INTEGER, PARAMETER :: ichint=3
INTEGER, PARAMETER :: ichsnt=4
INTEGER, PARAMETER :: ichrno=5
INTEGER, PARAMETER :: ichfno=6


! FUNCTION
! ========
LOGICAL :: chkstr


! ARGUMENTS
! =========




! LOCAL DATA
! ==========
INTEGER :: istr
LOGICAL :: flgstr


! BEGIN
! =====
chkstr = .false.

! NULL CASE
IF(icheck == ichnul)THEN
  chkstr = .true.
END IF

! CHECK STRING IS STRICTLY A CHARACTER STRING
IF(icheck == ichars)THEN
  istr = 0
  1000    CONTINUE
  istr = istr + 1
  flgstr = ((string(istr:istr) >= 'A').AND.(string(istr:istr) <= 'Z'))
  flgstr = flgstr  &
      .OR.((string(istr:istr) >= 'a').AND.(string(istr:istr) <= 'z'))
  flgstr = flgstr  &
      .OR.((string(istr:istr) >= '0').AND.(string(istr:istr) <= '9'))
  IF(flgstr)THEN
    IF(istr < lenstr)THEN
      GO TO 1000
    ELSE
      chkstr = .true.
    END IF
  END IF
! END OF LOOP 1000
END IF

! CHECK FOR END
IF(icheck == ichend)THEN
  IF((string(1:lenstr) == 'END') .OR.(string(1:lenstr) == 'end')  &
      .OR.(string(1:lenstr) == 'End'))chkstr = .true.
END IF

! CHECK STRING REPRESENTS AN UNSIGNED INTEGER
IF(icheck == ichint)THEN
  istr = 0
  3000    CONTINUE
  istr = istr + 1
  flgstr = ((string(istr:istr) >= '0').AND.(string(istr:istr) <= '9'))
  IF(flgstr)THEN
    IF(istr < lenstr)THEN
      GO TO 3000
    ELSE
      chkstr = .true.
    END IF
  END IF
! END OF LOOP 3000
END IF

! CHECK STRING REPRESENTS A SIGNED INTEGER
IF(icheck == ichsnt)THEN
  istr = 0
  4000    CONTINUE
  istr = istr + 1
  flgstr = ((string(istr:istr) >= '0').AND.(string(istr:istr) <= '9'))
  IF(istr == 1)flgstr = flgstr.OR.(string(istr:istr) == '-')
  IF(flgstr)THEN
    IF(istr < lenstr)THEN
      GO TO 4000
    ELSE
      chkstr = .true.
    END IF
  END IF
! END OF LOOP 4000
END IF

! CHECK STRING COULD REPRESENT A REAL NUMBER
! IN F,D OR E FORMAT REPRESENT A REAL NUMBER
IF(icheck == ichrno)THEN
  istr = 0
  5000    CONTINUE
  istr = istr + 1
  flgstr = ((string(istr:istr) >= '0').AND.(string(istr:istr) <= '9'))
  flgstr = flgstr.OR.(string(istr:istr) == '-')
  flgstr = flgstr.OR.(string(istr:istr) == '+')
  flgstr = flgstr.OR.(string(istr:istr) == '.')
  flgstr = flgstr.OR.(string(istr:istr) == 'D')
  flgstr = flgstr.OR.(string(istr:istr) == 'E')
  IF(flgstr)THEN
    IF(istr < lenstr)THEN
      GO TO 5000
    ELSE
      chkstr = .true.
    END IF
  END IF
! END OF LOOP 5000
END IF

! CHECK STRING COULD REPRESENT A REAL NUMBER
! IN F FORMAT ONLYLD REPRESENT A REAL NUMBER
IF(icheck == ichfno)THEN
  istr = 0
  6000    CONTINUE
  istr = istr + 1
  flgstr = ((string(istr:istr) >= '0').AND.(string(istr:istr) <= '9'))
  flgstr = flgstr.OR.(string(istr:istr) == '-')
  flgstr = flgstr.OR.(string(istr:istr) == '+')
  flgstr = flgstr.OR.(string(istr:istr) == '.')
  IF(flgstr)THEN
    IF(istr < lenstr)THEN
      GO TO 6000
    ELSE
      chkstr = .true.
    END IF
  END IF
! END OF LOOP 6000
END IF


RETURN
END FUNCTION chkstr
