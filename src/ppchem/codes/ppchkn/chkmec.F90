FUNCTION chkstr(string,lenstr,icheck)

! *****************************************************************************

! CHKSTR
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! CHECKS FORMAT OF CHARACTER STRING IN PPCHKN

! *****************************************************************************


! PARAMETERS
! ==========
INTEGER, PARAMETER :: ichnul=0
INTEGER, PARAMETER :: ichacs=1
INTEGER, PARAMETER :: ichars=2
INTEGER, PARAMETER :: ichard=3
INTEGER, PARAMETER :: ichint=4
INTEGER, PARAMETER :: ichsnt=5
INTEGER, PARAMETER :: ichrno=6
INTEGER, PARAMETER :: ichfno=7
INTEGER, PARAMETER :: ichdel=8


! FUNCTION
! ========
LOGICAL :: chkstr


! ARGUMENTS
! =========
CHARACTER (LEN=50), INTENT(IN)           :: string
INTEGER, INTENT(IN)                      :: lenstr
INTEGER, INTENT(IN)                      :: icheck


! LOCAL DATA
! ==========
INTEGER :: istr
LOGICAL :: flgstr


! BEGIN
! =====
flgstr = .false.
chkstr = .false.

! NULL CASE
IF(icheck == ichnul)THEN
  chkstr = .true.
END IF

! CHECK STRING IS AN ALPHANUMERIC CHARACTER STRING
IF(icheck == ichacs)THEN
  istr = 0
  DO WHILE (istr < lenstr)
    istr = istr + 1
    flgstr = ((string(istr:istr) >= 'A').AND.(string(istr:istr) <= 'Z'))
    flgstr = flgstr  &
         .OR.((string(istr:istr) >= 'a').AND.(string(istr:istr) <= 'z'))
    flgstr = flgstr  &
         .OR.((string(istr:istr) >= '0').AND.(string(istr:istr) <= '9'))
    IF(.not.flgstr)EXIT
  END DO
  chkstr = flgstr
END IF

! CHECK STRING IS STRICTLY A CHARACTER STRING
IF(icheck == ichars)THEN
  istr = 0
  DO WHILE (istr < lenstr)
    istr = istr + 1
    flgstr = ((string(istr:istr) >= 'A').AND.(string(istr:istr) <= 'Z'))
    flgstr = flgstr  &
         .OR.((string(istr:istr) >= 'a').AND.(string(istr:istr) <= 'z'))
    IF(.NOT.flgstr)EXIT
  END DO
  chkstr = flgstr
END IF

! CHECK STRING IS STRICTLY A CHARACTER STRING
IF(icheck == ichard)THEN
  istr = 0
  DO WHILE (istr < lenstr)
    istr = istr + 1
    flgstr = ((string(istr:istr) >= 'A').AND.(string(istr:istr) <= 'Z'))
    flgstr = flgstr  &
         .OR.((string(istr:istr) >= 'a').AND.(string(istr:istr) <= 'z'))
    flgstr = flgstr  &
         .OR.(string(istr:istr) == '/')
    IF(.NOT.flgstr)EXIT
  END DO
  chkstr = flgstr
END IF

!! CHECK FOR END
!IF(icheck == ichend)THEN
!  IF((string(1:lenstr) == 'END') .OR.(string(1:lenstr) == 'end')  &
!      .OR.(string(1:lenstr) == 'End'))chkstr = .true.
!END IF

! CHECK STRING REPRESENTS AN UNSIGNED INTEGER
IF(icheck == ichint)THEN
  istr = 0
  DO WHILE (istr < lenstr)
    istr = istr + 1
    flgstr = ((string(istr:istr) >= '0').AND.(string(istr:istr) <= '9'))
    IF(.NOT.flgstr)EXIT
  END DO
  chkstr = flgstr
END IF

! CHECK STRING REPRESENTS A SIGNED INTEGER
IF(icheck == ichsnt)THEN
  istr = 0
  DO WHILE (istr < lenstr)
    istr = istr + 1
    flgstr = ((string(istr:istr) >= '0').AND.(string(istr:istr) <= '9'))
    IF(istr == 1)flgstr = flgstr.OR.(string(istr:istr) == '-')
    IF(.NOT.flgstr)EXIT
  END DO
  chkstr = flgstr
END IF

! CHECK STRING COULD REPRESENT A REAL NUMBER
! IN F,D OR E FORMAT
IF(icheck == ichrno)THEN
  istr = 0
  DO WHILE (istr < lenstr)
    istr = istr + 1
    flgstr = ((string(istr:istr) >= '0').AND.(string(istr:istr) <= '9'))
    flgstr = flgstr.OR.(string(istr:istr) == '-')
    flgstr = flgstr.OR.(string(istr:istr) == '+')
    flgstr = flgstr.OR.(string(istr:istr) == '.')
    flgstr = flgstr.OR.(string(istr:istr) == 'D')
    flgstr = flgstr.OR.(string(istr:istr) == 'E')
    IF(.NOT.flgstr)EXIT
  END DO
  chkstr = flgstr
END IF

! CHECK STRING COULD REPRESENT A REAL NUMBER
! IN F FORMAT ONLY
IF(icheck == ichfno)THEN
  istr = 0
  DO WHILE (istr < lenstr)
    istr = istr + 1
    flgstr = ((string(istr:istr) >= '0').AND.(string(istr:istr) <= '9'))
    flgstr = flgstr.OR.(string(istr:istr) == '-')
    flgstr = flgstr.OR.(string(istr:istr) == '+')
    flgstr = flgstr.OR.(string(istr:istr) == '.')
    IF(.NOT.flgstr)EXIT
  END DO
  chkstr = flgstr
END IF

! CHECK STRING COULD REPRESENT A DELIMITER
IF(icheck == ichdel)THEN
  SELECT CASE (lenstr)
    CASE(1)
      flgstr = (string(1:1) == '=')
      flgstr = flgstr.OR.(string(1:1) == '+')
      flgstr = flgstr.OR.(string(1:1) == '/')
      chkstr = flgstr
    CASE(2)
      flgstr = (string(1:1) == '=')
      flgstr = flgstr.AND.(string(2:2) == '>')
      chkstr = flgstr
    CASE(3)
      flgstr = (string(1:1) == '<')
      flgstr = flgstr.AND.(string(2:2) == '=')
      flgstr = flgstr.AND.(string(3:3) == '>')
      chkstr = flgstr
    CASE DEFAULT
      chkstr = .false.
  END SELECT
END IF


RETURN
END FUNCTION chkstr
