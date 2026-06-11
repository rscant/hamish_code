SUBROUTINE erhand(errstr,ierr)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! ERHAND
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 21-SEP-2002:  CREATED
! 30-SEP-2024:  UPDATED FOR PPCHKN

! DESCRIPTION
! -----------
! HANDLES ERRORS IN PPCHKN

! *****************************************************************************


! PARAMETER
! =========
INTEGER, PARAMETER :: ncherr=6


! ARGUMENTS
! =========
CHARACTER (LEN=50), INTENT(IN)           :: errstr
INTEGER, INTENT(IN)                      :: ierr


! BEGIN
! =====
IF(ierr == 0)THEN
  CONTINUE
ELSE IF(ierr == 1)THEN
  WRITE(ncherr,9100)errstr
  WRITE(ncherr,*)
ELSE IF(ierr == 2)THEN
  WRITE(ncherr,9200)errstr
  WRITE(ncherr,*)
ELSE IF(ierr == 3)THEN
  WRITE(ncherr,9300)errstr
  WRITE(ncherr,*)
ELSE IF(ierr == 4)THEN
  WRITE(ncherr,9400)errstr
  WRITE(ncherr,*)'- stopping PPCHKN...'
  WRITE(ncherr,*)
  STOP
ELSE IF(ierr == 5)THEN
  WRITE(ncherr,9500)errstr
  WRITE(ncherr,*)'- exiting from PPCHKN'
  WRITE(ncherr,*)
  STOP
END IF


RETURN

9100  FORMAT('Information: ',a50)
9200  FORMAT('Warning: ',a50)
9300  FORMAT('Error: ',a50)
9400  FORMAT('Serious error: ',a50)
9500  FORMAT('Fatal error: ',a50)

END SUBROUTINE erhand
