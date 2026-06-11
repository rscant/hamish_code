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
! 21-SEP-2012:  CREATED
! 30-SEP-2024:  RSC MODIFIED FOR PPDUCK

! DESCRIPTION
! -----------
! HANDLES ERRORS IN PPDUCK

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
  WRITE(ncherr,*)'- stopping PPDUCK...'
  WRITE(ncherr,*)
  STOP
ELSE IF(ierr == 5)THEN
  WRITE(ncherr,9500)errstr
  WRITE(ncherr,*)'- exiting from PPDUCK'
  WRITE(ncherr,*)
  STOP
END IF


RETURN

9100  FORMAT('Information: ',A50)
9200  FORMAT('Warning: ',A50)
9300  FORMAT('Error: ',A50)
9400  FORMAT('Serious error: ',A50)
9500  FORMAT('Fatal error: ',A50)

END SUBROUTINE erhand
