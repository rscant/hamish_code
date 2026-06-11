SUBROUTINE erline(errstr,iline,ierr)

! *****************************************************************************

! ERLINE
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-OCT-2024:  CREATED

! DESCRIPTION
! -----------
! HANDLES ERRORS IN PPDUCK
! WITH INPUT LINE NUMBER

! *****************************************************************************


! PARAMETER
! =========
INTEGER, PARAMETER :: ncherr=6


! ARGUMENTS
! =========
CHARACTER (LEN=*), INTENT(IN) :: errstr
INTEGER, INTENT(IN)           :: iline
INTEGER, INTENT(IN)           :: ierr


! BEGIN
! =====
IF(ierr == 0)THEN
  CONTINUE
ELSE IF(ierr == 1)THEN
  WRITE(ncherr,9100)iline,errstr
  WRITE(ncherr,*)
ELSE IF(ierr == 2)THEN
  WRITE(ncherr,9200)iline,errstr
  WRITE(ncherr,*)
ELSE IF(ierr == 3)THEN
  WRITE(ncherr,9300)iline,errstr
  WRITE(ncherr,*)
ELSE IF(ierr == 4)THEN
  WRITE(ncherr,9400)iline,errstr
  WRITE(ncherr,*)'- stopping PPDUCK...'
  WRITE(ncherr,*)
  STOP
ELSE IF(ierr == 5)THEN
  WRITE(ncherr,9500)iline,errstr
  WRITE(ncherr,*)'- exiting from PPDUCK'
  WRITE(ncherr,*)
  STOP
END IF


RETURN

9100  FORMAT('Information: input line',I5,': ',A50)
9200  FORMAT('Warning: input line',I5,': ',A50)
9300  FORMAT('Error: input line',I5,': ',A50)
9400  FORMAT('Serious error: input line',I5,': ',A50)
9500  FORMAT('Fatal error: input line',I5,': ',A50)

END SUBROUTINE erline
