SUBROUTINE finish

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! FINISH
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 09-MAR-2003:  CREATED
! 22-AUG-2024:  RSC UPDATE FIND EOF

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! TERMINATES THE PROGRAM

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! BEGIN
! =====

! =============================================================================

! FINAL REPORT
! ------------
IF(iproc == 0)THEN

  OPEN(UNIT=ncrept,FILE=fnrept,STATUS='OLD',FORM='FORMATTED')

! FIND EOF
  DO
    READ(ncrept,'(A)',END=1000)
  END DO
  1000 BACKSPACE(ncrept)
  WRITE(ncrept,*)
  WRITE(ncrept,*)'Hamish: normal termination of program'
  WRITE(ncrept,*)'-------------------------------------'
  CLOSE(ncrept)

END IF

! =============================================================================

! TERMINATE PARALLEL MESSAGE PASSING
CALL p_stop

! =============================================================================

RETURN
END SUBROUTINE finish
