SUBROUTINE erinit

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! ERINIT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-MAY-2009:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! INITIALISES THE ERROR HANDLER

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

! INITIALISE ERROR COUNTERS
jminor = 0
jwarnn = 0
jsever = 0

! =============================================================================


RETURN
END SUBROUTINE erinit
