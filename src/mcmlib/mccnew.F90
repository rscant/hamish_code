SUBROUTINE mccnew(mcode)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCCNEW
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-JUL-2008:  CREATED
! 08-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 25-JUL-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! CREATES A NEW (NULL) MORTON CODE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! ARGUMENT
! ========
INTEGER(KIND=int64), INTENT(IN OUT) :: mcode


! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------
mcode = 0

! =============================================================================


RETURN
END SUBROUTINE mccnew
