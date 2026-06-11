SUBROUTINE mcscpy(nmcode,nmsize,icode1,icode2)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCSCPY
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-JUN-2008:  CREATED
! 16-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 26-JUL-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! COPIES A MORTON CODE IN THE MAIN ARRAY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN OUT) :: nmcode(nmsize)
INTEGER, INTENT(IN)                 :: nmsize
INTEGER, INTENT(IN)                 :: icode1
INTEGER, INTENT(IN)                 :: icode2


! BEGIN
! =====

! =============================================================================

! STORE
! -----
nmcode(icode2) = nmcode(icode1)

! =============================================================================


RETURN
END SUBROUTINE mcscpy
