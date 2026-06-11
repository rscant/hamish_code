SUBROUTINE mcmtrv(mcodes,ncsize,nmcode,nmsize,icode1,icode2)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCMTRV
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
! RETRIEVES MULTIPLE MORTON CODES FROM THE MAIN ARRAY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN OUT) :: mcodes(ncsize)
INTEGER, INTENT(IN)                 :: ncsize
INTEGER(KIND=int64), INTENT(IN)     :: nmcode(nmsize)
INTEGER, INTENT(IN)                 :: nmsize
INTEGER, INTENT(IN)                 :: icode1
INTEGER, INTENT(IN)                 :: icode2


! LOCAL DATA
! ==========
INTEGER :: jcodes


! BEGIN
! =====

! =============================================================================

! RETRIEVE
! --------
jcodes = icode2 - icode1 + 1
mcodes(1:jcodes) = nmcode(icode1:icode2)

! =============================================================================


RETURN
END SUBROUTINE mcmtrv
