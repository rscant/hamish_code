SUBROUTINE mcplvl(mcode,nlevel)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCPLVL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-JUN-2008:  CREATED
! 11-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 25-JUL-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! CHANGES THE ENCODED LEVEL OF AN ENCODED INTEGER ARRAY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN OUT) :: mcode
INTEGER, INTENT(IN)                 :: nlevel


! LOCAL DATA
! ==========
INTEGER :: mlevel


! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------
mlevel = nlevel

! -----------------------------------------------------------------------------

! SET THE NEW LEVEL CODE
! ----------------------
CALL MVBITS(mlvstr(mlevel),1,mlvbts,mcode,mlvblo)

! =============================================================================


RETURN
END SUBROUTINE mcplvl
