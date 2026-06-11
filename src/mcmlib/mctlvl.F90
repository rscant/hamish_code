SUBROUTINE mctlvl(mcode,nlevel)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCTLVL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 12-AUG-2010:  CREATED
! 16-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 26-JUL-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! TRUNCATES A MORTON CODE TO THE SPECIFIED LEVEL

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
INTEGER(KIND=int64) :: mcloc
INTEGER :: mlevel,jcbits


! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------
mlevel = nlevel
jcbits = mlevel*3
mcloc = 0

! -----------------------------------------------------------------------------

! SAVE THE MORTON CODE UP TO REQUIRED LEVEL ONLY
CALL MVBITS(mcode,1,jcbits,mcloc,1)

! -----------------------------------------------------------------------------

! RECONSTRUCT THE MORTON CODE
! ---------------------------
mcode = 0
CALL MVBITS(mcloc,1,jcbits,mcode,1)

! -----------------------------------------------------------------------------

! SET THE NEW LEVEL CODE
! ----------------------
CALL MVBITS(mlvstr(mlevel),1,mlvbts,mcode,mlvblo)

! =============================================================================


RETURN
END SUBROUTINE mctlvl
