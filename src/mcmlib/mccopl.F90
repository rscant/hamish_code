SUBROUTINE mccopl(mcode1,mcode2,nlevel)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCCOPL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-JUN-2008:  CREATED
! 15-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 25-JUL-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! COPIES A MORTON CODE TO THE SPECIFIED LEVEL

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN)  :: mcode1
INTEGER(KIND=int64), INTENT(OUT) :: mcode2
INTEGER, INTENT(IN)              :: nlevel


! LOCAL DATA
! ==========
INTEGER :: mlevel,jcbits


! BEGIN
! =====

! =============================================================================

! TRANSFER BIT STRING FROM FIRST TO SECOND M-CODE
! -----------------------------------------------
mlevel = nlevel
mcode2 = 0
jcbits = mlevel*3
CALL MVBITS(mcode1,1,jcbits,mcode2,1)

! -----------------------------------------------------------------------------

! SET THE LEVEL CODE
! ------------------
CALL MVBITS(mlvstr(mlevel),1,mlvbts,mcode2,mlvblo)

! =============================================================================


RETURN
END SUBROUTINE mccopl
