SUBROUTINE mchire(mcode,mextra)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCHIRE
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-JUN-2008:  CREATED
! 15-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 26-JUL-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! INCREASES A MORTON CODE'S LEVEL BY ONE
! ADDS IN AN EXTRA OCTAL CODE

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
INTEGER, INTENT(IN)                 :: mextra


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mlev64
INTEGER :: mlevel,mobits,jcbits


! BEGIN
! =====

! =============================================================================

! EXTRACT LEVEL FROM MORTON CODE
! ------------------------------
mlev64 = 0
CALL MVBITS(mcode,mlvblo,mlvbts,mlev64,1)
mobits = INT(mlev64,int32)
mlevel = IBITS(mobits,1,1)*16
mlevel = mlevel + IBITS(mobits,2,1)*8
mlevel = mlevel + IBITS(mobits,3,1)*4
mlevel = mlevel + IBITS(mobits,4,1)*2
mlevel = mlevel + IBITS(mobits,5,1)

! -----------------------------------------------------------------------------

! ADD THE NEW OCTANT TO THE MORTON CODE
! -------------------------------------
jcbits = 1 + mlevel*3
CALL MVBITS(mocstr(mextra),1,3,mcode,jcbits)

! -----------------------------------------------------------------------------

! ADD ONE TO LEVEL
! ----------------
mlevel = mlevel + 1

! -----------------------------------------------------------------------------

! SET THE NEW LEVEL IN THE MORTON CODE
! ------------------------------------
CALL MVBITS(mlvstr(mlevel),1,mlvbts,mcode,mlvblo)

! =============================================================================


RETURN
END SUBROUTINE mchire
