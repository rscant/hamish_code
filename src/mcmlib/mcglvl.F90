SUBROUTINE mcglvl(mcode,nlevel)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCGLVL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-JUN-2008:  CREATED
! 12-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 24-JUL-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! EXTRACTS THE LEVEL CODE FROM AN ENCODED INTEGER ARRAY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN) :: mcode
INTEGER, INTENT(OUT)            :: nlevel


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mlev64
INTEGER :: mlevel,mobits


! BEGIN
! =====

! =============================================================================

! EXTRACT LEVEL CODE FROM BIT STRING
! ----------------------------------
mlev64 = 0
CALL MVBITS(mcode,mlvblo,mlvbts,mlev64,1)
mobits = INT(mlev64,int32)
mlevel = IBITS(mobits,1,1)*16
mlevel = mlevel + IBITS(mobits,2,1)*8
mlevel = mlevel + IBITS(mobits,3,1)*4
mlevel = mlevel + IBITS(mobits,4,1)*2
mlevel = mlevel + IBITS(mobits,5,1)

nlevel = mlevel

! =============================================================================


RETURN
END SUBROUTINE mcglvl
