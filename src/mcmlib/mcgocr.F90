SUBROUTINE mcgocr(mcode,moctnt)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCGOCR
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 05-SEP-2008:  CREATED
! 15-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 26-JUL-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! GETS THE OCTANT FROM A MORTON CODE AT ITS OWN MAX LEVEL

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
INTEGER, INTENT(IN OUT)         :: moctnt


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mlev64
INTEGER :: mobits,mobint
INTEGER :: mlevel
INTEGER :: jcbits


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

! =============================================================================

! CONVERT MORTON CODE TO OCTAL STRING
! -----------------------------------
! AT THE REQUIRED LEVEL ONLY
jcbits = 1 + (mlevel-1)*3
CALL MVBITS(mcode,jcbits,3,mlev64,1)
mobits = INT(mlev64,int32)
mobint = IBITS(mobits,1,1)*4
mobint = mobint + IBITS(mobits,2,1)*2
mobint = mobint + IBITS(mobits,3,1)

! =============================================================================

! EXTRACT OCTANT
! --------------
moctnt = mobint

! =============================================================================


RETURN
END SUBROUTINE mcgocr
