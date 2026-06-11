SUBROUTINE mcci2o(mcode,mlocl)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCCI2O
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-JUN-2008:  CREATED
! 08-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 25-JUL-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! CONVERTS AN ENCODED INTEGER ARRAY TO AN OCTAL STRING
! NOTE: LEVEL CODE IS NOT CONVERTED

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
INTEGER, INTENT(IN OUT)             :: mlocl(mcocts)


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mlev64,moct64
INTEGER :: mlevel,mobits,mobint
INTEGER :: jcbits,jcocts


! BEGIN
! =====

! =============================================================================

! EXTRACT LEVEL CODE BIT STRING
! -----------------------------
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
! UP TO REQUIRED LEVEL ONLY
mlocl = 0
jcbits = 1
moct64 = 0
DO jcocts = 1, mlevel
  CALL MVBITS(mcode,jcbits,3,moct64,1)
  mobits = INT(moct64,int32)
  mobint = IBITS(mobits,1,1)*4
  mobint = mobint + IBITS(mobits,2,1)*2
  mobint = mobint + IBITS(mobits,3,1)
  mlocl(jcocts) = mobint
  jcbits = jcbits + 3
END DO

! =============================================================================


RETURN
END SUBROUTINE mcci2o
