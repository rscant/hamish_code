SUBROUTINE mccoml(mcode1,mcode2,nlevel,nvalue)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCCOML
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
! COMPARES TWO MORTON CODES TO THE SPECIFIED LEVEL

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN) :: mcode1,mcode2
INTEGER, INTENT(IN)             :: nlevel
INTEGER, INTENT(OUT)            :: nvalue


! LOCAL DATA
! ==========
INTEGER :: mlocl1(mcocts),mlocl2(mcocts)
INTEGER(KIND=int64) :: moct64
INTEGER :: mlevel,mobits,mobint
INTEGER :: jcbits,jcocts


! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------
nvalue = 0
mlevel = nlevel

! -----------------------------------------------------------------------------

! CONVERT MORTON CODES TO OCTAL STRINGS
! -------------------------------------
! UP TO SPECIFIED LEVEL ONLY
jcbits = 1
DO jcocts = 1, mlevel
  moct64 = 0
  CALL MVBITS(mcode1,jcbits,3,moct64,1)
  mobits = INT(moct64,int32)
  mobint = IBITS(mobits,1,1)*4
  mobint = mobint + IBITS(mobits,2,1)*2
  mobint = mobint + IBITS(mobits,3,1)
  mlocl1(jcocts) = mobint
  CALL MVBITS(mcode2,jcbits,3,moct64,1)
  mobits = INT(moct64,int32)
  mobint = IBITS(mobits,1,1)*4
  mobint = mobint + IBITS(mobits,2,1)*2
  mobint = mobint + IBITS(mobits,3,1)
  mlocl2(jcocts) = mobint
  jcbits = jcbits + 3
END DO

! -----------------------------------------------------------------------------

! COMPARE THE OCTAL STRINGS
! -------------------------
jcocts = 1
DO WHILE (mlocl1(jcocts) == mlocl2(jcocts))

  IF(jcocts == mlevel)EXIT
  jcocts = jcocts + 1

END DO
IF(mlocl1(jcocts) > mlocl2(jcocts))nvalue = 1
IF(mlocl1(jcocts) < mlocl2(jcocts))nvalue = -1

! =============================================================================


RETURN
END SUBROUTINE mccoml
