SUBROUTINE mccxyz(mcode,nlevel,mx,my,mz)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCCXYZ
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-JUN-2008:  CREATED
! 05-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 25-JUL-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! EXTRACTS XYZ COORDINATES FROM A MORTON CODE AT THE SPECIFIED LEVEL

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
INTEGER, INTENT(IN)             :: nlevel
INTEGER, INTENT(OUT)            :: mx
INTEGER, INTENT(OUT)            :: my
INTEGER, INTENT(OUT)            :: mz


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: moct64
INTEGER :: mlevel,mobits,mobint
INTEGER :: jcbits,jcocts,jpower


! BEGIN
! =====

! =============================================================================

! EXTRACT XYZ INTEGERS FROM BIT STRING
! ------------------------------------
mlevel = nlevel
mx = 0
my = 0
mz = 0
jcbits = 1 + (mlevel-1)*3
jpower = 0
moct64 = 0
DO jcocts = mlevel, 1, -1
  CALL MVBITS(mcode,jcbits,3,moct64,1)
  mobits = INT(moct64,int32)
  mobint = IBITS(mobits,1,1)
  mz = mz + mobint*kcpwr2(jpower)
  mobint = IBITS(mobits,2,1)
  my = my + mobint*kcpwr2(jpower)
  mobint = IBITS(mobits,3,1)
  mx = mx + mobint*kcpwr2(jpower)
  jcbits = jcbits - 3
  jpower = jpower + 1
END DO

! =============================================================================


RETURN
END SUBROUTINE mccxyz
