SUBROUTINE mcxyzc(mcode,nlevel,mx,my,mz)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCXYZC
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
! CONVERTS XYZ COORDINATES INTO A MORTON CODE AT THE SPECIFIED LEVEL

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
INTEGER, INTENT(IN)                 :: mx
INTEGER, INTENT(IN)                 :: my
INTEGER, INTENT(IN)                 :: mz


! LOCAL DATA
! ==========
INTEGER :: mxcrun,mycrun,mzcrun
INTEGER :: mlevel,mocval
INTEGER :: jcocts,jcbits


! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------
mcode = 0
mlevel = nlevel

! -----------------------------------------------------------------------------

! INCORPORATE XYZ INTEGERS INTO OCTET STRING
! ------------------------------------------
jcocts = mlevel
mxcrun = mx
mocval = MOD(mxcrun,2)
mycrun = my
mocval = mocval + MOD(mycrun,2)*2
mzcrun = mz
mocval = mocval + MOD(mzcrun,2)*4
jcbits = 1 + (jcocts-1)*3
CALL MVBITS(mocstr(mocval),1,3,mcode,jcbits)
DO jcocts = mlevel-1, 1, -1
  mxcrun = mxcrun/2
  mocval = MOD(mxcrun,2)
  mycrun = mycrun/2
  mocval = mocval + MOD(mycrun,2)*2
  mzcrun = mzcrun/2
  mocval = mocval + MOD(mzcrun,2)*4
  jcbits = 1 + (jcocts-1)*3
  CALL MVBITS(mocstr(mocval),1,3,mcode,jcbits)
END DO

! -----------------------------------------------------------------------------

! SET THE LEVEL CODE
! ------------------
CALL MVBITS(mlvstr(mlevel),1,mlvbts,mcode,mlvblo)

! =============================================================================


RETURN
END SUBROUTINE mcxyzc
