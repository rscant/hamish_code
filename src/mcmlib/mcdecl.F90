SUBROUTINE mcdecl(mcode,nlevel)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCDECL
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
! DECREMENTS A MORTON CODE BY ONE AT ITS OWN MAX LEVEL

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
INTEGER                             :: nlevel


! LOCAL DATA
! ==========
INTEGER :: mlocl(mcocts)
INTEGER(KIND=int64) :: mlev64,moct64
INTEGER :: mlevel,mlvsav,mobint,mobits
INTEGER :: jcbits,jcocts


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
mlvsav = mlevel

! -----------------------------------------------------------------------------

! CONVERT MORTON CODE TO OCTAL STRING
! -----------------------------------
! UP TO SPECIFIED LEVEL ONLY
mlocl = 0
mlevel = nlevel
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

! -----------------------------------------------------------------------------

! SUBTRACT ONE FROM OCTAL STRING
! ------------------------------
! WITH CARRY OPERATION
jcocts = mlevel
mlocl(jcocts) = mlocl(jcocts) - 1
DO WHILE (mlocl(jcocts) < 0)
! DIAGNOSTICS
  WRITE(6,*)jcocts,mlocl(jcocts)
  mlocl(jcocts) = 7
  IF(jcocts == 1)EXIT
  jcocts = jcocts - 1
  mlocl(jcocts) = mlocl(jcocts) - 1
END DO

! -----------------------------------------------------------------------------

! CONVERT OCTAL STRING TO MORTON CODE
! -----------------------------------
mcode = 0
jcbits = 1
DO jcocts = 1, mlevel
  mobint = mlocl(jcocts)
  CALL MVBITS(mocstr(mobint),1,3,mcode,jcbits)
  jcbits = jcbits + 3
END DO

! -----------------------------------------------------------------------------

! RESET THE LEVEL CODE
! --------------------
CALL MVBITS(mlvstr(mlvsav),1,mlvbts,mcode,mlvblo)

! =============================================================================


RETURN
END SUBROUTINE mcdecl
