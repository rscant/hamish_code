SUBROUTINE mccomp(mcode1,mcode2,nvalue)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCCOMP
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-JUN-2008:  CREATED
! 15-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 25-MAY-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! COMPARES TWO MORTON CODES IN THEIR ENTIRETY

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
INTEGER, INTENT(OUT)            :: nvalue


! LOCAL DATA
! ==========
INTEGER :: mlocl1(mcocts),mlocl2(mcocts)
INTEGER(KIND=int64) :: mlev64
INTEGER :: mobits,mobint
INTEGER :: mlevel,mlevl1,mlevl2
INTEGER :: jcbits,jcocts


! BEGIN
! =====

! =============================================================================

! FIRST COMPARISON
! ----------------
nvalue = 0
IF(mcode1 /= mcode2)THEN
        
! -----------------------------------------------------------------------------

! EXTRACT LEVEL FROM MORTON CODES
! -------------------------------
  mlev64 = 0
  CALL MVBITS(mcode1,mlvblo,mlvbts,mlev64,1)
  mobits = INT(mlev64,int32)
  mlevl1 = IBITS(mobits,1,1)*16
  mlevl1 = mlevl1 + IBITS(mobits,2,1)*8
  mlevl1 = mlevl1 + IBITS(mobits,3,1)*4
  mlevl1 = mlevl1 + IBITS(mobits,4,1)*2
  mlevl1 = mlevl1 + IBITS(mobits,5,1)
  mlev64 = 0
  CALL MVBITS(mcode2,mlvblo,mlvbts,mlev64,1)
  mobits = INT(mlev64,int32)
  mlevl2 = IBITS(mobits,1,1)*16
  mlevl2 = mlevl2 + IBITS(mobits,2,1)*8
  mlevl2 = mlevl2 + IBITS(mobits,3,1)*4
  mlevl2 = mlevl2 + IBITS(mobits,4,1)*2
  mlevl2 = mlevl2 + IBITS(mobits,5,1)
  mlevel = MAX(mlevl1,mlevl2)

! -----------------------------------------------------------------------------

! CONVERT MORTON CODES TO OCTAL STRINGS
! -------------------------------------
! UP TO REQUIRED LEVEL ONLY
  jcbits = 1
  DO jcocts = 1, mlevel
    mlev64 = 0
    CALL MVBITS(mcode1,jcbits,3,mlev64,1)
    mobits = INT(mlev64,int32)
    mobint = IBITS(mobits,1,1)*4
    mobint = mobint + IBITS(mobits,2,1)*2
    mobint = mobint + IBITS(mobits,3,1)
    mlocl1(jcocts) = mobint
    mlev64 = 0
    CALL MVBITS(mcode2,jcbits,3,mlev64,1)
    mobits = INT(mlev64,int32)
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

! -----------------------------------------------------------------------------

! COMPARE LEVELS
! --------------
  IF(nvalue == 0)THEN
    IF(mlevl1 > mlevl2)nvalue = 1
    IF(mlevl1 < mlevl2)nvalue = -1
  END IF

! -----------------------------------------------------------------------------

END IF
! FIRST COMPARISON

! =============================================================================


RETURN
END SUBROUTINE mccomp
