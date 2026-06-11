SUBROUTINE mcbinc(mcode,mlocl,nlevel,mdirn,msign)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCBINC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 22-MAY-2011:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! INCREMENTS XYZ COORDINATES USING A BIT STRING
! AND CONVERTS THE BIT STRING INTO A MORTON CODE AT THE SPECIFIED LEVEL

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN OUT)                  :: mcode(mcsize)
INTEGER, INTENT(IN)                      :: mlocl(mcbits)
INTEGER, INTENT(IN)                      :: nlevel
INTEGER, INTENT(IN)                      :: mdirn
INTEGER, INTENT(IN)                      :: msign


! LOCAL DATA
! ==========
INTEGER :: mlinc(mcbits)
INTEGER :: npbits(mcsize)
INTEGER :: nlevx3,nlevm1,mcslvl,mcslm1
INTEGER :: icsize,icbits,ipbits


! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------
nlevx3 = nlevel*3
nlevm1 = nlevel - 1
mcslm1 = nlevm1/nlocts
DO icsize = 1, mcslm1
  npbits(icsize) = nlbits
END DO
mcslvl = mcslm1 + 1
npbits(mcslvl) = nlevx3 - 3*mcslm1*nlocts

DO ipbits = 1, nlevx3
  mlinc(ipbits) = mlocl(ipbits)
END DO

! =============================================================================

! ADD ONE TO OCTAL STRING
! -----------------------
! WITH CARRY OPERATION
icbits = nlevx3 + mdirn - 3
IF(msign > 0)THEN

  1000    CONTINUE
  mlinc(icbits) = mlinc(icbits) + 1
  IF(mlinc(icbits) > 1)THEN
    mlinc(icbits) = 0
    icbits = icbits - 3
    IF(icbits >= 1)GO TO 1000
  END IF
! END OF LOOP 1000

ELSE

  2000    CONTINUE
  mlinc(icbits) = mlinc(icbits) - 1
  IF(mlinc(icbits) < 0)THEN
    mlinc(icbits) = 1
    icbits = icbits - 3
    IF(icbits >= 1)GO TO 2000
  END IF
! END OF LOOP 2000

END IF

! =============================================================================

! CONVERT BIT STRING TO MORTON CODE
! ---------------------------------
! INITIALISE
DO icsize = 1, mcsize
  mcode(icsize) = 0
END DO

! UP TO REQUIRED LEVEL ONLY
icbits = 0
DO icsize = 1, mcslvl
  DO ipbits = 0, npbits(icsize)-1
    icbits = icbits + 1
    mcode(icsize) = mcode(icsize) + mlinc(icbits)*kcpwr2(ipbits)
  END DO
END DO

! =============================================================================

! SET THE LEVEL CODE
mcode(mcsize) = mcode(mcsize) + nlevel*kcpwr2(nlvblo)

! =============================================================================


RETURN
END SUBROUTINE mcbinc
