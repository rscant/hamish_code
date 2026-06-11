SUBROUTINE mccb2i(mcode,mlocl)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCCB2I
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-JUN-2008:  CREATED
! 08-MAY-2011:  REFORMULATED FOR IMPROVED PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! CONVERTS A BIT STRING TO AN ENCODED INTEGER ARRAY
! NOTE: LEVEL CODE MUST BE SET SEPARATELY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN OUT)                      :: mcode(mcsize)
INTEGER, INTENT(IN OUT)                      :: mlocl(mcbits)




! LOCAL DATA
! ==========
INTEGER :: icsize,icbits,ipbits


! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------
DO icsize = 1, mcsize
  mcode(icsize) = 0
END DO

! =============================================================================

! CONVERT OCTAL STRING TO MORTON CODE
! -----------------------------------
icbits = 0
DO icsize = 1, mcsize
  DO ipbits = 0, nibits(icsize)-1
    icbits = icbits + 1
    mcode(icsize) = mcode(icsize) + mlocl(icbits)*kcpwr2(ipbits)
  END DO
END DO

! =============================================================================


RETURN
END SUBROUTINE mccb2i
