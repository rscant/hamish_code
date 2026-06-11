SUBROUTINE mcci2b(mcode,mlocl)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCCI2B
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
! CONVERTS AN ENCODED INTEGER ARRAY INTO A BIT STRING
! NOTE: LEVEL CODE IS NOt CONVERTED

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN OUT)                     :: mcode(mcsize)
INTEGER, INTENT(IN OUT)                     :: mlocl(mcbits)


! LOCAL DATA
! ==========
INTEGER :: npbits(mcsize)
INTEGER :: mccrun
INTEGER :: nlevel
INTEGER :: nlevm1,mcslvl,mcslm1
INTEGER :: icsize,icbits,ipbits


! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------
nlevel = mcode(mcsize)/kcpwr2(nlvblo)
nlevm1 = nlevel - 1
mcslm1 =  nlevm1/nlocts
DO icsize = 1, mcslm1
  npbits(icsize) = nlbits
END DO
mcslvl =  mcslm1 + 1
npbits(mcslvl) = (nlevel - mcslm1*nlocts)*3

! =============================================================================

! CONVERT MORTON CODE TO BIT STRING
! ---------------------------------
! UP TO REQUIRED LEVEL ONLY--------
icbits = 0
DO icsize = 1, mcslvl
  mccrun = mcode(icsize)
  icbits = icbits + 1
  mlocl(icbits) = MOD(mccrun,2)
  DO ipbits = 2, npbits(icsize)
    mccrun = mccrun/2
    icbits = icbits + 1
    mlocl(icbits) = MOD(mccrun,2)
  END DO
END DO

! FILL IN TO END OF STRING
DO ipbits = icbits+1, mcbits
  mlocl(ipbits) = 0
END DO

! =============================================================================


RETURN
END SUBROUTINE mcci2b
