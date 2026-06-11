SUBROUTINE mcinit

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCINIT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-JUN-2008:  CREATED
! 08-MAY-2011:  REFORMULATED FOR IMPROVED PERFORMANCE
! 25-JUL-2024:  REFORMULATED FOR IMPROVED PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! INITIALISES THE MORTON CODE DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: mlevel,imbits
INTEGER :: jcbits,jcocts


! BEGIN
! =====

! =============================================================================

! INITIALISE POWERS OF TWO
! ------------------------
kcpwr2(0) = 1
DO jcbits = 1,mccoct
  kcpwr2(jcbits) = kcpwr2(jcbits-1)*2
END DO

! INITIALISE POWERS OF EIGHT
! --------------------------
kcpwr8(0) = 1
DO jcocts = 1,mccoct
  kcpwr8(jcocts) = kcpwr8(jcocts-1)*8
END DO

! =============================================================================

! INITIALISE LEVEL CODE BIT STRINGS
! ---------------------------------
mlvstr(0) = 0
DO jcocts = 1,mccoct
  mlevel = jcocts
  mlvstr(jcocts) = 0
  imbits = MOD(mlevel,2)
  IF(imbits == 1)mlvstr(jcocts) = IBSET(mlvstr(jcocts),5)
  mlevel = mlevel/2
  imbits = MOD(mlevel,2)
  IF(imbits == 1)mlvstr(jcocts) = IBSET(mlvstr(jcocts),4)
  mlevel = mlevel/2
  imbits = MOD(mlevel,2)
  IF(imbits == 1)mlvstr(jcocts) = IBSET(mlvstr(jcocts),3)
  mlevel = mlevel/2
  imbits = MOD(mlevel,2)
  IF(imbits == 1)mlvstr(jcocts) = IBSET(mlvstr(jcocts),2)
  mlevel = mlevel/2
  imbits = MOD(mlevel,2)
  IF(imbits == 1)mlvstr(jcocts) = IBSET(mlvstr(jcocts),1)
END DO

! =============================================================================

! INITIALISE OCTANT BIT STRINGS
! -----------------------------
mocstr(0) = 0
DO jcocts = 1,7
  mlevel = jcocts
  mocstr(jcocts) = 0
  imbits = MOD(mlevel,2)
  IF(imbits == 1)mocstr(jcocts) = IBSET(mocstr(jcocts),3)
  mlevel = mlevel/2
  imbits = MOD(mlevel,2)
  IF(imbits == 1)mocstr(jcocts) = IBSET(mocstr(jcocts),2)
  mlevel = mlevel/2
  imbits = MOD(mlevel,2)
  IF(imbits == 1)mocstr(jcocts) = IBSET(mocstr(jcocts),1)
END DO

! =============================================================================


RETURN
END SUBROUTINE mcinit
