SUBROUTINE mcco2i(mcode,mlocl)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCCO2I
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
! CONVERTS AN OCTAL STRING TO AN ENCODED INTEGER ARRAY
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
INTEGER(KIND=int64), INTENT(IN OUT) :: mcode
INTEGER, INTENT(IN OUT)             :: mlocl(mcocts)


! LOCAL DATA
! ==========
INTEGER :: mobint,mocval
INTEGER :: jcbits,jcocts


! BEGIN
! =====

! =============================================================================

! CONVERT OCTANTS TO MORTON CODE
! ------------------------------
mcode = 0
jcbits = 1
DO jcocts = 1, mccoct
  mobint = mlocl(jcocts)
  mocval = MOD(mobint,2)
  mobint = mobint/2
  mocval = mocval + MOD(mobint,2)*2
  mobint = mobint/2
  mocval = mocval + MOD(mobint,2)*4
  CALL MVBITS(mocstr(mocval),1,3,mcode,jcbits)
  jcbits = jcbits + 3
END DO

! =============================================================================


RETURN
END SUBROUTINE mcco2i
