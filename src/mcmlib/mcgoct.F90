SUBROUTINE mcgoct(mcode,nlevel,moctnt)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCGOCT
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
! GETS THE OCTANT FROM A MORTON CODE AT THE SPECIFIED LEVEL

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
INTEGER, INTENT(IN OUT)         :: moctnt


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: moct64
INTEGER :: mobits,mobint
INTEGER :: jcbits


! BEGIN
! =====

! =============================================================================

! EXTRACT OCTANT AT THE REQUIRED LEVEL
! ------------------------------------
jcbits = 1 + (nlevel-1)*3
moct64 = 0
CALL MVBITS(mcode,jcbits,3,moct64,1)
mobits = INT(moct64,int32)
mobint = IBITS(mobits,1,1)*4
mobint = mobint + IBITS(mobits,2,1)*2
mobint = mobint + IBITS(mobits,3,1)

moctnt = mobint

! =============================================================================

RETURN
END SUBROUTINE mcgoct
