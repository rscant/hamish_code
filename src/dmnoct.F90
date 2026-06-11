SUBROUTINE dmnoct

! *****************************************************************************

! DMNOCT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 12-DEC-2024:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! DYNAMIC MEMORY ALLOCATION
! OCTREE ALLOCATION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========


! LOCAL DATA
! ==========
INTEGER istat


! =============================================================================

! BEGIN
! =====

! =============================================================================

! OCTREE ARRAYS
ALLOCATE(nocpar(noctmx), STAT=istat)
IF(istat /= 0)CALL erhand('dmnoct','allocation failure for nocpar.',4)

ALLOCATE(nochld(0:7,noctmx), STAT=istat)
IF(istat /= 0)CALL erhand('dmnoct','allocation failure for nochld.',4)

ALLOCATE(cocode(0:7,noctmx), STAT=istat)
IF(istat /= 0)CALL erhand('dmnoct','allocation failure for cocode.',4)

! =============================================================================


RETURN
END SUBROUTINE dmnoct
