SUBROUTINE admchk(n2dref,n2refn)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! ADMCHK
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 16-AUG-2010:  CREATED
! 12-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CHECKS THE LIMITS ON MESH ADAPTION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN OUT) :: n2dref,n2refn


! LOCAL DATA
! ==========
INTEGER :: newcel


! BEGIN
! =====

! =============================================================================

! CHECK THE LIMIT ON DEREFINEMENT
IF(n2dref > nsizmx)THEN
  n2dref = nsizmx
  CALL erhand('ADMCHK','too many cells to derefine.',3)
END IF

! -----------------------------------------------------------------------------

! CHECK THE LIMIT ON REFINEMENT
IF(n2refn > nsizmx)THEN
  n2refn = 0
  CALL erhand('ADMCHK','too many cells to refine.',3)
END IF

! -----------------------------------------------------------------------------

! CHECK THE LIMIT ON CELL COUNT
newcel = ncell + (n2refn-n2dref)*nofset
IF(newcel > nsizmx)THEN
  n2refn = 0
  CALL erhand('ADMCHK','too many cells needed after refinement.',3)
END IF

! =============================================================================


RETURN
END SUBROUTINE admchk
