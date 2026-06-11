SUBROUTINE cresin

! *****************************************************************************

! CRESIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 31-MAR-2025:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL RECONSTRUCTION IN EACH CELL
! ADAPTIVE INTERVALS
! INITIALISES THE 2ND ORDER ERROR TERM

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! BEGIN
! =====

! =============================================================================

IF(irkstp == nrkstp)THEN
        
  pcsumd = zero
  pcsumu = zero
  pcsume = zero
  pcsumy = zero

  pcsqrd = zero
  pcsqru = zero
  pcsqre = zero
  pcsqry = zero

END IF

! =============================================================================


RETURN
END SUBROUTINE cresin
