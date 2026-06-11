SUBROUTINE chothr(fbroad)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CHOTHR
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 26-MAY-2023:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES BROADENING FACTOR FOR PRESSURE_DEPENDENT REACTION RATES
! STUB FOR NOW

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(OUT) :: fbroad


! BEGIN
! =====

! =============================================================================

fbroad = one

! =============================================================================


RETURN
END SUBROUTINE chothr
