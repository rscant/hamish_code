SUBROUTINE uhrate(urate)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! UHRATE
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-AUG-2014:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES MOMENTUM SOURCE TERM

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENT
! ========
DOUBLE PRECISION, INTENT(OUT) :: urate(ncmpmx)


! BEGIN
! =====

! =============================================================================

! STUB FOR NOW
urate(1) = zero
urate(2) = zero
urate(3) = zero

! =============================================================================


RETURN
END SUBROUTINE uhrate
