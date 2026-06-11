SUBROUTINE ptable(mcmax)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! PTABLE
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 19-AUG-2008:  CREATED
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! BUILDS THE PARTITION INTERVAL TABLE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN OUT) :: mcmax


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: ntlocl(ntlsiz)


! BEGIN
! =====

! =============================================================================

! SEND LOCAL UPPER-LIMIT M-CODE AND GATHER ALL THE OTHERS
CALL p_gthm(mcmax,1,ntlocl,npromx)

! FILL THE TABLE
ntable(0:nprm1) = ntlocl(1:nproc)

! =============================================================================


RETURN
END SUBROUTINE ptable
