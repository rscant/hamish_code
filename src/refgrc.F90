SUBROUTINE refgrc(ninddr,nrstat,ncocel,nsphys)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! REFGRC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 10-APR-2009:  CREATED
! 12-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! GARBAGE COLLECTION FOLLOWING REFINEMENT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, DIMENSION(:), INTENT(OUT)    :: ninddr(nsphys) ! WORKSPACE ONLY
INTEGER, DIMENSION(:), INTENT(IN OUT) :: nrstat(nsphys),ncocel(nsphys)
INTEGER, INTENT(IN)                   :: nsphys


! LOCAL DATA
! ==========
INTEGER :: ntswap(nsizmx)
INTEGER :: jcell,jsort


! BEGIN
! =====

! =============================================================================

! GARBAGE COLLECTION
! ------------------
! MAKE AN INDIRECTION LIST
DO jcell = 1, ncell
  ninddr(jcell) = jcell
END DO

! SORT THE M-CODE ARRAY TOGETHER WITH THE INDIRECTION LIST
CALL sortem(nmcode,ninddr,nsizmx,nncode)

! =============================================================================

! UPDATE CELL REFINEMENT STATUS CODES
DO jcell = 1, ncell

  jsort  = ninddr(jcell)
  ntswap(jcell) = nrstat(jsort)

END DO
DO jcell = 1, ncell

  nrstat(jcell) = ntswap(jcell)

END DO

! =============================================================================

! UPDATE OLD CELL INDEX LIST
DO jcell = 1, ncell

  jsort  = ninddr(jcell)
  ntswap(jcell) = ncocel(jsort)

END DO
DO jcell = 1, ncell

  ncocel(jcell) = ntswap(jcell)

END DO

! =============================================================================


RETURN
END SUBROUTINE refgrc
