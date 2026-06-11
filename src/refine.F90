SUBROUTINE refine(ninddr,nindrr,nrstat,ncocel,ntrefn,nsphys,n2refn)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! REFINE
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 16-NOV-2008:  CREATED
! 12-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REFINES THE SPATIAL MESH

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(OUT)                :: ninddr(nsphys) ! WORKSPACE ONLY
INTEGER, INTENT(IN OUT)             :: nindrr(nsphys)
INTEGER, INTENT(IN OUT)             :: nrstat(nsphys),ncocel(nsphys)
INTEGER(KIND=int64), INTENT(IN OUT) :: ntrefn(nsphys)
INTEGER, INTENT(IN)                 :: nsphys
INTEGER, INTENT(IN OUT)             :: n2refn


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun
INTEGER :: jcell,icrefn


! BEGIN
! =====

! =============================================================================

! INITIALISE REFINEMENT CELL COUNTER
icrefn = 0

! =============================================================================

! LOOP OVER REFINEMENT LIST
! -------------------------
DO icrefn = 1, n2refn

! RETRIEVE THE CORRESPONDING M-CODE
  jcell = nindrr(icrefn)
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)

! STORE THE M-CODE AND THE CELL NUMBER
  CALL mcstor(mcrun,ntrefn,nsizmx,icrefn)

END DO
! END OF LOOP OVER REFINEMENT LIST

! =============================================================================

! CARRY OUT THE REFINEMENT ACTIONS
! --------------------------------
CALL refact(nindrr,nrstat,ncocel,ntrefn,nsphys,n2refn)

! =============================================================================

! GARBAGE COLLECTION FOLLOWING REFINEMENT
! ------------------
CALL refgrc(ninddr,nrstat,ncocel,nsphys)

! =============================================================================


RETURN
END SUBROUTINE refine
