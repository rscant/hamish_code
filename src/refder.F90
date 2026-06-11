SUBROUTINE refder(ninddr,nindrr,nrstat,ncocel,ntrefn,nsphys,n2dref,n2refn)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! REFDER
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 19-JUN-2024:  CREATED
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REFINEMENT/DEREFINEMENT ACTIONS FOR THE SPATIAL MESH

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN OUT)             :: ninddr(nsphys),nindrr(nsphys)
INTEGER(KIND=int64), INTENT(IN OUT) :: ntrefn(nsphys)
INTEGER, INTENT(IN OUT)             :: nrstat(nsphys),ncocel(nsphys)
INTEGER, INTENT(IN)                 :: nsphys
INTEGER, INTENT(IN OUT)             :: n2dref,n2refn


! BEGIN
! =====

! =============================================================================

! DEREFINE THE MESH
IF(n2dref > 0)THEN
  CALL drfact(ninddr,nrstat,ntrefn,nsphys,n2dref)
  CALL drfgrc(nindrr,nrstat,ncocel,nsphys,n2refn)
END IF

! REFINE THE MESH
IF(n2refn > 0)CALL refine(ninddr,nindrr,nrstat,ncocel,ntrefn,nsphys,n2refn)

! BALANCE THE OCTREE
CALL trebal(ninddr,nrstat,ncocel,ntrefn,nsphys)

! UPDATE THE CELL VALUES
CALL refval(nrstat,ncocel,nsphys)

! =============================================================================


RETURN
END SUBROUTINE refder
