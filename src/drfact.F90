SUBROUTINE drfact(ninddr,nrstat,ntrefn,nsphys,n2dref)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! DRFACT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 10-APR-2009:  CREATED
! 12-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CARRIES OUT DEREFINEMENT ACTIONS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN)             :: ninddr(nsphys)
INTEGER, INTENT(IN OUT)         :: nrstat(nsphys)
INTEGER(KIND=int64), INTENT(IN) :: ntrefn(nsphys)
INTEGER, INTENT(IN)             :: nsphys
INTEGER, INTENT(IN)             :: n2dref


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun
INTEGER :: jocell
INTEGER :: icdref,icbase,iofset,incode


! BEGIN
! =====

! =============================================================================

! CARRY OUT THE DEREFINEMENT ACTIONS
! ----------------------------------

! RUN THROUGH THE OCTANTS
DO icdref = 1,n2dref,nofsp1

! NUMBER OF LOWEST CELL IN THE OCTANT
  icbase = ninddr(icdref)

! MARK LOWEST CELL FOR DEREFINEMENT
! BY SETTING CELL REFINEMENT STATUS CODE
  nrstat(icbase) = nrdpar

! RUN THROUGH OTHER CELLS
  DO iofset = 1,nofset

!   NUMBER OF OTHER CELL
    jocell = ninddr(icdref+iofset)

!   MARK OTHER CELL FOR DELETION
!   BY SETTING CELL REFINEMENT STATUS CODE
    nrstat(jocell) = nrdchl

  END DO

! NUMBER OF LOWEST M-CODE
  incode = icbase

! UPDATE THE LOWEST CELL M-CODE BY LOWERING ITS LEVEL BY ONE
  CALL mcrtrv(mcrun,ntrefn,nsizmx,icdref)
  CALL mclowr(mcrun)
  CALL mcstor(mcrun,nmcode,nsizmx,incode)

END DO

! =============================================================================


RETURN
END SUBROUTINE drfact
