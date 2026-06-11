SUBROUTINE adptin

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! ADPTIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 15-AUG-2017:  CREATED
! 12-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 22-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 03-SEP-2024:  RSC BUG FIX MEMORY MANAGEMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! ADAPTS THE SPATIAL MESH
! ACCORDING TO A SPECIFIED INITIAL DISTRIBUTION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
INTEGER :: ntloop
PARAMETER(ntloop = 50)
INTEGER :: nloops
PARAMETER(nloops = 10)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: pstime
INTEGER(KIND=int64) :: ntrefn(nsizmx)
INTEGER :: ninddr(nsizmx),nindrr(nsizmx)
INTEGER :: nrstat(nsizmx),ncocel(nsizmx)
INTEGER :: n2dref,n2refn
INTEGER :: n2rtot,ngrtot
INTEGER :: itloop,iloops


! BEGIN
! =====

! =============================================================================

! LOOP OVER PSEUDO-TIME
DO itloop = 1, ntloop

! PSEUDO-TIME
  pstime = REAL(itloop)/REAL(ntloop)

! =============================================================================

! LOOP UNTIL ADAPTION IS COMPLETE FOR THIS PSEUDO-TIME
  iloops = 1
  DO WHILE (iloops <= nloops)

!   EVALUATE DATA FOR REFINEMENT/DEREFINEMENT
    CALL refdin(ninddr,nindrr,nrstat,ncocel,nsizmx,n2dref,n2refn,pstime)

!   CHECK DEREFINEMENT LIST
!   RSC BUG FIX MEMORY MANAGEMENT
    IF(n2dref > 0)CALL drefin(ninddr,ntrefn,nsizmx,n2dref)

!   CHECK LIMITS ON REFINEMENT/DEREFINEMENT
    CALL admchk(n2dref,n2refn)

!   GLOBAL REFINEMENT/DEREFINEMENT NUMBERS
    n2rtot = n2dref + n2refn
    CALL p_gmxi(n2rtot,ngrtot)

!   REFINEMENT/DEREFINEMENT ACTIONS
    IF(ngrtot == 0)EXIT

!   DEREFINE THE MESH
    IF(n2dref > 0)THEN
      CALL drfact(ninddr,nrstat,ntrefn,nsizmx,n2dref)
      CALL drfgrc(nindrr,nrstat,ncocel,nsizmx,n2refn)
    END IF

!   REFINE THE MESH
    IF(n2refn > 0)  &
      CALL refine(ninddr,nindrr,nrstat,ncocel,ntrefn,nsizmx,n2refn)

!   BALANCE THE OCTREE
    CALL trebal(ninddr,nrstat,ncocel,ntrefn,nsizmx)

!   LOAD-BALANCE ACROSS PROCESSORS
    CALL parbal

!   LOOP BACK AND RE-EVALUATE
    iloops = iloops + 1

  END DO
! END OF LOOP UNTIL ADAPTION IS COMPLETE FOR THIS PSEUDO-TIME

! =============================================================================

  IF(iloops > nloops)THEN
!   TOO MANY LOOPS - ERROR CONDITION
    CALL erhand('ADPTIN','too many refinement loops.',4)
  END IF

! =============================================================================

END DO
! LOOP OVER PSEUDO-TIME

! =============================================================================


RETURN
END SUBROUTINE adptin
