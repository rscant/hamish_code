SUBROUTINE refact(nindrr,nrstat,ncocel,ntrefn,nsphys,n2refn)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! REFACT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 16-NOV-2008:  CREATED
! 12-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CARRIES OUT REFINEMENT ACTIONS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN)             :: nindrr(nsphys)
INTEGER, INTENT(IN OUT)         :: nrstat(nsphys),ncocel(nsphys)
INTEGER(KIND=int64), INTENT(IN) :: ntrefn(nsphys)
INTEGER, INTENT(IN)             :: nsphys
INTEGER, INTENT(IN)             :: n2refn


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun
INTEGER :: icrefn,icbase,incode,incell,iofset
INTEGER :: mlevel,mextra


! BEGIN
! =====

! =============================================================================

! CARRY OUT THE REFINEMENT ACTIONS
! --------------------------------

! RUN THROUGH THE REFINEMENT LIST
DO icrefn = 1,n2refn

! RETRIEVE THE M-CODE OF THE CELL TO REFINE
  CALL mcrtrv(mcrun,ntrefn,nsizmx,icrefn)

! INCREMENT THE LEVEL OF THE BASE M-CODE
  mextra = 0
  CALL mchire(mcrun,mextra)
  CALL mcglvl(mcrun,mlevel)

! STORE THE INCREMENTED M-CODE
  icbase = nindrr(icrefn)
  CALL mcstor(mcrun,nmcode,nsizmx,icbase)

! CHECK AND RESET THE CELL REFINEMENT STATUS
  IF(nrstat(icbase) == nrnull)THEN

    nrstat(icbase) = nrrpar

  ELSE IF(nrstat(icbase) == nrdpar)THEN

    nrstat(icbase) = nrdrtn

  ELSE

!   ERROR STATUS
    CALL erhand('REFACT','cell refinement status error.',4)

  END IF

! MAKE THE NEW CELLS
  DO iofset = 1,nofset

!   NEW M-CODE
    incode = nncode + iofset
    CALL mcincr(mcrun)
    CALL mcstor(mcrun,nmcode,nsizmx,incode)

!   NEW CELL
    incell = ncell + iofset

!   NEW CELL OLD CELL INDEX
    ncocel(incell) = 0

!   NEW CELL REFINEMENT STATUS CODE
    nrstat(incell) = nrrchl

  END DO

! UPDATE THE HIGH-WATER MARKS
  nncode = nncode + nofset
  ncell = ncell + nofset

END DO

! =============================================================================


RETURN
END SUBROUTINE refact
