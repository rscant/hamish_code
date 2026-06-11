SUBROUTINE drfgrc(nindrr,nrstat,ncocel,nsphys,n2refn)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! DRFGRC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 10-APR-2009:  CREATED
! 08-MAY-2014:  LHC OLD AND NEW CELL INDEX LISTS
! 12-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CARRIES OUT GARBAGE COLLECTION FOLLOWING DEREFINEMENT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN OUT) :: nindrr(nsphys)
INTEGER, INTENT(IN OUT) :: nrstat(nsphys)
INTEGER, INTENT(IN OUT) :: ncocel(nsphys)
INTEGER, INTENT(IN)     :: nsphys
INTEGER, INTENT(IN OUT) :: n2refn


! LOCAL DATA
! ==========
INTEGER :: ncncel(nsizmx)
INTEGER :: jcell,jdest
INTEGER :: icrefn


! BEGIN
! =====

! =============================================================================

! GARBAGE COLLECTION
! ------------------
jdest = 0

! RIFFLE UP THE M-CODES
DO jcell = 1, ncell

! CHECK CELL REFINEMENT STATUS
  IF(nrstat(jcell) /= nrdchl)THEN

    jdest = jdest + 1

!   OLD CELL INDEX LIST
!   LHC 08-MAY-2014
    ncocel(jdest) = jcell

!   NEW CELL INDEX LIST
!   LHC 08-MAY-2014
    ncncel(jcell) = jdest

    IF(jdest /= jcell)THEN

!     SHIFT UP THE M-CODE
      CALL mcmove(nmcode,nsizmx,jcell,jdest)

!     SHIFT UP THE CELL REFINEMENT STATUS
      nrstat(jdest) = nrstat(jcell)

    END IF

  END IF

END DO

! UPDATE THE HIGH WATER MARKS
nncode = jdest
ncell = jdest

! =============================================================================

! UPDATE THE REFINEMENT LIST
DO icrefn = 1, n2refn
  jcell = nindrr(icrefn)
  jdest = ncncel(jcell)
  nindrr(icrefn) = jdest
END DO

! =============================================================================


RETURN
END SUBROUTINE drfgrc
