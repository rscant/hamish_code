SUBROUTINE stndmi(stnloc,nstnal,layloc,nlayal,nstini)

! *****************************************************************************

! STNDMI
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-JUN-2024:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! DYNAMIC MEMORY ALLOCATION
! ALLOCATION FOR STENCIL CONSTRUCTION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
TYPE(stntyp), INTENT(IN OUT) :: stnloc(nsizmx)
TYPE(stntyp), INTENT(IN OUT) :: layloc(nsizmx)
INTEGER, INTENT(IN OUT)      :: nstnal(nsizmx)
INTEGER, INTENT(IN OUT)      :: nlayal(nsizmx)
INTEGER, INTENT(IN)          :: nstini


! LOCAL DATA
! ==========
INTEGER jcell
INTEGER istat


! =============================================================================

! BEGIN
! =====

! =============================================================================

! ALLOCATE STENCIL STORAGE FOR INTERIOR CELLS
DO jcell = 1, ncell
  ALLOCATE(stnloc(jcell) % stencl(nstini), STAT=istat)
  IF(istat /= 0)CALL erhand('stndmi','allocation failure for stnloc.',4)
END DO
nstnal = nstini

! =============================================================================

! ALLOCATE STENCIL LAYER STORAGE FOR INTERIOR CELLS
DO jcell = 1, ncell
  ALLOCATE(layloc(jcell) % stencl(nstini), STAT=istat)
  IF(istat /= 0)CALL erhand('stndmi','allocation failure for layloc.',4)
END DO
nlayal = nstini

! =============================================================================


RETURN
END SUBROUTINE stndmi
