SUBROUTINE stndmh(stnloc,nstnal,layloc,nlayal,nchwlo,nchwhi,nstini)

! *****************************************************************************

! STNDMH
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
! DYNAMIC MEMORY FOR STENCIL LOCAL STORAGE
! NEW HALO CELLS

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
INTEGER, INTENT(IN OUT)      :: nstnal(nsizmx)
TYPE(stntyp), INTENT(IN OUT) :: layloc(nsizmx)
INTEGER,  INTENT(IN OUT)     :: nlayal(nsizmx)
INTEGER, INTENT(IN)          :: nchwlo
INTEGER, INTENT(IN)          :: nchwhi
INTEGER, INTENT(IN)          :: nstini


! LOCAL DATA
! ==========
INTEGER jcell
INTEGER istat


! =============================================================================

! BEGIN
! =====

! =============================================================================

! ALLOCATE STENCIL STORAGE FOR NEW HALO CELLS
DO jcell = nchwlo, nchwhi
  ALLOCATE(stnloc(jcell) % stencl(nstini), STAT=istat)
  IF(istat /= 0)CALL erhand('stndmh','allocation failure for stnloc.', 4)
END DO
nstnal(nchwlo:nchwhi) = nstini

! =============================================================================

! ALLOCATE STENCIL LAYER STORAGE FOR NEW HALO CELLS
DO jcell = nchwlo, nchwhi
  ALLOCATE(layloc(jcell) % stencl(nstini), STAT=istat)
  IF(istat /= 0)CALL erhand('stndmh','allocation failure for layloc.', 4)
END DO
nlayal(nchwlo:nchwhi) = nstini

! =============================================================================


RETURN
END SUBROUTINE stndmh
