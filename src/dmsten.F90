SUBROUTINE dmsten

! *****************************************************************************

! DMSTEN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 13-JUN-2024:  CREATED
! 28-FEB-2025:  RSC RENO+ IMPLEMENTATION

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! DYNAMIC MEMORY ALLOCATION
! DEALLOCATION PRIOR TO STENCIL CONSTRUCTION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========


! LOCAL DATA
! ==========
INTEGER istat


! =============================================================================

! BEGIN
! =====

! =============================================================================

! RHS VARIABLES

DEALLOCATE(yrhs, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for yrhs.',4)

DEALLOCATE(urhs, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for urhs.',4)

DEALLOCATE(erhs, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for erhs.',4)

DEALLOCATE(drhs, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for drhs.',4)

! =============================================================================

! BOUNDARY CONDITION ARRAYS
DEALLOCATE(nbcfac, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nbcfac.',4)

DEALLOCATE(nbccel, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nbccel.',4)

DEALLOCATE(bcoord, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for bcoord.',4)

! =============================================================================

! CELL GLOBAL DATA
DEALLOCATE(nrncod, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nrncod.',4)

DEALLOCATE(nrnfac, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nrnfac.',4)

DEALLOCATE(nrnloc, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nrnloc.',4)

DEALLOCATE(nrrloc, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nrrloc.',4)

DEALLOCATE(nrcloc, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nrcloc.',4)

DEALLOCATE(nscode, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nscode.',4)

DEALLOCATE(nxdoor, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nxdoor.',4)

DEALLOCATE(nrepol, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nrepol.',4)

DEALLOCATE(nlevel, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nlevel.',4)

! =============================================================================

! STENCIL STORAGE ARRAYS
! RSC 28-FEB-2025 RENO+ IMPLEMENTATION
DEALLOCATE(nosstn, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nosstn.',4)

DEALLOCATE(nisstn, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nisstn.',4)

DEALLOCATE(nssect, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nssect.',4)

DEALLOCATE(nssten, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for nssten.',4)

! =============================================================================

! CELL CENTRE COORDINATES
DEALLOCATE(xyzcen, STAT=istat)
IF(istat /= 0)CALL erhand('dmsten','deallocation failure for xyzcen.',4)

! =============================================================================


RETURN
END SUBROUTINE dmsten
