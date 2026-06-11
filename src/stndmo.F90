SUBROUTINE stndmo(stnloc,layloc,nstnhw)

! *****************************************************************************

! STNDMO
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
! DEALLOCATION OF LOCAL VARIABLES
! ALLOCATION OF GLOBAL VARIABLES
! AT END OF STENCIL CONSTRUCTION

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
INTEGER, INTENT(IN)          :: nstnhw


! LOCAL DATA
! ==========
INTEGER jcell
INTEGER istat


! =============================================================================

! BEGIN
! =====

! =============================================================================

! STENCIL LAYER ARRAY
DO jcell = ncelhw, 1, -1
  DEALLOCATE(layloc(jcell) % stencl, STAT=istat)
  IF(istat /= 0)CALL erhand('stndmo','deallocation failure for layloc.',4)
END DO

! =============================================================================

! STENCIL ARRAY
DO jcell = ncelhw, 1, -1
  DEALLOCATE(stnloc(jcell) % stencl, STAT=istat)
  IF(istat /= 0)CALL erhand('stndmo','deallocation failure for stnloc.',4)
END DO

! =============================================================================

! CELL CENTRE COORDINATES
ALLOCATE(xyzcen(ncmpmx,ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for xyzcen.',4)

! =============================================================================

! STENCIL STORAGE ARRAYS
! RSC 28-FEB-2025 RENO+ IMPLEMENTATION
ALLOCATE(nssten(nstnhw), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nssten.',4)

ALLOCATE(nssect(nstnhw), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nssect.',4)

ALLOCATE(nisstn(ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nisstn.',4)

ALLOCATE(nosstn(ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nosstn.',4)

! =============================================================================

! CELL GLOBAL DATA
ALLOCATE(nlevel(ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nlevel.',4)

ALLOCATE(nrepol(ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nrepol.',4)

ALLOCATE(nxdoor(nfacmx,ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nxdoor.',4)

ALLOCATE(nscode(ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nscode.',4)

ALLOCATE(nrcloc(nrcell), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nrcloc.',4)

ALLOCATE(nrrloc(nrrcel), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nrrloc.',4)

ALLOCATE(nrnloc(nrncel), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nrnloc.',4)

ALLOCATE(nrnfac(nrncel), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nrnfac.',4)

ALLOCATE(nrncod(nrncel), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nrncod.',4)

! =============================================================================

! BOUNDARY CONDITION ARRAYS
ALLOCATE(bcoord(ncmpmx,nbcval), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for bccord.',4)

ALLOCATE(nbccel(nbcval), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nbccel.',4)

ALLOCATE(nbcfac(nbcval), STAT=istat)
IF(istat /= 0)CALL erhand('stndmo','allocation failure for nbcfac.',4)

! =============================================================================


RETURN
END SUBROUTINE stndmo
