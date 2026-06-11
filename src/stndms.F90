SUBROUTINE stndms(iccell,nolstn,stnloc,nstnal,nstinc)

! *****************************************************************************

! STNDMS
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
! DYNAMIC MEMORY FOR EXPANDED STENCIL STORAGE
! SINGLE STENCIL

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER                      :: iccell
INTEGER                      :: nolstn
TYPE(stntyp), INTENT(IN OUT) :: stnloc(nsizmx)
INTEGER, INTENT(IN OUT)      :: nstnal(nsizmx)
INTEGER                      :: nstinc


! LOCAL DATA
! ==========
INTEGER nstbuf(ntstmx)
INTEGER jscell,jstinc,nscelo,nsceln
INTEGER istat


! =============================================================================

! BEGIN
! =====

nscelo = nstnal(iccell)

! =============================================================================

! INCREMENT STENCIL STORAGE FOR A SINGLE CELL REQUIRING A LARGER STENCIL
DO jscell = 1, nscelo
  nstbuf(jscell) = stnloc(iccell) % stencl(jscell)
END DO

DEALLOCATE(stnloc(iccell) % stencl, STAT=istat)
IF(istat /= 0)CALL erhand('stndms','deallocation failure for stnloc.', 4)

jstinc = 1 + (nolstn - nscelo)/nstinc
nsceln = nscelo + jstinc*nstinc
ALLOCATE(stnloc(iccell) % stencl(nsceln), STAT=istat)
IF(istat /= 0)CALL erhand('stndms','allocation failure for stnloc.', 4)

DO jscell = 1, nscelo
  stnloc(iccell) % stencl(jscell) = nstbuf(jscell)
END DO

nstnal(iccell) = nsceln

! =============================================================================


RETURN
END SUBROUTINE stndms
