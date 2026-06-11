SUBROUTINE p_bcst(plocal,nparay,ncount,idproc)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_BCST
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-DEC-2003:  CREATED

! DESCRIPTION
! -----------
! PARALLEL BROADCAST ROUTINE
! USING MPI

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use mpi
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN OUT)         :: plocal(nparay)
INTEGER, INTENT(IN)                      :: nparay
INTEGER, INTENT(IN OUT)                  :: ncount
INTEGER, INTENT(IN)                      :: idproc


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

CALL mpi_bcast(plocal,ncount,mpi_double_precision,  &
               idproc,mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_bcst
