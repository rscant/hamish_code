SUBROUTINE p_abrt(ircode)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_ABRT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-MAY-2009:  CREATED

! DESCRIPTION
! -----------
! ABORTS PARALLEL TASKS
! USING MPI

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use mpi
! -----------------------------------------------------------------------------


! ARGUMENT
! ========
INTEGER, INTENT(IN OUT)                  :: ircode


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

! ABORT
CALL mpi_abort(mpi_comm_world,ircode,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_abrt
