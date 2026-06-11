SUBROUTINE p_sync

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_SYNC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 24-MAR-2003:  CREATED

! DESCRIPTION
! -----------
! CARRIES OUT SYNCHRONISATION OF PARALLEL PROCESSES
! USING MPI

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use mpi
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

! SYNCHRONISE
CALL mpi_barrier(mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_sync
