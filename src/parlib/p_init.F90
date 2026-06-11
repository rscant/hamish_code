SUBROUTINE p_init

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_INIT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 24-MAR-2003:  CREATED

! DESCRIPTION
! -----------
! CARRIES OUT INITIALISATION OF PARALLEL TASKS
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

! INITIALISE MPI
CALL mpi_init(ierror)

! =============================================================================


RETURN
END SUBROUTINE p_init
