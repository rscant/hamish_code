SUBROUTINE p_size(nproc,iproc)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_SIZE
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 24-MAR-2003:  CREATED

! DESCRIPTION
! -----------
! GETS THE NUMBER OF PROCESSORS NPROC
! AND THE LOCAL PROCESSOR ID IPROC, IPROC = 0,NPROC-1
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
INTEGER, INTENT(IN OUT)                  :: nproc
INTEGER, INTENT(IN OUT)                  :: iproc


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

! GET NUMBER OF PROCESSORS
CALL mpi_comm_size(mpi_comm_world,nproc,ierror)

! =============================================================================

! GET ID OF THIS PROCESSOR
CALL mpi_comm_rank(mpi_comm_world,iproc,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_size
