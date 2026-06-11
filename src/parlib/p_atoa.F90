SUBROUTINE p_atoa(a2send,nasend,nisend,a2recv,narecv,nirecv)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_ATOA
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 24-SEP-2008:  CREATED

! DESCRIPTION
! -----------
! SENDS A DISTINCT MESSAGE TO EVERY OTHER PROCESS
! RECEIVES A DISTINCT MESSAGE FROM EVERY OTHER PROCESS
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
DOUBLE PRECISION, INTENT(IN OUT)         :: a2send(nasend)
INTEGER, INTENT(IN OUT)                  :: nasend
INTEGER, INTENT(IN OUT)                  :: nisend
DOUBLE PRECISION, INTENT(IN OUT)         :: a2recv(narecv)
INTEGER, INTENT(IN OUT)                  :: narecv
INTEGER, INTENT(IN OUT)                  :: nirecv


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

CALL mpi_alltoall(a2send,nisend,mpi_double_precision,  &
                  a2recv,nirecv,mpi_double_precision,  &
                  mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_atoa
