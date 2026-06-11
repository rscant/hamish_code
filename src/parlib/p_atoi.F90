SUBROUTINE p_atoi(n2send,nasend,nisend,n2recv,narecv,nirecv)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_ATOI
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
! INTEGER VARIANT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use mpi
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN OUT)                  :: n2send(nasend)
INTEGER, INTENT(IN OUT)                  :: nasend
INTEGER, INTENT(IN OUT)                  :: nisend
INTEGER, INTENT(IN OUT)                  :: n2recv(narecv)
INTEGER, INTENT(IN OUT)                  :: narecv
INTEGER, INTENT(IN OUT)                  :: nirecv


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

CALL mpi_alltoall(n2send,nisend,mpi_integer,  &
                  n2recv,nirecv,mpi_integer,  &
                  mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_atoi
