SUBROUTINE p_a2av(a2send,nasend,nisend,ndsend,  &
                  a2recv,narecv,nirecv,ndrecv,  &
                  ngroup)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_A2AV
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
! MESSAGES CAN HAVE DIFFERENT SIZES AND DISPLACEMENT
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
INTEGER, INTENT(IN OUT)                  :: nisend(ngroup)
INTEGER, INTENT(IN OUT)                  :: ndsend(ngroup)
DOUBLE PRECISION, INTENT(IN OUT)         :: a2recv(narecv)
INTEGER, INTENT(IN OUT)                  :: narecv
INTEGER, INTENT(IN OUT)                  :: nirecv(ngroup)
INTEGER, INTENT(IN OUT)                  :: ndrecv(ngroup)
INTEGER, INTENT(IN OUT)                  :: ngroup


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

CALL mpi_alltoallv(a2send,nisend,ndsend,mpi_double_precision,  &
                   a2recv,nirecv,ndrecv,mpi_double_precision,  &
                   mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_a2av
