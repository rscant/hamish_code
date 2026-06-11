SUBROUTINE p_a2mv(n2send,nasend,nisend,ndsend,  &
                  n2recv,narecv,nirecv,ndrecv,  &
                  ngroup)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_A2MV
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 15-AUG-2024:  CREATED

! DESCRIPTION
! -----------
! SENDS A DISTINCT MESSAGE TO EVERY OTHER PROCESS
! RECEIVES A DISTINCT MESSAGE FROM EVERY OTHER PROCESS
! MESSAGES CAN HAVE DIFFERENT SIZES AND DISPLACEMENTS
! USING MPI
! 64-BIT INTEGER VARIANT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use mpi
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN OUT) :: n2send(nasend)
INTEGER, INTENT(IN OUT)             :: nasend
INTEGER, INTENT(IN OUT)             :: nisend(ngroup)
INTEGER, INTENT(IN OUT)             :: ndsend(ngroup)
INTEGER(KIND=int64), INTENT(IN OUT) :: n2recv(narecv)
INTEGER, INTENT(IN OUT)             :: narecv
INTEGER, INTENT(IN OUT)             :: nirecv(ngroup)
INTEGER, INTENT(IN OUT)             :: ndrecv(ngroup)
INTEGER, INTENT(IN OUT)             :: ngroup


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

CALL mpi_alltoallv(n2send,nisend,ndsend,mpi_integer8,  &
                   n2recv,nirecv,ndrecv,mpi_integer8,  &
                   mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_a2mv
