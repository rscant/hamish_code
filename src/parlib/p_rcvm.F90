SUBROUTINE p_rcvm(nlocal,nparay,idproc,itag)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_RCVM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 15-AUG-2024:  CREATED

! DESCRIPTION
! -----------
! PARALLEL RECEIVE ROUTINE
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
INTEGER(KIND=int64), INTENT(IN OUT) :: nlocal(nparay)
INTEGER, INTENT(IN)                 :: nparay
INTEGER, INTENT(IN OUT)             :: idproc
INTEGER, INTENT(IN)                 :: itag


! LOCAL DATA
! ==========
INTEGER :: istat(mpi_status_size)
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

CALL mpi_recv(nlocal,nparay,mpi_integer8,  &
              idproc,itag,mpi_comm_world,istat,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_rcvm
