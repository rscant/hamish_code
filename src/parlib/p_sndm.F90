SUBROUTINE p_sndm(nlocal,nparay,ncount,idproc,itag)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_SNDM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 15-AUG-2024:  CREATED

! DESCRIPTION
! -----------
! PARALLEL SEND ROUTINE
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
INTEGER(KIND=int64), INTENT(IN) :: nlocal(nparay)
INTEGER, INTENT(IN)             :: nparay
INTEGER, INTENT(IN)             :: ncount
INTEGER, INTENT(IN)             :: idproc
INTEGER, INTENT(IN)             :: itag


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

CALL mpi_ssend(nlocal,ncount,mpi_integer8,idproc,itag,mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_sndm
