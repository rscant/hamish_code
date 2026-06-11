SUBROUTINE p_gmax(elemnt,answer)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_GMAX
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 05-JUN-2004:  CREATED

! DESCRIPTION
! -----------
! FINDS THE MAX OF DATA FROM ALL PROCESSORS
! AND DISTRIBUTES THE ANSWER TO ALL PROCESSORS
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
DOUBLE PRECISION, INTENT(IN OUT)         :: elemnt
DOUBLE PRECISION, INTENT(IN OUT)         :: answer


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

CALL mpi_allreduce(elemnt,answer,1,mpi_double_precision,  &
                   mpi_max,mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_gmax
