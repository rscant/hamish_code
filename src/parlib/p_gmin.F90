SUBROUTINE p_gmin(elemnt,answer)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_GMIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 05-JUN-2004:  CREATED

! DESCRIPTION
! -----------
! FINDS THE MIN OF DATA FROM ALL PROCESSORS
! AND DISTRIBUTES THE ANSWER TO ALL PROCESSORS
! USING MPIIBUTES THE ANSWER TO ALL PROCESSORS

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
                   mpi_min,mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_gmin
