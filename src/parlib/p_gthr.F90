SUBROUTINE p_gthr(elemnt,nelmnt,plocal,nparay)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_GTHR
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 19-AUG-2008:  CREATED

! DESCRIPTION
! -----------
! GATHERS A SINGLE DATA ITEM FROM EACH PROCESSOR
! AND DISTRIBUTES THE RESULTING ARRAY TO ALL PROCESSORS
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
INTEGER, INTENT(IN)                      :: nelmnt
DOUBLE PRECISION, INTENT(IN OUT)         :: plocal(nparay)
INTEGER, INTENT(IN)                      :: nparay


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

CALL mpi_allgather(elemnt,nelmnt,mpi_double_precision,  &
                   plocal,nelmnt,mpi_double_precision,  &
                   mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_gthr
