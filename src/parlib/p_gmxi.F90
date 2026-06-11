SUBROUTINE p_gmxi(nelmnt,nanswr)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_GMXI
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 17-AUG-2008:  CREATED

! DESCRIPTION
! -----------
! FINDS THE MAX OF DATA FROM ALL PROCESSORS
! AND DISTRIBUTES THE ANSWER TO ALL PROCESSORS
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
INTEGER, INTENT(IN OUT)                  :: nelmnt
INTEGER, INTENT(IN OUT)                  :: nanswr


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

CALL mpi_allreduce(nelmnt,nanswr,1,mpi_integer, mpi_max,mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_gmxi
