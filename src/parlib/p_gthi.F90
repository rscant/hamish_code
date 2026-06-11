SUBROUTINE p_gthi(nelmnt,nelsiz,nplocl,nparay)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_GTHI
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
INTEGER, INTENT(IN OUT)                  :: nelmnt(nelsiz)
INTEGER, INTENT(IN)                      :: nelsiz
INTEGER, INTENT(IN OUT)                  :: nplocl(nparay)
INTEGER, INTENT(IN)                      :: nparay


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

CALL mpi_allgather(nelmnt,nelsiz,mpi_integer,  &
                   nplocl,nelsiz,mpi_integer,  &
                   mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_gthi
