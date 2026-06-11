SUBROUTINE p_gthm(nelmnt,nelsiz,nplocl,nparay)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_GTHM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 15-AUG-2024:  CREATED

! DESCRIPTION
! -----------
! GATHERS A SINGLE DATA ITEM FROM EACH PROCESSOR
! AND DISTRIBUTES THE RESULTING ARRAY TO ALL PROCESSORS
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
INTEGER(KIND=int64), INTENT(IN OUT) :: nelmnt(nelsiz)
INTEGER, INTENT(IN)                 :: nelsiz
INTEGER(KIND=int64), INTENT(IN OUT) :: nplocl(nparay)
INTEGER, INTENT(IN)                 :: nparay


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

CALL mpi_allgather(nelmnt,nelsiz,mpi_integer8,  &
                   nplocl,nelsiz,mpi_integer8,  &
                   mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_gthm
