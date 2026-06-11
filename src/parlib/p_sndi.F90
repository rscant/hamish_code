SUBROUTINE p_sndi(nlocal,nparay,ncount,idproc,itag)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_SNDI
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 13-APR-1997:  CREATED
! 11-MAY-2003:  RSC MODIFIED FOR SENGA2
! 16-JUL-2008:  RSC FOR INTEGERS SENGA2

! DESCRIPTION
! -----------
! PARALLEL SEND ROUTINE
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
INTEGER, INTENT(IN)                      :: nlocal(nparay)
INTEGER, INTENT(IN)                      :: nparay
INTEGER, INTENT(IN)                      :: ncount
INTEGER, INTENT(IN)                      :: idproc
INTEGER, INTENT(IN)                      :: itag


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

CALL mpi_ssend(nlocal,ncount,mpi_integer,idproc,itag,mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_sndi
