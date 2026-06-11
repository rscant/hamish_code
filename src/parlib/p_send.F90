SUBROUTINE p_send(plocal,nparay,ncount,idproc,itag)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_SEND
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 13-APR-1997:  CREATED
! 11-MAY-2003:  RSC MODIFIED FOR SENGA2
! 19-JUL-2008:  RSC UPDATED FOR HAMISH

! DESCRIPTION
! -----------
! PARALLEL SEND ROUTINE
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

DOUBLE PRECISION, INTENT(IN)             :: plocal(nparay)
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

CALL mpi_ssend(plocal,ncount,mpi_double_precision,  &
               idproc,itag,mpi_comm_world,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_send
