SUBROUTINE p_rcvi(nlocal,nparay,idproc,itag)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_RCVI
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 13-APR-1997:  CREATED
! 11-MAY-2003:  RSC MODIFIED FOR SENGA2
! 03-JAN-2007:  RSC WORKAROUND FOR LAM 7.1.1 ON SUSE
! 04-JAN-2007:  RSC REVISE PARALLEL RECEIVES ON SUSE
! 19-JUL-2008:  RSC UPDATED FOR HAMISH
! 19-JUL-2008:  RSC FOR INTEGERS
! 16-NOV-2008:  RSC ELIMINATE GET_COUNT

! DESCRIPTION
! -----------
! PARALLEL RECEIVE ROUTINE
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
INTEGER, INTENT(IN OUT)                  :: nlocal(nparay)
INTEGER, INTENT(IN)                      :: nparay
INTEGER, INTENT(IN OUT)                  :: idproc
INTEGER, INTENT(IN)                      :: itag


! LOCAL DATA
! ==========
INTEGER :: istat(mpi_status_size)
INTEGER :: ierror


! BEGIN
! =====

! =============================================================================

CALL mpi_recv(nlocal,nparay,mpi_integer,  &
              idproc,itag,mpi_comm_world,istat,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_rcvi
