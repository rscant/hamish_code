SUBROUTINE parcel(nacode,lrrloc)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! PARCEL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 27-JUL-2008:  CREATED
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 23-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! EXCHANGES HALO CELL DATA BETWEEN PROCESSORS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN OUT) :: nacode(nsizmx)
INTEGER, INTENT(IN OUT)             :: lrrloc(nsizmx)


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: narecv(nsizmx)
INTEGER(KIND=int64) :: mcrun,mcnxt
INTEGER :: nmsend(npromx),nmrecv(npromx)
INTEGER :: ndsend(npromx),ndrecv(npromx)
INTEGER :: nxsend
INTEGER :: jrcell,jrlevl,jrlist,krcell,krlevl
INTEGER :: jproc,jprop1,nmcomp,jrproc
CHARACTER (LEN=1) :: cfound

! =============================================================================

! Arguments:
! nacode : contains the M-code of each requested cell
! lrrloc : local-cell indirection list: contains the cell ID numbers on the
!          local processor for all the cells requested by other processors

! Global data:
! nrrcel : total number of local cells requested by other processors
! nrcell : total number of halo cells requested from other processors
! n2send : number of cells requested from each processor
! n2recv : number of cells requested by each processor
! ncsend : cumulative total of cells requested from each processor
! ncrecv : cumulative total of cells requested by each processor
! ntable : partition interval table
! npromx : max number of processors

! =============================================================================


! BEGIN
! =====

! =============================================================================

! GET THE ATTRIBUTES OF THE REMOTE CELLS
! --------------------------------------

! PARTITION THE LIST OF REMOTE CELLS
DO jprop1 = 1, nproc
  n2send(jprop1) = 0
  n2recv(jprop1) = 0
END DO

jproc = 0
jprop1 = 1
CALL mcrtbl(mcnxt,ntable,npromx,jproc)
CALL mcglvl(mcnxt,krlevl)

DO jrcell = 1,nrcell

  CALL mcrtrv(mcrun,nacode,nsizmx,jrcell)
  DO
    CALL mccoml(mcrun,mcnxt,krlevl,nmcomp)
    IF(nmcomp <= 0)EXIT
    jproc = jprop1
    jprop1 = jprop1 + 1
    CALL mcrtbl(mcnxt,ntable,npromx,jproc)
    CALL mcglvl(mcnxt,krlevl)
  END DO
  n2send(jprop1) = n2send(jprop1) + 1

END DO

! -----------------------------------------------------------------------------

! EXCHANGE NUMBERS OF CELLS
CALL p_atoi(n2send,npromx,1,n2recv,npromx,1)

! TOTAL NUMBER OF LOCAL CELLS REQUESTED
nrrcel = 0
DO jprop1 = 1,nproc
  nrrcel = nrrcel + n2recv(jprop1)
END DO

! -----------------------------------------------------------------------------

! EXCHANGE M-CODES
nmsend(1) = n2send(1)
nmrecv(1) = n2recv(1)
ndsend(1) = 0
ndrecv(1) = 0
DO jprop1 = 2,nproc
  jproc = jprop1 - 1
  nmsend(jprop1) = n2send(jprop1)
  nmrecv(jprop1) = n2recv(jprop1)
  ndsend(jprop1) = ndsend(jproc) + nmsend(jproc)
  ndrecv(jprop1) = ndrecv(jproc) + nmrecv(jproc)
END DO

CALL p_a2mv(nacode,nsizmx,nmsend,ndsend,narecv,nsizmx,nmrecv,ndrecv,nproc)

! -----------------------------------------------------------------------------

! INITIALISE PROCESSOR NUMBER FOR EACH RECEIVED CELL
jprop1 = 1
jrproc = n2recv(1)

! INITIALISE COUNTER FOR EXTRA HALO CELL LIST
jrlist = 0

! RUN THROUGH ALL RECEIVED M-CODES
DO jrcell = 1, nrrcel

! GET PROCESSOR NUMBER FOR EACH RECEIVED CELL
  DO WHILE (jrcell > jrproc)
    jprop1 = jprop1 + 1
    jrproc = jrproc + n2recv(jprop1)
  END DO

! FETCH THE M-CODE
  CALL mcrtrv(mcrun,narecv,nsizmx,jrcell)

! GET THE LEVEL
  CALL mcglvl(mcrun,jrlevl)

! SEARCH FOR THE CORRESPONDING CELL
  CALL ocfind(nochld,cocode,noctmx,mcrun,krlevl,krcell,cfound)

! CHECK FINDINGS
  IF(cfound == chtwig)THEN

!   ---------------------------------------------------------------------------

!   CELL IS LOCAL
!   -------------
!   CHECK THE LEVEL
    IF(krlevl == jrlevl)THEN

!     CLEAN FACE
!     ----------
!     SAVE THE CELL ID
      jrlist = jrlist + 1
      lrrloc(jrlist) = krcell

    ELSE

!     ERROR CONDITION - received neighbour cell not found'
!     ---------------
      CALL erhand('PARCEL','received neighbour cell not found.',4)

    END IF

!   ---------------------------------------------------------------------------

  ELSE

!   ---------------------------------------------------------------------------

!   ERROR CONDITION - received cell not found
!   ---------------
    CALL erhand('PARCEL','received cell not found.',4)

!   ---------------------------------------------------------------------------

  END IF
! END OF CHECK FINDINGS

! -----------------------------------------------------------------------------

END DO
! END OF RUN THROUGH ALL RECEIVED M-CODES

! =============================================================================

! NOTE THAT FOR PARALLEL TRANSFER OF STENCIL DATA
! LOCAL CELL DATA IS *SENT*
! HALO CELL DATA IS *RECEIVED*

! UPDATE PARALLEL TRANSFER PARTITION ARRAYS
nxsend = n2send(1)
n2send(1) = n2recv(1)
n2recv(1) = nxsend
ncsend(1) = 0
ncrecv(1) = 0
DO jprop1 = 2, nproc
  nxsend = n2send(jprop1)
  n2send(jprop1) = n2recv(jprop1)
  n2recv(jprop1) = nxsend
  jproc = jprop1 - 1
  ncsend(jprop1) = ncsend(jproc) + n2send(jproc)
  ncrecv(jprop1) = ncrecv(jproc) + n2recv(jproc)
END DO

! =============================================================================


RETURN
END SUBROUTINE parcel
