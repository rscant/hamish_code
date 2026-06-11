SUBROUTINE partre(ntrmot,ntrlvl,nrmcel,ntrefn,ntrcel,nsphys,ncrefn,ngrefn)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! PARTRE
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 31-DEC-2008:  CREATED
! 12-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 23-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! EXCHANGES TREE DATA BETWEEN PROCESSORS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN OUT) :: ntrmot(nsphys)
INTEGER, INTENT(IN OUT)             :: ntrlvl(nsphys)
INTEGER, INTENT(IN)                 :: nrmcel
INTEGER(KIND=int64), INTENT(IN OUT) :: ntrefn(nsphys)
INTEGER, INTENT(IN OUT)             :: ntrcel(nsphys)
INTEGER, INTENT(IN)                 :: nsphys
INTEGER, INTENT(IN OUT)             :: ncrefn,ngrefn


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: nrrmot(nsizmx)
INTEGER :: nrrlvl(nsizmx)
INTEGER(KIND=int64) :: mcrun,mcnxt
INTEGER :: nmsend(npromx),nmrecv(npromx)
INTEGER :: ndsend(npromx),ndrecv(npromx)
INTEGER :: kcell,incode,ircell,icrefn
INTEGER :: jlevel,klevel,levdif
INTEGER :: jproc,jprop1,nmcomp
CHARACTER (LEN=1) :: cfound


! BEGIN
! =====

! =============================================================================

! PARTITION THE LIST OF REMOTE CELLS
! USING THE PARTITION INTERVAL TABLE
DO jprop1 = 1, nproc
  n2send(jprop1) = 0
  n2recv(jprop1) = 0
END DO

jproc = 0
jprop1 = 1
CALL mcrtbl(mcnxt,ntable,npromx,jproc)
CALL mcglvl(mcnxt,klevel)

DO ircell = 1,nrmcel

  CALL mcrtrv(mcrun,ntrmot,nsizmx,ircell)
  DO
    CALL mccoml(mcrun,mcnxt,klevel,nmcomp)
    IF(nmcomp <= 0)EXIT
    jproc = jprop1
    jprop1 = jprop1 + 1
    CALL mcrtbl(mcnxt,ntable,npromx,jproc)
    CALL mcglvl(mcnxt,klevel)
  END DO
  n2send(jprop1) = n2send(jprop1) + 1

END DO

! -----------------------------------------------------------------------------

! EXCHANGE NUMBERS OF CELLS
CALL p_atoi(n2send,npromx,1,n2recv,npromx,1)

! TOTAL NUMBER OF CELLS TO RECEIVE
nrrcel = 0
DO jprop1 = 1,nproc
  nrrcel = nrrcel + n2recv(jprop1)
END DO

! -----------------------------------------------------------------------------

! SET UP EXCHANGE OF M-CODES
nmsend(1) = n2send(1)
nmrecv(1) = n2recv(1)
ncsend(1) = 0
ncrecv(1) = 0
ndsend(1) = 0
ndrecv(1) = 0
DO jprop1 = 2,nproc
  jproc = jprop1 - 1
  nmsend(jprop1) = n2send(jprop1)
  nmrecv(jprop1) = n2recv(jprop1)
  ncsend(jprop1) = ncsend(jproc) + n2send(jproc)
  ncrecv(jprop1) = ncrecv(jproc) + n2recv(jproc)
  ndsend(jprop1) = ndsend(jproc) + nmsend(jproc)
  ndrecv(jprop1) = ndrecv(jproc) + nmrecv(jproc)
END DO

! -----------------------------------------------------------------------------

! EXCHANGE M-CODES
CALL p_a2mv(ntrmot,nsizmx,nmsend,ndsend,nrrmot,nsizmx,nmrecv,ndrecv,nproc)

! -----------------------------------------------------------------------------

! EXCHANGE LEVELS
CALL p_a2iv(ntrlvl,nsizmx,n2send,ncsend,nrrlvl,nsizmx,n2recv,ncrecv,nproc)

! -----------------------------------------------------------------------------

! INITIALISE REFINEMENT COUNTER
icrefn = ncrefn

! RUN THROUGH ALL RECEIVED M-CODES
DO incode = 1,nrrcel

! FETCH THE M-CODE
  CALL mcrtrv(mcnxt,nrrmot,nsizmx,incode)

! FETCH THE LEVEL FOR COMPARISON
  jlevel = nrrlvl(incode)

! SEARCH FOR THE CORRESPONDING CELL
  CALL ocfind(nochld,cocode,noctmx,mcnxt,klevel,kcell,cfound)

! CHECK FINDINGS
  IF(cfound == chtwig)THEN

!   ---------------------------------------------------------------------------

!   CELL IS LOCAL
!   -------------

!   CHECK DIFFERENCE OF LEVEL
    levdif = jlevel - klevel
    IF(levdif > 0)THEN

!     NEIGHBOUR IS MORE THAN ONE LEVEL LESS REFINED
!     MARK NEIGHBOUR FOR REFINEMENT
      icrefn = icrefn + 1
      CALL mctlvl(mcnxt,klevel)
      CALL mcstor(mcnxt,ntrefn,nsizmx,icrefn)
      ntrcel(icrefn) = kcell

    END IF

!   ---------------------------------------------------------------------------

  ELSE IF(cfound == chnrml)THEN

!   ---------------------------------------------------------------------------

!   NEIGHBOUR IS NOT FOUND
!   ----------------------
!   AT LEVEL OF LOCAL CELL OR LOWER

!   2h-h(-) TRANSITION
!   ASSUME NEIGHBOUR IS MORE REFINED - TAKE NO ACTION
    CONTINUE

!   ---------------------------------------------------------------------------

  ELSE

!   ---------------------------------------------------------------------------

!   ERROR CONDITION - received cell not found
    CALL erhand('PARTRE','received cell not found.',4)

!   ---------------------------------------------------------------------------

  END IF
! END OF CHECK FINDINGS

! -----------------------------------------------------------------------------

END DO
! END OF RUN THROUGH RECEIVED M-CODES

! =============================================================================

! TOTAL NUMBER OF CELLS TO REFINE
ncrefn = icrefn

! CHECK MAX NUMBER OF CELLS STILL TO REFINE ON ANY PROCESSOR
CALL p_gmxi(ncrefn,ngrefn)

! =============================================================================


RETURN
END SUBROUTINE partre
