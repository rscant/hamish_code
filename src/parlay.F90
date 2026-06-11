SUBROUTINE parlay(nxcode,nrccod,nxcell)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! PARLAY
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 10-SEP-2014:  CREATED
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 22-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! EXCHANGES STENCIL LAYER DATA BETWEEN PROCESSORS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN OUT) :: nxcode(nsizmx)
INTEGER, INTENT(IN OUT)             :: nrccod(nsizmx)
INTEGER, INTENT(IN)                 :: nxcell


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: nrrecv(nsizmx)
INTEGER :: nrrcod(nsizmx)
INTEGER(KIND=int64) :: mcrun,mcnxt
INTEGER :: nxsend(npromx),nxrecv(npromx)
INTEGER :: nmsend(npromx),nmrecv(npromx)
INTEGER :: ndsend(npromx),ndrecv(npromx)
INTEGER :: nbsend(npromx),nbrecv(npromx)
INTEGER :: jrcell,jrlevl,krcell,krlevl,kofset,klevlx,krcelx
INTEGER :: jproc,jprop1,nmcomp
INTEGER :: moctlo,nxrcel
CHARACTER (LEN=1) :: cfound,cfxtnd

! =============================================================================

! On entry:
! --------

! Arguments:
! nxcode : contains the M-code of each requested cell
! nrccod : contains the best-estimate status code for the requested cell
!          (zero on entry)
! nxcell : number of requested cells in this layer

! On exit:
! -------
! Arguments:
! nxcode : contains the M-code of each requested cell (unchanged)
! nrccod : contains the actual status code for the requested cell
! nxcell : number of requested cells in this layer (unchanged)

! =============================================================================


! BEGIN
! =====

! =============================================================================

! GET THE ATTRIBUTES OF THE REMOTE CELLS
! --------------------------------------

! PARTITION THE LIST OF REMOTE CELLS
DO jprop1 = 1, nproc
  nxsend(jprop1) = 0
  nxrecv(jprop1) = 0
END DO

jproc = 0
jprop1 = 1
CALL mcrtbl(mcnxt,ntable,npromx,jproc)
CALL mcglvl(mcnxt,krlevl)

DO jrcell = 1,nxcell

  CALL mcrtrv(mcrun,nxcode,nsizmx,jrcell)
  DO
    CALL mccoml(mcrun,mcnxt,krlevl,nmcomp)
    IF(nmcomp <= 0)EXIT
    jproc = jprop1
    jprop1 = jprop1 + 1
    CALL mcrtbl(mcnxt,ntable,npromx,jproc)
    CALL mcglvl(mcnxt,krlevl)
  END DO
  nxsend(jprop1) = nxsend(jprop1) + 1

END DO

! -----------------------------------------------------------------------------

! EXCHANGE NUMBERS OF CELLS
CALL p_atoi(nxsend,npromx,1,nxrecv,npromx,1)

! TOTAL NUMBER OF CELLS TO RECEIVE
nxrcel = 0
DO jprop1 = 1,nproc
  nxrcel = nxrcel + nxrecv(jprop1)
END DO

! -----------------------------------------------------------------------------

! UPDATE PARALLEL TRANSFER PARTITION ARRAYS
nmsend(1) = nxsend(1)
nmrecv(1) = nxrecv(1)
nbsend(1) = 0
nbrecv(1) = 0
ndsend(1) = 0
ndrecv(1) = 0
DO jprop1 = 2,nproc
  jproc = jprop1 - 1
  nmsend(jprop1) = nxsend(jprop1)
  nmrecv(jprop1) = nxrecv(jprop1)
  nbsend(jprop1) = nbsend(jproc) + nxsend(jproc)
  nbrecv(jprop1) = nbrecv(jproc) + nxrecv(jproc)
  ndsend(jprop1) = ndsend(jproc) + nmsend(jproc)
  ndrecv(jprop1) = ndrecv(jproc) + nmrecv(jproc)
END DO

! -----------------------------------------------------------------------------

! EXCHANGE M-CODES
CALL p_a2mv(nxcode,nsizmx,nmsend,ndsend,nrrecv,nsizmx,nmrecv,ndrecv,nproc)

! -----------------------------------------------------------------------------

! RUN THROUGH ALL RECEIVED M-CODES
DO jrcell = 1, nxrcel

! FETCH THE M-CODE
  CALL mcrtrv(mcrun,nrrecv,nsizmx,jrcell)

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
!     SAVE THE ATTRIBUTE
      nrrcod(jrcell) = nclean

    ELSE IF(krlevl == jrlevl-1)THEN

!     h-2h TRANSITION
!     ---------------
!     SAVE THE ATTRIBUTE
      nrrcod(jrcell) = nhto2h

    ELSE

!     ERROR CONDITION - received neighbour cell not found'
!     ---------------
      CALL erhand('PARLAY','received neighbour cell not found.',4)

    END IF

!   ---------------------------------------------------------------------------

  ELSE IF(cfound == chnrml)THEN

!   ---------------------------------------------------------------------------

!   CELL NOT FOUND AT EXPECTED LEVEL
!   --------------------------------
!   POSSIBLE 2h-h TRANSITION

!   RUN THROUGH THE NEIGHBOURING h-CELLS
    DO kofset = 1,nofset

!     EXTEND M-CODE
      CALL mccopy(mcrun,mcnxt)
      moctlo = kofset
      CALL mchire(mcnxt,moctlo)

!     SEARCH FOR THE EXTENDED M-CODE
      CALL ocfind(nochld,cocode,noctmx,mcnxt,klevlx,krcelx,cfxtnd)

!     CHECK FINDINGS
      IF(cfxtnd == chtwig)THEN

!       2h-h TRANSITION
!       ---------------
!       SAVE THE ATTRIBUTE
        IF(kofset == 1)nrrcod(jrcell) = n2htoh

      ELSE IF(cfxtnd == chnrml)THEN

!       RECURSIVE 2h-h TRANSITION
!       --------------------------
!       SAVE THE ATTRIBUTE
        IF(kofset == 1)nrrcod(jrcell) = n2htoh

      ELSE IF(cfxtnd == chparl)THEN

!       RECURSIVE 2h-h TRANSITION
!       --------------------------
!       SAVE THE ATTRIBUTE
        IF(kofset == 1)nrrcod(jrcell) = n2htoh

      ELSE

!       ERROR CONDITION - received 2h-h extended cell not found
!       ---------------
        CALL erhand('PARLAY', 'received 2h-h extended cell not found.',4)

      END IF
!     CHECK FINDINGS

    END DO
!   RUN THROUGH THE NEIGHBOURING h-CELLS

!   ---------------------------------------------------------------------------

  ELSE

!   ---------------------------------------------------------------------------

!   ERROR CONDITION - received cell not found
!   ---------------
    CALL erhand('PARLAY','received cell not found.',4)

!   ---------------------------------------------------------------------------

  END IF
! END OF CHECK FINDINGS

! -----------------------------------------------------------------------------

END DO
! END OF RUN THROUGH ALL RECEIVED M-CODES
! NOTE THAT NRRCOD NOW CONTAINS CELL STATUS CODES

! =============================================================================

! EXCHANGE CELL STATUS CODES
CALL p_a2iv(nrrcod,nsizmx,nxrecv,nbrecv,nrccod,nsizmx,nxsend,nbsend,nproc)

! =============================================================================


RETURN
END SUBROUTINE parlay
