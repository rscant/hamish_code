SUBROUTINE trebal(ninddr,nrstat,ncocel,ntrefn,nsphys)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! TREBAL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 27-JUL-2008:  CREATED
! 15-NOV-2020:  RSC CHECK (DE)REFINEMENT LIMITS
! 12-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 22-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! BALANCES THE OCTREE
! BY ENSURING THAT CELL-TO-CELL TRANSITIONS ARE h-2h AT MOST

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
INTEGER :: nloops
PARAMETER(nloops = 10)


! ARGUMENTS
! =========
INTEGER, INTENT(OUT)             :: ninddr(nsphys) ! USED AS WORKSPACE ONLY
INTEGER, INTENT(IN OUT)          :: nrstat(nsphys),ncocel(nsphys)
INTEGER(KIND=int64), INTENT(OUT) :: ntrefn(nsphys) ! USED AS WORKSPACE ONLY
INTEGER, INTENT(IN)              :: nsphys


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: ntrmot(nsizmx)
INTEGER :: ntrcel(nsizmx)
INTEGER :: ntrlvl(nsizmx)
INTEGER(KIND=int64) :: mcrun,mcnxt,mcper
INTEGER :: mploc(ncmpmx),mpnxt(ncmpmx)
INTEGER :: incode,kcell,lcell,jface,jdirn
INTEGER :: jlevel,klevel,llevel,levdif,iglobc
INTEGER :: ircell,nrmcel
INTEGER :: icrefn,ncrefn,ngrefn
INTEGER :: iloops
CHARACTER (LEN=1) :: cfound,cfperi
LOGICAL :: flnind


! BEGIN
! =====

! =============================================================================

! LOOP UNTIL ALL TRANSITIONS GREATER THAN h-2h HAVE BEEN REMOVED
! ----
iloops = 1

DO WHILE (iloops < nloops)

! =============================================================================

! REBUILD THE GLOBAL OCTREE
  CALL mcrtrv(mcrun,nmcode,nsizmx,nncode)
  CALL ptable(mcrun)
  CALL retree
  CALL releaf

! INITIALISE REFINEMENT COUNTER
  icrefn = 0

! INITIALISE REMOTE CELL COUNTER
  ircell = 0

! =============================================================================

! FIND THE NEIGHBOURS
! -------------------

! RUN THROUGH ALL M-CODES
  DO incode = 1,nncode

!   ---------------------------------------------------------------------------

!   FETCH THE M-CODE
    CALL mcrtrv(mcrun,nmcode,nsizmx,incode)

!   BACK OFF THE LEVEL BY ONE
    CALL mclowr(mcrun)

!   EXTRACT THE LEVEL
    CALL mcglvl(mcrun,jlevel)

!   GET THE INTEGER COORDINATES
    CALL mccxyz(mcrun,jlevel,mploc(1),mploc(2),mploc(3))

!   ---------------------------------------------------------------------------

!   RUN THROUGH ALL NEIGHBOURS
    DO jface = 1,nface

!     INCREMENT THE CELL COORDINATES AND ASSEMBLE THE NEIGHBOUR M-CODE
      mpnxt(1) = mploc(1) + matinc(1,jface)
      mpnxt(2) = mploc(2) + matinc(2,jface)
      mpnxt(3) = mploc(3) + matinc(3,jface)

!     NEIGHBOUR CELL COORDINATE IN-OUT TEST
      jdirn = mdirn(jface)
      flnind = (mpnxt(jdirn) >= mpmin(jdirn,jlevel))
      flnind = flnind.AND.(mpnxt(jdirn) <= mpmax(jdirn,jlevel))

      IF(flnind)THEN

!       =======================================================================

!       NEIGHBOUR IS INSIDE THE DOMAIN
!       ------------------------------
!       ASSEMBLE THE NEIGHBOUR M-CODE
        CALL mcxyzc(mcnxt,jlevel,mpnxt(1),mpnxt(2),mpnxt(3))

!       SEARCH FOR THE NEIGHBOUR
        CALL ocfind(nochld,cocode,noctmx,mcnxt,klevel,kcell,cfound)

!       CHECK FINDINGS
        IF(cfound == chtwig)THEN

!         ---------------------------------------------------------------------

!         NEIGHBOUR IS LOCAL
!         ------------------

!         CHECK DIFFERENCE OF LEVEL
          levdif = jlevel - klevel
          IF(levdif > 0)THEN

!           h-2h(+) TRANSITION
!           NEIGHBOUR IS MORE THAN ONE LEVEL LESS REFINED
!           MARK NEIGHBOUR FOR REFINEMENT
            icrefn = icrefn + 1
            CALL mctlvl(mcnxt,klevel)
            CALL mcstor(mcnxt,ntrefn,nsizmx,icrefn)
            ntrcel(icrefn) = kcell

          END IF

!         ---------------------------------------------------------------------

        ELSE IF(cfound == chnrml)THEN

!         ---------------------------------------------------------------------

!         NEIGHBOUR IS NOT FOUND
!         ----------------------
!         AT LEVEL OF LOCAL CELL OR LOWER

!         2h-h(-) TRANSITION
!         ASSUME NEIGHBOUR IS MORE REFINED - TAKE NO ACTION
          CONTINUE

!         ---------------------------------------------------------------------

        ELSE IF(cfound == chparl)THEN

!         ---------------------------------------------------------------------

!         NEIGHBOUR IS REMOTE
!         -------------------

!         INCREMENT THE REMOTE CELL COUNTER
          ircell = ircell + 1

!         STORE THE REMOTE M-CODE
!          CALL MCTLVL(MCNXT,KLEVEL)
          CALL mcstor(mcnxt,ntrmot,nsizmx,ircell)

!         STORE THE LOCAL CELL LEVEL
          ntrlvl(ircell) = jlevel

!         ---------------------------------------------------------------------

        ELSE

!         ---------------------------------------------------------------------

!         ERROR CONDITION - interior cell not found
!         ---------------
          CALL erhand('TREBAL','interior cell not found.',4)

!         ---------------------------------------------------------------------

        END IF
!       CHECK FINDINGS

!       =======================================================================

      ELSE

!       =======================================================================

!       NEIGHBOUR IS OUTSIDE THE DOMAIN
!       -------------------------------
!       LOCAL CELL IS ON THE OUTER BOUNDARY

!       GET THE OUTER BC ATTRIBUTE FOR THIS FACE
        iglobc = nglobc(jface)

!       CHECK THE OUTER BC ATTRIBUTE
        IF(iglobc == nsperi)THEN

!         ---------------------------------------------------------------------

!         SPECIAL CASE OF PERIODIC BC
!         ---------------------------
!         ASSEMBLE PERIODIC CELL M-CODE
!         USING MIN/MAX COORDINATES FOR THIS COMPONENT AT THIS LEVEL
          mpnxt(jdirn) = mpmin(jdirn,jlevel)
          IF(flhand(jface))mpnxt(jdirn) = mpmax(jdirn,jlevel)
          CALL mcxyzc(mcper,jlevel,mpnxt(1),mpnxt(2),mpnxt(3))

!         SEARCH FOR THE PERIODIC CELL
          CALL ocfind(nochld,cocode,noctmx, mcper,llevel,lcell,cfperi)

!         CHECK FINDINGS ON PERIODIC CELL
          IF(cfperi == chtwig)THEN

!           -------------------------------------------------------------------

!           PERIODIC CELL IS LOCAL
!           ----------------------
!           CHECK DIFFERENCE OF LEVEL
            levdif = jlevel - llevel
            IF(levdif > 0)THEN

!             h-2h(+) TRANSITION
!             PERIODIC CELL IS MORE THAN ONE LEVEL LESS REFINED
!             MARK PERIODIC CELL FOR REFINEMENT
              icrefn = icrefn + 1
              CALL mctlvl(mcper,llevel)
              CALL mcstor(mcper,ntrefn,nsizmx,icrefn)
              ntrcel(icrefn) = lcell

            END IF

!           -------------------------------------------------------------------

          ELSE IF(cfperi == chparl)THEN

!           -------------------------------------------------------------------

!           PERIODIC CELL IS REMOTE
!           -----------------------
!           INCREMENT THE REMOTE CELL COUNTER
            ircell = ircell + 1

!           STORE THE REMOTE M-CODE
            CALL mcstor(mcper,ntrmot,nsizmx,ircell)

!           STORE THE LOCAL CELL LEVEL
            ntrlvl(ircell) = jlevel

!           -------------------------------------------------------------------

          ELSE IF(cfperi == chnrml)THEN

!           -------------------------------------------------------------------

!           PERIODIC CELL NOT FOUND
!           -----------------------
!           AT LEVEL OF LOCAL CELL OR LOWER

!           2h-h(-) TRANSITION
!           ASSUME NEIGHBOUR IS MORE REFINED - TAKE NO ACTION
            CONTINUE

!           -------------------------------------------------------------------

          ELSE

!           -------------------------------------------------------------------

!           ERROR CONDITION - periodic cell not found
!           -----------------------
            CALL erhand('TREBAL','periodic cell not found.',4)

!           -------------------------------------------------------------------

          END IF
!         END OF CHECK FINDINGS ON PERIODIC CELL

!         ---------------------------------------------------------------------

        ELSE

!         ---------------------------------------------------------------------

!         NON-PERIODIC BC
!         ---------------
!         NO ACTION REQUIRED
          CONTINUE

!         ---------------------------------------------------------------------

        END IF
!       END OF CHECK OUTER BC ATTRIBUTE

!       =======================================================================

      END IF
!     END OF NEIGHBOUR CELL COORDINATE IN-OUT TEST

!     =========================================================================

    END DO
!   END OF RUN THROUGH ALL NEIGHBOURS

!   ===========================================================================

  END DO
! END OF RUN THROUGH ALL CELLS

! =============================================================================

! NUMBER OF LOCAL CELLS TO REFINE
  ncrefn = icrefn

! ESTIMATED GLOBAL MAX NUMBER OF CELLS TO REFINE
  ngrefn = ncrefn

! NUMBER OF REMOTE CELLS TO REFINE
  nrmcel = ircell

! CHECK CELL COUNTS
! RSC CHECK (DE)REFINEMENT LIMITS
  IF(ncrefn > nsizmx)CALL erhand('TREBAL','too many cells to refine.',3)
  IF(nrmcel > nsizmx)CALL erhand('TREBAL','too many remote cells to refine.',3)
  icrefn = nncode + (ncrefn+nrmcel)*nofset
  IF(icrefn > nsizmx)  &
    CALL erhand('TREBAL','too many cells needed after refinement.',3)

! =============================================================================

! CHECK THE REMOTE CELLS
! ----------------------

! SORT THE REMOTE CELL LIST
  CALL sortem(ntrmot,ntrlvl,nsizmx,nrmcel)

! REMOVE DUPLICATES FROM THE REMOTE CELL LIST
  CALL remdup(ntrmot,ntrlvl,nsizmx,nrmcel)

! EXCHANGE REMOTE CELL DATA
  CALL partre(ntrmot,ntrlvl,nrmcel,ntrefn,ntrcel,nsphys,ncrefn,ngrefn)

! ==============================================================================

! CHECK FOR REMAINING REFINEMENT ACTIONS
! --------------------------------------
  IF(ngrefn == 0)EXIT

! SORT THE REFINEMENT LIST
  CALL sortem(ntrefn,ntrcel,nsizmx,ncrefn)

! REMOVE DUPLICATES FROM THE REFINEMENT LIST
  CALL remdup(ntrefn,ntrcel,nsizmx,ncrefn)

! CARRY OUT REFINEMENT ACTIONS
  CALL refact(ntrcel,nrstat,ncocel,ntrefn,nsphys,ncrefn)

! GARBAGE COLLECTION FOLLOWING REFINEMENT
  CALL refgrc(ninddr,nrstat,ncocel,nsphys)

  iloops = iloops + 1
  
END DO

! =============================================================================

! REBUILD THE GLOBAL OCTREE
CALL mcrtrv(mcrun,nmcode,nsizmx,nncode)
CALL ptable(mcrun)
CALL retree
CALL releaf

! =============================================================================


RETURN
END SUBROUTINE trebal
