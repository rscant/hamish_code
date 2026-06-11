SUBROUTINE stncst(ilayer,nxcode,nxcell,ncentc,nrcfac,nlaylo,  &
                  nhchld,chcode,  &
                  stnloc,nostmp,layloc,nolayr,  &
                  lxdoor,lscode,lrnloc,lrnfac,lrncod)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNCST
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-NOV-2022: CREATED
! 11-JUL-2024: RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024: RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! STENCIL CONNECTIVITY FOR POLYNOMIAL RECONSTRUCTION
! COMPLETES THE STENCILS USING HALO CELLS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! =============================================================================

! GLOBAL PARAMETERS
! -----------------
! nsizmx : max number of cells on this processor
! nfacmx : max number of faces per cell
! ncstmx : max number of cells in the central stencil
! nclean,n2htoh,nhto2h,nbcond : cell face codes
! nsbase : cell face code base index
! chtwig,chnrml : octree branch codes

! =============================================================================

! GLOBAL DATA
! -----------
! input only
! nfsub : number of sub-faces on each cell face
! mapopp(nfacmx) : map of opposite faces within a cell
! mcqtbl(0:7,nfacmx) : face neighbour quartet table
! mcftbl(4,nfacmx) : face neighbour octant table

! output only
! nrncel : number of face neighbour halo cells

! =============================================================================

! LOCAL PARAMETERS GLOBALLY DEFINED
! ----------------
! NLAYMX max number of cells in each temporary stencil layer
! NHCTMX max size of the halo-so-far octree

! =============================================================================

! ARGUMENTS
! ---------
! ilayer : index number of the the current layer
! nxcode(nsizmx) : list of requested remote cell M-codes
!                  for the current layer
! nxcell : number of requested remote cells for the current layer
! ncentc(nsizmx) : central cell index for every halo cell
! nrcfac(nsizmx) : list of face codes for requested remote cells
! nlaylo(nsizmx) : halo-layer ID for every cell
! nhchld(0:7,nhctmx) : child array for the halo-so-far octree
! chcode(0:7,nhctmx) : branch code array for the halo-so-far octree
! stnloc(nsizmx) : pointer array for list of cells in every temporary stencil
! nostmp(nsizmx) : number of cells in every temporary stencil
! layloc(nsizmx) : pointer array for list of cells in the previous layer
!                  of every temporary stencil
! nolayr(nsizmx) : number of cells in the previous layer
! lxdoor(nfacmx,nsizmx) : list of face neighbours for every cell
! lscode(nsizmx) : list of face neighbour codes for every cell
! lrnloc(nsizmx) : face neighbour halo cell list
! lrnfac(nsizmx) : face neighbour halo face index list
! lrncod(nsizmx) : face neighbour halo cell status code

! =============================================================================


! ARGUMENTS
! =========
INTEGER, INTENT(IN)             :: ilayer
INTEGER(KIND=int64), INTENT(IN) :: nxcode(nsizmx)
INTEGER, INTENT(IN)             :: nxcell
INTEGER, INTENT(IN)             :: ncentc(nsizmx)
INTEGER, INTENT(IN)             :: nrcfac(nsizmx)
INTEGER, INTENT(IN)             :: nlaylo(nsizmx)
INTEGER, INTENT(IN)             :: nhchld(0:7,0:noctmx)
CHARACTER (LEN=1), INTENT(IN)   :: chcode(0:7,0:noctmx)
TYPE(stntyp), INTENT(IN OUT)    :: stnloc(nsizmx)
INTEGER, INTENT(IN OUT)         :: nostmp(nsizmx)
TYPE(stntyp), INTENT(IN OUT)    :: layloc(nsizmx)
INTEGER, INTENT(IN OUT)         :: nolayr(nsizmx)
INTEGER, INTENT(IN OUT)         :: lxdoor(nfacmx,nsizmx)
INTEGER, INTENT(IN OUT)         :: lscode(nsizmx)
INTEGER, INTENT(IN OUT)         :: lrnloc(nsizmx)
INTEGER, INTENT(IN OUT)         :: lrnfac(nsizmx)
INTEGER, INTENT(IN OUT)         :: lrncod(nsizmx)


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun,mctmp
INTEGER :: jcentc,jcface,jcstat,jrcell,jrncel,jrface,jquart
INTEGER :: jlevel,klevel,klevlx,jrcloc
INTEGER :: iofset,mocthi,nh2hcf
CHARACTER (LEN=1) :: cfound
LOGICAL :: flneqc,fladst,flfnlh,flncon


! BEGIN
! =====

! =============================================================================

! SEARCH THE ACTUAL LAYER-HALO M-CODE LIST
! ----------------------------------------
! USING THE ORIGINAL LIST OF REMOTE M-CODES IN THE REQUIREMENT LIST
! TO COMPLETE THE STENCILS

! FACE NEIGHBOUR HALO LIST COUNTER
jrncel = 0

! RUN THROUGH THE ORIGINAL LIST OF M-CODES IN THE REQUIREMENT LIST
DO jrcell = 1, nxcell

! CENTRAL CELL
  jcentc = ncentc(jrcell)

! FACE CODE
  jcface = nrcfac(jrcell)/nsbase

! FACE STATUS CODE
  jcstat = MOD(nrcfac(jrcell),nsbase)

! OPPOSITE FACE CODE
  jrface = mapopp(jcface)

! QUARTET ID
  jquart = 0

! FETCH THE M-CODE
  CALL mcrtrv(mcrun,nxcode,nsizmx,jrcell)

! FIND THE REQUIRED LEVEL
  CALL mcglvl(mcrun,jlevel)

! SEARCH FOR THIS M-CODE IN THE LAYER-HALO OCTREE
  CALL ocfind(nhchld,chcode,noctmx,mcrun,klevel,jrcloc,cfound)

! ACTION FLAGS
  flneqc = (jrcloc /= jcentc)
! ADD TO STENCIL AND PREVIOUS LAYER
  fladst = (jcstat /= nbcond)
! FIRST LAYER FACE NEIGHBOUR ACTIONS
  flfnlh = (ilayer == 1)
! NEAREST-NEIGHBOUR CONNECTIVITY
  flncon = ((ilayer == 2).AND.(nlaylo(jcentc) == 1))
  flncon = flncon.OR.flfnlh

! CHECK FINDINGS
  IF(cfound == chtwig)THEN

!   ---------------------------------------------------------------------------

!   M-CODE IS FOUND
!   ---------------
!   CHECK THE LEVEL
    IF(klevel == jlevel)THEN

!     -------------------------------------------------------------------------

!     CLEAN CELL
!     ----------

!     ADD CELL TO STENCIL AND PREVIOUS LAYER
      nostmp(jcentc) = nostmp(jcentc) + 1
      stnloc(jcentc) % stencl(nostmp(jcentc)) = jrcloc
      nolayr(jcentc) = nolayr(jcentc) + 1
      layloc(jcentc) % stencl(nolayr(jcentc)) = jrcloc

!     NEAREST-NEIGHBOUR CONNECTIVITY
      IF(flncon)THEN

!       CHECK CELL FACE STATUS
!       INCLUDE PERIODIC BC CELLS
        IF(jcstat <= 1)THEN

!         CLEAN CELL
          lxdoor(jcface,jcentc) = jrcloc
          lscode(jcentc) = lscode(jcentc) + nclean*nsbase**(jcface-1)

        ELSE IF(jcstat == n2htoh)THEN

!         h-2h TRANSITION
          CALL mcgocr(mcrun,mocthi)
          jquart = mcqtbl(mocthi,jrface)

!         LOWEST QUARTET MEMBER ONLY
          IF(jquart == 0)THEN
            lxdoor(jcface,jcentc) = jrcloc
            lscode(jcentc) = lscode(jcentc) + n2htoh*nsbase**(jcface-1)
          END IF

        ELSE

!         ERROR CONDITION
          CONTINUE

        END IF
!       CHECK CELL FACE STATUS

      END IF
!     NEAREST-NEIGHBOUR CONNECTIVITY

!     FIRST LAYER FACE NEIGHBOURS
      IF(flfnlh)THEN

!       ADD TO FACE NEIGHBOUR HALO LIST
        jrncel = jrncel + 1
        lrnloc(jrncel) = jrcloc
        lrnfac(jrncel) = jrface

!       CHECK CELL FACE STATUS
        IF(jcstat == 0)THEN

          lrncod(jrncel) = nclean

        ELSE IF(jcstat == n2htoh)THEN

          nh2hcf = nhto2h + jquart
          lrncod(jrncel) = nh2hcf

        ELSE

!         ERROR CONDITION
          CONTINUE

        END IF
!       CHECK CELL FACE STATUS

      END IF
!     FIRST LAYER FACE NEIGHBOURS

!     -------------------------------------------------------------------------

    ELSE IF(klevel == jlevel-1)THEN

!     -------------------------------------------------------------------------

!     h-2h TRANSITION
!     ---------------

!     QUARTET ID
      CALL mcgocr(mcrun,mocthi)
      jquart = mcqtbl(mocthi,jrface)

!     ADD CELL TO STENCIL AND PREVIOUS LAYER
      nostmp(jcentc) = nostmp(jcentc) + 1
      stnloc(jcentc) % stencl(nostmp(jcentc)) = jrcloc
      nolayr(jcentc) = nolayr(jcentc) + 1
      layloc(jcentc) % stencl(nolayr(jcentc)) = jrcloc

!     NEAREST-NEIGHBOUR CONNECTIVITY
      IF(flncon)THEN

        lxdoor(jcface,jcentc) = jrcloc
        nh2hcf = nhto2h + jquart
        lscode(jcentc) = lscode(jcentc) + nh2hcf*nsbase**(jcface-1)

      END IF
!     NEAREST-NEIGHBOUR CONNECTIVITY

!     FIRST LAYER FACE NEIGHBOURS
      IF(flfnlh)THEN

!       FACE NEIGHBOUR HALO LIST
        IF(lxdoor(jrface,jrcloc) == jrcloc)THEN
          jrncel = jrncel + 1
          lrnloc(jrncel) = jrcloc
          lrnfac(jrncel) = jrface
          lrncod(jrncel) = n2htoh
          lxdoor(jrface,jrcloc) = jcentc
        END IF

      END IF
!     FIRST LAYER FACE NEIGHBOURS

!     -------------------------------------------------------------------------
    END IF
!   CHECK THE LEVEL

!   -------------------------------------------------------------------------

  ELSE IF(cfound == chnrml)THEN

!   -------------------------------------------------------------------------

!   M-CODE IS NOT FOUND AT THIS LEVEL
!   ---------------------------------
!   2h-h TRANSITION

!   FIND ALL THE FACE-NEIGHBOUR h-CELLS
    DO iofset = 1, nfsub

      CALL mccopy(mcrun,mctmp)
      mocthi = mcftbl(iofset,jcface)
      CALL mchire(mctmp,mocthi)

!     SEARCH FOR EXTENDED M-CODE IN THE LAYER-HALO OCTREE
      CALL ocfind(nhchld,chcode,noctmx,mctmp,klevlx,jrcloc,cfound)

!     CHECK FINDINGS
      IF(cfound == chtwig)THEN

!       2h-h TRANSITION
!       ---------------

!       QUARTET ID
        jquart = mcqtbl(mocthi,jrface)

!       ADD CELL TO STENCIL AND PREVIOUS LAYER
        nostmp(jcentc) = nostmp(jcentc) + 1
        stnloc(jcentc) % stencl(nostmp(jcentc)) = jrcloc
        nolayr(jcentc) = nolayr(jcentc) + 1
        layloc(jcentc) % stencl(nolayr(jcentc)) = jrcloc

!       NEAREST-NEIGHBOUR CONNECTIVITY
        IF(flncon)THEN

!         LOWEST QUARTET MEMBER ONLY
          IF(jquart == 0)THEN
            lxdoor(jcface,jcentc) = jrcloc
            lscode(jcentc) = lscode(jcentc) + n2htoh*nsbase**(jcface-1)
          END IF
!         LOWEST QUARTET MEMBER ONLY

        END IF
!       NEAREST-NEIGHBOUR CONNECTIVITY

!       FIRST LAYER FACE NEIGHBOURS
        IF(flfnlh)THEN

!         FACE NEIGHBOUR HALO LIST
          jrncel = jrncel + 1
          lrnloc(jrncel) = jrcloc
          lrnfac(jrncel) = jrface
          nh2hcf = nhto2h + jquart
          lrncod(jrncel) = nh2hcf

        END IF
!       FIRST LAYER FACE NEIGHBOURS

      ELSE

!       ERROR CONDITION: h-CELL NOT FOUND
        CONTINUE

      END IF
!     CHECK FINDINGS

    END DO
!   FIND ALL THE FACE-NEIGHBOUR h-CELLS

!   ---------------------------------------------------------------------------
  ELSE

!   ---------------------------------------------------------------------------
!   ERROR CONDITION: h-CELL NOT FOUND
    CONTINUE

!   ---------------------------------------------------------------------------
  END IF
! CHECK FINDINGS

END DO
! RUN THROUGH THE ORIGINAL LIST OF M-CODES IN THE REQUIREMENT LIST

! =============================================================================

! UPDATE NUMBER OF FACE NEIGHBOUR HALO CELLS
nrncel = nrncel + jrncel

! =============================================================================


RETURN
END SUBROUTINE stncst
