SUBROUTINE stnsst(nxcode,nxcell,ncentc,nrcfac,nhchld,chcode,  &
                  nextra,nclist,nclnum)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNSST
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-NOV-2022: CREATED
! 15-AUG-2024: RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! STENCIL CONNECTIVITY FOR POLYNOMIAL RECONSTRUCTION
! COMPLETES THE STENCILS USING HALO CELLS
! SCAN FOR SIZES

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

! =============================================================================

! ARGUMENTS
! ---------
! nxcode(nremax) : list of requested remote cell M-codes
!                  for the current layer
! nxcell : number of requested remote cells for the current layer
! ncentc(nsizmx) : central cell index for every halo cell
! nrcfac(nsizmx) : list of face codes for requested remote cells
! nhchld(0:7,0:noctmx) : child array for the halo-so-far octree
! chcode(0:7,0:noctmx) : branch code array for the halo-so-far octree
! nextra(nsizmx) : number of cells in the previous layer
! nclist(nsizmx) : number of cells in the previous layer
! nclnum : number of cells in the previous layer

! =============================================================================


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN) :: nxcode(nsizmx)
INTEGER, INTENT(IN)             :: nxcell
INTEGER, INTENT(IN)             :: ncentc(nsizmx)
INTEGER, INTENT(IN)             :: nrcfac(nsizmx)
INTEGER, INTENT(IN)             :: nhchld(0:7,0:noctmx)
CHARACTER (LEN=1), INTENT(IN)   :: chcode(0:7,0:noctmx)
INTEGER, INTENT(OUT)            :: nextra(nsizmx)
INTEGER, INTENT(OUT)            :: nclist(nsizmx)
INTEGER, INTENT(OUT)            :: nclnum


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun,mctmp
INTEGER :: jcentc,jcface,jrcell,jrface
INTEGER :: jlevel,klevel,klevlx,jrcloc
INTEGER :: iofset,mocthi
CHARACTER (LEN=1) :: cfound


! BEGIN
! =====

! =============================================================================

! SEARCH THE ACTUAL LAYER-HALO M-CODE LIST
! ----------------------------------------
! USING THE ORIGINAL LIST OF REMOTE M-CODES IN THE REQUIREMENT LIST
! TO COMPLETE THE STENCILS
! SCAN FOR SIZE ONLY

! INITIALISE STENCIL EXTRA CELL COUNTER ARRAY
nextra = 0

! REMOVE DUPLICATES
nclist = ncentc
nclnum = nxcell
CALL remdin(nclist,nsizmx,nclnum)

! RUN THROUGH THE ORIGINAL LIST OF M-CODES IN THE REQUIREMENT LIST
DO jrcell = 1, nxcell

! CENTRAL CELL
  jcentc = ncentc(jrcell)

! FACE CODE
  jcface = nrcfac(jrcell)/nsbase

! OPPOSITE FACE CODE
  jrface = mapopp(jcface)

! FETCH THE M-CODE
  CALL mcrtrv(mcrun,nxcode,nsizmx,jrcell)

! FIND THE REQUIRED LEVEL
  CALL mcglvl(mcrun,jlevel)

! SEARCH FOR THIS M-CODE IN THE LAYER-HALO OCTREE
  CALL ocfind(nhchld,chcode,noctmx,mcrun,klevel,jrcloc,cfound)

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
!     SIZE ONLY
      nextra(jcentc) = nextra(jcentc) + 1

!     -------------------------------------------------------------------------

    ELSE IF(klevel == jlevel-1)THEN

!     -------------------------------------------------------------------------
!     h-2h TRANSITION
!     ---------------

!     ADD CELL TO STENCIL AND PREVIOUS LAYER
!     SIZE ONLY
      nextra(jcentc) = nextra(jcentc) + 1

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

!       ADD CELL TO STENCIL AND PREVIOUS LAYER
!       SIZE ONLY
        nextra(jcentc) = nextra(jcentc) + 1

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


RETURN
END SUBROUTINE stnsst
