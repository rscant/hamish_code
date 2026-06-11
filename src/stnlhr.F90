SUBROUTINE stnlhr(nxcode,nrcfac,nxcell,nhchld,chcode,flinlh)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNLHR
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-NOV-2022:  CREATED
! 12-JUL-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! STENCIL CONNECTIVITY FOR POLYNOMIAL RECONSTRUCTION
! FINDS REQUIRED REMOTE M-CODES IN THE LAYER-HALO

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
! nfacmx : max number of faces per cell
! nsbase : cell face code base index
! chnrml,chtwig : octree branch codes

! =============================================================================

! GLOBAL DATA
! -----------
! input only
! nfsub : number of sub-faces on each cell face
! mcftbl(4,nfacmx) : face neighbour octant table

! =============================================================================

! ARGUMENTS
! ---------
! nxcode(nsizmx) : list of requested remote cell M-codes
!                  for the current layer
! nrcfac(nsizmx) : list of face codes for requested remote cells
! nxcell : number of requested remote cells for the current layer
! nhchld(0:7,0:noctmx) : child array for the halo-so-far octree
! chcode(0:7,0:noctmx) : branch code array for the halo-so-far octree
! flinlh(nsizmx) : halo-so-far in/out flags

! =============================================================================


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN) :: nxcode(nsizmx)
INTEGER, INTENT(IN)             :: nrcfac(nsizmx)
INTEGER, INTENT(IN)             :: nxcell
INTEGER, INTENT(IN)             :: nhchld(0:7,0:noctmx)
CHARACTER (LEN=1), INTENT(IN)   :: chcode(0:7,0:noctmx)
LOGICAL, INTENT(IN OUT)         :: flinlh(nsizmx)


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun,mctmp
INTEGER :: jrcell,jlevel,jface
INTEGER :: kcell,klevel
INTEGER :: kcellx,klevlx
INTEGER :: iofset,mocthi
CHARACTER (LEN=1) :: cfound


! BEGIN
! =====

! =============================================================================

! RUN THROUGH THE ORIGINAL LIST OF M-CODES IN THE REQUIREMENT LIST
DO jrcell = 1, nxcell

! FETCH THE M-CODE
  CALL mcrtrv(mcrun,nxcode,nsizmx,jrcell)

! FIND THE REQUIRED LEVEL
  CALL mcglvl(mcrun,jlevel)

! SEARCH FOR THIS M-CODE IN THE LAYER-HALO OCTREE
  CALL ocfind(nhchld,chcode,noctmx,mcrun,klevel,kcell,cfound)

! CHECK FINDINGS
  IF(cfound == chtwig)THEN

!   -----------------------------------------------------------------------

!   M-CODE IS FOUND
!   ---------------
!   CHECK THE LEVEL
    IF(klevel == jlevel)THEN

!     CLEAN CELL
      flinlh(kcell) = .true.

    ELSE IF(klevel == jlevel-1)THEN

!     h-2h TRANSITION
      flinlh(kcell) = .true.

    END IF

!   -----------------------------------------------------------------------

  ELSE IF(cfound == chnrml)THEN

!   -----------------------------------------------------------------------

!   M-CODE IS NOT FOUND AT THIS LEVEL
!   ---------------------------------
!   2h-h TRANSITION

!   EXTEND M-CODE
!   LOWEST FACE-NEIGHBOUR h-CELL
    CALL mccopy(mcrun,mctmp)
    jface = nrcfac(jrcell)/nsbase
    mocthi = mcftbl(1,jface)
    CALL mchire(mctmp,mocthi)

!   SEARCH FOR EXTENDED M-CODE IN THE LAYER-HALO OCTREE
    CALL ocfind(nhchld,chcode,noctmx,mctmp,klevlx,kcellx,cfound)

!   CHECK FINDINGS
    IF(cfound == chtwig)THEN

!     EXTENDED M-CODE IS FOUND
!     ------------------------
!     FIND ALL THE FACE-NEIGHBOUR h-CELLS
      DO iofset = 1, nfsub

        CALL mccopy(mcrun,mctmp)
        mocthi = mcftbl(iofset,jface)
        CALL mchire(mctmp,mocthi)

!       SEARCH FOR EXTENDED M-CODE IN THE LAYER-HALO OCTREE
        CALL ocfind(nhchld,chcode,noctmx,mctmp,klevlx,kcellx,cfound)

        flinlh(kcellx) = .true.

      END DO
!     FIND ALL THE FACE-NEIGHBOUR h-CELLS

    ELSE

!     ERROR CONDITION: h-CELL NOT FOUND
      CONTINUE

    END IF
!   CHECK FINDINGS

!   -----------------------------------------------------------------------

  ELSE

!   -----------------------------------------------------------------------

!   ERROR CONDITION: h-CELL NOT FOUND
    CONTINUE

!   -----------------------------------------------------------------------

  END IF
! CHECK FINDINGS

END DO
! RUN THROUGH THE ORIGINAL LIST OF M-CODES IN THE REQUIREMENT LIST

! =============================================================================


RETURN
END SUBROUTINE stnlhr
