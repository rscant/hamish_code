SUBROUTINE stnnhc(xyzstn,levstn,flinlh,nacode,nacell,ilayer,  &
                  nhchld,chcode,lxdoor,lscode,nlaylo,nchwlo,nchwhi)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNNHC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-NOV-2022:  CREATED
! 23-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! STENCIL CONNECTIVITY FOR POLYNOMIAL RECONSTRUCTION
! ASSIGNS NEW HALO CELLS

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
! ncmpmx : max number of components
! nfacmx : max number of faces per cell
! nclean : cell face code

! =============================================================================

! GLOBAL DATA
! -----------
! input only
! nblevl : base cell level
! ndims  : number of dimensions
! nface  : number of faces on each cell

! input and output
! nmcode(nsizmx) : list of M-codes for every cell
! ncelhw : high water mark for interior plus halo cells on this processor

! =============================================================================

! LOCAL PARAMETERS GLOBALLY DEFINED
! ----------------
! noctmx : max size of the halo-so-far octree array

! =============================================================================

! ARGUMENTS
! ---------
! xyzstn(ncmpmx,nsizmx) : local storage for the cell centre coordinates
! levstn(nsizmx) : local storage for cell levels
! flinlh(nsizmx) : halo-so-far in/out flags
! nacode(nsizmx) : list of actual remote cell M-codes
!                  for the current layer
! nacell : number of actual remote cells for the current layer
! ilayer : layer ID of the current layer
! nhchld(0:7,0:noctmx) : child array for halo-so-far octree
! chcode(0:7,0:noctmx) : branch code array for halo-so-far octree
! lxdoor(nfacmx,nsizmx) : local storage for face neighbour cells
! lxcode(nsizmx) : local storage for face neighbour codes
! nlaylo(nsizmx) : halo-layer ID for every cell
! nchwlo : start index for halo cells
! nchwhi : end index for halo cells

! =============================================================================

! ARGUMENTS
! =========
REAL(KIND=dp), INTENT(IN OUT)     :: xyzstn(ncmpmx,nsizmx)
INTEGER, INTENT(IN OUT)           :: levstn(nsizmx)
LOGICAL, INTENT(IN)               :: flinlh(nsizmx)
INTEGER(KIND=int64), INTENT(IN)   :: nacode(nsizmx)
INTEGER, INTENT(IN)               :: nacell
INTEGER, INTENT(IN)               :: ilayer
INTEGER, INTENT(IN OUT)           :: nhchld(0:7,0:noctmx)
CHARACTER (LEN=1), INTENT(IN OUT) :: chcode(0:7,0:noctmx)
INTEGER, INTENT(IN OUT)           :: lxdoor(nfacmx,nsizmx)
INTEGER, INTENT(IN OUT)           :: lscode(nsizmx)
INTEGER, INTENT(IN OUT)           :: nlaylo(nsizmx)
INTEGER, INTENT(OUT)              :: nchwlo
INTEGER, INTENT(OUT)              :: nchwhi


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun
INTEGER :: mploc(ncmpmx)
INTEGER :: jrcloc,jrcell,jlevel,jface
CHARACTER (LEN=1) :: cfound


! BEGIN
! =====

! =============================================================================

! INITIALISE HALO CELL INDEX
jrcloc = ncelhw
nchwlo = ncelhw + 1

! RUN THROUGH THE LAYER-HALO
DO jrcell = 1, nacell

! CHECK THE IN-LAYER-HALO FLAG
  IF(flinlh(jrcell))THEN

!   FETCH THE LAYER-HALO M-CODE
    CALL mcrtrv(mcrun,nacode,nsizmx,jrcell)

!   MAKE A NEW HALO CELL
    jrcloc = jrcloc + 1

!   CHECK REMOTE CELL COUNT
!   RSC REVISED STORAGE FOR STENCILS
    IF(jrcloc > nsizmx)  &
        CALL erhand('stnnhc','max assigned cell count exceeded.',4)

!   STORE THE M-CODE IN THE HALO
    CALL mcstor(mcrun,nmcode,nsizmx,jrcloc)

!   SET LAYER-HALO CELL LOCATION TO NEW HALO CELL LOCATION
    CALL octurn(nhchld,chcode,noctmx,mcrun,jrcloc,cfound)

!   SET HALO LAYER ID
    nlaylo(jrcloc) = ilayer

!   INITIALISE NEAREST-NEIGHBOUR CONNECTIVITY
    IF(ilayer == 1)THEN
      DO jface = 1,nface
        lxdoor(jface,jrcloc) = jrcloc
      END DO
      lscode(jrcloc) = nclean
    END IF

!   INITIALISE CELL-CENTRE COORDINATES
!   AND STORE THE LEVEL
!   RSC 23-JUN-2024
    CALL mcglvl(mcrun,jlevel)
    CALL mccxyz(mcrun,jlevel,mploc(1),mploc(2),mploc(3))
    levstn(jrcloc) = jlevel
    xyzstn(1,jrcloc) = (REAL(mploc(1))+half)*hcsize(jlevel)
    xyzstn(2,jrcloc) = (REAL(mploc(2))+half)*hcsize(jlevel)
    xyzstn(3,jrcloc) = (REAL(mploc(3))+half)*hcsize(jlevel)
    IF(ndims <= 2)xyzstn(3,jrcloc) = half*hcsize(nblevl)
    IF(ndims == 1)xyzstn(2,jrcloc) = half*hcsize(nblevl)

  END IF
! CHECK THE IN-LAYER-HALO FLAG

END DO
! RUN THROUGH THE LAYER-HALO

! END INDEX FOR HALO CELLS
ncelhw = jrcloc
nchwhi = ncelhw

! =============================================================================


RETURN
END SUBROUTINE stnnhc
