SUBROUTINE stnexh(nhchld,chcode,flinlh)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNEXH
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
! FINDS ANY M-CODES ALREADY IN THE EXISTING HALO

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
! noctmx : max number of remote cells on this processor
! chtwig : octree branch code

! =============================================================================

! GLOBAL DATA
! -----------
! input only
! nmcode(nsizmx) : list of cell M-codes
! ncelp1 : number of interior cells plus one on this processor
! ncelhw : high water mark for interior plus halo cells on this processor

! =============================================================================

! ARGUMENTS
! ---------
! nhchld(0:7,0:noctmx) : child array for the halo-so-far octree
! chcode(0:7,0:noctmx) : branch code array for the halo-so-far octree
! flinlh(nsizmx) : halo-so-far in/out flags

! =============================================================================


! ARGUMENTS
! =========
INTEGER, INTENT(IN OUT)           :: nhchld(0:7,0:noctmx)
CHARACTER (LEN=1), INTENT(IN OUT) :: chcode(0:7,0:noctmx)
LOGICAL, INTENT(IN OUT)           :: flinlh(nsizmx)


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun
INTEGER :: jrcell
INTEGER :: kcell,klevel
CHARACTER (LEN=1) :: cfound


! BEGIN
! =====

! =============================================================================

! SEARCH THE ACTUAL LAYER-HALO M-CODE LIST
! ----------------------------------------
! USING THE EXISTING HALO
! TO FIND ANY M-CODES ALREADY IN THE HALO

! RUN THROUGH THE EXISTING HALO
DO jrcell = ncelp1, ncelhw

! FETCH THE M-CODE
  CALL mcrtrv(mcrun,nmcode,nsizmx,jrcell)

! SEARCH FOR THIS M-CODE IN THE LAYER-HALO OCTREE
  CALL ocfind(nhchld,chcode,noctmx,mcrun,klevel,kcell,cfound)

! CHECK FINDINGS
  IF(cfound == chtwig)THEN

!   -----------------------------------------------------------------------

!   M-CODE IS FOUND
!   ---------------
!   EXISTING HALO M-CODE APPEARS IN THE LAYER-HALO
!   HENCE LAYER-HALO M-CODE IS ALREADY IN THE HALO

!   SET LAYER-HALO CELL LOCATION TO THAT IN THE EXISTING HALO LAYER
    CALL octurn(nhchld,chcode,noctmx,mcrun,jrcell,cfound)

!   SET FLAG TO EXCLUDE THIS M-CODE FROM NEW CELL ASSIGNMENT
    flinlh(kcell) = .false.

!   -----------------------------------------------------------------------

  ELSE

!   -----------------------------------------------------------------------

!   M-CODE IS NOT FOUND
!   -------------------
!   EXISTING HALO M-CODE IS NOT IN THE LAYER-HALO
    CONTINUE

!   -----------------------------------------------------------------------

  END IF
! CHECK FINDINGS

END DO
! RUN THROUGH THE ORIGINAL LIST OF M-CODES IN THE REQUIREMENT LIST

! =============================================================================


RETURN
END SUBROUTINE stnexh
