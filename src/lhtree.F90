SUBROUTINE lhtree(nhcell,nhcode,nhcpar,nhchld,chcode,nhchwm)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! LHTREE
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 18-MAR-2016:  CREATED
! 11-JUL-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 22-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MAKES A LOCAL OCTREE ON A SET OF SORTED (ASCENDING) M-CODES

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN)   :: nhcode(nsizmx)
INTEGER, INTENT(IN)               :: nhcell
INTEGER, INTENT(IN OUT)           :: nhcpar(noctmx)
INTEGER, INTENT(IN OUT)           :: nhchld(0:7,0:noctmx)
CHARACTER (LEN=1), INTENT(IN OUT) :: chcode(0:7,0:noctmx)
INTEGER, INTENT(IN OUT)           :: nhchwm


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun
INTEGER :: jhcell,khcell,klevel,mlevel
CHARACTER (LEN=1) :: cfound


! BEGIN
! =====

! =============================================================================

! (RE)INITIALISE THE OCTREE
CALL ocrein(nhcpar,nhchld,chcode,noctmx,nhchwm)

! RUN THROUGH THE ACTUAL LAYER-HALO M-CODE LIST
DO jhcell = 1, nhcell

! FETCH THE M-CODE
  CALL mcrtrv(mcrun,nhcode,nsizmx,jhcell)

! FIND THE REQUIRED LEVEL
  CALL mcglvl(mcrun,mlevel)

! LOOP OVER LEVELS
  DO

!   SEARCH FOR THIS M-CODE IN THE OCTREE
    CALL ocfind(nhchld,chcode,noctmx,mcrun,klevel,khcell,cfound)

    IF(klevel < mlevel)THEN

!     M-CODE NOT FOUND - ADD A NEW LEVEL TO THE OCTREE AND TRY AGAIN
      CALL octadl(nhcpar,nhchld,chcode,noctmx,nhchwm,mcrun,klevel,choutc)

    ELSE

!     M-CODE FOUND - SET ATTRIBUTE AND (TEMPORARY) CELL ID
      CALL octwig(nhchld,chcode,noctmx,mcrun,jhcell,cfound)
      EXIT

    END IF

  END DO
  ! END OF LOOP OVER LEVELS

END DO

! =============================================================================


RETURN
END SUBROUTINE lhtree
