SUBROUTINE stnarc(nhcode,nrccod,nhcell,nacode,nacell)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNARC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-NOV-2022:  CREATED
! 12-JUL-2024  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! STENCIL CONNECTIVITY FOR POLYNOMIAL RECONSTRUCTION
! CONSTRUCTS THE ACTUAL LAYER-HALO M-CODE LIST
! USING THE ACTUAL REMOTE CELL STATUS CODES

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
! nclean,nhto2h,n2htoh : cell face codes

! =============================================================================

! ARGUMENTS
! ---------
! nhcode(nsizmx) : sorted list of requested remote cell M-codes
!                  for the current layer
! nrccod(nsizmx) : list of actual remote cell status codes
! nhcell : number of sorted requested remote cells for the current layer
! nacode(nsizmx) : list of actual remote cell M-codes
!                  for the current layer
! nacell : number of actual remote cells for the current layer

! =============================================================================


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN)     :: nhcode(nsizmx)
INTEGER, INTENT(IN)                 :: nrccod(nsizmx)
INTEGER, INTENT(IN)                 :: nhcell
INTEGER(KIND=int64), INTENT(IN OUT) :: nacode(nsizmx)
INTEGER, INTENT(IN OUT)             :: nacell


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun,mcnxt
INTEGER :: iofset,mocthi
INTEGER :: jrcell,jrlist


! BEGIN
! =====

! INITIALISE THE LAYER-HALO M-CODE COUNTER
jrlist = 0

! =============================================================================

! RUN THROUGH THE ACTUAL REMOTE CELL STATUS CODES
DO jrcell = 1, nhcell

! CHECK REMOTE CELL COUNT
! RSC REVISED STORAGE FOR STENCILS
  IF(jrlist >= nsizmx)  &
      CALL erhand('stnarc','max actual remote cell count exceeded.',4)

! -----------------------------------------------------------------------------

! RETRIEVE THE REQUESTED M-CODE
  CALL mcrtrv(mcrun,nhcode,nsizmx,jrcell)

! CHECK THE REMOTE CELL STATUS CODE
  IF(nrccod(jrcell) == nclean)THEN

!   ---------------------------------------------------------------------------

!   REMOTE CELL IS NORMAL
!   ---------------------
!   SAVE THE REMOTE CELL M-CODE
!   IN THE ACTUAL LAYER-HALO M-CODE LIST
    jrlist = jrlist + 1
    CALL mcstor(mcrun,nacode,nsizmx,jrlist)

!   ---------------------------------------------------------------------------

  ELSE IF(nrccod(jrcell) == nhto2h)THEN

!   ---------------------------------------------------------------------------

!   h-2h TRANSITION
!   ---------------
!   SAVE THE TRUNCATED 2h-CELL M-CODE
!   IN THE ACTUAL LAYER-HALO M-CODE LIST
    jrlist = jrlist + 1
    CALL mccopy(mcrun,mcnxt)
    CALL mclowr(mcnxt)
    CALL mcstor(mcnxt,nacode,nsizmx,jrlist)

!   ---------------------------------------------------------------------------

  ELSE IF(nrccod(jrcell) == n2htoh)THEN

!   ---------------------------------------------------------------------------

!   2h-h TRANSITION
!   ---------------
!   SAVE THE EXTENDED h-CELL M-CODES
!   IN THE ACTUAL LAYER-HALO M-CODE LIST
    DO iofset = 0,nofset
      jrlist = jrlist + 1
      mocthi = iofset
      CALL mccopy(mcrun,mcnxt)
      CALL mchire(mcnxt,mocthi)
      CALL mcstor(mcnxt,nacode,nsizmx,jrlist)
    END DO

!   ---------------------------------------------------------------------------

  ELSE

!   ---------------------------------------------------------------------------

!   ERROR CONDITION - invalid remote cell status code
!   ---------------
    CALL erhand('stnarc','invalid remote cell status code.',4)

!   ---------------------------------------------------------------------------

  END IF
! CHECK THE REMOTE CELL STATUS CODE

END DO
! RUN THROUGH THE ACTUAL REMOTE CELL STATUS CODES

! NUMBER OF REMOTE M-CODES IN THE ACTUAL LAYER-HALO M-CODE LIST
nacell = jrlist

! =============================================================================


RETURN
END SUBROUTINE stnarc
