SUBROUTINE diftrb

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! DIFTRB
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 31-MAR-2011:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES RHS FOR DIFFUSIVE INITIALISATION OF TURBULENCE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: nfstat(nfacmx)
INTEGER :: jcell,iscode


! BEGIN
! =====

! =============================================================================

! LOOP OVER ALL CELLS
! -------------------
DO jcell = 1, ncell

! CELL INDEX
  icell = jcell

! =============================================================================

! CELL STATUS CODE
! ----------------
  IF(nscode(jcell) == nclean)THEN

!   ===========================================================================

!   SOLVABLE CELL: CLEAN
!   -------------

!   EVALUATE REFINEMENT/DEREFINEMENT DATA
!   -------------------------------------
    CALL difcel

!   ===========================================================================

  ELSE IF(nscode(jcell) > nclean)THEN

!   ===========================================================================

!   SOLVABLE CELL: BC OR SIZE TRANSITION REQUIRED
!   -------------

!   CELL FACE CODES
!   ---------------
    iscode = nscode(jcell)
    nfstat(nfwest) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    nfstat(nfeast) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    nfstat(nfsuth) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    nfstat(nfnrth) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    nfstat(nflowr) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    nfstat(nfuppr) = MOD(iscode,nsbase)

!   EVALUATE REFINEMENT/DEREFINEMENT DATA
!   -------------------------------------
    CALL difcbc(nfstat)

!   ===========================================================================

  ELSE

!   ===========================================================================

!   ERROR CONDITION - invalid cell status code
!   ---------------
    CALL erhand('DIFTRB','invalid cell status code.',4)

!   ===========================================================================

  END IF
! END OF CELL STATUS CODE

! =============================================================================

END DO
! END OF LOOP OVER CELLS

! =============================================================================


RETURN
END SUBROUTINE diftrb
