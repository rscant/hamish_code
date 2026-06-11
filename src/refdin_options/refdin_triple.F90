SUBROUTINE refdin(pstime)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-29  Time: 10:10:44

! *****************************************************************************

! REFDIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 15-AUG-2017:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES DATA FOR INITIAL REFINEMENT/DEREFINEMENT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: clbase = 8.0D0
DOUBLE PRECISION, PARAMETER :: clpeak = 6.0D0
DOUBLE PRECISION, PARAMETER :: xcentf = 3.0D-2
DOUBLE PRECISION, PARAMETER :: ycentf = 2.0D-2
DOUBLE PRECISION, PARAMETER :: zcentf = 5.0D-3
DOUBLE PRECISION, PARAMETER :: rlocat = 6.0D-3
DOUBLE PRECISION, PARAMETER :: rthick = 5.0D-3
INTEGER, PARAMETER :: lclmax = 15


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN) :: pstime


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcoord,ycoord,zcoord,rcoord
DOUBLE PRECISION :: argmnt
DOUBLE PRECISION :: clevel
DOUBLE PRECISION :: fornow
INTEGER :: mcrun(nindmx)
INTEGER :: mlevel,mx,my,mz
INTEGER :: lclevl
INTEGER :: jcell
INTEGER :: icdref,icrefn


! BEGIN
! =====

! =============================================================================

! ZERO THE COUNTERS
n2dref = 0
n2refn = 0
icdref = 0
icrefn = 0

! =============================================================================

! LOOP OVER ALL CELLS
! -------------------
DO jcell = 1, ncell

! INITIALISE CELL REFINEMENT STATUS CODE
  nrstat(jcell) = nrnull

! INITIALISE OLD CELL INDEX LIST
  ncocel(jcell) = jcell

! -----------------------------------------------------------------------------

! LOCAL CELL-CENTRE COORDINATES
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  CALL mcglvl(mcrun,mlevel)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  xcoord = (REAL(mx) + half)*hcsize(mlevel)
  ycoord = (REAL(my) + half)*hcsize(mlevel)
  zcoord = (REAL(mz) + half)*hcsize(mlevel)

! SIMPLE 1D GAUSSIAN DISTRIBUTION OF CELL LEVELS
! SIMPLE RADIAL GAUSSIAN DISTRIBUTION OF CELL LEVELS
!  argmnt = (xcoord-rlocat)/rthick
!  fornow = (xcoord - xcentf)/rthick
!  fornow = fornow*fornow
!  argmnt = fornow
!  fornow = (ycoord - ycentf)/rthick
!  fornow = fornow*fornow
!  argmnt = argmnt + fornow
!  fornow = (zcoord - zcentf)/rthick
!  fornow = fornow*fornow
!  argmnt = argmnt + fornow
  fornow = (xcoord - xcentf)
  rcoord = fornow*fornow
  fornow = (ycoord - ycentf)
  rcoord = rcoord + fornow*fornow
  fornow = (zcoord - zcentf)
  rcoord = rcoord + fornow*fornow
  rcoord = SQRT(rcoord)
  argmnt = (rcoord - rlocat)/rthick
  clevel = clbase + pstime*clpeak*EXP(-half*argmnt*argmnt)
!  clevel = clbase + pstime*clpeak*EXP(-half*argmnt)
  lclevl = INT(clevel)
  lclevl = MIN(lclevl,lclmax)

! -----------------------------------------------------------------------------

!C       EVALUATE DEREFINEMENT CRITERIA
!C       ------------------------------
!  IF(mlevel > nmlmin)THEN

!    IF(lclevl < mlevel)THEN

!      icdref = icdref + 1
!      ninddr(icdref) = jcell

!    END IF

!  END IF

! -----------------------------------------------------------------------------

! EVALUATE REFINEMENT CRITERIA
! ----------------------------
  IF(mlevel < nmlmax)THEN

    IF(lclevl > mlevel)THEN
      icrefn = icrefn + 1
      nindrr(icrefn) = jcell
    END IF

  END IF

! -----------------------------------------------------------------------------

END DO
! END OF LOOP OVER CELLS

! FINAL NUMBERS TO DE/REFINE
n2dref = icdref
n2refn = icrefn

! =============================================================================


RETURN
END SUBROUTINE refdin
