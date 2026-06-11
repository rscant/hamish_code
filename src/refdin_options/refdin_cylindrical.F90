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
DOUBLE PRECISION :: xcentf,ycentf,zcentf
DOUBLE PRECISION :: rlocat,rthick
DOUBLE PRECISION :: clbase,clpeak
PARAMETER(clbase = 7.0D0, clpeak = 1.0D1)
PARAMETER(xcentf = 5.0D-3)
PARAMETER(ycentf = 5.0D-3)
PARAMETER(zcentf = 5.0D-6)
PARAMETER(rlocat = 2.5D-3, rthick = 3.0D-4)
INTEGER :: lclmax
PARAMETER(lclmax = 9)


! LOCAL DATA
! ==========
DOUBLE PRECISION, INTENT(IN) :: pstime


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcoord,ycoord,zcoord
DOUBLE PRECISION :: rcoord
DOUBLE PRECISION :: argmnt
DOUBLE PRECISION :: clevel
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

! CYLINDRICAL 1D GAUSSIAN DISTRIBUTION OF CELL LEVELS
  xcoord = xcoord - xcentf
  ycoord = ycoord - ycentf
  zcoord = zcoord - zcentf
  rcoord = xcoord*xcoord + ycoord*ycoord
  rcoord = SQRT(rcoord)
  argmnt = (rcoord - rlocat)/rthick
  clevel = clbase + pstime*clpeak*EXP(-argmnt*argmnt)
  lclevl = INT(clevel)
  lclevl = MIN(lclevl,lclmax)

! -----------------------------------------------------------------------------

! EVALUATE DEREFINEMENT CRITERIA
! ------------------------------
  IF(mlevel > nmlmin)THEN

    IF(lclevl < mlevel)THEN
      icdref = icdref + 1
      ninddr(icdref) = jcell
    END IF

  END IF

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
