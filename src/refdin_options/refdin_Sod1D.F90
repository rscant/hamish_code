SUBROUTINE refdin(ninddr,nindrr,nrstat,ncocel,nsphys,n2dref,n2refn,pstime)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! REFDIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 15-AUG-2017:  CREATED
! 12-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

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
!DOUBLE PRECISION, PARAMETER :: clbase = 6.0D0
DOUBLE PRECISION, PARAMETER :: clbase = 7.0D0
DOUBLE PRECISION, PARAMETER :: clpeak = 5.0D0
!DOUBLE PRECISION, PARAMETER :: clpeak = 6.0D0
DOUBLE PRECISION, PARAMETER :: xcentf = 1.0D-2
DOUBLE PRECISION, PARAMETER :: ycentf = 5.0D-6
DOUBLE PRECISION, PARAMETER :: zcentf = 5.0D-6
DOUBLE PRECISION, PARAMETER :: rlocat = 5.0D-4
DOUBLE PRECISION, PARAMETER :: rthick = 1.0D-4

!INTEGER, PARAMETER :: lclmax = 11
INTEGER, PARAMETER :: lclmax = 12


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN) :: pstime
INTEGER, INTENT(OUT)         :: ninddr(nsphys),nindrr(nsphys)
INTEGER, INTENT(OUT)         :: nrstat(nsphys),ncocel(nsphys)
INTEGER, INTENT(IN)          :: nsphys
INTEGER, INTENT(OUT)         :: n2dref,n2refn


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcoord,ycoord,zcoord
DOUBLE PRECISION :: rcoord,argmnt
DOUBLE PRECISION :: clevel
INTEGER(KIND=int64) :: mcrun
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
! SPHERICAL 1D GAUSSIAN DISTRIBUTION OF CELL LEVELS
  xcoord = xcoord - xcentf
  ycoord = ycoord - ycentf
  zcoord = zcoord - zcentf
  rcoord = xcoord*xcoord
!  rcoord = xcoord*xcoord + ycoord*ycoord
!  rcoord = xcoord*xcoord + ycoord*ycoord + zcoord*zcoord
  rcoord = SQRT(rcoord)
  argmnt = (rcoord-rlocat)/rthick
  argmnt = MIN(argmnt,1.0D1)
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
