SUBROUTINE csterm

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CSTERM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 26-SEP-2014:  CREATED
! 06-AUG-2020:  RSC MODIFIED FOR THERMAL RADIATION
! 13-JAN-2022:  RSC MODIFIED FOR GAUSSIAN HEAT SOURCE
! 28-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 27-SEP-2024:  RSC UPDATED FOR PLOG REACTIONS

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES CELL SOURCE TERMS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: yeval(nspcmx)
DOUBLE PRECISION :: yrate(nspcmx)
DOUBLE PRECISION :: urate(ncmpmx)
DOUBLE PRECISION :: xgpvol,ygpvol,zgpvol
DOUBLE PRECISION :: erate
DOUBLE PRECISION :: deval,teval,peval,wmval
DOUBLE PRECISION :: ccsize
INTEGER :: jgpvol,jspec,ilevl


! BEGIN
! =====

! =============================================================================

! SOURCE TERM SCALING
ilevl = nlevel(icell)
ccsize = gpfvol*hcsize(ilevl)

! =============================================================================

! RUN THROUGH THE GAUSS POINTS
! FOR VOLUME INTEGRATION
DO jgpvol = 1, ngpvol

! -----------------------------------------------------------------------------

! RETRIEVE GAUSS POINT VALUES
  deval = dgvals(jgpvol)
  teval = tgvals(jgpvol)
  peval = pgvals(jgpvol) + prefer
  DO jspec = 1, nspec
    yeval(jspec) = ygvals(jspec,jgpvol)
  END DO
  wmval = rguniv/rgvals(jgpvol)

! -----------------------------------------------------------------------------

! SOURCE TERMS FOR MOMENTUM
  CALL uhrate(urate)

! -----------------------------------------------------------------------------

! SOURCE TERMS FOR ENERGY
! THERMAL RADIATION
!  CALL ehrate(teval,peval,wmval,yeval,erate)
! GAUSSIAN HEAT SOURCE
  xgpvol = xyzcen(1,icell) + gausvx(jgpvol)*hcsize(ilevl)
  ygpvol = xyzcen(2,icell) + gausvy(jgpvol)*hcsize(ilevl)
  zgpvol = xyzcen(3,icell) + gausvz(jgpvol)*hcsize(ilevl)
  CALL ehrate(xgpvol,ygpvol,zgpvol,teval,peval,wmval,yeval,erate)

! -----------------------------------------------------------------------------

! SOURCE TERMS FOR SPECIES MASS FRACTION
! CHEMICAL REACTION RATES
! RSC 27-SEP-2024 UPDATED FOR PLOG REACTIONS
  CALL chrate(deval,peval,teval,yeval,yrate)

! -----------------------------------------------------------------------------

  urhs(1,icell) = urhs(1,icell) + urate(1)*ccsize
  urhs(2,icell) = urhs(2,icell) + urate(2)*ccsize
  urhs(3,icell) = urhs(3,icell) + urate(3)*ccsize
  erhs(icell) = erhs(icell) + erate*ccsize
  DO jspec = 1, nspec
    yrhs(jspec,icell) = yrhs(jspec,icell) + yrate(jspec)*ccsize
  END DO

END DO

! =============================================================================


RETURN
END SUBROUTINE csterm
