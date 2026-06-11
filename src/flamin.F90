SUBROUTINE flamin

! Code converted using TO_F90 by Alan Miller
! Date: 2024-05-29  Time: 15:45:13

! *****************************************************************************

! FLAMIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-DEC-2003:  CREATED FOR SENGA2
! 31-JUL-2010:  ADOPTED FOR HAMISH

! DESCRIPTION
! -----------
! SETS INITIAL THERMOCHEMICAL FIELD
! 1D GAUSSIAN ACOUSTIC PULSE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! PRESSURE PULSE AMPLITUDE
DOUBLE PRECISION :: prpeak
PARAMETER(prpeak = 1.0D3)

! PRESSURE PULSE LOCATION AND THICKNESS
DOUBLE PRECISION :: plocat,pthick
PARAMETER(plocat = 5.0D-3, pthick = 1.0D-4)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcoord,ycoord,zcoord,xrgmnt,yrgmnt,zrgmnt
DOUBLE PRECISION :: argmnt,fornow
DOUBLE PRECISION :: cplocl,cvlocl,rglocl,gamrat,gamrho
INTEGER(kind=int64) :: mcrun
INTEGER :: mlevel,mx,my,mz
INTEGER :: jcell,jspec
INTEGER :: itint,icp


! BEGIN
! =====

! =============================================================================

! SPECIFY INITIAL THERMOCHEMICAL FIELD HERE
! =========================================


! SET PRESSURE PROFILE
! --------------------
DO jcell = 1, ncell

! LOCAL CELL-CENTRE COORDINATES
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  mlevel = nlevel(jcell)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  xcoord = (REAL(mx) + half)*hcsize(mlevel)
  ycoord = (REAL(my) + half)*hcsize(mlevel)
  zcoord = (REAL(mz) + half)*hcsize(mlevel)

! GAUSSIAN FOR PRESSURE
  xrgmnt = (xcoord-plocat)/pthick
  yrgmnt = (ycoord-plocat)/pthick
  zrgmnt = (zcoord-plocat)/pthick
  yrgmnt = zero
  zrgmnt = zero
  argmnt = xrgmnt*xrgmnt + yrgmnt*yrgmnt + zrgmnt*zrgmnt
  prun(jcell) = prin + prpeak*EXP(-argmnt)
END DO


! SET TEMPERATURE PROFILE ASSUMING CONSTANT ENTROPY
! -------------------------------------------------
cplocl = zero
rglocl = zero
DO jspec = 1,nspec

! TEMPERATURE INTERVAL INDEX
  itint = 1

! SPECIFIC HEAT CP
  fornow = amascp(ncpoly(itint,jspec),itint,jspec)
  DO icp = ncpom1(itint,jspec),1,-1
    fornow = fornow*trin + amascp(icp,itint,jspec)
  END DO
  cplocl = cplocl + fornow*yrin(jspec)

! MIXTURE GAS CONSTANT
  rglocl = rglocl + rgspec(jspec)*yrin(jspec)

END DO

! SPECIFIC HEAT CP
cvlocl = cplocl - rglocl

! GAMMA = CP/CV
gamrat = cplocl/cvlocl
gamrho = one/gamrat
gamrat = (gamrat-one)/gamrat

! SET TEMPERATURE AND DENSITY
DO jcell = 1,ncell

  trun(jcell) = trin*EXP(gamrat*LOG(prun(jcell)/prin))
  drun(jcell) = drin*EXP(gamrho*LOG(prun(jcell)/prin))

END DO

! =============================================================================


RETURN
END SUBROUTINE flamin
