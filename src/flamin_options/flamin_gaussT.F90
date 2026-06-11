SUBROUTINE flamin

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-29  Time: 10:02:29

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
! 1D GAUSSIAN HEAT PULSE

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
DOUBLE PRECISION :: trpeak
PARAMETER(trpeak = 2.0D3)

! PRESSURE PULSE LOCATION AND THICKNESS
DOUBLE PRECISION :: tlocat,tthick
PARAMETER(tlocat = 5.0D-3, tthick = 1.0D-4)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcoord,ycoord,zcoord,xrgmnt,yrgmnt,zrgmnt
DOUBLE PRECISION :: argmnt,fornow
DOUBLE PRECISION :: cplocl,cvlocl,rglocl,gamrat,gamrho
INTEGER(KIND=int64) :: mcrun
INTEGER :: mlevel,mx,my,mz
INTEGER :: jcell,jspec
INTEGER :: itint,icp


! BEGIN
! =====

! =============================================================================

! SPECIFY INITIAL THERMOCHEMICAL FIELD HERE
! =========================================


! SET TEMPERATURE PROFILE
! -----------------------
DO jcell = 1, ncell

! LOCAL CELL-CENTRE COORDINATES
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  mlevel = nlevel(jcell)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  xcoord = (REAL(mx) + half)*hcsize(mlevel)
  ycoord = (REAL(my) + half)*hcsize(mlevel)
  zcoord = (REAL(mz) + half)*hcsize(mlevel)

! GAUSSIAN FOR TEMPERATURE
  xrgmnt = (xcoord-tlocat)/tthick
  yrgmnt = (ycoord-tlocat)/tthick
  zrgmnt = (zcoord-tlocat)/tthick
  yrgmnt = zero
  zrgmnt = zero
  argmnt = xrgmnt*xrgmnt + yrgmnt*yrgmnt + zrgmnt*zrgmnt
  trun(jcell) = trin + trpeak*EXP(-argmnt)

END DO


!! SET TEMPERATURE PROFILE ASSUMING CONSTANT ENTROPY
!! -------------------------------------------------
!cplocl = zero
!rglocl = zero
!DO jspec = 1,nspec
!
!! TEMPERATURE INTERVAL INDEX
!  itint = 1
!
!! SPECIFIC HEAT CP
!  fornow = amascp(ncpoly(itint,jspec),itint,jspec)
!  DO icp = ncpom1(itint,jspec),1,-1
!    fornow = fornow*trin + amascp(icp,itint,jspec)
!  END DO
!  cplocl = cplocl + fornow*yrin(jspec)
!
!! MIXTURE GAS CONSTANT
!  rglocl = rglocl + rgspec(jspec)*yrin(jspec)
!
!END DO
!
!! SPECIFIC HEAT CP
!cvlocl = cplocl - rglocl
!
!! GAMMA = CP/CV
!gamrat = cplocl/cvlocl
!gamrho = one/gamrat
!gamrat = (gamrat-one)/gamrat
!
!! SET TEMPERATURE AND DENSITY
!DO jcell = 1,ncell
!
!  trun(jcell) = trin*EXP(gamrat*LOG(prun(jcell)/prin))
!  drun(jcell) = drin*EXP(gamrho*LOG(prun(jcell)/prin))
!
!END DO

! MIXTURE GAS CONSTANT
rglocl = zero
DO jspec = 1,nspec

  rglocl = rglocl + rgspec(jspec)*yrin(jspec)

END DO

! SET DENSITY ASSUMING CONSTANT PRESSURE
DO jcell = 1,ncell

  drun(jcell) = prin/(rglocl*trun(jcell))

END DO

! =============================================================================


RETURN
END SUBROUTINE flamin
