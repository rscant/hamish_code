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
! 1D SOD PROBLEM
! HIGH PRESSURE TO THE LEFT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! PRESSURE AMPLITUDES
DOUBLE PRECISION :: prrlow,prhigh
!PARAMETER(prrlow = 1.0D5, prhigh = 1.01D5)
!PARAMETER(prrlow = 1.0D5, prhigh = 1.1D5)
!PARAMETER(prrlow = 1.0D5, prhigh = 2.0D5)
PARAMETER(prrlow = 1.0D5, prhigh = 4.5D5)

! DIAPHRAGM LOCATION AND THICKNESS
DOUBLE PRECISION :: ploct1,pthik1
DOUBLE PRECISION :: ploct2,pthik2
PARAMETER(ploct1 = 9.5D-3, pthik1 = 1.0D-5)
PARAMETER(ploct2 = 1.05D-2, pthik2 = 1.0D-5)


! FUNCTION
! ========
DOUBLE PRECISION :: erfunc
EXTERNAL erfunc


! LOCAL DATA
! ==========
!DOUBLE PRECISION :: xcoord,ycoord,zcoord,xrgmnt,yrgmnt,zrgmnt
DOUBLE PRECISION :: xcoord,ycoord,zcoord,xrgmn1,xrgmn2
DOUBLE PRECISION :: argmn1,argmn2,prhalf,rglocl
INTEGER(kind=int64) :: mcrun
INTEGER :: mlevel,mx,my,mz
INTEGER :: jcell,jspec


! BEGIN
! =====

! =============================================================================

! SPECIFY INITIAL THERMOCHEMICAL FIELD HERE
! =========================================


! SET PRESSURE PROFILE
! --------------------
prhalf = qrtr*(prhigh - prrlow)
!! DIAGNOSTICS
!WRITE(6,'("FLAMIN:",I6,3(1PE12.4))')ncell,prrlow,prhigh,prhalf
DO jcell = 1, ncell

! LOCAL CELL-CENTRE COORDINATES
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  mlevel = nlevel(jcell)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  xcoord = (REAL(mx) + half)*hcsize(mlevel)
  ycoord = (REAL(my) + half)*hcsize(mlevel)
  zcoord = (REAL(mz) + half)*hcsize(mlevel)

! STEP FOR PRESSURE
  xrgmn1 = (xcoord-ploct1)/pthik1
  xrgmn2 = (xcoord-ploct2)/pthik2
!  yrgmnt = (ycoord-plocat)/pthick
!  zrgmnt = (zcoord-plocat)/pthick
!  yrgmnt = zero
!  zrgmnt = zero
!  argmnt = xrgm1t*xrgmnt + yrgmnt*yrgmnt + zrgmnt*zrgmnt
  argmn1 = xrgmn1
  argmn2 = xrgmn2
!  prun(jcell) = prrlow
!  IF(argmnt < half*xgdlen)prun(jcell) = prhigh
  prun(jcell) = prrlow + prhalf*(one + erfunc(argmn1))*(one + erfunc(-argmn2))
!! DIAGNOSTICS
!  WRITE(6,'("FLAMIN:",I6,3(1PE12.4))')jcell,xcoord,argmnt,prun(jcell)

END DO


! SET DENSITY PROFILE ASSUMING CONSTANT TEMPERATURE
! -------------------------------------------------

! MIXTURE GAS CONSTANT
rglocl = zero
DO jspec = 1,nspec

  rglocl = rglocl + rgspec(jspec)*yrin(jspec)

END DO

! SET TEMPERATURE AND DENSITY
rglocl = one/(rglocl*trin)
DO jcell = 1,ncell

  trun(jcell) = trin
  drun(jcell) = prun(jcell)*rglocl

!! DIAGNOSTICS
!  WRITE(6,'("fl",I6,4(1PE12.4))')jcell,drun(jcell),urun(1,jcell),  &
!                                       prun(jcell),trun(jcell)

END DO

! =============================================================================


RETURN
END SUBROUTINE flamin
