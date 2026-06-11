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
! 3D SOD PROBLEM
! HIGH PRESSURE IN THE CENTRE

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
DOUBLE PRECISION :: xcentf,ycentf,zcentf
DOUBLE PRECISION :: rlocat,rthick
PARAMETER(xcentf = 2.5D-3, ycentf = 2.5D-3, zcentf = 2.5D-3)
PARAMETER(rlocat = 1.0D-4, rthick = 1.0D-5)


! FUNCTION
! ========
DOUBLE PRECISION :: erfunc
EXTERNAL erfunc


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcoord,ycoord,zcoord,rcoord
DOUBLE PRECISION :: argmnt,prhalf,rglocl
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
  xcoord = xcoord - xcentf
  ycoord = ycoord - ycentf
  zcoord = zcoord - zcentf
!  rcoord = SQRT(xcoord*xcoord + ycoord*ycoord)
  rcoord = SQRT(xcoord*xcoord + ycoord*ycoord + zcoord*zcoord)
  argmnt = (rcoord-rlocat)/rthick
!  prun(jcell) = prrlow
!  IF(argmnt < half*xgdlen)prun(jcell) = prhigh
  prun(jcell) = prrlow + prhalf*(one + erfunc(-argmnt))
!! DIAGNOSTICS
!  WRITE(6,'("FLAMIN:",I6,3(1PE12.4))')jcell,xcoord,argmnt,prun(jcell)
!! DIAGNOSTICS
!  IF((iproc == 2).AND.(jcell == 14929))THEN
!    WRITE(6,'("FLAMIN:",I6,4(1PE12.4))')jcell,xcoord,ycoord,argmnt,prun(jcell)
!  END IF
!  IF((iproc == 3).AND.(jcell == 1785))THEN
!    WRITE(6,'("FLAMIN:",I6,4(1PE12.4))')jcell,xcoord,ycoord,argmnt,prun(jcell)
!  END IF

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
!! DIAGNOSTICS
!  IF((iproc == 2).AND.(jcell == 14929))THEN
!  WRITE(6,'("FLAMIN:",I6,3(1PE12.4))')jcell,drun(jcell),prun(jcell),trun(jcell)
!  END IF
!  IF((iproc == 3).AND.(jcell == 1785))THEN
!  WRITE(6,'("FLAMIN:",I6,3(1PE12.4))')jcell,drun(jcell),prun(jcell),trun(jcell)
!  END IF


END DO

! =============================================================================


RETURN
END SUBROUTINE flamin
