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
! 28-DEC-2003:  CREATED FOR SENGA
! 15-JAN-2011:  RSC UPDATED FOR HAMISH

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! SETS INITIAL THERMOCHEMICAL FIELD
! 1D LAMINAR FLAME PROFILE (LEFT OR RIGHT FACING)
! SPECIAL FOR MULTI-STEP CHEMISTRY
! SOLUTION READ FROM FILE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! DOMAIN CENTRE
DOUBLE PRECISION :: xdcent,ydcent,zdcent
PARAMETER(xdcent = 5.0D-3)
PARAMETER(ydcent = 5.0D-3)
PARAMETER(zdcent = 5.0D-6)

! SOLUTION OFFSET
DOUBLE PRECISION :: rofset
PARAMETER(rofset = 2.2D-3)

! FLAME LEADING EDGE PARAMETER
DOUBLE PRECISION :: yrunle
PARAMETER(yrunle = 5.0D-4)

! SIZE OF INPUT FLAME SOLUTION
INTEGER :: nclfmx
PARAMETER(nclfmx = 2048)

! FLAME INPUT FILE AND UNIT NUMBER
CHARACTER (LEN=80) :: pndmpf
PARAMETER(pndmpf = 'dmpi_flamin.dat')
INTEGER :: ncdmpf
PARAMETER(ncdmpf = 4)

! OTHER USEFUL VALUES
DOUBLE PRECISION :: sixth
PARAMETER(sixth = 1.0D0/6.0D0)
DOUBLE PRECISION :: rcetol
PARAMETER(rcetol = 1.0D-9)


! FUNCTION
! ========
DOUBLE PRECISION :: erfunc
EXTERNAL erfunc


! LOCAL DATA
! ==========
DOUBLE PRECISION :: yrunf(nspcmx,nclfmx)
DOUBLE PRECISION :: urunf(ncmpmx,nclfmx)
DOUBLE PRECISION :: xcentf(nclfmx),ycentf(nclfmx),zcentf(nclfmx)
DOUBLE PRECISION :: srunf(nclfmx),drunf(nclfmx),erunf(nclfmx)
DOUBLE PRECISION :: hcsizf(0:nlevmx)
DOUBLE PRECISION :: xgphyf,ygphyf,zgphyf
DOUBLE PRECISION :: etimef,tstepf,errolf,errldf

DOUBLE PRECISION :: yeval(nspcmx)
DOUBLE PRECISION :: ueval(ncmpmx)
DOUBLE PRECISION :: deval,eeval,teval,ureval
DOUBLE PRECISION :: xcoord,ycoord,zcoord
DOUBLE PRECISION :: ccsizf,ovcszf
DOUBLE PRECISION :: rreduc,rredm1,rredp1,rredm2
DOUBLE PRECISION :: rcoeff,rcofm1,rcofp1,rcofp2
DOUBLE PRECISION :: rcoord,ovrcrd,rintrp
DOUBLE PRECISION :: flxmas,flxvel,rcofle,drunle,urunle

INTEGER :: nlevef(nclfmx)
INTEGER :: irprof,nrprof
INTEGER :: nblevf,nlevlf,ncellf,nspecf,nclfm1
INTEGER :: indx1d,indxm1,indxp1,indxp2

INTEGER :: jcell,jspec
CHARACTER (LEN=80) :: fndmpf


! BEGIN
! =====

! =============================================================================

! SPECIFY INITIAL THERMOCHEMICAL FIELD HERE
! =========================================

! READ THE 1D FLAME SOLUTION DUMP FILE
fndmpf = pndmpf

! SELECT DUMP FORMAT
IF(ndifmt == 0)THEN

! UNFORMATTED DUMP INPUT

! READ THE DATA FROM DUMP INPUT FILE 1
! NOTE THAT URUN,ERUN AND YRUN ARE ALL IN CONSERVATIVE FORM
  OPEN(UNIT=ncdmpf,FILE=fndmpf,STATUS='OLD', FORM='UNFORMATTED')
  REWIND(ncdmpf)

  READ(ncdmpf)irprof,nrprof
  READ(ncdmpf)xgphyf,ygphyf,zgphyf
  READ(ncdmpf)hcsizf(0),nblevf,nlevlf,ncellf,nspecf
  READ(ncdmpf)etimef,tstepf,errolf,errldf
  READ(ncdmpf)(nlevef(jcell),jcell=1,ncellf)
  READ(ncdmpf)(xcentf(jcell),jcell=1,ncellf)
  READ(ncdmpf)(ycentf(jcell),jcell=1,ncellf)
  READ(ncdmpf)(zcentf(jcell),jcell=1,ncellf)
  READ(ncdmpf)(srunf(jcell),jcell=1,ncellf)
  READ(ncdmpf)(drunf(jcell),jcell=1,ncellf)
  READ(ncdmpf)(erunf(jcell),jcell=1,ncellf)
  READ(ncdmpf)(urunf(1,jcell),jcell=1,ncellf)
  READ(ncdmpf)(urunf(2,jcell),jcell=1,ncellf)
  READ(ncdmpf)(urunf(3,jcell),jcell=1,ncellf)
  DO jspec = 1,nspecf
    READ(ncdmpf)(yrunf(jspec,jcell),jcell=1,ncellf)
  END DO

  CLOSE(ncdmpf)

ELSE

! FORMATTED DUMP INPUT

! READ THE DATA FROM DUMP INPUT FILE 1
! NOTE THAT URUN,ERUN AND YRUN ARE ALL IN CONSERVATIVE FORM
  OPEN(UNIT=ncdmpf,FILE=fndmpf,STATUS='OLD', FORM='FORMATTED')
  REWIND(ncdmpf)

  READ(ncdmpf,*)irprof,nrprof
  READ(ncdmpf,*)xgphyf,ygphyf,zgphyf
  READ(ncdmpf,*)hcsizf(0),nblevf,nlevlf,ncellf,nspecf
  READ(ncdmpf,*)etimef,tstepf,errolf,errldf
  READ(ncdmpf,*)(nlevef(jcell),jcell=1,ncellf)
  READ(ncdmpf,*)(xcentf(jcell),jcell=1,ncellf)
  READ(ncdmpf,*)(ycentf(jcell),jcell=1,ncellf)
  READ(ncdmpf,*)(zcentf(jcell),jcell=1,ncellf)
  READ(ncdmpf,*)(srunf(jcell),jcell=1,ncellf)
  READ(ncdmpf,*)(drunf(jcell),jcell=1,ncellf)
  READ(ncdmpf,*)(erunf(jcell),jcell=1,ncellf)
  READ(ncdmpf,*)(urunf(1,jcell),jcell=1,ncellf)
  READ(ncdmpf,*)(urunf(2,jcell),jcell=1,ncellf)
  READ(ncdmpf,*)(urunf(3,jcell),jcell=1,ncellf)
  DO jspec = 1,nspec
    READ(ncdmpf,*)(yrunf(jspec,jcell),jcell=1,ncellf)
  END DO

  CLOSE(ncdmpf)

END IF

! =============================================================================

! USE 1D FLAME SOLUTION TO SET CELL VALUES

! ASSUME UNIFORM MESH FOR FLAME SOLUTION
ccsizf = xcentf(2) - xcentf(1)
ovcszf = one/ccsizf

! FLAME LEADING EDGE LOCATION BASED ON PRODUCT MASS FRACTION
jcell = 0
DO
  jcell = jcell + 1
  IF(yrunf(2,jcell) >= yrunle)EXIT
END DO
rcofle = xcentf(jcell)
drunle = drunf(1)
urunle = urunf(1,1)

! ONE-DIMENSIONAL MASS FLOW
flxvel = rcofle*urunle
flxmas = flxvel*drunle

! WITH INTERPOLATION
nclfm1 = ncellf - 1

! RUN THROUGH THE DOMAIN
DO jcell =  1, ncell

! RADIAL COORDINATES
  xcoord = xcentr(jcell) - xdcent
  ycoord = ycentr(jcell) - ydcent
  zcoord = zcentr(jcell) - zdcent
  rcoord = xcoord*xcoord + ycoord*ycoord
  rcoord = SQRT(rcoord)

! OFFSET INTO 1D FLAME SOLUTION
  rintrp = rcoord + rofset

! INTERPOLATE THE 1D FLAME SOLUTION
  indx1d = INT(rintrp*ovcszf)
  indx1d = MAX(indx1d,2)
  indx1d = MIN(indx1d,nclfm1)

! 4TH ORDER INTERPOLATION
  indxm1 = indx1d - 1
  indxp1 = indx1d + 1
  indxp2 = indx1d + 2
  rreduc = rintrp - xcentf(indx1d)
  rredp1 = rreduc + ccsizf
  rredm1 = rreduc - ccsizf
  rredm2 = rredm1 - ccsizf
  rreduc = rreduc*ovcszf
  rredp1 = rredp1*ovcszf
  rredm1 = rredm1*ovcszf
  rredm2 = rredm2*ovcszf
  rcofm1 = -sixth*rreduc*rredm1*rredm2
  rcoeff = half*rredp1*rredm1*rredm2
  rcofp1 = -half*rredp1*rreduc*rredm2
  rcofp2 = sixth*rredp1*rreduc*rredm1

  deval = rcofm1*drunf(indxm1) + rcoeff*drunf(indx1d)  &
      + rcofp1*drunf(indxp1) + rcofp2*drunf(indxp2)

! RESET VELOCITIES
  ovrcrd = zero
  IF(rcoord > rcetol)ovrcrd = one/rcoord
  ureval = flxvel*ovrcrd*(drunle/deval - one)
  ueval(1) = ureval*xcoord*ovrcrd
  ueval(2) = ureval*ycoord*ovrcrd
  ueval(3) = zero

  eeval = rcofm1*erunf(indxm1) + rcoeff*erunf(indx1d)  &
      + rcofp1*erunf(indxp1) + rcofp2*erunf(indxp2)

  DO jspec = 1,nspec
    yeval(jspec) = rcofm1*yrunf(jspec,indxm1) + rcoeff*yrunf(jspec,indx1d)  &
        + rcofp1*yrunf(jspec,indxp1) + rcofp2*yrunf(jspec,indxp2)
  END DO

! SET TEMPERATURE
  icell = jcell
  trun(icell) = trin
  CALL temper(deval,ueval,eeval,yeval,teval)

! RESET VELOCITIES
  ovrcrd = zero
  IF(rcoord > zero)ovrcrd = one/rcoord
  ureval = (flxmas/deval - flxvel)*ovrcrd
  ueval(1) = ureval*xcoord*ovrcrd
  ueval(2) = ureval*ycoord*ovrcrd
  ueval(3) = zero

! SET VALUES
  drun(jcell) = deval
  urun(1,jcell) = ueval(1)
  urun(2,jcell) = ueval(2)
  urun(3,jcell) = ueval(3)
  trun(jcell) = teval
  DO jspec = 1,nspec
    yrun(jspec,jcell)  = yeval(jspec)
  END DO

END DO

! =============================================================================


RETURN
END SUBROUTINE flamin
