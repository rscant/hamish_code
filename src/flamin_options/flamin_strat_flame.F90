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
! STRATIFIED MASS FRACTION FIELD
! SPECIAL FOR MULTI-STEP CHEMISTRY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! STOICHIOMETRY
DOUBLE PRECISION :: phigrd,ystoic
PARAMETER(phigrd=2.0D0, ystoic=2.0D-2)

DOUBLE PRECISION :: ffrac
PARAMETER(ffrac=4.5D-1)

DOUBLE PRECISION :: wch4,wo2,wn2,airrat
PARAMETER(wch4=1.6D1, wo2=3.2D1, wn2=2.8D1, airrat=3.7619D0)

! FLAME LOCATION, CENTRE AND THICKNESS
DOUBLE PRECISION :: xcentf,ycentf,zcentf
DOUBLE PRECISION :: rlocat,rthick
PARAMETER(xcentf = 3.0D-2)
PARAMETER(ycentf = 2.0D-2)
PARAMETER(zcentf = 5.0D-6)
! PARAMETER(RLOCAT = 5.0D-3, RTHICK = 2.5D-4)
! PARAMETER(RLOCAT = 5.0D-3, RTHICK = 5.0D-4)
! PARAMETER(RLOCAT = 4.0D-3, RTHICK = 5.0D-4)
! PARAMETER(RLOCAT = 5.0D-3, RTHICK = 2.5D-4)
PARAMETER(rlocat = 5.0D-3, rthick = 4.0D-4)


! FUNCTIONS
! =========
DOUBLE PRECISION :: erfunc,erfinv
EXTERNAL erfunc,erfinv


! LOCAL DATA
! ==========
DOUBLE PRECISION :: crin(nsizmx)
DOUBLE PRECISION :: yrinr(nspcmx),yrinp(nspcmx)
DOUBLE PRECISION :: xcoord,ycoord,zcoord,argmnt
DOUBLE PRECISION :: rcoord
DOUBLE PRECISION :: trinr,trinp
DOUBLE PRECISION :: smch4,smo2,smn2,stotal,phifun,rglocl
INTEGER :: mcrun(nindmx)
INTEGER :: mlevel,mx,my,mz
INTEGER :: jcell,jspec


! BEGIN
! =====

! =============================================================================

! SPECIFY INITIAL THERMOCHEMICAL FIELD HERE
! =========================================

! SET MASS FRACTION PROFILE FOR STRATIFIED MIXTURE
DO jcell = 1,ncell

! LOCAL CELL-CENTRE COORDINATES
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  mlevel = nlevel(jcell)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  xcoord = (REAL(mx) + half)*hcsize(mlevel)
  ycoord = (REAL(my) + half)*hcsize(mlevel)
  zcoord = (REAL(mz) + half)*hcsize(mlevel)

! SPECIES MASSES
  phifun = one + phigrd*(ycoord - ystoic)/ygdlen
  phifun = MAX(phifun,zero)
  smch4 = ffrac*phifun*wch4
  smo2 = two*ffrac*wo2
  smn2 = ((one-ffrac)*phifun + two*ffrac*airrat)*wn2
  stotal = smch4 + smo2 + smn2
  stotal = one/stotal
!  IF(IPROC.EQ.0)THEN
!    WRITE(6,'(3I8)')ITIME,IRKSTP,JBCELL
!    WRITE(6,'(6(1PE12.4))')YCOORD,PHIFUN,
! +          SMCH4*STOTAL,SMO2*STOTAL,SMN2*STOTAL,STOTAL
!  ENDIF

! SET LOCAL MASS FRACTIONS
  DO jspec = 1,nspec
    yrun(jspec,jcell) = zero
  END DO
  yrun(1,jcell) = smch4*stotal
  yrun(2,jcell) = smo2*stotal
  yrun(16,jcell) = smn2*stotal

  rglocl = yrun(1,jcell)*rgspec(1) + yrun(2,jcell)*rgspec(2)  &
      + yrun(16,jcell)*rgspec(16)
  rglocl = rglocl*trin

  drun(jcell) = prin/rglocl

END DO

! =============================================================================

! SET PRODUCT TEMPERATURE
! -----------------------
! REACTANT TEMPERATURE SET IN CONTROL FILE
trinr = trin
trinp = 2.200D3


! SET REACTION PROGRESS VARIABLE
! ------------------------------
DO jcell = 1,ncell

! LOCAL CELL-CENTRE COORDINATES
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  mlevel = nlevel(jcell)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  xcoord = (REAL(mx) + half)*hcsize(mlevel)
  ycoord = (REAL(my) + half)*hcsize(mlevel)
  zcoord = (REAL(mz) + half)*hcsize(mlevel)

  xcoord = xcoord - xcentf
  ycoord = ycoord - ycentf
  zcoord = zcoord - zcentf
  rcoord = xcoord*xcoord + ycoord*ycoord + zcoord*zcoord
  rcoord = SQRT(rcoord)

  argmnt = (rcoord-rlocat)/rthick

! RADIAL ERROR FUNCTION PROFILE
  crin(jcell) = half*(one+erfunc(-argmnt))


! SET REACTANT SPECIES MASS FRACTIONS
! -----------------------------------
  yrinr(1) = yrun(1,jcell)
  yrinr(2) = yrun(2,jcell)
  yrinr(3) = zero
  yrinr(4) = zero
  yrinp(1) = zero
  yrinp(2) = zero
  yrinp(3) = 1.3543092D-1
  yrinp(4) = 1.1080711D-1
  yrun(nspec,jcell) = zero

  DO jspec = 1,4

    yrun(jspec,jcell) = yrinr(jspec)  &
        + crin(jcell)*(yrinp(jspec) - yrinr(jspec))
    yrun(nspec,jcell) = yrun(nspec,jcell) + yrun(jspec,jcell)

  END DO
  yrun(nspec,jcell) = one - yrun(nspec,jcell)


! SET TEMPERATURE
! ---------------
  trun(jcell) = trinr +  crin(jcell)*(trinp - trinr)


! SET DENSITY ASSUMING CONSTANT PRESSURE
! -----------
! PRESSURE SET IN CONTROL FILE
! SET VELOCITY ASSUMING CONSTANT MASS FLUX
! ------------
  rglocl = zero
  DO jspec = 1,nspec
    rglocl = rglocl + rgspec(jspec)*yrun(jspec,jcell)
  END DO
  rglocl = rglocl*trun(jcell)

  drun(jcell) = prin/rglocl

END DO

! =============================================================================


RETURN
END SUBROUTINE flamin
