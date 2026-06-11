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
! 27-AUG-2024:  RSC UPDATE FIND EOF

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! SETS INITIAL THERMOCHEMICAL FIELD
! 1D LAMINAR FLAME PROFILE (LEFT OR RIGHT FACING)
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
! FLAME LOCATION, CENTRE AND THICKNESS
DOUBLE PRECISION :: xcentf,ycentf,zcentf
DOUBLE PRECISION :: rlocat,rthick
PARAMETER(xcentf = 5.0D-3)
PARAMETER(ycentf = 5.0D-3)
PARAMETER(zcentf = 5.0D-6)
PARAMETER(rlocat = 4.0D-3, rthick = 2.5D-4)

! FLAME MASS FLOW PARAMETERS
DOUBLE PRECISION :: uinfle,cinfle
PARAMETER(uinfle = 3.9D-1)
PARAMETER(cinfle = 1.0D-2)


! FUNCTIONS
! =========
DOUBLE PRECISION :: erfunc,erfinv
EXTERNAL erfunc,erfinv


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcoord,ycoord,zcoord,argmnt
DOUBLE PRECISION :: rcoord,ovrcrd
DOUBLE PRECISION :: crin(nsizmx)
DOUBLE PRECISION :: yrinr(nspcmx),yrinp(nspcmx)
DOUBLE PRECISION :: trinr,trinp
DOUBLE PRECISION :: rcgmix,flxmas
DOUBLE PRECISION :: rinfle,dinfle,uradil,cosang,sinang
INTEGER :: mcrun(nindmx)
INTEGER :: mlevel,mx,my,mz
INTEGER :: jcell,jspec



! BEGIN
! =====

! =============================================================================

! SPECIFY INITIAL THERMOCHEMICAL FIELD HERE
! =========================================

! SET PRODUCT TEMPERATURE
! -----------------------
! REACTANT TEMPERATURE SET IN CONTROL FILE
trinr = trin
trinp = 2300.0D0


! SET SPECIES MASS FRACTIONS
! --------------------------
! OVERRIDE MASS FRACTION VALUES SET IN CONTROL FILE

! REACTANTS
DO jspec = 1,nspm1
  yrinr(jspec) = zero
END DO
yrinr(1) = yrin(1)
yrinr(2) = yrin(2)

yrinr(nspec) = zero
DO jspec = 1,nspm1
  yrinr(nspec) = yrinr(nspec) + yrinr(jspec)
END DO
yrinr(nspec) = one - yrinr(nspec)

! PRODUCTS
DO jspec = 1,nspm1
  yrinp(jspec) = zero
END DO

yrinp(nspec) = zero
DO jspec = 1,nspm1
  yrinp(nspec) = yrinp(nspec) + yrinp(jspec)
END DO
yrinp(nspec) = one - yrinp(nspec)

! WRITE TO REPORT FILE
IF(iproc == 0)THEN

  OPEN(UNIT=ncrept,FILE=fnrept,STATUS='OLD',FORM='FORMATTED')

! FIND EOF
  DO
    READ(ncrept,9000,END=1000)
  END DO
  1000 BACKSPACE(ncrept)

  WRITE(ncrept,*)'Scalar field initialisation report'
  WRITE(ncrept,*)'----------------------------------'
  WRITE(ncrept,*)

  WRITE(ncrept,*)'FLAMIN: reactant mass fractions:'
  DO jspec = 1,nspec
    WRITE(ncrept,'(I5,1PE15.7)')jspec,yrinr(jspec)
  END DO
  WRITE(ncrept,*)

  WRITE(ncrept,*)'FLAMIN: product mass fractions:'
  DO jspec = 1,nspec
    WRITE(ncrept,'(I5,1PE15.7)')jspec,yrinp(jspec)
  END DO
  WRITE(ncrept,*)

  WRITE(ncrept,*)'FLAMIN: reactant and product temperatures:'
  WRITE(ncrept,'(2(1PE15.7))')trinr,trinp
  WRITE(ncrept,*)

  WRITE(ncrept,9900)cldash
  WRITE(ncrept,*)

  CLOSE(ncrept)

END IF


! SET REACTION PROGRESS VARIABLE
! ------------------------------
! INITIAL RADIAL MASS FLUX
! EQUAL TO UNBURNED DENSITY TIMES LAMINAR BURNING VELOCITY
!        TIMES FLAME LEADING EDGE RADIUS
argmnt = two*cinfle - one
rinfle = rlocat + rthick*erfinv(argmnt)
dinfle = drin
flxmas = rinfle*dinfle*uinfle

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
  rcoord = xcoord*xcoord + ycoord*ycoord
  rcoord = SQRT(rcoord)

  argmnt = (rcoord-rlocat)/rthick

! SIMPLE 1D LEFT-FACING ERROR FUNCTION PROFILE
  crin(jcell) = half*(one+erfunc(argmnt))

! SIMPLE 1D RIGHT-FACING ERROR FUNCTION PROFILE
!  CRIN(JCELL) = HALF*(ONE+ERFUNC(-ARGMNT))


! SET REACTANT SPECIES MASS FRACTIONS
! -----------------------------------
  yrun(nspec,jcell) = zero
  DO jspec = 1, nspm1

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
  rcgmix = zero
  DO jspec = 1,nspec
    rcgmix = rcgmix + rgspec(jspec)*yrun(jspec,jcell)
  END DO

  drun(jcell) = prin/(rcgmix*trun(jcell))

  ovrcrd = zero
  IF(rcoord > zero)ovrcrd = one/rcoord
  uradil = ovrcrd*flxmas/drun(jcell)
  uradil = uradil - uinfle*rinfle*ovrcrd
  cosang = xcoord*ovrcrd
  sinang = ycoord*ovrcrd
  urun(1,jcell) = uradil*cosang
  urun(2,jcell) = uradil*sinang

END DO

! =============================================================================


RETURN

9000  FORMAT(a)
9900  FORMAT(a79)

END SUBROUTINE flamin
