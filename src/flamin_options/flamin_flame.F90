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
! 28-DEC-2003:  CREATED FOr SENGA
! 15-JAN-2011:  RSC UPDATED FOR HAMISH
! 27-AUG-2024:  RSC UPDATE FIND EOF

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! SETS INITIAL THERMOCHEMICAL FIELD
! 1D LAMINAR FLAME PROFILE (LEFT OR RIGHT FACING)
! SPECIAL FOR 1-STEP CHEMISTRY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! ESTIMATED FLAME LOCATION AND THICKNESS
DOUBLE PRECISION :: xlocat,xthick,ylocat,ythick,zlocat,zthick
PARAMETER(xlocat = 8.0D-3, xthick = 1.0D-3)
PARAMETER(ylocat = 2.5D-4, ythick = 1.0D-5)
PARAMETER(zlocat = 2.5D-4, zthick = 1.0D-5)


! FUNCTION
! ========
DOUBLE PRECISION :: erfunc
EXTERNAL erfunc


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcoord,ycoord,zcoord,argmnt
DOUBLE PRECISION :: crin(nsizmx)
DOUBLE PRECISION :: yrinr(nspcmx),yrinp(nspcmx)
DOUBLE PRECISION :: trinr,trinp
DOUBLE PRECISION :: cmax
DOUBLE PRECISION :: rcgmix,flxmas,flxmom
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

! SET MAX PROGRESS VARIABLE
cmax = 9.0D-1


! SET SPECIES MASS FRACTIONS
! --------------------------
! OVERRIDE MASS FRACTION VALUES SET IN CONTROL FILE

! REACTANTS
yrinr(1) = one

yrinr(nspec) = zero
DO jspec = 1,nspm1
  yrinr(nspec) = yrinr(nspec) + yrinr(jspec)
END DO
yrinr(nspec) = one - yrinr(nspec)

! PRODUCTS
yrinp(1) = zero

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
flxmas = drin*urin
flxmom = flxmas*urin + prin
DO jcell = 1,ncell

! LOCAL CELL-CENTRE COORDINATES
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  mlevel = nlevel(jcell)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  xcoord = (REAL(mx) + half)*hcsize(mlevel)
  ycoord = (REAL(my) + half)*hcsize(mlevel)
  zcoord = (REAL(mz) + half)*hcsize(mlevel)

  argmnt = (xcoord-xlocat)/xthick
  argmnt = half*argmnt
  argmnt = argmnt*argmnt

! SIMPLE GAUSSIAN PROFILE
  crin(jcell) = cmax*EXP(-argmnt)

!C       SIMPLE 1D LEFT-FACING ERROR FUNCTION PROFILE
!  CRIN(JCELL) = HALF*(ONE+ERFUNC(ARGMNT))

!C       SIMPLE 1D RIGHT-FACING ERROR FUNCTION PROFILE
!  CRIN(IC) = HALF*(ONE+ERFUNC(-ARGMNT))


! SET SPECIES MASS FRACTION
! -------------------------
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
! SET PRESSURE ASSUMING CONSTANT MOMENTUM
! ------------
! INITIAL (INLET) VELOCITY SET IN CONTROL FILE
  rcgmix = zero
  DO jspec = 1,nspec
    rcgmix = rcgmix + rgspec(jspec)*yrun(jspec,jcell)
  END DO

  drun(jcell) = prin/(rcgmix*trun(jcell))

  urun(1,jcell) = flxmas/drun(jcell)

!  PRUN(JCELL) = FLXMOM - FLXMAS*URUN(1,JCELL)

END DO

! =============================================================================


RETURN

9000  FORMAT(a)
9900  FORMAT(a79)

END SUBROUTINE flamin
