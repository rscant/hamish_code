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
DOUBLE PRECISION :: phigrd,ystoic
PARAMETER(phigrd=2.0D0, ystoic=2.0D-2)

DOUBLE PRECISION :: ffrac
PARAMETER(ffrac=4.5D-1)

DOUBLE PRECISION :: wch4,wo2,wn2,airrat
PARAMETER(wch4=1.6D1, wo2=3.2D1, wn2=2.8D1, airrat=3.7619D0)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcoord,ycoord,zcoord
DOUBLE PRECISION :: smch4,smo2,smn2,stotal,phifun,rglocl
INTEGER :: mcrun(nindmx)
INTEGER :: mlevel,mx,my,mz
INTEGER :: jcell,jspec



! BEGIN
! =====

! =============================================================================

! SPECIFY INITIAL THERMOCHEMICAL FIELD HERE
! =========================================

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


RETURN
END SUBROUTINE flamin
