SUBROUTINE cdprmc(deval,eeval,ueval,teval,yeval,  &
                  cveval,rceval,heval,  &
                  ddval,edval,udval,tdval,pdval,ydval)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CDPRMC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 12-JAN-2019:  CREATED
! 24-FEB-2021:  RSC MODIFIED FOR NSCBC DIFFUSION TERMS

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES DERIVATIVES OF PRIMITIVE VARIABLES
! FOR ALL DIRECTIONS
! INCLUDING PRESSURE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)     :: deval
DOUBLE PRECISION, INTENT(IN)     :: eeval
DOUBLE PRECISION, INTENT(IN)     :: ueval(ncmpmx)
DOUBLE PRECISION, INTENT(IN)     :: teval
DOUBLE PRECISION, INTENT(IN)     :: yeval(nspcmx)
DOUBLE PRECISION, INTENT(IN)     :: cveval
DOUBLE PRECISION, INTENT(IN)     :: rceval
DOUBLE PRECISION, INTENT(IN)     :: heval(nspcmx)
DOUBLE PRECISION, INTENT(IN)     :: ddval(ncmpmx)
DOUBLE PRECISION, INTENT(OUT)    :: edval(ncmpmx)
DOUBLE PRECISION, INTENT(IN OUT) :: udval(ncmpmx,ncmpmx)
DOUBLE PRECISION, INTENT(OUT)    :: tdval(ncmpmx)
DOUBLE PRECISION, INTENT(OUT)    :: pdval(ncmpmx)
DOUBLE PRECISION, INTENT(IN OUT) :: ydval(nspcmx,ncmpmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: ovdens,pkterm,ygterm,roterm,rkterm,rgterm,tdenom
INTEGER :: jspec,jcomp


! BEGIN
! =====

! =============================================================================

! RECIPROCAL DENSITY
ovdens = one/deval

! =============================================================================

! TEMPERATURE AND PRESSURE
! 24-FEB-2021:  RSC MODIFIED FOR NSCBC DIFFUSION TERMS
tdenom = deval*cveval
rkterm = half*(ueval(1)*ueval(1)  &
             + ueval(2)*ueval(2)  &
             + ueval(3)*ueval(3))

! RUN THROUGH ALL COMPONENTS
DO jcomp = 1, ncmpmx

  ygterm = zero
  rgterm = zero
  pkterm = zero
  roterm = zero

! RUN THROUGH ALL SPECIES
  DO jspec = 1, nspec

    rgterm = rgterm + rgspec(jspec)*ydval(jspec,jcomp)

    ygterm = ygterm + (heval(jspec) - rgspec(jspec)*teval)*ydval(jspec,jcomp)

    pkterm = ueval(1)*udval(1,jcomp)  &
           + ueval(2)*udval(2,jcomp)  &
           + ueval(3)*udval(3,jcomp)

    roterm = rkterm*ddval(jcomp)

  END DO
! RUN THROUGH ALL SPECIES

! TEMPERATURE
  tdval(jcomp) = (edval(jcomp) - ygterm - pkterm + roterm)/tdenom

! PRESSURE
  pdval(jcomp) = rgterm*teval + deval*rceval*tdval(jcomp)

END DO
! RUN THROUGH ALL COMPONENTS

! =============================================================================

! VELOCITY
udval(1,1) = (udval(1,1) - ueval(1)*ddval(1))*ovdens
udval(1,2) = (udval(1,2) - ueval(1)*ddval(2))*ovdens
udval(1,3) = (udval(1,3) - ueval(1)*ddval(3))*ovdens
udval(2,1) = (udval(2,1) - ueval(2)*ddval(1))*ovdens
udval(2,2) = (udval(2,2) - ueval(2)*ddval(2))*ovdens
udval(2,3) = (udval(2,3) - ueval(2)*ddval(3))*ovdens
udval(3,1) = (udval(3,1) - ueval(3)*ddval(1))*ovdens
udval(3,2) = (udval(3,2) - ueval(3)*ddval(2))*ovdens
udval(3,3) = (udval(3,3) - ueval(3)*ddval(3))*ovdens

! =============================================================================

! SPECIES MASS FRACTION
DO jcomp = 1,ncomp
  DO jspec = 1,nspec
    ydval(jspec,jcomp) = (ydval(jspec,jcomp)  &
                       -  yeval(jspec)*ddval(jcomp))*ovdens
  END DO
END DO

! =============================================================================

! INTERNAL ENERGY
edval(1) = (edval(1) - eeval*ddval(1))*ovdens
edval(2) = (edval(2) - eeval*ddval(2))*ovdens
edval(3) = (edval(3) - eeval*ddval(3))*ovdens

! =============================================================================


RETURN
END SUBROUTINE cdprmc
