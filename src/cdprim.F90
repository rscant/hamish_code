SUBROUTINE cdprim(deval,eeval,ueval,teval,yeval,cveval,rceval,  &
                  ddval,edval,udval,tdval,pdval,ydval,idirn)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CDPRIM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-MAR-2017:  CREATED
! 31-JUL-2020:  RSC MODIFIED FOR MIXTURE AVERAGED TRANSPORT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES DERIVATIVES OF PRIMITIVE VARIABLES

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
DOUBLE PRECISION, INTENT(IN)     :: ddval(ncmpmx)
DOUBLE PRECISION, INTENT(OUT)    :: edval
DOUBLE PRECISION, INTENT(IN OUT) :: udval(ncmpmx,ncmpmx)
DOUBLE PRECISION, INTENT(OUT)    :: tdval
DOUBLE PRECISION, INTENT(OUT)    :: pdval
DOUBLE PRECISION, INTENT(IN OUT) :: ydval(nspcmx)
INTEGER, INTENT(IN)              :: idirn


! LOCAL DATA
! ==========
DOUBLE PRECISION :: heval(nspcmx)
DOUBLE PRECISION :: ovdens,pkterm,rgterm,ygterm,roterm,tdenom
INTEGER :: jspec


! BEGIN
! =====

! =============================================================================

! SPECIES GRADIENT TERM FOR TEMPERATURE
CALL enthpy(deval,teval,heval)
rgterm = zero
ygterm = zero
DO jspec = 1, nspec

  rgterm = rgterm + rgspec(jspec)*ydval(jspec)

  ygterm = ygterm + (heval(jspec) - rgspec(jspec)*teval)*ydval(jspec)

END DO

! KE TERM FOR TEMPERATURE
pkterm = ueval(1)*udval(1,idirn)  &
       + ueval(2)*udval(2,idirn)  &
       + ueval(3)*udval(3,idirn)

! DENSITY TERM FOR TEMPERATURE
roterm = half*(ueval(1)*ueval(1)  &
             + ueval(2)*ueval(2)  &
             + ueval(3)*ueval(3))*ddval(idirn)

! DENOMINATOR FOR TEMPERATURE
tdenom = deval*cveval

! TEMPERATURE
tdval  = (edval - ygterm - pkterm + roterm)/tdenom

! PRESSURE
pdval  = rgterm*teval + deval*rceval*tdval

! VELOCITY
ovdens = one/deval
udval(1,1) = (udval(1,1) - ueval(1)*ddval(1))*ovdens
udval(1,2) = (udval(1,2) - ueval(1)*ddval(2))*ovdens
udval(1,3) = (udval(1,3) - ueval(1)*ddval(3))*ovdens
udval(2,1) = (udval(2,1) - ueval(2)*ddval(1))*ovdens
udval(2,2) = (udval(2,2) - ueval(2)*ddval(2))*ovdens
udval(2,3) = (udval(2,3) - ueval(2)*ddval(3))*ovdens
udval(3,1) = (udval(3,1) - ueval(3)*ddval(1))*ovdens
udval(3,2) = (udval(3,2) - ueval(3)*ddval(2))*ovdens
udval(3,3) = (udval(3,3) - ueval(3)*ddval(3))*ovdens

! SPECIES MASS FRACTION
DO jspec = 1,nspec
  ydval(jspec) = (ydval(jspec) - yeval(jspec)*ddval(idirn))*ovdens
END DO

! INTERNAL ENERGY
edval = (edval - eeval*ddval(idirn))*ovdens

! =============================================================================


RETURN
END SUBROUTINE cdprim
