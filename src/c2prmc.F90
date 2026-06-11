SUBROUTINE c2prmc(deval,ueval,teval,yeval,  &
                  ddval,udval,tdval,ydval,  &
                  udvalc,ydvalc,  &
                  cveval,rceval,heval,  &
                  d2val,u2val,e2val,y2val,t2val,p2val)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! C2PRMC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 24-FEB-2021:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES SECOND DERIVATIVES OF PRIMITIVE VARIABLES
! IN ANY DIRECTION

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
DOUBLE PRECISION, INTENT(IN)     :: ueval(ncmpmx)
DOUBLE PRECISION, INTENT(IN)     :: teval
DOUBLE PRECISION, INTENT(IN)     :: yeval(nspcmx)
DOUBLE PRECISION, INTENT(IN)     :: ddval(ncmpmx)
DOUBLE PRECISION, INTENT(IN)     :: udval(ncmpmx,ncmpmx)
DOUBLE PRECISION, INTENT(IN)     :: tdval(ncmpmx)
DOUBLE PRECISION, INTENT(IN)     :: ydval(nspcmx,ncmpmx)
DOUBLE PRECISION, INTENT(IN)     :: udvalc(ncmpmx,ncmpmx)
DOUBLE PRECISION, INTENT(IN)     :: ydvalc(nspcmx,ncmpmx)
DOUBLE PRECISION, INTENT(IN)     :: cveval
DOUBLE PRECISION, INTENT(IN)     :: rceval
DOUBLE PRECISION, INTENT(IN)     :: heval(nspcmx)
DOUBLE PRECISION, INTENT(IN)     :: d2val(ncmpmx,ncmpmx)
DOUBLE PRECISION, INTENT(IN OUT) :: u2val(ncmpmx,ncmpmx,ncmpmx)
DOUBLE PRECISION, INTENT(IN OUT) :: e2val(ncmpmx)
DOUBLE PRECISION, INTENT(IN OUT) :: y2val(nspcmx,ncmpmx)
DOUBLE PRECISION, INTENT(OUT)    :: t2val(ncmpmx)
DOUBLE PRECISION, INTENT(OUT)    :: p2val(ncmpmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: cvval(nspcmx),dcval(nspcmx)
DOUBLE PRECISION :: rgterm,ryterm,dcvmdx
DOUBLE PRECISION :: tdenom,ygterm,tcterm,tyterm
DOUBLE PRECISION :: ckterm,ukterm,roterm,ruterm,rkterm
DOUBLE PRECISION :: ovdens
INTEGER :: jspec,jcomp


! BEGIN
! =====

! =============================================================================

! RECIPROCAL DENSITY
ovdens = one/deval

! =============================================================================

! SPECIFIC HEAT CV AND T-DERIVATIVE
! FOR EACH SPECIES
CALL cvdval(teval,cvval,dcval)

! =============================================================================

! TEMPERATURE AND PRESSURE
tdenom = deval*cveval
ckterm = zero
ukterm = zero
roterm = zero
ruterm = zero
rkterm = half*(ueval(1)*ueval(1)  &
             + ueval(2)*ueval(2)  &
             + ueval(3)*ueval(3))

! RUN THROUGH ALL COMPONENTS
DO jcomp = 1, ncomp

  rgterm = zero
  ryterm = zero
  ygterm = zero
  tyterm = zero
  dcvmdx = zero

! RUN THROUGH ALL SPECIES
  DO jspec = 1, nspec

    rgterm = rgterm + rgspec(jspec)*y2val(jspec,jcomp)
    ryterm = ryterm + rgspec(jspec)*ydvalc(jspec,jcomp)

    ygterm = ygterm + (heval(jspec)-rgspec(jspec)*teval)*y2val(jspec,jcomp)

    tyterm  = tyterm + cvval(jspec)*ydvalc(jspec,jcomp)

    dcvmdx = dcvmdx + dcval(jspec)*tdval(jcomp)*yeval(jspec)  &
                    + cvval(jspec)*ydval(jspec,jcomp)

  END DO
! RUN THROUGH ALL SPECIES

  tyterm = tyterm*tdval(jcomp)

  dcvmdx = deval*dcvmdx + cveval*ddval(jcomp)

  tcterm = tdval(jcomp)*dcvmdx

  ckterm = udval(1,jcomp)*udvalc(1,jcomp)  &
         + udval(2,jcomp)*udvalc(2,jcomp)  &
         + udval(3,jcomp)*udvalc(3,jcomp)

  ukterm = ueval(1)*u2val(1,jcomp,jcomp)  &
         + ueval(2)*u2val(2,jcomp,jcomp)  &
         + ueval(3)*u2val(3,jcomp,jcomp)

  roterm = rkterm*d2val(jcomp,jcomp)

  ruterm = (ueval(1)*udval(1,jcomp)  &
         +  ueval(2)*udval(2,jcomp)  &
         +  ueval(3)*udval(3,jcomp))*ddval(jcomp)

! TEMPERATURE
  t2val(jcomp) = (e2val(jcomp) - ygterm - tcterm - tyterm  &
                - ckterm - ukterm + roterm + ruterm)/tdenom

! PRESSURE
  p2val(jcomp) = rgterm*teval  &
               + deval*rceval*t2val(jcomp) + two*ryterm*tdval(jcomp)

END DO
! RUN THROUGH ALL COMPONENTS

! =============================================================================

! U-VELOCITY
u2val(1,1,1) = (u2val(1,1,1) -  ueval(1)*d2val(1,1)  &
                             -  udval(1,1)*ddval(1)*two)*ovdens
u2val(1,2,2) = (u2val(1,2,2) -  ueval(1)*d2val(2,2)  &
                             -  udval(1,2)*ddval(2)*two)*ovdens
u2val(1,3,3) = (u2val(1,3,3) -  ueval(1)*d2val(3,3)  &
                             -  udval(1,3)*ddval(3)*two)*ovdens
u2val(1,1,2) = (u2val(1,1,2) -  ueval(1)*d2val(1,2)  &
                             -  udval(1,2)*ddval(1)  &
                             -  udval(1,1)*ddval(2))*ovdens
u2val(1,1,3) = (u2val(1,1,3) -  ueval(1)*d2val(1,3)  &
                             -  udval(1,3)*ddval(1)  &
                             -  udval(1,1)*ddval(3))*ovdens
u2val(1,2,3) = (u2val(1,2,3) -  ueval(1)*d2val(2,3)  &
                             -  udval(1,3)*ddval(2)  &
                             -  udval(1,2)*ddval(3))*ovdens
u2val(1,2,1) = u2val(1,1,2)
u2val(1,3,1) = u2val(1,1,3)
u2val(1,3,2) = u2val(1,2,3)

! V-VELOCITY
u2val(2,1,1) = (u2val(2,1,1) -  ueval(2)*d2val(1,1)  &
                             -  udval(2,1)*ddval(1)*two)*ovdens
u2val(2,2,2) = (u2val(2,2,2) -  ueval(2)*d2val(2,2)  &
                             -  udval(2,2)*ddval(2)*two)*ovdens
u2val(2,3,3) = (u2val(2,3,3) -  ueval(2)*d2val(3,3)  &
                             -  udval(2,3)*ddval(3)*two)*ovdens
u2val(2,1,2) = (u2val(2,1,2) -  ueval(2)*d2val(1,2)  &
                             -  udval(2,2)*ddval(1)  &
                             -  udval(2,1)*ddval(2))*ovdens
u2val(2,1,3) = (u2val(2,1,3) -  ueval(2)*d2val(1,3)  &
                             -  udval(2,3)*ddval(1)  &
                             -  udval(2,1)*ddval(3))*ovdens
u2val(2,2,3) = (u2val(2,2,3) -  ueval(2)*d2val(2,3)  &
                             -  udval(2,3)*ddval(2)  &
                             -  udval(2,2)*ddval(3))*ovdens
u2val(2,2,1) = u2val(2,1,2)
u2val(2,3,1) = u2val(2,1,3)
u2val(2,3,2) = u2val(2,2,3)

! W-VELOCITY
u2val(3,1,1) = (u2val(3,1,1) -  ueval(3)*d2val(1,1)  &
                             -  udval(3,1)*ddval(1)*two)*ovdens
u2val(3,2,2) = (u2val(3,2,2) -  ueval(3)*d2val(2,2)  &
                             -  udval(3,2)*ddval(2)*two)*ovdens
u2val(3,3,3) = (u2val(3,3,3) -  ueval(3)*d2val(3,3)  &
                             -  udval(3,3)*ddval(3)*two)*ovdens
u2val(3,1,2) = (u2val(3,1,2) -  ueval(3)*d2val(1,2)  &
                             -  udval(3,2)*ddval(1)  &
                             -  udval(3,1)*ddval(2))*ovdens
u2val(3,1,3) = (u2val(3,1,3) -  ueval(3)*d2val(1,3)  &
                             -  udval(3,3)*ddval(1)  &
                             -  udval(3,1)*ddval(3))*ovdens
u2val(3,2,3) = (u2val(3,2,3) -  ueval(3)*d2val(2,3)  &
                             -  udval(3,3)*ddval(2)  &
                             -  udval(3,2)*ddval(3))*ovdens
u2val(3,2,1) = u2val(3,1,2)
u2val(3,3,1) = u2val(3,1,3)
u2val(3,3,2) = u2val(3,2,3)

! =============================================================================

! SPECIES MASS FRACTION
DO jcomp = 1,ncomp
  DO jspec = 1,nspec
    y2val(jspec,jcomp) = (y2val(jspec,jcomp)  &
                       -  yeval(jspec)*d2val(jcomp,jcomp)  &
                       -  two*ddval(jcomp)*ydval(jspec,jcomp))*ovdens
  END DO
END DO

! =============================================================================


RETURN
END SUBROUTINE c2prmc
