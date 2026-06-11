SUBROUTINE rieman(devall,uevall,pevall,yevall,gammal,aevall,  &
                  devalr,uevalr,pevalr,yevalr,gammar,aevalr,  &
                  devalf,uevalf,pevalf,yevalf,idirn)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! RIEMAN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 19-OCT-2014:  CREATED
! 28-FEB-2025:  RSC RENO+ IMPLEMENTATION

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! PRIMITIVE VARIABLE RIEMANN SOLVER
! ASSUMES SUBSONIC FLOW

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)  :: devall
DOUBLE PRECISION, INTENT(IN)  :: uevall(ncmpmx)
DOUBLE PRECISION, INTENT(IN)  :: pevall
DOUBLE PRECISION, INTENT(IN)  :: yevall(nspcmx)
DOUBLE PRECISION, INTENT(IN)  :: gammal
DOUBLE PRECISION, INTENT(IN)  :: aevall
DOUBLE PRECISION, INTENT(IN)  :: devalr
DOUBLE PRECISION, INTENT(IN)  :: uevalr(ncmpmx)
DOUBLE PRECISION, INTENT(IN)  :: pevalr
DOUBLE PRECISION, INTENT(IN)  :: yevalr(nspcmx)
DOUBLE PRECISION, INTENT(IN)  :: gammar
DOUBLE PRECISION, INTENT(IN)  :: aevalr
DOUBLE PRECISION, INTENT(OUT) :: devalf
DOUBLE PRECISION, INTENT(OUT) :: uevalf(ncmpmx)
DOUBLE PRECISION, INTENT(OUT) :: pevalf
DOUBLE PRECISION, INTENT(OUT) :: yevalf(nspcmx)
INTEGER, INTENT(IN)           :: idirn


! LOCAL DATA
! ==========
DOUBLE PRECISION :: dlstar,drstar
DOUBLE PRECISION :: pestar,uestar
DOUBLE PRECISION :: charcl,charcr,charsm,charmm

DOUBLE PRECISION :: uefacs,uefacl,uefacr
INTEGER :: jspec


! BEGIN
! =====

! RSC 28-FEB-2025
! ENSURE INTERFACE COMPATIBILITY WITH GG RIEMAN SOLVER
uefacs = gammal
uefacs = gammar

! =============================================================================

! VALUES IN STAR REGION
! ---------------------
charcl = devall*aevall
charcr = devalr*aevalr
charsm = charcl + charcr
charmm = charcl*charcr

pestar = charcr*pevall + charcl*pevalr  &
    + charmm*(uevall(idirn) - uevalr(idirn))
pestar = pestar/charsm

uestar = charcl*uevall(idirn) + charcr*uevalr(idirn) + pevall - pevalr
uestar = uestar/charsm

dlstar = devall + (pestar - pevall)/(aevall*aevall)
drstar = devalr + (pestar - pevalr)/(aevalr*aevalr)

! =============================================================================

! SAMPLE THE SOLUTION
! -------------------
pevalf = pestar

uefacs = SIGN(one,uestar)
uefacl = half*(ABS(uefacs) + uefacs)
uefacr = half*(ABS(uefacs) - uefacs)

devalf = uefacl*dlstar + uefacr*drstar

uevalf(1) = uefacl*uevall(1) + uefacr*uevalr(1)
uevalf(2) = uefacl*uevall(2) + uefacr*uevalr(2)
uevalf(3) = uefacl*uevall(3) + uefacr*uevalr(3)
uevalf(idirn) = uestar

DO jspec = 1, nspec
  yevalf(jspec) = uefacl*yevall(jspec) + uefacr*yevalr(jspec)
END DO

! =============================================================================


RETURN
END SUBROUTINE rieman
