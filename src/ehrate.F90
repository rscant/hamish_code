SUBROUTINE ehrate(xgpvol,ygpvol,zgpvol,  &
        tlocal,plocal,wmlocl,ylocal,erate)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! EHRATE
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 24-JUL-2010:  CREATED
! 06-AUG-2020:  RSC MODIFIED FOR THERMAL RADIATION
! 13-JAN-2022:  RSC MODIFIED FOR GAUSSIAN HEAT SOURCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES HEAT SOURCE TERM

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: xepeak = 3.0D-2
DOUBLE PRECISION, PARAMETER :: yepeak = 2.0D-2
DOUBLE PRECISION, PARAMETER :: zepeak = 0.0D0
DOUBLE PRECISION, PARAMETER :: tepeak = 5.0D-3

DOUBLE PRECISION, PARAMETER :: xwidth = 2.0D-3
DOUBLE PRECISION, PARAMETER :: ywidth = 2.0D-3
DOUBLE PRECISION, PARAMETER :: zwidth = 2.0D-3
DOUBLE PRECISION, PARAMETER :: twidth = 1.0D-3

DOUBLE PRECISION, PARAMETER :: amplen = 5.0D8


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)  :: xgpvol
DOUBLE PRECISION, INTENT(IN)  :: ygpvol
DOUBLE PRECISION, INTENT(IN)  :: zgpvol
DOUBLE PRECISION, INTENT(IN)  :: tlocal
DOUBLE PRECISION, INTENT(IN)  :: plocal
DOUBLE PRECISION, INTENT(IN)  :: wmlocl
DOUBLE PRECISION, INTENT(IN)  :: ylocal(nspcmx)
DOUBLE PRECISION, INTENT(OUT) :: erate


! LOCAL DATA
! ==========
DOUBLE PRECISION :: argmnt
! DOUBLE PRECISION argmnx,argmny,argmnz


! BEGIN
! =====

! =============================================================================

! INITIALISE
erate = zero

! THERMAL RADIATION
IF(flradn)CALL radcal(tlocal,plocal,wmlocl,ylocal,erate)

! =============================================================================

! INITIALISE HEAT SOURCE
argmnt = xgpvol
argmnt = ygpvol
argmnt = zgpvol

! =============================================================================

!! GAUSSIAN HEAT SOURCE
! argmnx = (xgpvol - xepeak)/xwidth
! argmnx = half*argmnx*argmnx
! argmny = (ygpvol - yepeak)/ywidth
! argmny = half*argmny*argmny
! argmnz = (zgpvol - zepeak)/zwidth
! argmnz = half*argmnz*argmnz
! argmnz = zero
! argmnt = (rktime - tepeak)/twidth
! argmnt = half*argmnt*argmnt

! argmnt = argmnt + argmnx + argmny + argmnz

! erate = amplen*EXP(-argmnt)

! =============================================================================


RETURN
END SUBROUTINE ehrate
