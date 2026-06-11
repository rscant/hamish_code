SUBROUTINE bcssym(ubppre,ubppim,ubpmre,ubpmim,  &
                  ubmpre,ubmpim,ubmmre,ubmmim,iklist)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! BCSSYM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 24-JUL-2020:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! TURBULENT INLET BOUNDARY CONDITIONS
! APPLIES SYMMETRY CONDITIONS AND DIVERGENCE-FREE PROJECTION
! TO THE FOURIER-SPACE VELOCITY COMPONENTS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN OUT) :: ubppre(ncmpmx)
DOUBLE PRECISION, INTENT(IN OUT) :: ubppim(ncmpmx)
DOUBLE PRECISION, INTENT(OUT)    :: ubpmre(ncmpmx)
DOUBLE PRECISION, INTENT(OUT)    :: ubpmim(ncmpmx)
DOUBLE PRECISION, INTENT(OUT)    :: ubmpre(ncmpmx)
DOUBLE PRECISION, INTENT(OUT)    :: ubmpim(ncmpmx)
DOUBLE PRECISION, INTENT(OUT)    :: ubmmre(ncmpmx)
DOUBLE PRECISION, INTENT(OUT)    :: ubmmim(ncmpmx)
INTEGER, INTENT(IN)              :: iklist


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rmode(ncmpmx,4)
DOUBLE PRECISION :: dtppre,dtpmre,dtmpre,dtmmre
DOUBLE PRECISION :: dtppim,dtpmim,dtmpim,dtmmim
DOUBLE PRECISION :: dotden
INTEGER :: kmode(ncmpmx)
INTEGER :: ksqrd
INTEGER :: jcomp,jdftc


! BEGIN
! =====

! =============================================================================

! INITIALISE MODE ARRAY
DO jdftc = 1, 4
  DO jcomp = 1, ncomp
    rmode(jcomp,jdftc) = zero
  END DO
END DO

! FOURIER-SPACE SYMMETRIES
kmode(1) = kmlist(1,iklist)
kmode(2) = kmlist(2,iklist)
kmode(3) = kmlist(3,iklist)
IF(kmode(1) == 0)THEN

  DO jcomp = 1, ncomp
    ubmmre(jcomp) = zero
    ubmpre(jcomp) = zero
    ubmmim(jcomp) = zero
    ubmpim(jcomp) = zero
  END DO

END IF

IF(kmode(2) == 0)THEN

  DO jcomp = 1, ncomp
    ubmmre(jcomp) = zero
    ubmpre(jcomp) = zero
    ubmmim(jcomp) = zero
    ubmpim(jcomp) = zero
  END DO

END IF

IF(kmode(3) == 0)THEN

  DO jcomp = 1, ncomp
    ubmmre(jcomp) = zero
    ubpmre(jcomp) = zero
    ubmmim(jcomp) = zero
    ubpmim(jcomp) = zero
  END DO

END IF

! PROJECTION FOR DIVERGENCE-FREE VELOCITY FIELD
ksqrd = kmode(1)*kmode(1) + kmode(2)*kmode(2)  &
    + kmode(3)*kmode(3)
dotden = zero
IF(ksqrd > 0)dotden = one/REAL(ksqrd)
DO jcomp = 1,ncomp
  rmode(jcomp,1) = REAL(kmode(jcomp))
  rmode(jcomp,2) = rmode(jcomp,1)
  rmode(jcomp,3) = rmode(jcomp,1)
  rmode(jcomp,4) = rmode(jcomp,1)
END DO
rmode(3,2) = -rmode(3,1)
rmode(2,3) = -rmode(2,1)
rmode(2,4) = -rmode(2,1)
rmode(3,4) = -rmode(3,1)
dtppre = (rmode(1,1)*ubppre(1)  &
       +  rmode(2,1)*ubppre(2)  &
       +  rmode(3,1)*ubppre(3))*dotden
dtppim = (rmode(1,1)*ubppim(1)  &
       +  rmode(2,1)*ubppim(2)  &
       +  rmode(3,1)*ubppim(3))*dotden
dtpmre = (rmode(1,2)*ubpmre(1)  &
       +  rmode(2,2)*ubpmre(2)  &
       +  rmode(3,2)*ubpmre(3))*dotden
dtpmim = (rmode(1,2)*ubpmim(1)  &
       +  rmode(2,2)*ubpmim(2)  &
       +  rmode(3,2)*ubpmim(3))*dotden
dtmpre = (rmode(1,3)*ubmpre(1)  &
       +  rmode(2,3)*ubmpre(2)  &
       +  rmode(3,3)*ubmpre(3))*dotden
dtmpim = (rmode(1,3)*ubmpim(1)  &
       +  rmode(2,3)*ubmpim(2)  &
       +  rmode(3,3)*ubmpim(3))*dotden
dtmmre = (rmode(1,4)*ubmmre(1)  &
       +  rmode(2,4)*ubmmre(2)  &
       +  rmode(3,4)*ubmmre(3))*dotden
dtmmim = (rmode(1,4)*ubmmim(1)  &
       +  rmode(2,4)*ubmmim(2)  &
       +  rmode(3,4)*ubmmim(3))*dotden
DO jcomp = 1, ncomp
  ubppre(jcomp) = ubppre(jcomp) - rmode(jcomp,1)*dtppre
  ubppim(jcomp) = ubppim(jcomp) - rmode(jcomp,1)*dtppim
  ubpmre(jcomp) = ubpmre(jcomp) - rmode(jcomp,2)*dtpmre
  ubpmim(jcomp) = ubpmim(jcomp) - rmode(jcomp,2)*dtpmim
  ubmpre(jcomp) = ubmpre(jcomp) - rmode(jcomp,3)*dtmpre
  ubmpim(jcomp) = ubmpim(jcomp) - rmode(jcomp,3)*dtmpim
  ubmmre(jcomp) = ubmmre(jcomp) - rmode(jcomp,4)*dtmmre
  ubmmim(jcomp) = ubmmim(jcomp) - rmode(jcomp,4)*dtmmim
END DO

! =============================================================================


RETURN
END SUBROUTINE bcssym
