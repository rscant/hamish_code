SUBROUTINE rangeb(staray)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! RANGEB
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 27-APR-2012:  CREATED

! DESCRIPTION
! -----------
! GETS THE STATE OF UNIVARATE GAUSSIAN RANDOM NUMBER GENERATOR RANGAB
! INCLUDES THE STATE OF UNIVARATE UNIFORM RANDOM NUMBER GENERATOR RANUNB
! BASED ON NUMERICAL RECIPES ROUTINE 'RAN1'

! REFERENCES
! ----------
! NUMERICAL RECIPES, 1st Ed, CUP (1986), pp195-199

! *****************************************************************************


! PARAMETER
! =========
INTEGER, PARAMETER :: nstrmx = 102


! ARGUMENT
! ========
DOUBLE PRECISION, INTENT(OUT)            :: staray(nstrmx)


! SAVED DATA
! ==========
INTEGER, PARAMETER :: nshuff = 97
INTEGER :: intx1,intx2,intx3
DOUBLE PRECISION :: shuffl(nshuff)
COMMON/rancob/shuffl,intx1,intx2,intx3
DOUBLE PRECISION :: rsaved
LOGICAL :: rready
COMMON/grannb/rsaved,rready


! LOCAL DATA
! ==========
INTEGER :: ic


! BEGIN
! =====
DO ic = 1,nshuff
  staray(ic) = shuffl(ic)
END DO
staray(nshuff+1) = REAL(intx1)
staray(nshuff+2) = REAL(intx2)
staray(nshuff+3) = REAL(intx3)
staray(nshuff+4) = rsaved
staray(nshuff+5) = 0.0D0
IF(rready)staray(nshuff+5) = 1.0D0


RETURN
END SUBROUTINE rangeb
