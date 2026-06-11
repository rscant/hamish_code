SUBROUTINE ranseb(staray)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! RANSEB
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 27-APR-2012:  CREATED

! DESCRIPTION
! -----------
! SETS THE STATE OF UNIVARATE GAUSSIAN RANDOM NUMBER GENERATOR RANGAB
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
DOUBLE PRECISION, INTENT(IN)             :: staray(nstrmx)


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
  shuffl(ic) = staray(ic)
END DO
intx1 = nint(staray(nshuff+1))
intx2 = nint(staray(nshuff+2))
intx3 = nint(staray(nshuff+3))
rsaved = staray(nshuff+4)
rready = .false.
IF(nint(staray(nshuff+5)) == 1)rready = .true.


RETURN
END SUBROUTINE ranseb
