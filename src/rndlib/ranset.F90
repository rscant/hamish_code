SUBROUTINE ranset(staray)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! RANSET
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 27-APR-2012:  CREATED

! DESCRIPTION
! -----------
! SETS THE STATE OF UNIVARATE UNIFORM RANDOM NUMBER GENERATOR RANUNI
! BASED ON NUMERICAL RECIPES ROUTINE 'RAN1'

! REFERENCES
! ----------
! NUMERICAL RECIPES, 1st Ed, CUP (1986), pp195-199

! *****************************************************************************


! PARAMETER
! =========
INTEGER, PARAMETER :: nstrmx = 100


! ARGUMENT
! ========
DOUBLE PRECISION, INTENT(IN)             :: staray(nstrmx)


! SAVED DATA
! ==========
INTEGER, PARAMETER :: nshuff = 97
INTEGER :: intx1,intx2,intx3
DOUBLE PRECISION :: shuffl(nshuff)
COMMON/rancom/shuffl,intx1,intx2,intx3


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


RETURN
END SUBROUTINE ranset
