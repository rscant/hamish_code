SUBROUTINE raninb(iseed)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! RANINB
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 24-AUG-1994:  CREATED
! 28-MAR-1997:  RSC UPDATE FOR SENGA
! 26-JUN-1999:  RSC MINOR UPDATESNGA
! 27-APR-2012:  RSC UPDATE FOR HAMISH
! 27-APR-2012:  RSC VARIANT FOR INLET BC TURBULENT VELOCITY FIELD

! DESCRIPTION
! -----------
! INITIALISES UNIVARATE UNIFORM RANDOM NUMBER GENERATOR RANUNB
! BASED ON NUMERICAL RECIPES ROUTINE 'RAN1'

! REFERENCES
! ----------
! NUMERICAL RECIPES, 1st Ed, CUP (1986), pp195-199

! *****************************************************************************


! PARAMETERS
! ==========
INTEGER, PARAMETER :: intm1 = 259200
INTEGER, PARAMETER :: inta1 = 7141
INTEGER, PARAMETER :: intc1 = 54773
INTEGER, PARAMETER :: intm2 = 134456
INTEGER, PARAMETER :: inta2 = 8121
INTEGER, PARAMETER :: intc2 = 28411
INTEGER, PARAMETER :: intm3 = 243000
INTEGER, PARAMETER :: inta3 = 4561
INTEGER, PARAMETER :: intc3 = 51349


! ARGUMENT
! ========
INTEGER, INTENT(IN)                      :: iseed


! SAVED DATA
! ==========
INTEGER, PARAMETER :: nshuff = 97
INTEGER :: intx1,intx2,intx3
DOUBLE PRECISION :: shuffl(nshuff)
COMMON/rancob/shuffl,intx1,intx2,intx3


! LOCAL DATA
! ==========
INTEGER :: ic


! BEGIN
! =====
intx1 = MOD(intc1+iseed,intm1)
intx1 = MOD(inta1*intx1+intc1,intm1)
intx2 = MOD(intx1,intm2)
intx1 = MOD(inta1*intx1+intc1,intm1)
intx3 = MOD(intx1,intm3)
DO ic = 1,nshuff
  intx1 = MOD(inta1*intx1+intc1,intm1)
  intx2 = MOD(inta2*intx2+intc2,intm2)
  shuffl(ic) = (REAL(intx1)+REAL(intx2)/REAL(intm2))/REAL(intm1)
END DO


RETURN
END SUBROUTINE raninb
