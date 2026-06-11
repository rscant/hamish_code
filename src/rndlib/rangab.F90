FUNCTION rangab(iseed)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! RANGAB
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 21-JUL-2001:  CREATED
! 27-APR-2012:  RSC VARIANT FOR INLET BC TURBULENT VELOCITY FIELD

! DESCRIPTION
! -----------
! UNIVARIATE GAUSSIAN RANDOM NUMBER GENERATOR
! INITIALISED BY SUBROUTINE RANGIB

! REFERENCES
! ----------
! 1) NUMERICAL RECIPES pp196-197

! *****************************************************************************


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: one = 1.0D0
DOUBLE PRECISION, PARAMETER :: two = 2.0D0


! FUNCTION
! ========
DOUBLE PRECISION :: rangab


! ARGUMENT
! ========
INTEGER, INTENT(IN)                      :: iseed


! SAVED DATA
! ==========
DOUBLE PRECISION :: rsaved
LOGICAL :: rready
COMMON/grannb/rsaved,rready


! EXTERNAL FUNCTION
! =================
DOUBLE PRECISION :: ranunb
EXTERNAL ranunb


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rtemp1,rtemp2,rtsqrd


! BEGIN
! =====
IF(rready)THEN

! USE SAVED RANDOM VALUE
  rangab = rsaved
  rready = .false.

ELSE

! GENERATE A NEW PAIR OF RANDOM VALUES
  DO

    rtemp1 = ranunb(iseed)
    rtemp2 = ranunb(iseed)

    rtemp1 = two*rtemp1 - one
    rtemp2 = two*rtemp2 - one

    rtsqrd = rtemp1*rtemp1 + rtemp2*rtemp2

    IF(rtsqrd < one)EXIT

  END DO

  rtsqrd = SQRT(-two*LOG(rtsqrd)/rtsqrd)
  rtemp1 = rtemp1*rtsqrd
  rsaved = rtemp2*rtsqrd

  rangab = rtemp1
  rready = .true.

END IF


RETURN
END FUNCTION rangab
