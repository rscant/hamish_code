SUBROUTINE rangib(iseed)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! RANGIB
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 21-JUL-2001:  CREATED
! 27-APR-2012:  RSC UPDATE FOR HAMISH
! 27-APR-2012:  RSC VARIANT FOR INLET BC TURBULENT VELOCITY FIELD

! DESCRIPTION
! -----------
! UNIVARIATE GAUSSIAN RANDOM NUMBER GENERATOR
! INITIALISATION ROUTINE

! REFERENCES
! ----------
! 1) NUMERICAL RECIPES pp196-197

! *****************************************************************************


! ARGUMENT
! ========
INTEGER, INTENT(IN)                      :: iseed


! SAVED DATA
! ==========
DOUBLE PRECISION :: rsaved
LOGICAL :: rready
COMMON/grannb/rsaved,rready


! BEGIN
! =====
CALL raninb(iseed)

rsaved = 0.0D0
rready = .false.


RETURN
END SUBROUTINE rangib
