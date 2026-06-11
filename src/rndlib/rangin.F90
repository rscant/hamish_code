SUBROUTINE rangin(iseed)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! RANGIN
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 21-JUL-2001:  CREATED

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
INTEGER, INTENT(IN OUT)                  :: iseed


! SAVED DATA
! ==========
DOUBLE PRECISION :: rsaved
LOGICAL :: rready
COMMON/granny/rsaved,rready


! BEGIN
! =====
CALL ranini(iseed)

rsaved = 0.0D0
rready = .false.


RETURN
END SUBROUTINE rangin
