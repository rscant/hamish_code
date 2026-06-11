SUBROUTINE ppmech

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PPMECH
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 27-JUL-2002:  CREATED

! DESCRIPTION
! -----------
! PREPROCESSES CHEMICAL MECHANISM DATA FOR PPCHEM

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_chemin
use com_ppccom
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
CHARACTER (LEN=80) :: aline,endlin
CHARACTER (LEN=50) :: errstr


! BEGIN
! =====

! =============================================================================

! READ THE MECHANISM FILE
! -----------------------
OPEN(UNIT=ncmech,FILE=fnmech,STATUS='OLD',FORM='FORMATTED', ERR=1000)

! FIVE LINES OF COMMENT ARE IGNORED
! ---------------------------------
READ(ncmech,'(A)',END=1010)aline
WRITE(ncrept,'(A)')aline
READ(ncmech,'(A)',END=1010)aline
WRITE(ncrept,'(A)')aline
READ(ncmech,'(A)',END=1010)aline
WRITE(ncrept,'(A)')aline
READ(ncmech,'(A)',END=1010)aline
WRITE(ncrept,'(A)')aline
READ(ncmech,'(A)',END=1010)aline
WRITE(ncrept,'(A)')aline
WRITE(ncrept,*)

! =============================================================================

! PROCESS THE SPECIES LIST
! ------------------------
CALL ppmspc

! =============================================================================

! PROCESS THE THIRD BODY LIST
! ---------------------------
CALL ppmbdy

! =============================================================================

! PROCESS THE MECHANISM LIST
! --------------------------
CALL ppmmec

! =============================================================================

! APPLY CONVERSION FACTORS TO THE REACTION RATE DATA
! ------------------------ TO THE REACTION RATE DATA
CALL ppmrcf

! =============================================================================

! READ THE LAST LINE AND CLOSE THE MECHANISM FILE
! -----------------------------------------------
READ(ncmech,'(A)',END=1010)endlin
CLOSE(ncmech)

! =============================================================================

! MECHANISM FILE ERROR HANDLER
GO TO 1020
1000  errstr = 'error opening mechanism file'
CALL erhand(errstr,iefatl)
1010  errstr = 'unexpected end of mechanism file'
CALL erhand(errstr,iefatl)
1020  CONTINUE
! END OF MECHANISM FILE ERROR HANDLER

! =============================================================================


RETURN
END SUBROUTINE ppmech
