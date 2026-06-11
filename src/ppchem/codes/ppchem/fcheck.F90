SUBROUTINE fcheck

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! FCHECK
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 23-SEP-2002:  CREATED
! 28-JUL-2023:  RSC SIMPLIFIED FILE NAME FORMAT

! DESCRIPTION
! -----------
! CHECKS MECHANISM AND SPECIES FILES FOR PPCHEM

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
CHARACTER (LEN=50) :: errstr


! BEGIN
! =====

! =============================================================================

! CHECK THE FILES
! ---------------
! RSC 28-JUL-2023 SIMPLIFIED FILE NAME FORMAT
OPEN(UNIT=ncmech,FILE=fnmech,STATUS='OLD',FORM='FORMATTED', ERR=1010)
CLOSE(ncmech)

OPEN(UNIT=ncthrm,FILE=fnthrm,STATUS='OLD',FORM='FORMATTED', ERR=1020)
CLOSE(ncthrm)

OPEN(UNIT=ncoutp,FILE=fnoutp,STATUS='UNKNOWN',FORM='FORMATTED', ERR=1030)
CLOSE(ncoutp)

! FILENAME ERROR HANDLER
GO TO 1040
1010  errstr = 'Error opening mechanism file:'
CALL erhand(errstr,iefatl)
1020  errstr = 'Error opening thermochemical data file:'
CALL erhand(errstr,iefatl)
1030  errstr = 'Error opening output file:'
CALL erhand(errstr,iefatl)
1040  CONTINUE
! END OF FILENAME ERROR HANDLER

! =============================================================================


RETURN
END SUBROUTINE fcheck
