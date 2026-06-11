SUBROUTINE fndchk

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! FNDCHK
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 23-SEP-2012:  CREATED
! 28-JUL-2023:  RSC SIMPLIFIED FILE NAME FORMAT
! 30-SEP-2024:  RSC MODIFIED FOR PPDUCK

! DESCRIPTION
! -----------
! CHECKS FILES FOR PPDUCK

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_diffin
use com_ppdcom
! -----------------------------------------------------------------------------


! BEGIN
! =====

! =============================================================================

! GET THE FILENAMES AND CHECK THE FILES
! -------------------------------------
OPEN(UNIT=ncspec,FILE=fnspec,STATUS='OLD',FORM='FORMATTED', ERR=1000)
CLOSE(ncspec)

OPEN(UNIT=ncthmo,FILE=fnthmo,STATUS='OLD',FORM='FORMATTED', ERR=1010)
CLOSE(ncthmo)

OPEN(UNIT=ncdiff,FILE=fndiff,STATUS='OLD',FORM='FORMATTED', ERR=1020)
CLOSE(ncdiff)

OPEN(UNIT=nccoll,FILE=fncoll,STATUS='OLD',FORM='FORMATTED', ERR=1030)
CLOSE(nccoll)

OPEN(UNIT=ncoutp,FILE=fnoutp,STATUS='UNKNOWN',FORM='FORMATTED', ERR=1040)

INQUIRE(FILE=fntran,EXIST=fltran)
IF(fltran)THEN
  OPEN(UNIT=nctran,FILE=fntran,STATUS='OLD',FORM='FORMATTED', ERR=1050)
  CLOSE(nctran)
END IF

! FILENAME ERROR HANDLER
GO TO 1100
1000  WRITE(ncrept,*)'Error opening species data file:'
WRITE(ncrept,*)fnspec
WRITE(ncrept,*)'- exiting from PPDUCK'
WRITE(ncrept,*)
STOP
1010  WRITE(ncrept,*)'Error opening thermochemical data file:'
WRITE(ncrept,*)fnthmo
WRITE(ncrept,*)'- exiting from PPDUCK'
WRITE(ncrept,*)
STOP
1020  WRITE(ncrept,*)'Error opening diffusion data file:'
WRITE(ncrept,*)fndiff
WRITE(ncrept,*)'- exiting from PPDUCK'
WRITE(ncrept,*)
STOP
1030  WRITE(ncrept,*)'Error opening collision integral data file:'
WRITE(ncrept,*)fncoll
WRITE(ncrept,*)'- exiting from PPDUCK'
WRITE(ncrept,*)
STOP
1040  WRITE(ncrept,*)'Error opening output file:'
WRITE(ncrept,*)fnoutp
WRITE(ncrept,*)'- exiting from PPDUCK'
WRITE(ncrept,*)
STOP
1050  WRITE(ncrept,*)'Error opening CHEMKIN transport data file:'
WRITE(ncrept,*)fntran
WRITE(ncrept,*)'- exiting from PPDUCK'
WRITE(ncrept,*)
STOP
1100  CONTINUE
! END OF FILENAME ERROR HANDLER

! =============================================================================


RETURN
END SUBROUTINE fndchk
