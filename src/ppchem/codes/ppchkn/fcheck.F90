SUBROUTINE fcheck

! *****************************************************************************

! FCHECK
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! CHECKS MECHANISM AND SPECIES FILES FOR PPCHKN

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use com_ppchkn
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
CHARACTER (LEN=50) :: errstr


! BEGIN
! =====

! =============================================================================

! CHECK AND OPEN THE FILES
! ------------------------
! INPUT FILE IN CHEMKIN FORMAT
OPEN(UNIT=ncinpt,FILE=fninpt,STATUS='OLD',FORM='FORMATTED',ERR=1010)

! REPORT FILE
OPEN(UNIT=ncrept,FILE=fnrept,STATUS='UNKNOWN',FORM='FORMATTED',ERR=1020)

! SPECIES FILE IN SENGA/HAMISH FORMAT
OPEN(UNIT=ncspec,FILE=fnspec,STATUS='UNKNOWN',FORM='FORMATTED',ERR=1030)

! MECHANISM FILE IN SENGA/HAMISH FORMAT
OPEN(UNIT=ncmech,FILE=fnmech,STATUS='UNKNOWN',FORM='FORMATTED',ERR=1040)

! THERMO FILE IN SENGA/HAMISH FORMAT
OPEN(UNIT=ncthrm,FILE=fnthrm,STATUS='UNKNOWN',FORM='FORMATTED',ERR=1050)

! CHEMISTRY FILE IN SENGA/HAMISH FORMAT
OPEN(UNIT=ncchem,FILE=fnchem,STATUS='UNKNOWN',FORM='FORMATTED',ERR=1060)

! =============================================================================

! FILE HEADERS
WRITE(ncrept,*)'*******************************************'
WRITE(ncrept,*)'**                                       **'
WRITE(ncrept,*)'**           PPCHKN report file          **'
WRITE(ncrept,*)'**                                       **'
WRITE(ncrept,*)'*******************************************'
WRITE(ncrept,*)

! =============================================================================

! INITIALISE GLOBAL COUNTERS
ilread = 0
ilcont = 0
  
! =============================================================================

RETURN

! =============================================================================

! FILENAME ERROR HANDLER
1010  errstr = 'Error opening input file:'
CALL erhand(errstr,iefatl)
1020  errstr = 'Error opening report file:'
CALL erhand(errstr,iefatl)
1030  errstr = 'Error opening species file:'
CALL erhand(errstr,iefatl)
1040  errstr = 'Error opening mechanism file:'
CALL erhand(errstr,iefatl)
1050  errstr = 'Error opening thermo file:'
CALL erhand(errstr,iefatl)
1060  errstr = 'Error opening chemistry file:'
CALL erhand(errstr,iefatl)

! =============================================================================

END SUBROUTINE fcheck
