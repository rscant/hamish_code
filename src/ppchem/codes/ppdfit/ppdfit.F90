PROGRAM ppdfit

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PPDFIT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 10-SEP-2020:  CREATED

! DESCRIPTION
! -----------
! FILTERS THE MOLECULAR TRANSPORT DATA
! FOR GREATER COMPUTATIONAL EFFICIENCY
! IN SUBSEQUENT EVALUATION OF THE MIXTURE TRANSPORT COEFFICIENTS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_ppdfit
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
! NONE


! BEGIN
! =====

! =============================================================================

! ANNOUNCEMENT
! ------------
WRITE(ncrept,*)'============================================='
WRITE(ncrept,*)
WRITE(ncrept,*)'PPDFIT: molecular data refitting preprocessor'
WRITE(ncrept,*)
WRITE(ncrept,*)'============================================='
WRITE(ncrept,*)

! READ THE MOLECULAR TRANSPORT DATA
CALL difdin

! FILTER THE MOLECULAR TRANSPORT DATA
CALL diffit

! OUTPUT THE MOLECULAR TRANSPORT DATA
CALL difout

! =============================================================================


STOP
END PROGRAM ppdfit
