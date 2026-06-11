PROGRAM pphfit

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PPFLTR
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-MAY-2017:  CREATED

! DESCRIPTION
! -----------
! FILTERS THE THERMOCHEMICAL DATA
! TO USE ONLY A SINGLE TEMPERATURE INTERVAL

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_pphfit
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
! NONE


! BEGIN
! =====

! =============================================================================

! ANNOUNCEMENT
! ------------
WRITE(ncrept,*)'=========================================='
WRITE(ncrept,*)
WRITE(ncrept,*)'PPHFIT: thermo data refitting preprocessor'
WRITE(ncrept,*)
WRITE(ncrept,*)'=========================================='
WRITE(ncrept,*)

! =============================================================================

! INITIALISATION
! ==============
! READ THE THERMOCHEMICAL DATA
CALL chmfin

! FILTER THE THERMOCHEMICAL DATA
CALL trefit

! OUTPUT THE THERMOCHEMICAL DATA
CALL chmout

! =============================================================================


STOP
END PROGRAM pphfit
