PROGRAM ppchem

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PPCHEM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 27-JUL-2002:  CREATED
! 28-JUL-2023:  RSC SIMPLIFIED FILE NAME FORMAT

! DESCRIPTION
! -----------
! PREPROCESSES CHEMICAL DATA FOR SENGA+

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_chemin
use com_ppccom
! -----------------------------------------------------------------------------


! BEGIN
! =====

! =============================================================================

! ANNOUNCEMENT
! ------------
WRITE(ncrept,*)'=============================='
WRITE(ncrept,*)
WRITE(ncrept,*)'PPCHEM: chemistry preprocessor'
WRITE(ncrept,*)
WRITE(ncrept,*)'=============================='
WRITE(ncrept,*)

! =============================================================================

! GET THE FILENAMES AND CHECK THE FILES
! -------------------------------------
CALL fcheck

! =============================================================================

! INITIALISE THE LISTS AND TABLES
! -------------------------------
CALL inlist

! =============================================================================

! PROCESS THE MECHANISM FILE
! --------------------------
CALL ppmech

! =============================================================================

! PROCESS THE SPECIES DATA
! ------------------------
CALL ppspec

! =============================================================================

! CREATE THE LISTS
! ----------------
CALL listem

! =============================================================================

! WRITE OUT THE LISTS
! -------------------
CALL output

! =============================================================================

STOP
END PROGRAM ppchem
