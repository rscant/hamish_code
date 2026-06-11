SUBROUTINE inlist

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! INLIST
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 23-SEP-2002:  CREATED

! DESCRIPTION
! -----------
! INITIALISES LISTS AND TABLES FOR PPCHEM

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
INTEGER :: ispec
INTEGER :: istep
INTEGER :: ibody


! BEGIN
! =====

! =============================================================================

! INITIALISE THE STEP-SPECIES TABLES
! ----------------------------------
DO istep = 1,nstpmx
  DO ispec = 1,nspcmx
    nrtabl(ispec,istep) = 0
    nptabl(ispec,istep) = 0
  END DO
END DO

! INITIALISE THE STEP-COEFFICIENT TABLES
! --------------------------------------
DO istep = 1,nstpmx
  DO ispec = 1,nspcmx
    crtabl(ispec,istep) = zero
    cptabl(ispec,istep) = zero
  END DO
END DO

! INITIALISE THE THIRD BODY STEP LIST
! -----------------------------------
DO istep = 1,nstpmx
  mblist(istep) = 0
END DO

! INITIALISE THE GIBBS FUNCTION STEP LIST
! ---------------------------------------
ngibb = 0
DO istep = 1,nstpmx
  mglist(istep) = 0
END DO

! INITIALISE THE LINDEMANN FORM STEP LIST
! ---------------------------------------
nlind = 0
DO istep = 1,nstpmx
  mllist(istep) = 0
END DO

! INITIALISE THE TROE FORM STEP LIST
! ----------------------------------
ntroe = 0
DO istep = 1,nstpmx
  mtlist(istep) = 0
END DO

! INITIALISE THE SRI FORM STEP LIST
! ---------------------------------
nsrif = 0
DO istep = 1,nstpmx
  mslist(istep) = 0
END DO

! INITIALISE THE THIRD-BODY EFFICIENCY TABLE
! ------------------------------------------
DO ibody = 1,nbdymx
  DO ispec = 1,nspcmx
    effy3b(ispec,ibody) = one
  END DO
END DO

! =============================================================================


RETURN
END SUBROUTINE inlist
