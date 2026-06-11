SUBROUTINE inlist

! *****************************************************************************

! INLIST
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! INITIALISES LISTS AND TABLES FOR PPCHKN

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use com_ppchkn
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: ispec
INTEGER :: istep
INTEGER :: ibody


! BEGIN
! =====

! =============================================================================

! INITIALISE THE ELEMENT LIST
! ---------------------------
CALL elinit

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

! INITIALISE THE OTHER FORM STEP LIST
! -----------------------------------
nothr = 0
DO istep = 1,nstpmx
  molist(istep) = 0
END DO

! INITIALISE THE PLOG STEP LIST
! -----------------------------
nplog = 0
DO istep = 1,nstpmx
  mplist(istep) = 0
END DO

! INITIALISE THE THIRD-BODY EFFICIENCY TABLE
! ------------------------------------------
DO ibody = 1,nbdymx
  DO ispec = 1,nspcmx
    effy3b(ispec,ibody) = one
  END DO
END DO

! INITIALISE THE REFERENCE PRESSURE
! ---------------------------------
prefgb = 1.0D5

! -----------------------------------------
! INITIALISE THE DEFAULT CONVERSION FACTORS
! -----------------------------------------
! LENGTH, AMOUNT OF SUBSTANCE, TIME, TEMPERATURE, ENERGY
! cm-mol-s-K-cal TO m-kmol-s-K-J
rfconv(1) = 1.0D-2
rfconv(2) = 1.0D-3
rfconv(3) = 1.0D0
rfconv(4) = 1.0D0
rfconv(5) = 4.186798D0
rfunit(1) = rfconv(1)
rfunit(2) = rfconv(2)
rfunit(3) = rfconv(3)
rfunit(4) = rfconv(4)
rfunit(5) = rfconv(5)

! =============================================================================


RETURN
END SUBROUTINE inlist
