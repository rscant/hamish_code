SUBROUTINE ppthrm

! *****************************************************************************

! PPTHRM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! PREPROCESSES THERMO DATA FOR PPCHKN

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use com_ppchkn
! -----------------------------------------------------------------------------


! EXTERNAL FUNCTIONS
! ==================
CHARACTER*50 :: allcap
EXTERNAL allcap
LOGICAL :: chkstr
EXTERNAL chkstr


! LOCAL DATA
! ==========
INTEGER :: ispec,ntspec
CHARACTER (LEN=50) :: errstr
CHARACTER :: charth
LOGICAL :: flnspc(nspcmx),flinth(nspcmx)
LOGICAL :: fltall,fldbas


! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------
ntspec = 0
fltall = .false.
DO ispec = 1, nspec
  flnspc(ispec) = .false.
END DO
fldbas = .false.

! =============================================================================

! READ THE INPUT FILE
! -------------------
CALL ppthin(ncinpt,flnspc,ntspec,fldbas,fltall)

DO ispec = 1, nspec
  flinth(ispec) = flnspc(ispec)
END DO

! =============================================================================

IF(ntspec < nspec)THEN

  IF(fltall)THEN
    errstr = 'THERMO ALL data: missing species:'
    CALL erhand(errstr,iefatl)
  ENDIF
  
! READ THE THERMO DATABASE FILE
! -----------------------------
  fldbas = .true.
  OPEN(UNIT=ncthmo,FILE=fnthmo,STATUS='OLD',FORM='FORMATTED',ERR=1040)
  CALL ppthin(ncthmo,flnspc,ntspec,fldbas,fltall)
  CLOSE(ncthmo)

ENDIF

! =============================================================================

! CHECK THAT ALL SPECIES HAVE THERMO DATA
ispec = 1
DO WHILE (ispec <= nspec)
  IF(.NOT.flnspc(ispec))THEN
    errstr = 'THERMO data: missing species:'
    CALL erhand(errstr,iefatl)
  ENDIF
  ispec = ispec + 1
END DO

! =============================================================================

! REPORT
WRITE(ncrept,*)'Species thermo list:'
WRITE(ncrept,*)'-------------------'
WRITE(ncrept,*)  &
'  No.     Species                Molar mass  Cp low T   Cp mid T    Cp high T'
DO ispec = 1, nspec
  charth = ' '
  IF(flinth(ispec))charth = '*'
  WRITE(ncrept,'(I5,2X,A1,4X,A16,2X,4F12.4)')  &
                 ispec,charth,spcsym(ispec),wmolar(ispec),  &
                 tintlo(1,ispec),tintlo(2,ispec),tinthi(2,ispec)
END DO
WRITE(ncrept,*)

RETURN

! =============================================================================

1040 errstr = 'Error opening thermo database file:'
CALL erhand(errstr,iefatl)

! =============================================================================

END SUBROUTINE ppthrm
