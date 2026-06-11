SUBROUTINE pdtran

! *****************************************************************************

! PDTRAN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! PREPROCESSES MOLECULAR DIFFUSION DATA FOR PPDUCK

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_diffin
use com_ppdcom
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
LOGICAL :: flnspc(nspcmx),flinth(nspcmx)
LOGICAL :: fltall,fldbas


! BEGIN
! =====

! =============================================================================

! REPORT
WRITE(ncrept,*)'Read the diffusion data:'
WRITE(ncrept,*)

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

! READ THE CHEMKIN TRANSPORT FILE
! -------------------------------
IF(fltran)THEN

! DIAGNOSTICS
  WRITE(6,*)'PDTRAN chemkin',fltran,ntspec

  OPEN(UNIT=nctran,FILE=fntran,STATUS='OLD',FORM='FORMATTED',ERR=1050)
  CALL pdtrin(nctran,flnspc,ntspec,fldbas,fltall)
  CLOSE(nctran)

  DO ispec = 1, nspec
    flinth(ispec) = flnspc(ispec)
  END DO

END IF

! =============================================================================

IF(ntspec < nspec)THEN

! DIAGNOSTICS
  WRITE(6,*)'PDTRAN transport',fltran,ntspec

! READ THE TRANSPORT DATABASE FILE
! --------------------------------
  fldbas = .true.
  OPEN(UNIT=ncdiff,FILE=fndiff,STATUS='OLD',FORM='FORMATTED',ERR=1020)
  CALL pdtrin(ncdiff,flnspc,ntspec,fldbas,fltall)
  CLOSE(ncdiff)

ENDIF

! =============================================================================

! DIAGNOSTICS
WRITE(6,*)'PDTRAN',nspec
DO ispec = 1, nspec
  WRITE(6,*)ispec,flnspc(ispec)
END DO

! CHECK THAT ALL SPECIES HAVE TRANSPORT DATA
ispec = 1
DO WHILE (ispec <= nspec)
  IF(.NOT.flnspc(ispec))THEN
    errstr = 'TRANSPORT data: missing species:'
    CALL erhand(errstr,iefatl)
  ENDIF
  ispec = ispec + 1
END DO

! =============================================================================

! CONVERSION FACTORS
! ------------------
CALL pdconv

! =============================================================================

! REPORT
WRITE(ncrept,*)'Transport data list:'
WRITE(ncrept,*)'-------------------'
WRITE(ncrept,*)  &
'No.  Species         Geom L-J depth   L-J diam    Dipole mom  Polar       Rot'
DO ispec = 1, nspec
  WRITE(ncrept,'(I3,3X,A16,1X,I2,5(1PE12.4))')  &
                 ispec,spcsym(ispec),imgeom(ispec),  &
                 epsokb(ispec),sigmad(ispec),dimomu(ispec),  &
                 polalf(ispec),zedrot(ispec)
END DO
WRITE(ncrept,*)

RETURN

! =============================================================================

1020 errstr = 'Error opening transport database file:'
CALL erhand(errstr,iefatl)
1050 errstr = 'Error opening CHEMKIN transport file:'
CALL erhand(errstr,iefatl)

! =============================================================================

END SUBROUTINE pdtran
