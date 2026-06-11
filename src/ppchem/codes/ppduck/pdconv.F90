SUBROUTINE pdconv

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PDCONV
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
! CONVERSION FACTORS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_diffin
use com_ppdcom
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
INTEGER :: numstr
PARAMETER(numstr=50)


! EXTERNAL FUNCTION
! ==================
LOGICAL :: chkstr
EXTERNAL chkstr


! LOCAL DATA
! ==========
INTEGER :: lenstr(numstr)
INTEGER :: ispec
INTEGER :: nparse
INTEGER :: istr,istotl

CHARACTER (LEN=80) :: aline
CHARACTER (LEN=50) :: parstr(numstr)
CHARACTER (LEN=50) :: errstr

LOGICAL :: valids


! BEGIN
! =====

! =============================================================================

! CONVERSION FACTOR DEFAULT VALUES
! --------------------------------
cljp2k = 1.0D0
cljd2m = 1.0D-10
cdm2si = 3.1623D-25
cpl2m3 = 1.0D-30

! =============================================================================

! RUN THROUGH THE DIFFUSION DATABASE FILE
! ---------------------------------------
OPEN(unit=ncdiff,file=fndiff,status='OLD',FORM='formatted',ERR=1010)
DO

! READ THE FILE
  READ(ncdiff,'(A)',END=1020)aline
  nparse = LEN_TRIM(aline)
  CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
!  parstr(1) = ADJUSTL(parstr(1))
!  lenstr(1) = LEN_TRIM(parstr(1))
  IF(parstr(1)(1:lenstr(1)) == 'Conversion')EXIT

END DO

! =============================================================================

! READ THE CONVERSION FACTORS
! ---------------------------
READ(ncdiff,'(A)',END=1030)aline
nparse = LEN_TRIM(aline)
CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)

! CHECK NUMBER OF ITEMS
errstr = 'invalid conversion factor data format'
IF(numstr < 4)THEN
  CALL erhand(errstr,iefatl)
END IF

! ITEM 1: REAL NUMBER IN E FORMAT
valids = chkstr(parstr(1),lenstr(1),ichrno)
IF(valids)THEN
! CONVERSION FOR LENNARD-JONES POTENTIAL WELL DEPTH TO DEGREES KELVIN
  READ(parstr(1),*)cljp2k
ELSE
  CALL erhand(errstr,iefatl)
END IF

! ITEM 2: REAL NUMBER IN E FORMAT
valids = chkstr(parstr(2),lenstr(2),ichrno)
IF(valids)THEN
! CONVERSION FOR LENNARD-JONES COLLISION DIAMETER TO METRES
  READ(parstr(2),*)cljd2m
ELSE
  CALL erhand(errstr,iefatl)
END IF

! ITEM 3: REAL NUMBER IN E FORMAT
valids = chkstr(parstr(3),lenstr(3),ichrno)
IF(valids)THEN
! CONVERSION FOR DIPOLE MOMENT IN DEBYE
  READ(parstr(3),*)cdm2si
ELSE
  CALL erhand(errstr,iefatl)
END IF

! ITEM 4: REAL NUMBER IN E FORMAT
valids = chkstr(parstr(4),lenstr(4),ichrno)
IF(valids)THEN
! CONVERSION FOR POLARISABILITY TO CUBIC METRES
  READ(parstr(4),*)cpl2m3
ELSE
  CALL erhand(errstr,iefatl)
END IF

! =============================================================================

! END OF FILE: NO CONVERSION FACTORS FOUND: USE THE DEFAULT VALUES
1020  CONTINUE

! =============================================================================

! CLOSE THE DIFFUSION DATABASE FILE
! ---------------------------------
CLOSE(ncdiff)

! =============================================================================

! CONVERT UNITS TO SI
DO ispec = 1, nspec

  epsokb(ispec) = epsokb(ispec)*cljp2k
  sigmad(ispec) = sigmad(ispec)*cljd2m
  dimomu(ispec) = dimomu(ispec)*cdm2si
  polalf(ispec) = polalf(ispec)*cpl2m3

END DO

RETURN

! =============================================================================

! FILE ERROR HANDLER
1010 errstr = 'Error opening diffusion data file:'
CALL erhand(errstr,iefatl)
1030 errstr = 'Unexpected end of diffusion data file:'
CALL erhand(errstr,iefatl)
! END OF FILE ERROR HANDLER

! =============================================================================

END SUBROUTINE pdconv
