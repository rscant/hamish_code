SUBROUTINE dmstat

! *****************************************************************************

! DMSTAT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 08-SEP-2025:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! DYNAMIC MEMORY ALLOCATION
! QUASI-STATIC MEMORY ALLOCATION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========


! LOCAL DATA
! ==========
INTEGER istat


! =============================================================================

! BEGIN
! =====

! =============================================================================

! RUN VARIABLES

ALLOCATE(drun(nsizmx), STAT=istat)
IF(istat /= 0)CALL erhand('dmstat','allocation failure for drun.',4)

ALLOCATE(erun(nsizmx), STAT=istat)
IF(istat /= 0)CALL erhand('dmstat','allocation failure for erun.',4)

ALLOCATE(urun(ncmpmx,nsizmx), STAT=istat)
IF(istat /= 0)CALL erhand('dmstat','allocation failure for urun.',4)

ALLOCATE(yrun(nspcmx,nsizmx), STAT=istat)
IF(istat /= 0)CALL erhand('dmstat','allocation failure for yrun.',4)

ALLOCATE(trun(nsizmx), STAT=istat)
IF(istat /= 0)CALL erhand('dmstat','allocation failure for trun.',4)

ALLOCATE(prun(nsizmx), STAT=istat)
IF(istat /= 0)CALL erhand('dmstat','allocation failure for prun.',4)

ALLOCATE(srun(nsizmx), STAT=istat)
IF(istat /= 0)CALL erhand('dmstat','allocation failure for srun.',4)

! MORTON CODE ARRAY
ALLOCATE(nmcode(nsizmx), STAT=istat)
IF(istat /= 0)CALL erhand('dmstat','allocation failure for nmcode.',4)

! =============================================================================


RETURN
END SUBROUTINE dmstat
