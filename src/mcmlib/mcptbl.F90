SUBROUTINE mcptbl(mcode,ntable,ntsize,incode)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCPTBL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 05-SEP-2008:  CREATED
! 15-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 26-JUL-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! INSERTS A MORTON CODE INTO THE PARTITION INTERVAL TABLE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN)     :: mcode
INTEGER(KIND=int64), INTENT(IN OUT) :: ntable(0:ntsize)
INTEGER, INTENT(IN)                 :: ntsize
INTEGER, INTENT(IN)                 :: incode


! BEGIN
! =====

! =============================================================================

! INSERT INTO THE TABLE
! ---------------------
ntable(incode) = mcode

! =============================================================================


RETURN
END SUBROUTINE mcptbl
