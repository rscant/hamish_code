SUBROUTINE ocrein(nocpar,nochld,cocode,nocsiz,nochwm)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! OCREIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 31-AUG-2008:  CREATED
! 02-FEB-2016:  RSC MODIFIED FOR MULTIPLE OCTREES
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REINITIALISES THE OCTREE
! NOTE THAT ALL ATTRIBUTES ARE SET TO "OUT"

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_octlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(OUT)                     :: nocpar(nocsiz)
INTEGER, INTENT(OUT)                     :: nochld(0:7,0:nocsiz)
CHARACTER (LEN=1), INTENT(OUT)           :: cocode(0:7,0:nocsiz)
INTEGER, INTENT(IN)                      :: nocsiz
INTEGER, INTENT(OUT)                     :: nochwm


! LOCAL DATA
! ==========
INTEGER :: ioctet,ichild


! BEGIN
! =====

! =============================================================================

! REPLANT THE OCTREE
! ------------------
! NOTIONAL ZEROTH OCTET
ioctet = 0
DO ichild = 0,7
  nochld(ichild,ioctet) = 1
  cocode(ichild,ioctet) = chunst
END DO

! OCTREE ROOT
ioctet = 1
nocpar(ioctet) = 0
DO ichild = 0,7
  nochld(ichild,ioctet) = 0
  cocode(ichild,ioctet) = choutc
END DO
nochwm = 1

! =============================================================================


RETURN
END SUBROUTINE ocrein
