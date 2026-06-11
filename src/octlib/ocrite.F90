SUBROUTINE ocrite(nocpar,nochld,cocode,nocsiz,nochwm)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! OCRITE
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 10-JUL-2008:  CREATED
! 02-FEB-2016:  RSC MODIFIED FOR MULTIPLE OCTREES
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! WRITES OUT THE OCTREE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_octlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN)                     :: nocpar(nocsiz)
INTEGER, INTENT(IN)                     :: nochld(0:7,0:nocsiz)
CHARACTER (LEN=1), INTENT(IN)           :: cocode(0:7,0:nocsiz)
INTEGER, INTENT(IN)                     :: nocsiz
INTEGER, INTENT(IN)                     :: nochwm


! LOCAL DATA
! ==========
INTEGER :: ioctet,ichild


! BEGIN
! =====

! =============================================================================

! WRITE OUT THE OCTREE
! --------------------
WRITE(6,'(I6)')nochwm

DO ioctet = 1,nochwm
  WRITE(6,'(2I6,8(X,A1,I6))')ioctet,nocpar(ioctet),  &
      (cocode(ichild,ioctet),nochld(ichild,ioctet),ichild=0,7)
END DO

! =============================================================================


RETURN
END SUBROUTINE ocrite
