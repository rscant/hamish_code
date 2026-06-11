SUBROUTINE releaf

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! RELEAF
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 02-OCT-2008:  CREATED
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CONNECTS THE CELLS TO THE OCTREE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun
INTEGER :: incode
CHARACTER (LEN=1) :: chattr


! BEGIN
! =====

! RUN THROUGH ALL SURVIVING CHILDREN
DO incode = 1,nncode

! FETCH THE M-CODE
  CALL mcrtrv(mcrun,nmcode,nsizmx,incode)

! CONNECT A CELL
  CALL ocleaf(nochld,cocode,noctmx,mcrun,incode,chattr)

END DO

! =============================================================================


RETURN
END SUBROUTINE releaf
