SUBROUTINE ocsatt(nochld,cocode,nocsiz,mcode,chattr)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! OCSATT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 21-JUN-2008:  CREATED
! 21-MAY-2011:  OCTAL STRING UPDATE
! 02-FEB-2016:  RSC MODIFIED FOR MULTIPLE OCTREES
! 14-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! SEARCHES THE LOCAL OCTREE USING A GIVEN MORTON CODE
! SETS THE GIVEN ATTRIBUTE AT THE LEVEL SPECIFIED BY THE MORTON CODE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_octlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN OUT)           :: nochld(0:7,0:nocsiz)
CHARACTER (LEN=1), INTENT(IN OUT) :: cocode(0:7,0:nocsiz)
INTEGER, INTENT(IN)               :: nocsiz
INTEGER(KIND=int64), INTENT(IN)   :: mcode
CHARACTER (LEN=1), INTENT(IN OUT) :: chattr


! LOCAL DATA
! ==========
INTEGER :: moctal(niocmx)
INTEGER :: mlevel
INTEGER :: ioctnt,ilevel,ichild
CHARACTER (LEN=1) :: cattrb


! BEGIN
! =====

! =============================================================================

! CONVERT MORTON CODE TO OCTAL STRING
CALL mcci2o(mcode,moctal)

! EXTRACT LEVEL
CALL mcglvl(mcode,mlevel)

! =============================================================================

! MOVE UP THE OCTREE FROM THE ROOT
ilevel = 0
ichild = 0
ioctnt = 0
DO WHILE (ilevel < mlevel)
  ioctnt = nochld(ichild,ioctnt)
  ilevel = ilevel + 1
  ichild = moctal(ilevel)
  cattrb = cocode(ichild,ioctnt)
  IF(cattrb /= chnrml)EXIT
END DO

SELECT CASE (cattrb)
CASE (chnrml)
! NORMAL BRANCH - SEARCH INCOMPLETE
  cocode(ichild,ioctnt) = chattr
CASE (chtwig)
! TWIG - CHILD IS A LEAF CONTAINING THE ADDRESS OF A CELL
  cocode(ichild,ioctnt) = chattr
CASE (choutc)
! OUT - BRANCH IS OUTSIDE THE DOMAIN
  cocode(ichild,ioctnt) = chattr
CASE (chparl)
! PARALLEL - BRANCH IS ON A REMOTE PROCESSOR
  cocode(ichild,ioctnt) = chattr
CASE (chunst)
! UNSET - BRANCH HAS NOT YET GROWN
  cocode(ichild,ioctnt) = chattr
CASE DEFAULT
! ERROR CONDITION
  chattr = cheror
END SELECT

! =============================================================================


RETURN
END SUBROUTINE ocsatt
