SUBROUTINE octwig(nochld,cocode,nocsiz,mcode,incell,chattr)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! OCTWIG
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 02-FEB-2016:  CREATED
! 14-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! ADDS A NEW CELL ADDRESS (LEAF) AT THE LOCATION SPECIFIED
! BY THE GIVEN MORTON CODE
! OVERWRITING AN EXISTING "OUT" OR "UNSET" STATUS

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
INTEGER, INTENT(IN)               :: incell
CHARACTER (LEN=1), INTENT(OUT)    :: chattr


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
! ERROR CONDITION
  chattr = cheror
CASE (chtwig)
! TWIG - CHILD IS A LEAF CONTAINING THE ADDRESS OF A CELL
  chattr = chtwig
CASE (choutc)
! OUT - BRANCH IS OUTSIDE THE DOMAIN
! ADD A NEW LEAF
  nochld(ichild,ioctnt) = incell
  cocode(ichild,ioctnt) = chtwig
  chattr = chnrml
CASE (chparl)
! PARALLEL - BRANCH IS ON A REMOTE PROCESSOR
  chattr = chparl
CASE (chunst)
! UNSET - BRANCH HAS NOT YET GROWN
! ADD A NEW LEAF
  nochld(ichild,ioctnt) = incell
  cocode(ichild,ioctnt) = chtwig
  chattr = chnrml
CASE DEFAULT
! ERROR CONDITION
  chattr = cheror
END SELECT

! =============================================================================


RETURN
END SUBROUTINE octwig
