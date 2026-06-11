SUBROUTINE octadd(nocpar,nochld,cocode,nocsiz,nochwm,mcode,chattr)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! OCTADD
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 14-JUL-2008:  CREATED
! 21-MAY-2011:  OCTAL STRING UPDATE
! 14-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! ADDS A NEW OCTANT AT THE ADDRESS SPECIFIED BY THE GIVEN MORTON CODE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_octlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN OUT)           :: nocpar(nocsiz)
INTEGER, INTENT(IN OUT)           :: nochld(0:7,0:nocsiz)
CHARACTER (LEN=1), INTENT(IN OUT) :: cocode(0:7,0:nocsiz)
INTEGER, INTENT(IN OUT)           :: nocsiz
INTEGER, INTENT(IN OUT)           :: nochwm
INTEGER(KIND=int64), INTENT(IN)   :: mcode
CHARACTER (LEN=1), INTENT(OUT)    :: chattr


! LOCAL DATA
! ==========
INTEGER :: moctal(niocmx)
INTEGER :: mlevel
INTEGER :: ioctnt,ilevel,ichild,iocnew,ichnew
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
  chattr = choutc
CASE (chparl)
! PARALLEL - BRANCH IS ON A REMOTE PROCESSOR
  chattr = chparl
CASE (chunst)
! UNSET - BRANCH HAS NOT YET GROWN
! ADD A NEW OCTANT
  nochwm = nochwm + 1
  iocnew = nochwm
  nochld(ichild,ioctnt) = iocnew
  cocode(ichild,ioctnt) = chnrml
  nocpar(iocnew) = ioctnt
  DO ichnew = 0,7
    nochld(ichnew,iocnew) = 0
    cocode(ichnew,iocnew) = chunst
  END DO
  chattr = chnrml
CASE DEFAULT
! ERROR CONDITION
  chattr = cheror
END SELECT

! =============================================================================


RETURN
END SUBROUTINE octadd
