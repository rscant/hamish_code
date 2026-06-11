SUBROUTINE octadl(nocpar,nochld,cocode,nocsiz,nochwm,mcode,nrlevl,chattr)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! OCTADL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 31-AUG-2008:  CREATED
! 21-MAY-2011:  OCTAL STRING UPDATE
! 02-FEB-2016:  RSC MODIFIED FOR MULTIPLE OCTREES
! 14-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! ADDS A NEW OCTANT AT THE ADDRESS SPECIFIED BY THE GIVEN MORTON CODE
! AT THE SPECIFIED LEVEL
! SETS THE ATTRIBUTES OF ALL THE NEW BRANCHES TO THE SPECIFIED VALUE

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
INTEGER, INTENT(IN)               :: nrlevl
CHARACTER (LEN=1), INTENT(IN OUT) :: chattr


! LOCAL DATA
! ==========
INTEGER :: moctal(niocmx)
INTEGER :: ioctnt,ilevel,ichild,iocnew,ichnew
CHARACTER (LEN=1) :: cattrb


! BEGIN
! =====

! =============================================================================

! CONVERT MORTON CODE TO OCTAL STRING
CALL mcci2o(mcode,moctal)

! =============================================================================

! MOVE UP THE OCTREE FROM THE ROOT
ilevel = 0
ichild = 0
ioctnt = 0
DO WHILE (ilevel < nrlevl)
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
CASE DEFAULT
! ADD A NEW OCTANT
  nochwm = nochwm + 1
  iocnew = nochwm
  nochld(ichild,ioctnt) = iocnew
  cocode(ichild,ioctnt) = chnrml
  nocpar(iocnew) = ioctnt
  DO ichnew = 0,7
    nochld(ichnew,iocnew) = 0
    cocode(ichnew,iocnew) = chattr
  END DO
END SELECT

! =============================================================================


RETURN
END SUBROUTINE octadl
