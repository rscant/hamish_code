SUBROUTINE remdi2(marray,narray,nasize,n2sort)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! REMDI2
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 27-AUG-2014:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REMOVES DUPLICATE ENTRIES FROM A SORTED ARRAY OF INTEGERS
! AND AN AUXILIARY ARRAY OF INTEGERS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN OUT) :: marray(nasize)
INTEGER, INTENT(IN OUT) :: narray(nasize)
INTEGER, INTENT(IN)     :: nasize
INTEGER, INTENT(IN OUT) :: n2sort


! LOCAL DATA
! ==========
INTEGER :: jcell,jclm1,jdest


! BEGIN
! =====

! =============================================================================

IF(n2sort > 1)THEN

! =============================================================================

  jdest = 1

  DO jcell = 2, n2sort

    jclm1 = jcell - 1

    IF(marray(jclm1) /= marray(jcell))THEN

      jdest = jdest + 1

      IF(jdest /= jcell)THEN
        marray(jdest) = marray(jcell)
        narray(jdest) = narray(jcell)
      END IF

    END IF

  END DO

! =============================================================================

  n2sort = jdest

END IF

! =============================================================================


RETURN
END SUBROUTINE remdi2
