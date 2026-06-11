SUBROUTINE remdin(narray,nasize,n2sort)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! REMDIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 22-MAR-2016:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REMOVES DUPLICATE ENTRIES FROM A SORTED ARRAY OF INTEGERS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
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

    IF(narray(jclm1) /= narray(jcell))THEN

      jdest = jdest + 1

      IF(jdest /= jcell)narray(jdest) = narray(jcell)

    END IF

  END DO

! =============================================================================

  n2sort = jdest

END IF

! =============================================================================


RETURN
END SUBROUTINE remdin
