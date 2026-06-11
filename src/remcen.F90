SUBROUTINE remcen(narray,icspec,nasize,n2sort)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! REMCEN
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
! REMOVES THE SPECIFIED VALUE FROM A SORTED ARRAY OF INTEGERS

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
INTEGER, INTENT(IN)     :: icspec
INTEGER, INTENT(IN)     :: nasize
INTEGER, INTENT(IN OUT) :: n2sort


! LOCAL DATA
! ==========
INTEGER :: jcell,jdest


! BEGIN
! =====

! =============================================================================

IF(n2sort > 0)THEN

! =============================================================================

  jdest = 0

  DO jcell = 1, n2sort

    IF(icspec /= narray(jcell))THEN

      jdest = jdest + 1

      IF(jdest /= jcell)THEN
        narray(jdest) = narray(jcell)
      END IF

    END IF

  END DO

! =============================================================================

  n2sort = jdest

END IF

! =============================================================================


RETURN
END SUBROUTINE remcen
