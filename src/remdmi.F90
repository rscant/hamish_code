SUBROUTINE remdmi(marray,narray,nasize,n2sort)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! REMDMI
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 02-FEB-2016:  CREATED
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REMOVES DUPLICATE ENTRIES FROM A SORTED ARRAY OF M-CODES
! AND AN AUXILIARY ARRAY OF INTEGERS
! WHERE BOTH THE M-CODE AND THE INTEGER ARE DUPLICATES

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN OUT) :: marray(nasize)
INTEGER, INTENT(IN OUT)             :: narray(nasize)
INTEGER, INTENT(IN)                 :: nasize
INTEGER, INTENT(IN OUT)             :: n2sort


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun,mcprv
INTEGER :: jcell,jclm1,jdest,nmcomp


! BEGIN
! =====

! =============================================================================

IF(n2sort > 1)THEN

! =============================================================================

  jdest = 1

  DO jcell = 2, n2sort

    jclm1 = jcell - 1
    CALL mcrtrv(mcprv,marray,nasize,jclm1)
    CALL mcrtrv(mcrun,marray,nasize,jcell)
    CALL mccomp(mcprv,mcrun,nmcomp)
    IF(nmcomp /= 0)THEN

      jdest = jdest + 1

      IF(jdest /= jcell)THEN
        CALL mcmove(marray,nasize,jcell,jdest)
        narray(jdest) = narray(jcell)
      END IF

    ELSE

      IF(narray(jcell) /= narray(jclm1))THEN

        jdest = jdest + 1

        IF(jdest /= jcell)THEN
          CALL mcmove(marray,nasize,jcell,jdest)
          narray(jdest) = narray(jcell)
        END IF

      END IF

    END IF

  END DO

! =============================================================================

  n2sort = jdest

END IF

! =============================================================================


RETURN
END SUBROUTINE remdmi
