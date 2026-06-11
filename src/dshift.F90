SUBROUTINE dshift(ndcell,ntomov,nend)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! DSHIFT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-APR-2009:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! PARALLEL LOAD-BALANCING
! SHIFTS PHYSICAL DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN) :: ndcell
INTEGER, INTENT(IN) :: ntomov
INTEGER, INTENT(IN) :: nend


! LOCAL DATA
! ==========
INTEGER :: jcell,jdest,jspec


! BEGIN
! =====

! =============================================================================

IF(nend < 0)THEN

! =============================================================================

! SHIFT DATA LEFT
  DO jcell = ntomov+1, ndcell
    jdest = jcell - ntomov
    drun(jdest) = drun(jcell)
    urun(1,jdest) = urun(1,jcell)
    urun(2,jdest) = urun(2,jcell)
    urun(3,jdest) = urun(3,jcell)
    erun(jdest) = erun(jcell)
    DO jspec = 1, nspec
      yrun(jspec,jdest) = yrun(jspec,jcell)
    END DO
  END DO

! =============================================================================

ELSE

! =============================================================================

! SHIFT DATA RIGHT
  DO jcell = ndcell, 1, -1
    jdest = jcell + ntomov
    drun(jdest) = drun(jcell)
    urun(1,jdest) = urun(1,jcell)
    urun(2,jdest) = urun(2,jcell)
    urun(3,jdest) = urun(3,jcell)
    erun(jdest) = erun(jcell)
    DO jspec = 1, nspec
      yrun(jspec,jdest) = yrun(jspec,jcell)
    END DO
  END DO

! =============================================================================

END IF

! =============================================================================

RETURN
END SUBROUTINE dshift
