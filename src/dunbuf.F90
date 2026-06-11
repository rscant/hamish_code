SUBROUTINE dunbuf(datary,mdaray,nstart,nfinis)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! DUNBUF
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
! UNBUFFERS PHYSICAL DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN) :: datary(mdaray)
INTEGER, INTENT(IN)          :: mdaray
INTEGER, INTENT(IN)          :: nstart
INTEGER, INTENT(IN)          :: nfinis


! LOCAL DATA
! ==========
INTEGER :: jcell,jspec,jcount


! BEGIN
! =====

! =============================================================================

! FILL ARRAY WITH DATA
jcount = 0
DO jcell = nstart, nfinis
  jcount = jcount + 1
  drun(jcell) = datary(jcount)
END DO
DO jcell = nstart, nfinis
  jcount = jcount + 1
  urun(1,jcell) = datary(jcount)
  jcount = jcount + 1
  urun(2,jcell) = datary(jcount)
  jcount = jcount + 1
  urun(3,jcell) = datary(jcount)
END DO
DO jcell = nstart, nfinis
  jcount = jcount + 1
  erun(jcell) = datary(jcount)
END DO
DO jcell = nstart, nfinis
  DO jspec = 1, nspec
    jcount = jcount + 1
    yrun(jspec,jcell) = datary(jcount)
  END DO
END DO

! =============================================================================


RETURN
END SUBROUTINE dunbuf
