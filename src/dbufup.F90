SUBROUTINE dbufup(datary,mdaray,nstart,nfinis,nbuffd)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-24  Time: 16:33:35

! *****************************************************************************

! DBUFUP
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
! BUFFERS UP PHYSICAL DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========

DOUBLE PRECISION, INTENT(OUT) :: datary(mdaray)
INTEGER, INTENT(IN OUT)       :: mdaray
INTEGER, INTENT(IN)           :: nstart
INTEGER, INTENT(IN)           :: nfinis
INTEGER, INTENT(OUT)          :: nbuffd




! LOCAL DATA
! ==========
INTEGER :: jcell,jspec,jcount


! BEGIN
! =====

! =============================================================================

! BUFFER UP DATA
jcount = 0
DO jcell = nstart, nfinis
  jcount = jcount + 1
  datary(jcount) = drun(jcell)
END DO
DO jcell = nstart, nfinis
  jcount = jcount + 1
  datary(jcount) = urun(1,jcell)
  jcount = jcount + 1
  datary(jcount) = urun(2,jcell)
  jcount = jcount + 1
  datary(jcount) = urun(3,jcell)
END DO
DO jcell = nstart, nfinis
  jcount = jcount + 1
  datary(jcount) = erun(jcell)
END DO
DO jcell = nstart, nfinis
  DO jspec = 1, nspec
    jcount = jcount + 1
    datary(jcount) = yrun(jspec,jcell)
  END DO
END DO
nbuffd = jcount

! =============================================================================


RETURN
END SUBROUTINE dbufup
