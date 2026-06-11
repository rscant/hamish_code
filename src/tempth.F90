SUBROUTINE tempth(dlocal,plocal,ylocal,tlocal)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! TEMPTH
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 29-SEP-2014:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES TEMPERATURE
! USING THERMAL EOS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)  :: dlocal
DOUBLE PRECISION, INTENT(IN)  :: plocal
DOUBLE PRECISION, INTENT(IN)  :: ylocal(nspcmx)
DOUBLE PRECISION, INTENT(OUT) :: tlocal


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rgcmix
INTEGER :: jspec


! BEGIN
! =====

! =============================================================================

! TEMPERATURE FROM THERMAL EOS
rgcmix = zero
DO jspec = 1,nspec
  rgcmix = rgcmix + ylocal(jspec)*rgspec(jspec)
END DO
rgcmix = dlocal*rgcmix
tlocal = plocal/rgcmix

! =============================================================================


RETURN
END SUBROUTINE tempth
