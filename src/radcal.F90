SUBROUTINE radcal(tlocal,plocal,wmlocl,ylocal,qtradn)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! RADCAL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 14-JUL-2013:  CREATED
! 06-AUG-2020:  RSC MODIFIED FOR HAMISH

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! RADIATION TREATMENT
! USING OPTICALLY THIN ASSUMPTION: Ju et al: JFM 342, 315-334, 1997.
! AFTER TOM DUNSTAN 2012

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)  :: tlocal
DOUBLE PRECISION, INTENT(IN)  :: plocal
DOUBLE PRECISION, INTENT(IN)  :: wmlocl
DOUBLE PRECISION, INTENT(IN)  :: ylocal(nspcmx)
DOUBLE PRECISION, INTENT(OUT) :: qtradn


! LOCAL DATA
! ==========
DOUBLE PRECISION :: plspec
INTEGER :: jspec,jcoeff


! BEGIN
! =====

! =============================================================================

! BUILD THE THERMAL RADIATION SOURCE TERM
! ---------------------------------------
qtradn = zero

! RUN THROUGH ALL RADIATING SPECIES
DO jspec = 1, nsprad

! PLANCK MEAN ABSORPTION COEFFICIENT OF EACH SPECIES
  plspec = akprad(nkprad(jspec),jspec)
  DO jcoeff = nkprm1(jspec),1,-1
    plspec = plspec*tlocal + akprad(jcoeff,jspec)
  END DO

! ADD THE SPECIES CONTRIBUTIONS
  qtradn = qtradn + plspec*ylocal(jspec)*ovwmol(jspec)

END DO
qtradn = plocal*wmlocl*qtradn

qtradn = foursb*qtradn*(trfrth - tlocal*tlocal*tlocal*tlocal)

! =============================================================================


RETURN
END SUBROUTINE radcal
