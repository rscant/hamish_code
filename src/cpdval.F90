SUBROUTINE cpdval(tlocal,ylocal,cpdloc)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CPDVAL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 19-MAR-2021:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES TEMPERATURE DERIVATIVE OF MIXTURE SPECIFIC HEAT CAPACITY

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
DOUBLE PRECISION, INTENT(IN)  :: ylocal(nspcmx)
DOUBLE PRECISION, INTENT(OUT) :: cpdloc


! LOCAL DATA
! ==========
DOUBLE PRECISION :: fornow
INTEGER :: itint
INTEGER :: jspec,jcp


! =============================================================================

! BEGIN
! =====

! RUN THROUGH ALL SPECIES
cpdloc = zero

! CP POLYNOMIALS FITTED TO A SINGLE INTERVAL
itint = 1
DO jspec = 1, nspec

  fornow = amascp(ncpoly(itint,jspec),itint,jspec)
  fornow = REAL(ncpom1(itint,jspec))*fornow
  DO jcp = ncpom1(itint,jspec),2,-1
    fornow = REAL(jcp-1)*amascp(jcp,itint,jspec) + fornow*tlocal
  END DO
  cpdloc = cpdloc + ylocal(jspec)*fornow

END DO
! RUN THROUGH ALL SPECIES

! =============================================================================


RETURN
END SUBROUTINE cpdval
