SUBROUTINE cpaval(tlocal,ylocal,cpsloc,cplocl,rglocl)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CPAVAL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 26-MAR-2021:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES SPECIES MASS SPECIFIC HEAT CAPACITY
! AND MIXTURE SPECIFIC HEAT CAPACITY
! AND MIXTURE GAS CONSTANT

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
DOUBLE PRECISION, INTENT(OUT) :: cpsloc(nspcmx)
DOUBLE PRECISION, INTENT(OUT) :: cplocl
DOUBLE PRECISION, INTENT(OUT) :: rglocl


! LOCAL DATA
! ==========
DOUBLE PRECISION :: fornow
INTEGER :: itint
INTEGER :: jspec,jcp


! =============================================================================

! BEGIN
! =====

! RUN THROUGH ALL SPECIES
cplocl = zero
rglocl = zero

! CP POLYNOMIALS FITTED TO A SINGLE INTERVAL
itint = 1
DO jspec = 1, nspec

  fornow = amascp(ncpoly(itint,jspec),itint,jspec)
  DO jcp = ncpom1(itint,jspec),1,-1
    fornow = amascp(jcp,itint,jspec) + fornow*tlocal
  END DO
  cpsloc(jspec) = fornow
  cplocl = cplocl + ylocal(jspec)*fornow
  rglocl = rglocl + ylocal(jspec)*rgspec(jspec)

END DO
! RUN THROUGH ALL SPECIES

! =============================================================================


RETURN
END SUBROUTINE cpaval
