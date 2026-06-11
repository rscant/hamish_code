SUBROUTINE enthpy(dlocal,tlocal,hlocal)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! ENTHPY
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 12-MAR-2008:  CREATED
! 27-JAN-2011:  RSC UPDATED TO DO ALL SPECIES AT ONCE
! 30-SEP-2014:  RSC UPDATED FOR WENO

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES SPECIES ENTHALPY
! USING POLYNOMIAL DATA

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
DOUBLE PRECISION, INTENT(IN)  :: tlocal
DOUBLE PRECISION, INTENT(OUT) :: hlocal(nspcmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: store1
INTEGER :: itint
INTEGER :: jspec,jcp


! =============================================================================

! BEGIN
! =====

! DENSITY INCLUDED FOR USE IN A MORE GENERAL EOS
! PLACEHOLDER FOR NOW
store1 = dlocal

! =============================================================================

! RUN THROUGH ALL SPECIES
! CP POLYNOMIALS FITTED TO A SINGLE INTERVAL
itint = 1
DO jspec = 1, nspec

! EVALUATE THE SPECIES ENTHALPIES
  store1 = amasch(ncpoly(itint,jspec),itint,jspec)
  DO jcp = ncpom1(itint,jspec),1,-1
    store1 = amasch(jcp,itint,jspec) + store1*tlocal
  END DO
  hlocal(jspec) = amasch(ncenth(itint,jspec),itint,jspec) + store1*tlocal

END DO
! RUN THROUGH ALL SPECIES

! =============================================================================


RETURN
END SUBROUTINE enthpy
