SUBROUTINE cvdval(tlocal,cvvloc,cvdloc)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CVDVAL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 10-MAR-2021:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES SPECIFIC HEAT CAPACITY CV
! AND ITS DERIVATIVE WRT TEMPERATURE
! FOR ALL SPECIES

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
DOUBLE PRECISION, INTENT(OUT) :: cvvloc(nspcmx)
DOUBLE PRECISION, INTENT(OUT) :: cvdloc(nspcmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: forval,fordrv
INTEGER :: itint
INTEGER :: jspec,jcp


! =============================================================================

! BEGIN
! =====

! SPECIES CV AND TEMPERATURE DERIVATIVE
! POLYNOMIALS FITTED TO A SINGLE INTERVAL
itint = 1
DO jspec = 1, nspec

  forval = amascv(ncpoly(itint,jspec),itint,jspec)
  fordrv = REAL(ncpom1(itint,jspec))*forval
  DO jcp = ncpom1(itint,jspec),2,-1
    forval = amascv(jcp,itint,jspec) + forval*tlocal
    fordrv = REAL(jcp-1)*amascv(jcp,itint,jspec) + fordrv*tlocal
  END DO
  cvvloc(jspec) = amascv(1,itint,jspec) + forval*tlocal
  cvdloc(jspec) = fordrv

END DO
! RUN THROUGH ALL SPECIES

! =============================================================================


RETURN
END SUBROUTINE cvdval
