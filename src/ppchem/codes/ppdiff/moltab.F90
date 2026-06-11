SUBROUTINE moltab

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MOLTAB
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 07-SEP-2012:  CREATED

! DESCRIPTION
! -----------
! INITIALISES LISTS AND TABLES FOR PPDIFF

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_diffin
use com_ppdcom
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: ispec,jspec
INTEGER :: icoef


! BEGIN
! =====

! =============================================================================

! CONSTANTS
! ---------
pi = two*two*ATAN(one)
twopi = two*pi
rootpi = SQRT(pi)
rootwo = SQRT(two)

! =============================================================================

! REFERENCE TEMPERATURE
! ---------------------
trefgb = 3.0D2

! =============================================================================

! INITIALISE THE BINARY DIFFUSION COEFFICIENT TABLE
! -------------------------------------------------
DO jspec = 1,nspcmx
  DO ispec = 1,nspcmx
    DO icoef = 1,ndcfmx

      diffco(icoef,ispec,jspec) = zero

    END DO
  END DO
END DO

! INITIALISE THE VISCOSITY COEFFICIENT TABLE
! ------------------------------------------
DO ispec = 1,nspcmx
  DO icoef = 1,nvcfmx

    viscco(icoef,ispec) = zero

  END DO
END DO

! INITIALISE THE CONDUCTIVITY COEFFICIENT TABLE
! ---------------------------------------------
DO ispec = 1,nspcmx
  DO icoef = 1,nccfmx

    condco(icoef,ispec) = zero

  END DO
END DO

! =============================================================================


RETURN
END SUBROUTINE moltab
