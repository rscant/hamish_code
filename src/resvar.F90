SUBROUTINE resvar

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! RESVAR
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 14-AUG-2010:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! RESTORES THE RHS VARIABLES AFTER MESH ADAPTION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: jcell,jspec


! BEGIN
! =====

! =============================================================================

! RESTORE THE RHS VARIABLES
! RESTORE THE SAVED-SOLUTION VALUES
! REINITIALISE THE ERROR ARRAYS
DO jcell = 1,ncell

  drhs(jcell) = drun(jcell)
  dsav(jcell) = drun(jcell)
  derr(jcell) = zero

  urhs(1,jcell) = urun(1,jcell)
  usav(1,jcell) = urun(1,jcell)
  uerr(1,jcell) = zero

  urhs(2,jcell) = urun(2,jcell)
  usav(2,jcell) = urun(2,jcell)
  uerr(2,jcell) = zero

  urhs(3,jcell) = urun(3,jcell)
  usav(3,jcell) = urun(3,jcell)
  uerr(3,jcell) = zero

  erhs(jcell) = erun(jcell)
  esav(jcell) = erun(jcell)
  eerr(jcell) = zero

  DO jspec = 1,nspec

    yrhs(jspec,jcell) = yrun(jspec,jcell)
    ysav(jspec,jcell) = yrun(jspec,jcell)
    yerr(jspec,jcell) = zero

  END DO

END DO

! =============================================================================


RETURN
END SUBROUTINE resvar
