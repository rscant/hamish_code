SUBROUTINE flamin

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-29  Time: 10:02:29

! *****************************************************************************

! FLAMIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-DEC-2003:  CREATED FOR SENGA2
! 31-JUL-2010:  ADOPTED FOR HAMISH

! DESCRIPTION
! -----------
! SETS INITIAL THERMOCHEMICAL FIELD
! 2D ERROR FUNCTION VELOCITY PROFILE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! VELOCITY LAYER THICKNESS
DOUBLE PRECISION :: blayer
PARAMETER(blayer = 3.0D-1)


! FUNCTION
! ========
DOUBLE PRECISION :: erfunc
EXTERNAL erfunc


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcoord,ycoord,zcoord
INTEGER :: mcrun(nindmx)
INTEGER :: mlevel,mx,my,mz
INTEGER :: jcell
DOUBLE PRECISION :: bdelta,argmn1,argmn2



! BEGIN
! =====

! =============================================================================

! SPECIFY INITIAL THERMOCHEMICAL FIELD HERE
! =========================================

! SET VELOCITY PROFILE
! --------------------
DO jcell = 1, ncell

! LOCAL CELL-CENTRE COORDINATES
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  mlevel = nlevel(jcell)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  xcoord = (REAL(mx) + half)*hcsize(mlevel)
  ycoord = (REAL(my) + half)*hcsize(mlevel)
  zcoord = (REAL(mz) + half)*hcsize(mlevel)

! DOUBLE ERROR FUNCTION FOR Y-VELOCITY
  bdelta = blayer*ygdlen
  argmn1 = ycoord/bdelta
  argmn2 = (ygdlen - ycoord)/bdelta
  urun(1,jcell) = urin*erfunc(argmn1)*erfunc(argmn2)
  urun(2,jcell) = vrin
  urun(3,jcell) = wrin

END DO

! =============================================================================


RETURN
END SUBROUTINE flamin
