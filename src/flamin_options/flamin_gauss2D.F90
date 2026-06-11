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
! 2D GAUSSIAN HOTSPOT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! PRESSURE PULSE AMPLITUDE
DOUBLE PRECISION :: trpeak
PARAMETER(trpeak = 1.0D-3)

! PRESSURE PULSE LOCATION AND THICKNESS
DOUBLE PRECISION :: xlocat,xthick,ylocat,ythick,zlocat,zthick
PARAMETER(xlocat = 8.0D-4, xthick = 5.0D-4)
PARAMETER(ylocat = 8.0D-4, ythick = 5.0D-4)
PARAMETER(zlocat = 8.0D-4, zthick = 5.0D-4)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcoord,ycoord,zcoord,argmnt,fornow
INTEGER :: mcrun(nindmx)
INTEGER :: mlevel,mx,my,mz
INTEGER :: jcell


! BEGIN
! =====

! =============================================================================

! SPECIFY INITIAL THERMOCHEMICAL FIELD HERE
! =========================================


! SET PRESSURE PROFILE
! --------------------
DO jcell = 1, ncell

! LOCAL CELL-CENTRE COORDINATES
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  mlevel = nlevel(jcell)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  xcoord = (REAL(mx) + half)*hcsize(mlevel)
  ycoord = (REAL(my) + half)*hcsize(mlevel)
  zcoord = (REAL(mz) + half)*hcsize(mlevel)

! GAUSSIAN FOR TEMPERATURE
! OR MASS FRACTION
  argmnt = zero
  fornow = (xcoord-xlocat)/xthick
  argmnt = argmnt + fornow*fornow
  fornow = (ycoord-ylocat)/ythick
  argmnt = argmnt + fornow*fornow
!  FORNOW = (ZCOORD-ZLOCAT)/ZTHICK
!  ARGMNT = ARGMNT + FORNOW*FORNOW
!  TRUN(JCELL) = TRIN + TRPEAK*EXP(-ARGMNT)
  yrun(1,jcell) = yrin(1) - trpeak*EXP(-argmnt)
  yrun(2,jcell) = yrin(2) + trpeak*EXP(-argmnt)

END DO

! =============================================================================


RETURN
END SUBROUTINE flamin
