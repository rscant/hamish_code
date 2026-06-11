SUBROUTINE bcpres(jindex,gbcloc,btime,pbcval,pconst)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! BCPRES
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-JUN-2020:  CREATED
! 27-MAY-2021:  RSC MODIFIED FOR OPTIONAL CIRCULAR/SPHERICAL FLAME CASE
! 02-DEC-2024:  RSC BUG FIX GLOBAL DOMAIN LENGTH

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! IMPOSES BC FOR PRESSURE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! DOUBLE PRECISION rparm1,vparm1,vparm2
! PARAMETER(rparm1 = 2.5D-3)
! PARAMETER(vparm1 = 2.963D0, vparm2 = 3.353D0)


! ARGUMENTS
! =========
INTEGER, INTENT(IN)           :: jindex
DOUBLE PRECISION, INTENT(IN)  :: gbcloc(ncmpmx)
DOUBLE PRECISION, INTENT(IN)  :: btime
DOUBLE PRECISION, INTENT(OUT) :: pbcval
DOUBLE PRECISION, INTENT(OUT) :: pconst


! LOCAL DATA
! ==========
DOUBLE PRECISION :: bltime,cbcsiz,xcoord,ycoord,zcoord
! DOUBLE PRECISION urefer,xrefer,yrefer,rrefer,rfactr
INTEGER :: jbcell,jbface,jblevl


! =============================================================================

! BEGIN
! =====

! BC CELL DATA
jbcell = nbccel(jindex)
jbface = nbcfac(jindex)
jblevl = nlevel(jbcell)

! BC TIME
bltime = btime

! BC COORDINATES
cbcsiz = hcsize(jblevl)
xcoord = bcoord(1,jindex) + gbcloc(1)*cbcsiz
ycoord = bcoord(2,jindex) + gbcloc(2)*cbcsiz
zcoord = bcoord(3,jindex) + gbcloc(3)*cbcsiz

!C     REFERENCE RADIUS
! RSC BUG FIX GLOBAL DOMAIN LENGTH
!! rrefer = half*xgdlen*SQRT(two)
! rrefer = half*xgphyr*SQRT(two)

!C     REFERENCE VELOCITY
! urefer = vparm1*rparm1/rrefer

!C     COORDINATES
! RSC BUG FIX GLOBAL DOMAIN LENGTH
!! xrefer = xcoord - half*xgdlen
!! yrefer = ycoord - half*ygdlen
! xrefer = xcoord - half*xgphyr
! yrefer = ycoord - half*ygphyr
! rfactr = xrefer*xrefer + yrefer*yrefer
! rfactr = one - rrefer*rrefer/rfactr

! PRESSURE AT INFINITY
! pbcval = pbcset(jbface) + half*drin*urefer*urefer*rfactr
pbcval = pbcset(jbface)
pconst = pbcnst(jbface)

! =============================================================================


RETURN
END SUBROUTINE bcpres
