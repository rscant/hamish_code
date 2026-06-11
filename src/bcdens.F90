SUBROUTINE bcdens(jindex,gbcloc,btime,dbcval,dconst)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! BCDENS
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 10-MAY-2009:  CREATED
! 11-JUN-2020:  RSC MODIFIED FOR NSCBC INFLOW

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! IMPOSES BC FOR DENSITY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN)           :: jindex
DOUBLE PRECISION, INTENT(IN)  :: gbcloc(ncmpmx)
DOUBLE PRECISION, INTENT(IN)  :: btime
DOUBLE PRECISION, INTENT(OUT) :: dbcval
DOUBLE PRECISION, INTENT(OUT) :: dconst


! LOCAL DATA
! ==========
DOUBLE PRECISION :: bltime,cbcsiz,xcoord,ycoord,zcoord
INTEGER :: jbcell,jbface,jblevl


! =============================================================================

! BEGIN
! =====

! BC CELL DATA
jbcell = nbccel(jindex)
jbface = nbcfac(jindex)
jblevl = nlevel(jindex)

! BC TIME
bltime = btime

! BC COORDINATES
cbcsiz = hcsize(jblevl)
xcoord = bcoord(1,jindex) + gbcloc(1)*cbcsiz
ycoord = bcoord(2,jindex) + gbcloc(2)*cbcsiz
zcoord = bcoord(3,jindex) + gbcloc(3)*cbcsiz

! SET BC DENSITY
dbcval = dbcset(jbface)
dconst = dbcnst(jbface)

! =============================================================================


RETURN
END SUBROUTINE bcdens
