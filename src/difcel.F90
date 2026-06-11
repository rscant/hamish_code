SUBROUTINE difcel

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! DIFCEL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 31-MAR-2011:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES DATA FOR DIFFUSIVE INITIALISATION OF TURBULENCE
! FOR CLEAN CELLS ONLY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: unext(nfacmx,ncmpmx),dudf(nfacmx,ncmpmx)
DOUBLE PRECISION :: rsovsz
DOUBLE PRECISION :: dcurvx,dcurvy,dcurvz
INTEGER :: iface,inext


! BEGIN
! =====

! =============================================================================

! COLLECT NEAREST-NEIGHBOUR VALUES
! --------------------------------

! RUN THROUGH CELL FACES
DO iface = 1,nface

! NEXT-DOOR CELL INDEX
  inext = nxdoor(iface,icell)

! SIGN OF LOCAL CELL FACE
  rsovsz = rsign(iface)

! VELOCITY
  unext(iface,1) = urun(1,inext)
  unext(iface,2) = urun(2,inext)
  unext(iface,3) = urun(3,inext)

! FIRST DERIVATIVES
  dudf(iface,1) = (urun(1,icell)-unext(iface,1))*rsovsz
  dudf(iface,2) = (urun(2,icell)-unext(iface,2))*rsovsz
  dudf(iface,3) = (urun(3,icell)-unext(iface,3))*rsovsz

END DO
! RUN THROUGH FACES

! =============================================================================

! EVALUATE SECOND DERIVATIVES
! ---------------------------

! VELOCITY
dcurvx = dudf(2,1) - dudf(1,1)
dcurvy = dudf(4,1) - dudf(3,1)
dcurvz = dudf(6,1) - dudf(5,1)
urhs(1,icell) = dcurvx + dcurvy + dcurvz

dcurvx = dudf(2,2) - dudf(1,2)
dcurvy = dudf(4,2) - dudf(3,2)
dcurvz = dudf(6,2) - dudf(5,2)
urhs(2,icell) = dcurvx + dcurvy + dcurvz

dcurvx = dudf(2,3) - dudf(1,3)
dcurvy = dudf(4,3) - dudf(3,3)
dcurvz = dudf(6,3) - dudf(5,3)
urhs(3,icell) = dcurvx + dcurvy + dcurvz

! =============================================================================


RETURN
END SUBROUTINE difcel
