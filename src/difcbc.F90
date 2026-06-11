SUBROUTINE difcbc(nfstat)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! DIFCBC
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
! NON-CLEAN CELLS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN) :: nfstat(nfacmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: unext(nfacmx,ncmpmx),dudf(nfacmx,ncmpmx)
DOUBLE PRECISION :: ubcval(ncmpmx)
DOUBLE PRECISION :: rsovsz,rsovz2,trsovz
DOUBLE PRECISION :: decent,dcurvx,dcurvy,dcurvz
INTEGER :: iface,ilevl,inext,jface,kface
INTEGER :: icell2,icell3,icell4
INTEGER :: inext2,inext3,inext4
INTEGER :: ifcode,iquart,jquart


! BEGIN
! =====

! =============================================================================

! LEVEL AND RECIPROCAL SIZE OF LOCAL CELL
ilevl  = nlevel(icell)

! =============================================================================

! COLLECT NEAREST-NEIGHBOUR VALUES AND CELL FACE DERIVATIVES
! ----------------------------------------------------------

! RUN THROUGH CELL FACES
DO iface = 1,nface

! -----------------------------------------------------------------------------

! NEXT-DOOR CELL INDEX
  inext = nxdoor(iface,icell)

! SIGN OF LOCAL CELL FACE
  rsovsz = rsign(iface)

! CELL FACE STATUS
  ifcode = nfstat(iface)

! -----------------------------------------------------------------------------

! CHECK CELL FACE STATUS
  IF(ifcode == nclean)THEN

!   ---------------------------------------------------------------------------

!   CLEAN FACE
!   ----------

!   NEIGHBOUR VALUES
    unext(iface,1) = urun(1,inext)
    unext(iface,2) = urun(2,inext)
    unext(iface,3) = urun(3,inext)

!   FIRST DERIVATIVES
    dudf(iface,1) = (urun(1,icell)-unext(iface,1))*rsovsz
    dudf(iface,2) = (urun(2,icell)-unext(iface,2))*rsovsz
    dudf(iface,3) = (urun(3,icell)-unext(iface,3))*rsovsz

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode == n2htoh)THEN

!   ---------------------------------------------------------------------------

!   2H TO H CELL SIZE TRANSITION
!   ----------------------------
!   CELL INDEX FOR LOWEST-INDEXED NEIGHBOUR CELL ALREADY OBTAINED
!   GET THE OTHER THREE USING THEIR OWN CONNECTIVITY
    jface = mcface(1,1,iface)
    inext2 = nxdoor(jface,inext)
    jface = mcface(2,1,iface)
    inext3 = nxdoor(jface,inext)
    jface = mcface(2,2,iface)
    inext4 = nxdoor(jface,inext2)

!   NEIGHBOUR VALUES
    unext(iface,1) = (urun(1,inext)+urun(1,inext2)  &
                    + urun(1,inext3)+urun(1,inext4))
    unext(iface,2) = (urun(2,inext)+urun(2,inext2)  &
                    + urun(2,inext3)+urun(2,inext4))
    unext(iface,3) = (urun(3,inext)+urun(3,inext2)  &
                    + urun(3,inext3)+urun(3,inext4))
!   FIRST DERIVATIVES
    dudf(iface,1) =(fthd*urun(1,icell)-thrd*unext(iface,1))*rsovsz
    dudf(iface,2) =(fthd*urun(2,icell)-thrd*unext(iface,2))*rsovsz
    dudf(iface,3) =(fthd*urun(3,icell)-thrd*unext(iface,3))*rsovsz

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode >= nhto2h)THEN

!   ---------------------------------------------------------------------------

!   H TO 2H CELL SIZE TRANSITION
!   ----------------------------
!   GET QUARTET INDEX OF LOCAL CELL FROM THE CELL FACE CODE
    iquart = ifcode - nhto2h + 1

!   GET THE OTHER THREE MEMBERS OF THE QUARTET
    kface = mapopp(iface)
    jface = mcface(1,iquart,kface)
    icell2 = nxdoor(jface,icell)
    jface = mcface(2,iquart,kface)
    icell3 = nxdoor(jface,icell)
    jquart = mcfcon(1,iquart)
    jface = mcface(2,jquart,kface)
    icell4 = nxdoor(jface,icell2)

!   NEIGHBOUR VALUES
    unext(iface,1) = urun(1,inext)
    unext(iface,2) = urun(2,inext)
    unext(iface,3) = urun(3,inext)

!   FIRST DERIVATIVES
    trsovz = tthd*rsovsz
    decent = urun(1,icell)-urun(1,icell4)
    dudf(iface,1) = (urun(1,icell)-unext(iface,1) - half*decent)*trsovz
    decent = urun(2,icell)-urun(2,icell4)
    dudf(iface,2) = (urun(2,icell)-unext(iface,2) - half*decent)*trsovz
    decent = urun(3,icell)-urun(3,icell4)
    dudf(iface,3) = (urun(3,icell)-unext(iface,3) - half*decent)*trsovz

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode >= nbcond)THEN

!   ---------------------------------------------------------------------------

!   BOUNDARY TREATMENT
!   ------------------
    IF(ifcode == nsbco1)THEN

!     BOUNDARY CONDITION: NON-REFLECTING OUTFLOW WITH PRESSURE TRACKING
      dudf(iface,1) = zero
      dudf(iface,2) = zero
      dudf(iface,3) = zero

    ELSE IF(ifcode == nsbci1)THEN

!     BOUNDARY CONDITION: NON-REFLECTING INFLOW
      dudf(iface,1) = zero
      dudf(iface,2) = zero
      dudf(iface,3) = zero

    ELSE IF(ifcode == nsbci2)THEN

!     BOUNDARY CONDITION: INFLOW WITH SPECIFIED VELOCITY AND TEMPERATURE
      CALL bcvelc(inext,etime,ubcval)
      rsovz2 = rsovsz*two
      dudf(iface,1) = (urun(1,icell)-ubcval(1))*rsovz2
      dudf(iface,2) = (urun(2,icell)-ubcval(2))*rsovz2
      dudf(iface,3) = (urun(3,icell)-ubcval(3))*rsovz2

    ELSE IF(ifcode == nsbci3)THEN

!     BOUNDARY CONDITION: INFLOW WITH SPECIFIED VELOCITY AND DENSITY
      CALL bcvelc(inext,etime,ubcval)
      rsovz2 = rsovsz*two
      dudf(iface,1) = (urun(1,icell)-ubcval(1))*rsovz2
      dudf(iface,2) = (urun(2,icell)-ubcval(2))*rsovz2
      dudf(iface,3) = (urun(3,icell)-ubcval(3))*rsovz2

    ELSE IF(ifcode == nsbcw1)THEN

!     BOUNDARY CONDITION: ADIABATIC WALL
      dudf(iface,1) = zero
      dudf(iface,2) = zero
      dudf(iface,3) = zero

    ELSE IF(ifcode == nsbcw2)THEN

!     BOUNDARY CONDITION: ISOTHERMAL WALL
      dudf(iface,1) = zero
      dudf(iface,2) = zero
      dudf(iface,3) = zero

    ELSE

!     ERROR CONDITION - invalid boundary condition code
      CALL erhand('DIFCBC','invalid BC code.',4)

    END IF

!   ---------------------------------------------------------------------------

  ELSE

!   ---------------------------------------------------------------------------

!   ERROR CONDITION - invalid cell face code
    CALL erhand('DIFCBC','invalid cell face code.',4)

  END IF

END DO
! RUN THROUGH FACES

! =============================================================================

! EVALUATE NORMALISED SECOND DERIVATIVES
! --------------------------------------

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
END SUBROUTINE difcbc
