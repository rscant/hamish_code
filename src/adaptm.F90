SUBROUTINE adaptm

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! ADAPTM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 16-NOV-2008:  CREATED
! 25-APR-2015:  RSC REWRITTEN FOR WENO
! 12-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 02-SEP-2025:  RSC INTRODUCE ADAPTIVE INTERVALS

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! ADAPTS THE SPATIAL MESH

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: ntrefn(nsizmx)
INTEGER :: ninddr(nsizmx),nindrr(nsizmx)
INTEGER :: nrstat(nsizmx),ncocel(nsizmx)
INTEGER :: n2dref,n2refn
INTEGER :: n2rtot,ngrtot
LOGICAL :: fladgo,fladin


! BEGIN
! =====

! =============================================================================

! ADAPTION FLAG
! -------------
IF(fladpm.AND.flacts)THEN

! =============================================================================

! CHECK INTERVAL FOR ADAPTION
! ---------------------------
! RSC ADAPTIVE INTERVALS
  fladgo = .false.
  fladin = .false.
  IF(fladnt)THEN
    fladin = (pcsqrd > ctmxnt*pcritn).OR.(pcsqrd < ctmint*pcritn)
    fladgo = fladin.OR.(MOD(intime,ntmint) == 0)
  ELSE
    fladgo = (MOD(itime,ntmint) == 0)
  END IF
  IF(fladgo)THEN

!   RESET INTERVAL COUNTER
    intime = 1

!   ===========================================================================

!   PARALLEL TRANSFER
    CALL parfer

!   EVALUATE DATA FOR REFINEMENT/DEREFINEMENT
    CALL refdat(ninddr,nindrr,nrstat,ncocel,nsizmx,n2dref,n2refn)

!   CHECK DEREFINEMENT LIST
    IF(n2dref > 0)CALL derefn(ninddr,ntrefn,nsizmx,n2dref)

!   CHECK LIMITS ON REFINEMENT/DEREFINEMENT
    CALL admchk(n2dref,n2refn)

!   GLOBAL REFINEMENT/DEREFINEMENT NUMBERS
    n2rtot = n2dref + n2refn
    CALL p_gmxi(n2rtot,ngrtot)

!   CHECK TOTAL NUMBER OF REFINEMENTS/DEREFINEMENTS
    IF(ngrtot > 0)THEN

!     -------------------------------------------------------------------------

!     DYNAMIC ALLOCATION
      CALL dmrefn
      
!     REFINEMENT/DEREFINEMENT ACTIONS
      CALL refder(ninddr,nindrr,nrstat,ncocel,ntrefn,nsizmx,n2dref,n2refn)
      
!     LOAD-BALANCE ACROSS PROCESSORS
      CALL parbal

!     -------------------------------------------------------------------------

!     DYNAMIC ALLOCATION
      CALL dmsten
      
!     REBUILD MESH CONNECTIVITY
      CALL stncon

!     -------------------------------------------------------------------------

!     DYNAMIC ALLOCATION
      CALL dmstep

!     RESTORE VALUES
      CALL resvar

!     -------------------------------------------------------------------------

    END IF

!   ===========================================================================

  ELSE

!   INCREMENT INTERVAL COUNTER
    intime = intime + 1

  END IF
! CHECK INTERVAL FOR ADAPTION

! =============================================================================

END IF
! ADAPTION FLAG

! =============================================================================


RETURN
END SUBROUTINE adaptm
