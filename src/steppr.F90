SUBROUTINE steppr

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STEPPR
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 01-APR-2008:  CREATED
! 29-OCT-2025:  RSC ADD GLOBAL TIME INDEX

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! TIME STEPPING OF THE SOLUTION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: jtime,jrkstp


! BEGIN
! =====

! =============================================================================

! TIME STEP LOOP
! ==============
DO jtime = ntime1,ntime2

! =============================================================================

! TIME STEP INDEX
  itime = jtime

! =============================================================================

! ADJUST THE MESH
! ===============
  CALL adaptm

! =============================================================================

! RUNGE-KUTTA SUBSTEPS
! ====================

! STANDARD SUBSTEPS
! -----------------
  DO jrkstp = 1,nrksm1

    irkstp = jrkstp

!   ELAPSED RK PSEUDO-TIME
    rktime = etime + rktim(irkstp)

!   PARALLEL DATA TRANSFER
    CALL parfer

!   EVALUATE RHS FOR ALL VARIABLES
    CALL rhscel

!   RUNGE-KUTTA ADVANCEMENT
    CALL rkstep

!   SYNCHRONISE THE TIME-DEPENDENT BCS
    CALL bcsync

  END DO

! =============================================================================

! LAST SUBSTEP IS DIFFERENT
! -------------------------
  irkstp = nrkstp

! ELAPSED RK PSEUDO-TIME
  rktime = etime + rktim(irkstp)

! PARALLEL DATA TRANSFER
  CALL parfer

! EVALUATE RHS FOR ALL VARIABLES
  CALL rhscel

! RUNGE-KUTTA ADVANCEMENT
  CALL rklast

! SYNCHRONISE THE TIME-DEPENDENT BCS
  CALL bcsync

! =============================================================================

! UPDATE THE ELAPSED TIME
! =======================
! RSC GLOBAL TIME INDEX
  igtime = igtime + 1
  etime = etime + tstep

! =============================================================================

! ADJUST THE TIME STEP
! ====================
  CALL adaptt

! =============================================================================

! PROCESS THE RESULTS
! ===================
  CALL output

! =============================================================================

END DO
! END OF TIME STEP LOOP

! =============================================================================


RETURN
END SUBROUTINE steppr
