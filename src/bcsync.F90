SUBROUTINE bcsync

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! BCSYNC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-JUN-2008:  CREATED
! 19-JUN-2020:  RSC BUG FIX TIME ORDERING OF RK SUBSTEPS
! 26-JUN-2020:  RSC/LHC INTRODUCE THIRD FOURIER-SPACE DIMENSION

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! SYNCHRONISES THE TIME-DEPENDENT BOUNDARY CONDITIONS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! FUNCTIONS
! =========
DOUBLE PRECISION :: rangab
EXTERNAL rangab


! LOCAL DATA
! ==========
DOUBLE PRECISION :: tdelta,tmcorr,omcorr
DOUBLE PRECISION :: ubppre(ncmpmx),ubpmre(ncmpmx)
DOUBLE PRECISION :: ubppim(ncmpmx),ubpmim(ncmpmx)
DOUBLE PRECISION :: ubmpre(ncmpmx),ubmmre(ncmpmx)
DOUBLE PRECISION :: ubmpim(ncmpmx),ubmmim(ncmpmx)
DOUBLE PRECISION :: obcave,tkevar
INTEGER :: iklist
INTEGER :: jcomp


! BEGIN
! =====

! =============================================================================

IF(flntrb)THEN

! -----------------------------------------------------------------------------

! UPDATE THE INLET TURBULENT VELOCITY FIELD
! USING UHLENBECK-ORNSTEIN PROCESSES

! SPECIAL FOR SHU-OSHER TVB RK SCHEME
! IN WHICH THE RK SUBSTEPS ARE NOT CONSECUTIVE IN TIME

! -----------------------------------------------------------------------------

! TIME INCREMENTS
  tdelta = half*tstep
  tmcorr = tdelta*omtcor
  omcorr = one - tmcorr
  tmcorr = SQRT(two*ABS(tmcorr))*gsigma

! INITIALISE DFT ARRAYS
  DO jcomp = 1, ncomp
    ubppre(jcomp) = zero
    ubppim(jcomp) = zero
    ubpmre(jcomp) = zero
    ubpmim(jcomp) = zero
    ubmpre(jcomp) = zero
    ubmpim(jcomp) = zero
    ubmmre(jcomp) = zero
    ubmmim(jcomp) = zero
  END DO

! -----------------------------------------------------------------------------

! CHECK WHICH RK SUBSTEP
  IF(irkstp == 1)THEN

!   U-O PROCESSES AND TURBULENT VELOCITIES
!   ALREADY COMPUTED FOR SUBSTEP 1 IN BCINIT OR BCSTEP

!   UPDATE U-O PROCESSES FOR RK SUBSTEPS 2 AND 3
!   S-O TVB RK TIME INCREMENT IS 1/2 FOR BOTH SUBSTEPS
!   THEN INITIALISE U-O PROCESSES FOR THE NEXT TIME STEP

!   ---------------------------------------------------------------------------

!   SUBSTEP 3 COMES FIRST IN TIME BUT SECOND IN RK SEQUENCE
!   STORE SUBSTEP 3 U-O VALUES USING ARRAY INDEX 2

!   UHLENBECK-ORNSTEIN PROCESSES
    DO iklist = 1, nklist

!     UPDATE THE STORED U-O VALUES
      DO jcomp = 1, ncomp

        uoppre(jcomp,iklist,2) = uoppre(jcomp,iklist,1)*omcorr  &
                               + rangab(ibseed)*tmcorr
        uoppim(jcomp,iklist,2) = uoppim(jcomp,iklist,1)*omcorr  &
                               + rangab(ibseed)*tmcorr
        uopmre(jcomp,iklist,2) = uopmre(jcomp,iklist,1)*omcorr  &
                               + rangab(ibseed)*tmcorr
        uopmim(jcomp,iklist,2) = uopmim(jcomp,iklist,1)*omcorr  &
                               + rangab(ibseed)*tmcorr
        uompre(jcomp,iklist,2) = uompre(jcomp,iklist,1)*omcorr  &
                               + rangab(ibseed)*tmcorr
        uompim(jcomp,iklist,2) = uompim(jcomp,iklist,1)*omcorr  &
                               + rangab(ibseed)*tmcorr
        uommre(jcomp,iklist,2) = uommre(jcomp,iklist,1)*omcorr  &
                               + rangab(ibseed)*tmcorr
        uommim(jcomp,iklist,2) = uommim(jcomp,iklist,1)*omcorr  &
                               + rangab(ibseed)*tmcorr

      END DO
!     UPDATE THE STORED U-O VALUES

    END DO

!   ---------------------------------------------------------------------------

!   SUBSTEP 2 COMES SECOND IN TIME BUT FIRST IN RK SEQUENCE
!   STORE SUBSTEP 2 U-O VALUES USING ARRAY INDEX 1
!   SUBSTEP 2 U-O VALUES WILL BE RE-USED FOR NEXT TIME STEP RK SUBSTEP 1

!   UHLENBECK-ORNSTEIN PROCESSES
    DO iklist = 1, nklist

!     UPDATE THE STORED U-O VALUES
      DO jcomp = 1, ncomp

        uoppre(jcomp,iklist,1) = uoppre(jcomp,iklist,2)*omcorr  &
                               + rangab(ibseed)*tmcorr
        uoppim(jcomp,iklist,1) = uoppim(jcomp,iklist,2)*omcorr  &
                               + rangab(ibseed)*tmcorr
        uopmre(jcomp,iklist,1) = uopmre(jcomp,iklist,2)*omcorr  &
                               + rangab(ibseed)*tmcorr
        uopmim(jcomp,iklist,1) = uopmim(jcomp,iklist,2)*omcorr  &
                               + rangab(ibseed)*tmcorr
        uompre(jcomp,iklist,1) = uompre(jcomp,iklist,2)*omcorr  &
                               + rangab(ibseed)*tmcorr
        uompim(jcomp,iklist,1) = uompim(jcomp,iklist,2)*omcorr  &
                               + rangab(ibseed)*tmcorr
        uommre(jcomp,iklist,1) = uommre(jcomp,iklist,2)*omcorr  &
                               + rangab(ibseed)*tmcorr
        uommim(jcomp,iklist,1) = uommim(jcomp,iklist,2)*omcorr  &
                               + rangab(ibseed)*tmcorr

      END DO
!     UPDATE THE STORED U-O VALUES

    END DO
!   UHLENBECK-ORNSTEIN PROCESSES

!   ---------------------------------------------------------------------------

!   SET THE TURBULENT VELOCITIES
!   FOR USE IN SUBSTEP 2
    DO iklist = 1, nklist

      DO jcomp = 1, ncomp
        ubppre(jcomp) = uoppre(jcomp,iklist,1)
        ubppim(jcomp) = uoppim(jcomp,iklist,1)
        ubpmre(jcomp) = uopmre(jcomp,iklist,1)
        ubpmim(jcomp) = uopmim(jcomp,iklist,1)
        ubmpre(jcomp) = uompre(jcomp,iklist,1)
        ubmpim(jcomp) = uompim(jcomp,iklist,1)
        ubmmre(jcomp) = uommre(jcomp,iklist,1)
        ubmmim(jcomp) = uommim(jcomp,iklist,1)

      END DO

!     SYMMETRY AND PROJECTION
      CALL bcssym(ubppre,ubppim,ubpmre,ubpmim,  &
          ubmpre,ubmpim,ubmmre,ubmmim,iklist)

!     COMBINE TERMS FOR DFT
      DO jcomp = 1, ncomp
        usumre(jcomp,iklist) = ubppre(jcomp) + ubpmre(jcomp)  &
                             + ubmpre(jcomp) + ubmmre(jcomp)
        udifre(jcomp,iklist) = ubppre(jcomp) - ubpmre(jcomp)  &
                             - ubmpre(jcomp) + ubmmre(jcomp)
        usumim(jcomp,iklist) = ubppim(jcomp) - ubpmim(jcomp)  &
                             + ubmpim(jcomp) + ubmmim(jcomp)
        udifim(jcomp,iklist) = ubppim(jcomp) + ubpmim(jcomp)  &
                             - ubmpim(jcomp) + ubmmim(jcomp)
      END DO

    END DO

!   ---------------------------------------------------------------------------

  ELSE IF(irkstp == 2)THEN

!   ---------------------------------------------------------------------------

!   SET THE TURBULENT VELOCITIES
!   FOR USE IN SUBSTEP 3
    DO iklist = 1, nklist

      DO jcomp = 1, ncomp
        ubppre(jcomp) = uoppre(jcomp,iklist,2)
        ubppim(jcomp) = uoppim(jcomp,iklist,2)
        ubpmre(jcomp) = uopmre(jcomp,iklist,2)
        ubpmim(jcomp) = uopmim(jcomp,iklist,2)
        ubmpre(jcomp) = uompre(jcomp,iklist,2)
        ubmpim(jcomp) = uompim(jcomp,iklist,2)
        ubmmre(jcomp) = uommre(jcomp,iklist,2)
        ubmmim(jcomp) = uommim(jcomp,iklist,2)
      END DO

!     SYMMETRY AND PROJECTION
      CALL bcssym(ubppre,ubppim,ubpmre,ubpmim,  &
          ubmpre,ubmpim,ubmmre,ubmmim,iklist)

!     COMBINE TERMS FOR DFT
      DO jcomp = 1, ncomp
        usumre(jcomp,iklist) = ubppre(jcomp) + ubpmre(jcomp)  &
                             + ubmpre(jcomp) + ubmmre(jcomp)
        udifre(jcomp,iklist) = ubppre(jcomp) - ubpmre(jcomp)  &
                             - ubmpre(jcomp) + ubmmre(jcomp)
        usumim(jcomp,iklist) = ubppim(jcomp) - ubpmim(jcomp)  &
                             + ubmpim(jcomp) + ubmmim(jcomp)
        udifim(jcomp,iklist) = ubppim(jcomp) + ubpmim(jcomp)  &
                             - ubmpim(jcomp) + ubmmim(jcomp)
      END DO

    END DO

!   ---------------------------------------------------------------------------

  ELSE IF(irkstp == 3)THEN

!   ---------------------------------------------------------------------------

!   SET THE TURBULENT VELOCITIES
!   FOR USE IN THE NEXT TIME STEP
!   USING STORED U-O VALUES FROM SUBSTEP 2
    DO iklist = 1, nklist

      DO jcomp = 1, ncomp
        ubppre(jcomp) = uoppre(jcomp,iklist,1)
        ubppim(jcomp) = uoppim(jcomp,iklist,1)
        ubpmre(jcomp) = uopmre(jcomp,iklist,1)
        ubpmim(jcomp) = uopmim(jcomp,iklist,1)
        ubmpre(jcomp) = uompre(jcomp,iklist,1)
        ubmpim(jcomp) = uompim(jcomp,iklist,1)
        ubmmre(jcomp) = uommre(jcomp,iklist,1)
        ubmmim(jcomp) = uommim(jcomp,iklist,1)
      END DO

!     SYMMETRY AND PROJECTION
      CALL bcssym(ubppre,ubppim,ubpmre,ubpmim,  &
          ubmpre,ubmpim,ubmmre,ubmmim,iklist)

!     COMBINE TERMS FOR DFT
      DO jcomp = 1, ncomp
        usumre(jcomp,iklist) = ubppre(jcomp) + ubpmre(jcomp)  &
                             + ubmpre(jcomp) + ubmmre(jcomp)
        udifre(jcomp,iklist) = ubppre(jcomp) - ubpmre(jcomp)  &
                             - ubmpre(jcomp) + ubmmre(jcomp)
        usumim(jcomp,iklist) = ubppim(jcomp) - ubpmim(jcomp)  &
                             + ubmpim(jcomp) + ubmmim(jcomp)
        udifim(jcomp,iklist) = ubppim(jcomp) + ubpmim(jcomp)  &
                             - ubmpim(jcomp) + ubmmim(jcomp)
      END DO

    END DO

  END IF
! CHECK WHICH RK SUBSTEP

! =============================================================================

! STATISTICS
  obcave = one
  IF(nbcave > 1)obcave = one/REAL(nbcave)
  ubcave(1) = ubcave(1)*obcave
  ubcave(2) = ubcave(2)*obcave
  ubcave(3) = ubcave(3)*obcave
  ubcvar(1) = ubcvar(1)*obcave
  ubcvar(2) = ubcvar(2)*obcave
  ubcvar(3) = ubcvar(3)*obcave
  tkevar = half*(ubcvar(1)+ubcvar(2)+ubcvar(3))

  nbcave = 0
  ubcave(1) = zero
  ubcave(2) = zero
  ubcave(3) = zero
  ubcvar(1) = zero
  ubcvar(2) = zero
  ubcvar(3) = zero

END IF

! =============================================================================


RETURN
END SUBROUTINE bcsync
