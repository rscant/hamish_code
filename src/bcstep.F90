SUBROUTINE bcstep

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! BCSTEP
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 19-JUN-2020:  CREATED
! 26-JUN-2020:  RSC/LHC INTRODUCE THIRD FOURIER-SPACE DIMENSION

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! SYNCHRONISES THE TIME-DEPENDENT BOUNDARY CONDITIONS
! AT THE END OF A TIME STEP

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: ubppre(ncmpmx),ubpmre(ncmpmx)
DOUBLE PRECISION :: ubppim(ncmpmx),ubpmim(ncmpmx)
DOUBLE PRECISION :: ubmpre(ncmpmx),ubmmre(ncmpmx)
DOUBLE PRECISION :: ubmpim(ncmpmx),ubmmim(ncmpmx)
INTEGER :: iklist
INTEGER :: jcomp


! BEGIN
! =====

! =============================================================================

! CHECK FOR INLET TURBULENCE
IF(flntrb)THEN

! =============================================================================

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

! CHECK FOR REJECTED TIME STEP
! LHC 19-JUN-2020
  IF(flacts)THEN

!   TIME STEP ACCEPTED: OVERWRITE THE STORED U-O VALUES
    DO iklist = 1, nklist
      DO jcomp = 1, ncomp
        suppre(jcomp,iklist) = uoppre(jcomp,iklist,1)
        suppim(jcomp,iklist) = uoppim(jcomp,iklist,1)
        supmre(jcomp,iklist) = uopmre(jcomp,iklist,1)
        supmim(jcomp,iklist) = uopmim(jcomp,iklist,1)
        sumpre(jcomp,iklist) = uompre(jcomp,iklist,1)
        sumpim(jcomp,iklist) = uompim(jcomp,iklist,1)
        summre(jcomp,iklist) = uommre(jcomp,iklist,1)
        summim(jcomp,iklist) = uommim(jcomp,iklist,1)
      END DO
    END DO

  ELSE

!   TIME STEP REJECTED: RESET FROM STORED U-O VALUES
    DO iklist = 1, nklist
      DO jcomp = 1, ncomp
        uoppre(jcomp,iklist,1) = suppre(jcomp,iklist)
        uoppim(jcomp,iklist,1) = suppim(jcomp,iklist)
        uopmre(jcomp,iklist,1) = supmre(jcomp,iklist)
        uopmim(jcomp,iklist,1) = supmim(jcomp,iklist)
        uompre(jcomp,iklist,1) = sumpre(jcomp,iklist)
        uompim(jcomp,iklist,1) = sumpim(jcomp,iklist)
        uommre(jcomp,iklist,1) = summre(jcomp,iklist)
        uommim(jcomp,iklist,1) = summim(jcomp,iklist)
      END DO
    END DO

!   RESET THE TURBULENT VELOCITIES
!   FOR USE IN NEXT TIME STEP RK SUBSTEP 1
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
!   RESET THE TURBULENT VELOCITIES

  END IF
! CHECK FOR REJECTED TIME STEP

! =============================================================================

END IF
! CHECK FOR INLET TURBULENCE

! =============================================================================


RETURN
END SUBROUTINE bcstep
