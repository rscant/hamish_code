SUBROUTINE mcshft(nmcode,nmsize,npcode,ioffst,iend)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCSHFT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-JUN-2008:  CREATED
! 15-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 26-MAY-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! SHIFTS ALL MORTON CODES IN THE MAIN ARRAY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN OUT) :: nmcode(nmsize)
INTEGER, INTENT(IN)                 :: nmsize
INTEGER, INTENT(IN)                 :: npcode
INTEGER, INTENT(IN)                 :: ioffst
INTEGER, INTENT(IN)                 :: iend


! LOCAL DATA
! ==========
INTEGER :: icodes,jcodes


! BEGIN
! =====

! =============================================================================

IF(ioffst > 0)THEN

  IF(iend < 0)THEN

!   SHIFT LEFT
!   ----------
    DO icodes = 1,npcode
      jcodes = icodes + ioffst
      nmcode(icodes) = nmcode(jcodes)
    END DO

  ELSE

!   SHIFT RIGHT
!   -----------
    DO icodes = npcode,1,-1
      jcodes = icodes + ioffst
      nmcode(jcodes) = nmcode(icodes)
    END DO

  END IF

END IF

! =============================================================================


RETURN
END SUBROUTINE mcshft
