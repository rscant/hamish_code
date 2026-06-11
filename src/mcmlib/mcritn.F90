SUBROUTINE mcritn(mcode,ncfile)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCRITE
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-JUN-2008:  CREATED
! 08-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 26-JUL-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! WRITES AN MCODE TO THE SPECIFIED FILE UNIT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
CHARACTER (LEN=1), PARAMETER :: cdelim = '!'


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN) :: mcode
INTEGER, INTENT(IN) :: ncfile


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: imbits(0:mcbits)
INTEGER(KIND=int64) :: mccrun
INTEGER :: jcount,jcbits,jcocts,jc
CHARACTER (LEN=79) :: cmcout

! =============================================================================

! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------
! BIT STRING
DO jcbits = 0,mcbits
  imbits(jcbits) = 0
END DO

! =============================================================================

! CONVERT MORTON CODE TO BIT STRING
! ----------------------------------
mccrun = mcode
DO jcbits = 1,mccbit
  imbits(jcbits) = IBITS(mccrun,jcbits,1)
END DO

! =============================================================================

! ADD IN THE LEVEL CODE
! ---------------------
DO jcbits = mlvblo,mlvbhi
  imbits(jcbits) = IBITS(mccrun,jcbits,1)
END DO

! =============================================================================

! WRITE OUT THE BIT STRING
! FORMATTED
jcount = 0
jcbits = 0
DO jcocts = 1,mccoct
  DO jc = 1,3
    jcount = jcount + 1
    jcbits = jcbits + 1
    WRITE(cmcout(jcount:jcount),'(I1)')imbits(jcbits)
  END DO
  jcount = jcount + 1
  WRITE(cmcout(jcount:jcount),'(A1)')cdelim
END DO
DO jc = 1,mlvbts
  jcount = jcount + 1
  jcbits = jcbits + 1
  WRITE(cmcout(jcount:jcount),'(I1)')imbits(jcbits)
END DO
WRITE(ncfile,'(A)')cmcout(1:jcount)

! =============================================================================


RETURN
END SUBROUTINE mcritn
