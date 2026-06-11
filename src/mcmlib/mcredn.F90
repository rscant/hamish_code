SUBROUTINE mcredn(mcode,ncfile)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! MCREDN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 12-JUN-2022:  CREATED
! 16-MAY-2011:  RSC REFORMULATED FOR IMPROVED PERFORMANCE
! 13-JUN-2022:  BUG FIX LEVEL CODE
! 26-JUL-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! READS AN MCODE FROM THE SPECIFIED FILE UNIT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_mcmlib
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER(KIND=int64), INTENT(IN OUT) :: mcode
INTEGER, INTENT(IN OUT)             :: ncfile


! LOCAL DATA
! ==========
INTEGER :: imbits(mcbits)
INTEGER :: mocval(mcocts)
INTEGER :: mlevel,jcount,jcbits,jcocts,jc
CHARACTER (LEN=81) :: cmcode
CHARACTER (LEN=1) :: cdelim


! BEGIN
! =====

! =============================================================================

! READ THE MORTON CODE INPUT FILE
! -------------------------------
READ(ncfile,'(A)')cmcode

! DIAGNOSTICS
WRITE(6,'(A)')cmcode

! -----------------------------------------------------------------------------

! CONVERT CHAR STRING TO MORTON CODE BIT STRING
! ---------------------------------------------
jcount = 0
jcbits = 0

! DIAGNOSTICS
!WRITE(6,'(6I5)')mccoct,mcbits,mccbit,mlvblo,mlvbhi,mlvbts

DO jcocts = 1,mccoct
  DO jc = 1,3
    jcount = jcount + 1
    jcbits = jcbits + 1
    READ(cmcode(jcount:jcount),'(I1)')imbits(jcbits)
  END DO
  jcount = jcount + 1
  READ(cmcode(jcount:jcount),'(A1)')cdelim
END DO

! DIAGNOSTICS
!WRITE(6,'(A)')cdelim
!WRITE(6,'(2I5)')jcount,jcbits

DO jc = 1,mlvbts
  jcount = jcount + 1
  jcbits = jcbits + 1
  READ(cmcode(jcount:jcount),'(I1)')imbits(jcbits)
END DO

! DIAGNOSTICS
!WRITE(6,'(2I5)')jcount,jcbits

! -----------------------------------------------------------------------------

! INITIALISE THE MORTON CODE
! --------------------------
mcode = 0

jcbits = 0
DO jcocts = 1,mccoct
  jcbits = jcbits + 1
  mocval(jcocts) = imbits(jcbits)*4
  jcbits = jcbits + 1
  mocval(jcocts) = mocval(jcocts) + imbits(jcbits)*2
  jcbits = jcbits + 1
  mocval(jcocts) = mocval(jcocts) + imbits(jcbits)
  jcount = 1 + (jcocts-1)*3
  CALL MVBITS(mocstr(mocval(jcocts)),1,3,mcode,jcount)
ENDDO

jcbits = mlvblo
mlevel = imbits(jcbits)*16
jcbits = jcbits + 1
mlevel = mlevel + imbits(jcbits)*8
jcbits = jcbits + 1
mlevel = mlevel + imbits(jcbits)*4
jcbits = jcbits + 1
mlevel = mlevel + imbits(jcbits)*2
jcbits = jcbits + 1
mlevel = mlevel + imbits(jcbits)
CALL MVBITS(mlvstr(mlevel),1,mlvbts,mcode,mlvblo)

! =============================================================================


RETURN
END SUBROUTINE mcredn
