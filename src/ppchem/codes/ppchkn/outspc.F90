SUBROUTINE outspc

! *****************************************************************************

! OUTSPC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! WRITES OUT THE SPECIES DATA FOR PPCHKN

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_ppchkn
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: ispec


! BEGIN
! =====

! =============================================================================

! OPEN THE SPECIES FILE
!OPEN(UNIT=ncspec,FILE=fnspec,STATUS='UNKNOWN',FORM='FORMATTED')

! =============================================================================

! HEADER
WRITE(ncspec,*)'#'
WRITE(ncspec,*)'# Species file from ppchkn'
WRITE(ncspec,*)'#'
WRITE(ncspec,*)'#'
WRITE(ncspec,*)'#'

! =============================================================================

! SPECIES DATA LIST
WRITE(ncspec,*)'Species data list'
DO ispec = 1, nspec
  WRITE(ncspec,'(I5,3X,A,F7.4,3X,F7.4)')ispec,spcsym(ispec),  &
                                wmolar(ispec),clewis(ispec)
END DO

! =============================================================================

WRITE(ncspec,*)'END'
WRITE(ncspec,*)'End of file'
CLOSE(ncspec)

! =============================================================================


RETURN
END SUBROUTINE outspc
