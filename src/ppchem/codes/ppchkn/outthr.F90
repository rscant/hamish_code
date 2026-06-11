SUBROUTINE outthr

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
! WRITES OUT THE THERMO DATA FOR PPCHKN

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
INTEGER :: ic


! BEGIN
! =====

! =============================================================================

! HEADER
WRITE(ncthrm,*)'#'
WRITE(ncthrm,*)'#  Thermo file from ppchkn'
WRITE(ncthrm,*)'#'
WRITE(ncthrm,*)'#'
WRITE(ncthrm,*)'#'

! =============================================================================

! THERMO DATA
WRITE(ncthrm,'(1PE12.4)')prefgb
DO ispec = 1,nspec
  WRITE(ncthrm,'(4X,A)')spcsym(ispec)
  WRITE(ncthrm,'(4X,1PE12.4)')wmolar(ispec)
  WRITE(ncthrm,'(4X,1PE12.4)')clewis(ispec)
  WRITE(ncthrm,'(I5)')ntint(ispec)
  DO ic = 1,ntint(ispec)
    WRITE(ncthrm,'(I5,2(1PE12.4),I5)')ic,tintlo(ic,ispec),  &
                        tinthi(ic,ispec),ncofcp(ic,ispec)
    DO jc = 1,ncofcp(ic,ispec)
      WRITE(ncthrm,'(3X,1PE15.7)')acofcp(jc,ic,ispec)
    END DO
  END DO
  WRITE(ncthrm,*)'    END'
END DO

! =============================================================================

WRITE(ncthrm,*)'END'
WRITE(ncthrm,*)'End of file'
CLOSE(ncthrm)

! =============================================================================


RETURN
END SUBROUTINE outthr
