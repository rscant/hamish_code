SUBROUTINE partrb

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! PARTRB
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 06-JUN-2009:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CARRIES OUT TRANSFER OF PARALLEL DATA
! FOR DIFFUSIVE INITIALISATION OF TURBULENCE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: pasend(nsizmx),parecv(nsizmx)
INTEGER :: ircell,jcell


! BEGIN
! =====

! =============================================================================

! EXCHANGE PARALLEL DATA
! ----------------------

! U VELOCITY COMPONENT
DO ircell = 1,nrrcel
  jcell = nrrloc(ircell)
  pasend(ircell) = urun(1,jcell)
END DO

CALL p_a2av(pasend,nsizmx,n2send,ncsend,parecv,nsizmx,n2recv,ncrecv,nproc)

DO ircell = 1,nrcell
  jcell = nrcloc(ircell)
  urun(1,jcell) = parecv(ircell)
END DO

! V VELOCITY COMPONENT
DO ircell = 1,nrrcel
  jcell = nrrloc(ircell)
  pasend(ircell) = urun(2,jcell)
END DO

CALL p_a2av(pasend,nsizmx,n2send,ncsend,parecv,nsizmx,n2recv,ncrecv,nproc)

DO ircell = 1,nrcell
  jcell = nrcloc(ircell)
  urun(2,jcell) = parecv(ircell)
END DO

! W VELOCITY COMPONENT
DO ircell = 1,nrrcel
  jcell = nrrloc(ircell)
  pasend(ircell) = urun(3,jcell)
END DO

CALL p_a2av(pasend,nsizmx,n2send,ncsend,parecv,nsizmx,n2recv,ncrecv,nproc)

DO ircell = 1,nrcell
  jcell = nrcloc(ircell)
  urun(3,jcell) = parecv(ircell)
END DO

! =============================================================================


RETURN
END SUBROUTINE partrb
