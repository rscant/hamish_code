SUBROUTINE parfer

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-24  Time: 16:28:57

! *****************************************************************************

! PARFER
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-SEP-2008:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CARRIES OUT TRANSFER OF PARALLEL DATA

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
INTEGER :: ircell,jcell,jcomp,jspec


! BEGIN
! =====

! =============================================================================

! EXCHANGE PARALLEL DATA
! ----------------------

! DENSITY
DO ircell = 1,nrrcel
  jcell = nrrloc(ircell)
  pasend(ircell) = drhs(jcell)
END DO

CALL p_a2av(pasend,nsizmx,n2send,ncsend,parecv,nsizmx,n2recv,ncrecv,nproc)

DO ircell = 1,nrcell
  jcell = nrcloc(ircell)
  drhs(jcell) = parecv(ircell)
END DO

! VELOCITY
DO jcomp = 1,ncomp

  DO ircell = 1,nrrcel
    jcell = nrrloc(ircell)
    pasend(ircell) = urhs(jcomp,jcell)
  END DO

  CALL p_a2av(pasend,nsizmx,n2send,ncsend,parecv,nsizmx,n2recv,ncrecv,nproc)

  DO ircell = 1,nrcell
    jcell = nrcloc(ircell)
    urhs(jcomp,jcell) = parecv(ircell)
  END DO

END DO

! INTERNAL ENERGY
DO ircell = 1,nrrcel
  jcell = nrrloc(ircell)
  pasend(ircell) = erhs(jcell)
END DO

CALL p_a2av(pasend,nsizmx,n2send,ncsend,parecv,nsizmx,n2recv,ncrecv,nproc)

DO ircell = 1,nrcell
  jcell = nrcloc(ircell)
  erhs(jcell) = parecv(ircell)
END DO

! SPECIES MASS FRACTIONS
DO jspec = 1,nspec

  DO ircell = 1,nrrcel
    jcell = nrrloc(ircell)
    pasend(ircell) = yrhs(jspec,jcell)
  END DO

  CALL p_a2av(pasend,nsizmx,n2send,ncsend,parecv,nsizmx,n2recv,ncrecv,nproc)

  DO ircell = 1,nrcell
    jcell = nrcloc(ircell)
    yrhs(jspec,jcell) = parecv(ircell)
  END DO

END DO

! =============================================================================


RETURN
END SUBROUTINE parfer
