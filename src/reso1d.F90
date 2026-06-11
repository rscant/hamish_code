SUBROUTINE reso1d(tout,pout)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! RESO1D
! ======

! AUTHOR
! ------
! R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 21-APR-2020:  CREATED
! 22-AUG-2024:  RSC UPDATE FIND EOF

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! RESULTS OUTPUT FOR 1D PROBLEMS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: yminlm = 1.0D-15


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN) :: tout(nsizmx)
DOUBLE PRECISION, INTENT(IN) :: pout(nsizmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcoord(nsizmx),ycoord(nsizmx)
INTEGER :: jcell,jspec
CHARACTER (LEN=40) :: fndiag
CHARACTER (LEN=2) :: strspc


! BEGIN
! =====

! =============================================================================

! U-VELOCITY
DO jcell = 1,ncell
  xcoord(jcell) = xyzcen(1,jcell)
  ycoord(jcell) = urun(1,jcell)/drun(jcell)
  ycoord(jcell) = MAX(1.0D-30,ABS(ycoord(jcell)))
  ycoord(jcell) = SIGN(ycoord(jcell),urun(1,jcell))
END DO
fndiag = 'uvel'//fnproc//fnxres
OPEN(UNIT=9,FILE=fndiag,FORM='FORMATTED')
DO
  READ(9,'(A)',END=8000)
END DO
8000  BACKSPACE(9)
DO jcell = 1,ncell
  WRITE(9,'(2(1PE17.9))')xcoord(jcell),ycoord(jcell)
END DO
WRITE(9,*)
CLOSE(9)

! MASS FLUX
DO jcell = 1,ncell
  xcoord(jcell) = xyzcen(1,jcell)
  ycoord(jcell) = urun(1,jcell)
END DO
fndiag = 'mass'//fnproc//fnxres
OPEN(UNIT=9,FILE=fndiag,FORM='FORMATTED')
DO
  READ(9,'(A)',END=8010)
END DO
8010  BACKSPACE(9)
DO jcell = 1,ncell
  WRITE(9,'(2(1PE17.9))')xcoord(jcell),ycoord(jcell)
END DO
WRITE(9,*)
CLOSE(9)

! V-VELOCITY
DO jcell = 1,ncell
  xcoord(jcell) = xyzcen(1,jcell)
!  YCOORD(JCELL) = URUN(2,JCELL)/DRUN(JCELL)
  ycoord(jcell) = urun(2,jcell)
END DO
fndiag = 'vvel'//fnproc//fnxres
OPEN(UNIT=9,FILE=fndiag,FORM='FORMATTED')
DO
  READ(9,'(A)',END=8020)
END DO
8020  BACKSPACE(9)
DO jcell = 1,ncell
  WRITE(9,'(2(1PE17.9))')xcoord(jcell),ycoord(jcell)
END DO
WRITE(9,*)
CLOSE(9)

! W-VELOCITY
DO jcell = 1,ncell
  xcoord(jcell) = xyzcen(1,jcell)
!  YCOORD(JCELL) = URUN(3,JCELL)/DRUN(JCELL)
  ycoord(jcell) = urun(3,jcell)
END DO
fndiag = 'wvel'//fnproc//fnxres
OPEN(UNIT=9,FILE=fndiag,FORM='FORMATTED')
DO
  READ(9,'(A)',END=8030)
END DO
8030  BACKSPACE(9)
DO jcell = 1,ncell
  WRITE(9,'(2(1PE17.9))')xcoord(jcell),ycoord(jcell)
END DO
WRITE(9,*)
CLOSE(9)

! PRESSURE
DO jcell = 1,ncell
  xcoord(jcell) = xyzcen(1,jcell)
  ycoord(jcell) = pout(jcell)
END DO
fndiag = 'pres'//fnproc//fnxres
OPEN(UNIT=9,FILE=fndiag,FORM='FORMATTED')
DO
  READ(9,'(A)',END=8040)
END DO
8040  BACKSPACE(9)
DO jcell = 1,ncell
  WRITE(9,'(2(1PE17.9))')xcoord(jcell),ycoord(jcell)
END DO
WRITE(9,*)
CLOSE(9)

! TEMPERATURE
DO jcell = 1,ncell
  xcoord(jcell) = xyzcen(1,jcell)
  ycoord(jcell) = tout(jcell)
END DO
fndiag = 'temp'//fnproc//fnxres
OPEN(UNIT=9,FILE=fndiag,FORM='FORMATTED')
DO
  READ(9,'(A)',END=8050)
END DO
8050  BACKSPACE(9)
DO jcell = 1,ncell
  WRITE(9,'(2(1PE17.9))')xcoord(jcell),ycoord(jcell)
END DO
WRITE(9,*)
CLOSE(9)

! DENSITY
DO jcell = 1,ncell
  xcoord(jcell) = xyzcen(1,jcell)
  ycoord(jcell) = drun(jcell)
END DO
fndiag = 'dens'//fnproc//fnxres
OPEN(UNIT=9,FILE=fndiag,FORM='FORMATTED')
DO
  READ(9,'(A)',END=8060)
END DO
8060  BACKSPACE(9)
DO jcell = 1,ncell
  WRITE(9,'(2(1PE17.9))')xcoord(jcell),ycoord(jcell)
END DO
WRITE(9,*)
CLOSE(9)

! ENERGY
DO jcell = 1,ncell
  xcoord(jcell) = xyzcen(1,jcell)
  ycoord(jcell) = erun(jcell)/drun(jcell)
END DO
fndiag = 'ener'//fnproc//fnxres
OPEN(UNIT=9,FILE=fndiag,FORM='FORMATTED')
DO
  READ(9,'(A)',END=8070)
END DO
8070  BACKSPACE(9)
DO jcell = 1,ncell
  WRITE(9,'(2(1PE17.9))')xcoord(jcell),ycoord(jcell)
END DO
WRITE(9,*)
CLOSE(9)

! ENTHALPY
DO jcell = 1,ncell
  xcoord(jcell) = xyzcen(1,jcell)
  ycoord(jcell) = erun(jcell)/drun(jcell) + (pout(jcell)+prefer)/drun(jcell)
END DO
fndiag = 'enth'//fnproc//fnxres
OPEN(UNIT=9,FILE=fndiag,FORM='FORMATTED')
DO
  READ(9,'(A)',END=8080)
END DO
8080  BACKSPACE(9)
DO jcell = 1,ncell
  WRITE(9,'(2(1PE17.9))')xcoord(jcell),ycoord(jcell)
END DO
WRITE(9,*)
CLOSE(9)

! SPECIES
DO jspec = 1,nspec
  DO jcell = 1,ncell
    xcoord(jcell) = xyzcen(1,jcell)
    ycoord(jcell) = yrun(jspec,jcell)/drun(jcell)
  END DO
  WRITE(strspc,'(I2.2)')jspec
  fndiag = 'yf'//strspc//fnproc//fnxres
  OPEN(UNIT=9,FILE=fndiag,FORM='FORMATTED')
  DO
    READ(9,'(A)',END=8090)
  END DO
  8090  BACKSPACE(9)
  DO jcell = 1,ncell
    WRITE(9,'(2(1PE17.9))')xcoord(jcell),MAX(ycoord(jcell),yminlm)
  END DO
  WRITE(9,*)
  CLOSE(9)
END DO

! SPECIES ERROR
DO jcell = 1,ncell
  xcoord(jcell) = xyzcen(1,jcell)
  ycoord(jcell) = zero
  DO jspec = 1,nspec
    ycoord(jcell) = ycoord(jcell) + yrun(jspec,jcell)/drun(jcell)
  END DO
  ycoord(jcell) = one - ycoord(jcell)
END DO
fndiag = 'yfer'//fnproc//fnxres
OPEN(UNIT=9,FILE=fndiag,FORM='FORMATTED')
DO
  READ(9,'(A)',END=8100)
END DO
8100  BACKSPACE(9)
DO jcell = 1,ncell
  WRITE(9,'(2(1PE17.9))')xcoord(jcell),ycoord(jcell)
END DO
WRITE(9,*)
CLOSE(9)

! CELL LEVEL
DO jcell = 1,ncell
  xcoord(jcell) = xyzcen(1,jcell)
  ycoord(jcell) = REAL(nlevel(jcell))
END DO
fndiag = 'levl'//fnproc//fnxres
OPEN(UNIT=9,FILE=fndiag,FORM='FORMATTED')
DO
  READ(9,'(A)',END=8110)
END DO
8110  BACKSPACE(9)
DO jcell = 1,ncell
  WRITE(9,'(2(1PE17.9))')xcoord(jcell),ycoord(jcell)
END DO
WRITE(9,*)
CLOSE(9)

! =============================================================================


RETURN
END SUBROUTINE reso1d
