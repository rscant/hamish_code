SUBROUTINE flamod

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! FLAMOD
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 09-JAN-2022:  CREATED
! 28-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 02-DEC-2024:  RSC BUG FIX GLOBAL DOMAIN LENGTH

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! IMPOSES MODIFICATIONS ONTO A PRE-EXISTING SOLUTION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION :: phigrd,ystoic
PARAMETER(phigrd=2.0D0, ystoic=2.0D-2)

DOUBLE PRECISION :: ffrac
PARAMETER(ffrac=4.5D-1)

DOUBLE PRECISION :: wch4,wo2,wn2,airrat
PARAMETER(wch4=1.6D1, wo2=3.2D1, wn2=2.8D1, airrat=3.7619D0)

DOUBLE PRECISION :: xmidpt,xfinis,swidth
PARAMETER(xmidpt = 3.0D-2, xfinis = 5.0D-2, swidth = 1.0D2)


! FUNCTION
! ========
DOUBLE PRECISION :: erfunc
EXTERNAL erfunc


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcoord,ycoord,zcoord
! DOUBLE PRECISION argmnt,smfunc
! DOUBLE PRECISION smch4,smo2,smn2,stotal,phifun
INTEGER :: jcell


! =============================================================================

! BEGIN
! =====

! RUN THOUGH ALL CELLS
DO jcell = 1, ncell

  xcoord = xyzcen(1,jcell)
  ycoord = xyzcen(2,jcell)
  zcoord = xyzcen(3,jcell)

!  IF(xcoord <= xfinis)THEN

!!   SMOOTHING
!    argmnt = (xcoord - xmidpt)*swidth
!    smfunc = half*(one + erfunc(-argmnt))
!    IF(iproc == 0)THEN
!      WRITE(6,'(I8,2(1PE12.4))')jcell,xcoord,smfunc
!    END IF

!!   SPECIES MASS FRACTIONS
!    RSC BUG FIX GLOBAL DOMAIN LENGTH
!!    phifun = one + smfunc*phigrd*(ycoord - ystoic)/ygdlen
!    phifun = one + smfunc*phigrd*(ycoord - ystoic)/ygphyr
!    phifun = MAX(phifun,zero)
!!    phifun = one
!    smch4 = ffrac*phifun*wch4
!    smo2 = two*ffrac*wo2
!    smn2 = ((one-ffrac)*phifun + two*ffrac*airrat)*wn2
!    stotal = smch4 + smo2 + smn2
!    stotal = one/stotal
!!          IF(iproc == 0)THEN
!!            WRITE(6,'(4I8)')iproc,itime,irkstp,jbcell
!!            WRITE(6,'(6(1PE12.4))')ycoord,phifun,
!!     +            smch4*stotal,smo2*stotal,smn2*stotal,stotal
!!          END IF

!!   SET LOCAL MASS FRACTIONS
!    yrun(1,jcell) = smch4*stotal
!    yrun(2,jcell) = smo2*stotal
!    yrun(16,jcell) = smn2*stotal

!!   SET LOCAL DENSITY

!!   CONVERT TO CONSERVATIVE VARIABLES
!    yrun(1,jcell) =  drun(jcell)*yrun(1,jcell)
!    yrun(2,jcell) =  drun(jcell)*yrun(2,jcell)
!    yrun(16,jcell) = drun(jcell)*yrun(16,jcell)

!  END IF

END DO

! =============================================================================


RETURN
END SUBROUTINE flamod
