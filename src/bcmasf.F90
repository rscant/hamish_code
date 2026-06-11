SUBROUTINE bcmasf(jindex,gbcloc,btime,ybcval,yconst)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! BCMASF
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 10-MAY-2009:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! IMPOSES BC FOR SPECIES MASS FRACTIONS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: gdltol=1.0D-10

DOUBLE PRECISION, PARAMETER :: phigrd=2.0D0
DOUBLE PRECISION, PARAMETER :: ystoic=2.0D-2

DOUBLE PRECISION, PARAMETER :: ffrac=4.5D-1

DOUBLE PRECISION, PARAMETER :: wch4=1.6D1
DOUBLE PRECISION, PARAMETER :: wo2=3.2D1
DOUBLE PRECISION, PARAMETER :: wn2=2.8D1
DOUBLE PRECISION, PARAMETER :: airrat=3.7619D0


! ARGUMENTS
! =========
INTEGER, INTENT(IN)           :: jindex
DOUBLE PRECISION, INTENT(IN)  :: gbcloc(ncmpmx)
DOUBLE PRECISION, INTENT(IN)  :: btime
DOUBLE PRECISION, INTENT(OUT) :: ybcval(nspcmx)
DOUBLE PRECISION, INTENT(OUT) :: yconst


! LOCAL DATA
! ==========
DOUBLE PRECISION :: bltime,cbcsiz,xcoord,ycoord,zcoord
! DOUBLE PRECISION smch4,smo2,smn2,stotal,phifun
INTEGER :: jbcell,jbface,jblevl,jbspec


! =============================================================================

! BEGIN
! =====

! BC CELL DATA
jbcell = nbccel(jindex)
jbface = nbcfac(jindex)
jblevl = nlevel(jbcell)

! BC TIME
bltime = btime

! BC COORDINATES
cbcsiz = hcsize(jblevl)
xcoord = bcoord(1,jindex) + gbcloc(1)*cbcsiz
ycoord = bcoord(2,jindex) + gbcloc(2)*cbcsiz
zcoord = bcoord(3,jindex) + gbcloc(3)*cbcsiz

!! INLET SPECIES MASSES
! phifun = one + phigrd*(ycoord - ystoic)/(ygdlen + gdltol)
! phifun = MAX(phifun,zero)
!! phifun = one
! smch4 = ffrac*phifun*wch4
! smo2 = two*ffrac*wo2
! smn2 = ((one-ffrac)*phifun + two*ffrac*airrat)*wn2
! stotal = smch4 + smo2 + smn2
! stotal = one/stotaL
!!      IF(iproc == 0)THEN
!!        WRITE(6,'(4I8)')iproc,itime,irkstp,jbcell
!!        WRITE(6,'(6(1PE12.4))')ycoord,phifun,
!!     +        smch4*stotal,smo2*stotal,smn2*stotal,stotal
!!      END IF

! SET LOCAL MASS FRACTIONS
DO jbspec = 1,nspec
  ybcval(jbspec) = ybcset(jbspec,jbface)
END DO
! ybcval(1) = smch4*stotaL
! ybcval(2) = smo2*stotaL
! ybcval(16) = smn2*stotaL
yconst = ybcnst(jbface)

! =============================================================================


RETURN
END SUBROUTINE bcmasf
