SUBROUTINE stnncf

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNNCF
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 14-JUL-2024:  CREATED
! 02-DEC-2024:  RSC BUG FIX GLOBAL DOMAIN LENGTH

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REPORTS A STENCIL IN SORTED LOCAL COORDINATES

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: sscale = 1.0D1
DOUBLE PRECISION, PARAMETER :: stotol = 1.0D-20
DOUBLE PRECISION, PARAMETER :: gdltol = 1.0D-10


! LOCAL DATA
! ==========
DOUBLE PRECISION :: scoord(ntstmx)
DOUBLE PRECISION :: xcentc,ycentc,zcentc,ocsize
DOUBLE PRECISION :: xstenc,ystenc,zstenc
INTEGER :: nstloc(ntstmx)
INTEGER :: nslocl(ncstmx)
INTEGER :: jscell,jcsten,jlevel,njsten
INTEGER :: lproc


! BEGIN
! =====

! PROCESSOR ID FOR OUTPUT
lproc = 0

! =============================================================================

! CENTRAL CELL COORDINATES AND SIZE
xcentc = xyzcen(1,icell)
ycentc = xyzcen(2,icell)
zcentc = xyzcen(3,icell)
jlevel = nlevel(icell)
ocsize = ovsize(jlevel)

! RUN THROUGH THE STENCIL
njsten = nosstn(icell)
jscell = nisstn(icell)
DO jcsten = 1, njsten
  nslocl(jcsten) = nssten(jscell)
  jscell = jscell + 1
END DO

DO jcsten = 1, njsten

! STENCIL CELL COORDINATES AND SIZE
! RSC BUG FIX GLOBAL DOMAIN LENGTH
  jscell = nslocl(jcsten)
  xstenc = xyzcen(1,jscell) - xcentc
!  xstenc = xstenc - xgdlen*nint(xstenc/xgdlen)
  xstenc = xstenc - xgphyr*nint(xstenc/xgphyr)
  xstenc = xstenc*ocsize
  ystenc = xyzcen(2,jscell) - ycentc
!  ystenc = ystenc - ygdlen*nint(ystenc/(ygdlen + gdltol))
  ystenc = ystenc - ygphyr*nint(ystenc/(ygphyr + gdltol))
  ystenc = ystenc*ocsize
  zstenc = xyzcen(3,jscell) - zcentc
!  zstenc = zstenc - zgdlen*nint(zstenc/(zgdlen + gdltol))
  zstenc = zstenc - zgphyr*nint(zstenc/(zgphyr + gdltol))
  zstenc = zstenc*ocsize

! MAP TO 1D USING X-Y-Z ORDERING
  nstloc(jcsten) = jscell
  scoord(jcsten) = xstenc + (ystenc + zstenc*sscale)*sscale

END DO

! SORT BY MAPPED RELATIVE COORDINATE
CALL sortri(scoord,nstloc,ntstmx,njsten)

! WRITE OUT THE STENCIL
IF(iproc == lproc)THEN
  WRITE(19,'(I5,I9)')icell,njsten
  DO jcsten = 1,njsten
    jscell = nstloc(jcsten)
    xstenc = (xyzcen(1,jscell) - xcentc)*ocsize
    ystenc = (xyzcen(2,jscell) - ycentc)*ocsize
    zstenc = (xyzcen(3,jscell) - zcentc)*ocsize
    WRITE(19,'(I5,3F9.5)')jcsten,xstenc,ystenc,zstenc
  END DO
  WRITE(19,*)
END IF

! =============================================================================


RETURN
END SUBROUTINE stnncf
