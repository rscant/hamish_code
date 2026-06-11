SUBROUTINE stnnoc(iccell,xyzstn,levstn,stnloc,nostmp)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNNOC
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 14-OCT-2019:  CREATED
! 31-OCT-2020:  RSC REVISED STORAGE FOR STENCILS
! 30-NOV-2022:  RSC UPDATED STENCIL CONSTRUCTION
! 14-JUL-2024:  RSC UPDATED MEMORY MANAGEMENT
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


! ARGUMENTS
! =========
INTEGER, INTENT(IN)       :: iccell
REAL(KIND=dp), INTENT(IN) :: xyzstn(ncmpmx,nsizmx)
INTEGER, INTENT(IN)       :: levstn(nsizmx)
TYPE(stntyp), INTENT(IN)  :: stnloc(nsizmx)
INTEGER, INTENT(IN)       :: nostmp(nsizmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: scoord(ntstmx)
DOUBLE PRECISION :: xcentc,ycentc,zcentc,ocsize
DOUBLE PRECISION :: xstenc,ystenc,zstenc
INTEGER :: nstloc(ntstmx)
INTEGER :: jscell,jcsten,jlevel,njsten
INTEGER :: lproc


! BEGIN
! =====

! PROCESSOR ID FOR OUTPUT
lproc = 0

! =============================================================================

! CENTRAL CELL COORDINATES AND SIZE
xcentc = xyzstn(1,iccell)
ycentc = xyzstn(2,iccell)
zcentc = xyzstn(3,iccell)
jlevel = levstn(iccell)
ocsize = ovsize(jlevel)

! RUN THROUGH THE STENCIL
njsten = nostmp(iccell)
DO jcsten = 1, njsten

! STENCIL CELL COORDINATES AND SIZE
! RSC BUG FIX GLOBAL DOMAIN LENGTH
  jscell = stnloc(iccell) % stencl(jcsten)
  xstenc = xyzstn(1,jscell) - xcentc
!  xstenc = xstenc - xgdlen*nint(xstenc/xgdlen)
  xstenc = xstenc - xgphyr*nint(xstenc/xgphyr)
  xstenc = xstenc*ocsize
  ystenc = xyzstn(2,jscell) - ycentc
!  ystenc = ystenc - ygdlen*nint(ystenc/(ygdlen + gdltol))
  ystenc = ystenc - ygphyr*nint(ystenc/(ygphyr + gdltol))
  ystenc = ystenc*ocsize
  zstenc = xyzstn(3,jscell) - zcentc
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
  WRITE(19,'(I5,I9)')iccell,njsten
  DO jcsten = 1,njsten
    jscell = nstloc(jcsten)
    xstenc = (xyzstn(1,jscell) - xcentc)*ocsize
    ystenc = (xyzstn(2,jscell) - ycentc)*ocsize
    zstenc = (xyzstn(3,jscell) - zcentc)*ocsize
    WRITE(19,'(I5,3F9.5)')jcsten,xstenc,ystenc,zstenc
  END DO
  WRITE(19,*)
END IF

! =============================================================================


RETURN
END SUBROUTINE stnnoc
