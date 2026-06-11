SUBROUTINE crcocf(ncrstn)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CRCOCF
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 13-JUL-2019:  CREATED
! 31-OCT-2020:  RSC REVISED STORAGE FOR STENCILS
! 06-MAR-2022:  RSC BUG FIX ZERO DOMAIN LENGTH
! 28-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 02-DEC-2024:  RSC BUG FIX GLOBAL DOMAIN LENGTH

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL RECONSTRUCTION IN EACH CELL
! REPORTS CONDITION NUMBER
! FOR STENCILS IN COMPACT FORM

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: tolsvd = 1.0D-5
DOUBLE PRECISION, PARAMETER :: sscale = 1.0D1

! RSC BUG FIX ZERO DOMAIN LENGTH
DOUBLE PRECISION, PARAMETER :: gdltol = 1.0D-10


! ARGUMENTS
! =========
INTEGER, INTENT(IN) :: ncrstn


! LOCAL DATA
! ==========
DOUBLE PRECISION :: amatrx(ntstmx,npcfmx)
DOUBLE PRECISION :: vmatrx(npcfmx,npcfmx)
DOUBLE PRECISION :: wvectr(npcfmx)
DOUBLE PRECISION :: varvec(npcfmx)
DOUBLE PRECISION :: scoord(ntstmx)
DOUBLE PRECISION :: xcentc,ycentc,zcentc,ccsize,ocsize
DOUBLE PRECISION :: xstenc,ystenc,zstenc,cssize
DOUBLE PRECISION :: hcterm,hsterm,hsxtra,hsdiff
DOUBLE PRECISION :: store1,store2,store3,store4
DOUBLE PRECISION :: wvcmin,wvcmax,thresh
DOUBLE PRECISION :: varmin,varmax,fornow
INTEGER :: nstloc(ntstmx)
INTEGER :: njsten,nkpoly
INTEGER :: jclevl,jcsten,jscell,jslevl,jkpoly,jindex


! BEGIN
! =====

! =============================================================================

! PRELIMINARIES
! -------------

! CENTRAL CELL COORDINATES AND SIZE
xcentc = xyzcen(1,icell)
ycentc = xyzcen(2,icell)
zcentc = xyzcen(3,icell)
jclevl = nlevel(icell)
ccsize = hcsize(jclevl)
ocsize = ovsize(jclevl)

! CENTRAL CELL SIZE TERM
hcterm = twlfth

! =============================================================================

! POLYNOMIAL COEFFICIENTS
! -----------------------

! ASSEMBLE THE COEFFICIENT MATRIX
! -------------------------------

! STENCIL SIZE AND NUMBER OF POLYNOMIAL COEFFICIENTS
njsten = nosstn(icell)
nkpoly = npcac4
jindex = nisstn(icell)

! FOURTH ORDER

! RUN THROUGH THE STENCIL
DO jcsten = 1, njsten

! STENCIL CELL COORDINATES AND SIZE
! RSC BUG FIX ZERO DOMAIN LENGTH
! RSC BUG FIX GLOBAL DOMAIN LENGTH
  jscell = nssten(jindex)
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
  jslevl = nlevel(jscell)
  cssize = hcsize(jslevl)*ocsize

! MAP TO 1D USING X-Y-Z ORDERING
  nstloc(jcsten) = jscell
  scoord(jcsten) = xstenc + (ystenc + zstenc*sscale)*sscale

! STENCIL CELL SIZE TERMS
  hsterm = twlfth*cssize*cssize
  hsxtra = two*hsterm
  hsdiff = hsterm - hcterm

! COEFFICIENT MATRIX ELEMENTS
  amatrx(jcsten,1) = xstenc
  store1 = xstenc*xstenc
  amatrx(jcsten,2) = store1 + hsdiff
  store1 = store1 + hsterm
  amatrx(jcsten,3) = (store1 + hsxtra)*xstenc

  amatrx(jcsten,4) = ystenc
  store4 = ystenc*xstenc
  amatrx(jcsten,5) = store4
  store2 = ystenc*ystenc
  amatrx(jcsten,6) = store2 + hsdiff
  amatrx(jcsten,7) = store1*ystenc
  store2 = store2 + hsterm
  amatrx(jcsten,8) = store2*xstenc
  amatrx(jcsten,9) = (store2 + hsxtra)*ystenc

  amatrx(jcsten,10) = zstenc
  amatrx(jcsten,11) = zstenc*xstenc
  amatrx(jcsten,12) = zstenc*ystenc
  store3 = zstenc*zstenc
  amatrx(jcsten,13) = store3 + hsdiff
  amatrx(jcsten,14) = store1*zstenc
  amatrx(jcsten,15) = store4*zstenc
  store3 = store3 + hsterm
  amatrx(jcsten,16) = store3*xstenc
  amatrx(jcsten,17) = store2*zstenc
  amatrx(jcsten,18) = store3*ystenc
  amatrx(jcsten,19) = (store3 + hsxtra)*zstenc

  jindex = jindex + 1

END DO
! RUN THROUGH THE STENCIL

! SORT BY MAPPED RELATIVE COORDINATE
CALL sortri(scoord,nstloc,ntstmx,njsten)

! -----------------------------------------------------------------------------

! SINGULAR VALUE DECOMPOSITION
CALL svdcmp(amatrx,njsten,nkpoly,ntstmx,npcfmx,wvectr,vmatrx)

! -----------------------------------------------------------------------------

! REPORT THE SVD ANALYSIS
! -----------------------
! SINGULAR VALUES
wvcmin = wvectr(1)
wvcmax = wvectr(1)
DO jkpoly = 2,nkpoly
  wvcmin = MIN(wvcmin,wvectr(jkpoly))
  wvcmax = MAX(wvcmax,wvectr(jkpoly))
END DO

! VARIANCES
varvec(1) = zero
DO jcsten = 1, nkpoly
  thresh = zero
  DO jkpoly = 1, nkpoly
    fornow = vmatrx(jcsten,jkpoly)/(wvectr(jkpoly)+tolsvd)
    thresh = thresh + fornow*fornow
  END DO
  varvec(jcsten) = thresh
END DO
varmin = varvec(1)
varmax = varvec(1)
DO jkpoly = 1, nkpoly
  varmin = MIN(varmin,varvec(jkpoly))
  varmax = MAX(varmax,varvec(jkpoly))
END DO

WRITE(ncrstn,'(3I8,3(1PE12.4))')iproc,itime,icell,wvcmin,wvcmax,  &
                                wvcmax/(wvcmin+tolsvd)
WRITE(ncrstn,'(24X,2(1PE12.4))')varmin,varmax

WRITE(ncrstn,'(8X,I8,3(1PE12.4))')icell,  &
      xyzcen(1,icell),xyzcen(2,icell),xyzcen(3,icell)
WRITE(ncrstn,'(8X,3I8)')icell,nlevel(icell),nosstn(icell)
jindex = nisstn(icell)
! RSC BUG FIX GLOBAL DOMAIN LENGTH
DO jcsten = 1, nosstn(icell)
  jscell = nssten(jindex)
  xstenc = xyzcen(1,jscell) - xyzcen(1,icell)
!  xstenc = xstenc - xgdlen*nint(xstenc/xgdlen)
  xstenc = xstenc - xgphyr*nint(xstenc/xgphyr)
  xstenc = xstenc*ocsize
  ystenc = xyzcen(2,jscell) - xyzcen(2,icell)
!  ystenc = ystenc - ygdlen*nint(ystenc/(ygdlen + gdltol))
  ystenc = ystenc - ygphyr*nint(ystenc/(ygphyr + gdltol))
  ystenc = ystenc*ocsize
  zstenc = xyzcen(3,jscell) - xyzcen(3,icell)
!  zstenc = zstenc - zgdlen*nint(zstenc/(zgdlen + gdltol))
  zstenc = zstenc - zgphyr*nint(zstenc/(zgphyr + gdltol))
  zstenc = zstenc*ocsize
  jslevl = nlevel(jscell)
  WRITE(ncrstn,'(3I8,3(1PE15.7))')jcsten,jslevl,jscell,xstenc,ystenc,zstenc
  jindex = jindex + 1
END DO
WRITE(ncrstn,*)

! =============================================================================


RETURN
END SUBROUTINE crcocf
