SUBROUTINE crestn(iccell,ncstmp,noctmp,xyzstn,levstn,wvectr,vmatrx)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CRESTN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 27-OCT-2018:  CREATED
! 28-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 02-DEC-2024:  RSC BUG FIX GLOBAL DOMAIN LENGTH

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL RECONSTRUCTION IN EACH CELL
! COMPUTES THE SINGULAR VALUE DECOMPOSITION FOR A CANDIDATE STENCIL
! RETURNS THE VECTOR OF SINGULAR VALUES
!         THE V-MATRIX (TRANSPOSE)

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
DOUBLE PRECISION, PARAMETER :: tolwvc = 5.0D-1
DOUBLE PRECISION, PARAMETER :: toldiv = 1.0D-10
DOUBLE PRECISION, PARAMETER :: gdltol = 1.0D-10


! ARGUMENTS
! =========
INTEGER, INTENT(IN OUT)          :: iccell
INTEGER, INTENT(IN)              :: ncstmp(ntstmx)
INTEGER, INTENT(IN)              :: noctmp
REAL(KIND=dp), INTENT(IN)        :: xyzstn(ncmpmx,nsizmx)
INTEGER, INTENT(IN)              :: levstn(nsizmx)
DOUBLE PRECISION, INTENT(IN OUT) :: wvectr(npcfmx)
DOUBLE PRECISION, INTENT(IN OUT) :: vmatrx(npcfmx,npcfmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: amatrx(ntstmx,npcfmx)
DOUBLE PRECISION :: xcentc,ycentc,zcentc,ccsize,ocsize
DOUBLE PRECISION :: xstenc,ystenc,zstenc,cssize
DOUBLE PRECISION :: hcterm,hsterm,hsxtra,hsdiff
DOUBLE PRECISION :: store1,store2,store3,store4
INTEGER :: njsten,nkpoly
INTEGER :: jcsten,jscell,jclevl,jslevl


! BEGIN
! =====

! =============================================================================

! PRELIMINARIES
! -------------

! CENTRAL CELL COORDINATES AND SIZE
xcentc = xyzstn(1,iccell)
ycentc = xyzstn(2,iccell)
zcentc = xyzstn(3,iccell)
jclevl = levstn(iccell)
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
! FOURTH ORDER
njsten = noctmp
nkpoly = npcac4

! RUN THROUGH THE STENCIL
DO jcsten = 1, njsten

! STENCIL CELL COORDINATES AND SIZE
! RSC BUG FIX GLOBAL DOMAIN LENGTH
  jscell = ncstmp(jcsten)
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
  jslevl = levstn(jscell)
  cssize = hcsize(jslevl)*ocsize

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

END DO
! RUN THROUGH THE STENCIL

! -----------------------------------------------------------------------------

! COMPUTE THE MOORE-PENROSE PSEUDO-INVERSE
! ----------------------------------------
! AS U,V^T,W

! SINGULAR VALUE DECOMPOSITION
CALL svdcmp(amatrx,njsten,nkpoly,ntstmx,npcfmx,wvectr,vmatrx)

! =============================================================================


RETURN
END SUBROUTINE crestn
