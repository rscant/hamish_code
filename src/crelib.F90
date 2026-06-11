SUBROUTINE crelib(xstord,ystord,zstord,nstloc,njsten,ampinv)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CRELIB
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 27-OCT-2018:  CREATED
! 23-JUL-2024:  RSC UPDATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL RECONSTRUCTION IN EACH CELL
! COMPUTES THE MOORE-PENROSE PSEUDO-INVERSE
! FOR A PRESTORED STENCIL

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


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)  :: xstord(ncstmx)
DOUBLE PRECISION, INTENT(IN)  :: ystord(ncstmx)
DOUBLE PRECISION, INTENT(IN)  :: zstord(ncstmx)
INTEGER, INTENT(IN)           :: nstloc(ncstmx)
INTEGER, INTENT(IN)           :: njsten
DOUBLE PRECISION, INTENT(OUT) :: ampinv(ncstmx,npcfmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: amatrx(ncstmx,npcfmx)
DOUBLE PRECISION :: vmatrx(npcfmx,npcfmx)
DOUBLE PRECISION :: vmtrxt(npcfmx,npcfmx)
DOUBLE PRECISION :: wvectr(npcfmx),owvect(npcfmx)
DOUBLE PRECISION :: xstenc,ystenc,zstenc
DOUBLE PRECISION :: hcterm,hsterm,hsxtra,hsdiff
DOUBLE PRECISION :: store1,store2,store3,store4
DOUBLE PRECISION :: thresh,wvcmax
INTEGER :: nkpoly
INTEGER :: jcsten,jscell,jkpoly


! BEGIN
! =====

! =============================================================================

! PRELIMINARIES
! -------------

! CENTRAL CELL SIZE TERM
hcterm = twlfth

! NUMBER OF POLYNOMIAL COEFFICIENTS
nkpoly = npcac4

! =============================================================================

! ASSEMBLE THE COEFFICIENT MATRIX
! -------------------------------

! FOURTH ORDER

! RUN THROUGH THE STENCIL
DO jcsten = 1, njsten

! STENCIL CELL COORDINATES AND SIZE
  jscell = nstloc(jcsten)
  xstenc = xstord(jscell)
  ystenc = ystord(jscell)
  zstenc = zstord(jscell)

! STENCIL CELL SIZE TERMS
  hsterm = twlfth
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

! SINGULAR VALUE DECOMPOSITION
CALL svdcmp(amatrx,njsten,nkpoly,ncstmx,npcfmx,wvectr,vmatrx)

! -----------------------------------------------------------------------------

! MIN/MAX SINGULAR VALUES
! -----------------------
wvcmax = MAXVAL(wvectr(1:nkpoly))
thresh = tolsvd*wvcmax
owvect(1:nkpoly) = zero
WHERE (wvectr(1:nkpoly) >= thresh) owvect(1:nkpoly) = one/wvectr(1:nkpoly)

! -----------------------------------------------------------------------------

! STORE THE MOORE-PENROSE PSEUDO-INVERSE
! --------------------------------------
! AS ITS TRANSPOSE
! (A^-1)^T = U W^-1 V^T
vmtrxt(1:nkpoly,1:nkpoly) = TRANSPOSE(vmatrx(1:nkpoly,1:nkpoly))
DO jkpoly = 1, nkpoly
  vmtrxt(jkpoly,1:nkpoly) = vmtrxt(jkpoly,1:nkpoly)*owvect(jkpoly)
END DO
ampinv(1:njsten,1:nkpoly)  &
      = MATMUL(amatrx(1:njsten,1:nkpoly),vmtrxt(1:nkpoly,1:nkpoly))

! =============================================================================


RETURN
END SUBROUTINE crelib
