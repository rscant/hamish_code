SUBROUTINE cresto(iccell,xyzstn,levstn,stnloc,nostmp)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CRESTO
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 27-OCT-2018:  CREATED
! 28-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL RECONSTRUCTION IN EACH CELL
! COMPUTES THE SVD FOR A STENCIL
! AND OUTPUTS THE RELEVANT INFORMATION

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
INTEGER, INTENT(IN)      :: iccell
INTEGER, INTENT(IN)      :: xyzstn(ncmpmx,nsizmx)
TYPE(stntyp), INTENT(IN) :: stnloc(nsizmx)
INTEGER, INTENT(IN)      :: nostmp(nsizmx)
INTEGER, INTENT(IN)      :: levstn(nsizmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: amatrx(ntstmx,npcfmx)
DOUBLE PRECISION :: vmatrx(npcfmx,npcfmx)
DOUBLE PRECISION :: wvectr(npcfmx)
DOUBLE PRECISION :: varvec(npcfmx)
DOUBLE PRECISION :: xcentc,ycentc,zcentc,ccsize,ocsize
DOUBLE PRECISION :: xstenc,ystenc,zstenc,cssize
DOUBLE PRECISION :: hcterm,hsterm,hsxtra,hsdiff
DOUBLE PRECISION :: store1,store2,store3,store4
DOUBLE PRECISION :: condno,wvcmin,wvcmax,fornow
DOUBLE PRECISION :: thresh,varmin,varmax
INTEGER :: njsten,nkpoly
INTEGER :: jcsten,jscell,jkpoly,jclevl,jslevl

INTEGER :: lproc


! BEGIN
! =====
lproc = 0
IF(iproc == lproc)WRITE(6,*)'CRESTO',iccell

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
njsten = nostmp(iccell)
nkpoly = npcac4

! RUN THROUGH THE STENCIL
DO jcsten = 1, njsten

! STENCIL CELL COORDINATES AND SIZE
  jscell = stnloc(iccell) % stencl(jcsten)
  xstenc = xyzstn(1,jscell) - xcentc
  xstenc = xstenc - xgdlen*nint(xstenc/xgdlen)
  xstenc = xstenc*ocsize
  ystenc = xyzstn(2,jscell) - ycentc
  ystenc = ystenc - ygdlen*nint(ystenc/(ygdlen + gdltol))
  ystenc = ystenc*ocsize
  zstenc = xyzstn(3,jscell) - zcentc
  zstenc = zstenc - zgdlen*nint(zstenc/(zgdlen + gdltol))
  zstenc = zstenc*ocsize
  jslevl = nlevel(jscell)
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

! SINGULAR VALUE DECOMPOSITION
CALL svdcmp(amatrx,njsten,nkpoly,ntstmx,npcfmx,wvectr,vmatrx)

! -----------------------------------------------------------------------------

! SINGULAR VALUES
! ---------------
wvcmin = wvectr(1)
wvcmax = wvectr(1)
DO jkpoly = 2, nkpoly
  wvcmin = MIN(wvcmin,wvectr(jkpoly))
  wvcmax = MAX(wvcmax,wvectr(jkpoly))
END DO

IF(iproc == lproc)THEN
  WRITE(19,*)'Min W, Max W, Cond no'
  condno = wvcmax/(wvcmin + toldiv)
  WRITE(19,'(3(1PE12.4))')wvcmin,wvcmax,condno
  WRITE(19,*)
END IF

! -----------------------------------------------------------------------------

! V columns
! ---------
! IF(iproc == lproc)then
!  WRITE(6,*)'V columns'
!  DO jcsten = 1, nkpoly
!    IF(wvectr(jcsten) < wvclim)THEN
!      WRITE(6,'(I5,1PE12.4)')jcsten,wvectr(jcsten)
!      thresh = zero
!      DO jkpoly = 1, nkpoly
!        fornow = vmatrx(jkpoly,jcsten)
!        thresh = thresh + fornow*fornow
!        WRITE(6,'(I8,1PE12.4)')jkpoly,fornow
!      END DO
!      WRITE(6,'(8X,1PE12.4)')thresh
!      WRITE(6,*)
!    END IF
!  END DO
!  WRITE(6,*)
! END IF

! -----------------------------------------------------------------------------

! VARIANCES
! ---------
varvec(1) = zero
DO jcsten = 1, nkpoly
  thresh = zero
  DO jkpoly = 1, nkpoly
    fornow = vmatrx(jcsten,jkpoly)/wvectr(jkpoly)
    thresh = thresh + fornow*fornow
  END DO
  varvec(jcsten) = thresh
END DO

varmin = varvec(1)
varmax = varvec(1)
DO jkpoly = 2, nkpoly
  varmin = MIN(varmin,varvec(jkpoly))
  varmax = MAX(varmax,varvec(jkpoly))
END DO
WRITE(19,*)'Min var, Max var'
WRITE(19,'(2(1PE12.4))')varmin,varmax
WRITE(19,*)

! =============================================================================


RETURN
END SUBROUTINE cresto
