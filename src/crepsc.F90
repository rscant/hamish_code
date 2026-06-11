SUBROUTINE crepsc

! *****************************************************************************

! CREPSC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-FEB-2025:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL RECONSTRUCTION IN EACH CELL
! SECTORAL STENCILS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: gdltol = 1.0D-10
DOUBLE PRECISION, PARAMETER :: stntol = 1.0D-10
DOUBLE PRECISION, PARAMETER :: tolsvd = 1.0D-5


! LOCAL DATA
! ==========
DOUBLE PRECISION :: amatrx(ncstmx,npcfmx)
DOUBLE PRECISION :: vmatrx(npcfmx,npcfmx)
DOUBLE PRECISION :: bvectr(ncstmx)
DOUBLE PRECISION :: wvectr(npcfmx),owvect(npcfmx)
DOUBLE PRECISION :: tvectr(npcfmx)
DOUBLE PRECISION :: pcoloc(0:npcfmx)
DOUBLE PRECISION :: smindy(nspcmx,0:nfacmx)
DOUBLE PRECISION :: smindu(ncmpmx,0:nfacmx)
DOUBLE PRECISION :: smindd(0:nfacmx),sminde(0:nfacmx)
DOUBLE PRECISION :: xcentc,ycentc,zcentc,ccsize,ocsize
DOUBLE PRECISION :: xstenc,ystenc,zstenc,cssize
DOUBLE PRECISION :: dfcent,ufcent,efcent,yfcent
DOUBLE PRECISION :: thresh,wvcmax
INTEGER :: nslocl(ncstmx)
INTEGER :: nslocc(ntstmx,nfacmx)
INTEGER :: njstec(nfacmx)
INTEGER :: jcstec(nfacmx)
INTEGER :: jscell,jcsten,njsten,nkpoly
INTEGER :: jcomp,jspec
INTEGER :: jclevl,jslevl
INTEGER :: issect,jsecno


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

! =============================================================================

! LOCAL COPY OF SECTORAL STENCILS
njsten = nosstn(icell)
jscell = nisstn(icell)
jcstec = 0
DO jcsten = 1, njsten
  issect = int(nssect(jscell),kind=int8)
  issect = nsctbl(issect)
  DO WHILE (issect > 0)
    jsecno = MOD(issect,nstbas)
    jcstec(jsecno) = jcstec(jsecno) + 1
    nslocc(jcstec(jsecno),jsecno) = nssten(jscell)
    issect = issect/nstbas
  END DO
  jscell = jscell + 1
END DO
DO jsecno = 1, nface
  njstec(jsecno) = jcstec(jsecno)
END DO

! =============================================================================

! POLYNOMIAL COEFFICIENTS
! -----------------------

! RUN THROUGH THE SECTORS
DO jsecno = 1, nface

! CHECK SECTORAL STENCIL SIZE
  njsten = njstec(jsecno)
  IF(njsten >= njsec2)THEN

!   SECOND ORDER
    nkpoly = npcac2

!   ASSEMBLE THE COEFFICIENT MATRIX
!   -------------------------------

!   RUN THROUGH THE SECTORAL STENCIL
    DO jcsten = 1, njsten

      jscell = nslocc(jcsten,jsecno)
      xstenc = xyzcen(1,jscell) - xcentc
      xstenc = xstenc - xgphyr*nint(xstenc/xgphyr)
      xstenc = xstenc*ocsize
      ystenc = xyzcen(2,jscell) - ycentc
      ystenc = ystenc - ygphyr*nint(ystenc/(ygphyr + gdltol))
      ystenc = ystenc*ocsize
      zstenc = xyzcen(3,jscell) - zcentc
      zstenc = zstenc - zgphyr*nint(zstenc/(zgphyr + gdltol))
      zstenc = zstenc*ocsize
      jslevl = nlevel(jscell)
      cssize = hcsize(jslevl)*ocsize

!     COEFFICIENT MATRIX ELEMENTS
      amatrx(jcsten,1) = xstenc
      amatrx(jcsten,2) = ystenc
      amatrx(jcsten,3) = zstenc

    END DO
!   RUN THROUGH THE SECTORAL STENCIL
  
!   ---------------------------------------------------------------------------

!   COMPUTE THE MOORE-PENROSE PSEUDO-INVERSE
!   ----------------------------------------

!   SINGULAR VALUE DECOMPOSITION
    CALL svdcmp(amatrx,njsten,nkpoly,ncstmx,npcfmx,wvectr,vmatrx)

!   ---------------------------------------------------------------------------

!   EDIT THE SINGULAR VALUES, GIVEN A TOLERANCE
    wvcmax = MAXVAL(wvectr(1:nkpoly))
    thresh = tolsvd*wvcmax
    owvect(1:nkpoly) = zero
    WHERE (wvectr(1:nkpoly) >= thresh) owvect(1:nkpoly) = one/wvectr(1:nkpoly)

!   ---------------------------------------------------------------------------

!   EVALUATE THE POLYNOMIAL COEFFICIENTS
!   ------------------------------------

!   DENSITY
!   -------
    dfcent = dsor(icell)
    DO jcsten = 1, njsten
      jscell = nslocl(jcsten)
      bvectr(jcsten) = dsor(jscell) - dfcent
    END DO

    tvectr(1:nkpoly) = MATMUL(bvectr(1:njsten),amatrx(1:njsten,1:nkpoly))
    tvectr(1:nkpoly) = tvectr(1:nkpoly)*owvect(1:nkpoly)

    pcoloc(1:nkpoly) = MATMUL(vmatrx(1:nkpoly,1:nkpoly),tvectr(1:nkpoly))
    pcoloc(0) = dfcent
    pcosfd(0:nkpoly,jsecno) = pcoloc(0:nkpoly)

    smindd(jsecno) = pcoloc(1)*pcoloc(1)  &
                   + pcoloc(2)*pcoloc(2)  &
                   + pcoloc(3)*pcoloc(3)

!   ---------------------------------------------------------------------------

!   VELOCITY
!   --------
    DO jcomp = 1, ncomp

      ufcent = usor(jcomp,icell)
      DO jcsten = 1, njsten
        jscell = nslocl(jcsten)
        bvectr(jcsten) = usor(jcomp,jscell) - ufcent
      END DO

      tvectr(1:nkpoly) = MATMUL(bvectr(1:njsten),amatrx(1:njsten,1:nkpoly))
      tvectr(1:nkpoly) = tvectr(1:nkpoly)*owvect(1:nkpoly)

      pcoloc(1:nkpoly) = MATMUL(vmatrx(1:nkpoly,1:nkpoly),tvectr(1:nkpoly))
      pcoloc(0) = ufcent
      pcosfu(0:nkpoly,jcomp,jsecno) = pcoloc(0:nkpoly)

      smindu(jcomp,jsecno) = pcoloc(1)*pcoloc(1)  &
                           + pcoloc(2)*pcoloc(2)  &
                           + pcoloc(3)*pcoloc(3)

    END DO

!   ---------------------------------------------------------------------------

!   INTERNAL ENERGY
!   ---------------
    efcent = esor(icell)
    DO jcsten = 1, njsten
      jscell = nslocl(jcsten)
      bvectr(jcsten) = esor(jscell) - efcent
    END DO

    tvectr(1:nkpoly) = MATMUL(bvectr(1:njsten),amatrx(1:njsten,1:nkpoly))
    tvectr(1:nkpoly) = tvectr(1:nkpoly)*owvect(1:nkpoly)

    pcoloc(1:nkpoly) = MATMUL(vmatrx(1:nkpoly,1:nkpoly),tvectr(1:nkpoly))
    pcoloc(0) = efcent
    pcosfe(0:nkpoly,jsecno) = pcoloc(0:nkpoly)

    sminde(jsecno) = pcoloc(1)*pcoloc(1)  &
                   + pcoloc(2)*pcoloc(2)  &
                   + pcoloc(3)*pcoloc(3)

!   ---------------------------------------------------------------------------

!   SPECIES MASS FRACTION
!   ---------------------
    DO jspec = 1, nspec

      yfcent = ysor(jspec,icell)
      DO jcsten = 1, njsten
        jscell = nslocl(jcsten)
        bvectr(jcsten) = ysor(jspec,jscell) - yfcent
      END DO

      tvectr(1:nkpoly) = MATMUL(bvectr(1:njsten),amatrx(1:njsten,1:nkpoly))
      tvectr(1:nkpoly) = tvectr(1:nkpoly)*owvect(1:nkpoly)

      pcoloc(1:nkpoly) = MATMUL(vmatrx(1:nkpoly,1:nkpoly),tvectr(1:nkpoly))
      pcoloc(0) = yfcent
      pcosfy(0:nkpoly,jspec,jsecno) = pcoloc(0:nkpoly)

      smindy(jspec,jsecno) = pcoloc(1)*pcoloc(1)  &
                           + pcoloc(2)*pcoloc(2)  &
                           + pcoloc(3)*pcoloc(3)

    END DO

!   ---------------------------------------------------------------------------

  END IF
! CHECK SECTORAL STENCIL SIZE

END DO
! RUN THROUGH THE SECTORS

! =============================================================================

! STENCIL WEIGHTS
  CALL cresm4(smindd,smindu,sminde,smindy)

! =============================================================================


RETURN
END SUBROUTINE crepsc
