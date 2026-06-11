SUBROUTINE stnsan

! *****************************************************************************

! STNSAN
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 28-FEB-2025:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! RENO+ IMPLEMENTATION
! ANALYSES THE SECTORAL STENCILS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! =============================================================================

! GLOBAL PARAMETERS
! -----------------
! nsizmx : max number of cells on this processor
! ncmpmx : max number of components
! ncstmx : max number of cells in the central stencil
! nlevmx : max number of cell levels
! ninvmx : max number of stored stencils

! =============================================================================

! GLOBAL DATA
! -----------
! input only
! ovsize(0:nlevmx) : reciprocal cell size for every level
! nostor(ninvmx) : number of cells in each stored stencil
! scstor(ncstmx,ninvmx) : xyz-order index of each cell in the stored stencil
!                         in the static library
! scsdyn(ncstmx,ninvmx) : xyz-order index of each cell in the stored stencil
!                         in the dynamic library
! nmpinv : number of stored stencils in the static library
! nmpdyn : number of stored stencils in the dynamic library

! =============================================================================

! LOCAL PARAMETERS GLOBALLY DEFINED
! ----------------
! ntstmx : max number of cells in the temporary stencil

! =============================================================================


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: gdltol = 1.0D-10
DOUBLE PRECISION, PARAMETER :: stntol = 1.0D-10
DOUBLE PRECISION, PARAMETER :: tolsvd = 1.0D-5


! LOCAL DATA
! ==========
DOUBLE PRECISION :: amatrx(ncstmx,npcfmx)
DOUBLE PRECISION :: vmatrx(npcfmx,npcfmx)
DOUBLE PRECISION :: wvectr(npcfmx),owvect(npcfmx)
DOUBLE PRECISION :: thresh,wvcmax
DOUBLE PRECISION :: xcentc,ycentc,zcentc
DOUBLE PRECISION :: xstenc,ystenc,zstenc
DOUBLE PRECISION :: ccsize,cssize,ocsize
INTEGER :: nslocc(ntstmx,nfacmx)
INTEGER :: njstec(nfacmx)
INTEGER :: jcstec(nfacmx)
INTEGER :: jcell,jrncel,jscell,jcsten,njsten,njstcc,nkpoly
!INTEGER :: jkpoly
INTEGER :: jclevl,jslevl
INTEGER :: issect,jsecno


! BEGIN
! =====

! =============================================================================

! RUN THROUGH ALL INTERIOR CELLS
! ------------------------------
!DO jcell = 1, ncelhw
DO jcell = 1, ncell

! CENTRAL CELL COORDINATES AND SIZE
  xcentc = xyzcen(1,jcell)
  ycentc = xyzcen(2,jcell)
  zcentc = xyzcen(3,jcell)
  jclevl = nlevel(jcell)
  ccsize = hcsize(jclevl)
  ocsize = ovsize(jclevl)

! LOCAL COPY OF SECTORAL STENCILS
  njsten = nosstn(jcell)
  jscell = nisstn(jcell)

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

! RUN THROUGH THE SECTORS
  DO jsecno = 1, nface

!   RUN THROUGH THE SECTORAL STENCIL
    DO jcsten = 1, njstec(jsecno)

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
  
    IF(njstec(jsecno) > 0)THEN
            
!     SINGULAR VALUE DECOMPOSITION
      njstcc = njstec(jsecno)
      nkpoly = npcac2
      CALL svdcmp(amatrx,njstcc,nkpoly,ncstmx,npcfmx,wvectr,vmatrx)

!     EDIT THE SINGULAR VALUES, GIVEN A TOLERANCE
      wvcmax = MAXVAL(wvectr(1:nkpoly))
      thresh = tolsvd*wvcmax
      owvect(1:nkpoly) = zero
      WHERE (wvectr(1:nkpoly) >= thresh) owvect(1:nkpoly) = one/wvectr(1:nkpoly)

    END IF
  
  END DO
! RUN THROUGH THE SECTORS
  
END DO
! RUN THROUGH ALL INTERIOR CELLS

! =============================================================================

! RUN THROUGH ALL FACE NEIGHBOUR HALO CELLS
! -----------------------------------------
DO jrncel = 1, nrncel

! CELL INDEXING
  jcell = nrnloc(jrncel)
  
! CENTRAL CELL COORDINATES AND SIZE
  xcentc = xyzcen(1,jcell)
  ycentc = xyzcen(2,jcell)
  zcentc = xyzcen(3,jcell)
  jclevl = nlevel(jcell)
  ccsize = hcsize(jclevl)
  ocsize = ovsize(jclevl)

! LOCAL COPY OF SECTORAL STENCILS
  njsten = nosstn(jcell)
  jscell = nisstn(jcell)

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

! RUN THROUGH THE SECTORS
  DO jsecno = 1, nface

!   RUN THROUGH THE SECTORAL STENCIL
    DO jcsten = 1, njstec(jsecno)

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
  
    IF(njstec(jsecno) > 0)THEN
            
!     SINGULAR VALUE DECOMPOSITION
      njstcc = njstec(jsecno)
      nkpoly = npcac2
      CALL svdcmp(amatrx,njstcc,nkpoly,ncstmx,npcfmx,wvectr,vmatrx)

!     EDIT THE SINGULAR VALUES, GIVEN A TOLERANCE
      wvcmax = MAXVAL(wvectr(1:nkpoly))
      thresh = tolsvd*wvcmax
      owvect(1:nkpoly) = zero
      WHERE (wvectr(1:nkpoly) >= thresh) owvect(1:nkpoly) = one/wvectr(1:nkpoly)

    END IF
  
  END DO
! RUN THROUGH THE SECTORS
  
END DO
! RUN THROUGH ALL FACE NEIGHBOUR HALO CELLS

! =============================================================================

! PARALLEL SYNCHRONISATION POINT
CALL p_sync

RETURN
END SUBROUTINE stnsan
