SUBROUTINE stnsec

! *****************************************************************************

! STNSEC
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
! CONSTRUCTS THE SECTORAL STENCILS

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
DOUBLE PRECISION, PARAMETER :: divtol = 1.0D-30


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcentc,ycentc,zcentc
DOUBLE PRECISION :: xstenc,ystenc,zstenc
DOUBLE PRECISION :: ccsize,cssize,ocsize
DOUBLE PRECISION :: onetol
INTEGER :: nslocl(ntstmx)
INTEGER(KIND=int8) :: nlsect(ntstmx)
INTEGER :: jcell,jrncel,jscell,jcsten,njsten
INTEGER :: jclevl,jslevl
INTEGER :: jcount,jndstn
LOGICAL :: flsten(nfacmx)


! BEGIN
! =====

! =============================================================================

! PRELIMINARIES
onetol = one + stntol

! =============================================================================

! RUN THROUGH ALL INTERIOR CELLS
! ------------------------------
DO jcell = 1, ncell

! CENTRAL CELL COORDINATES AND SIZE
  xcentc = xyzcen(1,jcell)
  ycentc = xyzcen(2,jcell)
  zcentc = xyzcen(3,jcell)
  jclevl = nlevel(jcell)
  ccsize = hcsize(jclevl)
  ocsize = ovsize(jclevl)

! LOCAL COPY OF STENCIL
  njsten = nosstn(jcell)
  jscell = nisstn(jcell)
  DO jcsten = 1, njsten
    nslocl(jcsten) = nssten(jscell)
    jscell = jscell + 1
  END DO

! RUN THROUGH THE STENCIL
  DO jcsten = 1, njsten

    jscell = nslocl(jcsten)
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

    flsten(nfwest) = (xstenc < stntol)  &
                    .AND.(ABS(ystenc/(xstenc + divtol)) < onetol)  &
                    .AND.(ABS(zstenc/(xstenc + divtol)) < onetol)
    flsten(nfeast) = (xstenc > stntol)  &
                    .AND.(ABS(ystenc/(xstenc + divtol)) < onetol)  &
                    .AND.(ABS(zstenc/(xstenc + divtol)) < onetol)
    flsten(nfsuth) = (ystenc < stntol)  &
                    .AND.(ABS(xstenc/(ystenc + divtol)) < onetol)  &
                    .AND.(ABS(zstenc/(ystenc + divtol)) < onetol)
    flsten(nfnrth) = (ystenc > stntol)  &
                    .AND.(ABS(xstenc/(ystenc + divtol)) < onetol)  &
                    .AND.(ABS(zstenc/(ystenc + divtol)) < onetol)
    flsten(nflowr) = (zstenc < stntol)  &
                    .AND.(ABS(xstenc/(zstenc + divtol)) < onetol)  &
                    .AND.(ABS(ystenc/(zstenc + divtol)) < onetol)
    flsten(nfuppr) = (zstenc > stntol)  &
                    .AND.(ABS(xstenc/(zstenc + divtol)) < onetol)  &
                    .AND.(ABS(ystenc/(zstenc + divtol)) < onetol)

    jcount = 0
    jndstn = 0
    IF(flsten(nfwest))THEN
      jcount = jcount + 1
      jndstn = nfwest
    END IF
    IF(flsten(nfeast))THEN
      jcount = jcount + 1
      jndstn = nfeast
    END IF
    IF(flsten(nfsuth))THEN
      jcount = jcount + 1
      jndstn = jndstn + nfsuth*nstbas**(jcount-1)
    END IF
    IF(flsten(nfnrth))THEN
      jcount = jcount + 1
      jndstn = jndstn + nfnrth*nstbas**(jcount-1)
    END IF
    IF(flsten(nflowr))THEN
      jcount = jcount + 1
      jndstn = jndstn + nflowr*nstbas**(jcount-1)
    END IF
    IF(flsten(nfuppr))THEN
      jcount = jcount + 1
      jndstn = jndstn + nfuppr*nstbas**(jcount-1)
    END IF
    nlsect(jcsten) = nsctnv(jndstn)

  END DO
! RUN THROUGH THE STENCIL
  
! STORE THE SECTORAL STENCIL CODES
  jscell = nisstn(jcell)
  DO jcsten = 1, njsten
    nssect(jscell) = nlsect(jcsten)
    jscell = jscell + 1
  END DO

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

! LOCAL COPY OF STENCIL
  njsten = nosstn(jcell)
  jscell = nisstn(jcell)
  DO jcsten = 1, njsten
    nslocl(jcsten) = nssten(jscell)
    jscell = jscell + 1
  END DO

! RUN THROUGH THE STENCIL
  DO jcsten = 1, njsten

    jscell = nslocl(jcsten)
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

    flsten(nfwest) = (xstenc < stntol)  &
                    .AND.(ABS(ystenc/(xstenc + divtol)) < onetol)  &
                    .AND.(ABS(zstenc/(xstenc + divtol)) < onetol)
    flsten(nfeast) = (xstenc > stntol)  &
                    .AND.(ABS(ystenc/(xstenc + divtol)) < onetol)  &
                    .AND.(ABS(zstenc/(xstenc + divtol)) < onetol)
    flsten(nfsuth) = (ystenc < stntol)  &
                    .AND.(ABS(xstenc/(ystenc + divtol)) < onetol)  &
                    .AND.(ABS(zstenc/(ystenc + divtol)) < onetol)
    flsten(nfnrth) = (ystenc > stntol)  &
                    .AND.(ABS(xstenc/(ystenc + divtol)) < onetol)  &
                    .AND.(ABS(zstenc/(ystenc + divtol)) < onetol)
    flsten(nflowr) = (zstenc < stntol)  &
                    .AND.(ABS(xstenc/(zstenc + divtol)) < onetol)  &
                    .AND.(ABS(ystenc/(zstenc + divtol)) < onetol)
    flsten(nfuppr) = (zstenc > stntol)  &
                    .AND.(ABS(xstenc/(zstenc + divtol)) < onetol)  &
                    .AND.(ABS(ystenc/(zstenc + divtol)) < onetol)

    jcount = 0
    jndstn = 0
    IF(flsten(nfwest))THEN
      jcount = jcount + 1
      jndstn = nfwest
    END IF
    IF(flsten(nfeast))THEN
      jcount = jcount + 1
      jndstn = nfeast
    END IF
    IF(flsten(nfsuth))THEN
      jcount = jcount + 1
      jndstn = jndstn + nfsuth*nstbas**(jcount-1)
    END IF
    IF(flsten(nfnrth))THEN
      jcount = jcount + 1
      jndstn = jndstn + nfnrth*nstbas**(jcount-1)
    END IF
    IF(flsten(nflowr))THEN
      jcount = jcount + 1
      jndstn = jndstn + nflowr*nstbas**(jcount-1)
    END IF
    IF(flsten(nfuppr))THEN
      jcount = jcount + 1
      jndstn = jndstn + nfuppr*nstbas**(jcount-1)
    END IF
    nlsect(jcsten) = nsctnv(jndstn)

  END DO
! RUN THROUGH THE STENCIL
  
! STORE THE SECTORAL STENCIL CODES
  jscell = nisstn(jcell)
  DO jcsten = 1, njsten
    nssect(jscell) = nlsect(jcsten)
    jscell = jscell + 1
  END DO

END DO
! RUN THROUGH ALL FACE NEIGHBOUR HALO CELLS

! =============================================================================


RETURN
END SUBROUTINE stnsec
