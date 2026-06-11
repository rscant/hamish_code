SUBROUTINE contab

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CONTAB
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 19-MAY-2008:  CREATED
! 28-FEB-2025:  RSC RENO+ IMPLEMENTATION
! DESCRIPTION
! -----------
! DNS CODE HAMISH
! INITIALISES THE CELL CONNECTIVITY TABLES

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: ovtr3
INTEGER :: jface,jcomp,jocqt


! BEGIN
! =====

! =============================================================================

! INITIALISE THE CELL CONNECTIVITY TABLES
! ---------------------------------------

! SET UP MATRIX OF INCREMENTS
DO jface = 1,nface
  DO jcomp = 1,ncomp
    matinc(jcomp,jface) = 0
  END DO
END DO
matinc(1,nfwest) = -1
matinc(1,nfeast) = 1
matinc(2,nfsuth) = -1
matinc(2,nfnrth) = 1
matinc(3,nflowr) = -1
matinc(3,nfuppr) = 1

! SET UP MAP OF OPPOSITE FACES
mapopp(nfwest) = nfeast
mapopp(nfeast) = nfwest
mapopp(nfsuth) = nfnrth
mapopp(nfnrth) = nfsuth
mapopp(nflowr) = nfuppr
mapopp(nfuppr) = nflowr

! SET UP CELL FACE DIRECTION TABLE
mdirn(nfwest) = 1
mdirn(nfeast) = 1
mdirn(nfsuth) = 2
mdirn(nfnrth) = 2
mdirn(nflowr) = 3
mdirn(nfuppr) = 3

! SET UP DIRECTION FACE TABLE
mface(1,1) = nfeast
mface(1,2) = nfwest
mface(2,1) = nfnrth
mface(2,2) = nfsuth
mface(3,1) = nfuppr
mface(3,2) = nflowr

! SET UP CELL FACE HANDEDNESS TABLE
flhand(nfwest) = .true.
flhand(nfeast) = .false.
flhand(nfsuth) = .true.
flhand(nfnrth) = .false.
flhand(nflowr) = .true.
flhand(nfuppr) = .false.

! SET UP CELL FACE VISCOUS STRESS TENSOR INDEXING
mnvist(1,1) = 2
mnvist(2,1) = 3
mnvist(1,2) = 1
mnvist(2,2) = 3
mnvist(1,3) = 1
mnvist(2,3) = 2

! SET UP QUARTET INTERNAL FACE TABLE
mcface(1,1,nfwest) = nfnrth
mcface(2,1,nfwest) = nfuppr
mcface(1,2,nfwest) = nfsuth
mcface(2,2,nfwest) = nfuppr
mcface(1,3,nfwest) = nfnrth
mcface(2,3,nfwest) = nflowr
mcface(1,4,nfwest) = nfsuth
mcface(2,4,nfwest) = nflowr

mcface(1,1,nfeast) = nfnrth
mcface(2,1,nfeast) = nfuppr
mcface(1,2,nfeast) = nfsuth
mcface(2,2,nfeast) = nfuppr
mcface(1,3,nfeast) = nfnrth
mcface(2,3,nfeast) = nflowr
mcface(1,4,nfeast) = nfsuth
mcface(2,4,nfeast) = nflowr

mcface(1,1,nfsuth) = nfeast
mcface(2,1,nfsuth) = nfuppr
mcface(1,2,nfsuth) = nfwest
mcface(2,2,nfsuth) = nfuppr
mcface(1,3,nfsuth) = nfeast
mcface(2,3,nfsuth) = nflowr
mcface(1,4,nfsuth) = nfwest
mcface(2,4,nfsuth) = nflowr

mcface(1,1,nfnrth) = nfeast
mcface(2,1,nfnrth) = nfuppr
mcface(1,2,nfnrth) = nfwest
mcface(2,2,nfnrth) = nfuppr
mcface(1,3,nfnrth) = nfeast
mcface(2,3,nfnrth) = nflowr
mcface(1,4,nfnrth) = nfwest
mcface(2,4,nfnrth) = nflowr

mcface(1,1,nflowr) = nfeast
mcface(2,1,nflowr) = nfnrth
mcface(1,2,nflowr) = nfwest
mcface(2,2,nflowr) = nfnrth
mcface(1,3,nflowr) = nfeast
mcface(2,3,nflowr) = nfsuth
mcface(1,4,nflowr) = nfwest
mcface(2,4,nflowr) = nfsuth

mcface(1,1,nfuppr) = nfeast
mcface(2,1,nfuppr) = nfnrth
mcface(1,2,nfuppr) = nfwest
mcface(2,2,nfuppr) = nfnrth
mcface(1,3,nfuppr) = nfeast
mcface(2,3,nfuppr) = nfsuth
mcface(1,4,nfuppr) = nfwest
mcface(2,4,nfuppr) = nfsuth

! SET UP QUARTET INTERNAL NEIGHBOUR TABLE
mcfcon(1,1) = 2
mcfcon(2,1) = 3
mcfcon(1,2) = 1
mcfcon(2,2) = 4
mcfcon(1,3) = 4
mcfcon(2,3) = 1
mcfcon(1,4) = 3
mcfcon(2,4) = 2

! SET UP FACE NEIGHBOUR QUARTET TABLE
DO jocqt = 0,7
  DO jface = 1,nface
    mcqtbl(jocqt,jface) = -1
  END DO
END DO
mcqtbl(0,nfwest) = 0
mcqtbl(2,nfwest) = 1
mcqtbl(4,nfwest) = 2
mcqtbl(6,nfwest) = 3

mcqtbl(1,nfeast) = 0
mcqtbl(3,nfeast) = 1
mcqtbl(5,nfeast) = 2
mcqtbl(7,nfeast) = 3

mcqtbl(0,nfsuth) = 0
mcqtbl(1,nfsuth) = 1
mcqtbl(4,nfsuth) = 2
mcqtbl(5,nfsuth) = 3

mcqtbl(2,nfnrth) = 0
mcqtbl(3,nfnrth) = 1
mcqtbl(6,nfnrth) = 2
mcqtbl(7,nfnrth) = 3

mcqtbl(0,nflowr) = 0
mcqtbl(1,nflowr) = 1
mcqtbl(2,nflowr) = 2
mcqtbl(3,nflowr) = 3

mcqtbl(4,nfuppr) = 0
mcqtbl(5,nfuppr) = 1
mcqtbl(6,nfuppr) = 2
mcqtbl(7,nfuppr) = 3

! SET UP FACE NEIGHBOUR OCTANT TABLE
mcftbl(1,nfwest) = 1
mcftbl(2,nfwest) = 3
mcftbl(3,nfwest) = 5
mcftbl(4,nfwest) = 7

mcftbl(1,nfeast) = 0
mcftbl(2,nfeast) = 2
mcftbl(3,nfeast) = 4
mcftbl(4,nfeast) = 6

mcftbl(1,nfsuth) = 2
mcftbl(2,nfsuth) = 3
mcftbl(3,nfsuth) = 6
mcftbl(4,nfsuth) = 7

mcftbl(1,nfnrth) = 0
mcftbl(2,nfnrth) = 1
mcftbl(3,nfnrth) = 4
mcftbl(4,nfnrth) = 5

mcftbl(1,nflowr) = 4
mcftbl(2,nflowr) = 5
mcftbl(3,nflowr) = 6
mcftbl(4,nflowr) = 7

mcftbl(1,nfuppr) = 0
mcftbl(2,nfuppr) = 1
mcftbl(3,nfuppr) = 2
mcftbl(4,nfuppr) = 3

! =============================================================================

! FACE FLUX SIGN TABLE
rsign(nfwest) = one
rsign(nfeast) = -one
rsign(nfsuth) = one
rsign(nfnrth) = -one
rsign(nflowr) = one
rsign(nfuppr) = -one

! FACE FLUX INTEGER SIGN TABLE
msign(nfwest) = 1
msign(nfeast) = -1
msign(nfsuth) = 1
msign(nfnrth) = -1
msign(nflowr) = 1
msign(nfuppr) = -1

! =============================================================================

! KRONECKER DELTA
DO jface = 1,3
  DO jcomp = 1,3
    rdelta(jcomp,jface) = zero
  END DO
END DO
DO jcomp = 1,3
  rdelta(jcomp,jcomp) = one
END DO

! =============================================================================

! CHILD CELL OFFSET SIGN TABLE
offsgn(1,0) = -one
offsgn(1,1) =  one
offsgn(1,2) = -one
offsgn(1,3) =  one
offsgn(1,4) = -one
offsgn(1,5) =  one
offsgn(1,6) = -one
offsgn(1,7) =  one

offsgn(2,0) = -one
offsgn(2,1) = -one
offsgn(2,2) =  one
offsgn(2,3) =  one
offsgn(2,4) = -one
offsgn(2,5) = -one
offsgn(2,6) =  one
offsgn(2,7) =  one

offsgn(3,0) = -one
offsgn(3,1) = -one
offsgn(3,2) = -one
offsgn(3,3) = -one
offsgn(3,4) =  one
offsgn(3,5) =  one
offsgn(3,6) =  one
offsgn(3,7) =  one

! =============================================================================

! NUMBERS AND SPATIAL LOCATIONS OF GAUSS POINTS
ovtr3 = half/SQRT(three)

ngpvol = 8
ngpfac = 4

gausvx(1) = -ovtr3
gausvx(2) = ovtr3
gausvx(3) = -ovtr3
gausvx(4) = ovtr3
gausvx(5) = -ovtr3
gausvx(6) = ovtr3
gausvx(7) = -ovtr3
gausvx(8) = ovtr3
gausvy(1) = -ovtr3
gausvy(2) = -ovtr3
gausvy(3) = ovtr3
gausvy(4) = ovtr3
gausvy(5) = -ovtr3
gausvy(6) = -ovtr3
gausvy(7) = ovtr3
gausvy(8) = ovtr3
gausvz(1) = -ovtr3
gausvz(2) = -ovtr3
gausvz(3) = -ovtr3
gausvz(4) = -ovtr3
gausvz(5) = ovtr3
gausvz(6) = ovtr3
gausvz(7) = ovtr3
gausvz(8) = ovtr3

gausfx(1,nfwest) = -half
gausfx(2,nfwest) = -half
gausfx(3,nfwest) = -half
gausfx(4,nfwest) = -half
gausfy(1,nfwest) = -ovtr3
gausfy(2,nfwest) = ovtr3
gausfy(3,nfwest) = -ovtr3
gausfy(4,nfwest) = ovtr3
gausfz(1,nfwest) = -ovtr3
gausfz(2,nfwest) = -ovtr3
gausfz(3,nfwest) = ovtr3
gausfz(4,nfwest) = ovtr3

gausfx(1,nfeast) = half
gausfx(2,nfeast) = half
gausfx(3,nfeast) = half
gausfx(4,nfeast) = half
gausfy(1,nfeast) = -ovtr3
gausfy(2,nfeast) = ovtr3
gausfy(3,nfeast) = -ovtr3
gausfy(4,nfeast) = ovtr3
gausfz(1,nfeast) = -ovtr3
gausfz(2,nfeast) = -ovtr3
gausfz(3,nfeast) = ovtr3
gausfz(4,nfeast) = ovtr3

gausfx(1,nfsuth) = -ovtr3
gausfx(2,nfsuth) = ovtr3
gausfx(3,nfsuth) = -ovtr3
gausfx(4,nfsuth) = ovtr3
gausfy(1,nfsuth) = -half
gausfy(2,nfsuth) = -half
gausfy(3,nfsuth) = -half
gausfy(4,nfsuth) = -half
gausfz(1,nfsuth) = -ovtr3
gausfz(2,nfsuth) = -ovtr3
gausfz(3,nfsuth) = ovtr3
gausfz(4,nfsuth) = ovtr3

gausfx(1,nfnrth) = -ovtr3
gausfx(2,nfnrth) = ovtr3
gausfx(3,nfnrth) = -ovtr3
gausfx(4,nfnrth) = ovtr3
gausfy(1,nfnrth) = half
gausfy(2,nfnrth) = half
gausfy(3,nfnrth) = half
gausfy(4,nfnrth) = half
gausfz(1,nfnrth) = -ovtr3
gausfz(2,nfnrth) = -ovtr3
gausfz(3,nfnrth) = ovtr3
gausfz(4,nfnrth) = ovtr3

gausfx(1,nflowr) = -ovtr3
gausfx(2,nflowr) = ovtr3
gausfx(3,nflowr) = -ovtr3
gausfx(4,nflowr) = ovtr3
gausfy(1,nflowr) = -ovtr3
gausfy(2,nflowr) = -ovtr3
gausfy(3,nflowr) = ovtr3
gausfy(4,nflowr) = ovtr3
gausfz(1,nflowr) = -half
gausfz(2,nflowr) = -half
gausfz(3,nflowr) = -half
gausfz(4,nflowr) = -half

gausfx(1,nfuppr) = -ovtr3
gausfx(2,nfuppr) = ovtr3
gausfx(3,nfuppr) = -ovtr3
gausfx(4,nfuppr) = ovtr3
gausfy(1,nfuppr) = -ovtr3
gausfy(2,nfuppr) = -ovtr3
gausfy(3,nfuppr) = ovtr3
gausfy(4,nfuppr) = ovtr3
gausfz(1,nfuppr) = half
gausfz(2,nfuppr) = half
gausfz(3,nfuppr) = half
gausfz(4,nfuppr) = half

! CONTRIBUTIONS TO VOLUME AND FLUX INTEGRALS
gpfvol = eighth
gpflux = qrtr

! TWO-DIMENSIONAL DOMAIN
IF(ndims == 2)THEN

  ngpvol = 4
  ngpfac = 2

  gausvx(1) = -ovtr3
  gausvx(2) = ovtr3
  gausvx(3) = -ovtr3
  gausvx(4) = ovtr3
  gausvy(1) = -ovtr3
  gausvy(2) = -ovtr3
  gausvy(3) = ovtr3
  gausvy(4) = ovtr3
  gausvz(1) = zero
  gausvz(2) = zero
  gausvz(3) = zero
  gausvz(4) = zero

  gausfx(1,nfwest) = -half
  gausfx(2,nfwest) = -half
  gausfy(1,nfwest) = -ovtr3
  gausfy(2,nfwest) = ovtr3
  gausfz(1,nfwest) = zero
  gausfz(2,nfwest) = zero

  gausfx(1,nfeast) = half
  gausfx(2,nfeast) = half
  gausfy(1,nfeast) = -ovtr3
  gausfy(2,nfeast) = ovtr3
  gausfz(1,nfeast) = zero
  gausfz(2,nfeast) = zero

  gausfx(1,nfsuth) = -ovtr3
  gausfx(2,nfsuth) = ovtr3
  gausfy(1,nfsuth) = -half
  gausfy(2,nfsuth) = -half
  gausfz(1,nfsuth) = zero
  gausfz(2,nfsuth) = zero

  gausfx(1,nfnrth) = -ovtr3
  gausfx(2,nfnrth) = ovtr3
  gausfy(1,nfnrth) = half
  gausfy(2,nfnrth) = half
  gausfz(1,nfnrth) = zero
  gausfz(2,nfnrth) = zero

  gausfx(1,nflowr) = zero
  gausfx(2,nflowr) = zero
  gausfy(1,nflowr) = zero
  gausfy(2,nflowr) = zero
  gausfz(1,nflowr) = zero
  gausfz(2,nflowr) = zero

  gausfx(1,nfuppr) = zero
  gausfx(2,nfuppr) = zero
  gausfy(1,nfuppr) = zero
  gausfy(2,nfuppr) = zero
  gausfz(1,nfuppr) = zero
  gausfz(2,nfuppr) = zero

! CONTRIBUTIONS TO VOLUME AND FLUX INTEGRALS
  gpfvol = qrtr
  gpflux = half

END IF

! ONE-DIMENSIONAL DOMAIN
IF(ndims == 1)THEN

  ngpvol = 2
  ngpfac = 1

  gausvx(1) = -ovtr3
  gausvx(2) = ovtr3
  gausvy(1) = zero
  gausvy(2) = zero
  gausvz(1) = zero
  gausvz(2) = zero

  gausfx(1,nfwest) = -half
  gausfy(1,nfwest) = zero
  gausfz(1,nfwest) = zero

  gausfx(1,nfeast) = half
  gausfy(1,nfeast) = zero
  gausfz(1,nfeast) = zero

  gausfx(1,nfsuth) = zero
  gausfy(1,nfsuth) = zero
  gausfz(1,nfsuth) = zero

  gausfx(1,nfnrth) = zero
  gausfy(1,nfnrth) = zero
  gausfz(1,nfnrth) = zero

  gausfx(1,nflowr) = zero
  gausfy(1,nflowr) = zero
  gausfz(1,nflowr) = zero

  gausfx(1,nfuppr) = zero
  gausfy(1,nfuppr) = zero
  gausfz(1,nfuppr) = zero

! CONTRIBUTIONS TO VOLUME AND FLUX INTEGRALS
  gpfvol = half
  gpflux = one

END IF

! =============================================================================

! SPATIAL LOCATIONS OF SUBFACE CENTRES
subfax(1,nfwest) = -qrtr
subfax(2,nfwest) = -qrtr
subfax(3,nfwest) = -qrtr
subfax(4,nfwest) = -qrtr
subfay(1,nfwest) = -qrtr
subfay(2,nfwest) = qrtr
subfay(3,nfwest) = -qrtr
subfay(4,nfwest) = qrtr
subfaz(1,nfwest) = -qrtr
subfaz(2,nfwest) = -qrtr
subfaz(3,nfwest) = qrtr
subfaz(4,nfwest) = qrtr

subfax(1,nfeast) = qrtr
subfax(2,nfeast) = qrtr
subfax(3,nfeast) = qrtr
subfax(4,nfeast) = qrtr
subfay(1,nfeast) = -qrtr
subfay(2,nfeast) = qrtr
subfay(3,nfeast) = -qrtr
subfay(4,nfeast) = qrtr
subfaz(1,nfeast) = -qrtr
subfaz(2,nfeast) = -qrtr
subfaz(3,nfeast) = qrtr
subfaz(4,nfeast) = qrtr

subfax(1,nfsuth) = -qrtr
subfax(2,nfsuth) = qrtr
subfax(3,nfsuth) = -qrtr
subfax(4,nfsuth) = qrtr
subfay(1,nfsuth) = -qrtr
subfay(2,nfsuth) = -qrtr
subfay(3,nfsuth) = -qrtr
subfay(4,nfsuth) = -qrtr
subfaz(1,nfsuth) = -qrtr
subfaz(2,nfsuth) = -qrtr
subfaz(3,nfsuth) = qrtr
subfaz(4,nfsuth) = qrtr

subfax(1,nfnrth) = -qrtr
subfax(2,nfnrth) = qrtr
subfax(3,nfnrth) = -qrtr
subfax(4,nfnrth) = qrtr
subfay(1,nfnrth) = qrtr
subfay(2,nfnrth) = qrtr
subfay(3,nfnrth) = qrtr
subfay(4,nfnrth) = qrtr
subfaz(1,nfnrth) = -qrtr
subfaz(2,nfnrth) = -qrtr
subfaz(3,nfnrth) = qrtr
subfaz(4,nfnrth) = qrtr

subfax(1,nflowr) = -qrtr
subfax(2,nflowr) = qrtr
subfax(3,nflowr) = -qrtr
subfax(4,nflowr) = qrtr
subfay(1,nflowr) = -qrtr
subfay(2,nflowr) = -qrtr
subfay(3,nflowr) = qrtr
subfay(4,nflowr) = qrtr
subfaz(1,nflowr) = -qrtr
subfaz(2,nflowr) = -qrtr
subfaz(3,nflowr) = -qrtr
subfaz(4,nflowr) = -qrtr

subfax(1,nfuppr) = -qrtr
subfax(2,nfuppr) = qrtr
subfax(3,nfuppr) = -qrtr
subfax(4,nfuppr) = qrtr
subfay(1,nfuppr) = -qrtr
subfay(2,nfuppr) = -qrtr
subfay(3,nfuppr) = qrtr
subfay(4,nfuppr) = qrtr
subfaz(1,nfuppr) = qrtr
subfaz(2,nfuppr) = qrtr
subfaz(3,nfuppr) = qrtr
subfaz(4,nfuppr) = qrtr

! TWO-DIMENSIONAL DOMAIN
IF(ndims == 2)THEN

  subfax(1,nfwest) = -qrtr
  subfax(2,nfwest) = -qrtr
  subfay(1,nfwest) = -qrtr
  subfay(2,nfwest) = qrtr
  subfaz(1,nfwest) = zero
  subfaz(2,nfwest) = zero

  subfax(1,nfeast) = qrtr
  subfax(2,nfeast) = qrtr
  subfay(1,nfeast) = -qrtr
  subfay(2,nfeast) = qrtr
  subfaz(1,nfeast) = zero
  subfaz(2,nfeast) = zero

  subfax(1,nfsuth) = -qrtr
  subfax(2,nfsuth) = qrtr
  subfay(1,nfsuth) = -qrtr
  subfay(2,nfsuth) = -qrtr
  subfaz(1,nfsuth) = zero
  subfaz(2,nfsuth) = zero

  subfax(1,nfnrth) = -qrtr
  subfax(2,nfnrth) = qrtr
  subfay(1,nfnrth) = qrtr
  subfay(2,nfnrth) = qrtr
  subfaz(1,nfnrth) = zero
  subfaz(2,nfnrth) = zero

  subfax(1,nflowr) = zero
  subfax(2,nflowr) = zero
  subfay(1,nflowr) = zero
  subfay(2,nflowr) = zero
  subfaz(1,nflowr) = zero
  subfaz(2,nflowr) = zero

  subfax(1,nfuppr) = zero
  subfax(2,nfuppr) = zero
  subfay(1,nfuppr) = zero
  subfay(2,nfuppr) = zero
  subfaz(1,nfuppr) = zero
  subfaz(2,nfuppr) = zero

END IF

! ONE-DIMENSIONAL DOMAIN
IF(ndims == 1)THEN

  subfax(1,nfwest) = -qrtr
  subfay(1,nfwest) = zero
  subfaz(1,nfwest) = zero

  subfax(1,nfeast) = qrtr
  subfay(1,nfeast) = zero
  subfaz(1,nfeast) = zero

  subfax(1,nfsuth) = zero
  subfay(1,nfsuth) = zero
  subfaz(1,nfsuth) = zero

  subfax(1,nfnrth) = zero
  subfay(1,nfnrth) = zero
  subfaz(1,nfnrth) = zero

  subfax(1,nflowr) = zero
  subfay(1,nflowr) = zero
  subfaz(1,nflowr) = zero

  subfax(1,nfuppr) = zero
  subfay(1,nfuppr) = zero
  subfaz(1,nfuppr) = zero

END IF

! =============================================================================

! SUB-STENCIL CONSTRUCTION TABLES
! RSC 28-FEB-2025
nsctnv = 0
! 1,0,0
nsctbl(1) = 1
nsctnv(1) = 1
! 2,0,0
nsctbl(2) = 2
nsctnv(2) = 2
! 3,0,0
nsctbl(3) = 3
nsctnv(3) = 3
! 4,0,0
nsctbl(4) = 4
nsctnv(4) = 4
! 5,0,0
nsctbl(5) = 5
nsctnv(5) = 5
! 6,0,0
nsctbl(6) = 6
nsctnv(6) = 6
! 1,3,0
nsctbl(7) = 22
nsctnv(22) = 7
! 1,4,0
nsctbl(8) = 29
nsctnv(29) = 8
! 1,5,0
nsctbl(9) = 36
nsctnv(36) = 9
! 1,6,0
nsctbl(10) = 43
nsctnv(43) = 10
! 2,3,0
nsctbl(11) = 23
nsctnv(23) = 11
! 2,4,0
nsctbl(12) = 30
nsctnv(30) = 12
! 2,5,0
nsctbl(13) = 37
nsctnv(37) = 13
! 2,6,0
nsctbl(14) = 44
nsctnv(44) = 14
! 3,5,0
nsctbl(15) = 38
nsctnv(38) = 15
! 3,6,0
nsctbl(16) = 45
nsctnv(45) = 16
! 4,5,0
nsctbl(17) = 39
nsctnv(39) = 17
! 4,6,0
nsctbl(18) = 46
nsctnv(46) = 18
! 1,3,5
nsctbl(19) = 267
nsctnv(267) = 19
! 1,3,6
nsctbl(20) = 316
nsctnv(316) = 20
! 1,4,5
nsctbl(21) = 274
nsctnv(274) = 21
! 1,4,6
nsctbl(22) = 323
nsctnv(323) = 22
! 2,3,5
nsctbl(23) = 268
nsctnv(268) = 23
! 2,3,6
nsctbl(24) = 317
nsctnv(317) = 24
! 2,4,5
nsctbl(25) = 275
nsctnv(275) = 25
! 2,4,6
nsctbl(26) = 324
nsctnv(324) = 26

! =============================================================================


RETURN
END SUBROUTINE contab
