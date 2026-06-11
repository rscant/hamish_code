SUBROUTINE stnsar(xyzcel,levcel,flrloc,mpnxt,mlevel,flstad)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNSAR
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-NOV-2022:  CREATED
! 12-JUL-2024:  RSC UPDATED MEMORY MANAGEMENT
! 02-DEC-2024:  RSC BUG FIX GLOBAL DOMAIN LENGTH
! 04-AUG-2025:  RSC BUG FIX STENCIL DIRECTIONALITY

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! STENCIL CONNECTIVITY FOR POLYNOMIAL RECONSTRUCTION
! CHECKS THE STENCIL AUGMENTATION RULES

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
! ncmpmx : max number of components (physical dimensions)
! nlrmax : max number of stencil augmentation rules

! =============================================================================

! GLOBAL DATA
! -----------
! hcsize(0:nlevmx) : cell size at every level 
! xgphyr,ygphyr,zgphyr : global domain sizes in x,y,z

! =============================================================================

! ARGUMENTS
! ---------
! xyzcel(ncmpmx) : cell-centre coordinates of the central cell
! levcel : level of the central cell
! flrloc(0:nlrmax) : local copy of the stencil augmentation flags
! mpnxt(ncmpmx) : integer coordinates of the candidate cell
! mlevel : level of the candidate cell
! flstad : stencil addition flag ("true" if the candidate cell is accepted)

! =============================================================================


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: sartol = 1.0D-8
DOUBLE PRECISION, PARAMETER :: gdltol = 1.0D-10


! ARGUMENTS
! =========
REAL(KIND=dp), INTENT(IN) :: xyzcel(ncmpmx)
INTEGER, INTENT(IN)       :: levcel
LOGICAL, INTENT(IN)       :: flrloc(0:nlrmax)
INTEGER, INTENT(IN)       :: mpnxt(ncmpmx)
INTEGER, INTENT(IN)       :: mlevel
LOGICAL, INTENT(OUT)      :: flstad


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xstenc,ystenc,zstenc
DOUBLE PRECISION :: sarlim
INTEGER :: jclevl
LOGICAL :: flsloc,flsexc


! BEGIN
! =====

! =============================================================================

flstad = .false.

! =============================================================================

! CANDIDATE CELL CENTRE COORDINATES
xstenc = (REAL(mpnxt(1))+half)*hcsize(mlevel)
ystenc = (REAL(mpnxt(2))+half)*hcsize(mlevel)
zstenc = (REAL(mpnxt(3))+half)*hcsize(mlevel)
IF(ndims <= 2)zstenc = half*hcsize(nblevl)
IF(ndims == 1)ystenc = half*hcsize(nblevl)

! CANDIDATE CELL RELATIVE COORDINATES
! RSC BUG FIX GLOBAL DOMAIN LENGTH
jclevl = levcel
xstenc = xstenc - xyzcel(1)
!xstenc = xstenc - xgdlen*nint(xstenc/xgdlen)
xstenc = xstenc - xgphyr*nint(xstenc/xgphyr)
xstenc = xstenc*ovsize(jclevl)
xstenc = ABS(xstenc)
ystenc = ystenc - xyzcel(2)
!ystenc = ystenc - ygdlen*nint(ystenc/(ygdlen + gdltol))
ystenc = ystenc - ygphyr*nint(ystenc/(ygphyr + gdltol))
ystenc = ystenc*ovsize(jclevl)
ystenc = ABS(ystenc)
zstenc = zstenc - xyzcel(3)
!zstenc = zstenc - zgdlen*nint(zstenc/(zgdlen + gdltol))
zstenc = zstenc - zgphyr*nint(zstenc/(zgphyr + gdltol))
zstenc = zstenc*ovsize(jclevl)
zstenc = ABS(zstenc)

! =============================================================================

! APPLY THE RULES
IF(flrloc(1))THEN

! INCLUDE X-AXIS
  sarlim = thrd*xstenc + sartol
  flsloc = (ystenc < sarlim).AND.(zstenc < sarlim)
  flstad = flstad.OR.flsloc

END IF
IF(flrloc(2))THEN

! INCLUDE Y-AXIS
  sarlim = thrd*ystenc + sartol
  flsloc = (xstenc < sarlim).AND.(zstenc < sarlim)
  flstad = flstad.OR.flsloc

END IF
IF(flrloc(3))THEN

! INCLUDE Z-AXIS
  sarlim = thrd*zstenc + sartol
  flsloc = (xstenc < sarlim).AND.(ystenc < sarlim)
  flstad = flstad.OR.flsloc

END IF
IF(flrloc(4))THEN

! INCLUDE XY-PLANE
  sarlim = thrd*xstenc + sartol
  flsloc = (zstenc < sarlim)
  sarlim = thrd*ystenc + sartol
  flsloc = flsloc.AND.(zstenc < sarlim)

! RSC 04-AUG-2025 BUG FIX STENCIL DIRECTIONALITY
!  sarlim = thrd*xstenc + sartol
!  flsloc = flsloc.AND.(ystenc > sarlim)
!  sarlim = three*xstenc - sartol
!  flsloc = flsloc.AND.(ystenc < sarlim)

! EXCLUDE X-AXIS
  sarlim = thrd*xstenc + sartol
  flsexc = .NOT.(ystenc < sarlim)
  flsloc = flsloc.AND.flsexc

! EXCLUDE Y-AXIS
  sarlim = thrd*ystenc + sartol
  flsexc = .NOT.(xstenc < sarlim)
  flsloc = flsloc.AND.flsexc

  flstad = flstad.OR.flsloc

END IF
IF(flrloc(5))THEN

! INCLUDE XZ-PLANE
  sarlim = thrd*xstenc + sartol
  flsloc = (ystenc < sarlim)
  sarlim = thrd*zstenc + sartol
  flsloc = flsloc.AND.(ystenc < sarlim)

! RSC 04-AUG-2025 BUG FIX STENCIL DIRECTIONALITY
!  sarlim = thrd*xstenc + sartol
!  flsloc = flsloc.AND.(zstenc > sarlim)
!  sarlim = three*xstenc - sartol
!  flsloc = flsloc.AND.(zstenc < sarlim)

! EXCLUDE X-AXIS
  sarlim = thrd*xstenc + sartol
  flsexc = .NOT.(zstenc < sarlim)
  flsloc = flsloc.AND.flsexc

! EXCLUDE Z-AXIS
  sarlim = thrd*zstenc + sartol
  flsexc = .NOT.(xstenc < sarlim)
  flsloc = flsloc.AND.flsexc

  flstad = flstad.OR.flsloc

END IF
IF(flrloc(6))THEN

! INCLUDE YZ-PLANE
  sarlim = thrd*ystenc + sartol
  flsloc = (xstenc < sarlim)
  sarlim = thrd*zstenc + sartol
  flsloc = flsloc.AND.(xstenc < sarlim)

! RSC 04-AUG-2025 BUG FIX STENCIL DIRECTIONALITY
!  sarlim = thrd*ystenc + sartol
!  flsloc = flsloc.AND.(zstenc > sarlim)
!  sarlim = three*ystenc - sartol
!  flsloc = flsloc.AND.(zstenc < sarlim)

! EXCLUDE Y-AXIS
  sarlim = thrd*ystenc + sartol
  flsexc = .NOT.(zstenc < sarlim)
  flsloc = flsloc.AND.flsexc

! EXCLUDE Z-AXIS
  sarlim = thrd*zstenc + sartol
  flsexc = .NOT.(ystenc < sarlim)
  flsloc = flsloc.AND.flsexc

  flstad = flstad.OR.flsloc

END IF
IF(flrloc(7))THEN

! RSC 04-AUG-2025 BUG FIX STENCIL DIRECTIONALITY
!  sarlim = thrd*xstenc + sartol
!  flsloc = (ystenc > sarlim)
!  flsloc = flsloc.AND.(zstenc > sarlim)

!  sarlim = three*xstenc - sartol
!  flsloc = flsloc.AND.(ystenc < sarlim)
!  flsloc = flsloc.AND.(zstenc < sarlim)

! INCLUDE THE WHOLE DOMAIN
  flsloc = .true.

! EXCLUDE XY-PLANE
  sarlim = thrd*xstenc + sartol
  flsexc = (zstenc < sarlim)
  sarlim = thrd*ystenc + sartol
  flsexc = .NOT.(flsexc.AND.(zstenc < sarlim))
  flsloc = flsloc.AND.flsexc

! EXCLUDE XZ-PLANE
  sarlim = thrd*xstenc + sartol
  flsexc = (ystenc < sarlim)
  sarlim = thrd*zstenc + sartol
  flsexc = .NOT.(flsexc.AND.(ystenc < sarlim))
  flsloc = flsloc.AND.flsexc

! EXCLUDE YZ-PLANE
  sarlim = thrd*ystenc + sartol
  flsexc = (xstenc < sarlim)
  sarlim = thrd*zstenc + sartol
  flsexc = .NOT.(flsexc.AND.(xstenc < sarlim))
  flsloc = flsloc.AND.flsexc

  flstad = flstad.OR.flsloc

END IF

! =============================================================================


RETURN
END SUBROUTINE stnsar
