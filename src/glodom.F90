SUBROUTINE glodom(xyzcin,levcin,nsphys)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! GLODOM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 05-OCT-2008:  CREATED
! 28-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 12-DEC-2024:  RSC ADD INITIAL DYNAMIC ALLOCATION OF OCTREE
! 08-OCT-2025:  RSC RECIPROCAL UPPER BOUNDS OF GLOBAL COMPUTATIONAL DOMAIN

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! INITIALISES THE DOMAIN PARAMETERS ON RESTART

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! RSC RECIPROCAL UPPER BOUNDS OF GLOBAL COMPUTATIONAL DOMAIN
DOUBLE PRECISION :: celtol,gdltol
PARAMETER(celtol = 1.0D-10, gdltol = 1.0D-10)


! ARGUMENTS
! =========
REAL(KIND=dp), DIMENSION(ncmpmx,nsphys) :: xyzcin
INTEGER, DIMENSION(nsphys)              :: levcin
INTEGER                                 :: nsphys


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun
INTEGER :: mx,my,mz,mlevel
INTEGER :: nlvloc
INTEGER :: jcell,jlevel


! BEGIN
! =====

! =============================================================================

! MAX LEVEL IN OCTREE
! -------------------
nlevl = nlevrq

! =============================================================================

! NUMBER OF DIMENSIONS
! --------------------
ndims = ndimax
IF(zgdlen < celtol)THEN
  ndims = 2
  IF(ygdlen < celtol)THEN
    ndims = 1
  END IF
END IF
nofsp1 = 2**ndims
nofset = nofsp1 - 1
drefav = one/REAL(nofsp1)

! =============================================================================

! NUMBER OF COMPONENTS AND FACES
! ------------------------------
nface = nfacmx
ncomp = ncmpmx

! =============================================================================

! NUMBER OF SUB-FACES
! -------------------
nfsub = 2**(ndims-1)

! =============================================================================

! BASE MESH
! ---------

! COMPUTE THE CELL SIZE AT EACH LEVEL
ovsize(0) = one/hcsize(0)
DO jlevel = 1,nlevl
  hcsize(jlevel) = half*hcsize(jlevel-1)
  ovsize(jlevel) = one/hcsize(jlevel)
END DO

! PHYSICAL LOWER BOUNDS OF GLOBAL COMPUTATIONAL DOMAIN
xgphyl = zero
ygphyl = zero
zgphyl = zero

! RECIPROCAL UPPER BOUNDS OF GLOBAL COMPUTATIONAL DOMAIN
ovxphr = one/xgphyr
ovyphr = one/(ygphyr + gdltol)
ovzphr = one/(zgphyr + gdltol)

! MIN AND MAX CELL NUMBERS IN EACH DIRECTION
DO jlevel = 1,nlevl
  mpmin(1,jlevel) = 0
  mpmax(1,jlevel) = nint(xgphyr*ovsize(jlevel)) - 1
  mpmax(1,jlevel) = MAX(mpmax(1,jlevel),0)
  mpmin(2,jlevel) = 0
  mpmax(2,jlevel) = nint(ygphyr*ovsize(jlevel)) - 1
  mpmax(2,jlevel) = MAX(mpmax(2,jlevel),0)
  mpmin(3,jlevel) = 0
  mpmax(3,jlevel) = nint(zgphyr*ovsize(jlevel)) - 1
  mpmax(3,jlevel) = MAX(mpmax(3,jlevel),0)
END DO

! =============================================================================

! INITIAL DYNAMIC ALLOCATION OF OCTREE
! ------------------------------------
! RSC 12-DEC-2024
noctmx = 1 + INT(nsizmx/nofset)
CALL dmnoct

! =============================================================================

! INITIALISE M-CODE MANIPULATION
! ------------------------------
CALL mcinit

! =============================================================================

! COMPUTE M-CODES FROM CELL-CENTRE COORDINATES
! --------------------------------------------
! AND GET THE LOCAL MAX LEVEL
nlvloc = 0
IF(ndims == 3)THEN
  DO jcell = 1,ncell
    mlevel = levcin(jcell)
!    mlevel = nlevel(jcell)
    nlvloc = MAX(nlvloc,mlevel)
    mx = nint(xyzcin(1,jcell)/hcsize(mlevel) - half)
    my = nint(xyzcin(2,jcell)/hcsize(mlevel) - half)
    mz = nint(xyzcin(3,jcell)/hcsize(mlevel) - half)
!    mx = nint(xyzcen(1,jcell)/hcsize(mlevel) - half)
!    my = nint(xyzcen(2,jcell)/hcsize(mlevel) - half)
!    mz = nint(xyzcen(3,jcell)/hcsize(mlevel) - half)
    CALL mcxyzc(mcrun,mlevel,mx,my,mz)
    CALL mcstor(mcrun,nmcode,nsizmx,jcell)
  END DO
END IF
IF(ndims == 2)THEN
  DO jcell = 1,ncell
    mlevel = levcin(jcell)
!    mlevel = nlevel(jcell)
    nlvloc = MAX(nlvloc,mlevel)
    mx = nint(xyzcin(1,jcell)/hcsize(mlevel) - half)
    my = nint(xyzcin(2,jcell)/hcsize(mlevel) - half)
!    mx = nint(xyzcen(1,jcell)/hcsize(mlevel) - half)
!    my = nint(xyzcen(2,jcell)/hcsize(mlevel) - half)
    mz = 0
    CALL mcxyzc(mcrun,mlevel,mx,my,mz)
    CALL mcstor(mcrun,nmcode,nsizmx,jcell)
  END DO
END IF
IF(ndims == 1)THEN
  DO jcell = 1,ncell
    mlevel = levcin(jcell)
!    mlevel = nlevel(jcell)
    nlvloc = MAX(nlvloc,mlevel)
    mx = nint(xyzcin(1,jcell)/hcsize(mlevel) - half)
!    mx = nint(xyzcen(1,jcell)/hcsize(mlevel) - half)
    my = 0
    mz = 0
    CALL mcxyzc(mcrun,mlevel,mx,my,mz)
    CALL mcstor(mcrun,nmcode,nsizmx,jcell)
  END DO
END IF
nncode = ncell

! GET THE GLOBAL MAX LEVEL
CALL p_gmxi(nlvloc,nlvhwm)

! =============================================================================

! BUILD THE PARTITION INTERVAL TABLE
CALL mcrtrv(mcrun,nmcode,nsizmx,nncode)
CALL ptable(mcrun)

! =============================================================================


RETURN
END SUBROUTINE glodom
