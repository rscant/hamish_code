SUBROUTINE stinit

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STINIT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 08-JUL-2015:  CREATED
! 31-JUL-2020:  RSC INTRODUCE MINIMUM FILTERED STENCIL SIZE
! 07-JAN-2022:  RSC INTRODUCE MIN FILTERED STENCIL SIZE IN 2D
! 30-NOV-2022:  RSC UPDATED STENCIL CONSTRUCTION
! 28-FEB-2025:  RSC RENO+ IMPLEMENTATION

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! STENCIL CONNECTIVITY FOR POLYNOMIAL RECONSTRUCTION
! RENO SCHEME
! INITIALISATION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! BEGIN
! =====

! =============================================================================

! STENCIL CONSTRUCTION DATA
! -------------------------

! NUMBERS OF POLYNOMIAL COEFFICIENTS
npcac1 = 0
npcac2 = 3
npcac3 = 9
npcac4 = 19

! STANDARD STENCIL SIZES
nstnst(1) = 4
nstnst(2) = 12
nstnst(3) = 32
nstnsf = 24

! MINIMUM SECTORAL STENCIL SIZE
! RSC 28-FEB-2025
njsec2 = 5

! SECTORAL STENCIL POLYNOMIAL COEFFICIENT MAP
! RSC 28-FEB-2025
nkpmap = 0
nkpmap(1) = 1
nkpmap(2) = 4
nkpmap(3) = 10

! MINIMUM NUMBER OF LAYERS USED TO BUILD THE STENCIL
nrqmin = 2

! MAXIMUM NUMBER OF LAYERS USED TO BUILD THE STENCIL
nrqmax = 6

! STENCIL SVD LIMITS
vcolim = one/SQRT(REAL(npcac4))
wvclim = 9.2D-1

! TWO-DIMENSIONAL DOMAIN
IF(ndims == 2)THEN

! NUMBERS OF POLYNOMIAL COEFFICIENTS
  npcac1 = 0
  npcac2 = 2
  npcac3 = 5
  npcac4 = 9

! MINIMUM SECTORAL STENCIL SIZE
! RSC 28-FEB-2025
  njsec2 = 4

! MINIMUM NUMBER OF LAYERS USED TO BUILD THE STENCIL
  nrqmin = 2

! MAXIMUM NUMBER OF LAYERS USED TO BUILD THE STENCIL
!  nrqmax = 6
  nrqmax = 10

! STENCIL SVD LIMITS
!  wvclim = 4.2D-2
  wvclim = 7.4D-1
!  wvclim = 7.8D-1
!  wvclim = 9.5D-1
!  wvclim = 1.08D0
!  wvclim = 1.2D0
END IF

! ONE-DIMENSIONAL DOMAIN
IF(ndims == 1)THEN

! NUMBERS OF POLYNOMIAL COEFFICIENTS
  npcac1 = 0
  npcac2 = 1
  npcac3 = 2
  npcac4 = 3

! MINIMUM SECTORAL STENCIL SIZE
! RSC 28-FEB-2025
  njsec2 = 2

! MINIMUM NUMBER OF LAYERS USED TO BUILD THE STENCIL
  nrqmin = 2

! MAXIMUM NUMBER OF LAYERS USED TO BUILD THE STENCIL
!  nrqmax = 7
!  nrqmax = 8
!  nrqmax = 12
!  nrqmax = 14
!  nrqmax = 15
!  nrqmax = 16
  nrqmax = 20

! STENCIL SVD LIMITS
!  wvclim = 9.5D-1
!  wvclim = 1.0D0
!  wvclim = 1.001D0
  wvclim = 1.05D0

END IF

! =============================================================================

! NUMBER OF STENCIL AUGMENTATION RULES
nlrstn = 7

! STENCIL AUGMENTATION RULE TABLE
narstn(1)  = 1
narstn(2)  = 1
narstn(3)  = 1
narstn(4)  = 2
narstn(5)  = 4
narstn(6)  = 2
narstn(7)  = 4
narstn(8)  = 4
narstn(9)  = 2
narstn(10) = 3
narstn(11) = 5
narstn(12) = 6
narstn(13) = 3
narstn(14) = 5
narstn(15) = 7
narstn(16) = 5
narstn(17) = 6
narstn(18) = 6
narstn(19) = 3

! =============================================================================

! NUMBER OF STORED DYNAMIC STENCILS
nmpdyn = -1

! =============================================================================

! PRE-STORED STENCIL CONFIGURATION DATA
! -------------------------------------
CALL stnlin

! =============================================================================

! SMOOTHNESS INDICATOR DATA
! -------------------------
! RSC 28-FEB-2025
CALL stnsmi

! =============================================================================


RETURN
END SUBROUTINE stinit
