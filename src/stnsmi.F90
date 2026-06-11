SUBROUTINE stnsmi

! *****************************************************************************

! STNSMI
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
! INITIALISES THE SMOOTHNESS INDICATOR DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: fdiag1,fdiag2,fdiag3,fdiag4,fdiag5
DOUBLE PRECISION :: twelve,frt8th,eityth,grosth


! BEGIN
! =====

! =============================================================================

! INITIALISE
indsm4 = 0
bsimat = zero

nndsm4 = 37
IF(ndims == 2)nndsm4 = 15
IF(ndims == 1)nndsm4 = 4

twelve = three*four
frt8th = qrtr*twlfth
eityth = eighth/ten
grosth = twlfth*twlfth

fdiag1 = thrd + four
fdiag2 = three*(three*eityth + one + twelve)
fdiag3 = sxth + two
fdiag4 = eityth + thrd*twlfth + one + twelve
fdiag5 = frt8th + half + six

! -----------------------------------------------------------------------------

! 1D DIAGONAL ELEMENTS
indsm4(1,1) = 1
indsm4(2,1) = 1
bsimat(1) = one

indsm4(1,2) = 2
indsm4(2,2) = 2
bsimat(2) = fdiag1

indsm4(1,3) = 3
indsm4(2,3) = 3
bsimat(3) = fdiag2

! 1D OFF-DIAGONAL ELEMENT (DOUBLED)
indsm4(1,4) = 1
indsm4(2,4) = 3
bsimat(4) = two*qrtr

! -----------------------------------------------------------------------------

! 2D DIAGONAL ELEMENTS
indsm4(1,5) = 4
indsm4(2,5) = 4
bsimat(5) = one

indsm4(1,6) = 5
indsm4(2,6) = 5
bsimat(6) = fdiag3

indsm4(1,7) = 6
indsm4(2,7) = 6
bsimat(7) = fdiag1

indsm4(1,8) = 7
indsm4(2,8) = 7
bsimat(8) = fdiag4

indsm4(1,9) = 8
indsm4(2,9) = 8
bsimat(9) = fdiag4

indsm4(1,10) = 9
indsm4(2,10) = 9
bsimat(10) = fdiag2

! 2D OFF-DIAGONAL ELEMENTS (DOUBLED)
indsm4(1,11) = 1
indsm4(2,11) = 8
bsimat(11) = two*twlfth

indsm4(1,12) = 3
indsm4(2,12) = 8
bsimat(12) = two*frt8th

indsm4(1,13) = 4
indsm4(2,13) = 7
bsimat(13) = two*twlfth

indsm4(1,14) = 4
indsm4(2,14) = 9
bsimat(14) = two*qrtr

indsm4(1,15) = 7
indsm4(2,15) = 9
bsimat(15) = two*frt8th

! -----------------------------------------------------------------------------

! 3D DIAGONAL ELEMENTS
indsm4(1,16) = 10
indsm4(2,16) = 10
bsimat(16) = one

indsm4(1,17) = 11
indsm4(2,17) = 11
bsimat(17) = fdiag3

indsm4(1,18) = 12
indsm4(2,18) = 12
bsimat(18) = fdiag3

indsm4(1,19) = 13
indsm4(2,19) = 13
bsimat(19) = fdiag1

indsm4(1,20) = 14
indsm4(2,20) = 14
bsimat(20) = fdiag4

indsm4(1,21) = 15
indsm4(2,21) = 15
bsimat(21) = fdiag5

indsm4(1,22) = 16
indsm4(2,22) = 16
bsimat(22) = fdiag4

indsm4(1,23) = 17
indsm4(2,23) = 17
bsimat(23) = fdiag4

indsm4(1,24) = 18
indsm4(2,24) = 18
bsimat(24) = fdiag4

indsm4(1,25) = 19
indsm4(2,25) = 19
bsimat(25) = fdiag2

! 3D OFF-DIAGONAL ELEMENTS (DOUBLED)
indsm4(1,26) = 1
indsm4(2,26) = 16
bsimat(26) = two*twlfth

indsm4(1,27) = 3
indsm4(2,27) = 16
bsimat(27) = two*frt8th

indsm4(1,28) = 4
indsm4(2,28) = 18
bsimat(28) = two*twlfth

indsm4(1,29) = 7
indsm4(2,29) = 18
bsimat(29) = two*grosth

indsm4(1,30) = 8
indsm4(2,30) = 16
bsimat(30) = two*grosth

indsm4(1,31) = 9
indsm4(2,31) = 18
bsimat(31) = two*frt8th

indsm4(1,32) = 10
indsm4(2,32) = 14
bsimat(32) = two*twlfth

indsm4(1,33) = 10
indsm4(2,33) = 17
bsimat(33) = two*twlfth

indsm4(1,34) = 10
indsm4(2,34) = 19
bsimat(34) = two*qrtr

indsm4(1,35) = 14
indsm4(2,35) = 17
bsimat(35) = two*grosth

indsm4(1,36) = 14
indsm4(2,36) = 19
bsimat(36) = two*frt8th

indsm4(1,37) = 17
indsm4(2,37) = 19
bsimat(37) = two*frt8th

! =============================================================================


RETURN
END SUBROUTINE stnsmi
