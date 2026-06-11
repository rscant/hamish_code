SUBROUTINE sortri(rraray,niaray,nasize,n2sort)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! SORTRI
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 14-OCT-2018:  CREATED
! 25-AUG-2025:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! SORTS AN ARRAY OF REALS
! AND MAKES THE SAME ARRANGEMENT IN ANOTHER ARRAYS OF INTEGERS
! USING HEAPSORT

! BASED ON NUMERICAL RECIPES pp229-232

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN OUT) :: rraray(nasize)
INTEGER, INTENT(IN OUT)          :: niaray(nasize)
INTEGER, INTENT(IN)              :: nasize
INTEGER, INTENT(IN)              :: n2sort


! LOCAL DATA
! ==========
DOUBLE PRECISION :: r1rtmp
DOUBLE PRECISION :: rrtmp1,rrtmp2
INTEGER :: n1rtmp
INTEGER :: iindex,jindex,jindp1,kindex,lindex


! BEGIN
! =====

! =============================================================================

! PRELIMINARIES
! -------------
lindex = n2sort/2 + 1

! SORT ONLY IF ARRAY CONTAINS MORE THAN ONE ELEMENT
IF(lindex > 1)THEN

! =============================================================================

! FORM THE HEAP
! -------------
! PICK A NEW ELEMENT FROM THE UPPER HALF OF THE HEAP
!               I.E. FROM THE LOWER HALF OF THE ARRAY
  DO WHILE (lindex > 1)

    lindex = lindex - 1
    r1rtmp = rraray(lindex)
    n1rtmp = niaray(lindex)

    iindex = lindex
    jindex = lindex + lindex

!   LOOP TO SIFT THE NEW ELEMENT DOWN THE HEAP
    DO

      rrtmp1 = rraray(jindex)

!     FIND THE GREATER OF EACH PAIR OF EXISTING LOWER ELEMENTS
      IF(jindex < n2sort)THEN
        jindp1 = jindex + 1
        rrtmp2 = rraray(jindp1)
        IF(rrtmp1 < rrtmp2)THEN
          jindex = jindp1
          rrtmp1 = rrtmp2
        END IF
      END IF

!     COMPARE THE NEW ELEMENT WITH THE EXISTING ELEMENT
      IF(r1rtmp >= rrtmp1)EXIT
      rraray(iindex) = rraray(jindex)
      niaray(iindex) = niaray(jindex)
      iindex = jindex
      jindex = jindex + jindex
      IF(jindex > n2sort)EXIT

    END DO
!   LOOP TO SIFT THE NEW ELEMENT DOWN THE HEAP

!   PUT THE NEW ELEMENT INTO ITS SLOT
    rraray(iindex) = r1rtmp
    niaray(iindex) = n1rtmp

  END DO

! =============================================================================

! SORT THE HEAP
! -------------
  kindex = n2sort

  DO

!   PICK THE HIGHEST UNSORTED ELEMENT OF THE ARRAY
    r1rtmp = rraray(kindex)
    n1rtmp = niaray(kindex)

!   MOVE THE CURRENT TOP-OF-THE-HEAP INTO THAT SLOT
    rraray(kindex) = rraray(1)
    niaray(kindex) = niaray(1)

!   DECREMENT INDEX OF HIGHEST UNSORTED ELEMENT
    kindex = kindex - 1

!   CHECK FOR LOWEST ELEMENT
    IF(kindex <= 1)EXIT

!   NOT THE LOWEST ELEMENT
    iindex = 1
    jindex = 2

!   LOOP TO SIFT THE ELEMENT DOWN THE HEAP
    DO

      rrtmp1 = rraray(jindex)

!     FIND THE GREATER OF EACH PAIR OF EXISTING LOWER ELEMENTS
      IF(jindex < kindex)THEN
        jindp1 = jindex + 1
        rrtmp2 = rraray(jindp1)
        IF(rrtmp1 < rrtmp2)THEN
          jindex = jindp1
          rrtmp1 = rrtmp2
        END IF
      END IF

!     COMPARE THE NEW ELEMENT WITH THE EXISTING ELEMENT
      IF(r1rtmp >= rrtmp1)EXIT
      rraray(iindex) = rraray(jindex)
      niaray(iindex) = niaray(jindex)
      iindex = jindex
      jindex = jindex + jindex
      IF(jindex > kindex)EXIT

    END DO
!   LOOP TO SIFT THE ELEMENT DOWN THE HEAP

!   PUT THE NEW ELEMENT INTO ITS SLOT
    rraray(iindex) = r1rtmp
    niaray(iindex) = n1rtmp

  END DO

! LOWEST ELEMENT
  rraray(1) = r1rtmp
  niaray(1) = n1rtmp

! =============================================================================

END IF
! END OF SORT ONLY IF ARRAY CONTAINS MORE THAN ONE ELEMENT

! =============================================================================


RETURN
END SUBROUTINE sortri
