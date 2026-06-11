SUBROUTINE sorti3(n1aray,n2aray,n3aray,nasize,n2sort)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! SORTI3
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 27-AUG-2014:  CREATED
! 25-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! SORTS AN ARRAY OF INTEGERS
! AND MAKES THE SAME ARRANGEMENT IN TWO OTHER ARRAYS OF INTEGERS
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

INTEGER, INTENT(IN OUT) :: n1aray(nasize)
INTEGER, INTENT(IN OUT) :: n2aray(nasize)
INTEGER, INTENT(IN OUT) :: n3aray(nasize)
INTEGER, INTENT(IN)     :: nasize
INTEGER, INTENT(IN)     :: n2sort




! LOCAL DATA
! ==========
INTEGER :: n1rtmp,n2rtmp,n3rtmp
INTEGER :: mrtmp1,mrtmp2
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
    n1rtmp = n1aray(lindex)
    n2rtmp = n2aray(lindex)
    n3rtmp = n3aray(lindex)

    iindex = lindex
    jindex = lindex + lindex

!   LOOP TO SIFT THE NEW ELEMENT DOWN THE HEAP
    DO

      mrtmp1 = n1aray(jindex)

!     FIND THE GREATER OF EACH PAIR OF EXISTING LOWER ELEMENTS
      IF(jindex < n2sort)THEN
        jindp1 = jindex + 1
        mrtmp2 = n1aray(jindp1)
        IF(mrtmp1 < mrtmp2)THEN
          jindex = jindp1
          mrtmp1 = mrtmp2
        END IF
      END IF

!     COMPARE THE NEW ELEMENT WITH THE EXISTING ELEMENT
      IF(n1rtmp >= mrtmp1)EXIT
      n1aray(iindex) = n1aray(jindex)
      n2aray(iindex) = n2aray(jindex)
      n3aray(iindex) = n3aray(jindex)
      iindex = jindex
      jindex = jindex + jindex
      IF(jindex > n2sort)EXIT

    END DO
!   LOOP TO SIFT THE NEW ELEMENT DOWN THE HEAP

!   PUT THE NEW ELEMENT INTO ITS SLOT
    n1aray(iindex) = n1rtmp
    n2aray(iindex) = n2rtmp
    n3aray(iindex) = n3rtmp

  END DO

! =============================================================================

! SORT THE HEAP
! -------------
  kindex = n2sort

  DO

!   PICK THE HIGHEST UNSORTED ELEMENT OF THE ARRAY
    n1rtmp = n1aray(kindex)
    n2rtmp = n2aray(kindex)
    n3rtmp = n3aray(kindex)

!   MOVE THE CURRENT TOP-OF-THE-HEAP INTO THAT SLOT
    n1aray(kindex) = n1aray(1)
    n2aray(kindex) = n2aray(1)
    n3aray(kindex) = n3aray(1)

!   DECREMENT INDEX OF HIGHEST UNSORTED ELEMENT
    kindex = kindex - 1

!   CHECK FOR LOWEST ELEMENT
    IF(kindex <= 1)EXIT

!   NOT THE LOWEST ELEMENT
    iindex = 1
    jindex = 2

!   LOOP TO SIFT THE ELEMENT DOWN THE HEAP
    DO

      mrtmp1 = n1aray(jindex)

!     FIND THE GREATER OF EACH PAIR OF EXISTING LOWER ELEMENTS
      IF(jindex < kindex)THEN
        jindp1 = jindex + 1
        mrtmp2 = n1aray(jindp1)
        IF(mrtmp1 < mrtmp2)THEN
          jindex = jindp1
          mrtmp1 = mrtmp2
        END IF
      END IF

!     COMPARE THE NEW ELEMENT WITH THE EXISTING ELEMENT
      IF(n1rtmp >= mrtmp1)EXIT
      n1aray(iindex) = n1aray(jindex)
      n2aray(iindex) = n2aray(jindex)
      n3aray(iindex) = n3aray(jindex)
      iindex = jindex
      jindex = jindex + jindex
      IF(jindex > kindex)EXIT

    END DO
!   LOOP TO SIFT THE ELEMENT DOWN THE HEAP

!   PUT THE NEW ELEMENT INTO ITS SLOT
    n1aray(iindex) = n1rtmp
    n2aray(iindex) = n2rtmp
    n3aray(iindex) = n3rtmp

  END DO

! LOWEST ELEMENT
  n1aray(1) = n1rtmp
  n2aray(1) = n2rtmp
  n3aray(1) = n3rtmp

! =============================================================================

END IF
! END OF SORT ONLY IF ARRAY CONTAINS MORE THAN ONE ELEMENT

! =============================================================================


RETURN
END SUBROUTINE sorti3
