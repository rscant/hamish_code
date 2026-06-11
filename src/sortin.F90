SUBROUTINE sortin(narray,nasize,n2sort)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! SORTIN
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
INTEGER, INTENT(IN OUT) :: narray(nasize)
INTEGER, INTENT(IN)     :: nasize
INTEGER, INTENT(IN)     :: n2sort


! LOCAL DATA
! ==========
INTEGER :: nartmp
INTEGER :: nrtmp1,nrtmp2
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
    nartmp = narray(lindex)

    iindex = lindex
    jindex = lindex + lindex

!   LOOP TO SIFT THE NEW ELEMENT DOWN THE HEAP
    DO

      nrtmp1 = narray(jindex)

!   FIND THE GREATER OF EACH PAIR OF EXISTING LOWER ELEMENTS
    IF(jindex < n2sort)THEN
      jindp1 = jindex + 1
      nrtmp2 = narray(jindp1)
      IF(nrtmp1 < nrtmp2)THEN
        jindex = jindp1
        nrtmp1 = nrtmp2
      END IF
    END IF

!   COMPARE THE NEW ELEMENT WITH THE EXISTING ELEMENT
    IF(nartmp >= nrtmp1)EXIT
    narray(iindex) = narray(jindex)
    iindex = jindex
    jindex = jindex + jindex
    IF(jindex > n2sort)EXIT

    END DO
!   LOOP TO SIFT THE NEW ELEMENT DOWN THE HEAP

!   PUT THE NEW ELEMENT INTO ITS SLOT
    narray(iindex) = nartmp

  END DO

! =============================================================================

! SORT THE HEAP
! -------------
  kindex = n2sort

  DO

!   PICK THE HIGHEST UNSORTED ELEMENT OF THE ARRAY
    nartmp = narray(kindex)

!   MOVE THE CURRENT TOP-OF-THE-HEAP INTO THAT SLOT
    narray(kindex) = narray(1)

!   DECREMENT INDEX OF HIGHEST UNSORTED ELEMENT
    kindex = kindex - 1

!   CHECK FOR LOWEST ELEMENT
    IF(kindex <= 1)EXIT

!   NOT THE LOWEST ELEMENT
    iindex = 1
    jindex = 2

!   LOOP TO SIFT THE ELEMENT DOWN THE HEAP
    DO

      nrtmp1 = narray(jindex)

!     FIND THE GREATER OF EACH PAIR OF EXISTING LOWER ELEMENTS
      IF(jindex < kindex)THEN
        jindp1 = jindex + 1
        nrtmp2 = narray(jindp1)
        IF(nrtmp1 < nrtmp2)THEN
          jindex = jindp1
          nrtmp1 = nrtmp2
        END IF
      END IF

!     COMPARE THE NEW ELEMENT WITH THE EXISTING ELEMENT
      IF(nartmp >= nrtmp1)EXIT
      narray(iindex) = narray(jindex)
      iindex = jindex
      jindex = jindex + jindex
      IF(jindex > kindex)EXIT

    END DO
!   LOOP TO SIFT THE ELEMENT DOWN THE HEAP

!   PUT THE NEW ELEMENT INTO ITS SLOT
    narray(iindex) = nartmp

  END DO

! LOWEST ELEMENT
  narray(1) = nartmp

! =============================================================================

END IF
! END OF SORT ONLY IF ARRAY CONTAINS MORE THAN ONE ELEMENT

! =============================================================================


RETURN
END SUBROUTINE sortin
