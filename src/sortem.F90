SUBROUTINE sortem(marray,narray,nasize,n2sort)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! SORTEM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 22-SEP-2008:  CREATED
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 25-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! SORTS AN ARRAY OF M-CODES
! AND MAKES THE SAME ARRANGEMENT IN A SECOND ARRAY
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
INTEGER(KIND=int64), INTENT(IN OUT) :: marray(nasize)
INTEGER, INTENT(IN OUT)             :: narray(nasize)
INTEGER, INTENT(IN)                 :: nasize
INTEGER, INTENT(IN)                 :: n2sort


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun,mctmp1,mctmp2
INTEGER :: nartmp
INTEGER :: iindex,jindex,jindp1,kindex,lindex
INTEGER :: nmcomp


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
    CALL mcrtrv(mcrun,marray,nasize,lindex)
    nartmp = narray(lindex)

    iindex = lindex
    jindex = lindex + lindex

!   LOOP TO SIFT THE NEW ELEMENT DOWN THE HEAP
    DO

      CALL mcrtrv(mctmp1,marray,nasize,jindex)

!     FIND THE GREATER OF EACH PAIR OF EXISTING LOWER ELEMENTS
      IF(jindex < n2sort)THEN
        jindp1 = jindex + 1
        CALL mcrtrv(mctmp2,marray,nasize,jindp1)
        CALL mccomp(mctmp1,mctmp2,nmcomp)
        IF(nmcomp < 0)THEN
          jindex = jindp1
          CALL mccopy(mctmp2,mctmp1)
        END IF
      END IF

!     COMPARE THE NEW ELEMENT WITH THE EXISTING ELEMENT
      CALL mccomp(mcrun,mctmp1,nmcomp)
      IF(nmcomp >= 0)EXIT
      CALL mcmove(marray,nasize,jindex,iindex)
      narray(iindex) = narray(jindex)
      iindex = jindex
      jindex = jindex + jindex
      IF(jindex > n2sort)EXIT

    END DO
!   LOOP TO SIFT THE NEW ELEMENT DOWN THE HEAP

!   PUT THE NEW ELEMENT INTO ITS SLOT
    CALL mcstor(mcrun,marray,nasize,iindex)
    narray(iindex) = nartmp

  END DO

! =============================================================================

! SORT THE HEAP
! -------------
  kindex = n2sort

  DO

!   PICK THE HIGHEST UNSORTED ELEMENT OF THE ARRAY
    CALL mcrtrv(mcrun,marray,nasize,kindex)
    nartmp = narray(kindex)

!   MOVE THE CURRENT TOP-OF-THE-HEAP INTO THAT SLOT
    CALL mcmove(marray,nasize,1,kindex)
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

      CALL mcrtrv(mctmp1,marray,nasize,jindex)

!     FIND THE GREATER OF EACH PAIR OF EXISTING LOWER ELEMENTS
      IF(jindex < kindex)THEN
        jindp1 = jindex + 1
        CALL mcrtrv(mctmp2,marray,nasize,jindp1)
        CALL mccomp(mctmp1,mctmp2,nmcomp)
        IF(nmcomp < 0)THEN
          jindex = jindp1
          CALL mccopy(mctmp2,mctmp1)
        END IF
      END IF

!     COMPARE THE NEW ELEMENT WITH THE EXISTING ELEMENT
      CALL mccomp(mcrun,mctmp1,nmcomp)
      IF(nmcomp >= 0)EXIT
      CALL mcmove(marray,nasize,jindex,iindex)
      narray(iindex) = narray(jindex)
      iindex = jindex
      jindex = jindex + jindex
      IF(jindex > kindex)EXIT

    END DO
!   LOOP TO SIFT THE ELEMENT DOWN THE HEAP

!   PUT THE NEW ELEMENT INTO ITS SLOT
    CALL mcstor(mcrun,marray,nasize,iindex)
    narray(iindex) = nartmp

  END DO

! LOWEST ELEMENT
  CALL mcstor(mcrun,marray,nasize,1)
  narray(1) = nartmp

! =============================================================================

END IF
! END OF SORT ONLY IF ARRAY CONTAINS MORE THAN ONE ELEMENT

! =============================================================================


RETURN
END SUBROUTINE sortem
