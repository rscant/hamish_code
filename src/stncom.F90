SUBROUTINE stncom(iccell,flrloc,ilayer,  &
                  ncstmp,noctmp,xyzstn,levstn,  &
                  irepol,flcstn)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNCOM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-NOV-2022:  CREATED
! 12-JUl-2024:  RSC UPDATED MEMORY MANAGEMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! STENCIL CONNECTIVITY FOR POLYNOMIAL RECONSTRUCTION
! CHECKS FOR STENCIL COMPLETION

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
! nlrmax : max number of stencil augmentation rules
! npcfmx : max number of polynomial coefficients

! =============================================================================

! GLOBAL DATA
! -----------
! wvclim : threshold value of W-vector entry
! vcolim : threshold value of V-matrix column entry
! nlrstn : number of stencil augmentation rules
! narstn(npcfmx) : stencil augmentation rule table
! nstnst(ncmpmx) : number of cells in the complete standard stencil in 1,2,3D
! nstnsf : number of cells in the incomplete 3D standard stencil at layer 2

! =============================================================================

! LOCAL PARAMETERS GLOBALLY DEFINED
! ----------------
! ntstmx : max number of cells in the temporary stencil

! =============================================================================

! ARGUMENTS
! ---------
! iccell : the central cell ID
! flrloc(0:nlrmax) : flags for stencil augmentation rules
! ilayer : the stencil layer ID
! ncstmp(ntstmx) : local copy of current temporary stencil
! noctmp : number of cells in the current temporary stencil
! xyzstn(ncmpmx,nsizmx) : cell-centre coordinates for every cell
! levstn(nsizmx) : cell level for every cell
! irepol : stencil indicator
! flcstn : stencil completion flag ("true" if the stencil is complete)

! =============================================================================


! ARGUMENTS
! =========
INTEGER, INTENT(IN)      :: iccell
LOGICAL, INTENT(OUT)     :: flrloc(0:nlrmax)
INTEGER, INTENT(IN)      :: ilayer
INTEGER, INTENT(IN)      :: ncstmp(ntstmx)
INTEGER, INTENT(IN)      :: noctmp
REAL(KIND=dp),INTENT(IN) :: xyzstn(ncmpmx,nsizmx)
INTEGER, INTENT(IN)      :: levstn(nsizmx)
INTEGER, INTENT(IN OUT)  :: irepol
LOGICAL, INTENT(OUT)     :: flcstn


! LOCAL DATA
! ==========
DOUBLE PRECISION :: vmatrx(npcfmx,npcfmx)
DOUBLE PRECISION :: wvectr(npcfmx)
INTEGER :: jcsten,jrcell
INTEGER :: jlevel,klevel
INTEGER :: ish22h,ilrstn
INTEGER :: jkpoly,nkpoly
INTEGER :: jcount
INTEGER :: istorc
LOGICAL :: flgsvd


! BEGIN
! =====

! =============================================================================

! PRELIMINARIES
! -------------
flgsvd = .true.

DO ilrstn = 0, nlrstn
  flrloc(ilrstn) = .false.
END DO

! =============================================================================

! SPECIAL CASES FOR LAYER 2
IF(ilayer == 2)THEN

! -----------------------------------------------------------------------------

! CHECK FOR COMPLETE STANDARD STENCIL IN 1D OR 2D
  IF(noctmp == nstnst(ndims))THEN

!   CHECK FOR CELL SIZE TRANSITIONS
    ish22h = 0
    jlevel = levstn(iccell)
    DO jcsten = 1, noctmp
      jrcell = ncstmp(jcsten)
      klevel = levstn(jrcell)
      IF(klevel /= jlevel)ish22h = ish22h + 1
    END DO

!   CHECK FOR COMPLETE STANDARD STENCIL
    IF(ish22h == 0)THEN
      CALL stncat(iccell,ncstmp,noctmp,xyzstn,levstn,irepol,istorc)
      IF(istorc /= 0)THEN
        flgsvd = .false.
        flcstn = .true.
      END IF
    END IF

  END IF
! CHECK NUMBER OF CELLS IN THE STENCIL-SO-FAR

! -----------------------------------------------------------------------------

! CHECK FOR INCOMPLETE STANDARD STENCIL IN 3D
  IF(noctmp == nstnsf)THEN

!   CHECK FOR CELL SIZE TRANSITIONS
    ish22h = 0
    jlevel = levstn(iccell)
    DO jcsten = 1, noctmp
      jrcell = ncstmp(jcsten)
      klevel = levstn(jrcell)
      IF(klevel /= jlevel)ish22h = ish22h + 1
    END DO

!   CHECK FOR CLEAN STENCIL-SO-FAR
    IF(ish22h == 0)THEN
      flgsvd = .false.
      flrloc(7) = .true.
      flrloc(0) = .true.
    END IF

  END IF
! CHECK NUMBER OF CELLS IN THE STENCIL-SO-FAR

! -----------------------------------------------------------------------------

END IF
! SPECIAL CASES FOR LAYER 2

! =============================================================================

! SPECIAL CASE FOR LAYER 3
IF(ilayer == 3)THEN

! CHECK FOR COMPLETE STANDARD STENCIL IN 3D
  IF(noctmp == nstnst(ndims))THEN

!   CHECK FOR CELL SIZE TRANSITIONS
    ish22h = 0
    jlevel = levstn(iccell)
    DO jcsten = 1, noctmp
      jrcell = ncstmp(jcsten)
      klevel = levstn(jrcell)
      IF(klevel /= jlevel)ish22h = ish22h + 1
    END DO

!   CHECK FOR COMPLETE STANDARD STENCIL
    IF(ish22h == 0)THEN
      CALL stncat(iccell,ncstmp,noctmp,xyzstn,levstn,irepol,istorc)
      IF(istorc /= 0)THEN
        flgsvd = .false.
        flcstn = .true.
      END IF
    END IF

  END IF
! CHECK NUMBER OF CELLS IN THE STENCIL-SO-FAR

END IF
! SPECIAL CASE FOR LAYER 3

! =============================================================================

! DO THE SVD ANALYSIS
! -------------------
IF(flgsvd)THEN

! -----------------------------------------------------------------------------

! DO THE SVD OF THE STENCIL-SO-FAR
  CALL crestn(iccell,ncstmp,noctmp,xyzstn,levstn,wvectr,vmatrx)

! -----------------------------------------------------------------------------

! RUN THROUGH THE SINGULAR VALUES
  jcount = 0
  nkpoly = npcac4
  DO jkpoly = 1, nkpoly

!   ---------------------------------------------------------------------------

!   CHECK EACH SINGULAR VALUE
    IF(wvectr(jkpoly) < wvclim)THEN

!     -------------------------------------------------------------------------

!     SINGULAR VALUE IS BELOW THE THRESHOLD

!     RUN THROUGH THE CORRESPONDING V-MATRIX COLUMN
      DO jcsten = 1, nkpoly

!       CHECK EACH V-COLUMN ENTRY
        IF(ABS(vmatrx(jcsten,jkpoly)) > vcolim)THEN

!         SET THE STENCIL AUGMENTATION RULE
          ilrstn = narstn(jcsten)
          flrloc(ilrstn) = .true.
          flrloc(0) = .true.

        END IF
!       CHECK EACH V-COLUMN ENTRY

      END DO
!     RUN THROUGH THE CORRESPONDING V-MATRIX COLUMN

!     -------------------------------------------------------------------------

    ELSE

!     -------------------------------------------------------------------------

!     SINGULAR VALUE IS ABOVE THE THRESHOLD
      jcount = jcount + 1

!     -------------------------------------------------------------------------

    END IF
!   CHECK EACH SINGULAR VALUE

!   ---------------------------------------------------------------------------

  END DO
! RUN THROUGH THE SINGULAR VALUES

! -----------------------------------------------------------------------------

! CHECK FOR STENCIL COMPLETION
  IF(jcount == nkpoly)THEN

!   STENCIL IS COMPLETE
    flcstn = .true.

!   COMPARE FILTERED STENCIL WITH PRE-STORED STENCIL LIBRARY
    CALL stncat(iccell,ncstmp,noctmp,xyzstn,levstn,irepol,istorc)

  END IF

! -----------------------------------------------------------------------------

END IF
! DO THE SVD ANALYSIS

! =============================================================================


RETURN
END SUBROUTINE stncom
