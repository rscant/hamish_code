SUBROUTINE diffin

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! DIFFIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 06-JAN-2013:  CREATED
! 31-JUL-2020:  RSC MODIFIED FOR HAMISH
! 25-MAY-2023:  RSC BUG FIX THERMAL DIFFUSION RATIO
! 17-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 02-SEP-2025:  RSC BUG FIX PCOUNT ARRAY MISMATCH
! 08-MAR-2026:  RSC BUG FIX THERMAL DIFFUSION RATIO

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! INITIALISES DATA FOR MULTI-SPECIES MIXTURE AVERAGED MOLECULAR TRANSPORT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION :: wmltol
PARAMETER(wmltol = 1.0D-3)
DOUBLE PRECISION :: eight
PARAMETER(eight = 8.0D0)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: pcount(1)
DOUBLE PRECISION :: fornow
INTEGER :: ispec,jspec,kspec,lspec,jcoeff,ndspec
INTEGER :: ncount
INTEGER :: iroot
CHARACTER (LEN=10) :: spcdif(nspcmx)


! BEGIN
! =====

! =============================================================================

! CONTROL FLAGS
! DEFAULTS: MIXTURE AVERAGED TRANSPORT NOT ACTIVATED
flmavt = .false.
flmsor = .false.
flmduf = .false.
flmtdr = .false.
nsptdr = 0

! =============================================================================

! CHECK SWITCH FOR MIXTURE AVERAGED TRANSPORT
IF(nfmavt == 1)THEN

! =============================================================================

! DATA IS READ BY THE LOWEST-RANKED PROCESSOR AND BROADCAST TO THE OTHERS
! -----------------------------------------------------------------------------

! SET ID OF ROOT (BROADCASTING) PROCESSOR
  iroot = 0

! INITIALISE THE BROADCAST COUNTER
  pcount(1) = zero

! INITIALISE THE BROADCAST ARRAY
! RSC 17-JUN-2024
  DO ncount = 1, nsizmx
    parray(ncount) = zero
  END DO

! =============================================================================

! LOWEST-RANKED PROCESSOR
  IF(iproc == 0)THEN

! =============================================================================

!   READ THE MOLECULAR TRANSPORT DATA FILE
!   --------------------------------------

    OPEN(UNIT=ncdiff,FILE=fndiff,STATUS='OLD',FORM='FORMATTED')

!   ---------------------------------------------------------------------------

!   READ AND IGNORE THE HEADER
    READ(ncdiff,*)
    READ(ncdiff,*)
    READ(ncdiff,*)
    READ(ncdiff,*)
    READ(ncdiff,*)

!   ---------------------------------------------------------------------------

!   READ SPECIES LIST AND CHECK AGAINST CHEMICAL DATA
    READ(ncdiff,*)
    READ(ncdiff,'(I5)')ndspec
    IF(ndspec /= nspec)THEN
      CALL erhand('DIFFIN', 'mismatch in no. of species.',3)
    END IF

    DO jspec = 1, nspec
      READ(ncdiff,'(I5,3X,A)')ispec,spcdif(ispec)
      IF(spcsym(ispec) /= spcdif(ispec))THEN
        CALL erhand('DIFFIN', 'mismatch in species symbol.',3)
      END IF
    END DO

!   MOLECULAR TRANSPORT DATA
    READ(ncdiff,*)
    READ(ncdiff,*)pdifgb,tdifgb

    READ(ncdiff,*)
    DO jspec = 1,nspec
      READ(ncdiff,*)ispec,ncovis
      IF(ispec /= jspec)THEN
        CALL erhand('DIFFIN', 'viscosity data: species ID mismatch.',3)
      END IF
      READ(ncdiff,*) (viscco(jcoeff,jspec),jcoeff=1,ncovis)
    END DO

    READ(ncdiff,*)
    DO jspec = 1,nspec
      READ(ncdiff,*)ispec,ncocon
      IF(ispec /= jspec)THEN
        CALL erhand('DIFFIN', 'conductivity data: species ID mismatch.',3)
      END IF
      READ(ncdiff,*) (condco(jcoeff,jspec),jcoeff=1,ncocon)
    END DO

    READ(ncdiff,*)
    DO jspec = 1,nspec
      READ(ncdiff,*)ispec,ncodif
      IF(ispec /= jspec)THEN
        CALL erhand('DIFFIN',  &
            'diffusivity data (alpha): species ID mismatch.',3)
      END IF
      DO kspec = 1,jspec
        READ(ncdiff,*)lspec, (diffco(jcoeff,kspec,jspec),jcoeff=1,ncodif)
        IF(lspec /= kspec)THEN
          CALL erhand('DIFFIN',  &
              'diffusivity data (beta): species ID mismatch.',3)
        END IF
      END DO
    END DO

    READ(ncdiff,*)
    DO jspec = 1,nspec
      READ(ncdiff,*)ispec,ncotdr
      IF(ispec /= jspec)THEN
        CALL erhand('DIFFIN', 'TDR data (alpha): species ID mismatch.',3)
      END IF
      DO kspec = 1,jspec-1
        READ(ncdiff,*)lspec, (tdrcco(jcoeff,kspec,jspec),jcoeff=1,ncotdr)
        IF(lspec /= kspec)THEN
          CALL erhand('DIFFIN', 'TDR data (beta): species ID mismatch.',3)
        END IF
      END DO
    END DO

!   ---------------------------------------------------------------------------

!   READ END-OF-FILE LINE
    READ(ncdiff,*)
    CLOSE(ncdiff)

!   ===========================================================================

!   COMPRESS THE DATA
!   -----------------

!   MOLECULAR TRANSPORT DATA
    ncount = 1
    parray(ncount) = pdifgb
    ncount = ncount + 1
    parray(ncount) = tdifgb
    DO jspec = 1,nspec
      ncount = ncount + 1
      parray(ncount) = REAL(ncovis)
      DO jcoeff = 1, ncovis
        ncount = ncount + 1
        parray(ncount) = viscco(jcoeff,jspec)
      END DO
      ncount = ncount + 1
      parray(ncount) = REAL(ncocon)
      DO jcoeff = 1, ncocon
        ncount = ncount + 1
        parray(ncount) = condco(jcoeff,jspec)
      END DO
      ncount = ncount + 1
      parray(ncount) = REAL(ncodif)
      DO kspec = 1, jspec
        DO jcoeff = 1, ncodif
          ncount = ncount + 1
          parray(ncount) = diffco(jcoeff,kspec,jspec)
        END DO
      END DO
      ncount = ncount + 1
      parray(ncount) = REAL(ncotdr)
      DO kspec = 1, jspec-1
        DO jcoeff = 1, ncotdr
          ncount = ncount + 1
          parray(ncount) = tdrcco(jcoeff,kspec,jspec)
        END DO
      END DO
    END DO

!   ---------------------------------------------------------------------------

!   BROADCAST COUNTER
    pcount(1) = REAL(ncount)

!   CHECK BROADCAST COUNTER AGAINST BROADCAST ARRAY SIZE
!   RSC 17-JUN-2024
    IF(ncount > nsizmx)THEN
      CALL erhand('DIFFIN', 'broadcast array size too small.',3)
    END IF

!   ===========================================================================

  END IF

! =============================================================================

! BROADCAST (OR RECEIVE) THE COUNTER
! ----------------------------------
  CALL p_bcst(pcount(1),1,1,iroot)
  ncount = nint(pcount(1))

! BROADCAST (OR RECEIVE) THE DATA
! -------------------------------
! RSC 17-JUN-2024
  CALL p_bcst(parray,nsizmx,ncount,iroot)

! =============================================================================

! NOT THE LOWEST-RANKED PROCESSOR
  IF(iproc /= 0)THEN

!   ===========================================================================

!   UNCOMPRESS THE DATA
!   -------------------

!   MOLECULAR TRANSPORT DATA
    ncount = 1
    pdifgb = parray(ncount)
    ncount = ncount + 1
    tdifgb = parray(ncount)
    DO jspec = 1,nspec
      ncount = ncount + 1
      ncovis = nint(parray(ncount))
      DO jcoeff = 1, ncovis
        ncount = ncount + 1
        viscco(jcoeff,jspec) = parray(ncount)
      END DO
      ncount = ncount + 1
      ncocon = nint(parray(ncount))
      DO jcoeff = 1, ncocon
        ncount = ncount + 1
        condco(jcoeff,jspec) = parray(ncount)
      END DO
      ncount = ncount + 1
      ncodif = nint(parray(ncount))
      DO kspec = 1, jspec
        DO jcoeff = 1, ncodif
          ncount = ncount + 1
          diffco(jcoeff,kspec,jspec) = parray(ncount)
        END DO
      END DO
      ncount = ncount + 1
      ncotdr = nint(parray(ncount))
      DO kspec = 1, jspec-1
        DO jcoeff = 1, ncotdr
          ncount = ncount + 1
          tdrcco(jcoeff,kspec,jspec) = parray(ncount)
        END DO
      END DO
    END DO

!   ===========================================================================

  END IF

! =============================================================================

! EVALUATE DERIVED QUANTITIES
! ===========================

! COEFFICIENT COUNTERS
  ncovm1 = ncovis - 1
  ncocm1 = ncocon - 1
  ncodm1 = ncodif - 1
  ncotm1 = ncotdr - 1

! FILL OUT THE DIFFUSION COEFFICIENT MATRIX
! MATRIX IS SYMMETRIC
  DO kspec = 1, nspec
    DO jspec = kspec+1, nspec
      DO jcoeff = 1, ncodif
        fornow = diffco(jcoeff,kspec,jspec)
        diffco(jcoeff,jspec,kspec) = fornow
      END DO
    END DO
  END DO

! FILL OUT THE THERMAL DIFFUSION COEFFICIENT MATRIX
! RSC 25-MAY-2023
  DO kspec = 1, nspec
!   LEADING DIAGONAL IS ZERO
    DO jcoeff = 1, ncotdr
      tdrcco(jcoeff,kspec,kspec) = zero
    END DO
!   RSC 08-MAR-2026
!   MATRIX IS ANTISYMMETRIC
!   ELEMENTS OF THE MATRIX TRANSPOSE ARE STORED
!    DO jspec = 1, kspec-1
!      DO jcoeff = 1, ncotdr
!        fornow = tdrcco(jcoeff,jspec,kspec)
!        tdrcco(jcoeff,jspec,kspec) = -fornow
!      END DO
!    END DO
    DO jspec = kspec+1, nspec
      DO jcoeff = 1, ncotdr
        fornow = tdrcco(jcoeff,kspec,jspec)
!        tdrcco(jcoeff,jspec,kspec) = fornow
        tdrcco(jcoeff,jspec,kspec) = -fornow
      END DO
    END DO
  END DO

! PRECOMPUTE ELEMENTS OF WILKES COMBINATION RULE FOR VISCOSITY
! NOTE THAT THE WILKES MATRIX IS NOT SYMMETRIC
! ELEMENTS OF THE MATRIX TRANSPOSE ARE STORED
  DO kspec = 1, nspec
    DO jspec = 1, nspec
      fornow = wmolar(kspec)/wmolar(jspec)
      wilko2(jspec,kspec) = one/SQRT(SQRT(fornow))
      fornow = eight*(one + fornow)
      wilko1(jspec,kspec) = one/SQRT(fornow)
    END DO
  END DO

! =============================================================================

! CONTROL FLAGS
  flmavt = .true.

! SORET EFFECT
  IF(nfmsor == 1)THEN
    flmsor = .true.
    flmtdr = .true.
  END IF

  IF(nfmduf == 1)THEN
    flmduf = .true.
    flmtdr = .true.
  END IF

  IF(flmtdr)THEN
    kspec = 0
    DO jspec = 1, nspec
      IF(wmolar(jspec) <= (wmltdr+wmltol))THEN
        kspec = kspec + 1
        isptdr(kspec) = jspec
      END IF
    END DO
    nsptdr = kspec
  END IF

! =============================================================================

END IF

! =============================================================================


RETURN
END SUBROUTINE diffin
