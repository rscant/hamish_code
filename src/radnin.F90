SUBROUTINE radnin

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! RADNIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 06-AUG-2020:  CREATED
! 17-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 02-SEP-2025:  RSC BUG FIX PCOUNT ARRAY MISMATCH

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! RADIATION TREATMENT (ADAPTED FROM SENGA2)
! USING OPTICALLY-THIN ASSUMPTION: Ju et al: JFM 342, 315-334, 1997.
! INITIALISES DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: pcount(1)
INTEGER :: ispec,jspec,jcoeff
INTEGER :: nrdspc,ncount
INTEGER :: iroot
CHARACTER (LEN=10) :: spcrad(nspcmx)


! BEGIN
! =====

! =============================================================================

! CONTROL FLAGS
! DEFAULTS: RADIATION TREATMENT NOT ACTIVATED
flradn = .false.

! =============================================================================

! CHECK SWITCH FOR RADIATION TREATMENT
IF(nfradn == 1)THEN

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

!   READ THE RADIATION DATA FILE
!   ----------------------------
    OPEN(UNIT=ncradn,FILE=fnradn,STATUS='OLD',FORM='FORMATTED')

!   ---------------------------------------------------------------------------

!   READ AND IGNORE THE HEADER
    READ(ncradn,*)
    READ(ncradn,*)
    READ(ncradn,*)
    READ(ncradn,*)
    READ(ncradn,*)

!   ---------------------------------------------------------------------------

!   READ SPECIES LIST AND CHECK AGAINST CHEMICAL DATA
    READ(ncradn,*)
    READ(ncradn,'(I5)')nrdspc
    IF(nrdspc /= nspec)THEN
      WRITE(ncradn,*)
      WRITE(ncradn,*)'Warning: RADCIN: mismatch in no. of species'
      WRITE(ncradn,*)'CHEMIN: ',nspec,'; RADCIN: ',nrdspc
      WRITE(ncradn,*)
    END IF

    DO jspec = 1, nspec
      READ(ncradn,'(I5,3X,A)')ispec,spcrad(ispec)
      IF(spcsym(ispec) /= spcrad(ispec))THEN
        WRITE(ncrept,*)
        WRITE(ncrept,*)'Warning: RADCIN: mismatch in species symbol'
        WRITE(ncrept,*)'CHEMIN: ',spcsym(ispec), '; RADCIN: ',spcrad(ispec)
        WRITE(ncrept,*)
      END IF
    END DO

!   RADIATION DATA
    READ(ncradn,*)
    READ(ncradn,*)nsprad
    DO jspec = 1,nsprad
      READ(ncradn,*)ispec,nkprad(jspec)
      READ(ncradn,*) (akprad(jcoeff,jspec),jcoeff=1,nkprad(jspec))
      nsprid(jspec) = ispec
    END DO

!   ---------------------------------------------------------------------------

!   READ END-OF-FILE LINE
    READ(ncradn,*)
    CLOSE(ncradn)

!   ===========================================================================

!   COMPRESS THE DATA
!   -----------------

!   RADIATION DATA
    ncount = 1
    parray(ncount) = REAL(nsprad)
    DO jspec = 1,nsprad
      ncount = ncount + 1
      parray(ncount) = REAL(nsprid(jspec))
      ncount = ncount + 1
      parray(ncount) = REAL(nkprad(jspec))
      DO jcoeff = 1, nkprad(jspec)
        ncount = ncount + 1
        parray(ncount) = akprad(jcoeff,jspec)
      END DO
    END DO

!   ---------------------------------------------------------------------------

!   BROADCAST COUNTER
    pcount(1) = REAL(ncount)

!   CHECK BROADCAST COUNTER AGAINST BROADCAST ARRAY SIZE
!   RSC 17-JUN-2024
    IF(ncount > nsizmx)THEN
      CALL erhand('RADNIN','broadcast array size too small.',3)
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

!   RADIATION DATA
    ncount = 1
    nsprad = nint(parray(ncount))
    DO jspec = 1,nsprad
      ncount = ncount + 1
      nsprid(jspec) = nint(parray(ncount))
      ncount = ncount + 1
      nkprad(jspec) = nint(parray(ncount))
      DO jcoeff = 1, nkprad(jspec)
        ncount = ncount + 1
        akprad(jcoeff,jspec) = parray(ncount)
      END DO
    END DO

!   ===========================================================================

  END IF

! =============================================================================

! EVALUATE DERIVED QUANTITIES
! ===========================

! COEFFICIENT COUNTERS
  DO jspec = 1,nsprad
    nkprm1(jspec) = nkprad(jspec) - 1
  END DO

! =============================================================================

! CONSTANTS
  foursb = four*stefbo
  trfrth = trefrn*trefrn*trefrn*trefrn

! =============================================================================

! CONTROL FLAGS
  flradn = .true.

! =============================================================================

END IF

! =============================================================================


RETURN
END SUBROUTINE radnin
