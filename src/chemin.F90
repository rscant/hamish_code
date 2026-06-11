SUBROUTINE chemin

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CHEMIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 08-JUN-2008:  CREATED
! 26-MAY-2023:  RSC UPDATE FOR EXTENDED TROE AND "OTHER" FORMS
! 17-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 27-SEP-2024:  RSC UPDATED FOR PLOG REACTIONS
! 02-SEP-2025:  RSC BUG FIX PCOUNT ARRAY MISMATCH

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! INITIALISES DATA FOR MULTI-SPECIES MULTI-STEP CHEMISTRY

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
DOUBLE PRECISION :: giblet
INTEGER :: ispec,istep,ibody,ilind,itroe,isrif,iothr,iplog,ilplog
INTEGER :: jspec,jstep,jbody,jlind,jtroe,jsrif,jothr,jplog,jlplog
INTEGER :: itint,jcp
INTEGER :: ncount
INTEGER :: ierror
INTEGER :: iroot


! BEGIN
! =====

! =============================================================================

! GLOBAL DATA
! -----------
! NSPEC total no of species
! NSTEP total no of steps
! NBODY total no of third bodies
! NGIBB total no of Gibbs steps
! NLIND total no of Lindemann steps
! NTROE total no of Troe steps
! NSRIF total no of SRI steps
! NOTHR total no of Other steps
! NPLOG total no of PLOG steps
! NSPCMX max no of species
! NSTPMX max no of steps
! NSSMAX max length of step species-list
! NRSMAX max length of step reactant- and product-lists
! NBDYMX max no of third bodies
! NLLMAX max no of Lindemann steps
! NPLMAX max no of pressure levels in a PLOG step
! RPARAM(1,NSTPMX) pre-exponential factor ln(A)
! RPARAM(2,NSTPMX) temperature exponent n
! RPARAM(3,NSTPMX) activation energy E/R0
! NSSPEC(NSSMAX,NSTPMX) is the step species-list
! NRSPEC(NRSMAX,NSTPMX) is the step reactant-list
! NPSPEC(NRSMAX,NSTPMX) is the step product-list
! NRCPEC(NRSMAX,NSTPMX) is the step coefficient reactant-list
! NPCPEC(NRSMAX,NSTPMX) is the step coefficient product-list
! NSSLEN(NSTPMX) contains the length of the species-list for each step
! NRSLEN(NSTPMX) contains the length of the reactant-list for each step
! NPSLEN(NSTPMX) contains the length of the product-list for each step
! NRCLEN(NSTPMX) contains the length of the reactant coefficient-list for
!              each step
! NPCLEN(NSTPMX) contains the length of the reactant coefficient-list for
!              each step
! WMOLAR(NSPCMX) molar mass of species
! OVWMOL(NSPCMX) reciprocal of molar mass of species
! DIFFMU(NSSMAX,NSTPMX) is the species delta-mu for each step
! DIFFMW(NSSMAX,NSTPMX) is the species delta-mu (times molar mass)
!                     for each step
! CRSPEC(NSSMAX,NSTPMX) is the reactant stoichiometric coefficient-list
!                     for each step
! CPSPEC(NSSMAX,NSTPMX) is the product stoichiometric coefficient-list
!                     for each step
! MBLIST(NSTPMX) contains 0 if no third body in a step
!              else contains the index number of the third body
! MGLIST(NSTPMX) contains 0 if no Gibbs function evaluation in a step
!              else contains the index number of the Gibbs step
! MLLIST(NSTPMX) contains 0 if no Lindemann rate in a step
!              else contains the index number of the Lindemann step
! MTLIST(NSTPMX) contains 0 if no Troe form rate in a step
!              else contains the index number of the Troe form step
! MSLIST(NSTPMX) contains 0 if no SRI form rate in a step
!              else contains the index number of the SRI form step
! MOLIST(NSTPMX) contains 0 if no Other form rate in a step
!              else contains the index number of the "other" form step
! MPLIST(NSTPMX) contains 0 if no PLOG rate in a step
!              else contains the index number of the PLOG step
! NCPLOG(NSTPMX) number of pressure levels in a PLOG step
! EFFY3B(NSPCMX,NBDYMX) contains the third-body efficiencies
! RCLIND(1,MLLIST(NSTPMX)) Lindemann rate pre-exponential factor ln(A)
! RCLIND(2,MLLIST(NSTPMX)) Lindemann rate temperature exponent n
! RCLIND(3,MLLIST(NSTPMX)) Lindemann rate activation energy E/R0
! RCLIND(4,MLLIST(NSTPMX)) Lindemann rate broadening factor
! RCTROE(1,MTLIST(NSTPMX)) Troe form rate pre-exponential factor ln(A)
! RCTROE(2,MTLIST(NSTPMX)) Troe form rate temperature exponent n
! RCTROE(3,MTLIST(NSTPMX)) Troe form rate activation energy E/R0
! RCTROE(4,MTLIST(NSTPMX)) Troe form rate temperature parameter no 1*
! RCTROE(5,MTLIST(NSTPMX)) Troe form rate temperature parameter no 2*
! RCTROE(6,MTLIST(NSTPMX)) Troe form rate temperature parameter no 3*
! RCTROE(7,MTLIST(NSTPMX)) Troe form rate temperature term const no 1
! RCTROE(8,MTLIST(NSTPMX)) Troe form rate temperature term const no 2
! RCTROE(9,MTLIST(NSTPMX)) Troe form rate temperature term const no 3
! RCTROE(10,MTLIST(NSTPMX)) Troe form rate c-const no 1
! RCTROE(11,MTLIST(NSTPMX)) Troe form rate c-const no 2
! RCTROE(12,MTLIST(NSTPMX)) Troe form rate n-const no 1
! RCTROE(13,MTLIST(NSTPMX)) Troe form rate n-const no 2
! RCTROE(14,MTLIST(NSTPMX)) Troe form rate d-const
! RCSRIF(1,MSLIST(NSTPMX)) SRI form rate pre-exponential factor ln(A)
! RCSRIF(2,MSLIST(NSTPMX)) SRI form rate temperature exponent n
! RCSRIF(3,MSLIST(NSTPMX)) SRI form rate activation energy E/R0
! RCSRIF(4,MSLIST(NSTPMX)) SRI form rate parameter a
! RCSRIF(5,MSLIST(NSTPMX)) SRI form rate parameter b
! RCSRIF(6,MSLIST(NSTPMX)) SRI form rate parameter c
! RCSRIF(7,MSLIST(NSTPMX)) SRI form rate parameter d
! RCSRIF(8,MSLIST(NSTPMX)) SRI form rate parameter e
! RCOTHR(1,MOLIST(NSTPMX)) Other form rate pre-exponential factor ln(A)
! RCOTHR(2,MOLIST(NSTPMX)) Other form rate temperature exponent n
! RCOTHR(3,MOLIST(NSTPMX)) Other form rate activation energy E/R0
! RCPLOG(1,NPLMAX,MPLIST(NSTPMX)) PLOG rate pressure level
! RCPLOG(2,NPLMAX,MPLIST(NSTPMX)) PLOG rate pre-exponential factor ln(A)
! RCPLOG(3,NPLMAX,MPLIST(NSTPMX)) PLOG rate temperature exponent n
! RCPLOG(4,NPLMAX,MPLIST(NSTPMX)) PLOG rate activation energy E/R0

! =============================================================================

! DATA IS READ BY THE LOWEST-RANKED PROCESSOR AND BROADCAST TO THE OTHERS
! ---------------------------------------------------------------------------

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

! READ THE CHEMICAL DATA FILE
! ---------------------------
! -----------------------------------------------------------------------------

  OPEN(UNIT=ncchem,FILE=fnchem,STATUS='OLD',FORM='FORMATTED')

! -----------------------------------------------------------------------------

! READ AND IGNORE THE HEADER
  READ(ncchem,*)
  READ(ncchem,*)
  READ(ncchem,*)
  READ(ncchem,*)
  READ(ncchem,*)

! -----------------------------------------------------------------------------

! SPECIES LIST
  READ(ncchem,*)
  READ(ncchem,'(I5)')nspec
  DO jspec = 1, nspec
    READ(ncchem,'(I5,3X,A)')ispec,spcsym(ispec)
  END DO

! SPECIES DATA
  READ(ncchem,*)
  READ(ncchem,*)prefgb
  DO jspec = 1,nspec
    READ(ncchem,'(I5,1PE12.4)')ispec,wmolar(ispec)
    READ(ncchem,'(1PE12.4)')clewis(ispec)
    READ(ncchem,'(I5)')ntint(ispec)
    DO itint = 1,ntint(ispec)
      READ(ncchem,'(2(1PE12.4),I5)')tintlo(itint,ispec),  &
          tinthi(itint,ispec),ncofcp(itint,ispec)
      DO jcp = 1,ncofcp(itint,ispec)
        READ(ncchem,'(1PE15.7)')amolcp(jcp,itint,ispec)
      END DO
    END DO
  END DO

! -----------------------------------------------------------------------------

! STEP RATE DATA
  READ(ncchem,*)
  READ(ncchem,'(I5)')nstep
  DO jstep = 1, nstep
    READ(ncchem,'(I5,3(1PE12.4))')istep,(rparam(jcp,istep),jcp=1,3)
  END DO

! -----------------------------------------------------------------------------

! STEP SPECIES-LIST
  READ(ncchem,*)
  DO jstep = 1,nstep
    READ(ncchem,'(2I5)')istep,nsslen(istep)
    DO jspec = 1, nsslen(istep)
      READ(ncchem,'(2I5,I8)')istep,ispec,nsspec(ispec,istep)
    END DO
  END DO

! STEP REACTANT-LIST
  READ(ncchem,*)
  DO jstep = 1,nstep
    READ(ncchem,'(2I5)')istep,nrslen(istep)
    DO jspec = 1, nrslen(istep)
      READ(ncchem,'(2I5,I8)')istep,ispec,nrspec(ispec,istep)
    END DO
  END DO

! STEP PRODUCT-LIST
  READ(ncchem,*)
  DO jstep = 1,nstep
    READ(ncchem,'(2I5)')istep,npslen(istep)
    DO jspec = 1, npslen(istep)
      READ(ncchem,'(2I5,I8)')istep,ispec,npspec(ispec,istep)
    END DO
  END DO

! STEP REACTANT COEFFICIENT-LIST
  READ(ncchem,*)
  DO jstep = 1,nstep
    READ(ncchem,'(2I5)')istep,nrclen(istep)
    DO jspec = 1, nrclen(istep)
      READ(ncchem,'(2I5,I8,1PE12.4)')istep,ispec,  &
          nrcpec(ispec,istep),crspec(ispec,istep)
    END DO
  END DO

! STEP PRODUCT COEFFICIENT-LIST
  READ(ncchem,*)
  DO jstep = 1,nstep
    READ(ncchem,'(2I5)')istep,npclen(istep)
    DO jspec = 1, npclen(istep)
      READ(ncchem,'(2I5,I8,1PE12.4)')istep,ispec,  &
          npcpec(ispec,istep),cpspec(ispec,istep)
    END DO
  END DO

! SPECIES DELTA-LIST
  READ(ncchem,*)
  DO jstep = 1,nstep
    DO jspec = 1,nsslen(jstep)
      READ(ncchem,'(2I5,F5.1)')istep,ispec,diffmu(ispec,istep)
    END DO
  END DO

! -----------------------------------------------------------------------------

! THIRD-BODY LIST
  READ(ncchem,*)
  READ(ncchem,'(I5)')nbody
  DO jbody = 1, nbody
    READ(ncchem,'(I5,3X,A)')ibody,bdysym(ibody)
  END DO

! THIRD-BODY STEP-LIST
  READ(ncchem,*)
  IF(nbody > 0)THEN
    DO jstep = 1, nstep
      READ(ncchem,'(I5,I8)')istep,mblist(istep)
    END DO
  END IF

! THIRD-BODY EFFICIENCIES
  READ(ncchem,*)
  DO jbody = 1,nbody
    DO jspec = 1,nspec
      READ(ncchem,'(2I5,1PE12.4)')ibody,ispec,effy3b(ispec,ibody)
    END DO
  END DO

! -----------------------------------------------------------------------------

! GIBBS STEP-LIST
  READ(ncchem,*)
  READ(ncchem,'(I5)')ngibb
  IF(ngibb > 0)THEN
    DO jstep = 1, nstep
      READ(ncchem,'(I5,I8)')istep,mglist(istep)
    END DO
  END IF

! -----------------------------------------------------------------------------

! LINDEMANN STEP-LIST
  READ(ncchem,*)
  READ(ncchem,'(I5)')nlind
  IF(nlind > 0)THEN
    DO jstep = 1, nstep
      READ(ncchem,'(I5,I8)')istep,mllist(istep)
    END DO
  END IF

! LINDEMANN STEP RATE DATA
  READ(ncchem,*)
  DO jlind = 1, nlind
    READ(ncchem,'(I5,4(1PE12.4))')ilind,(rclind(jcp,ilind),jcp=1,4)
  END DO

! -----------------------------------------------------------------------------

! TROE FORM STEP-LIST
  READ(ncchem,*)
  READ(ncchem,'(I5)')ntroe
  IF(ntroe > 0)THEN
    DO jstep = 1, nstep
      READ(ncchem,'(I5,I8)')istep,mtlist(istep)
    END DO
  END IF

! TROE FORM STEP RATE DATA
  READ(ncchem,*)
  DO jtroe = 1, ntroe
    READ(ncchem,'(I5,6(1PE12.4))')itroe,(rctroe(jcp,itroe),jcp=1,6)
    READ(ncchem,'(I5,3F12.4,5F7.3)')itroe,(rctroe(jcp,itroe),jcp=7,14)
  END DO

! -----------------------------------------------------------------------------

! SRI FORM STEP-LIST
  READ(ncchem,*)
  READ(ncchem,'(I5)')nsrif
  IF(nsrif > 0)THEN
    DO jstep = 1, nstep
      READ(ncchem,'(I5,I8)')istep,mslist(istep)
    END DO
  END IF

! SRI FORM STEP RATE DATA
  READ(ncchem,*)
  DO jsrif = 1, nsrif
    READ(ncchem,'(I5,3(1PE12.4))')isrif,(rcsrif(jcp,isrif),jcp=1,3)
    READ(ncchem,'(I5,5(1PE12.4))')isrif,(rcsrif(jcp,isrif),jcp=4,8)
  END DO

! -----------------------------------------------------------------------------

! OTHER FORM STEP-LIST
  READ(ncchem,*)
  READ(ncchem,'(I5)')nothr
  IF(nothr > 0)THEN
    DO jstep = 1, nstep
      READ(ncchem,'(I5,I8)')istep,molist(istep)
    END DO
  END IF

! OTHER FORM STEP RATE DATA
  READ(ncchem,*)
  DO jothr = 1, nothr
    READ(ncchem,'(I5,3(1PE12.4))')iothr,(rcothr(jcp,iothr),jcp=1,3)
  END DO

! -----------------------------------------------------------------------------

! RSC 27-SEP-2024 UPDATED FOR PLOG REACTIONS
! PLOG STEP-LIST
  READ(ncchem,*)
  READ(ncchem,'(I5)',IOSTAT=ierror)nplog
  IF(ierror >= 0)THEN
    IF(nplog > 0)THEN
      DO jstep = 1, nstep
        READ(ncchem,'(I5,I8)')istep,mplist(istep)
      END DO
    END IF

!   PLOG STEP RATE DATA
    READ(ncchem,*)
    DO jplog = 1, nplog
      READ(ncchem,'(3I5,4(1PE12.4))')  &
                  iplog,ncplog(iplog),ilplog,(rcplog(jcp,ilplog,iplog),jcp=1,4)
      WRITE(6,'(3I5,4(1PE12.4))')  &
                  iplog,ncplog(iplog),ilplog,(rcplog(jcp,ilplog,iplog),jcp=1,4)
      DO jlplog = 2, ncplog(iplog)
        READ(ncchem,'(I15,4(1PE12.4))')ilplog,(rcplog(jcp,ilplog,iplog),jcp=1,4)
        WRITE(6,'(10X,I5,4(1PE12.4))')ilplog,(rcplog(jcp,ilplog,iplog),jcp=1,4)
      END DO
    END DO
  ENDIF

! READ END-OF-FILE LINE
  CLOSE(ncchem)

! =============================================================================

! COMPRESS THE DATA
! -----------------

! NO OF SPECIES
  ncount = 1
  parray(ncount) = REAL(nspec)

! SPECIES STRINGS
  DO jspec = 1,nspec
    DO jcp = 1, nspstr
      ncount = ncount + 1
      parray(ncount) = REAL(ICHAR(spcsym(jspec)(jcp:jcp)))
    END DO
  END DO

! SPECIES DATA
  ncount = ncount + 1
  parray(ncount) = prefgb
  DO jspec = 1,nspec
    ncount = ncount + 1
    parray(ncount) = wmolar(jspec)
    ncount = ncount + 1
    parray(ncount) = clewis(jspec)
    ncount = ncount + 1
    parray(ncount) = REAL(ntint(jspec))
    DO itint = 1,ntint(jspec)
      ncount = ncount + 1
      parray(ncount) = tintlo(itint,jspec)
      ncount = ncount + 1
      parray(ncount) = tinthi(itint,jspec)
      ncount = ncount + 1
      parray(ncount) = REAL(ncofcp(itint,jspec))
      DO jcp = 1,ncofcp(itint,jspec)
        ncount = ncount + 1
        parray(ncount) = amolcp(jcp,itint,jspec)
      END DO
    END DO
  END DO

! -----------------------------------------------------------------------------

! NO OF STEPS
  ncount = ncount + 1
  parray(ncount) = REAL(nstep)

! STEP RATE DATA
  DO jstep = 1, nstep
    DO jcp = 1,3
      ncount = ncount + 1
      parray(ncount) = rparam(jcp,jstep)
    END DO
  END DO

! STEP SPECIES-LIST
  DO jstep = 1,nstep
    ncount = ncount + 1
    parray(ncount) = REAL(nsslen(jstep))
    DO jspec = 1, nsslen(jstep)
      ncount = ncount + 1
      parray(ncount) = REAL(nsspec(jspec,jstep))
    END DO
  END DO

! STEP REACTANT-LIST
  DO jstep = 1,nstep
    ncount = ncount + 1
    parray(ncount) = REAL(nrslen(jstep))
    DO jspec = 1, nrslen(jstep)
      ncount = ncount + 1
      parray(ncount) = REAL(nrspec(jspec,jstep))
    END DO
  END DO

! STEP PRODUCT-LIST
  DO jstep = 1,nstep
    ncount = ncount + 1
    parray(ncount) = REAL(npslen(jstep))
    DO jspec = 1, npslen(jstep)
      ncount = ncount + 1
      parray(ncount) = REAL(npspec(jspec,jstep))
    END DO
  END DO

! STEP REACTANT COEFFICIENT-LIST
  DO jstep = 1,nstep
    ncount = ncount + 1
    parray(ncount) = REAL(nrclen(jstep))
    DO jspec = 1, nrclen(jstep)
      ncount = ncount + 1
      parray(ncount) = REAL(nrcpec(jspec,jstep))
      ncount = ncount + 1
      parray(ncount) = crspec(jspec,jstep)
    END DO
  END DO

! STEP PRODUCT COEFFICIENT-LIST
  DO jstep = 1,nstep
    ncount = ncount + 1
    parray(ncount) = REAL(npclen(jstep))
    DO jspec = 1, npclen(jstep)
      ncount = ncount + 1
      parray(ncount) = REAL(npcpec(jspec,jstep))
      ncount = ncount + 1
      parray(ncount) = cpspec(jspec,jstep)
    END DO
  END DO

! SPECIES DELTA-LIST
  DO jstep = 1,nstep
    DO jspec = 1, nsslen(jstep)
      ncount = ncount + 1
      parray(ncount) = diffmu(jspec,jstep)
    END DO
  END DO

! -----------------------------------------------------------------------------

! THIRD-BODY LIST
  ncount = ncount + 1
  parray(ncount) = REAL(nbody)
  DO jbody = 1, nbody
    DO jcp = 1, nspstr
      ncount = ncount + 1
      parray(ncount) = REAL(ICHAR(bdysym(jbody)(jcp:jcp)))
    END DO
  END DO

! THIRD-BODY STEP-LIST
  IF(nbody > 0)THEN
    DO jstep = 1, nstep
      ncount = ncount + 1
      parray(ncount) = REAL(mblist(jstep))
    END DO
  END IF

! THIRD-BODY EFFICIENCIES
  DO jbody = 1, nbody
    DO jspec = 1,nspec
      ncount = ncount + 1
      parray(ncount) = effy3b(jspec,jbody)
    END DO
  END DO

! -----------------------------------------------------------------------------

! GIBBS STEP-LIST
  ncount = ncount + 1
  parray(ncount) = REAL(ngibb)
  IF(ngibb > 0)THEN
    DO jstep = 1, nstep
      ncount = ncount + 1
      parray(ncount) = REAL(mglist(jstep))
    END DO
  END IF

! -----------------------------------------------------------------------------

! LINDEMANN STEP-LIST
  ncount = ncount + 1
  parray(ncount) = REAL(nlind)
  IF(nlind > 0)THEN
    DO jstep = 1, nstep
      ncount = ncount + 1
      parray(ncount) = REAL(mllist(jstep))
    END DO
  END IF

! LINDEMANN STEP RATE DATA
  DO jlind = 1, nlind
    DO jcp = 1,4
      ncount = ncount + 1
      parray(ncount) = rclind(jcp,jlind)
    END DO
  END DO

! -----------------------------------------------------------------------------

! TROE FORM STEP-LIST
  ncount = ncount + 1
  parray(ncount) = REAL(ntroe)
  IF(ntroe > 0)THEN
    DO jstep = 1, nstep
      ncount = ncount + 1
      parray(ncount) = REAL(mtlist(jstep))
    END DO
  END IF

! TROE FORM STEP RATE DATA
  DO jtroe = 1, ntroe
    DO jcp = 1,14
      ncount = ncount + 1
      parray(ncount) = rctroe(jcp,jtroe)
    END DO
  END DO

! -----------------------------------------------------------------------------

! SRI FORM STEP-LIST
  ncount = ncount + 1
  parray(ncount) = REAL(nsrif)
  IF(nsrif > 0)THEN
    DO jstep = 1, nstep
      ncount = ncount + 1
      parray(ncount) = REAL(mslist(jstep))
    END DO
  END IF

! SRI FORM STEP RATE DATA
  DO jsrif = 1, nsrif
    DO jcp = 1,8
      ncount = ncount + 1
      parray(ncount) = rcsrif(jcp,jsrif)
    END DO
  END DO

! -----------------------------------------------------------------------------

! OTHER FORM STEP-LIST
  ncount = ncount + 1
  parray(ncount) = REAL(nothr)
  IF(nothr > 0)THEN
    DO jstep = 1, nstep
      ncount = ncount + 1
      parray(ncount) = REAL(molist(jstep))
    END DO
  END IF

! OTHER FORM STEP RATE DATA
  DO jothr = 1, nothr
    DO jcp = 1,3
      ncount = ncount + 1
      parray(ncount) = rcothr(jcp,jothr)
    END DO
  END DO

! -----------------------------------------------------------------------------

! PLOG STEP-LIST
  ncount = ncount + 1
  parray(ncount) = REAL(nplog)
  IF(nplog > 0)THEN
    DO jstep = 1, nstep
      ncount = ncount + 1
      parray(ncount) = REAL(mplist(jstep))
    END DO
  END IF

! PLOG STEP RATE DATA
  DO jplog = 1, nplog
    ncount = ncount + 1
    parray(ncount) = REAL(ncplog(jplog))
    DO jlplog = 1,ncplog(jplog)
      DO jcp = 1,4
        ncount = ncount + 1
        parray(ncount) = rcplog(jcp,jlplog,jplog)
      END DO
    END DO
  END DO

! -----------------------------------------------------------------------------

! BROADCAST COUNTER
  pcount(1) = REAL(ncount)

! CHECK BROADCAST COUNTER AGAINST BROADCAST ARRAY SIZE
! RSC 17-JUN-2024
  IF(ncount > nsizmx)THEN
    CALL erhand('CHEMIN','broadcast array size too small.',3)
  END IF

! =============================================================================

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

! =============================================================================

! UNCOMPRESS THE DATA
! -------------------

! NO OF SPECIES
  ncount = 1
  nspec = nint(parray(ncount))

! SPECIES STRINGS
  DO jspec = 1,nspec
    DO jcp = 1, nspstr
      ncount = ncount + 1
      spcsym(jspec)(jcp:jcp) = CHAR(nint(parray(ncount)))
    END DO
  END DO

! SPECIES DATA
  ncount = ncount + 1
  prefgb = parray(ncount)
  DO jspec = 1,nspec
    ncount = ncount + 1
    wmolar(jspec) = parray(ncount)
    ncount = ncount + 1
    clewis(jspec) = parray(ncount)
    ncount = ncount + 1
    ntint(jspec) = nint(parray(ncount))
    DO itint = 1,ntint(jspec)
      ncount = ncount + 1
      tintlo(itint,jspec) = parray(ncount)
      ncount = ncount + 1
      tinthi(itint,jspec) = parray(ncount)
      ncount = ncount + 1
      ncofcp(itint,jspec) = nint(parray(ncount))
      DO jcp = 1,ncofcp(itint,jspec)
        ncount = ncount + 1
        amolcp(jcp,itint,jspec) = parray(ncount)
      END DO
    END DO
  END DO

! -----------------------------------------------------------------------------

! NO OF STEPS
  ncount = ncount + 1
  nstep = nint(parray(ncount))

! STEP RATE DATA
  DO jstep = 1, nstep
    DO jcp = 1,3
      ncount = ncount + 1
      rparam(jcp,jstep) = parray(ncount)
    END DO
  END DO

! STEP SPECIES-LIST
  DO jstep = 1,nstep
    ncount = ncount + 1
    nsslen(jstep) = nint(parray(ncount))
    DO jspec = 1, nsslen(jstep)
      ncount = ncount + 1
      nsspec(jspec,jstep) = nint(parray(ncount))
    END DO
  END DO

! STEP REACTANT-LIST
  DO jstep = 1,nstep
    ncount = ncount + 1
    nrslen(jstep) = nint(parray(ncount))
    DO jspec = 1, nrslen(jstep)
      ncount = ncount + 1
      nrspec(jspec,jstep) = nint(parray(ncount))
    END DO
  END DO

! STEP PRODUCT-LIST
  DO jstep = 1,nstep
    ncount = ncount + 1
    npslen(jstep) = nint(parray(ncount))
    DO jspec = 1, npslen(jstep)
      ncount = ncount + 1
      npspec(jspec,jstep) = nint(parray(ncount))
    END DO
  END DO

! STEP REACTANT COEFFICIENT-LIST
  DO jstep = 1,nstep
    ncount = ncount + 1
    nrclen(jstep) = nint(parray(ncount))
    DO jspec = 1, nrclen(jstep)
      ncount = ncount + 1
      nrcpec(jspec,jstep) = nint(parray(ncount))
      ncount = ncount + 1
      crspec(jspec,jstep) = parray(ncount)
    END DO
  END DO

! STEP PRODUCT COEFFICIENT-LIST
  DO jstep = 1,nstep
    ncount = ncount + 1
    npclen(jstep) = nint(parray(ncount))
    DO jspec = 1, npclen(jstep)
      ncount = ncount + 1
      npcpec(jspec,jstep) = nint(parray(ncount))
      ncount = ncount + 1
      cpspec(jspec,jstep) = parray(ncount)
    END DO
  END DO

! SPECIES DELTA-LIST
  DO jstep = 1,nstep
    DO jspec = 1, nsslen(jstep)
      ncount = ncount + 1
      diffmu(jspec,jstep) = parray(ncount)
    END DO
  END DO

! -----------------------------------------------------------------------------

! THIRD-BODY LIST
  ncount = ncount + 1
  nbody = nint(parray(ncount))
  DO jbody = 1, nbody
    DO jcp = 1, nspstr
      ncount = ncount + 1
      bdysym(jbody)(jcp:jcp) = CHAR(nint(parray(ncount)))
    END DO
  END DO

! THIRD-BODY STEP-LIST
  IF(nbody > 0)THEN
    DO jstep = 1, nstep
      ncount = ncount + 1
      mblist(jstep) = nint(parray(ncount))
    END DO
  END IF

! THIRD-BODY EFFICIENCIES
  DO jbody = 1, nbody
    DO jspec = 1,nspec
      ncount = ncount + 1
      effy3b(jspec,jbody) = parray(ncount)
    END DO
  END DO

! -----------------------------------------------------------------------------

! GIBBS STEP-LIST
  ncount = ncount + 1
  ngibb = nint(parray(ncount))
  IF(ngibb > 0)THEN
    DO jstep = 1, nstep
      ncount = ncount + 1
      mglist(jstep) = nint(parray(ncount))
    END DO
  END IF

! -----------------------------------------------------------------------------

! LINDEMANN STEP-LIST
  ncount = ncount + 1
  nlind = nint(parray(ncount))
  IF(nlind > 0)THEN
    DO jstep = 1, nstep
      ncount = ncount + 1
      mllist(jstep) = nint(parray(ncount))
    END DO
  END IF

! LINDEMANN STEP RATE DATA
  DO jlind = 1, nlind
    DO jcp = 1,4
      ncount = ncount + 1
      rclind(jcp,jlind) = parray(ncount)
    END DO
  END DO

! -----------------------------------------------------------------------------

! TROE FORM STEP-LIST
  ncount = ncount + 1
  ntroe = nint(parray(ncount))
  IF(ntroe > 0)THEN
    DO jstep = 1, nstep
      ncount = ncount + 1
      mtlist(jstep) = nint(parray(ncount))
    END DO
  END IF

! TROE FORM STEP RATE DATA
  DO jtroe = 1, ntroe
    DO jcp = 1,14
      ncount = ncount + 1
      rctroe(jcp,jtroe) = parray(ncount)
    END DO
  END DO

! -----------------------------------------------------------------------------

! SRI FORM STEP-LIST
  ncount = ncount + 1
  nsrif = nint(parray(ncount))
  IF(nsrif > 0)THEN
    DO jstep = 1, nstep
      ncount = ncount + 1
      mslist(jstep) = nint(parray(ncount))
    END DO
  END IF

! SRI FORM STEP RATE DATA
  DO jsrif = 1, nsrif
    DO jcp = 1,8
      ncount = ncount + 1
      rcsrif(jcp,jsrif) = parray(ncount)
    END DO
  END DO

! -----------------------------------------------------------------------------

! OTHER FORM STEP-LIST
  ncount = ncount + 1
  nothr = nint(parray(ncount))
  IF(nothr > 0)THEN
    DO jstep = 1, nstep
      ncount = ncount + 1
      molist(jstep) = nint(parray(ncount))
    END DO
  END IF

! OTHER FORM STEP RATE DATA
  DO jothr = 1, nothr
    DO jcp = 1,3
      ncount = ncount + 1
      rcothr(jcp,jothr) = parray(ncount)
    END DO
  END DO

! -----------------------------------------------------------------------------

! PLOG STEP-LIST
  ncount = ncount + 1
  nplog = nint(parray(ncount))
  IF(nplog > 0)THEN
    DO jstep = 1, nstep
      ncount = ncount + 1
      mplist(jstep) = nint(parray(ncount))
    END DO
  END IF

! PLOG STEP RATE DATA
  DO jplog = 1, nplog
    ncount = ncount + 1
    ncplog(jplog) = NINT(parray(ncount))
    DO jlplog = 1,ncplog(jplog)
      DO jcp = 1,4
        ncount = ncount + 1
        rcplog(jcp,jlplog,jplog) = parray(ncount)
      END DO
    END DO
  END DO

! =============================================================================

END IF

! =============================================================================

! EVALUATE DERIVED QUANTITIES
! ===========================

! NO OF SPECIES MINUS ONE
nspm1 = nspec - 1

! -----------------------------------------------------------------------------

! REFERENCE PRESSURE
prefer = prin

! ATMOSPHERIC PRESSURE
patmos = 1.0D5

! -----------------------------------------------------------------------------

! CONVERT RATE PARAMETERS
DO jstep = 1,nstep
  rparam(1,jstep) = LOG(rparam(1,jstep))
  rparam(3,jstep) = rparam(3,jstep)/rguniv
END DO

! LINDEMANN STEP RATE DATA
DO jlind = 1, nlind
  rclind(1,jlind) = LOG(rclind(1,jlind))
  rclind(3,jlind) = rclind(3,jlind)/rguniv
END DO

! TROE FORM STEP RATE DATA
DO jtroe = 1, ntroe
  rctroe(1,jtroe) = LOG(rctroe(1,jtroe))
  rctroe(3,jtroe) = rctroe(3,jtroe)/rguniv
  rctroe(4,jtroe) = -one/rctroe(4,jtroe)
  rctroe(5,jtroe) = -rctroe(5,jtroe)
  rctroe(6,jtroe) = -one/rctroe(6,jtroe)
END DO

! SRI FORM STEP RATE DATA
DO jsrif = 1, nsrif
  rcsrif(1,jsrif) = LOG(rcsrif(1,jsrif))
  rcsrif(3,jsrif) = rcsrif(3,jsrif)/rguniv
  rcsrif(5,jsrif) = -rcsrif(5,jsrif)
  rcsrif(6,jsrif) = -one/rcsrif(6,jsrif)
END DO

! OTHER FORM STEP RATE DATA
DO jothr = 1, nothr
  rcothr(1,jothr) = LOG(rcothr(1,jothr))
  rcothr(3,jothr) = rcothr(3,jothr)/rguniv
END DO

! PLOG STEP RATE DATA
DO jplog = 1, nplog
  DO jlplog = 1, ncplog(jplog)
    rcplog(1,jlplog,jplog) = LOG(rcplog(1,jlplog,jplog)*patmos)
    rcplog(2,jlplog,jplog) = LOG(rcplog(2,jlplog,jplog))
    rcplog(4,jlplog,jplog) = rcplog(4,jlplog,jplog)/rguniv
  END DO
END DO

! -----------------------------------------------------------------------------

! STOICHIOMETRIC COEFFICIENTS TIMES MOLAR MASS
DO jstep = 1,nstep
  DO jspec = 1,nsslen(jstep)
    ispec = nsspec(jspec,jstep)
    diffmw(jspec,jstep) = diffmu(jspec,jstep)*wmolar(ispec)
  END DO
END DO

! -----------------------------------------------------------------------------

! RECIPROCAL OF MOLAR MASS
! SPECIFIC GAS CONSTANT
DO jspec = 1,nspec
  ovwmol(jspec) = one/wmolar(jspec)
  rgspec(jspec) = rguniv*ovwmol(jspec)
END DO

! -----------------------------------------------------------------------------

! SPECIFIC HEAT CAPACITY
! ----------------------

! NUMBER OF CP POLYNOMIAL COEFFICIENTS
! NUMBER OF CP POLYNOMIAL COEFFICIENTS MINUS ONE
! INDEX NUMBERS OF ENTHALPY AND ENTROPY COEFFICIENTS
DO jspec = 1,nspec
  DO itint = 1,ntint(jspec)
    ncpoly(itint,jspec) = ncofcp(itint,jspec)-2
    ncpom1(itint,jspec) = ncpoly(itint,jspec)-1
    ncenth(itint,jspec) = ncofcp(itint,jspec)-1
    ncenpy(itint,jspec) = ncofcp(itint,jspec)
  END DO
END DO

! SPECIFIC HEAT CAPACITY CP PER UNIT MASS
DO jspec = 1,nspec
  DO itint = 1,ntint(jspec)
    DO jcp = 1,ncofcp(itint,jspec)
      amascp(jcp,itint,jspec) = amolcp(jcp,itint,jspec)*rguniv*ovwmol(jspec)
    END DO
  END DO
END DO

! SPECIFIC HEAT CAPACITY CV PER UNIT MASS
DO jspec = 1,nspec
  DO itint = 1,ntint(jspec)
    DO jcp = 1,ncofcp(itint,jspec)
      amascv(jcp,itint,jspec) = amascp(jcp,itint,jspec)
    END DO
    amascv(1,itint,jspec) = amascp(1,itint,jspec) - rgspec(jspec)
  END DO
END DO

! MAX NUMBER OF COEFFICIENTS FOR TEMPERATURE
nctcof = 0
DO jspec = 1,nspec
  DO itint = 1,ntint(jspec)
    nctcof = MAX(nctcof,ncpoly(itint,jspec))
  END DO
END DO
nctcm1 = nctcof - 1

! COEFFICIENTS FOR TEMPERATURE
DO jspec = 1,nspec
  DO itint = 1,ntint(jspec)
    amasct(1,itint,jspec) = amascp(1,itint,jspec) - rgspec(jspec)
    DO jcp = 2,ncpoly(itint,jspec)
      amasct(jcp,itint,jspec) = amascp(jcp,itint,jspec)/REAL(jcp)
    END DO
    amasct(ncenth(itint,jspec),itint,jspec) = zero
    amasct(ncenpy(itint,jspec),itint,jspec) = zero
  END DO
END DO

! COEFFICIENTS FOR TEMPERATURE
! RSC 18-JUL-2024 UPDATED FOR EXTRA PERFORMANCE
! SINGLE INTERVAL
itint = 1
DO jspec = 1,nspec
  amastt(1,jspec) = amascp(1,itint,jspec) - rgspec(jspec)
  DO jcp = 2,ncpoly(itint,jspec)
    amastt(jcp,jspec) = amascp(jcp,itint,jspec)/REAL(jcp)
  END DO
  amastt(ncenth(itint,jspec),jspec)  &
       = amascp(ncenth(itint,jspec),itint,jspec)
  amastt(ncenpy(itint,jspec),jspec) = zero
END DO

! COEFFICIENTS FOR ENTHALPY PER UNIT MASS
DO jspec = 1,nspec
  DO itint = 1,ntint(jspec)
    amasch(1,itint,jspec) = amascp(1,itint,jspec)
    DO jcp = 2,ncpoly(itint,jspec)
      amasch(jcp,itint,jspec) = amascp(jcp,itint,jspec)/REAL(jcp)
    END DO
    amasch(ncenth(itint,jspec),itint,jspec)  &
        = amascp(ncenth(itint,jspec),itint,jspec)
    amasch(ncenpy(itint,jspec),itint,jspec) = zero
  END DO
END DO

! COEFFICIENTS FOR INTERNAL ENERGY PER UNIT MASS
DO jspec = 1,nspec
  DO itint = 1,ntint(jspec)
    amasce(1,itint,jspec) = amasch(1,itint,jspec) - rgspec(jspec)
    DO jcp = 2,ncpoly(itint,jspec)
      amasce(jcp,itint,jspec) = amasch(jcp,itint,jspec)
    END DO
    amasce(ncenth(itint,jspec),itint,jspec)  &
        = amasch(ncenth(itint,jspec),itint,jspec)
    amasce(ncenpy(itint,jspec),itint,jspec) = zero
  END DO
END DO

! COEFFICIENTS FOR ENTROPY PER UNIT MASS
DO jspec = 1,nspec
  DO itint = 1,ntint(jspec)
    amascs(1,itint,jspec) = amascp(1,itint,jspec)
    DO jcp = 2,ncpoly(itint,jspec)
      amascs(jcp,itint,jspec) = amascp(jcp,itint,jspec) /REAL(jcp-1)
    END DO
    amascs(ncenth(itint,jspec),itint,jspec) = zero
    amascs(ncenpy(itint,jspec),itint,jspec)  &
        = amascp(ncenpy(itint,jspec),itint,jspec)
  END DO
END DO

! COEFFICIENTS FOR GIBBS FUNCTION PER MOLE
! ACTUALLY GIBBS/(R^0 T) WITH PRESSURE TERM
giblet = LOG(prefgb/rguniv)
DO jspec = 1,nspec
  DO itint = 1,ntint(jspec)
    amolgb(1,itint,jspec)= amolcp(ncenpy(itint,jspec),itint,jspec)  &
                         - amolcp(1,itint,jspec)  &
                         + giblet
    DO jcp = 2,ncpoly(itint,jspec)
      amolgb(jcp,itint,jspec) = amolcp(jcp,itint,jspec)/REAL(jcp*(jcp-1))
    END DO
    amolgb(ncenth(itint,jspec),itint,jspec)  &
        = amolcp(ncenth(itint,jspec),itint,jspec)
    amolgb(ncenpy(itint,jspec),itint,jspec) = amolcp(1,itint,jspec) - one
  END DO
END DO

! SPECIFIC HEAT CAPACITY CP PER MOLE
DO jspec = 1,nspec
  DO itint = 1,ntint(jspec)
    DO jcp = 1,ncofcp(itint,jspec)
      amolcp(jcp,itint,jspec) = amolcp(jcp,itint,jspec)*rguniv
    END DO
  END DO
END DO

! -----------------------------------------------------------------------------

! RECIPROCAL OF LEWIS NUMBER
DO jspec = 1,nspec
  olewis(jspec) = one/clewis(jspec)
  olewpr(jspec) = olewis(jspec)/prantl
END DO

! -----------------------------------------------------------------------------

! CONDUCTIVITY COEFFICIENT
alamda = alamdc*EXP(-rlamda*LOG(tlamda))

! =============================================================================


RETURN
END SUBROUTINE chemin
