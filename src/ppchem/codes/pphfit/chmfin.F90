SUBROUTINE chmfin

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! CHMFIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-MAR-2017:  CREATED
! 28-JUL-2023:  RSC UPDATE TROE STEP RATE DATA
! 28-JUL-2023:  RSC INTRODUCE OTHER STEP RATE DATA

! DESCRIPTION
! -----------
! READS DATA FOR MULTI-SPECIES MULTI-STEP CHEMISTRY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_pphfit
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: giblet
INTEGER :: ispec,istep,ibody,ilind,itroe,isrif,iothr,iplog
INTEGER :: jspec,jstep,jbody,jlind,jtroe,jsrif,jothr,jplog
INTEGER :: itint,icp,ilplog,jlplog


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
    DO icp = 1,ncofcp(itint,ispec)
      READ(ncchem,'(1PE15.7)')amolcp(icp,itint,ispec)
    END DO
  END DO
END DO

! -----------------------------------------------------------------------------

! STEP RATE DATA
READ(ncchem,*)
READ(ncchem,'(I5)')nstep
DO jstep = 1, nstep
  READ(ncchem,'(I5,3(1PE12.4))')istep,(rparam(icp,istep),icp=1,3)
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
  READ(ncchem,'(I5,4(1PE12.4))')ilind,(rclind(icp,ilind),icp=1,4)
END DO

! -----------------------------------------------------------------------------

! TROE FORM STEP-LIST
! RSC 28-JUL-2023 UPDATE TROE STEP RATE DATA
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
  READ(ncchem,'(I5,6(1PE12.4))')itroe,(rctroe(icp,itroe),icp=1,6)
  READ(ncchem,'(I5,3F12.4,5F7.3)')itroe,(rctroe(icp,itroe),icp=7,14)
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
  READ(ncchem,'(I5,3(1PE12.4))')isrif,(rcsrif(icp,isrif),icp=1,3)
  READ(ncchem,'(I5,5(1PE12.4))')isrif,(rcsrif(icp,isrif),icp=4,8)
END DO

! -----------------------------------------------------------------------------

! RSC 28-JUL-2023 INTRODUCE OTHER STEP RATE DATA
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
  READ(ncchem,'(I5,3(1PE12.4))')iothr,(rcothr(icp,iothr),icp=1,3)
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

! PLOG STEP RATE DATA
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

! -----------------------------------------------------------------------------

! READ END-OF-FILE LINE
CLOSE(ncchem)

! ==============================================================================

! NUMBER OF CP POLYNOMIAL COEFFICIENTS
! NUMBER OF CP POLYNOMIAL COEFFICIENTS MINUS ONE
! INDEX NUMBERS OF ENTHALPY AND ENTROPY COEFFICIENTS
DO ispec = 1,nspec
  DO itint = 1,ntint(ispec)
    ncpoly(itint,ispec) = ncofcp(itint,ispec)-2
    ncpom1(itint,ispec) = ncpoly(itint,ispec)-1
    ncenth(itint,ispec) = ncofcp(itint,ispec)-1
    ncenpy(itint,ispec) = ncofcp(itint,ispec)
  END DO
END DO

! ==============================================================================

! SPECIFIC HEAT CAPACITY CP PER UNIT MASS
DO ispec = 1,nspec
  ovwmol(ispec) = one/wmolar(ispec)
  DO itint = 1,ntint(ispec)
    DO icp = 1,ncofcp(itint,ispec)
      amascp(icp,itint,ispec) = amolcp(icp,itint,ispec)*rguniv*ovwmol(ispec)
    END DO
  END DO
END DO

! COEFFICIENTS FOR ENTHALPY PER UNIT MASS
DO ispec = 1,nspec
  DO itint = 1,ntint(ispec)
    amasch(1,itint,ispec) = amascp(1,itint,ispec)
    DO icp = 2,ncpoly(itint,ispec)
      amasch(icp,itint,ispec) = amascp(icp,itint,ispec)/REAL(icp)
    END DO
    amasch(ncenth(itint,ispec),itint,ispec)  &
        = amascp(ncenth(itint,ispec),itint,ispec)
    amasch(ncenpy(itint,ispec),itint,ispec) = zero
  END DO
END DO

! COEFFICIENTS FOR ENTROPY PER UNIT MASS
DO ispec = 1,nspec
  DO itint = 1,ntint(ispec)
    amascs(1,itint,ispec) = amascp(1,itint,ispec)
    DO icp = 2,ncpoly(itint,ispec)
      amascs(icp,itint,ispec) = amascp(icp,itint,ispec) /REAL(icp-1)
    END DO
    amascs(ncenth(itint,ispec),itint,ispec) = zero
    amascs(ncenpy(itint,ispec),itint,ispec)  &
        = amascp(ncenpy(itint,ispec),itint,ispec)
  END DO
END DO

! COEFFICIENTS FOR GIBBS FUNCTION PER MOLE
! ACTUALLY GIBBS/(R^0 T) WITH PRESSURE TERM
giblet = LOG(prefgb/rguniv)
DO ispec = 1,nspec
  DO itint = 1,ntint(ispec)
    amolgb(1,itint,ispec)= amolcp(ncenpy(itint,ispec),itint,ispec)  &
        - amolcp(1,itint,ispec) + giblet
    DO icp = 2,ncpoly(itint,ispec)
      amolgb(icp,itint,ispec) = amolcp(icp,itint,ispec) /REAL(icp*(icp-1))
    END DO
    amolgb(ncenth(itint,ispec),itint,ispec)  &
        = amolcp(ncenth(itint,ispec),itint,ispec)
    amolgb(ncenpy(itint,ispec),itint,ispec) = amolcp(1,itint,ispec) - one
  END DO
END DO

!C     SPECIFIC HEAT CAPACITY CP PER MOLE
! DO ISPEC = 1,NSPEC CAPACITY CP PER MOLE
!  DO ITINT = 1,NTINT(ISPEC)Y CP PER MOLE
!    DO ICP = 1,NCOFCP(ITINT,ISPEC)R MOLE
!      AMOLCP(ICP,ITINT,ISPEC) = AMOLCP(ICP,ITINT,ISPEC)*RGUNIV
!    ENDDO
!  ENDDO
! ENDDO

! ==============================================================================


RETURN
END SUBROUTINE chmfin
