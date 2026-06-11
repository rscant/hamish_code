SUBROUTINE chmout

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! CHMOUT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-MAR-2017:  CREATED
! 28-JUL-2023:  RSC UPDATE TROE STEP RATE DATA
! 28-JUL-2023:  RSC INTRODUCE OTHER STEP RATE DATA
! 30-SEP-2024:  RSC INTRODUCE PLOG STEP RATE DATA

! DESCRIPTION
! -----------
! OUTPUTS FILTERED DATA FOR MULTI-SPECIES MULTI-STEP CHEMISTRY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_pphfit
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: ispec,istep,ibody,ilind,itroe,isrif,iothr
INTEGER :: itint,icp,iplvl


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

! WRITE THE THERMOCHEMICAL DATA FILE
! ----------------------------------

! -----------------------------------------------------------------------------

OPEN(UNIT=nccout,FILE=fncout,STATUS='UNKNOWN',FORM='FORMATTED')

! -----------------------------------------------------------------------------

! WRITE THE HEADER
WRITE(nccout,*)"******************************"
WRITE(nccout,*)"*                            *"
WRITE(nccout,*)"*  chem data file for 1step  *"
WRITE(nccout,*)"*  single T interval         *"
WRITE(nccout,*)"******************************"

! -----------------------------------------------------------------------------

! SPECIES LIST
WRITE(nccout,*)"Species list:"
WRITE(nccout,'(I5)')nspec
DO ispec = 1, nspec
  WRITE(nccout,'(I5,3X,A10)')ispec,spcsym(ispec)
END DO

! SPECIES DATA
WRITE(nccout,*)"Species data:"
WRITE(nccout,'(1PE12.4)')prefgb
DO ispec = 1,nspec
  WRITE(nccout,'(I5,1PE12.4)')ispec,wmolar(ispec)
  WRITE(nccout,'(1PE12.4)')clewis(ispec)
  WRITE(nccout,'(I5)')nftint(ispec)
  DO itint = 1,nftint(ispec)
    WRITE(nccout,'(2(1PE12.4),I5)')tfntlo(itint,ispec),  &
        tfnthi(itint,ispec),nfitcp(itint,ispec)
    DO icp = 1,nfitcp(itint,ispec)
      WRITE(nccout,'(1PE15.7)')afitcp(icp,itint,ispec)
    END DO
  END DO
END DO

! -----------------------------------------------------------------------------

! STEP RATE DATA
WRITE(nccout,*)"Step rate data:"
WRITE(nccout,'(I5)')nstep
DO istep = 1, nstep
  WRITE(nccout,'(I5,3(1PE12.4))')istep,(rparam(icp,istep),icp=1,3)
END DO

! -----------------------------------------------------------------------------

! STEP SPECIES-LIST
WRITE(nccout,*)"Step species-list:"
DO istep = 1,nstep
  WRITE(nccout,'(2I5)')istep,nsslen(istep)
  DO ispec = 1, nsslen(istep)
    WRITE(nccout,'(2I5,I8)')istep,ispec,nsspec(ispec,istep)
  END DO
END DO

! STEP REACTANT-LIST
WRITE(nccout,*)"Step reactant-list:"
DO istep = 1,nstep
  WRITE(nccout,'(2I5)')istep,nrslen(istep)
  DO ispec = 1, nrslen(istep)
    WRITE(nccout,'(2I5,I8)')istep,ispec,nrspec(ispec,istep)
  END DO
END DO

! STEP PRODUCT-LIST
WRITE(nccout,*)"Step product-list:"
DO istep = 1,nstep
  WRITE(nccout,'(2I5)')istep,npslen(istep)
  DO ispec = 1, npslen(istep)
    WRITE(nccout,'(2I5,I8)')istep,ispec,npspec(ispec,istep)
  END DO
END DO

! STEP REACTANT COEFFICIENT-LIST
WRITE(nccout,*)"Step reactant coefficient-list:"
DO istep = 1,nstep
  WRITE(nccout,'(2I5)')istep,nrclen(istep)
  DO ispec = 1, nrclen(istep)
    WRITE(nccout,'(2I5,I8,1PE12.4)')istep,ispec,  &
        nrcpec(ispec,istep),crspec(ispec,istep)
  END DO
END DO

! STEP PRODUCT COEFFICIENT-LIST
WRITE(nccout,*)"Step product coefficient-list:"
DO istep = 1,nstep
  WRITE(nccout,'(2I5)')istep,npclen(istep)
  DO ispec = 1, npclen(istep)
    WRITE(nccout,'(2I5,I8,1PE12.4)')istep,ispec,  &
        npcpec(ispec,istep),cpspec(ispec,istep)
  END DO
END DO

! SPECIES DELTA-LIST
WRITE(nccout,*)"Species delta-list:"
DO istep = 1,nstep
  DO ispec = 1,nsslen(istep)
    WRITE(nccout,'(2I5,F5.1)')istep,ispec,diffmu(ispec,istep)
  END DO
END DO

! -----------------------------------------------------------------------------

! THIRD-BODY LIST
WRITE(nccout,*)"Third-body list:"
WRITE(nccout,'(I5)')nbody
DO ibody = 1, nbody
  WRITE(nccout,'(I5,3X,A)')ibody,bdysym(ibody)
END DO

! THIRD-BODY STEP-LIST
WRITE(nccout,*)"Third-body step list:"
IF(nbody > 0)THEN
  DO istep = 1, nstep
    WRITE(nccout,'(I5,I8)')istep,mblist(istep)
  END DO
END IF

! THIRD-BODY EFFICIENCIES
WRITE(nccout,*)"Third-body efficiencies:"
DO ibody = 1,nbody
  DO ispec = 1,nspec
    WRITE(nccout,'(2I5,1PE12.4)')ibody,ispec,effy3b(ispec,ibody)
  END DO
END DO

! -----------------------------------------------------------------------------

! GIBBS STEP-LIST
WRITE(nccout,*)"Gibbs step-list:"
WRITE(nccout,'(I5)')ngibb
IF(ngibb > 0)THEN
  DO istep = 1, nstep
    WRITE(nccout,'(I5,I8)')istep,mglist(istep)
  END DO
END IF

! -----------------------------------------------------------------------------

! LINDEMANN STEP-LIST
WRITE(nccout,*)"Lindemann step-list:"
WRITE(nccout,'(I5)')nlind
IF(nlind > 0)THEN
  DO istep = 1, nstep
    WRITE(nccout,'(I5,I8)')istep,mllist(istep)
  END DO
END IF

! LINDEMANN STEP RATE DATA
WRITE(nccout,*)"Lindemann step rate data:"
DO ilind = 1, nlind
  WRITE(nccout,'(I5,4(1PE12.4))')ilind,(rclind(icp,ilind),icp=1,4)
END DO

! -----------------------------------------------------------------------------

! TROE FORM STEP-LIST
WRITE(nccout,*)"Troe step-list:"
WRITE(nccout,'(I5)')ntroe
IF(ntroe > 0)THEN
  DO istep = 1, nstep
    WRITE(nccout,'(I5,I8)')istep,mtlist(istep)
  END DO
END IF

! TROE FORM STEP RATE DATA
! RSC 28-JUL-2023 UPDATE TROE STEP RATE DATA
WRITE(nccout,*)"Troe step rate data:"
DO itroe = 1, ntroe
  WRITE(nccout,'(I5,6(1PE12.4))')itroe,(rctroe(icp,itroe),icp=1,6)
  WRITE(nccout,'(I5,3F12.4,5F7.3)')itroe, (rctroe(icp,itroe),icp=7,14)
END DO

! -----------------------------------------------------------------------------

! SRI FORM STEP-LIST
WRITE(nccout,*)"SRI step-list:"
WRITE(nccout,'(I5)')nsrif
IF(nsrif > 0)THEN
  DO istep = 1, nstep
    WRITE(nccout,'(I5,I8)')istep,mslist(istep)
  END DO
END IF

! SRI FORM STEP RATE DATA
WRITE(nccout,*)"SRI step rate data:"
DO isrif = 1, nsrif
  WRITE(nccout,'(I5,3(1PE12.4))')isrif,(rcsrif(icp,isrif),icp=1,3)
  WRITE(nccout,'(I5,5(1PE12.4))')isrif,(rcsrif(icp,isrif),icp=4,8)
END DO

! -----------------------------------------------------------------------------

! RSC 28-JUL-2023 INTRODUCE OTHER STEP RATE DATA
! OTHER FORM STEP-LIST
WRITE(nccout,*)"Other step-list:"
WRITE(nccout,'(I5)')nothr
IF(nothr > 0)THEN
  DO istep = 1, nstep
    WRITE(nccout,'(I5,I8)')istep,molist(istep)
  END DO
END IF

! OTHER FORM STEP RATE DATA
WRITE(nccout,*)"Other step rate data:"
DO iothr = 1, nothr
  WRITE(nccout,'(I5,3(1PE12.4))')iothr,(rcothr(icp,iothr),icp=1,3)
END DO

! -----------------------------------------------------------------------------

! RSC 30-SEP-2024 INTRODUCE PLOG STEP RATE DATA
! PLOG STEP-LIST
WRITE(nccout,*)"PLOG step-list:"
WRITE(nccout,'(I5)')nplog
IF(nplog > 0)THEN
  DO istep = 1, nstep
    WRITE(nccout,'(I5,I8)')istep,mplist(istep)
  END DO
END IF

! PLOG STEP RATE DATA
WRITE(nccout,*)"PLOG step rate data:"
DO iplog = 1, nplog
  iplvl = 1
  WRITE(nccout,'(3I5,4(1PE12.4))')  &
                   iplog,ncplog(iplog),iplvl,(rcplog(icp,iplvl,iplog),icp=1,4)
  DO iplvl = 2, ncplog(iplog)
    WRITE(nccout,'(10X,I5,4(1PE12.4))')iplvl,(rcplog(icp,iplvl,iplog),icp=1,4)
  END DO
END DO

! -----------------------------------------------------------------------------

! WRITE END-OF-FILE LINE
WRITE(nccout,*)"End of file"
CLOSE(nccout)

! ==============================================================================


RETURN
END SUBROUTINE chmout
