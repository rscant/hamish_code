SUBROUTINE visdat

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! VISDAT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 06-OCT-2012:  CREATED

! DESCRIPTION
! -----------
! CREATES THE VISCOSITY DATA FOR PPDIFF

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_diffin
use com_ppdcom
! -----------------------------------------------------------------------------


! EXTERNAL FUNCTION
! =================
DOUBLE PRECISION :: cubint
EXTERNAL cubint


! LOCAL DATA
! ==========
DOUBLE PRECISION :: tmvals(ntrdmx),omvals(ntrdmx)
DOUBLE PRECISION :: tm2fit(ntrdmx),om2fit(ntrdmx)
DOUBLE PRECISION :: omdelt(ndelmx)
DOUBLE PRECISION :: acoefs(nfcomx)
DOUBLE PRECISION :: delred,crosec
DOUBLE PRECISION :: chisqr
DOUBLE PRECISION :: fornow
INTEGER :: ispec
INTEGER :: ifitlo,ifithi,ir2fit,nr2fit

!C     OPTIONAL OUTPUT FOR PLOTTING
! INTEGER NCPLOFOUTPUT FOR PLOTTING
! CHARACTER*50 FNPLOFT FOR PLOTTING
! CHARACTER*2 CSPECOFT FOR PLOTTING


! BEGIN
! =====

! =============================================================================

! PRELIMINARIES
! -------------
WRITE(ncrept,*)'Viscosity:'

! MOLECULAR MASS
DO ispec = 1, nspec

  emomas(ispec) = wmolar(ispec)/avogno

END DO

! POLAR MOLECULE FLAG
DO ispec = 1, nspec

  fpolar(ispec) = .false.
  IF(dimomu(ispec) > dimtol)fpolar(ispec) = .true.

END DO

! NUMBER OF COEFFICIENTS FOR VISCOSITY
ncovis = 4

! =============================================================================

! RUN THROUGH ALL SPECIES
! -----------------------
DO ispec = 1, nspec

! INITIALISE THE VISCOSITY COEFFICIENTS
  DO icoeff = 1,ncovis
    viscco(icoeff,ispec) = zero
  END DO

! REPORT
  WRITE(ncrept,*)'species',ispec


! TEMPERATURE-DEPENDENT FACTORS
! -----------------------------

! CHECK FOR POLAR MOLECULE
  IF(fpolar(ispec))THEN

!   ---------------------------------------------------------------------------

!   POLAR MOLECULE
!   --------------

!   REDUCED DIPOLE MOMENT
    fornow = sigmad(ispec)
    fornow = epsokb(ispec)*boltzc*fornow*fornow*fornow
    delred = dimomu(ispec)
    delred = half*delred*delred/fornow

!   COLLISION INTEGRAL
!   COLLECT THE VALUES OF OMEGA(2,2)* AT NON-ZERO DIPOLE MOMENT
!   EVALUATE THE NON-REDUCED TEMPERATURE NON-ZERO DIPOLE MOMENT
    DO irtemp = 1, ntrd22

      DO idelta = 1, ndel22

        omdelt(idelta) = omeg22(irtemp,idelta)

      END DO

      omvals(irtemp) = cubint(delr22,omdelt,ndel22,delred)
      tmvals(irtemp) = tred22(irtemp)*epsokb(ispec)

    END DO

!   ---------------------------------------------------------------------------

  ELSE

!   ---------------------------------------------------------------------------

!   NON-POLAR MOLECULE
!   ------------------

!   COLLISION INTEGRAL
!   COLLECT THE OMEGA VALUES AT ZERO DIPOLE MOMENT
!   EVALUATE THE NON-REDUCED TEMPERATUREOLE MOMENT
    idelta = 1
    DO irtemp = 1, ntrd22

      omvals(irtemp) = omeg22(irtemp,idelta)
      tmvals(irtemp) = tred22(irtemp)*epsokb(ispec)

    END DO

!   ---------------------------------------------------------------------------

  END IF

! =============================================================================

! FIT TEMPERATURE-DEPENDENT DATA
! ------------------------------
! WITHIN THE REQUIRED RANGE OF (NON-REDUCED) TEMPERATURE

! LOW END
  ifitlo = 0
  irtemp = 0
  1000    CONTINUE
  irtemp = irtemp + 1
  IF(tmvals(irtemp) < tfitlo)THEN
    IF(irtemp < ntrd22)GO TO 1000
  ELSE
    ifitlo = irtemp - 1
  END IF
! END OF LOOP 1000
  ifitlo = MAX(ifitlo,1)

! HIGH END
  ifithi = ntrd22 + 1
  irtemp = ntrd22 + 1
  1010    CONTINUE
  irtemp = irtemp - 1
  IF(tmvals(irtemp) > tfithi)THEN
    IF(irtemp > 1)GO TO 1010
  ELSE
    ifithi = irtemp + 1
  END IF
! END OF LOOP 1010
  ifithi = MIN(ifithi,ntrd22)

! COLLECT THE VALUES TO FIT
  ir2fit = 0
  DO irtemp = ifitlo, ifithi
    ir2fit = ir2fit + 1
    tm2fit(ir2fit) = LOG(tmvals(irtemp)/trefgb)
    om2fit(ir2fit) = half*tm2fit(ir2fit) - LOG(omvals(irtemp))
  END DO
  nr2fit = ir2fit

! FIT THE POLYNOMIAL
  chisqr = zero
  CALL polfit(tm2fit,om2fit,nr2fit,nfitmx, acoefs,ncovis,nfcomx,chisqr)

!C       OPTIONAL OUTPUT FOR PLOTTING
!  NCPLOF = 7ONAL OUTPUT FOR PLOTTING
!  WRITE(CSPEC,'(I2.2)')ISPECPLOTTING
!  FNPLOF = 'visfit'//CSPEC//'.res'NG
!  OPEN(UNIT=NCPLOF,FILE=FNPLOF,FORM='FORMATTED')
!  DO IR2FIT = 1, NR2FIT=FNPLOF,FORM='FORMATTED')
!    WRITE(NCPLOF,'(2(1PE12.4))')EXP(TM2FIT(IR2FIT)),OM2FIT(IR2FIT)
!  ENDDOTE(NCPLOF,'(2(1PE12.4))')EXP(TM2FIT(IR2FIT)),OM2FIT(IR2FIT)
!  WRITE(NCPLOF,*)'(2(1PE12.4))')EXP(TM2FIT(IR2FIT)),OM2FIT(IR2FIT)
!  DO IR2FIT = 1, NR2FITE12.4))')EXP(TM2FIT(IR2FIT)),OM2FIT(IR2FIT)
!    FORNOW = ACOEFS(NCOVIS)4))')EXP(TM2FIT(IR2FIT)),OM2FIT(IR2FIT)
!    DO ICOEFF = NCOVIS-1,1,-1)')EXP(TM2FIT(IR2FIT)),OM2FIT(IR2FIT)
!      FORNOW = FORNOW*TM2FIT(IR2FIT) + ACOEFS(ICOEFF)M2FIT(IR2FIT)
!    ENDDONOW = FORNOW*TM2FIT(IR2FIT) + ACOEFS(ICOEFF)M2FIT(IR2FIT)
!    WRITE(NCPLOF,'(2(1PE12.4))')EXP(TM2FIT(IR2FIT)),FORNOW(IR2FIT)
!  ENDDOTE(NCPLOF,'(2(1PE12.4))')EXP(TM2FIT(IR2FIT)),FORNOW(IR2FIT)
!  CLOSE(NCPLOF)F,'(2(1PE12.4))')EXP(TM2FIT(IR2FIT)),FORNOW(IR2FIT)

! =============================================================================

! TEMPERATURE-INDEPENDENT FACTOR
! ------------------------------
  fornow = sigmad(ispec)
  crosec = pi*fornow*fornow
  fornow = pi*emomas(ispec)*boltzc*trefgb
  viscco(1,ispec) = vsfact*SQRT(fornow)/crosec

! =============================================================================

! COMPLETE THE POLYNOMIAL COEFFICIENTS FOR VISCOSITY
! --------------------------------------------------
  viscco(1,ispec) = LOG(viscco(1,ispec)) + acoefs(1)
  DO icoeff = 2,ncovis
    viscco(icoeff,ispec) = acoefs(icoeff)
  END DO

!C       OPTIONAL REPORT
!  DO IR2FIT = 1, NR2FIT
!    FORNOW = VISCCO(NCOVIS,ISPEC)
!    DO ICOEFF = NCOVIS-1,1,-1PEC)
!      FORNOW = FORNOW*TM2FIT(IR2FIT) + VISCCO(ICOEFF,ISPEC)
!    ENDDONOW = FORNOW*TM2FIT(IR2FIT) + VISCCO(ICOEFF,ISPEC)
! WRITE(NCREPT,'(2(1PE12.4))')EXP(TM2FIT(IR2FIT))*TREFGB,EXP(FORNOW)
!  ENDDONCREPT,'(2(1PE12.4))')EXP(TM2FIT(IR2FIT))*TREFGB,EXP(FORNOW)
!  WRITE(NCREPT,*)(1PE12.4))')EXP(TM2FIT(IR2FIT))*TREFGB,EXP(FORNOW)

! =============================================================================

END DO

! =============================================================================


RETURN
END SUBROUTINE visdat
