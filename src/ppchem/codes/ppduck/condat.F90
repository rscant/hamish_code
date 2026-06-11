SUBROUTINE condat

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! CONDAT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 06-OCT-2012:  CREATED

! DESCRIPTION
! -----------
! CREATES THE THERMAL CONDUCTIVITY DATA FOR PPDUCK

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
DOUBLE PRECISION :: fctran(ntrdmx),fcvrot(ntrdmx),fcvvib(ntrdmx)
DOUBLE PRECISION :: cvtotl(ntrdmx),cvrvib(ntrdmx)
DOUBLE PRECISION :: cvtran,cvrrot,cvrovt
DOUBLE PRECISION :: fmtran
DOUBLE PRECISION :: delred
DOUBLE PRECISION :: tredzd,zfnref,zfnred,zratio
DOUBLE PRECISION :: rratio,afactr,bfactr,aoverb
DOUBLE PRECISION :: chisqr
DOUBLE PRECISION :: zrotcf(4)
DOUBLE PRECISION :: fornow,tmlocl,visfit
DOUBLE PRECISION :: thrhlf,fivhlf,fivthd,twovpi
DOUBLE PRECISION :: dvfact
INTEGER :: icoeff,ncoeff,itint,irtemp
INTEGER :: ispec
INTEGER :: ifitlo,ifithi,ir2fit,nr2fit
CHARACTER (LEN=50) :: errstr

!! OPTIONAL OUTPUT FOR PLOTTING
! DOUBLE PRECISION :: tincrm
! INTEGER          :: ncplof
! CHARACTER*50     :: fnplof
! CHARACTER*2      :: cspec


! BEGIN
! =====

! =============================================================================

! PRELIMINARIES
! -------------
WRITE(ncrept,*)
WRITE(ncrept,*)'Thermal conductivity:'

! NUMBERS
thrhlf = 3.0D0/2.0D0
fivhlf = 5.0D0/2.0D0
fivthd = 5.0D0/3.0D0
twovpi = two/pi
dvfact = difact/vsfact

! ROTATIONAL RELAXATION COLLISION NUMBER TEMP FUNCTION COEFFICIENTS
zrotcf(4) = rootpi*rootpi*rootpi
zrotcf(3) = half*half*pi*pi + two
zrotcf(2) = half*zrotcf(4)
zrotcf(1) = one

! UNIVERSAL GAS CONSTANT
rguniv = avogno*boltzc

! CV TRANSLATIONAL
cvtran = thrhlf

! CV ROTATIONAL
cvrrot = one

! NUMBER OF COEFFICIENTS FOR CONDUCTIVITY
ncocon = 4

! =============================================================================

! RUN THROUGH ALL SPECIES
! -----------------------
DO ispec = 1, nspec

! =============================================================================

! REPORT
  WRITE(ncrept,*)'species',ispec

! INITIALISE THE CONDUCTIVITY COEFFICIENTS
! ----------------------------------------
  DO icoeff = 1,ncocon
    condco(icoeff,ispec) = zero
  END DO

! =============================================================================

! CHECK MOLECULAR GEOMETRY INDICATOR
! ----------------------------------
  IF(imgeom(ispec) == 0)THEN

!   ===========================================================================

!   MOLECULE IS MONATOMIC
!   ---------------------
    fmtran = fivhlf
    fornow = fmtran*cvtran*rguniv/wmolar(ispec)
    condco(1,ispec) = viscco(1,ispec) + LOG(fornow)
    DO icoeff = 2, MIN(ncocon,ncovis)
      condco(icoeff,ispec) = viscco(icoeff,ispec)
    END DO

!!   OPTIONAL OUTPUT FOR PLOTTING
!    ncplof = 7
!    WRITE(cspec,'(I2.2)')ispec
!    fnplof = 'confit'//cspec//'
!    OPEN(UNIT=ncplof,FILE=fnplof,FORM='FORMATTED')
!    tincrm = 1.0D2
!    nr2fit = 1 + NINT((tfithi-tfitlo)/tincrm)
!    tm2fit(1) = tfitlo
!    DO ir2fit = 2, nr2fit
!      tm2fit(ir2fit) = tm2fit(ir2fit-1) + tincrm
!      fornow = condco(ncocon,ispec)
!      DO icoeff = ncocon-1,1,-1
!        fornow = fornow*LOG(tm2fit(ir2fit)/trefgb)
! +             + condco(icoeff,ispec)
!      ENDDO
!      WRITE(ncplof,'(2(1PE12.4))')tm2fit(ir2fit)
!    ENDDO
!    CLOSE(ncplof)

!   ===========================================================================

  ELSE

!   ===========================================================================

!   MOLECULE IS NOT MONATOMIC
!   -------------------------

!   ---------------------------------------------------------------------------

!   ROTATIONAL RELAXATION COLLISION NUMBER
!   TEMPERATURE FUNCTION AT REFERENCE TEMPERATURE
    tredzd = SQRT(epsokb(ispec)/trefzd)
    zfnref = zrotcf(4)
    DO icoeff = 3,1,-1
      zfnref = zfnref*tredzd + zrotcf(icoeff)
    END DO

!   ---------------------------------------------------------------------------

!   TEMPERATURE-DEPENDENT FACTORS
!   -----------------------------

!   CHECK FOR POLAR MOLECULE
    IF(fpolar(ispec))THEN

!     -------------------------------------------------------------------------

!     POLAR MOLECULE
!     --------------

!     REDUCED DIPOLE MOMENT
      fornow = sigmad(ispec)
      fornow = epsokb(ispec)*boltzc*fornow*fornow*fornow
      delred = dimomu(ispec)
      delred = half*delred*delred/fornow

!     RATIO OF COLLISION INTEGRALS: OMEGA(2,2)*/OMEGA(1,1)* (= ASTAR)
!     COLLECT THE VALUES OF ASTAR AT NON-ZERO DIPOLE MOMENT
!     EVALUATE THE NON-REDUCED TEMPERATURE
      DO irtemp = 1, ntrdaa

        DO idelta = 1, ndelaa

          omdelt(idelta) = astar(irtemp,idelta)

        END DO

        omvals(irtemp) = cubint(delraa,omdelt,ndelaa,delred)
        tmvals(irtemp) = tredaa(irtemp)*epsokb(ispec)

      END DO

!     -------------------------------------------------------------------------

    ELSE

!     -------------------------------------------------------------------------

!     NON-POLAR MOLECULE
!     ------------------
!     RATIO OF COLLISION INTEGRALS: OMEGA(2,2)*/OMEGA(1,1)* (= ASTAR)
!     COLLECT THE VALUES OF ASTAR AT ZERO DIPOLE MOMENT
!     EVALUATE THE NON-REDUCED TEMPERATURE

      idelta = 1
      DO irtemp = 1, ntrdaa

        omvals(irtemp) = astar(irtemp,idelta)
        tmvals(irtemp) = tredaa(irtemp)*epsokb(ispec)

      END DO

!     -------------------------------------------------------------------------

    END IF

!   ===========================================================================

!   FIT THE TEMPERATURE-DEPENDENT DATA
!   ----------------------------------
!   WITHIN THE REQUIRED RANGE OF (NON-REDUCED) TEMPERATURE

!   LOW END
    ifitlo = 0
    irtemp = 0
    2000      CONTINUE
    irtemp = irtemp + 1
    IF(tmvals(irtemp) < tfitlo)THEN
      IF(irtemp < ntrdaa)GO TO 2000
    ELSE
      ifitlo = irtemp - 1
    END IF
!   END OF LOOP 2000
    ifitlo = MAX(ifitlo,1)

!   HIGH END
    ifithi = ntrdaa + 1
    irtemp = ntrdaa + 1
    2010      CONTINUE
    irtemp = irtemp - 1
    IF(tmvals(irtemp) > tfithi)THEN
      IF(irtemp > 1)GO TO 2010
    ELSE
      ifithi = irtemp + 1
    END IF
!   END OF LOOP 2010
    ifithi = MIN(ifithi,ntrdaa)

!   ===========================================================================

!   CV TOTAL
!   --------
    DO irtemp = ifitlo, ifithi

!     LOCATE TEMPERATURE WITHIN AN INTERVAL
      tmlocl = tmvals(irtemp)
      itint = 1
      1000        CONTINUE
      IF(tmlocl > tinthi(itint,ispec))THEN
        IF(itint < ntint(ispec))THEN
          itint = itint + 1
          GO TO 1000
        END IF
      END IF
!     END OF LOOP 1000

!     EVALUATE CV/R0 TOTAL
      ncoeff = ncofcp(itint,ispec)-2
      fornow = acofcp(ncoeff,itint,ispec)
      DO icoeff = ncoeff-1,1,-1
        fornow = fornow*tmlocl + acofcp(icoeff,itint,ispec)
      END DO
      cvtotl(irtemp) = fornow - one

    END DO

!   ===========================================================================

!   CHECK LINEARITY OF MOLECULE
!   ---------------------------
    IF(imgeom(ispec) == 1)THEN

!     -------------------------------------------------------------------------

!     MOLECULE IS LINEAR
!     ------------------
      cvrrot = one
      DO irtemp = ifitlo, ifithi
        cvrvib(irtemp) = cvtotl(irtemp) - fivhlf
      END DO

!     -------------------------------------------------------------------------

    ELSE IF(imgeom(ispec) == 2)THEN

!     -------------------------------------------------------------------------

!     MOLECULE IS NON-LINEAR
!     ----------------------
      cvrrot = thrhlf
      DO irtemp = ifitlo, ifithi
        cvrvib(irtemp) = cvtotl(irtemp) - three
      END DO

!     -------------------------------------------------------------------------

    ELSE

!     INCORRECT MOLECULAR GEOMETRY INDICATOR
      errstr = 'incorrect molecular geometry indicator'
      CALL erhand(errstr,iefatl)

    END IF

!   RATIO OF ROTATIONAL TO TRANSLATIONAL CV
    cvrovt = cvrrot/cvtran

!   ===========================================================================

!   WEIGHTING FACTORS
!   -----------------
    DO irtemp = ifitlo, ifithi

!     ROTATIONAL RELAXATION COLLISION NUMBER
!     TEMPERATURE FUNCTION AT REDUCED TEMPERATURE
      tredzd = SQRT(epsokb(ispec)/tmvals(irtemp))
      zfnred = zrotcf(4)
      DO icoeff = 3,1,-1
        zfnred = zfnred*tredzd + zrotcf(icoeff)
      END DO
      zratio = zedrot(ispec)*zfnref/zfnred

!     RATIO OF MASS DIFFUSIVITY TO VISCOSITY
      rratio = dvfact*two*omvals(irtemp)

!     FACTORS A AND B
      afactr = fivhlf - rratio
      bfactr = zratio + twovpi*(fivthd*cvrrot + rratio)
      aoverb = afactr/bfactr

!     WEIGHTING FACTORS
      fctran(irtemp) = fivhlf*(one - twovpi*cvrovt*aoverb)
      fcvrot(irtemp) = rratio*(one + twovpi*aoverb)
      fcvvib(irtemp) = rratio

    END DO

!   ===========================================================================

!   COLLECT THE VALUES TO FIT
!   -------------------------
    ir2fit = 0
    DO irtemp = ifitlo, ifithi

!     LOG OF TEMPERATURE
      ir2fit = ir2fit + 1
      tm2fit(ir2fit) = LOG(tmvals(irtemp)/trefgb)

!     VISCOSITY
      visfit = viscco(ncovis,ispec)
      DO icoeff = ncovis-1,1,-1
        visfit = visfit*tm2fit(ir2fit) + viscco(icoeff,ispec)
      END DO
      visfit = EXP(visfit)

!     CONDUCTIVITY
      fornow = fctran(irtemp)*cvtran + fcvrot(irtemp)*cvrrot  &
          + fcvvib(irtemp)*cvrvib(irtemp)
      fornow = fornow*visfit*rguniv/wmolar(ispec)
      om2fit(ir2fit) = LOG(fornow)

    END DO
    nr2fit = ir2fit

!   FIT THE POLYNOMIAL
    chisqr = zero
    CALL polfit(tm2fit,om2fit,nr2fit,nfitmx, acoefs,ncocon,nfcomx,chisqr)

!!   OPTIONAL OUTPUT FOR PLOTTING
!    ncplof = 7
!    WRITE(cspec,'(I2.2)')ispec
!    fnplof = 'confit'//cspec//'
!    OPEN(UNIT=ncplof,FILE=fnplof,FORM='FORMATTED')
!    DO ir2fit = 1, nr2fit
!    WRITE(ncplof,'(2(1PE12.4))')EXP(tm2fit(ir2fit)),om2fit(ir2fit)
!    ENDDO
!    WRITE(ncplof,*)
!    DO ir2fit = 1, nr2fiT
!      fornow = acoefs(ncocon)
!      DO icoeff = ncocon-1,1,-1
!        fornow = fornow*tm2fit(ir2fit) + acoefs(icoeff)
!      ENDDO
!      WRITE(ncplof,'(2(1PE12.4))')EXP(tm2fit(ir2fit)),fornow
!    ENDDO
!    CLOSE(ncplof)

!   ===========================================================================

!   COMPLETE THE POLYNOMIAL COEFFICIENTS FOR THERMAL CONDUCTIVITY
!   -------------------------------------------------------------
    DO icoeff = 1,ncocon
      condco(icoeff,ispec) = acoefs(icoeff)
    END DO

!   ===========================================================================

!!   OPTIONAL REPORT
!    DO ir2fit = 1, nr2fit
!      fornow = condco(ncocon,ispec)
!      DO icoeff = ncocon-1,1,-1
!        fornow = fornow*tm2fit(ir2fit) + condco(icoeff,ispec)
!      ENDDO
!      WRITE(ncrept,'(2(1PE12.4))')EXP(tm2fit(ir2fit))*trefgb,EXP(fornow)
!    ENDDO
!    WRITE(NCREPT,*)

!   ===========================================================================

  END IF
! CHECK MOLECULAR GEOMETRY INDICATOR

! =============================================================================

END DO

! =============================================================================

! OPTIONAL REPORT DIMENSIONLESS NUMBERS
! CALL nondim

! =============================================================================


RETURN
END SUBROUTINE condat
