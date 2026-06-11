SUBROUTINE tdrdat

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! TDRDAT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 02-DEC-2012:  CREATED
! 18-MAY-2023:  RSC BUG FIX REDUCED MASS

! DESCRIPTION
! -----------
! CREATES THE THERMAL DIFFUSION RATIO COEFFICIENT DATA FOR PPDIFF

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_diffin
use com_ppdcom
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION :: five,six,twelve,ffteen,sxteen,fftyfv
PARAMETER(five = 5.0D0, six = 6.0D0, twelve = 1.2D1)
PARAMETER(ffteen = 1.5D1, sxteen = 1.6D1, fftyfv = 5.5D1)


! EXTERNAL FUNCTION
! =================
DOUBLE PRECISION :: cubint
EXTERNAL cubint


! LOCAL DATA
! ==========
DOUBLE PRECISION :: tmvals(ntrdmx)
DOUBLE PRECISION :: tmtmaa(ntrdmx),omtmaa(ntrdmx)
DOUBLE PRECISION :: tmtmbb(ntrdmx),omtmbb(ntrdmx)
DOUBLE PRECISION :: tmtmcc(ntrdmx),omtmcc(ntrdmx)
DOUBLE PRECISION :: omvr22(ntrdmx),omvr12(ntrdmx),omvr13(ntrdmx)
DOUBLE PRECISION :: aastar(ntrdmx),bbstar(ntrdmx),ccstar(ntrdmx)
DOUBLE PRECISION :: tm2fit(ntrdmx),om2fit(ntrdmx)
DOUBLE PRECISION :: omdelt(ndelmx)
DOUBLE PRECISION :: acoefs(nfcomx)
DOUBLE PRECISION :: eokred,delred,dimamu,dimbmu
DOUBLE PRECISION :: dimpmu,alphan,xifact,sigred
DOUBLE PRECISION :: redmas
DOUBLE PRECISION :: chisqr
DOUBLE PRECISION :: fornow,thetar
DOUBLE PRECISION :: thrd,qrtr
INTEGER :: ispec,jspec
INTEGER :: ipspec,inspec
INTEGER :: ifitlo,ifithi,ir2fit,nr2fit
INTEGER :: ntrdcr

!C     OPTIONAL OUTPUT FOR PLOTTING
! INTEGER NCPLOFOUTPUT FOR PLOTTING
! CHARACTER*50 FNPLOFT FOR PLOTTING
! CHARACTER*2 CSPEC1,CSPEC2PLOTTING


! BEGIN
! =====

! =============================================================================

! PRELIMINARIES
! -------------
WRITE(ncrept,*)
WRITE(ncrept,*)'Thermal diffusion ratio:'

! NUMBERS
thrd = one/three
qrtr = half*half

! NUMBER OF COEFFICIENTS FOR THERMAL DIFFUSION RATIO
ncotdr = 4

! INITIALISE THERMAL DIFFUSION RATIO COEFFICIENTS
DO jspec = 1, nspec
  DO ispec = 1, nspec

    DO icoeff = 1, ncotdr
      tdrcco(icoeff,ispec,jspec) = zero
    END DO

  END DO
END DO

! =============================================================================

! RUN THROUGH ALL PAIRS OF SPECIES
! --------------------------------
DO jspec = 1, nspec
  DO ispec = 1, jspec-1

!   REPORT
    WRITE(ncrept,*)'species',ispec,jspec

!   ===========================================================================

!   REDUCED MOLAR MASS
    redmas = wmolar(jspec) - wmolar(ispec)
    fornow = wmolar(jspec) + wmolar(ispec)
    redmas = redmas/fornow

!   REDUCED LENNARD-JONES POTENTIAL WELL DEPTH
    eokred = SQRT(epsokb(ispec)*epsokb(jspec))

!   MODIFIED REDUCED COLLISION CROSS-SECTION
    sigred = zero

!   ===========================================================================

!   TEMPERATURE-DEPENDENT FACTORS
!   -----------------------------

!   CHECK COLLISION POLARITY
    IF(fpolar(ispec).EQV.fpolar(jspec))THEN

!     -------------------------------------------------------------------------

!     POLAR:POLAR OR NON-POLAR:NON-POLAR COLLISION
!     --------------------------------------------

!     CHECK FOR POLAR MOLECULE(S)
      IF(fpolar(ispec))THEN

!       -----------------------------------------------------------------------

!       POLAR MOLECULES
!       ---------------

!       EVALUATE REDUCED DIPOLE MOMENTS
        fornow = sigmad(ispec)
        fornow = epsokb(ispec)*boltzc*fornow*fornow*fornow
        dimamu = dimomu(ispec)
        dimamu = dimamu/SQRT(fornow)
        fornow = sigmad(jspec)
        fornow = epsokb(jspec)*boltzc*fornow*fornow*fornow
        dimbmu = dimomu(jspec)
        dimbmu = dimbmu/SQRT(fornow)
        delred = half*dimamu*dimbmu

!       RATIOS OF COLLISION INTEGRALS
!       OMEGA(2,2)*/OMEGA(1,1)* = ASTAR
!       OMEGA(1,2)*/OMEGA(1,1)* = CSTAR
!       OMEGA(1,3)*/OMEGA(1,1)* = (5*CSTAR-BSTAR)/4
!       COLLECT THE VALUES AT NON-ZERO DIPOLE MOMENT
!       EVALUATE THE NON-REDUCED TEMPERATURES MOMENT

!       ASTAR
        DO irtemp = 1, ntrdaa

          DO idelta = 1, ndelaa

            omdelt(idelta) = astar(irtemp,idelta)

          END DO

          omtmaa(irtemp) = cubint(delraa,omdelt,ndelaa,delred)
          tmtmaa(irtemp) = tredaa(irtemp)*eokred

        END DO

!       BSTAR
        DO irtemp = 1, ntrdbb

          DO idelta = 1, ndelbb

            omdelt(idelta) = bstar(irtemp,idelta)

          END DO

          omtmbb(irtemp) = cubint(delrbb,omdelt,ndelbb,delred)
          tmtmbb(irtemp) = tredbb(irtemp)*eokred

        END DO

!       CSTAR
        DO irtemp = 1, ntrdcc

          DO idelta = 1, ndelcc

            omdelt(idelta) = cstar(irtemp,idelta)

          END DO

          omtmcc(irtemp) = cubint(delrcc,omdelt,ndelcc,delred)
          tmtmcc(irtemp) = tredcc(irtemp)*eokred

        END DO

!       -----------------------------------------------------------------------

      ELSE

!       -----------------------------------------------------------------------

!       NON-POLAR MOLECULES
!       -------------------

!       EVALUATE REDUCED DIPOLE MOMENT
        delred = zero

!       RATIOS OF COLLISION INTEGRALS
!       OMEGA(2,2)*/OMEGA(1,1)* = ASTAR
!       OMEGA(1,2)*/OMEGA(1,1)* = CSTAR
!       OMEGA(1,3)*/OMEGA(1,1)* = (5*CSTAR-BSTAR)/4
!       COLLECT THE VALUES AT ZERO DIPOLE MOMENT)/4
!       EVALUATE THE NON-REDUCED TEMPERATURESENT)/4
        idelta = 1

!       ASTAR
        DO irtemp = 1, ntrdaa

          omtmaa(irtemp) = astar(irtemp,idelta)
          tmtmaa(irtemp) = tredaa(irtemp)*eokred

        END DO

!       BSTAR
        DO irtemp = 1, ntrdbb

          omtmbb(irtemp) = bstar(irtemp,idelta)
          tmtmbb(irtemp) = tredbb(irtemp)*eokred

        END DO

!       CSTAR
        DO irtemp = 1, ntrdcc

          omtmcc(irtemp) = cstar(irtemp,idelta)
          tmtmcc(irtemp) = tredcc(irtemp)*eokred

        END DO

!       -----------------------------------------------------------------------

      END IF

!     -------------------------------------------------------------------------

    ELSE

!     -------------------------------------------------------------------------

!     POLAR:NON-POLAR COLLISION
!     -------------------------

!     CHECK WHICH MOLECULE IS POLAR
      ipspec = ispec
      inspec = jspec
      IF(fpolar(jspec))THEN
        ipspec = jspec
        inspec = ispec
      END IF

!     REDUCED POLARISABILITY
      fornow = sigmad(inspec)
      fornow = fornow*fornow*fornow
      alphan = polalf(inspec)/fornow

!     REDUCED DIPOLE MOMENT
      fornow = sigmad(ipspec)
      fornow = epsokb(ipspec)*boltzc*fornow*fornow*fornow
      dimpmu = dimomu(ipspec)
      dimpmu = dimpmu/SQRT(fornow)

!     XI FACTOR
      fornow = epsokb(ipspec)/epsokb(inspec)
      xifact = one + half*half*alphan*dimpmu*SQRT(fornow)

!     MODIFIED REDUCED COLLISION CROSS-SECTION
      sigred = sigred*EXP(-6.0D0*LOG(xifact))

!     MODIFIED REDUCED LENNARD-JONES POTENTIAL WELL DEPTH
      eokred = eokred*xifact*xifact

!     EVALUATE REDUCED DIPOLE MOMENT
      delred = zero

!     RATIOS OF COLLISION INTEGRALS
!     OMEGA(2,2)*/OMEGA(1,1)* = ASTAR
!     OMEGA(1,2)*/OMEGA(1,1)* = CSTAR
!     OMEGA(1,3)*/OMEGA(1,1)* = (5*CSTAR-BSTAR)/4
!     COLLECT THE VALUES AT ZERO DIPOLE MOMENT)/4
!     EVALUATE THE NON-REDUCED TEMPERATURESENT)/4
      idelta = 1

!     ASTAR
      DO irtemp = 1, ntrdaa

        omtmaa(irtemp) = astar(irtemp,idelta)
        tmtmaa(irtemp) = tredaa(irtemp)*eokred

      END DO

!     BSTAR
      DO irtemp = 1, ntrdbb

        omtmbb(irtemp) = bstar(irtemp,idelta)
        tmtmbb(irtemp) = tredbb(irtemp)*eokred

      END DO

!     CSTAR
      DO irtemp = 1, ntrdcc

        omtmcc(irtemp) = cstar(irtemp,idelta)
        tmtmcc(irtemp) = tredcc(irtemp)*eokred

      END DO

!     -------------------------------------------------------------------------

    END IF

!   ===========================================================================

!   STANDARDISE THE TEMPERATURE BASIS FOR ALL THE COLLISION INTEGRALS
!   -----------------------------------------------------------------
!   USING TEMPERATURE VALUES FOR ASTAR AS THE BASIS
    ntrdcr = ntrdaa

!   OMEGA(2,2)*/OMEGA(1,1)* = ASTAR
    DO irtemp = 1, ntrdcr

      tmvals(irtemp) = tmtmaa(irtemp)
      omvr22(irtemp) = omtmaa(irtemp)

    END DO

!   OMEGA(1,2)*/OMEGA(1,1)* = CSTAR
    DO irtemp = 1, ntrdcr

      omvr12(irtemp) = cubint(tmtmcc,omtmcc,ntrdcc,tmvals(irtemp))

    END DO

!   OMEGA(1,3)*/OMEGA(1,1)* = (5*CSTAR-BSTAR)/4
    DO irtemp = 1, ntrdcr

      omvr13(irtemp) = cubint(tmtmbb,omtmbb,ntrdbb,tmvals(irtemp))
      omvr13(irtemp) = qrtr*(five*omvr12(irtemp) - omvr13(irtemp))

    END DO

!   LINEAR COMBINATIONS OF COLLISION INTEGRALS
!   AASTAR(ALPHA,BETA),BBSTAR(ALPHA,BETA),CCSTAR(ALPHA,BETA)
!   NOT TO BE CONFUSED WITH ASTAR,BSTAR,CSTARTAR(ALPHA,BETA)
    DO irtemp = 1, ntrdcr

      aastar(irtemp) = half*omvr22(irtemp)
      bbstar(irtemp) = thrd*(five*omvr12(irtemp) - omvr13(irtemp))
      ccstar(irtemp) = thrd*omvr12(irtemp)

    END DO

!   ===========================================================================

!   FIT TEMPERATURE-DEPENDENT DATA
!   ------------------------------
!   WITHIN THE REQUIRED RANGE OF (NON-REDUCED) TEMPERATURE

!   LOW END
    ifitlo = 0
    irtemp = 0
    1000      CONTINUE
    irtemp = irtemp + 1
    IF(tmvals(irtemp) < tfitlo)THEN
      IF(irtemp < ntrdcr)GO TO 1000
    ELSE
      ifitlo = irtemp - 1
    END IF
!   END OF LOOP 1000
    ifitlo = MAX(ifitlo,1)

!   HIGH END
    ifithi = ntrdcr + 1
    irtemp = ntrdcr + 1
    1010      CONTINUE
    irtemp = irtemp - 1
    IF(tmvals(irtemp) > tfithi)THEN
      IF(irtemp > 1)GO TO 1010
    ELSE
      ifithi = irtemp + 1
    END IF
!   END OF LOOP 1010
    ifithi = MIN(ifithi,ntrdcr)

!   COLLECT THE VALUES TO FIT
    ir2fit = 0
    DO irtemp = ifitlo, ifithi
      ir2fit = ir2fit + 1
      tm2fit(ir2fit) = tmvals(irtemp)/trefgb
      thetar = two*aastar(irtemp) + five
      thetar = thetar*(six*ccstar(irtemp) - five)
      fornow = sxteen*aastar(irtemp)-twelve*bbstar(irtemp)+fftyfv
      fornow = fornow*aastar(irtemp)
      om2fit(ir2fit) = half*ffteen*thetar*redmas/fornow
    END DO
    nr2fit = ir2fit

!   FIT THE POLYNOMIAL
    chisqr = zero
    CALL polfit(tm2fit,om2fit,nr2fit,nfitmx, acoefs,ncotdr,nfcomx,chisqr)

!C         OPTIONAL OUTPUT FOR PLOTTING
!    NCPLOF = 7ONAL OUTPUT FOR PLOTTING
!    WRITE(CSPEC1,'(I2.2)')ISPECLOTTING
!    WRITE(CSPEC2,'(I2.2)')JSPECLOTTING
!    FNPLOF = 'tdrfit'//CSPEC1//CSPEC2//'.res'
!    OPEN(UNIT=NCPLOF,FILE=FNPLOF,FORM='FORMATTED')
!    DO IR2FIT = 1, NR2FIT=FNPLOF,FORM='FORMATTED')
!  WRITE(NCPLOF,'(2(1PE12.4))')TM2FIT(IR2FIT)*TREFGB,OM2FIT(IR2FIT)
!    ENDDOCPLOF,'(2(1PE12.4))')TM2FIT(IR2FIT)*TREFGB,OM2FIT(IR2FIT)
!    WRITE(NCPLOF,*)1PE12.4))')TM2FIT(IR2FIT)*TREFGB,OM2FIT(IR2FIT)
!    DO IR2FIT = 1, NR2FIT4))')TM2FIT(IR2FIT)*TREFGB,OM2FIT(IR2FIT)
!      FORNOW = ACOEFS(NCOTDR))TM2FIT(IR2FIT)*TREFGB,OM2FIT(IR2FIT)
!      DO ICOEFF = NCOTDR-1,1,-1M2FIT(IR2FIT)*TREFGB,OM2FIT(IR2FIT)
!        FORNOW = FORNOW*TM2FIT(IR2FIT) + ACOEFS(ICOEFF)FIT(IR2FIT)
!      ENDDONOW = FORNOW*TM2FIT(IR2FIT) + ACOEFS(ICOEFF)FIT(IR2FIT)
!      WRITE(NCPLOF,'(2(1PE12.4))')TM2FIT(IR2FIT)*TREFGB,FORNOWFIT)
!    ENDDOTE(NCPLOF,'(2(1PE12.4))')TM2FIT(IR2FIT)*TREFGB,FORNOWFIT)
!    CLOSE(NCPLOF)F,'(2(1PE12.4))')TM2FIT(IR2FIT)*TREFGB,FORNOWFIT)

!   ===========================================================================

!   COMPLETE THE COEFFICIENTS FOR THE THERMAL DIFFUSION RATIO
    DO icoeff = 1,ncotdr
      tdrcco(icoeff,ispec,jspec) = acoefs(icoeff)
    END DO

!C         OPTIONAL REPORT
!    DO IR2FIT = 1, NR2FIT
!      FORNOW = TDRCCO(NCOTDR,ISPEC,JSPEC)
!      DO ICOEFF = NCOTDR-1,1,-1PEC,JSPEC)
!    FORNOW = FORNOW*TM2FIT(IR2FIT) + TDRCCO(ICOEFF,ISPEC,JSPEC)
!      ENDDO= FORNOW*TM2FIT(IR2FIT) + TDRCCO(ICOEFF,ISPEC,JSPEC)
!      WRITE(NCREPT,'(2(1PE12.4))')TM2FIT(IR2FIT)*TREFGB,FORNOW)
!    ENDDOTE(NCREPT,'(2(1PE12.4))')TM2FIT(IR2FIT)*TREFGB,FORNOW)
!    WRITE(NCREPT,*)'(2(1PE12.4))')TM2FIT(IR2FIT)*TREFGB,FORNOW)

!   ===========================================================================

  END DO
END DO

! =============================================================================


RETURN
END SUBROUTINE tdrdat
