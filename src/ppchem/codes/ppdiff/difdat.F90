SUBROUTINE difdat

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! DIFDAT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 06-OCT-2012:  CREATED

! DESCRIPTION
! -----------
! CREATES THE BINARY DIFFUSION COEFFICIENT DATA FOR PPDIFF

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
DOUBLE PRECISION :: sigred,eokred,delred,dimamu,dimbmu
DOUBLE PRECISION :: dimpmu,alphan,xifact
DOUBLE PRECISION :: redmas,crosec
DOUBLE PRECISION :: chisqr
DOUBLE PRECISION :: fornow
INTEGER :: ispec,jspec
INTEGER :: ipspec,inspec
INTEGER :: ifitlo,ifithi,ir2fit,nr2fit

!! OPTIONAL OUTPUT FOR PLOTTING
! INTEGER ncplof
! CHARACTER*50 fnplof
! CHARACTER*2 cspec1,cspec2


! BEGIN
! =====

! =============================================================================

! PRELIMINARIES
! -------------
WRITE(ncrept,*)
WRITE(ncrept,*)'Binary diffusion:'

! NUMBER OF COEFFICIENTS FOR DIFFUSIVITY
ncodif = 4

! INITIALISE DIFFUSIVITY COEFFICIENTS
DO jspec = 1, nspec
  DO ispec = 1, nspec

    DO icoeff = 1, ncodif
      diffco(icoeff,ispec,jspec) = zero
    END DO

  END DO
END DO

! =============================================================================

! RUN THROUGH ALL PAIRS OF SPECIES
! --------------------------------
DO jspec = 1, nspec
  DO ispec = 1, jspec

!   REPORT
    WRITE(ncrept,*)'species',ispec,jspec

!   ===========================================================================

!   REDUCED MOLECULAR MASS
    fornow = emomas(ispec) + emomas(jspec)
    redmas = emomas(ispec)*emomas(jspec)/fornow

!   REDUCED COLLISION CROSS-SECTION
    sigred = half*(sigmad(ispec) + sigmad(jspec))

!   REDUCED LENNARD-JONES POTENTIAL WELL DEPTH
    eokred = SQRT(epsokb(ispec)*epsokb(jspec))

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

!       COLLISION INTEGRAL
!       COLLECT THE VALUES OF OMEGA(1,1)* AT NON-ZERO DIPOLE MOMENT
!       EVALUATE THE NON-REDUCED TEMPERATURE
        DO irtemp = 1, ntrd11

          DO idelta = 1, ndel11

            omdelt(idelta) = omeg11(irtemp,idelta)

          END DO

          omvals(irtemp) = cubint(delr11,omdelt,ndel11,delred)
          tmvals(irtemp) = tred11(irtemp)*eokred

        END DO

!       -----------------------------------------------------------------------

      ELSE

!       -----------------------------------------------------------------------

!       NON-POLAR MOLECULES
!       -------------------

!       EVALUATE REDUCED DIPOLE MOMENT
        delred = zero

!       COLLISION INTEGRAL
!       COLLECT THE VALUES OF OMEGA(1,1)* AT ZERO DIPOLE MOMENT
!       EVALUATE THE NON-REDUCED TEMPERATURE
        idelta = 1
        DO irtemp = 1, ntrd11

          omvals(irtemp) = omeg11(irtemp,idelta)
          tmvals(irtemp) = tred11(irtemp)*eokred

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

!     COLLISION INTEGRAL
!     COLLECT THE VALUES OF OMEGA(1,1)* AT ZERO DIPOLE MOMENT
!     EVALUATE THE NON-REDUCED TEMPERATURE
      idelta = 1
      DO irtemp = 1, ntrd11

        omvals(irtemp) = omeg11(irtemp,idelta)
        tmvals(irtemp) = tred11(irtemp)*eokred

      END DO

!     -------------------------------------------------------------------------

    END IF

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
      IF(irtemp < ntrd11)GO TO 1000
    ELSE
      ifitlo = irtemp - 1
    END IF
!   END OF LOOP 1000
    ifitlo = MAX(ifitlo,1)

!   HIGH END
    ifithi = ntrd11 + 1
    irtemp = ntrd11 + 1
    1010      CONTINUE
    irtemp = irtemp - 1
    IF(tmvals(irtemp) > tfithi)THEN
      IF(irtemp > 1)GO TO 1010
    ELSE
      ifithi = irtemp + 1
    END IF
!   END OF LOOP 1010
    ifithi = MIN(ifithi,ntrd11)

!   COLLECT THE VALUES TO FIT
    ir2fit = 0
    DO irtemp = ifitlo, ifithi
      ir2fit = ir2fit + 1
      tm2fit(ir2fit) = LOG(tmvals(irtemp)/trefgb)
      om2fit(ir2fit) = three*half*tm2fit(ir2fit) - LOG(omvals(irtemp))
    END DO
    nr2fit = ir2fit

!   FIT THE POLYNOMIAL
    chisqr = zero
    CALL polfit(tm2fit,om2fit,nr2fit,nfitmx, acoefs,ncodif,nfcomx,chisqr)

!!   OPTIONAL OUTPUT FOR PLOTTING
!    ncplof = 7
!    WRITE(cspec1,'(I2.2)')ispec
!    WRITE(cspec2,'(I2.2)')jspec
!    fnplof = 'diffit'//cspec1//cspec2//'
!    OPEN(UNIT=ncplof,FILE=fnplof,FORM='FORMATTED')
!    DO ir2fit = 1, nr2fit
!      WRITE(ncplof,'(2(1PE12.4))')EXP(tm2fit(ir2fit)),om2fit(ir2fit)
!    ENDDO
!    WRITE(ncplof,*)
!    DO ir2fit = 1, nr2fit
!      fornow = acoefs(ncodif))
!      DO icoeff = ncodif-1,1,-1
!        fornow = fornow*tm2fit(ir2fit) + acoefs(icoeff)t(ir2fit)
!      ENDDO
!      WRITE(ncplof,'(2(1PE12.4))')EXP(tm2fit(ir2fit)),fornow
!    enddo
!    CLOSE(ncplof)

!   ===========================================================================

!   TEMPERATURE-INDEPENDENT FACTOR
!   ------------------------------
    crosec = pi*sigred*sigred
    fornow = boltzc*trefgb
    fornow = twopi*fornow*fornow*fornow/redmas
    diffco(1,ispec,jspec) = difact*SQRT(fornow)/(prefgb*crosec)

!   ===========================================================================

!   COMPLETE THE COEFFICIENTS FOR THE BINARY DIFFUSION COEFFICIENTS
    diffco(1,ispec,jspec) = LOG(diffco(1,ispec,jspec)) + acoefs(1)
    DO icoeff = 2,ncodif
      diffco(icoeff,ispec,jspec) = acoefs(icoeff)
    END DO

!!   OPTIONAL REPORT
!    DO ir2fit = 1, nr2fit
!      fornow = diffco(ncodif,ispec,jspec)
!      DO icoeff = ncodif-1,1,-1
!        fornow = fornow*tm2fit(ir2fit) + diffco(icoeff,ispec,jspec)
!      ENDDO
!      WRITE(ncrept,'(2(1PE12.4))')EXP(tm2fit(ir2fit))*trefgb,EXP(fornow)
!    ENDDO
!    WRITE(ncrept,*)

!   ===========================================================================

  END DO
END DO

! =============================================================================


RETURN
END SUBROUTINE difdat
