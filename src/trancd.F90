SUBROUTINE trancd(tlocal,plocal,dlocal,cplocl,wmlocl,ylocal,  &
                  tdlocl,pdlocl,ddlocl,ydlocl,  &
                  vslocl,tclocl,dmlocl,thlocl,  &
                  vsgrad,tcgrad,dmgrad,tdgrad)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! TRANCD
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 19-MAR-2021:  CREATED
! 25-MAY-2023:  RSC BUG FIX THERMAL DIFFUSION RATIO
! 21-JUN-2023:  RSC BUG FIX MOLE FRACTION DERIVATIVE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES GRADIENTS OF
! LOCAL VISCOSITY, THERMAL CONDUCTIVITY AND MASS DIFFUSIVITY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)  :: tlocal
DOUBLE PRECISION, INTENT(IN)  :: plocal
DOUBLE PRECISION, INTENT(IN)  :: dlocal
DOUBLE PRECISION, INTENT(IN)  :: cplocl
DOUBLE PRECISION, INTENT(IN)  :: wmlocl
DOUBLE PRECISION, INTENT(IN)  :: ylocal(nspcmx)
DOUBLE PRECISION, INTENT(IN)  :: tdlocl(ncmpmx)
DOUBLE PRECISION, INTENT(IN)  :: pdlocl(ncmpmx)
DOUBLE PRECISION, INTENT(IN)  :: ddlocl(ncmpmx)
DOUBLE PRECISION, INTENT(IN)  :: ydlocl(nspcmx,ncmpmx)
DOUBLE PRECISION, INTENT(OUT) :: vslocl
DOUBLE PRECISION, INTENT(OUT) :: tclocl
DOUBLE PRECISION, INTENT(OUT) :: dmlocl(nspcmx)
DOUBLE PRECISION, INTENT(OUT) :: thlocl(nspcmx)
DOUBLE PRECISION, INTENT(OUT) :: vsgrad(ncmpmx)
DOUBLE PRECISION, INTENT(OUT) :: tcgrad(ncmpmx)
DOUBLE PRECISION, INTENT(OUT) :: dmgrad(nspcmx,ncmpmx)
DOUBLE PRECISION, INTENT(OUT) :: tdgrad(nspcmx,ncmpmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: dmspec(nspcmx,nspcmx)
DOUBLE PRECISION :: dmtdrv(nspcmx,nspcmx)
DOUBLE PRECISION :: tdspec(nspcmx,nspcmx)
DOUBLE PRECISION :: xmolyr(nspcmx,nspcmx)
DOUBLE PRECISION :: phisav(nspcmx,nspcmx)
DOUBLE PRECISION :: vsspec(nspcmx),vstdrv(nspcmx)
DOUBLE PRECISION :: tcspec(nspcmx),ovtcsp(nspcmx),tctdrv(nspcmx)
DOUBLE PRECISION :: xmolfr(nspcmx)
DOUBLE PRECISION :: phisxv(nspcmx)
DOUBLE PRECISION :: thcocp,thcocd,cpdloc
DOUBLE PRECISION :: tratio,tratsq,ovtdgb,pratio,dm2fac,dm3fac
DOUBLE PRECISION :: vstrm1,vstrm2,vstloc,vssrat,phisum,phidsm,phidrv
DOUBLE PRECISION :: tcsum1,tcsum2,tcsum3,tcsum4,tctloc
DOUBLE PRECISION :: dmdloc,dmtloc,ovdsum
DOUBLE PRECISION :: tdrsum,tdrdrv,tdtloc
DOUBLE PRECISION :: fornow,fordrv,rdspec
INTEGER :: jspec,kspec,lspec,jjspc,jcoeff


! BEGIN
! =====

! =============================================================================

! EVALUATE GRADIENTS OF
! MIXTURE VISCOSITY, THERMAL CONDUCTIVITY AND MASS DIFFUSIVITY

! MIXTURE AVERAGED TRANSPORT GLOBAL SWITCH
IF(flmavt)THEN

! =============================================================================

! MIXTURE AVERAGED TRANSPORT
! --------------------------

! PRESSURE AND TEMPERATURE RATIOS
  pratio = pdifgb/pdifgb
  tratio = tdifgb/tlocal
  ovtdgb = one/tdifgb
  tratsq = tratio*tratio
  dm2fac = tratsq*ovtdgb
  dm3fac = two*tratio

! MOLE FRACTIONS
  DO jspec = 1, nspec
    xmolfr(jspec) = ylocal(jspec)*wmlocl*ovwmol(jspec)
  END DO
! AND MOLE FRACTION DERIVATIVE WRT SPECIES MASS FRACTION
! RSC 21-JUN-2023
  DO kspec = 1, nspec
    DO jspec = 1, nspec
      rdspec = zero
      IF(jspec == kspec)rdspec = one
      fornow = rdspec - wmlocl*ovwmol(kspec)*ylocal(jspec)
      xmolyr(jspec,kspec) = fornow*wmlocl*ovwmol(jspec)
    END DO
  END DO

! -----------------------------------------------------------------------------

! MIXTURE VISCOSITY
! -----------------
! SPECIES VISCOSITY AND DERIVATIVE WRT TEMPERATURE
  DO jspec = 1, nspec
    fornow = viscco(ncovis,jspec)
    fordrv = REAL(ncovm1)*fornow
    DO jcoeff = ncovm1,2,-1
      fornow = viscco(jcoeff,jspec) + fornow*tratio
      fordrv = REAL(jcoeff-1)*viscco(jcoeff,jspec) + fordrv*tratio
    END DO
    vsspec(jspec) = viscco(1,jspec) + fornow*tratio
    vstdrv(jspec) = fordrv*ovtdgb
  END DO

! MIXTURE VISCOSITY DERIVATIVE WRT TEMPERATURE
  vslocl = zero
  vstloc = zero
  DO jspec = 1, nspec
    phisum = zero
    phidsm = zero
    DO kspec = 1, nspec
      vssrat = SQRT(vsspec(jspec)/vsspec(kspec))
      vstrm1 = one + vssrat*wilko2(kspec,jspec)
      vstrm2 = vstrm1*vstrm1*wilko1(kspec,jspec)
      phisum = phisum + xmolfr(kspec)*vstrm2
      phidrv = wilko1(kspec,jspec)*vstrm1*wilko2(kspec,jspec)
      phidrv = phidrv*vssrat*(vstdrv(kspec)/vsspec(kspec)  &
          - vstdrv(jspec)/vsspec(jspec))
      phidsm = phidsm + phidrv
      phisav(kspec,jspec) = vstrm2
    END DO
    phisum = one/phisum
    vstrm1 = xmolfr(jspec)*phisum
    vslocl = vslocl + vstrm1*vsspec(jspec)
    vstloc = vstloc + vstrm1*(vstdrv(jspec) - vsspec(jspec)*phisum*phidsm)
    phisxv(jspec) = phisum
  END DO
  vsgrad(1) = vstloc*tdlocl(1)
  vsgrad(2) = vstloc*tdlocl(2)
  vsgrad(3) = vstloc*tdlocl(3)

! MIXTURE VISCOSITY DERIVATIVE WRT SPECIES MASS FRACTION
  DO lspec = 1, nspec
    vstloc = zero
    DO jspec = 1, nspec
      phidsm = zero
      DO kspec = 1, nspec
        phidsm = phidsm + xmolyr(kspec,lspec)*phisav(kspec,jspec)
      END DO
      vstloc = vstloc + vsspec(jspec)*phisxv(jspec)*(xmolyr(jspec,lspec)  &
          - xmolfr(jspec)*phisxv(jspec)*phidsm)
    END DO
    vsgrad(1) = vsgrad(1) + vstloc*ydlocl(lspec,1)
    vsgrad(2) = vsgrad(2) + vstloc*ydlocl(lspec,2)
    vsgrad(3) = vsgrad(3) + vstloc*ydlocl(lspec,3)
  END DO

! -----------------------------------------------------------------------------

! MIXTURE THERMAL CONDUCTIVITY
! ----------------------------
! SPECIES THERMAL CONDUCTIVITY AND DERIVATIVE WRT TEMPERATURE
  tcsum1 = zero
  tcsum2 = zero
  tcsum3 = zero
  tcsum4 = zero
  DO jspec = 1, nspec
    fornow = condco(ncocon,jspec)
    fordrv = REAL(ncocm1)*fornow
    DO jcoeff = ncocm1,2,-1
      fornow = condco(jcoeff,jspec) + fornow*tratio
      fordrv = REAL(jcoeff-1)*condco(jcoeff,jspec) + fordrv*tratio
    END DO
    tcspec(jspec) = condco(1,jspec) + fornow*tratio
    tctdrv(jspec) = fordrv*ovtdgb
    ovtcsp(jspec) = one/tcspec(jspec)
    fornow = xmolfr(jspec)*ovtcsp(jspec)
    tcsum1 = tcsum1 + xmolfr(jspec)*tcspec(jspec)
    tcsum2 = tcsum2 + fornow
    tcsum3 = tcsum3 + xmolfr(jspec)*tctdrv(jspec)
    tcsum4 = tcsum4 + fornow*ovtcsp(jspec)*tctdrv(jspec)
  END DO

! MIXTURE THERMAL CONDUCTIVITY AND DERIVATIVE WRT TEMPERATURE
  tcsum2 = one/tcsum2
  tclocl = half*(tcsum1 + tcsum2)
  tcsum2 = tcsum2*tcsum2
  tctloc = half*(tcsum3 + tcsum4*tcsum2)
  tcgrad(1) = tctloc*tdlocl(1)
  tcgrad(2) = tctloc*tdlocl(2)
  tcgrad(3) = tctloc*tdlocl(3)

! MIXTURE THERMAL CONDUCTIVITY DERIVATIVE WRT SPECIES MASS FRACTION
  DO lspec = 1, nspec
    tctloc = zero
    DO jspec = 1, nspec
      tctloc = tctloc + xmolyr(jspec,lspec)*(tcspec(jspec)  &
          - tcsum2*ovtcsp(jspec))
    END DO
    tcgrad(1) = tcgrad(1) + tctloc*ydlocl(lspec,1)
    tcgrad(2) = tcgrad(2) + tctloc*ydlocl(lspec,2)
    tcgrad(3) = tcgrad(3) + tctloc*ydlocl(lspec,3)
  END DO

! -----------------------------------------------------------------------------

! SPECIES DIFFUSION COEFFICIENTS
! ------------------------------
! SPECIES (RECIPROCAL) BINARY DIFFUSION COEFFICIENTS
! AND DERIVATIVE WRT TEMPERATURE
  DO jspec = 1, nspec
    DO kspec = 1, jspec
      fornow = diffco(ncodif,kspec,jspec)
      fordrv = REAL(ncodm1)*diffco(ncodif,kspec,jspec)
      DO jcoeff = ncodm1,2,-1
        fornow = diffco(jcoeff,kspec,jspec) + fornow*tratio
        fordrv = REAL(jcoeff-1)*diffco(jcoeff,kspec,jspec) + fordrv*tratio
      END DO
      fornow = diffco(1,kspec,jspec) + fornow*tratio
      dmspec(kspec,jspec) = tratsq*fornow
      dmtdrv(kspec,jspec) = dm2fac*(fordrv - dm3fac*dmspec(kspec,jspec))
    END DO
  END DO
  DO jspec = 1, nspec
    DO kspec = jspec+1, nspec
      dmspec(kspec,jspec) = dmspec(jspec,kspec)
      dmtdrv(kspec,jspec) = dmtdrv(jspec,kspec)
    END DO
  END DO

! SPECIES DIFFUSION COEFFICIENTS AND DERIVATIVE WRT DENSITY
  DO jspec = 1, nspec
    fornow = zero
    DO kspec = 1, jspec-1
      fornow = fornow + xmolfr(kspec)*dmspec(kspec,jspec)
      fordrv = fordrv + xmolfr(kspec)*dmtdrv(kspec,jspec)
    END DO
    DO kspec = jspec+1, nspec
      fornow = fornow + xmolfr(kspec)*dmspec(kspec,jspec)
      fordrv = fordrv + xmolfr(kspec)*dmtdrv(kspec,jspec)
    END DO
    ovdsum = one/fornow
    dmdloc = pratio*(one - ylocal(jspec))*ovdsum
    dmlocl(jspec) = dlocal*dmdloc
    dmgrad(jspec,1) = dmdloc*ddlocl(1)
    dmgrad(jspec,2) = dmdloc*ddlocl(2)
    dmgrad(jspec,3) = dmdloc*ddlocl(3)

!   SPECIES DIFFUSION COEFFICIENT DERIVATIVES WRT PRESSURE
    dmtloc = (dmlocl(jspec) - dmdloc*dlocal)/plocal
    dmgrad(jspec,1) = dmgrad(jspec,1) - dmtloc*pdlocl(1)
    dmgrad(jspec,2) = dmgrad(jspec,2) - dmtloc*pdlocl(2)
    dmgrad(jspec,3) = dmgrad(jspec,3) - dmtloc*pdlocl(3)

!   SPECIES DIFFUSION COEFFICIENT DERIVATIVES WRT TEMPERATURE
    dmtloc = dmlocl(jspec)*fordrv*ovdsum - dmdloc*dlocal/tlocal
    dmgrad(jspec,1) = dmgrad(jspec,1) - dmtloc*tdlocl(1)
    dmgrad(jspec,2) = dmgrad(jspec,2) - dmtloc*tdlocl(2)
    dmgrad(jspec,3) = dmgrad(jspec,3) - dmtloc*tdlocl(3)

!   SPECIES DIFFUSION COEFFICIENT DERIVATIVES WRT SPECIES MASS FRACTION
    DO lspec = 1, nspec
      dmtloc = zero
      DO kspec = 1, nspec
        dmtloc = dmtloc + xmolyr(kspec,lspec)*dmspec(kspec,jspec)
      END DO
      rdspec = zero
      IF(jspec == lspec)rdspec = one
      dmtloc = (dlocal*pratio*(one - rdspec)  &
          -  dmlocl(jspec)*dmtloc)*ovdsum -  dmdloc*dlocal*wmlocl*ovwmol(lspec)
      dmgrad(jspec,1) = dmgrad(jspec,1) + dmtloc*ydlocl(lspec,1)
      dmgrad(jspec,2) = dmgrad(jspec,2) + dmtloc*ydlocl(lspec,2)
      dmgrad(jspec,3) = dmgrad(jspec,3) + dmtloc*ydlocl(lspec,3)
    END DO

  END DO

! -----------------------------------------------------------------------------

! INITIALISE THERMAL DIFFUSION RATIO
  DO jspec = 1, nspec
    thlocl(jspec) = zero
  END DO

! THERMAL DIFFUSION RATIO GLOBAL SWITCH
  IF(flmtdr)THEN

!   RUN THROUGH SPECIES REQUIRED FOR THERMAL DIFFUSION RATIO
!   RSC 25-MAY-2023
    DO lspec = 1, nsptdr

!     SELECTED SPECIES ONLY
      jspec = isptdr(lspec)

      tdtloc = zero
      DO kspec = 1, nspec

!       SPECIES THERMAL DIFFUSION RATIO AND DERIVATIVE WRT TEMPERATURE
        tdrsum = tdrcco(ncotdr,kspec,jspec)
        tdrdrv = REAL(ncotm1)*tdrsum
        DO jcoeff = ncotm1-1,2,-1
          tdrsum = tdrcco(jcoeff,kspec,jspec) + tdrsum*tratio
          tdrdrv = REAL(jcoeff-1)*tdrcco(jcoeff,kspec,jspec) + tdrdrv*tratio
        END DO
        tdrsum = tdrcco(1,kspec,jspec) + tdrsum*tratio
        tdspec(kspec,jspec) = tdrsum

!       MIXTURE THERMAL DIFFUSION RATIO AND DERIVATIVE WRT TEMPERATURE
        thlocl(jspec) = thlocl(jspec) + xmolfr(kspec)*tdrsum
        tdtloc = tdtloc + xmolfr(kspec)*tdrdrv*ovtdgb

      END DO
      tdgrad(jspec,1) = tdtloc*tdlocl(1)
      tdgrad(jspec,2) = tdtloc*tdlocl(2)
      tdgrad(jspec,3) = tdtloc*tdlocl(3)

    END DO

!   RUN THROUGH SPECIES REQUIRED FOR THERMAL DIFFUSION RATIO DERIVATIVE
    DO jjspc = 1, nspec

!     RUN THROUGH SPECIES REQUIRED FOR THERMAL DIFFUSION RATIO
!     RSC 25-MAY-2023
      DO lspec = 1, nsptdr

!       SELECTED SPECIES ONLY
        jspec = isptdr(lspec)

        tdtloc = zero
        DO kspec = 1, nspec

!         MIXTURE THERMAL DIFFUSION RATIO DERIVATIVE
!         WRT SPECIES MASS FRACTION
          tdtloc = tdtloc + tdspec(kspec,jspec)*xmolyr(kspec,jjspc)

        END DO
        tdgrad(jspec,1) = tdgrad(jspec,1) + tdtloc*ydlocl(jjspc,1)
        tdgrad(jspec,2) = tdgrad(jspec,2) + tdtloc*ydlocl(jjspc,2)
        tdgrad(jspec,3) = tdgrad(jspec,3) + tdtloc*ydlocl(jjspc,3)

      END DO
!     RUN THROUGH SPECIES REQUIRED FOR THERMAL DIFFUSION RATIO

    END DO
!   RUN THROUGH SPECIES REQUIRED FOR THERMAL DIFFUSION RATIO DERIVATIVE

  END IF
! THERMAL DIFFUSION RATIO GLOBAL SWITCH

! =============================================================================

ELSE

! =============================================================================

! CONSTANT LEWIS NUMBER TRANSPORT
! -------------------------------
  thcocp = alamda*EXP(rlamda*LOG(tlocal))
  thcocd = thcocp*rlamda/tlocal

  fornow = thcocd*prantl
  vsgrad(1) = fornow*tdlocl(1)
  vsgrad(2) = fornow*tdlocl(2)
  vsgrad(3) = fornow*tdlocl(3)

  CALL cpdval(tlocal,ylocal,cpdloc)

  fornow = thcocd*cplocl + thcocp*cpdloc
  tcgrad(1) = fornow*tdlocl(1)
  tcgrad(2) = fornow*tdlocl(2)
  tcgrad(3) = fornow*tdlocl(3)

  DO jspec = 1, nspec
    fornow = thcocd*olewis(jspec)
    dmgrad(jspec,1) = fornow*tdlocl(1)
    dmgrad(jspec,2) = fornow*tdlocl(2)
    dmgrad(jspec,3) = fornow*tdlocl(3)
  END DO

! =============================================================================

END IF
! MIXTURE AVERAGED TRANSPORT GLOBAL SWITCH

! =============================================================================


RETURN
END SUBROUTINE trancd
