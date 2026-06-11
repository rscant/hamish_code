SUBROUTINE rieman(devall,uevall,pevall,yevall,gammal,aevall,  &
                  devalr,uevalr,pevalr,yevalr,gammar,aevalr,  &
                  devalf,uevalf,pevalf,yevalf,idirn)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-29  Time: 10:22:56


! *****************************************************************************

! RIEMAN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 19-OCT-2014:  CREATED
! 28-FEB-2025:  RSC UPDATED FOR EXTRA PERFORMANCE
! 31-MAY-2026:  UA RESTORE L/R GAUGE PRESSURES ON RETURN

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! GOTTLIEB-GROTH RIEMANN SOLVER

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
INTEGER, PARAMETER :: ntitrs = 100
DOUBLE PRECISION, PARAMETER :: tolcon = 1.0D-10
DOUBLE PRECISION, PARAMETER :: toldiv = 1.0D-15


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)             :: devall
DOUBLE PRECISION, INTENT(IN)             :: uevall(ncmpmx)
DOUBLE PRECISION, INTENT(IN OUT)         :: pevall
DOUBLE PRECISION, INTENT(IN)             :: yevall(nspcmx)
DOUBLE PRECISION, INTENT(IN)             :: gammal
DOUBLE PRECISION, INTENT(IN)             :: aevall
DOUBLE PRECISION, INTENT(IN)             :: devalr
DOUBLE PRECISION, INTENT(IN)             :: uevalr(ncmpmx)
DOUBLE PRECISION, INTENT(IN OUT)         :: pevalr
DOUBLE PRECISION, INTENT(IN)             :: yevalr(nspcmx)
DOUBLE PRECISION, INTENT(IN)             :: gammar
DOUBLE PRECISION, INTENT(IN)             :: aevalr
DOUBLE PRECISION, INTENT(OUT)            :: devalf
DOUBLE PRECISION, INTENT(OUT)            :: uevalf(ncmpmx)
DOUBLE PRECISION, INTENT(OUT)            :: pevalf
DOUBLE PRECISION, INTENT(OUT)            :: yevalf(nspcmx)
INTEGER, INTENT(IN)                      :: idirn


! LOCAL DATA
! ==========
DOUBLE PRECISION :: gamm1l,gamp1l,gamexl,gm1o2l,gmo2gl,gpo2gl,gp1o4l
DOUBLE PRECISION :: gamm1r,gamp1r,gamexr,gm1o2r,gmo2gr,gpo2gr,gp1o4r
DOUBLE PRECISION :: ovaval,arogml,cevall,tocevl,utildl
DOUBLE PRECISION :: ovavar,arogmr,cevalr,tocevr,utildr
DOUBLE PRECISION :: zfactr,uediff,wshocl,wshocr,wshsqr,fornow
DOUBLE PRECISION :: pratlr,pratrl,pratpl,pratpr
DOUBLE PRECISION :: unvall,unvalr,vshocl,vshocr
DOUBLE PRECISION :: aestal,aestar,aevalf
DOUBLE PRECISION :: pestal,pestar,pdstal,pdstar,pnstal
DOUBLE PRECISION :: uestar,delcon
DOUBLE PRECISION :: uncr,urcn,uncs,uscn
INTEGER :: ititrs
INTEGER :: jspec
LOGICAL :: flshcl,flshcr


! BEGIN
! =====

! =============================================================================

! INITIALISATION
flshcl = .false.
flshcr = .false.
vshocl = zero
vshocr = zero

! INITIAL GUESS
pevall = pevall + prefer
pevalr = pevalr + prefer
gamm1l = gammal-one
gamm1r = gammar-one
gm1o2l = half*gamm1l
gm1o2r = half*gamm1r
gamexl = gm1o2l/gammal
gamexr = gm1o2r/gammar
cevall = gamexl
IF(pevall < pevalr)cevall = gamexr
unvall = uevall(idirn)
unvalr = uevalr(idirn)
utildl = unvall+aevall/gm1o2l
utildr = unvalr-aevalr/gm1o2r
zfactr = gamm1l/gamm1r
zfactr = zfactr*aevalr/aevall
zfactr = zfactr*EXP(cevall*LOG(pevall/pevalr))
uestar = utildl*zfactr + utildr
uestar = uestar/(one+zfactr)

! CHECK PRESSURES
IF(pevalr >= pevall)THEN

! PL >= PR
  gmo2gr = half*gamm1r/gammar
  arogmr = two*aevalr/gamm1r
  pratlr = pevall/pevalr
  pratpr = EXP(gmo2gr*LOG(pratlr))
  uncr = unvall + arogmr*(one-pratpr)

! CHECK UNCR
  IF(unvalr >= uncr)THEN

!   UR >= UNCR

!   ===========================================================================

!   RCR1
    gm1o2l = half*(gammal-one)
    gamexl = gammal/gm1o2l
    gm1o2r = half*(gammar-one)
    gamexr = gammar/gm1o2r

    ititrs = 1
    DO WHILE (ititrs <= ntitrs)

!     LEFT RAREFACTION
      aestal = aevall - gm1o2l*(uestar - unvall)
      pestal = pevall*EXP(gamexl*LOG(aestal/aevall))
      pdstal = -gammal*pestal/aestal

!     RIGHT RAREFACTION
      aestar = aevalr + gm1o2r*(uestar - unvalr)
      pestar = pevalr*EXP(gamexr*LOG(aestar/aevalr))
      pdstar = gammar*pestar/aestar

!     VELOCITY UPDATE
      pnstal = pestal - pestar
      pdstal = pdstal - pdstar + toldiv
      delcon = ABS(one-pestal/pestar)

!     CHECK FOR CONVERGENCE
      IF(delcon <= tolcon)EXIT

      uestar = uestar - pnstal/pdstal
      ititrs = ititrs + 1

    END DO

    IF(ititrs > ntitrs)CALL erhand('RIEMAN','RCR1 iteration not converged.',4)

!   END OF RCR1

!   ===========================================================================

  ELSE

!   ===========================================================================

!   UR < UNCR
    gamp1l = gammal+one
    gmo2gl = half*gamm1l/gammal
    gpo2gl = half*gamp1l/gammal
    arogml = aevall/gammal
    pratrl = pevalr/pevall
    uscn = unvall - arogml*(pratrl-one)/SQRT(gpo2gl*pratrl+gmo2gl)

!   CHECK USCN
    IF(unvalr >= uscn)THEN

!     =========================================================================

!     SCR
      ovaval = one/aevall
      cevall = gammal*pevall*ovaval
      tocevl = two*cevall
      gp1o4l = qrtr*(gammal+one)
      gm1o2r = half*(gammar-one)
      gamexr = gammar/gm1o2r

      ititrs = 1
      DO WHILE(ititrs <= ntitrs)

!       LEFT SHOCK
        uediff = uestar - unvall
        wshocl = gp1o4l*uediff*ovaval
        wshsqr = wshocl*wshocl
        wshocl = wshocl - SQRT(one+wshsqr)
        wshsqr = wshocl*wshocl
        pestal = pevall + cevall*uediff*wshocl
        pdstal = tocevl*wshsqr*wshocl/(one+wshsqr)

!       RIGHT RAREFACTION
        aestar = aevalr + gm1o2r*(uestar - unvalr)
        pestar = pevalr*EXP(gamexr*LOG(aestar/aevalr))
        pdstar = gammar*pestar/aestar

!       VELOCITY UPDATE
        pnstal = pestal - pestar
        pdstal = pdstal - pdstar + toldiv
        delcon = ABS(one-pestal/pestar)

!       CHECK FOR CONVERGENCE
        IF(delcon <= tolcon)EXIT

        uestar = uestar - pnstal/pdstal
        ititrs = ititrs + 1

      END DO

      IF(ititrs > ntitrs)CALL erhand('RIEMAN','SCR iteration not converged.',4)

!     END OF SCR

!     SPEED OF SOUND
      aestal = gamp1l + gamm1l*pestal/pevall
      fornow = gamp1l + gamm1l*pevall/pestal
      aestal = aevall*SQRT(aestal/fornow)

!     SHOCK SPEED
      flshcl = .true.
      vshocl = unvall + aestal*wshocl

!     =========================================================================

    ELSE

!     =========================================================================

!     SCS1
      gamp1r = gammar+one
      ovaval = one/aevall
      cevall = gammal*pevall*ovaval
      tocevl = two*cevall
      gp1o4l = qrtr*(gammal+one)
      ovavar = one/aevalr
      cevalr = gammar*pevalr*ovavar
      tocevr = two*cevalr
      gp1o4r = qrtr*(gammar+one)

      ititrs = 1
      DO WHILE (ititrs <= ntitrs)

!       LEFT SHOCK
        uediff = uestar - unvall
        wshocl = gp1o4l*uediff*ovaval
        wshsqr = wshocl*wshocl
        wshocl = wshocl - SQRT(one+wshsqr)
        wshsqr = wshocl*wshocl
        pestal = pevall + cevall*uediff*wshocl
        pdstal = tocevl*wshsqr*wshocl/(one+wshsqr)

!       RIGHT SHOCK
        uediff = uestar - unvalr
        wshocr = gp1o4r*uediff*ovavar
        wshsqr = wshocr*wshocr
        wshocr = wshocr + SQRT(one+wshsqr)
        wshsqr = wshocr*wshocr
        pestar = pevalr + cevalr*uediff*wshocr
        pdstar = tocevr*wshsqr*wshocr/(one+wshsqr)

!       VELOCITY UPDATE
        pnstal = pestal - pestar
        pdstal = pdstal - pdstar + toldiv
        delcon = ABS(one-pestal/pestar)

!       CHECK FOR CONVERGENCE
        IF(delcon <= tolcon)EXIT

        uestar = uestar - pnstal/pdstal
        ititrs = ititrs + 1

      END DO

    IF(ititrs > ntitrs)CALL erhand('RIEMAN','SCS1 iteration not converged.',4)

!     END OF SCS1

!     SPEEDS OF SOUND
      aestal = gamp1l + gamm1l*pestal/pevall
      fornow = gamp1l + gamm1l*pevall/pestal
      aestal = aevall*SQRT(aestal/fornow)
      aestar = gamp1r + gamm1r*pestar/pevalr
      fornow = gamp1r + gamm1r*pevalr/pestar
      aestar = aevalr*SQRT(aestar/fornow)

!     SHOCK SPEEDS
      flshcl = .true.
      flshcr = .true.
      vshocl = unvall + aestal*wshocl
      vshocr = unvalr + aestar*wshocr

!     =========================================================================

    END IF
!   CHECK USCN

  END IF
! CHECK UNCR

! =============================================================================

ELSE

! =============================================================================

! PL < PR
  gmo2gl = half*gamm1l/gammal
  arogml = two*aevall/gamm1l
  pratrl = pevalr/pevall
  pratpl = EXP(gmo2gl*LOG(pratrl))
  urcn = unvall + arogml*(one-pratpl)

! CHECK URCN
  IF(unvalr >= urcn)THEN

!   UR >= URCN

!   ===========================================================================

!   RCR2
    gm1o2l = half*(gammal-one)
    gamexl = gammal/gm1o2l
    gm1o2r = half*(gammar-one)
    gamexr = gammar/gm1o2r

    ititrs = 1
    DO WHILE (ititrs <= ntitrs)

!     LEFT RAREFACTION
      aestal = aevall - gm1o2l*(uestar - unvall)
      pestal = pevall*EXP(gamexl*LOG(aestal/aevall))
      pdstal = -gammal*pestal/aestal

!     RIGHT RAREFACTION
      aestar = aevalr + gm1o2r*(uestar - unvalr)
      pestar = pevalr*EXP(gamexr*LOG(aestar/aevalr))
      pdstar = gammar*pestar/aestar

!     VELOCITY UPDATE
      pnstal = pestal - pestar
      pdstal = pdstal - pdstar + toldiv
      delcon = ABS(one-pestal/pestar)

!     CHECK FOR CONVERGENCE
      IF(delcon <= tolcon)EXIT

      uestar = uestar - pnstal/pdstal
      ititrs = ititrs + 1

    END DO

    IF(ititrs > ntitrs)CALL erhand('RIEMAN','RCR2 iteration not converged.',4)

!   END OF RCR2

!   ===========================================================================

  ELSE

!   ===========================================================================

!   UR < URCN
    gamp1r = gammar+one
    gmo2gr = half*gamm1r/gammar
    gpo2gr = half*gamp1r/gammar
    arogmr = aevalr/gammar
    pratlr = pevall/pevalr
    uncs = unvall - arogmr*(pratlr-one)/SQRT(gpo2gr*pratlr+gmo2gr)

!   CHECK UNCS
    IF(unvalr >= uncs)THEN

!     =========================================================================

!     RCS
      gm1o2l = half*(gammal-one)
      gamexl = gammal/gm1o2l
      ovavar = one/aevalr
      cevalr = gammar*pevalr*ovavar
      tocevr = two*cevalr
      gp1o4r = qrtr*(gammar+one)

      ititrs = 1
      DO WHILE (ititrs <= ntitrs)

!       LEFT RAREFACTION
        aestal = aevall - gm1o2l*(uestar - unvall)
        pestal = pevall*EXP(gamexl*LOG(aestal/aevall))
        pdstal = -gammal*pestal/aestal

!       RIGHT SHOCK
        uediff = uestar - unvalr
        wshocr = gp1o4r*uediff*ovavar
        wshsqr = wshocr*wshocr
        wshocr = wshocr + SQRT(one+wshsqr)
        wshsqr = wshocr*wshocr
        pestar = pevalr + cevalr*uediff*wshocr
        pdstar = tocevr*wshsqr*wshocr/(one+wshsqr)

!       VELOCITY UPDATE
        pnstal = pestal - pestar
        pdstal = pdstal - pdstar + toldiv
        delcon = ABS(one-pestal/pestar)

!       CHECK FOR CONVERGENCE
        IF(delcon <= tolcon)EXIT

        uestar = uestar - pnstal/pdstal
        ititrs = ititrs + 1

      END DO

    IF(ititrs > ntitrs)CALL erhand('RIEMAN','RCR2 iteration not converged.',4)

!     END OF RCS

!     SPEED OF SOUND
      aestar = gamp1r + gamm1r*pestar/pevalr
      fornow = gamp1r + gamm1r*pevalr/pestar
      aestar = aevalr*SQRT(aestar/fornow)

!     SHOCK SPEED
      flshcr = .true.
      vshocr = unvalr + aestar*wshocr

!     =========================================================================

    ELSE

!     =========================================================================

!     SCS2
      gamp1l = gammal+one
      ovaval = one/aevall
      cevall = gammal*pevall*ovaval
      tocevl = two*cevall
      gp1o4l = qrtr*(gammal+one)
      ovavar = one/aevalr
      cevalr = gammar*pevalr*ovavar
      tocevr = two*cevalr
      gp1o4r = qrtr*(gammar+one)

      ititrs = 1
      DO WHILE (ititrs <= ntitrs)

!       LEFT SHOCK
        uediff = uestar - unvall
        wshocl = gp1o4l*uediff*ovaval
        wshsqr = wshocl*wshocl
        wshocl = wshocl - SQRT(one+wshsqr)
        wshsqr = wshocl*wshocl
        pestal = pevall + cevall*uediff*wshocl
        pdstal = tocevl*wshsqr*wshocl/(one+wshsqr)

!       RIGHT SHOCK
        uediff = uestar - unvalr
        wshocr = gp1o4r*uediff*ovavar
        wshsqr = wshocr*wshocr
        wshocr = wshocr + SQRT(one+wshsqr)
        wshsqr = wshocr*wshocr
        pestar = pevalr + cevalr*uediff*wshocr
        pdstar = tocevr*wshsqr*wshocr/(one+wshsqr)

!       VELOCITY UPDATE
        pnstal = pestal - pestar
        pdstal = pdstal - pdstar + toldiv
        delcon = ABS(one-pestal/pestar)

!       CHECK FOR CONVERGENCE
        IF(delcon <= tolcon)EXIT

        uestar = uestar - pnstal/pdstal
        ititrs = ititrs + 1

      END DO

    IF(ititrs > ntitrs)CALL erhand('RIEMAN','SCS2 iteration not converged.',4)

!     END OF SCS2

!     SPEEDS OF SOUND
      aestal = gamp1l + gamm1l*pestal/pevall
      fornow = gamp1l + gamm1l*pevall/pestal
      aestal = aevall*SQRT(aestal/fornow)
      aestar = gamp1r + gamm1r*pestar/pevalr
      fornow = gamp1r + gamm1r*pevalr/pestar
      aestar = aevalr*SQRT(aestar/fornow)

!     SHOCK SPEEDS
      flshcl = .true.
      flshcr = .true.
      vshocl = unvall + aestal*wshocl
      vshocr = unvalr + aestar*wshocr

!     =========================================================================

    END IF
!   CHECK UNCS

!   ===========================================================================

  END IF
! CHECK URCN

! =============================================================================

END IF
! CHECK PRESSURES

! =============================================================================

! SAMPLE THE SOLUTION
! -------------------

! CHECK THE CONTACT SURFACE
IF(uestar >= zero)THEN

! LEFT OF CONTACT SURFACE
  devalf = devall
  uevalf(1) = uevall(1)
  uevalf(2) = uevall(2)
  uevalf(3) = uevall(3)
  pevalf = pevall
  DO jspec = 1, nspec
    yevalf(jspec) = yevall(jspec)
  END DO

! CHECK EXISTENCE OF LEFT SHOCK
  IF(flshcl)THEN

!   CHECK LEFT SHOCK
    IF(vshocl < zero)THEN

!     LEFT STAR STATE
      devalf = gammal*pestal/(aestal*aestal)
      uevalf(idirn) = uestar
      pevalf = pestal

    ELSE

!     LEFT STATE
      CONTINUE

    END IF
!   CHECK LEFT SHOCK

  ELSE

!   CHECK LEFT FAN TAIL
    IF((uestar-aestal) < zero)THEN

!     LEFT STAR STATE
      devalf = gammal*pestal/(aestal*aestal)
      uevalf(idirn) = uestar
      pevalf = pestal

    ELSE

!     CHECK LEFT FAN HEAD
      IF((unvall-aevall) < zero)THEN

!       LEFT FAN STATE
        gamp1l = gammal+one
        fornow = unvall*gamm1l + two*aevall
        aevalf = fornow/gamp1l
        gamexl = gammal/gamm1l
        fornow = aevalf/aevall
        fornow = fornow*fornow
        pevalf = pevall*EXP(gamexl*LOG(fornow))
        devalf = devall*pevalf/fornow
        uevalf(idirn) = aevalf

      ELSE

!       LEFT STATE
        CONTINUE

      END IF
!     CHECK LEFT FAN HEAD

    END IF
!   CHECK LEFT FAN TAIL

  END IF
! CHECK EXISTENCE OF LEFT SHOCK

ELSE

! RIGHT OF CONTACT SURFACE
  devalf = devalr
  uevalf(1) = uevalr(1)
  uevalf(2) = uevalr(2)
  uevalf(3) = uevalr(3)
  pevalf = pevalr
  DO jspec = 1, nspec
    yevalf(jspec) = yevalr(jspec)
  END DO

! CHECK EXISTENCE OF RIGHT SHOCK
  IF(flshcr)THEN

!   CHECK RIGHT SHOCK
    IF(vshocr >= zero)THEN

!     RIGHT STAR STATE
      devalf = gammar*pestar/(aestar*aestar)
      uevalf(idirn) = uestar
      pevalf = pestar

    ELSE

!     RIGHT STATE
      CONTINUE

    END IF
!   CHECK RIGHT SHOCK

  ELSE

!   CHECK RIGHT FAN TAIL
    IF((uestar+aestar) >= zero)THEN

!     RIGHT STAR STATE
      devalf = gammar*pestar/(aestar*aestar)
      uevalf(idirn) = uestar
      pevalf = pestar

    ELSE

!     CHECK RIGHT FAN HEAD
      IF((unvalr+aevalr) >= zero)THEN

!       RIGHT FAN STATE
        gamp1r = gammar+one
        fornow = two*aevalr - unvalr*gamm1r
        aevalf = fornow/gamp1r
        gamexr = gammar/gamm1r
        fornow = aevalf/aevalr
        fornow = fornow*fornow
        pevalf = pevalr*EXP(gamexr*LOG(fornow))
        devalf = devalr*pevalf/fornow
        uevalf(idirn) = -aevalf

      ELSE

!       RIGHT STATE
        CONTINUE

      END IF
!     CHECK RIGHT FAN HEAD

    END IF
!   CHECK RIGHT FAN TAIL

  END IF
! CHECK EXISTENCE OF RIGHT SHOCK

END IF
! CHECK THE CONTACT SURFACE

! UA RESTORE L/R GAUGE PRESSURES ON RETURN
pevall = pevall - prefer
pevalr = pevalr - prefer
pevalf = pevalf - prefer

! =============================================================================


RETURN
END SUBROUTINE rieman
