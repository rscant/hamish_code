SUBROUTINE ppconu(istep)

! *****************************************************************************

! PPCONU
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED
! 21-JAN-2026:  RSC BUG FIX REACTION ORDER FOR THIRD BODIES

! DESCRIPTION
! -----------
! APPLIES CONVERSION FACTORS TO REACTION RATE DATA
! FOLLOWING A UNITS KEYWORD

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_ppchkn
! -----------------------------------------------------------------------------


! ARGUMENT
! =========
INTEGER :: istep


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rfactr,rfacts,rfactt,rfactm,rfactv
DOUBLE PRECISION :: rfacta,rfacte,rfactl,rfpowr
INTEGER :: ilind,itroe,isrif,iothr,iplog,iplvl


! BEGIN
! =====

! =============================================================================

! APPLY THE CONVERSION FACTORS
! ----------------------------
! Global conversion factors
! rfconv(1): length to metres
! rfconv(2): amount of substance to kmol
! rfconv(3): time to second
! rfconv(4): temperature to Kelvin
! rfconv(5): Activation energy to Joules

! Local step conversion factors
! rfunit(1): length to metres
! rfunit(2): amount of substance to kmol
! rfunit(3): time to second
! rfunit(4): temperature to Kelvin
! rfunit(5): Activation energy to Joules

! CONVERSION FACTOR FOR UNITS OF TIME
rfacts = rfunit(3)/rfconv(3)

! CONVERSION FACTOR FOR UNITS OF TEMPERATURE
rfactt = EXP(rparam(2,istep)*LOG(rfunit(4)/rfconv(4)))

! CONVERSION FACTOR FOR UNITS OF AMOUNT OF SUBSTANCE
rfactm = rfunit(2)/rfconv(2)

! CONVERSION FACTOR FOR UNITS OF VOLUME
rfactv = EXP(three*LOG(rfunit(1)/rfconv(1)))

! CONVERSION FACTOR FOR UNITS OF CONCENTRATION
rfactr = rfactm/rfactv

! POWER AND CONVERSION FACTOR FOR UNITS OF PRE-EXPONENTIAL FACTOR A
rfpowr = REAL(norder(istep)-1)
rfactl = EXP(-rfpowr*LOG(rfactr))/rfacts
rfacta = rfactl/rfactt

! CONVERSION FACTOR FOR UNITS OF ENERGY
rfacte = rfunit(5)/rfconv(5)

! CONVERSION FACTOR FOR UNITS OF ENERGY PER AMOUNT OF SUBSTANCE
rfacte = rfacte/rfactm

! CONVERT STANDARD RATE PARAMETERS
rparam(1,istep) = rparam(1,istep)*rfacta
rparam(3,istep) = rparam(3,istep)*rfacte

! CONVERT LINDEMANN RATE PARAMETERS
IF(mllist(istep) /= 0)THEN

  rparam(1,istep) = rparam(1,istep)*rfactr

  ilind = mllist(istep)
  rfactt = EXP(rclind(2,ilind)*LOG(rfunit(4)/rfconv(4)))
! RSC BUG FIX REACTION ORDER FOR THIRD BODIES
!  rfpowr = REAL(norder(istep))
  rfpowr = REAL(norder(istep)-1)
  rfactl = EXP(-rfpowr*LOG(rfactr))/rfacts
  rfacta = rfactl/rfactt
  rclind(1,ilind) = rclind(1,ilind)*rfacta
  rclind(3,ilind) = rclind(3,ilind)*rfacte

END IF

! CONVERT TROE RATE PARAMETERS
IF(mtlist(istep) /= 0)THEN

  rparam(1,istep) = rparam(1,istep)*rfactr

  itroe = mtlist(istep)
  rfactt = EXP(rctroe(2,itroe)*LOG(rfunit(4)/rfconv(4)))
! RSC BUG FIX REACTION ORDER FOR THIRD BODIES
!  rfpowr = REAL(norder(istep))
  rfpowr = REAL(norder(istep)-1)
  rfactl = EXP(-rfpowr*LOG(rfactr))/rfacts
  rfacta = rfactl/rfactt
  rctroe(1,itroe) = rctroe(1,itroe)*rfacta
  rctroe(3,itroe) = rctroe(3,itroe)*rfacte

END IF

! CONVERT SRI RATE PARAMETERS
IF(mslist(istep) /= 0)THEN

  rparam(1,istep) = rparam(1,istep)*rfactr

  isrif = mslist(istep)
  rfactt = EXP(rcsrif(2,isrif)*LOG(rfunit(4)/rfconv(4)))
! RSC BUG FIX REACTION ORDER FOR THIRD BODIES
!  rfpowr = REAL(norder(istep))
  rfpowr = REAL(norder(istep)-1)
  rfactl = EXP(-rfpowr*LOG(rfactr))/rfacts
  rfacta = rfactl/rfactt
  rcsrif(1,isrif) = rcsrif(1,isrif)*rfacta
  rcsrif(3,isrif) = rcsrif(3,isrif)*rfacte

END IF

! CONVERT OTHER RATE PARAMETERS
IF(molist(istep) /= 0)THEN

  rparam(1,istep) = rparam(1,istep)*rfactr

  iothr = molist(istep)
  rfactt = EXP(rcothr(2,iothr)*LOG(rfunit(4)/rfconv(4)))
! RSC BUG FIX REACTION ORDER FOR THIRD BODIES
!  rfpowr = REAL(norder(istep))
  rfpowr = REAL(norder(istep)-1)
  rfactl = EXP(-rfpowr*LOG(rfactr))/rfacts
  rfacta = rfactl/rfactt
  rcothr(1,iothr) = rcothr(1,iothr)*rfacta
  rcothr(3,iothr) = rcothr(3,iothr)*rfacte

END IF

! CONVERT PLOG RATE PARAMETERS
IF(mplist(istep) /= 0)THEN

  iplog = mplist(istep)
  DO iplvl = 1, ncplog(iplog)
    rfactt = EXP(rcplog(3,iplvl,iplog)*LOG(rfunit(4)/rfconv(4)))
    rfpowr = REAL(norder(istep)-1)
    rfactl = EXP(-rfpowr*LOG(rfactr))/rfacts
    rfacta = rfactl/rfactt
    rcplog(2,iplvl,iplog) = rcplog(2,iplvl,iplog)*rfacta
    rcplog(4,iplvl,iplog) = rcplog(4,iplvl,iplog)*rfacte
  END DO

END IF

! =============================================================================

! REINITIALISE LOCAL CONVERSION FACTORS
rfunit(1) = rfconv(1)
rfunit(2) = rfconv(2)
rfunit(3) = rfconv(3)
rfunit(4) = rfconv(4)
rfunit(5) = rfconv(5)

! =============================================================================


RETURN
END SUBROUTINE ppconu
