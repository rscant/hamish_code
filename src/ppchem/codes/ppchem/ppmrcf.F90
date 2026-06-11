SUBROUTINE ppmrcf

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PPMRCF
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 01-MAR-2003:  CREATED

! DESCRIPTION
! -----------
! APPLIES CONVERSION FACTORS TO REACTION RATE DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_chemin
use com_ppccom
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
INTEGER :: numstr
PARAMETER(numstr=12)


! EXTERNAL FUNCTION
! =================
LOGICAL :: chkstr
EXTERNAL chkstr


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rfactr,rfacts,rfactt,rfactm,rfactv
DOUBLE PRECISION :: rfacta,rfacte,rfactl,rfpowr

INTEGER :: lenstr(numstr)
INTEGER :: nparse
INTEGER :: istr,kstr,istotl
INTEGER :: istep

CHARACTER (LEN=80) :: aline
CHARACTER (LEN=50) :: parstr(numstr)
CHARACTER (LEN=50) :: errstr

LOGICAL :: valids


! BEGIN
! =====

! =============================================================================

! READ THE CONVERSION FACTOR LIST
! -------------------------------
! READ AND IGNORE HEADER LINE----
READ(ncmech,'(A)',END=1010)aline
WRITE(ncrept,'(A)')aline

! READ AND PARSE THE CONVERSION FACTOR LIST

1000  CONTINUE

! READ LINE AND INITIALISE PARSER
READ(ncmech,'(A)',END=1010)aline
nparse = LEN(aline)
WRITE(ncrept,'(A)')aline

CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)

! CONDITION FOR END OF CONVERSION FACTOR LIST
valids = chkstr(parstr(1),lenstr(1),ichend)
IF(valids)THEN

! CONVERSION FACTOR LIST FINISHED

ELSE

  IF(istotl == 0)THEN

    errstr = 'blank line in conversion factor list'
    CALL erhand(errstr,iewarn)

  ELSE

!   PROCESS THE STRINGS

!   CHECK NUMBER OF STRINGS
    IF(istr /= nfcmax)THEN
      errstr = 'conversion factor data format incorrect'
      CALL erhand(errstr,iefatl)
    END IF

!   CONVERT ALL STRINGS TO CONVERSION FACTOR DATA
!   CHECK FOR VALID NUMBERSCONVERSION FACTOR DATA
    DO kstr = 1,istr
      valids = chkstr(parstr(kstr),lenstr(kstr),ichrno)
      IF(.NOT.valids)THEN
        errstr = 'conversion factor data format incorrect'
        CALL erhand(errstr,iefatl)
      END IF
      READ(parstr(kstr)(1:lenstr(kstr)),*)rfconv(kstr)
    END DO

  END IF

! READ ANOTHER LINE
  GO TO 1000

END IF

! END OF LOOP 1000
WRITE(ncrept,*)

! MECHANISM FILE ERROR HANDLER
GO TO 1020
1010  errstr = 'unexpected end of mechanism file'
CALL erhand(errstr,iefatl)
1020  CONTINUE
! END OF MECHANISM FILE ERROR HANDLER

! =============================================================================

! APPLY THE CONVERSION FACTORS
! ----------------------------
! RFCONV(1): length to metres-
! RFCONV(2): amount of substance to kmol
! RFCONV(3): time to secondsance to kmol
! RFCONV(4): temperature to Kelvino kmol
! RFCONV(5): Activation energy to Joules

DO istep = 1,nstep

! CONVERSION FACTOR FOR UNITS OF TIME
  rfacts = rfconv(3)

! CONVERSION FACTOR FOR UNITS OF TEMPERATURE
  rfactt = EXP(rparam(2,istep)*LOG(rfconv(4)))

! CONVERSION FACTOR FOR UNITS OF AMOUNT OF SUBSTANCE
  rfactm = rfconv(2)

! CONVERSION FACTOR FOR UNITS OF VOLUME
  rfactv = EXP(three*LOG(rfconv(1)))

! CONVERSION FACTOR FOR UNITS OF CONCENTRATION
  rfactr = rfactm/rfactv

! POWER AND CONVERSION FACTOR FOR UNITS OF PRE-EXPONENTIAL FACTOR A
  rfpowr = REAL(norder(istep)-1)
  rfactl = EXP(-rfpowr*LOG(rfactr))/rfacts
  rfacta = rfactl/rfactt

! CONVERSION FACTOR FOR UNITS OF ENERGY
  rfacte = rfconv(5)

! CONVERSION FACTOR FOR UNITS OF ENERGY PER AMOUNT OF SUBSTANCE
  rfacte = rfacte/rfactm

! CONVERT STANDARD RATE PARAMETERS
  rparam(1,istep) = rparam(1,istep)*rfacta
  rparam(3,istep) = rparam(3,istep)*rfacte

! CONVERT LINDEMANN RATE PARAMETERS
  IF(mllist(istep) /= 0)THEN

    rparam(1,istep) = rparam(1,istep)*rfactr

    rfactt = EXP(rclind(2,istep)*LOG(rfconv(4)))
    rfactl = rfactl/rfactt
    rclind(1,mllist(istep)) = rclind(1,mllist(istep))*rfactl
    rclind(3,mllist(istep)) = rclind(3,mllist(istep))*rfacte

  END IF

! CONVERT TROE RATE PARAMETERS
  IF(mtlist(istep) /= 0)THEN

    rparam(1,istep) = rparam(1,istep)*rfactr

    rfactt = EXP(rctroe(2,istep)*LOG(rfconv(4)))
    rfactl = rfactl/rfactt
    rctroe(1,mtlist(istep)) = rctroe(1,mtlist(istep))*rfactl
    rctroe(3,mtlist(istep)) = rctroe(3,mtlist(istep))*rfacte

  END IF

! CONVERT SRI RATE PARAMETERS
  IF(mslist(istep) /= 0)THEN

    rparam(1,istep) = rparam(1,istep)*rfactr

    rfactt = EXP(rcsrif(2,istep)*LOG(rfconv(4)))
    rfactl = rfactl/rfactt
    rcsrif(1,mslist(istep)) = rcsrif(1,mslist(istep))*rfactl
    rcsrif(3,mslist(istep)) = rcsrif(3,mslist(istep))*rfacte

  END IF

END DO

! =============================================================================


RETURN
END SUBROUTINE ppmrcf
