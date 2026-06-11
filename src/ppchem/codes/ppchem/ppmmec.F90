SUBROUTINE ppmmec

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PPMMEC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-SEP-2002:  CREATED
! 28-JUL-2023:  RSC UPDATE TROE STEP RATE DATA
! 28-JUL-2023:  RSC INTRODUCE OTHER STEP RATE DATA

! DESCRIPTION
! -----------
! PREPROCESSES CHEMICAL MECHANISM MECHANISM DATA FOR PPCHEM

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
! RSC 28-JUL-2023 UPDATE TROE STEP RATE DATA
PARAMETER(numstr=14)


! EXTERNAL FUNCTION
! =================
LOGICAL :: chkstr
EXTERNAL chkstr


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rstoic

INTEGER :: lenstr(numstr)
INTEGER :: ispec
INTEGER :: istep
INTEGER :: nparse
INTEGER :: istr,jstr,kstr,istotl
INTEGER :: lenspc,lensto
INTEGER :: nstoic
INTEGER :: itread,isread

CHARACTER (LEN=80) :: aline
CHARACTER (LEN=50) :: parstr(numstr)
CHARACTER (LEN=50) :: errstr
CHARACTER (LEN=10) :: stostr
CHARACTER (LEN=10) :: spcstr

LOGICAL :: sfound
LOGICAL :: rsflag,rdflag
LOGICAL :: rflag
LOGICAL :: readln,readtr,readsr,readot
LOGICAL :: valids


! BEGIN
! =====

! =============================================================================

! READ THE MECHANISM LIST
! -----------------------
! READ AND IGNORE HEADER LINE
READ(ncmech,'(A)',END=1010)aline
WRITE(ncrept,'(A)')aline

! READ AND PARSE EACH LINE OF THE MECHANISM LIST
nstep = 0
readln = .false.
readtr = .false.
itread = 0
readsr = .false.
isread = 0
! RSC 28-JUL-2023 INTRODUCE OTHER STEP RATE DATA
readot = .false.
1000  CONTINUE

! INCREMENT STEP COUNTER AND CHECK
nstep = nstep + 1
IF(readln)nstep = nstep - 1
IF(readtr)nstep = nstep - 1
IF(readsr)nstep = nstep - 1
! RSC 28-JUL-2023 INTRODUCE OTHER STEP RATE DATA
IF(readot)nstep = nstep - 1
IF(nstep > nstpmx)THEN
  errstr = 'max no. of steps exceeded'
  CALL erhand(errstr,iefatl)
END IF

! READ LINE AND INITIALISE PARSER
READ(ncmech,'(A)',END=1010)aline
nparse = LEN(aline)
WRITE(ncrept,'(A)')aline

CALL parmec(aline,nparse,numstr,lenstr,parstr,istr,istotl)

! CONDITION FOR END OF MECHANISM LIST
valids = chkstr(parstr(1),lenstr(1),ichend)
IF(valids)THEN

! MECHANISM LIST FINISHED
  nstep = nstep - 1

ELSE

  IF(istotl == 0)THEN

    errstr = 'blank line in mechanism list'
    CALL erhand(errstr,iewarn)

  ELSE

!   PROCESS THE STRINGS

!   CONVERT FIRST STRING TO STEP NUMBER
!   CHECK FOR VALID NUMBERS STEP NUMBER
    valids = chkstr(parstr(1),lenstr(1),ichint)
    IF(.NOT.valids)THEN
      errstr = 'step number incorrect'
      CALL erhand(errstr,iefatl)
    END IF
    READ(parstr(1)(1:lenstr(1)),*)istep
    IF(istep /= nstep)THEN
      errstr = 'step number out of order'
      CALL erhand(errstr,iefatl)
    END IF
    numstp(nstep) = istep

!   CHECK LAST STRING FOR INDICATOR FLAG
    IF(readln)THEN
      IF(istr /= 5)THEN
        errstr = 'Lindemann data format incorrect'
        CALL erhand(errstr,iefatl)
      END IF
    ELSE IF(readtr)THEN
      IF(itread == 1)THEN
        IF(istr /= 7)THEN
          errstr = 'Troe data format incorrect'
          CALL erhand(errstr,iefatl)
        END IF
      ELSE IF(itread == 2)THEN
        IF(istr /= 9)THEN
          errstr = 'Troe data format incorrect'
          CALL erhand(errstr,iefatl)
        END IF
      END IF
    ELSE IF(readsr)THEN
      IF(isread == 1)THEN
        IF(istr /= 4)THEN
          errstr = 'SRI data format incorrect'
          CALL erhand(errstr,iefatl)
        END IF
      ELSE IF(isread == 2)THEN
        IF(istr /= 6)THEN
          errstr = 'SRI data format incorrect'
          CALL erhand(errstr,iefatl)
        END IF
      END IF
    ELSE IF(readot)THEN
!     RSC 28-JUL-2023 INTRODUCE OTHER STEP RATE DATA
      IF(istr /= 4)THEN
        errstr = 'Other data format incorrect'
        CALL erhand(errstr,iefatl)
      END IF
    ELSE
!     INDICATOR = L FOR LINDEMANN FORM
      IF(parstr(istr)(1:1) == 'L')THEN
        nlind = nlind + 1
        IF(nlind > nlndmx)THEN
          errstr = 'too many Lindemann steps'
          CALL erhand(errstr,iefatl)
        END IF
        mllist(nstep) = nlind
        istr = istr - 1
      END IF
!     INDICATOR = T FOR TROE FORM
      IF(parstr(istr)(1:1) == 'T')THEN
        ntroe = ntroe + 1
        IF(ntroe > nlndmx)THEN
          errstr = 'too many Troe steps'
          CALL erhand(errstr,iefatl)
        END IF
        mtlist(nstep) = ntroe
        istr = istr - 1
      END IF
!     INDICATOR = S FOR SRI FORM
      IF(parstr(istr)(1:1) == 'S')THEN
        nsrif = nsrif + 1
        IF(nsrif > nlndmx)THEN
          errstr = 'too many SRI steps'
          CALL erhand(errstr,iefatl)
        END IF
        mslist(nstep) = nsrif
        istr = istr - 1
      END IF
!     RSC 28-JUL-2023 INTRODUCE OTHER STEP RATE DATA
!     INDICATOR = O FOR OTHER FORMHER STEP RATE DATA
      IF(parstr(istr)(1:1) == 'S')THEN
        nothr = nothr + 1
        IF(nothr > nlndmx)THEN
          errstr = 'too many Other steps'
          CALL erhand(errstr,iefatl)
        END IF
        molist(nstep) = nothr
        istr = istr - 1
      END IF
    END IF

!   CONVERT SPECIES STRINGS
!   RSC 28-JUL-2023 INTRODUCE OTHER STEP RATE DATA
    IF(.NOT.(readln.OR.readtr.OR.readsr.OR.readot))THEN

!     ZERO REACTION ORDER COUNTERS
      norder(nstep) = 0
      rorder(nstep) = 0

      rflag = .true.
      rsflag = .false.
      DO kstr = 2, istr-3

        IF(parstr(kstr)(1:lenstr(kstr)) == '=>')THEN

!         REACTANT LIST COMPLETE: SKIP ARROW
          stostr = '0'
          lensto = 1
          spcstr = '=>'
          lenspc = 2
          rflag = .false.

        ELSE IF(parstr(kstr)(1:lenstr(kstr)) == '==')THEN

!         REACTANT LIST COMPLETE: SKIP ARROW
          stostr = '0'
          lensto = 1
          spcstr = '=='
          lenspc = 2
          rflag = .false.

!         SET GIBBS INDICATOR FOR THIS STEP
          ngibb = ngibb + 1
          IF(ngibb > ngibmx)THEN
            errstr = 'too many Gibbs steps'
            CALL erhand(errstr,iefatl)
          END IF
          mglist(nstep) = nstep

        ELSE

!         PROCESS THE SPECIES STRING
          jstr = 1
          lensto = 0
          rsflag = .false.

!         CHECK FOR STOICHIOMETRIC COEFFICIENT
          IF((parstr(kstr)(1:1) >= '0') .AND.(parstr(kstr)(1:1) <= '9'))THEN

!           STOICHIOMETRIC COEFFICIENT IS PRESENT
            1100                CONTINUE
            rdflag = (parstr(kstr)(jstr:jstr) == '.')
            IF(((parstr(kstr)(jstr:jstr) >= '0')  &
                  .AND.(parstr(kstr)(jstr:jstr) <= '9')) .OR.rdflag)THEN
              IF(rsflag.OR.rdflag)rsflag = .true.
              stostr(jstr:jstr) = parstr(kstr)(jstr:jstr)
              lensto = jstr
              IF(jstr < lenstr(kstr))THEN
                jstr = jstr + 1
                GO TO 1100
              ELSE
                errstr = 'bad species string'
                CALL erhand(errstr,iefatl)
              END IF

            END IF
!           END OF LOOP 1100
          ELSE
            stostr = '1  '
            lensto = 1
          END IF

!         CONVERT STOICHIOMETRIC COEFFICIENT
          IF(rsflag)THEN
            valids = chkstr(stostr(1:lensto),lensto,ichrno)
            IF(valids)THEN
              READ(stostr(1:lensto),*)rstoic
            ELSE
              errstr = 'bad stoic coeff'
              CALL erhand(errstr,iefatl)
            END IF
          ELSE
            valids = chkstr(stostr(1:lensto),lensto,ichint)
            IF(valids)THEN
              READ(stostr(1:lensto),*)nstoic
            ELSE
              errstr = 'bad stoic coeff'
              CALL erhand(errstr,iefatl)
            END IF
          END IF

!         CAPTURE SPECIES STRING
          lenspc = lenstr(kstr) - jstr + 1
          spcstr(1:lenspc) = parstr(kstr)(jstr:lenstr(kstr))

        END IF

!       CHECK SPECIES STRING IS VALID AND ENUMERATE
        IF(spcstr(1:lenspc) == '=>')THEN
!         IT'S THE FORWARD ARROW - IGNORE
        ELSE IF(spcstr(1:lenspc) == '==')THEN
!         IT'S THE EQUILIBRIUM ARROW - IGNORE
        ELSE
          sfound = .false.
          ispec = 1
          1200              CONTINUE
          IF(spcstr(1:lenspc) == spcsym(ispec)(1:lensym(ispec)))THEN
            sfound = .true.

            IF(rflag)THEN
              IF(rsflag)THEN
                crtabl(ispec,nstep) = crtabl(ispec,nstep) + rstoic
                rorder(nstep) = rorder(nstep) + rstoic
              ELSE
                nrtabl(ispec,nstep) = nrtabl(ispec,nstep) + nstoic
                norder(nstep) = norder(nstep) + nstoic
              END IF
            ELSE
              IF(rsflag)THEN
                cptabl(ispec,nstep) = cptabl(ispec,nstep) + rstoic
              ELSE
                nptabl(ispec,nstep) = nptabl(ispec,nstep) + nstoic
              END IF
            END IF

          ELSE

            IF(ispec < nspec)THEN
              ispec = ispec + 1
              GO TO 1200
            ELSE
!             DROP THROUGH TO THIRD BODY CHECK
              CONTINUE
            END IF

          END IF
!         END OF LOOP 1200
!         IF NECESSARY CHECK THIRD BODY STRINGS
          IF(.NOT.sfound)THEN
            ispec = 1
            1300                CONTINUE
            IF(spcstr(1:lenspc) == bdysym(ispec)(1:lenbdy(ispec)))THEN
              mblist(nstep) = ispec
              IF(rflag)norder(nstep) = norder(nstep) + 1
              IF(nstoic /= 1)THEN
                errstr = 'third body stoic coeff not equal to 1'
                CALL erhand(errstr,iefatl)
              END IF
            ELSE
              IF(ispec < nbody)THEN
                ispec = ispec + 1
                GO TO 1300
              ELSE
                errstr = 'species or third body not found'
                CALL erhand(errstr,iefatl)
              END IF
            END IF
!           END OF LOOP 1300
          END IF
        END IF

      END DO

    END IF
!   END OF CONVERT SPECIES STRINGS

!   CONVERT REMAINING STRINGS TO RATE DATA
!   CHECK FOR VALID NUMBERSGS TO RATE DATA
    IF(readln)THEN
      DO kstr = istr-3,istr
        valids = chkstr(parstr(kstr),lenstr(kstr),ichrno)
        IF(.NOT.valids)THEN
          errstr = 'Lindemann rate data format incorrect'
          CALL erhand(errstr,iefatl)
        END IF
      END DO
      READ(parstr(istr-3)(1:lenstr(istr-3)),*)rclind(4,nlind)
      READ(parstr(istr-2)(1:lenstr(istr-2)),*)rclind(1,nlind)
      READ(parstr(istr-1)(1:lenstr(istr-1)),*)rclind(2,nlind)
      READ(parstr(istr)(1:lenstr(istr)),*)rclind(3,nlind)
      readln = .false.
    ELSE IF(readtr)THEN
      IF(itread == 1)THEN
!       RSC 28-JUL-2023 UPDATE TROE STEP RATE DATA
        DO kstr = istr-5,istr
          valids = chkstr(parstr(kstr),lenstr(kstr),ichrno)
          IF(.NOT.valids)THEN
            errstr = 'Troe rate data format incorrect'
            CALL erhand(errstr,iefatl)
          END IF
        END DO
        READ(parstr(istr-5)(1:lenstr(istr-5)),*)rctroe(4,ntroe)
        READ(parstr(istr-4)(1:lenstr(istr-4)),*)rctroe(5,ntroe)
        READ(parstr(istr-3)(1:lenstr(istr-3)),*)rctroe(6,ntroe)
        READ(parstr(istr-2)(1:lenstr(istr-2)),*)rctroe(1,ntroe)
        READ(parstr(istr-1)(1:lenstr(istr-1)),*)rctroe(2,ntroe)
        READ(parstr(istr)(1:lenstr(istr)),*)rctroe(3,ntroe)
        itread = 2
      ELSE IF(itread == 2)THEN
!       RSC 28-JUL-2023 UPDATE TROE STEP RATE DATA
        DO kstr = istr-7,istr
          valids = chkstr(parstr(kstr),lenstr(kstr),ichrno)
          IF(.NOT.valids)THEN
            errstr = 'Troe rate data format incorrect'
            CALL erhand(errstr,iefatl)
          END IF
        END DO
        READ(parstr(istr-7)(1:lenstr(istr-7)),*)rctroe(7,ntroe)
        READ(parstr(istr-6)(1:lenstr(istr-6)),*)rctroe(8,ntroe)
        READ(parstr(istr-5)(1:lenstr(istr-5)),*)rctroe(9,ntroe)
        READ(parstr(istr-4)(1:lenstr(istr-4)),*)rctroe(10,ntroe)
        READ(parstr(istr-3)(1:lenstr(istr-3)),*)rctroe(11,ntroe)
        READ(parstr(istr-2)(1:lenstr(istr-2)),*)rctroe(13,ntroe)
        READ(parstr(istr-1)(1:lenstr(istr-1)),*)rctroe(13,ntroe)
        READ(parstr(istr)(1:lenstr(istr)),*)rctroe(14,ntroe)
        readtr = .false.
        itread = 0
      END IF
    ELSE IF(readsr)THEN
      IF(isread == 1)THEN
        DO kstr = istr-2,istr
          valids = chkstr(parstr(kstr),lenstr(kstr),ichrno)
          IF(.NOT.valids)THEN
            errstr = 'SRI rate data format incorrect'
            CALL erhand(errstr,iefatl)
          END IF
        END DO
        READ(parstr(istr-2)(1:lenstr(istr-2)),*)rcsrif(1,nsrif)
        READ(parstr(istr-1)(1:lenstr(istr-1)),*)rcsrif(2,nsrif)
        READ(parstr(istr)(1:lenstr(istr)),*)rcsrif(3,nsrif)
        isread = 2
      ELSE IF(isread == 2)THEN
        DO kstr = istr-4,istr
          valids = chkstr(parstr(kstr),lenstr(kstr),ichrno)
          IF(.NOT.valids)THEN
            errstr = 'SRI rate data format incorrect'
            CALL erhand(errstr,iefatl)
          END IF
        END DO
        READ(parstr(istr-4)(1:lenstr(istr-4)),*)rcsrif(4,nsrif)
        READ(parstr(istr-3)(1:lenstr(istr-3)),*)rcsrif(5,nsrif)
        READ(parstr(istr-2)(1:lenstr(istr-2)),*)rcsrif(6,nsrif)
        READ(parstr(istr-1)(1:lenstr(istr-1)),*)rcsrif(7,nsrif)
        READ(parstr(istr)(1:lenstr(istr)),*)rcsrif(8,nsrif)
        readsr = .false.
        isread = 0
      END IF
    ELSE IF(readot)THEN
!     RSC 28-JUL-2023 INTRODUCE OTHER STEP RATE DATA
      DO kstr = istr-2,istr
        valids = chkstr(parstr(kstr),lenstr(kstr),ichrno)
        IF(.NOT.valids)THEN
          errstr = 'Other rate data format incorrect'
          CALL erhand(errstr,iefatl)
        END IF
      END DO
      READ(parstr(istr-2)(1:lenstr(istr-2)),*)rcothr(1,nsrif)
      READ(parstr(istr-1)(1:lenstr(istr-1)),*)rcothr(2,nsrif)
      READ(parstr(istr)(1:lenstr(istr)),*)rcothr(3,nsrif)
      readot = .false.
    ELSE
      DO kstr = istr-2,istr
        valids = chkstr(parstr(kstr),lenstr(kstr),ichrno)
        IF(.NOT.valids)THEN
          errstr = 'Rate data format incorrect'
          CALL erhand(errstr,iefatl)
        END IF
      END DO
      READ(parstr(istr-2)(1:lenstr(istr-2)),*)rparam(1,nstep)
      READ(parstr(istr-1)(1:lenstr(istr-1)),*)rparam(2,nstep)
      READ(parstr(istr)(1:lenstr(istr)),*)rparam(3,nstep)
    END IF

!   SET FLAG FOR LINDEMANN FORM
    IF(parstr(istr+1)(1:1) == 'L')readln = .true.
!   SET FLAG AND LINE COUNTER FOR TROE FORMrue.
    IF(parstr(istr+1)(1:1) == 'T')THEN
      readtr = .true.
      itread = 1
    END IF
!   SET FLAG AND LINE COUNTER FOR SRI FORM
    IF(parstr(istr+1)(1:1) == 'S')THEN
      readsr = .true.
      isread = 1
    END IF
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

! NSTEP CONTAINS THE NUMBER OF STEPS IN THE REACTION MECHANISM

! NRTABL CONTAINS THE STEP-SPECIES TABLE FOR REACTANTS
!      ENTRY IS 0 IF SPECIES IS NOT INVOLVED IN THIS STEP
!            OR STOIC COEFF IF SPECIES IS A REACTANT IN THIS STEP

! NPTABL CONTAINS THE STEP-SPECIES TABLE FOR PRODUCTS
!      ENTRY IS 0 IF SPECIES IS NOT INVOLVED IN THIS STEP
!            OR STOIC COEFF IF SPECIES IS A PRODUCT IN THIS STEP

! MBLIST CONTAINS THE LIST OF STEPS INVOLVING THIRD BODIES
!      ENTRY IS 0 IF NO THIRD BODY IN THIS STEPHIRD BODIES
!            OR NO. OF THIRD BODY IN THIS STEP

! EFFY3B CONTAINS THE THIRD BODY EFFICIENCIES FOR EACH THIRD BODY

! MGLIST CONTAINS THE LIST OF STEPS INVOLVING GIBBS FUNCTION EVALUATION
!      ENTRY IS 0 IF NO GIBBS FUNCTION IN THIS STEP
!      ENTRY IS STEP NO OF THE GIBBS STEP THIS STEP

! MLLIST CONTAINS THE LIST OF STEPS INVOLVING LINDEMANN RATE PARAMETERS
!      ENTRY IS 0 IF NO LINDEMANN RATE PARAMETERS IN THIS STEP
!      ENTRY IS INDEX NO OF THE LINDEMANN STEPERS IN THIS STEP

! MTLIST CONTAINS THE LIST OF STEPS INVOLVING TROE RATE PARAMETERS
!      ENTRY IS 0 IF NO TROE RATE PARAMETERS IN THIS STEP
!      ENTRY IS INDEX NO OF THE TROE STEPERS IN THIS STEP

! MSLIST CONTAINS THE LIST OF STEPS INVOLVING SRI RATE PARAMETERS
!      ENTRY IS 0 IF NO SRI RATE PARAMETERS IN THIS STEP
!      ENTRY IS INDEX NO OF THE SRI STEPERS IN THIS STEP

! MOLIST CONTAINS THE LIST OF STEPS INVOLVING OTHER RATE PARAMETERS
!      ENTRY IS 0 IF NO OTHER RATE PARAMETERS IN THIS STEP
!      ENTRY IS INDEX NO OF THE OTHER STEPERS IN THIS STEP

! RPARAM CONTAINS THE REACTION RATE PARAMETERS FOR EACH STEP

! RCLIND CONTAINS THE LINDEMANN RATE PARAMETER DATA
!      FOR EACH LINDEMANN STEPN RATE PARAMETER DATA

! RCTROE CONTAINS THE TROE RATE PARAMETER DATA
!      FOR EACH TROE STEPE RATE PARAMETER DATA

! RCSRIF CONTAINS THE SRI RATE PARAMETER DATA
!      FOR EACH SRI STEPI RATE PARAMETER DATA

! RCOTHR CONTAINS THE OTHER RATE PARAMETER DATA
!      FOR EACH OTHER STEPR RATE PARAMETER DATA

! =============================================================================


RETURN
END SUBROUTINE ppmmec
