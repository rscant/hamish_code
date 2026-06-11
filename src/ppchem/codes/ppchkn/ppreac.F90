SUBROUTINE ppreac(parstr,lenstr,numstr,nrpspc,nlspec,clspec,nmspec,irstat)

! *****************************************************************************

! PPREAC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! PROCESSES REACTION DATA FOR PPCHKN
! REACTION STEP DESCRIPTION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use com_ppchkn
! -----------------------------------------------------------------------------


! PARAMETER
! =========
DOUBLE PRECISION tottol
PARAMETER(tottol = 1.0D-6)

INTEGER nlinmx,nspsmx,neltmx
PARAMETER(nlinmx = 1000, nspsmx = 25, neltmx = 30)


! EXTERNAL FUNCTIONS
! ==================
LOGICAL :: chkstr
EXTERNAL chkstr


! ARGUMENTS
! =========
CHARACTER (LEN=*) :: parstr(nstrmx)
INTEGER           :: lenstr(nstrmx)
INTEGER           :: numstr
INTEGER           :: nrpspc(nssmax)
INTEGER           :: nlspec(nssmax)
DOUBLE PRECISION  :: clspec(nssmax)
INTEGER           :: nmspec
INTEGER           :: irstat(nrstmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: totelm(neltmx,2)
DOUBLE PRECISION :: coefst

INTEGER :: notelm(neltmx)
INTEGER :: n3spec(2)
INTEGER :: ispec,ielem,jelem,jchar,jchar1,jchar2,jchar3,jstr
INTEGER :: lenchk,lenres,lenspc
INTEGER :: ir3bdy(2),ir3bpd(2),ir3bps(2),irelec,irphot
INTEGER :: isspec,ir3num,irpspc

CHARACTER (LEN=nlinmx) :: streac
CHARACTER (LEN=nspsmx) :: strspc
CHARACTER (LEN=nspsmx) :: strchk
CHARACTER (LEN=50) :: errstr

LOGICAL :: flgspc


! BEGIN
! =====

! =============================================================================

! INITIALISE REACTION STRING
DO jchar = 1,nlinmx
  streac(jchar:jchar) = ' '
END DO

! CONCATENATE SUBSTRINGS
jchar2 = lenstr(1)
streac(1:jchar2) = parstr(1)(1:lenstr(1))
jchar1 = jchar2
DO jstr = 2,numstr-3
  jchar2 = jchar1 + lenstr(jstr)
  streac(1:jchar2) = streac(1:jchar1)//parstr(jstr)(1:lenstr(jstr))
  jchar1 = jchar2
END DO
lenres = jchar1

! =============================================================================

! INITIALISE
jchar1 = 1
jchar2 = 0
jchar3 = 0
isspec = 0
irpspc = 1
irstat = 0
ir3num = 0
ir3bdy(1) = 0
ir3bdy(2) = 0
ir3bpd(1) = 0
ir3bpd(2) = 0
ir3bps(1) = 0
ir3bps(2) = 0
irelec = 0
irphot = 0
ispec = 0

! PARSE THE REACTION STRING
DO

! -----------------------------------------------------------------------------

! CHECK THE CURRENT CHARACTER
  SELECT CASE (streac(jchar1:jchar1))

!   ---------------------------------------------------------------------------

!   CHECK FOR DELIMITER '+'
    CASE ('+')

!     READ AHEAD
      jchar = jchar1 + 1
      IF(jchar <= lenres)THEN

!       CHECK AHEAD FOR START OF NEXT SPECIES STRING
        flgspc = (streac(jchar:jchar) >= "0")
        flgspc = flgspc.AND.(streac(jchar:jchar) <= "9")
        flgspc = flgspc.OR.(streac(jchar:jchar) /= "+")
        flgspc = flgspc.OR.(streac(jchar:jchar) /= "=")
        flgspc = flgspc.OR.(streac(jchar:jchar) /= ")")
        IF(flgspc)THEN

!         POSSIBLE NEXT SPECIES STRING FOUND
!         CHECK CURRENT SPECIES STRING
          lenspc = jchar2
          IF(lenspc == 0)THEN
            jchar1 = jchar1 + 1
          ELSE
            CALL pareac(strspc,lenspc,ispec,coefst)
            IF(ispec > 0)THEN
!             SPECIES FOUND
              isspec = isspec + 1
              nlspec(isspec) = ispec
              clspec(isspec) = coefst
              nrpspc(isspec) = irpspc
              jchar2 = 0
              IF(ispec == nselec)THEN
!               ELECTRON FOUND
                irstat(3) = nrelec
                irelec = irelec + 1
              ENDIF
            ELSE IF(ispec == -1)THEN
!             STANDARD THIRD BODY FOUND
              irstat(2) = nr3bdy
              ir3num = ir3num + 1
              ir3bdy(irpspc) = ir3bdy(irpspc) + 1
              jchar2 = 0
            ELSE IF(ispec == -2)THEN
!             PHOTON FOUND
              irstat(4) = nrphot
              irphot = irphot + 1
              jchar2 = 0
            ELSE
!             CURRENT SPECIES NOT FOUND: NOT A DELIMITER
              jchar2 = jchar2 + 1
              IF(jchar2 <= nspsmx)THEN
                strspc(jchar2:jchar2) = streac(jchar1:jchar1)
              ELSE
                errstr = 'REACTION data: syntax error near "+" :'
                CALL erline(errstr,ilread,iefatl)
              END IF
            END IF
          END IF
!         CHECK CURRENT SPECIES STRING

        ELSE

!         NEXT SPECIES NOT FOUND: NOT A DELIMITER
          jchar2 = jchar2 + 1
          IF(jchar2 <= nspsmx)THEN
            strspc(jchar2:jchar2) = streac(jchar1:jchar1)
          ELSE
            errstr = 'REACTION data: syntax error near "+" :'
            CALL erline(errstr,ilread,iefatl)
          END IF

        END IF
!       CHECK AHEAD FOR START OF NEXT SPECIES STRING

      ENDIF
!     READ AHEAD

!   CHECK FOR DELIMITER '+'

!   ---------------------------------------------------------------------------

!   CHECK FOR DELIMITER '='
    CASE ('=')

!     READ AHEAD
      jchar = jchar1 + 1
      IF(jchar <= lenres)THEN

!       CHECK AHEAD FOR DELIMITER '=>'
        IF(streac(jchar1:jchar) == '=>')THEN

!         POSSIBLE DELIMITER '=>' FOUND
!         CHECK CURRENT SPECIES STRING
          lenspc = jchar2
          IF(lenspc == 0)THEN
            irstat(1) = nrirev
            irpspc = 2
            jchar1 = jchar1 + 1
          ELSE
            CALL pareac(strspc,lenspc,ispec,coefst)
            IF(ispec > 0)THEN
!             SPECIES FOUND
              isspec = isspec + 1
              nlspec(isspec) = ispec
              clspec(isspec) = coefst
              nrpspc(isspec) = irpspc
              irstat(1) = nrirev
              irpspc = 2
              jchar1 = jchar1 + 1
              jchar2 = 0
              IF(ispec == nselec)THEN
!               ELECTRON FOUND
                irstat(3) = nrelec
                irelec = irelec + 1
              ENDIF
            ELSE IF(ispec == -1)THEN
!             STANDARD THIRD BODY FOUND
              irstat(1) = nrirev
              irstat(2) = nr3bdy
              ir3num = ir3num + 1
              ir3bdy(irpspc) = ir3bdy(irpspc) + 1
              irpspc = 2
              jchar1 = jchar1 + 1
              jchar2 = 0
            ELSE IF(ispec == -2)THEN
!             PHOTON FOUND
              irstat(1) = nrirev
              irstat(4) = nrphot
              irphot = irphot + 1
              jchar2 = 0
            ELSE
!             CURRENT SPECIES NOT FOUND: NOT A DELIMITER
              jchar2 = jchar2 + 1
              IF(jchar2 <= nspsmx)THEN
                strspc(jchar2:jchar2) = streac(jchar1:jchar1)
              ELSE
                errstr = 'REACTION data: syntax error near "=" :'
                CALL erline(errstr,ilread,iefatl)
              END IF
            END IF
          END IF
!         CHECK CURRENT SPECIES STRING

        ELSE

!         POSSIBLE DELIMITER '=' FOUND
!         CHECK AHEAD FOR START OF NEXT SPECIES STRING
          flgspc = (streac(jchar:jchar) >= "0")
          flgspc = flgspc.AND.(streac(jchar:jchar) <= "9")
          flgspc = flgspc.OR.(streac(jchar:jchar) /= "+")
          flgspc = flgspc.OR.(streac(jchar:jchar) /= "=")
          IF(flgspc)THEN

!           CHECK CURRENT SPECIES STRING
            lenspc = jchar2
!            IF(lenspc > 0)THEN
            IF(lenspc == 0)THEN
              irstat(1) = nrgibb
              irpspc = 2
!              jchar1 = jchar1 + 1
            ELSE
              CALL pareac(strspc,lenspc,ispec,coefst)
              IF(ispec > 0)THEN
!               SPECIES FOUND
                isspec = isspec + 1
                nlspec(isspec) = ispec
                clspec(isspec) = coefst
                nrpspc(isspec) = irpspc
                irstat(1) = nrgibb
                irpspc = 2
                jchar2 = 0
                IF(ispec == nselec)THEN
!                 ELECTRON FOUND
                  irstat(3) = nrelec
                  irelec = irelec + 1
                ENDIF
              ELSE IF(ispec == -1)THEN
!               STANDARD THIRD BODY FOUND
                irstat(1) = nrgibb
                irstat(2) = nr3bdy
                ir3num = ir3num + 1
                ir3bdy(irpspc) = ir3bdy(irpspc) + 1
                irpspc = 2
                jchar2 = 0
              ELSE IF(ispec == -2)THEN
!               PHOTON FOUND
                irstat(1) = nrgibb
                irstat(4) = nrphot
                irphot = irphot + 1
                jchar2 = 0
              ELSE
!               CURRENT SPECIES NOT FOUND: NOT A DELIMITER
                jchar2 = jchar2 + 1
                IF(jchar2 <= nspsmx)THEN
                  strspc(jchar2:jchar2) = streac(jchar1:jchar1)
                ELSE
                  errstr = 'REACTION data: syntax error near "=" :'
                  CALL erline(errstr,ilread,iefatl)
                END IF
              END IF
            END IF
!           CHECK CURRENT SPECIES STRING

          ELSE

!           NEXT SPECIES NOT FOUND: NOT A DELIMITER
            jchar2 = jchar2 + 1
            IF(jchar2 <= nspsmx)THEN
              strspc(jchar2:jchar2) = streac(jchar1:jchar1)
            ELSE
              errstr = 'REACTION data: syntax error near "=" :'
              CALL erline(errstr,ilread,iefatl)
            END IF

          END IF
!         CHECK AHEAD FOR START OF NEXT SPECIES STRING

        END IF
!       CHECK AHEAD FOR DELIMITER '=>'

      ENDIF
!     READ AHEAD

!   CHECK FOR DELIMITER '='

!   ---------------------------------------------------------------------------

!   CHECK FOR DELIMITER '<'
    CASE ('<')

!     READ AHEAD
      jchar = jchar1 + 2
      IF(jchar <= lenres)THEN

!       CHECK AHEAD FOR DELIMITER '<=>'
        IF(streac(jchar1:jchar) == '<=>')THEN

!         POSSIBLE DELIMITER '<=>' FOUND
!         CHECK CURRENT SPECIES STRING
          lenspc = jchar2
          IF(lenspc == 0)THEN
            irstat(1) = nrgibb
            irpspc = 2
            jchar1 = jchar1 + 2
          ELSE
            CALL pareac(strspc,lenspc,ispec,coefst)
            IF(ispec > 0)THEN
!             SPECIES FOUND
              isspec = isspec + 1
              nlspec(isspec) = ispec
              clspec(isspec) = coefst
              nrpspc(isspec) = irpspc
              irstat(1) = nrgibb
              irpspc = 2
              jchar1 = jchar1 + 2
              jchar2 = 0
              IF(ispec == nselec)THEN
!               ELECTRON FOUND
                irstat(3) = nrelec
                irelec = irelec + 1
              ENDIF
            ELSE IF(ispec == -1)THEN
!             STANDARD THIRD BODY FOUND
              irstat(1) = nrgibb
              irstat(2) = nr3bdy
              ir3num = ir3num + 1
              ir3bdy(irpspc) = ir3bdy(irpspc) + 1
              irpspc = 2
              jchar1 = jchar1 + 2
              jchar2 = 0
            ELSE IF(ispec == -2)THEN
!             PHOTON FOUND
              irstat(1) = nrgibb
              irstat(4) = nrphot
              irphot = irphot + 1
              irpspc = 2
              jchar2 = 0
            ELSE
!             CURRENT SPECIES NOT FOUND: NOT A DELIMITER
              jchar2 = jchar2 + 1
              IF(jchar2 <= nspsmx)THEN
                strspc(jchar2:jchar2) = streac(jchar1:jchar1)
              ELSE
                errstr = 'REACTION data: syntax error near "<" :'
                CALL erline(errstr,ilread,iefatl)
              END IF
            END IF
          END IF
!         CHECK CURRENT SPECIES STRING

        ELSE

!         NEXT SPECIES NOT FOUND: NOT A DELIMITER
          jchar2 = jchar2 + 1
          IF(jchar2 <= nspsmx)THEN
            strspc(jchar2:jchar2) = streac(jchar1:jchar1)
          ELSE
            errstr = 'REACTION data: syntax error near "<" :'
            CALL erline(errstr,ilread,iefatl)
          END IF
        END IF
!       CHECK AHEAD FOR DELIMITER '<=>'

      ELSE

!       END OF STRING (MINUS ONE): NOT A DELIMITER
        jchar2 = jchar2 + 1
        IF(jchar2 <= nspsmx)THEN
          strspc(jchar2:jchar2) = streac(jchar1:jchar1)
        ELSE
          errstr = 'REACTION data: syntax error near "<" :'
          CALL erline(errstr,ilread,iefatl)
        END IF

      END IF
!     READ AHEAD

!   CHECK FOR DELIMITER '<'

!   ---------------------------------------------------------------------------

!   CHECK FOR DELIMITER '('
    CASE ('(')

!     READ AHEAD
      jchar = jchar1 + 1
      IF(jchar <= lenres)THEN

!       CHECK AHEAD FOR DELIMITER '(+'
        IF(streac(jchar:jchar) == '+')THEN

!         READ FURTHER AHEAD
          jchar = jchar + 1
          IF(jchar <= lenres)THEN

!           CHECK AHEAD FOR DELIMITER ')'
            jchar3 = 0
            DO WHILE (streac(jchar:jchar) /= ')')
              jchar3 = jchar3 + 1
              IF(jchar3 <= nspsmx)THEN
                strchk(jchar3:jchar3) = streac(jchar:jchar)
              ELSE
                errstr = 'REACTION data: syntax error near "(+" :'
                CALL erline(errstr,ilread,iefatl)
              END IF
              jchar = jchar + 1
              IF(jchar > lenres)EXIT
            END DO
            IF(jchar <= lenres)THEN
!             CHECK FOR THIRD BODY
              lenchk = jchar3
              CALL pareac(strchk,lenchk,ispec,coefst)
              IF(ispec > 0)THEN
!               SINGLE SPECIES THIRD BODY FOUND
                i3spec = isspec + 1
!                nlspec(isspec) = ispec
!                clspec(isspec) = coefst
!                nrpspc(isspec) = irpspc
                irstat(2) = nr3bps + n3spec(1)
                n3spec(irpspc) = ispec
                ir3num = ir3num + 1
                ir3bps(irpspc) = ir3bps(irpspc) + 1
                jchar1 = jchar1 + jchar3  + 2
              ELSE IF(ispec == -1)THEN
!               PRESSURE-DEPENDENT STANDARD THIRD BODY FOUND
                irstat(2) = nr3bpd
                ir3num = ir3num + 1
                ir3bpd(irpspc) = ir3bpd(irpspc) + 1
                jchar1 = jchar1 + jchar3 + 2
              ELSE
!               NO THIRD BODY FOUND: NO DELIMITER
                jchar2 = jchar2 + 1
                IF(jchar2 <= nspsmx)THEN
                  strspc(jchar2:jchar2) = streac(jchar1:jchar1)
                ELSE
                  errstr = 'REACTION data: syntax error near "(" :'
                  CALL erline(errstr,ilread,iefatl)
                END IF
              END IF
!             CHECK FOR THIRD BODY

!             CHECK CURRENT SPECIES STRING
              lenspc = jchar2
              CALL pareac(strspc,lenspc,ispec,coefst)
              IF(ispec > 0)THEN
!               SPECIES FOUND
                isspec = isspec + 1
                nlspec(isspec) = ispec
                clspec(isspec) = coefst
                nrpspc(isspec) = irpspc
                jchar2 = 0
                IF(ispec == nselec)THEN
!                 ELECTRON FOUND
                  irstat(3) = nrelec
                  irelec = irelec + 1
                ENDIF
              ELSE IF(ispec == -1)THEN
!               STANDARD THIRD BODY FOUND
                irstat(2) = nr3bdy
                ir3num = ir3num + 1
                ir3bdy(irpspc) = ir3bdy(irpspc) + 1
                jchar2 = 0
              ELSE IF(ispec == -2)THEN
!               PHOTON FOUND
                irstat(4) = nrphot
                irphot = irphot + 1
                jchar2 = 0
              ELSE
!               CURRENT SPECIES NOT FOUND: NOT A DELIMITER
                jchar2 = jchar2 + 1
                IF(jchar2 <= nspsmx)THEN
                  strspc(jchar2:jchar2) = streac(jchar1:jchar1)
                ELSE
                  errstr = 'REACTION data: syntax error near "(" :'
                  CALL erline(errstr,ilread,iefatl)
                END IF
              END IF
  !           CHECK CURRENT SPECIES STRING

            END IF
!           CHECK AHEAD FOR DELIMITER ')'

          ELSE

            jchar2 = jchar2 + 1
            IF(jchar2 <= nspsmx)THEN
              strspc(jchar2:jchar2) = streac(jchar1:jchar1)
            ELSE
              errstr = 'REACTION data: syntax error near "(" :'
              CALL erline(errstr,ilread,iefatl)
            END IF

          END IF
!         READ FURTHER AHEAD

        ELSE

!         DELIMITER '(+' NOT FOUND: NO DELIMITER
          jchar2 = jchar2 + 1
          IF(jchar2 <= nspsmx)THEN
            strspc(jchar2:jchar2) = streac(jchar1:jchar1)
          ELSE
            errstr = 'REACTION data: syntax error near "(" :'
            CALL erline(errstr,ilread,iefatl)
          END IF

        END IF
!       CHECK AHEAD FOR DELIMITER '(+'

      END IF
!     READ AHEAD

!   CHECK FOR DELIMITER '('

!   ---------------------------------------------------------------------------

!   NO DELIMITER
    CASE DEFAULT
      jchar2 = jchar2 + 1
      strspc(jchar2:jchar2) = streac(jchar1:jchar1)
      IF(jchar2 <= nspsmx)THEN
        strspc(jchar2:jchar2) = streac(jchar1:jchar1)
      ELSE
        errstr = 'REACTION data: syntax error'
        CALL erline(errstr,ilread,iefatl)
      END IF
!   NO DELIMITER

!   ---------------------------------------------------------------------------

  END SELECT
! CHECK THE CURRENT CHARACTER

! -----------------------------------------------------------------------------

! CHECK FOR END OF REACTION STRING
  IF(jchar1 == lenres)THEN

!   CHECK CURRENT SPECIES STRING
    lenspc = jchar2
    IF(lenspc > 0)THEN
      CALL pareac(strspc,lenspc,ispec,coefst)
      IF(ispec > 0)THEN
!       SPECIES FOUND
        isspec = isspec + 1
        nlspec(isspec) = ispec
        clspec(isspec) = coefst
        nrpspc(isspec) = irpspc
        IF(ispec == nselec)THEN
!         ELECTRON FOUND
          irstat(3) = nrelec
          irelec = irelec + 1
        ENDIF
      ELSE IF(ispec == -1)THEN
!       STANDARD THIRD BODY FOUND
        irstat(2) = nr3bdy
        ir3num = ir3num + 1
        ir3bdy(irpspc) = ir3bdy(irpspc) + 1
      ELSE IF(ispec == -2)THEN
!       PHOTON FOUND
        irstat(4) = nrphot
        irphot = irphot + 1
        jchar2 = 0
      ELSE
        errstr = 'REACTION data: reaction string syntax error'
        CALL erline(errstr,ilread,iefatl)
      END IF
    END IF
!   CHECK CURRENT SPECIES STRING
    nmspec = isspec
    EXIT

  ELSE

!   NOT THE END: READ ON
    jchar1 = jchar1 + 1

  END IF
! CHECK END OF REACTION STRING

END DO
! PARSE THE REACTION STRING

! =============================================================================

! SANITY CHECKS
DO ielem = 1,neltmx
  totelm(ielem,1) = zero
  totelm(ielem,2) = zero
END DO

numelm = 1
ispec = nlspec(1)
notelm(1) = nspelm(1,ispec)
DO isspec = 1, nmspec
  ispec = nlspec(isspec)
  irpspc = nrpspc(isspec)
  DO jelem = 1,nselem(ispec)
    ielem = nspelm(jelem,ispec)
    kelem = 1
    DO WHILE (kelem <= numelm)
      IF(ielem == notelm(kelem))THEN
        totelm(kelem,irpspc) = totelm(kelem,irpspc)  &
                             + aspelm(jelem,ispec)*clspec(isspec)
        EXIT
      END IF
      kelem = kelem + 1
    END DO
    IF(kelem > numelm)THEN
      numelm = numelm + 1
      notelm(numelm) = nspelm(jelem,ispec)
      totelm(numelm,irpspc) = totelm(numelm,irpspc)  &
                            + aspelm(jelem,ispec)*clspec(isspec)
    END IF
  END DO
END DO

DO jelem = 1, numelm
  IF(ABS(totelm(jelem,1) - totelm(jelem,2)).GE.tottol)THEN
          errstr = 'REACTION data: element imbalance:'
    CALL erline(errstr,ilread,iefatl)
  END IF
END DO

IF(irstat(2) == nr3bdy)THEN
  IF((ir3num /= 2).OR.(ir3bdy(1) /= 1).OR.(ir3bdy(2) /= 1))THEN
    errstr = 'REACTION data: standard 3rd body imbalance:'
    CALL erline(errstr,ilread,iefatl)
  END IF
END IF

IF(irstat(2) == nr3bpd)THEN
  IF((ir3num /= 2).OR.(ir3bpd(1) /= 1).OR.(ir3bpd(2) /= 1))THEN
    errstr = 'REACTION data: P-dependent 3rd body imbalance:'
    CALL erline(errstr,ilread,iefatl)
  END IF
END IF

IF(irstat(2) >= nr3bps)THEN
  IF((ir3num /= 2).OR.(ir3bps(1) /= 1).OR.(ir3bps(2) /= 1))THEN
    errstr = 'REACTION data: P-dep 3rd body species imbalance:'
    CALL erline(errstr,ilread,iefatl)
  END IF
  IF(n3spec(1) /= n3spec(2))THEN
    errstr = 'REACTION data: P-dep 3rd body species mismatch:'
    CALL erline(errstr,ilread,iefatl)
  END IF
END IF

! =============================================================================

RETURN


END SUBROUTINE ppreac
