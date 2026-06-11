SUBROUTINE ppthin(ncfile,flnspc,ntspec,fldbas,fltall)

! *****************************************************************************

! PPTHIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! PREPROCESSES THERMO DATA FOR PPCHKN
! BY READING EITHER THE MECHANISM FILE OR THE THERMO DATABASE FILE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use com_ppchkn
! -----------------------------------------------------------------------------


! EXTERNAL FUNCTIONS
! ==================
CHARACTER*50 :: allcap
EXTERNAL allcap
INTEGER :: elmchk
EXTERNAL elmchk
LOGICAL :: chkstr
EXTERNAL chkstr


! PARAMETERS
! ==========
CHARACTER*12 errsth
PARAMETER(errsth = 'THERMO data:')
CHARACTER*21 errsdb
PARAMETER(errsdb = 'THERMO database file:')


! ARGUMENTS
! =========
INTEGER :: ncfile
LOGICAL :: flnspc(nspcmx)
INTEGER :: ntspec
LOGICAL :: fldbas,fltall


! LOCAL DATA
! ==========
DOUBLE PRECISION elmatm(5)
DOUBLE PRECISION tdntlo,tdntmd,tdnthi
INTEGER :: lenstr(nstrmx)
INTEGER :: lenloc(5)
INTEGER :: lentmp
INTEGER :: nparse,iparse
INTEGER :: numstr,istotl
INTEGER :: ilthrm,ilbloc,ilterr
INTEGER :: ispec,jspec,jelem,kelem,nelmth,jchar,linnum,lenchk,lenerr

CHARACTER (LEN=80) :: aline
CHARACTER (LEN=50) :: parstr(nstrmx)
CHARACTER (LEN=50) :: capstr
CHARACTER (LEN=50) :: errstr
CHARACTER (LEN=20) :: symchk
CHARACTER (LEN=2)  :: elmloc(5)
CHARACTER (LEN=2)  :: elmtmp

LOGICAL :: valids,flthrm,flspec,flgood


! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------
ilthrm = 0
ilbloc = 0
ispec = 0
flthrm = .false.
fltall = .false.
flgood = .false.
IF(fldbas)THEN
  lenerr = 21
  errstr(1:lenerr) = errsdb
ELSE
  lenerr = 12
  errstr(1:lenerr) = errsth
ENDIF
nselec = 0

! =============================================================================

! RUN THROUGH THE THERMO DATA
! ---------------------------
DO

! READ A LINE
  READ(ncfile,'(A)',END=1010)aline
  nparse = LEN_TRIM(aline)
  IF(fldbas)THEN
    ilthrm = ilthrm + 1
    ilterr = ilthrm
  ELSE
    ilread = ilread + 1
    ilterr = ilread
  ENDIF

! CHECK FOR BLANK LINE AND IGNORE
  IF(nparse > 0)THEN

!   CHECK FOR COMMENT AND IGNORE
    iparse = 0
    DO WHILE (iparse < nparse)
      iparse = iparse + 1
      IF(aline(iparse:iparse) == '!')THEN
        nparse = iparse - 1
        EXIT
      END IF
    END DO
!   CHECK FOR COMMENTS AND IGNORE

  END IF
! CHECK FOR BLANK LINE AND IGNORE

! CHECK AGAIN FOR BLANK LINE
  IF(nparse > 0)THEN

!   LINE HAS SOME CONTENT
    ilcont = ilcont + 1

!   PARSE THE LINE
    CALL parthr(aline,nparse,nstrmx,lenstr,parstr,numstr,istotl)

!   CHECK THE FIRST STRING FOR CHARACTER STRING
    flgood = .false.
    valids = chkstr(parstr(1),lenstr(1),ichars)
    IF(valids)THEN

!     CHECK FOR KEYWORD
      lencap = lenstr(1)
      capstr(1:lencap) = allcap(parstr(1),lenstr(1))
      IF((lencap == 6).AND.(capstr(1:lencap) == 'THERMO'))THEN

        flgood = .true.
        flthrm = .true.
!       CHECK REST OF LINE
        IF(numstr == 2)THEN
          lencap = lenstr(2)
          capstr(1:lencap) = allcap(parstr(2),lenstr(2))
          IF((lencap == 3).AND.(capstr(1:lencap) == 'ALL'))THEN
!           ALL THERMO DATA TO BE PROVIDED IN THE MECHANISM FILE
            fltall = .true.
          ELSE
            errstr = errstr(1:lenerr)//'error on first line:'
            CALL erline(errstr,ilterr,iefatl)
          END IF
        ENDIF
!       CHECK REST OF LINE

      ELSE IF((lencap == 3).AND.(capstr(1:lencap) == 'END'))THEN

!       END OF THERMO DATA
        flgood = .true.
        ilbloc = 0
        EXIT
      
      ELSE IF(((lencap == 9).AND.(capstr(1:lencap) == 'REACTIONS'))  &
             .OR.((lencap == 4).AND.(capstr(1:lencap) == 'REAC')))THEN

!       END OF THERMO DATA
        flgood = .true.
        ilbloc = 0
        BACKSPACE(ncfile)
        ilread = ilread - 1
        EXIT

      END IF
!     CHECK FOR KEYWORD

    END IF
!   CHECK THE FIRST STRING FOR CHARACTER STRING

!   CHECK THE FIRST STRING FOR NUMERICAL DATA
    valids = chkstr(parstr(1),lenstr(1),ichrno)
    IF(valids)THEN

!     CHECK FOR PREVIOUS THERMO KEYWORD
      IF(flthrm)THEN

        flgood = .true.
        IF(numstr == 3)THEN
          READ(parstr(1),*)tdntlo
          READ(parstr(2),*)tdntmd
          READ(parstr(3),*)tdnthi
        ELSE
          errstr = errstr(1:lenerr)//'error in default T-intervals:'
          CALL erline(errstr,ilterr,iefatl)
        ENDIF
        flthrm = .false.

      ELSE
      
!       POSSIBLE LINE OF THERMO DATA
        flgood = .true.
        IF(ilbloc > 0)THEN
        ilbloc = ilbloc + 1
        READ(parstr(numstr),*)linnum
        IF(linnum == ilbloc)THEN
          IF(linnum == 2)THEN
            DO ic = 1,5
              READ(parstr(ic),*)acofcp(ic,2,ispec)
            END DO
          ELSE IF(linnum == 3)THEN
            READ(parstr(1),*)acofcp(6,2,ispec)
            READ(parstr(2),*)acofcp(7,2,ispec)
            READ(parstr(3),*)acofcp(1,1,ispec)
            READ(parstr(4),*)acofcp(2,1,ispec)
            READ(parstr(5),*)acofcp(3,1,ispec)
          ELSE IF(linnum == 4)THEN
            READ(parstr(1),*)acofcp(4,1,ispec)
            READ(parstr(2),*)acofcp(5,1,ispec)
            READ(parstr(3),*)acofcp(6,1,ispec)
            READ(parstr(4),*)acofcp(7,1,ispec)
            ilbloc = 0
          ELSE
            errstr = errstr(1:lenerr)//'mismatched line number:'
            CALL erline(errstr,ilterr,iefatl)
          END IF
        ELSE
          errstr = errstr(1:lenerr)//'error at start of line:'
          CALL erline(errstr,ilterr,iefatl)
        END IF

      END IF
      END IF
!     CHECK FOR PREVIOUS THERMO KEYWORD

    END IF
!   CHECK THE FIRST STRING FOR NUMERICAL DATA

!   CHECK THE FIRST STRING FOR SPECIES NAME
    flspec = .NOT.flgood
    flspec = flspec.AND.(lenstr(1) >= 1).AND.(lenstr(1) <= nspsym)
    flspec = flspec.AND.((parstr(1)(1:1) <= "0").OR.(parstr(1)(1:1) >= "9"))
    flspec = flspec.AND.(parstr(1)(1:1) /= "+")
    flspec = flspec.AND.(parstr(1)(1:1) /= "=")
    IF(flspec)THEN

!     POSSIBLE SPECIES NAME
      flgood = .true.

!     CHECK LINE NUMBER
      READ(parstr(numstr)(lenstr(numstr):lenstr(numstr)),*)linnum
      IF(linnum /= 1)THEN
        errstr = errstr(1:lenerr)//'incorrect line number:'
        CALL erline(errstr,ilterr,iefatl)
      END IF
        
!     EXTRACT THE SPECIES NAME
      jchar = 1
      DO WHILE (jchar <= nspsym)
        IF(parstr(1)(jchar:jchar) == ' ')EXIT
        symchk(jchar:jchar) = parstr(1)(jchar:jchar)
        jchar = jchar + 1
      END DO
      IF(jchar > nspsym)THEN
        errstr = errstr(1:lenerr)//'species name too long:'
        CALL erline(errstr,ilterr,iefatl)
      END IF
      lenchk = jchar - 1

!     COMPARE WITH SPECIES LIST
      ispec = 0
      jspec = 0
      DO WHILE (jspec < nspec)

        jspec = jspec + 1
        IF((lenchk == lensym(jspec))  &
        .AND.(symchk(1:lenchk) == spcsym(jspec)(1:lensym(jspec))))THEN
          ispec = jspec
          EXIT
        END IF
   
      END DO

      IF(ispec > 0)THEN

!       SPECIES IS IN THE LIST
!       CHECK FOR PREEXISTING THERMO DATA
        IF(flnspc(ispec))THEN

!         THERMO DATA ALREADY PROCESSED FOR THIS SPECIES
          errstr = errstr(1:lenerr)//'duplicated species ignored:'
          CALL erline(errstr,ilterr,iewarn)

        ELSE

!         NEW SPECIES THERMO DATA
          flnspc(ispec) = .true.
          ntspec = ntspec + 1
          ilbloc = ilbloc + 1

!         FIRST LINE: REPARSE USING CHEMKIN FIXED FORMAT
          parstr(1)(1:18) = aline(1:18)
          parstr(2)(1:6)  = aline(19:24)
          parstr(3)(1:5)  = aline(25:29)
          parstr(4)(1:5)  = aline(30:34)
          parstr(5)(1:5)  = aline(35:39)
          parstr(6)(1:5)  = aline(40:44)
          parstr(7)(1:1)  = aline(45:45)
          parstr(8)(1:10) = aline(46:55)
          parstr(9)(1:10) = aline(56:65)
          parstr(10)(1:8) = aline(66:73)
          parstr(11)(1:5) = aline(74:79)
          parstr(12)(1:1) = aline(80:80)
          IF(parstr(12)(1:1) /= '1')THEN
            errstr = errstr(1:lenerr)//'incorrect line number 1:'
            CALL erline(errstr,ilterr,iefatl)
          END IF

!         FIRST LINE: ELEMENTS
          jelem = 0
          DO kelem = 1,4
            IF(parstr(2+kelem)(1:2) /= '  ')THEN
              IF(parstr(2+kelem)(3:5) /= '  ')THEN
                jelem = jelem + 1
                lentmp = 5
                capstr(1:lentmp) = allcap(parstr(2+kelem),lentmp)
                READ(capstr(1:2),'(A)')elmtmp
                elmtmp = ADJUSTL(elmtmp)
                lentmp = LEN_TRIM(elmtmp)
                elmloc(jelem)(1:lentmp) = elmtmp(1:lentmp)
                lenloc(jelem) = lentmp
                READ(capstr(3:5),*,ERR=2010)elmatm(jelem)
              ELSE
                errstr = errstr(1:lenerr)//'element number not provided:'
                CALL erline(errstr,ilterr,iefatl)
              END IF
            END IF
          END DO
          IF(parstr(11)(1:2) /= '  ')THEN
            IF(parstr(11)(3:5) /= '  ')THEN
              jelem = jelem + 1
              lentmp = 5
              capstr(1:lentmp) = allcap(parstr(11),lentmp)
              READ(capstr(1:2),'(A)')elmtmp
              elmtmp = ADJUSTL(elmtmp)
              lentmp = LEN_TRIM(elmtmp)
              elmloc(jelem)(1:lentmp) = elmtmp(1:lentmp)
              lenloc(jelem) = lentmp
              READ(capstr(3:5),*,ERR=2010)elmatm(jelem)
            END IF
          END IF
          nelmth = jelem
          wmolar(ispec) = zero
          nselem(ispec) = 0
          IF(nelmth > 0)THEN
            DO kelem = 1,nelmth
              jelem = elmchk(elmloc(kelem)(1:2),lenloc(kelem),nelem)
              IF(jelem > 0)THEN
                wmolar(ispec) = wmolar(ispec) + elmmas(jelem)*elmatm(kelem)
                nspelm(kelem,ispec) = jelem
                aspelm(kelem,ispec) = elmatm(kelem)
                nselem(ispec) = nselem(ispec) + 1
              ELSE
                errstr = errstr(1:lenerr)//'element not in list:'
                CALL erline(errstr,ilterr,iefatl)
              END IF
            END DO

!           CHECK WHETHER SPECIES IS AN ELECTRON
            IF((nselem(ispec) == 1).AND.(nspelm(1,ispec) == 102))THEN
              IF(nselec == 0)THEN
                nselec = ispec
              ELSE
                errstr = errstr(1:lenerr)//'multiple electron species:'
                CALL erline(errstr,ilterr,iefatl)
              END IF
            ENDIF
          ELSE
            errstr = errstr(1:lenerr)//'no elements specified:'
            CALL erline(errstr,ilterr,iefatl)
          END IF

!         FIRST LINE: TEMPERATURE INTERVALS FOR CP DATA
          ntint(ispec) = 2
          DO itint = 1,ntint(ispec)
            ncofcp(itint,ispec) = 7
          END DO
          READ(parstr(8)(1:10),*)tintlo(1,ispec)
          READ(parstr(9)(1:10),*)tinthi(2,ispec)
          IF(parstr(10) /= '        ')THEN
            READ(parstr(10)(1:8),*)tinthi(1,ispec)
          ELSE
            tinthi(1,ispec) = tdntmd
          END IF
          tintlo(2,ispec) = tinthi(1,ispec)

        ENDIF
          
      ELSE

!       SPECIES NOT IN THE LIST: IGNORE
        ilbloc = 0

      END IF
!     COMPARE WITH SPECIES LIST

    END IF
!   CHECK THE FIRST STRING FOR SPECIES NAME
              
!   ERROR IN THE FIRST STRING
    IF(.NOT.flgood)THEN

      errstr = errstr(1:lenerr)//'error at start of line:'
      CALL erline(errstr,ilterr,iefatl)

    END IF
!   ERROR IN THE FIRST STRING

  END IF
! CHECK AGAIN FOR BLANK LINE

END DO
! RUN THROUGH THE THERMO DATA

! =============================================================================

RETURN

! =============================================================================

! END-OF-FILE ERROR HANDLER
1010  errstr = errstr(1:lenerr)//'unexpected end of file:'
CALL erline(errstr,ilterr,iefatl)
! INTERNAL READ ERROR HANDLER
2010  errstr = errstr(1:lenerr)//'error reading element number:'
CALL erline(errstr,ilterr,iefatl)

! =============================================================================

END SUBROUTINE ppthin
