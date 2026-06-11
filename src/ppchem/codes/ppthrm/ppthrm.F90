PROGRAM ppthrm

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PPTHRM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 10-SEP-2002:  CREATED
! 13-SEP-2009:  RSC UPDATES TO INPUT FORMATS
! 28-JUL-2023:  RSC SIMPLIFIED FILE NAME FORMAT

! DESCRIPTION
! -----------
! PREPROCESSES THERMODYNAMIC DATA FOR SENGA
! USING A SPECIES FILE
! AND A THERMODYNAMIC DATA SOURCE FILE IN CHEMKIN FORMAT

! *****************************************************************************


! PARAMETERS
! ==========
DOUBLE PRECISION :: zero, one
PARAMETER(zero=0.0D0, one=1.0D0)
DOUBLE PRECISION :: tintdf
PARAMETER(tintdf=1.0D3)
INTEGER :: ncinpt,ncrept,ncdata,ncoutp
PARAMETER(ncinpt=5, ncrept=6, ncdata=1, ncoutp=2)
INTEGER :: numstr,lenmax,lensmx
PARAMETER(numstr=12, lenmax=50, lensmx=16)
INTEGER :: nspcmx,nstpmx,nbdymx
PARAMETER(nspcmx=100, nstpmx=1000, nbdymx=10)
INTEGER :: ngibmx,nlndmx
PARAMETER(ngibmx=100, nlndmx=10)
INTEGER :: nlsmax,nssmax
PARAMETER(nlsmax=20, nssmax=20)
INTEGER :: nlgmax,nllmax
PARAMETER(nlgmax=20, nllmax=20)
INTEGER :: ntinmx,ncofmx
PARAMETER(ntinmx=2,ncofmx=7)
INTEGER :: ienull,ieinfo,iewarn,ierror,iesevr,iefatl
PARAMETER(ienull=0, ieinfo=1, iewarn=2, ierror=3, iesevr=4, iefatl=5)
INTEGER :: ichnul,ichstr,ichend,ichint,ichsnt,ichrno
PARAMETER(ichnul=0, ichstr=1, ichend=2, ichint=3, ichsnt=4, ichrno=5)
CHARACTER (LEN=50) :: blanks
PARAMETER( blanks='                                                  ')
! RSC 28-JUL-2023 SIMPLIFIED FILE NAME FORMAT                        ')
CHARACTER (LEN=25) :: fnthrm
PARAMETER(fnthrm='thermodata/thermochem.dat')
CHARACTER (LEN=8) :: fnspec,fnoutp
PARAMETER(fnspec='spec.spc',fnoutp='thrm.thr')


! EXTERNAL FUNCTION
! =================
LOGICAL :: chkstr
EXTERNAL chkstr


! LOCAL DATA
! ==========
DOUBLE PRECISION :: acofcp(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: tintlo(ntinmx),tinthi(ntinmx)
DOUBLE PRECISION :: wmolar(nspcmx),clewis(nspcmx)
DOUBLE PRECISION :: prefgb
!C     OPTIONAL CHECKS
! DOUBLE PRECISION CPOLY1,CPOLY2
INTEGER :: lensym(nspcmx)
INTEGER :: numspc(nspcmx)
INTEGER :: lenstr(numstr)
INTEGER :: ncoeff(ntinmx)
INTEGER :: ispec,nspec
INTEGER :: nparse
INTEGER :: istr,jstr,istotl
INTEGER :: lenchk
INTEGER :: itint,ntint
INTEGER :: ic

CHARACTER (LEN=16) :: spcsym(nspcmx)
CHARACTER (LEN=80) :: aline
CHARACTER (LEN=50) :: parstr(numstr)
CHARACTER (LEN=50) :: errstr
CHARACTER (LEN=16) :: symchk
CHARACTER (LEN=18) :: str1
CHARACTER (LEN=6) :: str2
CHARACTER (LEN=20) :: str3
CHARACTER (LEN=1) :: str4
CHARACTER (LEN=10) :: str5
CHARACTER (LEN=10) :: str6
CHARACTER (LEN=8) :: str7
CHARACTER (LEN=5) :: str8
CHARACTER (LEN=1) :: str9

LOGICAL :: fspcnf(nspcmx)
LOGICAL :: valids


! BEGIN
! =====

! =============================================================================

! ANNOUNCEMENT
! ------------
WRITE(ncrept,*)'================================'
WRITE(ncrept,*)
WRITE(ncrept,*)'PPTHRM: thermo data preprocessor'
WRITE(ncrept,*)
WRITE(ncrept,*)'================================'
WRITE(ncrept,*)

! =============================================================================

! CHECK THE FILES
! ---------------
! RSC 28-JUL-2023 SIMPLIFIED FILE NAME FORMAT
OPEN(UNIT=ncdata,FILE=fnspec,STATUS='OLD',FORM='FORMATTED', ERR=1000)
CLOSE(ncdata)

OPEN(UNIT=ncdata,FILE=fnthrm,STATUS='OLD',FORM='FORMATTED', ERR=1010)
CLOSE(ncdata)

! FILENAME ERROR HANDLER
GO TO 1100
1000  WRITE(ncrept,*)'Error opening species data file:'
WRITE(ncrept,*)fnspec
WRITE(ncrept,*)'- exiting from PPTHRM'
WRITE(ncrept,*)
STOP
1010  WRITE(ncrept,*)'Error opening thermo data source file:'
WRITE(ncrept,*)fnthrm
WRITE(ncrept,*)'- exiting from PPTHRM'
WRITE(ncrept,*)
STOP
1100  CONTINUE
! END OF FILENAME ERROR HANDLER

! REFERENCE PRESSURE IS FIXED AT 1 BAR
prefgb = 1.0D5

! THERMO DATA OUTPUT FILE
! RSC 28-JUL-2023 SIMPLIFIED FILE NAME FORMAT
OPEN(UNIT=ncoutp,FILE=fnoutp,STATUS='UNKNOWN',FORM='FORMATTED', ERR=1020)

! FILENAME ERROR HANDLER
GO TO 1300
1020  WRITE(ncrept,*)'Error opening output file:'
WRITE(ncrept,*)fnoutp
WRITE(ncrept,*)'- exiting from PPTHRM'
WRITE(ncrept,*)
STOP
1300  CONTINUE
! END OF FILENAME ERROR HANDLER

! HEADER
WRITE(ncoutp,*)'*****************************'
WRITE(ncoutp,*)'*                           *'
WRITE(ncoutp,*)'*  Output file from ppthrm  *'
WRITE(ncoutp,*)'*                           *'
WRITE(ncoutp,*)'*****************************'

! REFERENCE PRESSURE
WRITE(ncoutp,'(1PE12.4)')prefgb

! =============================================================================

! READ THE SPECIES DATA FILE
! --------------------------
OPEN(UNIT=ncdata,FILE=fnspec,STATUS='OLD',FORM='FORMATTED', ERR=1000)

! FIVE LINES OF COMMENT ARE IGNORED
! ---------------------------------
READ(ncdata,'(A)',END=1200)aline
READ(ncdata,'(A)',END=1200)aline
READ(ncdata,'(A)',END=1200)aline
READ(ncdata,'(A)',END=1200)aline
READ(ncdata,'(A)',END=1200)aline

! =============================================================================

! READ THE SPECIES LIST
! ---------------------
! PREINITIALISE FIRST SYMBOL

! READ AND IGNORE HEADER LINE
READ(ncdata,'(A)',END=1200)aline
WRITE(ncrept,'(A)')aline

! READ AND PARSE EACH LINE OF THE SPECIES LIST
nspec = 0
lenchk = 0
2010  CONTINUE

! INCREMENT SPECIES COUNTER AND CHECK
nspec = nspec + 1
IF(nspec > nspcmx)THEN
  errstr = 'max no. of species exceeded'
  CALL erhand(errstr,iefatl)
END IF

! READ LINE AND INITIALISE PARSER
READ(ncdata,'(A)',END=1200)aline
nparse = LEN(aline)
WRITE(ncrept,'(A)')aline

CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)

! CONDITION FOR END OF SPECIES LIST
valids = chkstr(parstr(1),lenstr(1),ichend)

IF(valids)THEN

! SPECIES LIST FINISHED
  nspec = nspec - 1

ELSE

  IF(istotl == 0)THEN

    errstr = 'blank line in species list'
    CALL erhand(errstr,iewarn)

  ELSE

!   CONVERT STRINGS TO SPECIES DATA

!   SPECIES NUMBER
!   CHECK FOR VALID NUMBERS
    DO jstr = 1, lenstr(1)
      IF((parstr(1)(jstr:jstr) < '0') .OR.(parstr(1)(jstr:jstr) > '9'))THEN
        errstr = 'species number format incorrect'
        CALL erhand(errstr,iefatl)
      END IF
    END DO
    READ(parstr(1)(1:lenstr(1)),*)ispec
    IF(ispec /= nspec)THEN
      errstr = 'species number out of order'
      CALL erhand(errstr,iefatl)
    END IF
    numspc(nspec) = ispec

!   SPECIES SYMBOL
    lenchk = lenstr(2)
    symchk(1:lenchk) = parstr(2)(1:lenchk)

!!   CHECK SPECIES SYMBOL DOES NOT END WITH "D" OR "E"
!!   REQUIRED TO AVOID CONFLICT WITH RATE DATA FORMAT"
!    IF((symchk(lenchk:lenchk) == 'D') .OR.(symchk(lenchk:lenchk) == 'E'))THEN
!      errstr = 'species name cannot end with D or E'
!      CALL erhand(errstr,iefatl)
!    END IF

!   CHECK SPECIES SYMBOL IS NOT REPEATED
    ispec = 1
    2030        CONTINUE
    IF(ispec < nspec)THEN
      IF(symchk(1:lenchk) == spcsym(ispec)(1:lensym(ispec)))THEN
        errstr = 'species symbol duplicated'
        CALL erhand(errstr,iefatl)
      ELSE
        ispec = ispec + 1
        GO TO 2030
      END IF
    ELSE
      spcsym(nspec) = symchk(1:lenchk)
      lensym(nspec) = lenchk
    END IF
!   END OF LOOP 2030

!   SPECIES MOLAR MASS
    valids = chkstr(parstr(3),lenstr(3),ichrno)
    IF(valids)THEN
      READ(parstr(3)(1:lenstr(3)),*)wmolar(nspec)
    ELSE
      errstr = 'molar mass data format incorrect'
      CALL erhand(errstr,iefatl)
    END IF

!   SPECIES LEWIS NUMBER
    valids = chkstr(parstr(4),lenstr(4),ichrno)
    IF(valids)THEN
      READ(parstr(4)(1:lenstr(4)),*)clewis(nspec)
    ELSE
      errstr = 'Lewis no. data format incorrect'
      CALL erhand(errstr,iefatl)
    END IF

!   SET SPECIES FLAG
    fspcnf(nspec) = .true.

  END IF

! READ ANOTHER LINE
  GO TO 2010

END IF

! END OF LOOP 2010
WRITE(ncrept,*)

! NSPEC NOW CONTAINS THE NUMBER OF SPECIES

! =============================================================================

! END-OF-FILE ERROR HANDLER
GO TO 1210
1200  WRITE(ncrept,*)'Error in species data file:'
WRITE(ncrept,*)fnspec
WRITE(ncrept,*)'Premature end of file'
WRITE(ncrept,*)'- exiting from PPTHRM'
WRITE(ncrept,*)
STOP
1210  CONTINUE
! END OF END-OF-FILE ERROR HANDLER

! =============================================================================

! READ THE LAST LINE
! ------------------
READ(ncdata,'(A)')aline

! CLOSE THE SPECIES DATA FILE
! ---------------------------
CLOSE(ncdata)

! =============================================================================

! READ THE THERMO SOURCE FILE
! ---------------------------
OPEN(UNIT=ncdata,FILE=fnthrm,STATUS='OLD',FORM='FORMATTED', ERR=1010)

! =============================================================================

3000  CONTINUE

! READ A LINE
READ(ncdata,'(A)',END=3010)aline
nparse = LEN(aline)

CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)

! CHECK FOR END OF FILE
valids = chkstr(parstr(1),lenstr(1),ichend)

IF(valids)THEN

! LAST LINE
  WRITE(ncrept,*)
  WRITE(ncrept,*)'End of thermo data source file'
  WRITE(ncrept,*)

ELSE

! CHECK FOR COMMENT LINE
  IF(str1 == '!')GOTO 3000

! CHECK FOR THERMO KEYWORD
  IF(str1 == 'THERMO')GOTO 3000

! CHECK FOR DEFAULT TEMP INTERVAL DATA LINE
  IF(istr == 3)GOTO 3000

! ASSUME DATA LINE AND INTERPRET USING CHEMKIN FIXED FORMAT
  str1 = aline(1:18)
  str2 = aline(19:24)
  str3 = aline(25:44)
  str4 = aline(45:45)
  str5 = aline(46:55)
  str6 = aline(56:65)
  str7 = aline(66:73)
  str8 = aline(74:78)
  str9 = aline(80:80)

! CHECK LINE NUMBER
  IF(str9 /= '1')THEN
    errstr = 'thermo data source format incorrect'
    CALL erhand(errstr,iefatl)
  END IF

! GET SPECIES NAME FROM FIXED FORMAT DATA
  istr = 1
  3110      CONTINUE
  IF(str1(istr:istr) == ' ')THEN

!   STRING IS FINISHED
    lenchk = istr - 1

  ELSE

!   STRING IS NOT FINISHED
    IF(istr < lensmx)THEN
      symchk(istr:istr) = str1(istr:istr)
      istr = istr + 1
      GO TO 3110
    ELSE
      errstr = 'thermo data source format incorrect'
      CALL erhand(errstr,iefatl)
    END IF

  END IF

! END OF LOOP 3110

! COMPARE WITH SPECIES NAME FROM PARSER
  IF(symchk(1:lenchk) /= parstr(1)(1:lenstr(1)))THEN
    errstr = 'thermo data source format incorrect'
    CALL erhand(errstr,iefatl)
  END IF

! COMPARE WITH SPECIES LIST
  ispec = 1
  3120      CONTINUE

  IF(symchk(1:lenchk) == spcsym(ispec)(1:lensym(ispec)))THEN

!   SPECIES FOUND - READ AND PROCESS THE DATA
    WRITE(ncrept,*)'Species found: ',symchk(1:lenchk)
    fspcnf(ispec) = .false.

!   FIRST LINE: TEMPERATURE INTERVALS FOR CP DATA
    ntint = 2
    DO itint = 1,ntint
      ncoeff(itint) = 7
    END DO
    READ(str5,*)tintlo(1)
    READ(str6,*)tinthi(2)
    IF(str7 /= '        ')THEN
      READ(str7,*)tinthi(1)
    ELSE
      tinthi(1) = tintdf
    END IF
    tintlo(2) = tinthi(1)

!   SECOND LINE
    READ(ncdata,'(A)',END=3030)aline
    IF(aline(80:80) /= '2')THEN
      errstr = 'thermo data source format incorrect'
      CALL erhand(errstr,iefatl)
    END IF
!   RSC 13-SEP-2009 UPDATE TO INPUT FORMAT
    READ(aline,'(5(1PE15.8))')(acofcp(ic,2,ispec),ic=1,5)

!   THIRD LINE
    READ(ncdata,'(A)',END=3030)aline
    IF(aline(80:80) /= '3')THEN
      errstr = 'thermo data source format incorrect'
      CALL erhand(errstr,iefatl)
    END IF
!   RSC 13-SEP-2009 UPDATE TO INPUT FORMAT
    READ(aline,'(5(1PE15.8))') acofcp(6,2,ispec),acofcp(7,2,ispec),  &
        (acofcp(ic,1,ispec),ic=1,3)

!   FOURTH LINE
    READ(ncdata,'(A)',END=3030)aline
    IF(aline(80:80) /= '4')THEN
      errstr = 'thermo data source format incorrect'
      CALL erhand(errstr,iefatl)
    END IF
!   RSC 13-SEP-2009 UPDATE TO INPUT FORMAT
    READ(aline,'(5(1PE15.8))')(acofcp(ic,1,ispec),ic=4,7)

!C             OPTIONAL CHECKS
!C             CHECK CONTINUITY OF THE CP POLYNOMIAL
!        CPOLY1 = ACOFCP(5,1,ISPEC)THE CP POLYNOMIAL
!        DO IC = 1,4OFCP(5,1,ISPEC)THE CP POLYNOMIAL
!          CPOLY1 = ACOFCP(5-IC,1,ISPEC) + CPOLY1*TINTHI(1)
!        ENDDOLY1 = ACOFCP(5-IC,1,ISPEC) + CPOLY1*TINTHI(1)
!        CPOLY2 = ACOFCP(5,2,ISPEC)SPEC) + CPOLY1*TINTHI(1)
!        DO IC = 1,4OFCP(5,2,ISPEC)SPEC) + CPOLY1*TINTHI(1)
!          CPOLY2 = ACOFCP(5-IC,2,ISPEC) + CPOLY2*TINTLO(2)
!        ENDDOLY2 = ACOFCP(5-IC,2,ISPEC) + CPOLY2*TINTLO(2)
!        WRITE(NCREPT,'(2(1PE15.7))')CPOLY1,CPOLY2TINTLO(2)

!C             CHECK CONTINUITY OF ENTHALPY
!        CPOLY1 = ACOFCP(5,1,ISPEC)/5.0D0PY
!        DO IC = 1,4OFCP(5,1,ISPEC)/5.0D0PY
!          CPOLY1 = ACOFCP(5-IC,1,ISPEC)/REAL(5-IC)
! +                 + CPOLY1*TINTHI(1)C)/REAL(5-IC)
!        ENDDO      + CPOLY1*TINTHI(1)C)/REAL(5-IC)
!        CPOLY1 = CPOLY1*TINTHI(1) + ACOFCP(6,1,ISPEC)
!        CPOLY2 = ACOFCP(5,2,ISPEC)/5.0D0CP(6,1,ISPEC)
!        DO IC = 1,4OFCP(5,2,ISPEC)/5.0D0CP(6,1,ISPEC)
!          CPOLY2 = ACOFCP(5-IC,2,ISPEC)/REAL(5-IC)EC)
! +                 + CPOLY2*TINTLO(2)C)/REAL(5-IC)EC)
!        ENDDO      + CPOLY2*TINTLO(2)C)/REAL(5-IC)EC)
!        CPOLY2 = CPOLY2*TINTLO(2) + ACOFCP(6,2,ISPEC)
!        WRITE(NCREPT,'(2(1PE15.7))')CPOLY1,CPOLY2PEC)

!C             CHECK CONTINUITY OF ENTROPY
!        CPOLY1 = ACOFCP(5,1,ISPEC)/4.0D0Y
!        DO IC = 1,3OFCP(5,1,ISPEC)/4.0D0Y
!          CPOLY1 = ACOFCP(5-IC,1,ISPEC)/REAL(4-IC)
! +                 + CPOLY1*TINTHI(1)C)/REAL(4-IC)
!        ENDDO      + CPOLY1*TINTHI(1)C)/REAL(4-IC)
!        CPOLY1 = CPOLY1*TINTHI(1) + ACOFCP(7,1,ISPEC)
! +               + ACOFCP(1,1,ISPEC)*LOG(TINTHI(1))C)
!        CPOLY2 = ACOFCP(5,2,ISPEC)/4.0D0(TINTHI(1))C)
!        DO IC = 1,3OFCP(5,2,ISPEC)/4.0D0(TINTHI(1))C)
!          CPOLY2 = ACOFCP(5-IC,2,ISPEC)/REAL(4-IC))C)
! +                 + CPOLY2*TINTLO(2)C)/REAL(4-IC))C)
!        ENDDO      + CPOLY2*TINTLO(2)C)/REAL(4-IC))C)
!        CPOLY2 = CPOLY2*TINTLO(2) + ACOFCP(7,2,ISPEC)
! +               + ACOFCP(1,2,ISPEC)*LOG(TINTLO(2))C)
!        WRITE(NCREPT,'(2(1PE15.7))')CPOLY1,CPOLY2))C)

!       WRITE OUT THE CP DATA
!       ---------------------
    WRITE(ncoutp,'(4X,A)')spcsym(ispec)(1:lensym(ispec))
    WRITE(ncoutp,'(4X,1PE12.4)')wmolar(ispec)
    WRITE(ncoutp,'(4X,1PE12.4)')clewis(ispec)
    WRITE(ncoutp,'(I5)')ntint
    DO itint = 1,ntint
      WRITE(ncoutp,'(I5,2F8.2,I3)')  &
          itint,tintlo(itint),tinthi(itint),ncoeff(itint)
      DO ic = 1,ncoeff(itint)
        WRITE(ncoutp,'(1PE18.7)')acofcp(ic,itint,ispec)
      END DO
    END DO
    WRITE(ncoutp,*)'    END'

  ELSE

!   SPECIES NOT FOUND
    IF(ispec < nspec)THEN

!     KEEP LOOKING
      ispec = ispec + 1
      GO TO 3120

    ELSE

!     SPECIES NOT FOUND - READ AND IGNORE THE DATA
      READ(ncdata,'(A)')aline
      READ(ncdata,'(A)')aline
      READ(ncdata,'(A)')aline

    END IF

  END IF
! END OF LOOP 3120

! GO BACK AND READ ANOTHER FIRST LINE
  GO TO 3000

END IF
! LAST LINE

! END OF LOOP 3000

! END-OF-FILE CONDITION HANDLER
GO TO 3020
3010  WRITE(ncrept,*)'End of thermo data source file: ',fnthrm
3020  CONTINUE
! END OF END-OF-FILE CONDITION HANDLER

! END-OF-FILE ERROR HANDLER
GO TO 3040
3030  WRITE(ncrept,*)'Error: unexpected end of thermo data source file:'
WRITE(ncrept,*)fnthrm
WRITE(ncrept,*)'- exiting from PPTHRM'
WRITE(ncrept,*)
STOP
3040  CONTINUE
! END OF END-OF-FILE ERROR HANDLER

! SPECIES NOT PROCESSED ERROR HANDLER
DO ispec = 1, nspec
  IF(fspcnf(ispec))THEN
    WRITE(ncrept,*)'Warning: species not found in thermo database:'
    WRITE(ncrept,'(I5,4X,A)')ispec,spcsym(ispec)(1:lensym(ispec))
  END IF
END DO

! =============================================================================

! CLOSE THE THERMO DATA SOURCE FILE
! ---------------------------------
CLOSE(ncdata)

! CLOSE THE OUTPUT FILE
! ---------------------
WRITE(ncoutp,*)'END'
CLOSE(ncoutp)

! =============================================================================

STOP
END PROGRAM ppthrm
