PROGRAM ppradn

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PPRADN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 07-AUG-2023:  CREATED

! DESCRIPTION
! -----------
! PREPROCESSES THERMAL RADIATION DATA FOR SENGA
! USING A SPECIES FILE
! AND A RADIATION DATA SOURCE FILE

! *****************************************************************************


! PARAMETERS
! ==========
DOUBLE PRECISION :: zero, one
PARAMETER(zero=0.0D0, one=1.0D0)
INTEGER :: ncspec,ncradn,ncrept,ncoutp
PARAMETER(ncspec=1, ncradn=2, ncrept=6, ncoutp=7)
INTEGER :: numstr,lenmax,lensmx
PARAMETER(numstr=12, lenmax=50, lensmx=16)
INTEGER :: nspcmx
PARAMETER(nspcmx=100)
INTEGER :: ncofmx
PARAMETER(ncofmx=6)
INTEGER :: ienull,ieinfo,iewarn,ierror,iesevr,iefatl
PARAMETER(ienull=0, ieinfo=1, iewarn=2, ierror=3, iesevr=4, iefatl=5)
INTEGER :: ichnul,ichstr,ichend,ichint,ichsnt,ichrno
PARAMETER(ichnul=0, ichstr=1, ichend=2, ichint=3, ichsnt=4, ichrno=5)
CHARACTER (LEN=50) :: blanks
PARAMETER( blanks='                                                  ')
CHARACTER (LEN=22) :: fnradn
PARAMETER(fnradn='radndata/radiation.dat')
CHARACTER (LEN=8) :: fnspec,fnoutp
PARAMETER(fnspec='spec.spc',fnoutp='radn.rad')


! EXTERNAL FUNCTION
! =================
LOGICAL :: chkstr
EXTERNAL chkstr


! LOCAL DATA
! ==========
DOUBLE PRECISION :: acofcp(ncofmx,nspcmx)
INTEGER :: lensym(nspcmx)
INTEGER :: numspc(nspcmx)
INTEGER :: lenstr(numstr)
INTEGER :: ispec,nspec
INTEGER :: nparse
INTEGER :: istr,jstr,istotl
INTEGER :: lenchk
INTEGER :: nrspec
INTEGER :: ic

CHARACTER (LEN=16) :: spcsym(nspcmx)
CHARACTER (LEN=80) :: aline
CHARACTER (LEN=50) :: parstr(numstr)
CHARACTER (LEN=50) :: errstr
CHARACTER (LEN=16) :: symchk
CHARACTER (LEN=18) :: str1
CHARACTER (LEN=1) :: str2

LOGICAL :: flspec(nspcmx)
LOGICAL :: valids


! BEGIN
! =====

! =============================================================================

! ANNOUNCEMENT
! ------------
WRITE(ncrept,*)'=============================================='
WRITE(ncrept,*)
WRITE(ncrept,*)'PPRADN: radiation data preprocessor for PPCHEM'
WRITE(ncrept,*)
WRITE(ncrept,*)'=============================================='
WRITE(ncrept,*)

! =============================================================================

! CHECK THE FILES
! ---------------
OPEN(UNIT=ncspec,FILE=fnspec,STATUS='OLD',FORM='FORMATTED', ERR=1000)
CLOSE(ncspec)

OPEN(UNIT=ncradn,FILE=fnradn,STATUS='OLD',FORM='FORMATTED', ERR=1010)
CLOSE(ncradn)

! FILENAME ERROR HANDLER
GO TO 1100
1000  WRITE(ncrept,*)'Error opening species data file:'
WRITE(ncrept,*)fnspec
WRITE(ncrept,*)'- exiting from PPRADN'
WRITE(ncrept,*)
STOP
1010  WRITE(ncrept,*)'Error opening radiation data source file:'
WRITE(ncrept,*)fnradn
WRITE(ncrept,*)'- exiting from PPRADN'
WRITE(ncrept,*)
STOP
1100  CONTINUE
! END OF FILENAME ERROR HANDLER

! RADIATION DATA OUTPUT FILE
OPEN(UNIT=ncoutp,FILE=fnoutp,STATUS='UNKNOWN',FORM='FORMATTED', ERR=1020)

! FILENAME ERROR HANDLER
GO TO 1300
1020  WRITE(ncrept,*)'Error opening output file:'
WRITE(ncrept,*)fnoutp
WRITE(ncrept,*)'- exiting from PPRADN'
WRITE(ncrept,*)
STOP
1300  CONTINUE
! END OF FILENAME ERROR HANDLER

! HEADER
WRITE(ncoutp,*)'*****************************'
WRITE(ncoutp,*)'*                           *'
WRITE(ncoutp,*)'*  Output file from ppradn  *'
WRITE(ncoutp,*)'*                           *'
WRITE(ncoutp,*)'*****************************'

! =============================================================================

! READ THE SPECIES DATA FILE
! --------------------------
OPEN(UNIT=ncspec,FILE=fnspec,STATUS='OLD',FORM='FORMATTED', ERR=1000)

! FIVE LINES OF COMMENT ARE IGNORED
! ---------------------------------
READ(ncspec,'(A)',END=1200)aline
READ(ncspec,'(A)',END=1200)aline
READ(ncspec,'(A)',END=1200)aline
READ(ncspec,'(A)',END=1200)aline
READ(ncspec,'(A)',END=1200)aline

! =============================================================================

! READ THE SPECIES LIST
! ---------------------
! PREINITIALISE FIRST SYMBOL

! READ AND IGNORE HEADER LINE
READ(ncspec,'(A)',END=1200)aline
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
READ(ncspec,'(A)',END=1200)aline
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

!   CHECK SPECIES SYMBOL DOES NOT END WITH "D" OR "E"
!   REQUIRED TO AVOID CONFLICT WITH RATE DATA FORMAT"
    IF((symchk(lenchk:lenchk) == 'D') .OR.(symchk(lenchk:lenchk) == 'E'))THEN
      errstr = 'species name cannot end with D or E'
      CALL erhand(errstr,iefatl)
    END IF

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

!   SET SPECIES FLAG
    flspec(nspec) = .false.

  END IF

! READ ANOTHER LINE
  GO TO 2010

END IF

! END OF LOOP 2010

! NSPEC NOW CONTAINS THE NUMBER OF SPECIES

! =============================================================================

! END-OF-FILE ERROR HANDLER
GO TO 1210
1200  WRITE(ncrept,*)'Error in species data file:'
WRITE(ncrept,*)fnspec
WRITE(ncrept,*)'Premature end of file'
WRITE(ncrept,*)'- exiting from PPRADN'
WRITE(ncrept,*)
STOP
1210  CONTINUE
! END OF END-OF-FILE ERROR HANDLER

! =============================================================================

! READ THE LAST LINE
! ------------------
READ(ncspec,'(A)')aline
WRITE(ncrept,*)

! CLOSE THE SPECIES DATA FILE
! ---------------------------
CLOSE(ncspec)

! =============================================================================

! READ THE RADIATION DATA SOURCE FILE
! -----------------------------------
OPEN(UNIT=ncradn,FILE=fnradn,STATUS='OLD',FORM='FORMATTED', ERR=1010)

! =============================================================================

! READ AND IGNORE THE HEADER
READ(ncradn,*)
READ(ncradn,*)
READ(ncradn,*)
READ(ncradn,*)
READ(ncradn,*)

! =============================================================================

nrspec = 0
3000  CONTINUE

! READ A LINE
READ(ncradn,'(A)',END=3010)aline
nparse = LEN(aline)

CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)

! CHECK FOR END OF FILE
valids = chkstr(parstr(1),lenstr(1),ichend)

IF(valids)THEN

! LAST LINE
  WRITE(ncrept,*)
  WRITE(ncrept,*)'End of radiation data source file'
  WRITE(ncrept,*)

ELSE

! ASSUME DATA LINE AND INTERPRET USING RADIATION FIXED FORMAT
  str1 = aline(1:18)
  str2 = aline(80:80)

! CHECK LINE NUMBER
  IF(str2 /= '1')THEN
    errstr = 'radiation data source format incorrect'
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
      errstr = 'radiation data source format incorrect'
      CALL erhand(errstr,iefatl)
    END IF

  END IF

!   END OF LOOP 3110

! COMPARE WITH SPECIES NAME FROM PARSER
  IF(symchk(1:lenchk) /= parstr(1)(1:lenstr(1)))THEN
    errstr = 'radiation data source format incorrect'
    CALL erhand(errstr,iefatl)
  END IF

! COMPARE WITH SPECIES LIST
  ispec = 1
  3120      CONTINUE

  IF(symchk(1:lenchk) == spcsym(ispec)(1:lensym(ispec)))THEN

!   SPECIES FOUND - READ AND PROCESS THE DATA
    WRITE(ncrept,*)'Species found: ',symchk(1:lenchk)
    flspec(ispec) = .true.
    nrspec = nrspec + 1

!   SECOND LINE: NUMBER OF COEFFICIENTS
    READ(ncradn,'(A)',END=3030)aline
    IF(aline(80:80) /= '2')THEN
      errstr = 'radiation data source format incorrect'
      CALL erhand(errstr,iefatl)
    END IF
    READ(aline,'(I5)')ncofcp
    IF(ncofcp /= 6)THEN
      errstr = 'radiation data source format incorrect'
      CALL erhand(errstr,iefatl)
    END IF

!   THIRD LINE: FIRST FIVE COEFFICIENTS
    READ(ncradn,'(A)',END=3030)aline
    IF(aline(80:80) /= '3')THEN
      errstr = 'radiation data source format incorrect'
      CALL erhand(errstr,iefatl)
    END IF
    READ(aline,'(5(1PE15.8))')(acofcp(ic,ispec),ic=1,5)

!   FOURTH LINE: SIXTH COEFFICIENT
    READ(ncradn,'(A)',END=3030)aline
    IF(aline(80:80) /= '4')THEN
      errstr = 'radiation data source format incorrect'
      CALL erhand(errstr,iefatl)
    END IF
    READ(aline,'(1PE15.8)')acofcp(6,ispec)

  ELSE

!   SPECIES NOT FOUND
    IF(ispec < nspec)THEN

!     KEEP LOOKING
      ispec = ispec + 1
      GO TO 3120

    ELSE

!     SPECIES NOT FOUND - READ AND IGNORE THE DATA
      READ(ncradn,'(A)')aline
      READ(ncradn,'(A)')aline
      READ(ncradn,'(A)')aline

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
3010  WRITE(ncrept,*)'End of radiation data source file: ',fnradn
3020  CONTINUE
! END OF END-OF-FILE CONDITION HANDLER

! END-OF-FILE ERROR HANDLER
GO TO 3040
3030  WRITE(ncrept,*)  &
    'Error: unexpected end of radiation data source file: ', fnradn
WRITE(ncrept,*)'- exiting from PPRADN'
WRITE(ncrept,*)
STOP
3040  CONTINUE
! END OF END-OF-FILE ERROR HANDLER

! =============================================================================

! WRITE OUT THE RADIATION DATA
! ----------------------------

! SPECIES LIST
WRITE(ncoutp,*)'Species list:'
WRITE(ncoutp,'(I5)')nspec
DO ispec = 1, nspec
  WRITE(ncoutp,'(I5,3X,A)')ispec,spcsym(ispec)(1:lensym(ispec))
END DO

! RADIATION DATA
WRITE(ncoutp,*)'Planck mean absorption coefficient data'
WRITE(ncoutp,'(I5)')nrspec
DO ispec = 1, nspec
  IF(flspec(ispec))THEN
    WRITE(ncoutp,'(2I5)')ispec,ncofcp
    WRITE(ncoutp,'(5(1PE15.7))')(acofcp(ic,ispec),ic=1,5)
    WRITE(ncoutp,'(1PE15.7)')acofcp(6,ispec)
  END IF
END DO

! =============================================================================

! CLOSE THE RADIATION DATA SOURCE FILE
! ------------------------------------
CLOSE(ncradn)

! CLOSE THE OUTPUT FILE
! ---------------------
WRITE(ncoutp,*)'End of file'
CLOSE(ncoutp)

! =============================================================================

STOP
END PROGRAM ppradn
