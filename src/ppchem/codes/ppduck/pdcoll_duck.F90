SUBROUTINE pdcoll

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! PDCOLL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 23-SEP-2012:  CREATED

! DESCRIPTION
! -----------
! PREPROCESSES COLLISION INTEGRAL DATA FOR PPDIFF
! FIXED FILE FORMAT: SET BY MONCHICK AND MASON DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_diffin
use com_ppdcom
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
INTEGER :: numstr
PARAMETER(numstr=12)


! EXTERNAL FUNCTION
! ==================
LOGICAL :: chkstr
EXTERNAL chkstr


! LOCAL DATA
! ==========
INTEGER :: lenstr(numstr)
INTEGER :: nparse
INTEGER :: istr,jstr,istotl
INTEGER :: idelta,irtemp

CHARACTER (LEN=80) :: aline
CHARACTER (LEN=50) :: parstr(numstr)
CHARACTER (LEN=50) :: errstr

LOGICAL :: valids


! BEGIN
! =====

! =============================================================================

! REPORT
WRITE(ncrept,*)'Read the collision integral data:'
WRITE(ncrept,*)

! =============================================================================

! READ THE COLLISION INTEGRAL DATA
! --------------------------------
OPEN(UNIT=nccoll,FILE=fncoll,STATUS='OLD',FORM='FORMATTED', ERR=1010)

! FIVE LINES OF COMMENT ARE IGNORED
! ---------------------------------
READ(nccoll,'(A)',END=1020)aline
READ(nccoll,'(A)',END=1020)aline
READ(nccoll,'(A)',END=1020)aline
READ(nccoll,'(A)',END=1020)aline
READ(nccoll,'(A)',END=1020)aline

! SEPARATOR LINES
READ(nccoll,'(A)',END=1020)aline
READ(nccoll,'(A)',END=1020)aline

! =============================================================================

! OMEGA(1,1)*
! ----------*

! IGNORE THE BLOCK HEADER
READ(nccoll,'(A)',END=1020)aline
READ(nccoll,'(A)',END=1020)aline

! FIRST LINE OF BLOCK: READ LINE AND INITIALISE PARSER
1000  CONTINUE
READ(nccoll,'(A)',END=1020)aline
nparse = LEN(aline)
!  WRITE(NCREPT,'(A)')ALINE
CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
IF(istotl == 0)THEN
  errstr = 'blank line in collision data'
  CALL erhand(errstr,iewarn)
  GO TO 1000
END IF
! END OF LOOP 1000

! CHECK FIRST LINE OF BLOCK
jstr = 0
idelta = 0
1100  CONTINUE
jstr = jstr + 1
valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
IF(valids)THEN
  idelta = idelta + 1
  READ(parstr(jstr),*)delr11(idelta)
  IF(jstr < istr)GO TO 1100
ELSE
  errstr = 'invalid collision data format'
  CALL erhand(errstr,iefatl)
END IF
ndel11 = idelta
! END OF LOOP 1100

! REST OF BLOCK: READ LINE AND INITIALISE PARSER
irtemp = 0
1200  CONTINUE
READ(nccoll,'(A)',END=1020)aline
nparse = LEN(aline)
!  WRITE(NCREPT,'(A)')ALINE
CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
IF(istotl == 0)THEN
  errstr = 'blank line in collision data'
  CALL erhand(errstr,iewarn)
  GO TO 1200
END IF

! CHECK FIRST ITEM
jstr = 1
valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
IF(valids)THEN

! CHECK NUMBER OF ITEMS
  IF(istr /= ndel11+1)THEN
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF

! CHECK REMAINING ITEMS
  irtemp = irtemp + 1
  READ(parstr(jstr),*)tred11(irtemp)
  idelta = 0
  1210      CONTINUE
  jstr = jstr + 1
  valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
  IF(valids)THEN
    idelta = idelta + 1
    READ(parstr(jstr),*)omeg11(irtemp,idelta)
    IF(jstr < istr)GO TO 1210
  ELSE
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF
! END OF LOOP 1210

  IF(irtemp < ntrdmx)THEN
    GO TO 1200
  ELSE
    errstr = 'too much collision data'
    CALL erhand(errstr,iefatl)
  END IF

ELSE

! CHECK FOR END OF BLOCK
  IF(parstr(1) == '#')THEN
!    WRITE(NCREPT,*)'End of block detected'
!   CHECK THAT SOME DATA HAS BEEN COLLECTED
    IF(irtemp == 0)THEN
      errstr = 'end of collision data: data incomplete'
      CALL erhand(errstr,iefatl)
    ELSE
      ntrd11 = irtemp
    END IF
  ELSE
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF

END IF
! END OF LOOP 1100

! =============================================================================

! OMEGA(2,2)*
! ----------*

! IGNORE THE BLOCK HEADER
READ(nccoll,'(A)',END=1020)aline
READ(nccoll,'(A)',END=1020)aline

! FIRST LINE OF BLOCK: READ LINE AND INITIALISE PARSER
2000  CONTINUE
READ(nccoll,'(A)',END=1020)aline
nparse = LEN(aline)
!  WRITE(NCREPT,'(A)')ALINE
CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
IF(istotl == 0)THEN
  errstr = 'blank line in collision data'
  CALL erhand(errstr,iewarn)
  GO TO 2000
END IF
! END OF LOOP 2000

! CHECK FIRST LINE OF BLOCK
jstr = 0
idelta = 0
2100  CONTINUE
jstr = jstr + 1
valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
IF(valids)THEN
  idelta = idelta + 1
  READ(parstr(jstr),*)delr22(idelta)
  IF(jstr < istr)GO TO 2100
ELSE
  errstr = 'invalid collision data format'
  CALL erhand(errstr,iefatl)
END IF
ndel22 = idelta
! END OF LOOP 2100

! REST OF BLOCK: READ LINE AND INITIALISE PARSER
irtemp = 0
2200  CONTINUE
READ(nccoll,'(A)',END=1020)aline
nparse = LEN(aline)
!  WRITE(NCREPT,'(A)')ALINE
CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
IF(istotl == 0)THEN
  errstr = 'blank line in collision data'
  CALL erhand(errstr,iewarn)
  GO TO 2200
END IF

! CHECK FIRST ITEM
jstr = 1
valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
IF(valids)THEN

! CHECK NUMBER OF ITEMS
  IF(istr /= ndel22+1)THEN
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF

! CHECK REMAINING ITEMS
  irtemp = irtemp + 1
  READ(parstr(jstr),*)tred22(irtemp)
  idelta = 0
  2210      CONTINUE
  jstr = jstr + 1
  valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
  IF(valids)THEN
    idelta = idelta + 1
    READ(parstr(jstr),*)omeg22(irtemp,idelta)
    IF(jstr < istr)GO TO 2210
  ELSE
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF
! END OF LOOP 2210

  IF(irtemp < ntrdmx)THEN
    GO TO 2200
  ELSE
    errstr = 'too much collision data'
    CALL erhand(errstr,iefatl)
  END IF

ELSE

!   CHECK FOR END OF BLOCK
  IF(parstr(1) == '#')THEN
!    WRITE(NCREPT,*)'End of block detected'
!   CHECK THAT SOME DATA HAS BEEN COLLECTED
    IF(irtemp == 0)THEN
      errstr = 'end of collision data: data incomplete'
      CALL erhand(errstr,iefatl)
    ELSE
      ntrd22 = irtemp
    END IF
  ELSE
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF

END IF
! END OF LOOP 2100

! =============================================================================

! A*
! -*

! IGNORE THE BLOCK HEADER
READ(nccoll,'(A)',END=1020)aline
READ(nccoll,'(A)',END=1020)aline

! FIRST LINE OF BLOCK: READ LINE AND INITIALISE PARSER
3000  CONTINUE
READ(nccoll,'(A)',END=1020)aline
nparse = LEN(aline)
!  WRITE(NCREPT,'(A)')ALINE
CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
IF(istotl == 0)THEN
  errstr = 'blank line in collision data'
  CALL erhand(errstr,iewarn)
  GO TO 3000
END IF
! END OF LOOP 3000

! CHECK FIRST LINE OF BLOCK
jstr = 0
idelta = 0
3100  CONTINUE
jstr = jstr + 1
valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
IF(valids)THEN
  idelta = idelta + 1
  READ(parstr(jstr),*)delraa(idelta)
  IF(jstr < istr)GO TO 3100
ELSE
  errstr = 'invalid collision data format'
  CALL erhand(errstr,iefatl)
END IF
ndelaa = idelta
! END OF LOOP 3100

! REST OF BLOCK: READ LINE AND INITIALISE PARSER
irtemp = 0
3200  CONTINUE
READ(nccoll,'(A)',END=1020)aline
nparse = LEN(aline)
!  WRITE(NCREPT,'(A)')ALINE
CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
IF(istotl == 0)THEN
  errstr = 'blank line in collision data'
  CALL erhand(errstr,iewarn)
  GO TO 3200
END IF

! CHECK FIRST ITEM
jstr = 1
valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
IF(valids)THEN

! CHECK NUMBER OF ITEMS
  IF(istr /= ndelaa+1)THEN
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF

! CHECK REMAINING ITEMS
  irtemp = irtemp + 1
  READ(parstr(jstr),*)tredaa(irtemp)
  idelta = 0
  3210      CONTINUE
  jstr = jstr + 1
  valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
  IF(valids)THEN
    idelta = idelta + 1
    READ(parstr(jstr),*)astar(irtemp,idelta)
    IF(jstr < istr)GO TO 3210
  ELSE
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF
! END OF LOOP 3210

  IF(irtemp < ntrdmx)THEN
    GO TO 3200
  ELSE
    errstr = 'too much collision data'
    CALL erhand(errstr,iefatl)
  END IF

ELSE

! CHECK FOR END OF BLOCK
  IF(parstr(1) == '#')THEN
!    WRITE(NCREPT,*)'End of block detected'
!   CHECK THAT SOME DATA HAS BEEN COLLECTED
    IF(irtemp == 0)THEN
      errstr = 'end of collision data: data incomplete'
      CALL erhand(errstr,iefatl)
    ELSE
      ntrdaa = irtemp
    END IF
  ELSE
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF

END IF
! END OF LOOP 3100

! =============================================================================

! B*
! -*

! IGNORE THE BLOCK HEADER
READ(nccoll,'(A)',END=1020)aline
READ(nccoll,'(A)',END=1020)aline

! FIRST LINE OF BLOCK: READ LINE AND INITIALISE PARSER
4000  CONTINUE
READ(nccoll,'(A)',END=1020)aline
nparse = LEN(aline)
!  WRITE(NCREPT,'(A)')ALINE
CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
IF(istotl == 0)THEN
  errstr = 'blank line in collision data'
  CALL erhand(errstr,iewarn)
  GO TO 4000
END IF
! END OF LOOP 4000

! CHECK FIRST LINE OF BLOCK
jstr = 0
idelta = 0
4100  CONTINUE
jstr = jstr + 1
valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
IF(valids)THEN
  idelta = idelta + 1
  READ(parstr(jstr),*)delrbb(idelta)
  IF(jstr < istr)GO TO 4100
ELSE
  errstr = 'invalid collision data format'
  CALL erhand(errstr,iefatl)
END IF
ndelbb = idelta
! END OF LOOP 4100

! REST OF BLOCK: READ LINE AND INITIALISE PARSER
irtemp = 0
4200  CONTINUE
READ(nccoll,'(A)',END=1020)aline
nparse = LEN(aline)
!  WRITE(NCREPT,'(A)')ALINE
CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
IF(istotl == 0)THEN
  errstr = 'blank line in collision data'
  CALL erhand(errstr,iewarn)
  GO TO 4200
END IF

! CHECK FIRST ITEM
jstr = 1
valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
IF(valids)THEN

! CHECK NUMBER OF ITEMS
  IF(istr /= ndelbb+1)THEN
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF

! CHECK REMAINING ITEMS
  irtemp = irtemp + 1
  READ(parstr(jstr),*)tredbb(irtemp)
  idelta = 0
  4210      CONTINUE
  jstr = jstr + 1
  valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
  IF(valids)THEN
    idelta = idelta + 1
    READ(parstr(jstr),*)bstar(irtemp,idelta)
    IF(jstr < istr)GO TO 4210
  ELSE
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF
! END OF LOOP 4210

  IF(irtemp < ntrdmx)THEN
    GO TO 4200
  ELSE
    errstr = 'too much collision data'
    CALL erhand(errstr,iefatl)
  END IF

ELSE

! CHECK FOR END OF BLOCK
  IF(parstr(1) == '#')THEN
!    WRITE(NCREPT,*)'End of block detected'
!   CHECK THAT SOME DATA HAS BEEN COLLECTED
    IF(irtemp == 0)THEN
      errstr = 'end of collision data: data incomplete'
      CALL erhand(errstr,iefatl)
    ELSE
      ntrdbb = irtemp
    END IF
  ELSE
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF

END IF
! END OF LOOP 4100

! =============================================================================

! C*
! -*

! IGNORE THE BLOCK HEADER
READ(nccoll,'(A)',END=1020)aline
READ(nccoll,'(A)',END=1020)aline

! FIRST LINE OF BLOCK: READ LINE AND INITIALISE PARSER
5000  CONTINUE
READ(nccoll,'(A)',END=1020)aline
nparse = LEN(aline)
!  WRITE(NCREPT,'(A)')ALINE
CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
IF(istotl == 0)THEN
  errstr = 'blank line in collision data'
  CALL erhand(errstr,iewarn)
  GO TO 5000
END IF
! END OF LOOP 5000

! CHECK FIRST LINE OF BLOCK
jstr = 0
idelta = 0
5100  CONTINUE
jstr = jstr + 1
valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
IF(valids)THEN
  idelta = idelta + 1
  READ(parstr(jstr),*)delrcc(idelta)
  IF(jstr < istr)GO TO 5100
ELSE
  errstr = 'invalid collision data format'
  CALL erhand(errstr,iefatl)
END IF
ndelcc = idelta
! END OF LOOP 5100

! REST OF BLOCK: READ LINE AND INITIALISE PARSER
irtemp = 0
5200  CONTINUE
READ(nccoll,'(A)',END=1020)aline
nparse = LEN(aline)
!  WRITE(NCREPT,'(A)')ALINE
CALL parser(aline,nparse,numstr,lenstr,parstr,istr,istotl)
IF(istotl == 0)THEN
  errstr = 'blank line in collision data'
  CALL erhand(errstr,iewarn)
  GO TO 5200
END IF

! CHECK FIRST ITEM
jstr = 1
valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
IF(valids)THEN

! CHECK NUMBER OF ITEMS
  IF(istr /= ndelcc+1)THEN
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF

! CHECK REMAINING ITEMS
  irtemp = irtemp + 1
  READ(parstr(jstr),*)tredcc(irtemp)
  idelta = 0
  5210      CONTINUE
  jstr = jstr + 1
  valids = chkstr(parstr(jstr),lenstr(jstr),ichrno)
  IF(valids)THEN
    idelta = idelta + 1
    READ(parstr(jstr),*)cstar(irtemp,idelta)
    IF(jstr < istr)GO TO 5210
  ELSE
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF
!   END OF LOOP 5210

  IF(irtemp < ntrdmx)THEN
    GO TO 5200
  ELSE
    errstr = 'too much collision data'
    CALL erhand(errstr,iefatl)
  END IF

ELSE

! CHECK FOR END OF BLOCK
  IF(parstr(1) == '#')THEN
!    WRITE(NCREPT,*)'End of block detected'
!   CHECK THAT SOME DATA HAS BEEN COLLECTED
    IF(irtemp == 0)THEN
      errstr = 'end of collision data: data incomplete'
      CALL erhand(errstr,iefatl)
    ELSE
      ntrdcc = irtemp
    END IF
  ELSE
    errstr = 'invalid collision data format'
    CALL erhand(errstr,iefatl)
  END IF

END IF
! END OF LOOP 5100

! =============================================================================

! CLOSE THE COLLISION INTEGRAL DATA FILE
! --------------------------------------
CLOSE(nccoll)

! =============================================================================

! FILE ERROR HANDLER
GO TO 1030
1010  errstr = 'Error opening collison integral data file:'
CALL erhand(errstr,iefatl)
1020  errstr = 'unexpected end of collison integral data file'
CALL erhand(errstr,iefatl)
1030  CONTINUE
! END OF FILE ERROR HANDLER

! =============================================================================

!C     OPTIONAL REPORT
! WRITE(NCREPT,*)'Omega11:'
! WRITE(NCREPT,'(10X,8F8.3)')(DELR11(IDELTA),IDELTA =1,NDEL11)
! DO IRTEMP = 1, NTRD118.3)')(DELR11(IDELTA),IDELTA =1,NDEL11)
!  WRITE(NCREPT,'(F10.4,8F8.4)')TRED11(IRTEMP),ELTA =1,NDEL11)
! +                         (OMEG11(IRTEMP,IDELTA),IDELTA =1,NDEL11)
! ENDDO                     (OMEG11(IRTEMP,IDELTA),IDELTA =1,NDEL11)
! WRITE(NCREPT,*)           (OMEG11(IRTEMP,IDELTA),IDELTA =1,NDEL11)

! WRITE(NCREPT,*)'Omega22:'
! WRITE(NCREPT,'(10X,8F8.3)')(DELR22(IDELTA),IDELTA =1,NDEL22)
! DO IRTEMP = 1, NTRD228.3)')(DELR22(IDELTA),IDELTA =1,NDEL22)
!  WRITE(NCREPT,'(F10.4,8F8.4)')TRED22(IRTEMP),ELTA =1,NDEL22)
! +                         (OMEG22(IRTEMP,IDELTA),IDELTA =1,NDEL22)
! ENDDO                     (OMEG22(IRTEMP,IDELTA),IDELTA =1,NDEL22)
! WRITE(NCREPT,*)           (OMEG22(IRTEMP,IDELTA),IDELTA =1,NDEL22)

! WRITE(NCREPT,*)'Astar:'
! WRITE(NCREPT,'(10X,8F8.3)')(DELRAA(IDELTA),IDELTA =1,NDELAA)
! DO IRTEMP = 1, NTRDAA8.3)')(DELRAA(IDELTA),IDELTA =1,NDELAA)
!  WRITE(NCREPT,'(F10.4,8F8.4)')TREDAA(IRTEMP),ELTA =1,NDELAA)
! +                         (ASTAR(IRTEMP,IDELTA),IDELTA =1,NDELAA)
! ENDDO                     (ASTAR(IRTEMP,IDELTA),IDELTA =1,NDELAA)
! WRITE(NCREPT,*)           (ASTAR(IRTEMP,IDELTA),IDELTA =1,NDELAA)

! WRITE(NCREPT,*)'Bstar:'
! WRITE(NCREPT,'(10X,8F8.3)')(DELRBB(IDELTA),IDELTA =1,NDELBB)
! DO IRTEMP = 1, NTRDBB8.3)')(DELRBB(IDELTA),IDELTA =1,NDELBB)
!  WRITE(NCREPT,'(F10.4,8F8.4)')TREDBB(IRTEMP),ELTA =1,NDELBB)
! +                         (BSTAR(IRTEMP,IDELTA),IDELTA =1,NDELBB)
! ENDDO                     (BSTAR(IRTEMP,IDELTA),IDELTA =1,NDELBB)
! WRITE(NCREPT,*)           (BSTAR(IRTEMP,IDELTA),IDELTA =1,NDELBB)

! WRITE(NCREPT,*)'Cstar:'
! WRITE(NCREPT,'(10X,8F8.3)')(DELRCC(IDELTA),IDELTA =1,NDELCC)
! DO IRTEMP = 1, NTRDCC8.3)')(DELRCC(IDELTA),IDELTA =1,NDELCC)
!  WRITE(NCREPT,'(F10.4,8F8.4)')TREDCC(IRTEMP),ELTA =1,NDELCC)
! +                         (CSTAR(IRTEMP,IDELTA),IDELTA =1,NDELCC)
! ENDDO                     (CSTAR(IRTEMP,IDELTA),IDELTA =1,NDELCC)
! WRITE(NCREPT,*)           (CSTAR(IRTEMP,IDELTA),IDELTA =1,NDELCC)

! =============================================================================


RETURN
END SUBROUTINE pdcoll
