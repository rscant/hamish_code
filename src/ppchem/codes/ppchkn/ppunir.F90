SUBROUTINE ppunir(parstr,lenstr,numstr)

! *****************************************************************************

! PPUNIR
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! PREPROCESSES UNIT DATA FOR PPCHKN
! FOLLOWING A REACTIONS KEYWORD

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
USE com_ppchkn
! -----------------------------------------------------------------------------


! EXTERNAL FUNCTIONS
! ==================
CHARACTER*50 :: allcap
EXTERNAL allcap


! ARGUMENTS
! =========
CHARACTER (LEN=*), INTENT(IN) :: parstr(nstrmx)
INTEGER, INTENT(IN)           :: lenstr(nstrmx)
INTEGER, INTENT(IN)           :: numstr


! LOCAL DATA
! ==========
INTEGER :: lencap
INTEGER :: jstr

CHARACTER (LEN=50) :: capstr
CHARACTER (LEN=50) :: errstr


! BEGIN
! =====

! =============================================================================

! CHECK THE FIRST STRING
lencap = lenstr(1)
capstr(1:lencap) = allcap(parstr(1),lenstr(1))
IF(((lencap == 9).AND.(capstr(1:lencap) == 'REACTIONS'))  &
  .OR.((lencap == 4).AND.(capstr(1:lencap) == 'REAC')))THEN

! CHECK THE NUMBER OF STRINGS
  IF(numstr > 3)THEN
    errstr = 'REACTIONS data: REACTIONS string: too many units:'
    CALL erline(errstr,ilread,iefatl)
  ENDIF

! CHECK THE UNIT STRINGS
  DO jstr = 2, numstr

    lencap = lenstr(jstr)
    capstr(1:lencap) = allcap(parstr(jstr),lenstr(jstr))
    IF((lencap == 8).AND.(capstr(1:lencap) == 'CAL/MOLE'))THEN
      WRITE(6,*)'unit keyword detected:',capstr(1:lencap)
      CONTINUE
    ELSE IF((lencap == 9).AND.(capstr(1:lencap) == 'KCAL/MOLE'))THEN
      WRITE(6,*)'unit keyword detected:',capstr(1:lencap)
      rfconv(5) = rfconv(5)*1.0D3
    ELSE IF((lencap == 11).AND.(capstr(1:lencap) == 'JOULES/MOLE'))THEN
      WRITE(6,*)'unit keyword detected:',capstr(1:lencap)
      CONTINUE
    ELSE IF((lencap == 7).AND.(capstr(1:lencap) == 'KELVINS'))THEN
      WRITE(6,*)'unit keyword detected:',capstr(1:lencap)
      CONTINUE
    ELSE IF((lencap == 6).AND.(capstr(1:lencap) == 'EVOLTS'))THEN
      rfconv(5) = 1.60218D-19
      WRITE(6,*)'unit keyword detected:',capstr(1:lencap)
      CONTINUE
    ELSE IF((lencap == 9).AND.(capstr(1:lencap) == 'MOLECULES'))THEN
      WRITE(6,*)'unit keyword detected:',capstr(1:lencap)
      rfconv(2) = 6.023D26
    ELSE IF((lencap == 5).AND.(capstr(1:lencap) == 'MOLES'))THEN
      WRITE(6,*)'unit keyword detected:',capstr(1:lencap)
      CONTINUE
    ELSE
      errstr = 'REACTIONS data: REACTIONS: invalid unit specifier:'
      CALL erline(errstr,ilread,iefatl)
    END IF

  END DO    

ELSE
  errstr = 'REACTIONS data: REACTIONS string invalid:'
  CALL erline(errstr,ilread,iefatl)
END IF

! =============================================================================

RETURN


END SUBROUTINE ppunir
