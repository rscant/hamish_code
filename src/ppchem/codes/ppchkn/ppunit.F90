SUBROUTINE ppunit(parstr,lenstr,numstr)

! *****************************************************************************

! PPUNIT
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
! FOLLOWING A UNITS KEYWORD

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
IF((lencap == 5).AND.(capstr(1:lencap) == 'UNITS'))THEN

! CHECK THE UNIT STRINGS
  DO jstr = 2, numstr

    lencap = lenstr(jstr)
    capstr(1:lencap) = allcap(parstr(jstr),lenstr(jstr))
    IF((lencap == 3).AND.(capstr(1:lencap) == 'CAL'))THEN
      WRITE(6,*)'unit keyword detected:',capstr(1:lencap)
      CONTINUE
    ELSE IF((lencap == 4).AND.(capstr(1:lencap) == 'KCAL'))THEN
      WRITE(6,*)'unit keyword detected:',capstr(1:lencap)
      rfunit(5) = rfunit(5)*1.0D3
    ELSE IF((lencap == 4).AND.(capstr(1:lencap) == 'JOUL'))THEN
      WRITE(6,*)'unit keyword detected:',capstr(1:lencap)
      rfunit(5) = one
    ELSE IF((lencap == 4).AND.(capstr(1:lencap) == 'KJOU'))THEN
      WRITE(6,*)'unit keyword detected:',capstr(1:lencap)
      rfunit(5) = 1.0D3
    ELSE IF(((lencap == 6).AND.(capstr(1:lencap) == 'KELVIN'))  &
        .OR.((lencap == 4).AND.(capstr(1:lencap) == 'KELV')))THEN
      WRITE(6,*)'unit keyword detected:',capstr(1:lencap)
      CONTINUE
    ELSE IF(((lencap == 6).AND.(capstr(1:lencap) == 'EVOLTS'))  &
        .OR.((lencap == 4).AND.(capstr(1:lencap) == 'EVOL')))THEN
      rfunit(5) = 1.60218D-19
      WRITE(6,*)'unit keyword detected:',capstr(1:lencap)
      CONTINUE
    ELSE IF(((lencap == 9).AND.(capstr(1:lencap) == 'MOLECULES'))  &
        .OR.((lencap == 4).AND.(capstr(1:lencap) == 'MOLE')))THEN
      WRITE(6,*)'unit keyword detected:',capstr(1:lencap)
      rfunit(2) = 6.023D26
    ELSE
      errstr = 'REACTIONS data: UNITS: invalid unit specifier:'
      CALL erline(errstr,ilread,iefatl)
    END IF

  END DO    

ELSE
  errstr = 'REACTIONS data: UNITS string invalid:'
  CALL erline(errstr,ilread,iefatl)
END IF

! =============================================================================

RETURN


END SUBROUTINE ppunit
