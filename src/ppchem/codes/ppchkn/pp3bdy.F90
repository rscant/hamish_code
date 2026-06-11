SUBROUTINE pp3bdy(parstr,lenstr,numstr,ibody)

! *****************************************************************************

! PP3BDY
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
! THIRD BODY EFFICIENCIES

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use com_ppchkn
! -----------------------------------------------------------------------------


! EXTERNAL FUNCTIONS
! ==================
LOGICAL :: chkstr
EXTERNAL chkstr


! ARGUMENTS
! =========
CHARACTER (LEN=*) :: parstr(nstrmx)
INTEGER           :: lenstr(nstrmx)
INTEGER           :: numstr
INTEGER           :: ibody


! LOCAL DATA
! ==========
INTEGER :: ispec,jspec,kspec,jchar,jstr,lenchk

CHARACTER (LEN=50) :: errstr
CHARACTER (LEN=20) :: symchk

LOGICAL :: flspec,flnumd


! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------
ispec = 0
kspec = n3bsno(ibody)

! =============================================================================

! CHECK FOR CORRECT NUMBER OF STRINGS
IF(MOD(numstr,4) /= 0)THEN
  errstr = 'PP3BDY: syntax error on third-body data line:'
  CALL erline(errstr,ilread,iefatl)
ENDIF

! RUN THROUGH ALL STRINGS
jstr = 0
DO

! CHECK THE CURRENT STRING FOR CHARACTER STRING
  jstr = jstr + 1
  flspec = chkstr(parstr(jstr),lenstr(jstr),ichsym)
  IF(.NOT.flspec)THEN
    errstr = 'PP3BDY: invalid character string:'
    CALL erline(errstr,ilread,iefatl)
  ENDIF

! CHECK THE CURRENT STRING FOR SPECIES NAME
  flspec = flspec.AND.(lenstr(jstr) >= 1).AND.(lenstr(jstr) <= nspsym)
  flspec = flspec.AND.((parstr(jstr)(1:1) <= "0").OR.(parstr(jstr)(1:1) >="9"))
  flspec = flspec.AND.(parstr(jstr)(1:1) /= "+")
  flspec = flspec.AND.(parstr(jstr)(1:1) /= "=")
  IF(flspec)THEN

!   POSSIBLE SPECIES NAME
!   EXTRACT THE SPECIES NAME
    jchar = 1
    DO WHILE (jchar <= nspsym)
      IF(parstr(jstr)(jchar:jchar) == ' ')EXIT
      symchk(jchar:jchar) = parstr(jstr)(jchar:jchar)
      jchar = jchar + 1
    END DO
    IF(jchar > nspsym)THEN
      errstr = 'PP3BDY: species name too long:'
      CALL erline(errstr,ilread,iefatl)
    END IF
    lenchk = jchar - 1

!   COMPARE WITH SPECIES LIST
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

!     SPECIES IS IN THE LIST
!     CHECK FOR OPENING DELIMITER
      jstr = jstr + 1
      IF(parstr(jstr)(1:1) == "/")THEN

!       CHECK FOR NUMERICAL DATA
        jstr = jstr + 1
        flnumd = chkstr(parstr(jstr),lenstr(jstr),ichrno)
        IF(flnumd)THEN
          READ(parstr(jstr),*)effy3b(ispec,ibody)
          kspec = kspec + 1
          n3bspc(kspec,ibody) = ispec
        ELSE
          errstr = 'PP3BDY: invalid numerical data:'
          CALL erline(errstr,ilread,iefatl)
        ENDIF

!       CHECK FOR CLOSING DELIMITER
        jstr = jstr + 1
        IF(parstr(jstr)(1:1) /= "/")THEN
          errstr = 'PP3BDY: misplaced closing delimiter:'
          CALL erline(errstr,ilread,iefatl)
        END IF

      ELSE
        errstr = 'PP3BDY: misplaced opening delimiter:'
        CALL erline(errstr,ilread,iefatl)
      END IF

    ELSE

!     SPECIES NOT IN THE LIST
      errstr = 'PP3BDY: species not found:'
      CALL erline(errstr,ilread,iefatl)

    END IF
!   COMPARE WITH SPECIES LIST

  ELSE
    errstr = 'PP3BDY: error in species name:'
    CALL erline(errstr,ilread,iefatl)
  END IF
! CHECK THE CURRENT STRING FOR SPECIES NAME
              
! CHECK FOR END OF LINE
  IF(jstr == numstr)EXIT
  
END DO
! RUN THROUGH ALL STRINGS

! NUMBER OF SPECIES CONTRIBUTING TO THIRD-BODY EFFICIENCY
n3bsno(ibody) = kspec

! =============================================================================

RETURN


END SUBROUTINE pp3bdy
