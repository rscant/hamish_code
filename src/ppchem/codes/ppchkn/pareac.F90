SUBROUTINE pareac(strspc,lenspc,ispec,coefst)

! *****************************************************************************

! PAREAC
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
! PARSES A SPECIES SUBSTRING

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use com_ppchkn
! -----------------------------------------------------------------------------


! PARAMETERS
DOUBLE PRECISION coftol
PARAMETER(coftol = 1.0D-10)


! ARGUMENTS
! =========
CHARACTER (LEN=*) :: strspc
INTEGER           :: lenspc
INTEGER           :: ispec
DOUBLE PRECISION  :: coefst


! LOCAL DATA
! ==========
INTEGER :: jchar,jchp1,jspec,lennum,lencap,icofst

CHARACTER (LEN=50) :: errstr
CHARACTER (LEN=10) :: strnum

LOGICAL :: flgspc,flgnum,flgpnt

! =============================================================================

! CHECK STOICHIOMETRIC COEFFCIENT
jchar = 1
DO WHILE (jchar <= lenspc)

  flgpnt = (strspc(jchar:jchar) == '.')
  flgnum = (strspc(jchar:jchar) >= '0').AND.(strspc(jchar:jchar) <= '9')
  flgnum = flgnum.OR.flgpnt

  IF(flgnum)THEN
    strnum(jchar:jchar) = strspc(jchar:jchar)
  ELSE
    EXIT
  END IF

END DO
lennum = jchar - 1
jchp1  = jchar + 1

coefst = one
IF(lennum > 0)THEN
  IF(flgpnt)THEN
    READ(strnum(1:lennum),*,ERR=1010)coefst
  ELSE
    READ(strnum(1:lennum),*,ERR=1020)icofst
    coefst = REAL(icofst)
  END IF
END IF  

! =============================================================================

! CHECK FOR SPECIES NAME
ispec = 0
lencap = lenspc - lennum
IF((lencap == 1)  &
  .AND.((strspc(jchar:jchar) == 'M').OR.(strspc(jchar:jchar) == 'm')))THEN

  ispec = -1
  IF(ABS(coefst - one) > coftol)THEN
    errstr = 'REACTION data: invalid third-body string:'
    CALL erline(errstr,ilread,iefatl)
  ENDIF

ELSE IF((lencap == 2)  &
  .AND.((strspc(jchar:jchar) == 'H').OR.(strspc(jchar:jchar) == 'h'))  &
  .AND.((strspc(jchp1:jchp1) == 'V').OR.(strspc(jchp1:jchp1) == 'v')))THEN

  ispec = -2

ELSE IF((lencap >= 1).AND.(lencap <= nspsym))THEN

  flgspc = (strspc(jchar:jchar) <= "0")
  flgspc = flgspc.OR.(strspc(jchar:jchar) >= "9")
  flgspc = flgspc.OR.(strspc(jchar:jchar) /= "+")
  flgspc = flgspc.OR.(strspc(jchar:jchar) /= "=")
  IF(flgspc)THEN

!   POSSIBLE SPECIES NAME

!   CHECK THE LIST OF SPECIES
    jspec = 0
    DO WHILE (jspec < nspec)

      jspec = jspec + 1
      IF((lencap == lensym(jspec))  &
        .AND.(strspc(jchar:lencap) == spcsym(jspec)(1:lencap)))THEN
        ispec = jspec
        EXIT
      END IF

    END DO

  ELSE
                
    errstr = 'REACTION data: invalid species name:'
    CALL erline(errstr,ilread,iefatl)

  END IF
! CHECK SPECIES NAME

ELSE

  errstr = 'REACTION data: invalid species string:'
  CALL erline(errstr,ilread,iefatl)

ENDIF
! CHECK FOR SPECIES NAME
  
! =============================================================================


RETURN

1010 CONTINUE
errstr = 'REACTION data: error reading real stoich coeff'
CALL erline(errstr,ilread,iefatl)

1020 CONTINUE
errstr = 'REACTION data: error reading integer stoich coeff'
CALL erline(errstr,ilread,iefatl)


END SUBROUTINE pareac
