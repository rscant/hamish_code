SUBROUTINE ppauxd(parstr,lenstr,numstr,strkey,lenkey,auxdat,numaux)

! *****************************************************************************

! PPAUXD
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
! AUXILIARY REACTION DATA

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
CHARACTER (LEN=*) :: strkey
INTEGER           :: lenkey
DOUBLE PRECISION  :: auxdat(nauxmx)
INTEGER           :: numaux


! LOCAL DATA
! ==========
INTEGER :: jstr,jaux

CHARACTER (LEN=50) :: errstr

LOGICAL :: flspec,flnumd


! BEGIN
! =====

! =============================================================================

! CHECK THE FIRST STRING FOR CHARACTER STRING
jstr = 1
flspec = chkstr(parstr(jstr),lenstr(jstr),ichars)
IF(flspec)THEN

! CHECK FOR OPENING DELIMITER
  jstr = jstr + 1
  IF(parstr(jstr)(1:1) == "/")THEN

!   RUN THROUGH ALL REMAINING STRINGS
    jaux = 0
    DO WHILE (jstr <= numstr)

!     CHECK FOR NUMERICAL DATA
      jstr = jstr + 1
      flnumd = chkstr(parstr(jstr),lenstr(jstr),ichrno)
      IF(flnumd)THEN
        jaux = jaux + 1
        READ(parstr(jstr),*,ERR=1010)auxdat(jaux)
      ELSE IF(parstr(jstr)(1:1) == "/")THEN
!       CLOSING DELIMITER
        numaux = jaux
        EXIT
      ELSE
        errstr = 'PPAUXD: invalid numerical data:'
        CALL erline(errstr,ilread,iefatl)
      END IF
!     CHECK FOR NUMERICAL DATA

    END DO
!   RUN THROUGH ALL REMAINING STRINGS

  ELSE
    errstr = 'PPAUXD: misplaced opening delimiter:'
    CALL erline(errstr,ilread,iefatl)
  END IF
! CHECK FOR OPENING DELIMITER

ELSE
  errstr = 'PPAUXD: invalid character string: '//strkey(1:lenkey)
  CALL erline(errstr,ilread,iefatl)
ENDIF
! CHECK THE FIRST STRING FOR CHARACTER STRING

! =============================================================================

RETURN

1010 CONTINUE
errstr = 'PPAUXD: error reading auxiliary data:'
CALL erline(errstr,ilread,iefatl)


END SUBROUTINE ppauxd
