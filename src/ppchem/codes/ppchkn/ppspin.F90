SUBROUTINE ppspin(parstr,lenstr,numstr,ifrstr,ispec,ibloc)

! *****************************************************************************

! PPSPIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED
! 06-FEB-2026:  RSC BUG FIX SPECIES NAME KEYWORD

! DESCRIPTION
! -----------
! PREPROCESSES SPECIES DATA
! USING A MECHANISM FILE IN CHEMKIN FORMAT
! PROCESSES A LINE OF DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use com_ppchkn
! -----------------------------------------------------------------------------


! EXTERNAL FUNCTION
! =================
CHARACTER*50 :: allcap
EXTERNAL allcap
INTEGER :: elfind,elmchk
EXTERNAL elfind,elmchk
LOGICAL :: chkstr
EXTERNAL chkstr


! ARGUMENTS
! =========
CHARACTER (LEN=50), INTENT(IN)    :: parstr(*)
INTEGER, INTENT(IN)               :: lenstr(*)
INTEGER, INTENT(IN)               :: numstr,ifrstr
INTEGER, INTENT(IN OUT)           :: ispec,ibloc


! LOCAL DATA
! ==========
INTEGER :: jstr,ifound,jspec

CHARACTER (LEN=50) :: capstr
CHARACTER (LEN=50) :: errstr
LOGICAL :: valids,flgspc


! BEGIN
! =====

! =============================================================================

! RUN THROUGH THE DATA ITEMS
jstr = ifrstr
DO WHILE (jstr <= numstr)

! CHECK FOR SPECIES NAME
! RSC BUG FIX SPECIES NAME KEYWORD
!  valids = chkstr(parstr(jstr),lenstr(jstr),ichspc)
  valids = chkstr(parstr(jstr),lenstr(jstr),ichsym)
  IF(valids)THEN

!   ---------------------------------------------------------------------------

!   CHECK FOR END
    lencap = lenstr(jstr)
    capstr(1:lencap) = allcap(parstr(jstr),lenstr(jstr))
    IF((lencap == 3).AND.(capstr(1:lencap) == 'END'))THEN

!     END OF SPECIES BLOCK
      IF(ibloc > 0)THEN
        ibloc = 0
      ELSE
        errstr = 'SPECIES data: misplaced END'
        CALL erline(errstr,ilread,iefatl)
      ENDIF

    ELSE

!     PROCESS THE SPECIES NAME
      IF((lencap >= 1).AND.(lencap <= nspsym))THEN

!       CHECK SPECIES NAME
        flgspc = (parstr(jstr)(1:1) <= "0")
        flgspc = flgspc.OR.(parstr(jstr)(1:1) >= "9")
        flgspc = flgspc.OR.(parstr(jstr)(1:1) /= "+")
        flgspc = flgspc.OR.(parstr(jstr)(1:1) /= "=")
        IF(flgspc)THEN

!         SPECIES NAME IS VALID

!         CHECK THE LIST OF SPECIES
          ifound = 0
          jspec = 0
          DO WHILE (jspec < ispec)

            jspec = jspec + 1
            IF((lencap == lensym(jspec))  &
              .AND.(parstr(jstr)(1:lencap) == spcsym(jspec)(1:lencap)))THEN
              ifound = jspec
              EXIT
            END IF

          END DO
          IF(ifound == 0)THEN

!           SPECIES IS NOT ALREADY IN THE LIST
            ispec = ispec + 1
            spcsym(ispec)(1:nspsym) = '                '
            spcsym(ispec)(1:lencap) = parstr(jstr)(1:lencap)
            lensym(ispec) = lenstr(jstr)

          ENDIF

        ELSE
                
!         DIAGNOSTICS
          WRITE(6,*)'sping1'
          errstr = 'SPECIES data: invalid species name:'
          CALL erline(errstr,ilread,iefatl)

        END IF
!       CHECK SPECIES NAME

      ELSE

!       DIAGNOSTICS
        WRITE(6,*)'sping2'
        errstr = 'SPECIES data: invalid species name:'
        CALL erline(errstr,ilread,iefatl)

      ENDIF
!     PROCESS THE SPECIES NAME

    ENDIF

  ELSE

!   DIAGNOSTICS
    WRITE(6,*)'sping3'
    errstr = 'SPECIES data: invalid species name:'
    CALL erline(errstr,ilread,iefatl)

  ENDIF
! CHECK FOR SPECIES NAME
  
! INCREMENT STRING COUNTER
  jstr = jstr + 1

END DO
! RUN THROUGH THE DATA ITEMS

! =============================================================================

RETURN


END SUBROUTINE ppspin
