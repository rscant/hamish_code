SUBROUTINE paruni(aline,nparse,nlstmx,nstrmx,lenstr,parstr,istr,istotl)

! *****************************************************************************

! PARUNI
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! PARSES A LINE OF DATA FOR PPCHKN
! UNITS DATA

! *****************************************************************************


! ARGUMENTS
! =========
CHARACTER (LEN=*), INTENT(IN)            :: aline
INTEGER, INTENT(IN)                      :: nparse
INTEGER, INTENT(IN)                      :: nlstmx
INTEGER, INTENT(IN)                      :: nstrmx
INTEGER, INTENT(OUT)                     :: lenstr(nstrmx)
CHARACTER (LEN=*), INTENT(OUT)           :: parstr(nstrmx)
INTEGER, INTENT(OUT)                     :: istr
INTEGER, INTENT(OUT)                     :: istotl


! LOCAL DATA
! ==========
INTEGER :: iparse,ilen
CHARACTER (LEN=1) :: parchr
LOGICAL :: onword


! BEGIN
! =====

! INITIALISE PARSER
onword = .false.
iparse = 1
istotl = 0
istr = 0
ilen = 0
DO iparse =1, nparse

! PICK THE NEXT CHARACTER
  parchr = aline(iparse:iparse)

  IF(onword)THEN

!   CURRENTLY BUILDING A STRING
    IF(parchr <= ' ')THEN

!     STRING IS FINISHED
      onword = .false.
      lenstr(istr) = ilen
      istotl = istotl + lenstr(istr)

    ELSE IF(iparse == nparse)THEN

!     END OF LINE: STRING IS FINISHED
      onword = .false.
      ilen = ilen + 1
      parstr(istr)(ilen:ilen) = parchr
      lenstr(istr) = ilen
      istotl = istotl + lenstr(istr)

    ELSE

!     STRING IS NOT FINISHED
      ilen = ilen + 1
      parstr(istr)(ilen:ilen) = parchr

    END IF

  ELSE

!   NOT CURRENTLY BUILDING A STRING
!   NOTE THAT BLANKS ARE STRIPPED AUTOMATICALLY
    IF(parchr > ' ')THEN

!     BEGIN A NEW STRING
      onword = .true.
      istr = istr + 1
      parstr(istr)(1:1) = parchr
      DO ilen = 2, nlstmx
        parstr(istr)(ilen:ilen) = ' '
      END DO
      ilen = 1
      lenstr(istr) = 1

    END IF

  END IF

! END OF LINE


END DO


RETURN
END SUBROUTINE paruni
