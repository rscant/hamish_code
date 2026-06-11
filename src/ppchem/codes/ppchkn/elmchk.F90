FUNCTION elmchk(string,lenstr,ielem)

! *****************************************************************************

! ELMCHK
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! FINDS AN ELEMENT IN THE LIST OF REQUIRED ELEMENTS

! *****************************************************************************


! GLOBAL DATA
! ===========
use com_ppchkn


! FUNCTION
! ========
INTEGER :: elmchk


! ARGUMENTS
! =========
CHARACTER (LEN=2), INTENT(IN) :: string
INTEGER, INTENT(IN)           :: lenstr,ielem


! LOCAL DATA
! ==========
INTEGER :: jelem


! BEGIN
! =====
elmchk = 0

jelem = 0
DO WHILE (jelem < ielem)

  jelem = jelem + 1
  IF(string(1:lenstr) == elmsym(jelem)(1:lenstr))THEN
    elmchk = jelem
    EXIT
  END IF

END DO


RETURN
END FUNCTION elmchk
