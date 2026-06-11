FUNCTION elfind(string,lenstr)

! *****************************************************************************

! ELFIND
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! FINDS AN ELEMENT IN THE LIST OF STORED ELEMENTS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use com_ppchkn
! -----------------------------------------------------------------------------


! FUNCTION
! ========
INTEGER :: elfind


! ARGUMENTS
! =========
CHARACTER (LEN=2), INTENT(IN) :: string
INTEGER, INTENT(IN)           :: lenstr


! LOCAL DATA
! ==========
INTEGER :: jelem


! BEGIN
! =====
elfind = 0

IF(lenstr == 1)THEN

  jelem = 0
  DO WHILE (jelem < n1elem)

    jelem = jelem + 1
    IF(string(1:1) == elssym(jelem)(1:1))THEN
      elfind = jelem
      EXIT
    END IF

  END DO

ELSE IF(lenstr == 2)THEN

  jelem = n1elem
  DO WHILE (jelem < n2elem)

    jelem = jelem + 1
    IF(string(1:2) == elssym(jelem)(1:2))THEN
      elfind = jelem
      EXIT
    END IF

  END DO

END IF


RETURN
END FUNCTION elfind
