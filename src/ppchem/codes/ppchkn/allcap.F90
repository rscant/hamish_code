FUNCTION allcap(string,lenstr)

! *****************************************************************************

! ALLCAP
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! CONVERTS A STRING TO UPPER CASE

! *****************************************************************************


! FUNCTION
! ========
CHARACTER (LEN=*) :: allcap
!CHARACTER (LEN=50) :: allcap


! ARGUMENTS
! =========
CHARACTER (LEN=*), INTENT(IN) :: string
!CHARACTER (LEN=50), INTENT(IN) :: string
INTEGER, INTENT(IN)            :: lenstr


! LOCAL DATA
! ==========
INTEGER :: istr
INTEGER :: iupper,ilower


! BEGIN
! =====
allcap(1:lenstr) = string(1:lenstr)
iupper = ICHAR('A')
ilower = ICHAR('a')
DO istr  = 1,lenstr
  IF((string(istr:istr) >= 'a').AND.(string(istr:istr) <= 'z'))  &
    allcap(istr:istr) = CHAR(ICHAR(string(istr:istr)) + iupper - ilower)
END DO


RETURN
END FUNCTION allcap
