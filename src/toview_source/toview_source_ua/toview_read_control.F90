SUBROUTINE toview_read_control
 USE toview_common
 IMPLICIT NONE
 CHARACTER(LEN=80) :: fncont
 fncont = pncont//pnxdat
! CHECK FOR EXISTENCE OF CONTROL FILE
 INQUIRE(FILE=fncont,EXIST=fxcont)
 IF(fxcont)THEN

! CONTROL FILE EXISTS
   OPEN(UNIT=nccont,FILE=fncont,STATUS='OLD',FORM='FORMATTED')

! READ AND IGNORE THE HEADER
   READ(nccont,*)
   READ(nccont,*)
   READ(nccont,*)
   READ(nccont,*)
   READ(nccont,*)

! CONTROL PARAMETERS
! --------------TERS
! INPUT FORMAT--TERS
   READ(nccont,*)
   READ(nccont,*)nrifmt
   READ(nccont,*)

! RESULTS INPUT FILE ID FLAG
   READ(nccont,*)
   READ(nccont,*)irflag

   CLOSE(nccont)

 END IF
END SUBROUTINE toview_read_control
