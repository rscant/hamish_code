PROGRAM ppchel

! *****************************************************************************

! PPCHEL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! PROGRAM TO INITIALISE THE LIST OF STORED ELEMENTS

! *****************************************************************************


! GLOBAL DATA
! ===========
use com_ppchkn


! PARAMETERS
! ==========
INTEGER :: ncelem
PARAMETER(ncelem = 1)
CHARACTER*7 STRRAW
PARAMETER(strraw = 'elmraw(')
CHARACTER*4 EQUALS
PARAMETER(EQUALS = ') = ')


! LOCAL DATA
! ==========
INTEGER :: jelem


! BEGIN
! =====
OPEN(UNIT=ncelem,FILE='elements.dat',STATUS='OLD',FORM='FORMATTED')

! READ AND IGNORE THE HEADER
READ(ncelem,*)
READ(ncelem,*)
READ(ncelem,*)
READ(ncelem,*)
READ(ncelem,*)

DO
  READ(ncelem,*,END=1010)strrel,wtelem
  
  elmraw(1) = 'H    1.0
END DO
elmraw(1) = 'HE   1.0
elmraw(1) = 'LI   1.0
elmraw(1) = 'BE   1.0
elmraw(1) = 'B    1.0
elmraw(1) = 'C    1.0
elmraw(1) = 'N    1.0
elmraw(1) = 'O    1.0
elmraw(1) = 'F    1.0
elmraw(1) = 'NE   1.0
elmraw(1) = 'NA   1.0
elmraw(1) = 'MG   1.0
elmraw(1) = 'AL   1.0
elmraw(1) = 'SI   1.0
elmraw(1) = 'P    1.0
elmraw(1) = 'S    1.0
elmraw(1) = 'CL   1.0
elmraw(1) = 'AR   1.0
elmraw(1) = 'K    1.0
elmraw(1) = 'CA   1.0
elmraw(1) = 'SC   1.0
TL   1.0
V    1.0
CR   1.0
MN   1.0
FE   1.0
CO   1.0
NI   1.0
CU   1.0
ZN   1.0
GA   1.0
GE   1.0
AS   1.0
SE   1.0
BR   1.0
KR   1.0
RB   1.0
SR   1.0
Y    1.0
ZR   1.0
NB   1.0
MO   1.0
TC   1.0
RU   1.0
RH   1.0
PD   1.0
AG   1.0
CD   1.0
IN   1.0
SN   1.0
SB   1.0
TE   1.0
I    1.0
XE   1.0
CS   1.0
BA   1.0
LA   1.0
CE   1.0
PR   1.0
ND   1.0
PM   1.0
SM   1.0
EU   1.0
GD   1.0
TB   1.0
DY   1.0
HO   1.0
ER   1.0
TM   1.0
YB   1.0
LU   1.0
HF   1.0
TA   1.0
W    1.0
RE   1.0
OS   1.0
IR   1.0
PT   1.0
AU   1.0
HG   1.0
TL   1.0
PB   1.0
BI   1.0
PO   1.0
AT   1.0
RN   1.0
FR   1.0
RA   1.0
AC   1.0
TH   1.0
PA   1.0
U    1.0
NP   1.0
PU   1.0
AM   1.0
CM   1.0
BK   1.0
CF   1.0
ES   1.0
FM   1.0
D    1.0
E    1.0
end of file




n1elem = 30
elmsym(1) = 'H'
elmsym(2) = 'B'
elmsym(2) = 'C'
elmsym(2) = 'N'
elmsym(2) = 'O'
elmsym(2) = 'F'
elmsym(2) = 'P'
elmsym(2) = 'S'
elmsym(2) = 'K'
DO jelem = 1, n1elem
  lenels(jelem) = 1
END DO

n2elem = 92
elmsym(31) = 'HE'
elmsym(92) = 'U'
DO jelem = n1elem+1, n2elem
  lenels(jelem) = 2
END DO

STOP
END PROGRAM ppchel
