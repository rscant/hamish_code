PROGRAM stoich

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! STOICH
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 16-JUN-2020:  CREATED

! DESCRIPTION
! -----------
! THIS PROGRAM COMPUTES MASS FRACTIONS FOR FUEL-AIR MIXTURES

! *****************************************************************************


! PARAMETERS
! ==========
DOUBLE PRECISION :: emaso2,emasn2,airnum,airden
PARAMETER(emaso2 = 3.2D1, emasn2 = 2.8D1)
PARAMETER(airnum = 7.9D1, airden = 2.1D1)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: fmasfu,fmaso2,fmasn2
DOUBLE PRECISION :: soxmol,totmas
DOUBLE PRECISION :: eqstrt,eqfini,eqintv,eqrval
DOUBLE PRECISION :: fracfu,fraco2,fracn2
INTEGER :: ieqval,neqval


! BEGIN
! =====

! =============================================================================

! INITIALISATION
! ==============
fmaso2 = emaso2
fmasn2 = emasn2*airnum/airden

! READ THE FUEL MOLAR MASS AND THE STOICHIOMETRIC OXYGEN MOLE NUMBER
WRITE(6,*)'Enter fuel mol mass and stoic O2 mol number:'
READ(5,*)fmasfu,soxmol
WRITE(6,*)'Enter equiv ratio start, finish and no of values:'
READ(5,*)eqstrt,eqfini,neqval

! =============================================================================

! TERMINATION
! ===========
eqintv = (eqfini - eqstrt)/REAL(neqval-1)
DO ieqval = 1,neqval
  eqrval = eqstrt + (ieqval-1)*eqintv
  fraco2 = soxmol*fmaso2/eqrval
  fracn2 = soxmol*fmasn2/eqrval
  totmas = fmasfu + fraco2 + fracn2
  fracfu = fmasfu/totmas
  fraco2 = fraco2/totmas
  fracn2 = fracn2/totmas
  WRITE(6,'(4(1PE16.8))')eqrval,fracfu,fraco2,fracn2
END DO

! =============================================================================


STOP
END PROGRAM stoich
