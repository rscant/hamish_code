MODULE com_mcmlib

use data_types

! MCMLIB----------------------------------------------------------------------

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! CELL INDEX PARAMETERS
INTEGER :: mcbits,mcocts
INTEGER :: mccbit,mccoct
INTEGER :: mlvbts,mlvblo,mlvbhi
INTEGER :: mlvbp1,mlvbp2,mlvbp3
PARAMETER(mcbits = 64, mcocts = 20)
PARAMETER(mccbit = 57, mccoct = 19)
PARAMETER(mlvblo = 58, mlvbhi = 62, mlvbts = 5)
PARAMETER(mlvbp1 = 59, mlvbp2 = 60, mlvbp3 = 61)

! MORTON CODE MANIPULATION DATA
INTEGER(KIND=int64) :: mlvstr(0:mcocts)
INTEGER(KIND=int64) :: mocstr(0:7)
INTEGER :: kcpwr2(0:mccoct)
INTEGER :: kcpwr8(0:mccoct)

COMMON/mcmlib/mlvstr,mocstr,kcpwr2,kcpwr8

! MCMLIB----------------------------------------------------------------------

END MODULE com_mcmlib
