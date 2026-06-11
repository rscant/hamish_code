MODULE com_ppccom
        
use data_types
use com_chemin

! PPCCOM------------------------------------------------------------------------

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! PARAMETERS
! ==========
DOUBLE PRECISION :: zero, one, two, three
PARAMETER(zero = 0.0D0, one = 1.0D0, two = 2.0D0, three = 3.0D0)
DOUBLE PRECISION :: csctol
PARAMETER(csctol = 1.0D-6)
INTEGER :: ncinpt,ncrept,ncmech,ncthrm,ncoutp
PARAMETER(ncinpt=5, ncrept=6, ncmech=1, ncthrm=2, ncoutp=7)
INTEGER :: ienull,ieinfo,iewarn,ierror,iesevr,iefatl
PARAMETER(ienull=0, ieinfo=1, iewarn=2, ierror=3, iesevr=4, iefatl=5)
INTEGER :: ichnul,ichstr,ichend,ichint,ichsnt,ichrno
PARAMETER(ichnul=0, ichstr=1, ichend=2, ichint=3, ichsnt=4, ichrno=5)
INTEGER :: nfcmax
PARAMETER(nfcmax=5)

CHARACTER (LEN=50) :: blanks
PARAMETER( blanks='                                                  ')
CHARACTER (LEN=8) :: fnmech,fnthrm,fnoutp
PARAMETER(fnmech='mech.mec',fnthrm='thrm.thr',fnoutp='chem.chm')

! GLOBAL DATA
! ===========
DOUBLE PRECISION :: crtabl(nspcmx,nstpmx)
DOUBLE PRECISION :: cptabl(nspcmx,nstpmx)
DOUBLE PRECISION :: rfconv(nfcmax)
DOUBLE PRECISION :: rorder(nstpmx)

INTEGER :: nrtabl(nspcmx,nstpmx)
INTEGER :: nptabl(nspcmx,nstpmx)

INTEGER :: lennam(nspcmx)
INTEGER :: numspc(nspcmx)
INTEGER :: numstp(nstpmx)
INTEGER :: norder(nstpmx)
INTEGER :: numbdy(nbdymx)

CHARACTER (LEN=50) :: spcnam(nspcmx)

COMMON/ppccom/crtabl,cptabl,rfconv,rorder,  &
    nrtabl,nptabl,numspc,numstp,norder,numbdy, lennam,spcnam

! PPCCOM------------------------------------------------------------------------

END MODULE com_ppccom

