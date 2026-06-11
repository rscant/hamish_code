MODULE com_ppdcom
        
use com_diffin

! PPCCOM------------------------------------------------------------------------

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! PARAMETERS
! ==========
DOUBLE PRECISION :: avogno,boltzc
PARAMETER(avogno = 6.02214129D26, boltzc = 1.3806488D-23)

DOUBLE PRECISION :: dimtol
PARAMETER(dimtol = 1.0D-35)

DOUBLE PRECISION :: tfitlo,tfithi
PARAMETER(tfitlo = 2.0D2, tfithi = 3.0D3)

DOUBLE PRECISION :: zero, one, two, three
PARAMETER(zero = 0.0D0, one = 1.0D0, two = 2.0D0, three = 3.0D0)

DOUBLE PRECISION :: half
PARAMETER(half = 5.0D-1)

DOUBLE PRECISION :: vsfact,difact
PARAMETER(vsfact = 5.0D0/1.6D1, difact = 3.0D0/1.6D1)

DOUBLE PRECISION :: trefzd
PARAMETER(trefzd = 2.98D2)

INTEGER :: ncinpt,ncrept,ncspec,ncthmo,nctran,ncdiff,nccoll,ncoutp
PARAMETER(ncinpt=5, ncrept=6,  &
    ncspec=1, ncthmo=2, nctran=3, ncdiff=3, nccoll=4, ncoutp=7)

INTEGER :: ienull,ieinfo,iewarn,ierror,iesevr,iefatl
PARAMETER(ienull=0, ieinfo=1, iewarn=2, ierror=3, iesevr=4, iefatl=5)

INTEGER :: ichnul,ichstr,ichend,ichint,ichsnt,ichrno,ichfno
PARAMETER(ichnul=0,  &
    ichstr=1, ichend=2, ichint=3, ichsnt=4, ichrno=5, ichfno=6)

INTEGER :: ntinmx,ncofmx
PARAMETER(ntinmx=2, ncofmx=7)

INTEGER :: ntrdmx,ndelmx
PARAMETER(ntrdmx=40, ndelmx=10)

INTEGER :: nfitmx,nfcomx
PARAMETER(nfitmx=40, nfcomx=5)

INTEGER :: nstrmx,nspsym
PARAMETER(nstrmx=50, nspsym=16)

CHARACTER (LEN=50) :: blanks
PARAMETER( blanks='                                                  ')

CHARACTER (LEN=22) :: fndiff,fncoll
PARAMETER(fndiff='diffdata/diffusion.dat')
PARAMETER(fncoll='diffdata/collision.dat')
CHARACTER (LEN=8) :: fnspec,fnthmo,fnoutp
PARAMETER(fnspec ='spec.spc',fnthmo='thrm.thr',fnoutp='diff.dif')
CHARACTER (LEN=8) :: fntran
PARAMETER(fntran ='tran.trn')

! GLOBAL DATA
! ===========
DOUBLE PRECISION :: acofcp(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: tintlo(ntinmx,nspcmx),tinthi(ntinmx,nspcmx)
DOUBLE PRECISION :: omeg11(ntrdmx,ndelmx),omeg22(ntrdmx,ndelmx)
DOUBLE PRECISION :: astar(ntrdmx,ndelmx),bstar(ntrdmx,ndelmx)
DOUBLE PRECISION :: cstar(ntrdmx,ndelmx)
DOUBLE PRECISION :: tred11(ntrdmx),tred22(ntrdmx)
DOUBLE PRECISION :: tredaa(ntrdmx),tredbb(ntrdmx),tredcc(ntrdmx)
DOUBLE PRECISION :: delr11(ndelmx),delr22(ndelmx)
DOUBLE PRECISION :: delraa(ndelmx),delrbb(ndelmx),delrcc(ndelmx)
DOUBLE PRECISION :: wmolar(nspcmx),emomas(nspcmx),clewis(nspcmx)
DOUBLE PRECISION :: epsokb(nspcmx),sigmad(nspcmx)
DOUBLE PRECISION :: dimomu(nspcmx),polalf(nspcmx),zedrot(nspcmx)
DOUBLE PRECISION :: rguniv
DOUBLE PRECISION :: cljp2k,cljd2m,cdm2si,cpl2m3
DOUBLE PRECISION :: pi,twopi,rootpi,rootwo
INTEGER :: ncofcp(ntinmx,nspcmx)
INTEGER :: ntint(nspcmx)
INTEGER :: imgeom(nspcmx)
INTEGER :: lennam(nspcmx)
INTEGER :: numspc(nspcmx)
INTEGER :: ntrd11,ntrd22,ntrdaa,ntrdbb,ntrdcc
INTEGER :: ndel11,ndel22,ndelaa,ndelbb,ndelcc

CHARACTER (LEN=50) :: spcnam(nspcmx)

LOGICAL :: spcfld(nspcmx)
LOGICAL :: fpolar(nspcmx)
LOGICAL :: fltran

! PPCCOM------------------------------------------------------------------------

END MODULE com_ppdcom

