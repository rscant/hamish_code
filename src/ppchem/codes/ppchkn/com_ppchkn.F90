MODULE com_ppchkn
        
use data_types
use com_chemin

! PPCHKN------------------------------------------------------------------------

! PARAMETERS
! ==========
DOUBLE PRECISION :: zero, one, two, three
PARAMETER(zero = 0.0D0, one = 1.0D0, two = 2.0D0, three = 3.0D0)
DOUBLE PRECISION :: csctol
PARAMETER(csctol = 1.0D-6)
INTEGER :: ncinpt,ncthmo,ncspec,ncmech,ncrept,ncthrm,ncchem
PARAMETER(ncinpt=1,ncthmo=2,ncspec=3,ncmech=4,ncrept=7,ncthrm=8,ncchem=9)
INTEGER :: ienull,ieinfo,iewarn,ierror,iesevr,iefatl
PARAMETER(ienull=0, ieinfo=1, iewarn=2, ierror=3, iesevr=4, iefatl=5)
INTEGER :: ichnul,ichacs,ichsym,ichstr,ichint,ichsnt,ichrno,ichfno,ichdel
PARAMETER(ichnul=0, ichacs=1, ichsym=2, ichars=3, ichard=4,  &
          ichint=5, ichsnt=6, ichrno=7, ichfno=8, ichdel=9)
INTEGER :: nrnull,nrirev,nrgibb,nr3bdy,nr3bpd,nr3bps,nrphot,nrelec
PARAMETER(nrnull=0, nrirev=1, nrgibb=2,  &
          nr3bdy=3, nr3bpd=4, nr3bps=5,  &
          nrphot=6, nrelec=7)
INTEGER :: nanull,nairev,nagibb,na3bdy,na3bpd,na3bps,naphot,naelec,  &
           nalohi,nalind,natroe,nasrif,naothr,naplog,naunit
PARAMETER(nanull=0, nairev=1, narrev=2,  &
          na3bdy=3, na3bpd=4, na3bps=5,  &
          naphot=6, naelec=7,  &
          nalohi=8, nalind=9, natroe=10, nasrif=11, naothr=12,  &
          naplog=13,naunit=14)
INTEGER :: nstrmx
PARAMETER(nstrmx=40)
INTEGER :: ncntmx
PARAMETER(ncntmx=10)
INTEGER :: nfcmax
PARAMETER(nfcmax=5)
INTEGER :: nrspmx
PARAMETER(nrspmx=12)
INTEGER :: nrstmx
PARAMETER(nrstmx=5)
INTEGER :: nauxmx
PARAMETER(nauxmx=10)

CHARACTER (LEN=50) :: blanks
PARAMETER( blanks='                                                  ')
CHARACTER (LEN=8) :: fninpt,fnspec,fnmech,fnrept,fnthrm,fnchem
PARAMETER(fninpt='chem.chk')
PARAMETER(fnspec='spec.spc',fnmech='mech.mec',fnrept='rept.rpt')
PARAMETER(fnthrm='thrm.thr',fnchem='chem.chm')
CHARACTER (LEN=10) :: fnthmo
PARAMETER(fnthmo='thermo.dat')

! GLOBAL DATA
! ===========
DOUBLE PRECISION :: crtabl(nspcmx,nstpmx)
DOUBLE PRECISION :: cptabl(nspcmx,nstpmx)
DOUBLE PRECISION :: rvparm(3,nstpmx)
DOUBLE PRECISION :: aspelm(5,nspcmx)
DOUBLE PRECISION :: elsmas(nelmax)
DOUBLE PRECISION :: rorder(nstpmx)
DOUBLE PRECISION :: rfconv(nfcmax)
DOUBLE PRECISION :: rfunit(nfcmax)

INTEGER :: nrtabl(nspcmx,nstpmx)
INTEGER :: nptabl(nspcmx,nstpmx)

INTEGER :: nspelm(5,nspcmx)
INTEGER :: nselem(nspcmx)
INTEGER :: nrvstp(nstpmx)

INTEGER :: n3bspc(nspcmx,nbdymx)
INTEGER :: lennam(nspcmx)
INTEGER :: numspc(nspcmx)
INTEGER :: numstp(nstpmx)
INTEGER :: norder(nstpmx)
INTEGER :: numbdy(nbdymx)
INTEGER :: n3bsno(nbdymx)
INTEGER :: lenels(nelmax)
INTEGER :: ilread,ilcont
INTEGER :: n1elem,n2elem
INTEGER :: nselec

CHARACTER (LEN=50) :: spcnam(nspcmx)
CHARACTER (LEN=16) :: bdyspc(nspcmx)
CHARACTER (LEN=2)  :: elssym(nelmax)

! PPCHKN------------------------------------------------------------------------

END MODULE com_ppchkn

