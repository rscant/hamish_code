MODULE com_pphfit
        
! HSIZES-----------------------------------------------------------------------

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! MAX NO OF SPECIES
INTEGER :: nspcmx
PARAMETER(nspcmx = 100)

! HSIZES-----------------------------------------------------------------------
! CHEMIC-----------------------------------------------------------------------

! PARAMETERS
! ==========
! MAX NO OF REACTION STEPS
INTEGER :: nstpmx
PARAMETER(nstpmx = 1000)

! THERMODYNAMIC DATA
! MAX NO OF TEMPERATURE INTERVALS, THERMO POLYNOMIAL COEFFICIENTS
INTEGER :: ntinmx,ncofmx
PARAMETER(ntinmx = 2, ncofmx = 11)
! MAX NO OF TEMPERATURE COEFFICIENTS, DITTO MINUS ONE
INTEGER :: nctmax,nctmm1
PARAMETER(nctmax = 5, nctmm1 = nctmax-1)

! CHEMICAL RATE DATA
! MAX NO OF THIRD BODIES
INTEGER :: nbdymx
PARAMETER(nbdymx = 100)
! MAX SIZE OF STEP SPECIES-LIST, STEP REACTANT-LIST
INTEGER :: nssmax,nrsmax
PARAMETER(nssmax = 20, nrsmax = 20)
! MAX NO OF LINDEMANN STEPS
INTEGER :: nllmax
PARAMETER(nllmax = 100)
! MAX NO OF PLOG PRESSURE LEVELS
INTEGER :: nplmax
PARAMETER(nplmax = 20)

! TRANSPORT COEFFICIENTS
DOUBLE PRECISION :: alamdc,rlamda,tlamda
PARAMETER(alamdc = 2.58D-5, rlamda = 7.0D-1, tlamda = 2.98D2)
DOUBLE PRECISION :: prantl
PARAMETER(prantl = 7.0D-1)

! UNIVERSAL GAS CONSTANT
DOUBLE PRECISION :: rguniv
PARAMETER(rguniv = 8.3142D3)


! CHEMICAL DATA
! =============
DOUBLE PRECISION :: amolcp(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: afitcp(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: amolgb(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: amascp(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: amasct(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: amasch(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: amascs(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: tintlo(ntinmx,nspcmx),tinthi(ntinmx,nspcmx)
DOUBLE PRECISION :: tfntlo(ntinmx,nspcmx),tfnthi(ntinmx,nspcmx)
DOUBLE PRECISION :: diffmu(nssmax,nstpmx),diffmw(nssmax,nstpmx)
DOUBLE PRECISION :: crspec(nssmax,nstpmx),cpspec(nssmax,nstpmx)
DOUBLE PRECISION :: effy3b(nspcmx,nbdymx)
DOUBLE PRECISION :: rparam(3,nstpmx)
DOUBLE PRECISION :: rclind(4,nllmax)
DOUBLE PRECISION :: rctroe(14,nllmax)
DOUBLE PRECISION :: rcsrif(8,nllmax)
DOUBLE PRECISION :: rcothr(3,nllmax)
DOUBLE PRECISION :: rcplog(4,nplmax,nllmax)
DOUBLE PRECISION :: wmolar(nspcmx),ovwmol(nspcmx),rgspec(nspcmx)
DOUBLE PRECISION :: clewis(nspcmx),olewis(nspcmx),olewpr(nspcmx)
DOUBLE PRECISION :: prefgb,alamda

INTEGER :: nsspec(nssmax,nstpmx)
INTEGER :: nrspec(nssmax,nstpmx),npspec(nssmax,nstpmx)
INTEGER :: nrcpec(nssmax,nstpmx),npcpec(nssmax,nstpmx)
INTEGER :: ncofcp(ntinmx,nspcmx)
INTEGER :: nfitcp(ntinmx,nspcmx)
INTEGER :: ncpoly(ntinmx,nspcmx),ncpom1(ntinmx,nspcmx)
INTEGER :: ncenth(ntinmx,nspcmx),ncenpy(ntinmx,nspcmx)
INTEGER :: nfpoly(ntinmx,nspcmx),nfpom1(ntinmx,nspcmx)
INTEGER :: nfenth(ntinmx,nspcmx),nfenpy(ntinmx,nspcmx)
INTEGER :: nsslen(nstpmx)
INTEGER :: nrslen(nstpmx),npslen(nstpmx)
INTEGER :: nrclen(nstpmx),npclen(nstpmx)
INTEGER :: mblist(nstpmx)
INTEGER :: mglist(nstpmx)
INTEGER :: mllist(nstpmx)
INTEGER :: mtlist(nstpmx)
INTEGER :: mslist(nstpmx)
INTEGER :: molist(nstpmx)
INTEGER :: mplist(nstpmx)
INTEGER :: ntint(nspcmx),nftint(nspcmx)
INTEGER :: ncplog(nllmax)
INTEGER :: nstep,nspm1,nbody,ngibb,nlind,ntroe,nsrif,nothr,nplog

! MAX LENGTH OF SPECIES SYMBOL STRINGS
INTEGER :: nspstr
PARAMETER(nspstr = 16)
! SPECIES AND THIRD BODY STRINGS MUST BE DECLARED AS CHARACTER*NSPSTR
CHARACTER (LEN=16) :: spcsym(nspcmx)
CHARACTER (LEN=16) :: bdysym(nspcmx)

! CHEMIC-----------------------------------------------------------------------
! ACSIZE-----------------------------------------------------------------------

! ACTUAL SIZES
INTEGER :: nspec

!COMMON/acsize/nspec

! ACSIZE-----------------------------------------------------------------------
! PARAMS-----------------------------------------------------------------------

! NUMBERS
DOUBLE PRECISION :: zero,one,two,three,four,six,ten,  &
    half,thrf,thrd,tthd,fthd,qrtr,sxth,eighth,twlfth
PARAMETER(zero=0.0D0, one=1.0D0, two=2.0D0, three=3.0D0,  &
    four=4.0D0, six=6.0D0, ten = 1.0D1)
PARAMETER(half=one/two,  thrf=three*half,  thrd=one/three,  &
    tthd=two*thrd, fthd=two*tthd,    qrtr=one/four,  &
    sxth=thrd/two, eighth=qrtr*half, twlfth = thrd*qrtr)

! UNIT NUMBERS
INTEGER :: ncchem,nccout,ncrept
PARAMETER(ncchem=1, nccout=2, ncrept=6)

! FILENAMES
CHARACTER (LEN=10) :: fncout
PARAMETER(fncout='chhfit.chm')
CHARACTER (LEN=8) :: fnchem
PARAMETER(fnchem='chem.chm')

! PARAMS-----------------------------------------------------------------------

END MODULE com_pphfit
