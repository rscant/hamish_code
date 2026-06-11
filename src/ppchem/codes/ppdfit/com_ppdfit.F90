MODULE com_ppdfit
        
! HSIZES-----------------------------------------------------------------------

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! MAX NO OF SPECIES
INTEGER :: nspcmx
PARAMETER(nspcmx = 100)

! HSIZES-----------------------------------------------------------------------
! CHMDIF-----------------------------------------------------------------------

! CHEMISTRY FOR MOLECULAR TRANSPORT

! SPECIES STRINGS
CHARACTER (LEN=16) :: spcdif(nspcmx)

COMMON/chmdif/spcdif

! CHMDIF-----------------------------------------------------------------------
! DIFFUS-----------------------------------------------------------------------

! MIXTURE AVERAGED TRANSPORT

! MAX NUMBERS OF POLYNOMIAL COEFFICIENTS
INTEGER :: ndcfmx,nvcfmx,nccfmx
PARAMETER(ndcfmx = 10, nvcfmx = 10, nccfmx = 10)

! MOLECULAR TRANSPORT DATA
DOUBLE PRECISION :: diffco(ndcfmx,nspcmx,nspcmx)
DOUBLE PRECISION :: tdrcco(ndcfmx,nspcmx,nspcmx)
DOUBLE PRECISION :: wilko1(nspcmx,nspcmx),wilko2(nspcmx,nspcmx)
DOUBLE PRECISION :: viscco(nvcfmx,nspcmx)
DOUBLE PRECISION :: condco(nccfmx,nspcmx)
DOUBLE PRECISION :: pdifgb,tdifgb
DOUBLE PRECISION :: wmltdr

INTEGER :: isptdr(nspcmx)
INTEGER :: nsptdr
INTEGER :: nfmavt,nfmduf,nfmsor
INTEGER :: ncodif,ncotdr,ncovis,ncocon
INTEGER :: ncodm1,ncotm1,ncovm1,ncocm1

! CONTROL FLAGS
LOGICAL :: flmavt,flmtdr,flmsor,flmduf

COMMON/diffus/diffco,tdrcco,wilko1,wilko2,viscco,condco,  &
    pdifgb,tdifgb,wmltdr, isptdr,nsptdr,  &
    nfmavt,nfmsor,nfmduf, ncodif,ncotdr,ncovis,ncocon,  &
    ncodm1,ncotm1,ncovm1,ncocm1, flmavt,flmtdr,flmsor,flmduf

! DIFFUS-----------------------------------------------------------------------
! ACSIZE-----------------------------------------------------------------------

! ACTUAL SIZES
INTEGER :: nspec

COMMON/acsize/nspec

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
INTEGER :: ncdiff,ncoutp,ncrept
PARAMETER(ncdiff=5, ncoutp=2, ncrept=6)

! FILENAMES
CHARACTER (LEN=10) :: fnoutp
PARAMETER(fnoutp='diffit.dif')
CHARACTER (LEN=8) :: fndiff
PARAMETER(fndiff='diff.dif')

! PARAMS-----------------------------------------------------------------------

END MODULE com_ppdfit

