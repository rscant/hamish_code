MODULE com_chemin

use data_types

! CHEMIN-----------------------------------------------------------------------

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! PARAMETERS
! ==========
INTEGER :: nelmax,nstpmx,nbdymx
PARAMETER(nelmax = 200, nspcmx = 100, nstpmx = 1000, nbdymx = 100)
INTEGER :: ngibmx,nlndmx,nplgmx
PARAMETER(ngibmx = 100, nlndmx = 100, nplgmx = 100)
INTEGER :: nlsmax,nssmax,nrsmax
PARAMETER(nlsmax = 20, nssmax = 20, nrsmax = 10)
INTEGER :: nplmax
PARAMETER(nplmax = 20)
INTEGER :: ntinmx,ncofmx
PARAMETER(ntinmx = 2, ncofmx = 7)
INTEGER :: nspsym, nelsym
PARAMETER(nspsym = 16, nelsym = 2)

! CHEMICAL DATA
! =============
DOUBLE PRECISION :: acofcp(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: tintlo(ntinmx,nspcmx),tinthi(ntinmx,nspcmx)
DOUBLE PRECISION :: diffmu(nlsmax,nstpmx)
DOUBLE PRECISION :: crspec(nlsmax,nspcmx),cpspec(nlsmax,nspcmx)
DOUBLE PRECISION :: effy3b(nspcmx,nbdymx)
DOUBLE PRECISION :: rparam(3,nstpmx)
DOUBLE PRECISION :: rclind(4,nlndmx)
DOUBLE PRECISION :: rctroe(14,nlndmx)
DOUBLE PRECISION :: rcsrif(8,nlndmx)
DOUBLE PRECISION :: rcothr(3,nlndmx)
DOUBLE PRECISION :: rcplog(4,nplmax,nplgmx)
DOUBLE PRECISION :: wmolar(nspcmx),clewis(nspcmx)
DOUBLE PRECISION :: elmmas(nelmax)
DOUBLE PRECISION :: prefgb

INTEGER :: nlstep(nlsmax,nspcmx)
INTEGER :: nsspec(nssmax,nstpmx)
INTEGER :: nrspec(nrsmax,nstpmx),npspec(nrsmax,nstpmx)
INTEGER :: nrcpec(nrsmax,nstpmx),npcpec(nrsmax,nstpmx)
INTEGER :: ncofcp(ntinmx,nspcmx)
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
INTEGER :: nlslen(nspcmx)
INTEGER :: lensym(nspcmx)
INTEGER :: lenelm(nelmax)
INTEGER :: ntint(nspcmx)
INTEGER :: lenbdy(nbdymx)
INTEGER :: nlglen(ngibmx)
INTEGER :: ncplog(nplgmx)
INTEGER :: nelem,nspec,nstep,nbody,ngibb,nlind,ntroe,nsrif,nothr,nplog

CHARACTER (LEN=16) :: spcsym(nspcmx)
CHARACTER (LEN=16) :: bdysym(nspcmx)
CHARACTER (LEN=2)  :: elmsym(nelmax)

! CHEMIN-----------------------------------------------------------------------

END MODULE com_chemin

