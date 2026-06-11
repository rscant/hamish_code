MODULE com_chemin

use data_types

! CHEMIN-----------------------------------------------------------------------

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! PARAMETERS
! ==========
INTEGER :: nspcmx,nstpmx,nbdymx
PARAMETER(nspcmx = 100, nstpmx = 1000, nbdymx = 10)
INTEGER :: ngibmx,nlndmx
PARAMETER(ngibmx = 100, nlndmx = 10)
INTEGER :: nlsmax,nssmax,nrsmax
PARAMETER(nlsmax=20, nssmax=20, nrsmax=10)
INTEGER :: nlgmax,nllmax
PARAMETER(nlgmax=20, nllmax=20)
INTEGER :: ntinmx,ncofmx
PARAMETER(ntinmx=2, ncofmx=7)

! CHEMICAL DATA
! =============
DOUBLE PRECISION :: acofcp(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: tintlo(ntinmx,nspcmx),tinthi(ntinmx,nspcmx)
DOUBLE PRECISION :: diffmu(nlsmax,nspcmx)
DOUBLE PRECISION :: crspec(nlsmax,nspcmx),cpspec(nlsmax,nspcmx)
DOUBLE PRECISION :: effy3b(nspcmx,nbdymx)
DOUBLE PRECISION :: difgib(nlgmax,ngibmx)
DOUBLE PRECISION :: rparam(3,nstpmx)
DOUBLE PRECISION :: rclind(4,nllmax)
DOUBLE PRECISION :: rctroe(14,nllmax)
DOUBLE PRECISION :: rcsrif(8,nllmax)
DOUBLE PRECISION :: rcothr(3,nllmax)
DOUBLE PRECISION :: wmolar(nspcmx),clewis(nspcmx)
DOUBLE PRECISION :: prefgb

INTEGER :: nlstep(nlsmax,nspcmx)
INTEGER :: nsspec(nssmax,nstpmx)
INTEGER :: nrspec(nrsmax,nstpmx),npspec(nrsmax,nstpmx)
INTEGER :: nrcpec(nrsmax,nstpmx),npcpec(nrsmax,nstpmx)
INTEGER :: mgspec(nlgmax,ngibmx)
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
INTEGER :: nlslen(nspcmx)
INTEGER :: lensym(nspcmx)
INTEGER :: ntint(nspcmx)
INTEGER :: lenbdy(nbdymx)
INTEGER :: nlglen(ngibmx)
INTEGER :: nspec,nstep,nbody,ngibb,nlind,ntroe,nsrif,nothr

CHARACTER (LEN=10) :: spcsym(nspcmx)
CHARACTER (LEN=10) :: bdysym(nspcmx)

COMMON/chemin/acofcp,tintlo,tinthi, diffmu,crspec,cpspec,effy3b,difgib,  &
    rparam,rclind,rctroe,rcsrif,rcothr, wmolar,clewis,prefgb,  &
    nlstep,nsspec,nrspec,npspec,nrcpec,npcpec, mgspec,ncofcp,  &
    nsslen,nrslen,npslen,nrclen,npclen,  &
    mblist,mglist,mllist,mtlist,mslist,molist,  &
    nlslen,lensym,ntint,lenbdy,nlglen,  &
    nspec,nstep,nbody,ngibb,nlind,ntroe,nsrif,nothr, spcsym,bdysym

! CHEMIN-----------------------------------------------------------------------

END MODULE com_chemin

