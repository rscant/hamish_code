MODULE toview_common

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! TOVIEW
! ======

! AUTHOR
! ------
! R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 02-MAY-2010:  CREATED
! 29-APR-2014:  RSC MULTIDIMENSIONAL DOMAIN
! 30-AUG-2021:  RSC REMOVE REDUNDANT M-CODES

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POSTPROCESSES THE RESULTS
! FOR INPUT TO PARAVIEW

! FILES: RESULTS INPUT FILES     - UNIT NCRESO - NAMES FNRESO - UNFORMATTED
!        PARAVIEW OUTPUT FILES   - UNIT NCVIEW - NAMES FNVIEW - FORMATTED
!        PARAVIEW PARALLEL FILE  - UNIT NCVIEW - NAMES FNPVUE - FORMATTED
!        CONTROL FILE (OPTIONAL) - UNIT NCCONT - NAME  FNCONT - FORMATTED

! *****************************************************************************


! PARAMETERS
! ==========
! NUMERICAL PARAMETERS
  DOUBLE PRECISION :: zero,one,two,half
  PARAMETER(zero = 0.0D0, one = 1.0D0, two = 2.0D0, half = 5.0D-1)

! MAX NO OF CELLS,LEVELS,COMPONENTS,SPECIES
  INTEGER :: ncelmx,nlevmx,ncmpmx,nspcmx
  PARAMETER(ncelmx = 1000000, nlevmx = 18, ncmpmx = 3, nspcmx = 9)
! MAX NO OF POINTS,VERTICES nlevmx = 18, ncmpmx = 3, nspcmx = 9)
  INTEGER :: nptsmx,nvrtmx
  PARAMETER(nptsmx = 8000000, nvrtmx = 8)

! RSC 29-APR-2014 MULTID
  DOUBLE PRECISION :: celtol
 !PARAMETER(celtol = 1.0D-10)
  PARAMETER(celtol = 1.0D-20)

! FILTER TOLERANCES
  DOUBLE PRECISION :: dtol,utol,etol,ttol,ptol,ytol
  PARAMETER(dtol = 1.0D-6, utol = 1.0D-6, etol = 1.0D-6)
  PARAMETER(ttol = 1.0D-6, ptol = 1.0D-6, ytol = 1.0D-10)

! FILENAME COMPONENTS
  CHARACTER (LEN=8) :: pncont
  CHARACTER (LEN=4) :: pnreso,pnview
  CHARACTER (LEN=4) :: pnxdat,pnxres,pnxvtu
  CHARACTER (LEN=5) :: pnpvue,pnpvtu
  PARAMETER(pncont = 'contview')
  PARAMETER(pnreso = 'reso', pnview = 'view')
  PARAMETER(pnxdat = '.dat', pnxres = '.res')
  PARAMETER(pnxvtu = '.vtu', pnpvue = 'pview',pnpvtu = '.pvtu')

  INTEGER :: lpcont,lpreso,lpview,lpxdat,lpxres,lpxvtu,lppvue,lppvtu
  PARAMETER(lpcont = 8, lpreso = 4, lpview = 4)
  PARAMETER(lpxdat = 4, lpxres = 4)
  PARAMETER(lpxvtu = 4, lppvue = 5, lppvtu = 5)

! OUTPUT FILE LINE LENGTH
  INTEGER :: lenlin
  PARAMETER(lenlin = 79)


! LOCAL DATA
! ==========
  DOUBLE PRECISION :: yrun(nspcmx,ncelmx)
  DOUBLE PRECISION :: urun(ncmpmx,ncelmx)
  DOUBLE PRECISION :: points(ncmpmx,nptsmx)
  DOUBLE PRECISION :: vsign(ncmpmx,nvrtmx)
  DOUBLE PRECISION :: xcentr(ncelmx)
  DOUBLE PRECISION :: ycentr(ncelmx)
  DOUBLE PRECISION :: zcentr(ncelmx)
  DOUBLE PRECISION :: srun(ncelmx)
  DOUBLE PRECISION :: drun(ncelmx),trun(ncelmx),prun(ncelmx)
  DOUBLE PRECISION :: erun(ncelmx)
  DOUBLE PRECISION :: hcsize(0:nlevmx)
  DOUBLE PRECISION :: xgphyr,ygphyr,zgphyr
  DOUBLE PRECISION :: etime,tstep,errold,errldr

  INTEGER :: icnect(nptsmx)
  INTEGER :: nlevel(ncelmx)
  INTEGER :: irproc,nrproc
  INTEGER :: nblevl,nlevl,ncell,nspec
  INTEGER :: jcell,jspec,jlevl,jcomp,jvert,kvert,jpoint
!INTEGER :: nccont,ncreso,ncview,ncpvue
  INTEGER, PARAMETER :: ncreso=1, nccont=2, ncpvue=7, ncview=8
  INTEGER :: lncont,lnreso,lnview,lnpvue
  INTEGER :: iproc,nrprm1
  INTEGER :: nrifmt,irflag
  INTEGER :: npoint,nvert,ictype
  CHARACTER (LEN=30) :: specnm(nspcmx),specpm(nspcmx)
  CHARACTER (LEN=30) :: specsc(nspcmx),specpc(nspcmx)
  CHARACTER (LEN=80) :: fnreso,fnview,fnpvue
  CHARACTER (LEN=79) :: aline
  CHARACTER (LEN=6) :: pnproc
  CHARACTER (LEN=4) :: pnflag
  CHARACTER (LEN=2) :: pnspec
  LOGICAL :: fxcont

END MODULE toview_common
