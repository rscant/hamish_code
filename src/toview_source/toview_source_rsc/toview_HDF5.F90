PROGRAM toview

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
! 29-APR-2014:  RSC MULTIDIMENSIONAL DOMIAN
! 29-AUG-2021:  RSC RESULTS INPUT FILE IN HDF5 FORMAT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POSTPROCESSES THE RESULTS
! FOR INPUT TO PARAVIEW

! FILES: RESULTS INPUT FILE      - NAME H5_FNRESO - HDF5 FORMAT
!        PARAVIEW OUTPUT FILES   - UNIT NCVIEW - NAMES FNVIEW   - FORMATTED
!        PARAVIEW PARALLEL FILE  - UNIT NCVIEW - NAMES FNPVUE   - FORMATTED
!        CONTROL FILE (OPTIONAL) - UNIT NCCONT - NAME  FNCONT   - FORMATTED

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use hdf5
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! NUMERICAL PARAMETERS
DOUBLE PRECISION :: zero,one,two,half
PARAMETER(zero = 0.0D0, one = 1.0D0, two = 2.0D0, half = 5.0D-1)

! MAX NO OF CELLS,LEVELS,COMPONENTS,SPECIES
INTEGER :: ncelmx,nlevmx,ncmpmx,nspcmx
PARAMETER(ncelmx = 1000000, nlevmx = 18, ncmpmx = 3, nspcmx = 18)
! MAX NO OF POINTS,VERTICES nlevmx = 18, ncmpmx = 3, nspcmx = 18)
INTEGER :: nptsmx,nvrtmx
PARAMETER(nptsmx = 8000000, nvrtmx = 8)
! MAX SIZE OF M-CODE000000, nvrtmx = 8)
INTEGER :: nindmx
PARAMETER(nindmx = 2)

! RSC 29-APR-2014 MULTID
DOUBLE PRECISION :: celtol
PARAMETER(celtol = 1.0D-10)

! FILTER TOLERANCES
DOUBLE PRECISION :: dtol,utol,etol,ttol,ptol,ytol
PARAMETER(dtol = 1.0D-6, utol = 1.0D-6, etol = 1.0D-6)
PARAMETER(ttol = 1.0D-6, ptol = 1.0D-6, ytol = 1.0D-10)

! FILENAME COMPONENTS
CHARACTER (LEN=8) :: pncont
CHARACTER (LEN=4) :: pnreso,pnview
CHARACTER (LEN=4) :: pnxdat,pnxres,pnxvtu
CHARACTER (LEN=3) :: pnxdh5
CHARACTER (LEN=5) :: pnpvue,pnpvtu
PARAMETER(pncont = 'contview')
PARAMETER(pnreso = 'reso', pnview = 'view')
PARAMETER(pnxdat = '.dat', pnxres = '.res', pnxdh5 = '.h5')
PARAMETER(pnxvtu = '.vtu', pnpvue = 'pview',pnpvtu = '.pvtu')

INTEGER :: lpcont,lpreso,lpview,lpxdat,lpxres,lpxvtu,lppvue,lppvtu
INTEGER :: lpxdh5
PARAMETER(lpcont = 8, lpreso = 4, lpview = 4)
PARAMETER(lpxdat = 4, lpxres = 4, lpxdh5 = 3)
PARAMETER(lpxvtu = 4, lppvue = 5, lppvtu = 5)

! OUTPUT FILE LINE LENGTH
INTEGER :: lenlin
PARAMETER(lenlin = 79)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: yrun(nspcmx,ncelmx)
DOUBLE PRECISION :: xyzc(ncmpmx,ncelmx)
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
DOUBLE PRECISION :: rhdata(8)
DOUBLE PRECISION :: xgphyr,ygphyr,zgphyr
DOUBLE PRECISION :: etime,tstep,errold,errldr
DOUBLE PRECISION :: halfcx,halfcy,halfcz

INTEGER :: icnect(nptsmx)
INTEGER :: nlevel(ncelmx)
INTEGER :: irproc,nrproc,nrprm1
INTEGER :: nproc,nblevl,nlevl,ncell,nspec
INTEGER :: jcell,jspec,jlevl,jcomp,jvert,kvert,jpoint
INTEGER :: nccont,ncreso,ncview,ncpvue
INTEGER :: lncont,lnreso,lnview,lnpvue
INTEGER :: nrifmt,irflag
INTEGER :: npoint,nvert,ictype

INTEGER(:: hid_t) id_space,id_dset,id_plist,id_file,id_memspace
INTEGER(:: hsize_t) nhdims(3)
INTEGER(:: hsize_t) nhval1(1)
INTEGER(:: hsize_t) nhval2(2)
INTEGER(:: hsize_t) nhofst(3)
INTEGER :: ihdata(5)
INTEGER :: ierror
CHARACTER (LEN=5) :: dset_name

CHARACTER (LEN=30) :: specnm(nspcmx),specpm(nspcmx)
CHARACTER (LEN=30) :: specsc(nspcmx),specpc(nspcmx)
CHARACTER (LEN=80) :: fncont,fnview,fnpvue
CHARACTER (LEN=60) :: h5_fnreso
CHARACTER (LEN=79) :: aline
CHARACTER (LEN=6) :: pnproc
CHARACTER (LEN=4) :: pnflag
CHARACTER (LEN=2) :: pnspec
LOGICAL :: fxcont


! BEGIN
! =====

! =============================================================================

! OPEN HDF5 LIBRARY
! =================
CALL h5open_f(ierror)
IF(ierror/=0)THEN
  WRITE(6,*)'H5OPEN','error opening HDF5 library'
  STOP
END IF

! =============================================================================

! SET PARAMETERS AND CONSTANTS
! ============================
ncreso = 1
nccont = 2
ncpvue = 7
ncview = 8

! VERTEX SIGNS
DO kvert = 1,8
  DO jvert = 1,3
    vsign(jvert,kvert) = one
  END DO
END DO
DO kvert = 1,4
  vsign(3,kvert) = -one
END DO
vsign(2,1) = -one
vsign(2,2) = -one
vsign(2,5) = -one
vsign(2,6) = -one
vsign(1,1) = -one
vsign(1,3) = -one
vsign(1,5) = -one
vsign(1,7) = -one

! CELL TYPE
ictype = 11

! -----------------------------------------------------------------------------

! BUILD THE FILENAME FOR THE CONTROL FILE
fncont = pncont//pnxdat
lncont = lpcont + lpxdat

! =============================================================================

! CONTROL PARAMETERS
! ==================
nrifmt = 1
irflag = 0

! -----------------------------------------------------------------------------

! CHECK FOR EXISTENCE OF CONTROL FILE
INQUIRE(FILE=fncont,EXIST=fxcont)
IF(fxcont)THEN

! CONTROL FILE EXISTS
  OPEN(UNIT=nccont,FILE=fncont,STATUS='OLD',FORM='FORMATTED')

! READ AND IGNORE THE HEADER
  READ(nccont,*)
  READ(nccont,*)
  READ(nccont,*)
  READ(nccont,*)
  READ(nccont,*)

! CONTROL PARAMETERS
! --------------TERS
! INPUT FORMAT--TERS
  READ(nccont,*)
  READ(nccont,*)nrifmt
  READ(nccont,*)

! RESULTS INPUT FILE ID FLAG
  READ(nccont,*)
  READ(nccont,*)irflag

  CLOSE(nccont)

END IF
! CHECK FOR EXISTENCE

! =============================================================================

! READ THE RESULTS FILE
! =====================

! DUMP INPUT FILENAME
WRITE(pnflag,'(I4.4)')irflag
h5_fnreso = pnreso//pnflag//pnxdh5
lnreso = lpreso + 4 + lpxdh5

! FIRST DATA FROM LOWEST RANKED PROCESSOR
irproc = 0
nrprm1 = irproc

! -----------------------------------------------------------------------------

! INITIALISE PROPERTY LIST
CALL h5pcreate_f(h5p_file_access_f,id_plist,ierror)

! -----------------------------------------------------------------------------

! CHECK AND OPEN RESULTS FILE
CALL h5fopen_f(h5_fnreso,h5f_acc_rdonly_f,id_file, ierror,access_prp=id_plist)
IF(ierror/=0)THEN
  WRITE(6,*)'H5OPEN','error opening HDF5 results file'
  CALL h5close_f(ierror)
  STOP
END IF

! -----------------------------------------------------------------------------

! RE-INITIALISE PROPERTY LIST
CALL h5pclose_f(id_plist,ierror)
CALL h5pcreate_f(h5p_dataset_xfer_f,id_plist,ierror)

! =============================================================================

! LOOP OVER PROCESSORS
1000  CONTINUE

! -----------------------------------------------------------------------------

! READ DATASETS
! -------------

! FIRST ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
nhdims(1) = 1
nhofst(1) = irproc
nhofst(2) = 0
nhofst(3) = 0

! -----------------------------------------------------------------------------

! HEADER DATA: INTEGERS
nhdims(2) = 5
nhval1(1) = 5

dset_name = "/HDIN"
CALL h5screate_simple_f(2,nhdims,id_memspace,ierror)
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dread_f(id_dset,h5t_native_integer,ihdata,nhval1,ierror,  &
    file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)
CALL h5sclose_f(id_memspace,ierror)

nproc = ihdata(1)
nblevl = ihdata(2)
nlevl = ihdata(3)
ncell = ihdata(4)
nspec = ihdata(5)

! -----------------------------------------------------------------------------

! HEADER DATA: REALS
nhdims(2) = 8
nhval1(1) = 8

dset_name = "/HDRE"
CALL h5screate_simple_f(2,nhdims,id_memspace,ierror)
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dread_f(id_dset,h5t_native_double,rhdata,nhval1,ierror,  &
    file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)
CALL h5sclose_f(id_memspace,ierror)

xgphyr = rhdata(1)
ygphyr = rhdata(2)
zgphyr = rhdata(3)
hcsize(0) = rhdata(4)
etime = rhdata(5)
tstep = rhdata(6)
errold = rhdata(7)
errldr = rhdata(8)

! -----------------------------------------------------------------------------

! CELL LEVELS
nhdims(2) = ncell
nhval1(1) = ncell

dset_name = "/NLEV"
CALL h5screate_simple_f(2,nhdims,id_memspace,ierror)
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dread_f(id_dset,h5t_native_integer,nlevel,nhval1,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)
CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! DENSITY, INTERNAL ENERGY, TEMPERATURE, PRESSURE, LEVEL SET VARIABLE
nhdims(2) = ncell
nhval1(1) = ncell

CALL h5screate_simple_f(2,nhdims,id_memspace,ierror)

dset_name = "/DRUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dread_f(id_dset,h5t_native_double,drun,nhval1,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

dset_name = "/ERUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dread_f(id_dset,h5t_native_double,erun,nhval1,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

dset_name = "/TRUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dread_f(id_dset,h5t_native_double,trun,nhval1,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

dset_name = "/PRUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dread_f(id_dset,h5t_native_double,prun,nhval1,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

dset_name = "/SRUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dread_f(id_dset,h5t_native_double,srun,nhval1,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! CELL-CENTRE COORDINATES, VELOCITY VECTOR
nhofst(3) = 0
nhdims(2) = 3
nhdims(3) = ncell
nhval2(1) = 3
nhval2(2) = ncell

CALL h5screate_simple_f(3,nhdims,id_memspace,ierror)

dset_name = "/XYZC"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dread_f(id_dset,h5t_native_double,xyzc,nhval2,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

DO jcell = 1, ncell
  xcentr(jcell) = xyzc(1,jcell)
  ycentr(jcell) = xyzc(2,jcell)
  zcentr(jcell) = xyzc(3,jcell)
END DO

dset_name = "/URUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dread_f(id_dset,h5t_native_double,urun,nhval2,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! SPECIES MASS FRACTIONS
nhofst(3) = 0
nhdims(2) = nspec
nhdims(3) = ncell
nhval2(1) = nspec
nhval2(2) = ncell

CALL h5screate_simple_f(3,nhdims,id_memspace,ierror)

dset_name = "/YRUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dread_f(id_dset,h5t_native_double,yrun,nhval2,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

CALL h5sclose_f(id_memspace,ierror)

! =============================================================================

! CHECK FOR FIRST PASS
IF(irproc == 0)THEN

! -----------------------------------------------------------------------------

! ACTIONS ON FIRST PASS
! ---------------------

! NUMBER OF PROCESSORS
  nrproc = nproc
  nrprm1 = nrproc - 1

! CELL SIZES
  DO jlevl = 1,nlevl
    hcsize(jlevl) = half*hcsize(jlevl-1)
  END DO

! SPECIES STRINGS
  DO jspec = 1, nspec
    WRITE(pnspec,'(I2.2)')jspec
    specsc(jspec) = '         Scalars="Species'//pnspec//'"'
    specpc(jspec) = '      Scalars="Species'//pnspec//'"'
    specnm(jspec) = '           Name="Species'//pnspec//'"'
    specpm(jspec) = '        Name="Species'//pnspec//'"'
  END DO

! BUILD THE FILENAME FOR THE PARALLEL FILE
  fnpvue = pnpvue//pnflag//pnpvtu
  lnpvue = lppvue + 4 + lppvtu

! WRITE THE HEADER TO THE PARALLEL FILE
  OPEN(UNIT=ncpvue,FILE=fnpvue,STATUS='NEW',FORM='FORMATTED')
  WRITE(ncpvue,'(A)')'<VTKFile type="PUnstructuredGrid">'
  WRITE(ncpvue,'(A)')'  <PUnstructuredGrid GhostLevel="0">'

! WRITE THE FILE INFORMATION TO THE PARALLEL FILE
  WRITE(ncpvue,*)'   <PCellData'
  WRITE(ncpvue,*)'     Vectors="Velocity"'
  WRITE(ncpvue,*)'     Scalars="Density"'
!    WRITE(NCPVUE,*)'     Scalars="Energy"'
!    DO JSPEC = 1, NSPEC  Scalars="Energy"'
!      WRITE(NCPVUE,'(A)')SPECPC(JSPEC)gy"'
!    ENDDOTE(NCPVUE,'(A)')SPECPC(JSPEC)gy"'
  WRITE(ncpvue,*)'   >'
  WRITE(ncpvue,*)'     <PDataArray'
  WRITE(ncpvue,*)'       NumberOfComponents="3"'
  WRITE(ncpvue,*)'       type="Float32"'
  WRITE(ncpvue,*)'       Name="Velocity"'
  WRITE(ncpvue,*)'       format="ascii"'
  WRITE(ncpvue,*)'     >'
  WRITE(ncpvue,*)'     </PDataArray>'
  WRITE(ncpvue,*)'     <PDataArray'
  WRITE(ncpvue,*)'       type="Float32"'
  WRITE(ncpvue,*)'       Name="Density"'
  WRITE(ncpvue,*)'       format="ascii"'
  WRITE(ncpvue,*)'     >'
  WRITE(ncpvue,*)'     </PDataArray>'
  WRITE(ncpvue,*)'     <PDataArray'
  WRITE(ncpvue,*)'       type="Float32"'
  WRITE(ncpvue,*)'       Name="Energy"'
  WRITE(ncpvue,*)'       format="ascii"'
  WRITE(ncpvue,*)'     >'
  WRITE(ncpvue,*)'     </PDataArray>'
  WRITE(ncpvue,*)'     <PDataArray'
  WRITE(ncpvue,*)'       type="Float32"'
  WRITE(ncpvue,*)'       Name="Temperature"'
  WRITE(ncpvue,*)'       format="ascii"'
  WRITE(ncpvue,*)'     >'
  WRITE(ncpvue,*)'     </PDataArray>'
  WRITE(ncpvue,*)'     <PDataArray'
  WRITE(ncpvue,*)'       type="Float32"'
  WRITE(ncpvue,*)'       Name="Pressure"'
  WRITE(ncpvue,*)'       format="ascii"'
  WRITE(ncpvue,*)'     >'
  WRITE(ncpvue,*)'     </PDataArray>'
  DO jspec = 1, nspec
    WRITE(ncpvue,*)'     <PDataArray'
    WRITE(ncpvue,*)'       type="Float32"'
    WRITE(ncpvue,'(A)')specpm(jspec)
    WRITE(ncpvue,*)'       format="ascii"'
    WRITE(ncpvue,*)'     >'
    WRITE(ncpvue,*)'     </PDataArray>'
  END DO
  WRITE(ncpvue,*)'   </PCellData>'
  WRITE(ncpvue,*)'   <PPoints>'
  WRITE(ncpvue,*)'     <PDataArray NumberOfComponents="3"'
  WRITE(ncpvue,*)'                 type="Float32"'
  WRITE(ncpvue,*)'                 format="ascii"'
  WRITE(ncpvue,*)'     >'
  WRITE(ncpvue,*)'     </PDataArray>'
  WRITE(ncpvue,*)'   </PPoints>'

! -----------------------------------------------------------------------------

END IF
! FIRST PASS

! =============================================================================

! ACTIONS ON ALL PASSES
! ---------------------

! BUILD THE FILENAME FOR THE VIEW FILE
WRITE(pnproc,'(I6.6)')irproc
fnview = pnview//pnproc//pnflag//pnxvtu
lnview = lpview + 6 + 4 + lpxvtu

! WRITE THE FILENAME TO THE PARALLEL FILE
aline = '    <Piece Source="'//fnview(1:lnview)//'"/>'
WRITE(ncpvue,'(A)')aline

! POINT COORDINATES
jpoint = 0
jvert  = 0
DO jcell = 1, ncell

! CELL LEVEL AND HALF-SIZE
  jlevl = nlevel(jcell)
  halfcx = half*hcsize(jlevl)
  halfcy = halfcx
  halfcz = halfcx
! RSC 29-APR-2014 MULTID
  IF(zgphyr < celtol)THEN
    halfcz = half*hcsize(nblevl)
    IF(ygphyr < celtol)THEN
      halfcy = halfcz
    END IF
  END IF

! RUN THROUGH VERTICES
  DO kvert = 1,8

    jvert = jvert + 1
    icnect(jvert) = jpoint

!   COMPUTE POINT COORDINATES
    jpoint = jpoint + 1
    points(1,jpoint) = xcentr(jcell) + vsign(1,kvert)*halfcx
    points(2,jpoint) = ycentr(jcell) + vsign(2,kvert)*halfcy
    points(3,jpoint) = zcentr(jcell) + vsign(3,kvert)*halfcz

  END DO
! END OF VERTICES

END DO
! END OF CELLS
npoint = jpoint
nvert = jvert

! CONVERT TO PRIMITIVE VARIABLES
DO jcell = 1, ncell
  urun(1,jcell) = urun(1,jcell)/drun(jcell)
  urun(2,jcell) = urun(2,jcell)/drun(jcell)
  urun(3,jcell) = urun(3,jcell)/drun(jcell)
  erun(jcell) = erun(jcell)/drun(jcell)
  DO jspec = 1, nspec
    yrun(jspec,jcell) = yrun(jspec,jcell)/drun(jcell)
  END DO
END DO

! FILTER THE QUANTITIES
DO jcell = 1,ncell
  IF(ABS(urun(1,jcell)) < utol)urun(1,jcell) = zero
  IF(ABS(urun(2,jcell)) < utol)urun(2,jcell) = zero
  IF(ABS(urun(3,jcell)) < utol)urun(3,jcell) = zero
  IF(ABS(prun(jcell)) < ptol)prun(jcell) = zero
  DO jspec = 1, nspec
    IF(ABS(yrun(jspec,jcell)) < ytol)yrun(jspec,jcell) = zero
  END DO
END DO

! WRITE THE VIEW FILE
OPEN(UNIT=ncview,FILE=fnview,STATUS='NEW',FORM='FORMATTED')
WRITE(ncview,*)'<VTKFile type="UnstructuredGrid">'
WRITE(ncview,*)'  <UnstructuredGrid>'
WRITE(ncview,*)'    <Piece'
WRITE(ncview,*)'      NumberOfPoints="',npoint,'"'
WRITE(ncview,*)'      NumberOfCells="',ncell,'"'
WRITE(ncview,*)'    >'
WRITE(ncview,*)'      <CellData'
WRITE(ncview,*)'        Vectors="Velocity"'
WRITE(ncview,*)'        Scalars="Density"'
!  WRITE(NCVIEW,*)'        Scalars="Energy"'
!  DO JSPEC = 1, NSPEC     Scalars="Energy"'
!    WRITE(NCVIEW,'(A)')SPECSC(JSPEC)nergy"'
!  ENDDOTE(NCVIEW,'(A)')SPECSC(JSPEC)nergy"'
WRITE(ncview,*)'      >'
WRITE(ncview,*)'        <DataArray'
WRITE(ncview,*)'          NumberOfComponents="3"'
WRITE(ncview,*)'          type="Float32"'
WRITE(ncview,*)'          Name="Velocity"'
WRITE(ncview,*)'          format="ascii"'
WRITE(ncview,*)'        >'
WRITE(ncview,'(9(1PE12.4))')  &
    (urun(1,jcell),urun(2,jcell),urun(3,jcell),jcell = 1,ncell)
WRITE(ncview,*)'        </DataArray>'
WRITE(ncview,*)'        <DataArray'
WRITE(ncview,*)'          type="Float32"'
WRITE(ncview,*)'          Name="Density"'
WRITE(ncview,*)'          format="ascii"'
WRITE(ncview,*)'        >'
WRITE(ncview,'(9(1PE12.4))')(drun(jcell),jcell = 1,ncell)
WRITE(ncview,*)'        </DataArray>'
WRITE(ncview,*)'        <DataArray'
WRITE(ncview,*)'          type="Float32"'
WRITE(ncview,*)'          Name="Energy"'
WRITE(ncview,*)'          format="ascii"'
WRITE(ncview,*)'        >'
WRITE(ncview,'(9(1PE12.4))')(erun(jcell),jcell = 1,ncell)
WRITE(ncview,*)'        </DataArray>'
WRITE(ncview,*)'        <DataArray'
WRITE(ncview,*)'          type="Float32"'
WRITE(ncview,*)'          Name="Temperature"'
WRITE(ncview,*)'          format="ascii"'
WRITE(ncview,*)'        >'
WRITE(ncview,'(9(1PE12.4))')(trun(jcell),jcell = 1,ncell)
WRITE(ncview,*)'        </DataArray>'
WRITE(ncview,*)'        <DataArray'
WRITE(ncview,*)'          type="Float32"'
WRITE(ncview,*)'          Name="Pressure"'
WRITE(ncview,*)'          format="ascii"'
WRITE(ncview,*)'        >'
WRITE(ncview,'(9(1PE12.4))')(prun(jcell),jcell = 1,ncell)
WRITE(ncview,*)'        </DataArray>'
DO jspec = 1, nspec
  WRITE(ncview,*)'        <DataArray'
  WRITE(ncview,*)'          type="Float32"'
  WRITE(ncview,'(A)')specnm(jspec)
  WRITE(ncview,*)'          format="ascii"'
  WRITE(ncview,*)'        >'
  WRITE(ncview,'(9(1PE12.4))')(yrun(jspec,jcell),jcell = 1,ncell)
  WRITE(ncview,*)'        </DataArray>'
END DO
WRITE(ncview,*)'      </CellData>'
WRITE(ncview,*)'      <Points>'
WRITE(ncview,*)'        <DataArray NumberOfComponents="3"'
WRITE(ncview,*)'                   type="Float32"'
WRITE(ncview,*)'                   format="ascii"'
WRITE(ncview,*)'        >'
DO jpoint = 1, npoint
  WRITE(ncview,'(3(1PE12.4))')(points(jcomp,jpoint),jcomp=1,3)
END DO
WRITE(ncview,*)'        </DataArray>'
WRITE(ncview,*)'      </Points>'
WRITE(ncview,*)'      <Cells>'
WRITE(ncview,*)'        <DataArray type="Int32"'
WRITE(ncview,*)'                   Name="connectivity"'
WRITE(ncview,*)'                   format="ascii"'
WRITE(ncview,*)'        >'
WRITE(ncview,'(8I8)')(icnect(jvert),jvert=1,nvert)
WRITE(ncview,*)'        </DataArray>'
WRITE(ncview,*)'        <DataArray type="Int32"'
WRITE(ncview,*)'                   Name="offsets"'
WRITE(ncview,*)'                   format="ascii"'
WRITE(ncview,*)'        >'
WRITE(ncview,'(8I8)')(jcell*8,jcell=1,ncell)
WRITE(ncview,*)'        </DataArray>'
WRITE(ncview,*)'        <DataArray type="UInt8"'
WRITE(ncview,*)'                   Name="types"'
WRITE(ncview,*)'                   format="ascii"'
WRITE(ncview,*)'        >'
WRITE(ncview,'(42I3)')(ictype,jcell=1,ncell)
WRITE(ncview,*)'        </DataArray>'
WRITE(ncview,*)'      </Cells>'
WRITE(ncview,*)'    </Piece>'
WRITE(ncview,*)'  </UnstructuredGrid>'
WRITE(ncview,*)'</VTKFile>'

CLOSE(ncview)

! =============================================================================

! CHECK FOR LAST PASS
IF(irproc < nrprm1)THEN

! -----------------------------------------------------------------------------

  irproc = irproc + 1
  GO TO 1000

! -----------------------------------------------------------------------------

ELSE

! -----------------------------------------------------------------------------

!   ACTIONS ON LAST PASS
!   --------------------

! WRITE THE FOOTER TO THE PARALLEL FILE
  WRITE(ncpvue,'(A)')'  </PUnstructuredGrid>'
  WRITE(ncpvue,'(A)')'</VTKFile>'

  CLOSE(ncpvue)

! -----------------------------------------------------------------------------

END IF
! LAST PASS

! =============================================================================

! END OF LOOP 1000

! =============================================================================

! CLOSE DUMP FILE
CALL h5fclose_f(id_file,ierror)

! CLOSE PROPERTY LIST
CALL h5pclose_f(id_plist,ierror)

! =============================================================================

! CLOSE THE HDF5 LIBRARY
! ======================
CALL h5close_f(ierror)
IF(ierror/=0)THEN
  WRITE(6,*)'H5CLOS','error closing HDF5 library'
  STOP
END IF

! =============================================================================


STOP
END PROGRAM toview
