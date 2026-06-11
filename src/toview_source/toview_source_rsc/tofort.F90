PROGRAM tofort

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! TOFORT
! ======

! AUTHOR
! ------
! R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-AUG-2021:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POSTPROCESSES THE RESULTS
! FROM HDF5 FORMAT TO FORTRAN RESULTS FILE
! FOR INPUT TO TOVIEW

! FILES: RESULTS INPUT FILE     - NAME H5_FNRESO - HDF5 FORMAT
!        FORTRAN OUTPUT FILES   - UNIT NCRESO - NAMES FNRESO - UN/FORMATTED
!        CONTROL FILE (OPTIONAL)- UNIT NCCONT - NAME  FNCONT - FORMATTED

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use hdf5
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! MAX NO OF CELLS,LEVELS,COMPONENTS,SPECIES
INTEGER :: ncelmx,nlevmx,ncmpmx,nspcmx
PARAMETER(ncelmx = 1000000, nlevmx = 18, ncmpmx = 3, nspcmx = 18)

! FILENAME COMPONENTS
CHARACTER (LEN=8) :: pncont
CHARACTER (LEN=4) :: pnreso
CHARACTER (LEN=4) :: pnxdat,pnxres
CHARACTER (LEN=3) :: pnxdh5
PARAMETER(pncont = 'contview')
PARAMETER(pnreso = 'reso')
PARAMETER(pnxdat = '.dat', pnxres = '.res', pnxdh5 = '.h5')

INTEGER :: lpcont,lpreso,lpxdat,lpxres,lpxdh5
PARAMETER(lpcont = 8, lpreso = 4)
PARAMETER(lpxdat = 4, lpxres = 4, lpxdh5 = 3)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: yrun(nspcmx,ncelmx)
DOUBLE PRECISION :: xyzc(ncmpmx,ncelmx)
DOUBLE PRECISION :: urun(ncmpmx,ncelmx)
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

INTEGER :: nlevel(ncelmx)
INTEGER :: irproc,nrproc,nrprm1
INTEGER :: nproc,nblevl,nlevl,ncell,nspec
INTEGER :: jcell,jspec
INTEGER :: nccont,ncreso
INTEGER :: lncont,lnreso
INTEGER :: nrofmt,irflag

INTEGER(:: hid_t) id_space,id_dset,id_plist,id_file,id_memspace
INTEGER(:: hsize_t) nhdims(3)
INTEGER(:: hsize_t) nhval1(1)
INTEGER(:: hsize_t) nhval2(2)
INTEGER(:: hsize_t) nhofst(3)
INTEGER :: ihdata(5)
INTEGER :: ierror
CHARACTER (LEN=5) :: dset_name

CHARACTER (LEN=80) :: fncont,fnreso
CHARACTER (LEN=60) :: h5_fnreso
CHARACTER (LEN=6) :: pnproc
CHARACTER (LEN=4) :: pnflag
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

! =============================================================================

! BUILD THE FILENAME FOR THE CONTROL FILE
fncont = pncont//pnxdat
lncont = lpcont + lpxdat

! CONTROL PARAMETERS
! ------------------
nrofmt = 1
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
  READ(nccont,*)nrofmt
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

! -----------------------------------------------------------------------------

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

!   NUMBER OF PROCESSORS
!   TAKEN FROM FIRST DATASET IN HDF5 FILE
  nrproc = nproc
  nrprm1 = nrproc - 1

END IF
! FIRST PASS

! =============================================================================

! ACTIONS ON ALL PASSES
! ---------------------

! BUILD THE FILENAME FOR THE OUTPUT FILE
WRITE(pnproc,'(I6.6)')irproc
fnreso = pnreso//pnproc//pnflag//pnxres
lnreso = lpreso + 6 + 4 + lpxres

! RESULTS OUTPUT FORMAT
IF(nrofmt == 0)THEN

!   UNFORMATTED OUTPUT
  OPEN(UNIT=ncreso,FILE=fnreso,STATUS='NEW',FORM='UNFORMATTED')

  WRITE(ncreso)irproc,nproc
  WRITE(ncreso)xgphyr,ygphyr,zgphyr
  WRITE(ncreso)hcsize(0),nblevl,nlevl,ncell,nspec
  WRITE(ncreso)etime,tstep,errold,errldr
  WRITE(ncreso)(nlevel(jcell),jcell=1,ncell)
  WRITE(ncreso)(xcentr(jcell),jcell=1,ncell)
  WRITE(ncreso)(ycentr(jcell),jcell=1,ncell)
  WRITE(ncreso)(zcentr(jcell),jcell=1,ncell)
  WRITE(ncreso)(srun(jcell),jcell=1,ncell)
  WRITE(ncreso)(drun(jcell),jcell=1,ncell)
  WRITE(ncreso)(erun(jcell),jcell=1,ncell)
  WRITE(ncreso)(trun(jcell),jcell=1,ncell)
  WRITE(ncreso)(prun(jcell),jcell=1,ncell)
  WRITE(ncreso)(urun(1,jcell),jcell=1,ncell)
  WRITE(ncreso)(urun(2,jcell),jcell=1,ncell)
  WRITE(ncreso)(urun(3,jcell),jcell=1,ncell)
  DO jspec = 1,nspec
    WRITE(ncreso)(yrun(jspec,jcell),jcell=1,ncell)
  END DO

ELSE

!   FORMATTED OUTPUT
  OPEN(UNIT=ncreso,FILE=fnreso,STATUS='NEW',FORM='FORMATTED')

  WRITE(ncreso,*)irproc,nproc
  WRITE(ncreso,*)xgphyr,ygphyr,zgphyr
  WRITE(ncreso,*)hcsize(0),nblevl,nlevl,ncell,nspec
  WRITE(ncreso,*)etime,tstep,errold,errldr
  WRITE(ncreso,*)(nlevel(jcell),jcell=1,ncell)
  WRITE(ncreso,*)(xcentr(jcell),jcell=1,ncell)
  WRITE(ncreso,*)(ycentr(jcell),jcell=1,ncell)
  WRITE(ncreso,*)(zcentr(jcell),jcell=1,ncell)
  WRITE(ncreso,*)(srun(jcell),jcell=1,ncell)
  WRITE(ncreso,*)(drun(jcell),jcell=1,ncell)
  WRITE(ncreso,*)(erun(jcell),jcell=1,ncell)
  WRITE(ncreso,*)(trun(jcell),jcell=1,ncell)
  WRITE(ncreso,*)(prun(jcell),jcell=1,ncell)
  WRITE(ncreso,*)(urun(1,jcell),jcell=1,ncell)
  WRITE(ncreso,*)(urun(2,jcell),jcell=1,ncell)
  WRITE(ncreso,*)(urun(3,jcell),jcell=1,ncell)
  DO jspec = 1,nspec
    WRITE(ncreso,*)(yrun(jspec,jcell),jcell=1,ncell)
  END DO

END IF

CLOSE(ncreso)

! =============================================================================

! CHECK FOR LAST PASS
IF(irproc < nrprm1)THEN

  irproc = irproc + 1
  GO TO 1000

END IF
! CHECK FOR LAST PASS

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
END PROGRAM tofort
