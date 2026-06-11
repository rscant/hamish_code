module hdf5io

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-28  Time: 09:30:21

! *****************************************************************************

! HDF5IO
! ======

! AUTHOR
! ------
! R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 03-AUG-2021:  CREATED
!               BASED ON HDF5 IMPLEMENTATION IN SENGA2
!               BY JUDICAEL GRASSET, DARESBURY LABORATORY 2021

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! HANDLES PARALLEL I/O USING HDF5

! HDF5 DUMP FILE FORMAT

! CONSISTS OF 9 DATASETS: FIRST DIMENSION OF EACH IS EQUAL TO
! THE NUMBER OF MPI PROCESSES
! '/HDIN' 2D ARRAY (NPROC,5) NPROC,NBLEVL,NLEVL,NCELL,NSPEC
! '/HDRE' 2D ARRAY (NPROC,8) XGPHYR,YGPHYR,ZGPHYR; HCSIZE(0);
!                           ETIME,TSTEP,ERROLD,ERRLDR
! '/NLEV': 2D ARRAY (NPROC,NCELL)
! '/DRUN': 2D ARRAY (NPROC,NCELL)
! '/ERUN': 2D ARRAY (NPROC,NCELL)
! '/SRUN': 2D ARRAY (NPROC,NCELL)
! '/XYZC': 3D ARRAY (NPROC,3,NCELL)
! '/URUN': 3D ARRAY (NPROC,3,NCELL)
! '/YRUN': 3D ARRAY (NPROC,NSPEC,NCELL)

! HDF5 RESULTS FILE FORMAT

! CONSISTS OF 11 DATASETS: FIRST DIMENSION OF EACH IS EQUAL TO
! THE NUMBER OF MPI PROCESSES
! '/HDIN' 2D ARRAY (NPROC,5) NPROC,NBLEVL,NLEVL,NCELL,NSPEC
! '/HDRE' 2D ARRAY (NPROC,8) XGPHYR,YGPHYR,ZGPHYR; HCSIZE(0);
!                           ETIME,TSTEP,ERROLD,ERRLDR
! '/NLEV': 2D ARRAY (NPROC,NCELL)
! '/DRUN': 2D ARRAY (NPROC,NCELL)
! '/ERUN': 2D ARRAY (NPROC,NCELL)
! '/TRUN': 2D ARRAY (NPROC,NCELL)
! '/PRUN': 2D ARRAY (NPROC,NCELL)
! '/SRUN': 2D ARRAY (NPROC,NCELL)
! '/XYZC': 3D ARRAY (NPROC,3,NCELL)
! '/URUN': 3D ARRAY (NPROC,3,NCELL)
! '/YRUN': 3D ARRAY (NPROC,NSPEC,NCELL)

! SUBROUTINES ARE:
!   - CREATE_H5_DUMPFILE
!   - READ_H5_DUMPFILE
!   - WRITE_H5_DUMPFILE
!   - CREATE_H5_RESFILE
!   - WRITE_H5_RESFILE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use hdf5
use mpi
! -----------------------------------------------------------------------------


! PARAMETER
! =========
INTEGER :: h5_specified_chunk_size
PARAMETER(h5_specified_chunk_size = 16384)


! LOCAL DATA
! ==========
CHARACTER (LEN=60) :: h5_fndmpo(2)
CHARACTER (LEN=60) :: h5_fnreso


contains

! -----------------------------------------------------------------------------
! xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
! -----------------------------------------------------------------------------

SUBROUTINE hdf5_init()

! *****************************************************************************

! HDF_INIT
! ========

! AUTHOR
! ------
! R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 03-AUG-2021:  CREATED
!               BASED ON HDF5 IMPLEMENTATION IN SENGA2
!               BY JUDICAEL GRASSET, DARESBURY LABORATORY

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! INITIALISES PARALLEL I/O USING HDF5

! *****************************************************************************


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====
CALL h5open_f(ierror)
IF(ierror/=0) CALL erhand('H5OPEN','error opening HDF5 library.',4)

END SUBROUTINE

! -----------------------------------------------------------------------------
! xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
! -----------------------------------------------------------------------------

SUBROUTINE hdf5_close()

! *****************************************************************************

! HDF_CLOSE
! =========

! AUTHOR
! ------
! R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 03-AUG-2021:  CREATED
!               BASED ON HDF5 IMPLEMENTATION IN SENGA2
!               BY JUDICAEL GRASSET, DARESBURY LABORATORY

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! TERMINATES PARALLEL I/O USING HDF5

! *****************************************************************************


! LOCAL DATA
! ==========
INTEGER :: ierror


! BEGIN
! =====
CALL h5close_f(ierror)
IF(ierror/=0) CALL erhand('H5CLOS','error closing HDF5 library.',4)

END SUBROUTINE

! -----------------------------------------------------------------------------
! xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
! -----------------------------------------------------------------------------

SUBROUTINE create_h5_dumpfile()

! *****************************************************************************

! CREATE_H5_DUMPFILE
! ==================

! AUTHOR
! ------
! R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 03-AUG-2021:  CREATED
!               BASED ON HDF5 IMPLEMENTATION IN SENGA2
!               BY JUDICAEL GRASSET, DARESBURY LABORATORY

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CREATES DUMP FILES IN HDF5 FORMAT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
INCLUDE 'com_hamish.h'
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER(:: hid_t) id_dumpfile(2)
INTEGER(:: hid_t) id_space,id_dset,id_plist
INTEGER(:: hsize_t) nhdims(3)
INTEGER(:: hsize_t) nmdims(3)
INTEGER(:: hsize_t) nchscl(3),nchvec(3),nchspc(3)
INTEGER :: nlcell,ngcell,nchunk
INTEGER :: ierror,ic
CHARACTER (LEN=5) :: dset_name
LOGICAL :: fhdump


! BEGIN
! =====

! -----------------------------------------------------------------------------

! CREATE BOTH DUMP FILES
DO ic = 1,2
  
! -----------------------------------------------------------------------
  
! CHECK AND INITIALISE DUMP FILE
  INQUIRE(FILE=h5_fndmpo(ic),EXIST=fhdump)
  IF(.NOT.fhdump)THEN
    
!   ---------------------------------------------------------------------
    
!   INITIALISE PROPERTY LIST
    CALL h5pcreate_f(h5p_file_access_f,id_plist,ierror)
    CALL h5pset_fapl_mpio_f(id_plist,mpi_comm_world,mpi_info_null, ierror)
    
!   ---------------------------------------------------------------------
    
!   CREATE DUMP FILE
!   ----------------
    CALL h5fcreate_f(h5_fndmpo(ic),h5f_acc_trunc_f,  &
         id_dumpfile(ic),ierror,access_prp=id_plist)
    IF(ierror/=0) CALL erhand('H5CREA','error creating HDF5 dump file.',4)
    
!   ---------------------------------------------------------------------
    
!   CREATE DATASETS
!   ----------------
    
!   FIND GLOBAL MAX VALUE OF CELL COUNT
    nlcell = ncell
    CALL p_gmxi(nlcell,ngcell)
    
!   DATASET MAX SIZES
    nmdims(1) = h5s_unlimited_f
    nmdims(2) = h5s_unlimited_f
    nmdims(3) = h5s_unlimited_f
    
!   FIRST ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
    nhdims(1) = nproc
    
!   SET THE CHUNK SIZE
    nchunk = h5_specified_chunk_size
    
!   FIRST CHUNK ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
    nchscl(1) = 1
    nchvec(1) = 1
    nchspc(1) = 1
    
!   ---------------------------------------------------------------------
    
!   HEADER DATA: INTEGERS
    nhdims(2) = 5
    
    dset_name = "/HDIN"
    CALL h5screate_simple_f(2,nhdims,id_space,ierror)
    CALL h5dcreate_f(id_dumpfile(ic),dset_name,  &
         h5t_native_integer,id_space,id_dset,ierror)
    CALL h5dclose_f(id_dset,ierror)
    CALL h5sclose_f(id_space,ierror)
    
!   ---------------------------------------------------------------------
    
!   HEADER DATA: REALS
    nhdims(2) = 8
    
    dset_name = "/HDRE"
    CALL h5screate_simple_f(2,nhdims,id_space,ierror)
    CALL h5dcreate_f(id_dumpfile(ic),dset_name,  &
         h5t_native_double,id_space,id_dset,ierror)
    CALL h5dclose_f(id_dset,ierror)
    CALL h5sclose_f(id_space,ierror)
    
!   ---------------------------------------------------------------------
    
!   SET UP CHUNKING FOR SCALAR DATASETS
    nchscl(2) = nchunk
    CALL h5pclose_f(id_plist,ierror)
    CALL h5pcreate_f(h5p_dataset_create_f,id_plist,ierror)
    CALL h5pset_chunk_f(id_plist,2,nchscl,ierror)
    
!   ---------------------------------------------------------------------
    
!   CELL LEVELS
    nhdims(2) = ngcell
    
    dset_name = "/NLEV"
    CALL h5screate_simple_f(2,nhdims,id_space,ierror,nmdims)
    CALL h5dcreate_f(id_dumpfile(ic),dset_name,h5t_native_integer,  &
         id_space,id_dset,ierror,id_plist)
    CALL h5dclose_f(id_dset,ierror)
    CALL h5sclose_f(id_space,ierror)
    
!   ---------------------------------------------------------------------
    
!   DENSITY, INTERNAL ENERGY, LEVEL SET VARIABLE
    nhdims(2) = ngcell
    
    CALL h5screate_simple_f(2,nhdims,id_space,ierror,nmdims)
    
    dset_name = "/DRUN"
    CALL h5dcreate_f(id_dumpfile(ic),dset_name,h5t_native_double,  &
         id_space,id_dset,ierror,id_plist)
    CALL h5dclose_f(id_dset,ierror)
    
    dset_name = "/ERUN"
    CALL h5dcreate_f(id_dumpfile(ic),dset_name,h5t_native_double,  &
         id_space,id_dset,ierror,id_plist)
    CALL h5dclose_f(id_dset,ierror)
    
    dset_name = "/SRUN"
    CALL h5dcreate_f(id_dumpfile(ic),dset_name,h5t_native_double,  &
         id_space,id_dset,ierror,id_plist)
    CALL h5dclose_f(id_dset,ierror)
    
    CALL h5sclose_f(id_space,ierror)
    
!   ---------------------------------------------------------------------
    
!   SET UP CHUNKING FOR VECTOR DATASETS
    nchvec(2) = 1
    nchvec(3) = nchunk
    CALL h5pclose_f(id_plist,ierror)
    CALL h5pcreate_f(h5p_dataset_create_f,id_plist,ierror)
    CALL h5pset_chunk_f(id_plist,3,nchvec,ierror)
    
!   ---------------------------------------------------------------------
    
!   CELL-CENTRE COODINATES, VELOCITY VECTOR
    nhdims(2) = 3
    nhdims(3) = ngcell
    
    CALL h5screate_simple_f(3,nhdims,id_space,ierror,nmdims)
    
    dset_name = "/XYZC"
    CALL h5dcreate_f(id_dumpfile(ic),dset_name,h5t_native_double,  &
         id_space,id_dset,ierror,id_plist)
    CALL h5dclose_f(id_dset,ierror)
    
    dset_name = "/URUN"
    CALL h5dcreate_f(id_dumpfile(ic),dset_name,h5t_native_double,  &
         id_space,id_dset,ierror,id_plist)
    CALL h5dclose_f(id_dset,ierror)
    
    CALL h5sclose_f(id_space,ierror)
    
!   ---------------------------------------------------------------------
    
!   SET UP CHUNKING FOR SPECIES DATASET
    nchspc(2) = 1
    nchspc(3) = nchunk
    CALL h5pclose_f(id_plist,ierror)
    CALL h5pcreate_f(h5p_dataset_create_f,id_plist,ierror)
    CALL h5pset_chunk_f(id_plist,3,nchspc,ierror)
    
!   ---------------------------------------------------------------------
    
!   SPECIES MASS FRACTIONS
    nhdims(2) = nspec
    nhdims(3) = ngcell
    
    dset_name = "/YRUN"
    CALL h5screate_simple_f(3,nhdims,id_space,ierror,nmdims)
    CALL h5dcreate_f(id_dumpfile(ic),dset_name,h5t_native_double,  &
         id_space,id_dset,ierror,id_plist)
    CALL h5dclose_f(id_dset,ierror)
    CALL h5sclose_f(id_space,ierror)
    
!   ---------------------------------------------------------------------
    
!   CLOSE DUMP FILE
    CALL h5fclose_f(id_dumpfile(ic),ierror)
    
!   ---------------------------------------------------------------------
    
!   CLOSE PROPERTY LIST
    CALL h5pclose_f(id_plist,ierror)
    
!   ---------------------------------------------------------------------
    
  END IF
! CHECK AND INITIALISE DUMP FILE
  
! -----------------------------------------------------------------------
  
END DO
! BOTH DUMP FILES

! -----------------------------------------------------------------------------

END SUBROUTINE

! -----------------------------------------------------------------------------
! xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
! -----------------------------------------------------------------------------

SUBROUTINE read_h5_dumpfile()

! *****************************************************************************

! READ_H5_DUMPFILE
! ================

! AUTHOR
! ------
! R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 03-AUG-2021:  CREATED
!               BASED ON HDF5 IMPLEMENTATION IN SENGA2
!               BY JUDICAEL GRASSET, DARESBURY LABORATORY

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! READS DUMP FILE IN HDF5 FORMAT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
INCLUDE 'com_hamish.h'
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xyzc(ncmpmx,nsizmx)
DOUBLE PRECISION :: rhdata(8)
INTEGER(:: hid_t) id_space,id_dset,id_plist,id_file,id_memspace
INTEGER(:: hsize_t) nhdims(3)
INTEGER(:: hsize_t) nhval1(1)
INTEGER(:: hsize_t) nhval2(2)
INTEGER(:: hsize_t) nhofst(3)
INTEGER :: ihdata(5)
INTEGER :: jcell
INTEGER :: ierror
CHARACTER (LEN=5) :: dset_name


! BEGIN
! =====

! -----------------------------------------------------------------------------

! INITIALISE PROPERTY LIST
CALL h5pcreate_f(h5p_file_access_f,id_plist,ierror)
CALL h5pset_fapl_mpio_f(id_plist,mpi_comm_world,mpi_info_null, ierror)

! -----------------------------------------------------------------------------

! CHECK AND OPEN DUMP FILE
CALL h5fopen_f(h5_fndmpo(1),h5f_acc_rdonly_f,id_file,  &
    ierror,access_prp=id_plist)
IF(ierror/=0) CALL erhand('H5READ','error opening HDF5 dump file.',4)

! -----------------------------------------------------------------------------

! RE-INITIALISE PROPERTY LIST
CALL h5pclose_f(id_plist,ierror)
CALL h5pcreate_f(h5p_dataset_xfer_f,id_plist,ierror)
CALL h5pset_dxpl_mpio_f(id_plist,h5fd_mpio_collective_f,ierror)

! -----------------------------------------------------------------------------

! READ DATASETS
! -------------

! FIRST ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
nhdims(1) = 1
nhofst(1) = iproc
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

! DENSITY, INTERNAL ENERGY, LEVEL SET VARIABLE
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

! -----------------------------------------------------------------------------

! CLOSE DUMP FILE
CALL h5fclose_f(id_file,ierror)

! CLOSE PROPERTY LIST
CALL h5pclose_f(id_plist,ierror)

! -----------------------------------------------------------------------------

END SUBROUTINE

! -----------------------------------------------------------------------------
! xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
! -----------------------------------------------------------------------------

SUBROUTINE write_h5_dumpfile()

! *****************************************************************************

! WRITE_H5_DUMPFILE
! =================

! AUTHOR
! ------
! R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 03-AUG-2021:  CREATED
!               BASED ON HDF5 IMPLEMENTATION IN SENGA2
!               BY JUDICAEL GRASSET, DARESBURY LABORATORY

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! WRITES DUMP FILE IN HDF5 FORMAT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
INCLUDE 'com_hamish.h'
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xyzc(ncmpmx,nsizmx)
DOUBLE PRECISION :: rhdata(8)
INTEGER(:: hid_t) id_space,id_dset,id_plist,id_file,id_memspace
INTEGER(:: hsize_t) nhdims(3)
INTEGER(:: hsize_t) nxdims(3)
INTEGER(:: hsize_t) nhval1(1)
INTEGER(:: hsize_t) nhval2(2)
INTEGER(:: hsize_t) nhofst(3)
INTEGER :: ihdata(5)
INTEGER :: nlcell,ngcell,jcell
INTEGER :: ierror
CHARACTER (LEN=5) :: dset_name


! BEGIN
! =====

! -----------------------------------------------------------------------------

! INITIALISE PROPERTY LIST
CALL h5pcreate_f(h5p_file_access_f,id_plist,ierror)
CALL h5pset_fapl_mpio_f(id_plist,mpi_comm_world,mpi_info_null, ierror)

! -----------------------------------------------------------------------------

! CHECK AND OPEN DUMP FILE
CALL h5fopen_f(h5_fndmpo(idflag+1),h5f_acc_rdwr_f,id_file,  &
     ierror,access_prp=id_plist)
IF(ierror/=0) CALL erhand('H5RITE','error opening HDF5 dump file.',4)

! -----------------------------------------------------------------------------

! RE-INITIALISE PROPERTY LIST
CALL h5pclose_f(id_plist,ierror)
CALL h5pcreate_f(h5p_dataset_xfer_f,id_plist,ierror)
CALL h5pset_dxpl_mpio_f(id_plist,h5fd_mpio_collective_f,ierror)

! -----------------------------------------------------------------------------

! WRITE DATASETS
! --------------

! FIND GLOBAL MAX VALUE OF CELL COUNT
nlcell = ncell
CALL p_gmxi(nlcell,ngcell)

! FIRST ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
nhdims(1) = 1
nxdims(1) = nproc
nhofst(1) = iproc
nhofst(2) = 0
nhofst(3) = 0

! -----------------------------------------------------------------------------

! HEADER DATA: INTEGERS
nhdims(2) = 5
nhval1(1) = 5

dset_name = "/HDIN"

ihdata(1) = nproc
ihdata(2) = nblevl
ihdata(3) = nlevl
ihdata(4) = ncell
ihdata(5) = nspec

CALL h5screate_simple_f(2,nhdims,id_memspace,ierror)
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_integer,ihdata,nhval1,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)
CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! HEADER DATA: REALS
nhdims(2) = 8
nhval1(1) = 8

dset_name = "/HDRE"

rhdata(1) = xgphyr
rhdata(2) = ygphyr
rhdata(3) = zgphyr
rhdata(4) = hcsize(0)
rhdata(5) = etime
rhdata(6) = tstep
rhdata(7) = errold
rhdata(8) = errldr

CALL h5screate_simple_f(2,nhdims,id_memspace,ierror)
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,rhdata,nhval1,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)
CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! CELL LEVELS
nhdims(2) = ngcell
nxdims(2) = ngcell
nhval1(1) = ncell

dset_name = "/NLEV"
CALL h5screate_simple_f(2,nhdims,id_memspace,ierror)
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_integer,nlevel,nhval1,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)
CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! DENSITY, INTERNAL ENERGY, LEVEL SET VARIABLE
nhdims(2) = ngcell
nxdims(2) = ngcell
nhval1(1) = ncell

CALL h5screate_simple_f(2,nhdims,id_memspace,ierror)

dset_name = "/DRUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,drun,nhval1,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

dset_name = "/ERUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,erun,nhval1,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

dset_name = "/SRUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,srun,nhval1,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! CELL-CENTRE COORDINATES, VELOCITY VECTOR
nhdims(2) = 3
nhdims(3) = ngcell
nxdims(2) = 3
nxdims(3) = ngcell
nhval2(1) = 3
nhval2(2) = ncell

CALL h5screate_simple_f(3,nhdims,id_memspace,ierror)

dset_name = "/XYZC"

DO jcell = 1, ncell
  xyzc(1,jcell) = xcentr(jcell)
  xyzc(2,jcell) = ycentr(jcell)
  xyzc(3,jcell) = zcentr(jcell)
END DO

CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,xyzc,nhval2,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

dset_name = "/URUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,urun,nhval2,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! SPECIES MASS FRACTIONS
nhdims(2) = nspec
nhdims(3) = ngcell
nxdims(2) = nspec
nxdims(3) = ngcell
nhval2(1) = nspec
nhval2(2) = ncell

dset_name = "/YRUN"
CALL h5screate_simple_f(3,nhdims,id_memspace,ierror)
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,yrun,nhval2,ierror,  &
     file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)
CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! CLOSE DUMP FILE
CALL h5fclose_f(id_file,ierror)

! CLOSE PROPERTY LIST
CALL h5pclose_f(id_plist,ierror)

! -----------------------------------------------------------------------------

END SUBROUTINE

! -----------------------------------------------------------------------------
! xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
! -----------------------------------------------------------------------------

SUBROUTINE create_h5_resfile()

! *****************************************************************************

! CREATE_H5_RESFILE
! =================

! AUTHOR
! ------
! R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 27-AUG-2021:  CREATED
!               BASED ON HDF5 IMPLEMENTATION IN SENGA2
!               BY JUDICAEL GRASSET, DARESBURY LABORATORY

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CREATES A RESULTS FILE IN HDF5 FORMAT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
INCLUDE 'com_hamish.h'
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER(:: hid_t) id_resfile
INTEGER(:: hid_t) id_space,id_dset,id_plist
INTEGER(:: hsize_t) nhdims(3)
INTEGER(:: hsize_t) nmdims(3)
INTEGER(:: hsize_t) nchscl(3),nchvec(3),nchspc(3)
INTEGER :: nlcell,ngcell,nchunk
INTEGER :: ierror
CHARACTER (LEN=5) :: dset_name
LOGICAL :: fhreso


! BEGIN
! =====

! -----------------------------------------------------------------------------

! CHECK AND INITIALISE RESULTS FILE
INQUIRE(FILE=h5_fnreso,EXIST=fhreso)
IF(.NOT.fhreso)THEN
  
! INITIALISE PROPERTY LIST
  CALL h5pcreate_f(h5p_file_access_f,id_plist,ierror)
  CALL h5pset_fapl_mpio_f(id_plist,mpi_comm_world,mpi_info_null, ierror)
  
! -----------------------------------------------------------------------
  
! CREATE RESULTS FILE
! -------------------
  CALL h5fcreate_f(h5_fnreso,h5f_acc_trunc_f,  &
       id_resfile,ierror,access_prp=id_plist)
  IF(ierror/=0) CALL erhand('H5CRER','error creating HDF5 results file.',4)
  
! ----------------------------------------------------------------------
  
! CREATE DATASETS
! ----------------
  
! SET THE CHUNK SIZE
  nchunk = h5_specified_chunk_size
  
! FIND GLOBAL MAX VALUE OF CELL COUNT
  nlcell = ncell
  CALL p_gmxi(nlcell,ngcell)
  
! DATASET MAX SIZES
  nmdims(1) = h5s_unlimited_f
  nmdims(2) = h5s_unlimited_f
  nmdims(3) = h5s_unlimited_f
  
! FIRST ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
  nhdims(1) = nproc
  
! FIRST CHUNK ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
  nchscl(1) = 1
  nchvec(1) = 1
  nchspc(1) = 1
  
! -----------------------------------------------------------------------
  
! HEADER DATA: INTEGERS
  nhdims(2) = 5
  
  dset_name = "/HDIN"
  CALL h5screate_simple_f(2,nhdims,id_space,ierror)
  CALL h5dcreate_f(id_resfile,dset_name,  &
       h5t_native_integer,id_space,id_dset,ierror)
  CALL h5dclose_f(id_dset,ierror)
  CALL h5sclose_f(id_space,ierror)
  
! -----------------------------------------------------------------------
  
! HEADER DATA: REALS
  nhdims(2) = 8
  
  dset_name = "/HDRE"
  CALL h5screate_simple_f(2,nhdims,id_space,ierror)
  CALL h5dcreate_f(id_resfile,dset_name,  &
       h5t_native_double,id_space,id_dset,ierror)
  CALL h5dclose_f(id_dset,ierror)
  CALL h5sclose_f(id_space,ierror)
  
! -----------------------------------------------------------------------
  
! SET UP CHUNKING FOR SCALAR DATASETS
  nchscl(2) = nchunk
  CALL h5pclose_f(id_plist,ierror)
  CALL h5pcreate_f(h5p_dataset_create_f,id_plist,ierror)
  CALL h5pset_chunk_f(id_plist,2,nchscl,ierror)
  
! -----------------------------------------------------------------------
  
! CELL LEVELS
  nhdims(2) = ngcell
  
  dset_name = "/NLEV"
  CALL h5screate_simple_f(2,nhdims,id_space,ierror,nmdims)
  CALL h5dcreate_f(id_resfile,dset_name,h5t_native_integer,  &
       id_space,id_dset,ierror,id_plist)
  CALL h5dclose_f(id_dset,ierror)
  CALL h5sclose_f(id_space,ierror)
  
! -----------------------------------------------------------------------
  
! DENSITY, INTERNAL ENERGY, LEVEL SET VARIABLE
  nhdims(2) = ngcell
  
  CALL h5screate_simple_f(2,nhdims,id_space,ierror,nmdims)
  
  dset_name = "/DRUN"
  CALL h5dcreate_f(id_resfile,dset_name,h5t_native_double,  &
       id_space,id_dset,ierror,id_plist)
  CALL h5dclose_f(id_dset,ierror)
  
  dset_name = "/ERUN"
  CALL h5dcreate_f(id_resfile,dset_name,h5t_native_double,  &
       id_space,id_dset,ierror,id_plist)
  CALL h5dclose_f(id_dset,ierror)
  
  dset_name = "/TRUN"
  CALL h5dcreate_f(id_resfile,dset_name,h5t_native_double,  &
       id_space,id_dset,ierror,id_plist)
  CALL h5dclose_f(id_dset,ierror)
  
  dset_name = "/PRUN"
  CALL h5dcreate_f(id_resfile,dset_name,h5t_native_double,  &
       id_space,id_dset,ierror,id_plist)
  CALL h5dclose_f(id_dset,ierror)
  
  dset_name = "/SRUN"
  CALL h5dcreate_f(id_resfile,dset_name,h5t_native_double,  &
       id_space,id_dset,ierror,id_plist)
  CALL h5dclose_f(id_dset,ierror)
  
  CALL h5sclose_f(id_space,ierror)
  
! -----------------------------------------------------------------------
  
! SET UP CHUNKING FOR VECTOR DATASETS
  nchvec(2) = 1
  nchvec(3) = nchunk
  CALL h5pclose_f(id_plist,ierror)
  CALL h5pcreate_f(h5p_dataset_create_f,id_plist,ierror)
  CALL h5pset_chunk_f(id_plist,3,nchvec,ierror)
  
! -----------------------------------------------------------------------
  
! CELL-CENTRE COODINATES, VELOCITY VECTOR
  nhdims(2) = 3
  nhdims(3) = ngcell
  
  CALL h5screate_simple_f(3,nhdims,id_space,ierror,nmdims)
  
  dset_name = "/XYZC"
  CALL h5dcreate_f(id_resfile,dset_name,h5t_native_double,  &
      id_space,id_dset,ierror,id_plist)
  CALL h5dclose_f(id_dset,ierror)
  
  dset_name = "/URUN"
  CALL h5dcreate_f(id_resfile,dset_name,h5t_native_double,  &
      id_space,id_dset,ierror,id_plist)
  CALL h5dclose_f(id_dset,ierror)
  
  CALL h5sclose_f(id_space,ierror)
  
! -----------------------------------------------------------------------
  
! SET UP CHUNKING FOR SPECIES DATASET
  nchspc(2) = 1
  nchspc(3) = nchunk
  CALL h5pclose_f(id_plist,ierror)
  CALL h5pcreate_f(h5p_dataset_create_f,id_plist,ierror)
  CALL h5pset_chunk_f(id_plist,3,nchspc,ierror)
  
! -----------------------------------------------------------------------
  
! SPECIES MASS FRACTIONS
  nhdims(2) = nspec
  nhdims(3) = ngcell
  
  dset_name = "/YRUN"
  CALL h5screate_simple_f(3,nhdims,id_space,ierror,nmdims)
  CALL h5dcreate_f(id_resfile,dset_name,h5t_native_double,  &
      id_space,id_dset,ierror,id_plist)
  CALL h5dclose_f(id_dset,ierror)
  CALL h5sclose_f(id_space,ierror)
  
! -----------------------------------------------------------------------
  
! CLOSE RESULTS FILE
  CALL h5fclose_f(id_resfile,ierror)
  
! -----------------------------------------------------------------------
  
! CLOSE PROPERTY LIST
  CALL h5pclose_f(id_plist,ierror)
  
! -----------------------------------------------------------------------
  
END IF
! CHECK AND INITIALISE DUMP FILE

! -----------------------------------------------------------------------------

END SUBROUTINE

! -----------------------------------------------------------------------------
! xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
! -----------------------------------------------------------------------------

SUBROUTINE write_h5_resfile(tout,pout)

! *****************************************************************************

! WRITE_H5_RESFILE
! ================

! AUTHOR
! ------
! R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 27-AUG-2021:  CREATED
!               BASED ON HDF5 IMPLEMENTATION IN SENGA2
!               BY JUDICAEL GRASSET, DARESBURY LABORATORY

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! WRITES A RESULTS FILE IN HDF5 FORMAT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
INCLUDE 'com_hamish.h'
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
DOUBLE PRECISION :: tout(nsizmx),pout(nsizmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xyzc(ncmpmx,nsizmx)
DOUBLE PRECISION :: rhdata(8)
INTEGER(:: hid_t) id_space,id_dset,id_plist,id_file,id_memspace
INTEGER(:: hsize_t) nhdims(3)
INTEGER(:: hsize_t) nxdims(3)
INTEGER(:: hsize_t) nhval1(1)
INTEGER(:: hsize_t) nhval2(2)
INTEGER(:: hsize_t) nhofst(3)
INTEGER :: ihdata(5)
INTEGER :: nlcell,ngcell,jcell
INTEGER :: ierror
CHARACTER (LEN=5) :: dset_name


! BEGIN
! =====

! -----------------------------------------------------------------------------

! INITIALISE PROPERTY LIST
CALL h5pcreate_f(h5p_file_access_f,id_plist,ierror)
CALL h5pset_fapl_mpio_f(id_plist,mpi_comm_world,mpi_info_null, ierror)

! -----------------------------------------------------------------------------

! CHECK AND OPEN RESULTS FILE
CALL h5fopen_f(h5_fnreso,h5f_acc_rdwr_f,id_file, ierror,access_prp=id_plist)
IF(ierror/=0) CALL erhand('H5RITR','error opening HDF5 results file.',4)

! -----------------------------------------------------------------------------

! RE-INITIALISE PROPERTY LIST
CALL h5pclose_f(id_plist,ierror)
CALL h5pcreate_f(h5p_dataset_xfer_f,id_plist,ierror)
CALL h5pset_dxpl_mpio_f(id_plist,h5fd_mpio_collective_f,ierror)

! -----------------------------------------------------------------------------

! WRITE DATASETS
! --------------

! FIND GLOBAL MAX VALUE OF CELL COUNT
nlcell = ncell
CALL p_gmxi(nlcell,ngcell)

! FIRST ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
nhdims(1) = 1
nxdims(1) = nproc
nhofst(1) = iproc
nhofst(2) = 0
nhofst(3) = 0

! -----------------------------------------------------------------------------

! HEADER DATA: INTEGERS
nhdims(2) = 5
nhval1(1) = 5

dset_name = "/HDIN"

ihdata(1) = nproc
ihdata(2) = nblevl
ihdata(3) = nlevl
ihdata(4) = ncell
ihdata(5) = nspec

CALL h5screate_simple_f(2,nhdims,id_memspace,ierror)
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_integer,ihdata,nhval1,ierror,  &
    file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)
CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! HEADER DATA: REALS
nhdims(2) = 8
nhval1(1) = 8

dset_name = "/HDRE"

rhdata(1) = xgphyr
rhdata(2) = ygphyr
rhdata(3) = zgphyr
rhdata(4) = hcsize(0)
rhdata(5) = etime
rhdata(6) = tstep
rhdata(7) = errold
rhdata(8) = errldr

CALL h5screate_simple_f(2,nhdims,id_memspace,ierror)
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,rhdata,nhval1,ierror,  &
    file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)
CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! CELL LEVELS
nhdims(2) = ngcell
nxdims(2) = ngcell
nhval1(1) = ncell

dset_name = "/NLEV"
CALL h5screate_simple_f(2,nhdims,id_memspace,ierror)
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_integer,nlevel,nhval1,ierror,  &
    file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)
CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! DENSITY, INTERNAL ENERGY, LEVEL SET VARIABLE
nhdims(2) = ngcell
nxdims(2) = ngcell
nhval1(1) = ncell

CALL h5screate_simple_f(2,nhdims,id_memspace,ierror)

dset_name = "/DRUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,drun,nhval1,ierror,  &
    file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

dset_name = "/ERUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,erun,nhval1,ierror,  &
    file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

dset_name = "/TRUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,tout,nhval1,ierror,  &
    file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

dset_name = "/PRUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,pout,nhval1,ierror,  &
    file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

dset_name = "/SRUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,srun,nhval1,ierror,  &
    file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! CELL-CENTRE COORDINATES, VELOCITY VECTOR
nhdims(2) = 3
nhdims(3) = ngcell
nxdims(2) = 3
nxdims(3) = ngcell
nhval2(1) = 3
nhval2(2) = ncell

CALL h5screate_simple_f(3,nhdims,id_memspace,ierror)

dset_name = "/XYZC"

DO jcell = 1, ncell
  xyzc(1,jcell) = xcentr(jcell)
  xyzc(2,jcell) = ycentr(jcell)
  xyzc(3,jcell) = zcentr(jcell)
END DO

CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,xyzc,nhval2,ierror,  &
    file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

dset_name = "/URUN"
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,urun,nhval2,ierror,  &
    file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)

CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! SPECIES MASS FRACTIONS
nhdims(2) = nspec
nhdims(3) = ngcell
nxdims(2) = nspec
nxdims(3) = ngcell
nhval2(1) = nspec
nhval2(2) = ncell

dset_name = "/YRUN"
CALL h5screate_simple_f(3,nhdims,id_memspace,ierror)
CALL h5dopen_f(id_file,dset_name,id_dset,ierror)
CALL h5dset_extent_f(id_dset,nxdims,ierror)
CALL h5dget_space_f(id_dset,id_space,ierror)
CALL h5sselect_hyperslab_f(id_space,h5s_select_set_f,nhofst, nhdims,ierror)
CALL h5dwrite_f(id_dset,h5t_native_double,yrun,nhval2,ierror,  &
    file_space_id=id_space,mem_space_id=id_memspace, xfer_prp=id_plist)
CALL h5sclose_f(id_space,ierror)
CALL h5dclose_f(id_dset,ierror)
CALL h5sclose_f(id_memspace,ierror)

! -----------------------------------------------------------------------------

! CLOSE DUMP FILE
CALL h5fclose_f(id_file,ierror)

! CLOSE PROPERTY LIST
CALL h5pclose_f(id_plist,ierror)

! -----------------------------------------------------------------------------

END SUBROUTINE

! -----------------------------------------------------------------------------
! xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
! -----------------------------------------------------------------------------

END module hdf5io
