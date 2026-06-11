PROGRAM dmpfix

! *****************************************************************************

! DMPFIX
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 04-NOV-2025:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CONVERTS DUMP FILE DATA

! *****************************************************************************


! PARAMETERS
! ==========
INTEGER :: ncdmpi,ncdmpo
PARAMETER(ncdmpi = 1, ncdmpo = 7)
INTEGER :: nsizmx,ncmpmx,nspcmx,nlevmx
PARAMETER(nsizmx = 1000000, ncmpmx = 3, nspcmx = 68, nlevmx = 19)
CHARACTER*11 fndmpi,fndmpo
PARAMETER(fndmpi = 'dumpold.dat', fndmpo='dumpnew.dat')


! LOCAL DATA
! ==========
DOUBLE PRECISION :: yrun(nspcmx,nsizmx)
DOUBLE PRECISION :: urun(ncmpmx,nsizmx)
DOUBLE PRECISION :: srun(nsizmx)
DOUBLE PRECISION :: hcsize(0:nlevmx)
DOUBLE PRECISION :: xgphyr,ygphyr,zgphyr
DOUBLE PRECISION :: etime,tstep,errold,errldr
INTEGER :: nlevel(nsizmx)
INTEGER :: irproc,nrproc
INTEGER :: nblevl,nlevl,ncell,nspec
INTEGER :: igtime,intime
INTEGER :: jcell,jspec


! BEGIN
! =====

! =============================================================================

! READ AND CONVERT THE DUMP FILE DATA
! ===================================

! =============================================================================

! OPEN THE DUMP INPUT FILE
OPEN(UNIT=ncdmpi,FILE=fndmpi,STATUS='OLD',FORM='FORMATTED')

! OPEN THE DUMP OUTPUT FILE
OPEN(UNIT=ncdmpo,FILE=fndmpo,STATUS='UNKNOWN',FORM='FORMATTED')

! =============================================================================
!
!! UNFORMATTED DUMP INPUT
!  READ(ncdmpi)irproc,nrproc
!  READ(ncdmpi)xgphyr,ygphyr,zgphyr
!  READ(ncdmpi)hcsize(0),nblevl,nlevl,ncell,nspec
!  READ(ncdmpi)etime,tstep,errold,errldr,igtime,intime
!
!  READ(ncdmpi)(nlevel(jcell),jcell=1,ncell)
!  READ(ncdmpi)(xyzcen(1,jcell),jcell=1,ncell)
!  READ(ncdmpi)(xyzcen(2,jcell),jcell=1,ncell)
!  READ(ncdmpi)(xyzcen(3,jcell),jcell=1,ncell)
!
!  READ(ncdmpi)(srun(jcell),jcell=1,ncell)
!  READ(ncdmpi)(drun(jcell),jcell=1,ncell)
!  READ(ncdmpi)(erun(jcell),jcell=1,ncell)
!  READ(ncdmpi)(urun(1,jcell),jcell=1,ncell)
!  READ(ncdmpi)(urun(2,jcell),jcell=1,ncell)
!  READ(ncdmpi)(urun(3,jcell),jcell=1,ncell)
!  DO jspec = 1,nspec
!    READ(ncdmpi)(yrun(jspec,jcell),jcell=1,ncell)
!  END DO
!
!! =============================================================================

! FORMATTED DUMP INPUT
  READ(ncdmpi,*)irproc,nrproc
  WRITE(ncdmpo,*)irproc,nrproc
  READ(ncdmpi,*)xgphyr,ygphyr,zgphyr
  WRITE(ncdmpo,*)xgphyr,ygphyr,zgphyr
  READ(ncdmpi,*)hcsize(0),nblevl,nlevl,ncell,nspec
  WRITE(ncdmpo,*)hcsize(0),nblevl,nlevl,ncell,nspec
  READ(ncdmpi,*)etime,tstep,errold,errldr
  igtime = 0
  intime = 0
  WRITE(ncdmpo,*)etime,tstep,errold,errldr,igtime,intime

  READ(ncdmpi,*)(nlevel(jcell),jcell=1,ncell)
  WRITE(ncdmpo,*)(nlevel(jcell),jcell=1,ncell)
  READ(ncdmpi,*)(urun(1,jcell),jcell=1,ncell)
  WRITE(ncdmpo,*)(urun(1,jcell),jcell=1,ncell)
  READ(ncdmpi,*)(urun(2,jcell),jcell=1,ncell)
  WRITE(ncdmpo,*)(urun(2,jcell),jcell=1,ncell)
  READ(ncdmpi,*)(urun(3,jcell),jcell=1,ncell)
  WRITE(ncdmpo,*)(urun(3,jcell),jcell=1,ncell)

  READ(ncdmpi,*)(srun(jcell),jcell=1,ncell)
  WRITE(ncdmpo,*)(srun(jcell),jcell=1,ncell)
  READ(ncdmpi,*)(srun(jcell),jcell=1,ncell)
  WRITE(ncdmpo,*)(srun(jcell),jcell=1,ncell)
  READ(ncdmpi,*)(srun(jcell),jcell=1,ncell)
  WRITE(ncdmpo,*)(srun(jcell),jcell=1,ncell)
  READ(ncdmpi,*)(urun(1,jcell),jcell=1,ncell)
  WRITE(ncdmpo,*)(urun(1,jcell),jcell=1,ncell)
  READ(ncdmpi,*)(urun(2,jcell),jcell=1,ncell)
  WRITE(ncdmpo,*)(urun(2,jcell),jcell=1,ncell)
  READ(ncdmpi,*)(urun(3,jcell),jcell=1,ncell)
  WRITE(ncdmpo,*)(urun(3,jcell),jcell=1,ncell)
  DO jspec = 1,nspec
    READ(ncdmpi,*)(yrun(jspec,jcell),jcell=1,ncell)
    WRITE(ncdmpo,*)(yrun(jspec,jcell),jcell=1,ncell)
  END DO

! =============================================================================

! CLOSE THE DUMP INPUT FILE
CLOSE(ncdmpi)

! CLOSE THE DUMP OUTPUT FILE
CLOSE(ncdmpo)

! =============================================================================

STOP

END PROGRAM dmpfix
