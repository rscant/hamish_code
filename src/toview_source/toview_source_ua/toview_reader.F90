SUBROUTINE toview_read!()
 USE toview_common
 IMPLICIT NONE

! DUMP INPUT FILENAME (uses current iproc from main loop)
 WRITE(pnproc,'(I6.6)')iproc
 WRITE(pnflag,'(I4.4)')irflag
 fnreso = pnreso//pnproc//pnflag//pnxres
 lnreso = lpreso + 6 + 4 + lpxres

! -----------------------------------------------------------------------------

! SELECT DUMP FORMAT
 IF(nrifmt == 0)THEN

! -----------------------------------------------------------------------------

! UNFORMATTED DUMP INPUT

! READ THE DATA FROM DUMP INPUT FILE 1
! NOTE THAT URUN,ERUN AND YRUN ARE ALL IN CONSERVATIVE FORM
   OPEN(UNIT=ncreso,FILE=fnreso,STATUS='OLD',FORM='UNFORMATTED')
     REWIND(ncreso)
   
     READ(ncreso)irproc,nrproc
     READ(ncreso)xgphyr,ygphyr,zgphyr
     READ(ncreso)hcsize(0),nblevl,nlevl,ncell,nspec
     READ(ncreso)etime,tstep,errold,errldr
     READ(ncreso)(nlevel(jcell),jcell=1,ncell)
     READ(ncreso)(xcentr(jcell),jcell=1,ncell)
     READ(ncreso)(ycentr(jcell),jcell=1,ncell)
     READ(ncreso)(zcentr(jcell),jcell=1,ncell)
     READ(ncreso)(srun(jcell),jcell=1,ncell)
     READ(ncreso)(drun(jcell),jcell=1,ncell)
     READ(ncreso)(erun(jcell),jcell=1,ncell)
     READ(ncreso)(trun(jcell),jcell=1,ncell)
     READ(ncreso)(prun(jcell),jcell=1,ncell)
     READ(ncreso)(urun(1,jcell),jcell=1,ncell)
     READ(ncreso)(urun(2,jcell),jcell=1,ncell)
     READ(ncreso)(urun(3,jcell),jcell=1,ncell)
     DO jspec = 1,nspec
       READ(ncreso)(yrun(jspec,jcell),jcell=1,ncell)
     END DO
  
   CLOSE(ncreso)

! -----------------------------------------------------------------------------

 ELSE

! -----------------------------------------------------------------------------

! FORMATTED DUMP INPUT

! READ THE DATA FROM DUMP INPUT FILE 1
! NOTE THAT STRNxx ARRAYS CONTAIN CELL-CENTRE COORDINATES
! NOTE THAT URUN,ERUN AND YRUN ARE ALL IN CONSERVATIVE FORM
   OPEN(UNIT=ncreso,FILE=fnreso,STATUS='OLD',FORM='FORMATTED')
     REWIND(ncreso)
  
     READ(ncreso,*)irproc,nrproc
     READ(ncreso,*)xgphyr,ygphyr,zgphyr
     READ(ncreso,*)hcsize(0),nblevl,nlevl,ncell,nspec
     READ(ncreso,*)etime,tstep,errold,errldr
     READ(ncreso,*)(nlevel(jcell),jcell=1,ncell)
     READ(ncreso,*)(xcentr(jcell),jcell=1,ncell)
     READ(ncreso,*)(ycentr(jcell),jcell=1,ncell)
     READ(ncreso,*)(zcentr(jcell),jcell=1,ncell)
     READ(ncreso,*)(srun(jcell),jcell=1,ncell)
     READ(ncreso,*)(drun(jcell),jcell=1,ncell)
     READ(ncreso,*)(erun(jcell),jcell=1,ncell)
     READ(ncreso,*)(trun(jcell),jcell=1,ncell)
     READ(ncreso,*)(prun(jcell),jcell=1,ncell)
     READ(ncreso,*)(urun(1,jcell),jcell=1,ncell)
     READ(ncreso,*)(urun(2,jcell),jcell=1,ncell)
     READ(ncreso,*)(urun(3,jcell),jcell=1,ncell)
     DO jspec = 1,nspec
       READ(ncreso,*)(yrun(jspec,jcell),jcell=1,ncell)
     END DO
  
  CLOSE(ncreso)

! -----------------------------------------------------------------------------


 END IF

END SUBROUTINE toview_read
