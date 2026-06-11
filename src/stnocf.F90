SUBROUTINE stnocf

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNOCF
! ======

! AUTHOR
! ------
! R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 13-JUL-2019:  CREATED
! 31-OCT-2020:  RSC REVISED STORAGE FOR STENCILS
! 31-MAY-2026:  UA FIX COUNTER VARIABLE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! OUTPUTS STENCIL CONFIGURATIONS
! FOR VISUALISING
! COMPACTED STENCILS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETER
! =========
CHARACTER (LEN=4) :: pnress
PARAMETER(pnress = 'ress')


! LOCAL DATA
! ==========
DOUBLE PRECISION :: stnspc(nspcmx,ncstmx)
DOUBLE PRECISION :: stnvel(ncmpmx,ncstmx)
DOUBLE PRECISION :: stnrun(ntstmx)
DOUBLE PRECISION :: xstout(ntstmx)
DOUBLE PRECISION :: ystout(ntstmx)
DOUBLE PRECISION :: zstout(ntstmx)
INTEGER :: nstout(ncstmx)
INTEGER :: nsten,jsten,jcomp,jspec,jscell,jcsten
INTEGER :: isflag
INTEGER :: ncress
CHARACTER (LEN=60) :: fnress
CHARACTER (LEN=7) :: pncell
CHARACTER (LEN=4) :: pnflag


! BEGIN
! =====

! =============================================================================

! STENCIL OUTPUT
! ==============

! CONSTRUCT STENCIL OUTPUT FILENAME
isflag = 1
WRITE(pnflag,'(I4.4)')isflag
WRITE(pncell,'(I7.7)')icell
fnress = pnress//fnproc//pnflag//pncell//fnxres
ncress = 7

! CONSTRUCT STENCIL OUTPUT
jcsten = nisstn(icell)
nsten = nosstn(icell)
DO jsten = 1,nsten
  jscell = nssten(jcsten)
  nstout(jsten) = nlevel(jscell)
  xstout(jsten) = xyzcen(1,jscell)
  ystout(jsten) = xyzcen(2,jscell)
  zstout(jsten) = xyzcen(3,jscell)
  stnrun(jsten) = one
! UA FIX COUNTER VARIABLE
  DO jcomp = 1,ncomp
    stnvel(jcomp,jsten) = zero
  END DO
  DO jspec = 1,nspec
    stnspc(jspec,jsten) = zero
  END DO
  jcsten = jcsten + 1
END DO

! SELECT STENCIL OUTPUT FORMAT
IF(nrofmt == 0)THEN

! UNFORMATTED OUTPUT
  OPEN(UNIT=ncress,FILE=fnress,STATUS='NEW',FORM='UNFORMATTED')

  WRITE(ncress)iproc,nproc
  WRITE(ncress)xgphyr,ygphyr,zgphyr
  WRITE(ncress)hcsize(0),nblevl,nlevl,nsten,nspec
  WRITE(ncress)etime,tstep,errold,errldr
  WRITE(ncress)(nstout(jsten),jsten=1,nsten)
  WRITE(ncress)(xstout(jsten),jsten=1,nsten)
  WRITE(ncress)(ystout(jsten),jsten=1,nsten)
  WRITE(ncress)(zstout(jsten),jsten=1,nsten)
  WRITE(ncress)(stnrun(jsten),jsten=1,nsten)
  WRITE(ncress)(stnrun(jsten),jsten=1,nsten)
  WRITE(ncress)(stnrun(jsten),jsten=1,nsten)
  WRITE(ncress)(stnrun(jsten),jsten=1,nsten)
  WRITE(ncress)(stnrun(jsten),jsten=1,nsten)
  WRITE(ncress)(stnvel(1,jsten),jsten=1,nsten)
  WRITE(ncress)(stnvel(2,jsten),jsten=1,nsten)
  WRITE(ncress)(stnvel(3,jsten),jsten=1,nsten)
  DO jspec = 1,nspec
    WRITE(ncress)(stnspc(jspec,jsten),jsten=1,nsten)
  END DO

ELSE

! FORMATTED OUTPUT
  OPEN(UNIT=ncress,FILE=fnress,STATUS='NEW',FORM='FORMATTED')

  WRITE(ncress,*)iproc,nproc
  WRITE(ncress,*)xgphyr,ygphyr,zgphyr
  WRITE(ncress,*)hcsize(0),nblevl,nlevl,nsten,nspec
  WRITE(ncress,*)etime,tstep,errold,errldr
  WRITE(ncress,*)(nstout(jsten),jsten=1,nsten)
  WRITE(ncress,*)(xstout(jsten),jsten=1,nsten)
  WRITE(ncress,*)(ystout(jsten),jsten=1,nsten)
  WRITE(ncress,*)(zstout(jsten),jsten=1,nsten)
  WRITE(ncress,*)(stnrun(jsten),jsten=1,nsten)
  WRITE(ncress,*)(stnrun(jsten),jsten=1,nsten)
  WRITE(ncress,*)(stnrun(jsten),jsten=1,nsten)
  WRITE(ncress,*)(stnrun(jsten),jsten=1,nsten)
  WRITE(ncress,*)(stnrun(jsten),jsten=1,nsten)
  WRITE(ncress,*)(stnvel(1,jsten),jsten=1,nsten)
  WRITE(ncress,*)(stnvel(2,jsten),jsten=1,nsten)
  WRITE(ncress,*)(stnvel(3,jsten),jsten=1,nsten)
  DO jspec = 1,nspec
    WRITE(ncress,*)(stnspc(jspec,jsten),jsten=1,nsten)
  END DO

END IF

CLOSE(ncress)

! =============================================================================


RETURN
END SUBROUTINE stnocf
