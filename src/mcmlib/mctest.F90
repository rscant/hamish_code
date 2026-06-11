PROGRAM mctest

! *****************************************************************************

! MCTEST
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 08-AUG-2024:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORTON CODE MANIPULATION
! TEST PROGRAM

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
! -----------------------------------------------------------------------------


! LOCAL PARAMETER
! ===============
INTEGER nmsize,nlsize,ntsize
PARAMETER(nmsize = 100, nlsize = 5, ntsize = 10)


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: nmcode(nmsize),nlcode(nlsize)
INTEGER(KIND=int64) :: ntable(0:ntsize)
INTEGER mocarr(1:20)
INTEGER(KIND=int64) :: mcode
INTEGER(KIND=int64) :: mcode1,mcode2
INTEGER mlevel
INTEGER mx,my,mz
INTEGER jcount,mcompr,moctnt


! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------
CALL mcinit

! -----------------------------------------------------------------------------

! BASIC READ AND WRITE TEST
WRITE(6,*)'mcread and mcrite'
CALL mcread(mcode)
CALL mcrite(mcode)

! -----------------------------------------------------------------------------

! MULTI-LINE READ AND WRITE TEST
WRITE(6,*)'multi mcread and mcrite'
!ncount = 22
!DO jcount = 1, ncount
!  CALL mcread(mcode)
!  CALL mcrite(mcode)
!ENDDO

! -----------------------------------------------------------------------------

! LEVEL TEST
WRITE(6,*)'mcglvl'
CALL mcread(mcode)
CALL mcrite(mcode)
CALL mcglvl(mcode,mlevel)
WRITE(6,'(I8)')mlevel

! -----------------------------------------------------------------------------

! XYZ INTEGER TEST MCODE -> COORDS
WRITE(6,*)'mccxyz'
CALL mccxyz(mcode,mlevel,mx,my,mz)
WRITE(6,'(3I8)')mx,my,mz

! -----------------------------------------------------------------------------

! XYZ INTEGER TEST COORDS -> MCODE
WRITE(6,*)'mcxyzc'
CALL mcxyzc(mcode,mlevel,mx,my,mz)
CALL mcrite(mcode)

! -----------------------------------------------------------------------------

! XYZ INTEGER TEST COORDS -> MCODE
mlevel = 12
mx = 27
my = 53
mz = 215
WRITE(6,*)'mcxyzc',mx,my,mz,mlevel
CALL mcxyzc(mcode,mlevel,mx,my,mz)
CALL mcrite(mcode)

! -----------------------------------------------------------------------------

! XYZ INTEGER TEST MCODE -> COORDS
WRITE(6,*)'mccxyz'
CALL mccxyz(mcode,mlevel,mx,my,mz)
WRITE(6,'(3I8)')mx,my,mz

! -----------------------------------------------------------------------------

! MCODE TO OCTANTS TEST
WRITE(6,*)'mcci2o'
CALL mcread(mcode)
CALL mcrite(mcode)
CALL mcci2o(mcode,mocarr)
WRITE(6,'(19I4)')(mocarr(jcount),jcount=1,19)

! -----------------------------------------------------------------------------

! OCTANTS TO MCODE TEST
WRITE(6,*)'mcco2i'
CALL mcco2i(mcode,mocarr)
CALL mcrite(mcode)

! -----------------------------------------------------------------------------

! NEW MCODE TEST
WRITE(6,*)'mccnew'
CALL mccnew(mcode)
CALL mcrite(mcode)

! -----------------------------------------------------------------------------

! COMPARE MCODE TEST
WRITE(6,*)'mccomp'
CALL mcread(mcode1)
CALL mcrite(mcode1)
CALL mcread(mcode2)
CALL mcrite(mcode2)
CALL mccomp(mcode1,mcode2,mcompr)
WRITE(6,'(I8)')mcompr
CALL mcread(mcode2)
CALL mcrite(mcode2)
CALL mccomp(mcode1,mcode2,mcompr)
WRITE(6,'(I8)')mcompr

! -----------------------------------------------------------------------------

! COMPARE MCODE TEST
WRITE(6,*)'mccoml'
CALL mcread(mcode1)
CALL mcrite(mcode1)
CALL mcread(mcode2)
CALL mcrite(mcode2)
mlevel = 12
CALL mccoml(mcode1,mcode2,mlevel,mcompr)
WRITE(6,'(I8)')mcompr
CALL mcread(mcode2)
CALL mcrite(mcode2)
mlevel = 12
CALL mccoml(mcode1,mcode2,mlevel,mcompr)
WRITE(6,'(I8)')mcompr

! -----------------------------------------------------------------------------

! COPY MCODE TEST
WRITE(6,*)'mccopy'
CALL mcread(mcode1)
CALL mcrite(mcode1)
CALL mccopy(mcode1,mcode2)
CALL mcrite(mcode2)

! -----------------------------------------------------------------------------

! COPY MCODE TEST
WRITE(6,*)'mccopl'
CALL mcread(mcode1)
CALL mcrite(mcode1)
mlevel = 12
WRITE(6,*)mlevel
CALL mccopl(mcode1,mcode2,mlevel)
CALL mcrite(mcode2)
mlevel = 11
WRITE(6,*)mlevel
CALL mccopl(mcode1,mcode2,mlevel)
CALL mcrite(mcode2)

! -----------------------------------------------------------------------------

! DECREMENT MCODE TEST
WRITE(6,*)'mcdecr'
CALL mcread(mcode)
CALL mcrite(mcode)
CALL mcdecr(mcode)
CALL mcrite(mcode)

! -----------------------------------------------------------------------------

! DECREMENT MCODE TEST
WRITE(6,*)'mcdecl'
CALL mcread(mcode)
CALL mcrite(mcode)
mlevel = 12
WRITE(6,*)mlevel
CALL mcdecl(mcode,mlevel)
CALL mcrite(mcode)
mlevel = 10
WRITE(6,*)'mcdecl',mlevel
CALL mcdecl(mcode,mlevel)
CALL mcrite(mcode)

! -----------------------------------------------------------------------------

! GET OCTANT MCODE TEST
WRITE(6,*)'mcgocr'
CALL mcread(mcode)
CALL mcrite(mcode)
CALL mcgocr(mcode,moctnt)
WRITE(6,*)moctnt

! -----------------------------------------------------------------------------

! GET OCTANT MCODE TEST
WRITE(6,*)'mcgoct'
CALL mcread(mcode)
CALL mcrite(mcode)
mlevel = 12
DO jcount = 1, mlevel
  CALL mcgoct(mcode,jcount,moctnt)
  WRITE(6,*)jcount,moctnt
END DO

! -----------------------------------------------------------------------------

! INCREMENT MCODE TEST
WRITE(6,*)'mchire'
CALL mcread(mcode)
CALL mcrite(mcode)
moctnt = 5
WRITE(6,*)moctnt
CALL mchire(mcode,moctnt)
CALL mcrite(mcode)

! -----------------------------------------------------------------------------

! INCREMENT MCODE TEST
WRITE(6,*)'mcincl'
CALL mcread(mcode)
CALL mcrite(mcode)
mlevel = 12
WRITE(6,*)mlevel
CALL mcincl(mcode,mlevel)
CALL mcrite(mcode)

! -----------------------------------------------------------------------------

! INCREMENT MCODE TEST
WRITE(6,*)'mcincr'
CALL mcread(mcode)
CALL mcrite(mcode)
CALL mcincr(mcode)
CALL mcrite(mcode)

! -----------------------------------------------------------------------------

! DECREMENT MCODE LEVEL TEST
WRITE(6,*)'mclowr'
CALL mcread(mcode)
CALL mcrite(mcode)
CALL mclowr(mcode)
CALL mcrite(mcode)
CALL mclowr(mcode)
CALL mcrite(mcode)

! -----------------------------------------------------------------------------

! SET MCODE LEVEL TEST
WRITE(6,*)'mcplvl'
CALL mcread(mcode)
CALL mcrite(mcode)
mlevel = 8
WRITE(6,*)mlevel
CALL mcplvl(mcode,mlevel)
CALL mcrite(mcode)

! -----------------------------------------------------------------------------

! TRUNCATE MCODE TEST
WRITE(6,*)'mctlvl'
CALL mcread(mcode)
CALL mcrite(mcode)
mlevel = 8
WRITE(6,*)mlevel
CALL mctlvl(mcode,mlevel)
CALL mcrite(mcode)

! -----------------------------------------------------------------------------

! PARTITION INTERVAL TABLE
WRITE(6,*)'mcptbl'
CALL mcread(mcode)
CALL mcrite(mcode)
jcount = 1
CALL mcptbl(mcode,ntable,ntsize,jcount)
CALL mcincr(mcode)
CALL mcrite(mcode)
jcount = 2
CALL mcptbl(mcode,ntable,ntsize,jcount)
CALL mcincr(mcode)
CALL mcrite(mcode)
jcount = 3
CALL mcptbl(mcode,ntable,ntsize,jcount)

WRITE(6,*)'mcrtbl'
jcount = 1
CALL mcrtbl(mcode,ntable,ntsize,jcount)
CALL mcrite(mcode)
jcount = 2
CALL mcrtbl(mcode,ntable,ntsize,jcount)
CALL mcrite(mcode)
jcount = 3
CALL mcrtbl(mcode,ntable,ntsize,jcount)
CALL mcrite(mcode)

! -----------------------------------------------------------------------------

! MORTON CODE MAIN ARRAY
WRITE(6,*)'mcstor'
CALL mcread(mcode)
CALL mcrite(mcode)
CALL mcstor(mcode,nmcode,nmsize,1)
DO jcount = 2, 30
  CALL mcincr(mcode)
  CALL mcrite(mcode)
  CALL mcstor(mcode,nmcode,nmsize,jcount)
END DO

WRITE(6,*)'mcrtrv'
DO jcount = 1, 30
  CALL mcrtrv(mcode,nmcode,nmsize,jcount)
  CALL mcrite(mcode)
END DO

WRITE(6,*)'mcmove'
DO jcount = 1, 10
  CALL mcrtrv(mcode,nmcode,nmsize,jcount)
  CALL mcrite(mcode)
END DO
WRITE(6,*)
CALL mcmove(nmcode,nmsize,5,8)
DO jcount = 1, 10
  CALL mcrtrv(mcode,nmcode,nmsize,jcount)
  CALL mcrite(mcode)
END DO

WRITE(6,*)'mcmtor'
CALL mcread(mcode)
CALL mcrite(mcode)
CALL mcplvl(mcode,11)
CALL mcstor(mcode,nlcode,nlsize,1)
DO jcount = 2, nlsize
  CALL mcincr(mcode)
  CALL mcrite(mcode)
  CALL mcstor(mcode,nlcode,nlsize,jcount)
END DO
WRITE(6,*)
DO jcount = 1, nlsize
  CALL mcrtrv(mcode,nlcode,nlsize,jcount)
  CALL mcrite(mcode)
END DO
WRITE(6,*)
CALL mcmtor(nlcode,nlsize,nmcode,nmsize,5,9)
DO jcount = 1, 10
  CALL mcrtrv(mcode,nmcode,nmsize,jcount)
  CALL mcrite(mcode)
END DO

WRITE(6,*)'mcmtrv'
CALL mcmtrv(nlcode,nlsize,nmcode,nmsize,4,7)
DO jcount = 1, 4
  CALL mcrtrv(mcode,nlcode,nlsize,jcount)
  CALL mcrite(mcode)
END DO

WRITE(6,*)
DO jcount = 1, 15
  CALL mcrtrv(mcode,nmcode,nmsize,jcount)
  CALL mcrite(mcode)
END DO
WRITE(6,*)'mcshft'
CALL mcshft(nmcode,nmsize,10,4,1)
DO jcount = 1, 15
  CALL mcrtrv(mcode,nmcode,nmsize,jcount)
  CALL mcrite(mcode)
END DO
WRITE(6,*)'mcshft'
CALL mcshft(nmcode,nmsize,12,5,-1)
DO jcount = 1, 15
  CALL mcrtrv(mcode,nmcode,nmsize,jcount)
  CALL mcrite(mcode)
END DO

WRITE(6,*)'mcscpy'
DO jcount = 1, 10
  CALL mcrtrv(mcode,nmcode,nmsize,jcount)
  CALL mcrite(mcode)
END DO
WRITE(6,*)
CALL mcscpy(nmcode,nmsize,5,8)
DO jcount = 1, 10
  CALL mcrtrv(mcode,nmcode,nmsize,jcount)
  CALL mcrite(mcode)
END DO

! =============================================================================


STOP
END PROGRAM mctest
