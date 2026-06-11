SUBROUTINE domrep

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! DOMREP
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 17-FEB-2021:  CREATED
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 22-AUG-2024:  RSC UPDATE FIND EOF

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REPORTS THE DOMAIN DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETER
! =========
DOUBLE PRECISION :: celtol
PARAMETER(celtol = 1.0D-10)


! LOCAL DATA
! ==========
INTEGER :: ngolev(npromx,nlevmx)
INTEGER :: nccrcv(npromx),ngorcv(npromx)
INTEGER :: ncolev(nlevmx)
INTEGER(KIND=int64) :: mcrun
INTEGER :: nlvmin,nlvmax
INTEGER :: nlgmin,nlgmax
INTEGER :: ncctot,ncltot
INTEGER :: jprop1,jcell,jlevel,jcolev
CHARACTER (LEN=80) :: aline


! BEGIN
! =====

! =============================================================================

! REPORT THE MESH DATA
! --------------------
! LOWEST-RANKED PROCESSOR ONLY
IF(iproc == 0)THEN

! =============================================================================

! OPEN THE REPORT FILE
  OPEN(UNIT=ncrept,FILE=fnrept,STATUS='OLD',FORM='FORMATTED')

! FIND EOF
  DO
    READ(ncrept,9000,END=1000)
  END DO
  1000 BACKSPACE(ncrept)

! =============================================================================

! REPORT THE MESH DATA
  WRITE(ncrept,*)
  WRITE(ncrept,*)'Domain report'
  WRITE(ncrept,*)'-------------'
  WRITE(ncrept,*)

! -----------------------------------------------------------------------------

! GLOBAL DOMAIN SIZE INFORMATION
  WRITE(ncrept,*)'Global domain size:'
  WRITE(ncrept,9100)xgdlen,ygdlen,zgdlen
  WRITE(ncrept,9110)xgphyr,ygphyr,zgphyr
  IF((ABS(xgdlen-xgphyr) > celtol) .OR.(ABS(ygdlen-ygphyr) > celtol)  &
        .OR.(ABS(zgdlen-zgphyr) > celtol))THEN
    WRITE(ncrept,*)'Warning: global domain size has been adjusted'
  END IF
  WRITE(ncrept,*)

! -----------------------------------------------------------------------------

  WRITE(ncrept,*)'Base mesh:'
  WRITE(ncrept,9300)nlevbq
  WRITE(ncrept,9310)nblevl
  IF(nlevbq /= nblevl)THEN
    WRITE(ncrept,*)'Warning: base level has been adjusted'
  END IF
  WRITE(ncrept,9320)hcsize(nblevl)
  WRITE(ncrept,9330)mpmax(1,nblevl)+1, mpmax(2,nblevl)+1,  &
      mpmax(3,nblevl)+1
  WRITE(ncrept,*)

! -----------------------------------------------------------------------------

  WRITE(ncrept,*)'Finest mesh:'
  WRITE(ncrept,9400)nlevl
  WRITE(ncrept,9410)hcsize(nlevl)
  WRITE(ncrept,9420)mpmax(1,nlevl)+1, mpmax(2,nlevl)+1,  &
      mpmax(3,nlevl)+1
  WRITE(ncrept,*)

END IF
! LOWEST-RANKED PROCESSOR ONLY

! -----------------------------------------------------------------------------

! CELL SIZE INFORMATION
DO jlevel = 1, nlevmx
  ncolev(jlevel) = 0
END DO
DO jcell = 1, ncell
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  CALL mcglvl(mcrun,jlevel)
  ncolev(jlevel) = ncolev(jlevel) + 1
END DO

nlvmin = nlevmx
jlevel = 0
DO WHILE (jlevel < nlevmx)
  jlevel = jlevel + 1
  IF(ncolev(jlevel) /= 0)EXIT
END DO
nlvmin = jlevel

nlvmax = 1
jlevel = nlevmx + 1
DO WHILE (jlevel > 1)
  jlevel = jlevel - 1
  IF(ncolev(jlevel) /= 0)EXIT
END DO
nlvmax = jlevel

! -----------------------------------------------------------------------------

! GLOBAL CELL SIZE INFORMATION
CALL p_gmni(nlvmin,nlgmin)
CALL p_gmxi(nlvmax,nlgmax)

! -----------------------------------------------------------------------------

! GLOBAL CELL LEVEL INFORMATION
DO jlevel = 1,nlevmx
  jcolev = ncolev(jlevel)
  CALL p_gthi(jcolev,1,ngorcv,npromx)
  DO jprop1 = 1,nproc
    ngolev(jprop1,jlevel) = ngorcv(jprop1)
  END DO
END DO

! -----------------------------------------------------------------------------

! DOMAIN DECOMPOSITION INFORMATION
CALL p_gthi(ncell,1,nccrcv,npromx)

! -----------------------------------------------------------------------------

! LOWEST-RANKED PROCESSOR ONLY
IF(iproc == 0)THEN

  WRITE(ncrept,*)'Initial mesh:'
  WRITE(ncrept,9200)nlgmin,nlgmax
  WRITE(ncrept,9210)hcsize(nlgmin),hcsize(nlgmax)
  WRITE(ncrept,9220)mpmax(1,nlgmin)+1, mpmax(2,nlgmin)+1,  &
      mpmax(3,nlgmin)+1
  WRITE(ncrept,9230)mpmax(1,nlgmax)+1, mpmax(2,nlgmax)+1,  &
      mpmax(3,nlgmax)+1
  WRITE(ncrept,*)

! -----------------------------------------------------------------------------

  WRITE(ncrept,*)'Initial domain decomposition:'
  WRITE(ncrept,*)

  aline = ' Processor        Level      No of cells'
  WRITE(ncrept,'(A)')aline
  aline = '     ID             ID     at that level'
  WRITE(ncrept,'(A)')aline
  ncctot = 0
  DO jprop1 = 1,nproc
    ncltot = 0
    WRITE(ncrept,9500)jprop1-1,nlgmin,ngolev(jprop1,nlgmin)
    ncltot = ncltot + ngolev(jprop1,nlgmin)
    DO jlevel = nlgmin+1,nlgmax
      WRITE(ncrept,9510)jlevel,ngolev(jprop1,jlevel)
      ncltot = ncltot + ngolev(jprop1,jlevel)
    END DO
    WRITE(ncrept,9520)
    IF(ncltot /= nccrcv(jprop1))THEN
      WRITE(ncrept,*)'Warning: mismatch in cell count', ncltot,nccrcv(jprop1)
    END IF
    WRITE(ncrept,9530)nccrcv(jprop1)
    WRITE(ncrept,*)
    ncctot = ncctot + nccrcv(jprop1)
  END DO
  WRITE(ncrept,9520)
  WRITE(ncrept,9540)ncctot
  WRITE(ncrept,*)

! -----------------------------------------------------------------------------

  WRITE(ncrept,*)
  WRITE(ncrept,*)'End of domain report'
  WRITE(ncrept,*)'--------------------'
  WRITE(ncrept,*)

  WRITE(ncrept,9900)cldash

! =============================================================================

! CLOSE THE REPORT FILE
  CLOSE(ncrept)

! =============================================================================

END IF
! LOWEST-RANKED PROCESSOR ONLY

! =============================================================================

! FORMATS
9000  FORMAT(a)

9100  FORMAT('     x,y,x: required:',3(1PE12.4))
9110  FORMAT('     x,y,x:   actual:',3(1PE12.4))

9200  FORMAT('     level min,max:',2I4)
9210  FORMAT('     cell size max,min:',2(1PE12.4))
9220  FORMAT('     global cell count min: x,y,x:',3I9)
9230  FORMAT('     global cell count max: x,y,x:',3I9)

9300  FORMAT('     level: required:',i4)
9310  FORMAT('     level:   actual:',i4)
9320  FORMAT('     cell size:',1PE12.4)
9330  FORMAT('     global cell count: x,y,x:',3I9)

9400  FORMAT('     level:',i4)
9410  FORMAT('     cell size:',1PE12.4)
9420  FORMAT('     global cell count: x,y,x:',3I9)

9500  FORMAT(i7,7X,i8,6X,i12)
9510  FORMAT(14X,i8,6X,i12)
9520  FORMAT(28X,'------------')
9530  FORMAT(28X,i12)
9540  FORMAT(" No of cells in total:",6X,i12)

9900  FORMAT(a79)

! =============================================================================


RETURN
END SUBROUTINE domrep
