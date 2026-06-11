PROGRAM hamorf

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! HAMORF
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 12-JUL-2017:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MORPHING TOOL FOR HAMISH PARALLEL DUMP FILES

! *****************************************************************************


! PARAMETERS
! ==========
INTEGER :: nsizmx
PARAMETER(nsizmx = 512000)

INTEGER :: nspcmx
PARAMETER(nspcmx = 16)

INTEGER :: ncmpmx
PARAMETER(ncmpmx = 3)

INTEGER :: nlevmx
PARAMETER(nlevmx = 18)

INTEGER :: nindmx
PARAMETER(nindmx = 2)

CHARACTER (LEN=4) :: pndmpi,pndmpo,pnxdat
PARAMETER(pndmpi = 'dmpi', pndmpo = 'dmpo', pnxdat = '.dat')
INTEGER :: ncdmpi,ncdmpo
PARAMETER(ncdmpi = 1, ncdmpo = 2)

DOUBLE PRECISION :: celtol
PARAMETER(celtol = 1.0D-10)

DOUBLE PRECISION :: half
PARAMETER(half = 5.0D-1)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: yruni(nspcmx,nsizmx)
DOUBLE PRECISION :: yruno(nspcmx,nsizmx)
DOUBLE PRECISION :: uruni(ncmpmx,nsizmx)
DOUBLE PRECISION :: uruno(ncmpmx,nsizmx)
DOUBLE PRECISION :: sruni(nsizmx),druni(nsizmx),eruni(nsizmx)
DOUBLE PRECISION :: sruno(nsizmx),druno(nsizmx),eruno(nsizmx)
DOUBLE PRECISION :: xcenti(nsizmx),ycenti(nsizmx),zcenti(nsizmx)
DOUBLE PRECISION :: xcento(nsizmx),ycento(nsizmx),zcento(nsizmx)
DOUBLE PRECISION :: hcsizi(0:nlevmx)
DOUBLE PRECISION :: hcsizo(0:nlevmx)
DOUBLE PRECISION :: xgphyi,ygphyi,zgphyi
DOUBLE PRECISION :: xgphyo,ygphyo,zgphyo
DOUBLE PRECISION :: etimei,tstepi,erroli,errldi
DOUBLE PRECISION :: etimeo,tstepo,errolo,errldo

DOUBLE PRECISION :: rnceli,rncelo,rratio

INTEGER :: nlevei(nsizmx)
INTEGER :: nleveo(nsizmx)
INTEGER :: irproc,nrproc
INTEGER :: nblevi,nlevli,ncelli,nspeci
INTEGER :: nblevo,nlevlo,ncello,nspeco
INTEGER :: icelli,icello
INTEGER :: igtimi,intimi,igtimo,intimo

INTEGER :: nproci,nproco
INTEGER :: npromi,npromo
INTEGER :: ndfmti,ndfmto
INTEGER :: iproci,iproco
INTEGER :: iflagi,iflago
INTEGER :: ipntli,ipntlo
INTEGER :: ipntri,ipntro
INTEGER :: itemsi,itemso,ifinro
INTEGER :: jspec

INTEGER :: nmcode(nsizmx)
INTEGER :: mcrun(nindmx)
INTEGER :: mx,my,mz,mlevel,moctnt
INTEGER :: nlvloc
INTEGER :: ndims,nofsp1,nofset

CHARACTER (LEN=15) :: fndmpi,fndmpo
CHARACTER (LEN=6) :: fnproc
CHARACTER (LEN=1) :: fnflag

LOGICAL :: flasti,flasto


! BEGIN
! =====

! =============================================================================

! INITIALISATION
! ==============

! READ THE MORPHER DATA FILE
! FIRST FIVE LINES ARE A HEADER
READ(5,*)
READ(5,*)
READ(5,*)
READ(5,*)
READ(5,*)
! READ THE MORPHER DATA
READ(5,*)
READ(5,*)nproci,nproco
READ(5,*)
READ(5,*)ndfmti,ndfmto

! MAX PROCESSOR INDEX
npromi = nproci - 1
npromo = nproco - 1

! SET THE INPUT FLAG
iflagi = 0
WRITE(fnflag,'(I1)')iflagi

! SET THE OUTPUT FLAG
iflago = 0

! READ THE FIRST INPUT FILE TO GET SIZE ESTIMATE
! BUILD THE FILENAME
iproci = 0
WRITE(fnproc,'(I6.6)')iproci
fndmpi = pndmpi//fnproc//fnflag//pnxdat
WRITE(6,'(A)')fndmpi

! CHECK INPUT FORMAT
IF(ndfmti == 0)THEN

! UNFORMATTED DUMP INPUT
  OPEN(UNIT=ncdmpi,FILE=fndmpi,STATUS='OLD',FORM='UNFORMATTED')
  REWIND(ncdmpi)

  READ(ncdmpi)irproc,nrproc
  READ(ncdmpi)xgphyi,ygphyi,zgphyi
  READ(ncdmpi)hcsizi(0),nblevi,nlevli,ncelli,nspeci
  READ(ncdmpi)etimei,tstepi,erroli,errldi,igtimi,intimi
  READ(ncdmpi)(nlevei(icelli),icelli=1,ncelli)
  READ(ncdmpi)(xcenti(icelli),icelli=1,ncelli)
  READ(ncdmpi)(ycenti(icelli),icelli=1,ncelli)
  READ(ncdmpi)(zcenti(icelli),icelli=1,ncelli)
  READ(ncdmpi)(sruni(icelli),icelli=1,ncelli)
  READ(ncdmpi)(druni(icelli),icelli=1,ncelli)
  READ(ncdmpi)(eruni(icelli),icelli=1,ncelli)
  READ(ncdmpi)(uruni(1,icelli),icelli=1,ncelli)
  READ(ncdmpi)(uruni(2,icelli),icelli=1,ncelli)
  READ(ncdmpi)(uruni(3,icelli),icelli=1,ncelli)
  DO jspec = 1,nspeci
    READ(ncdmpi)(yruni(jspec,icelli),icelli=1,ncelli)
  END DO

  CLOSE(ncdmpi)

ELSE

! FORMATTED DUMP INPUT
  OPEN(UNIT=ncdmpi,FILE=fndmpi,STATUS='OLD',FORM='FORMATTED')
  REWIND(ncdmpi)

  READ(ncdmpi,*)irproc,nrproc
  READ(ncdmpi,*)xgphyi,ygphyi,zgphyi
  READ(ncdmpi,*)hcsizi(0),nblevi,nlevli,ncelli,nspeci
  READ(ncdmpi,*)etimei,tstepi,erroli,errldi,igtimi,intimi
  READ(ncdmpi,*)(nlevei(icelli),icelli=1,ncelli)
  READ(ncdmpi,*)(xcenti(icelli),icelli=1,ncelli)
  READ(ncdmpi,*)(ycenti(icelli),icelli=1,ncelli)
  READ(ncdmpi,*)(zcenti(icelli),icelli=1,ncelli)
  READ(ncdmpi,*)(sruni(icelli),icelli=1,ncelli)
  READ(ncdmpi,*)(druni(icelli),icelli=1,ncelli)
  READ(ncdmpi,*)(eruni(icelli),icelli=1,ncelli)
  READ(ncdmpi,*)(uruni(1,icelli),icelli=1,ncelli)
  READ(ncdmpi,*)(uruni(2,icelli),icelli=1,ncelli)
  READ(ncdmpi,*)(uruni(3,icelli),icelli=1,ncelli)
  DO jspec = 1,nspeci
    READ(ncdmpi,*)(yruni(jspec,icelli),icelli=1,ncelli)
  END DO

  CLOSE(ncdmpi)

END IF
! CHECK INPUT FORMAT

! LAST INPUT FILE FLAG
flasti = .false.
IF(iproci == npromi)flasti = .true.

! INITIAL ESTIMATE OF AVERAGE PARALLEL PARTITION SIZE ON INPUT
rnceli = REAL(ncelli)

! INITIAL ESTIMATE OF AVERAGE PARALLEL PARTITION SIZE ON OUTPUT
rratio = REAL(nproci)/REAL(nproco)
rncelo = rnceli*rratio
ncello = nint(rncelo)

! REPORT
WRITE(6,*)ncelli,ncello

! INITIAL INPUT DATA POINTERS
ipntli = 1
ipntri = ncelli
itemsi = ipntri - ipntli + 1

! INITIALISE M-CODE MANIPULATION
CALL mcinit

! NUMBER OF DIMENSIONS
ndims = 3
IF(zgphyi < celtol)THEN
  ndims = 2
  IF(ygphyi < celtol)THEN
    ndims = 1
  END IF
END IF
nofsp1 = 2**ndims
nofset = nofsp1 - 1

! DIAGNOSTICS
WRITE(6,*)ndims,nofsp1,nofset

! COMPUTE THE CELL SIZE AT EACH LEVEL
DO mlevel = 1,nlevli
  hcsizi(mlevel) = half*hcsizi(mlevel-1)
END DO

! =============================================================================

! LOOP OVER NEW DUMP FILES
DO iproco = 0, npromo

! LAST OUTPUT FILE FLAG
  flasto = .false.
  IF(iproco == npromo)flasto = .true.

! INITIALISE OUTPUT DATA POINTERS
  ipntlo = 1
  ipntro = 0
  ifinro = ipntlo + itemsi - 1
  IF(flasto.AND.flasti)ncello = ifinro
  ifinro = MIN(ncello,ifinro)
  itemso = ifinro - ipntlo + 1

! DIAGNOSTICS
  WRITE(6,*)iproco,ifinro,itemso,itemsi

! =============================================================================

! LOOP OVER INPUT DATA
  1000    CONTINUE

! =============================================================================

! CHECK THE INPUT BUFFER
  IF(itemsi > 0)THEN

!   INPUT DATA IS PRESENT
!   ---------------------

!   COMPUTE M-CODES FROM CELL-CENTRE COORDINATES
!   --------------------------------------------
!   AND GET THE LOCAL MAX LEVEL
    nlvloc = 0
    IF(ndims == 3)THEN
      icelli = ipntli
      DO icello = ipntlo, ifinro
        mlevel = nlevei(icelli)
        nlvloc = MAX(nlvloc,mlevel)
        mx = nint(xcenti(icelli)/hcsizi(mlevel) - half)
        my = nint(ycenti(icelli)/hcsizi(mlevel) - half)
        mz = nint(zcenti(icelli)/hcsizi(mlevel) - half)
        CALL mcxyzc(mcrun,mlevel,mx,my,mz)
        CALL mcstor(mcrun,nmcode,nsizmx,icello)
        icelli = icelli + 1
      END DO
    END IF
    IF(ndims == 2)THEN
      icelli = ipntli
      DO icello = ipntlo, ifinro
        mlevel = nlevei(icelli)
        nlvloc = MAX(nlvloc,mlevel)
        mx = nint(xcenti(icelli)/hcsizi(mlevel) - half)
        my = nint(ycenti(icelli)/hcsizi(mlevel) - half)
        mz = 0
        CALL mcxyzc(mcrun,mlevel,mx,my,mz)
        CALL mcstor(mcrun,nmcode,nsizmx,icello)
        icelli = icelli + 1
      END DO
    END IF
    IF(ndims == 1)THEN
      icelli = ipntli
      DO icello = ipntlo, ifinro
        mlevel = nlevei(icelli)
        nlvloc = MAX(nlvloc,mlevel)
        mx = nint(xcenti(icelli)/hcsizi(mlevel) - half)
        my = 0
        mz = 0
        CALL mcxyzc(mcrun,mlevel,mx,my,mz)
        CALL mcstor(mcrun,nmcode,nsizmx,icello)
        icelli = icelli + 1
      END DO
    END IF

!   CHECK HIGHEST M-CODES IN THE OUTPUT PARTITION
    WRITE(6,*)ncello,ifinro,nofset
    IF((ncello-ifinro) <= nofset)THEN

!     ENSURE THAT HIGHEST M-CODE LIES ON AN OCTANT BOUNDARY
!     FOR ALL LEVELS HIGHER THAN THE BASE LEVEL
      icello = ifinro
      2000          CONTINUE
      CALL mcrtrv(mcrun,nmcode,nsizmx,icello)
      CALL mcglvl(mcrun,mlevel)
      IF(mlevel > nblevi)THEN
        CALL mcgocr(mcrun,moctnt)
        IF(moctnt /= nofset)THEN
          icello = icello - 1
          IF(icello > 0)GO TO 2000
        END IF
      END IF
!       END OF LOOP 2000
      ifinro = MAX(icello,0)
      ncello = ifinro
      itemso = ifinro - ipntlo + 1
    END IF
!   CHECK HIGHEST M-CODES IN THE OUTPUT PARTITION

!   COPY INPUT DATA INTO THE OUTPUT BUFFER
    icelli = ipntli
    DO icello = ipntlo, ifinro
      nleveo(icello) = nlevei(icelli)
      xcento(icello) = xcenti(icelli)
      ycento(icello) = ycenti(icelli)
      zcento(icello) = zcenti(icelli)
      sruno(icello) = sruni(icelli)
      druno(icello) = druni(icelli)
      eruno(icello) = eruni(icelli)
      uruno(1,icello) = uruni(1,icelli)
      uruno(2,icello) = uruni(2,icelli)
      uruno(3,icello) = uruni(3,icelli)
      DO jspec = 1,nspeci
        yruno(jspec,icello) = yruni(jspec,icelli)
      END DO
      icelli = icelli + 1
    END DO
    ipntli = icelli
!   IPNTRI HAS NOT CHANGED
    itemsi = ipntri - ipntli + 1
    ipntlo = ipntlo + itemso
    ipntro = ipntro + itemso

  END IF
! CHECK THE INPUT BUFFER

! =============================================================================

! CHECK THE OUTPUT BUFFER
  IF(ipntro < ncello)THEN

!   OUTPUT BUFFER IS NOT FULL
!   -------------------------

!   CHECK THAT ALL INPUT DATA HAS BEEN TRANSFERRED
    IF(ipntri /= ipntli-1)THEN
      WRITE(6,*)'Warning: error in input data transfer'
      WRITE(6,*)iproco,iproci,ipntli,ipntri
    END IF

!   READ ANOTHER INPUT FILE

!   CHECK INPUT PROCESSOR INDEX
    IF(iproci < npromi)THEN

!     READ ANOTHER INPUT FILE
      iproci = iproci + 1

!     BUILD THE FILENAME
      WRITE(fnproc,'(I6.6)')iproci
      fndmpi = pndmpi//fnproc//fnflag//pnxdat
      WRITE(6,'(A)')fndmpi

!     CHECK INPUT FORMAT
      IF(ndfmti == 0)THEN

!       UNFORMATTED DUMP INPUT
        OPEN(UNIT=ncdmpi,FILE=fndmpi,STATUS='OLD', FORM='UNFORMATTED')
        REWIND(ncdmpi)

        READ(ncdmpi)irproc,nrproc
        READ(ncdmpi)xgphyi,ygphyi,zgphyi
        READ(ncdmpi)hcsizi(0),nblevi,nlevli,ncelli,nspeci
        READ(ncdmpi)etimei,tstepi,erroli,errldi,igtimi,intimi
        READ(ncdmpi)(nlevei(icello),icello=1,ncelli)
        READ(ncdmpi)(xcenti(icello),icello=1,ncelli)
        READ(ncdmpi)(ycenti(icello),icello=1,ncelli)
        READ(ncdmpi)(zcenti(icello),icello=1,ncelli)
        READ(ncdmpi)(sruni(icello),icello=1,ncelli)
        READ(ncdmpi)(druni(icello),icello=1,ncelli)
        READ(ncdmpi)(eruni(icello),icello=1,ncelli)
        READ(ncdmpi)(uruni(1,icello),icello=1,ncelli)
        READ(ncdmpi)(uruni(2,icello),icello=1,ncelli)
        READ(ncdmpi)(uruni(3,icello),icello=1,ncelli)
        DO jspec = 1,nspeci
          READ(ncdmpi)(yruni(jspec,icello),icello=1,ncelli)
        END DO

        CLOSE(ncdmpi)

      ELSE

!       FORMATTED DUMP INPUT
        OPEN(UNIT=ncdmpi,FILE=fndmpi,STATUS='OLD', FORM='FORMATTED')
        REWIND(ncdmpi)

        READ(ncdmpi,*)irproc,nrproc
        READ(ncdmpi,*)xgphyi,ygphyi,zgphyi
        READ(ncdmpi,*)hcsizi(0),nblevi,nlevli,ncelli,nspeci
        READ(ncdmpi,*)etimei,tstepi,erroli,errldi,igtimi,intimi
        READ(ncdmpi,*)(nlevei(icello),icello=1,ncelli)
        READ(ncdmpi,*)(xcenti(icello),icello=1,ncelli)
        READ(ncdmpi,*)(ycenti(icello),icello=1,ncelli)
        READ(ncdmpi,*)(zcenti(icello),icello=1,ncelli)
        READ(ncdmpi,*)(sruni(icello),icello=1,ncelli)
        READ(ncdmpi,*)(druni(icello),icello=1,ncelli)
        READ(ncdmpi,*)(eruni(icello),icello=1,ncelli)
        READ(ncdmpi,*)(uruni(1,icello),icello=1,ncelli)
        READ(ncdmpi,*)(uruni(2,icello),icello=1,ncelli)
        READ(ncdmpi,*)(uruni(3,icello),icello=1,ncelli)
        DO jspec = 1,nspeci
          READ(ncdmpi,*)(yruni(jspec,icello),icello=1,ncelli)
        END DO

        CLOSE(ncdmpi)

      END IF
!     CHECK INPUT FORMAT

!     LAST INPUT FILE FLAG
      IF(iproci == npromi)flasti = .true.

!     UPDATED ESTIMATE OF AVERAGE PARALLEL PARTITION SIZE ON INPUT
      rnceli = rnceli*REAL(iproci) + REAL(ncelli)
      rnceli = rnceli/REAL(iproci+1)

!     UPDATED ESTIMATE OF AVERAGE PARALLEL PARTITION SIZE ON OUTPUT
      rncelo = rnceli*rratio
      ncello = nint(rncelo)

!     RESET DATA POINTERS
      ipntli = 1
      ipntri = ncelli
      itemsi = ipntri - ipntli + 1
      ifinro = ipntlo + itemsi - 1
      IF(flasti.AND.flasto)ncello = ifinro
      ifinro = MIN(ncello,ifinro)
      itemso = ifinro - ipntlo + 1

    END IF
!   CHECK INPUT PROCESSOR INDEX

  END IF
! CHECK THE OUTPUT BUFFER

! =============================================================================

! GO BACK TO START OF LOOP OVER INPUT DATA
  IF(ipntro < ncello)GO TO 1000

! END OF LOOP 1000 OVER INPUT DATA

! =============================================================================

! OUTPUT BUFFER IS FULL
! ---------------------

! COPY THE GLOBAL DATA ITEMS
  xgphyo = xgphyi
  ygphyo = ygphyi
  zgphyo = zgphyi
  hcsizo(0) = hcsizi(0)
  nblevo = nblevi
  nlevlo = nlevli
  nspeco = nspeci
  etimeo = etimei
  tstepo = tstepi
  errolo = erroli
  errldo = errldi
  igtimo = igtimi
  intimo = intimi

! BUILD THE OUTPUT FILENAME
  WRITE(fnproc,'(I6.6)')iproco
  fndmpo = pndmpo//fnproc//fnflag//pnxdat
  WRITE(6,'(A)')fndmpo

! WRITE THE OUTPUT DATA FILE
  IF(ndfmto == 0)THEN

!   UNFORMATTED DUMP OUTPUT
    OPEN(UNIT=ncdmpo,FILE=fndmpo,STATUS='UNKNOWN', FORM='UNFORMATTED')
    REWIND(ncdmpo)

    WRITE(ncdmpo)iproco,nproco
    WRITE(ncdmpo)xgphyo,ygphyo,zgphyo
    WRITE(ncdmpo)hcsizo(0),nblevo,nlevlo,ncello,nspeco
    WRITE(ncdmpo)etimeo,tstepo,errolo,errldo,igtimo,intimo
    WRITE(ncdmpo)(nleveo(icello),icello=1,ncello)
    WRITE(ncdmpo)(xcento(icello),icello=1,ncello)
    WRITE(ncdmpo)(ycento(icello),icello=1,ncello)
    WRITE(ncdmpo)(zcento(icello),icello=1,ncello)
    WRITE(ncdmpo)(sruno(icello),icello=1,ncello)
    WRITE(ncdmpo)(druno(icello),icello=1,ncello)
    WRITE(ncdmpo)(eruno(icello),icello=1,ncello)
    WRITE(ncdmpo)(uruno(1,icello),icello=1,ncello)
    WRITE(ncdmpo)(uruno(2,icello),icello=1,ncello)
    WRITE(ncdmpo)(uruno(3,icello),icello=1,ncello)
    DO jspec = 1,nspeco
      WRITE(ncdmpo)(yruno(jspec,icello),icello=1,ncello)
    END DO

    CLOSE(ncdmpo)

  ELSE

!   FORMATTED DUMP
    OPEN(UNIT=ncdmpo,FILE=fndmpo,STATUS='UNKNOWN', FORM='FORMATTED')
    REWIND(ncdmpo)

    WRITE(ncdmpo,*)iproco,nproco
    WRITE(ncdmpo,*)xgphyo,ygphyo,zgphyo
    WRITE(ncdmpo,*)hcsizo(0),nblevo,nlevlo,ncello,nspeco
    WRITE(ncdmpo,*)etimeo,tstepo,errolo,errldo,igtimo,intimo
    WRITE(ncdmpo,*)(nleveo(icello),icello=1,ncello)
    WRITE(ncdmpo,*)(xcento(icello),icello=1,ncello)
    WRITE(ncdmpo,*)(ycento(icello),icello=1,ncello)
    WRITE(ncdmpo,*)(zcento(icello),icello=1,ncello)
    WRITE(ncdmpo,*)(sruno(icello),icello=1,ncello)
    WRITE(ncdmpo,*)(druno(icello),icello=1,ncello)
    WRITE(ncdmpo,*)(eruno(icello),icello=1,ncello)
    WRITE(ncdmpo,*)(uruno(1,icello),icello=1,ncello)
    WRITE(ncdmpo,*)(uruno(2,icello),icello=1,ncello)
    WRITE(ncdmpo,*)(uruno(3,icello),icello=1,ncello)
    DO jspec = 1,nspeco
      WRITE(ncdmpo,*)(yruno(jspec,icello),icello=1,ncello)
    END DO

    CLOSE(ncdmpo)

  END IF
! WRITE THE OUTPUT DATA FILE

END DO
! END OF LOOP OVER NEW DUMP FILES

! =============================================================================


STOP
END PROGRAM hamorf
