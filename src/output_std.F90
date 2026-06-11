SUBROUTINE output

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! OUTPUT
! ======

! AUTHOR
! ------
! R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-JUN-2008:  CREATED
! 19-JUN-2020:  RSC BUG FIX ORDERING OF RK TIMESTEPS
! 26-JUN-2020:  RSC/LHC INTRODUCE THIRD FOURIER-SPACE DIMENSION
! 08-NOV-2020:  RSC UPDATED REPORTING OF CELLS, STENCILS AND FACES
! 06-MAR-2022:  RSC BUG FIX STENCIL AVERAGE
! 22-AUG-2024:  RSC UPDATE FIND EOF

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! PROCESSES THE RESULTS

! FILES: REPORT FILE         - UNIT NCREPT - NAME FNREPT  - FORMATTED
!        DUMP OUTPUT FILES   - UNIT NCDMPO - NAMES FNDMPO - UN/FORMATTED
!        DUMP BC FILE        - UNIT NCBCIO - NAME FNBCIO  - UN/FORMATTED
!        STATISTICS FILE     - UNIT NCSTAT - NAME FNSTAT  - FORMATTED
!        T-STEP HISTORY FILE - UNIT NCTIME - NAME FNTIME  - FORMATTED

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: tout(nsizmx),pout(nsizmx)
DOUBLE PRECISION :: rnstat(nrngmx)
DOUBLE PRECISION :: rsarcv(npromx)
DOUBLE PRECISION :: rstnsz,rstnav
DOUBLE PRECISION :: rsarlo,rsarhi
INTEGER :: nccrcv(npromx),nncrcv(npromx),nhcrcv(npromx)
INTEGER :: nslrcv(npromx),nshrcv(npromx)
INTEGER :: nefrcv(npromx)
INTEGER :: nccrlo,nccrhi,nncrlo,nncrhi,nhcrlo,nhcrhi
INTEGER :: nccplo,nccphi,nncplo,nncphi,nhcplo,nhcphi
INTEGER :: nslrlo,nshrhi
INTEGER :: nslplo,nshphi,nsaplo,nsaphi
INTEGER :: nstnlo,nstnhi,nstnsz
INTEGER :: nefrlo,nefrhi
INTEGER :: nefplo,nefphi
INTEGER :: nctotl,nrtotl,nhtotl
INTEGER :: jcell,jrncel,jspec,jproc,jcomp,jtime,njtime
INTEGER :: iklist
INTEGER :: idrept
CHARACTER (LEN=4) :: pnflag


! BEGIN
! =====

! =============================================================================

! FULL DUMP OUTPUT
! ================
IF(MOD(itime,ntdump) == 0)THEN

! CARRY OUT A FULL DUMP
! ---------------------

! SELECT DUMP FORMAT
  IF(ndofmt == 0)THEN

!   UNFORMATTED DUMP

!   USE THE DUMP FILE INDICATED BY IDFLAG
    OPEN(UNIT=ncdmpo,FILE=fndmpo(idflag+1),STATUS='OLD', FORM='UNFORMATTED')
    REWIND(ncdmpo)

    WRITE(ncdmpo)iproc,nproc
    WRITE(ncdmpo)xgphyr,ygphyr,zgphyr
    WRITE(ncdmpo)hcsize(0),nblevl,nlevl,ncell,nspec
    WRITE(ncdmpo)etime,tstep,errold,errldr
    WRITE(ncdmpo)(nlevel(jcell),jcell=1,ncell)
    WRITE(ncdmpo)(xyzcen(1,jcell),jcell=1,ncell)
    WRITE(ncdmpo)(xyzcen(2,jcell),jcell=1,ncell)
    WRITE(ncdmpo)(xyzcen(3,jcell),jcell=1,ncell)
    WRITE(ncdmpo)(srun(jcell),jcell=1,ncell)
    WRITE(ncdmpo)(drun(jcell),jcell=1,ncell)
    WRITE(ncdmpo)(erun(jcell),jcell=1,ncell)
    WRITE(ncdmpo)(urun(1,jcell),jcell=1,ncell)
    WRITE(ncdmpo)(urun(2,jcell),jcell=1,ncell)
    WRITE(ncdmpo)(urun(3,jcell),jcell=1,ncell)
    DO jspec = 1,nspec
      WRITE(ncdmpo)(yrun(jspec,jcell),jcell=1,ncell)
    END DO

    CLOSE(ncdmpo)

  ELSE

!   FORMATTED DUMP

!   USE THE DUMP FILE INDICATED BY IDFLAG
    OPEN(UNIT=ncdmpo,FILE=fndmpo(idflag+1),STATUS='OLD', FORM='FORMATTED')
    REWIND(ncdmpo)

    WRITE(ncdmpo,*)iproc,nproc
    WRITE(ncdmpo,*)xgphyr,ygphyr,zgphyr
    WRITE(ncdmpo,*)hcsize(0),nblevl,nlevl,ncell,nspec
    WRITE(ncdmpo,*)etime,tstep,errold,errldr
    WRITE(ncdmpo,*)(nlevel(jcell),jcell=1,ncell)
    WRITE(ncdmpo,*)(xyzcen(1,jcell),jcell=1,ncell)
    WRITE(ncdmpo,*)(xyzcen(2,jcell),jcell=1,ncell)
    WRITE(ncdmpo,*)(xyzcen(3,jcell),jcell=1,ncell)
    WRITE(ncdmpo,*)(srun(jcell),jcell=1,ncell)
    WRITE(ncdmpo,*)(drun(jcell),jcell=1,ncell)
    WRITE(ncdmpo,*)(erun(jcell),jcell=1,ncell)
    WRITE(ncdmpo,*)(urun(1,jcell),jcell=1,ncell)
    WRITE(ncdmpo,*)(urun(2,jcell),jcell=1,ncell)
    WRITE(ncdmpo,*)(urun(3,jcell),jcell=1,ncell)
    DO jspec = 1,nspec
      WRITE(ncdmpo,*)(yrun(jspec,jcell),jcell=1,ncell)
    END DO

    CLOSE(ncdmpo)

  END IF

  idtime = itime
  idrept = idflag
  idflag = MOD(idflag+1,2)

END IF
! FULL DUMP OUTPUT

! =============================================================================

! DUMP BC INFORMATION AS REQUIRED
! ===============================
IF(MOD(itime,ntdump) == 0)THEN

! TURBULENT INLET VELOCITY DATA TO BC I/O FILE
  IF(flntrb)THEN

    IF(iproc == 0)THEN

!     SAVE THE STATUS OF THE GAUSSIAN RANDOM NUMBER GENERATOR
      CALL rangeb(rnstat)

      IF(ndofmt == 0)THEN

!       UNFORMATTED DUMP
        OPEN(UNIT=ncbcio,FILE=fnbcio,FORM='UNFORMATTED')
        REWIND(ncbcio)
        WRITE(ncbcio)nklist
        WRITE(ncbcio)kmlist
        WRITE(ncbcio)rnstat
        WRITE(ncbcio)suppre
        WRITE(ncbcio)suppim
        WRITE(ncbcio)supmre
        WRITE(ncbcio)supmim
        WRITE(ncbcio)sumpre
        WRITE(ncbcio)sumpim
        WRITE(ncbcio)summre
        WRITE(ncbcio)summim
        CLOSE(ncbcio)

      ELSE

!       FORMATTED DUMP
        OPEN(UNIT=ncbcio,FILE=fnbcio,FORM='FORMATTED')
        REWIND(ncbcio)
        WRITE(ncbcio,*)nklist
        WRITE(ncbcio,*)(kmlist(1,iklist),iklist=1,nklist)
        WRITE(ncbcio,*)(kmlist(2,iklist),iklist=1,nklist)
        WRITE(ncbcio,*)(kmlist(3,iklist),iklist=1,nklist)
        WRITE(ncbcio,*)(rnstat(iklist),iklist=1,nrngmx)
        DO jcomp = 1, ncomp
          WRITE(ncbcio,*)(suppre(jcomp,iklist),iklist=1,nklist)
          WRITE(ncbcio,*)(suppim(jcomp,iklist),iklist=1,nklist)
          WRITE(ncbcio,*)(supmre(jcomp,iklist),iklist=1,nklist)
          WRITE(ncbcio,*)(supmim(jcomp,iklist),iklist=1,nklist)
          WRITE(ncbcio,*)(sumpre(jcomp,iklist),iklist=1,nklist)
          WRITE(ncbcio,*)(sumpim(jcomp,iklist),iklist=1,nklist)
          WRITE(ncbcio,*)(summre(jcomp,iklist),iklist=1,nklist)
          WRITE(ncbcio,*)(summim(jcomp,iklist),iklist=1,nklist)
        END DO
        CLOSE(ncbcio)

      END IF

    END IF

  END IF

END IF

! =============================================================================

! REPORT OUTPUT
! =============
! RSC UPDATED REPORTING OF CELLS, STENCILS AND FACES
IF(MOD(itime,ntrept) == 0)THEN

! REPORT ON ONE PROCESSOR ONLY
  IF(iproc == 0)THEN

    OPEN(UNIT=ncrept,FILE=fnrept,STATUS='OLD',FORM='FORMATTED')

!   FIND EOF
    DO
      READ(ncrept,9000,END=2000)
    END DO
    2000 BACKSPACE(ncrept)

!   TIME STEP REPORT
    WRITE(ncrept,9100)itime
    WRITE(ncrept,9110)etime,tstep

    IF(idtime >= 0)THEN

!     LATEST DUMP REPORT
      WRITE(ncrept,9120)idtime,idrept
      idtime = -1

    END IF
    WRITE(ncrept,*)

  END IF
! REPORT ON ONE PROCESSOR ONLY

! -----------------------------------------------------------------------------

! CHECK ADAPTION FLAG
  IF(fladpm)THEN

!   CHECK INTERVAL FOR ADAPTION
    IF(MOD(itime,ntmint) == 0)THEN
!    IF(pcsqrd > 3.0D-2*pcnrmd)THEN
!    IF((pcsqrd > 2.0D-2).OR.(pcsqrd < 1.0D-2))THEN

!     GATHER CELL INFO
      CALL p_gthi(ncell,1,nccrcv,npromx)
      CALL p_gthi(nrcell,1,nncrcv,npromx)
      CALL p_gthi(ncelhw,1,nhcrcv,npromx)

!     GATHER STENCIL INFO
      nstnlo = nosstn(1)
      nstnhi = nstnlo
!     RSC BUG FIX STENCIL AVERAGE
      rstnav = zero
      DO jcell = 1, ncell
        nstnsz = nosstn(jcell)
        nstnlo = MIN(nstnlo,nstnsz)
        nstnhi = MAX(nstnhi,nstnsz)
        rstnsz = REAL(nstnsz)
        rstnav = rstnav + rstnsz
      END DO
      DO jrncel = 1, nrncel
        jcell = nrnloc(jrncel)
        nstnsz = nosstn(jcell)
        nstnlo = MIN(nstnlo,nstnsz)
        nstnhi = MAX(nstnhi,nstnsz)
        rstnsz = REAL(nstnsz)
        rstnav = rstnav + rstnsz
      END DO
      rstnav = rstnav/REAL(ncell+nrncel)
      CALL p_gthi(nstnlo,1,nslrcv,npromx)
      CALL p_gthi(nstnhi,1,nshrcv,npromx)
      CALL p_gthr(rstnav,1,rsarcv,npromx)

!     GATHER CELL FACE HASH TABLE INFO
      CALL p_gthi(iefhwm,1,nefrcv,npromx)

!     -------------------------------------------------------------------------

!     LOWEST PROCESSOR ONLY
      IF(iproc == 0)THEN

!       PROCESS CELL INFO
        nccrlo = nccrcv(1)
        nccrhi = nccrcv(1)
        nncrlo = nncrcv(1)
        nncrhi = nncrcv(1)
        nhcrlo = nhcrcv(1)
        nhcrhi = nhcrcv(1)
        nccplo = 1
        nccphi = 1
        nncplo = 1
        nncphi = 1
        nhcplo = 1
        nhcphi = 1
        DO jproc = 1, nproc
          IF(nccrcv(jproc) < nccrlo)THEN
            nccrlo = nccrcv(jproc)
            nccplo = jproc
          END IF
          IF(nccrcv(jproc) > nccrhi)THEN
            nccrhi = nccrcv(jproc)
            nccphi = jproc
          END IF
          IF(nncrcv(jproc) < nncrlo)THEN
            nncrlo = nncrcv(jproc)
            nncplo = jproc
          END IF
          IF(nncrcv(jproc) > nncrhi)THEN
            nncrhi = nncrcv(jproc)
            nncphi = jproc
          END IF
          IF(nhcrcv(jproc) < nhcrlo)THEN
            nhcrlo = nhcrcv(jproc)
            nhcplo = jproc
          END IF
          IF(nhcrcv(jproc) > nhcrhi)THEN
            nhcrhi = nhcrcv(jproc)
            nhcphi = jproc
          END IF
        END DO
!       PROCESS CELL INFO

!       PROCESS STENCIL INFO
        nslrlo = nslrcv(1)
        nshrhi = nshrcv(1)
        rsarlo = rsarcv(1)
        rsarhi = rsarcv(1)
        nslplo = 1
        nshphi = 1
        nsaplo = 1
        nsaphi = 1
        DO jproc = 1, nproc
          IF(nslrcv(jproc) < nslrlo)THEN
            nslrlo = nslrcv(jproc)
            nslplo = jproc
          END IF
          IF(nshrcv(jproc) > nshrhi)THEN
            nshrhi = nshrcv(jproc)
            nshphi = jproc
          END IF
          IF(rsarcv(jproc) < rsarlo)THEN
            rsarlo = rsarcv(jproc)
            nsaplo = jproc
          END IF
          IF(rsarcv(jproc) > rsarhi)THEN
            rsarhi = rsarcv(jproc)
            nsaphi = jproc
          END IF
        END DO
!       PROCESS STENCIL INFO

!       PROCESS CELL FACE HASH TABLE INFO
        nefrlo = nefrcv(1)
        nefrhi = nefrcv(1)
        nefplo = 1
        nefphi = 1
        DO jproc = 1, nproc
          IF(nefrcv(jproc) < nefrlo)THEN
            nefrlo = nefrcv(jproc)
            nefplo = jproc
          END IF
          IF(nefrcv(jproc) > nefrhi)THEN
            nefrhi = nefrcv(jproc)
            nefphi = jproc
          END IF
        END DO
!       PROCESS CELL FACE HASH TABLE INFO

!       -----------------------------------------------------------------------

!       CELL REPORT
        WRITE(ncrept,9200)nccrlo,nccplo
        WRITE(ncrept,9210)nccrhi,nccphi
        WRITE(ncrept,9220)nncrlo,nncplo
        WRITE(ncrept,9230)nncrhi,nncphi
        WRITE(ncrept,9240)nhcrlo,nhcplo
        WRITE(ncrept,9250)nhcrhi,nhcphi
        WRITE(ncrept,*)
        nctotl = 0
        nrtotl = 0
        DO jproc = 1, nproc
          nctotl = nctotl + nccrcv(jproc)
          nrtotl = nrtotl + nncrcv(jproc)
        END DO
        nhtotl = nctotl + nrtotl
        WRITE(ncrept,9260)
        WRITE(ncrept,9270)nctotl,nrtotl,nhtotl
        WRITE(ncrept,*)

!       STENCIL REPORT
        WRITE(ncrept,9300)nslrlo,nslplo
        WRITE(ncrept,9310)nshrhi,nshphi
        WRITE(ncrept,9320)rsarlo,nsaplo
        WRITE(ncrept,9330)rsarhi,nsaphi
        WRITE(ncrept,*)

!       CELL FACE HASH TABLE REPORT
        WRITE(ncrept,9400)nefrlo,nefplo
        WRITE(ncrept,9410)nefrhi,nefphi
        WRITE(ncrept,*)

!       -----------------------------------------------------------------------

      END IF
!     LOWEST PROCESSOR ONLY

    END IF
!   CHECK INTERVAL FOR ADAPTION

  END IF
! CHECK ADAPTION FLAG

! -----------------------------------------------------------------------------

! CLOSE THE REPORT FILE
  CLOSE(ncrept)

! -----------------------------------------------------------------------------

END IF
! REPORT OUTPUT

! =============================================================================

! RESULTS OUTPUT
! ==============
IF(MOD(itime,ntreso) == 0)THEN

! WRITE OUT THE RESULTS
! ---------------------

! CONSTRUCT RESULTS OUTPUT FILENAME
  WRITE(pnflag,'(I4.4)')irflag
  fnreso = fnrest//fnproc//pnflag//fnxres

! COMPUTE TEMPERATURE AND PRESSURE FOR RESULTS OUTPUT
  CALL tempop(tout,pout)

! RESULTS OUTPUT FOR 1D PROBLEMS
  CALL reso1d(tout,pout)

! RESULTS OUTPUT FORMAT
  IF(nrofmt == 0)THEN

!   UNFORMATTED OUTPUT

!   USE THE OUTPUT FILE INDICATED BY IDFLAG
    OPEN(UNIT=ncreso,FILE=fnreso,STATUS='NEW',FORM='UNFORMATTED')

    WRITE(ncreso)iproc,nproc
    WRITE(ncreso)xgphyr,ygphyr,zgphyr
    WRITE(ncreso)hcsize(0),nblevl,nlevl,ncell,nspec
    WRITE(ncreso)etime,tstep,errold,errldr
    WRITE(ncreso)(nlevel(jcell),jcell=1,ncell)
    WRITE(ncreso)(xyzcen(1,jcell),jcell=1,ncell)
    WRITE(ncreso)(xyzcen(2,jcell),jcell=1,ncell)
    WRITE(ncreso)(xyzcen(3,jcell),jcell=1,ncell)
    WRITE(ncreso)(srun(jcell),jcell=1,ncell)
    WRITE(ncreso)(drun(jcell),jcell=1,ncell)
    WRITE(ncreso)(erun(jcell),jcell=1,ncell)
    WRITE(ncreso)(tout(jcell),jcell=1,ncell)
    WRITE(ncreso)(pout(jcell),jcell=1,ncell)
    WRITE(ncreso)(urun(1,jcell),jcell=1,ncell)
    WRITE(ncreso)(urun(2,jcell),jcell=1,ncell)
    WRITE(ncreso)(urun(3,jcell),jcell=1,ncell)
    DO jspec = 1,nspec
      WRITE(ncreso)(yrun(jspec,jcell),jcell=1,ncell)
    END DO

  ELSE

!   FORMATTED OUTPUT

!   USE THE OUTPUT FILE INDICATED BY IDFLAG
    OPEN(UNIT=ncreso,FILE=fnreso,STATUS='NEW',FORM='FORMATTED')

    WRITE(ncreso,*)iproc,nproc
    WRITE(ncreso,*)xgphyr,ygphyr,zgphyr
    WRITE(ncreso,*)hcsize(0),nblevl,nlevl,ncell,nspec
    WRITE(ncreso,*)etime,tstep,errold,errldr
    WRITE(ncreso,*)(nlevel(jcell),jcell=1,ncell)
    WRITE(ncreso,*)(xyzcen(1,jcell),jcell=1,ncell)
    WRITE(ncreso,*)(xyzcen(2,jcell),jcell=1,ncell)
    WRITE(ncreso,*)(xyzcen(3,jcell),jcell=1,ncell)
    WRITE(ncreso,*)(srun(jcell),jcell=1,ncell)
    WRITE(ncreso,*)(drun(jcell),jcell=1,ncell)
    WRITE(ncreso,*)(erun(jcell),jcell=1,ncell)
    WRITE(ncreso,*)(tout(jcell),jcell=1,ncell)
    WRITE(ncreso,*)(pout(jcell),jcell=1,ncell)
    WRITE(ncreso,*)(urun(1,jcell),jcell=1,ncell)
    WRITE(ncreso,*)(urun(2,jcell),jcell=1,ncell)
    WRITE(ncreso,*)(urun(3,jcell),jcell=1,ncell)
    DO jspec = 1,nspec
      WRITE(ncreso,*)(yrun(jspec,jcell),jcell=1,ncell)
    END DO

  END IF

  CLOSE(ncreso)
  irflag = irflag + 1

END IF
! RESULTS OUTPUT

! =============================================================================

! STATISTICS ON THE FLY
! =====================

! STATISTICS MASTER SWITCH
! ------------------------
IF(ntstat >= 0)THEN

! =============================================================================

! OUTPUT STATISTICS
! =================

! STATISTICS
! ----------
  CALL p_sumi(ncell,nctotl)
  CALL p_sumi(nrcell,nrtotl)

! ON ONE PROCESSOR ONLY
  IF(iproc == 0)THEN

    IF(MOD(itime,ntstat) == 0)THEN

      OPEN(UNIT=ncstat,FILE=fnstat,STATUS='OLD',FORM='FORMATTED')

!     FIND EOF
      DO
        READ(ncstat,*,END=3000)
      END DO
      3000 BACKSPACE(ncstat)

      WRITE(ncstat,*)itime,tstep,nctotl,nrtotl

      CLOSE(ncstat)

    END IF

  END IF

! RESET STORAGE INDEX
  itstat = 0

! =============================================================================

END IF
! STATISTICS MASTER SWITCH

! =============================================================================

! TIME HISTORY MASTER SWITCH
! --------------------------
IF(nttime >= 0)THEN

! ON ONE PROCESSOR ONLY
  IF(iproc == 0)THEN

!   NOT ON THE FIRST TIME STEP
    IF(itime > 0)THEN

!     TIME STEP HISTORY
      ittime = ittime + 1
      itimex(ittime) = itime
      tstepx(ittime) = tstep
      iindix(ittime) = jindic
      ierlox(ittime) = jerloc

      njtime = MIN(nttime,nthsmx)
      IF(ittime == njtime)THEN

        OPEN(UNIT=nctime,FILE=fntime,STATUS='OLD',FORM='FORMATTED')

!       FIND EOF
        DO
          READ(nctime,*,END=4000)
        END DO
        4000 BACKSPACE(nctime)

        DO jtime = 1,njtime
          WRITE(nctime,'(I8,1PE12.4,2I8)')itimex(jtime), tstepx(jtime),  &
              iindix(jtime), ierlox(jtime)
        END DO

        CLOSE(nctime)
        ittime = 0

      END IF

    END IF

  END IF

END IF
! TIME STEP HISTORY

! =============================================================================


RETURN

9000  FORMAT(a)

9100  FORMAT('Time step number: ',i7)
9110  FORMAT('Elapsed time: ',1PE12.4,';',2X,'next time step:',1PE12.4)
9120  FORMAT('Latest dump at t-step: ',i7,'; dump ID: ',i5)

9200  FORMAT(' Min no of interior cells',i10,'  on proc',i10)
9210  FORMAT(' Max no of interior cells',i10,'  on proc',i10)
9220  FORMAT(' Min no of remote cells  ',i10,'  on proc',i10)
9230  FORMAT(' Max no of remote cells  ',i10,'  on proc',i10)
9240  FORMAT(' Min total no of cells   ',i10,'  on proc',i10)
9250  FORMAT(' Max total no of cells   ',i10,'  on proc',i10)
9260  FORMAT(' Global cell counts:  interior      remote       total')
9270  FORMAT(20X,i10,2X,i10,2X,i10)

9300  FORMAT(' Min stencil size   ',i10,'  on proc', i10)
9310  FORMAT(' Max stencil size   ',i10,'  on proc', i10)
9320  FORMAT(' Min av stencil size',f10.2,'  on proc', i10)
9330  FORMAT(' Max av stencil size',f10.2,'  on proc', i10)

9400  FORMAT(' Min cell face hash table size   ',i10,'  on proc', i10)
9410  FORMAT(' Max cell face hash table size   ',i10,'  on proc', i10)

END SUBROUTINE output
