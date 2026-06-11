SUBROUTINE parbal

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! PARBAL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-JUN-2008:  CREATED
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 23-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CARRIES OUT PARALLEL LOAD-BALANCING

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
INTEGER :: mcmsiz,mparay,mdaray
PARAMETER(mcmsiz = 10000, mparay = 20000, mdaray = 250000)
INTEGER :: mpsngl,notag
PARAMETER(mpsngl = 1,notag = 0)
DOUBLE PRECISION :: gimtol,girtol
PARAMETER(gimtol = 1.0D-2, girtol = 1.0D-6)
INTEGER :: ngimax
PARAMETER(ngimax = 1000)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: datalo(mdaray),datahi(mdaray)
DOUBLE PRECISION :: gimbal,gimbav,gimmax,gimold
INTEGER(KIND=int64) :: mcmlo(mcmsiz),mcmhi(mcmsiz)
INTEGER(KIND=int64) :: mcrun
INTEGER :: ncello,ncelhi,ndiflo,ndifhi,nmovlo,nmovhi
INTEGER :: nrcvlo,nrcvhi,nsndlo,nsndhi
INTEGER :: idest
INTEGER :: icount,joctnt,jlevel,nstart,nncop1,nend
INTEGER :: ndatlo,ndathi


! BEGIN
! =====

! =============================================================================

! TAKE ACTION ONLY IF THERE IS MORE THAN ONE PROCESSOR
IF(nproc > 1)THEN

! =============================================================================

! MAIN LOAD-BALANCING LOOP
  gimold = zero
  icount = 1
  DO WHILE (icount <= ngimax)

!   UPDATE NEAREST-NEIGHBOUR INFORMATION
!   ------------------------------------

!   INITIALISE COUNTERS
    ncello = 0
    ncelhi = 0
    ndiflo = 0
    ndifhi = 0
    nmovlo = 0
    nmovhi = 0
    nsndlo = 0
    nsndhi = 0
    ndatlo = 0
    ndathi = 0

    IF(MOD(iproc,2) == 0)THEN

!     EVEN PROCESSORS
!     EXCHANGE TO THE RIGHT
      IF(iproc < nprm1)THEN
        idest = iproc+1
        CALL p_sndi(nncode,mpsngl,mpsngl,idest,notag)
        CALL p_rcvi(ncelhi,mpsngl,idest,notag)
        ndifhi = nncode - ncelhi
      END IF
!     EXCHANGE TO THE LEFT
      IF(iproc > 0)THEN
        idest = iproc-1
        CALL p_sndi(nncode,mpsngl,mpsngl,idest,notag)
        CALL p_rcvi(ncello,mpsngl,idest,notag)
        ndiflo = nncode - ncello
      END IF

    ELSE

!     ODD PROCESSORS
!     EXCHANGE TO THE LEFT
      IF(iproc > 0)THEN
        idest = iproc-1
        CALL p_rcvi(ncello,mpsngl,idest,notag)
        CALL p_sndi(nncode,mpsngl,mpsngl,idest,notag)
        ndiflo = nncode - ncello
      END IF
!     EXCHANGE TO THE RIGHT
      IF(iproc < nprm1)THEN
        idest = iproc+1
        CALL p_rcvi(ncelhi,mpsngl,idest,notag)
        CALL p_sndi(nncode,mpsngl,mpsngl,idest,notag)
        ndifhi = nncode - ncelhi
      END IF

    END IF

!   ===========================================================================

!   BUFFER UP M-CODES AND DATA
!   --------------------------
!   NOTE THAT A POSITIVE VALUE OF NDIFLO OR NDIFHI
!   INDICATES AN EXCESS ON THE LOCAL PROCESSOR RELATIVE TO ITS NEIGHBOUR
    nncop1 = nncode + 1

!   HIGH END

!   NUMBER OF M-CODES TO MOVE
!   MAX OF HALF THE DIFFERENCE
    nmovhi = ndifhi/2
    nmovhi = MIN(nmovhi,mcmsiz)

    IF(nmovhi > 0)THEN

!     ENSURE THAT LOWEST TRANSFERRED M-CODE LIES ON AN OCTANT BOUNDARY
!     FOR ALL LEVELS EXCEPT THE BASE LEVEL
      DO WHILE (nmovhi > 0)
        nstart = nncop1 - nmovhi
        CALL mcrtrv(mcrun,nmcode,nsizmx,nstart)
        CALL mcglvl(mcrun,jlevel)
        IF(jlevel <= nblevl)EXIT
        CALL mcgocr(mcrun,joctnt)
        IF(joctnt == 0)EXIT
        nmovhi = nmovhi - 1
      END DO
      nmovhi = MAX(nmovhi,0)

!     BUFFER UP M-CODES
      CALL mcmtrv(mcmhi,mcmsiz,nmcode,nsizmx,nstart,nncode)
      nncode = nncode - nmovhi
      nsndhi = nmovhi

!     BUFFER UP DATA
      nend = 1
      CALL dbufup(datahi,mdaray,nstart,ncell,ndathi)
      ncell = ncell - nmovhi

    END IF

!   LOW END

!   NUMBER OF M-CODES TO MOVE
!   MAX OF HALF THE DIFFERENCE
    nmovlo = ndiflo/2
    nmovlo = MIN(nmovlo,mcmsiz)

    IF(nmovlo > 0)THEN

!     ENSURE THAT HIGHEST TRANSFERRED M-CODE LIES ON AN OCTANT BOUNDARY
!     FOR ALL LEVELS EXCEPT THE BASE LEVEL
      DO WHILE (nmovlo > 0)
        CALL mcrtrv(mcrun,nmcode,nsizmx,nmovlo)
        CALL mcglvl(mcrun,jlevel)
        IF(jlevel <= nblevl)EXIT
        CALL mcgocr(mcrun,joctnt)
        IF(joctnt == nofset)EXIT
        nmovlo = nmovlo - 1
      END DO
      nmovlo = MAX(nmovlo,0)

!     BUFFER UP M-CODES
      nstart = 1
      CALL mcmtrv(mcmlo,mcmsiz,nmcode,nsizmx,nstart,nmovlo)
      nsndlo = nmovlo

!     SHIFT M-CODES LEFT
      nend = -1
      CALL mcshft(nmcode,nsizmx,nncode,nmovlo,nend)
      nncode = nncode - nmovlo

!     BUFFER UP DATA
      CALL dbufup(datalo,mdaray,nstart,nmovlo,ndatlo)

!     SHIFT DATA LEFT
      CALL dshift(ncell,nmovlo,nend)
      ncell = ncell - nmovlo

    END IF

!   ===========================================================================

!   MOVE M-CODES AND DATA
!   ---------------------
    nrcvlo = 0
    nrcvhi = 0

    IF(MOD(iproc,2) == 0)THEN

!     EVEN PROCESSORS
!     EXCHANGE TO THE RIGHT
      IF(iproc < nprm1)THEN
        idest = iproc+1
        IF(ndifhi > 0)THEN
          CALL p_sndi(nmovhi,mpsngl,mpsngl,idest,notag)
          CALL p_sndm(mcmhi, mparay,nsndhi,idest,notag)
          CALL p_send(datahi,mdaray,ndathi,idest,notag)
        ELSE IF(ndifhi < 0)THEN
          CALL p_rcvi(nrcvhi,mpsngl,idest,notag)
          CALL p_rcvm(mcmhi, mparay,idest,notag)
          CALL p_recv(datahi,mdaray,idest,notag)
        END IF
      END IF
!     EXCHANGE TO THE LEFT
      IF(iproc > 0)THEN
        idest = iproc-1
        IF(ndiflo > 0)THEN
          CALL p_sndi(nmovlo,mpsngl,mpsngl,idest,notag)
          CALL p_sndm(mcmlo, mparay,nsndlo,idest,notag)
          CALL p_send(datalo,mdaray,ndatlo,idest,notag)
        ELSE IF(ndiflo < 0)THEN
          CALL p_rcvi(nrcvlo,mpsngl,idest,notag)
          CALL p_rcvm(mcmlo, mparay,idest,notag)
          CALL p_recv(datalo,mdaray,idest,notag)
        END IF
      END IF

    ELSE

!     ODD PROCESSORS
!     EXCHANGE TO THE LEFT
      IF(iproc > 0)THEN
        idest = iproc-1
        IF(ndiflo < 0)THEN
          CALL p_rcvi(nrcvlo,mpsngl,idest,notag)
          CALL p_rcvm(mcmlo, mparay,idest,notag)
          CALL p_recv(datalo,mdaray,idest,notag)
        ELSE IF(ndiflo > 0)THEN
          CALL p_sndi(nmovlo,mpsngl,mpsngl,idest,notag)
          CALL p_sndm(mcmlo, mparay,nsndlo,idest,notag)
          CALL p_send(datalo,mdaray,ndatlo,idest,notag)
        END IF
      END IF
!     EXCHANGE TO THE RIGHT
      IF(iproc < nprm1)THEN
        idest = iproc+1
        IF(ndifhi < 0)THEN
          CALL p_rcvi(nrcvhi,mpsngl,idest,notag)
          CALL p_rcvm(mcmhi, mparay,idest,notag)
          CALL p_recv(datahi,mdaray,idest,notag)
        ELSE IF(ndifhi > 0)THEN
          CALL p_sndi(nmovhi,mpsngl,mpsngl,idest,notag)
          CALL p_sndm(mcmhi, mparay,nsndhi,idest,notag)
          CALL p_send(datahi,mdaray,ndathi,idest,notag)
        END IF
      END IF

    END IF

!   ===========================================================================

!   UNBUFFER M-CODES AND DATA
!   -------------------------
    IF(nrcvlo > 0)THEN

!     SHIFT M-CODES RIGHT
      nend = 1
      CALL mcshft(nmcode,nsizmx,nncode,nrcvlo,nend)
      nncode = nncode + nrcvlo

!     FILL LOW END WITH M-CODES
      nstart = 1
      CALL mcmtor(mcmlo,mcmsiz,nmcode,nsizmx,nstart,nrcvlo)

!     SHIFT DATA RIGHT
      CALL dshift(ncell,nrcvlo,nend)
      ncell = ncell + nrcvlo

!     FILL LOW END WITH DATA
      CALL dunbuf(datalo,mdaray,nstart,nrcvlo)

    END IF

    IF(nrcvhi > 0)THEN

!     FILL HIGH END WITH M-CODES
      nstart = nncode + 1
      nncode = nncode + nrcvhi
      CALL mcmtor(mcmhi,mcmsiz,nmcode,nsizmx,nstart,nncode)

!     FILL HIGH END WITH DATA
      nstart = ncell + 1
      ncell = ncell + nrcvhi
      CALL dunbuf(datahi,mdaray,nstart,ncell)

    END IF

!   ===========================================================================

!   CHECK CONVERGENCE AND DO IT AGAIN
!   ---------------------------------
    gimbal = REAL(nncode)
    gimbav = gimbal*ovproc
    CALL p_summ(gimbav,gimmax)
    gimbal = ABS(gimbal-gimmax)/gimmax
    CALL p_summ(gimbal,gimmax)

    IF(gimmax <= gimtol)EXIT
    IF(ABS(gimmax-gimold) <= girtol)EXIT

    gimold = gimmax
    icount = icount + 1

  END DO
! END OF MAIN LOAD-BALANCING LOOP

! =============================================================================

! CHECK ERROR CONDITION
  IF(icount > ngimax)THEN
    CALL erhand('PARBAL', 'load balancing failed to converge.',2)
  END IF

! =============================================================================

! REBUILD THE PARTITION INTERVAL TABLE
! ------------------------------------
  CALL mcrtrv(mcrun,nmcode,nsizmx,nncode)
  CALL ptable(mcrun)

! =============================================================================

END IF

! =============================================================================

! REBUILD THE LOCAL OCTREE
CALL retree
CALL releaf

! =============================================================================


RETURN
END SUBROUTINE parbal
