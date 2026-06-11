SUBROUTINE parbin

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! PARBIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-JUN-2008:  CREATED
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 23-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 03-APR-2025:  RSC BUG FIX INITIAL LOAD BALANCING

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CARRIES OUT PARALLEL LOAD-BALANCING
! DURING INITIALISATION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
INTEGER :: mcmsiz,mparay
PARAMETER(mcmsiz = 10000, mparay = 20000)
INTEGER :: mpsngl,notag
PARAMETER(mpsngl = 1,notag = 0)
DOUBLE PRECISION :: gimtol,girtol
PARAMETER(gimtol = 1.0D-2, girtol = 1.0D-6)
INTEGER :: ngimax
PARAMETER(ngimax = 1000)


! FUNCTION
! ========
DOUBLE PRECISION :: ranunp
EXTERNAL ranunp


! LOCAL DATA
! ==========
DOUBLE PRECISION :: gimbal,gimbav,gimmax,gimold
INTEGER(KIND=int64) :: mcmlo(mcmsiz),mcmhi(mcmsiz)
INTEGER(KIND=int64) :: mcrun
INTEGER :: ncello,ncelhi,ndiflo,ndifhi,nmovlo,nmovhi
INTEGER :: nrcvlo,nrcvhi,nsndlo,nsndhi
INTEGER :: idest
INTEGER :: iseed
INTEGER :: icount,nstart,nncop1,nend
INTEGER :: jlevel,joctnt


! BEGIN
! =====

! =============================================================================

! TAKE ACTION ONLY IF THERE IS MORE THAN ONE PROCESSOR
IF(nproc > 1)THEN

! =============================================================================

! INITIALISE RANDOM NUMBER GENERATOR
  iseed = iproc
  CALL raninp(iseed)

! =============================================================================

! MAIN LOAD-BALANCING LOOP
  gimold = zero
  icount = 1
  DO WHILE (icount <= ngimax)

!   UPDATE NEAREST-NEIGHBOUR INFORMATION
!   ------------------------------------
    ncello = 0
    ncelhi = 0
    ndiflo = 0
    ndifhi = 0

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

!   BUFFER UP M-CODES
!   -----------------
!   NOTE THAT A POSITIVE VALUE OF NDIFLO OR NDIFHI
!   INDICATES AN EXCESS ON THE LOCAL PROCESSOR RELATIVE TO ITS NEIGHBOUR
    nncop1 = nncode + 1

!   HIGH END
    IF(ndifhi > 0)THEN

!     NUMBER OF M-CODES TO MOVE
!     MAX OF HALF THE DIFFERENCE
      nmovhi = ndifhi/2
      nmovhi = MIN(nmovhi,mcmsiz)

!     SPECIAL CASE: DIFFERENCE OF ONE CELL
      IF(ndifhi == 1)nmovhi = nint(ranunp(iseed))

!     ENSURE THAT LOWEST TRANFERRED M-CODE LIES ON AN OCTANT BOUNDARY
!     FOR ALL LEVELS HIGHER THAN THE BASE LEVEL
!     RSC 03-APR-2025 BUG FIX INITIAL LOAD BALANCING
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

    END IF

!   LOW END
    IF(ndiflo > 0)THEN

!     NUMBER OF M-CODES TO MOVE
!     MAX OF HALF THE DIFFERENCE
      nmovlo = ndiflo/2
      nmovlo = MIN(nmovlo,mcmsiz)

!     SPECIAL CASE: DIFFERENCE OF ONE CELL
      IF(ndiflo == 1)nmovlo = nint(ranunp(iseed))

!     ENSURE THAT HIGHEST TRANFERRED M-CODE LIES ON AN OCTANT BOUNDARY
!     FOR ALL LEVELS HIGHER THAN THE BASE LEVEL
!     RSC 03-APR-2025 BUG FIX INITIAL LOAD BALANCING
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

    END IF

!   ===========================================================================

!   MOVE M-CODES
!   ------------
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
        ELSE IF(ndifhi < 0)THEN
          CALL p_rcvi(nrcvhi,mpsngl,idest,notag)
          CALL p_rcvm(mcmhi, mparay,idest,notag)
        END IF
      END IF
!     EXCHANGE TO THE LEFT
      IF(iproc > 0)THEN
        idest = iproc-1
        IF(ndiflo > 0)THEN
          CALL p_sndi(nmovlo,mpsngl,mpsngl,idest,notag)
          CALL p_sndm(mcmlo, mparay,nsndlo,idest,notag)
        ELSE IF(ndiflo < 0)THEN
          CALL p_rcvi(nrcvlo,mpsngl,idest,notag)
          CALL p_rcvm(mcmlo, mparay,idest,notag)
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
        ELSE IF(ndiflo > 0)THEN
          CALL p_sndi(nmovlo,mpsngl,mpsngl,idest,notag)
          CALL p_sndm(mcmlo, mparay,nsndlo,idest,notag)
        END IF
      END IF
!     EXCHANGE TO THE RIGHT
      IF(iproc < nprm1)THEN
        idest = iproc+1
        IF(ndifhi < 0)THEN
          CALL p_rcvi(nrcvhi,mpsngl,idest,notag)
          CALL p_rcvm(mcmhi, mparay,idest,notag)
        ELSE IF(ndifhi > 0)THEN
          CALL p_sndi(nmovhi,mpsngl,mpsngl,idest,notag)
          CALL p_sndm(mcmhi, mparay,nsndhi,idest,notag)
        END IF
      END IF

    END IF

!   ===========================================================================

!   UNBUFFER M-CODES
!   ----------------
    IF(nrcvlo > 0)THEN

!     SHIFT M-CODES RIGHT
      nend = 1
      CALL mcshft(nmcode,nsizmx,nncode,nrcvlo,nend)
      nncode = nncode + nrcvlo

!     FILL LOW END WITH M-CODES
      nstart = 1
      CALL mcmtor(mcmlo,mcmsiz,nmcode,nsizmx,nstart,nrcvlo)

    END IF

    IF(nrcvhi > 0)THEN

!     FILL HIGH END WITH M-CODES
      nstart = nncode + 1
      nncode = nncode + nrcvhi
      CALL mcmtor(mcmhi,mcmsiz,nmcode,nsizmx,nstart,nncode)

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
    CALL erhand('PARBIN', 'load balancing failed to converge.',2)
  END IF

! =============================================================================

END IF

! =============================================================================


RETURN
END SUBROUTINE parbin
