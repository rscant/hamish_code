SUBROUTINE derefn(ninddr,ntrefn,nsphys,n2dref)

! *****************************************************************************

! DEREFN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 12-JUN-2024:  CREATED
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 22-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! DEREFINEMENT OF THE SPATIAL MESH
! CHECKS AND UPDATES THE DEREFINEMENT LIST

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN OUT)             :: ninddr(nsphys)
INTEGER(KIND=int64), INTENT(IN OUT) :: ntrefn(nsphys)
INTEGER, INTENT(IN)                 :: nsphys
INTEGER, INTENT(IN OUT)             :: n2dref


! LOCAL DATA
! ==========
INTEGER :: nindpr(nsizmx)
INTEGER(KIND=int64) :: ntdloc(nocsmx)
INTEGER(KIND=int64) :: mcrun,mcmov
INTEGER :: mmocts(niocmx),mmloct(niocmx)
INTEGER :: nceloc(nocsmx)
INTEGER :: jcell,jface,icpref,icploc,iclocl,icdref
INTEGER :: icbase,iofset,jofset
INTEGER :: iscode,ifcode
INTEGER :: ilevel,mlevel,mlvchk,mlvpar,mocpar
LOGICAL :: flnoct


! BEGIN
! =====

! =============================================================================

! CURRENT DEREFINEMENT LIST IS PROVISIONAL
! ----------------------------------------
icpref = 0

! =============================================================================

! CHECK FOR PRE-EXISTING h-2h TRANSITIONS

! CHECK CELL FACE STATUS
DO icdref = 1, n2dref

  jcell = ninddr(icdref)

  jface = 1
  iscode = nscode(jcell)
  ifcode = 0
  DO WHILE (jface <= nface)
    ifcode = MOD(iscode,nsbase)
    IF(ifcode == n2htoh)EXIT
    jface = jface + 1
    iscode = iscode/nsbase
  END DO

! NEXT-DOOR CELL IS MORE REFINED - NO DEREFINEMENT
  IF(ifcode /= n2htoh)THEN
    icpref = icpref + 1
    nindpr(icpref) = ninddr(icdref)
  END IF

END DO
! END OF CHECK CELL FACE STATUS

! UPDATE DEREFINEMENT LIST
n2dref = icpref
DO icdref = 1, n2dref
  ninddr(icdref) = nindpr(icdref)
END DO

! =============================================================================

! LOOP OVER PROVISIONAL DEREFINEMENT LIST
! ---------------------------------------
icdref = 0
icpref = 0
DO WHILE (icpref < n2dref)

! NEXT ENTRY
  icpref = icpref + 1

! RETRIEVE THE CORRESPONDING M-CODE
  jcell = ninddr(icpref)
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)

! EXTRACT ITS LEVEL AND OCTAL VALUES
  CALL mcglvl(mcrun,mlevel)
  CALL mcci2o(mcrun,mmocts)

! CHECK HIGHEST OCTAL VALUE
  IF(mmocts(mlevel) == 0)THEN

!   POSSIBLE FIRST MEMBER OF A NEW OCTANT
    icbase = icpref
    mlvchk = mlevel
    mlvpar = mlevel - 1
    mocpar = mmocts(mlvpar)

!   MAKE A LOCAL COPY OF THE M-CODE AND THE CELL NUMBER
    iclocl = 1
    CALL mcstor(mcrun,ntdloc,nocsmx,iclocl)
    nceloc(iclocl) = jcell

!   START A NEW SEARCH
    iofset = 0
    DO WHILE (iofset < nofset)

!     NEXT ENTRY
      iofset = iofset + 1
      icploc = icbase + iofset

!     CHECK FOR END OF PROVISIONAL DEREFINEMENT LIST
      IF(icploc > n2dref)EXIT

!     RETRIEVE THE CORRESPONDING M-CODE
      jcell = ninddr(icploc)
      CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)

!     EXTRACT ITS LEVEL AND OCTAL VALUES
      CALL mcglvl(mcrun,mlevel)
      CALL mcci2o(mcrun,mmloct)

!     CHECK LEVEL
      flnoct = (mlevel == mlvchk)
!     CHECK OCTET INDEX
      flnoct = flnoct.AND.(mmloct(mlevel) == iofset)
!     CHECK ANCESTRY
      DO ilevel = 1, mlvpar
        flnoct = flnoct.AND.(mmloct(ilevel) == mmocts(ilevel))
      END DO

!     CHECK FOR NEXT MEMBER OF THE OCTANT
      IF(flnoct)THEN

!       NEXT MEMBER HAS BEEN FOUND
!       --------------------------

!       MAKE A LOCAL COPY OF THE M-CODE AND THE CELL NUMBER
        iclocl = iclocl + 1
        CALL mcstor(mcrun,ntdloc,nocsmx,iclocl)
        nceloc(iclocl) = jcell

!       CHECK HOW MANY HAVE NOW BEEN FOUND
        IF(iofset == nofset)THEN

!         COMPLETE OCTANT HAS BEEN FOUND
!         ------------------------------

!         TRANSFER THE M-CODES AND THE CORRESPONDING CELL NUMBERS
          DO jofset = 0,nofset

            iclocl =  1 + jofset
            CALL mcrtrv(mcmov,ntdloc,nocsmx,iclocl)
            jcell = nceloc(iclocl)

            icdref = icdref + 1
            CALL mcstor(mcmov,ntrefn,nsizmx,icdref)
            nindpr(icdref) = jcell

          END DO

!         UPDATE INDEX FOR PROVISIONAL DEREFINEMENT LIST
          icpref = icpref + nofset

        END IF
!       END OF CHECK HOW MANY HAVE NOW BEEN FOUND

      END IF
!     END OF CHECK FOR NEXT MEMBER OF THE OCTANT

    END DO
!   END OF START A NEW SEARCH

  END IF
! END OF CHECK HIGHEST OCTAL VALUE

END DO
! END OF LOOP OVER PROVISIONAL DEREFINEMENT LIST

! UPDATE DEREFINEMENT LIST
n2dref = icdref
DO icdref = 1, n2dref
  ninddr(icdref) = nindpr(icdref)
END DO

! =============================================================================


RETURN
END SUBROUTINE derefn
