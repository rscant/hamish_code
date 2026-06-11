SUBROUTINE listem

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! LISTEM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 23-SEP-2002:  CREATED

! DESCRIPTION
! -----------
! CREATES THE LISTS FOR PPCHEM

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_chemin
use com_ppccom
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: ispec,jspec,istep
INTEGER :: ic
INTEGER :: mudiff

CHARACTER (LEN=50) :: errstr


! BEGIN
! =====

! =============================================================================

! CREATE STEP SPECIES-LIST
! ------------------------
DO istep = 1,nstep
  nsslen(istep) = 0
  DO ispec = 1, nspec

    IF((nrtabl(ispec,istep) /= 0) .OR.(nptabl(ispec,istep) /= 0))THEN
      nsslen(istep) = nsslen(istep) + 1
      IF(nsslen(istep) <= nssmax)THEN
        nsspec(nsslen(istep),istep) = numspc(ispec)
      ELSE
        errstr = 'step species-list length exceeded'
        CALL erhand(errstr,iefatl)
      END IF
    END IF

  END DO
END DO

! =============================================================================

! CREATE STEP REACTANT-LIST
! -------------------------
! WITH MULTIPLE ENTRIES FOR ANY SPECIES WITH MU > 1
DO istep = 1,nstep
  nrslen(istep) = 0
  DO ispec = 1, nspec

    IF(nrtabl(ispec,istep) /= 0)THEN
      DO ic = 1, nrtabl(ispec,istep)
        nrslen(istep) = nrslen(istep) + 1
        IF(nrslen(istep) <= nrsmax)THEN
          nrspec(nrslen(istep),istep) = numspc(ispec)
        ELSE
          errstr = 'step reactant-list length exceeded'
          CALL erhand(errstr,iefatl)
        END IF
      END DO
    END IF

  END DO
END DO

! =============================================================================

! CREATE STEP PRODUCT-LIST
! ------------------------
! WITH MULTIPLE ENTRIES FOR ANY SPECIES WITH MU > 1
DO istep = 1,nstep
  npslen(istep) = 0
  DO ispec = 1, nspec

    IF(nptabl(ispec,istep) /= 0)THEN
      DO ic = 1, nptabl(ispec,istep)
        npslen(istep) = npslen(istep) + 1
        IF(npslen(istep) <= nrsmax)THEN
          npspec(npslen(istep),istep) = numspc(ispec)
        ELSE
          errstr = 'step product-list length exceeded'
          CALL erhand(errstr,iefatl)
        END IF
      END DO
    END IF

  END DO
END DO

! =============================================================================

! CREATE STEP REACTANT COEFFICIENT-LIST
! -------------------------------------
DO istep = 1,nstep
  nrclen(istep) = 0
  DO ispec = 1, nspec

    IF(ABS(crtabl(ispec,istep)) > csctol)THEN
      nrclen(istep) = nrclen(istep) + 1
      IF(nrclen(istep) <= nrsmax)THEN
        nrcpec(nrclen(istep),istep) = numspc(ispec)
        crspec(nrclen(istep),istep) = crtabl(ispec,istep)
      ELSE
        errstr = 'step reactant coefficient-list length exceeded'
        CALL erhand(errstr,iefatl)
      END IF
    END IF

  END DO
END DO

! =============================================================================

! CREATE STEP PRODUCT COEFFICIENT-LIST
! ------------------------------------
DO istep = 1,nstep
  npclen(istep) = 0
  DO ispec = 1, nspec

    IF(ABS(cptabl(ispec,istep)) > csctol)THEN
      npclen(istep) = npclen(istep) + 1
      IF(npclen(istep) <= nrsmax)THEN
        npcpec(npclen(istep),istep) = numspc(ispec)
        cpspec(npclen(istep),istep) = cptabl(ispec,istep)
      ELSE
        errstr = 'step product coefficient-list length exceeded'
        CALL erhand(errstr,iefatl)
      END IF
    END IF

  END DO
END DO

! =============================================================================

! CREATE SPECIES DELTA-LIST
! -------------------------

DO istep = 1, nstep
  DO ispec = 1, nsslen(istep)

    jspec = nsspec(ispec,istep)
    mudiff = nptabl(jspec,istep)-nrtabl(jspec,istep)

    IF(mudiff == 0)THEN
      WRITE(6,'(2I5)')istep,jspec
      errstr = 'species delta-list entry is zero'
      CALL erhand(errstr,iewarn)
    END IF

    diffmu(ispec,istep) = REAL(mudiff)

  END DO
END DO

! =============================================================================


RETURN
END SUBROUTINE listem
