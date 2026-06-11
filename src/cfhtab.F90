SUBROUTINE cfhtab

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CFHTAB
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 08-NOV-2020:  CREATED
! 11-JUN-2024:  RSC DYNAMIC MEMORY FOR CELL FACE HASH TABLE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES CELL FACE HASH TABLE HIGH WATER MARK

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
! RSC 11-JUN-2024
! LOCAL WORKSPACE FOR CELL FACE INDEX ARRAY AND CELL FACE FREE SLOT STACK
INTEGER :: nlfloc(nfacmx,nsizmx)
INTEGER :: nlstak(nsizmx)
INTEGER :: ifcode(nfacmx)
INTEGER :: jnexts(4)
INTEGER :: jcell,jrncel,jnext,jface,kface,jfsub,iscode
INTEGER :: ieface,jeface
INTEGER :: iocell


! BEGIN
! =====

! =============================================================================

! RUN THROUGH ALL CELLS
! INCLUDING HALO CELLS
DO jcell = 1, ncell+nrcell

! REINITIALISE THE CELL FACE INDEX ARRAY
  DO jface = 1, nface
    nlfloc(jface,jcell) = 0
  END DO

END DO
! END OF RUN THROUGH ALL CELLS

! REINITIALISE THE CELL FACE FREE SLOT STACK
nlstak(1) = 0
istack = 1

! CELL FACE STACK HIGH WATER MARK
iefhwm = 0

! =============================================================================

! LOOP OVER ALL CELLS
DO jcell = 1, ncell

! =============================================================================

! CELL FACE STATUS CODES
  iscode = nscode(jcell)
  ifcode(nfwest) = MOD(iscode,nsbase)
  iscode = iscode/nsbase
  ifcode(nfeast) = MOD(iscode,nsbase)
  iscode = iscode/nsbase
  ifcode(nfsuth) = MOD(iscode,nsbase)
  iscode = iscode/nsbase
  ifcode(nfnrth) = MOD(iscode,nsbase)
  iscode = iscode/nsbase
  ifcode(nflowr) = MOD(iscode,nsbase)
  iscode = iscode/nsbase
  ifcode(nfuppr) = MOD(iscode,nsbase)

! =============================================================================

! CELL STATUS CODE
  IF(nscode(jcell) == nclean)THEN

!   ===========================================================================

!   CLEAN CELL
!   ----------

!   RUN THROUGH ALL FACES
    DO jface = 1, nface

!     NEXT-DOOR CELL INDEX
      jnext = nxdoor(jface,jcell)

!     CHECK FOR PRE-EXISTING CELL FACE VALUES
      ieface = nlfloc(jface,jcell)

      IF(ieface == 0)THEN

!       POP A FREE SLOT OFF THE FREE SLOT STACK
        IF(istack > 1)THEN
          jeface = nlstak(istack)
          istack = istack - 1
        ELSE
          jeface = nlstak(1) + 1
          nlstak(1) = jeface
        END IF

!       CELL FACE HASH TABLE HIGH WATER MARK
        iefhwm = MAX(iefhwm,jeface)
        IF(iefhwm > nsizmx)  &
            CALL erhand('CFHTAB','cell face hash table size exceeded.',4)

!       STORE INDEX IN NEXT-DOOR CELL
        kface = mapopp(jface)
        nlfloc(kface,jnext) = jeface

      ELSE

!       PUSH A FREE SLOT ONTO THE FREE SLOT STACK
        IF(ieface < nlstak(1))THEN
          istack = istack + 1
          nlstak(istack) = ieface
        ELSE
          nlstak(1) = nlstak(1) - 1
        END IF

!       FREE THE SLOT
        nlfloc(jface,jcell) = 0

      END IF
!     END OF CHECK FOR PRE-EXISTING CELL FACE VALUES

    END DO
!   END OF RUN THROUGH ALL FACES
!   END OF CLEAN CELL

!   ===========================================================================

  ELSE IF(nscode(jcell) > nclean)THEN

!   ===========================================================================

!   CELL WITH SIZE TRANSITION OR BC
!   -------------------------------

!   RUN THROUGH ALL FACES
    DO jface = 1, nface

!     CELL FACE STATUS CODE
      IF(ifcode(jface) == nclean)THEN

!       =======================================================================

!       CLEAN FACE
!       ----------

!       NEXT-DOOR CELL INDEX
        jnext = nxdoor(jface,jcell)

!       CHECK FOR PRE-EXISTING CELL FACE VALUES
        ieface = nlfloc(jface,jcell)

        IF(ieface == 0)THEN

!         POP A FREE SLOT OFF THE FREE SLOT STACK
          IF(istack > 1)THEN
            jeface = nlstak(istack)
            istack = istack - 1
          ELSE
            jeface = nlstak(1) + 1
            nlstak(1) = jeface
          END IF

!         CELL FACE HASH TABLE HIGH WATER MARK
          iefhwm = MAX(iefhwm,jeface)
          IF(iefhwm > nsizmx)  &
              CALL erhand('CFHTAB','cell face hash table size exceeded.',4)

!         STORE INDEX IN NEXT-DOOR CELL
          kface = mapopp(jface)
          nlfloc(kface,jnext) = jeface

        ELSE

!         PUSH A FREE SLOT ONTO THE FREE SLOT STACK
          IF(ieface < nlstak(1))THEN
            istack = istack + 1
            nlstak(istack) = ieface
          ELSE
            nlstak(1) = nlstak(1) - 1
          END IF

!         FREE THE SLOT
          nlfloc(jface,jcell) = 0

        END IF
!       END OF CHECK FOR PRE-EXISTING CELL FACE VALUES
!       END OF CLEAN FACE

!       =======================================================================

      ELSE IF(ifcode(jface) == n2htoh)THEN

!       =======================================================================

!       2h TO h TRANSITION
!       ------------------

!       NEIGHBOUR ARRAY CONTAINS CELL INDEX
!       FOR LOWEST-INDEXED NEIGHBOUR CELL
        jnexts(1) = nxdoor(jface,jcell)

!       GET THE OTHER THREE USING THEIR OWN CONNECTIVITY
        kface = mcface(1,1,jface)
        jnexts(2) = nxdoor(kface,jnexts(1))
        kface = mcface(2,1,jface)
        jnexts(3) = nxdoor(kface,jnexts(1))
        kface = mcface(2,2,jface)
        jnexts(4) = nxdoor(kface,jnexts(2))

!       RUN THROUGH ALL SUBFACES
        DO jfsub = 1,nfsub

!         CHECK FOR PRE-EXISTING CELL FACE VALUES
!         IN THIS SITUATION ONLY (2h TO h WITH PRE-EXISTING VALUES)
!         STACK INDICES ARE STORED IN *NEXT-DOOR* CELLS
          jnext = jnexts(jfsub)
          kface = mapopp(jface)
          ieface = nlfloc(kface,jnext)

          IF(ieface == 0)THEN

!           POP A FREE SLOT OFF THE FREE SLOT STACK
            IF(istack > 1)THEN
              jeface = nlstak(istack)
              istack = istack - 1
            ELSE
              jeface = nlstak(1) + 1
              nlstak(1) = jeface
            END IF

!           STORE INDEX IN NEXT-DOOR CELL
            kface = mapopp(jface)
            nlfloc(kface,jnexts(jfsub)) = jeface

!           CELL FACE HASH TABLE HIGH WATER MARK
            iefhwm = MAX(iefhwm,jeface)
            IF(iefhwm > nsizmx)  &
                CALL erhand('CFHTAB','cell face hash table size exceeded.',4)

          ELSE

            jeface = ieface

!           PUSH A FREE SLOT ONTO THE FREE SLOT STACK
            IF(jeface < nlstak(1))THEN
              istack = istack + 1
              nlstak(istack) = jeface
            ELSE
              nlstak(1) = nlstak(1) - 1
            END IF

!           FREE THE SLOT IN *NEXT-DOOR* CELL
            kface = mapopp(jface)
            nlfloc(kface,jnext) = 0

          END IF
!         END OF CHECK FOR EXISTING CELL FACE VALUES

        END DO
!       END OF RUN THROUGH ALL SUBFACES

!       FREE THE SLOT IN *LOCAL* CELL
        nlfloc(jface,jcell) = 0

!       =======================================================================

      ELSE IF(ifcode(jface) >= nhto2h)THEN

!       =======================================================================

!       h TO 2h TRANSITION
!       ------------------

!       NEIGHBOUR ARRAY CONTAINS CELL INDEX FOR THE 2h NEIGHBOUR CELL
        jnext = nxdoor(jface,jcell)

!       CHECK FOR PRE-EXISTING CELL FACE VALUES
        ieface = nlfloc(jface,jcell)

        IF(ieface == 0)THEN

!         POP A SLOT OFF THE FREE SLOT STACK
          IF(istack > 1)THEN
            jeface = nlstak(istack)
            istack = istack - 1
          ELSE
            jeface = nlstak(1) + 1
            nlstak(1) = jeface
          END IF

!         IN THIS SITUATION ONLY (h To 2h WITH NO PRE-EXISTING VALUES)
!         STORE STACK INDEX IN NEXT-DOOR CELL
!         FOR SIGNALLING ONLY
!         STORE STACK INDEX IN *LOCAL* CELL
          kface = mapopp(jface)
          nlfloc(kface,jnext) = jeface
          nlfloc(jface,jcell) = jeface

!         CELL FACE HASH TABLE HIGH WATER MARK
          iefhwm = MAX(iefhwm,jeface)
          IF(iefhwm > nsizmx)  &
              CALL erhand('CFHTAB','cell face hash table size exceeded.',4)

        ELSE

!         IEFACE CORRESPONDS TO LOCAL SUBFACE OF 2h NEIGHBOUR CELL

!         PUSH A FREE SLOT ONTO THE FREE SLOT STACK
          IF(ieface < nlstak(1))THEN
            istack = istack + 1
            nlstak(istack) = ieface
          ELSE
            nlstak(1) = nlstak(1) - 1
          END IF

!         FREE THE SLOT
          nlfloc(jface,jcell) = 0

        END IF
!       END OF CHECK FOR PRE-EXISTING CELL FACE VALUES

!       =======================================================================

      ELSE IF(ifcode(jface) >= nbcond)THEN

!       =======================================================================

!       BOUNDARY FACE
!       -------------

!       NO ACTION REQUIRED
        CONTINUE

!       =======================================================================

      ELSE

!       =======================================================================

!       ERROR CONDITION = invalid cell face code
        CALL erhand('CFHTAB','invalid cell face code.',4)

!       =======================================================================

      END IF

!     =========================================================================

    END DO
!   END OF RUN THROUGH ALL FACES

!   ===========================================================================

  ELSE

!   ===========================================================================

!   ERROR CONDITION = invalid cell status code
!   ===============
    CALL erhand('CFHTAB','invalid cell status code.',4)

!   ===========================================================================

  END IF
! END OF CELL STATUS CODE

! =============================================================================

END DO
! END OF LOOP OVER CELLS

! =============================================================================

! DEAL WITH REMAINING CELL FACE FLUXES
! ------------------------------------

! INITIALISE PREVIOUS CELL INDEX
iocell = 0

! LOOP OVER FACE NEIGHBOUR HALO CELLS
DO jrncel = 1, nrncel

! =============================================================================

! CELL INDEXING
  jcell = nrnloc(jrncel)

! CHECK PREVIOUS CELL
  IF(jcell /= iocell)THEN

!   CELL FACE STATUS CODES
    iscode = nscode(jcell)
    ifcode(nfwest) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    ifcode(nfeast) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    ifcode(nfsuth) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    ifcode(nfnrth) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    ifcode(nflowr) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    ifcode(nfuppr) = MOD(iscode,nsbase)

!   PREVIOUS CELL INDEX
    iocell = jcell

  END IF

! FACE INDEXING
  jface = nrnfac(jrncel)

! CELL FACE STATUS CODE
  ifcode(jface) = nrncod(jrncel)

  IF(ifcode(jface) == nclean)THEN

!   ===========================================================================

!   CLEAN FACE
!   ----------

!   NEXT-DOOR CELL INDEX
    jnext = nxdoor(jface,jcell)

!   CHECK FOR PRE-EXISTING CELL FACE VALUES
    ieface = nlfloc(jface,jcell)

    IF(ieface == 0)THEN

!     POP A FREE SLOT OFF THE FREE SLOT STACK
      IF(istack > 1)THEN
        jeface = nlstak(istack)
        istack = istack - 1
      ELSE
        jeface = nlstak(1) + 1
        nlstak(1) = jeface
      END IF

!     CELL FACE HASH TABLE HIGH WATER MARK
      iefhwm = MAX(iefhwm,jeface)
      IF(iefhwm > nsizmx)  &
          CALL erhand('CFHTAB','cell face hash table size exceeded.',4)

!     STORE INDEX IN NEXT-DOOR CELL
      kface = mapopp(jface)
      nlfloc(kface,jnext) = jeface

    ELSE

!     PUSH A FREE SLOT ONTO THE FREE SLOT STACK
      IF(ieface < nlstak(1))THEN
        istack = istack + 1
        nlstak(istack) = ieface
      ELSE
        nlstak(1) = nlstak(1) - 1
      END IF

!     FREE THE SLOT
      nlfloc(jface,jcell) = 0

    END IF
!   END OF CHECK FOR PRE-EXISTING CELL FACE VALUES

!   ===========================================================================

  ELSE IF(ifcode(jface) == n2htoh)THEN

!   ===========================================================================

!   2h TO h TRANSITION
!   ------------------

!   NEIGHBOUR ARRAY CONTAINS CELL INDEX
!   FOR LOWEST-INDEXED NEIGHBOUR CELL
    jnexts(1) = nxdoor(jface,jcell)

!   GET THE OTHER THREE USING THEIR OWN CONNECTIVITY
    kface = mcface(1,1,jface)
    jnexts(2) = nxdoor(kface,jnexts(1))
    kface = mcface(2,1,jface)
    jnexts(3) = nxdoor(kface,jnexts(1))
    kface = mcface(2,2,jface)
    jnexts(4) = nxdoor(kface,jnexts(2))

!   RUN THROUGH ALL SUBFACES
    DO jfsub = 1,nfsub

!     CHECK FOR PRE-EXISTING CELL FACE VALUES
!     IN THIS SITUATION ONLY (2h TO h WITH PRE-EXISTING VALUES)
!     STACK INDICES ARE STORED IN *NEXT-DOOR* CELLS
      jnext = jnexts(jfsub)
      kface = mapopp(jface)
      ieface = nlfloc(kface,jnext)

      IF(ieface == 0)THEN

!       POP A FREE SLOT OFF THE FREE SLOT STACK
        IF(istack > 1)THEN
          jeface = nlstak(istack)
          istack = istack - 1
        ELSE
          jeface = nlstak(1) + 1
          nlstak(1) = jeface
        END IF

!       STORE INDEX IN NEXT-DOOR CELL
        kface = mapopp(jface)
        nlfloc(kface,jnexts(jfsub)) = jeface

!       CELL FACE HASH TABLE HIGH WATER MARK
        iefhwm = MAX(iefhwm,jeface)
        IF(iefhwm > nsizmx)  &
            CALL erhand('CFHTAB','cell face hash table size exceeded.',4)

      ELSE

        jeface = ieface

!       PUSH A FREE SLOT ONTO THE FREE SLOT STACK
        IF(jeface < nlstak(1))THEN
          istack = istack + 1
          nlstak(istack) = jeface
        ELSE
          nlstak(1) = nlstak(1) - 1
        END IF

!       FREE THE SLOT IN *NEXT-DOOR* CELL
        kface = mapopp(jface)
        nlfloc(kface,jnext) = 0

      END IF
!     END OF CHECK FOR EXISTING CELL FACE VALUES

    END DO
!   END OF RUN THROUGH ALL SUBFACES

!   FREE THE SLOT IN *LOCAL* CELL
    nlfloc(jface,jcell) = 0

!   ===========================================================================

  ELSE IF(ifcode(jface) >= nhto2h)THEN

!   ===========================================================================

!   h TO 2h TRANSITION
!   ------------------

!   NEIGHBOUR ARRAY CONTAINS CELL INDEX FOR THE 2h NEIGHBOUR CELL
    jnext = nxdoor(jface,jcell)

!   CHECK FOR PRE-EXISTING CELL FACE VALUES
    ieface = nlfloc(jface,jcell)

    IF(ieface == 0)THEN

!     POP A SLOT OFF THE FREE SLOT STACK
      IF(istack > 1)THEN
        jeface = nlstak(istack)
        istack = istack - 1
      ELSE
        jeface = nlstak(1) + 1
        nlstak(1) = jeface
      END IF

!     IN THIS SITUATION ONLY (h To 2h WITH NO PRE-EXISTING VALUES)
!     STORE STACK INDEX IN NEXT-DOOR CELL
!     FOR SIGNALLING ONLY
!     STORE STACK INDEX IN *LOCAL* CELL
      kface = mapopp(jface)
      nlfloc(kface,jnext) = jeface
      nlfloc(jface,jcell) = jeface

!     CELL FACE HASH TABLE HIGH WATER MARK
      iefhwm = MAX(iefhwm,jeface)
      IF(iefhwm > nsizmx)  &
          CALL erhand('CFHTAB','cell face hash table max size exceeded.',4)

    ELSE

!     IEFACE CORRESPONDS TO LOCAL SUBFACE OF 2h NEIGHBOUR CELL

!     PUSH A FREE SLOT ONTO THE FREE SLOT STACK
      IF(ieface < nlstak(1))THEN
        istack = istack + 1
        nlstak(istack) = ieface
      ELSE
        nlstak(1) = nlstak(1) - 1
      END IF

!     FREE THE SLOT
      nlfloc(jface,jcell) = 0

    END IF
!   END OF CHECK FOR PRE-EXISTING CELL FACE VALUES

!   ===========================================================================

  ELSE IF(ifcode(jface) >= nbcond)THEN

!   ===========================================================================

!   BOUNDARY FACE
!   -------------

!   NO ACTION REQUIRED
    CONTINUE

!   ===========================================================================

  ELSE

!   ===========================================================================

!   ERROR CONDITION - invalid cell face code
    CALL erhand('CFHTAB','invalid cell face code.',4)

!   ===========================================================================

  END IF
! CELL FACE STATUS CODE

! =============================================================================

END DO
! END OF LOOP OVER FACE NEIGHBOUR HALO CELLS

! =============================================================================


RETURN
END SUBROUTINE cfhtab
