SUBROUTINE stnhal(xyzstn,stnloc,nostmp,levstn,lxdoor,lscode,  &
                  lrnloc,lrnfac,lrncod,lbccel)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNHAL
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 30-NOV-2022:  CREATED
! 28-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REMOVES UNWANTED CELLS FROM THE HALO
! UPDATES THE STENCILS ACCORDINGLY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! =============================================================================

! GLOBAL PARAMETERS
! -----------------
! nsizmx : max number of cells on this processor
! ncstmx : max number of cells in the central stencil
! nbcond : cell face code

! =============================================================================

! GLOBAL DATA
! -----------
! nmcode(nsizmx) : list of M-codes for every cell
! nrncel : number of face neighbour halo cells
! ncelp1 : number of interior cells plus one on this processor
! ncelhw : high water mark for interior plus halo cells on this processor
! nbcval : number of BC cells

! =============================================================================

! ARGUMENTS
! ---------
! xyzstn(ncmpmx,nsizmx) : local copy of cell-centre coordinates for every cell
! stnloc(nsizmx) : pointer array for list of cells in all temporary stencils
! nostmp(nsizmx) : number of cells in every temporary stencil
! levstn(nsizmx) : local copy of cell level for every cell
! nxdoor(nfacmx,nsizmx) : list of face neighbours for every cell
! nscode(nsizmx) : list of face neighbour codes for every cell
! nrnloc(nsizmx) : face neighbour halo cell list
! nrnfac(nsizmx) : face neighbour halo cell face index list
! nrncod(nsizmx) : face neighbour halo cell status code
! nbccel(nsizmx) : list of BC cells

! =============================================================================


! ARGUMENTS
! =========
REAL(KIND=dp), INTENT(IN OUT) :: xyzstn(ncmpmx,nsizmx)
TYPE(stntyp), INTENT(IN OUT)  :: stnloc(nsizmx)
INTEGER, INTENT(IN OUT)       :: nostmp(nsizmx)
INTEGER, INTENT(IN OUT)       :: levstn(nsizmx)
INTEGER, INTENT(IN OUT)       :: lxdoor(nfacmx,nsizmx)
INTEGER, INTENT(IN OUT)       :: lscode(nsizmx)
INTEGER, INTENT(IN OUT)       :: lrnloc(nsizmx)
INTEGER, INTENT(IN OUT)       :: lrnfac(nsizmx)
INTEGER, INTENT(IN OUT)       :: lrncod(nsizmx)
INTEGER, INTENT(IN OUT)       :: lbccel(nsizmx)


! LOCAL DATA
! ==========
INTEGER :: ndhalo(nsizmx)
INTEGER(KIND=int64) :: nmhalo(nsizmx)
INTEGER(KIND=int64) :: mccen
INTEGER :: jcell,jocell,jscell,jncell,jrncel,krncel
INTEGER :: jcsten
INTEGER :: jnsten
INTEGER :: jfcode
INTEGER :: iscode
LOGICAL :: flnhal(nsizmx)


! BEGIN
! =====

! =============================================================================

! INITIALISE HALO INDIRECTION LIST
DO jcell = 1, ncell
  ndhalo(jcell) = jcell
END DO

! INITIALISE IN-HALO FLAGS
DO jcell = 1, ncelhw
  flnhal(jcell) = .false.
END DO

! =============================================================================

! RUN THROUGH ALL INTERIOR CELLS
DO jcell = 1, ncell

! RUN THROUGH THE STENCIL
  DO jcsten = 1, nostmp(jcell)

!   STENCIL CELL ID
    jscell = stnloc(jcell) % stencl(jcsten)

!   HALO FLAG
    flnhal(jscell) = .true.

  END DO
! RUN THROUGH THE STENCIL

END DO
! RUN THROUGH ALL INTERIOR CELLS

! =============================================================================

! RUN THROUGH ALL FACE-NEIGHBOUR CELLS
jocell = 0
DO jrncel = 1,nrncel

  jcell = lrnloc(jrncel)

! CHECK PREVIOUS CELL
  IF(jcell /= jocell)THEN

!   RUN THROUGH THE STENCIL
    DO jcsten = 1, nostmp(jcell)

!     STENCIL CELL COORDINATES AND SIZE
      jscell = stnloc(jcell) % stencl(jcsten)

!     HALO FLAG
      flnhal(jscell) = .true.

    END DO
!   RUN THROUGH THE STENCIL

  END IF
! CHECK PREVIOUS CELL

! PREVIOUS CELL INDEX
  jocell = jcell

END DO
! RUN THROUGH ALL FACE-NEIGHBOUR CELLS

! =============================================================================

! FILTER THE HALO
jnsten = 0
DO jcell = ncelp1, ncelhw

! CHECK THE HALO FLAG
  IF(flnhal(jcell))THEN
    jnsten = jnsten + 1
    ndhalo(jcell) = ncell + jnsten
    CALL mcrtrv(mccen,nmcode,nsizmx,jcell)
    CALL mcstor(mccen,nmhalo,nsizmx,jnsten)
  END IF

END DO
nrcell = jnsten - 1
ncelhw = ncell + nrcell

! UPDATE THE FULL M-CODE LIST
CALL mcmtor(nmhalo,nsizmx,nmcode,nsizmx,ncelp1,ncelhw)

! =============================================================================

! UPDATE THE CELL CENTRE COORDINATES
! FOR THE FILTERED HALO
DO jcell = ncelp1, ncelhw

  jscell = ndhalo(jcell)
  levstn(jscell) = levstn(jcell)
  xyzstn(1,jscell) = xyzstn(1,jcell)
  xyzstn(2,jscell) = xyzstn(2,jcell)
  xyzstn(3,jscell) = xyzstn(3,jcell)

END DO

! =============================================================================

! UPDATE THE STENCILS
! -------------------

! RUN THROUGH ALL INTERIOR CELLS
DO jcell = 1, ncell

! RUN THROUGH THE STENCIL
  DO jcsten = 1, nostmp(jcell)

!   STENCIL CELL COORDINATES AND SIZE
    jscell = stnloc(jcell) % stencl(jcsten)
    jnsten = ndhalo(jscell)
    stnloc(jcell) % stencl(jcsten) = jnsten

  END DO
! RUN THROUGH THE STENCIL

! RUN THROUGH THE NEIGHBOURS
  iscode = lscode(jcell)
  jfcode = MOD(iscode,nsbase)
  IF(jfcode < nbcond)THEN
    jscell = lxdoor(nfwest,jcell)
    jnsten = ndhalo(jscell)
    lxdoor(nfwest,jcell) = jnsten
  END IF
  iscode = iscode/nsbase
  jfcode = MOD(iscode,nsbase)
  IF(jfcode < nbcond)THEN
    jscell = lxdoor(nfeast,jcell)
    jnsten = ndhalo(jscell)
    lxdoor(nfeast,jcell) = jnsten
  END IF
  iscode = iscode/nsbase
  jfcode = MOD(iscode,nsbase)
  IF(jfcode < nbcond)THEN
    jscell = lxdoor(nfsuth,jcell)
    jnsten = ndhalo(jscell)
    lxdoor(nfsuth,jcell) = jnsten
  END IF
  iscode = iscode/nsbase
  jfcode = MOD(iscode,nsbase)
  IF(jfcode < nbcond)THEN
    jscell = lxdoor(nfnrth,jcell)
    jnsten = ndhalo(jscell)
    lxdoor(nfnrth,jcell) = jnsten
  END IF
  iscode = iscode/nsbase
  jfcode = MOD(iscode,nsbase)
  IF(jfcode < nbcond)THEN
    jscell = lxdoor(nflowr,jcell)
    jnsten = ndhalo(jscell)
    lxdoor(nflowr,jcell) = jnsten
  END IF
  iscode = iscode/nsbase
  jfcode = MOD(iscode,nsbase)
  IF(jfcode < nbcond)THEN
    jscell = lxdoor(nfuppr,jcell)
    jnsten = ndhalo(jscell)
    lxdoor(nfuppr,jcell) = jnsten
  END IF

END DO
! RUN THROUGH ALL INTERIOR CELLS

! -----------------------------------------------------------------------------

! RUN THROUGH ALL FACE-NEIGHBOUR CELLS
jocell = 0
krncel = 0
DO jrncel = 1,nrncel

  jcell = lrnloc(jrncel)

! CHECK PREVIOUS CELL
  IF(jcell /= jocell)THEN

!   CHECK FOR EXISTENCE OF FACE-NEIGHBOUR CELL
    IF(flnhal(jcell))THEN

      jncell = ndhalo(jcell)

      krncel = jrncel
      lrnloc(krncel) = jncell
      lrnfac(krncel) = lrnfac(jrncel)
      lrncod(krncel) = lrncod(jrncel)

!     RUN THROUGH THE STENCIL
      DO jcsten = 1, nostmp(jcell)

!       STENCIL CELL COORDINATES AND SIZE
        jscell = stnloc(jcell) % stencl(jcsten)
        jnsten = ndhalo(jscell)
        stnloc(jncell) % stencl(jcsten) = jnsten

      END DO
!     RUN THROUGH THE STENCIL
      nostmp(jncell) = nostmp(jcell)

!     RUN THROUGH THE NEIGHBOURS
      iscode = lscode(jcell)
      jfcode = MOD(iscode,nsbase)
      IF(jfcode < nbcond)THEN
        jscell = lxdoor(nfwest,jcell)
        jnsten = ndhalo(jscell)
        lxdoor(nfwest,jncell) = jnsten
      END IF
      iscode = iscode/nsbase
      jfcode = MOD(iscode,nsbase)
      IF(jfcode < nbcond)THEN
        jscell = lxdoor(nfeast,jcell)
        jnsten = ndhalo(jscell)
        lxdoor(nfeast,jncell) = jnsten
      END IF
      iscode = iscode/nsbase
      jfcode = MOD(iscode,nsbase)
      IF(jfcode < nbcond)THEN
        jscell = lxdoor(nfsuth,jcell)
        jnsten = ndhalo(jscell)
        lxdoor(nfsuth,jncell) = jnsten
      END IF
      iscode = iscode/nsbase
      jfcode = MOD(iscode,nsbase)
      IF(jfcode < nbcond)THEN
        jscell = lxdoor(nfnrth,jcell)
        jnsten = ndhalo(jscell)
        lxdoor(nfnrth,jncell) = jnsten
      END IF
      iscode = iscode/nsbase
      jfcode = MOD(iscode,nsbase)
      IF(jfcode < nbcond)THEN
        jscell = lxdoor(nflowr,jcell)
        jnsten = ndhalo(jscell)
        lxdoor(nflowr,jncell) = jnsten
      END IF
      iscode = iscode/nsbase
      jfcode = MOD(iscode,nsbase)
      IF(jfcode < nbcond)THEN
        jscell = lxdoor(nfuppr,jcell)
        jnsten = ndhalo(jscell)
        lxdoor(nfuppr,jncell) = jnsten
      END IF
      lscode(jncell) = lscode(jcell)

    ELSE

      jncell  = ndhalo(jcell)

    END IF
!   CHECK FOR EXISTENCE OF FACE-NEIGHBOUR CELL

  END IF
! CHECK PREVIOUS CELL

! PREVIOUS CELL INDEX
  jocell = jcell

END DO
! RUN THROUGH ALL FACE-NEIGHBOUR CELLS

! RUN THROUGH ALL BOUNDARY CONDITIONS
DO jcsten = 1, nbcval
  jscell = lbccel(jcsten)
  jnsten = ndhalo(jscell)
  lbccel(jcsten) = jnsten
END DO

! =============================================================================


RETURN
END SUBROUTINE stnhal
