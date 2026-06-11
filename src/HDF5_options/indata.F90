SUBROUTINE indata

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-28  Time: 09:30:12

! *****************************************************************************

! INDATA
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 16-JUN-2008:  CREATED
! 31-JUL-2020:  RSC MODIFIED FOR MIXTURE AVERAGED TRANSPORT
! 17-FEB-2021:  RSC INCREASED ROBUSTNESS
! 03-AUG-2021:  RSC MODIFIED FOR PARALLEL I/O USING HDF5

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! INITIALISES ALL DATA

! FILES: CONTROL DATA FILE   - UNIT NCCONT - FORMATTED INPUT
!      CHEMICAL DATA FILE  - UNIT NCCHEM - FORMATTED INPUT
!      REPORT FILE         - UNIT NCREPT - FORMATTED OUTPUT
!      STATISTICS FILE     - UNIT NCSTAT - FORMATTED OUTPUT
!      T-STEP HISTORY FILE - UNIT NCTIME - FORMATTED OUTPUT
!      DUMP OUTPUT FILES   - UNIT NCDMPO - UN/FORMATTED
!      DUMP INPUT FILES    - UNIT NCDMPI - UN/FORMATTED  (RESTART ONLY)

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use hdf5io
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rgcmix,fornow
INTEGER :: jcell,jspec,jcp
INTEGER :: itint


! BEGIN
! =====

! ==============================================================================

! SET VALUE OF MATHEMATICAL CONSTANTS
! -----------------------------------
pi = four*ATAN(one)
rootpi = SQRT(pi)
twopi = two*pi
rlntwo = LOG(two)
clnten = LOG(ten)

! =============================================================================

! GET AND REPORT THE CONTROL DATA
! -------------------------------
CALL contin
CALL conrep

! =============================================================================

! GET AND REPORT THE CHEMICAL DATA
! --------------------------------
CALL chemin
CALL chmrep

! =============================================================================

! GET AND REPORT THE MOLECULAR TRANSPORT DATA
! -------------------------------------------
CALL diffin
CALL difrep

! =============================================================================

! GET AND REPORT THE THERMAL RADIATION DATA
! -----------------------------------------
CALL radnin
CALL radrep

! =============================================================================

! INITIALISE ONLINE STATISTICS
! ----------------------------

! STATISTICS ON ONE PROCESSOR ONLY
IF(iproc == 0)THEN

! INITIALISE THE STATISTICS FILE
  OPEN(UNIT=ncstat,FILE=fnstat,STATUS='NEW',FORM='FORMATTED')
  ENDFILE(ncstat)
  CLOSE(ncstat)

END IF

! ZERO THE STATISTICS STORAGE COUNTER
itstat = 0

! =============================================================================

! CHECK AND INITIALISE DUMP FILES
! -------------------------------
! USING HDF5
CALL create_h5_dumpfile

! ==============================================================================

! TIME STEPPING
! -------------
etime = zero
ntime2 = ntime1+ntime-1
itime = 0

! =============================================================================

! INITIALISE TIME STEP HISTORY
! ----------------------------

! T-STEP HISTORY ON ONE PROCESSOR ONLY
IF(iproc == 0)THEN

! INITIALISE THE T-STEP HISTORY FILE
  OPEN(UNIT=nctime,FILE=fntime,STATUS='NEW',FORM='FORMATTED')
  ENDFILE(nctime)
  CLOSE(nctime)

END IF

! INITIALISE THE T-STEP HISTORY STORAGE COUNTER
ittime = 0

! =============================================================================


! INITIAL DENSITY
! ---------------
rgcmix = zero
DO jspec = 1,nspec
  rgcmix = rgcmix + rgspec(jspec)*yrin(jspec)
END DO
rgcmix = rgcmix*trin
drin = prin/rgcmix


! INITIAL INTERNAL ENERGY
! -----------------------
erin = zero

! CP POLYNOMIAL FITTED TO A SINGLE INTERVAL
itint = 1
DO jspec = 1,nspec

  fornow = amasch(ncpoly(itint,jspec),itint,jspec)
  DO jcp = ncpom1(itint,jspec),1,-1
    fornow = fornow*trin + amasch(jcp,itint,jspec)
  END DO
  fornow = amasch(ncenth(itint,jspec),itint,jspec) + fornow*trin
  erin = erin + fornow*yrin(jspec)

END DO
fornow = urin*urin + vrin*vrin + wrin*wrin
erin = erin - rgcmix + half*fornow

! =============================================================================

! EXECUTE REQUIRED STARTUP
! ------------------------

! COLD START SWITCH
! -----------------
IF(MOD(icflag,2) == 0)THEN

! =============================================================================
! COLD START
! =============================================================================

! INITIAL DOMAIN DECOMPOSITION
! ----------------------------
  CALL pardom

! =============================================================================

! CELL CONNECTIVITY TABLES
  CALL contab

! =============================================================================

! INITIAL MESH GENERATOR
! ----------------------
  IF(inmesh == 1)THEN

!   GENERATE AN INITIAL REFINED MESH
    CALL adptin

  END IF

! =============================================================================

! CELL CONNECTIVITY
! -----------------
! RSC INCREASED ROBUSTNESS
  CALL domrep
  CALL stinit
  CALL stncon
  CALL celrep

! =============================================================================

! INITIALISE BOUNDARIES
! ---------------------
  CALL bcinit

! =============================================================================

! INITIALISE THE S-SCALAR FIELD
! -----------------------------
  DO jcell = 1,ncell

    srun(jcell) = srin

  END DO

! =============================================================================

! INITIALISE THE VELOCITY FIELD
! -----------------------------

! PRE-INITIALISE THE VELOCITY FIELD TO ZERO
! ---------------------------------
  DO jcell = 1,ncell

    urun(1,jcell) = zero
    urun(2,jcell) = zero
    urun(3,jcell) = zero

  END DO

! -----------------------------------------------------------------------------

! INITIAL TURBULENCE GENERATOR
! ----------------------------
  uprime(1) = zero
  uprime(2) = zero
  uprime(3) = zero

! GENERATE FRESH INITIAL TURBULENCE
  IF(inturb == 1)CALL turbin

! -----------------------------------------------------------------------------

! ADD ON THE DEFAULT MEAN VELOCITY
! --------------------------------
  DO jcell = 1,ncell

    urun(1,jcell) = urin + urun(1,jcell)
    urun(2,jcell) = vrin + urun(2,jcell)
    urun(3,jcell) = wrin + urun(3,jcell)

  END DO

! =============================================================================

! INITIALISE THE SCALAR FIELD
! ---------------------------

! DENSITY, TEMPERATURE, PRESSURE, SPECIES MASS FRACTIONS
! ------------------------------------------------------
  DO jcell = 1,ncell

    drun(jcell) = drin
    prun(jcell) = prin
    trun(jcell) = trin

    DO jspec = 1,nspec
      yrun(jspec,jcell) = yrin(jspec)
    END DO

  END DO

! -----------------------------------------------------------------------------

! INITIAL FLAME GENERATOR
! -----------------------
  IF(inflam == 1)THEN

!   GENERATE AN INITIAL THERMOCHEMICAL FIELD
!   PRESSURE, TEMPERATURE AND MASS FRACTIONS
!   MODIFY VELOCITIES AS REQUIRED
    CALL flamin

  END IF

! -----------------------------------------------------------------------------

! INTERNAL ENERGY
! ---------------
  DO jcell = 1,ncell

!   INTERNAL ENERGY
    erun(jcell) = zero

!   RUN THROUGH ALL SPECIES
    rgcmix = zero

!   CP POLYNOMIAL FITTED TO A SINGLE INTERVAL
    itint = 1
    DO jspec = 1,nspec

!     USE THERMOCHEMICAL DATA
      fornow = amasch(ncpoly(itint,jspec),itint,jspec)
      DO jcp = ncpom1(itint,jspec),1,-1
        fornow = fornow*trun(jcell) + amasch(jcp,itint,jspec)
      END DO
      fornow = amasch(ncenth(itint,jspec),itint,jspec) + fornow*trun(jcell)

      erun(jcell) = erun(jcell) + fornow*yrun(jspec,jcell)

      rgcmix = rgcmix + rgspec(jspec)*yrun(jspec,jcell)

    END DO

!   FINALISE INTERNAL ENERGY
    fornow = half*(urun(1,jcell)*urun(1,jcell)  &
        +       urun(2,jcell)*urun(2,jcell) +       urun(3,jcell)*urun(3,jcell))

    erun(jcell) = erun(jcell) - rgcmix*trun(jcell) + fornow

  END DO

! -----------------------------------------------------------------------------

! CONVERT VARIABLES TO CONSERVATIVE FORM
! --------------------------------------
  DO jcell = 1,ncell

    urun(1,jcell) = drun(jcell)*urun(1,jcell)
    urun(2,jcell) = drun(jcell)*urun(2,jcell)
    urun(3,jcell) = drun(jcell)*urun(3,jcell)
    erun(jcell) = drun(jcell)*erun(jcell)
    DO jspec = 1,nspec
      yrun(jspec,jcell) = drun(jcell)*yrun(jspec,jcell)
    END DO

  END DO

! =============================================================================
! END OF COLD  START
! =============================================================================

ELSE IF(icflag == 1)THEN

! =============================================================================
! WARM START
! =============================================================================

! -----------------------------------------------------------------------------
! THIS BLOCK MAY BE MODIFIED AS REQUIRED
! TO BLEND INITIAL VELOCITY AND SCALAR FIELDS
! WITH PREVIOUSLY DUMPED DATA
! -----------------------------------------------------------------------------

! RESTART FROM FULL DUMP FILES
! ----------------------------
! USING HDF5
  CALL read_h5_dumpfile

! =============================================================================

! INITIALISE THE GLOBAL DOMAIN
  CALL glodom

! REBUILD THE OCTREE
  CALL retree

! CONNECT THE CELLS
  CALL releaf

! CELL CONNECTIVITY TABLES
  CALL contab

! CELL CONNECTIVITY
! RSC INCREASED ROBUSTNESS
  CALL domrep
  CALL stinit
  CALL stncon
  CALL celrep

! INITIALISE BOUNDARIES
  CALL bcinit

! =============================================================================
! END OF WARM START
! =============================================================================

END IF

! =============================================================================

! INITIALISE TIME-STEPPING RHS TERMS
! ----------------------------------
! AND INITIALISE TIME-STEPPING SAVED-SOLUTION TERMS
! AND INITIALISE PRIMITIVE VARIABLES
DO jcell = 1,ncell

  drhs(jcell) = drun(jcell)
  urhs(1,jcell) = urun(1,jcell)
  urhs(2,jcell) = urun(2,jcell)
  urhs(3,jcell) = urun(3,jcell)
  erhs(jcell) = erun(jcell)

  dsor(jcell) = drun(jcell)
  usor(1,jcell) = urun(1,jcell)
  usor(2,jcell) = urun(2,jcell)
  usor(3,jcell) = urun(3,jcell)
  esor(jcell) = erun(jcell)

  dsav(jcell) = drun(jcell)
  usav(1,jcell) = urun(1,jcell)
  usav(2,jcell) = urun(2,jcell)
  usav(3,jcell) = urun(3,jcell)
  esav(jcell) = erun(jcell)

  DO jspec = 1,nspec
    yrhs(jspec,jcell) = yrun(jspec,jcell)
    ysor(jspec,jcell) = yrun(jspec,jcell)
    ysav(jspec,jcell) = yrun(jspec,jcell)
  END DO

END DO

! ==============================================================================

! INITIAL PARALLEL DATA TRANSFER
CALL parfer

! ==============================================================================

! INITIAL GUESS FOR TEMPERATURE
! -----------------------------
CALL tempin

! ==============================================================================

! INITIALISE TIME STEPPING
! ------------------------
CALL dtinit

! ==============================================================================

! INITIALISE SPATIAL ADAPTION
! ---------------------------
CALL dfinit

! ==============================================================================


RETURN
END SUBROUTINE indata
