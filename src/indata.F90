SUBROUTINE indata

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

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
! 13-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 02-SEP-2025:  RSC INITIAL SPEED OF SOUND
! 02-SEP-2025:  RSC INTRODUCE ADAPTIVE INTERVALS
! 29-OCT-2025:  RSC ADD GLOBAL TIME INDEX

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! INITIALISES ALL DATA

! FILES: CONTROL DATA FILE   - UNIT NCCONT - FORMATTED INPUT
!        CHEMICAL DATA FILE  - UNIT NCCHEM - FORMATTED INPUT
!        REPORT FILE         - UNIT NCREPT - FORMATTED OUTPUT
!        STATISTICS FILE     - UNIT NCSTAT - FORMATTED OUTPUT
!        T-STEP HISTORY FILE - UNIT NCTIME - FORMATTED OUTPUT
!        DUMP OUTPUT FILES   - UNIT NCDMPO - UN/FORMATTED
!        DUMP INPUT FILES    - UNIT NCDMPI - UN/FORMATTED  (RESTART ONLY)

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
REAL(KIND=dp), DIMENSION(ncmpmx,nsizmx) :: xyzcin
DOUBLE PRECISION :: cpcmix,rgcmix,rgtmix,fornow
INTEGER, DIMENSION(nsizmx) :: levcin
INTEGER :: jcell,jspec,jcp
INTEGER :: itint
INTEGER :: irproc,nrproc
LOGICAL :: fxdump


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
INQUIRE(FILE=fndmpo(1),EXIST=fxdump)
IF(.NOT.fxdump)THEN
  IF(ndofmt == 0)THEN
    OPEN(UNIT=ncdmpo,FILE=fndmpo(1),STATUS='NEW', FORM='UNFORMATTED')
  ELSE
    OPEN(UNIT=ncdmpo,FILE=fndmpo(1),STATUS='NEW', FORM='FORMATTED')
  END IF
  CLOSE(ncdmpo)
END IF
INQUIRE(FILE=fndmpo(2),EXIST=fxdump)
IF(.NOT.fxdump)THEN
  IF(ndofmt == 0)THEN
    OPEN(UNIT=ncdmpo,FILE=fndmpo(2),STATUS='NEW', FORM='UNFORMATTED')
  ELSE
    OPEN(UNIT=ncdmpo,FILE=fndmpo(2),STATUS='NEW', FORM='FORMATTED')
  END IF
  CLOSE(ncdmpo)
END IF

! ==============================================================================

! TIME STEPPING
! -------------
! 29-OCT-2025 RSC GLOBAL TIME INDEX
etime = zero
ntime2 = ntime1+ntime-1
itime = 0
igtime = 0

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
! RSC 02-SEP-2025
rgtmix = rgcmix*trin
drin = prin/rgtmix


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
! RSC 02-SEP-2025
erin = erin - rgtmix + half*fornow


! INITIAL SPEED OF SOUND
! ----------------------
! RSC 02-SEP-2025
cpcmix = zero

! CP POLYNOMIAL FITTED TO A SINGLE INTERVAL
itint = 1
DO jspec = 1,nspec

  fornow = amascp(ncpoly(itint,jspec),itint,jspec)
  DO jcp = ncpom1(itint,jspec),1,-1
    fornow = fornow*trin + amascp(jcp,itint,jspec)
  END DO
  cpcmix = cpcmix + fornow*yrin(jspec)

END DO
arin = SQRT(cpcmix/(cpcmix-rgcmix)*rgtmix)

! =============================================================================

! ALLOCATE QUASI-STATIC MEMORY
! ----------------------------
CALL dmstat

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

! DYNAMIC ALLOCATION
  CALL dminit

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
! END OF COLD START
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
! 02-SEP-2025 RSC ADAPTIVE INTERVALS
! 29-OCT-2025 RSC GLOBAL TIME INDEX
! SELECT DUMP FORMAT
  IF(ndifmt == 0)THEN

!   UNFORMATTED DUMP INPUT

!   READ THE DATA FROM DUMP INPUT FILE 1
!   NOTE THAT URUN,ERUN AND YRUN ARE ALL IN CONSERVATIVE FORM
    OPEN(UNIT=ncdmpi,FILE=fndmpo(1),STATUS='OLD', FORM='UNFORMATTED')
    REWIND(ncdmpi)

    READ(ncdmpi)irproc,nrproc
    READ(ncdmpi)xgphyr,ygphyr,zgphyr
    READ(ncdmpi)hcsize(0),nblevl,nlevl,ncell,nspec
    READ(ncdmpi)etime,tstep,errold,errldr,igtime,intime
    READ(ncdmpi)(levcin(jcell),jcell=1,ncell)
    READ(ncdmpi)(xyzcin(1,jcell),jcell=1,ncell)
    READ(ncdmpi)(xyzcin(2,jcell),jcell=1,ncell)
    READ(ncdmpi)(xyzcin(3,jcell),jcell=1,ncell)

    READ(ncdmpi)(srun(jcell),jcell=1,ncell)
    READ(ncdmpi)(drun(jcell),jcell=1,ncell)
    READ(ncdmpi)(erun(jcell),jcell=1,ncell)
    READ(ncdmpi)(urun(1,jcell),jcell=1,ncell)
    READ(ncdmpi)(urun(2,jcell),jcell=1,ncell)
    READ(ncdmpi)(urun(3,jcell),jcell=1,ncell)
    DO jspec = 1,nspec
      READ(ncdmpi)(yrun(jspec,jcell),jcell=1,ncell)
    END DO

    CLOSE(ncdmpi)

  ELSE

!   FORMATTED DUMP INPUT

!   READ THE DATA FROM DUMP INPUT FILE 1
!   NOTE THAT URUN,ERUN AND YRUN ARE ALL IN CONSERVATIVE FORM
    OPEN(UNIT=ncdmpi,FILE=fndmpo(1),STATUS='OLD', FORM='FORMATTED')
    REWIND(ncdmpi)

    READ(ncdmpi,*)irproc,nrproc
    READ(ncdmpi,*)xgphyr,ygphyr,zgphyr
    READ(ncdmpi,*)hcsize(0),nblevl,nlevl,ncell,nspec
    READ(ncdmpi,*)etime,tstep,errold,errldr,igtime,intime
    READ(ncdmpi,*)(levcin(jcell),jcell=1,ncell)
    READ(ncdmpi,*)(xyzcin(1,jcell),jcell=1,ncell)
    READ(ncdmpi,*)(xyzcin(2,jcell),jcell=1,ncell)
    READ(ncdmpi,*)(xyzcin(3,jcell),jcell=1,ncell)
    READ(ncdmpi,*)(srun(jcell),jcell=1,ncell)
    READ(ncdmpi,*)(drun(jcell),jcell=1,ncell)
    READ(ncdmpi,*)(erun(jcell),jcell=1,ncell)
    READ(ncdmpi,*)(urun(1,jcell),jcell=1,ncell)
    READ(ncdmpi,*)(urun(2,jcell),jcell=1,ncell)
    READ(ncdmpi,*)(urun(3,jcell),jcell=1,ncell)
    DO jspec = 1,nspec
      READ(ncdmpi,*)(yrun(jspec,jcell),jcell=1,ncell)
    END DO

    CLOSE(ncdmpi)

  END IF

! =============================================================================

! MODIFY THE SOLUTION
! RSC 09-JAN-2022 NEW FEATURE
!  CALL flamod

! INITIALISE THE GLOBAL DOMAIN
  CALL glodom(xyzcin,levcin,nsizmx)
  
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

! DYNAMIC ALLOCATION
  CALL dminit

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
