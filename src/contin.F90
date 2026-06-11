SUBROUTINE contin

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CONTIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 08-JUN-2008:  CREATED
! 11-JUN-2020:  RSC MODIFIED FOR NSCBC INFLOW
! 31-JUL-2020:  RSC MODIFIED FOR MIXTURE AVERAGED TRANSPORT
! 17-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 02-SEP-2025:  RSC BUG FIX PCOUNT ARRAY MISMATCH
! 02-SEP-2025:  RSC INTRODUCE TENO SWITCH
! 02-SEP-2025:  RSC INTRODUCE ADAPTIVE INTERVALS

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! INITIALISES RUN CONTROL DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: pcount(1)
INTEGER :: ncount
INTEGER :: ispec
INTEGER :: jspec,jc,jface
INTEGER :: iroot


! BEGIN
! =====

! =============================================================================

! DATA IS READ BY THE LOWEST-RANKED PROCESSOR AND BROADCAST TO THE OTHERS
! ---------------------------------------------------------------------------

! SET ID OF ROOT (BROADCASTING) PROCESSOR
iroot = 0

! INITIALISE THE BROADCAST COUNTER
pcount(1) = zero

! INITIALISE THE BROADCAST ARRAY
! RSC 17-JUN-2024
DO ncount = 1,nsizmx
  parray(ncount) = zero
END DO

! =============================================================================

! LOWEST-RANKED PROCESSOR
IF(iproc == 0)THEN

! =============================================================================

! READ THE RUN CONTROL DATA FILE
! ------------------------------
! -----------------------------------------------------------------------------

  OPEN(UNIT=nccont,FILE=fncont,STATUS='OLD',FORM='FORMATTED')

! -----------------------------------------------------------------------------

! READ AND IGNORE THE HEADER
  READ(nccont,*)
  READ(nccont,*)
  READ(nccont,*)
  READ(nccont,*)
  READ(nccont,*)
! AND THE SUBSEQUENT BLANK LINE
  READ(nccont,*)

! -----------------------------------------------------------------------------

! GRID SIZE DATA
! --------------
! REQUIRED GLOBAL DOMAIN SIZE X,Y,Z
  READ(nccont,*)
  READ(nccont,*)xgdlen,ygdlen,zgdlen
  READ(nccont,*)

! REQD. GLOBAL INITIAL MESH (NX), BASE/NO OF LEVELS, AMR SWITCH, TENO SWITCH
! 02-SEP-2025:  RSC INTRODUCE TENO SWITCH
  READ(nccont,*)
  READ(nccont,*)nxgreq,nlevbq,nlevrq,nstmsw,ntensw
  READ(nccont,*)

! TIME STEPPING DATA
! ------------------
! TIME STEP, START STEP, NO OF STEPS, TIME STEP SWITCH
  READ(nccont,*)
  READ(nccont,*)tstepi,ntime1,ntime,nstpsw
  READ(nccont,*)

! STEPS BETWEEN DUMPS,REPORTS,STATISTICS,TIME-HISTORY
! ---------------------------------------------------
! DUMP OUTPUT FORMAT SWITCH (0=UNFORMATTED. 1=FORMATTED)
  READ(nccont,*)
  READ(nccont,*)ntdump,ntrept,ntstat,ntreso,nttime,ndofmt,nrofmt
  READ(nccont,*)

! COLD START SWITCH (0=COLD START, 1=RESTART)
! -----------------
! DUMP INPUT FORMAT SWITCH (0=UNFORMATTED. 1=FORMATTED)
  READ(nccont,*)
  READ(nccont,*)icflag,ndifmt
  READ(nccont,*)

! INITIAL TURBULENCE SWITCH (0=INITIAL TURBULENCE OFF, 1=ON)
! -------------------------
! RANDOM SEED, TURBULENCE PARAMETERS Rij,L
  READ(nccont,*)
  READ(nccont,*)
  READ(nccont,*)inturb,itseed,(sparam(jc),jc=1,nsparm)
  READ(nccont,*)

! STATIC MESH ADAPTION SWITCH, FLAME GENERATOR SWITCH (0=OFF, 1=ON)
! ---------------------------------------------------
  READ(nccont,*)
  READ(nccont,*)inmesh,inflam
  READ(nccont,*)

! DEFAULT INITIAL CONDITIONS
! --------------------------
  READ(nccont,*)
  READ(nccont,*)
  READ(nccont,*)prin,trin,urin,vrin,wrin,srin
  READ(nccont,*)
  READ(nccont,*)nspreq
  DO jspec = 1, nspreq
    READ(nccont,*)ispec,yrin(ispec)
  END DO
  READ(nccont,*)

! GLOBAL BOUNDARY CONDITION TYPES
! -------------------------------
  READ(nccont,*)
  READ(nccont,*)
  READ(nccont,*)
  READ(nccont,*)
  DO jface = 1,6
    READ(nccont,*)nglobc(jface),(ngbprm(jc,jface),jc=1,nbcpri),  &
        (rgbprm(jc,jface),jc=1,nbcprr)
    IF(nglobc(jface) == nsbci1)THEN
      READ(nccont,*)(rgbprc(jc,jface),jc=1,nbcprr)
    END IF
    IF(ngbprm(nbcpri,jface) > 0)THEN
      DO jspec = 1,ngbprm(nbcpri,jface)
        READ(nccont,*)ngbpry(jspec,jface),rgbpry(jspec,jface)
      END DO
    END IF
  END DO
  READ(nccont,*)

! -----------------------------------------------------------------------------

! MESH DE/REFINEMENT CRITERIA, INTERVAL, MIN/MAX MESH LEVELS
! ----------------------------------------------------------
! 02-SEP-2025:  RSC INTRODUCE ADAPTIVE INTERVALS
  READ(nccont,*)
  READ(nccont,*)dretol,ddetol,nmlmin,nmlmax,ntmint,ctmint,ctmxnt
  READ(nccont,*)

! -----------------------------------------------------------------------------

! MESH REFINEMENT SCALING FACTORS
! -------------------------------
  READ(nccont,*)
  READ(nccont,*)
  READ(nccont,*)sfrefd,sfreft,sfrefu(1),sfrefu(2),sfrefu(3),sfrefs
  READ(nccont,*)
  DO jspec = 1, nspreq
    READ(nccont,*)ispec,sfrefy(ispec)
  END DO
  READ(nccont,*)

! -----------------------------------------------------------------------------

! MIXTURE AVERAGED TRANSPORT
  nfmavt = 0
  nfmsor = 0
  nfmduf = 0
  wmltdr = 0.0D0
  READ(nccont,*)
  READ(nccont,*)
  READ(nccont,*)nfmavt,nfmsor,nfmduf,wmltdr
  READ(nccont,*)

! -----------------------------------------------------------------------------

! THERMAL RADIATION
  nfradn = 0
  trefrn = 3.0D2
  READ(nccont,*)
  READ(nccont,*)
  READ(nccont,*)nfradn,trefrn
  READ(nccont,*)

! -----------------------------------------------------------------------------

! READ END-OF-FILE LINE
  READ(nccont,*)

  CLOSE(nccont)

! =============================================================================

! COMPRESS THE DATA
! -----------------

! REQUIRED GLOBAL DOMAIN SIZE (x,y,z)
  ncount = 1
  parray(ncount) = xgdlen
  ncount = ncount + 1
  parray(ncount) = ygdlen
  ncount = ncount + 1
  parray(ncount) = zgdlen

! REQUIRED GLOBAL BASE MESH SIZE (NX), NO OF LEVELS, SWITCHES
! 02-SEP-2025:  RSC INTRODUCE TENO SWITCH
  ncount = ncount + 1
  parray(ncount) = REAL(nxgreq)
  ncount = ncount + 1
  parray(ncount) = REAL(nlevbq)
  ncount = ncount + 1
  parray(ncount) = REAL(nlevrq)
  ncount = ncount + 1
  parray(ncount) = REAL(nstmsw)
  ncount = ncount + 1
  parray(ncount) = REAL(ntensw)

! TIME STEP, START STEP, NO OF STEPS, TIME STEP SWITCH
  ncount = ncount + 1
  parray(ncount) = tstepi
  ncount = ncount + 1
  parray(ncount) = REAL(ntime1)
  ncount = ncount + 1
  parray(ncount) = REAL(ntime)
  ncount = ncount + 1
  parray(ncount) = REAL(nstpsw)

! STEPS BETWEEN DUMPS,REPORTS,STATISTICS,RESULTS,TIME STEP HISTORY;
! DUMP OUTPUT SWITCH,RESULTS SWITCH
  ncount = ncount + 1
  parray(ncount) = REAL(ntdump)
  ncount = ncount + 1
  parray(ncount) = REAL(ntrept)
  ncount = ncount + 1
  parray(ncount) = REAL(ntstat)
  ncount = ncount + 1
  parray(ncount) = REAL(ntreso)
  ncount = ncount + 1
  parray(ncount) = REAL(nttime)
  ncount = ncount + 1
  parray(ncount) = REAL(ndofmt)
  ncount = ncount + 1
  parray(ncount) = REAL(nrofmt)

! COLD START SWITCH, DUMP INPUT SWITCH
  ncount = ncount + 1
  parray(ncount) = REAL(icflag)
  ncount = ncount + 1
  parray(ncount) = REAL(ndifmt)

! INITIAL TURBULENCE
  ncount = ncount + 1
  parray(ncount) = REAL(inturb)
  ncount = ncount + 1
  parray(ncount) = REAL(itseed)
  DO jspec = 1, nsparm
    ncount = ncount + 1
    parray(ncount) = sparam(jspec)
  END DO

! MESH START OPTION
  ncount = ncount + 1
  parray(ncount) = REAL(inmesh)

! FLAME START OPTION
  ncount = ncount + 1
  parray(ncount) = REAL(inflam)

! DEFAULT INITIAL CONDITIONS
  ncount = ncount + 1
  parray(ncount) = prin
  ncount = ncount + 1
  parray(ncount) = trin
  ncount = ncount + 1
  parray(ncount) = urin
  ncount = ncount + 1
  parray(ncount) = vrin
  ncount = ncount + 1
  parray(ncount) = wrin
  ncount = ncount + 1
  parray(ncount) = srin
  ncount = ncount + 1
  parray(ncount) = REAL(nspreq)
  DO jspec = 1, nspreq
    ncount = ncount + 1
    parray(ncount) = yrin(jspec)
  END DO

! GLOBAL BOUNDARY CONDITION TYPES
  DO jface = 1,6
    ncount = ncount + 1
    parray(ncount) = REAL(nglobc(jface))
    DO jc = 1, nbcpri
      ncount = ncount + 1
      parray(ncount) = REAL(ngbprm(jc,jface))
    END DO
    DO jc = 1, nbcprr
      ncount = ncount + 1
      parray(ncount) = rgbprm(jc,jface)
    END DO
    IF(nglobc(jface) == nsbci1)THEN
      DO jc = 1, nbcprr
        ncount = ncount + 1
        parray(ncount) = rgbprc(jc,jface)
      END DO
    END IF
    IF(ngbprm(nbcpri,jface) > 0)THEN
      DO jspec = 1,ngbprm(nbcpri,jface)
        ncount = ncount + 1
        parray(ncount) = REAL(ngbpry(jspec,jface))
      END DO
      DO jspec = 1,ngbprm(nbcpri,jface)
        ncount = ncount + 1
        parray(ncount) = rgbpry(jspec,jface)
      END DO
    END IF
  END DO

! MESH REFINEMENT CRITERIA AND INTERVAL
! 02-SEP-2025:  RSC INTRODUCE ADAPTIVE INTERVALS
  ncount = ncount + 1
  parray(ncount) = dretol
  ncount = ncount + 1
  parray(ncount) = ddetol
  ncount = ncount + 1
  parray(ncount) = REAL(nmlmin)
  ncount = ncount + 1
  parray(ncount) = REAL(nmlmax)
  ncount = ncount + 1
  parray(ncount) = REAL(ntmint)
  ncount = ncount + 1
  parray(ncount) = ctmint
  ncount = ncount + 1
  parray(ncount) = ctmxnt

! MESH REFINEMENT SCALING FACTORS
  ncount = ncount + 1
  parray(ncount) = sfrefd
  ncount = ncount + 1
  parray(ncount) = sfreft
  ncount = ncount + 1
  parray(ncount) = sfrefu(1)
  ncount = ncount + 1
  parray(ncount) = sfrefu(2)
  ncount = ncount + 1
  parray(ncount) = sfrefu(3)
  ncount = ncount + 1
  parray(ncount) = sfrefs
  DO jspec = 1, nspreq
    ncount = ncount + 1
    parray(ncount) = sfrefy(jspec)
  END DO

! MIXTURE AVERAGED TRANSPORT
  ncount = ncount + 1
  parray(ncount) = REAL(nfmavt)
  ncount = ncount + 1
  parray(ncount) = REAL(nfmsor)
  ncount = ncount + 1
  parray(ncount) = REAL(nfmduf)
  ncount = ncount + 1
  parray(ncount) = wmltdr

  ! THERMAL RADIATION
  ncount = ncount + 1
  parray(ncount) = REAL(nfradn)
  ncount = ncount + 1
  parray(ncount) = trefrn

! BROADCAST COUNTER
  pcount(1) = REAL(ncount)

! CHECK BROADCAST COUNTER AGAINST BROADCAST ARRAY SIZE
! RSC 17-JUN-2024
  IF(ncount > nsizmx)THEN
    CALL erhand('CONTIN','broadcast array size too small.',3)
  END IF

! =============================================================================

END IF

! =============================================================================

! BROADCAST (OR RECEIVE) THE COUNTER
! ----------------------------------
CALL p_bcst(pcount(1),1,1,iroot)
ncount = nint(pcount(1))

! BROADCAST (OR RECEIVE) THE DATA
! -------------------------------
! RSC 17-JUN-2024
CALL p_bcst(parray,nsizmx,ncount,iroot)

! =============================================================================

! NOT THE LOWEST-RANKED PROCESSOR
IF(iproc /= 0)THEN

! =============================================================================

! UNCOMPRESS THE DATA
! -------------------

! REQUIRED GLOBAL GRID SIZE X,Y,Z
  ncount = 1
  xgdlen = parray(ncount)
  ncount = ncount + 1
  ygdlen = parray(ncount)
  ncount = ncount + 1
  zgdlen = parray(ncount)

! REQUIRED GLOBAL BASE MESH SIZE (NX), NO OF LEVELS, SWITCHES
! 02-SEP-2025:  RSC INTRODUCE TENO SWITCH
  ncount = ncount + 1
  nxgreq = nint(parray(ncount))
  ncount = ncount + 1
  nlevbq = nint(parray(ncount))
  ncount = ncount + 1
  nlevrq = nint(parray(ncount))
  ncount = ncount + 1
  nstmsw = nint(parray(ncount))
  ncount = ncount + 1
  ntensw = nint(parray(ncount))

! TIME STEP, START STEP, NO OF STEPS, TIME STEP SWITCH
  ncount = ncount + 1
  tstepi = parray(ncount)
  ncount = ncount + 1
  ntime1 = nint(parray(ncount))
  ncount = ncount + 1
  ntime = nint(parray(ncount))
  ncount = ncount + 1
  nstpsw = nint(parray(ncount))

! STEPS BETWEEN DUMPS,REPORTS,STATISTICS,RESULTS,TIME STEP HISTORY;
! DUMP OUTPUT SWITCH,RESULTS SWITCH
  ncount = ncount + 1
  ntdump = nint(parray(ncount))
  ncount = ncount + 1
  ntrept = nint(parray(ncount))
  ncount = ncount + 1
  ntstat = nint(parray(ncount))
  ncount = ncount + 1
  ntreso = nint(parray(ncount))
  ncount = ncount + 1
  nttime = nint(parray(ncount))
  ncount = ncount + 1
  ndofmt = nint(parray(ncount))
  ncount = ncount + 1
  nrofmt = nint(parray(ncount))

! COLD START SWITCH, DUMP INPUT SWITCH
  ncount = ncount + 1
  icflag = nint(parray(ncount))
  ncount = ncount + 1
  ndifmt = nint(parray(ncount))

! INITIAL TURBULENCE
  ncount = ncount + 1
  inturb = nint(parray(ncount))
  ncount = ncount + 1
  itseed = nint(parray(ncount))
  DO jspec = 1, nsparm
    ncount = ncount + 1
    sparam(jspec) = parray(ncount)
  END DO

! MESH START OPTION
  ncount = ncount + 1
  inmesh = nint(parray(ncount))

! FLAME START OPTION
  ncount = ncount + 1
  inflam = nint(parray(ncount))

! DEFAULT INITIAL CONDITIONS
  ncount = ncount + 1
  prin = parray(ncount)
  ncount = ncount + 1
  trin = parray(ncount)
  ncount = ncount + 1
  urin = parray(ncount)
  ncount = ncount + 1
  vrin = parray(ncount)
  ncount = ncount + 1
  wrin = parray(ncount)
  ncount = ncount + 1
  srin = parray(ncount)
  ncount = ncount + 1
  nspreq = nint(parray(ncount))
  DO jspec = 1, nspreq
    ncount = ncount + 1
    yrin(jspec) = parray(ncount)
  END DO

! GLOBAL BOUNDARY CONDITION TYPES
  DO jface = 1,6
    ncount = ncount + 1
    nglobc(jface) = nint(parray(ncount))
    DO jc = 1, nbcpri
      ncount = ncount + 1
      ngbprm(jc,jface) = nint(parray(ncount))
    END DO
    DO jc = 1, nbcprr
      ncount = ncount + 1
      rgbprm(jc,jface) = parray(ncount)
    END DO
    IF(nglobc(jface) == nsbci1)THEN
      DO jc = 1, nbcprr
        ncount = ncount + 1
        rgbprc(jc,jface) = parray(ncount)
      END DO
    END IF
    IF(ngbprm(nbcpri,jface) > 0)THEN
      DO jspec = 1,ngbprm(nbcpri,jface)
        ncount = ncount + 1
        ngbpry(jspec,jface) = nint(parray(ncount))
      END DO
      DO jspec = 1,ngbprm(nbcpri,jface)
        ncount = ncount + 1
        rgbpry(jspec,jface) = parray(ncount)
      END DO
    END IF
  END DO

! MESH REFINEMENT CRITERIA AND INTERVAL
! 02-SEP-2025:  RSC INTRODUCE ADAPTIVE INTERVALS
  ncount = ncount + 1
  dretol = parray(ncount)
  ncount = ncount + 1
  ddetol = parray(ncount)
  ncount = ncount + 1
  nmlmin = nint(parray(ncount))
  ncount = ncount + 1
  nmlmax = nint(parray(ncount))
  ncount = ncount + 1
  ntmint = nint(parray(ncount))
  ncount = ncount + 1
  ctmint = parray(ncount)
  ncount = ncount + 1
  ctmxnt = parray(ncount)

! MESH REFINEMENT SCALING FACTORS
  ncount = ncount + 1
  sfrefd = parray(ncount)
  ncount = ncount + 1
  sfreft = parray(ncount)
  ncount = ncount + 1
  sfrefu(1) = parray(ncount)
  ncount = ncount + 1
  sfrefu(2) = parray(ncount)
  ncount = ncount + 1
  sfrefu(3) = parray(ncount)
  ncount = ncount + 1
  sfrefs = parray(ncount)
  DO jspec = 1, nspreq
    ncount = ncount + 1
    sfrefy(jspec) = parray(ncount)
  END DO

! MIXTURE AVERAGED TRANSPORT
  ncount = ncount + 1
  nfmavt = nint(parray(ncount))
  ncount = ncount + 1
  nfmsor = nint(parray(ncount))
  ncount = ncount + 1
  nfmduf = nint(parray(ncount))
  ncount = ncount + 1
  wmltdr = parray(ncount)

! THERMAL RADIATION
  ncount = ncount + 1
  nfradn = nint(parray(ncount))
  ncount = ncount + 1
  trefrn = parray(ncount)

! =============================================================================

END IF

! =============================================================================


RETURN
END SUBROUTINE contin
