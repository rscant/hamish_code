SUBROUTINE conrep

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CONREP
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 05-OCT-2008:  CREATED
! 11-JUN-2020:  RSC MODIFIED FOR NSCBC INFLOW
! 22-AUG-2024:  RSC UPDATE FIND EOF

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REPORTS CONTROL DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: fornow
INTEGER :: ic,jspec,jface


! BEGIN
! =====

! =============================================================================

! REPORT THE CONTROL DATA
! =======================

IF(iproc == 0)THEN

! =============================================================================

! OPEN THE REPORT FILE
  OPEN(UNIT=ncrept,FILE=fnrept,STATUS='OLD',FORM='FORMATTED')

! FIND EOF
  DO
    READ(ncrept,'(A)',END=1000)
  END DO
  1000 BACKSPACE(ncrept)

! =============================================================================

! CONTROL DATA HEADER
  WRITE(ncrept,*)
  WRITE(ncrept,*)'Control data:'
  WRITE(ncrept,*)'------------'
  WRITE(ncrept,*)

! GLOBAL DOMAIN SIZE (x,y,z)
  WRITE(ncrept,*)'Global domain size (x,y,z) in metres:'
  WRITE(ncrept,9300)xgdlen,ygdlen,zgdlen
  WRITE(ncrept,*)

! GLOBAL BASE MESH SIZE
  WRITE(ncrept,*)  &
 'Global cells (x) init, base/max level, AMR (0/1=fix/adapt), R/TENO (0/1=R/T)'
  WRITE(ncrept,9100)nxgreq,nlevbq,nlevrq,nstmsw,ntensw
  WRITE(ncrept,*)

! NUMERICAL CONTROL
  WRITE(ncrept,*) 'Time step, start step, no of steps, switch (0/1=fix/adapt)'
  WRITE(ncrept,9200)tstepi,ntime1,ntime,nstpsw
  WRITE(ncrept,*)
  WRITE(ncrept,*) &
 'Steps between dumps, reports, stats, results, t-hist; dump flag, results flag'
  WRITE(ncrept,9100) ntdump,ntrept,ntstat,ntreso,nttime,ndofmt,nrofmt
  WRITE(ncrept,*)

! COLD START SWITCH
  WRITE(ncrept,*)'Cold start switch (0/1=cold start/restart), dump i/p flag:'
  WRITE(ncrept,9100)icflag,ndifmt
  WRITE(ncrept,*)

! INITIAL TURBULENCE GENERATOR
  WRITE(ncrept,*)'Initial turbulence generator'
  WRITE(ncrept,*) '  switch, random seed; turbulence parameters Rij; L:'
  WRITE(ncrept,9100)inturb,itseed
  WRITE(ncrept,9300)(sparam(ic),ic=1,nsparm-1)
  WRITE(ncrept,9300)sparam(nsparm)
  WRITE(ncrept,*)

! FLAME START OPTION
  WRITE(ncrept,*) 'Initial mesh adaption switch, flame generator switch:'
  WRITE(ncrept,9100)inmesh,inflam
  WRITE(ncrept,*)

! DEFAULT INITIAL DATA
  WRITE(ncrept,*)'Default initial conditions'
  WRITE(ncrept,*)'pressure, temperature, u,v,w, level set'
  WRITE(ncrept,9300)prin,trin,urin,vrin,wrin,srin
! CHECK NUMBER OF SPECIES
  IF(nspreq /= nspcmx)THEN
    WRITE(ncrept,*)'Warning: INDATA: mismatch in no. of species'
    WRITE(ncrept,*)'Global value:'
    WRITE(ncrept,9100)nspcmx
    WRITE(ncrept,*)'Required value in control file:'
    WRITE(ncrept,9100)nspreq
    WRITE(ncrept,*)'Global value takes precedence'
    WRITE(ncrept,*)
  END IF
  nspec = nspcmx

! INITIAL SPECIES MASS FRACTIONS
  WRITE(ncrept,*)'species mass fractions'
  DO jspec = 1,nspec
    WRITE(ncrept,9500)jspec,yrin(jspec)
  END DO
! CHECK INITIAL SPECIES MASS FRACTIONS
  fornow = zero
  DO jspec = 1,nspec
    fornow = fornow + yrin(jspec)
  END DO
  IF(ABS(fornow-one) > ytoler)THEN
    WRITE(ncrept,*)  &
        'Warning: INDATA: initial mass fractions do not sum to unity'
    WRITE(ncrept,*)
  END IF
  WRITE(ncrept,*)

! GLOBAL BOUNDARY CONDITION TYPES
  WRITE(ncrept,*)'Global outer boundary condition types:'
  WRITE(ncrept,*)'x-left,right, y-left,right, z-left,right'
  DO jface = 1,6
    WRITE(ncrept,9600)nglobc(jface), (ngbprm(ic,jface),ic=1,nbcpri)
    WRITE(ncrept,9610)(rgbprm(ic,jface),ic=1,nbcprr)
    IF(nglobc(jface) == nsbci1)THEN
      WRITE(ncrept,9610)(rgbprc(ic,jface),ic=1,nbcprr)
    END IF
    IF(ngbprm(nbcpri,jface) > 0)THEN
      DO jspec = 1,ngbprm(nbcpri,jface)
        WRITE(ncrept,9620)ngbpry(jspec,jface),rgbpry(jspec,jface)
      END DO
    END IF
  END DO
  WRITE(ncrept,*)

! MESH REFINEMENT CRITERIA, INTERVAL,MIN/MAX LEVELS
  WRITE(ncrept,*)  &
'Mesh ref/deref criteria, min/max ref levels, interval, interval min/max consts'
  WRITE(ncrept,9700)dretol,ddetol,nmlmin,nmlmax,ntmint,ctmint,ctmxnt
  WRITE(ncrept,*)

! MESH REFINEMENT SCALING FACTORS
  WRITE(ncrept,*)'Mesh refinement scaling factors'
  WRITE(ncrept,*)'pressure, temperature, u,v,w, level set'
  WRITE(ncrept,9300)sfrefd,sfreft,sfrefu(1),sfrefu(2),sfrefu(3), sfrefs
  WRITE(ncrept,*)'species mass fractions'
  DO jspec = 1,nspec
    WRITE(ncrept,9400)jspec,sfrefy(jspec)
  END DO
  WRITE(ncrept,*)

! MIXTURE AVERAGED TRANSPORT
  WRITE(ncrept,*)'Molecular transport control data'
  WRITE(ncrept,*)'switches: mix.av, Soret, Dufour; TDR max.mol.mass'
  WRITE(ncrept,9800)nfmavt,nfmsor,nfmduf,wmltdr
  WRITE(ncrept,*)

! THERMAL RADIATION
  WRITE(ncrept,*)'Thermal radiation control data'
  WRITE(ncrept,*)'switch; reference temperature'
  WRITE(ncrept,9900)nfradn,trefrn
  WRITE(ncrept,*)

  WRITE(ncrept,*)'End of initial data'
  WRITE(ncrept,*)'-------------------'
  WRITE(ncrept,*)
  WRITE(ncrept,9000)cldash

! =============================================================================

! CLOSE THE REPORT FILE
  CLOSE(ncrept)

! =============================================================================

END IF

! =============================================================================

! END OF REPORTING OF CONTROL DATA

! =============================================================================

RETURN

! FORMATS FOR OUTPUT OF INITIAL DATA
9000  FORMAT(a79)
9100  FORMAT(9I8)
9200  FORMAT(1PE12.4,3I8)
9300  FORMAT(6(1PE12.4))
9400  FORMAT(i7,1PE12.4)
9500  FORMAT(i7,1PE15.7)
9600  FORMAT(i5,2X,5I8)
9610  FORMAT(7X,5(1PE12.4))
9620  FORMAT(7X,i5,1PE12.4)
9700  FORMAT(2(1PE12.4),3I8,2(1PE12.4))
9800  FORMAT(3I7,4X,1PE12.4)
9900  FORMAT(i7,4X,1PE12.4)

END SUBROUTINE conrep
