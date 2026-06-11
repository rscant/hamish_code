PROGRAM confix

! *****************************************************************************

! CONFIX
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 03-NOV-2025:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CONVERTS CONTROL DATA

! *****************************************************************************


! PARAMETERS
! ==========
INTEGER :: nccont,ncrept
PARAMETER(nccont = 1, ncrept = 7)
INTEGER :: ncmpmx,nfacmx,nspcmx
PARAMETER(ncmpmx = 3, nfacmx = 6, nspcmx = 100)
INTEGER :: nsparm,nbcprr,nbcpri
PARAMETER(nsparm = 7, nbcprr = 5, nbcpri = 5)
INTEGER :: nsbci1
PARAMETER(nsbci1 = 11)
CHARACTER*11 fncont,fnrept
PARAMETER(fncont = 'contold.dat', fnrept='contnew.dat')


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rgbpry(nspcmx,nfacmx)
DOUBLE PRECISION :: rgbprm(nbcprr,nfacmx)
DOUBLE PRECISION :: rgbprc(nbcprr,nfacmx)
DOUBLE PRECISION :: yrin(nspcmx)
DOUBLE PRECISION :: sfrefy(nspcmx)
DOUBLE PRECISION :: sfrefu(ncmpmx)
DOUBLE PRECISION :: sparam(nsparm)
DOUBLE PRECISION :: xgdlen,ygdlen,zgdlen
DOUBLE PRECISION :: tstepi
DOUBLE PRECISION :: prin,trin,urin,vrin,wrin,srin
DOUBLE PRECISION :: dretol,ddetol,ctmint,ctmxnt
DOUBLE PRECISION :: sfrefd,sfreft,sfrefs
DOUBLE PRECISION :: wmltdr,trefrn
INTEGER :: ngbpry(nspcmx,nfacmx)
INTEGER :: ngbprm(nbcpri,nfacmx)
INTEGER :: nglobc(nfacmx)
INTEGER :: nxgreq,nlevbq,nlevrq,nstmsw,ntensw
INTEGER :: ntime1,ntime,nstpsw
INTEGER :: ntdump,ntrept,ntstat,ntreso,nttime,ndofmt,nrofmt
INTEGER :: icflag,ndifmt
INTEGER :: inturb,itseed
INTEGER :: inmesh,inflam
INTEGER :: nmlmin,nmlmax,ntmint
INTEGER :: nfmavt,nfmsor,nfmduf,nfradn
INTEGER :: nspec

INTEGER :: ic,ispec,jspec,jface
INTEGER :: iline
CHARACTER*80 :: aline


! BEGIN
! =====

! =============================================================================

! READ AND REPORT THE CONTROL DATA
! ================================

! =============================================================================

! OPEN THE CONTROL FILE
OPEN(UNIT=nccont,FILE=fncont,STATUS='OLD',FORM='FORMATTED')

! OPEN THE REPORT FILE
OPEN(UNIT=ncrept,FILE=fnrept,STATUS='UNKNOWN',FORM='FORMATTED')

! =============================================================================

! CONTROL DATA HEADER
DO iline = 1,5
  READ(nccont,'(A)')aline
  WRITE(ncrept,'(A)')aline
END DO
READ(nccont,*)
WRITE(ncrept,*)

! GLOBAL DOMAIN SIZE (x,y,z)
READ(nccont,*)
WRITE(ncrept,'(A)')'Global domain size (x,y,z) in metres:'
READ(nccont,*)xgdlen,ygdlen,zgdlen
WRITE(ncrept,9300)xgdlen,ygdlen,zgdlen
READ(nccont,*)
WRITE(ncrept,*)

! GLOBAL BASE MESH SIZE
READ(nccont,*)
WRITE(ncrept,'(A)')  &
 'Global cells (x) init, base/max level, AMR (0/1=fix/adapt), R/TENO (0/1=R/T)'
READ(nccont,*)nxgreq,nlevbq,nlevrq,nstmsw,ntensw
WRITE(ncrept,9100)nxgreq,nlevbq,nlevrq,nstmsw,ntensw
READ(nccont,*)
WRITE(ncrept,*)

! NUMERICAL CONTROL
READ(nccont,*)
WRITE(ncrept,'(A)') 'Time step, start step, no of steps, switch (0/1=fix/adapt)'
READ(nccont,*)tstepi,ntime1,ntime,nstpsw
WRITE(ncrept,9200)tstepi,ntime1,ntime,nstpsw
READ(nccont,*)
WRITE(ncrept,*)
READ(nccont,*)
WRITE(ncrept,'(A)') &
 'Steps between dumps, reports, stats, results, t-hist; dump flag, results flag'
READ(nccont,*)ntdump,ntrept,ntstat,ntreso,nttime,ndofmt,nrofmt
WRITE(ncrept,9100)ntdump,ntrept,ntstat,ntreso,nttime,ndofmt,nrofmt
READ(nccont,*)
WRITE(ncrept,*)

! COLD START SWITCH
READ(nccont,*)
WRITE(ncrept,'(A)')  &
'Cold start switch (0/1=cold start/restart), dump i/p flag (0/1=un/formatted)'
READ(nccont,*)icflag,ndifmt
WRITE(ncrept,9100)icflag,ndifmt
READ(nccont,*)
WRITE(ncrept,*)

! INITIAL TURBULENCE GENERATOR
READ(nccont,*)
WRITE(ncrept,'(A)')'Initial turbulence generator'
READ(nccont,*)
WRITE(ncrept,'(A)')  &
 'switch (0=off, 1=new, 2=inlet);, random seed; turbulence parameters Rij, L'
READ(nccont,*)inturb,itseed,(sparam(ic),ic=1,nsparm)
WRITE(ncrept,9350)inturb,itseed,(sparam(ic),ic=1,nsparm)
READ(nccont,*)
WRITE(ncrept,*)

! FLAME START OPTION
READ(nccont,*)
WRITE(ncrept,'(A)')  &
 'Initial mesh adaption switch, flame generator switch (0=off, 1=on)'
READ(nccont,*)inmesh,inflam
WRITE(ncrept,9100)inmesh,inflam
READ(nccont,*)
WRITE(ncrept,*)

! DEFAULT INITIAL DATA
READ(nccont,*)
WRITE(ncrept,'(A)')'Default initial conditions'
READ(nccont,*)
WRITE(ncrept,'(A)')'pressure, temperature, velocity components u,v,w, level set'
READ(nccont,*)prin,trin,urin,vrin,wrin,srin
WRITE(ncrept,9300)prin,trin,urin,vrin,wrin,srin

! INITIAL SPECIES MASS FRACTIONS
READ(nccont,*)
WRITE(ncrept,'(A)')'species mass fractions'
READ(nccont,*)nspec
WRITE(ncrept,9100)nspec
DO jspec = 1,nspec
  READ(nccont,*)ispec,yrin(jspec)
  WRITE(ncrept,9500)jspec,yrin(jspec)
END DO
READ(nccont,*)
WRITE(ncrept,*)

! GLOBAL BOUNDARY CONDITION TYPES
READ(nccont,*)
WRITE(ncrept,'(A)')'Global outer boundary condition types:'
READ(nccont,*)
WRITE(ncrept,'(A)')  &
 'one per line: x-left; x-right; y-left; y-right; z-left; z-right'
READ(nccont,*)
WRITE(ncrept,'(A)')  &
 '(1=periodic; 1a=inlet; 2b=outlet; 3c=wall; a,b,c denotes BC subtype)'
READ(nccont,*)
WRITE(ncrept,'(A)')  &
 '(five integer and five real parameters allowed for each)'
DO jface = 1,6
  READ(nccont,*)nglobc(jface),(ngbprm(ic,jface),ic=1,nbcpri),  &
                              (rgbprm(ic,jface),ic=1,nbcprr)
  WRITE(ncrept,9600)nglobc(jface),(ngbprm(ic,jface),ic=1,nbcpri),  &
                                  (rgbprm(ic,jface),ic=1,nbcprr)
  IF(nglobc(jface) == nsbci1)THEN
    READ(nccont,*)(rgbprc(ic,jface),ic=1,nbcprr)
    WRITE(ncrept,9610)(rgbprc(ic,jface),ic=1,nbcprr)
  END IF
  IF(ngbprm(nbcpri,jface) > 0)THEN
    DO jspec = 1,ngbprm(nbcpri,jface)
      READ(nccont,*)ngbpry(jspec,jface),rgbpry(jspec,jface)
      WRITE(ncrept,9620)ngbpry(jspec,jface),rgbpry(jspec,jface)
    END DO
  END IF
END DO
READ(nccont,*)
WRITE(ncrept,*)

! MESH REFINEMENT CRITERIA, INTERVAL,MIN/MAX LEVELS
READ(nccont,*)
WRITE(ncrept,'(A)')  &
'Mesh ref/deref criteria, min/max ref levels, interval, interval min/max consts'
READ(nccont,*)dretol,ddetol,nmlmin,nmlmax,ntmint,ctmxnt
ctmint = ctmxnt/1.0D1
WRITE(ncrept,9700)dretol,ddetol,nmlmin,nmlmax,ntmint,ctmint,ctmxnt
READ(nccont,*)
WRITE(ncrept,*)

! MESH REFINEMENT SCALING FACTORS
READ(nccont,*)
WRITE(ncrept,'(A)')'Mesh refinement scaling factors'
READ(nccont,*)
WRITE(ncrept,'(A)')'pressure, temperature, velocity components u,v,w, level set'
READ(nccont,*)sfrefd,sfreft,sfrefu(1),sfrefu(2),sfrefu(3),sfrefs
WRITE(ncrept,9300)sfrefd,sfreft,sfrefu(1),sfrefu(2),sfrefu(3),sfrefs
READ(nccont,*)
WRITE(ncrept,'(A)')'species mass fractions'
DO jspec = 1,nspec
  READ(nccont,*)ispec,sfrefy(jspec)
  WRITE(ncrept,9400)jspec,sfrefy(jspec)
END DO
READ(nccont,*)
WRITE(ncrept,*)

! MIXTURE AVERAGED TRANSPORT
READ(nccont,*)
WRITE(ncrept,'(A)')'Molecular transport control data'
READ(nccont,*)
WRITE(ncrept,'(A)')'switches: mix.av, Soret, Dufour; TDR max.mol.mass'
READ(nccont,*)nfmavt,nfmsor,nfmduf,wmltdr
WRITE(ncrept,9800)nfmavt,nfmsor,nfmduf,wmltdr
READ(nccont,*)
WRITE(ncrept,*)

! THERMAL RADIATION
READ(nccont,*)
WRITE(ncrept,'(A)')'Thermal radiation control data'
READ(nccont,*)
WRITE(ncrept,'(A)')'switch; reference temperature'
READ(nccont,*)nfradn,trefrn
WRITE(ncrept,9900)nfradn,trefrn
READ(nccont,*)
WRITE(ncrept,*)

WRITE(ncrept,'(A)')'End of file'

! =============================================================================

! CLOSE THE INPUT FILE
CLOSE(nccont)

! CLOSE THE OUTPUT FILE
CLOSE(ncrept)

! =============================================================================

STOP

! FORMATS FOR OUTPUT OF INITIAL DATA
9100  FORMAT(9I7)
9200  FORMAT(1PE12.4,3I8)
9300  FORMAT(6(1PE12.4))
9350  FORMAT(2I4,7(1PE10.2))
9400  FORMAT(I7,1PE12.4)
9500  FORMAT(I7,1PE15.7)
9600  FORMAT(I2,5I5,5(1PE10.2))
9610  FORMAT(7X,5(1PE12.4))
9620  FORMAT(7X,I5,1PE12.4)
9700  FORMAT(2(1PE12.4),3I8,2(1PE12.4))
9800  FORMAT(3I7,4X,1PE12.4)
9900  FORMAT(I7,4X,1PE12.4)

END PROGRAM confix
