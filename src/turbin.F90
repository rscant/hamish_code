SUBROUTINE turbin

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! TURBIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-JUN-2008:  CREATED
! 22-AUG-2024:  RSC UPDATE FIND EOF

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! INITIALISES THE TURBULENT FIELD
! USING THE DIFFUSION METHOD OF
! A.KEMPF, A.KLEIN, J.JANICKA: FTAC 74, 67-84, 2005

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETER
! =========
DOUBLE PRECISION :: dcstab
PARAMETER(dcstab = 1.5D-1)


! FUNCTIONS
! =========
DOUBLE PRECISION :: ranunt
EXTERNAL ranunt


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rcelno(npromx)
DOUBLE PRECISION :: upmean(npromx),upvarn(npromx)
DOUBLE PRECISION :: ulmean(ncmpmx),ugmean(ncmpmx)
DOUBLE PRECISION :: ulvarn(ncmpmx),ugvarn(ncmpmx),tkeval
DOUBLE PRECISION :: ulcvar(ncmpmx),ugcvar(ncmpmx),ulvdev(ncmpmx)
DOUBLE PRECISION :: bans11,bans22,bans33,bans12,bans13,bans23
DOUBLE PRECISION :: dddelt,dlscal
DOUBLE PRECISION :: rgceln
DOUBLE PRECISION :: fornow
INTEGER :: ncelno(npromx)
INTEGER :: maxlvl,mxglvl
INTEGER :: jcell,jproc,jlevel,iprop1
INTEGER :: jsteps,nsteps
INTEGER :: iseed


! BEGIN
! =====

! =============================================================================

! INITIALISE
! ----------

! TURBULENCE PARAMETERS
uprime(1) = SQRT(sparam(1))
uprime(2) = SQRT(sparam(2))
uprime(3) = SQRT(sparam(3))
dlscal = sparam(7)

! CELL MAX LEVELS
maxlvl = 0
mxglvl = 0

! PROCESSOR ID
iprop1 = iproc + 1


! GENERATE THE INITIAL RANDOM FIELD
! ---------------------------------
IF(itseed >= 0)THEN

! LOCAL INITIALISATION
! --------------------
! EFFICIENT, BUT DOES NOT ENSURE REPEATABILITY
! WHEN USING DIFFERENT PROCESSOR COUNTS

! RANDOM SEED MUST BE DIFFERENT FOR EVERY PROCESSOR
  iseed = itseed + iproc
  CALL ranint(iseed)

! RUN THROUGH ALL LOCAL CELLS
  DO jcell = 1, ncell

!   SCALING FACTOR
    jlevel = nlevel(jcell)
    fornow = ovsize(jlevel)
    fornow = SQRT(fornow*fornow*fornow)

!   SAVE THE MAX LEVEL
    maxlvl = MAX(jlevel,maxlvl)

!   GET AND SAVE THREE RANDOM RUMBERS PER CELL
    urun(1,jcell) = two*ranunt(iseed) - one
    urun(1,jcell) = urun(1,jcell)*fornow
    urun(2,jcell) = two*ranunt(iseed) - one
    urun(2,jcell) = urun(2,jcell)*fornow
    urun(3,jcell) = two*ranunt(iseed) - one
    urun(3,jcell) = urun(3,jcell)*fornow

  END DO

ELSE

! GLOBAL INITIALISATION
! ---------------------
! ENSURES REPEATABILITY OF THE PROBLEM
! WHEN USING DIFFERENT PROCESSOR COUNTS

! RANDOM SEED MUST BE IDENTICAL FOR EVERY PROCESSOR
  iseed = itseed
  CALL ranint(iseed)

! SEND THE LOCAL CELL COUNT AND GATHER ALL THE OTHERS
  CALL p_gthi(ncell,1,ncelno,npromx)

! SWEEP THROUGH GLOBAL PHYSICAL SPACE
  DO jproc = 1, iproc

!   LOWER-RANKED PROCESSORS
    DO jcell = 1, ncelno(jproc)

!     GET AND DISCARD THREE RANDOM NUMBERS PER CELL
      fornow = ranunt(iseed)
      fornow = ranunt(iseed)
      fornow = ranunt(iseed)

    END DO

  END DO

! LOCAL PROCESSOR
  DO jcell = 1, ncell

!   SCALING FACTOR
    jlevel = nlevel(jcell)
    fornow = ovsize(jlevel)
    fornow = SQRT(fornow*fornow*fornow)

!   SAVE THE MAX LEVEL
    maxlvl = MAX(jlevel,maxlvl)

!   GET AND SAVE THREE RANDOM RUMBERS PER CELL
    urun(1,jcell) = two*ranunt(iseed) - one
    urun(1,jcell) = urun(1,jcell)*fornow
    urun(2,jcell) = two*ranunt(iseed) - one
    urun(2,jcell) = urun(2,jcell)*fornow
    urun(3,jcell) = two*ranunt(iseed) - one
    urun(3,jcell) = urun(3,jcell)*fornow

  END DO

END IF

! =============================================================================

! DIFFUSE
! -------

! FIND THE SMALLEST CELL (HIGHEST LEVEL) IN THE GLOBAL DOMAIN
CALL p_gmxi(maxlvl,mxglvl)
fornow = hcsize(mxglvl)

! DIFFUSION TIMESTEP
dddelt = dcstab*fornow*fornow

! REQUIRED NUMBER OF TIMESTEPS
fornow = two*pi*dddelt
nsteps = 1 + INT(dlscal*dlscal/fornow)

! TIME STEPPING
DO jsteps = 1, nsteps

! PARALLEL TRANSFER
  CALL partrb

! EVALUATE RHS
  CALL diftrb

! UPDATE
  DO jcell = 1, ncell

    urun(1,jcell) = urun(1,jcell) + dcstab*urhs(1,jcell)
    urun(2,jcell) = urun(2,jcell) + dcstab*urhs(2,jcell)
    urun(3,jcell) = urun(3,jcell) + dcstab*urhs(3,jcell)

  END DO

END DO

! =============================================================================

! NORMALISE
! ---------

! -----------------------------------------------------------------------------

! REAL VALUES OF CELL COUNTS
rgceln = zero
DO jproc = 1, nproc
  rcelno(jproc) = REAL(ncelno(jproc))
  rgceln = rgceln + rcelno(jproc)
END DO

! -----------------------------------------------------------------------------

! MEANS
! -----

! LOCAL MEANS
ulmean(1) = zero
ulmean(2) = zero
ulmean(3) = zero
DO jcell = 1, ncell

  ulmean(1) = ulmean(1) + urun(1,jcell)
  ulmean(2) = ulmean(2) + urun(2,jcell)
  ulmean(3) = ulmean(3) + urun(3,jcell)

END DO
ulmean(1) = ulmean(1)/rcelno(iprop1)
ulmean(2) = ulmean(2)/rcelno(iprop1)
ulmean(3) = ulmean(3)/rcelno(iprop1)

! GLOBAL MEANS
CALL p_gthr(ulmean(1),1,upmean,npromx)
ugmean(1) = zero
DO jproc = 1, nproc
  ugmean(1) = ugmean(1) + upmean(jproc)*rcelno(jproc)
END DO
ugmean(1) = ugmean(1)/rgceln

CALL p_gthr(ulmean(2),1,upmean,npromx)
ugmean(2) = zero
DO jproc = 1, nproc
  ugmean(2) = ugmean(2) + upmean(jproc)*rcelno(jproc)
END DO
ugmean(2) = ugmean(2)/rgceln

CALL p_gthr(ulmean(3),1,upmean,npromx)
ugmean(3) = zero
DO jproc = 1, nproc
  ugmean(3) = ugmean(3) + upmean(jproc)*rcelno(jproc)
END DO
ugmean(3) = ugmean(3)/rgceln

! ADJUST THE GLOBAL MEAN TO ZERO
DO jcell = 1, ncell

  urun(1,jcell) = urun(1,jcell) - ugmean(1)
  urun(2,jcell) = urun(2,jcell) - ugmean(2)
  urun(3,jcell) = urun(3,jcell) - ugmean(3)

END DO

! -----------------------------------------------------------------------------

! VARIANCES
! ---------

! LOCAL VARIANCES
ulvarn(1) = zero
ulvarn(2) = zero
ulvarn(3) = zero
DO jcell = 1, ncell

  ulvarn(1) = ulvarn(1) + urun(1,jcell)*urun(1,jcell)
  ulvarn(2) = ulvarn(2) + urun(2,jcell)*urun(2,jcell)
  ulvarn(3) = ulvarn(3) + urun(3,jcell)*urun(3,jcell)

END DO
ulvarn(1) = ulvarn(1)/rcelno(iprop1)
ulvarn(2) = ulvarn(2)/rcelno(iprop1)
ulvarn(3) = ulvarn(3)/rcelno(iprop1)

! GLOBAL VARIANCES
CALL p_gthr(ulvarn(1),1,upvarn,npromx)
ugvarn(1) = zero
DO jproc = 1, nproc
  ugvarn(1) = ugvarn(1) + upvarn(jproc)*rcelno(jproc)
END DO
ugvarn(1) = ugvarn(1)/rgceln

CALL p_gthr(ulvarn(2),1,upvarn,npromx)
ugvarn(2) = zero
DO jproc = 1, nproc
  ugvarn(2) = ugvarn(2) + upvarn(jproc)*rcelno(jproc)
END DO
ugvarn(2) = ugvarn(2)/rgceln

CALL p_gthr(ulvarn(3),1,upvarn,npromx)
ugvarn(3) = zero
DO jproc = 1, nproc
  ugvarn(3) = ugvarn(3) + upvarn(jproc)*rcelno(jproc)
END DO
ugvarn(3) = ugvarn(3)/rgceln

! ADJUST THE GLOBAL VARIANCES TO UNITY
DO jcell = 1, ncell

  urun(1,jcell) = urun(1,jcell)/SQRT(ugvarn(1))
  urun(2,jcell) = urun(2,jcell)/SQRT(ugvarn(2))
  urun(3,jcell) = urun(3,jcell)/SQRT(ugvarn(3))

END DO

! =============================================================================

! APPLY REYNOLDS STRESSES
! -----------------------

! NORMAL STRESSES ONLY FOR NOW
DO jcell = 1, ncell

  urun(1,jcell) = urun(1,jcell)*uprime(1)
  urun(2,jcell) = urun(2,jcell)*uprime(2)
  urun(3,jcell) = urun(3,jcell)*uprime(3)

END DO

! =============================================================================

! RECOMPUTE MEANS AND VARIANCES TO CHECK
! --------------------------------------

! LOCAL MEANS
ulmean(1) = zero
ulmean(2) = zero
ulmean(3) = zero
DO jcell = 1, ncell

  ulmean(1) = ulmean(1) + urun(1,jcell)
  ulmean(2) = ulmean(2) + urun(2,jcell)
  ulmean(3) = ulmean(3) + urun(3,jcell)

END DO
ulmean(1) = ulmean(1)/rcelno(iprop1)
ulmean(2) = ulmean(2)/rcelno(iprop1)
ulmean(3) = ulmean(3)/rcelno(iprop1)

! GLOBAL MEANS
CALL p_gthr(ulmean(1),1,upmean,npromx)
ugmean(1) = zero
DO jproc = 1, nproc
  ugmean(1) = ugmean(1) + upmean(jproc)*rcelno(jproc)
END DO
ugmean(1) = ugmean(1)/rgceln

CALL p_gthr(ulmean(2),1,upmean,npromx)
ugmean(2) = zero
DO jproc = 1, nproc
  ugmean(2) = ugmean(2) + upmean(jproc)*rcelno(jproc)
END DO
ugmean(2) = ugmean(2)/rgceln

CALL p_gthr(ulmean(3),1,upmean,npromx)
ugmean(3) = zero
DO jproc = 1, nproc
  ugmean(3) = ugmean(3) + upmean(jproc)*rcelno(jproc)
END DO
ugmean(3) = ugmean(3)/rgceln


! LOCAL VARIANCES
ulvarn(1) = zero
ulvarn(2) = zero
ulvarn(3) = zero
DO jcell = 1, ncell

  fornow = urun(1,jcell) - ugmean(1)
  ulvarn(1) = ulvarn(1) + fornow*fornow
  fornow = urun(2,jcell) - ugmean(2)
  ulvarn(2) = ulvarn(2) + fornow*fornow
  fornow = urun(3,jcell) - ugmean(3)
  ulvarn(3) = ulvarn(3) + fornow*fornow

END DO
ulvarn(1) = ulvarn(1)/rcelno(iprop1)
ulvarn(2) = ulvarn(2)/rcelno(iprop1)
ulvarn(3) = ulvarn(3)/rcelno(iprop1)

! GLOBAL VARIANCES
CALL p_gthr(ulvarn(1),1,upvarn,npromx)
ugvarn(1) = zero
DO jproc = 1, nproc
  ugvarn(1) = ugvarn(1) + upvarn(jproc)*rcelno(jproc)
END DO
ugvarn(1) = ugvarn(1)/rgceln

CALL p_gthr(ulvarn(2),1,upvarn,npromx)
ugvarn(2) = zero
DO jproc = 1, nproc
  ugvarn(2) = ugvarn(2) + upvarn(jproc)*rcelno(jproc)
END DO
ugvarn(2) = ugvarn(2)/rgceln

CALL p_gthr(ulvarn(3),1,upvarn,npromx)
ugvarn(3) = zero
DO jproc = 1, nproc
  ugvarn(3) = ugvarn(3) + upvarn(jproc)*rcelno(jproc)
END DO
ugvarn(3) = ugvarn(3)/rgceln


! LOCAL COVARIANCES
ulcvar(1) = zero
ulcvar(2) = zero
ulcvar(3) = zero
DO jcell = 1, ncell

  ulvdev(1) = urun(1,jcell) - ugmean(1)
  ulvdev(2) = urun(2,jcell) - ugmean(2)
  ulvdev(3) = urun(3,jcell) - ugmean(3)
  ulcvar(1) = ulcvar(1) + ulvdev(1)*ulvdev(2)
  ulcvar(2) = ulcvar(2) + ulvdev(1)*ulvdev(3)
  ulcvar(3) = ulcvar(3) + ulvdev(2)*ulvdev(3)

END DO
ulcvar(1) = ulcvar(1)/rcelno(iprop1)
ulcvar(2) = ulcvar(2)/rcelno(iprop1)
ulcvar(3) = ulcvar(3)/rcelno(iprop1)

! GLOBAL VARIANCES
CALL p_gthr(ulcvar(1),1,upvarn,npromx)
ugcvar(1) = zero
DO jproc = 1, nproc
  ugcvar(1) = ugcvar(1) + upvarn(jproc)*rcelno(jproc)
END DO
ugcvar(1) = ugcvar(1)/rgceln

CALL p_gthr(ulcvar(2),1,upvarn,npromx)
ugcvar(2) = zero
DO jproc = 1, nproc
  ugcvar(2) = ugcvar(2) + upvarn(jproc)*rcelno(jproc)
END DO
ugcvar(2) = ugcvar(2)/rgceln

CALL p_gthr(ulcvar(3),1,upvarn,npromx)
ugcvar(3) = zero
DO jproc = 1, nproc
  ugcvar(3) = ugcvar(3) + upvarn(jproc)*rcelno(jproc)
END DO
ugcvar(3) = ugcvar(3)/rgceln


! TURBULENCE KINETIC ENERGY
! -------------------------
fornow = ugvarn(1) + ugvarn(2) + ugvarn(3)
tkeval = half*fornow

! ANISOTROPY
! ----------
bans11 = ugvarn(1)/fornow - thrd
bans22 = ugvarn(2)/fornow - thrd
bans33 = ugvarn(3)/fornow - thrd
bans12 = ugcvar(1)/fornow
bans13 = ugcvar(2)/fornow
bans23 = ugcvar(3)/fornow

! =============================================================================

! INITIAL TURBULENCE REPORT
! -------------------------

! WRITE TO REPORT FILE
IF(iproc == 0)THEN

  OPEN(UNIT=ncrept,FILE=fnrept,STATUS='OLD',FORM='FORMATTED')

! FIND EOF
  DO
    READ(ncrept,9000,END=1000)
  END DO
  1000 BACKSPACE(ncrept)

  WRITE(ncrept,*)'Turbulence field initialisation report'
  WRITE(ncrept,*)'--------------------------------------'
  WRITE(ncrept,*)

  WRITE(ncrept,*)'Number of diffusion steps:'
  WRITE(ncrept,'(I7)')nsteps
  WRITE(ncrept,*)

  WRITE(ncrept,*)'Velocity means:'
  WRITE(ncrept,'(3(1PE15.7))')ugmean(1),ugmean(2),ugmean(3)
  WRITE(ncrept,*)

  WRITE(ncrept,*)'Velocity variances:'
  WRITE(ncrept,'(3(1PE15.7))')ugvarn(1),ugvarn(2),ugvarn(3)
  WRITE(ncrept,*)

  WRITE(ncrept,*)'Velocity covariances:'
  WRITE(ncrept,'(3(1PE15.7))')ugcvar(1),ugcvar(2),ugcvar(3)
  WRITE(ncrept,*)

  WRITE(ncrept,*)'Turbulence kinetic energy; length scale'
  WRITE(ncrept,'(2(1PE15.7))')tkeval,dlscal
  WRITE(ncrept,*)

  WRITE(ncrept,*)'Anisotropy'
  WRITE(ncrept,'(6(1PE12.4))')bans11,bans22,bans33, bans12,bans13,bans23
  WRITE(ncrept,*)

  WRITE(ncrept,9900)cldash
  WRITE(ncrept,*)

  CLOSE(ncrept)

END IF

! =============================================================================

RETURN

9000  FORMAT(a)
9900  FORMAT(a79)

END SUBROUTINE turbin
