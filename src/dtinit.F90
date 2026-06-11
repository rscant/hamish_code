SUBROUTINE dtinit

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! DTINIT
! ======

! AUTHOR
! ------
! R.S.CANT -- CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-JUN-2008:  CREATED
! 20-NOV-2010:  UPDATED FOR LOW-ORDER RK SCHEMES

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! INITIALISES RK TIME-STEPPING SCHEME

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: acofrk(nrkmax),bcofrk(nrkmax),bhatrk(nrkmax)
DOUBLE PRECISION :: alsvrk(nrkmax),alrnrk(nrkmax)
INTEGER :: jcell,jspec


! BEGIN
! =====

! =============================================================================

! VALUES DEFINED IN THIS BLOCK FOR

! ERK COEFFICIENTS
! ERK ERROR ESTIMATION NORMALISING VALUES
! ERK TIME STEP CONTROLLER COEFFICIENTS
! ERK TOLERANCES AND LIMITS

! -----------------------------------------------------------------------------

!! ERK SCHEME RK2(1)2[2R]
!! ----------------------
! nrkstp = 2

! acofrk(1) = 2.0D0/3.0D0
! acofrk(2) = zero

! bcofrk(1) = 1.0D0/4.0D0
! bcofrk(2) = 3.0D0/4.0D0

! bhatrk(1) = 6.0D-1
! bhatrk(2) = 4.0D-1

! alsvrk(1) = zero
! alsvrk(2) = zero

! alrnrk(1) = one
! alrnrk(2) = one

! -----------------------------------------------------------------------------

!! ERK SCHEME RK2(1)2[2R](Huen)
!! ----------------------------
! nrkstp = 2

! acofrk(1) = one
! acofrk(2) = zero

! bcofrk(1) = half
! bcofrk(2) = half

! bhatrk(1) = 7.5D-1
! bhatrk(2) = 2.5D-1

! alsvrk(1) = zero
! alsvrk(2) = zero

! alrnrk(1) = one
! alrnrk(2) = one

! -----------------------------------------------------------------------------

!! ERK SCHEME RK3(2)3[2R+] Wray 1
!! ------------------------------
! nrkstp = 3

! acofrk(1) = 8.0D0/1.5D1
! acofrk(2) = 5.0D0/1.2D1
! acofrk(3) = zero

! bcofrk(1) = 1.0D0/4.0D0
! bcofrk(2) = 0.0D0
! bcofrk(3) = 3.0D0/4.0D0

! bhatrk(1) = 1.5D-1
! bhatrk(2) = 5.0D-1
! bhatrk(3) = 3.5D-1

! alsvrk(1) = zero
! alsvrk(2) = zero
! alsvrk(3) = zero

! alrnrk(1) = one
! alrnrk(2) = one
! alrnrk(3) = one

! -----------------------------------------------------------------------------

!! ERK SCHEME RK3(2)3[2R+] Wray 2
!! ------------------------------
! nrkstp = 3

! acofrk(1) = 2.0D0/3.0D0
! acofrk(2) = 5.0D0/1.2D1
! acofrk(3) = zero

! bcofrk(1) = 1.0D0/4.0D0
! bcofrk(2) = 3.0D0/2.0D1
! bcofrk(3) = 3.0D0/5.0D0

! bhatrk(1) = 2.5D-1
! bhatrk(2) = 5.0D-1
! bhatrk(3) = 2.5D-1

! alsvrk(1) = zero
! alsvrk(2) = zero
! alsvrk(3) = zero

! alrnrk(1) = one
! alrnrk(2) = one
! alrnrk(3) = one

! -----------------------------------------------------------------------------

!! ERK SCHEME RK3(2)3[2R+]M
!! ------------------------
! nrkstp = 3

! acofrk(1) = 5.56769001341702D-1
! acofrk(2) = 4.23701919118994D-1
! acofrk(3) = zero

! bcofrk(1) = 2.48730621581008D-1
! bcofrk(2) = 4.47675811160560D-2
! bcofrk(3) = 7.06501797302936D-1

! bhatrk(1) = 1.7D-1
! bhatrk(2) = 5.0248D-1
! bhatrk(3) = 3.2752D-1

! alsvrk(1) = zero
! alsvrk(2) = zero
! alsvrk(3) = zero

! alrnrk(1) = one
! alrnrk(2) = one
! alrnrk(3) = one

! -----------------------------------------------------------------------------

!! ERK SCHEME RK3(2)3[2R+]N
!! ------------------------
! nrkstp = 3

! acofrk(1) = 7.55726351960521D-1
! acofrk(2) = 3.86954477298316D-1
! acofrk(3) = zero

! bcofrk(1) = 2.45170287301682D-1
! bcofrk(2) = 1.84896052190911D-1
! bcofrk(3) = 5.69933660507406D-1

! bhatrk(1) = 2.1D-1
! bhatrk(2) = 5.057D-2
! bhatrk(3) = 7.8494D-1

! alsvrk(1) = zero
! alsvrk(2) = zero
! alsvrk(3) = zero

! alrnrk(1) = one
! alrnrk(2) = one
! alrnrk(3) = one

! -----------------------------------------------------------------------------

!! ERK SCHEME RK3(2)4[2R+]C
!! ------------------------
! nrkstp = 4

! acofrk(1) = 11847461282814D0/36547543011857D0
! acofrk(2) = 3943225443063D0/7078155732230D0
! acofrk(3) = -346793006927D0/4029903576067D0
! acofrk(4) = zero

! bcofrk(1) = 1017324711453D0/9774461848756D0
! bcofrk(2) = 8237718856693D0/13685301971492D0
! bcofrk(3) = 57731312506979D0/19404895981398D0
! bcofrk(4) = -101169746363290D0/37734290219643D0

! bhatrk(1) = 15763415370699D0/46270243929542D0
! bhatrk(2) = 514528521746D0/5659431552419D0
! bhatrk(3) = 27030193851939D0/9429696342944D0
! bhatrk(4) = -69544964788955D0/30262026368149D0

! alsvrk(1) = zero
! alsvrk(2) = zero
! alsvrk(3) = zero
! alsvrk(4) = zero

! alrnrk(1) = one
! alrnrk(2) = one
! alrnrk(3) = one
! alrnrk(4) = one

! -----------------------------------------------------------------------------

!! ERK SCHEME RK4(3)5[2R+]C
!! ------------------------
! nrkstp = 5

! acofrk(1) = 970286171893D0/4311952581923D0
! acofrk(2) = 6584761158862D0/12103376702013D0
! acofrk(3) = 2251764453980D0/15575788980749D0
! acofrk(4) = 26877169314380D0/34165994151039D0
! acofrk(5) = zero

! bcofrk(1) = 1153189308089D0/22510343858157D0
! bcofrk(2) = 1772645290293D0/4653164025191D0
! bcofrk(3) = -1672844663538D0/4480602732383D0
! bcofrk(4) = 2114624349019D0/3568978502595D0
! bcofrk(5) = 5198255086312D0/14908931495163D0

! bhatrk(1) = 1016888040809D0/7410784769900D0
! bhatrk(2) = 11231460423587D0/58533540763752D0
! bhatrk(3) = -1563879915014D0/6823010717585D0
! bhatrk(4) = 606302364029D0/971179775848D0
! bhatrk(5) = 1097981568119D0/3980877426909D0

! alsvrk(1) = zero
! alsvrk(2) = zero
! alsvrk(3) = zero
! alsvrk(4) = zero
! alsvrk(5) = zero

! alrnrk(1) = one
! alrnrk(2) = one
! alrnrk(3) = one
! alrnrk(4) = one
! alrnrk(5) = one

! -----------------------------------------------------------------------------

! TVD SCHEME SHU-OSHER (MOD)
! --------------------------
nrkstp = 3

acofrk(1) = one
acofrk(2) = qrtr
acofrk(3) = tthd

bcofrk(1) = one
bcofrk(2) = qrtr
bcofrk(3) = tthd

bhatrk(1) = three*qrtr
bhatrk(2) = three*qrtr*qrtr
bhatrk(3) = three*qrtr

! bhatrk(1) = thrf
! bhatrk(2) = three*eighth
! bhatrk(3) = half

alsvrk(1) = one
alsvrk(2) = three*qrtr
alsvrk(3) = thrd

alrnrk(1) = zero
alrnrk(2) = qrtr
alrnrk(3) = tthd

! -----------------------------------------------------------------------------

! SET TOLERANCES AND LIMITS FOR THE RK TIME STEP CONTROLLER
! ---------------------------------------------------------
!errtol = 1.0D-4
!errtol = 1.0D-3
errtol = 1.0D-2
errlow = 1.0D-30
trmax = 1.0D6
trmin = 1.0D-10
tsmax = 1.0D0
tsmin = 1.0D-15

! -----------------------------------------------------------------------------

! SET PAST ERROR VALUES FOR THE RK TIME STEP CONTROLLER
! -----------------------------------------------------
IF(MOD(icflag,2) == 0)THEN
  errold = errtol
  errldr = errtol
END IF

! -----------------------------------------------------------------------------

! SET INDICATORS FOR VARIABLE AND LOCATION
jindic = 0
jerloc = 0

! -----------------------------------------------------------------------------

! INITIALISE THE NORMALISING VALUES FOR RK ERROR ESTIMATION
! ---------------------------------------------------------
erdnrm = drin
erunrm = one
IF(ABS(urin) > errtol)erunrm = drin*ABS(urin)
ervnrm = one
IF(ABS(vrin) > errtol)ervnrm = drin*ABS(vrin)
erwnrm = one
IF(ABS(wrin) > errtol)erwnrm = drin*ABS(wrin)
erenrm = one
IF(ABS(erin) > errtol)erenrm = drin*ABS(erin)
DO jspec = 1,nspec
  erynrm(jspec) = drin
END DO

erdnrm = one/erdnrm
erunrm = one/erunrm
ervnrm = one/ervnrm
erwnrm = one/erwnrm
erenrm = one/erenrm

! -----------------------------------------------------------------------------

! SET THE COEFFICIENTS FOR THE RK TIME STEP CONTROLLER
! ----------------------------------------------------
! I CONTROLLER
! CTALPH = 1.0/ORDER OF EMBEDDED SCHEME+1
! ctmult = 9.0D-1
! ctalph = one/three
! ctalph = one/four

! PI CONTROLLER
! CTALPH = 0.7/ORDER OF EMBEDDED SCHEME
! CTBETA = 0.4/ORDER OF EMBEDDED SCHEME
! ctmult = 9.0D-1
! ctalph = 7.0D-1/three
! ctbeta = 4.0D-1/three
! ctalph = 6.0D-1/three
! ctbeta = 2.0D-1/three

ctmult = 8.0D-1
ctalph = 6.0D-1/two
ctbeta = 2.0D-1/two

!! PID CONTROLLER
!! CTALPH = 0.49/ORDER OF EMBEDDED SCHEME
!! CTBETA = 0.34/ORDER OF EMBEDDED SCHEME
!! CTGAMA = 0.10/ORDER OF EMBEDDED SCHEME
! ctmult = 9.0D-1
!!  ctalph = 4.9D-1/three
!!  ctbeta = 3.4D-1/three
!!  ctgama = 1.0D-1/three
! ctalph = 4.9D-1/two
! ctbeta = 3.4D-1/two
! ctgama = 1.0D-1/two

! -----------------------------------------------------------------------------

! SET TIME STEP ADAPTION FLAG
! ---------------------------
fladpt = .true.
IF(nstpsw == 0)fladpt = .false.

! -----------------------------------------------------------------------------

! SET TIME STEP
! -------------
! COLD START
IF(MOD(icflag,2) == 0)tstep = tstepi
! NO ADAPTION
IF(nstpsw == 0)tstep = tstepi

! -----------------------------------------------------------------------------

! END OF BLOCK FOR

! ERK COEFFICIENTS
! ERK ERROR ESTIMATION NORMALISING VALUES
! ERK TIME STEP CONTROLLER COEFFICIENTS
! ERK TOLERANCES AND LIMITS

! =============================================================================

! NO OF SUBSTEPS MINUS ONE
! ------------------------
nrksm1 = nrkstp - 1

! =============================================================================

! RK COEFFICIENTS
! ---------------
DO irkstp = 1,nrkstp
  rklhc(irkstp) = bcofrk(irkstp)
  rkrhc(irkstp) = acofrk(irkstp)
  rksvc(irkstp) = alsvrk(irkstp)
  rkrnc(irkstp) = alrnrk(irkstp)
  rkerc(irkstp) = bcofrk(irkstp) - bhatrk(irkstp)
END DO

! =============================================================================

! TIME-ADVANCEMENT COEFFICIENTS
! -----------------------------
DO irkstp = 1,nrkstp
  rklhs(irkstp) = rklhc(irkstp)*tstep
  rkrhs(irkstp) = rkrhc(irkstp)*tstep
  rksav(irkstp) = rksvc(irkstp)
  rkrun(irkstp) = rkrnc(irkstp)
  rkerr(irkstp) = rkerc(irkstp)*tstep
END DO

! =============================================================================

! TIME LEVELS FOR EACH RK SUBSTEP
! -------------------------------
! SPECIAL FOR SHU-OSHER TVB RK SCHEME
rktmc(1) = zero
rktmc(2) = one
rktmc(3) = half
DO irkstp = 1,nrkstp
  rktim(irkstp) = rktmc(irkstp)*tstep
END DO
DO irkstp = 1,nrkstp-1
  rkdfc(irkstp) = rktmc(irkstp+1) - rktmc(irkstp)
END DO
rkdfc(nrkstp) = one - rktmc(nrkstp-1)
DO irkstp = 1,nrkstp
  rkdif(irkstp) = rkdfc(irkstp)*tstep
END DO
irkstp = 1

! =============================================================================

! INITIALISE ERK ERROR ARRAYS
! ---------------------------
DO jcell = 1,ncell

  derr(jcell) = zero
  uerr(1,jcell) = zero
  uerr(2,jcell) = zero
  uerr(3,jcell) = zero
  eerr(jcell) = zero

  DO jspec = 1,nspec
    yerr(jspec,jcell) = zero
  END DO

END DO

! =============================================================================

! TIME STEP ACCEPTANCE FLAG
flacts = .true.

! =============================================================================


RETURN
END SUBROUTINE dtinit
