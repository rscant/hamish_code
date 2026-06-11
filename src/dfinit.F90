SUBROUTINE dfinit

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! DFINIT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 20-JUL-2008:  CREATED
! 02-SEP-2025:  RSC INTRODUCE TENO SWITCH
! 02-SEP-2025:  RSC INTRODUCE ADAPTIVE INTERVALS

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! INITIALISES THE SPATIAL DISCRETISATION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETER
! =========
DOUBLE PRECISION :: erftol
PARAMETER(erftol = 1.0D-1)


! LOCAL DATA
! ==========
INTEGER :: jspec


! BEGIN
! =====

! =============================================================================

! SET SPATIAL MESH ADAPTION FLAG
! ------------------------------
fladpm = .true.
IF(nstmsw == 0)fladpm = .false.

! =============================================================================

! ADAPTIVE INTERVAL SWITCH
! ------------------------
! RSC 02-SEP-2025
fladnt = .false.
IF(ntmint <= 0)THEN
  fladnt = .true.
  ntmint = ABS(ntmint) + 1
ENDIF

! =============================================================================

! TENO SWITCH
! -----------
! RSC 02-SEP-2025
flteno = .true.
IF(ntensw == 0)flteno = .false.

! =============================================================================

! INITIALISE THE NORMALISING VALUES FOR REFINEMENT/DEREFINEMENT DATA
! ------------------------------------------------------------------
erdnrf = drin
erunrf(1) = one
erunrf(1) = arin
IF(ABS(urin) > erftol)erunrf(1) = drin*ABS(urin)
erunrf(2) = one
IF(ABS(vrin) > erftol)erunrf(2) = drin*ABS(vrin)
erunrf(3) = one
IF(ABS(wrin) > erftol)erunrf(3) = drin*ABS(wrin)
erenrf = one
IF(ABS(erin) > erftol)erenrf = drin*ABS(erin)
ertnrf = trin
erpnrf = prin
DO jspec = 1,nspec
  erynrf(jspec) = drin
END DO

erdnrf = one/erdnrf
erunrf(1) = one/erunrf(1)
erunrf(2) = one/erunrf(2)
erunrf(3) = one/erunrf(3)
erenrf = one/erenrf
ertnrf = one/ertnrf
erpnrf = one/erpnrf
DO jspec = 1,nspec
  erynrf(jspec) = one/erynrf(jspec)
END DO

! 02-SEP-2025:  RSC INTRODUCE ADAPTIVE INTERVALS
pcnrmd = erdnrf**2
pcnrmu(1) = erunrf(1)**2
pcnrmu(2) = erunrf(2)**2
pcnrmu(3) = erunrf(3)**2
pcnrme = erenrf**2
DO jspec = 1,nspec
  pcnrmy(jspec) = erynrf(jspec)**2
END DO

pcsumd = zero
pcsumu(1) = zero
pcsumu(2) = zero
pcsumu(3) = zero
pcsume = zero
DO jspec = 1,nspec
  pcsumy(jspec) = zero
END DO

pcsqrd = zero
pcsqru(1) = zero
pcsqru(2) = zero
pcsqru(3) = zero
pcsqre = zero
DO jspec = 1,nspec
  pcsqry(jspec) = zero
END DO

pcritn = one/pcnrmd
intime = MAX(intime,1)

! =============================================================================


RETURN
END SUBROUTINE dfinit
