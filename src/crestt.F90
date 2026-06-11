SUBROUTINE crestt

! *****************************************************************************

! CRESTT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 31-MAR-2025:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL RECONSTRUCTION IN EACH CELL
! ADAPTIVE INTERVALS
! COLLATES AND NORMALISES THE 2ND ORDER ERROR TERMS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------

! LOCAL DATA
! ==========
DOUBLE PRECISION :: pctotl
INTEGER :: jspec


! BEGIN
! =====

! =============================================================================

!pctotl = zero
!CALL p_summ(pcsumd,pctotl)
!pcsumd = pctotl
!CALL p_summ(pcsumu(1),pctotl)
!pcsumu(1) = pctotl
!CALL p_summ(pcsumu(2),pctotl)
!pcsumu(2) = pctotl
!CALL p_summ(pcsumu(3),pctotl)
!pcsumu(3) = pctotl
!CALL p_summ(pcsume,pctotl)
!pcsume = pctotl
!CALL p_summ(pcsumy(1),pctotl)
!pcsumy(1) = pctotl
!CALL p_summ(pcsumy(2),pctotl)
!pcsumy(2) = pctotl

!pcsumd = pcsumd*erdnrf
!pcsumu(1) = pcsumu(1)*erunrf(1)
!pcsume = pcsume*erenrf
!DO jspec = 1, nspec
!  pcsumy(jspec) = pcsumy(jspec)*erynrf(jspec)
!END DO

pctotl = zero
CALL p_summ(pcsqrd,pctotl)
pcsqrd = pctotl
CALL p_summ(pcsqru(1),pctotl)
pcsqru(1) = pctotl
CALL p_summ(pcsqru(2),pctotl)
pcsqru(2) = pctotl
CALL p_summ(pcsqru(3),pctotl)
pcsqru(3) = pctotl
CALL p_summ(pcsqre,pctotl)
pcsqre = pctotl
DO jspec = 1, nspec
  CALL p_summ(pcsqry(jspec),pctotl)
  pcsqry(jspec) = pctotl
END DO

pcsqrd = pcsqrd*pcnrmd
pcsqru(1) = pcsqru(1)*pcnrmu(1)
pcsqre = pcsqre*pcnrme
DO jspec = 1, nspec
  pcsqry(jspec) = pcsqry(jspec)*pcnrmy(jspec)
END DO


! =============================================================================


RETURN
END SUBROUTINE crestt
