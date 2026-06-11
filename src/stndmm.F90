SUBROUTINE stndmm(stnloc,nostmp,nstnal,nclist,nclnum,nextra,nstinc)

! *****************************************************************************

! STNDMM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 25-JUN-2024:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! DYNAMIC MEMORY ALLOCATION
! DYNAMIC MEMORY FOR EXPANDED STENCIL STORAGE
! MULTIPLE STENCILS
! STENCILS AND LAYERS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
TYPE(stntyp), INTENT(IN OUT) :: stnloc(nsizmx)
INTEGER, INTENT(IN)          :: nostmp(nsizmx)
INTEGER, INTENT(IN OUT)      :: nstnal(nsizmx)
INTEGER, INTENT(IN)          :: nclist(nsizmx)
INTEGER, INTENT(IN)          :: nextra(nsizmx)
INTEGER                      :: nclnum
INTEGER                      :: nstinc


! LOCAL DATA
! ==========
INTEGER nstbuf(ntstmx)
INTEGER jrcell,jscell,jcentc,jstinc,nscelo,nsceln,nscelx
INTEGER istat


! =============================================================================

! BEGIN
! =====

! =============================================================================

! INCREMENT STENCIL STORAGE FOR CELLS REQUIRING LARGER STENCILS
DO jrcell = 1, nclnum

  jcentc = nclist(jrcell)

  nscelx = nostmp(jcentc) + nextra(jcentc)

  IF(nscelx > nstnal(jcentc))THEN

    nscelo = nstnal(jcentc)

    DO jscell = 1, nscelo
      nstbuf(jscell) = stnloc(jcentc) % stencl(jscell)
    END DO

    DEALLOCATE(stnloc(jcentc) % stencl, STAT=istat)
    IF(istat /= 0)CALL erhand('stndmm','deallocation failure for stnloc.', 4)

    jstinc = 1 + (nscelx - nscelo)/nstinc
    nsceln = nscelo + jstinc*nstinc
    ALLOCATE(stnloc(jcentc) % stencl(nsceln), STAT=istat)
    IF(istat /= 0)CALL erhand('stndmm','allocation failure for stnloc.', 4)

    DO jscell = 1, nscelo
      stnloc(jcentc) % stencl(jscell) = nstbuf(jscell)
    END DO

    nstnal(jcentc) = nsceln

  END IF
  
END DO

! =============================================================================


RETURN
END SUBROUTINE stndmm
