SUBROUTINE stnrep(xyzstn,levstn,stnloc,nostmp,lrepol,lrnloc,lrnfac,lrncod,  &
                  lxdoor,lscode,lbccel,lbcfac,lrcloc,lrrloc)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNREP
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 08-NOV-2020:  CREATED
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 02-SEP-2025:  RSC BUG FIX ARGUMENT MISMATCH ON CRCOND

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REPORTS STENCIL DATA FOR THE NON-COMPACTED STENCILS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------

! PARAMETERS
! ==========
INTEGER, PARAMETER :: ncbstn = 20


! ARGUMENTS
! =========
REAL(KIND=dp), INTENT(IN)       :: xyzstn(ncmpmx,nsizmx)
INTEGER, INTENT(IN)             :: levstn(nsizmx)
TYPE(stntyp), INTENT(IN)        :: stnloc(nsizmx)
INTEGER, INTENT(IN)             :: nostmp(nsizmx)
INTEGER(KIND=int16), INTENT(IN) :: lrepol(nsizmx)
INTEGER, INTENT(IN)             :: lrnloc(nsizmx)
INTEGER, INTENT(IN)             :: lrnfac(nsizmx)
INTEGER, INTENT(IN)             :: lrncod(nsizmx)
INTEGER, INTENT(IN)             :: lxdoor(nfacmx,nsizmx)
INTEGER, INTENT(IN)             :: lscode(nsizmx)
INTEGER, INTENT(IN)             :: lbccel(nsizmx)
INTEGER, INTENT(IN)             :: lbcfac(nsizmx)
INTEGER, INTENT(IN)             :: lrcloc(nsizmx)
INTEGER, INTENT(IN)             :: lrrloc(nsizmx)


! LOCAL DATA
! ==========
INTEGER :: ifcode(nfacmx)
INTEGER(KIND=int64) :: mcrun
INTEGER :: ncrstn
INTEGER :: jcell,jrncel
INTEGER :: jsten,nsten
INTEGER :: jface,iscode
INTEGER :: mlevel,mx,my,mz


! BEGIN
! =====

! =============================================================================

! UNIT NUMBER FOR OUTPUT
ncrstn = ncbstn + iproc


! MORTON CODES
! ============

! HEADER
WRITE(ncrstn,*)'STNREP: proc ID, no of procs:'
WRITE(ncrstn,'(2I8)')iproc,nproc
WRITE(ncrstn,*)


! INTERIOR CELLS
WRITE(ncrstn,*)'M-codes: interior cells'
WRITE(ncrstn,'(I10)')ncell
DO jcell = 1,ncell
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  WRITE(ncrstn,'(I8,I30)')jcell,mcrun
END DO
WRITE(ncrstn,*)

! HALO CELLS
WRITE(ncrstn,*)'M-codes: halo cells'
WRITE(ncrstn,'(I8)')ncelhw-ncell
DO jcell = ncelp1,ncelhw
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  WRITE(ncrstn,'(I8,I30)')jcell,mcrun
END DO
WRITE(ncrstn,*)


! REPORT THE STENCIL DATA
! =======================

! INTERIOR CELLS
WRITE(ncrstn,*)'Stencils: interior cells'
WRITE(ncrstn,'(I8)')ncell
DO jcell = 1,ncell

  nsten = nostmp(jcell)
  IF(lrepol(jcell) /= 0)THEN
    WRITE(ncrstn,'(3I8)')jcell,nsten,lrepol(jcell)
  ELSE
    WRITE(ncrstn,'(2I8,"  no cat")')jcell,nsten
!    CALL stnnoc(jcell,xyzstn,levstn,nsstmp,nostmp)
!    CALL cresto(jcell,xyzstn,levstn,nsstmp,nostmp)
!    IF(jcell == 528)then
!      icell = jcell
!      CALL stnout(xyzstn,levstn,nsstmp,nostmp)
!    ENDIF
  END IF
!  WRITE(ncrstn,'(40I8)')(nsstmp(jsten,jcell),jsten=1,nsten)
  WRITE(ncrstn,'(40I8)')(stnloc(jcell) % stencl(jsten),jsten=1,nsten)
  WRITE(ncrstn,'(6I8,I20)')(lxdoor(jsten,jcell),jsten=1,nfacmx), lscode(jcell)
  iscode = lscode(jcell)
  DO jface = 1,nfacmx
    ifcode(jface) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
  END DO
  WRITE(ncrstn,'(6I8)')(ifcode(jface),jface=1,nfacmx)
  WRITE(ncrstn,'(3(1PE12.4))')xyzstn(1,jcell),xyzstn(2,jcell),xyzstn(3,jcell)
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  CALL mcglvl(mcrun,mlevel)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  WRITE(ncrstn,'(4I6)')mlevel,mx+1,my+1,mz+1
  icell = jcell
! RSC 02-SEP-2025
!  CALL crcond(xyzstn,levstn,stnloc,nostmp,ncrstn)
  CALL crcond(xyzstn,stnloc,nostmp,levstn,ncrstn)
!  CALL stnout(xyzstn,levstn,stnloc,nostmp)
END DO
WRITE(ncrstn,*)

WRITE(ncrstn,*)'Halo cells'
WRITE(ncrstn,'(I8)')ncelhw-ncell
DO jcell = ncelp1,ncelhw
  WRITE(ncrstn,'(7I8,I20)')jcell,(lxdoor(jsten,jcell),jsten=1,nfacmx),  &
      lscode(jcell)
  iscode = lscode(jcell)
  DO jface = 1,nfacmx
    ifcode(jface) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
  END DO
  WRITE(ncrstn,'(6I8)')(ifcode(jface),jface=1,nfacmx)
  WRITE(ncrstn,*)
END DO
WRITE(ncrstn,*)

WRITE(ncrstn,*)'Face neighbour cells'
WRITE(ncrstn,'(I8)')nrncel
DO jrncel = 1, nrncel
  jcell = lrnloc(jrncel)
  nsten =  nostmp(jcell)
  IF(lrepol(jcell) /= 0)THEN
    WRITE(ncrstn,'(4I8)')jrncel,jcell,nsten,lrepol(jcell)
  ELSE
    WRITE(ncrstn,'(3I8,"  no cat")')jrncel,jcell,nsten
!    CALL stnnoc(jcell,xyzstn,levstn,stnloc,nostmp)
!    CALL cresto(jcell,xyzstn,levstn,stnloc,nostmp)
!    CALL stnout(xyzstn,levstn,stnloc,nostmp)
  END IF
!  WRITE(ncrstn,'(40I8)')(nsstmp(jsten,jcell),jsten=1,nsten)
  WRITE(ncrstn,'(40I8)')(stnloc(jcell) % stencl(jsten),jsten=1,nsten)
  WRITE(ncrstn,'(3I8,I20)')lrnloc(jrncel),lrnfac(jrncel),  &
                           lrncod(jrncel),lscode(jcell)
  iscode = lscode(jcell)
  DO jface = 1,nfacmx
    ifcode(jface) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
  END DO
  WRITE(ncrstn,'(6I8)')(ifcode(jface),jface=1,nfacmx)
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  CALL mcglvl(mcrun,mlevel)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  WRITE(ncrstn,'(4I5)')mlevel,mx+1,my+1,mz+1
!  WRITE(ncrstn,'(3(1PE12.4))') xcentr(jcell),ycentr(jcell),zcentr(jcell)
  WRITE(ncrstn,'(3(1PE12.4))') xyzstn(1,jcell),xyzstn(2,jcell),xyzstn(3,jcell)
  icell = jcell
  CALL crcond(xyzstn,stnloc,nostmp,levstn,ncrstn)
!  CALL stnout(xyzstn,levstn,stnloc,nostmp)
END DO
WRITE(ncrstn,*)

WRITE(ncrstn,*)'Boundary cells'
WRITE(ncrstn,'(I8)')nbcval
DO jrncel = 1, nbcval
  jcell = lbccel(jrncel)
  WRITE(ncrstn,'(3I8,I20)')jrncel,lbccel(jrncel),lbcfac(jrncel),lscode(jcell)
END DO
WRITE(ncrstn,*)


! REPORT THE PARTITION DATA
! =========================

WRITE(ncrstn,*)'Partition data'
DO jrncel = 1,nproc
  WRITE(ncrstn,'(3I8)')jrncel,n2send(jrncel),n2recv(jrncel)
END DO
WRITE(ncrstn,*)
WRITE(ncrstn,'(I8)')nrrcel
DO jrncel = 1,nrrcel
  jcell = lrrloc(jrncel)
  WRITE(ncrstn,'(2I8)')jrncel,jcell
END DO
WRITE(ncrstn,*)
WRITE(ncrstn,'(I8)')nrcell
DO jrncel = 1,nrcell
  jcell = lrcloc(jrncel)
  WRITE(ncrstn,'(2I8)')jrncel,jcell
END DO
WRITE(ncrstn,*)

! STENCIL TYPE CHECK
WRITE(ncrstn,*)'Stencil type check'
DO jcell = 1,ncell
  WRITE(ncrstn,'(2I8)')jcell,lrepol(jcell)
END DO
WRITE(ncrstn,*)

! =============================================================================


RETURN
END SUBROUTINE stnrep
