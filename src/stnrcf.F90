SUBROUTINE stnrcf

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNRCF
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 08-NOV-2020:  CREATED
! 28-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REPORTS STENCIL DATA FOR THE COMPACTED STENCILS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------

! PARAMETERS
! ==========
INTEGER :: ncbstn
PARAMETER(ncbstn = 20)


! LOCAL DATA
! ==========
INTEGER :: ifcode(nfacmx)
INTEGER(KIND=int64) :: mcrun
INTEGER :: ncrstn
INTEGER :: jcell,jrncel
INTEGER :: jsten,nsten
INTEGER :: jstrt,jfnis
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
WRITE(ncrstn,*)'stnrcf: proc ID, no of procs:'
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

  nsten = nosstn(jcell)
  IF(nrepol(jcell) /= 0)THEN
    WRITE(ncrstn,'(3I8)')jcell,nsten,nrepol(jcell)
  ELSE
    WRITE(ncrstn,'(2I8,"  no cat")')jcell,nsten
!    icell = jcell
!    CALL stnncf
!    CALL crescf
!    if(jcell == 528)then
!       icell = jcell
!       call stnocf
!    endif
  END IF
  jstrt = nisstn(jcell)
  jfnis = jstrt + nsten - 1
  WRITE(ncrstn,'(40I8)')(nssten(jsten),jsten=jstrt,jfnis)
  WRITE(ncrstn,'(6I8,I20)')(nxdoor(jsten,jcell),jsten=1,nfacmx),nscode(jcell)
  iscode = nscode(jcell)
  DO jface = 1,nfacmx
    ifcode(jface) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
  END DO
  WRITE(ncrstn,'(6I8)')(ifcode(jface),jface=1,nfacmx)
  WRITE(ncrstn,'(3(1PE12.4))')xyzcen(1,jcell),xyzcen(2,jcell),xyzcen(3,jcell)
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  CALL mcglvl(mcrun,mlevel)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  WRITE(ncrstn,'(4I6)')mlevel,mx+1,my+1,mz+1
  icell = jcell
  CALL crcocf(ncrstn)
!  CALL stnocf
END DO
WRITE(ncrstn,*)

WRITE(ncrstn,*)'Halo cells'
WRITE(ncrstn,'(I8)')ncelhw-ncell
DO jcell = ncelp1,ncelhw
  WRITE(ncrstn,'(7I8,I20)')jcell,(nxdoor(jsten,jcell),jsten=1,nfacmx),  &
      nscode(jcell)
  iscode = nscode(jcell)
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
  jcell = nrnloc(jrncel)
  nsten =  nosstn(jcell)
  IF(nrepol(jcell) /= 0)THEN
    WRITE(ncrstn,'(4I8)')jrncel,jcell,nsten,nrepol(jcell)
  ELSE
    WRITE(ncrstn,'(3I8,"  no cat")')jrncel,jcell,nsten
!    icell = jcell
!    CALL stnncf
!    CALL crescf
!    CALL stnocf
  END IF
  jstrt = nisstn(jcell)
  jfnis = jstrt + nsten - 1
  WRITE(ncrstn,'(40I8)')(nssten(jsten),jsten=jstrt,jfnis)
  WRITE(ncrstn,'(3I8)')nrnloc(jrncel),nrnfac(jrncel),nrncod(jrncel)
  WRITE(ncrstn,'(6I8,I20)')(nxdoor(jsten,jcell),jsten=1,nfacmx), nscode(jcell)
  iscode = nscode(jcell)
  DO jface = 1,nfacmx
    ifcode(jface) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
  END DO
  WRITE(ncrstn,'(6I8)')(ifcode(jface),jface=1,nfacmx)
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  CALL mcglvl(mcrun,mlevel)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  WRITE(ncrstn,'(4I5)')mlevel,mx+1,my+1,mz+1
  WRITE(ncrstn,'(3(1PE12.4))')xyzcen(1,jcell),xyzcen(2,jcell),xyzcen(3,jcell)
  icell = jcell
  CALL crcocf(ncrstn)
!  CALL stnocf
END DO
WRITE(ncrstn,*)

WRITE(ncrstn,*)'Boundary cells'
WRITE(ncrstn,'(I8)')nbcval
DO jrncel = 1, nbcval
  jcell = nbccel(jrncel)
  WRITE(ncrstn,'(3I8,I20)')jrncel,nbccel(jrncel),nbcfac(jrncel),nscode(jcell)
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
  jcell = nrrloc(jrncel)
  WRITE(ncrstn,'(2I8)')jrncel,jcell
END DO
WRITE(ncrstn,*)
WRITE(ncrstn,'(I8)')nrcell
DO jrncel = 1,nrcell
  jcell = nrcloc(jrncel)
  WRITE(ncrstn,'(2I8)')jrncel,jcell
END DO
WRITE(ncrstn,*)

! STENCIL TYPE CHECK
WRITE(ncrstn,*)'Stencil type check'
DO jcell = 1,ncell
  WRITE(ncrstn,'(2I8)')jcell,nrepol(jcell)
END DO
WRITE(ncrstn,*)

! =============================================================================


RETURN
END SUBROUTINE stnrcf
