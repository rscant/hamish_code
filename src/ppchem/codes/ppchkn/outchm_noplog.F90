SUBROUTINE outchm

! *****************************************************************************

! OUTCHM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! WRITES OUT THE CHEMICAL DATA FOR PPCHKN
! PLOG REACTIONS IMPLEMENTED BUT NOT WRITTEN OUT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_chemin
use com_ppchkn
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: ispec
INTEGER :: istep
INTEGER :: ibody
!INTEGER :: ilind,itroe,isrif,iothr,iplog,iplvl
INTEGER :: ilind,itroe,isrif,iothr
INTEGER :: ic,jc


! BEGIN
! =====

! =============================================================================

! APPLY CONVERSION FACTORS
CALL ppconv
  
! =============================================================================

! HEADER
WRITE(ncchem,*)'********************************'
WRITE(ncchem,*)'*                              *'
WRITE(ncchem,*)'*  Chemistry file from ppchkn  *'
WRITE(ncchem,*)'*                              *'
WRITE(ncchem,*)'********************************'

! =============================================================================

! SPECIES LIST
WRITE(ncchem,*)'Species list:'
WRITE(ncchem,'(I5)')nspec
DO ispec = 1, nspec
  WRITE(ncchem,'(I5,3X,A)')ispec,spcsym(ispec)
END DO

! SPECIES DATA
WRITE(ncchem,*)'Species data:'
WRITE(ncchem,'(1PE12.4)')prefgb
DO ispec = 1,nspec
  WRITE(ncchem,'(I5,1PE12.4)')ispec,wmolar(ispec)
  WRITE(ncchem,'(1PE12.4)')clewis(ispec)
  WRITE(ncchem,'(I5)')ntint(ispec)
  DO ic = 1,ntint(ispec)
    WRITE(ncchem,'(2(1PE12.4),I5)')tintlo(ic,ispec),  &
        tinthi(ic,ispec),ncofcp(ic,ispec)
    DO jc = 1,ncofcp(ic,ispec)
      WRITE(ncchem,'(1PE15.7)')acofcp(jc,ic,ispec)
    END DO
  END DO
END DO

! =============================================================================

! STEP RATE DATA
WRITE(ncchem,*)'Step rate data:'
WRITE(ncchem,'(I5)')nstep
DO istep = 1, nstep
  WRITE(ncchem,'(I5,3(1PE12.4))')istep,(rparam(ic,istep),ic=1,3)
END DO

! =============================================================================

! STEP SPECIES-LIST
WRITE(ncchem,*)'Step species-list:'
DO istep = 1,nstep
  WRITE(ncchem,'(2I5)')istep,nsslen(istep)
  DO ispec = 1, nsslen(istep)
    WRITE(ncchem,'(2I5,I8)')istep,ispec,nsspec(ispec,istep)
  END DO
END DO

! STEP REACTANT-LIST
WRITE(ncchem,*)'Step reactant-list:'
DO istep = 1,nstep
  WRITE(ncchem,'(2I5)')istep,nrslen(istep)
  DO ispec = 1, nrslen(istep)
    WRITE(ncchem,'(2I5,I8)')istep,ispec,nrspec(ispec,istep)
  END DO
END DO

! STEP PRODUCT-LIST
WRITE(ncchem,*)'Step product-list:'
DO istep = 1,nstep
  WRITE(ncchem,'(2I5)')istep,npslen(istep)
  DO ispec = 1, npslen(istep)
    WRITE(ncchem,'(2I5,I8)')istep,ispec,npspec(ispec,istep)
  END DO
END DO

! STEP REACTANT COEFFICIENT-LIST
WRITE(ncchem,*)'Step reactant coefficient-list:'
DO istep = 1,nstep
  WRITE(ncchem,'(2I5)')istep,nrclen(istep)
  DO ispec = 1, nrclen(istep)
    WRITE(ncchem,'(2I5,I8,1PE12.4)')istep,ispec,  &
        nrcpec(ispec,istep),crspec(ispec,istep)
  END DO
END DO

! STEP PRODUCT COEFFICIENT-LIST
WRITE(ncchem,*)'Step product coefficient-list:'
DO istep = 1,nstep
  WRITE(ncchem,'(2I5)')istep,npclen(istep)
  DO ispec = 1, npclen(istep)
    WRITE(ncchem,'(2I5,I8,1PE12.4)')istep,ispec,  &
        npcpec(ispec,istep),cpspec(ispec,istep)
  END DO
END DO

! SPECIES DELTA-LIST
WRITE(ncchem,*)'Species delta-list:'
DO istep = 1,nstep
  DO ispec = 1,nsslen(istep)
    WRITE(ncchem,'(2I5,F5.1)')istep,ispec,diffmu(ispec,istep)
  END DO
END DO

! =============================================================================

! THIRD-BODY LIST
WRITE(ncchem,*)'Third-body list:'
WRITE(ncchem,'(I5)')nbody
DO ibody = 1, nbody
  WRITE(ncchem,'(I5,3X,A)')ibody,bdysym(ibody)
END DO

! THIRD-BODY STEP-LIST
WRITE(ncchem,*)'Third-body step-list:'
IF(nbody > 0)THEN
  DO istep = 1, nstep
    WRITE(ncchem,'(I5,I8)')istep,mblist(istep)
  END DO
END IF

! THIRD-BODY EFFICIENCIES
WRITE(ncchem,*)'Third-body efficiencies:'
DO ibody = 1, nbody
  DO ispec = 1, nspec
    WRITE(ncchem,'(2I5,1PE12.4)')ibody,ispec,effy3b(ispec,ibody)
  END DO
END DO

! =============================================================================

! GIBBS STEP-LIST
WRITE(ncchem,*)'Gibbs step-list:'
WRITE(ncchem,'(I5)')ngibb
IF(ngibb > 0)THEN
  DO istep = 1, nstep
    WRITE(ncchem,'(I5,I8)')istep,mglist(istep)
  END DO
END IF

! =============================================================================

! LINDEMANN STEP-LIST
WRITE(ncchem,*)'Lindemann step-list:'
WRITE(ncchem,'(I5)')nlind
IF(nlind > 0)THEN
  DO istep = 1, nstep
    WRITE(ncchem,'(I5,I8)')istep,mllist(istep)
  END DO
END IF

! LINDEMANN STEP RATE DATA
WRITE(ncchem,*)'Lindemann step rate data:'
DO ilind = 1, nlind
  WRITE(ncchem,'(I5,4(1PE12.4))')ilind,(rclind(ic,ilind),ic=1,4)
END DO

! =============================================================================

! TROE STEP-LIST
WRITE(ncchem,*)'Troe step-list:'
WRITE(ncchem,'(I5)')ntroe
IF(ntroe > 0)THEN
  DO istep = 1, nstep
    WRITE(ncchem,'(I5,I8)')istep,mtlist(istep)
  END DO
END IF

! TROE STEP RATE DATA
WRITE(ncchem,*)'Troe step rate data:'
DO itroe = 1, ntroe
  WRITE(ncchem,'(I5,6(1PE12.4))')itroe,(rctroe(ic,itroe),ic=1,6)
  WRITE(ncchem,'(I5,3F12.4,5F7.3)')itroe,(rctroe(ic,itroe),ic=7,14)
END DO

! =============================================================================

! SRI STEP-LIST
WRITE(ncchem,*)'SRI step-list:'
WRITE(ncchem,'(I5)')nsrif
IF(nsrif > 0)THEN
  DO istep = 1, nstep
    WRITE(ncchem,'(I5,I8)')istep,mslist(istep)
  END DO
END IF

! SRI STEP RATE DATA
WRITE(ncchem,*)'SRI step rate data:'
DO isrif = 1, nsrif
  WRITE(ncchem,'(I5,3(1PE12.4))')isrif,(rcsrif(ic,isrif),ic=1,3)
  WRITE(ncchem,'(I5,5(1PE12.4))')isrif,(rcsrif(ic,isrif),ic=4,8)
END DO

! =============================================================================

! OTHER STEP-LIST
WRITE(ncchem,*)'Other step-list:'
WRITE(ncchem,'(I5)')nothr
IF(nothr > 0)THEN
  DO istep = 1, nstep
    WRITE(ncchem,'(I5,I8)')istep,molist(istep)
  END DO
END IF

! OTHER STEP RATE DATA
WRITE(ncchem,*)'Other step rate data:'
DO iothr = 1, nothr
  WRITE(ncchem,'(I5,3(1PE12.4))')iothr,(rcothr(ic,iothr),ic=1,3)
END DO

! =============================================================================

!! PLOG STEP-LIST
!WRITE(ncchem,*)'PLOG step-list:'
!WRITE(ncchem,'(I5)')nplog
!IF(nplog > 0)THEN
!  DO istep = 1, nstep
!    WRITE(ncchem,'(I5,I8)')istep,mplist(istep)
!  END DO
!END IF
!
!! PLOG STEP RATE DATA
!WRITE(ncchem,*)'PLOG step rate data:'
!DO iplog = 1, nplog
!  iplvl = 1
!  WRITE(ncchem,'(3I5,4(1PE12.4))')  &
!                   iplog,ncplog(iplog),iplvl,(rcplog(ic,iplvl,iplog),ic=1,4)
!  DO iplvl = 2, ncplog(iplog)
!    WRITE(ncchem,'(10X,I5,4(1PE12.4))')iplvl,(rcplog(ic,iplvl,iplog),ic=1,4)
!  END DO
!END DO

! =============================================================================

WRITE(ncchem,*)'End of file'
CLOSE(ncchem)

! =============================================================================


RETURN
END SUBROUTINE outchm
