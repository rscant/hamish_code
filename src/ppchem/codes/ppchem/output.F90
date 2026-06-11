SUBROUTINE output

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! OUTPUT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 22-SEP-2002:  CREATED
! 28-JUL-2023:  RSC SIMPLIFIED FILE NAME FORMAT
! 28-JUL-2023:  RSC UPDATE TROE STEP RATE DATAT
! 28-JUL-2023:  RSC INTRODUCE OTHER STEP RATE DATA

! DESCRIPTION
! -----------
! WRITES OUT THE CHEMICAL DATA FOR PPCHEM

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_chemin
use com_ppccom
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: ispec
INTEGER :: istep
INTEGER :: ibody
INTEGER :: ilind,itroe,isrif,iothr
INTEGER :: ic,jc


! BEGIN
! =====

! =============================================================================

! RSC 28-JUL-2023 SIMPLIFIED FILE NAME FORMAT
OPEN(UNIT=ncoutp,FILE=fnoutp,STATUS='UNKNOWN',FORM='FORMATTED')

! =============================================================================

! HEADER
WRITE(ncoutp,*)'*****************************'
WRITE(ncoutp,*)'*                           *'
WRITE(ncoutp,*)'*  Output file from ppchem  *'
WRITE(ncoutp,*)'*                           *'
WRITE(ncoutp,*)'*****************************'

! =============================================================================

! SPECIES LIST
WRITE(ncoutp,*)'Species list:'
WRITE(ncoutp,'(I5)')nspec
DO ispec = 1, nspec
  WRITE(ncoutp,'(I5,3X,A)')ispec,spcsym(ispec)
END DO

! SPECIES DATA
WRITE(ncoutp,*)'Species data:'
WRITE(ncoutp,'(1PE12.4)')prefgb
DO ispec = 1,nspec
  WRITE(ncoutp,'(I5,1PE12.4)')ispec,wmolar(ispec)
  WRITE(ncoutp,'(1PE12.4)')clewis(ispec)
  WRITE(ncoutp,'(I5)')ntint(ispec)
  DO ic = 1,ntint(ispec)
    WRITE(ncoutp,'(2(1PE12.4),I5)')tintlo(ic,ispec),  &
        tinthi(ic,ispec),ncofcp(ic,ispec)
    DO jc = 1,ncofcp(ic,ispec)
      WRITE(ncoutp,'(1PE15.7)')acofcp(jc,ic,ispec)
    END DO
  END DO
END DO

! =============================================================================

! STEP RATE DATA
WRITE(ncoutp,*)'Step rate data:'
WRITE(ncoutp,'(I5)')nstep
DO istep = 1, nstep
  WRITE(ncoutp,'(I5,3(1PE12.4))')istep,(rparam(ic,istep),ic=1,3)
END DO

! =============================================================================

! STEP SPECIES-LIST
WRITE(ncoutp,*)'Step species-list:'
DO istep = 1,nstep
  WRITE(ncoutp,'(2I5)')istep,nsslen(istep)
  DO ispec = 1, nsslen(istep)
    WRITE(ncoutp,'(2I5,I8)')istep,ispec,nsspec(ispec,istep)
  END DO
END DO

! STEP REACTANT-LIST
WRITE(ncoutp,*)'Step reactant-list:'
DO istep = 1,nstep
  WRITE(ncoutp,'(2I5)')istep,nrslen(istep)
  DO ispec = 1, nrslen(istep)
    WRITE(ncoutp,'(2I5,I8)')istep,ispec,nrspec(ispec,istep)
  END DO
END DO

! STEP PRODUCT-LIST
WRITE(ncoutp,*)'Step product-list:'
DO istep = 1,nstep
  WRITE(ncoutp,'(2I5)')istep,npslen(istep)
  DO ispec = 1, npslen(istep)
    WRITE(ncoutp,'(2I5,I8)')istep,ispec,npspec(ispec,istep)
  END DO
END DO

! STEP REACTANT COEFFICIENT-LIST
WRITE(ncoutp,*)'Step reactant coefficient-list:'
DO istep = 1,nstep
  WRITE(ncoutp,'(2I5)')istep,nrclen(istep)
  DO ispec = 1, nrclen(istep)
    WRITE(ncoutp,'(2I5,I8,1PE12.4)')istep,ispec,  &
        nrcpec(ispec,istep),crspec(ispec,istep)
  END DO
END DO

! STEP PRODUCT COEFFICIENT-LIST
WRITE(ncoutp,*)'Step product coefficient-list:'
DO istep = 1,nstep
  WRITE(ncoutp,'(2I5)')istep,npclen(istep)
  DO ispec = 1, npclen(istep)
    WRITE(ncoutp,'(2I5,I8,1PE12.4)')istep,ispec,  &
        npcpec(ispec,istep),cpspec(ispec,istep)
  END DO
END DO

! SPECIES DELTA-LIST
WRITE(ncoutp,*)'Species delta-list:'
DO istep = 1,nstep
  DO ispec = 1,nsslen(istep)
    WRITE(ncoutp,'(2I5,F5.1)')istep,ispec,diffmu(ispec,istep)
  END DO
END DO

! =============================================================================

! THIRD-BODY LIST
WRITE(ncoutp,*)'Third-body list:'
WRITE(ncoutp,'(I5)')nbody
DO ibody = 1, nbody
  WRITE(ncoutp,'(I5,3X,A)')ibody,bdysym(ibody)
END DO

! THIRD-BODY STEP-LIST
WRITE(ncoutp,*)'Third-body step-list:'
IF(nbody > 0)THEN
  DO istep = 1, nstep
    WRITE(ncoutp,'(I5,I8)')istep,mblist(istep)
  END DO
END IF

! THIRD-BODY EFFICIENCIES
WRITE(ncoutp,*)'Third-body efficiencies:'
DO ibody = 1, nbody
  DO ispec = 1, nspec
    WRITE(ncoutp,'(2I5,1PE12.4)')ibody,ispec,effy3b(ispec,ibody)
  END DO
END DO

! =============================================================================

! GIBBS STEP-LIST
WRITE(ncoutp,*)'Gibbs step-list:'
WRITE(ncoutp,'(I5)')ngibb
IF(ngibb > 0)THEN
  DO istep = 1, nstep
    WRITE(ncoutp,'(I5,I8)')istep,mglist(istep)
  END DO
END IF

! =============================================================================

! LINDEMANN STEP-LIST
WRITE(ncoutp,*)'Lindemann step-list:'
WRITE(ncoutp,'(I5)')nlind
IF(nlind > 0)THEN
  DO istep = 1, nstep
    WRITE(ncoutp,'(I5,I8)')istep,mllist(istep)
  END DO
END IF

! LINDEMANN STEP RATE DATA
WRITE(ncoutp,*)'Lindemann step rate data:'
DO ilind = 1, nlind
  WRITE(ncoutp,'(I5,4(1PE12.4))')ilind,(rclind(ic,ilind),ic=1,4)
END DO

! =============================================================================

! TROE STEP-LIST
WRITE(ncoutp,*)'Troe step-list:'
WRITE(ncoutp,'(I5)')ntroe
IF(ntroe > 0)THEN
  DO istep = 1, nstep
    WRITE(ncoutp,'(I5,I8)')istep,mtlist(istep)
  END DO
END IF

! TROE STEP RATE DATA
! RSC 28-JUL-2023 UPDATE TROE STEP RATE DATA
WRITE(ncoutp,*)'Troe step rate data:'
DO itroe = 1, ntroe
  WRITE(ncoutp,'(I5,6(1PE12.4))')itroe,(rctroe(ic,itroe),ic=1,6)
  WRITE(ncoutp,'(I5,3F12.4,5F7.3)')itroe,(rctroe(ic,itroe),ic=7,14)
END DO

! =============================================================================

! SRI STEP-LIST
WRITE(ncoutp,*)'SRI step-list:'
WRITE(ncoutp,'(I5)')nsrif
IF(nsrif > 0)THEN
  DO istep = 1, nstep
    WRITE(ncoutp,'(I5,I8)')istep,mslist(istep)
  END DO
END IF

! SRI STEP RATE DATA
WRITE(ncoutp,*)'SRI step rate data:'
DO isrif = 1, nsrif
  WRITE(ncoutp,'(I5,3(1PE12.4))')isrif,(rcsrif(ic,isrif),ic=1,3)
  WRITE(ncoutp,'(I5,5(1PE12.4))')isrif,(rcsrif(ic,isrif),ic=4,8)
END DO

! =============================================================================

! RSC 28-JUL-2023 INTRODUCE OTHER STEP RATE DATA
! OTHER STEP-LIST INTRODUCE OTHER STEP RATE DATA
WRITE(ncoutp,*)'Other step-list:'
WRITE(ncoutp,'(I5)')nothr
IF(nothr > 0)THEN
  DO istep = 1, nstep
    WRITE(ncoutp,'(I5,I8)')istep,molist(istep)
  END DO
END IF

! OTHER STEP RATE DATA
WRITE(ncoutp,*)'Other step rate data:'
DO iothr = 1, nothr
  WRITE(ncoutp,'(I5,3(1PE12.4))')iothr,(rcothr(ic,iothr),ic=1,3)
END DO

! =============================================================================

WRITE(ncoutp,*)'End of file'
CLOSE(ncoutp)

! =============================================================================


RETURN
END SUBROUTINE output
