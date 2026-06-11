SUBROUTINE outmec

! *****************************************************************************

! OUTMEC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! WRITES OUT THE MECHANISM DATA FOR PPCHKN
! PLOG REACTIONS IMPLEMENTED BUT NOT WRITTEN OUT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_ppchkn
! -----------------------------------------------------------------------------


! PARAMETER
CHARACTER*4 :: defnam
PARAMETER(defnam = 'name')


! LOCAL DATA
! ==========
INTEGER :: ispec,jspec
INTEGER :: istep
INTEGER :: ibody
INTEGER :: ilind,itroe,isrif,iothr
INTEGER :: jchar1,jchar2
INTEGER :: iconv
CHARACTER*79 :: strmec


! BEGIN
! =====

! =============================================================================

! HEADER
WRITE(ncmech,*)'#'
WRITE(ncmech,*)'#  Mechanism file from ppchkn'
WRITE(ncmech,*)'#'
WRITE(ncmech,*)'#'
WRITE(ncmech,*)'#'

! =============================================================================

! SPECIES LIST
WRITE(ncmech,*)'Species list:'
DO ispec = 1, nspec
  WRITE(ncmech,'(I5,3X,A16,3X,A4)')ispec,spcsym(ispec),defnam
END DO
WRITE(ncmech,*)'END'

! =============================================================================

! THIRD BODY LIST
WRITE(ncmech,*)'Third body list:'
DO ibody = 1, nbody
  WRITE(ncmech,'(I5,3X,A)')ibody,bdysym(ibody)
  DO ispec = 1, n3bsno(ibody)
    jspec = n3bspc(ispec,ibody)
    WRITE(ncmech,'(5X,A,F7.3)')spcsym(jspec),effy3b(jspec,ibody)
  END DO
END DO
WRITE(ncmech,*)'END'

! =============================================================================

! MECHANISM STEP LIST
DO jchar1 = 1,79
  strmec(jchar1:jchar1) = ' '
END DO
WRITE(ncmech,*)'Mechanism step list'
DO istep = 1, nstep

! REACTION LINE
  WRITE(strmec(1:3),'(I3)')istep
  jchar1 = 4
  DO ispec = 1, nrslen(istep)
    IF(ispec == 1)THEN
      WRITE(strmec(jchar1:jchar1),'(A)')' '
    ELSE
      WRITE(strmec(jchar1:jchar1),'(A)')'+'
    END IF
    jchar1 = jchar1 + 1
    jchar2 = jchar1 + 5
    jspec = nrspec(ispec,istep)
    WRITE(strmec(jchar1:jchar2),'(A6)')spcsym(jspec)
    jchar1 = jchar2 + 1
  END DO
  IF(mblist(istep) > 0)THEN
    WRITE(strmec(jchar1:jchar1),'(A)')'+'
    jchar1 = jchar1 + 1
    jchar2 = jchar1 + 5
    jspec = mblist(istep)
    WRITE(strmec(jchar1:jchar2),'(A6)')bdysym(jspec)
    jchar1 = jchar2 + 1
  END IF
  jchar2 = jchar1 + 1
  IF(mglist(ispec) == 0)THEN
    WRITE(strmec(jchar1:jchar2),'(A)')'=>'
  ELSE
    WRITE(strmec(jchar1:jchar2),'(A)')'=='
  ENDIF
  jchar1 = jchar2 + 1
  DO ispec = 1, npslen(istep)
    IF(ispec > 1)THEN
      WRITE(strmec(jchar1:jchar1),'(A)')'+'
      jchar1 = jchar1 + 1
    END IF
    jchar2 = jchar1 + 5
    jspec = npspec(ispec,istep)
    WRITE(strmec(jchar1:jchar2),'(A6)')spcsym(jspec)
    jchar1 = jchar2 + 1
  END DO
  IF(mblist(istep) > 0)THEN
    WRITE(strmec(jchar1:jchar1),'(A)')'+'
    jchar1 = jchar1 + 1
    jchar2 = jchar1 + 5
    jspec = mblist(istep)
    WRITE(strmec(jchar1:jchar2),'(A6)')bdysym(jspec)
    jchar1 = jchar2 + 1
  END IF
  WRITE(strmec(49:60),'(1PE12.4)')rparam(1,istep)
  WRITE(strmec(61:67),'(F7.2)')   rparam(2,istep)
  WRITE(strmec(68:77),'(F10.1)')  rparam(3,istep)
  IF(mllist(istep) > 0)WRITE(strmec(79:79),'(A)')'L'
  IF(mtlist(istep) > 0)WRITE(strmec(79:79),'(A)')'T'
  IF(mslist(istep) > 0)WRITE(strmec(79:79),'(A)')'S'
  IF(molist(istep) > 0)WRITE(strmec(79:79),'(A)')'O'
  IF(mplist(istep) > 0)WRITE(strmec(79:79),'(A)')'P'
  WRITE(ncmech,'(A)')strmec
  DO jchar1 = 1,79
    strmec(jchar1:jchar1) = ' '
  END DO

! AUXILIARY DATA LINES
  WRITE(strmec(1:3),'(I3)')istep
  IF(mllist(istep) > 0)THEN
    ilind = mllist(istep)
    WRITE(strmec(41:48),'(F7.2)')   rclind(4,ilind)
    WRITE(strmec(49:60),'(1PE12.4)')rclind(1,ilind)
    WRITE(strmec(61:67),'(F7.2)')   rclind(2,ilind)
    WRITE(strmec(68:77),'(F10.1)')  rclind(3,ilind)
    WRITE(ncmech,'(A)')strmec
  END IF
  IF(mtlist(istep) > 0)THEN
    itroe = mtlist(istep)
    WRITE(strmec(13:24),'(1PE12.4)')rctroe(4,itroe)
    WRITE(strmec(25:36),'(1PE12.4)')rctroe(5,itroe)
    WRITE(strmec(37:48),'(1PE12.4)')rctroe(6,itroe)
    WRITE(strmec(49:60),'(1PE12.4)')rctroe(1,itroe)
    WRITE(strmec(61:67),'(F7.2)')   rctroe(2,itroe)
    WRITE(strmec(68:77),'(F10.1)')  rctroe(3,itroe)
    WRITE(ncmech,'(A)')strmec
    DO jchar1 = 1,79
      strmec(jchar1:jchar1) = ' '
    END DO
    WRITE(strmec(1:3),'(I3)')istep
    WRITE(strmec(23:29),'(F7.2)')rctroe(7,itroe)
    WRITE(strmec(30:36),'(F7.2)')rctroe(8,itroe)
    WRITE(strmec(37:43),'(F7.2)')rctroe(9,itroe)
    WRITE(strmec(48:53),'(F6.2)')rctroe(10,itroe)
    WRITE(strmec(54:59),'(F6.2)')rctroe(11,itroe)
    WRITE(strmec(60:65),'(F6.2)')rctroe(12,itroe)
    WRITE(strmec(66:71),'(F6.2)')rctroe(13,itroe)
    WRITE(strmec(72:77),'(F6.2)')rctroe(14,itroe)
    WRITE(ncmech,'(A)')strmec
  END IF
  IF(mslist(istep) > 0)THEN
    isrif = mslist(istep)
    WRITE(strmec(49:60),'(1PE12.4)')rcsrif(1,isrif)
    WRITE(strmec(61:67),'(F7.2)')   rcsrif(2,isrif)
    WRITE(strmec(68:77),'(F10.1)')  rcsrif(3,isrif)
    WRITE(ncmech,'(A)')strmec
    DO jchar1 = 1,79
      strmec(jchar1:jchar1) = ' '
    END DO
    WRITE(strmec(1:3),'(I3)')istep
    WRITE(strmec(18:29),'(1PE12.4)')rcsrif(4,isrif)
    WRITE(strmec(30:41),'(1PE12.4)')rcsrif(5,isrif)
    WRITE(strmec(42:53),'(1PE12.4)')rcsrif(6,isrif)
    WRITE(strmec(54:65),'(1PE12.4)')rcsrif(7,isrif)
    WRITE(strmec(66:77),'(1PE12.4)')rcsrif(8,isrif)
    WRITE(ncmech,'(A)')strmec
  END IF
  IF(molist(istep) > 0)THEN
    iothr = molist(istep)
    WRITE(strmec(49:60),'(1PE12.4)')rcothr(1,iothr)
    WRITE(strmec(61:67),'(F7.2)')   rcothr(2,iothr)
    WRITE(strmec(68:77),'(F10.1)')  rcothr(3,iothr)
    WRITE(ncmech,'(A)')strmec
  END IF
!  IF(mplist(istep) > 0)THEN
!    iplog = mplist(istep)
!    DO iplvl = 1, ncplog(iplog)
!      IF(iplvl == 1)THEN
!        WRITE(strmec(27:31),'(I5)')ncplog(iplog)
!      ELSE
!        WRITE(strmec(27:31),'(A)')'     '
!      ENDIF
!      WRITE(strmec(32:36),'(I5)')iplvl
!      WRITE(strmec(37:48),'(1PE12.4)')rcplog(1,iplvl,iplog)
!      WRITE(strmec(49:60),'(1PE12.4)')rcplog(2,iplvl,iplog)
!      WRITE(strmec(61:67),'(F7.2)')   rcplog(3,iplvl,iplog)
!      WRITE(strmec(68:77),'(F10.1)')  rcplog(4,iplvl,iplog)
!      WRITE(ncmech,'(A)')strmec
!    END DO
!  END IF
  DO jchar1 = 1,79
    strmec(jchar1:jchar1) = ' '
  END DO

END DO
WRITE(ncmech,*)'END'

! =============================================================================

! CONVERSION FACTOR LIST
WRITE(ncmech,*)  &
     'Conversion factor list (length, moles, time, energy (to SI units)'
WRITE(ncmech,'(5(1PE14.6))')(rfconv(iconv),iconv=1,5)
WRITE(ncmech,*)'END'
WRITE(ncmech,*)'End of file'
CLOSE(ncmech)

! =============================================================================


RETURN
END SUBROUTINE outmec
