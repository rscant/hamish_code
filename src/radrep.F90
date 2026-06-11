SUBROUTINE radrep

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! RADREP
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 06-AUG-2020:  CREATED
! 22-AUG-2024:  RSC UPDATE FIND EOF

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REPORTS THE THERMAL RADIATION DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: fornow
INTEGER :: jspec,kspec,jcoeff


! BEGIN
! =====

! REPORT THE THERMAL RADIATION DATA
! =================================
IF(flradn)THEN

! =============================================================================

  IF(iproc == 0)THEN

!   ===========================================================================

!   OPEN THE REPORT FILE
    OPEN(UNIT=ncrept,FILE=fnrept,STATUS='OLD',FORM='FORMATTED')

!   FIND EOF
    DO
      READ(ncrept,'(A)',END=1000)
    END DO
    1000 BACKSPACE(ncrept)

!   ===========================================================================

    WRITE(ncrept,*)
    WRITE(ncrept,*)'Thermal radiation data'
    WRITE(ncrept,*)'----------------------'
    WRITE(ncrept,*)
    WRITE(ncrept,*)'Planck mean absorption coefficient data'
    DO jspec = 1, nsprad
      WRITE(ncrept,'(2I6)')nsprid(jspec),nkprad(jspec)
      WRITE(ncrept,'(5(1PE15.7))')(akprad(jcoeff,jspec), jcoeff=1,5)
      WRITE(ncrept,'(5(1PE15.7))')(akprad(jcoeff,jspec),  &
          jcoeff=6,nkprad(jspec))
    END DO

    WRITE(ncrept,*)
    WRITE(ncrept,*)'Reference ambient temperature:'
    WRITE(ncrept,'(1PE15.7)')trefrn

    WRITE(ncrept,*)
    WRITE(ncrept,*)'Planck mean absorption coefficients:'
    DO jspec = 1, nsprad
      fornow = akprad(nkprad(jspec),jspec)
      DO jcoeff = nkprm1(jspec),1,-1
        fornow = fornow*trefrn + akprad(jcoeff,jspec)
      END DO
      kspec = nsprid(jspec)
      WRITE(ncrept,'(I6,5X,A10,1PE15.7)')kspec,spcsym(kspec),fornow
    END DO

    WRITE(ncrept,*)
    WRITE(ncrept,*)'End of radiation data'
    WRITE(ncrept,*)'---------------------'
    WRITE(ncrept,*)
    WRITE(ncrept,'(A79)')cldash

!   ===========================================================================

!   CLOSE THE REPORT FILE
    CLOSE(ncrept)

!   ===========================================================================

  END IF

! =============================================================================

END IF

! =============================================================================


RETURN
END SUBROUTINE radrep
