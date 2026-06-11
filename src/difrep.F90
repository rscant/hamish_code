SUBROUTINE difrep

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! DIFREP
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 31-JUL-2020:  CREATED
! 22-AUG-2024:  RSC UPDATE FIND EOF

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REPORTS THE MOLECULAR TRANSPORT DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: diffmn(nspcmx),tdrmin(nspcmx)
DOUBLE PRECISION :: cprin,rgrin,wmrin
DOUBLE PRECISION :: viscin,tcondn
INTEGER :: jspec,kspec,jcoeff


! BEGIN
! =====

! REPORT THE MOLECULAR TRANSPORT DATA
! ===================================

! =============================================================================

IF(flmavt)THEN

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
    WRITE(ncrept,*)'Transport data: mixture averaged transport'
    WRITE(ncrept,*)'--------------'
    WRITE(ncrept,*)

    WRITE(ncrept,*)'Reference pressure, temperature'
    WRITE(ncrept,'(2(1PE12.4))')pdifgb,tdifgb
    WRITE(ncrept,*)
    WRITE(ncrept,*)'Viscosity'
    DO jspec = 1,nspec
      WRITE(ncrept,'(2I5)')jspec,ncovis
      WRITE(ncrept,'(5(1PE15.7))') (viscco(jcoeff,jspec),jcoeff=1,ncovis)
    END DO
    WRITE(ncrept,*)
    WRITE(ncrept,*)'Thermal conductivity'
    DO jspec = 1,nspec
      WRITE(ncrept,'(2I5)')jspec,ncocon
      WRITE(ncrept,'(5(1PE15.7))') (condco(jcoeff,jspec),jcoeff=1,ncocon)
    END DO
    WRITE(ncrept,*)
    WRITE(ncrept,*)'Binary diffusion coefficient'
    DO jspec = 1,nspec
      WRITE(ncrept,'(2I5)')jspec,ncodif
      DO kspec = 1,jspec
        WRITE(ncrept,'(I5,5(1PE15.7))')kspec,  &
            (diffco(jcoeff,kspec,jspec),jcoeff=1,ncodif)
      END DO
    END DO
    WRITE(ncrept,*)
    WRITE(ncrept,*)'Thermal diffusion ratio'
    DO jspec = 1,nspec
      WRITE(ncrept,'(2I5)')jspec,ncotdr
      DO kspec = 1,jspec-1
        WRITE(ncrept,'(I5,5(1PE15.7))')kspec,  &
            (tdrcco(jcoeff,kspec,jspec),jcoeff=1,ncotdr)
      END DO
    END DO

!   ===========================================================================

!   EVALUATE TRANSPORT COEFFICIENTS FOR THE DEFAULT INITIAL STATE
    CALL cpmval(trin,yrin,cprin,rgrin)
    drin = prin/(rgrin*trin)
    wmrin = rguniv/rgrin
    CALL tranco(trin,prin,drin,cprin,wmrin,yrin, viscin,tcondn,diffmn,tdrmin)

    WRITE(ncrept,*)
    WRITE(ncrept,*) '         Mix viscosity     Conductivity      Prandtl no'
    WRITE(ncrept,'(5X,3(1PE18.7))')viscin,tcondn, viscin*cprin/tcondn

    WRITE(ncrept,*)
    WRITE(ncrept,*)'         Diffusivity       Schmidt No',  &
        '        Lewis No          Thermal diff'
    DO jspec = 1, nspec
      WRITE(ncrept,'(I5,4(1PE18.7))')jspec,diffmn(jspec),  &
          viscin/diffmn(jspec), tcondn/(diffmn(jspec)*cprin),  &
          tdrmin(jspec)
    END DO

    WRITE(ncrept,*)
    WRITE(ncrept,*)'End of transport data'
    WRITE(ncrept,*)'---------------------'
    WRITE(ncrept,*)
    WRITE(ncrept,'(A79)')cldash

!   ===========================================================================

!   CLOSE THE REPORT FILE
    CLOSE(ncrept)

!   ===========================================================================

  END IF

! =============================================================================

ELSE

! =============================================================================

  IF(iproc == 0)THEN

!   ===========================================================================

!   OPEN THE REPORT FILE
    OPEN(UNIT=ncrept,FILE=fnrept,STATUS='OLD',FORM='FORMATTED')

!   FIND EOF
    DO
      READ(ncrept,'(A)',END=2000)
    END DO
    2000 BACKSPACE(ncrept)

!   ===========================================================================

    WRITE(ncrept,*)
    WRITE(ncrept,*)'Transport data: constant Lewis numbers'
    WRITE(ncrept,*)'--------------'
    WRITE(ncrept,*)

    WRITE(ncrept,*)' constants A,r; ref T; Prandtl no.:'
    WRITE(ncrept,'(4(1PE12.4))')alamdc,rlamda,tlamda,prantl
    WRITE(ncrept,*)

    WRITE(ncrept,*)'Spec.No.  Symbol         Lewis no.'
    DO jspec = 1,nspec
      WRITE(ncrept,'(I8,3X,A10,3X,1PE12.4)') jspec,spcsym(jspec),clewis(jspec)
    END DO

    WRITE(ncrept,*)
    WRITE(ncrept,*)'End of transport data'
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
! MIXTURE AVERAGED TRANSPORT

! ==============================================================================


RETURN
END SUBROUTINE difrep
