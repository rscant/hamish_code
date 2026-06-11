SUBROUTINE difdin

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! DIFDIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 10-SEP-2020:  CREATED

! DESCRIPTION
! -----------
! READS DATA FOR MOLECULAR TRANSPORT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_ppdfit
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION :: wmltol
PARAMETER(wmltol = 1.0D-3)
DOUBLE PRECISION :: eight
PARAMETER(eight = 8.0D0)


! LOCAL DATA
! ==========
INTEGER :: ispec,jspec,kspec,lspec,jcoeff


! BEGIN
! =====

! =============================================================================

! READ THE MOLECULAR TRANSPORT DATA FILE
! --------------------------------------
OPEN(UNIT=ncdiff,FILE=fndiff,STATUS='OLD',FORM='FORMATTED')

! -------------------------------------------------------------------------

! READ AND IGNORE THE HEADER
READ(ncdiff,*)
READ(ncdiff,*)
READ(ncdiff,*)
READ(ncdiff,*)
READ(ncdiff,*)

! -------------------------------------------------------------------------

! READ SPECIES LIST AND CHECK AGAINST CHEMICAL DATA
READ(ncdiff,*)
READ(ncdiff,'(I5)')nspec
DO jspec = 1, nspec
  READ(ncdiff,'(I5,3X,A)')ispec,spcdif(ispec)
END DO

! MOLECULAR TRANSPORT DATA
READ(ncdiff,*)
READ(ncdiff,*)pdifgb,tdifgb

READ(ncdiff,*)
DO jspec = 1,nspec
  READ(ncdiff,*)ispec,ncovis
  IF(ispec /= jspec)THEN
    WRITE(6,*)'PPDFIT: viscosity data: species ID mismatch'
    WRITE(6,*)'        expected:',jspec,';  actual',ispec
  END IF
  READ(ncdiff,*) (viscco(jcoeff,jspec),jcoeff=1,ncovis)
END DO

READ(ncdiff,*)
DO jspec = 1,nspec
  READ(ncdiff,*)ispec,ncocon
  IF(ispec /= jspec)THEN
    WRITE(6,*)'PPDFIT: conductivity data: species ID mismatch'
    WRITE(6,*)'        expected:',jspec,';  actual',ispec
  END IF
  READ(ncdiff,*) (condco(jcoeff,jspec),jcoeff=1,ncocon)
END DO

READ(ncdiff,*)
DO jspec = 1,nspec
  READ(ncdiff,*)ispec,ncodif
  IF(ispec /= jspec)THEN
    WRITE(6,*)'PPDFIT: diffusivity data: species ID mismatch'
    WRITE(6,*)'(alpha) expected:',jspec,';  actual',ispec
  END IF
  DO kspec = 1,jspec
    READ(ncdiff,*)lspec, (diffco(jcoeff,kspec,jspec),jcoeff=1,ncodif)
    IF(lspec /= kspec)THEN
      WRITE(6,*)'PPDFIT: diffusivity data: species ID mismatch'
      WRITE(6,*)'(beta)  expected:',kspec,';  actual',lspec
    END IF
  END DO
END DO

READ(ncdiff,*)
DO jspec = 1,nspec
  READ(ncdiff,*)ispec,ncotdr
  IF(ispec /= jspec)THEN
    WRITE(6,*)'PPDFIT: TDR data: species ID mismatch'
    WRITE(6,*)'(alpha) expected:',jspec,';  actual',ispec
  END IF
  DO kspec = 1,jspec-1
    READ(ncdiff,*)lspec, (tdrcco(jcoeff,kspec,jspec),jcoeff=1,ncotdr)
    IF(lspec /= kspec)THEN
      WRITE(6,*)'PPDFIT: TDR data: species ID mismatch'
      WRITE(6,*)'(beta)  expected:',kspec,';  actual',lspec
    END IF
  END DO
END DO

! -------------------------------------------------------------------------

! READ END-OF-FILE LINE
READ(ncdiff,*)
CLOSE(ncdiff)

! =============================================================================

! DERIVED DATA
ncovm1 = ncovis - 1
ncocm1 = ncocon - 1
ncodm1 = ncodif - 1
ncotm1 = ncotdr - 1

! =============================================================================


RETURN
END SUBROUTINE difdin
