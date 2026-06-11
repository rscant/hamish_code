SUBROUTINE difout

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! DIFOUT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 10-SEP-2020:  CREATED

! DESCRIPTION
! -----------
! OUTPUTS FILTERED DATA FOR MOLECULAR TRANSPORT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_ppdfit
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: jspec,kspec,jcoeff


! BEGIN
! =====

! =============================================================================

! WRITE THE MOLECULAR TRANSPORT DATA FILE
! ---------------------------------------
OPEN(UNIT=ncoutp,FILE=fnoutp,STATUS='UNKNOWN',FORM='FORMATTED')

! =============================================================================

! WRITE THE HEADER
WRITE(ncoutp,*)"***********************************"
WRITE(ncoutp,*)"*                                 *"
WRITE(ncoutp,*)"* mol trans data file (refitted)  *"
WRITE(ncoutp,*)"*                                 *"
WRITE(ncoutp,*)"***********************************"

! -----------------------------------------------------------------------------

! SPECIES LIST
WRITE(ncoutp,*)"Species list:"
WRITE(ncoutp,'(I5)')nspec
DO jspec = 1, nspec
  WRITE(ncoutp,'(I5,3X,A10)')jspec,spcdif(jspec)
END DO

! -----------------------------------------------------------------------------

! REFERENCE DATA
WRITE(ncoutp,*)'Molecular transport reference data:'
WRITE(ncoutp,'(2(1PE12.4))')pdifgb,tdifgb

! -----------------------------------------------------------------------------

WRITE(ncoutp,*)'Viscosity'
DO jspec = 1,nspec
  WRITE(ncoutp,'(2I5)')jspec,ncovis
  WRITE(ncoutp,'(5(1PE15.7))') (viscco(jcoeff,jspec),jcoeff=1,ncovis)
END DO

! -----------------------------------------------------------------------------

WRITE(ncoutp,*)'Thermal conductivity'
DO jspec = 1,nspec
  WRITE(ncoutp,'(2I5)')jspec,ncocon
  WRITE(ncoutp,'(5(1PE15.7))') (condco(jcoeff,jspec),jcoeff=1,ncocon)
END DO

! -----------------------------------------------------------------------------

WRITE(ncoutp,*)'Binary diffusion coefficient'
DO jspec = 1,nspec
  WRITE(ncoutp,'(2I5)')jspec,ncodif
  DO kspec = 1,jspec
    WRITE(ncoutp,'(I5,5(1PE15.7))')kspec,  &
        (diffco(jcoeff,kspec,jspec),jcoeff=1,ncodif)
  END DO
END DO

! -----------------------------------------------------------------------------

WRITE(ncoutp,*)'Thermal diffusion ratio'
DO jspec = 1,nspec
  WRITE(ncoutp,'(2I5)')jspec,ncotdr
  DO kspec = 1,jspec-1
    WRITE(ncoutp,'(I5,5(1PE15.7))')kspec,  &
        (tdrcco(jcoeff,kspec,jspec),jcoeff=1,ncotdr)
  END DO
END DO

! =============================================================================

! WRITE END-OF-FILE LINE
WRITE(ncoutp,*)"End of file"
CLOSE(ncoutp)

! ==============================================================================


RETURN
END SUBROUTINE difout
