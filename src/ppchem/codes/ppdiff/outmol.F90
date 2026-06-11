SUBROUTINE outmol

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! OUTMOL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 06-OCT-2012:  CREATED

! DESCRIPTION
! -----------
! WRITES OUT THE MOLECULAR TRANSPORT DATA FOR PPDIFF

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_diffin
use com_ppdcom
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: ispec,jspec
INTEGER :: icoeff

CHARACTER (LEN=50) :: errstr


! BEGIN
! =====

! =============================================================================

OPEN(UNIT=ncoutp,FILE=fnoutp,STATUS='UNKNOWN',FORM='FORMATTED', ERR=1010)

! =============================================================================

! HEADER
WRITE(ncoutp,*)'*****************************'
WRITE(ncoutp,*)'*                           *'
WRITE(ncoutp,*)'*  Output file from ppdiff  *'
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
WRITE(ncoutp,*)'Molecular transport reference data:'
WRITE(ncoutp,'(2(1PE12.4))')prefgb,trefgb

WRITE(ncoutp,*)'Viscosity'
DO ispec = 1,nspec
  WRITE(ncoutp,'(2I5)')ispec,ncovis
  WRITE(ncoutp,'(5(1PE15.7))') (viscco(icoeff,ispec),icoeff=1,ncovis)
END DO

WRITE(ncoutp,*)'Thermal conductivity'
DO ispec = 1,nspec
  WRITE(ncoutp,'(2I5)')ispec,ncocon
  WRITE(ncoutp,'(5(1PE15.7))') (condco(icoeff,ispec),icoeff=1,ncocon)
END DO

WRITE(ncoutp,*)'Binary diffusion coefficient'
DO ispec = 1,nspec
  WRITE(ncoutp,'(2I5)')ispec,ncodif
  DO jspec = 1,ispec
    WRITE(ncoutp,'(I5,5(1PE15.7))')jspec,  &
        (diffco(icoeff,jspec,ispec),icoeff=1,ncodif)
  END DO
END DO

WRITE(ncoutp,*)'Thermal diffusion ratio'
DO ispec = 1,nspec
  WRITE(ncoutp,'(2I5)')ispec,ncotdr
  DO jspec = 1,ispec-1
    WRITE(ncoutp,'(I5,5(1PE15.7))')jspec,  &
        (tdrcco(icoeff,jspec,ispec),icoeff=1,ncotdr)
  END DO
END DO

! =============================================================================

WRITE(ncoutp,*)'End of file'
CLOSE(ncoutp)

! =============================================================================

! FILENAME ERROR HANDLER
GO TO 1020
1010  errstr = 'opening output file:'
CALL erhand(errstr,iefatl)
1020  CONTINUE
! END OF FILENAME ERROR HANDLER

! =============================================================================


RETURN
END SUBROUTINE outmol
