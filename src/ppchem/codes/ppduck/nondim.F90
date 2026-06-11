SUBROUTINE nondim

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! NONDIM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 16-DEC-2012:  CREATED

! DESCRIPTION
! -----------
! EVALUATES NON-DIMENSIONAL NUMBERS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_diffin
use com_ppdcom
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
INTEGER :: nrtmax
PARAMETER(nrtmax = 50)

INTEGER :: nrtemp
PARAMETER(nrtemp = 21)
DOUBLE PRECISION :: tinc
PARAMETER(tinc = 1.0D2)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: tvalue(nrtmax),tratio(nrtmax)
DOUBLE PRECISION :: viscos(nrtmax),diffus(nrtmax),conduc(nrtmax)
DOUBLE PRECISION :: dvalue(nrtmax),cptotl(nrtmax)
DOUBLE PRECISION :: pranno(nrtmax),shmdno(nrtmax),clewno(nrtmax)
DOUBLE PRECISION :: fornow
INTEGER :: ispec,jspec
INTEGER :: itint
INTEGER :: irtemp
INTEGER :: icoeff,ncoeff


! BEGIN
! =====

! =============================================================================

! REPORT
WRITE(ncrept,*)
WRITE(ncrept,*)'Dimensionless numbers:'
WRITE(ncrept,*)

! TEMPERATURE
tvalue(1) = 2.73D2
tvalue(2) = trefgb
DO irtemp = 3, nrtemp
  tvalue(irtemp) = tvalue(irtemp-1) + tinc
END DO

! NON-DIMENSIONAL NUMBERS
DO ispec = 1,nspec

  DO irtemp = 1, nrtemp

!   TEMPERATURE RATIO
    tratio(irtemp) = LOG(tvalue(irtemp)/trefgb)

!   VISCOSITY
    fornow = viscco(ncovis,ispec)
    DO icoeff = ncovis-1,1,-1
      fornow = fornow*tratio(irtemp) + viscco(icoeff,ispec)
    END DO
    viscos(irtemp) = EXP(fornow)

!   DIFFUSION COEFFICIENT
    jspec = ispec
    fornow = diffco(ncodif,ispec,jspec)
    DO icoeff = ncodif-1,1,-1
      fornow = fornow*tratio(irtemp) + diffco(icoeff,ispec,jspec)
    END DO
    diffus(irtemp) = EXP(fornow)

!   THERMAL CONDUCTIVITY
    fornow = condco(ncocon,ispec)
    DO icoeff = ncocon-1,1,-1
      fornow = fornow*tratio(irtemp) + condco(icoeff,ispec)
    END DO
    conduc(irtemp) = EXP(fornow)

!   DENSITY
    fornow = rguniv*tvalue(irtemp)/wmolar(ispec)
    dvalue(irtemp) = prefgb/fornow

!   MASS-BASED SPECIFIC HEAT CAPACITY AT CONSTANT PRESSURE

!   LOCATE TEMPERATURE WITHIN AN INTERVAL
    itint = 1
    1000      CONTINUE
    IF(tvalue(irtemp) > tinthi(itint,ispec))THEN
      IF(itint < ntint(ispec))THEN
        itint = itint + 1
        GO TO 1000
      END IF
    END IF
!   END OF LOOP 1000

!   EVALUATE CP
    ncoeff = ncofcp(itint,ispec)-2
    fornow = acofcp(ncoeff,itint,ispec)
    DO icoeff = ncoeff-1,1,-1
      fornow = fornow*tvalue(irtemp) + acofcp(icoeff,itint,ispec)
    END DO
    cptotl(irtemp) = fornow*rguniv/wmolar(ispec)

!   NON-DIMENSIONAL NUMBERS
    pranno(irtemp) = viscos(irtemp)*cptotl(irtemp)/conduc(irtemp)

    fornow = dvalue(irtemp)*diffus(irtemp)
    shmdno(irtemp) = viscos(irtemp)/fornow

    fornow = fornow*cptotl(irtemp)
    clewno(irtemp) = conduc(irtemp)/fornow

  END DO

! WRITE OUT THE RESULTS
  WRITE(ncrept,'(I5)')ispec
  WRITE(ncrept,*) 'Temp           Pr               Sc               Le'
  DO irtemp = 1, nrtemp

    WRITE(ncrept,'(4(1PE15.7))')tvalue(irtemp),  &
                 pranno(irtemp),shmdno(irtemp),clewno(irtemp)

  END DO

END DO

! =============================================================================


RETURN
END SUBROUTINE nondim
