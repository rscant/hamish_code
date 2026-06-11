SUBROUTINE diffit

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! DIFFIT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 10-SEP-2020:  CREATED

! DESCRIPTION
! -----------
! FILTERS THE MOLECULAR TRANSPORT DATA
! FOR GREATER COMPUATIONAL EFFICIENCY
! IN SUBSEQUENT EVALUATION OF THE MIXTURE TRANSPORT COEFFICIENTS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_ppdfit
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
INTEGER :: ntmax
PARAMETER(ntmax = 500)
INTEGER :: ncplot
PARAMETER(ncplot = 8)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: dmspec(ntmax,nspcmx,nspcmx)
DOUBLE PRECISION :: dmrfit(ntmax,nspcmx,nspcmx)
DOUBLE PRECISION :: tdspec(ntmax,nspcmx,nspcmx)
DOUBLE PRECISION :: diffcr(ndcfmx,nspcmx,nspcmx)
DOUBLE PRECISION :: vsspec(ntmax,nspcmx),tcspec(ntmax,nspcmx)
DOUBLE PRECISION :: visfit(ntmax,nspcmx),confit(ntmax,nspcmx)
DOUBLE PRECISION :: diffgb(nspcmx,nspcmx)
DOUBLE PRECISION :: visccr(ndcfmx,nspcmx),condcr(ndcfmx,nspcmx)
DOUBLE PRECISION :: tvalue(ntmax)
DOUBLE PRECISION :: tm2fit(ntmax),fn2fit(ntmax)
DOUBLE PRECISION :: viscgb(nspcmx),condgb(nspcmx)
DOUBLE PRECISION :: acoefs(ndcfmx)
DOUBLE PRECISION :: tlower,tupper,tincrm
DOUBLE PRECISION :: tlowfr,tuppfr
DOUBLE PRECISION :: pratio,tratio,tlnloc
DOUBLE PRECISION :: fornow
DOUBLE PRECISION :: chisqr
DOUBLE PRECISION :: diftol
INTEGER :: jspec,kspec,jcoeff
INTEGER :: jtemps,ntemps
INTEGER :: jtempf,ntempf
INTEGER :: ncfvis,ncfcon,ncfdif


! BEGIN
! =====

! =============================================================================

! SPECIES TRANSPORT COEFFICIENTS FROM POLYNOMIALS
! -----------------------------------------------

! TEMPERATURE VALUES
tlower = 2.0D2
tupper = 3.0D3
ntemps = 57
tincrm = (tupper - tlower)/REAL(ntemps-1)
DO jtemps = 1,ntemps
  tvalue(jtemps) = tlower + tincrm*REAL(jtemps-1)
END DO

! PRESSURE RATIO
plocal = 1.0D5
pratio = pdifgb/plocal

! -----------------------------------------------------------------------------

! REPORT
WRITE(ncrept,*)'Read the molecular transport data:'
WRITE(ncrept,*)

! -----------------------------------------------------------------------------

! RUN THROUGH ALL SPECIES
DO jspec = 1, nspec

! -----------------------------------------------------------------------------

! RUN THROUGH ALL TEMPERATURE POINTS
  DO jtemps = 1,ntemps

!   TEMPERATURE RATIO
    tratio = tvalue(jtemps)/tdifgb
    tlnloc = LOG(tratio)

!   SPECIES VISCOSITY
    fornow = viscco(ncovis,jspec)
    DO jcoeff = ncovm1,1,-1
      fornow = viscco(jcoeff,jspec) + fornow*tlnloc
    END DO
    vsspec(jtemps,jspec) = EXP(fornow)

!   SPECIES THERMAL CONDUCTIVITY
    fornow = condco(ncocon,jspec)
    DO jcoeff = ncocm1,1,-1
      fornow = condco(jcoeff,jspec) + fornow*tlnloc
    END DO
    tcspec(jtemps,jspec) = EXP(fornow)

  END DO
! RUN THROUGH ALL TEMPERATURE POINTS

! -----------------------------------------------------------------------------

! SPECIES BINARY DIFFUSION COEFFICIENTS
  DO kspec = 1, jspec

!   RUN THROUGH ALL TEMPERATURE POINTS
    DO jtemps = 1,ntemps

!     TEMPERATURE RATIO
      tratio = tvalue(jtemps)/tdifgb
      tlnloc = LOG(tratio)

      fornow = diffco(ncodif,kspec,jspec)
      DO jcoeff = ncodm1,1,-1
        fornow = diffco(jcoeff,kspec,jspec) + fornow*tlnloc
      END DO
      dmspec(jtemps,kspec,jspec) = EXP(fornow)

    END DO
!   RUN THROUGH ALL TEMPERATURE POINTS

  END DO
! SPECIES BINARY DIFFUSION COEFFICIENTS

! -----------------------------------------------------------------------------

! SPECIES THERMAL DIFFUSION RATIO
  DO kspec = 1, jspec

!   RUN THROUGH ALL TEMPERATURE POINTS
    DO jtemps = 1,ntemps

!     TEMPERATURE RATIO
      tratio = tvalue(jtemps)/tdifgb

      fornow = tdrcco(ncotdr,kspec,jspec)
      DO jcoeff = ncotm1-1,1,-1
        fornow = tdrcco(jcoeff,kspec,jspec) + fornow*tratio
      END DO
      tdspec(jtemps,kspec,jspec) = fornow

    END DO
!   RUN THROUGH ALL TEMPERATURE POINTS

  END DO
! SPECIES THERMAL DIFFUSION RATIO

! -----------------------------------------------------------------------------

END DO
! RUN THROUGH ALL SPECIES

! -----------------------------------------------------------------------------

! SPECIES BINARY DIFFUSION COEFFICIENT MATRIX IS SYMMETRIC
DO jspec = 1, nspec
  DO kspec = jspec+1, nspec
    DO jtemps = 1, ntemps
      dmspec(jtemps,kspec,jspec) = dmspec(jtemps,jspec,kspec)
    END DO
  END DO
END DO

! SPECIES THERMAL DIFFUSION RATIO MATRIX IS SYMMETRIC
DO jspec = 1, nspec
  DO kspec = jspec+1, nspec
    DO jtemps = 1, ntemps
      tdspec(jtemps,kspec,jspec) = tdspec(jtemps,jspec,kspec)
    END DO
  END DO
END DO

! =============================================================================

! REFITTING
! ---------
WRITE(ncrept,*)'Refit the molecular transport data:'
WRITE(ncrept,*)

! -----------------------------------------------------------------------------

! SPECIES VISCOSITY
WRITE(ncrept,*)'Viscosity:'

diftol = 1.0D-2
ncfvis = 5

! TEMPERATURE VALUES
tlowfr = 2.0D2
tuppfr = 3.0D3
ntempf = 113
tincrm = (tuppfr - tlowfr)/REAL(ntempf-1)

! RUN THROUGH ALL SPECIES
DO jspec = 1, nspec

! -----------------------------------------------------------------------------

! REFERENCE VALUE
  viscgb(jspec) = EXP(viscco(1,jspec))

! RUN THROUGH TEMPERATURE POINTS
  DO jtempf = 1,ntempf

!   TEMPERATURE RATIO
    tratio = tlowfr + tincrm*REAL(jtempf-1)
    tratio = tratio/tdifgb
    tm2fit(jtempf) = tratio

!   FUNCTION TO FIT
    tlnloc = LOG(tratio)

    fornow = viscco(ncovis,jspec)
    DO jcoeff = ncovm1,1,-1
      fornow = viscco(jcoeff,jspec) + fornow*tlnloc
    END DO
    fn2fit(jtempf) = EXP(fornow)/viscgb(jspec)

  END DO
! RUN THROUGH ALL TEMPERATURE POINTS

! FIT THE POLYNOMIAL
  chisqr = zero
  CALL polfit(tm2fit,fn2fit,ntempf,ntmax, acoefs,ncfvis,ndcfmx,chisqr)

  WRITE(ncrept,*)'species',jspec

! STORE THE COEFFICIENTS
  DO jcoeff = 1, ncfvis
    visccr(jcoeff,jspec) = acoefs(jcoeff)
  END DO

! EVALUATE THE POLYNOMIAL
  DO jtemps = 1,ntemps

!   TEMPERATURE RATIO
    tratio = tvalue(jtemps)/tdifgb

    fornow = visccr(ncfvis,jspec)
    DO jcoeff = ncfvis-1,1,-1
      fornow = visccr(jcoeff,jspec) + fornow*tratio
    END DO
    visfit(jtemps,jspec) = fornow

  END DO
! RUN THROUGH ALL TEMPERATURE POINTS

END DO
WRITE(ncrept,*)
! RUN THROUGH ALL SPECIES

! -----------------------------------------------------------------------------

! SPECIES THERMAL CONDUCTIVITY
WRITE(ncrept,*)'Thermal conductivity:'

diftol = 1.0D-2
ncfcon = 5

! TEMPERATURE VALUES
tlowfr = 2.5D2
tuppfr = 3.0D3
ntempf = 441
tincrm = (tuppfr - tlowfr)/REAL(ntempf-1)

! RUN THROUGH ALL SPECIES
DO jspec = 1, nspec

! -----------------------------------------------------------------------------

! REFERENCE VALUE
  condgb(jspec) = EXP(condco(1,jspec))

! RUN THROUGH TEMPERATURE POINTS
  DO jtempf = 1,ntempf

!   TEMPERATURE RATIO
    tratio = tlowfr + tincrm*REAL(jtempf-1)
    tratio = tratio/tdifgb
    tm2fit(jtempf) = tratio

!   FUNCTION TO FIT
    tlnloc = LOG(tratio)

    fornow = condco(ncocon,jspec)
    DO jcoeff = ncocm1,1,-1
      fornow = condco(jcoeff,jspec) + fornow*tlnloc
    END DO
    fn2fit(jtempf) = EXP(fornow)/condgb(jspec)

  END DO
! RUN THROUGH ALL TEMPERATURE POINTS

! FIT THE POLYNOMIAL
  chisqr = zero
  CALL polfit(tm2fit,fn2fit,ntempf,ntmax, acoefs,ncfcon,ndcfmx,chisqr)

  WRITE(ncrept,*)'species',jspec

! STORE THE COEFFICIENTS
  DO jcoeff = 1, ncfcon
    condcr(jcoeff,jspec) = acoefs(jcoeff)
  END DO

! EVALUATE THE POLYNOMIAL
  DO jtemps = 1,ntemps

!   TEMPERATURE RATIO
    tratio = tvalue(jtemps)/tdifgb

    fornow = condcr(ncfcon,jspec)
    DO jcoeff = ncfcon-1,1,-1
      fornow = condcr(jcoeff,jspec) + fornow*tratio
    END DO
    confit(jtemps,jspec) = fornow

  END DO
! RUN THROUGH ALL TEMPERATURE POINTS

END DO
WRITE(ncrept,*)
! RUN THROUGH ALL SPECIES

! -----------------------------------------------------------------------------

! SPECIES BINARY DIFFUSION COEFFICIENTS
WRITE(ncrept,*)'Binary diffusion:'

diftol = 1.0D-2
ncfdif = 5

! TEMPERATURE VALUES
! WITH OPTIONS FOR FINE-TUNING
tlowfr = 2.0D2
tuppfr = 3.0D3
ntempf = 113
tincrm = (tuppfr - tlowfr)/REAL(ntempf-1)

! RUN THROUGH ALL SPECIES
DO jspec = 1, nspec
  DO kspec = 1, jspec

!   REFERENCE VALUE
    diffgb(kspec,jspec) = EXP(diffco(1,kspec,jspec))

!   RUN THROUGH TEMPERATURE POINTS
    DO jtempf = 1,ntempf

!     TEMPERATURE RATIO
      tratio = tlowfr + tincrm*REAL(jtempf-1)
      tratio = tratio/tdifgb
      tm2fit(jtempf) = tratio

!     FUNCTION TO FIT
      tlnloc = LOG(tratio)

      fornow = diffco(ncodif,kspec,jspec)
      DO jcoeff = ncodm1,1,-1
        fornow = diffco(jcoeff,kspec,jspec) + fornow*tlnloc
      END DO
      fn2fit(jtempf) = EXP(fornow)
      fn2fit(jtempf) = diffgb(kspec,jspec)*tratio*tratio /fn2fit(jtempf)

    END DO
!   RUN THROUGH ALL TEMPERATURE POINTS

!   FIT THE POLYNOMIAL
    chisqr = zero
    CALL polfit(tm2fit,fn2fit,ntempf,ntmax, acoefs,ncfdif,ndcfmx,chisqr)

    WRITE(ncrept,*)'species',jspec,kspec

!   STORE THE COEFFICIENTS
    DO jcoeff = 1, ncfdif
      diffcr(jcoeff,kspec,jspec) = acoefs(jcoeff)
    END DO

!   EVALUATE THE POLYNOMIAL
    DO jtemps = 1,ntemps

!     TEMPERATURE RATIO
      tratio = tvalue(jtemps)/tdifgb

      fornow = diffcr(ncfdif,kspec,jspec)
      DO jcoeff = ncfdif-1,1,-1
        fornow = diffcr(jcoeff,kspec,jspec) + fornow*tratio
      END DO
      dmrfit(jtemps,kspec,jspec) = fornow

    END DO
!   RUN THROUGH ALL TEMPERATURE POINTS

  END DO
END DO
! RUN THROUGH ALL SPECIES

! =============================================================================

! FINALISE THE COEFFICIENTS
DO jspec = 1, nspec

! VISCOSITY
  ncovis = ncfvis
  DO jcoeff = 1, ncovis
    viscco(jcoeff,jspec) = visccr(jcoeff,jspec)*viscgb(jspec)
  END DO

! THERMAL CONDUCTIVITY
  ncocon = ncfcon
  DO jcoeff = 1, ncocon
    condco(jcoeff,jspec) = condcr(jcoeff,jspec)*condgb(jspec)
  END DO

! BINARY DIFFUSION COEFFICIENTS
  DO kspec = 1, jspec

    ncodif = ncfdif
    DO jcoeff = 1, ncodif
      diffco(jcoeff,kspec,jspec) = diffcr(jcoeff,kspec,jspec)  &
          /diffgb(kspec,jspec)
    END DO

  END DO

END DO
WRITE(ncrept,*)
! RUN THROUGH ALL SPECIES

! =============================================================================


RETURN
END SUBROUTINE diffit
