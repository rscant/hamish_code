SUBROUTINE stnlin

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNLIN
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 14-OCT-2019:  CREATED
! 17-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 23-JUL-2024:  RSC UPDATED FOR EXTRA PERFORMANCE
! 02-SEP-2025:  RSC BUG FIX PCOUNT ARRAY MISMATCH

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! READS A PRE-STORED LIBRARY OF STENCIL CONFIGURATIONS
! STORES THE MOORE-PENROSE PSEUDO-INVERSE FOR EACH CONFIGURATION
! FOR 3D STENCILS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! =============================================================================

! GLOBAL PARAMETERS
! -----------------
! nampmx : max size of stored Moore-Penrose pseudo-inverse array
! nstrmx : max size of xyz-order coordinate array
! ninvmx : max number of stored Moore-Penrose pseudo-inverses
! ncstmx : max size of each stored stencil
! nsizmx : max number of cells

! =============================================================================

! GLOBAL DATA
! -----------
! amplib(nampmx) : stored Moore-Penrose pseudo-inverse
! scstor(nstrmx) : stored stencil xyz-order coordinate array
! nistnv(ninvmx) : stored stencils
! nistor(ninvmx) : start index for every stored stencil
! nostor(ninvmx) : size of every stored stencil
! nmpinv : number of stored inverses

! parray(nsizmx) : parallel transfer array

! =============================================================================

! PARAMETERS
! ==========
DOUBLE PRECISION :: sscale
PARAMETER(sscale = 1.0D1)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xstorl(ncstmx,ninvmx)
DOUBLE PRECISION :: ystorl(ncstmx,ninvmx)
DOUBLE PRECISION :: zstorl(ncstmx,ninvmx)
DOUBLE PRECISION :: ampinv(ncstmx,npcfmx)
DOUBLE PRECISION :: xstord(ncstmx),ystord(ncstmx),zstord(ncstmx)
DOUBLE PRECISION :: scoord(ncstmx)
DOUBLE PRECISION :: pcount(1)
INTEGER :: nstloc(ncstmx)
INTEGER :: nstorl(ninvmx)
INTEGER :: istorc,jstorc,nstorc
INTEGER :: jscell,jcsten,njsten
INTEGER :: jstinv,jkpoly,nkpoly
INTEGER :: ncount,idims
INTEGER :: iroot
LOGICAL :: fxsten


! BEGIN
! =====

! =============================================================================

! INITIALISE NUMBER OF STORED STENCILS
nstorc = 0

! =============================================================================

! DATA IS READ BY THE LOWEST-RANKED PROCESSOR AND BROADCAST TO THE OTHERS
! ---------------------------------------------------------------------------

! SET ID OF ROOT (BROADCASTING) PROCESSOR
iroot = 0

! INITIALISE THE BROADCAST COUNTER
pcount(1) = zero

! INITIALISE THE BROADCAST ARRAY
! RSC 17-JUN-2024
DO ncount = 1, nsizmx
  parray(ncount) = zero
END DO

! =============================================================================

! LOWEST-RANKED PROCESSOR
IF(iproc == iroot)THEN

! =============================================================================

! CHECK FOR EXISTENCE OF STENCIL LIBRARY FILE
  INQUIRE(FILE=fnsten,EXIST=fxsten)
  IF(fxsten)THEN

!   READ THE STENCIL LIBRARY FILE
    OPEN(UNIT=ncsten,FILE=fnsten,FORM='FORMATTED')

!   READ AND IGNORE THE HEADER
    READ(ncsten,*)
    READ(ncsten,*)
    READ(ncsten,*)
    READ(ncsten,*)
    READ(ncsten,*)

!   RUN THROUGH THE NUMBER OF DIMENSIONS
    DO idims = 1,ndims

!     READ AND IGNORE THE HEADER (FOR THAT DIMENSION)
      READ(ncsten,*)
      READ(ncsten,*)

!     NUMBER OF LIBRARY ENTRIES
      READ(ncsten,*)
      READ(ncsten,*)nstorc
      READ(ncsten,*)

!     READ THE STORED STENCILS
      DO istorc = 1, nstorc

!       SIZE OF STORED STENCIL
        READ(ncsten,*)
        READ(ncsten,*)jstorc,njsten

!       RUN THROUGH THE STORED STENCIL
        DO jcsten = 1, njsten

!         STORED STENCIL RELATIVE COORDINATES
          READ(ncsten,*)jscell, xstorl(jcsten,istorc),  &
                                ystorl(jcsten,istorc),  &
                                zstorl(jcsten,istorc)

        END DO
!       RUN THROUGH THE STENCIL
        nstorl(istorc) = njsten
        READ(ncsten,*)

      END DO
!     READ THE STORED STENCILS
      READ(ncsten,*)

    END DO
!   RUN THROUGH THE NUMBER OF DIMENSIONS

!   CLOSE THE STENCIL LIBRARY FILE
    CLOSE(ncsten)

  END IF
! CHECK FOR EXISTENCE OF STENCIL LIBRARY FILE

! =============================================================================

! COMPRESS THE DATA
! -----------------

! NUMBER OF LIBRARY ENTRIES
  ncount = 1
  parray(ncount) = REAL(nstorc)

! RUN THROUGH THE STORED STENCILS
  DO istorc = 1, nstorc

!   SIZE OF STORED STENCIL
    njsten = nstorl(istorc)
    ncount = ncount + 1
    parray(ncount) = REAL(njsten)

!   RUN THROUGH THE STORED STENCIL
    DO jcsten = 1, njsten

!     STORED STENCIL RELATIVE COORDINATES
      ncount = ncount + 1
      parray(ncount) = xstorl(jcsten,istorc)
      ncount = ncount + 1
      parray(ncount) = ystorl(jcsten,istorc)
      ncount = ncount + 1
      parray(ncount) = zstorl(jcsten,istorc)

    END DO
!   RUN THROUGH THE STORED STENCIL

  END DO
! RUN THROUGH THE STORED STENCILS

! BROADCAST COUNTER
  pcount(1) = REAL(ncount)

! CHECK BROADCAST COUNTER AGAINST BROADCAST ARRAY SIZE
! RSC 17-JUN-2024
  IF(ncount > nsizmx)THEN
    CALL erhand('stnlin','broadcast array size too small.',3)
  END IF

! =============================================================================

END IF
! LOWEST-RANKED PROCESSOR

! =============================================================================

! BROADCAST (OR RECEIVE) THE COUNTER
! ----------------------------------
CALL p_bcst(pcount(1),1,1,iroot)
ncount = nint(pcount(1))

! BROADCAST (OR RECEIVE) THE DATA
! -------------------------------
! RSC 17-JUN-2024
CALL p_bcst(parray,nsizmx,ncount,iroot)

! =============================================================================

! NOT THE LOWEST-RANKED PROCESSOR
IF(iproc /= 0)THEN

! =============================================================================

! UNCOMPRESS THE DATA
! -------------------

! NUMBER OF LIBRARY ENTRIES
  ncount = 1
  nstorc = nint(parray(ncount))

! RUN THROUGH THE STORED STENCILS
  DO istorc = 1, nstorc

!   SIZE OF STORED STENCIL
    ncount = ncount + 1
    njsten = nint(parray(ncount))

!   RUN THROUGH THE STORED STENCIL
    DO jcsten = 1, njsten

!     STORED STENCIL RELATIVE COORDINATES
      ncount = ncount + 1
      xstorl(jcsten,istorc) = parray(ncount)
      ncount = ncount + 1
      ystorl(jcsten,istorc) = parray(ncount)
      ncount = ncount + 1
      zstorl(jcsten,istorc) = parray(ncount)

    END DO
!   RUN THROUGH THE STORED STENCIL
    nstorl(istorc) = njsten

  END DO
! RUN THROUGH THE STORED STENCILS

! =============================================================================

END IF
! NOT THE LOWEST-RANKED PROCESSOR

! =============================================================================

! PRECOMPUTE THE STORED STENCIL DATA

! CHECK FOR STORED STENCILS
IF(nstorc > 0)THEN

! NUMBER OF POLYNOMIAL COEFFICIENTS
  nkpoly = npcac4

! READ THE STORED STENCILS
  jstorc = 1
  jstinv = 1
  DO istorc = 1, nstorc

!   SIZE OF STORED STENCIL
    njsten = nstorl(istorc)

!   RUN THROUGH THE STORED STENCIL
    DO jcsten = 1, njsten

!     STORED STENCIL RELATIVE COORDINATES
      xstord(jcsten) = xstorl(jcsten,istorc)
      ystord(jcsten) = ystorl(jcsten,istorc)
      zstord(jcsten) = zstorl(jcsten,istorc)

!     MAP TO 1D USING X-Y-Z ORDERING
      nstloc(jcsten) = jcsten
      scoord(jcsten) = xstord(jcsten)  &
                     +(ystord(jcsten)  &
                     + zstord(jcsten)*sscale)*sscale

    END DO
!   RUN THROUGH THE STENCIL

!   SORT BY MAPPED RELATIVE COORDINATE
    CALL sortri(scoord,nstloc,ncstmx,njsten)

!   ADD SORTED STENCIL TO LIBRARY OF STORED CONFIGURATIONS
    nistor(istorc) = jstorc
    DO jcsten = 1, njsten
      scstor(jstorc) = scoord(jcsten)
      jstorc = jstorc + 1
    END DO
    nostor(istorc) = njsten

!   COMPUTE AND STORE THE MOORE-PENROSE PSEUDO-INVERSE
    CALL crelib(xstord,ystord,zstord,nstloc,njsten,ampinv)

!   ADD THE MOORE-PENROSE PSEUDO-INVERSE TO LIBRARY OF STORED INVERSES
    nistnv(istorc) = jstinv
    DO jkpoly = 1, nkpoly
      DO jcsten = 1, njsten
        amplib(jstinv) = ampinv(jcsten,jkpoly)
        jstinv = jstinv + 1
      END DO
    END DO

  END DO
! READ THE STORED STENCILS

END IF
! CHECK FOR STORED STENCILS

! NUMBER OF STORED INVERSES
nmpinv = nstorc

! =============================================================================


RETURN
END SUBROUTINE stnlin
