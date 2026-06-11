SUBROUTINE stncat(iccell,ncsloc,nosloc,xyzstn,levstn,irepol,istorc)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNCAT
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 14-OCT-2019:  CREATED
! 31-OCT-2020:  RSC REVISED STORAGE FOR STENCILS
! 30-NOV-2022:  RSC UPDATED STENCIL CONSTRUCTION
! 12-JUL-2024:  RSC UPDATED MEMORY MANAGEMENT
! 25-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 02-DEC-2024:  RSC BUG FIX GLOBAL DOMAIN SIZE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CATEGORISES EACH STENCIL
! USING A PRE-STORED LIBRARY OF CONFIGURATIONS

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
! nsizmx : max number of cells on this processor
! ncmpmx : max number of components
! ncstmx : max number of cells in the central stencil
! nlevmx : max number of cell levels
! ninvmx : max number of stored stencils

! =============================================================================

! GLOBAL DATA
! -----------
! input only
! ovsize(0:nlevmx) : reciprocal cell size for every level
! nostor(ninvmx) : number of cells in each stored stencil
! scstor(ncstmx,ninvmx) : xyz-order index of each cell in the stored stencil
!                         in the static library
! scsdyn(ncstmx,ninvmx) : xyz-order index of each cell in the stored stencil
!                         in the dynamic library
! nmpinv : number of stored stencils in the static library
! nmpdyn : number of stored stencils in the dynamic library

! =============================================================================

! LOCAL PARAMETERS GLOBALLY DEFINED
! ----------------
! ntstmx : max number of cells in the temporary stencil

! =============================================================================

! ARGUMENTS
! ---------
! iccell : the central cell ID
! ncsloc(ntstmx) : local copy of the candidate stencil
! nosloc : number of cells in the local copy of the candidate stencil
! xyzstn(ncmpmx,nsizmx) : cell-centre coordinates for every cell
! levstn(nsizmx) : cell level for every cell
! irepol : stencil indicator for the central cell
! istorc : index number of the stored stencil or zero if no match

! =============================================================================


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: sscale = 1.0D1
DOUBLE PRECISION, PARAMETER :: stotol = 1.0D-20
DOUBLE PRECISION, PARAMETER :: gdltol = 1.0D-10


! ARGUMENTS
! =========
INTEGER, INTENT(IN)       :: iccell
INTEGER, INTENT(IN OUT)   :: ncsloc(ntstmx)
INTEGER, INTENT(IN)       :: nosloc
REAL(KIND=dp), INTENT(IN) :: xyzstn(ncmpmx,nsizmx)
INTEGER, INTENT(IN)       :: levstn(nsizmx)
INTEGER, INTENT(IN OUT)   :: irepol
INTEGER, INTENT(IN OUT)   :: istorc


! LOCAL DATA
! ==========
DOUBLE PRECISION :: scoord(ntstmx)
DOUBLE PRECISION :: xcentc,ycentc,zcentc,ocsize
DOUBLE PRECISION :: xstenc,ystenc,zstenc
DOUBLE PRECISION :: stotal,scdiff
INTEGER :: nmatch(ninvmx)
INTEGER :: nstloc(ntstmx)
INTEGER :: jscell,jcsten,jlevel,njsten
INTEGER :: jstorc
INTEGER :: istdyn
CHARACTER (LEN=50) :: stnstr
LOGICAL :: flsdyn
LOGICAL :: flsmat


! BEGIN
! =====

! =============================================================================

! INITIALISE STENCIL CATEGORY INDICATOR
irepol = 0

! =============================================================================

! CHECK FOR STORED STENCILS
! -------------------------
IF(nmpinv > 0)THEN

! INITIALISE LIBRARY INDEX
  DO istorc = 1, nmpinv
    nmatch(istorc) = 0
  END DO

! CENTRAL CELL COORDINATES AND SIZE
  xcentc = xyzstn(1,iccell)
  ycentc = xyzstn(2,iccell)
  zcentc = xyzstn(3,iccell)
  jlevel = levstn(iccell)
  ocsize = ovsize(jlevel)

! RUN THROUGH THE STENCIL
  njsten = nosloc
  DO jcsten = 1, njsten

!   STENCIL CELL COORDINATES AND SIZE
!   RSC BUG FIX GLOBAL DOMAIN SIZE
    jscell = ncsloc(jcsten)
    xstenc = xyzstn(1,jscell) - xcentc
!    xstenc = xstenc - xgdlen*nint(xstenc/xgdlen)
    xstenc = xstenc - xgphyr*nint(xstenc/xgphyr)
    xstenc = xstenc*ocsize
    ystenc = xyzstn(2,jscell) - ycentc
!    ystenc = ystenc - ygdlen*nint(ystenc/(ygdlen + gdltol))
    ystenc = ystenc - ygphyr*nint(ystenc/(ygphyr + gdltol))
    ystenc = ystenc*ocsize
    zstenc = xyzstn(3,jscell) - zcentc
!    zstenc = zstenc - zgdlen*nint(zstenc/(zgdlen + gdltol))
    zstenc = zstenc - zgphyr*nint(zstenc/(zgphyr + gdltol))
    zstenc = zstenc*ocsize

!   MAP TO 1D USING X-Y-Z ORDERING
    nstloc(jcsten) = jscell
    scoord(jcsten) = xstenc + (ystenc + zstenc*sscale)*sscale

  END DO

! SORT BY MAPPED RELATIVE COORDINATE
  CALL sortri(scoord,nstloc,ntstmx,njsten)

! STORE THE SORTED STENCIL
  DO jcsten = 1, njsten
    ncsloc(jcsten) = nstloc(jcsten)
  END DO

! COMPARE TO LIBRARY OF STORED CONFIGURATIONS
  istorc = 1
  irepol = 0
  flsmat = .false.
  DO WHILE (istorc <= nmpinv)

!   CHECK THE SIZE OF THE STENCIL
    flsmat = (njsten == nostor(istorc))

!   INITIALISE THE TOTAL FOR COMPARISON
    stotal = zero

!   CHECK THE STRUCTURE OF THE STENCIL
    IF(flsmat)THEN

      jstorc = nistor(istorc)
      DO jcsten = 1, njsten
        scdiff = scoord(jcsten) - scstor(jstorc)
        jstorc = jstorc + 1
        stotal = stotal + scdiff*scdiff
      END DO

    END IF
    flsmat = flsmat.AND.(stotal < stotol)

!   CHECK FOR A MATCH TO A STENCIL ALREADY IN THE LIBRARY
    IF(flsmat)THEN

!     MATCH
      irepol = istorc
      nmatch(istorc) = nmatch(istorc) + 1
      EXIT

    ELSE

!     NO MATCH
      istorc =  istorc + 1

    ENDIF

  END DO
! END OF COMPARE TO LIBRARY OF STORED CONFIGURATIONS

! CHECK FOR UNMATCHED STENCIL
  IF(.NOT.flsmat)istorc = 0

! =============================================================================

! STORE EACH NEW STENCIL CONFIGURATION
! USING A DYNAMIC LIBRARY TO REMOVE DUPLICATES
  IF(nmpdyn >= 0)THEN

!   CHECK FOR UNMATCHED STENCIL
    IF(.NOT.flsmat)THEN

!     COMPARE TO DYNAMIC LIBRARY OF STORED CONFIGURATIONS
      IF(nmpdyn > 0)THEN

        istdyn = 1
        flsdyn = .false.
        DO WHILE (istdyn < nmpdyn)

!         CHECK THE SIZE OF THE STENCIL
          flsdyn = (njsten == nosdyn(istdyn))

!         INITIALISE THE TOTAL FOR COMPARISON
          stotal = zero

!         CHECK THE STRUCTURE OF THE STENCIL
          IF(flsdyn)THEN

            DO jcsten = 1, njsten
              scdiff = scoord(jcsten) - scsdyn(jcsten,istdyn)
              stotal = stotal + scdiff*scdiff
            END DO

          END IF
          flsdyn = flsdyn.AND.(stotal < stotol)

!         CHECK FOR A MATCH TO A STENCIL IN THE DYNAMIC LIBRARY
          IF(flsdyn)EXIT

          istdyn =  istdyn + 1

        END DO

!       CHECK FOR UNMATCHED STENCIL
        IF(.NOT.flsdyn)THEN
        
!         SEARCH COMPLETE
!         STORE THE NEW STENCIL IN THE DYNAMIC LIBRARY
          DO jcsten = 1, njsten
            scsdyn(jcsten,istdyn) = scoord(jcsten)
          END DO
          nosdyn(istdyn) = njsten
          nmpdyn = nmpdyn + 1

!         WRITE OUT THE NEW STENCIL
          CALL stname(iccell,stnstr)
          WRITE(19,'(A)')stnstr
!          WRITE(19,'(I5,I9)')iccell,njsten
!          WRITE(19,'(2I5,I9)')nmpdyn+1,iccell,njsten
          WRITE(19,'(I5,I9)')nmpdyn+1,njsten
          DO jcsten = 1,njsten
            jscell = nstloc(jcsten)
            xstenc = (xyzstn(1,jscell) - xcentc)*ocsize
            ystenc = (xyzstn(2,jscell) - ycentc)*ocsize
            zstenc = (xyzstn(3,jscell) - zcentc)*ocsize
            WRITE(19,'(I5,3F5.1)')jcsten,xstenc,ystenc,zstenc
          END DO
          WRITE(19,*)

        END IF
!       CHECK FOR UNMATCHED STENCIL

      ELSE

!       STORE THE NEW STENCIL IN THE DYNAMIC LIBRARY
        istdyn = 1
        DO jcsten = 1, njsten
          scsdyn(jcsten,istdyn) = scoord(jcsten)
        END DO
        nosdyn(istdyn) = njsten
        nmpdyn = nmpdyn + 1

!       WRITE OUT THE NEW STENCIL
        CALL stname(iccell,stnstr)
        WRITE(19,'(A)')stnstr
!        WRITE(19,'(I5,I9)')iccell,njsten
        WRITE(19,'(I5,I9)')nmpdyn+1,njsten
        DO jcsten = 1,njsten
          jscell = nstloc(jcsten)
          xstenc = (xyzstn(1,jscell) - xcentc)*ocsize
          ystenc = (xyzstn(2,jscell) - ycentc)*ocsize
          zstenc = (xyzstn(3,jscell) - zcentc)*ocsize
          WRITE(19,'(I5,3F5.1)')jcsten,xstenc,ystenc,zstenc
        END DO
        WRITE(19,*)

      END IF
!     COMPARE TO DYNAMIC LIBRARY OF STORED CONFIGURATIONS

    END IF
!   CHECK FOR UNMATCHED STENCIL

  END IF
! STORE EACH NEW STENCIL CONFIGURATION

! =============================================================================

END IF
! CHECK FOR STORED STENCILS

! =============================================================================


RETURN
END SUBROUTINE stncat
