SUBROUTINE stnhcn(nhchld,chcode,lrcloc,lxdoor,lscode)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNHCN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-APR-2025: CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! STENCIL CONNECTIVITY FOR POLYNOMIAL RECONSTRUCTION
! ENSURE CONNECTIVITY OF ALL HALO CELLS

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
! noctmx : max size of octree arrays
! ncmpmx : max number of components (physical dimensions)
! nfacmx : max number of faces per cell
! nclean,n2htoh,nhto2h : cell face codes
! nsbase : cell face code base index
! chtwig : octree branch code

! =============================================================================

! GLOBAL DATA
! -----------
! input only
! nmcode(nsizmx) : list of cell M-codes
! ncell  : number of interior cells
! nrcell : number of halo cells

! nface : number of faces per cell
! nfsub : number of sub-faces on each cell face

! matinc(ncmpmx,nfacmx) : matrix of increments

! nochld(0:7,0:noctmx) : child array for global octree
! cocode(0:7,0:noctmx) : branch code array for global octree

! =============================================================================

! ARGUMENTS
! ---------
! nhchld(0:7,0:noctmx) : child array for halo-so-far octree
! chcode(0:7,0:noctmx) : branch code array for halo-so-far octree
! lrcloc(nsizmx) : halo cell indirection list
! lxdoor(nfacmx,nsizmx) : list of face neighbours for every cell
! lscode(nsizmx) : list of face neighbour codes for every cell

! =============================================================================


! ARGUMENTS
! =========
INTEGER, INTENT(IN)           :: nhchld(0:7,0:noctmx)
CHARACTER (LEN=1), INTENT(IN) :: chcode(0:7,0:noctmx)
INTEGER, INTENT(IN)           :: lrcloc(nsizmx)
INTEGER, INTENT(IN OUT)       :: lxdoor(nfacmx,nsizmx)
INTEGER, INTENT(IN OUT)       :: lscode(nsizmx)


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun,mcnxt,mctmp
INTEGER :: mploc(ncmpmx),mpnxt(ncmpmx)
INTEGER :: iofset,mocthi,nh2hcf
INTEGER :: jrcell,jccell,jface,jlevel
INTEGER :: kcell,klevel,kcellx,klevlx
INTEGER :: iscode,ifcode
CHARACTER (LEN=1) :: cfound,cfxtnd
LOGICAL flnixl,flnixr,flniyl,flniyr,flnizl,flnizr,flnind


! BEGIN
! =====

! =============================================================================

! RUN THROUGH ALL HALO CELLS
DO jrcell = 1, nrcell

! CELL INDEX
  jccell = lrcloc(jrcell)

! FETCH THE M-CODE FROM THE MAIN LIST
  CALL mcrtrv(mcrun,nmcode,nsizmx,jccell)

! GET THE LEVEL
  CALL mcglvl(mcrun,jlevel)

! GET THE CELL INTEGER COORDINATES
  CALL mccxyz(mcrun,jlevel,mploc(1),mploc(2),mploc(3))

! REINITIALISE THE CELL STATUS INDICATOR
! WHILE PRESERVING ANY BC CODES
  IF(lscode(jccell) /= nclean)THEN
    iscode = lscode(jccell)
    lscode(jccell) = nclean
    DO jface = 1, nface
      ifcode = MOD(iscode,nsbase)
      IF(ifcode >= nhto2h)ifcode = nclean
      lscode(jccell) = lscode(jccell) + ifcode*nsbase**(jface-1)
      iscode = iscode/nsbase
    END DO
  END IF

! RUN THROUGH THE FACES
  DO jface = 1,nface

!   INCREMENT THE CELL COORDINATES
    mpnxt(1) = mploc(1) + matinc(1,jface)
    mpnxt(2) = mploc(2) + matinc(2,jface)
    mpnxt(3) = mploc(3) + matinc(3,jface)

!   NEIGHBOUR CELL COORDINATE IN-OUT TEST
    flnixl = (mpnxt(1) < mpmin(1,jlevel))
    flnixr = (mpnxt(1) > mpmax(1,jlevel))
    flniyl = (mpnxt(2) < mpmin(2,jlevel))
    flniyr = (mpnxt(2) > mpmax(2,jlevel))
    flnizl = (mpnxt(3) < mpmin(3,jlevel))
    flnizr = (mpnxt(3) > mpmax(3,jlevel))
    flnind = .true.
    IF(flnixl.OR.flnixr)flnind = .false.
    IF(flniyl.OR.flniyr)flnind = .false.
    IF(flnizl.OR.flnizr)flnind = .false.

    IF(.NOT.flnind)THEN
            
!     NEIGHBOUR CELL IS OUTSIDE THE DOMAIN
!     CHECK FOR PERIODIC BC
      IF(nglobc(jface) == nsperi)THEN

!       SPECIAL CASE OF PERIODIC BC: USE WRAPPED COORDINATES
        IF(flnixl)mpnxt(1) = mpmax(1,jlevel) + 1 + (mpnxt(1)-mpmin(1,jlevel))
        IF(flnixr)mpnxt(1) = mpmin(1,jlevel) - 1 + (mpnxt(1)-mpmax(1,jlevel))
        IF(flniyl)mpnxt(2) = mpmax(2,jlevel) + 1 + (mpnxt(2)-mpmin(2,jlevel))
        IF(flniyr)mpnxt(2) = mpmin(2,jlevel) - 1 + (mpnxt(2)-mpmax(2,jlevel))
        IF(flnizl)mpnxt(3) = mpmax(3,jlevel) + 1 + (mpnxt(3)-mpmin(3,jlevel))
        IF(flnizr)mpnxt(3) = mpmin(3,jlevel) - 1 + (mpnxt(3)-mpmax(3,jlevel))
        flnind = .true.

      ELSE

!       NON-PERIODIC BC: NEIGHBOUR CELL IS OUTSIDE THE DOMAIN
        lxdoor(jface,jccell) = jccell

      END IF
!     CHECK FOR PERIODIC BC

    END IF
!   NEIGHBOUR CELL COORDINATE IN-OUT TEST

!   NEIGHBOUR CELL IS INSIDE THE DOMAIN
    IF(flnind)THEN
            
!     ASSEMBLE THE NEIGHBOUR M-CODE
      CALL mcxyzc(mcnxt,jlevel,mpnxt(1),mpnxt(2),mpnxt(3))

!     SEARCH FOR THE NEIGHBOUR M-CODE IN THE HALO-COMPLETED OCTREE
      CALL ocfind(nhchld,chcode,noctmx,mcnxt,klevel,kcell,cfound)

!     CHECK FINDINGS FROM THE HALO-COMPLETED OCTREE
      IF(cfound == chtwig)THEN

!       -----------------------------------------------------------------------

!       NEIGHBOUR IS LOCAL
!       ------------------
!       CHECK THE LEVEL
        IF(klevel == jlevel)THEN

!         CLEAN FACE
!         ----------
          lxdoor(jface,jccell) = lrcloc(kcell)
  
        ELSE IF(klevel == jlevel-1)THEN
            
!         h-2h TRANSITION
!         ---------------
          lxdoor(jface,jccell) = lrcloc(kcell)
          CALL mcgocr(mcrun,mocthi)
          nh2hcf = nhto2h + mcqtbl(mocthi,jface)
          lscode(jccell) = lscode(jccell) + nh2hcf*nsbase**(jface-1)

        ELSE

!         ERROR CONDITION - neighbour cell not found in halo octree
!         ---------------
          CALL erhand('stnhcn', 'neighbour not found in halo.',4)

        END IF

!       -----------------------------------------------------------------------

      ELSE IF(cfound == chnrml)THEN
            
!       -----------------------------------------------------------------------

!       NEIGHBOUR NOT FOUND AT THIS LEVEL
!       ---------------------------------
!       2h-h TRANSITION

!       FIND ALL THE FACE-NEIGHBOUR h-CELLS
        DO iofset = 1,nfsub

          CALL mccopy(mcnxt,mctmp)
          mocthi = mcftbl(iofset,jface)
          CALL mchire(mctmp,mocthi)

!         SEARCH FOR THE EXTENDED NEIGHBOUR M-CODE IN THE HALO-COMPLETED OCTREE
          CALL ocfind(nhchld,chcode,noctmx,mctmp,klevlx,kcellx,cfxtnd)

!         CHECK FINDINGS
          IF(cfxtnd == chtwig)THEN

            IF(iofset == 1)THEN
              lxdoor(jface,jccell) = lrcloc(kcellx)
              lscode(jccell) = lscode(jccell) + n2htoh*nsbase**(jface-1)
            END IF

          ELSE

!           EXTENDED NEIGHBOUR NOT FOUND IN THE HALO-COMPLETED OCTREE

!           SEARCH FOR THE EXTENDED NEIGHBOUR M-CODE IN THE MAIN OCTREE
            CALL ocfind(nochld,cocode,noctmx,mctmp,klevlx,kcellx,cfxtnd)

!           CHECK FINDINGS
            IF(cfxtnd == chtwig)THEN

              IF(iofset == 1)THEN
                lxdoor(jface,jccell) = kcellx
                lscode(jccell) = lscode(jccell) + n2htoh*nsbase**(jface-1)
              END IF

            ELSE

!             EXTENDED NEIGHBOUR NOT FOUND IN EITHER OCTREE
              lxdoor(jface,jccell) = jccell

            END IF
!           CHECK FINDINGS

          END IF
!         CHECK FINDINGS

        END DO
!       FIND ALL THE FACE-NEIGHBOUR h-CELLS

!       -----------------------------------------------------------------------

      ELSE

!       -----------------------------------------------------------------------

!       NEIGHBOUR NOT FOUND IN THE HALO-COMPLETED OCTREE

!       SEARCH IN THE MAIN OCTREE
        CALL ocfind(nochld,cocode,noctmx,mcnxt,klevel,kcell,cfound)

!       CHECK FINDINGS FROM THE MAIN OCTREE
        IF(cfound == chtwig)THEN

!         ---------------------------------------------------------------------

!         NEIGHBOUR IS LOCAL
!         ------------------
!         CHECK THE LEVEL
          IF(klevel == jlevel)THEN

!           CLEAN FACE
!           ----------
            lxdoor(jface,jccell) = kcell
  
          ELSE IF(klevel == jlevel-1)THEN
            
!           h-2h TRANSITION
!           ---------------
            lxdoor(jface,jccell) = kcell
            CALL mcgocr(mcrun,mocthi)
            nh2hcf = nhto2h + mcqtbl(mocthi,jface)
            lscode(jccell) = lscode(jccell) + nh2hcf*nsbase**(jface-1)

          ELSE

!           ERROR CONDITION - neighbour not found in main octree
!           ---------------
            CALL erhand('stnhcn', 'neighbour not found in main.',4)

          END IF

!         ---------------------------------------------------------------------

        ELSE IF(cfound == chnrml)THEN
            
!         ---------------------------------------------------------------------

!         NEIGHBOUR NOT FOUND AT THIS LEVEL
!         ---------------------------------
!         2h-h TRANSITION

!         FIND ALL THE FACE-NEIGHBOUR h-CELLS
          DO iofset = 1,nfsub

            CALL mccopy(mcnxt,mctmp)
            mocthi = mcftbl(iofset,jface)
            CALL mchire(mctmp,mocthi)

!           SEARCH FOR THE EXTENDED NEIGHBOUR M-CODE IN THE MAIN OCTREE
            CALL ocfind(nochld,cocode,noctmx,mctmp,klevlx,kcellx,cfxtnd)

!           CHECK FINDINGS
            IF(cfxtnd == chtwig)THEN

              IF(iofset == 1)THEN
                lxdoor(jface,jccell) = kcellx
                lscode(jccell) = lscode(jccell) + n2htoh*nsbase**(jface-1)
              END IF

            ELSE

!             EXTENDED NEIGHBOUR NOT FOUND IN THE MAIN OCTREE

!             SEARCH IN THE HALO-COMPLETED OCTREE
              CALL ocfind(nhchld,chcode,noctmx,mctmp,klevlx,kcellx,cfxtnd)

!             CHECK FINDINGS
              IF(cfxtnd == chtwig)THEN

                IF(iofset == 1)THEN
                  lxdoor(jface,jccell) = lrcloc(kcellx)
                  lscode(jccell) = lscode(jccell) + n2htoh*nsbase**(jface-1)
                END IF

              ELSE

!               EXTENDED NEIGHBOUR NOT FOUND IN EITHER OCTREE
                lxdoor(jface,jccell) = jccell

              END IF
!             CHECK FINDINGS

            END IF
!           CHECK FINDINGS

          END DO
!         FIND ALL THE FACE-NEIGHBOUR h-CELLS

!         ---------------------------------------------------------------------

        END IF
!       CHECK FINDINGS FROM THE MAIN OCTREE

!       -----------------------------------------------------------------------

      END IF
!     CHECK FINDINGS FROM THE HALO-COMPLETED OCTREE
    
    END IF
!   NEIGHBOUR CELL IS INSIDE THE DOMAIN
    
  END DO
! RUN THROUGH THE FACES

END DO
! RUN THROUGH ALL HALO CELLS

! =============================================================================


RETURN
END SUBROUTINE stnhcn
