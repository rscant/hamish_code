SUBROUTINE stnfnh(nhchld,chcode,lxdoor,lscode,lrnloc,lrcloc)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNFNH
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-NOV-2022: CREATED
! 12-JUL-2024: RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024: RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! STENCIL CONNECTIVITY FOR POLYNOMIAL RECONSTRUCTION
! ENSURE CONNECTIVITY OF FACE NEIGHBOUR HALO CELLS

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
! nrnloc(nremax) : face neighbour halo cell list
! nrncel : number of face neighbour halo cells

! nface : number of faces per cell
! nfsub : number of sub-faces on each cell face

! matinc(ncmpmx,nfacmx) : matrix of increments
! mapopp(nfacmx) : map of opposite faces within a cell
! mcftbl(4,nfacmx) : face neighbour octant table
! mcfcon(2,4) : quartet internal neighbour table
! mcface(2,4,nfacmx) : quartet internal face table

! nochld(0:7,0:noctmx) : child array for global octree
! cocode(0:7,0:noctmx) : branch code array for global octree

! =============================================================================

! ARGUMENTS
! ---------
! nhchld(0:7,0:noctmx) : child array for halo-so-far octree
! chcode(0:7,0:noctmx) : branch code array for halo-so-far octree
! lxdoor(nfacmx,nsizmx) : list of face neighbours for every cell
! lscode(nsizmx) : list of face neighbour codes for every cell
! lrnloc(nsizmx) : face neighbour halo cell list
! lrcloc(nsizmx) : halo cell indirection list for parallel receives

! =============================================================================


! ARGUMENTS
! =========
INTEGER, INTENT(IN)           :: nhchld(0:7,0:noctmx)
CHARACTER (LEN=1), INTENT(IN) :: chcode(0:7,0:noctmx)
INTEGER, INTENT(IN OUT)       :: lxdoor(nfacmx,nsizmx)
INTEGER, INTENT(IN OUT)       :: lscode(nsizmx)
INTEGER, INTENT(IN)           :: lrnloc(nsizmx)
INTEGER, INTENT(IN)           :: lrcloc(nsizmx)


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun,mcnxt,mctmp
INTEGER :: mploc(ncmpmx),mpnxt(ncmpmx)
INTEGER :: ifcode(nfacmx)
INTEGER :: irqloc(1:4)
INTEGER :: iscode
INTEGER :: iofset,mocthi
INTEGER :: jrncel,jrcold,jcentc,jrcloc
INTEGER :: jcface,jrface,jlevel,jquart,jsdirn,nsdirn
INTEGER :: klevlx,kcellh,kcelhh,kface,klink
CHARACTER (LEN=1) :: cfound


! BEGIN
! =====

! =============================================================================

! RUN THROUGH THE FACE-NEIGHBOUR HALO CELLS
jrcold = 0
DO jrncel = 1, nrncel

! FOR EACH FACE-NEIGHBOUR HALO CELL
  jrcloc = lrnloc(jrncel)
  IF(jrcloc /= jrcold)THEN

!   CHECK CELL FACE STATUS
    IF(lscode(jrcloc) /= nclean)THEN

!     CELL FACE STATUS IS NOT CLEAN
      iscode = lscode(jrcloc)
      DO jcface = 1,nface

        ifcode(jcface) = MOD(iscode,nsbase)
        iscode = iscode/nsbase

!       CHECK FOR 2h-h TRANSITION
        IF(ifcode(jcface) == n2htoh)THEN

!         FETCH THE M-CODE
          CALL mcrtrv(mcrun,nmcode,nsizmx,jrcloc)

!         GET THE LEVEL
          CALL mcglvl(mcrun,jlevel)

!         GET THE CELL INTEGER COORDINATES
          CALL mccxyz(mcrun,jlevel,mploc(1),mploc(2),mploc(3))

!         INCREMENT THE CELL COORDINATES
          mpnxt(1) = mploc(1) + matinc(1,jcface)
          mpnxt(2) = mploc(2) + matinc(2,jcface)
          mpnxt(3) = mploc(3) + matinc(3,jcface)

!         ASSEMBLE THE NEIGHBOUR M-CODE
          CALL mcxyzc(mcnxt,jlevel,mpnxt(1),mpnxt(2),mpnxt(3))

!         OPPOSITE FACE CODE
          jrface = mapopp(jcface)

!         FIND ALL THE FACE-NEIGHBOUR h-CELLS
          DO iofset = 1,4
            irqloc(iofset) = 0
          END DO
          DO iofset = 1, nfsub

            CALL mccopy(mcnxt,mctmp)
            mocthi = mcftbl(iofset,jcface)
            CALL mchire(mctmp,mocthi)

!           SEARCH FOR EXTENDED M-CODE IN THE LAYER-HALO OCTREE
            CALL ocfind(nhchld,chcode,noctmx,mctmp,klevlx,kcellh,cfound)

!           CHECK FINDINGS LAYER-HALO OCTREE
            IF(cfound == chtwig)THEN

!             2h-h TRANSITION
!             ---------------

!             SAVE THE QUARTET LOCATION
              kcelhh = lrcloc(kcellh)
              irqloc(iofset) = kcelhh

            ELSE

!             SEARCH FOR EXTENDED M-CODE IN THE MAIN OCTREE
              CALL ocfind(nochld,cocode,noctmx,mctmp,klevlx,kcellh,cfound)

!             CHECK FINDINGS MAIN OCTREE
              IF(cfound == chtwig)THEN

!               2h-h TRANSITION
!               ---------------

!               SAVE THE QUARTET LOCATION
                irqloc(iofset) = kcellh

              ELSE

!               ERROR CONDITION
                CONTINUE

              END IF
!             CHECK FINDINGS MAIN OCTREE

            END IF
!           CHECK FINDINGS LAYER-HALO OCTREE

          END DO
!         FIND ALL THE FACE-NEIGHBOUR h-CELLS

!         MAKE THE INTERNAL CONNECTIONS WITHIN THE QUARTET
          nsdirn = nfsub/2
          DO jquart = 1, nfsub
            jcentc = irqloc(jquart)
            DO jsdirn = 1, nsdirn
              kface = mcface(jsdirn,jquart,jcface)
              klink = mcfcon(jsdirn,jquart)
              lxdoor(kface,jcentc) = irqloc(klink)
            END DO
          END DO

        END IF
!       CHECK FOR 2h-h TRANSITION

      END DO
!     RUN THROUGH ALL FACES

    END IF
!   CHECK CELL FACE STATUS

    jrcold = jrcloc

  END IF
! FOR EACH FACE-NEIGHBOUR HALO CELL

END DO
! RUN THROUGH THE FACE-NEIGHBOUR HALO CELLS

! =============================================================================


RETURN
END SUBROUTINE stnfnh
