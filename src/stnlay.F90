SUBROUTINE stnlay(iccell,xyzcel,levcel,flrloc,ncltmp,nplayr,ncstmp,nsofar,  &
                  nlcode,nlcell,nlcfac,flconn,nhchld,chcode,  &
                  lxdoor,lscode,lrcloc,bcostn,lbccel,lbcfac)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNLAY
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-NOV-2022:  CREATED
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! STENCIL CONNECTIVITY FOR POLYNOMIAL RECONSTRUCTION
! FINDS AND PROCESSES FACE NEIGHBOURS OF ALL CELLS IN THE PREVIOUS LAYER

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
! nlevmx : max number of cell levels
! noctmx : max size of octree arrays
! ncmpmx : max number of components (physical dimensions)
! nfacmx : max number of faces per cell
! nsperi : BC code for periodic boundary
! n2htoh,nhto2h,nbcond : cell face codes
! nsbase : cell face code base index
! chtwig,chnrml,chparl : octree branch codes

! =============================================================================

! GLOBAL DATA
! -----------
! input only
! nmcode(nsizmx) : list of M-codes for every cell
! nglobc(nfacmx) : BC codes on the faces of the global domain

! nface : number of faces on each cell
! nfsub : number of sub-faces on each cell face

! matinc(ncmpmx,nfacmx) : matrix of integer coordinate increments
! mpmin(ncmpmx,nlevmx) : min integer coordinate at each level
! mpmax(ncmpmx,nlevmx) : max integer coordinate at each level
! mdirn(nfacmx) : cell face direction table
! mcftbl(4,nfacmx) : face neighbour octant table
! mcqtbl(0:7,nfacmx) : face neighbour quartet table

! output only
! nbcval : number of BC cells

! =============================================================================

! LOCAL PARAMETERS GLOBALLY DEFINED
! ----------------
! ntstmx : max number of cells in the temporary stencil

! =============================================================================

! ARGUMENTS
! ---------
! iccell : the index number of the current central cell
! xyzcel : cell-centre coordinates of the current central cell
! levcel : level of the current central cell
! flrloc : flags for stencil cell augmentation rules
! ncltmp(ntstmx) : list of cells in the previous layer of the stencil
! nplayr : number of cells in the previous layer
! ncstmp(ntstmx) : local copy of the current temporary stencil
! nsofar : total number of cells in the current temporary stencil
! nlcode(ntstmx) : list of requested remote cell M-codes
!                  for the current temporary stencil
! nlcell : number of requested remote cell M-codes
! nlcfac(ntstmx) : list of face codes for the current temporary stencil
! flconn : connectivity flag for the current temporary stencil

! nhchld(0:7,0:noctmx) : child array for halo-so-far octree
! chcode(0:7,0:noctmx) : branch code array for halo-so-far octree

! lxdoor(nfacmx,nsizmx) : local copy of list of face neighbours for every cell
! lscode(nsizmx) : local copy of list of face neighbour codes for every cell
! lrcloc(nsizmx) : local copy of halo cell indirection list
!                  for parallel receives
! bcostn(ncmpmx,nsizmx) : local copy of physical coordinates
!                         of BC cell face centre
! lbccel(nsizmx) : local copy of list of BC cells
! lbcfac(nsizmx) : local copy of list of BC faces

! =============================================================================


! ARGUMENTS
! =========
INTEGER, INTENT(IN)                 :: iccell
REAL(KIND=dp), INTENT(IN)           :: xyzcel(ncmpmx)
INTEGER, INTENT(IN)                 :: levcel
LOGICAL, INTENT(IN)                 :: flrloc(0:nlrmax)
INTEGER, INTENT(IN)                 :: ncltmp(ntstmx)
INTEGER, INTENT(IN)                 :: nplayr
INTEGER, INTENT(IN OUT)             :: ncstmp(ntstmx)
INTEGER, INTENT(IN OUT)             :: nsofar
INTEGER(KIND=int64), INTENT(IN OUT) :: nlcode(ntstmx)
INTEGER, INTENT(IN OUT)             :: nlcell
INTEGER, INTENT(IN OUT)             :: nlcfac(ntstmx)
LOGICAL, INTENT(IN)                 :: flconn
INTEGER, INTENT(IN)                 :: nhchld(0:7,0:noctmx)
CHARACTER (LEN=1), INTENT(IN)       :: chcode(0:7,0:noctmx)
INTEGER, INTENT(IN OUT)             :: lxdoor(nfacmx,nsizmx)
INTEGER, INTENT(IN OUT)             :: lscode(nsizmx)
INTEGER, INTENT(IN)                 :: lrcloc(nsizmx)
REAL(KIND=dp), INTENT(IN OUT)       :: bcostn(ncmpmx,nsizmx)
INTEGER, INTENT(IN OUT)             :: lbccel(nsizmx)
INTEGER, INTENT(IN OUT)             :: lbcfac(nsizmx)


! LOCAL DATA
! ==========
REAL(KIND=dp) :: halfsz
INTEGER(KIND=int64) :: mcrun,mcnxt,mctmp,mcper
INTEGER :: mploc(ncmpmx),mpnxt(ncmpmx)
INTEGER :: jolayr,jccell,jcsten,jlsten,jlevel,jface
INTEGER :: kcell,kcellx,kcellh,kcelhh,kcelhx
INTEGER :: klevel,klevlx,klevlh,klvlhx
INTEGER :: lcell,lcellx,lcellh,lcelhh,lcelhx
INTEGER :: llevel,llevlx,llevlh,llvlhx
INTEGER :: nh2hcf
INTEGER :: iofset,mocthi
INTEGER :: iglobc
LOGICAL :: flnind,flstad,flnixl,flnixr,flniyl,flniyr,flnizl,flnizr
CHARACTER (LEN=1) :: cfound,cfounh,cfxtnd,cfxtnh,cfperi


! BEGIN
! =====

! =============================================================================

! STENCIL CELL COUNTER
jcsten = nsofar

! STENCIL REMOTE CELL COUNTER
jlsten = nlcell

! =============================================================================

! RUN THROUGH ALL CELLS IN PREVIOUS LAYER
DO jolayr = 1, nplayr

! GET THE CELL NUMBER
  jccell = ncltmp(jolayr)

! FETCH THE M-CODE
  CALL mcrtrv(mcrun,nmcode,nsizmx,jccell)

! GET THE LEVEL
  CALL mcglvl(mcrun,jlevel)

! GET THE CELL INTEGER COORDINATES
  CALL mccxyz(mcrun,jlevel,mploc(1),mploc(2),mploc(3))

! =============================================================================

! RUN THROUGH ALL FACES
  DO jface = 1,nface

!   INCREMENT THE CELL COORDINATES
    mpnxt(1) = mploc(1) + matinc(1,jface)
    mpnxt(2) = mploc(2) + matinc(2,jface)
    mpnxt(3) = mploc(3) + matinc(3,jface)

!   ===========================================================================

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

    IF(flnind)THEN

!     =========================================================================

!     NEIGHBOUR IS INSIDE THE DOMAIN
!     ------------------------------

!     CHECK THE STENCIL AUGMENTATION RULE
      flstad = .true.
      IF(flrloc(0))CALL stnsar(xyzcel,levcel,flrloc,mpnxt,jlevel,flstad)

      IF(flstad)THEN

!       -----------------------------------------------------------------------

!       AUGMENT THE STENCIL
!       -------------------

!       ASSEMBLE THE NEIGHBOUR M-CODE
        CALL mcxyzc(mcnxt,jlevel,mpnxt(1),mpnxt(2),mpnxt(3))

!       SEARCH FOR THE NEIGHBOUR
        CALL ocfind(nochld,cocode,noctmx,mcnxt,klevel,kcell,cfound)

!       CHECK FINDINGS
        IF(cfound == chtwig)THEN

!         ---------------------------------------------------------------------

!         NEIGHBOUR IS LOCAL
!         ------------------
!         CHECK THE LEVEL
          IF(klevel == jlevel)THEN

!           CLEAN FACE
!           ----------
!           ADD CELL TO STENCIL
            jcsten = jcsten + 1
            ncstmp(jcsten) = kcell

!           CONNECTIVITY
            IF(flconn)lxdoor(jface,iccell) = kcell

          ELSE IF(klevel == jlevel-1)THEN

!           h-2h TRANSITION
!           ---------------
!           ADD CELL TO STENCIL
            jcsten = jcsten + 1
            ncstmp(jcsten) = kcell

!           CONNECTIVITY
            IF(flconn)THEN
              lxdoor(jface,iccell) = kcell
              CALL mcgocr(mcrun,mocthi)
              nh2hcf = nhto2h + mcqtbl(mocthi,jface)
              lscode(iccell) = lscode(iccell) + nh2hcf*nsbase**(jface-1)
            END IF

          ELSE

!           ERROR CONDITION - local neighbour cell not found
!           ---------------
            CALL erhand('stnlay', 'local neighbour cell not found.',4)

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

!           SEARCH FOR THE EXTENDED NEIGHBOUR
            CALL ocfind(nochld,cocode,noctmx,mctmp,klevlx,kcellx,cfxtnd)

!           CHECK FINDINGS
            IF(cfxtnd == chtwig)THEN

!             EXTENDED NEIGHBOUR IS LOCAL
!             ADD CELL TO STENCIL
              jcsten = jcsten + 1
              ncstmp(jcsten) = kcellx

!             CONNECTIVITY
              IF(flconn)THEN
                IF(iofset == 1)THEN
                  lxdoor(jface,iccell) = kcellx
                  lscode(iccell) = lscode(iccell) + n2htoh*nsbase**(jface-1)
                END IF
              END IF

            ELSE IF(cfxtnd == chparl)THEN

!             EXTENDED NEIGHBOUR IS REMOTE

!             SEARCH THE HALO-SO-FAR OCTREE
              CALL ocfind(nhchld,chcode,noctmx,mctmp,klevlh,kcellh,cfounh)

!             CHECK FINDINGS FOR REMOTE NEIGHBOUR
              IF(cfounh == chtwig)THEN

!               EXTENDED NEIGHBOUR IS IN THE HALO

!               CELL ID FROM HALO INDIRECTION LIST
                kcelhh = lrcloc(kcellh)

!               REMOTE NEIGHBOUR IS LOCAL
!               ADD CELL TO STENCIL
                jcsten = jcsten + 1
                ncstmp(jcsten) = kcelhh

!               CONNECTIVITY
                IF(flconn)THEN
                  IF(iofset == 1)THEN
                    lxdoor(jface,iccell) = kcelhh
                    lscode(iccell) = lscode(iccell) + n2htoh*nsbase**(jface-1)
                  END IF
                END IF

              ELSE

!               EXTENDED NEIGHBOUR IS REMOTE

!               INCREMENT THE LOCAL REMOTE CELL COUNTER
                jlsten = jlsten + 1

!               STORE THE NEIGHBOUR M-CODE IN THE LOCAL REMOTE CELL LIST
                CALL mcstor(mctmp,nlcode,ntstmx,jlsten)

!               UPDATE THE FACE CODE
                nlcfac(jlsten) = jface*nsbase + n2htoh

              END IF
!             CHECK FINDINGS FOR REMOTE NEIGHBOUR

            ELSE

!             EXTENDED NEIGHBOUR NOT FOUND
              CONTINUE

            END IF
!           CHECK FINDINGS

          END DO
!         FIND ALL THE FACE-NEIGHBOUR h-CELLS

!         ---------------------------------------------------------------------

        ELSE IF(cfound == chparl)THEN

!         ---------------------------------------------------------------------

!         NEIGHBOUR IS REMOTE
!         -------------------

!         SEARCH THE HALO-SO-FAR OCTREE
          CALL ocfind(nhchld,chcode,noctmx,mcnxt,klevlh,kcellh,cfounh)

!         CHECK FINDINGS FOR REMOTE NEIGHBOUR
          IF(cfounh == chtwig)THEN

!           -------------------------------------------------------------------

!           REMOTE NEIGHBOUR IS LOCAL
!           -------------------------
!           CELL ID FROM HALO INDIRECTION LIST
            kcelhh = lrcloc(kcellh)

!           CHECK THE LEVEL
            IF(klevlh == jlevel)THEN

!             CLEAN FACE
!             ----------
!             ADD CELL TO STENCIL
              jcsten = jcsten + 1
              ncstmp(jcsten) = kcelhh

!             CONNECTIVITY
              IF(flconn)lxdoor(jface,iccell) = kcelhh

            ELSE IF(klevlh == jlevel-1)THEN

!             h-2h TRANSITION
!             ---------------
!             ADD CELL TO STENCIL
              jcsten = jcsten + 1
              ncstmp(jcsten) = kcelhh

!             CONNECTIVITY
              IF(flconn)THEN
                lxdoor(jface,iccell) = kcelhh
                CALL mcgocr(mcrun,mocthi)
                nh2hcf = nhto2h + mcqtbl(mocthi,jface)
                lscode(iccell) = lscode(iccell) + nh2hcf*nsbase**(jface-1)
              END IF

            ELSE

!             ERROR CONDITION - local remote neighbour cell not found
!             ---------------
              CALL erhand('stnlay',  &
                  'local remote neighbour cell not found.',4)

            END IF

!           -------------------------------------------------------------------

          ELSE IF(cfounh == chnrml)THEN

!           -------------------------------------------------------------------

!           REMOTE NEIGHBOUR NOT FOUND AT THIS LEVEL
!           ----------------------------------------
!           2h-h TRANSITION

!           FIND ALL THE FACE-NEIGHBOUR h-CELLS
            DO iofset = 1,nfsub

              CALL mccopy(mcnxt,mctmp)
              mocthi = mcftbl(iofset,jface)
              CALL mchire(mctmp,mocthi)

!             SEARCH THE HALO-SO-FAR OCTREE FOR THE EXTENDED NEIGHBOUR
              CALL ocfind(nhchld,chcode,noctmx,mctmp,klvlhx,kcelhx,cfxtnh)

!             CHECK FINDINGS
              IF(cfxtnh == chtwig)THEN

!               CELL ID FROM HALO INDIRECTION LIST
                kcelhh = lrcloc(kcelhx)

!               ADD CELL TO STENCIL
                jcsten = jcsten + 1
                ncstmp(jcsten) = kcelhh

!               CONNECTIVITY
                IF(flconn)THEN
                  IF(iofset == 1)THEN
                    lxdoor(jface,iccell) = kcelhh
                    lscode(iccell) = lscode(iccell) + n2htoh*nsbase**(jface-1)
                  END IF
                END IF

              ELSE

!               EXTENDED NEIGHBOUR IS REMOTE

!               INCREMENT THE LOCAL REMOTE CELL COUNTER
                jlsten = jlsten + 1

!               STORE THE NEIGHBOUR M-CODE IN THE LOCAL REMOTE CELL LIST
                CALL mcstor(mctmp,nlcode,ntstmx,jlsten)

!               UPDATE THE FACE CODE
                nlcfac(jlsten) = jface*nsbase + n2htoh

              END IF
!             CHECK FINDINGS

            END DO
!           FIND ALL THE FACE-NEIGHBOUR h-CELLS

!           -------------------------------------------------------------------

          ELSE

!           -------------------------------------------------------------------

!           NEIGHBOUR NOT FOUND IN THE HALO-SO-FAR
!           --------------------------------------

!           INCREMENT THE LOCAL REMOTE CELL COUNTER
            jlsten = jlsten + 1

!           STORE THE NEIGHBOUR M-CODE IN THE LOCAL REMOTE CELL LIST
            CALL mcstor(mcnxt,nlcode,ntstmx,jlsten)

!           UPDATE THE FACE CODE
            nlcfac(jlsten) = jface*nsbase

          END IF
!         CHECK FINDINGS ON REMOTE NEIGHBOUR

!         ---------------------------------------------------------------------

        ELSE

!         ---------------------------------------------------------------------

!         ERROR CONDITION - interior cell not found
!         ---------------
          CALL erhand('stnlay','interior cell not found.',4)

!         ---------------------------------------------------------------------

        END IF
!       CHECK FINDINGS ON NEIGHBOUR INSIDE THE DOMAIN

!       -----------------------------------------------------------------------

      END IF
!     CHECK THE STENCIL AUGMENTATION RULE

!     =========================================================================

    ELSE

!     =========================================================================

!     NEIGHBOUR IS OUTSIDE THE DOMAIN
!     -------------------------------
!     GET THE OUTER BC ATTRIBUTE
      iglobc = nglobc(jface)

!     CHECK THE OUTER BC ATTRIBUTE
      IF(iglobc == nsperi)THEN

!       SPECIAL CASE OF PERIODIC BC
!       ---------------------------
!       ASSEMBLE PERIODIC CELL M-CODE
!       USING MIN/MAX COORDINATES FOR EACH COMPONENT AT THIS LEVEL
        IF(flnixl)mpnxt(1) = mpmax(1,jlevel) + 1 +(mpnxt(1)-mpmin(1,jlevel))
        IF(flnixr)mpnxt(1) = mpmin(1,jlevel) - 1 +(mpnxt(1)-mpmax(1,jlevel))
        IF(flniyl)mpnxt(2) = mpmax(2,jlevel) + 1 +(mpnxt(2)-mpmin(2,jlevel))
        IF(flniyr)mpnxt(2) = mpmin(2,jlevel) - 1 +(mpnxt(2)-mpmax(2,jlevel))
        IF(flnizl)mpnxt(3) = mpmax(3,jlevel) + 1 +(mpnxt(3)-mpmin(3,jlevel))
        IF(flnizr)mpnxt(3) = mpmin(3,jlevel) - 1 +(mpnxt(3)-mpmax(3,jlevel))

!       CHECK THE STENCIL AUGMENTATION RULE
        flstad = .true.
        IF(flrloc(0))CALL stnsar(xyzcel,levcel,flrloc,mpnxt,jlevel,flstad)
        IF(flstad)THEN

!         ---------------------------------------------------------------------

!         AUGMENT THE STENCIL
!         -------------------

!         ASSEMBLE THE NEIGHBOUR M-CODE
          CALL mcxyzc(mcper,jlevel,mpnxt(1),mpnxt(2),mpnxt(3))

!         SEARCH FOR THE PERIODIC CELL
          CALL ocfind(nochld,cocode,noctmx,mcper,llevel,lcell,cfperi)

!         CHECK FINDINGS ON PERIODIC CELL
          IF(cfperi == chtwig)THEN

!           -------------------------------------------------------------------

!           PERIODIC CELL IS LOCAL
!           ----------------------
!           CHECK THE LEVEL
            IF(llevel == jlevel)THEN

!             CLEAN FACE
!             ----------
!             ADD CELL TO STENCIL
              jcsten = jcsten + 1
              ncstmp(jcsten) = lcell

!             CONNECTIVITY
              IF(flconn)lxdoor(jface,iccell) = lcell

            ELSE IF(llevel == jlevel-1)THEN

!             h-2h TRANSITION
!             ---------------
!             ADD CELL TO STENCIL
              jcsten = jcsten + 1
              ncstmp(jcsten) = lcell

!             CONNECTIVITY
              IF(flconn)THEN
                lxdoor(jface,iccell) = lcell
                CALL mcgocr(mcrun,mocthi)
                nh2hcf = nhto2h + mcqtbl(mocthi,jface)
                lscode(iccell) = lscode(iccell) + nh2hcf*nsbase**(jface-1)
              END IF

            ELSE

!             ERROR CONDITION - periodic local cell not found
!             ---------------
              CALL erhand('stnlay', 'periodic local cell not found.',4)

            END IF

!           -------------------------------------------------------------------

          ELSE IF(cfperi == chnrml)THEN

!           -------------------------------------------------------------------

!           PERIODIC CELL NOT FOUND AT THIS LEVEL
!           -------------------------------------
!           2h-h TRANSITION

!           FIND ALL THE FACE-NEIGHBOUR h-CELLS
            DO iofset = 1, nfsub

!             EXTEND M-CODE
              CALL mccopy(mcper,mctmp)
              mocthi = mcftbl(iofset,jface)
              CALL mchire(mctmp,mocthi)

!             SEARCH FOR THE EXTENDED NEIGHBOUR
              CALL ocfind(nochld,cocode,noctmx,mctmp,llevlx,lcellx,cfxtnd)

!             CHECK FINDINGS
              IF(cfxtnd == chtwig)THEN

!               EXTENDED NEIGHBOUR IS LOCAL
!               ADD CELL TO STENCIL
                jcsten = jcsten + 1
                ncstmp(jcsten) = lcellx

!               CONNECTIVITY
                IF(flconn)THEN
                  IF(iofset == 1)THEN
                    lxdoor(jface,iccell) = lcellx
                    lscode(iccell) = lscode(iccell) + n2htoh*nsbase**(jface-1)
                  END IF
                END IF

              ELSE IF(cfxtnd == chparl)THEN

!               EXTENDED NEIGHBOUR IS REMOTE

!               SEARCH THE HALO-SO-FAR OCTREE
                CALL ocfind(nhchld,chcode,noctmx,mctmp,llevlh,lcellh,cfounh)

!               CHECK FINDINGS FOR REMOTE NEIGHBOUR
                IF(cfounh == chtwig)THEN

!                 EXTENDED NEIGHBOUR IS IN THE HALO

!                 CELL ID FROM HALO INDIRECTION LIST
                  lcelhh = lrcloc(lcellh)

!                 REMOTE NEIGHBOUR IS LOCAL
!                 ADD CELL TO STENCIL
                  jcsten = jcsten + 1
                  ncstmp(jcsten) = lcelhh

!                 CONNECTIVITY
                  IF(flconn)THEN
                    IF(iofset == 1)THEN
                      lxdoor(jface,iccell) = lcelhh
                      lscode(iccell) = lscode(iccell)  &
                                     + n2htoh*nsbase**(jface-1)
                    END IF
                  END IF

                ELSE

!                 EXTENDED NEIGHBOUR IS REMOTE

!                 INCREMENT THE LOCAL REMOTE CELL COUNTER
                  jlsten = jlsten + 1

!                 STORE THE NEIGHBOUR M-CODE
!                 IN THE LOCAL REMOTE CELL LIST
                  CALL mcstor(mctmp,nlcode,ntstmx,jlsten)

!                 UPDATE THE FACE CODE
                  nlcfac(jlsten) = jface*nsbase + n2htoh

                END IF
!               CHECK FINDINGS FOR REMOTE NEIGHBOUR

              ELSE

!               EXTENDED NEIGHBOUR NOT FOUND
                CONTINUE

              END IF
!             CHECK FINDINGS

            END DO
!           FIND ALL THE FACE NEIGHBOUR h-CELLS

!           -------------------------------------------------------------------

          ELSE IF(cfperi == chparl)THEN

!           -------------------------------------------------------------------

!           PERIODIC CELL IS REMOTE
!           -----------------------

!           SEARCH THE HALO-SO-FAR OCTREE
            CALL ocfind(nhchld,chcode,noctmx,mcper,llevlh,lcellh,cfounh)

!           CHECK FINDINGS FOR REMOTE NEIGHBOUR
            IF(cfounh == chtwig)THEN

!             -----------------------------------------------------------------

!             CELL ID FROM HALO INDIRECTION LIST
              lcelhh = lrcloc(lcellh)

!             REMOTE NEIGHBOUR IS LOCAL
!             -------------------------
!             CHECK THE LEVEL
              IF(llevlh == jlevel)THEN

!               CLEAN FACE
!               ----------
!               ADD CELL TO STENCIL
                jcsten = jcsten + 1
                ncstmp(jcsten) = lcelhh

!               CONNECTIVITY
                IF(flconn)lxdoor(jface,iccell) = lcelhh

              ELSE IF(llevlh == jlevel-1)THEN

!               h-2h TRANSITION
!               ---------------
!               ADD CELL TO STENCIL
                jcsten = jcsten + 1
                ncstmp(jcsten) = lcelhh

!               CONNECTIVITY
                IF(flconn)THEN
                  lxdoor(jface,iccell) = lcelhh
                  CALL mcgocr(mcrun,mocthi)
                  nh2hcf = nhto2h + mcqtbl(mocthi,jface)
                  lscode(iccell) = lscode(iccell) + nh2hcf*nsbase**(jface-1)
                END IF

              ELSE

!               ERROR CONDITION - local remote neighbour cell not found
!               ---------------
                CALL erhand('stnlay',  &
                    'local remote neighbour cell not found.',4)

              END IF

!             -----------------------------------------------------------------

            ELSE IF(cfounh == chnrml)THEN

!             -----------------------------------------------------------------

!             REMOTE NEIGHBOUR NOT FOUND AT THIS LEVEL
!             ----------------------------------------
!             2h-h TRANSITION

!             FIND ALL THE FACE-NEIGHBOUR h-CELLS
              DO iofset = 1,nfsub

!               EXTEND M-CODE
                CALL mccopy(mcper,mctmp)
                mocthi = mcftbl(iofset,jface)
                CALL mchire(mctmp,mocthi)

!               SEARCH THE HALO-SO-FAR OCTREE
!               FOR THE EXTENDED NEIGHBOUR
                CALL ocfind(nhchld,chcode,noctmx,mctmp,llvlhx,lcelhx,cfxtnh)

!               CELL ID FROM HALO INDIRECTION LIST
                lcelhh = lrcloc(lcelhx)

!               CHECK FINDINGS
                IF(cfxtnh == chtwig)THEN

!                 ADD CELL TO STENCIL
                  jcsten = jcsten + 1
                  ncstmp(jcsten) = lcelhh

!                 CONNECTIVITY
                  IF(flconn)THEN
                    IF(iofset == 1)THEN
                      lxdoor(jface,iccell) = lcelhh
                      lscode(iccell) = lscode(iccell)  &
                                     + n2htoh*nsbase**(jface-1)
                    END IF
                  END IF

                ELSE

!                 EXTENDED NEIGHBOUR IS REMOTE

!                 INCREMENT THE LOCAL REMOTE CELL COUNTER
                  jlsten = jlsten + 1

!                 STORE THE NEIGHBOUR M-CODE IN THE LOCAL REMOTE CELL LIST
                  CALL mcstor(mctmp,nlcode,ntstmx,jlsten)

!                 UPDATE THE FACE CODE
                  nlcfac(jlsten) = jface*nsbase + n2htoh

                END IF
!               CHECK FINDINGS

              END DO
!             FIND ALL THE FACE-NEIGHBOUR h-CELLS

!             -----------------------------------------------------------------

            ELSE

!             -----------------------------------------------------------------

!             NEIGHBOUR NOT FOUND IN THE HALO-SO-FAR
!             --------------------------------------

!             INCREMENT THE LOCAL REMOTE CELL COUNTER
              jlsten = jlsten + 1

!             STORE THE NEIGHBOUR M-CODE IN THE LOCAL REMOTE CELL LIST
              CALL mcstor(mcper,nlcode,ntstmx,jlsten)

!             UPDATE THE FACE CODE
              nlcfac(jlsten) = jface*nsbase

            END IF
!           CHECK FINDINGS ON REMOTE NEIGHBOUR

!           -------------------------------------------------------------------

          ELSE

!           -------------------------------------------------------------------

!           ERROR CONDITION - periodic cell not found
!           ---------------
            CALL erhand('stnlay','periodic cell not found.',4)

!           -------------------------------------------------------------------

          END IF
!         CHECK FINDINGS ON NEIGHBOUR INSIDE THE DOMAIN

!         ---------------------------------------------------------------------

        END IF
!       CHECK THE STENCIL AUGMENTATION RULE

!       -----------------------------------------------------------------------

      ELSE

!       -----------------------------------------------------------------------

!       NON-PERIODIC BC
!       ---------------
!       CONNECTIVITY
!       FIRST LAYER ONLY
        IF(flconn)THEN

!         ALLOCATE A BC INDEX
          nbcval = nbcval + 1

!         SET THE NEIGHBOUR CELL ID
          lxdoor(jface,iccell) = nbcval

!         SET CELL FACE ATTRIBUTE
          lscode(iccell) = lscode(iccell) + iglobc*nsbase**(jface-1)

!         SET THE BC PHYSICAL COORDINATES
          halfsz = half*hcsize(jlevel)
          bcostn(1,nbcval) = (REAL(mploc(1))+REAL(mpnxt(1))+one)*halfsz
          bcostn(2,nbcval) = (REAL(mploc(2))+REAL(mpnxt(2))+one)*halfsz
          bcostn(3,nbcval) = (REAL(mploc(3))+REAL(mpnxt(3))+one)*halfsz

!         SET THE BC CELL
          lbccel(nbcval) = iccell

!         SET THE BC FACE
          lbcfac(nbcval) = jface

        END IF

      END IF
!     CHECK OUTER BC ATTRIBUTE

!     =========================================================================

    END IF
!   NEIGHBOUR CELL COORDINATE IN-OUT TEST

!   ===========================================================================

  END DO
! RUN THROUGH ALL FACES

! =============================================================================

END DO
! RUN THROUGH ALL CELLS IN PREVIOUS LAYER

! =============================================================================

! STENCIL CELL COUNTER
nsofar = jcsten

! STENCIL REMOTE CELL COUNTER
nlcell = jlsten

! =============================================================================


RETURN
END SUBROUTINE stnlay
