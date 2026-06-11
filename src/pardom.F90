SUBROUTINE pardom

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-24  Time: 16:28:42

! *****************************************************************************

! PARDOM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-JUN-2008:  CREATED
! 21-OCT-2020:  RSC M-CODE LOAD BALANCING ON-THE-FLY
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 23-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 07-OCT-2024:  RSC TRAP FOR TOO MANY CELLS REQUIRED
! 12-DEC-2024:  RSC ADD INITIAL DYNAMIC ALLOCATION OF OCTREE
! 08-OCT-2025:  RSC RECIPROCAL UPPER BOUNDS OF GLOBAL COMPUTATIONAL DOMAIN

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CARRIES OUT INITIAL PARALLEL DOMAIN DECOMPOSITION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! RSC RECIPROCAL UPPER BOUNDS OF GLOBAL COMPUTATIONAL DOMAIN
DOUBLE PRECISION :: celtol,pwrtol,partol,gdltol
PARAMETER(celtol = 1.0D-10, pwrtol = 1.0D-5, partol = 1.0D-6, gdltol = 1.0D-10)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: hcinit,rycell,rzcell,rlevel
DOUBLE PRECISION :: xloc,yloc,zloc
DOUBLE PRECISION :: xlim,ylim,zlim
DOUBLE PRECISION :: cpploc,cclowr,ccuppr
INTEGER(KIND=int64) :: nmcpar(nsizmx)
INTEGER(KIND=int64) :: mcrun
INTEGER :: mx,my,mz
INTEGER :: nxcell,nycell,nzcell,nxyzmx
INTEGER :: iclowr,icuppr
INTEGER :: incnew,incode,jncode,incpar,nncpar,ichild
INTEGER :: ilevel,mlevel,mextra
CHARACTER (LEN=1) :: chattr
LOGICAL :: flxout,flyout,flzout,flpart


! BEGIN
! =====

! =============================================================================

! MAX LEVEL IN OCTREE
! -------------------
nlevl = nlevrq

! =============================================================================

! NUMBER OF DIMENSIONS
! --------------------
ndims = ndimax
IF(zgdlen < celtol)THEN
  ndims = 2
  IF(ygdlen < celtol)THEN
    ndims = 1
  END IF
END IF
nofsp1 = 2**ndims
nofset = nofsp1 - 1
drefav = one/REAL(nofsp1)

! =============================================================================

! NUMBER OF COMPONENTS AND FACES
! ------------------------------
ncomp = ncmpmx
nface = nfacmx

! =============================================================================

! NUMBER OF SUB-FACES
! -------------------
nfsub = 2**(ndims-1)

! =============================================================================

! INITIAL MESH
! ------------
! INITIAL MESH SPACING
hcinit = xgdlen/REAL(nxgreq)
nxcell = nxgreq

! NUMBER OF CELLS IN Y AND Z DIRECTIONS
rycell = ygdlen/hcinit
nycell = nint(rycell)
IF(ABS(rycell-REAL(nycell)) > celtol)nycell = 1 + INT(rycell)
rzcell = zgdlen/hcinit
nzcell = nint(rzcell)
IF(ABS(rzcell-REAL(nzcell)) > celtol)nzcell = 1 + INT(rzcell)

! MAX NO OF CELLS IN ANY DIRECTION
nxyzmx = MAX(nxcell,nycell,nzcell)

! FIND THE NEXT HIGHEST INTEGER THAT IS A POWER OF TWO
! EQUAL TO THE LEVEL OF THE INITIAL MESH
rlevel = LOG(REAL(nxyzmx))/rlntwo
ilevel = nint(rlevel)
IF(ABS(rlevel-REAL(ilevel)) > pwrtol)ilevel = 1 + INT(rlevel)
rlevel = REAL(ilevel)
nlvhwm = ilevel

! SET THE BASE LEVEL
nblevl = MIN(nlvhwm,nlevbq)

! COMPUTE THE CELL SIZE AT EACH LEVEL
hcsize(0) = hcinit*EXP(rlevel*rlntwo)
ovsize(0) = one/hcsize(0)
DO ilevel = 1,nlevl
  hcsize(ilevel) = half*hcsize(ilevel-1)
  ovsize(ilevel) = one/hcsize(ilevel)
END DO

! PHYSICAL BOUNDS OF GLOBAL COMPUTATIONAL DOMAIN
xgphyl = zero
xgphyr = REAL(nxcell)*hcinit
ygphyl = zero
ygphyr = REAL(nycell)*hcinit
zgphyl = zero
zgphyr = REAL(nzcell)*hcinit

! RECIPROCAL UPPER BOUNDS OF GLOBAL COMPUTATIONAL DOMAIN
ovxphr = one/xgphyr
ovyphr = one/(ygphyr + gdltol)
ovzphr = one/(zgphyr + gdltol)

! MIN AND MAX CELL NUMBERS IN EACH DIRECTION
DO ilevel = 1,nlevl
  mpmin(1,ilevel) = 0
  mpmax(1,ilevel) = nint(xgphyr*ovsize(ilevel)) - 1
  mpmax(1,ilevel) = MAX(mpmax(1,ilevel),0)
  mpmin(2,ilevel) = 0
  mpmax(2,ilevel) = nint(ygphyr*ovsize(ilevel)) - 1
  mpmax(2,ilevel) = MAX(mpmax(2,ilevel),0)
  mpmin(3,ilevel) = 0
  mpmax(3,ilevel) = nint(zgphyr*ovsize(ilevel)) - 1
  mpmax(3,ilevel) = MAX(mpmax(3,ilevel),0)
END DO

! CHECK DIVISIBILITY
iclowr = nblevl
IF(ndims == 1)THEN
  DO ilevel = iclowr,nlvhwm-1
    xlim = xgphyr - REAL(mpmax(1,ilevel)+1)*hcsize(ilevel)
    IF(ABS(xlim) > celtol)nblevl = nblevl + 1
  END DO
END IF
IF(ndims == 2)THEN
  DO ilevel = iclowr,nlvhwm-1
    xlim = xgphyr - REAL(mpmax(1,ilevel)+1)*hcsize(ilevel)
    ylim = ygphyr - REAL(mpmax(2,ilevel)+1)*hcsize(ilevel)
    IF((ABS(xlim) > celtol) .OR.(ABS(ylim) > celtol))nblevl = nblevl + 1
  END DO
END IF
IF(ndims == 3)THEN
  DO ilevel = iclowr,nlvhwm-1
    xlim = xgphyr - REAL(mpmax(1,ilevel)+1)*hcsize(ilevel)
    ylim = ygphyr - REAL(mpmax(2,ilevel)+1)*hcsize(ilevel)
    zlim = zgphyr - REAL(mpmax(3,ilevel)+1)*hcsize(ilevel)
    IF((ABS(xlim) > celtol) .OR.(ABS(ylim) > celtol)  &
        .OR.(ABS(zlim) > celtol))nblevl = nblevl + 1
  END DO
END IF

! =============================================================================

! INITIAL DYNAMIC ALLOCATION OF OCTREE
! ------------------------------------
! RSC 12-DEC-2024
noctmx = 1 + INT(nsizmx/nofset)
CALL dmnoct

! =============================================================================

! INITIALISE M-CODE MANIPULATION
! ------------------------------
CALL mcinit

! =============================================================================

! INITIAL OCTREE
! --------------
! PLANT A LOCAL COPY OF THE OCTREE ON EACH PROCESSOR
CALL ocinit(nocpar,nochld,cocode,noctmx,nochwm)

! =============================================================================

! CREATE INITIAL M-CODE
! ---------------------
! M-CODE IS ZERO AT LEVEL ZERO
CALL mccnew(mcrun)
nncode = 1

! STORE IN MAIN M-CODE ARRAY
CALL mcstor(mcrun,nmcode,nsizmx,nncode)

! =============================================================================

! GROW THE LOCAL OCTREE
! ---------------------
flpart = .false.

! ACTION AT EACH LEVEL
DO ilevel = 1, nblevl

! =============================================================================

! ROLL OVER CURRENT M-CODE ARRAY INTO THE PARENT ARRAY
  CALL mcmtor(nmcode,nsizmx,nmcpar,nsizmx,1,nncode)
  nncpar = nncode

! =============================================================================

! IN/OUT STEP
! -----------

! INITIALISE CHILD M-CODE COUNTER
  incode = 0

! RUN THROUGH ALL PARENT M-CODES AT THIS LEVEL ON THIS PROCESSOR
  DO incpar = 1, nncpar

!   EXTRACT THE NEXT PARENT M-CODE
    CALL mcrtrv(mcrun,nmcpar,nsizmx,incpar)

!   SET THE CHILD COUNTER
    ichild = 0

!   EXTEND THE PARENT M-CODE
    CALL mchire(mcrun,ichild)

!   RUN THROUGH NEW CHILD M-CODES
    DO

!     SET UP THE IN/OUT TEST
      CALL mccxyz(mcrun,ilevel,mx,my,mz)
      xloc = REAL(mx)*hcsize(ilevel)
      yloc = REAL(my)*hcsize(ilevel)
      zloc = REAL(mz)*hcsize(ilevel)
      xlim = MAX(xgphyr,hcsize(ilevel))
      ylim = MAX(ygphyr,hcsize(ilevel))
      zlim = MAX(zgphyr,hcsize(ilevel))
      flxout = (xloc > xlim-celtol)
      flyout = (yloc > ylim-celtol)
      flzout = (zloc > zlim-celtol)

      IF(flxout.OR.flyout.OR.flzout)THEN

!       CELL IS OUT - SET ATTRIBUTE
        chattr = choutc
        CALL ocsatt(nochld,cocode,noctmx,mcrun,chattr)

      ELSE

!       CELL IS IN - RECORD THE M-CODE
        incode = incode + 1
        CALL mcstor(mcrun,nmcode,nsizmx,incode)

      END IF

!     CHECK CHILD COUNTER
      IF(ichild >= 7)EXIT

!     INCREMENT M-CODE AND REPEAT
      CALL mcincl(mcrun,ilevel)
      ichild = ichild + 1

    END DO
 !  END OF RUN THROUGH NEW CHILD M-CODES

  END DO
! RUN THROUGH ALL PARENT M-CODES
  nncode = incode

! =============================================================================

! PARTITION STEP
! --------------

  IF(flpart)THEN

!   ALREADY PARTITIONED: DO LOAD-BALANCING ON M-CODES ONLY
    CALL parbin

!   REBUILD THE PARTITION INTERVAL TABLE
    CALL mcrtrv(mcrun,nmcode,nsizmx,nncode)
    CALL ptable(mcrun)

!   REBUILD THE LOCAL OCTREE
    CALL retree

  ELSE

!   NOT PARTITIONED: CHECK NUMBERS OF M-CODES WRT PROCESSORS
    IF(nncode >= nproc)THEN

!     PARTITION REQUIRED
!     DECIDE UPPER+LOWER M-CODES PER PROCESSOR
      cpploc = REAL(nncode)/REAL(nproc)
!     ALWAYS ROUND UP LOWER LIMIT
      cclowr = REAL(iproc)*cpploc
      iclowr = nint(cclowr)
      IF(ABS(cclowr-REAL(iclowr)) > partol)THEN
        iclowr = 1 + INT(cclowr)
      ELSE
        iclowr = 1 + iclowr
      END IF
!     ROUND DOWN UPPER LIMIT UNLESS IT IS ALREADY AN INTEGER
      ccuppr = REAL(iproc+1)*cpploc
      icuppr = nint(ccuppr)
      IF(ABS(ccuppr-REAL(icuppr)) > partol)icuppr = INT(ccuppr)
!     HIGHEST PROCESSOR
      IF(iproc == nprm1)icuppr = nncode

!     RUN THROUGH THE PRE-STORED M-CODES

!     REMOTE: FETCH THE M-CODE AND SET ATTRIBUTE
      chattr = chparl
      DO incode = 1,iclowr-1
        CALL mcrtrv(mcrun,nmcode,nsizmx,incode)
        CALL ocsatt(nochld,cocode,noctmx,mcrun,chattr)
      END DO
      DO incode = icuppr+1,nncode
        CALL mcrtrv(mcrun,nmcode,nsizmx,incode)
        CALL ocsatt(nochld,cocode,noctmx,mcrun,chattr)
      END DO

!     SAVE REMAINING M-CODES
      incnew = 0
      DO incode = iclowr,icuppr
        incnew = incnew + 1
        CALL mcscpy(nmcode,nsizmx,incode,incnew)
      END DO
      nncode = incnew

!     BUILD THE PARTITION INTERVAL TABLE
      CALL mcrtrv(mcrun,nmcode,nsizmx,nncode)
      CALL ptable(mcrun)

!     RESET PARTITION FLAG
      flpart = .true.

    END IF

  END IF

! =============================================================================

! GROWTH STEP
! -----------

! CHECK FOR FINAL PASS
  IF(ilevel < nblevl)THEN

!   NOT FINAL PASS: MAKE A NEW OCTREE LEVEL

!   SET DEFAULT ATTRIBUTES
    chattr = chunst

!   RSC 07-OCT-2024 TRAP FOR TOO MANY CELLS REQUIRED
    IF(nncode*8 >= nsizmx)CALL erhand('pardom','Too many cells required.',4)

!   RUN THROUGH ALL SURVIVING CHILDREN
    DO incode = 1,nncode

!     FETCH THE M-CODE
      CALL mcrtrv(mcrun,nmcode,nsizmx,incode)

!     MAKE A NEW OCTANT
      CALL octadd(nocpar,nochld,cocode,noctmx,nochwm,mcrun,chattr)

    END DO

  ELSE

!   FINAL PASS: MAKE CELLS

!   RUN THROUGH ALL SURVIVING CHILDREN
    DO incode = 1,nncode

!     FETCH THE M-CODE
      CALL mcrtrv(mcrun,nmcode,nsizmx,incode)

!     MAKE A NEW CELL
      CALL ocleaf(nochld,cocode,noctmx,mcrun,incode,chattr)

    END DO
!   RUN THROUGH ALL SURVIVING CHILDREN
    ncell = nncode

  END IF
! CHECK FOR FINAL PASS

END DO
! END OF ACTION AT EACH LEVEL

! =============================================================================

! INITIAL GLOBAL REFINEMENT STEP
IF(nlvhwm > nblevl)THEN

! LOOP OVER LEVELS
  DO ilevel = nblevl,nlvhwm-1

!   SUBDIVIDE EVERY CELL
    jncode = nncode
    DO incode = 1, nncode

!     RETRIEVE THE M-CODE
      CALL mcrtrv(mcrun,nmcode,nsizmx,incode)

!     INCREMENT THE LEVEL
      mextra = 0
      CALL mchire(mcrun,mextra)
      CALL mcglvl(mcrun,mlevel)

!     STORE THE UPDATED BASE M-CODE
      CALL mcstor(mcrun,nmcode,nsizmx,incode)

!     MAKE THE NEW CELLS
      DO ichild = 1, nofset
        jncode = jncode + 1
        CALL mcincr(mcrun)
        CALL mcstor(mcrun,nmcode,nsizmx,jncode)
      END DO

    END DO
!   SUBDIVIDE EVERY CELL
    nncode = jncode
    ncell = nncode

!   SORT THE M-CODES
    CALL sortmc(nmcode,nsizmx,nncode)

!   RSC 21-OCT-2020 M-CODE LOAD BALANCING ON-THE-FLY
    CALL parbin
    ncell = nncode

!   UPDATE THE PARTITION INTERVAL TABLE
    CALL mcrtrv(mcrun,nmcode,nsizmx,nncode)
    CALL ptable(mcrun)

!   REBUILD THE OCTREE
    CALL retree
    CALL releaf

  END DO
! LOOP OVER LEVELS

END IF
! INITIAL REFINEMENT STEP

! =============================================================================

! COMPUTE THE CELL CENTRE COORDINATES
! AND STORE THE LEVEL
DO incode = 1, nncode

  CALL mcrtrv(mcrun,nmcode,nsizmx,incode)
  CALL mcglvl(mcrun,ilevel)
  CALL mccxyz(mcrun,ilevel,mx,my,mz)

END DO

! =============================================================================


RETURN
END SUBROUTINE pardom
