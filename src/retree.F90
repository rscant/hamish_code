SUBROUTINE retree

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! RETREE
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 31-AUG-2008:  CREATED
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 23-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REBUILDS THE LOCAL OCTREE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun,mcloc
INTEGER :: incode,moctnt
INTEGER :: nfound,nflevl,nrlevl
CHARACTER (LEN=1) :: cfattr,cratto,crattp,crattu


! BEGIN
! =====

! =============================================================================

! SET REQUIRED ATTRIBUTES
cratto = choutc
crattp = chparl
crattu = chunst

! =============================================================================

! REINITIALISE THE OCTREE
CALL ocrein(nocpar,nochld,cocode,noctmx,nochwm)

! =============================================================================

! LOW END
! -------
IF(iproc > 0)THEN

! LOWEST ALLOWABLE M-CODE ON THIS PROCESSOR
  CALL mcrtbl(mcloc,ntable,npromx,iproc-1)
  CALL mcincr(mcloc)
  CALL mcglvl(mcloc,nrlevl)

  DO

!   SEARCH FOR THIS M-CODE IN THE OCTREE
    CALL ocfind(nochld,cocode,noctmx,mcloc,nflevl,nfound,cfattr)

    IF(nflevl >= nrlevl)EXIT

!   M-CODE NOT FOUND - ADD A NEW LEVEL TO THE OCTREE AND TRY AGAIN
    CALL octadl(nocpar,nochld,cocode,noctmx,nochwm,mcloc,nflevl,cratto)

  END DO

! M-CODE FOUND - SET ATTRIBUTE AND MOVE ON
  CALL ocsatt(nochld,cocode,noctmx,mcloc,cratto)

END IF

! =============================================================================

! RUN THROUGH ALL M-CODES ON THIS PROCESSOR
DO incode = 1,nncode

! FETCH THE M-CODE
  CALL mcrtrv(mcrun,nmcode,nsizmx,incode)

! FIND THE REQUIRED LEVEL
  CALL mcglvl(mcrun,nrlevl)

  DO

!   SEARCH FOR THIS M-CODE IN THE OCTREE
    CALL ocfind(nochld,cocode,noctmx,mcrun,nflevl,nfound,cfattr)

    IF(nflevl >= nrlevl)EXIT

!   M-CODE NOT FOUND - ADD A NEW LEVEL TO THE OCTREE AND TRY AGAIN
    CALL octadl(nocpar,nochld,cocode,noctmx,nochwm,mcrun,nflevl,cratto)

  END DO

! M-CODE FOUND - SET ATTRIBUTE AND MOVE ON
  CALL ocsatt(nochld,cocode,noctmx,mcrun,crattu)

END DO

! =============================================================================

! SET ATTRIBUTES FOR REMOTE BRANCHES
! ----------------------------------

! LOW END
! -------
IF(iproc > 0)THEN

! LOWEST M-CODE ON THIS PROCESSOR
  CALL mcrtbl(mcrun,ntable,npromx,iproc-1)
  CALL mcincr(mcrun)
  CALL mcglvl(mcrun,nrlevl)

  DO WHILE (nrlevl > 0)

!   SEARCH FOR THIS M-CODE IN THE OCTREE
    CALL ocfind(nochld,cocode,noctmx,mcrun,nflevl,nfound,cfattr)

!   CHECK LEVEL AS FOUND
    IF(nflevl == nrlevl)THEN

!     OCTANT CONTAINING THE LOWEST M-CODE IS FOUND

!     EXTRACT HIGHEST OCTANT VALUE FROM M-CODE
      CALL mcgoct(mcrun,nrlevl,moctnt)

!     MAKE A LOCAL COPY OF THE M-CODE
      CALL mccopy(mcrun,mcloc)

!     SET ATTRIBUTES WITHIN THE OCTANT
      DO WHILE (moctnt > 0)

!       DECREMENT OCTANT AND M-CODE
        moctnt = moctnt - 1
        CALL mcdecr(mcloc)

!       SET ATTRIBUTE TO REMOTE
        CALL ocsatt(nochld,cocode,noctmx,mcloc,crattp)

      END DO
!     END OF SET ATTRIBUTES WITHIN THE OCTANT

    END IF
!   END OF CHECK LEVEL AS FOUND

    nrlevl = nrlevl - 1
    CALL mcplvl(mcrun,nrlevl)

  END DO

END IF
! LOW END

! -----------------------------------------------------------------------------

! HIGH END
! --------
IF(iproc < nprm1)THEN

! HIGHEST M-CODE ON THIS PROCESSOR
  CALL mcrtbl(mcrun,ntable,npromx,iproc)
  CALL mcglvl(mcrun,nrlevl)

  DO WHILE (nrlevl > 0)

!   SEARCH FOR THIS M-CODE IN THE OCTREE
    CALL ocfind(nochld,cocode,noctmx,mcrun,nflevl,nfound,cfattr)

!   CHECK LEVEL AS FOUND
    IF(nflevl == nrlevl)THEN

!     OCTANT CONTAINING THE HIGHEST M-CODE IS FOUND

!     REMOTE M-CODE FOUND - EXTRACT HIGHEST OCTANT VALUE
      CALL mcgoct(mcrun,nrlevl,moctnt)

!     MAKE A LOCAL COPY OF THE M-CODE
      CALL mccopy(mcrun,mcloc)

!     SET ATTRIBUTES WITHIN THE OCTANT
      DO WHILE (moctnt < 7)

!       INCREMENT OCTANT AND M-CODE
        moctnt = moctnt + 1
        CALL mcincr(mcloc)

!       SET ATTRIBUTE TO REMOTE
        CALL ocsatt(nochld,cocode,noctmx,mcloc,crattp)

      END DO
!     END OF SET ATTRIBUTES WITHIN THE OCTANT

      nrlevl = nrlevl - 1
      CALL mcplvl(mcrun,nrlevl)

    ELSE
            
!     ERROR CONDITION
      CALL erhand('RETREE','remote cell code not found.',4)

    END IF
!   END OF CHECK LEVEL AS FOUND

  END DO

END IF
! HIGH END

! -----------------------------------------------------------------------------

! HIGHEST END
! -----------
IF(iproc < nprm1)THEN

! HIGHEST M-CODE ON ANY PROCESSOR
  CALL mcrtbl(mcrun,ntable,npromx,nprm1)
  CALL mcglvl(mcrun,nrlevl)

  DO WHILE (nrlevl > 0)

!   SEARCH FOR THIS M-CODE IN THE OCTREE
    CALL ocfind(nochld,cocode,noctmx,mcrun,nflevl,nfound,cfattr)

!   CHECK LEVEL AS FOUND
    IF(nflevl == nrlevl)THEN

!     REMOTE M-CODE FOUND - EXTRACT HIGHEST OCTANT VALUE
      CALL mcgoct(mcrun,nrlevl,moctnt)

!     MAKE A LOCAL COPY OF THE M-CODE
      CALL mccopy(mcrun,mcloc)

!     SET ATTRIBUTES WITHIN THE OCTANT
      DO WHILE (moctnt < 7)

!       INCREMENT OCTANT AND M-CODE
        moctnt = moctnt + 1
        CALL mcincr(mcloc)

!       SET ATTRIBUTE TO OUT
        CALL ocsatt(nochld,cocode,noctmx,mcloc,cratto)

      END DO
!     END OF SET ATTRIBUTES WITHIN THE OCTANT

    END IF
!   END OF CHECK LEVEL AS FOUND

    nrlevl = nrlevl - 1
    CALL mcplvl(mcrun,nrlevl)

  END DO

END IF
! HIGHEST END

! =============================================================================


RETURN
END SUBROUTINE retree
