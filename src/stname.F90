SUBROUTINE stname(iccell,stnstr)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNAME
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 14-OCT-2019:  CREATED
! 31-OCT-2020:  RSC REVISED STORAGE FOR STENCILS
! 30-NOV-2022:  RSC UPDATED STENCIL CONSTRUCTION
! 11-JUL-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! NAMES EACH STENCIL
! USING THE POSITION OF THE CENTRAL CELL IN THE DOMAIN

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
! 
! =============================================================================

! GLOBAL DATA
! -----------
! input only
! nmcode : list of M-codes for every cell 

! =============================================================================

! ARGUMENTS
! ---------
! iccell : the central cell ID
! stnstr : string containing the name of the stencil type

! =============================================================================


! PARAMETERS
! ==========
INTEGER, PARAMETER :: nofmax = 3


! ARGUMENTS
! =========
INTEGER, INTENT(IN)            :: iccell
CHARACTER (LEN=*), INTENT(OUT) :: stnstr


! LOCAL DATA
! ==========
INTEGER(KIND=int64) :: mcrun
INTEGER :: mploc(ncmpmx)
INTEGER :: mphalf(ncmpmx)
INTEGER :: ncface(ncmpmx)
INTEGER :: mofset(ncmpmx)
INTEGER :: jlevel,jcomp,jofset,ncfset,nstype
INTEGER :: jcfac1,jcfac2,jtotal
CHARACTER (LEN=14) :: strstc
CHARACTER (LEN=11) :: strste
CHARACTER (LEN=10) :: strstf
CHARACTER (LEN=9) :: strse1
CHARACTER (LEN=6) :: strty6,stroff
CHARACTER (LEN=4) :: strdnt,strty4
CHARACTER (LEN=3) :: strtm3
CHARACTER (LEN=2) :: strtm2
CHARACTER (LEN=1) :: strspc,strtmp
CHARACTER (LEN=1) :: stface(2,3)
CHARACTER (LEN=1) :: strfac(3)


! BEGIN
! =====

! =============================================================================

ncfset = 2

strdnt = '    '
strspc = ' '
stroff = 'offset'
stface(1,1) = 'W'
stface(2,1) = 'E'
stface(1,2) = 'S'
stface(2,2) = 'N'
stface(1,3) = 'D'
stface(2,3) = 'U'

! =============================================================================

CALL mcrtrv(mcrun,nmcode,nsizmx,iccell)
CALL mcglvl(mcrun,jlevel)
CALL mccxyz(mcrun,jlevel,mploc(1),mploc(2),mploc(3))

mphalf(1) = (1+mpmax(1,jlevel))/2
mphalf(2) = (1+mpmax(2,jlevel))/2
mphalf(3) = (1+mpmax(3,jlevel))/2

! =============================================================================

! GATHER THE INFORMATION
DO jcomp = 1, ncomp
  IF(mploc(jcomp) <= mphalf(jcomp))THEN
    strfac(jcomp) = stface(1,jcomp)
    mofset(jcomp) = mploc(jcomp) - mpmin(jcomp,jlevel)
  ELSE
    strfac(jcomp) = stface(2,jcomp)
    mofset(jcomp) = mpmax(jcomp,jlevel) - mploc(jcomp)
  END IF
END DO

! =============================================================================

! CATEGORISE
DO jcomp = 1, ncomp
  ncface(jcomp) = 0
END DO
jtotal = 0
DO jofset = 0, ncfset
  DO jcomp = 1, ncomp
    IF(mofset(jcomp) == jofset)THEN
      jtotal = jtotal + 1
      ncface(jtotal) = jcomp
    END IF
  END DO
END DO
nstype = jtotal

! =============================================================================

! BUILD THE STRING
IF(nstype == 0)THEN
  strty6 = 'normal'
  stnstr = strdnt//strty6
END IF

! -----------------------------------------------------------------------------

IF(nstype == 1)THEN
  strty4 = 'face'
  jcfac1 = ncface(1)
  strstf = strdnt//strty4//strspc//strfac(jcfac1)
  jofset = mofset(jcfac1)
  IF(jofset > 0)THEN
    WRITE(strtmp,'(I1)')jofset
    stnstr = strstf//strspc//stroff//strspc//strtmp
  ELSE
    stnstr = strstf
  END IF
END IF

! -----------------------------------------------------------------------------

IF(nstype == 2)THEN
  strty4 = 'edge'
  jcfac1 = ncface(1)
  jcfac2 = ncface(2)
  IF(jcfac1 > jcfac2)THEN
    jtotal = jcfac1
    jcfac1 = jcfac2
    jcfac2 = jtotal
  END IF
  strtm2 = strfac(jcfac1)//strfac(jcfac2)
  strste = strdnt//strty4//strspc//strtm2
  IF((mofset(jcfac1) > 0).OR.(mofset(jcfac2) > 0))THEN
    jofset = mofset(jcfac1)
    WRITE(strtmp,'(I1)')jofset
    strse1 = strspc//stroff//strspc//strtmp
    jofset = mofset(jcfac2)
    WRITE(strtmp,'(I1)')jofset
    stnstr = strste//strse1//strtmp
  ELSE
    stnstr = strste
  END IF
END IF

! -----------------------------------------------------------------------------

IF(nstype == 3)THEN
  strty6 = 'corner'
  strtm3 = strfac(1)//strfac(2)//strfac(3)
  strstc = strdnt//strty6//strspc//strtm3
  IF((mofset(1) > 0) .OR.(mofset(2) > 0)  &
        .OR.(mofset(3) > 0))THEN
    WRITE(strtm3,'(3I1)')mofset(1),mofset(2),mofset(3)
    stnstr = strstc//strspc//stroff//strspc//strtm3
  ELSE
    stnstr = strstc
  END IF
END IF

! -----------------------------------------------------------------------------

IF(nstype >= 4)THEN
  strty6 = 'error '
  stnstr = strdnt//strty6
END IF

! =============================================================================


RETURN
END SUBROUTINE stname
