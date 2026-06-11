MODULE com_diffin
        
! DIFFIN-----------------------------------------------------------------------

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! PARAMETERS
! ==========
INTEGER :: nspcmx
PARAMETER(nspcmx = 100)

INTEGER :: ndcfmx,nvcfmx,nccfmx
PARAMETER(ndcfmx = 4, nvcfmx = 4, nccfmx = 4)

! MOLECULAR TRANSPORT DATA
! ========================
DOUBLE PRECISION :: diffco(ndcfmx,nspcmx,nspcmx)
DOUBLE PRECISION :: tdrcco(ndcfmx,nspcmx,nspcmx)
DOUBLE PRECISION :: viscco(nvcfmx,nspcmx)
DOUBLE PRECISION :: condco(nccfmx,nspcmx)
DOUBLE PRECISION :: prefgb,trefgb

INTEGER :: lensym(nspcmx)
INTEGER :: nspec
INTEGER :: ncodif,ncotdr,ncovis,ncocon

CHARACTER (LEN=16) :: spcsym(nspcmx)

! DIFFIN-----------------------------------------------------------------------

END MODULE com_diffin

