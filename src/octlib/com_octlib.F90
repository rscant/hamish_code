MODULE com_octlib
        
use data_types

! OCTREE-----------------------------------------------------------------------

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! OCTREE OCTANT ATTRIBUTE CODES
CHARACTER (LEN=1) :: chunst,chnrml,choutc,chparl,chtwig,cheror
PARAMETER(chunst = 'U', chnrml = 'N', choutc = 'O',  &
          chparl = 'P', chtwig = 'T', cheror = 'E')

! MAX SIZE OF CELL INDEX CODES
INTEGER :: niocmx
PARAMETER(niocmx = 20)

! OCTREE-----------------------------------------------------------------------

END MODULE com_octlib

