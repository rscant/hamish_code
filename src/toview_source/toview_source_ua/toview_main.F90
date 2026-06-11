PROGRAM toview
  USE toview_common
  IMPLICIT NONE

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! TOVIEW
! ======

! AUTHOR
! ------
! R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 02-MAY-2010:  CREATED
! 29-APR-2014:  RSC MULTIDIMENSIONAL DOMAIN
! 30-AUG-2021:  RSC REMOVE REDUNDANT M-CODES
! 27-DEC-2025:  UA  CONVERTED TO MODULAR FORM
! 29-DEC-2025:  UA  ADDED CELL CONNECTIVITY
! 30-DEC-2025:  UA  FIXED THE VTU AND PVTU OUTPUT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POSTPROCESSES THE RESULTS
! FOR INPUT TO PARAVIEW

! FILES: RESULTS INPUT FILES     - UNIT NCRESO - NAMES FNRESO - UNFORMATTED
!        PARAVIEW OUTPUT FILES   - UNIT NCVIEW - NAMES FNVIEW - FORMATTED
!        PARAVIEW PARALLEL FILE  - UNIT NCVIEW - NAMES FNPVUE - FORMATTED
!        CONTROL FILE (OPTIONAL) - UNIT NCCONT - NAME  FNCONT - FORMATTED

! *****************************************************************************
  CALL toview_read_control
  iproc = 0
  DO 
    CALL toview_read
    CALL build_vertex_connectivity
    CALL toview_write
    IF (iproc >= nrproc-1) EXIT  
    iproc = iproc + 1
  END DO
END PROGRAM toview
