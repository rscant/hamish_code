PROGRAM hamish

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! HAMISH
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 01-APR-2008:  CREATED

! DESCRIPTION
! -----------
! THIS PROGRAM CARRIES OUT DIRECT NUMERICAL SIMULATION
! OF COMPRESSIBLE TURBULENT FLOW AND COMBUSTION
! USING ADAPTIVE METHODS IN TIME AND SPACE

! PROVISION IS MADE FOR MULTIPLE SPECIES MASS FRACTIONS
!                     VARIABLE TRANSPORT PROPERTIES
!                     MULTIPLE STEP CHEMISTRY

! REFERENCES
! ==========
! 1) Tu, T., Yu, H., Ramirez-Guzman, L., Bielak, J., Ghattas, O.,
!  Ma, K-L, O'Hallaron, D.R.: "From Mesh Generation to Scientific
!  Visualisation; An End-to-End Approach to Parallel Supercomputing"
!  Supercomputing 2006, Tampa.

! 2) Shu, C-W., Osher, S.: "Efficient Implementation of Essentially
!  Non-Oscillatory Shock Capturing Schemes", J. Comput. Phys. 77,
!  439-471, 1988.

! 3) Ivan, L., Groth, C.P.T.: "High-order solution-adaptive central
!  essentially non-oscillatory (CENO) method for viscous flows",
!  J. Comput. Phys. 257, 830-862, 2014.

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
! NONE


! BEGIN
! =====

! =============================================================================

! INITIALISATION
! ==============
! INITIALISE THE CODE
CALL starth

! INITIALISE THE DATA
CALL indata

! RECORD INITIAL CONDITIONS
CALL output

! =============================================================================

! TIME STEP LOOP
! ==============
CALL steppr

! =============================================================================

! TERMINATION
! ===========
CALL finish

! =============================================================================


STOP
END PROGRAM hamish
