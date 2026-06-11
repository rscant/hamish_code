SUBROUTINE elinit

! *****************************************************************************

! ELINIT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED

! DESCRIPTION
! -----------
! INITIALISES THE LIST OF STORED ELEMENTS

! *****************************************************************************


! GLOBAL DATA
! ===========
use com_ppchkn


! PARAMETER
INTEGER :: nelrmx
PARAMETER(nelrmx = 102)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: elmraw(nelrmx)
INTEGER :: jelem,nelraw
CHARACTER*2 elsraw(nelrmx)


! BEGIN
! =====
nelraw = 102

! ELEMENT SYMBOLS
elsraw(1)   = 'H'
elsraw(2)   = 'HE'
elsraw(3)   = 'LI'
elsraw(4)   = 'BE'
elsraw(5)   = 'B'
elsraw(6)   = 'C'
elsraw(7)   = 'N'
elsraw(8)   = 'O'
elsraw(9)   = 'F'
elsraw(10)  = 'NE'
elsraw(11)  = 'NA'
elsraw(12)  = 'MG'
elsraw(13)  = 'AL'
elsraw(14)  = 'SI'
elsraw(15)  = 'P'
elsraw(16)  = 'S'
elsraw(17)  = 'CL'
elsraw(18)  = 'AR'
elsraw(19)  = 'K'
elsraw(20)  = 'CA'
elsraw(21)  = 'SC'
elsraw(22)  = 'TL'
elsraw(23)  = 'V'
elsraw(24)  = 'CR'
elsraw(25)  = 'MN'
elsraw(26)  = 'FE'
elsraw(27)  = 'CO'
elsraw(28)  = 'NI'
elsraw(29)  = 'CU'
elsraw(30)  = 'ZN'
elsraw(31)  = 'GA'
elsraw(32)  = 'GE'
elsraw(33)  = 'AS'
elsraw(34)  = 'SE'
elsraw(35)  = 'BR'
elsraw(36)  = 'KR'
elsraw(37)  = 'RB'
elsraw(38)  = 'SR'
elsraw(39)  = 'Y'
elsraw(40)  = 'ZR'
elsraw(41)  = 'NB'
elsraw(42)  = 'MO'
elsraw(43)  = 'TC'
elsraw(44)  = 'RU'
elsraw(45)  = 'RH'
elsraw(46)  = 'PD'
elsraw(47)  = 'AG'
elsraw(48)  = 'CD'
elsraw(49)  = 'IN'
elsraw(50)  = 'SN'
elsraw(51)  = 'SB'
elsraw(52)  = 'TE'
elsraw(53)  = 'I'
elsraw(54)  = 'XE'
elsraw(55)  = 'CS'
elsraw(56)  = 'BA'
elsraw(57)  = 'LA'
elsraw(58)  = 'CE'
elsraw(59)  = 'PR'
elsraw(60)  = 'ND'
elsraw(61)  = 'PM'
elsraw(62)  = 'SM'
elsraw(63)  = 'EU'
elsraw(64)  = 'GD'
elsraw(65)  = 'TB'
elsraw(66)  = 'DY'
elsraw(67)  = 'HO'
elsraw(68)  = 'ER'
elsraw(69)  = 'TM'
elsraw(70)  = 'YB'
elsraw(71)  = 'LU'
elsraw(72)  = 'HF'
elsraw(73)  = 'TA'
elsraw(74)  = 'W'
elsraw(75)  = 'RE'
elsraw(76)  = 'OS'
elsraw(77)  = 'IR'
elsraw(78)  = 'PT'
elsraw(79)  = 'AU'
elsraw(80)  = 'HG'
elsraw(81)  = 'TL'
elsraw(82)  = 'PB'
elsraw(83)  = 'BI'
elsraw(84)  = 'PO'
elsraw(85)  = 'AT'
elsraw(86)  = 'RN'
elsraw(87)  = 'FR'
elsraw(88)  = 'RA'
elsraw(89)  = 'AC'
elsraw(90)  = 'TH'
elsraw(91)  = 'PA'
elsraw(92)  = 'U'
elsraw(93)  = 'NP'
elsraw(94)  = 'PU'
elsraw(95)  = 'AM'
elsraw(96)  = 'CM'
elsraw(97)  = 'BK'
elsraw(98)  = 'CF'
elsraw(99)  = 'ES'
elsraw(100) = 'FM'
elsraw(101) = 'D'
elsraw(102) = 'E'

! ELEMENT ATOMIC WEIGHTS
elmraw(1)    = 1.00797  ! H
elmraw(2)    = 4.0026   ! HE
elmraw(3)    = 6.939    ! LI
elmraw(4)    = 9.0122   ! BE
elmraw(5)    = 10.811   ! B
elmraw(6)    = 12.0115  ! C
elmraw(7)    = 14.0067  ! N
elmraw(8)    = 15.9994  ! O
elmraw(9)    = 18.9984  ! F
elmraw(10)   = 20.183   ! NE
elmraw(11)   = 22.9898  ! NA
elmraw(12)   = 24.312   ! MG
elmraw(13)   = 26.9815  ! AL
elmraw(14)   = 28.086   ! SI
elmraw(15)   = 30.9738  ! P
elmraw(16)   = 32.0620  ! S
elmraw(17)   = 35.453   ! CL
elmraw(18)   = 39.348   ! AR
elmraw(19)   = 39.102   ! K
elmraw(20)   = 40.08    ! CA
elmraw(21)   = 44.956   ! SC
elmraw(22)   = 47.9     ! TI
elmraw(23)   = 50.942   ! V
elmraw(24)   = 51.996   ! CR
elmraw(25)   = 54.938   ! MN
elmraw(26)   = 55.847   ! FE
elmraw(27)   = 58.9332  ! CO
elmraw(28)   = 58.71    ! NI
elmraw(29)   = 63.54    ! CU
elmraw(30)   = 65.37    ! ZN
elmraw(31)   = 69.72    ! GA
elmraw(32)   = 72.59    ! GE
elmraw(33)   = 74.9216  ! AS
elmraw(34)   = 78.96    ! SE
elmraw(35)   = 79.9     ! BR
elmraw(36)   = 83.8     ! KR
elmraw(37)   = 85.47    ! RB
elmraw(38)   = 87.62    ! SR
elmraw(39)   = 88.905   ! Y
elmraw(40)   = 91.22    ! ZR
elmraw(41)   = 92.906   ! NB
elmraw(42)   = 95.94    ! MO
elmraw(43)   = 99.0     ! TC
elmraw(44)   = 101.07   ! RU
elmraw(45)   = 102.905  ! RH
elmraw(46)   = 106.4    ! PD
elmraw(47)   = 107.87   ! AG
elmraw(48)   = 112.4    ! CD
elmraw(49)   = 114.82   ! IN
elmraw(50)   = 118.69   ! SN
elmraw(51)   = 121.75   ! SB
elmraw(52)   = 127.6    ! TE
elmraw(53)   = 126.9044 ! I
elmraw(54)   = 131.3    ! XE
elmraw(55)   = 132.905  ! CS
elmraw(56)   = 137.34   ! BA
elmraw(57)   = 138.91   ! LA
elmraw(58)   = 140.12   ! CE
elmraw(59)   = 140.907  ! PR
elmraw(60)   = 144.24   ! ND
elmraw(61)   = 145.0    ! PM
elmraw(62)   = 150.35   ! SM
elmraw(63)   = 151.96   ! EU
elmraw(64)   = 157.25   ! GD
elmraw(65)   = 158.924  ! TB
elmraw(66)   = 162.5    ! DY
elmraw(67)   = 164.93   ! HO
elmraw(68)   = 167.26   ! ER
elmraw(69)   = 168.934  ! TM
elmraw(70)   = 173.04   ! YB
elmraw(71)   = 174.997  ! LU
elmraw(72)   = 178.49   ! HF
elmraw(73)   = 180.948  ! TA
elmraw(74)   = 183.85   ! W
elmraw(75)   = 186.2    ! RE
elmraw(76)   = 190.2    ! OS
elmraw(77)   = 192.2    ! IR
elmraw(78)   = 195.09   ! PT
elmraw(79)   = 196.967  ! AU
elmraw(80)   = 200.59   ! HG
elmraw(81)   = 204.37   ! TL
elmraw(82)   = 207.19   ! PB
elmraw(83)   = 208.98   ! BI
elmraw(84)   = 210.0    ! PO
elmraw(85)   = 210.0    ! AT
elmraw(86)   = 222.0    ! RN
elmraw(87)   = 223.0    ! FR
elmraw(88)   = 226.0    ! RA
elmraw(89)   = 227.0    ! AC
elmraw(90)   = 232.038  ! TH
elmraw(91)   = 231.0    ! PA
elmraw(92)   = 238.03   ! U
elmraw(93)   = 237.0    ! NP
elmraw(94)   = 242.0    ! PU
elmraw(95)   = 243.0    ! AM
elmraw(96)   = 247.0    ! CM
elmraw(97)   = 249.0    ! BK
elmraw(98)   = 251.0    ! CF
elmraw(99)   = 254.0    ! ES
elmraw(100)  = 253.0    ! FM
elmraw(101)  = 2.0141   ! D
elmraw(102)  = 5.45E-4  ! E

n1elem = 0
DO jelem = 1,nelraw
  lentmp = LEN_TRIM(elsraw(jelem))
  IF(lentmp == 1)THEN
    n1elem = n1elem + 1
    elssym(n1elem) = elsraw(jelem)
    lenels(n1elem) = lentmp
    elsmas(n1elem) = elmraw(jelem)
  ENDIF
END DO

n2elem = n1elem
DO jelem = 1,nelraw
  lentmp = LEN_TRIM(elsraw(jelem))
  IF(lentmp == 2)THEN
    n2elem = n2elem + 1
    elssym(n2elem) = elsraw(jelem)
    lenels(n2elem) = lentmp
    elsmas(n2elem) = elmraw(jelem)
  ENDIF
END DO


RETURN
END SUBROUTINE elinit
