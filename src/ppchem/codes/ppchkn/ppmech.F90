SUBROUTINE ppmech

! *****************************************************************************

! PPMECH
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-SEP-2024:  CREATED
! 21-JAN-2026:  RSC BUG FIX REACTION ORDER FOR THIRD BODIES
! 21-JAN-2026:  RSC BUG FIX PLOG THIRD BODY CHECK

! DESCRIPTION
! -----------
! PREPROCESSES REACTION MECHANISM DATA
! USING A MECHANISM FILE IN CHEMKIN FORMAT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
USE com_ppchkn
! -----------------------------------------------------------------------------


! PARAMETER
! =========
DOUBLE PRECISION :: csptol
PARAMETER(csptol = 1.0D-6)
INTEGER :: nclean,neofil,neorec
PARAMETER(nclean = 0, neofil = -1, neorec = -2)
INTEGER :: nlinmx,nlstmx
PARAMETER(nlinmx = 1000, nlstmx = 100)


! EXTERNAL FUNCTIONS
! ==================
CHARACTER (LEN=1000) :: allcap
EXTERNAL allcap
LOGICAL :: chkstr
EXTERNAL chkstr


! LOCAL DATA
! ==========
DOUBLE PRECISION :: auxdat(nauxmx)
DOUBLE PRECISION :: clspec(nssmax)
DOUBLE PRECISION :: rcploc(4,nplmax)
DOUBLE PRECISION :: rclocl(3)
DOUBLE PRECISION :: rstoic
DOUBLE PRECISION :: crrtbl
INTEGER :: nrpspc(nssmax),nlspec(nssmax)
INTEGER :: lencnt(0:ncntmx)
INTEGER :: lenstr(nstrmx)
INTEGER :: nparse,iparse
INTEGER :: numstr,ifrstr,istotl
INTEGER :: isspec,nmspec
INTEGER :: ispec,istep,igibb,ibody,ilind,itroe,isrif,iothr,iplog,iplvl
INTEGER :: ilbloc,ilcntn,irstep,irvstp,nrrstp
INTEGER :: lenbnt,jlcntn,nlcntn
INTEGER :: ilstat
INTEGER :: irstat(nrstmx),iastat(nrstmx)
INTEGER :: nstoic
INTEGER :: nrrtbl

CHARACTER (LEN=nlinmx*ncntmx) :: bline
CHARACTER (LEN=nlinmx) :: cline(0:ncntmx)
CHARACTER (LEN=nlinmx) :: aline
CHARACTER (LEN=nlinmx) :: parstr(nstrmx)
CHARACTER (LEN=nlinmx) :: capstr
CHARACTER (LEN=79) :: strmec
CHARACTER (LEN=50) :: errstr
CHARACTER (LEN=3) :: bdynam
CHARACTER (LEN=1) :: chline

LOGICAL :: flreac,fl3bdy,flrcof


! BEGIN
! =====

! =============================================================================

! READ THE MECHANISM FILE
! -----------------------

! INITIALISE
ilmech = 0
ilbloc = 0
ilcntn = 0
irstep = 0
irstat = 0
iastat = 0
irvstp = 0
nclend = 0
fl3bdy = .false.

istep = 0
igibb = 0
ibody = 0
ilind = 0
itroe = 0
isrif = 0
iothr = 0
iplog = 0
iplvl = 0
rclocl = zero

! -----------------------------------------------------------------------------

! LOOP OVER LINES
! ---------------
DO

! READ THE INPUT FILE
  DO jparse = 1, nlinmx
    aline(jparse:jparse) = ' '
  END DO
  iparse = 0
  DO
    READ(ncinpt,'(A1)',IOSTAT=ilstat,ADVANCE='NO')chline
    IF(ilstat /= nclean)EXIT
    iparse = iparse + 1
    aline(iparse:iparse) = chline
  END DO
  ilread = ilread + 1
! CHECK FOR END OF FILE
  IF(ilstat == neofil)THEN
    IF(ilbloc > 0)THEN
      errstr = 'REACTION data: unexpected end of mechanism file:'
      CALL erline(errstr,ilread,iefatl)
    END IF
  END IF
! CHECK FOR END OF RECORD
  IF(ilstat == neorec)THEN
    IF(nparse > nlinmx)THEN
      errstr = 'REACTION data: max input line length exceeded:'
      CALL erline(errstr,ilread,iefatl)
    END IF
  END IF

! REMOVE LEADING BLANKS
  aline = ADJUSTL(aline)
  nparse = LEN_TRIM(aline)
  
! CHECK FOR BLANK LINE AND IGNORE
  IF(nparse > 0)THEN

!   CHECK FOR COMMENT AND IGNORE
    iparse = 0
    DO WHILE (iparse < nparse)
      iparse = iparse + 1
      IF(aline(iparse:iparse) == '!')THEN
        nparse = iparse - 1
        EXIT
      END IF
    END DO
!   CHECK FOR COMMENT AND IGNORE

  END IF
! CHECK FOR BLANK LINE AND IGNORE

! -----------------------------------------------------------------------------

! CHECK AGAIN FOR BLANK LINE
  IF(nparse > 0)THEN

!   LINE HAS SOME CONTENT
    ilcont = ilcont + 1

!   CHECK FOR CONTINUATION
    iparse = nparse
    DO WHILE (iparse >= 1)
      IF(aline(iparse:iparse) == '&')EXIT
      iparse = iparse - 1
    END DO
    IF(iparse /= 0)THEN

!     -------------------------------------------------------------------------

!     CONTINUATION REQUIRED
      IF(ilcntn < ncntmx)THEN
        iparse = nparse - 1
        DO WHILE (iparse >= 1)
          IF(aline(iparse:iparse) == '&')EXIT
          iparse = iparse - 1
        END DO
        IF(iparse == 0)THEN
          nparse = nparse - 1
          cline(ilcntn)(1:nparse) = aline(1:nparse)
          lencnt(ilcntn) = nparse
          ilcntn = ilcntn + 1
        ELSE
          errstr = 'REACTION data: multiple continuation characters:'
          CALL erline(errstr,ilread,iefatl)
        END IF
      ELSE
        errstr = 'REACTION data: too many continuation lines:'
        CALL erline(errstr,ilread,iefatl)
      END IF

!     -------------------------------------------------------------------------

    ELSE

!     -------------------------------------------------------------------------

!     NO CONTINUATION
      cline(ilcntn)(1:nparse) = aline(1:nparse)
      lencnt(ilcntn) = nparse
      nlcntn = ilcntn
      ilcntn = 0

      bline(1:lencnt(0)) = cline(0)(1:lencnt(0))
      lenbnt = lencnt(0)
      DO jlcntn = 1, nlcntn
        bline = bline(1:lenbnt)//cline(jlcntn)(1:lencnt(jlcntn))
        lenbnt = lenbnt + lencnt(jlcntn)
      END DO
      nparse = lenbnt

!     PARSE THE LINE
      CALL parmec(bline,nparse,nlstmx,nstrmx,lenstr,parstr,numstr,istotl)
    
!     CHECK FOR KEYWORDS
      lencap = lenstr(1)
      capstr(1:lencap) = allcap(parstr(1),lenstr(1))
      IF(((lencap == 9).AND.(capstr(1:lencap) == 'REACTIONS'))  &
        .OR.((lencap == 4).AND.(capstr(1:lencap) == 'REAC')))THEN

!       -----------------------------------------------------------------------

!       REACTIONS KEYWORD

!       REPARSE THE LINE TO CHECK FOR UNITS
        CALL paruni(bline,nparse,nlstmx,nstrmx,lenstr,parstr,numstr,istotl)

        IF(numstr > 1)THEN

!         GLOBAL UNITS SPECIFIED
          DO iparse = 1, numstr
            WRITE(6,'(A)')parstr(iparse)(1:lenstr(iparse))
          END DO
          CALL ppunir(parstr,lenstr,numstr)

        END IF
        
!       REPORT
        WRITE(ncrept,*)'Units:'
        WRITE(ncrept,*)'------'
        WRITE(ncrept,*)'Default global units: cm-mol-s-K-cal'
        IF(numstr > 1)THEN
          WRITE(ncrept,'(" Specified global units:",2(2X,A))')  &
               (parstr(iparse)(1:lenstr(iparse)),iparse=2,numstr)
        ENDIF
        WRITE(ncrept,*)
        WRITE(ncrept,*)'Reaction list:'
        WRITE(ncrept,*)'-------------'
        WRITE(ncrept,*)  &
'  No.  Step                                      A            n         E/R0'

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 3).AND.(capstr(1:lencap) == 'END'))THEN

!       -----------------------------------------------------------------------

!       END OF REACTION BLOCK

!       REPORT
        WRITE(ncrept,*)
        WRITE(ncrept,*)'END of reaction list'
        WRITE(ncrept,*)'--------------------'
        WRITE(ncrept,*)

        EXIT
      
!       -----------------------------------------------------------------------

      ELSE IF(((lencap == 9).AND.(capstr(1:lencap) == 'DUPLICATE'))  &
             .OR.((lencap == 3).AND.(capstr(1:lencap) == 'DUP')))THEN

!       -----------------------------------------------------------------------

!       DUPLICATE KEYWORD

!       REPORT
        DO iparse = 1,79
          strmec(iparse:iparse) = ' '
        END DO
        WRITE(strmec(9:26),'(A)')'Duplicate reaction'
        WRITE(ncrept,'(A)')strmec

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 3).AND.(capstr(1:lencap) == 'LOW'))THEN

!       -----------------------------------------------------------------------

!       LOW KEYWORD
        IF(irstat(2) >= nr3bpd)THEN
          IF(iastat(2) /= nalohi)THEN
            iastat(2) = nalohi
            CALL ppauxd(parstr,lenstr,numstr,capstr,lencap,auxdat,numaux)
            IF(numaux == 3)THEN
              rclocl(1) = auxdat(1)
              rclocl(2) = auxdat(2)
              rclocl(3) = auxdat(3)
            ELSE
              errstr = 'REACTION data: incorrect no of LOW data items'
              CALL erline(errstr,ilread,iefatl)
            END IF
          ELSE
            errstr = 'REACTION data: repeated LOW/HIGH aux data line'
            CALL erline(errstr,ilread,iefatl)
          END IF
        ELSE
          errstr = 'REACTION data: misplaced LOW aux data line'
          CALL erline(errstr,ilread,iefatl)
        END IF

!       REPORT
        DO iparse = 1,79
          strmec(iparse:iparse) = ' '
        END DO
        WRITE(strmec(9:42),'(A)')'Pressure-dependent reaction: LOW:'
        WRITE(strmec(49:60),'(1PE12.4)')auxdat(1)
        WRITE(strmec(61:67),'(F7.2)')   auxdat(2)
        WRITE(strmec(68:77),'(F10.1)')  auxdat(3)
        WRITE(ncrept,'(A)')strmec

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 4).AND.(capstr(1:lencap) == 'HIGH'))THEN

!       -----------------------------------------------------------------------

!       HIGH KEYWORD
        WRITE(ncrept,*)'keyword detected: ',capstr(1:lencap)
        IF(irstat(2) >= nr3bpd)THEN
          IF(iastat(2) /= nalohi)THEN
            iastat(2) = nalohi
            CALL ppauxd(parstr,lenstr,numstr,capstr,lencap,auxdat,numaux)
            IF(numaux == 3)THEN
              rclocl(1) = rparam(1,istep)
              rclocl(2) = rparam(2,istep)
              rclocl(3) = rparam(3,istep)
              rparam(1,istep) = auxdat(1)
              rparam(2,istep) = auxdat(2)
              rparam(3,istep) = auxdat(3)
            ELSE
              errstr = 'REACTION data: incorrect no of HIGH data items'
              CALL erline(errstr,ilread,iefatl)
            END IF
          ELSE
            errstr = 'REACTION data: repeated LOW/HIGH aux data line'
            CALL erline(errstr,ilread,iefatl)
          END IF
        ELSE
          errstr = 'REACTION data: misplaced HIGH aux data line'
          CALL erline(errstr,ilread,iefatl)
        END IF

!       REPORT
        DO iparse = 1,79
          strmec(iparse:iparse) = ' '
        END DO
        WRITE(strmec(9:43),'(A)')'Pressure-dependent reaction: HIGH:'
        WRITE(strmec(49:60),'(1PE12.4)')auxdat(1)
        WRITE(strmec(61:67),'(F7.2)')   auxdat(2)
        WRITE(strmec(68:77),'(F10.1)')  auxdat(3)
        WRITE(ncrept,'(A)')strmec

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 4).AND.(capstr(1:lencap) == 'TROE'))THEN

!       -----------------------------------------------------------------------

!       TROE KEYWORD
        IF(irstat(2) >= nr3bpd)THEN
          IF((iastat(3) /= natroe)  &
          .AND.(iastat(3) /= nasrif)  &
          .AND.(iastat(3) /= naothr))THEN
            CALL ppauxd(parstr,lenstr,numstr,capstr,lencap,auxdat,numaux)
            IF(numaux == 3)THEN
              itroe = itroe + 1
              rctroe(7,itroe) = auxdat(1)
              rctroe(6,itroe) = auxdat(2)
              rctroe(4,itroe) = auxdat(3)
              rctroe(5,itroe) = zero
              iastat(3) = natroe
            ELSE IF(numaux == 4)THEN
              itroe = itroe + 1
              rctroe(7,itroe) = auxdat(1)
              rctroe(6,itroe) = auxdat(2)
              rctroe(4,itroe) = auxdat(3)
              rctroe(5,itroe) = auxdat(4)
              iastat(3) = natroe
            ELSE
              errstr = 'REACTION data: incorrect no of TROE data items'
              CALL erline(errstr,ilread,iefatl)
            END IF
          ELSE
            errstr = 'REACTION data: repeated P-dep aux data line'
            CALL erline(errstr,ilread,iefatl)
          END IF
        ELSE
          errstr = 'REACTION data: misplaced TROE aux data line'
          CALL erline(errstr,ilread,iefatl)
        END IF

!       REPORT
        DO iparse = 1,79
          strmec(iparse:iparse) = ' '
        END DO
        WRITE(strmec(9:18),'(A)')'Troe form:'
        IF(numaux == 3)  &
          WRITE(strmec(42:78),'(3(1PE12.4))')(auxdat(iparse),iparse=1,3)
        IF(numaux == 4)  &
          WRITE(strmec(30:78),'(4(1PE12.4))')(auxdat(iparse),iparse=1,4)
        WRITE(ncrept,'(A)')strmec

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 3).AND.(capstr(1:lencap) == 'SRI'))THEN

!       -----------------------------------------------------------------------

!       SRI KEYWORD
        IF(irstat(2) >= nr3bpd)THEN
          IF((iastat(3) /= natroe)  &
          .AND.(iastat(3) /= nasrif)  &
          .AND.(iastat(3) /= naothr))THEN
            CALL ppauxd(parstr,lenstr,numstr,capstr,lencap,auxdat,numaux)
            IF(numaux == 3)THEN
              isrif = isrif + 1
              rcsrif(4,isrif) = auxdat(1)
              rcsrif(5,isrif) = auxdat(2)
              rcsrif(6,isrif) = auxdat(3)
              rcsrif(7,isrif) = one
              rcsrif(8,isrif) = zero
              iastat(3) = nasrif
            ELSE IF(numaux == 5)THEN
              isrif = isrif + 1
              rcsrif(4,isrif) = auxdat(1)
              rcsrif(5,isrif) = auxdat(2)
              rcsrif(6,isrif) = auxdat(3)
              rcsrif(7,isrif) = auxdat(4)
              rcsrif(8,isrif) = auxdat(5)
              iastat(3) = nasrif
            ELSE
              errstr = 'REACTION data: incorrect no of SRI data items'
              CALL erline(errstr,ilread,iefatl)
            END IF
          ELSE
            errstr = 'REACTION data: repeated P-dep aux data line'
            CALL erline(errstr,ilread,iefatl)
          END IF
        ELSE
          errstr = 'REACTION data: misplaced SRI aux data line'
          CALL erline(errstr,ilread,iefatl)
        END IF

!       REPORT
        DO iparse = 1,79
          strmec(iparse:iparse) = ' '
        END DO
        WRITE(strmec(9:17),'(A)')'SRI form:'
        IF(numaux == 3)  &
          WRITE(strmec(42:78),'(3(1PE12.4))')(auxdat(iparse),iparse=1,3)
        IF(numaux == 5)  &
          WRITE(strmec(18:78),'(5(1PE12.4))')(auxdat(iparse),iparse=1,5)
        WRITE(ncrept,'(A)')strmec

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 5).AND.(capstr(1:lencap) == 'OTHER'))THEN

!       -----------------------------------------------------------------------

!       OTHER KEYWORD
        IF(irstat(2) >= nr3bpd)THEN
          IF((iastat(3) /= natroe)  &
          .AND.(iastat(3) /= nasrif)  &
          .AND.(iastat(3) /= naothr))THEN
            CALL ppauxd(parstr,lenstr,numstr,capstr,lencap,auxdat,numaux)
            IF(numaux == 0)THEN
              iothr = iothr + 1
              iastat(3) = naothr
            ELSE
              errstr = 'REACTION data: incorrect no of OTHER data items'
              CALL erline(errstr,ilread,iefatl)
            END IF
          ELSE
            errstr = 'REACTION data: repeated P-dep aux data line'
            CALL erline(errstr,ilread,iefatl)
          END IF
        ELSE
          errstr = 'REACTION data: misplaced OTHER aux data line'
          CALL erline(errstr,ilread,iefatl)
        END IF

!       REPORT
        DO iparse = 1,79
          strmec(iparse:iparse) = ' '
        END DO
        WRITE(strmec(9:18),'(A)')'Other form'
        WRITE(ncrept,'(A)')strmec

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 3).AND.(capstr(1:lencap) == 'REV'))THEN

!       -----------------------------------------------------------------------

!       REV KEYWORD
        IF((irstat(1) /= nrgibb).AND.(irstat(2) == 0))THEN
          CALL ppauxd(parstr,lenstr,numstr,capstr,lencap,auxdat,numaux)
          IF(numaux == 3)THEN
            irvstp = irvstp + 1
            nrvstp(irvstp) = istep
            rvparm(1,irvstp) = auxdat(1)
            rvparm(2,irvstp) = auxdat(2)
            rvparm(3,irvstp) = auxdat(3)
            iastat(4) = narrev
          ELSE
            errstr = 'REACTION data: incorrect no of REV data items'
            CALL erline(errstr,ilread,iefatl)
          END IF
        ELSE
          errstr = 'REACTION data: misplaced REV aux data line'
          CALL erline(errstr,ilread,iefatl)
        ENDIF

!       REPORT
        DO iparse = 1,79
          strmec(iparse:iparse) = ' '
        END DO
        WRITE(strmec(9:25),'(A)')'Reverse reaction:'
        WRITE(strmec(49:60),'(1PE12.4)')auxdat(1)
        WRITE(strmec(61:67),'(F7.2)')   auxdat(2)
        WRITE(strmec(68:77),'(F10.1)')  auxdat(3)
        WRITE(ncrept,'(A)')strmec

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 5).AND.(capstr(1:lencap) == 'UNITS'))THEN

!       -----------------------------------------------------------------------

!       UNITS KEYWORD

!       REPARSE THE LINE TO CHECK FOR UNITS
        CALL paruni(bline,nparse,nlstmx,nstrmx,lenstr,parstr,numstr,istotl)

        IF(numstr > 1)THEN

!         LOCAL UNITS SPECIFIED
          iastat(5) = naunit
          CALL ppunit(parstr,lenstr,numstr)

!         REPORT
          WRITE(ncrept,'("Specified local units:",7(2X,A))')  &
               (parstr(iparse)(1:lenstr(iparse)),iparse=2,numstr)

        END IF
        
!       -----------------------------------------------------------------------

      ELSE IF((lencap == 4).AND.(capstr(1:lencap) == 'FORD'))THEN

!       -----------------------------------------------------------------------

!       FORD KEYWORD
        WRITE(ncrept,*)'keyword detected: ',capstr(1:lencap)
        WRITE(ncrept,*)'Warning: not implemented'

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 4).AND.(capstr(1:lencap) == 'RORD'))THEN

!       -----------------------------------------------------------------------

!       RORD KEYWORD
        WRITE(ncrept,*)'keyword detected: ',capstr(1:lencap)
        WRITE(ncrept,*)'Warning: not implemented'

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 2).AND.(capstr(1:lencap) == 'LT'))THEN

!       -----------------------------------------------------------------------

!       LT KEYWORD
        WRITE(ncrept,*)'keyword detected: ',capstr(1:lencap)
        WRITE(ncrept,*)'Warning: not implemented'

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 3).AND.(capstr(1:lencap) == 'RLT'))THEN

!       -----------------------------------------------------------------------

!       RLT KEYWORD
        WRITE(ncrept,*)'keyword detected: ',capstr(1:lencap)
        WRITE(ncrept,*)'Warning: not implemented'

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 3).AND.(capstr(1:lencap) == 'JAN'))THEN

!       -----------------------------------------------------------------------

!       JAN KEYWORD
        WRITE(ncrept,*)'keyword detected: ',capstr(1:lencap)
        WRITE(ncrept,*)'Warning: not implemented'

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 4).AND.(capstr(1:lencap) == 'FIT1'))THEN

!       -----------------------------------------------------------------------

!       FIT1 KEYWORD
        WRITE(ncrept,*)'keyword detected: ',capstr(1:lencap)
        WRITE(ncrept,*)'Warning: not implemented'

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 2).AND.(capstr(1:lencap) == 'HV'))THEN

!       -----------------------------------------------------------------------

!       HV KEYWORD
        WRITE(ncrept,*)'keyword detected: ',capstr(1:lencap)
        WRITE(ncrept,*)'Warning: not implemented'

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 4).AND.(capstr(1:lencap) == 'TDEP'))THEN

!       -----------------------------------------------------------------------

!       TDEP KEYWORD
        WRITE(ncrept,*)'keyword detected: ',capstr(1:lencap)
        WRITE(ncrept,*)'Warning: not implemented'

!       -----------------------------------------------------------------------

      ELSE IF((lencap == 4).AND.(capstr(1:lencap) == 'PLOG'))THEN

!       -----------------------------------------------------------------------

!       PLOG KEYWORD
!       RSC BUG FIX PLOG THIRD BODY CHECK
!        IF(irstat(1) /= nr3bdy)THEN
        IF(irstat(2) /= nr3bdy)THEN
          CALL ppauxd(parstr,lenstr,numstr,capstr,lencap,auxdat,numaux)
          IF(numaux == 4)THEN
            iplvl = iplvl + 1
            IF(iplvl > nplmax)THEN
              errstr = 'REACTION data: too many PLOG levels'
              CALL erline(errstr,ilread,iefatl)
            END IF
            rcploc(1,iplvl) = auxdat(1)
            rcploc(2,iplvl) = auxdat(2)
            rcploc(3,iplvl) = auxdat(3)
            rcploc(4,iplvl) = auxdat(4)
            iastat(1) = naplog
          ELSE
            errstr = 'REACTION data: incorrect PLOG aux data'
            CALL erline(errstr,ilread,iefatl)
          END IF
        ELSE
          errstr = 'REACTION data: misplaced PLOG aux data line'
          CALL erline(errstr,ilread,iefatl)
        END IF

!       -----------------------------------------------------------------------

      ELSE
              
!       -----------------------------------------------------------------------

!       CHECK FOR THIRD BODY LINE
        IF(parstr(numstr)(1:1) == '/')THEN

!         ---------------------------------------------------------------------

          IF(irstat(2) == nr3bdy)THEN
            CALL pp3bdy(parstr,lenstr,numstr,ibody)
            iastat(1) = na3bdy
          ELSE IF(irstat(2) == nr3bpd)THEN
            CALL pp3bdy(parstr,lenstr,numstr,ibody)
            iastat(1) = na3bdy
          ELSE
            errstr = 'REACTION data: misplaced 3-body aux data line'
            CALL erline(errstr,ilread,iefatl)
          END IF

!         REPORT
          DO iparse = 1,79
            strmec(iparse:iparse) = ' '
          END DO
          WRITE(strmec(9:40),'(A)')'Third body efficiencies for M = '
          WRITE(strmec(41:40+lenbdy(ibody)),'(A)')  &
                    bdysym(ibody)(1:lenbdy(ibody))
          WRITE(ncrept,'(A)')strmec
          DO jspec = 1, n3bsno(ibody)
            ispec = n3bspc(jspec,ibody)
            WRITE(ncrept,'(9X,A16,F10.2)')spcsym(ispec),effy3b(ispec,ibody)
          END DO

!         ---------------------------------------------------------------------

        ELSE
                
!         ---------------------------------------------------------------------

!         POSSIBLE REACTION STEP
!         ----------------------
          ifrstr = 1

!         CHECK FOR REACTION DATA
          flreac = chkstr(parstr(numstr),lenstr(numstr),ichrno)
          flreac = flreac.AND.chkstr(parstr(numstr-1),lenstr(numstr-1),ichrno)
          flreac = flreac.AND.chkstr(parstr(numstr-2),lenstr(numstr-2),ichrno)
          IF(flreac)THEN

!           -------------------------------------------------------------------

!           CHECK FOR PRE-EXISTING REACTION DATA

!           -------------------------------------------------------------------

!           CHECK PRESSURE-DEPENDENT THIRD BODY REACTIONS
            IF(irstat(2) >= nr3bpd)THEN
!             CHECK THAT LOW/HIGH AUX DATA HAS BEEN SPECIFIED
              IF(iastat(2) == nalohi)THEN
!               CHECK WHICH TYPE OF PRESSURE-DEPENDENT THIRD BODY REACTION
                IF(iastat(3) == natroe)THEN
                  mtlist(istep) = itroe
                  rctroe(1,itroe) = rclocl(1)
                  rctroe(2,itroe) = rclocl(2)
                  rctroe(3,itroe) = rclocl(3)
                  rctroe(8,itroe) = zero
                  rctroe(9,itroe) = one - rctroe(7,itroe)
                  rctroe(10,itroe) = -0.4
                  rctroe(11,itroe) = -0.67
                  rctroe(12,itroe) = 0.75
                  rctroe(13,itroe) = -1.27
                  rctroe(14,itroe) = 0.14
                ELSE IF(iastat(3) == nasrif)THEN
                  mslist(istep) = isrif
                  rcsrif(1,isrif) = rclocl(1)
                  rcsrif(2,isrif) = rclocl(2)
                  rcsrif(3,isrif) = rclocl(3)
                ELSE IF(iastat(3) == naothr)THEN
                  molist(istep) = iothr
                  rcothr(1,iothr) = rclocl(1)
                  rcothr(2,iothr) = rclocl(2)
                  rcothr(3,iothr) = rclocl(3)
                ELSE
                  ilind = ilind + 1
                  mllist(istep) = ilind
                  rclind(1,ilind) = rclocl(1)
                  rclind(2,ilind) = rclocl(2)
                  rclind(3,ilind) = rclocl(3)
                  rclind(4,ilind) = one
                ENDIF
              ELSE
                errstr = 'REACTION data: missing LOW/HIGH aux data line'
                CALL erline(errstr,ilread,iefatl)
              ENDIF
            ENDIF

!           -------------------------------------------------------------------

!           CHECK PLOG REACTIONS
            IF(iastat(1) == naplog)THEN
              iplog = iplog + 1
              mplist(istep) = iplog
              ncplog(iplog) = iplvl
              DO iplvl = 1, ncplog(iplog)
                rcplog(1,iplvl,iplog) = rcploc(1,iplvl)
                rcplog(2,iplvl,iplog) = rcploc(2,iplvl)
                rcplog(3,iplvl,iplog) = rcploc(3,iplvl)
                rcplog(4,iplvl,iplog) = rcploc(4,iplvl)
              END DO

!             REPORT
              DO iparse = 1,79
                strmec(iparse:iparse) = ' '
              END DO
              DO iplvl = 1, ncplog(iplog)
                IF(iplvl == 1)THEN
                  WRITE(strmec(9:22),'(A)')'PLOG reaction:'
                  WRITE(strmec(26:36),'(2I5)')ncplog(iplog),iplvl
                ELSE
                  WRITE(strmec(9:31),'(A)')'                       '
                  WRITE(strmec(31:36),'(I5)')iplvl
                ENDIF
                WRITE(strmec(37:48),'(1PE12.4)')rcploc(1,iplvl)
                WRITE(strmec(49:60),'(1PE12.4)')rcploc(2,iplvl)
                WRITE(strmec(61:67),'(F7.2)')   rcploc(3,iplvl)
                WRITE(strmec(68:77),'(F10.1)')  rcploc(4,iplvl)
                WRITE(ncrept,'(A)')strmec
              END DO

              iplvl = 0

            END IF

!           -------------------------------------------------------------------

!           CHECK UNITS
            IF(iastat(5) == naunit)THEN
              WRITE(6,*)'unit conversion'
              CALL ppconu(istep)
              iastat(5) = nanull
            ENDIF

!           -------------------------------------------------------------------

!           PARSE THE NEW REACTION STRING
            CALL ppreac(parstr,lenstr,numstr,  &
                        nrpspc,nlspec,clspec,nmspec,  &
                        irstat)
            istep = istep + 1

!           REACTION PARAMETERS
            READ(parstr(numstr-2),*,ERR=1010)rparam(1,istep)
            READ(parstr(numstr-1),*,ERR=1010)rparam(2,istep)
            READ(parstr(numstr),*,  ERR=1010)rparam(3,istep)

!           REPORT THE STEP
            DO iparse = 1,79
              strmec(iparse:iparse) = ' '
            END DO
            WRITE(strmec(1:5),'(I5)')istep
            WRITE(strmec(9:9+lenstr(1)),'(A)')parstr(1)(1:lenstr(1))
            WRITE(strmec(49:60),'(1PE12.4)')rparam(1,istep)
            WRITE(strmec(61:67),'(F7.2)')   rparam(2,istep)
            WRITE(strmec(68:77),'(F10.1)')  rparam(3,istep)
            WRITE(ncrept,'(A)')strmec

!           (RE)INITIALISE AUXILIARY DATA STATUS INDICATORS
            iastat = 0
            
!           PROCESS THE SPECIES DATA
            flrcof = .false.
            isspec = 0
            DO WHILE (isspec < nmspec)
              isspec = isspec + 1
              IF(ABS(clspec(isspec) - NINT(clspec(isspec))) > csptol)THEN
                flrcof = .true.
                EXIT
              END IF
            END DO
            DO isspec = 1, nmspec
              IF(nrpspc(isspec) == 1)THEN
                ispec = nlspec(isspec)
                IF(flrcof)THEN
                  rstoic = clspec(isspec)
                  crtabl(ispec,istep) = crtabl(ispec,istep) + rstoic
                  rorder(istep) = rorder(istep) + rstoic
                ELSE
                  nstoic = NINT(clspec(isspec))
                  nrtabl(ispec,istep) = nrtabl(ispec,istep) + nstoic
                  norder(istep) = norder(istep) + nstoic
                END IF
              ELSE
                ispec = nlspec(isspec)
                IF(flrcof)THEN
                  rstoic = clspec(isspec)
                  cptabl(ispec,istep) = cptabl(ispec,istep) + rstoic
                ELSE
                  nstoic = NINT(clspec(isspec))
                  nptabl(ispec,istep) = nptabl(ispec,istep) + nstoic
                END IF
              END IF
            END DO
            nsspec = nmspec

!           -------------------------------------------------------------------

!           CHECK FOR REVERSIBLE REACTION
            IF(irstat(1) == nrgibb)THEN
              igibb = igibb + 1
              mglist(istep) = igibb
            END IF

!           -------------------------------------------------------------------

!           CHECK FOR THIRD BODIES
            IF(irstat(2) >= nr3bdy)THEN
              ibody = ibody + 1
              mblist(istep) = ibody
              IF(ibody <= 9)THEN
                WRITE(bdynam,'(I1)')ibody
                bdysym(ibody) = 'M'//bdynam
                lenbdy(ibody) = 2
              ELSE IF((ibody > 9 ).AND.(ibody <= 99))THEN
                WRITE(bdynam,'(I2)')ibody
                bdysym(ibody) = 'M'//bdynam
                lenbdy(ibody) = 3
              ELSE
                WRITE(bdynam,'(I3)')ibody
                bdysym(ibody) = 'M'//bdynam
                lenbdy(ibody) = 4
              END IF
              jspec = 1
              DO WHILE (jspec <= nspec)
                IF(lenbdy(ibody) == lensym(jspec))THEN
                  IF(bdysym(ibody)(1:lenbdy(ibody)) ==   &
                     spcnam(jspec)(1:lensym(jspec)))THEN
                    errstr = 'REACTION data: 3rd body name same as a species:'
                    CALL erline(errstr,ilread,iefatl)
                  END IF
                END IF
                jspec = jspec + 1
              END DO
              n3bsno(ibody) = 0
              DO ispec = 1, nspec
                n3bspc(ispec,ibody) = 0
                effy3b(ispec,ibody) = one
              END DO
              iastat(1) = na3bdy
              IF(irstat(2) >= nr3bps)THEN
                ispec = irstat(2) - nr3bps
                bdysym(ibody)(1:lensym(ispec)) = spcsym(ispec)(1:lensym(ispec))
                n3bsno(ibody) = 1
                n3bspc(1,ibody) = ispec
                effy3b(ispec,ibody) = one
              END IF

!             ADJUST REACTION ORDER
!             RSC BUG FIX REACTION ORDER FOR THIRD BODIES
              IF(flrcof)THEN
                rorder(istep) = rorder(istep) + 1
              ELSE
                norder(istep) = norder(istep) + 1
              END IF

!             REPORT THIRD BODY
              DO iparse = 1,79
                strmec(iparse:iparse) = ' '
              END DO
              WRITE(strmec(9:24),'(A)')'Third body: M = '
              WRITE(strmec(25:24+lenbdy(ibody)),'(A)')  &
                        bdysym(ibody)(1:lenbdy(ibody))
              WRITE(ncrept,'(A)')strmec

            END IF
!           CHECK FOR THIRD BODIES

!           -------------------------------------------------------------------

          ELSE
            errstr = 'REACTION data: incorrect reaction data format:'
            CALL erline(errstr,ilread,iefatl)
          END IF
!         CHECK FOR REACTION DATA

!         ---------------------------------------------------------------------

        END IF
!       CHECK FOR THIRD BODY LINE

!       -----------------------------------------------------------------------

      END IF
!     CHECK FOR KEYWORDS

    END IF
!   CHECK FOR CONTINUATION

  END IF
! CHECK AGAIN FOR BLANK LINE

END DO
! LOOP OVER LINES

! -----------------------------------------------------------------------------

! ADD STEPS FOR REVERSE REACTIONS
nrrstp = irvstp
DO irvstp = 1, nrrstp
  istep = istep + 1
  irstep = nrvstp(irvstp)
  DO ispec = 1, nspec
    crrtbl = crtabl(ispec,irstep)
    crtabl(ispec,istep) = cptabl(ispec,irstep)
    cptabl(ispec,istep) = crrtbl
    IF(crrtbl > zero)rorder(istep) = rorder(istep) + crrtbl
    nrrtbl = nrtabl(ispec,irstep)
    nrtabl(ispec,istep) = nptabl(ispec,irstep)
    nptabl(ispec,istep) = nrrtbl
    IF(nrrtbl > 0)norder(istep) = norder(istep) + nrrtbl
  END DO
  rparam(1,istep) = rvparm(1,irvstp)
  rparam(2,istep) = rvparm(1,irvstp)
  rparam(3,istep) = rvparm(1,irvstp)
END DO

! -----------------------------------------------------------------------------

! SET TOTALS
nstep = istep
ngibb = igibb
nbody = ibody
nlind = ilind
ntroe = itroe
nsrif = isrif
nothr = iothr
nplog = iplog

! DIAGNOSTICS
WRITE(6,*)'Reaction orders'
DO istep = 1, nstep
  WRITE(6,'(2I6)')istep,norder(istep)
END DO
WRITE(6,*)

! -----------------------------------------------------------------------------

! REPORT
WRITE(ncrept,*)'No errors found on input'
WRITE(ncrept,*)
WRITE(ncrept,*)'End of PPCHKN report file'

! =============================================================================

RETURN

! =============================================================================

! REACTION PARAMETER ERROR HANDLER
1010 CONTINUE
errstr = 'REACTION data: error reading reaction parameters:'
CALL erline(errstr,ilread,iefatl)

! =============================================================================

END SUBROUTINE ppmech
