SUBROUTINE chmrep

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CHMREP
! ======

! AUTHOR
! ------
! R.S.CANT

! CHANGE RECORD
! -------------
! 05-OCT-2008:  CREATED
! 26-MAY-2023:  RSC UPDATED FOR EXTENDED TROE AND "OTHER" FORMS
! 22-AUG-2024:  RSC UPDATE FIND EOF
! 27-SEP-2024:  RSC UPDATED FOR PLOG REACTIONS

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REPORTS THE CHEMICAL DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! INTERVAL-MATCHING TOLERANCE FOR THERMODYNAMIC DATA
DOUBLE PRECISION :: tttol
PARAMETER(tttol = 1.0D-3)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: ttemp(5),ttold(5)
DOUBLE PRECISION :: fornow
INTEGER :: ic,jc,jspec,kspec,jstep,jcp,istrc1,istrc2,jlplog
CHARACTER (LEN=132) :: strout
CHARACTER (LEN=16) :: streac
CHARACTER (LEN=5) :: strstp
CHARACTER (LEN=4) :: straro
CHARACTER (LEN=1) :: strcof


! BEGIN
! =====

! =============================================================================

! REPORT THE CHEMICAL DATA
! ========================

IF(iproc == 0)THEN

! =============================================================================

! OPEN THE REPORT FILE
  OPEN(UNIT=ncrept,FILE=fnrept,STATUS='OLD',FORM='FORMATTED')

! FIND EOF
  DO
    READ(ncrept,'(A)',END=1000)
  END DO
  1000 BACKSPACE(ncrept)

! =============================================================================

! CHEMICAL DATA HEADER
  WRITE(ncrept,*)
  WRITE(ncrept,*)'Chemical data:'
  WRITE(ncrept,*)'-------------'
  WRITE(ncrept,*)

! SPECIES LIST
  WRITE(ncrept,*)'Number of species:'
  WRITE(ncrept,'(I5)')nspec
! CHECK NUMBER OF SPECIES
  IF(nspec /= nspcmx)THEN
    WRITE(ncrept,*)'Warning: INDATA: mismatch in no. of species'
    WRITE(ncrept,*)'Global value:'
    WRITE(ncrept,9100)nspcmx
    WRITE(ncrept,*)'Required value in chemical data file:'
    WRITE(ncrept,9100)nspec
    WRITE(ncrept,*)'Chemical data file value takes precedence'
    WRITE(ncrept,*)
  END IF
  WRITE(ncrept,*)'List of species:'
  WRITE(ncrept,*)'  No.  Symbol         Mol. Mass      Lewis no.'
  DO jspec = 1,nspec
    WRITE(ncrept,'(I5,3X,A10,3X,1PE12.4,3X,1PE12.4)')  &
        jspec,spcsym(jspec),wmolar(jspec),clewis(jspec)
  END DO
  WRITE(ncrept,*)

! THERMODYNAMIC DATA
  WRITE(ncrept,*)'Species thermodynamic data:'
  WRITE(ncrept,'("  Reference pressure: ",1PE12.4)')prefgb
  WRITE(ncrept,*)' Spec.  No of T intervals   ',  &
      'Interval   T low       T high       No of coeffs'
  DO jspec = 1,nspec
    ic = 1
    WRITE(ncrept,'(I5,6X,I5,9X,I5,8X,2(1PE12.4),I8)') jspec,ntint(jspec),  &
        ic,tintlo(ic,jspec),tinthi(ic,jspec),ncofcp(ic,jspec)
    DO ic = 2,ntint(jspec)
      WRITE(ncrept,'(25X,I5,8X,2(1PE12.4),I8)')  &
          ic,tintlo(ic,jspec),tinthi(ic,jspec),ncofcp(ic,jspec)

    END DO
  END DO
  WRITE(ncrept,*)'Cp coeffs by mass'
  WRITE(ncrept,*)' Spec.  T int.  Coeff no.  Coeff.'
  DO jspec = 1,nspec
    DO ic = 1,ntint(jspec)
      jc = 1
      WRITE(ncrept,'(I5,2X,I5,5X,I5,4X,1PE15.7)')  &
          jspec,ic,jc,amascp(jc,ic,jspec)
      DO jc = 2,ncofcp(ic,jspec)
        WRITE(ncrept,'(17X,I5,4X,1PE15.7)')jc,amascp(jc,ic,jspec)
      END DO
    END DO
  END DO

  WRITE(ncrept,*)
  WRITE(ncrept,*)'Mass-specific Cp, Enthalpy, Entropy;', '  Molar Gibbs fn.:'
  WRITE(ncrept,*)' Spec.  T int.  Temp.       Cp',  &
      '          Enthalpy    Entropy     Molar Gibbs'
  DO jspec = 1,nspec
    DO ic = 1,ntint(jspec)
      DO jcp = 1,2

!       TEMPERATURE
        IF(jcp == 1)ttemp(1) = tintlo(ic,jspec)
        IF(jcp == 2)ttemp(1) = tinthi(ic,jspec)

!       MASS-SPECIFIC CP
        fornow = amascp(ncpoly(ic,jspec),ic,jspec)
        DO jc = ncpom1(ic,jspec),1,-1
          fornow = fornow*ttemp(1) + amascp(jc,ic,jspec)
        END DO
        ttemp(2) = fornow

!       MASS-SPECIFIC ENTHALPY
        fornow = amasch(ncpoly(ic,jspec),ic,jspec)
        DO jc = ncpom1(ic,jspec),1,-1
          fornow = fornow*ttemp(1) + amasch(jc,ic,jspec)
        END DO
        fornow = amasch(ncenth(ic,jspec),ic,jspec) + fornow*ttemp(1)
        ttemp(3) = fornow

!       MASS-SPECIFIC ENTROPY
        fornow = amascs(ncpoly(ic,jspec),ic,jspec)
        DO jc = ncpom1(ic,jspec),2,-1
          fornow = fornow*ttemp(1) + amascs(jc,ic,jspec)
        END DO
        fornow = amascs(ncenpy(ic,jspec),ic,jspec) + fornow*ttemp(1)  &
            + amascs(1,ic,jspec)*LOG(ttemp(1))
        ttemp(4) = fornow

!       MOLAR GIBBS FUNCTION
!       ACTUALLY GIBBS/(R^0 T) WITH PRESSURE TERM
        fornow = amolgb(ncpoly(ic,jspec),ic,jspec)
        DO jc = ncpom1(ic,jspec),1,-1
          fornow = amolgb(jc,ic,jspec) + fornow*ttemp(1)
        END DO
        fornow = amolgb(ncenth(ic,jspec),ic,jspec) /ttemp(1)  &
            - amolgb(ncenpy(ic,jspec),ic,jspec) *LOG(ttemp(1))  &
            - fornow
        ttemp(5) = fornow

        IF(jcp == 1)THEN
          IF(ic == 1)THEN
            WRITE(ncrept,'(I5,2X,I5,X,"l",X,5(1PE12.4))')  &
                jspec,ic,(ttemp(jc),jc=1,5)
          ELSE
            WRITE(ncrept,'(7X,I5,X,"l",X,5(1PE12.4))') ic,(ttemp(jc),jc=1,5)
            DO jc = 1,5
              IF(ABS(ttold(jc)-ttemp(jc)) > ABS(tttol*ttemp(jc)))THEN
                WRITE(ncrept,*)'Warning: INDATA: Mismatched thermo data'
                WRITE(ncrept,'(I7,1PE12.4)')jc,ttemp(jc)
              END IF
            END DO
          END IF
        ELSE
          WRITE(ncrept,'(7X,I5,X,"h",X,5(1PE12.4))') ic,(ttemp(jc),jc=1,5)
        END IF

        IF(jcp == 2)THEN
          DO jc = 1,5
            ttold(jc) = ttemp(jc)
          END DO
        END IF

      END DO
    END DO
  END DO
  WRITE(ncrept,*)

! REACTION MECHANISM
! STEP LIST
  WRITE(ncrept,*)'Reaction mechanism:'
  WRITE(ncrept,*)'  Number of steps:'
  WRITE(ncrept,'(I5)')nstep
  IF(nstep /= nstpmx)THEN
    WRITE(ncrept,*)'Warning: mismatch in number of steps:'
    WRITE(ncrept,9200)nstep,nstpmx
  END IF
  DO jstep = 1,nstep

    WRITE(strstp,'(I5)')jstep
    istrc1 = 1
    istrc2 = LEN(strstp) + 3
    strout(istrc1:istrc2) = strstp//'   '
    DO jspec = 1,nrslen(jstep)
      streac = spcsym(nrspec(jspec,jstep))
      istrc1 = istrc2 + 1
      istrc2 = istrc1 + LEN(streac)
      strout(istrc1:istrc2) = streac
      istrc1 = istrc2 + 1
      istrc2 = istrc1
      strout(istrc1:istrc2) = '+'
    END DO
    IF(mblist(jstep) > 0)THEN
      streac = bdysym(mblist(jstep))
      istrc1 = istrc2 + 1
      istrc2 = istrc1 + LEN(streac)
      strout(istrc1:istrc2) = streac
    ELSE
      istrc2 = istrc2 - 1
    END IF
    straro = ' => '
    IF(mglist(jstep) > 0)straro = ' == '
    istrc1 = istrc2 + 1
    istrc2 = istrc1 + LEN(straro)
    strout(istrc1:istrc2) = straro
    DO jspec = 1,nsslen(jstep)
      jcp = 0
      DO kspec = 1,nrslen(jstep)
        IF(nrspec(kspec,jstep) == nsspec(jspec,jstep))THEN
          jcp = jcp + 1
        END IF
      END DO
      jcp = nint(diffmu(jspec,jstep)) + jcp
      IF(jcp > 0)THEN
        IF(jcp > 1)THEN
          WRITE(strcof,'(I1)')jcp
          istrc1 = istrc2 + 1
          istrc2 = istrc1 + LEN(strcof)
          strout(istrc1:istrc2) = strcof
        END IF
        streac = spcsym(nsspec(jspec,jstep))
        istrc1 = istrc2 + 1
        istrc2 = istrc1 + LEN(streac)
        strout(istrc1:istrc2) = streac
        istrc1 = istrc2 + 1
        istrc2 = istrc1
        strout(istrc1:istrc2) = '+'
      END IF
    END DO
    IF(mblist(jstep) > 0)THEN
      streac = bdysym(mblist(jstep))
      istrc1 = istrc2 + 1
      istrc2 = istrc1 + LEN(streac)
      strout(istrc1:istrc2) = streac
    ELSE
      istrc2 = istrc2 - 1
    END IF

    WRITE(ncrept,'(A)')strout(1:istrc2)

  END DO

  WRITE(ncrept,*)
  WRITE(ncrept,*)'Reaction parameters A, n, E:'
  DO jstep = 1,nstep
    WRITE(ncrept,'(I5,3(2X,1PE12.4))') jstep,(rparam(jcp,jstep),jcp=1,3)
  END DO

  IF(nbody > 0)THEN
    WRITE(ncrept,*)
    WRITE(ncrept,*)'Third body efficiencies:'
    DO kspec = 1,nbody
      WRITE(ncrept,'(I5,3X,A10)')kspec,bdysym(kspec)
      DO jspec = 1,nspec
        WRITE(ncrept,'(I5,3X,A10,1PE12.4)')  &
            jspec,spcsym(jspec),effy3b(jspec,kspec)
      END DO
    END DO
  END IF

  IF(nlind > 0)THEN
    WRITE(ncrept,*)
    WRITE(ncrept,*)'Lindemann parameters:'
    DO jstep = 1,nstep
      IF(mllist(jstep) /= 0)THEN
        WRITE(ncrept,'(I5,4(2X,1PE12.4))')  &
            jstep,(rclind(jcp,mllist(jstep)),jcp=1,4)
      END IF
    END DO
  END IF

! RSC 26-MAY-2023 EXTENDED TROE PARAMETERS
  IF(ntroe > 0)THEN
    WRITE(ncrept,*)
    WRITE(ncrept,*)'Troe parameters:'
    DO jstep = 1,nstep
      IF(mtlist(jstep) /= 0)THEN
        WRITE(ncrept,'(I5,6(2X,1PE12.4))')  &
            jstep,(rctroe(jcp,mtlist(jstep)),jcp=1,6)
        WRITE(ncrept,'(5X,3F12.4,5F7.3)') (rctroe(jcp,mtlist(jstep)),jcp=7,14)
      END IF
    END DO
  END IF

  IF(nsrif > 0)THEN
    WRITE(ncrept,*)
    WRITE(ncrept,*)'SRI parameters:'
    DO jstep = 1,nstep
      IF(mslist(jstep) /= 0)THEN
        WRITE(ncrept,'(I5,3(2X,1PE12.4))')  &
            jstep,(rcsrif(jcp,mslist(jstep)),jcp=1,3)
        WRITE(ncrept,'(5X,5(2X,1PE12.4))') (rcsrif(jcp,mslist(jstep)),jcp=4,8)
      END IF
    END DO
  END IF

! RSC 26-MAY-2023 OTHER PARAMETERS
  IF(nothr > 0)THEN
    WRITE(ncrept,*)
    WRITE(ncrept,*)'Other parameters:'
    DO jstep = 1,nstep
      IF(molist(jstep) /= 0)THEN
        WRITE(ncrept,'(I5,3(2X,1PE12.4))')  &
            jstep,(rcothr(jcp,molist(jstep)),jcp=1,3)
      END IF
    END DO
  END IF

! RSC 27-SEP-2024 PLOG PARAMETERS
  IF(nplog > 0)THEN
    WRITE(ncrept,*)
    WRITE(ncrept,*)'PLOG parameters:'
    DO jstep = 1,nstep
      IF(mplist(jstep) /= 0)THEN
        DO jlplog = 1, ncplog(mplist(jstep))
          WRITE(ncrept,'(2I5,4(2X,1PE12.4))')  &
            jstep,jlplog,(rcplog(jcp,jlplog,mplist(jstep)),jcp=1,4)
        END DO
      END IF
    END DO
  END IF

  WRITE(ncrept,*)
  WRITE(ncrept,*)'End of chemical data'
  WRITE(ncrept,*)'--------------------'
  WRITE(ncrept,*)
  WRITE(ncrept,9000)cldash

! =============================================================================

! CLOSE THE REPORT FILE
  CLOSE(ncrept)

! =============================================================================

END IF

! =============================================================================

! END OF REPORTING OF CHEMICAL DATA

! =============================================================================


RETURN

! FORMATS FOR OUTPUT OF INITIAL DATA
9000  FORMAT(a79)
9100  FORMAT(3I6)
9200  FORMAT(' Actual (NSPEC) = ',i5,2X,'Max (NSPCMX) = ',i5)

END SUBROUTINE chmrep
