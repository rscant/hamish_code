SUBROUTINE toview_write
  USE toview_common
  IMPLICIT NONE

!Collapsed writer: pvtu header/piece/footer + vtu for current iproc.
 IF (iproc .EQ. 0) THEN
! NUMBER OF PROCESSORS (MINUS ONE)
    nrprm1 = nrproc - 1

! SPECIES STRINGS
  DO jspec = 1, nspec
    WRITE(pnspec,'(I2.2)')jspec
    specsc(jspec) = '         Scalars="Species'//pnspec//'"'
    specpc(jspec) = '      Scalars="Species'//pnspec//'"'
    specnm(jspec) = '           Name="Species'//pnspec//'"'
    specpm(jspec) = '        Name="Species'//pnspec//'"'
  END DO

! BUILD THE FILENAME FOR THE PARALLEL FILE
     fnpvue = pnpvue//pnflag//pnpvtu
     lnpvue = lppvue + 4 + lppvtu

! WRITE THE HEADER TO THE PARALLEL FILE
  OPEN(UNIT=ncpvue,FILE=fnpvue,STATUS='NEW',FORM='FORMATTED')
   WRITE(ncpvue,'(A)')'<VTKFile type="PUnstructuredGrid">'
   WRITE(ncpvue,'(A)')'  <PUnstructuredGrid GhostLevel="0">'

! WRITE THE FILE INFORMATION TO THE PARALLEL FILE
   WRITE(ncpvue,*)'   <PCellData'
   WRITE(ncpvue,*)'     Vectors="Velocity"'
   WRITE(ncpvue,*)'     Scalars="Density"'
!    WRITE(NCPVUE,*)'     Scalars="Energy"'
!    DO JSPEC = 1, NSPEC  Scalars="Energy"'
!      WRITE(NCPVUE,'(A)')SPECPC(JSPEC)gy"'
!    ENDDOTE(NCPVUE,'(A)')SPECPC(JSPEC)gy"'
   WRITE(ncpvue,*)'   >'
   WRITE(ncpvue,*)'     <PDataArray'
   WRITE(ncpvue,*)'       NumberOfComponents="3"'
   WRITE(ncpvue,*)'       type="Float32"'
   WRITE(ncpvue,*)'       Name="Velocity"'
   WRITE(ncpvue,*)'       format="ascii"'
   WRITE(ncpvue,*)'     >'
   WRITE(ncpvue,*)'     </PDataArray>'
   WRITE(ncpvue,*)'     <PDataArray'
   WRITE(ncpvue,*)'       type="Float32"'
   WRITE(ncpvue,*)'       Name="Density"'
   WRITE(ncpvue,*)'       format="ascii"'
   WRITE(ncpvue,*)'     >'
   WRITE(ncpvue,*)'     </PDataArray>'
   WRITE(ncpvue,*)'     <PDataArray'
   WRITE(ncpvue,*)'       type="Float32"'
   WRITE(ncpvue,*)'       Name="Energy"'
   WRITE(ncpvue,*)'       format="ascii"'
   WRITE(ncpvue,*)'     >'
   WRITE(ncpvue,*)'     </PDataArray>'
   WRITE(ncpvue,*)'     <PDataArray'
   WRITE(ncpvue,*)'       type="Float32"'
   WRITE(ncpvue,*)'       Name="Temperature"'
   WRITE(ncpvue,*)'       format="ascii"'
   WRITE(ncpvue,*)'     >'
   WRITE(ncpvue,*)'     </PDataArray>'
   WRITE(ncpvue,*)'     <PDataArray'
   WRITE(ncpvue,*)'       type="Float32"'
   WRITE(ncpvue,*)'       Name="Pressure"'
   WRITE(ncpvue,*)'       format="ascii"'
   WRITE(ncpvue,*)'     >'
   WRITE(ncpvue,*)'     </PDataArray>'
   DO jspec = 1, nspec
     WRITE(ncpvue,*)'     <PDataArray'
     WRITE(ncpvue,*)'       type="Float32"'
     WRITE(ncpvue,'(A)')specpm(jspec)
     WRITE(ncpvue,*)'       format="ascii"'
     WRITE(ncpvue,*)'     >'
     WRITE(ncpvue,*)'     </PDataArray>'
   END DO
   WRITE(ncpvue,*)'   </PCellData>'
   WRITE(ncpvue,*)'   <PPoints>'
   WRITE(ncpvue,*)'     <PDataArray NumberOfComponents="3"'
   WRITE(ncpvue,*)'                 type="Float32"'
   WRITE(ncpvue,*)'                 format="ascii"'
   WRITE(ncpvue,*)'     >'
   WRITE(ncpvue,*)'     </PDataArray>'
   WRITE(ncpvue,*)'   </PPoints>'
 END IF

fnview = pnview//pnproc//pnflag//pnxvtu
lnview = lpview + 6 + 4 + lpxvtu

! WRITE THE FILENAME TO THE PARALLEL FILE
 aline = '    <Piece Source="'//fnview(1:lnview)//'"/>'
 WRITE(ncpvue,'(A)')aline
! CONVERT TO PRIMITIVE VARIABLES
 DO jcell = 1, ncell
   urun(1,jcell) = urun(1,jcell)/drun(jcell)
   urun(2,jcell) = urun(2,jcell)/drun(jcell)
   urun(3,jcell) = urun(3,jcell)/drun(jcell)
   erun(jcell) = erun(jcell)/drun(jcell)
   DO jspec = 1, nspec
     yrun(jspec,jcell) = yrun(jspec,jcell)/drun(jcell)
   END DO
 END DO

! FILTER THE QUANTITIES
 DO jcell = 1,ncell
   IF(ABS(urun(1,jcell)) < utol)urun(1,jcell) = zero
   IF(ABS(urun(2,jcell)) < utol)urun(2,jcell) = zero
   IF(ABS(urun(3,jcell)) < utol)urun(3,jcell) = zero
   IF(ABS(prun(jcell)) < ptol)prun(jcell) = zero
   DO jspec = 1, nspec
     IF(ABS(yrun(jspec,jcell)) < ytol)yrun(jspec,jcell) = zero
   END DO
 END DO

! WRITE THE VIEW FILE
 OPEN(UNIT=ncview,FILE=fnview,STATUS='NEW',FORM='FORMATTED')
   WRITE(ncview,*)'<VTKFile type="UnstructuredGrid">'
   WRITE(ncview,*)'  <UnstructuredGrid>'
   WRITE(ncview,*)'    <Piece'
   WRITE(ncview,*)'      NumberOfPoints="',npoint,'"'
   WRITE(ncview,*)'      NumberOfCells="',ncell,'"'
   WRITE(ncview,*)'    >'
   WRITE(ncview,*)'      <CellData'
   WRITE(ncview,*)'        Vectors="Velocity"'
   WRITE(ncview,*)'        Scalars="Density"'
!  WRITE(NCVIEW,*)'        Scalars="Energy"'
!  DO JSPEC = 1, NSPEC     Scalars="Energy"'
!    WRITE(NCVIEW,'(A)')SPECSC(JSPEC)nergy"'
!  ENDDOTE(NCVIEW,'(A)')SPECSC(JSPEC)nergy"'
  WRITE(ncview,*)'      >'
  WRITE(ncview,*)'        <DataArray'
  WRITE(ncview,*)'          NumberOfComponents="3"'
  WRITE(ncview,*)'          type="Float32"'
  WRITE(ncview,*)'          Name="Velocity"'
  WRITE(ncview,*)'          format="ascii"'
  WRITE(ncview,*)'        >'
  WRITE(ncview,'(9(1PE12.4))')  &
      (urun(1,jcell),urun(2,jcell),urun(3,jcell),jcell = 1,ncell)
  WRITE(ncview,*)'        </DataArray>'
  WRITE(ncview,*)'        <DataArray'
  WRITE(ncview,*)'          type="Float32"'
  WRITE(ncview,*)'          Name="Density"'
  WRITE(ncview,*)'          format="ascii"'
  WRITE(ncview,*)'        >'
  WRITE(ncview,'(9(1PE12.4))')(drun(jcell),jcell = 1,ncell)
  WRITE(ncview,*)'        </DataArray>'
  WRITE(ncview,*)'        <DataArray'
  WRITE(ncview,*)'          type="Float32"'
  WRITE(ncview,*)'          Name="Energy"'
  WRITE(ncview,*)'          format="ascii"'
  WRITE(ncview,*)'        >'
  WRITE(ncview,'(9(1PE12.4))')(erun(jcell),jcell = 1,ncell)
  WRITE(ncview,*)'        </DataArray>'
  WRITE(ncview,*)'        <DataArray'
  WRITE(ncview,*)'          type="Float32"'
  WRITE(ncview,*)'          Name="Temperature"'
  WRITE(ncview,*)'          format="ascii"'
  WRITE(ncview,*)'        >'
  WRITE(ncview,'(9(1PE12.4))')(trun(jcell),jcell = 1,ncell)
  WRITE(ncview,*)'        </DataArray>'
  WRITE(ncview,*)'        <DataArray'
  WRITE(ncview,*)'          type="Float32"'
  WRITE(ncview,*)'          Name="Pressure"'
  WRITE(ncview,*)'          format="ascii"'
  WRITE(ncview,*)'        >'
  WRITE(ncview,'(9(1PE12.4))')(prun(jcell),jcell = 1,ncell)
  WRITE(ncview,*)'        </DataArray>'
 DO jspec = 1, nspec
   WRITE(ncview,*)'        <DataArray'
   WRITE(ncview,*)'          type="Float32"'
   WRITE(ncview,'(A)')specnm(jspec)
   WRITE(ncview,*)'          format="ascii"'
   WRITE(ncview,*)'        >'
   WRITE(ncview,'(9(1PE12.4))')(yrun(jspec,jcell),jcell = 1,ncell)
   WRITE(ncview,*)'        </DataArray>'
 END DO
  WRITE(ncview,*)'      </CellData>'
  WRITE(ncview,*)'      <Points>'
  WRITE(ncview,*)'        <DataArray NumberOfComponents="3"'
  WRITE(ncview,*)'                   type="Float32"'
  WRITE(ncview,*)'                   format="ascii"'
  WRITE(ncview,*)'        >'
 DO jpoint = 1, npoint
   WRITE(ncview,'(3(1PE12.4))')(points(jcomp,jpoint),jcomp=1,3)
 END DO
  WRITE(ncview,*)'        </DataArray>'
  WRITE(ncview,*)'      </Points>'
  WRITE(ncview,*)'      <Cells>'
  WRITE(ncview,*)'        <DataArray type="Int32"'
  WRITE(ncview,*)'                   Name="connectivity"'
  WRITE(ncview,*)'                   format="ascii"'
  WRITE(ncview,*)'        >'
  WRITE(ncview,'(8I8)')(icnect(jvert),jvert=1,nvert)
  WRITE(ncview,*)'        </DataArray>'
  WRITE(ncview,*)'        <DataArray type="Int32"'
  WRITE(ncview,*)'                   Name="offsets"'
  WRITE(ncview,*)'                   format="ascii"'
  WRITE(ncview,*)'        >'
  WRITE(ncview,'(8I8)')(jcell*8,jcell=1,ncell)
  WRITE(ncview,*)'        </DataArray>'
  WRITE(ncview,*)'        <DataArray type="UInt8"'
  WRITE(ncview,*)'                   Name="types"'
  WRITE(ncview,*)'                   format="ascii"'
  WRITE(ncview,*)'        >'
  WRITE(ncview,'(42I3)')(ictype,jcell=1,ncell)
  WRITE(ncview,*)'        </DataArray>'
  WRITE(ncview,*)'      </Cells>'
  WRITE(ncview,*)'    </Piece>'
  WRITE(ncview,*)'  </UnstructuredGrid>'
  WRITE(ncview,*)'</VTKFile>'

CLOSE(ncview)

! =============================================================================

! CHECK FOR LAST PASS
IF (iproc .EQ. nrprm1) THEN

! ACTIONS ON LAST PASS
! --------------------

! WRITE THE FOOTER TO THE PARALLEL FILE
  WRITE(ncpvue,'(A)')'  </PUnstructuredGrid>'
  WRITE(ncpvue,'(A)')'</VTKFile>'

  CLOSE(ncpvue)
END IF

END SUBROUTINE toview_write
