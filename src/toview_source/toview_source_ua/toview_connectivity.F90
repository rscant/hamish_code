SUBROUTINE build_vertex_connectivity
  USE toview_common
  IMPLICIT NONE

! Local variables only (all shared data comes from toview_common)
  !INTEGER :: jcell, kvert, jlevl
  INTEGER :: hsize, hmask
  !INTEGER :: jpoint, jvert
  INTEGER :: slot, probes
  INTEGER, PARAMETER :: i8 = selected_int_kind(18)
  INTEGER, PARAMETER :: i4 = selected_int_kind(9)


  INTEGER(i8) :: ix, iy, iz, h
  REAL(8)     :: hmin
  REAL(8)     :: halfcx, halfcy, halfcz
  REAL(8)     :: xv, yv, zv

  INTEGER(i8), ALLOCATABLE :: hix(:), hiy(:), hiz(:)
  INTEGER(i4), ALLOCATABLE :: hval(:)
  LOGICAL,     ALLOCATABLE :: hused(:)

! CELL TYPE
!ictype = 11
  ictype = 12

  IF(iproc == 0)THEN
! CELL SIZES
   DO jlevl = 1,nlevl
     hcsize(jlevl) = half*hcsize(jlevl-1)
   END DO
  END IF
! Vertex sign table 
    vsign(1,1) = -1.0D0
    vsign(2,1) = -1.0D0
    vsign(3,1) = -1.0D0
    vsign(1,2) =  1.0D0
    vsign(2,2) = -1.0D0
    vsign(3,2) = -1.0D0
    vsign(1,3) =  1.0D0
    vsign(2,3) =  1.0D0
    vsign(3,3) = -1.0D0
    vsign(1,4) = -1.0D0
    vsign(2,4) =  1.0D0
    vsign(3,4) = -1.0D0
    vsign(1,5) = -1.0D0
    vsign(2,5) = -1.0D0
    vsign(3,5) =  1.0D0
    vsign(1,6) =  1.0D0
    vsign(2,6) = -1.0D0
    vsign(3,6) =  1.0D0
    vsign(1,7) =  1.0D0
    vsign(2,7) =  1.0D0
    vsign(3,7) =  1.0D0
    vsign(1,8) = -1.0D0
    vsign(2,8) =  1.0D0
    vsign(3,8) =  1.0D0

! Quantisation scale
    jlevl = MAXVAL(nlevel(1:ncell))
    jlevl = MIN(jlevl, nlevmx)
    hmin  = hcsize(jlevl)

! Hash table sizing
    hsize = 1
    DO WHILE (hsize < 16*ncell)
      hsize = hsize*2
    END DO
    hmask = hsize - 1

    ALLOCATE(hix(hsize), hiy(hsize), hiz(hsize), hval(hsize), hused(hsize))
    hused = .FALSE.

    jpoint = 0
    jvert  = 0

    DO jcell = 1, ncell
      jlevl = nlevel(jcell)
      halfcx = 0.5D0*hcsize(jlevl)
      halfcy = halfcx
      halfcz = halfcx

      IF (zgphyr < celtol) THEN
        halfcz = 0.5D0*hcsize(nblevl)
        IF (ygphyr < celtol) halfcy = halfcz
      END IF

      DO kvert = 1, 8
        xv = xcentr(jcell) + vsign(1,kvert)*halfcx
        yv = ycentr(jcell) + vsign(2,kvert)*halfcy
        zv = zcentr(jcell) + vsign(3,kvert)*halfcz

        ix = NINT(xv/hmin, KIND=i8)
        iy = NINT(yv/hmin, KIND=i8)
        iz = NINT(zv/hmin, KIND=i8)

        h = ix*6364136223846793005_i8 + &
            iy*1442695040888963407_i8 + &
            iz*2862933555777941757_i8

        slot = IAND(INT(h, KIND=i4), hmask) + 1
        probes = 0

        DO
          probes = probes + 1
          IF (probes > hsize) STOP 'Hash table overflow'

          IF (.NOT. hused(slot)) THEN
            jpoint = jpoint + 1
            points(:,jpoint) = (/xv, yv, zv/)
            hused(slot) = .TRUE.
            hix(slot) = ix
            hiy(slot) = iy
            hiz(slot) = iz
            hval(slot) = jpoint-1
            jvert = jvert + 1
            icnect(jvert) = hval(slot)
            EXIT

          ELSEIF (hix(slot)==ix .AND. hiy(slot)==iy .AND. hiz(slot)==iz) THEN
            jvert = jvert + 1
            icnect(jvert) = hval(slot)
            EXIT

          ELSE
            slot = slot + 1
            IF (slot > hsize) slot = 1
          END IF
        END DO
      END DO
    END DO

    DEALLOCATE(hix, hiy, hiz, hval, hused)

    npoint = jpoint
    nvert  = jvert

END SUBROUTINE build_vertex_connectivity
