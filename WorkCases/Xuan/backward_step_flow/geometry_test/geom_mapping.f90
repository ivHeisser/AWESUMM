  PROGRAM main
    USE global
    IMPLICIT NONE
    INTEGER :: ng(dim), i, idim, j, nwlt, shift
    REAL (pr) :: coord_min(dim), coord_max(dim)
    REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: xx
    REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: x0, y0

    ng = (/256,128/)
    coord_min = (/-3.1938, 0.00000001/)             !#  XMIN, YMIN, ZMIN, etc
    coord_max = (/3.0862, 3.1415926/)                !#  XMAX, YMAX, ZMAX, etc

    ALLOCATE(xx(maxval(ng(1:dim)+1),dim))
    IF ( dim .EQ. 2) THEN 
       nwlt=(ng(1)+1)*(ng(2)+1)
       ALLOCATE(x(nwlt,dim))
       ALLOCATE(x0(ng(1)+1,ng(2)+1),y0(ng(1)+1,ng(2)+1))
    ELSE IF ( dim .EQ. 3) THEN 
       nwlt=(ng(1)+1)*(ng(2)+1)*(ng(3)+1)
       ALLOCATE(x(nwlt,dim))
    END IF

    DO idim=1,dim
      DO i=1,ng(idim)+1
        xx(i,idim) = coord_min(idim) + (coord_max(idim) - coord_min(idim))/ng(idim)*(i-1)
      END DO
    END DO

    IF ( dim .EQ. 2) THEN 
    DO j=1,ng(2)+1
      DO i=1,ng(1)+1
        shift = (i-1)*(ng(2)+1)
        x(shift+j,1) = xx(i,1)
        x(shift+j,2) = xx(j,2)
      END DO
    END DO
    END IF

    x(:,1:dim) = user_mapping(nwlt)

    IF ( dim .EQ. 2) THEN 
      DO j=1,ng(2)+1
        DO i=1,ng(1)+1
          shift = (i-1)*(ng(2)+1)
          x0(i,j) = x(shift+j,1)
          y0(i,j) = x(shift+j,2)
        END DO
      END DO
    END IF

    open ( unit=7, form='formatted', file='xy.xyz', status='unknown' )
    write(7,*) ng(1:dim)+1
    write(7,'(5(e15.7))') (( x0(i,j), i=1,ng(1)+1), j=1,ng(2)+1), (( y0(i,j), i=1,ng(1)+1), j=1,ng(2)+1)

    open ( unit=8, form='unformatted', file='xy_bi.xyz', status='unknown' )
    write(8) ng(1:dim)+1
    write(8) (( x0(i,j), i=1,ng(1)+1), j=1,ng(2)+1), (( y0(i,j), i=1,ng(1)+1), j=1,ng(2)+1)

  END 
