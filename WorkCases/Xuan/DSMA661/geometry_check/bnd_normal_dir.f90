  PROGRAM main
    IMPLICIT NONE
    REAL(8) , ALLOCATABLE, DIMENSION(:,:) :: array
    REAL(8) :: normal_dir(2), teng_dir(2)
    INTEGER :: n, io, ii, i, imin

    n = 0 
    io = 0
    ii = 0
    OPEN(531, FILE='bnd_coords.dat', STATUS='OLD', FORM='FORMATTED', READONLY, POSITION='REWIND', IOSTAT=io)
    IF (io /= 0) THEN
       print *, 'io = ', io
       !CALL error( 'Error occurs when opening bnd_coords.dat' ) 
       STOP
    END IF
    READ(531,'(I8)') n
    print *, 'Reading coords for boundaries, num of points read from coord data file is: ', n
    ALLOCATE(array(0:(n+1),2))

    DO WHILE(io == 0)
      ii = ii+1
      READ(531,*,IOSTAT=io) array(ii,1:2)
    END DO
    IF ((ii-1)/=n) STOP !CALL error( 'n_coords is not equal to actual number of coord points!' ) 
    CLOSE(531, STATUS='KEEP')
    array(0,:) = array(n,:)
    array(n+1,:) = array(1,:)

    print *, 'check ...'
    OPEN(531, FILE='bnd_normal.dat', STATUS='UNKNOWN')
    WRITE(531, '(A)') 'variables="x","y"'
    OPEN(532, FILE='bnd_teng.dat', STATUS='UNKNOWN')
    WRITE(532, '(A)') 'variables="x","y"'
    imin = MINLOC(array(1:n,1),DIM=1)
    print *, 'imin = ', imin 
    DO i = 1, n
      normal_dir(1:2) = normal_dir_bnd_coords(i, n, array(1:n,:))
      WRITE(531,'(2(E18.7E3))') array(i,1:2) + normal_dir(1:2) * sqrt(sum((array(i-1,1:2)-array(i+1,1:2))**2, dim=1))*1.0e-1
      IF (i .GT. imin) THEN ! upper surface
         teng_dir(1) =   normal_dir(2)
         teng_dir(2) = - normal_dir(1)
      ELSE ! lower surface including trailing and leading edges
         teng_dir(1) = - normal_dir(2)
         teng_dir(2) =   normal_dir(1)
      END IF 
      WRITE(532,'(2(E18.7E3))') array(i,1:2) + teng_dir(1:2) * sqrt(sum((array(i-1,1:2)-array(i+1,1:2))**2, dim=1))*1.0e-1
    END DO

    CLOSE(531, STATUS='KEEP')
    CLOSE(532, STATUS='KEEP')

  CONTAINS

  FUNCTION normal_dir_bnd_coords (i, n, array)
    IMPLICIT NONE
    INTEGER :: i, n, imin
    REAL(8) , DIMENSION (n,2), INTENT(IN) :: array
    REAL(8) , DIMENSION (0:(n+1),2) :: array_
    REAL(8) , DIMENSION (2) :: normal_dir_bnd_coords
    REAL(8)  :: deriv, floor
    REAL(8)  :: x1, x2, x3, y1, y2, y3

    floor = 1e-12

    !IF(prd(1) == 1) THEN !periodicity in x-dir
       array_(0,:) = array(n,:)
       array_(n+1,:) = array(1,:)
       array_(1:n,:) = array(1:n,:)
       x1 = array_(i-1,1)
       x2 = array_(i,1)
       x3 = array_(i+1,1)
       y1 = array_(i-1,2)
       y2 = array_(i,2)
       y3 = array_(i+1,2)
       !deriv = (2.0_pr*x2-(x2+x3))/(x1-x2)/(x1-x3)*y1 + (2.0_pr*x2-(x1+x3))/(x2-x1)/(x2-x3)*y2 + (2.0_pr*x2-(x1+x2))/(x3-x1)/(x3-x2)*y3
       IF (x3-x1 .GE. 0.0) THEN
         deriv = (y3-y1)/max((x3-x1),floor)
       ELSE IF (x3-x1 .LT. 0.0) THEN
         deriv = (y3-y1)/min((x3-x1),floor)
       END IF
    !ELSE 
    !   CALL error('O-grid is used. Periodicity is required in azimuthal direction.')
    !END IF

    imin = MINLOC(array(:,1),DIM=1)
    IF (i .GT. imin) THEN ! upper surface
       normal_dir_bnd_coords(1) = 1.0/sqrt(1.0+deriv**2)*(-deriv)
       normal_dir_bnd_coords(2) = 1.0/sqrt(1.0+deriv**2)
    ELSE IF (i .GT. 1 .AND. i .LT. imin) THEN ! lower surface
       normal_dir_bnd_coords(1) = 1.0/sqrt(1.0+deriv**2)*deriv
       normal_dir_bnd_coords(2) = -1.0/sqrt(1.0+deriv**2)
    ELSE IF (i .EQ. 1) THEN ! trailing edge
       normal_dir_bnd_coords(1) = abs(1.0/sqrt(1.0+deriv**2)*(-deriv))
       normal_dir_bnd_coords(2) = 1.0/sqrt(1.0+deriv**2)
    ELSE IF (i .EQ. imin) THEN ! leading edge
       normal_dir_bnd_coords(1) = -abs(1.0/sqrt(1.0+deriv**2)*deriv)
       normal_dir_bnd_coords(2) = -1.0/sqrt(1.0+deriv**2)
    END IF
    
  END FUNCTION normal_dir_bnd_coords

  END
