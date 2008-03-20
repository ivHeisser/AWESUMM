PROGRAM main
  USE precision
  USE threedobject

  IMPLICIT NONE
  INTEGER :: dimen,n
  LOGICAL, DIMENSION(1000000) :: lp
  LOGICAL :: wrt_flag
  REAL(pr), DIMENSION(3,1000000) :: xp
  INTEGER :: count,nx,ny,nz,ix,iy,iz,i,j,k
  REAL(pr) xmin,xmax,ymin,ymax,zmin,zmax,dx,dy,dz
  CHARACTER (LEN=256) :: geometry_name, file_name
  INTEGER :: div = 3

  ! Use the first argument as the input file name if it exists
!  IF( iargc() >= 1 ) THEN
!     CALL getarg( 1, geometry_name )
!  ELSE
!     WRITE(*,'("ERROR: need to provide name for the casefile")')
!     STOP
!  END IF
  dimen = 3
  PRINT *,'temp' //slash // 'temp.nfo'
  OPEN (UNIT=130,FILE='temp' //slash // 'temp.nfo',FORM='formatted',STATUS= &
  'old')
  READ (UNIT=130,FMT='(A20)') geometry_name
  CLOSE (UNIT=130)
  file_name = TRIM(geometry_name)
  PRINT*,'Using input file:',TRIM(geometry_name), TRIM(file_name)
  count = 0
  xmin = -1
  xmax =  1
  ymin = -1
  ymax =  1
  zmin = -1
  zmax =  1
  nx   =  20
  ny   =  20
  IF (dimen==2) THEN
     nz   =   1
  ELSE
     nz   =  20
  END IF
  n = (nx+1)*(ny+1)*(nz+1)
  dx = (xmax-xmin)/REAL(nx)
  dy = (ymax-ymin)/REAL(ny)
  dz = (zmax-zmin)/REAL(nz)
  count = 0
  wrt_flag = .TRUE.
  lp = .FALSE.
  xp=0

!  CALL initgeom(xp,dimen,n,file_name)

   PRINT *, 'HERE 0:',dimen, file_name

  CALL initgeom(dimen,file_name)
  
   PRINT *, 'HERE 1:',dimen, file_name

  count = 0
  DO iy = 0,ny
     DO ix = 0,nx
        DO iz = 0,nz
            count = count + 1
            xp(1,count) = xmin + dx * ix
            xp(2,count) = ymin + dy * iy
            xp(3,count) = zmin + dz * iz
         END DO
      END DO
   END DO
     
  CALL surface(xp,dimen,n,lp,wrt_flag,file_name)!lp=.FALSE. -> point out, lp=.TRUE. -> point in
                                                   !wrt_flag = .FALSE. does not write points to the file
           
!         END DO
!      END DO
!   END DO

!PRINT *,xp(1),xp(2),xp(3)
!PRINT *,yp(1),yp(2),yp(3)
  CALL clean_the_memory
  PRINT *,'main is done'
  PAUSE

END PROGRAM main
