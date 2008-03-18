! Module for finding geometry of object and generating points outside object

MODULE threedobject

! Uses module precision to normalize precision in each subroutine

  USE precision
  IMPLICIT NONE
  CHARACTER*1, PARAMETER, PUBLIC :: slash = '/'                     ! folder organization
  PRIVATE
  INTEGER, PARAMETER :: max_vector_length = 10000           ! maximum vector length
  INTEGER, PARAMETER :: max_isect_length = 50               ! maximum number of intersections
  INTEGER, PARAMETER :: num_points = 200                    ! number of points to outline object
  INTEGER, PARAMETER :: datasize =  120000                    ! size for data storage
  INTEGER, PARAMETER :: datasize2 =  120000                   ! size for large data storage
  TYPE, PRIVATE :: line
  CHARACTER*150 :: l                                     ! single line representation
  END TYPE line
  TYPE(line), PRIVATE, POINTER :: data_lines(:)             ! array of data lines
  TYPE(line), PRIVATE, POINTER :: par_lines(:)              ! array of parameter lines
  TYPE(line), PRIVATE :: inoroutdata(datasize)              ! array of points and intersection data
  TYPE(line), PRIVATE :: geomisectdata(datasize)            ! interesection data
  TYPE(line), PRIVATE :: bsplinedata(datasize)              ! spline outline
  TYPE(line), PRIVATE :: linedata(datasize)                 ! line outline
  TYPE(line), PRIVATE :: cirarcdata(datasize)               ! circular arc outline
  TYPE(line), PRIVATE :: bsplinedata2(datasize)             ! bspline curve data
  TYPE(line), PRIVATE :: bsplinedata3(datasize)             ! check backward trace of curve
  TYPE(line), PRIVATE :: bsplinecoeff(datasize)             ! coefficients of cubic equation for bspline and paramater data
  TYPE(line), PRIVATE :: polynomialdata2(datasize)          ! polynomial data
  TYPE(line), PRIVATE :: redun(datasize)                    ! redundancy checker
  TYPE(line), PRIVATE :: trimline2(datasize)                ! trimline temporary data
  TYPE(line), PRIVATE :: bsplinesurfdata(datasize)          ! temporary bsplinesurface data
  TYPE(line), PRIVATE :: bsplinesurfdata2(datasize)         ! bsplinesurf.txt data
  TYPE(line), PRIVATE :: bsplinesurfdataold(datasize)       ! old bsplinesurface data to check for duplicate data
  TYPE(line), PRIVATE :: rlinestore(datasize)               ! check to see if geometry is already defined
  TYPE(line), PRIVATE :: rgeomstore(datasize)               ! check to see if geometry is already defined
  INTEGER, PRIVATE, POINTER :: table(:)                     ! hash table for parameter number
  REAL(pr), PRIVATE :: temp(datasize)                       ! temp file
  REAL(pr), PRIVATE :: thetax                               ! random rotation of x-y-z axes about x-axis for arbitrary ray intersection
  REAL(pr), PRIVATE :: psiy                                 ! random rotation of x-y-z axes about y-axis for arbitrary ray intersection
  REAL(pr), PRIVATE :: alphaz                               ! random rotation of x-y-z axes about z-axis for arbitrary ray intersection
  INTEGER, PRIVATE :: redunline                             ! redundancy line to be written to
  INTEGER, PRIVATE :: n234                                  ! integer for tracking bsplinesurf.txt data
  INTEGER, PRIVATE :: n232, n233, n523, n525, n528, nt, n529! integers for tracking placements in arrays
  INTEGER, PRIVATE :: nrotlines                             ! number of different rotation axes for objects
  INTEGER, PRIVATE :: linedatapoint                         ! keeps track of linedata array position
  INTEGER, PRIVATE :: cirarcdatapoint                       ! keeps track of cirarcdata array position
  INTEGER, PRIVATE :: gtie                                  ! global tie
  INTEGER, PRIVATE :: gtie2                                 ! Keeps track of whether geometry needs to be reinitialized
  INTEGER, PRIVATE :: gtie3                                 ! Keeps track of non rotational discrepancies in intersections
  INTEGER, PRIVATE :: gtiegt                                ! In data greater than this means inside
  INTEGER, PRIVATE :: gtielt                                ! In data less than this means outside
  INTEGER, PRIVATE :: gtiergt                               ! In rotation data greater than this means inside
  INTEGER, PRIVATE :: gtierlt                               ! In rotation data less than this means outside
  INTEGER, PRIVATE :: tiebreaker                            ! keeps track of number of times tie happens
  INTEGER, PRIVATE :: tiebreakerr                           ! keeps track of number of times tie happens for rotation
  INTEGER, PRIVATE :: rotation                              ! rotation = 1 for rotation entity, rotation = 0 otherwise
  REAL(pr), PRIVATE :: rots,rotf                            ! starting radians and ending radians of rotation
  INTEGER, PRIVATE :: linerot                               ! determines whether line is axis of rotation or not
  REAL(pr), PRIVATE :: wline(3)                             ! unit vector of axis of rotation
  REAL(pr), PRIVATE :: axisrot(2,3),Srot(3,3)               ! axis of rotation and rotation matrix
  REAL(pr), PRIVATE :: drot(3)                              ! unit vector of axis of rotation
  REAL(pr), PRIVATE :: trotmax(50),trotmin(50)              ! parametric value of rotation line at surface plane
  REAL(pr), PRIVATE :: tol22=1e-12_pr                       ! global tolerance
  REAL(pr), PRIVATE :: tolrndf = 3e-8_pr                    ! roundoff error for points coming in
  REAL(pr), PRIVATE :: rotmat(3,3)                          ! rotation matrix to rotate axes for arbitrary ray intersections
  REAL(pr), PRIVATE :: rotmatinv(3,3)                       ! rotation matrix inverse to rotate axes to initial orientations
  REAL(pr), DIMENSION(datasize2,max_isect_length), &         ! intersection points are stored to prevent the algorithm
  PRIVATE :: xisect1,yisect1,zisect1,xisect2,yisect2,zisect2! from finding the same intersection point multiple times
!   REAL(pr), DIMENSION(datasize2,max_isect_length), &
!   PRIVATE :: xisectpt, yisectpt, zisectpt, xisectpt2, yisectpt2, zisectpt2
  REAL(pr), DIMENSION(datasize2,max_isect_length), &
  PRIVATE :: risect1,risect2                                ! intersections along rotation line

  ! Allocated array sizes for IGS file storage
  INTEGER, PRIVATE :: data_lines_size, par_lines_size, table_size

  ! Global boundary variables
  REAL(pr), SAVE :: xmaxo(3,100), xmino(3,100)

  INTEGER, PRIVATE :: objects

  ! Cubic coefficients for b-spline curve
  REAL(pr), DIMENSION(max_vector_length), PRIVATE :: axarr,ayarr,bxarr,byarr, &
  cxarr,cyarr,dxarr,dyarr,sum4arr,azarr,bzarr,czarr,dzarr

  ! Determine whether to print statements to show the program is running properly
  LOGICAL, PRIVATE :: analyzing = .FALSE.
  LOGICAL, PRIVATE :: analyzing2 = .FALSE.
  LOGICAL, PRIVATE :: analyzing3 = .TRUE.

  PUBLIC :: surface, initgeom, clean_the_memory

  CONTAINS

  ! Subroutine for finding different geometric boundaries
! SUBROUTINE surface (xp,yp,zp,np,lp,wrt_flag,file_local)


 SUBROUTINE initgeom (dimen,file_local)
!!$ SUBROUTINE initgeom (xp,dimen,np,file_local)
! if wrt_flag == .TRUE. then do what you do, save points in file,
! if wrt_flag == .FALSE. do not write file, return logical array of points,
! such that if lp(i)=.TRUE., point is inside or on the boundary

    ! Normalize precision in subroutine
    USE precision
    IMPLICIT NONE


    ! np is the number of points generated by the program that is
    ! using threedobject

    INTEGER, INTENT(IN) :: dimen
    INTEGER, PARAMETER :: np = 1
!!$    INTEGER, INTENT(IN) :: dimen , np

    ! file_local is the name of the IGES file (with extension .igs)

    CHARACTER (LEN=256), INTENT(IN) :: file_local

    ! xp is the array of points on the x-axis
    ! yp is the array of points on the y-axis
    ! zp is the array of points on the z-axis
    ! xp(n),yp(n),zp(n) is a point in 3D where n is an integer
!!$
    REAL(pr), DIMENSION(3,np) :: xp = 0.0
!!$    REAL(pr), DIMENSION(3,np), INTENT (INOUT) :: xp

    ! tol is the variable for the error assigned to the global box
    ! perturbation is the amount that each point is changed if number of
    ! intersections in different directions are inconclusive
    REAL(pr) :: tol,perturbation

    ! isect is the intersection of the ray with the object in the positive x-,y-, or z-direction
    ! isect2 is the intersection of the ray with the object in the negative x-,y-, or z-direction
    ! isect3 is the intersection of the ray with the object in the positive x-,y-, or z-direction
    ! isect4 is the intersection of the ray with the object in the negative x-,y-, or z-direction
    ! isect3 and isect4 are along a different axis from isect and isect2

    INTEGER,DIMENSION(np) :: isect,isect2,isect3,isect4

    ! i, i3, i4, i5, i6, i7, i8 are integers for loops
    ! ios determines the end of a data file
    ! geom determines if the outline of an object is generted (1 = outline)
    ! k and l are used for loops regarding the xp,yp,and zp arrays
    ! extrude is used to store whether the object was created using extrusion rather than rotation
    ! rnumcount makes sure the file random.txt isn't read too long
    INTEGER :: i,geom,tie,ios,bound,rnumcount,rnumcount2

    ! num_data stores the number of lines in the IGS file
    ! num_par stores the number of parameter lines in the IGS file
    ! tracking3 was used in twodobject
    ! n1 stores np
    ! w3 was used in twodobject
    ! redun2 was used in twodobject
    ! isect3dn stores number of intersections in x-, y-, and z-directions
    ! each pair is in the positive and negative directions respectively
    INTEGER :: n1,isect3d(np),isect3d2(np),isect3d3(np),isect3d4(np), &
    isect3d5(np),isect3d6(np)

    ! r stores data read from data files
    ! P determines the position of the entity read in the IGES file
    ! PSTORE stores the last position read to compare with a new position

    CHARACTER :: r*80,P*4,PSTORE*4,answer*1

    ! The pnt array is a point in three dimensional space on a plane
    ! The normal is the normal to that plane
    ! direction is the reference direction along the plane
    ! bspline stores points on a bspline surface (For use in future application)

    REAL(pr) :: xpstore(3,np),xpstore2(3,np),pointstore(3,np)
    REAL(pr) :: rotpoints(3,np)

    ! The IGES file name being analyzed is stored in case.igs.inp
    ! The integer used for geom determines whether to find the outline or
    ! the points surrounding the object (1 = outline, 0 = points outside)

    wline(1) = 0.0_pr
    wline(2) = 0.0_pr
    wline(3) = 1.0_pr
    tol = 0.001_pr
    n232 = 0; n233 = 0; n523 = 0; n525 = 0; n528 = 0; nt = 0; n234 = 0;
    linedatapoint = 1
    cirarcdatapoint = 1
    redunline = 1
    n1 = np
    linerot = 0
    drot = 0
    isect = 0
    isect2 = 0
    isect3 = 0
    isect4 = 0
    trotmax = 1e12_pr
    trotmin = -1e12_pr
    xpstore2 = xp
    rnumcount = 0
    rnumcount2 = 0
    gtie2 = 0

    IF (dimen==2) THEN
       xp(3,:) = 0.01
    END IF
!     perturbation = 1e-4

    thetax = 0.0_pr
    OPEN (UNIT=28,FILE='temp'//slash//'random.txt',IOSTAT=ios)
    READ (UNIT=28,FMT='(I4)',IOSTAT=ios) rnumcount2
    DO WHILE (rnumcount<=rnumcount2 .OR. ios/=0)
       rnumcount = rnumcount + 1
       CALL RANDOM_NUMBER(thetax)
       CALL RANDOM_NUMBER(psiy)
       CALL RANDOM_NUMBER(alphaz)
       IF (ios/=0 .OR. rnumcount >= rnumcount2 .OR. rnumcount >= 1000) THEN
          ios = 0
          CLOSE(UNIT=28)
          OPEN (UNIT=28,FILE='temp'//slash//'random.txt',STATUS='REPLACE')
       END IF
    END DO
    WRITE (UNIT=28,FMT='(I4)') rnumcount
    CLOSE (UNIT=28)

    IF (analyzing) THEN
       PRINT *, 'reading ...', 'geometry'//slash//TRIM(file_local)//'.inp'
    END IF

!!$    ! case.inp is the file's geometry
!!$    OPEN(111,FILE='geometry'//slash//TRIM(file_local)//'.inp',FORM='formatted', &
!!$    STATUS='old')
!!$    READ (111,'(I1)') geom
!!$    CLOSE(111)
    geom = 0

    IF (analyzing) THEN
       PRINT *,'geom ',geom,' 85'
    END IF

    OPEN (UNIT=28,FILE='temp'//slash//'answer.txt',STATUS='REPLACE')
    CLOSE (UNIT=28)

    ! Resetting inoroutdata and inorout to be written to in
    ! following subroutines

    OPEN (UNIT=20,FILE='temp'//slash//'inoroutdata.txt',STATUS='REPLACE')
    CLOSE (UNIT=20)

    ! Geometry file for outside points of 3-dimensional object is replaced to store new data
    IF (geom==0) THEN
       OPEN (UNIT=10,FILE='geometry'//slash//TRIM(file_local) //'.geom', &
       STATUS='REPLACE')
       WRITE (UNIT=10,FMT=101)
       CLOSE (UNIT=10)
    END IF

    ! Maximum and minimum x and y points are stored
!    IF (geom==0) THEN
!       OPEN (UNIT=29,FILE='temp'//slash//TRIM(file_local) //'.gbx')
!       READ (UNIT=29,FMT='(E16.9,1x,E16.9,1x,E16.9,1x,E16.9)') xmino(1,objects),xmino(2,objects),xmaxo(1,objects),xmaxo(2,objects)
!       CLOSE (UNIT=29)
!    END IF

    ! Temporary files are replaced to store new data

!     OPEN (UNIT=123,FILE='temp'//slash//'bsplinedata.txt',STATUS='NEW')
!     CLOSE (UNIT=123)
!     OPEN (UNIT=127,FILE='temp'//slash//'Linedata.txt',STATUS='NEW')
!     CLOSE (UNIT=127)
!     OPEN (UNIT=28,FILE='temp' //slash// 'bsplinesurf.txt',STATUS='REPLACE')
!     CLOSE (UNIT=28)
    OPEN (UNIT=271,FILE='temp'//slash//'inside.txt',STATUS='REPLACE')
    CLOSE (UNIT=271)
!     OPEN (UNIT=524,FILE='temp'//slash//'bsplinedata2.txt',STATUS='REPLACE')
!     CLOSE (UNIT=524)
    OPEN (UNIT=526,FILE='temp'//slash//'polynomialdata2.txt',STATUS='REPLACE')
    CLOSE (UNIT=526)
!     OPEN (UNIT=528,FILE='temp'//slash//'cirarcdata.txt',STATUS='NEW')
!     CLOSE (UNIT=528)
    OPEN (UNIT=529,FILE='temp'//slash//'cirarcdata2.txt',STATUS='REPLACE')
    CLOSE (UNIT=529)
    OPEN (UNIT=32,FILE='temp'//slash//'linerot.txt',STATUS='REPLACE')
    CLOSE (UNIT=32)
    OPEN (UNIT=32,FILE='temp'//slash//'rotmat.txt',STATUS='REPLACE')
    CLOSE (UNIT=32)
    OPEN (UNIT=35,FILE='temp'//slash//'bsplinesurfdat.txt',STATUS='REPLACE')
    CLOSE (UNIT=35)
    OPEN (UNIT=91,FILE='geometry'//slash//'tie2d.txt',STATUS='REPLACE')
    CLOSE (UNIT=91)
!     OPEN(39,FILE='geometry'//slash//TRIM(file_local)//'.splinebox', &
!     STATUS='REPLACE')
!     CLOSE(39)

    ! Geometry file for 3-dimensional data is replaced to store new data
    OPEN (UNIT=29,FILE='geometry'//slash//'inorout3d.txt',STATUS='OLD')
    CLOSE (UNIT=29)
    OPEN (UNIT=33,FILE='geometry'//slash//'inorout3dtie.txt',STATUS='OLD')
    CLOSE (UNIT=33)

    ! Subroutine is called to allocate memory
    CALL read_into_memory ('geometry'//slash//TRIM(file_local))
    IF (analyzing) THEN
       PRINT *,'num_data ',data_lines_size,' num_par ',par_lines_size
    END IF

    ! P and PSTORE generate a position that will always be less than
    ! the first position found

    tie=n1+1
    gtie = 0
    gtie2 = 0
    gtie3 = 0

    DO i=1,n1
       IF (xp(1,i)<0) THEN
          xp(1,i) = xp(1,i) + tolrndf
       ELSE
          xp(1,i) = xp(1,i) - tolrndf
       END IF
       IF (xp(2,i)<0) THEN
          xp(2,i) = xp(2,i) + tolrndf
       ELSE
          xp(2,i) = xp(2,i) - tolrndf
       END IF
       IF (xp(3,i)<0) THEN
          xp(3,i) = xp(3,i) + tolrndf
       ELSE
          xp(3,i) = xp(3,i) - tolrndf
       END IF
    END DO

    xpstore = xp
    perturbation = 0

    ! Using IGS data to generate points outside object until all points have been verified
    DO WHILE (tie.GT.0)

       objects = 0
       xmaxo = -1e8_pr
       xmino = 1e8_pr

!        OPEN (UNIT=28,FILE='temp' //slash// 'bsplinesurf.txt',STATUS='REPLACE')
!        CLOSE (UNIT=28)
       OPEN (UNIT=271,FILE='temp'//slash//'inside.txt',STATUS='REPLACE')
       CLOSE (UNIT=271)
!        OPEN (UNIT=524,FILE='temp'//slash//'bsplinedata2.txt',STATUS='REPLACE')
!        CLOSE (UNIT=524)
       OPEN (UNIT=526,FILE='temp'//slash//'polynomialdata2.txt', &
       STATUS='REPLACE')
       CLOSE (UNIT=526)
!        OPEN (UNIT=528,FILE='temp'//slash//'cirarcdata.txt',STATUS='REPLACE')
!        CLOSE (UNIT=528)
       OPEN (UNIT=529,FILE='temp'//slash//'cirarcdata2.txt',STATUS='REPLACE')
       CLOSE (UNIT=529)
       OPEN (UNIT=32,FILE='temp'//slash//'linerot.txt',STATUS='OLD')
       CLOSE (UNIT=32)
       OPEN (UNIT=32,FILE='temp'//slash//'rotmat.txt',STATUS='REPLACE')
       CLOSE (UNIT=32)
       OPEN (UNIT=35,FILE='temp'//slash//'bsplinesurfdat.txt',STATUS='REPLACE')
       CLOSE (UNIT=35)
!        OPEN(39,FILE='geometry'//slash//TRIM(file_local)//'.splinebox', &
!        STATUS='REPLACE')
!        CLOSE(39)

       ! Initializing variables
       tol = 0.001_pr
       n232 = 0; n233 = 0; n523 = 0; n525 = 0; n528 = 0; nt = 0; n529 = 0
       linedatapoint = 1
       cirarcdatapoint = 1
       redunline = 1
       n1 = np
       linerot = 0
       drot = 0
       isect = 0
       isect2 = 0
       isect3 = 0
       isect4 = 0
       trotmax = 1e12_pr
       trotmin = -1e12_pr
       xisect1 = 1e12
       yisect1 = 1e12
       zisect1 = 1e12
       xisect2 = 1e12
       yisect2 = 1e12
       zisect2 = 1e12

       rotation = 0
       nrotlines = 0

       IF (tie==n1+1) THEN
          tie=0
          isect3d  = 0
          isect3d2 = 0
          isect3d3 = 0
          isect3d4 = 0
          isect3d5 = 0
          isect3d6 = 0
       END IF

       CALL RANDOM_NUMBER(thetax)
       CALL RANDOM_NUMBER(psiy)
       CALL RANDOM_NUMBER(alphaz)

       thetax=2.0_pr*ACOS(-1.0_pr)*thetax
       psiy=2.0_pr*ACOS(-1.0_pr)*psiy
       alphaz=2.0_pr*ACOS(-1.0_pr)*alphaz
       IF (tie==0) THEN
          thetax=0.0_pr
          psiy=0.0_pr
          alphaz=0.0_pr
!           perturbation = perturbation + 1e-3_pr*(xp(1,2)-xp(1,1)+xp(2,2)-xp(2,1) &
!           +xp(3,2)-xp(3,1))/3.0_pr
!           IF (tie>0) THEN
!              pointstore = xp
!              xp(:,tie) = xp(:,tie) + perturbation
!           END IF
       END IF
       rotmat(1,1)=COS(alphaz)*COS(psiy)
       rotmat(1,2)=-COS(psiy)*SIN(alphaz)
       rotmat(1,3)=SIN(psiy)
       rotmat(2,1)=COS(thetax)*SIN(alphaz)+COS(alphaz)*SIN(thetax)*SIN(psiy)
       rotmat(2,2)=COS(alphaz)*COS(thetax)-SIN(alphaz)*SIN(thetax)*SIN(psiy)
       rotmat(2,3)=-COS(psiy)*SIN(thetax)
       rotmat(3,1)=SIN(alphaz)*SIN(thetax)-COS(alphaz)*COS(thetax)*SIN(psiy)
       rotmat(3,2)=COS(alphaz)*SIN(thetax)+COS(thetax)*SIN(alphaz)*SIN(psiy)
       rotmat(3,3)=COS(thetax)*COS(psiy)

       rotmatinv(1,1)=COS(alphaz)*COS(psiy)
       rotmatinv(1,2)=COS(thetax)*SIN(alphaz)+COS(alphaz)*SIN(thetax)*SIN(psiy)
       rotmatinv(1,3)=SIN(alphaz)*SIN(thetax)-COS(alphaz)*COS(thetax)*SIN(psiy)
       rotmatinv(2,1)=-COS(psiy)*SIN(alphaz)
       rotmatinv(2,2)=COS(alphaz)*COS(thetax)-SIN(alphaz)*SIN(thetax)*SIN(psiy)
       rotmatinv(2,3)=COS(alphaz)*SIN(thetax)+COS(thetax)*SIN(alphaz)*SIN(psiy)
       rotmatinv(3,1)=SIN(psiy)
       rotmatinv(3,2)=-COS(psiy)*SIN(thetax)
       rotmatinv(3,3)=COS(thetax)*COS(psiy)

       pointstore = xp
       rotpoints=MATMUL(rotmat,pointstore)
       xp=rotpoints
       IF (tie>0) THEN
          isect3d(tie)  = 0
          isect3d2(tie) = 0
          isect3d3(tie) = 0
          isect3d4(tie) = 0
          isect3d5(tie) = 0
          isect3d6(tie) = 0
          IF (analyzing2) PRINT *,'tie = ',tie,'                                         335'
          IF (analyzing) THEN
             PRINT *,'xp(tie) = ',xp(1,tie),' yp(tie) = ',xp(2,tie),' zp(tie) = ', &
             xp(3,tie),'     337'
             PRINT *,'originals = ',xpstore(1,tie),xpstore(2,tie),xpstore(3,tie)
             PRINT *,'rotmat = ',rotmat(1,1),rotmat(1,2),rotmat(1,3)
             PRINT *,'         ',rotmat(2,1),rotmat(2,2),rotmat(2,3)
             PRINT *,'         ',rotmat(3,1),rotmat(3,2),rotmat(3,3),'      340'
          END IF
       END IF
       P='   0'
       PSTORE=P

       ! This section is for analyzing the geometry to create a bounding box
       ! around the object

       bound = 1
       DO i=1,par_lines_size
          r=par_lines(i)%l

          ! Rotation entity is checked for
          IF (r(1:3)=='120' .AND. tie==0) THEN
             objects = objects + 1
             PSTORE = r(69:72)
             P = PSTORE
             rotation = 1
             CALL rotate(r,P,xp,n1,geom,tie, &
             isect,isect2,isect3,isect4,bound)
          END IF
          IF (r(1:3)=='120' .AND. tie>0 .AND. gtie3==0) THEN
             objects = objects + 1
             PSTORE = r(69:72)
             P = PSTORE
             rotation = 1
             CALL rotate(r,P,xp(:,tie),1,geom,1, &
             isect(tie),isect2(tie),isect3(tie),isect4(tie),bound)
          END IF
          rotation = 0
       END DO

       DO i=1,par_lines_size
          r=par_lines(i)%l

          ! Spline surface entity is checked for
          IF (r(1:3)=='128' .AND. tie==0) THEN
             objects = objects + 1
             PSTORE = r(69:72)
             P = PSTORE
             CALL bsplinesurf(r,P,xp,n1,isect3d,isect3d2,isect3d3, &
             isect3d4,isect3d5,isect3d6,isect3,isect4,tie,bound)
          END IF
          IF (r(1:3)=='128' .AND. tie>0) THEN
             objects = objects + 1
             PSTORE = r(69:72)
             P = PSTORE
             CALL bsplinesurf(r,P,xp(:,tie),1,isect3d(tie), &
             isect3d2(tie),isect3d3(tie),isect3d4(tie),isect3d5(tie), &
             isect3d6(tie),isect3(tie),isect4(tie),1,bound)
          END IF
       END DO


!        IF (r(1:3)=='143') THEN
!           PSTORE=r(69:72)
!           CALL surfbound(r,file_local,pnt,normal,direction,bspline,P,xp,yp,zp,n1,geom,lp,wrt_flag, &
!                          tie)
!        ELSEIF (r(1:3)=='102') THEN
!           tracking3 = tracking3 + 1
!           IF (tracking3 == 2) THEN
!              PSTORE = r(69:72)
!              tracking3 = 0
!              rotation = 0
!              CALL bound(r,file_local,P,xp,yp,zp,n1,geom,lp,wrt_flag,tie)
!           END IF
!           rotation = 0

    END DO !while

    xp = xpstore2


    ! Stops the Matlab program
    answer = '0'
    OPEN (UNIT=28,FILE='temp'//slash//'answer.txt')
    WRITE (UNIT=28,FMT='(A1)') answer
    CLOSE (UNIT=28)
    ! Replaces the global box file with the max and min points
    OPEN (UNIT=29,FILE='temp'//slash//TRIM(file_local)//'.gbx')
    WRITE (UNIT=29,FMT='(E16.9,1x,E16.9,1x,E16.9,1x,E16.9)') &
    xmino(1,objects)-tol*ABS(xmino(1,objects)),xmino(2,objects)-tol* &
    ABS(xmino(2,objects)),xmaxo(1,objects)+tol*ABS(xmaxo(1,objects)), &
    xmaxo(2,objects)+tol*ABS(xmaxo(2,objects))
    CLOSE (UNIT=29)

101 FORMAT (A80)

 END SUBROUTINE initgeom


 SUBROUTINE surface (xp,dimen,np,lp,wrt_flag,file_local)
! if wrt_flag == .TRUE. then do what you do, save points in file,
! if wrt_flag == .FALSE. do not write file, return logical array of points,
! such that if lp(i)=.TRUE., point is inside or on the boundary

    ! Normalize precision in subroutine
    USE precision
    IMPLICIT NONE


    ! np is the number of points generated by the program that is
    ! using threedobject

    INTEGER, INTENT(IN) :: dimen,np
    LOGICAL, DIMENSION(np), INTENT(INOUT) :: lp
    LOGICAL, INTENT(IN) :: wrt_flag

    ! file_local is the name of the IGES file (with extension .igs)

    CHARACTER (LEN=256), INTENT(IN) :: file_local

    ! xp is the array of points on the x-axis
    ! yp is the array of points on the y-axis
    ! zp is the array of points on the z-axis
    ! xp(n),yp(n),zp(n) is a point in 3D where n is an integer

    REAL(pr), INTENT(INOUT), DIMENSION(3,np) :: xp

    ! tol is the variable for the error assigned to the global box
    ! perturbation is the amount that each point is changed if number of
    ! intersections in different directions are inconclusive
    REAL(pr) :: tol, perturbation

    ! isect is the intersection of the ray with the object in the positive x-,y-, or z-direction
    ! isect2 is the intersection of the ray with the object in the negative x-,y-, or z-direction
    ! isect3 is the intersection of the ray with the object in the positive x-,y-, or z-direction
    ! isect4 is the intersection of the ray with the object in the negative x-,y-, or z-direction
    ! isect3 and isect4 are along a different axis from isect and isect2

    INTEGER,DIMENSION(np) :: isect,isect2,isect3,isect4

    ! i, i3, i4, i5, i6, i7, i8 are integers for loops
    ! ios determines the end of a data file
    ! geom determines if the outline of an object is generted (1 = outline)
    ! k and l are used for loops regarding the xp,yp,and zp arrays
    ! extrude is used to store whether the object was created using extrusion rather than rotation
    ! rnumcount makes sure the file random.txt isn't read too long
    INTEGER :: i,geom,tie,k,l,i3,ios,bound,rnumcount,rnumcount2

    ! num_data stores the number of lines in the IGS file
    ! num_par stores the number of parameter lines in the IGS file
    ! tracking3 was used in twodobject
    ! n1 stores np
    ! w3 was used in twodobject
    ! redun2 was used in twodobject
    ! isect3dn stores number of intersections in x-, y-, and z-directions
    ! each pair is in the positive and negative directions respectively
    INTEGER :: n1,isect3d(np),isect3d2(np),isect3d3(np),isect3d4(np), &
    isect3d5(np),isect3d6(np),in1(np),in2(np),in3(np),in4(np),in5(np),in6(np), &
    in1r(np),in2r(np),in3r(np),in4r(np)

    ! r stores data read from data files
    ! P determines the position of the entity read in the IGES file
    ! PSTORE stores the last position read to compare with a new position

    CHARACTER :: r*80,P*4,PSTORE*4,answer*1

    ! The pnt array is a point in three dimensional space on a plane
    ! The normal is the normal to that plane
    ! direction is the reference direction along the plane
    ! bspline stores points on a bspline surface (For use in future application)

    REAL(pr) :: xpstore(3,np),xpstore2(3,np),pointstore(3,np)
    REAL(pr) :: rotpoints(3,np)

    ! The IGES file name being analyzed is stored in case.igs.inp
    ! The integer used for geom determines whether to find the outline or
    ! the points surrounding the object (1 = outline, 0 = points outside)

    wline(1) = SQRT(3.0_pr)/3.0_pr
    wline(2) = SQRT(3.0_pr)/3.0_pr
    wline(3) = SQRT(3.0_pr)/3.0_pr
    tol = 0.001_pr
    n232 = 0; n233 = 0; n523 = 0; n525 = 0; n528 = 0; nt = 0; n234 = 0;
    linedatapoint = 1
    cirarcdatapoint = 1
    redunline = 1
    n1 = np
    linerot = 0
    drot = 0
    isect = 0
    isect2 = 0
    isect3 = 0
    isect4 = 0
    trotmax = 1e12_pr
    trotmin = -1e12_pr
    xpstore2 = xp
    rnumcount = 0
    rnumcount2 = 0

    IF (dimen==2) THEN
       xp(3,:) = 0.01
    END IF
    perturbation = 0

    thetax = 0.0_pr
    OPEN (UNIT=28,FILE='temp'//slash//'random.txt',IOSTAT=ios)
    READ (UNIT=28,FMT='(I4)',IOSTAT=ios) rnumcount2
    DO WHILE (rnumcount<=rnumcount2 .OR. ios/=0)
       rnumcount = rnumcount + 1
       CALL RANDOM_NUMBER(thetax)
       CALL RANDOM_NUMBER(psiy)
       CALL RANDOM_NUMBER(alphaz)
       IF (ios/=0 .OR. rnumcount >= rnumcount2 .OR. rnumcount >= 1000) THEN
          ios = 0
          CLOSE(UNIT=28)
          OPEN (UNIT=28,FILE='temp'//slash//'random.txt',STATUS='REPLACE')
       END IF
    END DO
    WRITE (UNIT=28,FMT='(I4)') rnumcount
    CLOSE (UNIT=28)

!!$    IF (analyzing) THEN
!!$       PRINT *, 'reading ...', 'geometry'//slash//TRIM(file_local)//'.inp'
!!$    END IF

!!$    ! case.inp is the file's geometry
!!$    OPEN(111,FILE='geometry'//slash//TRIM(file_local)//'.inp',FORM='formatted', &
!!$    STATUS='old')
!!$    READ (111,'(I1)') geom
!!$    CLOSE(111)
    geom = 0

    IF (analyzing) THEN
       PRINT *,'geom ',geom,' 85'
    END IF

    OPEN (UNIT=28,FILE='temp'//slash//'answer.txt',STATUS='REPLACE')
    CLOSE (UNIT=28)

    ! Resetting inoroutdata and inorout to be written to in
    ! following subroutines

    OPEN (UNIT=20,FILE='temp'//slash//'inoroutdata.txt',STATUS='REPLACE')
    CLOSE (UNIT=20)

    ! Geometry file for outside points of 3-dimensional object is replaced to store new data
    IF (geom==0) THEN
       OPEN (UNIT=10,FILE='geometry'//slash//TRIM(file_local) //'.geom', &
       STATUS='REPLACE')
       WRITE (UNIT=10,FMT=101)
       CLOSE (UNIT=10)
    END IF

    ! Maximum and minimum x and y points are stored
!    IF (geom==0) THEN
!       OPEN (UNIT=29,FILE='temp'//slash//TRIM(file_local) //'.gbx')
!       READ (UNIT=29,FMT='(E16.9,1x,E16.9,1x,E16.9,1x,E16.9)') xmino(1,objects),xmino(2,objects),xmaxo(1,objects),xmaxo(2,objects)
!       CLOSE (UNIT=29)
!    END IF

    ! Temporary files are replaced to store new data

!     OPEN (UNIT=123,FILE='temp'//slash//'bsplinedata.txt',STATUS='NEW')
!     CLOSE (UNIT=123)
!     OPEN (UNIT=127,FILE='temp'//slash//'Linedata.txt',STATUS='NEW')
!     CLOSE (UNIT=127)
!     OPEN (UNIT=28,FILE='temp' //slash// 'bsplinesurf.txt',STATUS='REPLACE')
!     CLOSE (UNIT=28)
    OPEN (UNIT=271,FILE='temp'//slash//'inside.txt',STATUS='REPLACE')
    CLOSE (UNIT=271)
!     OPEN (UNIT=524,FILE='temp'//slash//'bsplinedata2.txt',STATUS='REPLACE')
!     CLOSE (UNIT=524)
    OPEN (UNIT=526,FILE='temp'//slash//'polynomialdata2.txt',STATUS='REPLACE')
    CLOSE (UNIT=526)
!     OPEN (UNIT=528,FILE='temp'//slash//'cirarcdata.txt',STATUS='NEW')
!     CLOSE (UNIT=528)
    OPEN (UNIT=529,FILE='temp'//slash//'cirarcdata2.txt',STATUS='REPLACE')
    CLOSE (UNIT=529)
    OPEN (UNIT=32,FILE='temp'//slash//'linerot.txt',STATUS='REPLACE')
    CLOSE (UNIT=32)
    OPEN (UNIT=32,FILE='temp'//slash//'rotmat.txt',STATUS='REPLACE')
    CLOSE (UNIT=32)
    OPEN (UNIT=35,FILE='temp'//slash//'bsplinesurfdat.txt',STATUS='REPLACE')
    CLOSE (UNIT=35)
    OPEN (UNIT=91,FILE='geometry'//slash//'tie2d.txt',STATUS='REPLACE')
    CLOSE (UNIT=91)
!     OPEN(39,FILE='geometry'//slash//TRIM(file_local)//'.splinebox', &
!     STATUS='REPLACE')
!     CLOSE(39)

    ! Geometry file for 3-dimensional data is replaced to store new data
    OPEN (UNIT=29,FILE='geometry'//slash//'inorout3d.txt',STATUS='REPLACE')
    CLOSE (UNIT=29)
    OPEN (UNIT=33,FILE='geometry'//slash//'inorout3dtie.txt',STATUS='REPLACE')
    CLOSE (UNIT=33)

    ! P and PSTORE generate a position that will always be less than
    ! the first position found

    tie=n1+1
    in1=0
    in2=0
    in3=0
    in4=0
    in5=0
    in6=0
    in1r=0
    in2r=0
    in3r=0
    in4r=0
    gtie = 0
    gtie3 = 0
    gtiegt = 1
    gtielt = 1
    gtiergt = 2
    gtierlt = 1

    DO i=1,n1
       IF (xp(1,i)<0) THEN
          xp(1,i) = xp(1,i) + tolrndf
       ELSE
          xp(1,i) = xp(1,i) - tolrndf
       END IF
       IF (xp(2,i)<0) THEN
          xp(2,i) = xp(2,i) + tolrndf
       ELSE
          xp(2,i) = xp(2,i) - tolrndf
       END IF
       IF (xp(3,i)<0) THEN
          xp(3,i) = xp(3,i) + tolrndf
       ELSE
          xp(3,i) = xp(3,i) - tolrndf
       END IF
    END DO

    xpstore = xp
    tiebreaker = 0
    tiebreakerr = 0

    ! Using IGS data to generate points outside object until all points have been verified
    DO WHILE (tie.GT.0)

       objects = 0

!        OPEN (UNIT=28,FILE='temp' //slash// 'bsplinesurf.txt',STATUS='REPLACE')
!        CLOSE (UNIT=28)
       OPEN (UNIT=271,FILE='temp'//slash//'inside.txt',STATUS='REPLACE')
       CLOSE (UNIT=271)
!        OPEN (UNIT=524,FILE='temp'//slash//'bsplinedata2.txt',STATUS='REPLACE')
!        CLOSE (UNIT=524)
       OPEN (UNIT=526,FILE='temp'//slash//'polynomialdata2.txt', &
       STATUS='REPLACE')
       CLOSE (UNIT=526)
!        OPEN (UNIT=528,FILE='temp'//slash//'cirarcdata.txt',STATUS='REPLACE')
!        CLOSE (UNIT=528)
       OPEN (UNIT=529,FILE='temp'//slash//'cirarcdata2.txt',STATUS='REPLACE')
       CLOSE (UNIT=529)
       OPEN (UNIT=32,FILE='temp'//slash//'linerot.txt',STATUS='REPLACE')
       CLOSE (UNIT=32)
       OPEN (UNIT=32,FILE='temp'//slash//'rotmat.txt',STATUS='REPLACE')
       CLOSE (UNIT=32)
       OPEN (UNIT=35,FILE='temp'//slash//'bsplinesurfdat.txt',STATUS='REPLACE')
       CLOSE (UNIT=35)
!        OPEN(39,FILE='geometry'//slash//TRIM(file_local)//'.splinebox', &
!        STATUS='REPLACE')
!        CLOSE(39)

       ! Initializing variables
       tol = 0.001_pr
       n232 = 0; n233 = 0; n523 = 0; n525 = 0; n528 = 0; nt = 0; n529 = 0
       linedatapoint = 1
       cirarcdatapoint = 1
       redunline = 1
       n1 = np
       linerot = 0
       drot = 0
       trotmax = 1e12_pr
       trotmin = -1e12_pr
       xisect1 = 1e12
       yisect1 = 1e12
       zisect1 = 1e12
       xisect2 = 1e12
       yisect2 = 1e12
       zisect2 = 1e12

       rotation = 0
       nrotlines = 0

       IF (tie==n1+1) THEN
          tie=0
          isect3d  = 0
          isect3d2 = 0
          isect3d3 = 0
          isect3d4 = 0
          isect3d5 = 0
          isect3d6 = 0
       END IF

       CALL RANDOM_NUMBER(thetax)
       CALL RANDOM_NUMBER(psiy)
       CALL RANDOM_NUMBER(alphaz)

       thetax=2.0_pr*ACOS(-1.0_pr)*thetax
       psiy=2.0_pr*ACOS(-1.0_pr)*psiy
       alphaz=2.0_pr*ACOS(-1.0_pr)*alphaz
       IF (tie==n1+1) THEN
!            thetax = 0.0_pr
!            psiy = 0.0_pr
!            alphaz = 0.0_pr
!           thetax = ACOS(-1.0_pr)/12.0_pr
!           psiy = -ASIN(SQRT(3.0_pr)/3.0_pr)
!           alphaz = ACOS(-1.0_pr)/4.0_pr
          thetax = ACOS(-1.0_pr)/4.0_pr
          psiy = ACOS(-1.0_pr)/4.0_pr
          alphaz = ACOS(-1.0_pr)/4.0_pr
!           perturbation = perturbation + 1e-3_pr*(xp(1,2)-xp(1,1)+xp(2,2)-xp(2,1) &
!           +xp(3,2)-xp(3,1))/3.0_pr
!           IF (tie>0) THEN
!              pointstore = xp
!              xp(:,tie) = xp(:,tie) + perturbation
!           END IF
       END IF
       rotmat(1,1)=COS(alphaz)*COS(psiy)
       rotmat(1,2)=-COS(psiy)*SIN(alphaz)
       rotmat(1,3)=SIN(psiy)
       rotmat(2,1)=COS(thetax)*SIN(alphaz)+COS(alphaz)*SIN(thetax)*SIN(psiy)
       rotmat(2,2)=COS(alphaz)*COS(thetax)-SIN(alphaz)*SIN(thetax)*SIN(psiy)
       rotmat(2,3)=-COS(psiy)*SIN(thetax)
       rotmat(3,1)=SIN(alphaz)*SIN(thetax)-COS(alphaz)*COS(thetax)*SIN(psiy)
       rotmat(3,2)=COS(alphaz)*SIN(thetax)+COS(thetax)*SIN(alphaz)*SIN(psiy)
       rotmat(3,3)=COS(thetax)*COS(psiy)

       rotmatinv(1,1)=COS(alphaz)*COS(psiy)
       rotmatinv(1,2)=COS(thetax)*SIN(alphaz)+COS(alphaz)*SIN(thetax)*SIN(psiy)
       rotmatinv(1,3)=SIN(alphaz)*SIN(thetax)-COS(alphaz)*COS(thetax)*SIN(psiy)
       rotmatinv(2,1)=-COS(psiy)*SIN(alphaz)
       rotmatinv(2,2)=COS(alphaz)*COS(thetax)-SIN(alphaz)*SIN(thetax)*SIN(psiy)
       rotmatinv(2,3)=COS(alphaz)*SIN(thetax)+COS(thetax)*SIN(alphaz)*SIN(psiy)
       rotmatinv(3,1)=SIN(psiy)
       rotmatinv(3,2)=-COS(psiy)*SIN(thetax)
       rotmatinv(3,3)=COS(thetax)*COS(psiy)

       pointstore = xp
       rotpoints=MATMUL(rotmat,pointstore)
       xp=rotpoints
       IF (tie>0) THEN
          isect3d(tie)  = 0
          isect3d2(tie) = 0
          isect3d3(tie) = 0
          isect3d4(tie) = 0
          isect3d5(tie) = 0
          isect3d6(tie) = 0
          isect(tie) = 0
          isect2(tie) = 0
          isect3(tie) = 0
          isect4(tie) = 0
          in1(tie)=0
          in2(tie)=0
          in3(tie)=0
          in4(tie)=0
          in5(tie)=0
          in6(tie)=0
          in1r(tie)=0
          in2r(tie)=0
          in3r(tie)=0
          in4r(tie)=0
          IF (analyzing2) PRINT *,'tie = ',tie,'                                         335'
          IF (analyzing) THEN
             PRINT *,'xp(tie) = ',xp(1,tie),' yp(tie) = ',xp(2,tie),' zp(tie) = ', &
             xp(3,tie),'     337'
             PRINT *,'originals = ',xpstore(1,tie),xpstore(2,tie),xpstore(3,tie)
             PRINT *,'rotmat = ',rotmat(1,1),rotmat(1,2),rotmat(1,3)
             PRINT *,'         ',rotmat(2,1),rotmat(2,2),rotmat(2,3)
             PRINT *,'         ',rotmat(3,1),rotmat(3,2),rotmat(3,3),'      340'
          END IF
       END IF
       P='   0'
       PSTORE=P

       ! This section is for finding the intersection points of the object
       bound = 0
       IF (tie==0) THEN
          isect = 0
          isect2 = 0
          isect3 = 0
          isect4 = 0
       END IF
       objects = 0
       DO i=1,par_lines_size
          r=par_lines(i)%l

          ! Rotation entity is checked for
          IF (r(1:3)=='120' .AND. tie==0) THEN
             objects = objects + 1
             PSTORE = r(69:72)
             P = PSTORE
             rotation = 1
             CALL rotate(r,P,xp,n1,geom,tie, &
             isect,isect2,isect3,isect4,bound)
          END IF
          IF (r(1:3)=='120' .AND. tie>0 .AND. gtie3==0) THEN
             objects = objects + 1
             PSTORE = r(69:72)
             P = PSTORE
             rotation = 1
             CALL rotate(r,P,xp(:,tie),1,geom,1, &
             isect(tie),isect2(tie),isect3(tie),isect4(tie),bound)
          END IF
          rotation = 0
       END DO
       DO k=1,n1
          IF (analyzing .AND. isect(k)>0) PRINT *,xp(1,k),xp(2,k),xp(3,k),isect(k), &
          isect2(k),isect3(k),isect4(k)
       END DO

       !rotation = 0
!        OPEN (UNIT=28,FILE='temp' //slash// 'bsplinesurf.txt',STATUS='REPLACE')
!        CLOSE (UNIT=28)
       DO i=1,par_lines_size
          r=par_lines(i)%l

          ! Spline surface entity is checked for
          IF (r(1:3)=='128' .AND. tie==0) THEN
             objects = objects + 1
             PSTORE = r(69:72)
             P = PSTORE
             CALL bsplinesurf(r,P,xp,n1,isect3d,isect3d2,isect3d3, &
             isect3d4,isect3d5,isect3d6,isect3,isect4,tie,bound)
          END IF
          IF (r(1:3)=='128' .AND. tie>0) THEN
             objects = objects + 1
             PSTORE = r(69:72)
             P = PSTORE
             CALL bsplinesurf(r,P,xp(:,tie),1,isect3d(tie), &
             isect3d2(tie),isect3d3(tie),isect3d4(tie),isect3d5(tie), &
             isect3d6(tie),isect3(tie),isect4(tie),1,bound)
          END IF
       END DO

       OPEN (UNIT=29,FILE='geometry'//slash//'inorout3d.txt')
       OPEN (UNIT=30,FILE='geometry'//slash//'inorout3disect.txt', &
       STATUS='REPLACE')
       OPEN (UNIT=33,FILE='geometry'//slash//'inorout3dtie.txt', IOSTAT=ios)
       DO WHILE (ios==0)
          READ (UNIT=33,FMT='(A80)',IOSTAT=ios)
       END DO !WHILE

       xp=xpstore

       DO k=1,n1
!          IF (k>2861) PRINT *,isect3(k),isect4(k),k
!                    PRINT *,xp(k),yp(k),zp(k),isect(k),isect2(k)
!           PRINT *,xp(k),yp(k),zp(k),isect(k),isect2(k),isect3(k),isect4(k)
          DO l=0,MAX(isect3d(k),isect3d2(k),isect3d3(k),isect3d4(k), &
          isect3d5(k),isect3d6(k))

             ! Plot outside points only
             IF (isect3d(k)==2*l+1) THEN
                in1(k)=1
             END IF
             IF (isect3d2(k)==2*l+1) THEN
                in2(k)=1
             END IF
             IF (isect3d3(k)==2*l+1) THEN
                in3(k)=1
             END IF
             IF (isect3d4(k)==2*l+1) THEN
                in4(k)=1
             END IF
             IF (isect3d5(k)==2*l+1) THEN
                in5(k)=1
             END IF
             IF (isect3d6(k)==2*l+1) THEN
                in6(k)=1
             END IF
             IF (l==MAX(isect3d(k),isect3d2(k),isect3d3(k),isect3d4(k), &
             isect3d5(k),isect3d6(k)) .AND. gtielt<in1(k)+in2(k)+in3(k)+in4(k)+ &
             in5(k)+in6(k) .AND. in1(k)+in2(k)+in3(k)+in4(k)+in5(k)+in6(k)<gtiegt &
             .AND. isect3d(k)+isect3d2(k)+isect3d3(k)/=0 &
             .AND. isect3d(k)+isect3d2(k)+isect3d4(k)/=0 &
             .AND. isect3d(k)+isect3d2(k)+isect3d5(k)/=0 &
             .AND. isect3d(k)+isect3d2(k)+isect3d6(k)/=0 &
             .AND. isect3d(k)+isect3d3(k)+isect3d4(k)/=0 &
             .AND. isect3d(k)+isect3d3(k)+isect3d5(k)/=0 &
             .AND. isect3d(k)+isect3d3(k)+isect3d6(k)/=0 &
             .AND. isect3d(k)+isect3d4(k)+isect3d5(k)/=0 &
             .AND. isect3d(k)+isect3d4(k)+isect3d6(k)/=0 &
             .AND. isect3d(k)+isect3d5(k)+isect3d6(k)/=0 &
             .AND. isect3d2(k)+isect3d3(k)+isect3d4(k)/=0 &
             .AND. isect3d2(k)+isect3d3(k)+isect3d5(k)/=0 &
             .AND. isect3d2(k)+isect3d3(k)+isect3d6(k)/=0 &
             .AND. isect3d2(k)+isect3d4(k)+isect3d5(k)/=0 &
             .AND. isect3d2(k)+isect3d4(k)+isect3d6(k)/=0 &
             .AND. isect3d2(k)+isect3d5(k)+isect3d6(k)/=0 &
             .AND. isect3d3(k)+isect3d4(k)+isect3d5(k)/=0 &
             .AND. isect3d3(k)+isect3d4(k)+isect3d6(k)/=0 &
             .AND. isect3d3(k)+isect3d5(k)+isect3d6(k)/=0 &
             .AND. isect3d4(k)+isect3d5(k)+isect3d6(k)/=0) THEN
!               IF (l==MAX(isect3d(k),isect3d2(k),isect3d3(k),isect3d4(k), &
!               isect3d5(k),isect3d6(k)) .AND. 0<in1(k)+in2(k)+in3(k)+in4(k)+ &
!               in5(k)+in6(k) .AND. in1(k)+in2(k)+in3(k)+in4(k)+in5(k)+in6(k)<6) THEN
!                 PRINT *,'isectdata = ',isect3d(k),isect3d2(k), &
!                 isect3d3(k),isect3d4(k),isect3d5(k),isect3d6(k), &
!                 '            635'
!                 PRINT *,'indata = ',in1(k),in2(k),in3(k),in4(k), &
!                 in5(k),in6(k),'    637'
!                 PRINT *,xp(1,k),xp(2,k),xp(3,k),' 638'
                gtie = k
                gtie2 = k
                tie = k
                gtie3 = k
                tiebreaker = tiebreaker + 1
                IF (analyzing2) PRINT *,'tiebreaker = ',tiebreaker
                IF (tiebreaker > 10) THEN
                   gtie = 0
                   tie = 0
                   gtie3 = 0
                   tiebreaker = 0
                   isect3d(k) = 0
                   isect3d2(k) = 0
                   isect3d3(k) = 0
                   isect3d4(k) = 0
                   isect3d5(k) = 0
                   isect3d6(k) = 0
                ELSE
                   WRITE (UNIT=33,FMT='(E16.9,1x,E16.9,1x,E16.9, &
                   & 1x,I2,1x,I2,1x,I2,1x,I2,1x,I2,1x,I2,1x,I7)') &
                   xp(1,k),xp(2,k),xp(3,k),isect3d(k),isect3d2(k), &
                   isect3d3(k),isect3d4(k),isect3d5(k),isect3d6(k),k
                   EXIT
                END IF
             ELSE
                gtie = 0
                tie=0
                gtie3 = 0
                tiebreaker = 0
             END IF
!              IF (analyzing) PRINT *,xp(k),yp(k),zp(k),isect3d(k), &
!              isect3d2(k),isect3d3(k),isect3d4(k),isect3d5(k), &
!              isect3d6(k),k,'      636'

!                        ! Plot inside points only
!                        IF (isect3d(k)==2*l+1 .AND. isect3d2(k)==2*i3+1 &
!                          .AND. isect3d3(k)==2*i4+1 .AND. isect3d4(k)==2* &
!                          i5+1) THEN
! !                                IF (isect3d3(k)==2*i4+1 &
! !                                .AND. isect3d4(k)==2*i5+1) THEN
!                             WRITE (UNIT=29,FMT='(E16.9,1x,E16.9,1x, &
!                             & E16.9,1x,I2,1x,I2,1x,I2,1x,I2,1x, &
!                             & I2,1x,I2)') xp(k),yp(k),zp(k),isect3d(k), &
!                             isect3d2(k),isect3d3(k),isect3d4(k), &
!                             isect3d5(k),isect3d6(k)
!                          END IF
          END DO
          IF (wrt_flag .AND. in1(k)+in2(k)+in3(k)+in4(k)+in5(k)+in6(k)>=gtiegt &
             .AND. isect3d(k)+isect3d2(k)+isect3d3(k)/=0 &
             .AND. isect3d(k)+isect3d2(k)+isect3d4(k)/=0 &
             .AND. isect3d(k)+isect3d2(k)+isect3d5(k)/=0 &
             .AND. isect3d(k)+isect3d2(k)+isect3d6(k)/=0 &
             .AND. isect3d(k)+isect3d3(k)+isect3d4(k)/=0 &
             .AND. isect3d(k)+isect3d3(k)+isect3d5(k)/=0 &
             .AND. isect3d(k)+isect3d3(k)+isect3d6(k)/=0 &
             .AND. isect3d(k)+isect3d4(k)+isect3d5(k)/=0 &
             .AND. isect3d(k)+isect3d4(k)+isect3d6(k)/=0 &
             .AND. isect3d(k)+isect3d5(k)+isect3d6(k)/=0 &
             .AND. isect3d2(k)+isect3d3(k)+isect3d4(k)/=0 &
             .AND. isect3d2(k)+isect3d3(k)+isect3d5(k)/=0 &
             .AND. isect3d2(k)+isect3d3(k)+isect3d6(k)/=0 &
             .AND. isect3d2(k)+isect3d4(k)+isect3d5(k)/=0 &
             .AND. isect3d2(k)+isect3d4(k)+isect3d6(k)/=0 &
             .AND. isect3d2(k)+isect3d5(k)+isect3d6(k)/=0 &
             .AND. isect3d3(k)+isect3d4(k)+isect3d5(k)/=0 &
             .AND. isect3d3(k)+isect3d4(k)+isect3d6(k)/=0 &
             .AND. isect3d3(k)+isect3d5(k)+isect3d6(k)/=0 &
             .AND. isect3d4(k)+isect3d5(k)+isect3d6(k)/=0) THEN
!            IF (wrt_flag .AND. in1(k)+in2(k)+in3(k)+in4(k)+in5(k)+in6(k)>=6) THEN
          END IF
          lp(k) = .FALSE.
          IF (in1(k)+in2(k)+in3(k)+in4(k)+in5(k)+in6(k)>=gtiegt &
             .AND. isect3d(k)+isect3d2(k)+isect3d3(k)/=0 &
             .AND. isect3d(k)+isect3d2(k)+isect3d4(k)/=0 &
             .AND. isect3d(k)+isect3d2(k)+isect3d5(k)/=0 &
             .AND. isect3d(k)+isect3d2(k)+isect3d6(k)/=0 &
             .AND. isect3d(k)+isect3d3(k)+isect3d4(k)/=0 &
             .AND. isect3d(k)+isect3d3(k)+isect3d5(k)/=0 &
             .AND. isect3d(k)+isect3d3(k)+isect3d6(k)/=0 &
             .AND. isect3d(k)+isect3d4(k)+isect3d5(k)/=0 &
             .AND. isect3d(k)+isect3d4(k)+isect3d6(k)/=0 &
             .AND. isect3d(k)+isect3d5(k)+isect3d6(k)/=0 &
             .AND. isect3d2(k)+isect3d3(k)+isect3d4(k)/=0 &
             .AND. isect3d2(k)+isect3d3(k)+isect3d5(k)/=0 &
             .AND. isect3d2(k)+isect3d3(k)+isect3d6(k)/=0 &
             .AND. isect3d2(k)+isect3d4(k)+isect3d5(k)/=0 &
             .AND. isect3d2(k)+isect3d4(k)+isect3d6(k)/=0 &
             .AND. isect3d2(k)+isect3d5(k)+isect3d6(k)/=0 &
             .AND. isect3d3(k)+isect3d4(k)+isect3d5(k)/=0 &
             .AND. isect3d3(k)+isect3d4(k)+isect3d6(k)/=0 &
             .AND. isect3d3(k)+isect3d5(k)+isect3d6(k)/=0 &
             .AND. isect3d4(k)+isect3d5(k)+isect3d6(k)/=0) THEN
!            IF (in1(k)+in2(k)+in3(k)+in4(k)+in5(k)+in6(k)>=6) THEN
             lp(k) = .TRUE.
          ELSE
             lp(k) = .FALSE.
          END IF
!           IF (isect(k)==2 .AND. isect2(k)==2 .AND. isect3(k)==1 .OR. &
!           isect(k)==2 .AND. isect2(k)==2 .AND. isect4(k)==1) THEN
!              isect(k)=1
!              isect2(k)=1
!              isect3(k)=1
!              isect4(k)=1
!           END IF
          DO l=0,MAX(isect(k),isect2(k),isect3(k),isect4(k))

             ! Plot outside points only
             IF (isect(k)==2*l+1) THEN
                in1r(k)=1
             END IF
             IF (isect2(k)==2*l+1) THEN
                in2r(k)=1
             END IF
             IF (isect3(k)==2*l+1) THEN
                in3r(k)=1
             END IF
             IF (isect4(k)==2*l+1) THEN
                in4r(k)=1
             END IF
             IF (l==MAX(isect(k),isect2(k)) .AND. gtierlt<in1r(k)+in2r(k)+in3r(k)+ &
             in4r(k).AND. in1r(k)+in2r(k)+in3r(k)+in4r(k)<gtiergt &
             .AND. isect(k)+isect2(k)/=0 &
             .AND. isect(k)+isect3(k)/=0 &
             .AND. isect(k)+isect4(k)/=0 &
             .AND. isect2(k)+isect3(k)/=0 &
             .AND. isect2(k)+isect4(k)/=0 &
             .AND. isect3(k)+isect4(k)/=0 .AND. .NOT. lp(k)) THEN
                PRINT *,'isectdata = ',isect(k),isect2(k),isect3(k),isect4(k), &
                '            635'
                PRINT *,'indata = ',in1r(k),in2r(k),in3r(k),in4r(k),'    637'
                PRINT *,xp(1,k),xp(2,k),xp(3,k),' 638'
                PRINT *,'rotate'
                IF (gtie3==0) THEN
                   tie = k
                   gtie = k
                   gtie2 = k
                   tiebreakerr = tiebreakerr + 1
                   PRINT *,'tiebreakerr = ',tiebreakerr
                   IF (tiebreakerr > 10) THEN
                      gtie = 0
                      tie = 0
                      tiebreakerr = 0
                      isect(k) = 0
                      isect2(k) = 0
                      isect3(k) = 0
                      isect4(k) = 0
                   ELSE
                      WRITE (UNIT=33,FMT='(E16.9,1x,E16.9,1x,E16.9, &
                      & 1x,I2,1x,I2,1x,I2,1x,I2,1x,I2,1x,I2,1x,I7)') &
                      xp(1,k),xp(2,k),xp(3,k),isect3d(k),isect3d2(k), &
                      isect3d3(k),isect3d4(k),isect3d5(k),isect3d6(k),k
                      EXIT
                   END IF
                END IF
             ELSE
!                 PRINT *,'isectdata = ',isect(k),isect2(k),isect3(k),isect4(k), &
!                 '            635'
!                 PRINT *,'indata = ',in1r(k),in2r(k),in3r(k),in4r(k),'    637'
!                 PRINT *,xp(k),yp(k),zp(k),' 638'
!                 PRINT *,'rotate']
                IF (gtie3 == 0) THEN
                   tie=0
                   gtie = 0
                END IF
             END IF
!              IF (analyzing) PRINT *,xp(k),yp(k),zp(k),isect3d(k), &
!              isect3d2(k),isect3d3(k),isect3d4(k),isect3d5(k), &
!              isect3d6(k),k,'      636'

!                        ! Plot inside points only
!                        IF (isect3d(k)==2*l+1 .AND. isect3d2(k)==2*i3+1 &
!                          .AND. isect3d3(k)==2*i4+1 .AND. isect3d4(k)==2* &
!                          i5+1) THEN
! !                                IF (isect3d3(k)==2*i4+1 &
! !                                .AND. isect3d4(k)==2*i5+1) THEN
!                             WRITE (UNIT=29,FMT='(E16.9,1x,E16.9,1x, &
!                             & E16.9,1x,I2,1x,I2,1x,I2,1x,I2,1x, &
!                             & I2,1x,I2)') xp(k),yp(k),zp(k),isect3d(k), &
!                             isect3d2(k),isect3d3(k),isect3d4(k), &
!                             isect3d5(k),isect3d6(k)
!                          END IF
          END DO
          IF (in1r(k)+in2r(k)+in3r(k)+in4r(k)>=gtiergt &
             .AND. isect(k)+isect2(k)/=0 &
             .AND. isect(k)+isect3(k)/=0 &
             .AND. isect(k)+isect4(k)/=0 &
             .AND. isect2(k)+isect3(k)/=0 &
             .AND. isect2(k)+isect4(k)/=0 &
             .AND. isect3(k)+isect4(k)/=0 .AND. .NOT. lp(k)) THEN
             lp(k) = .TRUE.
             tie = 0
          ELSEIF (.NOT. lp(k)) THEN
             lp(k) = .FALSE.
          END IF
          i3 = k + 1
          IF (isect3d(k)>0 .AND. analyzing) THEN
             WRITE (UNIT=30,FMT='(E12.5,1x,E12.5,1x,E12.5,1x,I10)') &
             xp(1,k),xp(2,k),xp(3,k),k
             DO l=1,isect3d(k)
                WRITE (UNIT=30,FMT='(E12.5,1x,E12.5,1x, &
                & E12.5,1x,E12.5,1x,E12.5,1x,E12.5)') &
                xisect1(k,l),xisect2(k,l),yisect1(k,l), &
                yisect2(k,l),zisect1(k,l),zisect2(k,l)
                i3 = k
             END DO
          END IF
          IF (k/=i3 .AND. isect3d2(k)>0 .AND. analyzing) THEN
             WRITE (UNIT=30,FMT='(E12.5,1x,E12.5,1x,E12.5,1x,I10)') &
             xp(1,k),xp(2,k),xp(3,k),k
             DO l=1,isect3d2(k)
                WRITE (UNIT=30,FMT='(E12.5,1x,E12.5,1x, &
                & E12.5,1x,E12.5,1x,E12.5,1x,E12.5)') &
                xisect1(k,l),xisect2(k,l),yisect1(k,l), &
                yisect2(k,l),zisect1(k,l),zisect2(k,l)
                i3 = k
             END DO
          END IF
          IF (k/=i3 .AND. isect3d3(k)>0 .AND. analyzing) THEN
             WRITE (UNIT=30,FMT='(E12.5,1x,E12.5,1x,E12.5,1x,I10)') &
             xp(1,k),xp(2,k),xp(3,k),k
             DO l=1,isect3d3(k)
                WRITE (UNIT=30,FMT='(E12.5,1x,E12.5,1x, &
                & E12.5,1x,E12.5,1x,E12.5,1x,E12.5)') &
                xisect1(k,l),xisect2(k,l),yisect1(k,l), &
                yisect2(k,l),zisect1(k,l),zisect2(k,l)
                i3 = k
             END DO
          END IF
          IF (k/=i3 .AND. isect3d4(k)>0 .AND. analyzing) THEN
             WRITE (UNIT=30,FMT='(E12.5,1x,E12.5,1x,E12.5,1x,I10)') &
             xp(1,k),xp(2,k),xp(3,k),k
             DO l=1,isect3d4(k)
                WRITE (UNIT=30,FMT='(E12.5,1x,E12.5,1x, &
                & E12.5,1x,E12.5,1x,E12.5,1x,E12.5)') &
                xisect1(k,l),xisect2(k,l),yisect1(k,l), &
                yisect2(k,l),zisect1(k,l),zisect2(k,l)
                i3 = k
             END DO
          END IF
          IF (k/=i3 .AND. isect3d5(k)>0 .AND. analyzing) THEN
             WRITE (UNIT=30,FMT='(E12.5,1x,E12.5,1x,E12.5,1x,I10)') &
             xp(1,k),xp(2,k),xp(3,k),k
             DO l=1,isect3d5(k)
                WRITE (UNIT=30,FMT='(E12.5,1x,E12.5,1x, &
                & E12.5,1x,E12.5,1x,E12.5,1x,E12.5)') &
                xisect1(k,l),xisect2(k,l),yisect1(k,l), &
                yisect2(k,l),zisect1(k,l),zisect2(k,l)
                i3 = k
             END DO
          END IF
          IF (k/=i3 .AND. isect3d6(k)>0 .AND. analyzing) THEN
             WRITE (UNIT=30,FMT='(E12.5,1x,E12.5,1x,E12.5,1x,I10)') &
             xp(1,k),xp(2,k),xp(3,k),k
             DO l=1,isect3d6(k)
                WRITE (UNIT=30,FMT='(E12.5,1x,E12.5,1x, &
                & E12.5,1x,E12.5,1x,E12.5,1x,E12.5)') &
                xisect1(k,l),xisect2(k,l),yisect1(k,l), &
                yisect2(k,l),zisect1(k,l),zisect2(k,l)
             END DO
          END IF
          IF (tie==k) THEN
             EXIT
          END IF
       END DO

       IF (wrt_flag .AND. tie==0) THEN
          DO k=1,n1
             IF (lp(k)) THEN
                WRITE (UNIT=29,FMT='(E16.9,1x,E16.9,1x,E16.9, &
                & 1x,I2,1x,I2,1x,I2,1x,I2,1x,I2,1x,I2,1x,I7)') &
                xp(1,k),xp(2,k),xp(3,k),isect3d(k),isect3d2(k), &
                isect3d3(k),isect3d4(k),isect3d5(k),isect3d6(k),k
             END IF
          END DO
       END IF

       xp = xpstore2

       IF(gtie2>0) THEN
          CALL initgeom(dimen,file_local)
!!$          CALL initgeom(xp,dimen,np,file_local)
       END IF


       CLOSE (UNIT=29)
       CLOSE (UNIT=30)
       CLOSE (UNIT=33)
!        IF (r(1:3)=='143') THEN
!           PSTORE=r(69:72)
!           CALL surfbound(r,file_local,pnt,normal,direction,bspline,P,xp,yp,zp,n1,geom,lp,wrt_flag, &
!                          tie)
!        ELSEIF (r(1:3)=='102') THEN
!           tracking3 = tracking3 + 1
!           IF (tracking3 == 2) THEN
!              PSTORE = r(69:72)
!              tracking3 = 0
!              rotation = 0
!              CALL bound(r,file_local,P,xp,yp,zp,n1,geom,lp,wrt_flag,tie)
!           END IF
!           rotation = 0

    END DO !while


    ! Stops the Matlab program
    answer = '0'
    OPEN (UNIT=28,FILE='temp'//slash//'answer.txt')
    WRITE (UNIT=28,FMT='(A1)') answer
    CLOSE (UNIT=28)
    ! Replaces the global box file with the max and min points
    OPEN (UNIT=29,FILE='temp'//slash//TRIM(file_local)//'.gbx')
    WRITE (UNIT=29,FMT='(E16.9,1x,E16.9,1x,E16.9,1x,E16.9)') &
    xmino(1,objects)-tol*ABS(xmino(1,objects)),xmino(2,objects)-tol* &
    ABS(xmino(2,objects)),xmaxo(1,objects)+tol*ABS(xmaxo(1,objects)), &
    xmaxo(2,objects)+tol*ABS(xmaxo(2,objects))
    CLOSE (UNIT=29)
    IF (analyzing2) THEN
       DO i=1,objects
          PRINT *,'xmin,ymin,zmin = ',xmino(1,i),xmino(2,i),xmino(3,i)
          PRINT *,'xmax,ymax,zmax = ',xmaxo(1,i),xmaxo(2,i),xmaxo(3,i)
       END DO
    END IF

101 FORMAT (A80)

 END SUBROUTINE surface

  SUBROUTINE isecttest(iscttest,xp,xmin,xmax,ymin,ymax,zmin,zmax)
     USE precision
     IMPLICIT NONE
     LOGICAL :: iscttest(3)
     REAL(pr) :: d(3),tNear,tFar,t0,t1,tmp,xp(3),P(3),xmin,xmax,ymin,ymax, &
     zmin,zmax

     iscttest = .FALSE.
     tNear = -1e12_pr
     tFar = 1e12_pr
     P(1) = xp(1)
     P(2) = xp(2)
     P(3) = xp(3)

     IF (P(2) > ymax .OR. P(3) > zmax .OR. P(2) < ymin .OR. P(3) < zmin) THEN
     ELSE
        iscttest(1) = .TRUE.
     END IF

     IF (P(1) > xmax .OR. P(3) > zmax .OR. P(1) < xmin .OR. P(3) < zmin) THEN
     ELSE
        iscttest(2) = .TRUE.
     END IF

     IF (P(2) > ymax .OR. P(1) > xmax .OR. P(2) < ymin .OR. P(1) < xmin) THEN
     ELSE
        iscttest(3) = .TRUE.
     END IF

  END SUBROUTINE isecttest

  ! Subroutine for generating points outside a object created using surface revolution.
  SUBROUTINE rotate(r,P,xp,n1,geom,tie,isect3d,isect3d2,isect3d3, &
  isect3d4,bound)
     IMPLICIT NONE
     CHARACTER :: r*80,P*4,rline*80,rgeom*80
     INTEGER :: tie,n1,geom,c,i,j,k,l,extrude,m,bound
     INTEGER, DIMENSION(n1) :: isect3d,isect3d2,isect3d3,isect3d4
     REAL(pr), DIMENSION(3,n1) :: xp
     REAL(pr), DIMENSION(3) :: vec1,vec2

     vec1=0
     vec2=0
     IF (bound==0) THEN
        n528 = n528 + 1
     END IF
     c = 0
     rots = 0
     rotf = 0
     IF (analyzing2) PRINT *,'Rotate 300 ',P
     DO i=1,80
        IF (r(i:i)==',' .OR. r(i:i)==';') THEN
           c = c + 1
           IF (c==1) j = i
           IF (c==2) THEN
              k = i
              READ (r(j+1:k-1),*) l

              ! Line of rotation
              rline = par_lines(table(l))%l
           ELSEIF (c==3) THEN
              j = k
              k = i
              READ (r(j+1:k-1),*) l

              ! Geometry being rotated about line of rotation
              rgeom = par_lines(table(l))%l
           ELSEIF (c==4) THEN
              j = k
              k = i

              ! Starting angle
              READ (r(j+1:k-1),*) rots
           ELSEIF (c==5) THEN
              j = k
              k = i

              ! Final angle
              READ (r(j+1:k-1),*) rotf
              EXIT
           END IF
        END IF
     END DO
     linerot = 1
     DO m=1,n528

        ! Checking to see if geometry has already been discovered
        IF (n528>1 .AND. TRIM(rgeomstore(m)%l)==rgeom(1:68) .AND. &
        TRIM(rlinestore(m)%l)==rline(1:68)) THEN
           linerot = 0
           EXIT
        ELSEIF (n528==1 .OR. m==n528-1 .AND. TRIM(rgeomstore(m)%l)/= &
        rgeom(1:68) .AND. TRIM(rlinestore(m)%l)/=rline(1:68)) THEN
           rgeomstore(n528)%l=rgeom(1:68)
           rlinestore(n528)%l=rline(1:68)
           CALL trimline(rline,P,xp, &
           n1,vec1,vec2,extrude,isect3d,isect3d2,isect3d3, &
           isect3d4,tie,rots,rotf)
           linerot = 0
           IF (rgeom(1:3)=='100') THEN
              CALL cirarc(rgeom,P,xp,isect3d,isect3d2,isect3d3, &
              isect3d4,tie,n1,geom,vec1,vec2,rots,rotf)
           ELSEIF (rgeom(1:3)=='110') THEN
              CALL trimline(rgeom,P,xp, &
              n1,vec1,vec2,extrude,isect3d,isect3d2,isect3d3, &
              isect3d4,tie,rots,rotf)
           END IF
           EXIT
        END IF
     END DO

  END SUBROUTINE rotate

  ! Subroutine for surface made up of a plane (Not included in Solidworks IGS files)
!  SUBROUTINE surfplane(r,pnt,normal,direction,P)
!     USE precision
!     IMPLICIT NONE
!     CHARACTER :: r*80,r1*80,P*4
!     INTEGER :: c,i,j,k,l
!     REAL(pr) :: normal(3),direction(3),pnt(3)
!     INTEGER :: s2

!     ! The original line has to be referenced multiple times
!     r1=r
!     c=0
!     IF (P<r(69:72)) THEN
!        P=r(69:72)
!     END IF

!     IF (analyzing) THEN
!        PRINT *,'surfplane 900 ',P
!     END IF

!     !  Defining the plane using a point, a normal to the point, and a reference
!     ! direction
!     DO i=1,80
!        IF (r1(i:i)==',' .OR. r1(i:i)==';') THEN
!           c=c+1
!           IF (c==1) THEN
!              j=i
!           END IF
!           IF (c==2) THEN
!              k=i

!              ! Parameter line of point entity used for this surface plane
!              READ(r1(j+1:k-1),*) s2
!              r=par_lines(table(s2))%l
!              IF (r(1:3)=='116') THEN
!                 CALL point(r,pnt,P)
!              END IF
!           ELSEIF (c==3) THEN
!              j=k
!              k=i

!              ! Parameter line of normal vector entity for this surface plane
!              READ(r1(j+1:k-1),*) s2
!              r=par_lines(table(s2))%l
!              IF (r(1:3)=='123') THEN
!                 CALL vec(r,P)
!              END IF
!              c=3
!              DO l=1,3
!                 normal(l)=temp(l)
!              END DO
!           ELSEIF (c==4) THEN
!              j=k
!              k=i

!              ! Paramater line of vector for reference direction for this surface plane
!              READ(r1(j+1:k-1),*) s2
!              r=par_lines(table(s2))%l
!              IF (r(1:3)=='123') THEN
!                 CALL vec(r,P)
!              END IF
!              c=4
!              DO l=1,3
!                 direction(l)=temp(l)
!              END DO
!           END IF
!        END IF
!     END DO
!  END SUBROUTINE surfplane

!  SUBROUTINE point(r,pnt,P)
!     USE precision
!     IMPLICIT NONE
!     CHARACTER :: r*80,P*4
!     INTEGER :: c,i,j,k
!     REAL(pr) :: pnt(3)
!     c=0
!     IF (P<r(69:72)) THEN
!        P=r(69:72)
!     END IF

!     IF (analyzing) THEN
!        PRINT *,'point 1014 ',P
!     END IF

!     ! Storing data of point
!     DO i=1,80
!        IF (r(i:i)==',' .OR. r(i:i)==';') THEN
!           c=c+1
!           IF (c==1) THEN
!              k=i
!           ELSEIF (c>1 .AND. c<5) THEN
!              j=k
!              k=i

!              ! x,y,z coordinates
!              READ(r(j+1:k-1),*) pnt(c-1)
!           END IF
!        END IF
!     END DO
!  END SUBROUTINE point

!  SUBROUTINE vec(r,P)
!     USE precision
!     IMPLICIT NONE
!     INTEGER :: c,i,a,b
!     CHARACTER :: r*80,P*4

!     c=0
!     IF (P<r(69:72)) THEN
!        P=r(69:72)
!     END IF

!     IF (analyzing) THEN
!        PRINT *,'vec 1056 ',P
!     END IF

!     ! Storing data of vector
!     DO i=1,80
!        IF (r(i:i)==',' .OR. r(i:i)==';') THEN
!           c=c+1
!           IF (c==1) THEN
!              b=i
!           ELSEIF (c>1) THEN
!              a=b
!              b=i

!              ! x,y,z direction for the vector
!              READ(r(a+1:b-1),*) temp(c-1)
!              IF (c==4) THEN
!                 EXIT
!              END IF
!           END IF
!        END IF
!     END DO
!  END SUBROUTINE vec

 SUBROUTINE bsplinesurf(r,P,xp,n5,isect3d,isect3d2, &
 isect3d3,isect3d4,isect3d5,isect3d6,isectrot,isectrot2,tie,bound)
    USE precision
    IMPLICIT NONE
    CHARACTER :: r*80,rstore*80,r299*80,P*4
    INTEGER :: n5,i10,j10,i11,j11,j12,k12,er,tie,isect3d(n5),isect3d2(n5), &
    isect3d3(n5),isect3d4(n5),isect3d5(n5),isect3d6(n5),isectrot(n5), &
    isectrot2(n5)
    INTEGER :: isect3(n5+1),isect4(n5+1),bound,geom,isect(n5+1),isect2(n5+1)
    INTEGER :: A,B,D,c,ios,i,j,k,l,K1,m,n,M1,N1,N2,K2,M2,planesurf, &
    xt(max_vector_length),xs(max_vector_length),yt(max_vector_length), &
    ys(max_vector_length),zt(max_vector_length),zs(max_vector_length)
    REAL(pr) :: knot1(max_vector_length),U(2),V(2),weight(max_vector_length), &
    control(max_vector_length),previous,tau,tauprev
    REAL(pr) :: knot2(max_vector_length),basis2(max_vector_length), &
    basis1(max_vector_length),matA(2,2),stnext(2,1),invA(2,2),detA, &
    stdelta(2),stdeltaprev(2),stdelta2(2,1)
    REAL(pr) :: s,t,tol,tol2,tol3,norm0(3),norm1(3),d0,d1,time1,time2
    REAL(pr) :: xts(4,4),yts(4,4),zts(4,4)
    REAL(pr) :: tsx(16,16),tsy(16,16),tsz(16,16),solx(16),soly(16),solz(16), &
    tlim(max_vector_length,2),slim(max_vector_length,2)
    REAL(pr) :: xcheck(n5+1,7),ycheck(n5+1,7),zcheck(n5+1,7)
    REAL(pr) :: xrcheck(n5+1,7),yrcheck(n5+1,7),zrcheck(n5+1,7)
    REAL(pr) :: xstore(n5+1,7),ystore(n5+1,7),zstore(n5+1,7)
    REAL(pr) :: tguess,sguess,cflat,kappas,curve(4),arclengths
    REAL(pr) :: arclengtht,kappat,slimflat(max_vector_length,2), &
    tlimflat(max_vector_length,2),mag
    REAL(pr), DIMENSION(max_vector_length) :: smin,smax,tmin,tmax
    REAL(pr) :: xcheckps,xcheckdps,ycheckps,ycheckdps,zcheckps,zcheckdps
    REAL(pr) :: xcheckpt,xcheckdpt,ycheckpt,ycheckdpt,zcheckpt,zcheckdpt
    REAL(pr) :: vec1(3),vec2(3),dir(3),origin(3),rots,rotf
    REAL(pr) :: norm(3),eps,rs(2,1),tol4,h,h2,xmin1,xmax1,ymin1,ymax1,zmin1,zmax1
    INTEGER :: q,q5,count,count2,count5, maxiterations, tie2dbreaker, &
    countlines,l10,tie2d,extrude,in1,in2,in3,in4,tie2dstore, maxi10, maxj10
!     INTEGER :: oldcount
    REAL(pr) :: perturbation(3),rnum(3)
    REAL(pr) :: Sinit(3,1),Sdot(3),solx1,soly1,solz1
    REAL(pr) :: tol5,tol6,Ss(3,1),St(3,1),Ssdot(3),Stdot(3)
    REAL(pr), DIMENSION(3,n5) :: xp
    REAL(pr), DIMENSION(3,n5+1) :: xcheckarr
    REAL(pr), DIMENSION(max_vector_length) :: xmin,xmax,ymin,ymax,zmin,zmax
    INTEGER, DIMENSION(max_vector_length) :: nknots,nknott
    LOGICAL :: iscttest(3) = .TRUE.

    IF (analyzing2) &
    PRINT *, 'bsplinesurf',r(69:72),'   754'
    rstore = r

    ! Variable initialization
    tol = 1e-12_pr
    tol2 = 1e-8_pr
    tol3 = 1e-6_pr
    tol4 = 1e-4_pr
    tol5 = 1e-12_pr
    tol6 = 1.0_pr
    h = 1e-13_pr
    h2 = 1e-6_pr
    eps = 3e-8
    xmin=1e12
    xmax=-1e12
    ymin=1e12
    ymax=-1e12
    zmin=1e12
    zmax=-1e12
    xmin1=1e12
    xmax1=-1e12
    ymin1=1e12
    ymax1=-1e12
    zmin1=1e12
    zmax1=-1e12
    xcheck=1e8_pr
    ycheck=1e8_pr
    zcheck=1e8_pr
    xrcheck=1e8_pr
    yrcheck=1e8_pr
    zrcheck=1e8_pr
   xcheckarr = 1e8_pr
    extrude=0
    maxiterations=10
    i11 = 3
    j11 = 3
    j12 = 9
    k12 = 9
    maxi10=10
    maxj10=10
    count = 0
    count5 = 0
    count2 = 0
    xt = 0
    yt = 0
    zt = 0
    xs = 0
    ys = 0
    zs = 0
    xts = 0
    yts = 0
    zts = 0
    solx = 0
    soly = 0
    solz = 0
    tsx = 0
    tsy = 0
    tsz = 0
    rots = 0.0_pr
    rotf = 0.0_pr
    planesurf = 0

    IF (P<r(69:72)) THEN
       P=r(69:72)
    END IF

    IF (analyzing2) THEN
       PRINT *,'bsplinesurf 1101 ',P
    END IF

!     IF (tie==0 .AND. bound==1 .OR. tie==0 .AND. bound==0) THEN

       ! Finding the line in the file
       READ(r(74:80),*) i
       r299 = par_lines(i)%l

       ! Defining the b-spline curve
       c=0
       A=0
       B=0
       D=0
       K1=0

       ! Countlines determines if the spline surface is being used to generate a plane
       countlines = 0
       entity: DO
          countlines = countlines + 1
          IF (c/=0) THEN
             READ(r(74:80),*) i
             r = par_lines(i+1)%l
             r299 = r
          END IF
          DO i=1,80
             IF (r299(i:i)==',' .OR. r299(i:i)==';') THEN
                c=c+1
                IF (c==1) THEN
                   j=i
                ELSEIF (c==2) THEN
                   k=i
                   READ(r299(j+1:k-1),*) K1 ! Upper index of first sum
                ELSEIF (c==3) THEN
                   j=k
                   k=i
                   READ(r299(j+1:k-1),*) K2 ! Upper index of second sum
                ELSEIF (c==4) THEN
                   j=k
                   k=i
                   READ(r299(j+1:k-1),*) M1 ! Degree of first set of basis functions
                ELSEIF (c==5) THEN
                   j=k
                   k=i
                   READ(r299(j+1:k-1),*) M2 ! Degree of second set of basis functions
                   N1=1+K1-M1
                   N2=1+K2-M2

                   ! Number of points in first knot vector
                   A=N1+2*M1

                   ! Number of points in second knot vector
                   B=N2+2*M2

                   ! Number of control points
                   D=(1+K1)*(1+K2)
                END IF
                DO l=0,A
                   IF (c==10+l) THEN
                      j=i
                   ELSEIF (c==10+l+1) THEN
                      k=i
                      IF (k<j) THEN
                         READ(r299(1:k-1),*) knot1(l+1) ! First knot vector
                      ELSE
                         READ(r299(j+1:k-1),*) knot1(l+1)
                      END IF
                   END IF
                END DO
                DO l=A,A+B
                   IF (c==11+l) THEN
                      j=i
                   ELSEIF (c==11+l+1) THEN
                      k=i
                      IF (k<j) THEN
                         READ(r299(1:k-1),*) knot2(l-A+1) ! Second knot vector
                      ELSE
                         READ(r299(j+1:k-1),*) knot2(l-A+1)
                      END IF
                   END IF
                END DO
                DO l=A+B,A+B+D-1
                   IF (c==12+l) THEN
                      j=i
                   ELSEIF (c==12+l+1) THEN
                      k=i
                      IF (k<j) THEN
                         READ(r299(1:k-1),*) weight(l-A-B+1) ! weights of control points on spline configuration
                      ELSE
                         READ(r299(j+1:k-1),*) weight(l-A-B+1)
                      END IF
                   END IF
                END DO
                DO l=A+B+D,A+B+4*D
                   IF (c==12+l) THEN
                      j=i
                   ELSEIF (c==12+l+1) THEN
                      k=i
                      IF (k<j) THEN
                         READ(r299(1:k-1),*) control(l-(A+B+D)+1) ! control points
                      ELSE
                         READ(r299(j+1:k-1),*) control(l-(A+B+D)+1)
                      END IF
                   END IF
                END DO
                IF (c==12+A+B+4*D) THEN
                   j=i
                ELSEIF (c==13+A+B+4*D) THEN
                   k=i
                   IF (k<j) THEN
                      READ(r299(1:k-1),*) U(1) ! Minimum of first knot vector
                   ELSE
                      READ(r299(j+1:k-1),*) U(1)
                   END IF
                END IF
                IF (c==13+A+B+4*D) THEN
                   j=i
                ELSEIF (c==14+A+B+4*D) THEN
                   k=i
                   IF (k<j) THEN
                      READ(r299(1:k-1),*) U(2) ! Maximum of first knot vector
                   ELSE
                      READ(r299(j+1:k-1),*) U(2)
                   END IF
                END IF
                IF (c==14+A+B+4*D) THEN
                   j=i
                ELSEIF (c==15+A+B+4*D) THEN
                   k=i
                   IF (k<j) THEN
                      READ(r299(1:k-1),*) V(1) ! Minimum of second knot vector
                   ELSE
                      READ(r299(j+1:k-1),*) V(1)
                   END IF
                END IF
                IF (c==15+A+B+4*D) THEN
                   j=i
                ELSEIF (c==16+A+B+4*D) THEN
                   k=i
                   IF (k<j) THEN
                      READ(r299(1:k-1),*) V(2) ! Maximum of second knot vector
                   ELSE
                      READ(r299(j+1:k-1),*) V(2)
                   END IF
                END IF
             END IF
             IF (r299(i:i)==';') EXIT entity
          END DO
       END DO entity

       ! Checking to see if control points form a plane or a typical spline surface
       vec1(1)=control(4)-control(1)
       vec2(1)=control(10)-control(4)
       vec1(2)=control(5)-control(2)
       vec2(2)=control(11)-control(5)
       vec1(3)=control(6)-control(3)
       vec2(3)=control(12)-control(6)

       ! Cross product to find normal to plane (if formed by control points)
       ! norm(1) is x direction, norm(2) y direction, norm(3) z direction
       norm(1)=vec1(2)*vec2(3)-vec1(3)*vec2(2)
       norm(2)=-(vec1(1)*vec2(3)-vec1(3)*vec2(1))
       norm(3)=vec1(1)*vec2(2)-vec1(2)*vec2(1)
       IF (analyzing) PRINT *,DOT_PRODUCT(vec1,vec2),' plane check',' 1178'

       IF (ABS(DOT_PRODUCT(vec1,vec2))<=tol2 .AND. D==4) THEN
          IF (analyzing) PRINT *,'plane'
          planesurf=1
       END IF
       IF (analyzing) PRINT *,norm(1:3),'957'
!        PAUSE

       n=0
!       OPEN (UNIT=28,FILE='temp' //slash// 'bsplinesurf.txt')

       basis1 = 0
       basis2 = 0
       IF (bound==1) THEN
          OPEN (UNIT=35,FILE='temp'//slash//'bsplinesurfdat.txt',IOSTAT=ios)
          DO
             READ(UNIT=35,FMT='(A80)',IOSTAT=ios)
             IF (ios/=0) EXIT
          END DO
       END IF
       IF (bound==1) THEN
          CLOSE (UNIT=35)
       END IF
!       PRINT *,'weight = ',weight(1:D)
!       PRINT *,'control = ',control(1:3*D)

       ! Creating Bounding Box For Each Surface Section

       l = 0
    IF (bound==0) THEN
          cflat = 2.0_pr
          count5 = 0
          DO i=0,A-1
             DO n=A,A+B-1
                arclengths=0
                arclengtht=0
                curve=0
                IF (ABS(knot1(i+2)-knot1(i+1))>tol22 .AND. &
                ABS(knot2(n-A+2)-knot2(n-A+1))>tol22) THEN
                   count5 = count5+1
                   DO j=0,j12
                      DO k=0,k12
                         s=knot2(n-A+1)+j*(knot2(n-A+2)-knot2(n-A+1))/j12
                         t=knot1(i+1)+k*(knot1(i+2)-knot1(i+1))/k12
                         IF (s<=knot1(n-A+1)) THEN
                            s = knot1(n-A+1)+tol22
                         END IF
                         IF (t<=knot1(i+1)) THEN
                            t = knot1(i+1)+tol22
                         END IF
                         IF (s>=knot2(n-A+2)) THEN
                            s = knot2(n-A+2)-tol22
                         END IF
                         IF (t>=knot1(i+2)) THEN
                            t = knot1(i+2)-tol22
                         END IF
                         CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                         xcheck(n5+1,1),ycheck(n5+1,1),zcheck(n5+1,1))
                         Sinit(1,1)=xcheck(n5+1,1)
                         Sinit(2,1)=ycheck(n5+1,1)
                         Sinit(3,1)=zcheck(n5+1,1)
                         Sinit=MATMUL(rotmat,Sinit)
                         xcheck(n5+1,1)=Sinit(1,1)
                         ycheck(n5+1,1)=Sinit(2,1)
                         zcheck(n5+1,1)=Sinit(3,1)
                         CALL primes(s,t,xcheckps,ycheckps,zcheckps,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         Sinit(1,1)=xcheckps
                         Sinit(2,1)=ycheckps
                         Sinit(3,1)=zcheckps
                         Sinit=MATMUL(rotmat,Sinit)
                         xcheckps=Sinit(1,1)
                         ycheckps=Sinit(2,1)
                         zcheckps=Sinit(3,1)
                         CALL dprimes(s,t,xcheckdps,ycheckdps,zcheckdps,h2, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         Sinit(1,1)=xcheckdps
                         Sinit(2,1)=ycheckdps
                         Sinit(3,1)=zcheckdps
                         Sinit=MATMUL(rotmat,Sinit)
                         xcheckdps=Sinit(1,1)
                         ycheckdps=Sinit(2,1)
                         zcheckdps=Sinit(3,1)
                         CALL primet(s,t,xcheckpt,ycheckpt,zcheckpt,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         Sinit(1,1)=xcheckpt
                         Sinit(2,1)=ycheckpt
                         Sinit(3,1)=zcheckpt
                         Sinit=MATMUL(rotmat,Sinit)
                         xcheckpt=Sinit(1,1)
                         ycheckpt=Sinit(2,1)
                         zcheckpt=Sinit(3,1)
                         CALL dprimet(s,t,xcheckdpt,ycheckdpt,zcheckdpt,h2, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         Sinit(1,1)=xcheckdpt
                         Sinit(2,1)=ycheckdpt
                         Sinit(3,1)=zcheckdpt
                         Sinit=MATMUL(rotmat,Sinit)
                         xcheckdpt=Sinit(1,1)
                         ycheckdpt=Sinit(2,1)
                         zcheckdpt=Sinit(3,1)
                         IF (curve(1)<SQRT(xcheckdps**2+ycheckdps**2+zcheckdps**2)) &
                         THEN
                            curve(1)=SQRT(xcheckdps**2+ycheckdps**2+zcheckdps**2)
                         END IF
                         curve(2)=curve(2)+xcheckps**2+ycheckps**2+zcheckps**2
                         arclengths=arclengths+SQRT(xcheckps**2+ &
                         ycheckps**2+zcheckps**2)*(knot2(n-A+2)-knot2(n-A+1))/j12
                         IF (curve(3)<SQRT(xcheckdpt**2+ycheckdpt**2+zcheckdpt**2)) &
                         THEN
                            curve(3)=SQRT(xcheckdpt**2+ycheckdpt**2+zcheckdpt**2)
                         END IF
                         curve(4)=curve(4)+xcheckpt**2+ycheckpt**2+zcheckpt**2
                         arclengtht=arclengtht+SQRT(xcheckpt**2+ &
                         ycheckpt**2+zcheckpt**2)*(knot1(i+2)-knot1(i+1))/k12
!                    IF (ABS(zcheck-0.0_pr)<=tol2) THEN
!                       l = l + 1
!                       PRINT *,xcheck(n5+1),ycheck(n5+1),zcheck(n5+1),l,' 1810'
!                    END IF
                      END DO
                   END DO
                   curve(2)=curve(2)/(k12+1)/(j12+1)
                   IF (ABS(curve(2))<tol22) THEN
                      PRINT *,'bad curve(2)'
                      curve(1)=1
                      curve(2)=1
                   END IF
                   kappas=curve(1)/curve(2)
                   arclengths=arclengths/(k12+1)
                   curve(4)=curve(4)/(k12+1)/(j12+1)
                   IF (ABS(curve(4))<tol22) THEN
                      PRINT *,'bad curve(4)'
                      curve(3)=1
                      curve(4)=1
                   END IF
                   kappat=curve(3)/curve(4)
                   arclengtht=arclengtht/(j12+1)
                   IF (ABS(cflat*kappat*arclengtht**(3/2))>12) THEN
                      nknott(count5)=cflat
                   ELSE
                      nknott(count5)=cflat*kappat*arclengtht**(3/2)
                   END IF
                   IF (ABS(cflat*kappas*arclengths**(3/2))>12) THEN
                      nknots(count5)=cflat
                   ELSE
                      nknots(count5)=cflat*kappas*arclengths**(3/2)
                   END IF
                END IF
!                 PRINT *,'nt = ',nknott(count5),tlim(i,1),tlim(i,2)
             END DO
!                 PRINT *,'ns = ',nknots(i),slim(i,1),slim(i,2)
          END DO

          ! Flattening the surface

          count = 0
          count5 = 0
          DO i=0,A-1
             DO n=A,A+B-1
                IF (ABS(knot1(i+2)-knot1(i+1))>tol22 .AND. &
                ABS(knot2(n-A+2)-knot2(n-A+1))>tol22) THEN
!              IF (tie>0) PRINT *,nknots(i),nknott(i),' 1907'
                   count5 = count5+1
                   DO j=0,nknott(count5)
                      DO k=0,nknots(count5)
                         count = count + 1
                         smin(count) = knot2(n-A+1)
                         smax(count) = knot2(n-A+2)
                         tmin(count) = knot1(i+1)
                         tmax(count) = knot1(i+2)
                         IF (nknots(count5)==0) THEN
                            s=knot2(n-A+1)
                         ELSE
                            s=knot2(n-A+1)+k*(knot2(n-A+2)-knot2(n-A+1))/(nknots(count5)+1)
                         END IF
                         IF (nknott(count5)==0) THEN
                            t=knot1(i+1)
                         ELSE
                            t=knot1(i+1)+j*(knot1(i+2)-knot1(i+1))/(nknott(count5)+1)
                         END IF
                         IF (s<=knot1(n-A+1)) THEN
                            s = knot1(n-A+1)+tol22
                         END IF
                         IF (t<=knot1(i+1)) THEN
                            t = knot1(i+1)+tol22
                         END IF
                         IF (s>=knot2(n-A+2)) THEN
                            s = knot2(n-A+2)-tol22
                         END IF
                         IF (t>=knot1(i+2)) THEN
                            t = knot1(i+2)-tol22
                         END IF
                         slimflat(count,1)=s
                         tlimflat(count,1)=t
                         smin(count)=knot2(n-A+1)
                         smax(count)=knot2(n-A+2)
                         tmin(count)=knot1(i+1)
                         tmax(count)=knot1(i+2)
                         IF (nknots(count5)==0) THEN
                            slimflat(count,2)=knot2(n-A+2)-tol22
                         ELSE
                            slimflat(count,2)=knot2(n-A+1)+(k+1)* &
                            (knot2(n-A+2)-knot2(n-A+1))/(nknots(count5)+1)-tol22
                         END IF
                         IF (nknott(count5)==0) THEN
                            tlimflat(count,2)=knot1(i+2)-tol22
                         ELSE
                            tlimflat(count,2)=knot1(i+1)+(j+1)* &
                            (knot1(i+2)-knot1(i+1))/(nknott(count5)+1)-tol22
                         END IF
      !                    PRINT *,slimflat(count,1),slimflat(count,2), &
      !                    tlimflat(count,1),tlimflat(count,2),nknots(i),nknott(i), &
      !                    i,' 1941'
      !                    PRINT *,slim(i,1),slim(i,2),tlim(i,1),tlim(i,2),' 1942'
                      END DO
                   END DO
                END IF
             END DO
          END DO
          IF (analyzing2) PRINT *,'count = ',count,' 2096'

       IF (bound==0) THEN
          DO i=1,count
             DO j=0,j12
                DO k=0,k12
                   s=slimflat(i,1)+j*(slimflat(i,2)-slimflat(i,1))/j12
                   t=tlimflat(i,1)+k*(tlimflat(i,2)-tlimflat(i,1))/k12
                   CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                   xcheck(n5+1,1),ycheck(n5+1,1),zcheck(n5+1,1))
                   Sinit(1,1)=xcheck(n5+1,1)
                   Sinit(2,1)=ycheck(n5+1,1)
                   Sinit(3,1)=zcheck(n5+1,1)
                   Sinit=MATMUL(rotmat,Sinit)
                   xcheck(n5+1,1)=Sinit(1,1)
                   ycheck(n5+1,1)=Sinit(2,1)
                   zcheck(n5+1,1)=Sinit(3,1)
!                    PRINT *,xcheck(n5+1,1),ycheck(n5+1,1),zcheck(n5+1,1),' 2113'
                   IF (xcheck(n5+1,1)-eps<xmin(i)) THEN
                      xmin(i)=xcheck(n5+1,1)-eps
                   END IF
                   IF (xcheck(n5+1,1)-eps<xmin1) THEN
                      xmin1=xcheck(n5+1,1)-eps
                   END IF
                   IF (xmin(i)<xmino(1,objects)) THEN
                      xmino(1,objects)=xmin(i)
                   END IF
                   IF (xmax(i)<xcheck(n5+1,1)+eps) THEN
                      xmax(i)=xcheck(n5+1,1)+eps
                   END IF
                   IF (xmax1<xcheck(n5+1,1)+eps) THEN
                      xmax1=xcheck(n5+1,1)+eps
                   END IF
                   IF (xmaxo(1,objects)<xmax(i)) THEN
                      xmaxo(1,objects)=xmax(i)
                   END IF
                   IF (ycheck(n5+1,1)-eps<ymin(i)) THEN
                      ymin(i)=ycheck(n5+1,1)-eps
                   END IF
                   IF (ycheck(n5+1,1)-eps<ymin1) THEN
                      ymin1=ycheck(n5+1,1)-eps
                   END IF
                   IF (ymin(i)<xmino(2,objects)) THEN
                      xmino(2,objects)=ymin(i)
                   END IF
                   IF (ymax(i)<ycheck(n5+1,1)+eps) THEN
                      ymax(i)=ycheck(n5+1,1)+eps
                   END IF
                   IF (ymax1<ycheck(n5+1,1)+eps) THEN
                      ymax1=ycheck(n5+1,1)+eps
                   END IF
                   IF (xmaxo(2,objects)<ymax(i)) THEN
                      xmaxo(2,objects)=ymax(i)
                   END IF
                   IF (zcheck(n5+1,1)-eps<zmin(i)) THEN
                      zmin(i)=zcheck(n5+1,1)-eps
                   END IF
                   IF (zcheck(n5+1,1)-eps<zmin1) THEN
                      zmin1=zcheck(n5+1,1)-eps
                   END IF
                   IF (zmin(i)<xmino(3,objects)) THEN
                      xmino(3,objects)=zmin(i)
                   END IF
                   IF (zmax(i)<zcheck(n5+1,1)+eps) THEN
                      zmax(i)=zcheck(n5+1,1)+eps
                   END IF
                   IF (zmax1<zcheck(n5+1,1)+eps) THEN
                      zmax1=zcheck(n5+1,1)+eps
                   END IF
                   IF (xmaxo(3,objects)<zmax(i)) THEN
                      xmaxo(3,objects)=zmax(i)
                   END IF
                END DO
             END DO
          END DO
       END IF
    END IF
!     IF (tie==0 .AND. bound==0) PRINT *,xmino(1,objects),xmaxo(1,objects),xmino(2,objects),xmaxo(2,objects),xmino(3,objects),xmaxo(3,objects)

       ! When there are no revolved surfaces, just find intersections of regular objects
       IF (rotation==0) nrotlines=1
       IF (rotation==0) OPEN (UNIT=33,FILE='temp' //slash// 'linerot.txt', &
       IOSTAT=ios)

    ! Find intersections for all revolved surfaces
    DO l10=1,nrotlines

       ! Finding direction of axes of rotation if revolved surfaces exist
       IF (rotation==0) THEN
          READ (UNIT=33,FMT='(E16.9,1x,E16.9,1x,E16.9)',IOSTAT=ios) &
          axisrot(1,:)
          READ (UNIT=33,FMT='(E16.9,1x,E16.9,1x,E16.9)',IOSTAT=ios) &
          axisrot(2,:)
          READ (UNIT=33,FMT='(E16.9,1x,E16.9,1x,E16.9)',IOSTAT=ios)
          READ (UNIT=33,FMT='(E16.9,1x,E16.9,1x,E16.9)',IOSTAT=ios)
          wline(1)=(axisrot(1,1)-axisrot(2,1))/SQRT((axisrot(2,1)- &
          axisrot(1,1))**2+(axisrot(2,2)-axisrot(1,2))**2+ &
          (axisrot(2,3)-axisrot(1,3))**2)
          wline(2)=(axisrot(1,2)-axisrot(2,2))/SQRT((axisrot(2,1)- &
          axisrot(1,1))**2+(axisrot(1,2)-axisrot(2,2))**2+ &
          (axisrot(2,3)-axisrot(1,3))**2)
          wline(3)=(axisrot(1,3)-axisrot(2,3))/SQRT((axisrot(2,1)- &
          axisrot(1,1))**2+(axisrot(2,2)-axisrot(1,2))**2+ &
          (axisrot(2,3)-axisrot(1,3))**2)
       END IF
!        PRINT *,rotation,bound,xmino(1,objects),xmaxo(1,objects),xmino(2,objects),xmaxo(2,objects),xmino(3,objects),xmaxo(3,objects)
!        PRINT *,wline(1),wline(2),wline(3)
       IF (bound==0) THEN
          CALL CPU_TIME(time1)

!           PRINT *,'x',xmino(1,objects),xmaxo(1,objects)
!           PRINT *,'y',xmino(2,objects),xmaxo(2,objects)
!           PRINT *,'z',xmino(3,objects),xmaxo(3,objects)
          dir(1)=1.0_pr; dir(2)=0.0_pr; dir(3)=0.0_pr;
          DO l=1,n5
          IF (analyzing2) PRINT *,l,n5,' 2219'
!               PRINT *, xmino(1,objects),xmaxo(1,objects),xp(1,l),xmino(2,objects),xmaxo(2,objects),xp(2,l),xmino(3,objects),xmaxo(3,objects),xp(3,l)
!               PRINT *, tie, planesurf, l

             IF (tie==0 .OR. tie==l .OR. planesurf == 1 .AND. tie == 0 &
             .OR. planesurf == 1 .AND. tie == l) THEN
                IF (xp(2,l)<ymin1 .AND. xp(3,l)<zmin1 .AND. xp(1,l)<xmin1 &
                .OR. xp(2,l)>ymax1 .AND. xp(3,l)>zmax1 .AND. xp(1,l)>xmax1 &
                .OR. xp(2,l)<ymin1 .AND. xp(3,l)>zmax1 .AND. xp(1,l)>xmax1 &
                .OR. xp(3,l)<zmin1 .AND. xp(2,l)>ymax1 .AND. xp(1,l)>xmax1 &
                .OR. xp(1,l)<xmin1 .AND. xp(3,l)>zmax1 .AND. xp(2,l)>ymax1 &
                .OR. xp(1,l)>xmax1 .AND. xp(2,l)<ymin1 .AND. xp(3,l)<zmin1 &
                .OR. xp(2,l)>ymax1 .AND. xp(1,l)<xmin1 .AND. xp(3,l)<zmin1 &
                .OR. xp(3,l)>zmax1 .AND. xp(2,l)<ymin1 .AND. xp(1,l)<xmin1) THEN
                ELSE
!                    PRINT *,'x ',xp(1,l),xmin1,xmax1
!                    PRINT *,'y ',xp(2,l),ymin1,ymax1
!                    PRINT *,'z ',xp(3,l),zmin1,zmax1
!                    PRINT *,'l ',l,n5
                   DO i=1,count
                      CALL isecttest(iscttest,xp(:,l),xmin(i),xmax(i),ymin(i), &
                      ymax(i),zmin(i),zmax(i))
                      IF (xp(2,l)>ymin1 .AND. xp(2,l)<ymax1 .AND. xp(3,l)>zmin1 .AND. xp(3,l)<zmax1 &
                      .AND. iscttest(1) .AND. bound==0) THEN

                         dir(1)=1; dir(2)=0; dir(3)=0;
                         norm0(1)=dir(2); norm0(2)=-dir(1); norm0(3)=0;
                         norm1(1)=norm0(2)*dir(3)-norm0(3)*dir(2)
                         norm1(2)=-(norm0(1)*dir(3)-norm0(3)*dir(1))
                         norm1(3)=norm0(1)*dir(2)-norm0(2)*dir(1)
                         origin(1)=xp(1,l); origin(2)=xp(2,l); origin(3)=xp(3,l);
                         d0=DOT_PRODUCT(-norm0,origin)
                         d1=DOT_PRODUCT(-norm1,origin)
                         CALL RANDOM_NUMBER(sguess)
                         s=slimflat(i,1)+sguess*(slimflat(i,2)-slimflat(i,1))
                         CALL RANDOM_NUMBER(tguess)
                         t=tlimflat(i,1)+tguess*(tlimflat(i,2)-tlimflat(i,1))
                         CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                         xcheck(l,7),ycheck(l,7),zcheck(l,7))
                         Sinit(1,1)=xcheck(l,7)
                         Sinit(2,1)=ycheck(l,7)
                         Sinit(3,1)=zcheck(l,7)
                         Sinit=MATMUL(rotmat,Sinit)
                         xcheck(l,7)=Sinit(1,1)
                         ycheck(l,7)=Sinit(2,1)
                         zcheck(l,7)=Sinit(3,1)
                         sguess=s
                         tguess=t
                         CALL primes(s,t,xcheckps,ycheckps,zcheckps,h, &
                            K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         CALL primet(s,t,xcheckpt,ycheckpt,zcheckpt,h, &
                            K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         Ss(1,1)=xcheckps
                         Ss(2,1)=ycheckps
                         Ss(3,1)=zcheckps
                         St(1,1)=xcheckpt
                         St(2,1)=ycheckpt
                         St(3,1)=zcheckpt
                         Ss=MATMUL(rotmat,Ss)
                         St=MATMUL(rotmat,St)
                         Ssdot(1)=Ss(1,1); Ssdot(2)=Ss(2,1); Ssdot(3)=Ss(3,1)
                         Stdot(1)=St(1,1); Stdot(2)=St(2,1); Stdot(3)=St(3,1)
                         matA(1,1)=DOT_PRODUCT(norm0,Ssdot)
                         matA(1,2)=DOT_PRODUCT(norm0,Stdot)
                         matA(2,1)=DOT_PRODUCT(norm1,Ssdot)
                         matA(2,2)=DOT_PRODUCT(norm1,Stdot)

                         detA=matA(1,1)*matA(2,2)-matA(1,2)*matA(2,1)
                         count5 = 0
                         DO WHILE (ABS(detA)<tol2)
                            count5 = count5 + 1
                            IF (count5 == 11) THEN
                               EXIT
                            END IF
                            CALL RANDOM_NUMBER(sguess)
                            s=slimflat(i,1)+sguess*(slimflat(i,2)-slimflat(i,1))
                            CALL RANDOM_NUMBER(tguess)
                            t=tlimflat(i,1)+tguess*(tlimflat(i,2)-tlimflat(i,1))
                            sguess=s
                            tguess=t
                            CALL primes(s,t,xcheckps,ycheckps,zcheckps,h, &
                            K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                            CALL primet(s,t,xcheckpt,ycheckpt,zcheckpt,h, &
                            K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                            Ss(1,1)=xcheckps
                            Ss(2,1)=ycheckps
                            Ss(3,1)=zcheckps
                            St(1,1)=xcheckpt
                            St(2,1)=ycheckpt
                            St(3,1)=zcheckpt
                            Ss=MATMUL(rotmat,Ss)
                            St=MATMUL(rotmat,St)
                            Ssdot(1)=Ss(1,1); Ssdot(2)=Ss(2,1); Ssdot(3)=Ss(3,1)
                            Stdot(1)=St(1,1); Stdot(2)=St(2,1); Stdot(3)=St(3,1)
                            matA(1,1)=DOT_PRODUCT(norm0,Ssdot)
                            matA(1,2)=DOT_PRODUCT(norm0,Stdot)
                            matA(2,1)=DOT_PRODUCT(norm1,Ssdot)
                            matA(2,2)=DOT_PRODUCT(norm1,Stdot)
                            detA=matA(1,1)*matA(2,2)-matA(1,2)*matA(2,1)
                         END DO

                         t=tlimflat(i,1)
                         s=slimflat(i,1)
                         CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                         xcheck(l,7),ycheck(l,7),zcheck(l,7))
                         Sinit(1,1)=xcheck(l,7)
                         Sinit(2,1)=ycheck(l,7)
                         Sinit(3,1)=zcheck(l,7)
                         Sinit=MATMUL(rotmat,Sinit)
                         xcheck(l,7)=Sinit(1,1)
                         ycheck(l,7)=Sinit(2,1)
                         zcheck(l,7)=Sinit(3,1)

                         previous = 1e10_pr
                         stnext(1,1)=sguess
                         stnext(2,1)=tguess
                         stdelta = 0.0_pr
                         tau = 0.1_pr
                         DO m = 1, maxiterations
                            s = stnext(1,1)
                            t = stnext(2,1)
                            CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                            xcheck(l,7),ycheck(l,7),zcheck(l,7))
                            Sinit(1,1)=xcheck(l,7)
                            Sinit(2,1)=ycheck(l,7)
                            Sinit(3,1)=zcheck(l,7)
                            Sinit=MATMUL(rotmat,Sinit)
                            xcheck(l,7)=Sinit(1,1)
                            ycheck(l,7)=Sinit(2,1)
                            zcheck(l,7)=Sinit(3,1)
                            CALL primes(s,t,xcheckps,ycheckps,zcheckps,h, &
                            K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                            CALL primet(s,t,xcheckpt,ycheckpt,zcheckpt,h, &
                            K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                            Ss(1,1)=xcheckps
                            Ss(2,1)=ycheckps
                            Ss(3,1)=zcheckps
                            St(1,1)=xcheckpt
                            St(2,1)=ycheckpt
                            St(3,1)=zcheckpt
                            Ss=MATMUL(rotmat,Ss)
                            St=MATMUL(rotmat,St)
                            Ssdot(1)=Ss(1,1); Ssdot(2)=Ss(2,1); Ssdot(3)=Ss(3,1)
                            Stdot(1)=St(1,1); Stdot(2)=St(2,1); Stdot(3)=St(3,1)
                            matA(1,1)=DOT_PRODUCT(norm0,Ssdot)
                            matA(1,2)=DOT_PRODUCT(norm0,Stdot)
                            matA(2,1)=DOT_PRODUCT(norm1,Ssdot)
                            matA(2,2)=DOT_PRODUCT(norm1,Stdot)
                            detA=matA(1,1)*matA(2,2)-matA(1,2)*matA(2,1)
                            IF (ABS(detA) < tol22) THEN
                               detA = tol22
                            END IF
                            invA(1,1)=matA(2,2)/detA
                            invA(1,2)=-matA(1,2)/detA
                            invA(2,1)=-matA(2,1)/detA
                            invA(2,2)=matA(1,1)/detA
                            ! IF (analyzing) PRINT *,invA,l
                            Sdot(1)=Sinit(1,1)
                            Sdot(2)=Sinit(2,1)
                            Sdot(3)=Sinit(3,1)
                            rs(1,1)=DOT_PRODUCT(norm0,Sdot)+d0
                            rs(2,1)=DOT_PRODUCT(norm1,Sdot)+d1
                            stdeltaprev=stdelta
                            stdelta=RESHAPE(MATMUL(invA,rs),(/2/))
                            tauprev = tau
                            IF(DOT_PRODUCT((stdeltaprev-stdelta),(stdeltaprev-stdelta))> &
                            tol22) THEN
                               tau = tauprev*DOT_PRODUCT((stdeltaprev-stdelta), &
                               stdeltaprev)/DOT_PRODUCT((stdeltaprev-stdelta), &
                               (stdeltaprev-stdelta))
                            ELSE
                               tau = 1
                            END IF
                            stdelta2(1,1)=stdelta(1)
                            stdelta2(2,1)=stdelta(2)
                            stnext=stnext-tau*stdelta2
                            IF (SQRT((rs(1,1))**2+(rs(2,1))**2) <= &
                            previous+tol22) THEN
                               previous = SQRT((rs(1,1))**2+(rs(2,1))**2)
                               stnext(1,1)=stnext(1,1)
                               stnext(2,1)=stnext(2,1)
   !                             IF (l==l) &
   !                             PRINT *,'iterations = ',m, '          2314'
   !                             IF (l==l) &
   !                             PRINT *,stnext(1,1),stnext(2,1),    '2316'
   !                             IF (l==l) &
   !                             PRINT *,xp(1,l),xcheck(l,7),xp(2,l),ycheck(l,7),xp(3,l), &
   !                             zcheck(l,7),' 2319'
   !                             IF (l==l) &
   !                             PRINT *,'previous = ',previous, '          2321'
                            ELSE
                               IF (l==n5+1) &
                               PRINT *,'iterations = ',m, '          2231'
                               IF (l==n5+1) &
                               PRINT *,stnext(1,1),stnext(2,1),    '2233'
                               IF (l==n5+1) &
                               PRINT *,xp(1,l),xcheck(l,7),xp(2,l),ycheck(l,7),xp(3,l), &
                               zcheck(l,7),' 2236'
   !                             EXIT
                            END IF
                            IF (previous <= tol22) THEN
                               IF (l==n5+1) &
                               PRINT *,'iterations = ',m, '          2241'
                               IF (l==n5+1) &
                               PRINT *,stnext(1,1),stnext(2,1),    '2243'
                               IF (l==n5+1) &
                               PRINT *,xp(1,l),xcheck(l,7),xp(2,l),ycheck(l,7),xp(3,l), &
                               zcheck(l,7),' 2246'
                               EXIT
                            END IF
                            IF (stnext(1,1)<V(1)-tol6 .OR. stnext(1,1)>V(2)+tol6 &
                            .OR. stnext(2,1)<U(1)-tol6 .OR. stnext(2,1)>U(2)+tol6) THEN
                               EXIT
                            END IF
                            IF (stnext(1,1)>V(1)-tol6 .AND. stnext(1,1)<V(1)-tol22) THEN
                               stnext(1,1) = V(1)+tol22
                            END IF
                            IF (stnext(1,1)<V(2)+tol6 .AND. stnext(1,1)>V(2)+tol22) THEN
                               stnext(1,1) = V(2)-tol22
                            END IF
                            IF (stnext(2,1)>U(1)-tol6 .AND. stnext(2,1)<U(1)-tol22) THEN
                               stnext(2,1) = U(1)+tol22
                            END IF
                            IF (stnext(2,1)<U(2)+tol6 .AND. stnext(2,1)>U(2)+tol22) THEN
                               stnext(2,1) = U(2)-tol22
                            END IF
                            IF (m==maxiterations .AND. l==n5+1) THEN
                               PRINT *,'maxiterations',' 2270'
                               PRINT *,'iterations = ',m, '          2271'
                               PRINT *,stnext(1,1),stnext(2,1),    '2272'
                               PRINT *,xp(1,l),xcheck(l,7),xp(2,l),ycheck(l,7),xp(3,l), &
                               zcheck(l,7),' 2274'
                            END IF
                         END DO
   !                       PRINT *,'s = ',s,slimflat(i,1),slimflat(i,2)
   !                       PRINT *,'t = ',t,tlimflat(i,1),tlimflat(i,2)
                         s = stnext(1,1)
                         t = stnext(2,1)
                         CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                         xcheck(l,7),ycheck(l,7),zcheck(l,7))
                         Sinit(1,1)=xcheck(l,7)
                         Sinit(2,1)=ycheck(l,7)
                         Sinit(3,1)=zcheck(l,7)
                         Sinit=MATMUL(rotmat,Sinit)
                         xcheck(l,7)=Sinit(1,1)
                         ycheck(l,7)=Sinit(2,1)
                         zcheck(l,7)=Sinit(3,1)
   !                       IF (SQRT((xp(2,l)-ycheck(l,7))**2+(xp(3,l)-zcheck(l,7))**2)<= &
   !                       tol4 .AND. tlimflat(i,1)<=t &
   !                       .AND. t<=tlimflat(i,2) &
   !                       .AND. slimflat(i,1)<=s &
   !                       .AND. s<=slimflat(i,2)) THEN
                         IF (SQRT((xp(2,l)-ycheck(l,7))**2+(xp(3,l)-zcheck(l,7))**2)<= &
                         tol4 .AND. tmin(i)-tol2<=t &
                         .AND. t<=tmax(i)+tol2 &
                         .AND. smin(i)-tol2<=s &
                         .AND. s<=smax(i)+tol2) THEN
                            isect3d(l)=isect3d(l)+(SIGN(1.0_pr,xcheck(l,7)- &
                            xp(1,l)-tol22)+1.0_pr)/2.0_pr
                            IF (ABS((SIGN(1.0_pr,xcheck(l,7)-xp(1,l)-tol22)+ &
                            1.0_pr)/2.0_pr-1)<=tol22) THEN
                               xcheck(l,1)=xcheck(l,7)
                               ycheck(l,1)=ycheck(l,7)
                               zcheck(l,1)=zcheck(l,7)
                               xisect1(l,isect3d(l))=SQRT(s**2+t**2)
                               IF (isect3d(l)>1) THEN
                                  DO m=1,isect3d(l)-1
                                     IF (ABS(xisect1(l,m)-SQRT(s**2+t**2))<=tol3) &
                                     THEN
                                        isect3d(l) = isect3d(l) - 1
                                        EXIT
                                     END IF
                                  END DO
                               END IF
                            END IF
                            isect3d2(l)=isect3d2(l)+(SIGN(1.0_pr,xp(1,l)- &
                            xcheck(l,7)-tol22)+1.0_pr)/2.0_pr
                            IF (ABS((SIGN(1.0_pr,xp(1,l)-xcheck(l,7)-tol22)+ &
                            1.0_pr)/2.0_pr-1)<=tol22) THEN
                               xcheck(l,2)=xcheck(l,7)
                               ycheck(l,2)=ycheck(l,7)
                               zcheck(l,2)=zcheck(l,7)
                               xisect2(l,isect3d2(l))=SQRT(s**2+t**2)
                               IF (isect3d2(l)>1) THEN
                                  DO m=1,isect3d2(l)-1
                                     IF (ABS(xisect2(l,m)-SQRT(s**2+t**2))<=tol3) &
                                     THEN
                                        isect3d2(l) = isect3d2(l) - 1
                                        EXIT
                                     END IF
                                  END DO
                               END IF
                            END IF
                            IF (l==n5+1) &
                            PRINT *,'x-direction',' 2251'
                            IF (l==n5+1) &
                            PRINT *,'sguess = ',s,' 2253'
                            IF (l==n5+1) &
                            PRINT *,'tguess = ',t,' 2255'
                            IF (l==n5+1) &
                            PRINT *,xp(1,l),xp(2,l),xp(3,l),l,' 2257'
                            IF (l==n5+1) &
                            PRINT *,xcheck(l,7),ycheck(l,7),zcheck(l,7),' 2259'
                            IF (l==n5+1) &
                            PRINT *,isect3d(l),isect3d2(l),isect3d3(l), &
                            isect3d4(l),isect3d5(l),isect3d6(l),' 2262'
                         END IF
                      END IF
                   IF (xp(1,l)>xmin1 .AND. xp(1,l)<xmax1 .AND. xp(3,l)>zmin1 .AND. xp(3,l)<zmax1 &
                      .AND. iscttest(2) .AND. bound==0 .AND. rotation==0) THEN

                      dir(1)=0; dir(2)=1; dir(3)=0;
                      norm0(1)=0; norm0(2)=dir(3); norm0(3)=-dir(2);
                      norm1(1)=norm0(2)*dir(3)-norm0(3)*dir(2)
                      norm1(2)=-(norm0(1)*dir(3)-norm0(3)*dir(1))
                      norm1(3)=norm0(1)*dir(2)-norm0(2)*dir(1)
                      origin(1)=xp(1,l); origin(2)=xp(2,l); origin(3)=xp(3,l);
                      d0=DOT_PRODUCT(-norm0,origin)
                      d1=DOT_PRODUCT(-norm1,origin)
                      CALL RANDOM_NUMBER(sguess)
                      s=slimflat(i,1)+sguess*(slimflat(i,2)-slimflat(i,1))
                      CALL RANDOM_NUMBER(tguess)
                      t=tlimflat(i,1)+tguess*(tlimflat(i,2)-tlimflat(i,1))
                      CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                      xcheck(l,7),ycheck(l,7),zcheck(l,7))
                      Sinit(1,1)=xcheck(l,7)
                      Sinit(2,1)=ycheck(l,7)
                      Sinit(3,1)=zcheck(l,7)
                      Sinit=MATMUL(rotmat,Sinit)
                      xcheck(l,7)=Sinit(1,1)
                      ycheck(l,7)=Sinit(2,1)
                      zcheck(l,7)=Sinit(3,1)
                      sguess=s
                      tguess=t
                      CALL primes(s,t,xcheckps,ycheckps,zcheckps,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                      CALL primet(s,t,xcheckpt,ycheckpt,zcheckpt,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                      Ss(1,1)=xcheckps
                      Ss(2,1)=ycheckps
                      Ss(3,1)=zcheckps
                      St(1,1)=xcheckpt
                      St(2,1)=ycheckpt
                      St(3,1)=zcheckpt
                      Ss=MATMUL(rotmat,Ss)
                      St=MATMUL(rotmat,St)
                      Ssdot(1)=Ss(1,1); Ssdot(2)=Ss(2,1); Ssdot(3)=Ss(3,1)
                      Stdot(1)=St(1,1); Stdot(2)=St(2,1); Stdot(3)=St(3,1)
                      matA(1,1)=DOT_PRODUCT(norm0,Ssdot)
                      matA(1,2)=DOT_PRODUCT(norm0,Stdot)
                      matA(2,1)=DOT_PRODUCT(norm1,Ssdot)
                      matA(2,2)=DOT_PRODUCT(norm1,Stdot)

                      detA=matA(1,1)*matA(2,2)-matA(1,2)*matA(2,1)
                      count5 = 0
                      DO WHILE (ABS(detA)<tol2)
                         count5 = count5 + 1
                         IF (count5 == 11) THEN
                            EXIT
                         END IF
                         CALL RANDOM_NUMBER(sguess)
                         s=slimflat(i,1)+sguess*(slimflat(i,2)-slimflat(i,1))
                         CALL RANDOM_NUMBER(tguess)
                         t=tlimflat(i,1)+tguess*(tlimflat(i,2)-tlimflat(i,1))
                         sguess=s
                         tguess=t
                         CALL primes(s,t,xcheckps,ycheckps,zcheckps,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         CALL primet(s,t,xcheckpt,ycheckpt,zcheckpt,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         Ss(1,1)=xcheckps
                         Ss(2,1)=ycheckps
                         Ss(3,1)=zcheckps
                         St(1,1)=xcheckpt
                         St(2,1)=ycheckpt
                         St(3,1)=zcheckpt
                         Ss=MATMUL(rotmat,Ss)
                         St=MATMUL(rotmat,St)
                         Ssdot(1)=Ss(1,1); Ssdot(2)=Ss(2,1); Ssdot(3)=Ss(3,1)
                         Stdot(1)=St(1,1); Stdot(2)=St(2,1); Stdot(3)=St(3,1)
                         matA(1,1)=DOT_PRODUCT(norm0,Ssdot)
                         matA(1,2)=DOT_PRODUCT(norm0,Stdot)
                         matA(2,1)=DOT_PRODUCT(norm1,Ssdot)
                         matA(2,2)=DOT_PRODUCT(norm1,Stdot)
                         detA=matA(1,1)*matA(2,2)-matA(1,2)*matA(2,1)
                      END DO

                      t=tlimflat(i,1)
                      s=slimflat(i,1)
                      CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                      xcheck(l,7),ycheck(l,7),zcheck(l,7))
                      Sinit(1,1)=xcheck(l,7)
                      Sinit(2,1)=ycheck(l,7)
                      Sinit(3,1)=zcheck(l,7)
                      Sinit=MATMUL(rotmat,Sinit)
                      xcheck(l,7)=Sinit(1,1)
                      ycheck(l,7)=Sinit(2,1)
                      zcheck(l,7)=Sinit(3,1)

                      previous = 1e10_pr
                      stnext(1,1)=sguess
                      stnext(2,1)=tguess
                      stdelta = 0.0_pr
                      tau = 0.1_pr
                      DO m = 1, maxiterations
                         s = stnext(1,1)
                         t = stnext(2,1)
                         CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                         xcheck(l,7),ycheck(l,7),zcheck(l,7))
                         Sinit(1,1)=xcheck(l,7)
                         Sinit(2,1)=ycheck(l,7)
                         Sinit(3,1)=zcheck(l,7)
                         Sinit=MATMUL(rotmat,Sinit)
                         xcheck(l,7)=Sinit(1,1)
                         ycheck(l,7)=Sinit(2,1)
                         zcheck(l,7)=Sinit(3,1)
                         CALL primes(s,t,xcheckps,ycheckps,zcheckps,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         CALL primet(s,t,xcheckpt,ycheckpt,zcheckpt,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         Ss(1,1)=xcheckps
                         Ss(2,1)=ycheckps
                         Ss(3,1)=zcheckps
                         St(1,1)=xcheckpt
                         St(2,1)=ycheckpt
                         St(3,1)=zcheckpt
                         Ss=MATMUL(rotmat,Ss)
                         St=MATMUL(rotmat,St)
                         Ssdot(1)=Ss(1,1); Ssdot(2)=Ss(2,1); Ssdot(3)=Ss(3,1)
                         Stdot(1)=St(1,1); Stdot(2)=St(2,1); Stdot(3)=St(3,1)
                         matA(1,1)=DOT_PRODUCT(norm0,Ssdot)
                         matA(1,2)=DOT_PRODUCT(norm0,Stdot)
                         matA(2,1)=DOT_PRODUCT(norm1,Ssdot)
                         matA(2,2)=DOT_PRODUCT(norm1,Stdot)
                         detA=matA(1,1)*matA(2,2)-matA(1,2)*matA(2,1)
                         IF (ABS(detA) < tol22) THEN
                            detA = tol22
                         END IF
                         invA(1,1)=matA(2,2)/detA
                         invA(1,2)=-matA(1,2)/detA
                         invA(2,1)=-matA(2,1)/detA
                         invA(2,2)=matA(1,1)/detA
                         ! IF (analyzing) PRINT *,invA,l
                         Sdot(1)=Sinit(1,1)
                         Sdot(2)=Sinit(2,1)
                         Sdot(3)=Sinit(3,1)
                         rs(1,1)=DOT_PRODUCT(norm0,Sdot)+d0
                         rs(2,1)=DOT_PRODUCT(norm1,Sdot)+d1
                         stdeltaprev=stdelta
                         stdelta=RESHAPE(MATMUL(invA,rs),(/2/))
                         tauprev = tau
                         IF(DOT_PRODUCT((stdeltaprev-stdelta),(stdeltaprev-stdelta))> &
                         tol22) THEN
                            tau = tauprev*DOT_PRODUCT((stdeltaprev-stdelta), &
                            stdeltaprev)/DOT_PRODUCT((stdeltaprev-stdelta), &
                            (stdeltaprev-stdelta))
                         ELSE
                            tau = 1
                         END IF
                         stdelta2(1,1)=stdelta(1)
                         stdelta2(2,1)=stdelta(2)
                         stnext=stnext-tau*stdelta2
                         IF (SQRT((rs(1,1))**2+(rs(2,1))**2) <= &
                         previous+tol22) THEN
                            previous = SQRT((rs(1,1))**2+(rs(2,1))**2)
                            stnext(1,1)=stnext(1,1)
                            stnext(2,1)=stnext(2,1)
                         ELSE
                            IF (l==n5+1) &
                            PRINT *,'iterations = ',m, '          2520'
                            IF (l==n5+1) &
                            PRINT *,stnext(1,1),stnext(2,1),    '2522'
                            IF (l==n5+1) &
                            PRINT *,xp(1,l),xcheck(l,7),xp(2,l),ycheck(l,7),xp(3,l), &
                            zcheck(l,7),' 2525'
                            IF (l==n5+1) &
                            PRINT *,SQRT((rs(1,1))**2+(rs(2,1))**2),previous
!                             EXIT
                         END IF
                         IF (previous <= tol22) THEN
                            IF (l==n5+1) &
                            PRINT *,'iterations = ',m, '          2530'
                            IF (l==n5+1) &
                            PRINT *,stnext(1,1),stnext(2,1),    '2532'
                            IF (l==n5+1) &
                            PRINT *,xp(1,l),xcheck(l,7),xp(2,l),ycheck(l,7),xp(3,l), &
                            zcheck(l,7),' 2535'
                            EXIT
                         END IF
                         IF (stnext(1,1)<V(1)-tol6 .OR. stnext(1,1)>V(2)+tol6 &
                         .OR. stnext(2,1)<U(1)-tol6 .OR. stnext(2,1)>U(2)+tol6) THEN
                            EXIT
                         END IF
                         IF (stnext(1,1)>V(1)-tol6 .AND. stnext(1,1)<V(1)-tol22) THEN
                            stnext(1,1) = V(1)+tol22
                         END IF
                         IF (stnext(1,1)<V(2)+tol6 .AND. stnext(1,1)>V(2)+tol22) THEN
                            stnext(1,1) = V(2)-tol22
                         END IF
                         IF (stnext(2,1)>U(1)-tol6 .AND. stnext(2,1)<U(1)-tol22) THEN
                            stnext(2,1) = U(1)+tol22
                         END IF
                         IF (stnext(2,1)<U(2)+tol6 .AND. stnext(2,1)>U(2)+tol22) THEN
                            stnext(2,1) = U(2)-tol22
                         END IF
                         IF (m==maxiterations .AND. l==n5+1) THEN
                            PRINT *,'maxiterations',' 2570'
                            PRINT *,'iterations = ',m, '          2571'
                            PRINT *,stnext(1,1),stnext(2,1),    '2572'
                            PRINT *,xp(1,l),xcheck(l,7),xp(2,l),ycheck(l,7),xp(3,l), &
                            zcheck(l,7),' 2574'
                         END IF
                      END DO
                      s = stnext(1,1)
                      t = stnext(2,1)
                      CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                      xcheck(l,7),ycheck(l,7),zcheck(l,7))
                      Sinit(1,1)=xcheck(l,7)
                      Sinit(2,1)=ycheck(l,7)
                      Sinit(3,1)=zcheck(l,7)
                      Sinit=MATMUL(rotmat,Sinit)
                      xcheck(l,7)=Sinit(1,1)
                      ycheck(l,7)=Sinit(2,1)
                      zcheck(l,7)=Sinit(3,1)
! !                          IF (SQRT((xp(1,l)-xcheck(l,7))**2+(xp(3,l)-zcheck(l,7))**2)<= &
! !                          tol4 .AND. tlimflat(i,1)<=t &
! !                          .AND. t<=tlimflat(i,2) &
! !                          .AND. slimflat(i,1)<=s &
! !                          .AND. s<=slimflat(i,2)) THEN
                      IF (SQRT((xp(1,l)-xcheck(l,7))**2+(xp(3,l)- &
                      zcheck(l,7))**2)<=tol4 .AND. tmin(i)-tol2<=t &
                      .AND. t<=tmax(i)+tol2 &
                      .AND. smin(i)-tol2<=s &
                      .AND. s<=smax(i)+tol2) THEN
                         isect3d3(l)=isect3d3(l)+(SIGN(1.0_pr,ycheck(l,7)- &
                         xp(2,l)-tol22)+1.0_pr)/2.0_pr
                         IF (ABS((SIGN(1.0_pr,ycheck(l,7)-xp(2,l)-tol22)+ &
                         1.0_pr)/2.0_pr-1)<=tol22) THEN
                            xcheck(l,3)=xcheck(l,7)
                            ycheck(l,3)=ycheck(l,7)
                            zcheck(l,3)=zcheck(l,7)
                            yisect1(l,isect3d3(l))=SQRT(s**2+t**2)
                            IF (isect3d3(l)>1) THEN
                               DO m=1,isect3d3(l)-1
                                  IF (ABS(yisect1(l,m)-SQRT(s**2+t**2))<=tol3) &
                                  THEN
                                     isect3d3(l) = isect3d3(l) - 1
                                     EXIT
                                  END IF
                               END DO
                            END IF
                         END IF
                         isect3d4(l)=isect3d4(l)+(SIGN(1.0_pr,xp(2,l)- &
                         ycheck(l,7)-tol22)+1.0_pr)/2.0_pr
                         IF (ABS((SIGN(1.0_pr,xp(2,l)-ycheck(l,7)-tol22)+ &
                         1.0_pr)/2.0_pr-1)<=tol22) THEN
                            xcheck(l,4)=xcheck(l,7)
                            ycheck(l,4)=ycheck(l,7)
                            zcheck(l,4)=zcheck(l,7)
                            yisect2(l,isect3d4(l))=SQRT(s**2+t**2)
                            IF (isect3d4(l)>1) THEN
                               DO m=1,isect3d4(l)-1
                                  IF (ABS(yisect2(l,m)-SQRT(s**2+t**2))<=tol3) &
                                  THEN
                                     isect3d4(l) = isect3d4(l) - 1
                                     EXIT
                                  END IF
                               END DO
                            END IF
                         END IF
                         IF (l==n5+1) &
                         PRINT *,'y-direction',' 2632'
                         IF (l==n5+1) &
                         PRINT *,'sguess = ',s,' 2634'
                         IF (l==n5+1) &
                         PRINT *,'tguess = ',t,' 2636'
                         IF (l==n5+1) &
                         PRINT *,xp(1,l),xp(2,l),xp(3,l),l,' 2638'
                         IF (l==n5+1) &
                         PRINT *,xcheck(l,7),ycheck(l,7),zcheck(l,7),' 2640'
                         IF (l==n5+1) &
                         PRINT *,isect3d(l),isect3d2(l),isect3d3(l), &
                         isect3d4(l),isect3d5(l),isect3d6(l),' 2642'
                      END IF
                   END IF
                   IF (xp(2,l)>ymin1 .AND. xp(2,l)<ymax1 .AND. xp(1,l)>xmin1 .AND. xp(1,l)<xmax1 &
                      .AND. iscttest(3) .AND. bound==0 .AND. rotation==0) THEN
                        dir(1)=0; dir(2)=0; dir(3)=1;
                      norm0(1)=0; norm0(2)=dir(3); norm0(3)=-dir(2);
                      norm1(1)=norm0(2)*dir(3)-norm0(3)*dir(2)
                      norm1(2)=-(norm0(1)*dir(3)-norm0(3)*dir(1))
                      norm1(3)=norm0(1)*dir(2)-norm0(2)*dir(1)
                      origin(1)=xp(1,l); origin(2)=xp(2,l); origin(3)=xp(3,l);
                      d0=DOT_PRODUCT(-norm0,origin)
                      d1=DOT_PRODUCT(-norm1,origin)
                      CALL RANDOM_NUMBER(sguess)
                      s=slimflat(i,1)+sguess*(slimflat(i,2)-slimflat(i,1))
                      CALL RANDOM_NUMBER(tguess)
                      t=tlimflat(i,1)+tguess*(tlimflat(i,2)-tlimflat(i,1))
                      CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                      xcheck(l,7),ycheck(l,7),zcheck(l,7))
                      Sinit(1,1)=xcheck(l,7)
                      Sinit(2,1)=ycheck(l,7)
                      Sinit(3,1)=zcheck(l,7)
                      Sinit=MATMUL(rotmat,Sinit)
                      xcheck(l,7)=Sinit(1,1)
                      ycheck(l,7)=Sinit(2,1)
                      zcheck(l,7)=Sinit(3,1)
                      sguess=s
                      tguess=t
                      CALL primes(s,t,xcheckps,ycheckps,zcheckps,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                      CALL primet(s,t,xcheckpt,ycheckpt,zcheckpt,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                      Ss(1,1)=xcheckps
                      Ss(2,1)=ycheckps
                      Ss(3,1)=zcheckps
                      St(1,1)=xcheckpt
                      St(2,1)=ycheckpt
                      St(3,1)=zcheckpt
                      Ss=MATMUL(rotmat,Ss)
                      St=MATMUL(rotmat,St)
                      Ssdot(1)=Ss(1,1); Ssdot(2)=Ss(2,1); Ssdot(3)=Ss(3,1)
                      Stdot(1)=St(1,1); Stdot(2)=St(2,1); Stdot(3)=St(3,1)
                      matA(1,1)=DOT_PRODUCT(norm0,Ssdot)
                      matA(1,2)=DOT_PRODUCT(norm0,Stdot)
                      matA(2,1)=DOT_PRODUCT(norm1,Ssdot)
                      matA(2,2)=DOT_PRODUCT(norm1,Stdot)
                        detA=matA(1,1)*matA(2,2)-matA(1,2)*matA(2,1)
                      count5 = 0
                      DO WHILE (ABS(detA)<tol2)
                         count5 = count5 + 1
                         IF (count5 == 11) THEN
                            EXIT
                         END IF
                         CALL RANDOM_NUMBER(sguess)
                         s=slimflat(i,1)+sguess*(slimflat(i,2)-slimflat(i,1))
                         CALL RANDOM_NUMBER(tguess)
                         t=tlimflat(i,1)+tguess*(tlimflat(i,2)-tlimflat(i,1))
                         sguess=s
                         tguess=t
                         CALL primes(s,t,xcheckps,ycheckps,zcheckps,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         CALL primet(s,t,xcheckpt,ycheckpt,zcheckpt,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         Ss(1,1)=xcheckps
                         Ss(2,1)=ycheckps
                         Ss(3,1)=zcheckps
                         St(1,1)=xcheckpt
                         St(2,1)=ycheckpt
                         St(3,1)=zcheckpt
                         Ss=MATMUL(rotmat,Ss)
                         St=MATMUL(rotmat,St)
                         Ssdot(1)=Ss(1,1); Ssdot(2)=Ss(2,1); Ssdot(3)=Ss(3,1)
                         Stdot(1)=St(1,1); Stdot(2)=St(2,1); Stdot(3)=St(3,1)
                         matA(1,1)=DOT_PRODUCT(norm0,Ssdot)
                         matA(1,2)=DOT_PRODUCT(norm0,Stdot)
                         matA(2,1)=DOT_PRODUCT(norm1,Ssdot)
                         matA(2,2)=DOT_PRODUCT(norm1,Stdot)
                         detA=matA(1,1)*matA(2,2)-matA(1,2)*matA(2,1)
                      END DO
                        t=tlimflat(i,1)
                      s=slimflat(i,1)
                      CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                      xcheck(l,7),ycheck(l,7),zcheck(l,7))
                      Sinit(1,1)=xcheck(l,7)
                      Sinit(2,1)=ycheck(l,7)
                      Sinit(3,1)=zcheck(l,7)
                      Sinit=MATMUL(rotmat,Sinit)
                      xcheck(l,7)=Sinit(1,1)
                      ycheck(l,7)=Sinit(2,1)
                      zcheck(l,7)=Sinit(3,1)
                        previous = 1e10_pr
                      stnext(1,1)=sguess
                      stnext(2,1)=tguess
                      stdelta = 0.0_pr
                      tau = 0.1_pr
                      DO m = 1, maxiterations
                         s = stnext(1,1)
                         t = stnext(2,1)
                         CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                         xcheck(l,7),ycheck(l,7),zcheck(l,7))
                         Sinit(1,1)=xcheck(l,7)
                         Sinit(2,1)=ycheck(l,7)
                         Sinit(3,1)=zcheck(l,7)
                         Sinit=MATMUL(rotmat,Sinit)
                         xcheck(l,7)=Sinit(1,1)
                         ycheck(l,7)=Sinit(2,1)
                         zcheck(l,7)=Sinit(3,1)
                         CALL primes(s,t,xcheckps,ycheckps,zcheckps,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         CALL primet(s,t,xcheckpt,ycheckpt,zcheckpt,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         Ss(1,1)=xcheckps
                         Ss(2,1)=ycheckps
                         Ss(3,1)=zcheckps
                         St(1,1)=xcheckpt
                         St(2,1)=ycheckpt
                         St(3,1)=zcheckpt
                         Ss=MATMUL(rotmat,Ss)
                         St=MATMUL(rotmat,St)
                         Ssdot(1)=Ss(1,1); Ssdot(2)=Ss(2,1); Ssdot(3)=Ss(3,1)
                         Stdot(1)=St(1,1); Stdot(2)=St(2,1); Stdot(3)=St(3,1)
                         matA(1,1)=DOT_PRODUCT(norm0,Ssdot)
                         matA(1,2)=DOT_PRODUCT(norm0,Stdot)
                         matA(2,1)=DOT_PRODUCT(norm1,Ssdot)
                         matA(2,2)=DOT_PRODUCT(norm1,Stdot)
                         detA=matA(1,1)*matA(2,2)-matA(1,2)*matA(2,1)
                         IF (ABS(detA) < tol22) THEN
                            detA = tol22
                         END IF
                         invA(1,1)=matA(2,2)/detA
                         invA(1,2)=-matA(1,2)/detA
                         invA(2,1)=-matA(2,1)/detA
                         invA(2,2)=matA(1,1)/detA
                         ! IF (analyzing) PRINT *,invA,l
                         Sdot(1)=Sinit(1,1)
                         Sdot(2)=Sinit(2,1)
                         Sdot(3)=Sinit(3,1)
                         rs(1,1)=DOT_PRODUCT(norm0,Sdot)+d0
                         rs(2,1)=DOT_PRODUCT(norm1,Sdot)+d1
                         stdeltaprev=stdelta
                         stdelta=RESHAPE(MATMUL(invA,rs),(/2/))
                         tauprev = tau
                         IF(DOT_PRODUCT((stdeltaprev-stdelta),(stdeltaprev-stdelta))> &
                         tol22) THEN
                            tau = tauprev*DOT_PRODUCT((stdeltaprev-stdelta), &
                            stdeltaprev)/DOT_PRODUCT((stdeltaprev-stdelta), &
                            (stdeltaprev-stdelta))
                         ELSE
                            tau = 1
                         END IF
                         stdelta2(1,1)=stdelta(1)
                         stdelta2(2,1)=stdelta(2)
                         stnext=stnext-tau*stdelta2
                         IF (SQRT((rs(1,1))**2+(rs(2,1))**2) <= &
                         previous+tol22) THEN
                            previous = SQRT((rs(1,1))**2+(rs(2,1))**2)
                            stnext(1,1)=stnext(1,1)
                            stnext(2,1)=stnext(2,1)
                         ELSE
                            IF (l==n5+1) &
                            PRINT *,'iterations = ',m, '          2812'
                            IF (l==n5+1) &
                            PRINT *,stnext(1,1),stnext(2,1),    '2814'
                            IF (l==n5+1) &
                            PRINT *,xp(1,l),xcheck(l,7),xp(2,l),ycheck(l,7),xp(3,l), &
                            zcheck(l,7),' 2817'
                              EXIT
                         END IF
                         IF (previous <= tol22) THEN
                            IF (l==n5+1) &
                            PRINT *,'iterations = ',m,'             2822'
                            IF (l==n5+1) &
                            PRINT *,stnext(1,1),stnext(2,1),    '2824'
                            IF (l==n5+1) &
                            PRINT *,xp(1,l),xcheck(l,7),xp(2,l),ycheck(l,7),xp(3,l), &
                            zcheck(l,7),' 2827'
                            EXIT
                         END IF
                         IF (stnext(1,1)<V(1)-tol6 .OR. stnext(1,1)>V(2)+tol6 &
                         .OR. stnext(2,1)<U(1)-tol6 .OR. stnext(2,1)>U(2)+tol6) THEN
                            EXIT
                         END IF
                         IF (stnext(1,1)>V(1)-tol6 .AND. stnext(1,1)<V(1)-tol22) THEN
                            stnext(1,1) = V(1)+tol22
                         END IF
                         IF (stnext(1,1)<V(2)+tol6 .AND. stnext(1,1)>V(2)+tol22) THEN
                            stnext(1,1) = V(2)-tol22
                         END IF
                         IF (stnext(2,1)>U(1)-tol6 .AND. stnext(2,1)<U(1)-tol22) THEN
                            stnext(2,1) = U(1)+tol22
                         END IF
                         IF (stnext(2,1)<U(2)+tol6 .AND. stnext(2,1)>U(2)+tol22) THEN
                            stnext(2,1) = U(2)-tol22
                         END IF
                         IF (m==maxiterations .AND. l==n5+1) THEN
                            PRINT *,'maxiterations',' 2873'
                              PRINT *,'iterations = ',m, '          2874'
                              PRINT *,stnext(1,1),stnext(2,1),    '2875'
                              PRINT *,xp(1,l),xcheck(l,7),xp(2,l),ycheck(l,7),xp(3,l), &
                              zcheck(l,7),' 2877'
                           END IF
                        END DO
                        s = stnext(1,1)
                        t = stnext(2,1)
                        CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                        xcheck(l,7),ycheck(l,7),zcheck(l,7))
                        Sinit(1,1)=xcheck(l,7)
                        Sinit(2,1)=ycheck(l,7)
                        Sinit(3,1)=zcheck(l,7)
                        Sinit=MATMUL(rotmat,Sinit)
                        xcheck(l,7)=Sinit(1,1)
                        ycheck(l,7)=Sinit(2,1)
                        zcheck(l,7)=Sinit(3,1)
  !                       IF (SQRT((xp(1,l)-xcheck(l,7))**2+(xp(2,l)-ycheck(l,7))**2)<= &
  !                       tol4 .AND. tlimflat(i,1)<=t &
  !                       .AND. t<=tlimflat(i,2) &
  !                       .AND. slimflat(i,1)<=s &
  !                       .AND. s<=slimflat(i,2)) THEN
                        IF (SQRT((xp(1,l)-xcheck(l,7))**2+(xp(2,l)- &
                        ycheck(l,7))**2)<=tol4 .AND. tmin(i)-tol2<=t &
                        .AND. t<=tmax(i)+tol2 &
                        .AND. smin(i)-tol2<=s &
                        .AND. s<=smax(i)+tol2) THEN
                           isect3d5(l)=isect3d5(l)+(SIGN(1.0_pr,zcheck(l,7)- &
                           xp(3,l)-tol22)+1.0_pr)/2.0_pr
                           IF (ABS((SIGN(1.0_pr,zcheck(l,7)-xp(3,l)-tol22)+ &
                           1.0_pr)/2.0_pr-1)<=tol22) THEN
                              xcheck(l,5)=xcheck(l,7)
                              ycheck(l,5)=ycheck(l,7)
                              zcheck(l,5)=zcheck(l,7)
                              zisect1(l,isect3d5(l))=SQRT(s**2+t**2)
                              IF (isect3d5(l)>1) THEN
                                 DO m=1,isect3d5(l)-1
                                    IF (ABS(zisect1(l,m)-SQRT(s**2+t**2))<=tol3) &
                                    THEN
                                       isect3d5(l) = isect3d5(l) - 1
                                       EXIT
                                    END IF
                                 END DO
                              END IF
                           END IF
                           isect3d6(l)=isect3d6(l)+(SIGN(1.0_pr,xp(3,l)- &
                           zcheck(l,7)-tol22)+1.0_pr)/2.0_pr
                           IF (ABS((SIGN(1.0_pr,xp(3,l)-zcheck(l,7)-tol22)+ &
                           1.0_pr)/2.0_pr-1)<=tol22) THEN
                              xcheck(l,6)=xcheck(l,7)
                              ycheck(l,6)=ycheck(l,7)
                              zcheck(l,6)=zcheck(l,7)
                              zisect2(l,isect3d6(l))=SQRT(s**2+t**2)
                              IF (isect3d6(l)>1) THEN
                                 DO m=1,isect3d6(l)-1
                                    IF (ABS(zisect2(l,m)-SQRT(s**2+t**2))<=tol3) &
                                    THEN
                                       isect3d6(l) = isect3d6(l) - 1
                                       EXIT
                                    END IF
                                 END DO
                              END IF
                           END IF
                           IF (l==n5+1) &
                           PRINT *,'z-direction',' 3011'
                           IF (l==n5+1) &
                           PRINT *,'sguess = ',s,' 3013'
                           IF (l==n5+1) &
                           PRINT *,'tguess = ',t,' 3015'
                           IF (l==n5+1) &
                           PRINT *,xp(1,l),xp(2,l),xp(3,l),l,' 3017'
                           IF (l==n5+1) &
                           PRINT *,xcheck(l,7),ycheck(l,7),zcheck(l,7),' 3019'
                           IF (l==n5+1) &
                           PRINT *,isect3d(l),isect3d2(l),isect3d3(l), &
                           isect3d4(l),isect3d5(l),isect3d6(l),' 3021'
                        END IF
                     END IF
!                       isect3d2(l)=isect3d(l)
!                       isect3d4(l)=isect3d3(l)
!                       isect3d6(l)=isect3d5(l)
                   END DO
                END IF
             END IF

             IF (planesurf==1 .AND. rotation == 0 .AND. tie == 0 .AND. gtie3 == 0 &
             .OR. planesurf == 1 .AND. rotation == 0 .AND. tie == l .AND. gtie3 == 0) THEN
                DO i=1,count
                   dir(1)=wline(1); dir(2)=wline(2); dir(3)=wline(3);
!                    CALL isecttest(iscttest,iscttest2,xp(:,l),dir)

                   IF (bound==0) THEN

                      IF (ABS(dir(1))>ABS(dir(2)) .AND. ABS(dir(1))> &
                      ABS(dir(3))) THEN
                         norm0(1)=dir(2); norm0(2)=-dir(1); norm0(3)=0;
                      ELSE
                         norm0(1)=0; norm0(2)=dir(3); norm0(3)=-dir(2)
                      END IF
                      norm1(1)=norm0(2)*dir(3)-norm0(3)*dir(2)
                      norm1(2)=-(norm0(1)*dir(3)-norm0(3)*dir(1))
                      norm1(3)=norm0(1)*dir(2)-norm0(2)*dir(1)
                      origin(1)=xp(1,l); origin(2)=xp(2,l); origin(3)=xp(3,l);
                      d0=DOT_PRODUCT(-norm0,origin)
                      d1=DOT_PRODUCT(-norm1,origin)
                      CALL RANDOM_NUMBER(sguess)
                      s=slimflat(i,1)+sguess*(slimflat(i,2)-slimflat(i,1))
                      CALL RANDOM_NUMBER(tguess)
                      t=tlimflat(i,1)+tguess*(tlimflat(i,2)-tlimflat(i,1))
                      CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                      xrcheck(l,7),yrcheck(l,7),zrcheck(l,7))
                      Sinit(1,1)=xrcheck(l,7)
                      Sinit(2,1)=yrcheck(l,7)
                      Sinit(3,1)=zrcheck(l,7)
                      Sinit=MATMUL(rotmat,Sinit)
                      xrcheck(l,7)=Sinit(1,1)
                      yrcheck(l,7)=Sinit(2,1)
                      zrcheck(l,7)=Sinit(3,1)
                      sguess=s
                      tguess=t
                      CALL primes(s,t,xcheckps,ycheckps,zcheckps,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                      CALL primet(s,t,xcheckpt,ycheckpt,zcheckpt,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                      Ss(1,1)=xcheckps
                      Ss(2,1)=ycheckps
                      Ss(3,1)=zcheckps
                      St(1,1)=xcheckpt
                      St(2,1)=ycheckpt
                      St(3,1)=zcheckpt
                      Ss=MATMUL(rotmat,Ss)
                      St=MATMUL(rotmat,St)
                      Ssdot(1)=Ss(1,1); Ssdot(2)=Ss(2,1); Ssdot(3)=Ss(3,1)
                      Stdot(1)=St(1,1); Stdot(2)=St(2,1); Stdot(3)=St(3,1)
                      matA(1,1)=DOT_PRODUCT(norm0,Ssdot)
                      matA(1,2)=DOT_PRODUCT(norm0,Stdot)
                      matA(2,1)=DOT_PRODUCT(norm1,Ssdot)
                      matA(2,2)=DOT_PRODUCT(norm1,Stdot)

                      detA=matA(1,1)*matA(2,2)-matA(1,2)*matA(2,1)
                      count5 = 0
                      DO WHILE (ABS(detA)<tol2)
                         count5 = count5 + 1
                         IF (count5 == 11) THEN
!                              PRINT *,'sguess = ',sguess
!                              PRINT *,'tguess = ',tguess
!                              PRINT *,'l = ',l
!                             isectrot(l)=1
!                             isectrot2(l)=1
                            EXIT
                         END IF
                         CALL RANDOM_NUMBER(sguess)
                         s=slimflat(i,1)+sguess*(slimflat(i,2)-slimflat(i,1))
                         CALL RANDOM_NUMBER(tguess)
                         t=tlimflat(i,1)+tguess*(tlimflat(i,2)-tlimflat(i,1))
                         sguess=s
                         tguess=t
                         CALL primes(s,t,xcheckps,ycheckps,zcheckps,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         CALL primet(s,t,xcheckpt,ycheckpt,zcheckpt,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         Ss(1,1)=xcheckps
                         Ss(2,1)=ycheckps
                         Ss(3,1)=zcheckps
                         St(1,1)=xcheckpt
                         St(2,1)=ycheckpt
                         St(3,1)=zcheckpt
                         Ss=MATMUL(rotmat,Ss)
                         St=MATMUL(rotmat,St)
                         Ssdot(1)=Ss(1,1); Ssdot(2)=Ss(2,1); Ssdot(3)=Ss(3,1)
                         Stdot(1)=St(1,1); Stdot(2)=St(2,1); Stdot(3)=St(3,1)
                         matA(1,1)=DOT_PRODUCT(norm0,Ssdot)
                         matA(1,2)=DOT_PRODUCT(norm0,Stdot)
                         matA(2,1)=DOT_PRODUCT(norm1,Ssdot)
                         matA(2,2)=DOT_PRODUCT(norm1,Stdot)
                         detA=matA(1,1)*matA(2,2)-matA(1,2)*matA(2,1)
                      END DO

                      t=tlimflat(i,1)
                      s=slimflat(i,1)
                      CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                      xrcheck(l,7),yrcheck(l,7),zrcheck(l,7))
                      Sinit(1,1)=xrcheck(l,7)
                      Sinit(2,1)=yrcheck(l,7)
                      Sinit(3,1)=zrcheck(l,7)
                      Sinit=MATMUL(rotmat,Sinit)
                      xrcheck(l,7)=Sinit(1,1)
                      yrcheck(l,7)=Sinit(2,1)
                      zrcheck(l,7)=Sinit(3,1)

                      previous = 1e10_pr
                      stnext(1,1)=sguess
                      stnext(2,1)=tguess
                      stdelta = 0.0_pr
                      tau = 0.1_pr
                      DO m = 1, maxiterations
                         s = stnext(1,1)
                         t = stnext(2,1)
                         CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                         xrcheck(l,7),yrcheck(l,7),zrcheck(l,7))
                         Sinit(1,1)=xrcheck(l,7)
                         Sinit(2,1)=yrcheck(l,7)
                         Sinit(3,1)=zrcheck(l,7)
                         Sinit=MATMUL(rotmat,Sinit)
                         xrcheck(l,7)=Sinit(1,1)
                         yrcheck(l,7)=Sinit(2,1)
                         zrcheck(l,7)=Sinit(3,1)
                         CALL primes(s,t,xcheckps,ycheckps,zcheckps,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         CALL primet(s,t,xcheckpt,ycheckpt,zcheckpt,h, &
                         K1,K2,M1,M2,knot1,knot2,control,weight,U,V)
                         Ss(1,1)=xcheckps
                         Ss(2,1)=ycheckps
                         Ss(3,1)=zcheckps
                         St(1,1)=xcheckpt
                         St(2,1)=ycheckpt
                         St(3,1)=zcheckpt
                         Ss=MATMUL(rotmat,Ss)
                         St=MATMUL(rotmat,St)
                         Ssdot(1)=Ss(1,1); Ssdot(2)=Ss(2,1); Ssdot(3)=Ss(3,1)
                         Stdot(1)=St(1,1); Stdot(2)=St(2,1); Stdot(3)=St(3,1)
                         matA(1,1)=DOT_PRODUCT(norm0,Ssdot)
                         matA(1,2)=DOT_PRODUCT(norm0,Stdot)
                         matA(2,1)=DOT_PRODUCT(norm1,Ssdot)
                         matA(2,2)=DOT_PRODUCT(norm1,Stdot)
                         detA=matA(1,1)*matA(2,2)-matA(1,2)*matA(2,1)
                         IF (ABS(detA) < tol22) THEN
                            detA = tol22
                         END IF
                         invA(1,1)=matA(2,2)/detA
                         invA(1,2)=-matA(1,2)/detA
                         invA(2,1)=-matA(2,1)/detA
                         invA(2,2)=matA(1,1)/detA
                         ! IF (analyzing) PRINT *,invA,l
                         Sdot(1)=Sinit(1,1)
                         Sdot(2)=Sinit(2,1)
                         Sdot(3)=Sinit(3,1)
                         rs(1,1)=DOT_PRODUCT(norm0,Sdot)+d0
                         rs(2,1)=DOT_PRODUCT(norm1,Sdot)+d1
                         stdeltaprev=stdelta
                         stdelta=RESHAPE(MATMUL(invA,rs),(/2/))
                         tauprev = tau
                         IF(DOT_PRODUCT((stdeltaprev-stdelta),(stdeltaprev-stdelta))> &
                         tol22) THEN
                            tau = tauprev*DOT_PRODUCT((stdeltaprev-stdelta), &
                            stdeltaprev)/DOT_PRODUCT((stdeltaprev-stdelta), &
                            (stdeltaprev-stdelta))
                         ELSE
                            tau = 1
                         END IF
                         stdelta2(1,1)=stdelta(1)
                         stdelta2(2,1)=stdelta(2)
                         stnext=stnext-tau*stdelta2
                         IF (SQRT((rs(1,1))**2+(rs(2,1))**2) <= &
                         previous+tol22) THEN
                            previous = SQRT((rs(1,1))**2+(rs(2,1))**2)
                            stnext(1,1)=stnext(1,1)
                            stnext(2,1)=stnext(2,1)
                         ELSE
                            IF (l==n5+1) &
                            PRINT *,'iterations = ',m, '          2231'
                            IF (l==n5+1) &
                            PRINT *,stnext(1,1),stnext(2,1),    '2233'
                            IF (l==n5+1) &
                            PRINT *,xp(1,l),xrcheck(l,7),xp(2,l),yrcheck(l,7), &
                            xp(3,l),zrcheck(l,7),' 2236'
                            IF (l==n5+1) &
                            PRINT *,previous,' 2238'
                            IF (l==n5+1) &
                            PRINT *,'dot product = ',ABS((xrcheck(l,7)-xp(1,l))/ &
                            SQRT((xrcheck(l,7)- &
                            xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+(zrcheck(l,7)- &
                            xp(3,l))**2)-dir(1)+(yrcheck(l,7)-xp(2,l))/ &
                            SQRT((xrcheck(l,7)-xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+ &
                            (zrcheck(l,7)-xp(3,l))**2)-dir(2)+(zrcheck(l,7)-xp(3,l))/ &
                            SQRT((xrcheck(l,7)-xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+ &
                            (zrcheck(l,7)-xp(3,l))**2)-dir(3)),' 2240'
!                             EXIT
                         END IF
                         IF (previous <= tol22) THEN
                            IF (l==n5+1) &
                            PRINT *,'iterations = ',m, '          2241'
                            IF (l==n5+1) &
                            PRINT *,stnext(1,1),stnext(2,1),    '2243'
                            IF (l==n5+1) &
                            PRINT *,xp(1,l),xrcheck(l,7),xp(2,l),yrcheck(l,7), &
                            xp(3,l),zrcheck(l,7),' 2246'
                            IF (l==n5+1) &
                            PRINT *,'dot product1 = ',ABS((xrcheck(l,7)-xp(1,l))/ &
                            SQRT((xrcheck(l,7)- &
                            xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+(zrcheck(l,7)- &
                            xp(3,l))**2)-dir(1)+(yrcheck(l,7)-xp(2,l))/ &
                            SQRT((xrcheck(l,7)-xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+ &
                            (zrcheck(l,7)-xp(3,l))**2)-dir(2)+(zrcheck(l,7)-xp(3,l))/ &
                            SQRT((xrcheck(l,7)-xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+ &
                            (zrcheck(l,7)-xp(3,l))**2)-dir(3)),' 2248'
                            IF (l==n5+1) &
                            PRINT *,'dot product2 = ',ABS((xrcheck(l,7)-xp(1,l))/ &
                            SQRT((xrcheck(l,7)- &
                            xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+(zrcheck(l,7)- &
                            xp(3,l))**2)+dir(1)+(yrcheck(l,7)-xp(2,l))/ &
                            SQRT((xrcheck(l,7)-xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+ &
                            (zrcheck(l,7)-xp(3,l))**2)+dir(2)+(zrcheck(l,7)-xp(3,l))/ &
                            SQRT((xrcheck(l,7)-xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+ &
                            (zrcheck(l,7)-xp(3,l))**2)+dir(3)),' 2248'
                            EXIT
                         END IF
                         IF (stnext(1,1)<V(1)-tol6 .OR. stnext(1,1)>V(2)+tol6 &
                         .OR. stnext(2,1)<U(1)-tol6 .OR. stnext(2,1)>U(2)+tol6) THEN
                            EXIT
                         END IF
                         IF (stnext(1,1)>V(1)-tol6 .AND. stnext(1,1)<V(1)-tol22) THEN
                            stnext(1,1) = V(1)+tol22
                         END IF
                         IF (stnext(1,1)<V(2)+tol6 .AND. stnext(1,1)>V(2)+tol22) THEN
                            stnext(1,1) = V(2)-tol22
                         END IF
                         IF (stnext(2,1)>U(1)-tol6 .AND. stnext(2,1)<U(1)-tol22) THEN
                            stnext(2,1) = U(1)+tol22
                         END IF
                         IF (stnext(2,1)<U(2)+tol6 .AND. stnext(2,1)>U(2)+tol22) THEN
                            stnext(2,1) = U(2)-tol22
                         END IF
                         IF (m==maxiterations .AND. l==n5+1) THEN
                            PRINT *,'maxiterations',' 2270'
                            PRINT *,'iterations = ',m, '          2271'
                            PRINT *,stnext(1,1),stnext(2,1),    '2272'
                            PRINT *,xp(1,l),xrcheck(l,7),xp(2,l),yrcheck(l,7), &
                            xp(3,l),zrcheck(l,7),' 2274'
                         END IF
                      END DO
                      s = stnext(1,1)
                      t = stnext(2,1)
                      CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t, &
                      xrcheck(l,7),yrcheck(l,7),zrcheck(l,7))
                      Sinit(1,1)=xrcheck(l,7)
                      Sinit(2,1)=yrcheck(l,7)
                      Sinit(3,1)=zrcheck(l,7)
                      Sinit=MATMUL(rotmat,Sinit)
                      xrcheck(l,7)=Sinit(1,1)
                      yrcheck(l,7)=Sinit(2,1)
                      zrcheck(l,7)=Sinit(3,1)
                      IF (SQRT((xrcheck(l,7)-xp(1,l))**2 &
                      +(yrcheck(l,7)-xp(2,l))**2+(zrcheck(l,7)-xp(3,l))**2) > 0 &
                      .AND. ABS((xrcheck(l,7)-xp(1,l))/SQRT((xrcheck(l,7)- &
                      xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+(zrcheck(l,7)- &
                      xp(3,l))**2)-dir(1)+(yrcheck(l,7)-xp(2,l))/ &
                      SQRT((xrcheck(l,7)-xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+ &
                      (zrcheck(l,7)-xp(3,l))**2)-dir(2)+(zrcheck(l,7)-xp(3,l))/ &
                      SQRT((xrcheck(l,7)-xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+ &
                      (zrcheck(l,7)-xp(3,l))**2)-dir(3))<tol5 .AND. &
                      tlimflat(i,1)<=t .AND. t<=tlimflat(i,2) &
                      .AND. slimflat(i,1)<=s &
                      .AND. s<=slimflat(i,2)) THEN
                         isectrot(l)=isectrot(l)+1
                         IF (SQRT((xrcheck(l,7)-xp(1,l))**2 &
                         +(yrcheck(l,7)-xp(2,l))**2+(zrcheck(l,7)-xp(3,l))**2) > 0 &
                         .AND. ABS((xrcheck(l,7)-xp(1,l))/SQRT((xrcheck(l,7)- &
                         xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+(zrcheck(l,7)- &
                         xp(3,l))**2)-dir(1)+(yrcheck(l,7)-xp(2,l))/ &
                         SQRT((xrcheck(l,7)-xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+ &
                         (zrcheck(l,7)-xp(3,l))**2)-dir(2)+(zrcheck(l,7)-xp(3,l))/ &
                         SQRT((xrcheck(l,7)-xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+ &
                         (zrcheck(l,7)-xp(3,l))**2)-dir(3))<tol5) THEN
                            xrcheck(l,1)=xrcheck(l,7)
                            yrcheck(l,1)=yrcheck(l,7)
                            zrcheck(l,1)=zrcheck(l,7)
                            risect1(l,isectrot(l))=SQRT(s**2+t**2)
                            !PRINT *,risect1(l,isectrot(l))
                            IF (isectrot(l)>1) THEN
                               DO m=1,isectrot(l)-1
                                  IF (ABS(risect1(l,m)-SQRT(s**2+t**2))<=tol3) &
                                  THEN
                                     ! PRINT *,risect1(l,m),SQRT(s**2+t**2),s,t
                                     isectrot(l) = isectrot(l) - 1
                                     EXIT
                                  END IF
                               END DO
                            END IF
                         END IF
                         ! PRINT *,'forward ',xp(1,l),xp(2,l),xp(3,l),isectrot(l)
                         ! PRINT *,xmino(1,objects),xmaxo(1,objects),xmino(2,objects),xmaxo(2,objects),xmino(3,objects),xmaxo(3,objects)
                      END IF
                      IF (SQRT((xrcheck(l,7)-xp(1,l))**2 &
                      +(yrcheck(l,7)-xp(2,l))**2+(zrcheck(l,7)-xp(3,l))**2) > 0 &
                      .AND. ABS((xrcheck(l,7)-xp(1,l))/SQRT((xrcheck(l,7)- &
                      xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+(zrcheck(l,7)- &
                      xp(3,l))**2)+dir(1)+(yrcheck(l,7)-xp(2,l))/ &
                      SQRT((xrcheck(l,7)-xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+ &
                      (zrcheck(l,7)-xp(3,l))**2)+dir(2)+(zrcheck(l,7)-xp(3,l))/ &
                      SQRT((xrcheck(l,7)-xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+ &
                      (zrcheck(l,7)-xp(3,l))**2)+dir(3))< &
                      tol5 .AND. tlimflat(i,1)<=t &
                      .AND. t<=tlimflat(i,2) &
                      .AND. slimflat(i,1)<=s &
                      .AND. s<=slimflat(i,2)) THEN
                         isectrot2(l)=isectrot2(l)+1
                         IF (SQRT((xrcheck(l,7)-xp(1,l))**2 &
                         +(yrcheck(l,7)-xp(2,l))**2+(zrcheck(l,7)-xp(3,l))**2) > 0 &
                         .AND. ABS((xrcheck(l,7)-xp(1,l))/SQRT((xrcheck(l,7)- &
                         xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+(zrcheck(l,7)- &
                         xp(3,l))**2)+dir(1)+(yrcheck(l,7)-xp(2,l))/ &
                         SQRT((xrcheck(l,7)-xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+ &
                         (zrcheck(l,7)-xp(3,l))**2)+dir(2)+(zrcheck(l,7)-xp(3,l))/ &
                         SQRT((xrcheck(l,7)-xp(1,l))**2+(yrcheck(l,7)-xp(2,l))**2+ &
                         (zrcheck(l,7)-xp(3,l))**2)+dir(3))<tol5) THEN
                            xrcheck(l,2)=xrcheck(l,7)
                            yrcheck(l,2)=yrcheck(l,7)
                            zrcheck(l,2)=zrcheck(l,7)
                            risect2(l,isectrot2(l))=SQRT(s**2+t**2)
                            !PRINT *,risect2(l,isectrot2(l))
                            IF (isectrot2(l)>1) THEN
                               DO m=1,isectrot2(l)-1
                                  IF (ABS(risect2(l,m)-SQRT(s**2+t**2))<=tol3) &
                                  THEN
                                     ! PRINT *,risect2(l,m),SQRT(s**2+t**2),s,t
                                     isectrot2(l) = isectrot2(l) - 1
                                     EXIT
                                  END IF
                               END DO
                            END IF
                         END IF
                         IF (l==n5+1) &
                         PRINT *,'x-direction',' 3423'
                         IF (l==n5+1) &
                         PRINT *,'sguess = ',s,' 3425'
                         IF (l==n5+1) &
                         PRINT *,'tguess = ',t,' 3427'
                         IF (l==n5+1) &
                         PRINT *,xp(1,l),xp(2,l),xp(3,l),l,' 3429'
                         IF (l==n5+1) &
                         PRINT *,xrcheck(l,7),yrcheck(l,7),zrcheck(l,7),' 3431'
                         IF (l==n5+1) &
                         PRINT *,isectrot(l),isectrot2(l),'3433'
!                           isect3d(l)=isectrot(l)
!                           isect3d2(l)=isectrot2(l)
!                           isect3d3(l)=isectrot(l)
!                           isect3d4(l)=isectrot2(l)
!                           isect3d5(l)=isectrot(l)
!                           isect3d6(l)=isectrot2(l)
                         ! PRINT *,'backward ',xp(1,l),xp(2,l),xp(3,l),isectrot2(l)
                         ! PRINT *,xmino(1,objects),xmaxo(1,objects),xmino(2,objects),xmaxo(2,objects),xmino(3,objects),xmaxo(3,objects)
                      END IF
                   END IF
                END DO
             END IF
!               isect3d3(l) = isect3d(l)
!               isect3d4(l) = isect3d2(l)
!               isect3d5(l) = isect3d(l)
!               isect3d6(l) = isect3d2(l)
          END DO
          CALL CPU_TIME(time2)
          IF (analyzing2) PRINT *,'time = ',time2-time1
       END IF
    END DO
    IF (rotation==0) CLOSE (UNIT=33)
    count5 = 0
    isect = 0
    isect2 = 0
    isect3 = 0
    isect4 = 0
    tie2d = n5+2
    l = 0
    perturbation(1) = 1e-4_pr*(ABS(xmaxo(1,objects)-xmino(1,objects)))
    perturbation(2) = 1e-4_pr*(ABS(xmaxo(2,objects)-xmino(2,objects)))
    perturbation(3) = 1e-4_pr*(ABS(xmaxo(3,objects)-xmino(3,objects)))
    mag=SQRT(vec1(1)**2+vec1(2)**2+vec1(3)**2)
    IF (mag>tol22) THEN
       vec1=vec1/mag
    END IF
    mag=SQRT(vec2(1)**2+vec2(2)**2+vec2(3)**2)
    IF (mag>tol22) THEN
       vec2=vec2/mag
    END IF
    vec1=MATMUL(rotmat,vec1)
    vec2=MATMUL(rotmat,vec2)
    OPEN (UNIT=91,FILE='geometry'//slash//'tie2d.txt',IOSTAT=ios)
    DO WHILE(ios==0)
       READ (UNIT=91, FMT='(A80)', IOSTAT=ios)
    END DO !WHILE

!     PRINT *,'xmin,xmax = ',xmino(1,objects),xmaxo(1,objects),' 3748'
!     PRINT *,'ymin,ymax = ',xmino(2,objects),xmaxo(2,objects),' 3749'
!     PRINT *,'zmin,zmax = ',xmino(3,objects),xmaxo(3,objects),' 3750'

    xstore = xcheck
    ystore = ycheck
    zstore = zcheck
    tie2dbreaker = 0
    DO WHILE (planesurf==1 .AND. tie2d>0 .AND. bound==0 .AND. rotation==0 &
    .OR. planesurf==1 .AND. l<6 .AND. bound==0 .AND. rotation==0)
       CALL RANDOM_NUMBER(rnum)

!        IF (tie2d > 0) THEN
!           OPEN (UNIT=123,FILE='temp'//slash//'bsplinedata.txt',STATUS='REPLACE')
!           CLOSE (UNIT=123)
!           OPEN (UNIT=127,FILE='temp'//slash//'Linedata.txt',STATUS='REPLACE')
!           CLOSE (UNIT=127)
!        END IF

       tie2dstore = tie2d

       n529 = 0

       IF (tie2d==n5+2) tie2d = 0
       IF (tie2d==0) l = l + 1
!        IF (tie2d>0) PAUSE
       IF (tie2d>0) THEN
          isect(tie2d)=0
          isect2(tie2d)=0
          isect3(tie2d)=0
          isect4(tie2d)=0
       END IF
       IF (tie2d==0) THEN
          isect=0
          isect2=0
          isect3=0
          isect4=0
       END IF
       DO i=1,par_lines_size
          geom = 0
          r=par_lines(i)%l
          IF (r(1:3)=='142') THEN
             count5 = 0
             DO j=1,80
                IF (r(j:j)==',' .OR. r(j:j)==';') THEN
                   i10 = j10
                   count5 = count5 + 1
                   j10 = j
                   IF (count5>=3) THEN
                      READ(r(i10+1:j10-1),*) k
                      r299 = par_lines(table(k))%l
                      IF (count5==3 .AND. r299(69:72)/=rstore(69:72)) THEN
                         EXIT
                      END IF
                      IF (count5==5) THEN
                         r=r299
                         EXIT
                      END IF
                   END IF
                END IF
             END DO
          END IF
          IF (count5==5) THEN
             EXIT
          END IF
       END DO

       IF (r(1:3)=='102') THEN
          count5 = 0
          j10 = 0
          DO
             DO j=1,80
                IF (r(j:j)==',' .OR. r(j:j)==';') THEN
                   i10 = j10
                   count5 = count5 + 1
                   j10 = j
                   IF (count5>=3) THEN
                      xcheckarr(1,:) = xcheck(:,l)
                      xcheckarr(2,:) = ycheck(:,l)
                      xcheckarr(3,:) = zcheck(:,l)
                      READ(r(i10+1:j10-1),*) k
                      r299 = par_lines(table(k))%l
                      IF (tie2d>0 .AND. analyzing) PRINT *,r299,' 3664'
                      IF (tie2d==0 .AND. r299(1:3)=='126') THEN
                         CALL bsplinec(r299,P,xcheckarr, &
                         tie2d,n5+1,geom,isect,isect2, &
                         isect3,isect4,vec1,vec2)
                      END IF
                      IF (tie2d==0 .AND. r299(1:3)=='100') THEN
                         CALL cirarc(r299,P,xcheckarr, &
                         isect,isect2,isect3,isect4, &
                         tie2d,n5+1,geom,vec1,vec2,rots,rotf)
                      END IF
                      IF (tie2d==0 .AND. r299(1:3)=='110') THEN
                         CALL trimline(r299,P,xcheckarr, &
                         n5+1,vec1,vec2, &
                         extrude,isect,isect2,isect3,isect4, &
                         tie2d,rots,rotf)
                      END IF
                      IF (tie2d>0 .AND. r299(1:3)=='126') THEN
                         CALL bsplinec(r299,P,xcheckarr, &
                         tie2d,n5+1,geom,isect, &
                         isect2,isect3,isect4,vec1,vec2)
                      END IF
                      IF (tie2d>0 .AND. r299(1:3)=='100') THEN
                         CALL cirarc(r299,P,xcheckarr, &
                         isect,isect2, &
                         isect3,isect4, &
                         tie2d,n5+1,geom,vec1,vec2,rots,rotf)
                      END IF
                      IF (tie2d>0 .AND. r299(1:3)=='110') THEN
                         CALL trimline(r299,P,xcheckarr, &
                         n5+1,vec1,vec2,extrude,isect, &
                         isect2,isect3,isect4,tie2d,rots,rotf)
                      END IF
                   END IF
                END IF
                IF (r(j:j)==';') THEN
                   EXIT
                END IF
                IF (j==80) THEN
                   r=par_lines(i+1)%l
                   j10 = 0
                END IF
             END DO
             IF (r(j:j)==';') THEN
                count5 = 0
                EXIT
             END IF
          END DO
       END IF
       DO i=1,n5
          in1 = 0
          in2 = 0
          in3 = 0
          in4 = 0
          IF (tie>0 .AND. ABS(xcheck(i,l)-1e8)>tol22 .AND. analyzing) THEN
             PRINT *,isect(i),isect2(i),isect3(i),isect4(i),' 3719'
             PRINT *,rotmatinv(1,1)*xcheck(i,l)+rotmatinv(1,2)*ycheck(i,l)+ &
             rotmatinv(1,3)*zcheck(i,l),rotmatinv(2,1)*xcheck(i,l)+ &
             rotmatinv(2,2)*ycheck(i,l)+rotmatinv(2,3)*zcheck(i,l), &
             rotmatinv(3,1)*xcheck(i,l)+rotmatinv(3,2)*ycheck(i,l)+ &
             rotmatinv(3,3)*zcheck(i,l),' 3722'
          END IF
          IF (tie==n5+1 .AND. ABS(xcheck(i,l)-1e8)>tol22) &
          PRINT *,isect(i),isect2(i),isect3(i),isect4(i),' 3725'
          IF (tie==n5+1 .AND. ABS(xcheck(i,l)-1e8)>tol22) &
          PRINT *,xp(1,i),xp(2,i),xp(3,i),' 3637'
          IF (tie==n5+1 .AND. ABS(xcheck(i,l)-1e8)>tol22) &
          PRINT *,xcheck(i,l),ycheck(i,l),zcheck(i,l),' 3729'
          DO j=0,MAX(isect(i),isect2(i),isect3(i),isect4(i))
             IF (isect(i)==2*j+1) THEN
                in1=1
             END IF
             IF (isect2(i)==2*j+1) THEN
                in2=1
             END IF
             IF (isect3(i)==2*j+1) THEN
                in3=1
             END IF
             IF (isect4(i)==2*j+1) THEN
                in4=1
             END IF
          END DO
!           IF (ABS(xp(1,i)+0.5)<tol3 .AND. ABS(xp(2,i)+0.1)<tol3) THEN
!              PRINT *,'odd this isnt working',xp(1,i),xp(2,i),xp(3,i)
!              PRINT *,'odd this doesnt work',isect(i),isect2(i),isect3(i),isect4(i)
!              PRINT *,'odd this doesnt work either',isect3d(i),isect3d2(i),isect3d3(i), &
!              isect3d4(i),isect3d5(i),isect3d6(i)
!           END IF
          IF (analyzing2 .AND. tie2dstore > 0 .AND. tie2dstore<n5+1 .AND. tie2dstore==i) THEN
             PRINT *,'i = ',i,' tie2d = ',tie2d,' 3761'
             PRINT *,' tie2dstore = ',tie2dstore,' 3762'
             PRINT *,'in1 = ',isect(i),in2,in3,in4,' 3763'
             PRINT *,'in2 = ',in1,isect2(i),in3,in4,' 3764'
             PRINT *,'in3 = ',in1,in2,isect3(i),in4,' 3765'
             PRINT *,'in4 = ',in1,in2,in3,isect4(i),' 3766'
          END IF
          IF (tie2d==0 .OR. tie2d>0 .AND. tie2d==i) THEN
!              IF (0<in1+in2+in3+in4 .AND. in1+in2+in3+in4<4) THEN
             IF (1<in1+in2+in3+in4 .AND. in1+in2+in3+in4<3 &
             .AND. isect(i)+isect2(i)/=0 .AND. isect(i)+isect3(i)/=0 &
             .AND. isect(i)+isect4(i)/=0 .AND. isect2(i)+isect3(i)/=0 &
             .AND. isect2(i)+isect4(i)/=0 .AND. isect3(i)+isect4(i)/=0) THEN
                tie2d=i
                IF (tie2d==tie2dstore) THEN
                   perturbation(1)=perturbation(1)*2
                   perturbation(2)=perturbation(2)*2
                   perturbation(3)=perturbation(3)*2
                END IF
                xcheck = xstore
                ycheck = ystore
                zcheck = zstore
                IF (analyzing2) THEN
                   PRINT *,'tie2d = ',tie2d,' l = ',l, &
                   ' isect = ',isect(tie2d),isect2(tie2d),isect3(tie2d), &
                   isect4(tie2d),xcheck(tie2d,l),ycheck(tie2d,l),zcheck(tie2d,l)
                   PRINT *,'isect = ',isect(i),in2,in3,in4
                   PRINT *,'isect2 = ',isect2(i),in3,in4
                   PRINT *,'isect3 = ',isect3(i),in4
                   WRITE (UNIT=91, FMT='(E16.9,1X,E16.9,1X,E16.9)') &
                   xcheck(tie2d,l),ycheck(tie2d,l),zcheck(tie2d,l)
                END IF
                xcheck(i,l)=xcheck(i,l)+2*(rnum(1)-0.5)*perturbation(1)
                ycheck(i,l)=ycheck(i,l)+2*(rnum(2)-0.5)*perturbation(2)
                zcheck(i,l)=zcheck(i,l)+2*(rnum(3)-0.5)*perturbation(3)
                tie2dbreaker = tie2dbreaker + 1
                PRINT *,'tie2dbreaker = ',tie2dbreaker
                IF (tie2dbreaker>10) THEN
                   tie2dbreaker = 0
                   tie2d = 0
                   isect(i) = 0
                   isect2(i) = 0
                   isect3(i) = 0
                   isect4(i) = 0
                ELSE
                   EXIT
                END IF
             ELSEIF (in1+in2+in3+in4>=3) THEN
                tie2d = 0
                tie2dbreaker = 0
             END IF
             IF (in1+in2+in3+in4<=1 .AND. l==1 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 .AND. tie == 0 &
             .OR. in1+in2+in3+in4<=1 .AND. l==1 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 .AND. tie == i &
             .OR. isect(i)+isect2(i)==0 .AND. tie == 0 .AND. l==1 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == 0 .AND. l==1 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == 0 .AND. l==1 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == 0 .AND. l==1 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == 0 .AND. l==1 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == 0 .AND. l==1 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect2(i)==0 .AND. tie == i .AND. l==1 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == i .AND. l==1 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == i .AND. l==1 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == i .AND. l==1 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == i .AND. l==1 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == i .AND. l==1 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22) THEN
                tie2d=0
                tie2dbreaker = 0
                perturbation(1) = 1e-4_pr*(ABS(xmaxo(1,objects)- &
                xmino(1,objects)))
                perturbation(2) = 1e-4_pr*(ABS(xmaxo(2,objects)- &
                xmino(2,objects)))
                perturbation(3) = 1e-4_pr*(ABS(xmaxo(3,objects)- &
                xmino(3,objects)))
                IF (analyzing) PRINT *,i,isect3d(i),isect3d2(i),isect3d3(i), &
                isect3d4(i), &
                isect3d5(i),isect3d6(i),ABS(xcheck(i,l)-1e8_pr), &
                ' before isect3d'
                isect3d(i)=isect3d(i)-1
                IF (analyzing) PRINT *,i,isect3d(i),isect3d2(i),isect3d3(i), &
                isect3d4(i), &
                isect3d5(i),isect3d6(i),ABS(xcheck(i,l)-1e8_pr), &
                ' after isect3d'
             END IF
             IF (in1+in2+in3+in4<=1 .AND. l==2 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 .AND. tie == 0 &
             .OR. in1+in2+in3+in4<=1 .AND. l==2 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 .AND. tie == i &
             .OR. isect(i)+isect2(i)==0 .AND. tie == 0 .AND. l==2 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == 0 .AND. l==2 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == 0 .AND. l==2 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == 0 .AND. l==2 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == 0 .AND. l==2 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == 0 .AND. l==2 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect2(i)==0 .AND. tie == i .AND. l==2 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == i .AND. l==2 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == i .AND. l==2 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == i .AND. l==2 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == i .AND. l==2 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == i .AND. l==2 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22) THEN
                tie2d=0
                tie2dbreaker = 0
                perturbation(1) = 1e-4_pr*(ABS(xmaxo(1,objects)- &
                xmino(1,objects)))
                perturbation(2) = 1e-4_pr*(ABS(xmaxo(2,objects)- &
                xmino(2,objects)))
                perturbation(3) = 1e-4_pr*(ABS(xmaxo(3,objects)- &
                xmino(3,objects)))
                IF (analyzing) PRINT *,i,isect3d(i),isect3d2(i),isect3d3(i), &
                isect3d4(i), &
                isect3d5(i),isect3d6(i),ABS(xcheck(i,l)-1e8_pr), &
                ' before isect3d2'
                isect3d2(i)=isect3d2(i)-1
                IF (analyzing) PRINT *,i,isect3d(i),isect3d2(i),isect3d3(i), &
                isect3d4(i), &
                isect3d5(i),isect3d6(i),ABS(xcheck(i,l)-1e8_pr), &
                ' after isect3d2'
             END IF
             IF (in1+in2+in3+in4<=1 .AND. l==3 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 .AND. tie == 0 &
             .OR. in1+in2+in3+in4<=1 .AND. l==3 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 .AND. tie == i &
             .OR. isect(i)+isect2(i)==0 .AND. tie == 0 .AND. l==3 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == 0 .AND. l==3 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == 0 .AND. l==3 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == 0 .AND. l==3 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == 0 .AND. l==3 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == 0 .AND. l==3 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect2(i)==0 .AND. tie == i .AND. l==3 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == i .AND. l==3 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == i .AND. l==3 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == i .AND. l==3 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == i .AND. l==3 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == i .AND. l==3 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22) THEN
                tie2d=0
                tie2dbreaker = 0
                perturbation(1) = 1e-4_pr*(ABS(xmaxo(1,objects)- &
                xmino(1,objects)))
                perturbation(2) = 1e-4_pr*(ABS(xmaxo(2,objects)- &
                xmino(2,objects)))
                perturbation(3) = 1e-4_pr*(ABS(xmaxo(3,objects)- &
                xmino(3,objects)))
                IF (analyzing) PRINT *,i,isect3d(i),isect3d2(i),isect3d3(i), &
                  isect3d4(i), &
                isect3d5(i),isect3d6(i),ABS(xcheck(i,l)-1e8_pr), &
                ' before isect3d3'
                isect3d3(i)=isect3d3(i)-1
                IF (analyzing) PRINT *,i,isect3d(i),isect3d2(i),isect3d3(i), &
                  isect3d4(i), &
                isect3d5(i),isect3d6(i),ABS(xcheck(i,l)-1e8_pr), &
                ' after isect3d3'
             END IF
             IF (in1+in2+in3+in4<=1 .AND. l==4 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 .AND. tie == 0 &
             .OR. in1+in2+in3+in4<=1 .AND. l==4 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 .AND. tie == i &
             .OR. isect(i)+isect2(i)==0 .AND. tie == 0 .AND. l==4 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == 0 .AND. l==4 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == 0 .AND. l==4 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == 0 .AND. l==4 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == 0 .AND. l==4 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == 0 .AND. l==4 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect2(i)==0 .AND. tie == i .AND. l==4 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == i .AND. l==4 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == i .AND. l==4 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == i .AND. l==4 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == i .AND. l==4 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == i .AND. l==4 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22) THEN
                tie2d=0
                tie2dbreaker = 0
                perturbation(1) = 1e-4_pr*(ABS(xmaxo(1,objects)- &
                xmino(1,objects)))
                perturbation(2) = 1e-4_pr*(ABS(xmaxo(2,objects)- &
                xmino(2,objects)))
                perturbation(3) = 1e-4_pr*(ABS(xmaxo(3,objects)- &
                xmino(3,objects)))
                IF (analyzing) PRINT *,i,isect3d(i),isect3d2(i),isect3d3(i), &
                  isect3d4(i), &
                isect3d5(i),isect3d6(i),ABS(xcheck(i,l)-1e8_pr), &
                ' before isect3d4'
                isect3d4(i)=isect3d4(i)-1
                IF (analyzing) PRINT *,i,isect3d(i),isect3d2(i),isect3d3(i), &
                  isect3d4(i), &
                isect3d5(i),isect3d6(i),ABS(xcheck(i,l)-1e8_pr), &
                ' after isect3d4'
             END IF
             IF (in1+in2+in3+in4<=1 .AND. l==5 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 .AND. tie == 0 &
             .OR. in1+in2+in3+in4<=1 .AND. l==5 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 .AND. tie == i &
             .OR. isect(i)+isect2(i)==0 .AND. tie == 0 .AND. l==5 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == 0 .AND. l==5 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == 0 .AND. l==5 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == 0 .AND. l==5 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == 0 .AND. l==5 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == 0 .AND. l==5 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect2(i)==0 .AND. tie == i .AND. l==5 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == i .AND. l==5 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == i .AND. l==5 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == i .AND. l==5 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == i .AND. l==5 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == i .AND. l==5 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22) THEN
                tie2d=0
                tie2dbreaker = 0
                perturbation(1) = 1e-4_pr*(ABS(xmaxo(1,objects)- &
                xmino(1,objects)))
                perturbation(2) = 1e-4_pr*(ABS(xmaxo(2,objects)- &
                xmino(2,objects)))
                perturbation(3) = 1e-4_pr*(ABS(xmaxo(3,objects)- &
                xmino(3,objects)))
                IF (analyzing) PRINT *,i,isect3d(i),isect3d2(i),isect3d3(i), &
                  isect3d4(i), &
                isect3d5(i),isect3d6(i),ABS(xcheck(i,l)-1e8_pr), &
                ' before isect3d5'
                isect3d5(i)=isect3d5(i)-1
                IF (analyzing) PRINT *,i,isect3d(i),isect3d2(i),isect3d3(i), &
                  isect3d4(i), &
                isect3d5(i),isect3d6(i),ABS(xcheck(i,l)-1e8_pr), &
                ' after isect3d5'
             END IF
             IF (in1+in2+in3+in4<=1 .AND. l==6 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 .AND. tie == 0 &
             .OR. in1+in2+in3+in4<=1 .AND. l==6 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 .AND. tie == i &
             .OR. isect(i)+isect2(i)==0 .AND. tie == 0 .AND. l==6 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == 0 .AND. l==6 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == 0 .AND. l==6 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == 0 .AND. l==6 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == 0 .AND. l==6 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == 0 .AND. l==6 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect2(i)==0 .AND. tie == i .AND. l==6 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == i .AND. l==6 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == i .AND. l==6 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == i .AND. l==6 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == i .AND. l==6 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == i .AND. l==6 &
             .AND. ABS(xcheck(i,l)-1e8_pr)>tol22) THEN
                tie2d=0
                tie2dbreaker = 0
                perturbation(1) = 1e-4_pr*(ABS(xmaxo(1,objects)- &
                xmino(1,objects)))
                perturbation(2) = 1e-4_pr*(ABS(xmaxo(2,objects)- &
                xmino(2,objects)))
                perturbation(3) = 1e-4_pr*(ABS(xmaxo(3,objects)- &
                xmino(3,objects)))
                IF (analyzing) PRINT *,i,isect3d(i),isect3d2(i),isect3d3(i), &
                  isect3d4(i), &
                isect3d5(i),isect3d6(i),ABS(xcheck(i,l)-1e8_pr), &
                ' before isect3d6'
                isect3d6(i)=isect3d6(i)-1
                IF (analyzing) PRINT *,i,isect3d(i),isect3d2(i),isect3d3(i), &
                  isect3d4(i), &
                isect3d5(i),isect3d6(i),ABS(xcheck(i,l)-1e8_pr), &
                ' after isect3d6'
             END IF
          END IF
!           IF (tie>0 .AND. tie==i) &
!           PRINT *,vec1(1),vec1(2),vec1(3)
!           IF (tie>0 .AND. tie==i) &
!           PRINT *,vec2(1),vec2(2),vec2(3)
!           IF (tie>0 .AND. tie==i) &
!           PRINT *,xp(1,i),xp(2,i),xp(3,i),i
!           IF (tie>0 .AND. tie==i) &
!           PRINT *,isect3d(i),isect3d2(i),isect3d3(i),isect3d4(i),isect3d5(i),isect3d6(i)
!            isect3d3(i) = isect3d(i)
!            isect3d4(i) = isect3d2(i)
!            isect3d5(i) = isect3d(i)
!            isect3d6(i) = isect3d2(i)
       END DO
    END DO !while

    CLOSE( UNIT=91 )

    count5 = 0
    isect = 0
    isect2 = 0
    isect3 = 0
    isect4 = 0
    tie2d = n5+2
    l = 0
    perturbation(1) = 1e-4_pr*(ABS(xmaxo(1,objects)-xmino(1,objects)))
    perturbation(2) = 1e-4_pr*(ABS(xmaxo(2,objects)-xmino(2,objects)))
    perturbation(3) = 1e-4_pr*(ABS(xmaxo(3,objects)-xmino(3,objects)))

    OPEN (UNIT=91,FILE='geometry'//slash//'tie2d.txt',IOSTAT=ios)
    DO WHILE(ios==0)
       READ (UNIT=91, FMT='(A80)', IOSTAT=ios)
    END DO !WHILE

    xstore = xrcheck
    ystore = yrcheck
    zstore = zrcheck
    tie2dbreaker = 0

    DO WHILE (planesurf==1 .AND. tie2d>0 .AND. bound==0 .AND. rotation==0 &
    .OR. planesurf==1 .AND. l<2 .AND. bound==0 .AND. rotation==0)
       CALL RANDOM_NUMBER(rnum)
!         IF (analyzing2) PRINT *,i,tie2d,'tie2dbreaker = ',tie2dbreaker,' 4001'

!        IF (tie2d > 0) THEN
!           OPEN (UNIT=123,FILE='temp'//slash//'bsplinedata.txt',STATUS='REPLACE')
!           CLOSE (UNIT=123)
!           OPEN (UNIT=127,FILE='temp'//slash//'Linedata.txt',STATUS='REPLACE')
!           CLOSE (UNIT=127)
!        END IF

       tie2dstore = tie2d

       n529 = 0

       IF (tie2d==n5+2) tie2d = 0
       IF (tie2d==0) l = l + 1
!        IF (tie2d>0) PAUSE
       IF (tie2d>0) THEN
          isect(tie2d)=0
          isect2(tie2d)=0
          isect3(tie2d)=0
          isect4(tie2d)=0
       END IF
       IF (tie2d==0) THEN
          isect=0
          isect2=0
          isect3=0
          isect4=0
       END IF
       DO i=1,par_lines_size
          geom = 0
          r=par_lines(i)%l
          IF (r(1:3)=='142') THEN
             count5 = 0
             DO j=1,80
                IF (r(j:j)==',' .OR. r(j:j)==';') THEN
                   i10 = j10
                   count5 = count5 + 1
                   j10 = j
                   IF (count5>=3) THEN
                      READ(r(i10+1:j10-1),*) k
                      r299 = par_lines(table(k))%l
                      IF (count5==3 .AND. r299(69:72)/=rstore(69:72)) THEN
                         EXIT
                      END IF
                      IF (count5==5) THEN
                         r=r299
                         EXIT
                      END IF
                   END IF
                END IF
             END DO
          END IF
          IF (count5==5) THEN
             EXIT
          END IF
       END DO

       IF (r(1:3)=='102') THEN
          count5 = 0
          j10 = 0
          DO
             DO j=1,80
                IF (r(j:j)==',' .OR. r(j:j)==';') THEN
                   i10 = j10
                   count5 = count5 + 1
                   j10 = j
                   IF (count5>=3) THEN
                      xcheckarr(1,:) = xrcheck(:,l)
                      xcheckarr(2,:) = yrcheck(:,l)
                      xcheckarr(3,:) = zrcheck(:,l)
                      READ(r(i10+1:j10-1),*) k
                      r299 = par_lines(table(k))%l
                      IF (tie2d>0 .AND. analyzing) PRINT *,r299,' 3900'
                      IF (tie2d==0 .AND. r299(1:3)=='126') THEN
                         CALL bsplinec(r299,P,xcheckarr, &
                         tie2d,n5+1,geom,isect,isect2, &
                         isect3,isect4,vec1,vec2)
                      END IF
                      IF (tie2d==0 .AND. r299(1:3)=='100') THEN
                         CALL cirarc(r299,P,xcheckarr, &
                         isect,isect2,isect3,isect4, &
                         tie2d,n5+1,geom,vec1,vec2,rots,rotf)
                      END IF
                      IF (tie2d==0 .AND. r299(1:3)=='110') THEN
                         CALL trimline(r299,P,xcheckarr, &
                         n5+1,vec1,vec2, &
                         extrude,isect,isect2,isect3,isect4, &
                         tie2d,rots,rotf)
                      END IF
                      IF (tie2d>0 .AND. r299(1:3)=='126') THEN
                         CALL bsplinec(r299,P,xcheckarr, &
                         tie2d,n5+1,geom,isect, &
                         isect2,isect3,isect4,vec1,vec2)
                      END IF
                      IF (tie2d>0 .AND. r299(1:3)=='100') THEN
                         CALL cirarc(r299,P,xcheckarr, &
                         isect,isect2, &
                         isect3,isect4, &
                         tie2d,n5+1,geom,vec1,vec2,rots,rotf)
                      END IF
                      IF (tie2d>0 .AND. r299(1:3)=='110') THEN
                         CALL trimline(r299,P,xcheckarr, &
                         n5+1,vec1,vec2,extrude,isect, &
                         isect2,isect3,isect4,tie2d,rots,rotf)
                      END IF
                   END IF
                END IF
                IF (r(j:j)==';') THEN
                   EXIT
                END IF
                IF (j==80) THEN
                   r=par_lines(i+1)%l
                   j10 = 0
                END IF
             END DO
             IF (r(j:j)==';') THEN
                count5 = 0
                EXIT
             END IF
          END DO
       END IF
       DO i=1,n5
          in1 = 0
          in2 = 0
          in3 = 0
          in4 = 0
          IF (tie==n5+1 .AND. ABS(xrcheck(i,l)-1e8)>tol22) THEN
             PRINT *,isect(i),isect2(i),isect3(i),isect4(i),' 3955'
             PRINT *,xp(1,i),xp(2,i),xp(3,i),' 3957'
             PRINT *,xrcheck(i,l),yrcheck(i,l),zrcheck(i,l),' 3959'
          END IF
          DO j=0,MAX(isect(i),isect2(i),isect3(i),isect4(i))
             IF (isect(i)==2*j+1) THEN
                in1=1
             END IF
             IF (isect2(i)==2*j+1) THEN
                in2=1
             END IF
             IF (isect3(i)==2*j+1) THEN
                in3=1
             END IF
             IF (isect4(i)==2*j+1) THEN
                in4=1
             END IF
          END DO
          IF (analyzing2 .AND. tie2dstore > 0 .AND. tie2dstore<n5+1 .AND. tie2dstore==i) THEN
             PRINT *,'rotation i = ',i,' tie2d = ',tie2d,' 4327'
             PRINT *,' tie2dstore = ',tie2dstore,' 4328'
             PRINT *,'in1 = ',isect(i),in2,in3,in4,' 4329'
             PRINT *,'in2 = ',in1,isect2(i),in3,in4,' 4330'
             PRINT *,'in3 = ',in1,in2,isect3(i),in4,' 4331'
             PRINT *,'in4 = ',in1,in2,in3,isect4(i),' 4332'
          END IF
          IF (tie2d==0 .OR. tie2d>0 .AND. tie2d==i) THEN
             IF (1<in1+in2+in3+in4 .AND. in1+in2+in3+in4<3 &
             .AND. isect(i)+isect2(i)/=0 .AND. isect(i)+isect3(i)/=0 &
             .AND. isect(i)+isect4(i)/=0 .AND. isect2(i)+isect3(i)/=0 &
             .AND. isect2(i)+isect4(i)/=0 .AND. isect3(i)+isect4(i)/=0) THEN
                tie2d=i
                IF (tie2d==tie2dstore) THEN
                   perturbation(1) = perturbation(1)*2
                   perturbation(2) = perturbation(2)*2
                   perturbation(3) = perturbation(3)*2
                END IF
                xrcheck=xstore
                yrcheck=ystore
                zrcheck=zstore
                xrcheck(i,l)=xrcheck(i,l)+2*(rnum(1)-0.5)*perturbation(1)
                yrcheck(i,l)=yrcheck(i,l)+2*(rnum(2)-0.5)*perturbation(2)
                zrcheck(i,l)=zrcheck(i,l)+2*(rnum(3)-0.5)*perturbation(3)
                IF (analyzing2) THEN
                   PRINT *,'tie2d = ',tie2d,' l = ',l, &
                   ' isect = ',isect(tie2d),isect2(tie2d),isect3(tie2d), &
                   isect4(tie2d),xrcheck(tie2d,l),yrcheck(tie2d,l),zrcheck(tie2d,l)
                   PRINT *,'isect = ',isect(i),in2,in3,in4
                   PRINT *,'isect2 = ',isect2(i),in3,in4
                   PRINT *,'isect3 = ',isect3(i),in4
                   WRITE (UNIT=91, FMT='(E16.9,1X,E16.9,1X,E16.9)') &
                   xrcheck(tie2d,l),yrcheck(tie2d,l),zrcheck(tie2d,l)
                END IF
                tie2dbreaker = tie2dbreaker + 1
                IF (analyzing2) PRINT *,i,l,'tie2dbreaker = ',tie2dbreaker,' 4182'
                IF (tie2dbreaker>10) THEN
                   tie2dbreaker = 0
                   tie2d = 0
                   isect(i) = 0
                   isect2(i) = 0
                   isect3(i) = 0
                   isect4(i) = 0
                ELSE
                   EXIT
                END IF
             ELSEIF (in1+in2+in3+in4>=3) THEN
                tie2d = 0
                tie2dbreaker = 0
!                  IF (analyzing2) PRINT *,i,l,'tie2dbreaker = ',tie2dbreaker,' 4196'
             END IF
             IF (in1+in2+in3+in4<=1 .AND. l==1 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 .AND. tie == 0 &
             .OR. in1+in2+in3+in4<=1 .AND. l==1 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 .AND. tie == i &
             .OR. isect(i)+isect2(i)==0 .AND. tie == 0 .AND. l==1 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == 0 .AND. l==1 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == 0 .AND. l==1 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == 0 .AND. l==1 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == 0 .AND. l==1 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == 0 .AND. l==1 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect2(i)==0 .AND. tie == i .AND. l==1 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == i .AND. l==1 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == i .AND. l==1 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == i .AND. l==1 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == i .AND. l==1 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == i .AND. l==1 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22) THEN
                tie2d=0
!                  IF (analyzing2) PRINT *,i,l,'tie2dbreaker = ',tie2dbreaker,' 4227'
                perturbation(1) = 1e-4_pr*(ABS(xmaxo(1,objects)- &
                xmino(1,objects)))
                perturbation(2) = 1e-4_pr*(ABS(xmaxo(2,objects)- &
                xmino(2,objects)))
                perturbation(3) = 1e-4_pr*(ABS(xmaxo(3,objects)- &
                xmino(3,objects)))
                IF (analyzing) PRINT *,i,isectrot(i),isectrot2(i), &
                  ' before isectrot'
                isectrot(i)=isectrot(i)-1
                IF (analyzing) PRINT *,i,isectrot(i),isectrot2(i), &
                  ' after isectrot'
             END IF
             IF (in1+in2+in3+in4<=1 .AND. l==2 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 .AND. tie == 0 &
             .OR. in1+in2+in3+in4<=1 .AND. l==2 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 .AND. tie == i &
             .OR. isect(i)+isect2(i)==0 .AND. tie == 0 .AND. l==2 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == 0 .AND. l==2 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == 0 .AND. l==2 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == 0 .AND. l==2 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == 0 .AND. l==2 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == 0 .AND. l==2 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect2(i)==0 .AND. tie == i .AND. l==2 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect3(i)==0 .AND. tie == i .AND. l==2 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect(i)+isect4(i)==0 .AND. tie == i .AND. l==2 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect3(i)==0 .AND. tie == i .AND. l==2 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect2(i)+isect4(i)==0 .AND. tie == i .AND. l==2 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22 &
             .OR. isect3(i)+isect4(i)==0 .AND. tie == i .AND. l==2 &
             .AND. ABS(xrcheck(i,l)-1e8_pr)>tol22) THEN
                tie2d=0
!                  IF (analyzing2) PRINT *,i,l,'tie2dbreaker = ',tie2dbreaker,' 4269'
                perturbation(1) = 1e-4_pr*(ABS(xmaxo(1,objects)- &
                xmino(1,objects)))
                perturbation(2) = 1e-4_pr*(ABS(xmaxo(2,objects)- &
                xmino(2,objects)))
                perturbation(3) = 1e-4_pr*(ABS(xmaxo(3,objects)- &
                xmino(3,objects)))
                IF (analyzing) PRINT *,i,isectrot(i),isectrot2(i), &
                  ' before isectrot2'
                isectrot2(i)=isectrot2(i)-1
                IF (analyzing) PRINT *,i,isectrot(i),isectrot2(i), &
                  ' after isect3d2'
             END IF
          END IF
       END DO
    END DO !while

    CLOSE (UNIT=91)



!        Sum = 0
!        DO i = 1, n
!           DO j = 1, n
!              Sum(i) = Sum(i) + tstest(i,j)*az(j)
!           END DO
!        END DO
    n523 = 0
!                 PAUSE
 END SUBROUTINE bsplinesurf

 SUBROUTINE primes(s,t,xprime,yprime,zprime,h,K1,K2,M1,M2,knot1,knot2, &
 control,weight,U,V)

    ! K1 is the upper index of the first sum
    ! K2 is the upper index of the second sum
    ! M1 is the degree of the first set of basis functions
    ! M2 is the degree of the second set of basis functions
    ! count 2 keeps track of the number of x,y,z values that have been found
    INTEGER :: K1, K2, M1, M2, i, j, m, n

    ! knot1 is the knot vector for the s-parameter
    ! knot2 is the knot vector for the t-parameter
    ! weight is the weight vector for the control points of the spline
    ! control is the vector of control points of the spline
    ! solx, soly, and solz are the solutions obtained for the finite difference
    ! values called in nurbs
    ! s and t are the parameters used to evaluate X(s,t),Y(s,t),Z(s,t)
    ! xprime,yprime,zprime are the derivatives with respect to X,Y,Z
    ! h is the step size
    REAL(pr) :: knot1(max_vector_length), knot2(max_vector_length), &
                weight(max_vector_length), control(max_vector_length), &
                solx(6),soly(6),solz(6),s,t,xprime,yprime,zprime,h,U(2),V(2)

!     CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(1),soly(1), &
!     solz(1))
!     CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s+h,t,solx(2),soly(2), &
!     solz(2))
!     CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s-h,t,solx(3),soly(3), &
!     solz(3))
!     CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(4),soly(4), &
!     solz(4))

!     IF (ABS(s-V(2))>tol22) THEN
!        xprime = (solx(2)-solx(1))/h
!        yprime = (soly(2)-soly(1))/h
!        zprime = (solz(2)-solz(1))/h
!     ELSE
!        xprime = (solx(4)-solx(3))/h
!        yprime = (soly(4)-soly(3))/h
!        zprime = (solz(4)-solz(3))/h
!     END IF
    IF (ABS(s-V(2))>2*h .AND. ABS(s-V(1))>h) THEN
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s-h,t,solx(1),soly(1), &
       solz(1))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(2),soly(2), &
       solz(2))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s+h,t,solx(3),soly(3), &
       solz(3))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s+2*h,t,solx(4),soly(4), &
       solz(4))
       xprime = (-2*solx(1)-3*solx(2)+6*solx(3)-solx(4))/(6*h)
       yprime = (-2*soly(1)-3*soly(2)+6*soly(3)-soly(4))/(6*h)
       zprime = (-2*solz(1)-3*solz(2)+6*solz(3)-solz(4))/(6*h)
    END IF
    IF (ABS(s-V(1))<=h) THEN
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(1),soly(1), &
       solz(1))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s+h,t,solx(2),soly(2), &
       solz(2))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s+2*h,t,solx(3),soly(3), &
       solz(3))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s+3*h,t,solx(4),soly(4), &
       solz(4))
       xprime = (-11*solx(1)+18*solx(2)-9*solx(3)+2*solx(4))/(6*h)
       yprime = (-11*soly(1)+18*soly(2)-9*soly(3)+2*soly(4))/(6*h)
       zprime = (-11*solz(1)+18*solz(2)-9*solz(3)+2*solz(4))/(6*h)
    END IF
    IF (ABS(s-V(2))<=2*h) THEN
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(1),soly(1), &
       solz(1))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s-h,t,solx(2),soly(2), &
       solz(2))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s-2*h,t,solx(3),soly(3), &
       solz(3))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s-3*h,t,solx(4),soly(4), &
       solz(4))
       xprime = (11*solx(1)-18*solx(2)+9*solx(3)-2*solx(4))/(6*h)
       yprime = (11*soly(1)-18*soly(2)+9*soly(3)-2*soly(4))/(6*h)
       zprime = (11*solz(1)-18*solz(2)+9*solz(3)-2*solz(4))/(6*h)
    END IF



 END SUBROUTINE primes

 SUBROUTINE primet(s,t,xprime,yprime,zprime,h,K1,K2,M1,M2,knot1,knot2, &
 control,weight,U,V)

    ! K1 is the upper index of the first sum
    ! K2 is the upper index of the second sum
    ! M1 is the degree of the first set of basis functions
    ! M2 is the degree of the second set of basis functions
    ! count 2 keeps track of the number of x,y,z values that have been found
    INTEGER :: K1, K2, M1, M2, i, j, m, n

    ! knot1 is the knot vector for the s-parameter
    ! knot2 is the knot vector for the t-parameter
    ! weight is the weight vector for the control points of the spline
    ! control is the vector of control points of the spline
    ! solx, soly, and solz are the solutions obtained for the finite difference
    ! values called in nurbs
    ! s and t are the parameters used to evaluate X(s,t),Y(s,t),Z(s,t)
    ! xprime,yprime,zprime are the derivatives with respect to X,Y,Z
    ! h is the step size
    REAL(pr) :: knot1(max_vector_length), knot2(max_vector_length), &
                weight(max_vector_length), control(max_vector_length), &
                solx(6),soly(6),solz(6),s,t,xprime,yprime,zprime,h,U(2),V(2)

    CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(1),soly(1), &
    solz(1))
    CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t+h,solx(2),soly(2), &
    solz(2))
    CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t-h,solx(3),soly(3), &
    solz(3))
    CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(4),soly(4), &
    solz(4))
!     IF (ABS(t-U(2))>tol22) THEN
!        xprime = (solx(2)-solx(1))/h
!        yprime = (soly(2)-soly(1))/h
!        zprime = (solz(2)-solz(1))/h
!     ELSE
!        xprime = (solx(4)-solx(3))/h
!        yprime = (soly(4)-soly(3))/h
!        zprime = (solz(4)-solz(3))/h
!     END IF
    IF (ABS(s-V(2))>2*h .AND. ABS(s-V(1))>h) THEN
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t-h,solx(1),soly(1), &
       solz(1))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(2),soly(2), &
       solz(2))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t+h,solx(3),soly(3), &
       solz(3))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t+2*h,solx(4),soly(4), &
       solz(4))
       xprime = (-2*solx(1)-3*solx(2)+6*solx(3)-solx(4))/(6*h)
       yprime = (-2*soly(1)-3*soly(2)+6*soly(3)-soly(4))/(6*h)
       zprime = (-2*solz(1)-3*solz(2)+6*solz(3)-solz(4))/(6*h)
    END IF
    IF (ABS(s-V(1))<=h) THEN
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(1),soly(1), &
       solz(1))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t+h,solx(2),soly(2), &
       solz(2))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t+2*h,solx(3),soly(3), &
       solz(3))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t+3*h,solx(4),soly(4), &
       solz(4))
       xprime = (-11*solx(1)+18*solx(2)-9*solx(3)+2*solx(4))/(6*h)
       yprime = (-11*soly(1)+18*soly(2)-9*soly(3)+2*soly(4))/(6*h)
       zprime = (-11*solz(1)+18*solz(2)-9*solz(3)+2*solz(4))/(6*h)
    END IF
    IF (ABS(s-V(2))<=2*h) THEN
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(1),soly(1), &
       solz(1))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t-h,solx(2),soly(2), &
       solz(2))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t-2*h,solx(3),soly(3), &
       solz(3))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t-3*h,solx(4),soly(4), &
       solz(4))
       xprime = (11*solx(1)-18*solx(2)+9*solx(3)-2*solx(4))/(6*h)
       yprime = (11*soly(1)-18*soly(2)+9*soly(3)-2*soly(4))/(6*h)
       zprime = (11*solz(1)-18*solz(2)+9*solz(3)-2*solz(4))/(6*h)
    END IF

 END SUBROUTINE primet

 SUBROUTINE dprimes(s,t,xprime,yprime,zprime,h,K1,K2,M1,M2,knot1,knot2, &
 control,weight,U,V)

    ! K1 is the upper index of the first sum
    ! K2 is the upper index of the second sum
    ! M1 is the degree of the first set of basis functions
    ! M2 is the degree of the second set of basis functions
    ! count 2 keeps track of the number of x,y,z values that have been found
    INTEGER :: K1, K2, M1, M2, i, j, m, n

    ! knot1 is the knot vector for the s-parameter
    ! knot2 is the knot vector for the t-parameter
    ! weight is the weight vector for the control points of the spline
    ! control is the vector of control points of the spline
    ! solx, soly, and solz are the solutions obtained for the finite difference
    ! values called in nurbs
    ! s and t are the parameters used to evaluate X(s,t),Y(s,t),Z(s,t)
    ! xprime,yprime,zprime are the derivatives with respect to X,Y,Z
    ! h is the step size
    REAL(pr) :: knot1(max_vector_length), knot2(max_vector_length), &
                weight(max_vector_length), control(max_vector_length), &
                solx(6),soly(6),solz(6),s,t,xprime,yprime,zprime,h,U(2),V(2)

    IF (ABS(s-V(1))<=h) THEN
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(1),soly(1), &
       solz(1))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s+h,t,solx(2),soly(2), &
       solz(2))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s+2*h,t,solx(3),soly(3), &
       solz(3))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s+3*h,t,solx(4),soly(4), &
       solz(4))
       xprime = (2*solx(1)-5*solx(2)+4*solx(3)-solx(4))/(h**2)
       yprime = (2*soly(1)-5*soly(2)+4*soly(3)-soly(4))/(h**2)
       zprime = (2*solz(1)-5*solz(2)+4*solz(3)-solz(4))/(h**2)
    END IF

    IF (ABS(s-V(1))>h .AND. ABS(s-V(2))>h) THEN
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s-h,t,solx(1),soly(1), &
       solz(1))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(2),soly(2), &
       solz(2))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s+h,t,solx(3),soly(3), &
       solz(3))
       xprime = (solx(1)-2*solx(2)+solx(3))/(h**2)
       yprime = (soly(1)-2*soly(2)+soly(3))/(h**2)
       zprime = (solz(1)-2*solz(2)+solz(3))/(h**2)
    END IF

    IF (ABS(s-V(2))<=h) THEN
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s-3*h,t,solx(1),soly(1), &
       solz(1))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s-2*h,t,solx(2),soly(2), &
       solz(2))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s-h,t,solx(3),soly(3), &
       solz(3))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(4),soly(4), &
       solz(4))
       xprime = (-solx(1)+4*solx(2)-5*solx(3)+2*solx(4))/(h**2)
       yprime = (-soly(1)+4*soly(2)-5*soly(3)+2*soly(4))/(h**2)
       zprime = (-solz(1)+4*solz(2)-5*solz(3)+2*solz(4))/(h**2)
    END IF

!     CALL primes(s,t,solx(1),soly(1),solz(1),h,K1,K2,M1,M2,knot1,knot2, &
!     control,weight)
!     CALL primes(s+h,t,solx(2),soly(2),solz(2),h,K1,K2,M1,M2,knot1,knot2, &
!     control,weight)
!     xprime = (solx(2)-solx(1))/h
!     yprime = (soly(2)-soly(1))/h
!     zprime = (solz(2)-solz(1))/h


 END SUBROUTINE dprimes

 SUBROUTINE dprimet(s,t,xprime,yprime,zprime,h,K1,K2,M1,M2,knot1,knot2, &
 control,weight,U,V)

    ! K1 is the upper index of the first sum
    ! K2 is the upper index of the second sum
    ! M1 is the degree of the first set of basis functions
    ! M2 is the degree of the second set of basis functions
    ! count 2 keeps track of the number of x,y,z values that have been found
    INTEGER :: K1, K2, M1, M2, i, j, m, n

    ! knot1 is the knot vector for the s-parameter
    ! knot2 is the knot vector for the t-parameter
    ! weight is the weight vector for the control points of the spline
    ! control is the vector of control points of the spline
    ! solx, soly, and solz are the solutions obtained for the finite difference
    ! values called in nurbs
    ! s and t are the parameters used to evaluate X(s,t),Y(s,t),Z(s,t)
    ! xprime,yprime,zprime are the derivatives with respect to X,Y,Z
    ! h is the step size
    REAL(pr) :: knot1(max_vector_length), knot2(max_vector_length), &
                weight(max_vector_length), control(max_vector_length), &
                solx(6),soly(6),solz(6),s,t,xprime,yprime,zprime,h,U(2),V(2)

    IF (ABS(s-V(1))<=h) THEN
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(1),soly(1), &
       solz(1))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t+h,solx(2),soly(2), &
       solz(2))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t+2*h,solx(3),soly(3), &
       solz(3))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t+3*h,solx(4),soly(4), &
       solz(4))
       xprime = (2*solx(1)-5*solx(2)+4*solx(3)-solx(4))/(h**2)
       yprime = (2*soly(1)-5*soly(2)+4*soly(3)-soly(4))/(h**2)
       zprime = (2*solz(1)-5*solz(2)+4*solz(3)-solz(4))/(h**2)
    END IF

    IF (ABS(s-V(1))>h .AND. ABS(s-V(2))>h) THEN
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t-h,solx(1),soly(1), &
       solz(1))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(2),soly(2), &
       solz(2))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t+h,solx(3),soly(3), &
       solz(4))
       xprime = (solx(1)-2*solx(2)+solx(3))/(h**2)
       yprime = (soly(1)-2*soly(2)+soly(3))/(h**2)
       zprime = (solz(1)-2*solz(2)+solz(3))/(h**2)
    END IF

    IF (ABS(s-V(2))<=h) THEN
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t-3*h,solx(1),soly(1), &
       solz(1))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t-2*h,solx(2),soly(2), &
       solz(2))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t-h,solx(3),soly(3), &
       solz(3))
       CALL nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx(4),soly(4), &
       solz(4))
       xprime = (-solx(1)+4*solx(2)-5*solx(3)+2*solx(4))/(h**2)
       yprime = (-soly(1)+4*soly(2)-5*soly(3)+2*soly(4))/(h**2)
       zprime = (-solz(1)+4*solz(2)-5*solz(3)+2*solz(4))/(h**2)
    END IF

!     CALL primet(s,t,solx(1),soly(1),solz(1),h,K1,K2,M1,M2,knot1,knot2, &
!     control,weight)
!     CALL primet(s,t+h,solx(2),soly(2),solz(2),h,K1,K2,M1,M2,knot1,knot2, &
!     control,weight)
!     xprime = (solx(2)-solx(1))/h
!     yprime = (soly(2)-soly(1))/h
!     zprime = (solz(2)-solz(1))/h


 END SUBROUTINE dprimet

 ! NURBS Subroutine
 SUBROUTINE nurbs(K1,K2,M1,M2,knot1,knot2,control,weight,s,t,solx,soly, &
 solz)

    ! K1 is the upper index of the first sum
    ! K2 is the upper index of the second sum
    ! M1 is the degree of the first set of basis functions
    ! M2 is the degree of the second set of basis functions
    ! count 2 keeps track of the number of x,y,z values that have been found
    INTEGER :: K1, K2, M1, M2, i, j, m, n

    ! knot1 is the knot vector for the s-parameter
    ! knot2 is the knot vector for the t-parameter
    ! weight is the weight vector for the control points of the spline
    ! control is the vector of control points of the spline
    ! Sum1,Sum2,Sum3 are the numerators for the X,Y,Z components respectively
    ! Sum4 is the denominator for all three X,Y,Z numerators
    ! solx,soly,solz are the returned values for X(s,t),Y(s,t),Z(s,t)
    ! s and t are the parameters used to evaluate X(s,t),Y(s,t),Z(s,t)
    ! temp1 is used to verify that the basis functions of t sum to 1.0_pr
    ! temp2 is used to verify that the basis functions of s sum to 1.0_pr
    ! basis1 and basis2 are the basis functions for t and s respectively
    REAL(pr) :: knot1(max_vector_length), knot2(max_vector_length), &
                weight(max_vector_length), control(max_vector_length), &
                Sum1,Sum2,Sum3,Sum4,solx,soly,solz,s,t,temp1, &
                basis2(max_vector_length),temp2,basis1(max_vector_length)

    Sum1 = 0
    Sum2 = 0
    Sum3 = 0
    Sum4 = 0
    temp2 = 0

    DO i=0,K2
       temp1=0
       DO n=0,K1
          DO j=0,M1
             DO m=0,K1
                IF (j==0) THEN
                   IF (knot1(m+1)<=t .AND. t<knot1(m+2)) THEN
                      basis1(m+1)=1.0_pr
                   ELSEIF (knot1(m+2)<=t .AND. t<knot1(m+3)) THEN
                      basis1(m+2)=1.0_pr
                   ELSE
                      basis1(m+1)=0.0_pr
                      basis1(m+2)=0.0_pr
                   END IF
                ELSEIF (ABS(knot1(m+j+1)-knot1(m+1))<=tol22 &
                .AND. ABS(knot1(m+j+2)-knot1(m+2))<=tol22) &
                THEN
                   basis1(m+1)=0.0_pr
                ELSEIF (ABS(knot1(m+j+1)-knot1(m+1))<=tol22) &
                THEN
                   IF (ABS(knot1(m+j+2)-knot1(m+2))<=tol22 &
                   .AND. analyzing) &
                   PRINT *,'warning 1543 divide by zero'
                   basis1(m+1)=basis1(m+2)*(knot1(m+j+2)-t)/ &
                   (knot1(m+j+2)-knot1(m+2))
                ELSEIF (ABS(knot1(m+j+2)-knot1(m+2))<=tol22) &
                THEN
                   IF (ABS(knot1(m+j+1)-knot1(m+1))<=tol22 &
                   .AND. analyzing) &
                   PRINT *,'warning 1547 divide by zero'
                   basis1(m+1)=(t-knot1(m+1))/(knot1(m+j+1)- &
                   knot1(m+1))*basis1(m+1)
                ELSE
                   IF (ABS(knot1(m+j+1)-knot1(m+1))<=tol22 &
                   .AND. analyzing) &
                   PRINT *,'warning 1551 divide by zero'
                   IF (ABS(knot1(m+j+2)-knot1(m+2))<=tol22 &
                   .AND. analyzing) &
                   PRINT *,'warning 1553 divide by zero'
                   basis1(m+1)=(t-knot1(m+1))/ &
                   (knot1(m+j+1)-knot1(m+1))*basis1(m+1)+ &
                   basis1(m+2)*(knot1(m+j+2)-t)/ &
                   (knot1(m+j+2)-knot1(m+2))
                END IF
             END DO
          END DO
          DO j=0,M2
             DO m=0,K2
                IF (j==0) THEN
                   IF (knot2(m+1)<=s .AND. s<knot2(m+2)) THEN
                      basis2(m+1)=1.0_pr
                   ELSEIF (knot2(m+2)<=s .AND. s<knot2(m+3)) THEN
                      basis2(m+2)=1.0_pr
                   ELSE
                      basis2(m+1)=0.0_pr
                      basis2(m+2)=0.0_pr
                   END IF
                ELSEIF (ABS(knot2(m+j+1)-knot2(m+1))<=tol22 &
                .AND. ABS(knot2(m+j+2)-knot2(m+2))<=tol22) THEN
                   basis2(m+1)=0.0_pr
                ELSEIF (ABS(knot2(m+j+1)-knot2(m+1))<=tol22) THEN
                   IF (ABS(knot2(m+j+2)-knot2(m+2))<=tol22 &
                   .AND. analyzing) &
                   PRINT *,'warning 1574 divide by zero'
                   basis2(m+1)=basis2(m+2)*(knot2(m+j+2)- &
                   s)/(knot2(m+j+2)-knot2(m+2))
                ELSEIF (ABS(knot2(m+j+2)-knot2(m+2))<=tol22) THEN
                   IF (ABS(knot2(m+j+1)-knot2(m+1))<=tol22 &
                   .AND. analyzing) &
                   PRINT *,'warning 1578 divide by zero'
                   basis2(m+1)=(s-knot2(m+1))/(knot2(m+j+1)- &
                   knot2(m+1))*basis2(m+1)
                ELSE
                   IF (ABS(knot2(m+j+2)-knot2(m+2))<=tol22 &
                   .AND. analyzing) &
                   PRINT *,'warning 1582 divide by zero'
                   IF (ABS(knot2(m+j+1)-knot2(m+1))<=tol22 &
                   .AND. analyzing) &
                   PRINT *,'warning 1584 divide by zero'
                   basis2(m+1)=(s-knot2(m+1))/(knot2(m+j+1)- &
                   knot2(m+1))*basis2(m+1)+basis2(m+2)* &
                   (knot2(m+j+2)-s)/(knot2(m+j+2)-knot2(m+2))
                END IF
             END DO
          END DO
          Sum1=Sum1+weight((K1+1)*i+1+n)*control(3*(K1+1)*i+ &
          1+3*n)*basis1(n+1)*basis2(i+1)
          Sum2=Sum2+weight((K1+1)*i+1+n)*control(3*(K1+1)*i+ &
          2+3*n)*basis1(n+1)*basis2(i+1)
          Sum3=Sum3+weight((K1+1)*i+1+n)*control(3*(K1+1)*i+ &
          3+3*n)*basis1(n+1)*basis2(i+1)
          Sum4=Sum4+weight((K1+1)*i+1+n)*basis1(n+1)*basis2(i+1)
          temp1=temp1+basis1(n+1)
       END DO
       temp2=temp2+basis2(i+1)
    END DO
    IF (ABS(Sum4)<=tol22) THEN
       IF (analyzing) PRINT *,'warning 1604 divide by zero'
       Sum4=tol22
    END IF
    solx=Sum1/Sum4
    soly=Sum2/Sum4
    solz=Sum3/Sum4

 END SUBROUTINE nurbs

 SUBROUTINE gausselim(a, b, n, x, tol, er, count)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n,count
    INTEGER, INTENT(INOUT) :: er
    INTEGER :: i,j
    REAL(pr), INTENT(INOUT) :: a(n,n),b(n)
    REAL(pr) :: s(n)
    REAL(pr), INTENT(IN) :: tol
    REAL(pr), INTENT(INOUT) :: x(max_vector_length,n)

    er = 0

    DO i = 1, n
       s(i) = ABS(a(i,1))
       DO j = 2, n
          IF (ABS(a(i,j)) > s(i)) s(i) = ABS(a(i,j))
       END DO
    END DO

    CALL eliminate(a, s, n, b, tol, er)

    IF (er /= -1) CALL substitute(a, n, b, x, count)

 END SUBROUTINE gausselim

 SUBROUTINE eliminate(a, s, n, b, tol, er)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    INTEGER, INTENT(INOUT) :: er
    INTEGER :: i,j,k
    REAL(pr), INTENT(INOUT) :: a(n,n),b(n)
    REAL(pr), INTENT(INOUT) :: s(n)
    REAL(pr), INTENT(IN) :: tol
    REAL(pr) :: factor

   ! PRINT *,n

    DO k = 1, n-1
       CALL pivot(a, b, s, n, k)
       IF (ABS(s(k))<=tol22 .AND. analyzing) &
       PRINT *,'warning 3334 divide by zero'
       IF (ABS(s(k))<=tol22) THEN
          s(k)=SIGN(1.0_pr,s(k))*tol22
       END IF
       IF (ABS(a(k,k)/s(k)) < tol) THEN
          er = -1
          EXIT
       END IF
       DO i = k + 1, n
          IF (ABS(a(k,k))<=tol22 .AND. analyzing) &
          PRINT *,'warning 3341 divide by zero'
          IF (ABS(a(k,k))<=tol22) THEN
             a(k,k)=SIGN(1.0_pr,a(k,k))*tol22
          END IF
          factor = a(i,k)/a(k,k)
          DO j = 1, n
             a(i,j) = a(i,j) - factor*a(k,j)
          END DO
          b(i) = b(i) - factor*b(k)
       END DO
    END DO

    IF (ABS(s(k))<=tol22 .AND. analyzing) &
    PRINT *,'warning 3351 divide by zero'
    IF (ABS(s(k))<=tol22) THEN
       s(k)=SIGN(1.0_pr,s(k))*tol22
    END IF

    IF (ABS(a(k,k)/s(k))<tol) er = -1

 END SUBROUTINE eliminate

 SUBROUTINE pivot(a, b, s, n, k)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n,k
    INTEGER :: ii,jj,p
    REAL(pr), INTENT(INOUT) :: a(n,n),b(n)
    REAL(pr), INTENT(INOUT) :: s(n)
    REAL(pr) :: dummy,big

     ! PRINT *,n

    p = k
    IF (ABS(s(k))<=tol22 .AND. analyzing) &
    PRINT *,'warning 3369 divide by zero'
    IF (ABS(s(k))<=tol22) THEN
       s(k)=SIGN(1.0_pr,s(k))*tol22
    END IF
    big = ABS(a(k,k)/s(k))
    DO ii = k + 1, n
       IF (ABS(s(ii))<=tol22 .AND. analyzing) &
       PRINT *,'warning 3373 divide by zero'
       IF (ABS(s(ii))<=tol22) THEN
          s(ii)=SIGN(1.0_pr,s(ii))*tol22
       END IF
       dummy = ABS(a(ii,k)/s(ii))
       IF (dummy > big) THEN
          big = dummy
          p = ii
       END IF
    END DO
    IF (p /= k) THEN
       DO jj = k, n
          dummy = a(p,jj)
          a(p,jj) = a(k,jj)
          a(k,jj) = dummy
       END DO
       dummy = b(p)
       b(p) = b(k)
       b(k) = dummy
       dummy = s(p)
       s(p) = s(k)
       s(k) = dummy
    END IF

 END SUBROUTINE pivot

 SUBROUTINE substitute(a, n, b, x, count)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    INTEGER :: i,j,count
    REAL(pr) :: sum
    REAL(pr), INTENT(INOUT) :: a(n,n),b(n)
    REAL(pr), INTENT(INOUT) :: x(max_vector_length, n)

    ! PRINT *,n
    IF (ABS(a(n,n))<=tol22 .AND. analyzing) &
    PRINT *,'warning 3406 divide by zero'
    IF (ABS(a(n,n))<=tol22) THEN
       a(n,n)=SIGN(1.0_pr,a(n,n))*tol22
    END IF
    x(count, n) = b(n)/a(n,n)
    DO i = n - 1, 1, -1
       sum = 0
       DO j = i + 1, n
          sum = sum + a(i,j)*x(count, j)
       END DO
       IF (ABS(a(i,i))<=tol22 .AND. analyzing) &
       PRINT *,'warning 3414 divide by zero'
       IF (ABS(a(i,i))<=tol22) THEN
          a(i,i)=SIGN(1.0_pr,a(i,i))*tol22
       END IF
       x(count, i) = (b(i) - sum)/a(i,i)
    END DO

 END SUBROUTINE substitute

 SUBROUTINE bsplinec(r,P,xp,tie,n1,geom,isect,isect2,isect3,isect4, &
 vec1,vec2)
    USE precision
    IMPLICIT NONE
    CHARACTER :: r*80,r292*80,P*4
    INTEGER :: A,c,i,j,k,l,K1,m,M1,N,tie,geom
!     INTEGER :: ios
    REAL(pr) :: knot(max_vector_length),V(2),weight(max_vector_length), &
    control(max_vector_length),Sum1,Sum2,basis(max_vector_length),t,tol
    REAL(pr) :: Sum3,Sum4,temp2748,xmax,ymax,xmin,ymin,vec1(3),vec2(3)
    INTEGER :: n1,i10
    REAL(pr), DIMENSION(3,n1) :: xp
    INTEGER, DIMENSION(n1) :: isect,isect2,isect3,isect4

    xmax=-1e8_pr
    ymax=-1e8_pr
    xmin=1e8_pr
    ymin=1e8_pr
    tol = 0.001_pr

    IF (P<r(69:72)) THEN
       P=r(69:72)
    END IF

    IF (analyzing2) THEN
       PRINT *,'bsplinec 1441 ',r(69:72)
    END IF

    DO i=1,max_vector_length
       knot(i)=-1e12_pr
    END DO
    ! Defining the b-spline curve
    c=0
    A=0
    K1=0
    i=2
    r292=r
    DO
       i = i - 1
       IF (r292(i:i)==';') THEN
          EXIT
       END IF
       IF (c/=0) THEN
          READ(r292(74:80),*) i
          r = par_lines(i+1)%l
          r292 = r
       END IF
       DO i=1,80
          IF (r292(i:i)==',' .OR. r292(i:i)==';') THEN
             c=c+1
             IF (c==1) THEN
                j=i
             ELSEIF (c==2) THEN
                k=i
                READ(r292(j+1:k-1),*) K1 ! Upper index of sum
             ELSEIF (c==3) THEN
                j=k
                k=i
                READ(r292(j+1:k-1),*) M1 ! Degree of basis functions
                N=1+K1-M1
                A=N+2*M1
             END IF
             DO l=0,A
                IF (c==7+l) THEN
                   j=i
                ELSEIF (c==7+l+1) THEN
                   k=i
                   IF (k<j) THEN
                      READ(r292(1:k-1),*) knot(l+1)      ! knot vector
                   ELSE
                      READ(r292(j+1:k-1),*) knot(l+1)
                   END IF
                END IF

             END DO
             DO l=A,A+K1
                IF (c==8+l) THEN
                   j=i
                ELSEIF (c==8+l+1) THEN
                   k=i
                   IF (k<j) THEN
                      READ(r292(1:k-1),*) weight(l-A+1)        ! weight
                   ELSE
                      READ(r292(j+1:k-1),*) weight(l-A+1)
                   END IF
                END IF
             END DO
             DO l=A+K1,A+4*K1+2
                IF (c==9+l) THEN
                   j=i
                ELSEIF (c==9+l+1) THEN
                   k=i
                   IF (k<j) THEN
                      READ(r292(1:k-1),*) control(l-A-K1+1)
                   ELSE
                      READ(r292(j+1:k-1),*) control(l-A-K1+1)
                   END IF
                END IF
             END DO
             IF (c==12+A+4*K1) THEN
                j=i
             ELSEIF (c==13+A+4*K1) THEN
                k=i
                IF (k<j) THEN
                   READ(r292(1:k-1),*) V(1)       ! Minimum knot vector value
                ELSE
                   READ(r292(j+1:k-1),*) V(1)
                END IF
             END IF
             IF (c==13+A+4*K1) THEN
                j=i
             ELSEIF (c==14+A+4*K1) THEN
                k=i
                IF (k<j) THEN
                   READ(r292(1:k-1),*) V(2)      ! Maximum knot vector value
                ELSE
                   READ(r292(j+1:k-1),*) V(2)
                END IF
             END IF
             IF (r292(i:i)==';') THEN
                EXIT
             END IF
          END IF
       END DO
       IF (i<81 .AND. r292(i:i)==';') THEN
          EXIT
       END IF
    END DO

    DO i10=0,max_vector_length
       t=V(1)+i10*(V(2)-V(1)-tol)/max_vector_length
       Sum1=0
       Sum2=0
       Sum3=0
       Sum4=0
       temp2748=0
       DO i=0,K1
          DO j=0,M1
             DO m=0,K1
                IF (j==0) THEN
                   IF (knot(m+1)<=t .AND. t<knot(m+2)) THEN
                      basis(m+1)=1.0_pr
                   ELSEIF (knot(m+2)<=t .AND. t<=knot(m+3)) THEN
                      basis(m+2)=1.0_pr
                   ELSE
                      basis(m+1)=0.0_pr
                      basis(m+2)=0.0_pr
                   END IF
                ELSEIF (ABS(knot(m+j+1)-knot(m+1))<=tol22 &
                .AND. ABS(knot(m+j+2)-knot(m+2))<=tol22) THEN
                   basis(m+1)=0.0_pr
                ELSEIF (ABS(knot(m+j+1)-knot(m+1))<=tol22) THEN
                   basis(m+1)=basis(m+2)*(knot(m+j+2)-t)/(knot(m+j+2)-knot(m+2))
                ELSEIF (ABS(knot(m+j+2)-knot(m+2))<=tol22) THEN
                   basis(m+1)=(t-knot(m+1))/(knot(m+j+1)-knot(m+1))*basis(m+1)
                ELSE
                   basis(m+1)=(t-knot(m+1))/(knot(m+j+1)-knot(m+1))* &
                   basis(m+1)+basis(m+2)*(knot(m+j+2)-t)/(knot(m+j+2)-knot(m+2))
                END IF
             END DO
          END DO
          Sum1=Sum1+weight(i+1)*control(3*i+1)*basis(i+1)
          Sum2=Sum2+weight(i+1)*control(3*i+2)*basis(i+1)
          Sum3=Sum3+weight(i+1)*control(3*i+3)*basis(i+1)
          Sum4=Sum4+weight(i+1)*basis(i+1)
          temp2748=temp2748+basis(i+1)
       END DO
!        WRITE (bsplinedata2(i10+1)%l,FMT='(E16.9,1x,E16.9,1x,E16.9)') &
!        Sum1/Sum4,Sum2/Sum4,t
       IF (xmax<Sum1/Sum4) THEN
          xmax=Sum1/Sum4
       END IF
       IF (ymax<Sum2/Sum4) THEN
          ymax=Sum2/Sum4
       END IF
       IF (xmin>Sum1/Sum4) THEN
          xmin=Sum1/Sum4
       END IF
       IF (ymin>Sum2/Sum4) THEN
          ymin=Sum2/Sum4
       END IF
    END DO
!     OPEN (UNIT=11,FILE='temp'//slash//'bsplinedata2.txt')
!     DO i=1,n1
!        READ (UNIT=11,FMT=101,IOSTAT=ios)
!        IF (ios/=0) THEN
!           EXIT
!        END IF
!     END DO
!     DO i=1,max_vector_length+1
!        WRITE (UNIT=11,FMT=101) bsplinedata2(i)%l
!     END DO
!     CLOSE (UNIT=11)
    CALL polynomial(r,control,P,knot,weight,Sum3,Sum4,K1,M1, &
    xp,tie,n1,geom,isect,isect2,isect3,isect4,vec1,vec2)
! 101 FORMAT (A80)
 END SUBROUTINE bsplinec

 SUBROUTINE polynomial(r254,control,P,knot,weight,Sum3,Sum4,K1, &
 M1,x,tie,n,geom,isect,isect2,isect3,isect4,vec1,vec2)
    USE precision
    IMPLICIT NONE
    REAL(pr) :: knot(max_vector_length),control(max_vector_length), &
    weight(max_vector_length),Pt(3),Sum(3),Sum4,Lend(3),t
    REAL(pr) :: A(3),B1(3),maxz,basis(max_vector_length),Sum3,t1,t2,t3,t4
    REAL(pr) :: q1,r,s,p1,t100,B(3),B2(3),B3(3),tol,vec1(3),vec2(3)
    REAL(pr) :: f1x,f2x,f3x,f4x,gamma,tol2,xredun,yredun,zredun
    INTEGER :: n
    REAL(pr), DIMENSION(3,n) :: x
    INTEGER, DIMENSION(n) :: isect,isect2,isect3,isect4
    REAL(pr) :: a5,b5,c5,d5,f1y,f2y,f3y,f4y,D,pi,u1,v1,f1z,f2z,f3z,f4z,mag
    COMPLEX(pr) :: Q2,y1,y2,y3
    INTEGER :: i,j,m,K1,M1,k,q,l,q235 = 0, &
    q236(max_vector_length) = 0
!     INTEGER :: ios
    INTEGER :: tie,geom,tracking = 1,tracking2 = 1,tiestore1
    CHARACTER :: P*4,r254*80
    maxz=Sum3/Sum4
    tol=1e-10_pr
    tol2=5e-2_pr
    pi=ACOS(-1.0_pr)

    tiestore1=tie

    IF (analyzing2) THEN
       PRINT *,'polynomial 1673 ',P
    END IF

    ! Opening file to give points inside object

!     IF (geom==1) n=1

   tracking2 = 1
   q235 = 0
   q236 = 0
   tracking = 1
   Pt(1)=x(1,1)
   Pt(2)=x(2,1)
   Pt(3)=x(3,1)

   ! Pt=MATMUL(rotmatinv,Pt)

   ! Direction vector
   Lend(1) = Pt(1) + vec1(1)
   Lend(2) = Pt(2) + vec1(2)
   Lend(3) = Pt(3) + vec1(3)
   A(1)=Lend(1)-Pt(1)
   A(2)=Lend(2)-Pt(2)
   A(3)=Lend(3)-Pt(3)
   DO q=1,max_vector_length
      IF (ABS(knot(q+1)+1e12_pr)<=tol22) THEN
         IF (ABS(knot(q)-knot(q+1))>tol22) THEN
            q235 = q235+1
            q236(q235) = q
         END IF
         EXIT
      END IF
      B1=Pt
      B2=Pt
      B3=Pt
      y1=10.0_pr**12.0_pr
      y2=10.0_pr**12.0_pr
      y3=10.0_pr**12.0_pr
      IF (ABS(knot(q)-knot(q+1))>tol22) THEN
         q235=q235+1
         q236(q235) = q
         ! Parametric points are divided into thirds between each knot
         DO k=0,3,1
            Sum(1)=0
            Sum(2)=0
            Sum(3)=0
            Sum4arr(q235)=0
            t=knot(q)+10.0_pr**(-16.0_pr)+k*(knot(q+1)-knot(q)-2.0_pr* &
            10.0_pr**(-16.0_pr))/(3.0_pr)
            DO i=0,K1
               DO j=0,M1
                  DO m=0,K1
                     IF (j==0) THEN
                        IF (knot(m+1)<=t .AND. t<knot(m+2)) THEN
                           basis(m+1)=1.0_pr
                        ELSEIF (knot(m+2)<=t .AND. t<=knot(m+3)) THEN
                           basis(m+2)=1.0_pr
                        ELSE
                           basis(m+1)=0.0_pr
                           basis(m+2)=0.0_pr
                        END IF
                     ELSEIF (ABS(knot(m+j+1)-knot(m+1))<=tol22 &
                     .AND. ABS(knot(m+j+2)-knot(m+2))<=tol22) THEN
                        basis(m+1)=0.0_pr
                     ELSEIF (ABS(knot(m+j+1)-knot(m+1))<=tol22) THEN
                        basis(m+1)=basis(m+2)*(knot(m+j+2)-t)/(knot(m+j+2)- &
                        knot(m+2))
                     ELSEIF (ABS(knot(m+j+2)-knot(m+2))<=tol22) THEN
                        basis(m+1)=(t-knot(m+1))/(knot(m+j+1)-knot(m+1))* &
                        basis(m+1)
                     ELSE
                        basis(m+1)=(t-knot(m+1))/(knot(m+j+1)-knot(m+1))* &
                        basis(m+1)+basis(m+2)*(knot(m+j+2)-t)/(knot(m+j+2)- &
                        knot(m+2))
                     END IF
                  END DO
               END DO
               Sum(1)=Sum(1)+weight(i+1)*control(3*i+1)*basis(i+1)
               Sum(2)=Sum(2)+weight(i+1)*control(3*i+2)*basis(i+1)
               Sum(3)=Sum(3)+weight(i+1)*control(3*i+3)*basis(i+1)
               Sum4arr(q235)=Sum4arr(q235)+weight(i+1)*basis(i+1)
            END DO
            B(1)=Sum(1)/Sum4arr(q235)
            B(2)=Sum(2)/Sum4arr(q235)
            B(3)=Sum(3)/Sum4arr(q235)
            B = MATMUL(rotmat,B)
            IF (k==0) THEN
               t1=t
               f1x=B(1)
               f1y=B(2)
               f1z=B(3)
            ELSEIF (k==1) THEN
               t2=t
               f2x=B(1)
               f2y=B(2)
               f2z=B(3)
            ELSEIF (k==2) THEN
               t3=t
               f3x=B(1)
               f3y=B(2)
               f3z=B(3)
            ELSEIF (k==3) THEN
               t4=t
               f4x=B(1)
               f4y=B(2)
               f4z=B(3)

               ! Cramer's Rule
               axarr(q235)=((f1x*(t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3* &
               t4**2)-t1**2*(f2x*(t3-t4)-t2*(f3x-f4x)+f3x*t4-t3*f4x)+t1*(f2x* &
               (t3**2-t4**2)-t2**2*(f3x-f4x)+f3x*t4**2-t3**2*f4x)-1*(f2x*(t3** &
               2*t4-t3*t4**2)-t2**2*(f3x*t4-t3*f4x)+t2*(f3x*t4**2-f4x*t3** &
               2))))/((t1**3*(t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3*t4** &
               2)-t1**2*(t2**3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4**3)+t1* &
               (t2**3*(t3**2-t4**2)-t2**2*(t3**3-t4**3)+t3**3*t4**2-t3**2*t4** &
               3)-1*(t2**3*(t3**2*t4-t3*t4**2)-t2**2*(t3**3*t4-t3*t4**3)+t2* &
               (t3**3*t4**2-t4**3*t3**2))))
               bxarr(q235)=((t1**3*(f2x*(t3-t4)-t2*(f3x-f4x)+f3x*t4-t3*f4x)- &
               f1x*(t2**3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4**3)+t1*(t2** &
               3*(f3x-f4x)-f2x*(t3**3-t4**3)+t3**3*f4x-f3x*t4**3)-1*(t2**3* &
               (f3x*t4-t3*f4x)-f2x*(t3**3*t4-t3*t4**3)+t2*(t3**3*f4x-t4**3* &
               f3x))))/((t1**3*(t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3* &
               t4**2)-t1**2*(t2**3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4** &
               3)+t1*(t2**3*(t3**2-t4**2)-t2**2*(t3**3-t4**3)+t3**3*t4**2-t3** &
               2*t4**3)-1*(t2**3*(t3**2*t4-t3*t4**2)-t2**2*(t3**3*t4-t3*t4** &
               3)+t2*(t3**3*t4**2-t4**3*t3**2))))
               cxarr(q235)=((t1**3*(t2**2*(f3x-f4x)-f2x*(t3**2-t4**2)+t3**2* &
               f4x-f3x*t4**2)-t1**2*(t2**3*(f3x-f4x)-f2x*(t3**3-t4**3)+t3**3* &
               f4x-f3x*t4**3)+f1x*(t2**3*(t3**2-t4**2)-t2**2*(t3**3-t4**3)+ &
               t3**3*t4**2-t3**2*t4**3)-1*(t2**3*(t3**2*f4x-f3x*t4**2)-t2**2* &
               (t3**3*f4x-f3x*t4**3)+f2x*(t3**3*t4**2-t4**3*t3**2))))/((t1**3* &
               (t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3*t4**2)-t1**2*(t2** &
               3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4**3)+t1*(t2**3*(t3**2- &
               t4**2)-t2**2*(t3**3-t4**3)+t3**3*t4**2-t3**2*t4**3)-1*(t2**3* &
               (t3**2*t4-t3*t4**2)-t2**2*(t3**3*t4-t3*t4**3)+t2*(t3**3*t4**2- &
               t4**3*t3**2))))
               dxarr(q235)=((t1**3*(t2**2*(f4x*t3-f3x*t4)-t2*(f4x*t3**2-f3x* &
               t4**2)+f2x*t3**2*t4-f2x*t3*t4**2)-t1**2*(t2**3*(f4x*t3-f3x*t4)- &
               t2*(f4x*t3**3-f3x*t4**3)+f2x*t3**3*t4-f2x*t3*t4**3)+t1*(t2**3* &
               (f4x*t3**2-f3x*t4**2)-t2**2*(t3**3*f4x-f3x*t4**3)+f2x*t3**3* &
               t4**2-f2x*t3**2*t4**3)-f1x*(t2**3*(t3**2*t4-t3*t4**2)-t2**2* &
               (t3**3*t4-t3*t4**3)+t2*(t3**3*t4**2-t4**3*t3**2))))/((t1**3* &
               (t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3*t4**2)-t1**2*(t2** &
               3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4**3)+t1*(t2**3*(t3**2- &
               t4**2)-t2**2*(t3**3-t4**3)+t3**3*t4**2-t3**2*t4**3)-1*(t2**3* &
               (t3**2*t4-t3*t4**2)-t2**2*(t3**3*t4-t3*t4**3)+t2*(t3**3*t4**2- &
               t4**3*t3**2))))

               ! Cramer's Rule
               ayarr(q235)=((f1y*(t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3* &
               t4**2)-t1**2*(f2y*(t3-t4)-t2*(f3y-f4y)+f3y*t4-t3*f4y)+t1*(f2y* &
               (t3**2-t4**2)-t2**2*(f3y-f4y)+f3y*t4**2-t3**2*f4y)-1*(f2y*(t3** &
               2*t4-t3*t4**2)-t2**2*(f3y*t4-t3*f4y)+t2*(f3y*t4**2-f4y*t3** &
               2))))/((t1**3*(t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3*t4** &
               2)-t1**2*(t2**3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4**3)+t1* &
               (t2**3*(t3**2-t4**2)-t2**2*(t3**3-t4**3)+t3**3*t4**2-t3**2*t4** &
               3)-1*(t2**3*(t3**2*t4-t3*t4**2)-t2**2*(t3**3*t4-t3*t4**3)+t2* &
               (t3**3*t4**2-t4**3*t3**2))))
               byarr(q235)=((t1**3*(f2y*(t3-t4)-t2*(f3y-f4y)+f3y*t4-t3*f4y)- &
               f1y*(t2**3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4**3)+t1*(t2** &
               3*(f3y-f4y)-f2y*(t3**3-t4**3)+t3**3*f4y-f3y*t4**3)-1*(t2**3* &
               (f3y*t4-t3*f4y)-f2y*(t3**3*t4-t3*t4**3)+t2*(t3**3*f4y-t4**3* &
               f3y))))/((t1**3*(t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3* &
               t4**2)-t1**2*(t2**3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4** &
               3)+t1*(t2**3*(t3**2-t4**2)-t2**2*(t3**3-t4**3)+t3**3*t4**2-t3** &
               2*t4**3)-1*(t2**3*(t3**2*t4-t3*t4**2)-t2**2*(t3**3*t4-t3*t4** &
               3)+t2*(t3**3*t4**2-t4**3*t3**2))))
               cyarr(q235)=((t1**3*(t2**2*(f3y-f4y)-f2y*(t3**2-t4**2)+t3**2* &
               f4y-f3y*t4**2)-t1**2*(t2**3*(f3y-f4y)-f2y*(t3**3-t4**3)+t3**3* &
               f4y-f3y*t4**3)+f1y*(t2**3*(t3**2-t4**2)-t2**2*(t3**3-t4**3)+ &
               t3**3*t4**2-t3**2*t4**3)-1*(t2**3*(t3**2*f4y-f3y*t4**2)-t2**2* &
               (t3**3*f4y-f3y*t4**3)+f2y*(t3**3*t4**2-t4**3*t3**2))))/((t1**3* &
               (t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3*t4**2)-t1**2*(t2** &
               3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4**3)+t1*(t2**3*(t3**2- &
               t4**2)-t2**2*(t3**3-t4**3)+t3**3*t4**2-t3**2*t4**3)-1*(t2**3* &
               (t3**2*t4-t3*t4**2)-t2**2*(t3**3*t4-t3*t4**3)+t2*(t3**3*t4**2- &
               t4**3*t3**2))))
               dyarr(q235)=((t1**3*(t2**2*(f4y*t3-f3y*t4)-t2*(f4y*t3**2-f3y* &
               t4**2)+f2y*t3**2*t4-f2y*t3*t4**2)-t1**2*(t2**3*(f4y*t3-f3y*t4)- &
               t2*(f4y*t3**3-f3y*t4**3)+f2y*t3**3*t4-f2y*t3*t4**3)+t1*(t2**3* &
               (f4y*t3**2-f3y*t4**2)-t2**2*(t3**3*f4y-f3y*t4**3)+f2y*t3**3* &
               t4**2-f2y*t3**2*t4**3)-f1y*(t2**3*(t3**2*t4-t3*t4**2)-t2**2* &
               (t3**3*t4-t3*t4**3)+t2*(t3**3*t4**2-t4**3*t3**2))))/((t1**3* &
               (t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3*t4**2)-t1**2*(t2** &
               3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4**3)+t1*(t2**3*(t3** &
               2-t4**2)-t2**2*(t3**3-t4**3)+t3**3*t4**2-t3**2*t4**3)-1*(t2**3* &
               (t3**2*t4-t3*t4**2)-t2**2*(t3**3*t4-t3*t4**3)+t2*(t3**3*t4**2- &
               t4**3*t3**2))))

               ! Cramer's Rule
               azarr(q235)=((f1z*(t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3* &
               t4**2)-t1**2*(f2z*(t3-t4)-t2*(f3z-f4z)+f3z*t4-t3*f4z)+t1*(f2z* &
               (t3**2-t4**2)-t2**2*(f3z-f4z)+f3z*t4**2-t3**2*f4z)-1*(f2z*(t3** &
               2*t4-t3*t4**2)-t2**2*(f3z*t4-t3*f4z)+t2*(f3z*t4**2-f4z*t3** &
               2))))/((t1**3*(t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3*t4** &
               2)-t1**2*(t2**3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4**3)+t1* &
               (t2**3*(t3**2-t4**2)-t2**2*(t3**3-t4**3)+t3**3*t4**2-t3**2*t4** &
               3)-1*(t2**3*(t3**2*t4-t3*t4**2)-t2**2*(t3**3*t4-t3*t4**3)+t2* &
               (t3**3*t4**2-t4**3*t3**2))))
               bzarr(q235)=((t1**3*(f2z*(t3-t4)-t2*(f3z-f4z)+f3z*t4-t3*f4z)- &
               f1z*(t2**3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4**3)+t1*(t2** &
               3*(f3z-f4z)-f2z*(t3**3-t4**3)+t3**3*f4z-f3z*t4**3)-1*(t2**3* &
               (f3z*t4-t3*f4z)-f2z*(t3**3*t4-t3*t4**3)+t2*(t3**3*f4z-t4**3* &
               f3z))))/((t1**3*(t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3* &
               t4**2)-t1**2*(t2**3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4** &
               3)+t1*(t2**3*(t3**2-t4**2)-t2**2*(t3**3-t4**3)+t3**3*t4**2-t3** &
               2*t4**3)-1*(t2**3*(t3**2*t4-t3*t4**2)-t2**2*(t3**3*t4-t3*t4** &
               3)+t2*(t3**3*t4**2-t4**3*t3**2))))
               czarr(q235)=((t1**3*(t2**2*(f3z-f4z)-f2z*(t3**2-t4**2)+t3**2* &
               f4z-f3z*t4**2)-t1**2*(t2**3*(f3z-f4z)-f2z*(t3**3-t4**3)+t3**3* &
               f4z-f3z*t4**3)+f1z*(t2**3*(t3**2-t4**2)-t2**2*(t3**3-t4**3)+ &
               t3**3*t4**2-t3**2*t4**3)-1*(t2**3*(t3**2*f4z-f3z*t4**2)-t2**2* &
               (t3**3*f4z-f3z*t4**3)+f2z*(t3**3*t4**2-t4**3*t3**2))))/((t1**3* &
               (t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3*t4**2)-t1**2*(t2** &
               3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4**3)+t1*(t2**3*(t3**2- &
               t4**2)-t2**2*(t3**3-t4**3)+t3**3*t4**2-t3**2*t4**3)-1*(t2**3* &
               (t3**2*t4-t3*t4**2)-t2**2*(t3**3*t4-t3*t4**3)+t2*(t3**3*t4**2- &
               t4**3*t3**2))))
               dzarr(q235)=((t1**3*(t2**2*(f4z*t3-f3z*t4)-t2*(f4z*t3**2-f3z* &
               t4**2)+f2z*t3**2*t4-f2z*t3*t4**2)-t1**2*(t2**3*(f4z*t3-f3z*t4)- &
               t2*(f4z*t3**3-f3z*t4**3)+f2z*t3**3*t4-f2z*t3*t4**3)+t1*(t2**3* &
               (f4z*t3**2-f3z*t4**2)-t2**2*(t3**3*f4z-f3z*t4**3)+f2z*t3**3* &
               t4**2-f2z*t3**2*t4**3)-f1z*(t2**3*(t3**2*t4-t3*t4**2)-t2**2* &
               (t3**3*t4-t3*t4**3)+t2*(t3**3*t4**2-t4**3*t3**2))))/((t1**3* &
               (t2**2*(t3-t4)-t2*(t3**2-t4**2)+t3**2*t4-t3*t4**2)-t1**2*(t2** &
               3*(t3-t4)-t2*(t3**3-t4**3)+t3**3*t4-t3*t4**3)+t1*(t2**3*(t3** &
               2-t4**2)-t2**2*(t3**3-t4**3)+t3**3*t4**2-t3**2*t4**3)-1*(t2**3* &
               (t3**2*t4-t3*t4**2)-t2**2*(t3**3*t4-t3*t4**3)+t2*(t3**3*t4**2- &
               t4**3*t3**2))))
               n529 = n529 + 1
               WRITE (bsplinecoeff(n529)%l,FMT='(E16.9,1X,E16.9,1X,E16.9, &
               & 1X,E16.9,1X,E16.9,1X,E16.9)') &
                      axarr(q235),bxarr(q235),cxarr(q235),dxarr(q235),t1,t4
               n529 = n529 + 1
               WRITE (bsplinecoeff(n529)%l,FMT='(E16.9,1X,E16.9,1X,E16.9, &
               & 1X,E16.9,1X,E16.9,1X,E16.9)') &
                      ayarr(q235),byarr(q235),cyarr(q235),dyarr(q235),t1,t4
               n529 = n529 + 1
               WRITE (bsplinecoeff(n529)%l,FMT='(E16.9,1X,E16.9,1X,E16.9, &
               & 1X,E16.9,1X,E16.9,1X,E16.9)') &
                      azarr(q235),bzarr(q235),czarr(q235),dzarr(q235),t1,t4
            END IF
            IF (k==3) THEN
                DO i=0,num_points
                   t=knot(q)+i*(knot(q+1)-knot(q))/num_points
                   IF (ABS(t)<=tol22) t=tol22
                   xredun = axarr(q235)*t**3+bxarr(q235)*t**2+cxarr(q235)*t+ &
                   dxarr(q235)
                   yredun = ayarr(q235)*t**3+byarr(q235)*t**2+cyarr(q235)*t+ &
                   dyarr(q235)
                   zredun = azarr(q235)*t**3+bzarr(q235)*t**2+czarr(q235)*t+ &
                   dzarr(q235)
                   WRITE (bsplinedata(tracking2)%l,FMT='(F7.3,1X,F7.3,1X, &
                   & F7.3)') xredun,yredun,zredun
                   tracking2=tracking2+1
                END DO
            END IF
         END DO
      END IF
    END DO

!  OPEN (UNIT=525,FILE='temp'//slash//'bsplinedata.txt')
!  i=1
!  IF (tracking2>1) THEN
!     DO
!        READ (UNIT=525,FMT=103,IOSTAT=ios) bsplinedata3(i)%l
!        IF (bsplinedata(tracking2-i)%l==bsplinedata3(i)%l .OR. &
!            bsplinedata(i)%l==bsplinedata3(i)%l) THEN
!           i=i+1
!        ELSE
!           i=i
!        END IF
!        IF (ios/=0) THEN
!           EXIT
!        END IF
!        IF (i==20) THEN
!           EXIT
!        END IF
!     END DO
!  END IF
!
!  IF (i/=20 .AND. tracking2>1) THEN
!     DO i=1,tracking2-1
!        WRITE (UNIT=525,FMT=103) bsplinedata(i)%l
!     END DO
!     tracking2=1
!  ELSE
!     IF (analyzing2) THEN
!        PRINT *,'redundant spline'
!     END IF
!  END IF


!  CLOSE (UNIT=525)

    DO l=1,n
       IF (tie==n+1) THEN
          EXIT
       END IF
       IF (x(1,l)<1e7 .AND. tiestore1==0 .OR. tiestore1==l .AND. x(1,l)<1e7) THEN

          Pt(1)=x(1,l)
          Pt(2)=x(2,l)
          Pt(3)=x(3,l)
!           PRINT *,l,x(1,l),x(2,l),x(3,l),' 3878'
          ! Pt=MATMUL(rotmatinv,Pt)

          ! If point is outside object box, it is outside object
          Lend(1)=Pt(1)+vec1(1)
          Lend(2)=Pt(2)+vec1(2)
          Lend(3)=Pt(3)+vec1(3)

          ! Direction vector
          A(1)=Lend(1)-Pt(1)
          A(2)=Lend(2)-Pt(2)
          A(3)=Lend(3)-Pt(3)
          DO k=1,q235-1
             B1=Pt
             B2=Pt
             B3=Pt
             y1=10.0_pr**12.0_pr
             y2=10.0_pr**12.0_pr
             y3=10.0_pr**12.0_pr

             IF (ABS(Sum4arr(k))>tol22 .AND. geom==0) THEN

                a5=(axarr(k)*A(1)+ayarr(k)*A(2)+azarr(k)*A(3))
                b5=(bxarr(k)*A(1)+byarr(k)*A(2)+bzarr(k)*A(3))
                c5=(cxarr(k)*A(1)+cyarr(k)*A(2)+czarr(k)*A(3))
                d5=(dxarr(k)-Pt(1))*A(1)+A(2)*(dyarr(k)-Pt(2))+ &
                A(3)*(dzarr(k)-Pt(3))

                ! Cubic equation for finding parameter where the dot product is zero
                r=b5/a5
                s=c5/a5
                t100=d5/a5
                p1=(3.0_pr*s-r**2)/3.0_pr
                q1=2.0_pr*(r**3)/27.0_pr-r*s/3.0_pr+t100
                Q2=SQRT(CMPLX(-p1*p1*p1/27.0_pr))
                D=(p1/3.0_pr)**3+(q1/2.0_pr)**2
                IF (D<0.0_pr .AND. ABS(q1/(2.0_pr*REAL(Q2))) <= 1.0_pr) THEN
                   gamma=ACOS(-q1/(2.0_pr*REAL(Q2)))
                   y1=2.0_pr*((Q2)**(1.0_pr/3.0_pr))* &
                   COS(gamma/3.0_pr)
                   y2=2.0_pr*((Q2)**(1.0_pr/3.0_pr))* &
                   COS(gamma/3.0_pr+2*(pi)/3.0_pr)
                   y3=2.0_pr*((Q2)**(1.0_pr/3.0_pr))* &
                   COS(gamma/3.0_pr+4*(pi)/3.0_pr)
!                    PRINT *,REAL(y1)-r/3.0_pr,REAL(y2)-r/3.0_pr, &
!                    REAL(y3)-r/3.0_pr,' 3931'
!                    PRINT *,knot(q236(k)),knot(q236(k+1))
                ELSE
                   IF (ABS((-q1/2.0_pr+SQRT(D)))<=tol22) THEN
                      u1 = 1/tol22
                   ELSE
                      u1=(-q1/2.0_pr+SQRT(D))/ABS((-q1/2.0_pr+SQRT(D)))* &
                      ABS((-q1/2.0_pr+SQRT(D)))**(1.0_pr/3.0_pr)
                   END IF
                   IF (ABS((-q1/2.0_pr-SQRT(D)))<=tol22) THEN
                      v1 = 1/tol22
                   ELSE
                      v1=(-q1/2.0_pr-SQRT(D))/ABS((-q1/2.0_pr-SQRT(D)))* &
                      ABS((-q1/2.0_pr-SQRT(D)))**(1.0_pr/3.0_pr)
                   END IF
                   y1=u1+v1
                   y2=-(u1+v1)/2.0_pr+(u1-v1)*CMPLX(0.0_pr,1.0_pr)* &
                   SQRT(3.0_pr)/2.0_pr
                   y3=-(u1+v1)/2.0_pr-(u1-v1)*CMPLX(0.0_pr,1.0_pr)* &
                   SQRT(3.0_pr)/2.0_pr
!                    PRINT *,REAL(y1)-r/3.0_pr,REAL(y2)-r/3.0_pr, &
!                    REAL(y3)-r/3.0_pr,' 3944'
!                    PRINT *,knot(q236(k)),knot(q236(k+1))
                END IF
                ! Roots must be in parametric range and not be the same root already found
                IF (knot(q236(k))<=REAL(y1)-r/3.0_pr .AND. REAL(y1)-r/3.0_pr<= &
                knot(q236(k+1)) .AND. ABS(AIMAG(y1))<tol) THEN
                   t=REAL(y1)-r/3.0_pr
                   B1(1)=axarr(k)*t**3+bxarr(k)*t**2+cxarr(k)*t+dxarr(k)
                   B1(2)=ayarr(k)*t**3+byarr(k)*t**2+cyarr(k)*t+dyarr(k)
                   B1(3)=azarr(k)*t**3+bzarr(k)*t**2+czarr(k)*t+dzarr(k)
                   IF (l==n+1) THEN
                      PRINT *,Pt
                      PRINT *,B1(1),B1(2),B1(3)
                      PRINT *,l,' ',r254(69:72),' 3966'
                   END IF
                   IF (tie>0 .AND. analyzing) THEN
                      WRITE (polynomialdata2(tracking)%l,FMT='(E16.9,1x, &
                      & E16.9,1x,E16.9,1x,E16.9,1x,A10)') &
                      x(1,l),x(2,l),B1(1),B1(2),'horizontal'
                      WRITE (polynomialdata2(tracking+1)%l,FMT='(E16.9,1x, &
                      & E16.9,1x,E16.9,1x,E16.9)') &
                      REAL(y1)-r/3.0_pr,REAL(y2)-r/3.0_pr,REAL(y3)-r/3.0_pr,D
                      WRITE (polynomialdata2(tracking+2)%l,FMT='(E16.9,1x, &
                      & E16.9)') knot(q236(k)),knot(q236(k+1))
                      WRITE (polynomialdata2(tracking+3)%l,FMT='(E16.9)') maxz
                      tracking=tracking+4
                   END IF
                END IF
                IF (knot(q236(k))<=REAL(y2)-r/3.0_pr .AND. REAL(y2)-r/3.0_pr<= &
                knot(q236(k+1)) .AND. ABS(AIMAG(y2))<tol) THEN
                   t=REAL(y2)-r/3.0_pr
                   B2(1)=axarr(k)*t**3+bxarr(k)*t**2+cxarr(k)*t+dxarr(k)
                   B2(2)=ayarr(k)*t**3+byarr(k)*t**2+cyarr(k)*t+dyarr(k)
                   B2(3)=azarr(k)*t**3+bzarr(k)*t**2+czarr(k)*t+dzarr(k)
                   IF (l==n+1) THEN
                      PRINT *,Pt
                      PRINT *,B2(1),B2(2),B2(3)
                      PRINT *,l,' ',r254(69:72),' 3991'
                   END IF
                   IF (tie>0 .AND. analyzing) THEN
                      WRITE (polynomialdata2(tracking)%l,FMT='(E16.9,1x, &
                      & E16.9,1x,E16.9,1x,E16.9,1x,A10)') &
                      x(1,l),x(2,l),B2(1),B2(2),'horizontal'
                      WRITE (polynomialdata2(tracking+1)%l,FMT='(E16.9,1x, &
                      & E16.9,1x,E16.9,1x,E16.9)') &
                      REAL(y1)-r/3.0_pr,REAL(y2)-r/3.0_pr,REAL(y3)-r/3.0_pr,D
                      WRITE (polynomialdata2(tracking+2)%l,FMT='(E16.9,1x, &
                      & E16.9)') knot(q236(k)),knot(q236(k+1))
                      WRITE (polynomialdata2(tracking+3)%l,FMT='(E16.9)') maxz
                      tracking=tracking+4
                   END IF
                END IF
                IF (knot(q236(k))<=REAL(y3)-r/3.0_pr .AND. REAL(y3)-r/3.0_pr<= &
                knot(q236(k+1)) .AND. ABS(AIMAG(y3))<tol) THEN
                   t=REAL(y3)-r/3.0_pr
                   B3(1)=axarr(k)*t**3+bxarr(k)*t**2+cxarr(k)*t+dxarr(k)
                   B3(2)=ayarr(k)*t**3+byarr(k)*t**2+cyarr(k)*t+dyarr(k)
                   B3(3)=azarr(k)*t**3+bzarr(k)*t**2+czarr(k)*t+dzarr(k)
                   IF (l==n+1) THEN
                      PRINT *,Pt
                      PRINT *,B3(1),B3(2),B3(3)
                      PRINT *,l,' ',r254(69:72),' 4016'
                   END IF
                   IF (tie>0 .AND. analyzing) THEN
                      WRITE (polynomialdata2(tracking)%l,FMT='(E16.9,1x, &
                      & E16.9,1x,E16.9,1x,E16.9,1x,A10)') &
                      x(1,l),x(2,l),B3(1),B3(2),'horizontal'
                      WRITE (polynomialdata2(tracking+1)%l,FMT='(E16.9,1x, &
                      & E16.9,1x,E16.9,1x,E16.9)') &
                      REAL(y1)-r/3.0_pr,REAL(y2)-r/3.0_pr,REAL(y3)-r/3.0_pr,D
                      WRITE (polynomialdata2(tracking+2)%l,FMT='(E16.9,1x, &
                      & E16.9)') knot(q236(k)),knot(q236(k+1))
                      WRITE (polynomialdata2(tracking+3)%l,FMT='(E16.9)') maxz
                      tracking=tracking+4
                   END IF
                END IF
!                 PRINT *,B1
!                 PRINT *,Pt
!                 PRINT *,'4016'
                B1=B1-Pt
                mag=SQRT(B1(1)**2+B1(2)**2+B1(3)**2)
                IF (mag>tol22) THEN
!                    PRINT *,B1/mag
!                    PRINT *,vec2
!                    PRINT *,B1(3)
                   B1=B1/mag-vec2
                   IF (SQRT(DOT_PRODUCT(B1,B1))<=tol2 .AND. tie>0 .AND. &
                   analyzing) &
                   PRINT *,SQRT(DOT_PRODUCT(B1,B1)),'forward vec2'
                END IF
                IF (SQRT(DOT_PRODUCT(B1,B1))<=tol2 .AND. mag>tol22) THEN
                   isect3(l)=isect3(l)+1
                   IF (l==n+1) THEN
                      PRINT *,l,isect(l),isect2(l),isect3(l),isect4(l),' 4054'
                      PRINT *,vec2,' ',r254(69:72)
                   END IF
                END IF
                IF (mag>tol22) THEN
!                    PRINT *,B1/mag
!                    PRINT *,vec2
!                    PRINT *,B1(3)
                   B1=B1+2*vec2
                   IF (SQRT(DOT_PRODUCT(B1,B1))<=tol2 .AND. tie>0 .AND. &
                   analyzing) &
                   PRINT *,SQRT(DOT_PRODUCT(B1,B1)),'backward vec2'
                END IF
                IF (SQRT(DOT_PRODUCT(B1,B1))<=tol2 .AND. mag>tol22) THEN
                   isect4(l)=isect4(l)+1
                   IF (l==n+1) THEN
                      PRINT *,l,isect(l),isect2(l),isect3(l),isect4(l),' 4061'
                      PRINT *,vec2,' ',r254(69:72)
                   END IF
                END IF
!                 PRINT *,B2
!                 PRINT *,Pt
!                 PRINT *,'4036'
                B2=B2-Pt
                mag=SQRT(B2(1)**2+B2(2)**2+B2(3)**2)
                IF (mag>tol22) THEN
!                    PRINT *,B2/mag
!                    PRINT *,vec2
!                    PRINT *,B2(3)
                   B2=B2/mag-vec2
                   IF (SQRT(DOT_PRODUCT(B2,B2))<=tol2 .AND. tie>0 .AND. &
                   analyzing) &
                   PRINT *,SQRT(DOT_PRODUCT(B2,B2)),'forward vec2'
                END IF
                IF (SQRT(DOT_PRODUCT(B2,B2))<=tol2 .AND. mag>tol22) THEN
                   isect3(l)=isect3(l)+1
                   IF (l==n+1) THEN
                      PRINT *,l,isect(l),isect2(l),isect3(l),isect4(l),' 4075'
                      PRINT *,vec2,' ',r254(69:72)
                   END IF
                END IF
                IF (mag>tol22) THEN
!                    PRINT *,B2/mag
!                    PRINT *,vec2
!                    PRINT *,B2(3)
                   B2=B2+2*vec2
                   IF (SQRT(DOT_PRODUCT(B2,B2))<=tol2 .AND. tie>0 .AND. &
                   analyzing) &
                   PRINT *,SQRT(DOT_PRODUCT(B2,B2)),'backward vec2'
                END IF
                IF (SQRT(DOT_PRODUCT(B2,B2))<=tol2 .AND. mag>tol22) THEN
                   isect4(l)=isect4(l)+1
                   IF (l==n+1) THEN
                      PRINT *,l,isect(l),isect2(l),isect3(l),isect4(l),' 4082'
                      PRINT *,vec2,' ',r254(69:72)
                   END IF
                END IF
!                 PRINT *,B3
!                 PRINT *,Pt
!                 PRINT *,'4056'
                B3=B3-Pt
                mag=SQRT(B3(1)**2+B3(2)**2+B3(3)**2)
                IF (mag>tol22) THEN
!                    PRINT *,B3/mag
!                    PRINT *,vec2
!                    PRINT *,B3(3)
                   B3=B3/mag-vec2
                   IF (SQRT(DOT_PRODUCT(B3,B3))<=tol2 .AND. tie>0 .AND. &
                   analyzing) &
                   PRINT *,SQRT(DOT_PRODUCT(B3,B3)),'forward vec2'
                END IF
                IF (SQRT(DOT_PRODUCT(B3,B3))<=tol2 .AND. mag>tol22) THEN
                   isect3(l)=isect3(l)+1
                   IF (l==n+1) THEN
                      PRINT *,l,isect(l),isect2(l),isect3(l),isect4(l),' 4094'
                      PRINT *,vec2,' ',r254(69:72)
                   END IF
                END IF
                IF (mag>tol22) THEN
!                    PRINT *,B3/mag
!                    PRINT *,vec2
!                    PRINT *,B3(3)
                   B3=B3+2*vec2
                   IF (SQRT(DOT_PRODUCT(B3,B3))<=tol2 .AND. tie>0 .AND. &
                   analyzing) &
                   PRINT *,SQRT(DOT_PRODUCT(B3,B3)),'backward vec2'
                END IF
                IF (SQRT(DOT_PRODUCT(B3,B3))<=tol2 .AND. mag>tol22) THEN
                   isect4(l)=isect4(l)+1
                   IF (l==n+1) THEN
                      PRINT *,l,isect(l),isect2(l),isect3(l),isect4(l),' 4101'
                      PRINT *,vec2,' ',r254(69:72)
                   END IF
                END IF

             END IF
          END DO
          DO k=1,q235-1
                ! Using previous procedure with vertical line intersections
             Pt(1)=x(1,l)
             Pt(2)=x(2,l)
             Pt(3)=x(3,l)
             ! Pt=MATMUL(rotmatinv,Pt)
             Lend(1)=Pt(1)+vec2(1)
             Lend(2)=Pt(2)+vec2(2)
             Lend(3)=Pt(3)+vec2(3)
             A(1)=Lend(1)-Pt(1)
             A(2)=Lend(2)-Pt(2)
             A(3)=Lend(3)-Pt(3)
             B1=Pt
             B2=Pt
             B3=Pt
             IF (ABS(Sum4arr(k))>tol22 .AND. geom==0) THEN
                a5=(axarr(k)*A(1)+ayarr(k)*A(2)+azarr(k)*A(3))
                b5=(bxarr(k)*A(1)+byarr(k)*A(2)+bzarr(k)*A(3))
                c5=(cxarr(k)*A(1)+cyarr(k)*A(2)+czarr(k)*A(3))
                d5=(dxarr(k)-Pt(1))*A(1)+A(2)*(dyarr(k)-Pt(2))+ &
                A(3)*(dzarr(k)-Pt(3))
                r=b5/a5
                s=c5/a5
                t100=d5/a5
                p1=(3.0_pr*s-r**2)/3.0_pr
                q1=2.0_pr*(r**3)/27.0_pr-r*s/3.0_pr+t100
                Q2=SQRT(CMPLX(-p1*p1*p1/27.0_pr))
                D=(p1/3)**3+(q1/2)**2
                IF (D<0.0_pr .AND. ABS(q1/(2.0_pr*REAL(Q2))) <= 1.0_pr) THEN
                   gamma=ACOS(-q1/(2.0_pr*REAL(Q2)))
                   y1=2.0_pr*((Q2)**(1.0_pr/3.0_pr))* &
                   COS(gamma/3.0_pr)
                   y2=2.0_pr*((Q2)**(1.0_pr/3.0_pr))* &
                   COS(gamma/3.0_pr+2.0_pr*(pi)/3.0_pr)
                   y3=2.0_pr*((Q2)**(1.0_pr/3.0_pr))* &
                   COS(gamma/3.0_pr+4.0_pr*(pi)/3.0_pr)
                ELSE
                   IF (ABS((-q1/2.0_pr+SQRT(D)))<=tol22) THEN
                      u1 = 1/tol22
                   ELSE
                      u1=(-q1/2.0_pr+SQRT(D))/ABS((-q1/2.0_pr+SQRT(D)))* &
                      ABS((-q1/2.0_pr+SQRT(D)))**(1.0_pr/3.0_pr)
                   END IF
                   IF (ABS((-q1/2.0_pr-SQRT(D)))<=tol22) THEN
                      v1 = 1/tol22
                   ELSE
                      v1=(-q1/2.0_pr-SQRT(D))/ABS((-q1/2.0_pr-SQRT(D)))* &
                      ABS((-q1/2.0_pr-SQRT(D)))**(1.0_pr/3.0_pr)
                   END IF
                   y1=u1+v1
                   y2=-(u1+v1)/2.0_pr+(u1-v1)*CMPLX(0.0_pr,1.0_pr)* &
                   SQRT(3.0_pr)/2.0_pr
                   y3=-(u1+v1)/2.0_pr-(u1-v1)*CMPLX(0.0_pr,1.0_pr)* &
                   SQRT(3.0_pr)/2.0_pr
                END IF
                IF (knot(q236(k))<=REAL(y1)-r/3.0_pr .AND. REAL(y1)-r/3.0_pr<= &
                knot(q236(k+1)) .AND. ABS(AIMAG(y1))<tol) THEN
                   t=REAL(y1)-r/3.0_pr
                   B1(1)=axarr(k)*t**3+bxarr(k)*t**2+cxarr(k)*t+dxarr(k)
                   B1(2)=ayarr(k)*t**3+byarr(k)*t**2+cyarr(k)*t+dyarr(k)
                   B1(3)=azarr(k)*t**3+bzarr(k)*t**2+czarr(k)*t+dzarr(k)
                   IF (l==n+1) THEN
                      PRINT *,Pt
                      PRINT *,B1(1),B1(2),B1(3)
                      PRINT *,l,' ',r254(69:72),' 4175'
                   END IF
                   IF (tie>0 .AND. analyzing) THEN
                      WRITE (polynomialdata2(tracking)%l,FMT='(E16.9,1x, &
                      & E16.9,1x,E16.9,1x,E16.9,1x,A10)') &
                      x(1,l),x(2,l),B1(1),B1(2),'vertical'
                      WRITE (polynomialdata2(tracking+1)%l,FMT='(E16.9,1x, &
                      & E16.9,1x,E16.9,1x,E16.9)') &
                      REAL(y1)-r/3.0_pr,REAL(y2)-r/3.0_pr,REAL(y3)-r/3.0_pr,D
                      WRITE (polynomialdata2(tracking+2)%l,FMT='(E16.9,1x, &
                      & E16.9)') knot(q236(k)),knot(q236(k+1))
                      WRITE (polynomialdata2(tracking+3)%l,FMT='(E16.9)') maxz
                      tracking=tracking+4
                   END IF
                END IF
                IF (knot(q236(k))<=REAL(y2)-r/3.0_pr .AND. REAL(y2)-r/3.0_pr<= &
                knot(q236(k+1)) .AND. ABS(AIMAG(y2))<tol) THEN
                   t=REAL(y2)-r/3.0_pr
                   B2(1)=axarr(k)*t**3+bxarr(k)*t**2+cxarr(k)*t+dxarr(k)
                   B2(2)=ayarr(k)*t**3+byarr(k)*t**2+cyarr(k)*t+dyarr(k)
                   B2(3)=azarr(k)*t**3+bzarr(k)*t**2+czarr(k)*t+dzarr(k)
                   IF (l==n+1) THEN
                      PRINT *,Pt
                      PRINT *,B2(1),B2(2),B2(3)
                      PRINT *,l,' ',r254(69:72),' 4200'
                   END IF
                   IF (tie>0 .AND. analyzing) THEN
                      WRITE (polynomialdata2(tracking)%l,FMT='(E16.9,1x, &
                      & E16.9,1x,E16.9,1x,E16.9,1x,A10)') &
                      x(1,l),x(2,l),B2(1),B2(2),'vertical'
                      WRITE (polynomialdata2(tracking+1)%l,FMT='(E16.9,1x, &
                      & E16.9,1x,E16.9,1x,E16.9)') &
                      REAL(y1)-r/3.0_pr,REAL(y2)-r/3.0_pr,REAL(y3)-r/3.0_pr,D
                      WRITE (polynomialdata2(tracking+2)%l,FMT='(E16.9,1x, &
                      & E16.9)') knot(q236(k)),knot(q236(k+1))
                      WRITE (polynomialdata2(tracking+3)%l,FMT='(E16.9)') maxz
                      tracking=tracking+4
                   END IF
                END IF
                IF (knot(q236(k))<=REAL(y3)-r/3.0_pr .AND. REAL(y3)-r/3.0_pr<= &
                knot(q236(k+1)) .AND. ABS(AIMAG(y3))<tol) THEN
                   t=REAL(y3)-r/3.0_pr
                   B3(1)=axarr(k)*t**3+bxarr(k)*t**2+cxarr(k)*t+dxarr(k)
                   B3(2)=ayarr(k)*t**3+byarr(k)*t**2+cyarr(k)*t+dyarr(k)
                   B3(3)=azarr(k)*t**3+bzarr(k)*t**2+czarr(k)*t+dzarr(k)
                   IF (l==n+1) THEN
                      PRINT *,Pt
                      PRINT *,B3(1),B3(2),B3(3)
                      PRINT *,l,' ',r254(69:72),' 4225'
                   END IF
                   IF (tie>0 .AND. analyzing) THEN
                      WRITE (polynomialdata2(tracking)%l,FMT='(E16.9,1x, &
                      & E16.9,1x,E16.9,1x,E16.9,1x,A10)') &
                      x(1,l),x(2,l),B3(1),B3(2),'vertical'
                      WRITE (polynomialdata2(tracking+1)%l,FMT='(E16.9,1x, &
                      & E16.9,1x,E16.9,1x,E16.9)') &
                      REAL(y1)-r/3.0_pr,REAL(y2)-r/3.0_pr,REAL(y3)-r/3.0_pr,D
                      WRITE (polynomialdata2(tracking+2)%l,FMT='(E16.9,1x, &
                      & E16.9)') knot(q236(k)),knot(q236(k+1))
                      WRITE (polynomialdata2(tracking+3)%l,FMT='(E16.9)') maxz
                      tracking=tracking+4
                   END IF
                END IF
                IF (tie>0 .AND. analyzing) PRINT *,B1,Pt
                IF (tie>0 .AND. analyzing) PRINT *,rotmatinv
                B1=B1-Pt
                mag=SQRT(B1(1)**2+B1(2)**2+B1(3)**2)
                IF (mag>tol22) THEN
!                    PRINT *,B1/mag
!                    PRINT *,vec1
!                    PRINT *,B1(3)
                   B1=B1/mag-vec1
                   IF (SQRT(DOT_PRODUCT(B1,B1))<=tol2 .AND. tie>0 .AND. &
                   analyzing) &
                   PRINT *,SQRT(DOT_PRODUCT(B1,B1)),'forward vec1',k,q235-1, &
                   y1-r/3.0_pr,y2-r/3.0_pr,y3-r/3.0_pr
                END IF
                IF (SQRT(DOT_PRODUCT(B1,B1))<=tol2 .AND. mag>tol22) THEN
                   isect(l)=isect(l)+1
                   IF (l==n+1) THEN
                      PRINT *,l,isect(l),isect2(l),isect3(l),isect4(l),' 4240'
                      PRINT *,vec1,' ',r254(69:72)
                   END IF
                END IF
                IF (mag>tol22) THEN
!                    PRINT *,B1/mag
!                    PRINT *,vec1
!                    PRINT *,B1(3)
                   B1=B1+2*vec1
                   IF (SQRT(DOT_PRODUCT(B1,B1))<=tol2 .AND. tie>0 .AND. analyzing) &
                   PRINT *,SQRT(DOT_PRODUCT(B1,B1)),'backward vec1'
                END IF
                IF (SQRT(DOT_PRODUCT(B1,B1))<=tol2 .AND. mag>tol22) THEN
                   isect2(l)=isect2(l)+1
                   IF (l==n+1) THEN
                      PRINT *,l,isect(l),isect2(l),isect3(l),isect4(l),' 4247'
                      PRINT *,vec1,' ',r254(69:72)
                   END IF
                END IF
                IF (tie>0 .AND. analyzing) PRINT *,B2,Pt
                B2=B2-Pt
                mag=SQRT(B2(1)**2+B2(2)**2+B2(3)**2)
                IF (mag>tol22) THEN
!                    PRINT *,B2/mag
!                    PRINT *,vec1
!                    PRINT *,B2(3)
                   B2=B2/mag-vec1
                   IF (SQRT(DOT_PRODUCT(B2,B2))<=tol2 .AND. tie>0 .AND. &
                   analyzing) &
                   PRINT *,SQRT(DOT_PRODUCT(B2,B2)),'forward vec1',k,q235-1, &
                   y1-r/3.0_pr,y2-r/3.0_pr,y3-r/3.0_pr
                END IF
                IF (SQRT(DOT_PRODUCT(B2,B2))<=tol2 .AND. mag>tol22) THEN
                   isect(l)=isect(l)+1
                   IF (l==n+1) THEN
                      PRINT *,l,isect(l),isect2(l),isect3(l),isect4(l),' 4271'
                      PRINT *,vec1,' ',r254(69:72)
                   END IF
                END IF
                IF (mag>tol22) THEN
!                    PRINT *,B2/mag
!                    PRINT *,vec1
!                    PRINT *,B2(3)
                   B2=B2+2*vec1
                   IF (SQRT(DOT_PRODUCT(B2,B2))<=tol2 .AND. tie>0 .AND. &
                   analyzing) &
                   PRINT *,SQRT(DOT_PRODUCT(B2,B2)),'backward vec1'
                END IF
                IF (SQRT(DOT_PRODUCT(B2,B2))<=tol2 .AND. mag>tol22) THEN
                   isect2(l)=isect2(l)+1
                   IF (l==n+1) THEN
                      PRINT *,l,isect(l),isect2(l),isect3(l),isect4(l),' 4278'
                      PRINT *,vec1,' ',r254(69:72)
                   END IF
                END IF
                IF (tie>0 .AND. analyzing) PRINT *,B3,Pt
                B3=B3-Pt
                mag=SQRT(B3(1)**2+B3(2)**2+B3(3)**2)
                IF (mag>tol22) THEN
!                    PRINT *,B3/mag
!                    PRINT *,vec1
!                    PRINT *,B3(3)
                   B3=B3/mag-vec1
                   IF (SQRT(DOT_PRODUCT(B3,B3))<=tol2 .AND. tie>0 .AND. &
                   analyzing) &
                   PRINT *,SQRT(DOT_PRODUCT(B3,B3)),'forward vec1',k, &
                   q235-1,y1-r/3.0_pr,y2-r/3.0_pr,y3-r/3.0_pr
                END IF
                IF (SQRT(DOT_PRODUCT(B3,B3))<=tol2 .AND. mag>tol22) THEN
                   isect(l)=isect(l)+1
                   IF (l==n+1) THEN
                      PRINT *,l,isect(l),isect2(l),isect3(l),isect4(l),' 4292'
                      PRINT *,vec1,' ',r254(69:72)
                   END IF
                END IF
                IF (mag>tol22) THEN
!                    PRINT *,B3/mag
!                    PRINT *,vec1
!                    PRINT *,B3(3)
                   B3=B3+2*vec1
                   IF (SQRT(DOT_PRODUCT(B3,B3))<=tol2 .AND. tie>0 .AND. &
                   analyzing) &
                   PRINT *,SQRT(DOT_PRODUCT(B3,B3)),'backward vec1'
                END IF
                IF (SQRT(DOT_PRODUCT(B3,B3))<=tol2 .AND. mag>tol22) THEN
                   isect2(l)=isect2(l)+1
                   IF (l==n+1) THEN
                      PRINT *,l,isect(l),isect2(l),isect3(l),isect4(l),' 4299'
                      PRINT *,vec1,' ',r254(69:72)
                   END IF
                END IF
             END IF
          END DO
       END IF
       IF (l==tie) THEN
          EXIT
       END IF
    END DO

    IF (tie==n+1) THEN
       tie=tiestore1
    END IF

    IF (tie>0 .AND. analyzing) THEN
       OPEN (UNIT=526,FILE='temp'//slash//'polynomialdata2.txt')
       DO i=1,tracking-1
          WRITE (UNIT=526,FMT=105) polynomialdata2(i)%l
       END DO
       tracking=1
       CLOSE (UNIT=526)
    END IF
    q235 = 0
! 103 FORMAT (A80)
105 FORMAT (A80)
 END SUBROUTINE polynomial

 SUBROUTINE trimline(r,P,xp,n,vec1,vec2,extrude,isect3d,isect3d2, &
 isect3d3,isect3d4,tie,rots,rotf)
    USE precision
    IMPLICIT NONE
    CHARACTER :: r*80,P*4,r294*80
    INTEGER :: n,extrude,tie
    INTEGER, DIMENSION(n) :: isect3d,isect3d2,isect3d3,isect3d4
    REAL(pr), DIMENSION(3,n) :: xp
    REAL(pr), DIMENSION(3) :: vec1,vec2
    REAL(pr) :: rots,rotf
    INTEGER :: c,i,j,k,l

    P=r(69:72)

    IF (analyzing2) THEN
       PRINT *,'trimline 2278 ',P
    END IF

    ! Starting point of trimline between c=1 and c=2, c=2 and c=3, c=3 and c=4
    ! Ending point of trimline between c=4 and c=5, c=5 and c=6, c=6 and c=7
    c=0

    READ(r(69:72),*) i
    r294 = par_lines(table(i))%l

    DO l=1,2
       IF (c>0) THEN
          READ(r294(74:80),*) i
          r = par_lines(i+1)%l
          r294 = r
       END IF
       DO i=1,80
          IF (r(i:i)==',' .OR. r(i:i)==';') THEN
             c=c+1
             IF (c==1) THEN
                j=i
             ELSEIF (c==2) THEN
                k=i
                WRITE (trimline2(c-1)%l,FMT=101) r(j+1:k-1)
             ELSEIF (c==3) THEN
                j=k
                k=i
                WRITE (trimline2(c-1)%l,FMT=101) r(j+1:k-1)
             ELSEIF (c==4) THEN
                j=k
                k=i
                WRITE (trimline2(c-1)%l,FMT=101) r(j+1:k-1)
             ELSEIF (c==5) THEN
                j=k
                k=i
                IF (j<k) THEN
                   WRITE (trimline2(c-1)%l,FMT=101) r(j+1:k-1)
                ELSEIF (k<j) THEN
                   WRITE (trimline2(c-1)%l,FMT=101) r(1:k-1)
                END IF
             ELSEIF (c==6) THEN
                j=k
                k=i
                IF (j<k) THEN
                   WRITE (trimline2(c-1)%l,FMT=101) r(j+1:k-1)
                ELSEIF (k<j) THEN
                   WRITE (trimline2(c-1)%l,FMT=101) r(1:k-1)
                END IF
             ELSEIF (c==7) THEN
                j=k
                k=i
                IF (j<k) THEN
                   WRITE (trimline2(c-1)%l,FMT=101) r(j+1:k-1)
                ELSEIF (k<j) THEN
                   WRITE (trimline2(c-1)%l,FMT=101) r(1:k-1)
                END IF
             END IF
          END IF
       END DO
    END DO
    CALL pgram(P,xp,isect3d,isect3d2,isect3d3,isect3d4, &
    n,extrude,tie,rots,rotf,vec1,vec2)

101 FORMAT (A80)
 END SUBROUTINE trimline

 SUBROUTINE pgram(P,xp,isect3d,isect3d2,isect3d3,isect3d4,n,extrude,tie, &
 rots,rotf,vec1,vec2)
    USE precision
    IMPLICIT NONE
    CHARACTER :: P*4
    REAL(pr) :: box(2,3),boxstore(2,3),d0(3),xmax,ymax, &
    xmin,ymin,zmax,zmin,z,zstore,tol2,rots,rotf
    REAL(pr) :: mag,x0(3,1),a(2,2),b(2),s,trg(max_vector_length,2), &
    theta,dist(4),dist2(4)
    REAL(pr) :: pi
    REAL(pr) :: t,xdiff,ydiff,zdiff,vec1(3),vec2(3)
    INTEGER :: i,j,ios,k,extrude,er,count2
    INTEGER :: n,n1,tie
    REAL(pr), DIMENSION(3,n) :: xp
    INTEGER, DIMENSION(n) :: isect3d,isect3d2,isect3d3,isect3d4

    xmax=-1e12_pr
    ymax=-1e12_pr
    xmin=1e12_pr
    ymin=1e12_pr
    zmax=-1e12_pr
    zmin=1e12_pr
    extrude=0
    tol2=1e-9_pr

    IF (analyzing2) THEN
       PRINT *,'pgram 2373 ',P
    END IF

    DO i=1,2
       DO j=1,2
          box(i,j)=-1e12_pr
       END DO
    END DO
    DO i=1,2
       DO j=1,3
          READ (trimline2(j+3*(i-1))%l,FMT=101) box(i,j)
          IF (ABS(j-2)<=tol22) THEN
             IF (i>1) THEN
                READ (trimline2(j+3*(i-1)+1)%l,FMT=101) z
                IF (ABS(zstore-z)>tol22) THEN
                   extrude=1
                ELSE
                   extrude=0
                END IF
             ELSEIF (i==1) THEN
                READ (trimline2(j+3*(i-1)+1)%l,FMT=101) zstore
             END IF
          END IF
       END DO
    END DO
!     PRINT *,box(1,1),box(1,2),box(1,3)
!     PRINT *,box(2,1),box(2,2),box(2,3)
    box=TRANSPOSE(MATMUL(rotmat,TRANSPOSE(box)))
    DO i = 1,2
       IF (box(i,1)>xmax) THEN
          xmax=box(i,1)
          IF (xmaxo(1,objects)<xmax) THEN
             xmaxo(1,objects) = xmax
          END IF
       END IF
       IF (box(i,2)>ymax) THEN
          ymax=box(i,2)
          IF (xmaxo(2,objects)<ymax) THEN
             xmaxo(2,objects) = ymax
          END IF
       END IF
       IF (box(i,3)>zmax) THEN
          zmax=box(i,3)
          IF (xmaxo(3,objects)<zmax) THEN
             xmaxo(3,objects) = zmax
          END IF
       END IF
       IF (box(i,1)<xmin) THEN
          xmin=box(i,1)
          IF (xmino(1,objects)>xmin) THEN
             xmino(1,objects) = xmin
          END IF
       END IF
       IF (box(i,2)<ymin) THEN
          ymin=box(i,2)
          IF (xmino(2,objects)>ymin) THEN
             xmino(2,objects) = ymin
          END IF
       END IF
       IF (box(i,3)<zmin) THEN
          zmin=box(i,3)
          IF (xmino(3,objects)>zmin) THEN
             xmino(3,objects) = zmin
          END IF
       END IF
    END DO
    IF (linerot==1) THEN
       axisrot=box
!        PRINT *,'linerot ','5174'
!        PRINT *,axisrot(1,1),axisrot(1,2),axisrot(1,3)
!        PRINT *,axisrot(2,1),axisrot(2,2),axisrot(2,3)
       wline(1)=box(1,1)-box(2,1)
       wline(2)=box(1,2)-box(2,2)
       wline(3)=box(1,3)-box(2,3)
       mag=SQRT(wline(1)**2+wline(2)**2+wline(3)**2)
       IF (ABS(mag)<=tol22 .AND. analyzing) &
       PRINT *,'warning 4352 divide by zero'
       wline=wline/mag
       Srot(1,1)=0; Srot(1,2)=-wline(3); Srot(1,3)=wline(2)
       Srot(2,1)=wline(3); Srot(2,2)=0; Srot(2,3)=-wline(1)
       Srot(3,1)=-wline(2); Srot(3,2)=wline(1); Srot(3,3)=0
!        PRINT *,Srot(1,:)
!        PRINT *,Srot(2,:)
!        PRINT *,Srot(3,:)
    END IF

    WRITE (linedata(linedatapoint)%l,FMT='(E19.12,1x,E19.12)') box(1,1), &
    box(1,2)
    WRITE (linedata(linedatapoint+1)%l,FMT='(E19.12,1x,E19.12)') box(2,1), &
    box(2,2)
    linedatapoint = linedatapoint+2

!     OPEN (UNIT=25,FILE='temp'//slash//'Linedata.txt',IOSTAT=ios)
!     DO
!        READ (UNIT=25,FMT=101,IOSTAT=ios)
!        IF (ios/=0) THEN
!           EXIT
!        END IF
!     END DO

!     IF (geom==1) THEN
!     WRITE (UNIT=25,FMT='(E18.11,1x,E18.11,1x,E18.11)') box(1,:)
!     WRITE (UNIT=25,FMT='(E18.11,1x,E18.11,1x,E18.11)') box(2,:)
!     CLOSE (UNIT=25)
!              IF (xmaxo(1,objects) < box(1,1)+i*(box(2,1)-box(1,1))/max_vector_length) THEN
!                 xmaxo(1,objects) = box(1,1)+i*(box(2,1)-box(1,1))/max_vector_length
!              END IF
!              IF (box(1,1)+i*(box(2,1)-box(1,1))/max_vector_length < xmino(1,objects)) THEN
!                 xmino(1,objects) = box(1,1)+i*(box(2,1)-box(1,1))/max_vector_length
!              END IF
!              IF (xmaxo(2,objects) < a*(box(1,1)+i*(box(2,1)-box(1,1))/max_vector_length)+b) THEN
!                 xmaxo(2,objects) = a*(box(1,1)+i*(box(2,1)-box(1,1))/max_vector_length)+b
!              END IF
!              IF (a*(box(1,1)+i*(box(2,1)-box(1,1))/max_vector_length)+b < xmino(2,objects)) THEN
!                 xmino(2,objects) = a*(box(1,1)+i*(box(2,1)-box(1,1))/max_vector_length)+b
!              END IF
!           ELSEIF (ABS(box(1,1)-box(2,1))<tol3 .AND. ABS(box(1,2)-box(2,2))>tol3) THEN
!              WRITE (UNIT=25,FMT=102) box(1,1),box(1,2)+i*(box(2,2)-box(1,2))/max_vector_length
!              IF (xmaxo(1,objects) < box(1,1)) THEN
!                 xmaxo(1,objects) = box(1,1)
!              END IF
!              IF (box(1,1) < xmino(1,objects)) THEN
!                 xmino(1,objects) = box(1,1)
!              END IF
!              IF (xmaxo(2,objects) < box(1,2)+i*(box(2,2)-box(1,2))/max_vector_length) THEN
!                 xmaxo(2,objects) = box(1,2)+i*(box(2,2)-box(1,2))/max_vector_length
!              END IF
!              IF (box(1,2)+i*(box(2,2)-box(1,2))/max_vector_length < xmino(2,objects)) THEN
!                 xmino(2,objects) = box(1,2)+i*(box(2,2)-box(1,2))/max_vector_length
!              END IF
!           END IF
!        END DO
!     END IF
!     CLOSE (UNIT=25)

     IF(rotation==0) THEN
        d0(1)=1
        d0(2)=0
        d0(3)=0
     END IF
     boxstore=box
     IF (rotation==1 .AND. linerot==0) THEN
        nrotlines = nrotlines + 1
        OPEN (UNIT=32,FILE='temp'//slash//'linerot.txt',IOSTAT=ios)
        DO
           READ (UNIT=32,FMT='(A80)',IOSTAT=ios)
           IF (ios/=0) EXIT
        END DO
        WRITE (UNIT=32,FMT='(E16.9,1x,E16.9,1x,E16.9)') axisrot(1,:)
        WRITE (UNIT=32,FMT='(E16.9,1x,E16.9,1x,E16.9)') axisrot(2,:)
        WRITE (UNIT=32,FMT='(E16.9,1x,E16.9,1x,E16.9)') box(1,:)
        WRITE (UNIT=32,FMT='(E16.9,1x,E16.9,1x,E16.9)') box(2,:)
        CLOSE (UNIT=32)
        OPEN (UNIT=32,FILE='temp'//slash//'rotmat.txt',IOSTAT=ios)
        DO
           READ (UNIT=32,FMT='(A80)',IOSTAT=ios)
           IF (ios/=0) EXIT
        END DO
        WRITE (UNIT=32,FMT='(E16.9,1x,E16.9,1x,E16.9)') Srot(1,:)
        WRITE (UNIT=32,FMT='(E16.9,1x,E16.9,1x,E16.9)') Srot(2,:)
        WRITE (UNIT=32,FMT='(E16.9,1x,E16.9,1x,E16.9)') Srot(3,:)
        CLOSE (UNIT=32)
        nt = nt + 1
        trotmax(nt) = ((box(2,1)-axisrot(1,1))*(axisrot(2,1)-axisrot(1,1))+ &
        (box(2,2)-axisrot(1,2))*(axisrot(2,2)-axisrot(1,2))+ &
        (box(2,3)-axisrot(1,3))*(axisrot(2,3)-axisrot(1,3)))/ &
        ((axisrot(2,1)-axisrot(1,1))**2+(axisrot(2,2)-axisrot(1,2))**2+ &
        (axisrot(2,3)-axisrot(1,3))**2)
        trotmin(nt) = ((box(1,1)-axisrot(1,1))*(axisrot(2,1)-axisrot(1,1))+ &
        (box(1,2)-axisrot(1,2))*(axisrot(2,2)-axisrot(1,2))+ &
        (box(1,3)-axisrot(1,3))*(axisrot(2,3)-axisrot(1,3)))/ &
        ((axisrot(2,1)-axisrot(1,1))**2+(axisrot(2,2)-axisrot(1,2))**2+ &
        (axisrot(2,3)-axisrot(1,3))**2)
        dist(1)=(box(1,1)-axisrot(1,1)-trotmin(nt)*(axisrot(2,1)- &
        axisrot(1,1)))**2
        dist(2)=(box(1,2)-axisrot(1,2)-trotmin(nt)*(axisrot(2,2)- &
        axisrot(1,2)))**2
        dist(3)=(box(1,3)-axisrot(1,3)-trotmin(nt)*(axisrot(2,3)- &
        axisrot(1,3)))**2
        dist(4)=dist(1)+dist(2)+dist(3)
     END IF
     DO k=1,n
        IF (rotation==1 .AND. linerot==0 .AND. tie==0 .OR. &
        rotation==1 .AND. linerot==0 .AND. tie==k) THEN
           box=boxstore
           IF (ABS(((axisrot(2,1)-axisrot(1,1))**2+(axisrot(2,2)- &
           axisrot(1,2))**2+(axisrot(2,3)-axisrot(1,3))**2))<=tol22 &
           .AND. analyzing) &
           PRINT *,'warning 4426 divide by zero'
           t = ((xp(1,k)-axisrot(1,1))*(axisrot(2,1)-axisrot(1,1))+ &
           (xp(2,k)-axisrot(1,2))*(axisrot(2,2)-axisrot(1,2))+ &
           (xp(3,k)-axisrot(1,3))*(axisrot(2,3)-axisrot(1,3)))/ &
           ((axisrot(2,1)-axisrot(1,1))**2+(axisrot(2,2)-axisrot(1,2))** &
           2+(axisrot(2,3)-axisrot(1,3))**2)

           IF (ABS(wline(1))<tol22) THEN
              wline(1)=tol22
           END IF
           IF (ABS(wline(2))<tol22) THEN
              wline(2)=tol22
           END IF
           IF (ABS(wline(3))<tol22) THEN
              wline(3)=tol22
           END IF

           IF (ABS(((box(2,1)-box(1,1))*(axisrot(2,1)-axisrot(1,1))+(box(2,2)- &
           box(1,2))*(axisrot(2,2)-axisrot(1,2))+(box(2,3)-box(1,3))* &
           (axisrot(2,3)-axisrot(1,3))))<=tol22 .AND. analyzing) &
           PRINT *,'warning 4434 divide by zero'
           s = ((axisrot(2,1)-axisrot(1,1))*(axisrot(1,1)+t*(axisrot(2,1)- &
           axisrot(1,1))-box(1,1))+(axisrot(2,2)-axisrot(1,2))*(axisrot(1,2)+ &
           t*(axisrot(2,2)-axisrot(1,2))-box(1,2))+(axisrot(2,3)- &
           axisrot(1,3))*(axisrot(1,3)+t*(axisrot(2,3)-axisrot(1,3))- &
           box(1,3)))/((box(2,1)-box(1,1))*(axisrot(2,1)-axisrot(1,1))+ &
           (box(2,2)-box(1,2))*(axisrot(2,2)-axisrot(1,2))+ &
           (box(2,3)-box(1,3))*(axisrot(2,3)-axisrot(1,3)))
           dist(1)=box(1,1)+s*(box(2,1)-box(1,1))-(axisrot(1,1)+t* &
           (axisrot(2,1)-axisrot(1,1)))
           dist(2)=box(1,2)+s*(box(2,2)-box(1,2))-(axisrot(1,2)+t* &
           (axisrot(2,2)-axisrot(1,2)))
           dist(3)=box(1,3)+s*(box(2,3)-box(1,3))-(axisrot(1,3)+t* &
           (axisrot(2,3)-axisrot(1,3)))
           dist(4)=SQRT(dist(1)**2+dist(2)**2+dist(3)**2)
           dist2(1)=xp(1,k)-(axisrot(1,1)+t*(axisrot(2,1)-axisrot(1,1)))
           dist2(2)=xp(2,k)-(axisrot(1,2)+t*(axisrot(2,2)-axisrot(1,2)))
           dist2(3)=xp(3,k)-(axisrot(1,3)+t*(axisrot(2,3)-axisrot(1,3)))
           dist2(4)=SQRT(dist2(1)**2+dist2(2)**2+dist2(3)**2)
!            IF (ABS(dist(4)-dist2(4))<0.01) &
!            PRINT *,'x,y,z,dist(4),dist2(4) = ',xp(1,k),xp(2,k),xp(3,k),dist(4)+tol3, &
!            dist2(4),' 6043'
           IF (s<=1 .AND. s>=0 .AND. dist2(4)<dist(4)) THEN
              mag=dist(4)
              IF (ABS(mag)<=tol22 .AND. analyzing) &
              PRINT *,'warning 4449 divide by zero'
              x0(:,1)=dist2(4)*(box(1,:)+s*(box(2,:)-box(1,:))- &
              (axisrot(1,:)+t*(axisrot(2,:)-axisrot(1,:))))/mag
              IF (ABS(x0(1,1)-xp(1,k)+axisrot(1,1)+t*(axisrot(2,1)- &
              axisrot(1,1)))<=tol22 .AND. ABS(x0(2,1)-xp(2,k)+axisrot(1,2)+ &
              t*(axisrot(2,2)-axisrot(1,2)))>tol22 .AND. ABS(x0(3,1)- &
              xp(3,k)+axisrot(1,3)+t*(axisrot(2,3)-axisrot(1,3)))>tol22) &
              THEN
                 b(1)=xp(2,k)-(axisrot(1,2)+t*(axisrot(2,2)- &
                 axisrot(1,2)))-x0(2,1)-wline(1)*wline(2)*x0(1,1)+(wline(3)** &
                 2+wline(1)**2)*x0(2,1)-wline(3)*wline(2)*x0(3,1)
                 b(2)=xp(3,k)-(axisrot(1,3)+t*(axisrot(2,3)- &
                 axisrot(1,3)))-x0(3,1)-wline(1)*wline(3)*x0(1,1)-wline(3)* &
                 wline(2)*x0(2,1)+(wline(2)**2+wline(1)**2)*x0(3,1)
                 a(1,1)=-wline(1)*wline(2)*x0(1,1)+(wline(3)**2+wline(1)**2)* &
                 x0(2,1)-wline(3)*wline(2)*x0(3,1)
                 a(1,2)=wline(3)*x0(1,1)-wline(1)*x0(3,1)
                 a(2,1)=-wline(1)*wline(3)*x0(1,1)-wline(3)*wline(2)*x0(2,1)+ &
                 (wline(2)**2+wline(1)**2)*x0(3,1)
                 a(2,2)=-wline(2)*x0(1,1)+wline(1)*x0(2,1)
              END IF
              IF (ABS(x0(2,1)-xp(2,k)+(axisrot(1,2)+t*(axisrot(2,2)- &
              axisrot(1,2))))<=tol22 .AND. ABS(x0(1,1)-xp(1,k)+(axisrot(1,1)+ &
              t*(axisrot(2,1)-axisrot(1,1))))>tol22 &
              .AND. ABS(x0(3,1)-xp(3,k)+(axisrot(1,3)+t*(axisrot(2,3)- &
              axisrot(1,3))))>tol22) THEN
                 b(1)=xp(1,k)-(axisrot(1,1)+t*(axisrot(2,1)- &
                 axisrot(1,1)))-x0(1,1)+(wline(3)**2+wline(2)**2)*x0(1,1)- &
                 wline(1)*wline(2)*x0(2,1)-wline(1)*wline(3)*x0(3,1)
                 b(2)=xp(3,k)-(axisrot(1,3)+t*(axisrot(2,3)- &
                 axisrot(1,3)))-x0(3,1)-wline(1)*wline(3)*x0(1,1)-wline(3)* &
                 wline(2)*x0(2,1)+(wline(2)**2+wline(1)**2)*x0(3,1)
                 a(1,1)=(wline(3)**2+wline(2)**2)*x0(1,1)-wline(1)*wline(2)* &
                 x0(2,1)-wline(1)*wline(3)*x0(3,1)
                 a(1,2)=-wline(3)*x0(2,1)+wline(2)*x0(3,1)
                 a(2,1)=-wline(1)*wline(3)*x0(1,1)-wline(3)*wline(2)*x0(2,1)+ &
                 (wline(2)**2+wline(1)**2)*x0(3,1)
                 a(2,2)=-wline(2)*x0(1,1)+wline(1)*x0(2,1)
              END IF
              IF (ABS(x0(3,1)-xp(3,k)+(axisrot(1,3)+t*(axisrot(2,3)- &
              axisrot(1,3))))<=tol22 .AND. ABS(x0(1,1)-xp(1,k)+(axisrot(1,1)+ &
              t*(axisrot(2,1)-axisrot(1,1))))>tol22 &
              .AND. ABS(x0(2,1)-xp(2,k)+(axisrot(1,2)+t*(axisrot(2,2)- &
              axisrot(1,2))))>tol22) THEN
                 b(1)=xp(1,k)-(axisrot(1,1)+t*(axisrot(2,1)-axisrot(1,1)))- &
                 x0(1,1)+(wline(3)**2+wline(2)**2)*x0(1,1)- &
                 wline(1)*wline(2)*x0(2,1)-wline(1)*wline(3)*x0(3,1)
                 b(2)=xp(2,k)-(axisrot(1,2)+t*(axisrot(2,2)-axisrot(1,2)))- &
                 x0(2,1)-wline(1)*wline(2)*x0(1,1)+(wline(3)**2+ &
                 wline(1)**2)*x0(2,1)-wline(3)*wline(2)*x0(3,1)
                 a(1,1)=(wline(3)**2+wline(2)**2)*x0(1,1)-wline(1)*wline(2)* &
                 x0(2,1)-wline(1)*wline(3)*x0(3,1)
                 a(1,2)=-wline(3)*x0(2,1)+wline(2)*x0(3,1)
                 a(2,1)=-wline(1)*wline(2)*x0(1,1)+(wline(3)**2+wline(1)**2)* &
                 x0(2,1)-wline(3)*wline(2)*x0(3,1)
                 a(2,2)=wline(3)*x0(1,1)-wline(1)*x0(3,1)
              END IF
              IF (ABS(x0(3,1)-xp(3,k)+(axisrot(1,3)+t*(axisrot(2,3)- &
              axisrot(1,3))))>tol22 .AND. ABS(x0(1,1)-xp(1,k)+(axisrot(1,1)+ &
              t*(axisrot(2,1)-axisrot(1,1))))<=tol22 &
              .AND. ABS(x0(2,1)-xp(2,k)+(axisrot(1,2)+t*(axisrot(2,2)- &
              axisrot(1,2))))<=tol22) THEN
                 b(1)=xp(2,k)-(axisrot(1,2)+t*(axisrot(2,2)- &
                 axisrot(1,2)))-x0(2,1)-wline(1)*wline(2)*x0(1,1)+(wline(3)** &
                 2+wline(1)**2)*x0(2,1)-wline(3)*wline(2)*x0(3,1)
                 b(2)=xp(3,k)-(axisrot(1,3)+t*(axisrot(2,3)- &
                 axisrot(1,3)))-x0(3,1)-wline(1)*wline(3)*x0(1,1)-wline(3)* &
                 wline(2)*x0(2,1)+(wline(2)**2+wline(1)**2)*x0(3,1)
                 a(1,1)=-wline(1)*wline(2)*x0(1,1)+(wline(3)**2+wline(1)**2)* &
                 x0(2,1)-wline(3)*wline(2)*x0(3,1)
                 a(1,2)=wline(3)*x0(1,1)-wline(1)*x0(3,1)
                 a(2,1)=-wline(1)*wline(3)*x0(1,1)-wline(3)*wline(2)*x0(2,1)+ &
                 (wline(2)**2+wline(1)**2)*x0(3,1)
                 a(2,2)=-wline(2)*x0(1,1)+wline(1)*x0(2,1)
              END IF
              IF (ABS(x0(2,1)-xp(2,k)+(axisrot(1,2)+t*(axisrot(2,2)- &
              axisrot(1,2))))>tol22 .AND. ABS(x0(1,1)-xp(1,k)+(axisrot(1,1)+ &
              t*(axisrot(2,1)-axisrot(1,1))))<=tol22 &
              .AND. ABS(x0(3,1)-xp(3,k)+(axisrot(1,3)+t*(axisrot(2,3)- &
              axisrot(1,3))))<=tol22) THEN
                 b(1)=xp(2,k)-(axisrot(1,2)+t*(axisrot(2,2)- &
                 axisrot(1,2)))-x0(2,1)-wline(1)*wline(2)*x0(1,1)+(wline(3)** &
                 2+wline(1)**2)*x0(2,1)-wline(3)*wline(2)*x0(3,1)
                 b(2)=xp(3,k)-(axisrot(1,3)+t*(axisrot(2,3)- &
                 axisrot(1,3)))-x0(3,1)-wline(1)*wline(3)*x0(1,1)-wline(3)* &
                 wline(2)*x0(2,1)+(wline(2)**2+wline(1)**2)*x0(3,1)
                 a(1,1)=-wline(1)*wline(2)*x0(1,1)+(wline(3)**2+wline(1)**2)* &
                 x0(2,1)-wline(3)*wline(2)*x0(3,1)
                 a(1,2)=wline(3)*x0(1,1)-wline(1)*x0(3,1)
                 a(2,1)=-wline(1)*wline(3)*x0(1,1)-wline(3)*wline(2)*x0(2,1)+ &
                 (wline(2)**2+wline(1)**2)*x0(3,1)
                 a(2,2)=-wline(2)*x0(1,1)+wline(1)*x0(2,1)
              END IF
              IF (ABS(x0(1,1)-xp(1,k)+(axisrot(1,1)+t*(axisrot(2,1)- &
              axisrot(1,1))))>tol22 .AND. ABS(x0(2,1)-xp(2,k)+(axisrot(1,2)+ &
              t*(axisrot(2,2)-axisrot(1,2))))<=tol22 &
              .AND. ABS(x0(3,1)-xp(3,k)+(axisrot(1,3)+t*(axisrot(2,3)- &
              axisrot(1,3))))<=tol22) THEN
                 b(1)=xp(1,k)-(axisrot(1,1)+t*(axisrot(2,1)- &
                 axisrot(1,1)))-x0(1,1)+(wline(3)**2+wline(2)**2)*x0(1,1)- &
                 wline(1)*wline(2)*x0(2,1)-wline(1)*wline(3)*x0(3,1)
                 b(2)=xp(2,k)-(axisrot(1,2)+t*(axisrot(2,2)- &
                 axisrot(1,2)))-x0(2,1)-wline(1)*wline(2)*x0(1,1)+(wline(3)** &
                 2+wline(1)**2)*x0(2,1)-wline(3)*wline(2)*x0(3,1)
                 a(1,1)=(wline(3)**2+wline(2)**2)*x0(1,1)-wline(1)*wline(2)* &
                 x0(2,1)-wline(1)*wline(3)*x0(3,1)
                 a(1,2)=-wline(3)*x0(2,1)+wline(2)*x0(3,1)
                 a(2,1)=-wline(1)*wline(2)*x0(1,1)+(wline(3)**2+wline(1)**2)* &
                 x0(2,1)-wline(3)*wline(2)*x0(3,1)
                 a(2,2)=wline(3)*x0(1,1)-wline(1)*x0(3,1)
              END IF
              IF (ABS(x0(1,1)-xp(1,k)+(axisrot(1,1)+t*(axisrot(2,1)- &
              axisrot(1,1))))>tol22 .AND. ABS(x0(2,1)-xp(2,k)+(axisrot(1,2)+ &
              t*(axisrot(2,2)-axisrot(1,2))))>tol22 &
              .AND. ABS(x0(3,1)-xp(3,k)+(axisrot(1,3)+t*(axisrot(2,3)- &
              axisrot(1,3))))>tol22) THEN
                 b(1)=xp(1,k)-(axisrot(1,1)+t*(axisrot(2,1)- &
                 axisrot(1,1)))-x0(1,1)+(wline(3)**2+wline(2)**2)*x0(1,1)- &
                 wline(1)*wline(2)*x0(2,1)-wline(1)*wline(3)*x0(3,1)
                 b(2)=xp(2,k)-(axisrot(1,2)+t*(axisrot(2,2)- &
                 axisrot(1,2)))-x0(2,1)-wline(1)*wline(2)*x0(1,1)+(wline(3)** &
                 2+wline(1)**2)*x0(2,1)-wline(3)*wline(2)*x0(3,1)
                 a(1,1)=(wline(3)**2+wline(2)**2)*x0(1,1)-wline(1)*wline(2)* &
                 x0(2,1)-wline(1)*wline(3)*x0(3,1)
                 a(1,2)=-wline(3)*x0(2,1)+wline(2)*x0(3,1)
                 a(2,1)=-wline(1)*wline(2)*x0(1,1)+(wline(3)**2+wline(1)**2)* &
                 x0(2,1)-wline(3)*wline(2)*x0(3,1)
                 a(2,2)=wline(3)*x0(1,1)-wline(1)*x0(3,1)
              END IF
              IF (a(1,1)*a(2,2)-a(1,2)*a(2,1)<tol2) THEN
                 IF (ABS(x0(1,1)-xp(1,k)+(axisrot(1,1)+t*(axisrot(2,1)- &
                 axisrot(1,1))))>tol22 .AND. ABS(x0(2,1)-xp(2,k)+ &
                 (axisrot(1,2)+t*(axisrot(2,2)-axisrot(1,2))))>tol22 &
                 .AND. ABS(x0(3,1)-xp(3,k)+(axisrot(1,3)+t*(axisrot(2,3)- &
                 axisrot(1,3))))>tol22) THEN
                    b(1)=xp(2,k)-(axisrot(1,2)+t*(axisrot(2,2)- &
                    axisrot(1,2)))-x0(2,1)-wline(1)*wline(2)*x0(1,1)+ &
                    (wline(3)**2+wline(1)**2)*x0(2,1)-wline(3)*wline(2)*x0(3,1)
                    b(2)=xp(3,k)-(axisrot(1,3)+t*(axisrot(2,3)- &
                    axisrot(1,3)))-x0(3,1)-wline(1)*wline(3)*x0(1,1)- &
                    wline(3)*wline(2)*x0(2,1)+(wline(2)**2+wline(1)**2)*x0(3,1)
                    a(1,1)=-wline(1)*wline(2)*x0(1,1)+(wline(3)**2+ &
                    wline(1)**2)*x0(2,1)-wline(3)*wline(2)*x0(3,1)
                    a(1,2)=wline(3)*x0(1,1)-wline(1)*x0(3,1)
                    a(2,1)=-wline(1)*wline(3)*x0(1,1)-wline(3)*wline(2)* &
                    x0(2,1)+(wline(2)**2+wline(1)**2)*x0(3,1)
                    a(2,2)=-wline(2)*x0(1,1)+wline(1)*x0(2,1)
                 END IF
              END IF
              IF (a(1,1)*a(2,2)-a(1,2)*a(2,1)<tol2) THEN
                 IF (ABS(x0(1,1)-xp(1,k)+(axisrot(1,1)+t*(axisrot(2,1)- &
                 axisrot(1,1))))>tol22 .AND. ABS(x0(2,1)-xp(2,k)+ &
                 (axisrot(1,2)+t*(axisrot(2,2)-axisrot(1,2))))>tol22 &
                 .AND. ABS(x0(3,1)-xp(3,k)+(axisrot(1,3)+t*(axisrot(2,3)- &
                 axisrot(1,3))))>tol22) THEN
                    b(1)=xp(1,k)-(axisrot(1,1)+t*(axisrot(2,1)- &
                    axisrot(1,1)))-x0(1,1)+(wline(3)**2+wline(2)**2)*x0(1,1)- &
                    wline(1)*wline(2)*x0(2,1)-wline(1)*wline(3)*x0(3,1)
                    b(2)=xp(3,k)-(axisrot(1,3)+t*(axisrot(2,3)-axisrot(1,3)))- &
                    x0(3,1)-wline(1)*wline(3)*x0(1,1)-wline(3)* &
                    wline(2)*x0(2,1)+(wline(2)**2+wline(1)**2)*x0(3,1)
                    a(1,1)=(wline(3)**2+wline(2)**2)*x0(1,1)-wline(1)*wline(2)* &
                    x0(2,1)-wline(1)*wline(3)*x0(3,1)
                    a(1,2)=-wline(3)*x0(2,1)+wline(2)*x0(3,1)
                    a(2,1)=-wline(1)*wline(3)*x0(1,1)-wline(3)*wline(2)* &
                    x0(2,1)+(wline(2)**2+wline(1)**2)*x0(3,1)
                    a(2,2)=-wline(2)*x0(1,1)+wline(1)*x0(2,1)
                 END IF
              END IF
              n1 = SIZE(b)
              er = 0
              count2 = 1
              IF (ABS(x0(1,1)-xp(1,k))<=tol22 .AND. ABS(x0(2,1)-xp(2,k))<=tol22 &
              .AND. ABS(x0(3,1)-xp(3,k))<=tol22) THEN
                 theta = 0.0_pr
              ELSE
!                  PRINT *,'theta check ','5511'
!                  PRINT *,'diff = ',ABS(x0(1,1)-xp(1,k)),ABS(x0(2,1)-xp(2,k)),ABS(x0(3,1)-xp(3,k))
!                  PRINT *,'x0 = ',x0
!                  PRINT *,'wline = ',wline
!                  PRINT *,'a = ',a(1,1),a(1,2),a(2,1),a(2,2)
!                  PRINT *,'b = ',b(1),b(2)
                 CALL gausselim(a, b, n1, trg, tol2, er,count2)
                 theta = ATAN2(trg(1,2),trg(1,1))
                 IF (theta<0) THEN
                    theta = theta + 2*ACOS(-1.0_pr)
                 END IF
!                  PRINT *,'theta,x,y,z = ',theta,xp(1,k),xp(2,k),xp(3,k)
              END IF
              d0(1)=xp(1,k)-axisrot(1,1)-t*(axisrot(2,1)-axisrot(1,1))
              d0(2)=xp(2,k)-axisrot(1,2)-t*(axisrot(2,2)-axisrot(1,2))
              d0(3)=xp(3,k)-axisrot(1,3)-t*(axisrot(2,3)-axisrot(1,3))
              mag = SQRT(d0(1)**2+d0(2)**2+d0(3)**2)
              pi = ACOS(-1.0_pr)
              IF (s<=1 &
                 .AND. 0<=s .AND. theta<=rotf .AND. rots<=theta) THEN
                 isect3d(k)=isect3d(k)+1
              END IF
              IF (s<=1 &
                 .AND. 0<=s .AND. 3*pi-theta<rotf .AND. rots<=3*pi-theta) THEN
                 isect3d2(k)=isect3d2(k)+1
              END IF
              IF (s<=1 &
                 .AND. 0<=s .AND. pi-theta<=rotf .AND. rots<=pi-theta) THEN
                 isect3d2(k)=isect3d2(k)+1
              END IF
           END IF
           box = boxstore
           xdiff=ABS(box(2,1)-box(1,1))
           ydiff=ABS(box(2,2)-box(1,2))
           zdiff=ABS(box(2,3)-box(1,3))
           dist(1)=box(1,1)+s*(box(2,1)-box(1,1))-(axisrot(1,1)+t* &
           (axisrot(2,1)-axisrot(1,1)))
           dist(2)=box(1,2)+s*(box(2,2)-box(1,2))-(axisrot(1,2)+t* &
           (axisrot(2,2)-axisrot(1,2)))
           dist(3)=box(1,3)+s*(box(2,3)-box(1,3))-(axisrot(1,3)+t* &
           (axisrot(2,3)-axisrot(1,3)))
           dist(4)=SQRT(dist(1)**2+dist(2)**2+dist(3)**2)
           dist2(1)=xp(1,k)-(axisrot(1,1)+t*(axisrot(2,1)-axisrot(1,1)))
           dist2(2)=xp(2,k)-(axisrot(1,2)+t*(axisrot(2,2)-axisrot(1,2)))
           dist2(3)=xp(3,k)-(axisrot(1,3)+t*(axisrot(2,3)-axisrot(1,3)))
           dist2(4)=SQRT(dist2(1)**2+dist2(2)**2+dist2(3)**2)
           x0(:,1)=dist2(4)*(box(1,:)+s*(box(2,:)-box(1,:))- &
           (axisrot(1,:)+t*(axisrot(2,:)-axisrot(1,:))))/dist(4)
!            PRINT *,x0(1,1),x0(2,1),x0(3,1),' 5710'
           IF (tie > 0 .AND. analyzing) PRINT *,'trimline 5551 ',P,xdiff, &
           ydiff,zdiff
           IF (xdiff<=ydiff .AND. xdiff<=zdiff) THEN
                 s = 2
                 t = 0
                 IF (ABS(-box(1, 3) * wline(2) + box(2, 3) * wline(2) + &
                 (box(1, 2) - box(2, 2)) * wline(3)) > tol22 &
                 .AND. ABS(-box(1, 3) * wline(2) + box(2, 3) * wline(2) + &
                 (box(1, 2) - box(2, 2)) * wline(3)) > tol22) THEN
                    s=(x0(3,1) * wline(2) - box(1, 3) * wline(2) + (-x0(2,1) + &
                    box(1, 2)) * wline(3))/(-box(1, 3) * wline(2) + &
                    box(2, 3) * wline(2) + (box(1, 2) - box(2, 2)) * wline(3))
                    t = (-box(1, 3) * box(2, 2) + x0(3,1) * (-box(1, 2) + &
                    box(2, 2)) + x0(2,1) * (box(1, 3) - box(2, 3)) + &
                    box(1, 2) * box(2, 3))/(-box(1, 3) * wline(2) + &
                    box(2, 3) * wline(2) + (box(1, 2) - box(2, 2)) * wline(3))
                 END IF
                 IF (t>=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .AND. theta<rotf .AND. rots<theta &
                 .OR. t>=0 .AND. s>=0 .AND. s<=1 .AND. tie==k .AND. &
                 theta<rotf .AND. rots<theta) THEN
                    isect3d3(k) = isect3d3(k) + 1
                 END IF
                 IF (t<=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .AND. theta<rotf .AND. rots<theta &
                 .OR. t<=0 .AND. s>=0 .AND. s<=1 .AND. tie==k .AND. &
                 theta<rotf .AND. rots<theta) THEN
                    isect3d4(k) = isect3d4(k) + 1
                 END IF
                 IF (tie >= 0 .AND. tie == n+1) THEN
                    PRINT *,'no x wline'
                    PRINT *,s,t,isect3d3(k),isect3d4(k)
                    PRINT *,xp(1,k),xp(2,k),xp(3,k),k
                    PRINT *,box(1,1),box(1,2),box(1,3)
                    PRINT *,box(2,1),box(2,2),box(2,3)
                    PRINT *,wline
                    PRINT *,vec2
                    PRINT *,DOT_PRODUCT(wline,box(2,:)-box(1,:))
                    PRINT *,DOT_PRODUCT(vec2,box(2,:)-box(1,:))
                 END IF
           END IF
           IF (ydiff<xdiff .AND. ydiff<=zdiff) THEN
                 s = 2
                 t = 0
                 IF (ABS(-box(1, 3) * wline(1) + box(2, 3) * wline(1) + &
                 (box(1, 1) - box(2, 1)) * wline(3)) > tol22 &
                 .AND. ABS(-box(1, 3) * wline(1) + box(2, 3) * wline(1) + &
                 (box(1, 1) - box(2, 1)) * wline(3)) > tol22) THEN
                    s=(x0(3,1) * wline(1) - box(1, 3) * wline(1) + (-x0(1,1) + &
                    box(1, 1)) * wline(3))/(-box(1, 3) * wline(1) + &
                    box(2, 3) * wline(1) + (box(1, 1) - box(2, 1)) * wline(3))
                    t = (-box(1, 3) * box(2, 1) + x0(3,1) * (-box(1, 1) + &
                    box(2, 1)) + x0(1,1) * (box(1, 3) - box(2, 3)) + &
                    box(1, 1) * box(2, 3))/(-box(1, 3) * wline(1) + &
                    box(2, 3) * wline(1) + (box(1, 1) - box(2, 1)) * wline(3))
                 END IF
                 IF (t>=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .AND. theta<rotf .AND. rots<theta &
                 .OR. t>=0 .AND. s>=0 .AND. s<=1 .AND. tie==k .AND. &
                 theta<rotf .AND. rots<theta) THEN
                    isect3d3(k) = isect3d3(k) + 1
                 END IF
                 IF (t<=0 .AND. &
                 s>=0 .AND. s<=1 .AND. tie==0 .OR. t<=0 .AND. s>=0 .AND. &
                 s<=1 .AND. tie==k .AND. theta<rotf .AND. rots<theta) THEN
                    isect3d4(k) = isect3d4(k) + 1
                 END IF
                 IF (tie >= 0 .AND. tie == n+1) THEN
                    PRINT *,'no y wline'
                    PRINT *,s,t,isect3d(k),isect3d2(k)
                    PRINT *,xp(1,k),xp(2,k),xp(3,k),k
                    PRINT *,box(1,1),box(1,2),box(1,3)
                    PRINT *,box(2,1),box(2,2),box(2,3)
                    PRINT *,wline
                    PRINT *,vec2
                    PRINT *,DOT_PRODUCT(wline,box(2,:)-box(1,:))
                    PRINT *,DOT_PRODUCT(vec2,box(2,:)-box(1,:))
                 END IF
           END IF
           IF (zdiff<xdiff .AND. zdiff<ydiff) THEN

                 s = 2
                 t = 0
                 IF (ABS(-box(1, 1) * wline(2) + box(2, 1) * wline(2) + &
                 (box(1, 2) - box(2, 2)) * wline(1)) > tol22 &
                 .AND. ABS(-box(1, 1) * wline(2) + box(2, 1) * wline(2) + &
                 (box(1, 2) - box(2, 2)) * wline(1)) > tol22) THEN
                    s=(x0(1,1) * wline(2) - box(1, 1) * wline(2) + (-x0(2,1) + &
                    box(1, 2)) * wline(1))/(-box(1, 1) * wline(2) + &
                    box(2, 1) * wline(2) + (box(1, 2) - box(2, 2)) * wline(1))
                    t = (-box(1, 1) * box(2, 2) + x0(1,1) * (-box(1, 2) + &
                    box(2, 2)) + x0(2,1) * (box(1, 1) - box(2, 1)) + &
                    box(1, 2) * box(2, 1))/(-box(1, 1) * wline(2) + &
                    box(2, 1) * wline(2) + (box(1, 2) - box(2, 2)) * wline(1))
                 END IF
                 IF (t>=0 .AND. &
                 s>=0 .AND. s<=1 .AND. tie==0 .AND. theta<rotf .AND. &
                 rots<theta .OR. t>=0 .AND. s>=0 .AND. s<=1 .AND. tie==k .AND. &
                 theta<rotf .AND. rots<theta) THEN
                    isect3d3(k) = isect3d3(k) + 1
                 END IF
                 IF (t<=0 .AND. s>=0 .AND. s<=1 .AND. tie==0 .AND. theta<rotf &
                 .AND. rots<theta .OR. t<=0 .AND. s>=0 .AND. &
                 s<=1 .AND. tie==k .AND. theta<rotf .AND. rots<theta) THEN
                    isect3d4(k) = isect3d4(k) + 1
                 END IF
                 IF (tie >= 0 .AND. tie == n+1) THEN
                    PRINT *,'no z wline'
                    PRINT *,s,t,isect3d(k),isect3d2(k)
                    PRINT *,xp(1,k),xp(2,k),xp(3,k),k
                    PRINT *,box(1,1),box(1,2),box(1,3)
                    PRINT *,box(2,1),box(2,2),box(2,3)
                    PRINT *,wline
                    PRINT *,vec2
                    PRINT *,DOT_PRODUCT(wline,box(2,:)-box(1,:))
                    PRINT *,DOT_PRODUCT(vec2,box(2,:)-box(1,:))
                 END IF
           END IF
        END IF
     END DO

     IF (rotation==1 .AND. linerot==0) THEN
        drot(1)=axisrot(2,1)-axisrot(1,1)
        drot(2)=axisrot(2,2)-axisrot(1,2)
        drot(3)=axisrot(2,3)-axisrot(1,3)
        mag = SQRT(drot(1)**2+drot(2)**2+drot(3)**2)
        IF (ABS(mag)<=tol22 .AND. analyzing) &
        PRINT *,'warning 4588 divide by zero'
        drot = drot/mag
        IF (analyzing) THEN
           PRINT *,trotmax(1:nt)
           PRINT *,trotmin(1:nt)
        END IF
     END IF

     IF (rotation==0) THEN
        xdiff=ABS(vec1(2)*vec2(3)-vec2(2)*vec1(3))
        ydiff=ABS(vec2(1)*vec1(3)-vec1(1)*vec2(3))
        zdiff=ABS(vec1(1)*vec2(2)-vec2(1)*vec1(2))
        IF (tie > 0 .AND. analyzing) PRINT *,'trimline 5551 ',P,xdiff,ydiff, &
        zdiff
        IF (xdiff>=ydiff .AND. xdiff>=zdiff) THEN
           DO k=1,n
              IF (xp(1,k)<1e7) THEN
                 s = 2
                 t = 0
                 IF (ABS(-box(1, 3) * vec1(2) + box(2, 3) * vec1(2) + &
                 (box(1, 2) - box(2, 2)) * vec1(3)) > tol22 &
                 .AND. ABS(-box(1, 3) * vec1(2) + box(2, 3) * vec1(2) + &
                 (box(1, 2) - box(2, 2)) * vec1(3)) > tol22) THEN
                    s=(xp(3,k) * vec1(2) - box(1, 3) * vec1(2) + (-xp(2,k) + &
                    box(1, 2)) * vec1(3))/(-box(1, 3) * vec1(2) + box(2, 3) * &
                    vec1(2) + (box(1, 2) - box(2, 2)) * vec1(3))
                    t = (-box(1, 3) * box(2, 2) + xp(3,k) * (-box(1, 2) + &
                    box(2, 2)) + xp(2,k) * (box(1, 3) - box(2, 3)) + box(1, 2) * &
                    box(2, 3))/(-box(1, 3) * vec1(2) + box(2, 3) * vec1(2) + &
                    (box(1, 2) - box(2, 2)) * vec1(3))
                 END IF
                 IF (t>=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .OR. t>=0 .AND. s>=0 .AND. s<=1 .AND. &
                 tie==k) THEN
                    isect3d(k) = isect3d(k) + 1
                 END IF
                 IF (t<=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .OR. t<=0 .AND. s>=0 .AND. s<=1 .AND. &
                 tie==k) THEN
                    isect3d2(k) = isect3d2(k) + 1
                 END IF
                 IF (tie >= 0 .AND. tie == n+1) THEN
                    PRINT *,'no x vec1'
                    PRINT *,s,t,isect3d(k),isect3d2(k)
                    PRINT *,xp(1,k),xp(2,k),xp(3,k),k
                    PRINT *,box(1,1),box(1,2),box(1,3)
                    PRINT *,box(2,1),box(2,2),box(2,3)
                    PRINT *,vec1
                    PRINT *,vec2
                    PRINT *,DOT_PRODUCT(vec1,box(2,:)-box(1,:))
                    PRINT *,DOT_PRODUCT(vec2,box(2,:)-box(1,:))
                 END IF
                 s = 2
                 t = 0
                 IF (ABS(-box(1, 3) * vec2(2) + box(2, 3) * vec2(2) + &
                 (box(1, 2) - box(2, 2)) * vec2(3)) > tol22 &
                 .AND. ABS(-box(1, 3) * vec2(2) + box(2, 3) * vec2(2) + &
                 (box(1, 2) - box(2, 2)) * vec2(3)) > tol22) THEN
                    s=(xp(3,k) * vec2(2) - box(1, 3) * vec2(2) + (-xp(2,k) + &
                    box(1, 2)) * vec2(3))/(-box(1, 3) * vec2(2) + box(2, 3) * &
                    vec2(2) + (box(1, 2) - box(2, 2)) * vec2(3))
                    t = (-box(1, 3) * box(2, 2) + xp(3,k) * (-box(1, 2) + &
                    box(2, 2)) + xp(2,k) * (box(1, 3) - box(2, 3)) + box(1, 2) * &
                    box(2, 3))/(-box(1, 3) * vec2(2) + box(2, 3) * vec2(2) + &
                    (box(1, 2) - box(2, 2)) * vec2(3))
                 END IF
                 IF (t>=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .OR. t>=0 .AND. s>=0 .AND. s<=1 .AND. &
                 tie==k) THEN
                    isect3d3(k) = isect3d3(k) + 1
                 END IF
                 IF (t<=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .OR. t<=0 .AND. s>=0 .AND. s<=1 .AND. &
                 tie==k) THEN
                    isect3d4(k) = isect3d4(k) + 1
                 END IF
                 IF (tie >= 0 .AND. tie == n+1) THEN
                    PRINT *,'no x vec2'
                    PRINT *,s,t,isect3d3(k),isect3d4(k)
                    PRINT *,xp(1,k),xp(2,k),xp(3,k),k
                    PRINT *,box(1,1),box(1,2),box(1,3)
                    PRINT *,box(2,1),box(2,2),box(2,3)
                    PRINT *,vec1
                    PRINT *,vec2
                    PRINT *,DOT_PRODUCT(vec1,box(2,:)-box(1,:))
                    PRINT *,DOT_PRODUCT(vec2,box(2,:)-box(1,:))
                 END IF
                 IF (ABS(xp(1,k)-1e8_pr) < tol22) THEN
                    isect3d(k)=0
                    isect3d2(k)=0
                    isect3d3(k)=0
                    isect3d4(k)=0
                 END IF
              END IF
           END DO
        END IF
        IF (ydiff>=xdiff .AND. ydiff>=zdiff) THEN
           DO k=1,n
              IF (xp(1,k)<1e7) THEN
                 s = 2
                 t = 0
                 IF (ABS(-box(1, 3) * vec1(1) + box(2, 3) * vec1(1) + &
                 (box(1, 1) - box(2, 1)) * vec1(3)) > tol22 &
                 .AND. ABS(-box(1, 3) * vec1(1) + box(2, 3) * vec1(1) + &
                 (box(1, 1) - box(2, 1)) * vec1(3)) > tol22) THEN
                    s=(xp(3,k) * vec1(1) - box(1, 3) * vec1(1) + (-xp(1,k) + &
                    box(1, 1)) * vec1(3))/(-box(1, 3) * vec1(1) + box(2, 3) * &
                    vec1(1) + (box(1, 1) - box(2, 1)) * vec1(3))
                    t = (-box(1, 3) * box(2, 1) + xp(3,k) * (-box(1, 1) + &
                    box(2, 1)) + xp(1,k) * (box(1, 3) - box(2, 3)) + box(1, 1) * &
                    box(2, 3))/(-box(1, 3) * vec1(1) + box(2, 3) * vec1(1) + &
                    (box(1, 1) - box(2, 1)) * vec1(3))
                 END IF
                 IF (t>=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .OR. t>=0 .AND. s>=0 .AND. s<=1 .AND. &
                 tie==k) THEN
                    isect3d(k) = isect3d(k) + 1
                 END IF
                 IF (t<=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .OR. t<=0 .AND. s>=0 .AND. s<=1 .AND. &
                 tie==k) THEN
                    isect3d2(k) = isect3d2(k) + 1
                 END IF
                 IF (tie >= 0 .AND. tie == n+1) THEN
                    PRINT *,'no y vec1'
                    PRINT *,s,t,isect3d(k),isect3d2(k)
                    PRINT *,xp(1,k),xp(2,k),xp(3,k),k
                    PRINT *,box(1,1),box(1,2),box(1,3)
                    PRINT *,box(2,1),box(2,2),box(2,3)
                    PRINT *,vec1
                    PRINT *,vec2
                    PRINT *,DOT_PRODUCT(vec1,box(2,:)-box(1,:))
                    PRINT *,DOT_PRODUCT(vec2,box(2,:)-box(1,:))
                 END IF
                 s = 2
                 t = 0
                 IF (ABS(-box(1, 3) * vec2(1) + box(2, 3) * vec2(1) + &
                 (box(1, 1) - box(2, 1)) * vec2(3)) > tol22 &
                 .AND. ABS(-box(1, 3) * vec2(1) + box(2, 3) * vec2(1) + &
                 (box(1, 1) - box(2, 1)) * vec2(3)) > tol22) THEN
                    s=(xp(3,k) * vec2(1) - box(1, 3) * vec2(1) + (-xp(1,k) + &
                    box(1, 1)) * vec2(3))/(-box(1, 3) * vec2(1) + box(2, 3) * &
                    vec2(1) + (box(1, 1) - box(2, 1)) * vec2(3))
                    t = (-box(1, 3) * box(2, 1) + xp(3,k) * (-box(1, 1) + &
                    box(2, 1)) + xp(1,k) * (box(1, 3) - box(2, 3)) + box(1, 1) * &
                    box(2, 3))/(-box(1, 3) * vec2(1) + box(2, 3) * vec2(1) + &
                    (box(1, 1) - box(2, 1)) * vec2(3))
                 END IF
                 IF (t>=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .OR. t>=0 .AND. s>=0 .AND. s<=1 .AND. &
                 tie==k) THEN
                    isect3d3(k) = isect3d3(k) + 1
                 END IF
                 IF (t<=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .OR. t<=0 .AND. s>=0 .AND. s<=1 .AND. &
                 tie==k) THEN
                    isect3d4(k) = isect3d4(k) + 1
                 END IF
                 IF (tie >= 0 .AND. tie == n+1) THEN
                    PRINT *,'no y vec2'
                    PRINT *,s,t,isect3d3(k),isect3d4(k)
                    PRINT *,xp(1,k),xp(2,k),xp(3,k),k
                    PRINT *,box(1,1),box(1,2),box(1,3)
                    PRINT *,box(2,1),box(2,2),box(2,3)
                    PRINT *,vec1
                    PRINT *,vec2
                    PRINT *,DOT_PRODUCT(vec1,box(2,:)-box(1,:))
                    PRINT *,DOT_PRODUCT(vec2,box(2,:)-box(1,:))
                 END IF
                 IF (ABS(xp(1,k)-1e8_pr) < tol22) THEN
                    isect3d(k)=0
                    isect3d2(k)=0
                    isect3d3(k)=0
                    isect3d4(k)=0
                 END IF
              END IF
           END DO
        END IF
        IF (zdiff>=xdiff .AND. zdiff>=ydiff) THEN
           DO k=1,n
              IF (xp(1,k)<1e7) THEN
                 s = 2
                 t = 0
                 IF (ABS(-box(1, 1) * vec1(2) + box(2, 1) * vec1(2) + &
                 (box(1, 2) - box(2, 2)) * vec1(1)) > tol22 &
                 .AND. ABS(-box(1, 1) * vec1(2) + box(2, 1) * vec1(2) + &
                 (box(1, 2) - box(2, 2)) * vec1(1)) > tol22) THEN
                    s=(xp(1,k) * vec1(2) - box(1, 1) * vec1(2) + (-xp(2,k) + &
                    box(1, 2)) * vec1(1))/(-box(1, 1) * vec1(2) + box(2, 1) * &
                    vec1(2) + (box(1, 2) - box(2, 2)) * vec1(1))
                    t = (-box(1, 1) * box(2, 2) + xp(1,k) * (-box(1, 2) + &
                    box(2, 2)) + xp(2,k) * (box(1, 1) - box(2, 1)) + box(1, 2) * &
                    box(2, 1))/(-box(1, 1) * vec1(2) + box(2, 1) * vec1(2) + &
                    (box(1, 2) - box(2, 2)) * vec1(1))
                 END IF
                 IF (t>=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .OR. t>=0 .AND. s>=0 .AND. s<=1 .AND. &
                 tie==k) THEN
                    isect3d(k) = isect3d(k) + 1
                 END IF
                 IF (t<=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .OR. t<=0 .AND. s>=0 .AND. s<=1 .AND. &
                 tie==k) THEN
                    isect3d2(k) = isect3d2(k) + 1
                 END IF
                 IF (tie >= 0 .AND. tie == n+1) THEN
                    PRINT *,'no z vec1'
                    PRINT *,s,t,isect3d(k),isect3d2(k)
                    PRINT *,xp(1,k),xp(2,k),xp(3,k),k
                    PRINT *,box(1,1),box(1,2),box(1,3)
                    PRINT *,box(2,1),box(2,2),box(2,3)
                    PRINT *,vec1
                    PRINT *,vec2
                    PRINT *,DOT_PRODUCT(vec1,box(2,:)-box(1,:))
                    PRINT *,DOT_PRODUCT(vec2,box(2,:)-box(1,:))
                 END IF
                 s = 2
                 t = 0
                 IF (ABS(-box(1, 1) * vec2(2) + box(2, 1) * vec2(2) + &
                 (box(1, 2) - box(2, 2)) * vec2(1)) > tol22 &
                 .AND. ABS(-box(1, 1) * vec2(2) + box(2, 1) * vec2(2) + &
                 (box(1, 2) - box(2, 2)) * vec2(1)) > tol22) THEN
                    s=(xp(1,k) * vec2(2) - box(1, 1) * vec2(2) + (-xp(2,k) + &
                    box(1, 2)) * vec2(1))/(-box(1, 1) * vec2(2) + box(2, 1) * &
                    vec2(2) + (box(1, 2) - box(2, 2)) * vec2(1))
                    t = (-box(1, 1) * box(2, 2) + xp(1,k) * (-box(1, 2) + &
                    box(2, 2)) + xp(2,k) * (box(1, 1) - box(2, 1)) + box(1, 2) * &
                    box(2, 1))/(-box(1, 1) * vec2(2) + box(2, 1) * vec2(2) + &
                    (box(1, 2) - box(2, 2)) * vec2(1))
                 END IF
                 IF (t>=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .OR. t>=0 .AND. s>=0 .AND. s<=1 .AND. &
                 tie==k) THEN
                    isect3d3(k) = isect3d3(k) + 1
                 END IF
                 IF (t<=0 .AND. s>=0 &
                 .AND. s<=1 .AND. tie==0 .OR. t<=0 .AND. s>=0 .AND. s<=1 .AND. &
                 tie==k) THEN
                    isect3d4(k) = isect3d4(k) + 1
                 END IF
                 IF (tie >= 0 .AND. tie == n+1) THEN
                    PRINT *,'no z vec2'
                    PRINT *,s,t,isect3d3(k),isect3d4(k)
                    PRINT *,xp(1,k),xp(2,k),xp(3,k),k
                    PRINT *,box(1,1),box(1,2),box(1,3)
                    PRINT *,box(2,1),box(2,2),box(2,3)
                    PRINT *,vec1
                    PRINT *,vec2
                    PRINT *,DOT_PRODUCT(vec1,box(2,:)-box(1,:))
                    PRINT *,DOT_PRODUCT(vec2,box(2,:)-box(1,:))
                 END IF
                 IF (ABS(xp(1,k)-1e8_pr) < tol22) THEN
                    isect3d(k)=0
                    isect3d2(k)=0
                    isect3d3(k)=0
                    isect3d4(k)=0
                 END IF
              END IF
           END DO
        END IF
     END IF

101 FORMAT (F80.12)
 END SUBROUTINE pgram

 SUBROUTINE cirarc(r,P,xpi,isect3d,isect3d2,isect3d3,isect3d4, &
 tie,n,geom,vecii1,vecii2,rots,rotf)
    USE precision
    IMPLICIT NONE
    CHARACTER :: r*80,P*4,r296*80,s1*4
    INTEGER :: c,i,j,k,l,tie,n,geom
!     INTEGER :: ios
    REAL(pr), DIMENSION(3,n) :: xp,xpi,xpi2
    INTEGER, DIMENSION(n) :: isect3d,isect3d2,isect3d3,isect3d4
    REAL(pr) :: p1,p2,xi1,xi2,xi3,yi1,yi2,yi3,zi,center(3),rots,rotf
    REAL(pr) :: d(3),delta(3),Point(3),rotcirinv(3,3),dist
    REAL(pr) :: xi1rot(3),xi2rot(3)
    REAL(pr) :: Pc(3),taxisc,axisrotcir(2,3),Xr(3),axisrotcirvec(3)
    REAL(pr) :: vec1(3),vec2(3),veci1(3),veci2(3),taxis,thetar1,thetar2,thetar
    REAL(pr) :: vecii1(3),vecii2(3),Pointi(3,n)
    REAL(pr) :: gamma,ts1,ts2,tsc,pi,tstore,tstore1,tstore2,radius,tol2,tol3
    REAL(pr) :: R11,R12,R13,R21,R22,R23,R31,R32,R33,T1,T2,T3,negd(3)
    REAL(pr) :: OrigPoint(3),RotPoint1(3),RotPoint2(3),RotMat1(3,3),RotMat2(3,3)
    REAL(pr) :: Identity(3,3)
    LOGICAL :: analyzingcircle = .FALSE.

    P=r(69:72)

    veci1 = MATMUL(rotmatinv,vecii1)
    veci2 = MATMUL(rotmatinv,vecii2)

    pi=ACOS(-1.0_pr)

    IF (analyzing2) THEN
       PRINT *,'cirarc 2608 ',P
    END IF

    tol2=1e-6_pr
    tol3=1e-12_pr

    c=0
    ! Maintaining data obtained from other geometry

    ! Finding cirarc geometric entity line in IGES file
    READ(r(74:80),*) i
    r296 = par_lines(i)%l
    ! Reading data about geometric entry
    i=1

    DO
       IF (i>80) THEN
          i=i-1
       END IF
       IF (r296(i:i)==';') THEN
          EXIT
       END IF
       IF (c/=0) THEN
          READ(r(74:80),*) i
          r = par_lines(i+1)%l
          r296 = r
       END IF
       ! Finding points before transformation (points in model space)
       DO i=1,80
          IF (r296(i:i)==',' .OR. r296(i:i)==';') THEN
             c=c+1
             IF (c==1) THEN
                j=i
             ELSEIF (c==2) THEN
                k=i
                READ(r296(j+1:k-1),*) zi
             ELSEIF (c==3) THEN
                j=k
                k=i
                READ(r296(j+1:k-1),*) xi1
             ELSEIF (c==4) THEN
                j=k
                k=i
                READ(r296(j+1:k-1),*) yi1
             ELSEIF (c==5) THEN
                j=k
                k=i
                IF (k<j) THEN
                   READ(r296(1:k-1),*) xi2
                ELSE
                   READ(r296(j+1:k-1),*) xi2
                END IF
             ELSEIF (c==6) THEN
                j=k
                k=i
                IF (k<j) THEN
                   READ(r296(1:k-1),*) yi2
                ELSE
                   READ(r296(j+1:k-1),*) yi2
                END IF
             ELSEIF (c==7) THEN
                j=k
                k=i
                IF (k<j) THEN
                   READ(r296(1:k-1),*) xi3
                ELSE
                   READ(r296(j+1:k-1),*) xi3
                END IF
             ELSEIF (c==8) THEN
                j=k
                k=i
                IF (k<j) THEN
                   READ(r296(1:k-1),*) yi3
                ELSE
                   READ(r296(j+1:k-1),*) yi3
                END IF
             END IF
             IF (r296(i:i)==';') THEN
                EXIT
             END IF
          END IF
       END DO
    END DO
    s1='abcd'

    ! Finding transformation matrix assigned to the circular arc entity data

    n233 = 0
    R11 = 0
    DO
       IF (s1=='abcd') THEN
          READ (P,*) n233
          r296 = data_lines(n233)%l
          s1 = r296(53:56)
       ELSE
          READ (s1,*) n233
          r296 = par_lines(table(n233))%l
          EXIT
       END IF
       IF (s1=='    ') THEN
          R11=1
          R12=0
          R13=0
          R21=0
          R22=1
          R23=0
          R31=0
          R32=0
          R33=1
          T1=0
          T2=0
          T3=0
          EXIT
       END IF
    END DO
    c=0
    i=1

    ! Defining Transformation matrix for object space to model space

    ! [R11 R12 R13]   (xi)   (T1)   (xo)
    ! |R21 R22 R23| * (yi) + (T2) = (yo)
    ! [R31 R32 R33]   (zi)   (T3)   (zo)

    IF (ABS(R11)<=tol22) THEN
       DO
          IF (i>80) THEN
             i=i-1
          END IF
          IF (r296(i:i)==';') THEN
             EXIT
          END IF
          IF (c/=0) THEN
             READ (r296(74:80),*) i
             r296 = par_lines(i+1)%l
          END IF
          DO i=1,80
             IF (r296(i:i)==',' .OR. r296(i:i)==';') THEN
                c=c+1
                IF (c==1) THEN
                   j=i
                ELSEIF (c==2) THEN
                   k=i
                   READ(r296(j+1:k-1),*) R11
                ELSEIF (c==3) THEN
                   j=k
                   k=i
                   READ(r296(j+1:k-1),*) R12
                ELSEIF (c==4) THEN
                   j=k
                   k=i
                   IF (k<j) THEN
                      READ(r296(1:k-1),*) R13
                   ELSE
                      READ(r296(j+1:k-1),*) R13
                   END IF
                ELSEIF (c==5) THEN
                   j=k
                   k=i
                   IF (k<j) THEN
                      READ(r296(1:k-1),*) T1
                   ELSE
                      READ(r296(j+1:k-1),*) T1
                   END IF
                ELSEIF (c==6) THEN
                   j=k
                   k=i
                   IF (k<j) THEN
                      READ(r296(1:k-1),*) R21
                   ELSE
                      READ(r296(j+1:k-1),*) R21
                   END IF
                ELSEIF (c==7) THEN
                   j=k
                   k=i
                   IF (k<j) THEN
                      READ(r296(1:k-1),*) R22
                   ELSE
                      READ(r296(j+1:k-1),*) R22
                   END IF
                ELSEIF (c==8) THEN
                   j=k
                   k=i
                   IF (k<j) THEN
                      READ(r296(1:k-1),*) R23
                   ELSE
                      READ(r296(j+1:k-1),*) R23
                   END IF
                ELSEIF (c==9) THEN
                   j=k
                   k=i
                   IF (k<j) THEN
                      READ(r296(1:k-1),*) T2
                   ELSE
                      READ(r296(j+1:k-1),*) T2
                   END IF
                ELSEIF (c==10) THEN
                   j=k
                   k=i
                   IF (k<j) THEN
                      READ(r296(1:k-1),*) R31
                   ELSE
                      READ(r296(j+1:k-1),*) R31
                   END IF
                ELSEIF (c==11) THEN
                   j=k
                   k=i
                   IF (k<j) THEN
                      READ(r296(1:k-1),*) R32
                   ELSE
                      READ(r296(j+1:k-1),*) R32
                   END IF
                ELSEIF (c==12) THEN
                   j=k
                   k=i
                   IF (k<j) THEN
                      READ(r296(1:k-1),*) R33
                   ELSE
                      READ(r296(j+1:k-1),*) R33
                   END IF
                ELSEIF (c==13) THEN
                   j=k
                   k=i
                   IF (k<j) THEN
                      READ(r296(1:k-1),*) T3
                   ELSE
                      READ(r296(j+1:k-1),*) T3
                   END IF
                END IF
                IF (r296(i:i)==';') THEN
                   EXIT
                END IF
             END IF
          END DO
       END DO
    END IF

    IF (analyzingcircle .AND. tie > 0) THEN
       PRINT *,R11,R12,R13
       PRINT *,R21,R22,R23
       PRINT *,R31,R32,R33
       PRINT *,T1,T2,T3
    END IF

    xi1rot(1)=R11*xi1+R12*yi1+R13*zi+T1
    xi1rot(2)=R21*xi1+R22*yi1+R23*zi+T2
    xi1rot(3)=R31*xi1+R32*yi1+R33*zi+T3
    xi2rot(1)=R11*xi2+R12*yi2+R13*zi+T1
    xi2rot(2)=R21*xi2+R22*yi2+R23*zi+T2
    xi2rot(3)=R31*xi2+R32*yi2+R33*zi+T3

    xi1rot=MATMUL(rotmat,xi1rot)
    xi2rot=MATMUL(rotmat,xi2rot)

    IF (xmaxo(1,objects)<xi1rot(1)+SQRT((xi2rot(1)-xi1rot(1))**2+(xi2rot(2)- &
    xi1rot(2))**2)) THEN
       xmaxo(1,objects)=xi1rot(1)+SQRT((xi2rot(1)-xi1rot(1))**2+(xi2rot(2)- &
       xi1rot(2))**2)
    END IF
    IF (xmino(1,objects)>xi1rot(1)-SQRT((xi2rot(1)-xi1rot(1))**2+(xi2rot(2)- &
    xi1rot(2))**2)) THEN
       xmino(1,objects)=xi1rot(1)-SQRT((xi2rot(1)-xi1rot(1))**2+(xi2rot(2)- &
       xi1rot(2))**2)
    END IF
    IF (xmaxo(2,objects)<xi1rot(2)+SQRT((xi2rot(1)-xi1rot(1))**2+(xi2rot(2)- &
    xi1rot(2))**2)) THEN
       xmaxo(2,objects)=xi1rot(2)+SQRT((xi2rot(1)-xi1rot(1))**2+(xi2rot(2)- &
       xi1rot(2))**2)
    END IF
    IF (xmino(2,objects)>xi1rot(2)-SQRT((xi2rot(1)-xi1rot(1))**2+(xi2rot(2)- &
    xi1rot(2))**2)) THEN
       xmino(2,objects)=xi1rot(2)-SQRT((xi2rot(1)-xi1rot(1))**2+(xi2rot(2)- &
       xi1rot(2))**2)
    END IF
    IF (xmaxo(3,objects)<xi1rot(3)+SQRT((xi2rot(1)-xi1rot(1))**2+(xi2rot(2)- &
    xi1rot(2))**2)) THEN
       xmaxo(3,objects)=xi1rot(3)+SQRT((xi2rot(1)-xi1rot(1))**2+(xi2rot(2)- &
       xi1rot(2))**2)
    END IF
    IF (xmino(3,objects)>xi1rot(3)-SQRT((xi2rot(1)-xi1rot(1))**2+(xi2rot(2)- &
    xi1rot(2))**2)) THEN
       xmino(3,objects)=xi1rot(3)-SQRT((xi2rot(1)-xi1rot(1))**2+(xi2rot(2)- &
       xi1rot(2))**2)
    END IF

!     PRINT *,R11*xi1+R12*yi1+R13*zi+T1,R21*xi1+R22*yi1+R23*zi+T2, &
!     R31*xi1+R32*yi1+R33*zi+T3
!     PRINT *,R11*xi2+R12*yi2+R13*zi+T1,R21*xi2+R22*yi2+R23*zi+T2, &
!     R31*xi2+R32*yi2+R33*zi+T3
!     PRINT *,R11*xi3+R12*yi3+R13*zi+T1,R21*xi3+R22*yi3+R23*zi+T2, &
!     R31*xi3+R32*yi3+R33*zi+T3
    IF (analyzingcircle .AND. tie > 0) THEN
       PRINT *,veci1(1),veci1(2),veci1(3)
       PRINT *,veci2(1),veci2(2),veci2(3)
    END IF

    ! Transforming vec1 and vec2 to object space
    ! Translating ray to circle's position
!     vec1(1) = veci1(1) - T1
!     vec1(2) = veci1(2) - T2
!     vec1(3) = veci1(3) - T3

    ! The inverse of the rotation matrix is the transpose of the rotation matrix
    ! because the rotation matrix is orthonormal
    vec1(1) = R11*veci1(1)+R21*veci1(2)+R31*veci1(3)
    vec1(2) = R12*veci1(1)+R22*veci1(2)+R32*veci1(3)
    vec1(3) = R13*veci1(1)+R23*veci1(2)+R33*veci1(3)

    ! Translating ray to circle's position
!     vec2(1) = vec2(1) - T1
!     vec2(2) = vec2(2) - T2
!     vec2(3) = vec2(3) - T3

    ! The inverse of the rotation matrix is the transpose of the rotation matrix
    ! because the rotation matrix is orthonormal
    vec2(1) = R11*veci2(1)+R21*veci2(2)+R31*veci2(3)
    vec2(2) = R12*veci2(1)+R22*veci2(2)+R32*veci2(3)
    vec2(3) = R13*veci2(1)+R23*veci2(2)+R33*veci2(3)
    IF (analyzingcircle .AND. tie > 0) THEN
       PRINT *,vec1(1),vec1(2),vec1(3)
       PRINT *,vec2(1),vec2(2),vec2(3)
    END IF

    Pointi=xpi

    Pointi = MATMUL(rotmatinv,Pointi)

    ! Translating point to circle's position
    xpi2(1,:) = Pointi(1,:) - T1
    xpi2(2,:) = Pointi(2,:) - T2
    xpi2(3,:) = Pointi(3,:) - T3

    ! The inverse of the rotation matrix is the transpose of the rotation matrix
    ! because the rotation matrix is orthonormal
    xp(1,:) = R11*xpi2(1,:)+R21*xpi2(2,:)+R31*xpi2(3,:)
    xp(2,:) = R12*xpi2(1,:)+R22*xpi2(2,:)+R32*xpi2(3,:)
    xp(3,:) = R13*xpi2(1,:)+R23*xpi2(2,:)+R33*xpi2(3,:)

    ! Defining a ray in the vec1 direction
    d(1)=vec1(1)
    d(2)=vec1(2)
    d(3)=vec1(3)
    IF (analyzingcircle .AND. gtie > 0) THEN
       PRINT *,'vec1 = ',d(1),d(2),vec1(3),' 6105'
    END IF

    ! Defining a ray in the opposite of the vec1 direction
    negd(1)=-vec1(1)
    negd(2)=-vec1(2)
    negd(3)=-vec1(3)
    center(1)=xi1
    center(2)=yi1
    center(3)=zi
    gamma=1

    !xi3,yi3 is CW from xi2,yi2
    ts1 = ATAN2(yi2-yi1,xi2-xi1)
    ts2 = ATAN2(yi3-yi1,xi3-xi1)
!    IF (ts2<0) THEN
!       ts2=ts2+2.0_pr*pi
!    END IF
!     IF (ts1<0) THEN
!        ts1=ts1+2.0_pr*pi
!     END IF
    IF (ts1<ts2) THEN
       tstore = ts1
       ts1 = ts2
       ts2 = tstore
    END IF
    n525=n525+1
    WRITE(cirarcdata(n525)%l,FMT='(E16.9,1x,E16.9)') ts1,ts2
    DO i=1,n525
       READ(cirarcdata(i)%l,FMT='(E16.9,1x,E16.9)')tstore1,tstore2
       IF (ABS(ts1-tstore1-pi)<tol2 .AND. ABS(ts2-tstore2-pi)<tol2) THEN
          IF (analyzing) THEN
             PRINT *,'it is a full circle'
          END IF
          ts1 = tstore1+pi
          ts2 = tstore2+pi
       END IF
    END DO
    WRITE(cirarcdata(n525)%l,FMT='(E16.9,1x,E16.9)') ts1,ts2
    DO i=1,n525
       READ(cirarcdata(i)%l,FMT='(E16.9,1x,E16.9)')tstore1,tstore2
       IF (ABS(ts1-tstore1)<tol2 .AND. ABS(ts2-tstore2)<tol2 .AND. i<n525 &
       .OR. ABS(ts1-tstore1-2*pi)<tol2 .AND. ABS(ts2-tstore2-2*pi)<tol2 &
       .AND. i<n525) THEN
!           zi=1e12_pr
       END IF
    END DO

    IF (xi3<xi2 .AND. ABS(ts1-pi)<tol22) THEN
       radius=(xi2-xi1)**2+(yi2-yi1)**2
       tstore=ts2
       ts2=-ts1
       ts1=tstore
!        OPEN (UNIT=25,FILE='temp'//slash//'cirarcdata.txt',IOSTAT=ios)
!        DO
!           READ (UNIT=25,FMT=101,IOSTAT=ios)
!           IF (ios/=0) THEN
!              EXIT
!           END IF
!        END DO
!        DO l=1,max_vector_length
!           WRITE (UNIT=25,FMT=103) xi1+SQRT(radius)*COS(ts2+l*(ts1-ts2)/ &
!           max_vector_length),yi1+SQRT(radius)*SIN(ts2+l*(ts1-ts2)/ &
!           max_vector_length)
!        END DO
!        CLOSE (UNIT=25)
    ELSEIF (geom==1 .AND. ABS(xi2-xi3)>tol3 .AND. ABS(yi2-yi3)>tol3 &
    .OR. geom==1 .AND. ABS(xi2-xi3)>tol3 .OR. geom==1 .AND. ABS(yi2-yi3)>tol3) &
    THEN
       radius=(xi2-xi1)**2+(yi2-yi1)**2
!        OPEN (UNIT=25,FILE='temp'//slash//'cirarcdata.txt')
!        DO
!           READ (UNIT=25,FMT=101,IOSTAT=ios)
!           IF (ios/=0) THEN
!              EXIT
!           END IF
!        END DO
!        DO l=1,max_vector_length
!           WRITE (UNIT=25,FMT=103) xi1+SQRT(radius)*COS(ts2+l*(ts1-ts2)/ &
!           max_vector_length),yi1+SQRT(radius)*SIN(ts2+l*(ts1-ts2)/ &
!           max_vector_length)
!        END DO
!        CLOSE (UNIT=25)
    END IF

    IF (analyzingcircle .AND. tie > 0) THEN
       PRINT *,radius,radius*COS(ts2),radius*SIN(ts2),radius*COS(ts1), &
       radius*SIN(ts1)
    END IF

    IF (geom==0) THEN
       n232 = n232+1
    END IF

    DO l=1,n
       !PRINT *,l,n,'3311'
       thetar=1e8_pr
       delta(1)=xp(1,l)-center(1)
       delta(2)=xp(2,l)-center(2)
       delta(3)=xp(3,l)-center(3)
       gamma=(DOT_PRODUCT(d,delta))**2-(d(1)**2+d(2)**2+d(3)**2)* &
       ((delta(1)**2+delta(2)**2+delta(3)**2)-(xi2-xi1)**2-(yi2-yi1)**2)
       IF (analyzingcircle .AND. xpi(1,l)<1e7 .AND. tie>0) THEN
          PRINT *,gamma,tie,d(1),d(2),delta(1),delta(2),' 6366'
          PRINT *,xpi(1,l),xpi(2,l),xpi(3,l),l,xi1,yi1,xi2,yi2,xi3,yi3,' 6367'
          PRINT *,vec1(1),vec1(2),vec1(3),vec2(1),vec2(2),vec2(3),' 6368'
       END IF
       ! Radius is not too big and intersection happens
       IF (tie==0 .AND. rotation==0 .AND. gamma>0 .OR. &
       tie==l .AND. rotation==0 .AND. gamma>0) THEN

          ! Quadratic equation of line intersection
          p1=(DOT_PRODUCT(negd,delta)+((DOT_PRODUCT(d,delta))**2- &
          (d(1)**2+d(2)**2+d(3)**2)*((delta(1)**2+delta(2)**2+delta(3)**2)- &
          (xi2-xi1)**2-(yi2-yi1)**2))**(1.0_pr/2.0_pr))/&
          &(d(1)**2+d(2)**2+d(3)**2)
          p2=(DOT_PRODUCT(negd,delta)-((DOT_PRODUCT(d,delta))**2- &
          (d(1)**2+d(2)**2+d(3)**2)*((delta(1)**2+delta(2)**2+delta(3)**2)- &
          (xi2-xi1)**2-(yi2-yi1)**2))**(1.0_pr/2.0_pr))/&
          &(d(1)**2+d(2)**2+d(3)**2)

          IF (ABS(xi2-xi3)<=tol22 .AND. ABS(yi2-yi3)<=tol22 .AND. geom==0) THEN
             ! IGES data corresponds to circle
             IF (p1>0) THEN
                isect3d(l)=isect3d(l)+1
             ELSEIF (p1<0) THEN
                isect3d2(l)=isect3d2(l)+1
             END IF
             IF (p2>0) THEN
                isect3d(l)=isect3d(l)+1
             ELSEIF (p2<0) THEN
                isect3d2(l)=isect3d2(l)+1
             END IF
             IF (analyzing) THEN
                PRINT *,'Full Circle ','6754'
             END IF
          ELSE
             ! IGES data corresponds to arc with parameter ts1 and ts2 at ends of arc
             IF (geom==0) THEN
                IF (analyzingcircle .AND. tie>0) THEN
                   PRINT *,'p1 ',ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)-xi1), &
                   ts1,' 6403'
                   PRINT *,'p1 ',ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)-xi1), &
                   ts2,' 6404'
                   PRINT *,'p1 ',xi1,yi1,xi2,yi2,xi3,yi3,zi,' 6405'
                   PRINT *,'p1 ',xp(1,l),xp(2,l),xp(3,l),d(2),d(2)*p1+xp(2,l)-yi1, &
                   d(1)*p1+xp(1,l)-xi1,' 6406'
                END IF
                IF (p1>0 &
                .AND. ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)-xi1)<=ts1 &
                .AND. ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)-xi1)>=ts2 &
                .OR. p1>0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
                p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)-xi1)+2.0_pr*pi<=ts1 &
                .AND. ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)-xi1)+2.0_pr* &
                pi>=ts2) THEN
                   isect3d(l)=isect3d(l)+1
                   IF (analyzingcircle .AND. gtie>0) THEN
                      PRINT *,'p1 forward ',isect3d(l),isect3d2(l),' 6417'
                      PRINT *,xp(1,l),xp(2,l),xi2,yi2,xi3,yi3,xp(3,l),zi,' 6418'
                   END IF
                ELSEIF (p1<0 &
                .AND. ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)-xi1)<=ts1 &
                .AND. ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)-xi1)>=ts2 &
                .OR. p1<0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
                p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)-xi1)+2.0_pr*pi<=ts1 &
                .AND. ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)-xi1)+2.0_pr* &
                pi>=ts2) THEN
                   isect3d2(l)=isect3d2(l)+1
                   IF (analyzingcircle .AND. gtie>0) THEN
                      PRINT *,'p1 backward ',isect3d(l),isect3d2(l),' 6429'
                      PRINT *,xp(1,l),xp(2,l),xi2,yi2,xi3,yi3,xp(3,l),zi,' 6430'
                   END IF
                END IF
                IF (analyzingcircle .AND. tie>0) THEN
                   PRINT *,'p2 ',ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)-xi1), &
                   ts1,' 6434'
                   PRINT *,'p2 ',ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)-xi1), &
                   ts2,' 6435'
                   PRINT *,'p2 ',xi1,yi1,xi2,yi2,xi3,yi3,zi,' 6436'
                   PRINT *,'p2 ',xp(1,l),xp(2,l),xp(3,l),d(2)*p2+xp(2,l)-yi1, &
                   d(1)*p2+xp(1,l)-xi1,' 6437'
                END IF
                IF (p2>0 &
                .AND. ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)-xi1)<=ts1 &
                .AND. ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)-xi1)>=ts2 &
                .OR. p2>0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
                p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)-xi1)+2.0_pr*pi<=ts1 &
                .AND. ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)-xi1)+2.0_pr* &
                pi>=ts2) THEN
                   isect3d(l)=isect3d(l)+1
                   IF (analyzingcircle .AND. gtie>0) THEN
                      PRINT *,'p2 forward ',isect3d(l),isect3d2(l),' 6448'
                      PRINT *,xp(1,l),xp(2,l),xi2,yi2,xi3,yi3,xp(3,l),zi,' 6449'
                   END IF
                ELSEIF (p2<0 &
                .AND. ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)-xi1)<=ts1 &
                .AND. ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)-xi1)>=ts2 &
                .OR. p2<0 .AND. ts1>pi+tol2 &
                .AND. ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)-xi1)+2.0_pr*pi<= &
                ts1 .AND. ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)-xi1)+2.0_pr* &
                pi>=ts2) THEN
                   isect3d2(l)=isect3d2(l)+1
                   IF (analyzingcircle .AND. gtie>0) THEN
                      PRINT *,'p2 backward',isect3d(l),isect3d2(l),' 6460'
                      PRINT *,xp(1,l),xp(2,l),xi2,yi2,xi3,yi3,xp(3,l),zi,' 6461'
                   END IF
                END IF
             END IF
          END IF
          xp(1,l)=xp(1,l)
       END IF
    END DO

    ! Defining a ray in the vec2 direction
    d(1)=vec2(1)
    d(2)=vec2(2)
    d(3)=vec2(3)
    IF (analyzingcircle .AND. gtie > 0) THEN
       PRINT *,'vec2 = ',d(1),d(2),vec2(3),' 6475'
    END IF

    ! Defining a ray in the opposite of y-direction
    negd(1)=-vec2(1)
    negd(2)=-vec2(2)
    negd(3)=-vec2(3)
    center(1)=xi1
    center(2)=yi1
    center(3)=zi
    gamma=1
    axisrotcir(:,1) = axisrot(:,1)-T1
    axisrotcir(:,2) = axisrot(:,2)-T2
    axisrotcir(:,3) = axisrot(:,3)-T3
    rotcirinv(1,1) = R11
    rotcirinv(1,2) = R21
    rotcirinv(1,3) = R31
    rotcirinv(2,1) = R12
    rotcirinv(2,2) = R22
    rotcirinv(2,3) = R32
    rotcirinv(3,1) = R13
    rotcirinv(3,2) = R23
    rotcirinv(3,3) = R33
    axisrotcir=TRANSPOSE(MATMUL(rotcirinv,TRANSPOSE(axisrotcir)))
    axisrotcirvec = axisrotcir(2,:)-axisrotcir(1,:)
    tsc = (ts1+ts2)/2
    radius=(xi2-xi1)**2+(yi2-yi1)**2
    Pc(1)=center(1)+radius*COS(tsc)
    Pc(2)=center(2)+radius*SIN(tsc)
    Pc(3)=0
    taxisc=-(DOT_PRODUCT(Pc-axisrotcir(1,:),axisrotcirvec))/ &
    DOT_PRODUCT(axisrotcirvec,axisrotcirvec)
    DO l=1,n
       delta(1)=xp(1,l)-center(1)
       delta(2)=xp(2,l)-center(2)
       delta(3)=xp(3,l)-center(3)
       gamma=(DOT_PRODUCT(d,delta))**2-(d(1)**2+d(2)**2+d(3)**2)* &
       ((delta(1)**2+delta(2)**2+delta(3)**2)-(xi2-xi1)**2-(yi2-yi1)**2)
       IF (analyzingcircle .AND. xpi(1,l)<1e7 .AND. tie>0) THEN
          PRINT *,gamma,tie,d(1),d(2),delta(1),delta(2),' 6514'
          PRINT *,xpi(1,l),xpi(2,l),xpi(3,l),l,xi1,yi1,xi2,yi2,xi3,yi3,zi,' 6515'
          PRINT *,vec1(1),vec1(2),vec1(3),vec2(1),vec2(2),vec2(3),' 6516'
       END IF
       ! Radius is not too big and intersection happens
       IF (tie==0 .AND. rotation==0 .AND. gamma>0 .OR. &
       tie==l .AND. rotation==0 .AND. gamma>0) THEN

          ! Quadratic equation of line intersection
          p1=(DOT_PRODUCT(negd,delta)+((DOT_PRODUCT(d,delta))**2- &
          (d(1)**2+d(2)**2+d(3)**2)*((delta(1)**2+delta(2)**2+delta(3)**2)- &
          (xi2-xi1)**2-(yi2-yi1)**2))**(1.0_pr/2.0_pr))/&
          &(d(1)**2+d(2)**2+d(3)**2)
          p2=(DOT_PRODUCT(negd,delta)-((DOT_PRODUCT(d,delta))**2- &
          (d(1)**2+d(2)**2+d(3)**2)*((delta(1)**2+delta(2)**2+delta(3)**2)- &
          (xi2-xi1)**2-(yi2-yi1)**2))**(1.0_pr/2.0_pr))/&
          &(d(1)**2+d(2)**2+d(3)**2)


          IF (ABS(xi2-xi3)<=tol22 .AND. ABS(yi2-yi3)<=tol22) THEN
             ! IGES data corresponds to circle
             IF (p1>0) THEN
                isect3d3(l)=isect3d3(l)+1
             ELSEIF (p1<0) THEN
                isect3d4(l)=isect3d4(l)+1
             END IF
             IF (p2>0) THEN
                isect3d3(l)=isect3d3(l)+1
             ELSEIF (p2<0) THEN
                isect3d4(l)=isect3d4(l)+1
             END IF
             IF (analyzing) THEN
                PRINT *,'Full Circle ','6844'
             END IF
          ELSE
             ! IGES data corresponds to arc with parameter ts1 and ts2 at ends of arc
             IF (geom==0) THEN
                IF (analyzingcircle .AND. tie>0) THEN
                   PRINT *,'p1 second ',ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)- &
                   xi1),ts1,' 6552'
                   PRINT *,'p1 second ',ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)- &
                   xi1),ts2,' 6553'
                   PRINT *,'p1 second ',xi1,yi1,xi2,yi2,xi3,yi3,zi,' 6554'
                   PRINT *,'p1 second ',xp(1,l),xp(2,l),xp(3,l),d(2),d(2)*p1+xp(2,l)- &
                   yi1,d(1)*p1+xp(1,l)-xi1,' 6555'
                END IF
                IF (p1>0 .AND. ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+ &
                xp(1,l)-xi1)<=ts1 .AND. ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)- &
                xi1)>=ts2 .OR. p1>0 .AND. ts1>pi+tol2 &
                .AND. ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)-xi1)+2.0_pr*pi<= &
                ts1 .AND. ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)-xi1)+2.0_pr* &
                pi>=ts2) THEN
                   isect3d3(l)=isect3d3(l)+1
                   IF (analyzingcircle .AND. gtie>0) THEN
                      PRINT *,'p1 second forward ',isect3d3(l),isect3d4(l), &
                      ' 6565'
                      PRINT *,xp(1,l),xp(2,l),xi2,yi2,xi3,yi3,xp(3,l),zi,' 6566'
                   END IF
                ELSEIF (p1<0 &
                     .AND. ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)-xi1)<=ts1 &
                     .AND. ATAN2(d(2)*p1+xp(2,l)-yi1,d(1)*p1+xp(1,l)-xi1)>=ts2) THEN
                   isect3d4(l)=isect3d4(l)+1
                   IF (analyzingcircle .AND. gtie>0) THEN
                      PRINT *,'p1 second backward ',isect3d3(l),isect3d4(l), &
                      ' 6573'
                      PRINT *,xp(1,l),xp(2,l),xi2,yi2,xi3,yi3,xp(3,l),zi,' 6574'
                      PRINT *,xpi(1,l),xpi(2,l),xpi(3,l),' 6575'
                   END IF
                END IF
                IF (analyzingcircle .AND. tie>0) THEN
                   PRINT *,'p2 second ',ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)- &
                   xi1),ts1,' 6579'
                   PRINT *,'p2 second ',ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)- &
                   xi1),ts2,' 6580'
                   PRINT *,'p2 second ',xi1,yi1,xi2,yi2,xi3,yi3,zi,' 6581'
                   PRINT *,'p2 second ',xp(1,l),xp(2,l),xp(3,l),d(2),d(2)*p2+xp(2,l)- &
                   yi1,d(1)*p2+xp(1,l)-xi1,' 6582'
                END IF
                IF (p2>0 .AND. ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+ &
                xp(1,l)-xi1)<=ts1 .AND. ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)- &
                xi1)>=ts2 .OR. p2>0 .AND. ts1>pi+tol2 &
                .AND. ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)-xi1)+2.0_pr*pi<= &
                ts1 .AND. ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)-xi1)+2.0_pr* &
                pi>=ts2) THEN
                   isect3d3(l)=isect3d3(l)+1
                   IF (analyzingcircle .AND. gtie>0) THEN
                      PRINT *,'p2 second forward ',isect3d3(l),isect3d4(l), &
                      ' 6592'
                      PRINT *,xp(1,l),xp(2,l),xi2,yi2,xi3,yi3,xp(3,l),zi,' 6593'
                   END IF
                ELSEIF (p2<0 .AND. ATAN2(d(2)*p2+xp(2,l)-yi1, &
                d(1)*p2+xp(1,l)-xi1)<=ts1 .AND. ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+ &
                xp(1,l)-xi1)>=ts2 .OR. p2<0 .AND. ts1>pi+tol2 &
                .AND. ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)-xi1)+2.0_pr* &
                pi<=ts1 .AND. ATAN2(d(2)*p2+xp(2,l)-yi1,d(1)*p2+xp(1,l)-xi1)+ &
                2.0_pr*pi>=ts2) THEN
                   isect3d4(l)=isect3d4(l)+1
                   IF (analyzingcircle .AND. gtie>0) THEN
                      PRINT *,'p2 second backward ',isect3d3(l),isect3d4(l), &
                      ' 6603'
                      PRINT *,xp(1,l),xp(2,l),xi2,yi2,xi3,yi3,xp(3,l),zi,' 6604'
                   END IF
                END IF
             END IF
          END IF
          xp(1,l)=xp(1,l)
          IF (tie==l) THEN
             EXIT
          END IF
       END IF

       IF (tie==0 .AND. rotation>0 .OR. tie==l .AND. rotation>0) THEN
          thetar=1e8_pr
          Point(1)=xp(1,l)
          Point(2)=xp(2,l)
          Point(3)=xp(3,l)
          taxis = DOT_PRODUCT(Point-axisrotcir(1,:),axisrotcirvec)/ &
          DOT_PRODUCT(axisrotcirvec,axisrotcirvec)
          dist=SQRT(DOT_PRODUCT(Point-(axisrotcir(1,:)+taxis*(axisrotcirvec)), &
          Point-(axisrotcir(1,:)+taxis*(axisrotcirvec))))
          IF (analyzingcircle) PRINT *,'midpointcir = ',(Pc-(axisrotcir(1,:)+ &
          taxisc*(axisrotcirvec)))/ &
          SQRT(DOT_PRODUCT(Pc-(axisrotcir(1,:)+taxisc*(axisrotcirvec)), &
          Pc-(axisrotcir(1,:)+taxisc*(axisrotcirvec))))
          IF (analyzingcircle) PRINT *,'axisrotcir(t) = ',axisrotcir(1,:)+ &
          taxis*(axisrotcirvec)
          IF (analyzingcircle) PRINT *,'axisrotcirvec = ',axisrotcirvec
          Xr=axisrotcir(1,:)+taxis*(axisrotcirvec)+dist*(Pc-(axisrotcir(1,:)+ &
          taxisc*(axisrotcirvec)))/ &
          SQRT(DOT_PRODUCT(Pc-(axisrotcir(1,:)+taxisc*(axisrotcirvec)), &
          Pc-(axisrotcir(1,:)+taxisc*(axisrotcirvec))))

          IF (ABS(DOT_PRODUCT(Xr-axisrotcir(1,:)-taxis*(axisrotcirvec), &
          Point-axisrotcir(1,:)-taxis*(axisrotcirvec))/ &
          (SQRT(DOT_PRODUCT(Xr-axisrotcir(1,:)-taxis*(axisrotcirvec), &
          Xr-axisrotcir(1,:)-taxis*(axisrotcirvec)))* &
          SQRT(DOT_PRODUCT(Point-axisrotcir(1,:)-taxis*(axisrotcirvec), &
          Point-axisrotcir(1,:)-taxis*(axisrotcirvec))))) < 1) THEN
             thetar1=ACOS(DOT_PRODUCT(Xr-axisrotcir(1,:)-taxis*(axisrotcirvec), &
             Point-axisrotcir(1,:)-taxis*(axisrotcirvec))/ &
             (SQRT(DOT_PRODUCT(Xr-axisrotcir(1,:)-taxis*(axisrotcirvec), &
             Xr-axisrotcir(1,:)-taxis*(axisrotcirvec)))* &
             SQRT(DOT_PRODUCT(Point-axisrotcir(1,:)-taxis*(axisrotcirvec), &
             Point-axisrotcir(1,:)-taxis*(axisrotcirvec)))))

             thetar2=-ACOS(DOT_PRODUCT(Xr-axisrotcir(1,:)-taxis*(axisrotcirvec), &
             Point-axisrotcir(1,:)-taxis*(axisrotcirvec))/ &
             (SQRT(DOT_PRODUCT(Xr-axisrotcir(1,:)-taxis*(axisrotcirvec), &
             Xr-axisrotcir(1,:)-taxis*(axisrotcirvec)))* &
             SQRT(DOT_PRODUCT(Point-axisrotcir(1,:)-taxis*(axisrotcirvec), &
             Point-axisrotcir(1,:)-taxis*(axisrotcirvec)))))
          ELSE
             PRINT *,DOT_PRODUCT(Xr-axisrotcir(1,:)-taxis*(axisrotcirvec), &
             Point-axisrotcir(1,:)-taxis*(axisrotcirvec))/ &
             (SQRT(DOT_PRODUCT(Xr-axisrotcir(1,:)-taxis*(axisrotcirvec), &
             Xr-axisrotcir(1,:)-taxis*(axisrotcirvec)))* &
             SQRT(DOT_PRODUCT(Point-axisrotcir(1,:)-taxis*(axisrotcirvec), &
             Point-axisrotcir(1,:)-taxis*(axisrotcirvec))))
             thetar1 =  360.0_pr
             thetar2 = -360.0_pr
          END IF

          OrigPoint=Point
          Point=Xr
          Identity = 0
          Identity(1,1) = 1.0_pr
          Identity(2,2) = 1.0_pr
          Identity(3,3) = 1.0_pr
          RotMat1 = 0
          RotMat1(1,2) = -(R13*wline(1)+R23*wline(2)+R33*wline(3))
          RotMat1(1,3) = (R12*wline(1)+R22*wline(2)+R32*wline(3))
          RotMat1(2,1) = (R13*wline(1)+R23*wline(2)+R33*wline(3))
          RotMat1(2,3) = -(R11*wline(1)+R21*wline(2)+R31*wline(3))
          RotMat1(3,1) = -(R12*wline(1)+R22*wline(2)+R32*wline(3))
          RotMat1(3,2) = (R11*wline(1)+R21*wline(2)+R31*wline(3))
          IF (analyzingcircle) PRINT *,'wlinecir = ',(R11*wline(1)+ &
          R21*wline(2)+R31*wline(3)), &
          (R12*wline(1)+R22*wline(2)+R32*wline(3)), &
          (R13*wline(1)+R23*wline(2)+R33*wline(3))
          RotMat2 = RotMat1
          RotMat1 = Identity + SIN(thetar1)*RotMat1+(1-COS(thetar1))* &
          MATMUL(RotMat1,RotMat1)
          RotMat2 = Identity + SIN(thetar2)*RotMat2+(1-COS(thetar2))* &
          MATMUL(RotMat2,RotMat2)
          RotPoint1=MATMUL(RotMat1,OrigPoint)
          RotPoint2=MATMUL(RotMat2,OrigPoint)
          IF (ABS(DOT_PRODUCT(Point, RotPoint1)/(SQRT(DOT_PRODUCT(Point,Point))* &
          SQRT(DOT_PRODUCT(RotPoint1,RotPoint1)))-1.0_pr)<tol22) THEN
             thetar = thetar1
             IF (thetar < 0) THEN
                thetar = thetar + 2.0_pr*pi
             END IF
          END IF
          IF (analyzingcircle) PRINT *,'dotproduct1 = ',ABS(DOT_PRODUCT(Point, &
          RotPoint1)/(SQRT(DOT_PRODUCT(Point,Point))* &
          SQRT(DOT_PRODUCT(RotPoint1,RotPoint1)))-1.0_pr)
          IF (analyzingcircle) PRINT *,'OrigPoint = ',OrigPoint
          IF (analyzingcircle) PRINT *,'Point = ',Point
          IF (analyzingcircle) PRINT *,'thetas = ',thetar1,thetar2,thetar
          IF (analyzingcircle) PRINT *,RotPoint1
          IF (analyzingcircle) PRINT *,RotMat1
          IF (ABS(DOT_PRODUCT(Point, RotPoint2)/(SQRT(DOT_PRODUCT(Point,Point))* &
          SQRT(DOT_PRODUCT(RotPoint2,RotPoint2)))-1.0_pr)<tol22) THEN
             thetar = thetar2
             IF (thetar < 0) THEN
                thetar = thetar + 2.0_pr*pi
             END IF
          END IF
          IF (analyzingcircle) PRINT *,'dotproduct2 = ',ABS(DOT_PRODUCT(Point, &
          RotPoint2)/(SQRT(DOT_PRODUCT(Point,Point))* &
          SQRT(DOT_PRODUCT(RotPoint2,RotPoint2)))-1.0_pr)
          IF (analyzingcircle) PRINT *,'OrigPoint = ',OrigPoint
          IF (analyzingcircle) PRINT *,'Point = ',Point
          IF (analyzingcircle) PRINT *,'thetas = ',thetar1,thetar2,thetar
          IF (analyzingcircle) PRINT *,RotPoint2
          IF (analyzingcircle) PRINT *,RotMat2
          d=Point-(axisrotcir(1,:)+taxis*(axisrotcirvec))
          negd=-d
          delta=Point-center
          gamma=(DOT_PRODUCT(d,delta))**2-(d(1)**2+d(2)**2+d(3)**2)* &
          ((delta(1)**2+delta(2)**2+delta(3)**2)-(xi2-xi1)**2-(yi2-yi1)**2)
          IF (gamma > 0) THEN
             p1=(DOT_PRODUCT(negd,delta)+((DOT_PRODUCT(d,delta))**2- &
             (d(1)**2+d(2)**2+d(3)**2)*((delta(1)**2+delta(2)**2+delta(3)**2)- &
             (xi2-xi1)**2-(yi2-yi1)**2))**(1.0_pr/2.0_pr))/&
             &(d(1)**2+d(2)**2+d(3)**2)
             p2=(DOT_PRODUCT(negd,delta)-((DOT_PRODUCT(d,delta))**2- &
             (d(1)**2+d(2)**2+d(3)**2)*((delta(1)**2+delta(2)**2+delta(3)**2)- &
             (xi2-xi1)**2-(yi2-yi1)**2))**(1.0_pr/2.0_pr))/&
             &(d(1)**2+d(2)**2+d(3)**2)
             ! IGES data corresponds to circle
             IF (analyzingcircle) THEN
                   PRINT *,'p1 ',ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1), &
                   ts1,' 6262'
                   PRINT *,'p1 ',ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1), &
                   ts2,' 6263'
             END IF
             IF (p1>0 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)>=ts2 &
             .AND. thetar <= rotf .AND. thetar >= rots &
             .OR. p1>0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
             p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr*pi<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar <= rotf .AND. thetar >= rots) THEN
                isect3d(l)=isect3d(l)+1
             ELSEIF (p1<0 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)>=ts2 &
             .AND. thetar <= rotf .AND. thetar >= rots &
             .OR. p1<0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
             p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr*pi<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar <= rotf .AND. thetar >= rots) THEN
                isect3d2(l)=isect3d2(l)+1
                IF (analyzingcircle) THEN
                   PRINT *,'p1 ',isect3d2(l),' 6280'
                   PRINT *,'Xr(1) = ',Xr(1)
                   PRINT *,'Xr(2) = ',Xr(2)
                   PRINT *,'xi2 = ',xi2
                   PRINT *,'yi2 = ',yi2
                   PRINT *,'xi3 = ',xi3
                   PRINT *,'yi3 = ',yi3
                   PRINT *,'Xr(3) = ',Xr(3)
                   PRINT *,zi,' 6281'
                END IF
             END IF
             IF (p1>0 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)>=ts2 &
             .AND. thetar - pi <= rotf .AND. thetar - pi >= rots &
             .OR. p1>0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
             p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr*pi<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar - pi <= rotf .AND. thetar - pi >= rots) THEN
                isect3d2(l)=isect3d2(l)+1
             ELSEIF (p1<0 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)>=ts2 &
             .AND. thetar - pi <= rotf .AND. thetar - pi >= rots &
             .OR. p1<0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
             p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr*pi<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar - pi <= rotf .AND. thetar - pi >= rots) THEN
                isect3d2(l)=isect3d2(l)+1
                IF (analyzingcircle) THEN
                   PRINT *,'p1 ',isect3d2(l),' 6280'
                   PRINT *,'Xr(1) = ',Xr(1)
                   PRINT *,'Xr(2) = ',Xr(2)
                   PRINT *,'xi2 = ',xi2
                   PRINT *,'yi2 = ',yi2
                   PRINT *,'xi3 = ',xi3
                   PRINT *,'yi3 = ',yi3
                   PRINT *,'Xr(3) = ',Xr(3)
                   PRINT *,zi,' 6281'
                END IF
             END IF
             IF (p1>0 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)>=ts2 &
             .AND. thetar + pi <= rotf .AND. thetar + pi >= rots &
             .OR. p1>0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
             p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr*pi<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar + pi <= rotf .AND. thetar + pi >= rots) THEN
                isect3d2(l)=isect3d2(l)+1
             ELSEIF (p1<0 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)>=ts2 &
             .AND. thetar + pi <= rotf .AND. thetar + pi >= rots &
             .OR. p1<0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
             p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr*pi<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar + pi <= rotf .AND. thetar + pi >= rots) THEN
                isect3d2(l)=isect3d2(l)+1
                IF (analyzingcircle) THEN
                   PRINT *,'p1 ',isect3d2(l),' 6280'
                   PRINT *,'Xr(1) = ',Xr(1)
                   PRINT *,'Xr(2) = ',Xr(2)
                   PRINT *,'xi2 = ',xi2
                   PRINT *,'yi2 = ',yi2
                   PRINT *,'xi3 = ',xi3
                   PRINT *,'yi3 = ',yi3
                   PRINT *,'Xr(3) = ',Xr(3)
                   PRINT *,zi,' 6281'
                END IF
             END IF
             IF (analyzingcircle) THEN
                PRINT *,'p2 ',ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1), &
                ts1,' 6283'
                PRINT *,'p2 ',ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1), &
                ts2,' 6284'
             END IF
             IF (p2>0 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)>=ts2 &
             .AND. thetar <= rotf .AND. thetar >= rots &
             .OR. p2>0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
             p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr*pi<=ts1 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar <= rotf .AND. thetar >= rots) THEN
                isect3d(l)=isect3d(l)+1
             ELSEIF (p2<0 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)>=ts2 &
             .AND. thetar <= rotf .AND. thetar >= rots &
             .OR. p2<0 .AND. ts1>pi+tol2 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr*pi<= &
             ts1 .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar <= rotf .AND. thetar >= rots) THEN
                isect3d2(l)=isect3d2(l)+1
                IF (analyzingcircle) THEN
                   PRINT *,'p2 ',isect3d2(l),' 6301'
                   PRINT *,Xr(1),Xr(2),xi2,yi2,xi3,yi3,Xr(3),zi,' 6302'
                END IF
             END IF
             IF (p2>0 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)>=ts2 &
             .AND. thetar - pi <= rotf .AND. thetar - pi >= rots &
             .OR. p2>0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
             p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr*pi<=ts1 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar - pi <= rotf .AND. thetar - pi >= rots) THEN
                isect3d2(l)=isect3d2(l)+1
             ELSEIF (p2<0 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)>=ts2 &
             .AND. thetar - pi <= rotf .AND. thetar - pi >= rots &
             .OR. p2<0 .AND. ts1>pi+tol2 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr*pi<= &
             ts1 .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar - pi <= rotf .AND. thetar - pi >= rots) THEN
                isect3d2(l)=isect3d2(l)+1
                IF (analyzingcircle) THEN
                   PRINT *,'p2 ',isect3d2(l),' 6301'
                   PRINT *,Xr(1),Xr(2),xi2,yi2,xi3,yi3,Xr(3),zi,' 6302'
                END IF
             END IF
             IF (p2>0 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)>=ts2 &
             .AND. thetar + pi <= rotf .AND. thetar + pi >= rots &
             .OR. p2>0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
             p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr*pi<=ts1 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar + pi <= rotf .AND. thetar + pi >= rots) THEN
                isect3d2(l)=isect3d2(l)+1
             ELSEIF (p2<0 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)>=ts2 &
             .AND. thetar + pi <= rotf .AND. thetar + pi >= rots &
             .OR. p2<0 .AND. ts1>pi+tol2 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr*pi<= &
             ts1 .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar + pi <= rotf .AND. thetar + pi >= rots) THEN
                isect3d2(l)=isect3d2(l)+1
                IF (analyzingcircle) THEN
                   PRINT *,'p2 ',isect3d2(l),' 6301'
                   PRINT *,Xr(1),Xr(2),xi2,yi2,xi3,yi3,Xr(3),zi,' 6302'
                END IF
             END IF
          END IF
          d=axisrotcirvec
          negd=-d
          delta=Point-center
          gamma=(DOT_PRODUCT(d,delta))**2-(d(1)**2+d(2)**2+d(3)**2)* &
          ((delta(1)**2+delta(2)**2+delta(3)**2)-(xi2-xi1)**2-(yi2-yi1)**2)
          IF (gamma > 0) THEN
             p1=(DOT_PRODUCT(negd,delta)+((DOT_PRODUCT(d,delta))**2- &
             (d(1)**2+d(2)**2+d(3)**2)*((delta(1)**2+delta(2)**2+delta(3)**2)- &
             (xi2-xi1)**2-(yi2-yi1)**2))**(1.0_pr/2.0_pr))/&
             &(d(1)**2+d(2)**2+d(3)**2)
             p2=(DOT_PRODUCT(negd,delta)-((DOT_PRODUCT(d,delta))**2- &
             (d(1)**2+d(2)**2+d(3)**2)*((delta(1)**2+delta(2)**2+delta(3)**2)- &
             (xi2-xi1)**2-(yi2-yi1)**2))**(1.0_pr/2.0_pr))/&
             &(d(1)**2+d(2)**2+d(3)**2)
             ! IGES data corresponds to circle
             IF (analyzingcircle) THEN
                   PRINT *,'p1 ',ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1), &
                   ts1,' 6262'
                   PRINT *,'p1 ',ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1), &
                   ts2,' 6263'
             END IF
             IF (p1>0 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)>=ts2 &
             .AND. thetar <= rotf .AND. thetar >= rots &
             .OR. p1>0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
             p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr*pi<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar <= rotf .AND. thetar >= rots) THEN
                isect3d3(l)=isect3d3(l)+1
             ELSEIF (p1<0 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)>=ts2 &
             .AND. thetar <= rotf .AND. thetar >= rots &
             .OR. p1<0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
             p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr*pi<=ts1 &
             .AND. ATAN2(d(2)*p1+Xr(2)-yi1,d(1)*p1+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar <= rotf .AND. thetar >= rots) THEN
                isect3d4(l)=isect3d4(l)+1
                IF (analyzingcircle) THEN
                   PRINT *,'p1 ',isect3d4(l),' 6280'
                   PRINT *,'Xr(1) = ',Xr(1)
                   PRINT *,'Xr(2) = ',Xr(2)
                   PRINT *,'xi2 = ',xi2
                   PRINT *,'yi2 = ',yi2
                   PRINT *,'xi3 = ',xi3
                   PRINT *,'yi3 = ',yi3
                   PRINT *,'Xr(3) = ',Xr(3)
                   PRINT *,zi,' 6281'
                END IF
             END IF
             IF (analyzingcircle) THEN
                PRINT *,'p2 ',ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1), &
                ts1,' 6283'
                PRINT *,'p2 ',ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1), &
                ts2,' 6284'
             END IF
             IF (p2>0 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)>=ts2 &
             .AND. thetar <= rotf .AND. thetar >= rots &
             .OR. p2>0 .AND. ts1>pi+tol2 .AND. ATAN2(d(2)* &
             p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr*pi<=ts1 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar <= rotf .AND. thetar >= rots) THEN
                isect3d3(l)=isect3d3(l)+1
             ELSEIF (p2<0 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)<=ts1 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)>=ts2 &
             .AND. thetar <= rotf .AND. thetar >= rots &
             .OR. p2<0 .AND. ts1>pi+tol2 &
             .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr*pi<= &
             ts1 .AND. ATAN2(d(2)*p2+Xr(2)-yi1,d(1)*p2+Xr(1)-xi1)+2.0_pr* &
             pi>=ts2 .AND. thetar <= rotf .AND. thetar >= rots) THEN
                isect3d4(l)=isect3d4(l)+1
                IF (analyzingcircle) THEN
                   PRINT *,'p2 ',isect3d4(l),' 6301'
                   PRINT *,Xr(1),Xr(2),xi2,yi2,xi3,yi3,Xr(3),zi,' 6302'
                END IF
             END IF
          END IF
       END IF
    END DO
    IF (analyzingcircle) THEN
       PRINT *,'6808 ',xi1,yi1,xi2,yi2,xi3,yi3
       PRINT *,'6809 ',ts2,ts1
       DO l = 1, n
          IF( isect3d(l) > 0 ) THEN
             PRINT *,'6810 ',isect3d(l),isect3d2(l),isect3d3(l),isect3d4(l),l
          END IF
       END DO
    END IF

! 101 FORMAT (A80)
! 103 FORMAT (F30.12,1x,F30.12)
 END SUBROUTINE cirarc

!-------------------------------------------------------------------------------------
  ! reads the file into the memory
 SUBROUTINE read_into_memory (filename)
    CHARACTER*(*), INTENT(IN) :: filename
    CHARACTER*80 :: r
    INTEGER :: num_data, num_par
    INTEGER :: i, par_i, current_par_index

    num_data = 0
    num_par = 0
    i=0
    OPEN (UNIT=11,FILE=TRIM(filename),ERR=123)
    DO                                                      ! count the lines
       READ (UNIT=11, FMT='(A80)', END=124) r
       IF (r(73:73)=='D') num_data = num_data + 1
       IF (r(73:73)=='P') THEN
          num_par = num_par + 1
          READ (r(65:72),*) par_i
!          PRINT *, r(65:72), par_i
       END IF
    END DO

124 ALLOCATE (data_lines(num_data), par_lines(num_par))     !allocate
    ALLOCATE (table(par_i))
    WRITE (inoroutdata(1)%l,FMT='(I2,1X,I2,1X,I2,1X,I2,1X,I7,1X,E16.9,1X, &
    & E16.9)') 0,0,0,0,0,0.0,0.0
    data_lines_size = num_data
    par_lines_size = num_par
    table_size = par_i

    REWIND (11)                                             ! read into memory
    num_data = 1
    num_par = 1
    current_par_index = -1
    DO
       READ (UNIT=11, FMT='(A)', END=125) r
       IF (r(73:73)=='D') THEN
          data_lines(num_data)%l = r
          num_data = num_data + 1
       END IF

       IF (r(73:73)=='P') THEN
          READ (r(65:72),*) i
          IF (i.NE.current_par_index) THEN
             current_par_index = current_par_index + 2
             table(current_par_index) = num_par
          END IF
          par_lines(num_par)%l = r
          num_par = num_par + 1
       END IF

    END DO
125 CLOSE (11)
    num_data = num_data - 1
    num_par = num_par - 1
    RETURN

123 PRINT *, 'file not found:', TRIM(filename)

 END SUBROUTINE read_into_memory

!-------------------------------------------------------------------------------------
 SUBROUTINE clean_the_memory
    DEALLOCATE (data_lines,par_lines,table)
 END SUBROUTINE clean_the_memory

!-------------------------------------------------------------------------------------

END MODULE threedobject
