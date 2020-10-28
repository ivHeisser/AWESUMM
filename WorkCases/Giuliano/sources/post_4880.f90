      PROGRAM POST_CHANNEL

      INTEGER, PARAMETER :: n_var_loc = 50

      character (len=8)  res_path
      character (len=33) file_gen

      CHARACTER (LEN=256) :: plane_filename, data_filename

      INTEGER, PARAMETER :: LOCAL_UNIT = 12
      INTEGER, PARAMETER :: n_x = 384
      INTEGER, PARAMETER :: n_z = 256
      INTEGER, PARAMETER :: n_size = n_x*n_z
      INTEGER, PARAMETER :: n_planes = 41

      INTEGER, PARAMETER :: n_loc = n_x*(n_z+1)
      INTEGER, PARAMETER :: dim = 3

      REAL, DIMENSION(n_x,n_z)             :: X, Y, Z
      REAL, DIMENSION(n_x,n_z,n_var_loc)   :: F

      REAL, DIMENSION(n_planes,n_var_loc)  :: F_p
      REAL, DIMENSION(n_planes)            :: Y_p, U

      REAL :: mu_w, mu_w_ref, kk_w

      ! data by Coleman et al. 
      REAL, DIMENSION(119) :: y_c
      REAL, DIMENSION(1:7,119) :: cole

      ! constant parameters
      Pr = 0.72
      Cp = 3.5
      WRITE(*,*) 'Re='
      READ(*,*) Re
      WRITE(*,*) 'Re=', Re

      ! path
      res_path = 'Re4880/' 
      res_path = 'results/' 

      file_gen = 'channel_AMD67NCS_R3000_M1p5_OSN.'
      iwrite = 4625 + 1

      file_gen = 'channel_post.'
      iwrite = 1000 + 1

      ! read & write data plane by plane
      DO i_plane = 2 + 1, 2 + n_planes

         WRITE(plane_filename,'(A,I4.4,A,I4.4,A)') TRIM(res_path)//TRIM(file_gen),iwrite,'_plane_', i_plane,'.dat'
         PRINT*,' ................................................. '
         PRINT*,' ................................................. '
         PRINT*,'reading from ... ', plane_filename

! 1:1           X,           Y ,            Z, 
! 2:9   ( 1: 8) Density_rho , X_Momentum  , Y_Momentum  , Z_Momentum  , E_Total     , XCoord      , YCoord      , ZCoord    
! 10:20 ( 9:19) Temperature , Pressure    , J11    , J12    , J13    , J21    , J22    , J23    , J31   , J32    , J33 
! 21:30 (20:29) MagVort, ComVort_1 , ComVort_2 , ComVort_3 , Density_rho_A, X_Momentum_A, Y_Momentum_A, Z_Momentum_A, E_Total_AVG, Density_rho_FLT_RMS, 
! 31:33 (30:32) X_Momentum_FLT, Y_Momentum_FLT, Z_Momentum_FLT, 
! 34:39 (33:38) X_Velocity_FLT_RMS,  E_Total_FLT_RMS, Pressure_AVG, Pressure_FLT, Temperature_, Temperature_, 
! 40:41 (39:40) Temp-YVEL_FLT_COV, Temp-XVEL_FLT_COV,
! 42:49 (41:48) XX_Stress_AV, XY_Stress_AV, YY_Stress_AV, XZ_Stress_AV, YZ_Stress_AV, ZZ_Stress_AV, Mu_turb, kk_turb

         OPEN (LOCAL_UNIT , FILE = plane_filename, FORM='formatted', STATUS='unknown')
         OPEN (11 , FILE = 'data/channel.dat', FORM='formatted', STATUS='unknown')

         ! read & write data:  3 + n_var_loc = 53
         DO i = 1, n_x
         DO k = 1, n_z
            READ(LOCAL_UNIT, FMT='(53(E12.5,2X))') X(i,k), Y(i,k), Z(i,k), F(i,k,1:n_var_loc) 
            WRITE(11       , FMT='(53(E12.5,2X))') X(i,k), Y(i,k), Z(i,k), F(i,k,1:n_var_loc)
         END DO
         END DO

         CLOSE (11)
         CLOSE (LOCAL_UNIT)

         ! average on the j-th plane
         j = i_plane - 2

         F_p(j,1:n_var_loc) = 0.0
         DO i = 1, n_x
         DO k = 1, n_z
            F_p(j,1:n_var_loc) = F_p(j,1:n_var_loc) + F(i,k,1:n_var_loc)
         END DO
         END DO
         F_p(j,1:n_var_loc)  =  F_p(j,1:n_var_loc)/FLOAT(n_size)

         Y_p(j) = F_p(j,7)
         print*, 'j=', j,'y=', Y_p(j), 'yw=', 1-ABS(Y_p(j))
         WRITE(*, FMT='(10(E12.5,2X))') F_p(j, 1:10)
         WRITE(*, FMT='(10(E12.5,2X))') F_p(j,11:20)
         WRITE(*, FMT='(10(E12.5,2X))') F_p(j,21:30)
         WRITE(*, FMT='(10(E12.5,2X))') F_p(j,31:40)
         WRITE(*, FMT='(10(E12.5,2X))') F_p(j,41:50)      ! n_var_loc
         PRINT*,' ................................................. '

      END DO

      ! non-dimensionalization
!      mu_w_ref = 1.81E-5 
!      F_p(1:n_planes,49) =  F_p(1:n_planes,47)*Re         ! mu_t/mu_w
!      F_p(1:n_planes,50) =  F_p(1:n_planes,48)*Re*Pr/Cp   ! kk_t/kk_w

      ! write data:  1 + n_var_loc = 51
      OPEN (11 , FILE = 'data/profiles.dat', FORM='formatted', STATUS='unknown')
      OPEN (12 , FILE = 'data/veloc.dat'   , FORM='formatted', STATUS='unknown')
      OPEN (13 , FILE = 'data/stress.dat'  , FORM='formatted', STATUS='unknown')
      OPEN (14 , FILE = 'data/flt-var.dat' , FORM='formatted', STATUS='unknown')
      DO i_plane = 3, 2 + n_planes
          j = i_plane - 2
          WRITE(11, FMT='(51(E12.5,2X))') Y_p(j), F_p(j,1:n_var_loc)
          WRITE(12, FMT='( 4(E12.5,2X))') Y_p(j), F_p(j,25:27)/F_p(j,24)
          WRITE(13, FMT='( 7(E12.5,2X))') Y_p(j), F_p(j,41:46)/F_p(j,24)
          WRITE(14, FMT='( 6(E12.5,2X))') Y_p(j), F_p(j,29)**2, F_p(j,33)**2, F_p(j,34)**2, F_p(j,36)**2, F_p(j,38)**2
!          WRITE(14, FMT='( 6(E12.5,2X))')(1.0-Y_p(j))/4.83E-3, F_p(j,29), F_p(j,33), F_p(j,34), F_p(j,36), F_p(j,38)
      END DO
      CLOSE (11)
      CLOSE (12)
      CLOSE (13)
      CLOSE (14)

      rho_w = 0.5*(F_p(1,24)+F_p(n_planes,24))
      mu_w = 1./Re
      kk_w = mu_w*Cp/Pr
      print*, 'rho_w=', rho_w, 'mu_w=', mu_w, 'kk_w=', mu_w*Cp/Pr

      ! write data:  1 + n_var_loc = 51
      OPEN (11 , FILE = 'data/half_profiles.dat', FORM='formatted', STATUS='unknown')
      DO i_plane = 2 + (n_planes+1)/2, 2 + n_planes
          j1 = i_plane - 2
          j2 = n_planes-j1+1
          print*, 'j1 and j2=',j1,j2
!          WRITE(11, FMT='(51(E12.5,2X))')  Y_p(j1),  0.5*(F_p(j1,1:n_var_loc) + F_p(j2,1:n_var_loc))
          WRITE(11, FMT='(51(E12.5,2X))')  Y_p(j2),  0.5*(F_p(j1,1:n_var_loc) + F_p(j2,1:n_var_loc))
      END DO
      CLOSE (11)

      OPEN (11 , FILE = 'data/half_stress.dat', FORM='formatted', STATUS='unknown')
      DO i_plane = 2 + (n_planes+1)/2, 2 + n_planes
          j1 = i_plane - 2
          j2 = n_planes-j1+1
          print*, 'j1 and j2=',j1,j2
!          WRITE(11, FMT='( 7(E12.5,2X))')  Y_p(j1), (F_p(j1,41:46)+F_p(j2,41:46))/(F_p(j1,24)+F_p(j2,24))
          WRITE(11, FMT='( 7(E12.5,2X))')  Y_p(j2), (F_p(j1,41:46)+F_p(j2,41:46))/(F_p(j1,24)+F_p(j2,24))
      END DO
      CLOSE (11)

      ! Van Driest transformed mean streamwise velocity profile

      U(1:n_planes) = F_p(1:n_planes,25)/F_p(1:n_planes,24)
 
      WRITE(*,*) 'Retau='
      READ(*,*) Retau
      WRITE(*,*) 'Retau=', Retau

      utau = Retau*mu_w/rho_w
      dtau = 1.0/Retau
      print*, 'dtau=', dtau, 'utau=', utau
      pause 

      ! half-channel
      DO j = 1, n_planes/2
        j2 = n_planes-j+1
        U(j) = 0.5*(U(j) + U(j2))
        F_p(j,24) = 0.5*(F_p(j,24) + F_p(j2,24))
      END DO

      OPEN (11 , FILE = 'data/VD_profile.dat', FORM='formatted', STATUS='unknown')

      DO j = 1, n_planes/2 + 1

        Uplus = U(j)/utau
        print*, 'j=', j,'y=', 1.0-Y_p(j), 'y-plus=', (1.0-Y_p(j))/dtau
        print*, 'U(j)=', U(j), 'Uplus(j)=', Uplus
 
        i = 1
        Uplus_VD = 0.0

        DO WHILE ( i .LT. (n_planes/2+1) .AND. (U(i)/utau) .LT. Uplus )
           
          print*, 'U+(i) U+(i+1) Uplus', U(i)/utau, U(i+1)/utau, Uplus

          Uplus_VD = Uplus_VD + 0.5 * ( SQRT(F_p(i,24)/rho_w) + SQRT(F_p(i+1,24)/rho_w) ) * (U(i+1)-U(i))/utau

          i = i + 1

        END DO

        WRITE(11, FMT='(3(E12.5,2X))')  (1.0-Y_p(j))/dtau, Uplus_VD, Uplus

      END DO

      CLOSE (11)

      !
      ! Half profiles from Coleman
      !
!      OPEN (11, FILE = 'data/coleman-1.dat', FORM='formatted', STATUS='unknown')
      OPEN (11, FILE = 'data/coleman_2-1.dat', FORM='formatted', STATUS='unknown')
      DO j = 1, 119
          READ(11,*) y_c(j), cole(1:7,j)
          WRITE(*,*) y_c(j), cole(1:7,j)
      END DO
      CLOSE (11)


!      OPEN (11, FILE = 'data/coleman-1-half.dat', FORM='formatted', STATUS='unknown')
      OPEN (11, FILE = 'data/coleman_2-1-half.dat', FORM='formatted', STATUS='unknown')
      DO j = 1, 59
      DO i = 1, 7
        cole(i,j) = 0.5*( cole(i,j) + cole(i,120-j) )
!        WRITE(11, FMT='(8(E12.5,2X))')  y_c(j), cole(1:7,j)
        WRITE(11, FMT='(8(E12.5,2X))')  y_c(120-j), cole(1:7,j)
      END DO
      END DO
      CLOSE (11)

      !
      ! Half profiles for stresses from Coleman
      !
!      OPEN (11, FILE = 'data/coleman-4.dat', FORM='formatted', STATUS='unknown')
      OPEN (11, FILE = 'data/coleman_2-4.dat', FORM='formatted', STATUS='unknown')
      DO j = 1, 119
          READ(11,*) y_c(j), cole(1:6,j)
          WRITE(*,*) y_c(j), cole(1:6,j)
      END DO
      CLOSE (11)

!      OPEN (11, FILE = 'data/coleman-4-half.dat', FORM='formatted', STATUS='unknown')
      OPEN (11, FILE = 'data/coleman_2-4-half.dat', FORM='formatted', STATUS='unknown')
      DO j = 1, 59
      DO i = 1, 6
        cole(i,j) = 0.5*( cole(i,j) + cole(i,120-j) )
!        WRITE(11, FMT='(7(E12.5,2X))')  y_c(j), cole(1:6,j)
        WRITE(11, FMT='(7(E12.5,2X))')  y_c(120-j), cole(1:6,j)
      END DO
      END DO
      CLOSE (11)



      STOP




      !
      ! Van Driest transformed mean streamwise velocity profile by Coleman
      !

      Retau = 221.6
      dtau = 1.0/Retau
      rho_w = 0.5*(cole(1,1)+cole(1,119))
      utau = Retau*mu_w/rho_w
      print*, 'rho_w=', rho_w, 'dtau=', dtau, 'utau=', utau

      OPEN (11 , FILE = 'data/VD_profile_COLEMAN.dat', FORM='formatted', STATUS='unknown')
      DO j = 1, 60

        Uplus = cole(4,j)/utau
!        print*, 'j=', j,'y=', 1+y_c(j), 'y-plus=', (1+y_c(j))/dtau
!        print*, 'U(j)=', cole(4,j), 'Uplus(j)=', Uplus

        i = 1
        Uplus_VD = 0.0

        DO WHILE ( i .LT. 60 .AND. (cole(4,i)/utau) .LT. Uplus )

          print*, 'U+(i) Uplus U+(i+1)', i,cole(4,i)/utau, Uplus, cole(4,i+1)/utau

          Uplus_VD = Uplus_VD + 0.5 * ( SQRT( cole(1,i)/rho_w ) +  &
                      SQRT( cole(1,i+1)/rho_w ) ) * (cole(4,i+1)-cole(4,i))/utau

          i = i + 1

        END DO

        WRITE(11, FMT='(4(E12.5,2X))') (1+y_c(j))/dtau, Uplus_VD, 1+y_c(j), Uplus

      END DO

      CLOSE (11)

      ! Variances by Coleman
!      OPEN (11, FILE = 'data/coleman-4.dat', FORM='formatted', STATUS='unknown')
!      DO j = 1, 119
!          READ(11,*) cole(1:7,j)
!          WRITE(*,*) cole(1:7,j)
!      END DO
!      CLOSE (11)
!
!      OPEN (12 , FILE = 'data/RMS_COLEMAN.dat', FORM='formatted', STATUS='unknown')
!      DO j = 1, 119
!          WRITE(12, FMT='(2(E12.5,2X))') cole(1,j), SQRT(cole(6,j))
!      END DO
!      CLOSE (12)

      END PROGRAM POST_CHANNEL
