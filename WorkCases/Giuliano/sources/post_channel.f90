      PROGRAM POST_CHANNEL

      INTEGER, PARAMETER :: n_var_loc = 50

      character (len=7)  res_path
      character (len=33) file_gen

      CHARACTER (LEN=256) :: plane_filename, data_filename

!!!      INTEGER, PARAMETER :: n_x = 384, n_z = 256      ! J = 6
      INTEGER, PARAMETER :: n_x = 768, n_z = 512      ! J = 7

      INTEGER, PARAMETER :: LOCAL_UNIT = 12
      INTEGER, PARAMETER :: n_size = n_x*n_z
      INTEGER, PARAMETER :: n_planes = 41

      INTEGER, PARAMETER :: n_loc = n_x*(n_z+1)
      INTEGER, PARAMETER :: dim = 3

      REAL, DIMENSION(n_x,n_z)             :: X, Y, Z
      REAL, DIMENSION(n_x,n_z,n_var_loc)   :: F

      REAL, DIMENSION(n_planes,n_var_loc)  :: F_p
      REAL, DIMENSION(n_planes)            :: Y_p, U

      REAL :: mu_w, mu_w_ref, kk_w

      ! results by Coleman et al. 
      REAL, DIMENSION(119) :: y_c
      REAL, DIMENSION(1:7,119) :: cole

      ! constant parameters
      Pr = 0.72
      Cp = 3.5
      WRITE(*,*) 'Re='
      READ(*,*) Re
!!      WRITE(*,*) 'J = 6,  Re=', Re
      WRITE(*,*) 'J = 7,  Re=', Re

      ! results path
      res_path = 'results/' 
      IF ( Re == 3000 ) THEN
         res_path = 'Re3000/' 
      ELSEIF ( Re == 4880 ) THEN
         res_path = 'Re4880/' 
      END IF

      file_gen = 'channel_post.'
      iwrite = 1000 + 1

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! 00  Y
! 01  Density_rho         
! 02  X_Momentum         
! 03  Y_Momentum         
! 04  Z_Momentum         
! 05  E_Total            
! 06  XCoord             
! 07  YCoord             
! 08  ZCoord             
! 09  Temperature        
! 10  Pressure           
! 11  J11                
! 12  J12                
! 13  J13                
! 14  J21                
! 15  J22                
! 16  J23                
! 17  J31                
! 18  J32                
! 19  J33                
! 20  MagVort            
! 21  ComVort_1          
! 22  ComVort_2          
! 23  ComVort_3          
! 24  Density_rho_AVG    
! 25  X_Momentum_AVG     
! 26  Y_Momentum_AVG    
! 27  Z_Momentum_AVG    
! 28  E_Total_AVG       
! 29  Density_rho_FLT_RMS
! 30  X_Momentum_FLT    
! 31  Y_Momentum_FLT    
! 32  Z_Momentum_FLT   
! 33  X_Velocity_FLT_RMS
! 34  E_Total_FLT_RMS 
! 35  Pressure_AVG    
! 36  Pressure_FLT_RMS 
! 37  Temperature_AVG 
! 38  Temperature_FLT_RMS
! 39  Temp-YVEL_FLT_COV 
! 40  Temp-XVEL_FLT_COV
! 41  XX_Stress_AVG  
! 42  XY_Stress_AVG 
! 43  YY_Stress_AVG 
! 44  XZ_Stress_AVG 
! 45  YZ_Stress_AVG 
! 46  ZZ_Stress_AVG 
! 47  Mu_turb      
! 48  kk_turb     
! 49  Mu_ratio   
! 50  Kappa_ratio

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      ! read & write data plane by plane
      DO i_plane = 2 + 1, 2 + n_planes

         WRITE(plane_filename,'(A,I4.4,A,I4.4,A)') TRIM(res_path)//TRIM(file_gen),iwrite,'_plane_', i_plane,'.dat'
         PRINT*,' ................................................. '
         PRINT*,' ................................................. '
         PRINT*,'reading from ... ', plane_filename

         OPEN (LOCAL_UNIT , FILE = plane_filename, FORM='formatted', STATUS='unknown')
         OPEN (11 , FILE = res_path//'channel.dat', FORM='formatted', STATUS='unknown')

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
      OPEN (11 , FILE = res_path//'profiles.dat', FORM='formatted', STATUS='unknown')
      OPEN (12 , FILE = res_path//'veloc.dat'   , FORM='formatted', STATUS='unknown')
      OPEN (13 , FILE = res_path//'stress.dat'  , FORM='formatted', STATUS='unknown')
      OPEN (14 , FILE = res_path//'flt-var.dat' , FORM='formatted', STATUS='unknown')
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

      ! half channel
      ! write data:  1 + n_var_loc = 51
      OPEN (11 , FILE = res_path//'half_profiles.dat', FORM='formatted', STATUS='unknown')
      OPEN (12 , FILE = res_path//'half_veloc.dat'   , FORM='formatted', STATUS='unknown')
      OPEN (13 , FILE = res_path//'half_stress.dat'  , FORM='formatted', STATUS='unknown')
      OPEN (14 , FILE = res_path//'half_flt-var.dat' , FORM='formatted', STATUS='unknown')
      DO i_plane = 2 + (n_planes+1)/2, 2 + n_planes
          j1 = i_plane - 2
          j2 = n_planes-j1+1
          print*, 'j1 and j2=',j1,j2
          IF (Re==3000) j=j1
          IF (Re==4880) j=j2
          WRITE(11, FMT='(51(E12.5,2X))') Y_p(j), 0.5*(ABS(F_p(j1,1:n_var_loc)) + ABS(F_p(j2,1:n_var_loc)))
          WRITE(12, FMT='( 4(E12.5,2X))') Y_p(j), 0.5*(F_p(j1,25:27)/F_p(j1,24) + F_p(j2,25:27)/F_p(j2,24))
          WRITE(13, FMT='( 7(E12.5,2X))') Y_p(j), (ABS(F_p(j1,41:46))+ABS(F_p(j2,41:46)))/(F_p(j1,24)+F_p(j2,24))
          WRITE(14, FMT='( 6(E12.5,2X))') Y_p(j), 0.5*(F_p(j1,29)**2+F_p(j2,29)**2), &
                                                  0.5*(F_p(j1,33)**2+F_p(j2,33)**2), &
                                                  0.5*(F_p(j1,34)**2+F_p(j2,34)**2), &
                                                  0.5*(F_p(j1,36)**2+F_p(j2,36)**2), &
                                                  0.5*(F_p(j1,38)**2+F_p(j2,38)**2)
      END DO
      CLOSE (11)
      CLOSE (12)
      CLOSE (13)
      CLOSE (14)


      STOP


      !
      ! Half profiles from Coleman-1:
      ! <rho>          <p>            <T>            <u>            <v>            <w>            <mu>
      !
      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-1.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-1.dat', FORM='formatted', STATUS='unknown')
      END IF
      ncol = 7
      DO j = 1, 119
          READ(11,*) y_c(j), cole(1:ncol,j)
      END DO
      CLOSE (11)

      DO j = 1, 59
      DO i = 1, ncol
        cole(i,j) = 0.5*( cole(i,j) + cole(i,120-j) )
      END DO
      END DO

      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-1_half.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-1_half.dat', FORM='formatted', STATUS='unknown')
      END IF
      DO j = 1, 59
          IF (Re==3000) j1=j
          IF (Re==4880) j1=120-j
          WRITE(11, FMT='(8(E12.5,2X))')  y_c(j1), cole(1:ncol,j1)
      END DO
          WRITE(11, FMT='(8(E12.5,2X))')  y_c(60), cole(1:ncol,60)
      CLOSE (11)

      !
      ! Half profiles from Coleman-2:
      ! <rho.T>/<rho>    <rho.u>/<rho>    <rho.v>/<rho>    <rho.w>/<rho>
      !
      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-2.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-2.dat', FORM='formatted', STATUS='unknown')
      END IF
      ncol = 4
      DO j = 1, 119
        READ(11,*) y_c(j), cole(1:ncol,j)
      END DO
      CLOSE (11)

      DO j = 1, 59
      DO i = 1, ncol
        cole(i,j) = 0.5*( cole(i,j) + cole(i,120-j) )
      END DO
      END DO

      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-2_half.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-2_half.dat', FORM='formatted', STATUS='unknown')
      END IF
      DO j = 1, 59
          IF (Re==3000) j1=j
          IF (Re==4880) j1=120-j
          WRITE(11, FMT='(5(E12.5,2X))')  y_c(j1), cole(1:ncol,j1)
      END DO
          WRITE(11, FMT='(5(E12.5,2X))')  y_c(60), cole(1:ncol,60)
      CLOSE (11)

      !
      ! Half profiles from Coleman-3: 
      ! <T">             <u">             <v">             <w">
      !
      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-3.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-3.dat', FORM='formatted', STATUS='unknown')
      END IF
      ncol = 4
      DO j = 1, 119
          READ(11,*) y_c(j), cole(1:ncol,j)
      END DO
      CLOSE (11)

      DO j = 1, 59
      DO i = 1, ncol
        cole(i,j) = 0.5*( ABS(cole(i,j)) + ABS(cole(i,120-j)) )
      END DO
      END DO

      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-3_half.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-3_half.dat', FORM='formatted', STATUS='unknown')
      END IF
      DO j = 1, 59
          IF (Re==3000) j1=j
          IF (Re==4880) j1=120-j
          WRITE(11, FMT='(5(E12.5,2X))')  y_c(j1), cole(1:ncol,j1)
      END DO
          WRITE(11, FMT='(5(E12.5,2X))')  y_c(60), cole(1:ncol,60)
      CLOSE (11)

      !
      ! Half profiles from Coleman-4:
      ! <u'u'>            <v'v'>            <w'w'>            <u'v'>            <T'T'>            <v'T'>
      !
      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-4.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-4.dat', FORM='formatted', STATUS='unknown')
      END IF
      ncol = 6
      DO j = 1, 119
          READ(11,*) y_c(j), cole(1:ncol,j)
      END DO
      CLOSE (11)

      DO j = 1, 59
      DO i = 1, ncol
        cole(i,j) = 0.5*( ABS(cole(i,j)) + ABS(cole(i,120-j)) )
      END DO
      END DO

      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-4_half.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-4_half.dat', FORM='formatted', STATUS='unknown')
      END IF
      DO j = 1, 59
          IF (Re==3000) j1=j
          IF (Re==4880) j1=120-j
          WRITE(11, FMT='(7(E12.5,2X))')  y_c(j1), cole(1:ncol,j1)
      END DO
          WRITE(11, FMT='(7(E12.5,2X))')  y_c(60), cole(1:ncol,60)
      CLOSE (11)

      !
      ! Half profiles from Coleman-5:
      ! <rho.u"u">/<rho>  <rho.v"v">/<rho>  <rho.w"w">/<rho>  <rho.u"v">/<rho>  <rho.T"T">/<rho>  <rho.v"T">/<rho>
      !
      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-5.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-5.dat', FORM='formatted', STATUS='unknown')
      END IF
      ncol = 6
      DO j = 1, 119
          READ(11,*) y_c(j), cole(1:ncol,j)
      END DO
      CLOSE (11)

      DO j = 1, 59
      DO i = 1, ncol
        cole(i,j) = 0.5*( ABS(cole(i,j)) + ABS(cole(i,120-j)) )
      END DO
      END DO

      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-5_half.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-5_half.dat', FORM='formatted', STATUS='unknown')
      END IF
      DO j = 1, 59
          IF (Re==3000) j1=j
          IF (Re==4880) j1=120-j
          WRITE(11, FMT='(7(E12.5,2X))')  y_c(j1), cole(1:ncol,j1)
      END DO
          WRITE(11, FMT='(7(E12.5,2X))')  y_c(60), cole(1:ncol,60)
      CLOSE (11)

      !
      ! Half profiles from Coleman-6:
      ! <rho'u'u'>/<rho>  <rho'v'v'>/<rho>  <rho'w'w'>/<rho>  <rho'u'v'>/<rho>  <rho'T'T'>/<rho>  <rho'v'T'>/<rho>
      !
      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-6.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-6.dat', FORM='formatted', STATUS='unknown')
      END IF
      ncol = 6
      DO j = 1, 119
          READ(11,*) y_c(j), cole(1:ncol,j)
      END DO
      CLOSE (11)

      DO j = 1, 59
      DO i = 1, ncol
        cole(i,j) = 0.5*( ABS(cole(i,j)) + ABS(cole(i,120-j)) )
      END DO
      END DO

      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-6_half.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-6_half.dat', FORM='formatted', STATUS='unknown')
      END IF
      DO j = 1, 59
          IF (Re==3000) j1=j
          IF (Re==4880) j1=120-j
          WRITE(11, FMT='(7(E12.5,2X))')  y_c(j1), cole(1:ncol,j1)
      END DO
          WRITE(11, FMT='(7(E12.5,2X))')  y_c(60), cole(1:ncol,60)
      CLOSE (11)

      !
      ! Half profiles from Coleman-7:
      ! <u"u">            <v"v">            <w"w">            <u"v">            <T"T">            <v"T">
      !
      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-7.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-7.dat', FORM='formatted', STATUS='unknown')
      END IF
      ncol = 6
      DO j = 1, 119
          READ(11,*) y_c(j), cole(1:ncol,j)
      END DO
      CLOSE (11)

      DO j = 1, 59
      DO i = 1, ncol
        cole(i,j) = 0.5*( ABS(cole(i,j)) + ABS(cole(i,120-j)) )
      END DO
      END DO

      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-7_half.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-7_half.dat', FORM='formatted', STATUS='unknown')
      END IF
      DO j = 1, 59
          IF (Re==3000) j1=j
          IF (Re==4880) j1=120-j
          WRITE(11, FMT='(7(E12.5,2X))')  y_c(j1), cole(1:ncol,j1)
      END DO
          WRITE(11, FMT='(7(E12.5,2X))')  y_c(60), cole(1:ncol,60)
      CLOSE (11)




      STOP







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

      OPEN (11 , FILE = res_path//'VD_profile.dat', FORM='formatted', STATUS='unknown')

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
      ! Van Driest transformed mean streamwise velocity profile by Coleman
      !

      Retau = 221.6
      dtau = 1.0/Retau
      rho_w = 0.5*(cole(1,1)+cole(1,119))
      utau = Retau*mu_w/rho_w
      print*, 'rho_w=', rho_w, 'dtau=', dtau, 'utau=', utau

      OPEN (11 , FILE = res_path//'VD_profile_COLEMAN.dat', FORM='formatted', STATUS='unknown')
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





      END PROGRAM POST_CHANNEL
