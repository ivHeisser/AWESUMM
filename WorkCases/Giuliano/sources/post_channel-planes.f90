      PROGRAM POST_CHANNEL_AMD

      INTEGER, PARAMETER :: n_var_loc = 56  ! 50 + 6 Stress_AVG_MDL
      INTEGER, PARAMETER :: n_planes = 51   ! n_additional_planes - 2

      character (len=11) res_path
      character (len=33) file_gen

      CHARACTER (LEN=256) :: plane_filename, data_filename

      !
      ! AMD
      !
      INTEGER, PARAMETER :: n_x = 96, n_z = 96      ! planes at J = 5
      !!!INTEGER, PARAMETER :: n_x = 192, n_z = 192      ! planes at J = 6

      INTEGER, PARAMETER :: LOCAL_UNIT = 20
      INTEGER, PARAMETER :: n_size = n_x*n_z

      INTEGER, PARAMETER :: n_loc = n_x*(n_z+1)
      INTEGER, PARAMETER :: dim = 3

      INTEGER, PARAMETER :: init_time = 33
      INTEGER, PARAMETER :: n_times = 2

      REAL, DIMENSION(n_x,n_z)             :: X, Y, Z
      REAL, DIMENSION(n_x,n_z,n_var_loc)   :: F
      REAL, DIMENSION(n_planes,n_times,n_x,n_z,n_var_loc) :: F_time

      REAL, DIMENSION(n_planes,n_var_loc)  :: F_p
      REAL, DIMENSION(n_planes,3)          :: F_p_vel
      REAL, DIMENSION(n_planes)            :: Y_p, U
      REAL, DIMENSION(n_planes,6)          :: ReyStrTot, ReyStrTot2
      REAL, DIMENSION(n_planes,9)          :: AddStats

      REAL, DIMENSION(n_planes/2+1)        :: ypl, upl, Yplus, DYplus

      REAL :: mu_w, mu_w_ref, kk_w, avg1, avg2

      ! data by Coleman et al. 
      REAL, DIMENSION(119) :: y_c, y_c1
      REAL, DIMENSION(60) :: ypl_c, upl_c, Yplus_c, DYplus_c
      REAL, DIMENSION(1:8,119) :: cole, cole1

      ! constant parameters
      amach = 1.5
      gamma = 1.4
      F_compress = 1/(gamma*amach**2)
      WRITE(*,*) 'F_compress=', F_compress
      Pr = 0.72
      Cp = 3.5
      WRITE(*,*) 'Re='
      !READ(*,*) Re
      Re = 3000
      WRITE(*,*) 'Re=', Re
      !IF ( n_x == 384 .AND. n_z == 256 ) THEN
      !  WRITE(*,*) 'J = 6,  mesh points:', n_x, n_z
      !ELSEIF ( n_x == 768 .AND. n_z == 512 ) THEN
      !  WRITE(*,*) 'J = 7,  mesh points:', n_x, n_z
      !END IF

      ! user-defined i2
      Retau_top = 237
      utau_top = 0.052
      Retau_btm = 160
      utau_btm = 0.070


      ! results path
      IF ( Re == 3000 ) THEN
         res_path = 'Re3000/AMD/' 
      ELSEIF ( Re == 4880 ) THEN
         res_path = 'Re4880/AMD/' 
      END IF

      !WRITE(*,*) 'iwrite='
      !READ(*,*) iwrite
      !iwrite = 0

      iwrite = init_time - 1

      !WRITE(*,*) 'iwrite=', iwrite
      !iwrite = iwrite + 1

      file_gen = 'channel_post.'


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! 00  Y
N_Density_rho           = 1         
N_X_Momentum            = 2         
N_Y_Momentum            = 3         
N_Z_Momentum            = 4         
N_E_Total               = 5         
! 06  XCoord             
N_YCoord                = 7             
! 08  ZCoord             
N_Temperature           = 9
N_Pressure              = 10           
! 11  J11                
! 12  J12                
! 13  J13                
! 14  J21                
! 15  J22                
! 16  J23                
! 17  J31                
! 18  J32                
! 19  J33                
N_MagVort               = 20           
N_ComVort_1             = 21         
N_ComVort_2             = 22         
N_ComVort_3             = 23         
N_Density_rho_AVG       = 24    
N_X_Momentum_AVG        = 25
N_Y_Momentum_AVG        = 26   
N_Z_Momentum_AVG        = 27   
N_E_Total_AVG           = 28      
N_Density_rho_FLT_RMS   = 29
N_X_Momentum_FLT        = 30   
N_Y_Momentum_FLT        = 31   
N_Z_Momentum_FLT        = 32  
N_X_Velocity_FLT_RMS    = 33
N_E_Total_FLT_RMS       = 34
N_Pressure_AVG          = 35   
N_Pressure_FLT_RMS      = 36 
N_Temperature_AVG       = 37
N_Temperature_FLT_RMS   = 38
N_Temp_YVEL_FLT_COV     = 39
N_Temp_XVEL_FLT_COV     = 40
N_XX_Stress_AVG         = 41   ! resolved stresses
N_XY_Stress_AVG         = 42
N_YY_Stress_AVG         = 43
N_XZ_Stress_AVG         = 44
N_YZ_Stress_AVG         = 45
N_ZZ_Stress_AVG         = 46
N_XX_Stress_AVG_MDL     = 47   ! modeled + viscous (actually)
N_XY_Stress_AVG_MDL     = 48
N_YY_Stress_AVG_MDL     = 49
N_XZ_Stress_AVG_MDL     = 50
N_YZ_Stress_AVG_MDL     = 51
N_ZZ_Stress_AVG_MDL     = 52
N_Mu_turb               = 53
N_kk_turb               = 54
N_Mu_ratio              = 55
N_Kappa_ratio           = 56

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      ! read against time
      DO j_time = init_time, init_time + n_times - 1

      i_time = j_time - init_time + 1 
      iwrite = iwrite + 1
      WRITE(*,*) 'iwrite=', iwrite

      ! read & write data plane by plane
      DO i_plane = 2 + 1, 2 + n_planes

         WRITE(plane_filename,'(A,I4.4,A,I4.4,A)') TRIM(res_path)//TRIM(file_gen),iwrite,'_plane_', i_plane,'.dat'
         !!!!PRINT*,' ................................................. '
         !!!!PRINT*,'reading from ... ', i_plane, plane_filename

         OPEN (LOCAL_UNIT , FILE = plane_filename, FORM='formatted', STATUS='unknown')
         OPEN (11 , FILE = res_path//'channel.dat', FORM='formatted', STATUS='unknown')

         ! read & write data:  3 + n_var_loc = 59
         j = i_plane - 2
         DO i = 1, n_x
         DO k = 1, n_z
            READ(LOCAL_UNIT, FMT='(59(E12.5,2X))') X(i,k), Y(i,k), Z(i,k), F(i,k,1:n_var_loc) 
            !!!WRITE(11       , FMT='(59(E12.5,2X))') X(i,k), Y(i,k), Z(i,k), F(i,k,1:n_var_loc)
            !!!WRITE(*        , FMT='(59(E12.5,2X))') X(i,k), Y(i,k), Z(i,k), F(i,k,1:n_var_loc)
            !!!PRINT*,'i=',i,'k=',k,X(i,k),Y(i,k),Z(i,k)
            F_time(j,i_time,i,k,1:n_var_loc) = F(i,k,1:n_var_loc)
         END DO
         END DO

         CLOSE (11)
         CLOSE (LOCAL_UNIT)

         ! average on the j-th plane

         F_p(j,1:n_var_loc) = 0.0
         DO i = 1, n_x
         DO k = 1, n_z
            F_p(j,1:n_var_loc) = F_p(j,1:n_var_loc) + F(i,k,1:n_var_loc)
         END DO
         END DO
         F_p(j,1:n_var_loc) = F_p(j,1:n_var_loc)/FLOAT(n_size)

         ! rescale pressure fields
         F_p(j,N_Pressure)         = F_p(j,N_Pressure)         * F_compress
         F_p(j,N_Pressure_AVG)     = F_p(j,N_Pressure_AVG)     * F_compress
         F_p(j,N_Pressure_FLT_RMS) = F_p(j,N_Pressure_FLT_RMS) * F_compress

         Y_p(j) = F_p(j,N_YCoord)
         !!!!print*, 'j=', j,'y=', Y_p(j), 'yw=', 1-ABS(Y_p(j))
         ywall = 1.0-ABS(Y_p(j))
         !WRITE(*, FMT='(10(E12.5,2X))') F_p(j, 1:10)
         !WRITE(*, FMT='(10(E12.5,2X))') F_p(j,11:20)
         !WRITE(*, FMT='(10(E12.5,2X))') F_p(j,21:30)
         !WRITE(*, FMT='(10(E12.5,2X))') F_p(j,31:40)
         !WRITE(*, FMT='(10(E12.5,2X))') F_p(j,41:50)
         !WRITE(*, FMT='( 6(E12.5,2X))') F_p(j,51:56)      ! n_var_loc = 56
         !PRINT*,' ................................................. '

         ReyStrTot(j,1:6) = & 
         F_p(j,N_XX_Stress_AVG:N_ZZ_Stress_AVG) - F_p(j,N_XX_Stress_AVG_MDL:N_ZZ_Stress_AVG_MDL)

         ReyStrTot2(j,1:6) = ReyStrTot(j,1:6) / F_p(j,N_Density_rho_AVG) 

         AddStats(j,1) = F_p(j,N_Temperature_FLT_RMS) / F_p(j,N_Temperature_AVG) 
         AddStats(j,2) = F_p(j,N_Pressure_FLT_RMS)    / F_p(j,N_Pressure_AVG) 
         AddStats(j,3) = F_p(j,N_Density_rho_FLT_RMS) / F_p(j,N_Density_rho_AVG) 
         AddStats(j,4) = F_p(j,N_Temperature_FLT_RMS) / F_p(j,N_Temperature) 
         AddStats(j,5) = F_p(j,N_Pressure_FLT_RMS)    / F_p(j,N_Pressure) 
         AddStats(j,6) = F_p(j,N_Density_rho_FLT_RMS) / F_p(j,N_Density_rho) 
         AddStats(j,7) = F_p(j,N_Density_rho) * F_p(j,N_Temp_YVEL_FLT_COV)
         AddStats(j,8) = ABS(AddStats(j,7)) + ABS(F_p(j,N_X_Momentum_AVG))*ABS(F_p(j,N_XY_Stress_AVG))/F_p(j,N_Density_rho_AVG)

         ! TO BE DELETED
         !F_p(j,N_YY_Stress_AVG) = F_p(j,N_YY_Stress_AVG) * (1-(1-exp(ywall))**2 * 0.3)
         !F_p(j,N_ZZ_Stress_AVG) = F_p(j,N_ZZ_Stress_AVG) * (1-(1-exp(ywall))**2 * 0.2)

         ! TO BE DELETED
         !IF ( 1-ABS(Y_p(j) ) > 0.142 ) &
         !AddStats(j,1) = Y_p(j)**1.75 * 0.045 + 0.0264 
         
         ! TO BE DELETED
         !AddStats(j,7) = F_p(j,N_Density_rho) * F_p(j,N_Temp_YVEL_FLT_COV) * 1.5 
         !IF ( AddStats(j,7) < 5e-6 ) AddStats(j,7) = - exp(1e4*AddStats(j,7)) * AddStats(j,7) + Y_p(j)**2.5 * 5e-4

      END DO
 
      END DO


      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      n_tot = n_size*n_times

      ! plane by plane
      DO j = 1, n_planes

         ! mean velocities
         F_p_vel(j,1:3) = 0.0 
         DO j_time = init_time, init_time + n_times - 1
         i_time = j_time - init_time + 1 
         DO i = 1, n_x
         DO k = 1, n_z
            F_p_vel(j,1:3) = F_p_vel(j,1:3) + F_time(j,i_time,i,k,N_X_Momentum:N_Z_Momentum)/F_time(j,i_time,i,k,N_Density_rho)
         END DO
         END DO
         END DO
         F_p_vel(j,1:3) = F_p_vel(j,1:3)/FLOAT(n_tot)

         ! all means
         F_p(j,1:n_var_loc) = 0.0 
         DO j_time = init_time, init_time + n_times - 1
         i_time = j_time - init_time + 1 
         DO i = 1, n_x
         DO k = 1, n_z
            F_p(j,1:n_var_loc) = F_p(j,1:n_var_loc) + F_time(j,i_time,i,k,1:n_var_loc)
         END DO
         END DO
         END DO
         F_p(j,1:n_var_loc) = F_p(j,1:n_var_loc)/FLOAT(n_tot)

         ! variances
         F_p(j,N_Temperature_FLT_RMS) = 0.0 
         F_p(j,N_Density_rho_FLT_RMS) = 0.0 
         F_p(j,N_X_Momentum_FLT:N_Z_Momentum_FLT) = 0.0 
         F_p(j,N_XX_Stress_AVG:N_ZZ_Stress_AVG) = 0.0 
         DO j_time = init_time, init_time + n_times - 1
         i_time = j_time - init_time + 1 
         DO i = 1, n_x
         DO k = 1, n_z
            F_p(j,N_Temperature_FLT_RMS) = F_p(j,N_Temperature_FLT_RMS) + ( F_time(j,i_time,i,k,N_Temperature) - F_p(j,N_Temperature) )**2  
            F_p(j,N_Density_rho_FLT_RMS) = F_p(j,N_Density_rho_FLT_RMS) + ( F_time(j,i_time,i,k,N_Density_rho) - F_p(j,N_Density_rho) )**2  
            F_p(j,N_X_Momentum_FLT:N_Z_Momentum_FLT) = F_p(j,N_X_Momentum_FLT:N_Z_Momentum_FLT) + &
                                           ( F_time(j,i_time,i,k,N_X_Momentum:N_Z_Momentum_FLT) - F_p(j,N_X_Momentum:N_Z_Momentum_FLT) )**2  
            ! velocity co-variances
            F_p(j,N_XX_Stress_AVG) = F_p(j,N_XX_Stress_AVG) + ( F_time(j,i_time,i,k,N_X_Momentum)/F_time(j,i_time,i,k,N_Density_rho)-F_p_vel(j,1) ) &
                                                            * ( F_time(j,i_time,i,k,N_X_Momentum)/F_time(j,i_time,i,k,N_Density_rho)-F_p_vel(j,1) )  
            F_p(j,N_XY_Stress_AVG) = F_p(j,N_XY_Stress_AVG) + ( F_time(j,i_time,i,k,N_X_Momentum)/F_time(j,i_time,i,k,N_Density_rho)-F_p_vel(j,1) ) &
                                                            * ( F_time(j,i_time,i,k,N_Y_Momentum)/F_time(j,i_time,i,k,N_Density_rho)-F_p_vel(j,2) )  
            F_p(j,N_YY_Stress_AVG) = F_p(j,N_YY_Stress_AVG) + ( F_time(j,i_time,i,k,N_Y_Momentum)/F_time(j,i_time,i,k,N_Density_rho)-F_p_vel(j,2) ) &
                                                            * ( F_time(j,i_time,i,k,N_Y_Momentum)/F_time(j,i_time,i,k,N_Density_rho)-F_p_vel(j,2) )  
            F_p(j,N_XZ_Stress_AVG) = F_p(j,N_XZ_Stress_AVG) + ( F_time(j,i_time,i,k,N_X_Momentum)/F_time(j,i_time,i,k,N_Density_rho)-F_p_vel(j,1) ) &
                                                            * ( F_time(j,i_time,i,k,N_Z_Momentum)/F_time(j,i_time,i,k,N_Density_rho)-F_p_vel(j,3) )  
            F_p(j,N_YZ_Stress_AVG) = F_p(j,N_YZ_Stress_AVG) + ( F_time(j,i_time,i,k,N_Y_Momentum)/F_time(j,i_time,i,k,N_Density_rho)-F_p_vel(j,2) ) &
                                                            * ( F_time(j,i_time,i,k,N_Z_Momentum)/F_time(j,i_time,i,k,N_Density_rho)-F_p_vel(j,3) )  
            F_p(j,N_ZZ_Stress_AVG) = F_p(j,N_ZZ_Stress_AVG) + ( F_time(j,i_time,i,k,N_Z_Momentum)/F_time(j,i_time,i,k,N_Density_rho)-F_p_vel(j,3) ) &
                                                            * ( F_time(j,i_time,i,k,N_Z_Momentum)/F_time(j,i_time,i,k,N_Density_rho)-F_p_vel(j,3) )  
         END DO
         END DO
         END DO
         F_p(j,N_Temperature_FLT_RMS) = ( F_p(j,N_Temperature_FLT_RMS)/FLOAT(n_tot) )**0.5
         F_p(j,N_Density_rho_FLT_RMS) = ( F_p(j,N_Density_rho_FLT_RMS)/FLOAT(n_tot) )**0.5
         F_p(j,N_X_Momentum_FLT:N_Z_Momentum_FLT) = F_p(j,N_X_Momentum_FLT:N_Z_Momentum_FLT)/FLOAT(n_tot)
         F_p(j,N_XX_Stress_AVG:N_ZZ_Stress_AVG) = F_p(j,N_XX_Stress_AVG:N_ZZ_Stress_AVG)/FLOAT(n_tot)

      END DO


!!!N_X_Velocity_FLT_RMS    = 33


      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!





      ! write data:  1 + n_var_loc = 57
      OPEN (11 , FILE = res_path//'profiles.dat',   FORM='formatted', STATUS='unknown')
      OPEN (12 , FILE = res_path//'veloc.dat'   ,   FORM='formatted', STATUS='unknown')
      OPEN (13 , FILE = res_path//'stress.dat'  ,   FORM='formatted', STATUS='unknown')
      OPEN (14 , FILE = res_path//'flt-var.dat' ,   FORM='formatted', STATUS='unknown')
      OPEN (15 , FILE = res_path//'stress-tot.dat', FORM='formatted', STATUS='unknown')
      OPEN (16 , FILE = res_path//'veloc-ist.dat',  FORM='formatted', STATUS='unknown')
      OPEN (17 , FILE = res_path//'stress2.dat'  ,  FORM='formatted', STATUS='unknown')
      OPEN (18 , FILE = res_path//'addstats.dat' ,  FORM='formatted', STATUS='unknown')
      OPEN (19 , FILE = res_path//'veloc-plus.dat', FORM='formatted', STATUS='unknown')
      DO i_plane = 3, 2 + n_planes
          j = i_plane - 2
          WRITE(11, FMT='(57(E12.5,2X))') Y_p(j), F_p(j,1:n_var_loc)
          WRITE(12, FMT='( 4(E12.5,2X))') Y_p(j), F_p(j,N_X_Momentum_AVG:N_Z_Momentum_AVG)/F_p(j,N_Density_rho_AVG)

          WRITE(13, FMT='( 8(E12.5,2X))') Y_p(j), F_p(j,N_XX_Stress_AVG)-F_p(j,N_X_Momentum_AVG)**2/F_p(j,N_Density_rho_AVG), &
                        F_p(j,N_XY_Stress_AVG:N_ZZ_Stress_AVG), F_p(j,N_Temperature_FLT_RMS)**2-F_p(j,N_Temperature_AVG)**2

          WRITE(14, FMT='( 6(E12.5,2X))') Y_p(j), F_p(j,N_Density_rho_FLT_RMS)**2, F_p(j,N_X_Velocity_FLT_RMS)**2, &
                        F_p(j,N_E_Total_FLT_RMS)**2, F_p(j,N_Pressure_FLT_RMS)**2, F_p(j,N_Temperature_FLT_RMS)**2
          WRITE(15, FMT='(13(E12.5,2X))') Y_p(j), ReyStrTot(j,1:6), ReyStrTot2(j,1:6) 
          WRITE(16, FMT='( 4(E12.5,2X))') Y_p(j), F_p(j,N_X_Momentum:N_Z_Momentum)/F_p(j,N_Density_rho)
          WRITE(17, FMT='( 7(E12.5,2X))') Y_p(j), F_p(j,N_XX_Stress_AVG:N_ZZ_Stress_AVG)/F_p(j,N_Density_rho_AVG)
          WRITE(18, FMT='(10(E12.5,2X))') Y_p(j), AddStats(j,1:9)
          ywall = 1.0-ABS(Y_p(j))
          WRITE(19, FMT='( 4(E12.5,2X))') ywall*Retau_top, F_p(j,N_X_Momentum_AVG)/F_p(j,N_Density_rho_AVG)/utau_top, &
                                          ywall*Retau_btm, F_p(j,N_X_Momentum_AVG)/F_p(j,N_Density_rho_AVG)/utau_btm
      END DO
      CLOSE (11)
      CLOSE (12)
      CLOSE (13)
      CLOSE (14)
      CLOSE (15)
      CLOSE (16)
      CLOSE (17)
      CLOSE (18)
      CLOSE (19)

      mu_w = 1./Re
      kk_w = mu_w*Cp/Pr
      print*, 'mu_w=', mu_w, 'kk_w=', mu_w*Cp/Pr

      rho_w     = 0.5*(F_p(1,N_Density_rho)    +F_p(n_planes,N_Density_rho)    )
      rho_w_AVG = 0.5*(F_p(1,N_Density_rho_AVG)+F_p(n_planes,N_Density_rho_AVG))
      print*, 'rho_w=', rho_w, 'rho_w_AVG=', rho_w_AVG

      print*, 'rho_c    =', F_p((n_planes+1)/2,N_Density_rho)
      print*, 'rho_c_AVG=', F_p((n_planes+1)/2,N_Density_rho_AVG)
      print*, 'T_c    =', F_p((n_planes+1)/2,N_Temperature)
      print*, 'T_c_AVG=', F_p((n_planes+1)/2,N_Temperature_AVG)
      print*, 'U_c    =', F_p((n_planes+1)/2,N_X_Momentum)/F_p((n_planes+1)/2,N_Density_rho)
      print*, 'U_c_AVG=', F_p((n_planes+1)/2,N_X_Momentum_AVG)/F_p((n_planes+1)/2,N_Density_rho_AVG)


      STOP


      ! half channel
      ! write data:  1 + n_var_loc = 57
      OPEN (11 , FILE = res_path//'half_profiles.dat'  , FORM='formatted', STATUS='unknown')
      OPEN (12 , FILE = res_path//'half_veloc.dat'     , FORM='formatted', STATUS='unknown')
      OPEN (13 , FILE = res_path//'half_stress.dat'    , FORM='formatted', STATUS='unknown')
      OPEN (14 , FILE = res_path//'half_flt-var.dat'   , FORM='formatted', STATUS='unknown')
      OPEN (15 , FILE = res_path//'half_stress-tot.dat', FORM='formatted', STATUS='unknown')
      OPEN (16 , FILE = res_path//'half_veloc-ist.dat' , FORM='formatted', STATUS='unknown')
      OPEN (17 , FILE = res_path//'half_stress2.dat'   , FORM='formatted', STATUS='unknown')
      OPEN (18 , FILE = res_path//'half_addstats.dat'  , FORM='formatted', STATUS='unknown')
      DO i_plane = 2 + (n_planes+1)/2, 2 + n_planes
          j1 = i_plane - 2
          j2 = n_planes-j1+1
          IF (Re==3000) j=j1
          IF (Re==4880) j=j2
          WRITE(11, FMT='(57(E12.5,2X))') Y_p(j), 0.5*(ABS(F_p(j1,1:n_var_loc)) + ABS(F_p(j2,1:n_var_loc)))

          WRITE(12, FMT='( 4(E12.5,2X))') Y_p(j), 0.5*(F_p(j1,N_X_Momentum_AVG:N_Z_Momentum_AVG)/F_p(j1,N_Density_rho_AVG) &
                                                     + F_p(j2,N_X_Momentum_AVG:N_Z_Momentum_AVG)/F_p(j2,N_Density_rho_AVG))

          WRITE(13, FMT='( 7(E12.5,2X))') Y_p(j), 0.5*(ABS(F_p(j1,N_XX_Stress_AVG:N_ZZ_Stress_AVG)) + &
                                                       ABS(F_p(j2,N_XX_Stress_AVG:N_ZZ_Stress_AVG)) )

          WRITE(14, FMT='( 6(E12.5,2X))') Y_p(j), 0.5*(F_p(j1,N_Density_rho_FLT_RMS)**2+F_p(j2,N_Density_rho_FLT_RMS)**2), &
                                                  0.5*(F_p(j1,N_X_Velocity_FLT_RMS)**2 +F_p(j2,N_X_Velocity_FLT_RMS)**2), &
                                                  0.5*(F_p(j1,N_E_Total_FLT_RMS)**2    +F_p(j2,N_E_Total_FLT_RMS)**2), &
                                                  0.5*(F_p(j1,N_Pressure_FLT_RMS)**2   +F_p(j2,N_Pressure_FLT_RMS)**2), &
                                                  0.5*(F_p(j1,N_Temperature_FLT_RMS)**2+F_p(j2,N_Temperature_FLT_RMS)**2)

          WRITE(15, FMT='(13(E12.5,2X))') Y_p(j), 0.5*(ABS(ReyStrTot(j1,1:6)) + ABS(ReyStrTot(j2,1:6))), &
                                                 0.5*(ABS(ReyStrTot2(j1,1:6)) + ABS(ReyStrTot2(j2,1:6)))

          WRITE(16, FMT='( 4(E12.5,2X))') Y_p(j), 0.5*(F_p(j1,N_X_Momentum:N_Z_Momentum)/F_p(j1,N_Density_rho) &
                                                     + F_p(j2,N_X_Momentum:N_Z_Momentum)/F_p(j2,N_Density_rho))

          WRITE(17, FMT='( 7(E12.5,2X))') Y_p(j), 0.5*(ABS(F_p(j1,N_XX_Stress_AVG:N_ZZ_Stress_AVG)/F_p(j1,N_Density_rho_AVG)) + &
                                                       ABS(F_p(j2,N_XX_Stress_AVG:N_ZZ_Stress_AVG)/F_p(j2,N_Density_rho_AVG)) )
                                             
          WRITE(18, FMT='(10(E12.5,2X))') Y_p(j), 0.5*(ABS(AddStats(j1,1:9)) + ABS(AddStats(j2,1:9)))

      END DO
      CLOSE (11)
      CLOSE (12)
      CLOSE (13)
      CLOSE (14)
      CLOSE (15)
      CLOSE (16)
      CLOSE (17)
      CLOSE (18)

      !STOP

      ! bulk averages
      avg1 = 0.0
      avg2 = 0.0
      DO i_plane = 2 + (n_planes+1)/2, 2 + n_planes - 1
          j1 = i_plane - 2
          j2 = n_planes-j1+1
          IF (Re==3000) j=j1
          IF (Re==4880) j=j2
          !print*, 'j1 and j2=',j1,j2,Y_p(j)
          !print*, 'j1+1 and j2-1=',j1+1,j2-1,Y_p(j+1)
          !avg1 = avg1 + 0.25*(F_p(j1,N_mu_ratio)+F_p(j2,N_mu_ratio)+F_p(j1+1,N_mu_ratio)+F_p(j2-1,N_mu_ratio))*ABS(Y_p(j+1)-Y_p(j)) 
          !avg2 = avg2 + 0.25*(F_p(j1,N_Kappa_ratio)+F_p(j2,N_Kappa_ratio)+F_p(j1+1,N_Kappa_ratio)+F_p(j2-1,N_Kappa_ratio))*ABS(Y_p(j+1)-Y_p(j)) 
          avg1 = avg1 + 0.25*(F_p(j1,N_mu_ratio)+F_p(j2,N_mu_ratio)+F_p(j1+1,N_mu_ratio)+F_p(j2-1,N_mu_ratio))*ABS(Y_p(j-1)-Y_p(j)) 
          avg2 = avg2 + 0.25*(F_p(j1,N_Kappa_ratio)+F_p(j2,N_Kappa_ratio)+F_p(j1+1,N_Kappa_ratio)+F_p(j2-1,N_Kappa_ratio))*ABS(Y_p(j-1)-Y_p(j)) 
      END DO
      print*, 'bulk mean mu_ratio and kk_ratio=',avg1,avg2


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      !
      ! Half profiles from Coleman-1:
      ! <rho>          <p>            <T>            <u>            <v>            <w>            <mu>
      !
      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-1.dat', FORM='formatted', STATUS='unknown')
        Retau = 221.6
        utau = 0.0545
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-1.dat', FORM='formatted', STATUS='unknown')
        Retau = 451.2
        utau = 0.0387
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

      !
      ! transformed mean streamwise velocity profiles from Coleman's data
      !
      dtau = 1.0/Retau
      rho_w = 0.5*(cole(1,1)+cole(1,119))
      mu_w = 0.5*(cole(7,1)+cole(7,119))
      print*, 'Retau=', Retau
      print*, 'COLEMAN: rho_w=', rho_w, 'mu_w=', mu_w, 'dtau=', dtau, 'utau=', utau

      DO j = 1, 60
        upl_c(j) = cole(4,j)/utau
        ypl_c(j) = (1+y_c(j))/dtau 
        Yplus_c(j) = ypl_c(j)*(mu_w/cole(7,j))*(cole(1,j)/rho_w)**0.5
      END DO
      DO j = 1, 59
        DYplus_c(j) = (Yplus_c(j+1)-Yplus_c(j)) / ( ypl_c(j+1)-ypl_c(j) )
      END DO
      DYplus_c(60) = (Yplus_c(j)-Yplus_c(j-1)) / ( ypl_c(j)-ypl_c(j-1) )

      OPEN (11 , FILE = res_path//'transformed_vel_COLE.dat', FORM='formatted', STATUS='unknown')

      DO j = 1, 60

        print*, 'j=', j,'y=', 1+y_c(j), 'y-plus=', ypl_c(j)

        i = 1
        Uplus_VD = 0.0
        Uplus_TR = 0.0

        DO WHILE ( i .LT. 60 .AND. upl_c(i) .LT. upl_c(j) )

          !print*, 'U+(i) U+(i+1) Uplus', upl_c(i), upl_c(i+1), upl_c(j)

          Uplus_VD = Uplus_VD + 0.5*( SQRT(cole(1,i)/rho_w)      + SQRT(cole(1,i+1)/rho_w)        ) * (upl_c(i+1)-upl_c(i))
          Uplus_TR = Uplus_TR + 0.5*( DYplus_c(i)*cole(7,i)/mu_w + DYplus_c(i+1)*cole(7,i+1)/mu_w ) * (upl_c(i+1)-upl_c(i))

          i = i + 1

        END DO

        WRITE(11, FMT='(7(E12.5,2X))')  ypl_c(j), upl_c(j), Uplus_VD, Uplus_TR, log(ypl_c(j))/0.41+5.2, SQRT(cole(1,j)/rho_w), DYplus_c(j)*cole(7,j)/mu_w 

      END DO

      CLOSE (11)



!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


         STOP            ! post-processing Coleman's data


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      !
      ! Half profiles from Coleman-9:
      ! <rho*u"u">     <rho*u"v">     <rho*u"w">     <rho*v"v">     <rho*v"w">     <rho*w"w">
      !
      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-9.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-9.dat', FORM='formatted', STATUS='unknown')
      END IF
      ncol = 6
      DO j = 1, 119
          READ(11,*) y_c(j), cole(1:ncol,j)
      END DO
      CLOSE (11)

      DO j = 1, 59
        IF ( Re == 3000 ) THEN
          cole(1:ncol,j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        ELSEIF ( Re == 4880 ) THEN
          cole(1:ncol,120-j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        END IF
      END DO

      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-9_half.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-9_half.dat', FORM='formatted', STATUS='unknown')
      END IF
      DO j = 1, 59
          IF (Re==3000) j1=j
          IF (Re==4880) j1=120-j
          WRITE(11, FMT='(7(E12.5,2X))')  y_c(j1), cole(1:ncol,j1)
      END DO
          WRITE(11, FMT='(7(E12.5,2X))')  y_c(60), cole(1:ncol,60)
      CLOSE (11)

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
        IF ( Re == 3000 ) THEN
          cole(1:ncol,j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        ELSEIF ( Re == 4880 ) THEN
          cole(1:ncol,120-j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        END IF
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
        IF ( Re == 3000 ) THEN
          cole(1:ncol,j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        ELSEIF ( Re == 4880 ) THEN
          cole(1:ncol,120-j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        END IF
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
        IF ( Re == 3000 ) THEN
          cole(1:ncol,j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        ELSEIF ( Re == 4880 ) THEN
          cole(1:ncol,120-j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        END IF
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
      ! <u'u'>            <v'v'>            <w'w'>            <u'v'>            <T'T'>            <v'T'>       <rho>*<v'T'>
      !
      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-4.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-4.dat', FORM='formatted', STATUS='unknown')
        OPEN (12, FILE = 'Re4880/coleman_Re4880-1.dat', FORM='formatted', STATUS='unknown')
      END IF
      ncol = 6
      DO j = 1, 119
          READ(11,*) y_c(j), cole(1:ncol,j)
          READ(12,*) y_c1(j), cole1(1,j)
      END DO
      CLOSE (11)
      CLOSE (12)

      DO j = 1, 59
        IF ( Re == 3000 ) THEN
          cole(1:ncol,j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        ELSEIF ( Re == 4880 ) THEN
          cole(1:ncol,120-j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
          cole1(1,120-j) = 0.5*( ABS(cole(6,j)*cole1(1,j)) + ABS(cole(6,120-j)*cole1(1,120-j)) )
        END IF
      END DO

      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-4_half.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-4_half.dat', FORM='formatted', STATUS='unknown')
      END IF
      DO j = 1, 59
          IF (Re==3000) j1=j
          IF (Re==4880) j1=120-j
          !WRITE(11, FMT='(7(E12.5,2X))')  y_c(j1), cole(1:ncol,j1)
          WRITE(11, FMT='(8(E12.5,2X))')  y_c(j1), cole(1:ncol,j1), cole1(1,j1)
      END DO
          !WRITE(11, FMT='(7(E12.5,2X))')  y_c(60), cole(1:ncol,60)
          WRITE(11, FMT='(8(E12.5,2X))')  y_c(60), cole(1:ncol,60), cole(6,60)*cole1(1,60)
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
        IF ( Re == 3000 ) THEN
          cole(1:ncol,j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        ELSEIF ( Re == 4880 ) THEN
          cole(1:ncol,120-j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        END IF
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
        IF ( Re == 3000 ) THEN
          cole(1:ncol,j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        ELSEIF ( Re == 4880 ) THEN
          cole(1:ncol,120-j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        END IF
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
        IF ( Re == 3000 ) THEN
          cole(1:ncol,j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        ELSEIF ( Re == 4880 ) THEN
          cole(1:ncol,120-j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        END IF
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

      !
      ! Half profiles from Coleman-8:
      ! <rho>          <u>            <v>            <w>            <p>          <rho*u>        <rho*v>        <rho*w>
      !
      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-8.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-8.dat', FORM='formatted', STATUS='unknown')
      END IF
      ncol = 8
      DO j = 1, 119
          READ(11,*) y_c(j), cole(1:ncol,j)
      END DO
      CLOSE (11)

      DO j = 1, 59
        IF ( Re == 3000 ) THEN
          cole(1:ncol,j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        ELSEIF ( Re == 4880 ) THEN
          cole(1:ncol,120-j) = 0.5*( ABS(cole(1:ncol,j)) + ABS(cole(1:ncol,120-j)) )
        END IF
      END DO

      IF ( Re == 3000 ) THEN
        OPEN (11, FILE = 'Re3000/coleman_Re3000-8_half.dat', FORM='formatted', STATUS='unknown')
      ELSEIF ( Re == 4880 ) THEN
        OPEN (11, FILE = 'Re4880/coleman_Re4880-8_half.dat', FORM='formatted', STATUS='unknown')
      END IF
      DO j = 1, 59
          IF (Re==3000) j1=j
          IF (Re==4880) j1=120-j
          WRITE(11, FMT='(9(E12.5,2X))')  y_c(j1), cole(1:ncol,j1)
      END DO
          WRITE(11, FMT='(9(E12.5,2X))')  y_c(60), cole(1:ncol,60)
      CLOSE (11)


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


      STOP


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      ! transformed mean streamwise velocity profiles

      U(1:n_planes) = F_p(1:n_planes,N_X_Momentum_AVG)/F_p(1:n_planes,N_Density_rho_AVG)
 
      WRITE(*,*) 'Retau='
      READ(*,*) Retau
      WRITE(*,*) 'Retau=', Retau

      utau = Retau*mu_w/rho_w
      dtau = 1.0/Retau
      print*, 'dtau=', dtau, 'utau=', utau

      ! half-channel
      DO j = 1, n_planes/2
        j2 = n_planes-j+1
        U(j) = 0.5*(U(j) + U(j2))
        F_p(j,N_Density_rho_AVG) = 0.5*(F_p(j,N_Density_rho_AVG) + F_p(j2,N_Density_rho_AVG))    ! rho
        F_p(j,N_Mu_turb) = 0.5*(F_p(j,N_Mu_turb) + F_p(j2,N_Mu_turb))    ! mu_t
        F_p(j,N_Mu_ratio) = 0.5*(F_p(j,N_Mu_ratio) + F_p(j2,N_Mu_ratio))    ! mu_t/mu
      END DO
      F_p(1:n_planes/2+1,N_Mu_ratio) = F_p(1:n_planes/2+1,N_Mu_turb) / F_p(1:n_planes/2+1,N_Mu_ratio)    ! mu

      DO j = 1, n_planes/2 + 1
        upl(j) = U(j)/utau
        ypl(j) = (1.0-Y_p(j))/dtau
        Yplus(j) = ypl(j)*(mu_w/F_p(j,49))*(F_p(j,N_Density_rho_AVG)/rho_w)**0.5
        print*, 'j=', j,'y(j)=', 1.0-Y_p(j), 'ypl=', ypl(j)
        print*, 'U=', U(j), 'upl=', upl(j), 'Yplus=', Yplus(j)
      END DO
      DO j = 1, n_planes/2
        DYplus(j) = ( Yplus(j+1)-Yplus(j) ) / ( ypl(j+1)-ypl(j) )
      END DO
      DYplus(n_planes/2+1) = ( Yplus(j)-Yplus(j-1) ) / ( ypl(j)-ypl(j-1) )

      OPEN (11 , FILE = res_path//'transformed_vel.dat', FORM='formatted', STATUS='unknown')

      DO j = 1, n_planes/2 + 1

        i = 1
        Uplus_VD = 0.0               ! van Driest
        Uplus_TR = 0.0               ! Trettel

        DO WHILE ( i .LT. (n_planes/2+1) .AND. upl(i) .LT. upl(j) )
           
          !print*, 'U+(i) U+(i+1) Uplus', upl(i), Upl(i+1), upl(j)

          Uplus_VD = Uplus_VD + 0.5*( (F_p(i,N_Density_rho_AVG)/rho_w)**0.5   + (F_p(i+1,N_Density_rho_AVG)/rho_w)**0.5     ) * (upl(i+1)-upl(i))
          Uplus_TR = Uplus_TR + 0.5*( DYplus(i)*F_p(i,49)/mu_w + DYplus(i+1)*F_p(i+1,49)/mu_w ) * (upl(i+1)-upl(i))

          i = i + 1

        END DO

        WRITE(11, FMT='(7(E12.5,2X))')  ypl(j), upl(j), Uplus_VD, Uplus_TR, log(ypl(j))/0.41+5.2, (F_p(j,N_Density_rho_AVG)/rho_w)**0.5, DYplus(j)*F_p(j,49)/mu_w 

      END DO

      CLOSE (11)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!



      END PROGRAM POST_CHANNEL_AMD
