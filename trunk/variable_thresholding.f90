!
! variable thresholding
!
MODULE VT !variable_thresholding



  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  !USE elliptic_mod
  !USE elliptic_vars
  USE wlt_trns_mod
  USE wlt_trns_vars
  USE wlt_trns_util_mod
  USE io_3d_vars
  USE util_mod
  USE util_vars
  USE share_consts
  USE pde
  USE sizes
  USE share_kry
  USE vector_util_mod
  USE field
  USE input_file_reader
  USE SGS_incompressible

#define DEBUG_INTERPOL
  
  
  
  
  
  
  !
  ! Specific Variables for
  ! Spatial Adaptive Epsilon
  !
  REAL (pr)          :: Psgs_diss_goal__AdpEpsSp   ! Percent SGS Dissipation we want to model      ( after Performing  Spatial-Adaptive-Epsilon )   DefaultValue=0.5
  REAL (pr)          :: eps_min__AdpEpsSp          ! Allowable Minimum Value for Epsilon           ( after Performing  Spatial-Adaptive-Epsilon )   DefaultValue=0.1
  REAL (pr)          :: eps_max__AdpEpsSp          ! Allowable Maximum Value for Epsilon           ( after Performing  Spatial-Adaptive-Epsilon )   DefaultValue=1.0
  REAL (pr)          :: max_eps_scale__AdpEpsSp    ! Allowable Maximum Chang in (eps/eps_old)**2 - 1.0                                              DefaultValue=1.0
  REAL (pr)          :: Forcing_Factor__AdpEpsSp   ! Factor   of   Epsilon Change   due to   Forcing Term


 
  !
  ! Other Specific Global Variables for
  ! Spatial Adaptive Epsilon
  ! which are Moved To  "MODULE pde"   (In order to be Global)
  !
  !LOGICAL                  :: do_Adp_Eps_Spatial         ! Perform  Spatial Adaptation  for  Epsilon
  !INTEGER                  :: n_var_Epsilon              ! Start Index of Epsilon (defined as an Additional Variable)  in u array 
  !REAL (pr), ALLOCATABLE   :: eps_in_SpatialSpace(:)     ! A Global Array for  eps_in_SpatialSpace(:)  [ NOTE :: This is in addition to  u(:,n_var_Epsilon) ]
  !LOGICAL, DIMENSION(:,:), ALLOCATABLE :: n_var_adapt_eps   ! Logical map into Variables in u(,) used in 
                                                            ! wavelet adaptation
                                                            ! using  spatial-variable-thresholding  to determine new adaptive grid


  !
  ! Case Dependent Variables for
  ! Initialization  of  Epsilon  
  !
  INTEGER                   :: IC_Type         ! Initial Condition Type  
                                               ! (0: Constant Everywhere,    1: Spot,    2: Sin,    3: Sin + Spot) 

  REAL (pr)                 :: X_Center__Spot
  REAL (pr)                 :: Y_Center__Spot
  REAL (pr)                 :: Z_Center__Spot
  REAL (pr)                 :: Radius__Spot  
  
  REAL (pr), DIMENSION(3,3) :: Vertex__Triangle    
  
  REAL (pr)                 :: Forcing_Norm_Denom__av, Forcing_Norm_Denom__av_Evol
  INTEGER                   :: Number__av, Number__av_Evol

  INTEGER                   :: Allocate_Status









CONTAINS





  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  SUBROUTINE user_read_input__VT ()
    IMPLICIT NONE


    ! Spatial Adaptive Epsilon
    do_Adp_Eps_Spatial = .FALSE. !default
    call input_logical ('do_Adp_Eps_Spatial',          do_Adp_Eps_Spatial,             'default',  ' do_Adp_Eps_Spatial')

    ! Spatial Adaptive Epsilon   Evolution
    do_Adp_Eps_Spatial_Evol = .FALSE. !default
    call input_logical ('do_Adp_Eps_Spatial_Evol',     do_Adp_Eps_Spatial_Evol,        'default',  ' do_Adp_Eps_Spatial_Evol')



    IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN
    call input_real ('Psgs_diss_goal__AdpEpsSp',  Psgs_diss_goal__AdpEpsSp,  'stop',     ' Psgs_diss_goal__AdpEpsSp')
    call input_real ('eps_min__AdpEpsSp',         eps_min__AdpEpsSp,         'stop',     ' eps_min__AdpEpsSp')
    call input_real ('eps_max__AdpEpsSp ',        eps_max__AdpEpsSp ,        'stop',     ' eps_max__AdpEpsSp ')
    call input_real ('max_eps_scale__AdpEpsSp',   max_eps_scale__AdpEpsSp,   'stop',     ' max_eps_scale__AdpEpsSp')
    call input_real ('Forcing_Factor__AdpEpsSp',  Forcing_Factor__AdpEpsSp,  'stop',     ' Forcing_Factor__AdpEpsSp')
    ENDIF



    IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN
    call input_integer ('IC_Type',     IC_Type,        'stop',  ' IC_Type')
    ! IC_Type ::  Initial Condition Type  (0: Constant Everywhere,    1: Spot,    2: Sin,    3: Sin + Spot,    4: Triangle + Spot) 

    IF ( (IC_Type == 1) .OR. (IC_Type == 4) ) THEN  
       call input_real ('X_Center__Spot', X_Center__Spot, 'stop',  ' X_Center__Spot')
       call input_real ('Y_Center__Spot', Y_Center__Spot, 'stop',  ' Y_Center__Spot')
       call input_real ('Z_Center__Spot', Z_Center__Spot, 'stop',  ' Z_Center__Spot')
       call input_real ('Radius__Spot',   Radius__Spot,   'stop',  ' Radius__Spot')
    ENDIF

    IF ( IC_Type == 4 ) THEN  
       call input_real_vector ('Vertex1__Triangle', Vertex__Triangle(1,:), dim, 'stop',  ' Vertex1__Triangle')
       call input_real_vector ('Vertex2__Triangle', Vertex__Triangle(2,:), dim, 'stop',  ' Vertex2__Triangle')
       call input_real_vector ('Vertex3__Triangle', Vertex__Triangle(3,:), dim, 'stop',  ' Vertex3__Triangle')
    ENDIF

    ENDIF




  END SUBROUTINE user_read_input__VT










  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  SUBROUTINE  user_setup_pde__VT () 
    IMPLICIT NONE


    !
    !Additional Variable(n_var_epsilon)   needs to be interpoleted to   new adapted grid 
    !                 at each time step
    ! and also        at initial grid adaptation
    IF( do_Adp_Eps_Spatial ) &  
    n_var_interpolate(n_var_Epsilon,:)   = .TRUE. 



    !
    !Additional Variable(n_var_EpsilonEvol)   needs to be interpoleted to   new adapted grid 
    !                 at each time step
    ! and also        at initial grid adaptation
    IF( do_Adp_Eps_Spatial_Evol ) & 
    n_var_interpolate(n_var_EpsilonEvol,:)  = .TRUE.       



    !
    ! Allocate Logical map  for  spatial-variable-thresholding
    !
    ! n_var_adapt_eps = .FALSE.       ! intialize     Do NOT initialize.   Because if   do_Adp_Eps_Spatial=F    Then   n_var_adapt_eps   is NOT  Allocated  at all !!!! 
    IF( do_Adp_Eps_Spatial ) &  
    n_var_adapt_eps = .TRUE.

    IF( do_Adp_Eps_Spatial ) &  
    PRINT *, 'n_var_adapt_eps       ',  n_var_adapt_eps



    !
    ! Save  u(n_var_Epsilon)  in .res file
    !
    IF( do_Adp_Eps_Spatial ) &  
    n_var_save(n_var_Epsilon) = .TRUE. 



    !
    ! Save  u(n_var_EpsilonEvol)  in .res file
    !
    IF( do_Adp_Eps_Spatial_Evol ) &  
    n_var_save(n_var_EpsilonEvol) = .TRUE. 



  END SUBROUTINE  user_setup_pde__VT
  
  
  
  
  
  
  
  
  
  
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  SUBROUTINE user_initial_conditions__VT (u, nlocal, ne_local, t_local, scl, scl_fltwt, iter)
    IMPLICIT NONE
    
    INTEGER,                                INTENT (IN)     ::  nlocal, ne_local
    INTEGER  ,                              INTENT (INOUT)  ::  iter                   ! iteration of call while adapting initial grid
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT)  ::  u
    REAL (pr)                                               ::  scl(1:n_var),scl_fltwt
    REAL (pr),                              INTENT (IN)     ::  t_local
    REAL (pr)                                               ::  t_zero
    INTEGER                                                 ::  i


    REAL (pr), DIMENSION (3)  ::  xx
    REAL (pr), DIMENSION (3)  ::  yy
    REAL (pr), DIMENSION (3)  ::  zz
    
    REAL (pr)                 ::  Area_V1V2V3, Area_PV1V2, Area_PV2V3, Area_PV3V1


    
    
    IF( do_Adp_Eps_Spatial ) THEN  
    
    
    
       IF ( IC_Type == 0 ) THEN  
          DO i =1, nlocal
                u(i,n_var_Epsilon) = eps_max__AdpEpsSp
          END DO
       ENDIF
    
    
    
       IF ( IC_Type == 1 ) THEN  
          DO i =1, nlocal
       
             IF       ( dim == 2 )  THEN
                  IF ( ((x(i,1)-X_Center__Spot)**2 + (x(i,2)-Y_Center__Spot)**2) <= Radius__Spot**2 ) THEN
                       u(i,n_var_Epsilon) = eps_min__AdpEpsSp
                  ELSE
                       u(i,n_var_Epsilon) = eps_max__AdpEpsSp
                  ENDIF
             ELSE IF  ( dim == 3 )  THEN
                  IF ( ((x(i,1)-X_Center__Spot)**2 + (x(i,2)-Y_Center__Spot)**2 + (x(i,3)-Z_Center__Spot)**2) <= Radius__Spot**2 ) THEN
                      u(i,n_var_Epsilon) = eps_min__AdpEpsSp
                  ELSE
                       u(i,n_var_Epsilon) = eps_max__AdpEpsSp
                  ENDIF
             END IF    
       
          END DO
       ENDIF
    
    
    
       IF ( IC_Type == 4 ) THEN  
    
                  ! Vertex1, Vertex2, Vertex3
                  xx = (/ Vertex__Triangle(1,1) , Vertex__Triangle(2,1) , Vertex__Triangle(3,1) /)
                  yy = (/ Vertex__Triangle(1,2) , Vertex__Triangle(2,2) , Vertex__Triangle(3,2) /)
           
                  Area_V1V2V3 = 0.5_pr * abs( xx(1)*yy(2) - xx(1)*yy(3) - xx(2)*yy(1) + xx(2)*yy(3) + xx(3)*yy(1) - xx(3)*yy(2) )
     
    
          DO i =1, nlocal
       
           ! IF   Area(Point, Vertex1, Vertex2) + Area(Point, Vertex2, Vertex3) + Area(Point, Vertex3, Vertex1) > Area(Vertex1, Vertex2, Vertex3)
           ! THEN Point is outside Traingle(Vertex1, Vertex2, Vetrex3)
           ! IF   < 
           ! THEN Point is inside  Traingle(Vertex1, Vertex2, Vetrex3)
           ! IF   = 
           ! THEN Point is on      Traingle(Vertex1, Vertex2, Vetrex3)
           !
           !                      |x1  y1  1|  
           ! Area(v1,v2,v3) = 1/2 |x2  y2  1|  =  1/2 ( x1.y2 - x1.y3 - x2.y1 + x2.y3 + x3.y1 - x3.y2 ) 
           !                      |x3  y3  1|
           !
                    
             IF       ( dim == 2 )  THEN
          
                  ! P, Vertex1, Vertex2
                  xx = (/ x(i,1) , Vertex__Triangle(1,1) , Vertex__Triangle(2,1) /)
                  yy = (/ x(i,2) , Vertex__Triangle(1,2) , Vertex__Triangle(2,2) /)
           
                  Area_PV1V2 = 0.5_pr * abs( xx(1)*yy(2) - xx(1)*yy(3) - xx(2)*yy(1) + xx(2)*yy(3) + xx(3)*yy(1) - xx(3)*yy(2) )
               
                  ! P, Vertex2, Vertex3
                  xx = (/ x(i,1) , Vertex__Triangle(2,1) , Vertex__Triangle(3,1) /)
                  yy = (/ x(i,2) , Vertex__Triangle(2,2) , Vertex__Triangle(3,2) /)
           
                  Area_PV2V3 = 0.5_pr * abs( xx(1)*yy(2) - xx(1)*yy(3) - xx(2)*yy(1) + xx(2)*yy(3) + xx(3)*yy(1) - xx(3)*yy(2) )
               
                  ! P, Vertex1, Vertex3
                  xx = (/ x(i,1) , Vertex__Triangle(1,1) , Vertex__Triangle(3,1) /)
                  yy = (/ x(i,2) , Vertex__Triangle(1,2) , Vertex__Triangle(3,2) /)
           
                  Area_PV3V1 = 0.5_pr * abs( xx(1)*yy(2) - xx(1)*yy(3) - xx(2)*yy(1) + xx(2)*yy(3) + xx(3)*yy(1) - xx(3)*yy(2) )
               
               
                  IF      ( ( Area_PV1V2 + Area_PV2V3 + Area_PV3V1 ) <= Area_V1V2V3 ) THEN
                              u(i,n_var_Epsilon) = eps_min__AdpEpsSp
                  ELSE IF ( ((x(i,1)-X_Center__Spot)**2 + (x(i,2)-Y_Center__Spot)**2) <= Radius__Spot**2 ) THEN
                              u(i,n_var_Epsilon) = eps_min__AdpEpsSp
                  ELSE             
                              u(i,n_var_Epsilon) = eps_max__AdpEpsSp
                  ENDIF
             ELSE IF  ( dim == 3 )  THEN
                    !!!!!!!!!!!!!!!!!!!
             END IF    
       
          END DO
       ENDIF


    ENDIF





    IF( do_Adp_Eps_Spatial ) THEN      
       IF( .not. ALLOCATED(eps_in_SpatialSpace) )       ALLOCATE   (eps_in_SpatialSpace(1:nwlt), STAT=Allocate_Status)
       IF(       ALLOCATED(eps_in_SpatialSpace) ) THEN
                                                        DEALLOCATE (eps_in_SpatialSpace)
                                                        ALLOCATE   (eps_in_SpatialSpace(1:nwlt), STAT=Allocate_Status)
       ENDIF

       !nwlt_previous          = nwlt
       eps_in_SpatialSpace(:) = u(:,n_var_Epsilon)
    ENDIF
  



    IF( do_Adp_Eps_Spatial ) THEN      
       Forcing_Norm_Denom__av  = 0.0_pr
       Number__av              = 0
    ENDIF
    IF( do_Adp_Eps_Spatial_Evol ) THEN      
       Forcing_Norm_Denom__av_Evol  = 0.0_pr
       Number__av_Evol              = 0
    ENDIF






    IF( do_Adp_Eps_Spatial_Evol ) THEN  
       !u(:,n_var_EpsilonEvol) = u(:,n_var_Epsilon)

    
       IF ( IC_Type == 0 ) THEN  
          DO i =1, nlocal
                u(i,n_var_EpsilonEvol) = eps_max__AdpEpsSp
          END DO
       ENDIF
    
    
    
       IF ( IC_Type == 1 ) THEN  
          DO i =1, nlocal
       
             IF       ( dim == 2 )  THEN
                  IF ( ((x(i,1)-X_Center__Spot)**2 + (x(i,2)-Y_Center__Spot)**2) <= Radius__Spot**2 ) THEN
                       u(i,n_var_EpsilonEvol) = eps_min__AdpEpsSp
                  ELSE
                       u(i,n_var_EpsilonEvol) = eps_max__AdpEpsSp
                  ENDIF
             ELSE IF  ( dim == 3 )  THEN
                  IF ( ((x(i,1)-X_Center__Spot)**2 + (x(i,2)-Y_Center__Spot)**2 + (x(i,3)-Z_Center__Spot)**2) <= Radius__Spot**2 ) THEN
                      u(i,n_var_EpsilonEvol) = eps_min__AdpEpsSp
                  ELSE
                       u(i,n_var_EpsilonEvol) = eps_max__AdpEpsSp
                  ENDIF
             END IF    
       
          END DO
       ENDIF



    ENDIF



  END SUBROUTINE user_initial_conditions__VT










  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  SUBROUTINE  user_post_process__VT (n_var__AdpEpsSp)
    USE parallel
    IMPLICIT NONE

    INTEGER,                      INTENT (IN)      ::  n_var__AdpEpsSp

    
    ! Spatial Adaptive Epsilon
    REAL (pr), DIMENSION (1, nwlt, dim)            ::  d__eps_in_SpatialSpace_old   ! 1st derivatives  of  epsilon  @ previous time_step
    REAL (pr), DIMENSION (1, nwlt, dim)            ::  d2__eps_in_SpatialSpace_old  ! 2nd derivatives  of  epsilon  @ previous time_step

    REAL (pr), DIMENSION (dim, nwlt)               ::  x_interpolation              ! Interpolation Location ::  ( x-u*dt ; y-v*dt ; z-w*dt )

    INTEGER,   DIMENSION (2)                       ::  var_array_interpolation

  
    !REAL (pr), DIMENSION (1, nwlt, dim)            ::  d__n_var_AdpEpsSp   ! 1st derivatives  of  u(n_var__AdpEpsSp)
    !REAL (pr), DIMENSION (1, nwlt, dim)            ::  d2__n_var_AdpEpsSp  ! 2nd derivatives  of  u(n_var__AdpEpsSp)
    !REAL (pr), DIMENSION (nwlt)                    ::  du_AdpEpsSp         ! sqrt( d__n_var_AdpEpsSp(1,:,1)**2  +  d__n_var_AdpEpsSp(1,:,2)**2 )

    INTEGER                ::  i
    INTEGER                ::  j










    IF ( do_Adp_Eps_Spatial .OR. do_Adp_Eps_Spatial_Evol ) THEN

       IF( .not. ALLOCATED(eps_in_SpatialSpace) )       ALLOCATE   (eps_in_SpatialSpace(1:nwlt), STAT=Allocate_Status)
       IF(       ALLOCATED(eps_in_SpatialSpace) ) THEN
                                                        DEALLOCATE (eps_in_SpatialSpace)
                                                        ALLOCATE   (eps_in_SpatialSpace(1:nwlt), STAT=Allocate_Status)
       ENDIF
    ENDIF







    ! Spatial Adaptive Epsilon
    IF( do_Adp_Eps_Spatial==.TRUE. ) THEN 
    

       eps_in_SpatialSpace(:)  =   u(:,n_var_Epsilon)

       var_array_interpolation(1) = 1



      !IF (t_local <= 0.01) THEN
       IF (iwrite <= 1)     THEN
         !PRINT *, 't_local <= 0.01  ::::  ',    t_local
          IF (par_rank.EQ.0)  PRINT *, 'iwrite <= 1      ::::  ',    iwrite
          IF ( IC_Type == 1 ) THEN  
              IF( do_Adp_Eps_Spatial ) THEN
                 DO i =1, nwlt             ! nlocal is not passed to this Subroutine so we have to use  nwlt instead
                    IF       ( dim == 2 )  THEN
                       IF ( ((x(i,1)-X_Center__Spot)**2 + (x(i,2)-Y_Center__Spot)**2) <= Radius__Spot**2 ) THEN
                          eps_in_SpatialSpace(i) = eps_min__AdpEpsSp
                          !PRINT *, 'n_var_Epsilon IC_Type = 1 Inside',    u(i,n_var_Epsilon) 
                       ELSE
                          eps_in_SpatialSpace(i) = eps_max__AdpEpsSp
                          !PRINT *, 'n_var_Epsilon IC_Type = 1 Otside',    u(i,n_var_Epsilon) 
                       ENDIF
                    ELSE IF  ( dim == 3 )  THEN
                       IF ( ((x(i,1)-X_Center__Spot)**2 + (x(i,2)-Y_Center__Spot)**2 + (x(i,3)-Z_Center__Spot)**2) <= Radius__Spot**2 ) THEN
                          eps_in_SpatialSpace(i) = eps_min__AdpEpsSp
                          !PRINT *, 'n_var_Epsilon IC_Type = 1 Inside',    u(i,n_var_Epsilon) 
                       ELSE
                          eps_in_SpatialSpace(i) = eps_max__AdpEpsSp
                          !PRINT *, 'n_var_Epsilon IC_Type = 1 Otside',    u(i,n_var_Epsilon) 
                       ENDIF
                    ENDIF
                 ENDDO
              ENDIF
          ENDIF  
          
          u(:,n_var_Epsilon)         = eps_in_SpatialSpace(:)
          
       ELSE    ! IF (iwrite <= 1) THEN     ! IF (t_local <= 0.01) THEN






 


       ! Find 1st and 2nd  deriviative of  epsilon 
       CALL c_diff_fast(eps_in_SpatialSpace, &
                        d__eps_in_SpatialSpace_old(1,:,:), &
                        d2__eps_in_SpatialSpace_old(1,:,:), &
                        j_lev, nwlt, 1, 11, &                      !meth=1
                        1 , 1, 1)
                        !ne , 1:dim, ne )
                        
       !Examples of How to Call  c_diff_fast(...)
       !CALL c_diff_fast(u_integrated, du, d2u, j_lev, ng, 1, 10, ne, 1, ne)
       !CALL c_diff_fast(u, du(1:ne,:,:), d2u(1:ne,:,:), j_lev, ng, meth, 10, ne , 1, ne )







       ! Finding Interpolation Location ::  ( x-u*dt ; y-v*dt ; z-w*dt )
       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       !!! N O T E ::   
       !!!                                   Dimension of  x_interpolation      is(1:dim,1:nwlt)
       !!!                                                                                        Although
       !!!                                   Dimension of  x ((global x array)) is(1:nwlt,1:dim)
       DO i =1, dim
          Do j=1, nwlt
             IF       ( (x(j, i) - dt*u(j, i)) < xyzlimits(1,i) )     THEN
                  x_interpolation(i, j) = xyzlimits(2,i) - abs( xyzlimits(1,i) - (x(j, i) - dt*u(j, i)) )
             ELSE IF  ( (x(j, i) - dt*u(j, i)) > xyzlimits(2,i) )     THEN
                  x_interpolation(i, j) = xyzlimits(1,i) + abs( xyzlimits(2,i) - (x(j, i) - dt*u(j, i)) )
             ELSE
                  x_interpolation(i, j) = x(j, i) - dt*u(j, i)
             END IF
          END DO
       
          !!!!!!!!   I M P L E M E N T    T H I S 
          !x_interpolation(i, j) = xyzlimits(1,:)+MOD(x(j, :)-xyzlimits(1,:)- dt*u(j, :), xyzlimits(2,:)-xyzlimits(1,:))

       END DO
       !!! N O T E ::   (( In Parallel ))
       !!!                                
       !!!                                 Question ::   -dt*u(:, 1:dim)   may point to the locations not on myRank ?
       !!!                                
       !!!                                 Answer   ::   very unlikely !!
       !!!
       !!!                                               User(s) must make sure that   -dt*u(:, 1:dim)  is small enough
       !!!                                               so that it lay within the  Boundary_Zone of  myRank
       !!!
       !!!                                               In general, 1) CFL has been checked by the "Highest Level of Resolution"  (i.e. smallest dx);
       !!!                                                              consequently,  dt*u(:, 1:dim)  should be small enough.
       !!!
       !!!                                                           2) Each processes has its own  Boundary_Zone  and  J_tree nodes;
       !!!                                                              therefore,  x - dt*u(:, 1:dim)  should lay within the  Boundary_Zone
       !!!                                                                          provided that  dt*u(:, 1:dim)  is small enough.
       !!! 
       !!!                                               Otherwise ....  :(
       !!!                                
#ifdef DEBUG_INTERPOL
       !IF (par_rank.EQ.0) THEN
       PRINT *, ' ?????????????????? Before Interpolation ??????????????? '
       PRINT *, ' Process  ::: ', par_rank
       IF     (dim==2) THEN
       WRITE (*,'( " MinVAL  x - dt*u(:, 1:dim) ", 2(es15.7), " " )') MINVAL(x_interpolation(1,:)), MINVAL(x_interpolation(2,:))
       WRITE (*,'( " MAxVAL  x - dt*u(:, 1:dim) ", 2(es15.7), " " )') MAXVAL(x_interpolation(1,:)), MAXVAL(x_interpolation(2,:))
       PRINT *, ' ??????????????????????????????????????????????????????? '
       ELSEIF (dim==3) THEN
       WRITE (*,'( " MinVAL  x - dt*u(:, 1:dim) ", 3(es15.7), " " )') MINVAL(x_interpolation(1,:)), MINVAL(x_interpolation(2,:)), MINVAL(x_interpolation(3,:))
       WRITE (*,'( " MAxVAL  x - dt*u(:, 1:dim) ", 3(es15.7), " " )') MAXVAL(x_interpolation(1,:)), MAXVAL(x_interpolation(2,:)), MAXVAL(x_interpolation(3,:))
       PRINT *, ' ??????????????????????????????????????????????????????? '
       ENDIF
       !ENDIF
!#undef DEBUG_INTERPOL
#endif






       
       
       ! Bounding Epsilon 
       !Do i=1, nwlt
       !   eps_in_SpatialSpace(i) = MAX( eps_min__AdpEpsSp,  MIN( eps_max__AdpEpsSp, eps_in_SpatialSpace(i) ) )
       !END DO


       ! Interpolate Epsilon_Old   At the   Location (x –u*dt; y-v*dt; z-w*dt)
       ! interpolate ( u, du, nwlt, n_var, x_size, x, interpolation_order, var_size, var, res )   in   wavelet_filters.f90
       CALL interpolate ( eps_in_SpatialSpace, &                                   ! u(1:nwlt, 1:n_var)                        ! function
                          d__eps_in_SpatialSpace_old, &                            ! du(1:n_var,1:nwlt,1:dim)                  ! derivatives
                          nwlt, 1, nwlt, &                                         ! nwlt, n_var, x_size
                          x_interpolation, &                                       ! x(1:dim,1:x_size)                         ! points to interpolate into
                          1, &                                                     ! interpolation_order                       ! (order: 0, 1, 3) 
                          1, &                                                     ! var_size
                          var_array_interpolation, &                               ! var(1:var_size)                           ! variables to interpolate for
                          eps_in_SpatialSpace)                                     ! res(1:var_size,1:x_size)                  ! interpolation result






       ! To Prevent  "Buildup of Scales"  OR  "Loosing some Scales" ::
       ! Track the eps within a Lagrangian frame ::
       !
       ! The "Lagrangian Path-Line Diffusive Averaging Evolution" equation for eps can be expresses as follow:
       !IF(total_sgs_diss__Global > 0.0_pr) THEN

           !u(:,n_var_Epsilon)      =   eps_in_SpatialSpace(:) - dt *Psgs_diss_goal__AdpEpsSp !* (Psgs_diss__Global - Psgs_diss_goal__AdpEpsSp)
           !
           !  NOTE :: The following two Global variables  are declared and assigned in  "sgs_incompressible.f90"   so that we can have access to them here.
           !  REAL(pr), PUBLIC :: Psgs_diss__Global
           !  REAL(pr), PUBLIC :: total_sgs_diss__Global


           !u(:,n_var_Epsilon)      =   eps_in_SpatialSpace(:) - dt *( ( u(:,n_var_ExtraAdpt_Der) - MAX(u(:,n_var_ExtraAdpt_Der) ) / MAX(u(:,n_var_ExtraAdpt_Der) ) !* (Psgs_diss__Global - Psgs_diss_goal__AdpEpsSp)


           !!!!  For case ::   /Simulations/TestingInterpolationModule/2Evolution_AdpEpsSpatial_6__changes_in_MainCode/6_1__MODULE_variable_thresholding/
           !!!!  For case ::   /Simulations/TestingInterpolationModule/3Evolution_AdpEpsSpatial_6__changes_in_MainCode/
           !u(:,n_var_Epsilon)       =   eps_in_SpatialSpace(:)  -  eps_in_SpatialSpace(:) * dt * Forcing_Factor__AdpEpsSp * ( abs(u(:,n_var__AdpEpsSp)/MAXVAL(u(:,n_var__AdpEpsSp))) - Psgs_diss_goal__AdpEpsSp ) !* (Psgs_diss__Global - Psgs_diss_goal__AdpEpsSp)


           !!!!  For case ::   /Simulations/2D_varThreshold/ExternalFlow__AdpEpsSpatial/
           !!!!u(:,n_var_Epsilon)       =   eps_in_SpatialSpace(:)  -  eps_in_SpatialSpace(:) * dt * Forcing_Factor__AdpEpsSp * ( abs(u(:,n_var_modvort)/MAXVAL(u(:,n_var_modvort))) - Psgs_diss_goal__AdpEpsSp ) 


           !!!!  For any case 
           !u(:,n_var_Epsilon)       =   eps_in_SpatialSpace(:)  -  eps_in_SpatialSpace(:) * dt * Forcing_Factor__AdpEpsSp * ( abs(u(:,n_var__AdpEpsSp))/MAXVAL(abs(u(:,n_var__AdpEpsSp))) - Psgs_diss_goal__AdpEpsSp ) 
           !u(:,n_var_Epsilon)       =   eps_in_SpatialSpace(:)  -  eps_in_SpatialSpace(:) * dt * Forcing_Factor__AdpEpsSp * ( abs(u(:,n_var__AdpEpsSp)/MAXVAL(u(:,n_var__AdpEpsSp))) - Psgs_diss_goal__AdpEpsSp ) 


           ! Find 1st and 2nd  deriviative of  n_var__AdpEpsSp 
           !CALL c_diff_fast(u(:,n_var__AdpEpsSp), &
           !                 d__n_var_AdpEpsSp(1,:,:), &
           !                 d2__n_var_AdpEpsSp(1,:,:), &
           !                 j_lev, nwlt, 1, 11, &                      !meth=1
           !                 1 , 1, 1)                                  !ne , 1:dim, ne )
                        
           !du_AdpEpsSp(:) = sqrt( d__n_var_AdpEpsSp(1,:,1)**2  +  d__n_var_AdpEpsSp(1,:,2)**2 )
           !PRINT *, 'MAXVAL(du_AdpEpsSp(:))  ::::  ',    MAXVAL(du_AdpEpsSp(:)) 

           !u(:,n_var_Epsilon)       =   eps_in_SpatialSpace(:)  -  eps_in_SpatialSpace(:) * dt * Forcing_Factor__AdpEpsSp * ( abs(du_AdpEpsSp(:)/MAXVAL(du_AdpEpsSp(:))) - Psgs_diss_goal__AdpEpsSp ) 
           !u(:,6) = du_AdpEpsSp(:)



           !!!!  For case ::   External Flow
           !Forcing_Norm_Denom__av = ( Forcing_Norm_Denom__av * REAL(Number__av,pr) + MAXVAL(abs(u(:,n_var__AdpEpsSp))) )  /  REAL(Number__av+1,pr)
           !Number__av = Number__av + 1
           !u(:,n_var_Epsilon)       =   eps_in_SpatialSpace(:)  -  eps_in_SpatialSpace(:) * dt * Forcing_Factor__AdpEpsSp * ( abs(u(:,n_var__AdpEpsSp))/Forcing_Norm_Denom__av - Psgs_diss_goal__AdpEpsSp ) 
           !PRINT *, 'Number__av  ::::  ',                           Number__av 
           !PRINT *, 'Forcing_Norm_Denom__av  ::::  ',               Forcing_Norm_Denom__av 
           !PRINT *, 'MAXVAL(abs(u(:,n_var__AdpEpsSp)))  ::::  ',    MAXVAL(abs(u(:,n_var__AdpEpsSp))) 


  

           !!!!  For case ::   /Simulations/ForcedHomogeneousTurbulence/SCALES__AdpEpsSpatial/GDM/
           !Forcing_Norm_Denom__av = ( Forcing_Norm_Denom__av * REAL(Number__av,pr) + MAXVAL(abs(u(:,n_var__AdpEpsSp))) )  /  REAL(Number__av+1,pr)
           !Number__av = Number__av + 1
           !u(:,n_var_Epsilon)       =   eps_in_SpatialSpace(:)  -  eps_in_SpatialSpace(:) * dt * Forcing_Factor__AdpEpsSp * ( abs(u(:,n_var__AdpEpsSp))/Forcing_Norm_Denom__av - Psgs_diss_goal__AdpEpsSp ) 
           !PRINT *, 'Number__av  ::::  ',                           Number__av 
           !PRINT *, 'Forcing_Norm_Denom__av  ::::  ',               Forcing_Norm_Denom__av 
           !PRINT *, 'MAXVAL(abs(u(:,n_var__AdpEpsSp)))  ::::  ',    MAXVAL(abs(u(:,n_var__AdpEpsSp))) 


  

           !!!!  For case ::   /Simulations/ForcedHomogeneousTurbulence/SCALES__AdpEpsSpatial/GDM/RSGSD/
           Forcing_Norm_Denom__av = ( Forcing_Norm_Denom__av * REAL(Number__av,pr) + MAXVAL(abs( u(:,n_var__AdpEpsSp) - u(:,n_var_RD)*Psgs_diss_goal__AdpEpsSp/(1-Psgs_diss_goal__AdpEpsSp) )) )  /  REAL(Number__av+1,pr)
           Number__av = Number__av + 1
           u(:,n_var_Epsilon)       =   eps_in_SpatialSpace(:)  -  eps_in_SpatialSpace(:) * dt * Forcing_Factor__AdpEpsSp * ( ( u(:,n_var__AdpEpsSp) - u(:,n_var_RD)*Psgs_diss_goal__AdpEpsSp/(1-Psgs_diss_goal__AdpEpsSp) )  /  Forcing_Norm_Denom__av )

           IF (par_rank.EQ.0) THEN
           PRINT *, 'MAXVAL( SGSD - RD*Goal/(1-Goal) )  ::::   ', MAXVAL( ( u(:,n_var__AdpEpsSp) - u(:,n_var_RD)*Psgs_diss_goal__AdpEpsSp/(1-Psgs_diss_goal__AdpEpsSp) )  /  Forcing_Norm_Denom__av )
           PRINT *, 'MINVAL( SGSD - RD*Goal/(1-Goal) )  ::::   ', MINVAL( ( u(:,n_var__AdpEpsSp) - u(:,n_var_RD)*Psgs_diss_goal__AdpEpsSp/(1-Psgs_diss_goal__AdpEpsSp) )  /  Forcing_Norm_Denom__av )
           END IF
           !u(:,n_var_Epsilon)       =   eps_in_SpatialSpace(:)  -  eps_in_SpatialSpace(:) * dt * Forcing_Factor__AdpEpsSp * ( u(:,n_var__AdpEpsSp) - u(:,n_var_RD)*Psgs_diss_goal__AdpEpsSp/(1-Psgs_diss_goal__AdpEpsSp) ) 
           !PRINT *, 'MAXVAL( SGSD - RD*Goal/(1-Goal) )  ::::   ', MAXVAL( u(:,n_var__AdpEpsSp) - u(:,n_var_RD)*Psgs_diss_goal__AdpEpsSp/(1-Psgs_diss_goal__AdpEpsSp) )
           !PRINT *, 'MINVAL( SGSD - RD*Goal/(1-Goal) )  ::::   ', MINVAL( u(:,n_var__AdpEpsSp) - u(:,n_var_RD)*Psgs_diss_goal__AdpEpsSp/(1-Psgs_diss_goal__AdpEpsSp) )



           ! u(:,n_var_Epsilon)       =   eps_in_SpatialSpace(:)  -  eps_in_SpatialSpace(:) * 0.03 * sign(1.0_pr ,  u(:,n_var__AdpEpsSp) - u(:,n_var_RD)*Psgs_diss_goal__AdpEpsSp/(1-Psgs_diss_goal__AdpEpsSp)) 
           ! 0.03 ~=  t_eddy / 2
  
           !PRINT *, 'Number__av  ::::  ',                           Number__av 
           !PRINT *, 'Forcing_Norm_Denom__av  ::::  ',               Forcing_Norm_Denom__av 
           !PRINT *, 'MAXVAL(abs(u(:,n_
            

  



       ! Bounding Epsilon 
       Do i=1, nwlt
          !u(:,n_var_Epsilon) = MAX( eps_min__AdpEpsSp,  MIN( eps_max__AdpEpsSp, u(:,n_var_Epsilon) ) )
           u(i,n_var_Epsilon) = MAX( eps_min__AdpEpsSp,  MIN( eps_max__AdpEpsSp, u(i,n_var_Epsilon) ) )
       END DO

      !IF (par_rank.EQ.0)
      !PRINT *, ' ??????????????????????????????????????????????????????? '
      !PRINT *, ' ????? n_var_Epsilon              ::::  ',  n_var_Epsilon
      !PRINT *, ' ????? MAXVAL u(i,n_var_Epsilon)  ::::  ',  MAXVAL(u(:,n_var_Epsilon))
      !PRINT *, ' ????? MINVAL u(i,n_var_Epsilon)  ::::  ',  MINVAL(u(:,n_var_Epsilon))
      !PRINT *, ' ??????????????????????????????????????????????????????? '
      !ENDIF
           
       eps_in_SpatialSpace(:)  =   u(:,n_var_Epsilon)
       


       END IF   ! IF (iwrite <= 1) THEN     ! IF (t_local <= 0.01) THEN
       
    END IF   ! IF( do_Adp_Eps_Spatial==.TRUE. ) THEN 







    IF( do_Adp_Eps_Spatial_Evol==.TRUE. ) THEN 

       ! Bounding Epsilon 
       Do i=1, nwlt
          !u(:,n_var_EpsilonEvol) = MAX( eps_min__AdpEpsSp,  MIN( eps_max__AdpEpsSp, u(:,n_var_EpsilonEvol) ) )
           u(i,n_var_EpsilonEvol) = MAX( eps_min__AdpEpsSp,  MIN( eps_max__AdpEpsSp, u(i,n_var_EpsilonEvol) ) )
       END DO
       
!       eps_in_SpatialSpace(:)  =   u(:,n_var_EpsilonEvol)

    END IF   ! IF( do_Adp_Eps_Spatial==.TRUE. ) THEN 

    
    
  END SUBROUTINE user_post_process__VT










  SUBROUTINE user_rhs__VT (user_rhs, u_integrated, du, d2u)
    IMPLICIT NONE
    
    REAL (pr), DIMENSION (ng,ne),     INTENT(IN)    :: u_integrated  ! 1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_rhs
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du, d2u

    REAL (pr), DIMENSION (ng)  :: Forcing_AdpEpsSpEvol               ! Forcing Term in RHS of Evolution Equation for "Lagrangian Variable Thresholding"
    INTEGER                    :: ie, shift, i
    INTEGER,   PARAMETER       :: meth=1



    IF( do_Adp_Eps_Spatial_Evol ) THEN  
    
        ie    =  n_var_EpsilonEvol
        shift = (n_var_EpsilonEvol-1)*ng
        
        CALL Calculate__Forcing_AdpEpsSpEvol ( Forcing_AdpEpsSpEvol )
    
        user_rhs(shift+1:shift+ng) = - u_integrated(:,1)*du(ie,:,1) - u_integrated(:,2)*du(ie,:,2) - u_integrated(:,3)*du(ie,:,3) &
                                     - Forcing_AdpEpsSpEvol(:) &
                                     + nu * SUM(d2u(ie,:,:),2)

        !DO i =shift+1, shift+ng
        !   user_rhs(i) = 0.0_pr
        !enddo


      !IF (par_rank.EQ.0)
      !PRINT *, ' ?????????????user_rhs__VT??????????? '
      !PRINT *, ' ????? ie (n_var_EpsilonEvol)     ::::  ',  ie, ' (', n_var_EpsilonEvol ,')'
      !PRINT *, ' ????? MAXVAL u(i,n_var_EpsilonEvol)  ::::  ',  MAXVAL(u(:,n_var_EpsilonEvol))
      !PRINT *, ' ????? MINVAL u(i,n_var_EpsilonEvol)  ::::  ',  MINVAL(u(:,n_var_EpsilonEvol))
      !PRINT *, ' ????? '
      !PRINT *, ' ????? ne                         ::::  ',  ne
      !PRINT *, ' ????? '
      !PRINT *, ' ????? n_var_Epsilon              ::::  ',  n_var_Epsilon
      !PRINT *, ' ????? MAXVAL u(i,n_var_Epsilon)  ::::  ',  MAXVAL(u(:,n_var_Epsilon))
      !PRINT *, ' ????? MINVAL u(i,n_var_Epsilon)  ::::  ',  MINVAL(u(:,n_var_Epsilon))
      !PRINT *, ' ????? MAXVAL eps_in_SpatialSpace(:)  ::::  ',  MAXVAL(eps_in_SpatialSpace(:))
      !PRINT *, ' ????? MINVAL eps_in_SpatialSpace(:)  ::::  ',  MINVAL(eps_in_SpatialSpace(:))
      !PRINT *, ' ??????????????????????????????????????????????????????? '
      !ENDIF

    END IF

  END SUBROUTINE user_rhs__VT










  SUBROUTINE user_Drhs__VT (user_Drhs, u, u_prev, du, d2u, meth)     !(user_Drhs, u, u_prev, du, d2u, meth)
    IMPLICIT NONE
    
    INTEGER,                             INTENT(IN)    :: meth    
    REAL (pr), DIMENSION (ng,ne),        INTENT(IN)    :: u, u_prev  ! u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (n),            INTENT(INOUT) :: user_Drhs
    REAL (pr), DIMENSION (2*ne,ng,dim),  INTENT(INOUT) :: du         ! 1st derivatives for u (in du(1:ne,:,:)) and u_prev_timestep (in du(ne+1:2*ne,:,:))
    REAL (pr), DIMENSION (ne  ,ng,dim),  INTENT(INOUT) :: d2u        ! 2nd derivatives for u 

    INTEGER :: ie, shift, i


    IF( do_Adp_Eps_Spatial_Evol ) THEN  
    
        ie    =  n_var_EpsilonEvol
        shift = (n_var_EpsilonEvol-1)*ng

        user_Drhs(shift+1:shift+ng) = - u_prev(:,1)*du(ie,:,1)    - u_prev(:,2)*du(ie,:,2)    - u_prev(:,3)*du(ie,:,3)     &
                                      -      u(:,1)*du(ne+ie,:,1) -      u(:,2)*du(ne+ie,:,2) -      u(:,3)*du(ne+ie,:,3) &
                                     !- Forcing_AdpEpsSpEvol(:) &
                                      + nu * SUM(d2u(ie,:,:),2)

        !DO i =shift+1, shift+ng
        !   user_Drhs(i) = 0.0_pr
        !enddo


      !IF (par_rank.EQ.0)
      !PRINT *, ' ?????????????user_Drhs__VT??????????? '
      !PRINT *, ' ????? ie (n_var_EpsilonEvol)     ::::  ',  ie, ' (', n_var_EpsilonEvol ,')'
      !PRINT *, ' ????? MAXVAL u(i,n_var_EpsilonEvol)  ::::  ',  MAXVAL(u(:,n_var_EpsilonEvol))
      !PRINT *, ' ????? MINVAL u(i,n_var_EpsilonEvol)  ::::  ',  MINVAL(u(:,n_var_EpsilonEvol))
      !PRINT *, ' ????? '
      !PRINT *, ' ????? ne                         ::::  ',  ne
      !PRINT *, ' ????? '
      !PRINT *, ' ????? n_var_Epsilon              ::::  ',  n_var_Epsilon
     !!PRINT *, ' ????? MAXVAL u(i,n_var_Epsilon)  ::::  ',  MAXVAL(u(:,n_var_Epsilon))         !!!  u(i,n_var_Epsilon)  is NOT accessible here
     !!PRINT *, ' ????? MINVAL u(i,n_var_Epsilon)  ::::  ',  MINVAL(u(:,n_var_Epsilon))         !!!  B/C  u((ng,ne)  where ne=n_integrated  is local here
      !PRINT *, ' ????? MAXVAL eps_in_SpatialSpace(:)  ::::  ',  MAXVAL(eps_in_SpatialSpace(:))
      !PRINT *, ' ????? MINVAL eps_in_SpatialSpace(:)  ::::  ',  MINVAL(eps_in_SpatialSpace(:))
      !PRINT *, ' ??????????????????????????????????????????????????????? '
      !ENDIF

    END IF

  END SUBROUTINE user_Drhs__VT










  SUBROUTINE user_Drhs_diag__VT (user_Drhs_diag, du_prev_timestep, du, d2u, meth)
    IMPLICIT NONE
    
    INTEGER,                          INTENT(IN)    :: meth
    REAL (pr), DIMENSION (n),         INTENT(INOUT) :: user_Drhs_diag
    REAL (pr), DIMENSION (ne,ng,dim), INTENT(INOUT) :: du_prev_timestep
    REAL (pr), DIMENSION (ng,dim),    INTENT(INOUT) :: du, d2u

    INTEGER :: ie, shift, i


    IF( do_Adp_Eps_Spatial_Evol ) THEN  
    
        ie    =  n_var_EpsilonEvol
        shift = (n_var_EpsilonEvol-1)*ng

        user_Drhs_diag(shift+1:shift+ng) = - u_prev_timestep(1:ng)*du(:,1) - u_prev_timestep(ng+1:2*ng)*du(:,2) - u_prev_timestep(2*ng+1:3*ng)*du(:,3) &
                                          !- Forcing_AdpEpsSpEvol(:) &
                                           + nu * SUM(d2u,2)
            

        !DO i =shift+1, shift+ng
        !   user_Drhs_diag(i) = 1.0_pr
        !enddo
        

      !IF (par_rank.EQ.0)
      !PRINT *, ' ?????????????user_Drhs_diag__VT??????????? '
      !PRINT *, ' ????? ie (n_var_EpsilonEvol)     ::::  ',  ie, ' (', n_var_EpsilonEvol ,')'
      !PRINT *, ' ????? MAXVAL u(i,n_var_EpsilonEvol)  ::::  ',  MAXVAL(u(:,n_var_EpsilonEvol))
      !PRINT *, ' ????? MINVAL u(i,n_var_EpsilonEvol)  ::::  ',  MINVAL(u(:,n_var_EpsilonEvol))
      !PRINT *, ' ????? '
      !PRINT *, ' ????? ne                         ::::  ',  ne
      !PRINT *, ' ????? '
      !PRINT *, ' ????? n_var_Epsilon              ::::  ',  n_var_Epsilon
      !PRINT *, ' ????? MAXVAL u(i,n_var_Epsilon)  ::::  ',  MAXVAL(u(:,n_var_Epsilon))
      !PRINT *, ' ????? MINVAL u(i,n_var_Epsilon)  ::::  ',  MINVAL(u(:,n_var_Epsilon))
      !PRINT *, ' ????? MAXVAL eps_in_SpatialSpace(:)  ::::  ',  MAXVAL(eps_in_SpatialSpace(:))
      !PRINT *, ' ????? MINVAL eps_in_SpatialSpace(:)  ::::  ',  MINVAL(eps_in_SpatialSpace(:))
      !PRINT *, ' ??????????????????????????????????????????????????????? '
      !ENDIF

    END IF

  END SUBROUTINE user_Drhs_diag__VT










  SUBROUTINE Calculate__Forcing_AdpEpsSpEvol ( Forcing_AdpEpsSpEvol_out )
    USE parallel
    IMPLICIT NONE
    
    REAL (pr), DIMENSION (ng), INTENT(INOUT)   :: Forcing_AdpEpsSpEvol_out        ! Forcing Term in RHS of Evolution Equation for "Lagrangian Variable Thresholding"

    REAL (pr) :: Goal_Ratio
    
    

    IF( do_Adp_Eps_Spatial_Evol ) THEN  
    
           !!!!  For case ::   /Simulations/ForcedHomogeneousTurbulence/SCALES__AdpEpsSpatial/GDM/RSGSD/
           
           Goal_Ratio                    = Psgs_diss_goal__AdpEpsSp/(1-Psgs_diss_goal__AdpEpsSp)           
                      
           Forcing_Norm_Denom__av_Evol   = (  Forcing_Norm_Denom__av_Evol * REAL(Number__av_Evol,pr) &
                                            + MAXVAL(abs( u(:,n_var_SGSD) - u(:,n_var_RD)*Goal_Ratio )) )  /  REAL(Number__av_Evol+1,pr)
           
           Number__av_Evol               = Number__av_Evol + 1
           
           
           Forcing_AdpEpsSpEvol_out =    Forcing_Factor__AdpEpsSp &
                                      * ( u(:,n_var_SGSD) - u(:,n_var_RD)*Goal_Ratio ) &
                                      /  Forcing_Norm_Denom__av_Evol

           IF (par_rank.EQ.0) THEN
               PRINT *, '*****Calculate__Forcing_AdpEpsSpEvol***** '
               !PRINT *, 'MAXVAL( SGSD - RD*Goal/(1-Goal) )  ::::   ', MAXVAL( ( u(:,n_var_SGSD) - u(:,n_var_RD)*Goal_Ratio ) / Forcing_Norm_Denom__av_Evol )
               !PRINT *, 'MINVAL( SGSD - RD*Goal/(1-Goal) )  ::::   ', MINVAL( ( u(:,n_var_SGSD) - u(:,n_var_RD)*Goal_Ratio ) / Forcing_Norm_Denom__av_Evol )
               PRINT *, '  MaxVal & MinVal   of   Forcing_AdpEpsSpEvol '
               PRINT *, 'MAXVAL( Fc * (SGSD - RD*Goal/(1-Goal))/TimeAverage(MaxVal...) )  ::::   ', MAXVAL( Forcing_AdpEpsSpEvol_out )
               PRINT *, 'MINVAL( Fc * (SGSD - RD*Goal/(1-Goal))/TimeAverage(MaxVal...) )  ::::   ', MINVAL( Forcing_AdpEpsSpEvol_out )
               PRINT *, '***************************************** '
           END IF
           
      !IF (par_rank.EQ.0)
      !PRINT *, ' ?????????????Calculate__Forcing_AdpEpsSpEvol??????????? '
      !PRINT *, ' ????? n_var_EpsilonEvol     ::::  ',  n_var_EpsilonEvol
      !PRINT *, ' ????? MAXVAL u(i,n_var_EpsilonEvol)  ::::  ',  MAXVAL(u(:,n_var_EpsilonEvol))
      !PRINT *, ' ????? MINVAL u(i,n_var_EpsilonEvol)  ::::  ',  MINVAL(u(:,n_var_EpsilonEvol))
      !PRINT *, ' ????? '
      !PRINT *, ' ????? n_var_Epsilon              ::::  ',  n_var_Epsilon
      !PRINT *, ' ????? MAXVAL u(i,n_var_Epsilon)  ::::  ',  MAXVAL(u(:,n_var_Epsilon))
      !PRINT *, ' ????? MINVAL u(i,n_var_Epsilon)  ::::  ',  MINVAL(u(:,n_var_Epsilon))
      !PRINT *, ' ????? MAXVAL eps_in_SpatialSpace(:)  ::::  ',  MAXVAL(eps_in_SpatialSpace(:))
      !PRINT *, ' ????? MINVAL eps_in_SpatialSpace(:)  ::::  ',  MINVAL(eps_in_SpatialSpace(:))
      !PRINT *, ' ??????????????????????????????????????????????????????? '
      !ENDIF
      
    END IF

  END SUBROUTINE Calculate__Forcing_AdpEpsSpEvol


END MODULE VT
