MODULE user_case

  USE precision
  USE wlt_vars
  USE wavelet_filters_mod
  USE elliptic_mod
  USE elliptic_vars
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
  !
  ! case specific variables
  !

  REAL (pr) :: peakchange, Amp_in, Dfac, alphcoef, mytol
  REAL (pr) :: Tconst, Ptop
  REAL (pr), ALLOCATABLE, DIMENSION (:) ::  mu_in, kk_in, cp_in, MW_in, gamm  
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: bD_in, gr_in
  REAL (pr), ALLOCATABLE, DIMENSION (:,:), PRIVATE :: myYtmp
  INTEGER n_var_pressure  ! start of pressure in u array
  REAL (pr) :: Re, Pra, Sc, Fr, At, icerfdelta, ictanhdelta
  INTEGER :: Nspec
  INTEGER :: nden, neng, nprs
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: ks
  INTEGER, ALLOCATABLE :: nvel(:),nspc(:) 
  LOGICAL, PARAMETER :: NS=.TRUE. ! if NS=.TRUE. - Navier-Stoke, else Euler
  LOGICAL, PARAMETER :: NSdiag=.TRUE. ! if NSdiag=.TRUE. - use viscous terms in user_rhs_diag
  LOGICAL :: GRAV, doicdiff, diffalldir, stepic, puseX
  LOGICAL :: adaptAt, AmpisA, zerovelIC, pflat, perturbIC, useerf, hydropic, hydroln, findpwall

CONTAINS

   SUBROUTINE  user_setup_pde ( VERB ) 
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, l
    CHARACTER(LEN=8) :: specnum
    PRINT * ,''
    PRINT *, '**********************Setting up PDE*****************'
    PRINT * ,'CASE: Turbulent mixing '
    PRINT *, '*****************************************************'

    n_integrated = dim + 1 + Nspec 
    n_time_levels = 1  !--3 time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 1
    n_var = n_var_time_levels + n_var_additional !--Total number of variables

    n_var_exact = 0

    n_var_pressure  = n_var_time_levels + 1 !pressure

!***********Variable orders, ensure 1:dim+1+Nspec are density, velocity(dim), energy, species(Nspec-1)**************
    IF (ALLOCATED(nvel)) DEALLOCATE(nvel)
    IF (ALLOCATED(nspc)) DEALLOCATE(nspc)

    ALLOCATE(nvel(dim),nspc(Nspec-1))

    nden = 1
    DO i=1,dim 
       nvel(i) = i+1
    END DO
    neng = dim+2
    DO i=1,Nspec-1
       nspc(i) = dim+2+i
    END DO
    nprs = dim+2+Nspec

!    nden = dim+Nspec+1
!    DO i=1,dim 
!       nvel(i) = i
!    END DO
!    neng = dim+Nspec
!    DO i=1,Nspec-1
!       nspc(i) = dim+i
!    END DO
!    nprs = dim+2+Nspec
!******************************************************************************************************************
    !
    !--Allocate logical arrays 
    !  Must be done after setting number of different types of variables
    !  and before setting logical variable mapping arrays
    !
    CALL alloc_variable_mappings
    !
    ! Fill in variable names for default variables for integration meth 2
    ! These may be changed in the call to the user specified routine
    !  user_setup_pde()
    !
    ! In integrated variables (3D)
    WRITE (u_variable_names(nden), u_variable_names_fmt) 'Density_rho  '
    WRITE (u_variable_names(nvel(1)), u_variable_names_fmt) 'X-Momentum  '
    WRITE (u_variable_names(nvel(2)), u_variable_names_fmt) 'Y-Momentum  '
    IF (dim.eq.3) WRITE (u_variable_names(nvel(3)), u_variable_names_fmt) 'Z-Momentum  '
    WRITE (u_variable_names(neng), u_variable_names_fmt) 'E_Total  '
    DO l=1,Nspec-1      
       WRITE (specnum,'(I8)') l          
       WRITE (u_variable_names(nspc(l)), u_variable_names_fmt) TRIM('Species_Scalar_'//ADJUSTL(TRIM(specnum)))//'  '
    END DO
    WRITE (u_variable_names(nprs), u_variable_names_fmt) 'Pressure  '
    !
    ! setup logical variable mapping arrays
    ! This defined which variables are used for adaptation, Which need to be interpololated to the new grid at 
    ! each time step, which are saved, and for which we have an exect solutiuon we want to check at each time step
    !
    !
    ! setup which components we will base grid adaptation on.
    !
    n_var_adapt = .FALSE. !intialize
    n_var_adapt(1:n_integrated+1,0)     = .TRUE. !--Initially adapted variables at first time level
    n_var_adapt(neng,0)                = .FALSE. !no adaptation on energy
    n_var_adapt(1:n_integrated+1,1)     = .TRUE. !--After first time step adapt on 
    n_var_adapt(neng,1)                = .FALSE. !no adaptation on energy

    !n_var_adapt(2:dim+1,0)                = .FALSE. !no adaptation on velocity
    !n_var_adapt(2:dim+1,1)                = .FALSE. !no adaptation on velocity

    !n_var_adapt(1,0)                = .FALSE. !no adaptation on density
    !n_var_adapt(1,1)                = .FALSE. !no adaptation on density

    !n_var_adapt(dim+3,0)                = .FALSE. !no adaptation on scalar
    !n_var_adapt(dim+3,1)                = .FALSE. !no adaptation on scalar

    !n_var_adapt(dim+4,0)                = .FALSE. !no adaptation on pressure
    !n_var_adapt(dim+4,1)                = .FALSE. !no adaptation on pressure


    !--integrated variables at first time level

    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    n_var_interpolate        = .FALSE. !intialize
    n_var_interpolate(1:n_var,0) = .TRUE.  

    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate(1:n_var,1) = .TRUE. 

    !
    ! setup which components we have an exact solution for
    !
    n_var_exact_soln = .FALSE. !intialize
   ! n_var_exact_soln(1:dim+2,0:1) = .TRUE.

    !
    ! setup which variables we will save the solution
    !
    n_var_save = .FALSE. !intialize 
    n_var_save(1:n_var) = .TRUE. ! save all for restarting code

    !
    !--Time level counters for NS integration
    !   Used for integration meth2
    ! n0 is current time step
    ! n1 is t_n-1 time step
    ! n2 is t_n-2 time step
    !
    n0 = 1; n1 = n0+dim; n2 = n1+dim

    !
    ! Set the maximum number of components for which we have an exact solution
    !
    n_var_exact = MAX( COUNT(n_var_exact_soln(:,0)),COUNT(n_var_exact_soln(:,1)) )

    !
    ! Setup a scaleCoeff array if we want to tweak the scaling of a variable
    ! ( if scaleCoeff < 1.0 then more points will be added to grid 
    !
    ALLOCATE ( scaleCoeff(1:n_var) )
    scaleCoeff = 1.0_pr
!!$    scaleCoeff(5) = 0.1_pr


    PRINT *, 'n_integrated = ',n_integrated 
    PRINT *, 'n_time_levels = ',n_time_levels
    PRINT *, 'n_var_time_levels = ',n_var_time_levels 
    PRINT *, 'n_var = ',n_var 
    PRINT *, 'n_var_exact = ',n_var_exact 
    PRINT *, '*******************Variable Names*******************'
    DO i = 1,n_var
       WRITE (*, u_variable_names_fmt) u_variable_names(i)
    END DO
    PRINT *, '****************************************************'

  END SUBROUTINE  user_setup_pde


  !
  ! Set the exact solution for comparison to the simulated solution
  !
  ! u          - array to fill in the exact solution
  ! nlocal       - number of active wavelets   
  ! ne_local        - total number of equations
  ! t          - time of current time step 
  ! l_n_var_exact_soln_index - index into the elements of u for which we need to 
  !                            find the exact solution
  SUBROUTINE  user_exact_soln (u, nlocal,  t_local, l_n_var_exact_soln)  
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) ::  t_local
    REAL (pr), DIMENSION (nlocal,n_var_exact), INTENT (INOUT) :: u
    LOGICAL , INTENT (IN) :: l_n_var_exact_soln(n_var)
    INTEGER :: i

  END SUBROUTINE  user_exact_soln

  SUBROUTINE user_initial_conditions (u, nlocal, ne_local, t_local, scl, scl_fltwt,iter)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: u
    REAL (pr)  :: scl(1:n_var),scl_fltwt
    REAL (pr), INTENT (IN) :: t_local
    INTEGER, INTENT (INOUT) :: iter
    INTEGER :: i, j
   ! 
   ! User defined variables
   !

    REAL (pr) :: cp, R,gamm0, zdiff, mygr, myy, lammag, tempuse, Amp, pshift, minzdiff
    REAL (pr) :: nold, nnew, ntem, iterdiff, mydel, curtau, fofn, deln, delnold, delfofn
    REAL (pr) :: myG1, myF1, myA1, myG2, myF2, myA2
    REAL (pr) :: diffdt, difft, curt
    REAL (pr), DIMENSION (dim) :: Lxyz
    REAL (pr), DIMENSION (dim-1) :: lams
    REAL (pr), DIMENSION (2,Nspec) :: lamda
    REAL (pr), DIMENSION (Nspec) :: pureX, pureY, pureR, pureg, puregamma
    REAL (pr), DIMENSION (dim) :: delxyz
    REAL (pr), DIMENSION (Nspec-1,nlocal,dim) :: du
    REAL (pr), DIMENSION (Nspec-1,nlocal,dim) :: d2u
    INTEGER :: myiter, bigi
    INTEGER :: Nt, tstp, minzloc
    INTEGER, PARAMETER :: methpd=5, methdiff=1, IDdiff=01

 IF (IC_restart ) THEN !in the case of restart
    !if restarts - DO NOTHING
 ELSE IF (IC_from_file) THEN  ! Initial conditions read from data file 
    !
    ! Modify appropriate values
    ! 
 ELSE 
     Lxyz(1:dim)=xyzlimits(2,1:dim)-xyzlimits(1,1:dim)
     lams(1:dim-1)=ks(1:dim-1)*2.0_pr*pi/Lxyz(2:dim)
     lammag=SQRT(SUM(lams(1:dim-1)**2))

     pureX(1)=1.0_pr-peakchange
     pureX(2)=1.0_pr-pureX(1)
     pureY(:)=MW_in(:)*pureX(:)/SUM(MW_in(:)*pureX(:))
     pureg(:)=pureY(:)*gr_in(1)+(1.0_pr-pureY(:))*gr_in(2)
     pureR(:)=pureY(:)/MW_in(1)+(1.0_pr-pureY(:))/MW_in(2)
     puregamma(:)=pureY(:)*cp_in(1)+(1.0_pr-pureY(:))*cp_in(2)  !cp
     puregamma(:)=puregamma(:)/(puregamma(:)-pureR(:))  !gamma=cp/(cp-R)

     PRINT *,'MW_in:', MW_in
     PRINT *,'cp_in:', cp_in
     PRINT *,'gamm: ', gamm
     PRINT *,'At:   ', At
     PRINT *,'pureX:', pureX
     PRINT *,'pureY:', pureY
     PRINT *,'pureR:', pureR
     PRINT *,'pureg:', pureg
     PRINT *,'puregamma:', puregamma

     !___________________________Finding n___________________________
     nold=1.0_pr
     iterdiff=10.0_pr
     mydel=1.0e-8_pr
     myiter=1
     curtau=0.1_pr
     PRINT *,'ENTERING MY NEWTON METHOD FOR n... ','n=',nold
     DO WHILE (iterdiff>1.0e-13_pr)
        DO bigi=1,2
           ntem=nold
           IF (bigi.eq.1) ntem=ntem+mydel 

           !************n=f(n) starts here for given ntem resulting fofn****************
 
           DO j=1,Nspec
              lamda(:,j)=pureg(j)/2.0_pr/Fr**2/Tconst/pureR(j)    
              tempuse = 1.0_pr + ntem**2/lammag**2/puregamma(j)/Tconst/pureR(j) + &
                        (puregamma(j)-1.0_pr)/puregamma(j)/pureR(j)/Tconst*(pureg(j)/Fr**2/ntem)**2 + &
                        (pureg(j)/2.0_pr/Fr**2/lammag/Tconst/pureR(j))**2
              lamda(1,j)=lamda(1,j)+lammag*SQRT(tempuse) 
              lamda(2,j)=lamda(2,j)-lammag*SQRT(tempuse) 
           END DO
      
           myG1=lamda(1,1)*DEXP(-lamda(1,1)*xyzlimits(2,1))-lamda(2,1)*DEXP(-lamda(2,1)*xyzlimits(2,1))
           myF1=           DEXP(-lamda(1,1)*xyzlimits(2,1))-           DEXP(-lamda(2,1)*xyzlimits(2,1))
           myG2=lamda(1,2)*DEXP(-lamda(1,2)*xyzlimits(1,1))-lamda(2,2)*DEXP(-lamda(2,2)*xyzlimits(1,1))
           myF2=           DEXP(-lamda(1,2)*xyzlimits(1,1))-           DEXP(-lamda(2,2)*xyzlimits(1,1))
           myA1=ntem**2/pureR(1)/Tconst+lammag**2*puregamma(1)
           myA2=ntem**2/pureR(2)/Tconst+lammag**2*puregamma(2)

           fofn=lammag**2*myF1*myF2/Fr**2*(pureg(1)*puregamma(1)*myA2/pureR(1) - pureg(2)*puregamma(2)*myA1/pureR(2)) / &
                                          (puregamma(2)/pureR(2)*myG2*myA1*myF1-puregamma(1)/pureR(1)*myG1*myA2*myF2) - ntem**2

           !************n=f(n)  ends  here for given ntem resulting fofn**************** 

           IF (bigi.eq.1) delfofn=fofn
        END DO
        deln=fofn*mydel/(fofn-delfofn)  
        IF (myiter.ne.1) curtau = curtau*delnold/(delnold-deln)
        delnold=deln
        nold=deln*curtau+nold
        iterdiff=abs(deln)

        PRINT *, 'During iter ', myiter, ' max diff = ', iterdiff 
        PRINT *, 'n=', nold
        PRINT *, 'tau=',curtau
        myiter=myiter+1
     END DO
     PRINT *,'LEAVING  MY NEWTON METHOD FOR n... ','n=',nold
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Finding n^^^^^^^^^^^^^^^^^^^^^^^^^^^

     IF (AmpisA) THEN
        Amp=Amp_in
     ELSE
        Amp=nold*Amp_in/2.0_pr
     END IF
 
     IF (zerovelIC) THEN
     !___________________________Setting up X and Y and R___________________________
        IF (stepic) THEN
           DO i=1,nlocal
              zdiff=(x(i,1) - 2.0*Amp/nold*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1)))) 
              IF (zdiff .gt. 0.0_pr) THEN
                 u(i,nspc(1))=1.0_pr-peakchange
              ELSE
                 u(i,nspc(1))=peakchange
              END IF
           END DO
        ELSE IF (doicdiff) THEN
           DO i=1,nlocal
              zdiff=(x(i,1) - 2.0*Amp/nold*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1)))) 
              IF (zdiff .gt. 0.0_pr) THEN
                 u(i,nspc(1))=1.0_pr-peakchange
              ELSE
                 u(i,nspc(1))=peakchange
              END IF
           END DO
           delxyz(:)=(xyzlimits(2,:)-xyzlimits(1,:))/REAL(mxyz(:)*2**(j_mx-1),pr)  !delxyz=L/N in every direction
           diffdt=Dfac/2.0_pr/(SUM(1.0_pr/delxyz(:)**2))
           difft=4.0_pr*alphcoef/(SUM(1.0_pr/delxyz(:)**2)) 
           Nt=CEILING(difft/diffdt)
           tstp=0
           curt=0.0_pr
           PRINT *, '*******BEFORE INITIALIZATION DIFFUSION*******'
           IF (diffalldir) THEN
              PRINT *, 'DIFFUSING IN ALL DIRECTIONS'
           ELSE
              PRINT *, 'DIFFUSING ONLY IN THE X-DIRECTION'
           END IF
           WRITE(*,'("diff dt=",E12.5,"  stop t=",E12.5,"  Nt=",I5)') diffdt, difft, Nt
           DO WHILE(curt.lt.difft)  
              curt=curt+diffdt
              tstp=tstp+1   
              CALL c_diff_fast(u(:,nspc(1):nspc(Nspec-1)), du(1:Nspec-1,:,:), d2u(1:Nspec-1,:,:), j_lev, nlocal, methdiff, IDdiff, Nspec-1, 1,Nspec-1)
              DO i=1,Nspec-1
                 IF (diffalldir) THEN
                    u(:,nspc(i))=u(:,nspc(i))+diffdt*SUM(d2u(i,:,:),DIM=2)
                 ELSE
                    u(:,nspc(i))=u(:,nspc(i))+diffdt*d2u(i,:,1)
                 END IF
              END DO
           END DO
           PRINT *, '********AFTER INITIALIZATION DIFFUSION*******'
           WRITE(*,'("diff dt=",E12.5,"    stop t=",E12.5,"         Nt=",I5)') diffdt, difft, Nt
           WRITE(*,'("diff dt=",E12.5,"  actual t=",E12.5,"  actual Nt=",I5)') diffdt, curt, tstp
        ELSE
           IF (useerf) THEN
              DO i=1,nlocal
                 zdiff=(x(i,1) - 2.0*Amp/nold*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1)))) 
                 u(i,nspc(1)) = 1.0_pr/2.0_pr +  (1.0_pr/2.0_pr - peakchange) * DERF(zdiff/icerfdelta)
              END DO
           ELSE
              DO i=1,nlocal
                 zdiff=(x(i,1) - 2.0*Amp/nold*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1)))) 
                 u(i,nspc(1)) = 1.0_pr/2.0_pr +  (1.0_pr/2.0_pr - peakchange) * TANH(zdiff/ictanhdelta)
              END DO
           END IF
        END IF

        u(:,neng)=u(:,nspc(1)) !storing X as energy        
        u(:,neng)=(u(:,neng)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !undo-ing the peakchange, to be used for discountinuous field solutions.
        u(:,nspc(1))=MW_in(1)*u(:,nspc(1))/(MW_in(1)*u(:,nspc(1))+MW_in(2)*(1.0_pr-u(:,nspc(1))))   !Y from X 

        u(:,nvel(1)) = 0.0_pr
        DO i=1,Nspec-1
           u(:,nvel(1)) = u(:,nvel(1)) + u(:,nspc(i))/MW_in(i)
        END DO
        u(:,nvel(1)) = u(:,nvel(1)) + (1.0_pr-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2))/MW_in(Nspec)  !R
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Setting up X and Y and R^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________Setting up pressure and density___________________________
        IF (puseX) THEN
           DO i=1,nlocal
              zdiff=(x(i,1) - 2.0*Amp/nold*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
              u(i,nprs)=u(i,neng)*DEXP(-pureg(1)/Fr**2/pureR(1)/Tconst*zdiff)+(1.0_pr-u(i,neng))*DEXP(-pureg(2)/Fr**2/pureR(2)/Tconst*zdiff)
           END DO
        ELSE IF (stepic) THEN
           DO i=1,nlocal
              IF (pflat) THEN
                 zdiff=x(i,1)  !use flat interface for pressure
              ELSE 
                 zdiff=(x(i,1) - 2.0*Amp/nold*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
              END IF
              IF (zdiff .gt. 0.0_pr) THEN
                 u(i,nprs)=DEXP(-pureg(1)/Fr**2/pureR(1)/Tconst*zdiff)
              ELSE
                 u(i,nprs)=DEXP(-pureg(2)/Fr**2/pureR(2)/Tconst*zdiff)
              END IF
           END DO
        ELSE IF (doicdiff) THEN
           DO i=1,nlocal
              IF (pflat) THEN
                 zdiff=x(i,1)  !use flat interface for pressure
              ELSE 
                 zdiff=(x(i,1) - 2.0*Amp/nold*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
              END IF
              IF (zdiff .gt. 0.0_pr) THEN
                 u(i,nprs)=DEXP(-pureg(1)/Fr**2/pureR(1)/Tconst*zdiff)
              ELSE
                 u(i,nprs)=DEXP(-pureg(2)/Fr**2/pureR(2)/Tconst*zdiff)
              END IF
           END DO
           delxyz(:)=(xyzlimits(2,:)-xyzlimits(1,:))/REAL(mxyz(:)*2**(j_mx-1),pr)  !delxyz=L/N in every direction
           diffdt=Dfac/2.0_pr/(SUM(1.0_pr/delxyz(:)**2))
           difft=4.0_pr*alphcoef/(SUM(1.0_pr/delxyz(:)**2)) 
           Nt=CEILING(difft/diffdt)
           tstp=0
           curt=0.0_pr
           PRINT *, '*******BEFORE INITIALIZATION DIFFUSION FOR PRESSURE*******'
           IF (diffalldir) THEN
              PRINT *, 'DIFFUSING IN ALL DIRECTIONS'
           ELSE
              PRINT *, 'DIFFUSING ONLY IN THE X-DIRECTION'
           END IF
           WRITE(*,'("diff dt=",E12.5,"  stop t=",E12.5,"  Nt=",I5)') diffdt, difft, Nt
           DO WHILE(curt.lt.difft)  
              curt=curt+diffdt
              tstp=tstp+1   
              CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, methdiff, IDdiff, 1, 1, 1)
              IF (diffalldir) THEN
                 u(:,nprs)=u(:,nprs)+diffdt*SUM(d2u(1,:,:),DIM=2)
              ELSE
                 u(:,nprs)=u(:,nprs)+diffdt*d2u(1,:,1)
              END IF
           END DO
           PRINT *, '********AFTER INITIALIZATION DIFFUSION FOR PRESSURE*******'
           WRITE(*,'("diff dt=",E12.5,"    stop t=",E12.5,"         Nt=",I5)') diffdt, difft, Nt
           WRITE(*,'("diff dt=",E12.5,"  actual t=",E12.5,"  actual Nt=",I5)') diffdt, curt, tstp
        ELSE 
           DO i=1,nlocal
              IF (pflat) THEN
                 zdiff=x(i,1)  !use flat interface for pressure
              ELSE 
                 zdiff=(x(i,1) - 2.0*Amp/nold*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
              END IF
              mygr=0.0_pr
              DO j=1,Nspec-1
                 mygr=mygr+gr_in(j)*u(i,nspc(j))
              END DO
              mygr=mygr+gr_in(Nspec)*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))))  !next line gives p0
              IF (useerf) THEN
                 u(i,nprs)=DEXP(-mygr/Fr**2/Tconst*(zdiff+At*(1.0_pr-2.0_pr*peakchange)*(zdiff*DERF(zdiff/icerfdelta)+(DEXP(-(zdiff/icerfdelta)**2)-1.0_pr)*icerfdelta/SQRT(pi))))
              ELSE
                 u(i,nprs)=DEXP(-mygr/Fr**2/Tconst*(zdiff+At*ictanhdelta*(1.0_pr-2.0_pr*peakchange)*DLOG(DCOSH(zdiff/ictanhdelta))))
              END IF
           END DO
        END IF

        IF (hydropic) THEN   !Above was to get initial p
           IF (hydroln .OR. findpwall) THEN
              Ptop=MINVAL(u(:,nprs))
              u(:,nprs)=DLOG(u(:,nprs))
              IF (ALLOCATED(myYtmp)) DEALLOCATE(myYtmp)
              ALLOCATE(myYtmp(nlocal,Nspec-1))
              DO i=1,Nspec-1
                 myYtmp(:,i)=u(:,nspc(i))
              END DO
              CALL my_hydropressln(u(:,nprs),nlocal) ! ln(pressure)
              DEALLOCATE(myYtmp)
              minzdiff=Lxyz(1)
              minzloc=1
              DO i=1,nlocal
                 IF (pflat) THEN
                    zdiff=x(i,1)  !use flat interface for pressure
                 ELSE 
                    zdiff=(x(i,1) - 2.0*Amp/nold*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
                 END IF
                 IF (ABS(zdiff) < minzdiff) THEN
                    minzloc=i
                    minzdiff=ABS(zdiff)
                 END IF   
              END DO
              pshift=-u(minzloc,nprs)
              PRINT *, 'SHIFTING LN[PRESSURE] AFTER LINSOLVE'
              PRINT *, 'MINZDIFF=', minzdiff, ' MINZLOC=', minzloc
              PRINT *, 'ln(p(minzloc))=', u(minzloc,nprs), ' lnpshift=', pshift
              PRINT *, 'lnPtop=', Ptop
              u(:,nprs)=u(:,nprs)+pshift
              PRINT *, 'AFTER SHIFTING LN[PRESSURE]'
              PRINT *, 'new ln(p(minzloc))', u(minzloc,nprs)    
              u(:,nprs)=DEXP(u(:,nprs))
           END IF
           IF (NOT(hydroln)) THEN
              Ptop=MINVAL(u(:,nprs))
              IF (ALLOCATED(myYtmp)) DEALLOCATE(myYtmp)
              ALLOCATE(myYtmp(nlocal,Nspec-1))
              DO i=1,Nspec-1
                 myYtmp(:,i)=u(:,nspc(i))
              END DO
u(:,nprs)=DEXP(-x(:,1))
Ptop=MINVAL(u(:,nprs))
              CALL my_hydropress(u(:,nprs),nlocal) ! pressure
              DEALLOCATE(myYtmp)
              minzdiff=Lxyz(1)
              minzloc=1
              DO i=1,nlocal
                 IF (pflat) THEN
                    zdiff=x(i,1)  !use flat interface for pressure
                 ELSE 
                    zdiff=(x(i,1) - 2.0*Amp/nold*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
                 END IF
                 IF (ABS(zdiff) < minzdiff) THEN
                    minzloc=i
                    minzdiff=ABS(zdiff)
                 END IF   
              END DO
              pshift=1.0_pr-u(minzloc,nprs)
              PRINT *, 'SHIFTING PRESSURE AFTER LINSOLVE'
              PRINT *, 'MINZDIFF=', minzdiff, ' MINZLOC=', minzloc
              PRINT *, 'p(minzloc)=', u(minzloc,nprs), ' pshift=', pshift
              PRINT *, 'Ptop=', Ptop
!              u(:,nprs)=u(:,nprs)+pshift
!              PRINT *, 'AFTER SHIFTING PRESSURE'
!              PRINT *, 'new p(minzloc)', u(minzloc,nprs)    
           END IF
        END IF

        u(:,nden) = u(:,nprs)/u(:,nvel(1))/Tconst !rho0=p0/(R*T)
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Setting up pressure and density^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________Checking gradient of pressure___________________________
        !CHECKING THAT dp/dz=-rho*g
        CALL c_diff_fast(DLOG(u(:,nprs)), du(1,:,:), d2u(1,:,:), j_lev, nlocal, methpd, 10, 1, 1, 1) ! dp/dz

        DO i=1,nlocal
           mygr=0.0_pr
           DO j=1,Nspec-1
              mygr=mygr+gr_in(j)*u(i,nspc(j))
           END DO
           mygr=mygr+gr_in(Nspec)*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
           u(i,nvel(2))=du(1,i,1)+mygr/Fr**2/u(i,nvel(1))/Tconst
        END DO
        PRINT *, 'MAXDIFF[dln(p)/dz + g/Fr^2/R/T0]=',MAXVAL(ABS(u(:,nvel(2))))
        PRINT *, 'MAXLOCA[dln(p)/dz + g/Fr^2/R/T0]=',MAXLOC(ABS(u(:,nvel(2))))
        PRINT *, 'MAXLOCX[dln(p)/dz + g/Fr^2/R/T0]=',x(MAXLOC(ABS(u(:,nvel(2)))),1)
        PRINT *, 'MAXLOCY[dln(p)/dz + g/Fr^2/R/T0]=',x(MAXLOC(ABS(u(:,nvel(2)))),2)
        PRINT *, ' '

        DO i=1,nlocal
           u(i,nvel(2))=du(1,i,1)
        END DO
        PRINT *, 'MAXDIFF[dln(p)/dz]=',MAXVAL(ABS(u(:,nvel(2))))
        PRINT *, 'MAXLOCA[dln(p)/dz]=',MAXLOC(ABS(u(:,nvel(2))))
        PRINT *, 'MAXLOCX[dln(p)/dz]=',x(MAXLOC(ABS(u(:,nvel(2)))),1)
        PRINT *, 'MAXLOCY[dln(p)/dz]=',x(MAXLOC(ABS(u(:,nvel(2)))),2)
        PRINT *, ' '

        DO i=1,nlocal
           u(i,nvel(2))=du(1,i,1)+1.0_pr
        END DO
        PRINT *, 'MAXDIFF[dln(p)/dz+1]=',MAXVAL(ABS(u(:,nvel(2))))
        PRINT *, 'MAXLOCA[dln(p)/dz+1]=',MAXLOC(ABS(u(:,nvel(2))))
        PRINT *, 'MAXLOCX[dln(p)/dz+1]=',x(MAXLOC(ABS(u(:,nvel(2)))),1)
        PRINT *, 'MAXLOCY[dln(p)/dz+1]=',x(MAXLOC(ABS(u(:,nvel(2)))),2)
        PRINT *, ' '
 
        CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, methpd, 10, 1, 1, 1) ! dp/dz

        DO i=1,nlocal
           mygr=0.0_pr
           DO j=1,Nspec-1
              mygr=mygr+gr_in(j)*u(i,nspc(j))
           END DO
           mygr=mygr+gr_in(Nspec)*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
           u(i,nvel(2))=du(1,i,1)/u(i,nprs)+mygr/Fr**2/u(i,nvel(1))/Tconst
        END DO
        PRINT *, 'MAXDIFF[1/p*dp/dz + g/Fr^2/R/T0]=',MAXVAL(ABS(u(:,nvel(2))))
        PRINT *, 'MAXLOCA[1/p*dp/dz + g/Fr^2/R/T0]=',MAXLOC(ABS(u(:,nvel(2))))
        PRINT *, 'MAXLOCX[1/p*dp/dz + g/Fr^2/R/T0]=',x(MAXLOC(ABS(u(:,nvel(2)))),1)
        PRINT *, 'MAXLOCY[1/p*dp/dz + g/Fr^2/R/T0]=',x(MAXLOC(ABS(u(:,nvel(2)))),2)
        PRINT *, ' '

        DO i=1,nlocal
           mygr=0.0_pr
           DO j=1,Nspec-1
              mygr=mygr+gr_in(j)*u(i,nspc(j))
           END DO
           mygr=mygr+gr_in(Nspec)*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
           u(i,nvel(2))=du(1,i,1)+mygr/Fr**2*u(i,nden)
        END DO
        PRINT *, 'MAXDIFF[dp/dz + rho*g/Fr^2]=',MAXVAL(ABS(u(:,nvel(2))))
        PRINT *, 'MAXLOCA[dp/dz + rho*g/Fr^2]=',MAXLOC(ABS(u(:,nvel(2))))
        PRINT *, 'MAXLOCX[dp/dz + rho*g/Fr^2]=',x(MAXLOC(ABS(u(:,nvel(2)))),1)
        PRINT *, 'MAXLOCY[dp/dz + rho*g/Fr^2]=',x(MAXLOC(ABS(u(:,nvel(2)))),2)
        PRINT *, ' '

        DO i=1,nlocal
           u(i,nvel(2))=du(1,i,1)+u(i,nprs)
        END DO
        PRINT *, 'MAXDIFF[dp/dz + p]=',MAXVAL(ABS(u(:,nvel(2))))
        PRINT *, 'MAXLOCA[dp/dz + p]=',MAXLOC(ABS(u(:,nvel(2))))
        PRINT *, 'MAXLOCX[dp/dz + p]=',x(MAXLOC(ABS(u(:,nvel(2)))),1)
        PRINT *, 'MAXLOCY[dp/dz + p]=',x(MAXLOC(ABS(u(:,nvel(2)))),2)
        PRINT *, ' '

        DO i=1,nlocal
           u(i,nvel(2))=du(1,i,1)
        END DO
        PRINT *, 'MAXDIFF[dp/dz]=',MAXVAL(ABS(u(:,nvel(2))))
        PRINT *, 'MAXLOCA[dp/dz]=',MAXLOC(ABS(u(:,nvel(2))))
        PRINT *, 'MAXLOCX[dp/dz]=',x(MAXLOC(ABS(u(:,nvel(2)))),1)
        PRINT *, 'MAXLOCY[dp/dz]=',x(MAXLOC(ABS(u(:,nvel(2)))),2)
        PRINT *, ' '
PAUSE
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Checking gradient of pressure^^^^^^^^^^^^^^^^^^^^^^^^^^^

        IF (perturbIC) THEN
           DO i=1,nlocal
              zdiff=(x(i,1) - 2.0*Amp/nold*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1)))) 


           END DO

        END IF



!        u(:,nvel(1)) = 0.0_pr
!        u(:,nvel(2)) = 0.0_pr
!        DO i=1,Nspec-1
!           u(:,nvel(1)) = u(:,nvel(1)) + u(:,nspc(i))/MW_in(i)
!           u(:,nvel(2)) = u(:,nvel(2)) + u(:,nspc(i))*cp_in(i)
!        END DO
!        u(:,nvel(1)) = u(:,nvel(1)) + (1.0_pr-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2))/MW_in(Nspec)  !R
!        u(:,nvel(2)) = u(:,nvel(2)) + (1.0_pr-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2))*cp_in(Nspec)  !cp

!        u(:,neng)=u(:,nprs)*(u(:,nvel(2))/u(:,nvel(1))-1.0_pr) !rhoE=P*(cp/R-1)
        DO i=1,Nspec-1
!           u(:,nspc(i))=u(:,nden)*u(:,nspc(i)) !rhoY
        END DO
!        u(:,nvel(1):nvel(dim))=0.0_pr !rhou

     ELSE

     END IF
 END IF

  WRITE( *,'( "in user_IC t_local, nwlt " , f30.20, 1x , i5.5 )' ) t_local , nlocal

  END SUBROUTINE user_initial_conditions


  SUBROUTINE my_hydropress (myp,nlocal)
    !--Gives hydrostatic pressure with constant Temperature
    IMPLICIT NONE
    INTEGER, PARAMETER :: ne_local = 1
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: myp
    REAL (pr), DIMENSION (nlocal) :: f
    INTEGER, DIMENSION(ne_local) :: clip
    INTEGER :: i

    f = myrhs_hydropress(nlocal,ne_local,j_lev)
    clip = 0

    PRINT *, 'In my_hydropress, calling Linsolve.........'
    CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropress, myLu_diag_hydropress) !without scaling
    PRINT *, 'In my_hydropress, ......................... Linsolved'
  END SUBROUTINE my_hydropress

  FUNCTION myLu_hydropress (jlev, myu, nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: myu
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_hydropress

    INTEGER :: i, ii, ie, meth, methc, methf, methb, idim, shift
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: myg, myr

    methc = meth_in
    methf = meth_in + BIASING_FORWARD
    methb = meth_in + BIASING_BACKWARD

    CALL c_diff_fast (myu, du, d2u, jlev, nlocal, methf, 10, ne_local, 1, ne_local)
    CALL shiftindices(myYtmp, localY, jlev, nlocal, ne_local)

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       DO ii=1,nlocal
          myg   = 0.0_pr
          myr   = 0.0_pr
          DO i=1,Nspec-1
             myr = myr + localY(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*localY(ii,i)
          END DO
          myr = myr + (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
          myg = myg + (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
myg=1.0_pr
myr=1.0_pr
          myLu_hydropress(shift+ii) = du(ie,ii,1) + myg/Fr**2/Tconst/myr*myu(ii)   !du/dx+g/R/T0/Fr^2 * u
       END DO

       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( face(1) == 1 ) THEN 
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0) THEN 
                myLu_hydropress(shift+iloc(1:nloc)) = myu(shift+iloc(1:nloc))  !Dirichlet conditions
             END IF
          END IF
       END DO
    END DO
  END FUNCTION myLu_hydropress

  FUNCTION myLu_diag_hydropress (jlev,  nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_diag_hydropress

    INTEGER :: i, ii, ie, shift, methc, methf, methb
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: myg, myr
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY

    methc = meth_in
    methf = meth_in + BIASING_FORWARD
    methb = meth_in + BIASING_BACKWARD

    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, methf, methf, 10)
    CALL shiftindices(myYtmp, localY, jlev, nlocal, ne_local)

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       DO ii=1,nlocal
          myg   = 0.0_pr
          myr   = 0.0_pr
          DO i=1,Nspec-1
             myr = myr + localY(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*localY(ii,i)
          END DO
          myr = myr + (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
          myg = myg + (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
myg=1.0_pr
myr=1.0_pr
          myLu_diag_hydropress(shift+ii) = du_diag(ii,1) + myg/Fr**2/Tconst/myr
       END DO

       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( face(1) == 1 ) THEN 
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0) THEN
                myLu_diag_hydropress(shift+iloc(1:nloc)) = 1.0_pr   !Dirichlet conditions
             END IF
          END IF
       END DO
    END DO
  END FUNCTION myLu_diag_hydropress

  FUNCTION myrhs_hydropress(nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal*ne_local) :: myrhs_hydropress
    INTEGER :: i, ii, ie, idim, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       myrhs_hydropress(shift+1:shift+nlocal) = 0.0_pr
       
       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( face(1) == 1 ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                myrhs_hydropress(shift+iloc(1:nloc)) = Ptop  !Dirichlet conditions
             END IF
          END IF
       END DO
    END DO
  END FUNCTION myrhs_hydropress


  SUBROUTINE shiftindices(uwlt, f, jlev, nlocal, ne_local)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local
    REAL (pr), DIMENSION (nwlt,ne_local), INTENT (IN)    :: uwlt
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT (INOUT) :: f 

    INTEGER :: nloc, ixyz, ixyz_jlev, i
    INTEGER :: j, j_df, face_type, wlt_type, shift
    INTEGER :: mysum

       mysum = 0

       DO j = 1, jlev
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                DO j_df = j, j_lev
                   nloc = indx_DB(j_df,wlt_type,face_type,j)%length
                   mysum=mysum+nloc
                   IF(nloc > 0) THEN
                      shift = indx_DB(jlev,wlt_type,face_type,j)%shift
                      DO i =1, nloc
                         ixyz = indx_DB(j_df,wlt_type,face_type,j)%p(i)%i 
                         ixyz_jlev = ixyz+shift
                         f(ixyz_jlev,:) = uwlt(ixyz,:)
                      END DO
                   END IF
               END DO
             END DO
          END DO
       END DO
  END SUBROUTINE shiftindices



  SUBROUTINE my_hydropressln (myp,nlocal)
    !--Gives hydrostatic ln[pressure] with constant Temperature
    IMPLICIT NONE
    INTEGER, PARAMETER :: ne_local = 1
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: myp
    REAL (pr), DIMENSION (nlocal) :: f
    INTEGER, DIMENSION(ne_local) :: clip
    INTEGER :: i

    f = myrhs_hydropressln(nlocal,ne_local,j_lev)
    clip = 0

    PRINT *, 'In my_hydropressln, calling Linsolve.........'
    CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropressln, myLu_diag_hydropressln) !without scaling
    PRINT *, 'In my_hydropressln, ......................... Linsolved'
  END SUBROUTINE my_hydropressln

  FUNCTION myLu_hydropressln (jlev, myu, nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: myu
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_hydropressln

    INTEGER :: i, ii, ie, meth, methc, methf, methb, idim, shift
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    methc = meth_in
    methf = meth_in + BIASING_FORWARD
    methb = meth_in + BIASING_BACKWARD

    CALL c_diff_fast (myu, du, d2u, jlev, nlocal, methf, 10, ne_local, 1, ne_local)

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       myLu_hydropressln(shift+1:shift+nlocal) = du(ie,1:nlocal,1) !du/dx

       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( face(1) == 1 ) THEN 
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0) THEN 
                myLu_hydropressln(shift+iloc(1:nloc)) = myu(shift+iloc(1:nloc))  !Dirichlet conditions
             END IF
          END IF
       END DO
    END DO
  END FUNCTION myLu_hydropressln

  FUNCTION myLu_diag_hydropressln (jlev,  nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_diag_hydropressln

    INTEGER :: i, ii, ie, shift, methc, methf, methb
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    methc = meth_in
    methf = meth_in + BIASING_FORWARD
    methb = meth_in + BIASING_BACKWARD
    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, methf, methf, 10)

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       myLu_diag_hydropressln(shift+1:shift+nlocal) = du_diag(1:nlocal,1)
       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( face(1) == 1 ) THEN 
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0) THEN
                myLu_diag_hydropressln(shift+iloc(1:nloc)) = 1.0_pr   !Dirichlet conditions
             END IF
          END IF
       END DO
    END DO
  END FUNCTION myLu_diag_hydropressln

  FUNCTION myrhs_hydropressln(nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal*ne_local) :: myrhs_hydropressln
    INTEGER :: i, ii, ie, idim, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: myg, myr

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       DO ii=1,nlocal
          myg   = 0.0_pr
          myr   = 0.0_pr
          DO i=1,Nspec-1
             myr = myr + myYtmp(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*myYtmp(ii,i)
          END DO
          myr = myr + (1.0_pr-SUM(myYtmp(ii,:)))/MW_in(Nspec)  !R
          myg = myg + (1.0_pr-SUM(myYtmp(ii,:)))*gr_in(Nspec)  !g in x-direction
          myrhs_hydropressln(shift+ii) = -myg/Fr**2/Tconst/myr  !rhs = -g/(R T_0 Fr^2)
       END DO
       
       !--Boundary points
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( face(1) == 1 ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                myrhs_hydropressln(shift+iloc(1:nloc)) = DLOG(Ptop)  !Dirichlet conditions
             END IF
          END IF
       END DO
    END DO
  END FUNCTION myrhs_hydropressln


!--********************************  
  ! Arguments
  ! u         - field on adaptive grid
  ! nlocal      - number of active points
  ! ne_local       - number of equations
  ! t         - current time
  !
  ! Global variables used
  ! ifn       - number of equations
  ! x()
  ! xO
  ! y0
  !--******************************** 
  SUBROUTINE user_algebraic_BC (Lu, u, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (IN)    :: u

    INTEGER :: ie, i, ii, shift, denshift
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du, d2u !uncomment if Neuman BC are used, need to call 
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc


    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)
    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
       denshift = nlocal*(nden-1)
       !--Go through all Boundary points that are specified
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                IF( face(1) == -1  ) THEN                          ! Ymin face (entire face) 
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*Tconst*(cpbot-Rbot) !rho*e=rho*T_0*(cp-R)
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   END IF
                ELSE IF( face(1) == 1  ) THEN                      ! Ymax face (entire face) 
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      !Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*Tconst*(cptop-Rtop) !rho*e=rho*T_0*(cp-R)
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO
  END SUBROUTINE user_algebraic_BC

  SUBROUTINE user_algebraic_BC_diag (Lu_diag, nlocal, ne_local, jlev, meth)
    !--Defines boundary condition type
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: jlev, meth, ne_local, nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: Lu_diag

    INTEGER :: ie, i, ii, shift
    REAL (pr), DIMENSION (nlocal,ne_local) :: du, d2u


    !REAL (pr), DIMENSION (nlocal,dim) :: du, d2u  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    CALL c_diff_diag ( du, d2u, jlev, nlocal, meth, meth, 10)

    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
       !--Go through all Boundary points that are specified
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                IF( face(2) == -1  ) THEN                          ! Ymin face (entire face) 
                   IF(ie >= nvel(1) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
!                      Lu_diag(shift+iloc(1:nloc)) = du(iloc(1:nloc),2)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                ELSE IF( face(2) == 1  ) THEN                      ! Ymax face (entire face) 
                   IF(ie >= nvel(1) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO
  END SUBROUTINE user_algebraic_BC_diag

  SUBROUTINE user_algebraic_BC_rhs (rhs, ne_local, nlocal, jlev)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: ne_local, nlocal, jlev
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: rhs

    INTEGER :: ie, i, ii, shift
     INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    !BC for both 2D and 3D cases

    DO ie = 1, ne_local
       shift = nlocal*(ie-1)
       !--Go through all Boundary points that are specified
       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
             IF(nloc > 0 ) THEN 
                IF( face(2) == -1  ) THEN                          ! Ymin face (entire face) 
                   IF(ie >= nvel(1) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                ELSE IF( face(2) == 1  ) THEN                      ! Ymax face (entire face) 
                   IF(ie >= nvel(1) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                END IF
             END IF
          END IF
       END DO
    END DO

  END SUBROUTINE user_algebraic_BC_rhs

  SUBROUTINE user_project (u, p, nlocal, meth)
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

    REAL (pr), DIMENSION (nlocal) :: dp
    REAL (pr), DIMENSION (nlocal) :: f

    INTEGER :: i
    INTEGER, PARAMETER :: ne = 1
    INTEGER, DIMENSION(ne) :: clip 
    !no projection for compressible flow
  END SUBROUTINE user_project

  FUNCTION Laplace (jlev, u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace

    INTEGER :: i, ii, ie, shift, meth1, meth2, idim
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    
    Laplace=0.0_pr
  END FUNCTION Laplace

  FUNCTION Laplace_diag (jlev,  nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local) :: Laplace_diag

    INTEGER :: i, ii, ie, shift, meth1, meth2
    REAL (pr), DIMENSION (nlocal,dim) :: du, d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    Laplace_diag=0.0_pr
  END FUNCTION Laplace_diag

  FUNCTION Laplace_rhs(u, nlocal, ne_local, meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, meth
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (nlocal) :: Laplace_rhs

    INTEGER :: i, ii, ie, meth1, meth2, idim
    REAL (pr), DIMENSION (ne_local ,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (ne_local*dim ,nlocal,dim) :: du_dummy ! passed when only calculating 1st derivative.
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    Laplace_rhs = 0.0_pr 
  END FUNCTION Laplace_rhs

  FUNCTION user_rhs (u_integrated,scalar)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (n) :: user_rhs

    INTEGER :: i, j, l, ie, shift, nstp
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (MAX(ne,dim+Nspec),ng,dim) :: du, d2u
    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng,dim+Nspec) :: v ! velocity components + temperature + Y
    REAL (pr) :: kk, mu, cp, R, bD, curY
    REAL (pr), DIMENSION (ng) :: p

    DO l = 1,Nspec-1
       v(:,dim+1+l) = u_integrated(:,nspc(l))/u_integrated(:,nden)
    END DO
    DO nstp=1,ng
       curY=(1.0_pr-SUM(v(nstp,dim+2:dim+Nspec)))
       cp = curY*cp_in(Nspec)
       R = curY/MW_in(Nspec)
       DO l=1,Nspec-1
          cp = cp + v(nstp,dim+1+l)*cp_in(l)
          R = R + v(nstp,dim+1+l)/MW_in(l)
       END DO
       p(nstp) = (u_integrated(nstp,neng)-0.5_pr*SUM(u_integrated(nstp,nvel(1):nvel(dim))**2)/u_integrated(nstp,nden))/(cp/R-1.0_pr)! pressure
       v(nstp,dim+1) = p(nstp)/R/u_integrated(nstp,nden)!Temperature
    END DO
    !
    !--Form right hand side of Euler Equations
    !
    DO j = 1, dim
       F(:,nden,j) = u_integrated(:,nvel(j)) ! rho*u_j
       DO i = 1, dim
          F(:,nvel(i),j) = u_integrated(:,nvel(i))*u_integrated(:,nvel(j))/u_integrated(:,nden) ! rho*u_i*u_j
       END DO
       F(:,nvel(j),j) = F(:,nvel(j),j) + p(:) ! rho*u_i^2+p
       F(:,neng,j) = ( u_integrated(:,neng) + p(:) )*u_integrated(:,nvel(j))/u_integrated(:,nden) ! (rho*e+p)*u_j
       DO l=1,Nspec-1
          F(:,nspc(l),j) = v(:,dim+1+l)*u_integrated(:,nvel(j)) ! rho*Y*u_j
       END DO  
    END DO
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 
       DO i = 1, dim
          v(:,i) = u_integrated(:,nvel(i)) / u_integrated(:,nden) ! u_i
       END DO
       CALL c_diff_fast(v, du(1:dim+Nspec,:,:), d2u(1:dim+Nspec,:,:), j_lev, ng, meth, 10, dim+Nspec, 1,dim+Nspec) ! du_i/dx_j & dT/dx_j
       p(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(i,:,i) !du_i/dx_i
       END DO
       DO nstp=1,ng
          curY=(1.0_pr-SUM(v(nstp,dim+2:dim+Nspec)))
          mu=curY*mu_in(Nspec)
          kk=curY*kk_in(Nspec)
          bD=curY*bD_in(Nspec)
          DO l=1,Nspec-1
             mu=mu+v(nstp,dim+1+l)*mu_in(l)
             kk=kk+v(nstp,dim+1+l)*kk_in(l)
             bD=bD+v(nstp,dim+1+l)*bD_in(l)
          END DO
          DO j = 1, dim
             DO i = 1, dim
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - mu/Re*( du(i,nstp,j)+du(j,nstp,i) )! rho*u_i*u_j - 2*mu*S_ij/Re  
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr*mu/Re*p(nstp) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, dim
                F(nstp,neng,j) =  F(nstp,neng,j) - mu/Re*( du(i,nstp,j)+du(j,nstp,i) )*v(nstp,i) ! (e+p)*u_j - u_i*2*mu*S_ij/Re 
             END DO
                             ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pr [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr*mu/Re*p(nstp)*v(nstp,j) - kk/Re/Pra*du(dim+1,nstp,j)! mu(:)/Pra/(gamma-1.0_pr)*du(dim+1,:,j)
             DO l=1,Nspec-1
                F(nstp,neng,j) =  F(nstp,neng,j) - 1.0_pr/Re/Sc*u_integrated(nstp,nden)*cp_in(l)*v(nstp,dim+1)*bD*du(dim+1+l,nstp,j)
             END DO
                F(nstp,neng,j) =  F(nstp,neng,j) + &
                        1.0_pr/Re/Sc*u_integrated(nstp,nden)*cp_in(Nspec)*v(nstp,dim+1)*bD*SUM(du(dim+2:dim+Nspec,nstp,j))
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - 1.0_pr/Re/Sc*u_integrated(nstp,nden)*bD*du(dim+1+l,nstp,j)
             END DO
          END DO
       END DO
    END IF
    user_rhs = 0.0_pr
    IF (GRAV) THEN    
      shift = (neng-1)*ng   
      DO j=1,dim
         DO l=1,Nspec-1
            user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng)-1.0_pr/Fr**2*v(:,dim+1+l)*u_integrated(:,nvel(j))*gr_in(l+Nspec*(j-1))
         END DO
         user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng)- &
                     1.0_pr/Fr**2*(1.0_pr-SUM(v(:,dim+2:dim+Nspec),DIM=2))*u_integrated(:,nvel(j))*gr_in(Nspec+Nspec*(j-1))
      END DO
    END IF
    DO j = 1, dim
       CALL c_diff_fast(F(:,1:dim+1+Nspec,j), du(1:dim+1+Nspec,:,:), d2u(1:dim+1+Nspec,:,:), j_lev, ng, meth, 10, dim+1+Nspec, 1, dim+1+Nspec) 
                ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - du(i,:,j)  ! -dF_ij/dx_j
       END DO
       IF (GRAV) THEN      
          shift = (nvel(j)-1)*ng
          DO l=1,Nspec-1
             user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))/Fr**2*u_integrated(:,nspc(l))
          END DO
          user_rhs(shift+1:shift+ng) = user_rhs(shift+1:shift+ng) - &
                        gr_in(Nspec+Nspec*(j-1))/Fr**2*(u_integrated(:,nden)-SUM(u_integrated(:,nspc(1):nspc(Nspec-1)),DIM=2))
       END IF
    END DO

    !---------------- Algebraic BC are set up in user_algebraic_BC and they autmatically overwrite evolution BC

  END FUNCTION user_rhs

! find Jacobian of Right Hand Side of the problem
  FUNCTION user_Drhs (u, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
	!u_prev_timestep passed local to cast it into 2dim array to work with vector derivatives
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev
    REAL (pr), DIMENSION (n) :: user_Drhs

    INTEGER :: i, j, l, ie, shift, nstp
    REAL (pr), ALLOCATABLE, DIMENSION (:,:,:) :: du, d2u
    !
    ! User defined variables
    !
    REAL (pr), ALLOCATABLE, DIMENSION (:,:,:) :: F
    REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: v, v_prev ! velocity components + temperature
    REAL (pr) :: mu, R, kk, cp, bD, mu_prev, R_prev, kk_prev, cp_prev, bD_prev,curY,curY_prev
    REAL (pr), ALLOCATABLE, DIMENSION (:) :: p, p_prev
    REAL (pr), DIMENSION (ng) :: scalar
    REAL (pr) :: delta = 1.0e-7_pr

    ALLOCATE(du(MAX(ne,dim+Nspec),ng,dim),d2u(MAX(ne,dim+Nspec),ng,dim))
    ALLOCATE(F(ng,n_integrated,dim))
    ALLOCATE(v(ng,dim+Nspec),v_prev(ng,dim+Nspec))
    ALLOCATE(p(ng),p_prev(ng))

    DO l=1,Nspec-1
       v_prev(:,dim+1+l) = u_prev(:,nspc(l))/u_prev(:,nden)
       v(:,dim+1+l) = u(:,nspc(l))/u_prev(:,nden) - u_prev(:,nspc(l))*u(:,nden)/u_prev(:,nden)**2
    END DO
    DO nstp=1,ng
       curY=SUM(v(nstp,dim+2:dim+Nspec))
       curY_prev=SUM(v_prev(nstp,dim+2:dim+Nspec))
       cp = -curY*cp_in(Nspec)
       cp_prev = (1.0_pr-curY_prev)*cp_in(Nspec)
       R_prev = (1.0_pr-curY_prev)/MW_in(Nspec) !gas constant
       R = -curY/MW_in(Nspec)
       DO l=1,Nspec-1
          cp=cp+v(nstp,dim+1+l)*cp_in(l)
          cp_prev=cp_prev+v_prev(nstp,dim+1+l)*cp_in(l)
          R_prev = R_prev + v_prev(nstp,dim+1+l)/MW_in(l) !gas constant
          R = R + v(nstp,dim+1+l)/MW_in(l)
       END DO
       p_prev(nstp) = (u_prev(nstp,neng)-0.5_pr*SUM(u_prev(nstp,nvel(1):nvel(dim))**2)/u_prev(nstp,nden))/(cp_prev/R_prev-1.0_pr)! pressure
       p(nstp) = (u_prev(nstp,neng)-0.5_pr*SUM(u_prev(nstp,nvel(1):nvel(dim))**2)/u_prev(nstp,nden))*(cp_prev*R-cp*R_prev)/(cp_prev-R_prev)**2+&
              (u(nstp,neng)+0.5_pr*SUM(u_prev(nstp,nvel(1):nvel(dim))**2)/u_prev(nstp,nden)**2*u(nstp,nden)-SUM(u_prev(nstp,nvel(1):nvel(dim))*u(nstp,nvel(1):nvel(dim)))/u_prev(nstp,nden))/&
              (cp_prev/R_prev-1.0_pr)
       v_prev(nstp,dim+1) = p_prev(nstp)/R_prev/u_prev(nstp,nden)!Temperature
       v(nstp,dim+1) = 1.0_pr/R_prev/u_prev(nstp,nden)*(p(nstp)-p_prev(nstp)*(R/R_prev+u(nstp,nden)/u_prev(nstp,nden)))!Temperature
    END DO
   !
    !--Form right hand side of Euler Equations
    !
    DO j = 1, dim
       F(:,nden,j) = u(:,nvel(j)) ! rho*u_j
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,nvel(i),j) = -u_prev(:,nvel(i))*u_prev(:,nvel(j))/u_prev(:,nden)**2*u(:,nden) +(u(:,nvel(i))*u_prev(:,nvel(j))+u_prev(:,nvel(i))*u(:,nvel(j)))/u_prev(:,nden)
       END DO
       F(:,nvel(j),j) = F(:,nvel(j),j) + p(:) ! (rho*u_i^2)'+p'
       F(:,neng,j) = ( u(:,neng) + p(:) )*u_prev(:,nvel(j))/u_prev(:,nden) & ! ((e+p)*u_j)'
                    + ( u_prev(:,neng) + p_prev(:) )*(u(:,nvel(j))/u_prev(:,nden)-u_prev(:,nvel(j))/u_prev(:,nden)**2*u(:,nden) )
       DO l=1,Nspec-1
          F(:,nspc(l),j) = v(:,dim+1+l)*u_prev(:,nvel(j))+v_prev(:,dim+1+l)*u(:,nvel(j))
       END DO
    END DO
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 
       DO i = 1, dim
          v_prev(:,i) = u_prev(:,nvel(i)) / u_prev(:,nden) ! u_i
          v(:,i) = u(:,nvel(i)) / u_prev(:,nden) - u_prev(:,nvel(i)) / u_prev(:,nden)**2 * u(:,1) ! u'_i
       END DO
       CALL c_diff_fast(v, du(1:dim+Nspec,:,:), d2u(1:dim+Nspec,:,:), j_lev, ng, meth, 10, dim+Nspec, 1, dim+Nspec) ! du'_i/dx_j & dT'/dx_j
       p(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(i,:,i) !du'_i/dx_i
       END DO

       DO nstp=1,ng
          curY_prev = (1.0_pr-SUM(v_prev(nstp,dim+2:dim+Nspec)))
          kk_prev = curY_prev*kk_in(Nspec) !conductivity
          mu_prev = curY_prev*mu_in(Nspec) !viscosity
          bD_prev = curY_prev*bD_in(Nspec) !diffusivity
          DO l=1,Nspec-1
             kk_prev = kk_prev + v_prev(nstp,dim+1+l)*kk_in(l) !conductivity
             mu_prev = mu_prev + v_prev(nstp,dim+1+l)*mu_in(l) !viscosity
             bD_prev = bD_prev + v_prev(nstp,dim+1+l)*bD_in(l) !diffusivity
          END DO
          DO j = 1, dim
             DO i = 1, dim
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - mu_prev/Re*(du(i,nstp,j)+du(j,nstp,i))!mu_prev(:)*( du(i,:,j)+du(j,:,i) )! rho*u_i*u_j - 2*mu*S_ij/Re   
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr/Re*(mu_prev*p(nstp)) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, dim
                F(nstp,neng,j) =  F(nstp,neng,j) - mu_prev/Re*(du(i,nstp,j)+du(j,nstp,i))*v_prev(nstp,i)!  
             END DO
                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pr [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr/Re*mu_prev*p(nstp)*v_prev(nstp,j) - kk_prev/Re/Pra*du(dim+1,nstp,j)!
             DO l=1,Nspec-1 
                F(nstp,neng,j) =  F(nstp,neng,j) - bD_prev/Re/Sc*u_prev(nstp,nden)*du(dim+1+l,nstp,j)*cp_in(l)*v_prev(nstp,dim+1)
             END DO
             F(nstp,neng,j) =  F(nstp,neng,j) + bD_prev/Re/Sc*u_prev(nstp,nden)*SUM(du(dim+2:dim+Nspec,nstp,j))*cp_in(Nspec)*v_prev(nstp,dim+1)
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - bd_prev/Re/Sc*u_prev(nstp,nden)*du(dim+1+l,nstp,j)
             END DO
          END DO
       END DO

       CALL c_diff_fast(v_prev, du(1:dim+Nspec,:,:), d2u(1:dim+Nspec,:,:), j_lev, ng, meth, 10, dim+Nspec, 1, dim+Nspec) ! du_i/dx_j & dT/dx_j
       p(:) = du(1,:,1) !reuse of a variable
       DO i = 2, dim
          p(:) = p(:) + du(i,:,i) !du_i/dx_i
       END DO
       DO nstp=1,ng
          curY=SUM(v(nstp,dim+2:dim+Nspec))
          curY_prev=SUM(v_prev(nstp,dim+2:dim+Nspec))
          kk =  -curY*kk_in(Nspec)  !conductivity
          mu_prev = (1.0_pr-curY_prev)*mu_in(Nspec) !viscosity
          mu =  -curY*mu_in(Nspec)
          bD_prev = (1.0_pr-curY_prev)*bD_in(Nspec) !diffusivity
          bD = -curY*bD_in(Nspec)
          DO l=1,Nspec-1
             kk = kk + v(nstp,dim+1+l)*kk_in(l)
             mu_prev = mu_prev + v_prev(nstp,dim+1+l)*mu_in(l) !viscosity
             mu = mu + v(nstp,dim+1+l)*mu_in(l)
             bD_prev = bD_prev + v_prev(nstp,dim+1+l)*bD_in(l) !diffusivity
             bD = bD + v(nstp,dim+1+l)*bD_in(l)
          END DO
          DO j = 1, dim
             DO i = 1, dim
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - mu/Re*( du(i,nstp,j)+du(j,nstp,i) )! rho*u_i*u_j - 2*mu'*S_ij/Re  
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr/Re*mu*p(nstp) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu'*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, dim
                F(nstp,neng,j) =  F(nstp,neng,j) - ( du(i,nstp,j)+du(j,nstp,i) )*(mu_prev*v(nstp,i)+mu*v_prev(nstp,i))/Re 
             END DO
                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pr [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr/Re*p(nstp)*(mu_prev*v(nstp,j)+mu*v_prev(nstp,j)) - kk/Re/Pra*du(dim+1,nstp,j)
             DO l=1,Nspec-1
                F(nstp,neng,j) =  F(nstp,neng,j) - cp_in(l)/Re/Sc*du(dim+1+l,nstp,j)* &
                            (u_prev(nstp,nden)*v_prev(nstp,dim+1)*bD+u_prev(nstp,nden)*v(nstp,dim+1)*bD_prev+u(nstp,nden)*v_prev(nstp,dim+1)*bD_prev)
             END DO 
             F(nstp,neng,j) =  F(nstp,neng,j) + cp_in(Nspec)/Re/Sc*SUM(du(dim+2:dim+Nspec,nstp,j))* &
                            (u(nstp,nden)*v_prev(nstp,dim+1)*bD_prev+u_prev(nstp,nden)*v(nstp,dim+1)*bD_prev+u_prev(nstp,nden)*v_prev(nstp,dim+1)*bD)
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - du(dim+1+l,nstp,j)/Re/Sc*(u_prev(nstp,nden)*bD+u(nstp,nden)*bd_prev)
             END DO 
          END DO
       END DO
    END IF
   
   user_Drhs = 0.0_pr
   IF (GRAV) THEN
      shift = (neng-1)*ng
      DO j=1,dim
         DO l=1,Nspec-1
            user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng)-gr_in(l+Nspec*(j-1))/Fr**2*(v_prev(:,dim+1+l)*u(:,nvel(j))+v(:,dim+1+l)*u_prev(:,nvel(j)))
         END DO
         user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng)-gr_in(Nspec+Nspec*(j-1))/Fr**2*  &
                        ((1.0_pr-SUM(v_prev(:,dim+2:dim+Nspec),DIM=2))*u(:,nvel(j))-SUM(v(:,dim+2:dim+Nspec),DIM=2)*u_prev(:,nvel(j)))
      END DO
   END IF
   DO j = 1, dim
       CALL c_diff_fast(F(:,1:dim+1+Nspec,j), du(1:dim+1+Nspec,:,:), d2u(1:dim+1+Nspec,:,:), j_lev, ng, meth, 10, dim+1+Nspec, 1, dim+1+Nspec) ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, dim+Nspec+1
          shift=(i-1)*ng
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - du(i,:,j)  ! -dF_ij/dx_j
       END DO
       IF (GRAV) THEN      
          shift = (nvel(j)-1)*ng
          DO l=1,Nspec-1        
             user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))/Fr**2*u(:,nspc(l))
          END DO
          user_Drhs(shift+1:shift+ng) = user_Drhs(shift+1:shift+ng) - gr_in(Nspec+Nspec*(j-1))/Fr**2*(u(:,nden)-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2))
       END IF
    END DO
    DEALLOCATE(du,d2u)
    DEALLOCATE(F)
    DEALLOCATE(v,v_prev)
    DEALLOCATE(p,p_prev)
  END FUNCTION user_Drhs

  !
  ! Uses u_prev_timestep, which is global flat (1D ) array set in time_step_cn()
  !
  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (n) :: user_Drhs_diag

    INTEGER :: i, j, l, ll, ie, shift, nstp
    REAL (pr), DIMENSION (ng,dim) :: du_diag, d2u_diag
    REAL (pr), DIMENSION (Nspec-1,ng,dim) :: du, d2u
!
! User defined variables
!
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    REAL (pr), DIMENSION (ng, Nspec-1) :: v_prev
    REAL (pr) :: mu_prev, R_prev, kk_prev, cp_prev, bD_prev, curY_prev

! Create u_prev from u_prev_timestep
    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO
    !
    ! Calculate Diagonal derivative term
    !
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)
    !
    !--Form right hand side of Euler Equations
    DO l=1,Nspec-1
       v_prev(:,l) = u_prev(:,nspc(l))/u_prev(:,nden)  ! Y1
    END DO
    !
    !--Form right hand side of Euler Equations
    !
    DO j = 1, dim
       F(:,nden,j) = 0.0_pr ! rho*u_j
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,nvel(i),j) = u_prev(:,nvel(j))/u_prev(:,nden)   !A
       END DO
       DO nstp=1,ng
          curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
          cp_prev = curY_prev*cp_in(Nspec) !specific heat
          R_prev  = curY_prev/MW_in(Nspec) !gas constant
          DO ll=1,Nspec-1
             cp_prev = cp_prev + v_prev(nstp,ll)*cp_in(ll) !specific heat
             R_prev =  R_prev + v_prev(nstp,ll)/MW_in(ll) !gas constant
          END DO
          F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + u_prev(nstp,nvel(j))/u_prev(nstp,nden)*(1.0_pr-R_prev/(cp_prev-R_prev)) 
                                       ! REPLACED...+ u_prev(nstp,j+1)/u_prev(nstp,1) - u_prev(nstp,j+1)/u_prev(nstp,1)/(cp_prev/R_prev-1.0_pr) 
                                       ! (rho*u_i^2)'+p', first term from convective when i=j    A*,B
          F(nstp,neng,j) = cp_prev/(cp_prev-R_prev)*u_prev(nstp,nvel(j))/u_prev(nstp,nden)   ! D,E
       END DO
       DO l=1,Nspec-1
          F(:,nspc(l),j) = u_prev(:,nvel(j))/u_prev(:,nden)   !H
       END DO
    END DO
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 
       CALL c_diff_fast(v_prev, du(1:Nspec-1,:,:), d2u(1:Nspec-1,:,:), j_lev, ng, meth, 10, Nspec-1, 1, Nspec-1) ! dY_l/dx_j
       DO j = 1, dim
          DO nstp=1,ng
             curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
             cp_prev = curY_prev*cp_in(Nspec) 
             bD_prev = curY_prev*bD_in(Nspec) !diffusivity
             R_prev  = curY_prev/MW_in(Nspec) !gas constant
             DO ll=1,Nspec-1
                cp_prev = cp_prev + v_prev(nstp,ll)*cp_in(ll) 
                bD_prev = bD_prev + v_prev(nstp,ll)*bD_in(ll) !diffusivity
                R_prev =  R_prev + v_prev(nstp,ll)/MW_in(ll) !diffusivity
             END DO
             DO l=1,Nspec-1
                F(nstp,neng,j) =  F(nstp,neng,j) - bD_prev/Re/Sc*du(l,nstp,j)*(cp_in(l)/(cp_prev-R_prev))   !G
             END DO 
             F(nstp,neng,j) =  F(nstp,neng,j) + bD_prev/Re/Sc*SUM(du(1:Nspec-1,nstp,j))*(cp_in(Nspec)/(cp_prev-R_prev))  !G
          END DO
       END DO
    END IF
    user_Drhs_diag = 0.0_pr
    DO j = 1, dim
        DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
          user_Drhs_diag(shift+1:shift+ng) = user_Drhs_diag(shift+1:shift+ng) - F(:,i,j)*du_diag(:,j)
          IF(NS .AND. NSdiag ) THEN
             IF(i >=nvel(1) .AND. i <= nvel(dim)) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   mu_prev = curY_prev*mu_in(Nspec) 
                   DO ll=1,Nspec-1
                      mu_prev = mu_prev + v_prev(nstp,ll)*mu_in(ll) 
                   END DO
                   user_Drhs_diag(shift+nstp) = user_Drhs_diag(shift+nstp) + mu_prev/Re/u_prev(nstp,nden)*d2u_diag(nstp,j)   !C
                END DO
             END IF
             IF(i == nvel(j) ) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   mu_prev = curY_prev*mu_in(Nspec) 
                   DO ll=1,Nspec-1
                      mu_prev = mu_prev + v_prev(nstp,ll)*mu_in(ll) 
                   END DO
                   user_Drhs_diag(shift+nstp) = user_Drhs_diag(shift+nstp) + mu_prev/3.0_pr/Re/u_prev(nstp,nden)*d2u_diag(nstp,j)   !C*
                END DO
             END IF
             IF(i == neng ) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   kk_prev = curY_prev*kk_in(Nspec) 
                   cp_prev = curY_prev*cp_in(Nspec) 
                   R_prev  = curY_prev/MW_in(Nspec) !gas constant
                   DO ll=1,Nspec-1
                      kk_prev = kk_prev + v_prev(nstp,ll)*kk_in(ll)
                      cp_prev = cp_prev + v_prev(nstp,ll)*cp_in(ll) 
                      R_prev =  R_prev + v_prev(nstp,ll)/MW_in(ll) 
                  END DO
                  user_Drhs_diag(shift+nstp) = user_Drhs_diag(shift+nstp) + kk_prev/Re/Pra/u_prev(nstp,nden)/(cp_prev-R_prev)*d2u_diag(nstp,j)   !F
                END DO
             END IF
             IF(i >= nspc(1) .AND. i <= nspc(Nspec-1)) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   bD_prev = curY_prev*bD_in(Nspec) 
                   DO ll=1,Nspec-1
                      bD_prev = bD_prev + v_prev(nstp,ll)*bD_in(ll)
                   END DO
                   user_Drhs_diag(shift+nstp) = user_Drhs_diag(shift+nstp) + bD_prev/Re/Sc*d2u_diag(nstp,j)   !I
                END DO
             END IF
          END IF
       END DO
    END DO
  END FUNCTION user_Drhs_diag

  FUNCTION user_chi (nlocal, t_local )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (nlocal) :: user_chi
!
!  Create field object here, 1 inside and 0 outside
!
    user_chi = 0.0_pr
  END FUNCTION user_chi


  !
  ! Calculate any statitics
  !
  ! startup_flag - 0 when adapting to IC,then 1 inmain integration loop
  !
  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
!    USE misc_vars
!    USE fft_module
!    USE spectra_module
   USE vector_util_mod
   IMPLICIT NONE
   REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
   INTEGER , INTENT (IN) :: j_mn
   INTEGER , INTENT (IN) :: startup_flag

   !USER may define additional statistics ouutput here.

 END SUBROUTINE user_stats 

  SUBROUTINE user_cal_force (u, n, t_local, force, drag, lift)
    !--Calculates drag and lift on obstacle using penalization formula
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: n
    REAL (pr), INTENT (IN) :: t_local
    REAL (pr), DIMENSION (dim), INTENT (INOUT) :: force
    REAL (pr), INTENT (OUT) :: drag, lift
    REAL (pr), DIMENSION (n,dim) :: u
    drag = 0.0_PR
    lift = 0.0_PR
    !
    ! There is no obstacle in flow
    !

  END SUBROUTINE user_cal_force

  !
  ! Read input from "case_name"_pde.inp file
  ! case_name is in string file_name read from command line
  ! in read_command_line_input()
  ! 
  SUBROUTINE user_read_input()
    IMPLICIT NONE

    call input_real ('Re',Re,'stop',' Re: Reynolds Number')
    call input_real ('Pra',Pra,'stop',' Pr: Prandtl Number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
    call input_real ('Fr',Fr,'stop',' Fr: Froude Number')
    call input_integer ('Nspec',Nspec,'stop','  Nspec: Number of species')
  
    ALLOCATE(gr_in(1:Nspec*dim))  
    ALLOCATE(bD_in(1:Nspec))
    ALLOCATE(mu_in(1:Nspec))
    ALLOCATE(kk_in(1:Nspec))
    ALLOCATE(cp_in(1:Nspec))
    ALLOCATE(MW_in(1:Nspec))
    ALLOCATE(gamm(1:Nspec))
    ALLOCATE(ks(1:dim-1))

    call input_real ('At',At,'stop',' At: Atwood Number')
    call input_real_vector ('gamm',gamm(1:Nspec),Nspec,'stop',' gamm: cp/(cp-R)')
    call input_real ('peakchange',peakchange,'stop',' peakchange: how far offset to put peaks')
    call input_real ('Amp_in',Amp_in,'stop', 'Amp_in: initial amplitude for sine wave')
    call input_real ('Tconst',Tconst,'stop', 'Tconst: constant temperature when used')
    call input_real ('icerfdelta',icerfdelta,'stop', 'icerfdelta: delta to be used in IC inside DERF')
    call input_real ('ictanhdelta',ictanhdelta,'stop', 'ictanhdelta: delta to be used in IC inside TANH')
    call input_real ('alphcoef',alphcoef,'stop', 'alphcoef: alph=alphcoef/kmax')
    call input_real ('Dfac',Dfac,'stop', 'Dfac: fraction to apply to diffusion dt in IC')
    call input_real_vector ('ks',ks(1:dim-1),dim-1,'stop', 'ks: y&z-direction perturbation wavenumber')
    call input_real ('mytol',mytol,'stop', 'mytol: tolerance used in my PDEs solved with Linsolve')

    call input_logical ('GRAV',GRAV,'stop', 'GRAV: T to include body force terms, F to ingore them')
    call input_logical ('adaptAt',adaptAt,'stop', 'adaptAt: T to modify At to get effectivie At = input At due to peakchange')
    call input_logical ('AmpisA',AmpisA,'stop', 'AmpisA: T to use Amp_in=Amp, F to use Amp_in=2Amp/n')
    call input_logical ('zerovelIC',zerovelIC,'stop', 'zerovelIC: T to impose zero velocity, F to use flat interface')
    call input_logical ('pflat',pflat,'stop', 'pflat: T to use p0 flat with density moved, F to allow pressure shift')
    call input_logical ('perturbIC',perturbIC,'stop', 'perturbIC: T to apply perturbation fields')
    call input_logical ('useerf',useerf,'stop', 'useerf: T to use ERF to smooth IC, F to use TANH')
    call input_logical ('doicdiff',doicdiff,'stop', 'doicdiff: T to diffuse IC, F to use ERF or TANH')
    call input_logical ('diffalldir',diffalldir,'stop', 'diffalldir: T to diffuse IC in all directions, F to do just in x')
    call input_logical ('stepic',stepic,'stop', 'stepic: T to use step interface for IC, F to smooth')
    call input_logical ('puseX',puseX,'stop', 'puseX: T to use X distribution to smooth the pressure field for IC')
    call input_logical ('hydropic',hydropic,'stop', 'hydropic: T to use elliptic solver -my_hydropress- to solve dp/dz=-rho*g IC')
    call input_logical ('hydroln',hydroln,'stop', 'hydroln: T solve for ln[p] in elliptic solver -my_hydropress-')
    call input_logical ('findpwall',findpwall,'stop', 'findpwall: T do hydropessln (dlnp/dz) first to find pwall, then do hydropess (dp/dz)')

    
    IF (adaptAt) THEN
       PRINT *, 'Effective (Input) Atwood number: ', At
       At=At*(1.0_pr/(1.0_pr-2.0_pr*peakchange))
       PRINT *, 'Applied Atwood number: ', At
    ELSE
       PRINT *, 'Applied (Input) Atwood number: ', At
       PRINT *, 'Effective Atwood number: ', At*(1.0_pr-2.0_pr*peakchange)
    END IF

    gr_in(:) = 0.0_pr  !g's by species, then dimension
    gr_in(1:Nspec) = 1.0_pr
    mu_in(:) = 1.0_pr
    kk_in(:) = 1.0_pr
    bD_in(:) = 1.0_pr
    MW_in(1) = 1.0_pr+At
    MW_in(2) = 1.0_pr-At
    cp_in(:) = 1.0_pr/MW_in(:)*gamm(:)/(gamm(:)-1.0_pr)

  END SUBROUTINE user_read_input

  !
  ! calculate any additional variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  ! These additiona variables are calculated and left in real space.
  !
  SUBROUTINE user_additional_vars( t_local, flag )
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: cp, R
    INTEGER :: l, i
    DO i=1,nwlt
       cp=0.0_pr
       R=0.0_pr
       DO l=1,Nspec-1
          cp = cp+u(i,nspc(l))/u(i,nden)*cp_in(l) !specific heat
          R  = R +u(i,nspc(l))/u(i,nden)/MW_in(l) !gas constant
       END DO
       cp = cp + (1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))/u(i,nden)))*cp_in(Nspec)
       R = R + (1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))/u(i,nden)))/MW_in(Nspec)
      
!       u(i,nprs) = (u(i,neng)-0.5_pr*SUM(u(i,nvel(1):nvel(dim))**2)/u(i,nden))/(cp/R-1.0_pr)! pressure
    END DO
  END SUBROUTINE user_additional_vars
  !
  ! calculate any additional scalar variables
  ! 
  ! arg 
  ! flag  - 0 calledwhile adapting to IC, 1 - called in main time integration loop
  !
  SUBROUTINE user_scalar_vars( flag )
    IMPLICIT NONE
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop

  END SUBROUTINE user_scalar_vars

  !
  !************ Calculating Scales ***************************
  !
  ! Note the order of the components in the scl array
  ! correspond to u_tn, v_tn, w_tn, u_tn-1, v_tn-1, w_tn-1, u_tn-2, v_tn-2, w_tn-2
  ! 
  SUBROUTINE user_scales(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr), DIMENSION (1:ne_local) :: mean
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    REAL (pr) :: floor, tmp
    INTEGER :: ie, ie_index
    REAL (pr) ,save, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL  ,save :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default ) THEN

       PRINT *,'Use user_scales() <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<'
       !
       ! ALLOCATE scl_old if it was not done previously in user_scales
       !
       IF( startup_init .AND. .NOT. ALLOCATED(scl_old) ) THEN
          ALLOCATE( scl_old(1:ne_local) )
          scl_old = 0.0_pr
       END IF

       floor = 1.e-12_pr
       scl   =1.0_pr
       !
       ! Calculate scl per component
       !
       mean = 0.0_pr
       IF(.TRUE.) THEN
          DO ie=1,ne_local
             IF(l_n_var_adapt(ie)) THEN
                ie_index = l_n_var_adapt_index(ie)
                IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                   mean(ie)= 0.5_pr*(MAXVAL ( u_loc(1:nlocal,ie_index) )-MINVAL ( u_loc(1:nlocal,ie_index) ))
                ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                   mean(ie)= SUM( u_loc(1:nlocal,ie_index) )/nlocal 
                ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                   mean(ie)= SUM( u_loc(1:nlocal,ie_index)*dA )/ sumdA 
                END IF
             END IF
          END DO
       END IF
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             ie_index = l_n_var_adapt_index(ie)
             IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                scl(ie)= MAXVAL ( ABS( u_loc(1:nlocal,ie_index) - mean(ie) ) )
             ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                scl(ie)= SQRT ( SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2 )/nlocal  )
             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                scl(ie)= SQRT ( SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2*dA )/ sumdA  )
             ELSE
                PRINT *, 'Error in Scales(), Unknown Scale_Meth type: ', Scale_Meth
                PRINT *, 'Known Scale_Meth types: 1 = Linf scale, 2 = L2 scale '
                PRINT *, 'Exiting ...'
                stop
             END IF
             
             WRITE (6,'("Scaling before taking vector(1:dim) magnitude")')
             WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                  ie, scl(ie), scaleCoeff(ie)
             
          END IF
       END DO
       !
       ! take appropriate vector norm over scl(1:dim)
       IF( Scale_Meth == 1 ) THEN ! Use Linf scale
          tmp = MAXVAL(scl(nvel(1):nvel(dim))) !this is statistically equivalent to velocity vector length
          scl(nvel(1):nvel(dim)) = tmp
       ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
          tmp = SQRT(SUM( scl(nvel(1):nvel(dim))**2 ) ) !now velocity vector length, rather than individual component
          scl(nvel(1):nvel(dim)) = tmp
       ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
          tmp = SQRT(SUM( scl(nvel(1):nvel(dim))**2 ) ) !now velocity vector length, rather than individual component
          scl(nvel(1):nvel(dim)) = tmp
       END IF
       !
       ! Print out new scl
       !
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             !this is done if one of the variable is exactly zero inorder not to adapt to the noise
             IF(scl(ie) .le. floor) scl(ie)=1.0_pr 
             tmp = scl(ie)
             ! temporally filter scl
             IF(.not. startup_init ) scl(ie) = scl_fltwt * scl_old(ie) + (1.0_pr - scl_fltwt) * scl(ie)
             scl = scaleCoeff * scl
             WRITE (6,'("Scaling on vector(1:dim) magnitude")')
             WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                  ie, scl(ie), scaleCoeff(ie)
             WRITE (6,'("(before filtering = ",es11.4,")" )') tmp
          END IF
       END DO
       
       scl_old = scl !save scl for this time step
       startup_init = .FALSE.
       !PRINT *,'TEST scl_old ', scl_old
    END IF ! use default
  END SUBROUTINE user_scales

SUBROUTINE user_cal_cfl (use_default, ulocal, cfl_out)
  USE precision
  USE sizes
  USE pde
  IMPLICIT NONE
  LOGICAL , INTENT(INOUT) :: use_default
  REAL (pr),                                INTENT (INOUT) :: cfl_out
  REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: ulocal

  INTEGER                    :: i
  REAL (pr)                  :: flor
  REAL (pr), DIMENSION (dim) :: cfl
  REAL (pr), DIMENSION(dim,nwlt) :: h_arr
  REAL (pr) :: cp, R, myYcfl(Nspec), gam, c(nwlt)
  INTEGER :: l, nstp
  use_default = .FALSE.

  flor = 1e-12_pr
  cfl_out = flor
  
  CALL get_all_local_h (h_arr)

  DO nstp=1,nwlt
     cp=0.0_pr
     R=0.0_pr
     myYcfl(1:Nspec-1)=ulocal(nstp,nspc(1):nspc(Nspec-1))/ulocal(nstp,nden)
     myYcfl(Nspec)=1.0_pr-SUM(myYcfl(1:Nspec-1))
     DO l=1,Nspec
        cp = cp + myYcfl(l)*cp_in(l)
        R = R + myYcfl(l)/MW_in(l)
     END DO
     gam = cp/(cp-R)
     c(nstp) = SQRT(gam*(gam-1)*(ulocal(nstp,neng)-0.5_pr*SUM(ulocal(nstp,nvel(1):nvel(dim))**2)/ulocal(nstp,nden))/ulocal(nstp,nden))! spd of snd = sqrt(gamma p/rho)
  END DO

  DO i = 1, nwlt
     cfl(1:dim) = ( ABS(ulocal(i,nvel(1):nvel(dim))/u(i,nden))+c(i) ) * dt/h_arr(1:dim,i)
     cfl_out = MAX (cfl_out, MAXVAL(cfl))
  END DO

END SUBROUTINE user_cal_cfl

!******************************************************************************************
!************************************* SGS MODEL ROUTINES *********************************
!******************************************************************************************
!
! Intialize sgs model
! This routine is called once in the first
! iteration of the main time integration loop.
! weights and model filters have been setup for first loop when this routine is called.
!
SUBROUTINE user_init_sgs_model( )
  IMPLICIT NONE


! LDM: Giuliano

! THE sgs forcign is stored for the time step in sgs_mdl_force(1:nlocal,1:n_integrated)
! where nlocal should be nwlt.


!          print *,'initializing LDM ...'       
!          CALL sgs_mdl_force( u(:,1:n_integrated), nwlt, j_lev, .TRUE.)


END SUBROUTINE user_init_sgs_model

!
! calculate sgs model forcing term
! user_sgs_force is called int he beginning of each times step in time_adv_cn().
! THE sgs forcign is stored for the time step in sgs_mdl_force(1:nlocal,1:n_integrated)
! where nlocal should be nwlt.
! 
! Accesses u from field module, 
!          j_lev from wlt_vars module,
!
SUBROUTINE  user_sgs_force (u_loc, nlocal)
  IMPLICIT NONE

  INTEGER,                         INTENT (IN) :: nlocal
  REAL (pr), DIMENSION (nlocal,n_integrated), INTENT (INOUT) :: u_loc

END SUBROUTINE  user_sgs_force

  FUNCTION user_sound_speed (u, neq, nwlt)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nwlt, neq
    REAL (pr), DIMENSION (nwlt,neq), INTENT(IN) :: u
    REAL (pr), DIMENSION (nwlt) :: user_sound_speed

    !user_sound_speed(:) = SQRT( gamma*(gamma-1.0_pr)* &
    !       ( u(:,4)-0.5_pr*SUM(u(:,n_var_mom(1:dim))**2,DIM=2)/u(:,1)) ) ! pressure

    user_sound_speed(:) = 0.0_pr

  END FUNCTION user_sound_speed

END MODULE user_case
