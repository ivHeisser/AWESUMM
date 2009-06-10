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
  USE parallel
  !
  ! case specific variables
  !

  REAL (pr) :: peakchange, Amp_in, Dfac, alphcoef, pDfac, palphcoef, mytol, mixdelta, mixstopt, alpha, myRein, mydtin, mytadaptin
  REAL (pr) :: Tconst, Ptop, Pbot, newtontol, Amp, nold, pureg1, pureR1
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: pureX, pureY, pureR, pureg, puregamma
  REAL (pr) :: e0top, e0bot, rho0top, drho0top, rho0bot, drho0bot, rhoetopBC, rhoebotBC, rhoetop, rhoebot 
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: lams, Y0top, Y0bot, rhoYtopBC, rhoYbotBC, rhoYtop, rhoYbot
  REAL (pr), DIMENSION (2) :: rhoYg, drho0, dP0, c0, P0
  REAL (pr), ALLOCATABLE, DIMENSION (:) ::  mu_in, kk_in, cp_in, MW_in, gamm  
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: bD_in, gr_in
  REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: myYtmp, bndvals
  REAL (pr), ALLOCATABLE :: etastuff(:,:,:)
  INTEGER :: n_var_pressure  ! start of pressure in u array
  REAL (pr) :: Re, Pra, Sc, Fr, At, icerfdelta, ictanhdelta, picerfdelta, pictanhdelta, threshforpts, dellen
  INTEGER :: Nspec, methpdic, methpd, mykry, mylen
  INTEGER :: nden, neng, nprs, ndpx, nboy, BCver, ptsacross, j_ptsacross, delpts
  INTEGER :: limitj_pts, minpts, Linsdu, Linsdup, zord
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: ks
  INTEGER, ALLOCATABLE :: nvel(:),nspc(:) 
  LOGICAL, PARAMETER :: NS=.TRUE. ! if NS=.TRUE. - Navier-Stoke, else Euler
  LOGICAL, PARAMETER :: NSdiag=.TRUE. ! if NSdiag=.TRUE. - use viscous terms in user_rhs_diag
  LOGICAL :: GRAV, doicdiff, pertdoicdiff, diffalldir, pertdiffalldir, stepic, pertstepic, puseX, pertuseX, puseY, pertuseY, useLins, shiftp
  LOGICAL :: ppertdoicdiff, ppertdiffalldir, ppertstepic, ppertuseX, ppertuseY, ppertuseerf 
  LOGICAL :: adaptAt, AmpisA, pertintIC, pertvelIC, pflat, perturbIC, useerf, pertuseerf, hydropic, hydroln, findpwall, compdelta
  LOGICAL :: checkgradp, usedellen, useminpts, evolBC, LODIit, buffBC, cnvtBC, keepICpertsSep
  LOGICAL :: polybuff, pertchar, polyconv, usewall, lvlbuff, modwallvals, pertcnvt, etaofx, pertvol, dozeroFlux, pBrink, PLpinf, pertzero 
  REAL (pr) :: buffBeta, buffU0, buffSig, buffDomFrac, buffOff, buffFac, pBcoef, pBsig, pBeta
  LOGICAL :: savebuoys, pertY, sepP, mixinit
  LOGICAL :: adaptMagVort, saveMagVort, adaptComVort, saveComVort, adaptMagVel, saveMagVel, adaptNormS, saveNormS  !4extra - this whole line
  INTEGER :: nmvt, ncvt(3), nmvl, nnms  !4extra - this whole line
  LOGICAL :: doingmixing = .FALSE.
  LOGICAL :: donemixing = .FALSE.

CONTAINS

   SUBROUTINE  user_setup_pde ( VERB ) 
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, l   !4extra
    CHARACTER(LEN=8) :: specnum  !4extra
    PRINT * ,''
    PRINT *, '**********************Setting up PDE*****************'
    PRINT * ,'CASE: Turbulent mixing '
    PRINT *, '*****************************************************'

    n_integrated = dim + 1 + Nspec      
    n_time_levels = 1  !--3 time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 1
    IF (savebuoys) n_var_additional = n_var_additional + 2

    !4extra - need all these definitions
    IF( adaptMagVort .or. saveMagVort ) THEN
       n_var_additional = n_var_additional + 1
       nmvt = n_var_time_levels + n_var_additional
    END IF
    IF( (adaptComVort .or. saveComVort) .AND. dim==2 ) THEN
       n_var_additional = n_var_additional + 1
       ncvt(:) = n_var_time_levels + n_var_additional
    END IF
    IF( (adaptComVort .or. saveComVort) .AND. dim==3 ) THEN
       DO i=1,3
          n_var_additional = n_var_additional + 1
          ncvt(i) = n_var_time_levels + n_var_additional
       END DO
    END IF
    IF( adaptMagVel  .OR. saveMagVel  ) THEN
       n_var_additional = n_var_additional + 1
       nmvl = n_var_time_levels + n_var_additional
    END IF
    IF( adaptNormS   .OR. saveNormS   ) THEN
       n_var_additional = n_var_additional + 1
       nnms = n_var_time_levels + n_var_additional
    END IF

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
 
    IF (savebuoys) THEN
       ndpx = nprs + 1
       nboy = nprs + 2
    ELSE
       ndpx = nprs
       nboy = nprs
    END IF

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
    IF (ALLOCATED(bndvals)) DEALLOCATE(bndvals)
    ALLOCATE(bndvals(dim+Nspec+3,2))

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
    IF (savebuoys) THEN
       WRITE (u_variable_names(ndpx), u_variable_names_fmt) 'dPdx  '
       WRITE (u_variable_names(nboy), u_variable_names_fmt) 'Buoy  '
    END IF
    
    !4extra - need all these definitions
    IF( adaptMagVort .or. saveMagVort ) WRITE (u_variable_names(nmvt), u_variable_names_fmt) 'MagVort  '
    IF( (adaptComVort .or. saveComVort) .AND. dim==2 )  WRITE (u_variable_names(ncvt(1)), u_variable_names_fmt) 'ComVort  '
    IF( (adaptComVort .or. saveComVort) .AND. dim==3 ) THEN
       DO l=1,3
          WRITE (specnum,'(I8)') l
          WRITE (u_variable_names(ncvt(l)), u_variable_names_fmt) TRIM('ComVort_'//ADJUSTL(TRIM(specnum)))//'  '
       END DO
    END IF
    IF( adaptMagVel  .OR. saveMagVel  )  WRITE (u_variable_names(nmvl), u_variable_names_fmt) 'MagVel  '
    IF( adaptNormS   .OR. saveNormS   )  WRITE (u_variable_names(nnms), u_variable_names_fmt) 'NormS  '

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

    !4extra - adapt
    IF( adaptMagVort ) n_var_adapt(nmvt,1)     = .TRUE.
    IF( adaptComVort ) n_var_adapt(ncvt(:),1)  = .TRUE.
    IF( adaptMagVel  ) n_var_adapt(nmvl,1)     = .TRUE.
    IF( adaptNormS   ) n_var_adapt(nnms,1)     = .TRUE.


    !--integrated variables at first time level

    !Variables that need to be interpoleted to new adapted grid in initial grid adaptation
    n_var_interpolate        = .FALSE. !intialize
    n_var_interpolate(1:n_var_pressure,0) = .TRUE.  

    !Variables that need to be interpoleted to new adapted grid at each time step
    n_var_interpolate(1:n_var_pressure,1) = .TRUE. 

    IF (savebuoys) n_var_interpolate(ndpx,:) = .TRUE.
    IF (savebuoys) n_var_interpolate(nboy,:) = .TRUE.

    !4extra - need these
    IF( saveMagVort ) n_var_interpolate(nmvt,:)     = .TRUE.
    IF( saveComVort ) n_var_interpolate(ncvt(:),:)  = .TRUE.
    IF( saveMagVel  ) n_var_interpolate(nmvl,:)     = .TRUE.
    IF( saveNormS   ) n_var_interpolate(nnms,:)     = .TRUE.

    !
    ! setup which components we have an exact solution for
    !
    n_var_exact_soln = .FALSE. !intialize
   ! n_var_exact_soln(1:dim+2,0:1) = .TRUE.

    !
    ! setup which variables we will save the solution
    !
    n_var_save = .FALSE. !intialize 
    n_var_save(1:n_var_pressure) = .TRUE. ! save all for restarting code

    IF (savebuoys) n_var_save(ndpx) = .TRUE.
    IF (savebuoys) n_var_save(nboy) = .TRUE.

    !4extra - need these
    IF( saveMagVort ) n_var_save(nmvt)     = .TRUE.
    IF( saveComVort ) n_var_save(ncvt(:))  = .TRUE.
    IF( saveMagVel  ) n_var_save(nmvl)     = .TRUE.
    IF( saveNormS   ) n_var_save(nnms)     = .TRUE.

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
    INTEGER :: i, j, jj, ll
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
   ! 
   ! User defined variables
   !

    REAL (pr) :: mycp, myR, mygamm, zdiff, xdiff, mygr, myy, lammag, tempuse, pshift, minzdiff
    REAL (pr) :: ntem, iterdiff, initdiff, mydel, curtau, fofn, deln, delnold, delfofn
    REAL (pr) :: oldx0, curx0, cureta, Ptemp
    REAL (pr) :: myG1, myA1, myG2, myA2, tempdel
    REAL (pr) :: diffdt, difft, curt, actdellen
    REAL (pr), DIMENSION (Nspec) :: myF
    REAL (pr), DIMENSION (dim) :: Lxyz
    REAL (pr), DIMENSION (2,Nspec) :: lamda
!    REAL (pr), DIMENSION (Nspec) :: pureX, pureY, pureR, pureg, puregamma
    REAL (pr), DIMENSION (dim) :: delxyz
    REAL (pr), ALLOCATABLE :: holdontome(:,:,:)
    REAL (pr) :: philo(2), dphilo(2), pdelx
    REAL (pr), DIMENSION (Nspec-1,nlocal,dim) :: du
    REAL (pr), DIMENSION (Nspec-1,nlocal,dim) :: d2u
    INTEGER :: myiter, bigi, bigiter, piter, zeroorone, oneortwo, twoorthree
    INTEGER :: Nt, tstp, minzloc, j_del, ppts
    INTEGER, PARAMETER :: methdiff=1, IDdiff=01, meth=1
    REAL (pr), ALLOCATABLE :: pchecker(:)
    REAL (pr) :: topbnd, botbnd, buffsize    

     !___________________________USE THIS FOR LABELING___________________________

     !^^^^^^^^^^^^^^^^^^^^^^^^^^^USE THIS FOR LABELING^^^^^^^^^^^^^^^^^^^^^^^^^^^

     IF (NOT(ALLOCATED(lams))) ALLOCATE(lams(1:dim-1))
     IF (NOT(ALLOCATED(Y0top))) ALLOCATE(Y0top(1:Nspec))
     IF (NOT(ALLOCATED(Y0bot))) ALLOCATE(Y0bot(1:Nspec))
     IF (NOT(ALLOCATED(rhoYtopBC))) ALLOCATE(rhoYtopBC(1:Nspec-1))
     IF (NOT(ALLOCATED(rhoYbotBC))) ALLOCATE(rhoYbotBC(1:Nspec-1))
     IF (NOT(ALLOCATED(rhoYtop))) ALLOCATE(rhoYtop(1:Nspec-1))
     IF (NOT(ALLOCATED(rhoYbot))) ALLOCATE(rhoYbot(1:Nspec-1))
     IF (ALLOCATED(etastuff)) DEALLOCATE(etastuff)
     ALLOCATE(etastuff(nlocal,2,Nspec))

     Lxyz(1:dim)=xyzlimits(2,1:dim)-xyzlimits(1,1:dim)
     lams(1:dim-1)=ks(1:dim-1)*2.0_pr*pi/Lxyz(2:dim)
     lammag=SQRT(SUM(lams(1:dim-1)**2))

     pureX(1)=1.0_pr-peakchange
     pureX(2)=1.0_pr-pureX(1)
     pureY(:)=MW_in(1)*pureX(:)/(MW_in(1)*pureX(:) + MW_in(2)*(1.0_pr-pureX(:)))
     pureg(:)=pureY(:)*gr_in(1)+(1.0_pr-pureY(:))*gr_in(2)
     pureg1=pureg(1)
     pureR(:)=pureY(:)/MW_in(1)+(1.0_pr-pureY(:))/MW_in(2)
     pureR1=pureR(1)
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

  IF (IC_restart ) THEN !in the case of restart
    !if restarts - DO NOTHING
          IF (modwallvals) THEN
             buffsize=(xyzlimits(2,1)-xyzlimits(1,1))*buffDomFrac/2.0
             botbnd=xyzlimits(1,1)+buffsize
             topbnd=xyzlimits(2,1)-buffsize

             minzdiff=Lxyz(1)
             minzloc=1
             DO i=1,nlocal
                zdiff = x(i,1) - topbnd
                IF (ABS(zdiff) < minzdiff) THEN 
                   minzloc=i
                   minzdiff=ABS(zdiff)
                END IF   
             END DO
             pshift = x(minzloc,1)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(dim+Nspec+3,2) = pshift 
             pshift = u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(nden,2) = pshift 

             minzdiff=Lxyz(1)
             minzloc=1
             DO i=1,nlocal
                zdiff = x(i,1) - botbnd
                IF (ABS(zdiff) < minzdiff) THEN 
                   minzloc=i
                   minzdiff=ABS(zdiff)
                END IF   
             END DO
             pshift = x(minzloc,1)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(dim+Nspec+3,1) = pshift 
             pshift = u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(nden,1) = pshift 
             DO i=1,nlocal
                IF (x(i,1)<botbnd) THEN
                   u(i,nden) = bndvals(nden,1)*EXP(-pureg(2)/Fr**2/pureR(2)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,1)))
                   u(i,nprs) = u(i,nden)*pureR(2)*Tconst
                ELSE IF (x(i,1)>topbnd) THEN
                   u(i,nden) = bndvals(nden,2)*EXP(-pureg(1)/Fr**2/pureR(1)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,2)))
                   u(i,nprs) = u(i,nden)*pureR(1)*Tconst
                END IF
             END DO
          END IF

          CALL c_diff_fast(u(:,nden), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
          minzdiff=Lxyz(1)
          minzloc=1
          DO i=1,nlocal
             zdiff = x(i,1) - xyzlimits(2,1)
             IF (ABS(zdiff) < minzdiff) THEN 
                minzloc=i
                minzdiff=ABS(zdiff)
             END IF   
          END DO
          DO i=1,Nspec-1
             pshift=u(minzloc,nspc(i))/u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             Y0top(i) = pshift 
          END DO
          Y0top(Nspec)=1.0_pr-SUM(Y0top(1:Nspec-1))

          pshift = u(minzloc,nden)
          CALL valminzdiff(minzdiff,pshift)
          rho0top = pshift 

          pshift=du(1,minzloc,1)
          CALL valminzdiff(minzdiff,pshift)
          drho0top=pshift
          
          rhoYtopBC(1:Nspec-1) = Y0top(1:Nspec-1)*drho0top
          rhoYtop(1:Nspec-1) = Y0top(1:Nspec-1)*rho0top
          rhoetopBC = Tconst*SUM((cp_in(:) - 1.0_pr/MW_in(:))*Y0top(:))*drho0top
          e0top = Tconst*SUM((cp_in(:) - 1.0_pr/MW_in(:))*Y0top(:))
          rhoetop = e0top*rho0top

          PRINT *, 'Top location:', x(minzloc,:)

          minzdiff=Lxyz(1)
          minzloc=1
          DO i=1,nlocal
             zdiff = x(i,1) - xyzlimits(1,1)
             IF (ABS(zdiff) < minzdiff) THEN 
                minzloc=i
                minzdiff=ABS(zdiff)
             END IF   
          END DO
          DO i=1,Nspec-1
             pshift=u(minzloc,nspc(i))/u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             Y0bot(i) = pshift 
          END DO
          Y0bot(Nspec)=1.0_pr-SUM(Y0bot(1:Nspec-1))

          pshift = u(minzloc,nden)
          CALL valminzdiff(minzdiff,pshift)
          rho0bot = pshift 

          pshift=du(1,minzloc,1)
          CALL valminzdiff(minzdiff,pshift)
          drho0bot=pshift
          
          rhoYbotBC(1:Nspec-1) = Y0bot(1:Nspec-1)*drho0bot
          rhoYbot(1:Nspec-1) = Y0bot(1:Nspec-1)*rho0bot
          rhoebotBC = Tconst*SUM((cp_in(:) - 1.0_pr/MW_in(:))*Y0bot(:))*drho0bot
          e0bot = Tconst*SUM((cp_in(:) - 1.0_pr/MW_in(:))*Y0bot(:))
          rhoebot = e0bot*rho0bot

          PRINT *, 'Bottom location:', x(minzloc,:)

          PRINT *, '---BOUNDARY VALUES---'

          PRINT *, 'Y0_top=',Y0top
          PRINT *, 'rho0_top= ',rho0top
          PRINT *, 'drho0_top=',drho0top
          PRINT *, 'e0_top= ', e0top
          PRINT *, 'Y0_bot=',Y0bot
          PRINT *, 'rho0_bot= ',rho0bot
          PRINT *, 'drho0_bot=',drho0bot
          PRINT *, 'e0_bot=',e0bot

          PRINT *, 'drhoY_top=', rhoYtopBC
          PRINT *, 'drhoe_top= ',rhoetopBC
          PRINT *, 'drhoY_bot= ',rhoYbotBC
          PRINT *, 'drhoe_bot=', rhoebotBC

          PRINT *, 'rhoY_top=', rhoYtop
          PRINT *, 'rhoe_top= ',rhoetop
          PRINT *, 'rhoY_bot= ',rhoYbot
          PRINT *, 'rhoe_bot=', rhoebot

          PRINT *, '^^^BOUNDARY VALUES^^^'

          IF (usewall) THEN
             bndvals(nden,1)=rho0bot
             bndvals(nden,2)=rho0top
             bndvals(nvel(1):nvel(dim),:)=0.0_pr    
             bndvals(neng,1)=rhoebot
             bndvals(neng,2)=rhoetop
             bndvals(nspc(1):nspc(Nspec-1),1)=rhoYbot(1:Nspec-1)
             bndvals(nspc(1):nspc(Nspec-1),2)=rhoYtop(1:Nspec-1)
             bndvals(nprs,1)=rhoebot/( (SUM(rhoYbot(1:Nspec-1)*cp_in(1:Nspec-1))+(rho0bot-SUM(rhoYbot(1:Nspec-1)))*cp_in(Nspec)) / &
                                       (SUM(rhoYbot(1:Nspec-1)/MW_in(1:Nspec-1))+(rho0bot-SUM(rhoYbot(1:Nspec-1)))/MW_in(Nspec)) - 1.0_pr )
             bndvals(nprs,2)=rhoetop/( (SUM(rhoYtop(1:Nspec-1)*cp_in(1:Nspec-1))+(rho0top-SUM(rhoYtop(1:Nspec-1)))*cp_in(Nspec)) / &
                                       (SUM(rhoYtop(1:Nspec-1)/MW_in(1:Nspec-1))+(rho0top-SUM(rhoYtop(1:Nspec-1)))/MW_in(Nspec)) - 1.0_pr )
             bndvals(dim+Nspec+3,:)=xyzlimits(:,1)
          ELSE          
             buffsize=(xyzlimits(2,1)-xyzlimits(1,1))*buffDomFrac/2.0
             botbnd=xyzlimits(1,1)+buffsize
             topbnd=xyzlimits(2,1)-buffsize

             minzdiff=Lxyz(1)
             minzloc=1
             DO i=1,nlocal
                zdiff = x(i,1) - topbnd
                IF (ABS(zdiff) < minzdiff) THEN 
                   minzloc=i
                   minzdiff=ABS(zdiff)
                END IF   
             END DO
             pshift = x(minzloc,1)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(dim+Nspec+3,2) = pshift 
             pshift = u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(nden,2) = pshift 

             minzdiff=Lxyz(1)
             minzloc=1
             DO i=1,nlocal
                zdiff = x(i,1) - botbnd
                IF (ABS(zdiff) < minzdiff) THEN 
                   minzloc=i
                   minzdiff=ABS(zdiff)
                END IF   
             END DO
             pshift = x(minzloc,1)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(dim+Nspec+3,1) = pshift 
             pshift = u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(nden,1) = pshift 

             bndvals(nvel(1):nvel(dim),:)=0.0_pr    
             bndvals(neng,1)=e0bot*bndvals(nden,1)
             bndvals(neng,2)=e0top*bndvals(nden,2)
             bndvals(nspc(1):nspc(Nspec-1),1)=Y0bot(1:Nspec-1)*bndvals(nden,1)
             bndvals(nspc(1):nspc(Nspec-1),2)=Y0top(1:Nspec-1)*bndvals(nden,2)
             bndvals(nprs,1)=bndvals(neng,1)/( (SUM(bndvals(nspc(1):nspc(Nspec-1),1)*cp_in(1:Nspec-1))+(bndvals(nden,1)-SUM(bndvals(nspc(1):nspc(Nspec-1),1)))*cp_in(Nspec)) / &
                                       (SUM(bndvals(nspc(1):nspc(Nspec-1),1)/MW_in(1:Nspec-1))+(bndvals(nden,1)-SUM(bndvals(nspc(1):nspc(Nspec-1),1)))/MW_in(Nspec)) - 1.0_pr )
             bndvals(nprs,2)=bndvals(neng,2)/( (SUM(bndvals(nspc(1):nspc(Nspec-1),2)*cp_in(1:Nspec-1))+(bndvals(nden,2)-SUM(bndvals(nspc(1):nspc(Nspec-1),2)))*cp_in(Nspec)) / &
                                       (SUM(bndvals(nspc(1):nspc(Nspec-1),2)/MW_in(1:Nspec-1))+(bndvals(nden,2)-SUM(bndvals(nspc(1):nspc(Nspec-1),2)))/MW_in(Nspec)) - 1.0_pr )
          END IF

          rhoYg(1) = (SUM(rhoYtop(1:Nspec-1)*gr_in(1:Nspec-1)) + (rho0top-SUM(rhoYtop(1:Nspec-1)))*gr_in(Nspec))/Fr**2
          rhoYg(2) = (SUM(rhoYbot(1:Nspec-1)*gr_in(1:Nspec-1)) + (rho0bot-SUM(rhoYbot(1:Nspec-1)))*gr_in(Nspec))/Fr**2
          drho0(1) = drho0top
          drho0(2) = drho0bot
          P0(1) = rho0top*Tconst*SUM(1.0_pr/MW_in(:)*Y0top(:))
          P0(2) = rho0bot*Tconst*SUM(1.0_pr/MW_in(:)*Y0bot(:))
          
          CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
          minzdiff=Lxyz(1)
          minzloc=1
          DO i=1,nlocal
             zdiff = x(i,1) - xyzlimits(2,1)
             IF (ABS(zdiff) < minzdiff) THEN 
                minzloc=i
                minzdiff=ABS(zdiff)
             END IF   
          END DO
          pshift=du(1,minzloc,1)
          CALL valminzdiff(minzdiff,pshift)
          dP0(1)=pshift
          
          minzdiff=Lxyz(1)
          minzloc=1
          DO i=1,nlocal
             zdiff = x(i,1) - xyzlimits(1,1)
             IF (ABS(zdiff) < minzdiff) THEN 
                minzloc=i
                minzdiff=ABS(zdiff)
             END IF   
          END DO
          pshift=du(1,minzloc,1)
          CALL valminzdiff(minzdiff,pshift)
          dP0(2)=pshift

          c0(:)=SQRT(puregamma(:)*pureR(:)*Tconst)
          
          PRINT *, 'rhoYg', rhoYg
          PRINT *, 'dP0', dP0
          PRINT *, 'drho0', drho0
          PRINT *, 'c0', c0

  ELSE IF (IC_from_file) THEN  ! Initial conditions read from data file 
    !
    ! Modify appropriate values
    ! 
          IF (modwallvals) THEN
             buffsize=(xyzlimits(2,1)-xyzlimits(1,1))*buffDomFrac/2.0
             botbnd=xyzlimits(1,1)+buffsize
             topbnd=xyzlimits(2,1)-buffsize

             minzdiff=Lxyz(1)
             minzloc=1
             DO i=1,nlocal
                zdiff = x(i,1) - topbnd
                IF (ABS(zdiff) < minzdiff) THEN 
                   minzloc=i
                   minzdiff=ABS(zdiff)
                END IF   
             END DO
             pshift = x(minzloc,1)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(dim+Nspec+3,2) = pshift 
             pshift = u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(nden,2) = pshift 

             minzdiff=Lxyz(1)
             minzloc=1
             DO i=1,nlocal
                zdiff = x(i,1) - botbnd
                IF (ABS(zdiff) < minzdiff) THEN 
                   minzloc=i
                   minzdiff=ABS(zdiff)
                END IF   
             END DO
             pshift = x(minzloc,1)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(dim+Nspec+3,1) = pshift 
             pshift = u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(nden,1) = pshift 
             DO i=1,nlocal
                IF (x(i,1)<botbnd) THEN
                   u(i,nden) = bndvals(nden,1)*EXP(-pureg(2)/Fr**2/pureR(2)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,1)))
                   u(i,nprs) = u(i,nden)*pureR(2)*Tconst
                ELSE IF (x(i,1)>topbnd) THEN
                   u(i,nden) = bndvals(nden,2)*EXP(-pureg(1)/Fr**2/pureR(1)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,2)))
                   u(i,nprs) = u(i,nden)*pureR(1)*Tconst
                END IF
             END DO
          END IF

          CALL c_diff_fast(u(:,nden), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
          minzdiff=Lxyz(1)
          minzloc=1
          DO i=1,nlocal
             zdiff = x(i,1) - xyzlimits(2,1)
             IF (ABS(zdiff) < minzdiff) THEN 
                minzloc=i
                minzdiff=ABS(zdiff)
             END IF   
          END DO
          DO i=1,Nspec-1
             pshift=u(minzloc,nspc(i))/u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             Y0top(i) = pshift 
          END DO
          Y0top(Nspec)=1.0_pr-SUM(Y0top(1:Nspec-1))

          pshift = u(minzloc,nden)
          CALL valminzdiff(minzdiff,pshift)
          rho0top = pshift 

          pshift=du(1,minzloc,1)
          CALL valminzdiff(minzdiff,pshift)
          drho0top=pshift
          
          rhoYtopBC(1:Nspec-1) = Y0top(1:Nspec-1)*drho0top
          rhoYtop(1:Nspec-1) = Y0top(1:Nspec-1)*rho0top
          rhoetopBC = Tconst*SUM((cp_in(:) - 1.0_pr/MW_in(:))*Y0top(:))*drho0top
          e0top = Tconst*SUM((cp_in(:) - 1.0_pr/MW_in(:))*Y0top(:))
          rhoetop = e0top*rho0top

          PRINT *, 'Top location:', x(minzloc,:)

          minzdiff=Lxyz(1)
          minzloc=1
          DO i=1,nlocal
             zdiff = x(i,1) - xyzlimits(1,1)
             IF (ABS(zdiff) < minzdiff) THEN 
                minzloc=i
                minzdiff=ABS(zdiff)
             END IF   
          END DO
          DO i=1,Nspec-1
             pshift=u(minzloc,nspc(i))/u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             Y0bot(i) = pshift 
          END DO
          Y0bot(Nspec)=1.0_pr-SUM(Y0bot(1:Nspec-1))

          pshift = u(minzloc,nden)
          CALL valminzdiff(minzdiff,pshift)
          rho0bot = pshift 

          pshift=du(1,minzloc,1)
          CALL valminzdiff(minzdiff,pshift)
          drho0bot=pshift
          
          rhoYbotBC(1:Nspec-1) = Y0bot(1:Nspec-1)*drho0bot
          rhoYbot(1:Nspec-1) = Y0bot(1:Nspec-1)*rho0bot
          rhoebotBC = Tconst*SUM((cp_in(:) - 1.0_pr/MW_in(:))*Y0bot(:))*drho0bot
          e0bot = Tconst*SUM((cp_in(:) - 1.0_pr/MW_in(:))*Y0bot(:))
          rhoebot = e0bot*rho0bot

          PRINT *, 'Bottom location:', x(minzloc,:)

          PRINT *, '---BOUNDARY VALUES---'

          PRINT *, 'Y0_top=',Y0top
          PRINT *, 'rho0_top= ',rho0top
          PRINT *, 'drho0_top=',drho0top
          PRINT *, 'e0_top= ', e0top
          PRINT *, 'Y0_bot=',Y0bot
          PRINT *, 'rho0_bot= ',rho0bot
          PRINT *, 'drho0_bot=',drho0bot
          PRINT *, 'e0_bot=',e0bot

          PRINT *, 'drhoY_top=', rhoYtopBC
          PRINT *, 'drhoe_top= ',rhoetopBC
          PRINT *, 'drhoY_bot= ',rhoYbotBC
          PRINT *, 'drhoe_bot=', rhoebotBC

          PRINT *, 'rhoY_top=', rhoYtop
          PRINT *, 'rhoe_top= ',rhoetop
          PRINT *, 'rhoY_bot= ',rhoYbot
          PRINT *, 'rhoe_bot=', rhoebot

          PRINT *, '^^^BOUNDARY VALUES^^^'

          IF (usewall) THEN
             bndvals(nden,1)=rho0bot
             bndvals(nden,2)=rho0top
             bndvals(nvel(1):nvel(dim),:)=0.0_pr    
             bndvals(neng,1)=rhoebot
             bndvals(neng,2)=rhoetop
             bndvals(nspc(1):nspc(Nspec-1),1)=rhoYbot(1:Nspec-1)
             bndvals(nspc(1):nspc(Nspec-1),2)=rhoYtop(1:Nspec-1)
             bndvals(nprs,1)=rhoebot/( (SUM(rhoYbot(1:Nspec-1)*cp_in(1:Nspec-1))+(rho0bot-SUM(rhoYbot(1:Nspec-1)))*cp_in(Nspec)) / &
                                       (SUM(rhoYbot(1:Nspec-1)/MW_in(1:Nspec-1))+(rho0bot-SUM(rhoYbot(1:Nspec-1)))/MW_in(Nspec)) - 1.0_pr )
             bndvals(nprs,2)=rhoetop/( (SUM(rhoYtop(1:Nspec-1)*cp_in(1:Nspec-1))+(rho0top-SUM(rhoYtop(1:Nspec-1)))*cp_in(Nspec)) / &
                                       (SUM(rhoYtop(1:Nspec-1)/MW_in(1:Nspec-1))+(rho0top-SUM(rhoYtop(1:Nspec-1)))/MW_in(Nspec)) - 1.0_pr )
             bndvals(dim+Nspec+3,:)=xyzlimits(:,1)
          ELSE          
             buffsize=(xyzlimits(2,1)-xyzlimits(1,1))*buffDomFrac/2.0
             botbnd=xyzlimits(1,1)+buffsize
             topbnd=xyzlimits(2,1)-buffsize

             minzdiff=Lxyz(1)
             minzloc=1
             DO i=1,nlocal
                zdiff = x(i,1) - topbnd
                IF (ABS(zdiff) < minzdiff) THEN 
                   minzloc=i
                   minzdiff=ABS(zdiff)
                END IF   
             END DO
             pshift = x(minzloc,1)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(dim+Nspec+3,2) = pshift 
             pshift = u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(nden,2) = pshift 

             minzdiff=Lxyz(1)
             minzloc=1
             DO i=1,nlocal
                zdiff = x(i,1) - botbnd
                IF (ABS(zdiff) < minzdiff) THEN 
                   minzloc=i
                   minzdiff=ABS(zdiff)
                END IF   
             END DO
             pshift = x(minzloc,1)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(dim+Nspec+3,1) = pshift 
             pshift = u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(nden,1) = pshift 

             bndvals(nvel(1):nvel(dim),:)=0.0_pr    
             bndvals(neng,1)=e0bot*bndvals(nden,1)
             bndvals(neng,2)=e0top*bndvals(nden,2)
             bndvals(nspc(1):nspc(Nspec-1),1)=Y0bot(1:Nspec-1)*bndvals(nden,1)
             bndvals(nspc(1):nspc(Nspec-1),2)=Y0top(1:Nspec-1)*bndvals(nden,2)
             bndvals(nprs,1)=bndvals(neng,1)/( (SUM(bndvals(nspc(1):nspc(Nspec-1),1)*cp_in(1:Nspec-1))+(bndvals(nden,1)-SUM(bndvals(nspc(1):nspc(Nspec-1),1)))*cp_in(Nspec)) / &
                                       (SUM(bndvals(nspc(1):nspc(Nspec-1),1)/MW_in(1:Nspec-1))+(bndvals(nden,1)-SUM(bndvals(nspc(1):nspc(Nspec-1),1)))/MW_in(Nspec)) - 1.0_pr )
             bndvals(nprs,2)=bndvals(neng,2)/( (SUM(bndvals(nspc(1):nspc(Nspec-1),2)*cp_in(1:Nspec-1))+(bndvals(nden,2)-SUM(bndvals(nspc(1):nspc(Nspec-1),2)))*cp_in(Nspec)) / &
                                       (SUM(bndvals(nspc(1):nspc(Nspec-1),2)/MW_in(1:Nspec-1))+(bndvals(nden,2)-SUM(bndvals(nspc(1):nspc(Nspec-1),2)))/MW_in(Nspec)) - 1.0_pr )
          END IF

          rhoYg(1) = (SUM(rhoYtop(1:Nspec-1)*gr_in(1:Nspec-1)) + (rho0top-SUM(rhoYtop(1:Nspec-1)))*gr_in(Nspec))/Fr**2
          rhoYg(2) = (SUM(rhoYbot(1:Nspec-1)*gr_in(1:Nspec-1)) + (rho0bot-SUM(rhoYbot(1:Nspec-1)))*gr_in(Nspec))/Fr**2
          drho0(1) = drho0top
          drho0(2) = drho0bot
          P0(1) = rho0top*Tconst*SUM(1.0_pr/MW_in(:)*Y0top(:))
          P0(2) = rho0bot*Tconst*SUM(1.0_pr/MW_in(:)*Y0bot(:))
          
          CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
          minzdiff=Lxyz(1)
          minzloc=1
          DO i=1,nlocal
             zdiff = x(i,1) - xyzlimits(2,1)
             IF (ABS(zdiff) < minzdiff) THEN 
                minzloc=i
                minzdiff=ABS(zdiff)
             END IF   
          END DO
          pshift=du(1,minzloc,1)
          CALL valminzdiff(minzdiff,pshift)
          dP0(1)=pshift
          
          minzdiff=Lxyz(1)
          minzloc=1
          DO i=1,nlocal
             zdiff = x(i,1) - xyzlimits(1,1)
             IF (ABS(zdiff) < minzdiff) THEN 
                minzloc=i
                minzdiff=ABS(zdiff)
             END IF   
          END DO
          pshift=du(1,minzloc,1)
          CALL valminzdiff(minzdiff,pshift)
          dP0(2)=pshift

          c0(:)=SQRT(puregamma(:)*pureR(:)*Tconst)
          
          PRINT *, 'rhoYg', rhoYg
          PRINT *, 'dP0', dP0
          PRINT *, 'drho0', drho0
          PRINT *, 'c0', c0
  ELSE

     IF (compdelta) THEN
        j_del = j_ptsacross
        IF (limitj_pts == 4) j_del=MIN(j_ptsacross,j_lev)
        IF (limitj_pts == 3) j_del=MIN(j_ptsacross,j_lev_init)
        IF (limitj_pts == 2) j_del=MIN(j_ptsacross,j_mx)
        IF (limitj_pts == 1) j_del=MIN(j_ptsacross,j_mx-1)
        IF (usedellen) THEN
           IF (useminpts) j_del=MIN(j_ptsacross,j_lev)
           ptsacross = CEILING(dellen*REAL(mxyz(1)*2**(j_del-1),pr)/Lxyz(1)) + 1  !p-1 is number of intervals
           IF (useminpts) ptsacross = MAX(ptsacross,minpts)
        END IF
        actdellen = REAL(ptsacross-1,pr)*Lxyz(1)/REAL(mxyz(1)*2**(j_del-1),pr)
        PRINT *, ' ptsacross=', ptsacross
        PRINT *, ' dellen=', dellen
        PRINT *, ' actual dellen=', actdellen
        PRINT *, ' j_lev=', j_lev
        PRINT *, ' j_del=', j_del
        CALL deltapts(j_del,tempdel,1,ptsacross)
        icerfdelta=tempdel
        CALL deltapts(j_del,tempdel,0,ptsacross)
        ictanhdelta=tempdel
     END IF

     IF (mixinit) THEN
        IF (compdelta) THEN
           IF (usedellen) THEN
              ptsacross = CEILING(dellen*REAL(mxyz(1)*2**(j_mx-1),pr)/Lxyz(1)) + 1  !p-1 is number of intervals
              IF (useminpts) ptsacross = MAX(ptsacross,minpts)
           END IF
           mixdelta = REAL(ptsacross-1,pr)*Lxyz(1)/REAL(mxyz(1)*2**(j_mx-1),pr)
        ELSE
           IF (useerf) THEN           
              CALL ptsdelta(j_mx,icerfdelta,1,delpts,mixdelta)
           ELSE
              CALL ptsdelta(j_mx,ictanhdelta,2,delpts,mixdelta)
           END IF
           mixdelta=MAX(REAL(delpts-1,pr)*Lxyz(1)/REAL(mxyz(1)*2**(j_mx-1),pr),2.0_pr*mixdelta)
        END IF
     END IF

     !___________________________Finding n___________________________
     !IF (BCver < 0 ) THEN
     !  nold = (pureg(1)/pureR(1)-pureg(2)/pureR(2)) / (pureg(1)/pureR(1)+pureg(2)/pureR(2)) * lammag/Fr**2
     !ELSE
     nold=1.0_pr
     iterdiff=10.0_pr
     mydel=1.0e-8_pr
     myiter=1
     curtau=0.1_pr
     PRINT *,'ENTERING MY NEWTON METHOD FOR n... ','n=',nold
     DO WHILE (iterdiff>newtontol)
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
           myF(1)=           DEXP(-lamda(1,1)*xyzlimits(2,1))-           DEXP(-lamda(2,1)*xyzlimits(2,1))
           myG2=lamda(1,2)*DEXP(-lamda(1,2)*xyzlimits(1,1))-lamda(2,2)*DEXP(-lamda(2,2)*xyzlimits(1,1))
           myF(2)=           DEXP(-lamda(1,2)*xyzlimits(1,1))-           DEXP(-lamda(2,2)*xyzlimits(1,1))
           myA1=ntem**2/pureR(1)/Tconst+lammag**2*puregamma(1)
           myA2=ntem**2/pureR(2)/Tconst+lammag**2*puregamma(2)

           IF (BCver<0) THEN
              myF(:) = 1.0_pr
              myG1   = lamda(2,1)
              myG2   = lamda(1,2)
           END IF

           fofn=lammag**2*myF(1)*myF(2)/Fr**2*(pureg(1)*puregamma(1)*myA2/pureR(1) - pureg(2)*puregamma(2)*myA1/pureR(2)) / &
                                          (puregamma(2)/pureR(2)*myG2*myA1*myF(1)-puregamma(1)/pureR(1)*myG1*myA2*myF(2)) - ntem**2
           !fofn=(pureg(1)/pureR(1)**2/myA1 - pureg(2)/pureR(2)**2/myA2)/Tconst - puregamma(1)*myG1/pureR(1)/myF(1)/myA1 + puregamma(2)*myG2/pureR(2)/myF(2)/myA2
           !fofn= -puregamma(1)*myG1/pureR(1)/myF(1)/myA1 + puregamma(2)*myG2/pureR(2)/myF(2)/myA2

           !************n=f(n)  ends  here for given ntem resulting fofn**************** 

           IF (bigi.eq.1) delfofn=fofn
        END DO
        deln=-fofn*mydel/(fofn-delfofn)  
        IF (myiter.ne.1) curtau = curtau*delnold/(delnold-deln)
        delnold=deln
        nold=deln*curtau+nold
        IF (myiter.eq.1) initdiff=ABS(deln)
        iterdiff=ABS(deln)/initdiff
        IF (ABS(deln)<1.0e-16) iterdiff=0.0_pr

        PRINT *, 'During iter ', myiter, ' iterdiff/initdiff = ', iterdiff 
        PRINT *, 'initdiff=', initdiff, '  n=', nold
        PRINT *, 'tau=',curtau
        myiter=myiter+1
     END DO
     PRINT *,'LEAVING  MY NEWTON METHOD FOR n... ','n=',nold
     !END IF
     !PRINT *,'FOUND n = ', nold
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Finding n^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________Setting case type___________________________
     oneortwo=1
     twoorthree=2
     zeroorone=0
     IF (NOT(perturbIC) .OR. NOT(pertintIC) .OR. (Amp_in .lt. 1.0e-16) .OR. pflat) oneortwo=2
     IF ((pflat .OR. pertvol) .AND. (Amp_in .gt. 1.0e-16)) twoorthree=3
     IF (pertY .OR. pertzero) zeroorone=1
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Setting case type^^^^^^^^^^^^^^^^^^^^^^^^^^^

     DO bigiter=oneortwo,twoorthree+zeroorone
        IF (bigiter == 2) THEN
           Amp = 0.0_pr  !Last find solution with flat interface
        ELSE
           IF (AmpisA) THEN
              Amp=Amp_in
           ELSE
              Amp=nold*Amp_in/2.0_pr
           END IF
        END IF

     !___________________________Setting up X and Y___________________________
        IF (stepic) THEN
           DO i=1,nlocal
              zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))) 
              IF (zdiff .gt. 1.0e-12_pr) THEN
                 u(i,nspc(1))=1.0_pr-peakchange
              ELSEIF (zdiff .lt. -1.0e-12_pr) THEN
                 u(i,nspc(1))=peakchange
              ELSE
                 u(i,nspc(1))=0.5_pr
              END IF
           END DO
        ELSE IF (doicdiff) THEN
           DO i=1,nlocal
              zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))) 
              IF (zdiff .gt. 1.0e-12_pr) THEN
                 u(i,nspc(1))=1.0_pr-peakchange
              ELSEIF (zdiff .lt. -1.0e-12_pr) THEN
                 u(i,nspc(1))=peakchange
              ELSE
                 u(i,nspc(1))=0.5_pr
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
                 zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))) 
                 u(i,nspc(1)) = 1.0_pr/2.0_pr +  (1.0_pr/2.0_pr - peakchange) * DERF(zdiff/icerfdelta)
              END DO
           ELSE
              DO i=1,nlocal
                 zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))) 
                 u(i,nspc(1)) = 1.0_pr/2.0_pr +  (1.0_pr/2.0_pr - peakchange) * DTANH(zdiff/ictanhdelta)
              END DO
           END IF
        END IF

        u(:,neng)=u(:,nspc(1)) !storing X as energy        
        u(:,neng)=(u(:,neng)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !undo-ing the peakchange, to be used for discountinuous field solutions.
        u(:,nspc(1))=MW_in(1)*u(:,nspc(1))/(MW_in(1)*u(:,nspc(1))+MW_in(2)*(1.0_pr-u(:,nspc(1))))   !Y from X 
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Setting up X and Y^^^^^^^^^^^^^^^^^^^^^^^^^^^

    IF ((bigiter .le. twoorthree) .OR. pertzero) THEN
     !___________________________eta(x')___________________________
        etastuff(:,:,:)=0.0_pr
        IF (etaofx) THEN
           DO j=1,Nspec
              lamda(:,j)=pureg(j)/2.0_pr/Fr**2/Tconst/pureR(j)    
              tempuse = 1.0_pr + nold**2/lammag**2/puregamma(j)/Tconst/pureR(j) + &
                        (puregamma(j)-1.0_pr)/puregamma(j)/pureR(j)/Tconst*(pureg(j)/Fr**2/nold)**2 + &
                        (pureg(j)/2.0_pr/Fr**2/lammag/Tconst/pureR(j))**2
              lamda(1,j)=lamda(1,j)+lammag*SQRT(tempuse) 
              lamda(2,j)=lamda(2,j)-lammag*SQRT(tempuse) 
           END DO
           myF(1) = DEXP(-lamda(1,1)*xyzlimits(2,1)) - DEXP(-lamda(2,1)*xyzlimits(2,1))
           myF(2) = DEXP(-lamda(1,2)*xyzlimits(1,1)) - DEXP(-lamda(2,2)*xyzlimits(1,1))

           DO ll=1,Nspec
              etastuff(:,1,ll)=x(:,1)  !x0 initialized to x'
              DO i=1,nlocal
                 iterdiff=10.0_pr
                 oldx0=etastuff(i,1,ll)
                 curtau=0.1_pr
                 myiter=1
                 !THE FOLLOWING LIMITS HOLD FOR BOTH FINITE AND INFINITE DOMAINS
                 IF ((ll .eq. 1) .AND. (DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))>0.0_pr)) THEN
                  IF (x(i,1)<-(1.0_pr+LOG(-lamda(MOD(11,2)+1,ll)*2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))))/lamda(MOD(ll,2)+1,ll)) THEN
                     iterdiff=0.0_pr
                     etastuff(i,1,ll)=x(i,1)-2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))
                  END IF
                 END IF
                 IF ((ll .eq. 1) .AND. (u(i,neng)<1.0e-12_pr)) THEN
                    iterdiff=0.0_pr
                    etastuff(i,1,ll)=x(i,1)-2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))
                 END IF
                 IF ((ll .eq. 2) .AND. (DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))<0.0_pr)) THEN
                  IF (x(i,1)>-(1.0_pr+LOG(-lamda(MOD(ll,2)+1,ll)*2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))))/lamda(MOD(ll,2)+1,ll)) THEN
                     iterdiff=0.0_pr
                     etastuff(i,1,ll)=x(i,1)-2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))
                  END IF
                 END IF
                 IF ((ll .eq. 2) .AND. (u(i,neng)>1.0_pr-1.0e-12_pr)) THEN
                    iterdiff=0.0_pr
                    etastuff(i,1,ll)=x(i,1)-2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))
                 END IF
                 DO WHILE (iterdiff>newtontol)
                    curx0=oldx0
                    IF (BCver<0) THEN
                       cureta =                       DEXP(lamda(MOD(ll,2)+1,ll)*curx0)
                    ELSE
                       cureta = (            DEXP( lamda(1,ll)*(curx0 - xyzlimits(MOD(ll,2)+1,1))) -             DEXP( lamda(2,ll)*(curx0 - xyzlimits(MOD(ll,2)+1,1)))) / myF(ll)
                    END IF
                    cureta=cureta*2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))
                    fofn = curx0-x(i,1)+cureta

                    IF (BCver<0) THEN
                       cureta = lamda(MOD(ll,2)+1,ll)*DEXP(lamda(MOD(ll,2)+1,ll)*curx0)
                    ELSE
                       cureta = (lamda(1,ll)*DEXP( lamda(1,ll)*(curx0 - xyzlimits(MOD(ll,2)+1,1))) - lamda(2,ll)*DEXP( lamda(2,ll)*(curx0 - xyzlimits(MOD(ll,2)+1,1)))) / myF(ll)
                    END IF
                    cureta=cureta*2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))
                    delfofn = 1.0_pr + cureta

                    deln=-fofn/delfofn  
                    IF (myiter.ne.1) curtau = curtau*delnold/(delnold-deln)
                    delnold=deln
                    oldx0=deln*curtau+oldx0
                    IF (myiter.eq.1) initdiff=ABS(deln)
                    iterdiff=ABS(deln)/initdiff
                    IF (ABS(deln)<1.0e-14_pr) iterdiff=0.0_pr
                    myiter=myiter+1
                 END DO
                 etastuff(i,1,ll)=oldx0
              END DO    
           END DO
           CALL smoothpert(etastuff(:,1,1),etastuff(:,1,2),u(:,nden),u(:,neng),nlocal,methdiff,IDdiff)

           DO ll=1,Nspec
              IF (BCver<0) THEN
                 etastuff(:,2,ll) = lamda(MOD(ll,2)+1,ll)*DEXP(lamda(MOD(ll,2)+1,ll)*etastuff(:,1,ll))
              ELSE
                 etastuff(:,2,ll) = (lamda(1,ll)*DEXP(lamda(1,ll)*(etastuff(:,1,ll)-xyzlimits(MOD(ll,2)+1,1)))-lamda(2,ll)*DEXP(lamda(2,ll)*(etastuff(:,1,ll)-xyzlimits(MOD(ll,2)+1,1)))) / myF(ll)
              END IF
              DO i=1,nlocal
                 etastuff(i,2,ll)=etastuff(i,2,ll)*2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))
              END DO
           END DO

           etastuff(:,1,2)=u(:,nden) !x0(x')
           etastuff(:,1,1)=x(:,1)-etastuff(:,1,2) !eta(x')
           CALL smoothpert(etastuff(:,2,1),etastuff(:,2,2),u(:,nden),u(:,neng),nlocal,methdiff,IDdiff)
           etastuff(:,2,2) = u(:,nden) !deta(x')/dx0
           etastuff(:,2,1) = 1.0_pr + etastuff(:,2,2) !dx'/dx0
        ELSE
           etastuff(:,1,2) = x(:,1) !x0=x'
           etastuff(:,1,1) = 0.0_pr !eta(x')
           etastuff(:,2,2) = 0.0_pr !deta(x')/dx0
           etastuff(:,2,1) = 1.0_pr !dx'/dx0
        END IF
!open(unit=20,file='temp1.dat')
!do i=1,nlocal
!write(20,*) x(i,1), x(i,2), etastuff(i,1,1)
!end do
!!call system('gnuplot -persist plot_temp.run')
!close(unit=20)!,status='delete')
!open(unit=30,file='temp2.dat')
!do i=1,nlocal
!write(30,*) x(i,1), x(i,2), etastuff(i,1,2)
!end do
!!call system('gnuplot -persist plot_temp.run')
!close(unit=30)!,status='delete')
!open(unit=40,file='temp3.dat')
!do i=1,nlocal
!write(40,*) x(i,1), x(i,2), etastuff(i,2,1)
!end do
!!call system('gnuplot -persist plot_temp.run')
!close(unit=40)!,status='delete')
!open(unit=50,file='temp4.dat')
!do i=1,nlocal
!write(50,*) x(i,1), x(i,2), etastuff(i,2,2)
!end do
!!call system('gnuplot -persist plot_temp.run')
!close(unit=50)!,status='delete')
!PAUSE
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^eta(x')^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________Perts for keeping separate___________________________
        IF ((bigiter == 1 .OR. (bigiter == 2 .AND. perturbIC .AND. NOT(pertintIC))) .AND. keepICpertsSep) THEN
           DO j=1,Nspec
              lamda(:,j)=pureg(j)/2.0_pr/Fr**2/Tconst/pureR(j)    
              tempuse = 1.0_pr + nold**2/lammag**2/puregamma(j)/Tconst/pureR(j) + &
                        (puregamma(j)-1.0_pr)/puregamma(j)/pureR(j)/Tconst*(pureg(j)/Fr**2/nold)**2 + &
                        (pureg(j)/2.0_pr/Fr**2/lammag/Tconst/pureR(j))**2
              lamda(1,j)=lamda(1,j)+lammag*SQRT(tempuse) 
              lamda(2,j)=lamda(2,j)-lammag*SQRT(tempuse) 
           END DO
   
           myF(1) = DEXP(-lamda(1,1)*xyzlimits(2,1)) - DEXP(-lamda(2,1)*xyzlimits(2,1))
           myF(2) = DEXP(-lamda(1,2)*xyzlimits(1,1)) - DEXP(-lamda(2,2)*xyzlimits(1,1))

           IF (ALLOCATED(holdontome)) DEALLOCATE(holdontome)
           IF (NOT(pertvelIC)) THEN
              ALLOCATE(holdontome(nlocal,2,Nspec))
           ELSE
              ALLOCATE(holdontome(nlocal,dim,Nspec))
           END IF
           DO j=1,Nspec
              DO i=1,nlocal
                 !zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))
                 u(i,nprs)=DEXP(-pureg(j)/Fr**2/pureR(j)/Tconst*x(i,1))
              END DO
              u(:,nden) = u(:,nprs)/pureR(j)/Tconst !rho0=p0/(R*T)
              IF (BCver<0) THEN
                 DO i=1,nlocal
                    zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))) 
                    u(i,nvel(1)) = DEXP(lamda(MOD(j,2)+1,j)*zdiff) !u^_1
                 END DO
              ELSE
                 DO i=1,nlocal
                    zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))) 
                    u(i,nvel(1)) = (DEXP(lamda(1,j)*(zdiff - xyzlimits(MOD(j,2)+1,1))) - DEXP(lamda(2,j)*(zdiff - xyzlimits(MOD(j,2)+1,1))))/myF(j)  !u^_1
                 END DO
              END IF
              DO i=1,nlocal
                 IF ((u(i,neng) < 1.0e-12_pr) .AND. (j .eq. 1)) u(i,nvel(1))= 1.0e-10_pr
                 IF ((u(i,neng) > 1.0_pr-1.0e-12_pr) .AND. (j .eq. 2)) u(i,nvel(1))= 1.0e-10_pr
              END DO

              CALL c_diff_fast(u(:,nvel(1)), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
              u(:,nvel(2))=du(1,:,1)  !du'(x)/dx
              CALL c_diff_fast(u(:,nden), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)  !drho0/dx
              DO i=1,nlocal
                 mygr=0.0_pr
                 myR=0.0_pr
                 mycp=0.0_pr
                 DO jj=1,Nspec-1
                    mygr=mygr+gr_in(jj)*u(i,nspc(jj))
                    mycp=mycp+cp_in(jj)*u(i,nspc(jj))
                    myR =myR +u(i,nspc(jj))/MW_in(jj)
                 END DO
                 mygr=mygr+gr_in(Nspec)*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
                 mycp=mycp+cp_in(Nspec)*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
                 myR =myR +(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))))/MW_in(Nspec) 
                 mygamm=mycp/(mycp-myR)
  
                 !d2u(1,i,1)=nold*u(i,nden)/(nold**2*u(i,nden)/u(i,nprs)/mygamm+lammag**2)*((u(i,nvel(1))-1.0_pr)*mygr*u(i,nden)/u(i,nprs)/mygamm/Fr**2-u(i,nvel(2))-lammag**2/nold**2*mygr/Fr**2)  !p'
                 d2u(1,i,1)=nold*u(i,nden)/(nold**2*u(i,nden)/u(i,nprs)/mygamm+lammag**2)*(u(i,nvel(1))*mygr*u(i,nden)/u(i,nprs)/mygamm/Fr**2-u(i,nvel(2)))  !p'
                 !d2u(1,i,2)= -lammag**2/nold**2*d2u(1,i,1) - u(i,nden)/nold*u(i,nvel(2)) - u(i,nvel(1))/nold*du(1,i,1)  !rho'
                 !d2u(1,i,2)= -lammag**2/nold**2*(d2u(1,i,1)+u(i,nden)*mygr/Fr**2/nold) - u(i,nden)/nold*u(i,nvel(2)) - (u(i,nvel(1))-1.0_pr)/nold*du(1,i,1)   !rho' for interface shift
                 d2u(1,i,2)= -lammag**2/nold**2*d2u(1,i,1) - u(i,nden)/nold*u(i,nvel(2)) - u(i,nvel(1))/nold*du(1,i,1)   !rho' for interface shift
              END DO
  
              IF (NOT(pertvelIC)) THEN
                 holdontome(:,1,j)=d2u(1,:,1)  !p'
                 minzdiff=Lxyz(1)*2.0_pr
                 minzloc=1
                 DO i=1,nlocal
                    xdiff=SQRT(SUM(x(i,2:dim)**2))
                    zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
                    zdiff=SQRT(zdiff**2+xdiff*2)
                    IF (zdiff < minzdiff) THEN 
                       minzloc=i
                       minzdiff=ABS(zdiff)
                    END IF   
                 END DO
                 pshift = holdontome(minzloc,1,j)
                 CALL valminzdiff(minzdiff,pshift)
                 philo(j) = pshift 
                 
                 holdontome(:,2,j)=d2u(1,:,2)  !rho'
              ELSE
                 holdontome(:,1,j)=u(:,nvel(1))
                 DO i=1,nlocal
                    mygr=0.0_pr
                    DO jj=1,Nspec-1
                       mygr=mygr+gr_in(jj)*u(i,nspc(jj))
                    END DO
                    mygr=mygr+gr_in(Nspec)*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
                    DO jj=2,dim
                       holdontome(i,jj,j)=lams(jj-1)/nold/u(i,nden)*(d2u(1,i,1)+u(i,nden)*mygr/Fr**2/nold*u(i,nvel(1)))  !v' & w'  ... -i applied with y,z dependence
                    END DO     
                 END DO        
              END IF
           END DO
           IF (NOT(pertvelIC)) THEN
              IF (.FALSE.) THEN
               DO j=1,Nspec
                 CALL c_diff_fast(holdontome(:,1,j), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1) !dp/dx_1
                 minzdiff=Lxyz(1)*2.0_pr
                 minzloc=1
                 DO i=1,nlocal
                    xdiff=SQRT(SUM(x(i,2:dim)**2))
                    zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
                    zdiff=SQRT(zdiff**2+xdiff*2)
                    IF (zdiff < minzdiff) THEN 
                       minzloc=i
                       minzdiff=ABS(zdiff)
                    END IF   
                 END DO
                 pshift = du(1,minzloc,1)
                 CALL valminzdiff(minzdiff,pshift)
                 dphilo(j) = pshift 
               END DO
               pdelx=(philo(1)-philo(2))/pBeta/MAXVAL(ABS(dphilo))
               j_del = j_lev
               ppts = CEILING(pdelx*REAL(mxyz(1)*2**(j_del-1),pr)/Lxyz(1)) + 1  !p-1 is number of intervals
               actdellen = REAL(ppts-1,pr)*Lxyz(1)/REAL(mxyz(1)*2**(j_del-1),pr)
               PRINT *, 'p pts=', ppts
               PRINT *, 'p delx=', pdelx
               PRINT *, 'p actual dellen=', actdellen
               PRINT *, 'p j_lev=', j_lev
               PRINT *, 'p j_del=', j_del
               CALL deltapts(j_del,tempdel,1,ppts)
               picerfdelta=tempdel
               CALL deltapts(j_del,tempdel,0,ppts)
               pictanhdelta=tempdel

                 CALL smoothpresspert(holdontome(:,1,1),holdontome(:,1,2),u(:,nvel(2)),u(:,neng),nlocal,methdiff,IDdiff)  !p'
                 CALL      smoothpert(holdontome(:,2,1),holdontome(:,2,2),u(:,nvel(1)),u(:,neng),nlocal,methdiff,IDdiff)  !rho'
              ELSEIF (.FALSE.) THEN
                 CALL smoothpert(holdontome(:,1,1),holdontome(:,1,2),u(:,nvel(2)),u(:,neng),nlocal,methdiff,IDdiff)  !p'
                 CALL c_diff_fast(holdontome(:,1,1), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1) 
                 holdontome(:,1,1)=du(1,:,1)
                 CALL c_diff_fast(holdontome(:,1,2), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)  
                 holdontome(:,1,2)=du(1,:,1)
                 holdontome(:,2,:)=-holdontome(:,1,:)-holdontome(:,2,:)/Fr**2
                 CALL smoothpert(holdontome(:,2,1),holdontome(:,2,2),u(:,nvel(1)),u(:,neng),nlocal,methdiff,IDdiff)  !buoy'
                 CALL c_diff_fast(u(:,nvel(2)), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1) 
                 u(:,nvel(1)) = -Fr**2*(u(:,nvel(1))+du(1,:,1))  !rho'
              ELSEIF (.FALSE.) THEN
                 CALL c_diff_fast(holdontome(:,1,1), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1) !dp/dx_1
                 holdontome(:,1,1)=du(1,:,1)
                 CALL c_diff_fast(holdontome(:,1,2), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1) !dp/dx_2
                 holdontome(:,1,2)=du(1,:,1)
                 DO i=1,nlocal
                    mygr=0.0_pr
                    DO jj=1,Nspec-1
                       mygr=mygr+gr_in(jj)*u(i,nspc(jj))
                    END DO
                    mygr=mygr+gr_in(Nspec)*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
                    holdontome(i,2,:)=holdontome(i,1,:)+holdontome(i,2,:)*mygr/Fr**2  !-dp/dx_m-rho_m *g 
                 END DO
                 CALL smoothpert(holdontome(:,2,1),holdontome(:,2,2),u(:,nvel(1)),u(:,neng),nlocal,methdiff,IDdiff)  !buoy'
                 IF (Linsdup > 1) THEN
                    CALL c_diff_fast(u(:,nvel(1)), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1) 
                    u(:,nvel(1))=du(1,:,1)
                 END IF
                 Ptemp = Ptop
                 Ptop=0.0_pr
                 Pbot=0.0_pr
                 ALLOCATE(myYtmp(nlocal,Nspec-1))
                 DO i=1,Nspec-1
                    myYtmp(:,i)=u(:,nspc(i))
                 END DO
                 zord=0
                 CALL my_hydropress(u(:,nvel(2)),u(:,nvel(1)),nlocal) ! p'
                 DEALLOCATE(myYtmp)
                 Ptop = Ptemp
                 DO i=1,nlocal
                    myR=0.0_pr
                    DO jj=1,Nspec-1
                       myR =myR +u(i,nspc(jj))/MW_in(jj)
                    END DO
                    myR =myR +(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))))/MW_in(Nspec) 
                    u(i,nvel(1)) = u(i,nvel(2))/myR/Tconst  !rho'
                 END DO
              ELSE
                 CALL smoothpert(holdontome(:,1,1),holdontome(:,1,2),u(:,nvel(2)),u(:,neng),nlocal,methdiff,IDdiff)  !p'
                 CALL smoothpert(holdontome(:,2,1),holdontome(:,2,2),u(:,nvel(1)),u(:,neng),nlocal,methdiff,IDdiff)  !rho'
              END IF
           ELSE
              CALL smoothpert(holdontome(:,1,1),holdontome(:,1,2),u(:,nvel(1)),u(:,neng),nlocal,methdiff,IDdiff)  !u'
              DO jj=2,dim
                 CALL smoothpert(holdontome(:,jj,1),holdontome(:,jj,2),u(:,nvel(jj)),u(:,neng),nlocal,methdiff,IDdiff)  !v', w'
              END DO
           END IF
           IF (ALLOCATED(holdontome)) DEALLOCATE(holdontome)
        END IF
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Perts for keeping seperate^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________Setting up R___________________________
        IF ((bigiter .lt. 3) .OR. pflat .OR. pertvol .OR. pertzero)   THEN
           u(:,nden) = 0.0_pr
           DO i=1,Nspec-1
              u(:,nden) = u(:,nden) + u(:,nspc(i))/MW_in(i)
           END DO
           u(:,nden) = u(:,nden) + (1.0_pr-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2))/MW_in(Nspec)  !R
        END IF
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Setting up R^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________Setting up pressure___________________________
       IF ((bigiter .lt. 3) .OR. pertvol .OR. pertzero)  THEN
        IF (puseX) THEN
           DO i=1,nlocal
              zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
              IF (pertzero) zdiff=x(i,1)
              u(i,nprs)=u(i,neng)*DEXP(-pureg(1)/Fr**2/pureR(1)/Tconst*zdiff)+(1.0_pr-u(i,neng))*DEXP(-pureg(2)/Fr**2/pureR(2)/Tconst*zdiff)
           END DO
        ElSE IF (puseY) THEN
           DO i=1,nlocal
              zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
              IF (pertzero) zdiff=x(i,1)
              u(i,nprs)=u(i,nspc(1))*DEXP(-gr_in(1)/Fr**2*MW_in(1)/Tconst*zdiff)+(1.0_pr-u(i,nspc(1)))*DEXP(-gr_in(2)/Fr**2*MW_in(2)/Tconst*zdiff)
           END DO
        ELSE IF (stepic) THEN
           DO i=1,nlocal
              zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
              IF (zdiff .gt. 1.0e-12_pr) THEN
                 IF (pertzero) zdiff=x(i,1)
                 u(i,nprs)=DEXP(-pureg(1)/Fr**2/pureR(1)/Tconst*zdiff)
              ELSEIF (zdiff .lt. -1.0e-12_pr) THEN
                 IF (pertzero) zdiff=x(i,1)
                 u(i,nprs)=DEXP(-pureg(2)/Fr**2/pureR(2)/Tconst*zdiff)
              ELSE
                 IF (pertzero) zdiff=x(i,1)
                 u(i,nprs)=0.5_pr*(DEXP(-pureg(1)/Fr**2/pureR(1)/Tconst*zdiff)+DEXP(-pureg(2)/Fr**2/pureR(2)/Tconst*zdiff))
              END IF
           END DO
        ELSE IF (doicdiff) THEN
           DO i=1,nlocal
              zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
              IF (zdiff .gt. 1.0e-12_pr) THEN
                 IF (pertzero) zdiff=x(i,1)
                 u(i,nprs)=DEXP(-pureg(1)/Fr**2/pureR(1)/Tconst*zdiff)
              ELSEIF (zdiff .lt. -1.0e-12_pr) THEN
                 IF (pertzero) zdiff=x(i,1)
                 u(i,nprs)=DEXP(-pureg(2)/Fr**2/pureR(2)/Tconst*zdiff)
              ELSE
                 IF (pertzero) zdiff=x(i,1)
                 u(i,nprs)=0.5_pr*(DEXP(-pureg(1)/Fr**2/pureR(1)/Tconst*zdiff)+DEXP(-pureg(2)/Fr**2/pureR(2)/Tconst*zdiff))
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
              zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
              IF (pertzero) zdiff=x(i,1)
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
              CALL parallel_global_sum (REALMINVAL=Ptop)
              Ptop=Ptop*DEXP( pureg1/pureR1/Tconst/Fr**2 * 2.0*Amp/nold )
              u(:,nprs)=DLOG(u(:,nprs))
              IF (ALLOCATED(myYtmp)) DEALLOCATE(myYtmp)
              ALLOCATE(myYtmp(nlocal,Nspec-1))
              DO i=1,Nspec-1
                 myYtmp(:,i)=u(:,nspc(i))
              END DO
              d2u(1,:,1) = 0.0_pr
              zord=1
              CALL my_hydropressln(u(:,nprs),d2u(1,:,1),nlocal) ! ln(pressure)
              DEALLOCATE(myYtmp)
              minzdiff=Lxyz(1)
              minzloc=1
              DO i=1,nlocal
                 zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
                 IF (ABS(zdiff) < minzdiff) THEN 
                    minzloc=i
                    minzdiff=ABS(zdiff)
                 END IF   
              END DO
              IF (shiftp) THEN
                 pshift=-u(minzloc,nprs)  

                 PRINT *, 'SHIFTING LN[PRESSURE] AFTER LINSOLVE'
                 PRINT *, 'rank', par_rank, 'MINZDIFF=', minzdiff, ' MINZLOC=', minzloc
                 PRINT *, 'rank', par_rank, 'ln(p(minzloc))=', u(minzloc,nprs), ' lnpshift=', pshift

                 CALL valminzdiff(minzdiff,pshift)

                 PRINT *, 'SHIFTING LN[PRESSURE] AFTER LINSOLVE'
                 PRINT *, 'rank', par_rank,'MINZDIFF=', minzdiff, ' MINZLOC=', minzloc
                 PRINT *, 'rank', par_rank,'ln(p(minzloc))=', u(minzloc,nprs), ' lnpshift=', pshift
                 PRINT *, 'lnPtop=', Ptop
                 u(:,nprs)=u(:,nprs)+pshift
                 PRINT *, 'AFTER SHIFTING LN[PRESSURE]'
                 PRINT *, 'new ln(p(minzloc))', u(minzloc,nprs)
              END IF    
              u(:,nprs)=DEXP(u(:,nprs))
              Ptop=MINVAL(u(:,nprs))
              CALL parallel_global_sum (REALMINVAL=Ptop)
              Ptop=Ptop*DEXP( pureg1/pureR1/Tconst/Fr**2 * 2.0*Amp/nold )
           END IF
           IF (NOT(hydroln)) THEN
            IF (NOT(sepP)) THEN
              Ptop=MINVAL(u(:,nprs)) 
              CALL parallel_global_sum (REALMINVAL=Ptop)
              Ptop=Ptop*DEXP( pureg1/pureR1/Tconst/Fr**2 * 2.0*Amp/nold )
              IF (ALLOCATED(myYtmp)) DEALLOCATE(myYtmp)
              ALLOCATE(myYtmp(nlocal,Nspec-1))
              DO i=1,Nspec-1
                 myYtmp(:,i)=u(:,nspc(i))
              END DO
              d2u(1,:,1) = 0.0_pr
              zord=1
              CALL my_hydropress(u(:,nprs),d2u(1,:,1),nlocal) ! pressure
              DEALLOCATE(myYtmp)
              minzdiff=Lxyz(1)
              minzloc=1
              DO i=1,nlocal
                 zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
                 IF (ABS(zdiff) < minzdiff) THEN 
                    minzloc=i
                    minzdiff=ABS(zdiff)
                 END IF   
              END DO
              IF (shiftp) THEN
                 pshift=u(minzloc,nprs) 

                 CALL valminzdiff(minzdiff,pshift)

                 PRINT *, 'SHIFTING PRESSURE AFTER LINSOLVE'
                 PRINT *, 'MINZDIFF=', minzdiff, ' MINZLOC=', minzloc
                 PRINT *, 'p(minzloc)=', u(minzloc,nprs), ' pshift=', pshift
                 PRINT *, 'Ptop=', Ptop
                 u(:,nprs)=u(:,nprs)/pshift
                 PRINT *, 'AFTER SHIFTING PRESSURE'
                 PRINT *, 'new p(minzloc)', u(minzloc,nprs)    
              END IF
              Ptop=MINVAL(u(:,nprs)) 
              CALL parallel_global_sum (REALMINVAL=Ptop)
              Ptop=Ptop*DEXP( pureg1/pureR1/Tconst/Fr**2 * 2.0*Amp/nold )
            ELSE
             DO bigi=1,2 
               DO i=1,nlocal
                  zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
                  u(i,nprs)=DEXP(-pureg(bigi)/Fr**2/pureR(bigi)/Tconst*zdiff)
               END DO
               Ptop=MINVAL(u(:,nprs)) 
               CALL parallel_global_sum (REALMINVAL=Ptop)
               Ptop=Ptop*DEXP( pureg(bigi)/pureR(bigi)/Tconst/Fr**2 * 2.0*Amp/nold )
               IF (ALLOCATED(myYtmp)) DEALLOCATE(myYtmp)
               ALLOCATE(myYtmp(nlocal,Nspec-1))
               myYtmp(:,1)=pureY(bigi)
               d2u(1,:,1) = 0.0_pr
               zord=1
               CALL my_hydropress(u(:,nprs),d2u(1,:,1),nlocal) ! pressure
               DEALLOCATE(myYtmp)
               minzdiff=Lxyz(1)
               minzloc=1
               DO i=1,nlocal
                  zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))  !use perturbed interface for pressure
                  IF (ABS(zdiff) < minzdiff) THEN 
                     minzloc=i
                     minzdiff=ABS(zdiff)
                  END IF   
               END DO
               IF (shiftp) THEN
                  pshift=u(minzloc,nprs) 
                  CALL valminzdiff(minzdiff,pshift)
                  PRINT *, 'SHIFTING PRESSURE AFTER LINSOLVE'
                  PRINT *, 'MINZDIFF=', minzdiff, ' MINZLOC=', minzloc
                  PRINT *, 'p(minzloc)=', u(minzloc,nprs), ' pshift=', pshift
                  PRINT *, 'Ptop=', Ptop
                  u(:,nprs)=u(:,nprs)/pshift
                  PRINT *, 'AFTER SHIFTING PRESSURE'
                  PRINT *, 'new p(minzloc)', u(minzloc,nprs)    
               END IF
               Ptop=MINVAL(u(:,nprs)) 
               CALL parallel_global_sum (REALMINVAL=Ptop)
               Ptop=Ptop*DEXP( pureg(bigi)/pureR(bigi)/Tconst/Fr**2 * 2.0*Amp/nold )
               du(1,:,bigi) = u(:,nprs) 
             END DO
             CALL smoothpert(du(1,:,1),du(1,:,2),u(:,nprs),u(:,neng),nlocal,methdiff,IDdiff)  
             Ptop=MINVAL(u(:,nprs)) 
             CALL parallel_global_sum (REALMINVAL=Ptop)
             Ptop=Ptop*DEXP( pureg1/pureR1/Tconst/Fr**2 * 2.0*Amp/nold )
            END IF
           END IF
        END IF
       END IF
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Setting up pressure^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________Setting up density___________________________
       IF ((bigiter .lt. 3) .OR. pflat .OR. pertvol .OR. pertzero)   THEN
          u(:,nden) = u(:,nprs)/u(:,nden)/Tconst !rho0=p0/(R*T)
       END IF
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Setting up density^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________Checking gradient of pressure___________________________
      IF (checkgradp) THEN
       !CHECKING THAT dp/dz=-rho*g
       IF (ALLOCATED(pchecker)) DEALLOCATE(pchecker)
       ALLOCATE(pchecker(nlocal))
       CALL c_diff_fast(DLOG(u(:,nprs)), du(1,:,:), d2u(1,:,:), j_lev, nlocal, 2*methpd+1, 10, 1, 1, 1) ! dp/dz

       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( face(1) == 0 ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
             IF(nloc > 0 ) THEN
                pchecker(:)=0.0_pr
                DO i=1,nloc 
                   mygr=0.0_pr
                   DO j=1,Nspec-1
                      mygr=mygr+gr_in(j)/MW_in(j)*u(iloc(i),nspc(j))
                   END DO
                   mygr=mygr+gr_in(Nspec)/MW_in(Nspec)*(1.0_pr-SUM(u(iloc(i),nspc(1):nspc(Nspec-1)))) 
                   pchecker(iloc(i))=du(1,iloc(i),1)+mygr/Fr**2/Tconst
                END DO
                PRINT *, 'MAXDIFF[dln(p)/dz + g/Fr^2/R/T0]=',MAXVAL(ABS(pchecker(:)))
                PRINT *, 'MAXLOCA[dln(p)/dz + g/Fr^2/R/T0]=',MAXLOC(ABS(pchecker(:)))
                PRINT *, 'MAXLOCX[dln(p)/dz + g/Fr^2/R/T0]=',x(MAXLOC(ABS(pchecker(:))),1)
                PRINT *, 'MAXLOCY[dln(p)/dz + g/Fr^2/R/T0]=',x(MAXLOC(ABS(pchecker(:))),2)
                PRINT *, ' '
 
                pchecker(:)=0.0_pr
                DO i=1,nloc
                   pchecker(iloc(i))=du(1,iloc(i),1)
                END DO
                PRINT *, 'MAXDIFF[dln(p)/dz]=',MAXVAL(ABS(pchecker(:)))
                PRINT *, 'MAXLOCA[dln(p)/dz]=',MAXLOC(ABS(pchecker(:)))
                PRINT *, 'MAXLOCX[dln(p)/dz]=',x(MAXLOC(ABS(pchecker(:))),1)
                PRINT *, 'MAXLOCY[dln(p)/dz]=',x(MAXLOC(ABS(pchecker(:))),2)
                PRINT *, ' '
             END IF
          END IF
       END DO

       CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, 2*methpd+1, 10, 1, 1, 1) ! dp/dz

       i_p_face(0) = 1
       DO i=1,dim
          i_p_face(i) = i_p_face(i-1)*3
       END DO
       DO face_type = 0, 3**dim - 1
          face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
          IF( face(1) == 0 ) THEN ! goes only through boundary points
             CALL get_all_indices_by_face (face_type, j_lev, nloc, iloc)
             IF(nloc > 0 ) THEN
                pchecker(:)=0.0_pr
                DO i=1,nloc
                   mygr=0.0_pr
                   DO j=1,Nspec-1
                      mygr=mygr+gr_in(j)/MW_in(j)*u(iloc(i),nspc(j))
                   END DO
                   mygr=mygr+gr_in(Nspec)/MW_in(Nspec)*(1.0_pr-SUM(u(iloc(i),nspc(1):nspc(Nspec-1)))) 
                   pchecker(iloc(i))=du(1,iloc(i),1)/u(iloc(i),nprs)+mygr/Fr**2/Tconst
                END DO
                PRINT *, 'MAXDIFF[1/p*dp/dz + g/Fr^2/R/T0]=',MAXVAL(ABS(pchecker(:)))
                PRINT *, 'MAXLOCA[1/p*dp/dz + g/Fr^2/R/T0]=',MAXLOC(ABS(pchecker(:)))
                PRINT *, 'MAXLOCX[1/p*dp/dz + g/Fr^2/R/T0]=',x(MAXLOC(ABS(pchecker(:))),1)
                PRINT *, 'MAXLOCY[1/p*dp/dz + g/Fr^2/R/T0]=',x(MAXLOC(ABS(pchecker(:))),2)
                PRINT *, ' '

                pchecker(:)=0.0_pr
                DO i=1,nloc
                   pchecker(iloc(i))=du(1,iloc(i),1)
                END DO
                PRINT *, 'MAXDIFF[dp/dz]=',MAXVAL(ABS(pchecker(:)))
                PRINT *, 'MAXLOCA[dp/dz]=',MAXLOC(ABS(pchecker(:)))
                PRINT *, 'MAXLOCX[dp/dz]=',x(MAXLOC(ABS(pchecker(:))),1)
                PRINT *, 'MAXLOCY[dp/dz]=',x(MAXLOC(ABS(pchecker(:))),2)
                PRINT *, ' '

                pchecker(:)=0.0_pr
                DO i=1,nloc
                   mygr=0.0_pr
                   DO j=1,Nspec-1
                      mygr=mygr+gr_in(j)*u(iloc(i),nspc(j))
                   END DO
                   mygr=mygr+gr_in(Nspec)*(1.0_pr-SUM(u(iloc(i),nspc(1):nspc(Nspec-1)))) 
                   pchecker(iloc(i))=du(1,iloc(i),1)+mygr/Fr**2*u(iloc(i),nden)
                END DO
                PRINT *, 'MAXDIFF[dp/dz + rho*g/Fr^2]=',MAXVAL(ABS(pchecker(:)))
                PRINT *, 'MAXLOCA[dp/dz + rho*g/Fr^2]=',MAXLOC(ABS(pchecker(:)))
                PRINT *, 'MAXLOCX[dp/dz + rho*g/Fr^2]=',x(MAXLOC(ABS(pchecker(:))),1)
                PRINT *, 'MAXLOCY[dp/dz + rho*g/Fr^2]=',x(MAXLOC(ABS(pchecker(:))),2)
                PRINT *, ' '
             END IF
          END IF
       END DO
       IF (ALLOCATED(pchecker)) DEALLOCATE(pchecker)
      END IF
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Checking gradient of pressure^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________Zero Order Quantities___________________________
       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       !!!DO THINGS HERE WITH FLAT INTERFACE SOLUTIONS!!!
       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       IF (bigiter == 2) THEN
          IF (modwallvals) THEN
             buffsize=(xyzlimits(2,1)-xyzlimits(1,1))*buffDomFrac/2.0
             botbnd=xyzlimits(1,1)+buffsize
             topbnd=xyzlimits(2,1)-buffsize

             minzdiff=Lxyz(1)
             minzloc=1
             DO i=1,nlocal
                zdiff = x(i,1) - topbnd
                IF (ABS(zdiff) < minzdiff) THEN 
                   minzloc=i
                   minzdiff=ABS(zdiff)
                END IF   
             END DO
             pshift = x(minzloc,1)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(dim+Nspec+3,2) = pshift 
             pshift = u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(nden,2) = pshift 

             minzdiff=Lxyz(1)
             minzloc=1
             DO i=1,nlocal
                zdiff = x(i,1) - botbnd
                IF (ABS(zdiff) < minzdiff) THEN 
                   minzloc=i
                   minzdiff=ABS(zdiff)
                END IF   
             END DO
             pshift = x(minzloc,1)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(dim+Nspec+3,1) = pshift 
             pshift = u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(nden,1) = pshift 
             DO i=1,nlocal
                IF (x(i,1)<botbnd) THEN
                   u(i,nden) = bndvals(nden,1)*EXP(-pureg(2)/Fr**2/pureR(2)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,1)))
                   u(i,nprs) = u(i,nden)*pureR(2)*Tconst
                ELSE IF (x(i,1)>topbnd) THEN
                   u(i,nden) = bndvals(nden,2)*EXP(-pureg(1)/Fr**2/pureR(1)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,2)))
                   u(i,nprs) = u(i,nden)*pureR(1)*Tconst
                END IF
             END DO
          END IF

          CALL c_diff_fast(u(:,nden), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
          minzdiff=Lxyz(1)
          minzloc=1
          DO i=1,nlocal
             zdiff = x(i,1) - xyzlimits(2,1)
             IF (ABS(zdiff) < minzdiff) THEN 
                minzloc=i
                minzdiff=ABS(zdiff)
             END IF   
          END DO
          DO i=1,Nspec-1
             pshift=u(minzloc,nspc(i))
             CALL valminzdiff(minzdiff,pshift)
             Y0top(i) = pshift 
          END DO
          Y0top(Nspec)=1.0_pr-SUM(Y0top(1:Nspec-1))

          pshift = u(minzloc,nden)
          CALL valminzdiff(minzdiff,pshift)
          rho0top = pshift 

          pshift=du(1,minzloc,1)
          CALL valminzdiff(minzdiff,pshift)
          drho0top=pshift
          
          rhoYtopBC(1:Nspec-1) = Y0top(1:Nspec-1)*drho0top
          rhoYtop(1:Nspec-1) = Y0top(1:Nspec-1)*rho0top
          rhoetopBC = Tconst*SUM((cp_in(:) - 1.0_pr/MW_in(:))*Y0top(:))*drho0top
          e0top = Tconst*SUM((cp_in(:) - 1.0_pr/MW_in(:))*Y0top(:))
          rhoetop = e0top*rho0top

          PRINT *, 'Top location:', x(minzloc,:)

          minzdiff=Lxyz(1)
          minzloc=1
          DO i=1,nlocal
             zdiff = x(i,1) - xyzlimits(1,1)
             IF (ABS(zdiff) < minzdiff) THEN 
                minzloc=i
                minzdiff=ABS(zdiff)
             END IF   
          END DO
          DO i=1,Nspec-1
             pshift=u(minzloc,nspc(i))
             CALL valminzdiff(minzdiff,pshift)
             Y0bot(i) = pshift 
          END DO
          Y0bot(Nspec)=1.0_pr-SUM(Y0bot(1:Nspec-1))

          pshift = u(minzloc,nden)
          CALL valminzdiff(minzdiff,pshift)
          rho0bot = pshift 

          pshift=du(1,minzloc,1)
          CALL valminzdiff(minzdiff,pshift)
          drho0bot=pshift
          
          rhoYbotBC(1:Nspec-1) = Y0bot(1:Nspec-1)*drho0bot
          rhoYbot(1:Nspec-1) = Y0bot(1:Nspec-1)*rho0bot
          rhoebotBC = Tconst*SUM((cp_in(:) - 1.0_pr/MW_in(:))*Y0bot(:))*drho0bot
          e0bot = Tconst*SUM((cp_in(:) - 1.0_pr/MW_in(:))*Y0bot(:))
          rhoebot = e0bot*rho0bot

          PRINT *, 'Bottom location:', x(minzloc,:)

          PRINT *, '---BOUNDARY VALUES---'

          PRINT *, 'Y0_top=',Y0top
          PRINT *, 'rho0_top= ',rho0top
          PRINT *, 'drho0_top=',drho0top
          PRINT *, 'e0_top= ', e0top
          PRINT *, 'Y0_bot=',Y0bot
          PRINT *, 'rho0_bot= ',rho0bot
          PRINT *, 'drho0_bot=',drho0bot
          PRINT *, 'e0_bot=',e0bot

          PRINT *, 'drhoY_top=', rhoYtopBC
          PRINT *, 'drhoe_top= ',rhoetopBC
          PRINT *, 'drhoY_bot= ',rhoYbotBC
          PRINT *, 'drhoe_bot=', rhoebotBC

          PRINT *, 'rhoY_top=', rhoYtop
          PRINT *, 'rhoe_top= ',rhoetop
          PRINT *, 'rhoY_bot= ',rhoYbot
          PRINT *, 'rhoe_bot=', rhoebot

          PRINT *, '^^^BOUNDARY VALUES^^^'

          IF (usewall) THEN
             bndvals(nden,1)=rho0bot
             bndvals(nden,2)=rho0top
             bndvals(nvel(1):nvel(dim),:)=0.0_pr    
             bndvals(neng,1)=rhoebot
             bndvals(neng,2)=rhoetop
             bndvals(nspc(1):nspc(Nspec-1),1)=rhoYbot(1:Nspec-1)
             bndvals(nspc(1):nspc(Nspec-1),2)=rhoYtop(1:Nspec-1)
             bndvals(nprs,1)=rhoebot/( (SUM(rhoYbot(1:Nspec-1)*cp_in(1:Nspec-1))+(rho0bot-SUM(rhoYbot(1:Nspec-1)))*cp_in(Nspec)) / &
                                       (SUM(rhoYbot(1:Nspec-1)/MW_in(1:Nspec-1))+(rho0bot-SUM(rhoYbot(1:Nspec-1)))/MW_in(Nspec)) - 1.0_pr )
             bndvals(nprs,2)=rhoetop/( (SUM(rhoYtop(1:Nspec-1)*cp_in(1:Nspec-1))+(rho0top-SUM(rhoYtop(1:Nspec-1)))*cp_in(Nspec)) / &
                                       (SUM(rhoYtop(1:Nspec-1)/MW_in(1:Nspec-1))+(rho0top-SUM(rhoYtop(1:Nspec-1)))/MW_in(Nspec)) - 1.0_pr )
             bndvals(dim+Nspec+3,:)=xyzlimits(:,1)
          ELSE          
             buffsize=(xyzlimits(2,1)-xyzlimits(1,1))*buffDomFrac/2.0
             botbnd=xyzlimits(1,1)+buffsize
             topbnd=xyzlimits(2,1)-buffsize

             minzdiff=Lxyz(1)
             minzloc=1
             DO i=1,nlocal
                zdiff = x(i,1) - topbnd
                IF (ABS(zdiff) < minzdiff) THEN 
                   minzloc=i
                   minzdiff=ABS(zdiff)
                END IF   
             END DO
             pshift = x(minzloc,1)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(dim+Nspec+3,2) = pshift 
             pshift = u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(nden,2) = pshift 

             minzdiff=Lxyz(1)
             minzloc=1
             DO i=1,nlocal
                zdiff = x(i,1) - botbnd
                IF (ABS(zdiff) < minzdiff) THEN 
                   minzloc=i
                   minzdiff=ABS(zdiff)
                END IF   
             END DO
             pshift = x(minzloc,1)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(dim+Nspec+3,1) = pshift 
             pshift = u(minzloc,nden)
             CALL valminzdiff(minzdiff,pshift)
             bndvals(nden,1) = pshift 

             bndvals(nvel(1):nvel(dim),:)=0.0_pr    
             bndvals(neng,1)=e0bot*bndvals(nden,1)
             bndvals(neng,2)=e0top*bndvals(nden,2)
             bndvals(nspc(1):nspc(Nspec-1),1)=Y0bot(1:Nspec-1)*bndvals(nden,1)
             bndvals(nspc(1):nspc(Nspec-1),2)=Y0top(1:Nspec-1)*bndvals(nden,2)
             bndvals(nprs,1)=bndvals(neng,1)/( (SUM(bndvals(nspc(1):nspc(Nspec-1),1)*cp_in(1:Nspec-1))+(bndvals(nden,1)-SUM(bndvals(nspc(1):nspc(Nspec-1),1)))*cp_in(Nspec)) / &
                                       (SUM(bndvals(nspc(1):nspc(Nspec-1),1)/MW_in(1:Nspec-1))+(bndvals(nden,1)-SUM(bndvals(nspc(1):nspc(Nspec-1),1)))/MW_in(Nspec)) - 1.0_pr )
             bndvals(nprs,2)=bndvals(neng,2)/( (SUM(bndvals(nspc(1):nspc(Nspec-1),2)*cp_in(1:Nspec-1))+(bndvals(nden,2)-SUM(bndvals(nspc(1):nspc(Nspec-1),2)))*cp_in(Nspec)) / &
                                       (SUM(bndvals(nspc(1):nspc(Nspec-1),2)/MW_in(1:Nspec-1))+(bndvals(nden,2)-SUM(bndvals(nspc(1):nspc(Nspec-1),2)))/MW_in(Nspec)) - 1.0_pr )
          END IF

          rhoYg(1) = (SUM(rhoYtop(1:Nspec-1)*gr_in(1:Nspec-1)) + (rho0top-SUM(rhoYtop(1:Nspec-1)))*gr_in(Nspec))/Fr**2
          rhoYg(2) = (SUM(rhoYbot(1:Nspec-1)*gr_in(1:Nspec-1)) + (rho0bot-SUM(rhoYbot(1:Nspec-1)))*gr_in(Nspec))/Fr**2
          drho0(1) = drho0top
          drho0(2) = drho0bot
          P0(1) = rho0top*Tconst*SUM(1.0_pr/MW_in(:)*Y0top(:))
          P0(2) = rho0bot*Tconst*SUM(1.0_pr/MW_in(:)*Y0bot(:))
          
          CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
          minzdiff=Lxyz(1)
          minzloc=1
          DO i=1,nlocal
             zdiff = x(i,1) - xyzlimits(2,1)
             IF (ABS(zdiff) < minzdiff) THEN 
                minzloc=i
                minzdiff=ABS(zdiff)
             END IF   
          END DO
          pshift=du(1,minzloc,1)
          CALL valminzdiff(minzdiff,pshift)
          dP0(1)=pshift
          
          minzdiff=Lxyz(1)
          minzloc=1
          DO i=1,nlocal
             zdiff = x(i,1) - xyzlimits(1,1)
             IF (ABS(zdiff) < minzdiff) THEN 
                minzloc=i
                minzdiff=ABS(zdiff)
             END IF   
          END DO
          pshift=du(1,minzloc,1)
          CALL valminzdiff(minzdiff,pshift)
          dP0(2)=pshift

          c0(:)=SQRT(puregamma(:)*pureR(:)*Tconst)
          
          PRINT *, 'rhoYg', rhoYg
          PRINT *, 'dP0', dP0
          PRINT *, 'drho0', drho0
          PRINT *, 'c0', c0
       END IF
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Zero Order Quantities^^^^^^^^^^^^^^^^^^^^^^^^^^^

!u(:,nden   ) => rho0
!u(:,nvel(1)) => Empty
!u(:,nvel(2)) => Empty
!u(:,neng   ) => X without peakchange
!u(:,nspc(1)) => Y
!u(:,nprs   ) => P0
 
       IF (bigiter == 1 .OR. (bigiter == 2 .AND. perturbIC .AND. NOT(pertintIC))) THEN
        DO j=1,Nspec
           lamda(:,j)=pureg(j)/2.0_pr/Fr**2/Tconst/pureR(j)    
           tempuse = 1.0_pr + nold**2/lammag**2/puregamma(j)/Tconst/pureR(j) + &
                     (puregamma(j)-1.0_pr)/puregamma(j)/pureR(j)/Tconst*(pureg(j)/Fr**2/nold)**2 + &
                     (pureg(j)/2.0_pr/Fr**2/lammag/Tconst/pureR(j))**2
           lamda(1,j)=lamda(1,j)+lammag*SQRT(tempuse) 
           lamda(2,j)=lamda(2,j)-lammag*SQRT(tempuse) 
        END DO
   
        myF(1) = DEXP(-lamda(1,1)*xyzlimits(2,1)) - DEXP(-lamda(2,1)*xyzlimits(2,1))
        myF(2) = DEXP(-lamda(1,2)*xyzlimits(1,1)) - DEXP(-lamda(2,2)*xyzlimits(1,1))

       !___________________________Setting up perturbation quantities___________________________
        IF (NOT(keepICpertsSep)) THEN
           IF (BCver<0) THEN
              DO i=1,nlocal
                 zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))) 
                 u(i,nvel(1)) = DEXP(lamda(2,1)*zdiff)  !u^_1
                 u(i,nvel(2)) = DEXP(lamda(1,2)*zdiff)  !u^_2
              END DO
           ELSE
              DO i=1,nlocal
                 zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))) 
                 u(i,nvel(1)) = (DEXP(lamda(1,1)*(zdiff - xyzlimits(2,1))) - DEXP(lamda(2,1)*(zdiff - xyzlimits(2,1))))/myF(1)  !u^_1
                 u(i,nvel(2)) = (DEXP(lamda(1,2)*(zdiff - xyzlimits(1,1))) - DEXP(lamda(2,2)*(zdiff - xyzlimits(1,1))))/myF(2)  !u^_2
              END DO
           END IF
 
           DO i=1,nlocal
              IF (u(i,neng) < 1.0e-12_pr) u(i,nvel(1))= 1.0e-10_pr
              IF (u(i,neng) > 1.0_pr-1.0e-12_pr) u(i,nvel(2))= 1.0e-10_pr
           END DO

           CALL smoothpert(u(:,nvel(1)),u(:,nvel(2)),du(1,:,1),u(:,neng),nlocal,methdiff,IDdiff)
           u(:,nvel(1))=du(1,:,1)  !u'(x)
           CALL c_diff_fast(u(:,nvel(1)), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
           u(:,nvel(2))=du(1,:,1)  !du'(x)/dx
           CALL c_diff_fast(u(:,nden), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)  !drho0/dx
           DO i=1,nlocal
              mygr=0.0_pr
              myR=0.0_pr
              mycp=0.0_pr
              DO j=1,Nspec-1
                 mygr=mygr+gr_in(j)*u(i,nspc(j))
                 mycp=mycp+cp_in(j)*u(i,nspc(j))
                 myR =myR +u(i,nspc(j))/MW_in(j)
              END DO
              mygr=mygr+gr_in(Nspec)*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
              mycp=mycp+cp_in(Nspec)*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
              myR =myR +(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))))/MW_in(Nspec) 
              mygamm=mycp/(mycp-myR)
  
              d2u(1,i,1)=nold*u(i,nden)/(nold**2*u(i,nden)/u(i,nprs)/mygamm+lammag**2)*((u(i,nvel(1))-1.0_pr)*mygr*u(i,nden)/u(i,nprs)/mygamm/Fr**2-u(i,nvel(2))-lammag**2/nold**2*mygr/Fr**2)   !p'
              !d2u(1,i,2)= -lammag**2/nold**2*d2u(1,i,1) - u(i,nden)/nold*u(i,nvel(2)) - u(i,nvel(1))/nold*du(1,i,1)  !rho'
              d2u(1,i,2)= -lammag**2/nold**2*(d2u(1,i,1)+mygr*u(i,nden)/Fr**2/nold) - u(i,nden)/nold*u(i,nvel(2)) - (u(i,nvel(1))-1.0_pr)*du(1,i,1)/nold !rho'

              DO j=2,dim
                 u(i,nvel(j))=lams(j-1)/nold/u(i,nden)*(d2u(1,i,1)+u(i,nden)*mygr/Fr**2/nold)  !v' & w'  ... -i applied with y,z dependence
              END DO
           END DO
           IF (NOT(pertvelIC)) THEN 
              u(:,nvel(1))=d2u(1,:,2)   ! rho'
              u(:,nvel(2))=d2u(1,:,1)   ! p'
           END IF
        END IF
       !^^^^^^^^^^^^^^^^^^^^^^^^^^^Setting up perturbation quantities^^^^^^^^^^^^^^^^^^^^^^^^^^^
       END IF
      END IF
     END DO

     IF (perturbIC) THEN
        IF (AmpisA) THEN
           Amp=Amp_in
        ELSE
           Amp=nold*Amp_in/2.0_pr
        END IF
        IF (NOT(pertvelIC)) THEN
           !need to add density and pressure perturbations, and y,z-dependence
           DO i=1,nlocal
              u(i,nden)=u(i,nden) + u(i,nvel(1))*2.0_pr*Amp*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))  !rho
              u(i,nprs)=u(i,nprs) + u(i,nvel(2))*2.0_pr*Amp*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))  !p
              !u(i,nden)= u(i,nvel(1))*2.0_pr*Amp*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))  !rho
              !u(i,nprs)= u(i,nvel(2))*2.0_pr*Amp*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))  !p
              !u(i,nden)= u(i,nvel(1))!*2.0_pr*Amp*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))  !rho
              !u(i,nprs)= u(i,nvel(2))!*2.0_pr*Amp*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))  !p
           END DO
           !!!
           !CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)  !dp/dx
           !u(:,nden)=-du(1,:,1)-u(:,nden)/Fr**2
           !!!
           u(:,nvel(1):nvel(dim))=0.0_pr
        ELSE
           !all velocities should already be put into correct arrays
           DO i=1,nlocal
              u(i,nvel(1))=u(i,nvel(1))*2.0_pr*Amp*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))      !u
              DO j=2,dim
                 u(i,nvel(j))=u(i,nvel(j))*2.0_pr*Amp*DSIN(SUM(x(i,2:dim)*lams(1:dim-1)))   !v,w
              END DO
           END DO
        END IF
     ELSE
        u(:,nvel(1):nvel(dim))=0.0_pr
     END IF

     DO i=1,nlocal
        myR=0.0_pr
        mycp=0.0_pr
        DO j=1,Nspec-1
           mycp=mycp+cp_in(j)*u(i,nspc(j))
           myR =myR +u(i,nspc(j))/MW_in(j)
        END DO
        mycp=mycp+cp_in(Nspec)*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
        myR =myR +(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))))/MW_in(Nspec) 
        u(i,neng)=u(i,nden)*SUM(u(i,nvel(1):nvel(dim))**2)*0.5_pr+u(i,nprs)*(mycp/myR-1.0_pr)  !rhoe
     END DO
     DO j=1,dim
        u(:,nvel(j))=u(:,nvel(j))*u(:,nden)  !rho*u_i
     END DO
     DO j=1,Nspec-1
        u(:,nspc(j))=u(:,nspc(j))*u(:,nden)  !rho*Y_l
     END DO 
     IF (ALLOCATED(etastuff)) DEALLOCATE(etastuff)

     IF (savebuoys) THEN
        CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, methpd, 10, 1, 1, 1)  !dp/dx
        u(:,ndpx) = du(1,:,1)
        DO i=1,nlocal
           mygr=0.0_pr
           DO j=1,Nspec-1
              mygr=mygr+gr_in(j)*u(i,nspc(j))
           END DO
           mygr=mygr+gr_in(Nspec)*(u(i,nden)-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
 !PRINT *, Fr, mygr/u(i,nden)
 !IF ((mygr/u(i,nden)-1.0)>1.0e-06 )  PAUSE
           u(i,nboy) = -u(i,ndpx) - mygr/Fr**2
        END DO
     END IF 
  END IF

!! u(:,nden)=1.0_pr
!! u(:,nspc(1):nspc(Nspec-1))=0.0_pr
!! u(:,nvel(1):nvel(dim))=0.0_pr
!! u(:,neng) = cp_in(2)-1.0/MW_in(2)
!! u(:,nprs) = 1.0_pr/MW_in(2)
!! u(:,neng) = (cp_in(2)-1.0/MW_in(2))*(1.0_pr+0.01_pr*DEXP(-(x(:,1)/icerfdelta)**2))
!! u(:,nprs) = (1.0_pr+0.01_pr*DEXP(-(x(:,1)/icerfdelta)**2))/MW_in(2)
!! !u(:,neng) = (cp_in(1)-1.0/MW_in(1))*(1.0_pr-0.05_pr*DEXP(-(x(:,1)/icerfdelta)**2))
!! !u(:,nprs) = (1.0_pr-0.05_pr*DEXP(-(x(:,1)/icerfdelta)**2))/MW_in(1)

!u(:,nspc(1):nspc(Nspec-1)) = 0.0_pr
!u(:,nprs) = 0.01_pr*DEXP(-(x(:,1)/icerfdelta)**2)  !r(x,0)
!u(:,nden) = 1.0_pr + u(:,nprs)/gamm(2)  !rho=1+r/gamm
!!u(:,nvel(1)) = u(:,nden)/SQRT(gamm(2))*u(:,nprs)  !rho*u=rho*c/gamma*r
!u(:,nvel(1)) = 0.0_pr  !rho*u=rho*c/gamma*r
!u(:,nvel(2):nvel(dim)) = 0.0_pr
!u(:,nprs) = 1.0_pr+u(:,nprs)  !p=1+r
!u(:,neng) = 0.5_pr*u(:,nvel(1))**2/u(:,nden)+u(:,nprs)/(gamm(2)-1.0_pr)

  WRITE( *,'( "in user_IC t_local, nwlt " , f30.20, 1x , i5.5 )' ) t_local , nlocal

  END SUBROUTINE user_initial_conditions

  SUBROUTINE valminzdiff (loczdiff,locval)
     IMPLICIT NONE
     REAL (pr), INTENT(INOUT) :: loczdiff, locval
     REAL (pr), DIMENSION(par_size) :: trupshift, truminzdiff
     REAL (pr), DIMENSION(1) :: pshiftp, minzdiffp
     INTEGER, DIMENSION(1) :: minzlocp
             minzdiffp(1)=loczdiff
             pshiftp(1)=locval
             trupshift=locval
             truminzdiff=loczdiff
             CALL parallel_gather(minzdiffp,truminzdiff,1)
             CALL parallel_gather(pshiftp,  trupshift,  1)
             minzlocp=MINLOC(truminzdiff(:))
             pshiftp(1)=trupshift(minzlocp(1))
             CALL parallel_broadcast(pshiftp(1))
             locval=pshiftp(1)
  END SUBROUTINE valminzdiff

  SUBROUTINE smoothpert (u1,u2,smoothu,uX,nlocal,methdiff,IDdiff)
    !--Gives hydrostatic pressure with constant Temperature
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: u1,u2,uX
    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: smoothu
    INTEGER, INTENT(IN) :: methdiff, IDdiff
    REAL (pr) :: diffdt, difft, curt
    REAL (pr), DIMENSION (dim) :: delxyz
    REAL (pr), DIMENSION (Nspec-1,nlocal,dim) :: du
    REAL (pr), DIMENSION (Nspec-1,nlocal,dim) :: d2u
    INTEGER :: Nt, tstp
    REAL (pr) :: zdiff
    INTEGER :: i

           IF (pertuseX) THEN
              smoothu(:) = uX(:)*(u1(:)-u2(:)) + u2(:)
           ELSE IF (pertuseY) THEN
              smoothu(:) = uX(:)*MW_in(1)/(uX(:)*(MW_in(1)-MW_in(2))+MW_in(2))*(u1(:)-u2(:)) + u2(:)
           ELSE IF (pertstepic) THEN
              DO i=1,nlocal
                 zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))
                 IF (zdiff .gt. 1.0e-12_pr) THEN
                    smoothu(i) = u1(i)
                 ELSEIF (zdiff .lt. -1.0e-12_pr) THEN
                    smoothu(i) = u2(i)
                 ELSE
                    smoothu(i) = 0.5_pr*(u1(i)+u2(i))
                 END IF
              END DO
           ELSE IF (pertdoicdiff) THEN
              DO i=1,nlocal
                 zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))
                 IF (zdiff .gt. 1.0e-12_pr) THEN
                    smoothu(i) = u1(i)
                 ELSEIF (zdiff .lt. -1.0e-12_pr) THEN
                    smoothu(i) = u2(i)
                 ELSE
                    smoothu(i) = 0.5_pr*(u1(i)+u2(i))
                 END IF
              END DO
              delxyz(:)=(xyzlimits(2,:)-xyzlimits(1,:))/REAL(mxyz(:)*2**(j_mx-1),pr)  !delxyz=L/N in every direction
              diffdt=Dfac/2.0_pr/(SUM(1.0_pr/delxyz(:)**2))
              difft=4.0_pr*alphcoef/(SUM(1.0_pr/delxyz(:)**2)) 
              Nt=CEILING(difft/diffdt)
              tstp=0
              curt=0.0_pr
              PRINT *, '*******BEFORE INITIALIZATION DIFFUSION FOR PERTURBATION*******'
              IF (pertdiffalldir) THEN
                 PRINT *, 'DIFFUSING IN ALL DIRECTIONS'
              ELSE
                 PRINT *, 'DIFFUSING ONLY IN THE X-DIRECTION'
              END IF
              WRITE(*,'("diff dt=",E12.5,"  stop t=",E12.5,"  Nt=",I5)') diffdt, difft, Nt
              DO WHILE(curt.lt.difft)  
                 curt=curt+diffdt
                 tstp=tstp+1   
                 CALL c_diff_fast(smoothu(:), du(1,:,:), d2u(1,:,:), j_lev, nlocal, methdiff, IDdiff, 1, 1, 1)
                 IF (pertdiffalldir) THEN
                    smoothu(:)=smoothu(:)+diffdt*SUM(d2u(1,:,:),DIM=2)
                 ELSE
                    smoothu(:)=smoothu(:)+diffdt*d2u(1,:,1)
                 END IF
              END DO
              PRINT *, '********AFTER INITIALIZATION DIFFUSION FOR PERTURBATION*******'
              WRITE(*,'("diff dt=",E12.5,"    stop t=",E12.5,"         Nt=",I5)') diffdt, difft, Nt
              WRITE(*,'("diff dt=",E12.5,"  actual t=",E12.5,"  actual Nt=",I5)') diffdt, curt, tstp
           ELSE 
              DO i=1,nlocal
                 zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))) 
                 IF (pertuseerf) THEN
                    smoothu(i) = ( (1.0_pr+ DERF(zdiff/ icerfdelta))*u1(i) + (1.0_pr- DERF(zdiff/ icerfdelta))*u2(i) )*0.5_pr
                 ELSE
                    smoothu(i) = ( (1.0_pr+DTANH(zdiff/ictanhdelta))*u1(i) + (1.0_pr-DTANH(zdiff/ictanhdelta))*u2(i) )*0.5_pr
                 END IF
              END DO
           END IF
  END SUBROUTINE smoothpert

  SUBROUTINE smoothpresspert (u1,u2,smoothu,uX,nlocal,methdiff,IDdiff)
    !--Gives hydrostatic pressure with constant Temperature
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: u1,u2,uX
    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: smoothu
    INTEGER, INTENT(IN) :: methdiff, IDdiff
    REAL (pr) :: diffdt, difft, curt
    REAL (pr), DIMENSION (dim) :: delxyz
    REAL (pr), DIMENSION (Nspec-1,nlocal,dim) :: du
    REAL (pr), DIMENSION (Nspec-1,nlocal,dim) :: d2u
    INTEGER :: Nt, tstp
    REAL (pr) :: zdiff
    INTEGER :: i

           IF (ppertuseX) THEN
              smoothu(:) = uX(:)*(u1(:)-u2(:)) + u2(:)
           ELSE IF (ppertuseY) THEN
              smoothu(:) = uX(:)*MW_in(1)/(uX(:)*(MW_in(1)-MW_in(2))+MW_in(2))*(u1(:)-u2(:)) + u2(:)
           ELSE IF (ppertstepic) THEN
              DO i=1,nlocal
                 zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))
                 IF (zdiff .gt. 1.0e-12_pr) THEN
                    smoothu(i) = u1(i)
                 ELSEIF (zdiff .lt. -1.0e-12_pr) THEN
                    smoothu(i) = u2(i)
                 ELSE
                    smoothu(i) = 0.5_pr*(u1(i)+u2(i))
                 END IF
              END DO
           ELSE IF (ppertdoicdiff) THEN
              DO i=1,nlocal
                 zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1))))
                 IF (zdiff .gt. 1.0e-12_pr) THEN
                    smoothu(i) = u1(i)
                 ELSEIF (zdiff .lt. -1.0e-12_pr) THEN
                    smoothu(i) = u2(i)
                 ELSE
                    smoothu(i) = 0.5_pr*(u1(i)+u2(i))
                 END IF
              END DO
              delxyz(:)=(xyzlimits(2,:)-xyzlimits(1,:))/REAL(mxyz(:)*2**(j_mx-1),pr)  !delxyz=L/N in every direction
              diffdt=pDfac/2.0_pr/(SUM(1.0_pr/delxyz(:)**2))
              difft=4.0_pr*palphcoef/(SUM(1.0_pr/delxyz(:)**2)) 
              Nt=CEILING(difft/diffdt)
              tstp=0
              curt=0.0_pr
              PRINT *, '*******BEFORE INITIALIZATION DIFFUSION FOR PERTURBATION*******'
              IF (ppertdiffalldir) THEN
                 PRINT *, 'DIFFUSING IN ALL DIRECTIONS'
              ELSE
                 PRINT *, 'DIFFUSING ONLY IN THE X-DIRECTION'
              END IF
              WRITE(*,'("diff dt=",E12.5,"  stop t=",E12.5,"  Nt=",I5)') diffdt, difft, Nt
              DO WHILE(curt.lt.difft)  
                 curt=curt+diffdt
                 tstp=tstp+1   
                 CALL c_diff_fast(smoothu(:), du(1,:,:), d2u(1,:,:), j_lev, nlocal, methdiff, IDdiff, 1, 1, 1)
                 IF (ppertdiffalldir) THEN
                    smoothu(:)=smoothu(:)+diffdt*SUM(d2u(1,:,:),DIM=2)
                 ELSE
                    smoothu(:)=smoothu(:)+diffdt*d2u(1,:,1)
                 END IF
              END DO
              PRINT *, '********AFTER INITIALIZATION DIFFUSION FOR PERTURBATION*******'
              WRITE(*,'("diff dt=",E12.5,"    stop t=",E12.5,"         Nt=",I5)') diffdt, difft, Nt
              WRITE(*,'("diff dt=",E12.5,"  actual t=",E12.5,"  actual Nt=",I5)') diffdt, curt, tstp
           ELSE 
              DO i=1,nlocal
                 zdiff=(x(i,1) - 2.0*Amp/nold*DCOS(SUM(x(i,2:dim)*lams(1:dim-1)))) 
                 IF (ppertuseerf) THEN
                    smoothu(i) = ( (1.0_pr+ DERF(zdiff/ picerfdelta))*u1(i) + (1.0_pr- DERF(zdiff/ picerfdelta))*u2(i) )*0.5_pr
                 ELSE
                    smoothu(i) = ( (1.0_pr+DTANH(zdiff/pictanhdelta))*u1(i) + (1.0_pr-DTANH(zdiff/pictanhdelta))*u2(i) )*0.5_pr
                 END IF
              END DO
           END IF
  END SUBROUTINE smoothpresspert


  SUBROUTINE my_hydropress (myp,rhsin,nlocal)
    !--Gives hydrostatic pressure with constant Temperature
    IMPLICIT NONE
    INTEGER, PARAMETER :: ne_local = 1
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT(INOUT) :: myp
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: rhsin
    REAL (pr), DIMENSION (nlocal,ne_local) :: f
    INTEGER, DIMENSION(ne_local) :: clip
    INTEGER :: i, mymeth

    IF (Linsdu*zord == 1 .OR. Linsdup*(1-zord)==1) THEN
       f = myrhs_hydropress_du(rhsin,nlocal,ne_local,j_lev)
    ELSE IF (Linsdu*zord == 2 .OR. Linsdup*(1-zord)==2) THEN
       f = myrhs_hydropress(rhsin,nlocal,ne_local,j_lev)
    ELSE
       f = myrhs_hydropress_d2u(rhsin,nlocal,ne_local,j_lev)
    END IF
    clip = 0
    mymeth = 1

    IF (useLins) THEN
       PRINT *, 'In my_hydropress, calling Linsolve.........'
       IF (Linsdu == 1) THEN
          CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropress_du, myLu_diag_hydropress_du) !without scaling
       ELSE IF (Linsdu == 2) THEN
          CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropress, myLu_diag_hydropress) !without scaling
       ELSE
          CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropress_d2u, myLu_diag_hydropress_d2u) !without scaling
       END IF
       PRINT *, 'In my_hydropress, ......................... Linsolved'
    ELSE
       PRINT *, 'In my_hydropress, calling gmres.........'
       CALL gmres (j_lev, mykry, nlocal, ne_local, mymeth, clip, myp, f, myLu_hydropress, myLu_diag_hydropress)
!       CALL BiCGSTAB (j_lev, nlocal, ne_local, mylen, mymeth, clip, mytol, myp, f, myLu_hydropress, myLu_diag_hydropress) !without scaling
!       CALL Jacoby (myp, f, j_lev, nlocal, ne_local,mylen, mymeth, clip, myLu_hydropress, myLu_diag_hydropress) !without scaling
       PRINT *, 'In my_hydropress, ...................... gmresed'
    END IF
  END SUBROUTINE my_hydropress

  FUNCTION myLu_hydropress (jlev, myu, nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: myu
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_hydropress

    INTEGER :: i, ii, meth, methc, methf, methb, methuse1, methuse2, idim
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

    IF (methpdic .eq. 1) THEN
       methuse1 = methb
       methuse2 = methf
    ELSE IF (methpdic .eq. 2) THEN
       methuse1 = methf
       methuse2 = methb
    ELSE
       methuse1 = methc
       methuse2 = methc
    END IF 

    CALL shiftindices(myYtmp, localY, jlev, nlocal, ne_local)
    CALL c_diff_fast (myu(1:nlocal), du(1,:,:), d2u(1,:,:), jlev, nlocal, methuse1, 10, 1, 1, 1)
    DO ii=1,nlocal
       myg   = 0.0_pr
       myr   = 0.0_pr
       DO i=1,Nspec-1
          myr = myr + localY(ii,i)/MW_in(i)
          myg = myg + gr_in(i)*localY(ii,i)
       END DO
       myr = myr + (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
       myg = myg + (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
       localY(ii,1) = du(1,ii,1) + myg/Fr**2/Tconst/myr*myu(ii)/etastuff(ii,2,1)   !du/dx+g/R/T0/Fr^2 * u
    END DO
    CALL c_diff_fast (localY(1:nlocal,1), du(1,:,:), d2u(1,:,:), jlev, nlocal, methuse2, 10, 1, 1, 1) 

    myLu_hydropress(1:nlocal) = du(1,:,1)  !dBB/dx [dFBu/dx + g/R/T0/Fr^2*u]

    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ABS(face(1)) == 1 ) THEN 
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF(nloc > 0) THEN 
             IF (face(1) == 1) THEN
                myLu_hydropress(iloc(1:nloc)) = myu(iloc(1:nloc))  !Dirichlet conditions
             ELSE IF (face(1)*zord == -1) THEN
                myLu_hydropress(iloc(1:nloc)) = localY(iloc(1:nloc),1)  !Neumann conditions
             ELSE IF (face(1)*(1-zord) == -1) THEN
                myLu_hydropress(iloc(1:nloc)) = myu(iloc(1:nloc))  !Dirichlet conditions
             END IF
          END IF
       END IF
    END DO
  END FUNCTION myLu_hydropress

  FUNCTION myLu_diag_hydropress (jlev,  nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_diag_hydropress

    INTEGER :: i, ii, methc, methf, methb, methuse1, methuse2
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag, dub_diag
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: myg, myr
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY

    methc = meth_in
    methf = meth_in + BIASING_FORWARD
    methb = meth_in + BIASING_BACKWARD

    IF (methpdic .eq. 1) THEN
       methuse1 = methb
       methuse2 = methf
    ELSE IF (methpdic .eq. 2) THEN
       methuse1 = methf
       methuse2 = methb
    ELSE
       methuse1 = methc
       methuse2 = methc
    END IF 

    CALL c_diff_diag ( dub_diag, d2u_diag, jlev, nlocal, methuse2, methuse1, 10)
    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, methuse1, methuse2, -11)
    CALL shiftindices(myYtmp, localY, jlev, nlocal, ne_local)

    DO ii=1,nlocal
       myg   = 0.0_pr
       myr   = 0.0_pr
       DO i=1,Nspec-1
          myr = myr + localY(ii,i)/MW_in(i)
          myg = myg + gr_in(i)*localY(ii,i)
       END DO
       myr = myr + (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
       myg = myg + (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
       localY(ii,1) = myg/Fr**2/Tconst/myr/etastuff(ii,2,1)
       myLu_diag_hydropress(ii) = d2u_diag(ii,1) + dub_diag(ii,1)*localY(ii,1)
    END DO

    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ABS(face(1)) == 1 ) THEN 
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF(nloc > 0) THEN
             IF (face(1) == 1) THEN
                myLu_diag_hydropress(iloc(1:nloc)) = 1.0_pr   !Dirichlet conditions
             ELSE IF (face(1)*zord == -1) THEN
                myLu_diag_hydropress(iloc(1:nloc)) = du_diag(iloc(1:nloc),1) + localY(iloc(1:nloc),1)  !Neumann conditions
             ELSE IF (face(1)*(1-zord) == -1) THEN
                myLu_diag_hydropress(iloc(1:nloc)) = 1.0_pr   !Dirichlet conditions
             END IF 
          END IF
       END IF
    END DO
  END FUNCTION myLu_diag_hydropress

  FUNCTION myrhs_hydropress(myrhsin,nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: myrhsin
    REAL (pr), DIMENSION (nlocal,ne_local) :: myrhs_hydropress
    INTEGER :: i, ii, idim
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: Amp_h

    Amp_h = Amp
    IF (pertvol) Amp_h = 0.0_pr

    myrhs_hydropress(1:nlocal,1) = myrhsin

    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ABS(face(1)) == 1 ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (face(1) == 1) THEN 
                DO i=1,nloc
                   myrhs_hydropress(iloc(i),1) = Ptop*DEXP( pureg1/pureR1/Tconst/Fr**2 * 2.0*Amp_h/nold*DCOS(SUM(x(iloc(i),2:dim)*lams(1:dim-1))) ) !Dirichlet conditions
                END DO
             ELSE IF (face(1)*(1-zord) == -1) THEN
                DO i=1,nloc
                   myrhs_hydropress(iloc(i),1) = Pbot*DEXP( pureg1/pureR1/Tconst/Fr**2 * 2.0*Amp_h/nold*DCOS(SUM(x(iloc(i),2:dim)*lams(1:dim-1))) ) !Dirichlet conditions
                END DO
             END IF
          END IF
       END IF
    END DO
  END FUNCTION myrhs_hydropress

  FUNCTION myLu_hydropress_d2u (jlev, myu, nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: myu
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_hydropress_d2u

    INTEGER :: i, ii, meth, methc, idim
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: myg, myr

    methc = meth_in

    CALL shiftindices(myYtmp, localY, jlev, nlocal, ne_local)
    CALL c_diff_fast (myu(1:nlocal), du(1,:,:), d2u(1,:,:), jlev, nlocal, methc, 01, 1, 1, 1)
    myLu_hydropress_d2u(1:nlocal) = d2u(1,:,1)  
    DO ii=1,nlocal
       myg   = 0.0_pr
       myr   = 0.0_pr
       DO i=1,Nspec-1
          myr = myr + localY(ii,i)/MW_in(i)
          myg = myg + gr_in(i)*localY(ii,i)
       END DO
       myr = myr + (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
       myg = myg + (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
       localY(ii,1) = myg/Fr**2/Tconst/myr*myu(ii)/etastuff(ii,2,1)   !du/dx+g/R/T0/Fr^2 * u
    END DO
    CALL c_diff_fast (localY(1:nlocal,1), du(1,:,:), d2u(1,:,:), jlev, nlocal, methc, 10, 1, 1, 1) 

    myLu_hydropress_d2u(1:nlocal) = myLu_hydropress_d2u(1:nlocal) + du(1,:,1)  

    CALL c_diff_fast (myu(1:nlocal), du(1,:,:), d2u(1,:,:), jlev, nlocal, methc, 10, 1, 1, 1)

    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ABS(face(1)) == 1 ) THEN 
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF(nloc > 0) THEN 
             IF (face(1) == 1) THEN
                myLu_hydropress_d2u(iloc(1:nloc)) = myu(iloc(1:nloc))  !Dirichlet conditions
             ELSE IF (face(1)*zord == -1) THEN
                myLu_hydropress_d2u(iloc(1:nloc)) = du(1,iloc(1:nloc),1) + localY(iloc(1:nloc),1)  !Neumann conditions
             ELSE IF (face(1)*(1-zord) == -1) THEN
                myLu_hydropress_d2u(iloc(1:nloc)) = myu(iloc(1:nloc))  !Dirichlet conditions
             END IF
          END IF
       END IF
    END DO
  END FUNCTION myLu_hydropress_d2u

  FUNCTION myLu_diag_hydropress_d2u (jlev,  nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_diag_hydropress_d2u

    INTEGER :: i, ii, methc
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: myg, myr
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY

    methc = meth_in

    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, methc, methc, 11)
    CALL shiftindices(myYtmp, localY, jlev, nlocal, ne_local)

    DO ii=1,nlocal
       myg   = 0.0_pr
       myr   = 0.0_pr
       DO i=1,Nspec-1
          myr = myr + localY(ii,i)/MW_in(i)
          myg = myg + gr_in(i)*localY(ii,i)
       END DO
       myr = myr + (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
       myg = myg + (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
       localY(ii,1) = myg/Fr**2/Tconst/myr/etastuff(ii,2,1)
       myLu_diag_hydropress_d2u(ii) = d2u_diag(ii,1) + du_diag(ii,1)*localY(ii,1)
    END DO

    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ABS(face(1)) == 1 ) THEN 
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF(nloc > 0) THEN
             IF (face(1) == 1) THEN
                myLu_diag_hydropress_d2u(iloc(1:nloc)) = 1.0_pr   !Dirichlet conditions
             ELSE IF (face(1)*zord == -1) THEN
                myLu_diag_hydropress_d2u(iloc(1:nloc)) = du_diag(iloc(1:nloc),1) + localY(iloc(1:nloc),1)  !Neumann conditions
             ELSE IF (face(1)*(1-zord) == -1) THEN
                myLu_diag_hydropress_d2u(iloc(1:nloc)) = 1.0_pr   !Dirichlet conditions
             END IF 
          END IF
       END IF
    END DO
  END FUNCTION myLu_diag_hydropress_d2u

  FUNCTION myrhs_hydropress_d2u(myrhsin,nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: myrhsin
    REAL (pr), DIMENSION (nlocal,ne_local) :: myrhs_hydropress_d2u
    INTEGER :: i, ii, idim
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: Amp_h

    Amp_h = Amp
    IF (pertvol) Amp_h = 0.0_pr

    myrhs_hydropress_d2u(1:nlocal,1) = myrhsin
       
    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ABS(face(1)) == 1 ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (face(1) == 1) THEN 
                DO i=1,nloc
                   myrhs_hydropress_d2u(iloc(i),1) = Ptop*DEXP( pureg1/pureR1/Tconst/Fr**2 * 2.0*Amp_h/nold*DCOS(SUM(x(iloc(i),2:dim)*lams(1:dim-1))) ) !Dirichlet conditions
                END DO
             ELSE IF (face(1)*(1-zord) == -1) THEN 
                DO i=1,nloc
                   myrhs_hydropress_d2u(iloc(i),1) = Pbot*DEXP( pureg1/pureR1/Tconst/Fr**2 * 2.0*Amp_h/nold*DCOS(SUM(x(iloc(i),2:dim)*lams(1:dim-1))) ) !Dirichlet conditions
                END DO
             END IF
          END IF
       END IF
    END DO
  END FUNCTION myrhs_hydropress_d2u

  FUNCTION myLu_hydropress_du (jlev, myu, nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: myu
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_hydropress_du

    INTEGER :: i, ii, ie, meth, methc, methf, methb, methuse, idim, shift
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

    IF (methpdic .eq. 1) THEN
       methuse = methb
    ELSE IF (methpdic .eq. 2) THEN
       methuse = methf
    ELSE
       methuse = methc
    END IF

    CALL c_diff_fast (myu, du, d2u, jlev, nlocal, methuse, 10, ne_local, 1, ne_local)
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
          myLu_hydropress_du(shift+ii) = du(ie,ii,1) + myg/Fr**2/Tconst/myr*myu(ii)/etastuff(ii,2,1)  !du/dx+g/R/T0/Fr^2 * u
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
                myLu_hydropress_du(shift+iloc(1:nloc)) = myu(shift+iloc(1:nloc))  !Dirichlet conditions
             END IF
          END IF
       END DO
    END DO
  END FUNCTION myLu_hydropress_du

  FUNCTION myLu_diag_hydropress_du (jlev,  nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_diag_hydropress_du

    INTEGER :: i, ii, ie, shift, methc, methf, methb, methuse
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

    IF (methpdic .eq. 1) THEN
       methuse = methb
    ELSE IF (methpdic .eq. 2) THEN
       methuse = methf
    ELSE
       methuse = methc
    END IF

    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, methuse, methuse, 10)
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
          myLu_diag_hydropress_du(shift+ii) = du_diag(ii,1) + myg/Fr**2/Tconst/myr/etastuff(ii,2,1)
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
                myLu_diag_hydropress_du(shift+iloc(1:nloc)) = 1.0_pr   !Dirichlet conditions
             END IF
          END IF
       END DO
    END DO
  END FUNCTION myLu_diag_hydropress_du

  FUNCTION myrhs_hydropress_du(myrhsin,nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: myrhsin
    REAL (pr), DIMENSION (nlocal,ne_local) :: myrhs_hydropress_du
    INTEGER :: i, ii, ie, idim, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: Amp_h

    Amp_h = Amp
    IF (pertvol) Amp_h = 0.0_pr

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       myrhs_hydropress_du(1:nlocal,ie) = myrhsin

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
                DO i=1,nloc
                   myrhs_hydropress_du(iloc(i),ie) = Ptop*DEXP( pureg1/pureR1/Tconst/Fr**2 * 2.0*Amp_h/nold*DCOS(SUM(x(iloc(i),2:dim)*lams(1:dim-1))) ) !Dirichlet conditions
                END DO
             END IF
          END IF
       END DO
    END DO
  END FUNCTION myrhs_hydropress_du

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

  SUBROUTINE my_hydropressln (myp,rhsin,nlocal)
    !--Gives hydrostatic ln[pressure] with constant Temperature
    IMPLICIT NONE
    INTEGER, PARAMETER :: ne_local = 1
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: myp
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: rhsin
    REAL (pr), DIMENSION (nlocal,ne_local) :: f
    INTEGER, DIMENSION(ne_local) :: clip
    INTEGER :: i, mymeth

    IF (Linsdu*zord == 1 .OR. Linsdup*(1-zord)==1) THEN
       f = myrhs_hydropressln_du(rhsin,nlocal,ne_local,j_lev)
    ELSE IF (Linsdu*zord == 2 .OR. Linsdup*(1-zord)== 2) THEN
       f = myrhs_hydropressln(rhsin,nlocal,ne_local,j_lev)
    ELSE
       f = myrhs_hydropressln_d2u(rhsin,nlocal,ne_local,j_lev)
    END IF
    clip = 0
    mymeth = HIGH_ORDER

    IF (useLins) THEN
       PRINT *, 'In my_hydropressln, calling Linsolve.........'
       IF (Linsdu == 1) THEN
          CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropressln_du, myLu_diag_hydropressln_du) !without scaling
       ELSE IF (Linsdu == 2) THEN
          CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropressln, myLu_diag_hydropressln) !without scaling
       ELSE
          CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropressln_d2u, myLu_diag_hydropressln_d2u) !without scaling
       END IF
       PRINT *, 'In my_hydropressln, ......................... Linsolved'
    ELSE
       PRINT *, 'In my_hydropressln, calling gmres.........'
       CALL gmres (j_lev, mykry, nlocal, ne_local, mymeth, clip, myp, f, myLu_hydropressln, myLu_diag_hydropressln)
!       CALL BiCGSTAB (j_lev, nlocal, ne_local, mylen, mymeth, clip, mytol, myp, f, myLu_hydropressln, myLu_diag_hydropressln) !without scaling
!       CALL Jacoby (myp, f, j_lev, nlocal, ne_local,mylen, mymeth, clip, myLu_hydropressln, myLu_diag_hydropressln) !without scaling
       PRINT *, 'In my_hydropressln, ...................... gmresed'
    END IF
  END SUBROUTINE my_hydropressln

  FUNCTION myLu_hydropressln (jlev, myu, nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: myu
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_hydropressln

    INTEGER :: i, ii, meth, methc, methf, methb, methuse1, methuse2, idim
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    methc = meth_in
    methf = meth_in + BIASING_FORWARD
    methb = meth_in + BIASING_BACKWARD

    IF (methpdic .eq. 1) THEN
       methuse1 = methb
       methuse2 = methf
    ELSE IF (methpdic .eq. 2) THEN
       methuse1 = methf
       methuse2 = methb
    ELSE
       methuse1 = methc
       methuse2 = methc
    END IF 

    CALL c_diff_fast (              myu(1:nlocal), du(1,:,:), d2u(1,:,:), jlev, nlocal, methuse1, 10, 1, 1, 1)
    myLu_hydropressln(1:nlocal) = du(1,:,1)
    CALL c_diff_fast (myLu_hydropressln(1:nlocal), du(1,:,:), d2u(1,:,:), jlev, nlocal, methuse2, 10, 1, 1, 1)
    myLu_hydropressln(1:nlocal) = du(1,:,1)

    !--Boundary points
    CALL c_diff_fast (              myu(1:nlocal), du(1,:,:), d2u(1,:,:), jlev, nlocal, methuse1, 10, 1, 1, 1)
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ABS(face(1)) == 1 ) THEN 
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF(nloc > 0) THEN
             IF (face(1) == 1) THEN 
                myLu_hydropressln(iloc(1:nloc)) = myu(iloc(1:nloc))  !Dirichlet conditions
             ELSE IF (face(1) == -1) THEN
                myLu_hydropressln(iloc(1:nloc)) = du(1,iloc(1:nloc),1)  !Neumann conditions
             END IF
          END IF
       END IF
    END DO
  END FUNCTION myLu_hydropressln

  FUNCTION myLu_diag_hydropressln (jlev,  nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_diag_hydropressln

    INTEGER :: i, ii, methc, methf, methb, methuse1, methuse2
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    methc = meth_in
    methf = meth_in + BIASING_FORWARD
    methb = meth_in + BIASING_BACKWARD

    IF (methpdic .eq. 1) THEN
       methuse1 = methb
       methuse2 = methf
    ELSE IF (methpdic .eq. 2) THEN
       methuse1 = methf
       methuse2 = methb
    ELSE
       methuse1 = methc
       methuse2 = methc
    END IF 

    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, methuse1, methuse2, -11)
    myLu_diag_hydropressln(1:nlocal) = d2u_diag(1:nlocal,1)

    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ABS(face(1)) == 1 ) THEN 
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF(nloc > 0) THEN
             IF (face(1) == 1) THEN
                myLu_diag_hydropressln(iloc(1:nloc)) = 1.0_pr   !Dirichlet conditions
             ELSE IF (face(1) == -1) THEN
                myLu_diag_hydropressln(iloc(1:nloc)) = du_diag(iloc(1:nloc),1)   !Neumann conditions
             END IF
          END IF
       END IF
    END DO
  END FUNCTION myLu_diag_hydropressln

  FUNCTION myrhs_hydropressln(myrhsin,nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: myrhsin
    REAL (pr), DIMENSION (nlocal,ne_local) :: myrhs_hydropressln
    INTEGER :: i, ii, idim, methc, methf, methb, methuse1, methuse2
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: myg, myr
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u
    REAL (pr) :: Amp_h

    Amp_h = Amp
    IF (pertvol) Amp_h = 0.0_pr

    methc = 1
    methf = 1 + BIASING_FORWARD
    methb = 1 + BIASING_BACKWARD

    IF (methpdic .eq. 1) THEN
       methuse1 = methb
       methuse2 = methf
    ELSE IF (methpdic .eq. 2) THEN
       methuse1 = methf
       methuse2 = methb
    ELSE
       methuse1 = methc
       methuse2 = methc
    END IF 

    DO ii=1,nlocal
       myg   = 0.0_pr
       myr   = 0.0_pr
       DO i=1,Nspec-1
          myr = myr + myYtmp(ii,i)/MW_in(i)
          myg = myg + gr_in(i)*myYtmp(ii,i)
       END DO
       myr = myr + (1.0_pr-SUM(myYtmp(ii,:)))/MW_in(Nspec)  !R
       myg = myg + (1.0_pr-SUM(myYtmp(ii,:)))*gr_in(Nspec)  !g in x-direction
       myrhs_hydropressln(ii,1) = -myg/Fr**2/Tconst/myr/etastuff(ii,2,1)  !rhs = -g/(R T_0 Fr^2)
    END DO
    CALL c_diff_fast (myrhs_hydropressln(1:nlocal,1), du(1,:,:), d2u(1,:,:), jlev, nlocal, methuse2, 10, 1, 1, 1)
    myrhs_hydropressln(1:nlocal,1) = du(1,:,1) + myrhsin(:)
   
    !--Boundary points
    DO ii=1,nlocal
       myg   = 0.0_pr
       myr   = 0.0_pr
       DO i=1,Nspec-1
          myr = myr + myYtmp(ii,i)/MW_in(i)
          myg = myg + gr_in(i)*myYtmp(ii,i)
       END DO
       myr = myr + (1.0_pr-SUM(myYtmp(ii,:)))/MW_in(Nspec)  !R
       myg = myg + (1.0_pr-SUM(myYtmp(ii,:)))*gr_in(Nspec)  !g in x-direction
       du(1,ii,1) = -myg/Fr**2/Tconst/myr/etastuff(ii,2,1)  !rhs = -g/(R T_0 Fr^2)
    END DO
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ABS(face(1)) == 1 ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF(nloc > 0 ) THEN 
             IF (face(1) == 1) THEN
                DO i=1,nloc
                   myrhs_hydropressln(iloc(i),1) = DLOG(Ptop) + pureg1/pureR1/Tconst/Fr**2 * 2.0*Amp_h/nold*DCOS(SUM(x(iloc(i),2:dim)*lams(1:dim-1))) !Dirichlet conditions
                END DO
             ELSE IF (face(1) == -1) THEN
                myrhs_hydropressln(iloc(1:nloc),1) = du(1,iloc(1:nloc),1)
             END IF
          END IF
       END IF
    END DO
  END FUNCTION myrhs_hydropressln

  FUNCTION myLu_hydropressln_d2u (jlev, myu, nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: myu
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_hydropressln_d2u

    INTEGER :: i, ii, meth, methc, idim
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    methc = meth_in

    CALL c_diff_fast (myu(1:nlocal), du(1,:,:), d2u(1,:,:), jlev, nlocal, methc, 11, 1, 1, 1)
    myLu_hydropressln_d2u(1:nlocal) = d2u(1,:,1)

    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ABS(face(1)) == 1 ) THEN 
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF(nloc > 0) THEN
             IF (face(1) == 1) THEN 
                myLu_hydropressln_d2u(iloc(1:nloc)) = myu(iloc(1:nloc))  !Dirichlet conditions
             ELSE IF (face(1) == -1) THEN
                myLu_hydropressln_d2u(iloc(1:nloc)) = du(1,iloc(1:nloc),1)  !Neumann conditions
             END IF
          END IF
       END IF
    END DO
  END FUNCTION myLu_hydropressln_d2u

  FUNCTION myLu_diag_hydropressln_d2u (jlev,  nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_diag_hydropressln_d2u

    INTEGER :: i, ii, methc
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    methc = meth_in

    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, methc, methc, 11)
    myLu_diag_hydropressln_d2u(1:nlocal) = d2u_diag(1:nlocal,1)

    !--Boundary points
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ABS(face(1)) == 1 ) THEN 
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF(nloc > 0) THEN
             IF (face(1) == 1) THEN
                myLu_diag_hydropressln_d2u(iloc(1:nloc)) = 1.0_pr   !Dirichlet conditions
             ELSE IF (face(1) == -1) THEN
                myLu_diag_hydropressln_d2u(iloc(1:nloc)) = du_diag(iloc(1:nloc),1)   !Neumann conditions
             END IF
          END IF
       END IF
    END DO
  END FUNCTION myLu_diag_hydropressln_d2u

  FUNCTION myrhs_hydropressln_d2u(myrhsin,nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: myrhsin
    REAL (pr), DIMENSION (nlocal,ne_local) :: myrhs_hydropressln_d2u
    INTEGER :: i, ii, idim, methc
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: myg, myr
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u
    REAL (pr) :: Amp_h

    Amp_h = Amp
    IF (pertvol) Amp_h = 0.0_pr

    methc = 1

    DO ii=1,nlocal
       myg   = 0.0_pr
       myr   = 0.0_pr
       DO i=1,Nspec-1
          myr = myr + myYtmp(ii,i)/MW_in(i)
          myg = myg + gr_in(i)*myYtmp(ii,i)
       END DO
       myr = myr + (1.0_pr-SUM(myYtmp(ii,:)))/MW_in(Nspec)  !R
       myg = myg + (1.0_pr-SUM(myYtmp(ii,:)))*gr_in(Nspec)  !g in x-direction
       myrhs_hydropressln_d2u(ii,1) = -myg/Fr**2/Tconst/myr/etastuff(ii,2,1)  !rhs = -g/(R T_0 Fr^2)
    END DO
    CALL c_diff_fast (myrhs_hydropressln_d2u(1:nlocal,1), du(1,:,:), d2u(1,:,:), jlev, nlocal, methc, 10, 1, 1, 1)
    myrhs_hydropressln_d2u(1:nlocal,1) = du(1,:,1) + myrhsin
   
    !--Boundary points
    DO ii=1,nlocal
       myg   = 0.0_pr
       myr   = 0.0_pr
       DO i=1,Nspec-1
          myr = myr + myYtmp(ii,i)/MW_in(i)
          myg = myg + gr_in(i)*myYtmp(ii,i)
       END DO
       myr = myr + (1.0_pr-SUM(myYtmp(ii,:)))/MW_in(Nspec)  !R
       myg = myg + (1.0_pr-SUM(myYtmp(ii,:)))*gr_in(Nspec)  !g in x-direction
       du(1,ii,1) = -myg/Fr**2/Tconst/myr/etastuff(ii,2,1)  !rhs = -g/(R T_0 Fr^2)
    END DO
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ABS(face(1)) == 1 ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, jlev, nloc, iloc)
          IF(nloc > 0 ) THEN 
             IF (face(1) == 1) THEN
                DO i=1,nloc
                   myrhs_hydropressln_d2u(iloc(i),1) = DLOG(Ptop) + pureg1/pureR1/Tconst/Fr**2 * 2.0*Amp_h/nold*DCOS(SUM(x(iloc(i),2:dim)*lams(1:dim-1))) !Dirichlet conditions
                END DO
             ELSE IF (face(1) == -1) THEN
                myrhs_hydropressln_d2u(iloc(1:nloc),1) = du(1,iloc(1:nloc),1)
             END IF
          END IF
       END IF
    END DO
  END FUNCTION myrhs_hydropressln_d2u

  FUNCTION myLu_hydropressln_du (jlev, myu, nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: myu
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_hydropressln_du

    INTEGER :: i, ii, ie, meth, methc, methf, methb, methuse, idim, shift
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    methc = meth_in
    methf = meth_in + BIASING_FORWARD
    methb = meth_in + BIASING_BACKWARD

    IF (methpdic .eq. 1) THEN
       methuse = methb
    ELSE IF (methpdic .eq. 2) THEN
       methuse = methf
    ELSE
       methuse = methc
    END IF

    CALL c_diff_fast (myu, du, d2u, jlev, nlocal, methuse, 10, ne_local, 1, ne_local)

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       myLu_hydropressln_du(shift+1:shift+nlocal) = du(ie,1:nlocal,1) !du/dx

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
                myLu_hydropressln_du(shift+iloc(1:nloc)) = myu(shift+iloc(1:nloc))  !Dirichlet conditions
             END IF
          END IF
       END DO
    END DO
  END FUNCTION myLu_hydropressln_du

  FUNCTION myLu_diag_hydropressln_du (jlev,  nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_diag_hydropressln_du

    INTEGER :: i, ii, ie, shift, methc, methf, methb, methuse
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    methc = meth_in
    methf = meth_in + BIASING_FORWARD
    methb = meth_in + BIASING_BACKWARD

    IF (methpdic .eq. 1) THEN
       methuse = methb
    ELSE IF (methpdic .eq. 2) THEN
       methuse = methf
    ELSE
       methuse = methc
    END IF

    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, methuse, methuse, 10)

    DO ie = 1, ne_local
       shift=(ie-1)*nlocal
       myLu_diag_hydropressln_du(shift+1:shift+nlocal) = du_diag(1:nlocal,1)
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
                myLu_diag_hydropressln_du(shift+iloc(1:nloc)) = 1.0_pr   !Dirichlet conditions
             END IF
          END IF
       END DO
    END DO
  END FUNCTION myLu_diag_hydropressln_du

  FUNCTION myrhs_hydropressln_du(myrhsin,nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: myrhsin
    REAL (pr), DIMENSION (nlocal,ne_local) :: myrhs_hydropressln_du
    INTEGER :: i, ii, ie, idim, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr) :: myg, myr
    REAL (pr) :: Amp_h

    Amp_h = Amp
    IF (pertvol) Amp_h = 0.0_pr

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
          myrhs_hydropressln_du(ii,ie) = -myg/Fr**2/Tconst/myr/etastuff(ii,2,1) + myrhsin(ii) !rhs = -g/(R T_0 Fr^2)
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
                DO i=1,nloc
                   myrhs_hydropressln_du(iloc(i),ie) = DLOG(Ptop) + pureg1/pureR1/Tconst/Fr**2 * 2.0*Amp_h/nold*DCOS(SUM(x(iloc(i),2:dim)*lams(1:dim-1))) !Dirichlet conditions
                END DO
             END IF
          END IF
       END DO
    END DO
  END FUNCTION myrhs_hydropressln_du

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
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    denshift=nlocal*(nden-1)
    IF (BCver == 5) CALL c_diff_fast (u_prev_timestep(denshift+1:denshift+nlocal), du_prev, d2u, jlev, nlocal, meth, 10, 1, 1, 1)
    IF (BCver == 6) CALL c_diff_fast (u_prev_timestep(denshift+1:denshift+nlocal), du_prev, d2u, jlev, nlocal, meth, 10, 1, 1, 1)
    IF (BCver == 8) CALL c_diff_fast (u_prev_timestep(denshift+1:denshift+nlocal), du_prev, d2u, jlev, nlocal, meth, 10, 1, 1, 1)

    !BC for both 2D and 3D cases

    !if Neuman BC are used, need to call 
    CALL c_diff_fast (u, du, d2u, jlev, nlocal, meth, 10, ne_local, 1, ne_local)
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
                IF( face(1) == 1  ) THEN
                 IF (BCver == 1) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 2) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 3) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0top*drho0top
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0top*drho0top &
                                             + e0top*(drho0top/rho0top*u(denshift+iloc(1:nloc)) - du(nden,iloc(1:nloc),1))
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0top*drho0top &
                                             + Y0top*(drho0top/rho0top*u(denshift+iloc(1:nloc)) - du(nden,iloc(1:nloc),1))
                   END IF
                 ELSE IF (BCver == 4) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0top*drho0top
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0top*drho0top
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0top*drho0top
                   END IF
                 ELSE IF (BCver == 5) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1) &
                                             + u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc)) * &
                                             ( du_prev(1,iloc(1:nloc),1)*u(denshift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc)) - du(nden,iloc(1:nloc),1))
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1) &
                                             + u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc)) * &
                                             ( du_prev(1,iloc(1:nloc),1)*u(denshift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc)) - du(nden,iloc(1:nloc),1))
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1) &
                                             + u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc)) * &
                                             ( du_prev(1,iloc(1:nloc),1)*u(denshift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc)) - du(nden,iloc(1:nloc),1))
                   END IF
                 ELSE IF (BCver == 6) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   END IF
                 ELSE IF (BCver == 7) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0top*drho0top
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0top*drho0top
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0top*drho0top
                   END IF
                 ELSE IF (BCver == 8) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   END IF
                 ELSE IF (BCver == 9) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 10) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 0) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   END IF
                 ELSE
                 END IF
                ELSE IF( face(1) == -1  ) THEN
                 IF (BCver == 1) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 2) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 3) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0bot*drho0bot
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0bot*drho0bot &
                                             + e0bot*(drho0bot/rho0bot*u(denshift+iloc(1:nloc)) - du(nden,iloc(1:nloc),1))
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0bot*drho0bot &
                                             + Y0bot*(drho0bot/rho0bot*u(denshift+iloc(1:nloc)) - du(nden,iloc(1:nloc),1))
                   END IF
                 ELSE IF (BCver == 4) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0bot*drho0bot
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0bot*drho0bot
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0bot*drho0bot
                   END IF
                 ELSE IF (BCver == 5) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1) &
                                             + u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc)) * &
                                             ( du_prev(1,iloc(1:nloc),1)*u(denshift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc)) - du(nden,iloc(1:nloc),1))
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1) &
                                             + u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc)) * &
                                             ( du_prev(1,iloc(1:nloc),1)*u(denshift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc)) - du(nden,iloc(1:nloc),1))
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1) &
                                             + u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc)) * &
                                             ( du_prev(1,iloc(1:nloc),1)*u(denshift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc)) - du(nden,iloc(1:nloc),1))
                   END IF
                 ELSE IF (BCver == 6) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   END IF
                 ELSE IF (BCver == 7) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0bot*drho0bot
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0bot*drho0bot
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/rho0bot*drho0bot
                   END IF
                 ELSE IF (BCver == 8) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1) - u(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   END IF
                 ELSE IF (BCver == 9) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 10) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = du(ie,iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 0) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   END IF
                 ELSE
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

    INTEGER :: ie, i, ii, shift, denshift

    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag  !uncomment if Neuman BC are used
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev, d2u
    INTEGER, PARAMETER :: methprev=1

    !BC for both 2D and 3D cases

    denshift = nlocal*(nden-1)

    IF (BCver == 5) CALL c_diff_fast (u_prev_timestep(denshift+1:denshift+nlocal), du_prev, d2u, jlev, nlocal, meth, 10, 1, 1, 1)
    IF (BCver == 6) CALL c_diff_fast (u_prev_timestep(denshift+1:denshift+nlocal), du_prev, d2u, jlev, nlocal, meth, 10, 1, 1, 1)
    IF (BCver == 8) CALL c_diff_fast (u_prev_timestep(denshift+1:denshift+nlocal), du_prev, d2u, jlev, nlocal, meth, 10, 1, 1, 1)

    !if Neuman BC are used, need to call 
    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, meth, meth, 10)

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
                IF( face(1) == 1  ) THEN 
                 IF (BCver == 1) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 2) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 3) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0top/rho0top 
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0top/rho0top 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0top/rho0top 
                   END IF
                 ELSE IF (BCver == 4) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0top/rho0top 
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0top/rho0top 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0top/rho0top 
                   END IF
                 ELSE IF (BCver == 5) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   END IF
                 ELSE IF (BCver == 6) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   END IF
                 ELSE IF (BCver == 7) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0top/rho0top 
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0top/rho0top 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0top/rho0top 
                   END IF
                 ELSE IF (BCver == 8) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   END IF
                 ELSE IF (BCver == 9) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 10) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 0) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                 ELSE
                 END IF
                ELSE IF( face(1) == -1  ) THEN 
                 IF (BCver == 1) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 2) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 3) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0bot/rho0bot 
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0bot/rho0bot 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0bot/rho0bot 
                   END IF
                 ELSE IF (BCver == 4) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0bot/rho0bot 
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0bot/rho0bot 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0bot/rho0bot 
                   END IF
                 ELSE IF (BCver == 5) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   END IF
                 ELSE IF (BCver == 6) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   END IF
                 ELSE IF (BCver == 7) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0bot/rho0bot
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0bot/rho0bot
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - drho0bot/rho0bot 
                   END IF
                 ELSE IF (BCver == 8) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)/u_prev_timestep(denshift+iloc(1:nloc))
                   END IF
                 ELSE IF (BCver == 9) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 10) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = du_diag(iloc(1:nloc),1)  !Neuman conditions
                   END IF
                 ELSE IF (BCver == 0) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                 ELSE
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

    INTEGER :: ie, i, ii, shift, denshift
    INTEGER, PARAMETER ::  meth=1
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: duall, d2uall
    REAL (pr), DIMENSION (1,nlocal,dim) :: du_prev, du, d2u  

    denshift=nlocal*(nden-1)
    IF (BCver == 4)  CALL c_diff_fast (u(:,nden), du, d2u, jlev, nlocal, meth, 10, 1, 1, 1)
    IF (BCver == 6)  CALL c_diff_fast (u(:,nden), du, d2u, jlev, nlocal, meth, 10, 1, 1, 1)
    IF (BCver == 10) CALL c_diff_fast (u_prev_timestep, duall, d2uall, jlev, nlocal, meth, 10, ne_local, 1, ne_local)
    IF (BCver == 6)  CALL c_diff_fast (u_prev_timestep(denshift+1:denshift+nlocal), du_prev, d2u, jlev, nlocal, meth, 10, 1, 1, 1)
    IF (BCver == 9)  CALL c_diff_fast (u_prev_timestep(denshift+1:denshift+nlocal), du_prev, d2u, jlev, nlocal, meth, 10, 1, 1, 1)
    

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
                IF( face(1) == 1  ) THEN              
                 IF (BCver == 1) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                 ELSE IF (BCver == 2) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = rhoetopBC 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = rhoYtopBC(ie+1-nspc(1)) 
                   END IF
                 ELSE IF (BCver == 3) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                 ELSE IF (BCver == 4) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = e0top*(du(1,iloc(1:nloc),1)-drho0top/rho0top*u(iloc(1:nloc),nden))
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = Y0top(ie+1-nspc(1))*(du(1,iloc(1:nloc),1)-drho0top/rho0top*u(iloc(1:nloc),nden))
                   END IF
                 ELSE IF (BCver == 5) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                 ELSE IF (BCver == 6) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*  &
                                               (du(1,iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)*u(iloc(1:nloc),nden)/u_prev_timestep(denshift+iloc(1:nloc)))
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*  &
                                               (du(1,iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)*u(iloc(1:nloc),nden)/u_prev_timestep(denshift+iloc(1:nloc)))
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*  &
                                               (du(1,iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)*u(iloc(1:nloc),nden)/u_prev_timestep(denshift+iloc(1:nloc)))
                   END IF
                 ELSE IF (BCver == 7) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                 ELSE IF (BCver == 8) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                 ELSE IF (BCver == 9) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   END IF
                 ELSE IF (BCver == 10) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = duall(ie,iloc(1:nloc),1)
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = duall(ie,iloc(1:nloc),1)
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = duall(ie,iloc(1:nloc),1)
                   END IF
                 ELSE IF (BCver == 0) THEN 
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = rhoetop 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = rhoYtop(ie+1-nspc(1))
                   END IF
                 ELSE
                 END IF
                ELSE IF( face(1) == -1  ) THEN              
                 IF (BCver == 1) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                 ELSE IF (BCver == 2) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = rhoebotBC 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = rhoYbotBC(ie+1-nspc(1)) 
                   END IF
                 ELSE IF (BCver == 3) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                 ELSE IF (BCver == 4) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = e0bot*(du(1,iloc(1:nloc),1)-drho0bot/rho0bot*u(iloc(1:nloc),nden))
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = Y0bot(ie+1-nspc(1))*(du(1,iloc(1:nloc),1)-drho0bot/rho0bot*u(iloc(1:nloc),nden))
                   END IF
                 ELSE IF (BCver == 5) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                 ELSE IF (BCver == 6) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*  &
                                               (du(1,iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)*u(iloc(1:nloc),nden)/u_prev_timestep(denshift+iloc(1:nloc)))
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*  &
                                               (du(1,iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)*u(iloc(1:nloc),nden)/u_prev_timestep(denshift+iloc(1:nloc)))
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*  &
                                               (du(1,iloc(1:nloc),1) - du_prev(1,iloc(1:nloc),1)*u(iloc(1:nloc),nden)/u_prev_timestep(denshift+iloc(1:nloc)))
                   END IF
                 ELSE IF (BCver == 7) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                 ELSE IF (BCver == 8) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                 ELSE IF (BCver == 9) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = u_prev_timestep(shift+iloc(1:nloc))/u_prev_timestep(denshift+iloc(1:nloc))*du_prev(1,iloc(1:nloc),1)
                   END IF
                 ELSE IF (BCver == 10) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = duall(ie,iloc(1:nloc),1)
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = duall(ie,iloc(1:nloc),1)
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = duall(ie,iloc(1:nloc),1)
                   END IF
                 ELSE IF (BCver == 0) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = rhoebot 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = rhoYbot(ie+1-nspc(1))
                   END IF
                 ELSE
                 END IF
                END IF
             END IF
          END IF
       END DO
    END DO
  END SUBROUTINE user_algebraic_BC_rhs

  SUBROUTINE user_evolutionary_LODI_BC_rhs (myrhs_loc, myu_loc, myne_loc, mynloc, myjl, mymeth)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: myrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc

    INTEGER :: ie, i, ii, shift, jj
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION (:),     ALLOCATABLE :: temprhs_loc
    REAL (pr), DIMENSION (:,:),   ALLOCATABLE :: pres
    REAL (pr), DIMENSION (:,:,:), ALLOCATABLE :: dmyu_loc, d2myu_loc
    REAL (pr), DIMENSION (:,:),   ALLOCATABLE :: charI,charX
    REAL (pr) :: cp, R, curY, faceval
    INTEGER :: l, nstp, locnvar, faceint

    locnvar=dim+Nspec+1    

    IF (ALLOCATED(temprhs_loc)) DEALLOCATE(temprhs_loc)
    ALLOCATE(temprhs_loc(myne_loc*mynloc))
    CALL internal_rhs(temprhs_loc,myu_loc,1)
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                DO jj=1,myne_loc
                   myrhs_loc((jj-1)*mynloc+iloc(1:nloc)) = temprhs_loc((jj-1)*mynloc+iloc(1:nloc))  !from internal_rhs
                END DO
             END IF
          END IF
       END IF
    END DO
    IF (ALLOCATED(temprhs_loc)) DEALLOCATE(temprhs_loc) 

    IF (ALLOCATED(pres)) DEALLOCATE(pres) 
    IF (ALLOCATED(dmyu_loc)) DEALLOCATE(dmyu_loc) 
    IF (ALLOCATED(d2myu_loc)) DEALLOCATE(d2myu_loc) 
    ALLOCATE(pres(mynloc,locnvar),dmyu_loc(locnvar,mynloc,dim),d2myu_loc(locnvar,mynloc,dim))

    DO nstp=1,mynloc
       curY=1.0_pr-SUM(myu_loc(nstp,nspc(1):nspc(Nspec-1)))/myu_loc(nstp,nden) !Y_Nspec
       cp = curY*cp_in(Nspec)
       R = curY/MW_in(Nspec)
       DO l=1,Nspec-1
          cp = cp + myu_loc(nstp,nspc(l))/myu_loc(nstp,nden)*cp_in(l)  !cp
          R  = R  + myu_loc(nstp,nspc(l))/myu_loc(nstp,nden)/MW_in(l)  !R
       END DO
       pres(nstp,1) = (myu_loc(nstp,neng)-0.5_pr*SUM(myu_loc(nstp,nvel(1):nvel(dim))**2)/myu_loc(nstp,nden))/(cp/R-1.0_pr)  !1: pressure
    END DO
    DO i=1,dim
       pres(:,1+i) = myu_loc(:,nvel(i))/myu_loc(:,nden)  !2--dim+1: u,v(,w)
    END DO
    DO i=1,Nspec-1
       pres(:,dim+1+i) = myu_loc(:,nspc(i))/myu_loc(:,nden)  !dim+2--dim+Nspec: Y_l
    END DO 
    pres(:,locnvar) = myu_loc(:,nden) !dim+Nspec+1: rho

    CALL c_diff_fast(pres(:,1:locnvar), dmyu_loc(1:locnvar,:,:), d2myu_loc(1:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar, 1, locnvar) 

    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                IF (ALLOCATED(charI)) DEALLOCATE(charI)
                IF (ALLOCATED(charX)) DEALLOCATE(charX)
                ALLOCATE(charI(nloc,locnvar),charX(nloc,locnvar))

                faceval=REAL(face(1),pr)
                faceint=(3-face(1))/2

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1)))/myu_loc(iloc(1:nloc),nden) !Y_Nspec
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)*cp_in(l)  !cp
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)/MW_in(l)  !R
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma=cp/(cp-R)
                d2myu_loc(1,iloc(1:nloc),2) = SQRT(d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),1)/myu_loc(iloc(1:nloc),nden))  !c=SQRT(gamma*P/rho)
                
                charI(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres(iloc(1:nloc),2))*(d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1)) 
                       !u*(c^2*drho/dx - dp/dx)
                DO ii=3,dim+Nspec
                   charI(1:nloc,ii) = faceval*MAX(0.0_pr,faceval*pres(iloc(1:nloc),2))*dmyu_loc(ii,iloc(1:nloc),1)
                END DO
                charI(1:nloc,locnvar) = faceval*MAX(0.0_pr,faceval*(pres(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * &
                              (dmyu_loc(1,iloc(1:nloc),1) + myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)
                charI(1:nloc,1)       = faceval*MAX(0.0_pr,faceval*(pres(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * &
                              (dmyu_loc(1,iloc(1:nloc),1) - myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u-c)*(dp/dx-rho*c*du/dx)

                IF (pertchar) THEN   
                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + faceval*MAX(0.0_pr,faceval*(pres(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * rhoYg(faceint)
                   charI(1:nloc,1)       = charI(1:nloc,1)       + faceval*MAX(0.0_pr,faceval*(pres(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * rhoYg(faceint)
                   charI(1:nloc,2)       = charI(1:nloc,2)       - faceval*MAX(0.0_pr,faceval*pres(iloc(1:nloc),2))*(d2myu_loc(1,iloc(1:nloc),2)**2*drho0(faceint) + rhoYg(faceint))
                END IF

                IF (PLpinf) THEN
                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (1.0_pr-SIGN(1.0_pr,faceval* (pres(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres(iloc(1:nloc),1) - P0(faceint) )
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres(iloc(1:nloc),1) - P0(faceint) )
                END IF

                charX(1:nloc,1) = 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*(charI(1:nloc,1)+charI(1:nloc,locnvar)+2.0_pr*charI(1:nloc,2))
                charX(1:nloc,2) = 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)/myu_loc(iloc(1:nloc),nden)*(charI(1:nloc,locnvar)-charI(1:nloc,1))
                DO ii=3,dim+Nspec
                   charX(1:nloc,ii) = charI(1:nloc,ii)
                END DO
                charX(1:nloc,locnvar) = 0.5_pr*(charI(1:nloc,locnvar)+charI(1:nloc,1))

                IF (pertchar) THEN   
                   charX(1:nloc,1)       = charX(1:nloc,1)       + pres(iloc(1:nloc),2)*drho0(faceint)
                   charX(1:nloc,2)       = charX(1:nloc,2)       - rhoYg(faceint)/myu_loc(iloc(1:nloc),nden)
                   charX(1:nloc,locnvar) = charX(1:nloc,locnvar) - rhoYg(faceint)*pres(iloc(1:nloc),2)
                END IF

                myrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = myrhs_loc((nden-1)*mynloc+iloc(1:nloc)) - charX(1:nloc,1)
                DO ii=nvel(1),nvel(dim)
                   myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) - pres(iloc(1:nloc),ii-nvel(1)+2)*charX(1:nloc,1) &
                                                                                                 - myu_loc(iloc(1:nloc),nden)*charX(1:nloc,ii-nvel(1)+2)
                END DO
                myrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = myrhs_loc((neng-1)*mynloc+iloc(1:nloc)) - 0.5_pr*SUM(pres(iloc(1:nloc),2:dim+1)**2,DIM=2)*charX(1:nloc,1) &
                             - SUM(myu_loc(iloc(1:nloc),nvel(1):nvel(dim))*charX(1:nloc,2:dim+1),DIM=2) - 1.0_pr/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr)*charX(1:nloc,locnvar) 
                DO ii=nspc(1),nspc(Nspec-1)
                   myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) - pres(iloc(1:nloc),ii-nspc(1)+dim+2)*charX(1:nloc,1) &
                                                                                                 - myu_loc(iloc(1:nloc),nden)*charX(1:nloc,ii-nspc(1)+dim+2)
                END DO
                IF (ALLOCATED(charI)) DEALLOCATE(charI)
                IF (ALLOCATED(charX)) DEALLOCATE(charX) 
             END IF
          END IF
       END IF
    END DO
    IF (ALLOCATED(pres)) DEALLOCATE(pres) 
    IF (ALLOCATED(dmyu_loc)) DEALLOCATE(dmyu_loc) 
    IF (ALLOCATED(d2myu_loc)) DEALLOCATE(d2myu_loc) 
  END SUBROUTINE user_evolutionary_LODI_BC_rhs 

  SUBROUTINE user_evolutionary_LODI_BC_Drhs (Dmyrhs_loc, myu_loc, myu_loc_prev, myne_loc, mynloc, myjl, mymeth)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Dmyrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc, myu_loc_prev

    INTEGER :: ie, i, ii, shift, jj
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION (:),     ALLOCATABLE :: tempDrhs_loc
    REAL (pr), DIMENSION (:,:),   ALLOCATABLE :: pres, pres_prev
    REAL (pr), DIMENSION (:,:,:), ALLOCATABLE :: dmyu_loc, d2myu_loc
    REAL (pr), DIMENSION (:,:),   ALLOCATABLE :: charI, charX, charI_prev, charX_prev
    
    REAL (pr) :: cp, R, curY, cp_prev, R_prev, curY_prev, faceval
    INTEGER :: l, nstp, locnvar, faceint

    locnvar=dim+Nspec+1    

    IF (ALLOCATED(tempDrhs_loc)) DEALLOCATE(tempDrhs_loc)
    ALLOCATE(tempDrhs_loc(myne_loc*mynloc))
    CALL internal_Drhs(tempDrhs_loc,myu_loc,myu_loc_prev,mymeth,1)
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                DO jj=1,myne_loc
                   Dmyrhs_loc((jj-1)*mynloc+iloc(1:nloc)) = tempDrhs_loc((jj-1)*mynloc+iloc(1:nloc))  !from internal_Drhs
                END DO
             END IF
          END IF
       END IF
    END DO
    IF (ALLOCATED(tempDrhs_loc)) DEALLOCATE(tempDrhs_loc) 

    IF (ALLOCATED(pres)) DEALLOCATE(pres) 
    IF (ALLOCATED(pres_prev)) DEALLOCATE(pres_prev) 
    IF (ALLOCATED(dmyu_loc)) DEALLOCATE(dmyu_loc) 
    IF (ALLOCATED(d2myu_loc)) DEALLOCATE(d2myu_loc) 
    ALLOCATE(pres(mynloc,locnvar),pres_prev(mynloc,locnvar),dmyu_loc(locnvar,mynloc,dim),d2myu_loc(locnvar,mynloc,dim))

    DO nstp=1,mynloc
       curY_prev=1.0_pr-SUM(myu_loc_prev(nstp,nspc(1):nspc(Nspec-1)))/myu_loc_prev(nstp,nden) !Y0_Nspec
       curY=(-SUM(myu_loc(nstp,nspc(1):nspc(Nspec-1)))-curY_prev*myu_loc(nstp,nden))/myu_loc_prev(nstp,nden) !Y'_Nspec
       R  = curY/MW_in(Nspec)  !R'_Nspec
       cp = curY*cp_in(Nspec)  !cp'_Nspec
       cp_prev = curY_prev*cp_in(Nspec) 
       R_prev  = curY_prev/MW_in(Nspec)
       DO l=1,Nspec-1
          cp = cp + (myu_loc(nstp,nspc(l))-myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)*myu_loc(nstp,nden))/myu_loc_prev(nstp,nden)*cp_in(l)  !cp'
          R  = R  + (myu_loc(nstp,nspc(l))-myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)*myu_loc(nstp,nden))/myu_loc_prev(nstp,nden)/MW_in(l)  !R'
          cp_prev = cp_prev + myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)*cp_in(l)  !cp0
          R_prev  = R_prev  + myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)/MW_in(l)  !R0
       END DO
       pres_prev(nstp,1) = (myu_loc_prev(nstp,neng)-0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden))/(cp_prev/R_prev-1.0_pr)  !pressure
       pres(nstp,1) = (myu_loc_prev(nstp,neng)-0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden))*(cp_prev*R-cp*R_prev)/(cp_prev-R_prev)**2 +  &
                (myu_loc(nstp,neng)+0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden)**2*myu_loc(nstp,nden) -  &
                 SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))*myu_loc(nstp,nvel(1):nvel(dim)))/myu_loc_prev(nstp,nden) ) /  &
                (cp_prev/R_prev-1.0_pr)
    END DO
    DO i=1,dim
       pres_prev(:,1+i) = myu_loc_prev(:,nvel(i))/myu_loc_prev(:,nden)  !u0
       pres(:,1+i) = (myu_loc(:,nvel(i)) - myu_loc_prev(:,nvel(i))*myu_loc(:,nden)/myu_loc_prev(:,nden) )/myu_loc_prev(:,nden) !u'
    END DO
    DO i=1,Nspec-1
       pres_prev(:,dim+1+i) = myu_loc_prev(:,nspc(i))/myu_loc_prev(:,nden)  !Y0
       pres(:,dim+1+i) = (myu_loc(:,nspc(i)) - myu_loc_prev(:,nspc(i))*myu_loc(:,nden)/myu_loc_prev(:,nden) )/myu_loc_prev(:,nden) !Y'
    END DO 
    pres_prev(:,locnvar) = myu_loc_prev(:,nden) !rho0
    pres(:,locnvar) = myu_loc(:,nden) !rho'
 
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                IF (ALLOCATED(charI)) DEALLOCATE(charI)
                IF (ALLOCATED(charX)) DEALLOCATE(charX)
                IF (ALLOCATED(charI_prev)) DEALLOCATE(charI_prev)
                IF (ALLOCATED(charX_prev)) DEALLOCATE(charX_prev)
                ALLOCATE(charI(nloc,locnvar),charX(nloc,locnvar),charI_prev(nloc,locnvar),charX_prev(nloc,locnvar))

                faceval=REAL(face(1),pr)
                faceint=(3-face(1))/2

                CALL c_diff_fast(pres(:,1:locnvar), dmyu_loc(1:locnvar,:,:), d2myu_loc(1:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar, 1, locnvar) 

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)))/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = SQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0) 

                charI(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2)) * &
                                       (d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1))
                DO ii=3,dim+Nspec
                   charI(1:nloc,ii) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2)) * dmyu_loc(ii,iloc(1:nloc),1)
                END DO
                charI(1:nloc,locnvar) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * &
                                              (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) 
                charI(1:nloc,1) =       faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * &
                                              (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) 

                CALL c_diff_fast(pres_prev(:,1:locnvar), dmyu_loc(1:locnvar,:,:), d2myu_loc(1:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar, 1, locnvar) 

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)))/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = SQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)
 
                dmyu_loc(2,iloc(1:nloc),2) = (-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1))) - (myu_loc_prev(iloc(1:nloc),nden)-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)))) & 
                                             /myu_loc_prev(iloc(1:nloc),nden)*myu_loc(iloc(1:nloc),nden) )/myu_loc_prev(iloc(1:nloc),nden)  !Y'_Nspec
                dmyu_loc(1,iloc(1:nloc),2) = dmyu_loc(2,iloc(1:nloc),2)*cp_in(Nspec) !cp'_Nspec
                dmyu_loc(2,iloc(1:nloc),2) = dmyu_loc(2,iloc(1:nloc),2)/MW_in(Nspec) !R'_Nspec
                DO l=1,Nspec-1
                   dmyu_loc(1,iloc(1:nloc),2)  = dmyu_loc(1,iloc(1:nloc),2)  + (myu_loc(iloc(1:nloc),nspc(l)) - &
                                 myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*myu_loc(iloc(1:nloc),nden))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp'
                   dmyu_loc(2,iloc(1:nloc),2)  = dmyu_loc(2,iloc(1:nloc),2)  + (myu_loc(iloc(1:nloc),nspc(l)) - &
                                 myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*myu_loc(iloc(1:nloc),nden))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R'
                END DO
                dmyu_loc(1,iloc(1:nloc),2) = (d2myu_loc(2,iloc(1:nloc),1)*dmyu_loc(2,iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),2)) / &
                                             (d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))**2  !gamma'=(cp0*R'-cp'*R0)/(cp0-R0)^2
                dmyu_loc(2,iloc(1:nloc),2) = 0.5_pr/SQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden)) * &
                        (d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),1)+dmyu_loc(1,iloc(1:nloc),2)*pres_prev(iloc(1:nloc),1))/myu_loc_prev(iloc(1:nloc),nden) - &
                        d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden)**2*myu_loc(iloc(1:nloc),nden)  !c'=1/2/SQRT(gamma0*P0/rho0)*(gamma*P/rho)'

                charI_prev(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*(d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1)) 
                        !u*(c^2*drho/dx - dp/dx)
                DO ii=3,dim+Nspec
                   charI_prev(1:nloc,ii) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*dmyu_loc(ii,iloc(1:nloc),1)
                END DO
                charI_prev(1:nloc,locnvar) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * &
                           (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)
                charI_prev(1:nloc,1) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * &
                           (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u-c)*(dp/dx-rho*c*du/dx)

                IF (pertchar) THEN   
                   charI_prev(1:nloc,locnvar) = charI_prev(1:nloc,locnvar) + faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * rhoYg(faceint)
                   charI_prev(1:nloc,1)       = charI_prev(1:nloc,1)       + faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * rhoYg(faceint)
                   charI_prev(1:nloc,2)       = charI_prev(1:nloc,2)       - faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*(d2myu_loc(1,iloc(1:nloc),2)**2*drho0(faceint) + rhoYg(faceint))
                END IF

                charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * pres(iloc(1:nloc),2) * &
                                        (d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1)) !u*(c^2*drho/dx - dp/dx)
                DO ii=3,dim+Nspec
                   charI(1:nloc,ii) = charI(1:nloc,ii) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * pres(iloc(1:nloc),2)*dmyu_loc(ii,iloc(1:nloc),1)
                END DO
                charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                                                           (pres(iloc(1:nloc),2) + dmyu_loc(2,iloc(1:nloc),2)) * &
                           (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)
                charI(1:nloc,1) = charI(1:nloc,1) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                                              (pres(iloc(1:nloc),2) -  dmyu_loc(2,iloc(1:nloc),2)) * &
                           (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u-c)*(dp/dx-rho*c*du/dx)
                charI(1:nloc,2) = charI(1:nloc,2) + faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2)) * &
                              2.0_pr*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),2)*dmyu_loc(locnvar,iloc(1:nloc),1)

                charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * dmyu_loc(2,iloc(1:nloc),1) * &
                           (myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)+myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(2,iloc(1:nloc),2)) 
                charI(1:nloc,1)       = charI(1:nloc,1)       - faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * dmyu_loc(2,iloc(1:nloc),1) * &
                           (myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)+myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(2,iloc(1:nloc),2)) 

                IF (pertchar) THEN   
                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                                                             (pres(iloc(1:nloc),2) +  dmyu_loc(2,iloc(1:nloc),2)) * rhoYg(faceint)
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                                                             (pres(iloc(1:nloc),2) -  dmyu_loc(2,iloc(1:nloc),2)) * rhoYg(faceint)
                   charI(1:nloc,2)       = charI(1:nloc,2)       + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                                                ( -pres(iloc(1:nloc),2)*(d2myu_loc(1,iloc(1:nloc),2)**2*drho0(faceint) + rhoYg(faceint)) &
                                                                  -pres_prev(iloc(1:nloc),2)*2.0_pr*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),2)*drho0(faceint) )
                END IF

                IF (PLpinf) THEN
                   charI_prev(1:nloc,locnvar) = charI_prev(1:nloc,locnvar) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )
                   charI_prev(1:nloc,1)       = charI_prev(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )

                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (dmyu_loc(2,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(1,iloc(1:nloc),2)*pres(iloc(1:nloc),1))
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (dmyu_loc(2,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(1,iloc(1:nloc),2)*pres(iloc(1:nloc),1))
                END IF

                charX_prev(1:nloc,1) = 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*(charI_prev(1:nloc,1)+charI_prev(1:nloc,locnvar)+2.0_pr*charI_prev(1:nloc,2))
                charX_prev(1:nloc,2) = 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden)*(charI_prev(1:nloc,locnvar)-charI_prev(1:nloc,1))
                DO ii=3,dim+Nspec
                   charX_prev(1:nloc,ii) = charI_prev(1:nloc,ii)
                END DO
                charX_prev(1:nloc,locnvar) = 0.5_pr*(charI_prev(1:nloc,locnvar)+charI_prev(1:nloc,1))

                IF (pertchar) THEN   
                   charX_prev(1:nloc,1)       = charX_prev(1:nloc,1)       + pres_prev(iloc(1:nloc),2)*drho0(faceint)
                   charX_prev(1:nloc,2)       = charX_prev(1:nloc,2)       - rhoYg(faceint)/myu_loc_prev(iloc(1:nloc),nden)
                   charX_prev(1:nloc,locnvar) = charX_prev(1:nloc,locnvar) - rhoYg(faceint)*pres_prev(iloc(1:nloc),2)
                END IF

                charX(1:nloc,1) = 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*(charI(1:nloc,1)+charI(1:nloc,locnvar)+2.0_pr*charI(1:nloc,2)) &
                                  - charX_prev(1:nloc,1)*2.0_pr*dmyu_loc(2,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)
                charX(1:nloc,2) = 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden) * &
                       (charI(1:nloc,locnvar) - charI(1:nloc,1) - (myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden) + dmyu_loc(2,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)) * &
                       (charI_prev(1:nloc,locnvar)-charI_prev(1:nloc,1)))
                DO ii=3,dim+Nspec
                   charX(1:nloc,ii) = charI(1:nloc,ii)
                END DO
                charX(1:nloc,locnvar) = 0.5_pr*(charI(1:nloc,locnvar)+charI(1:nloc,1))

                IF (pertchar) THEN   
                   charX(1:nloc,1)       = charX(1:nloc,1)       + pres(iloc(1:nloc),2)*drho0(faceint)
                   charX(1:nloc,2)       = charX(1:nloc,2)       - rhoYg(faceint)/myu_loc_prev(iloc(1:nloc),nden)**2*myu_loc(iloc(1:nloc),nden)
                   charX(1:nloc,locnvar) = charX(1:nloc,locnvar) - rhoYg(faceint)*pres(iloc(1:nloc),2)
                END IF

                Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) - charX(1:nloc,1)
                DO ii=nvel(1),nvel(dim)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc))  & 
                                                            - pres_prev(iloc(1:nloc),ii-nvel(1)+2)*charX(1:nloc,1) - pres(iloc(1:nloc),ii-nvel(1)+2)*charX_prev(1:nloc,1) &
                                                            - myu_loc_prev(iloc(1:nloc),nden)*charX(1:nloc,ii-nvel(1)+2) - myu_loc(iloc(1:nloc),nden)*charX_prev(1:nloc,ii-nvel(1)+2)
                END DO
                Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) &
                      - 0.5_pr*SUM(pres_prev(iloc(1:nloc),2:dim+1)**2,DIM=2)*charX(1:nloc,1) - SUM(pres_prev(iloc(1:nloc),2:dim+1)*pres_prev(iloc(1:nloc),2:dim+1),DIM=2)*charX_prev(1:nloc,1) &
                      - SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))*charX(1:nloc,2:dim+1),DIM=2) - SUM(myu_loc(iloc(1:nloc),nvel(1):nvel(dim))*charX_prev(1:nloc,2:dim+1),DIM=2) &
                      - 1.0_pr/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr)*(charX(1:nloc,locnvar) - dmyu_loc(1,iloc(1:nloc),2)/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr)*charX_prev(1:nloc,locnvar)) 
                DO ii=nspc(1),nspc(Nspec-1)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc))  & 
                                                            - pres_prev(iloc(1:nloc),ii-nspc(1)+dim+2)*charX(1:nloc,1) - pres(iloc(1:nloc),ii-nspc(1)+dim+2)*charX_prev(1:nloc,1) &
                                                            - myu_loc_prev(iloc(1:nloc),nden)*charX(1:nloc,ii-nspc(1)+dim+2) - myu_loc(iloc(1:nloc),nden)*charX_prev(1:nloc,ii-nspc(1)+dim+2)
                END DO

                IF (ALLOCATED(charI)) DEALLOCATE(charI)
                IF (ALLOCATED(charX)) DEALLOCATE(charX)
                IF (ALLOCATED(charI_prev)) DEALLOCATE(charI_prev)
                IF (ALLOCATED(charX_prev)) DEALLOCATE(charX_prev)
             END IF
          END IF
       END IF
    END DO

    IF (ALLOCATED(pres)) DEALLOCATE(pres) 
    IF (ALLOCATED(pres_prev)) DEALLOCATE(pres_prev) 
    IF (ALLOCATED(dmyu_loc)) DEALLOCATE(dmyu_loc) 
    IF (ALLOCATED(d2myu_loc)) DEALLOCATE(d2myu_loc) 
  END SUBROUTINE user_evolutionary_LODI_BC_Drhs 

  SUBROUTINE user_evolutionary_LODI_BC_Drhs_diag (Drhs_diag_local, myu_loc_prev, myne_loc, mynloc, myjl, mymeth)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Drhs_diag_local
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc_prev

    INTEGER :: ie, i, ii, shift, jj
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION (:),     ALLOCATABLE :: tempdiag_loc
    REAL (pr), DIMENSION (:,:),   ALLOCATABLE :: charI, charX, charI_prev, charX_prev
    REAL (pr), DIMENSION (mynloc,dim) :: du_diag_local, d2u_diag_local
    REAL (pr), DIMENSION (mynloc,3):: pres_prev
    REAL (pr), DIMENSION (3,mynloc,dim) :: dmyu_loc, d2myu_loc
    REAL (pr) :: cp_prev, R_prev, curY_prev, faceval
    INTEGER :: l, nstp, faceint

    IF (ALLOCATED(tempdiag_loc)) DEALLOCATE(tempdiag_loc)
    ALLOCATE(tempdiag_loc(myne_loc*mynloc))
    CALL internal_Drhs_diag(tempdiag_loc,myu_loc_prev,mymeth,1)
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                DO jj=1,myne_loc
                   Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = tempdiag_loc((jj-1)*mynloc+iloc(1:nloc))  !from internal_Drhs_diag
                END DO
             END IF
          END IF
       END IF
    END DO
    IF (ALLOCATED(tempdiag_loc)) DEALLOCATE(tempdiag_loc) 

    CALL c_diff_diag(du_diag_local, d2u_diag_local, j_lev, mynloc, mymeth, mymeth, 10)

    DO nstp=1,mynloc
       curY_prev=1.0_pr-SUM(myu_loc_prev(nstp,nspc(1):nspc(Nspec-1)))/myu_loc_prev(nstp,nden) !Y0_Nspec
       cp_prev = curY_prev*cp_in(Nspec)
       R_prev  = curY_prev/MW_in(Nspec)
       DO l=1,Nspec-1
          cp_prev = cp_prev + myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)*cp_in(l)  !cp0
          R_prev  = R_prev  + myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)/MW_in(l)  !R0
       END DO
       pres_prev(nstp,1) = (myu_loc_prev(nstp,neng)-0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden))/(cp_prev/R_prev-1.0_pr)  !pressure
    END DO
    pres_prev(:,2) = myu_loc_prev(:,nvel(1))/myu_loc_prev(:,nden)  !u0
    pres_prev(:,3) = myu_loc_prev(:,nden)  !rho0
 
    CALL c_diff_fast(pres_prev, dmyu_loc(:,:,:), d2myu_loc(:,:,:), myjl, mynloc, mymeth, 10, 3, 1, 3) ! dp0/dx, du0/dx, drho0/dx

    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                IF (ALLOCATED(charI)) DEALLOCATE(charI)
                IF (ALLOCATED(charX)) DEALLOCATE(charX)
                IF (ALLOCATED(charI_prev)) DEALLOCATE(charI_prev)
                IF (ALLOCATED(charX_prev)) DEALLOCATE(charX_prev)
                ALLOCATE(charI(nloc,4),charX(nloc,3),charI_prev(nloc,3),charX_prev(nloc,1))

                faceval=REAL(face(1),pr)
                faceint=(3-face(1))/2

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)))/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2u_diag_local(iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1) !cp0
                d2u_diag_local(iloc(1:nloc),2) = d2myu_loc(2,iloc(1:nloc),2) !R0
                dmyu_loc(2,iloc(1:nloc),2) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                dmyu_loc(1,iloc(1:nloc),2) = SQRT(dmyu_loc(2,iloc(1:nloc),2)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)

                charI_prev(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2)) * &
                                          (dmyu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(3,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1)) !u*(c^2*drho/dx - dp/dx)
                charI_prev(1:nloc,3) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2))) * &
                           (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)
                charI_prev(1:nloc,1) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2))) * &
                           (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)

                IF (pertchar) THEN   
                   charI_prev(1:nloc,3) = charI_prev(1:nloc,3) + faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2))) * rhoYg(faceint)
                   charI_prev(1:nloc,1) = charI_prev(1:nloc,1) + faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2))) * rhoYg(faceint)
                   charI_prev(1:nloc,2) = charI_prev(1:nloc,2) - faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*(dmyu_loc(1,iloc(1:nloc),2)**2*drho0(faceint) + rhoYg(faceint))
                END IF

                IF (PLpinf) THEN
                   charI_prev(1:nloc,3) = charI_prev(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   dmyu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )
                   charI_prev(1:nloc,1) = charI_prev(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   dmyu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )
                END IF

                charX_prev(1:nloc,1) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)**2*(charI_prev(1:nloc,1)+charI_prev(1:nloc,3)+2.0_pr*charI_prev(1:nloc,2))

                IF (pertchar) THEN   
                   charX_prev(1:nloc,1) = charX_prev(1:nloc,1) + pres_prev(iloc(1:nloc),2)*drho0(faceint)
                END IF

                DO jj=1,myne_loc
                   IF (jj==nden) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = -myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)**2 !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = 0.0_pr  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2)/myu_loc_prev(iloc(1:nloc),nden)**2*(dmyu_loc(2,iloc(1:nloc),2)-1.0_pr) !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden) * &
                                                    (d2myu_loc(1,iloc(1:nloc),1)-pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden) ) !c_diag
                      charI(1:nloc,3) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)+dmyu_loc(1,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)* &
                                        (d2myu_loc(1,iloc(1:nloc),1)+myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) + &
                                        dmyu_loc(2,iloc(1:nloc),1)*(dmyu_loc(1,iloc(1:nloc),2)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2))) + &
                                        (d2myu_loc(2,iloc(1:nloc),1)+d2myu_loc(1,iloc(1:nloc),2))*(dmyu_loc(1,iloc(1:nloc),1)+ &
                                        myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,1) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)-dmyu_loc(1,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)* &
                                        (d2myu_loc(1,iloc(1:nloc),1)-myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) - &
                                        dmyu_loc(2,iloc(1:nloc),1)*(dmyu_loc(1,iloc(1:nloc),2)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2))) + &
                                        (d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(1,iloc(1:nloc),2))*(dmyu_loc(1,iloc(1:nloc),1)- &
                                        myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,2) = (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                      ( pres_prev(iloc(1:nloc),2)*(du_diag_local(iloc(1:nloc),1)*(dmyu_loc(1,iloc(1:nloc),2)**2-d2myu_loc(1,iloc(1:nloc),1)) + &
                                        2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(3,iloc(1:nloc),1)) + &
                                        d2myu_loc(2,iloc(1:nloc),1)*(dmyu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(3,iloc(1:nloc),1)-dmyu_loc(1,iloc(1:nloc),1)) )
                      IF (pertchar) THEN   
                         charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             (d2myu_loc(2,iloc(1:nloc),1) + d2myu_loc(1,iloc(1:nloc),2)) * rhoYg(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             (d2myu_loc(2,iloc(1:nloc),1) - d2myu_loc(1,iloc(1:nloc),2)) * rhoYg(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                                          ( -d2myu_loc(2,iloc(1:nloc),1)*(dmyu_loc(1,iloc(1:nloc),2)**2*drho0(faceint)+rhoYg(faceint)) &
                                                            -pres_prev(iloc(1:nloc),2)*2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint) )
                      END IF
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                      END IF
                      charX(1:nloc,1) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)*charX_prev(1:nloc,1)

                      IF (pertchar) charX(1:nloc,1) = charX(1:nloc,1) + d2myu_loc(2,iloc(1:nloc),1)*drho0(faceint)   

                      Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) - charX(1:nloc,1)
                   ELSE IF (jj==nvel(1)) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = 1.0_pr/myu_loc_prev(iloc(1:nloc),nden) !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = 0.0_pr  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = -myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)*(dmyu_loc(2,iloc(1:nloc),2)-1.0_pr) !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),1) !c_diag
                      charI(1:nloc,3) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)+dmyu_loc(1,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)* &
                                        (d2myu_loc(1,iloc(1:nloc),1)+myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) + &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) + &
                                        (d2myu_loc(2,iloc(1:nloc),1)+d2myu_loc(1,iloc(1:nloc),2))*(dmyu_loc(1,iloc(1:nloc),1)+ &
                                        myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,1) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)-dmyu_loc(1,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)* &
                                        (d2myu_loc(1,iloc(1:nloc),1)-myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) - &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) + &
                                        (d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(1,iloc(1:nloc),2))*(dmyu_loc(1,iloc(1:nloc),1)- &
                                        myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,2) = (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                      ( pres_prev(iloc(1:nloc),2)*(2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(3,iloc(1:nloc),1) - &
                                        du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1)) + &
                                        d2myu_loc(2,iloc(1:nloc),1)*(dmyu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(3,iloc(1:nloc),1)-dmyu_loc(1,iloc(1:nloc),1)) )
                      IF (pertchar) THEN   
                         charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             (d2myu_loc(2,iloc(1:nloc),1) + d2myu_loc(1,iloc(1:nloc),2)) * rhoYg(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             (d2myu_loc(2,iloc(1:nloc),1) - d2myu_loc(1,iloc(1:nloc),2)) * rhoYg(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                                           ( -d2myu_loc(2,iloc(1:nloc),1)*(dmyu_loc(1,iloc(1:nloc),2)**2*drho0(faceint)+rhoYg(faceint)) &
                                                             -pres_prev(iloc(1:nloc),2)*2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint) )
                      END IF
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                      END IF
                      charX(1:nloc,1) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)*charX_prev(1:nloc,1)
                      charX(1:nloc,2) = 0.5_pr/myu_loc_prev(iloc(1:nloc),nden)/dmyu_loc(1,iloc(1:nloc),2) * (charI(1:nloc,3)-charI(1:nloc,1) - &
                                                     d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)*(charI_prev(1:nloc,3)-charI_prev(1:nloc,1)))
                      IF (pertchar) charX(1:nloc,1) = charX(1:nloc,1) + d2myu_loc(2,iloc(1:nloc),1)*drho0(faceint)
   
                      Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) - d2myu_loc(2,iloc(1:nloc),1)*charX_prev(1:nloc,1) - &
                                                     pres_prev(iloc(1:nloc),2)*charX(1:nloc,1) - myu_loc_prev(iloc(1:nloc),nden)*charX(1:nloc,2)
                   ELSE IF (jj>=nvel(2) .AND. jj<=nvel(dim)) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = 0.0_pr !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = 0.0_pr  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = -myu_loc_prev(iloc(1:nloc),jj)/myu_loc_prev(iloc(1:nloc),nden)*(dmyu_loc(2,iloc(1:nloc),2)-1.0_pr) !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),1) !c_diag
                      charI(1:nloc,3) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)+dmyu_loc(1,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) + &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) + &
                                        d2myu_loc(1,iloc(1:nloc),2)*(dmyu_loc(1,iloc(1:nloc),1)+myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,1) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)-dmyu_loc(1,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) - &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) - &
                                        d2myu_loc(1,iloc(1:nloc),2)*(dmyu_loc(1,iloc(1:nloc),1)-myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*(2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(3,iloc(1:nloc),1) - &
                                                                   du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1))
                      charI(1:nloc,4) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*du_diag_local(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden)
                      IF (pertchar) THEN   
                         charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             d2myu_loc(1,iloc(1:nloc),2) * rhoYg(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             d2myu_loc(1,iloc(1:nloc),2) * rhoYg(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) - faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint)
                      END IF
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                      END IF
                      charX(1:nloc,1) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)*charX_prev(1:nloc,1)
                      charX(1:nloc,3) = charI(1:nloc,4)
                      Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) - (charX_prev(1:nloc,1)+myu_loc_prev(iloc(1:nloc),jj)*charX(1:nloc,1)) / &
                                                     myu_loc_prev(iloc(1:nloc),nden) - myu_loc_prev(iloc(1:nloc),nden)*charX(1:nloc,3)
                   ELSE IF (jj==neng) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = 0.0_pr !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = 0.0_pr  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = dmyu_loc(2,iloc(1:nloc),2)-1.0_pr !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),1) !c_diag
                      charI(1:nloc,3) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)+dmyu_loc(1,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) + &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) + &
                                        d2myu_loc(1,iloc(1:nloc),2)*(dmyu_loc(1,iloc(1:nloc),1)+myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,1) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)-dmyu_loc(1,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) - &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) - &
                                        d2myu_loc(1,iloc(1:nloc),2)*(dmyu_loc(1,iloc(1:nloc),1)-myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*(2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(3,iloc(1:nloc),1) - &
                                                                   du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1))
                      IF (pertchar) THEN   
                         charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             d2myu_loc(1,iloc(1:nloc),2) * rhoYg(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             d2myu_loc(1,iloc(1:nloc),2) * rhoYg(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) - faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint)
                      END IF
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                      END IF
                      charX(1:nloc,1) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)*charX_prev(1:nloc,1)
                      charX(1:nloc,2) = 0.5_pr/myu_loc_prev(iloc(1:nloc),nden)/dmyu_loc(1,iloc(1:nloc),2) * (charI(1:nloc,3)-charI(1:nloc,1) - &
                                                     d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)*(charI_prev(1:nloc,3)-charI_prev(1:nloc,1)))
                      charX(1:nloc,3) = 0.5_pr*(charI(1:nloc,1)+charI(1:nloc,3))
                      Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) - 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2) / &
                                        myu_loc_prev(iloc(1:nloc),nden)**2*charX(1:nloc,1) - myu_loc_prev(iloc(1:nloc),nvel(1))*charX(1:nloc,2) - &
                                        1.0_pr/(dmyu_loc(2,iloc(1:nloc),2)-1.0_pr)*charX(1:nloc,3)
                   ELSE IF (jj>=nspc(1) .AND. jj<=nspc(Nspec-1)) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = 0.0_pr !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = (d2u_diag_local(iloc(1:nloc),1)/MW_in(jj-nspc(1)+1) - d2u_diag_local(iloc(1:nloc),2)*cp_in(jj-nspc(1)+1)) / &
                                                    myu_loc_prev(iloc(1:nloc),nden)/(d2u_diag_local(iloc(1:nloc),1)-d2u_diag_local(iloc(1:nloc),2))**2  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = (myu_loc_prev(iloc(1:nloc),neng) - 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2) / &
                                                    myu_loc_prev(iloc(1:nloc),nden))*d2myu_loc(2,iloc(1:nloc),2) !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden) * &
                                                    (d2myu_loc(2,iloc(1:nloc),2)*pres_prev(iloc(1:nloc),1)+dmyu_loc(2,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1)) !c_diag
                      charI(1:nloc,3) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)+dmyu_loc(1,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) + &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) + &
                                        d2myu_loc(1,iloc(1:nloc),2)*(dmyu_loc(1,iloc(1:nloc),1)+myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,1) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)-dmyu_loc(1,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) - &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) - &
                                        d2myu_loc(1,iloc(1:nloc),2)*(dmyu_loc(1,iloc(1:nloc),1)-myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*(2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(3,iloc(1:nloc),1) - &
                                                                   du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1))
                      charI(1:nloc,4) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*du_diag_local(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden)
                      IF (pertchar) THEN   
                         charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             d2myu_loc(1,iloc(1:nloc),2) * rhoYg(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             d2myu_loc(1,iloc(1:nloc),2) * rhoYg(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) - faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint)
                      END IF
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                      END IF
                      charX(1:nloc,1) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)*charX_prev(1:nloc,1)
                      charX(1:nloc,3) = charI(1:nloc,4)
                      Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) - (charX_prev(1:nloc,1)+myu_loc_prev(iloc(1:nloc),jj)*charX(1:nloc,1)) / &
                                                     myu_loc_prev(iloc(1:nloc),nden) - myu_loc_prev(iloc(1:nloc),nden)*charX(1:nloc,3)
                   END IF 
                END DO
                IF (ALLOCATED(charI)) DEALLOCATE(charI)
                IF (ALLOCATED(charX)) DEALLOCATE(charX)
                IF (ALLOCATED(charI_prev)) DEALLOCATE(charI_prev)
                IF (ALLOCATED(charX_prev)) DEALLOCATE(charX_prev)
             END IF
          END IF
       END IF
    END DO
  END SUBROUTINE user_evolutionary_LODI_BC_Drhs_diag 


  SUBROUTINE user_evolutionary_liu_BC_rhs (myrhs_loc, myu_loc, myne_loc, mynloc, myjl, mymeth)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: myrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc

    INTEGER :: ie, i, ii, shift, jj
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION (:),     ALLOCATABLE :: temprhs_loc
    REAL (pr), DIMENSION (:,:),   ALLOCATABLE :: pres
    REAL (pr), DIMENSION (:,:,:), ALLOCATABLE :: dmyu_loc, d2myu_loc
    REAL (pr), DIMENSION (:,:),   ALLOCATABLE :: charI,charX
    REAL (pr) :: cp, R, curY, faceval
    INTEGER :: l, nstp, locnvar, faceint

    locnvar=dim+Nspec+1    

    IF (ALLOCATED(temprhs_loc)) DEALLOCATE(temprhs_loc)
    ALLOCATE(temprhs_loc(myne_loc*mynloc))
    CALL internal_rhs(temprhs_loc,myu_loc,dim)
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                DO jj=1,myne_loc
                   myrhs_loc((jj-1)*mynloc+iloc(1:nloc)) = temprhs_loc((jj-1)*mynloc+iloc(1:nloc))  !from internal_rhs
                END DO
             END IF
          END IF
       END IF
    END DO
    IF (ALLOCATED(temprhs_loc)) DEALLOCATE(temprhs_loc) 

    IF (ALLOCATED(pres)) DEALLOCATE(pres) 
    IF (ALLOCATED(dmyu_loc)) DEALLOCATE(dmyu_loc) 
    IF (ALLOCATED(d2myu_loc)) DEALLOCATE(d2myu_loc) 
    ALLOCATE(pres(mynloc,locnvar),dmyu_loc(locnvar,mynloc,dim),d2myu_loc(locnvar,mynloc,dim))

    DO nstp=1,mynloc
       curY=1.0_pr-SUM(myu_loc(nstp,nspc(1):nspc(Nspec-1)))/myu_loc(nstp,nden) !Y_Nspec
       cp = curY*cp_in(Nspec)
       R = curY/MW_in(Nspec)
       DO l=1,Nspec-1
          cp = cp + myu_loc(nstp,nspc(l))/myu_loc(nstp,nden)*cp_in(l)  !cp
          R  = R  + myu_loc(nstp,nspc(l))/myu_loc(nstp,nden)/MW_in(l)  !R
       END DO
       pres(nstp,1) = (myu_loc(nstp,neng)-0.5_pr*SUM(myu_loc(nstp,nvel(1):nvel(dim))**2)/myu_loc(nstp,nden))/(cp/R-1.0_pr)  !1: pressure
    END DO
    DO i=1,dim
       pres(:,1+i) = myu_loc(:,nvel(i))/myu_loc(:,nden)  !2--dim+1: u,v(,w)
    END DO
    DO i=1,Nspec-1
       pres(:,dim+1+i) = myu_loc(:,nspc(i))/myu_loc(:,nden)  !dim+2--dim+Nspec: Y_l
    END DO 
    pres(:,locnvar) = myu_loc(:,nden) !dim+Nspec+1: rho

    CALL c_diff_fast(pres(:,1:locnvar), dmyu_loc(1:locnvar,:,:), d2myu_loc(1:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar, 1, locnvar) 

    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                IF (ALLOCATED(charI)) DEALLOCATE(charI)
                IF (ALLOCATED(charX)) DEALLOCATE(charX)
                ALLOCATE(charI(nloc,locnvar),charX(nloc,locnvar))

                faceval=REAL(face(1),pr)
                faceint=(3-face(1))/2

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1)))/myu_loc(iloc(1:nloc),nden) !Y_Nspec
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)*cp_in(l)  !cp
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)/MW_in(l)  !R
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma=cp/(cp-R)
                d2myu_loc(1,iloc(1:nloc),2) = SQRT(d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),1)/myu_loc(iloc(1:nloc),nden))  !c=SQRT(gamma*P/rho)

                charI(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres(iloc(1:nloc),2)) * &
                                  (d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1)) !u*(c^2*drho/dx - dp/dx)
                DO ii=3,dim+Nspec
                   charI(1:nloc,ii) = faceval*MAX(0.0_pr,faceval*pres(iloc(1:nloc),2)) * dmyu_loc(ii,iloc(1:nloc),1)
                END DO
                charI(1:nloc,locnvar) = faceval*MAX(0.0_pr,faceval*(pres(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * &
                            (dmyu_loc(1,iloc(1:nloc),1) + myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)
                charI(1:nloc,1)       = faceval*MAX(0.0_pr,faceval*(pres(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * &
                            (dmyu_loc(1,iloc(1:nloc),1) - myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u-c)*(dp/dx-rho*c*du/dx)

                DO jj=2,dim
                   charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres(iloc(1:nloc),2))+1.0_pr)/2.0_pr * pres(iloc(1:nloc),jj+1) * &
                                     (d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),jj) - dmyu_loc(1,iloc(1:nloc),jj)) !u_i*(c^2*drho/dx_i-dp/dx_i)
                   DO ii=3,dim+Nspec
                      charI(1:nloc,ii) = charI(1:nloc,ii) + (SIGN(1.0_pr,faceval*pres(iloc(1:nloc),2))+1.0_pr)/2.0_pr * pres(iloc(1:nloc),jj+1)*dmyu_loc(ii,iloc(1:nloc),jj)
                   END DO
                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (SIGN(1.0_pr,faceval*(pres(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                                   pres(iloc(1:nloc),jj+1) * (dmyu_loc(1,iloc(1:nloc),jj) + myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),jj))
                                   !u_i*(dp/dx_i+rho*c*du/dx_i) + c(dp/dx+rho*c*du/dx)
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (SIGN(1.0_pr,faceval*(pres(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                                   pres(iloc(1:nloc),jj+1) * (dmyu_loc(1,iloc(1:nloc),jj) - myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),jj))
                END DO

                IF (pertchar) THEN   
                      charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + faceval*MAX(0.0_pr,faceval*(pres(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * rhoYg(faceint)
                      charI(1:nloc,1)       = charI(1:nloc,1)       + faceval*MAX(0.0_pr,faceval*(pres(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * rhoYg(faceint)
                      charI(1:nloc,2)       = charI(1:nloc,2)       - faceval*MAX(0.0_pr,faceval*pres(iloc(1:nloc),2)) * (d2myu_loc(1,iloc(1:nloc),2)**2*drho0(faceint) + rhoYg(faceint))
                END IF

                IF (PLpinf) THEN
                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (1.0_pr-SIGN(1.0_pr,faceval* (pres(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres(iloc(1:nloc),1) - P0(faceint) )
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres(iloc(1:nloc),1) - P0(faceint) )
                END IF

                charX(1:nloc,1) = 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*(charI(1:nloc,1)+charI(1:nloc,locnvar)+2.0_pr*charI(1:nloc,2))
                charX(1:nloc,2) = 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)/myu_loc(iloc(1:nloc),nden)*(charI(1:nloc,locnvar)-charI(1:nloc,1))
                DO ii=3,dim+Nspec
                   charX(1:nloc,ii) = charI(1:nloc,ii)
                END DO
                charX(1:nloc,locnvar) = 0.5_pr*(charI(1:nloc,locnvar)+charI(1:nloc,1))

                IF (pertchar) THEN   
                   IF( face(1) == 1  ) THEN                          ! Top
                      charX(1:nloc,1)       = charX(1:nloc,1)       + pres(iloc(1:nloc),2)*drho0(1)
                      charX(1:nloc,2)       = charX(1:nloc,2)       - rhoYg(1)/myu_loc(iloc(1:nloc),nden)
                      charX(1:nloc,locnvar) = charX(1:nloc,locnvar) - rhoYg(1)*pres(iloc(1:nloc),2)
                   ELSE IF( face(1) == -1  ) THEN                    ! Bottom
                      charX(1:nloc,1)       = charX(1:nloc,1)       + pres(iloc(1:nloc),2)*drho0(2)
                      charX(1:nloc,2)       = charX(1:nloc,2)       - rhoYg(2)/myu_loc(iloc(1:nloc),nden)
                      charX(1:nloc,locnvar) = charX(1:nloc,locnvar) - rhoYg(2)*pres(iloc(1:nloc),2)
                   END IF
                END IF

                charI(1:nloc,1)=dmyu_loc(3,iloc(1:nloc),2)
                IF (dim==3) charI(1:nloc,1) = charI(1:nloc,1) + dmyu_loc(4,iloc(1:nloc),3)  !dv/dy+dw/dz
                IF( face(1) == 1  ) THEN                          ! Top
                   charI(1:nloc,2) = pres(iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)  !beta-=u/c
                   charI(1:nloc,3) = 1.0_pr                                            !beta+=1
                ELSE IF( face(1) == -1  ) THEN                    ! Bottom
                   charI(1:nloc,3) = pres(iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)  !beta+=u/c
                   charI(1:nloc,2) = 1.0_pr                                            !beta-=1
                END IF

                myrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = myrhs_loc((nden-1)*mynloc+iloc(1:nloc)) - charX(1:nloc,1) &
                                                          - (charI(1:nloc,2)+charI(1:nloc,3))/2.0_pr*myu_loc(iloc(1:nloc),nden)*charI(1:nloc,1)
                DO ii=nvel(1),nvel(dim)
                   myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) - pres(iloc(1:nloc),ii-nvel(1)+2)*charX(1:nloc,1) &
                                                                                                 - myu_loc(iloc(1:nloc),nden)*charX(1:nloc,ii-nvel(1)+2) &
                                                          - (charI(1:nloc,2)+charI(1:nloc,3))/2.0_pr*myu_loc(iloc(1:nloc),ii)*charI(1:nloc,1)
                END DO
                myrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) = myrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) - (charI(1:nloc,3)-charI(1:nloc,2))/2.0_pr * &
                                                                       myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*charI(1:nloc,1)
                DO ii=nvel(2),nvel(dim)
                   myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) - dmyu_loc(1,iloc(1:nloc),ii-nvel(2)+2)
                END DO
                myrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = myrhs_loc((neng-1)*mynloc+iloc(1:nloc)) - 0.5_pr*SUM(pres(iloc(1:nloc),2:dim+1)**2,DIM=2)*charX(1:nloc,1) &
                             - SUM(myu_loc(iloc(1:nloc),nvel(1):nvel(dim))*charX(1:nloc,2:dim+1),DIM=2) - 1.0_pr/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr)*charX(1:nloc,locnvar) &
                             - SUM(pres(iloc(1:nloc),3:dim+1)*dmyu_loc(1,iloc(1:nloc),2:dim),DIM=2) &
                                                          - (charI(1:nloc,2)+charI(1:nloc,3))/2.0_pr*myu_loc(iloc(1:nloc),neng)*charI(1:nloc,1)
                DO ii=nspc(1),nspc(Nspec-1)
                   myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) - pres(iloc(1:nloc),ii-nspc(1)+dim+2)*charX(1:nloc,1) &
                                                                                                 - myu_loc(iloc(1:nloc),nden)*charX(1:nloc,ii-nspc(1)+dim+2) &
                                                          - ((charI(1:nloc,2)+charI(1:nloc,3))/2.0_pr*(myu_loc(iloc(1:nloc),ii)+pres(iloc(1:nloc),1)) + &
                                                             (charI(1:nloc,3)-charI(1:nloc,2))/2.0_pr*myu_loc(iloc(1:nloc),nvel(1))*d2myu_loc(1,iloc(1:nloc),2))*charI(1:nloc,1)
                END DO
                IF (ALLOCATED(charI)) DEALLOCATE(charI)
                IF (ALLOCATED(charX)) DEALLOCATE(charX) 
             END IF
          END IF
       END IF
    END DO
    IF (ALLOCATED(pres)) DEALLOCATE(pres) 
    IF (ALLOCATED(dmyu_loc)) DEALLOCATE(dmyu_loc) 
    IF (ALLOCATED(d2myu_loc)) DEALLOCATE(d2myu_loc) 
  END SUBROUTINE user_evolutionary_liu_BC_rhs 

  SUBROUTINE user_evolutionary_liu_BC_Drhs (Dmyrhs_loc, myu_loc, myu_loc_prev, myne_loc, mynloc, myjl, mymeth)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Dmyrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc, myu_loc_prev

    INTEGER :: ie, i, ii, shift, jj
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION (:),     ALLOCATABLE :: tempDrhs_loc
    REAL (pr), DIMENSION (:,:),   ALLOCATABLE :: pres, pres_prev
    REAL (pr), DIMENSION (:,:,:), ALLOCATABLE :: dmyu_loc, d2myu_loc
    REAL (pr), DIMENSION (:,:),   ALLOCATABLE :: charI, charX, charI_prev, charX_prev, hdiv
    
    REAL (pr) :: cp, R, curY, cp_prev, R_prev, curY_prev, faceval
    INTEGER :: l, nstp, locnvar, faceint

    locnvar=dim+Nspec+1    

    IF (ALLOCATED(tempDrhs_loc)) DEALLOCATE(tempDrhs_loc)
    ALLOCATE(tempDrhs_loc(myne_loc*mynloc))
    CALL internal_Drhs(tempDrhs_loc,myu_loc,myu_loc_prev,mymeth,dim)
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                DO jj=1,myne_loc
                   Dmyrhs_loc((jj-1)*mynloc+iloc(1:nloc)) = tempDrhs_loc((jj-1)*mynloc+iloc(1:nloc))  !from internal_Drhs
                END DO
             END IF
          END IF
       END IF
    END DO
    IF (ALLOCATED(tempDrhs_loc)) DEALLOCATE(tempDrhs_loc) 

    IF (ALLOCATED(pres)) DEALLOCATE(pres) 
    IF (ALLOCATED(pres_prev)) DEALLOCATE(pres_prev) 
    IF (ALLOCATED(dmyu_loc)) DEALLOCATE(dmyu_loc) 
    IF (ALLOCATED(d2myu_loc)) DEALLOCATE(d2myu_loc) 
    ALLOCATE(pres(mynloc,locnvar),pres_prev(mynloc,locnvar),dmyu_loc(locnvar,mynloc,dim),d2myu_loc(locnvar,mynloc,dim))

    DO nstp=1,mynloc
       curY_prev=1.0_pr-SUM(myu_loc_prev(nstp,nspc(1):nspc(Nspec-1)))/myu_loc_prev(nstp,nden) !Y0_Nspec
       curY=(-SUM(myu_loc(nstp,nspc(1):nspc(Nspec-1)))-curY_prev*myu_loc(nstp,nden))/myu_loc_prev(nstp,nden) !Y'_Nspec
       R  = curY/MW_in(Nspec)  !R'_Nspec
       cp = curY*cp_in(Nspec)  !cp'_Nspec
       cp_prev = curY_prev*cp_in(Nspec) 
       R_prev  = curY_prev/MW_in(Nspec)
       DO l=1,Nspec-1
          cp = cp + (myu_loc(nstp,nspc(l))-myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)*myu_loc(nstp,nden))/myu_loc_prev(nstp,nden)*cp_in(l)  !cp'
          R  = R  + (myu_loc(nstp,nspc(l))-myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)*myu_loc(nstp,nden))/myu_loc_prev(nstp,nden)/MW_in(l)  !R'
          cp_prev = cp_prev + myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)*cp_in(l)  !cp0
          R_prev  = R_prev  + myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)/MW_in(l)  !R0
       END DO
       pres_prev(nstp,1) = (myu_loc_prev(nstp,neng)-0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden))/(cp_prev/R_prev-1.0_pr)  !pressure
       pres(nstp,1) = (myu_loc_prev(nstp,neng)-0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden))*(cp_prev*R-cp*R_prev)/(cp_prev-R_prev)**2 +  &
                (myu_loc(nstp,neng)+0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden)**2*myu_loc(nstp,nden) -  &
                 SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))*myu_loc(nstp,nvel(1):nvel(dim)))/myu_loc_prev(nstp,nden) ) /  &
                (cp_prev/R_prev-1.0_pr)
    END DO
    DO i=1,dim
       pres_prev(:,1+i) = myu_loc_prev(:,nvel(i))/myu_loc_prev(:,nden)  !u0
       pres(:,1+i) = (myu_loc(:,nvel(i)) - myu_loc_prev(:,nvel(i))*myu_loc(:,nden)/myu_loc_prev(:,nden) )/myu_loc_prev(:,nden) !u'
    END DO
    DO i=1,Nspec-1
       pres_prev(:,dim+1+i) = myu_loc_prev(:,nspc(i))/myu_loc_prev(:,nden)  !Y0
       pres(:,dim+1+i) = (myu_loc(:,nspc(i)) - myu_loc_prev(:,nspc(i))*myu_loc(:,nden)/myu_loc_prev(:,nden) )/myu_loc_prev(:,nden) !Y'
    END DO 
    pres_prev(:,locnvar) = myu_loc_prev(:,nden) !rho0
    pres(:,locnvar) = myu_loc(:,nden) !rho'
 
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                IF (ALLOCATED(charI)) DEALLOCATE(charI)
                IF (ALLOCATED(charX)) DEALLOCATE(charX)
                IF (ALLOCATED(charI_prev)) DEALLOCATE(charI_prev)
                IF (ALLOCATED(charX_prev)) DEALLOCATE(charX_prev)
                IF (ALLOCATED(hdiv)) DEALLOCATE(hdiv)
                ALLOCATE(charI(nloc,locnvar),charX(nloc,locnvar),charI_prev(nloc,locnvar),charX_prev(nloc,locnvar),hdiv(nloc,2))

                faceval=REAL(face(1),pr)
                faceint=(3-face(1))/2

                CALL c_diff_fast(pres(:,1:locnvar), dmyu_loc(1:locnvar,:,:), d2myu_loc(1:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar, 1, locnvar) 

                DO ii=nvel(2),nvel(dim)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) - dmyu_loc(1,iloc(1:nloc),ii-nvel(2)+2)
                END DO
                Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) - SUM(myu_loc_prev(iloc(1:nloc),nvel(2):nvel(dim))*dmyu_loc(1,iloc(1:nloc),2:dim),DIM=2)
                
                hdiv(1:nloc,1) = dmyu_loc(3,iloc(1:nloc),2)
                IF (dim==3) hdiv(1:nloc,1) = hdiv(1:nloc,1) + dmyu_loc(4,iloc(1:nloc),3)

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)))/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = SQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0) 

                charI(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2)) * (d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1))
                DO ii=3,dim+Nspec
                   charI(1:nloc,ii) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*dmyu_loc(ii,iloc(1:nloc),1)
                END DO
                charI(1:nloc,locnvar) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * &
                                              (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) 
                charI(1:nloc,1)       = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * &
                                              (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) 
                DO jj=2,dim
                   charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                     pres_prev(iloc(1:nloc),jj+1)*(d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),jj) - dmyu_loc(1,iloc(1:nloc),jj)) !u_i*(c^2*drho/dx_i-dp/dx_i)
                   DO ii=3,dim+Nspec
                      charI(1:nloc,ii) = charI(1:nloc,ii) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * pres_prev(iloc(1:nloc),jj+1)*dmyu_loc(ii,iloc(1:nloc),jj)
                   END DO
                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                                   pres_prev(iloc(1:nloc),jj+1) * (dmyu_loc(1,iloc(1:nloc),jj) + myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),jj))
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * &
                                   pres_prev(iloc(1:nloc),jj+1) * (dmyu_loc(1,iloc(1:nloc),jj) - myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),jj))
                END DO

                CALL c_diff_fast(pres_prev(:,1:locnvar), dmyu_loc(1:locnvar,:,:), d2myu_loc(1:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar, 1, locnvar) 

                Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) - SUM(myu_loc(iloc(1:nloc),nvel(2):nvel(dim))*dmyu_loc(1,iloc(1:nloc),2:dim),DIM=2)
                
                hdiv(1:nloc,2) = dmyu_loc(3,iloc(1:nloc),2)
                IF (dim==3) hdiv(1:nloc,2) = hdiv(1:nloc,2) + dmyu_loc(4,iloc(1:nloc),3)

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)))/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = SQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)
 
                d2myu_loc(4,iloc(1:nloc),2) = (-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1))) - (myu_loc_prev(iloc(1:nloc),nden)-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)))) & 
                                             /myu_loc_prev(iloc(1:nloc),nden)*myu_loc(iloc(1:nloc),nden) )/myu_loc_prev(iloc(1:nloc),nden)  !Y'_Nspec
                d2myu_loc(3,iloc(1:nloc),2) = d2myu_loc(4,iloc(1:nloc),2)*cp_in(Nspec) !cp'_Nspec
                d2myu_loc(4,iloc(1:nloc),2) = d2myu_loc(4,iloc(1:nloc),2)/MW_in(Nspec) !R'_Nspec
                DO l=1,Nspec-1
                   d2myu_loc(3,iloc(1:nloc),2)  = d2myu_loc(3,iloc(1:nloc),2)  + (myu_loc(iloc(1:nloc),nspc(l)) - &
                                 myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*myu_loc(iloc(1:nloc),nden))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp'
                   d2myu_loc(4,iloc(1:nloc),2)  = d2myu_loc(4,iloc(1:nloc),2)  + (myu_loc(iloc(1:nloc),nspc(l)) - &
                                 myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*myu_loc(iloc(1:nloc),nden))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R'
                END DO
                d2myu_loc(3,iloc(1:nloc),2) = (d2myu_loc(2,iloc(1:nloc),1)*d2myu_loc(4,iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),2)) / &
                                             (d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))**2  !gamma'=(cp0*R'-cp'*R0)/(cp0-R0)^2
                d2myu_loc(4,iloc(1:nloc),2) = 0.5_pr/SQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden)) * &
                        (d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),1)+d2myu_loc(3,iloc(1:nloc),2)*pres_prev(iloc(1:nloc),1))/myu_loc_prev(iloc(1:nloc),nden) - &
                        d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden)**2*myu_loc(iloc(1:nloc),nden)  !c'=1/2/SQRT(gamma0*P0/rho0)*(gamma*P/rho)'

                charI_prev(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*(d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1)) 
                                              !u*(c^2*drho/dx - dp/dx)
                DO ii=3,dim+Nspec
                   charI_prev(1:nloc,ii) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*dmyu_loc(ii,iloc(1:nloc),1)
                END DO
                charI_prev(1:nloc,locnvar) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * &
                           (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)
                charI_prev(1:nloc,1)       = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * &
                            (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u-c)*(dp/dx-rho*c*du/dx)

                DO jj=2,dim
                   charI_prev(1:nloc,2) = charI_prev(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                     pres_prev(iloc(1:nloc),jj+1)*(d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),jj) - dmyu_loc(1,iloc(1:nloc),jj)) !u_i*(c^2*drho/dx_i-dp/dx_i)
                   DO ii=3,dim+Nspec
                      charI_prev(1:nloc,ii) = charI_prev(1:nloc,ii) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * pres_prev(iloc(1:nloc),jj+1)*dmyu_loc(ii,iloc(1:nloc),jj)
                   END DO
                   charI_prev(1:nloc,locnvar) = charI_prev(1:nloc,locnvar) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                                   pres_prev(iloc(1:nloc),jj+1) * (dmyu_loc(1,iloc(1:nloc),jj) + myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),jj))
                   charI_prev(1:nloc,1)       = charI_prev(1:nloc,1)       + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                                   pres_prev(iloc(1:nloc),jj+1) * (dmyu_loc(1,iloc(1:nloc),jj) - myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),jj))
                END DO

                IF (pertchar) THEN   
                   charI_prev(1:nloc,locnvar) = charI_prev(1:nloc,locnvar) + faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * rhoYg(faceint)
                   charI_prev(1:nloc,1)       = charI_prev(1:nloc,1)       + faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * rhoYg(faceint)
                   charI_prev(1:nloc,2)       = charI_prev(1:nloc,2)       - faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*(d2myu_loc(1,iloc(1:nloc),2)**2*drho0(faceint) + rhoYg(faceint))
                END IF

                charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                            pres(iloc(1:nloc),2)*(d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1)) !u*(c^2*drho/dx - dp/dx)
                DO ii=3,dim+Nspec
                   charI(1:nloc,ii) = charI(1:nloc,ii) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * pres(iloc(1:nloc),2)*dmyu_loc(ii,iloc(1:nloc),1)
                END DO
                charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                           (pres(iloc(1:nloc),2) + d2myu_loc(4,iloc(1:nloc),2)) * &
                           (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)
                charI(1:nloc,1) = charI(1:nloc,1) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                           (pres(iloc(1:nloc),2) - d2myu_loc(4,iloc(1:nloc),2)) * &
                           (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u-c)*(dp/dx-rho*c*du/dx)

                DO jj=2,dim
                   charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                     pres(iloc(1:nloc),jj+1)*(d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),jj) - dmyu_loc(1,iloc(1:nloc),jj)) !u_i*(c^2*drho/dx_i-dp/dx_i)
                   DO ii=3,dim+Nspec
                      charI(1:nloc,ii) = charI(1:nloc,ii) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * pres(iloc(1:nloc),jj+1)*dmyu_loc(ii,iloc(1:nloc),jj)
                   END DO
                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                                   pres(iloc(1:nloc),jj+1) * (dmyu_loc(1,iloc(1:nloc),jj) + myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),jj))
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                                   pres(iloc(1:nloc),jj+1) * (dmyu_loc(1,iloc(1:nloc),jj) - myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),jj))
                END DO

                charI(1:nloc,2) = charI(1:nloc,2) + faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2)) * &
                                                    2.0_pr*d2myu_loc(1,iloc(1:nloc),2)*d2myu_loc(4,iloc(1:nloc),2)*dmyu_loc(locnvar,iloc(1:nloc),1)
                charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)))*dmyu_loc(2,iloc(1:nloc),1) * &
                           (myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(4,iloc(1:nloc),2)) 
                charI(1:nloc,1) = charI(1:nloc,1) - faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)))*dmyu_loc(2,iloc(1:nloc),1) * &
                           (myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(4,iloc(1:nloc),2)) 

                DO jj=2,dim
                   charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                     pres_prev(iloc(1:nloc),jj+1)*2.0_pr*d2myu_loc(1,iloc(1:nloc),2)*d2myu_loc(4,iloc(1:nloc),2)*dmyu_loc(locnvar,iloc(1:nloc),jj)  !u_i*(c^2*drho/dx_i-dp/dx_i)
                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                           pres_prev(iloc(1:nloc),jj+1) * dmyu_loc(2,iloc(1:nloc),jj) * &
                           (myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(4,iloc(1:nloc),2))
                   charI(1:nloc,1)       = charI(1:nloc,1)       - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                           pres_prev(iloc(1:nloc),jj+1) * dmyu_loc(2,iloc(1:nloc),jj) * &
                           (myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(4,iloc(1:nloc),2))
                END DO

                IF (pertchar) THEN   
                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                                                                   (pres(iloc(1:nloc),2) + dmyu_loc(2,iloc(1:nloc),2)) * rhoYg(faceint)
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                                                                   (pres(iloc(1:nloc),2) - dmyu_loc(2,iloc(1:nloc),2)) * rhoYg(faceint)
                   charI(1:nloc,2)       = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                                          ( -pres(iloc(1:nloc),2)*(d2myu_loc(1,iloc(1:nloc),2)**2*drho0(faceint) + rhoYg(faceint)) &
                                                            -pres_prev(iloc(1:nloc),2)*2.0_pr*d2myu_loc(1,iloc(1:nloc),2)*d2myu_loc(4,iloc(1:nloc),2)*drho0(faceint) )
                END IF

                IF (PLpinf) THEN
                   charI_prev(1:nloc,locnvar) = charI_prev(1:nloc,locnvar) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )
                   charI_prev(1:nloc,1)       = charI_prev(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )

                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (dmyu_loc(2,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(1,iloc(1:nloc),2)*pres(iloc(1:nloc),1))
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (dmyu_loc(2,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(1,iloc(1:nloc),2)*pres(iloc(1:nloc),1))
                END IF

                charX_prev(1:nloc,1) = 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*(charI_prev(1:nloc,1)+charI_prev(1:nloc,locnvar)+2.0_pr*charI_prev(1:nloc,2))
                charX_prev(1:nloc,2) = 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden)*(charI_prev(1:nloc,locnvar)-charI_prev(1:nloc,1))
                DO ii=3,dim+Nspec
                   charX_prev(1:nloc,ii) = charI_prev(1:nloc,ii)
                END DO
                charX_prev(1:nloc,locnvar) = 0.5_pr*(charI_prev(1:nloc,locnvar)+charI_prev(1:nloc,1))

                IF (pertchar) THEN   
                   charX_prev(1:nloc,1)       = charX_prev(1:nloc,1)       + pres_prev(iloc(1:nloc),2)*drho0(faceint)
                   charX_prev(1:nloc,2)       = charX_prev(1:nloc,2)       - rhoYg(faceint)/myu_loc_prev(iloc(1:nloc),nden)
                   charX_prev(1:nloc,locnvar) = charX_prev(1:nloc,locnvar) - rhoYg(faceint)*pres_prev(iloc(1:nloc),2)
                END IF

                charX(1:nloc,1) = 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*(charI(1:nloc,1)+charI(1:nloc,locnvar)+2.0_pr*charI(1:nloc,2)) &
                                  - charX_prev(1:nloc,1)*2.0_pr*d2myu_loc(4,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)
                charX(1:nloc,2) = 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden) * &
                       (charI(1:nloc,locnvar) - charI(1:nloc,1) - (myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden) + d2myu_loc(4,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)) * &
                       (charI_prev(1:nloc,locnvar)-charI_prev(1:nloc,1)))
                DO ii=3,dim+Nspec
                   charX(1:nloc,ii) = charI(1:nloc,ii)
                END DO
                charX(1:nloc,locnvar) = 0.5_pr*(charI(1:nloc,locnvar)+charI(1:nloc,1))

                IF (pertchar) THEN   
                   charX(1:nloc,1)       = charX(1:nloc,1)       + pres(iloc(1:nloc),2)*drho0(faceint)
                   charX(1:nloc,2)       = charX(1:nloc,2)       - rhoYg(faceint)/myu_loc_prev(iloc(1:nloc),nden)**2*myu_loc(iloc(1:nloc),nden)
                   charX(1:nloc,locnvar) = charX(1:nloc,locnvar) - rhoYg(faceint)*pres(iloc(1:nloc),2)
                END IF

                IF( face(1) == 1  ) THEN                          ! Top
                   charI_prev(1:nloc,2) = pres_prev(iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)  !beta-=u/c
                   charI_prev(1:nloc,3) = 1.0_pr                                            !beta+=1
                   charI(1:nloc,2) = (pres(iloc(1:nloc),2) - pres_prev(iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)*d2myu_loc(4,iloc(1:nloc),2))/d2myu_loc(1,iloc(1:nloc),2)  !beta-=u/c
                   charI(1:nloc,3) = 0.0_pr                                            !beta+=1
                ELSE IF( face(1) == -1  ) THEN                    ! Bottom
                   charI_prev(1:nloc,3) = pres_prev(iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)  !beta+=u/c
                   charI_prev(1:nloc,2) = 1.0_pr                                            !beta-=1
                   charI(1:nloc,3) = (pres(iloc(1:nloc),2) - pres_prev(iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)*d2myu_loc(4,iloc(1:nloc),2))/d2myu_loc(1,iloc(1:nloc),2)  !beta+=u/c
                   charI(1:nloc,2) = 0.0_pr                                            !beta-=1
                END IF
                charI(1:nloc,1) = (charI(1:nloc,2)+charI(1:nloc,3))/2.0_pr*hdiv(1:nloc,2) + (charI_prev(1:nloc,2)+charI_prev(1:nloc,3))/2.0_pr*hdiv(1:nloc,1)
                charI_prev(1:nloc,1) = (charI_prev(1:nloc,2)+charI_prev(1:nloc,3))/2.0_pr*hdiv(1:nloc,2)
                charI(1:nloc,4) = (charI(1:nloc,3)-charI(1:nloc,2))/2.0_pr*hdiv(1:nloc,2) + (charI_prev(1:nloc,3)-charI_prev(1:nloc,2))/2.0_pr*hdiv(1:nloc,1)
                charI_prev(1:nloc,4) = (charI_prev(1:nloc,3)-charI_prev(1:nloc,2))/2.0_pr*hdiv(1:nloc,2)
 
                Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) - charX(1:nloc,1) &
                                - charI_prev(1:nloc,1)*myu_loc(iloc(1:nloc),nden) - charI(1:nloc,1)*myu_loc_prev(iloc(1:nloc),nden)
                DO ii=nvel(1),nvel(dim)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc))  & 
                                                            - pres_prev(iloc(1:nloc),ii-nvel(1)+2)*charX(1:nloc,1) - pres(iloc(1:nloc),ii-nvel(1)+2)*charX_prev(1:nloc,1) &
                                                            - myu_loc_prev(iloc(1:nloc),nden)*charX(1:nloc,ii-nvel(1)+2) - myu_loc(iloc(1:nloc),nden)*charX_prev(1:nloc,ii-nvel(1)+2) &
                                - charI_prev(1:nloc,1)*myu_loc(iloc(1:nloc),ii) - charI(1:nloc,1)*myu_loc_prev(iloc(1:nloc),ii)
                END DO
                Dmyrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) & 
                            - charI_prev(1:nloc,4)*(myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(4,iloc(1:nloc),2)) &
                            - charI(1:nloc,4)*(myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2))
                Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) &
                      - 0.5_pr*SUM(pres_prev(iloc(1:nloc),2:dim+1)**2,DIM=2)*charX(1:nloc,1) - SUM(pres_prev(iloc(1:nloc),2:dim+1)*pres_prev(iloc(1:nloc),2:dim+1),DIM=2)*charX_prev(1:nloc,1) &
                      - SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))*charX(1:nloc,2:dim+1),DIM=2) - SUM(myu_loc(iloc(1:nloc),nvel(1):nvel(dim))*charX_prev(1:nloc,2:dim+1),DIM=2) &
                      - 1.0_pr/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr)*(charX(1:nloc,locnvar) - d2myu_loc(3,iloc(1:nloc),2)/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr)*charX_prev(1:nloc,locnvar)) &
                                - charI_prev(1:nloc,1)*(myu_loc(iloc(1:nloc),neng)+pres(iloc(1:nloc),1)) &
                                - charI(1:nloc,1)*(myu_loc_prev(iloc(1:nloc),neng)+pres_prev(iloc(1:nloc),1)) & 
                            - charI_prev(1:nloc,4)*(myu_loc(iloc(1:nloc),nvel(1))*d2myu_loc(1,iloc(1:nloc),2)+myu_loc_prev(iloc(1:nloc),nvel(1))*d2myu_loc(4,iloc(1:nloc),2)) &
                            - charI(1:nloc,4)*(myu_loc_prev(iloc(1:nloc),nvel(1))*d2myu_loc(1,iloc(1:nloc),2))
                DO ii=nspc(1),nspc(Nspec-1)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc))  & 
                                                            - pres_prev(iloc(1:nloc),ii-nspc(1)+dim+2)*charX(1:nloc,1) - pres(iloc(1:nloc),ii-nspc(1)+dim+2)*charX_prev(1:nloc,1) &
                                                            - myu_loc_prev(iloc(1:nloc),nden)*charX(1:nloc,ii-nspc(1)+dim+2) - myu_loc(iloc(1:nloc),nden)*charX_prev(1:nloc,ii-nspc(1)+dim+2) &
                                - charI_prev(1:nloc,1)*myu_loc(iloc(1:nloc),ii) - charI(1:nloc,1)*myu_loc_prev(iloc(1:nloc),ii)
                END DO

                IF (ALLOCATED(charI)) DEALLOCATE(charI)
                IF (ALLOCATED(charX)) DEALLOCATE(charX)
                IF (ALLOCATED(charI_prev)) DEALLOCATE(charI_prev)
                IF (ALLOCATED(charX_prev)) DEALLOCATE(charX_prev)
                IF (ALLOCATED(hdiv)) DEALLOCATE(hdiv)
             END IF
          END IF
       END IF
    END DO

    IF (ALLOCATED(pres)) DEALLOCATE(pres) 
    IF (ALLOCATED(pres_prev)) DEALLOCATE(pres_prev) 
    IF (ALLOCATED(dmyu_loc)) DEALLOCATE(dmyu_loc) 
    IF (ALLOCATED(d2myu_loc)) DEALLOCATE(d2myu_loc) 
  END SUBROUTINE user_evolutionary_liu_BC_Drhs 

  SUBROUTINE user_evolutionary_liu_BC_Drhs_diag (Drhs_diag_local, myu_loc_prev, myne_loc, mynloc, myjl, mymeth)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Drhs_diag_local
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc_prev

    INTEGER :: ie, i, ii, shift, jj
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION (:),     ALLOCATABLE :: tempdiag_loc
    REAL (pr), DIMENSION (:,:),   ALLOCATABLE :: charI, charX, charI_prev, charX_prev, hdiv
    REAL (pr), DIMENSION (mynloc,dim) :: du_diag_local, d2u_diag_local
    REAL (pr), DIMENSION (:,:),   ALLOCATABLE :: pres_prev
    REAL (pr), DIMENSION (:,:,:), ALLOCATABLE :: dmyu_loc, d2myu_loc
    REAL (pr) :: cp_prev, R_prev, curY_prev, faceval
    INTEGER :: l, nstp, locnvar, faceint

    locnvar=dim+Nspec+1    

    IF (ALLOCATED(tempdiag_loc)) DEALLOCATE(tempdiag_loc)
    ALLOCATE(tempdiag_loc(myne_loc*mynloc))
    CALL internal_Drhs_diag(tempdiag_loc,myu_loc_prev,mymeth,dim)
    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                DO jj=1,myne_loc
                   Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = tempdiag_loc((jj-1)*mynloc+iloc(1:nloc))  !from internal_Drhs_diag
                END DO
             END IF
          END IF
       END IF
    END DO
    IF (ALLOCATED(tempdiag_loc)) DEALLOCATE(tempdiag_loc) 

    IF (ALLOCATED(pres_prev)) DEALLOCATE(pres_prev) 
    IF (ALLOCATED(dmyu_loc)) DEALLOCATE(dmyu_loc) 
    IF (ALLOCATED(d2myu_loc)) DEALLOCATE(d2myu_loc) 
    ALLOCATE(pres_prev(mynloc,locnvar),dmyu_loc(locnvar,mynloc,dim),d2myu_loc(locnvar,mynloc,dim))
    CALL c_diff_diag(du_diag_local, d2u_diag_local, j_lev, mynloc, mymeth, mymeth, 10)

    DO nstp=1,mynloc
       curY_prev=1.0_pr-SUM(myu_loc_prev(nstp,nspc(1):nspc(Nspec-1)))/myu_loc_prev(nstp,nden) !Y0_Nspec
       cp_prev = curY_prev*cp_in(Nspec) 
       R_prev  = curY_prev/MW_in(Nspec)
       DO l=1,Nspec-1
          cp_prev = cp_prev + myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)*cp_in(l)  !cp0
          R_prev  = R_prev  + myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)/MW_in(l)  !R0
       END DO
       pres_prev(nstp,1) = (myu_loc_prev(nstp,neng)-0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden))/(cp_prev/R_prev-1.0_pr)  !pressure
    END DO
    DO i=1,dim
       pres_prev(:,1+i) = myu_loc_prev(:,nvel(i))/myu_loc_prev(:,nden)  !u0
    END DO
    DO i=1,Nspec-1
       pres_prev(:,dim+1+i) = myu_loc_prev(:,nspc(i))/myu_loc_prev(:,nden)  !Y0
    END DO 
    pres_prev(:,locnvar) = myu_loc_prev(:,nden) !rho0
 
    CALL c_diff_fast(pres_prev, dmyu_loc(:,:,:), d2myu_loc(:,:,:), myjl, mynloc, mymeth, 10, locnvar, 1, locnvar) 

    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                IF (ALLOCATED(charI)) DEALLOCATE(charI)
                IF (ALLOCATED(charX)) DEALLOCATE(charX)
                IF (ALLOCATED(charI_prev)) DEALLOCATE(charI_prev)
                IF (ALLOCATED(charX_prev)) DEALLOCATE(charX_prev)
                IF (ALLOCATED(hdiv)) DEALLOCATE(hdiv)
                ALLOCATE(charI(nloc,4),charX(nloc,3),charI_prev(nloc,3),charX_prev(nloc,1),hdiv(nloc,1))

                faceval=REAL(face(1),pr)
                faceint=(3-face(1))/2

                hdiv(1:nloc,1) = dmyu_loc(3,iloc(1:nloc),2)
                IF (dim==3) hdiv(1:nloc,1) = hdiv(1:nloc,1) + dmyu_loc(4,iloc(1:nloc),3)

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)))/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2u_diag_local(iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1) !cp0
                d2u_diag_local(iloc(1:nloc),2) = d2myu_loc(2,iloc(1:nloc),2) !R0
                d2myu_loc(4,iloc(1:nloc),2) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(3,iloc(1:nloc),2) = SQRT(d2myu_loc(4,iloc(1:nloc),2)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)

                charI_prev(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2)) * &
                                       (d2myu_loc(3,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1)) !u*(c^2*drho/dx - dp/dx)
                charI_prev(1:nloc,3) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2))) * &
                           (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)
                charI_prev(1:nloc,1) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2))) * &
                           (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u-c)*(dp/dx-rho*c*du/dx)

                DO jj=2,dim
                   charI_prev(1:nloc,2) = charI_prev(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * & 
                                   pres_prev(iloc(1:nloc),jj+1)*(d2myu_loc(3,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),jj) - dmyu_loc(1,iloc(1:nloc),jj)) !u_i*(c^2*drho/dx_i-dp/dx_i)
                   charI_prev(1:nloc,3) = charI_prev(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                                   pres_prev(iloc(1:nloc),jj+1) * (dmyu_loc(1,iloc(1:nloc),jj) + myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),jj))
                   charI_prev(1:nloc,1) = charI_prev(1:nloc,1) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2)))+1.0_pr)/2.0_pr * & 
                                   pres_prev(iloc(1:nloc),jj+1) * (dmyu_loc(1,iloc(1:nloc),jj) - myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),jj))
                END DO

                IF (pertchar) THEN   
                   charI_prev(1:nloc,3) = charI_prev(1:nloc,3) + faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2))) * rhoYg(faceint)
                   charI_prev(1:nloc,1) = charI_prev(1:nloc,1) + faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2))) * rhoYg(faceint)
                   charI_prev(1:nloc,2) = charI_prev(1:nloc,2) - faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*(d2myu_loc(3,iloc(1:nloc),2)**2*drho0(faceint) + rhoYg(faceint))
                END IF

                IF (PLpinf) THEN
                   charI_prev(1:nloc,3) = charI_prev(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   d2myu_loc(3,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )
                   charI_prev(1:nloc,1) = charI_prev(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   d2myu_loc(3,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )
                END IF

                charX_prev(1:nloc,1) = 0.5_pr/d2myu_loc(3,iloc(1:nloc),2)**2*(charI_prev(1:nloc,1)+charI_prev(1:nloc,3)+2.0_pr*charI_prev(1:nloc,2))
                IF (pertchar) charX_prev(1:nloc,1) = charX_prev(1:nloc,1) + pres_prev(iloc(1:nloc),2)*drho0(faceint)

                DO jj=1,myne_loc
                   IF (jj==nden) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = -myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)**2 !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = 0.0_pr  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2)/myu_loc_prev(iloc(1:nloc),nden)**2*(d2myu_loc(4,iloc(1:nloc),2)-1.0_pr) !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(4,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden) * &
                                                    (d2myu_loc(1,iloc(1:nloc),1)-pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden) ) !c_diag
                      charI(1:nloc,3) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)+d2myu_loc(3,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)* &
                                        (d2myu_loc(1,iloc(1:nloc),1)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) + &
                                        dmyu_loc(2,iloc(1:nloc),1)*(d2myu_loc(3,iloc(1:nloc),2)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2))) + &
                                        (d2myu_loc(2,iloc(1:nloc),1)+d2myu_loc(1,iloc(1:nloc),2))*(dmyu_loc(1,iloc(1:nloc),1) + &
                                        myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,1) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)-d2myu_loc(3,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)* &
                                        (d2myu_loc(1,iloc(1:nloc),1)-myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) - &
                                        dmyu_loc(2,iloc(1:nloc),1)*(d2myu_loc(3,iloc(1:nloc),2)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2))) + &
                                        (d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(1,iloc(1:nloc),2))*(dmyu_loc(1,iloc(1:nloc),1) - &
                                        myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,2) = (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                      ( pres_prev(iloc(1:nloc),2)*(du_diag_local(iloc(1:nloc),1)*(d2myu_loc(3,iloc(1:nloc),2)**2-d2myu_loc(1,iloc(1:nloc),1)) + &
                                        2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(locnvar,iloc(1:nloc),1)) + &
                                        d2myu_loc(2,iloc(1:nloc),1)*(d2myu_loc(3,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),1)-dmyu_loc(1,iloc(1:nloc),1)) )
                      DO ii=2,dim
                         charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                        (    -myu_loc_prev(iloc(1:nloc),nvel(ii))/myu_loc_prev(iloc(1:nloc),nden)**2*(dmyu_loc(1,iloc(1:nloc),1) + &
                                              myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) + &
                                              pres_prev(iloc(1:nloc),1+ii)*(du_diag_local(iloc(1:nloc),ii)* &
                                        (d2myu_loc(1,iloc(1:nloc),1)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) + &
                                        dmyu_loc(2,iloc(1:nloc),ii)*(d2myu_loc(3,iloc(1:nloc),2)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2))) )
                         charI(1:nloc,1) = charI(1:nloc,1) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                        (    -myu_loc_prev(iloc(1:nloc),nvel(ii))/myu_loc_prev(iloc(1:nloc),nden)**2*(dmyu_loc(1,iloc(1:nloc),1) - &
                                              myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) + &
                                              pres_prev(iloc(1:nloc),1+ii)*(du_diag_local(iloc(1:nloc),ii)* &
                                        (d2myu_loc(1,iloc(1:nloc),1)-myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) - &
                                        dmyu_loc(2,iloc(1:nloc),ii)*(d2myu_loc(3,iloc(1:nloc),2)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2))) )
                         charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                      ( pres_prev(iloc(1:nloc),1+ii)*(du_diag_local(iloc(1:nloc),ii)*(d2myu_loc(3,iloc(1:nloc),2)**2-d2myu_loc(1,iloc(1:nloc),1)) + &
                                        2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(locnvar,iloc(1:nloc),ii)) - &
                                        myu_loc_prev(iloc(1:nloc),nvel(ii))/myu_loc_prev(iloc(1:nloc),nden)**2 * &
                                        (d2myu_loc(3,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),ii)-dmyu_loc(1,iloc(1:nloc),ii)) )
                      END DO

                      IF (pertchar) THEN   
                         charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             (d2myu_loc(2,iloc(1:nloc),1) + d2myu_loc(1,iloc(1:nloc),2)) * rhoYg(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             (d2myu_loc(2,iloc(1:nloc),1) - d2myu_loc(1,iloc(1:nloc),2)) * rhoYg(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                                          ( -d2myu_loc(2,iloc(1:nloc),1)*(d2myu_loc(3,iloc(1:nloc),2)**2*drho0(faceint)+rhoYg(faceint)) &
                                                            -pres_prev(iloc(1:nloc),2)*2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint) )
                      END IF
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                      END IF

                      charX(1:nloc,1) = 0.5_pr/d2myu_loc(3,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)*charX_prev(1:nloc,1)

                      IF (pertchar) charX(1:nloc,1) = charX(1:nloc,1) + d2myu_loc(2,iloc(1:nloc),1)*drho0(faceint)   

                      IF( face(1) == 1  ) THEN                          ! Top
                         charI(1:nloc,1) = pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)  !beta-=u/c
                         charI(1:nloc,2) = 1.0_pr                                            !beta+=1
                         charI(1:nloc,3) = (d2myu_loc(2,iloc(1:nloc),1) - pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2))/d2myu_loc(3,iloc(1:nloc),2)  !beta-=u/c
                         charI(1:nloc,4) = 0.0_pr                                            !beta+=1
                      ELSE IF( face(1) == -1  ) THEN                    ! Bottom
                         charI(1:nloc,2) = pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)  !beta+=u/c
                         charI(1:nloc,1) = 1.0_pr                                            !beta-=1
                         charI(1:nloc,4) = (d2myu_loc(2,iloc(1:nloc),1) - pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2))/d2myu_loc(3,iloc(1:nloc),2)  !beta+=u/c
                         charI(1:nloc,3) = 0.0_pr                                            !beta-=1
                      END IF

                      Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) - charX(1:nloc,1) - 0.5_pr * &
                                  ( (charI(1:nloc,1)+charI(1:nloc,2))*(hdiv(1:nloc,1) - SUM(du_diag_local(iloc(1:nloc),2:dim)*myu_loc_prev(iloc(1:nloc),nvel(2):nvel(dim)),DIM=2) / &
                                    myu_loc_prev(iloc(1:nloc),nden)) + myu_loc_prev(iloc(1:nloc),nden)*hdiv(1:nloc,1)*(charI(1:nloc,3)+charI(1:nloc,4)) )  
                   ELSE IF (jj==nvel(1)) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = 1.0_pr/myu_loc_prev(iloc(1:nloc),nden) !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = 0.0_pr  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = -myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)*(d2myu_loc(4,iloc(1:nloc),2)-1.0_pr) !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(4,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),1) !c_diag
                      charI(1:nloc,3) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)+d2myu_loc(3,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)* &
                                        (d2myu_loc(1,iloc(1:nloc),1)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) + &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) + &
                                        (d2myu_loc(2,iloc(1:nloc),1)+d2myu_loc(1,iloc(1:nloc),2))*(dmyu_loc(1,iloc(1:nloc),1) + &
                                        myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,1) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)-d2myu_loc(3,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)* &
                                        (d2myu_loc(1,iloc(1:nloc),1)-myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) - &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) + &
                                        (d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(1,iloc(1:nloc),2))*(dmyu_loc(1,iloc(1:nloc),1)- &
                                        myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,2) = (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                      ( pres_prev(iloc(1:nloc),2)*(2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(locnvar,iloc(1:nloc),1) - &
                                        du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1)) + &
                                        d2myu_loc(2,iloc(1:nloc),1)*(d2myu_loc(3,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),1)-dmyu_loc(1,iloc(1:nloc),1)) )
                      DO ii=2,dim
                         charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( pres_prev(iloc(1:nloc),1+ii)*(du_diag_local(iloc(1:nloc),ii)* &
                                        (d2myu_loc(1,iloc(1:nloc),1)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) + &
                                        dmyu_loc(2,iloc(1:nloc),ii)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) )
                         charI(1:nloc,1) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( charI(1:nloc,1) + pres_prev(iloc(1:nloc),1+ii)*(du_diag_local(iloc(1:nloc),ii)* &
                                        (d2myu_loc(1,iloc(1:nloc),1)-myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) - &
                                        dmyu_loc(2,iloc(1:nloc),ii)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) )
                         charI(1:nloc,2) = (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                      ( charI(1:nloc,2) + pres_prev(iloc(1:nloc),1+ii)*(2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(locnvar,iloc(1:nloc),ii) - &
                                        du_diag_local(iloc(1:nloc),ii)*d2myu_loc(1,iloc(1:nloc),1)) )
                      END DO
                      IF (pertchar) THEN   
                         charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             (d2myu_loc(2,iloc(1:nloc),1) + d2myu_loc(1,iloc(1:nloc),2)) * rhoYg(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             (d2myu_loc(2,iloc(1:nloc),1) - d2myu_loc(1,iloc(1:nloc),2)) * rhoYg(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                                           ( -d2myu_loc(2,iloc(1:nloc),1)*(d2myu_loc(3,iloc(1:nloc),2)**2*drho0(faceint)+rhoYg(faceint)) &
                                                             -pres_prev(iloc(1:nloc),2)*2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint) )
                      END IF
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                      END IF

                      charX(1:nloc,1) = 0.5_pr/d2myu_loc(3,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)*charX_prev(1:nloc,1)
                      charX(1:nloc,2) = 0.5_pr/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(3,iloc(1:nloc),2) * (charI(1:nloc,3)-charI(1:nloc,1) - &
                                                     d2myu_loc(1,iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)*(charI_prev(1:nloc,3)-charI_prev(1:nloc,1)))
                      IF (pertchar) charX(1:nloc,1) = charX(1:nloc,1) + d2myu_loc(2,iloc(1:nloc),1)*drho0(faceint)
   
                      IF( face(1) == 1  ) THEN                          ! Top
                         charI(1:nloc,1) = pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)  !beta-=u/c
                         charI(1:nloc,2) = 1.0_pr                                            !beta+=1
                         charI(1:nloc,3) = (d2myu_loc(2,iloc(1:nloc),1) - pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2))/d2myu_loc(3,iloc(1:nloc),2)  !beta-=u/c
                         charI(1:nloc,4) = 0.0_pr                                            !beta+=1
                      ELSE IF( face(1) == -1  ) THEN                    ! Bottom
                         charI(1:nloc,2) = pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)  !beta+=u/c
                         charI(1:nloc,1) = 1.0_pr                                            !beta-=1
                         charI(1:nloc,4) = (d2myu_loc(2,iloc(1:nloc),1) - pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2))/d2myu_loc(3,iloc(1:nloc),2)  !beta+=u/c
                         charI(1:nloc,3) = 0.0_pr                                            !beta-=1
                      END IF

                      Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) - d2myu_loc(2,iloc(1:nloc),1)*charX_prev(1:nloc,1) - &
                                                     pres_prev(iloc(1:nloc),2)*charX(1:nloc,1) - myu_loc_prev(iloc(1:nloc),nden)*charX(1:nloc,2) - hdiv(1:nloc,1)/2.0_pr * &
                                  ( (charI(1:nloc,1)+charI(1:nloc,2)) + (charI(1:nloc,3)+charI(1:nloc,4))*myu_loc_prev(iloc(1:nloc),nvel(1)) + &
                                    (charI(1:nloc,2)-charI(1:nloc,1))*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2) + &
                                                                        (charI(1:nloc,4)-charI(1:nloc,3))*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2) ) 
                   ELSE IF (jj>=nvel(2) .AND. jj<=nvel(dim)) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = 0.0_pr !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = 0.0_pr  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = -myu_loc_prev(iloc(1:nloc),jj)/myu_loc_prev(iloc(1:nloc),nden)*(d2myu_loc(4,iloc(1:nloc),2)-1.0_pr) !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(4,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),1) !c_diag
                      charI(1:nloc,3) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)+d2myu_loc(3,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) + &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) + &
                                        d2myu_loc(1,iloc(1:nloc),2)*(dmyu_loc(1,iloc(1:nloc),1)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) + &
                                        (dmyu_loc(1,iloc(1:nloc),jj-nvel(1)+1)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),jj-nvel(1)+1)) / &
                                        myu_loc_prev(iloc(1:nloc),nden) )
                      charI(1:nloc,1) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)-d2myu_loc(3,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) - &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) - &
                                        d2myu_loc(1,iloc(1:nloc),2)*(dmyu_loc(1,iloc(1:nloc),1)-myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) + &
                                        (dmyu_loc(1,iloc(1:nloc),jj-nvel(1)+1)-myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),jj-nvel(1)+1)) / &
                                        myu_loc_prev(iloc(1:nloc),nden) )
                      charI(1:nloc,2) = (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                      ( pres_prev(iloc(1:nloc),2)*(2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(locnvar,iloc(1:nloc),1) - &
                                        du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1)) - &
                                        (d2myu_loc(3,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),jj-nvel(1)+1)-dmyu_loc(1,iloc(1:nloc),jj-nvel(1)+1))/myu_loc_prev(iloc(1:nloc),nden) )
                      DO ii=2,dim
                         charI(1:nloc,3) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( charI(1:nloc,3) + pres_prev(iloc(1:nloc),1+ii)*(du_diag_local(iloc(1:nloc),ii)*d2myu_loc(1,iloc(1:nloc),1) + &
                                        dmyu_loc(2,iloc(1:nloc),ii)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) )
                         charI(1:nloc,1) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( charI(1:nloc,1) + pres_prev(iloc(1:nloc),1+ii)*(du_diag_local(iloc(1:nloc),ii)*d2myu_loc(1,iloc(1:nloc),1) - &
                                        dmyu_loc(2,iloc(1:nloc),ii)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) )
                         charI(1:nloc,2) = (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                      ( charI(1:nloc,2) + pres_prev(iloc(1:nloc),1+ii)*(2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(locnvar,iloc(1:nloc),ii) - &
                                        du_diag_local(iloc(1:nloc),ii)*d2myu_loc(1,iloc(1:nloc),1)) )
                      END DO
                      charI(1:nloc,4) = (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                      ( (SUM(pres_prev(iloc(1:nloc),2:dim+1)*du_diag_local(iloc(1:nloc),1:dim),DIM=2)+dmyu_loc(jj-nvel(1)+2,iloc(1:nloc),jj-nvel(1)+1)) / &
                                        myu_loc_prev(iloc(1:nloc),nden) )
                      IF (pertchar) THEN   
                         charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                            d2myu_loc(1,iloc(1:nloc),2) * rhoYg(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                            d2myu_loc(1,iloc(1:nloc),2) * rhoYg(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) - (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                            pres_prev(iloc(1:nloc),2)*2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint)
                      END IF
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                      END IF

                      charX(1:nloc,1) = 0.5_pr/d2myu_loc(3,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)*charX_prev(1:nloc,1)
                      charX(1:nloc,3) = charI(1:nloc,4)

                      IF( face(1) == 1  ) THEN                          ! Top
                         charI(1:nloc,1) = pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)  !beta-=u/c
                         charI(1:nloc,2) = 1.0_pr                                            !beta+=1
                         charI(1:nloc,3) = -pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)**2*d2myu_loc(1,iloc(1:nloc),2)  !beta-=u/c
                         charI(1:nloc,4) = 0.0_pr                                            !beta+=1
                      ELSE IF( face(1) == -1  ) THEN                    ! Bottom
                         charI(1:nloc,2) = pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)  !beta+=u/c
                         charI(1:nloc,1) = 1.0_pr                                            !beta-=1
                         charI(1:nloc,4) = -pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)**2*d2myu_loc(1,iloc(1:nloc),2)  !beta+=u/c
                         charI(1:nloc,3) = 0.0_pr                                            !beta-=1
                      END IF

                      Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) - (charX_prev(1:nloc,1)+myu_loc_prev(iloc(1:nloc),jj)*charX(1:nloc,1)) / &
                                                     myu_loc_prev(iloc(1:nloc),nden) - myu_loc_prev(iloc(1:nloc),nden)*charX(1:nloc,3) - &
                                                     d2myu_loc(1,iloc(1:nloc),1)*du_diag_local(iloc(1:nloc),jj-nvel(1)+1) + 0.5_pr * &
                            ( (charI(1:nloc,1)+charI(1:nloc,2))*(hdiv(1:nloc,1) + myu_loc_prev(iloc(1:nloc),jj)/myu_loc_prev(iloc(1:nloc),nden)*du_diag_local(iloc(1:nloc),jj-nvel(1)+1)) + &
                              (charI(1:nloc,3)+charI(1:nloc,4))*myu_loc_prev(iloc(1:nloc),jj)*hdiv(1:nloc,1) )
                   ELSE IF (jj==neng) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = 0.0_pr !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = 0.0_pr  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(4,iloc(1:nloc),2)-1.0_pr !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(4,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),1) !c_diag
                      
                      charI(1:nloc,3) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)+d2myu_loc(3,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) + &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) + &
                                        d2myu_loc(1,iloc(1:nloc),2)*(dmyu_loc(1,iloc(1:nloc),1)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,1) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)-d2myu_loc(3,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) - &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) - &
                                        d2myu_loc(1,iloc(1:nloc),2)*(dmyu_loc(1,iloc(1:nloc),1)-myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2)) * &
                                    (2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(locnvar,iloc(1:nloc),1) - du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1))
                      DO ii=2,dim
                         charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( pres_prev(iloc(1:nloc),1+ii)*(du_diag_local(iloc(1:nloc),ii)*d2myu_loc(1,iloc(1:nloc),1) + &
                                        dmyu_loc(2,iloc(1:nloc),ii)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) )
                         charI(1:nloc,1) = charI(1:nloc,1) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( pres_prev(iloc(1:nloc),1+ii)*(du_diag_local(iloc(1:nloc),ii)*d2myu_loc(1,iloc(1:nloc),1) - &
                                        dmyu_loc(2,iloc(1:nloc),ii)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) )
                         charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                      ( pres_prev(iloc(1:nloc),1+ii)*(2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(locnvar,iloc(1:nloc),ii) - &
                                        du_diag_local(iloc(1:nloc),ii)*d2myu_loc(1,iloc(1:nloc),1)) )
                      END DO
                      IF (pertchar) THEN   
                         charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             d2myu_loc(1,iloc(1:nloc),2) * rhoYg(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             d2myu_loc(1,iloc(1:nloc),2) * rhoYg(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) - (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                                             pres_prev(iloc(1:nloc),2)*2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint)
                      END IF
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                      END IF

                      charX(1:nloc,1) = 0.5_pr/d2myu_loc(3,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)*charX_prev(1:nloc,1)
                      charX(1:nloc,2) = 0.5_pr/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(3,iloc(1:nloc),2) * (charI(1:nloc,3)-charI(1:nloc,1) - &
                                                     d2myu_loc(1,iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)*(charI_prev(1:nloc,3)-charI_prev(1:nloc,1)))
                      charX(1:nloc,3) = 0.5_pr*(charI(1:nloc,1)+charI(1:nloc,3))

                      IF( face(1) == 1  ) THEN                          ! Top
                         charI(1:nloc,1) = pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)  !beta-=u/c
                         charI(1:nloc,2) = 1.0_pr                                            !beta+=1
                         charI(1:nloc,3) = -pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)**2*d2myu_loc(1,iloc(1:nloc),2)  !beta-=u/c
                         charI(1:nloc,4) = 0.0_pr                                            !beta+=1
                      ELSE IF( face(1) == -1  ) THEN                    ! Bottom
                         charI(1:nloc,2) = pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)  !beta+=u/c
                         charI(1:nloc,1) = 1.0_pr                                            !beta-=1
                         charI(1:nloc,4) = -pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)**2*d2myu_loc(1,iloc(1:nloc),2)  !beta+=u/c
                         charI(1:nloc,3) = 0.0_pr                                            !beta-=1
                      END IF

                      Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) - 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2) / &
                                        myu_loc_prev(iloc(1:nloc),nden)**2*charX(1:nloc,1) - myu_loc_prev(iloc(1:nloc),nvel(1))*charX(1:nloc,2) - &
                                        1.0_pr/(d2myu_loc(4,iloc(1:nloc),2)-1.0_pr)*charX(1:nloc,3) - &
                                        SUM(pres_prev(iloc(1:nloc),3:dim+1)*du_diag_local(iloc(1:nloc),2:dim),DIM=2)*d2myu_loc(1,iloc(1:nloc),1) - hdiv(1:nloc,1)/2.0_pr * &
                                        ( (charI(1:nloc,1)+charI(1:nloc,2))*(1.0_pr+d2myu_loc(1,iloc(1:nloc),1)) + &
                                          (charI(1:nloc,3)+charI(1:nloc,4))*(myu_loc_prev(iloc(1:nloc),neng)+pres_prev(iloc(1:nloc),1)) + &
                                          (charI(1:nloc,2)-charI(1:nloc,1))*myu_loc_prev(iloc(1:nloc),nvel(1))*d2myu_loc(1,iloc(1:nloc),2) + &
                                          (charI(1:nloc,4)-charI(1:nloc,3))*myu_loc_prev(iloc(1:nloc),nvel(1))*d2myu_loc(3,iloc(1:nloc),2) ) 
                   ELSE IF (jj>=nspc(1) .AND. jj<=nspc(Nspec-1)) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = 0.0_pr !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = (d2u_diag_local(iloc(1:nloc),1)/MW_in(jj-nspc(1)+1) - d2u_diag_local(iloc(1:nloc),2)*cp_in(jj-nspc(1)+1)) / &
                                                    myu_loc_prev(iloc(1:nloc),nden)/(d2u_diag_local(iloc(1:nloc),1)-d2u_diag_local(iloc(1:nloc),2))**2  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = (myu_loc_prev(iloc(1:nloc),neng) - 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2) / &
                                                    myu_loc_prev(iloc(1:nloc),nden))*d2myu_loc(2,iloc(1:nloc),2) !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/d2myu_loc(3,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden) * &
                                                    (d2myu_loc(2,iloc(1:nloc),2)*pres_prev(iloc(1:nloc),1)+d2myu_loc(4,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1)) !c_diag

                      charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)+d2myu_loc(3,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) + &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) + &
                                        d2myu_loc(1,iloc(1:nloc),2)*(dmyu_loc(1,iloc(1:nloc),1)+myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,1) = (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( (pres_prev(iloc(1:nloc),2)-d2myu_loc(3,iloc(1:nloc),2))*(du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) - &
                                        dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) - &
                                        d2myu_loc(1,iloc(1:nloc),2)*(dmyu_loc(1,iloc(1:nloc),1)-myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(3,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) )
                      charI(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*(2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(locnvar,iloc(1:nloc),1) - &
                                                                   du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1))
                      DO ii=2,dim
                         charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( pres_prev(iloc(1:nloc),1+ii)*(du_diag_local(iloc(1:nloc),ii)*d2myu_loc(1,iloc(1:nloc),1) + &
                                        dmyu_loc(2,iloc(1:nloc),ii)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) )
                         charI(1:nloc,1) = charI(1:nloc,1) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                      ( pres_prev(iloc(1:nloc),1+ii)*(du_diag_local(iloc(1:nloc),ii)*d2myu_loc(1,iloc(1:nloc),1) - &
                                        dmyu_loc(2,iloc(1:nloc),ii)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) )
                         charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2) )+1.0_pr)/2.0_pr * &
                                      ( pres_prev(iloc(1:nloc),1+ii)*(2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(locnvar,iloc(1:nloc),ii) - &
                                        du_diag_local(iloc(1:nloc),ii)*d2myu_loc(1,iloc(1:nloc),1)) )
                      END DO
                      charI(1:nloc,4) = (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2) )+1.0_pr)/2.0_pr * &
                                        SUM(pres_prev(iloc(1:nloc),2:dim+1)*du_diag_local(iloc(1:nloc),1:dim),DIM=2)/myu_loc_prev(iloc(1:nloc),nden)
                      IF (pertchar) THEN   
                         charI(1:nloc,3) = charI(1:nloc,3) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                               d2myu_loc(1,iloc(1:nloc),2) * rhoYg(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                               d2myu_loc(1,iloc(1:nloc),2) * rhoYg(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) - (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2) )+1.0_pr)/2.0_pr * &
                                                               pres_prev(iloc(1:nloc),2)*2.0_pr*d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint)
                      END IF

                      charX(1:nloc,1) = 0.5_pr/d2myu_loc(3,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)*charX_prev(1:nloc,1)
                      charX(1:nloc,3) = charI(1:nloc,4)

                      IF( face(1) == 1  ) THEN                          ! Top
                         charI(1:nloc,1) = pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)  !beta-=u/c
                         charI(1:nloc,2) = 1.0_pr                                            !beta+=1
                         charI(1:nloc,3) = -pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)**2*d2myu_loc(1,iloc(1:nloc),2)  !beta-=u/c
                         charI(1:nloc,4) = 0.0_pr                                            !beta+=1
                      ELSE IF( face(1) == -1  ) THEN                    ! Bottom
                         charI(1:nloc,2) = pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)  !beta+=u/c
                         charI(1:nloc,1) = 1.0_pr                                            !beta-=1
                         charI(1:nloc,4) = -pres_prev(iloc(1:nloc),2)/d2myu_loc(3,iloc(1:nloc),2)**2*d2myu_loc(1,iloc(1:nloc),2)  !beta+=u/c
                         charI(1:nloc,3) = 0.0_pr                                            !beta-=1
                      END IF

                      Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) - (charX_prev(1:nloc,1)+myu_loc_prev(iloc(1:nloc),jj)*charX(1:nloc,1)) / &
                                                     myu_loc_prev(iloc(1:nloc),nden) - myu_loc_prev(iloc(1:nloc),nden)*charX(1:nloc,3) - hdiv(1:nloc,1)/2.0_pr * &
                                                    (charI(1:nloc,1)+charI(1:nloc,2) + (charI(1:nloc,3)+charI(1:nloc,4))*myu_loc_prev(iloc(1:nloc),jj))
                   END IF 
                END DO
                IF (ALLOCATED(charI)) DEALLOCATE(charI)
                IF (ALLOCATED(charX)) DEALLOCATE(charX)
                IF (ALLOCATED(charI_prev)) DEALLOCATE(charI_prev)
                IF (ALLOCATED(charX_prev)) DEALLOCATE(charX_prev)
             END IF
          END IF
       END IF
    END DO
  END SUBROUTINE user_evolutionary_liu_BC_Drhs_diag 

  SUBROUTINE user_evolutionary_addon_BC_rhs (myrhs_loc, myu_loc, myne_loc, mynloc, myjl, mymeth)
    !--ADDON only cancels (u +/- c) inflow characteristic, does not consider u inflow 
    IMPLICIT NONE 
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: myrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc

    INTEGER :: ie, i, ii, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION (mynloc,2):: pres
    REAL (pr), DIMENSION (2,mynloc,dim) :: dmyu_loc, d2myu_loc
    REAL (pr) :: cp, R, curY
    INTEGER :: l, nstp

    DO nstp=1,mynloc
       curY=1.0_pr-SUM(myu_loc(nstp,nspc(1):nspc(Nspec-1)))/myu_loc(nstp,nden) !Y_Nspec
       cp = curY*cp_in(Nspec)
       R = curY/MW_in(Nspec)
       DO l=1,Nspec-1
          cp = cp + myu_loc(nstp,nspc(l))/myu_loc(nstp,nden)*cp_in(l)  !cp
          R  = R  + myu_loc(nstp,nspc(l))/myu_loc(nstp,nden)/MW_in(l)  !R
       END DO
       pres(nstp,1) = (myu_loc(nstp,neng)-0.5_pr*SUM(myu_loc(nstp,nvel(1):nvel(dim))**2)/myu_loc(nstp,nden))/(cp/R-1.0_pr)  !pressure
    END DO
    pres(:,2) = myu_loc(:,nvel(1))/myu_loc(:,nden)  !u 

    CALL c_diff_fast(pres, dmyu_loc(:,:,:), d2myu_loc(:,:,:), myjl, mynloc, mymeth, 10, 2, 1, 2) ! du_i/dx_j & dT/dx_j

    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1)))/myu_loc(iloc(1:nloc),nden) !Y_Nspec
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)*cp_in(l)  !cp
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)/MW_in(l)  !R
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma=cp/(cp-R)
                d2myu_loc(1,iloc(1:nloc),2) = SQRT(d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),1)/myu_loc(iloc(1:nloc),nden))  !c=SQRT(gamma*P/rho)
                pres(iloc(1:nloc),1) = (pres(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) * &
                            (dmyu_loc(1,iloc(1:nloc),1) - myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u-c)*(dp/dx-rho*c*du/dx)
                pres(iloc(1:nloc),2) = (pres(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) * &
                            (dmyu_loc(1,iloc(1:nloc),1) + myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)
             END IF
             IF( face(1) == 1  ) THEN                          ! Top
                myrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = myrhs_loc((nden-1)*mynloc+iloc(1:nloc)) + 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*pres(iloc(1:nloc),1)
                myrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) = myrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) + &
                         0.5_pr/d2myu_loc(1,iloc(1:nloc),2)*(myu_loc(iloc(1:nloc),nvel(1))/myu_loc(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)-1.0_pr)*pres(iloc(1:nloc),1)
                DO ii=nvel(2),nvel(dim)
                   myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc(iloc(1:nloc),ii)/myu_loc(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*pres(iloc(1:nloc),1)
                END DO
                myrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = myrhs_loc((neng-1)*mynloc+iloc(1:nloc)) + 0.5_pr* &
                         ( 0.5_pr*SUM(myu_loc(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2)/myu_loc(iloc(1:nloc),nden)**2/d2myu_loc(1,iloc(1:nloc),2)**2 &
                            - myu_loc(iloc(1:nloc),nvel(1))/myu_loc(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2) + 1.0_pr/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr) )*pres(iloc(1:nloc),1)
                DO ii=nspc(1),nspc(Nspec-1)
                   myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc(iloc(1:nloc),ii)/myu_loc(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*pres(iloc(1:nloc),1)
                END DO
             ELSE IF( face(1) == -1  ) THEN                    ! Bottom
                myrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = myrhs_loc((nden-1)*mynloc+iloc(1:nloc)) + 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*pres(iloc(1:nloc),2)
                myrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) = myrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) + &
                         0.5_pr/d2myu_loc(1,iloc(1:nloc),2)*(myu_loc(iloc(1:nloc),nvel(1))/myu_loc(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)+1.0_pr)*pres(iloc(1:nloc),2)
                DO ii=nvel(2),nvel(dim)
                   myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc(iloc(1:nloc),ii)/myu_loc(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*pres(iloc(1:nloc),2)
                END DO
                myrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = myrhs_loc((neng-1)*mynloc+iloc(1:nloc)) + 0.5_pr* &
                         ( 0.5_pr*SUM(myu_loc(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2)/myu_loc(iloc(1:nloc),nden)**2/d2myu_loc(1,iloc(1:nloc),2)**2 &
                            + myu_loc(iloc(1:nloc),nvel(1))/myu_loc(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2) + 1.0_pr/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr) )*pres(iloc(1:nloc),2)
                DO ii=nspc(1),nspc(Nspec-1)
                   myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc(iloc(1:nloc),ii)/myu_loc(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*pres(iloc(1:nloc),2)
                END DO
             END IF
          END IF
       END IF
    END DO

  END SUBROUTINE user_evolutionary_addon_BC_rhs 

  SUBROUTINE user_evolutionary_addon_BC_Drhs (Dmyrhs_loc, myu_loc, myu_loc_prev, myne_loc, mynloc, myjl, mymeth)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Dmyrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc, myu_loc_prev

    INTEGER :: ie, i, ii, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION (mynloc,2):: pres, pres_prev
    REAL (pr), DIMENSION (2,mynloc,dim) :: dmyu_loc, d2myu_loc
    REAL (pr) :: cp, R, curY, cp_prev, R_prev, curY_prev
    INTEGER :: l, nstp

    DO nstp=1,mynloc
       curY_prev=1.0_pr-SUM(myu_loc_prev(nstp,nspc(1):nspc(Nspec-1)))/myu_loc_prev(nstp,nden) !Y0_Nspec
       curY=(-SUM(myu_loc(nstp,nspc(1):nspc(Nspec-1)))-curY_prev*myu_loc(nstp,nden))/myu_loc_prev(nstp,nden) !Y'_Nspec
       R  = curY/MW_in(Nspec)  !R'_Nspec
       cp = curY*cp_in(Nspec)  !cp'_Nspec
       cp_prev = curY_prev*cp_in(Nspec) 
       R_prev  = curY_prev/MW_in(Nspec)
       DO l=1,Nspec-1
          cp = cp + (myu_loc(nstp,nspc(l))-myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)*myu_loc(nstp,nden))/myu_loc_prev(nstp,nden)*cp_in(l)  !cp'
          R  = R  + (myu_loc(nstp,nspc(l))-myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)*myu_loc(nstp,nden))/myu_loc_prev(nstp,nden)/MW_in(l)  !R'
          cp_prev = cp_prev + myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)*cp_in(l)  !cp0
          R_prev  = R_prev  + myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)/MW_in(l)  !R0
       END DO
       pres_prev(nstp,1) = (myu_loc_prev(nstp,neng)-0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden))/(cp_prev/R_prev-1.0_pr)  !pressure
       pres(nstp,1) = (myu_loc_prev(nstp,neng)-0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden))*(cp_prev*R-cp*R_prev)/(cp_prev-R_prev)**2 +  &
                (myu_loc(nstp,neng)+0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden)**2*myu_loc(nstp,nden) -  &
                 SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))*myu_loc(nstp,nvel(1):nvel(dim)))/myu_loc_prev(nstp,nden) ) /  &
                (cp_prev/R_prev-1.0_pr)
    END DO
    pres_prev(:,2) = myu_loc_prev(:,nvel(1))/myu_loc_prev(:,nden)  !u0
    pres(:,2) = (myu_loc(:,nvel(1)) - myu_loc_prev(:,nvel(1))*myu_loc(:,nden)/myu_loc_prev(:,nden) )/myu_loc_prev(:,nden) !u'
 
    CALL c_diff_fast(pres, dmyu_loc(:,:,:), d2myu_loc(:,:,:), myjl, mynloc, mymeth, 10, 2, 1, 2) ! dp'/dx, du'/dx

    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)))/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = SQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)
                dmyu_loc(1,iloc(1:nloc),2) = (pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) * &
                                  (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u0-c0)*(dp'/dx-rho0*c0*du'/dx)
                dmyu_loc(2,iloc(1:nloc),2) = (pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) * & 
                                  (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u0+c0)*(dp'/dx+rho0*c0*du'/dx)
             END IF
             IF( face(1) == 1  ) THEN                          ! Top
                Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) + 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(1,iloc(1:nloc),2)
                Dmyrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) + &
                         0.5_pr/d2myu_loc(1,iloc(1:nloc),2)*(myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)-1.0_pr)*dmyu_loc(1,iloc(1:nloc),2)
                DO ii=nvel(2),nvel(dim)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(1,iloc(1:nloc),2)
                END DO
                Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) + 0.5_pr* &
                         ( 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2)/myu_loc_prev(iloc(1:nloc),nden)**2/d2myu_loc(1,iloc(1:nloc),2)**2 &
                            - myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2) + 1.0_pr/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr) ) * &
                              dmyu_loc(1,iloc(1:nloc),2)
                DO ii=nspc(1),nspc(Nspec-1)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(1,iloc(1:nloc),2)
                END DO
             ELSE IF( face(1) == -1  ) THEN                    ! Bottom
                Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) + 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(2,iloc(1:nloc),2)
                Dmyrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) + &
                         0.5_pr/d2myu_loc(1,iloc(1:nloc),2)*(myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)+1.0_pr)*dmyu_loc(2,iloc(1:nloc),2)
                DO ii=nvel(2),nvel(dim)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(2,iloc(1:nloc),2)
                END DO
                Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) + 0.5_pr* &
                         ( 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2)/myu_loc_prev(iloc(1:nloc),nden)**2/d2myu_loc(1,iloc(1:nloc),2)**2 &
                            + myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2) + 1.0_pr/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr) ) * &
                              dmyu_loc(2,iloc(1:nloc),2)
                DO ii=nspc(1),nspc(Nspec-1)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(2,iloc(1:nloc),2)
                END DO
             END IF
          END IF
       END IF
    END DO

    CALL c_diff_fast(pres_prev, dmyu_loc(:,:,:), d2myu_loc(:,:,:), myjl, mynloc, mymeth, 10, 2, 1, 2) ! dp0/dx, du0/dx

    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)))/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = SQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)
 
                dmyu_loc(2,iloc(1:nloc),2) = (-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1))) - (myu_loc_prev(iloc(1:nloc),nden)-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)))) & 
                                             /myu_loc_prev(iloc(1:nloc),nden)*myu_loc(iloc(1:nloc),nden) )/myu_loc_prev(iloc(1:nloc),nden)  !Y'_Nspec
                dmyu_loc(1,iloc(1:nloc),2) = dmyu_loc(2,iloc(1:nloc),2)*cp_in(Nspec) !cp'_Nspec
                dmyu_loc(2,iloc(1:nloc),2) = dmyu_loc(2,iloc(1:nloc),2)/MW_in(Nspec) !R'_Nspec
                DO l=1,Nspec-1
                   dmyu_loc(1,iloc(1:nloc),2)  = dmyu_loc(1,iloc(1:nloc),2)  + (myu_loc(iloc(1:nloc),nspc(l)) - &
                                 myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*myu_loc(iloc(1:nloc),nden))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp'
                   dmyu_loc(2,iloc(1:nloc),2)  = dmyu_loc(2,iloc(1:nloc),2)  + (myu_loc(iloc(1:nloc),nspc(l)) - &
                                 myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*myu_loc(iloc(1:nloc),nden))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R'
                END DO
                dmyu_loc(1,iloc(1:nloc),2) = (d2myu_loc(2,iloc(1:nloc),1)*dmyu_loc(2,iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),2)) / &
                                             (d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))**2  !gamma'=(cp0*R'-cp'*R0)/(cp0-R0)^2
                dmyu_loc(2,iloc(1:nloc),2) = 0.5_pr/SQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden)) * &
                        (d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),1)+dmyu_loc(1,iloc(1:nloc),2)*pres_prev(iloc(1:nloc),1))/myu_loc_prev(iloc(1:nloc),nden) - &
                        d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden)**2*myu_loc(iloc(1:nloc),nden)  !c'=1/2/SQRT(gamma0*P0/rho0)*(gamma*P/rho)'

                pres_prev(iloc(1:nloc),1) = -(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) * &
                                  (myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(2,iloc(1:nloc),2)+myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) * &
                                  dmyu_loc(2,iloc(1:nloc),1)   ! -(u0-c0)*(rho*c)'*du0/dx
                pres_prev(iloc(1:nloc),2) =  (pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) * &
                                  (myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(2,iloc(1:nloc),2)+myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)) * &
                                  dmyu_loc(2,iloc(1:nloc),1)   !  (u0+c0)*(rho*c)'*du0/dx
             END IF
             IF( face(1) == 1  ) THEN                          ! Top
                Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) + 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*pres_prev(iloc(1:nloc),1)
                Dmyrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) + &
                         0.5_pr/d2myu_loc(1,iloc(1:nloc),2)*(myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)-1.0_pr)*pres_prev(iloc(1:nloc),1)
                DO ii=nvel(2),nvel(dim)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*pres_prev(iloc(1:nloc),1)
                END DO
                Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) + 0.5_pr* &
                         ( 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2)/myu_loc_prev(iloc(1:nloc),nden)**2/d2myu_loc(1,iloc(1:nloc),2)**2 &
                            - myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2) + 1.0_pr/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr) ) * &
                              pres_prev(iloc(1:nloc),1)
                DO ii=nspc(1),nspc(Nspec-1)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*pres_prev(iloc(1:nloc),1)
                END DO
             ELSE IF( face(1) == -1  ) THEN                    ! Bottom
                Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) + 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*pres_prev(iloc(1:nloc),2)
                Dmyrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) + &
                         0.5_pr/d2myu_loc(1,iloc(1:nloc),2)*(myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)+1.0_pr)*pres_prev(iloc(1:nloc),2)
                DO ii=nvel(2),nvel(dim)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*pres_prev(iloc(1:nloc),2)
                END DO
                Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) + 0.5_pr* &
                         ( 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2)/myu_loc_prev(iloc(1:nloc),nden)**2/d2myu_loc(1,iloc(1:nloc),2)**2 &
                            + myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2) + 1.0_pr/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr) ) * &
                              pres_prev(iloc(1:nloc),2)
                DO ii=nspc(1),nspc(Nspec-1)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*pres_prev(iloc(1:nloc),2)
                END DO
             END IF
             IF (ABS(face(1)) == 1) THEN
                pres_prev(iloc(1:nloc),1) = dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)  !dp0/dx-rho0*c0*du0/dx
                pres_prev(iloc(1:nloc),2) = dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)  !dp0/dx+rho0*c0*du0/dx
                pres(iloc(1:nloc),1) = (pres(iloc(1:nloc),2)-dmyu_loc(2,iloc(1:nloc),2)) * pres_prev(iloc(1:nloc),1)  ! (u'-c')*(dp0/dx-rho0*c0*du0/dx)
                pres(iloc(1:nloc),2) = (pres(iloc(1:nloc),2)+dmyu_loc(2,iloc(1:nloc),2)) * pres_prev(iloc(1:nloc),2)  ! (u'+c')*(dp0/dx+rho0*c0*du0/dx)
                pres_prev(iloc(1:nloc),1) = (myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)-d2myu_loc(1,iloc(1:nloc),2)) * &
                                             pres_prev(iloc(1:nloc),1)  ! (u0-c0)*(dp0/dx-rho0*c0*du0/dx)
                pres_prev(iloc(1:nloc),2) = (myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)+d2myu_loc(1,iloc(1:nloc),2)) * &
                                             pres_prev(iloc(1:nloc),2)  ! (u0+c0)*(dp0/dx+rho0*c0*du0/dx)

             END IF
             IF( face(1) == 1  ) THEN                          ! Top
                Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) + 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*pres(iloc(1:nloc),1) &
                                                           - dmyu_loc(2,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)**3*pres_prev(iloc(1:nloc),1)
                Dmyrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) + &
                         0.5_pr/d2myu_loc(1,iloc(1:nloc),2)*(myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)-1.0_pr)*pres(iloc(1:nloc),1) &
                         + 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2 * &
                         (myu_loc(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)-myu_loc_prev(iloc(1:nloc),nvel(1))*myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden)**2 &
                          - dmyu_loc(2,iloc(1:nloc),2)*(2.0_pr*myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)-1.0_pr)) &
                         * pres_prev(iloc(1:nloc),1)
                DO ii=nvel(2),nvel(dim)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*pres(iloc(1:nloc),1) + &
                            (0.5_pr*(myu_loc(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden) - &
                             myu_loc_prev(iloc(1:nloc),ii)*myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden)**2) - &
                             myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(2,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)) &
                             /d2myu_loc(1,iloc(1:nloc),2)**2*pres_prev(iloc(1:nloc),1)
                END DO
                Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) + 0.5_pr* &
                         ( 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2)/myu_loc_prev(iloc(1:nloc),nden)**2/d2myu_loc(1,iloc(1:nloc),2)**2 &
                            - myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2) + 1.0_pr/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr) ) &
                              * pres(iloc(1:nloc),1) + 0.5_pr * &
                              ((SUM(myu_loc(iloc(1:nloc),nvel(1):nvel(dim))*myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim)),DIM=2) - &
                                SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2) * &
                                (myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden) + dmyu_loc(2,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)) ) / &
                                 myu_loc_prev(iloc(1:nloc),nden)**2/d2myu_loc(1,iloc(1:nloc),2)**2 &
                               - &
                                (myu_loc(iloc(1:nloc),nvel(1)) - myu_loc_prev(iloc(1:nloc),nvel(1)) * &
                                 (myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden) + dmyu_loc(2,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)) ) / &
                                 myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2) &
                               - &
                                dmyu_loc(1,iloc(1:nloc),2)/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr)**2    ) & 
                              * pres_prev(iloc(1:nloc),1)
                DO ii=nspc(1),nspc(Nspec-1)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*pres(iloc(1:nloc),1) + &
                            (0.5_pr*(myu_loc(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden) - &
                             myu_loc_prev(iloc(1:nloc),ii)*myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden)**2) - &
                             myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(2,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)) &
                             /d2myu_loc(1,iloc(1:nloc),2)**2*pres_prev(iloc(1:nloc),1)
                END DO
             ELSE IF( face(1) == -1  ) THEN                    ! Bottom
                Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) + 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*pres(iloc(1:nloc),2) &
                                                           - dmyu_loc(2,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)**3*pres_prev(iloc(1:nloc),2)
                Dmyrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nvel(1)-1)*mynloc+iloc(1:nloc)) + &
                         0.5_pr/d2myu_loc(1,iloc(1:nloc),2)*(myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)+1.0_pr)*pres(iloc(1:nloc),2) &
                         + 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2 * &
                         (myu_loc(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)-myu_loc_prev(iloc(1:nloc),nvel(1))*myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden)**2 &
                          - dmyu_loc(2,iloc(1:nloc),2)*(2.0_pr*myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)+1.0_pr)) &
                         * pres_prev(iloc(1:nloc),2)
                DO ii=nvel(2),nvel(dim)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*pres(iloc(1:nloc),2) + &
                            (0.5_pr*(myu_loc(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden) - &
                             myu_loc_prev(iloc(1:nloc),ii)*myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden)**2) - &
                             myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(2,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)) &
                             /d2myu_loc(1,iloc(1:nloc),2)**2*pres_prev(iloc(1:nloc),2)
                END DO
                Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) + 0.5_pr* &
                         ( 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2)/myu_loc_prev(iloc(1:nloc),nden)**2/d2myu_loc(1,iloc(1:nloc),2)**2 &
                            + myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2) + 1.0_pr/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr) ) &
                              * pres(iloc(1:nloc),2) + 0.5_pr * &
                              ((SUM(myu_loc(iloc(1:nloc),nvel(1):nvel(dim))*myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim)),DIM=2) - &
                                SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2) * &
                                (myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden) + dmyu_loc(2,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)) ) / &
                                 myu_loc_prev(iloc(1:nloc),nden)**2/d2myu_loc(1,iloc(1:nloc),2)**2 &
                               + &
                                (myu_loc(iloc(1:nloc),nvel(1)) - myu_loc_prev(iloc(1:nloc),nvel(1)) * &
                                 (myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden) + dmyu_loc(2,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)) ) / &
                                 myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2) &
                               - &
                                dmyu_loc(1,iloc(1:nloc),2)/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr)**2    ) & 
                              * pres_prev(iloc(1:nloc),2)
                DO ii=nspc(1),nspc(Nspec-1)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) + &
                            0.5_pr*myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)/d2myu_loc(1,iloc(1:nloc),2)**2*pres(iloc(1:nloc),2) + &
                            (0.5_pr*(myu_loc(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden) - &
                             myu_loc_prev(iloc(1:nloc),ii)*myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden)**2) - &
                             myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(2,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)) &
                             /d2myu_loc(1,iloc(1:nloc),2)**2*pres_prev(iloc(1:nloc),2)
                END DO
             END IF
          END IF
       END IF
    END DO
  END SUBROUTINE user_evolutionary_addon_BC_Drhs 

  SUBROUTINE user_evolutionary_addon_BC_Drhs_diag (Drhs_diag_local, myu_loc_prev, myne_loc, mynloc, myjl, mymeth)
    !--Sets rhs for boundary conditions
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Drhs_diag_local
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc_prev

    INTEGER :: ie, i, ii, shift, jj
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    REAL (pr), DIMENSION (mynloc,2):: pres_prev
    REAL (pr), DIMENSION (mynloc,dim) :: du_diag_local, d2u_diag_local
    REAL (pr), DIMENSION (2,mynloc,dim) :: dmyu_loc, d2myu_loc
    REAL (pr) :: cp_prev, R_prev, curY_prev
    INTEGER :: l, nstp

    CALL c_diff_diag(du_diag_local, d2u_diag_local, j_lev, mynloc, mymeth, mymeth, 10)

    DO nstp=1,mynloc
       curY_prev=1.0_pr-SUM(myu_loc_prev(nstp,nspc(1):nspc(Nspec-1)))/myu_loc_prev(nstp,nden) !Y0_Nspec
       cp_prev = curY_prev*cp_in(Nspec)
       R_prev  = curY_prev/MW_in(Nspec)
       DO l=1,Nspec-1
          cp_prev = cp_prev + myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)*cp_in(l)  !cp0
          R_prev  = R_prev  + myu_loc_prev(nstp,nspc(l))/myu_loc_prev(nstp,nden)/MW_in(l)  !R0
       END DO
       pres_prev(nstp,1) = (myu_loc_prev(nstp,neng)-0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden))/(cp_prev/R_prev-1.0_pr)  !pressure
    END DO
    pres_prev(:,2) = myu_loc_prev(:,nvel(1))/myu_loc_prev(:,nden)  !u0
 
    CALL c_diff_fast(pres_prev, dmyu_loc(:,:,:), d2myu_loc(:,:,:), myjl, mynloc, mymeth, 10, 2, 1, 2) ! dp0/dx, du0/dx

    i_p_face(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
    END DO
    DO face_type = 0, 3**dim - 1
       face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       IF( ANY( face(1:dim) /= 0) ) THEN ! goes only through boundary points
          CALL get_all_indices_by_face (face_type, myjl, nloc, iloc)
          IF(nloc > 0 ) THEN
             IF (ABS(face(1)) == 1) THEN
                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)))/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2u_diag_local(iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1) !cp0
                d2u_diag_local(iloc(1:nloc),2) = d2myu_loc(2,iloc(1:nloc),2) !R0
                dmyu_loc(2,iloc(1:nloc),2) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                dmyu_loc(1,iloc(1:nloc),2) = SQRT(dmyu_loc(2,iloc(1:nloc),2)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)
                DO jj=1,myne_loc
                   IF (jj==nden) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = -myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)**2 !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = 0.0_pr  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2)/myu_loc_prev(iloc(1:nloc),nden)**2*(dmyu_loc(2,iloc(1:nloc),2)-1.0_pr) !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden) * &
                                                    (d2myu_loc(1,iloc(1:nloc),1)-pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden) ) !c_diag
                      IF ( face(1) == 1  ) THEN                          ! Top
                         Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) + 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)**2 * &
                            ( (pres_prev(iloc(1:nloc),2)-dmyu_loc(1,iloc(1:nloc),2)) * ( du_diag_local(iloc(1:nloc),1) * &
                              (d2myu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) - &
                              dmyu_loc(2,iloc(1:nloc),1) * (myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)+dmyu_loc(1,iloc(1:nloc),2)) ) + &
                              (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) * &
                              (d2myu_loc(2,iloc(1:nloc),1) - d2myu_loc(1,iloc(1:nloc),2) - 2.0*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2) * &
                              (pres_prev(:,2) - dmyu_loc(1,iloc(1:nloc),2)) ) &
                            )
                      ELSE IF (face(1) == -1) THEN
                         Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) + 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)**2 * &
                            ( (pres_prev(iloc(1:nloc),2)+dmyu_loc(1,iloc(1:nloc),2)) * ( du_diag_local(iloc(1:nloc),1) * &
                              (d2myu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) + &
                              dmyu_loc(2,iloc(1:nloc),1) * (myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)+dmyu_loc(1,iloc(1:nloc),2)) ) + &
                              (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) * &
                              (d2myu_loc(2,iloc(1:nloc),1) + d2myu_loc(1,iloc(1:nloc),2) - 2.0*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2) * &
                              (pres_prev(:,2) + dmyu_loc(1,iloc(1:nloc),2)) ) &
                            )
                      END IF 
                   ELSE IF (jj==nvel(1)) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = 1.0_pr/myu_loc_prev(iloc(1:nloc),nden) !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = 0.0_pr  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = -myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)*(dmyu_loc(2,iloc(1:nloc),2)-1.0_pr) !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),1) !c_diag
                      IF ( face(1) == 1  ) THEN                          ! Top
                         Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) + 0.5_pr/dmyu_loc(1,iloc(1:nloc),2) * &
                            ( (pres_prev(iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)-1.0_pr)*(pres_prev(iloc(1:nloc),2)-dmyu_loc(1,iloc(1:nloc),2)) * &
                             ( du_diag_local(iloc(1:nloc),1) * (d2myu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) - &
                               dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2) ) + &
                              (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) * &
                               2.0_pr*(pres_prev(iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)-1.0_pr) * &
                               (d2myu_loc(2,iloc(1:nloc),1)-pres_prev(iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)) &
                            )
                      ELSE IF (face(1) == -1) THEN
                         Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) + 0.5_pr/dmyu_loc(1,iloc(1:nloc),2) * &
                            ( (pres_prev(iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)+1.0_pr)*(pres_prev(iloc(1:nloc),2)+dmyu_loc(1,iloc(1:nloc),2)) * &
                             ( du_diag_local(iloc(1:nloc),1) * (d2myu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(2,iloc(1:nloc),1)) + &
                               dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2) ) + &
                              (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) * &
                               2.0_pr*(pres_prev(iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)+1.0_pr) * &
                               (d2myu_loc(2,iloc(1:nloc),1)-pres_prev(iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)) &
                            )
                      END IF 
                   ELSE IF (jj>=nvel(2) .AND. jj<=nvel(dim)) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = 0.0_pr !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = 0.0_pr  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = -myu_loc_prev(iloc(1:nloc),jj)/myu_loc_prev(iloc(1:nloc),nden)*(dmyu_loc(2,iloc(1:nloc),2)-1.0_pr) !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),1) !c_diag
                      IF ( face(1) == 1  ) THEN                          ! Top
                         Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) + 0.5_pr/myu_loc_prev(iloc(1:nloc),nden)/dmyu_loc(1,iloc(1:nloc),2)**2 * &
                           (  myu_loc_prev(iloc(1:nloc),jj)*(pres_prev(iloc(1:nloc),2)-dmyu_loc(1,iloc(1:nloc),2)) * &
                            ( du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) - dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2) ) + &
                             (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) * &
                            ( myu_loc_prev(iloc(1:nloc),jj)*(-2.0_pr*pres_prev(iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)+d2myu_loc(1,iloc(1:nloc),2)) + &
                              pres_prev(iloc(1:nloc),2)-dmyu_loc(1,iloc(1:nloc),2) ) &
                           )  
                      ELSE IF (face(1) == -1) THEN
                         Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) + 0.5_pr/myu_loc_prev(iloc(1:nloc),nden)/dmyu_loc(1,iloc(1:nloc),2)**2 * &
                           (  myu_loc_prev(iloc(1:nloc),jj)*(pres_prev(iloc(1:nloc),2)+dmyu_loc(1,iloc(1:nloc),2)) * &
                            ( du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) + dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2) ) + &
                             (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) * &
                            ( myu_loc_prev(iloc(1:nloc),jj)*(-2.0_pr*pres_prev(iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)-d2myu_loc(1,iloc(1:nloc),2)) + &
                              pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) &
                           )  
                      END IF 
                   ELSE IF (jj==neng) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = 0.0_pr !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = 0.0_pr  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = dmyu_loc(2,iloc(1:nloc),2)-1.0_pr !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),1) !c_diag
                      IF ( face(1) == 1  ) THEN                          ! Top
                         Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) + 0.5_pr * &
                          ( ( SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2)/2.0_pr/myu_loc_prev(iloc(1:nloc),nden)**2/dmyu_loc(1,iloc(1:nloc),2)**2 - &
                                pres_prev(iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2) + 1.0_pr/(dmyu_loc(2,iloc(1:nloc),2)-1.0_pr) )*(pres_prev(iloc(1:nloc),2)-dmyu_loc(1,iloc(1:nloc),2)) * &
                            ( du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) - dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2) ) + &
                            d2myu_loc(1,iloc(1:nloc),2) * ( -1.0_pr/(dmyu_loc(2,iloc(1:nloc),2)-1.0_pr) + 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2) / &
                            myu_loc_prev(iloc(1:nloc),nden)**2/dmyu_loc(1,iloc(1:nloc),2)**2 * (-2.0_pr*pres_prev(iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)+1.0_pr) + &
                            (pres_prev(iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2))**2 ) * &
                            (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) &
                          )
                      ELSE IF (face(1) == -1) THEN
                         Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) + 0.5_pr * &
                          ( ( SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2)/2.0_pr/myu_loc_prev(iloc(1:nloc),nden)**2/dmyu_loc(1,iloc(1:nloc),2)**2 + &
                                pres_prev(iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2) + 1.0_pr/(dmyu_loc(2,iloc(1:nloc),2)-1.0_pr) )*(pres_prev(iloc(1:nloc),2)+dmyu_loc(1,iloc(1:nloc),2)) * &
                            ( du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) + dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2) ) + &
                            d2myu_loc(1,iloc(1:nloc),2) * ( -1.0_pr/(dmyu_loc(2,iloc(1:nloc),2)-1.0_pr) + 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2) / &
                            myu_loc_prev(iloc(1:nloc),nden)**2/dmyu_loc(1,iloc(1:nloc),2)**2 * (-2.0_pr*pres_prev(iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)-1.0_pr) - &
                            (pres_prev(iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2))**2 ) * &
                            (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) &
                          )
                      END IF 
                   ELSE IF (jj>=nspc(1) .AND. jj<=nspc(Nspec-1)) THEN
                      d2myu_loc(2,iloc(1:nloc),1) = 0.0_pr !u_diag
                      d2myu_loc(2,iloc(1:nloc),2) = (d2u_diag_local(iloc(1:nloc),1)/MW_in(jj-nspc(1)+1) - d2u_diag_local(iloc(1:nloc),2)*cp_in(jj-nspc(1)+1)) / &
                                                    myu_loc_prev(iloc(1:nloc),nden)/(d2u_diag_local(iloc(1:nloc),1)-d2u_diag_local(iloc(1:nloc),2))**2  !gamma_diag
                      d2myu_loc(1,iloc(1:nloc),1) = (myu_loc_prev(iloc(1:nloc),neng) - 0.5_pr*SUM(myu_loc_prev(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2) / &
                                                    myu_loc_prev(iloc(1:nloc),nden))*d2myu_loc(2,iloc(1:nloc),2) !p_diag
                      d2myu_loc(1,iloc(1:nloc),2) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden) * &
                                                    (d2myu_loc(2,iloc(1:nloc),2)*pres_prev(iloc(1:nloc),1)+dmyu_loc(2,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1)) !c_diag
                      IF ( face(1) == 1  ) THEN                          ! Top
                         Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) + 0.5_pr/myu_loc_prev(iloc(1:nloc),nden)/dmyu_loc(1,iloc(1:nloc),2)**2 * &
                           (  myu_loc_prev(iloc(1:nloc),jj)*(pres_prev(iloc(1:nloc),2)-dmyu_loc(1,iloc(1:nloc),2)) * &
                            ( du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) - dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2) ) + &
                             (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) * &
                            ( myu_loc_prev(iloc(1:nloc),jj)*(-2.0_pr*pres_prev(iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)+d2myu_loc(1,iloc(1:nloc),2)) + &
                              pres_prev(iloc(1:nloc),2)-dmyu_loc(1,iloc(1:nloc),2) ) &
                           )  
                      ELSE IF (face(1) == -1) THEN
                         Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) + 0.5_pr/myu_loc_prev(iloc(1:nloc),nden)/dmyu_loc(1,iloc(1:nloc),2)**2 * &
                           (  myu_loc_prev(iloc(1:nloc),jj)*(pres_prev(iloc(1:nloc),2)+dmyu_loc(1,iloc(1:nloc),2)) * &
                            ( du_diag_local(iloc(1:nloc),1)*d2myu_loc(1,iloc(1:nloc),1) + dmyu_loc(2,iloc(1:nloc),1)*myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2) ) + &
                             (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) * &
                            ( myu_loc_prev(iloc(1:nloc),jj)*(-2.0_pr*pres_prev(iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)-d2myu_loc(1,iloc(1:nloc),2)) + &
                              pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) &
                           )  
                      END IF 
                   END IF 
                END DO
             END IF
          END IF
       END IF
    END DO
  END SUBROUTINE user_evolutionary_addon_BC_Drhs_diag 


  SUBROUTINE user_convectzone_BC_rhs (myrhs_loc, myu_loc, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: myrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc

    INTEGER :: ie, i, shift
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: du, d2u
    REAL (pr), DIMENSION (mynloc,2) :: bigU
    REAL (pr) :: topbnd, botbnd, buffsize
    REAL (pr), DIMENSION (mynloc,myne_loc) :: myu_zer
          
    myu_zer(:,:) = 0.0_pr
    IF (pertcnvt) THEN
       DO i=1,mynloc
          IF (x(i,1)<0.0_pr) THEN
             myu_zer(i,nden)                  = bndvals(nden,1)                      *EXP(-pureg(2)/Fr**2/pureR(2)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,1)))
             myu_zer(i,neng)                  = bndvals(nprs,1)/(puregamma(2)-1.0_pr)*EXP(-pureg(2)/Fr**2/pureR(2)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,1)))
             myu_zer(i,nspc(1):nspc(Nspec-1)) = bndvals(nspc(1):nspc(Nspec-1),1)     *EXP(-pureg(2)/Fr**2/pureR(2)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,1)))
         ELSE IF (x(i,1)>=0.0_pr) THEN
             myu_zer(i,nden)                  = bndvals(nden,2)                      *EXP(-pureg(1)/Fr**2/pureR(1)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,2)))
             myu_zer(i,neng)                  = bndvals(nprs,2)/(puregamma(1)-1.0_pr)*EXP(-pureg(1)/Fr**2/pureR(1)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,2)))
             myu_zer(i,nspc(1):nspc(Nspec-1)) = bndvals(nspc(1):nspc(Nspec-1),2)     *EXP(-pureg(1)/Fr**2/pureR(1)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,2)))
          END IF
       END DO
    END IF

    myu_zer = myu_loc - myu_zer

    CALL c_diff_fast(myu_zer, du, d2u, myjl, mynloc, mymeth, 10, myne_loc, 1, myne_loc) 
    
    buffsize=(xyzlimits(2,1)-xyzlimits(1,1))*buffDomFrac/2.0
    botbnd=xyzlimits(1,1)+buffsize
    topbnd=xyzlimits(2,1)-buffsize
    
    bigU(:,:)=0.0_pr
    IF (polyconv) THEN
       DO i=1,mynloc
          IF (x(i,1)<botbnd) THEN
             bigU(i,1)=((botbnd-x(i,1))/buffsize)**buffBeta
          ELSE IF (x(i,1)>topbnd) THEN
             bigU(i,2)=((x(i,1)-topbnd)/buffsize)**buffBeta
          END IF
       END DO
    ELSE
       DO i=1,mynloc
          IF (x(i,1)<botbnd) THEN
             bigU(i,1)=(1.0_pr + TANH(((botbnd-x(i,1))/buffsize - buffOff)*buffFac))/2.0_pr
          ELSE IF (x(i,1)>topbnd) THEN
             bigU(i,2)=(1.0_pr + TANH(((x(i,1)-topbnd)/buffsize - buffOff)*buffFac))/2.0_pr
          END IF
       END DO
    END IF

    DO ie=1,myne_loc
       shift = (ie-1)*mynloc   
       myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du(ie,:,1)
    END DO

  END SUBROUTINE user_convectzone_BC_rhs 

  SUBROUTINE user_convectzone_BC_Drhs (Dmyrhs_loc, myu_loc, myu_loc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Dmyrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc, myu_loc_prev

    INTEGER :: ie, i, shift
    REAL (pr), DIMENSION (myne_loc,mynloc,dim) :: du, d2u
    REAL (pr), DIMENSION (mynloc,2) :: bigU
    REAL (pr) :: topbnd, botbnd, buffsize    

    CALL c_diff_fast(myu_loc, du, d2u, myjl, mynloc, mymeth, 10, myne_loc, 1, myne_loc) 
    
    buffsize=(xyzlimits(2,1)-xyzlimits(1,1))*buffDomFrac/2.0
    botbnd=xyzlimits(1,1)+buffsize
    topbnd=xyzlimits(2,1)-buffsize
    
    bigU(:,:)=0.0_pr
    IF (polyconv) THEN
       DO i=1,mynloc
          IF (x(i,1)<botbnd) THEN
             bigU(i,1)=((botbnd-x(i,1))/buffsize)**buffBeta
          ELSE IF (x(i,1)>topbnd) THEN
             bigU(i,2)=((x(i,1)-topbnd)/buffsize)**buffBeta
          END IF
       END DO
    ELSE
       DO i=1,mynloc
          IF (x(i,1)<botbnd) THEN
             bigU(i,1)=(1.0_pr + TANH(((botbnd-x(i,1))/buffsize - buffOff)*buffFac))/2.0_pr
          ELSE IF (x(i,1)>topbnd) THEN
             bigU(i,2)=(1.0_pr + TANH(((x(i,1)-topbnd)/buffsize - buffOff)*buffFac))/2.0_pr
          END IF
       END DO
    END IF

    DO ie=1,myne_loc
       shift = (ie-1)*mynloc   
       Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du(ie,:,1)
    END DO
  END SUBROUTINE user_convectzone_BC_Drhs 

  SUBROUTINE user_convectzone_BC_Drhs_diag (Drhs_diag_local, myu_loc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Drhs_diag_local
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc_prev

    REAL (pr), DIMENSION (mynloc,dim) :: du_diag_local, d2u_diag_local
    INTEGER :: ie, i, shift
    REAL (pr), DIMENSION (mynloc,2) :: bigU
    REAL (pr) :: topbnd, botbnd, buffsize    

    CALL c_diff_diag(du_diag_local, d2u_diag_local, j_lev, mynloc, mymeth, mymeth, 10)

    buffsize=(xyzlimits(2,1)-xyzlimits(1,1))*buffDomFrac/2.0
    botbnd=xyzlimits(1,1)+buffsize
    topbnd=xyzlimits(2,1)-buffsize
    
    bigU(:,:)=0.0_pr
    IF (polyconv) THEN
       DO i=1,mynloc
          IF (x(i,1)<botbnd) THEN
             bigU(i,1)=((botbnd-x(i,1))/buffsize)**buffBeta
          ELSE IF (x(i,1)>topbnd) THEN
             bigU(i,2)=((x(i,1)-topbnd)/buffsize)**buffBeta
          END IF
       END DO
    ELSE
       DO i=1,mynloc
          IF (x(i,1)<botbnd) THEN
             bigU(i,1)=(1.0_pr + TANH(((botbnd-x(i,1))/buffsize - buffOff)*buffFac))/2.0_pr
          ELSE IF (x(i,1)>topbnd) THEN
             bigU(i,2)=(1.0_pr + TANH(((x(i,1)-topbnd)/buffsize - buffOff)*buffFac))/2.0_pr
          END IF
       END DO
    END IF

    DO ie=1,myne_loc
       shift = (ie-1)*mynloc   
       Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) - (bigU(:,2)*c0(1)-bigU(:,1)*c0(2))*buffU0*du_diag_local(:,1)
    END DO

  END SUBROUTINE user_convectzone_BC_Drhs_diag 


  SUBROUTINE user_bufferzone_BC_rhs (myrhs_loc, myu_loc, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: myrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc

    INTEGER :: ie, i, shift, stri, stpi
    REAL (pr), DIMENSION (mynloc,2) :: bigU
    REAL (pr) :: topbnd, botbnd, buffsize    

    buffsize=(xyzlimits(2,1)-xyzlimits(1,1))*buffDomFrac/2.0
    botbnd=xyzlimits(1,1)+buffsize
    topbnd=xyzlimits(2,1)-buffsize
    
    bigU(:,:)=0.0_pr
    IF (polybuff) THEN
       DO i=1,mynloc
          IF (x(i,1)<botbnd) THEN
             bigU(i,1)=((botbnd-x(i,1))/buffsize)**buffBeta
          ELSE IF (x(i,1)>topbnd) THEN
             bigU(i,2)=((x(i,1)-topbnd)/buffsize)**buffBeta
          END IF
       END DO
    ELSE
       DO i=1,mynloc
          IF (x(i,1)<botbnd) THEN
             bigU(i,1)=(1.0_pr + TANH(((botbnd-x(i,1))/buffsize - buffOff)*buffFac))/2.0_pr
          ELSE IF (x(i,1)>topbnd) THEN
             bigU(i,2)=(1.0_pr + TANH(((x(i,1)-topbnd)/buffsize - buffOff)*buffFac))/2.0_pr
          END IF
       END DO
    END IF

    stri=1
    stpi=myne_loc
    IF (pBrink) THEN
       stri=neng
       stpi=neng
    END IF

    IF (lvlbuff) THEN
       DO ie=stri,stpi
          shift = (ie-1)*mynloc   
          IF (ie == nden) THEN
             myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - buffSig*( (bigU(:,2)+bigU(:,1))*myu_loc(:,ie) - &
                                           bigU(:,2)*bndvals(nden,2)*EXP(-pureg(1)/Fr**2/pureR(1)/Tconst*(x(:,1)-bndvals(dim+Nspec+3,2))) - &
                                           bigU(:,1)*bndvals(nden,1)*EXP(-pureg(2)/Fr**2/pureR(2)/Tconst*(x(:,1)-bndvals(dim+Nspec+3,1))) )
          ELSE IF (ie == neng) THEN
             myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - buffSig*( (bigU(:,2)+bigU(:,1))*myu_loc(:,ie) - &
                                           bigU(:,2)*bndvals(nprs,2)/(puregamma(1)-1.0_pr)*EXP(-pureg(1)/Fr**2/pureR(1)/Tconst*(x(:,1)-bndvals(dim+Nspec+3,2))) - &
                                           bigU(:,1)*bndvals(nprs,1)/(puregamma(2)-1.0_pr)*EXP(-pureg(2)/Fr**2/pureR(2)/Tconst*(x(:,1)-bndvals(dim+Nspec+3,1))) )
          ELSE IF (ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
             myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - buffSig*( (bigU(:,2)+bigU(:,1))*myu_loc(:,ie) - &
                                           bigU(:,2)*bndvals(ie,2)*EXP(-pureg(1)/Fr**2/pureR(1)/Tconst*(x(:,1)-bndvals(dim+Nspec+3,2))) - &
                                           bigU(:,1)*bndvals(ie,1)*EXP(-pureg(2)/Fr**2/pureR(2)/Tconst*(x(:,1)-bndvals(dim+Nspec+3,1))) )
          ELSE
             myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - buffSig*((bigU(:,2)+bigU(:,1))*myu_loc(:,ie)-bigU(:,1)*bndvals(ie,1)-bigU(:,2)*bndvals(ie,2)) 
          END IF
       END DO
    ELSE
       DO ie=stri,stpi
          shift = (ie-1)*mynloc   
          myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - buffSig*((bigU(:,2)+bigU(:,1))*myu_loc(:,ie)-bigU(:,1)*bndvals(ie,1)-bigU(:,2)*bndvals(ie,2)) 
       END DO
    END IF

  END SUBROUTINE user_bufferzone_BC_rhs 

  SUBROUTINE user_bufferzone_BC_Drhs (Dmyrhs_loc, myu_loc, myu_loc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Dmyrhs_loc
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc, myu_loc_prev

    INTEGER :: ie, i, shift, stri, stpi
    REAL (pr), DIMENSION (mynloc,2) :: bigU
    REAL (pr) :: topbnd, botbnd, buffsize    

    buffsize=(xyzlimits(2,1)-xyzlimits(1,1))*buffDomFrac/2.0
    botbnd=xyzlimits(1,1)+buffsize
    topbnd=xyzlimits(2,1)-buffsize
    
    bigU(:,:)=0.0_pr
    IF (polybuff) THEN
       DO i=1,mynloc
          IF (x(i,1)<botbnd) THEN
             bigU(i,1)=((botbnd-x(i,1))/buffsize)**buffBeta
          ELSE IF (x(i,1)>topbnd) THEN
             bigU(i,2)=((x(i,1)-topbnd)/buffsize)**buffBeta
          END IF
       END DO
    ELSE
       DO i=1,mynloc
          IF (x(i,1)<botbnd) THEN
             bigU(i,1)=(1.0_pr + TANH(((botbnd-x(i,1))/buffsize - buffOff)*buffFac))/2.0_pr
          ELSE IF (x(i,1)>topbnd) THEN
             bigU(i,2)=(1.0_pr + TANH(((x(i,1)-topbnd)/buffsize - buffOff)*buffFac))/2.0_pr
          END IF
       END DO
    END IF

    stri=1
    stpi=myne_loc
    IF (pBrink) THEN
       stri=neng
       stpi=neng
    END IF

    DO ie=stri,stpi
       shift = (ie-1)*mynloc   
       Dmyrhs_loc(shift+1:shift+mynloc) = Dmyrhs_loc(shift+1:shift+mynloc) - buffSig*(bigU(:,2)+bigU(:,1))*myu_loc(:,ie)
    END DO
  END SUBROUTINE user_bufferzone_BC_Drhs 

  SUBROUTINE user_bufferzone_BC_Drhs_diag (Drhs_diag_local, myu_loc_prev, myne_loc, mynloc, myjl, mymeth)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: myne_loc, mynloc, myjl, mymeth
    REAL (pr), DIMENSION (mynloc*myne_loc), INTENT (INOUT) :: Drhs_diag_local
    REAL (pr), DIMENSION (mynloc,myne_loc), INTENT (IN) :: myu_loc_prev

    INTEGER :: ie, i, shift, stri, stpi
    REAL (pr), DIMENSION (mynloc,2) :: bigU
    REAL (pr) :: topbnd, botbnd, buffsize    

    buffsize=(xyzlimits(2,1)-xyzlimits(1,1))*buffDomFrac/2.0
    botbnd=xyzlimits(1,1)+buffsize
    topbnd=xyzlimits(2,1)-buffsize
    
    bigU(:,:)=0.0_pr
    IF (polybuff) THEN
       DO i=1,mynloc
          IF (x(i,1)<botbnd) THEN
             bigU(i,1)=((botbnd-x(i,1))/buffsize)**buffBeta
          ELSE IF (x(i,1)>topbnd) THEN
             bigU(i,2)=((x(i,1)-topbnd)/buffsize)**buffBeta
          END IF
       END DO
    ELSE
       DO i=1,mynloc
          IF (x(i,1)<botbnd) THEN
             bigU(i,1)=(1.0_pr + TANH(((botbnd-x(i,1))/buffsize - buffOff)*buffFac))/2.0_pr
          ELSE IF (x(i,1)>topbnd) THEN
             bigU(i,2)=(1.0_pr + TANH(((x(i,1)-topbnd)/buffsize - buffOff)*buffFac))/2.0_pr
          END IF
       END DO
    END IF

    stri=1
    stpi=myne_loc
    IF (pBrink) THEN
       stri=neng
       stpi=neng
    END IF

    DO ie=stri,stpi
       shift = (ie-1)*mynloc   
       Drhs_diag_local(shift+1:shift+mynloc) = Drhs_diag_local(shift+1:shift+mynloc) - buffSig*(bigU(:,2)+bigU(:,1))
    END DO

  END SUBROUTINE user_bufferzone_BC_Drhs_diag 

  SUBROUTINE internal_rhs (int_rhs,u_integrated,doBC)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_rhs
    INTEGER, INTENT(IN) :: doBC !if zero do full rhs, if one no x-derivatives 

    INTEGER :: i, j, l, ie, shift, nstp, stpi, stpj, zeroFlux
    INTEGER, PARAMETER :: meth=1
    REAL (pr), DIMENSION (MAX(ne,dim+Nspec),ng,dim) :: du, d2u
    !
    ! User defined variables
    !
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng,dim+Nspec) :: v ! velocity components + temperature + Y
    REAL (pr) :: kk, mu, cp, R, bD, curY, usej
    REAL (pr), DIMENSION (ng) :: p

    zeroFlux = 0
    IF (dozeroFlux .AND. doBC>0) zeroFlux = 1

    F(:,:,:) = 0.0_pr
    int_rhs = 0.0_pr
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
    IF ((methpd .ne. 0) .AND. (doBC .eq. 0)) THEN 
       CALL c_diff_fast(p, du(1,:,:), d2u(1,:,:), j_lev, ng, 2*methpd+meth, 10, 1, 1, 1)  !dp/dx done using methpd 
       shift = (nvel(1)-1)*ng   
       int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng)-du(1,:,1)
    END IF
    !
    !--Form right hand side of Euler Equations
    !
    DO j = 1+doBC, dim
       F(:,nden,j) = F(:,nden,j) + u_integrated(:,nvel(j)) ! rho*u_j
       DO i = 1, dim
          F(:,nvel(i),j) = F(:,nvel(i),j) + u_integrated(:,nvel(i))*u_integrated(:,nvel(j))/u_integrated(:,nden) ! rho*u_i*u_j
       END DO
       F(:,nvel(j),j) = F(:,nvel(j),j) + p(:) ! rho*u_i^2+p
       F(:,neng,j) = F(:,neng,j) + ( u_integrated(:,neng) + p(:) )*u_integrated(:,nvel(j))/u_integrated(:,nden) ! (rho*e+p)*u_j
       DO l=1,Nspec-1
          F(:,nspc(l),j) = F(:,nspc(l),j) + v(:,dim+1+l)*u_integrated(:,nvel(j)) ! rho*Y*u_j
       END DO  
    END DO
    IF ((methpd .ne. 0) .AND. (doBC .eq. 0)) F(:,nvel(1),1) = F(:,nvel(1),1) - p(:)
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
       stpj=(1-zeroFlux)*dim + zeroFlux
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
             stpi=MIN(j-1,1)*dim + (1-MIN(j-1,1))*stpj
             usej=REAL(MAX(1-zeroFlux,MIN(j-1,1)),pr)
             DO i = 1, stpi
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - mu/Re*( du(i,nstp,j)+du(j,nstp,i) )! rho*u_i*u_j - 2*mu*S_ij/Re  
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr*mu/Re*p(nstp) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, stpi
                F(nstp,neng,j) =  F(nstp,neng,j) - mu/Re*( du(i,nstp,j)+du(j,nstp,i) )*v(nstp,i) ! (e+p)*u_j - u_i*2*mu*S_ij/Re 
             END DO
                             ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pr [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr*mu/Re*p(nstp)*v(nstp,j) - kk/Re/Pra*du(dim+1,nstp,j)*usej! mu(:)/Pra/(gamma-1.0_pr)*du(dim+1,:,j)
             DO l=1,Nspec-1
                F(nstp,neng,j) =  F(nstp,neng,j) - 1.0_pr/Re/Sc*u_integrated(nstp,nden)*cp_in(l)*v(nstp,dim+1)*bD*du(dim+1+l,nstp,j)*usej
             END DO
             F(nstp,neng,j) =  F(nstp,neng,j) + &
                        1.0_pr/Re/Sc*u_integrated(nstp,nden)*cp_in(Nspec)*v(nstp,dim+1)*bD*SUM(du(dim+2:dim+Nspec,nstp,j))*usej
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - 1.0_pr/Re/Sc*u_integrated(nstp,nden)*bD*du(dim+1+l,nstp,j)*usej
             END DO
          END DO
       END DO
    END IF
    IF (GRAV) THEN    
      shift = (neng-1)*ng   
      DO j=1,dim
         DO l=1,Nspec-1
            int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng)-1.0_pr/Fr**2*v(:,dim+1+l)*u_integrated(:,nvel(j))*gr_in(l+Nspec*(j-1))
         END DO
         int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng)- &
                     1.0_pr/Fr**2*(1.0_pr-SUM(v(:,dim+2:dim+Nspec),DIM=2))*u_integrated(:,nvel(j))*gr_in(Nspec+Nspec*(j-1))
      END DO
    END IF
    DO j = 1, dim
       CALL c_diff_fast(F(:,1:dim+1+Nspec,j), du(1:dim+1+Nspec,:,:), d2u(1:dim+1+Nspec,:,:), j_lev, ng, meth, 10, dim+1+Nspec, 1, dim+1+Nspec) 
                ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
          int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - du(i,:,j)  ! -dF_ij/dx_j
       END DO
       IF (GRAV) THEN      
          shift = (nvel(j)-1)*ng
          DO l=1,Nspec-1
             int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))/Fr**2*u_integrated(:,nspc(l))
          END DO
          int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - &
                        gr_in(Nspec+Nspec*(j-1))/Fr**2*(u_integrated(:,nden)-SUM(u_integrated(:,nspc(1):nspc(Nspec-1)),DIM=2))
       END IF
    END DO

  END SUBROUTINE internal_rhs

  SUBROUTINE internal_Drhs (int_Drhs, u, u_prev, meth,doBC)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u, u_prev
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_Drhs
    INTEGER, INTENT(IN) :: doBC !if zero do full rhs, if one no x-derivatives 

    INTEGER :: i, j, l, ie, shift, nstp, stpi, stpj, zeroFlux
    REAL (pr), ALLOCATABLE, DIMENSION (:,:,:) :: du, d2u
    !
    ! User defined variables
    !
    REAL (pr), ALLOCATABLE, DIMENSION (:,:,:) :: F
    REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: v, v_prev ! velocity components + temperature
    REAL (pr) :: mu, R, kk, cp, bD, mu_prev, R_prev, kk_prev, cp_prev, bD_prev,curY,curY_prev, usej
    REAL (pr), ALLOCATABLE, DIMENSION (:) :: p, p_prev

    ALLOCATE(du(MAX(ne,dim+Nspec),ng,dim),d2u(MAX(ne,dim+Nspec),ng,dim))
    ALLOCATE(F(ng,n_integrated,dim))
    ALLOCATE(v(ng,dim+Nspec),v_prev(ng,dim+Nspec))
    ALLOCATE(p(ng),p_prev(ng))

    zeroFlux = 0
    IF (dozeroFlux .AND. doBC>0) zeroFlux = 1

    F(:,:,:) = 0.0_pr
    int_Drhs = 0.0_pr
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
       p(nstp) = (u_prev(nstp,neng)-0.5_pr*SUM(u_prev(nstp,nvel(1):nvel(dim))**2)/u_prev(nstp,nden))*(cp_prev*R-cp*R_prev)/(cp_prev-R_prev)**2 +  &
                (u(nstp,neng)+0.5_pr*SUM(u_prev(nstp,nvel(1):nvel(dim))**2)/u_prev(nstp,nden)**2*u(nstp,nden) -  &
                 SUM(u_prev(nstp,nvel(1):nvel(dim))*u(nstp,nvel(1):nvel(dim)))/u_prev(nstp,nden) ) /  &
                (cp_prev/R_prev-1.0_pr)
       v_prev(nstp,dim+1) = p_prev(nstp)/R_prev/u_prev(nstp,nden)!Temperature
       v(nstp,dim+1) = 1.0_pr/R_prev/u_prev(nstp,nden)*(p(nstp)-p_prev(nstp)*(R/R_prev+u(nstp,nden)/u_prev(nstp,nden)))!Temperature
    END DO
    IF ((methpd .ne. 0) .AND. (doBC .eq. 0)) THEN 
       CALL c_diff_fast(p, du(1,:,:), d2u(1,:,:), j_lev, ng, 2*methpd+meth, 10, 1, 1, 1)  !dp/dx done using methpd 
       shift = (nvel(1)-1)*ng   
       int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-du(1,:,1)
    END IF
   !
    !--Form right hand side of Euler Equations
    !
    DO j = 1+doBC, dim
       F(:,nden,j) = F(:,nden,j) + u(:,nvel(j)) ! rho*u_j
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,nvel(i),j) = F(:,nvel(i),j) - u_prev(:,nvel(i))*u_prev(:,nvel(j))/u_prev(:,nden)**2*u(:,nden) +(u(:,nvel(i))*u_prev(:,nvel(j))+u_prev(:,nvel(i))*u(:,nvel(j)))/u_prev(:,nden)
       END DO
       F(:,nvel(j),j) = F(:,nvel(j),j) + p(:) ! (rho*u_i^2)'+p'
       F(:,neng,j) = F(:,neng,j) + ( u(:,neng) + p(:) )*u_prev(:,nvel(j))/u_prev(:,nden) & ! ((e+p)*u_j)'
                    + ( u_prev(:,neng) + p_prev(:) )*(u(:,nvel(j))/u_prev(:,nden)-u_prev(:,nvel(j))/u_prev(:,nden)**2*u(:,nden) )
       DO l=1,Nspec-1
          F(:,nspc(l),j) = F(:,nspc(l),j) + v(:,dim+1+l)*u_prev(:,nvel(j))+v_prev(:,dim+1+l)*u(:,nvel(j))
       END DO
    END DO
    IF ((methpd .ne. 0) .AND. (doBC .eq. 0)) F(:,nvel(1),1) = F(:,nvel(1),1) - p(:)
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

       stpj=(1-zeroFlux)*dim + zeroFlux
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
             stpi=MIN(j-1,1)*dim + (1-MIN(j-1,1))*stpj
             usej=REAL(MAX(1-zeroFlux,MIN(j-1,1)),pr)
             DO i = 1, stpi
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - mu_prev/Re*(du(i,nstp,j)+du(j,nstp,i))!mu_prev(:)*( du(i,:,j)+du(j,:,i) )! rho*u_i*u_j - 2*mu*S_ij/Re   
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr/Re*(mu_prev*p(nstp)) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, stpi
                F(nstp,neng,j) =  F(nstp,neng,j) - mu_prev/Re*(du(i,nstp,j)+du(j,nstp,i))*v_prev(nstp,i)!  
             END DO
                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pr [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr/Re*mu_prev*p(nstp)*v_prev(nstp,j) - kk_prev/Re/Pra*du(dim+1,nstp,j)*usej
             DO l=1,Nspec-1 
                F(nstp,neng,j) =  F(nstp,neng,j) - bD_prev/Re/Sc*u_prev(nstp,nden)*du(dim+1+l,nstp,j)*cp_in(l)*v_prev(nstp,dim+1)*usej
             END DO
             F(nstp,neng,j) =  F(nstp,neng,j) + bD_prev/Re/Sc*u_prev(nstp,nden)*SUM(du(dim+2:dim+Nspec,nstp,j))*cp_in(Nspec)*v_prev(nstp,dim+1)*usej
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - bd_prev/Re/Sc*u_prev(nstp,nden)*du(dim+1+l,nstp,j)*usej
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
             stpi=MIN(j-1,1)*dim + (1-MIN(j-1,1))*stpj
             usej=REAL(MAX(1-zeroFlux,MIN(j-1,1)),pr)
             DO i = 1, stpi
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - mu/Re*( du(i,nstp,j)+du(j,nstp,i) )! rho*u_i*u_j - 2*mu'*S_ij/Re  
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr/Re*mu*p(nstp) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu'*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, stpi
                F(nstp,neng,j) =  F(nstp,neng,j) - ( du(i,nstp,j)+du(j,nstp,i) )*(mu_prev*v(nstp,i)+mu*v_prev(nstp,i))/Re 
             END DO
                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pr [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr/Re*p(nstp)*(mu_prev*v(nstp,j)+mu*v_prev(nstp,j)) - kk/Re/Pra*du(dim+1,nstp,j)*usej
             DO l=1,Nspec-1
                F(nstp,neng,j) =  F(nstp,neng,j) - cp_in(l)/Re/Sc*du(dim+1+l,nstp,j)* &
                            (u_prev(nstp,nden)*v_prev(nstp,dim+1)*bD+u_prev(nstp,nden)*v(nstp,dim+1)*bD_prev+u(nstp,nden)*v_prev(nstp,dim+1)*bD_prev)*usej
             END DO 
             F(nstp,neng,j) =  F(nstp,neng,j) + cp_in(Nspec)/Re/Sc*SUM(du(dim+2:dim+Nspec,nstp,j))* &
                            (u(nstp,nden)*v_prev(nstp,dim+1)*bD_prev+u_prev(nstp,nden)*v(nstp,dim+1)*bD_prev+u_prev(nstp,nden)*v_prev(nstp,dim+1)*bD)*usej
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - du(dim+1+l,nstp,j)/Re/Sc*(u_prev(nstp,nden)*bD+u(nstp,nden)*bd_prev)*usej
             END DO 
          END DO
       END DO
    END IF
   
   IF (GRAV) THEN
      shift = (neng-1)*ng
      DO j=1,dim
         DO l=1,Nspec-1
            int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-gr_in(l+Nspec*(j-1))/Fr**2*(v_prev(:,dim+1+l)*u(:,nvel(j))+v(:,dim+1+l)*u_prev(:,nvel(j)))
         END DO
         int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-gr_in(Nspec+Nspec*(j-1))/Fr**2*  &
                        ((1.0_pr-SUM(v_prev(:,dim+2:dim+Nspec),DIM=2))*u(:,nvel(j))-SUM(v(:,dim+2:dim+Nspec),DIM=2)*u_prev(:,nvel(j)))
      END DO
   END IF
   DO j = 1, dim
       CALL c_diff_fast(F(:,1:dim+1+Nspec,j), du(1:dim+1+Nspec,:,:), d2u(1:dim+1+Nspec,:,:), j_lev, ng, meth, 10, dim+1+Nspec, 1, dim+1+Nspec) ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, dim+Nspec+1
          shift=(i-1)*ng
          int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - du(i,:,j)  ! -dF_ij/dx_j
       END DO
       IF (GRAV) THEN      
          shift = (nvel(j)-1)*ng
          DO l=1,Nspec-1        
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))/Fr**2*u(:,nspc(l))
          END DO
          int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(Nspec+Nspec*(j-1))/Fr**2*(u(:,nden)-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2))
       END IF
    END DO
    DEALLOCATE(du,d2u)
    DEALLOCATE(F)
    DEALLOCATE(v,v_prev)
    DEALLOCATE(p,p_prev)
  END SUBROUTINE internal_Drhs

  SUBROUTINE internal_Drhs_diag (int_diag,u_prev,meth,doBC)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_diag
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev
    INTEGER, INTENT(IN) :: doBC !if zero do full rhs, if one no x-derivatives 

    INTEGER :: i, j, l, ll, ie, shift, nstp, zeroFlux
    REAL (pr), DIMENSION (ng,dim) :: du_diag, d2u_diag
    REAL (pr), DIMENSION (Nspec-1,ng,dim) :: du, d2u
!
! User defined variables
!
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng, Nspec-1) :: v_prev
    REAL (pr) :: mu_prev, R_prev, kk_prev, cp_prev, bD_prev, curY_prev, usej

    zeroFlux = 0
    IF (dozeroFlux .AND. doBC>0) zeroFlux = 1

    int_diag = 0.0_pr
    F(:,:,:) = 0.0_pr
    !
    ! Calculate Diagonal derivative term
    !
    DO l=1,Nspec-1
       v_prev(:,l) = u_prev(:,nspc(l))/u_prev(:,nden)  ! Y1
    END DO
    IF ((methpd .ne. 0) .AND. (doBC .eq. 0)) THEN 
       CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, 2*methpd+meth, 2*methpd+meth, 10)   !dp/dx done using methpd 
       shift = (nvel(1)-1)*ng 
       DO nstp=1,ng
          curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
          cp_prev = curY_prev*cp_in(Nspec) !specific heat
          R_prev  = curY_prev/MW_in(Nspec) !gas constant
          DO ll=1,Nspec-1
             cp_prev = cp_prev + v_prev(nstp,ll)*cp_in(ll) !specific heat
             R_prev =  R_prev + v_prev(nstp,ll)/MW_in(ll) !gas constant
          END DO
          int_diag(shift+nstp) = int_diag(shift+nstp) + u_prev(nstp,nvel(1))/u_prev(nstp,nden)*R_prev/(cp_prev-R_prev)*du_diag(nstp,1) 
       END DO
    END IF
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)
    !
    !--Form right hand side of Euler Equations
    !
    DO j = 1+doBC, dim
       F(:,nden,j) = F(:,nden,j) + 0.0_pr ! rho*u_j
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,nvel(i),j) = F(:,nvel(i),j) + u_prev(:,nvel(j))/u_prev(:,nden)   !A
       END DO
       DO nstp=1,ng
          curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
          cp_prev = curY_prev*cp_in(Nspec) !specific heat
          R_prev  = curY_prev/MW_in(Nspec) !gas constant
          DO ll=1,Nspec-1
             cp_prev = cp_prev + v_prev(nstp,ll)*cp_in(ll) !specific heat
             R_prev =  R_prev + v_prev(nstp,ll)/MW_in(ll) !gas constant
          END DO
          IF ((methpd .ne. 0) .AND. (j .eq. 1) .AND. (doBC .eq. 0)) THEN
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + u_prev(nstp,nvel(j))/u_prev(nstp,nden) 
          ELSE
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + u_prev(nstp,nvel(j))/u_prev(nstp,nden)*(1.0_pr-R_prev/(cp_prev-R_prev)) 
                                       ! REPLACED...+ u_prev(nstp,j+1)/u_prev(nstp,1) - u_prev(nstp,j+1)/u_prev(nstp,1)/(cp_prev/R_prev-1.0_pr) 
                                       ! (rho*u_i^2)'+p', first term from convective when i=j    A*,B
          END IF
          F(nstp,neng,j) = F(nstp,neng,j) + cp_prev/(cp_prev-R_prev)*u_prev(nstp,nvel(j))/u_prev(nstp,nden)   ! D,E
       END DO
       DO l=1,Nspec-1
          F(:,nspc(l),j) = F(:,nspc(l),j) + u_prev(:,nvel(j))/u_prev(:,nden)   !H
       END DO
    END DO
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 
       CALL c_diff_fast(v_prev, du(1:Nspec-1,:,:), d2u(1:Nspec-1,:,:), j_lev, ng, meth, 10, Nspec-1, 1, Nspec-1) ! dY_l/dx_j
       DO j = 1, dim
          usej=REAL(MAX(1-zeroFlux,MIN(j-1,1)),pr)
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
                F(nstp,neng,j) =  F(nstp,neng,j) - bD_prev/Re/Sc*du(l,nstp,j)*(cp_in(l)/(cp_prev-R_prev))*usej   !G
             END DO 
             F(nstp,neng,j) =  F(nstp,neng,j) + bD_prev/Re/Sc*SUM(du(1:Nspec-1,nstp,j))*(cp_in(Nspec)/(cp_prev-R_prev))*usej  !G
          END DO
       END DO
    END IF
    DO j = 1, dim
        DO i = 1, dim+1+Nspec
          usej=REAL(MAX(1-zeroFlux,MIN(j-1,1)),pr)
          shift=(i-1)*ng
          int_diag(shift+1:shift+ng) = int_diag(shift+1:shift+ng) - F(:,i,j)*du_diag(:,j)
          IF(NS .AND. NSdiag ) THEN
             IF(i == nvel(1)) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   mu_prev = curY_prev*mu_in(Nspec) 
                   DO ll=1,Nspec-1
                      mu_prev = mu_prev + v_prev(nstp,ll)*mu_in(ll) 
                   END DO
                   int_diag(shift+nstp) = int_diag(shift+nstp) + mu_prev/Re/u_prev(nstp,nden)*d2u_diag(nstp,j)   !C
                END DO
             END IF
             IF(i > nvel(1) .AND. i <= nvel(dim)) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   mu_prev = curY_prev*mu_in(Nspec) 
                   DO ll=1,Nspec-1
                      mu_prev = mu_prev + v_prev(nstp,ll)*mu_in(ll) 
                   END DO
                   int_diag(shift+nstp) = int_diag(shift+nstp) + mu_prev/Re/u_prev(nstp,nden)*d2u_diag(nstp,j)*usej   !C
                END DO
             END IF
             IF(i == nvel(j) ) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   mu_prev = curY_prev*mu_in(Nspec) 
                   DO ll=1,Nspec-1
                      mu_prev = mu_prev + v_prev(nstp,ll)*mu_in(ll) 
                   END DO
                   int_diag(shift+nstp) = int_diag(shift+nstp) + mu_prev/3.0_pr/Re/u_prev(nstp,nden)*d2u_diag(nstp,j)   !C*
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
                  int_diag(shift+nstp) = int_diag(shift+nstp) + kk_prev/Re/Pra/u_prev(nstp,nden)/(cp_prev-R_prev)*d2u_diag(nstp,j)*usej   !F
                END DO
             END IF
             IF(i >= nspc(1) .AND. i <= nspc(Nspec-1)) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   bD_prev = curY_prev*bD_in(Nspec) 
                   DO ll=1,Nspec-1
                      bD_prev = bD_prev + v_prev(nstp,ll)*bD_in(ll)
                   END DO
                   int_diag(shift+nstp) = int_diag(shift+nstp) + bD_prev/Re/Sc*d2u_diag(nstp,j)*usej   !I
                END DO
             END IF
          END IF
       END DO
    END DO
  END SUBROUTINE internal_Drhs_diag

  FUNCTION user_rhs (u_integrated,scalar)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng), INTENT(IN) :: scalar
    REAL (pr), DIMENSION (ng*ne) :: user_rhs
    INTEGER, PARAMETER :: meth=1

    CALL internal_rhs(user_rhs,u_integrated,0)
    IF (evolBC .AND. LODIit) CALL user_evolutionary_LODI_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, meth)
    IF (evolBC .AND. NOT(LODIit)) CALL user_evolutionary_liu_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, meth)
    IF (cnvtBC) CALL user_convectzone_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, meth)
    IF (buffBC) CALL user_bufferzone_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, meth)
  END FUNCTION user_rhs

  FUNCTION user_Drhs (u, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs

    CALL internal_Drhs(user_Drhs,u,u_prev,meth,0)

    IF (evolBC .AND. LODIit) CALL user_evolutionary_LODI_BC_Drhs (user_Drhs, u, u_prev, ne, ng, j_lev, meth)
    IF (evolBC .AND. NOT(LODIit)) CALL user_evolutionary_liu_BC_Drhs (user_Drhs, u, u_prev, ne, ng, j_lev, meth)
    IF (cnvtBC) CALL user_convectzone_BC_Drhs (user_Drhs, u, u_prev, ne, ng, j_lev, meth)
    IF (buffBC) CALL user_bufferzone_BC_Drhs (user_Drhs, u, u_prev, ne, ng, j_lev, meth)
  END FUNCTION user_Drhs

  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    INTEGER :: ie, shift

    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO
    CALL internal_Drhs_diag(user_Drhs_diag,u_prev,meth,0)
    IF (evolBC .AND. LODIit) CALL user_evolutionary_LODI_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, meth)
    IF (evolBC .AND. NOT(LODIit)) CALL user_evolutionary_liu_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, meth)
    IF (cnvtBC) CALL user_convectzone_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, meth)
    IF (buffBC) CALL user_bufferzone_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, meth)
  END FUNCTION user_Drhs_diag

  SUBROUTINE user_project (u, p, nlocal, meth)
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: meth, nlocal
    REAL (pr), DIMENSION (nlocal),     INTENT(INOUT) :: p
    REAL (pr), DIMENSION (nlocal,n_integrated), INTENT(INOUT) :: u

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
    REAL(pr) :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high, nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low
 
    call input_real ('Re',Re,'stop',' Re: Reynolds Number')
    call input_real ('Pra',Pra,'stop',' Pr: Prandtl Number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
    call input_real ('Fr',Fr,'stop',' Fr: Froude Number')
    call input_integer ('Nspec',Nspec,'stop','  Nspec: Number of species')
    call input_integer ('methpd',methpd,'stop','  methpd: meth for taking pressure derivative in time')
    call input_integer ('methpdic',methpdic,'stop','  methpdic: meth for taking IC pressure derivative')
    call input_integer ('mykry',mykry,'stop','  mykry: kry for gmres in IC')
    call input_integer ('mylen',mylen,'stop','  mylen: len for BiCGSTAB in IC')
    call input_integer ('BCver',BCver,'stop','  BCver: version for BC')
    call input_integer ('ptsacross',ptsacross,'stop', '  ptsacross: number of points across interface')
    call input_integer ('j_ptsacross',j_ptsacross,'stop', '  j_ptsacross: level used for computing delta')
    call input_integer ('limitj_pts', limitj_pts,'stop',  '  limitj_pts: 0 to use input, 1 to use MIN(input, j_mx-1), 2 to use MIN(input, j_mx), 3 to use MIN(j_lev_init)')
    call input_integer ('minpts',minpts,'stop', '  minpts: minimum number of points across interface at j_lev')
    call input_integer ('Linsdu',Linsdu,'stop', 'Linsdu: 1 for du, 2 for FB, 3 for Central')
    call input_integer ('Linsdup',Linsdup,'stop', 'Linsdup: 1 for du, 2 for FB, 3 for Central for perturbation')
  
    ALLOCATE(gr_in(1:Nspec*dim))  
    ALLOCATE(bD_in(1:Nspec))
    ALLOCATE(mu_in(1:Nspec))
    ALLOCATE(kk_in(1:Nspec))
    ALLOCATE(cp_in(1:Nspec))
    ALLOCATE(MW_in(1:Nspec))
    ALLOCATE(gamm(1:Nspec))
    ALLOCATE(ks(1:dim-1))
    ALLOCATE(pureX(1:Nspec), pureY(1:Nspec), pureR(1:Nspec), pureg(1:Nspec), puregamma(1:Nspec))

    call input_real ('At',At,'stop',' At: Atwood Number')
    call input_real_vector ('gamm',gamm(1:Nspec),Nspec,'stop',' gamm: cp/(cp-R)')
    call input_real ('peakchange',peakchange,'stop',' peakchange: how far offset to put peaks')
    call input_real ('Amp_in',Amp_in,'stop', 'Amp_in: initial amplitude for sine wave')
    call input_real ('Tconst',Tconst,'stop', 'Tconst: constant temperature when used')
    call input_real ('icerfdelta',icerfdelta,'stop', 'icerfdelta: delta to be used in IC inside DERF')
    call input_real ('ictanhdelta',ictanhdelta,'stop', 'ictanhdelta: delta to be used in IC inside TANH')
    call input_real ('alphcoef',alphcoef,'stop', 'alphcoef: alph=alphcoef/kmax')
    call input_real ('Dfac',Dfac,'stop', 'Dfac: fraction to apply to diffusion dt in IC')
    call input_real ('palphcoef',palphcoef,'stop', 'palphcoef: alph=alphcoef/kmax')
    call input_real ('pDfac',pDfac,'stop', 'pDfac: fraction to apply to diffusion dt in IC')
    call input_real_vector ('ks',ks(1:dim-1),dim-1,'stop', 'ks: y&z-direction perturbation wavenumber')
    call input_real ('mytol',mytol,'stop', 'mytol: tolerance used in my PDEs solved with Linsolve')
    call input_real ('newtontol',newtontol,'stop', 'newtontol: tolerance used in my Newton solver')
    call input_real ('threshforpts',threshforpts,'stop', 'threshforpts: treshold to tell whether a point counts')
    call input_real ('dellen',dellen,'stop', 'dellen: delta length for IC mixing layer height')
    call input_real ('buffBeta',buffBeta,'stop', 'bufBeta: polynomial exponent for buff/convect BC')
    call input_real ('buffU0',buffU0,'stop', 'buffU0: scale for convect BC')
    call input_real ('buffSig',buffSig,'stop', 'buffSig: scale for buff BC')
    call input_real ('buffDomFrac',buffDomFrac,'stop', 'buffDomFrac: domain fraction for buff/convect BC')
    call input_real ('buffOff',buffOff,'stop', 'buffOff: x-offset used in tanh for buff BC')
    call input_real ('buffFac',buffFac,'stop', 'buffFac: multiplication factor in tanh for buff BC')
    call input_real ('pBsig',pBsig,'stop', 'pBsig: sigma used in coefficient for pressure Brinkman term')
    call input_real ('alpha',alpha,'stop', 'alpha: ratio of diffusion time to acoustic time in mixing IC')
    call input_real ('pBeta',pBeta,'stop', 'pBeta: ratio of dp/dx across interface to dp/dx in pert solution')

    call input_logical ('GRAV',GRAV,'stop', 'GRAV: T to include body force terms, F to ingore them')
    call input_logical ('adaptAt',adaptAt,'stop', 'adaptAt: T to modify At to get effectivie At = input At due to peakchange')
    call input_logical ('AmpisA',AmpisA,'stop', 'AmpisA: T to use Amp_in=Amp, F to use Amp_in=2Amp/n')
    call input_logical ('pertintIC',pertintIC,'stop', 'pertintIC: T to impose perturbed interface, F to use flat interface')
    call input_logical ('pertvelIC',pertvelIC,'stop', 'pertvelIC: T to impose perturbed velocity, F to use perturb p and rho')
    call input_logical ('pflat',pflat,'stop', 'pflat: T to use p0 flat with density moved, F to allow pressure shift')
    call input_logical ('perturbIC',perturbIC,'stop', 'perturbIC: T to apply perturbation fields')
    call input_logical ('useerf',useerf,'stop', 'useerf: T to use ERF to smooth IC, F to use TANH')
    call input_logical ('pertuseerf',pertuseerf,'stop', 'pertuseerf: T to use ERF to smooth IC perturbation, F to use TANH')
    call input_logical ('ppertuseerf',ppertuseerf,'stop', 'ppertuseerf: T to use ERF to smooth IC perturbation, F to use TANH')
    call input_logical ('doicdiff',doicdiff,'stop', 'doicdiff: T to diffuse IC, F to use ERF or TANH')
    call input_logical ('pertdoicdiff',pertdoicdiff,'stop', 'pertdoicdiff: T to diffuse IC perturbation, F to use ERF or TANH')
    call input_logical ('ppertdoicdiff',ppertdoicdiff,'stop', 'ppertdoicdiff: T to diffuse IC perturbation, F to use ERF or TANH')
    call input_logical ('diffalldir',diffalldir,'stop', 'diffalldir: T to diffuse IC in all directions, F to do just in x')
    call input_logical ('pertdiffalldir',pertdiffalldir,'stop', 'pertdiffalldir: T to diffuse IC perturbation in all directions, F to do just in x')
    call input_logical ('ppertdiffalldir',ppertdiffalldir,'stop', 'ppertdiffalldir: T to diffuse IC perturbation in all directions, F to do just in x')
    call input_logical ('stepic',stepic,'stop', 'stepic: T to use step interface for IC, F to smooth')
    call input_logical ('pertstepic',pertstepic,'stop', 'pertstepic: T to use step interface for IC perturbation, F to smooth')
    call input_logical ('ppertstepic',ppertstepic,'stop', 'ppertstepic: T to use step interface for IC perturbation, F to smooth')
    call input_logical ('puseX',puseX,'stop', 'puseX: T to use X distribution to smooth the pressure field for IC')
    call input_logical ('pertuseX',pertuseX,'stop', 'pertuseX: T to use X distribution to smooth perturbation for IC')
    call input_logical ('ppertuseX',ppertuseX,'stop', 'ppertuseX: T to use X distribution to smooth perturbation for IC')
    call input_logical ('puseY',puseY,'stop', 'puseY: T to use Y distribution to smooth the pressure field for IC')
    call input_logical ('pertuseY',pertuseY,'stop', 'pertuseY: T to use Y distribution to smooth perturbation for IC')
    call input_logical ('ppertuseY',ppertuseY,'stop', 'ppertuseY: T to use Y distribution to smooth perturbation for IC')
    call input_logical ('hydropic',hydropic,'stop', 'hydropic: T to use elliptic solver -my_hydropress- to solve dp/dz=-rho*g IC')
    call input_logical ('hydroln',hydroln,'stop', 'hydroln: T solve for ln[p] in elliptic solver -my_hydropress-')
    call input_logical ('findpwall',findpwall,'stop', 'findpwall: T do hydropessln (dlnp/dz) first to find pwall, then do hydropess (dp/dz)')
    call input_logical ('useLins',useLins,'stop', 'useLins: T do use Linsolve, F to use gmres')
    call input_logical ('shiftp',shiftp,'stop', 'shiftp: T to shift p')
    call input_logical ('compdelta',compdelta,'stop', 'compdelta: T to calculate delta to get ptsacross, F to use input delta')
    call input_logical ('checkgradp',checkgradp,'stop', 'checkgradp: T to do checks on dp/dz')
    call input_logical ('usedellen',usedellen,'stop', 'usedellen: T to use dellen for ptsacross, F to use ptsacross')
    call input_logical ('useminpts',useminpts,'stop', 'useminpts: T to use minpts')
    call input_logical ('evolBC',evolBC,'stop', 'evolBC: T to use evolutionary BCs, F to use algebraic BCs')
    call input_logical ('LODIit',LODIit,'stop', 'LODIit: T to use LODI BCs, F to use liu BCs')
    call input_logical ('buffBC',buffBC,'stop', 'buffBC: T to use buff zone damping BCs (Brinkman), F to use algebraic BCs')
    call input_logical ('polybuff',polybuff,'stop', 'polybuff: T to use polynomials for buff zone BCs,  F to use tanh')
    call input_logical ('cnvtBC',cnvtBC,'stop', 'cnvtBC: T to use convection zone BCs (Freund), F to use algebraic BCs')
    call input_logical ('polyconv',polyconv,'stop', 'polyconv: T to use polynomials for conv zone BCs,  F to use tanh')
    call input_logical ('usewall',usewall,'stop', 'usewall: T to use wall values for buff BC,  F to use edge of buffer zone')
    call input_logical ('modwallvals',modwallvals,'stop', 'modwallvals: T to modify wall values inside buffer')
    call input_logical ('keepICpertsSep',keepICpertsSep,'stop', 'keepICpertsSep: T keep two fluid perturbation solution separate during IC')
    call input_logical ('pertchar',pertchar,'stop', 'pertchar: T to do characteristics on perturbed p and rho')
    call input_logical ('pertcnvt',pertcnvt,'stop', 'pertcnvt: T to do convection zone with perturbed p and rho')
    call input_logical ('lvlbuff',lvlbuff,'stop', 'lvlbuff: T to use local values in buff BC, F to use boundary points')
    call input_logical ('etaofx',etaofx,'stop', 'etaofx: T to use perturbation a function of x')
    call input_logical ('pertvol',pertvol,'stop', 'pertvol: T to do volume perturbation')
    call input_logical ('pertzero',pertzero,'stop', 'pertzero: T to perturb interface for zero order solutions')
    call input_logical ('dozeroFlux',dozeroFlux,'stop', 'dozeroFlux: T to set dtau_i1/dx_1 (i.ne.1)=dq_1/dx_1=dY/dx_1=0 for evolBC')
    call input_logical ('pBrink',pBrink,'stop', 'pBrink: T to do Brinkman buffer only on pressure')
    call input_logical ('PLpinf',PLpinf,'stop', 'PLpinf: T to do Poinsot Lele P_inf Brinkman term with LODI')
    call input_logical ('savebuoys',savebuoys,'stop', 'savebuoys: if T adds and saves dPdx and -(dPdx + rho*g)')
    call input_logical ('pertY',pertY,'stop', 'pertY: T to do perturb Y interface')
    call input_logical ('sepP',sepP,'stop', 'sepP: T to do solve pure fluid zero order solutions')
    call input_logical ('mixinit',mixinit,'stop', 'mixinit: T to mix ICs using high diffusion')
  
    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
    call input_logical ('adaptMagVort',adaptMagVort,'stop','adaptMagVort: Adapt on the magnitude of vorticity')
    call input_logical ('adaptComVort',adaptComVort,'stop','adaptComVort: Adapt on the components of vorticity')
    call input_logical ('adaptMagVel',adaptMagVel,'stop','adaptMagVel: Adapt on the magnitude of velocity')
    call input_logical ('adaptNormS',adaptNormS,'stop', 'adaptNormS: Adapt on the L2 of Sij')
    call input_logical ('saveMagVort',saveMagVort,'stop', 'saveMagVort: if T adds and saves magnitude of vorticity')
    call input_logical ('saveComVort',saveComVort,'stop', 'saveComVort: if T adds and saves components of vorticity')
    call input_logical ('saveMagVel',saveMagVel,'stop','saveMagVel: if T adds and saves magnitude of velocity')
    call input_logical ('saveNormS',saveNormS,'default', 'saveNormS: if T adds and saves magnitude of strain rate')
 
    IF (pflat) perturbIC=.FALSE.
    IF (pflat) etaofx=.FALSE.
    IF (pertintIC) pertvelIC=.FALSE.
    IF (pertvelIC) pertY=.FALSE.
    IF (NOT(buffBC)) modwallvals=.FALSE.
 
    IF (evolBC) BCver=-1    
    IF (evolBC) cnvtBC=.FALSE.
    IF (cnvtBC) BCver=-1
    IF (buffBC) BCver=-1

    IF (adaptAt) THEN
       PRINT *, 'Effective (Input) Atwood number: ', At
       At=At*(1.0_pr/(1.0_pr-2.0_pr*peakchange))
       PRINT *, 'Applied Atwood number: ', At
    ELSE
       PRINT *, 'Applied (Input) Atwood number: ', At
       PRINT *, 'Effective Atwood number: ', At*(1.0_pr-2.0_pr*peakchange)
    END IF

    gr_in(:) = 0.0_pr  !g's by species, then dimension
    IF (GRAV) gr_in(1:Nspec) = 1.0_pr
    IF (NOT(GRAV)) Fr=1.0e+10_pr
    mu_in(:) = 1.0_pr
    kk_in(:) = 1.0_pr
    bD_in(:) = 1.0_pr
    MW_in(1) = 1.0_pr+At
    MW_in(2) = 1.0_pr-At
    cp_in(:) = 1.0_pr/MW_in(:)*gamm(:)/(gamm(:)-1.0_pr)

    pBcoef=pBsig*(1.0_pr-1.0_pr/Fr**2)

!    !**************** Predefine maximum assymetry allowed ***********************************
!    CALL set_max_assymetry   ! from wlt_vars module
!    
!    nd_assym_high        = n_diff+1 !MAX(0,n_diff)!0 !1 !  Nd_assym_high                                     %
!    nd_assym_bnd_high    = n_diff+1 !MAX(1,n_diff)!1 !1 !  Nd_assym_bnd_high                                 %
!    nd2_assym_high       = n_diff+2 !MAX(0,n_diff)   !1 !  Nd2_assym_high                                    %
!    nd2_assym_bnd_high   = n_diff+2 !MAX(2,n_diff)   !1 !  Nd2_assym_bnd_high                                %
!    nd_assym_low         = 0 !2*n_diff +3 !0 !  Nd_assym_low                                      %
!    nd_assym_bnd_low     = 1 !2*n_diff +3 !1 !  Nd_assym_bnd_low                                  %
!    nd2_assym_low        = 0 !2*n_diff +3 !0 !  Nd2_assym_low                                     %
!    nd2_assym_bnd_low    = 2 !2*n_diff +3 !2 !  Nd2_assym_bnd_low                                 %
!    !**********************************************************************************

!    nd_assym =     (/nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high/)
!    nd_assym_bnd = (/nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high/) 
!    nd2_assym =    (/nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high/)
!    nd2_assym_bnd =(/nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high/) 

  END SUBROUTINE user_read_input

  SUBROUTINE ptsdelta(localj,delta,isiterf,pts,curx)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: localj, isiterf
    INTEGER, INTENT(INOUT) :: pts
    REAL (pr), INTENT(IN) :: delta
    REAL (pr), INTENT(INOUT) :: curx
    REAL (pr) :: curf, delx

       delx=(xyzlimits(2,1)-xyzlimits(1,1))/REAL(mxyz(1)*2**(localj-1),pr)
       curf=0.0_pr
       curx=delx
       DO WHILE (curf < 1.0_pr-threshforpts)
          curx=curx+delx
          pts=pts+2
          IF (isiterf == 1) THEN 
             curf=DERF(curx/delta)
          ELSE
             curf=DTANH(curx/delta)
          END IF
       END DO
  END SUBROUTINE ptsdelta

  SUBROUTINE deltapts(localj,delta,isiterf,myptsacross)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: localj, isiterf, myptsacross
    REAL (pr), INTENT(INOUT) :: delta
    REAL (pr) :: delhi, dello, curdel, curf, delx, curx
    INTEGER :: curpts, iter, cnthi, cntlo

       delx=(xyzlimits(2,1)-xyzlimits(1,1))/REAL(mxyz(1)*2**(localj-1),pr)
       delhi=1.0_pr
       dello=1.0e-12_pr
       curpts=myptsacross+10
       iter=0

       cnthi=-1
       cntlo=-1

      DO WHILE (cnthi==cntlo)
       cnthi=-1
       curf=0.0_pr
       curx=delx
       DO WHILE (curf < 1.0_pr-threshforpts)
          IF (isiterf == 1) THEN 
             curf=DERF(curx/delhi)
          ELSE
             curf=DTANH(curx/delhi)
          END IF
          curx=curx+delx
          cnthi=cnthi+2
       END DO

       cntlo=-1
       curf=0.0_pr
       curx=delx
       DO WHILE (curf < 1.0_pr-threshforpts)
          IF (isiterf == 1) THEN 
             curf=DERF(curx/dello)
          ELSE
             curf=DTANH(curx/dello)
          END IF
          curx=curx+delx
          cntlo=cntlo+2
       END DO
       IF (cnthi==cntlo) THEN
          delhi=delhi*2.0_pr
          dello=dello/2.0_pr
       END IF
     END DO

       DO WHILE (ABS(curpts - myptsacross) > 1)
          curdel=REAL(myptsacross-cntlo,pr)/REAL(cnthi-cntlo,pr)*(delhi-dello)+dello
          curpts=-1
          curf=0.0_pr
          curx=delx

          DO WHILE (curf < 1.0_pr-threshforpts)
             IF (isiterf == 1) THEN 
                curf=DERF(curx/curdel)
             ELSE
                curf=DTANH(curx/curdel)
             END IF
             curx=curx+delx
             curpts=curpts+2
          END DO
          IF (curpts>myptsacross) THEN
             delhi=curdel
             cnthi=curpts
          ELSE
             dello=curdel
             cntlo=curpts
          END IF
          iter=iter+1
          PRINT *, 'For iter=',iter,' delta=',curdel,' pts=',curpts
       END DO
       delta=curdel

  END SUBROUTINE deltapts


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
    REAL (pr) :: cp, R, mygr, cmax, uval
    INTEGER :: l, i, meth, j, myiter
    REAL (pr), DIMENSION(1,nwlt,dim) :: du, d2u    
    REAL (pr) :: iterdiff, initdiff, curtau, fofn, deln, delnold, delfofn

    DO i=1,Nspec-1
       u(:,nspc(i))=MAX(MIN(u(:,nden),u(:,nspc(i))),0.0_pr)
    END DO

    DO i=1,nwlt
       cp=0.0_pr
       R=0.0_pr
       DO l=1,Nspec-1
          cp = cp+u(i,nspc(l))/u(i,nden)*cp_in(l) !specific heat
          R  = R +u(i,nspc(l))/u(i,nden)/MW_in(l) !gas constant
       END DO
       cp = cp + (1.0_pr - SUM(u(i,nspc(1):nspc(Nspec-1))/u(i,nden)))*cp_in(Nspec)
       R  = R  + (1.0_pr - SUM(u(i,nspc(1):nspc(Nspec-1))/u(i,nden)))/MW_in(Nspec)
       u(i,nprs) = (u(i,neng)-0.5_pr*SUM(u(i,nvel(1):nvel(dim))**2)/u(i,nden))/(cp/R-1.0_pr)! pressure
    END DO
    IF (savebuoys) THEN
       CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nwlt, methpd, 10, 1, 1, 1)  !dp/dx
       u(:,ndpx) = du(1,:,1)
       DO i=1,nwlt
          mygr=0.0_pr
          DO j=1,Nspec-1
             mygr=mygr+gr_in(j)*u(i,nspc(j))
          END DO
          mygr=mygr+gr_in(Nspec)*(u(i,nden)-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
          u(i,nboy) = -u(i,ndpx) - mygr/Fr**2
       END DO
    END IF
    IF( adaptMagVort .OR. saveMagVort .OR. adaptComVort .OR. saveComVort .OR. adaptMagVel .OR. saveMagVel .OR. adaptNormS .OR. saveNormS) THEN
       DO i=1,dim
          du(1,:,i) = u(:,nvel(i))/u(:,nden)
       END DO
       CALL bonusvars(du(1,:,:))  !4extra - call it
    END IF
    IF (mixinit) THEN
       IF (NOT(doingmixing)) THEN
          doingmixing=.TRUE.
          myRein=Re
          mydtin=dt    
          mytadaptin=t_adapt    
          cmax=0.0_pr      
          DO i=1,nwlt
             cp=0.0_pr
             R=0.0_pr
             DO l=1,Nspec-1
                cp = cp+u(i,nspc(l))/u(i,nden)*cp_in(l) !specific heat
                R  = R +u(i,nspc(l))/u(i,nden)/MW_in(l) !gas constant
             END DO
             cp = cp + (1.0_pr - SUM(u(i,nspc(1):nspc(Nspec-1))/u(i,nden)))*cp_in(Nspec)
             R  = R  + (1.0_pr - SUM(u(i,nspc(1):nspc(Nspec-1))/u(i,nden)))/MW_in(Nspec)
             cmax=MAX(cmax,SQRT(cp/(cp-R)*u(i,nprs)/u(i,nden)))
          END DO
          Re=alpha/mixdelta/cmax
          dt=1.0e-08_pr
          mixstopt=mixdelta**2*Re

          iterdiff=10.0_pr
          myiter=1
          curtau=0.1_pr
          DO WHILE (iterdiff>newtontol)
             uval=0.0_pr
             DO i=1,10000
                uval=uval+4.0_pr/pi/REAL(2*i-1,pr)*SIN(REAL(2*i-1,pr)*pi*mixdelta/2.0_pr)*EXP(-(REAL(2*i-1,pr)*pi)**2/Re*mixstopt)
             END DO
             fofn = 1.0_pr-threshforpts-uval

             uval=0.0_pr
             DO i=1,10000
                uval=uval+4.0_pr/pi/REAL(2*i-1,pr)*SIN(REAL(2*i-1,pr)*pi*mixdelta/2.0_pr)*EXP(-(REAL(2*i-1,pr)*pi)**2/Re*mixstopt)*(-(REAL(2*i-1,pr)*pi)**2/Re)
             END DO
             delfofn = -uval

             deln=-fofn/delfofn  
             IF (myiter.ne.1) curtau = curtau*delnold/(delnold-deln)
             delnold=deln
             mixstopt=deln*curtau+mixstopt
             IF (myiter.eq.1) initdiff=ABS(deln)
             iterdiff=ABS(deln)/initdiff
             IF (ABS(deln)<1.0e-14_pr) iterdiff=0.0_pr
             myiter=myiter+1
          END DO
          t_adapt=0.0_pr
          PRINT *, 'beginning IC mixing'
          PRINT *, 'Re=', Re, 'delta=', mixdelta
          PRINT *, 'c_max=', cmax ,' stop mixing time=', mixstopt
!PAUSE
       END IF
       IF (t>mixstopt .AND. NOT(donemixing)) THEN
          donemixing = .TRUE.
          Re=myRein
          dt=mydtin    
          t_adapt=mytadaptin    
          PRINT *, 'ending IC mixing'
          PRINT *, 'Re=', Re, ' current time=', t
!PAUSE
       END IF
    END IF
  END SUBROUTINE user_additional_vars

  SUBROUTINE bonusvars(velvec)   !4extra - this whole subroutine
    IMPLICIT NONE
    REAL (pr), INTENT(IN) :: velvec(nwlt,dim) !velocity
    REAL (pr) :: tmp(nwlt,2*dim) !tmp for vorticity
    INTEGER :: i

    IF( adaptMagVort .OR. saveMagVort .OR. adaptComVort .OR. saveComVort .OR. adaptMagVel .OR. saveMagVel .OR. adaptNormS .OR. saveNormS) THEN
       tmp = 0.0_pr
       ! Calculate the magnitude vorticity
       IF( adaptMagVort .OR. saveMagVort .OR. adaptComVort .OR.  saveComVort ) THEN
          CALL cal_vort (velvec, tmp(:,1:3-MOD(dim,3)), nwlt)
          IF ( adaptMagVort .OR. saveMagVort )  u(:,nmvt) = SQRT(tmp(:,1)**2.0_pr + tmp(:,2)**2.0_pr + tmp(:,3)**2.0_pr )
          IF ( adaptComVort .OR. saveComVort )  THEN
             DO i=1,3
                u(:,ncvt(4-i)) = tmp(:,4-i)
             END DO
          END IF
       END IF
       ! Calculate the magnitude of Sij (sqrt(SijSij) )
       ! s(:,1) = s_11
       ! s(:,2) = s_22
       ! s(:,3) = s_33
       ! s(:,4) = s_12
       ! s(:,5) = s_13
       ! s(:,6) = s_23
       tmp = 0.0_pr
       IF( adaptNormS .OR. saveNormS) THEN
          CALL Sij( velvec ,nwlt, tmp(:,1:2*dim), u(:,nnms), .TRUE. )
       END IF
       ! Calculate the magnitude of velocity
       IF( adaptMagVel .OR. saveMagVel) THEN
          u(:,nmvl) = 0.5_pr*(SUM(velvec(:,:)**2.0_pr,DIM=2))
       END IF
    END IF
  END SUBROUTINE bonusvars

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
    REAL (pr) :: floor, tmp,tmpmax,tmpmin,tmpsum
    INTEGER :: ie, ie_index, tmpint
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

       floor = 1.0e-12_pr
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
                   tmpmax=MAXVAL ( u_loc(1:nlocal,ie_index) )
                   tmpmin=MINVAL ( u_loc(1:nlocal,ie_index) )
                   CALL parallel_global_sum(REALMAXVAL=tmpmax)
                   CALL parallel_global_sum(REALMINVAL=tmpmin)
                   mean(ie)= 0.5_pr*(tmpmax-tmpmin)
                ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                   tmpsum=SUM( u_loc(1:nlocal,ie_index) )
                   tmpint=nlocal
                   CALL parallel_global_sum(REAL=tmpsum)
                   CALL parallel_global_sum(INTEGER=tmpint)
                   mean(ie)= tmpsum/REAL(tmpint,pr)
                ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                   tmpsum=SUM( u_loc(1:nlocal,ie_index)*dA )
                   CALL parallel_global_sum(REAL=tmpsum)
                   mean(ie)= tmpsum/ sumdA_global 
                END IF
             END IF
          END DO
       END IF
       DO ie=1,ne_local
          IF(l_n_var_adapt(ie)) THEN
             ie_index = l_n_var_adapt_index(ie)
             IF( Scale_Meth == 1 ) THEN ! Use Linf scale
                scl(ie)= MAXVAL ( ABS( u_loc(1:nlocal,ie_index) - mean(ie) ) )
                CALL parallel_global_sum( REALMAXVAL=scl(ie) )
             ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                scl(ie)= SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2 )
                tmpint=nlocal
                CALL parallel_global_sum( REAL=scl(ie) )
                CALL parallel_global_sum(INTEGER=tmpint)
                scl(ie)=SQRT(scl(ie)/REAL(nlocal,pr))
             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                scl(ie)= SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2*dA )/ sumdA
                CALL parallel_global_sum(REAL=scl(ie))
                scl(ie)=SQRT(scl(ie)/sumdA_global)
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
          CALL parallel_global_sum(REALMAXVAL=tmp)
          scl(nvel(1):nvel(dim)) = tmp
       ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
          tmp = SUM( scl(nvel(1):nvel(dim))**2 ) !now velocity vector length, rather than individual component
          CALL parallel_global_sum(REAL=tmp)
          scl(nvel(1):nvel(dim)) = SQRT(tmp)
       ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
          tmp = SUM( scl(nvel(1):nvel(dim))**2 ) !now velocity vector length, rather than individual component
          CALL parallel_global_sum(REAL=tmp)
          scl(nvel(1):nvel(dim)) = SQRT(tmp)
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
    END IF 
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
     c(nstp) = SQRT(gam*(gam-1.0_pr)*(ulocal(nstp,neng)-0.5_pr*SUM(ulocal(nstp,nvel(1):nvel(dim))**2)/ulocal(nstp,nden))/ulocal(nstp,nden))! spd of snd = sqrt(gamma p/rho)
  END DO

  DO i = 1, nwlt
     cfl(1:dim) = ( ABS(ulocal(i,nvel(1):nvel(dim))/ulocal(i,nden))+c(i) ) * dt/h_arr(1:dim,i)
     cfl_out = MAX (cfl_out, MAXVAL(cfl))
     CALL parallel_global_sum(REALMAXVAL=cfl_out)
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

  SUBROUTINE  user_pre_process
    IMPLICIT NONE
     
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE
    
  END SUBROUTINE user_post_process

END MODULE user_case
